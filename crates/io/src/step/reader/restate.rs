//! Boundary geometry stated in forms the body builders do not read.
//!
//! A shape can be written as faces with straight-edged [`POLY_LOOP`]s, as a
//! `FACE_BASED_SURFACE_MODEL`, or as shells and faces no body owns. The
//! readers of bodies leave all of these out. Here they are rewritten as the
//! `EDGE_LOOP`s and `SHELL_BASED_SURFACE_MODEL`s they stand for, so whatever
//! reads and checks a body reads and checks them. Nothing is computed that
//! the file does not state: a straight edge between two of its points is
//! exactly what a `POLY_LOOP` says.
//!
//! Representations, sets and placed items written as instances of several
//! kinds are restated as one of the plain kind ([`restate_kinds`]).
//!
//! Only [`super::shape`] asks for this. The other readers keep reporting
//! these forms as not read.
//!
//! [`POLY_LOOP`]: restate_poly_loops

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;

use super::loose_surfaces::{Listed, SETS};
use super::structure::representation_items;
use super::{
    AttrSlot, EntityKind, ImportLimits, IoError, StepEntity, StepImportDiagnostic,
    diagnostic_entity_type, ensure_limit, exact_reference_list, find_exact_composite_component,
    is_instance_of_any, is_sheet_model, is_solid_brep, parse_refs_outside_strings,
    real_triple_attribute, split_attr_slots,
};

type Entities<'a> = HashMap<u64, StepEntity<'a>>;

/// Faces that state no surface, or stand for another face.
const UNREAD_FACES: [&str; 3] = ["FACE", "ORIENTED_FACE", "SUBFACE"];

/// The kinds of shape representations, the one all others are of first.
const SHAPES: [&str; 12] = [
    "SHAPE_REPRESENTATION",
    "ADVANCED_BREP_SHAPE_REPRESENTATION",
    "CSG_SHAPE_REPRESENTATION",
    "EDGE_BASED_WIREFRAME_SHAPE_REPRESENTATION",
    "ELEMENTARY_BREP_SHAPE_REPRESENTATION",
    "FACETED_BREP_SHAPE_REPRESENTATION",
    "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION",
    "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION",
    "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
    "NON_MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
    "SHELL_BASED_WIREFRAME_SHAPE_REPRESENTATION",
    "TESSELLATED_SHAPE_REPRESENTATION",
];

/// Entities added to a file. None has a number the file states or refers
/// to: a reference to an entity that is missing must not find one of these.
struct Added<'e, 'a> {
    entities: &'e mut Entities<'a>,
    /// Found when the first is added.
    free: Option<FreeNumbers>,
    limit: usize,
}

/// Numbers past the last one a file states, less those it refers to.
struct FreeNumbers {
    next: u64,
    referred: HashSet<u64>,
}

impl FreeNumbers {
    /// Those of a file nothing has been added to.
    fn of(entities: &Entities<'_>) -> Self {
        let last = entities.keys().max().copied().unwrap_or(0);
        Self {
            next: last.saturating_add(1),
            referred: entities
                .values()
                .flat_map(|entity| parse_refs_outside_strings(entity.attrs_str()))
                .filter(|&id| id > last)
                .collect(),
        }
    }

    fn take(&mut self) -> Option<u64> {
        while self.referred.contains(&self.next) {
            self.next = self.next.checked_add(1)?;
        }
        let id = self.next;
        self.next = id.checked_add(1)?;
        Some(id)
    }
}

impl Added<'_, '_> {
    fn add(&mut self, kind: EntityKind, attrs: String, pos: usize) -> Result<u64, IoError> {
        ensure_limit(
            "STEP entities",
            self.entities.len().saturating_add(1),
            self.limit,
        )?;
        let free = self
            .free
            .get_or_insert_with(|| FreeNumbers::of(self.entities));
        let id = free.take().ok_or(IoError::LimitExceeded {
            resource: "STEP entities",
            limit: self.limit,
            actual: usize::MAX,
        })?;
        self.entities.insert(
            id,
            StepEntity {
                kind,
                type_raw: Cow::Borrowed(kind.as_str()),
                attrs: Cow::Owned(attrs),
                pos,
            },
        );
        Ok(id)
    }
}

/// Rewrite every form named above that `entities` holds, and report the faces
/// that no body and no shape representation owns while others do.
///
/// The kinds of entities must have been restated ([`restate_kinds`]).
///
/// # Errors
///
/// Returns [`IoError::ParseError`] for a malformed form and
/// [`IoError::LimitExceeded`] where the rewritten file passes the entity
/// limit.
pub(super) fn restate_bodies(
    entities: &mut Entities<'_>,
    limits: ImportLimits,
) -> Result<Option<StepImportDiagnostic>, IoError> {
    let mut added = Added {
        entities,
        free: None,
        limit: limits.max_model_entities,
    };
    restate_poly_loops(&mut added)?;
    own_loose_faces(&mut added)
}

/// Give entities that are laid out exactly as one the builders read its kind,
/// and those of several kinds the form of one ([`restate_complex`]). None is
/// added.
///
/// # Errors
///
/// Returns [`IoError::UnsupportedEntity`] for a face without a surface of its
/// own.
pub(super) fn restate_kinds(entities: &mut Entities<'_>) -> Result<(), IoError> {
    for (id, entity) in entities.iter_mut() {
        if entity.is_complex() {
            restate_complex(entity);
            continue;
        }
        if entity.kind != EntityKind::Unknown {
            continue;
        }
        let kind = match entity.type_str().to_ascii_uppercase().as_str() {
            "FACETED_BREP" => EntityKind::ManifoldSolidBrep,
            "FACETED_BREP_AND_BREP_WITH_VOIDS" => EntityKind::BrepWithVoids,
            "FACE_SURFACE" => EntityKind::AdvancedFace,
            "CONNECTED_FACE_SET" => EntityKind::OpenShell,
            "FACE_BASED_SURFACE_MODEL" => EntityKind::ShellBasedSurfaceModel,
            name if UNREAD_FACES.contains(&name) => {
                return Err(IoError::UnsupportedEntity {
                    entity: format!("{} #{id}", diagnostic_entity_type(entity)),
                });
            }
            _ => continue,
        };
        entity.kind = kind;
        entity.type_raw = Cow::Borrowed(kind.as_str());
    }
    Ok(())
}

/// State a shape representation, a geometric set or a mapped item that is an
/// instance of several kinds as one of the plain kind.
///
/// A file may write `(GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION()
/// REPRESENTATION('',(#1),#2) SHAPE_REPRESENTATION())` for a representation
/// of that one kind. Whatever looks for representations, for what they list
/// and for what they declare looks for plain instances. A drawing that is a
/// shape as well stays one.
fn restate_complex(entity: &mut StepEntity<'_>) {
    let attrs = entity.attrs_str();
    // Keywords may be in lower case, and have the same length then.
    let upper = attrs.to_ascii_uppercase();
    let component = |name: &str| {
        let group = find_exact_composite_component(&upper, name)?;
        let start = (group.as_ptr() as usize).checked_sub(upper.as_ptr() as usize)?;
        attrs.get(start..start.checked_add(group.len())?)
    };
    let (kind, name, group) = if upper.contains("SHAPE_REPRESENTATION")
        && SHAPES.iter().any(|name| component(name).is_some())
        && component("DRAUGHTING_MODEL").is_none()
    {
        // What a representation lists is an attribute of that kind. Where it
        // is not stated there the readers say so.
        let group = component("REPRESENTATION").unwrap_or_default();
        (
            EntityKind::ShapeRepresentation,
            "SHAPE_REPRESENTATION",
            group,
        )
    } else if upper.contains("GEOMETRIC_")
        && let Some(name) = SETS.into_iter().rfind(|name| component(name).is_some())
    {
        let lists = |group: &&str| group.contains('#');
        let group = SETS.iter().filter_map(|name| component(name)).find(lists);
        (EntityKind::Unknown, name, group.unwrap_or("()"))
    } else if let Some(group) = component("MAPPED_ITEM") {
        (EntityKind::Unknown, "MAPPED_ITEM", group)
    } else {
        return;
    };
    // The name stands with `REPRESENTATION_ITEM`, unless it does not.
    let first = split_attr_slots(group).into_iter().next();
    let stated = if matches!(first, Some(AttrSlot::List(_) | AttrSlot::Ref(_))) {
        format!("'',{group})")
    } else {
        format!("{group})")
    };
    entity.kind = kind;
    entity.type_raw = Cow::Borrowed(name);
    entity.attrs = Cow::Owned(stated);
}

/// The references of the list in attribute 1.
fn members(id: u64, entity: &StepEntity<'_>) -> Result<Vec<u64>, IoError> {
    let slots = split_attr_slots(&entity.attrs);
    let Some(AttrSlot::List(list)) = slots.get(1) else {
        return Err(IoError::ParseError {
            reason: format!("{} #{id} has no list", diagnostic_entity_type(entity)),
        });
    };
    exact_reference_list(list).map_err(|reason| IoError::ParseError {
        reason: format!("{} #{id}: {reason}", diagnostic_entity_type(entity)),
    })
}

/// Write every `POLY_LOOP` as an `EDGE_LOOP` of straight edges.
///
/// Loops meet where they name the same point, or points with the same
/// coordinates: the same vertex, and between two of them the same edge.
fn restate_poly_loops(added: &mut Added<'_, '_>) -> Result<(), IoError> {
    let loops: BTreeSet<u64> = added
        .entities
        .iter()
        .filter(|(_, entity)| is_instance_of_any(entity, &["POLY_LOOP"]) && !entity.is_complex())
        .map(|(&id, _)| id)
        .collect();
    let mut vertices: HashMap<[u64; 3], u64> = HashMap::new();
    let mut edges: HashMap<(u64, u64), u64> = HashMap::new();
    for loop_id in loops {
        let entity = &added.entities[&loop_id];
        let pos = entity.pos;
        let mut corners: Vec<(u64, u64, [f64; 3])> = Vec::new();
        for point in members(loop_id, entity)? {
            let place = added
                .entities
                .get(&point)
                .filter(|entity| entity.kind == EntityKind::CartesianPoint)
                .and_then(|entity| real_triple_attribute(&entity.attrs))
                .ok_or_else(|| IoError::ParseError {
                    reason: format!("POLY_LOOP #{loop_id} names #{point}, which is no 3D point"),
                })?;
            // Negative zero is the same place.
            let key = place.map(|value| (value + 0.0).to_bits());
            let vertex = if let Some(&vertex) = vertices.get(&key) {
                vertex
            } else {
                let vertex = added.add(EntityKind::VertexPoint, format!("'',#{point})"), pos)?;
                vertices.insert(key, vertex);
                vertex
            };
            if corners.last().is_none_or(|&(_, last, _)| last != vertex) {
                corners.push((point, vertex, place));
            }
        }
        while corners.len() > 1 && corners[0].1 == corners[corners.len() - 1].1 {
            corners.pop();
        }
        if corners.len() < 3 {
            return Err(IoError::ParseError {
                reason: format!("POLY_LOOP #{loop_id} has fewer than three corners"),
            });
        }
        let mut uses = String::new();
        for index in 0..corners.len() {
            let (from, to) = (corners[index], corners[(index + 1) % corners.len()]);
            let forward = from.1 < to.1;
            let (start, end) = if forward { (from, to) } else { (to, from) };
            let edge = if let Some(&edge) = edges.get(&(start.1, end.1)) {
                edge
            } else {
                let edge = straight_edge(added, start, end, pos)?;
                edges.insert((start.1, end.1), edge);
                edge
            };
            let sense = if forward { ".T." } else { ".F." };
            let oriented = added.add(
                EntityKind::OrientedEdge,
                format!("'',*,*,#{edge},{sense})"),
                pos,
            )?;
            if !uses.is_empty() {
                uses.push(',');
            }
            // Writing to a string cannot fail.
            let _ = write!(uses, "#{oriented}");
        }
        if let Some(entity) = added.entities.get_mut(&loop_id) {
            entity.kind = EntityKind::EdgeLoop;
            entity.type_raw = Cow::Borrowed(EntityKind::EdgeLoop.as_str());
            entity.attrs = Cow::Owned(format!("'',({uses}))"));
        }
    }
    Ok(())
}

/// The `EDGE_CURVE` on the line from one corner to another, each given as its
/// point, vertex and place.
fn straight_edge(
    added: &mut Added<'_, '_>,
    start: (u64, u64, [f64; 3]),
    end: (u64, u64, [f64; 3]),
    pos: usize,
) -> Result<u64, IoError> {
    let way = [0, 1, 2].map(|k| end.2[k] - start.2[k]);
    let length = way[0].hypot(way[1]).hypot(way[2]);
    if !(length.is_finite() && length > 0.0) {
        return Err(IoError::ParseError {
            reason: format!("no line joins points #{} and #{}", start.0, end.0),
        });
    }
    let [x, y, z] = way.map(|value| value / length);
    let direction = added.add(
        EntityKind::Direction,
        format!("'',({x:.17E},{y:.17E},{z:.17E}))"),
        pos,
    )?;
    let vector = added.add(
        EntityKind::Vector,
        format!("'',#{direction},{length:.17E})"),
        pos,
    )?;
    let line = added.add(EntityKind::Line, format!("'',#{},#{vector})", start.0), pos)?;
    added.add(
        EntityKind::EdgeCurve,
        format!("'',#{},#{},#{line},.T.)", start.1, end.1),
        pos,
    )
}

/// Give the shells and faces no body owns a surface model of their own.
///
/// Those a shape representation lists, by themselves or in a geometric set,
/// join one it lists too, so they are placed with it. Those nothing lists are
/// read only where the file states no body at all: beside one they may be
/// leftovers, and are reported instead.
fn own_loose_faces(added: &mut Added<'_, '_>) -> Result<Option<StepImportDiagnostic>, IoError> {
    let shells: BTreeMap<u64, Vec<u64>> = added
        .entities
        .iter()
        .filter(|(_, entity)| {
            matches!(entity.kind, EntityKind::OpenShell | EntityKind::ClosedShell)
        })
        .map(|(&id, entity)| Ok((id, members(id, entity)?)))
        .collect::<Result<_, IoError>>()?;
    let mut owned_shells: HashSet<u64> = HashSet::new();
    let mut has_bodies = false;
    for (&id, entity) in added.entities.iter() {
        if is_solid_brep(entity) {
            has_bodies = true;
            owned_shells.extend(solid_shells(added.entities, entity));
        } else if is_sheet_model(entity) {
            has_bodies = true;
            owned_shells.extend(members(id, entity)?);
        }
    }
    let faces_of = |shells_in: &HashSet<u64>| -> HashSet<u64> {
        shells_in
            .iter()
            .filter_map(|shell| shells.get(shell))
            .flatten()
            .copied()
            .collect()
    };
    let mut owned_faces = faces_of(&owned_shells);

    // Listed directly. A face or shell goes to the first that lists it, so
    // each item is looked at once.
    let representations: BTreeSet<u64> = added
        .entities
        .iter()
        .filter(|(_, entity)| representation_items(entity).is_some())
        .map(|(&id, _)| id)
        .collect();
    let mut listed = Listed::default();
    for representation in representations {
        let Some(Ok(items)) = representation_items(&added.entities[&representation]) else {
            continue;
        };
        let items = listed.open(added.entities, items);
        let mut own = Vec::new();
        let mut loose = Vec::new();
        for item in items {
            match added.entities.get(&item).map(|entity| entity.kind) {
                Some(EntityKind::OpenShell | EntityKind::ClosedShell)
                    if owned_shells.insert(item) =>
                {
                    own.push(item);
                }
                Some(EntityKind::AdvancedFace) if owned_faces.insert(item) => loose.push(item),
                _ => {}
            }
        }
        for shell in &own {
            owned_faces.extend(shells.get(shell).into_iter().flatten().copied());
        }
        let Some(model) = surface_model(added, own, &loose)? else {
            continue;
        };
        has_bodies = true;
        if let Some(entity) = added.entities.get_mut(&representation) {
            list_item(entity, model);
        }
    }

    // Listed nowhere.
    let unowned: Vec<u64> = shells
        .keys()
        .filter(|shell| !owned_shells.contains(shell))
        .copied()
        .collect();
    let in_unowned = faces_of(&unowned.iter().copied().collect());
    let stray: BTreeSet<u64> = added
        .entities
        .iter()
        .filter(|(id, entity)| entity.kind == EntityKind::AdvancedFace && !owned_faces.contains(id))
        .map(|(&id, _)| id)
        .collect();
    let Some(&first) = stray.first() else {
        return Ok(None);
    };
    if has_bodies {
        return Ok(Some(StepImportDiagnostic::FacesNotListed {
            face_entity: first,
            face_count: stray.len(),
        }));
    }
    let loose: Vec<u64> = stray
        .difference(&in_unowned.into_iter().collect())
        .copied()
        .collect();
    surface_model(added, unowned, &loose)?;
    Ok(None)
}

/// The shells a solid names, oriented ones resolved to what they orient, in
/// its order.
pub(super) fn solid_shells(entities: &Entities<'_>, solid: &StepEntity<'_>) -> Vec<u64> {
    let mut found = Vec::new();
    let mut pending = Vec::new();
    let texts = if solid.is_complex() {
        ["MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS"]
            .iter()
            .filter_map(|name| find_exact_composite_component(&solid.attrs, name))
            .collect()
    } else {
        vec![solid.attrs_str()]
    };
    for text in texts {
        for slot in split_attr_slots(text) {
            match slot {
                AttrSlot::Ref(id) => pending.push(id),
                AttrSlot::List(list) => {
                    pending.extend(exact_reference_list(list).unwrap_or_default());
                }
                _ => {}
            }
        }
    }
    let mut seen = HashSet::new();
    while let Some(id) = pending.pop() {
        if !seen.insert(id) {
            continue;
        }
        let Some(entity) = entities.get(&id) else {
            continue;
        };
        if entity.kind == EntityKind::OrientedClosedShell {
            pending.extend(
                split_attr_slots(&entity.attrs)
                    .get(2)
                    .and_then(AttrSlot::as_ref_id),
            );
        } else {
            found.push(id);
        }
    }
    found.reverse();
    found
}

/// A surface model of `shells`, and of one more shell of `faces`.
fn surface_model(
    added: &mut Added<'_, '_>,
    mut shells: Vec<u64>,
    faces: &[u64],
) -> Result<Option<u64>, IoError> {
    let list = |ids: &[u64]| {
        let ids: Vec<String> = ids.iter().map(|id| format!("#{id}")).collect();
        format!("'',({}))", ids.join(","))
    };
    if let Some(pos) = faces
        .first()
        .and_then(|face| added.entities.get(face))
        .map(|entity| entity.pos)
    {
        shells.push(added.add(EntityKind::OpenShell, list(faces), pos)?);
    }
    let Some(pos) = shells
        .first()
        .and_then(|shell| added.entities.get(shell))
        .map(|entity| entity.pos)
    else {
        return Ok(None);
    };
    added
        .add(EntityKind::ShellBasedSurfaceModel, list(&shells), pos)
        .map(Some)
}

/// Where in the attributes the list of attribute 1 stands.
fn list_place(attrs: &str) -> Option<std::ops::Range<usize>> {
    let slots = split_attr_slots(attrs);
    let Some(AttrSlot::List(list)) = slots.get(1) else {
        return None;
    };
    // The list is a part of the attributes.
    let start = (list.as_ptr() as usize).checked_sub(attrs.as_ptr() as usize)?;
    Some(start..start.checked_add(list.len())?)
}

/// Take `gone` out of the list of attribute 1.
pub(super) fn strike(entity: &mut StepEntity<'_>, gone: &HashSet<u64>) {
    let attrs = entity.attrs_str();
    let Some(place) = list_place(attrs) else {
        return;
    };
    let Some(ids) = attrs
        .get(place.clone())
        .and_then(|list| exact_reference_list(list).ok())
        .filter(|ids| ids.iter().any(|id| gone.contains(id)))
    else {
        return;
    };
    let left: Vec<String> = ids
        .iter()
        .filter(|id| !gone.contains(id))
        .map(|id| format!("#{id}"))
        .collect();
    let stated = format!(
        "{}({}){}",
        &attrs[..place.start],
        left.join(","),
        &attrs[place.end..]
    );
    entity.attrs = Cow::Owned(stated);
}

/// Append `item` to the item list of a representation.
fn list_item(representation: &mut StepEntity<'_>, item: u64) {
    let attrs = representation.attrs_str();
    let Some(close) = list_place(attrs)
        .and_then(|place| attrs.get(..place.end))
        .and_then(|head| head.rfind(')'))
    else {
        return;
    };
    let head = attrs[..close].trim_end().trim_end_matches(',');
    let separator = if head.ends_with('(') { "" } else { "," };
    let stated = format!("{head}{separator}#{item}{}", &attrs[close..]);
    representation.attrs = Cow::Owned(stated);
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::super::parse_step_entities;
    use super::*;

    /// What is added to restate a polygon takes none of the numbers that
    /// anything refers to, and a reference to nothing stays one.
    #[test]
    fn nothing_added_takes_a_number_the_file_refers_to() {
        let text = "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n\
             #1=CARTESIAN_POINT('',(0.,0.,0.));\n\
             #2=CARTESIAN_POINT('',(1.,0.,0.));\n\
             #3=CARTESIAN_POINT('',(0.,1.,0.));\n\
             #4=POLY_LOOP('',(#1,#2,#3));\n\
             #5=STYLED_ITEM('#8',(#6,#7),#9);\n\
             #10=STYLED_ITEM('',(#11,#13),#18446744073709551615);\n\
             ENDSEC;\nEND-ISO-10303-21;\n";
        let limits = ImportLimits::default();
        let mut entities = parse_step_entities(text, limits).unwrap();
        let stated = entities.len();
        restate_bodies(&mut entities, limits).unwrap();
        // Three vertices, three edges with what they rest on, three uses.
        assert_eq!(entities.len(), stated + 3 + 3 * 4 + 3);
        for missing in [6, 7, 9, 11, 13, u64::MAX] {
            assert!(!entities.contains_key(&missing), "#{missing}");
        }
        assert!(entities.contains_key(&12) && entities.contains_key(&14));
    }
}
