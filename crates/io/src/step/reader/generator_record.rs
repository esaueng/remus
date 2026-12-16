//! Reading the Remus surface-generator property
//! ([`crate::step::generator_record`]) back to the surfaces it names.
//!
//! The index is built once per import from the parsed entities and never
//! fails: a chain that is incomplete, ambiguous or malformed anywhere (a
//! foreign file reusing the names, an edited payload, two declarations
//! naming one surface, however well formed either payload is) contributes
//! nothing, and the surface it would have named imports unrecorded, as
//! before. A record found here is still untrusted: the
//! builder attaches it only once it regenerates the imported net
//! ([`crate::step::generator_record::attach_verified`]).

use std::collections::{HashMap, HashSet};

use remus_math::nurbs::generator::SurfaceGenerator;

use super::{
    AttrSlot, AttrSlotSpans, EntityKind, StepEntity, attr_text_value, exact_reference_list,
    find_exact_composite_component, parse_refs, split_attr_slots, step_string_inner,
};
use crate::step::generator_record::{ASSIGNMENT, PROPERTY_NAME, decode};

/// The one value seen for each key, `None` for a key seen more than once.
type Unique = HashMap<u64, Option<u64>>;

fn note(unique: &mut Unique, key: u64, value: u64) {
    unique
        .entry(key)
        .and_modify(|seen| *seen = None)
        .or_insert(Some(value));
}

/// The only member of `entity`'s reference list at `slot`, if it has
/// exactly one.
fn only_item(entity: &StepEntity<'_>, slot: usize) -> Option<u64> {
    let slots = split_attr_slots(&entity.attrs);
    let Some(AttrSlot::List(list)) = slots.get(slot) else {
        return None;
    };
    match exact_reference_list(list).ok()?.as_slice() {
        [item] => Some(*item),
        _ => None,
    }
}

/// Whether `entity` is a B-spline surface, simple or complex: the only
/// surfaces a record is written for.
fn is_bspline_surface(entity: &StepEntity<'_>) -> bool {
    matches!(
        entity.kind,
        EntityKind::BSplineSurfaceWithKnots | EntityKind::BSplineSurface
    ) || (entity.is_complex()
        && find_exact_composite_component(&entity.attrs, "B_SPLINE_SURFACE").is_some())
}

/// Whether the `SHAPE_DEFINITION_REPRESENTATION` `#link` can only be a
/// generator record's assignment, so that a reader that finds its
/// definition gone (metadata cleanup that removed a record's assignment)
/// may skip it without losing product geometry. Its representation must be
/// a `SHAPE_REPRESENTATION` whose one item is a B-spline surface, and
/// nothing else in the file may reference that representation: no
/// representation relationship of any kind, map, other definition link or
/// context-dependent shape representation could then carry geometry
/// through it. Fail closed: any other dangling link refuses as before, and
/// so does one whose representation is mentioned anywhere else, even
/// inside a string.
pub(super) fn is_record_geometry_link(entities: &HashMap<u64, StepEntity<'_>>, link: u64) -> bool {
    let Some(geometry) = entities.get(&link).and_then(|link| {
        split_attr_slots(&link.attrs)
            .get(1)
            .and_then(AttrSlot::as_ref_id)
    }) else {
        return false;
    };
    let surface = entities
        .get(&geometry)
        .filter(|representation| representation.kind == EntityKind::ShapeRepresentation)
        .and_then(|representation| only_item(representation, 1))
        .and_then(|item| entities.get(&item));
    surface.is_some_and(is_bspline_surface)
        && !entities
            .iter()
            .any(|(&id, entity)| id != link && parse_refs(&entity.attrs).contains(&geometry))
}

/// The text of `entity`'s attribute `slot` when that attribute is exactly
/// one string literal, with nothing before or after it (`'a' 0` is not).
fn exact_text(entity: &StepEntity<'_>, slot: usize) -> Option<String> {
    let raw = AttrSlotSpans::new(&entity.attrs).nth(slot)?.trim();
    let inner = step_string_inner(raw);
    (raw.len() >= 2 && raw.starts_with('\'') && raw.len() == inner.len() + 2)
        .then(|| attr_text_value(inner))
}

/// Every surface entity the file assigns exactly one generator declaration
/// whose payload is a well-formed record, with that record. A surface that
/// any second declaration reaches, through any assignment, link and
/// representation item, valid or not, is left out whatever either payload
/// holds: declarations are counted before any chain or payload is checked,
/// so no malformed or broken copy can make another one look unique.
pub(super) fn surface_generator_records(
    entities: &HashMap<u64, StepEntity<'_>>,
) -> HashMap<u64, SurfaceGenerator> {
    // Each declaration: the record property and its aspect.
    let mut declarations = Vec::new();
    let mut assignments = Unique::new();
    // Each definition's one representation, `None` when a definition is
    // linked more than once or by a link whose representation does not
    // parse; and how many links name each representation.
    let mut shapes = Unique::new();
    let mut uses: HashMap<u64, usize> = HashMap::new();
    // Every assignment of each aspect and every representation each
    // definition is linked to, unfiltered, for counting declarations.
    let mut all_assignments: HashMap<u64, Vec<u64>> = HashMap::new();
    let mut all_links: HashMap<u64, Vec<u64>> = HashMap::new();
    for (&id, entity) in entities {
        match entity.kind {
            EntityKind::PropertyDefinition => {
                let slots = split_attr_slots(&entity.attrs);
                let Some(aspect) = slots.get(2).and_then(AttrSlot::as_ref_id) else {
                    continue;
                };
                if slots
                    .first()
                    .is_some_and(|name| name.text_equals(PROPERTY_NAME))
                {
                    declarations.push((id, aspect));
                } else if slots
                    .get(1)
                    .is_some_and(|text| text.text_equals(ASSIGNMENT))
                {
                    note(&mut assignments, aspect, id);
                    all_assignments.entry(aspect).or_default().push(id);
                }
            }
            EntityKind::ShapeDefinitionRepresentation => {
                let slots = split_attr_slots(&entity.attrs);
                let shape = slots.get(1).and_then(AttrSlot::as_ref_id);
                if let Some(shape) = shape {
                    *uses.entry(shape).or_default() += 1;
                }
                if let Some(definition) = slots.first().and_then(AttrSlot::as_ref_id) {
                    match shape {
                        Some(shape) => {
                            note(&mut shapes, definition, shape);
                            all_links.entry(definition).or_default().push(shape);
                        }
                        None => {
                            shapes.insert(definition, None);
                        }
                    }
                }
            }
            _ => {}
        }
    }

    // How many declarations reach each surface by any path: every
    // assignment of the aspect, every link of each assignment and every item
    // of each linked representation, whatever their types.
    let mut reached: HashMap<u64, usize> = HashMap::new();
    for &(_, aspect) in &declarations {
        let mut surfaces = HashSet::new();
        for assignment in all_assignments.get(&aspect).into_iter().flatten() {
            for representation in all_links.get(assignment).into_iter().flatten() {
                let Some(representation) = entities.get(representation) else {
                    continue;
                };
                match split_attr_slots(&representation.attrs).get(1) {
                    Some(AttrSlot::List(items)) => surfaces.extend(parse_refs(items)),
                    Some(AttrSlot::Ref(item)) => {
                        surfaces.insert(*item);
                    }
                    _ => {}
                }
            }
        }
        for surface in surfaces {
            *reached.entry(surface).or_default() += 1;
        }
    }

    let kind = |id: u64, kind: EntityKind| entities.get(&id).filter(|entity| entity.kind == kind);
    declarations
        .into_iter()
        .filter_map(|(property, aspect)| {
            kind(aspect, EntityKind::ShapeAspect)?;
            let surface = assignments
                .get(&aspect)
                .copied()
                .flatten()
                .and_then(|assignment| shapes.get(&assignment).copied().flatten())
                .filter(|geometry| uses.get(geometry) == Some(&1))
                .and_then(|geometry| kind(geometry, EntityKind::ShapeRepresentation))
                .and_then(|geometry| only_item(geometry, 1))?;
            if reached.get(&surface) != Some(&1) {
                return None;
            }
            let payload = exact_text(entities.get(&property)?, 1)?;
            Some((surface, decode(&payload)?))
        })
        .collect()
}
