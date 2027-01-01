//! Placed shape representations that hold no body: a sketch, a wire, loose
//! points.
//!
//! Exporters give what is left over beside a solid a product of its own and
//! place it in the assembly like a part. Its representation is none of those
//! bodies are read from, and a relationship that places an unknown one is
//! refused: what it holds would vanish unread. Where it holds only points,
//! curves, axes and sets of them nothing vanishes but those, and the import
//! says so.
//!
//! That is only so where nothing else belongs to the component. So everything
//! the file links to it is looked at, whatever says so:
//!
//! - The representations the product graph takes for its shape
//!   ([`super::links`]) share its place. They may list bodies, which are then
//!   read and placed with it.
//! - Every other link is one the graph does not follow, so a body behind it
//!   would be left out or stand in the wrong place. What states properties of
//!   the component, or of an aspect or a use of it, may have a representation
//!   without a body; any other link leaves the component refused.
//!
//! Only what is on a list of kinds counts as known. Anything else, a surface,
//! a face, a body no reader builds, a kind that is not known, or a record that
//! states more than one of these kinds does, leaves the relationship refused.

use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use super::links::{Links, Relationship, SHAPE_REPRESENTATIONS, is_transformed};
use super::structure::{is_product_definition, is_shape_representation};
use super::wording::{GENERAL, is_any_of, is_nothing_but, stated_as};
use super::{
    AttrSlot, StepEntity, StepImportDiagnostic, bodies_representation, exact_reference_list,
    parse_refs_outside_strings, split_attr_slots,
};

type Entities<'a> = HashMap<u64, StepEntity<'a>>;

/// Points, curves and axes.
const GEOMETRY: [&str; 47] = [
    "POINT",
    "CARTESIAN_POINT",
    "POINT_ON_CURVE",
    "POINT_ON_SURFACE",
    "POINT_REPLICA",
    "CYLINDRICAL_POINT",
    "POLAR_POINT",
    "SPHERICAL_POINT",
    "DEGENERATE_PCURVE",
    "EVALUATED_DEGENERATE_PCURVE",
    "CURVE",
    "LINE",
    "CONIC",
    "CIRCLE",
    "ELLIPSE",
    "HYPERBOLA",
    "PARABOLA",
    "CLOTHOID",
    "CIRCULAR_INVOLUTE",
    "BOUNDED_CURVE",
    "POLYLINE",
    "TRIMMED_CURVE",
    "COMPOSITE_CURVE",
    "COMPOSITE_CURVE_ON_SURFACE",
    "BOUNDARY_CURVE",
    "OUTER_BOUNDARY_CURVE",
    "B_SPLINE_CURVE",
    "B_SPLINE_CURVE_WITH_KNOTS",
    "BEZIER_CURVE",
    "UNIFORM_CURVE",
    "QUASI_UNIFORM_CURVE",
    "RATIONAL_B_SPLINE_CURVE",
    "CURVE_REPLICA",
    "OFFSET_CURVE_2D",
    "OFFSET_CURVE_3D",
    "PCURVE",
    "BOUNDED_PCURVE",
    "SURFACE_CURVE",
    "BOUNDED_SURFACE_CURVE",
    "INTERSECTION_CURVE",
    "SEAM_CURVE",
    "DIRECTION",
    "VECTOR",
    "PLACEMENT",
    "AXIS1_PLACEMENT",
    "AXIS2_PLACEMENT_2D",
    "AXIS2_PLACEMENT_3D",
];

/// Vertices, edges and wires: what they are made of decides.
const TOPOLOGY: [&str; 20] = [
    "VERTEX",
    "VERTEX_POINT",
    "EDGE",
    "EDGE_CURVE",
    "ORIENTED_EDGE",
    "SUBEDGE",
    "PATH",
    "OPEN_PATH",
    "ORIENTED_PATH",
    "LOOP",
    "VERTEX_LOOP",
    "EDGE_LOOP",
    "POLY_LOOP",
    "CONNECTED_EDGE_SET",
    "CONNECTED_EDGE_SUB_SET",
    "VERTEX_SHELL",
    "WIRE_SHELL",
    "EDGE_BASED_WIREFRAME_MODEL",
    "SHELL_BASED_WIREFRAME_MODEL",
    "WIREFRAME_MODEL",
];

/// Sets of points, curves and surfaces: what they hold decides.
const SETS: [&str; 2] = ["GEOMETRIC_SET", "GEOMETRIC_CURVE_SET"];

/// What a property may be stated by, beside points: numbers and words.
const MEASURES: [&str; 14] = [
    "MEASURE_REPRESENTATION_ITEM",
    "DESCRIPTIVE_REPRESENTATION_ITEM",
    "VALUE_REPRESENTATION_ITEM",
    "MEASURE_WITH_UNIT",
    "LENGTH_MEASURE_WITH_UNIT",
    "AREA_MEASURE_WITH_UNIT",
    "VOLUME_MEASURE_WITH_UNIT",
    "MASS_MEASURE_WITH_UNIT",
    "PLANE_ANGLE_MEASURE_WITH_UNIT",
    "RATIO_MEASURE_WITH_UNIT",
    "TIME_MEASURE_WITH_UNIT",
    "THERMODYNAMIC_TEMPERATURE_MEASURE_WITH_UNIT",
    "DERIVED_UNIT",
    "QUALIFIED_REPRESENTATION_ITEM",
];

/// What says something of a product, an occurrence of one, or an aspect of
/// its shape, and may have a representation to say it with.
const PROPERTIES: [&str; 3] = [
    "PRODUCT_DEFINITION_SHAPE",
    "PROPERTY_DEFINITION",
    "SHAPE_ASPECT",
];

/// What gives one of [`PROPERTIES`] its representation.
const PROPERTY_LINKS: [&str; 2] = [
    "PROPERTY_DEFINITION_REPRESENTATION",
    "SHAPE_DEFINITION_REPRESENTATION",
];

/// What refers to what belongs to a component, and links nothing to it that
/// has a shape: names, approvals and the like, and that another representation
/// shows it. References to documents are not among them, as the shape of a
/// component may be in one.
const NO_LINKS: [&str; 29] = [
    "REPRESENTATION_MAP",
    "GENERAL_PROPERTY_ASSOCIATION",
    "ID_ATTRIBUTE",
    "NAME_ATTRIBUTE",
    "DESCRIPTION_ATTRIBUTE",
    "PRESENTATION_LAYER_ASSIGNMENT",
    "PRODUCT_RELATED_PRODUCT_CATEGORY",
    "PRODUCT_DEFINITION_CONTEXT_ASSOCIATION",
    "APPLIED_APPROVAL_ASSIGNMENT",
    "APPLIED_CERTIFICATION_ASSIGNMENT",
    "APPLIED_CLASSIFICATION_ASSIGNMENT",
    "APPLIED_CONTRACT_ASSIGNMENT",
    "APPLIED_DATE_ASSIGNMENT",
    "APPLIED_DATE_AND_TIME_ASSIGNMENT",
    "APPLIED_EFFECTIVITY_ASSIGNMENT",
    "APPLIED_EVENT_OCCURRENCE_ASSIGNMENT",
    "APPLIED_GROUP_ASSIGNMENT",
    "APPLIED_IDENTIFICATION_ASSIGNMENT",
    "APPLIED_NAME_ASSIGNMENT",
    "APPLIED_ORGANIZATION_ASSIGNMENT",
    "APPLIED_ORGANIZATIONAL_PROJECT_ASSIGNMENT",
    "APPLIED_PERSON_AND_ORGANIZATION_ASSIGNMENT",
    "APPLIED_SECURITY_CLASSIFICATION_ASSIGNMENT",
    "CC_DESIGN_APPROVAL",
    "CC_DESIGN_CERTIFICATION",
    "CC_DESIGN_CONTRACT",
    "CC_DESIGN_DATE_AND_TIME_ASSIGNMENT",
    "CC_DESIGN_PERSON_AND_ORGANIZATION_ASSIGNMENT",
    "CC_DESIGN_SECURITY_CLASSIFICATION",
];

const OCCURRENCE: &str = "NEXT_ASSEMBLY_USAGE_OCCURRENCE";
const PRODUCT: &str = "PRODUCT";

const FORMATIONS: [&str; 2] = [
    "PRODUCT_DEFINITION_FORMATION",
    "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE",
];

const DEFINITION: &str = "PRODUCT_DEFINITION";

/// The representations an assembly of the file places, or places something in,
/// that no body can be read from, as far as they hold none.
#[derive(Default)]
pub(super) struct WithoutBody {
    /// All of them.
    pub(super) representations: HashSet<u64>,
    /// Those not joined to one that holds a body of the same part.
    left_out: BTreeSet<u64>,
}

impl WithoutBody {
    /// What the import leaves out with them.
    pub(super) fn report(&self) -> Option<StepImportDiagnostic> {
        Some(StepImportDiagnostic::ComponentsWithoutBody {
            representation_entity: *self.left_out.first()?,
            representation_count: self.left_out.len(),
        })
    }

    /// Those of the file, in which `bodies` are the bodies that are read.
    ///
    /// Each entity is looked at once in every role it has, however many list
    /// it or are linked to it.
    pub(super) fn of(entities: &Entities<'_>, bodies: &HashSet<u64>) -> Self {
        let asked: BTreeSet<u64> = entities
            .values()
            .filter(|entity| is_transformed(entity))
            .filter_map(Relationship::of)
            .flat_map(|relationship| relationship.ends())
            .flatten()
            .collect::<BTreeSet<u64>>()
            .into_iter()
            .filter(|representation| {
                entities.get(representation).is_some_and(|entity| {
                    is_shape_representation(entity)
                        && bodies_representation(entity, bodies).is_none()
                })
            })
            .collect();
        if asked.is_empty() {
            return Self::default();
        }
        // Where the graph cannot be read nobody knows what belongs together.
        let Some(file) = File::of(entities, bodies) else {
            return Self::default();
        };

        let start = asked.iter().map(|&id| Node {
            id,
            role: Role::Shape,
        });
        let mut met_by: HashMap<Node, Vec<Node>> = HashMap::new();
        let mut in_doubt = Vec::new();
        let mut with_body = Vec::new();
        let mut pending: Vec<Node> = start.collect();
        let mut seen: HashSet<Node> = pending.iter().copied().collect();
        let mut leads_to = Vec::new();
        while let Some(node) = pending.pop() {
            leads_to.clear();
            match file.look_at(node, &mut leads_to) {
                None => {
                    in_doubt.push(node);
                    continue;
                }
                Some(Holds::Body) => with_body.push(node),
                Some(Holds::NoBody) => {}
            }
            for &next in &leads_to {
                #[cfg(test)]
                tests::record_step();
                met_by.entry(next).or_default().push(node);
                if seen.insert(next) {
                    pending.push(next);
                }
            }
        }
        let in_doubt = all_that_meet(in_doubt, &met_by);
        let with_body = all_that_meet(with_body, &met_by);
        let is_among = |nodes: &HashSet<Node>, id: u64| {
            nodes.contains(&Node {
                id,
                role: Role::Shape,
            })
        };
        let representations: HashSet<u64> = asked
            .into_iter()
            .filter(|&representation| !is_among(&in_doubt, representation))
            .collect();
        Self {
            left_out: representations
                .iter()
                .copied()
                .filter(|&representation| !is_among(&with_body, representation))
                .collect(),
            representations,
        }
    }
}

/// `found`, and everything that leads to one of them.
fn all_that_meet(found: Vec<Node>, met_by: &HashMap<Node, Vec<Node>>) -> HashSet<Node> {
    let mut all: HashSet<Node> = found.iter().copied().collect();
    let mut pending = found;
    while let Some(node) = pending.pop() {
        for &by in met_by.get(&node).into_iter().flatten() {
            #[cfg(test)]
            tests::record_step();
            if all.insert(by) {
                pending.push(by);
            }
        }
    }
    all
}

/// An entity that belongs to a component, and what as.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct Node {
    id: u64,
    role: Role,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum Role {
    /// A representation of its shape, placed with it.
    Shape,
    /// A representation of what belongs to it and is not placed with it.
    OtherShape,
    /// The representation of a property.
    OfProperty,
    /// A product definition it is the shape of.
    Definition,
    /// One that is not placed with it.
    OtherDefinition,
    /// Where it is used.
    Occurrence,
    /// One of [`PROPERTIES`].
    Property,
    /// What it is a definition of.
    Product,
    /// What a representation or a set lists.
    Item,
}

/// What was found in an entity, apart from what it leads to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Holds {
    /// A body that is read and placed with the component.
    Body,
    NoBody,
}

/// A file with its links looked up.
struct File<'e, 'a> {
    entities: &'e Entities<'a>,
    bodies: &'e HashSet<u64>,
    links: Links,
    /// The definitions each representation is the shape of, and the
    /// representations of each definition.
    shape_of: HashMap<u64, Vec<u64>>,
    shapes_of: HashMap<u64, Vec<u64>>,
    /// What refers to each entity that something may be linked to.
    referrers: HashMap<u64, Vec<u64>>,
    /// The references [`Self::slot`] has read.
    slots: RefCell<HashMap<(u64, usize), Option<u64>>>,
}

impl<'e, 'a> File<'e, 'a> {
    /// `None` where the product graph cannot be read.
    fn of(entities: &'e Entities<'a>, bodies: &'e HashSet<u64>) -> Option<Self> {
        let ordered: BTreeMap<u64, &StepEntity<'_>> =
            entities.iter().map(|(&id, entity)| (id, entity)).collect();
        let is_definition = |id| entities.get(&id).is_some_and(is_product_definition);
        let links = Links::read(entities, &ordered, is_definition).ok()?;

        let is_linked = |id: &u64| {
            entities.get(id).is_some_and(|entity| {
                is_any_of(entity, &SHAPE_REPRESENTATIONS)
                    || is_any_of(entity, &PROPERTIES)
                    || is_any_of(entity, &FORMATIONS)
                    || is_any_of(entity, &["REPRESENTATION", DEFINITION, OCCURRENCE, PRODUCT])
            })
        };
        let linked: HashSet<u64> = entities.keys().copied().filter(is_linked).collect();
        let mut referrers: HashMap<u64, Vec<u64>> = HashMap::new();
        for (&id, entity) in entities {
            let mut named = entity.stated_refs();
            named.retain(|reference| linked.contains(reference));
            named.sort_unstable();
            named.dedup();
            for reference in named {
                referrers.entry(reference).or_default().push(id);
            }
        }
        let mut shape_of: HashMap<u64, Vec<u64>> = HashMap::new();
        let mut shapes_of: HashMap<u64, Vec<u64>> = HashMap::new();
        for &(definition, representation) in &links.shapes {
            shape_of.entry(representation).or_default().push(definition);
            shapes_of
                .entry(definition)
                .or_default()
                .push(representation);
        }
        Some(Self {
            entities,
            bodies,
            links,
            shape_of,
            shapes_of,
            referrers,
            slots: RefCell::default(),
        })
    }

    /// The reference in an attribute of a simple instance. Each is read once:
    /// a record may be long, and many may ask for what it refers to.
    fn slot(&self, id: u64, index: usize) -> Option<u64> {
        *self
            .slots
            .borrow_mut()
            .entry((id, index))
            .or_insert_with(|| {
                let entity = self.entities.get(&id)?;
                if entity.is_complex() {
                    return None;
                }
                #[cfg(test)]
                tests::record_scan(entity.attrs_str());
                split_attr_slots(entity.attrs_str())
                    .get(index)
                    .and_then(AttrSlot::as_ref_id)
            })
    }

    /// What `node` holds, and in `leads_to` what belongs to the component
    /// because of it. `None` where it is not known, or is what nobody may
    /// leave out.
    fn look_at(&self, node: Node, leads_to: &mut Vec<Node>) -> Option<Holds> {
        let Node { id, role } = node;
        let entity = self.entities.get(&id)?;
        match role {
            Role::Shape | Role::OtherShape | Role::OfProperty => {
                return self.representation(entity, node, leads_to);
            }
            Role::Definition | Role::OtherDefinition => {
                if !is_simple(entity, &[DEFINITION]) {
                    return None;
                }
                let shape = if role == Role::Definition {
                    lead(leads_to, Role::Product, [&self.product(id)?]);
                    Role::Shape
                } else {
                    Role::OtherShape
                };
                lead(
                    leads_to,
                    shape,
                    self.shapes_of.get(&id).into_iter().flatten(),
                );
                self.uses_and_properties(id, leads_to)?;
            }
            Role::Occurrence => self.uses_and_properties(id, leads_to)?,
            Role::Property => self.representations_of(id, leads_to)?,
            Role::Product => {
                let definitions = self.definitions(id)?;
                // Of most there is one.
                if definitions.len() > 1 {
                    lead(leads_to, Role::OtherDefinition, &definitions);
                }
            }
            Role::Item => lead(leads_to, Role::Item, &held_by(entity)?),
        }
        Some(Holds::NoBody)
    }

    fn representation(
        &self,
        entity: &StepEntity<'_>,
        Node { id, role }: Node,
        leads_to: &mut Vec<Node>,
    ) -> Option<Holds> {
        let is_known = is_shape_representation(entity) && is_any_of(entity, &SHAPE_REPRESENTATIONS)
            || role == Role::OfProperty && is_simple(entity, &["REPRESENTATION"]);
        if !is_known || entity.is_partial() {
            return None;
        }
        let [_, AttrSlot::List(items), _] = split_attr_slots(entity.attrs_str())[..] else {
            return None;
        };
        let (bodies, items): (Vec<u64>, Vec<u64>) = exact_reference_list(items)
            .ok()?
            .into_iter()
            .partition(|item| self.bodies.contains(item));
        let may_hold_bodies =
            role == Role::Shape && bodies_representation(entity, self.bodies).is_some();
        if !bodies.is_empty() && !may_hold_bodies {
            return None;
        }
        lead(leads_to, Role::Item, &items);

        let (beside, definition) = if role == Role::Shape {
            (Role::Shape, Role::Definition)
        } else {
            (Role::OtherShape, Role::OtherDefinition)
        };
        lead(
            leads_to,
            beside,
            self.links.joined.get(&id).into_iter().flatten(),
        );
        lead(
            leads_to,
            definition,
            self.shape_of.get(&id).into_iter().flatten(),
        );
        for by in self.unfollowed(id) {
            let by = &self.entities[&by];
            let is_harmless = is_simple(by, &NO_LINKS)
                || role == Role::OfProperty && is_simple(by, &PROPERTY_LINKS);
            if !is_harmless {
                return None;
            }
        }
        Some(if bodies.is_empty() {
            Holds::NoBody
        } else {
            Holds::Body
        })
    }

    /// What belongs to a definition or an occurrence as a use or a property of
    /// it.
    fn uses_and_properties(&self, id: u64, leads_to: &mut Vec<Node>) -> Option<()> {
        for by in self.unfollowed(id) {
            let entity = &self.entities[&by];
            if is_simple(entity, &PROPERTIES) {
                lead(leads_to, Role::Property, [&by]);
            } else if is_simple(entity, &[OCCURRENCE]) {
                // What is used in it is a component of its own.
                if self.slot(by, 4)? == id {
                    lead(leads_to, Role::Occurrence, [&by]);
                }
            } else if !is_simple(entity, &NO_LINKS) {
                return None;
            }
        }
        Some(())
    }

    /// What says more of a property, and what represents it.
    fn representations_of(&self, id: u64, leads_to: &mut Vec<Node>) -> Option<()> {
        for by in self.unfollowed(id) {
            let entity = &self.entities[&by];
            if is_simple(entity, &PROPERTY_LINKS) {
                lead(leads_to, Role::OfProperty, [&self.slot(by, 1)?]);
            } else if is_simple(entity, &PROPERTIES) {
                lead(leads_to, Role::Property, [&by]);
            } else if !is_simple(entity, &NO_LINKS) {
                return None;
            }
        }
        Some(())
    }

    /// The product a definition is of.
    fn product(&self, definition: u64) -> Option<u64> {
        let formation = self.slot(definition, 2)?;
        let is_formation = is_simple(self.entities.get(&formation)?, &FORMATIONS);
        self.slot(formation, 2).filter(|_| is_formation)
    }

    /// All definitions of a product. `None` where one of them or a formation
    /// is linked in any other way than as such.
    fn definitions(&self, product: u64) -> Option<Vec<u64>> {
        let mut found = Vec::new();
        for by in self.unfollowed(product) {
            let entity = &self.entities[&by];
            if is_simple(entity, &FORMATIONS) && self.slot(by, 2) == Some(product) {
                let formation = by;
                for by in self.unfollowed(formation) {
                    let entity = &self.entities[&by];
                    if is_simple(entity, &[DEFINITION]) && self.slot(by, 2) == Some(formation) {
                        found.push(by);
                    } else if !is_simple(entity, &NO_LINKS) {
                        return None;
                    }
                }
            } else if !is_simple(entity, &NO_LINKS) {
                return None;
            }
        }
        Some(found)
    }

    /// What refers to an entity, but for the links the product graph follows.
    fn unfollowed(&self, id: u64) -> impl Iterator<Item = u64> + '_ {
        self.referrers
            .get(&id)
            .into_iter()
            .flatten()
            .copied()
            .filter(|by| !self.links.followed.contains(by))
    }
}

fn lead<'i>(leads_to: &mut Vec<Node>, role: Role, ids: impl IntoIterator<Item = &'i u64>) {
    leads_to.extend(ids.into_iter().map(|&id| Node { id, role }));
}

/// Whether an entity is a simple instance of one of `kinds`.
fn is_simple(entity: &StepEntity<'_>, kinds: &[&'static str]) -> bool {
    !entity.is_complex() && is_any_of(entity, kinds)
}

/// What an item of a representation holds that has to be looked at: nothing
/// if it is a point, a curve, axes or a measure. `None` where that cannot be
/// told, or it is something else.
fn held_by(entity: &StepEntity<'_>) -> Option<Vec<u64>> {
    if entity.is_partial() {
        return None;
    }
    let is_all = |kinds: &[&'static str]| is_nothing_but(entity, kinds, &GENERAL);
    if is_all(&GEOMETRY) || is_all(&MEASURES) {
        return Some(Vec::new());
    }
    let named = parse_refs_outside_strings(entity.attrs_str());
    if is_all(&TOPOLOGY) {
        return Some(named);
    }
    if !is_all(&SETS) {
        return None;
    }
    let list = |attrs: &str| {
        split_attr_slots(attrs)
            .into_iter()
            .find_map(|slot| match slot {
                AttrSlot::List(list) => exact_reference_list(list).ok(),
                _ => None,
            })
    };
    let items = if entity.is_complex() {
        SETS.iter()
            .filter_map(|kind| stated_as(entity, kind))
            .find_map(list)?
    } else {
        list(entity.attrs_str())?
    };
    // Something may be stated beside the list, or in another one.
    (items.len() == named.len()).then_some(items)
}

#[cfg(test)]
pub(super) mod tests {
    #![allow(clippy::unwrap_used)]

    use std::cell::Cell;
    use std::fmt::Write as _;

    use super::super::tests::counted_leaf_scans;
    use super::super::{ImportLimits, parse_step_entities};
    use super::*;

    thread_local! {
        static STEPS: Cell<usize> = const { Cell::new(0) };
        static SCANNED: Cell<usize> = const { Cell::new(0) };
    }

    /// Attributes were split to find one reference in them.
    pub(in super::super) fn record_scan(attrs: &str) {
        SCANNED.set(SCANNED.get() + attrs.len());
    }

    /// Something that belongs to a component was met, one way or the other.
    pub(super) fn record_step() {
        STEPS.set(STEPS.get() + 1);
    }

    /// `count` placed representations that all list one spline of several
    /// kinds with ten times as many poles, and a set of sets in a ring.
    fn listed_by_many(count: usize) -> String {
        let mut text = String::from("DATA;\n#1=SHAPE_REPRESENTATION('',(#2),#3);\n");
        write!(
            text,
            "#4=(BOUNDED_CURVE() B_SPLINE_CURVE(3,(#9{}),.UNSPECIFIED.,.F.,.F.) CURVE() \
             GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM(''));\n\
             #5=GEOMETRIC_SET('',(#4,#6));\n#6=GEOMETRIC_SET('',(#4,#5));\n",
            ",#9".repeat(10 * count)
        )
        .unwrap();
        for id in 0..count {
            let id = 100 + 5 * id;
            writeln!(
                text,
                "#{id}=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#4,#5),#3);\n\
                 #{}=(REPRESENTATION_RELATIONSHIP('','',#{id},#1) \
                 REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#7) \
                 SHAPE_REPRESENTATION_RELATIONSHIP());\n\
                 #{}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#8,#8,$);\n\
                 #{}=PRODUCT_DEFINITION_SHAPE('','',#{});\n\
                 #{}=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{},#{});",
                id + 1,
                id + 2,
                id + 3,
                id + 2,
                id + 4,
                id + 1,
                id + 3
            )
            .unwrap();
        }
        text + "ENDSEC;\n"
    }

    /// The work grows with the file, not with the length of a record times the
    /// references to it, and ends where sets hold each other.
    #[test]
    fn what_many_list_is_read_once() {
        for count in [10, 100, 1000] {
            let text = listed_by_many(count);
            let entities = parse_step_entities(&text, ImportLimits::default()).unwrap();
            let (found, bytes) = counted_leaf_scans(|| WithoutBody::of(&entities, &HashSet::new()));
            assert_eq!(found.representations.len(), count);
            assert_eq!(
                found.report(),
                Some(StepImportDiagnostic::ComponentsWithoutBody {
                    representation_entity: 100,
                    representation_count: count,
                })
            );
            assert!(bytes > 0 && bytes <= 10 * text.len(), "{count}: {bytes}");
        }
    }

    /// A representation that lists `count` bodies and shares its axes with as
    /// many placed ones, which are of one product besides.
    fn bodies_beside_many(count: usize) -> (String, HashSet<u64>) {
        let bodies: HashSet<u64> = (1_000_000..).take(count).collect();
        let listed: Vec<String> = bodies.iter().map(|id| format!("#{id}")).collect();
        let mut text = format!(
            "DATA;\n#1=ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),$);\n\
             #2=CARTESIAN_POINT('',(0.,0.,0.));\n#3=PRODUCT('','','',());\n\
             #4=PRODUCT_DEFINITION_FORMATION('','',#3);\n\
             #5=PRODUCT_DEFINITION('','',#4,$);\n#6=PRODUCT_DEFINITION_SHAPE('','',#5);\n\
             #7=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#5,#5,$);\n\
             #8=PRODUCT_DEFINITION_SHAPE('','',#7);\n\
             #9=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#10,#8);\n\
             #10=(REPRESENTATION_RELATIONSHIP('','',#1,#11) \
             REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#2) \
             SHAPE_REPRESENTATION_RELATIONSHIP());\n",
            listed.join(",")
        );
        for id in 0..count {
            let id = 11 + 3 * id;
            writeln!(
                text,
                "#{id}=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#2),$);\n\
                 #{}=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{id},#1);\n\
                 #{}=SHAPE_DEFINITION_REPRESENTATION(#6,#{id});",
                id + 1,
                id + 2
            )
            .unwrap();
        }
        (text + "ENDSEC;\n", bodies)
    }

    /// The steps grow with the links of the file, and not with the bodies of
    /// a representation times those joined to it.
    #[test]
    fn many_bodies_beside_many_representations_are_looked_at_once() {
        for count in [10, 100, 1000] {
            let (text, bodies) = bodies_beside_many(count);
            let entities = parse_step_entities(&text, ImportLimits::default()).unwrap();
            STEPS.set(0);
            let found = WithoutBody::of(&entities, &bodies);
            let steps = STEPS.get();
            assert_eq!(found.representations, HashSet::from([11]));
            assert_eq!(found.report(), None);
            assert!(steps > count && steps <= 20 * count, "{count}: {steps}");
        }
    }

    /// `count` placed representations, each of a definition of its own and all
    /// of one more. The definitions are of one formation, and one occurrence
    /// names them all. The records they share are as long as the rest.
    fn of_one_product(count: usize) -> String {
        let name = "x".repeat(100 * count);
        let all: Vec<String> = (0..count).map(|id| format!("#{}", 100 + 9 * id)).collect();
        let mut text = format!(
            "DATA;\n#1=SHAPE_REPRESENTATION('',(#2),$);\n#2=CARTESIAN_POINT('',(0.,0.,0.));\n\
             #3=PRODUCT('{name}','','',());\n#4=PRODUCT_DEFINITION_FORMATION('{name}','',#3);\n\
             #5=PRODUCT_DEFINITION('{name}','',#4,$);\n\
             #6=PRODUCT_DEFINITION_SHAPE('{name}','',#5);\n\
             #7=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{name}','','',#5,#5,({}));\n",
            all.join(",")
        );
        for id in 0..count {
            let [
                definition,
                shape,
                wires,
                relation,
                occurrence,
                used,
                a,
                b,
                c,
            ] = [0, 1, 2, 3, 4, 5, 6, 7, 8].map(|k| 100 + 9 * id + k);
            writeln!(
                text,
                "#{definition}=PRODUCT_DEFINITION('','',#4,$);\n\
                 #{shape}=PRODUCT_DEFINITION_SHAPE('','',#{definition});\n\
                 #{wires}=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#2),$);\n\
                 #{relation}=(REPRESENTATION_RELATIONSHIP('','',#{wires},#1) \
                 REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#2) \
                 SHAPE_REPRESENTATION_RELATIONSHIP());\n\
                 #{occurrence}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#5,#{definition},$);\n\
                 #{used}=PRODUCT_DEFINITION_SHAPE('','',#{occurrence});\n\
                 #{a}=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{relation},#{used});\n\
                 #{b}=SHAPE_DEFINITION_REPRESENTATION(#{shape},#{wires});\n\
                 #{c}=SHAPE_DEFINITION_REPRESENTATION(#6,#{wires});"
            )
            .unwrap();
        }
        text + "ENDSEC;\n"
    }

    /// A record that many refer to is split once, not once for each of them.
    #[test]
    fn a_long_record_that_many_name_is_read_once() {
        for count in [10, 100, 1000] {
            let text = of_one_product(count);
            let entities = parse_step_entities(&text, ImportLimits::default()).unwrap();
            SCANNED.set(0);
            let found = WithoutBody::of(&entities, &HashSet::new());
            let scanned = SCANNED.get();
            assert_eq!(found.representations.len(), count);
            assert!(
                scanned > 0 && scanned <= 4 * text.len(),
                "{count}: {scanned}"
            );
        }
    }
}
