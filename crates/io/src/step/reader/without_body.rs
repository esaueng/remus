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
//! Only what is on a list of kinds counts as such. Anything else, a surface, a
//! face, a body no reader builds or a kind that is not known, leaves the
//! relationship refused.

use std::collections::{BTreeSet, HashMap, HashSet};

use super::structure::{is_shape_representation, is_transformed};
use super::wording::{is_any_of, is_nothing_but, stated_as};
use super::{
    AttrSlot, StepEntity, StepImportDiagnostic, bodies_representation, exact_reference_list,
    split_attr_slots,
};

/// Points, curves, axes, and the vertices, edges and wires made of them.
const WITHOUT_BODY: [&str; 67] = [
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

/// Kinds an instance of several states beside what it is.
const GENERAL: [&str; 3] = [
    "REPRESENTATION_ITEM",
    "GEOMETRIC_REPRESENTATION_ITEM",
    "TOPOLOGICAL_REPRESENTATION_ITEM",
];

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
    /// Each entity is looked at once, however many list it.
    pub(super) fn of(entities: &HashMap<u64, StepEntity<'_>>, bodies: &HashSet<u64>) -> Self {
        let asked: BTreeSet<u64> = entities
            .values()
            .filter(|entity| is_transformed(entity))
            .flat_map(related)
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

        let joined = joined(entities);
        // What each entity met is listed by or joined to, and those that are
        // or hold something else, and a body that is read.
        let mut met_by: HashMap<u64, Vec<u64>> = HashMap::new();
        let mut others = Vec::new();
        let mut with_body = Vec::new();
        let mut seen: HashSet<u64> = asked.iter().copied().collect();
        let mut pending: Vec<u64> = asked.iter().copied().collect();
        while let Some(id) = pending.pop() {
            let Some(held) = entities.get(&id).and_then(|entity| held_by(entity, bodies)) else {
                others.push(id);
                continue;
            };
            let same_part = joined.get(&id).into_iter().flatten().copied();
            for next in held.items.into_iter().chain(same_part) {
                if bodies.contains(&next) {
                    let found = if held.may_hold_bodies {
                        &mut with_body
                    } else {
                        &mut others
                    };
                    found.push(id);
                    continue;
                }
                met_by.entry(next).or_default().push(id);
                if seen.insert(next) {
                    pending.push(next);
                }
            }
        }
        let others = all_that_meet(others, &met_by);
        let with_body = all_that_meet(with_body, &met_by);
        let representations: HashSet<u64> = asked
            .into_iter()
            .filter(|representation| !others.contains(representation))
            .collect();
        Self {
            left_out: representations
                .iter()
                .copied()
                .filter(|representation| !with_body.contains(representation))
                .collect(),
            representations,
        }
    }
}

/// `found`, and everything that leads to one of them.
fn all_that_meet(found: Vec<u64>, met_by: &HashMap<u64, Vec<u64>>) -> HashSet<u64> {
    let mut all: HashSet<u64> = found.iter().copied().collect();
    let mut pending = found;
    while let Some(id) = pending.pop() {
        for &by in met_by.get(&id).into_iter().flatten() {
            if all.insert(by) {
                pending.push(by);
            }
        }
    }
    all
}

/// What an entity holds that has to be looked at.
struct Held {
    items: Vec<u64>,
    /// Whether bodies are read from it.
    may_hold_bodies: bool,
}

/// What `entity` holds: nothing if it is a point, a curve or axes. `None` where
/// that cannot be told, or it is something else.
fn held_by(entity: &StepEntity<'_>, bodies: &HashSet<u64>) -> Option<Held> {
    let list = |attrs: &str| {
        split_attr_slots(attrs)
            .into_iter()
            .find_map(|slot| match slot {
                AttrSlot::List(list) => exact_reference_list(list).ok(),
                _ => None,
            })
    };
    let read_from = bodies_representation(entity, bodies);
    if read_from.is_some() || is_shape_representation(entity) {
        return Some(Held {
            items: list(read_from.unwrap_or_else(|| entity.attrs_str()))?,
            may_hold_bodies: read_from.is_some(),
        });
    }
    let items = if is_nothing_but(entity, &WITHOUT_BODY, &GENERAL) {
        Vec::new()
    } else if !is_nothing_but(entity, &SETS, &GENERAL) {
        return None;
    } else if entity.is_complex() {
        SETS.iter()
            .filter_map(|kind| stated_as(entity, kind))
            .find_map(list)?
    } else {
        list(entity.attrs_str())?
    };
    Some(Held {
        items,
        may_hold_bodies: false,
    })
}

/// The representations of one part, which share its axes, each with others of
/// it: those a relationship joins without a transformation, and those one
/// product definition has.
fn joined(entities: &HashMap<u64, StepEntity<'_>>) -> HashMap<u64, Vec<u64>> {
    let mut joined: HashMap<u64, Vec<u64>> = HashMap::new();
    let mut definition_of: HashMap<u64, Option<u64>> = HashMap::new();
    let mut first_of: HashMap<u64, u64> = HashMap::new();
    for entity in entities.values() {
        let pair = if is_any_of(entity, &["SHAPE_DEFINITION_REPRESENTATION"]) {
            let slots = split_attr_slots(entity.attrs_str());
            let reference = |slot: usize| slots.get(slot).and_then(AttrSlot::as_ref_id);
            let (Some(shape), Some(representation)) = (reference(0), reference(1)) else {
                continue;
            };
            let definition = *definition_of.entry(shape).or_insert_with(|| {
                let shape = entities.get(&shape)?;
                split_attr_slots(shape.attrs_str())
                    .get(2)
                    .and_then(AttrSlot::as_ref_id)
            });
            let first = first_of
                .entry(definition.unwrap_or(shape))
                .or_insert(representation);
            [Some(*first), Some(representation)]
        } else if is_any_of(entity, &["SHAPE_REPRESENTATION_RELATIONSHIP"])
            && !is_transformed(entity)
        {
            related(entity)
        } else {
            continue;
        };
        if let [Some(one), Some(other)] = pair
            && one != other
        {
            joined.entry(one).or_default().push(other);
            joined.entry(other).or_default().push(one);
        }
    }
    joined
}

/// The two representations a relationship joins.
fn related(relationship: &StepEntity<'_>) -> [Option<u64>; 2] {
    let stated = if relationship.is_complex() {
        stated_as(relationship, "REPRESENTATION_RELATIONSHIP")
    } else {
        Some(relationship.attrs_str())
    };
    let slots = stated.map(split_attr_slots).unwrap_or_default();
    [2, 3].map(|slot| slots.get(slot).and_then(AttrSlot::as_ref_id))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::fmt::Write as _;

    use super::super::tests::counted_leaf_scans;
    use super::super::{ImportLimits, parse_step_entities};
    use super::*;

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
            let id = 100 + 2 * id;
            writeln!(
                text,
                "#{id}=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#4,#5),#3);\n\
                 #{}=(REPRESENTATION_RELATIONSHIP('','',#{id},#1) \
                 REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#7) \
                 SHAPE_REPRESENTATION_RELATIONSHIP());",
                id + 1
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
}
