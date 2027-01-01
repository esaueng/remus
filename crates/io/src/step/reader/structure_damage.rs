//! Entities a file names and does not state, of those that say which bodies
//! it holds, where they stand and how large they are.
//!
//! A face that lacks its plane can be left out and named
//! ([`super::unread_faces`]). Nothing like it can be done here: without a
//! representation nobody can say what was in it, without an occurrence how
//! often a part was there, without a unit how large. A file that lacks one
//! of these is damaged, whatever else can be read of it.

use std::collections::{BTreeSet, HashMap, HashSet};

use super::generator_record::record_geometry_links;
use super::links::is_transformed;
use super::structure::representation_items;
use super::wording::{is_any_of, stated_as};
use super::{
    AttrSlot, StepEntity, is_sheet_model, is_solid_brep, parse_refs_outside_strings,
    split_attr_slots,
};

type Entities<'a> = HashMap<u64, StepEntity<'a>>;

/// Kinds every reference of which says which part is used where.
const STRUCTURE: [&str; 5] = [
    "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
    "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
    "SHAPE_DEFINITION_REPRESENTATION",
    "SHAPE_REPRESENTATION_RELATIONSHIP",
    "ITEM_DEFINED_TRANSFORMATION",
];

/// Kinds that do so by their third attribute, beside names and contexts that
/// move nothing.
const DEFINITIONS: [&str; 5] = [
    "PRODUCT_DEFINITION_SHAPE",
    "PRODUCT_DEFINITION",
    "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS",
    "PRODUCT_DEFINITION_FORMATION",
    "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE",
];

/// Kinds a placement is made of.
const PLACEMENTS: [&str; 5] = [
    "MAPPED_ITEM",
    "REPRESENTATION_MAP",
    "AXIS2_PLACEMENT_3D",
    "CARTESIAN_TRANSFORMATION_OPERATOR",
    "CARTESIAN_TRANSFORMATION_OPERATOR_3D",
];

/// Kinds bodies are made of, down to their shells; the faces of those are
/// left out one by one.
const PARTS: [&str; 3] = [
    "ORIENTED_CLOSED_SHELL",
    "GEOMETRIC_SET",
    "GEOMETRIC_SURFACE_SET",
];

/// Kinds that say how long a unit is, and how accurate a shape.
const UNITS: [&str; 13] = [
    "GEOMETRIC_REPRESENTATION_CONTEXT",
    "GLOBAL_UNIT_ASSIGNED_CONTEXT",
    "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT",
    "NAMED_UNIT",
    "SI_UNIT",
    "LENGTH_UNIT",
    "PLANE_ANGLE_UNIT",
    "CONVERSION_BASED_UNIT",
    "MEASURE_WITH_UNIT",
    "LENGTH_MEASURE_WITH_UNIT",
    "PLANE_ANGLE_MEASURE_WITH_UNIT",
    "UNCERTAINTY_MEASURE_WITH_UNIT",
    "SOLID_ANGLE_UNIT",
];

/// Whether the file places any of its bodies, or says that one is used.
///
/// A mapped item only counts in a shape: drawings are full of them.
pub(super) fn places_bodies(entities: &Entities<'_>) -> bool {
    const PLACING: [&str; 3] = [
        "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
        "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
        "ITEM_DEFINED_TRANSFORMATION",
    ];
    // Many may list one item: its kind is asked for once.
    let mut seen = HashSet::new();
    entities.values().any(|entity| {
        is_any_of(entity, &PLACING)
            || is_relation(entity)
            || representation_items(entity)
                .and_then(Result::ok)
                .is_some_and(|items| {
                    items.into_iter().any(|item| {
                        seen.insert(item)
                            && entities
                                .get(&item)
                                .is_some_and(|item| is_any_of(item, &["MAPPED_ITEM"]))
                    })
                })
    })
}

/// The first reference to an entity the file does not state from one that
/// its bodies or their units rest on, or, in a file that `places_bodies`,
/// their places: what refers, and what is missing.
///
/// A representation that is missing may have held bodies or placed some, so
/// one always counts. Which product a body is of only matters where products
/// are placed.
pub(super) fn missing_entity(entities: &Entities<'_>, places_bodies: bool) -> Option<(u64, u64)> {
    let of_remus = record_geometry_links(entities);
    let mut pending: Vec<u64> = entities
        .iter()
        .filter(|(id, entity)| {
            is_body(entity)
                || representation_items(entity).is_some()
                || is_relation(entity)
                || (is_any_of(entity, &STRUCTURE) && !of_remus.contains(id))
                || (places_bodies && is_simple(entity, &DEFINITIONS[..3]))
        })
        .map(|(&id, _)| id)
        .collect();
    // Those whose kind has been asked for, whether they enter or not: many may
    // refer to one.
    let mut seen: HashSet<u64> = pending.iter().copied().collect();
    let mut missing = BTreeSet::new();
    while let Some(id) = pending.pop() {
        for reference in rests_on(&entities[&id], places_bodies) {
            let Some(entity) = entities.get(&reference) else {
                missing.insert((id, reference));
                continue;
            };
            if !seen.insert(reference) {
                continue;
            }
            let enters = is_body(entity)
                || is_any_of(entity, &PARTS)
                || is_any_of(entity, &UNITS)
                || (places_bodies
                    && (is_any_of(entity, &PLACEMENTS) || is_simple(entity, &DEFINITIONS)));
            if enters {
                pending.push(reference);
            }
        }
    }
    missing.pop_first()
}

/// What an entity says by other entities, of what matters here.
fn rests_on(entity: &StepEntity<'_>, places_bodies: bool) -> Vec<u64> {
    let attrs = stated_as(entity, "PROPERTY_DEFINITION_REPRESENTATION");
    let attrs = attrs.unwrap_or_else(|| entity.attrs_str());
    let only = |slot: usize| match split_attr_slots(attrs).get(slot) {
        Some(&AttrSlot::Ref(reference)) => vec![reference],
        _ => Vec::new(),
    };
    if is_simple(entity, &DEFINITIONS) {
        return only(2);
    }
    if !places_bodies && is_any_of(entity, &["SHAPE_DEFINITION_REPRESENTATION"]) {
        return only(1);
    }
    let mut all = parse_refs_outside_strings(entity.attrs_str());
    // The exponents of a unit repeat what its kind says.
    if let Some(exponents) = stated_as(entity, "NAMED_UNIT") {
        let exponents = parse_refs_outside_strings(exponents);
        all.retain(|reference| !exponents.contains(reference));
    }
    all
}

fn is_body(entity: &StepEntity<'_>) -> bool {
    is_solid_brep(entity) || is_sheet_model(entity)
}

fn is_relation(entity: &StepEntity<'_>) -> bool {
    entity.is_complex() && is_transformed(entity)
}

/// Whether this is a simple instance of one of `names`, whose attributes are
/// told by their places.
fn is_simple(entity: &StepEntity<'_>, names: &[&'static str]) -> bool {
    !entity.is_complex() && is_any_of(entity, names)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::fmt::Write as _;

    use remus_topology::Topology;

    use super::super::shape::read_shape;
    use super::super::tests::counted_leaf_scans;
    use super::super::{ImportLimits, parse_plain_entities};
    use super::*;
    use crate::step::writer::write_step;

    /// A block, and `count` representations that list one plane of several
    /// kinds whose name has ten times as many characters, all joined to the
    /// shape of the block's product.
    fn listed_by_many(count: usize) -> String {
        let mut topo = Topology::new();
        let solid = remus_operations::primitives::make_box(&mut topo, 12.0, 10.0, 8.0).unwrap();
        let text = write_step(&topo, &[solid]).unwrap();
        let (before, after) = text.rsplit_once("ENDSEC;").unwrap();
        let (_, shape) = before.split_once("SHAPE_REPRESENTATION(").unwrap();
        let (_, product) = before
            .split_once("SHAPE_DEFINITION_REPRESENTATION(")
            .unwrap();
        let of_product = product.split([',', ')']).nth(1).unwrap();
        let (shape, _) = shape.split_once(';').unwrap();
        let (_, context) = shape.rsplit_once('#').unwrap();
        let mut more = format!(
            "#90001=CARTESIAN_POINT('',(0.,0.,0.));\n\
             #90002=AXIS2_PLACEMENT_3D('',#90001,$,$);\n\
             #90003=(ELEMENTARY_SURFACE(#90002) GEOMETRIC_REPRESENTATION_ITEM() PLANE() \
             REPRESENTATION_ITEM('{}') SURFACE());\n",
            "x".repeat(10 * count)
        );
        for id in 0..count {
            let id = 100_000 + 2 * id;
            writeln!(
                more,
                "#{id}=SHAPE_REPRESENTATION('',(#90003),#{context};\n\
                 #{}=SHAPE_REPRESENTATION_RELATIONSHIP('','',{of_product},#{id});",
                id + 1
            )
            .unwrap();
        }
        format!("{before}{more}ENDSEC;{after}")
    }

    /// What is read of records grows with the file, and not with the length of
    /// one times the references to it: here, and in all of the check.
    #[test]
    fn a_record_many_refer_to_is_read_once() {
        for count in [10, 100, 1000] {
            let text = listed_by_many(count);
            let limits = ImportLimits::default();
            let entities = parse_plain_entities(&text, limits).unwrap();
            let (missing, here) = counted_leaf_scans(|| {
                let places_bodies = places_bodies(&entities);
                assert!(!places_bodies);
                missing_entity(&entities, true)
            });
            assert_eq!(missing, None);
            let (shape, all) =
                counted_leaf_scans(|| read_shape(&text, &mut Topology::new(), limits, 1e-3));
            assert_eq!(shape.unwrap().surfaces.len(), 1);
            assert!(here > 0 && here <= 10 * text.len(), "{count}: {here}");
            assert!(all <= 10 * text.len(), "{count}: {all}");
        }
    }
}
