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
use super::structure::{is_transformed, representation_items};
use super::{
    AttrSlot, EntityKind, StepEntity, find_exact_composite_component, is_instance_of_any,
    is_sheet_model, is_solid_brep, parse_refs_outside_strings, split_attr_slots,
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
    entities.values().any(|entity| {
        is_named(entity, &PLACING)
            || is_relation(entity)
            || representation_items(entity)
                .and_then(Result::ok)
                .is_some_and(|items| {
                    items.iter().any(|item| {
                        entities
                            .get(item)
                            .is_some_and(|item| is_named(item, &["MAPPED_ITEM"]))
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
                || (is_named(entity, &STRUCTURE) && !of_remus.contains(id))
                || (places_bodies && is_named(entity, &DEFINITIONS[..3]))
        })
        .map(|(&id, _)| id)
        .collect();
    let mut seen: HashSet<u64> = pending.iter().copied().collect();
    let mut missing = BTreeSet::new();
    while let Some(id) = pending.pop() {
        for reference in rests_on(&entities[&id], places_bodies) {
            let Some(entity) = entities.get(&reference) else {
                missing.insert((id, reference));
                continue;
            };
            let enters = is_body(entity)
                || is_named(entity, &PARTS)
                || is_named(entity, &UNITS)
                || is_instance_of_any(entity, &UNITS)
                || (places_bodies
                    && (is_named(entity, &PLACEMENTS) || is_named(entity, &DEFINITIONS)));
            if enters && seen.insert(reference) {
                pending.push(reference);
            }
        }
    }
    missing.pop_first()
}

/// What an entity says by other entities, of what matters here.
fn rests_on(entity: &StepEntity<'_>, places_bodies: bool) -> Vec<u64> {
    let only = |slot: usize| match split_attr_slots(&entity.attrs).get(slot) {
        Some(&AttrSlot::Ref(reference)) => vec![reference],
        _ => Vec::new(),
    };
    if is_named(entity, &DEFINITIONS) {
        return only(2);
    }
    if !places_bodies && is_named(entity, &["SHAPE_DEFINITION_REPRESENTATION"]) {
        return only(1);
    }
    let mut all = parse_refs_outside_strings(entity.attrs_str());
    // The exponents of a unit repeat what its kind says.
    if entity.is_complex()
        && let Some(exponents) = find_exact_composite_component(&entity.attrs, "NAMED_UNIT")
    {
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

/// Whether this is a simple instance of one of `names`.
fn is_named(entity: &StepEntity<'_>, names: &[&str]) -> bool {
    !matches!(entity.kind, EntityKind::Complex)
        && names
            .iter()
            .any(|name| entity.type_str().eq_ignore_ascii_case(name))
}
