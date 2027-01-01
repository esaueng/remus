//! Surfaces a file states as shape without making faces of them.
//!
//! A shape representation may list a surface by itself or in a geometric
//! set: a patch trimmed by its own parameters, a bounded spline, or a whole
//! plane. No reader here makes a face of one. The readers of bodies do not
//! mention them; [`super::shape`], which says what a file is, has to.

use std::collections::{BTreeMap, HashMap, HashSet};

use super::structure::representation_items;
use super::{
    AttrSlot, EntityKind, StepEntity, StepImportDiagnostic, exact_reference_list,
    find_exact_composite_component, split_attr_slots,
};

type Entities<'a> = HashMap<u64, StepEntity<'a>>;

/// Kinds that hold points, curves and surfaces as one item of a shape.
const SETS: [&str; 3] = [
    "GEOMETRIC_SET",
    "GEOMETRIC_CURVE_SET",
    "GEOMETRIC_SURFACE_SET",
];

/// Every kind of surface of ISO 10303-42, and of those an instance of several
/// states the one that says most first.
const SURFACES: [&str; 27] = [
    "RECTANGULAR_TRIMMED_SURFACE",
    "CURVE_BOUNDED_SURFACE",
    "RECTANGULAR_COMPOSITE_SURFACE",
    "B_SPLINE_SURFACE_WITH_KNOTS",
    "BEZIER_SURFACE",
    "UNIFORM_SURFACE",
    "QUASI_UNIFORM_SURFACE",
    "RATIONAL_B_SPLINE_SURFACE",
    "B_SPLINE_SURFACE",
    "OFFSET_SURFACE",
    "ORIENTED_SURFACE",
    "SURFACE_REPLICA",
    "SURFACE_OF_LINEAR_EXTRUSION",
    "SURFACE_OF_REVOLUTION",
    "SURFACE_CURVE_SWEPT_SURFACE",
    "FIXED_REFERENCE_SWEPT_SURFACE",
    "PLANE",
    "CYLINDRICAL_SURFACE",
    "CONICAL_SURFACE",
    "SPHERICAL_SURFACE",
    "DEGENERATE_TOROIDAL_SURFACE",
    "TOROIDAL_SURFACE",
    "DUPIN_CYCLIDE_SURFACE",
    "SWEPT_SURFACE",
    "ELEMENTARY_SURFACE",
    "BOUNDED_SURFACE",
    "SURFACE",
];

/// A surface that is listed as shape and is no face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::step) struct LooseSurface {
    pub(in crate::step) entity: u64,
    pub(in crate::step) kind: &'static str,
}

/// `items` and, in the place of each geometric set, what is in it.
pub(super) fn with_set_members(entities: &Entities<'_>, items: Vec<u64>) -> Vec<u64> {
    let mut found = Vec::with_capacity(items.len());
    let mut opened = HashSet::new();
    let mut pending = items;
    pending.reverse();
    while let Some(item) = pending.pop() {
        match entities.get(&item) {
            Some(set) if kind_among(set, &SETS).is_some() => {
                if opened.insert(item) {
                    pending.extend(members(set).into_iter().rev());
                }
            }
            _ => found.push(item),
        }
    }
    found
}

/// The surfaces that shape representations list, in file order, less those
/// a face lies on.
pub(super) fn loose_surfaces(entities: &Entities<'_>) -> Vec<LooseSurface> {
    let mut found: BTreeMap<u64, &'static str> = BTreeMap::new();
    for items in entities.values().filter_map(representation_items) {
        for item in with_set_members(entities, items.unwrap_or_default()) {
            if let Some(kind) = entities
                .get(&item)
                .and_then(|entity| kind_among(entity, &SURFACES))
            {
                found.insert(item, kind);
            }
        }
    }
    if !found.is_empty() {
        for entity in entities.values() {
            if entity.kind == EntityKind::AdvancedFace
                && let Some(&AttrSlot::Ref(surface)) = split_attr_slots(&entity.attrs).get(2)
            {
                found.remove(&surface);
            }
        }
    }
    found
        .into_iter()
        .map(|(entity, kind)| LooseSurface { entity, kind })
        .collect()
}

/// One report for each kind among `surfaces`, which are in file order.
pub(super) fn report(surfaces: &[LooseSurface]) -> Vec<StepImportDiagnostic> {
    let mut kinds: BTreeMap<&'static str, (u64, usize)> = BTreeMap::new();
    for surface in surfaces {
        kinds.entry(surface.kind).or_insert((surface.entity, 0)).1 += 1;
    }
    kinds
        .into_iter()
        .map(|(surface_type, (surface_entity, surface_count))| {
            StepImportDiagnostic::SurfacesNotRead {
                surface_type,
                surface_entity,
                surface_count,
            }
        })
        .collect()
}

/// The first of `kinds` that `entity` is an instance of.
fn kind_among(entity: &StepEntity<'_>, kinds: &[&'static str]) -> Option<&'static str> {
    let is_a = |kind: &&&str| {
        if entity.is_complex() {
            find_exact_composite_component(entity.attrs_str(), kind).is_some()
        } else {
            entity.type_str().eq_ignore_ascii_case(kind)
        }
    };
    kinds.iter().find(is_a).copied()
}

/// What a geometric set holds: the references of its one list.
fn members(set: &StepEntity<'_>) -> Vec<u64> {
    let attrs = if set.is_complex() {
        SETS.iter()
            .find_map(|kind| find_exact_composite_component(set.attrs_str(), kind))
            .unwrap_or_default()
    } else {
        set.attrs_str()
    };
    split_attr_slots(attrs)
        .into_iter()
        .find_map(|slot| match slot {
            AttrSlot::List(list) => exact_reference_list(list).ok(),
            _ => None,
        })
        .unwrap_or_default()
}
