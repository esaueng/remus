//! Surfaces a file states as shape without making faces of them.
//!
//! A shape representation may list a surface by itself or in a geometric
//! set: a patch trimmed by its own parameters, a bounded spline, or a whole
//! plane. No reader here makes a face of one. The readers of bodies do not
//! mention them; [`super::shape`], which says what a file is, has to.
//!
//! Representations and sets stated as instances of several kinds must have
//! been restated as one of them ([`super::restate::restate_kinds`]).

use std::collections::{BTreeMap, HashMap, HashSet};

use super::structure::{UNREAD_BODY_KINDS, representation_items};
use super::{
    AttrSlot, EntityKind, StepEntity, StepImportDiagnostic, exact_reference_list,
    find_exact_composite_component, is_sheet_model, is_solid_brep, split_attr_slots,
};

type Entities<'a> = HashMap<u64, StepEntity<'a>>;

/// Kinds that hold points, curves and surfaces as one item of a shape. An
/// instance of several is of the last of them.
pub(super) const SETS: [&str; 3] = [
    "GEOMETRIC_SET",
    "GEOMETRIC_CURVE_SET",
    "GEOMETRIC_SURFACE_SET",
];

/// Kinds of faces and of what is made of them.
const FACES: [&str; 11] = [
    "ADVANCED_FACE",
    "FACE_SURFACE",
    "ORIENTED_FACE",
    "SUBFACE",
    "FACE",
    "OPEN_SHELL",
    "CLOSED_SHELL",
    "CONNECTED_FACE_SET",
    "SHELL_BASED_SURFACE_MODEL",
    "FACE_BASED_SURFACE_MODEL",
    "SOLID_MODEL",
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

/// What a walk over representations has come to.
///
/// Any number of representations and sets may list one set, or one large
/// surface. It is the same each time, so the walk looks once: its work and
/// memory are in proportion to the file, and not to what is listed times what
/// lists it.
#[derive(Default)]
pub(super) struct Listed(HashSet<u64>);

impl Listed {
    /// Those of `items` that are listed for the first time, and in the place
    /// of each geometric set what is in it, as far as that is.
    pub(super) fn open(&mut self, entities: &Entities<'_>, items: Vec<u64>) -> Vec<u64> {
        let mut found = Vec::with_capacity(items.len());
        let mut pending = items;
        pending.reverse();
        while let Some(item) = pending.pop() {
            #[cfg(test)]
            tests::record_item();
            if !self.0.insert(item) {
                continue;
            }
            match entities.get(&item) {
                Some(set) if !set.is_complex() && kind_among(set, &SETS).is_some() => {
                    pending.extend(members(set).into_iter().rev());
                }
                _ => found.push(item),
            }
        }
        found
    }
}

/// The first body, face or shell that a shape representation lists, by itself
/// or in a set, in a form nothing here builds or looks for: a kind no reader
/// builds, or an instance of several kinds.
pub(super) fn unread_form(entities: &Entities<'_>) -> Option<(u64, &'static str)> {
    let form = |entity: &StepEntity<'_>| {
        if is_solid_brep(entity) || is_sheet_model(entity) {
            return None;
        }
        kind_among(entity, &UNREAD_BODY_KINDS).or_else(|| {
            entity
                .is_complex()
                .then(|| kind_among(entity, &FACES))
                .flatten()
        })
    };
    let mut listed = Listed::default();
    entities
        .values()
        .filter_map(representation_items)
        .flat_map(|items| listed.open(entities, items.unwrap_or_default()))
        .filter_map(|item| Some((item, form(entities.get(&item)?)?)))
        .min()
}

/// The surfaces that shape representations list, in file order, less those
/// a face lies on.
pub(super) fn loose_surfaces(entities: &Entities<'_>) -> Vec<LooseSurface> {
    let mut found: BTreeMap<u64, &'static str> = BTreeMap::new();
    let mut listed = Listed::default();
    for items in entities.values().filter_map(representation_items) {
        for item in listed.open(entities, items.unwrap_or_default()) {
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
    split_attr_slots(set.attrs_str())
        .into_iter()
        .find_map(|slot| match slot {
            AttrSlot::List(list) => exact_reference_list(list).ok(),
            _ => None,
        })
        .unwrap_or_default()
}

#[cfg(test)]
pub(super) mod tests {
    #![allow(clippy::unwrap_used)]

    use std::cell::Cell;
    use std::fmt::Write as _;

    use super::super::restate::restate_bodies;
    use super::super::{ImportLimits, parse_step_entities};
    use super::*;

    thread_local! {
        static ITEMS: Cell<usize> = const { Cell::new(0) };
    }

    pub(super) fn record_item() {
        ITEMS.set(ITEMS.get() + 1);
    }

    /// `count` representations that list one set of `count` surfaces, another
    /// that holds a face and itself, and the surface of that face.
    fn shared(count: usize) -> String {
        let mut text = String::from(
            "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n#1=PLANE('',#9);\n\
             #2=GEOMETRIC_SET('',(#3,#2));\n#3=ADVANCED_FACE('',(),#1,.T.);\n",
        );
        let list = |ids: std::ops::Range<usize>| {
            let ids: Vec<String> = ids.map(|id| format!("#{id}")).collect();
            ids.join(",")
        };
        writeln!(text, "#4=GEOMETRIC_SET('',({}));", list(100..100 + count)).unwrap();
        for id in 100..100 + count {
            writeln!(text, "#{id}=PLANE('',#9);").unwrap();
        }
        for id in 0..count {
            let id = 100 + count + id;
            writeln!(text, "#{id}=SHAPE_REPRESENTATION('',(#4,#2,#1),#8);").unwrap();
        }
        text + "ENDSEC;\nEND-ISO-10303-21;\n"
    }

    /// The items looked at grow with the references in the file, and not with
    /// a set's members times the representations that list it.
    #[test]
    fn a_set_that_many_list_is_opened_once() {
        for count in [10, 1000] {
            let text = shared(count);
            let limits = ImportLimits::default();
            let mut entities = parse_step_entities(&text, limits).unwrap();
            let stated = entities.len();
            let items = |walk: &mut dyn FnMut()| {
                ITEMS.set(0);
                walk();
                ITEMS.get()
            };
            // Three items of each representation and the members of the sets.
            let once = 3 * count + count + 2;
            let mut found = Vec::new();
            assert_eq!(items(&mut || found = loose_surfaces(&entities)), once);
            assert_eq!(found.len(), count);
            assert_eq!(
                items(&mut || assert!(unread_form(&entities).is_none())),
                once
            );
            let restate = &mut || {
                restate_bodies(&mut entities, limits).unwrap();
            };
            assert_eq!(items(restate), once);
            // The face got one shell and one model, for the first of them.
            assert_eq!(entities.len(), stated + 2);
        }
    }
}
