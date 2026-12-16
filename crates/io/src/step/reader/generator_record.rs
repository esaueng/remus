//! Reading the Remus surface-generator property
//! ([`crate::step::generator_record`]) back to the surfaces it names.
//!
//! The index is built once per import from the parsed entities and never
//! fails: a chain that is incomplete, ambiguous or malformed anywhere (a
//! foreign file reusing the names, an edited payload, two records naming one
//! surface) contributes nothing, and the surface it would have named imports
//! unrecorded, as before. A record found here is still untrusted: the
//! builder attaches it only once it regenerates the imported net
//! ([`crate::step::generator_record::attach_verified`]).

use std::collections::{HashMap, HashSet};

use remus_math::nurbs::generator::SurfaceGenerator;

use super::{
    AttrSlot, EntityKind, StepEntity, attr_text_value, exact_reference_list, split_attr_slots,
};
use crate::step::generator_record::{ASSIGNMENT, ITEM_NAME, PROPERTY_NAME, decode};

/// The one target of each definition a `*_DEFINITION_REPRESENTATION` links,
/// `None` for a definition linked more than once.
type Links = HashMap<u64, Option<u64>>;

fn link(links: &mut Links, entity: &StepEntity<'_>) {
    let slots = split_attr_slots(&entity.attrs);
    if let (Some(definition), Some(target)) = (
        slots.first().and_then(AttrSlot::as_ref_id),
        slots.get(1).and_then(AttrSlot::as_ref_id),
    ) {
        links
            .entry(definition)
            .and_modify(|seen| *seen = None)
            .or_insert(Some(target));
    }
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

/// Whether `id` is the `PROPERTY_DEFINITION` that assigns a generator
/// property's shape aspect its surface (whose shape representation readers
/// of product shapes skip).
pub(super) fn is_generator_assignment(entities: &HashMap<u64, StepEntity<'_>>, id: u64) -> bool {
    entities.get(&id).is_some_and(|entity| {
        entity.kind == EntityKind::PropertyDefinition
            && split_attr_slots(&entity.attrs)
                .get(1)
                .is_some_and(|text| text.text_equals(ASSIGNMENT))
    })
}

/// Every surface entity the file assigns a well-formed generating record,
/// with that record. Surfaces named by more than one record are left out.
pub(super) fn surface_generator_records(
    entities: &HashMap<u64, StepEntity<'_>>,
) -> HashMap<u64, SurfaceGenerator> {
    let mut records = Vec::new();
    let mut assignments: HashMap<u64, Option<u64>> = HashMap::new();
    let mut properties = Links::new();
    let mut shapes = Links::new();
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
                    records.push((id, aspect));
                } else if slots
                    .get(1)
                    .is_some_and(|text| text.text_equals(ASSIGNMENT))
                {
                    assignments
                        .entry(aspect)
                        .and_modify(|seen| *seen = None)
                        .or_insert(Some(id));
                }
            }
            EntityKind::PropertyDefinitionRepresentation => link(&mut properties, entity),
            EntityKind::ShapeDefinitionRepresentation => link(&mut shapes, entity),
            _ => {}
        }
    }
    records.sort_unstable();

    let kind = |id: u64, kind: EntityKind| entities.get(&id).filter(|entity| entity.kind == kind);
    let mut found: HashMap<u64, SurfaceGenerator> = HashMap::new();
    let mut ambiguous = HashSet::new();
    for (property, aspect) in records {
        if kind(aspect, EntityKind::ShapeAspect).is_none() {
            continue;
        }
        let surface = assignments
            .get(&aspect)
            .copied()
            .flatten()
            .and_then(|assignment| shapes.get(&assignment).copied().flatten())
            .and_then(|geometry| kind(geometry, EntityKind::ShapeRepresentation))
            .and_then(|geometry| only_item(geometry, 1));
        let record = properties
            .get(&property)
            .copied()
            .flatten()
            .and_then(|representation| kind(representation, EntityKind::Representation))
            .and_then(|representation| only_item(representation, 1))
            .and_then(|item| entities.get(&item))
            .filter(|item| {
                item.kind == EntityKind::Unknown
                    && item
                        .type_raw
                        .eq_ignore_ascii_case("DESCRIPTIVE_REPRESENTATION_ITEM")
            })
            .and_then(|item| {
                let slots = split_attr_slots(&item.attrs);
                if !slots
                    .first()
                    .is_some_and(|name| name.text_equals(ITEM_NAME))
                {
                    return None;
                }
                let Some(AttrSlot::Text(raw)) = slots.get(1) else {
                    return None;
                };
                decode(&attr_text_value(raw))
            });
        let (Some(surface), Some(record)) = (surface, record) else {
            continue;
        };
        if ambiguous.contains(&surface) || found.insert(surface, record).is_some() {
            found.remove(&surface);
            ambiguous.insert(surface);
        }
    }
    found
}
