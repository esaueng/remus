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

use std::collections::HashMap;

use remus_math::nurbs::generator::SurfaceGenerator;

use super::{
    AttrSlot, EntityKind, StepEntity, attr_text_value, exact_reference_list, split_attr_slots,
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

/// Every surface entity the file assigns exactly one generator declaration
/// whose payload is a well-formed record, with that record. A surface two
/// declarations resolve to is left out whatever their payloads hold, so a
/// malformed copy cannot make the other one look unique.
pub(super) fn surface_generator_records(
    entities: &HashMap<u64, StepEntity<'_>>,
) -> HashMap<u64, SurfaceGenerator> {
    // Each declaration: the record property and its aspect.
    let mut declarations = Vec::new();
    let mut assignments = Unique::new();
    let mut shapes = Unique::new();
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
                }
            }
            EntityKind::ShapeDefinitionRepresentation => {
                let slots = split_attr_slots(&entity.attrs);
                if let (Some(definition), Some(shape)) = (
                    slots.first().and_then(AttrSlot::as_ref_id),
                    slots.get(1).and_then(AttrSlot::as_ref_id),
                ) {
                    note(&mut shapes, definition, shape);
                }
            }
            _ => {}
        }
    }

    let kind = |id: u64, kind: EntityKind| entities.get(&id).filter(|entity| entity.kind == kind);
    // The surface each declaration resolves to, before any payload is read.
    let mut by_surface: Unique = HashMap::new();
    for (property, aspect) in declarations {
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
        if let Some(surface) = surface {
            note(&mut by_surface, surface, property);
        }
    }

    by_surface
        .into_iter()
        .filter_map(|(surface, property)| {
            let slots = split_attr_slots(&entities.get(&property?)?.attrs);
            let Some(AttrSlot::Text(raw)) = slots.get(1) else {
                return None;
            };
            Some((surface, decode(&attr_text_value(raw))?))
        })
        .collect()
}
