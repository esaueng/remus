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
    AttrSlot, AttrSlotSpans, EntityKind, StepEntity, attr_text_value, exact_reference_list,
    find_exact_composite_component, split_attr_slots, step_string_inner,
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

/// Whether the `SHAPE_DEFINITION_REPRESENTATION` `link` can only be a
/// generator record's assignment: its representation is a
/// `SHAPE_REPRESENTATION` whose one item is a B-spline surface. Product
/// geometry is solids, shells, surface models or mapped items, never one
/// bare surface, so a reader that finds such a link's definition gone
/// (metadata cleanup that removed a record's assignment) may skip it
/// without losing product geometry, and must refuse any other dangling
/// link as before.
pub(super) fn is_record_geometry_link(
    entities: &HashMap<u64, StepEntity<'_>>,
    link: &StepEntity<'_>,
) -> bool {
    split_attr_slots(&link.attrs)
        .get(1)
        .and_then(AttrSlot::as_ref_id)
        .and_then(|geometry| entities.get(&geometry))
        .filter(|geometry| geometry.kind == EntityKind::ShapeRepresentation)
        .and_then(|geometry| only_item(geometry, 1))
        .and_then(|item| entities.get(&item))
        .is_some_and(is_bspline_surface)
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
/// whose payload is a well-formed record, with that record. A surface two
/// declarations resolve to is left out whatever their payloads hold, so a
/// malformed copy cannot make the other one look unique.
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
                let shape = slots.get(1).and_then(AttrSlot::as_ref_id);
                if let Some(shape) = shape {
                    *uses.entry(shape).or_default() += 1;
                }
                if let Some(definition) = slots.first().and_then(AttrSlot::as_ref_id) {
                    match shape {
                        Some(shape) => note(&mut shapes, definition, shape),
                        None => {
                            shapes.insert(definition, None);
                        }
                    }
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
            .filter(|geometry| uses.get(geometry) == Some(&1))
            .and_then(|geometry| kind(geometry, EntityKind::ShapeRepresentation))
            .and_then(|geometry| only_item(geometry, 1));
        if let Some(surface) = surface {
            note(&mut by_surface, surface, property);
        }
    }

    by_surface
        .into_iter()
        .filter_map(|(surface, property)| {
            let payload = exact_text(entities.get(&property?)?, 1)?;
            Some((surface, decode(&payload)?))
        })
        .collect()
}
