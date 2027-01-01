//! Which representations a file says belong together, and how.
//!
//! [`super::structure`] places bodies by these links, and
//! [`super::without_body`] decides by them what may be left out. Both read
//! them here, so what the one takes for a link the other does too. A link
//! that is not read here is followed by neither: [`Links::followed`] tells
//! those that are from the rest.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use super::structure::{invalid, is_type, reference, typed};
use super::{AttrSlot, IoError, StepEntity, find_exact_composite_component, split_attr_slots};

type Entities<'a> = HashMap<u64, StepEntity<'a>>;

/// The kinds of shape representations, the one all others are of first.
pub(super) const SHAPE_REPRESENTATIONS: [&str; 12] = [
    "SHAPE_REPRESENTATION",
    "ADVANCED_BREP_SHAPE_REPRESENTATION",
    "CSG_SHAPE_REPRESENTATION",
    "EDGE_BASED_WIREFRAME_SHAPE_REPRESENTATION",
    "ELEMENTARY_BREP_SHAPE_REPRESENTATION",
    "FACETED_BREP_SHAPE_REPRESENTATION",
    "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION",
    "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION",
    "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
    "NON_MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
    "SHELL_BASED_WIREFRAME_SHAPE_REPRESENTATION",
    "TESSELLATED_SHAPE_REPRESENTATION",
];

/// What a relationship of two shape representations states as one.
pub(super) struct Relationship<'e> {
    attrs: &'e str,
}

impl<'e> Relationship<'e> {
    /// That of `entity`, if it is one: a simple instance, or one of several
    /// kinds that states both the relationship and that it is of shapes.
    pub(super) fn of(entity: &'e StepEntity<'_>) -> Option<Self> {
        const SHAPES: &str = "SHAPE_REPRESENTATION_RELATIONSHIP";
        let attrs = if entity.is_complex() {
            find_exact_composite_component(&entity.attrs, SHAPES)?;
            find_exact_composite_component(&entity.attrs, "REPRESENTATION_RELATIONSHIP")?
        } else if is_type(entity, SHAPES) {
            entity.attrs_str()
        } else {
            return None;
        };
        Some(Self { attrs })
    }

    /// The two representations, as far as they are stated.
    pub(super) fn ends(&self) -> [Option<u64>; 2] {
        let slots = split_attr_slots(self.attrs);
        [2, 3].map(|slot| slots.get(slot).and_then(AttrSlot::as_ref_id))
    }

    /// The two representations.
    pub(super) fn both(&self) -> Result<[u64; 2], IoError> {
        let slots = split_attr_slots(self.attrs);
        let end = |slot| reference(&slots, slot, "SHAPE_REPRESENTATION_RELATIONSHIP");
        Ok([end(2)?, end(3)?])
    }
}

/// Whether a relationship carries a transformation.
pub(super) fn is_transformed(relation: &StepEntity<'_>) -> bool {
    relation.is_complex()
        && find_exact_composite_component(
            &relation.attrs,
            "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
        )
        .is_some()
}

/// The links between representations, and between them and products, that are
/// followed.
#[derive(Default)]
pub(super) struct Links {
    /// The relationship that places each occurrence.
    pub(super) placements: BTreeMap<u64, u64>,
    /// Representations in one frame, each with those a relationship joins to
    /// it.
    pub(super) joined: BTreeMap<u64, BTreeSet<u64>>,
    /// Product definitions, each with a representation that is its shape, in
    /// the order of the entities that say so.
    pub(super) shapes: Vec<(u64, u64)>,
    /// The entities that state all of these.
    pub(super) followed: HashSet<u64>,
}

impl Links {
    /// Those of a file whose entities are `ordered`. `is_definition` tells its
    /// product definitions.
    pub(super) fn read(
        entities: &Entities<'_>,
        ordered: &BTreeMap<u64, &StepEntity<'_>>,
        is_definition: impl Fn(u64) -> bool,
    ) -> Result<Self, IoError> {
        let mut links = Self::default();
        // Each occurrence's contextual shape representation, read first: the
        // relationship it names joins a child's frame to its parent's, so it
        // is never an untransformed link between representations.
        for (&id, entity) in ordered {
            if !is_type(entity, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
                continue;
            }
            let slots = split_attr_slots(&entity.attrs);
            let relation = reference(&slots, 0, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")?;
            let shape = typed(
                entities,
                reference(&slots, 1, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")?,
                "PRODUCT_DEFINITION_SHAPE",
            )?;
            let occurrence = reference(
                &split_attr_slots(&shape.attrs),
                2,
                "PRODUCT_DEFINITION_SHAPE",
            )?;
            if links.placements.insert(occurrence, relation).is_some() {
                return Err(invalid(format!(
                    "occurrence #{occurrence} has more than one placement (#{id})"
                )));
            }
            links.followed.insert(id);
        }
        // Only an assembly occurrence's relationship joins two frames; a
        // contextual representation of another definition relationship
        // keeps its link.
        let occurrence_relations: HashSet<u64> = links
            .placements
            .iter()
            .filter(|(occurrence, _)| {
                entities
                    .get(occurrence)
                    .is_some_and(|entity| is_type(entity, "NEXT_ASSEMBLY_USAGE_OCCURRENCE"))
            })
            .map(|(_, &relation)| relation)
            .collect();

        // Untransformed representation links, both directions.
        for (&id, entity) in ordered {
            if entity.is_complex() || occurrence_relations.contains(&id) {
                continue;
            }
            let Some(relationship) = Relationship::of(entity) else {
                continue;
            };
            let [first, second] = relationship.both()?;
            links.joined.entry(first).or_default().insert(second);
            links.joined.entry(second).or_default().insert(first);
            links.followed.insert(id);
        }
        // One that neither moves what it joins nor is a plain instance places
        // nothing.
        links
            .followed
            .extend(occurrence_relations.into_iter().filter(|relation| {
                entities.get(relation).is_some_and(|entity| {
                    Relationship::of(entity).is_some()
                        && (is_transformed(entity) || !entity.is_complex())
                })
            }));

        // The record links whose definition is gone, found once for the
        // whole file when the first dangling link needs them.
        let mut record_links = None;
        // Many may name one shape, and its record may be long.
        let mut definitions: HashMap<u64, u64> = HashMap::new();
        for (&id, entity) in ordered {
            if !is_type(entity, "SHAPE_DEFINITION_REPRESENTATION") {
                continue;
            }
            let slots = split_attr_slots(&entity.attrs);
            let shape_id = reference(&slots, 0, "SHAPE_DEFINITION_REPRESENTATION")?;
            let Some(shape) = entities.get(&shape_id) else {
                // Only a generator record's surface link may lose its
                // definition (metadata cleanup that removed the record's
                // assignment): it is no product's shape. Any other link
                // could have carried product geometry, so it still refuses.
                if record_links
                    .get_or_insert_with(|| super::generator_record::record_geometry_links(entities))
                    .contains(&id)
                {
                    continue;
                }
                return Err(invalid(format!("shape definition #{id} has no shape")));
            };
            if !is_type(shape, "PRODUCT_DEFINITION_SHAPE") {
                // A property-of-a-shape representation (validation
                // properties, for example) is not product geometry.
                continue;
            }
            let definition = if let Some(&definition) = definitions.get(&shape_id) {
                definition
            } else {
                #[cfg(test)]
                super::without_body::tests::record_scan(&shape.attrs);
                let slots = split_attr_slots(&shape.attrs);
                let definition = reference(&slots, 2, "PRODUCT_DEFINITION_SHAPE")?;
                definitions.insert(shape_id, definition);
                definition
            };
            if !is_definition(definition) {
                // A shape aspect or an occurrence's own shape.
                continue;
            }
            let representation = reference(&slots, 1, "SHAPE_DEFINITION_REPRESENTATION")?;
            links.shapes.push((definition, representation));
            links.followed.insert(id);
        }
        Ok(links)
    }
}
