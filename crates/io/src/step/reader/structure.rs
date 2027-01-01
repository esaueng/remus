//! STEP product structure: named products, placed occurrences and colours.
//!
//! The flat readers ([`read_step_bodies`](super::read_step_bodies) and
//! friends) build one solid per `MANIFOLD_SOLID_BREP` in the coordinates of
//! its own representation. A file that places a part through
//! `NEXT_ASSEMBLY_USAGE_OCCURRENCE` therefore comes back with every part at
//! its definition origin and a repeated part only once. This reader keeps the
//! product structure instead:
//!
//! - every product occurrence becomes a [`StepProductNode`] carrying its
//!   product's name, in depth-first order with parents before children;
//! - every occurrence of a solid becomes its own solid root, copied and moved
//!   by the occurrence's composed rigid placement, so repeated instances are
//!   distinct roots at their own positions;
//! - `STYLED_ITEM` / `OVER_RIDING_STYLED_ITEM` surface colours on a solid or on
//!   one of its faces become topology colour attributes, and every instance
//!   copy carries them.
//!
//! Supported product layouts are the ones exporters write in practice: a
//! definition's shape is the representation its `SHAPE_DEFINITION_REPRESENTATION`
//! names, plus every representation joined to it by an untransformed
//! `SHAPE_REPRESENTATION_RELATIONSHIP` (a placement-only `SHAPE_REPRESENTATION`
//! beside an `ADVANCED_BREP_SHAPE_REPRESENTATION`, for example). An occurrence's
//! placement comes from its `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` and the
//! `ITEM_DEFINED_TRANSFORMATION` of its transformed relationship, with the
//! item order proven by representation membership exactly as the flat reader
//! proves it. Geometry-free intermediate assemblies are ordinary nodes. So is a
//! component whose shape is a sketch, a wire or some points: it has no solid,
//! and a diagnostic says that they were left out. One that holds something else
//! no body is read from, a surface for example, is refused.
//!
//! `MAPPED_ITEM`s are read by where they are listed. One in a presentation
//! (the `DRAUGHTING_MODEL` every Shapr3D export carries per product) or in no
//! representation at all places nothing. One in a product's shape
//! representation places its mapped representation by the target frame after
//! the inverse of the origin frame: another product's shape is a component
//! occurrence, paired in entity order with the parent's occurrences of that
//! component that carry no transformation (the mapped-item assembly method);
//! a representation no product owns is body geometry of the listing product,
//! nested maps composed.
//!
//! Refusals are typed and atomic: a cyclic or unreachable occurrence graph, an
//! occurrence that places geometry without a placement, mapped items that do
//! not pair one to one with untransformed occurrences, a product mapped from
//! inside body geometry, mixed units and exhausted budgets leave the caller's
//! topology untouched. Presentation is never a reason to refuse: a style chain this
//! reader does not apply (a curve style, an occurrence-specific override, a
//! malformed or out-of-range colour) is counted in [`StepPresentationSummary`]
//! and the geometry imports unchanged.
//!
//! A solid that no product reaches is still imported, as a root outside every
//! node, so a file whose product data is partial loses no geometry.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::rc::Rc;

#[cfg(test)]
#[path = "structure/name_storage_tests.rs"]
mod name_storage_tests;

use remus_math::mat::Mat4;
use remus_operations::copy::copy_and_transform_solid_detailed;
use remus_operations::transform::TransformPolicy;
use remus_topology::attributes::{ColorRgb, EntityAttributes};
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;
use remus_topology::transaction::run_append_only;

use super::without_body::WithoutBody;
use super::{
    AttrSlot, ImportLimits, IoError, OccurrencePlacementOrder, StepBuilder, StepEntity,
    StepImportDiagnostic, Tolerance, Topology, diagnostic_entity_type, ensure_input_size,
    ensure_limit, exact_reference_list, find_exact_composite_component, is_sheet_model,
    is_solid_brep, merge_split_rim_arcs, occurrence_placement_order, parse_step_entities,
    resolve_unit_scale, split_attr_slots, tessellated_bodies_only,
};

/// Deepest product nesting accepted, matching the assembly reader.
const MAX_PRODUCT_DEPTH: usize = 256;

/// One product occurrence: the root product, or a component placed in it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StepProductNode {
    /// The product's name (`PRODUCT.name`, or its `id` when the name is empty).
    pub name: String,
    /// Index of the enclosing node in [`StepStructureReadResult::nodes`];
    /// `None` for a root product.
    pub parent: Option<usize>,
}

/// What the presentation pass did, as counts.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct StepPresentationSummary {
    /// Solid definitions given a colour.
    pub solid_colours: usize,
    /// Faces given a colour (counted once per definition face).
    pub face_colours: usize,
    /// Styled items this reader did not apply: targets other than a solid or
    /// face, occurrence-specific overrides, or chains with no surface colour.
    pub unapplied_styles: usize,
    /// Items whose styles named different colours; none of them was applied.
    pub conflicting_styles: usize,
    /// Colours refused for a non-finite or out-of-range channel.
    pub invalid_colours: usize,
}

/// A STEP file read with its product structure.
#[derive(Debug)]
pub struct StepStructureReadResult {
    /// Placed solid roots: each node's own solids, in the order its
    /// representation lists them and the mapped items that place them, then
    /// its components depth-first in occurrence entity order; solids no
    /// product reaches come last. Representations that share one frame follow
    /// each other in entity order.
    pub solids: Vec<SolidId>,
    /// For each entry of [`Self::solids`], the node it belongs to; `None` for
    /// a solid no product reaches.
    pub solid_nodes: Vec<Option<usize>>,
    /// Product occurrences, parents before children.
    pub nodes: Vec<StepProductNode>,
    /// The geometry reader's import qualifications.
    pub diagnostics: Vec<StepImportDiagnostic>,
    /// The presentation pass's counts.
    pub presentation: StepPresentationSummary,
}

/// Read a STEP file's solids with their product structure, names and colours.
///
/// # Errors
/// Returns typed parse, unsupported-entity, limit or geometry errors. A refused
/// import restores existing topology.
pub fn read_step_structure(
    input: &str,
    topo: &mut Topology,
) -> Result<StepStructureReadResult, IoError> {
    read_step_structure_with_limits(input, topo, ImportLimits::default())
}

/// [`read_step_structure`] under explicit input, entity and expansion budgets.
///
/// Expanded occurrences consume `max_model_entities` independently of the
/// encoded entity count, and expanded names consume `max_input_bytes`.
///
/// # Errors
/// Same refusals and atomicity as [`read_step_structure`].
pub fn read_step_structure_with_limits(
    input: &str,
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<StepStructureReadResult, IoError> {
    ensure_input_size(input.len(), limits)?;
    let entities = parse_step_entities(input, limits)?;
    let has_geometry = entities.values().any(is_solid_brep);
    // A file whose only bodies are tessellated imports nothing; say so.
    let tessellated_only = if has_geometry {
        None
    } else {
        tessellated_bodies_only(&entities)
    };
    let unread = unread_bodies(&entities, false);
    let Some(units) = resolve_unit_scale(&entities, has_geometry)? else {
        return Ok(StepStructureReadResult {
            solids: Vec::new(),
            solid_nodes: Vec::new(),
            nodes: Vec::new(),
            diagnostics: tessellated_only
                .into_iter()
                .chain(unread)
                .chain(WithoutBody::of(&entities, &HashSet::new()).report())
                .collect(),
            presentation: StepPresentationSummary::default(),
        });
    };
    let graph = ProductGraph::read(&entities)?;
    run_append_only(topo, |topo| {
        let mut builder = StepBuilder::new(topo, &entities, units, limits)?;
        builder.legacy_cone_pcurves =
            super::legacy_cone_pcurve_header(input, limits, super::Wording::AsWritten)?;
        builder.face_origins = Some(HashMap::new());
        let placements = graph.placements(&builder, limits)?;
        let definitions = builder.build_all_solids()?;
        let face_origins = builder.face_origins.take().unwrap_or_default();
        let mut diagnostics = std::mem::take(&mut builder.diagnostics);
        diagnostics.extend(tessellated_only.clone());
        diagnostics.extend(unread.iter().cloned());
        drop(builder);
        for &(_, solid) in &definitions {
            merge_split_rim_arcs(topo, solid, Tolerance::new())?;
        }
        let definitions: BTreeMap<u64, SolidId> = definitions.into_iter().collect();
        let presentation = apply_presentation(topo, &entities, &definitions, &face_origins);
        let expansion = graph.expand(&definitions, &placements, limits)?;
        let mut used = BTreeSet::new();
        // Every copy allocates a whole solid: charge its faces, edges and
        // vertices against the model budget before allocating, so repeated
        // large parts refuse with a typed limit instead of exhausting memory.
        let mut sizes: HashMap<u64, usize> = HashMap::new();
        let mut copied = 0usize;
        let mut solids = Vec::with_capacity(expansion.instances.len());
        let mut solid_nodes = Vec::with_capacity(expansion.instances.len());
        for instance in &expansion.instances {
            let definition = definitions[&instance.brep];
            // The first identity occurrence of a definition is the definition
            // itself; every other occurrence is a moved copy, so no two roots
            // share topology.
            let solid = if instance.world == Mat4::identity() && used.insert(instance.brep) {
                definition
            } else {
                let size = if let Some(&size) = sizes.get(&instance.brep) {
                    size
                } else {
                    let size = solid_faces(topo, definition)?.len()
                        + solid_edges(topo, definition)?.len()
                        + solid_vertices(topo, definition)?.len();
                    sizes.insert(instance.brep, size);
                    size
                };
                copied = copied.saturating_add(size);
                ensure_limit(
                    "STEP occurrence copy entities",
                    copied,
                    limits.max_model_entities,
                )?;
                copy_and_transform_solid_detailed(
                    topo,
                    definition,
                    &instance.world,
                    TransformPolicy::ExactOnly,
                )?
                .0
            };
            solids.push(solid);
            solid_nodes.push(instance.node);
        }
        Ok(StepStructureReadResult {
            solids,
            solid_nodes,
            nodes: expansion.nodes,
            diagnostics,
            presentation,
        })
    })
    .map(|(result, _)| result)
}

fn invalid(reason: impl Into<String>) -> IoError {
    IoError::ParseError {
        reason: reason.into(),
    }
}

fn is_type(entity: &StepEntity<'_>, kind: &str) -> bool {
    entity.type_str().eq_ignore_ascii_case(kind)
}

fn typed<'a, 'input>(
    entities: &'a HashMap<u64, StepEntity<'input>>,
    id: u64,
    kind: &str,
) -> Result<&'a StepEntity<'input>, IoError> {
    entities
        .get(&id)
        .filter(|entity| is_type(entity, kind))
        .ok_or_else(|| invalid(format!("expected {kind} at #{id}")))
}

fn reference(slots: &[AttrSlot<'_>], index: usize, what: &str) -> Result<u64, IoError> {
    slots
        .get(index)
        .and_then(AttrSlot::as_ref_id)
        .ok_or_else(|| {
            invalid(format!(
                "{what}: attribute {index} must be an entity reference"
            ))
        })
}

fn references(slots: &[AttrSlot<'_>], index: usize, what: &str) -> Result<Vec<u64>, IoError> {
    match slots.get(index) {
        Some(AttrSlot::List(list)) => {
            exact_reference_list(list).map_err(|reason| invalid(format!("{what}: {reason}")))
        }
        _ => Err(invalid(format!("{what}: attribute {index} must be a list"))),
    }
}

/// The decoded text of a string attribute, or `None` for any other form.
fn text(slots: &[AttrSlot<'_>], index: usize) -> Option<String> {
    slots.get(index).and_then(AttrSlot::text_value)
}

// ── Product graph ───────────────────────────────────────────────────

/// How an occurrence is placed in its parent's coordinates.
#[derive(Clone, Copy)]
enum Placement {
    /// The relationship its `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` names.
    Relation(u64),
    /// A `MAPPED_ITEM` of the parent's shape that maps the child's shape.
    Mapped(u64),
}

/// One `NEXT_ASSEMBLY_USAGE_OCCURRENCE`.
struct Occurrence {
    id: u64,
    parent: u64,
    child: u64,
    /// What places it, if anything does.
    placement: Option<Placement>,
}

/// `MAPPED_ITEM(name, REPRESENTATION_MAP(origin, mapped), target)`: the
/// representation `mapped`, whose frame is `origin`, placed at `target` in the
/// representation that lists the item.
#[derive(Clone, Copy)]
struct MappedItem {
    id: u64,
    origin: u64,
    target: u64,
    mapped: u64,
}

/// Something a representation lists that puts bodies in its frame.
#[derive(Clone, Copy)]
enum Body {
    Solid(u64),
    /// A mapped item that places body geometry no product definition owns.
    Mapped(MappedItem),
}

/// A solid an entity number names or a mapped item one does.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Listed {
    Solid(u64),
    Mapped(u64),
}

/// A product definition's shape: its representations and their bodies, each
/// once, in the order they are first listed.
#[derive(Default)]
struct Shape {
    representations: BTreeSet<u64>,
    bodies: Vec<Body>,
}

/// What a representation mapped as body geometry holds: the solids and the
/// further mapped items of every representation untransformed links reach,
/// each once, in the order they are first listed.
#[derive(Default)]
struct MappedContent {
    bodies: Vec<Body>,
}

/// Occurrence transforms and each definition's own bodies, in listed order:
/// the solids of its shape (`None`, in its frame) and those its mapped items
/// place in it.
pub(super) struct Placements {
    occurrences: HashMap<u64, Mat4>,
    geometry: BTreeMap<u64, Vec<(u64, Option<Mat4>)>>,
}

pub(super) struct ProductGraph {
    /// Product definitions in entity order, with their product names.
    definitions: BTreeMap<u64, Rc<str>>,
    shapes: BTreeMap<u64, Shape>,
    /// Occurrences by parent definition, in entity order.
    children: BTreeMap<u64, Vec<Occurrence>>,
    /// Definitions that are some occurrence's child.
    used_as_child: BTreeSet<u64>,
    /// Mapped items that place an occurrence, by id.
    occurrence_maps: BTreeMap<u64, MappedItem>,
    /// Content of every linked group of representations mapped as body
    /// geometry, and the group of each member representation.
    mapped_content: Vec<MappedContent>,
    mapped_groups: BTreeMap<u64, usize>,
}

/// One placed occurrence of a body.
pub(super) struct Instance {
    /// The body's entity number.
    pub(super) brep: u64,
    pub(super) node: Option<usize>,
    /// Its placement in the file's own frame.
    pub(super) world: Mat4,
}

pub(super) struct Expansion {
    nodes: Vec<StepProductNode>,
    pub(super) instances: Vec<Instance>,
}

impl ProductGraph {
    /// The graph of the solids.
    fn read(entities: &HashMap<u64, StepEntity<'_>>) -> Result<Self, IoError> {
        Self::read_bodies(entities, false)
    }

    /// The graph of the solids, or with `sheets` of the solids and surface
    /// models, which are then placed exactly as solids are.
    #[allow(clippy::too_many_lines)]
    pub(super) fn read_bodies(
        entities: &HashMap<u64, StepEntity<'_>>,
        sheets: bool,
    ) -> Result<Self, IoError> {
        let ordered: BTreeMap<u64, &StepEntity<'_>> =
            entities.iter().map(|(&id, entity)| (id, entity)).collect();

        // Many representations may list one record.
        let solids: HashSet<u64> = entities
            .iter()
            .filter(|(_, entity)| is_solid_brep(entity))
            .map(|(&id, _)| id)
            .collect();

        // Product names, resolved once per product.
        // Definitions may all refer to one long product name, including
        // definitions that expansion never visits. Retain its decoded bytes
        // once per product, not once per referring definition.
        let mut product_names: HashMap<u64, Rc<str>> = HashMap::new();
        let mut definitions = BTreeMap::new();
        for (&id, entity) in &ordered {
            if !is_type(entity, "PRODUCT_DEFINITION")
                && !is_type(entity, "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS")
            {
                continue;
            }
            let slots = split_attr_slots(&entity.attrs);
            let formation_id = reference(&slots, 2, "PRODUCT_DEFINITION")?;
            let formation = entities
                .get(&formation_id)
                .filter(|formation| {
                    is_type(formation, "PRODUCT_DEFINITION_FORMATION")
                        || is_type(
                            formation,
                            "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE",
                        )
                })
                .ok_or_else(|| invalid(format!("product definition #{id} has no formation")))?;
            let product_id = reference(
                &split_attr_slots(&formation.attrs),
                2,
                "PRODUCT_DEFINITION_FORMATION",
            )?;
            let name = if let Some(name) = product_names.get(&product_id) {
                Rc::clone(name)
            } else {
                let product = typed(entities, product_id, "PRODUCT")?;
                let slots = split_attr_slots(&product.attrs);
                let name = text(&slots, 1)
                    .filter(|name| !name.is_empty())
                    .or_else(|| text(&slots, 0))
                    .unwrap_or_default();
                let name: Rc<str> = name.into();
                product_names.insert(product_id, Rc::clone(&name));
                name
            };
            definitions.insert(id, name);
        }

        // Each occurrence's contextual shape representation, read first: the
        // relationship it names joins a child's frame to its parent's, so it
        // is never an untransformed link between representations.
        let mut placements: BTreeMap<u64, u64> = BTreeMap::new();
        for (&id, entity) in &ordered {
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
            if placements.insert(occurrence, relation).is_some() {
                return Err(invalid(format!(
                    "occurrence #{occurrence} has more than one placement (#{id})"
                )));
            }
        }
        // Only an assembly occurrence's relationship joins two frames; a
        // contextual representation of another definition relationship
        // keeps its link.
        let occurrence_relations: BTreeSet<u64> = placements
            .iter()
            .filter(|(occurrence, _)| {
                entities
                    .get(occurrence)
                    .is_some_and(|entity| is_type(entity, "NEXT_ASSEMBLY_USAGE_OCCURRENCE"))
            })
            .map(|(_, &relation)| relation)
            .collect();

        // Untransformed representation links, both directions.
        let mut links: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
        for (&id, entity) in &ordered {
            if !is_type(entity, "SHAPE_REPRESENTATION_RELATIONSHIP")
                || occurrence_relations.contains(&id)
            {
                continue;
            }
            let slots = split_attr_slots(&entity.attrs);
            let first = reference(&slots, 2, "SHAPE_REPRESENTATION_RELATIONSHIP")?;
            let second = reference(&slots, 3, "SHAPE_REPRESENTATION_RELATIONSHIP")?;
            links.entry(first).or_default().insert(second);
            links.entry(second).or_default().insert(first);
        }
        let linked = |start: u64| -> Result<BTreeSet<u64>, IoError> {
            let mut reached = BTreeSet::new();
            let mut pending = vec![start];
            while let Some(current) = pending.pop() {
                if !reached.insert(current) {
                    continue;
                }
                ensure_limit(
                    "STEP product representations",
                    reached.len(),
                    entities.len(),
                )?;
                pending.extend(links.get(&current).into_iter().flatten().copied());
            }
            Ok(reached)
        };

        let mut shapes: BTreeMap<u64, Shape> = BTreeMap::new();
        // The record links whose definition is gone, found once for the
        // whole file when the first dangling link needs them.
        let mut record_links = None;
        for (&id, entity) in &ordered {
            if !is_type(entity, "SHAPE_DEFINITION_REPRESENTATION") {
                continue;
            }
            let slots = split_attr_slots(&entity.attrs);
            let Some(shape) =
                entities.get(&reference(&slots, 0, "SHAPE_DEFINITION_REPRESENTATION")?)
            else {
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
            let definition = reference(
                &split_attr_slots(&shape.attrs),
                2,
                "PRODUCT_DEFINITION_SHAPE",
            )?;
            if !definitions.contains_key(&definition) {
                // A shape aspect or an occurrence's own shape.
                continue;
            }
            let representation = reference(&slots, 1, "SHAPE_DEFINITION_REPRESENTATION")?;
            // Every representation untransformed links reach shares the
            // definition's coordinate frame.
            let reached = linked(representation)?;
            let entry = shapes.entry(definition).or_default();
            entry.representations.extend(reached);
            ensure_limit(
                "STEP product representations",
                entry.representations.len(),
                entities.len(),
            )?;
        }
        // Which definitions own each representation.
        let mut owners: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        for (&definition, shape) in &shapes {
            for &representation in &shape.representations {
                owners.entry(representation).or_default().push(definition);
            }
        }

        // Solids and mapped items of each definition's shape. A mapped item
        // in a presentation (a `DRAUGHTING_MODEL`, say) or in a
        // representation no product reaches places nothing and is ignored;
        // one in a product's shape representation places either another
        // product's shape (an occurrence, paired below) or body geometry no
        // product owns.
        let mut component_maps: BTreeMap<(u64, u64), Vec<MappedItem>> = BTreeMap::new();
        let mut geometry_reps: Vec<u64> = Vec::new();
        for (&definition, shape) in &mut shapes {
            let mut seen = BTreeSet::new();
            let mut listed = Vec::new();
            for &representation in &shape.representations {
                let content = representation_content(entities, &solids, representation, sheets)?;
                listed.extend(content.into_iter().filter(|&item| seen.insert(item)));
            }
            for item in listed {
                let id = match item {
                    Listed::Solid(brep) => {
                        shape.bodies.push(Body::Solid(brep));
                        continue;
                    }
                    Listed::Mapped(id) => id,
                };
                let item = mapped_item(entities, id)?;
                match owners.get(&item.mapped).map(Vec::as_slice) {
                    None | Some([]) => {
                        geometry_reps.push(item.mapped);
                        shape.bodies.push(Body::Mapped(item));
                    }
                    Some(&[child]) if child != definition => {
                        component_maps
                            .entry((definition, child))
                            .or_default()
                            .push(item);
                    }
                    Some(&[_]) => {
                        return Err(invalid(format!(
                            "mapped item #{id} maps product definition #{definition}'s \
                             shape into itself"
                        )));
                    }
                    Some(_) => {
                        return Err(invalid(format!(
                            "mapped item #{id} maps representation #{}, which several \
                             product definitions share",
                            item.mapped
                        )));
                    }
                }
            }
        }

        for items in component_maps.values_mut() {
            items.sort_unstable_by_key(|item| item.id);
        }

        // Content of every representation mapped as body geometry, nested
        // mapped items included. A product's shape mapped from inside body
        // geometry has no occurrence to name it.
        // Representations joined by untransformed links share one content,
        // read once per linked group, so memory stays linear in the file.
        let mut mapped_content: Vec<MappedContent> = Vec::new();
        let mut mapped_groups: BTreeMap<u64, usize> = BTreeMap::new();
        while let Some(representation) = geometry_reps.pop() {
            if mapped_groups.contains_key(&representation) {
                continue;
            }
            ensure_limit(
                "STEP mapped representations",
                mapped_groups.len() + 1,
                entities.len(),
            )?;
            let group = mapped_content.len();
            let members = linked(representation)?;
            let mut content = MappedContent::default();
            let mut seen = BTreeSet::new();
            let mut listed = Vec::new();
            for &member in &members {
                mapped_groups.insert(member, group);
            }
            for member in members {
                if owners.contains_key(&member) {
                    return Err(invalid(format!(
                        "mapped representation #{representation} is linked to a product's shape"
                    )));
                }
                let content = representation_content(entities, &solids, member, sheets)?;
                listed.extend(content.into_iter().filter(|&item| seen.insert(item)));
            }
            for item in listed {
                let id = match item {
                    Listed::Solid(brep) => {
                        content.bodies.push(Body::Solid(brep));
                        continue;
                    }
                    Listed::Mapped(id) => id,
                };
                let item = mapped_item(entities, id)?;
                if owners.contains_key(&item.mapped) {
                    return Err(IoError::UnsupportedEntity {
                        entity: "MAPPED_ITEM".to_string(),
                    });
                }
                geometry_reps.push(item.mapped);
                content.bodies.push(Body::Mapped(item));
            }
            mapped_content.push(content);
        }

        let mut children: BTreeMap<u64, Vec<Occurrence>> = BTreeMap::new();
        let mut used_as_child = BTreeSet::new();
        for (&id, entity) in &ordered {
            if !is_type(entity, "NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
                continue;
            }
            let slots = split_attr_slots(&entity.attrs);
            let parent = reference(&slots, 3, "NEXT_ASSEMBLY_USAGE_OCCURRENCE")?;
            let child = reference(&slots, 4, "NEXT_ASSEMBLY_USAGE_OCCURRENCE")?;
            for definition in [parent, child] {
                if !definitions.contains_key(&definition) {
                    return Err(invalid(format!(
                        "occurrence #{id} names #{definition}, which is not a product definition"
                    )));
                }
            }
            used_as_child.insert(child);
            children.entry(parent).or_default().push(Occurrence {
                id,
                parent,
                child,
                placement: placements.get(&id).copied().map(Placement::Relation),
            });
        }

        // Pair the mapped items that place a component with the parent's
        // occurrences of that component that carry no transformation, in
        // entity order. Occurrences of one component under one parent are
        // interchangeable (same product, same subtree), so the order decides
        // nothing but which of them each placement names.
        let mut occurrence_maps = BTreeMap::new();
        for (&(parent, child), items) in &component_maps {
            let mut open: Vec<&mut Occurrence> = children
                .get_mut(&parent)
                .into_iter()
                .flatten()
                .filter(|occurrence| occurrence.child == child)
                .filter(|occurrence| match occurrence.placement {
                    None => true,
                    Some(Placement::Relation(relation)) => entities
                        .get(&relation)
                        .is_some_and(|entity| !is_transformed(entity)),
                    Some(Placement::Mapped(_)) => false,
                })
                .collect();
            if open.len() != items.len() {
                return Err(invalid(format!(
                    "{} mapped items place product definition #{child} in #{parent}, \
                     which has {} occurrences of it without a transformed placement",
                    items.len(),
                    open.len()
                )));
            }
            for (occurrence, item) in open.iter_mut().zip(items) {
                if let Some(Placement::Relation(relation)) = occurrence.placement {
                    // The untransformed relationship must still join the
                    // child's shape and the parent's.
                    let slots = split_attr_slots(&entities[&relation].attrs);
                    let first = reference(&slots, 2, "SHAPE_REPRESENTATION_RELATIONSHIP")?;
                    let second = reference(&slots, 3, "SHAPE_REPRESENTATION_RELATIONSHIP")?;
                    let in_shape = |definition: u64, rep: u64| {
                        shapes
                            .get(&definition)
                            .is_some_and(|shape| shape.representations.contains(&rep))
                    };
                    if !(in_shape(child, first) && in_shape(parent, second)
                        || in_shape(child, second) && in_shape(parent, first))
                    {
                        return Err(invalid(format!(
                            "occurrence #{} relationship #{relation} does not join its child \
                             and parent shapes",
                            occurrence.id
                        )));
                    }
                }
                occurrence.placement = Some(Placement::Mapped(item.id));
                occurrence_maps.insert(item.id, *item);
            }
        }
        Ok(Self {
            definitions,
            shapes,
            children,
            used_as_child,
            occurrence_maps,
            mapped_content,
            mapped_groups,
        })
    }

    /// Every placed occurrence's transform from child into parent coordinates,
    /// and every definition's mapped body geometry in its own coordinates.
    pub(super) fn placements(
        &self,
        builder: &StepBuilder<'_>,
        limits: ImportLimits,
    ) -> Result<Placements, IoError> {
        let mut occurrences = HashMap::new();
        for occurrence in self.children.values().flatten() {
            let transform = match occurrence.placement {
                None => continue,
                Some(Placement::Relation(relation)) => occurrence_transform(
                    builder,
                    occurrence,
                    relation,
                    self.shapes.get(&occurrence.child),
                    self.shapes.get(&occurrence.parent),
                )?,
                Some(Placement::Mapped(item)) => {
                    mapped_transform(builder, &self.occurrence_maps[&item])?
                }
            };
            occurrences.insert(occurrence.id, transform);
        }

        // Each definition's bodies, nested maps composed outside in. Every
        // map visited is charged, so maps that nest without holding solids
        // cannot multiply work unboundedly.
        let mut item_transforms: HashMap<u64, Mat4> = HashMap::new();
        let mut visited = 0usize;
        let mut geometry = BTreeMap::new();
        let maps = |bodies: &[Body]| {
            let mapped = |body: &&Body| matches!(body, Body::Mapped(_));
            bodies.iter().filter(mapped).count()
        };
        for (&definition, shape) in &self.shapes {
            let mut placed = Vec::new();
            let mut mapped_solids = 0usize;
            // Maps are charged as they are pushed, so the pending stack
            // never holds more than the budget allows and the file's own
            // solids.
            visited = visited.saturating_add(maps(&shape.bodies));
            ensure_limit(
                "expanded STEP mapped items",
                visited,
                limits.max_model_entities,
            )?;
            let mut stack: Vec<(Body, Option<Mat4>, usize)> = shape
                .bodies
                .iter()
                .rev()
                .map(|&body| (body, None, 1))
                .collect();
            while let Some((body, outer, depth)) = stack.pop() {
                let item = match body {
                    Body::Solid(brep) => {
                        placed.push((brep, outer));
                        continue;
                    }
                    Body::Mapped(item) => item,
                };
                ensure_limit("STEP mapped item depth", depth, MAX_PRODUCT_DEPTH)?;
                let local = if let Some(&local) = item_transforms.get(&item.id) {
                    local
                } else {
                    let local = mapped_transform(builder, &item)?;
                    item_transforms.insert(item.id, local);
                    local
                };
                let world = outer.unwrap_or_else(Mat4::identity) * local;
                if world.0.iter().flatten().any(|value| !value.is_finite()) {
                    return Err(invalid("non-finite composed mapped item placement"));
                }
                let content = &self.mapped_content[self.mapped_groups[&item.mapped]];
                let nested = maps(&content.bodies);
                mapped_solids = mapped_solids.saturating_add(content.bodies.len() - nested);
                ensure_limit(
                    "expanded STEP mapped items",
                    visited.saturating_add(mapped_solids),
                    limits.max_model_entities,
                )?;
                visited = visited.saturating_add(nested);
                ensure_limit(
                    "expanded STEP mapped items",
                    visited,
                    limits.max_model_entities,
                )?;
                for &body in content.bodies.iter().rev() {
                    stack.push((body, Some(world), depth + 1));
                }
            }
            if !placed.is_empty() {
                geometry.insert(definition, placed);
            }
        }
        Ok(Placements {
            occurrences,
            geometry,
        })
    }

    /// Every definition that holds a solid or has one somewhere below it,
    /// found once by walking occurrences upward from the definitions with
    /// solids: linear in the occurrence count, however often definitions are
    /// shared.
    fn with_geometry<T>(&self, geometry: &BTreeMap<u64, T>) -> BTreeSet<u64> {
        let mut parents: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        for occurrence in self.children.values().flatten() {
            parents
                .entry(occurrence.child)
                .or_default()
                .push(occurrence.parent);
        }
        let mut found: BTreeSet<u64> = geometry.keys().copied().collect();
        let mut pending: Vec<u64> = found.iter().copied().collect();
        while let Some(id) = pending.pop() {
            for &parent in parents.get(&id).into_iter().flatten() {
                if found.insert(parent) {
                    pending.push(parent);
                }
            }
        }
        found
    }

    #[allow(clippy::too_many_lines)]
    pub(super) fn expand<T>(
        &self,
        definitions: &BTreeMap<u64, T>,
        placements: &Placements,
        limits: ImportLimits,
    ) -> Result<Expansion, IoError> {
        struct Frame {
            definition: u64,
            parent: Option<usize>,
            world: Mat4,
            depth: usize,
        }
        let transforms = &placements.occurrences;
        let with_geometry = self.with_geometry(&placements.geometry);
        let mut nodes = Vec::new();
        let mut instances = Vec::new();
        let mut reached = BTreeSet::new();
        let mut visited = BTreeSet::new();
        let mut name_bytes = 0usize;
        // Roots: definitions with a shape or with components, that no
        // occurrence uses. Pushed in reverse so the stack pops them in order.
        let mut stack: Vec<Frame> = self
            .definitions
            .keys()
            .filter(|id| {
                !self.used_as_child.contains(id)
                    && (self.shapes.contains_key(id) || self.children.contains_key(id))
            })
            .rev()
            .map(|&definition| Frame {
                definition,
                parent: None,
                world: Mat4::identity(),
                depth: 1,
            })
            .collect();
        while let Some(frame) = stack.pop() {
            ensure_limit("STEP assembly depth", frame.depth, MAX_PRODUCT_DEPTH)?;
            ensure_limit(
                "expanded STEP occurrences",
                nodes.len() + 1,
                limits.max_model_entities,
            )?;
            let name = &self.definitions[&frame.definition];
            name_bytes = name_bytes.saturating_add(name.len());
            ensure_limit(
                "expanded STEP name bytes",
                name_bytes,
                limits.max_input_bytes,
            )?;
            let node = nodes.len();
            nodes.push(StepProductNode {
                name: name.to_string(),
                parent: frame.parent,
            });
            visited.insert(frame.definition);
            for &(brep, local) in placements
                .geometry
                .get(&frame.definition)
                .into_iter()
                .flatten()
            {
                if !definitions.contains_key(&brep) {
                    return Err(invalid(format!("solid #{brep} was not built")));
                }
                ensure_limit(
                    "expanded STEP occurrences",
                    instances.len() + 1,
                    limits.max_model_entities,
                )?;
                let world = local.map_or(frame.world, |local| frame.world * local);
                if world.0.iter().flatten().any(|value| !value.is_finite()) {
                    return Err(invalid("non-finite composed mapped item placement"));
                }
                reached.insert(brep);
                instances.push(Instance {
                    brep,
                    node: Some(node),
                    world,
                });
            }
            let occurrences = self.children.get(&frame.definition);
            for occurrence in occurrences.into_iter().flatten().rev() {
                let local = match transforms.get(&occurrence.id) {
                    Some(&transform) => transform,
                    None if with_geometry.contains(&occurrence.child) => {
                        return Err(invalid(format!(
                            "occurrence #{} places geometry but has no placement",
                            occurrence.id
                        )));
                    }
                    None => Mat4::identity(),
                };
                let world = frame.world * local;
                if world.0.iter().flatten().any(|value| !value.is_finite()) {
                    return Err(invalid("non-finite composed assembly placement"));
                }
                stack.push(Frame {
                    definition: occurrence.child,
                    parent: Some(node),
                    world,
                    depth: frame.depth + 1,
                });
            }
        }
        if let Some(stranded) = self
            .children
            .keys()
            .chain(self.used_as_child.iter())
            .find(|id| !visited.contains(id))
        {
            return Err(invalid(format!(
                "product definition #{stranded} is in an unreachable or cyclic assembly"
            )));
        }
        for &brep in definitions.keys() {
            if !reached.contains(&brep) {
                ensure_limit(
                    "expanded STEP occurrences",
                    instances.len() + 1,
                    limits.max_model_entities,
                )?;
                instances.push(Instance {
                    brep,
                    node: None,
                    world: Mat4::identity(),
                });
            }
        }
        Ok(Expansion { nodes, instances })
    }
}

/// Largest entry-wise difference from the identity of a placement that moves
/// nothing: rounding in a frame's directions, and in a frame product of
/// ordinary model size.
const UNMOVED: f64 = 1e-9;

/// What a flat reader, which builds each solid once where it is defined,
/// leaves out of the file's product structure: `None` when every solid
/// occurs once and unmoved, so nothing.
///
/// A structure this reader would refuse is not judged: it says nothing a
/// flat import could be compared with.
pub(super) fn unplaced_occurrences(
    builder: &StepBuilder<'_>,
    definitions: &[(u64, SolidId)],
    limits: ImportLimits,
) -> Option<StepImportDiagnostic> {
    let entities = builder.entities;
    if definitions.is_empty()
        || !entities.values().any(|entity| {
            is_type(entity, "NEXT_ASSEMBLY_USAGE_OCCURRENCE") || is_type(entity, "MAPPED_ITEM")
        })
    {
        return None;
    }
    let graph = ProductGraph::read(entities).ok()?;
    let placements = graph.placements(builder, limits).ok()?;
    let definitions: BTreeMap<u64, SolidId> = definitions.iter().copied().collect();
    let instances = graph
        .expand(&definitions, &placements, limits)
        .ok()?
        .instances;
    let moved = instances
        .iter()
        .filter(|instance| {
            let identity = Mat4::identity();
            let entries = instance.world.0.iter().flatten();
            !entries
                .zip(identity.0.iter().flatten())
                .all(|(a, b)| (a - b).abs() <= UNMOVED)
        })
        .count();
    if moved == 0 && instances.len() == definitions.len() {
        return None;
    }
    let mut occurrences: BTreeMap<u64, usize> = BTreeMap::new();
    for instance in &instances {
        *occurrences.entry(instance.brep).or_default() += 1;
    }
    Some(StepImportDiagnostic::OccurrencesNotPlaced {
        solid_count: definitions.len(),
        occurrence_count: instances.len(),
        moved_occurrence_count: moved,
        repeated_solid_count: occurrences.values().filter(|&&count| count > 1).count(),
    })
}

/// Exact body kinds of ISO 10303-42 that a shape representation can list and
/// that no reader here builds.
pub(super) const UNREAD_BODY_KINDS: [&str; 10] = [
    "FACETED_BREP",
    "FACETED_BREP_AND_BREP_WITH_VOIDS",
    "FACE_BASED_SURFACE_MODEL",
    "CSG_SOLID",
    "SWEPT_AREA_SOLID",
    "EXTRUDED_AREA_SOLID",
    "REVOLVED_AREA_SOLID",
    "SWEPT_FACE_SOLID",
    "EXTRUDED_FACE_SOLID",
    "REVOLVED_FACE_SOLID",
];

/// The exact bodies a shape representation lists and this import does not
/// build, one report per kind: the kinds no reader builds, and surface
/// models where the caller asked for solids alone.
pub(super) fn unread_bodies(
    entities: &HashMap<u64, StepEntity<'_>>,
    include_sheets: bool,
) -> Vec<StepImportDiagnostic> {
    const SHEET: &str = "SHELL_BASED_SURFACE_MODEL";
    let kind_of = |entity: &StepEntity<'_>| {
        UNREAD_BODY_KINDS
            .into_iter()
            .chain((!include_sheets).then_some(SHEET))
            .find(|kind| is_type(entity, kind))
    };
    // Most files hold none; only then are representations read.
    let candidates: BTreeMap<u64, &'static str> = entities
        .iter()
        .filter_map(|(&id, entity)| kind_of(entity).map(|kind| (id, kind)))
        .collect();
    if candidates.is_empty() {
        return Vec::new();
    }
    let listed: BTreeSet<u64> = entities
        .values()
        .filter_map(representation_items)
        .flatten()
        .flatten()
        .filter(|item| candidates.contains_key(item))
        .collect();
    let mut found: BTreeMap<&'static str, (u64, usize)> = BTreeMap::new();
    for id in listed {
        found.entry(candidates[&id]).or_insert((id, 0)).1 += 1;
    }
    found
        .into_iter()
        .map(
            |(body_type, (body_entity, body_count))| StepImportDiagnostic::BodiesNotRead {
                body_type,
                body_entity,
                body_count,
            },
        )
        .collect()
}

/// Whether this reader lists the items of `entity`: a simple instance of any
/// shape representation type (`SHAPE_REPRESENTATION`,
/// `ADVANCED_BREP_SHAPE_REPRESENTATION`, `ELEMENTARY_BREP_SHAPE_REPRESENTATION`
/// and the like), never a `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`.
///
/// Constant work whatever the token's length: many maps may name one
/// representation, so its type is compared by its fixed-length suffix only.
pub(super) fn is_shape_representation(entity: &StepEntity<'_>) -> bool {
    const SUFFIX: &[u8] = b"SHAPE_REPRESENTATION";
    let kind = entity.type_str().as_bytes();
    !entity.is_complex()
        && kind.len() >= SUFFIX.len()
        && kind[kind.len() - SUFFIX.len()..].eq_ignore_ascii_case(SUFFIX)
        && !kind.eq_ignore_ascii_case(b"CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
}

/// The shape representations of the standard that state shape by surfaces or
/// facets, beside those for exact solids.
const SURFACE_REPRESENTATIONS: [&str; 4] = [
    "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
    "NON_MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
    "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION",
    "FACETED_BREP_SHAPE_REPRESENTATION",
];

/// Whether `entity` is one of [`SURFACE_REPRESENTATIONS`] and lists one of
/// `bodies`. A malformed item list holds none.
pub(super) fn lists_as_surfaces(entity: &StepEntity<'_>, bodies: &HashSet<u64>) -> bool {
    SURFACE_REPRESENTATIONS
        .iter()
        .any(|kind| entity.type_str().eq_ignore_ascii_case(kind))
        && representation_items(entity)
            .and_then(Result::ok)
            .is_some_and(|items| items.iter().any(|item| bodies.contains(item)))
}

/// The item list of a shape representation, or `None` for other entities.
pub(super) fn representation_items(entity: &StepEntity<'_>) -> Option<Result<Vec<u64>, IoError>> {
    if !is_shape_representation(entity) {
        return None;
    }
    let slots = split_attr_slots(&entity.attrs);
    Some(references(&slots, 1, entity.type_str()))
}

/// Those of `solids`, which are all there are, and the mapped items that one
/// shape representation lists, in its order.
fn representation_content(
    entities: &HashMap<u64, StepEntity<'_>>,
    solids: &HashSet<u64>,
    representation: u64,
    sheets: bool,
) -> Result<Vec<Listed>, IoError> {
    let Some(entity) = entities.get(&representation) else {
        return Err(invalid(format!("missing representation #{representation}")));
    };
    let Some(items) = representation_items(entity) else {
        return Ok(Vec::new());
    };
    Ok(items?
        .into_iter()
        .filter_map(|item| match entities.get(&item) {
            Some(entity) if solids.contains(&item) || (sheets && is_sheet_model(entity)) => {
                Some(Listed::Solid(item))
            }
            Some(entity) if is_type(entity, "MAPPED_ITEM") => Some(Listed::Mapped(item)),
            _ => None,
        })
        .collect())
}

/// A `MAPPED_ITEM` and its `REPRESENTATION_MAP`, read by reference.
fn mapped_item(entities: &HashMap<u64, StepEntity<'_>>, id: u64) -> Result<MappedItem, IoError> {
    let slots = split_attr_slots(&typed(entities, id, "MAPPED_ITEM")?.attrs);
    let map = reference(&slots, 1, "MAPPED_ITEM")?;
    let target = reference(&slots, 2, "MAPPED_ITEM")?;
    let slots = split_attr_slots(&typed(entities, map, "REPRESENTATION_MAP")?.attrs);
    let mapped = reference(&slots, 1, "REPRESENTATION_MAP")?;
    // Listed in a product's shape, the map places geometry: what it maps
    // must be a shape representation whose items this reader lists, or its
    // geometry would vanish unread. The test is the one `representation_items`
    // applies, so no target passes it and goes unlisted; a solid the body
    // reader finds in no representation it reads is refused there. A type
    // check only: many maps may share one large representation.
    if !entities.get(&mapped).is_some_and(is_shape_representation) {
        return Err(invalid(format!(
            "mapped item #{id} maps #{mapped}, which is not a shape representation"
        )));
    }
    Ok(MappedItem {
        id,
        origin: reference(&slots, 0, "REPRESENTATION_MAP")?,
        target,
        mapped,
    })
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

/// A mapped item's rigid transform from the mapped representation's
/// coordinates into the listing representation's: the target frame after the
/// inverse of the origin frame.
fn mapped_transform(builder: &StepBuilder<'_>, item: &MappedItem) -> Result<Mat4, IoError> {
    let origin = super::assembly::placement(builder, item.origin)?;
    let target = super::assembly::placement(builder, item.target)?;
    let inverse = origin
        .inverse()
        .map_err(|_| invalid(format!("mapped item #{} has a singular origin", item.id)))?;
    let result = target * inverse;
    if result.0.iter().flatten().any(|value| !value.is_finite()) {
        return Err(invalid(format!(
            "mapped item #{} has a non-finite transform",
            item.id
        )));
    }
    Ok(result)
}

/// One occurrence's rigid transform from child into parent coordinates.
fn occurrence_transform(
    builder: &StepBuilder<'_>,
    occurrence: &Occurrence,
    relation_id: u64,
    child: Option<&Shape>,
    parent: Option<&Shape>,
) -> Result<Mat4, IoError> {
    let entities = builder.entities;
    let relation = entities
        .get(&relation_id)
        .ok_or_else(|| invalid(format!("missing occurrence relationship #{relation_id}")))?;
    let (base, transformation) = if relation.is_complex() {
        (
            find_exact_composite_component(&relation.attrs, "REPRESENTATION_RELATIONSHIP"),
            find_exact_composite_component(
                &relation.attrs,
                "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
            ),
        )
    } else {
        (None, None)
    };
    let (Some(base), Some(transformation)) = (base, transformation) else {
        return Err(invalid(format!(
            "occurrence #{} needs a transformed shape relationship, got {}",
            occurrence.id,
            diagnostic_entity_type(relation)
        )));
    };
    let slots = split_attr_slots(base);
    let first_rep = reference(&slots, 2, "REPRESENTATION_RELATIONSHIP")?;
    let second_rep = reference(&slots, 3, "REPRESENTATION_RELATIONSHIP")?;
    let in_shape = |shape: Option<&Shape>, rep: u64| {
        shape.is_some_and(|shape| shape.representations.contains(&rep))
    };
    // ISO 10303-43 orders a relationship child then parent; some writers
    // reverse it. Representation ownership decides which, and must decide.
    let (child_rep, parent_rep) = match (
        in_shape(child, first_rep) && in_shape(parent, second_rep),
        in_shape(child, second_rep) && in_shape(parent, first_rep),
    ) {
        (true, false) => (first_rep, second_rep),
        (false, true) => (second_rep, first_rep),
        _ => {
            return Err(invalid(format!(
                "occurrence #{} relationship #{relation_id} does not join its child and parent shapes",
                occurrence.id
            )));
        }
    };
    let transformation = typed(
        entities,
        reference(&split_attr_slots(transformation), 0, "transformation")?,
        "ITEM_DEFINED_TRANSFORMATION",
    )?;
    let slots = split_attr_slots(&transformation.attrs);
    let first_item = reference(&slots, 2, "ITEM_DEFINED_TRANSFORMATION")?;
    let second_item = reference(&slots, 3, "ITEM_DEFINED_TRANSFORMATION")?;
    let items = |rep: u64| -> Result<BTreeSet<u64>, IoError> {
        let entity = entities
            .get(&rep)
            .ok_or_else(|| invalid(format!("missing representation #{rep}")))?;
        match representation_items(entity) {
            Some(items) => Ok(items?.into_iter().collect()),
            None => Err(IoError::UnsupportedEntity {
                entity: diagnostic_entity_type(entity),
            }),
        }
    };
    let child_items = items(child_rep)?;
    let parent_items = items(parent_rep)?;
    let order = occurrence_placement_order(
        [
            child_items.contains(&first_item),
            child_items.contains(&second_item),
        ],
        [
            parent_items.contains(&first_item),
            parent_items.contains(&second_item),
        ],
    )?;
    let (child_frame, parent_frame) = match order {
        Some(OccurrencePlacementOrder::Schema) => (first_item, second_item),
        Some(OccurrencePlacementOrder::Historical) => (second_item, first_item),
        None => {
            return Err(invalid(format!(
                "occurrence #{} placement items are not members of its representations",
                occurrence.id
            )));
        }
    };
    let child_frame = super::assembly::placement(builder, child_frame)?;
    let parent_frame = super::assembly::placement(builder, parent_frame)?;
    let inverse = child_frame
        .inverse()
        .map_err(|_| invalid("singular component placement"))?;
    let result = parent_frame * inverse;
    if result.0.iter().flatten().any(|value| !value.is_finite()) {
        return Err(invalid("non-finite occurrence transform"));
    }
    Ok(result)
}

// ── Presentation ────────────────────────────────────────────────────

/// Named colours of `DRAUGHTING_PRE_DEFINED_COLOUR` (ISO 10303-46).
fn predefined_colour(name: &str) -> Option<(f64, f64, f64)> {
    Some(match name.to_ascii_lowercase().as_str() {
        "red" => (1.0, 0.0, 0.0),
        "green" => (0.0, 1.0, 0.0),
        "blue" => (0.0, 0.0, 1.0),
        "yellow" => (1.0, 1.0, 0.0),
        "magenta" => (1.0, 0.0, 1.0),
        "cyan" => (0.0, 1.0, 1.0),
        "black" => (0.0, 0.0, 0.0),
        "white" => (1.0, 1.0, 1.0),
        _ => return None,
    })
}

#[derive(Clone, Copy)]
enum Resolved {
    Colour(ColorRgb),
    /// The chain names a colour this reader refuses (out of range).
    Invalid,
    /// The chain names two different colours.
    Conflict,
    /// No surface fill colour in the chain.
    None,
}

/// The surface fill colour a style list names, following
/// `PRESENTATION_STYLE_ASSIGNMENT` → `SURFACE_STYLE_USAGE` →
/// `SURFACE_SIDE_STYLE` → `SURFACE_STYLE_FILL_AREA` → `FILL_AREA_STYLE` →
/// `FILL_AREA_STYLE_COLOUR`. A chain that names two different colours is a
/// conflict and resolves to none.
/// Folds one more resolved colour into `found`: two different colours are a
/// conflict, and a conflict stays one.
fn combine(found: Resolved, next: Resolved) -> Resolved {
    match (found, next) {
        (Resolved::Conflict, _) | (_, Resolved::Conflict) => Resolved::Conflict,
        (Resolved::Colour(a), Resolved::Colour(b)) if a != b => Resolved::Conflict,
        (Resolved::Colour(a), _) => Resolved::Colour(a),
        (found, Resolved::None) => found,
        (_, next) => next,
    }
}

/// Resolves surface fill colours through the style chain, each entity once.
///
/// A chain shares entities freely (one assignment listed N times, one usage
/// referenced by N assignments), so every level is memoized by entity id and
/// every reference list is deduplicated: the work is bounded by the number
/// of distinct references in the file, not by the number of paths through it.
struct StyleResolver<'a, 'input> {
    entities: &'a HashMap<u64, StepEntity<'input>>,
    memo: HashMap<u64, Resolved>,
}

impl StyleResolver<'_, '_> {
    fn list(&self, id: u64, index: usize) -> BTreeSet<u64> {
        self.entities
            .get(&id)
            .and_then(|entity| match split_attr_slots(&entity.attrs).get(index) {
                Some(AttrSlot::List(list)) => exact_reference_list(list).ok(),
                _ => None,
            })
            .unwrap_or_default()
            .into_iter()
            .collect()
    }

    fn single(&self, id: u64, index: usize) -> Option<u64> {
        self.entities.get(&id).and_then(|entity| {
            split_attr_slots(&entity.attrs)
                .get(index)
                .and_then(AttrSlot::as_ref_id)
        })
    }

    fn is(&self, id: u64, kinds: &[&str]) -> bool {
        self.entities
            .get(&id)
            .is_some_and(|entity| kinds.iter().any(|kind| is_type(entity, kind)))
    }

    fn memoized(&mut self, id: u64, resolve: impl FnOnce(&mut Self) -> Resolved) -> Resolved {
        if let Some(&known) = self.memo.get(&id) {
            return known;
        }
        // Provisionally none, so a malformed self-reference terminates.
        self.memo.insert(id, Resolved::None);
        let resolved = resolve(self);
        self.memo.insert(id, resolved);
        resolved
    }

    /// `FILL_AREA_STYLE` → its `FILL_AREA_STYLE_COLOUR`s.
    fn area(&mut self, id: u64) -> Resolved {
        self.memoized(id, |this| {
            let mut found = Resolved::None;
            for colour in this.list(id, 1) {
                if this.is(colour, &["FILL_AREA_STYLE_COLOUR"]) {
                    found = combine(found, this.fill_colour(colour));
                }
            }
            found
        })
    }

    /// `FILL_AREA_STYLE_COLOUR` → its colour entity, parsed once however
    /// many areas share either of them.
    fn fill_colour(&mut self, id: u64) -> Resolved {
        self.memoized(id, |this| {
            let Some(colour) = this.single(id, 1) else {
                return Resolved::None;
            };
            this.memoized(colour, |this| {
                this.entities
                    .get(&colour)
                    .map_or(Resolved::None, colour_value)
            })
        })
    }

    /// `SURFACE_STYLE_FILL_AREA` → its `FILL_AREA_STYLE`.
    fn fill(&mut self, id: u64) -> Resolved {
        self.memoized(id, |this| match this.single(id, 0) {
            Some(area) if this.is(area, &["FILL_AREA_STYLE"]) => this.area(area),
            _ => Resolved::None,
        })
    }

    /// `SURFACE_SIDE_STYLE` → its `SURFACE_STYLE_FILL_AREA`s.
    fn side(&mut self, id: u64) -> Resolved {
        self.memoized(id, |this| {
            let mut found = Resolved::None;
            for fill in this.list(id, 1) {
                if this.is(fill, &["SURFACE_STYLE_FILL_AREA"]) {
                    found = combine(found, this.fill(fill));
                }
            }
            found
        })
    }

    /// `SURFACE_STYLE_USAGE` (both or positive side) → `SURFACE_SIDE_STYLE`.
    fn usage(&mut self, id: u64) -> Resolved {
        self.memoized(id, |this| {
            let negative = this.entities.get(&id).is_some_and(|entity| {
                matches!(
                    split_attr_slots(&entity.attrs).first(),
                    Some(AttrSlot::Enum(side)) if side.eq_ignore_ascii_case(".NEGATIVE.")
                )
            });
            match this.single(id, 1) {
                Some(side) if !negative && this.is(side, &["SURFACE_SIDE_STYLE"]) => {
                    this.side(side)
                }
                _ => Resolved::None,
            }
        })
    }

    /// `PRESENTATION_STYLE_ASSIGNMENT` → its `SURFACE_STYLE_USAGE`s.
    fn assignment(&mut self, id: u64) -> Resolved {
        self.memoized(id, |this| {
            if !this.is(
                id,
                &[
                    "PRESENTATION_STYLE_ASSIGNMENT",
                    "PRESENTATION_STYLE_BY_CONTEXT",
                ],
            ) {
                return Resolved::None;
            }
            let mut found = Resolved::None;
            for usage in this.list(id, 0) {
                if this.is(usage, &["SURFACE_STYLE_USAGE"]) {
                    found = combine(found, this.usage(usage));
                }
            }
            found
        })
    }

    /// The surface fill colour a styled item's style list names.
    fn styles(&mut self, styles: &[u64]) -> Resolved {
        let distinct: BTreeSet<u64> = styles.iter().copied().collect();
        distinct.into_iter().fold(Resolved::None, |found, id| {
            combine(found, self.assignment(id))
        })
    }
}

fn colour_value(entity: &StepEntity<'_>) -> Resolved {
    let slots = split_attr_slots(&entity.attrs);
    let channels = if is_type(entity, "COLOUR_RGB") {
        let real = |index: usize| match slots.get(index) {
            Some(AttrSlot::Other(raw)) => raw.trim().parse::<f64>().ok(),
            _ => None,
        };
        match (real(1), real(2), real(3)) {
            (Some(r), Some(g), Some(b)) => Some((r, g, b)),
            _ => return Resolved::Invalid,
        }
    } else if is_type(entity, "DRAUGHTING_PRE_DEFINED_COLOUR") {
        match text(&slots, 0).as_deref().and_then(predefined_colour) {
            Some(channels) => Some(channels),
            None => return Resolved::None,
        }
    } else {
        None
    };
    match channels {
        Some((r, g, b)) => ColorRgb::new(r, g, b).map_or(Resolved::Invalid, Resolved::Colour),
        None => Resolved::None,
    }
}

/// Apply every solid- and face-level surface colour, counting the rest.
fn apply_presentation(
    topo: &mut Topology,
    entities: &HashMap<u64, StepEntity<'_>>,
    solids: &BTreeMap<u64, SolidId>,
    faces: &HashMap<u64, Vec<FaceId>>,
) -> StepPresentationSummary {
    let mut summary = StepPresentationSummary::default();
    // Colours per target item, in styled-item entity order. An overriding
    // style sets its item's colour whatever plain styles say (the last
    // override wins); two plain styles that disagree leave the item
    // uncoloured and count once as a conflict.
    let mut ordered: Vec<(u64, &StepEntity<'_>)> =
        entities.iter().map(|(&id, entity)| (id, entity)).collect();
    ordered.sort_unstable_by_key(|(id, _)| *id);
    let mut resolver = StyleResolver {
        entities,
        memo: HashMap::new(),
    };
    let mut targets: BTreeMap<u64, Option<ColorRgb>> = BTreeMap::new();
    let mut overridden: BTreeSet<u64> = BTreeSet::new();
    for (_, entity) in ordered {
        let overriding = is_type(entity, "OVER_RIDING_STYLED_ITEM");
        if !overriding && !is_type(entity, "STYLED_ITEM") {
            if is_type(entity, "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM") {
                summary.unapplied_styles += 1;
            }
            continue;
        }
        let slots = split_attr_slots(&entity.attrs);
        let Some(item) = slots.get(2).and_then(AttrSlot::as_ref_id) else {
            summary.unapplied_styles += 1;
            continue;
        };
        if !solids.contains_key(&item) && !faces.contains_key(&item) {
            summary.unapplied_styles += 1;
            continue;
        }
        let styles = match slots.get(1) {
            Some(AttrSlot::List(list)) => exact_reference_list(list).unwrap_or_default(),
            _ => Vec::new(),
        };
        let colour = match resolver.styles(&styles) {
            Resolved::Colour(colour) => colour,
            Resolved::Invalid => {
                summary.invalid_colours += 1;
                continue;
            }
            Resolved::Conflict => {
                summary.conflicting_styles += 1;
                continue;
            }
            Resolved::None => {
                summary.unapplied_styles += 1;
                continue;
            }
        };
        if overriding {
            overridden.insert(item);
            targets.insert(item, Some(colour));
            continue;
        }
        if overridden.contains(&item) {
            continue;
        }
        match targets.get(&item) {
            None => {
                targets.insert(item, Some(colour));
            }
            Some(Some(existing)) if *existing == colour => {}
            Some(Some(_)) => {
                summary.conflicting_styles += 1;
                targets.insert(item, None);
            }
            Some(None) => {}
        }
    }
    for (item, colour) in targets {
        let Some(colour) = colour else {
            continue;
        };
        if let Some(&solid) = solids.get(&item) {
            let mut attributes = topo.attributes().solid(solid).cloned().unwrap_or_default();
            attributes.color = Some(colour);
            if topo.set_solid_attributes(solid, attributes).is_ok() {
                summary.solid_colours += 1;
            }
        } else if let Some(face_ids) = faces.get(&item) {
            for &face in face_ids {
                let mut attributes: EntityAttributes =
                    topo.attributes().face(face).cloned().unwrap_or_default();
                attributes.color = Some(colour);
                if topo.set_face_attributes(face, attributes).is_ok() {
                    summary.face_colours += 1;
                }
            }
        }
    }
    summary
}
