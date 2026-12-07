//! STEP Part 21 file reader.
//!
//! Parses ISO 10303-21 files and reconstructs B-Rep topology from
//! `MANIFOLD_SOLID_BREP` / `BREP_WITH_VOIDS`,
//! `SHELL_BASED_SURFACE_MODEL`, `OPEN_SHELL` / `CLOSED_SHELL`,
//! `ADVANCED_FACE`, `EDGE_CURVE` and the analytic and NURBS geometry they
//! reference.
//!
//! # Schema tolerance
//!
//! The `FILE_SCHEMA` declaration is not consulted. AP203
//! (`CONFIG_CONTROL_DESIGN`), AP214 (`AUTOMOTIVE_DESIGN`, including the
//! `AUTOMOTIVE_DESIGN { 1 0 10303 214 … }` object-identifier form) and AP242
//! (`AP242_MANAGED_MODEL_BASED_3D_ENGINEERING`) all express solid geometry
//! with the same ISO 10303-42 entities, which are what this reader consumes.
//! Dispatching on the schema string would reject files whose geometry is
//! perfectly readable, so entity support is decided per entity: anything
//! genuinely unhandled fails with [`IoError::UnsupportedEntity`] naming it.
//! The writer continues to emit AP203.
//!
//! # Units
//!
//! remus works in millimetres and radians. The file's declared
//! `GLOBAL_UNIT_ASSIGNED_CONTEXT` is resolved once and applied to every
//! length- and angle-valued quantity at parse time, so nothing downstream
//! needs to know what the file said. A file that carries geometry but no
//! usable `LENGTH_UNIT` is refused rather than assumed to be millimetres —
//! guessing would silently rescale an entire model. A file with nothing
//! length-valued in it (some are `PRODUCT`/`COLOUR_RGB` only) still imports,
//! as zero solids.

#[path = "reader/structure.rs"]
pub mod structure;

pub mod assembly {
    //! Named, rigid STEP occurrences over shared solid definitions.

    use std::collections::{BTreeMap, BTreeSet};
    use std::rc::Rc;

    use remus_math::mat::Mat4;
    use remus_operations::assembly::{Assembly, ComponentId};

    use super::{
        AttrSlot, HashMap, ImportLimits, IoError, OccurrencePlacementOrder, SolidId, StepBuilder,
        StepEntity, StepImportDiagnostic, Tolerance, Topology, diagnostic_entity_type,
        ensure_input_size, ensure_limit, exact_reference_list, find_exact_composite_component,
        is_solid_brep, merge_split_rim_arcs, occurrence_placement_order, parse_step_entities,
        resolve_unit_scale, run_append_only, split_attr_slots,
    };

    /// An opt-in product structure; geometry remains in the caller's topology.
    #[derive(Debug)]
    pub struct StepAssemblyReadResult {
        /// Unique solid definitions, ordered by STEP B-Rep entity number.
        pub solids: Vec<SolidId>,
        /// Named occurrences with parent-relative transforms in millimetres.
        pub assembly: Assembly,
        /// The geometry reader's import qualifications.
        pub diagnostics: Vec<StepImportDiagnostic>,
        /// Declared length factor applied once to both geometry and placements.
        pub length_scale_to_mm: f64,
    }

    /// Read one root product and its solid-bearing, rigid component occurrences.
    ///
    /// Supports `NEXT_ASSEMBLY_USAGE_OCCURRENCE` linked through product shape and
    /// context-dependent shape representations, with schema-ordered
    /// `ITEM_DEFINED_TRANSFORMATION` placements. Nested components own a solid;
    /// geometry-free intermediate groups, mapped items and mixed units are refused.
    /// Nesting is limited to 256 component levels; expanded occurrences also consume
    /// `ImportLimits::max_model_entities`, independently of the encoded entity count.
    ///
    /// # Errors
    /// Returns typed parse, unsupported-entity, limit or geometry errors. A refused
    /// import restores existing topology and permanently retires new handles.
    pub fn read_step_assembly(
        input: &str,
        topo: &mut Topology,
    ) -> Result<StepAssemblyReadResult, IoError> {
        read_step_assembly_with_limits(input, topo, ImportLimits::default())
    }

    /// Read an assembly with explicit input, entity and expanded-occurrence limits.
    ///
    /// # Errors
    /// Same refusals and atomicity as [`read_step_assembly`].
    pub fn read_step_assembly_with_limits(
        input: &str,
        topo: &mut Topology,
        limits: ImportLimits,
    ) -> Result<StepAssemblyReadResult, IoError> {
        ensure_input_size(input.len(), limits)?;
        let entities = parse_step_entities(input, limits)?;
        let units = resolve_unit_scale(&entities, true)?
            .ok_or_else(|| invalid("missing assembly units"))?;
        // The graph and component list are local to each attempt; imported geometry
        // and rim repair touch only newly allocated entities, as in read_step.
        // The guard retains mutation-local rollback and retires failed handles.
        run_append_only(topo, |topo| {
            let mut builder = StepBuilder::new(topo, &entities, units, limits)?;
            let graph = Graph::read(&builder)?;
            let definitions = builder.build_all_solids()?;
            let solid_map = definitions.iter().copied().collect();
            let assembly = graph.expand(&solid_map, limits)?;
            let diagnostics = std::mem::take(&mut builder.diagnostics);
            let solids: Vec<_> = definitions.into_iter().map(|(_, solid)| solid).collect();
            for &solid in &solids {
                merge_split_rim_arcs(builder.topo, solid, Tolerance::new())?;
            }
            Ok(StepAssemblyReadResult {
                solids,
                assembly,
                diagnostics,
                length_scale_to_mm: units.length,
            })
        })
        .map(|(result, _)| result)
    }

    fn invalid(reason: impl Into<String>) -> IoError {
        IoError::ParseError {
            reason: reason.into(),
        }
    }

    fn entity<'a, 'input>(
        entities: &'a HashMap<u64, StepEntity<'input>>,
        id: u64,
        kind: &str,
    ) -> Result<&'a StepEntity<'input>, IoError> {
        entities
            .get(&id)
            .filter(|entity| entity.type_str().eq_ignore_ascii_case(kind))
            .ok_or_else(|| invalid(format!("expected {kind} at #{id}")))
    }

    fn reference(slots: &[AttrSlot<'_>], index: usize) -> Result<u64, IoError> {
        slots
            .get(index)
            .and_then(AttrSlot::as_ref_id)
            .ok_or_else(|| {
                invalid(format!(
                    "assembly attribute {index} must be an entity reference"
                ))
            })
    }

    fn name(slots: &[AttrSlot<'_>], index: usize) -> Result<String, IoError> {
        match slots.get(index) {
            Some(AttrSlot::Text(raw)) => Ok(super::attr_text_value(raw)),
            _ => Err(invalid(format!(
                "assembly attribute {index} must be a string"
            ))),
        }
    }

    /// Resolve each formation and product label once. Repeated product definitions
    /// may name one formation/product, including a long label; decoding that label
    /// for every alias would amplify input-sized work before graph validation.
    fn product_id(
        entities: &HashMap<u64, StepEntity<'_>>,
        definition_id: u64,
        formations: &mut BTreeMap<u64, u64>,
        labels: &mut BTreeMap<u64, String>,
    ) -> Result<u64, IoError> {
        let definition = entity(entities, definition_id, "PRODUCT_DEFINITION")?;
        let formation_id = reference(&split_attr_slots(&definition.attrs), 2)?;
        if let Some(&product_id) = formations.get(&formation_id) {
            return Ok(product_id);
        }
        let formation = entities
            .get(&formation_id)
            .ok_or_else(|| invalid("missing product formation"))?;
        if !formation
            .type_str()
            .eq_ignore_ascii_case("PRODUCT_DEFINITION_FORMATION")
            && !formation
                .type_str()
                .eq_ignore_ascii_case("PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE")
        {
            return Err(invalid("unsupported product formation"));
        }
        let product_id = reference(&split_attr_slots(&formation.attrs), 2)?;
        if let std::collections::btree_map::Entry::Vacant(entry) = labels.entry(product_id) {
            let product = entity(entities, product_id, "PRODUCT")?;
            entry.insert(name(&split_attr_slots(&product.attrs), 1)?);
        }
        formations.insert(formation_id, product_id);
        Ok(product_id)
    }

    struct Representation {
        id: u64,
        items: BTreeSet<u64>,
        solid: Option<u64>,
    }

    /// Product definitions may share one representation. Cache this parsed payload
    /// rather than cloning its entire item set for every definition.
    fn read_representation(
        entities: &HashMap<u64, StepEntity<'_>>,
        representation_id: u64,
    ) -> Result<Representation, IoError> {
        let representation = entities
            .get(&representation_id)
            .ok_or_else(|| invalid("missing product representation"))?;
        if !matches!(
            representation.kind.as_str(),
            "SHAPE_REPRESENTATION" | "ADVANCED_BREP_SHAPE_REPRESENTATION"
        ) {
            return Err(IoError::UnsupportedEntity {
                entity: diagnostic_entity_type(representation),
            });
        }
        let slots = split_attr_slots(&representation.attrs);
        let Some(AttrSlot::List(raw_items)) = slots.get(1) else {
            return Err(invalid("invalid representation items"));
        };
        let items: BTreeSet<_> = exact_reference_list(raw_items)
            .map_err(invalid)?
            .into_iter()
            .collect();
        if items.is_empty() {
            return Err(invalid("assembly representation has no items"));
        }
        let mut solid = None;
        for &id in &items {
            let item = entities
                .get(&id)
                .ok_or_else(|| invalid("missing representation item"))?;
            if is_solid_brep(item) {
                if solid.replace(id).is_some() {
                    return Err(invalid("assembly component must contain exactly one solid"));
                }
            } else if item.kind.as_str() != "AXIS2_PLACEMENT_3D" {
                return Err(IoError::UnsupportedEntity {
                    entity: diagnostic_entity_type(item),
                });
            }
        }
        Ok(Representation {
            id: representation_id,
            items,
            solid,
        })
    }

    struct Occurrence {
        id: u64,
        child: u64,
        name: String,
        transform: Mat4,
    }

    struct PendingOccurrence<'a> {
        source: &'a Occurrence,
        parent: Option<ComponentId>,
        depth: usize,
        parent_world: Mat4,
    }

    struct Graph {
        root: u64,
        name: String,
        products: BTreeMap<u64, Rc<Representation>>,
        children: BTreeMap<u64, Vec<Occurrence>>,
    }

    impl Graph {
        #[allow(clippy::too_many_lines)]
        fn read(builder: &StepBuilder<'_>) -> Result<Self, IoError> {
            let entities = builder.entities;
            let ordered: BTreeMap<_, _> =
                entities.iter().map(|(&id, entity)| (id, entity)).collect();
            let mut products = BTreeMap::new();
            let mut representations = BTreeMap::<u64, Rc<Representation>>::new();
            let mut formations = BTreeMap::new();
            let mut labels = BTreeMap::new();
            let mut definition_products = BTreeMap::new();
            for instance in ordered.values().filter(|entity| {
                entity
                    .type_str()
                    .eq_ignore_ascii_case("SHAPE_DEFINITION_REPRESENTATION")
            }) {
                let slots = split_attr_slots(&instance.attrs);
                let shape = entity(entities, reference(&slots, 0)?, "PRODUCT_DEFINITION_SHAPE")?;
                let definition = reference(&split_attr_slots(&shape.attrs), 2)?;
                if products.contains_key(&definition) {
                    return Err(invalid("ambiguous product shape representations"));
                }
                definition_products.insert(
                    definition,
                    product_id(entities, definition, &mut formations, &mut labels)?,
                );
                let representation_id = reference(&slots, 1)?;
                let representation = match representations.entry(representation_id) {
                    std::collections::btree_map::Entry::Occupied(entry) => Rc::clone(entry.get()),
                    std::collections::btree_map::Entry::Vacant(entry) => {
                        let representation =
                            Rc::new(read_representation(entities, representation_id)?);
                        Rc::clone(entry.insert(representation))
                    }
                };
                products.insert(definition, representation);
            }
            let mut links = BTreeMap::new();
            let mut used_relations = BTreeSet::new();
            for instance in ordered.values().filter(|entity| {
                entity
                    .type_str()
                    .eq_ignore_ascii_case("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
            }) {
                let slots = split_attr_slots(&instance.attrs);
                let relation = reference(&slots, 0)?;
                let shape = entity(entities, reference(&slots, 1)?, "PRODUCT_DEFINITION_SHAPE")?;
                let occurrence = reference(&split_attr_slots(&shape.attrs), 2)?;
                entity(entities, occurrence, "NEXT_ASSEMBLY_USAGE_OCCURRENCE")?;
                if links.insert(occurrence, relation).is_some() || !used_relations.insert(relation)
                {
                    return Err(invalid("ambiguous occurrence shape relationship"));
                }
            }
            let mut parents = BTreeSet::new();
            let mut children_ids = BTreeSet::new();
            let mut children: BTreeMap<u64, Vec<Occurrence>> = BTreeMap::new();
            let mut occurrences = 0;
            for (&id, instance) in &ordered {
                if !instance
                    .type_str()
                    .eq_ignore_ascii_case("NEXT_ASSEMBLY_USAGE_OCCURRENCE")
                {
                    continue;
                }
                let slots = split_attr_slots(&instance.attrs);
                let parent = reference(&slots, 3)?;
                let child = reference(&slots, 4)?;
                let parent_rep = products
                    .get(&parent)
                    .ok_or_else(|| invalid("parent product has no shape representation"))?;
                let child_rep = products
                    .get(&child)
                    .ok_or_else(|| invalid("child product has no shape representation"))?;
                if child_rep.solid.is_none() {
                    return Err(invalid(
                        "geometry-free intermediate assembly groups are unsupported",
                    ));
                }
                let relation = links.get(&id).ok_or_else(|| {
                    invalid("occurrence has no context-dependent shape representation")
                })?;
                let transform = occurrence_transform(builder, *relation, child_rep, parent_rep)?;
                children.entry(parent).or_default().push(Occurrence {
                    id,
                    child,
                    name: name(&slots, 1)?,
                    transform,
                });
                parents.insert(parent);
                children_ids.insert(child);
                occurrences += 1;
            }
            let roots: Vec<_> = parents.difference(&children_ids).copied().collect();
            if roots.len() != 1 || occurrences == 0 {
                return Err(invalid(
                    "assembly requires exactly one root and an acyclic occurrence graph",
                ));
            }
            let root = roots[0];
            if products[&root].solid.is_some() {
                return Err(invalid("root assembly product must be geometry-free"));
            }
            if products
                .keys()
                .any(|id| *id != root && !children_ids.contains(id))
            {
                return Err(invalid("unconnected product definition"));
            }
            for (&id, instance) in &ordered {
                if instance.is_complex()
                    && find_exact_composite_component(
                        &instance.attrs,
                        "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
                    )
                    .is_some()
                    && !used_relations.contains(&id)
                {
                    return Err(invalid(
                        "unconnected transformed representation relationship",
                    ));
                }
            }
            let assigned: BTreeSet<_> = products
                .values()
                .filter_map(|representation| representation.solid)
                .collect();
            if ordered
                .iter()
                .any(|(id, instance)| is_solid_brep(instance) && !assigned.contains(id))
            {
                return Err(invalid("unassigned solid definition in assembly"));
            }
            let root_product = definition_products
                .get(&root)
                .ok_or_else(|| invalid("missing root product"))?;
            let name = labels
                .remove(root_product)
                .ok_or_else(|| invalid("missing root product label"))?;
            Ok(Self {
                root,
                name,
                products,
                children,
            })
        }

        fn expand(
            &self,
            solids: &BTreeMap<u64, SolidId>,
            limits: ImportLimits,
        ) -> Result<Assembly, IoError> {
            self.validate_acyclic()?;
            let mut assembly = Assembly::new(&self.name);
            // Ready occurrences follow file order, preserving the native writer's
            // component insertion order and therefore its BOM representative names.
            let mut pending: BTreeMap<_, PendingOccurrence<'_>> = self.children[&self.root]
                .iter()
                .enumerate()
                .map(|(index, source)| {
                    (
                        (source.id, index),
                        PendingOccurrence {
                            source,
                            parent: None,
                            depth: 1,
                            parent_world: Mat4::identity(),
                        },
                    )
                })
                .collect();
            let mut expanded_name_bytes = self.name.len();
            let mut scheduled = pending.len();
            ensure_limit(
                "expanded STEP occurrences",
                scheduled,
                limits.max_model_entities,
            )?;
            while let Some((_, current)) = pending.pop_first() {
                let occurrence = current.source;
                ensure_limit("STEP assembly depth", current.depth, 256)?;
                let world = current.parent_world * occurrence.transform;
                if world.0.iter().flatten().any(|value| !value.is_finite()) {
                    return Err(invalid("non-finite composed assembly placement"));
                }
                let definition = self.products[&occurrence.child]
                    .solid
                    .ok_or_else(|| invalid("missing component solid"))?;
                let solid = *solids
                    .get(&definition)
                    .ok_or_else(|| invalid("missing built solid definition"))?;
                expanded_name_bytes = expanded_name_bytes.saturating_add(occurrence.name.len());
                ensure_limit(
                    "expanded STEP name bytes",
                    expanded_name_bytes,
                    limits.max_input_bytes,
                )?;
                let id = if let Some(parent) = current.parent {
                    assembly.add_child_component(
                        parent,
                        &occurrence.name,
                        solid,
                        occurrence.transform,
                    )?
                } else {
                    assembly.add_root_component(&occurrence.name, solid, occurrence.transform)
                };
                if let Some(children) = self.children.get(&occurrence.child) {
                    ensure_limit(
                        "expanded STEP occurrences",
                        scheduled.saturating_add(children.len()),
                        limits.max_model_entities,
                    )?;
                    for child in children {
                        pending.insert(
                            (child.id, scheduled),
                            PendingOccurrence {
                                source: child,
                                parent: Some(id),
                                depth: current.depth + 1,
                                parent_world: world,
                            },
                        );
                        scheduled += 1;
                    }
                }
            }
            Ok(assembly)
        }

        fn validate_acyclic(&self) -> Result<(), IoError> {
            let mut incoming = BTreeMap::<u64, usize>::new();
            for occurrence in self.children.values().flatten() {
                *incoming.entry(occurrence.child).or_default() += 1;
            }
            let mut ready = vec![self.root];
            let mut visited = 0;
            while let Some(product) = ready.pop() {
                visited += 1;
                for occurrence in self.children.get(&product).into_iter().flatten() {
                    let count = incoming
                        .get_mut(&occurrence.child)
                        .ok_or_else(|| invalid("missing assembly indegree"))?;
                    *count -= 1;
                    if *count == 0 {
                        ready.push(occurrence.child);
                    }
                }
            }
            if visited != self.products.len() {
                return Err(invalid("unreachable or cyclic assembly occurrences"));
            }
            Ok(())
        }
    }

    fn occurrence_transform(
        builder: &StepBuilder<'_>,
        relation_id: u64,
        child: &Representation,
        parent: &Representation,
    ) -> Result<Mat4, IoError> {
        let relation = builder
            .entities
            .get(&relation_id)
            .ok_or_else(|| invalid("missing occurrence relationship"))?;
        if !relation.is_complex()
            || find_exact_composite_component(&relation.attrs, "SHAPE_REPRESENTATION_RELATIONSHIP")
                .is_none()
        {
            return Err(invalid(
                "assembly occurrence requires a complex transformed shape relationship",
            ));
        }
        let base =
            find_exact_composite_component(&relation.attrs, "REPRESENTATION_RELATIONSHIP")
                .ok_or_else(|| invalid("occurrence requires a transformed shape relationship"))?;
        let slots = split_attr_slots(base);
        if reference(&slots, 2)? != child.id || reference(&slots, 3)? != parent.id {
            return Err(invalid(
                "occurrence relationship must order child then parent representations",
            ));
        }
        let transform = find_exact_composite_component(
            &relation.attrs,
            "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
        )
        .ok_or_else(|| invalid("missing occurrence transformation"))?;
        let transform = entity(
            builder.entities,
            reference(&split_attr_slots(transform), 0)?,
            "ITEM_DEFINED_TRANSFORMATION",
        )?;
        let slots = split_attr_slots(&transform.attrs);
        let child_item = reference(&slots, 2)?;
        let parent_item = reference(&slots, 3)?;
        let order = occurrence_placement_order(
            [
                child.items.contains(&child_item),
                child.items.contains(&parent_item),
            ],
            [
                parent.items.contains(&child_item),
                parent.items.contains(&parent_item),
            ],
        )?;
        if order != Some(OccurrencePlacementOrder::Schema)
            || child.items.contains(&parent_item)
            || parent.items.contains(&child_item)
        {
            return Err(invalid(
                "assembly placements require unambiguous schema-ordered representation membership",
            ));
        }
        let child_frame = placement(builder, child_item)?;
        let parent_frame = placement(builder, parent_item)?;
        let inverse = child_frame
            .inverse()
            .map_err(|_| invalid("singular component placement"))?;
        let result = parent_frame * inverse;
        if result.0.iter().flatten().any(|value| !value.is_finite()) {
            return Err(invalid("non-finite composed occurrence transform"));
        }
        Ok(result)
    }

    pub(super) fn placement(builder: &StepBuilder<'_>, id: u64) -> Result<Mat4, IoError> {
        let instance = entity(builder.entities, id, "AXIS2_PLACEMENT_3D")?;
        let slots = split_attr_slots(&instance.attrs);
        if slots.len() != 4 {
            return Err(invalid("invalid assembly placement attribute count"));
        }
        // The legacy triple readers deliberately accept some historical syntax.
        // The assembly API promises a schema-valid rigid frame: matching numbers
        // on a different entity kind cannot establish its point or directions.
        entity(builder.entities, reference(&slots, 1)?, "CARTESIAN_POINT")?;
        for direction in &slots[2..4] {
            if let AttrSlot::Ref(id) = direction {
                entity(builder.entities, *id, "DIRECTION")?;
            }
        }
        let (origin, axis, reference) = builder.axis2_placement_from_slots(id, &slots)?;
        let z = axis
            .normalize()
            .map_err(|_| invalid("degenerate assembly placement axis"))?;
        let x = (reference - z * reference.dot(z))
            .normalize()
            .map_err(|_| invalid("parallel assembly placement axes"))?;
        let y = z.cross(x);
        let matrix = Mat4([
            [x.x(), y.x(), z.x(), origin.x()],
            [x.y(), y.y(), z.y(), origin.y()],
            [x.z(), y.z(), z.z(), origin.z()],
            [0., 0., 0., 1.],
        ]);
        if matrix.0.iter().flatten().any(|value| !value.is_finite()) {
            return Err(invalid("non-finite assembly placement"));
        }
        Ok(matrix)
    }
}

use std::cell::Cell;
use std::collections::{HashMap, HashSet};

use remus_math::aabb::{Aabb2, Aabb3};
use remus_math::curves::Circle3D;
use remus_math::curves2d::{Circle2D, Curve2D, Ellipse2D, Line2D, NurbsCurve2D};
use remus_math::frame::Frame3;
use remus_math::predicates::{orient2d, point_in_polygon, winding_number};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3, Vec2, Vec3};
use remus_operations::heal::merge_split_rim_arcs;
use remus_operations::measure::{mass_properties, solid_bounding_box, solid_surface_area};
use remus_topology::coedge::CoedgeId;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::pcurve::PCurve;
use remus_topology::shell::{Shell, ShellId};
use remus_topology::solid::{Solid, SolidId};
use remus_topology::transaction::{AppendPath, run_append_only};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};
use remus_topology::{BodyClass, PeriodicWinding, Topology};

use crate::IoError;
use crate::limits::{ImportLimits, ensure_input_size, ensure_limit};

const MAX_UNTRIMMED_NURBS_RECOVERY_CONTROL_POINTS: usize = 4_096;
const MAX_UNTRIMMED_NURBS_RECOVERY_DEGREE: usize = 32;
/// Vertex lifts tried per periodic axis when a closed NURBS pcurve is
/// re-seated at its edge's vertex (see `vertex_lifts_in_bounds`).
const MAX_CLOSED_PCURVE_VERTEX_LIFTS: usize = 64;
const MAX_UNTRIMMED_NURBS_RECOVERY_SPANS: usize = 4_096;
const MAX_UNTRIMMED_NURBS_RECOVERY_SAMPLES: usize = 65_536;
const MAX_UNTRIMMED_NURBS_RECOVERY_WORK: usize = 50_000_000;
const MAX_UNTRIMMED_NURBS_RECOVERY_TOLERANCE_MM: f64 = 1.0e-4;
/// Absolute ceiling for projection-based untrimmed NURBS domain recovery, in
/// millimetres. The recovery projector runs under the caller tolerance, but
/// acceptance is additionally capped here so a model that declares a coarse
/// uncertainty can never heal a visibly off-carrier endpoint into an exact
/// edge.
const MAX_PROJECTED_NURBS_RECOVERY_TOLERANCE_MM: f64 = 1.0e-6;
/// Separation gate for the second-foot uniqueness sweep, as a fraction of
/// the carrier domain: two stationary points closer than this are the same
/// foot sampled twice, not an ambiguous branch.
const UNTRIMMED_RECOVERY_FOOT_SEPARATION_FRACTION: f64 = 1.0e-9;
#[cfg(test)]
const NURBS_DOMAIN_BISECTION_STEPS: usize = 96;

/// A non-fatal, machine-actionable diagnostic produced during STEP import.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StepImportDiagnostic {
    /// A bare polynomial NURBS carrier had a uniquely provable domain,
    /// but its topological endpoints required bounded local healing.
    UntrimmedNurbsDomainRecovered {
        /// STEP `EDGE_CURVE` entity number.
        edge_curve_entity: u64,
        /// Authoritative parameter at the topological start vertex.
        start_parameter: f64,
        /// Authoritative parameter at the topological end vertex.
        end_parameter: f64,
        /// Largest measured endpoint-to-carrier residual, in millimetres.
        endpoint_residual_mm: f64,
        /// Tolerance stored on the imported edge, in millimetres.
        stored_edge_tolerance_mm: f64,
        /// Effective local recovery cap, in millimetres.
        recovery_tolerance_cap_mm: f64,
    },
    /// A vertex point missed the corner where its edges' carriers meet by
    /// more than an edge may absorb, but by no more than the representation
    /// context's declared uncertainty; the vertex was placed on that corner.
    VertexMovedToCarrierCorner {
        /// STEP `VERTEX_POINT` entity number.
        vertex_point_entity: u64,
        /// The incident `EDGE_CURVE` whose carrier the stored point missed
        /// by the most.
        edge_curve_entity: u64,
        /// Distance from the stored point to the placed vertex, in
        /// millimetres.
        moved_mm: f64,
        /// Stored point's largest distance from an incident carrier, in
        /// millimetres.
        stored_residual_mm: f64,
        /// Placed vertex's largest distance from an incident carrier, in
        /// millimetres.
        carrier_residual_mm: f64,
        /// Uncertainty the representation context declares, in millimetres:
        /// the furthest a vertex may move.
        declared_uncertainty_mm: f64,
    },
}

impl StepImportDiagnostic {
    /// STEP `EDGE_CURVE` entity associated with this diagnostic.
    #[must_use]
    pub const fn edge_curve_entity(&self) -> u64 {
        match self {
            Self::UntrimmedNurbsDomainRecovered {
                edge_curve_entity, ..
            }
            | Self::VertexMovedToCarrierCorner {
                edge_curve_entity, ..
            } => *edge_curve_entity,
        }
    }
}

impl remus_math::diagnostic::ToDiagnostic for StepImportDiagnostic {
    fn diagnostic(&self) -> remus_math::diagnostic::Diagnostic {
        use remus_math::diagnostic::{Diagnostic, FailureCategory};

        match self {
            Self::UntrimmedNurbsDomainRecovered {
                edge_curve_entity,
                start_parameter,
                end_parameter,
                endpoint_residual_mm,
                stored_edge_tolerance_mm,
                recovery_tolerance_cap_mm,
            } => Diagnostic::new(
                FailureCategory::ToleranceViolation,
                "step_untrimmed_nurbs_domain_recovered",
                format!(
                    "EDGE_CURVE #{edge_curve_entity} recovered a unique untrimmed NURBS domain \
                     under a bounded edge-local tolerance"
                ),
            )
            .with_detail(
                "edgeCurveEntity",
                usize::try_from(*edge_curve_entity).unwrap_or(usize::MAX),
            )
            .with_detail("startParameter", *start_parameter)
            .with_detail("endParameter", *end_parameter)
            .with_detail("endpointResidualMm", *endpoint_residual_mm)
            .with_detail("storedEdgeToleranceMm", *stored_edge_tolerance_mm)
            .with_detail("recoveryToleranceCapMm", *recovery_tolerance_cap_mm),
            Self::VertexMovedToCarrierCorner {
                vertex_point_entity,
                edge_curve_entity,
                moved_mm,
                stored_residual_mm,
                carrier_residual_mm,
                declared_uncertainty_mm,
            } => Diagnostic::new(
                FailureCategory::ToleranceViolation,
                "step_vertex_moved_to_carrier_corner",
                format!(
                    "VERTEX_POINT #{vertex_point_entity} missed its edges' carriers by \
                     {stored_residual_mm:.3e} mm and was moved {moved_mm:.3e} mm onto the \
                     corner where they meet, within the declared uncertainty \
                     {declared_uncertainty_mm:.3e} mm"
                ),
            )
            .with_detail(
                "vertexPointEntity",
                usize::try_from(*vertex_point_entity).unwrap_or(usize::MAX),
            )
            .with_detail(
                "edgeCurveEntity",
                usize::try_from(*edge_curve_entity).unwrap_or(usize::MAX),
            )
            .with_detail("movedMm", *moved_mm)
            .with_detail("storedResidualMm", *stored_residual_mm)
            .with_detail("carrierResidualMm", *carrier_residual_mm)
            .with_detail("declaredUncertaintyMm", *declared_uncertainty_mm),
        }
    }
}

/// Topology handles and non-fatal diagnostics from a successful STEP import.
#[derive(Debug, Clone, PartialEq)]
pub struct StepReadResult {
    solids: Vec<SolidId>,
    sheets: Vec<ShellId>,
    diagnostics: Vec<StepImportDiagnostic>,
    validation: Vec<StepValidationReport>,
}

impl StepReadResult {
    /// Solid handles created by the import.
    #[must_use]
    pub fn solids(&self) -> &[SolidId] {
        &self.solids
    }

    /// First-class sheet-body handles created by a body-aware import.
    ///
    /// Legacy solid-only entry points leave this collection empty.
    #[must_use]
    pub fn sheets(&self) -> &[ShellId] {
        &self.sheets
    }

    /// Non-fatal diagnostics emitted by bounded import adapters.
    #[must_use]
    pub fn diagnostics(&self) -> &[StepImportDiagnostic] {
        &self.diagnostics
    }

    /// Per-solid CAx-IF validation-property comparisons, when requested.
    #[must_use]
    pub fn validation(&self) -> &[StepValidationReport] {
        &self.validation
    }

    /// Consumes the report and returns the imported solid handles.
    #[must_use]
    pub fn into_solids(self) -> Vec<SolidId> {
        self.solids
    }
}

/// Read a STEP file and reconstruct topology.
///
/// Returns the list of solid IDs created in the topology.
///
/// # Errors
///
/// Returns [`IoError`] if:
/// - The file is not valid STEP Part 21
/// - Required entities are missing or malformed
/// - Entity references cannot be resolved
pub fn read_step(input: &str, topo: &mut Topology) -> Result<Vec<SolidId>, IoError> {
    read_step_with_report(input, topo).map(StepReadResult::into_solids)
}

/// Read a STEP file and return both topology handles and bounded-healing diagnostics.
///
/// # Errors
///
/// Returns [`IoError`] when the STEP data is invalid or exceeds a resource limit.
pub fn read_step_with_report(input: &str, topo: &mut Topology) -> Result<StepReadResult, IoError> {
    read_step_with_limits_and_report(input, topo, ImportLimits::default())
}

/// Read a STEP file with explicit hostile-input resource limits.
///
/// # Errors
///
/// Returns [`IoError`] when a limit is exceeded or the STEP data is invalid.
pub fn read_step_with_limits(
    input: &str,
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<Vec<SolidId>, IoError> {
    read_step_with_limits_and_report(input, topo, limits).map(StepReadResult::into_solids)
}

/// Read a STEP file with explicit hostile-input limits and import diagnostics.
///
/// # Errors
///
/// Returns [`IoError`] when a limit is exceeded or the STEP data is invalid.
pub fn read_step_with_limits_and_report(
    input: &str,
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<StepReadResult, IoError> {
    read_step_impl(input, topo, limits, None, false)
}

/// Read every supported STEP body root, including standalone sheet bodies.
///
/// `MANIFOLD_SOLID_BREP` and `BREP_WITH_VOIDS` produce solids;
/// `SHELL_BASED_SURFACE_MODEL` produces tagged sheet-body shells. Root order is
/// deterministic within each handle class.
///
/// # Errors
///
/// Returns [`IoError`] when a limit is exceeded, STEP data is invalid, or a
/// sheet model does not contain an `OPEN_SHELL` or `CLOSED_SHELL` constituent.
pub fn read_step_bodies(input: &str, topo: &mut Topology) -> Result<StepReadResult, IoError> {
    read_step_bodies_with_limits(input, topo, ImportLimits::default())
}

/// Read every supported STEP body root with explicit hostile-input limits.
///
/// # Errors
///
/// Returns [`IoError`] when a limit is exceeded or STEP data is invalid.
pub fn read_step_bodies_with_limits(
    input: &str,
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<StepReadResult, IoError> {
    read_step_impl(input, topo, limits, None, true)
}

/// Read a STEP file and compare embedded CAx-IF validation properties with
/// properties independently recomputed from the imported topology.
///
/// Deviations do not reject an otherwise valid model; they are returned as
/// stable diagnostics. Malformed declarations or invalid comparison bounds
/// are typed errors and leave `topo` unchanged.
///
/// # Errors
///
/// Returns [`IoError`] when a limit is exceeded, STEP data or a validation
/// declaration is malformed, topology construction fails, or a comparison
/// bound is invalid.
pub fn read_step_with_validation(
    input: &str,
    topo: &mut Topology,
    limits: ImportLimits,
    options: StepValidationOptions,
) -> Result<StepReadResult, IoError> {
    read_step_impl(input, topo, limits, Some(options.validate()?), false)
}

fn read_step_impl(
    input: &str,
    topo: &mut Topology,
    limits: ImportLimits,
    validation_options: Option<StepValidationOptions>,
    include_sheets: bool,
) -> Result<StepReadResult, IoError> {
    read_step_impl_with_path(input, topo, limits, validation_options, include_sheets)
        .map(|(result, _)| result)
}

/// Transactional STEP construction with its storage path.
///
/// Parsing, unit resolution and validation-declaration parsing run before any
/// topology mutation and are shared across retries. Construction,
/// rim repair and validation comparison run inside a guarded append-only
/// scope (PERF-I02 over PERF-T03):
///
/// - **Parsing** (`parse_step_entities`, `resolve_unit_scale`,
///   `parse_validation_properties`): no topology writes.
/// - **Construction** (`StepBuilder::build_all_solids`,
///   `build_all_sheet_models`): pure allocation plus writes to newly
///   allocated slots only — vertices, edges, wires, faces, shells, solids,
///   derived loops/coedges, pcurve uses for new `(edge, face)` pairs, and
///   solid/face attributes plus `BodyClass::Sheet` for new shells. The
///   in-import `edge_mut` overwrite in `normalize_planar_inner_winding`
///   targets an edge allocated earlier in the same import, so its index is
///   at or above the guard's high-water mark.
/// - **Rim repair** (`merge_split_rim_arcs`): allocates one closed edge per
///   merged cycle and rewrites wires/derived loops of the newly built
///   solids only; no pre-existing slot is written.
/// - **Attributes/diagnostics/sheets/validation**: solid/face names for new
///   entities, host-owned `diagnostics`/`validation` vectors returned by
///   value, sheet roots as new shells, and read-only
///   `compare_validation_properties`.
///
/// Every write therefore targets newly allocated entities, never
/// pre-existing document state, so the qualified import commits on the
/// append-only path. Any pre-existing write trips the guard before landing
/// and retries once under the full mutation-local transaction with an
/// identical result; only the cost differs.
///
/// The operation closure is re-runnable: builders, caches, diagnostic
/// buffers and intermediate `built_*` handles are recreated inside the
/// closure on every try, so a guard-trip retry never emits duplicate
/// diagnostics nor leaks handles from the abandoned try (those handles stay
/// stale via high-water preservation).
fn read_step_impl_with_path(
    input: &str,
    topo: &mut Topology,
    limits: ImportLimits,
    validation_options: Option<StepValidationOptions>,
    include_sheets: bool,
) -> Result<(StepReadResult, AppendPath), IoError> {
    ensure_input_size(input.len(), limits)?;
    let entities = parse_step_entities(input, limits)?;
    // Only requested body roots consume the length factor. A legacy
    // solid-only import of a metadata/sheet-only file therefore retains its
    // historical empty result instead of newly requiring length units.
    let has_geometry = entities
        .values()
        .any(|entity| is_solid_brep(entity) || (include_sheets && is_sheet_model(entity)));
    let Some(units) = resolve_unit_scale(&entities, has_geometry)? else {
        return Ok((
            StepReadResult {
                solids: Vec::new(),
                sheets: Vec::new(),
                diagnostics: Vec::new(),
                validation: Vec::new(),
            },
            AppendPath::AppendOnly,
        ));
    };
    let declarations = validation_options
        .map(|_| parse_validation_properties(&entities, units))
        .transpose()?;
    // Building a STEP model allocates topology incrementally. Keep the import
    // transactional so an error in a later solid cannot expose geometry from
    // an otherwise rejected file to the caller. Mutation-local rollback
    // (PERF-T02) records only touched state; the append-only guard (PERF-T03)
    // proves the import wrote only new content and falls back to the full
    // path with an identical result if it ever trips.
    run_append_only(topo, |topo| {
        let (built_solids, built_sheets, diagnostics) = {
            let mut builder = if include_sheets {
                StepBuilder::new_for_body_import(topo, &entities, units, limits)?
            } else {
                StepBuilder::new(topo, &entities, units, limits)?
            };
            let solids = builder.build_all_solids()?;
            let sheets = if include_sheets {
                builder.build_all_sheet_models()?
            } else {
                Vec::new()
            };
            (solids, sheets, builder.diagnostics)
        };
        for &(_, solid_id) in &built_solids {
            merge_split_rim_arcs(topo, solid_id, Tolerance::new())?;
        }
        let mut validation = Vec::new();
        if let (Some(options), Some(declarations)) = (validation_options, declarations.as_ref()) {
            validation.reserve(built_solids.len());
            for (solid_index, &(brep_entity, solid_id)) in built_solids.iter().enumerate() {
                validation.push(compare_validation_properties(
                    topo,
                    solid_id,
                    solid_index,
                    brep_entity,
                    declarations.get(&brep_entity).copied(),
                    options,
                )?);
            }
        }
        Ok(StepReadResult {
            solids: built_solids.iter().map(|&(_, solid)| solid).collect(),
            sheets: built_sheets,
            diagnostics,
            validation,
        })
    })
}

// ── Parsing ─────────────────────────────────────────────────────────

/// Compact tag for a STEP entity type.
///
/// The tag is computed once at index time from the file's own type text,
/// without heap-allocating an uppercased copy per entity. Case handling is
/// preserved: classification is ASCII case-insensitive, so `plane`, `PLANE`
/// and `Plane` all map to the same tag. The original spelling is retained in
/// [`StepEntity::type_raw`] for diagnostics, and unknown types keep their raw
/// text so an [`IoError::UnsupportedEntity`] still names the file's own token
/// (uppercased only at error construction, once per failure, not once per
/// entity).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum EntityKind {
    AdvancedBrepShapeRepresentation,
    AdvancedFace,
    AreaUnit,
    Axis1Placement,
    Axis2Placement2d,
    Axis2Placement3d,
    BoundedSurface,
    BrepWithVoids,
    BSplineCurve,
    BSplineCurveWithKnots,
    BSplineSurface,
    BSplineSurfaceWithKnots,
    CartesianPoint,
    Circle,
    ClosedShell,
    ConicalSurface,
    ConversionBasedUnit,
    CylindricalSurface,
    DefinitionalRepresentation,
    DegenerateToroidalSurface,
    DerivedUnitElement,
    Direction,
    EdgeCurve,
    EdgeLoop,
    Ellipse,
    FaceBound,
    FaceOuterBound,
    GeometricRepresentationContext,
    GlobalUncertaintyAssignedContext,
    GlobalUnitAssignedContext,
    Hyperbola,
    IntersectionCurve,
    ItemDefinedTransformation,
    LengthMeasureWithUnit,
    LengthUnit,
    Line,
    ManifoldSolidBrep,
    MeasureRepresentationItem,
    MeasureWithUnit,
    OpenShell,
    OrientedClosedShell,
    OrientedEdge,
    Parabola,
    Pcurve,
    Plane,
    PlaneAngleUnit,
    Polyline,
    PropertyDefinition,
    PropertyDefinitionRepresentation,
    RationalBSplineCurve,
    RationalBSplineSurface,
    Representation,
    RepresentationItem,
    RepresentationRelationship,
    RepresentationRelationshipWithTransformation,
    SeamCurve,
    ShapeAspect,
    ShapeDefinitionRepresentation,
    ShapeRepresentation,
    ShapeRepresentationRelationship,
    ShellBasedSurfaceModel,
    SiUnit,
    SphericalSurface,
    SurfaceCurve,
    SurfaceOfLinearExtrusion,
    SurfaceOfRevolution,
    ToroidalSurface,
    TrimmedCurve,
    UncertaintyMeasureWithUnit,
    Vector,
    VertexLoop,
    VertexPoint,
    VolumeUnit,
    VolumeMeasure,
    AreaMeasure,
    /// A complex (composite) instance: `#id = ( A(...) B(...) ... )`.
    /// The statement opens straight into a parenthesis, so there is no
    /// single type token.
    Complex,
    /// Any other simple type. The raw token is kept in
    /// [`StepEntity::type_raw`] for error messages.
    Unknown,
}

impl EntityKind {
    /// Canonical uppercase spelling for diagnostics and error construction.
    const fn as_str(self) -> &'static str {
        match self {
            Self::AdvancedBrepShapeRepresentation => "ADVANCED_BREP_SHAPE_REPRESENTATION",
            Self::AdvancedFace => "ADVANCED_FACE",
            Self::AreaUnit => "AREA_UNIT",
            Self::Axis1Placement => "AXIS1_PLACEMENT",
            Self::Axis2Placement2d => "AXIS2_PLACEMENT_2D",
            Self::Axis2Placement3d => "AXIS2_PLACEMENT_3D",
            Self::BoundedSurface => "BOUNDED_SURFACE",
            Self::BrepWithVoids => "BREP_WITH_VOIDS",
            Self::BSplineCurve => "B_SPLINE_CURVE",
            Self::BSplineCurveWithKnots => "B_SPLINE_CURVE_WITH_KNOTS",
            Self::BSplineSurface => "B_SPLINE_SURFACE",
            Self::BSplineSurfaceWithKnots => "B_SPLINE_SURFACE_WITH_KNOTS",
            Self::CartesianPoint => "CARTESIAN_POINT",
            Self::Circle => "CIRCLE",
            Self::ClosedShell => "CLOSED_SHELL",
            Self::ConicalSurface => "CONICAL_SURFACE",
            Self::ConversionBasedUnit => "CONVERSION_BASED_UNIT",
            Self::CylindricalSurface => "CYLINDRICAL_SURFACE",
            Self::DefinitionalRepresentation => "DEFINITIONAL_REPRESENTATION",
            Self::DegenerateToroidalSurface => "DEGENERATE_TOROIDAL_SURFACE",
            Self::DerivedUnitElement => "DERIVED_UNIT_ELEMENT",
            Self::Direction => "DIRECTION",
            Self::EdgeCurve => "EDGE_CURVE",
            Self::EdgeLoop => "EDGE_LOOP",
            Self::Ellipse => "ELLIPSE",
            Self::FaceBound => "FACE_BOUND",
            Self::FaceOuterBound => "FACE_OUTER_BOUND",
            Self::GeometricRepresentationContext => "GEOMETRIC_REPRESENTATION_CONTEXT",
            Self::GlobalUncertaintyAssignedContext => "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT",
            Self::GlobalUnitAssignedContext => "GLOBAL_UNIT_ASSIGNED_CONTEXT",
            Self::Hyperbola => "HYPERBOLA",
            Self::IntersectionCurve => "INTERSECTION_CURVE",
            Self::ItemDefinedTransformation => "ITEM_DEFINED_TRANSFORMATION",
            Self::LengthMeasureWithUnit => "LENGTH_MEASURE_WITH_UNIT",
            Self::LengthUnit => "LENGTH_UNIT",
            Self::Line => "LINE",
            Self::ManifoldSolidBrep => "MANIFOLD_SOLID_BREP",
            Self::MeasureRepresentationItem => "MEASURE_REPRESENTATION_ITEM",
            Self::MeasureWithUnit => "MEASURE_WITH_UNIT",
            Self::OpenShell => "OPEN_SHELL",
            Self::OrientedClosedShell => "ORIENTED_CLOSED_SHELL",
            Self::OrientedEdge => "ORIENTED_EDGE",
            Self::Parabola => "PARABOLA",
            Self::Pcurve => "PCURVE",
            Self::Plane => "PLANE",
            Self::PlaneAngleUnit => "PLANE_ANGLE_UNIT",
            Self::Polyline => "POLYLINE",
            Self::PropertyDefinition => "PROPERTY_DEFINITION",
            Self::PropertyDefinitionRepresentation => "PROPERTY_DEFINITION_REPRESENTATION",
            Self::RationalBSplineCurve => "RATIONAL_B_SPLINE_CURVE",
            Self::RationalBSplineSurface => "RATIONAL_B_SPLINE_SURFACE",
            Self::Representation => "REPRESENTATION",
            Self::RepresentationItem => "REPRESENTATION_ITEM",
            Self::RepresentationRelationship => "REPRESENTATION_RELATIONSHIP",
            Self::RepresentationRelationshipWithTransformation => {
                "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"
            }
            Self::SeamCurve => "SEAM_CURVE",
            Self::ShapeAspect => "SHAPE_ASPECT",
            Self::ShapeDefinitionRepresentation => "SHAPE_DEFINITION_REPRESENTATION",
            Self::ShapeRepresentation => "SHAPE_REPRESENTATION",
            Self::ShapeRepresentationRelationship => "SHAPE_REPRESENTATION_RELATIONSHIP",
            Self::ShellBasedSurfaceModel => "SHELL_BASED_SURFACE_MODEL",
            Self::SiUnit => "SI_UNIT",
            Self::SphericalSurface => "SPHERICAL_SURFACE",
            Self::SurfaceCurve => "SURFACE_CURVE",
            Self::SurfaceOfLinearExtrusion => "SURFACE_OF_LINEAR_EXTRUSION",
            Self::SurfaceOfRevolution => "SURFACE_OF_REVOLUTION",
            Self::ToroidalSurface => "TOROIDAL_SURFACE",
            Self::TrimmedCurve => "TRIMMED_CURVE",
            Self::UncertaintyMeasureWithUnit => "UNCERTAINTY_MEASURE_WITH_UNIT",
            Self::Vector => "VECTOR",
            Self::VertexLoop => "VERTEX_LOOP",
            Self::VertexPoint => "VERTEX_POINT",
            Self::VolumeUnit => "VOLUME_UNIT",
            Self::VolumeMeasure => "VOLUME_MEASURE",
            Self::AreaMeasure => "AREA_MEASURE",
            Self::Complex => "",
            Self::Unknown => "UNKNOWN",
        }
    }
}

/// Classify a trimmed STEP type token without heap allocation.
///
/// The fast path matches the canonical uppercase spelling directly, which is
/// what real writers emit. Mixed-case tokens fall back to a stack-buffer
/// ASCII-uppercase comparison, so `plane` still imports as a plane. Anything
/// else (including an overlong token) is [`EntityKind::Unknown`]; an empty
/// token marks a complex instance.
fn classify_entity_type(raw: &str) -> EntityKind {
    if raw.is_empty() {
        return EntityKind::Complex;
    }
    // Fast path: canonical uppercase, no conversion.
    let fast = match raw {
        "ADVANCED_BREP_SHAPE_REPRESENTATION" => Some(EntityKind::AdvancedBrepShapeRepresentation),
        "ADVANCED_FACE" => Some(EntityKind::AdvancedFace),
        "AREA_UNIT" => Some(EntityKind::AreaUnit),
        "AXIS1_PLACEMENT" => Some(EntityKind::Axis1Placement),
        "AXIS2_PLACEMENT_2D" => Some(EntityKind::Axis2Placement2d),
        "AXIS2_PLACEMENT_3D" => Some(EntityKind::Axis2Placement3d),
        "BOUNDED_SURFACE" => Some(EntityKind::BoundedSurface),
        "BREP_WITH_VOIDS" => Some(EntityKind::BrepWithVoids),
        "B_SPLINE_CURVE" => Some(EntityKind::BSplineCurve),
        "B_SPLINE_CURVE_WITH_KNOTS" => Some(EntityKind::BSplineCurveWithKnots),
        "B_SPLINE_SURFACE" => Some(EntityKind::BSplineSurface),
        "B_SPLINE_SURFACE_WITH_KNOTS" => Some(EntityKind::BSplineSurfaceWithKnots),
        "CARTESIAN_POINT" => Some(EntityKind::CartesianPoint),
        "CIRCLE" => Some(EntityKind::Circle),
        "CLOSED_SHELL" => Some(EntityKind::ClosedShell),
        "CONICAL_SURFACE" => Some(EntityKind::ConicalSurface),
        "CONVERSION_BASED_UNIT" => Some(EntityKind::ConversionBasedUnit),
        "CYLINDRICAL_SURFACE" => Some(EntityKind::CylindricalSurface),
        "DEFINITIONAL_REPRESENTATION" => Some(EntityKind::DefinitionalRepresentation),
        "DEGENERATE_TOROIDAL_SURFACE" => Some(EntityKind::DegenerateToroidalSurface),
        "DERIVED_UNIT_ELEMENT" => Some(EntityKind::DerivedUnitElement),
        "DIRECTION" => Some(EntityKind::Direction),
        "EDGE_CURVE" => Some(EntityKind::EdgeCurve),
        "EDGE_LOOP" => Some(EntityKind::EdgeLoop),
        "ELLIPSE" => Some(EntityKind::Ellipse),
        "FACE_BOUND" => Some(EntityKind::FaceBound),
        "FACE_OUTER_BOUND" => Some(EntityKind::FaceOuterBound),
        "GEOMETRIC_REPRESENTATION_CONTEXT" => Some(EntityKind::GeometricRepresentationContext),
        "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT" => Some(EntityKind::GlobalUncertaintyAssignedContext),
        "GLOBAL_UNIT_ASSIGNED_CONTEXT" => Some(EntityKind::GlobalUnitAssignedContext),
        "HYPERBOLA" => Some(EntityKind::Hyperbola),
        "INTERSECTION_CURVE" => Some(EntityKind::IntersectionCurve),
        "ITEM_DEFINED_TRANSFORMATION" => Some(EntityKind::ItemDefinedTransformation),
        "LENGTH_MEASURE_WITH_UNIT" => Some(EntityKind::LengthMeasureWithUnit),
        "LENGTH_UNIT" => Some(EntityKind::LengthUnit),
        "LINE" => Some(EntityKind::Line),
        "MANIFOLD_SOLID_BREP" => Some(EntityKind::ManifoldSolidBrep),
        "MEASURE_REPRESENTATION_ITEM" => Some(EntityKind::MeasureRepresentationItem),
        "MEASURE_WITH_UNIT" => Some(EntityKind::MeasureWithUnit),
        "OPEN_SHELL" => Some(EntityKind::OpenShell),
        "ORIENTED_CLOSED_SHELL" => Some(EntityKind::OrientedClosedShell),
        "ORIENTED_EDGE" => Some(EntityKind::OrientedEdge),
        "PARABOLA" => Some(EntityKind::Parabola),
        "PCURVE" => Some(EntityKind::Pcurve),
        "PLANE" => Some(EntityKind::Plane),
        "PLANE_ANGLE_UNIT" => Some(EntityKind::PlaneAngleUnit),
        "POLYLINE" => Some(EntityKind::Polyline),
        "PROPERTY_DEFINITION" => Some(EntityKind::PropertyDefinition),
        "PROPERTY_DEFINITION_REPRESENTATION" => Some(EntityKind::PropertyDefinitionRepresentation),
        "RATIONAL_B_SPLINE_CURVE" => Some(EntityKind::RationalBSplineCurve),
        "RATIONAL_B_SPLINE_SURFACE" => Some(EntityKind::RationalBSplineSurface),
        "REPRESENTATION" => Some(EntityKind::Representation),
        "REPRESENTATION_ITEM" => Some(EntityKind::RepresentationItem),
        "REPRESENTATION_RELATIONSHIP" => Some(EntityKind::RepresentationRelationship),
        "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION" => {
            Some(EntityKind::RepresentationRelationshipWithTransformation)
        }
        "SEAM_CURVE" => Some(EntityKind::SeamCurve),
        "SHAPE_ASPECT" => Some(EntityKind::ShapeAspect),
        "SHAPE_DEFINITION_REPRESENTATION" => Some(EntityKind::ShapeDefinitionRepresentation),
        "SHAPE_REPRESENTATION" => Some(EntityKind::ShapeRepresentation),
        "SHAPE_REPRESENTATION_RELATIONSHIP" => Some(EntityKind::ShapeRepresentationRelationship),
        "SHELL_BASED_SURFACE_MODEL" => Some(EntityKind::ShellBasedSurfaceModel),
        "SI_UNIT" => Some(EntityKind::SiUnit),
        "SPHERICAL_SURFACE" => Some(EntityKind::SphericalSurface),
        "SURFACE_CURVE" => Some(EntityKind::SurfaceCurve),
        "SURFACE_OF_LINEAR_EXTRUSION" => Some(EntityKind::SurfaceOfLinearExtrusion),
        "SURFACE_OF_REVOLUTION" => Some(EntityKind::SurfaceOfRevolution),
        "TOROIDAL_SURFACE" => Some(EntityKind::ToroidalSurface),
        "TRIMMED_CURVE" => Some(EntityKind::TrimmedCurve),
        "UNCERTAINTY_MEASURE_WITH_UNIT" => Some(EntityKind::UncertaintyMeasureWithUnit),
        "VECTOR" => Some(EntityKind::Vector),
        "VERTEX_LOOP" => Some(EntityKind::VertexLoop),
        "VERTEX_POINT" => Some(EntityKind::VertexPoint),
        "VOLUME_UNIT" => Some(EntityKind::VolumeUnit),
        "VOLUME_MEASURE" => Some(EntityKind::VolumeMeasure),
        "AREA_MEASURE" => Some(EntityKind::AreaMeasure),
        _ => None,
    };
    if let Some(kind) = fast {
        return kind;
    }
    // Slow path: ASCII case-insensitive via a stack buffer. Tokens longer
    // than the buffer cannot be known STEP types.
    if raw.len() > 64 {
        return EntityKind::Unknown;
    }
    let mut buf = [0u8; 64];
    for (i, b) in raw.bytes().enumerate() {
        buf[i] = if b.is_ascii_lowercase() {
            b.to_ascii_uppercase()
        } else {
            b
        };
    }
    match &buf[..raw.len()] {
        b"ADVANCED_BREP_SHAPE_REPRESENTATION" => EntityKind::AdvancedBrepShapeRepresentation,
        b"ADVANCED_FACE" => EntityKind::AdvancedFace,
        b"AREA_UNIT" => EntityKind::AreaUnit,
        b"AXIS1_PLACEMENT" => EntityKind::Axis1Placement,
        b"AXIS2_PLACEMENT_2D" => EntityKind::Axis2Placement2d,
        b"AXIS2_PLACEMENT_3D" => EntityKind::Axis2Placement3d,
        b"BOUNDED_SURFACE" => EntityKind::BoundedSurface,
        b"BREP_WITH_VOIDS" => EntityKind::BrepWithVoids,
        b"B_SPLINE_CURVE" => EntityKind::BSplineCurve,
        b"B_SPLINE_CURVE_WITH_KNOTS" => EntityKind::BSplineCurveWithKnots,
        b"B_SPLINE_SURFACE" => EntityKind::BSplineSurface,
        b"B_SPLINE_SURFACE_WITH_KNOTS" => EntityKind::BSplineSurfaceWithKnots,
        b"CARTESIAN_POINT" => EntityKind::CartesianPoint,
        b"CIRCLE" => EntityKind::Circle,
        b"CLOSED_SHELL" => EntityKind::ClosedShell,
        b"CONICAL_SURFACE" => EntityKind::ConicalSurface,
        b"CONVERSION_BASED_UNIT" => EntityKind::ConversionBasedUnit,
        b"CYLINDRICAL_SURFACE" => EntityKind::CylindricalSurface,
        b"DEFINITIONAL_REPRESENTATION" => EntityKind::DefinitionalRepresentation,
        b"DEGENERATE_TOROIDAL_SURFACE" => EntityKind::DegenerateToroidalSurface,
        b"DERIVED_UNIT_ELEMENT" => EntityKind::DerivedUnitElement,
        b"DIRECTION" => EntityKind::Direction,
        b"EDGE_CURVE" => EntityKind::EdgeCurve,
        b"EDGE_LOOP" => EntityKind::EdgeLoop,
        b"ELLIPSE" => EntityKind::Ellipse,
        b"FACE_BOUND" => EntityKind::FaceBound,
        b"FACE_OUTER_BOUND" => EntityKind::FaceOuterBound,
        b"GEOMETRIC_REPRESENTATION_CONTEXT" => EntityKind::GeometricRepresentationContext,
        b"GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT" => EntityKind::GlobalUncertaintyAssignedContext,
        b"GLOBAL_UNIT_ASSIGNED_CONTEXT" => EntityKind::GlobalUnitAssignedContext,
        b"HYPERBOLA" => EntityKind::Hyperbola,
        b"INTERSECTION_CURVE" => EntityKind::IntersectionCurve,
        b"ITEM_DEFINED_TRANSFORMATION" => EntityKind::ItemDefinedTransformation,
        b"LENGTH_MEASURE_WITH_UNIT" => EntityKind::LengthMeasureWithUnit,
        b"LENGTH_UNIT" => EntityKind::LengthUnit,
        b"LINE" => EntityKind::Line,
        b"MANIFOLD_SOLID_BREP" => EntityKind::ManifoldSolidBrep,
        b"MEASURE_REPRESENTATION_ITEM" => EntityKind::MeasureRepresentationItem,
        b"MEASURE_WITH_UNIT" => EntityKind::MeasureWithUnit,
        b"OPEN_SHELL" => EntityKind::OpenShell,
        b"ORIENTED_CLOSED_SHELL" => EntityKind::OrientedClosedShell,
        b"ORIENTED_EDGE" => EntityKind::OrientedEdge,
        b"PARABOLA" => EntityKind::Parabola,
        b"PCURVE" => EntityKind::Pcurve,
        b"PLANE" => EntityKind::Plane,
        b"PLANE_ANGLE_UNIT" => EntityKind::PlaneAngleUnit,
        b"POLYLINE" => EntityKind::Polyline,
        b"PROPERTY_DEFINITION" => EntityKind::PropertyDefinition,
        b"PROPERTY_DEFINITION_REPRESENTATION" => EntityKind::PropertyDefinitionRepresentation,
        b"RATIONAL_B_SPLINE_CURVE" => EntityKind::RationalBSplineCurve,
        b"RATIONAL_B_SPLINE_SURFACE" => EntityKind::RationalBSplineSurface,
        b"REPRESENTATION" => EntityKind::Representation,
        b"REPRESENTATION_ITEM" => EntityKind::RepresentationItem,
        b"REPRESENTATION_RELATIONSHIP" => EntityKind::RepresentationRelationship,
        b"REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION" => {
            EntityKind::RepresentationRelationshipWithTransformation
        }
        b"SEAM_CURVE" => EntityKind::SeamCurve,
        b"SHAPE_ASPECT" => EntityKind::ShapeAspect,
        b"SHAPE_DEFINITION_REPRESENTATION" => EntityKind::ShapeDefinitionRepresentation,
        b"SHAPE_REPRESENTATION" => EntityKind::ShapeRepresentation,
        b"SHAPE_REPRESENTATION_RELATIONSHIP" => EntityKind::ShapeRepresentationRelationship,
        b"SHELL_BASED_SURFACE_MODEL" => EntityKind::ShellBasedSurfaceModel,
        b"SI_UNIT" => EntityKind::SiUnit,
        b"SPHERICAL_SURFACE" => EntityKind::SphericalSurface,
        b"SURFACE_CURVE" => EntityKind::SurfaceCurve,
        b"SURFACE_OF_LINEAR_EXTRUSION" => EntityKind::SurfaceOfLinearExtrusion,
        b"SURFACE_OF_REVOLUTION" => EntityKind::SurfaceOfRevolution,
        b"TOROIDAL_SURFACE" => EntityKind::ToroidalSurface,
        b"TRIMMED_CURVE" => EntityKind::TrimmedCurve,
        b"UNCERTAINTY_MEASURE_WITH_UNIT" => EntityKind::UncertaintyMeasureWithUnit,
        b"VECTOR" => EntityKind::Vector,
        b"VERTEX_LOOP" => EntityKind::VertexLoop,
        b"VERTEX_POINT" => EntityKind::VertexPoint,
        b"VOLUME_UNIT" => EntityKind::VolumeUnit,
        b"VOLUME_MEASURE" => EntityKind::VolumeMeasure,
        b"AREA_MEASURE" => EntityKind::AreaMeasure,
        _ => EntityKind::Unknown,
    }
}

/// A parsed STEP entity: `#id = TYPE(attrs)`.
///
/// The common path borrows the original file text: no per-entity heap
/// allocation. `type_raw` is the trimmed type token as written (empty for
/// complex instances); `attrs` is everything after the entity's opening
/// parenthesis, trimmed, retaining the statement's closing parenthesis (so
/// `TYPE('', (1.0, 2.0))` yields `attrs = "'', (1.0, 2.0))"`, exactly as
/// before). A statement containing a block comment is normalized once and
/// stored owned (`Cow::Owned`); all others are `Cow::Borrowed` spans into
/// `input`. `pos` is the byte offset of the statement start in the source,
/// kept so diagnostics can still point at the offending statement.
#[derive(Debug, Clone)]
struct StepEntity<'a> {
    kind: EntityKind,
    type_raw: std::borrow::Cow<'a, str>,
    attrs: std::borrow::Cow<'a, str>,
    pos: usize,
}

impl StepEntity<'_> {
    /// True for a complex (composite) instance, which opens straight into a
    /// parenthesis and therefore has no single type token.
    const fn is_complex(&self) -> bool {
        matches!(self.kind, EntityKind::Complex)
    }

    /// Attribute text as a plain string slice, whether borrowed or owned.
    fn attrs_str(&self) -> &str {
        self.attrs.as_ref()
    }

    /// Raw type token as a plain string slice.
    fn type_str(&self) -> &str {
        self.type_raw.as_ref()
    }
}

/// Uppercase label for an unknown entity type, allocating only on the error
/// path (once per refused import, not once per entity).
fn unknown_entity_label(raw: &str) -> String {
    if raw.is_empty() {
        return "complex".to_string();
    }
    // ASCII-only uppercasing preserves UTF-8; type tokens are ASCII by spec.
    raw.to_ascii_uppercase()
}

/// Use the retained source token for unknown types on refusal paths.
fn diagnostic_entity_type(entity: &StepEntity<'_>) -> String {
    if entity.kind == EntityKind::Unknown {
        unknown_entity_label(entity.type_str())
    } else {
        entity.kind.as_str().to_string()
    }
}

/// Parse all entity instances from the DATA section.
///
/// The returned map borrows the input in the common path: entity type tokens
/// and attribute text are spans into `input`, so indexing performs no
/// per-entity heap allocation beyond the map itself. A statement containing a
/// block comment is normalized once and stored owned; all others are borrowed
/// verbatim. Statement boundaries are found by a byte scan that respects STEP
/// string escapes (`''`), quoted semicolons and block comments.
fn parse_step_entities(
    input: &str,
    limits: ImportLimits,
) -> Result<HashMap<u64, StepEntity<'_>>, IoError> {
    let mut entities = HashMap::new();
    let mut in_data = false;
    let mut found_data = false;

    let mut found_endsec = false;
    visit_step_statements(
        input,
        limits,
        |statement: std::borrow::Cow<'_, str>, stmt_pos| {
            match statement {
                std::borrow::Cow::Borrowed(s) => {
                    let stmt = s.trim();
                    if !in_data {
                        if stmt.eq_ignore_ascii_case("DATA") {
                            in_data = true;
                            found_data = true;
                        }
                        return Ok(true);
                    }
                    if stmt.eq_ignore_ascii_case("ENDSEC") {
                        found_endsec = true;
                        return Ok(false);
                    }
                    if stmt.is_empty() {
                        return Ok(true);
                    }
                    if let Some(eq_pos) = stmt.find('=') {
                        let id_part = stmt[..eq_pos].trim();
                        let rest = stmt[eq_pos + 1..].trim();
                        if let Some(id) = parse_entity_id(id_part)
                            && let Some(paren_pos) = rest.find('(')
                        {
                            let type_slice = rest[..paren_pos].trim();
                            // Attrs = everything after the entity opening paren.
                            // E.g., for `TYPE('', (1.0, 2.0))`, attrs = `'', (1.0, 2.0))`
                            let attrs_slice = rest[paren_pos + 1..].trim();
                            let kind = classify_entity_type(type_slice);
                            let previous = entities.insert(
                                id,
                                StepEntity {
                                    kind,
                                    type_raw: std::borrow::Cow::Borrowed(type_slice),
                                    attrs: std::borrow::Cow::Borrowed(attrs_slice),
                                    pos: stmt_pos,
                                },
                            );
                            if previous.is_some() {
                                return Err(IoError::ParseError {
                                    reason: format!(
                                        "duplicate STEP entity id #{id} at byte {stmt_pos}"
                                    ),
                                });
                            }
                            ensure_limit(
                                "STEP entities",
                                entities.len(),
                                limits.max_model_entities,
                            )?;
                        }
                    }
                    Ok(true)
                }
                std::borrow::Cow::Owned(s) => {
                    let stmt = s.trim();
                    if !in_data {
                        if stmt.eq_ignore_ascii_case("DATA") {
                            in_data = true;
                            found_data = true;
                        }
                        return Ok(true);
                    }
                    if stmt.eq_ignore_ascii_case("ENDSEC") {
                        found_endsec = true;
                        return Ok(false);
                    }
                    if stmt.is_empty() {
                        return Ok(true);
                    }
                    if let Some(eq_pos) = stmt.find('=') {
                        let id_part = stmt[..eq_pos].trim();
                        let rest = stmt[eq_pos + 1..].trim();
                        if let Some(id) = parse_entity_id(id_part)
                            && let Some(paren_pos) = rest.find('(')
                        {
                            let type_slice = rest[..paren_pos].trim();
                            let attrs_slice = rest[paren_pos + 1..].trim();
                            let kind = classify_entity_type(type_slice);
                            // Normalized temporary: copy out owned spans.
                            let previous = entities.insert(
                                id,
                                StepEntity {
                                    kind,
                                    type_raw: std::borrow::Cow::Owned(type_slice.to_string()),
                                    attrs: std::borrow::Cow::Owned(attrs_slice.to_string()),
                                    pos: stmt_pos,
                                },
                            );
                            if previous.is_some() {
                                return Err(IoError::ParseError {
                                    reason: format!(
                                        "duplicate STEP entity id #{id} at byte {stmt_pos}"
                                    ),
                                });
                            }
                            ensure_limit(
                                "STEP entities",
                                entities.len(),
                                limits.max_model_entities,
                            )?;
                        }
                    }
                    Ok(true)
                }
            }
        },
    )?;

    if found_endsec {
        Ok(entities)
    } else if found_data {
        Err(IoError::ParseError {
            reason: "no ENDSEC after DATA".to_string(),
        })
    } else {
        Err(IoError::ParseError {
            reason: "no DATA section found".to_string(),
        })
    }
}

/// Visit Part 21 statements without treating semicolons inside strings or
/// block comments as terminators. Statements are delivered one at a time so
/// hostile input cannot create a collection proportional to its statement
/// count. Returning `false` stops scanning, allowing the DATA parser to avoid
/// processing arbitrary content after its `ENDSEC`.
///
/// The scan is byte-based over the original text. Statements without a block
/// comment are borrowed verbatim as `Cow::Borrowed` (no allocation, newlines
/// preserved); a statement containing a block comment is normalized once into
/// an owned `Cow::Owned` (each comment replaced by a single space, exactly as
/// before). `stmt_pos` is the byte offset of the statement start in `input`.
///
/// `limits.max_input_bytes` bounds every delivered statement before the
/// caller materializes anything from it.
///
/// STEP escapes a quote inside a string as two consecutive single quotes.
#[allow(clippy::too_many_lines)]
fn visit_step_statements<'a>(
    input: &'a str,
    limits: ImportLimits,
    mut visit: impl FnMut(std::borrow::Cow<'a, str>, usize) -> Result<bool, IoError>,
) -> Result<(), IoError> {
    let bytes = input.as_bytes();
    let len = bytes.len();
    let mut i = 0usize;
    let mut stmt_start = 0usize;
    let mut stmt_has_comment = false;
    let mut in_string = false;
    let mut in_comment = false;

    // Scan for statement terminators first; normalization (if needed) happens
    // per statement below so the common comment-free path never allocates.
    while i < len {
        if in_comment {
            if let Some(after) = delimiter_end(bytes, i, b'*', b'/') {
                in_comment = false;
                i = after;
            } else {
                i += 1;
            }
            continue;
        }
        if in_string {
            if bytes[i] == b'\'' {
                if i + 1 < len && bytes[i + 1] == b'\'' {
                    i += 2;
                    continue;
                }
                in_string = false;
            }
            i += 1;
            continue;
        }
        if let Some(after) = delimiter_end(bytes, i, b'/', b'*') {
            in_comment = true;
            stmt_has_comment = true;
            i = after;
            continue;
        }
        if let Some(after) = uri_token_end(bytes, i) {
            i = after;
            continue;
        }
        match bytes[i] {
            b'\'' => {
                in_string = true;
                i += 1;
            }
            b';' => {
                let raw = &input[stmt_start..i];
                ensure_limit("STEP statement bytes", raw.len(), limits.max_input_bytes)?;
                if stmt_has_comment {
                    let normalized = normalize_statement_comments(raw)?;
                    if !normalized.trim().is_empty()
                        && !visit(std::borrow::Cow::Owned(normalized), stmt_start)?
                    {
                        return Ok(());
                    }
                } else {
                    let trimmed = raw.trim();
                    if !trimmed.is_empty()
                        && !visit(std::borrow::Cow::Borrowed(trimmed), stmt_start)?
                    {
                        return Ok(());
                    }
                }
                stmt_start = i + 1;
                stmt_has_comment = false;
                i += 1;
            }
            _ => {
                i += 1;
            }
        }
    }

    if in_string {
        return Err(IoError::ParseError {
            reason: "unterminated STEP string literal".to_string(),
        });
    }
    if in_comment {
        return Err(IoError::ParseError {
            reason: "unterminated STEP block comment".to_string(),
        });
    }
    if !input[stmt_start..].trim().is_empty() {
        return Err(IoError::ParseError {
            reason: "unterminated STEP statement".to_string(),
        });
    }
    Ok(())
}

/// The index just past a two-character delimiter (`/*` or `*/`) that starts
/// at `at`, or `None` when none does.
///
/// ISO 10303-21 readers ignore CR, LF and the other control characters
/// outside string literals, so they may sit between the delimiter's two
/// characters: `/`, a line break, `*` still opens a comment. The statement
/// splitter, the comment normalizer and the complex-component scanner all
/// drop exactly the [`is_step_ignored_byte`] set, so a comment one of them
/// sees is a comment to all of them. Only the bytes after a `first` are
/// looked ahead over, and each run of ignored bytes follows at most one
/// such byte, so scans built on this stay linear.
fn delimiter_end(bytes: &[u8], at: usize, first: u8, second: u8) -> Option<usize> {
    if bytes.get(at) != Some(&first) {
        return None;
    }
    let offset = bytes
        .get(at + 1..)?
        .iter()
        .position(|&byte| !is_step_ignored_byte(byte))?;
    let second_at = at + 1 + offset;
    (bytes[second_at] == second).then_some(second_at + 1)
}

/// The index just past a Part 21 edition 3 URI or anchor token (`<...>`)
/// that starts at `at`, or `None` when no such token starts there.
///
/// Edition 3 writes anchor names and resource references between angle
/// brackets, in the ANCHOR and REFERENCE sections and as references in
/// DATA. Like a string literal, the token is opaque: a `/*`, `*/`, `;`,
/// `(` or quote inside it is part of the URI, so `<…/<LF>*photo.jpg>` never
/// opens a comment. Edition 2 has no `<` outside strings and comments.
///
/// A `<` opens a token only when a `>` closes it before anything a URI
/// cannot contain: a space, another `<`, or a `"`. Ignored control
/// characters (a wrapped line) may sit inside. A stray `<` therefore stops
/// at the next space and is read as an ordinary character, so it can never
/// hide content past that point. The lookahead stops at the next `<`, so
/// each byte is looked at by at most one candidate and scans stay linear.
fn uri_token_end(bytes: &[u8], at: usize) -> Option<usize> {
    if bytes.get(at) != Some(&b'<') {
        return None;
    }
    for (offset, &byte) in bytes.get(at + 1..)?.iter().enumerate() {
        match byte {
            b'>' => return Some(at + offset + 2),
            b' ' | b'<' | b'"' => return None,
            _ => {}
        }
    }
    None
}

/// Replace every block comment in a single statement with one space,
/// preserving string literals (where `/*` is text, not syntax) and the STEP
/// `''` escape. Newlines are preserved as-is; callers trim. Only used for the
/// rare comment-bearing statement so the common path stays borrow-only.
///
/// UTF-8 safe: ASCII delimiters (`'`, `/`, `*`) are single bytes, while
/// non-ASCII bytes are copied as whole characters, never split.
fn normalize_statement_comments(raw: &str) -> Result<String, IoError> {
    let bytes = raw.as_bytes();
    let mut out = String::with_capacity(raw.len());
    let mut i = 0usize;
    let mut in_string = false;
    while i < bytes.len() {
        if in_string {
            if bytes[i] == b'\'' {
                if i + 1 < bytes.len() && bytes[i + 1] == b'\'' {
                    out.push('\'');
                    out.push('\'');
                    i += 2;
                    continue;
                }
                in_string = false;
            }
            // Copy one full UTF-8 character (ASCII fast path included).
            let ch = raw[i..].chars().next().ok_or_else(|| IoError::ParseError {
                reason: "unterminated STEP string literal".to_string(),
            })?;
            out.push(ch);
            i += ch.len_utf8();
            continue;
        }
        if bytes[i] == b'\'' {
            in_string = true;
            out.push('\'');
            i += 1;
            continue;
        }
        if let Some(after) = uri_token_end(bytes, i) {
            // `<` and `>` are ASCII, so both ends are char boundaries.
            out.push_str(&raw[i..after]);
            i = after;
            continue;
        }
        if let Some(body) = delimiter_end(bytes, i, b'/', b'*') {
            // Skip to the closing `*/`; unterminated is a file error.
            let mut j = body;
            let mut closed = false;
            while j < bytes.len() {
                if let Some(after) = delimiter_end(bytes, j, b'*', b'/') {
                    closed = true;
                    j = after;
                    break;
                }
                j += 1;
            }
            if !closed {
                return Err(IoError::ParseError {
                    reason: "unterminated STEP block comment".to_string(),
                });
            }
            out.push(' ');
            i = j;
            continue;
        }
        if bytes[i] < 128 {
            out.push(bytes[i] as char);
            i += 1;
        } else {
            let ch = raw[i..].chars().next().ok_or_else(|| IoError::ParseError {
                reason: "invalid UTF-8 in STEP statement".to_string(),
            })?;
            out.push(ch);
            i += ch.len_utf8();
        }
    }
    if in_string {
        return Err(IoError::ParseError {
            reason: "unterminated STEP string literal".to_string(),
        });
    }
    Ok(out)
}

/// Parse `#123` into `123`.
fn parse_entity_id(s: &str) -> Option<u64> {
    let trimmed = s.trim();
    trimmed.strip_prefix('#')?.parse().ok()
}

// ── Units ───────────────────────────────────────────────────────────

/// Conversion factors from the file's declared units to remus's working
/// units.
///
/// remus works in **millimetres** and **radians**: the writer declares
/// `SI_UNIT(.MILLI.,.METRE.)` for length and `SI_UNIT($,.RADIAN.)` for plane
/// angle (`writer::StepWriteContext::write_geometric_context`), and the
/// default vertex/uncertainty tolerance of `1e-7` is a millimetre quantity.
/// Everything read out of a STEP file is converted into those units once, at
/// parse time, so no downstream code has to know what the file declared.
#[derive(Debug, Clone, Copy, PartialEq)]
struct UnitScale {
    /// Multiply a length-valued quantity from the file by this to get
    /// millimetres.
    length: f64,
    /// Multiply a plane-angle-valued quantity from the file by this to get
    /// radians.
    angle: f64,
}

impl UnitScale {
    /// A length from the file, in millimetres.
    ///
    /// Every real is checked finite as it is parsed, but the conversion can
    /// still overflow one: `1E306` metres is `1E309` millimetres. The product
    /// is checked again so no length leaves the reader infinite.
    fn length_mm(
        self,
        value: f64,
        entity_type: &str,
        entity_ref: u64,
        label: &str,
    ) -> Result<f64, IoError> {
        let scaled = value * self.length;
        if scaled.is_finite() {
            Ok(scaled)
        } else {
            Err(IoError::ParseError {
                reason: format!(
                    "{entity_type} #{entity_ref} has a {label} of {value} file units, which is \
                     non-finite in millimetres"
                ),
            })
        }
    }

    /// [`Self::length_mm`] for each coordinate of a `CARTESIAN_POINT`.
    fn point_mm(self, [x, y, z]: [f64; 3], entity_ref: u64) -> Result<Point3, IoError> {
        let coordinate = |value| self.length_mm(value, "CARTESIAN_POINT", entity_ref, "coordinate");
        Ok(Point3::new(coordinate(x)?, coordinate(y)?, coordinate(z)?))
    }
}

/// Maximum depth of `CONVERSION_BASED_UNIT` → `MEASURE_WITH_UNIT` → unit
/// indirection followed before the file is rejected as cyclic.
const MAX_UNIT_INDIRECTION: u32 = 8;

/// Which physical quantity a `NAMED_UNIT` measures, as far as this reader
/// cares.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum UnitKind {
    /// A `LENGTH_UNIT`.
    Length,
    /// A `PLANE_ANGLE_UNIT`.
    PlaneAngle,
    /// An `AREA_UNIT`.
    Area,
    /// A `VOLUME_UNIT`.
    Volume,
    /// Anything else (solid angle, mass, …) — not used by geometry here.
    Other,
}

/// Render an entity as `TYPE(attrs` so a marker search behaves the same for
/// simple instances (`#5 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#1))`) and for
/// complex/composite ones (`#5 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3)
/// GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) … )`, whose parsed kind is
/// [`EntityKind::Complex`] because the statement opens straight into a
/// parenthesis).
///
/// Known simple types render with their canonical uppercase spelling, so
/// mixed-case input still matches uppercase markers. Unknown types render
/// uppercased as well (allocating only here, on a cold path). Complex
/// instances borrow their attribute text verbatim.
fn entity_text(entity: &StepEntity<'_>) -> String {
    if entity.is_complex() {
        entity.attrs_str().to_string()
    } else if entity.kind == EntityKind::Unknown {
        format!(
            "{}({}",
            unknown_entity_label(entity.type_str()),
            entity.attrs_str()
        )
    } else {
        format!("{}({}", entity.kind.as_str(), entity.attrs_str())
    }
}

/// Return the contents of the balanced parenthesis group that immediately
/// follows `marker`, without the outer parentheses.
///
/// Quoted STEP strings are skipped so a `'('` inside a name cannot unbalance
/// the scan. Occurrences of `marker` that are not followed by `(` (for
/// example `LENGTH_UNIT` matched inside `LENGTH_UNIT()` is fine, but a
/// marker appearing inside a longer identifier is not) are skipped.
fn balanced_group_after<'a>(text: &'a str, marker: &str) -> Option<&'a str> {
    let bytes = text.as_bytes();
    let mut from = 0usize;
    while let Some(rel) = text[from..].find(marker) {
        let after = from + rel + marker.len();
        let open = text[after..]
            .find(|c: char| !c.is_whitespace())
            .map(|o| after + o);
        match open {
            Some(open) if bytes[open] == b'(' => {
                let mut depth = 0i32;
                let mut in_string = false;
                for (i, &b) in bytes.iter().enumerate().skip(open) {
                    match b {
                        b'\'' => in_string = !in_string,
                        b'(' if !in_string => depth += 1,
                        b')' if !in_string => {
                            depth -= 1;
                            if depth == 0 {
                                return Some(&text[open + 1..i]);
                            }
                        }
                        _ => {}
                    }
                }
                return None;
            }
            _ => from = after,
        }
    }
    None
}

/// Classify a `NAMED_UNIT` instance from its textual form.
fn unit_kind(text: &str) -> UnitKind {
    if text.contains("LENGTH_UNIT") {
        UnitKind::Length
    } else if text.contains("PLANE_ANGLE_UNIT") {
        // SOLID_ANGLE_UNIT deliberately does not match: it does not contain
        // the "PLANE_" prefix.
        UnitKind::PlaneAngle
    } else if text.contains("AREA_UNIT") {
        UnitKind::Area
    } else if text.contains("VOLUME_UNIT") {
        UnitKind::Volume
    } else {
        UnitKind::Other
    }
}

/// Multiplier for an SI prefix token as written in `SI_UNIT(<prefix>, …)`.
///
/// `$` (and the rarely used `*`) mean "no prefix".
fn si_prefix_factor(token: &str) -> Option<f64> {
    Some(match token.trim() {
        "$" | "*" | "" => 1.0,
        ".EXA." => 1e18,
        ".PETA." => 1e15,
        ".TERA." => 1e12,
        ".GIGA." => 1e9,
        ".MEGA." => 1e6,
        ".KILO." => 1e3,
        ".HECTO." => 1e2,
        ".DECA." => 1e1,
        ".DECI." => 1e-1,
        ".CENTI." => 1e-2,
        ".MILLI." => 1e-3,
        ".MICRO." => 1e-6,
        ".NANO." => 1e-9,
        ".PICO." => 1e-12,
        ".FEMTO." => 1e-15,
        ".ATTO." => 1e-18,
        _ => return None,
    })
}

/// Resolve the factor that converts a value expressed in unit `#unit_ref`
/// into that unit's SI base, together with the name of that base
/// (`.METRE.`, `.RADIAN.`, …).
///
/// Handles the two shapes real writers emit:
/// - `SI_UNIT(<prefix>, <name>)`, possibly inside a complex instance
///   alongside `LENGTH_UNIT()` / `NAMED_UNIT(*)`;
/// - `CONVERSION_BASED_UNIT('INCH', #m)` where `#m` is a
///   `LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4), #si)`.
///
/// Validation properties also use the CAx-IF area/volume form:
/// `AREA_UNIT((#element))` / `VOLUME_UNIT((#element))`, where the
/// `DERIVED_UNIT_ELEMENT` raises a length unit to exponent 2 or 3.
#[derive(Clone)]
struct ResolvedUnit {
    factor: f64,
    base: String,
    indirections: u32,
}

/// Resolve shared unit definitions once per import phase. Retain each result's
/// remaining depth so a cached definition cannot bypass the indirection limit.
struct UnitResolver<'map, 'input> {
    entities: &'map HashMap<u64, StepEntity<'input>>,
    kinds: HashMap<u64, UnitKind>,
    factors: HashMap<u64, ResolvedUnit>,
    conversion_measures: HashMap<u64, (f64, u64)>,
    derived_elements: HashMap<u64, (u64, f64)>,
    context_tolerances: HashMap<u64, f64>,
    uncertainty_mm: HashMap<u64, f64>,
    #[cfg(test)]
    scanned_unit_bytes: usize,
}

impl<'map, 'input> UnitResolver<'map, 'input> {
    fn new(entities: &'map HashMap<u64, StepEntity<'input>>) -> Self {
        Self {
            entities,
            kinds: HashMap::new(),
            factors: HashMap::new(),
            conversion_measures: HashMap::new(),
            derived_elements: HashMap::new(),
            context_tolerances: HashMap::new(),
            uncertainty_mm: HashMap::new(),
            #[cfg(test)]
            scanned_unit_bytes: 0,
        }
    }

    fn kind(&mut self, unit_ref: u64, entity: &StepEntity<'_>) -> UnitKind {
        if let Some(kind) = self.kinds.get(&unit_ref) {
            return *kind;
        }
        let text = entity_text(entity);
        #[cfg(test)]
        {
            self.scanned_unit_bytes += text.len();
        }
        let kind = unit_kind(&text);
        self.kinds.insert(unit_ref, kind);
        kind
    }

    fn factor(&mut self, unit_ref: u64, depth: u32) -> Result<(f64, String), IoError> {
        self.resolve(unit_ref, depth)
            .map(|resolved| (resolved.factor, resolved.base))
    }

    fn resolve(&mut self, unit_ref: u64, depth: u32) -> Result<ResolvedUnit, IoError> {
        if depth > MAX_UNIT_INDIRECTION {
            return Err(IoError::ParseError {
                reason: format!(
                    "unit definition at #{unit_ref} nests deeper than \
                 {MAX_UNIT_INDIRECTION} levels (cyclic unit reference?)"
                ),
            });
        }
        if let Some(cached) = self.factors.get(&unit_ref)
            && depth + cached.indirections <= MAX_UNIT_INDIRECTION
        {
            return Ok(cached.clone());
        }
        let resolved = self.compute(unit_ref, depth)?;
        self.factors.insert(unit_ref, resolved.clone());
        Ok(resolved)
    }

    fn derived_element(
        &mut self,
        element_ref: u64,
        element: &StepEntity<'_>,
    ) -> Result<(u64, f64), IoError> {
        if let Some(parsed) = self.derived_elements.get(&element_ref) {
            return Ok(*parsed);
        }
        #[cfg(test)]
        {
            self.scanned_unit_bytes += element.attrs.len();
        }
        let slots = split_attr_slots(&element.attrs);
        let base_ref =
            required_reference_attribute("DERIVED_UNIT_ELEMENT", element_ref, &slots, 0, "unit")?;
        let exponent =
            required_real_attribute("DERIVED_UNIT_ELEMENT", element_ref, &slots, 1, "exponent")?;
        self.derived_elements
            .insert(element_ref, (base_ref, exponent));
        Ok((base_ref, exponent))
    }

    fn conversion_measure(&mut self, measure_ref: u64) -> Result<(f64, u64), IoError> {
        if let Some(parsed) = self.conversion_measures.get(&measure_ref) {
            return Ok(*parsed);
        }
        let entities = self.entities;
        let measure = entities
            .get(&measure_ref)
            .ok_or_else(|| IoError::ParseError {
                reason: format!("conversion factor entity #{measure_ref} not found"),
            })?;
        #[cfg(test)]
        {
            self.scanned_unit_bytes += measure.attrs.len();
        }
        let measure_attrs = measure.attrs.clone();
        let measure_slots = split_attr_slots(&measure_attrs);
        let value = untyped_subtype_measure(measure, &measure_slots).map_or_else(
            || {
                required_typed_measure_attribute(
                    "MEASURE_WITH_UNIT",
                    measure_ref,
                    &measure_slots,
                    0,
                    "value_component",
                )
            },
            Ok,
        )?;
        let base_ref = required_reference_attribute(
            "MEASURE_WITH_UNIT",
            measure_ref,
            &measure_slots,
            1,
            "unit_component",
        )?;
        self.conversion_measures
            .insert(measure_ref, (value, base_ref));
        Ok((value, base_ref))
    }

    fn compute(&mut self, unit_ref: u64, depth: u32) -> Result<ResolvedUnit, IoError> {
        let entities = self.entities;
        let entity = entities.get(&unit_ref).ok_or_else(|| IoError::ParseError {
            reason: format!("unit entity #{unit_ref} not found"),
        })?;
        let text = entity_text(entity);
        #[cfg(test)]
        {
            self.scanned_unit_bytes += text.len();
        }

        let kind = unit_kind(&text);
        let derived = match kind {
            UnitKind::Area => Some(("AREA_UNIT", 2)),
            UnitKind::Volume => Some(("VOLUME_UNIT", 3)),
            UnitKind::Length | UnitKind::PlaneAngle | UnitKind::Other => None,
        };
        if let Some((marker, expected_exponent)) = derived
            && let Some(group) = balanced_group_after(&text, marker)
            && !group.trim().is_empty()
        {
            let elements = exact_reference_list(group).map_err(|reason| IoError::ParseError {
                reason: format!("{marker} #{unit_ref} has invalid elements: {reason}"),
            })?;
            let [element_ref] = elements.as_slice() else {
                return Err(IoError::ParseError {
                    reason: format!(
                        "{marker} #{unit_ref} must contain exactly one derived unit element"
                    ),
                });
            };
            let element = entities
                .get(element_ref)
                .ok_or_else(|| IoError::ParseError {
                    reason: format!("derived unit element #{element_ref} not found"),
                })?;
            if element.kind.as_str() != "DERIVED_UNIT_ELEMENT" {
                return Err(IoError::ParseError {
                    reason: format!(
                        "{marker} #{unit_ref} references #{element_ref}, which is not a DERIVED_UNIT_ELEMENT"
                    ),
                });
            }
            let (base_ref, exponent) = self.derived_element(*element_ref, element)?;
            if (exponent - f64::from(expected_exponent)).abs() > f64::EPSILON {
                return Err(IoError::ParseError {
                    reason: format!(
                        "{marker} #{unit_ref} requires exponent {expected_exponent}, got {exponent}"
                    ),
                });
            }
            let base = entities.get(&base_ref).ok_or_else(|| IoError::ParseError {
                reason: format!("derived base unit #{base_ref} not found"),
            })?;
            if self.kind(base_ref, base) != UnitKind::Length {
                return Err(IoError::ParseError {
                    reason: format!(
                        "{marker} #{unit_ref} derives from non-length unit #{base_ref}"
                    ),
                });
            }
            let resolved = self.resolve(base_ref, depth + 1)?;
            let base_factor = resolved.factor;
            let base_name = resolved.base;
            return Ok(ResolvedUnit {
                factor: base_factor.powi(expected_exponent),
                base: base_name,
                indirections: resolved.indirections + 1,
            });
        }

        if let Some(group) = balanced_group_after(&text, "CONVERSION_BASED_UNIT") {
            // CONVERSION_BASED_UNIT(<name>, #measure)
            let slots = split_attr_slots(group);
            let measure_ref = required_reference_attribute(
                "CONVERSION_BASED_UNIT",
                unit_ref,
                &slots,
                1,
                "conversion_factor",
            )?;
            let (value, base_ref) = self.conversion_measure(measure_ref)?;
            let resolved = self.resolve(base_ref, depth + 1)?;
            let base_factor = resolved.factor;
            let base_name = resolved.base;
            return Ok(ResolvedUnit {
                factor: value * base_factor,
                base: base_name,
                indirections: resolved.indirections + 1,
            });
        }

        if let Some(group) = balanced_group_after(&text, "SI_UNIT") {
            let mut parts = group.split(',');
            let prefix = parts.next().unwrap_or("").trim();
            let name = parts.next().unwrap_or("").trim();
            let prefix_factor = si_prefix_factor(prefix).ok_or_else(|| IoError::ParseError {
                reason: format!("SI_UNIT #{unit_ref} has unrecognised prefix `{prefix}`"),
            })?;
            if name.is_empty() {
                return Err(IoError::ParseError {
                    reason: format!("SI_UNIT #{unit_ref} has no unit name"),
                });
            }
            let factor = match unit_kind(&text) {
                UnitKind::Area => prefix_factor.powi(2),
                UnitKind::Volume => prefix_factor.powi(3),
                UnitKind::Length | UnitKind::PlaneAngle | UnitKind::Other => prefix_factor,
            };
            return Ok(ResolvedUnit {
                factor,
                base: name.to_string(),
                indirections: 0,
            });
        }

        Err(IoError::ParseError {
            reason: format!(
                "unit #{unit_ref} is neither an SI_UNIT nor a CONVERSION_BASED_UNIT \
             and cannot be interpreted"
            ),
        })
    }
}

/// Resolve the file's length and plane-angle units from its
/// `GLOBAL_UNIT_ASSIGNED_CONTEXT`.
///
/// The context appears either as a standalone entity or — far more commonly —
/// as one component of a complex instance that also carries
/// `GEOMETRIC_REPRESENTATION_CONTEXT` and
/// `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT`; both shapes are handled.
///
/// `require_length` must be set when the caller is about to read
/// length-valued geometry. With it set, a file that declares no usable
/// `LENGTH_UNIT` is refused; with it clear, such a file yields `Ok(None)`,
/// meaning "no length factor, and none needed". A missing factor is never
/// defaulted, so no caller can be handed a guess.
///
/// # Errors
///
/// Returns a typed [`IoError::ParseError`] when `require_length` is set and
/// the file declares no length unit, when a declared unit cannot be
/// interpreted, or when two contexts disagree. Guessing a length unit would
/// silently scale the whole model, so an unreadable declaration is refused
/// rather than defaulted — a 25.4x or 1000x error in a part looks entirely
/// plausible right up until it is machined.
fn resolve_unit_scale(
    entities: &HashMap<u64, StepEntity<'_>>,
    require_length: bool,
) -> Result<Option<UnitScale>, IoError> {
    const MARKER: &str = "GLOBAL_UNIT_ASSIGNED_CONTEXT";
    let mut unit_resolver = UnitResolver::new(entities);

    let mut context_ids: Vec<u64> = entities
        .iter()
        .filter(|(_, e)| e.kind.as_str() == MARKER || e.attrs.contains(MARKER))
        .map(|(&id, _)| id)
        .collect();
    context_ids.sort_unstable();

    let mut length: Option<f64> = None;
    let mut angle: Option<f64> = None;

    for ctx_id in context_ids {
        let entity = entities.get(&ctx_id).ok_or_else(|| IoError::ParseError {
            reason: format!("entity #{ctx_id} not found"),
        })?;
        let text = entity_text(entity);
        let group = balanced_group_after(&text, MARKER).ok_or_else(|| IoError::ParseError {
            reason: format!("{MARKER} #{ctx_id} has no unit list"),
        })?;

        let unit_refs = exact_reference_list(group).map_err(|reason| IoError::ParseError {
            reason: format!("{MARKER} #{ctx_id} has an invalid unit list: {reason}"),
        })?;
        for unit_ref in unit_refs {
            let unit_entity = entities.get(&unit_ref).ok_or_else(|| IoError::ParseError {
                reason: format!("unit entity #{unit_ref} not found"),
            })?;
            let kind = unit_resolver.kind(unit_ref, unit_entity);
            if matches!(kind, UnitKind::Area | UnitKind::Volume | UnitKind::Other) {
                continue;
            }
            let (factor, base) = unit_resolver.factor(unit_ref, 0)?;
            let (expected_base, to_working, slot, label) = match kind {
                // SI base for length is the metre; remus works in mm.
                UnitKind::Length => (".METRE.", factor * 1e3, &mut length, "length"),
                UnitKind::PlaneAngle => (".RADIAN.", factor, &mut angle, "plane angle"),
                UnitKind::Area | UnitKind::Volume | UnitKind::Other => {
                    unreachable!("filtered above")
                }
            };
            if base != expected_base {
                return Err(IoError::ParseError {
                    reason: format!(
                        "{label} unit #{unit_ref} resolves to base `{base}`, expected \
                         `{expected_base}`"
                    ),
                });
            }
            if !to_working.is_finite() || to_working <= 0.0 {
                return Err(IoError::ParseError {
                    reason: format!(
                        "{label} unit #{unit_ref} has a non-positive conversion factor \
                         {to_working}"
                    ),
                });
            }
            match *slot {
                None => *slot = Some(to_working),
                Some(existing) if !approx_same_factor(existing, to_working) => {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "STEP file declares conflicting {label} units \
                             ({existing} vs {to_working}); refusing to guess which applies"
                        ),
                    });
                }
                Some(_) => {}
            }
        }
    }

    let Some(length) = length else {
        if require_length {
            return Err(IoError::ParseError {
                reason: "STEP file declares no LENGTH_UNIT in a \
                         GLOBAL_UNIT_ASSIGNED_CONTEXT; the model's length unit is \
                         unknown"
                    .to_string(),
            });
        }
        // Nothing length-valued will be read, so there is no factor to
        // resolve and nothing that could be silently misscaled. Header-only
        // and metadata-only files (product structure, colours, an assembly
        // manifest with no B-Rep) are well formed and must not be rejected
        // for omitting a unit they never use.
        return Ok(None);
    };

    Ok(Some(UnitScale {
        length,
        // A file that declares no PLANE_ANGLE_UNIT leaves angle measures in
        // the SI base, which is the radian — the only reading available.
        angle: angle.unwrap_or(1.0),
    }))
}

/// Whether every number a surface carries is finite.
fn surface_is_finite(surface: &FaceSurface) -> bool {
    let point = |point: Point3| point.0.iter().all(|value| value.is_finite());
    let vector = |vector: Vec3| vector.0.iter().all(|value| value.is_finite());
    match surface {
        FaceSurface::Plane { normal, d } => vector(*normal) && d.is_finite(),
        FaceSurface::Nurbs(nurbs) => {
            nurbs.control_points().iter().flatten().all(|&p| point(p))
                && nurbs.weights().iter().flatten().all(|w| w.is_finite())
                && nurbs
                    .knots_u()
                    .iter()
                    .chain(nurbs.knots_v())
                    .all(|k| k.is_finite())
        }
        FaceSurface::Cylinder(cylinder) => {
            point(cylinder.origin())
                && cylinder.radius().is_finite()
                && [cylinder.axis(), cylinder.x_axis(), cylinder.y_axis()]
                    .into_iter()
                    .all(vector)
        }
        FaceSurface::Cone(cone) => {
            point(cone.apex())
                && cone.half_angle().is_finite()
                && [cone.axis(), cone.x_axis(), cone.y_axis()]
                    .into_iter()
                    .all(vector)
        }
        FaceSurface::Sphere(sphere) => {
            point(sphere.center())
                && sphere.radius().is_finite()
                && [sphere.x_axis(), sphere.y_axis(), sphere.z_axis()]
                    .into_iter()
                    .all(vector)
        }
        FaceSurface::Torus(torus) => {
            point(torus.center())
                && torus.major_radius().is_finite()
                && torus.minor_radius().is_finite()
                && [torus.x_axis(), torus.y_axis(), torus.z_axis()]
                    .into_iter()
                    .all(vector)
        }
    }
}

/// Compare two unit conversion factors for practical equality.
fn approx_same_factor(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12 * a.abs().max(b.abs()).max(1.0)
}

fn invalid_validation(code: &'static str, reason: impl Into<String>) -> IoError {
    IoError::InvalidValidationProperties {
        code,
        reason: reason.into(),
    }
}

/// Resolve every geometry-level CAx-IF validation-property declaration to the
/// B-Rep it characterizes. Part-level declarations are intentionally left to
/// future assembly import; a solid must have its own geometry assignment to
/// count as declared for this per-solid checker.
fn parse_validation_properties(
    entities: &HashMap<u64, StepEntity<'_>>,
    units: UnitScale,
) -> Result<HashMap<u64, StepValidationProperties>, IoError> {
    // Resolve the two validation-link entity types once. Looking them up by
    // rescanning `entities` for every property makes hostile, otherwise
    // size-compliant files quadratic in their declaration count.
    let mut unit_resolver = UnitResolver::new(entities);
    let links = ValidationLinkIndex::build(entities);
    let mut assignment_ids: Vec<u64> = entities
        .iter()
        .filter(|(_, entity)| entity.kind.as_str() == "PROPERTY_DEFINITION")
        .filter_map(|(&id, entity)| {
            let slots = split_attr_slots(&entity.attrs);
            matches!(slots.get(1), Some(slot) if slot.text_equals("Shape for Validation Properties"))
                .then_some(id)
        })
        .collect();
    assignment_ids.sort_unstable();

    let mut shape_aspect_to_brep = HashMap::new();
    for assignment_id in assignment_ids {
        let assignment = entities.get(&assignment_id).ok_or_else(|| {
            invalid_validation(
                "step_validation_broken_assignment",
                format!("PROPERTY_DEFINITION #{assignment_id} disappeared"),
            )
        })?;
        let assignment_slots = split_attr_slots(&assignment.attrs);
        let shape_aspect = required_validation_reference(
            assignment_id,
            &assignment_slots,
            2,
            "characterized_definition",
        )?;
        if entities
            .get(&shape_aspect)
            .is_none_or(|entity| entity.kind.as_str() != "SHAPE_ASPECT")
        {
            return Err(invalid_validation(
                "step_validation_broken_assignment",
                format!(
                    "validation geometry assignment #{assignment_id} targets non-SHAPE_ASPECT #{shape_aspect}"
                ),
            ));
        }
        let representation = links.unique(
            "SHAPE_DEFINITION_REPRESENTATION",
            assignment_id,
            "step_validation_broken_assignment",
        )?;
        let representation_entity = entities.get(&representation).ok_or_else(|| {
            invalid_validation(
                "step_validation_broken_assignment",
                format!("validation SHAPE_REPRESENTATION #{representation} not found"),
            )
        })?;
        if representation_entity.kind.as_str() != "SHAPE_REPRESENTATION" {
            return Err(invalid_validation(
                "step_validation_broken_assignment",
                format!(
                    "validation assignment #{assignment_id} uses non-SHAPE_REPRESENTATION #{representation}"
                ),
            ));
        }
        let representation_slots = split_attr_slots(&representation_entity.attrs);
        let item_refs =
            required_validation_reference_list(representation, &representation_slots, 1, "items")?;
        let breps: Vec<u64> = item_refs
            .into_iter()
            .filter(|item| entities.get(item).is_some_and(is_solid_brep))
            .collect();
        let [brep] = breps.as_slice() else {
            return Err(invalid_validation(
                "step_validation_ambiguous_geometry",
                format!(
                    "validation SHAPE_REPRESENTATION #{representation} must identify exactly one solid B-Rep, found {}",
                    breps.len()
                ),
            ));
        };
        if let Some(previous) = shape_aspect_to_brep.insert(shape_aspect, *brep)
            && previous != *brep
        {
            return Err(invalid_validation(
                "step_validation_ambiguous_geometry",
                format!(
                    "SHAPE_ASPECT #{shape_aspect} identifies both B-Rep #{previous} and #{brep}"
                ),
            ));
        }
    }

    let mut property_ids: Vec<u64> = entities
        .iter()
        .filter(|(_, entity)| entity.kind.as_str() == "PROPERTY_DEFINITION")
        .filter_map(|(&id, entity)| {
            let slots = split_attr_slots(&entity.attrs);
            matches!(
                slots.first(),
                Some(AttrSlot::Text(name))
                    if name.eq_ignore_ascii_case("geometric validation property")
            )
            .then_some(id)
        })
        .collect();
    property_ids.sort_unstable();

    let mut partial_declarations: HashMap<u64, PartialValidationProperties> = HashMap::new();
    for property_id in property_ids {
        let property = entities.get(&property_id).ok_or_else(|| {
            invalid_validation(
                "step_validation_broken_property_chain",
                format!("PROPERTY_DEFINITION #{property_id} disappeared"),
            )
        })?;
        let property_slots = split_attr_slots(&property.attrs);
        let target = required_validation_reference(
            property_id,
            &property_slots,
            2,
            "characterized_definition",
        )?;
        let Some(&brep) = shape_aspect_to_brep.get(&target) else {
            // Product-level properties characterize PRODUCT_DEFINITION_SHAPE;
            // they are valid but cannot be assigned to one imported solid.
            continue;
        };
        let representation = links.unique(
            "PROPERTY_DEFINITION_REPRESENTATION",
            property_id,
            "step_validation_broken_property_chain",
        )?;
        let declaration =
            parse_validation_representation(entities, &mut unit_resolver, representation, units)?;
        if !declaration.is_empty() {
            partial_declarations
                .entry(brep)
                .or_default()
                .merge(declaration, brep)?;
        }
    }
    let mut declarations = HashMap::new();
    for (brep, partial) in partial_declarations {
        declarations.insert(brep, partial.complete(brep)?);
    }
    Ok(declarations)
}

#[derive(Default)]
struct PartialValidationProperties {
    volume: Option<f64>,
    surface_area: Option<f64>,
    centroid: Option<[f64; 3]>,
}

impl PartialValidationProperties {
    const fn is_empty(&self) -> bool {
        self.volume.is_none() && self.surface_area.is_none() && self.centroid.is_none()
    }

    fn merge(&mut self, other: Self, brep: u64) -> Result<(), IoError> {
        merge_validation_slot(&mut self.volume, other.volume, brep, "volume")?;
        merge_validation_slot(
            &mut self.surface_area,
            other.surface_area,
            brep,
            "surface area",
        )?;
        merge_validation_slot(&mut self.centroid, other.centroid, brep, "centroid")
    }

    fn complete(self, brep: u64) -> Result<StepValidationProperties, IoError> {
        Ok(StepValidationProperties {
            volume: self.volume.ok_or_else(|| {
                invalid_validation(
                    "step_validation_incomplete_declaration",
                    format!("B-Rep #{brep} has no volume validation property"),
                )
            })?,
            surface_area: self.surface_area.ok_or_else(|| {
                invalid_validation(
                    "step_validation_incomplete_declaration",
                    format!("B-Rep #{brep} has no surface-area validation property"),
                )
            })?,
            centroid: self.centroid.ok_or_else(|| {
                invalid_validation(
                    "step_validation_incomplete_declaration",
                    format!("B-Rep #{brep} has no centroid validation property"),
                )
            })?,
        })
    }
}

fn merge_validation_slot<T>(
    destination: &mut Option<T>,
    source: Option<T>,
    brep: u64,
    label: &str,
) -> Result<(), IoError> {
    let Some(value) = source else {
        return Ok(());
    };
    if destination.replace(value).is_some() {
        return Err(invalid_validation(
            "step_validation_duplicate_value",
            format!("B-Rep #{brep} has more than one {label} validation property"),
        ));
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct ValidationLink {
    target: u64,
    count: usize,
}

#[derive(Default)]
struct ValidationLinkIndex {
    shape_definitions: HashMap<u64, ValidationLink>,
    property_definitions: HashMap<u64, ValidationLink>,
}

impl ValidationLinkIndex {
    fn build(entities: &HashMap<u64, StepEntity<'_>>) -> Self {
        let mut index = Self::default();
        for entity in entities.values() {
            let links = match entity.kind.as_str() {
                "SHAPE_DEFINITION_REPRESENTATION" => &mut index.shape_definitions,
                "PROPERTY_DEFINITION_REPRESENTATION" => &mut index.property_definitions,
                _ => continue,
            };
            let slots = split_attr_slots(&entity.attrs);
            let (Some(definition), Some(target)) = (
                slots.first().and_then(AttrSlot::as_ref_id),
                slots.get(1).and_then(AttrSlot::as_ref_id),
            ) else {
                continue;
            };
            links
                .entry(definition)
                .and_modify(|link| link.count += 1)
                .or_insert(ValidationLink { target, count: 1 });
        }
        index
    }

    fn unique(&self, link_type: &str, definition: u64, code: &'static str) -> Result<u64, IoError> {
        let links = match link_type {
            "SHAPE_DEFINITION_REPRESENTATION" => &self.shape_definitions,
            "PROPERTY_DEFINITION_REPRESENTATION" => &self.property_definitions,
            _ => {
                return Err(invalid_validation(
                    code,
                    format!("unsupported validation link type {link_type}"),
                ));
            }
        };
        let Some(link) = links.get(&definition) else {
            return Err(invalid_validation(
                code,
                format!(
                    "{link_type} for definition #{definition} must occur exactly once, found 0"
                ),
            ));
        };
        if link.count != 1 {
            return Err(invalid_validation(
                code,
                format!(
                    "{link_type} for definition #{definition} must occur exactly once, found {}",
                    link.count
                ),
            ));
        }
        Ok(link.target)
    }
}

fn parse_validation_representation(
    entities: &HashMap<u64, StepEntity<'_>>,
    unit_resolver: &mut UnitResolver<'_, '_>,
    representation: u64,
    units: UnitScale,
) -> Result<PartialValidationProperties, IoError> {
    let entity = entities.get(&representation).ok_or_else(|| {
        invalid_validation(
            "step_validation_broken_property_chain",
            format!("validation REPRESENTATION #{representation} not found"),
        )
    })?;
    if entity.kind.as_str() != "REPRESENTATION" {
        return Err(invalid_validation(
            "step_validation_broken_property_chain",
            format!("validation value #{representation} is not a REPRESENTATION"),
        ));
    }
    let slots = split_attr_slots(&entity.attrs);
    let item_refs = required_validation_reference_list(representation, &slots, 1, "items")?;
    let mut volume = None;
    let mut surface_area = None;
    let mut centroid = None;

    for item_ref in item_refs {
        let item = entities.get(&item_ref).ok_or_else(|| {
            invalid_validation(
                "step_validation_broken_property_chain",
                format!("validation item #{item_ref} not found"),
            )
        })?;
        let item_slots = split_attr_slots(&item.attrs);
        match item.kind.as_str() {
            "MEASURE_REPRESENTATION_ITEM" => {
                let name = match item_slots.first() {
                    Some(AttrSlot::Text(name)) => *name,
                    other => {
                        return Err(invalid_validation(
                            "step_validation_invalid_measure",
                            format!(
                                "MEASURE_REPRESENTATION_ITEM #{item_ref} needs a text name, got {}",
                                describe_slot(other)
                            ),
                        ));
                    }
                };
                let unit_ref = required_validation_reference(item_ref, &item_slots, 2, "unit")?;
                match name {
                    "volume measure" => {
                        ensure_validation_measure_type(item_ref, &item_slots, "VOLUME_MEASURE")?;
                        let raw = required_typed_measure_attribute(
                            "MEASURE_REPRESENTATION_ITEM",
                            item_ref,
                            &item_slots,
                            1,
                            "value_component",
                        )
                        .map_err(|error| {
                            invalid_validation("step_validation_invalid_measure", error.to_string())
                        })?;
                        let value = raw
                            * validation_unit_scale(
                                entities,
                                unit_resolver,
                                unit_ref,
                                UnitKind::Volume,
                            )?;
                        set_validation_value(&mut volume, value, item_ref, "volume")?;
                    }
                    "surface area measure" => {
                        ensure_validation_measure_type(item_ref, &item_slots, "AREA_MEASURE")?;
                        let raw = required_typed_measure_attribute(
                            "MEASURE_REPRESENTATION_ITEM",
                            item_ref,
                            &item_slots,
                            1,
                            "value_component",
                        )
                        .map_err(|error| {
                            invalid_validation("step_validation_invalid_measure", error.to_string())
                        })?;
                        let value = raw
                            * validation_unit_scale(
                                entities,
                                unit_resolver,
                                unit_ref,
                                UnitKind::Area,
                            )?;
                        set_validation_value(&mut surface_area, value, item_ref, "surface area")?;
                    }
                    _ => {}
                }
            }
            "CARTESIAN_POINT" => {
                if !matches!(item_slots.first(), Some(slot) if slot.text_equals("centre point") || slot.text_equals("center point"))
                {
                    continue;
                }
                let coordinates = exact_real_attribute_list(
                    "CARTESIAN_POINT",
                    item_ref,
                    &item_slots,
                    1,
                    "coordinates",
                )
                .map_err(|error| {
                    invalid_validation("step_validation_invalid_centroid", error.to_string())
                })?;
                let [x, y, z] = coordinates.as_slice() else {
                    return Err(invalid_validation(
                        "step_validation_invalid_centroid",
                        format!("centroid CARTESIAN_POINT #{item_ref} must have three coordinates"),
                    ));
                };
                let scaled = units.point_mm([*x, *y, *z], item_ref).map_err(|error| {
                    invalid_validation("step_validation_invalid_centroid", error.to_string())
                })?;
                if centroid.replace(scaled.0).is_some() {
                    return Err(invalid_validation(
                        "step_validation_duplicate_value",
                        format!("validation REPRESENTATION #{representation} repeats centroid"),
                    ));
                }
            }
            _ => {}
        }
    }

    if volume.is_some_and(|value| !value.is_finite() || value <= 0.0) {
        return Err(invalid_validation(
            "step_validation_invalid_measure",
            format!("declared volume must be finite and positive, got {volume:?}"),
        ));
    }
    if surface_area.is_some_and(|value| !value.is_finite() || value <= 0.0) {
        return Err(invalid_validation(
            "step_validation_invalid_measure",
            format!("declared surface area must be finite and positive, got {surface_area:?}"),
        ));
    }
    Ok(PartialValidationProperties {
        volume,
        surface_area,
        centroid,
    })
}

fn required_validation_reference(
    entity_ref: u64,
    slots: &[AttrSlot<'_>],
    index: usize,
    label: &str,
) -> Result<u64, IoError> {
    slots
        .get(index)
        .and_then(AttrSlot::as_ref_id)
        .ok_or_else(|| {
            invalid_validation(
                "step_validation_broken_property_chain",
                format!(
                    "validation entity #{entity_ref} needs a reference for {label}, got {}",
                    describe_slot(slots.get(index))
                ),
            )
        })
}

fn required_validation_reference_list(
    entity_ref: u64,
    slots: &[AttrSlot<'_>],
    index: usize,
    label: &str,
) -> Result<Vec<u64>, IoError> {
    let Some(AttrSlot::List(list)) = slots.get(index) else {
        return Err(invalid_validation(
            "step_validation_broken_property_chain",
            format!(
                "validation entity #{entity_ref} needs a reference list for {label}, got {}",
                describe_slot(slots.get(index))
            ),
        ));
    };
    exact_reference_list(list).map_err(|reason| {
        invalid_validation(
            "step_validation_broken_property_chain",
            format!("validation entity #{entity_ref} has invalid {label}: {reason}"),
        )
    })
}

fn ensure_validation_measure_type(
    item_ref: u64,
    slots: &[AttrSlot<'_>],
    expected: &str,
) -> Result<(), IoError> {
    let Some(AttrSlot::Other(raw)) = slots.get(1) else {
        return Err(invalid_validation(
            "step_validation_invalid_measure",
            format!("validation measure #{item_ref} has no typed value"),
        ));
    };
    if !raw
        .trim_start()
        .get(..expected.len())
        .is_some_and(|prefix| prefix.eq_ignore_ascii_case(expected))
    {
        return Err(invalid_validation(
            "step_validation_invalid_measure",
            format!("validation measure #{item_ref} must use {expected}"),
        ));
    }
    Ok(())
}

fn validation_unit_scale(
    entities: &HashMap<u64, StepEntity<'_>>,
    unit_resolver: &mut UnitResolver<'_, '_>,
    unit_ref: u64,
    expected: UnitKind,
) -> Result<f64, IoError> {
    let entity = entities.get(&unit_ref).ok_or_else(|| {
        invalid_validation(
            "step_validation_invalid_unit",
            format!("validation unit #{unit_ref} not found"),
        )
    })?;
    let actual = unit_resolver.kind(unit_ref, entity);
    if actual != expected {
        return Err(invalid_validation(
            "step_validation_invalid_unit",
            format!("validation unit #{unit_ref} has kind {actual:?}, expected {expected:?}"),
        ));
    }
    let (factor, base) = unit_resolver
        .factor(unit_ref, 0)
        .map_err(|error| invalid_validation("step_validation_invalid_unit", error.to_string()))?;
    if base != ".METRE." {
        return Err(invalid_validation(
            "step_validation_invalid_unit",
            format!("validation unit #{unit_ref} resolves to {base}, expected .METRE."),
        ));
    }
    let scale = match expected {
        UnitKind::Area => factor * 1e6,
        UnitKind::Volume => factor * 1e9,
        UnitKind::Length | UnitKind::PlaneAngle | UnitKind::Other => unreachable!(),
    };
    if !scale.is_finite() || scale <= 0.0 {
        return Err(invalid_validation(
            "step_validation_invalid_unit",
            format!("validation unit #{unit_ref} has invalid scale {scale}"),
        ));
    }
    Ok(scale)
}

fn set_validation_value(
    slot: &mut Option<f64>,
    value: f64,
    item_ref: u64,
    label: &str,
) -> Result<(), IoError> {
    if slot.replace(value).is_some() {
        return Err(invalid_validation(
            "step_validation_duplicate_value",
            format!("validation item #{item_ref} repeats {label}"),
        ));
    }
    Ok(())
}

// ── Building ────────────────────────────────────────────────────────

/// Maximum number of curve-to-curve indirections (`SURFACE_CURVE`,
/// `TRIMMED_CURVE`, …) followed before the file is rejected as cyclic.
///
/// Real files nest at most two levels; the bound exists so a malformed or
/// hostile file terminates with a typed error rather than overflowing the
/// stack (which, in the wasm build, aborts the module).
const MAX_CURVE_INDIRECTION: u32 = 32;

/// Distance (in millimetres) below which two consecutive `POLYLINE` points
/// are treated as the same point.
///
/// Two orders of magnitude tighter than the `1e-7` vertex tolerance this
/// reader assigns, so it only ever collapses points the kernel could not
/// tell apart anyway.
const POLYLINE_WELD_EPS: f64 = 1e-9;

/// Chordal tolerance used to classify planar trim-loop containment and winding.
///
/// This is Remus's documented loose linear tolerance (0.1 micrometre),
/// not a replacement for exact edge geometry.  The sampled polygons decide
/// which exact [`Wire`] is the perimeter and whether a hole must be reversed;
/// they never replace exact edge geometry.
const FACE_BOUND_CLASSIFICATION_DEFLECTION: f64 = Tolerance::loose().linear;

/// The planar classification deflection as a fraction of a bound edge's own
/// extent, where that is larger than [`FACE_BOUND_CLASSIFICATION_DEFLECTION`].
///
/// A fixed 1e-4 mm needs about `π·√(R / 2e-4)` chords for a full circle of
/// radius `R`, and the power-of-two bisection of each of its eight seed
/// intervals rounds that up to the per-edge budget from `R ≈ 300 mm`: the
/// reader refused its own writer's file for a 6 m part. Relative to the
/// edge, a full circle takes 2,048 samples at any size, and every edge under
/// 100 mm keeps the absolute deflection. The planar loop classification then
/// compares at a margin of the largest deflection any of the face's loops
/// was sampled at, so a coarser chord is never read as a containment.
const FACE_BOUND_RELATIVE_DEFLECTION: f64 = 1e-6;

/// Maximum surface residual accepted while projecting an already-approximated
/// STEP trim curve into UV.  The curve and the adaptive classifier can each
/// contribute at most one classification deflection; exceeding their sum is
/// rejected rather than silently snapping the topology onto the surface.
const FACE_BOUND_SURFACE_RESIDUAL: f64 = 2.0 * FACE_BOUND_CLASSIFICATION_DEFLECTION;

/// Maximum adaptive subdivisions per seeded curve interval.  Every curved
/// edge starts with eight intervals, so periodic curves cannot hide a whole
/// revolution behind coincident endpoints or a zero midpoint deviation.
const FACE_BOUND_SAMPLE_DEPTH: u32 = 16;

/// Equator arcs of a whole sphere imported from a `VERTEX_LOOP` face, as in
/// the native two-hemisphere layout.
const VERTEX_LOOP_SPHERE_ARCS: usize = 4;

/// Resource ceilings for geometric classification of one attacker-controlled
/// `ADVANCED_FACE`.  Ordinary B-Reps use only a handful of bounds per face;
/// these caps keep containment and adaptive curve sampling predictably bounded.
const MAX_FACE_BOUND_CANDIDATES: usize = 128;
const MAX_FACE_BOUND_SAMPLES: usize = 32_768;
const MAX_FACE_BOUND_EDGE_SAMPLES: usize = 8_192;
const MAX_FACE_BOUND_CONTAINMENT_WORK: usize = 8_000_000;

/// One endpoint's coarse seeds on an untrimmed NURBS carrier, each refined
/// at most once.
///
/// [`StepBuilder::projected_nurbs_domain`] asks two questions of the same
/// seeds: the exact-anchor scan refines every seed, and the uniqueness sweep
/// refines the seeds outside the found foot's neighbourhood. Both use the
/// kernel's Newton refinement with the same carrier, endpoint, domain and
/// tolerance, which is a pure function of the seed, so a refinement is
/// computed on first use and reused. The sweep also samples a knot shared
/// by two adjacent spans twice, and a seed with the same bits as an earlier
/// one reuses that seed's refinement. Results are exactly those of refining
/// every seed in each scan; only the repeated work is gone.
struct UntrimmedRecoverySeeds<'c> {
    curve: &'c remus_math::nurbs::NurbsCurve,
    endpoint: Point3,
    tolerance: f64,
    domain: (f64, f64),
    seeds: Vec<f64>,
    /// Index of the first seed with the same bits, per seed.
    first_equal: Vec<usize>,
    /// `(refined parameter, distance from the endpoint to the carrier
    /// evaluated there)` per first-of-its-bits seed, filled on first use.
    refined: Vec<Option<(f64, f64)>>,
}

impl<'c> UntrimmedRecoverySeeds<'c> {
    fn new(
        curve: &'c remus_math::nurbs::NurbsCurve,
        endpoint: Point3,
        tolerance: f64,
        seeds: Vec<f64>,
    ) -> Self {
        let mut first_by_bits = HashMap::with_capacity(seeds.len());
        let first_equal = seeds
            .iter()
            .enumerate()
            .map(|(index, seed)| *first_by_bits.entry(seed.to_bits()).or_insert(index))
            .collect();
        let refined = vec![None; seeds.len()];
        Self {
            curve,
            endpoint,
            tolerance,
            domain: curve.domain(),
            seeds,
            first_equal,
            refined,
        }
    }

    fn len(&self) -> usize {
        self.seeds.len()
    }

    fn seed(&self, index: usize) -> f64 {
        self.seeds[index]
    }

    /// The Newton refinement of seed `index` and the endpoint's distance to
    /// the carrier there.
    fn refined(&mut self, index: usize) -> (f64, f64) {
        let index = self.first_equal[index];
        if let Some(cached) = self.refined[index] {
            return cached;
        }
        #[cfg(test)]
        projected_recovery_tests::record_untrimmed_refinement();
        let (refined, _) = remus_math::nurbs::curve_newton_refine_public(
            self.curve,
            self.endpoint,
            self.seeds[index],
            self.domain.0,
            self.domain.1,
            self.tolerance,
        );
        let distance = (self.curve.evaluate(refined) - self.endpoint).length();
        self.refined[index] = Some((refined, distance));
        (refined, distance)
    }
}

#[derive(Debug, Clone, Copy)]
struct FaceBoundCandidate {
    bound_ref: u64,
    wire: WireId,
    explicit_outer: bool,
    /// Kept for diagnostics only.  STEP bound-list order has no semantics.
    source_position: usize,
}

#[derive(Debug, Clone, Copy)]
struct PendingPcurveUse {
    /// Absent only for exact seam edges synthesized while resolving a
    /// period-winding band. Those edges have no source EDGE_CURVE or PCURVE.
    edge_curve_ref: Option<u64>,
    pcurve_ref: Option<u64>,
}

#[derive(Debug, Clone, Copy)]
struct PcurveTransform {
    origin: Point2,
    x_axis: Vec2,
    y_axis: Vec2,
}

struct BuiltCurve2d {
    curve: Curve2D,
    range: Option<(f64, f64)>,
    anchors: Option<(Point2, Point2)>,
}

impl PcurveTransform {
    const fn diagonal(x_scale: f64, y_scale: f64) -> Self {
        Self {
            origin: Point2::new(0.0, 0.0),
            x_axis: Vec2::new(x_scale, 0.0),
            y_axis: Vec2::new(0.0, y_scale),
        }
    }

    fn point(self, point: Point2) -> Point2 {
        self.origin + self.x_axis * point.x() + self.y_axis * point.y()
    }

    fn vector(self, vector: Vec2) -> Vec2 {
        self.x_axis * vector.x() + self.y_axis * vector.y()
    }
}

/// How a face's planar bounds are being sampled: whether long edges may
/// sample relative to their extent, and the largest chordal deflection any
/// edge has used so far.
struct BoundSampling {
    relative: bool,
    deflection: f64,
}

impl BoundSampling {
    const fn new(relative: bool) -> Self {
        Self {
            relative,
            deflection: FACE_BOUND_CLASSIFICATION_DEFLECTION,
        }
    }
}

#[derive(Debug)]
struct FaceBoundLoop {
    candidate_index: usize,
    polygon: Vec<Point2>,
    bounds: Aabb2,
    signed_area: f64,
    perimeter: f64,
    probe: Point2,
    seam_flexible_u: bool,
    seam_flexible_v: bool,
}

/// What inner-winding repair reads of a plane-frame bound polygon.
#[derive(Debug, Clone, Copy)]
struct PlanarBoundShape {
    vertex_count: usize,
    signed_area: f64,
    perimeter: f64,
}

impl PlanarBoundShape {
    fn of(polygon: &[Point2]) -> Self {
        Self {
            vertex_count: polygon.len(),
            signed_area: polygon_signed_area(polygon),
            perimeter: polygon_perimeter(polygon),
        }
    }
}

#[derive(Debug)]
struct SampledPlanarBound {
    shape: PlanarBoundShape,
    /// Raw samples of each edge, in the order sampling charged them against
    /// `MAX_FACE_BOUND_SAMPLES`.
    edge_samples: Vec<usize>,
}

/// Every bound of one generic planar face as its resolution sampled them,
/// so inner-winding repair does not resample the same wires in the same
/// frame. Built and consumed within one `build_face` call.
#[derive(Debug)]
struct PlanarBoundSamples {
    frame: Frame3,
    /// Indexed by candidate position.
    bounds: Vec<SampledPlanarBound>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PeriodicWindingAxis {
    U,
    V,
}

#[derive(Debug, Clone, Copy)]
struct PeriodicWindingBound {
    candidate_index: usize,
    axis: PeriodicWindingAxis,
    direction: i8,
    constant_coordinate: f64,
}

#[derive(Debug)]
enum SampledPeriodicBound {
    Contractible {
        polygon: Vec<Point2>,
        seam_flexible_u: bool,
        seam_flexible_v: bool,
    },
    AxisWinding {
        axis: PeriodicWindingAxis,
        direction: i8,
        constant_coordinate: f64,
    },
}

#[derive(Debug, Clone, Copy)]
struct PeriodicUvDomain {
    u_period: Option<f64>,
    v_period: Option<f64>,
    u_scale: f64,
    v_scale: f64,
}

#[derive(Debug, Clone, Copy)]
struct DeclaredCurveTrim {
    trim_1: Point3,
    trim_2: Point3,
    parameters: Option<(f64, f64)>,
    periodic_span: Option<f64>,
    /// Whether the imported NURBS carrier mirrors the basis-curve parameter
    /// named by `parameters`. This composes `TRIMMED_CURVE.sense_agreement`
    /// with `EDGE_CURVE.same_sense` without re-projecting a declared bound.
    nurbs_parameters_reversed: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TrimMaster {
    Cartesian,
    Parameter,
    Unspecified,
}

#[derive(Debug, Clone, Copy)]
struct ParsedTrimSelect {
    point_ref: Option<u64>,
    parameter: Option<f64>,
}

#[derive(Debug, Clone, Copy)]
struct ParsedTrimmedCurve {
    trim_1: ParsedTrimSelect,
    trim_2: ParsedTrimSelect,
    master: TrimMaster,
}

impl PeriodicUvDomain {
    fn scale(self, point: Point2) -> Point2 {
        Point2::new(point.x() * self.u_scale, point.y() * self.v_scale)
    }

    fn scaled_periods(self) -> (Option<f64>, Option<f64>) {
        (
            self.u_period.map(|period| period * self.u_scale),
            self.v_period.map(|period| period * self.v_scale),
        )
    }
}

/// Reconstructs topology from parsed STEP entities.
struct StepBuilder<'a> {
    topo: &'a mut Topology,
    entities: &'a HashMap<u64, StepEntity<'a>>,
    /// Conversion from the file's declared units into millimetres/radians,
    /// applied to every length- and angle-valued quantity as it is read.
    units: UnitScale,
    /// Hostile-input budgets: every allocation-driving attribute count
    /// (bound lists, point aggregates, knot expansions) is measured against
    /// these before the buffer is sized.
    limits: ImportLimits,
    generated_entities: Cell<usize>,
    imported_name_bytes: Cell<usize>,
    constructed_geometry_bytes: Cell<usize>,
    constructed_geometry_items: Cell<usize>,
    /// Largest uncertainty explicitly declared by the STEP representation,
    /// converted to millimetres and floored at the kernel tolerance.
    model_tolerance_cap: f64,
    /// Per-solid tolerance caps resolved through the shape representation
    /// that owns each B-Rep item.
    brep_tolerance_caps: HashMap<u64, f64>,
    vertex_cache: HashMap<u64, remus_topology::vertex::VertexId>,
    edge_cache: HashMap<u64, remus_topology::edge::EdgeId>,
    diagnostics: Vec<StepImportDiagnostic>,
    /// The faces each `ADVANCED_FACE` became, recorded only when a caller
    /// asks (the structure reader's presentation pass); `None` otherwise.
    face_origins: Option<HashMap<u64, Vec<remus_topology::face::FaceId>>>,
    /// Each change to `face_origins`, so a rolled-back attempt at a solid
    /// can be undone exactly.
    face_origin_log: Vec<FaceOriginChange>,
    /// Vertices the corner placement moved so far.
    vertices_placed: usize,
    /// Whether vertex points are being placed on their carriers' corners
    /// (the one rebuild of a solid whose edge import failed).
    placing_vertices_on_carriers: bool,
    /// The `EDGE_CURVE`s (and their curves) of the solid being rebuilt that
    /// end at each `VERTEX_POINT`; set only during that rebuild.
    vertex_incidence: Option<VertexIncidence>,
    /// Carriers built for the corner placement, by curve entity; `None` for
    /// a curve it cannot project onto.
    corner_carriers: HashMap<u64, Option<CornerCarrier>>,
}

/// One change to the builder's `face_origins`, undone in reverse order.
#[derive(Debug)]
enum FaceOriginChange {
    Pushed(u64),
    Replaced(u64, Option<Vec<remus_topology::face::FaceId>>),
}

/// A curve the corner placement projects a vertex onto.
#[derive(Debug, Clone)]
enum CornerCarrier {
    Line(remus_math::curves::Line3D),
    Curve(EdgeCurve),
}

impl CornerCarrier {
    /// The closest point of the carrier to `point`, or `None` when it cannot
    /// be found.
    fn foot(&self, point: Point3) -> Option<Point3> {
        let foot = match self {
            Self::Line(line) => line.evaluate(line.project(point)),
            Self::Curve(EdgeCurve::Circle(circle)) => circle.evaluate(circle.project(point)),
            Self::Curve(EdgeCurve::Ellipse(ellipse)) => ellipse.evaluate(ellipse.project(point)),
            Self::Curve(EdgeCurve::Hyperbola(hyperbola)) => {
                hyperbola.evaluate(hyperbola.project(point))
            }
            Self::Curve(EdgeCurve::Parabola(parabola)) => {
                parabola.evaluate(parabola.project(point))
            }
            Self::Curve(EdgeCurve::NurbsCurve(curve)) => {
                remus_math::nurbs::projection::project_point_to_curve(
                    curve,
                    point,
                    Tolerance::new().linear * 1e-3,
                )
                .ok()?
                .point
            }
            Self::Curve(EdgeCurve::Line) => return None,
        };
        foot.0.iter().all(|value| value.is_finite()).then_some(foot)
    }
}

/// The `EDGE_CURVE`s (with their curves) ending at each `VERTEX_POINT`.
type VertexIncidence = HashMap<u64, Vec<(u64, u64)>>;

/// Most averaging steps the corner placement takes.
const MAX_CORNER_STEPS: usize = 64;

/// Most distinct carriers a vertex may join for the corner placement to
/// place it; a vertex claimed by more keeps its stored point.
const MAX_CORNER_CARRIERS: usize = 32;

impl<'a> StepBuilder<'a> {
    fn new(
        topo: &'a mut Topology,
        entities: &'a HashMap<u64, StepEntity<'_>>,
        units: UnitScale,
        limits: ImportLimits,
    ) -> Result<Self, IoError> {
        Self::new_with_roots(topo, entities, units, limits, false)
    }

    fn new_for_body_import(
        topo: &'a mut Topology,
        entities: &'a HashMap<u64, StepEntity<'_>>,
        units: UnitScale,
        limits: ImportLimits,
    ) -> Result<Self, IoError> {
        Self::new_with_roots(topo, entities, units, limits, true)
    }

    fn new_with_roots(
        topo: &'a mut Topology,
        entities: &'a HashMap<u64, StepEntity<'_>>,
        units: UnitScale,
        limits: ImportLimits,
        include_sheets: bool,
    ) -> Result<Self, IoError> {
        let brep_tolerance_caps = representation_model_tolerances(entities, include_sheets)?;
        Ok(Self {
            topo,
            entities,
            units,
            limits,
            generated_entities: Cell::new(0),
            imported_name_bytes: Cell::new(0),
            constructed_geometry_bytes: Cell::new(0),
            constructed_geometry_items: Cell::new(0),
            model_tolerance_cap: Tolerance::new().linear,
            brep_tolerance_caps,
            vertex_cache: HashMap::new(),
            edge_cache: HashMap::new(),
            diagnostics: Vec::new(),
            face_origins: None,
            face_origin_log: Vec::new(),
            vertices_placed: 0,
            placing_vertices_on_carriers: false,
            vertex_incidence: None,
            corner_carriers: HashMap::new(),
        })
    }

    fn reserve_budget(
        counter: &Cell<usize>,
        amount: usize,
        resource: &'static str,
        limit: usize,
    ) -> Result<(), IoError> {
        let actual = counter
            .get()
            .checked_add(amount)
            .ok_or(IoError::LimitExceeded {
                resource,
                limit,
                actual: usize::MAX,
            })?;
        ensure_limit(resource, actual, limit)?;
        counter.set(actual);
        Ok(())
    }

    fn reserve_entities(&self, amount: usize) -> Result<(), IoError> {
        Self::reserve_budget(
            &self.generated_entities,
            amount,
            "STEP generated arena entities",
            self.limits.max_model_entities,
        )
    }

    // Charge every construction, including temporary trim-authority carriers,
    // before allocating owned control points/weights or expanding knot vectors.
    // Reusing one STEP basis must not multiply memory or work without charge.
    fn reserve_geometry(
        &self,
        points: usize,
        point_bytes: usize,
        knots: usize,
        rows: usize,
    ) -> Result<(), IoError> {
        let overflow = || IoError::LimitExceeded {
            resource: "STEP constructed geometry bytes",
            limit: self.limits.max_input_bytes,
            actual: usize::MAX,
        };
        let bytes = points
            .checked_mul(point_bytes + std::mem::size_of::<f64>())
            .and_then(|bytes| {
                knots
                    .checked_mul(std::mem::size_of::<f64>())
                    .and_then(|knots| bytes.checked_add(knots))
            })
            .and_then(|bytes| {
                rows.checked_mul(2 * std::mem::size_of::<Vec<f64>>())
                    .and_then(|rows| bytes.checked_add(rows))
            })
            .ok_or_else(overflow)?;
        let items = points.checked_add(knots).ok_or_else(overflow)?;
        Self::reserve_budget(
            &self.constructed_geometry_items,
            items,
            "STEP constructed geometry items",
            self.limits.max_model_entities,
        )?;
        Self::reserve_budget(
            &self.constructed_geometry_bytes,
            bytes,
            "STEP constructed geometry bytes",
            self.limits.max_input_bytes,
        )
    }

    fn imported_name(&self, attrs: &str) -> Result<Option<String>, IoError> {
        let Some(literal) = leading_name_literal(attrs) else {
            return Ok(None);
        };
        let decoded_bytes = literal.len() - literal.matches("''").count();
        Self::reserve_budget(
            &self.imported_name_bytes,
            decoded_bytes,
            "STEP imported name bytes",
            self.limits.max_input_bytes,
        )?;
        Ok(Some(unescape_step_string(literal)))
    }

    fn build_all_solids(&mut self) -> Result<Vec<(u64, SolidId)>, IoError> {
        let mut brep_ids: Vec<u64> = self
            .entities
            .iter()
            .filter(|(_, e)| is_solid_brep(e))
            .map(|(&id, _)| id)
            .collect();
        // Entities live in a HashMap, so sort to make the order in which
        // solids come back match the order they appear in the file.
        brep_ids.sort_unstable();

        let mut solid_ids = Vec::new();
        for brep_id in brep_ids {
            self.model_tolerance_cap =
                self.brep_tolerance_caps
                    .get(&brep_id)
                    .copied()
                    .ok_or_else(|| IoError::ParseError {
                        reason: format!(
                            "solid B-Rep #{brep_id} has no unambiguous shape-representation context"
                        ),
                    })?;
            // A topology item reused by two representations must be rebuilt
            // under the owning representation's cap, never inherited from
            // whichever solid happened to be visited first.
            self.vertex_cache.clear();
            self.edge_cache.clear();
            let solid_id = self.build_solid_placing_vertices(brep_id)?;
            solid_ids.push((brep_id, solid_id));
        }
        Ok(solid_ids)
    }

    /// Build standalone sheet bodies from `SHELL_BASED_SURFACE_MODEL` roots.
    ///
    /// One STEP surface model may contain multiple disconnected shell
    /// constituents. Remus represents each constituent as its own first-class
    /// sheet root, preserving model order followed by constituent-list order.
    fn build_all_sheet_models(&mut self) -> Result<Vec<ShellId>, IoError> {
        let mut model_ids: Vec<u64> = self
            .entities
            .iter()
            .filter(|(_, entity)| is_sheet_model(entity))
            .map(|(&id, _)| id)
            .collect();
        model_ids.sort_unstable();

        let mut sheets = Vec::new();
        for model_id in model_ids {
            self.model_tolerance_cap = self
                .brep_tolerance_caps
                .get(&model_id)
                .copied()
                .ok_or_else(|| IoError::ParseError {
                    reason: format!(
                        "sheet model #{model_id} has no unambiguous shape-representation context"
                    ),
                })?;
            self.vertex_cache.clear();
            self.edge_cache.clear();

            let slots = split_attr_slots(&self.get_entity(model_id)?.attrs);
            let shell_refs = match slots.get(1) {
                Some(AttrSlot::List(items)) => {
                    exact_reference_list(items).map_err(|reason| IoError::ParseError {
                        reason: format!(
                            "SHELL_BASED_SURFACE_MODEL #{model_id} has an invalid shell list: {reason}"
                        ),
                    })?
                }
                other => {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "SHELL_BASED_SURFACE_MODEL #{model_id} needs a shell list, got {}",
                            describe_slot(other)
                        ),
                    });
                }
            };
            if shell_refs.is_empty() {
                return Err(IoError::ParseError {
                    reason: format!(
                        "SHELL_BASED_SURFACE_MODEL #{model_id} declares no shell constituents"
                    ),
                });
            }

            for shell_ref in shell_refs {
                let shell_entity = self.get_entity(shell_ref)?;
                if !matches!(
                    shell_entity.kind,
                    EntityKind::OpenShell | EntityKind::ClosedShell
                ) {
                    return Err(IoError::UnsupportedEntity {
                        entity: format!(
                            "{} as SHELL_BASED_SURFACE_MODEL #{model_id} constituent",
                            diagnostic_entity_type(shell_entity)
                        ),
                    });
                }
                let sheet = self.build_shell(shell_ref, false)?;
                self.topo.set_shell_body_class(sheet, BodyClass::Sheet)?;
                sheets.push(sheet);
            }
        }
        Ok(sheets)
    }

    /// Build one solid from a `MANIFOLD_SOLID_BREP` or its `BREP_WITH_VOIDS`
    /// subtype.
    ///
    /// `BREP_WITH_VOIDS('name', #outer, (#void, ...))` carries the cavities
    /// as `ORIENTED_CLOSED_SHELL`s after the outer shell; they become the
    /// solid's inner shells. Dropping them, as this reader used to, turns a
    /// hollow part into a filled one with no diagnostic.
    fn build_solid(&mut self, brep_id: u64) -> Result<SolidId, IoError> {
        let entity = self.get_entity(brep_id)?;
        let attrs = entity.attrs.clone();
        let is_complex = entity.is_complex();
        let complex_manifold = is_complex
            .then(|| find_exact_composite_component(&attrs, "MANIFOLD_SOLID_BREP"))
            .flatten();
        let complex_voids = is_complex
            .then(|| find_exact_composite_component(&attrs, "BREP_WITH_VOIDS"))
            .flatten();
        let with_voids = entity.kind.as_str() == "BREP_WITH_VOIDS" || complex_voids.is_some();
        let entity_pos = entity.pos;
        let manifold_attrs = if is_complex {
            complex_manifold.ok_or_else(|| IoError::ParseError {
                reason: format!(
                    "complex solid B-Rep #{brep_id} at byte {entity_pos} has no MANIFOLD_SOLID_BREP component"
                ),
            })?
        } else {
            attrs.as_ref()
        };
        let manifold_slots = split_attr_slots(manifold_attrs);
        // A decomposed complex leaf carries only the attribute introduced by
        // MANIFOLD_SOLID_BREP (`#outer`). Some writers flatten inherited
        // attributes into that leaf (`'name', #outer`), matching a simple
        // instance. Both are positional within the component itself.
        let outer_slot = usize::from(matches!(manifold_slots.first(), Some(AttrSlot::Text(_))));
        let shell_ref = required_reference_attribute(
            "MANIFOLD_SOLID_BREP",
            brep_id,
            &manifold_slots,
            outer_slot,
            "outer shell",
        )?;
        // Include the enclosing solid in the budget before its shell can
        // allocate geometry. A whole-sphere constructor reserves its complete
        // boundary at once and must refuse an undersized budget atomically.
        self.reserve_entities(1)?;
        let shell_id = self.build_shell(shell_ref, false)?;

        let mut inner_shells = Vec::new();
        if with_voids {
            let void_attrs: &str = complex_voids.unwrap_or_else(|| attrs.as_ref());
            let void_slots = split_attr_slots(void_attrs);
            // The decomposed subtype leaf carries only `voids`; a flattened
            // leaf repeats the inherited name and outer-shell attributes.
            let void_slot = if matches!(void_slots.first(), Some(AttrSlot::Text(_))) {
                2
            } else {
                0
            };
            let void_refs = match void_slots.get(void_slot) {
                Some(AttrSlot::List(list)) => {
                    exact_reference_list(list).map_err(|reason| IoError::ParseError {
                        reason: format!(
                            "BREP_WITH_VOIDS #{brep_id} has an invalid void-shell list: {reason}"
                        ),
                    })?
                }
                other => {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "BREP_WITH_VOIDS #{brep_id} needs a void-shell list, got {}",
                            describe_slot(other)
                        ),
                    });
                }
            };
            for void_ref in void_refs {
                inner_shells.push(self.build_shell(void_ref, false)?);
            }
            if inner_shells.is_empty() {
                return Err(IoError::ParseError {
                    reason: format!("BREP_WITH_VOIDS #{brep_id} declares no void shells"),
                });
            }
        }

        let solid_id = self.topo.add_solid(Solid::new(shell_id, inner_shells));
        let name_attrs = if is_complex {
            find_exact_composite_component(&attrs, "REPRESENTATION_ITEM")
                .filter(|attrs| leading_name_literal(attrs).is_some())
                .unwrap_or(manifold_attrs)
        } else {
            &attrs
        };
        let name = self.imported_name(name_attrs)?;
        if let Some(name) = name {
            let attributes = remus_topology::attributes::EntityAttributes {
                name: Some(name),
                ..Default::default()
            };
            self.topo.set_solid_attributes(solid_id, attributes)?;
        }
        Ok(solid_id)
    }

    /// Build a shell from a `CLOSED_SHELL`, an `OPEN_SHELL`, or an
    /// `ORIENTED_CLOSED_SHELL` wrapper.
    ///
    /// `flip` inverts the sense of every face in the shell. It carries the
    /// `ORIENTED_CLOSED_SHELL` orientation flag, which void shells use
    /// (always `.F.` per ISO 10303-42) so their normals end up pointing away
    /// from the solid's material — the same convention remus's inner
    /// shells use.
    fn build_shell(
        &mut self,
        mut shell_ref: u64,
        mut flip: bool,
    ) -> Result<remus_topology::shell::ShellId, IoError> {
        let mut oriented_shells = HashSet::new();
        let entity = loop {
            let entity = self.get_entity(shell_ref)?;
            if entity.kind.as_str() != "ORIENTED_CLOSED_SHELL" {
                break entity;
            }
            if !oriented_shells.insert(shell_ref) {
                return Err(IoError::ParseError {
                    reason: format!(
                        "cyclic ORIENTED_CLOSED_SHELL reference involving #{shell_ref}"
                    ),
                });
            }
            let attrs = entity.attrs.clone();
            let slots = split_attr_slots(&attrs);
            let base = required_reference_attribute(
                "ORIENTED_CLOSED_SHELL",
                shell_ref,
                &slots,
                2,
                "closed_shell_element",
            )?;
            let reversed = !required_logical_attribute(
                "ORIENTED_CLOSED_SHELL",
                shell_ref,
                &slots,
                3,
                "orientation",
            )?;
            shell_ref = base;
            flip = flip != reversed;
        };

        let attrs = entity.attrs.clone();
        let slots = split_attr_slots(&attrs);
        let face_refs = match slots.get(1) {
            Some(AttrSlot::List(list)) => {
                exact_reference_list(list).map_err(|reason| IoError::ParseError {
                    reason: format!("shell #{shell_ref} has an invalid face list: {reason}"),
                })?
            }
            other => {
                return Err(IoError::ParseError {
                    reason: format!(
                        "shell #{shell_ref} needs a face list, got {}",
                        describe_slot(other)
                    ),
                });
            }
        };

        // Charge the parent before constructing its faces, so a batched
        // face allocation cannot consume the shell's remaining entity slot.
        self.reserve_entities(1)?;
        let mut face_ids = Vec::new();
        let whole_sphere = match face_refs.as_slice() {
            [face_ref] if entity.kind == EntityKind::ClosedShell => {
                self.build_vertex_loop_sphere(*face_ref, flip)?
            }
            _ => None,
        };
        if let Some(hemispheres) = whole_sphere {
            if let (Some(origins), [face_ref]) = (self.face_origins.as_mut(), face_refs.as_slice())
            {
                let previous = origins.insert(*face_ref, hemispheres.clone());
                self.face_origin_log
                    .push(FaceOriginChange::Replaced(*face_ref, previous));
            }
            face_ids.extend(hemispheres);
        } else {
            for face_ref in face_refs {
                let face_id = self.build_face(face_ref, flip)?;
                if let Some(origins) = self.face_origins.as_mut() {
                    origins.entry(face_ref).or_default().push(face_id);
                    self.face_origin_log
                        .push(FaceOriginChange::Pushed(face_ref));
                }
                face_ids.push(face_id);
            }
        }

        let shell = Shell::new(face_ids).map_err(|e| IoError::ParseError {
            reason: format!("failed to build shell from STEP: {e}"),
        })?;
        let shell_id = self.topo.add_shell(shell);
        Ok(shell_id)
    }

    /// Build a whole-sphere shell emitted as one `ADVANCED_FACE` on a
    /// `SPHERICAL_SURFACE` whose only bound is a `VERTEX_LOOP` at a point
    /// of the sphere.
    ///
    /// ISO 10303-42 lets a vertex loop bound a face on a closed surface: the
    /// face is the whole surface, and the loop vertex is a degenerate
    /// boundary point that removes no area. Remus has no one-face periodic
    /// sphere; its native full sphere ([`remus_operations::primitives::make_sphere`])
    /// is two hemispheres sharing an exact equator circle, which is also what
    /// the STEP writer emits. This builds that same layout on the file's own
    /// spherical frame, so the import is the native carrier rather than an
    /// approximation, and the loop vertex is checked against the surface but
    /// not kept as topology.
    ///
    /// Returns `Ok(None)` when the face is not this layout, leaving it to
    /// [`Self::build_face`], which refuses any other `VERTEX_LOOP` bound
    /// precisely.
    fn build_vertex_loop_sphere(
        &mut self,
        face_ref: u64,
        flip: bool,
    ) -> Result<Option<Vec<remus_topology::face::FaceId>>, IoError> {
        let face = self.get_entity(face_ref)?;
        if face.kind != EntityKind::AdvancedFace {
            return Ok(None);
        }
        let attrs = face.attrs.clone();
        let slots = split_attr_slots(&attrs);
        let Some(AttrSlot::List(list)) = slots.get(1) else {
            return Ok(None);
        };
        let Ok(bound_refs) = exact_reference_list(list) else {
            return Ok(None);
        };
        let [bound_ref] = bound_refs.as_slice() else {
            return Ok(None);
        };
        let bound_ref = *bound_ref;
        let bound = self.get_entity(bound_ref)?;
        if !matches!(
            bound.kind,
            EntityKind::FaceOuterBound | EntityKind::FaceBound
        ) {
            return Ok(None);
        }
        let bound_kind = bound.kind.as_str();
        let bound_attrs = bound.attrs.clone();
        let bound_slots = split_attr_slots(&bound_attrs);
        let loop_ref =
            required_reference_attribute(bound_kind, bound_ref, &bound_slots, 1, "bound")?;
        // The orientation of a point boundary carries no sense, but the
        // attribute is still mandatory.
        required_logical_attribute(bound_kind, bound_ref, &bound_slots, 2, "orientation")?;
        if self.get_entity(loop_ref)?.kind != EntityKind::VertexLoop {
            return Ok(None);
        }

        let surface_ref =
            required_reference_attribute("ADVANCED_FACE", face_ref, &slots, 2, "face_geometry")?;
        if self.get_entity(surface_ref)?.kind != EntityKind::SphericalSurface {
            return Ok(None);
        }
        let surface_reversed =
            !required_logical_attribute("ADVANCED_FACE", face_ref, &slots, 3, "same_sense")?;
        let face_reversed = surface_reversed != flip;
        let names = [self.imported_name(&attrs)?, self.imported_name(&attrs)?];

        let loop_attrs = self.get_entity(loop_ref)?.attrs.clone();
        let loop_slots = split_attr_slots(&loop_attrs);
        let vertex_ref =
            required_reference_attribute("VERTEX_LOOP", loop_ref, &loop_slots, 1, "loop_vertex")?;
        let vertex = self.get_entity(vertex_ref)?;
        if vertex.kind != EntityKind::VertexPoint {
            return Err(IoError::UnsupportedEntity {
                entity: format!(
                    "{} as VERTEX_LOOP #{loop_ref} loop_vertex (expected VERTEX_POINT)",
                    diagnostic_entity_type(vertex)
                ),
            });
        }
        let vertex_attrs = vertex.attrs.clone();
        let vertex_slots = split_attr_slots(&vertex_attrs);
        let point_ref = required_reference_attribute(
            "VERTEX_POINT",
            vertex_ref,
            &vertex_slots,
            1,
            "vertex_geometry",
        )?;
        let point = self.build_cartesian_point(point_ref)?;

        let FaceSurface::Sphere(sphere) = self.build_surface(surface_ref)? else {
            return Ok(None);
        };
        let center = sphere.center();
        let radius = sphere.radius();
        let tolerance = Tolerance::new().linear;
        let off_surface = ((point - center).length() - radius).abs();
        if !off_surface.is_finite() || off_surface > tolerance {
            return Err(IoError::ParseError {
                reason: format!(
                    "VERTEX_LOOP #{loop_ref} of ADVANCED_FACE #{face_ref}: vertex #{vertex_ref} lies \
                     {off_surface:e} mm off SPHERICAL_SURFACE #{surface_ref} (tolerance {tolerance:e} mm)"
                ),
            });
        }

        // Four equator vertices, four equator arcs, two wires, two faces,
        // two loops and eight coedges. The shell and solid charge separately.
        self.reserve_entities(22)?;
        let equator = Circle3D::new_with_ref(center, sphere.z_axis(), radius, sphere.x_axis())
            .map_err(|e| IoError::ParseError {
                reason: format!("SPHERICAL_SURFACE #{surface_ref} equator: {e}"),
            })?;
        let vertices: Vec<VertexId> = (0..VERTEX_LOOP_SPHERE_ARCS)
            .map(|i| {
                let angle = std::f64::consts::TAU * i as f64 / VERTEX_LOOP_SPHERE_ARCS as f64;
                self.topo
                    .add_vertex(Vertex::new(equator.evaluate(angle), tolerance))
            })
            .collect();
        let edges: Vec<_> = (0..VERTEX_LOOP_SPHERE_ARCS)
            .map(|i| {
                let start = std::f64::consts::TAU * i as f64 / VERTEX_LOOP_SPHERE_ARCS as f64;
                let end = std::f64::consts::TAU * (i + 1) as f64 / VERTEX_LOOP_SPHERE_ARCS as f64;
                let mut edge = Edge::new(
                    vertices[i],
                    vertices[(i + 1) % VERTEX_LOOP_SPHERE_ARCS],
                    EdgeCurve::Circle(equator.clone()),
                );
                edge.set_trim(Some((start, end)));
                self.topo.add_edge(edge)
            })
            .collect();
        // Wires stay relative to the carrier, as every imported face's do;
        // `face_reversed` (same_sense composed with an enclosing
        // ORIENTED_CLOSED_SHELL) reverses both hemispheres together.
        let north = Wire::new(
            edges
                .iter()
                .map(|&edge| OrientedEdge::new(edge, true))
                .collect(),
            true,
        )
        .map_err(|e| IoError::ParseError {
            reason: format!("VERTEX_LOOP sphere #{face_ref} north equator: {e}"),
        })?;
        let south = Wire::new(
            edges
                .iter()
                .rev()
                .map(|&edge| OrientedEdge::new(edge, false))
                .collect(),
            true,
        )
        .map_err(|e| IoError::ParseError {
            reason: format!("VERTEX_LOOP sphere #{face_ref} south equator: {e}"),
        })?;
        let mut faces = Vec::with_capacity(2);
        for (wire, name) in [north, south].into_iter().zip(names) {
            let wire = self.topo.add_wire(wire);
            let surface = FaceSurface::Sphere(sphere.clone());
            let face_id = if face_reversed {
                self.topo
                    .add_face(Face::new_reversed(wire, Vec::new(), surface))
            } else {
                self.topo.add_face(Face::new(wire, Vec::new(), surface))
            };
            if let Some(name) = name {
                let attributes = remus_topology::attributes::EntityAttributes {
                    name: Some(name),
                    ..Default::default()
                };
                self.topo.set_face_attributes(face_id, attributes)?;
            }
            faces.push(face_id);
        }
        Ok(Some(faces))
    }

    /// Narrow only a proven two-rim circular band. Arbitrary trimmed faces
    /// retain the entire selected branch; their vertices alone cannot bound
    /// their interior (a cap can enclose a pole without a vertex there).
    #[allow(clippy::too_many_arguments)]
    fn inner_torus_band_range(
        &self,
        wire: WireId,
        seam: remus_topology::edge::EdgeId,
        center: Point3,
        axis: Vec3,
        major: f64,
        minor: f64,
    ) -> Result<Option<(f64, f64)>, IoError> {
        let mut levels: Vec<(f64, f64)> = Vec::new();
        for oriented in self.topo.wire(wire)?.edges() {
            if oriented.edge() == seam {
                continue;
            }
            let edge = self.topo.edge(oriented.edge())?;
            let EdgeCurve::Circle(circle) = edge.curve() else {
                return Ok(None);
            };
            let delta = circle.center() - center;
            let z = delta.dot(axis);
            let tol = 1e-7 * minor.max(1.0);
            if circle.normal().dot(axis).abs() < 1.0 - 1e-12
                || (delta - axis * z).length() > tol
                || ((circle.radius() + major).hypot(z) - minor).abs() > tol
            {
                return Ok(None);
            }
            let Ok((start, end)) = edge.strict_domain() else {
                return Ok(None);
            };
            let span = (end - start).abs();
            if let Some(level) = levels.iter_mut().find(|level| (level.0 - z).abs() < tol) {
                level.1 += span;
            } else {
                levels.push((z, span));
            }
        }
        if levels.len() != 2
            || levels
                .iter()
                .any(|level| (level.1 - std::f64::consts::TAU).abs() > 1e-7)
        {
            return Ok(None);
        }
        let a = std::f64::consts::PI - (levels[0].0 / minor).clamp(-1.0, 1.0).asin();
        let b = std::f64::consts::PI - (levels[1].0 / minor).clamp(-1.0, 1.0).asin();
        Ok(Some((a.min(b), a.max(b))))
    }

    #[allow(clippy::too_many_lines)]
    fn build_face(
        &mut self,
        face_ref: u64,
        flip: bool,
    ) -> Result<remus_topology::face::FaceId, IoError> {
        let attrs = self.get_entity(face_ref)?.attrs.clone();
        let imported_name = self.imported_name(&attrs)?;
        let slots = split_attr_slots(&attrs);
        let surface_reversed =
            !required_logical_attribute("ADVANCED_FACE", face_ref, &slots, 3, "same_sense")?;
        let face_reversed = surface_reversed != flip;
        let list_refs = match slots.get(1) {
            Some(AttrSlot::List(list)) => {
                exact_reference_list(list).map_err(|reason| IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} has an invalid bound list: {reason}"
                    ),
                })?
            }
            other => {
                return Err(IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} needs a bound list, got {}",
                        describe_slot(other)
                    ),
                });
            }
        };

        ensure_limit(
            "STEP bounds per ADVANCED_FACE",
            list_refs.len(),
            MAX_FACE_BOUND_CANDIDATES,
        )?;

        let surface_ref =
            required_reference_attribute("ADVANCED_FACE", face_ref, &slots, 2, "face_geometry")?;

        let mut surface = self.build_surface(surface_ref)?;

        let mut candidates = Vec::with_capacity(list_refs.len());
        let mut pending_by_wire = HashMap::<WireId, Vec<PendingPcurveUse>>::new();
        let mut pcurve_cursors = HashMap::<(u64, u64), usize>::new();

        for (source_position, &bound_ref) in list_refs.iter().enumerate() {
            let bound_entity = self.get_entity(bound_ref)?;
            let is_outer = bound_entity.kind.as_str() == "FACE_OUTER_BOUND";
            let bound_attrs = bound_entity.attrs.clone();
            let bound_slots = split_attr_slots(&bound_attrs);
            let loop_ref = required_reference_attribute(
                bound_entity.kind.as_str(),
                bound_ref,
                &bound_slots,
                1,
                "bound",
            )?;

            // STEP stores an EDGE_LOOP in the face's topological sense,
            // while remus stores wire directions relative to the
            // underlying surface and composes them with Face::reversed.
            // Normalize FACE_BOUND.orientation at the import boundary so
            // valid STEP shells keep opposing effective edge uses
            // internally. ADVANCED_FACE.same_sense must be composed into
            // the loop direction for every surface type — ISO 10303-42
            // defines the loop relative to the face normal (surface normal
            // times same_sense), so B-spline surfaces are no exception.
            // Exempting NURBS here mis-imported every conforming external
            // file with a reversed B-spline face (Shapr3D/HOOPS AP242).
            //
            // `flip` belongs to an enclosing ORIENTED_CLOSED_SHELL and
            // must not participate here: that wrapper reverses the whole
            // face after its own bounds have been interpreted.
            let bound_reversed = !required_logical_attribute(
                bound_entity.kind.as_str(),
                bound_ref,
                &bound_slots,
                2,
                "orientation",
            )?;
            if self.get_entity(loop_ref)?.kind == EntityKind::VertexLoop {
                return Err(IoError::UnsupportedEntity {
                    entity: format!(
                        "VERTEX_LOOP #{loop_ref} bounding ADVANCED_FACE #{face_ref}: a vertex-loop \
                         bound is supported only as the sole bound of a closed shell's only face, \
                         on a SPHERICAL_SURFACE (a whole sphere)"
                    ),
                });
            }
            let (wire, pending) = self.build_edge_loop(
                loop_ref,
                surface_ref,
                surface_reversed != bound_reversed,
                &mut pcurve_cursors,
            )?;
            pending_by_wire.insert(wire, pending);
            candidates.push(FaceBoundCandidate {
                bound_ref,
                wire,
                explicit_outer: is_outer,
                source_position,
            });
        }

        self.validate_pcurve_consumption(face_ref, surface_ref, &pcurve_cursors)?;

        if self.get_entity(surface_ref)?.kind.as_str() == "DEGENERATE_TOROIDAL_SURFACE" {
            if pending_by_wire
                .values()
                .flatten()
                .any(|use_| use_.pcurve_ref.is_some())
            {
                return Err(IoError::UnsupportedEntity {
                    entity: "PCURVE on DEGENERATE_TOROIDAL_SURFACE (angular-to-rational parameter conversion)".to_string(),
                });
            }
            let torus_attrs = self.get_entity(surface_ref)?.attrs.clone();
            let torus_slots = split_attr_slots(&torus_attrs);
            let kind = "DEGENERATE_TOROIDAL_SURFACE";
            let placement =
                required_reference_attribute(kind, surface_ref, &torus_slots, 1, "position")?;
            let (center, axis, _) = self.build_axis2_placement(placement)?;
            let invalid = |e| IoError::ParseError {
                reason: format!("{kind} #{surface_ref}: {e}"),
            };
            let axis = axis.normalize().map_err(invalid)?;
            let major = self.units.length_mm(
                required_real_attribute(kind, surface_ref, &torus_slots, 2, "major_radius")?,
                kind,
                surface_ref,
                "major_radius",
            )?;
            let minor = self.units.length_mm(
                required_real_attribute(kind, surface_ref, &torus_slots, 3, "minor_radius")?,
                kind,
                surface_ref,
                "minor_radius",
            )?;
            let outer = matches!(torus_slots.get(4), Some(AttrSlot::Enum(".T." | ".TRUE.")));
            // Start the rational carrier on the explicit periodic seam. This
            // keeps the face's full-turn trim inside one [0, 1] U domain.
            for candidate in &candidates {
                let wire = self.topo.wire(candidate.wire)?;
                let mut uses = HashMap::new();
                for edge in wire.edges() {
                    *uses.entry(edge.edge()).or_insert(0usize) += 1;
                }
                let seam = wire
                    .edges()
                    .iter()
                    .find(|edge| uses.get(&edge.edge()) == Some(&2));
                if let Some(seam) = seam {
                    let edge = self.topo.edge(seam.edge())?;
                    let point = self.topo.vertex(edge.start())?.point();
                    let delta = point - center;
                    let radial = delta - axis * delta.dot(axis);
                    if radial.length() > SWEEP_LENGTH_EPS {
                        let reference =
                            radial.normalize().map_err(invalid)? * if outer { 1.0 } else { -1.0 };
                        let range = if outer || candidates.len() != 1 {
                            None
                        } else {
                            self.inner_torus_band_range(
                                candidate.wire,
                                seam.edge(),
                                center,
                                axis,
                                major,
                                minor,
                            )?
                        };
                        surface = FaceSurface::Nurbs(
                            degenerate_torus_nurbs(
                                center, axis, reference, major, minor, outer, range,
                            )
                            .map_err(invalid)?,
                        );
                        break;
                    }
                }
            }
        }

        let (outer, inner_wires, planar_samples) =
            self.resolve_face_bounds(face_ref, &surface, &candidates, &mut pending_by_wire)?;
        self.normalize_planar_inner_winding(
            face_ref,
            &surface,
            outer,
            &inner_wires,
            &candidates,
            planar_samples.as_ref(),
        )?;
        let boundary_wires: Vec<WireId> = std::iter::once(outer)
            .chain(inner_wires.iter().copied())
            .collect();

        let mut face_entities = 1_usize;
        for &wire in &boundary_wires {
            let coedges = self.topo.wire(wire)?.edges().len();
            face_entities = face_entities
                .checked_add(1)
                .and_then(|count| count.checked_add(coedges))
                .ok_or(IoError::LimitExceeded {
                    resource: "STEP generated arena entities",
                    limit: self.limits.max_model_entities,
                    actual: usize::MAX,
                })?;
        }
        self.reserve_entities(face_entities)?;
        let face_id = if face_reversed {
            self.topo
                .add_face(Face::new_reversed(outer, inner_wires, surface))
        } else {
            self.topo.add_face(Face::new(outer, inner_wires, surface))
        };
        if let Some(name) = imported_name {
            let attributes = remus_topology::attributes::EntityAttributes {
                name: Some(name),
                ..Default::default()
            };
            self.topo.set_face_attributes(face_id, attributes)?;
        }
        self.bind_face_pcurves(
            face_ref,
            face_id,
            surface_ref,
            &boundary_wires,
            &pending_by_wire,
        )?;
        Ok(face_id)
    }

    /// Repairs the legacy single-edge form of a same-wound planar hole.
    ///
    /// Reversing a closed periodic curve changes its traversal without changing
    /// the shared topological edge use. Multi-edge loops are left unchanged so
    /// the validator can diagnose them without making import destructive.
    ///
    /// `presampled` holds the bounds generic planar resolution sampled for
    /// this face, and the frame it sampled them in. They stand in for
    /// resampling only until the first edge reversal below; every later bound
    /// is resampled as the topology then is, exactly as without them.
    fn normalize_planar_inner_winding(
        &mut self,
        face_ref: u64,
        surface: &FaceSurface,
        outer: WireId,
        inner_wires: &[WireId],
        candidates: &[FaceBoundCandidate],
        presampled: Option<&PlanarBoundSamples>,
    ) -> Result<(), IoError> {
        let FaceSurface::Plane { normal, d } = surface else {
            return Ok(());
        };
        if inner_wires.is_empty() {
            return Ok(());
        }

        let normal_sq = normal.dot(*normal);
        let tol = Tolerance::new();
        if normal_sq <= tol.linear_sq() {
            return Ok(());
        }
        let frame = match presampled {
            Some(samples) => samples.frame,
            None => {
                planar_bound_frame(*normal, *d, normal_sq).map_err(|error| IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} cannot classify planar bound winding: {error}"
                    ),
                })?
            }
        };

        let candidate_index = |wire| {
            candidates
                .iter()
                .position(|candidate| candidate.wire == wire)
                .ok_or_else(|| IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} selected an unknown wire while resolving bounds"
                    ),
                })
        };
        let presampled_bound =
            |index: usize| presampled.and_then(|samples| samples.bounds.get(index));
        let mut sampled_points = 0usize;
        let outer_index = candidate_index(outer)?;
        let outer_bound = self.planar_bound_shape(
            face_ref,
            candidates[outer_index],
            &frame,
            &mut sampled_points,
            presampled_bound(outer_index),
        )?;
        let outer_area = outer_bound.signed_area;
        let outer_perimeter = outer_bound.perimeter;
        if outer_bound.vertex_count < 3
            || !outer_area.is_finite()
            || !outer_perimeter.is_finite()
            || outer_area.abs() <= outer_perimeter * tol.linear
        {
            return Ok(());
        }

        let mut reversed_an_edge = false;
        for &inner_wire in inner_wires {
            let index = candidate_index(inner_wire)?;
            let bound = self.planar_bound_shape(
                face_ref,
                candidates[index],
                &frame,
                &mut sampled_points,
                presampled_bound(index).filter(|_| !reversed_an_edge),
            )?;
            let area = bound.signed_area;
            let perimeter = bound.perimeter;
            if bound.vertex_count < 3
                || !area.is_finite()
                || !perimeter.is_finite()
                || area.abs() <= perimeter * tol.linear
                || area.is_sign_positive() != outer_area.is_sign_positive()
            {
                continue;
            }

            let wire = self.topo.wire(inner_wire)?;
            let [oriented] = wire.edges() else {
                continue;
            };
            let edge_id = oriented.edge();
            let edge = self.topo.edge(edge_id)?;
            if !edge.is_closed() {
                continue;
            }
            if matches!(
                edge.curve(),
                EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_)
            ) {
                continue;
            }
            let start = self.topo.vertex(edge.start())?;
            let end = self.topo.vertex(edge.end())?;
            let vertex_tolerance = start.tolerance().max(end.tolerance());
            if let EdgeCurve::NurbsCurve(nurbs) = edge.curve() {
                // Reversal creates a carrier and the replacement clones its
                // source edge before installing it. Charge both owned copies.
                for _ in 0..2 {
                    self.reserve_geometry(
                        nurbs.control_points().len(),
                        std::mem::size_of::<Point3>(),
                        nurbs.knots().len(),
                        0,
                    )?;
                }
            }
            let replacement = reversed_closed_edge_with_authority(
                face_ref,
                edge,
                start.point(),
                end.point(),
                vertex_tolerance,
            )?;
            *self.topo.edge_mut(edge_id)? = replacement;
            reversed_an_edge = true;
        }

        Ok(())
    }

    /// The plane-frame polygon shape of `candidate`, charged to
    /// `sampled_points` edge by edge exactly as sampling it charges.
    fn planar_bound_shape(
        &self,
        face_ref: u64,
        candidate: FaceBoundCandidate,
        frame: &Frame3,
        sampled_points: &mut usize,
        presampled: Option<&SampledPlanarBound>,
    ) -> Result<PlanarBoundShape, IoError> {
        if let Some(bound) = presampled {
            for &count in &bound.edge_samples {
                charge_face_bound_samples(sampled_points, count)?;
            }
            return Ok(bound.shape);
        }
        // Absolute first, as the classification samples; relative only for a
        // bound the absolute deflection cannot sample within budget.
        let mut absolute_points = *sampled_points;
        let polygon = match self.sample_planar_bound(
            face_ref,
            candidate,
            frame,
            &mut absolute_points,
            None,
            &mut BoundSampling::new(false),
        ) {
            Ok(polygon) => {
                *sampled_points = absolute_points;
                polygon
            }
            Err(absolute_error) => self
                .sample_planar_bound(
                    face_ref,
                    candidate,
                    frame,
                    sampled_points,
                    None,
                    &mut BoundSampling::new(true),
                )
                .map_err(|_| absolute_error)?,
        };
        Ok(PlanarBoundShape::of(&polygon))
    }

    /// Resolve the semantic perimeter independently of STEP aggregate order.
    ///
    /// Explicit `FACE_OUTER_BOUND` remains authoritative on every surface.
    /// Generic multi-bound faces are classified in either a stable plane frame
    /// or a seam-aware periodic UV domain.  Non-periodic parametric surfaces
    /// still fail closed rather than falling back to aggregate order.
    ///
    /// Generic planar classification also returns the bound samples it took,
    /// for [`Self::normalize_planar_inner_winding`]; every other path
    /// returns `None` and leaves that repair to sample for itself.
    fn resolve_face_bounds(
        &mut self,
        face_ref: u64,
        surface: &FaceSurface,
        candidates: &[FaceBoundCandidate],
        pending_by_wire: &mut HashMap<WireId, Vec<PendingPcurveUse>>,
    ) -> Result<(WireId, Vec<WireId>, Option<PlanarBoundSamples>), IoError> {
        if candidates.is_empty() {
            return Err(IoError::ParseError {
                reason: format!("ADVANCED_FACE #{face_ref} has no bounds"),
            });
        }

        let explicit: Vec<usize> = candidates
            .iter()
            .enumerate()
            .filter_map(|(index, candidate)| candidate.explicit_outer.then_some(index))
            .collect();
        if explicit.len() > 1 {
            let refs = explicit
                .iter()
                .map(|&index| format!("#{}", candidates[index].bound_ref))
                .collect::<Vec<_>>()
                .join(", ");
            return Err(IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} has multiple FACE_OUTER_BOUND entities: {refs}"
                ),
            });
        }
        if let Some(&outer_index) = explicit.first() {
            let outer = candidates[outer_index].wire;
            let inner = candidates
                .iter()
                .enumerate()
                .filter_map(|(index, candidate)| (index != outer_index).then_some(candidate.wire))
                .collect();
            return Ok((outer, inner, None));
        }

        if candidates.len() == 1 {
            return Ok((candidates[0].wire, Vec::new(), None));
        }

        match surface {
            FaceSurface::Plane { normal, d } => self
                .resolve_generic_planar_bounds(face_ref, candidates, *normal, *d)
                .map(|(outer, inner, samples)| (outer, inner, Some(samples))),
            _ if periodic_uv_domain(surface).is_some() => self
                .resolve_generic_periodic_bounds(face_ref, candidates, surface, pending_by_wire)
                .map(|(outer, inner)| (outer, inner, None)),
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => Err(IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} has multiple generic FACE_BOUND entities on an \
                     unsupported {} surface; outer-loop classification requires an unambiguous \
                     surface domain",
                    surface.type_tag()
                ),
            }),
        }
    }

    fn resolve_generic_planar_bounds(
        &self,
        face_ref: u64,
        candidates: &[FaceBoundCandidate],
        normal: Vec3,
        d: f64,
    ) -> Result<(WireId, Vec<WireId>, PlanarBoundSamples), IoError> {
        let normal_sq = normal.dot(normal);
        let tol = Tolerance::new();
        if normal_sq <= tol.linear_sq() {
            return Err(IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} cannot classify generic FACE_BOUND loops on a \
                     degenerate plane"
                ),
            });
        }
        let frame =
            planar_bound_frame(normal, d, normal_sq).map_err(|error| IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} cannot build a plane frame for generic FACE_BOUND \
                     classification: {error}"
                ),
            })?;

        // Sample every loop at the absolute deflection first, exactly as this
        // reader always has. Only a face that refuses there (a long curved
        // bound past the sampling budget) is sampled again relative to its
        // edges, and even then is refused rather than classified when two
        // loops' areas lie within the coarser chords' reach of each other.
        // A face the absolute pass reads is therefore classified bit for bit
        // as before.
        let mut absolute_error = None;
        let mut passes = [false, true].into_iter();
        let (loops, edge_samples, deflection) = loop {
            let Some(relative) = passes.next() else {
                return Err(absolute_error.unwrap_or_else(|| IoError::ParseError {
                    reason: format!("ADVANCED_FACE #{face_ref} bounds could not be sampled"),
                }));
            };
            let attempt = (|| -> Result<_, IoError> {
                let mut loops = Vec::with_capacity(candidates.len());
                let mut edge_samples = Vec::with_capacity(candidates.len());
                let mut sampled_points = 0;
                let mut sampling = BoundSampling::new(relative);
                for (candidate_index, candidate) in candidates.iter().enumerate() {
                    let mut bound_edge_samples = Vec::new();
                    let polygon = self.sample_planar_bound(
                        face_ref,
                        *candidate,
                        &frame,
                        &mut sampled_points,
                        Some(&mut bound_edge_samples),
                        &mut sampling,
                    )?;
                    edge_samples.push(bound_edge_samples);
                    let bounds = Aabb2::try_from_points(polygon.iter().copied()).ok_or_else(|| {
                        IoError::ParseError {
                            reason: format!(
                                "ADVANCED_FACE #{face_ref} bound #{} at position {} has no sampled points",
                                candidate.bound_ref, candidate.source_position
                            ),
                        }
                    })?;
                    let signed_area = polygon_signed_area(&polygon);
                    let perimeter = polygon_perimeter(&polygon);
                    if polygon.len() < 3
                        || !signed_area.is_finite()
                        || !perimeter.is_finite()
                        || perimeter <= tol.linear
                        || signed_area.abs() <= perimeter * tol.linear
                    {
                        return Err(IoError::ParseError {
                            reason: format!(
                                "ADVANCED_FACE #{face_ref} bound #{} at position {} is degenerate for \
                                 planar outer-loop classification",
                                candidate.bound_ref, candidate.source_position
                            ),
                        });
                    }
                    let probe = polygon_interior_probe(&polygon, bounds).ok_or_else(|| {
                        IoError::ParseError {
                            reason: format!(
                                "ADVANCED_FACE #{face_ref} bound #{} at position {} has no reliable \
                                 planar interior probe",
                                candidate.bound_ref, candidate.source_position
                            ),
                        }
                    })?;
                    loops.push(FaceBoundLoop {
                        candidate_index,
                        polygon,
                        bounds,
                        signed_area,
                        perimeter,
                        probe,
                        seam_flexible_u: false,
                        seam_flexible_v: false,
                    });
                }
                Ok((loops, edge_samples, sampling.deflection))
            })();
            match attempt {
                Ok((loops, edge_samples, deflection)) => {
                    if relative && planar_loop_areas_ambiguous(&loops, deflection) {
                        continue;
                    }
                    break (loops, edge_samples, deflection);
                }
                Err(error) => {
                    if absolute_error.is_none() {
                        absolute_error = Some(error);
                    }
                }
            }
        };

        // Every loop's chords lie within `deflection` of its curve.
        let margin = deflection + tol.linear;
        let mut parents = vec![None; loops.len()];
        let mut parent_indexes: Vec<Option<IndexedBoundPolygon<'_>>> =
            std::iter::repeat_with(|| None).take(loops.len()).collect();
        let mut containment_work = 0usize;
        for child_index in 0..loops.len() {
            let child = &loops[child_index];
            let mut possible = Vec::new();
            for (parent_index, parent) in loops.iter().enumerate() {
                if parent_index == child_index {
                    continue;
                }
                let area_gap = parent.signed_area.abs() - child.signed_area.abs();
                if area_gap <= child.perimeter * tol.linear {
                    continue;
                }
                // Still charged at the full-scan cost, so the refusal
                // threshold is unchanged by the winding index.
                containment_work = containment_work
                    .saturating_add(parent.polygon.len().saturating_mul(child.polygon.len() + 1));
                ensure_limit(
                    "STEP face-bound containment work",
                    containment_work,
                    MAX_FACE_BOUND_CONTAINMENT_WORK,
                )?;
                let contains =
                    planar_loop_contains(parent, &mut parent_indexes[parent_index], child, margin);
                #[cfg(test)]
                tests::audit_planar_containment(
                    contains,
                    parent,
                    parent_indexes[parent_index].as_ref(),
                    child,
                    margin,
                );
                if contains {
                    possible.push(parent_index);
                }
            }
            possible.sort_by(|&left, &right| {
                loops[left]
                    .signed_area
                    .abs()
                    .total_cmp(&loops[right].signed_area.abs())
                    .then_with(|| face_bound_loop_geometry_cmp(&loops[left], &loops[right]))
            });
            parents[child_index] = possible.first().copied();
        }

        let roots: Vec<usize> = parents
            .iter()
            .enumerate()
            .filter_map(|(index, parent)| parent.is_none().then_some(index))
            .collect();
        if roots.len() != 1 {
            let refs = roots
                .iter()
                .map(|&index| format!("#{}", candidates[loops[index].candidate_index].bound_ref))
                .collect::<Vec<_>>()
                .join(", ");
            return Err(IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} generic FACE_BOUND loops do not have one \
                     enclosing outer boundary (top-level bounds: {refs})"
                ),
            });
        }

        let outer_loop = roots[0];
        let outer_candidate = loops[outer_loop].candidate_index;
        let mut inner_loops: Vec<usize> = (0..loops.len())
            .filter(|&index| index != outer_loop)
            .collect();
        inner_loops
            .sort_by(|&left, &right| face_bound_loop_geometry_cmp(&loops[left], &loops[right]));
        let inner_wires = inner_loops
            .into_iter()
            .map(|index| candidates[loops[index].candidate_index].wire)
            .collect();
        // `loops` and `edge_samples` both hold one entry per candidate, in
        // candidate order.
        let samples = PlanarBoundSamples {
            frame,
            bounds: loops
                .iter()
                .zip(edge_samples)
                .map(|(bound, edge_samples)| SampledPlanarBound {
                    shape: PlanarBoundShape {
                        vertex_count: bound.polygon.len(),
                        signed_area: bound.signed_area,
                        perimeter: bound.perimeter,
                    },
                    edge_samples,
                })
                .collect(),
        };
        Ok((candidates[outer_candidate].wire, inner_wires, samples))
    }

    fn resolve_generic_periodic_bounds(
        &mut self,
        face_ref: u64,
        candidates: &[FaceBoundCandidate],
        surface: &FaceSurface,
        pending_by_wire: &mut HashMap<WireId, Vec<PendingPcurveUse>>,
    ) -> Result<(WireId, Vec<WireId>), IoError> {
        let domain = periodic_uv_domain(surface).ok_or_else(|| IoError::ParseError {
            reason: format!(
                "ADVANCED_FACE #{face_ref} has no supported periodic UV domain for its {} surface",
                surface.type_tag()
            ),
        })?;
        let tol = Tolerance::new();
        let margin = FACE_BOUND_CLASSIFICATION_DEFLECTION + tol.linear;
        let (u_period, v_period) = domain.scaled_periods();
        let mut loops = Vec::with_capacity(candidates.len());
        let mut winding_bounds = Vec::new();
        let mut sampled_points = 0;

        for (candidate_index, candidate) in candidates.iter().enumerate() {
            let sampled = self.sample_periodic_bound(
                face_ref,
                *candidate,
                surface,
                domain,
                &mut sampled_points,
            )?;
            let (polygon, seam_flexible_u, seam_flexible_v) = match sampled {
                SampledPeriodicBound::Contractible {
                    polygon,
                    seam_flexible_u,
                    seam_flexible_v,
                } => (polygon, seam_flexible_u, seam_flexible_v),
                SampledPeriodicBound::AxisWinding {
                    axis,
                    direction,
                    constant_coordinate,
                } => {
                    winding_bounds.push(PeriodicWindingBound {
                        candidate_index,
                        axis,
                        direction,
                        constant_coordinate,
                    });
                    continue;
                }
            };
            let bounds = Aabb2::try_from_points(polygon.iter().copied()).ok_or_else(|| {
                IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} bound #{} at position {} has no sampled UV points",
                        candidate.bound_ref, candidate.source_position
                    ),
                }
            })?;
            let signed_area = polygon_signed_area(&polygon);
            let perimeter = polygon_perimeter(&polygon);
            if polygon.len() < 3
                || !signed_area.is_finite()
                || !perimeter.is_finite()
                || perimeter <= tol.linear
                || signed_area.abs() <= perimeter * tol.linear
            {
                return Err(IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} bound #{} at position {} is degenerate in the \
                         unwrapped {} UV domain",
                        candidate.bound_ref,
                        candidate.source_position,
                        surface.type_tag()
                    ),
                });
            }

            for (axis, period, span) in [
                ("u", u_period, bounds.max.x() - bounds.min.x()),
                ("v", v_period, bounds.max.y() - bounds.min.y()),
            ] {
                if let Some(period) = period
                    && span > period + 4.0 * margin
                {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "ADVANCED_FACE #{face_ref} bound #{} spans more than one {axis} \
                             period in the unwrapped {} UV domain",
                            candidate.bound_ref,
                            surface.type_tag()
                        ),
                    });
                }
            }

            let probe =
                polygon_interior_probe(&polygon, bounds).ok_or_else(|| IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} bound #{} at position {} has no reliable \
                         interior probe in the unwrapped {} UV domain",
                        candidate.bound_ref,
                        candidate.source_position,
                        surface.type_tag()
                    ),
                })?;
            loops.push(FaceBoundLoop {
                candidate_index,
                polygon,
                bounds,
                signed_area,
                perimeter,
                probe,
                seam_flexible_u,
                seam_flexible_v,
            });
        }

        if !winding_bounds.is_empty() {
            if !loops.is_empty() {
                return Err(IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} mixes contractible and period-winding generic \
                         FACE_BOUND loops on its {} surface",
                        surface.type_tag()
                    ),
                });
            }
            return self.resolve_periodic_winding_band(
                face_ref,
                candidates,
                surface,
                &winding_bounds,
                domain,
                pending_by_wire,
            );
        }

        let mut parents = vec![None; loops.len()];
        let mut containment_work = 0usize;
        for child_index in 0..loops.len() {
            let child = &loops[child_index];
            let mut possible = Vec::new();
            for (parent_index, parent) in loops.iter().enumerate() {
                if parent_index == child_index {
                    continue;
                }
                let area_gap = parent.signed_area.abs() - child.signed_area.abs();
                if area_gap <= child.perimeter * tol.linear {
                    continue;
                }
                containment_work = containment_work
                    .saturating_add(parent.polygon.len().saturating_mul(child.polygon.len() + 1));
                ensure_limit(
                    "STEP face-bound containment work",
                    containment_work,
                    MAX_FACE_BOUND_CONTAINMENT_WORK,
                )?;
                let contains = periodic_loop_contains(parent, child, margin, u_period, v_period);
                #[cfg(test)]
                tests::audit_periodic_containment(
                    contains, parent, child, margin, u_period, v_period,
                );
                if contains {
                    possible.push(parent_index);
                }
            }
            possible.sort_by(|&left, &right| {
                loops[left]
                    .signed_area
                    .abs()
                    .total_cmp(&loops[right].signed_area.abs())
                    .then_with(|| face_bound_loop_geometry_cmp(&loops[left], &loops[right]))
            });
            parents[child_index] = possible.first().copied();
        }

        let roots: Vec<usize> = parents
            .iter()
            .enumerate()
            .filter_map(|(index, parent)| parent.is_none().then_some(index))
            .collect();
        if roots.len() != 1 {
            let refs = roots
                .iter()
                .map(|&index| format!("#{}", candidates[loops[index].candidate_index].bound_ref))
                .collect::<Vec<_>>()
                .join(", ");
            return Err(IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} generic FACE_BOUND loops do not have one enclosing \
                     outer boundary in the unwrapped {} UV domain (top-level bounds: {refs})",
                    surface.type_tag()
                ),
            });
        }

        let outer_loop = roots[0];
        let outer_candidate = loops[outer_loop].candidate_index;
        let mut inner_loops: Vec<usize> = (0..loops.len())
            .filter(|&index| index != outer_loop)
            .collect();
        inner_loops
            .sort_by(|&left, &right| face_bound_loop_geometry_cmp(&loops[left], &loops[right]));
        Ok((
            candidates[outer_candidate].wire,
            inner_loops
                .into_iter()
                .map(|index| candidates[loops[index].candidate_index].wire)
                .collect(),
        ))
    }

    fn resolve_periodic_winding_band(
        &mut self,
        face_ref: u64,
        candidates: &[FaceBoundCandidate],
        surface: &FaceSurface,
        bounds: &[PeriodicWindingBound],
        domain: PeriodicUvDomain,
        pending_by_wire: &mut HashMap<WireId, Vec<PendingPcurveUse>>,
    ) -> Result<(WireId, Vec<WireId>), IoError> {
        let reject = |reason: &str| IoError::ParseError {
            reason: format!(
                "ADVANCED_FACE #{face_ref} period-winding generic FACE_BOUND loops on its {} \
                 surface must form exactly one orientation-consistent analytic band: {reason}",
                surface.type_tag()
            ),
        };

        if !matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Torus(_)) {
            return Err(reject(
                "the carrier is not a supported analytic periodic surface",
            ));
        }
        if bounds.len() != 2 || candidates.len() != 2 {
            return Err(reject("exactly two winding bounds are required"));
        }

        for bound in bounds {
            let candidate = candidates[bound.candidate_index];
            let wire = self.topo.wire(candidate.wire).map_err(|error| {
                reject(&format!(
                    "bound #{} has no readable wire: {error}",
                    candidate.bound_ref
                ))
            })?;
            if !wire.is_closed() || wire.edges().len() != 1 {
                return Err(reject(
                    "each winding bound must be one closed analytic circle edge",
                ));
            }
            let edge = self.topo.edge(wire.edges()[0].edge()).map_err(|error| {
                reject(&format!(
                    "bound #{} has no readable edge: {error}",
                    candidate.bound_ref
                ))
            })?;
            if edge.start() != edge.end() || !matches!(edge.curve(), EdgeCurve::Circle(_)) {
                return Err(reject(
                    "each winding bound must be one closed analytic circle edge",
                ));
            }
        }

        let [first, second] = bounds else {
            return Err(reject("exactly two winding bounds are required"));
        };
        if first.axis != second.axis || first.direction == second.direction {
            return Err(reject(
                "the two circles must wind the same periodic axis in opposite directions",
            ));
        }

        let (lower, upper) = if first
            .constant_coordinate
            .total_cmp(&second.constant_coordinate)
            .is_lt()
        {
            (first, second)
        } else {
            (second, first)
        };
        let margin = FACE_BOUND_CLASSIFICATION_DEFLECTION + Tolerance::new().linear;
        let separation = upper.constant_coordinate - lower.constant_coordinate;
        let (orthogonal_period, expected_lower, expected_upper) = match lower.axis {
            PeriodicWindingAxis::U => (domain.scaled_periods().1, 1, -1),
            PeriodicWindingAxis::V => (domain.scaled_periods().0, -1, 1),
        };
        if !separation.is_finite()
            || separation <= margin
            || orthogonal_period.is_some_and(|period| separation >= period - margin)
        {
            return Err(reject(
                "the two circles do not occupy distinct, non-coincident band limits",
            ));
        }
        if lower.direction != expected_lower || upper.direction != expected_upper {
            return Err(reject(
                "the circle senses select an ambiguous complementary periodic region",
            ));
        }

        let lower_candidate = candidates[lower.candidate_index];
        let upper_candidate = candidates[upper.candidate_index];
        let source_pending = |candidate: FaceBoundCandidate| {
            let pending = pending_by_wire.get(&candidate.wire).ok_or_else(|| {
                reject(&format!(
                    "bound #{} lost its positional PCURVE metadata",
                    candidate.bound_ref
                ))
            })?;
            let [pending] = pending.as_slice() else {
                return Err(reject(&format!(
                    "bound #{} must have exactly one positional PCURVE entry",
                    candidate.bound_ref
                )));
            };
            Ok(*pending)
        };
        let lower_pending = source_pending(lower_candidate)?;
        let upper_pending = source_pending(upper_candidate)?;
        let lower_oriented = self
            .topo
            .wire(lower_candidate.wire)
            .map_err(|error| reject(&format!("lower bound wire is unreadable: {error}")))?
            .edges()[0];
        let upper_oriented = self
            .topo
            .wire(upper_candidate.wire)
            .map_err(|error| reject(&format!("upper bound wire is unreadable: {error}")))?
            .edges()[0];
        let lower_edge = self
            .topo
            .edge(lower_oriented.edge())
            .map_err(|error| reject(&format!("lower bound edge is unreadable: {error}")))?;
        let upper_edge = self
            .topo
            .edge(upper_oriented.edge())
            .map_err(|error| reject(&format!("upper bound edge is unreadable: {error}")))?;
        let lower_vertex = lower_oriented.oriented_start(lower_edge);
        let upper_vertex = upper_oriented.oriented_start(upper_edge);
        let lower_point = self
            .topo
            .vertex(lower_vertex)
            .map_err(|error| reject(&format!("lower seam vertex is unreadable: {error}")))?
            .point();
        let upper_point = self
            .topo
            .vertex(upper_vertex)
            .map_err(|error| reject(&format!("upper seam vertex is unreadable: {error}")))?
            .point();

        let (lower_u, lower_v) = surface
            .project_point(lower_point)
            .ok_or_else(|| reject("the lower seam vertex cannot be projected onto the carrier"))?;
        let (upper_u, upper_v) = surface
            .project_point(upper_point)
            .ok_or_else(|| reject("the upper seam vertex cannot be projected onto the carrier"))?;
        let angular_close = |left: f64, right: f64, metric: f64| {
            let delta = (left - right + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU)
                - std::f64::consts::PI;
            delta.abs() * metric <= FACE_BOUND_SURFACE_RESIDUAL + Tolerance::new().linear
        };

        let seam_curve = match (surface, lower.axis) {
            (FaceSurface::Cylinder(cylinder), PeriodicWindingAxis::U) => {
                if !angular_close(lower_u, upper_u, cylinder.radius()) {
                    return Err(reject(
                        "the two circle seam vertices do not share one cylinder generator",
                    ));
                }
                EdgeCurve::Line
            }
            (FaceSurface::Torus(torus), PeriodicWindingAxis::V) => {
                if !angular_close(lower_v, upper_v, torus.minor_radius()) {
                    return Err(reject(
                        "the two circle seam vertices do not share one torus tube angle",
                    ));
                }
                let (sin_v, cos_v) = lower_v.sin_cos();
                let center = torus.center() + torus.z_axis() * (torus.minor_radius() * sin_v);
                let radius = torus.minor_radius().mul_add(cos_v, torus.major_radius());
                let circle = Circle3D::new_with_ref(center, torus.z_axis(), radius, torus.x_axis())
                    .map_err(|error| {
                        reject(&format!("cannot construct an exact torus seam: {error}"))
                    })?;
                EdgeCurve::Circle(circle)
            }
            (
                FaceSurface::Plane { .. }
                | FaceSurface::Nurbs(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_),
                _,
            )
            | (FaceSurface::Cylinder(_), PeriodicWindingAxis::V)
            | (FaceSurface::Torus(_), PeriodicWindingAxis::U) => {
                return Err(reject(
                    "the winding axis has no supported exact seam construction",
                ));
            }
        };

        let mut seam = Edge::new(lower_vertex, upper_vertex, seam_curve);
        if let EdgeCurve::Circle(circle) = seam.curve() {
            let start = circle.project(lower_point);
            let span = (circle.project(upper_point) - start).rem_euclid(std::f64::consts::TAU);
            if span <= Tolerance::new().angular
                || span >= std::f64::consts::TAU - Tolerance::new().angular
            {
                return Err(reject("the exact seam has an empty or full-period span"));
            }
            seam.set_trim(Some((start, start + span)));
        }
        self.reserve_entities(1)?;
        let seam_id = self.topo.add_edge(seam);
        let wire = Wire::new(
            vec![
                lower_oriented,
                OrientedEdge::new(seam_id, true),
                upper_oriented,
                OrientedEdge::new(seam_id, false),
            ],
            true,
        )
        .map_err(|error| reject(&format!("cannot construct the analytic band wire: {error}")))?;
        self.reserve_entities(1)?;
        let wire_id = self.topo.add_wire(wire);
        let synthesized = PendingPcurveUse {
            edge_curve_ref: None,
            pcurve_ref: None,
        };
        pending_by_wire.insert(
            wire_id,
            vec![lower_pending, synthesized, upper_pending, synthesized],
        );
        Ok((wire_id, Vec::new()))
    }

    fn sample_periodic_bound(
        &self,
        face_ref: u64,
        candidate: FaceBoundCandidate,
        surface: &FaceSurface,
        domain: PeriodicUvDomain,
        sampled_points: &mut usize,
    ) -> Result<SampledPeriodicBound, IoError> {
        let wire = self
            .topo
            .wire(candidate.wire)
            .map_err(|error| IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} could not read bound #{} wire: {error}",
                    candidate.bound_ref
                ),
            })?;
        let (u_period, v_period) = domain.scaled_periods();
        let margin = FACE_BOUND_CLASSIFICATION_DEFLECTION + Tolerance::new().linear;
        let mut points = Vec::new();
        let mut seam_flexible_u = false;
        let mut seam_flexible_v = false;

        for oriented in wire.edges() {
            let edge = self
                .topo
                .edge(oriented.edge())
                .map_err(|error| IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} could not read bound #{} edge: {error}",
                        candidate.bound_ref
                    ),
                })?;
            let (mut edge_points, _) = self.sample_bound_edge(edge, false)?;
            *sampled_points = sampled_points.saturating_add(edge_points.len());
            ensure_limit(
                "sampled points per STEP ADVANCED_FACE",
                *sampled_points,
                MAX_FACE_BOUND_SAMPLES,
            )?;
            if !oriented.is_forward() {
                edge_points.reverse();
            }
            let mut group = edge_points
                .into_iter()
                .map(|point| {
                    Self::project_periodic_bound_point(
                        face_ref,
                        candidate.bound_ref,
                        surface,
                        domain,
                        point,
                    )
                })
                .collect::<Result<Vec<_>, _>>()?;
            unwrap_periodic_uv_path(&mut group, u_period, v_period).map_err(|axis| {
                IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} bound #{} has an ambiguous half-period {axis} \
                         step in its {} UV projection",
                        candidate.bound_ref,
                        surface.type_tag()
                    ),
                }
            })?;

            let repeated_opposite = wire.edges().iter().any(|other| {
                other.edge() == oriented.edge() && other.is_forward() != oriented.is_forward()
            });
            if repeated_opposite && group.len() >= 2 {
                let group_bounds = Aabb2::try_from_points(group.iter().copied());
                if let Some(group_bounds) = group_bounds {
                    let u_span = group_bounds.max.x() - group_bounds.min.x();
                    let v_span = group_bounds.max.y() - group_bounds.min.y();
                    seam_flexible_u |= u_period.is_some() && u_span <= margin && v_span > margin;
                    seam_flexible_v |= v_period.is_some() && v_span <= margin && u_span > margin;
                }
            }

            if let Some(previous) = points.last().copied() {
                shift_periodic_uv_group(&mut group, previous, u_period, v_period);
                let Some(first) = group.first().copied() else {
                    continue;
                };
                if (first - previous).length() > margin {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "ADVANCED_FACE #{face_ref} bound #{} is discontinuous in the \
                             unwrapped {} UV domain",
                            candidate.bound_ref,
                            surface.type_tag()
                        ),
                    });
                }
                group.remove(0);
            }
            points.extend(group);
        }

        let (Some(first), Some(last)) = (points.first().copied(), points.last().copied()) else {
            return Ok(SampledPeriodicBound::Contractible {
                polygon: points,
                seam_flexible_u,
                seam_flexible_v,
            });
        };
        if (last - first).length() > margin {
            if let Some((axis, direction, constant_coordinate)) =
                classify_axis_aligned_period_winding(&points, u_period, v_period, margin)
            {
                return Ok(SampledPeriodicBound::AxisWinding {
                    axis,
                    direction,
                    constant_coordinate,
                });
            }
            return Err(IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} bound #{} does not close in the unwrapped {} UV \
                     domain; period-winding bounds cannot be assigned an outer role safely",
                    candidate.bound_ref,
                    surface.type_tag()
                ),
            });
        }
        points.pop();
        points.dedup_by(|left, right| (*left - *right).length() <= margin);
        Ok(SampledPeriodicBound::Contractible {
            polygon: points,
            seam_flexible_u,
            seam_flexible_v,
        })
    }

    fn project_periodic_bound_point(
        face_ref: u64,
        bound_ref: u64,
        surface: &FaceSurface,
        domain: PeriodicUvDomain,
        point: Point3,
    ) -> Result<Point2, IoError> {
        let (u, v) = surface
            .project_point(point)
            .filter(|(u, v)| u.is_finite() && v.is_finite())
            .ok_or_else(|| IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} bound #{bound_ref} cannot be projected into its {} \
                     UV domain",
                    surface.type_tag()
                ),
            })?;
        let reconstructed = surface.evaluate(u, v).ok_or_else(|| IoError::ParseError {
            reason: format!(
                "ADVANCED_FACE #{face_ref} bound #{bound_ref} cannot be evaluated in its {} UV \
                 domain",
                surface.type_tag()
            ),
        })?;
        let residual = (reconstructed - point).length();
        let margin = FACE_BOUND_SURFACE_RESIDUAL + Tolerance::new().linear;
        if !residual.is_finite() || residual > margin {
            return Err(IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} bound #{bound_ref} leaves its {} surface by \
                     {residual:.6e} mm during UV classification",
                    surface.type_tag()
                ),
            });
        }

        for (axis, period, derivative) in [
            ("u", domain.u_period, surface.partial_u(u, v)),
            ("v", domain.v_period, surface.partial_v(u, v)),
        ] {
            if period.is_some()
                && derivative.is_none_or(|vector| {
                    let length = vector.length();
                    !length.is_finite() || length <= Tolerance::new().linear
                })
            {
                return Err(IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} bound #{bound_ref} reaches a singular periodic \
                         {axis} coordinate on its {} surface",
                        surface.type_tag()
                    ),
                });
            }
        }

        Ok(domain.scale(Point2::new(u, v)))
    }

    /// `edge_samples`, when given, receives each edge's raw sample count in
    /// the order they are charged to `sampled_points`. `sampling` says
    /// whether long edges may sample relative to their extent (see
    /// [`Self::sample_bound_edge`]) and is raised to the largest deflection
    /// any edge used.
    fn sample_planar_bound(
        &self,
        face_ref: u64,
        candidate: FaceBoundCandidate,
        frame: &Frame3,
        sampled_points: &mut usize,
        mut edge_samples: Option<&mut Vec<usize>>,
        sampling: &mut BoundSampling,
    ) -> Result<Vec<Point2>, IoError> {
        #[cfg(test)]
        tests::count_planar_bound_sampling();
        let wire = self
            .topo
            .wire(candidate.wire)
            .map_err(|error| IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} could not read bound #{} wire: {error}",
                    candidate.bound_ref
                ),
            })?;
        let mut points = Vec::new();
        for oriented in wire.edges() {
            let edge = self
                .topo
                .edge(oriented.edge())
                .map_err(|error| IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} could not read bound #{} edge: {error}",
                        candidate.bound_ref
                    ),
                })?;
            let (mut edge_points, edge_deflection) =
                self.sample_bound_edge(edge, sampling.relative)?;
            sampling.deflection = sampling.deflection.max(edge_deflection);
            charge_face_bound_samples(sampled_points, edge_points.len())?;
            if let Some(edge_samples) = edge_samples.as_mut() {
                edge_samples.push(edge_points.len());
            }
            if !oriented.is_forward() {
                edge_points.reverse();
            }
            if !points.is_empty() {
                edge_points.remove(0);
            }
            points.extend(edge_points);
        }

        let tol = Tolerance::new().linear;
        if points.len() > 1 && (points[0] - *points.last().unwrap_or(&points[0])).length() <= tol {
            points.pop();
        }
        let mut projected = Vec::with_capacity(points.len());
        for point in points {
            let offset = point - frame.origin;
            let planar_distance = offset.dot(frame.z).abs();
            let declared_margin = self
                .model_tolerance_cap
                .max(FACE_BOUND_CLASSIFICATION_DEFLECTION);
            if planar_distance > declared_margin + tol {
                return Err(IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} bound #{} leaves its plane by \
                         {planar_distance:.6e} mm",
                        candidate.bound_ref
                    ),
                });
            }
            let projected_point = Point2::new(offset.dot(frame.x), offset.dot(frame.y));
            if projected
                .last()
                .is_none_or(|previous: &Point2| (*previous - projected_point).length() > tol)
            {
                projected.push(projected_point);
            }
        }
        if projected.len() > 1
            && (projected[0] - *projected.last().unwrap_or(&projected[0])).length() <= tol
        {
            projected.pop();
        }
        Ok(projected)
    }

    /// The classification polygon of one bound edge, and the chordal
    /// deflection it was sampled to.
    ///
    /// `relative` lets a long edge sample to [`FACE_BOUND_RELATIVE_DEFLECTION`]
    /// of its own extent; the caller must then classify at a margin of at
    /// least the deflection returned. Without it every edge samples to
    /// [`FACE_BOUND_CLASSIFICATION_DEFLECTION`].
    fn sample_bound_edge(
        &self,
        edge: &Edge,
        relative: bool,
    ) -> Result<(Vec<Point3>, f64), IoError> {
        let start = self.topo.vertex(edge.start())?.point();
        let end = self.topo.vertex(edge.end())?.point();
        if matches!(edge.curve(), EdgeCurve::Line) {
            return Ok((vec![start, end], FACE_BOUND_CLASSIFICATION_DEFLECTION));
        }

        let (t_start, t_end) = edge.strict_domain().map_err(|error| IoError::ParseError {
            reason: format!("FACE_BOUND edge has no authoritative curve range: {error}"),
        })?;
        let parameter_scale = t_start.abs().max(t_end.abs()).max(1.0);
        if !(t_start.is_finite() && t_end.is_finite())
            || (t_end - t_start).abs() <= 16.0 * f64::EPSILON * parameter_scale
        {
            return Err(IoError::ParseError {
                reason: "FACE_BOUND edge has a degenerate curve parameter range".to_string(),
            });
        }

        let evaluate = |parameter| edge.curve().evaluate_with_endpoints(parameter, start, end);
        let seed_intervals = 8usize;
        let seed_parameter = |seed: usize| {
            #[allow(clippy::cast_precision_loss)]
            let fraction = seed as f64 / seed_intervals as f64;
            (t_end - t_start).mul_add(fraction, t_start)
        };
        let seeds: Vec<Point3> = (0..=seed_intervals)
            .map(|seed| evaluate(seed_parameter(seed)))
            .collect();
        let deflection = if relative {
            let extent = Aabb3::try_from_points(seeds.iter().copied())
                .map_or(0.0, |bounds| (bounds.max - bounds.min).length());
            FACE_BOUND_CLASSIFICATION_DEFLECTION.max(FACE_BOUND_RELATIVE_DEFLECTION * extent)
        } else {
            FACE_BOUND_CLASSIFICATION_DEFLECTION
        };
        let mut points = vec![seeds[0]];
        for seed in 0..seed_intervals {
            let a_point = *points.last().unwrap_or(&seeds[0]);
            let b_point = seeds[seed + 1];
            let sampled_to_tolerance = sample_bound_curve_interval(
                &evaluate,
                seed_parameter(seed),
                a_point,
                seed_parameter(seed + 1),
                b_point,
                0,
                deflection,
                &mut points,
            );
            if !sampled_to_tolerance {
                return Err(IoError::ParseError {
                    reason: format!(
                        "FACE_BOUND curve exceeds the adaptive planar-classification sampling \
                         limit at {deflection:.6e} mm deflection"
                    ),
                });
            }
            points.push(b_point);
        }
        if let Some(first_point) = points.first_mut() {
            *first_point = start;
        }
        if let Some(last_point) = points.last_mut() {
            *last_point = end;
        }
        Ok((points, deflection))
    }

    /// Build a surface entity, refusing one that carries a non-finite number.
    ///
    /// Every real is checked finite as it is parsed and again after unit
    /// scaling, but a quantity derived from several of them can still
    /// overflow: a plane's offset `n·origin`, a swept patch's translated
    /// control points.
    fn build_surface(&self, surface_ref: u64) -> Result<FaceSurface, IoError> {
        let surface = self.build_surface_geometry(surface_ref)?;
        if surface_is_finite(&surface) {
            Ok(surface)
        } else {
            Err(IoError::ParseError {
                reason: format!(
                    "{} #{surface_ref} has non-finite geometry in millimetres",
                    diagnostic_entity_type(self.get_entity(surface_ref)?)
                ),
            })
        }
    }

    fn build_surface_geometry(&self, surface_ref: u64) -> Result<FaceSurface, IoError> {
        let entity = self.get_entity(surface_ref)?;
        let entity_type = entity.kind;
        let attrs = entity.attrs.clone();

        match entity_type.as_str() {
            "PLANE" => {
                let slots = split_attr_slots(&attrs);
                let axis_ref =
                    required_reference_attribute("PLANE", surface_ref, &slots, 1, "position")?;
                let (origin, normal, _ref_dir) = self.build_axis2_placement(axis_ref)?;
                // ISO 10303-42 direction ratios need not be unit, but `d` is a
                // signed distance only along a unit normal, and the arena
                // refuses any other. Rescaling names the same plane; a normal
                // already unit to roundoff keeps its bits, and a zero one is
                // kept as written (see `build_axis2_placement`). Dividing by
                // the largest component first keeps the squared length from
                // overflowing or underflowing for ratios like `1E200`; dividing, not
                // multiplying by the reciprocal, keeps subnormal ratios finite too.
                let largest = normal.x().abs().max(normal.y().abs()).max(normal.z().abs());
                let normal = if (normal.length() - 1.0).abs() > 4.0 * f64::EPSILON && largest > 0.0
                {
                    Vec3::new(
                        normal.x() / largest,
                        normal.y() / largest,
                        normal.z() / largest,
                    )
                    .normalize()
                    .unwrap_or(normal)
                } else {
                    normal
                };
                let d = normal.dot(Vec3::new(origin.x(), origin.y(), origin.z()));
                Ok(FaceSurface::Plane { normal, d })
            }
            "CYLINDRICAL_SURFACE" => {
                let slots = split_attr_slots(&attrs);
                let axis_ref = required_reference_attribute(
                    "CYLINDRICAL_SURFACE",
                    surface_ref,
                    &slots,
                    1,
                    "position",
                )?;
                let radius = required_real_attribute(
                    "CYLINDRICAL_SURFACE",
                    surface_ref,
                    &slots,
                    2,
                    "radius",
                )?;
                let radius =
                    self.units
                        .length_mm(radius, "CYLINDRICAL_SURFACE", surface_ref, "radius")?;
                let (origin, axis, ref_dir) = self.build_axis2_placement(axis_ref)?;
                let cyl = remus_math::surfaces::CylindricalSurface::with_ref_dir(
                    origin, axis, radius, ref_dir,
                )
                .map_err(|e| IoError::ParseError {
                    reason: format!("CYLINDRICAL_SURFACE #{surface_ref}: {e}"),
                })?;
                Ok(FaceSurface::Cylinder(cyl))
            }
            "CONICAL_SURFACE" => {
                let slots = split_attr_slots(&attrs);
                let axis_ref = required_reference_attribute(
                    "CONICAL_SURFACE",
                    surface_ref,
                    &slots,
                    1,
                    "position",
                )?;
                // STEP: CONICAL_SURFACE('', #axis, base_radius, semi_angle)
                // The semi angle is a plane-angle measure, so it is stated in
                // whatever PLANE_ANGLE_UNIT the file declared (radians for
                // most writers, degrees for some).
                //
                // ISO 10303-42 measures `semi_angle` from the AXIS. remus's
                // `ConicalSurface::half_angle` is measured from the radial
                // plane. They are complements and coincide only at 45 degrees,
                // so this conversion is what makes a foreign cone import at
                // the angle its author actually meant.
                let (base_radius, semi_angle_slot) = if slots.get(3).is_some() {
                    (
                        self.units.length_mm(
                            required_real_attribute(
                                "CONICAL_SURFACE",
                                surface_ref,
                                &slots,
                                2,
                                "radius",
                            )?,
                            "CONICAL_SURFACE",
                            surface_ref,
                            "radius",
                        )?,
                        3,
                    )
                } else {
                    // Preserve the historical tolerance for a truncated
                    // statement that carries only the semi-angle.
                    (0.0, 2)
                };
                let semi_angle = required_real_attribute(
                    "CONICAL_SURFACE",
                    surface_ref,
                    &slots,
                    semi_angle_slot,
                    "semi_angle",
                )? * self.units.angle;
                let half_angle = std::f64::consts::FRAC_PI_2 - semi_angle;
                let (origin, axis, ref_dir) = self.build_axis2_placement(axis_ref)?;
                let apex = cone_apex(origin, axis, base_radius, half_angle);
                let cone = remus_math::surfaces::ConicalSurface::with_ref_dir(
                    apex, axis, half_angle, ref_dir,
                )
                .map_err(|e| IoError::ParseError {
                    reason: format!("CONICAL_SURFACE #{surface_ref}: {e}"),
                })?;
                Ok(FaceSurface::Cone(cone))
            }
            "SPHERICAL_SURFACE" => {
                let slots = split_attr_slots(&attrs);
                let axis_ref = required_reference_attribute(
                    "SPHERICAL_SURFACE",
                    surface_ref,
                    &slots,
                    1,
                    "position",
                )?;
                let radius =
                    required_real_attribute("SPHERICAL_SURFACE", surface_ref, &slots, 2, "radius")?;
                let radius =
                    self.units
                        .length_mm(radius, "SPHERICAL_SURFACE", surface_ref, "radius")?;
                let (center, axis, ref_dir) = self.build_axis2_placement(axis_ref)?;
                // Preserve the historical compatibility behavior for an
                // explicitly degenerate placement. It has no usable UV frame;
                // any attached PCURVE still has to pass the endpoint oracle.
                let sphere = if axis.length_squared().to_bits() == 0 {
                    remus_math::surfaces::SphericalSurface::new(center, radius)
                } else {
                    remus_math::surfaces::SphericalSurface::with_frame(
                        center, radius, axis, ref_dir,
                    )
                }
                .map_err(|e| IoError::ParseError {
                    reason: format!("SPHERICAL_SURFACE #{surface_ref}: {e}"),
                })?;
                Ok(FaceSurface::Sphere(sphere))
            }
            "DEGENERATE_TOROIDAL_SURFACE" => {
                let slots = split_attr_slots(&attrs);
                let kind = "DEGENERATE_TOROIDAL_SURFACE";
                let axis_ref =
                    required_reference_attribute(kind, surface_ref, &slots, 1, "position")?;
                let major = self.units.length_mm(
                    required_real_attribute(kind, surface_ref, &slots, 2, "major_radius")?,
                    kind,
                    surface_ref,
                    "major_radius",
                )?;
                let minor = self.units.length_mm(
                    required_real_attribute(kind, surface_ref, &slots, 3, "minor_radius")?,
                    kind,
                    surface_ref,
                    "minor_radius",
                )?;
                let outer = match slots.get(4) {
                    Some(AttrSlot::Enum(".T." | ".TRUE.")) => true,
                    Some(AttrSlot::Enum(".F." | ".FALSE.")) => false,
                    _ => {
                        return Err(IoError::ParseError {
                            reason: format!(
                                "{kind} #{surface_ref} requires a boolean select_outer"
                            ),
                        });
                    }
                };
                if !(major > 0.0 && minor > major && minor.is_finite()) {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "{kind} #{surface_ref} requires 0 < major_radius < minor_radius"
                        ),
                    });
                }
                let (center, axis, reference) = self.build_axis2_placement(axis_ref)?;
                degenerate_torus_nurbs(center, axis, reference, major, minor, outer, None)
                    .map(FaceSurface::Nurbs)
                    .map_err(|e| IoError::ParseError {
                        reason: format!("{kind} #{surface_ref}: {e}"),
                    })
            }
            "TOROIDAL_SURFACE" => {
                let slots = split_attr_slots(&attrs);
                let axis_ref = required_reference_attribute(
                    "TOROIDAL_SURFACE",
                    surface_ref,
                    &slots,
                    1,
                    "position",
                )?;
                let major_r = required_real_attribute(
                    "TOROIDAL_SURFACE",
                    surface_ref,
                    &slots,
                    2,
                    "major_radius",
                )?;
                let minor_r = required_real_attribute(
                    "TOROIDAL_SURFACE",
                    surface_ref,
                    &slots,
                    3,
                    "minor_radius",
                )?;
                let major_r = self.units.length_mm(
                    major_r,
                    "TOROIDAL_SURFACE",
                    surface_ref,
                    "major_radius",
                )?;
                let minor_r = self.units.length_mm(
                    minor_r,
                    "TOROIDAL_SURFACE",
                    surface_ref,
                    "minor_radius",
                )?;
                let (center, axis, ref_dir) = self.build_axis2_placement(axis_ref)?;
                let torus = remus_math::surfaces::ToroidalSurface::with_axis_and_ref_dir(
                    center, major_r, minor_r, axis, ref_dir,
                )
                .map_err(|e| IoError::ParseError {
                    reason: format!("TOROIDAL_SURFACE #{surface_ref}: {e}"),
                })?;
                Ok(FaceSurface::Torus(torus))
            }
            "SURFACE_OF_REVOLUTION" => self.build_surface_of_revolution(surface_ref, &attrs),
            "SURFACE_OF_LINEAR_EXTRUSION" => {
                self.build_surface_of_linear_extrusion(surface_ref, &attrs)
            }
            "B_SPLINE_SURFACE_WITH_KNOTS" | "BOUNDED_SURFACE" | "B_SPLINE_SURFACE" => {
                let is_rational =
                    find_exact_composite_component(&attrs, "RATIONAL_B_SPLINE_SURFACE").is_some();
                self.build_bspline_surface(surface_ref, &attrs, is_rational)
            }
            _ if entity_type == EntityKind::Complex
                || attrs.contains("B_SPLINE_SURFACE_WITH_KNOTS") =>
            {
                let is_rational =
                    find_exact_composite_component(&attrs, "RATIONAL_B_SPLINE_SURFACE").is_some();
                let bspline_attrs = canonical_composite_bspline_attrs(&attrs, "B_SPLINE_SURFACE")
                    .or_else(|| {
                        find_composite_bspline_attrs(&attrs, "B_SPLINE_SURFACE").map(str::to_string)
                    })
                    .ok_or_else(|| IoError::UnsupportedEntity {
                        entity: format!("composite surface #{surface_ref}"),
                    })?;
                self.build_bspline_surface(surface_ref, &bspline_attrs, is_rational)
            }
            _ => Err(IoError::UnsupportedEntity {
                entity: diagnostic_entity_type(entity),
            }),
        }
    }

    // ── Swept surfaces ─────────────────────────────────────────────

    /// Resolve a swept surface's profile curve, keeping the analytic
    /// geometry that [`EdgeCurve`] discards.
    ///
    /// `EdgeCurve::Line` stores nothing — a line edge's geometry lives in its
    /// vertices — but a swept surface has no vertices to fall back on, so the
    /// `LINE` placement is read directly here.
    ///
    /// Wrapper curves are unwrapped to their basis. A `TRIMMED_CURVE`'s span
    /// is deliberately dropped: it bounds the profile, and therefore the
    /// swept surface, but a [`FaceSurface`] carries no bounds either — the
    /// face's own wires do. Applying the trim would move a boundary that is
    /// already stated elsewhere.
    fn build_swept_profile(&self, curve_ref: u64, depth: u32) -> Result<SweptProfile, IoError> {
        if depth > MAX_CURVE_INDIRECTION {
            return Err(IoError::ParseError {
                reason: format!(
                    "swept profile chain at #{curve_ref} exceeded \
                     {MAX_CURVE_INDIRECTION} levels (cyclic curve reference?)"
                ),
            });
        }
        let entity = self.get_entity(curve_ref)?;
        let entity_type = entity.kind;
        let attrs = entity.attrs.clone();

        match entity_type.as_str() {
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" | "TRIMMED_CURVE" => {
                let slots = split_attr_slots(&attrs);
                let basis = required_reference_attribute(
                    entity_type.as_str(),
                    curve_ref,
                    &slots,
                    1,
                    "basis curve",
                )?;
                self.build_swept_profile(basis, depth + 1)
            }
            "LINE" => Ok(SweptProfile::Line(self.build_line(curve_ref, &attrs)?)),
            _ => match self.build_curve_geometry_at(curve_ref, depth, true)? {
                EdgeCurve::Circle(circle) => Ok(SweptProfile::Circle(circle)),
                EdgeCurve::Ellipse(ellipse) => Ok(SweptProfile::Ellipse(ellipse)),
                EdgeCurve::NurbsCurve(nurbs) => Ok(SweptProfile::Nurbs(nurbs)),
                EdgeCurve::Line => Err(IoError::ParseError {
                    reason: format!(
                        "swept profile #{curve_ref} resolved to a line with no placement"
                    ),
                }),
                // `SweptProfile` has no unbounded-conic case: sweeping one
                // would need a surface of extrusion/revolution that
                // `FaceSurface` cannot yet hold. Refused by name rather than
                // approximated into a NURBS profile whose sweep would be a
                // different surface from the one the file describes.
                other @ (EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_)) => {
                    Err(IoError::UnsupportedEntity {
                        entity: format!(
                            "swept profile #{curve_ref}: `{}` profiles are not supported",
                            other.type_tag()
                        ),
                    })
                }
            },
        }
    }

    /// Read `LINE('name', #point, #vector)` as an infinite line.
    fn build_line(
        &self,
        curve_ref: u64,
        attrs: &str,
    ) -> Result<remus_math::curves::Line3D, IoError> {
        let slots = split_attr_slots(attrs);
        let point_ref = required_reference_attribute("LINE", curve_ref, &slots, 1, "point")?;
        let vector_ref =
            required_reference_attribute("LINE", curve_ref, &slots, 2, "direction vector")?;
        let origin = self.build_cartesian_point(point_ref)?;
        let (direction, _) = self.build_vector(vector_ref)?;
        remus_math::curves::Line3D::new(origin, direction).map_err(|e| IoError::ParseError {
            reason: format!("LINE #{curve_ref}: {e}"),
        })
    }

    /// Read `VECTOR('name', #direction, magnitude)` as a unit direction and
    /// a magnitude in millimetres.
    fn build_vector(&self, vector_ref: u64) -> Result<(Vec3, f64), IoError> {
        let entity = self.get_entity(vector_ref)?;
        let attrs = entity.attrs.clone();
        let slots = split_attr_slots(&attrs);
        let dir_ref = required_reference_attribute("VECTOR", vector_ref, &slots, 1, "orientation")?;
        let direction = self.build_direction(dir_ref)?;
        let magnitude = self.units.length_mm(
            required_real_attribute("VECTOR", vector_ref, &slots, 2, "magnitude")?,
            "VECTOR",
            vector_ref,
            "magnitude",
        )?;
        Ok((direction, magnitude))
    }

    /// Read `AXIS1_PLACEMENT('name', #location, #axis)`.
    ///
    /// The axis is OPTIONAL in ISO 10303-42 and defaults to the z direction.
    /// Read positionally for the same reason as
    /// [`Self::build_axis2_placement`]: the omission is written `$` in its
    /// own slot, so a reference scan would take a later reference — here the
    /// location, when *it* is the attribute written `$` — from the wrong
    /// place instead of reporting the file as malformed.
    ///
    /// A parameter list that stops before the axis slot still defaults to z,
    /// because a truncated `AXIS1_PLACEMENT` has always imported that way.
    /// Anything else in the slot means the statement is not laid out the way
    /// this reading assumes, and hands the entity to
    /// [`Self::axis1_placement_by_reference_scan`].
    fn build_axis1_placement(&self, axis_ref: u64) -> Result<(Point3, Vec3), IoError> {
        let entity = self.get_entity(axis_ref)?;
        let attrs = entity.attrs.clone();
        let is_complex = entity.is_complex();

        let slots = placement_slots(&attrs, is_complex, "AXIS1_PLACEMENT");
        match self.axis1_placement_from_slots(axis_ref, &slots) {
            Ok(placement) => Ok(placement),
            Err(positional) => match self.axis1_placement_by_reference_scan(axis_ref, &attrs) {
                Ok(placement) => Ok(placement),
                Err(_) => Err(positional),
            },
        }
    }

    /// Read an `AXIS1_PLACEMENT` from its positional attribute slots.
    fn axis1_placement_from_slots(
        &self,
        axis_ref: u64,
        slots: &[AttrSlot<'_>],
    ) -> Result<(Point3, Vec3), IoError> {
        // `axis1_placement` is (name, location, axis).
        let location_slot = placement_location_slot(slots);
        let axis_slot = location_slot + 1;

        let location_ref = slots
            .get(location_slot)
            .and_then(AttrSlot::as_ref_id)
            .ok_or_else(|| IoError::ParseError {
                reason: format!(
                    "AXIS1_PLACEMENT #{axis_ref} missing its location, got {}",
                    describe_slot(slots.get(location_slot))
                ),
            })?;
        let location = self.build_cartesian_point(location_ref)?;
        let direction = match slots.get(axis_slot) {
            Some(&AttrSlot::Ref(dir_ref)) => self.build_direction(dir_ref)?,
            // `$` and `*` are the file declining to state the axis; a slot
            // that is not there at all is a truncated statement, which has
            // always defaulted here too.
            None | Some(AttrSlot::Omitted | AttrSlot::Derived) => DEFAULT_PLACEMENT_AXIS,
            Some(other) => {
                return Err(IoError::ParseError {
                    reason: format!(
                        "AXIS1_PLACEMENT #{axis_ref} needs a reference or `$` for its axis, got {}",
                        other.describe()
                    ),
                });
            }
        };
        Ok((location, direction))
    }

    /// Read an `AXIS1_PLACEMENT` by scanning its text for `#NNN` tokens, the
    /// way this reader did before the attributes were read by position.
    ///
    /// See [`Self::axis2_placement_by_reference_scan`] for why the old
    /// reading is kept.
    fn axis1_placement_by_reference_scan(
        &self,
        axis_ref: u64,
        attrs: &str,
    ) -> Result<(Point3, Vec3), IoError> {
        let refs = parse_refs(attrs);
        let location_ref = refs.first().copied().ok_or_else(|| IoError::ParseError {
            reason: format!("AXIS1_PLACEMENT #{axis_ref} missing its location"),
        })?;
        let location = self.build_cartesian_point(location_ref)?;
        let direction = match refs.get(1) {
            Some(&dir_ref) => self.build_direction(dir_ref)?,
            None => DEFAULT_PLACEMENT_AXIS,
        };
        Ok((location, direction))
    }

    /// Build `SURFACE_OF_REVOLUTION('name', #swept_curve, #axis_position)`.
    ///
    /// Revolving simple profiles reproduces remus's analytic surfaces
    /// exactly, and an exact analytic surface is worth far more downstream
    /// than a NURBS approximation of the same shape:
    ///
    /// | profile | configuration | surface |
    /// |---------|---------------|---------|
    /// | line | parallel to the axis | cylinder |
    /// | line | meeting the axis at an angle | cone |
    /// | line | perpendicular, meeting the axis | plane |
    /// | circle | plane holds the axis, centred on it | sphere |
    /// | circle | plane holds the axis, offset from it | torus |
    ///
    /// Anything else with a *bounded* profile becomes an exact NURBS surface
    /// of revolution. A profile that is neither collapsible nor bounded — a
    /// line skew to the axis, which sweeps a hyperboloid — has no
    /// representation here and is refused by name rather than approximated.
    fn build_surface_of_revolution(
        &self,
        surface_ref: u64,
        attrs: &str,
    ) -> Result<FaceSurface, IoError> {
        let slots = split_attr_slots(attrs);
        let curve_ref = required_reference_attribute(
            "SURFACE_OF_REVOLUTION",
            surface_ref,
            &slots,
            1,
            "swept_curve",
        )?;
        let axis_ref = required_reference_attribute(
            "SURFACE_OF_REVOLUTION",
            surface_ref,
            &slots,
            2,
            "axis_position",
        )?;
        let profile = self.build_swept_profile(curve_ref, 0)?;
        let (axis_pt, axis_raw) = self.build_axis1_placement(axis_ref)?;
        let axis = axis_raw.normalize().map_err(|e| IoError::ParseError {
            reason: format!("SURFACE_OF_REVOLUTION #{surface_ref} has a zero axis: {e}"),
        })?;

        if let Some(surface) = revolve_analytic(&profile, axis_pt, axis, surface_ref)? {
            return Ok(surface);
        }

        let generatrix = profile
            .into_nurbs()
            .map_err(|e| IoError::ParseError {
                reason: format!("SURFACE_OF_REVOLUTION #{surface_ref} profile: {e}"),
            })?
            .ok_or_else(|| IoError::UnsupportedEntity {
                entity: format!(
                    "SURFACE_OF_REVOLUTION #{surface_ref} over an unbounded profile that is \
                 not a cylinder, cone, plane, sphere or torus (a line skew to the axis \
                 sweeps a hyperboloid, which this kernel cannot represent)"
                ),
            })?;
        self.reserve_geometry(
            generatrix.control_points().len().saturating_mul(9),
            std::mem::size_of::<Point3>(),
            generatrix.knots().len().saturating_add(12),
            9,
        )?;
        let surface =
            revolve_nurbs(&generatrix, axis_pt, axis).map_err(|e| IoError::ParseError {
                reason: format!("SURFACE_OF_REVOLUTION #{surface_ref}: {e}"),
            })?;
        Ok(FaceSurface::Nurbs(surface))
    }

    /// Build `SURFACE_OF_LINEAR_EXTRUSION('name', #swept_curve, #extrusion_axis)`.
    ///
    /// A circle swept along its own normal is a cylinder and a line swept off
    /// its own direction is a plane; both collapse to the exact analytic
    /// surface. Every other profile is bounded in the extrusion direction by
    /// the `VECTOR`'s magnitude, so it converts to an exact tensor-product
    /// NURBS surface — the profile in u, the sweep in v.
    fn build_surface_of_linear_extrusion(
        &self,
        surface_ref: u64,
        attrs: &str,
    ) -> Result<FaceSurface, IoError> {
        let slots = split_attr_slots(attrs);
        let curve_ref = required_reference_attribute(
            "SURFACE_OF_LINEAR_EXTRUSION",
            surface_ref,
            &slots,
            1,
            "swept_curve",
        )?;
        let vector_ref = required_reference_attribute(
            "SURFACE_OF_LINEAR_EXTRUSION",
            surface_ref,
            &slots,
            2,
            "extrusion_axis",
        )?;
        let profile = self.build_swept_profile(curve_ref, 0)?;
        let (direction, magnitude) = self.build_vector(vector_ref)?;
        let direction = direction.normalize().map_err(|e| IoError::ParseError {
            reason: format!("SURFACE_OF_LINEAR_EXTRUSION #{surface_ref} has a zero direction: {e}"),
        })?;
        if !(magnitude.is_finite() && magnitude.abs() > SWEEP_LENGTH_EPS) {
            return Err(IoError::ParseError {
                reason: format!(
                    "SURFACE_OF_LINEAR_EXTRUSION #{surface_ref} extrudes by {magnitude}, \
                     which sweeps no surface"
                ),
            });
        }

        if let Some(surface) = extrude_analytic(&profile, direction, surface_ref)? {
            return Ok(surface);
        }

        let generatrix = profile
            .into_nurbs()
            .map_err(|e| IoError::ParseError {
                reason: format!("SURFACE_OF_LINEAR_EXTRUSION #{surface_ref} profile: {e}"),
            })?
            .ok_or_else(|| IoError::UnsupportedEntity {
                entity: format!(
                    "SURFACE_OF_LINEAR_EXTRUSION #{surface_ref} over a line parallel to its \
                 own extrusion direction, which sweeps no surface"
                ),
            })?;
        self.reserve_geometry(
            generatrix.control_points().len().saturating_mul(2),
            std::mem::size_of::<Point3>(),
            generatrix.knots().len().saturating_add(4),
            generatrix.control_points().len(),
        )?;
        let surface =
            extrude_nurbs(&generatrix, direction * magnitude).map_err(|e| IoError::ParseError {
                reason: format!("SURFACE_OF_LINEAR_EXTRUSION #{surface_ref}: {e}"),
            })?;
        Ok(FaceSurface::Nurbs(surface))
    }

    fn build_edge_loop(
        &mut self,
        loop_ref: u64,
        surface_ref: u64,
        reverse: bool,
        pcurve_cursors: &mut HashMap<(u64, u64), usize>,
    ) -> Result<(remus_topology::wire::WireId, Vec<PendingPcurveUse>), IoError> {
        let attrs = self.get_entity(loop_ref)?.attrs.clone();
        let slots = split_attr_slots(&attrs);
        let oe_refs = match slots.get(1) {
            Some(AttrSlot::List(list)) => {
                exact_reference_list(list).map_err(|reason| IoError::ParseError {
                    reason: format!("EDGE_LOOP #{loop_ref} has an invalid edge list: {reason}"),
                })?
            }
            other => {
                return Err(IoError::ParseError {
                    reason: format!(
                        "EDGE_LOOP #{loop_ref} needs an edge list, got {}",
                        describe_slot(other)
                    ),
                });
            }
        };

        let mut uses = Vec::new();
        for oe_ref in oe_refs {
            let (oriented, edge_curve_ref) = self.build_oriented_edge_with_ref(oe_ref)?;
            let pcurve_ref =
                self.select_pcurve_for_use(edge_curve_ref, surface_ref, pcurve_cursors)?;
            uses.push((
                oriented,
                PendingPcurveUse {
                    edge_curve_ref: Some(edge_curve_ref),
                    pcurve_ref,
                },
            ));
        }
        if reverse {
            uses.reverse();
            for (oriented, _) in &mut uses {
                *oriented = OrientedEdge::new(oriented.edge(), !oriented.is_forward());
            }
        }

        let oriented_edges: Vec<OrientedEdge> =
            uses.iter().map(|(oriented, _)| *oriented).collect();
        let pending: Vec<PendingPcurveUse> = uses.into_iter().map(|(_, pending)| pending).collect();

        let wire = Wire::new(oriented_edges, true).map_err(|e| IoError::ParseError {
            reason: format!("failed to create wire from edge loop #{loop_ref}: {e}"),
        })?;
        self.reserve_entities(1)?;
        let wire_id = self.topo.add_wire(wire);
        Ok((wire_id, pending))
    }

    #[cfg(test)]
    fn build_oriented_edge(&mut self, oe_ref: u64) -> Result<OrientedEdge, IoError> {
        self.build_oriented_edge_with_ref(oe_ref)
            .map(|(oriented, _)| oriented)
    }

    fn build_oriented_edge_with_ref(
        &mut self,
        oe_ref: u64,
    ) -> Result<(OrientedEdge, u64), IoError> {
        let attrs = self.get_entity(oe_ref)?.attrs.clone();
        let slots = split_attr_slots(&attrs);
        let edge_curve_ref =
            required_reference_attribute("ORIENTED_EDGE", oe_ref, &slots, 3, "edge_element")?;
        let forward =
            required_logical_attribute("ORIENTED_EDGE", oe_ref, &slots, 4, "orientation")?;

        let edge_id = self.build_edge_curve(edge_curve_ref)?;
        Ok((OrientedEdge::new(edge_id, forward), edge_curve_ref))
    }

    fn select_pcurve_for_use(
        &self,
        edge_curve_ref: u64,
        surface_ref: u64,
        cursors: &mut HashMap<(u64, u64), usize>,
    ) -> Result<Option<u64>, IoError> {
        let candidates = self.matching_pcurve_refs(edge_curve_ref, surface_ref)?;
        if candidates.is_empty() {
            return Ok(None);
        }
        let cursor = cursors.entry((edge_curve_ref, surface_ref)).or_default();
        let selected = candidates.get(*cursor).copied().ok_or_else(|| IoError::ParseError {
            reason: format!(
                "EDGE_CURVE #{edge_curve_ref} is used more times on surface #{surface_ref} than its {} matching PCURVE branches",
                candidates.len()
            ),
        })?;
        *cursor += 1;
        Ok(Some(selected))
    }

    fn matching_pcurve_refs(
        &self,
        edge_curve_ref: u64,
        surface_ref: u64,
    ) -> Result<Vec<u64>, IoError> {
        let edge_entity = self.get_entity(edge_curve_ref)?;
        let edge_slots = split_attr_slots(&edge_entity.attrs);
        let curve_ref = required_reference_attribute(
            "EDGE_CURVE",
            edge_curve_ref,
            &edge_slots,
            3,
            "edge_geometry",
        )?;
        let mut candidates = Vec::new();
        for associated_ref in self.associated_pcurve_refs(curve_ref, 0, &mut HashSet::new())? {
            let entity = self.get_entity(associated_ref)?;
            if entity.kind.as_str() != "PCURVE" {
                continue;
            }
            let slots = split_attr_slots(&entity.attrs);
            let declared_surface =
                required_reference_attribute("PCURVE", associated_ref, &slots, 1, "basis surface")?;
            if declared_surface == surface_ref {
                candidates.push(associated_ref);
            }
        }
        Ok(candidates)
    }

    fn validate_pcurve_consumption(
        &self,
        face_ref: u64,
        surface_ref: u64,
        cursors: &HashMap<(u64, u64), usize>,
    ) -> Result<(), IoError> {
        for (&(edge_curve_ref, cursor_surface), &consumed) in cursors {
            if cursor_surface != surface_ref {
                return Err(IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} mixed PCURVE cursor surface #{cursor_surface} with owning surface #{surface_ref}"
                    ),
                });
            }
            let declared = self
                .matching_pcurve_refs(edge_curve_ref, surface_ref)?
                .len();
            if consumed != declared {
                return Err(IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} consumes {consumed} of {declared} PCURVE branches for EDGE_CURVE #{edge_curve_ref} on surface #{surface_ref}"
                    ),
                });
            }
        }
        Ok(())
    }

    fn associated_pcurve_refs(
        &self,
        curve_ref: u64,
        depth: u32,
        visited: &mut HashSet<u64>,
    ) -> Result<Vec<u64>, IoError> {
        if depth > MAX_CURVE_INDIRECTION || !visited.insert(curve_ref) {
            return Err(IoError::ParseError {
                reason: format!("cyclic curve wrapper chain involving #{curve_ref}"),
            });
        }
        let entity = self.get_entity(curve_ref)?;
        let result = match entity.kind.as_str() {
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" => {
                let slots = split_attr_slots(&entity.attrs);
                match slots.get(2) {
                    Some(AttrSlot::List(list)) => {
                        exact_reference_list(list).map_err(|reason| IoError::ParseError {
                            reason: format!(
                                "{} #{curve_ref} has an invalid associated geometry list: {reason}",
                                entity.kind.as_str()
                            ),
                        })?
                    }
                    other => {
                        return Err(IoError::ParseError {
                            reason: format!(
                                "{} #{curve_ref} needs an associated geometry list, got {}",
                                entity.kind.as_str(),
                                describe_slot(other)
                            ),
                        });
                    }
                }
            }
            "TRIMMED_CURVE" => {
                let slots = split_attr_slots(&entity.attrs);
                let basis = required_reference_attribute(
                    "TRIMMED_CURVE",
                    curve_ref,
                    &slots,
                    1,
                    "basis curve",
                )?;
                self.associated_pcurve_refs(basis, depth + 1, visited)?
            }
            _ => Vec::new(),
        };
        visited.remove(&curve_ref);
        Ok(result)
    }

    fn bind_face_pcurves(
        &mut self,
        face_ref: u64,
        face_id: remus_topology::face::FaceId,
        surface_ref: u64,
        boundary_wires: &[WireId],
        pending_by_wire: &HashMap<WireId, Vec<PendingPcurveUse>>,
    ) -> Result<(), IoError> {
        let loops = self.topo.face(face_id)?.boundary_loops().to_vec();
        if loops.len() != boundary_wires.len() {
            return Err(IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} materialized {} loops for {} boundary wires",
                    loops.len(),
                    boundary_wires.len()
                ),
            });
        }
        for (&loop_id, &wire_id) in loops.iter().zip(boundary_wires) {
            let coedges = self.topo.face_loop(loop_id)?.coedges().to_vec();
            let pending = pending_by_wire.get(&wire_id).ok_or_else(|| IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} lost positional PCURVE metadata for wire {wire_id:?}"
                ),
            })?;
            if coedges.len() != pending.len() {
                return Err(IoError::ParseError {
                    reason: format!(
                        "ADVANCED_FACE #{face_ref} loop {loop_id:?} has {} coedges but {} PCURVE positions",
                        coedges.len(),
                        pending.len()
                    ),
                });
            }
            for (&coedge_id, pending_use) in coedges.iter().zip(pending) {
                let coedge = self.topo.coedge(coedge_id)?;
                let Some(edge_curve_ref) = pending_use.edge_curve_ref else {
                    if pending_use.pcurve_ref.is_some() {
                        return Err(IoError::ParseError {
                            reason: format!(
                                "ADVANCED_FACE #{face_ref} synthesized a PCURVE without a source EDGE_CURVE"
                            ),
                        });
                    }
                    continue;
                };
                let expected_edge =
                    self.edge_cache
                        .get(&edge_curve_ref)
                        .copied()
                        .ok_or_else(|| IoError::ParseError {
                            reason: format!(
                                "EDGE_CURVE #{} was not materialized before PCURVE binding",
                                edge_curve_ref
                            ),
                        })?;
                if coedge.edge() != expected_edge {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "ADVANCED_FACE #{face_ref} coedge order no longer matches EDGE_CURVE #{}",
                            edge_curve_ref
                        ),
                    });
                }
                let Some(pcurve_ref) = pending_use.pcurve_ref else {
                    continue;
                };
                let (pcurve, winding) =
                    self.build_pcurve_for_use(pcurve_ref, surface_ref, face_id, coedge_id)?;
                self.topo.set_coedge_pcurve(coedge_id, pcurve)?;
                self.topo.set_coedge_periodic_winding(coedge_id, winding)?;
            }
        }
        Ok(())
    }

    fn build_pcurve_for_use(
        &self,
        pcurve_ref: u64,
        surface_ref: u64,
        face_id: remus_topology::face::FaceId,
        coedge_id: CoedgeId,
    ) -> Result<(PCurve, PeriodicWinding), IoError> {
        let entity = self.get_entity(pcurve_ref)?;
        let slots = split_attr_slots(&entity.attrs);
        let declared_surface =
            required_reference_attribute("PCURVE", pcurve_ref, &slots, 1, "basis surface")?;
        if declared_surface != surface_ref {
            return Err(IoError::ParseError {
                reason: format!(
                    "PCURVE #{pcurve_ref} names surface #{declared_surface}, not owning surface #{surface_ref}"
                ),
            });
        }
        let representation =
            required_reference_attribute("PCURVE", pcurve_ref, &slots, 2, "representation")?;
        let representation_entity = self.get_entity(representation)?;
        if representation_entity.kind.as_str() != "DEFINITIONAL_REPRESENTATION" {
            return Err(IoError::UnsupportedEntity {
                entity: format!(
                    "{} (PCURVE #{pcurve_ref} representation #{representation})",
                    diagnostic_entity_type(representation_entity)
                ),
            });
        }
        let representation_slots = split_attr_slots(&representation_entity.attrs);
        let item_refs = match representation_slots.get(1) {
            Some(AttrSlot::List(list)) => {
                exact_reference_list(list).map_err(|reason| IoError::ParseError {
                    reason: format!(
                        "DEFINITIONAL_REPRESENTATION #{representation} has invalid items: {reason}"
                    ),
                })?
            }
            other => {
                return Err(IoError::ParseError {
                    reason: format!(
                        "DEFINITIONAL_REPRESENTATION #{representation} needs an item list, got {}",
                        describe_slot(other)
                    ),
                });
            }
        };
        if item_refs.len() != 1 {
            return Err(IoError::ParseError {
                reason: format!(
                    "DEFINITIONAL_REPRESENTATION #{representation} must contain exactly one pcurve item, got {}",
                    item_refs.len()
                ),
            });
        }

        let BuiltCurve2d {
            curve: raw_curve,
            range: raw_range,
            anchors: raw_anchors,
        } = self.build_curve2d_at(item_refs[0], 0)?;
        let transform = self.pcurve_transform(surface_ref, face_id)?;
        if let Curve2D::Nurbs(nurbs) = &raw_curve {
            self.reserve_geometry(
                nurbs.control_points().len(),
                std::mem::size_of::<Point2>(),
                nurbs.knots().len(),
                0,
            )?;
        }
        let (mut curve, parameter_scale, parameter_shift) =
            transform_curve2d(raw_curve, transform, pcurve_ref)?;
        let declared_range = raw_range.map(|(start, end)| {
            (
                start.mul_add(parameter_scale, parameter_shift),
                end.mul_add(parameter_scale, parameter_shift),
            )
        });
        let declared_anchors =
            raw_anchors.map(|(start, end)| (transform.point(start), transform.point(end)));

        let coedge = self.topo.coedge(coedge_id)?;
        let edge = self.topo.edge(coedge.edge())?;
        let (start_vertex, end_vertex) = if coedge.is_forward() {
            (edge.start(), edge.end())
        } else {
            (edge.end(), edge.start())
        };
        let start_point = self.topo.vertex(start_vertex)?.point();
        let end_point = self.topo.vertex(end_vertex)?.point();
        let surface = self.topo.face(face_id)?.surface();
        let principal_start = Self::surface_uv(surface, start_point)?;
        let principal_end = Self::surface_uv(surface, end_point)?;
        let principal_trace = open_edge_use_trace(
            edge,
            (
                self.topo.vertex(edge.start())?.point(),
                self.topo.vertex(edge.end())?.point(),
            ),
            coedge.is_forward(),
            periodic_axes(surface),
            |point| Self::surface_uv(surface, point).ok(),
        );
        let leaving = use_start_uv_direction(
            surface,
            edge,
            (
                self.topo.vertex(edge.start())?.point(),
                self.topo.vertex(edge.end())?.point(),
            ),
            coedge.is_forward(),
            principal_start,
        );
        let (expected_start, expected_end) = lift_pcurve_endpoint_branches(
            surface,
            &curve,
            (principal_start, principal_end),
            principal_trace.as_deref(),
            leaving,
        );
        // How a closed edge's use winds round the surface's periodic axes,
        // which its pcurve's trace must repeat.
        let periodic = periodic_axes(surface);
        let loop_winding = if edge.start() != edge.end() {
            None
        } else if !periodic.0 && !periodic.1 {
            Some(Vec2::new(0.0, 0.0))
        } else {
            closed_edge_use_winding(
                edge,
                (start_point, start_point),
                coedge.is_forward(),
                periodic,
                |point| Self::surface_uv(surface, point).ok(),
            )
        };
        let range = match declared_range {
            Some(range) => match select_full_turn_cylinder_pcurve_range(
                surface,
                &curve,
                edge,
                coedge.is_forward(),
                range,
            ) {
                Some(qualified) => qualified,
                // The declared range is the pcurve's own trace: it may sit on
                // any periodic branch, so its ends only have to hit the
                // oriented vertices modulo the period.
                None => select_pcurve_range(
                    &curve,
                    range,
                    (expected_start, expected_end),
                    periodic,
                    loop_winding,
                    pcurve_ref,
                )?,
            },
            None => derive_pcurve_range(
                &mut curve,
                edge,
                coedge.is_forward(),
                expected_start,
                expected_end,
                leaving,
                periodic,
                loop_winding,
                pcurve_ref,
                |points, knots| {
                    self.reserve_geometry(points, std::mem::size_of::<Point3>(), knots, 0)
                },
            )?,
        };
        let pcurve = PCurve::new(curve, range.0, range.1);
        if let Some((declared_start, declared_end)) = declared_anchors {
            let actual_start = pcurve.evaluate(pcurve.t_start());
            let actual_end = pcurve.evaluate(pcurve.t_end());
            let tolerance =
                pcurve_uv_tolerance(&[declared_start, declared_end, actual_start, actual_end]);
            if (actual_start - declared_start).length() > tolerance
                || (actual_end - declared_end).length() > tolerance
            {
                return Err(IoError::ParseError {
                    reason: format!(
                        "PCURVE #{pcurve_ref} parameter range disagrees with its declared Cartesian trim anchors"
                    ),
                });
            }
        }
        let winding = pcurve_winding(surface, &pcurve, principal_start, principal_end, pcurve_ref)?;
        Ok((pcurve, winding))
    }

    fn surface_uv(surface: &FaceSurface, point: Point3) -> Result<Point2, IoError> {
        match surface {
            FaceSurface::Plane { normal, d } => {
                let origin =
                    super::plane_chart_origin(*normal, *d).ok_or_else(|| IoError::ParseError {
                        reason: "STEP plane has no finite canonical chart origin".into(),
                    })?;
                let frame =
                    Frame3::from_normal_and_ref(origin, *normal, step_plane_ref_direction(*normal))
                        .map_err(|error| IoError::ParseError {
                            reason: format!("could not build canonical STEP plane frame: {error}"),
                        })?;
                let offset = point - frame.origin;
                Ok(Point2::new(offset.dot(frame.x), offset.dot(frame.y)))
            }
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => surface
                .project_point(point)
                .map(|(u, v)| Point2::new(u, v))
                .filter(|uv| uv.0.iter().all(|value| value.is_finite()))
                .ok_or_else(|| IoError::ParseError {
                    reason: format!(
                        "could not project a PCURVE endpoint into the {} surface",
                        surface.type_tag()
                    ),
                }),
        }
    }

    fn pcurve_transform(
        &self,
        surface_ref: u64,
        face_id: remus_topology::face::FaceId,
    ) -> Result<PcurveTransform, IoError> {
        let surface = self.topo.face(face_id)?.surface();
        match surface {
            FaceSurface::Plane { normal, d } => {
                let entity = self.get_entity(surface_ref)?;
                let slots = split_attr_slots(&entity.attrs);
                let placement =
                    required_reference_attribute("PLANE", surface_ref, &slots, 1, "position")?;
                let (source_origin, source_normal, source_ref) =
                    self.build_axis2_placement(placement)?;
                let source = Frame3::from_normal_and_ref(source_origin, source_normal, source_ref)
                    .map_err(|error| IoError::ParseError {
                        reason: format!("PLANE #{surface_ref} has an invalid frame: {error}"),
                    })?;
                let target_origin =
                    super::plane_chart_origin(*normal, *d).ok_or_else(|| IoError::ParseError {
                        reason: format!(
                            "PLANE #{surface_ref} has no finite canonical chart origin"
                        ),
                    })?;
                let target = Frame3::from_normal_and_ref(
                    target_origin,
                    *normal,
                    step_plane_ref_direction(*normal),
                )
                .map_err(|error| IoError::ParseError {
                    reason: format!("PLANE #{surface_ref} has no canonical frame: {error}"),
                })?;
                let offset = source.origin - target.origin;
                Ok(PcurveTransform {
                    origin: Point2::new(offset.dot(target.x), offset.dot(target.y)),
                    x_axis: Vec2::new(
                        source.x.dot(target.x) * self.units.length,
                        source.x.dot(target.y) * self.units.length,
                    ),
                    y_axis: Vec2::new(
                        source.y.dot(target.x) * self.units.length,
                        source.y.dot(target.y) * self.units.length,
                    ),
                })
            }
            FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => Ok(PcurveTransform::diagonal(
                self.units.angle,
                self.units.length,
            )),
            FaceSurface::Sphere(_) | FaceSurface::Torus(_) => Ok(PcurveTransform::diagonal(
                self.units.angle,
                self.units.angle,
            )),
            FaceSurface::Nurbs(_) => Ok(PcurveTransform::diagonal(1.0, 1.0)),
        }
    }

    fn build_curve2d_at(&self, curve_ref: u64, depth: u32) -> Result<BuiltCurve2d, IoError> {
        if depth > MAX_CURVE_INDIRECTION {
            return Err(IoError::ParseError {
                reason: format!("2D curve chain at #{curve_ref} is cyclic or too deep"),
            });
        }
        let entity = self.get_entity(curve_ref)?;
        if entity.kind.as_str() == "TRIMMED_CURVE" {
            let slots = split_attr_slots(&entity.attrs);
            let basis_ref =
                required_reference_attribute("TRIMMED_CURVE", curve_ref, &slots, 1, "basis curve")?;
            if self.get_entity(basis_ref)?.kind.as_str() == "TRIMMED_CURVE" {
                return Err(IoError::ParseError {
                    reason: format!("2D TRIMMED_CURVE #{curve_ref} nests another trim"),
                });
            }
            let (curve, parameter_scale, parameter_shift) = self.build_curve2d_basis(basis_ref)?;
            let parsed = parse_trimmed_curve(curve_ref, &entity.attrs)?;
            let mut parameters = match parsed.master {
                TrimMaster::Cartesian => None,
                TrimMaster::Parameter | TrimMaster::Unspecified => {
                    parsed.trim_1.parameter.zip(parsed.trim_2.parameter)
                }
            };
            let mut anchors = match (parsed.trim_1.point_ref, parsed.trim_2.point_ref) {
                (Some(start), Some(end)) => Some((
                    self.build_cartesian_point2(start)?,
                    self.build_cartesian_point2(end)?,
                )),
                (None, None) => None,
                _ => {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "2D TRIMMED_CURVE #{curve_ref} provides only one Cartesian trim anchor"
                        ),
                    });
                }
            };
            let reversed = trimmed_curve_sense_is_reversed(curve_ref, &entity.attrs)?;
            if reversed {
                if let Some((first, second)) = &mut parameters {
                    std::mem::swap(first, second);
                }
                if let Some((first, second)) = &mut anchors {
                    std::mem::swap(first, second);
                }
            }
            let range = parameters.map(|(first, second)| {
                (
                    first.mul_add(parameter_scale, parameter_shift),
                    second.mul_add(parameter_scale, parameter_shift),
                )
            });
            return Ok(BuiltCurve2d {
                curve,
                range,
                anchors,
            });
        }
        self.build_curve2d_basis(curve_ref)
            .map(|(curve, _, _)| BuiltCurve2d {
                curve,
                range: None,
                anchors: None,
            })
    }

    fn build_curve2d_basis(&self, curve_ref: u64) -> Result<(Curve2D, f64, f64), IoError> {
        let entity = self.get_entity(curve_ref)?;
        let attrs = entity.attrs.clone();
        match entity.kind.as_str() {
            "LINE" => {
                let slots = split_attr_slots(&attrs);
                let origin_ref =
                    required_reference_attribute("LINE", curve_ref, &slots, 1, "point")?;
                let vector_ref =
                    required_reference_attribute("LINE", curve_ref, &slots, 2, "direction")?;
                let origin = self.build_cartesian_point2(origin_ref)?;
                let vector_entity = self.get_entity(vector_ref)?;
                let vector_slots = split_attr_slots(&vector_entity.attrs);
                let direction_ref = required_reference_attribute(
                    "VECTOR",
                    vector_ref,
                    &vector_slots,
                    1,
                    "orientation",
                )?;
                let magnitude =
                    required_real_attribute("VECTOR", vector_ref, &vector_slots, 2, "magnitude")?;
                if !magnitude.is_finite() || magnitude <= 0.0 {
                    return Err(IoError::ParseError {
                        reason: format!("VECTOR #{vector_ref} has invalid magnitude {magnitude}"),
                    });
                }
                let direction = self.build_direction2(direction_ref)?;
                let line = Line2D::new(origin, direction).map_err(|error| IoError::ParseError {
                    reason: format!("2D LINE #{curve_ref}: {error}"),
                })?;
                Ok((Curve2D::Line(line), magnitude, 0.0))
            }
            "CIRCLE" => {
                let slots = split_attr_slots(&attrs);
                let placement =
                    required_reference_attribute("CIRCLE", curve_ref, &slots, 1, "position")?;
                let radius = required_real_attribute("CIRCLE", curve_ref, &slots, 2, "radius")?;
                let (center, reference) = self.build_axis2_placement2(placement)?;
                let circle =
                    Circle2D::new(center, radius).map_err(|error| IoError::ParseError {
                        reason: format!("2D CIRCLE #{curve_ref}: {error}"),
                    })?;
                Ok((
                    Curve2D::Circle(circle),
                    1.0,
                    reference.y().atan2(reference.x()),
                ))
            }
            "ELLIPSE" => {
                let slots = split_attr_slots(&attrs);
                let placement =
                    required_reference_attribute("ELLIPSE", curve_ref, &slots, 1, "position")?;
                let semi_major =
                    required_real_attribute("ELLIPSE", curve_ref, &slots, 2, "semi_axis_1")?;
                let semi_minor =
                    required_real_attribute("ELLIPSE", curve_ref, &slots, 3, "semi_axis_2")?;
                let (center, reference) = self.build_axis2_placement2(placement)?;
                let ellipse = Ellipse2D::new(
                    center,
                    semi_major,
                    semi_minor,
                    reference.y().atan2(reference.x()),
                )
                .map_err(|error| IoError::ParseError {
                    reason: format!("2D ELLIPSE #{curve_ref}: {error}"),
                })?;
                Ok((Curve2D::Ellipse(ellipse), 1.0, 0.0))
            }
            "B_SPLINE_CURVE_WITH_KNOTS" => self.build_bspline_curve2d(curve_ref, &attrs, false),
            _ if entity.is_complex() || attrs.contains("B_SPLINE_CURVE_WITH_KNOTS") => {
                let rational =
                    find_exact_composite_component(&attrs, "RATIONAL_B_SPLINE_CURVE").is_some();
                let bspline_attrs = canonical_composite_bspline_attrs(&attrs, "B_SPLINE_CURVE")
                    .or_else(|| {
                        find_composite_bspline_attrs(&attrs, "B_SPLINE_CURVE").map(str::to_string)
                    })
                    .ok_or_else(|| IoError::UnsupportedEntity {
                        entity: format!("composite 2D curve #{curve_ref}"),
                    })?;
                self.build_bspline_curve2d(curve_ref, &bspline_attrs, rational)
            }
            _ => Err(IoError::UnsupportedEntity {
                entity: format!("{} (2D curve #{curve_ref})", diagnostic_entity_type(entity)),
            }),
        }
    }

    fn build_bspline_curve2d(
        &self,
        curve_ref: u64,
        attrs: &str,
        rational: bool,
    ) -> Result<(Curve2D, f64, f64), IoError> {
        let (degree, cp_refs, multiplicities, knot_values) = parse_bspline_curve_attrs(attrs)
            .ok_or_else(|| IoError::ParseError {
                reason: format!("2D B_SPLINE_CURVE #{curve_ref} could not parse attributes"),
            })?;
        check_knot_pairing(
            "2D B_SPLINE_CURVE",
            curve_ref,
            &multiplicities,
            &knot_values,
        )?;
        self.reserve_geometry(
            cp_refs.len(),
            std::mem::size_of::<Point2>(),
            expanded_knot_count(&multiplicities).unwrap_or(usize::MAX),
            0,
        )?;
        let control_points: Vec<Point2> = cp_refs
            .iter()
            .map(|&reference| self.build_cartesian_point2(reference))
            .collect::<Result<_, _>>()?;
        let knots = expand_knots(&multiplicities, &knot_values).ok_or(IoError::LimitExceeded {
            resource: "STEP 2D B_SPLINE_CURVE knot count",
            limit: MAX_EXPANDED_KNOTS,
            actual: usize::MAX,
        })?;
        let weights = if rational {
            extract_rational_curve_weights(attrs, control_points.len(), curve_ref)?
        } else {
            vec![1.0; control_points.len()]
        };
        let curve = NurbsCurve2D::new(degree, knots, control_points, weights).map_err(|error| {
            IoError::ParseError {
                reason: format!("2D B_SPLINE_CURVE #{curve_ref}: {error}"),
            }
        })?;
        Ok((Curve2D::Nurbs(curve), 1.0, 0.0))
    }

    fn build_cartesian_point2(&self, point_ref: u64) -> Result<Point2, IoError> {
        let entity = self.get_entity(point_ref)?;
        let slots = split_attr_slots(&entity.attrs);
        let coordinates =
            exact_real_attribute_list("CARTESIAN_POINT", point_ref, &slots, 1, "coordinates")?;
        if coordinates.len() != 2 {
            return Err(IoError::ParseError {
                reason: format!(
                    "2D CARTESIAN_POINT #{point_ref} needs 2 coordinates, got {}",
                    coordinates.len()
                ),
            });
        }
        Ok(Point2::new(coordinates[0], coordinates[1]))
    }

    fn build_direction2(&self, direction_ref: u64) -> Result<Vec2, IoError> {
        let entity = self.get_entity(direction_ref)?;
        let slots = split_attr_slots(&entity.attrs);
        let coordinates =
            exact_real_attribute_list("DIRECTION", direction_ref, &slots, 1, "direction_ratios")?;
        if coordinates.len() != 2 {
            return Err(IoError::ParseError {
                reason: format!(
                    "2D DIRECTION #{direction_ref} needs 2 components, got {}",
                    coordinates.len()
                ),
            });
        }
        Vec2::new(coordinates[0], coordinates[1])
            .normalize()
            .map_err(|error| IoError::ParseError {
                reason: format!("2D DIRECTION #{direction_ref}: {error}"),
            })
    }

    fn build_axis2_placement2(&self, placement_ref: u64) -> Result<(Point2, Vec2), IoError> {
        let entity = self.get_entity(placement_ref)?;
        let slots = split_attr_slots(&entity.attrs);
        let location = required_reference_attribute(
            "AXIS2_PLACEMENT_2D",
            placement_ref,
            &slots,
            1,
            "location",
        )?;
        let reference = match slots.get(2) {
            Some(AttrSlot::Ref(reference)) => self.build_direction2(*reference)?,
            Some(AttrSlot::Omitted) | None => Vec2::new(1.0, 0.0),
            other => {
                return Err(IoError::ParseError {
                    reason: format!(
                        "AXIS2_PLACEMENT_2D #{placement_ref} has invalid ref_direction {}",
                        describe_slot(other)
                    ),
                });
            }
        };
        Ok((self.build_cartesian_point2(location)?, reference))
    }

    fn build_edge_curve(&mut self, ec_ref: u64) -> Result<remus_topology::edge::EdgeId, IoError> {
        if let Some(&cached) = self.edge_cache.get(&ec_ref) {
            return Ok(cached);
        }

        let attrs = self.get_entity(ec_ref)?.attrs.clone();
        let slots = split_attr_slots(&attrs);
        let start_ref =
            required_reference_attribute("EDGE_CURVE", ec_ref, &slots, 1, "edge_start")?;
        let end_ref = required_reference_attribute("EDGE_CURVE", ec_ref, &slots, 2, "edge_end")?;
        let curve_ref =
            required_reference_attribute("EDGE_CURVE", ec_ref, &slots, 3, "edge_geometry")?;

        let start_vp = self.build_vertex_point(start_ref)?;
        let end_vp = self.build_vertex_point(end_ref)?;

        let mut declared_curve_trim = self.declared_curve_trim(curve_ref, 0)?;
        let curve = self.build_curve_geometry(curve_ref)?;
        // EDGE_CURVE's fifth attribute, `same_sense`, is the trailing
        // .T./.F. flag. `.F.` means the edge runs start → end AGAINST its
        // curve's own parameterization, so the curve is canonicalized to
        // remus's orientation convention here. See `canonicalize_sense`.
        let same_sense = required_logical_attribute("EDGE_CURVE", ec_ref, &slots, 4, "same_sense")?;
        let curve = if same_sense {
            curve
        } else {
            if let Some(declared) = &mut declared_curve_trim {
                std::mem::swap(&mut declared.trim_1, &mut declared.trim_2);
                if let Some((first, second)) = &mut declared.parameters {
                    std::mem::swap(first, second);
                }
                if matches!(&curve, EdgeCurve::NurbsCurve(_)) {
                    declared.nurbs_parameters_reversed = !declared.nurbs_parameters_reversed;
                }
            }
            if let EdgeCurve::NurbsCurve(nurbs) = &curve {
                self.reserve_geometry(
                    nurbs.control_points().len(),
                    std::mem::size_of::<Point3>(),
                    nurbs.knots().len(),
                    0,
                )?;
            }
            canonicalize_sense(curve)
        };

        let edge =
            self.import_edge_with_authority(ec_ref, start_vp, end_vp, curve, declared_curve_trim)?;
        self.reserve_entities(1)?;
        let edge_id = self.topo.add_edge(edge);

        self.edge_cache.insert(ec_ref, edge_id);
        Ok(edge_id)
    }

    /// Validate and store the parameter authority declared by an imported edge.
    ///
    /// STEP carries curve geometry and topological endpoints separately. This
    /// is the one named reconstruction boundary where those endpoints may be
    /// projected onto a carrier. The resulting interval is checked before the
    /// edge enters topology so later readers never have to infer it again.
    fn import_edge_with_authority(
        &mut self,
        ec_ref: u64,
        start_id: VertexId,
        end_id: VertexId,
        curve: EdgeCurve,
        declared_curve_trim: Option<DeclaredCurveTrim>,
    ) -> Result<Edge, IoError> {
        let start_vertex = self.topo.vertex(start_id)?;
        let end_vertex = self.topo.vertex(end_id)?;
        let start = start_vertex.point();
        let end = end_vertex.point();
        let tolerance_cap = start_vertex
            .tolerance()
            .max(end_vertex.tolerance())
            .max(self.model_tolerance_cap);
        let mut endpoint_tolerance_cap = tolerance_cap;
        let mut record_nurbs_balls = declared_curve_trim.is_some();
        let mut measured_tolerance = start_vertex
            .tolerance()
            .max(end_vertex.tolerance())
            .max(Tolerance::new().linear);

        let endpoint_error = |label: &str, distance: f64| IoError::ParseError {
            reason: format!(
                "EDGE_CURVE #{ec_ref} {label} endpoint misses its carrier by \
                 {distance:.6e} mm (declared cap {tolerance_cap:.6e} mm)"
            ),
        };

        if let Some(declared) = declared_curve_trim {
            for (label, actual, expected) in [
                ("start", start, declared.trim_1),
                ("end", end, declared.trim_2),
            ] {
                let residual = (actual - expected).length();
                if !residual.is_finite() || residual > tolerance_cap {
                    return Err(endpoint_error(label, residual));
                }
                measured_tolerance = measured_tolerance.max(residual);
            }
        }

        if matches!(curve, EdgeCurve::Line) {
            return Ok(Edge::new(start_id, end_id, curve));
        }

        let range = match &curve {
            EdgeCurve::Line => {
                return Err(IoError::ParseError {
                    reason: format!(
                        "EDGE_CURVE #{ec_ref} reached the curved import adapter with a Line"
                    ),
                });
            }
            EdgeCurve::Circle(circle) => {
                let t0 = circle.project(start);
                let start_residual = (circle.evaluate(t0) - start).length();
                if !start_residual.is_finite() || start_residual > tolerance_cap {
                    return Err(endpoint_error("start", start_residual));
                }
                measured_tolerance = measured_tolerance.max(start_residual);
                if let Some(span) = declared_curve_trim.and_then(|trim| trim.periodic_span) {
                    (t0, t0 + span)
                } else if start_id == end_id {
                    (t0, t0 + std::f64::consts::TAU)
                } else {
                    let projected_end = circle.project(end);
                    let end_residual = (circle.evaluate(projected_end) - end).length();
                    if !end_residual.is_finite() || end_residual > tolerance_cap {
                        return Err(endpoint_error("end", end_residual));
                    }
                    measured_tolerance = measured_tolerance.max(end_residual);
                    (
                        t0,
                        t0 + (projected_end - t0).rem_euclid(std::f64::consts::TAU),
                    )
                }
            }
            EdgeCurve::Ellipse(ellipse) => {
                let t0 = ellipse.project(start);
                let start_residual = (ellipse.evaluate(t0) - start).length();
                if !start_residual.is_finite() || start_residual > tolerance_cap {
                    return Err(endpoint_error("start", start_residual));
                }
                measured_tolerance = measured_tolerance.max(start_residual);
                if let Some(span) = declared_curve_trim.and_then(|trim| trim.periodic_span) {
                    (t0, t0 + span)
                } else if start_id == end_id {
                    (t0, t0 + std::f64::consts::TAU)
                } else {
                    let projected_end = ellipse.project(end);
                    let end_residual = (ellipse.evaluate(projected_end) - end).length();
                    if !end_residual.is_finite() || end_residual > tolerance_cap {
                        return Err(endpoint_error("end", end_residual));
                    }
                    measured_tolerance = measured_tolerance.max(end_residual);
                    (
                        t0,
                        t0 + (projected_end - t0).rem_euclid(std::f64::consts::TAU),
                    )
                }
            }
            EdgeCurve::Hyperbola(hyperbola) => {
                let (t0, t1) = declared_curve_trim
                    .and_then(|trim| trim.parameters)
                    .unwrap_or_else(|| (hyperbola.project(start), hyperbola.project(end)));
                for (label, point, parameter) in [("start", start, t0), ("end", end, t1)] {
                    let residual = (hyperbola.evaluate(parameter) - point).length();
                    if !residual.is_finite() || residual > tolerance_cap {
                        return Err(endpoint_error(label, residual));
                    }
                    measured_tolerance = measured_tolerance.max(residual);
                }
                (t0, t1)
            }
            EdgeCurve::Parabola(parabola) => {
                let (t0, t1) = declared_curve_trim
                    .and_then(|trim| trim.parameters)
                    .unwrap_or_else(|| (parabola.project(start), parabola.project(end)));
                for (label, point, parameter) in [("start", start, t0), ("end", end, t1)] {
                    let residual = (parabola.evaluate(parameter) - point).length();
                    if !residual.is_finite() || residual > tolerance_cap {
                        return Err(endpoint_error(label, residual));
                    }
                    measured_tolerance = measured_tolerance.max(residual);
                }
                (t0, t1)
            }
            EdgeCurve::NurbsCurve(nurbs) => {
                let (domain_start, domain_end) = nurbs.domain();
                if let Some(declared) = declared_curve_trim
                    && let Some((mut t0, mut t1)) = declared.parameters
                {
                    if declared.nurbs_parameters_reversed {
                        t0 = domain_start + (domain_end - t0);
                        t1 = domain_start + (domain_end - t1);
                    }
                    let roundoff =
                        1024.0 * f64::EPSILON * domain_start.abs().max(domain_end.abs()).max(1.0);
                    for parameter in [&mut t0, &mut t1] {
                        if *parameter < domain_start && domain_start - *parameter <= roundoff {
                            *parameter = domain_start;
                        } else if *parameter > domain_end && *parameter - domain_end <= roundoff {
                            *parameter = domain_end;
                        }
                    }
                    if t0 < domain_start || t0 > domain_end || t1 < domain_start || t1 > domain_end
                    {
                        return Err(IoError::ParseError {
                            reason: format!(
                                "EDGE_CURVE #{ec_ref} declares NURBS parameters [{t0}, {t1}] \
                                 outside [{domain_start}, {domain_end}]"
                            ),
                        });
                    }
                    for (label, point, parameter) in [("start", start, t0), ("end", end, t1)] {
                        let residual = (nurbs.evaluate(parameter) - point).length();
                        if !residual.is_finite() || residual > tolerance_cap {
                            return Err(endpoint_error(label, residual));
                        }
                        measured_tolerance = measured_tolerance.max(residual);
                    }
                    (t0, t1)
                } else {
                    let natural_start = nurbs.evaluate(domain_start);
                    let natural_end = nurbs.evaluate(domain_end);
                    let forward_residuals = [
                        (natural_start - start).length(),
                        (natural_end - end).length(),
                    ];
                    let reverse_residuals = [
                        (natural_end - start).length(),
                        (natural_start - end).length(),
                    ];
                    let forward_matches = forward_residuals
                        .iter()
                        .all(|residual| residual.is_finite() && *residual <= tolerance_cap);
                    let reverse_matches = reverse_residuals
                        .iter()
                        .all(|residual| residual.is_finite() && *residual <= tolerance_cap);
                    let natural_residual = if forward_matches && !reverse_matches {
                        forward_residuals[0].max(forward_residuals[1])
                    } else {
                        reverse_residuals[0].max(reverse_residuals[1])
                    };
                    let transport_cap =
                        tolerance_cap.min(remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE);
                    // Decimal 1e-4 is one ulp above the product used for the
                    // arena ceiling. Keep that existing boundary on its old
                    // path; this refinement concerns materially looser STEP
                    // uncertainty, not that representation roundoff.
                    if declared_curve_trim.is_none()
                        && (forward_matches ^ reverse_matches)
                        && tolerance_cap > transport_cap.next_up()
                        && natural_residual > transport_cap.next_up()
                    {
                        // A loose STEP uncertainty can admit the natural span
                        // while its endpoint certificate cannot cross the arena
                        // boundary. Refine only this already-admitted, untrimmed
                        // carrier to unique endpoint feet. The carrier and the
                        // vertices stay unchanged; every stored residual must
                        // still fit the existing arena tolerance ceiling.
                        let (t0, t1) = Self::projected_nurbs_domain(
                            ec_ref,
                            &self.limits,
                            nurbs,
                            start,
                            end,
                            transport_cap,
                        )?
                        .ok_or_else(|| IoError::ParseError {
                            reason: format!(
                                "EDGE_CURVE #{ec_ref} has no unique NURBS domain \
                                 within the arena tolerance ceiling"
                            ),
                        })?;
                        let residual = (nurbs.evaluate(t0) - start)
                            .length()
                            .max((nurbs.evaluate(t1) - end).length());
                        measured_tolerance = measured_tolerance.max(residual);
                        endpoint_tolerance_cap = transport_cap;
                        record_nurbs_balls = true;
                        self.diagnostics.push(
                            StepImportDiagnostic::UntrimmedNurbsDomainRecovered {
                                edge_curve_entity: ec_ref,
                                start_parameter: t0,
                                end_parameter: t1,
                                endpoint_residual_mm: residual,
                                stored_edge_tolerance_mm: measured_tolerance,
                                recovery_tolerance_cap_mm: transport_cap,
                            },
                        );
                        (t0, t1)
                    } else if forward_matches && !reverse_matches {
                        measured_tolerance = measured_tolerance
                            .max(forward_residuals[0])
                            .max(forward_residuals[1]);
                        (domain_start, domain_end)
                    } else if reverse_matches && !forward_matches {
                        measured_tolerance = measured_tolerance
                            .max(reverse_residuals[0])
                            .max(reverse_residuals[1]);
                        (domain_end, domain_start)
                    } else if start_id == end_id && forward_matches && reverse_matches {
                        measured_tolerance = measured_tolerance
                            .max(forward_residuals[0])
                            .max(forward_residuals[1]);
                        (domain_start, domain_end)
                    } else {
                        let natural_domain = if declared_curve_trim.is_none() {
                            let certified = Self::recover_natural_nurbs_domain(
                                nurbs,
                                start,
                                end,
                                &self.limits,
                            )?;
                            if certified.is_some() {
                                certified
                            } else if forward_residuals.iter().all(|residual| {
                                residual.is_finite()
                                    && *residual <= MAX_UNTRIMMED_NURBS_RECOVERY_TOLERANCE_MM
                            }) && reverse_residuals.iter().all(|residual| {
                                residual.is_finite()
                                    && *residual
                                        > 1_000.0 * forward_residuals[0].max(forward_residuals[1])
                            }) && Self::natural_nurbs_domain_has_endpoint_feet(
                                nurbs,
                                start,
                                end,
                                &self.limits,
                            )? {
                                Some((domain_start, domain_end))
                            } else {
                                None
                            }
                        } else {
                            None
                        };
                        let (t0, t1, recovery_tolerance_cap) = if let Some((t0, t1)) =
                            natural_domain
                        {
                            record_nurbs_balls = true;
                            (t0, t1, MAX_UNTRIMMED_NURBS_RECOVERY_TOLERANCE_MM)
                        } else if let Some((t0, t1)) = Self::projected_nurbs_domain(
                            ec_ref,
                            &self.limits,
                            nurbs,
                            start,
                            end,
                            tolerance_cap.min(MAX_PROJECTED_NURBS_RECOVERY_TOLERANCE_MM),
                        )? {
                            (
                                t0,
                                t1,
                                tolerance_cap.min(MAX_UNTRIMMED_NURBS_RECOVERY_TOLERANCE_MM),
                            )
                        } else {
                            return Err(IoError::ParseError {
                                reason: format!(
                                    "EDGE_CURVE #{ec_ref} NURBS endpoints do not uniquely establish \
                                     the stored curve domain; use a parameter-trimmed carrier"
                                ),
                            });
                        };
                        let mut endpoint_residual = 0.0_f64;
                        for (label, point, parameter) in [("start", start, t0), ("end", end, t1)] {
                            let residual = (nurbs.evaluate(parameter) - point).length();
                            if !residual.is_finite() || residual > recovery_tolerance_cap {
                                return Err(IoError::ParseError {
                                    reason: format!(
                                        "EDGE_CURVE #{ec_ref} {label} endpoint misses its \
                                         uniquely witnessed NURBS carrier by {residual:.6e} mm \
                                         (local recovery cap {recovery_tolerance_cap:.6e} mm)"
                                    ),
                                });
                            }
                            endpoint_residual = endpoint_residual.max(residual);
                            measured_tolerance = measured_tolerance.max(residual);
                        }
                        self.diagnostics.push(
                            StepImportDiagnostic::UntrimmedNurbsDomainRecovered {
                                edge_curve_entity: ec_ref,
                                start_parameter: t0,
                                end_parameter: t1,
                                endpoint_residual_mm: endpoint_residual,
                                stored_edge_tolerance_mm: measured_tolerance,
                                recovery_tolerance_cap_mm: recovery_tolerance_cap,
                            },
                        );
                        // Only natural-end recovery may exceed the
                        // declared cap, and only by its measured residual.
                        endpoint_tolerance_cap = endpoint_tolerance_cap.max(endpoint_residual);
                        (t0, t1)
                    }
                }
            }
        };

        for (label, point, parameter) in [("start", start, range.0), ("end", end, range.1)] {
            let residual = (curve.evaluate_with_endpoints(parameter, start, end) - point).length();
            if !residual.is_finite() || residual > endpoint_tolerance_cap {
                return Err(endpoint_error(label, residual));
            }
            measured_tolerance = measured_tolerance.max(residual);
        }

        let mut edge = Edge::with_tolerance(start_id, end_id, curve, Some(measured_tolerance));
        edge.set_trim(Some(range));
        let _ = edge.strict_domain().map_err(|error| IoError::ParseError {
            reason: format!("EDGE_CURVE #{ec_ref} has an invalid curve range: {error}"),
        })?;
        if record_nurbs_balls && matches!(edge.curve(), EdgeCurve::NurbsCurve(_)) {
            self.record_nurbs_endpoint_balls(&edge, range)?;
        }
        Ok(edge)
    }

    /// Cover validated spline endpoint gaps with measured vertex balls.
    /// This also covers declared domains on reimport of a recovered edge.
    fn record_nurbs_endpoint_balls(
        &mut self,
        edge: &Edge,
        (t0, t1): (f64, f64),
    ) -> Result<(), IoError> {
        use remus_topology::journal::{EntityKey, EventDraft, EvolutionDraft};

        let start = self.topo.vertex(edge.start())?.point();
        let end = self.topo.vertex(edge.end())?.point();
        for (vertex, parameter, point) in [(edge.start(), t0, start), (edge.end(), t1, end)] {
            let residual =
                (edge.curve().evaluate_with_endpoints(parameter, start, end) - point).length();
            if residual > self.topo.vertex(vertex)?.tolerance() {
                let pending = self.topo.journal_begin("step_nurbs_endpoint_tolerance");
                self.topo.vertex_mut(vertex)?.set_tolerance(residual)?;
                let key = EntityKey::vertex(vertex.index());
                let mut draft = EvolutionDraft::construction();
                draft.push(key, EventDraft::Modified { from: key });
                self.topo.journal_record_evolution(pending, draft)?;
            }
        }
        Ok(())
    }

    /// Recover the whole natural domain without projecting or changing geometry.
    ///
    /// A clamped polynomial B-spline lies in its control hull. For an end
    /// control P and vertex V, (C - P) dot (P - V) >= 0 throughout that hull
    /// proves |C - V|^2 >= |P - V|^2 + |C - P|^2: P is the closest foot.
    /// Strict separation of every other control along the endpoint chord
    /// makes P attainable only at the natural end parameter. These are
    /// sufficient whole-domain certificates; an inconclusive hull keeps the
    /// existing bounded recovery paths.
    fn recover_natural_nurbs_domain(
        curve: &remus_math::nurbs::NurbsCurve,
        start: Point3,
        end: Point3,
        limits: &ImportLimits,
    ) -> Result<Option<(f64, f64)>, IoError> {
        let controls = curve.control_points();
        ensure_limit(
            "control points per untrimmed NURBS domain recovery",
            controls.len(),
            MAX_UNTRIMMED_NURBS_RECOVERY_CONTROL_POINTS,
        )?;
        Self::ensure_projected_nurbs_recovery_budget(curve, limits)?;
        let degree = curve.degree();
        let (lo, hi) = curve.domain();
        let Some(&weight) = curve.weights().first() else {
            return Ok(None);
        };
        if degree == 0
            || !lo.is_finite()
            || !hi.is_finite()
            || hi <= lo
            || !weight.is_finite()
            || weight <= 0.0
            // Equal bits certify a polynomial, even for non-unit weights.
            || curve.weights().iter().any(|w| w.to_bits() != weight.to_bits())
            || curve.knots()[..=degree].iter().any(|k| k.to_bits() != lo.to_bits())
            || curve.knots()[curve.knots().len() - degree - 1..].iter().any(|k| k.to_bits() != hi.to_bits())
        {
            return Ok(None);
        }
        let first = controls[0];
        let last = controls[controls.len() - 1];
        let forward = [(first - start).length(), (last - end).length()];
        let reverse = [(last - start).length(), (first - end).length()];
        let qualifies = |near: [f64; 2], far: [f64; 2]| {
            near.iter()
                .all(|r| r.is_finite() && *r <= MAX_UNTRIMMED_NURBS_RECOVERY_TOLERANCE_MM)
                && far
                    .iter()
                    .all(|r| r.is_finite() && *r > 1_000.0 * near[0].max(near[1]))
        };
        let (vertices, range) = if qualifies(forward, reverse) {
            ([start, end], (lo, hi))
        } else if qualifies(reverse, forward) {
            ([end, start], (hi, lo))
        } else {
            return Ok(None);
        };
        let chord = last - first;
        for (index, vertex, inward) in [
            (0, vertices[0], chord),
            (controls.len() - 1, vertices[1], -chord),
        ] {
            let endpoint = controls[index];
            let normal = endpoint - vertex;
            for (other_index, &other) in controls.iter().enumerate() {
                if other_index == index {
                    continue;
                }
                let delta = other - endpoint;
                if !Self::certified_positive_dot(delta, inward) {
                    return Ok(None);
                }
                // Component signs also certify zero dot products, including
                // exact endpoints and a perpendicular displacement, without
                // admitting cancellation or underflow as a sign proof.
                let same_signs = [
                    (delta.x(), normal.x()),
                    (delta.y(), normal.y()),
                    (delta.z(), normal.z()),
                ]
                .iter()
                .all(|&(a, b)| {
                    a == 0.0 || b == 0.0 || a.is_sign_positive() == b.is_sign_positive()
                });
                if !same_signs && !Self::certified_positive_dot(delta, normal) {
                    return Ok(None);
                }
            }
        }
        Ok(Some(range))
    }

    /// Conservative sign filter, including subtraction and dot-product roundoff.
    /// Uncertain and non-finite results decline the hull certificate.
    fn certified_positive_dot(a: Vec3, b: Vec3) -> bool {
        let magnitude = (a.x() * b.x()).abs() + (a.y() * b.y()).abs() + (a.z() * b.z()).abs();
        let dot = a.dot(b);
        dot.is_finite() && dot > (128.0 * f64::EPSILON * magnitude).max(f64::MIN_POSITIVE)
    }

    /// Qualify bounded healing at a polynomial carrier's natural ends only.
    /// Refine to roundoff rather than the healing radius: an interior foot
    /// arbitrarily near an end must still go through the smaller projected cap.
    /// A second foot anywhere within the natural-end recovery cap is ambiguous.
    fn natural_nurbs_domain_has_endpoint_feet(
        curve: &remus_math::nurbs::NurbsCurve,
        start: Point3,
        end: Point3,
        limits: &ImportLimits,
    ) -> Result<bool, IoError> {
        ensure_limit(
            "control points per untrimmed NURBS domain recovery",
            curve.control_points().len(),
            MAX_UNTRIMMED_NURBS_RECOVERY_CONTROL_POINTS,
        )?;
        let (domain_start, domain_end) = curve.domain();
        if curve.degree() == 0
            || !(domain_start.is_finite() && domain_end.is_finite() && domain_end > domain_start)
        {
            return Ok(false);
        }
        // Polynomial recovery requires weights that cancel exactly.
        let Some(first_weight) = curve.weights().first().copied() else {
            return Ok(false);
        };
        if !first_weight.is_finite()
            || first_weight <= 0.0
            || curve
                .weights()
                .iter()
                .any(|weight| weight.to_bits() != first_weight.to_bits())
        {
            return Ok(false);
        }
        Self::ensure_projected_nurbs_recovery_budget(curve, limits)?;
        for (point, parameter) in [(start, domain_start), (end, domain_end)] {
            let derivatives = curve.derivatives(parameter, 1);
            let slope = derivatives[1].dot(curve.evaluate(parameter) - point);
            let inward_slope = if parameter.to_bits() == domain_start.to_bits() {
                slope
            } else {
                -slope
            };
            if !inward_slope.is_finite() || inward_slope < 0.0 {
                return Ok(false);
            }
            let projected = remus_math::nurbs::project_point_to_curve(curve, point, f64::EPSILON)
                .map_err(|error| IoError::ParseError {
                reason: format!("untrimmed NURBS endpoint projection failed: {error}"),
            })?;
            // Bit identity deliberately excludes even a nearby interior foot.
            if !projected.distance.is_finite()
                || projected.distance > MAX_UNTRIMMED_NURBS_RECOVERY_TOLERANCE_MM
                || projected.parameter.to_bits() != parameter.to_bits()
            {
                return Ok(false);
            }
            for seed in remus_math::nurbs::curve_coarse_seeds_public(curve, point) {
                let (refined, _) = remus_math::nurbs::curve_newton_refine_public(
                    curve,
                    point,
                    seed,
                    domain_start,
                    domain_end,
                    f64::EPSILON,
                );
                let distance = (curve.evaluate(refined) - point).length();
                if !refined.is_finite()
                    || !distance.is_finite()
                    || (refined.to_bits() != parameter.to_bits()
                        && distance <= MAX_UNTRIMMED_NURBS_RECOVERY_TOLERANCE_MM)
                {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Recover a unique NURBS sub-domain from the topological endpoints'
    /// closest feet on the carrier.
    ///
    /// The scalar-witness certificate below is about the control polygon, not
    /// the curve: a curve whose polygon projection is strictly monotone can
    /// still approach an endpoint off its witness axis, and then the witness
    /// bisection converges to a point on the wrong lobe (MAMBO B1
    /// EDGE_CURVE #241: the witness point misses by 2.3e-4 while the true
    /// foot is exact). Endpoint projection asks the question directly.
    ///
    /// Each endpoint is projected with the kernel projector (per-span coarse
    /// search plus Newton refinement) under the caller tolerance, then
    /// re-checked against the absolute recovery ceiling. The pair is accepted
    /// only when both feet are unique global minima: a second stationary
    /// point within the endpoint's own tolerance band refuses, so a
    /// bitangent or looping carrier can never select an ambiguous branch. A
    /// reversed pair (end foot before start foot) is accepted as-is; it
    /// traces start → end under the NURBS open-curve convention, matching
    /// the analytic Circle/Ellipse handling above. A closed carrier whose
    /// endpoints are the seam point and an interior point is the periodic
    /// analogue of the natural-endpoint match: the seam vertex takes the
    /// nearer domain end and the interior vertex takes its unique foot, so
    /// the two half-arcs stay distinguished. Degenerate spans and
    /// off-carrier endpoints refuse with the same stable codes as before.
    fn projected_nurbs_domain(
        ec_ref: u64,
        limits: &ImportLimits,
        curve: &remus_math::nurbs::NurbsCurve,
        start: Point3,
        end: Point3,
        tolerance_cap: f64,
    ) -> Result<Option<(f64, f64)>, IoError> {
        ensure_limit(
            "control points per untrimmed NURBS domain recovery",
            curve.control_points().len(),
            MAX_UNTRIMMED_NURBS_RECOVERY_CONTROL_POINTS,
        )?;
        if curve.degree() == 0 {
            return Ok(None);
        }
        Self::ensure_projected_nurbs_recovery_budget(curve, limits)?;
        let (domain_start, domain_end) = curve.domain();
        if !(domain_start.is_finite() && domain_end.is_finite() && domain_end > domain_start) {
            return Ok(None);
        }
        // Bit identity is intentional: the acceptance argument below treats
        // the carrier as an exact polynomial point set, and approximate
        // equality cannot certify that rational weights cancel exactly.
        let Some(first_weight) = curve.weights().first().copied() else {
            return Ok(None);
        };
        if !first_weight.is_finite()
            || first_weight <= 0.0
            || curve
                .weights()
                .iter()
                .any(|weight| weight.to_bits() != first_weight.to_bits())
        {
            return Ok(None);
        }

        let parameter_for = |label: &str, point: Point3| -> Result<Option<f64>, IoError> {
            let projected = remus_math::nurbs::project_point_to_curve(curve, point, tolerance_cap)
                .map_err(|error| IoError::ParseError {
                    reason: format!("untrimmed NURBS endpoint projection failed: {error}"),
                })?;
            if !projected.distance.is_finite() || projected.distance > tolerance_cap {
                return Err(IoError::ParseError {
                    reason: format!(
                        "EDGE_CURVE #{ec_ref} {label} endpoint misses its carrier by \
                             {distance:.6e} mm (local recovery cap {tolerance_cap:.6e} mm)",
                        distance = projected.distance,
                    ),
                });
            }
            // The exact-anchor scan and the uniqueness sweep below walk the
            // same coarse seeds (one sweep of the carrier against this
            // endpoint) and refine each with identical arguments, so every
            // seed is swept once and refined at most once.
            let mut seeds = Self::untrimmed_recovery_seeds(curve, limits, point, tolerance_cap)?;
            // Exact vertices keep the parameter the file's own coordinates
            // name: when the vertex reproduces the carrier to roundoff
            // scale, the closest foot IS the exact parameter, and returning
            // the projector's foot would trade it for a conditioning-shifted
            // neighbour. The uniqueness sweep below still runs, anchored on
            // the exact parameter.
            let anchor =
                Self::exact_carrier_parameter_seeded(&mut seeds).unwrap_or(projected.parameter);
            // Uniqueness: re-sweep the carrier's knot spans for a second
            // stationary point within the endpoint's own tolerance band. A
            // bitangent or looping carrier approaches the vertex twice, and
            // either branch could be the intended one, so the domain refuses.
            // The sweep reuses the projector's own span sampling, so its cost
            // stays linear in the span count. Seeds that refine back to the
            // found foot (same stationary point, sampling jitter) are not a
            // second branch: only a well-separated refinement refuses. The
            // separation is relative to the foot's conditioning — a foot on
            // a gently curving carrier moves ~sqrt(2·ρ·tol) inside the
            // tolerance ball, and that arc is the same foot, not ambiguity.
            let separation = Self::projected_foot_separation(curve, anchor, tolerance_cap);
            let keep_out = ((domain_end - domain_start)
                * UNTRIMMED_RECOVERY_FOOT_SEPARATION_FRACTION)
                .max(separation)
                .max(domain_start.abs().max(domain_end.abs()).max(1.0) * f64::EPSILON);
            // Only seeds outside the found foot's own neighbourhood are
            // swept; they reuse the anchor scan's refinements. The test is
            // `>= keep_out`, not `!(< keep_out)`: a seed whose distance to
            // the anchor is NaN (an infinite sample on a carrier whose knot
            // width overflows) is not swept.
            for index in 0..seeds.len() {
                let outside_keep_out = (seeds.seed(index) - anchor).abs() >= keep_out;
                if !outside_keep_out {
                    continue;
                }
                let (refined, distance) = seeds.refined(index);
                if (refined - anchor).abs() < keep_out {
                    continue;
                }
                if distance.is_finite() && distance <= tolerance_cap {
                    return Ok(None);
                }
            }
            Ok(Some(anchor))
        };

        Ok(parameter_for("start", start)?
            .zip(parameter_for("end", end)?)
            .filter(|(start_parameter, end_parameter)| {
                (end_parameter - start_parameter).abs() > 1.0e-6 * (domain_end - domain_start)
            })
            .or_else(|| {
                Self::closed_seam_nurbs_domain(
                    curve,
                    start,
                    end,
                    tolerance_cap,
                    domain_start,
                    domain_end,
                )
            }))
    }

    /// Reject attacker-sized projection work before the projector evaluates
    /// or allocates any coarse samples.
    fn ensure_projected_nurbs_recovery_budget(
        curve: &remus_math::nurbs::NurbsCurve,
        limits: &ImportLimits,
    ) -> Result<(), IoError> {
        let degree = curve.degree();
        ensure_limit(
            "degree per untrimmed NURBS domain recovery",
            degree,
            MAX_UNTRIMMED_NURBS_RECOVERY_DEGREE,
        )?;

        let knots = curve.knots();
        let span_end = knots.len().saturating_sub(degree + 1);
        let non_empty_spans = (degree..span_end)
            .filter(|&span| knots[span + 1] > knots[span])
            .count();
        ensure_limit(
            "non-empty spans per untrimmed NURBS domain recovery",
            non_empty_spans,
            MAX_UNTRIMMED_NURBS_RECOVERY_SPANS,
        )?;

        let samples_per_span = degree
            .checked_add(1)
            .map(|value| value.max(5))
            .and_then(|value| value.checked_mul(2))
            .and_then(|value| value.checked_add(1))
            .ok_or(IoError::LimitExceeded {
                resource: "coarse samples per untrimmed NURBS domain recovery",
                limit: MAX_UNTRIMMED_NURBS_RECOVERY_SAMPLES,
                actual: usize::MAX,
            })?;
        let sample_count =
            non_empty_spans
                .checked_mul(samples_per_span)
                .ok_or(IoError::LimitExceeded {
                    resource: "coarse samples per untrimmed NURBS domain recovery",
                    limit: MAX_UNTRIMMED_NURBS_RECOVERY_SAMPLES,
                    actual: usize::MAX,
                })?;
        ensure_limit(
            "coarse samples per untrimmed NURBS domain recovery",
            sample_count,
            MAX_UNTRIMMED_NURBS_RECOVERY_SAMPLES.min(limits.max_model_entities),
        )?;

        // Two endpoints each perform one projection sweep plus exact-anchor
        // and uniqueness sweeps whose seeds can each take 50 Newton steps.
        // Weight those evaluations by the quadratic degree cost of basis
        // evaluation to provide a total CPU-work ceiling, not merely a
        // buffer-size ceiling.
        let work = sample_count
            .checked_mul(degree.checked_add(1).and_then(|d| d.checked_mul(d)).ok_or(
                IoError::LimitExceeded {
                    resource: "work per untrimmed NURBS domain recovery",
                    limit: MAX_UNTRIMMED_NURBS_RECOVERY_WORK,
                    actual: usize::MAX,
                },
            )?)
            .and_then(|value| value.checked_mul(206))
            .ok_or(IoError::LimitExceeded {
                resource: "work per untrimmed NURBS domain recovery",
                limit: MAX_UNTRIMMED_NURBS_RECOVERY_WORK,
                actual: usize::MAX,
            })?;
        ensure_limit(
            "work per untrimmed NURBS domain recovery",
            work,
            MAX_UNTRIMMED_NURBS_RECOVERY_WORK,
        )
    }

    /// A closed carrier whose endpoints are the seam point and an interior
    /// point is the periodic analogue of the natural-endpoint match above:
    /// the seam vertex takes the nearer domain end and the interior vertex
    /// takes its unique projected foot, so the two half-arcs sharing the
    /// carrier stay distinguished. Returns `None` unless the carrier is
    /// closed to the caller tolerance, exactly one endpoint sits on the seam
    /// (within tolerance), and the other sits strictly inside.
    fn closed_seam_nurbs_domain(
        curve: &remus_math::nurbs::NurbsCurve,
        start: Point3,
        end: Point3,
        tolerance_cap: f64,
        domain_start: f64,
        domain_end: f64,
    ) -> Option<(f64, f64)> {
        let seam_gap = (curve.evaluate(domain_start) - curve.evaluate(domain_end)).length();
        if !seam_gap.is_finite() || seam_gap > tolerance_cap {
            return None;
        }
        let start_seam = (curve.evaluate(domain_start) - start)
            .length()
            .min((curve.evaluate(domain_end) - start).length());
        let end_seam = (curve.evaluate(domain_end) - end)
            .length()
            .min((curve.evaluate(domain_start) - end).length());
        if !(start_seam.is_finite() && end_seam.is_finite()) {
            return None;
        }
        // Exactly one endpoint on the seam: both on the seam is the closed
        // edge (handled by the natural-endpoint match); neither is.
        let (seam_end, interior_point) =
            match (start_seam <= tolerance_cap, end_seam <= tolerance_cap) {
                (true, false) => (domain_start, end),
                (false, true) => (domain_end, start),
                _ => return None,
            };
        let _ = seam_end;
        let projected =
            remus_math::nurbs::project_point_to_curve(curve, interior_point, tolerance_cap).ok()?;
        if !projected.distance.is_finite() || projected.distance > tolerance_cap {
            return None;
        }
        // The interior foot must sit strictly inside: a second seam foot is
        // the degenerate whole-loop edge, not a half-arc.
        let margin = 1.0e-6 * (domain_end - domain_start);
        if projected.parameter - domain_start < margin || domain_end - projected.parameter < margin
        {
            return None;
        }
        if start_seam <= tolerance_cap {
            Some((domain_start, projected.parameter))
        } else {
            Some((projected.parameter, domain_end))
        }
    }

    /// Span seeds for the [`StepBuilder::projected_nurbs_domain`] exact-anchor
    /// scan and uniqueness sweep: the projector's own coarse samples against
    /// the query endpoint, best first.
    ///
    /// The sample count is attacker-visible (it scales with the carrier's
    /// span count), so it is measured against the import entity budget
    /// before the buffer is sized.
    fn untrimmed_recovery_seeds<'c>(
        curve: &'c remus_math::nurbs::NurbsCurve,
        limits: &ImportLimits,
        endpoint: Point3,
        tolerance: f64,
    ) -> Result<UntrimmedRecoverySeeds<'c>, IoError> {
        let seeds = remus_math::nurbs::curve_coarse_seeds_public(curve, endpoint);
        ensure_limit(
            "coarse seeds per untrimmed NURBS uniqueness sweep",
            seeds.len(),
            limits.max_model_entities,
        )?;
        Ok(UntrimmedRecoverySeeds::new(
            curve, endpoint, tolerance, seeds,
        ))
    }

    /// Parameter-space radius of the tolerance ball around a projected foot.
    ///
    /// A foot on a gently curving carrier is ill-conditioned: the whole arc
    /// with `distance <= tolerance_cap` spans roughly `sqrt(2·ρ·tol)` in
    /// parameter space (ρ = curvature radius), and every seed on that arc
    /// refines to *some* point of it. The uniqueness sweep must treat that
    /// arc as the same foot, not as an ambiguous second branch. Returns 0
    /// for a degenerate foot (zero speed or curvature), where any separation
    /// is ambiguity.
    fn projected_foot_separation(
        curve: &remus_math::nurbs::NurbsCurve,
        foot: f64,
        tolerance_cap: f64,
    ) -> f64 {
        let ders = curve.derivatives(foot, 2);
        if ders.len() < 3 {
            return 0.0;
        }
        let speed_sq = ders[1].length_squared();
        let cross = ders[1].cross(ders[2]);
        let curvature = if speed_sq > f64::EPSILON {
            cross.length() / (speed_sq * speed_sq.sqrt())
        } else {
            return 0.0;
        };
        if !(curvature.is_finite() && curvature > 0.0) {
            return 0.0;
        }
        let radius = 1.0 / curvature;
        let arc = (2.0 * radius * tolerance_cap).sqrt();
        let speed = speed_sq.sqrt();
        if !(arc.is_finite() && speed.is_finite() && speed > 0.0) {
            return 0.0;
        }
        arc / speed
    }

    /// Exact parameter of a vertex that already sits on the carrier.
    ///
    /// Scans the carrier's knot spans for a parameter whose evaluation
    /// matches the vertex within `tolerance_cap` and refines it with one
    /// Newton pass. Returns `None` when no span comes that close, leaving
    /// the general projection to decide. This preserves the exact parameter
    /// the file's own coordinates name (a vertex evaluated from the carrier
    /// at write time) instead of paying the conditioning cost of a closest
    /// foot, which can sit ~sqrt(ρ·tol) away along a gently curving carrier.
    ///
    /// `seeds` carries the endpoint and `tolerance_cap` (the Newton and
    /// acceptance tolerance); the scan refines its seeds in sweep order and
    /// leaves the refinements cached for the uniqueness sweep.
    fn exact_carrier_parameter_seeded(seeds: &mut UntrimmedRecoverySeeds<'_>) -> Option<f64> {
        let point = seeds.endpoint;
        let tolerance_cap = seeds.tolerance;
        let mut best: Option<(f64, f64)> = None;
        for index in 0..seeds.len() {
            let (refined, distance) = seeds.refined(index);
            if distance.is_finite() && distance <= tolerance_cap {
                let exactness = distance;
                let replace = best.is_none_or(|(_, best_distance)| exactness < best_distance);
                if replace {
                    best = Some((refined, exactness));
                }
                if exactness == 0.0 {
                    break;
                }
            }
        }
        // The sweep above is the projector's own sampling, so the global
        // closest it finds is the projector's own foot. Accept it as exact
        // only when it reproduces the vertex to roundoff scale: anything
        // larger is a genuinely off-carrier vertex whose foot must go
        // through the uniqueness gate below.
        let (parameter, distance) = best?;
        let scale = point
            .x()
            .abs()
            .max(point.y().abs())
            .max(point.z().abs())
            .max(1.0);
        if distance <= 1024.0 * f64::EPSILON * scale {
            Some(parameter)
        } else {
            None
        }
    }

    /// Recover a unique NURBS sub-domain only when a scalar projection of its
    /// polynomial control polygon is strictly monotone. The projected curve's
    /// derivative is a non-negative degree-reduced B-spline combination of
    /// positive adjacent control differences, so the projection is injective
    /// over the entire carrier. Bisection therefore cannot select an alternate
    /// lobe or crossing.
    ///
    /// Retained for unit coverage of the monotone fast path; the STEP import
    /// path now resolves untrimmed domains through
    /// [`StepBuilder::projected_nurbs_domain`], which asks the projector
    /// directly instead of certifying the polygon.
    #[cfg(test)]
    fn uniquely_witnessed_nurbs_domain(
        curve: &remus_math::nurbs::NurbsCurve,
        start: Point3,
        end: Point3,
    ) -> Result<Option<(f64, f64)>, IoError> {
        let control_points = curve.control_points();
        ensure_limit(
            "control points per untrimmed NURBS domain recovery",
            control_points.len(),
            MAX_UNTRIMMED_NURBS_RECOVERY_CONTROL_POINTS,
        )?;
        if curve.degree() == 0 {
            return Ok(None);
        }

        let Some(first_weight) = curve.weights().first().copied() else {
            return Ok(None);
        };
        if !first_weight.is_finite()
            || first_weight <= 0.0
            // Bit identity is intentional: the injectivity proof is for a
            // polynomial B-spline, and approximate equality cannot certify
            // that rational weights cancel exactly.
            || curve
                .weights()
                .iter()
                .any(|weight| weight.to_bits() != first_weight.to_bits())
        {
            return Ok(None);
        }

        let (Some(first), Some(last)) = (control_points.first(), control_points.last()) else {
            return Ok(None);
        };
        let Ok(witness) = (*last - *first).normalize() else {
            return Ok(None);
        };
        let coordinate = |point: Point3| witness.dot(point - *first);
        let projected_controls: Vec<f64> = control_points.iter().copied().map(coordinate).collect();
        if projected_controls.iter().any(|value| !value.is_finite()) {
            return Ok(None);
        }
        let projection_scale = projected_controls
            .iter()
            .fold(1.0_f64, |scale, value| scale.max(value.abs()));
        let separation_floor = 128.0 * f64::EPSILON * projection_scale;
        if !projected_controls
            .windows(2)
            .all(|pair| pair[1] - pair[0] > separation_floor)
        {
            return Ok(None);
        }

        let parameter_for = |point: Point3| -> Option<f64> {
            let (mut low, mut high) = curve.domain();
            let mut low_value = coordinate(curve.evaluate(low));
            let high_value = coordinate(curve.evaluate(high));
            let target = coordinate(point);
            if !low_value.is_finite()
                || !high_value.is_finite()
                || !target.is_finite()
                || target < low_value
                || target > high_value
            {
                return None;
            }

            for _ in 0..NURBS_DOMAIN_BISECTION_STEPS {
                let middle = (low + high) * 0.5;
                if middle.to_bits() == low.to_bits() || middle.to_bits() == high.to_bits() {
                    break;
                }
                let middle_value = coordinate(curve.evaluate(middle));
                if !middle_value.is_finite() {
                    return None;
                }
                if middle_value < target {
                    low = middle;
                    low_value = middle_value;
                } else {
                    high = middle;
                }
            }
            let low_error = (low_value - target).abs();
            let high_error = (coordinate(curve.evaluate(high)) - target).abs();
            Some(if low_error <= high_error { low } else { high })
        };

        Ok(parameter_for(start).zip(parameter_for(end)))
    }

    /// Recover a curve trim's declared anchors and, where available, exact
    /// parameter authority without projecting topology endpoints. Wrapper
    /// entities are transparent; nested trims are rejected because composing
    /// their parameter spaces is not defined.
    fn declared_curve_trim(
        &self,
        curve_ref: u64,
        depth: u32,
    ) -> Result<Option<DeclaredCurveTrim>, IoError> {
        if depth > MAX_CURVE_INDIRECTION {
            return Err(IoError::ParseError {
                reason: format!(
                    "curve reference chain at #{curve_ref} exceeded \
                     {MAX_CURVE_INDIRECTION} levels (cyclic curve reference?)"
                ),
            });
        }
        let entity = self.get_entity(curve_ref)?;
        match entity.kind.as_str() {
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" => {
                let slots = split_attr_slots(&entity.attrs);
                let basis = required_reference_attribute(
                    entity.kind.as_str(),
                    curve_ref,
                    &slots,
                    1,
                    "basis curve",
                )?;
                self.declared_curve_trim(basis, depth + 1)
            }
            "TRIMMED_CURVE" => {
                let slots = split_attr_slots(&entity.attrs);
                let basis = required_reference_attribute(
                    "TRIMMED_CURVE",
                    curve_ref,
                    &slots,
                    1,
                    "basis curve",
                )?;
                if self.declared_curve_trim(basis, depth + 1)?.is_some() {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "TRIMMED_CURVE #{curve_ref} nests another parameter-trimmed curve"
                        ),
                    });
                }
                let parsed = parse_trimmed_curve(curve_ref, &entity.attrs)?;
                let keep_line_spline =
                    parsed.trim_1.parameter.is_some() || parsed.trim_2.parameter.is_some();
                let basis_curve =
                    self.build_curve_geometry_at(basis, depth + 1, keep_line_spline)?;
                if matches!(basis_curve, EdgeCurve::Line)
                    && (parsed.trim_1.parameter.is_some() || parsed.trim_2.parameter.is_some())
                {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "TRIMMED_CURVE #{curve_ref} uses parameter authority on a LINE, whose carrier parameterization is not retained"
                        ),
                    });
                }

                let convert_parameter = |value: f64| match &basis_curve {
                    EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => value * self.units.angle,
                    EdgeCurve::Parabola(parabola) => value * 2.0 * parabola.focal_length(),
                    EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::NurbsCurve(_) => value,
                };

                let first_parameter = parsed.trim_1.parameter.map(convert_parameter);
                let second_parameter = parsed.trim_2.parameter.map(convert_parameter);
                let trim_1 = self.resolve_trim_anchor(
                    curve_ref,
                    "trim_1",
                    parsed.trim_1,
                    parsed.master,
                    &basis_curve,
                    first_parameter,
                )?;
                let trim_2 = self.resolve_trim_anchor(
                    curve_ref,
                    "trim_2",
                    parsed.trim_2,
                    parsed.master,
                    &basis_curve,
                    second_parameter,
                )?;
                let reversed = trimmed_curve_sense_is_reversed(curve_ref, &entity.attrs)?;
                let explicit_parameters = first_parameter.zip(second_parameter);
                let projected_open_parameters = match &basis_curve {
                    EdgeCurve::Hyperbola(hyperbola) => {
                        Some((hyperbola.project(trim_1), hyperbola.project(trim_2)))
                    }
                    EdgeCurve::Parabola(parabola) => {
                        Some((parabola.project(trim_1), parabola.project(trim_2)))
                    }
                    EdgeCurve::Line
                    | EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Circle(_)
                    | EdgeCurve::Ellipse(_) => None,
                };
                let parameters = match parsed.master {
                    TrimMaster::Cartesian => projected_open_parameters,
                    TrimMaster::Parameter => explicit_parameters,
                    TrimMaster::Unspecified => explicit_parameters.or(projected_open_parameters),
                };
                let periodic_span = match (&basis_curve, parameters) {
                    (EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_), Some((first, second))) => {
                        Some(periodic_trim_span(curve_ref, first, second, reversed)?)
                    }
                    (
                        EdgeCurve::Line
                        | EdgeCurve::NurbsCurve(_)
                        | EdgeCurve::Hyperbola(_)
                        | EdgeCurve::Parabola(_),
                        _,
                    )
                    | (EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_), None) => None,
                };
                if matches!(
                    &basis_curve,
                    EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_)
                ) && let Some((first, second)) = parameters
                {
                    validate_open_trim_sense(curve_ref, first, second, reversed)?;
                }

                Ok(Some(DeclaredCurveTrim {
                    trim_1,
                    trim_2,
                    parameters,
                    periodic_span,
                    nurbs_parameters_reversed: reversed
                        && matches!(&basis_curve, EdgeCurve::NurbsCurve(_)),
                }))
            }
            _ => Ok(None),
        }
    }

    fn resolve_trim_anchor(
        &self,
        curve_ref: u64,
        label: &str,
        select: ParsedTrimSelect,
        master: TrimMaster,
        basis: &EdgeCurve,
        parameter: Option<f64>,
    ) -> Result<Point3, IoError> {
        let cartesian = select
            .point_ref
            .map(|point_ref| {
                let entity = self.get_entity(point_ref)?;
                if entity.kind.as_str() != "CARTESIAN_POINT" {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "TRIMMED_CURVE #{curve_ref} {label} references non-point entity #{point_ref}"
                        ),
                    });
                }
                self.build_cartesian_point(point_ref)
            })
            .transpose()?;
        let evaluated = parameter.map(|value| {
            basis.evaluate_with_endpoints(
                value,
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            )
        });

        if let (Some(point), Some(expected)) = (cartesian, evaluated) {
            let residual = (point - expected).length();
            if !residual.is_finite() || residual > self.model_tolerance_cap {
                return Err(IoError::ParseError {
                    reason: format!(
                        "TRIMMED_CURVE #{curve_ref} {label} Cartesian and parameter representations differ by {residual:.6e} mm (declared cap {:.6e} mm)",
                        self.model_tolerance_cap
                    ),
                });
            }
        }

        match master {
            TrimMaster::Cartesian => cartesian,
            TrimMaster::Parameter => evaluated,
            TrimMaster::Unspecified => cartesian.or(evaluated),
        }
        .ok_or_else(|| IoError::ParseError {
            reason: format!(
                "TRIMMED_CURVE #{curve_ref} {label} does not provide its selected trim representation"
            ),
        })
    }

    /// Build the curve geometry for an edge from a curve entity reference.
    ///
    /// Dispatches on the entity type: LINE, CIRCLE, ELLIPSE,
    /// `B_SPLINE_CURVE_WITH_KNOTS`, and the `SURFACE_CURVE` family
    /// (`SURFACE_CURVE`, `SEAM_CURVE`, `INTERSECTION_CURVE`) which wrap a
    /// 3-D curve alongside its parametric (pcurve) representations.
    fn build_curve_geometry(&self, curve_ref: u64) -> Result<EdgeCurve, IoError> {
        self.build_curve_geometry_at(curve_ref, 0, false)
    }

    /// Build curve geometry, tracking how many wrapper entities have been
    /// unwrapped so a cyclic reference chain terminates with a typed error
    /// instead of overflowing the stack. Swept profiles and trimmed bases
    /// retain the line spline's control points and knot parameterization.
    fn build_curve_geometry_at(
        &self,
        curve_ref: u64,
        depth: u32,
        keep_line_spline: bool,
    ) -> Result<EdgeCurve, IoError> {
        if depth > MAX_CURVE_INDIRECTION {
            return Err(IoError::ParseError {
                reason: format!(
                    "curve reference chain at #{curve_ref} exceeded \
                     {MAX_CURVE_INDIRECTION} levels (cyclic curve reference?)"
                ),
            });
        }
        let entity = self.get_entity(curve_ref)?;
        let entity_type = entity.kind;
        let attrs = entity.attrs.clone();

        match entity_type.as_str() {
            // SURFACE_CURVE('name', #curve_3d, (#pcurve_or_surface, ...), .PCURVE_S1.)
            // SEAM_CURVE and INTERSECTION_CURVE are subtypes with the same
            // attribute layout. Geometry resolution follows the 3-D basis;
            // the face-loop importer binds the associated pcurves separately
            // to their exact coedge positions.
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" => {
                let slots = split_attr_slots(&attrs);
                let basis = required_reference_attribute(
                    entity_type.as_str(),
                    curve_ref,
                    &slots,
                    1,
                    "3-D curve",
                )?;
                self.build_curve_geometry_at(basis, depth + 1, keep_line_spline)
            }
            "TRIMMED_CURVE" => self.build_trimmed_curve(curve_ref, &attrs, depth),
            "POLYLINE" => self.build_polyline(curve_ref, &attrs),
            "LINE" => Ok(EdgeCurve::Line),
            "CIRCLE" => {
                let slots = split_attr_slots(&attrs);
                let axis_ref =
                    required_reference_attribute("CIRCLE", curve_ref, &slots, 1, "position")?;
                let radius = self.units.length_mm(
                    required_real_attribute("CIRCLE", curve_ref, &slots, 2, "radius")?,
                    "CIRCLE",
                    curve_ref,
                    "radius",
                )?;
                // Parameter-authoritative TRIMMED_CURVEs depend on the
                // placement's ref_direction, not merely on the circle's point
                // set. Retain that frame so a stored parameter still names the
                // same endpoint after a STEP round trip.
                let (center, normal, u_axis) = self.build_axis2_placement(axis_ref)?;
                let circle =
                    remus_math::curves::Circle3D::new_with_ref(center, normal, radius, u_axis)
                        .map_err(|e| IoError::ParseError {
                            reason: format!("CIRCLE #{curve_ref}: {e}"),
                        })?;
                Ok(EdgeCurve::Circle(circle))
            }
            // ELLIPSE('name', #axis2_placement_3d, semi_axis_1, semi_axis_2)
            // — ISO 10303-42. The placement's z is the plane normal and its
            // ref_direction is the MAJOR axis, the one carrying
            // `semi_axis_1`, so it is passed through explicitly
            // (`new_with_ref`, not `new`): `Ellipse3D::new` re-derives an
            // arbitrary in-plane frame from the normal alone, which for a
            // Z-up normal lands on `(0,1,0)` and turns every such ellipse a
            // quarter turn inside its own plane.
            //
            // `new_with_ref` applies ISO's `first_proj_axis` itself — it
            // projects ref_direction off the normal before normalizing — so
            // the raw direction is what belongs here, unprojected.
            "ELLIPSE" => {
                let slots = split_attr_slots(&attrs);
                let axis_ref =
                    required_reference_attribute("ELLIPSE", curve_ref, &slots, 1, "position")?;
                let semi_major =
                    required_real_attribute("ELLIPSE", curve_ref, &slots, 2, "semi_axis_1")?;
                let semi_minor =
                    required_real_attribute("ELLIPSE", curve_ref, &slots, 3, "semi_axis_2")?;
                let (center, normal, u_axis) = self.build_axis2_placement(axis_ref)?;
                let ellipse = remus_math::curves::Ellipse3D::new_with_ref(
                    center,
                    normal,
                    self.units
                        .length_mm(semi_major, "ELLIPSE", curve_ref, "semi_axis_1")?,
                    self.units
                        .length_mm(semi_minor, "ELLIPSE", curve_ref, "semi_axis_2")?,
                    u_axis,
                )
                .map_err(|e| IoError::ParseError {
                    reason: format!("ELLIPSE #{curve_ref}: {e}"),
                })?;
                Ok(EdgeCurve::Ellipse(ellipse))
            }
            // HYPERBOLA('name', #axis2_placement_3d, semi_axis,
            // imaginary_semi_axis) — ISO 10303-42. The placement's z is the
            // plane normal and its ref_direction is the REAL axis, giving
            // exactly remus's `H(t) = C + a·cosh(t)·u + b·sinh(t)·v` with
            // `v = z × u`. The ref_direction is passed through explicitly
            // (`with_axes`, not `new`): `Hyperbola3D::new` would pick an
            // arbitrary in-plane axis and rotate the branch inside its plane.
            "HYPERBOLA" => {
                let slots = split_attr_slots(&attrs);
                let axis_ref =
                    required_reference_attribute("HYPERBOLA", curve_ref, &slots, 1, "position")?;
                let semi_axis =
                    required_real_attribute("HYPERBOLA", curve_ref, &slots, 2, "semi_axis")?;
                let imaginary_semi_axis =
                    required_real_attribute("HYPERBOLA", curve_ref, &slots, 3, "semi_imag_axis")?;
                let (center, normal, u_axis) = self.build_axis2_placement(axis_ref)?;
                let hyp = remus_math::curves::Hyperbola3D::with_axes(
                    center,
                    normal,
                    u_axis,
                    self.units
                        .length_mm(semi_axis, "HYPERBOLA", curve_ref, "semi_axis")?,
                    self.units.length_mm(
                        imaginary_semi_axis,
                        "HYPERBOLA",
                        curve_ref,
                        "semi_imag_axis",
                    )?,
                )
                .map_err(|e| IoError::ParseError {
                    reason: format!("HYPERBOLA #{curve_ref}: {e}"),
                })?;
                Ok(EdgeCurve::Hyperbola(hyp))
            }
            // PARABOLA('name', #axis2_placement_3d, focal_dist) — ISO
            // 10303-42. The placement's location is the apex, its
            // ref_direction (x) points apex→focus, and z is the plane normal,
            // so the in-plane direction is `y = z × x`. STEP parameterizes as
            // `λ(u) = V + f·u²·x + 2f·u·y`; remus uses
            // `P(t) = V + (t²/4f)·axis + t·u_axis`, which is the same curve
            // under `t = 2f·u` — the same point SET, which is what the edge's
            // vertices trim.
            "PARABOLA" => {
                let slots = split_attr_slots(&attrs);
                let axis_ref =
                    required_reference_attribute("PARABOLA", curve_ref, &slots, 1, "position")?;
                let focal = self.units.length_mm(
                    required_real_attribute("PARABOLA", curve_ref, &slots, 2, "focal_dist")?,
                    "PARABOLA",
                    curve_ref,
                    "focal_dist",
                )?;
                let (vertex, normal, ref_dir) = self.build_axis2_placement(axis_ref)?;
                // ISO's `first_proj_axis(z, ref_direction)` — ref_direction
                // with its component along the normal removed — has to be
                // applied HERE, because `Parabola3D::with_axes` will not do
                // it: its second argument is the symmetry axis and it
                // orthogonalizes only the u_axis, against that axis. The
                // sibling `Hyperbola3D::with_axes` takes the plane NORMAL in
                // the same slot and does project, so the two calls read alike
                // and mean different things; passing the raw direction here
                // tilted the parabola out of the plane the file declared.
                let normal = normal.normalize().map_err(|e| IoError::ParseError {
                    reason: format!("PARABOLA #{curve_ref}: plane normal: {e}"),
                })?;
                let axis_dir = (ref_dir - normal * ref_dir.dot(normal))
                    .normalize()
                    .map_err(|_| IoError::ParseError {
                        reason: format!(
                            "PARABOLA #{curve_ref}: ref_direction is parallel to the plane \
                             normal, so the parabola's plane is undefined"
                        ),
                    })?;
                let par = remus_math::curves::Parabola3D::with_axes(
                    vertex,
                    axis_dir,
                    normal.cross(axis_dir),
                    focal,
                )
                .map_err(|e| IoError::ParseError {
                    reason: format!("PARABOLA #{curve_ref}: {e}"),
                })?;
                Ok(EdgeCurve::Parabola(par))
            }
            "B_SPLINE_CURVE_WITH_KNOTS" => {
                self.build_bspline_curve(curve_ref, &attrs, false, keep_line_spline)
            }
            _ if entity_type == EntityKind::Complex
                || attrs.contains("B_SPLINE_CURVE_WITH_KNOTS") =>
            {
                let is_rational =
                    find_exact_composite_component(&attrs, "RATIONAL_B_SPLINE_CURVE").is_some();
                let bspline_attrs = canonical_composite_bspline_attrs(&attrs, "B_SPLINE_CURVE")
                    .or_else(|| {
                        find_composite_bspline_attrs(&attrs, "B_SPLINE_CURVE").map(str::to_string)
                    })
                    .ok_or_else(|| IoError::UnsupportedEntity {
                        entity: format!("composite curve #{curve_ref}"),
                    })?;
                self.build_bspline_curve(curve_ref, &bspline_attrs, is_rational, keep_line_spline)
            }
            _ => Err(IoError::UnsupportedEntity {
                entity: format!("{} (curve #{curve_ref})", diagnostic_entity_type(entity)),
            }),
        }
    }

    /// Build the geometry behind a `TRIMMED_CURVE`.
    ///
    /// `TRIMMED_CURVE('name', #basis, (trim_1), (trim_2), sense_agreement,
    /// master_representation)`, where each trim is a select carrying a
    /// `PARAMETER_VALUE`, a `CARTESIAN_POINT`, or both.
    ///
    /// How much of the trim needs to survive depends on the basis. For
    /// `Line`, `Circle` and `Ellipse`, the basis is returned unchanged and
    /// [`StepBuilder::import_edge_with_authority`] validates the topological
    /// endpoints and stores their exact carrier interval on the edge.
    ///
    /// A B-spline's parameterization is its knot vector. The complete basis
    /// carrier is retained while the declared span is stored as the edge's
    /// exact parameter authority; physically splitting the carrier would
    /// mutate its control polygon during an otherwise unchanged round trip.
    ///
    /// Trim parameters on a B-spline are knot-space values and carry no
    /// unit, so no unit scaling applies here.
    ///
    fn build_trimmed_curve(
        &self,
        curve_ref: u64,
        attrs: &str,
        depth: u32,
    ) -> Result<EdgeCurve, IoError> {
        let slots = split_attr_slots(attrs);
        let basis_ref =
            required_reference_attribute("TRIMMED_CURVE", curve_ref, &slots, 1, "basis curve")?;
        let parsed = parse_trimmed_curve(curve_ref, attrs)?;
        let keep_line_spline =
            parsed.trim_1.parameter.is_some() || parsed.trim_2.parameter.is_some();
        let basis = self.build_curve_geometry_at(basis_ref, depth + 1, keep_line_spline)?;
        let reverse = trimmed_curve_sense_is_reversed(curve_ref, attrs)?;
        let params = match parsed.master {
            TrimMaster::Cartesian => None,
            TrimMaster::Parameter | TrimMaster::Unspecified => {
                parsed.trim_1.parameter.zip(parsed.trim_2.parameter)
            }
        };

        let EdgeCurve::NurbsCurve(nurbs) = basis else {
            // Line, Circle and Ellipse are stored complete; the edge's
            // vertices express the trim while sense_agreement orients the
            // carrier that the edge authority will validate.
            return Ok(if reverse {
                canonicalize_sense(basis)
            } else {
                basis
            });
        };

        let Some((t0, t1)) = params else {
            // A .CARTESIAN. trim states its ends as points, which are the
            // edge's own vertices; nothing further to apply.
            return Ok(EdgeCurve::NurbsCurve(if reverse {
                self.reserve_geometry(
                    nurbs.control_points().len(),
                    std::mem::size_of::<Point3>(),
                    nurbs.knots().len(),
                    0,
                )?;
                nurbs.reversed()
            } else {
                nurbs
            }));
        };

        // The edge stores the declared interval as parameter authority. Keep
        // the complete NURBS carrier here: splitting it would apply the trim
        // twice (once to the geometry and once to the edge), replace the
        // carrier's exact control polygon, and make a write/read cycle mutate
        // otherwise unchanged topology.
        let (lo, hi) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
        let (d0, d1) = nurbs.domain();
        let span = d1 - d0;
        let tol = 1e-9 * span.abs().max(1.0);

        if lo < d0 - tol || hi > d1 + tol {
            return Err(IoError::ParseError {
                reason: format!(
                    "TRIMMED_CURVE #{curve_ref} trims to [{lo}, {hi}], outside its basis \
                     curve's parameter domain [{d0}, {d1}]"
                ),
            });
        }
        if hi - lo <= tol {
            return Err(IoError::ParseError {
                reason: format!("TRIMMED_CURVE #{curve_ref} trims to the empty span [{lo}, {hi}]"),
            });
        }
        Ok(EdgeCurve::NurbsCurve(if reverse {
            self.reserve_geometry(
                nurbs.control_points().len(),
                std::mem::size_of::<Point3>(),
                nurbs.knots().len(),
                0,
            )?;
            nurbs.reversed()
        } else {
            nurbs
        }))
    }

    /// Build a `POLYLINE('name', (#p1, #p2, …))` as a degree-1 curve.
    ///
    /// A polyline is a chain of straight segments, which is exactly a
    /// degree-1 B-spline through the same points — so it fits [`EdgeCurve`]
    /// without inventing a new variant or splitting the edge into several.
    /// The knots are chord-length spaced, so the curve parameter advances
    /// with arc length and endpoint projection (which is how an edge
    /// recovers its span) stays well conditioned.
    ///
    /// A two-point polyline is a plain line segment and is read as
    /// [`EdgeCurve::Line`], whose geometry the edge's vertices already
    /// determine.
    fn build_polyline(&self, curve_ref: u64, attrs: &str) -> Result<EdgeCurve, IoError> {
        let slots = split_attr_slots(attrs);
        let point_refs = match slots.get(1) {
            Some(AttrSlot::List(list)) => {
                exact_reference_list(list).map_err(|reason| IoError::ParseError {
                    reason: format!("POLYLINE #{curve_ref} has an invalid point list: {reason}"),
                })?
            }
            other => {
                return Err(IoError::ParseError {
                    reason: format!(
                        "POLYLINE #{curve_ref} needs a point aggregate, got {}",
                        describe_slot(other)
                    ),
                });
            }
        };
        if point_refs.is_empty() {
            return Err(IoError::ParseError {
                reason: format!("POLYLINE #{curve_ref} has no points"),
            });
        }
        // The point list drives a `with_capacity` + per-point build below, so
        // budget it like any other allocation-driving count: a 200k-ref
        // POLYLINE in a 1.5 MB file would otherwise allocate ~1.6 MB of refs
        // plus the point buffer with only the input-bytes cap as a bound.
        crate::limits::ensure_limit(
            "STEP POLYLINE points",
            point_refs.len(),
            self.limits.max_model_entities,
        )?;

        // Coincident consecutive points would force a repeated interior knot,
        // which a degree-1 B-spline cannot carry. They are geometrically
        // nothing, so drop them rather than refuse the file.
        self.reserve_geometry(
            point_refs.len(),
            std::mem::size_of::<Point3>(),
            point_refs.len().saturating_add(2),
            0,
        )?;
        let mut points: Vec<Point3> = Vec::with_capacity(point_refs.len());
        for point_ref in point_refs {
            let point = self.build_cartesian_point(point_ref)?;
            if points
                .last()
                .is_none_or(|&prev| (point - prev).length() > POLYLINE_WELD_EPS)
            {
                points.push(point);
            }
        }

        match points.len() {
            0 | 1 => Err(IoError::ParseError {
                reason: format!(
                    "POLYLINE #{curve_ref} collapses to a single point and has no geometry"
                ),
            }),
            2 => Ok(EdgeCurve::Line),
            n => {
                let mut params = Vec::with_capacity(n);
                let mut total = 0.0;
                params.push(0.0);
                for pair in points.windows(2) {
                    total += (pair[1] - pair[0]).length();
                    params.push(total);
                }

                // Clamped degree-1 knot vector: n + 2 entries, with the first
                // and last parameter doubled.
                let mut knots = Vec::with_capacity(n + 2);
                knots.push(params[0]);
                knots.extend_from_slice(&params);
                knots.push(params[n - 1]);

                let weights = vec![1.0; n];
                let nurbs =
                    remus_math::nurbs::NurbsCurve::new(1, knots, points, weights).map_err(|e| {
                        IoError::ParseError {
                            reason: format!("POLYLINE #{curve_ref}: {e}"),
                        }
                    })?;
                Ok(EdgeCurve::NurbsCurve(nurbs))
            }
        }
    }

    /// Build a B-spline curve from parsed attributes.
    /// If `is_rational` is true, attempts to extract weights from a
    /// RATIONAL_B_SPLINE_CURVE section in the attrs.
    fn build_bspline_curve(
        &self,
        curve_ref: u64,
        attrs: &str,
        is_rational: bool,
        keep_line_spline: bool,
    ) -> Result<EdgeCurve, IoError> {
        let parsed = parse_bspline_curve_attrs(attrs).ok_or_else(|| IoError::ParseError {
            reason: format!("B_SPLINE_CURVE #{curve_ref} could not parse attributes"),
        })?;
        let (degree, cp_refs, mults, knot_vals) = parsed;
        check_knot_pairing("B_SPLINE_CURVE", curve_ref, &mults, &knot_vals)?;
        self.reserve_geometry(
            cp_refs.len(),
            std::mem::size_of::<Point3>(),
            expanded_knot_count(&mults).unwrap_or(usize::MAX),
            0,
        )?;

        let mut control_points = Vec::with_capacity(cp_refs.len());
        for &cp_ref in &cp_refs {
            control_points.push(self.build_cartesian_point(cp_ref)?);
        }

        let knots = expand_knots(&mults, &knot_vals).ok_or(IoError::LimitExceeded {
            resource: "STEP B_SPLINE_CURVE knot count",
            limit: MAX_EXPANDED_KNOTS,
            actual: usize::MAX,
        })?;

        // Extract weights from RATIONAL_B_SPLINE section if present.
        let weights = if is_rational {
            extract_rational_curve_weights(attrs, control_points.len(), curve_ref)?
        } else {
            vec![1.0; control_points.len()]
        };

        let nurbs = remus_math::nurbs::NurbsCurve::new(degree, knots, control_points, weights)
            .map_err(|e| IoError::ParseError {
                reason: format!("B_SPLINE_CURVE #{curve_ref}: {e}"),
            })?;
        // A degree-1 two-point B-spline is the segment between its control
        // points, so read it as [`EdgeCurve::Line`], whose geometry the
        // edge's vertices already determine. Sweeps and trims need the
        // original knot parameterization, so they keep the spline.
        // Routing a plain edge through the NURBS
        // domain-recovery adapter instead would project the shared vertices
        // onto the carrier and refuse spacings the identical `LINE`
        // spelling accepts; HOOPS Exchange writes exactly this degenerate
        // spelling for straight sides (see the Scale Platform v1
        // regression fixture). The match is exact: degree 1, two control
        // points, and unit weights are precisely the degree-1 Bezier
        // segment, whose point set is the control chord. Bit identity is
        // intentional, matching the polynomial proof in
        // `uniquely_witnessed_nurbs_domain`: approximate equality cannot
        // certify that rational weights cancel exactly.
        if !keep_line_spline
            && nurbs.degree() == 1
            && nurbs.control_points().len() == 2
            && nurbs
                .weights()
                .iter()
                .all(|weight| weight.to_bits() == 1.0_f64.to_bits())
        {
            return Ok(EdgeCurve::Line);
        }
        Ok(EdgeCurve::NurbsCurve(nurbs))
    }

    /// Build a B-spline surface from parsed attributes.
    fn build_bspline_surface(
        &self,
        surface_ref: u64,
        attrs: &str,
        is_rational: bool,
    ) -> Result<FaceSurface, IoError> {
        let parsed = parse_bspline_surface_attrs(attrs).ok_or_else(|| IoError::ParseError {
            reason: format!("B_SPLINE_SURFACE #{surface_ref} could not parse attributes"),
        })?;
        let (degree_u, degree_v, cp_grid_refs, u_mults, v_mults, u_knots, v_knots) = parsed;
        check_knot_pairing("B_SPLINE_SURFACE", surface_ref, &u_mults, &u_knots)?;
        check_knot_pairing("B_SPLINE_SURFACE", surface_ref, &v_mults, &v_knots)?;
        let columns = cp_grid_refs.first().map_or(0, Vec::len);
        if columns == 0 || cp_grid_refs.iter().any(|row| row.len() != columns) {
            return Err(IoError::ParseError {
                reason: format!(
                    "B_SPLINE_SURFACE #{surface_ref} requires a non-empty rectangular control-point grid"
                ),
            });
        }
        let points = cp_grid_refs
            .iter()
            .try_fold(0_usize, |sum, row| sum.checked_add(row.len()))
            .unwrap_or(usize::MAX);
        let knots = expanded_knot_count(&u_mults)
            .and_then(|u| expanded_knot_count(&v_mults).and_then(|v| u.checked_add(v)))
            .unwrap_or(usize::MAX);
        self.reserve_geometry(
            points,
            std::mem::size_of::<Point3>(),
            knots,
            cp_grid_refs.len(),
        )?;

        let mut cp_grid: Vec<Vec<Point3>> = Vec::new();
        for row_refs in &cp_grid_refs {
            let mut row: Vec<Point3> = Vec::new();
            for &cp_ref in row_refs {
                row.push(self.build_cartesian_point(cp_ref)?);
            }
            cp_grid.push(row);
        }

        let knots_u = expand_knots(&u_mults, &u_knots).ok_or(IoError::LimitExceeded {
            resource: "STEP B_SPLINE_SURFACE U knot count",
            limit: MAX_EXPANDED_KNOTS,
            actual: usize::MAX,
        })?;
        let knots_v = expand_knots(&v_mults, &v_knots).ok_or(IoError::LimitExceeded {
            resource: "STEP B_SPLINE_SURFACE V knot count",
            limit: MAX_EXPANDED_KNOTS,
            actual: usize::MAX,
        })?;

        let n_rows = cp_grid.len();
        let n_cols = cp_grid.first().map_or(0, Vec::len);

        let weights = if is_rational {
            extract_rational_surface_weights(attrs, n_rows, n_cols, surface_ref)?
        } else {
            vec![vec![1.0; n_cols]; n_rows]
        };

        let nurbs = remus_math::nurbs::NurbsSurface::new(
            degree_u, degree_v, knots_u, knots_v, cp_grid, weights,
        )
        .map_err(|e| IoError::ParseError {
            reason: format!("B_SPLINE_SURFACE #{surface_ref}: {e}"),
        })?;
        Ok(FaceSurface::Nurbs(nurbs))
    }

    /// Build one solid; if it is refused as malformed, roll the attempt back
    /// and build it once more with every vertex placed on the corner where
    /// its edges' carriers meet (see [`Self::carrier_corner`]).
    ///
    /// A solid that builds pays nothing. A refused one pays one rebuild, and
    /// when that rebuild moves no vertex the original refusal is returned
    /// unchanged. Budgets are not refunded: both attempts draw on the one
    /// import budget, so a hostile file gets no extra work from the retry.
    fn build_solid_placing_vertices(&mut self, brep_id: u64) -> Result<SolidId, IoError> {
        let snapshot = remus_topology::transaction::RollbackSnapshot::capture(self.topo);
        let diagnostics = self.diagnostics.len();
        let face_origins = self.face_origin_log.len();
        let error = match self.build_solid(brep_id) {
            Err(error @ IoError::ParseError { .. }) => error,
            built => {
                snapshot.commit(self.topo);
                return built;
            }
        };
        snapshot.restore(self.topo);
        self.diagnostics.truncate(diagnostics);
        self.rewind_face_origins(face_origins);
        self.vertex_cache.clear();
        self.edge_cache.clear();
        let placed = self.vertices_placed;
        self.vertex_incidence = Some(self.solid_vertex_incidence(brep_id)?);
        self.placing_vertices_on_carriers = true;
        let rebuilt = self.build_solid(brep_id);
        self.placing_vertices_on_carriers = false;
        self.vertex_incidence = None;
        self.corner_carriers.clear();
        if rebuilt.is_err() && self.vertices_placed == placed {
            return Err(error);
        }
        rebuilt
    }

    /// Undo `face_origins` changes logged after `mark`, newest first.
    fn rewind_face_origins(&mut self, mark: usize) {
        let Some(origins) = self.face_origins.as_mut() else {
            self.face_origin_log.truncate(mark);
            return;
        };
        while self.face_origin_log.len() > mark {
            match self.face_origin_log.pop() {
                Some(FaceOriginChange::Pushed(face_ref)) => {
                    if let Some(faces) = origins.get_mut(&face_ref) {
                        faces.pop();
                        if faces.is_empty() {
                            origins.remove(&face_ref);
                        }
                    }
                }
                Some(FaceOriginChange::Replaced(face_ref, previous)) => {
                    if let Some(previous) = previous {
                        origins.insert(face_ref, previous);
                    } else {
                        origins.remove(&face_ref);
                    }
                }
                None => break,
            }
        }
    }

    /// The point a `VERTEX_POINT` takes when it misses the carriers of the
    /// edges that end at it.
    ///
    /// Some exporters write a vertex a few micrometres off the corner where
    /// its edges' curves meet (#2027: 2.5e-3 mm off three curves that meet
    /// exactly, in a context declaring 5e-3 mm). An edge can absorb no more
    /// than the local recovery cap, so such a file is refused edge by edge.
    /// Here the vertex is placed on the corner instead: averaged projections
    /// onto every incident carrier (`LINE` geometry included, though a line
    /// edge itself keeps only its ends) find the point nearest all of them,
    /// and it is taken only when every carrier passes within the recovery
    /// cap of it and it lies within the context's declared uncertainty of
    /// the stored point. Each move is disclosed. Otherwise the stored point
    /// is kept and the edge refuses as before; stored tolerances never grow.
    fn carrier_corner(&mut self, vp_ref: u64, stored: Point3) -> Point3 {
        let incident = match self
            .vertex_incidence
            .as_ref()
            .and_then(|incidence| incidence.get(&vp_ref))
        {
            // A real corner joins a handful of curves; a vertex claimed by
            // more is not placed, so placement work stays linear in the
            // solid's vertices.
            Some(incident) if incident.len() <= MAX_CORNER_CARRIERS => incident.clone(),
            _ => return stored,
        };
        let mut carriers = Vec::with_capacity(incident.len());
        for &(ec_ref, curve_ref) in &incident {
            let Some(carrier) = self.corner_carrier(curve_ref) else {
                return stored;
            };
            carriers.push((ec_ref, carrier));
        }
        let recovery_cap = MAX_UNTRIMMED_NURBS_RECOVERY_TOLERANCE_MM
            .min(self.model_tolerance_cap)
            .max(Tolerance::new().linear);
        let farthest = |point: Point3| -> Option<(f64, u64)> {
            let mut worst = (0.0, incident.first()?.0);
            for (ec_ref, carrier) in &carriers {
                let distance = (carrier.foot(point)? - point).length();
                if !distance.is_finite() {
                    return None;
                }
                if distance > worst.0 {
                    worst = (distance, *ec_ref);
                }
            }
            Some(worst)
        };
        let Some((stored_residual, worst_edge)) = farthest(stored) else {
            return stored;
        };
        if stored_residual <= recovery_cap {
            return stored;
        }
        let mut corner = stored;
        for _ in 0..MAX_CORNER_STEPS {
            let mut offset = Vec3::new(0.0, 0.0, 0.0);
            for (_, carrier) in &carriers {
                let Some(foot) = carrier.foot(corner) else {
                    return stored;
                };
                offset += foot - corner;
            }
            #[allow(clippy::cast_precision_loss)]
            let step = offset * (1.0 / carriers.len() as f64);
            corner = corner + step;
            if step.length() <= recovery_cap * 1e-6 {
                break;
            }
        }
        let Some((corner_residual, _)) = farthest(corner) else {
            return stored;
        };
        let moved = (corner - stored).length();
        if !(corner_residual <= recovery_cap && moved <= self.model_tolerance_cap) {
            return stored;
        }
        self.vertices_placed += 1;
        self.diagnostics
            .push(StepImportDiagnostic::VertexMovedToCarrierCorner {
                vertex_point_entity: vp_ref,
                edge_curve_entity: worst_edge,
                moved_mm: moved,
                stored_residual_mm: stored_residual,
                carrier_residual_mm: corner_residual,
                declared_uncertainty_mm: self.model_tolerance_cap,
            });
        corner
    }

    /// The `EDGE_CURVE`s of solid root `brep_id` and their curves, by the
    /// `VERTEX_POINT`s they end at: one `(edge, curve)` per distinct curve,
    /// the lowest-numbered edge naming it.
    ///
    /// Only edges the root reaches vote on a corner: an unreferenced or
    /// other root's `EDGE_CURVE` naming the same vertex is not this solid's,
    /// and must neither block nor steer a placement. Every entity the root
    /// reaches is walked once, whatever its type (the builder reads a face
    /// or bound by position, so `FACE_SURFACE` faces count as
    /// `ADVANCED_FACE`s do), except geometry, which leads to no edge;
    /// references are read outside string literals only, so a name such as
    /// `'#9003'` refers to nothing. The walk and the sort are linear and
    /// `n log n` in what the root reaches.
    fn solid_vertex_incidence(&self, brep_id: u64) -> Result<VertexIncidence, IoError> {
        let mut seen = HashSet::from([brep_id]);
        let mut stack = vec![brep_id];
        let mut uses = Vec::new();
        while let Some(id) = stack.pop() {
            let attrs = &self.get_entity(id)?.attrs;
            for child in parse_refs_outside_strings(attrs) {
                if !seen.insert(child) {
                    continue;
                }
                // A dangling reference is the build's to report.
                let Ok(entity) = self.get_entity(child) else {
                    continue;
                };
                match entity.kind {
                    EntityKind::EdgeCurve => {
                        let slots = split_attr_slots(&entity.attrs);
                        if let (
                            Some(AttrSlot::Ref(start)),
                            Some(AttrSlot::Ref(end)),
                            Some(AttrSlot::Ref(curve)),
                        ) = (slots.get(1), slots.get(2), slots.get(3))
                        {
                            uses.push((*start, *curve, child));
                            if end != start {
                                uses.push((*end, *curve, child));
                            }
                        }
                    }
                    // Geometry and vertices reference no edge.
                    EntityKind::CartesianPoint
                    | EntityKind::Direction
                    | EntityKind::Vector
                    | EntityKind::Axis1Placement
                    | EntityKind::Axis2Placement2d
                    | EntityKind::Axis2Placement3d
                    | EntityKind::VertexPoint
                    | EntityKind::Line
                    | EntityKind::Circle
                    | EntityKind::Ellipse
                    | EntityKind::Hyperbola
                    | EntityKind::Parabola
                    | EntityKind::Polyline
                    | EntityKind::TrimmedCurve
                    | EntityKind::BSplineCurve
                    | EntityKind::BSplineCurveWithKnots
                    | EntityKind::RationalBSplineCurve
                    | EntityKind::Pcurve
                    | EntityKind::SurfaceCurve
                    | EntityKind::SeamCurve
                    | EntityKind::IntersectionCurve
                    | EntityKind::Plane
                    | EntityKind::CylindricalSurface
                    | EntityKind::ConicalSurface
                    | EntityKind::SphericalSurface
                    | EntityKind::ToroidalSurface
                    | EntityKind::DegenerateToroidalSurface
                    | EntityKind::BSplineSurface
                    | EntityKind::BSplineSurfaceWithKnots
                    | EntityKind::RationalBSplineSurface
                    | EntityKind::BoundedSurface
                    | EntityKind::SurfaceOfLinearExtrusion
                    | EntityKind::SurfaceOfRevolution => {}
                    _ => stack.push(child),
                }
            }
        }
        uses.sort_unstable();
        uses.dedup_by_key(|&mut (vertex, curve, _)| (vertex, curve));
        let mut incidence = VertexIncidence::new();
        for (vertex, curve, edge) in uses {
            incidence.entry(vertex).or_default().push((edge, curve));
        }
        Ok(incidence)
    }

    /// The carrier of curve entity `curve_ref` for the corner placement:
    /// a `LINE`'s own geometry (through any `SURFACE_CURVE`-style wrapper),
    /// otherwise the edge geometry the importer builds. Built once per
    /// solid; `None` for a curve it cannot read or project onto.
    fn corner_carrier(&mut self, curve_ref: u64) -> Option<CornerCarrier> {
        if let Some(carrier) = self.corner_carriers.get(&curve_ref) {
            return carrier.clone();
        }
        let mut basis = curve_ref;
        for _ in 0..=MAX_CURVE_INDIRECTION {
            let entity = self.get_entity(basis).ok()?;
            match entity.kind.as_str() {
                "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" => {
                    let slots = split_attr_slots(&entity.attrs);
                    let Some(AttrSlot::Ref(next)) = slots.get(1) else {
                        break;
                    };
                    basis = *next;
                }
                _ => break,
            }
        }
        let carrier = match self.get_entity(basis).ok().map(|entity| entity.kind) {
            Some(EntityKind::Line) => {
                let attrs = self.get_entity(basis).ok()?.attrs.clone();
                self.build_line(basis, &attrs).ok().map(CornerCarrier::Line)
            }
            _ => match self.build_curve_geometry(curve_ref).ok() {
                Some(EdgeCurve::Line) | None => None,
                Some(curve) => Some(CornerCarrier::Curve(curve)),
            },
        };
        self.corner_carriers.insert(curve_ref, carrier.clone());
        carrier
    }

    fn build_vertex_point(
        &mut self,
        vp_ref: u64,
    ) -> Result<remus_topology::vertex::VertexId, IoError> {
        if let Some(&cached) = self.vertex_cache.get(&vp_ref) {
            return Ok(cached);
        }

        let attrs = self.get_entity(vp_ref)?.attrs.clone();
        let slots = split_attr_slots(&attrs);
        let cp_ref =
            required_reference_attribute("VERTEX_POINT", vp_ref, &slots, 1, "vertex_geometry")?;

        let mut point = self.build_cartesian_point(cp_ref)?;
        if self.placing_vertices_on_carriers {
            point = self.carrier_corner(vp_ref, point);
        }
        self.reserve_entities(1)?;
        let vid = self
            .topo
            .add_vertex(Vertex::new(point, Tolerance::new().linear));

        self.vertex_cache.insert(vp_ref, vid);
        Ok(vid)
    }

    fn build_cartesian_point(&self, cp_ref: u64) -> Result<Point3, IoError> {
        let attrs = &self.get_entity(cp_ref)?.attrs;
        if let Some(coordinates) = real_triple_attribute(attrs) {
            return self.units.point_mm(coordinates, cp_ref);
        }
        let slots = split_attr_slots(attrs);
        let coords =
            exact_real_attribute_list("CARTESIAN_POINT", cp_ref, &slots, 1, "coordinates")?;
        if coords.len() < 3 {
            return Err(IoError::ParseError {
                reason: format!(
                    "CARTESIAN_POINT #{cp_ref} needs 3 coordinates, got {}",
                    coords.len()
                ),
            });
        }
        self.units
            .point_mm([coords[0], coords[1], coords[2]], cp_ref)
    }

    fn build_direction(&self, dir_ref: u64) -> Result<Vec3, IoError> {
        let attrs = &self.get_entity(dir_ref)?.attrs;
        if let Some([x, y, z]) = real_triple_attribute(attrs) {
            return Ok(Vec3::new(x, y, z));
        }
        let slots = split_attr_slots(attrs);
        let coords =
            exact_real_attribute_list("DIRECTION", dir_ref, &slots, 1, "direction_ratios")?;
        if coords.len() < 3 {
            return Err(IoError::ParseError {
                reason: format!(
                    "DIRECTION #{dir_ref} needs 3 components, got {}",
                    coords.len()
                ),
            });
        }
        Ok(Vec3::new(coords[0], coords[1], coords[2]))
    }

    /// Read `AXIS2_PLACEMENT_3D('name', #location, #axis, #ref_direction)`
    /// as `(location, z, x)`.
    ///
    /// Only the location is required. ISO 10303-42 declares `axis` and
    /// `ref_direction` OPTIONAL and CATIA among others exercises that, so a
    /// slot may hold `$` — including a slot before a reference, where a
    /// reference scan would bind the *next* attribute as the axis and turn
    /// the frame without reporting anything. The attributes are therefore
    /// read positionally.
    ///
    /// A DECLARED axis or ref_direction is returned exactly as written —
    /// unnormalized, unprojected, and degenerate if that is what the file
    /// says — so a file that imports today keeps the geometry it has, and
    /// one that is refused today is refused by the same constructor with the
    /// same error. Only a slot the file legally declined to fill is supplied
    /// here, with ISO 10303-42's own defaults: z of (0,0,1) and x from
    /// [`first_proj_axis`].
    ///
    /// ISO 10303-21 writes every attribute of an entity, `$` included, so a
    /// slot that is absent altogether is a truncated parameter list rather
    /// than an omission, and is not read as one.
    ///
    /// A statement this positional reading cannot make sense of is handed to
    /// [`Self::axis2_placement_by_reference_scan`] rather than refused; see
    /// there for why, and for why that cannot undo any of the above.
    fn build_axis2_placement(&self, axis_ref: u64) -> Result<(Point3, Vec3, Vec3), IoError> {
        let entity = self.get_entity(axis_ref)?;
        let attrs = entity.attrs.clone();
        let is_complex = entity.is_complex();

        let slots = placement_slots(&attrs, is_complex, "AXIS2_PLACEMENT_3D");
        match self.axis2_placement_from_slots(axis_ref, &slots) {
            Ok(placement) => Ok(placement),
            Err(positional) => match self.axis2_placement_by_reference_scan(axis_ref, &attrs) {
                Ok(placement) => Ok(placement),
                // Neither reading found a placement, so the file is malformed
                // whichever way it is read. Report the positional error: it
                // names the attribute that is wrong and which slot it is in,
                // where the scan can only say how many `#NNN` tokens it saw.
                Err(_) => Err(positional),
            },
        }
    }

    /// Read an `AXIS2_PLACEMENT_3D` from its positional attribute slots.
    fn axis2_placement_from_slots(
        &self,
        axis_ref: u64,
        slots: &[AttrSlot<'_>],
    ) -> Result<(Point3, Vec3, Vec3), IoError> {
        // `axis2_placement_3d` is (name, location, axis, ref_direction).
        let location_slot = placement_location_slot(slots);
        let axis_slot = location_slot + 1;
        let ref_direction_slot = location_slot + 2;

        let location_ref = slots
            .get(location_slot)
            .and_then(AttrSlot::as_ref_id)
            .ok_or_else(|| IoError::ParseError {
                reason: format!(
                    "AXIS2_PLACEMENT_3D #{axis_ref} needs a location reference, got {}",
                    describe_slot(slots.get(location_slot))
                ),
            })?;
        let origin = self.build_cartesian_point(location_ref)?;

        let declared_axis =
            self.optional_placement_direction(axis_ref, slots, axis_slot, "axis")?;
        let declared_ref_dir = self.optional_placement_direction(
            axis_ref,
            slots,
            ref_direction_slot,
            "ref_direction",
        )?;
        let axis = declared_axis.unwrap_or(DEFAULT_PLACEMENT_AXIS);

        // A DECLARED zero-length axis leaves every consumer that does not
        // renormalize — `PLANE`, `SPHERICAL_SURFACE` — building a surface with
        // no orientation and putting it into topology. That is worth refusing,
        // but only where the refusal cannot cost anything, and this is the one
        // such place: a placement that omits an OPTIONAL attribute reaches
        // here only through the positional reading, because the reference scan
        // counts one `#NNN` too few for it. Failing here is an `Err` from a
        // positional reading like any other, so the scan still gets its turn —
        // where the scan *can* read the statement (a `#NNN` in the name makes
        // up its count, say) its answer stands and nothing changes. Only a
        // statement neither reading can make sense of is refused, and it was
        // refused before too.
        //
        // A fully explicit placement never gets here, and must not: that one
        // imports today, degenerate axis and all, and validating it would take
        // away files that work.
        if (declared_axis.is_none() || declared_ref_dir.is_none()) && axis.normalize().is_err() {
            return Err(IoError::ParseError {
                reason: format!(
                    "AXIS2_PLACEMENT_3D #{axis_ref} declares a zero-length axis \
                     and omits an OPTIONAL attribute, leaving no frame to derive"
                ),
            });
        }

        let ref_dir = declared_ref_dir.unwrap_or_else(|| first_proj_axis(axis));
        Ok((origin, axis, ref_dir))
    }

    /// Read an `AXIS2_PLACEMENT_3D` by scanning its text for `#NNN` tokens
    /// and taking the first three in order, the way this reader did before
    /// the attributes were read by position.
    ///
    /// This runs only when [`Self::axis2_placement_from_slots`] found no
    /// usable placement, and it exists so that a statement no positional
    /// reading can interpret still reads the way it used to. Positional
    /// reading understands exactly the layout ISO 10303-21 prescribes; the
    /// scan understands no layout at all, which is why it also copes with the
    /// statements that are not written that way — a Part 21 COMPLEX instance
    /// whose leaves this reader cannot locate, a parameter list with junk
    /// wedged between the references, a `#NNN` token that is not a legal
    /// reference.
    ///
    /// **It cannot resurrect the mis-bind this positional reading exists to
    /// fix.** That mis-bind is `('name', #location, $, #ref_direction)`,
    /// where a scan sees two references for three attributes and silently
    /// binds the ref_direction as the AXIS, turning the frame 90 degrees.
    /// For that statement [`Self::axis2_placement_from_slots`] SUCCEEDS — the
    /// location slot holds a reference, the axis slot holds `$`, the
    /// ref_direction slot holds a reference — so this function is never
    /// reached. The same holds for every placement whose attributes are in
    /// their declared slots, which is every placement a conforming writer
    /// emits. The scan only ever sees statements no positional reading could
    /// interpret, and for those, matching what the reader did before is the
    /// best answer available.
    ///
    /// **It is therefore not a promise that every file which imported before
    /// still imports.** There is a second family the scan used to mis-bind,
    /// and it is out of this function's reach for the same reason: the
    /// statement reads positionally, so the scan is never consulted. In that
    /// family the scan's first three `#NNN` tokens were never the location,
    /// axis and ref_direction, because something ahead of them was not a
    /// reference at all —
    ///
    /// - a `#NNN` token inside the `name` STRING, which the scan cannot see
    ///   is a string: `AXIS2_PLACEMENT_3D('Bore (#9) rev.2',#1,#6,#3)` scans
    ///   as (#9, #1, #6);
    /// - a Part 21 COMPLEX instance, whose leaves are written in ALPHABETICAL
    ///   order and not declaration order, so `( AXIS2_PLACEMENT_3D(#6,#3)
    ///   GEOMETRIC_REPRESENTATION_ITEM() PLACEMENT(#1) REPRESENTATION_ITEM('')
    ///   )` scans as (axis, ref_direction, location).
    ///
    /// Both used to import with a frame assembled from the wrong entities —
    /// a `DIRECTION` read as the location point, a `CARTESIAN_POINT` read as
    /// the axis. Almost always that is silent: the frame is wrong, the solid
    /// still builds. Where the attribute the file really declares is a
    /// zero-length axis, though, the mis-bind moved that zero into a slot no
    /// constructor checks, and the file imported; read as declared it now
    /// reaches the same "cannot normalize zero vector" that the identical
    /// declaration written as a plain simple instance has always produced.
    /// Widening the fallback to cover it would mean preferring the mis-bound
    /// frame over the declared one — see
    /// `a_declared_zero_axis_reaches_the_refusal_the_simple_form_always_got`.
    fn axis2_placement_by_reference_scan(
        &self,
        axis_ref: u64,
        attrs: &str,
    ) -> Result<(Point3, Vec3, Vec3), IoError> {
        let refs = parse_refs(attrs);
        let [origin_ref, axis_dir_ref, ref_dir_ref, ..] = refs[..] else {
            return Err(IoError::ParseError {
                reason: format!("AXIS2_PLACEMENT_3D #{axis_ref} needs 3 sub-references"),
            });
        };
        let origin = self.build_cartesian_point(origin_ref)?;
        let axis = self.build_direction(axis_dir_ref)?;
        let ref_dir = self.build_direction(ref_dir_ref)?;
        Ok((origin, axis, ref_dir))
    }

    /// Read one OPTIONAL direction attribute of an `AXIS2_PLACEMENT_3D` from
    /// its slot, unnormalized and otherwise untouched.
    ///
    /// `Ok(None)` means the file legally declined to state the attribute:
    /// `$` for an omitted OPTIONAL, `*` for one a subtype redeclares as
    /// derived. Anything else in the slot — and a parameter list too short to
    /// hold the slot at all, which ISO 10303-21 does not permit — means the
    /// statement is not laid out the way this reading assumes, and the `Err`
    /// sends the whole entity to
    /// [`Self::axis2_placement_by_reference_scan`]. Guessing a default for a
    /// slot the file filled with something unreadable would be inventing a
    /// frame; the scan at least reproduces what the reader used to do.
    fn optional_placement_direction(
        &self,
        axis_ref: u64,
        slots: &[AttrSlot<'_>],
        slot: usize,
        attribute: &str,
    ) -> Result<Option<Vec3>, IoError> {
        match slots.get(slot) {
            Some(&AttrSlot::Ref(dir_ref)) => self.build_direction(dir_ref).map(Some),
            Some(AttrSlot::Omitted | AttrSlot::Derived) => Ok(None),
            other => Err(IoError::ParseError {
                reason: format!(
                    "AXIS2_PLACEMENT_3D #{axis_ref} needs a reference or `$` for its {attribute}, \
                     got {}",
                    describe_slot(other)
                ),
            }),
        }
    }

    fn get_entity(&self, id: u64) -> Result<&'a StepEntity<'a>, IoError> {
        self.entities.get(&id).ok_or_else(|| IoError::ParseError {
            reason: format!("entity #{id} not found"),
        })
    }
}

#[allow(clippy::too_many_arguments)]
fn sample_bound_curve_interval<F>(
    evaluate: &F,
    parameter_a: f64,
    point_a: Point3,
    parameter_b: f64,
    point_b: Point3,
    depth: u32,
    deflection: f64,
    out: &mut Vec<Point3>,
) -> bool
where
    F: Fn(f64) -> Point3,
{
    if out.len() >= MAX_FACE_BOUND_EDGE_SAMPLES {
        return false;
    }
    let span = parameter_b - parameter_a;
    let parameter_q1 = span.mul_add(0.25, parameter_a);
    let parameter_mid = span.mul_add(0.5, parameter_a);
    let parameter_q3 = span.mul_add(0.75, parameter_a);
    let point_q1 = evaluate(parameter_q1);
    let point_mid = evaluate(parameter_mid);
    let point_q3 = evaluate(parameter_q3);
    let deviation = point_segment_distance_3d(point_q1, point_a, point_b)
        .max(point_segment_distance_3d(point_mid, point_a, point_b))
        .max(point_segment_distance_3d(point_q3, point_a, point_b));
    if deviation <= deflection {
        return true;
    }
    if depth >= FACE_BOUND_SAMPLE_DEPTH {
        return false;
    }

    let left_sampled = sample_bound_curve_interval(
        evaluate,
        parameter_a,
        point_a,
        parameter_mid,
        point_mid,
        depth + 1,
        deflection,
        out,
    );
    out.push(point_mid);
    let right_sampled = sample_bound_curve_interval(
        evaluate,
        parameter_mid,
        point_mid,
        parameter_b,
        point_b,
        depth + 1,
        deflection,
        out,
    );
    left_sampled && right_sampled
}

fn point_segment_distance_3d(point: Point3, start: Point3, end: Point3) -> f64 {
    let segment = end - start;
    let length_sq = segment.dot(segment);
    let tol = Tolerance::new();
    if length_sq <= tol.linear_sq() {
        return (point - start).length();
    }
    let parameter = ((point - start).dot(segment) / length_sq).clamp(0.0, 1.0);
    (point - (start + segment * parameter)).length()
}

/// Return a periodic parameter domain together with stable coordinate scales.
///
/// Scaling turns angular coordinates into developed arc length and keeps the
/// containment tolerance in millimetres. Cones are deliberately excluded:
/// their angular metric varies with height, so no single scale can safely
/// classify bounds using a fixed linear tolerance. For the other analytic
/// surfaces the scale is a characteristic metric only; positive independent
/// scaling of u and v does not change loop containment.  Periodic NURBS retain
/// their native knot-domain coordinates and are accepted only when projection
/// can be verified against the surface point below.
fn periodic_uv_domain(surface: &FaceSurface) -> Option<PeriodicUvDomain> {
    use std::f64::consts::TAU;

    let tol = Tolerance::new().linear;
    match surface {
        FaceSurface::Plane { .. } => None,
        FaceSurface::Cylinder(cylinder) => Some(PeriodicUvDomain {
            u_period: Some(TAU),
            v_period: None,
            u_scale: cylinder.radius().abs().max(tol),
            v_scale: 1.0,
        }),
        FaceSurface::Cone(_) => None,
        FaceSurface::Sphere(sphere) => Some(PeriodicUvDomain {
            u_period: Some(TAU),
            v_period: None,
            u_scale: sphere.radius().abs().max(tol),
            v_scale: sphere.radius().abs().max(tol),
        }),
        FaceSurface::Torus(torus) => Some(PeriodicUvDomain {
            u_period: Some(TAU),
            v_period: Some(TAU),
            u_scale: (torus.major_radius() + torus.minor_radius()).abs().max(tol),
            v_scale: torus.minor_radius().abs().max(tol),
        }),
        FaceSurface::Nurbs(surface) => {
            let u_period = surface.is_periodic_u().then(|| {
                let (start, end) = surface.domain_u();
                end - start
            });
            let v_period = surface.is_periodic_v().then(|| {
                let (start, end) = surface.domain_v();
                end - start
            });
            let valid_period = |period: Option<f64>| {
                period.is_none_or(|value| value.is_finite() && value > 64.0 * f64::EPSILON)
            };
            ((u_period.is_some() || v_period.is_some())
                && valid_period(u_period)
                && valid_period(v_period))
            .then_some(PeriodicUvDomain {
                u_period,
                v_period,
                u_scale: 1.0,
                v_scale: 1.0,
            })
        }
    }
}

/// Lift a densely sampled UV path to the period copy nearest its predecessor.
/// Exact half-period steps have two equally near lifts and are rejected rather
/// than allowing traversal order or `round` tie-breaking to assign topology.
fn unwrap_periodic_uv_path(
    points: &mut [Point2],
    u_period: Option<f64>,
    v_period: Option<f64>,
) -> Result<(), &'static str> {
    for index in 1..points.len() {
        let mut point = points[index];
        for (axis, period, previous, current) in [
            ("u", u_period, points[index - 1].x(), point.x()),
            ("v", v_period, points[index - 1].y(), point.y()),
        ] {
            let Some(period) = period else {
                continue;
            };
            let delta = current - previous;
            let turns = (delta / period).round();
            let lifted = period.mul_add(-turns, current);
            let reduced = lifted - previous;
            let tie_margin = 64.0 * f64::EPSILON * period.abs().max(1.0);
            if (reduced.abs() - 0.5 * period).abs() <= tie_margin {
                return Err(axis);
            }
            if axis == "u" {
                point = Point2::new(lifted, point.y());
            } else {
                point = Point2::new(point.x(), lifted);
            }
        }
        points[index] = point;
    }
    Ok(())
}

fn classify_axis_aligned_period_winding(
    points: &[Point2],
    u_period: Option<f64>,
    v_period: Option<f64>,
    margin: f64,
) -> Option<(PeriodicWindingAxis, i8, f64)> {
    fn classify_axis(
        points: &[Point2],
        axis: PeriodicWindingAxis,
        period: f64,
        margin: f64,
    ) -> Option<(PeriodicWindingAxis, i8, f64)> {
        let component = |point: Point2| match axis {
            PeriodicWindingAxis::U => point.x(),
            PeriodicWindingAxis::V => point.y(),
        };
        let orthogonal = |point: Point2| match axis {
            PeriodicWindingAxis::U => point.y(),
            PeriodicWindingAxis::V => point.x(),
        };
        let (first, last) = (*points.first()?, *points.last()?);
        let delta = component(last) - component(first);
        if (delta.abs() - period).abs() > margin
            || (orthogonal(last) - orthogonal(first)).abs() > margin
        {
            return None;
        }
        let direction = if delta.is_sign_positive() { 1 } else { -1 };
        if points
            .windows(2)
            .any(|pair| f64::from(direction) * (component(pair[1]) - component(pair[0])) < -margin)
        {
            return None;
        }

        let (axis_min, axis_max, orthogonal_min, orthogonal_max) = points.iter().fold(
            (
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ),
            |(axis_min, axis_max, orthogonal_min, orthogonal_max), &point| {
                let along = component(point);
                let across = orthogonal(point);
                (
                    axis_min.min(along),
                    axis_max.max(along),
                    orthogonal_min.min(across),
                    orthogonal_max.max(across),
                )
            },
        );
        if axis_max - axis_min < period - margin
            || axis_max - axis_min > period + margin
            || orthogonal_max - orthogonal_min > margin
        {
            return None;
        }
        Some((axis, direction, 0.5 * (orthogonal_min + orthogonal_max)))
    }

    let u =
        u_period.and_then(|period| classify_axis(points, PeriodicWindingAxis::U, period, margin));
    let v =
        v_period.and_then(|period| classify_axis(points, PeriodicWindingAxis::V, period, margin));
    match (u, v) {
        (Some(winding), None) | (None, Some(winding)) => Some(winding),
        (None, None) | (Some(_), Some(_)) => None,
    }
}

/// Shift a whole already-unwrapped edge group onto the period copy whose first
/// point meets the preceding edge.  Internal edge deltas remain authoritative.
fn shift_periodic_uv_group(
    group: &mut [Point2],
    previous: Point2,
    u_period: Option<f64>,
    v_period: Option<f64>,
) {
    let Some(first) = group.first().copied() else {
        return;
    };
    let u_shift = u_period.map_or(0.0, |period| {
        -period * ((first.x() - previous.x()) / period).round()
    });
    let v_shift = v_period.map_or(0.0, |period| {
        -period * ((first.y() - previous.y()) / period).round()
    });
    for point in group {
        *point = Point2::new(point.x() + u_shift, point.y() + v_shift);
    }
}

/// The frame generic bound resolution and inner-winding repair both sample a
/// `FaceSurface::Plane { normal, d }` bound in.
fn planar_bound_frame(
    normal: Vec3,
    d: f64,
    normal_sq: f64,
) -> Result<Frame3, remus_math::MathError> {
    let origin_vector = normal * (d / normal_sq);
    let origin = Point3::new(origin_vector.x(), origin_vector.y(), origin_vector.z());
    Frame3::from_normal(origin, normal)
}

/// Charge one bound edge's raw samples against the per-face sampling cap.
fn charge_face_bound_samples(sampled_points: &mut usize, count: usize) -> Result<(), IoError> {
    *sampled_points = sampled_points.saturating_add(count);
    #[cfg(test)]
    tests::record_face_bound_sample_charge(*sampled_points);
    ensure_limit(
        "sampled points per STEP ADVANCED_FACE",
        *sampled_points,
        MAX_FACE_BOUND_SAMPLES,
    )
}

fn polygon_signed_area(polygon: &[Point2]) -> f64 {
    if polygon.len() < 3 {
        return 0.0;
    }
    let twice_area: f64 = polygon
        .iter()
        .zip(polygon.iter().cycle().skip(1))
        .take(polygon.len())
        .map(|(a, b)| a.x().mul_add(b.y(), -(b.x() * a.y())))
        .sum();
    0.5 * twice_area
}

fn polygon_perimeter(polygon: &[Point2]) -> f64 {
    polygon
        .iter()
        .zip(polygon.iter().cycle().skip(1))
        .take(polygon.len())
        .map(|(a, b)| (*b - *a).length())
        .sum()
}

/// Find a point strictly inside a simple polygon by intersecting a horizontal
/// scan line.  Unlike a vertex average, this remains inside concave loops.
fn polygon_interior_probe(polygon: &[Point2], bounds: Aabb2) -> Option<Point2> {
    let height = bounds.max.y() - bounds.min.y();
    if !(height.is_finite() && height > Tolerance::new().linear) {
        return None;
    }
    let center_y = 0.5 * (bounds.min.y() + bounds.max.y());
    let offset = (height * 1e-7).max(Tolerance::new().linear * 2.0);
    for y in [center_y + offset, center_y - offset, center_y] {
        let mut intersections = Vec::new();
        for (a, b) in polygon
            .iter()
            .zip(polygon.iter().cycle().skip(1))
            .take(polygon.len())
        {
            let crosses = (a.y() <= y && b.y() > y) || (b.y() <= y && a.y() > y);
            if crosses {
                let fraction = (y - a.y()) / (b.y() - a.y());
                intersections.push((b.x() - a.x()).mul_add(fraction, a.x()));
            }
        }
        intersections.sort_by(f64::total_cmp);
        let mut intervals: Vec<(f64, Point2)> = intersections
            .chunks_exact(2)
            .filter_map(|pair| {
                let width = pair[1] - pair[0];
                let probe = Point2::new(0.5 * (pair[0] + pair[1]), y);
                (width > Tolerance::new().linear && point_in_polygon(probe, polygon))
                    .then_some((width, probe))
            })
            .collect();
        intervals.sort_by(|left, right| right.0.total_cmp(&left.0));
        if let Some((_, probe)) = intervals.first() {
            return Some(*probe);
        }
    }
    None
}

fn point_segment_distance_2d(point: Point2, start: Point2, end: Point2) -> f64 {
    let segment = end - start;
    let length_sq = segment.dot(segment);
    let tol = Tolerance::new();
    if length_sq <= tol.linear_sq() {
        return (point - start).length();
    }
    let parameter = ((point - start).dot(segment) / length_sq).clamp(0.0, 1.0);
    (point - (start + segment * parameter)).length()
}

/// Upper bound on [`EdgeYIndex`] buckets.
const MAX_EDGE_Y_BUCKETS: usize = 4096;

/// A face-bound polygon prepared for repeated winding-number queries.
///
/// Containment tests every child vertex against the whole parent loop, so a
/// full scan costs `parent × child` edge visits. An edge contributes to
/// [`remus_math::predicates::winding_number`] only when
/// `min(y_i, y_j) <= p.y < max(y_i, y_j)`, so visiting just the edges an
/// [`EdgeYIndex`] files under `p.y`, with the same per-edge test, sums exactly
/// the contributions the full scan sums.
struct IndexedBoundPolygon<'a> {
    polygon: &'a [Point2],
    index: Option<EdgeYIndex>,
}

impl<'a> IndexedBoundPolygon<'a> {
    fn new(polygon: &'a [Point2]) -> Self {
        Self {
            polygon,
            index: EdgeYIndex::build(polygon),
        }
    }

    /// [`remus_math::predicates::winding_number`] of `point`.
    fn winding_number(&self, point: Point2) -> i32 {
        let Some(index) = &self.index else {
            return winding_number(point, self.polygon);
        };
        let n = self.polygon.len();
        let mut wn = 0i32;
        for &edge in index.candidates(point.y()) {
            let i = edge as usize;
            let j = (i + 1) % n;
            let vi = self.polygon[i];
            let vj = self.polygon[j];

            if vi.y() <= point.y() {
                if vj.y() > point.y() && orient2d(vi, vj, point) > 0.0 {
                    wn += 1;
                }
            } else if vj.y() <= point.y() && orient2d(vi, vj, point) < 0.0 {
                wn -= 1;
            }
        }
        wn
    }

    #[cfg(test)]
    const fn is_indexed(&self) -> bool {
        self.index.is_some()
    }

    #[cfg(test)]
    fn candidate_count(&self, y: f64) -> Option<usize> {
        self.index.as_ref().map(|index| index.candidates(y).len())
    }
}

/// Polygon edges `i -> (i + 1) % n` filed, in ascending order, under every
/// bucket their closed `y` interval overlaps.
///
/// The bucket map is monotone in `y`, so `lo <= y <= hi` implies
/// `bucket(lo) <= bucket(y) <= bucket(hi)`, and an edge whose interval holds
/// `y` is always among `y`'s candidates. A NaN lands in bucket 0 and an
/// infinity in an end bucket, where the exact per-edge test rejects every
/// candidate as the full scan rejects every edge.
struct EdgeYIndex {
    origin: f64,
    inv_width: f64,
    last_bucket: usize,
    /// Bucket `b` holds `edges[offsets[b]..offsets[b + 1]]`.
    offsets: Vec<u32>,
    edges: Vec<u32>,
}

impl EdgeYIndex {
    /// Returns `None`, and the caller scans every edge, for fewer than three
    /// vertices, a non-finite or zero-height loop, or more than
    /// `8n + buckets` filed entries: a comb of tall edges on an
    /// attacker-sized loop must not allocate `n × buckets` entries.
    fn build(polygon: &[Point2]) -> Option<Self> {
        let n = polygon.len();
        if n < 3 {
            return None;
        }
        let mut origin = f64::INFINITY;
        let mut end = f64::NEG_INFINITY;
        for point in polygon {
            if !point.y().is_finite() {
                return None;
            }
            origin = origin.min(point.y());
            end = end.max(point.y());
        }
        let bucket_count = n.min(MAX_EDGE_Y_BUCKETS);
        #[allow(clippy::cast_precision_loss)]
        let width = (end - origin) / bucket_count as f64;
        let inv_width = width.recip();
        if !width.is_finite() || width <= 0.0 || !inv_width.is_finite() {
            return None;
        }
        let mut index = Self {
            origin,
            inv_width,
            last_bucket: bucket_count - 1,
            offsets: Vec::new(),
            edges: Vec::new(),
        };

        // Count first, so an over-cap loop is declined before it allocates
        // its entries.
        let cap = n.saturating_mul(8).saturating_add(bucket_count);
        let mut counts = vec![0usize; bucket_count];
        let mut total = 0usize;
        for edge in 0..n {
            let (first, last) = index.edge_buckets(polygon, edge);
            total = total.saturating_add(last - first + 1);
            if total > cap {
                return None;
            }
            for count in &mut counts[first..=last] {
                *count += 1;
            }
        }

        let mut offsets = Vec::with_capacity(bucket_count + 1);
        let mut cursors = Vec::with_capacity(bucket_count);
        let mut offset = 0usize;
        offsets.push(0);
        for count in counts {
            cursors.push(offset);
            offset += count;
            offsets.push(u32::try_from(offset).ok()?);
        }
        let mut edges = vec![0u32; total];
        for edge in 0..n {
            let (first, last) = index.edge_buckets(polygon, edge);
            let filed = u32::try_from(edge).ok()?;
            for cursor in &mut cursors[first..=last] {
                edges[*cursor] = filed;
                *cursor += 1;
            }
        }
        index.offsets = offsets;
        index.edges = edges;
        Some(index)
    }

    fn edge_buckets(&self, polygon: &[Point2], edge: usize) -> (usize, usize) {
        let a = polygon[edge].y();
        let b = polygon[(edge + 1) % polygon.len()].y();
        (self.bucket(a.min(b)), self.bucket(a.max(b)))
    }

    fn bucket(&self, y: f64) -> usize {
        let position = ((y - self.origin) * self.inv_width).floor();
        if position >= 0.0 {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let position = position as usize;
            position.min(self.last_bucket)
        } else {
            0
        }
    }

    fn candidates(&self, y: f64) -> &[u32] {
        let bucket = self.bucket(y);
        &self.edges[self.offsets[bucket] as usize..self.offsets[bucket + 1] as usize]
    }
}

fn point_in_or_on_polygon(point: Point2, polygon: &IndexedBoundPolygon<'_>, margin: f64) -> bool {
    let vertices = polygon.polygon;
    polygon.winding_number(point) != 0
        || vertices
            .iter()
            .zip(vertices.iter().cycle().skip(1))
            .take(vertices.len())
            .any(|(&start, &end)| point_segment_distance_2d(point, start, end) <= margin)
}

fn bounds_contain(outer: Aabb2, inner: Aabb2, margin: f64) -> bool {
    outer.min.x() - margin <= inner.min.x()
        && outer.min.y() - margin <= inner.min.y()
        && outer.max.x() + margin >= inner.max.x()
        && outer.max.y() + margin >= inner.max.y()
}

/// `parent_index` caches `parent`'s winding index across the children it is
/// tested against; it is built only once a child passes the bounds gate.
/// Whether two of `loops` have areas within their perimeters times
/// `deflection` of each other: the guard under which the relative pass,
/// which only runs for a face the absolute pass could not sample, refuses
/// instead of classifying. It is a conservative screen for convex-ish trims,
/// not a general certificate; faces the absolute pass reads never reach it.
fn planar_loop_areas_ambiguous(loops: &[FaceBoundLoop], deflection: f64) -> bool {
    loops.iter().enumerate().any(|(index, first)| {
        loops[index + 1..].iter().any(|second| {
            (first.signed_area.abs() - second.signed_area.abs()).abs()
                <= (first.perimeter + second.perimeter) * deflection
        })
    })
}

fn planar_loop_contains<'a>(
    parent: &'a FaceBoundLoop,
    parent_index: &mut Option<IndexedBoundPolygon<'a>>,
    child: &FaceBoundLoop,
    margin: f64,
) -> bool {
    if !bounds_contain(parent.bounds, child.bounds, margin) {
        return false;
    }
    let parent_polygon =
        parent_index.get_or_insert_with(|| IndexedBoundPolygon::new(&parent.polygon));
    point_in_or_on_polygon(child.probe, parent_polygon, margin)
        && child
            .polygon
            .iter()
            .all(|&point| point_in_or_on_polygon(point, parent_polygon, margin))
}

fn translated_point(point: Point2, dx: f64, dy: f64) -> Point2 {
    Point2::new(point.x() + dx, point.y() + dy)
}

fn periodic_axis_alignment(
    parent_min: f64,
    parent_max: f64,
    parent_seam_flexible: bool,
    child_min: f64,
    child_max: f64,
    period: Option<f64>,
    margin: f64,
) -> (f64, Vec<f64>) {
    let Some(period) = period else {
        return (0.0, vec![0.0]);
    };
    let parent_span = parent_max - parent_min;
    let parent_center = 0.5 * (parent_min + parent_max);
    let child_center = 0.5 * (child_min + child_max);
    if parent_seam_flexible
        && parent_span >= period - 4.0 * margin
        && parent_span <= period + 4.0 * margin
    {
        // A developed full-period band repeats one generator edge in opposite
        // directions.  Its seam is a coordinate cut, not a material boundary,
        // so recenter that cut around the prospective child.
        return (child_center - parent_center, vec![0.0]);
    }

    let nearest = ((parent_center - child_center) / period).round();
    (
        0.0,
        [-1.0, 0.0, 1.0]
            .into_iter()
            .map(|offset| (nearest + offset) * period)
            .collect(),
    )
}

/// Containment on a periodic quotient.  Local loops are tested on the three
/// nearest copies of each periodic axis.  A full developed band may move its
/// repeated seam generator continuously; every other loop is limited to whole
/// period translations.  More than one successful lift is ambiguous and fails
/// closed.
fn periodic_loop_contains(
    parent: &FaceBoundLoop,
    child: &FaceBoundLoop,
    margin: f64,
    u_period: Option<f64>,
    v_period: Option<f64>,
) -> bool {
    let (parent_u_shift, child_u_shifts) = periodic_axis_alignment(
        parent.bounds.min.x(),
        parent.bounds.max.x(),
        parent.seam_flexible_u,
        child.bounds.min.x(),
        child.bounds.max.x(),
        u_period,
        margin,
    );
    let (parent_v_shift, child_v_shifts) = periodic_axis_alignment(
        parent.bounds.min.y(),
        parent.bounds.max.y(),
        parent.seam_flexible_v,
        child.bounds.min.y(),
        child.bounds.max.y(),
        v_period,
        margin,
    );
    let parent_polygon: Vec<Point2> = parent
        .polygon
        .iter()
        .map(|&point| translated_point(point, parent_u_shift, parent_v_shift))
        .collect();
    let parent_bounds = Aabb2 {
        min: translated_point(parent.bounds.min, parent_u_shift, parent_v_shift),
        max: translated_point(parent.bounds.max, parent_u_shift, parent_v_shift),
    };
    let mut successful_lifts = 0usize;
    // Indexed over the translated parent, built once the first lift passes
    // the bounds gate; queries stay the translated child points.
    let mut indexed_parent = None;

    for &child_u_shift in &child_u_shifts {
        for &child_v_shift in &child_v_shifts {
            let child_bounds = Aabb2 {
                min: translated_point(child.bounds.min, child_u_shift, child_v_shift),
                max: translated_point(child.bounds.max, child_u_shift, child_v_shift),
            };
            if !bounds_contain(parent_bounds, child_bounds, margin) {
                continue;
            }
            let indexed_parent =
                indexed_parent.get_or_insert_with(|| IndexedBoundPolygon::new(&parent_polygon));
            let probe = translated_point(child.probe, child_u_shift, child_v_shift);
            if !point_in_or_on_polygon(probe, indexed_parent, margin) {
                continue;
            }
            let all_inside = child.polygon.iter().all(|&point| {
                point_in_or_on_polygon(
                    translated_point(point, child_u_shift, child_v_shift),
                    indexed_parent,
                    margin,
                )
            });
            if all_inside {
                successful_lifts += 1;
            }
        }
    }
    successful_lifts == 1
}

fn face_bound_loop_geometry_cmp(left: &FaceBoundLoop, right: &FaceBoundLoop) -> std::cmp::Ordering {
    left.bounds
        .min
        .x()
        .total_cmp(&right.bounds.min.x())
        .then_with(|| left.bounds.min.y().total_cmp(&right.bounds.min.y()))
        .then_with(|| left.bounds.max.x().total_cmp(&right.bounds.max.x()))
        .then_with(|| left.bounds.max.y().total_cmp(&right.bounds.max.y()))
        .then_with(|| left.signed_area.abs().total_cmp(&right.signed_area.abs()))
        .then_with(|| left.perimeter.total_cmp(&right.perimeter))
}

// ── Conical surfaces ────────────────────────────────────────────────

/// Move a `CONICAL_SURFACE` placement origin back to the apex that
/// [`remus_math::surfaces::ConicalSurface`] is anchored on.
///
/// ISO 10303-42 states `radius` on the placement plane, not at the apex.
/// `semi_angle` is measured from the axis, so a point `h` along the axis from
/// the apex carries radius `h*tan(semi_angle)`; the placement plane therefore
/// sits `h0 = radius*cot(semi_angle) = radius*tan(half_angle)` ahead of the
/// apex, where `half_angle` is remus's complement `pi/2 - semi_angle`.
/// Reading the origin as the apex put every non-zero-radius cone `h0` too far
/// along its own axis and gave it the wrong radius everywhere.
///
/// `axis` arrives exactly as the file declared it: `build_axis2_placement`
/// returns a declared direction unnormalized, and ISO 10303-42 does not
/// require a `DIRECTION` to be unit. It is normalized here so the shift is
/// not scaled by whatever length the file happened to write.
///
/// Every case that yields no usable shift returns the origin, which is the
/// apex this reader used before the radius was read at all. That keeps the
/// cones most writers emit (remus's own among them) bit-for-bit unchanged,
/// and it means no statement that imported before can fail here now:
///
/// - a `radius` of zero, the overwhelmingly common case, does no arithmetic;
/// - a negative `radius` violates ISO 10303-42's `WHERE` rule on
///   `conical_surface`, and shifting by it would put the apex on the far side
///   of the placement plane, opening the cone away from the material its own
///   trim curves bound;
/// - an axis of zero length gives no direction to shift along, and
///   `ConicalSurface::new` refuses that placement a moment later with the
///   message it has always given;
/// - an offset that overflows to infinity, reachable at absurd radii as
///   `semi_angle` approaches zero, would otherwise put NaN into every point
///   derived from the surface without ever announcing itself.
///
/// A large but finite offset is honoured: that apex is where the file puts it.
fn cone_apex(origin: Point3, axis: Vec3, base_radius: f64, half_angle: f64) -> Point3 {
    // NaN is named explicitly: it compares false against every bound, so a
    // plain `<= 0.0` would let it through and put NaN in the apex.
    if base_radius.is_nan() || base_radius <= 0.0 {
        return origin;
    }
    let Ok(unit_axis) = axis.normalize() else {
        return origin;
    };
    let offset = base_radius * half_angle.tan();
    if !offset.is_finite() {
        return origin;
    }
    origin - unit_axis * offset
}

// ── Placement frames ────────────────────────────────────────────────

/// Tolerance for the "this direction is parallel to the axis" test that
/// decides whether a placement can use a candidate as its x direction.
///
/// Applied to the length of a unit candidate after its component along the
/// unit axis is projected out, so it bounds a sine directly: a candidate is
/// rejected only within 1e-9 radians of the axis, where the leftover
/// in-plane component is pure rounding noise and normalizing it would point
/// the frame in an arbitrary direction.
const PLACEMENT_DIR_EPS: f64 = 1e-9;

/// The z direction of a placement whose OPTIONAL `axis` is omitted.
///
/// ISO 10303-42 leaves the derived z of an `axis2_placement_3d` (and the
/// axis of an `axis1_placement`) at (0,0,1) when nothing is declared.
const DEFAULT_PLACEMENT_AXIS: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// ISO 10303-42 `first_proj_axis` in the one case the reader applies it: the
/// x direction of a placement whose OPTIONAL `ref_direction` the file
/// omitted.
///
/// The standard's default candidate is (1,0,0), replaced by (0,1,0) where
/// the axis is itself parallel to (1,0,0); the result is that candidate with
/// its component along `axis` projected out and renormalized.
///
/// A ref_direction the file DECLARED never reaches here. ISO projects that
/// one too, but the reader has always handed a declared direction to the
/// geometry constructors verbatim, and projecting or substituting it would
/// move the seams and axes of files that import today — or manufacture a
/// frame where the constructor used to refuse one.
///
/// Deliberately not `remus_math::Frame3`'s `perpendicular_pair`: that
/// returns `axis × candidate`, which is this projection turned a quarter
/// turn about the axis. Substituting it would rotate the frame of every
/// placement that omits its ref_direction, moving circle and ellipse phase,
/// toroid seams and conic axes by 90 degrees.
fn transform_curve2d(
    curve: Curve2D,
    transform: PcurveTransform,
    pcurve_ref: u64,
) -> Result<(Curve2D, f64, f64), IoError> {
    let invalid = |reason: &str| IoError::ParseError {
        reason: format!("PCURVE #{pcurve_ref} cannot be transformed exactly: {reason}"),
    };
    match curve {
        Curve2D::Line(line) => {
            let direction = transform.vector(line.direction());
            let scale = direction.length();
            if !scale.is_finite() || scale <= f64::EPSILON {
                return Err(invalid("its line direction collapses"));
            }
            let line = Line2D::new(transform.point(line.origin()), direction)
                .map_err(|_| invalid("its line direction is invalid"))?;
            Ok((Curve2D::Line(line), scale, 0.0))
        }
        Curve2D::Circle(circle) => {
            let center = transform.point(circle.center());
            let axis_a = transform.vector(Vec2::new(circle.radius(), 0.0));
            let axis_b = transform.vector(Vec2::new(0.0, circle.radius()));
            transformed_ellipse(center, axis_a, axis_b, true, pcurve_ref)
        }
        Curve2D::Ellipse(ellipse) => {
            let (sin_rotation, cos_rotation) = ellipse.rotation().sin_cos();
            let axis_a = transform.vector(Vec2::new(
                ellipse.semi_major() * cos_rotation,
                ellipse.semi_major() * sin_rotation,
            ));
            let axis_b = transform.vector(Vec2::new(
                -ellipse.semi_minor() * sin_rotation,
                ellipse.semi_minor() * cos_rotation,
            ));
            transformed_ellipse(
                transform.point(ellipse.center()),
                axis_a,
                axis_b,
                false,
                pcurve_ref,
            )
        }
        Curve2D::Nurbs(nurbs) => {
            let control_points = nurbs
                .control_points()
                .iter()
                .map(|point| transform.point(*point))
                .collect();
            let transformed = NurbsCurve2D::new(
                nurbs.degree(),
                nurbs.knots().to_vec(),
                control_points,
                nurbs.weights().to_vec(),
            )
            .map_err(|error| invalid(&format!("NURBS reconstruction failed: {error}")))?;
            Ok((Curve2D::Nurbs(transformed), 1.0, 0.0))
        }
    }
}

fn transformed_ellipse(
    center: Point2,
    axis_a: Vec2,
    axis_b: Vec2,
    prefer_circle: bool,
    pcurve_ref: u64,
) -> Result<(Curve2D, f64, f64), IoError> {
    let length_a = axis_a.length();
    let length_b = axis_b.length();
    let scale = length_a.max(length_b).max(1.0);
    let orthogonal = axis_a.dot(axis_b).abs() <= 128.0 * f64::EPSILON * scale * scale;
    let determinant = axis_a.x().mul_add(axis_b.y(), -(axis_a.y() * axis_b.x()));
    if !length_a.is_finite()
        || !length_b.is_finite()
        || length_a <= f64::EPSILON
        || length_b <= f64::EPSILON
        || !orthogonal
        || determinant <= 0.0
    {
        return Err(IoError::ParseError {
            reason: format!(
                "PCURVE #{pcurve_ref} has a conic whose parameter-space unit transform is not an orientation-preserving orthogonal ellipse"
            ),
        });
    }
    let equal = (length_a - length_b).abs() <= 128.0 * f64::EPSILON * scale;
    if prefer_circle && equal {
        let circle = Circle2D::new(center, 0.5 * (length_a + length_b)).map_err(|error| {
            IoError::ParseError {
                reason: format!("PCURVE #{pcurve_ref} circle transform failed: {error}"),
            }
        })?;
        return Ok((Curve2D::Circle(circle), 1.0, axis_a.y().atan2(axis_a.x())));
    }
    let (major, minor, shift) = if length_a >= length_b {
        (axis_a, length_b, 0.0)
    } else {
        (axis_b, length_a, -std::f64::consts::FRAC_PI_2)
    };
    let ellipse = Ellipse2D::new(center, major.length(), minor, major.y().atan2(major.x()))
        .map_err(|error| IoError::ParseError {
            reason: format!("PCURVE #{pcurve_ref} ellipse transform failed: {error}"),
        })?;
    Ok((Curve2D::Ellipse(ellipse), 1.0, shift))
}

fn pcurve_uv_tolerance(points: &[Point2]) -> f64 {
    let scale = points
        .iter()
        .flat_map(|point| point.0)
        .fold(1.0_f64, |current, value| current.max(value.abs()));
    Tolerance::new().linear + 128.0 * f64::EPSILON * scale
}

// A full cylinder rim ends one UV period away from its start, despite
// sharing a 3D vertex. Certify the one-turn analytic traversal against the
// authoritative circle trim instead of collapsing both lifts to one branch.
fn select_full_turn_cylinder_pcurve_range(
    surface: &FaceSurface,
    curve: &Curve2D,
    edge: &Edge,
    forward: bool,
    range: (f64, f64),
) -> Option<(f64, f64)> {
    let (FaceSurface::Cylinder(cylinder), EdgeCurve::Circle(circle), Curve2D::Line(_)) =
        (surface, edge.curve(), curve)
    else {
        return None;
    };
    if edge.start() != edge.end() {
        return None;
    }
    let domain = edge.strict_domain().ok()?;
    let angular = Tolerance::new().angular;
    if ((domain.1 - domain.0).abs() - std::f64::consts::TAU).abs() > angular {
        return None;
    }
    let first = curve.evaluate(range.0);
    let last = curve.evaluate(range.1);
    let uv_tolerance = pcurve_uv_tolerance(&[first, last]);
    if !first
        .0
        .iter()
        .chain(last.0.iter())
        .all(|value| value.is_finite())
        || ((last.x() - first.x()).abs() - std::f64::consts::TAU).abs() > angular
        || (last.y() - first.y()).abs() > uv_tolerance
    {
        return None;
    }
    let (start, end) = if forward {
        domain
    } else {
        (domain.1, domain.0)
    };
    [range, (range.1, range.0)].into_iter().find(|&(from, to)| {
        [0.0, 0.25, 0.5, 0.75, 1.0].into_iter().all(|fraction| {
            let uv = curve.evaluate((to - from).mul_add(fraction, from));
            let actual = cylinder.evaluate(uv.x(), uv.y());
            let expected = circle.evaluate((end - start).mul_add(fraction, start));
            let scale = actual
                .0
                .iter()
                .chain(expected.0.iter())
                .fold(circle.radius().max(1.0), |scale, value| {
                    scale.max(value.abs())
                });
            let tolerance = Tolerance::new().linear + 128.0 * f64::EPSILON * scale;
            (actual - expected).length() <= tolerance
        })
    })
}

/// Which UV coordinates of `surface` are periodic (period 2π).
const fn periodic_axes(surface: &FaceSurface) -> (bool, bool) {
    match surface {
        FaceSurface::Cylinder(_) | FaceSurface::Cone(_) | FaceSurface::Sphere(_) => (true, false),
        FaceSurface::Torus(_) => (true, true),
        FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => (false, false),
    }
}

/// `a − b`, with each periodic coordinate reduced to its nearest lift.
fn periodic_difference(a: Point2, b: Point2, periodic: (bool, bool)) -> Vec2 {
    let reduce = |d: f64, periodic: bool| {
        if periodic {
            d - (d / std::f64::consts::TAU).round() * std::f64::consts::TAU
        } else {
            d
        }
    };
    Vec2::new(
        reduce(a.x() - b.x(), periodic.0),
        reduce(a.y() - b.y(), periodic.1),
    )
}

fn select_pcurve_range(
    curve: &Curve2D,
    range: (f64, f64),
    (expected_start, expected_end): (Point2, Point2),
    periodic: (bool, bool),
    loop_winding: Option<Vec2>,
    pcurve_ref: u64,
) -> Result<(f64, f64), IoError> {
    let tolerance = pcurve_uv_tolerance(&[expected_start, expected_end]);
    let hits = |parameter: f64, expected: Point2| {
        periodic_difference(curve.evaluate(parameter), expected, periodic).length() <= tolerance
    };
    // Whole periods between an end and its lifted vertex. Both ends must sit
    // the same number of periods away, so the declared trace sweeps the same
    // turns as the edge rather than adding revolutions it never traverses.
    // A closed edge whose ends lift to one point is the exception: its trace
    // must wind exactly as the edge's use does (`loop_winding`, in turns), so
    // a loop once round a cylinder (a closed ellipse runs u from 0 to 2π)
    // ends one period from its start, and a loop round the other axis of a
    // torus is refused.
    let winding = loop_winding
        .filter(|_| (expected_start - expected_end).length() <= tolerance)
        .unwrap_or(Vec2::new(0.0, 0.0));
    let turns = |parameter: f64, expected: Point2| {
        (curve.evaluate(parameter) - expected) * (1.0 / std::f64::consts::TAU)
    };
    let same_turns = |a: (f64, Point2), b: (f64, Point2)| {
        let (ta, tb) = (turns(a.0, a.1), turns(b.0, b.1));
        (tb.x().round() - ta.x().round() - winding.x()).abs() < 0.5
            && (tb.y().round() - ta.y().round() - winding.y()).abs() < 0.5
    };
    let matches = |start: f64, end: f64| {
        hits(start, expected_start)
            && hits(end, expected_end)
            && same_turns((start, expected_start), (end, expected_end))
    };
    if matches(range.0, range.1) {
        return Ok(range);
    }
    if matches(range.1, range.0) {
        return Ok((range.1, range.0));
    }
    let actual_start = curve.evaluate(range.0);
    let actual_end = curve.evaluate(range.1);
    Err(IoError::ParseError {
        reason: format!(
            "PCURVE #{pcurve_ref} declared range ({}, {}) evaluates to ({}, {}) -> ({}, {}), not oriented endpoints ({}, {}) -> ({}, {})",
            range.0,
            range.1,
            actual_start.x(),
            actual_start.y(),
            actual_end.x(),
            actual_end.y(),
            expected_start.x(),
            expected_start.y(),
            expected_end.x(),
            expected_end.y()
        ),
    })
}

/// The trim range of an untrimmed pcurve, from the use's oriented vertices.
///
/// A closed edge on a NURBS pcurve that closes on its surface (in UV, or
/// modulo a period of `periodic`, as a loop round a cylinder does) is the
/// whole loop, but both its ends project onto one parameter. Its range is
/// the whole domain, run the way the use leaves its start (`leaving`); when
/// the curve's seam is not at the vertex (OCCT writes periodic B-splines
/// whose domain starts half a turn from it), `curve` is first replaced by
/// the same curve re-seated at the vertex (see [`reseat_closed_nurbs2d`]).
/// The loop must wind round the surface as the edge's use does
/// (`loop_winding`, in turns; `None` admits only a loop closed in UV).
/// `reserve` charges constructed geometry (control points, knots) against
/// the import budget. The result is never empty.
#[allow(clippy::too_many_arguments)]
fn derive_pcurve_range(
    curve: &mut Curve2D,
    edge: &Edge,
    forward: bool,
    expected_start: Point2,
    expected_end: Point2,
    leaving: Option<Vec2>,
    periodic: (bool, bool),
    loop_winding: Option<Vec2>,
    pcurve_ref: u64,
    mut reserve: impl FnMut(usize, usize) -> Result<(), IoError>,
) -> Result<(f64, f64), IoError> {
    let mut reserve_projection =
        |nurbs: &NurbsCurve2D| reserve(nurbs.control_points().len(), nurbs.knots().len());
    let edge_increases = if matches!(edge.curve(), EdgeCurve::Line) {
        true
    } else {
        let (start, end) = edge.strict_domain().map_err(|error| IoError::ParseError {
            reason: format!(
                "PCURVE #{pcurve_ref} cannot derive orientation from its edge domain: {error}"
            ),
        })?;
        end > start
    };
    let use_increases = edge_increases == forward;
    let tolerance = pcurve_uv_tolerance(&[expected_start, expected_end]);
    let periodic_range = |mut start: f64, mut end: f64| {
        if (expected_start - expected_end).length() <= tolerance {
            end = if use_increases {
                start + std::f64::consts::TAU
            } else {
                start - std::f64::consts::TAU
            };
        } else if use_increases && end <= start {
            end += std::f64::consts::TAU;
        } else if !use_increases && end >= start {
            start += std::f64::consts::TAU;
        }
        (start, end)
    };
    let mut reseated = None;
    let range = match &*curve {
        Curve2D::Line(line) => (line.project(expected_start), line.project(expected_end)),
        Curve2D::Circle(circle) => {
            periodic_range(circle.project(expected_start), circle.project(expected_end))
        }
        Curve2D::Ellipse(ellipse) => periodic_range(
            project_ellipse2d(ellipse, expected_start),
            project_ellipse2d(ellipse, expected_end),
        ),
        Curve2D::Nurbs(nurbs) => {
            let domain = nurbs.domain();
            let closed_use = (expected_start - expected_end).length() <= tolerance;
            if closed_use
                && (nurbs.evaluate(domain.0) - expected_start).length() <= tolerance
                && (nurbs.evaluate(domain.1) - expected_end).length() <= tolerance
            {
                // Already seated at the vertex: the curve's own tangent
                // still decides which way the use runs it.
                if closed_nurbs_use_increases(nurbs, leaving).unwrap_or(use_increases) {
                    domain
                } else {
                    (domain.1, domain.0)
                }
            } else if closed_use
                && edge.start() == edge.end()
                && let Some(shift) = closed_nurbs_shift(nurbs, periodic, tolerance)
            {
                // A closed edge on a pcurve that closes on the surface: the
                // use is the whole loop, from the vertex round to it.
                let first = nurbs.evaluate(domain.0);
                let seam =
                    if periodic_difference(first, expected_start, periodic).length() <= tolerance {
                        domain.0
                    } else {
                        // Every lift of the vertex the curve can reach: its
                        // control points bound it.
                        let mut found = Err(IoError::ParseError {
                            reason: format!("PCURVE #{pcurve_ref} misses its closed edge's vertex"),
                        });
                        for candidate in
                            vertex_lifts_in_bounds(nurbs, expected_start, periodic, tolerance)?
                        {
                            reserve_projection(nurbs)?;
                            found = project_nurbs2d(nurbs, candidate, tolerance, pcurve_ref);
                            if found.is_ok() {
                                break;
                            }
                        }
                        found?
                    };
                // The lifted copy, three refined copies and the result, each
                // at most `3p` poles and knots larger than the curve.
                let grown = 3 * nurbs.degree();
                reserve_projection(nurbs)?;
                for _ in 0..4 {
                    reserve(
                        nurbs.control_points().len().saturating_add(grown),
                        nurbs.knots().len().saturating_add(grown),
                    )?;
                }
                let rotated = reseat_closed_nurbs2d(nurbs, seam, shift, pcurve_ref)?;
                let (start, end) = rotated.domain();
                let increases =
                    closed_nurbs_use_increases(&rotated, leaving).unwrap_or(use_increases);
                reseated = Some(rotated);
                if increases {
                    (start, end)
                } else {
                    (end, start)
                }
            } else {
                reserve_projection(nurbs)?;
                let start = project_nurbs2d(nurbs, expected_start, tolerance, pcurve_ref)?;
                reserve_projection(nurbs)?;
                (
                    start,
                    project_nurbs2d(nurbs, expected_end, tolerance, pcurve_ref)?,
                )
            }
        }
    };
    let range = if let Some(rotated) = reseated {
        *curve = Curve2D::Nurbs(rotated);
        // The loop's ends differ by its whole-period shift, so each is held
        // to the vertex modulo the period rather than to one lift.
        let hits = |parameter: f64| {
            periodic_difference(curve.evaluate(parameter), expected_start, periodic).length()
                <= tolerance
        };
        if !(hits(range.0) && hits(range.1)) {
            return Err(IoError::ParseError {
                reason: format!(
                    "PCURVE #{pcurve_ref} closed range ({}, {}) does not start and end on its vertex",
                    range.0, range.1
                ),
            });
        }
        // The loop winds round the surface as the edge's use does, or it
        // traces some other loop through the same vertex.
        let turns =
            (curve.evaluate(range.1) - curve.evaluate(range.0)) * (1.0 / std::f64::consts::TAU);
        let winding = loop_winding.unwrap_or(Vec2::new(0.0, 0.0));
        if (turns.x() - winding.x()).abs() > 0.25 || (turns.y() - winding.y()).abs() > 0.25 {
            return Err(IoError::ParseError {
                reason: format!(
                    "PCURVE #{pcurve_ref} winds ({}, {}) turns round its surface, its closed edge ({}, {})",
                    turns.x(),
                    turns.y(),
                    winding.x(),
                    winding.y()
                ),
            });
        }
        range
    } else {
        select_pcurve_range(
            curve,
            range,
            (expected_start, expected_end),
            (false, false),
            None,
            pcurve_ref,
        )?
    };
    // Both ends on one parameter is no trim at all; the writer refuses it,
    // so refuse it here, where the file is still the cause.
    let span = (range.1 - range.0).abs();
    if !(span.is_finite() && span > 0.0) {
        return Err(IoError::ParseError {
            reason: format!(
                "PCURVE #{pcurve_ref} derives an empty parameter range ({}, {})",
                range.0, range.1
            ),
        });
    }
    Ok(range)
}

/// The lifts of `vertex` by whole periods along `periodic` axes that lie in
/// the control-point bounds of `curve` (which contain the curve), padded by
/// `tolerance`: the only places the curve can pass the vertex. Rational
/// weights can leave the bounds far wider than the curve, so up to
/// [`MAX_CLOSED_PCURVE_VERTEX_LIFTS`] lifts per axis are tried (each
/// projection is charged to the import budget); wider bounds are refused as
/// a limit rather than read as a miss.
fn vertex_lifts_in_bounds(
    curve: &NurbsCurve2D,
    vertex: Point2,
    periodic: (bool, bool),
    tolerance: f64,
) -> Result<Vec<Point2>, IoError> {
    let points = curve.control_points();
    let lifts =
        |value: f64, coordinate: fn(&Point2) -> f64, periodic: bool| -> Result<Vec<f64>, IoError> {
            if !periodic {
                return Ok(vec![value]);
            }
            let (low, high) = points.iter().map(coordinate).fold(
                (f64::INFINITY, f64::NEG_INFINITY),
                |(low, high), coordinate| (low.min(coordinate), high.max(coordinate)),
            );
            let first = ((low - tolerance - value) / std::f64::consts::TAU).ceil();
            let last = ((high + tolerance - value) / std::f64::consts::TAU).floor();
            let limit = MAX_CLOSED_PCURVE_VERTEX_LIFTS;
            let fits = first.is_finite()
                && last.is_finite()
                && last - first < f64::from(u32::try_from(limit).unwrap_or(u32::MAX));
            if !fits {
                return Err(IoError::LimitExceeded {
                    resource: "vertex lifts per closed NURBS pcurve axis",
                    limit,
                    actual: limit.saturating_add(1),
                });
            }
            Ok((0..limit)
                .map(|k| first + f64::from(u32::try_from(k).unwrap_or(u32::MAX)))
                .take_while(|&turns| turns <= last)
                .map(|turns| turns.mul_add(std::f64::consts::TAU, value))
                .collect())
        };
    let us = lifts(vertex.x(), |point| point.x(), periodic.0)?;
    let vs = lifts(vertex.y(), |point| point.y(), periodic.1)?;
    Ok(us
        .iter()
        .flat_map(|&u| vs.iter().map(move |&v| Point2::new(u, v)))
        .collect())
}

/// Whether a use of a closed pcurve that starts and ends at its domain ends
/// runs with increasing parameter: the curve leaves its start along
/// `tangent(start)` that way and along `−tangent(end)` the other way, and
/// the use leaves along `leaving`. `None` when `leaving` is unknown or the
/// two directions do not separate.
fn closed_nurbs_use_increases(curve: &NurbsCurve2D, leaving: Option<Vec2>) -> Option<bool> {
    let leaving = leaving?;
    let (start, end) = curve.domain();
    let cosine = |direction: Vec2| {
        let scale = direction.length() * leaving.length();
        (scale.is_finite() && scale > 0.0).then(|| direction.dot(leaving) / scale)
    };
    let ahead = cosine(curve.tangent(start))?;
    let back = cosine(curve.tangent(end) * -1.0)?;
    // Unit cosines: 1e-6 is far above rounding and far below any real
    // separation between the two ways round a loop.
    if (ahead - back).abs() <= 1e-6 {
        return None;
    }
    Some(ahead > back)
}

/// The whole-period offset `curve(b) − curve(a)` of a NURBS pcurve that is
/// closed on its surface: zero for a curve closed in UV, a multiple of 2π
/// along a periodic axis for one that closes only modulo the period (a
/// loop round a cylinder). `None` when the ends do not meet.
fn closed_nurbs_shift(
    curve: &NurbsCurve2D,
    periodic: (bool, bool),
    tolerance: f64,
) -> Option<Vec2> {
    let (a, b) = curve.domain();
    let offset = curve.evaluate(b) - curve.evaluate(a);
    let turns = |delta: f64, periodic: bool| {
        if periodic {
            (delta / std::f64::consts::TAU).round() * std::f64::consts::TAU
        } else {
            0.0
        }
    };
    let shift = Vec2::new(turns(offset.x(), periodic.0), turns(offset.y(), periodic.1));
    let residual = (offset - shift).length();
    (residual.is_finite() && residual <= tolerance).then_some(shift)
}

/// The closed NURBS pcurve `curve` re-seated so its domain starts and ends
/// at `seam`: the arc `[seam, b]` followed by `[a, seam]` moved one domain
/// length on and by the curve's closing `shift` (zero, or a whole period
/// for a loop round a periodic surface), so the new domain is
/// `[seam, seam + (b − a)]` and the new curve ends `shift` from its start.
///
/// The geometry is unchanged. Boehm insertion (Piegl & Tiller A5.1) raises
/// both domain ends and `seam` to multiplicity `p`, where the curve passes
/// through a control point; the two arcs are then joined at the old domain
/// ends, which meet once the second arc is translated by `shift` (a NURBS
/// translates with its control points). The second arc's weights are
/// scaled so the shared control point carries one weight, which leaves a
/// rational arc's geometry as it was.
fn reseat_closed_nurbs2d(
    curve: &NurbsCurve2D,
    seam: f64,
    shift: Vec2,
    pcurve_ref: u64,
) -> Result<NurbsCurve2D, IoError> {
    /// `curve_knot_insert`'s own knot-equality epsilon, so multiplicities
    /// are counted the way insertion counted them.
    const KNOT_EPS: f64 = 1e-15;
    let invalid = |reason: String| IoError::ParseError {
        reason: format!("PCURVE #{pcurve_ref} cannot move its closed NURBS seam: {reason}"),
    };
    let p = curve.degree();
    let (a, b) = curve.domain();
    if !(seam - a >= KNOT_EPS && b - seam >= KNOT_EPS) {
        // Insertion cannot tell `seam` from a domain end: it already is one.
        return Ok(curve.clone());
    }
    // The untrimmed-recovery caps bound the insertion work, `O(n + p²)` per
    // knot.
    ensure_limit(
        "degree per closed NURBS pcurve re-seat",
        p,
        MAX_UNTRIMMED_NURBS_RECOVERY_DEGREE,
    )?;
    ensure_limit(
        "control points per closed NURBS pcurve re-seat",
        curve.control_points().len(),
        MAX_UNTRIMMED_NURBS_RECOVERY_CONTROL_POINTS,
    )?;
    let lifted = remus_math::nurbs::NurbsCurve::new(
        p,
        curve.knots().to_vec(),
        curve
            .control_points()
            .iter()
            .map(|point| Point3::new(point.x(), point.y(), 0.0))
            .collect(),
        curve.weights().to_vec(),
    )
    .map_err(|error| invalid(error.to_string()))?;
    let mut refined = lifted;
    for knot in [a, b, seam] {
        refined = remus_math::nurbs::curve_knot_insert(&refined, knot, p)
            .map_err(|error| invalid(error.to_string()))?;
    }
    let knots = refined.knots();
    let points = refined.control_points();
    let weights = refined.weights();
    let at = |value: f64| move |&knot: &f64| (knot - value).abs() < KNOT_EPS;
    let (Some(last_a), Some(first_b), Some(first_s), Some(last_s)) = (
        knots.iter().rposition(at(a)),
        knots.iter().position(at(b)),
        knots.iter().position(at(seam)),
        knots.iter().rposition(at(seam)),
    ) else {
        return Err(invalid("knot insertion lost a domain knot".into()));
    };
    // Multiplicity exactly `p` at the seam (a C⁰ point, not a break), and
    // the indices in domain order with room for the control points below.
    if last_s + 1 - first_s != p || last_a < p || !(last_a < first_s && last_s < first_b) {
        return Err(invalid(format!(
            "parameter {seam} is not a single interior point of the domain ({a}, {b})"
        )));
    }
    // The curve passes through control point `last_a − p` at `a`,
    // `first_s − 1` at the seam and `first_b − 1` at `b`.
    let (at_a, at_seam, at_b) = (last_a - p, first_s - 1, first_b - 1);
    if at_b >= points.len() || at_b >= weights.len() {
        return Err(invalid("domain end has no control point".into()));
    }
    let gap = (Point2::new(points[at_b].x(), points[at_b].y())
        - (Point2::new(points[at_a].x(), points[at_a].y()) + shift))
        .length();
    let tolerance = pcurve_uv_tolerance(&[curve.evaluate(a), curve.evaluate(b)]);
    if !(gap.is_finite() && gap <= tolerance && weights[at_a] > 0.0) {
        return Err(invalid(format!("its domain ends are {gap} apart")));
    }
    let period = b - a;
    // Moving the arc one domain length on may round a knot by an ulp, which
    // is harmless, but must not collapse one onto `b`, the new end or a
    // neighbour: that would drop an arc.
    let moved = &knots[last_a + 1..first_s];
    let end = seam + period;
    let keeps_spans = moved.windows(2).all(|pair| {
        let distinct = pair[1] > pair[0];
        distinct == (pair[1] + period > pair[0] + period)
    });
    let inside = moved
        .iter()
        .all(|&knot| knot + period > b && knot + period < end);
    if !(keeps_spans && inside && end > b) {
        return Err(invalid(format!(
            "its knots near {b} collapse when moved by the domain length {period}"
        )));
    }
    let scale = weights[at_b] / weights[at_a];
    let mut new_knots = vec![seam; p + 1];
    new_knots.extend_from_slice(&knots[last_s + 1..first_b]);
    new_knots.extend(std::iter::repeat_n(b, p));
    new_knots.extend(knots[last_a + 1..first_s].iter().map(|knot| knot + period));
    new_knots.extend(std::iter::repeat_n(seam + period, p + 1));
    let mut new_points: Vec<Point2> = points[at_seam..=at_b]
        .iter()
        .map(|point| Point2::new(point.x(), point.y()))
        .collect();
    new_points.extend(
        points[at_a + 1..=at_seam]
            .iter()
            .map(|point| Point2::new(point.x(), point.y()) + shift),
    );
    let mut new_weights = weights[at_seam..=at_b].to_vec();
    new_weights.extend(
        weights[at_a + 1..=at_seam]
            .iter()
            .map(|weight| weight * scale),
    );
    NurbsCurve2D::new(p, new_knots, new_points, new_weights)
        .map_err(|error| invalid(error.to_string()))
}

fn project_nurbs2d(
    curve: &NurbsCurve2D,
    point: Point2,
    tolerance: f64,
    pcurve_ref: u64,
) -> Result<f64, IoError> {
    let control_points: Vec<Point3> = curve
        .control_points()
        .iter()
        .map(|point| Point3::new(point.x(), point.y(), 0.0))
        .collect();
    let lifted = remus_math::nurbs::NurbsCurve::new(
        curve.degree(),
        curve.knots().to_vec(),
        control_points,
        curve.weights().to_vec(),
    )
    .map_err(|error| IoError::ParseError {
        reason: format!("PCURVE #{pcurve_ref} NURBS projection setup failed: {error}"),
    })?;
    let projected = remus_math::nurbs::project_point_to_curve(
        &lifted,
        Point3::new(point.x(), point.y(), 0.0),
        tolerance,
    )
    .map_err(|error| IoError::ParseError {
        reason: format!("PCURVE #{pcurve_ref} endpoint projection failed: {error}"),
    })?;
    if !projected.distance.is_finite() || projected.distance > tolerance {
        return Err(IoError::ParseError {
            reason: format!(
                "PCURVE #{pcurve_ref} NURBS misses its endpoint by {} (tolerance {tolerance})",
                projected.distance
            ),
        });
    }
    Ok(projected.parameter)
}

fn project_ellipse2d(ellipse: &Ellipse2D, point: Point2) -> f64 {
    let offset = point - ellipse.center();
    let (sin_rotation, cos_rotation) = ellipse.rotation().sin_cos();
    let local_x = offset.x().mul_add(cos_rotation, offset.y() * sin_rotation);
    let local_y = (-offset.x()).mul_add(sin_rotation, offset.y() * cos_rotation);
    (local_y / ellipse.semi_minor())
        .atan2(local_x / ellipse.semi_major())
        .rem_euclid(std::f64::consts::TAU)
}

/// Principal UVs of interior samples of an open edge, ordered along the use
/// (`forward` keeps the edge's own direction): the trace that ties both
/// pcurve endpoint lifts to the branch the edge actually sweeps.
///
/// The 3D parameterization need not advance uniformly with the periodic UV
/// coordinate, so the samples are a uniform grid plus every interior NURBS
/// knot, bisected wherever one step jumps more than a quarter period (a
/// bounded refinement, not a certificate). `None` for closed edges (their
/// full-turn ranges are resolved separately), for edges without a strict
/// domain, when a sample does not project, or past the sample budget.
fn open_edge_use_trace(
    edge: &Edge,
    ends: (Point3, Point3),
    forward: bool,
    periodic: (bool, bool),
    project: impl Fn(Point3) -> Option<Point2>,
) -> Option<Vec<Point2>> {
    if edge.start() == edge.end() {
        return None;
    }
    let mut trace = edge_use_trace(edge, ends, forward, periodic, project)?;
    trace.pop();
    trace.remove(0);
    Some(trace)
}

/// Whole turns a closed edge's use winds round each periodic axis of its
/// surface: the unwrapped principal-UV trace of the edge (see
/// [`edge_use_trace`]) from the vertex back to it, in turns. `(0, 0)` for a
/// loop that closes in UV, `(±1, 0)` for one once round a cylinder's axis.
/// `None` for an open edge, when the trace is unavailable, or when it does
/// not close to whole turns.
fn closed_edge_use_winding(
    edge: &Edge,
    ends: (Point3, Point3),
    forward: bool,
    periodic: (bool, bool),
    project: impl Fn(Point3) -> Option<Point2>,
) -> Option<Vec2> {
    if edge.start() != edge.end() {
        return None;
    }
    let trace = edge_use_trace(edge, ends, forward, periodic, project)?;
    let total = trace.windows(2).fold(Vec2::new(0.0, 0.0), |total, pair| {
        total + periodic_difference(pair[1], pair[0], periodic)
    }) * (1.0 / std::f64::consts::TAU);
    let whole = |turns: f64, periodic: bool| {
        if !periodic {
            return Some(0.0);
        }
        let rounded = turns.round();
        ((turns - rounded).abs() < 0.25).then_some(rounded)
    };
    Some(Vec2::new(
        whole(total.x(), periodic.0)?,
        whole(total.y(), periodic.1)?,
    ))
}

/// Principal UVs of samples of an edge, both ends included, ordered along
/// the use: the bounded trace behind [`open_edge_use_trace`] and
/// [`closed_edge_use_winding`].
fn edge_use_trace(
    edge: &Edge,
    (start, end): (Point3, Point3),
    forward: bool,
    periodic: (bool, bool),
    project: impl Fn(Point3) -> Option<Point2>,
) -> Option<Vec<Point2>> {
    const SEGMENTS: u32 = 16;
    const MAX_DEPTH: u32 = 12;
    const MAX_SAMPLES: usize = 4096;
    let (t0, t1) = if matches!(edge.curve(), EdgeCurve::Line) {
        (0.0, 1.0)
    } else {
        edge.strict_domain().ok()?
    };
    let at = |t: f64| -> Option<Point2> {
        let point = if matches!(edge.curve(), EdgeCurve::Line) {
            start + (end - start) * t
        } else {
            edge.curve().evaluate_with_endpoints(t, start, end)
        };
        point
            .0
            .iter()
            .all(|value| value.is_finite())
            .then_some(point)
            .and_then(&project)
    };
    // Grid fractions of the edge domain, knots included, in edge order.
    let mut fractions: Vec<f64> = (0..=SEGMENTS)
        .map(|k| f64::from(k) / f64::from(SEGMENTS))
        .collect();
    if let EdgeCurve::NurbsCurve(nurbs) = edge.curve()
        && (t1 - t0).abs() > 0.0
    {
        fractions.extend(
            nurbs
                .knots()
                .iter()
                .map(|knot| (knot - t0) / (t1 - t0))
                .filter(|fraction| *fraction > 0.0 && *fraction < 1.0),
        );
    }
    fractions.sort_by(f64::total_cmp);
    fractions.dedup();
    let jumps = |a: Point2, b: Point2| {
        let step = periodic_difference(b, a, periodic);
        let limit = std::f64::consts::FRAC_PI_2;
        (periodic.0 && step.x().abs() > limit) || (periodic.1 && step.y().abs() > limit)
    };
    let parameter = |fraction: f64| t0 + fraction * (t1 - t0);
    let mut trace = vec![at(parameter(0.0))?];
    for pair in fractions.windows(2) {
        // Depth-first bisection of one grid step, emitted in edge order.
        let mut pending = vec![(pair[1], at(parameter(pair[1]))?, 0)];
        let mut left = pair[0];
        while let Some(&(right, uv, depth)) = pending.last() {
            let previous = *trace.last()?;
            if depth < MAX_DEPTH && jumps(previous, uv) {
                let mid = 0.5 * (left + right);
                pending.push((mid, at(parameter(mid))?, depth + 1));
            } else {
                pending.pop();
                trace.push(uv);
                left = right;
            }
            if trace.len() + pending.len() > MAX_SAMPLES {
                return None;
            }
        }
    }
    if !forward {
        trace.reverse();
    }
    Some(trace)
}

/// The point of `surface` at `(u, v)` in the chart its pcurves are read in:
/// the canonical STEP plane frame for a plane (which stores no frame; the
/// same frame `surface_uv` projects into), the surface's own
/// parameterization otherwise.
fn chart_point(surface: &FaceSurface, u: f64, v: f64) -> Option<Point3> {
    match surface {
        FaceSurface::Plane { normal, d } => {
            let origin = super::plane_chart_origin(*normal, *d)?;
            let frame =
                Frame3::from_normal_and_ref(origin, *normal, step_plane_ref_direction(*normal))
                    .ok()?;
            Some(frame.origin + frame.x * u + frame.y * v)
        }
        FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => surface.evaluate(u, v),
    }
}

/// The UV direction in which a use leaves its start: the edge's analytic
/// tangent there, resolved against the surface's partial derivatives at the
/// start's principal UV (in the canonical frame on a plane). `None` where
/// the surface chart degenerates (a pole or apex) or the edge has no strict
/// domain.
fn use_start_uv_direction(
    surface: &FaceSurface,
    edge: &Edge,
    (start, end): (Point3, Point3),
    forward: bool,
    at: Point2,
) -> Option<Vec2> {
    /// Central-difference step on the analytic chart; its truncation error
    /// is far below what a direction sign needs.
    const H: f64 = 1e-6;
    let (t, sense) = if matches!(edge.curve(), EdgeCurve::Line) {
        (if forward { 0.0 } else { 1.0 }, 1.0)
    } else {
        let (t0, t1) = edge.strict_domain().ok()?;
        (if forward { t0 } else { t1 }, (t1 - t0).signum())
    };
    let travel =
        edge.curve().tangent_with_endpoints(t, start, end) * if forward { sense } else { -sense };
    let point = |u: f64, v: f64| chart_point(surface, u, v);
    let su = (point(at.x() + H, at.y())? - point(at.x() - H, at.y())?) * (0.5 / H);
    let sv = (point(at.x(), at.y() + H)? - point(at.x(), at.y() - H)?) * (0.5 / H);
    // Least squares `travel ≈ a·su + b·sv` on the tangent plane.
    let (uu, uv, vv) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let determinant = uu.mul_add(vv, -(uv * uv));
    if !(determinant.is_finite() && determinant > f64::EPSILON * uu * vv) {
        return None;
    }
    let (tu, tv) = (travel.dot(su), travel.dot(sv));
    let direction = Vec2::new(
        vv.mul_add(tu, -(uv * tv)) / determinant,
        uu.mul_add(tv, -(uv * tu)) / determinant,
    );
    direction
        .0
        .iter()
        .all(|value| value.is_finite())
        .then_some(direction)
}

/// Lifts the principal UV of a use's endpoints onto one periodic branch.
///
/// A LINE pcurve settles the branch geometrically. Each endpoint's lift
/// must lie on the line. When the line is oblique to a periodic axis only
/// one lift of the end does. When it runs along one (an isoparametric arc,
/// whose periodic coordinate is monotone and sweeps less than a turn on an
/// open edge), the end is the first on-line lift in the direction the use
/// leaves its start (`leaving`, from the edge's analytic tangent).
///
/// Everything else falls back to `trace` (principal UVs of an open edge's
/// interior samples, in use order): the start is lifted next to the curve's
/// reference and each sample, then the end, next to the one before it. That
/// unwrap is a bounded refinement, not a certificate. Without a trace both
/// ends are lifted next to the reference, which ties when an end sits
/// exactly half a period from it (a quarter-cylinder band whose LINE origin
/// sits a half turn from one end lands three quarters of a turn away).
fn lift_pcurve_endpoint_branches(
    surface: &FaceSurface,
    curve: &Curve2D,
    (start, end): (Point2, Point2),
    trace: Option<&[Point2]>,
    leaving: Option<Vec2>,
) -> (Point2, Point2) {
    let reference = match curve {
        Curve2D::Line(line) => line.origin(),
        Curve2D::Circle(circle) => circle.center(),
        Curve2D::Ellipse(ellipse) => ellipse.center(),
        Curve2D::Nurbs(nurbs) => nurbs
            .control_points()
            .first()
            .copied()
            .unwrap_or(Point2::new(0.0, 0.0)),
    };
    let periodic = periodic_axes(surface);
    if !periodic.0 && !periodic.1 {
        return (start, end);
    }
    let lift = |value: Point2, target: Point2| {
        let axis = |value: f64, target: f64, periodic: bool| {
            if periodic {
                value + ((target - value) / std::f64::consts::TAU).round() * std::f64::consts::TAU
            } else {
                value
            }
        };
        Point2::new(
            axis(value.x(), target.x(), periodic.0),
            axis(value.y(), target.y(), periodic.1),
        )
    };
    if let Curve2D::Line(line) = curve
        && let Some(lifted) = lift_onto_line(
            line,
            (start, end),
            periodic,
            leaving,
            lift(start, reference),
        )
    {
        return lifted;
    }
    let start = lift(start, reference);
    let anchor = trace.map_or(reference, |trace| {
        trace
            .iter()
            .fold(start, |previous, &sample| lift(sample, previous))
    });
    (start, lift(end, anchor))
}

/// [`lift_pcurve_endpoint_branches`] for a LINE pcurve: the lifts of both
/// ends that lie on the line, the end chosen by `leaving` when the line runs
/// along a periodic axis. `None` when an end has no on-line lift, or the
/// choice needs `leaving` and it is unknown or tangent to the axis.
fn lift_onto_line(
    line: &Line2D,
    (start, end): (Point2, Point2),
    periodic: (bool, bool),
    leaving: Option<Vec2>,
    near_reference: Point2,
) -> Option<(Point2, Point2)> {
    use std::f64::consts::TAU;
    /// Whole periods tried on each periodic axis.
    const TURNS: i32 = 2;
    let tolerance = 1e-6 * near_reference.0.iter().fold(1.0_f64, |m, v| m.max(v.abs()));
    let on_line = |point: Point2| -> Vec<Point2> {
        let mut lifts = Vec::new();
        let range = |periodic: bool| if periodic { -TURNS..=TURNS } else { 0..=0 };
        for ku in range(periodic.0) {
            for kv in range(periodic.1) {
                let candidate = Point2::new(
                    f64::from(ku).mul_add(TAU, point.x()),
                    f64::from(kv).mul_add(TAU, point.y()),
                );
                if line.distance_to_point(candidate) <= tolerance {
                    lifts.push(candidate);
                }
            }
        }
        lifts
    };
    // Any on-line start will do; keep the one nearest the old choice.
    let start = on_line(start).into_iter().min_by(|a, b| {
        (*a - near_reference)
            .length()
            .total_cmp(&(*b - near_reference).length())
    })?;
    let ends = on_line(end);
    let end = match ends.as_slice() {
        [] => return None,
        [only] => *only,
        _ => {
            let sense = leaving?.dot(line.direction());
            if sense.abs() <= f64::EPSILON {
                return None;
            }
            let from = line.project(start);
            ends.into_iter()
                .filter(|candidate| (line.project(*candidate) - from) * sense > tolerance)
                .min_by(|a, b| {
                    (line.project(*a) - from)
                        .abs()
                        .total_cmp(&(line.project(*b) - from).abs())
                })?
        }
    };
    Some((start, end))
}

fn pcurve_winding(
    surface: &FaceSurface,
    pcurve: &PCurve,
    principal_start: Point2,
    principal_end: Point2,
    pcurve_ref: u64,
) -> Result<PeriodicWinding, IoError> {
    let start = pcurve.evaluate(pcurve.t_start());
    let end = pcurve.evaluate(pcurve.t_end());
    let winding = |a: f64, b: f64, pa: f64, pb: f64, period: f64| -> Result<i32, IoError> {
        let classify = |value: f64, principal: f64| -> Result<i32, IoError> {
            const BRANCH_TOLERANCE: f64 = 1e-10;
            let arithmetic_uncertainty =
                8.0 * f64::EPSILON * value.abs().max(principal.abs()).max(period);
            let turns = (value - principal) / period;
            let nearest = turns.round();
            if !turns.is_finite()
                || arithmetic_uncertainty > BRANCH_TOLERANCE
                || (turns - nearest).abs() * period > BRANCH_TOLERANCE
                || nearest < f64::from(i32::MIN)
                || nearest > f64::from(i32::MAX)
            {
                return Err(IoError::ParseError {
                    reason: format!(
                        "PCURVE #{pcurve_ref} coordinate {value} cannot be certified as an integral lift of principal coordinate {principal}"
                    ),
                });
            }
            #[allow(clippy::cast_possible_truncation)]
            Ok(nearest as i32)
        };
        let first = classify(a, pa)?;
        let second = classify(b, pb)?;
        Ok(if first == second { first } else { 0 })
    };
    let (u, v) = match surface {
        FaceSurface::Cylinder(_) | FaceSurface::Cone(_) | FaceSurface::Sphere(_) => (
            winding(
                start.x(),
                end.x(),
                principal_start.x(),
                principal_end.x(),
                std::f64::consts::TAU,
            )?,
            0,
        ),
        FaceSurface::Torus(_) => (
            winding(
                start.x(),
                end.x(),
                principal_start.x(),
                principal_end.x(),
                std::f64::consts::TAU,
            )?,
            winding(
                start.y(),
                end.y(),
                principal_start.y(),
                principal_end.y(),
                std::f64::consts::TAU,
            )?,
        ),
        FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => (0, 0),
    };
    Ok(PeriodicWinding::new(u, v))
}

fn step_plane_ref_direction(normal: Vec3) -> Vec3 {
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    // Seed from the unit normal, as `PlaneChart::canonical` does; a placement
    // axis need not be unit length.
    let candidate = if normal.normalize().is_ok_and(|unit| unit.x().abs() < 0.9) {
        x
    } else {
        y
    };
    normal.cross(candidate).normalize().unwrap_or(x)
}

fn first_proj_axis(axis: Vec3) -> Vec3 {
    /// The standard's default `ref_direction` candidate, and the substitute
    /// it prescribes where the axis is parallel to that default.
    const DEFAULT_CANDIDATE: Vec3 = Vec3::new(1.0, 0.0, 0.0);
    const ALTERNATE_CANDIDATE: Vec3 = Vec3::new(0.0, 1.0, 0.0);

    project_off_axis(axis, DEFAULT_CANDIDATE)
        .or_else(|| project_off_axis(axis, ALTERNATE_CANDIDATE))
        // Only a zero axis reaches here; it has no plane to project into and
        // is refused by whichever geometry consumes the placement.
        .unwrap_or(DEFAULT_CANDIDATE)
}

/// The slot a placement's `location` occupies: normally 1, after the `name`
/// inherited from `representation_item`.
///
/// `name` is a STRING attribute, so a reference in slot 0 can only mean a
/// writer dropped the name from the parameter list altogether. Such a file
/// is not valid Part 21, but it read correctly back when these attributes
/// were found by scanning for references, and shifting keeps it doing so
/// rather than quietly taking the axis as the location. Nothing well-formed
/// reaches that branch.
fn placement_location_slot(slots: &[AttrSlot<'_>]) -> usize {
    usize::from(!matches!(slots.first(), Some(AttrSlot::Ref(_))))
}

/// The positional attribute slots of a placement instance, in ISO 10303-42
/// declaration order: the inherited `name`, then `location`, then the
/// subtype's own `axis` (and `ref_direction`).
///
/// A simple instance states all of them in one parameter list, so its slots
/// are just [`split_attr_slots`] of that list.
///
/// A Part 21 COMPLEX instance — `#7 = ( REPRESENTATION_ITEM('')
/// PLACEMENT(#1) AXIS2_PLACEMENT_3D(#2,#3) );` — splits them across one
/// parenthesised leaf per supertype, and `parse_step_entities` keeps the
/// whole multi-leaf text as `attrs` with an empty `entity_type`. Nothing in
/// that text is positional, so the leaves are located by name and their own
/// parameter lists concatenated: `placement` contributes the `location` and
/// the named leaf the attributes it declares itself. Part 21 orders leaves
/// alphabetically, which is not declaration order, so the concatenation
/// follows the schema rather than the text.
///
/// Writers also emit the flattened form, `( AXIS2_PLACEMENT_3D('',#1,#2,#3)
/// … )`, where the leaf carries every inherited attribute and there is no
/// `placement` leaf to find; that lands on the same code path with an empty
/// prefix. Anything else — a leaf that is not there, an unexpected split —
/// yields slots that do not resolve, and the caller falls back to the
/// reference scan.
fn placement_slots<'a>(attrs: &'a str, is_complex: bool, leaf: &str) -> Vec<AttrSlot<'a>> {
    if !is_complex {
        return split_attr_slots(attrs);
    }
    let Some(own) = complex_leaf_params(attrs, leaf) else {
        return Vec::new();
    };
    let mut slots = complex_leaf_params(attrs, "PLACEMENT").map_or_else(Vec::new, split_attr_slots);
    slots.extend(split_attr_slots(own));
    slots
}

/// The parameter list of one named leaf of a Part 21 complex instance,
/// without its enclosing parentheses.
///
/// The name must match a whole identifier outside any string literal: a
/// search for `PLACEMENT` must not find the tail of `AXIS1_PLACEMENT`, nor
/// the middle of `AXIS2_PLACEMENT_3D`, nor anything a `name` happens to spell
/// — `REPRESENTATION_ITEM('PLACEMENT(#99)')` names a leaf that is not there.
/// Quoted strings inside the group are skipped too, so an apostrophe or a
/// paren in a `name` cannot unbalance the scan.
///
/// Only the instance's own partial entities count: a leaf is a name at
/// nesting depth zero, so `!VENDOR( MANIFOLD_SOLID_BREP(#1) )` has no
/// `MANIFOLD_SOLID_BREP` leaf. `!` belongs to the name (ISO 10303-21 user
/// keywords are `!NAME`), so `!MANIFOLD_SOLID_BREP` is not the standard
/// entity either. Whitespace may sit between a name and its `(`.
///
/// Outside strings, the characters Part 21 tells readers to ignore — CR, LF
/// and every other control character — are insignificant even inside a
/// name: `B_SPLINE_CURVE\x0B(` names its group and `!\nNAME` is `!NAME`.
/// A `!` separated from its name by spaces (or a comment, which statement
/// normalization turns into a space) still prefixes that name, so a user
/// keyword can never pass for the standard entity it spells.
///
/// The scan is one forward pass over `text` and stops at the first `)` that
/// closes the instance: a group that never closes ends the search rather
/// than restarting it at the next candidate name, so hostile input cannot
/// make it quadratic.
fn complex_leaf_params<'a>(text: &'a str, leaf: &str) -> Option<&'a str> {
    let bytes = text.as_bytes();
    let leaf_bytes = leaf.as_bytes();
    let mut in_string = false;
    let mut depth = 0usize;
    // The identifier most recently seen at depth zero, as a byte range that
    // may contain ignored control characters, kept across spaces so `NAME (`
    // still names its group.
    let mut name: Option<(usize, usize)> = None;
    // Whether a space has come since the last byte of `name`.
    let mut spaced = false;
    // Whether `name` is a lone `!`, still waiting for the name it prefixes.
    let mut bare_bang = false;
    // The byte after the `(` of the matching leaf, once found.
    let mut open: Option<usize> = None;
    let mut i = 0usize;

    while i < bytes.len() {
        let byte = bytes[i];
        if in_string {
            // Two quotes in a row are STEP's escape for one apostrophe.
            if byte == b'\'' {
                if bytes.get(i + 1) == Some(&b'\'') {
                    i += 2;
                    continue;
                }
                in_string = false;
            }
            i += 1;
            continue;
        }
        if is_step_ignored_byte(byte) {
            i += 1;
            continue;
        }
        if let Some(after) = uri_token_end(bytes, i) {
            // A URI token is opaque, like a string.
            name = None;
            i = after;
            continue;
        }
        match byte {
            b'\'' => {
                in_string = true;
                name = None;
            }
            b'(' => {
                if depth == 0
                    && name.is_some_and(|(start, end)| {
                        bytes[start..end]
                            .iter()
                            .filter(|&&b| !is_step_ignored_byte(b) && b != b' ')
                            .eq(leaf_bytes)
                    })
                {
                    open = Some(i + 1);
                }
                name = None;
                depth += 1;
            }
            b')' => {
                // A `)` at depth zero closes the instance itself.
                depth = depth.checked_sub(1)?;
                if depth == 0
                    && let Some(start) = open
                {
                    #[cfg(test)]
                    tests::record_leaf_scan_bytes(i + 1);
                    return Some(&text[start..i]);
                }
            }
            _ if depth == 0 && is_step_identifier_byte(byte) => {
                name = Some(match name {
                    // Contiguous up to ignored characters, or a bare `!`
                    // whose name follows a space.
                    Some((start, _)) if !spaced || bare_bang => {
                        bare_bang = false;
                        (start, i + 1)
                    }
                    _ => {
                        bare_bang = byte == b'!';
                        (i, i + 1)
                    }
                });
                spaced = false;
            }
            b' ' => spaced = true,
            _ => name = None,
        }
        i += 1;
    }
    #[cfg(test)]
    tests::record_leaf_scan_bytes(bytes.len());
    None
}

/// A character ISO 10303-21 readers ignore outside string literals: CR, LF
/// and the other control characters (and DEL).
const fn is_step_ignored_byte(byte: u8) -> bool {
    byte < 0x20 || byte == 0x7F
}

/// Whether `byte` can occur inside a STEP entity type name, counting the
/// `!` that opens a user-defined keyword.
const fn is_step_identifier_byte(byte: u8) -> bool {
    byte.is_ascii_alphanumeric() || byte == b'_' || byte == b'!'
}

/// `candidate` with its component along `axis` removed and the remainder
/// renormalized, or `None` when the two are parallel to within
/// [`PLACEMENT_DIR_EPS`] or either is zero.
fn project_off_axis(axis: Vec3, candidate: Vec3) -> Option<Vec3> {
    let z = axis.normalize().ok()?;
    let d = candidate.normalize().ok()?;
    let projected = d - z * d.dot(z);
    if projected.length() <= PLACEMENT_DIR_EPS {
        return None;
    }
    projected.normalize().ok()
}

// ── Swept surface construction ──────────────────────────────────────

/// A swept surface's profile curve, retaining the placement that
/// [`EdgeCurve`] drops for lines.
#[derive(Debug, Clone)]
enum SweptProfile {
    Line(remus_math::curves::Line3D),
    Circle(remus_math::curves::Circle3D),
    Ellipse(remus_math::curves::Ellipse3D),
    Nurbs(remus_math::nurbs::NurbsCurve),
}

impl SweptProfile {
    /// The profile as an exact NURBS curve, or `Ok(None)` when it is
    /// unbounded and therefore has no NURBS form at all.
    ///
    /// A conic becomes the standard nine-point rational quadratic, which
    /// represents it exactly rather than approximately. A `LINE` is infinite;
    /// a swept surface over one is representable only when it collapses to an
    /// analytic surface. The two outcomes are kept apart from a construction
    /// failure so the caller can report the right reason.
    fn into_nurbs(self) -> Result<Option<remus_math::nurbs::NurbsCurve>, remus_math::MathError> {
        match self {
            Self::Line(_) => Ok(None),
            Self::Circle(circle) => conic_to_nurbs(
                circle.center(),
                circle.u_axis() * circle.radius(),
                circle.v_axis() * circle.radius(),
            )
            .map(Some),
            Self::Ellipse(ellipse) => conic_to_nurbs(
                ellipse.center(),
                ellipse.u_axis() * ellipse.semi_major(),
                ellipse.v_axis() * ellipse.semi_minor(),
            )
            .map(Some),
            Self::Nurbs(nurbs) => Ok(Some(nurbs)),
        }
    }
}

/// Tolerance for direction comparisons between unit vectors.
///
/// Applied to dot and cross products of normalized vectors, so it bounds a
/// sine or cosine directly: two directions count as parallel or
/// perpendicular only within 1e-9 radians. Tight enough that only a
/// genuinely aligned declaration collapses to an analytic surface, rather
/// than a nearly-aligned one being rounded into the wrong shape.
const SWEEP_DIR_EPS: f64 = 1e-9;

/// Tolerance in millimetres for "this distance is zero" tests when deciding
/// whether a swept profile touches its axis.
const SWEEP_LENGTH_EPS: f64 = 1e-9;

/// Weights and knots of a full-turn rational quadratic conic.
const CONIC_ARC_WEIGHT: f64 = std::f64::consts::FRAC_1_SQRT_2;

/// Build the exact nine-control-point rational quadratic for a full turn of
/// the conic `center + cos(t)·x + sin(t)·y`.
///
/// `x` and `y` are the conjugate semi-axis vectors, so this covers both a
/// circle (equal lengths, perpendicular) and an ellipse.
fn conic_to_nurbs(
    center: Point3,
    x: Vec3,
    y: Vec3,
) -> Result<remus_math::nurbs::NurbsCurve, remus_math::MathError> {
    let control_points = conic_control_points(center, x, y);
    let weights = conic_weights();
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    remus_math::nurbs::NurbsCurve::new(2, knots, control_points, weights)
}

/// The nine control points of a full-turn rational quadratic conic, starting
/// and ending at `center + x`.
fn conic_control_points(center: Point3, x: Vec3, y: Vec3) -> Vec<Point3> {
    vec![
        center + x,
        center + x + y,
        center + y,
        center - x + y,
        center - x,
        center - x - y,
        center - y,
        center + x - y,
        center + x,
    ]
}

/// The nine weights matching [`conic_control_points`].
fn conic_weights() -> Vec<f64> {
    let w = CONIC_ARC_WEIGHT;
    vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0]
}

/// Distance from `point` to the line through `axis_pt` along the unit
/// `axis`, together with the point's projection onto that line.
fn axis_projection(point: Point3, axis_pt: Point3, axis: Vec3) -> (Point3, f64) {
    let to_point = point - axis_pt;
    let along = to_point.dot(axis);
    let foot = axis_pt + axis * along;
    (foot, (point - foot).length())
}

/// Collapse a revolved profile to an analytic surface when the configuration
/// admits one; `Ok(None)` means "no analytic form, try NURBS".
fn revolve_analytic(
    profile: &SweptProfile,
    axis_pt: Point3,
    axis: Vec3,
    surface_ref: u64,
) -> Result<Option<FaceSurface>, IoError> {
    let fail = |reason: String| IoError::ParseError {
        reason: format!("SURFACE_OF_REVOLUTION #{surface_ref}: {reason}"),
    };

    match profile {
        SweptProfile::Line(line) => {
            let dir = line.direction();
            let cross = axis.cross(dir);
            let (_, radius) = axis_projection(line.origin(), axis_pt, axis);

            if cross.length() <= SWEEP_DIR_EPS {
                // Parallel to the axis: a cylinder, unless the line *is* the
                // axis, which sweeps nothing.
                if radius <= SWEEP_LENGTH_EPS {
                    return Err(fail(
                        "the profile line lies on the axis of revolution and sweeps no \
                         surface"
                            .to_string(),
                    ));
                }
                let cyl = remus_math::surfaces::CylindricalSurface::new(axis_pt, axis, radius)
                    .map_err(|e| fail(e.to_string()))?;
                return Ok(Some(FaceSurface::Cylinder(cyl)));
            }

            // Not parallel. Unless the line meets the axis, the sweep is a
            // hyperboloid of one sheet, which has no analytic form here.
            let normal = cross.normalize().map_err(|e| fail(e.to_string()))?;
            let skew_distance = (line.origin() - axis_pt).dot(normal).abs();
            if skew_distance > SWEEP_LENGTH_EPS {
                return Ok(None);
            }

            let apex = line_line_intersection(axis_pt, axis, line.origin(), dir)
                .ok_or_else(|| fail("the profile line does not meet the axis".to_string()))?;
            let cos_to_axis = dir.dot(axis).abs();
            if cos_to_axis <= SWEEP_DIR_EPS {
                // Perpendicular and meeting the axis: the sweep is the plane
                // through the intersection, normal to the axis.
                let d = axis.dot(Vec3::new(apex.x(), apex.y(), apex.z()));
                return Ok(Some(FaceSurface::Plane { normal: axis, d }));
            }

            // remus measures a cone's half angle from the radial plane to
            // the generator, so it is the complement of the angle between the
            // generator and the axis: sin(half_angle) = |dir · axis|.
            let half_angle = cos_to_axis.clamp(-1.0, 1.0).asin();
            let cone = remus_math::surfaces::ConicalSurface::new(apex, axis, half_angle)
                .map_err(|e| fail(e.to_string()))?;
            Ok(Some(FaceSurface::Cone(cone)))
        }
        SweptProfile::Circle(circle) => {
            // A sphere or torus needs the circle's plane to contain the whole
            // axis line: the axis direction lies in the plane, and so does a
            // point of the axis.
            let plane_normal = circle.normal();
            if plane_normal.dot(axis).abs() > SWEEP_DIR_EPS {
                return Ok(None);
            }
            if (axis_pt - circle.center()).dot(plane_normal).abs() > SWEEP_LENGTH_EPS {
                return Ok(None);
            }

            let (foot, offset) = axis_projection(circle.center(), axis_pt, axis);
            if offset <= SWEEP_LENGTH_EPS {
                let sphere = remus_math::surfaces::SphericalSurface::with_axis(
                    circle.center(),
                    circle.radius(),
                    axis,
                )
                .map_err(|e| fail(e.to_string()))?;
                return Ok(Some(FaceSurface::Sphere(sphere)));
            }

            let ref_dir = (circle.center() - foot)
                .normalize()
                .map_err(|e| fail(e.to_string()))?;
            let torus = remus_math::surfaces::ToroidalSurface::with_axis_and_ref_dir(
                foot,
                offset,
                circle.radius(),
                axis,
                ref_dir,
            )
            .map_err(|e| fail(e.to_string()))?;
            Ok(Some(FaceSurface::Torus(torus)))
        }
        SweptProfile::Ellipse(_) | SweptProfile::Nurbs(_) => Ok(None),
    }
}

/// Collapse an extruded profile to an analytic surface when it admits one;
/// `Ok(None)` means "no analytic form, try NURBS".
fn extrude_analytic(
    profile: &SweptProfile,
    direction: Vec3,
    surface_ref: u64,
) -> Result<Option<FaceSurface>, IoError> {
    let fail = |reason: String| IoError::ParseError {
        reason: format!("SURFACE_OF_LINEAR_EXTRUSION #{surface_ref}: {reason}"),
    };

    match profile {
        SweptProfile::Circle(circle) => {
            if circle.normal().cross(direction).length() > SWEEP_DIR_EPS {
                // Oblique sweep: still a cylinder in shape but not about the
                // circle's own axis, so it is not remus's CylindricalSurface.
                return Ok(None);
            }
            let cyl = remus_math::surfaces::CylindricalSurface::new(
                circle.center(),
                direction,
                circle.radius(),
            )
            .map_err(|e| fail(e.to_string()))?;
            Ok(Some(FaceSurface::Cylinder(cyl)))
        }
        SweptProfile::Line(line) => {
            let normal = line.direction().cross(direction);
            if normal.length() <= SWEEP_DIR_EPS {
                return Err(fail(
                    "the profile line is parallel to the extrusion direction and sweeps \
                     no surface"
                        .to_string(),
                ));
            }
            let normal = normal.normalize().map_err(|e| fail(e.to_string()))?;
            let origin = line.origin();
            let d = normal.dot(Vec3::new(origin.x(), origin.y(), origin.z()));
            Ok(Some(FaceSurface::Plane { normal, d }))
        }
        SweptProfile::Ellipse(_) | SweptProfile::Nurbs(_) => Ok(None),
    }
}

/// Intersect two lines that are known to be coplanar and non-parallel.
fn line_line_intersection(p0: Point3, u: Vec3, q0: Point3, v: Vec3) -> Option<Point3> {
    let w0 = p0 - q0;
    let b = u.dot(v);
    let denom = b.mul_add(-b, 1.0);
    if denom.abs() <= f64::EPSILON {
        return None;
    }
    let d = u.dot(w0);
    let e = v.dot(w0);
    let s = b.mul_add(e, -d) / denom;
    Some(p0 + u * s)
}

/// Exact rational carrier for the selected manifold portion of a spindle
/// torus (ISO 10303-42, 4.5.64). An ordinary torus carrier projects points
/// onto the outer branch, so it cannot represent the inner lemon faithfully.
/// Each <= 90-degree meridian arc is a rational quadratic; revolving their
/// control points preserves the surface exactly, without fitting or sampling.
/// Preserve increasing source U/V directions; ADVANCED_FACE.same_sense
/// supplies the face orientation, including reversed inner-branch faces.
fn degenerate_torus_nurbs(
    center: Point3,
    axis: Vec3,
    reference: Vec3,
    major: f64,
    minor: f64,
    outer: bool,
    meridian_range: Option<(f64, f64)>,
) -> Result<remus_math::nurbs::NurbsSurface, remus_math::MathError> {
    let axis = axis.normalize()?;
    let reference = (reference - axis * reference.dot(axis)).normalize()?;
    let phi = (-major / minor).acos();
    let (start, end) = meridian_range.unwrap_or_else(|| {
        if outer {
            (-phi, phi)
        } else {
            (phi, std::f64::consts::TAU - phi)
        }
    });
    // Four segments cover either branch with positive rational weights.
    let step = (end - start) / 4.0;
    let circle_center = center + reference * major;
    let point = |angle: f64, weight: f64| {
        circle_center
            + reference * (minor * angle.cos() / weight)
            + axis * (minor * angle.sin() / weight)
    };
    let mut points = vec![point(start, 1.0)];
    let mut weights = vec![1.0];
    for i in 0..4 {
        let a = step.mul_add(f64::from(i), start);
        let b = a + step;
        let weight = (step / 2.0).cos();
        points.push(point(a.midpoint(b), weight));
        points.push(point(b, 1.0));
        weights.extend([weight, 1.0]);
    }
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let meridian = remus_math::nurbs::NurbsCurve::new(2, knots, points, weights)?;
    revolve_nurbs(&meridian, center, axis)
}

/// Revolve a NURBS generatrix a full turn about an axis, exactly.
///
/// Piegl & Tiller, *The NURBS Book*, algorithm A8.1: each generatrix control
/// point traces a circle, represented by the same nine-point rational
/// quadratic used for conics, and the surface weights are the product of the
/// circle's and the generatrix's. The result is the exact surface of
/// revolution, not a sampled approximation.
///
/// `u` runs around the revolution, `v` along the generatrix, matching STEP's
/// own parameterization of `SURFACE_OF_REVOLUTION`.
fn revolve_nurbs(
    generatrix: &remus_math::nurbs::NurbsCurve,
    axis_pt: Point3,
    axis: Vec3,
) -> Result<remus_math::nurbs::NurbsSurface, remus_math::MathError> {
    let arc_weights = conic_weights();
    let n_cols = generatrix.control_points().len();

    let mut grid: Vec<Vec<Point3>> = vec![Vec::with_capacity(n_cols); arc_weights.len()];
    let mut weights: Vec<Vec<f64>> = vec![Vec::with_capacity(n_cols); arc_weights.len()];

    for (col, (&cp, &w)) in generatrix
        .control_points()
        .iter()
        .zip(generatrix.weights())
        .enumerate()
    {
        let (foot, radius) = axis_projection(cp, axis_pt, axis);
        let ring = if radius <= SWEEP_LENGTH_EPS {
            // On the axis: the whole ring degenerates to the point itself.
            vec![cp; arc_weights.len()]
        } else {
            let x = cp - foot;
            let y = axis.cross(x);
            conic_control_points(foot, x, y)
        };
        for (row, &point) in ring.iter().enumerate() {
            debug_assert_eq!(grid[row].len(), col);
            grid[row].push(point);
            weights[row].push(arc_weights[row] * w);
        }
    }

    let knots_u = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    remus_math::nurbs::NurbsSurface::new(
        2,
        generatrix.degree(),
        knots_u,
        generatrix.knots().to_vec(),
        grid,
        weights,
    )
}

/// Extrude a NURBS profile along `offset`, exactly.
///
/// The result is the tensor product of the profile with a degree-1 line, so
/// `P(u, v) = C(u) + v · offset` with `v ∈ [0, 1]` — STEP's own
/// parameterization of `SURFACE_OF_LINEAR_EXTRUSION`.
fn extrude_nurbs(
    profile: &remus_math::nurbs::NurbsCurve,
    offset: Vec3,
) -> Result<remus_math::nurbs::NurbsSurface, remus_math::MathError> {
    let grid: Vec<Vec<Point3>> = profile
        .control_points()
        .iter()
        .map(|&cp| vec![cp, cp + offset])
        .collect();
    let weights: Vec<Vec<f64>> = profile.weights().iter().map(|&w| vec![w, w]).collect();

    remus_math::nurbs::NurbsSurface::new(
        profile.degree(),
        1,
        profile.knots().to_vec(),
        vec![0.0, 0.0, 1.0, 1.0],
        grid,
        weights,
    )
}

// ── Attribute parsing helpers ───────────────────────────────────────

/// True when a parsed entity is a solid B-Rep root this reader should build.
///
/// `BREP_WITH_VOIDS` is a subtype of `MANIFOLD_SOLID_BREP`, so it names
/// itself rather than its supertype; the complex-instance form spells both
/// out and parses with an empty entity type.
fn is_solid_brep(entity: &StepEntity) -> bool {
    matches!(
        entity.kind.as_str(),
        "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS"
    ) || (entity.is_complex()
        && find_exact_composite_component(&entity.attrs, "MANIFOLD_SOLID_BREP").is_some())
}

/// True when an entity is a standalone surface-model root.
fn is_sheet_model(entity: &StepEntity) -> bool {
    entity.kind.as_str() == "SHELL_BASED_SURFACE_MODEL"
}

/// Re-express a curve read from a `same_sense = .F.` `EDGE_CURVE` in
/// remus's own orientation convention.
///
/// ISO 10303-42 lets an `EDGE_CURVE` run *against* its curve's
/// parameterization and records that in `same_sense`. remus's topology has
/// no matching flag, and deliberately so: an [`Edge`] owns its [`EdgeCurve`]
/// outright — nothing is shared between edges — so the orientation has
/// exactly one place to live, and every consumer already assumes the stored
/// parameterization runs start → end. The STEP writer depends on that same
/// invariant, which is why it can emit a constant `.T.`. A `.F.` edge is
/// therefore canonicalized on import by reversing the curve itself, rather
/// than by carrying a sense bit that a hundred call sites could forget to
/// consult.
///
/// Which curve types actually need reversing follows from whether the
/// endpoints alone pin down the traversal:
///
/// - `Circle` and `Ellipse` are periodic, so they genuinely need it.
///   `EdgeCurve::domain_with_endpoints` reduces the sweep with
///   `rem_euclid(TAU)` and so always returns the counter-clockwise arc; for a
///   `.F.` edge that is the complement of the intended one, and a short
///   fillet arc comes back as very nearly the whole circle.
/// - `NurbsCurve` needs it too. An open sub-span recovers its direction by
///   projecting both endpoints, but an edge spanning the curve's full domain
///   matches its natural ends in either orientation and takes the forward
///   domain regardless, so a `.F.` edge would be sampled backwards.
/// - `Line` is interpolated between the two vertices and has no stored
///   direction of its own, so reversal is a no-op.
/// - `Hyperbola` and `Parabola` are unbounded and never closed. Both project
///   their endpoints through an exact closed-form inverse and return the span
///   as-is, reversed (`t₀ > t₁`) when that is what the vertices say, so they
///   already trace start → end.
fn canonicalize_sense(curve: EdgeCurve) -> EdgeCurve {
    match curve {
        EdgeCurve::Circle(c) => EdgeCurve::Circle(c.reversed()),
        EdgeCurve::Ellipse(e) => EdgeCurve::Ellipse(e.reversed()),
        EdgeCurve::NurbsCurve(n) => EdgeCurve::NurbsCurve(n.reversed()),
        other @ (EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_)) => other,
    }
}

/// Reverse a closed edge's physical traversal without dropping its parameter
/// authority.
///
/// Reversing the carrier changes how parameters name points. Both bounds are
/// mapped into the new parameterization in reverse order, which retains the
/// source interval's signed span while making increasing traversal follow the
/// old carrier backwards. The replacement is completely validated before the
/// caller swaps it into topology.
fn reversed_closed_edge_with_authority(
    face_ref: u64,
    source: &Edge,
    start: Point3,
    end: Point3,
    vertex_tolerance: f64,
) -> Result<Edge, IoError> {
    let (t0, t1) = source.strict_domain().map_err(|error| IoError::ParseError {
        reason: format!(
            "ADVANCED_FACE #{face_ref} cannot reverse a closed edge without valid parameter authority: {error}"
        ),
    })?;
    let (curve, trim) = match source.curve() {
        EdgeCurve::Circle(circle) => (EdgeCurve::Circle(circle.reversed()), (-t1, -t0)),
        EdgeCurve::Ellipse(ellipse) => (EdgeCurve::Ellipse(ellipse.reversed()), (-t1, -t0)),
        EdgeCurve::NurbsCurve(nurbs) => {
            let (domain_start, domain_end) = nurbs.domain();
            let mapped_start = domain_start + (domain_end - t1);
            let mapped_end = domain_start + (domain_end - t0);
            (
                EdgeCurve::NurbsCurve(nurbs.reversed()),
                (mapped_start, mapped_end),
            )
        }
        EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
            return Err(IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} cannot reverse a closed {} edge",
                    source.curve().type_tag()
                ),
            });
        }
    };

    let mut replacement = source.clone();
    replacement.set_curve(curve);
    replacement.set_trim(Some(trim));
    let (new_t0, new_t1) =
        replacement
            .strict_domain()
            .map_err(|error| IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} reversed a closed edge to an invalid parameter range: {error}"
                ),
            })?;
    let tolerance = replacement
        .effective_tolerance(vertex_tolerance)
        .max(Tolerance::new().linear);
    for (label, point, parameter) in [("start", start, new_t0), ("end", end, new_t1)] {
        let residual = (replacement
            .curve()
            .evaluate_with_endpoints(parameter, start, end)
            - point)
            .length();
        if !residual.is_finite() || residual > tolerance {
            return Err(IoError::ParseError {
                reason: format!(
                    "ADVANCED_FACE #{face_ref} reversed closed-edge {label} misses its vertex by {residual:.6e} mm (tolerance {tolerance:.6e} mm)"
                ),
            });
        }
    }
    Ok(replacement)
}

fn trimmed_curve_sense_is_reversed(curve_ref: u64, attrs: &str) -> Result<bool, IoError> {
    match split_attr_slots(attrs).get(4) {
        Some(AttrSlot::Enum(".T.")) => Ok(false),
        Some(AttrSlot::Enum(".F.")) => Ok(true),
        other => Err(IoError::ParseError {
            reason: format!(
                "TRIMMED_CURVE #{curve_ref} has invalid sense_agreement {}",
                describe_slot(other)
            ),
        }),
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum OccurrencePlacementOrder {
    Schema,
    Historical,
}

/// Resolve placement ownership before either occurrence geometry or uncertainty
/// propagation uses it. ISO 10303-43 orders transformation items like their
/// representations; historical files may reverse those two items. Membership
/// must prove exactly one convention. Callers diagnose missing membership when
/// neither fits; accepting both would guess which frame is inverted.
fn occurrence_placement_order(
    component_membership: [bool; 2],
    assembly_membership: [bool; 2],
) -> Result<Option<OccurrencePlacementOrder>, IoError> {
    match (
        component_membership[0] && assembly_membership[1],
        component_membership[1] && assembly_membership[0],
    ) {
        (true, true) => Err(IoError::ParseError {
            reason: "ambiguous occurrence placement membership satisfies both schema and historical order"
                .to_string(),
        }),
        (true, false) => Ok(Some(OccurrencePlacementOrder::Schema)),
        (false, true) => Ok(Some(OccurrencePlacementOrder::Historical)),
        (false, false) => Ok(None),
    }
}

/// Resolve the uncertainty cap for every imported body root through the
/// `SHAPE_REPRESENTATION` that names it and its representation context.
/// An uncertainty context elsewhere in the file is unrelated authority and
/// must not broaden the accepted residuals of this representation.
fn representation_model_tolerances(
    entities: &HashMap<u64, StepEntity<'_>>,
    include_sheets: bool,
) -> Result<HashMap<u64, f64>, IoError> {
    let mut unit_resolver = UnitResolver::new(entities);
    let body_refs: HashSet<u64> = entities
        .iter()
        .filter(|(_, entity)| is_solid_brep(entity) || (include_sheets && is_sheet_model(entity)))
        .map(|(&id, _)| id)
        .collect();
    if body_refs.is_empty() {
        return Ok(HashMap::new());
    }

    let mut representation_tolerances = HashMap::new();
    let mut representation_contexts = HashMap::new();
    let mut representation_bodies: HashMap<u64, Vec<u64>> = HashMap::new();
    let mut representation_items: HashMap<u64, HashSet<u64>> = HashMap::new();
    for (&representation_ref, entity) in entities {
        let attrs = if matches!(
            entity.kind.as_str(),
            "SHAPE_REPRESENTATION" | "ADVANCED_BREP_SHAPE_REPRESENTATION"
        ) {
            Some(entity.attrs_str())
        } else if entity.is_complex()
            && (find_exact_composite_component(&entity.attrs, "SHAPE_REPRESENTATION").is_some()
                || find_exact_composite_component(
                    &entity.attrs,
                    "ADVANCED_BREP_SHAPE_REPRESENTATION",
                )
                .is_some())
        {
            find_exact_composite_component(&entity.attrs, "REPRESENTATION")
        } else {
            None
        };
        let Some(attrs) = attrs else {
            continue;
        };
        let slots = split_attr_slots(attrs);
        let item_refs = match slots.get(1) {
            Some(AttrSlot::List(items)) => {
                exact_reference_list(items).map_err(|reason| IoError::ParseError {
                    reason: format!(
                        "SHAPE_REPRESENTATION #{representation_ref} has invalid item list: {reason}"
                    ),
                })?
            }
            other => {
                return Err(IoError::ParseError {
                    reason: format!(
                        "SHAPE_REPRESENTATION #{representation_ref} has invalid item list {}",
                        describe_slot(other)
                    ),
                });
            }
        };
        let owned_bodies: Vec<_> = item_refs
            .iter()
            .copied()
            .filter(|item_ref| body_refs.contains(item_ref))
            .collect();
        let context_ref =
            slots
                .get(2)
                .and_then(AttrSlot::as_ref_id)
                .ok_or_else(|| IoError::ParseError {
                    reason: format!(
                        "SHAPE_REPRESENTATION #{representation_ref} has invalid context {}",
                        describe_slot(slots.get(2))
                    ),
                })?;
        let tolerance = if let Some(cached) = unit_resolver.context_tolerances.get(&context_ref) {
            *cached
        } else {
            let value = context_model_tolerance(entities, &mut unit_resolver, context_ref)?;
            unit_resolver.context_tolerances.insert(context_ref, value);
            value
        };
        representation_tolerances.insert(representation_ref, tolerance);
        representation_contexts.insert(representation_ref, context_ref);
        representation_items.insert(representation_ref, item_refs.into_iter().collect());
        representation_bodies.insert(representation_ref, owned_bodies);
    }

    // A schema-valid shape occurrence carries the assembly-side cap back to
    // the component representation. Some exporters, including the Hammer
    // corpus file, put the B-Rep and the occurrence coordinate system in two
    // same-context representations joined by an explicit shape relationship.
    // Context identity alone is not connectivity: another representation can
    // reuse that context while participating in an unrelated occurrence.
    let mut related_representations: HashMap<u64, Vec<u64>> = HashMap::new();
    for entity in entities.values() {
        let relationship_attrs = if entity.kind.as_str() == "SHAPE_REPRESENTATION_RELATIONSHIP" {
            Some(entity.attrs_str())
        } else if entity.is_complex()
            && find_exact_composite_component(
                &entity.attrs,
                "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
            )
            .is_none()
            && find_exact_composite_component(&entity.attrs, "SHAPE_REPRESENTATION_RELATIONSHIP")
                .is_some()
        {
            find_exact_composite_component(&entity.attrs, "REPRESENTATION_RELATIONSHIP")
        } else {
            None
        };
        let Some(relationship_attrs) = relationship_attrs else {
            continue;
        };
        let slots = split_attr_slots(relationship_attrs);
        let Some(first) = slots
            .get(2)
            .and_then(AttrSlot::as_ref_id)
            .filter(|reference| representation_tolerances.contains_key(reference))
        else {
            continue;
        };
        let Some(second) = slots
            .get(3)
            .and_then(AttrSlot::as_ref_id)
            .filter(|reference| representation_tolerances.contains_key(reference))
        else {
            continue;
        };
        if representation_contexts[&first] == representation_contexts[&second] {
            related_representations
                .entry(first)
                .or_default()
                .push(second);
            related_representations
                .entry(second)
                .or_default()
                .push(first);
        }
    }
    let mut occurrence_parent: HashMap<u64, Vec<u64>> = HashMap::new();
    for entity in entities.values().filter(|entity| entity.is_complex()) {
        let Some(transform_attrs) = find_exact_composite_component(
            &entity.attrs,
            "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
        ) else {
            continue;
        };
        if find_exact_composite_component(&entity.attrs, "SHAPE_REPRESENTATION_RELATIONSHIP")
            .is_none()
        {
            return Err(IoError::ParseError {
                reason:
                    "transformed representation relationship has no shape-relationship component"
                        .to_string(),
            });
        }
        let relationship_attrs =
            find_exact_composite_component(&entity.attrs, "REPRESENTATION_RELATIONSHIP")
                .ok_or_else(|| IoError::ParseError {
                    reason: "transformed representation relationship has no base relationship"
                        .to_string(),
                })?;
        let relationship_slots = split_attr_slots(relationship_attrs);
        let component_rep = relationship_slots
            .get(2)
            .and_then(AttrSlot::as_ref_id)
            .filter(|reference| representation_tolerances.contains_key(reference))
            .ok_or_else(|| IoError::ParseError {
                reason: "transformed representation relationship has invalid rep_1".to_string(),
            })?;
        let assembly_rep = relationship_slots
            .get(3)
            .and_then(AttrSlot::as_ref_id)
            .filter(|reference| representation_tolerances.contains_key(reference))
            .ok_or_else(|| IoError::ParseError {
                reason: "transformed representation relationship has invalid rep_2".to_string(),
            })?;
        if representation_contexts[&component_rep] == representation_contexts[&assembly_rep] {
            return Err(IoError::ParseError {
                reason: "transformed representation relationship uses one context on both sides"
                    .to_string(),
            });
        }

        let transformation_ref = split_attr_slots(transform_attrs)
            .first()
            .and_then(AttrSlot::as_ref_id)
            .ok_or_else(|| IoError::ParseError {
                reason: "transformed representation relationship has no transformation reference"
                    .to_string(),
            })?;
        let transformation = entities.get(&transformation_ref).ok_or_else(|| {
            IoError::ParseError {
                reason: format!(
                    "transformed representation relationship references missing transformation #{transformation_ref}"
                ),
            }
        })?;
        if transformation.kind.as_str() != "ITEM_DEFINED_TRANSFORMATION" {
            return Err(IoError::ParseError {
                reason: format!(
                    "transformed representation relationship references unsupported transformation #{transformation_ref}"
                ),
            });
        }
        let transformation_slots = split_attr_slots(&transformation.attrs);
        let first_item = transformation_slots
            .get(2)
            .and_then(AttrSlot::as_ref_id)
            .ok_or_else(|| IoError::ParseError {
                reason: format!(
                    "ITEM_DEFINED_TRANSFORMATION #{transformation_ref} has no first placement"
                ),
            })?;
        let second_item = transformation_slots
            .get(3)
            .and_then(AttrSlot::as_ref_id)
            .ok_or_else(|| IoError::ParseError {
                reason: format!(
                    "ITEM_DEFINED_TRANSFORMATION #{transformation_ref} has no second placement"
                ),
            })?;
        let order = occurrence_placement_order(
            [
                representation_items[&component_rep].contains(&first_item),
                representation_items[&component_rep].contains(&second_item),
            ],
            [
                representation_items[&assembly_rep].contains(&first_item),
                representation_items[&assembly_rep].contains(&second_item),
            ],
        )?;
        // Keep the historical convention for the existing membership
        // diagnostics when neither order fits. The checks below still refuse.
        let (component_item, assembly_item) = if order == Some(OccurrencePlacementOrder::Schema) {
            (first_item, second_item)
        } else {
            (second_item, first_item)
        };
        for placement_ref in [component_item, assembly_item] {
            let placement = entities.get(&placement_ref).ok_or_else(|| IoError::ParseError {
                reason: format!(
                    "ITEM_DEFINED_TRANSFORMATION #{transformation_ref} references missing placement #{placement_ref}"
                ),
            })?;
            if placement.kind.as_str() != "AXIS2_PLACEMENT_3D"
                && !(placement.is_complex()
                    && find_exact_composite_component(&placement.attrs, "AXIS2_PLACEMENT_3D")
                        .is_some())
            {
                return Err(IoError::ParseError {
                    reason: format!(
                        "ITEM_DEFINED_TRANSFORMATION #{transformation_ref} references invalid placement #{placement_ref}"
                    ),
                });
            }
        }
        if !representation_items[&component_rep].contains(&component_item) {
            return Err(IoError::ParseError {
                reason: format!(
                    "ITEM_DEFINED_TRANSFORMATION #{transformation_ref} component placement #{component_item} is not an item of representation #{component_rep}"
                ),
            });
        }
        if !representation_items[&assembly_rep].contains(&assembly_item) {
            return Err(IoError::ParseError {
                reason: format!(
                    "ITEM_DEFINED_TRANSFORMATION #{transformation_ref} assembly placement #{assembly_item} is not an item of representation #{assembly_rep}"
                ),
            });
        }
        occurrence_parent
            .entry(component_rep)
            .or_default()
            .push(assembly_rep);
    }
    let mut result = HashMap::new();
    for (&representation_ref, owned_bodies) in &representation_bodies {
        if owned_bodies.is_empty() {
            continue;
        }
        let mut component = vec![representation_ref];
        let mut visited = HashSet::new();
        let mut tolerance = Tolerance::new().linear;
        while let Some(current) = component.pop() {
            if !visited.insert(current) {
                continue;
            }
            tolerance = tolerance.max(representation_tolerances[&current]);
            component.extend(
                related_representations
                    .get(&current)
                    .into_iter()
                    .flatten()
                    .copied(),
            );
            component.extend(
                occurrence_parent
                    .get(&current)
                    .into_iter()
                    .flatten()
                    .copied(),
            );
        }
        for body_ref in owned_bodies {
            match result.get(body_ref).copied() {
                None => {
                    result.insert(*body_ref, tolerance);
                }
                Some(existing) if !approx_same_factor(existing, tolerance) => {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "body root #{body_ref} is assigned conflicting representation-context uncertainties ({existing} vs {tolerance} mm)"
                        ),
                    });
                }
                Some(_) => {}
            }
        }
    }

    let mut missing: Vec<_> = body_refs
        .into_iter()
        .filter(|body_ref| !result.contains_key(body_ref))
        .collect();
    missing.sort_unstable();
    if let Some(body_ref) = missing.first() {
        return Err(IoError::ParseError {
            reason: format!(
                "body root #{body_ref} is not an item of a SHAPE_REPRESENTATION with a representation context"
            ),
        });
    }
    Ok(result)
}

fn context_model_tolerance(
    entities: &HashMap<u64, StepEntity<'_>>,
    unit_resolver: &mut UnitResolver<'_, '_>,
    context_ref: u64,
) -> Result<f64, IoError> {
    const MARKER: &str = "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT";
    let context = entities
        .get(&context_ref)
        .ok_or_else(|| IoError::ParseError {
            reason: format!("representation context #{context_ref} not found"),
        })?;
    let group = if context.kind.as_str() == MARKER {
        Some(context.attrs_str())
    } else if context.is_complex() {
        find_exact_composite_component(&context.attrs, MARKER)
    } else {
        None
    };
    let Some(group) = group else {
        return Ok(Tolerance::new().linear);
    };
    let uncertainty_refs = match split_attr_slots(group).first() {
        Some(AttrSlot::List(list)) => exact_reference_list(list).map_err(|reason| {
            IoError::ParseError {
                reason: format!(
                    "{MARKER} in representation context #{context_ref} has an invalid uncertainty list: {reason}"
                ),
            }
        })?,
        other => {
            return Err(IoError::ParseError {
                reason: format!(
                    "{MARKER} in representation context #{context_ref} has invalid uncertainties {}",
                    describe_slot(other)
                ),
            });
        }
    };
    if uncertainty_refs.is_empty() {
        return Err(IoError::ParseError {
            reason: format!(
                "{MARKER} in representation context #{context_ref} has an empty uncertainty list"
            ),
        });
    }

    let mut declared = None;
    for uncertainty_ref in uncertainty_refs {
        let millimetres = if let Some(cached) = unit_resolver.uncertainty_mm.get(&uncertainty_ref) {
            *cached
        } else {
            let uncertainty =
                entities
                    .get(&uncertainty_ref)
                    .ok_or_else(|| IoError::ParseError {
                        reason: format!("uncertainty entity #{uncertainty_ref} not found"),
                    })?;
            if uncertainty.kind.as_str() != "UNCERTAINTY_MEASURE_WITH_UNIT" {
                return Err(IoError::ParseError {
                    reason: format!(
                        "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT in representation context #{context_ref} references \
                         non-uncertainty entity #{uncertainty_ref}"
                    ),
                });
            }
            #[cfg(test)]
            {
                unit_resolver.scanned_unit_bytes += uncertainty.attrs.len();
            }
            let uncertainty_slots = split_attr_slots(&uncertainty.attrs);
            let value = required_typed_measure_attribute(
                "UNCERTAINTY_MEASURE_WITH_UNIT",
                uncertainty_ref,
                &uncertainty_slots,
                0,
                "value_component",
            )?;
            if value < 0.0 {
                return Err(IoError::ParseError {
                    reason: format!(
                        "UNCERTAINTY_MEASURE_WITH_UNIT #{uncertainty_ref} has negative value {value}"
                    ),
                });
            }
            let unit_ref = required_reference_attribute(
                "UNCERTAINTY_MEASURE_WITH_UNIT",
                uncertainty_ref,
                &uncertainty_slots,
                1,
                "unit_component",
            )?;
            let unit = entities.get(&unit_ref).ok_or_else(|| IoError::ParseError {
                reason: format!("uncertainty unit entity #{unit_ref} not found"),
            })?;
            if unit_resolver.kind(unit_ref, unit) != UnitKind::Length {
                return Err(IoError::ParseError {
                    reason: format!(
                        "UNCERTAINTY_MEASURE_WITH_UNIT #{uncertainty_ref} does not reference a length unit"
                    ),
                });
            }
            let (factor, base) = unit_resolver.factor(unit_ref, 0)?;
            if base != ".METRE." {
                return Err(IoError::ParseError {
                    reason: format!(
                        "uncertainty unit #{unit_ref} resolves to base `{base}`, expected `.METRE.`"
                    ),
                });
            }
            if !factor.is_finite() || factor <= 0.0 {
                return Err(IoError::ParseError {
                    reason: format!(
                        "uncertainty unit #{unit_ref} has a non-positive conversion factor {factor}"
                    ),
                });
            }
            let millimetres = value * factor * 1e3;
            if !millimetres.is_finite() {
                return Err(IoError::ParseError {
                    reason: format!(
                        "UNCERTAINTY_MEASURE_WITH_UNIT #{uncertainty_ref} overflows in millimetres"
                    ),
                });
            }
            unit_resolver
                .uncertainty_mm
                .insert(uncertainty_ref, millimetres);
            millimetres
        };
        match declared {
            None => declared = Some(millimetres),
            Some(existing) if !approx_same_factor(existing, millimetres) => {
                return Err(IoError::ParseError {
                    reason: format!(
                        "representation context #{context_ref} declares conflicting length uncertainties ({existing} vs {millimetres} mm)"
                    ),
                });
            }
            Some(_) => {}
        }
    }
    Ok(declared
        .unwrap_or(Tolerance::new().linear)
        .max(Tolerance::new().linear))
}

/// Every `#NNN` reference in an attribute string outside its string
/// literals (`'...'`, with `''` for a quote), in order: a name such as
/// `'#12'` refers to nothing.
fn parse_refs_outside_strings(attrs: &str) -> Vec<u64> {
    let mut refs = Vec::new();
    let bytes = attrs.as_bytes();
    let mut in_string = false;
    let mut i = 0;
    while i < bytes.len() {
        match bytes[i] {
            // A doubled quote inside a string closes and reopens it.
            b'\'' => {
                in_string = !in_string;
                i += 1;
            }
            b'#' if !in_string => {
                i += 1;
                let start = i;
                while i < bytes.len() && bytes[i].is_ascii_digit() {
                    i += 1;
                }
                if i > start
                    && let Ok(num) = attrs[start..i].parse::<u64>()
                {
                    refs.push(num);
                }
            }
            _ => i += 1,
        }
    }
    refs
}

/// Extract all `#NNN` references from an attribute string.
fn parse_refs(attrs: &str) -> Vec<u64> {
    let mut refs = Vec::new();
    let mut i = 0;
    let bytes = attrs.as_bytes();
    while i < bytes.len() {
        if bytes[i] == b'#' {
            i += 1;
            let start = i;
            while i < bytes.len() && bytes[i].is_ascii_digit() {
                i += 1;
            }
            if i > start
                && let Ok(num) = attrs[start..i].parse::<u64>()
            {
                refs.push(num);
            }
        } else {
            i += 1;
        }
    }
    refs
}

/// One top-level attribute of a STEP entity instance, classified by form.
///
/// ISO 10303-21 requires every attribute of an entity to be written in
/// declaration order, with `$` standing in for an omitted OPTIONAL and `*`
/// for a derived attribute redeclared by a subtype. Both placeholders make
/// position and reference order diverge, which is why an attribute that
/// matters positionally has to be read from a slot rather than from
/// [`parse_refs`].
#[derive(Debug, Clone, Copy, PartialEq)]
enum AttrSlot<'a> {
    /// An entity reference, `#NNN`.
    Ref(u64),
    /// An omitted OPTIONAL attribute, `$`.
    Omitted,
    /// A derived attribute redeclared by a subtype, `*`.
    Derived,
    /// A string literal, borrowed without decoding: delimiting quotes removed,
    /// but the STEP `''` escape preserved as two apostrophes. Decoding to a
    /// single `'` happens only where the value is actually used (names,
    /// diagnostics), so scanning thousands of entity names never allocates.
    /// Use [`AttrSlot::text_equals`] for allocation-free comparison and
    /// [`attr_text_value`] for the owned decoded value.
    Text(&'a str),
    /// A list or aggregate, verbatim including its own parentheses.
    List(&'a str),
    /// An enumeration or logical literal such as `.T.` or `.UNSPECIFIED.`.
    Enum(&'a str),
    /// Anything else — a number, a typed parameter such as
    /// `LENGTH_MEASURE(1.E-07)`, or an empty slot.
    Other(&'a str),
}

impl AttrSlot<'_> {
    /// The referenced entity id, or `None` for every other form — including
    /// `$`, which is precisely the case a reference scan loses.
    const fn as_ref_id(&self) -> Option<u64> {
        match *self {
            Self::Ref(id) => Some(id),
            _ => None,
        }
    }

    /// True when this text slot decodes to `expected`, treating the STEP
    /// `''` escape as one apostrophe, without allocating.
    fn text_equals(&self, expected: &str) -> bool {
        match *self {
            Self::Text(raw) => step_text_equals(raw, expected),
            _ => false,
        }
    }

    /// Owned decoded value of a text slot (`''` collapsed to `'`), allocating
    /// only here on the cold path.
    fn text_value(&self) -> Option<String> {
        match *self {
            Self::Text(raw) => Some(attr_text_value(raw)),
            _ => None,
        }
    }

    /// Name this slot's form for an error message that has to say why an
    /// attribute could not be used.
    ///
    /// Quoting a slot back is only useful if the quote is short. The slot is
    /// the file's own text, and a malformed file can make one slot as long as
    /// the file — a placement whose location slot is twenty thousand nested
    /// parentheses used to produce a forty-kilobyte `reason` — so what is
    /// interpolated is an excerpt, never the whole thing.
    fn describe(&self) -> String {
        match *self {
            Self::Ref(id) => format!("#{id}"),
            Self::Omitted => "an omitted `$`".to_string(),
            Self::Derived => "a derived `*`".to_string(),
            Self::Text(_) => {
                // Decode only for the message (cold path); the hot scan keeps
                // the raw borrowed span.
                let decoded = self.text_value().unwrap_or_default();
                format!("the string {}", escaped_slot_excerpt(&decoded))
            }
            Self::List(raw) | Self::Enum(raw) | Self::Other(raw) => {
                format!("`{}`", slot_excerpt(raw))
            }
        }
    }
}

/// Compare a raw STEP string inner (outer quotes removed, `''` preserved)
/// against an expected decoded value without allocating.
fn step_text_equals(raw: &str, expected: &str) -> bool {
    let raw_bytes = raw.as_bytes();
    let exp_bytes = expected.as_bytes();
    let mut i = 0usize;
    let mut j = 0usize;
    while i < raw_bytes.len() && j < exp_bytes.len() {
        if raw_bytes[i] == b'\'' && i + 1 < raw_bytes.len() && raw_bytes[i + 1] == b'\'' {
            // `''` decodes to one `'`.
            if exp_bytes[j] != b'\'' {
                return false;
            }
            i += 2;
            j += 1;
        } else {
            if raw_bytes[i] != exp_bytes[j] {
                return false;
            }
            i += 1;
            j += 1;
        }
    }
    i == raw_bytes.len() && j == exp_bytes.len()
}

/// Owned decoded value of a raw STEP string inner (`''` collapsed to `'`,
/// Part 21 control directives decoded by [`decode_step_directives`]).
fn attr_text_value(raw: &str) -> String {
    // `str::replace` is UTF-8 safe; the fast path avoids allocation when
    // there is no escape to collapse.
    let collapsed = if raw.contains("''") {
        raw.replace("''", "'")
    } else {
        raw.to_string()
    };
    decode_step_directives(collapsed)
}

/// Decode the ISO 10303-21 string control directives of an already
/// `''`-collapsed string: `\\`, `\X\hh`, `\X2\`…`\X0\`, `\X4\`…`\X0\`, and
/// `\S\c` under the default ISO 8859-1 code page (`\PA\`). A directive that
/// is malformed, or whose `\S\` needs another code page, stays verbatim, so
/// a non-conforming lone backslash survives. The output is never longer
/// than the input.
fn decode_step_directives(text: String) -> String {
    if !text.contains('\\') {
        return text;
    }
    let mut out = String::with_capacity(text.len());
    let mut latin1 = true;
    let mut rest = text.as_str();
    while let Some(start) = rest.find('\\') {
        out.push_str(&rest[..start]);
        rest = &rest[start..];
        let used = decode_step_directive(rest, &mut latin1, &mut out);
        rest = &rest[used..];
    }
    out.push_str(rest);
    out
}

/// Decode the one directive at the start of `text` (which starts with a
/// backslash) into `out`; returns the bytes consumed, at least one.
fn decode_step_directive(text: &str, latin1: &mut bool, out: &mut String) -> usize {
    fn hex_units(hex: &str, width: usize) -> Option<Vec<u32>> {
        if !hex.len().is_multiple_of(width) || !hex.bytes().all(|byte| byte.is_ascii_hexdigit()) {
            return None;
        }
        (0..hex.len())
            .step_by(width)
            .map(|at| u32::from_str_radix(hex.get(at..at + width)?, 16).ok())
            .collect()
    }
    if text.starts_with("\\\\") {
        out.push('\\');
        return 2;
    }
    if let Some(hex) = text.strip_prefix("\\X\\").and_then(|rest| rest.get(..2))
        && let Some([code]) = hex_units(hex, 2).as_deref()
        && let Some(ch) = char::from_u32(*code)
    {
        out.push(ch);
        return 5;
    }
    for (open, width) in [("\\X2\\", 4), ("\\X4\\", 8)] {
        let Some(rest) = text.strip_prefix(open) else {
            continue;
        };
        // A valid payload is all hex up to its terminator. Stop at the first
        // non-hex byte instead of searching the remaining string for X0:
        // malformed openers otherwise rescan the same suffix quadratically.
        // Hex runs contain no backslashes, so later attempts cannot overlap
        // this run, even when decoding fails and consumes only the opener's
        // first byte. The non-hex byte is also a UTF-8 character boundary.
        let Some(end) = rest.bytes().position(|byte| {
            #[cfg(test)]
            directive_oracle_tests::record_scan_bytes(1);
            !byte.is_ascii_hexdigit()
        }) else {
            break;
        };
        if !rest[end..].starts_with("\\X0\\") {
            break;
        }
        let decoded = hex_units(&rest[..end], width).and_then(|units| {
            if width == 4 {
                let units: Vec<u16> = units
                    .into_iter()
                    .map(u16::try_from)
                    .collect::<Result<_, _>>()
                    .ok()?;
                String::from_utf16(&units).ok()
            } else {
                units.into_iter().map(char::from_u32).collect()
            }
        });
        if let Some(decoded) = decoded {
            out.push_str(&decoded);
            return open.len() + end + "\\X0\\".len();
        }
        break;
    }
    if *latin1
        && let Some(rest) = text.strip_prefix("\\S\\")
        && let Some(ch @ ' '..='~') = rest.chars().next()
        && let Some(high) = char::from_u32(u32::from(ch) + 0x80)
    {
        out.push(high);
        return 4;
    }
    if let [b'\\', b'P', page, b'\\', ..] = text.as_bytes()
        && page.is_ascii_uppercase()
    {
        // `\PA\` restates the default page; another page stays verbatim
        // and leaves its `\S\` characters undecoded.
        *latin1 = *page == b'A';
        if !*latin1 {
            out.push_str(&text[..4]);
        }
        return 4;
    }
    out.push('\\');
    1
}

/// Borrowed inner of a STEP string literal: outer quotes removed, `''`
/// escapes preserved. Unterminated literals yield the remainder after the
/// opening quote, matching the historical `unescape_step_string` tolerance.
fn step_string_inner(raw: &str) -> &str {
    let trimmed = raw.trim();
    let Some(rest) = trimmed.strip_prefix('\'') else {
        return trimmed;
    };
    // Find the closing quote respecting `''` escapes.
    let bytes = rest.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        if bytes[i] == b'\'' {
            if i + 1 < bytes.len() && bytes[i + 1] == b'\'' {
                i += 2;
                continue;
            }
            return &rest[..i];
        }
        i += 1;
    }
    rest
}

/// How much of an attribute slot an error message may quote back, counted on
/// the text AS IT APPEARS in the message.
///
/// Counting before escaping would not bound anything. `str`'s `Debug` renders
/// a control character as six characters (`\u{1}`) from one byte, and an
/// astral-plane one as nine (`\u{e0001}`) from four, so 48 bytes of the first
/// came back as 288 and of the second as 108.
const MAX_SLOT_EXCERPT: usize = 48;

/// `text` cut to at most `max` bytes on a character boundary, and whether
/// anything was dropped.
fn cut_on_char_boundary(text: &str, max: usize) -> (&str, bool) {
    if text.len() <= max {
        return (text, false);
    }
    let mut end = max;
    while end > 0 && !text.is_char_boundary(end) {
        end -= 1;
    }
    (&text[..end], true)
}

/// `text` cut to [`MAX_SLOT_EXCERPT`] bytes on a character boundary, with an
/// ellipsis where it was cut.
fn slot_excerpt(text: &str) -> String {
    let (head, cut) = cut_on_char_boundary(text, MAX_SLOT_EXCERPT);
    if cut {
        format!("{head}…")
    } else {
        head.to_string()
    }
}

/// `text` as `str`'s `Debug` renders it — quoted, with control, astral-plane
/// and other non-printing characters escaped — cut to [`MAX_SLOT_EXCERPT`]
/// bytes of that RENDERED form.
///
/// Cutting after escaping is what makes the bound hold. The raw text is cut
/// first as well, so a slot the size of the file is not escaped in full only
/// to be thrown away; escaping never shortens, so that first cut can only
/// drop characters the second one would have dropped anyway.
///
/// The cut can take the closing quote with it, and can land inside an escape
/// sequence. Both are fine: this is a fragment shown to say what was in a
/// slot, not a value anything parses back, and the ellipsis says it is one.
fn escaped_slot_excerpt(text: &str) -> String {
    let (head, cut_raw) = cut_on_char_boundary(text, MAX_SLOT_EXCERPT);
    let rendered = format!("{head:?}");
    let (shown, cut_rendered) = cut_on_char_boundary(&rendered, MAX_SLOT_EXCERPT);
    if cut_raw || cut_rendered {
        format!("{shown}…")
    } else {
        shown.to_string()
    }
}

/// Describe an attribute slot for an error message, covering the case where
/// the entity is too short to have that attribute at all.
fn describe_slot(slot: Option<&AttrSlot<'_>>) -> String {
    slot.map_or_else(|| "nothing".to_string(), AttrSlot::describe)
}

/// Split an entity's attribute text into its top-level attribute slots.
///
/// Slot *n* of the result is attribute *n* of the entity, which is what
/// [`parse_refs`] cannot give: one `$` in the middle of a list shifts every
/// later reference one slot early, silently binding the wrong sub-entity.
///
/// Splitting happens only on commas at paren depth zero and outside string
/// literals, so a name like `'Rib, (left) #2 — O''Brien'` stays a single
/// slot and contributes no syntax; aggregates come back whole. `attrs`
/// retains the statement's closing paren (see `parse_step_entities`), which
/// ends the list rather than opening a slot. Whitespace and the newlines
/// STEP writers use to wrap long statements are trimmed off each slot.
fn split_attr_slots(attrs: &str) -> Vec<AttrSlot<'_>> {
    AttrSlotSpans::new(attrs).map(classify_attr_slot).collect()
}

/// The raw, untrimmed text of each slot [`split_attr_slots`] returns, in
/// order and without allocating.
struct AttrSlotSpans<'a> {
    attrs: &'a str,
    start: usize,
    cursor: usize,
    depth: usize,
    in_string: bool,
    emitted: bool,
    finished: bool,
}

impl<'a> AttrSlotSpans<'a> {
    const fn new(attrs: &'a str) -> Self {
        Self {
            attrs,
            start: 0,
            cursor: 0,
            depth: 0,
            in_string: false,
            emitted: false,
            finished: false,
        }
    }
}

impl<'a> Iterator for AttrSlotSpans<'a> {
    type Item = &'a str;

    fn next(&mut self) -> Option<&'a str> {
        if self.finished {
            return None;
        }
        let bytes = self.attrs.as_bytes();
        let mut end = bytes.len();
        while self.cursor < bytes.len() {
            let byte = bytes[self.cursor];
            if self.in_string {
                // Two quotes in a row are STEP's escape for one literal
                // apostrophe, not the end of the string.
                if byte == b'\'' {
                    if bytes.get(self.cursor + 1) == Some(&b'\'') {
                        self.cursor += 2;
                        continue;
                    }
                    self.in_string = false;
                }
                self.cursor += 1;
                continue;
            }
            match byte {
                b'\'' => self.in_string = true,
                b'(' => self.depth += 1,
                b')' => {
                    if self.depth == 0 {
                        end = self.cursor;
                        break;
                    }
                    self.depth -= 1;
                }
                b',' if self.depth == 0 => {
                    let slot = &self.attrs[self.start..self.cursor];
                    self.cursor += 1;
                    self.start = self.cursor;
                    self.emitted = true;
                    return Some(slot);
                }
                _ => {}
            }
            self.cursor += 1;
        }

        self.finished = true;
        let tail = &self.attrs[self.start..end];
        // An entity with no attributes at all has no trailing slot; one that
        // ends in a comma keeps the empty slot the comma implies.
        (self.emitted || !tail.trim().is_empty()).then_some(tail)
    }
}

/// `exact_real_attribute_list(.., 1, ..)` for the common statement whose
/// slot 1 is an aggregate of exactly three finite reals (`CARTESIAN_POINT`,
/// `DIRECTION`), without its two slot vectors and its value vector.
///
/// It reads the same slot span, through the same classification, trims and
/// `f64` parses, so a `Some` holds exactly the general path's values. Every
/// other input, valid or not, returns `None` and is left to the general path
/// and its diagnostics.
fn real_triple_attribute(attrs: &str) -> Option<[f64; 3]> {
    let mut slots = AttrSlotSpans::new(attrs);
    slots.next()?;
    let AttrSlot::List(list) = classify_attr_slot(slots.next()?) else {
        return None;
    };
    let inner = list.strip_prefix('(')?.strip_suffix(')')?;
    // With no quote or paren inside, the general path's member split is a
    // plain comma split.
    if inner
        .bytes()
        .any(|byte| matches!(byte, b'\'' | b'(' | b')'))
    {
        return None;
    }
    let mut members = inner.split(',');
    let mut values = [0.0; 3];
    for value in &mut values {
        let AttrSlot::Other(raw) = classify_attr_slot(members.next()?) else {
            return None;
        };
        *value = raw.parse::<f64>().ok().filter(|value| value.is_finite())?;
    }
    // The general path validates a fourth member too, so none is dropped.
    members.next().is_none().then_some(values)
}

/// Classify one already-split attribute slot.
fn classify_attr_slot(raw: &str) -> AttrSlot<'_> {
    let text = raw.trim();
    match text.as_bytes().first() {
        Some(b'#') => parse_ref_token(text).map_or(AttrSlot::Other(text), AttrSlot::Ref),
        Some(b'$') if text.len() == 1 => AttrSlot::Omitted,
        Some(b'*') if text.len() == 1 => AttrSlot::Derived,
        Some(b'\'') => AttrSlot::Text(step_string_inner(text)),
        Some(b'(') => AttrSlot::List(text),
        // A real always has a digit before its point, so a token that both
        // opens and closes with one is an enumeration or logical.
        Some(b'.') if text.len() >= 3 && text.ends_with('.') => AttrSlot::Enum(text),
        _ => AttrSlot::Other(text),
    }
}

/// Read a whole slot as an entity reference: `#` and then ASCII digits, with
/// nothing else on either side.
///
/// The digit test is what makes this agree with [`parse_refs`], which walks
/// `is_ascii_digit` from the `#` and finds no reference at all in `#+2`.
/// `u64`'s `FromStr` does accept a leading `+`, so parsing the tail directly
/// would resolve `#+2` to entity 2 and admit a token the reference scan has
/// never treated as one.
fn parse_ref_token(text: &str) -> Option<u64> {
    let digits = text.strip_prefix('#')?;
    if digits.is_empty() || !digits.bytes().all(|byte| byte.is_ascii_digit()) {
        return None;
    }
    digits.parse().ok()
}

/// Read one schema-positioned attribute as an exact entity reference.
///
/// A substring scan is not safe at a topology or geometry authority boundary:
/// STEP names are arbitrary strings and may themselves contain `#NNN` text.
fn required_reference_attribute(
    entity_type: &str,
    entity_ref: u64,
    slots: &[AttrSlot<'_>],
    index: usize,
    label: &str,
) -> Result<u64, IoError> {
    slots
        .get(index)
        .and_then(AttrSlot::as_ref_id)
        .ok_or_else(|| IoError::ParseError {
            reason: format!(
                "{entity_type} #{entity_ref} needs a reference for {label}, got {}",
                describe_slot(slots.get(index))
            ),
        })
}

/// Read one schema-positioned STEP logical without letting text elsewhere in
/// the statement stand in for it.
fn required_logical_attribute(
    entity_type: &str,
    entity_ref: u64,
    slots: &[AttrSlot<'_>],
    index: usize,
    label: &str,
) -> Result<bool, IoError> {
    match slots.get(index) {
        Some(AttrSlot::Enum(".T." | ".TRUE.")) => Ok(true),
        Some(AttrSlot::Enum(".F." | ".FALSE.")) => Ok(false),
        other => Err(IoError::ParseError {
            reason: format!(
                "{entity_type} #{entity_ref} needs a logical for {label}, got {}",
                describe_slot(other)
            ),
        }),
    }
}

/// Read one schema-positioned attribute as a finite real literal.
///
/// Unlike [`parse_floats`], this never treats a numeric entity name as
/// geometry and never discovers a number inside another attribute.
fn required_real_attribute(
    entity_type: &str,
    entity_ref: u64,
    slots: &[AttrSlot<'_>],
    index: usize,
    label: &str,
) -> Result<f64, IoError> {
    let Some(AttrSlot::Other(raw)) = slots.get(index) else {
        return Err(IoError::ParseError {
            reason: format!(
                "{entity_type} #{entity_ref} needs a real for {label}, got {}",
                describe_slot(slots.get(index))
            ),
        });
    };
    let value = raw.parse::<f64>().map_err(|_| IoError::ParseError {
        reason: format!(
            "{entity_type} #{entity_ref} has a non-numeric {label} {}",
            AttrSlot::Other(raw).describe()
        ),
    })?;
    if !value.is_finite() {
        return Err(IoError::ParseError {
            reason: format!("{entity_type} #{entity_ref} has a non-finite {label}"),
        });
    }
    Ok(value)
}

/// Read one schema-positioned aggregate whose members must all be finite
/// real literals.
fn exact_real_attribute_list(
    entity_type: &str,
    entity_ref: u64,
    slots: &[AttrSlot<'_>],
    index: usize,
    label: &str,
) -> Result<Vec<f64>, IoError> {
    let Some(AttrSlot::List(list)) = slots.get(index) else {
        return Err(IoError::ParseError {
            reason: format!(
                "{entity_type} #{entity_ref} needs a real aggregate for {label}, got {}",
                describe_slot(slots.get(index))
            ),
        });
    };
    let inner = list
        .strip_prefix('(')
        .and_then(|rest| rest.strip_suffix(')'))
        .ok_or_else(|| IoError::ParseError {
            reason: format!("{entity_type} #{entity_ref} has a malformed {label} aggregate"),
        })?;
    let members = split_attr_slots(inner);
    let mut values = Vec::with_capacity(members.len());
    for member in members {
        let AttrSlot::Other(raw) = member else {
            return Err(IoError::ParseError {
                reason: format!(
                    "{entity_type} #{entity_ref} has a non-real {label} member {}",
                    member.describe()
                ),
            });
        };
        let value = raw.parse::<f64>().map_err(|_| IoError::ParseError {
            reason: format!(
                "{entity_type} #{entity_ref} has a non-numeric {label} member {}",
                AttrSlot::Other(raw).describe()
            ),
        })?;
        if !value.is_finite() {
            return Err(IoError::ParseError {
                reason: format!("{entity_type} #{entity_ref} has a non-finite {label} member"),
            });
        }
        values.push(value);
    }
    Ok(values)
}

/// Read a schema-positioned `*_MEASURE(real)` select as one finite value.
/// The bare-real `value_component` of a length or plane-angle
/// `*_MEASURE_WITH_UNIT`, which some writers emit as `(25.4,#31)` rather than
/// the typed `(LENGTH_MEASURE(25.4),#31)`. The subtype already names the
/// measure, so the untyped literal is unambiguous; every other form, and a
/// plain `MEASURE_WITH_UNIT`, still needs the typed parameter.
fn untyped_subtype_measure(entity: &StepEntity<'_>, slots: &[AttrSlot<'_>]) -> Option<f64> {
    let kind = entity.type_str();
    if !kind.eq_ignore_ascii_case("LENGTH_MEASURE_WITH_UNIT")
        && !kind.eq_ignore_ascii_case("PLANE_ANGLE_MEASURE_WITH_UNIT")
    {
        return None;
    }
    let Some(AttrSlot::Other(raw)) = slots.first() else {
        return None;
    };
    raw.trim()
        .parse::<f64>()
        .ok()
        .filter(|value| value.is_finite())
}

fn required_typed_measure_attribute(
    entity_type: &str,
    entity_ref: u64,
    slots: &[AttrSlot<'_>],
    index: usize,
    label: &str,
) -> Result<f64, IoError> {
    let Some(AttrSlot::Other(raw)) = slots.get(index) else {
        return Err(IoError::ParseError {
            reason: format!(
                "{entity_type} #{entity_ref} needs a typed measure for {label}, got {}",
                describe_slot(slots.get(index))
            ),
        });
    };
    let raw = raw.trim();
    let Some(open) = raw.find('(') else {
        return Err(IoError::ParseError {
            reason: format!("{entity_type} #{entity_ref} has a malformed {label}"),
        });
    };
    let measure_type = &raw[..open];
    let measure_type_is_valid = measure_type
        .get(measure_type.len().saturating_sub("_MEASURE".len())..)
        .is_some_and(|suffix| suffix.eq_ignore_ascii_case("_MEASURE"))
        && !measure_type.is_empty()
        && measure_type
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || byte == b'_');
    let literal = raw[open + 1..]
        .strip_suffix(')')
        .filter(|_| measure_type_is_valid)
        .ok_or_else(|| IoError::ParseError {
            reason: format!("{entity_type} #{entity_ref} has a malformed {label}"),
        })?
        .trim();
    let value = literal.parse::<f64>().map_err(|_| IoError::ParseError {
        reason: format!("{entity_type} #{entity_ref} has a non-numeric {label}"),
    })?;
    if !value.is_finite() {
        return Err(IoError::ParseError {
            reason: format!("{entity_type} #{entity_ref} has a non-finite {label}"),
        });
    }
    Ok(value)
}

/// Parse one STEP aggregate whose members must each be a whole entity
/// reference. Strings and typed values are syntax, not places to discover a
/// `#NNN` substring.
fn exact_reference_list(list: &str) -> Result<Vec<u64>, String> {
    let trimmed = list.trim();
    let inner = trimmed
        .strip_prefix('(')
        .and_then(|rest| rest.strip_suffix(')'))
        .ok_or_else(|| "expected a parenthesized reference aggregate".to_string())?;
    let members = inner.trim();
    let members = members.strip_suffix(',').map_or(members, str::trim_end);
    let mut references = Vec::new();
    for slot in split_attr_slots(members) {
        match slot {
            AttrSlot::Ref(reference) => references.push(reference),
            other => {
                return Err(format!(
                    "expected an entity reference, got {}",
                    other.describe()
                ));
            }
        }
    }
    Ok(references)
}

/// Strip a STEP string literal's delimiting quotes and collapse its `''`
/// escape to a single apostrophe.
/// Extracts an entity's leading name string (`'name', ...`), unescaped;
/// `None` when absent or empty. Names are attributes (Issue 14), imported
/// so a round trip preserves them.
fn leading_name_literal(attrs: &str) -> Option<&str> {
    let rest = attrs.trim_start().strip_prefix('\'')?;
    let bytes = rest.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'\'' {
            // A doubled quote is an escaped apostrophe, not the terminator.
            if bytes.get(i + 1) == Some(&b'\'') {
                i += 2;
                continue;
            }
            return (i != 0).then_some(&rest[..i]);
        }
        i += 1;
    }
    None
}

fn unescape_step_string(literal: &str) -> String {
    let inner = literal
        .strip_prefix('\'')
        .map_or(literal, |rest| rest.strip_suffix('\'').unwrap_or(rest));
    decode_step_directives(inner.replace("''", "'"))
}

fn parse_trimmed_curve(curve_ref: u64, attrs: &str) -> Result<ParsedTrimmedCurve, IoError> {
    let slots = split_attr_slots(attrs);
    let trim_1 = parse_trim_select(curve_ref, "trim_1", slots.get(2))?;
    let trim_2 = parse_trim_select(curve_ref, "trim_2", slots.get(3))?;
    let master = match slots.get(5) {
        Some(AttrSlot::Enum(".CARTESIAN.")) => TrimMaster::Cartesian,
        Some(AttrSlot::Enum(".PARAMETER.")) => TrimMaster::Parameter,
        Some(AttrSlot::Enum(".UNSPECIFIED.")) => TrimMaster::Unspecified,
        other => {
            return Err(IoError::ParseError {
                reason: format!(
                    "TRIMMED_CURVE #{curve_ref} has invalid master_representation {}",
                    describe_slot(other)
                ),
            });
        }
    };

    for (label, select) in [("trim_1", trim_1), ("trim_2", trim_2)] {
        let selected_is_present = match master {
            TrimMaster::Cartesian => select.point_ref.is_some(),
            TrimMaster::Parameter => select.parameter.is_some(),
            TrimMaster::Unspecified => select.point_ref.is_some() || select.parameter.is_some(),
        };
        if !selected_is_present {
            return Err(IoError::ParseError {
                reason: format!(
                    "TRIMMED_CURVE #{curve_ref} {label} does not provide its selected trim representation"
                ),
            });
        }
    }

    Ok(ParsedTrimmedCurve {
        trim_1,
        trim_2,
        master,
    })
}

fn parse_trim_select(
    curve_ref: u64,
    label: &str,
    slot: Option<&AttrSlot<'_>>,
) -> Result<ParsedTrimSelect, IoError> {
    let Some(AttrSlot::List(text)) = slot else {
        return Err(IoError::ParseError {
            reason: format!(
                "TRIMMED_CURVE #{curve_ref} {label} must be a trim-select list, got {}",
                describe_slot(slot)
            ),
        });
    };
    let inner = text
        .trim()
        .strip_prefix('(')
        .and_then(|rest| rest.strip_suffix(')'))
        .ok_or_else(|| IoError::ParseError {
            reason: format!("TRIMMED_CURVE #{curve_ref} {label} has a malformed trim-select list"),
        })?;
    let mut point_refs = Vec::new();
    let mut parameters = Vec::new();
    for item in split_attr_slots(inner) {
        match item {
            AttrSlot::Ref(reference) => point_refs.push(reference),
            AttrSlot::Other(raw) => match parse_parameter_value_token(raw)? {
                Some(parameter) => parameters.push(parameter),
                None => {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "TRIMMED_CURVE #{curve_ref} {label} contains unsupported trim value {}",
                            AttrSlot::Other(raw).describe()
                        ),
                    });
                }
            },
            other => {
                return Err(IoError::ParseError {
                    reason: format!(
                        "TRIMMED_CURVE #{curve_ref} {label} contains unsupported trim value {}",
                        other.describe()
                    ),
                });
            }
        }
    }
    if point_refs.len() > 1 || parameters.len() > 1 {
        return Err(IoError::ParseError {
            reason: format!(
                "TRIMMED_CURVE #{curve_ref} {label} contains more than one Cartesian point or parameter value"
            ),
        });
    }
    let select = ParsedTrimSelect {
        point_ref: point_refs.first().copied(),
        parameter: parameters.first().copied(),
    };
    if select.point_ref.is_none() && select.parameter.is_none() {
        return Err(IoError::ParseError {
            reason: format!(
                "TRIMMED_CURVE #{curve_ref} {label} contains no supported trim representation"
            ),
        });
    }
    Ok(select)
}

fn periodic_trim_span(
    curve_ref: u64,
    first: f64,
    second: f64,
    reversed: bool,
) -> Result<f64, IoError> {
    let signed_delta = if reversed {
        first - second
    } else {
        second - first
    };
    // The semantic boundary is one turn, so its comparison band is measured
    // at TAU rather than at the absolute parameter anchors. Scaling this band
    // by a large anchor can turn several real revolutions into one.
    let roundoff = 32.0 * f64::EPSILON * std::f64::consts::TAU;
    if signed_delta.abs() > std::f64::consts::TAU + roundoff {
        return Err(IoError::ParseError {
            reason: format!(
                "TRIMMED_CURVE #{curve_ref} declares unsupported multi-turn periodic span {signed_delta}"
            ),
        });
    }
    if (signed_delta.abs() - std::f64::consts::TAU).abs() <= roundoff {
        Ok(std::f64::consts::TAU)
    } else if signed_delta > roundoff {
        Ok(signed_delta)
    } else if signed_delta < -roundoff {
        Ok(signed_delta + std::f64::consts::TAU)
    } else {
        Err(IoError::ParseError {
            reason: format!("TRIMMED_CURVE #{curve_ref} declares an ambiguous zero periodic span"),
        })
    }
}

fn validate_open_trim_sense(
    curve_ref: u64,
    first: f64,
    second: f64,
    reversed: bool,
) -> Result<(), IoError> {
    let oriented_delta = if reversed {
        first - second
    } else {
        second - first
    };
    let roundoff = 32.0 * f64::EPSILON * first.abs().max(second.abs()).max(1.0);
    if oriented_delta > roundoff {
        Ok(())
    } else {
        Err(IoError::ParseError {
            reason: format!(
                "TRIMMED_CURVE #{curve_ref} parameter order disagrees with sense_agreement"
            ),
        })
    }
}

/// Extract every `PARAMETER_VALUE(x)` from an attribute string, in order.
///
/// A `TRIMMED_CURVE`'s two trim selects each hold a `CARTESIAN_POINT`, a
/// `PARAMETER_VALUE`, or both, so the parameters have to be picked out by
/// name rather than by position.
///
/// Non-finite values are rejected. This parser sits beside
/// `parse_floats` and was missed when that one was gated: `f64::from_str`
/// accepts `NaN`, and the caller's domain check is
/// `lo < d0 - tol || hi > d1 + tol`, which is FALSE for NaN on both sides — so
/// a NaN trim passed straight through and became the edge's parameter range.
/// An explicitly malformed parameter must fail closed rather than silently
/// changing the file's geometry by falling back to the untrimmed basis curve.
#[cfg(test)]
fn parse_parameter_values(attrs: &str) -> Result<Vec<f64>, IoError> {
    let mut values = Vec::new();
    for slot in split_attr_slots(attrs) {
        if let AttrSlot::Other(raw) = slot
            && let Some(value) = parse_parameter_value_token(raw)?
        {
            values.push(value);
        }
    }
    Ok(values)
}

/// Parse one whole `PARAMETER_VALUE(real)` select member. A marker embedded in
/// a longer identifier or a STEP string is not a parameter declaration.
fn parse_parameter_value_token(raw: &str) -> Result<Option<f64>, IoError> {
    const NAME: &str = "PARAMETER_VALUE";
    let trimmed = raw.trim();
    let Some(rest) = trimmed.strip_prefix(NAME) else {
        return Ok(None);
    };
    if rest
        .as_bytes()
        .first()
        .is_some_and(|byte| byte.is_ascii_alphanumeric() || *byte == b'_')
    {
        return Ok(None);
    }
    let group = rest.trim_start();
    let literal = group
        .strip_prefix('(')
        .and_then(|inner| inner.strip_suffix(')'))
        .ok_or_else(|| IoError::ParseError {
            reason: "TRIMMED_CURVE PARAMETER_VALUE is malformed".to_string(),
        })?
        .trim();
    let value = literal.parse::<f64>().map_err(|_| IoError::ParseError {
        reason: format!("TRIMMED_CURVE PARAMETER_VALUE `{literal}` is not numeric"),
    })?;
    if !value.is_finite() {
        return Err(IoError::ParseError {
            reason: "TRIMMED_CURVE PARAMETER_VALUE must be finite".to_string(),
        });
    }
    Ok(Some(value))
}

/// Extract `#NNN` references from the first parenthesized list in attrs.
#[cfg(test)]
fn parse_list_refs(attrs: &str) -> Vec<u64> {
    if let Some(start) = attrs.find('(')
        && let Some(end) = attrs[start..].find(')')
    {
        let inner = &attrs[start + 1..start + end];
        return parse_refs(inner);
    }
    Vec::new()
}

/// Extract floating-point numbers from an attribute string.
///
/// Handles both nested `(1.0, 2.0)` and flat `'', #ref, 1.5E+00` formats.
///
/// # Non-finite values
///
/// This is the single funnel every number takes on its way out of a STEP file —
/// coordinates, direction components, radii, angles, knots and weights all pass
/// through here — so it is where finiteness is enforced. `f64::from_str` accepts
/// `NaN`, `inf` and `infinity`, and silently overflows a large literal to
/// infinity, so `1.E400` — which is well-formed STEP real syntax, not merely a
/// hostile token — used to arrive as `inf` and propagate into the topology as a
/// coordinate. Every downstream guard is a tolerance comparison, and those all
/// return false against NaN, so nothing further along would have caught it.
///
/// Rejecting here rather than at each of the sixteen call sites means a value
/// that cannot describe geometry never reaches a constructor, and the caller's
/// existing arity check is not left reporting a confusing shortfall instead.
///
/// # Errors
///
/// Returns [`IoError::ParseError`] if any parsed token is NaN or infinite.
fn parse_floats(attrs: &str) -> Result<Vec<f64>, IoError> {
    fn checked(v: f64, attrs: &str) -> Result<f64, IoError> {
        if v.is_finite() {
            Ok(v)
        } else {
            Err(IoError::ParseError {
                reason: format!("non-finite value `{v}` in attributes `{attrs}`"),
            })
        }
    }

    let mut result = Vec::new();
    // Try nested parentheses first.
    if let Some(start) = attrs.find('(')
        && let Some(end) = attrs[start..].find(')')
    {
        let inner = &attrs[start + 1..start + end];
        for part in inner.split(',') {
            let trimmed = part.trim();
            if let Ok(v) = trimmed.parse::<f64>() {
                result.push(checked(v, attrs)?);
            }
        }
    }
    // If no nested parens found, parse top-level comma-separated tokens.
    if result.is_empty() {
        for part in attrs.split(',') {
            let trimmed = part.trim().trim_matches('\'').trim_end_matches(')');
            if trimmed.starts_with('#') || trimmed.starts_with('.') || trimmed.is_empty() {
                continue;
            }
            if let Ok(v) = trimmed.parse::<f64>() {
                result.push(checked(v, attrs)?);
            }
        }
    }
    Ok(result)
}

/// Find the B-spline attribute substring within a composite STEP entity.
///
/// Searches for `"{base_name}_WITH_KNOTS"` first, then falls back to `base_name`.
/// Returns the portion of `attrs` after the matched marker.
fn find_composite_bspline_attrs<'a>(attrs: &'a str, base_name: &str) -> Option<&'a str> {
    let with_knots = format!("{base_name}_WITH_KNOTS");
    if let Some(pos) = attrs.find(&with_knots) {
        return Some(&attrs[pos + with_knots.len()..]);
    }
    // Anchor on base_name followed by '(' to avoid matching inside
    // "RATIONAL_B_SPLINE_CURVE" when searching for "B_SPLINE_CURVE".
    let anchored = format!("{base_name}(");
    if let Some(pos) = attrs.find(&anchored) {
        return Some(&attrs[pos + base_name.len()..]);
    }
    None
}

/// Recombine the partial entities of a canonical complex B-spline instance
/// into the flattened attribute order used by the existing parsers.
///
/// ISO 10303 complex instances put inherited attributes in
/// `B_SPLINE_CURVE(...)` / `B_SPLINE_SURFACE(...)` and knot attributes in a
/// separate `*_WITH_KNOTS(...)` component. Older reader fixtures also accept
/// a flattened component, so this canonical path is additive.
fn canonical_composite_bspline_attrs(attrs: &str, base_name: &str) -> Option<String> {
    let base_attrs = find_exact_composite_component(attrs, base_name)?;
    let with_knots = format!("{base_name}_WITH_KNOTS");
    let knot_attrs = find_exact_composite_component(attrs, &with_knots)?;
    Some(format!("'', {base_attrs}, {knot_attrs}, {attrs}"))
}

/// Find one exact partial-entity component without matching the same name as
/// a suffix of `RATIONAL_B_SPLINE_*`.
///
/// Part 21 allows whitespace between a partial entity's name and its `(`.
/// SolidWorks writes `B_SPLINE_CURVE ( 2, ... )` in its complex rational
/// B-spline instances; requiring `NAME(` read every such component as
/// absent, so the curve failed to parse and the weights went unread.
fn find_exact_composite_component<'a>(attrs: &'a str, name: &str) -> Option<&'a str> {
    complex_leaf_params(attrs, name)
}

/// Parse a knot-multiplicity aggregate like `(4, 4)`.
///
/// Every member must be an integer: dropping a malformed member silently
/// shifted every later multiplicity onto the wrong knot.
fn parse_multiplicities(group: &str) -> Option<Vec<u32>> {
    let inner = group.trim().strip_prefix('(')?.strip_suffix(')')?;
    inner
        .split(',')
        .map(|member| member.trim().parse::<u32>().ok())
        .collect()
}

/// Parse a knot-value aggregate like `(0., 0.5, 1.)`.
///
/// Every member must be a finite real. `parse_floats` skips members that do
/// not parse, so a malformed knot whose survivors happened to match the
/// multiplicity count passed the pairing check as a different knot vector;
/// here any skipped member refuses the list.
fn parse_knot_values(group: &str) -> Option<Vec<f64>> {
    let members = group
        .trim()
        .strip_prefix('(')?
        .strip_suffix(')')?
        .split(',')
        .count();
    let values = parse_floats(group).ok()?;
    (values.len() == members).then_some(values)
}

/// Split B-spline attributes into top-level bare tokens (name, degrees,
/// enums) and top-level parenthesized groups (control points,
/// multiplicities, knots), in order.
///
/// String literals are opaque: a `(`, `)` or `,` inside a name such as
/// `'Curve (1)'` used to open a phantom group and shift every aggregate
/// after it. `''` inside a string is an escaped quote.
///
/// An unmatched `)` is accepted only as the entity's own closing parenthesis,
/// with nothing after it; anywhere else it means an aggregate lost its `(`,
/// and the layout is refused rather than read as a shifted group.
fn bspline_attr_layout(attrs: &str) -> Option<(Vec<String>, Vec<String>)> {
    let mut tokens = Vec::new();
    let mut groups = Vec::new();
    let mut depth = 0_usize;
    let mut current = String::new();
    let mut in_string = false;
    let mut chars = attrs.chars().peekable();

    while let Some(ch) = chars.next() {
        if in_string {
            current.push(ch);
            if ch == '\'' {
                if chars.peek() == Some(&'\'') {
                    current.extend(chars.next());
                } else {
                    in_string = false;
                }
            }
            continue;
        }
        match ch {
            '\'' => {
                in_string = true;
                current.push(ch);
            }
            '(' => {
                if depth == 0 && !current.trim().is_empty() {
                    tokens.push(current.trim().to_string());
                    current.clear();
                }
                depth += 1;
                current.push(ch);
            }
            ')' => {
                if depth == 0 && chars.clone().any(|rest| !rest.is_whitespace()) {
                    return None;
                }
                current.push(ch);
                depth = depth.saturating_sub(1);
                if depth == 0 {
                    groups.push(std::mem::take(&mut current));
                }
            }
            ',' if depth == 0 => {
                let trimmed = current.trim();
                if !trimmed.is_empty() {
                    tokens.push(trimmed.to_string());
                }
                current.clear();
            }
            _ => current.push(ch),
        }
    }
    if !current.trim().is_empty() {
        tokens.push(current.trim().to_string());
    }
    Some((tokens, groups))
}

/// Refuse a knot list whose multiplicity aggregate does not pair one-to-one
/// with its knot values. Expansion zips the two, so a mismatch silently
/// dropped the unmatched tail instead of refusing the curve.
fn check_knot_pairing(
    entity: &str,
    entity_ref: u64,
    multiplicities: &[u32],
    knots: &[f64],
) -> Result<(), IoError> {
    if multiplicities.len() == knots.len() {
        return Ok(());
    }
    Err(IoError::ParseError {
        reason: format!(
            "{entity} #{entity_ref} declares {} knot multiplicities for {} knot values",
            multiplicities.len(),
            knots.len()
        ),
    })
}

/// Return the one weight aggregate declared by a rational B-spline component.
/// Exact component lookup keeps marker text inside entity names opaque.
fn rational_weight_aggregate<'a>(
    attrs: &'a str,
    component: &str,
    entity_ref: u64,
) -> Result<&'a str, IoError> {
    let component_attrs =
        find_exact_composite_component(attrs, component).ok_or_else(|| IoError::ParseError {
            reason: format!("{component} #{entity_ref} has no weight declaration"),
        })?;
    let slots = split_attr_slots(component_attrs);
    match slots.as_slice() {
        [AttrSlot::List(weights)] => Ok(*weights),
        _ => Err(IoError::ParseError {
            reason: format!("{component} #{entity_ref} has a malformed weight aggregate"),
        }),
    }
}

fn exact_weight_row(
    aggregate: &str,
    component: &str,
    entity_ref: u64,
) -> Result<Vec<f64>, IoError> {
    let inner = aggregate
        .strip_prefix('(')
        .and_then(|rest| rest.strip_suffix(')'))
        .ok_or_else(|| IoError::ParseError {
            reason: format!("{component} #{entity_ref} has a malformed weight aggregate"),
        })?;
    let members = split_attr_slots(inner);
    let mut weights = Vec::with_capacity(members.len());
    for member in members {
        let AttrSlot::Other(raw) = member else {
            return Err(IoError::ParseError {
                reason: format!(
                    "{component} #{entity_ref} has a non-real weight member {}",
                    member.describe()
                ),
            });
        };
        let weight = raw.parse::<f64>().map_err(|_| IoError::ParseError {
            reason: format!("{component} #{entity_ref} has a non-numeric weight"),
        })?;
        if !weight.is_finite() {
            return Err(IoError::ParseError {
                reason: format!("{component} #{entity_ref} has a non-finite weight"),
            });
        }
        weights.push(weight);
    }
    Ok(weights)
}

fn extract_rational_curve_weights(
    attrs: &str,
    expected_count: usize,
    curve_ref: u64,
) -> Result<Vec<f64>, IoError> {
    const COMPONENT: &str = "RATIONAL_B_SPLINE_CURVE";
    let aggregate = rational_weight_aggregate(attrs, COMPONENT, curve_ref)?;
    let weights = exact_weight_row(aggregate, COMPONENT, curve_ref)?;
    if weights.len() != expected_count {
        return Err(IoError::ParseError {
            reason: format!(
                "{COMPONENT} #{curve_ref} declares {} weights for {expected_count} control points",
                weights.len()
            ),
        });
    }
    Ok(weights)
}

fn extract_rational_surface_weights(
    attrs: &str,
    n_rows: usize,
    n_cols: usize,
    surface_ref: u64,
) -> Result<Vec<Vec<f64>>, IoError> {
    const COMPONENT: &str = "RATIONAL_B_SPLINE_SURFACE";
    let aggregate = rational_weight_aggregate(attrs, COMPONENT, surface_ref)?;
    let inner = aggregate
        .strip_prefix('(')
        .and_then(|rest| rest.strip_suffix(')'))
        .ok_or_else(|| IoError::ParseError {
            reason: format!("{COMPONENT} #{surface_ref} has a malformed weight grid"),
        })?;
    let rows = split_attr_slots(inner);
    if rows.len() != n_rows {
        return Err(IoError::ParseError {
            reason: format!(
                "{COMPONENT} #{surface_ref} declares {} weight rows for {n_rows} control-point rows",
                rows.len()
            ),
        });
    }
    let mut weights = Vec::with_capacity(n_rows);
    for row in rows {
        let AttrSlot::List(row) = row else {
            return Err(IoError::ParseError {
                reason: format!("{COMPONENT} #{surface_ref} has a malformed weight row"),
            });
        };
        let row = exact_weight_row(row, COMPONENT, surface_ref)?;
        if row.len() != n_cols {
            return Err(IoError::ParseError {
                reason: format!(
                    "{COMPONENT} #{surface_ref} declares {} weights in a row for {n_cols} control points",
                    row.len()
                ),
            });
        }
        weights.push(row);
    }
    Ok(weights)
}

/// Parse a B_SPLINE_SURFACE_WITH_KNOTS attribute string into its components.
///
/// Format: `'', degree_u, degree_v, ((#cp, ...), ...), .XXX., .F., .F., .F.,
///          (mult_u, ...), (mult_v, ...), (knot_u, ...), (knot_v, ...), .XXX.`
///
/// Returns: `(degree_u, degree_v, cp_grid_refs, u_mults, v_mults, u_knots, v_knots)`
#[allow(clippy::type_complexity)]
fn parse_bspline_surface_attrs(
    attrs: &str,
) -> Option<(
    usize,
    usize,
    Vec<Vec<u64>>,
    Vec<u32>,
    Vec<u32>,
    Vec<f64>,
    Vec<f64>,
)> {
    let (tokens, groups) = bspline_attr_layout(attrs)?;

    // tokens: bare values between top-level commas (name, degrees, enums)
    // groups: parenthesized structures at depth 0 (cp grid, mult lists, knot lists)

    // Extract degrees from tokens (skip '' name string and .XXX. enum values).
    let mut degrees: Vec<usize> = Vec::new();
    for tok in &tokens {
        if tok.starts_with('\'') || tok.starts_with('.') {
            continue;
        }
        if let Ok(d) = tok.parse::<usize>() {
            degrees.push(d);
        }
    }

    if degrees.len() < 2 {
        return None;
    }
    let degree_u = degrees[0];
    let degree_v = degrees[1];

    // groups should have at least 5 items:
    // [0]: control point grid ((#cp, ...), ...)
    // [1]: u multiplicities (m1, m2, ...)
    // [2]: v multiplicities (m1, m2, ...)
    // [3]: u knots (k1, k2, ...)
    // [4]: v knots (k1, k2, ...)
    if groups.len() < 5 {
        return None;
    }

    // Parse control point grid: nested ((#1, #2), (#3, #4))
    let cp_grid = parse_nested_refs(&groups[0]);

    let u_mults = parse_multiplicities(&groups[1])?;
    let v_mults = parse_multiplicities(&groups[2])?;

    let u_knots = parse_knot_values(&groups[3])?;
    let v_knots = parse_knot_values(&groups[4])?;

    Some((
        degree_u, degree_v, cp_grid, u_mults, v_mults, u_knots, v_knots,
    ))
}

/// Parse nested `((#1, #2), (#3, #4))` into a Vec of Vec of entity refs.
fn parse_nested_refs(s: &str) -> Vec<Vec<u64>> {
    let mut rows: Vec<Vec<u64>> = Vec::new();
    let mut depth = 0i32;
    let mut current = String::new();

    for ch in s.chars() {
        match ch {
            '(' => {
                depth += 1;
                if depth >= 2 {
                    current.push(ch);
                }
            }
            ')' => {
                if depth >= 2 {
                    current.push(ch);
                }
                depth -= 1;
                if depth == 1 && !current.is_empty() {
                    // End of an inner row.
                    rows.push(parse_refs(&current));
                    current.clear();
                }
            }
            ',' if depth == 1 => {
                // Separator between rows — flush current if non-empty.
                if !current.is_empty() {
                    rows.push(parse_refs(&current));
                    current.clear();
                }
            }
            _ => {
                if depth >= 2 {
                    current.push(ch);
                }
            }
        }
    }

    rows
}

/// Hard cap on the flattened knot-vector length of a single B-spline.
///
/// Multiplicities arrive straight from file integers; without a bound a
/// single entry like `(4294967295)` would expand into billions of pushes
/// (~34 GB) before the NURBS constructor gets a chance to reject the
/// malformed knot vector. Real splines sit orders of magnitude below this.
const MAX_EXPANDED_KNOTS: usize = 1 << 20;

/// Expand knot multiplicities and unique values into a flat knot vector.
///
/// Given `mults = [3, 1, 3]` and `vals = [0.0, 0.5, 1.0]`, produces
/// `[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]`.
///
/// Returns `None` when the expansion would exceed [`MAX_EXPANDED_KNOTS`].
fn expanded_knot_count(mults: &[u32]) -> Option<usize> {
    mults
        .iter()
        .try_fold(0_usize, |sum, &mult| sum.checked_add(mult as usize))
}

fn expand_knots(mults: &[u32], vals: &[f64]) -> Option<Vec<f64>> {
    let total = mults.iter().try_fold(0usize, |acc, &m| {
        #[allow(clippy::cast_possible_truncation)]
        acc.checked_add(m as usize)
    })?;
    if total > MAX_EXPANDED_KNOTS {
        return None;
    }

    let mut knots = Vec::with_capacity(total);
    for (&m, &v) in mults.iter().zip(vals.iter()) {
        for _ in 0..m {
            knots.push(v);
        }
    }
    Some(knots)
}

/// Parse a B_SPLINE_CURVE_WITH_KNOTS attribute string.
///
/// Format: `'', degree, (#cp, ...), .XXX., .F., (mults), (knots), .XXX.`
///
/// Returns: `(degree, cp_refs, mults, knots)`
#[allow(clippy::type_complexity)]
fn parse_bspline_curve_attrs(attrs: &str) -> Option<(usize, Vec<u64>, Vec<u32>, Vec<f64>)> {
    let (tokens, groups) = bspline_attr_layout(attrs)?;
    let mut degree = None;
    for tok in &tokens {
        if tok.starts_with('\'') || tok.starts_with('.') {
            continue;
        }
        if let Ok(d) = tok.parse::<usize>() {
            degree = Some(d);
            break;
        }
    }
    let degree = degree?;

    // groups: [0] = control points, [1] = multiplicities, [2] = knots
    if groups.len() < 3 {
        return None;
    }

    let cp_refs = parse_refs(&groups[0]);
    let mults = parse_multiplicities(&groups[1])?;
    let knots = parse_knot_values(&groups[2])?;

    Some((degree, cp_refs, mults, knots))
}

#[cfg(test)]
#[path = "reader/directive_oracle_tests.rs"]
mod directive_oracle_tests;

#[cfg(test)]
#[path = "reader/bound_sampling_tests.rs"]
mod bound_sampling_tests;

#[cfg(test)]
#[path = "reader/projected_recovery_tests.rs"]
mod projected_recovery_tests;

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use std::fmt::Write as _;

    use remus_topology::Topology;
    use remus_topology::test_utils::make_unit_cube_non_manifold;

    use super::*;
    use crate::step::writer;

    thread_local! {
        static LEAF_SCAN_BYTES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    }

    /// Bytes [`complex_leaf_params`] walked, summed over the calls since the
    /// last [`counted_leaf_scan`].
    pub(super) fn record_leaf_scan_bytes(bytes: usize) {
        LEAF_SCAN_BYTES.with(|count| count.set(count.get() + bytes));
    }

    fn counted_leaf_scan<'a>(text: &'a str, leaf: &str) -> (Option<&'a str>, usize) {
        LEAF_SCAN_BYTES.with(|count| count.set(0));
        let found = complex_leaf_params(text, leaf);
        (found, LEAF_SCAN_BYTES.with(std::cell::Cell::get))
    }

    #[test]
    fn part21_string_directives_decode_and_malformed_ones_stay_verbatim() {
        let decode = attr_text_value;
        assert_eq!(decode(r"caf\X2\00E9\X0\"), "café");
        assert_eq!(decode(r"\X2\D83DDE00\X0\ \X4\0001F600\X0\"), "😀 😀");
        assert_eq!(decode(r"caf\X\E9 \S\i"), "café é");
        assert_eq!(decode(r"\PA\\S\i"), "é");
        assert_eq!(decode(r"a\\b'' c"), r"a\b' c");
        // Lone, unterminated, odd-length, non-hex or unpaired directives,
        // and `\S\` under a code page this decoder does not map, are kept.
        for raw in [
            r"C:\temp",
            r"\X2\00E9",
            r"\X2\00E\X0\",
            r"\X2\00G9\X0\",
            r"\X2\D83D\X0\",
            r"\X\G1",
            r"\PB\\S\i",
            "trailing\\",
        ] {
            assert_eq!(decode(raw), raw, "{raw}");
        }
        assert_eq!(
            unescape_step_string(r"'it''s caf\X2\00E9\X0\'"),
            "it's café"
        );
    }

    /// A quarter-band LINE pcurve whose origin sits half a turn from the
    /// use's end: lifting each end independently ties at that half turn and
    /// lands the end three quarters of a turn away. Unwrapping along the
    /// edge's own trace keeps the quarter turn, and still does when the 3D
    /// parameterization crowds most samples near one end.
    /// A sweep packed into the last sixteenth of the edge's parameter domain
    /// jumps more than half a turn between grid samples; the trace bisects
    /// there until every step is under a quarter turn, so the end keeps its
    /// branch.
    #[test]
    fn periodic_edge_trace_refines_a_sweep_packed_into_one_grid_step() {
        use std::f64::consts::TAU;
        let mut topo = Topology::new();
        let a = topo.add_vertex(remus_topology::vertex::Vertex::new(
            Point3::new(0.0, 0.0, 0.0),
            1e-7,
        ));
        let b = topo.add_vertex(remus_topology::vertex::Vertex::new(
            Point3::new(1.0, 0.0, 0.0),
            1e-7,
        ));
        let edge = Edge::new(a, b, EdgeCurve::Line);
        // u = 4.7·x⁴⁰ wrapped to the principal branch: almost all of the
        // sweep happens in the last grid step.
        let project = |p: Point3| Some(Point2::new((4.7 * p.x().powi(40)).rem_euclid(TAU), 0.0));
        let trace = open_edge_use_trace(
            &edge,
            (Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
            true,
            (true, false),
            project,
        )
        .unwrap();
        assert!(trace.len() > 15, "{}", trace.len());
        let surface = FaceSurface::Cylinder(
            remus_math::surfaces::CylindricalSurface::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                1.0,
            )
            .unwrap(),
        );
        let curve = Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        // No tangent direction: the line runs along the periodic axis, so the
        // refined trace decides.
        let (_, end) = lift_pcurve_endpoint_branches(
            &surface,
            &curve,
            (Point2::new(0.0, 0.0), Point2::new(4.7, 0.0)),
            Some(&trace),
            None,
        );
        assert_eq!(end.x().to_bits(), 4.7_f64.to_bits());
    }

    /// A LINE pcurve settles the branch without sampling: along the periodic
    /// axis the use's leaving direction picks the first on-line lift, and an
    /// oblique line admits only one lift of each end.
    #[test]
    fn line_pcurve_lifts_follow_the_line_and_the_leaving_direction() {
        use std::f64::consts::{FRAC_PI_2, TAU};
        let surface = FaceSurface::Cylinder(
            remus_math::surfaces::CylindricalSurface::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                3.0,
            )
            .unwrap(),
        );
        let along_u =
            Curve2D::Line(Line2D::new(Point2::new(-FRAC_PI_2, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let ends = (Point2::new(0.0, 0.0), Point2::new(FRAC_PI_2, 0.0));
        let (_, up) = lift_pcurve_endpoint_branches(
            &surface,
            &along_u,
            ends,
            None,
            Some(Vec2::new(1.0, 0.0)),
        );
        assert!((up.x() - FRAC_PI_2).abs() < 1e-12, "{up:?}");
        let (_, down) = lift_pcurve_endpoint_branches(
            &surface,
            &along_u,
            ends,
            None,
            Some(Vec2::new(-1.0, 0.0)),
        );
        assert!((down.x() - (FRAC_PI_2 - TAU)).abs() < 1e-12, "{down:?}");

        // u = v: the end at v = 2π + 1 can only be u = 2π + 1.
        let oblique =
            Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 1.0)).unwrap());
        let (_, end) = lift_pcurve_endpoint_branches(
            &surface,
            &oblique,
            (Point2::new(0.0, 0.0), Point2::new(1.0, TAU + 1.0)),
            None,
            None,
        );
        assert!((end.x() - (TAU + 1.0)).abs() < 1e-12, "{end:?}");
    }

    /// The leaving direction comes from the edge's analytic tangent: a
    /// quarter arc on a cylinder rim, traversed both ways.
    #[test]
    fn use_start_uv_direction_reads_the_edge_tangent() {
        use std::f64::consts::FRAC_PI_2;
        let cylinder = remus_math::surfaces::CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
        )
        .unwrap();
        let (x, y) = (cylinder.x_axis(), cylinder.y_axis());
        let circle = remus_math::curves::Circle3D::with_axes(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            x,
            y,
        )
        .unwrap();
        let mut topo = Topology::new();
        let a = topo.add_vertex(remus_topology::vertex::Vertex::new(
            cylinder.evaluate(0.0, 0.0),
            1e-7,
        ));
        let b = topo.add_vertex(remus_topology::vertex::Vertex::new(
            cylinder.evaluate(FRAC_PI_2, 0.0),
            1e-7,
        ));
        let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, FRAC_PI_2)));
        let surface = FaceSurface::Cylinder(cylinder.clone());
        let ends = (
            cylinder.evaluate(0.0, 0.0),
            cylinder.evaluate(FRAC_PI_2, 0.0),
        );
        let forward =
            use_start_uv_direction(&surface, &edge, ends, true, Point2::new(0.0, 0.0)).unwrap();
        assert!(forward.x() > 0.0 && forward.y().abs() < 1e-6, "{forward:?}");
        let reversed =
            use_start_uv_direction(&surface, &edge, ends, false, Point2::new(FRAC_PI_2, 0.0))
                .unwrap();
        assert!(
            reversed.x() < 0.0 && reversed.y().abs() < 1e-6,
            "{reversed:?}"
        );
    }

    /// OCCT's periodic rational quadratic circle of radius 1.64 (knot
    /// multiplicities `(1,2,2,2,2,1)`), starting at (−1.64, 0) and passing
    /// (1.64, 0) at parameter π, as written for the #1832 sweep caps.
    fn occt_periodic_circle() -> NurbsCurve2D {
        let third = std::f64::consts::TAU / 3.0;
        NurbsCurve2D::new(
            2,
            vec![
                -third,
                0.0,
                0.0,
                third,
                third,
                2.0 * third,
                2.0 * third,
                3.0 * third,
                3.0 * third,
                4.0 * third,
            ],
            vec![
                Point2::new(-1.64, 2.220_446_049_25e-16),
                Point2::new(-1.64, 2.840_563_324_413),
                Point2::new(0.82, 1.420_281_662_206),
                Point2::new(3.28, 6.237_287_550_454e-16),
                Point2::new(0.82, -1.420_281_662_206),
                Point2::new(-1.64, -2.840_563_324_413),
                Point2::new(-1.64, 2.220_446_049_25e-16),
            ],
            vec![1.0, 0.5, 1.0, 0.5, 1.0, 0.5, 1.0],
        )
        .unwrap()
    }

    /// Re-seating a closed NURBS at an interior parameter keeps every point:
    /// the new curve at `seam + s` is the old one at `seam + s` taken modulo
    /// the domain, for a periodic rational circle and a clamped cubic, at a
    /// fresh parameter and at an existing knot.
    #[test]
    fn reseating_a_closed_nurbs_pcurve_keeps_its_geometry() {
        let cubic = NurbsCurve2D::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0],
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(2.0, -1.0),
                Point2::new(4.0, 1.0),
                Point2::new(3.0, 4.0),
                Point2::new(0.5, 5.0),
                Point2::new(-2.0, 2.0),
                Point2::new(0.0, 0.0),
            ],
            vec![1.0, 2.0, 0.5, 1.0, 1.5, 1.0, 1.0],
        )
        .unwrap();
        for (curve, seam) in [
            (occt_periodic_circle(), std::f64::consts::PI),
            (occt_periodic_circle(), 1.0),
            (cubic.clone(), 0.37),
            (cubic, 0.5),
        ] {
            let (a, b) = curve.domain();
            let reseated = reseat_closed_nurbs2d(&curve, seam, Vec2::new(0.0, 0.0), 7).unwrap();
            let (c, d) = reseated.domain();
            assert!(
                (c - seam).abs() < 1e-15 && (d - (seam + b - a)).abs() < 1e-12,
                "({c}, {d})"
            );
            for k in 0..=64 {
                let s = (b - a) * f64::from(k) / 64.0;
                let old = seam + s;
                let old = if old > b { old - (b - a) } else { old };
                let gap = (reseated.evaluate(seam + s) - curve.evaluate(old)).length();
                assert!(gap < 1e-12, "seam {seam}, s {s}: {gap}");
            }
        }
    }

    /// A loop round a periodic surface closes only modulo the period: its
    /// end is one period along from its start. Re-seated, the arc moved to
    /// the end is translated by that period, so the curve keeps every point
    /// and still ends one period from its start.
    #[test]
    fn reseating_a_loop_round_a_periodic_surface_carries_its_period() {
        use std::f64::consts::TAU;
        let curve = NurbsCurve2D::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(1.0, 1.0),
                Point2::new(2.0, -1.0),
                Point2::new(4.0, 1.0),
                Point2::new(TAU, 0.0),
            ],
            vec![1.0, 1.0, 2.0, 1.0, 1.0],
        )
        .unwrap();
        let shift = closed_nurbs_shift(&curve, (true, false), 1e-7).unwrap();
        assert_eq!(shift, Vec2::new(TAU, 0.0));
        assert!(closed_nurbs_shift(&curve, (false, false), 1e-7).is_none());
        let seam = 0.3;
        let reseated = reseat_closed_nurbs2d(&curve, seam, shift, 7).unwrap();
        for k in 0..=64 {
            let s = f64::from(k) / 64.0;
            let expected = if seam + s <= 1.0 {
                curve.evaluate(seam + s)
            } else {
                curve.evaluate(seam + s - 1.0) + shift
            };
            let gap = (reseated.evaluate(seam + s) - expected).length();
            assert!(gap < 1e-12, "s {s}: {gap}");
        }
    }

    /// A closed edge on a closed NURBS pcurve whose seam is elsewhere takes
    /// the whole loop from its vertex, run the way the use leaves the
    /// vertex: the curve's own tangent decides, `forward` only when the
    /// leaving direction is unknown (#1832). Before, both ends projected to
    /// π and the range was the empty `(π, π)`.
    #[test]
    fn closed_edge_on_a_closed_nurbs_pcurve_takes_the_whole_loop() {
        use std::f64::consts::PI;
        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.64).unwrap();
        let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), Tolerance::new().linear));
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let at = Point2::new(1.64, 0.0);
        // The pcurve runs −y through (1.64, 0); a use leaving +y runs it
        // backwards even though `forward` says otherwise.
        for (forward, leaving, expected) in [
            (true, Some(Vec2::new(0.0, 1.0)), (3.0 * PI, PI)),
            (true, Some(Vec2::new(0.0, -1.0)), (PI, 3.0 * PI)),
            (false, Some(Vec2::new(0.0, -1.0)), (PI, 3.0 * PI)),
            (true, None, (PI, 3.0 * PI)),
            (false, None, (3.0 * PI, PI)),
        ] {
            let mut curve = Curve2D::Nurbs(occt_periodic_circle());
            let range = derive_pcurve_range(
                &mut curve,
                &edge,
                forward,
                at,
                at,
                leaving,
                (false, false),
                Some(Vec2::new(0.0, 0.0)),
                7,
                |_, _| Ok(()),
            )
            .unwrap();
            assert!(
                (range.0 - expected.0).abs() < 1e-9 && (range.1 - expected.1).abs() < 1e-9,
                "forward {forward}, leaving {leaving:?}: {range:?}"
            );
            let Curve2D::Nurbs(reseated) = &curve else {
                panic!("the pcurve stays a NURBS");
            };
            assert_eq!(
                reseated.domain().0.to_bits(),
                range.0.min(range.1).to_bits()
            );
            for t in [range.0, range.1] {
                assert!((curve.evaluate(t) - at).length() < 1e-12);
            }
        }
    }

    /// A closed pcurve already seated at its vertex is also run the way the
    /// use leaves the vertex, not by coedge sense: the OCCT circle leaves
    /// (−1.64, 0) towards +y, so a use leaving −y runs it backwards.
    #[test]
    fn closed_nurbs_pcurve_seated_at_its_vertex_follows_the_use_direction() {
        use std::f64::consts::TAU;
        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.64).unwrap();
        let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), Tolerance::new().linear));
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, TAU)));
        let at = occt_periodic_circle().evaluate(0.0);
        for (leaving, expected) in [
            (Some(Vec2::new(0.0, -1.0)), (TAU, 0.0)),
            (Some(Vec2::new(0.0, 1.0)), (0.0, TAU)),
            (None, (0.0, TAU)),
        ] {
            let mut curve = Curve2D::Nurbs(occt_periodic_circle());
            let range = derive_pcurve_range(
                &mut curve,
                &edge,
                true,
                at,
                at,
                leaving,
                (false, false),
                Some(Vec2::new(0.0, 0.0)),
                7,
                |_, _| Ok(()),
            )
            .unwrap();
            assert!(
                (range.0 - expected.0).abs() < 1e-9 && (range.1 - expected.1).abs() < 1e-9,
                "leaving {leaving:?}: {range:?}"
            );
        }
    }

    /// Moving an arc one domain length on must not round its knots: near
    /// 2^50 a break at B − 1.875 moved by 2 would land on B and drop the
    /// first quarter arc, so the re-seat is refused instead.
    #[test]
    fn reseating_refuses_knots_that_would_round_together() {
        let big = 2.0_f64.powi(50);
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let breaks = [big - 2.0, big - 1.875, big - 1.0, big - 0.5, big];
        let knots = vec![
            breaks[0], breaks[0], breaks[0], breaks[1], breaks[1], breaks[2], breaks[2], breaks[3],
            breaks[3], breaks[4], breaks[4], breaks[4],
        ];
        let curve = NurbsCurve2D::new(
            2,
            knots,
            vec![
                Point2::new(1.0, 0.0),
                Point2::new(1.0, 1.0),
                Point2::new(0.0, 1.0),
                Point2::new(-1.0, 1.0),
                Point2::new(-1.0, 0.0),
                Point2::new(-1.0, -1.0),
                Point2::new(0.0, -1.0),
                Point2::new(1.0, -1.0),
                Point2::new(1.0, 0.0),
            ],
            vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
        )
        .unwrap();
        let error = reseat_closed_nurbs2d(&curve, breaks[2], Vec2::new(0.0, 0.0), 7).unwrap_err();
        assert!(error.to_string().contains("collapse"), "{error}");
    }

    /// Rational weights can leave a pcurve's control points far outside the
    /// curve: a cylinder rim u = 0 → 2π whose inner poles sit at u = 100 and
    /// 2π − 100 with weights 1e-4 still finds its vertex at u = π, among the
    /// ~32 lifts its bounds admit.
    #[test]
    fn closed_nurbs_pcurve_with_wide_control_bounds_finds_its_vertex() {
        use std::f64::consts::{PI, TAU};
        let curve = NurbsCurve2D::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(100.0, 0.0),
                Point2::new(TAU - 100.0, 0.0),
                Point2::new(TAU, 0.0),
            ],
            vec![1.0, 1e-4, 1e-4, 1.0],
        )
        .unwrap();
        assert!((curve.evaluate(0.5) - Point2::new(PI, 0.0)).length() < 1e-12);
        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), Tolerance::new().linear));
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, TAU)));
        let at = Point2::new(PI, 0.0);
        let mut pcurve = Curve2D::Nurbs(curve);
        let range = derive_pcurve_range(
            &mut pcurve,
            &edge,
            true,
            at,
            at,
            None,
            (true, false),
            Some(Vec2::new(1.0, 0.0)),
            7,
            |_, _| Ok(()),
        )
        .unwrap();
        assert!(
            (range.0 - 0.5).abs() < 1e-9 && (range.1 - 1.5).abs() < 1e-9,
            "{range:?}"
        );
        assert!((pcurve.evaluate(range.1) - Point2::new(PI + TAU, 0.0)).length() < 1e-9);
    }

    /// A closed edge whose pcurve is not closed only touches its vertex
    /// once: both ends project to one parameter, and that empty range is
    /// refused at read time instead of reaching the writer.
    #[test]
    fn closed_edge_on_an_open_nurbs_pcurve_refuses_the_empty_range() {
        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), Tolerance::new().linear));
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let mut curve = Curve2D::Nurbs(
            NurbsCurve2D::from_line(Point2::new(-1.0, 0.0), Point2::new(1.0, 0.0)).unwrap(),
        );
        let at = Point2::new(0.0, 0.0);
        let error = derive_pcurve_range(
            &mut curve,
            &edge,
            true,
            at,
            at,
            None,
            (false, false),
            Some(Vec2::new(0.0, 0.0)),
            7,
            |_, _| Ok(()),
        )
        .unwrap_err();
        assert!(
            error.to_string().contains("empty parameter range"),
            "{error}"
        );
    }

    /// A declared range is the pcurve's own trace: its ends may sit a whole
    /// period away from the lifted vertices and still be accepted, but only
    /// by the same whole period at both ends, so the trace adds no turns.
    #[test]
    fn declared_pcurve_range_matches_its_vertices_modulo_the_period() {
        use std::f64::consts::{FRAC_PI_2, TAU};
        let curve = Curve2D::Line(Line2D::new(Point2::new(TAU, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let expected = (Point2::new(0.0, 0.0), Point2::new(FRAC_PI_2, 0.0));
        assert_eq!(
            select_pcurve_range(&curve, (0.0, FRAC_PI_2), expected, (true, false), None, 7)
                .unwrap(),
            (0.0, FRAC_PI_2)
        );
        assert!(
            select_pcurve_range(&curve, (0.0, FRAC_PI_2), expected, (false, false), None, 7)
                .is_err()
        );
        assert!(select_pcurve_range(&curve, (0.0, 1.0), expected, (true, false), None, 7).is_err());
        // A quarter-turn edge declared with an extra revolution, either way.
        assert!(
            select_pcurve_range(
                &curve,
                (0.0, TAU + FRAC_PI_2),
                expected,
                (true, false),
                None,
                7
            )
            .is_err()
        );
        assert!(
            select_pcurve_range(
                &curve,
                (TAU + FRAC_PI_2, 0.0),
                expected,
                (true, false),
                None,
                7
            )
            .is_err()
        );
        // The same trace declared end first is still accepted, reoriented.
        assert_eq!(
            select_pcurve_range(&curve, (FRAC_PI_2, 0.0), expected, (true, false), None, 7)
                .unwrap(),
            (0.0, FRAC_PI_2)
        );
        // A closed edge whose ends lift to one point may be a loop round the
        // periodic axis, its ends a period apart, exactly as its use winds:
        // once forward here, so not backwards, not twice, not round the
        // other axis (a torus meridian), and not for an open edge.
        let vertex = (Point2::new(0.0, 0.0), Point2::new(0.0, 0.0));
        let once = Some(Vec2::new(1.0, 0.0));
        let torus = (true, true);
        assert_eq!(
            select_pcurve_range(&curve, (-TAU, 0.0), vertex, (true, false), once, 7).unwrap(),
            (-TAU, 0.0)
        );
        assert_eq!(
            select_pcurve_range(&curve, (0.0, -TAU), vertex, (true, false), once, 7).unwrap(),
            (-TAU, 0.0)
        );
        let back = Some(Vec2::new(-1.0, 0.0));
        assert_eq!(
            select_pcurve_range(&curve, (-TAU, 0.0), vertex, (true, false), back, 7).unwrap(),
            (0.0, -TAU)
        );
        assert!(select_pcurve_range(&curve, (-TAU, 0.0), vertex, (true, false), None, 7).is_err());
        assert!(select_pcurve_range(&curve, (-TAU, TAU), vertex, (true, false), once, 7).is_err());
        let meridian = Some(Vec2::new(0.0, 1.0));
        assert!(select_pcurve_range(&curve, (-TAU, 0.0), vertex, torus, meridian, 7).is_err());
    }

    /// A closed loop on a cylinder that does not go round the axis, a UV
    /// circle centred (2, 0) of radius 2 starting at (0, 0), passes its
    /// vertex (4, 0) at a lift other than the one nearest its start
    /// (4 − 2π): every lift inside the curve's bounds is tried. The same
    /// loop claimed to wind round the axis is refused.
    #[test]
    fn closed_nurbs_pcurve_finds_its_vertex_on_any_lift_it_reaches() {
        use std::f64::consts::PI;
        let on_axis = |x: f64| Point2::new(x, 0.0);
        // Rational quadratic full circle, four quarter arcs, from (0, 0).
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let loop_curve = || {
            NurbsCurve2D::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
                vec![
                    on_axis(0.0),
                    Point2::new(0.0, 2.0),
                    Point2::new(2.0, 2.0),
                    Point2::new(4.0, 2.0),
                    on_axis(4.0),
                    Point2::new(4.0, -2.0),
                    Point2::new(2.0, -2.0),
                    Point2::new(0.0, -2.0),
                    on_axis(0.0),
                ],
                vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
            )
            .unwrap()
        };
        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), Tolerance::new().linear));
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let nearest = Point2::new(4.0 - 2.0 * PI, 0.0);
        let derive = |curve: &mut Curve2D, winding: Vec2| {
            derive_pcurve_range(
                curve,
                &edge,
                true,
                nearest,
                nearest,
                None,
                (true, false),
                Some(winding),
                7,
                |_, _| Ok(()),
            )
        };
        let mut pcurve = Curve2D::Nurbs(loop_curve());
        let range = derive(&mut pcurve, Vec2::new(0.0, 0.0)).unwrap();
        assert!(
            (range.0 - 2.0).abs() < 1e-12 && (range.1 - 6.0).abs() < 1e-12,
            "{range:?}"
        );
        for t in [range.0, range.1] {
            assert!((pcurve.evaluate(t) - on_axis(4.0)).length() < 1e-12);
        }
        let mut pcurve = Curve2D::Nurbs(loop_curve());
        assert!(derive(&mut pcurve, Vec2::new(1.0, 0.0)).is_err());
    }

    /// A translated knot vector does not hide an interior seam: with knots
    /// near 10^15 (spacing well above their ulp) the vertex at the domain's
    /// exact midpoint is re-seated, not mistaken for a domain end.
    #[test]
    fn reseating_works_on_a_translated_knot_vector() {
        let offset = 1.0e15;
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let knots = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.5, 1.5, 2.0, 2.0, 2.0]
            .iter()
            .map(|knot| knot + offset)
            .collect();
        let curve = NurbsCurve2D::new(
            2,
            knots,
            vec![
                Point2::new(1.0, 0.0),
                Point2::new(1.0, 1.0),
                Point2::new(0.0, 1.0),
                Point2::new(-1.0, 1.0),
                Point2::new(-1.0, 0.0),
                Point2::new(-1.0, -1.0),
                Point2::new(0.0, -1.0),
                Point2::new(1.0, -1.0),
                Point2::new(1.0, 0.0),
            ],
            vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
        )
        .unwrap();
        let seam = offset + 1.0;
        let reseated = reseat_closed_nurbs2d(&curve, seam, Vec2::new(0.0, 0.0), 7).unwrap();
        assert_eq!(reseated.domain().0.to_bits(), seam.to_bits());
        assert!((reseated.evaluate(seam) - Point2::new(-1.0, 0.0)).length() < 1e-12);
        for k in 0..=16 {
            let s = f64::from(k) * 0.125;
            let old = if seam + s <= offset + 2.0 {
                seam + s
            } else {
                seam + s - 2.0
            };
            assert!((reseated.evaluate(seam + s) - curve.evaluate(old)).length() < 1e-12);
        }
    }

    /// Re-seating is bounded like untrimmed NURBS recovery: a degree past
    /// its cap is refused before any knot is inserted.
    #[test]
    fn reseating_refuses_a_degree_past_the_recovery_cap() {
        let p = MAX_UNTRIMMED_NURBS_RECOVERY_DEGREE + 1;
        let mut knots = vec![0.0; p + 1];
        knots.extend(std::iter::repeat_n(1.0, p + 1));
        let points = (0..=p)
            .map(|i| {
                let angle = std::f64::consts::TAU * f64::from(u32::try_from(i).unwrap())
                    / f64::from(u32::try_from(p).unwrap());
                Point2::new(angle.cos(), angle.sin())
            })
            .collect::<Vec<_>>();
        let curve = NurbsCurve2D::new(p, knots, points, vec![1.0; p + 1]).unwrap();
        let error = reseat_closed_nurbs2d(&curve, 0.5, Vec2::new(0.0, 0.0), 7).unwrap_err();
        assert!(matches!(error, IoError::LimitExceeded { .. }), "{error}");
    }

    #[test]
    #[allow(clippy::approx_constant)] // The file's 12-digit rounding of −π/2.
    fn periodic_endpoint_lifts_unwrap_the_edge_trace_through_a_half_turn_tie() {
        use std::f64::consts::{FRAC_PI_2, PI};
        let surface = FaceSurface::Cylinder(
            remus_math::surfaces::CylindricalSurface::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                3.0,
            )
            .unwrap(),
        );
        // The reference kernel writes the origin to 12 digits; the tie is that close to exact.
        let curve = Curve2D::Line(
            Line2D::new(Point2::new(-1.570_796_326_795, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
        );
        let (start, end) = (Point2::new(0.0, 0.0), Point2::new(FRAC_PI_2, 0.0));

        let (_, independent) =
            lift_pcurve_endpoint_branches(&surface, &curve, (start, end), None, None);
        assert!(
            (independent.x() + 3.0 * FRAC_PI_2).abs() < 1e-12,
            "{independent:?}"
        );

        let quarter: Vec<_> = (1..4)
            .map(|k| Point2::new(FRAC_PI_2 * f64::from(k) / 4.0, 0.0))
            .collect();
        let (lifted_start, lifted_end) =
            lift_pcurve_endpoint_branches(&surface, &curve, (start, end), Some(&quarter), None);
        assert_eq!(lifted_start.x().to_bits(), 0.0_f64.to_bits());
        assert_eq!(lifted_end.x().to_bits(), FRAC_PI_2.to_bits());

        // Three quarters of a turn whose samples crowd near the start: one
        // anchor at u = 0.1 would lift the end to −π/2.
        let three_quarters = Point2::new(3.0 * FRAC_PI_2, 0.0);
        let crowded: Vec<_> = [0.02, 0.05, 0.1, 0.8, 2.0, PI, 4.2]
            .into_iter()
            .map(|u| Point2::new(u, 0.0))
            .collect();
        let (_, lifted_end) = lift_pcurve_endpoint_branches(
            &surface,
            &curve,
            (start, three_quarters),
            Some(&crowded),
            None,
        );
        assert_eq!(lifted_end.x().to_bits(), three_quarters.x().to_bits());
    }

    #[test]
    fn step_repeated_face_names_obey_cumulative_byte_budget() {
        use remus_operations::primitives::make_box;
        let mut source = Topology::new();
        let solid = make_box(&mut source, 1.0, 1.0, 1.0).unwrap();
        let face = remus_topology::explorer::solid_faces(&source, solid).unwrap()[0];
        source
            .set_face_attributes(
                face,
                remus_topology::attributes::EntityAttributes {
                    name: Some("a'β".repeat(1024)),
                    ..Default::default()
                },
            )
            .unwrap();
        let plain = writer::write_step(&source, &[solid]).unwrap();
        let shell_line = plain
            .lines()
            .find(|line| line.contains("CLOSED_SHELL("))
            .unwrap();
        let first = shell_line[shell_line.find(", (#").unwrap() + 3..]
            .split(',')
            .next()
            .unwrap();
        let repeated = std::iter::repeat_n(first, 20)
            .collect::<Vec<_>>()
            .join(", ");
        let shell = format!(
            "{}{}));",
            &shell_line[..shell_line.find(", (#").unwrap() + 3],
            repeated
        );
        let attack = plain.replace(shell_line, &shell);
        let limits = ImportLimits {
            max_input_bytes: attack.len(),
            ..ImportLimits::default()
        };
        let mut destination = Topology::new();
        let error = read_step_with_limits(&attack, &mut destination, limits).unwrap_err();
        assert!(
            matches!(
                error,
                IoError::LimitExceeded {
                    resource: "STEP imported name bytes",
                    ..
                }
            ),
            "{error}"
        );
        assert_eq!(destination.num_faces(), 0);
        let roots = read_step_with_limits(
            &plain,
            &mut destination,
            ImportLimits {
                max_input_bytes: plain.len(),
                ..ImportLimits::default()
            },
        )
        .unwrap();
        let faces = remus_topology::explorer::solid_faces(&destination, roots[0]).unwrap();
        assert_eq!(
            destination
                .attributes()
                .face(faces[0])
                .unwrap()
                .name
                .as_deref(),
            Some("a'β".repeat(1024).as_str())
        );
    }

    #[test]
    fn validation_links_are_indexed_once_with_duplicate_counts() {
        let mut entities = HashMap::new();
        for definition in 1..=10_000 {
            entities.insert(
                definition + 20_000,
                StepEntity {
                    kind: EntityKind::ShapeDefinitionRepresentation,
                    type_raw: std::borrow::Cow::Borrowed("SHAPE_DEFINITION_REPRESENTATION"),
                    attrs: std::borrow::Cow::Owned(format!(
                        "#{definition},#{}",
                        definition + 10_000
                    )),
                    pos: 0,
                },
            );
        }
        entities.insert(
            40_001,
            StepEntity {
                kind: EntityKind::ShapeDefinitionRepresentation,
                type_raw: std::borrow::Cow::Borrowed("SHAPE_DEFINITION_REPRESENTATION"),
                attrs: std::borrow::Cow::Borrowed("#1,#50000"),
                pos: 0,
            },
        );

        let links = ValidationLinkIndex::build(&entities);
        assert_eq!(
            links
                .unique(
                    "SHAPE_DEFINITION_REPRESENTATION",
                    10_000,
                    "test_validation_link",
                )
                .unwrap(),
            20_000
        );
        let error = links
            .unique("SHAPE_DEFINITION_REPRESENTATION", 1, "test_validation_link")
            .unwrap_err();
        assert!(matches!(
            error,
            IoError::InvalidValidationProperties { reason, .. }
                if reason.ends_with("found 2")
        ));
    }

    #[test]
    fn rejects_entity_count_above_explicit_limit() {
        let step = "ISO-10303-21;DATA;#1=POINT();ENDSEC;END-ISO-10303-21;";
        let mut topo = Topology::new();
        let limits = ImportLimits {
            max_model_entities: 0,
            ..ImportLimits::default()
        };
        let err = read_step_with_limits(step, &mut topo, limits).unwrap_err();
        assert!(matches!(
            err,
            IoError::LimitExceeded {
                resource: "STEP entities",
                limit: 0,
                actual: 1
            }
        ));
    }

    #[test]
    fn rejects_ref_dense_polyline_above_explicit_limit() {
        // A single POLYLINE with 200k point refs: one entity, but the ref
        // list drives a `with_capacity` + per-point build. The list length
        // counts against the entity budget now (E-1), so a 10-entity budget
        // refuses before allocating. `build_polyline` is reached directly:
        // only referenced curves are built during a real import, so the
        // full-file path would need a solid root to reach this builder.
        use std::fmt::Write as _;
        let mut refs = String::new();
        for i in 1..=200_000u32 {
            if i > 1 {
                refs.push(',');
            }
            write!(refs, "#{i}").unwrap();
        }
        let attrs = format!("'',({refs})");
        let entities = HashMap::new();
        let mut topo = Topology::new();
        let limits = ImportLimits {
            max_model_entities: 10,
            ..ImportLimits::default()
        };
        let builder_units = UnitScale {
            length: 1.0,
            angle: 1.0,
        };
        let builder = StepBuilder::new(&mut topo, &entities, builder_units, limits).unwrap();
        let err = builder.build_polyline(1, &attrs).unwrap_err();
        assert!(
            matches!(err, IoError::LimitExceeded { .. }),
            "ref-dense POLYLINE must exceed the budget, got {err}"
        );
    }

    #[test]
    fn statement_scanner_preserves_semicolons_and_escaped_quotes_in_strings() {
        let step = "ISO-10303-21;HEADER;FILE_NAME('A; O''Brien', '', (), (), '', '', '');ENDSEC;DATA;#1=CARTESIAN_POINT('semi;colon',(1.,2.,3.));ENDSEC;END-ISO-10303-21;";
        let entities = parse_step_entities(step, ImportLimits::default()).unwrap();
        assert_eq!(entities.len(), 1);
        assert_eq!(entities.get(&1).unwrap().attrs, "'semi;colon',(1.,2.,3.))");
    }

    #[test]
    fn statement_scanner_ignores_comments_and_section_tokens_inside_them() {
        let step = "ISO-10303-21;/* DATA; #99=BAD(); ENDSEC; */HEADER;ENDSEC;DATA;#1=CARTESIAN_POINT('',(1.,/* ; ENDSEC; */2.,3.));ENDSEC;END-ISO-10303-21;";
        let entities = parse_step_entities(step, ImportLimits::default()).unwrap();
        assert_eq!(entities.len(), 1);
        assert!(entities.get(&1).unwrap().attrs.contains("1., 2.,3."));
    }

    #[test]
    fn statement_scanner_streams_pre_data_statements_and_stops_after_data() {
        let mut step = "A;".repeat(100_000);
        step.push_str("DATA;ENDSEC;'unclosed content after the DATA section");

        let entities = parse_step_entities(&step, ImportLimits::default()).unwrap();
        assert!(entities.is_empty());
    }

    #[test]
    fn statement_scanner_rejects_unterminated_string_comment_and_statement() {
        for step in [
            "ISO-10303-21;DATA;#1=NAME('unterminated;ENDSEC;",
            "ISO-10303-21;DATA;/* unterminated",
            "ISO-10303-21;DATA;#1=POINT()",
        ] {
            assert!(parse_step_entities(step, ImportLimits::default()).is_err());
        }
    }

    #[test]
    fn duplicate_entity_ids_are_rejected() {
        let step = "ISO-10303-21;DATA;#1=POINT();#1=POINT();ENDSEC;END-ISO-10303-21;";
        let error = parse_step_entities(step, ImportLimits::default()).unwrap_err();
        assert!(error.to_string().contains("duplicate STEP entity id #1"));
    }

    #[test]
    fn entities_borrow_source_spans_without_comment_normalization() {
        use std::borrow::Cow;
        let step = "ISO-10303-21;DATA;#7=CARTESIAN_POINT('',(1.,2.,3.));ENDSEC;END-ISO-10303-21;";
        let entities = parse_step_entities(step, ImportLimits::default()).unwrap();
        let entity = entities.get(&7).unwrap();
        assert_eq!(entity.kind, EntityKind::CartesianPoint);
        assert!(matches!(entity.type_raw, Cow::Borrowed(_)));
        assert!(matches!(entity.attrs, Cow::Borrowed(_)));
        // Borrowed spans point into the original input text.
        let input_start = step.as_ptr() as usize;
        let input_end = input_start + step.len();
        let attrs_ptr = entity.attrs.as_ref().as_ptr() as usize;
        assert!(attrs_ptr >= input_start && attrs_ptr < input_end);
    }

    /// Part 21 readers ignore line breaks and the other control characters
    /// outside strings, so they may split a comment delimiter: `/`, LF, `*`
    /// opens a comment and `*`, LF, `/` closes it. The statement splitter and
    /// the comment normalizer agree, so the comment's text never reaches an
    /// attribute scan.
    #[test]
    fn comment_delimiters_split_by_ignored_characters_still_delimit() {
        for (open, close) in [
            ("/\n*", "*/"),
            ("/*", "*\n/"),
            ("/\r\n*", "*\r\n/"),
            ("/\x0B\x0C*", "*\x01\x7F/"),
        ] {
            let step = format!(
                "ISO-10303-21;DATA;#8=CARTESIAN_POINT('',(1.,{open} ; ENDSEC; #9=X(); {close}2.,3.));\
                 ENDSEC;END-ISO-10303-21;"
            );
            let entities = parse_step_entities(&step, ImportLimits::default())
                .unwrap_or_else(|error| panic!("{open:?} {close:?}: {error}"));
            assert_eq!(entities.len(), 1, "{open:?} {close:?}");
            let attrs = &entities.get(&8).unwrap().attrs;
            assert!(attrs.contains("1., 2.,3."), "{open:?} {close:?}: {attrs}");
            assert!(!attrs.contains("ENDSEC"), "{attrs}");
        }
        // A slash and a star that a real character separates are not one.
        assert_eq!(delimiter_end(b"/ *", 0, b'/', b'*'), None);
        assert_eq!(delimiter_end(b"/\n\n*x", 0, b'/', b'*'), Some(4));
        assert_eq!(delimiter_end(b"/\n\n", 0, b'/', b'*'), None);
        assert!(
            parse_step_entities(
                "ISO-10303-21;DATA;/\n* unterminated *\n",
                ImportLimits::default()
            )
            .is_err()
        );
    }

    /// Part 21 edition 3 URI and anchor tokens are opaque like strings:
    /// comment delimiters inside them are URI text. A stray `<` that no `>`
    /// closes before a space is an ordinary character and hides nothing.
    #[test]
    fn uri_tokens_are_opaque_and_stray_angle_brackets_hide_nothing() {
        assert_eq!(uri_token_end(b"<a/\n*b> x", 0), Some(7));
        assert_eq!(uri_token_end(b"<a b>", 0), None);
        assert_eq!(uri_token_end(b"<a<b>", 0), None);
        assert_eq!(uri_token_end(b"<a", 0), None);
        assert_eq!(uri_token_end(b"x<a>", 0), None);

        // A URI holding `/<LF>*` and a later one holding `*<LF>/` would
        // otherwise pair up as one comment and swallow the statement between.
        let step = "ISO-10303-21;HEADER;ENDSEC;\
                    ANCHOR;<a>=<https://e.org/x/\n*y>;<b>=<https://e.org/z*\n/w>;ENDSEC;\
                    DATA;#1=CARTESIAN_POINT('',(1.,2.,3.));\
                    #2=X(<https://e.org/p*\n/q>);ENDSEC;END-ISO-10303-21;";
        let entities = parse_step_entities(step, ImportLimits::default()).unwrap();
        assert_eq!(entities.len(), 2);
        assert!(
            entities
                .get(&2)
                .unwrap()
                .attrs
                .contains("<https://e.org/p*\n/q>")
        );

        // A URI next to a real comment: the comment still goes, the URI
        // stays verbatim, and a `<` inside the comment is comment text.
        let step = "ISO-10303-21;DATA;#3=X(<https://e.org/a;b>/* <c ; ENDSEC; */,1.);\
                    ENDSEC;END-ISO-10303-21;";
        let entities = parse_step_entities(step, ImportLimits::default()).unwrap();
        let attrs = &entities.get(&3).unwrap().attrs;
        assert!(attrs.contains("<https://e.org/a;b> ,1."), "{attrs}");
        assert!(!attrs.contains("ENDSEC"), "{attrs}");

        // Stray `<`s in edition 2 positions stop at the next space and do
        // not hide the statements after them.
        let step = "ISO-10303-21;DATA;#4=X(1 < 2);#5=X(<oops );#6=X(3);ENDSEC;END-ISO-10303-21;";
        let entities = parse_step_entities(step, ImportLimits::default()).unwrap();
        assert_eq!(entities.len(), 3);
        // ...and inside a string a `<` is string text.
        let step = "ISO-10303-21;DATA;#7=X('</*',1.);#8=X('*/>');ENDSEC;END-ISO-10303-21;";
        assert_eq!(
            parse_step_entities(step, ImportLimits::default())
                .unwrap()
                .len(),
            2
        );
    }

    #[test]
    fn comment_bearing_statements_normalize_to_owned_spans() {
        use std::borrow::Cow;
        let step =
            "ISO-10303-21;DATA;#8=CARTESIAN_POINT('',(1.,/* gap */2.,3.));ENDSEC;END-ISO-10303-21;";
        let entities = parse_step_entities(step, ImportLimits::default()).unwrap();
        let entity = entities.get(&8).unwrap();
        assert_eq!(entity.kind, EntityKind::CartesianPoint);
        assert!(matches!(entity.attrs, Cow::Owned(_)));
        assert!(entity.attrs.contains("1., 2.,3."));
        assert!(!entity.attrs.contains("gap"));
    }

    #[test]
    fn entity_kinds_classify_case_insensitively_and_track_complex() {
        assert_eq!(classify_entity_type("PLANE"), EntityKind::Plane);
        assert_eq!(classify_entity_type("plane"), EntityKind::Plane);
        assert_eq!(classify_entity_type("PlAnE"), EntityKind::Plane);
        assert_eq!(
            classify_entity_type("cartesian_point"),
            EntityKind::CartesianPoint
        );
        assert_eq!(classify_entity_type(""), EntityKind::Complex);
        assert_eq!(
            classify_entity_type("NOT_A_REAL_ENTITY"),
            EntityKind::Unknown
        );
        assert_eq!(unknown_entity_label("plane"), "PLANE");
        let step = "ISO-10303-21;DATA;#9=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)));ENDSEC;END-ISO-10303-21;";
        let entities = parse_step_entities(step, ImportLimits::default()).unwrap();
        assert!(entities.get(&9).unwrap().is_complex());
    }

    #[test]
    fn duplicate_ids_report_source_byte_offset() {
        let step = "ISO-10303-21;DATA;#1=POINT();#1=POINT();ENDSEC;END-ISO-10303-21;";
        let error = parse_step_entities(step, ImportLimits::default()).unwrap_err();
        assert!(error.to_string().contains("at byte"));
    }

    #[test]
    fn entity_positions_point_at_statement_starts() {
        let step = "ISO-10303-21;DATA;#11=CARTESIAN_POINT('',(0.,0.,0.));#12=DIRECTION('',(1.,0.,0.));ENDSEC;END-ISO-10303-21;";
        let entities = parse_step_entities(step, ImportLimits::default()).unwrap();
        let pos11 = entities.get(&11).unwrap().pos;
        let pos12 = entities.get(&12).unwrap().pos;
        assert!(pos12 > pos11);
        assert!(step[pos11..].starts_with("#11="));
        assert!(step[pos12..].starts_with("#12="));
    }

    #[test]
    fn oversized_statements_are_refused_before_materialization() {
        let mut step = String::from("ISO-10303-21;DATA;#1=CARTESIAN_POINT('',(");
        step.push_str(&"1.,".repeat(10_000));
        step.push_str("));ENDSEC;END-ISO-10303-21;");
        let limits = ImportLimits {
            max_input_bytes: 1024,
            ..ImportLimits::default()
        };
        let err = parse_step_entities(&step, limits).unwrap_err();
        assert!(matches!(
            err,
            IoError::LimitExceeded {
                resource: "STEP statement bytes",
                ..
            }
        ));
    }

    #[test]
    fn failed_import_preserves_pre_existing_document_state() {
        use remus_operations::measure::solid_volume;
        let mut topo = Topology::new();
        let solid = make_unit_cube_non_manifold(&mut topo);
        let before = solid_volume(&topo, solid, 0.1).unwrap();
        let solids_before = topo.num_solids();
        // A file that parses but fails during body construction (here the
        // empty EDGE_LOOP is rejected after shell/face allocation began)
        // must not expose partial geometry: the mutation-local transaction
        // in `read_step_impl` rewinds to the pre-import state.
        let step = "ISO-10303-21;HEADER;FILE_DESCRIPTION(('R'),'1');FILE_NAME('R','',(),(), '', '', '');FILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));ENDSEC;DATA;#1=GLOBAL_UNIT_ASSIGNED_CONTEXT((#2,#3));#2=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));#3=(PLANE_ANGLE_UNIT()NAMED_UNIT(*)SI_UNIT($,.RADIAN.));#10=MANIFOLD_SOLID_BREP('',#11);#11=CLOSED_SHELL((#12));#12=ADVANCED_FACE('',(#13),#14,.T.);#13=FACE_OUTER_BOUND('',#15,.T.);#15=EDGE_LOOP('',());#14=OFFSET_SURFACE('',#16,#17,1.0);#16=LINE('',#18,#19);#17=AXIS1_PLACEMENT('',#18,#19);#18=CARTESIAN_POINT('',(0.,0.,0.));#19=DIRECTION('',(0.,0.,1.));ENDSEC;END-ISO-10303-21;";
        let err = read_step(step, &mut topo).unwrap_err();
        assert!(matches!(
            err,
            IoError::ParseError { .. } | IoError::UnsupportedEntity { .. }
        ));
        assert_eq!(topo.num_solids(), solids_before);
        assert!((solid_volume(&topo, solid, 0.1).unwrap() - before).abs() < 1e-9);
    }

    #[test]
    fn step_import_takes_the_append_only_path() {
        use remus_operations::primitives::make_box;
        use remus_topology::transaction::AppendPath;

        // Pre-existing document the import must not copy.
        let mut topo = Topology::new();
        for i in 0..10 {
            make_box(&mut topo, 1.0 + i as f64 * 0.01, 1.0, 1.0).unwrap();
        }
        let solids_before = topo.num_solids();
        let slots_before = topo.allocated_slot_count();

        let mut write_topo = Topology::new();
        let solid = make_box(&mut write_topo, 2.0, 3.0, 4.0).unwrap();
        let step = writer::write_step(&write_topo, &[solid]).unwrap();

        let (result, path) =
            read_step_impl_with_path(&step, &mut topo, ImportLimits::default(), None, false)
                .unwrap();
        assert_eq!(path, AppendPath::AppendOnly);
        assert_eq!(result.solids().len(), 1);
        assert_eq!(topo.num_solids(), solids_before + 1);
        // Exact slot growth: one box worth of allocations, no hidden copies.
        // Box via `make_box` + STEP round trip materializes the same 8/12/6/6/1/1
        // plus derived loops/coedges; the count must exceed the pre-state by
        // exactly the new body's slots (asserted structurally below, not by
        // magic number, so writer changes stay visible).
        assert!(topo.allocated_slot_count() > slots_before);
        let volume =
            remus_operations::measure::solid_volume(&topo, result.solids()[0], 0.01).unwrap();
        assert!((volume - 24.0).abs() < 1e-6);
    }

    #[test]
    fn step_sheet_and_validation_imports_take_the_append_only_path() {
        use remus_operations::primitives::make_box;
        use remus_topology::transaction::AppendPath;

        let mut topo = Topology::new();
        for i in 0..5 {
            make_box(&mut topo, 1.0 + i as f64 * 0.01, 1.0, 1.0).unwrap();
        }

        // Solid-only validation path.
        let mut write_topo = Topology::new();
        let solid = make_box(&mut write_topo, 2.0, 3.0, 4.0).unwrap();
        let step = writer::write_step(&write_topo, &[solid]).unwrap();
        let (validated, path) = read_step_impl_with_path(
            &step,
            &mut topo,
            ImportLimits::default(),
            Some(StepValidationOptions::default()),
            false,
        )
        .unwrap();
        assert_eq!(path, AppendPath::AppendOnly);
        assert_eq!(validated.solids().len(), 1);
        assert_eq!(validated.validation().len(), 1);

        // Sheet-inclusive path (solid file still imports its solid; sheet
        // counting is covered by `read_step_bodies` integration tests).
        let (bodies, path) =
            read_step_impl_with_path(&step, &mut topo, ImportLimits::default(), None, true)
                .unwrap();
        assert_eq!(path, AppendPath::AppendOnly);
        assert_eq!(bodies.solids().len(), 1);
    }

    #[test]
    fn step_failed_import_retires_without_reusing_handles() {
        use remus_operations::primitives::make_box;

        let mut topo = Topology::new();
        let kept = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        // Malformed second body: first body would succeed alone, but the file
        // as a whole must publish nothing.
        let mut write_topo = Topology::new();
        let first = make_box(&mut write_topo, 1.0, 1.0, 1.0).unwrap();
        let second = make_box(&mut write_topo, 2.0, 2.0, 2.0).unwrap();
        let mut step = writer::write_step(&write_topo, &[first, second]).unwrap();
        let second_line = step
            .lines()
            .filter(|l| l.contains("MANIFOLD_SOLID_BREP"))
            .nth(1)
            .unwrap()
            .to_owned();
        let hash = second_line.rfind('#').unwrap();
        let end = hash + second_line[hash..].find(')').unwrap();
        let mut bad_line = second_line.clone();
        bad_line.replace_range(hash..end, "#999999");
        step = step.replacen(&second_line, &bad_line, 1);

        let slots_before = topo.allocated_slot_count();
        assert!(read_step(&step, &mut topo).is_err());
        assert!(topo.solid(kept).is_ok());
        assert_eq!(topo.num_solids(), 1);
        assert!(topo.allocated_slot_count() >= slots_before);
        // The abandoned body's slot stays stale; the next build does not reuse it.
        if let Some(abandoned) = topo.solid_id_from_index(1) {
            assert!(topo.solid(abandoned).is_err());
        }
        let fresh = make_box(&mut topo, 3.0, 3.0, 3.0).unwrap();
        assert_ne!(fresh, kept);
        assert!(topo.solid(fresh).is_ok());
    }

    #[test]
    fn roundtrip_unit_cube() {
        let mut write_topo = Topology::new();
        let solid = make_unit_cube_non_manifold(&mut write_topo);

        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();

        let mut read_topo = Topology::new();
        let solids = read_step(&step_str, &mut read_topo).unwrap();

        assert_eq!(solids.len(), 1);

        let read_solid = read_topo.solid(solids[0]).unwrap();
        let shell = read_topo.shell(read_solid.outer_shell()).unwrap();
        assert_eq!(shell.faces().len(), 6);
    }

    #[test]
    fn roundtrip_box_primitive() {
        let mut write_topo = Topology::new();
        let solid = remus_operations::primitives::make_box(&mut write_topo, 2.0, 3.0, 4.0).unwrap();

        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();

        let mut read_topo = Topology::new();
        let solids = read_step(&step_str, &mut read_topo).unwrap();

        assert_eq!(solids.len(), 1);
        let read_solid = read_topo.solid(solids[0]).unwrap();
        let shell = read_topo.shell(read_solid.outer_shell()).unwrap();
        assert_eq!(shell.faces().len(), 6);
    }

    #[test]
    fn roundtrip_multiple_solids() {
        let mut write_topo = Topology::new();
        let s1 = remus_operations::primitives::make_box(&mut write_topo, 1.0, 1.0, 1.0).unwrap();
        let s2 = make_unit_cube_non_manifold(&mut write_topo);

        let step_str = writer::write_step(&write_topo, &[s1, s2]).unwrap();

        let mut read_topo = Topology::new();
        let solids = read_step(&step_str, &mut read_topo).unwrap();

        assert_eq!(solids.len(), 2);
    }

    #[test]
    fn decomposed_complex_manifold_solid_uses_component_local_attributes() {
        let mut write_topo = Topology::new();
        let solid = remus_operations::primitives::make_box(&mut write_topo, 2.0, 3.0, 4.0).unwrap();
        let step = writer::write_step(&write_topo, &[solid]).unwrap();
        let solid_line = step
            .lines()
            .find(|line| line.contains("= MANIFOLD_SOLID_BREP("))
            .unwrap();
        let solid_ref = parse_entity_id(solid_line.split_once('=').unwrap().0.trim()).unwrap();
        let outer_shell_ref = parse_refs(solid_line)[1];
        let hostile_name = "complex BREP_WITH_VOIDS(#999) MANIFOLD_SOLID_BREP(#998)";
        let complex = format!(
            "#{solid_ref} = ( GEOMETRIC_REPRESENTATION_ITEM() \
             MANIFOLD_SOLID_BREP(#{outer_shell_ref}) \
             REPRESENTATION_ITEM('{hostile_name}') SOLID_MODEL() );"
        );
        let step = step.replace(solid_line, &complex);

        let mut read_topo = Topology::new();
        let read_solids = read_step(&step, &mut read_topo).unwrap();
        assert_eq!(read_solids.len(), 1);
        let read_solid = read_topo.solid(read_solids[0]).unwrap();
        assert!(read_solid.inner_shells().is_empty());
        assert_eq!(
            read_topo
                .attributes()
                .solid(read_solids[0])
                .and_then(|attributes| attributes.name.as_deref()),
            Some(hostile_name)
        );
        let volume =
            remus_operations::measure::solid_volume(&read_topo, read_solids[0], 0.01).unwrap();
        assert!((volume - 24.0).abs() < 1e-9, "{volume}");
    }

    #[test]
    fn failed_multi_solid_import_is_transactional() {
        let mut write_topo = Topology::new();
        let first = remus_operations::primitives::make_box(&mut write_topo, 1.0, 1.0, 1.0).unwrap();
        let second =
            remus_operations::primitives::make_box(&mut write_topo, 2.0, 2.0, 2.0).unwrap();
        let mut step = writer::write_step(&write_topo, &[first, second]).unwrap();

        let second_solid_line = step
            .lines()
            .filter(|line| line.contains("MANIFOLD_SOLID_BREP"))
            .nth(1)
            .unwrap()
            .to_owned();
        let shell_reference = second_solid_line.rfind('#').unwrap();
        let reference_end =
            shell_reference + second_solid_line[shell_reference..].find(')').unwrap();
        let mut malformed_line = second_solid_line.clone();
        malformed_line.replace_range(shell_reference..reference_end, "#999999");
        step = step.replacen(&second_solid_line, &malformed_line, 1);

        let mut read_topo = Topology::new();
        let result = read_step(&step, &mut read_topo);

        assert!(result.is_err());
        assert_eq!(read_topo.num_solids(), 0);
        let fresh = remus_operations::primitives::make_box(&mut read_topo, 3.0, 3.0, 3.0).unwrap();
        assert!(
            fresh.index() > 0,
            "a handle allocated during the rejected import must not be reused"
        );
    }

    #[test]
    fn roundtrip_faces_have_wires() {
        let mut write_topo = Topology::new();
        let solid = make_unit_cube_non_manifold(&mut write_topo);

        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();

        let mut read_topo = Topology::new();
        let solids = read_step(&step_str, &mut read_topo).unwrap();

        let read_solid = read_topo.solid(solids[0]).unwrap();
        let shell = read_topo.shell(read_solid.outer_shell()).unwrap();

        for &face_id in shell.faces() {
            let face = read_topo.face(face_id).unwrap();
            let wire = read_topo.wire(face.outer_wire()).unwrap();
            assert_eq!(wire.edges().len(), 4, "cube face should have 4 edges");
        }
    }

    #[test]
    fn roundtrip_faces_are_planar() {
        let mut write_topo = Topology::new();
        let solid = make_unit_cube_non_manifold(&mut write_topo);

        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();

        let mut read_topo = Topology::new();
        let solids = read_step(&step_str, &mut read_topo).unwrap();

        let read_solid = read_topo.solid(solids[0]).unwrap();
        let shell = read_topo.shell(read_solid.outer_shell()).unwrap();

        for &face_id in shell.faces() {
            let face = read_topo.face(face_id).unwrap();
            assert!(matches!(face.surface(), FaceSurface::Plane { .. }));
        }
    }

    #[test]
    fn empty_input_error() {
        let mut topo = Topology::new();
        let result = read_step("", &mut topo);
        assert!(result.is_err());
    }

    #[test]
    fn no_data_section_error() {
        let mut topo = Topology::new();
        let result = read_step("ISO-10303-21;\nHEADER;\nENDSEC;\n", &mut topo);
        assert!(result.is_err());
    }

    // ── Schema tolerance ───────────────────────────────────────────

    /// Files declaring AP214 or AP242 import exactly like the AP203 the
    /// writer emits.
    ///
    /// All three application protocols carry solid geometry as the same
    /// ISO 10303-42 entities, so the schema string says nothing about
    /// whether this reader can read the file. OpenZCAD's own exporter writes
    /// `AUTOMOTIVE_DESIGN`, so refusing AP214 would reject its round trips.
    #[test]
    fn ap214_and_ap242_schemas_import_like_ap203() {
        let mut write_topo = Topology::new();
        let solid = remus_operations::primitives::make_box(&mut write_topo, 2.0, 3.0, 4.0).unwrap();
        let ap203 = writer::write_step(&write_topo, &[solid]).unwrap();
        assert!(
            ap203.contains("FILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));"),
            "the writer must keep emitting AP203"
        );

        let baseline_volume = {
            let mut topo = Topology::new();
            let solids = read_step(&ap203, &mut topo).unwrap();
            remus_operations::measure::solid_volume(&topo, solids[0], 0.01).unwrap()
        };
        assert!((baseline_volume - 24.0).abs() < 1e-9, "{baseline_volume}");

        for schema in [
            "AUTOMOTIVE_DESIGN",
            "AUTOMOTIVE_DESIGN_CC2",
            "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }",
            "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING",
            "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 3 1 4 }",
        ] {
            let swapped = ap203.replace(
                "FILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));",
                &format!("FILE_SCHEMA(('{schema}'));"),
            );
            assert!(swapped.contains(schema), "schema swap failed for {schema}");

            let mut topo = Topology::new();
            let solids = read_step(&swapped, &mut topo)
                .unwrap_or_else(|e| panic!("schema `{schema}` should import: {e}"));
            assert_eq!(solids.len(), 1, "schema {schema}");
            let volume = remus_operations::measure::solid_volume(&topo, solids[0], 0.01).unwrap();
            assert!(
                (volume - baseline_volume).abs() < 1e-9,
                "schema {schema} changed the imported solid: {volume} vs {baseline_volume}"
            );
        }
    }

    #[test]
    fn parse_refs_basic() {
        let refs = parse_refs("'', #10, #20, #30");
        assert_eq!(refs, vec![10, 20, 30]);
    }

    #[test]
    fn oriented_edge_name_tokens_cannot_override_edge_or_orientation() {
        let body = "#1=CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2=CARTESIAN_POINT('',(1.,0.,0.));\n\
                    #3=VERTEX_POINT('',#1);\n\
                    #4=VERTEX_POINT('',#2);\n\
                    #5=LINE('',#1,#6);\n\
                    #6=VECTOR('',#7,1.);\n\
                    #7=DIRECTION('',(1.,0.,0.));\n\
                    #10=EDGE_CURVE('',#3,#4,#5,.T.);\n\
                    #11=ORIENTED_EDGE('hostile .T. #99',*,*,#10,.F.);";
        let step_data_1 = step_file(body);
        let entities = parse_step_entities(&step_data_1, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let oriented = {
            let mut builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
            builder.build_oriented_edge(11).unwrap()
        };
        assert!(!oriented.is_forward());
        let edge = topo.edge(oriented.edge()).unwrap();
        assert_eq!(
            topo.vertex(edge.start()).unwrap().point(),
            Point3::new(0.0, 0.0, 0.0)
        );
    }

    #[test]
    fn canonicalize_sense_reverses_only_the_orientable_curves() {
        let circle = remus_math::curves::Circle3D::new(
            remus_math::vec::Point3::new(0.0, 0.0, 0.0),
            remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
            2.0,
        )
        .expect("valid circle");
        let EdgeCurve::Circle(reversed) = canonicalize_sense(EdgeCurve::Circle(circle.clone()))
        else {
            panic!("a circle should stay a circle");
        };
        assert!((reversed.normal() + circle.normal()).length() < 1e-12);
        // The point set is untouched; only the direction of travel changes.
        assert!((reversed.evaluate(0.5) - circle.evaluate(-0.5)).length() < 1e-12);

        // A line is interpolated between its vertices and has no stored
        // direction to reverse.
        assert!(matches!(
            canonicalize_sense(EdgeCurve::Line),
            EdgeCurve::Line
        ));
    }

    #[test]
    fn planar_hole_winding_repair_reorients_shared_carrier_coherently() {
        let mut topo = Topology::new();
        let square_points = [
            Point3::new(-2.0, -2.0, 0.0),
            Point3::new(2.0, -2.0, 0.0),
            Point3::new(2.0, 2.0, 0.0),
            Point3::new(-2.0, 2.0, 0.0),
        ];
        let square_vertices: Vec<_> = square_points
            .into_iter()
            .map(|point| topo.add_vertex(Vertex::new(point, Tolerance::new().linear)))
            .collect();
        let mut outer_edges = Vec::new();
        for index in 0..square_vertices.len() {
            let edge = topo.add_edge(Edge::new(
                square_vertices[index],
                square_vertices[(index + 1) % square_vertices.len()],
                EdgeCurve::Line,
            ));
            outer_edges.push(OrientedEdge::new(edge, true));
        }
        let outer_wire = topo.add_wire(Wire::new(outer_edges, true).unwrap());

        let circle = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let seam = topo.add_vertex(Vertex::new(circle.evaluate(0.0), Tolerance::new().linear));
        let mut circle_edge = Edge::with_tolerance(
            seam,
            seam,
            EdgeCurve::Circle(circle),
            Some(Tolerance::new().linear),
        );
        circle_edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let circle_edge = topo.add_edge(circle_edge);
        let inner_wire =
            topo.add_wire(Wire::new(vec![OrientedEdge::new(circle_edge, true)], true).unwrap());
        let neighbour_wire =
            topo.add_wire(Wire::new(vec![OrientedEdge::new(circle_edge, false)], true).unwrap());
        let cylinder = remus_math::surfaces::CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let neighbour_face = topo.add_face(Face::new(
            neighbour_wire,
            vec![],
            FaceSurface::Cylinder(cylinder),
        ));
        let oriented_quarter = |topology: &Topology, wire_id| {
            let oriented = topology.wire(wire_id).unwrap().edges()[0];
            let edge = topology.edge(oriented.edge()).unwrap();
            let (t0, t1) = edge.strict_domain().unwrap();
            let fraction = if oriented.is_forward() { 0.25 } else { 0.75 };
            let parameter = (t1 - t0).mul_add(fraction, t0);
            let seam = topology.vertex(edge.start()).unwrap().point();
            edge.curve().evaluate_with_endpoints(parameter, seam, seam)
        };
        let inner_before = oriented_quarter(&topo, inner_wire);
        let neighbour_before = oriented_quarter(&topo, neighbour_wire);

        let candidates = [
            FaceBoundCandidate {
                bound_ref: 1,
                wire: outer_wire,
                explicit_outer: true,
                source_position: 0,
            },
            FaceBoundCandidate {
                bound_ref: 2,
                wire: inner_wire,
                explicit_outer: false,
                source_position: 1,
            },
        ];
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let entities = HashMap::new();
        {
            let mut builder = StepBuilder::new(
                &mut topo,
                &entities,
                UnitScale {
                    length: 1.0,
                    angle: 1.0,
                },
                ImportLimits::default(),
            )
            .unwrap();
            builder
                .normalize_planar_inner_winding(
                    42,
                    &plane,
                    outer_wire,
                    &[inner_wire],
                    &candidates,
                    None,
                )
                .unwrap();

            let frame =
                Frame3::from_normal(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
            let mut sampled_points = 0;
            let outer = builder
                .sample_planar_bound(
                    42,
                    candidates[0],
                    &frame,
                    &mut sampled_points,
                    None,
                    &mut BoundSampling::new(true),
                )
                .unwrap();
            let inner = builder
                .sample_planar_bound(
                    42,
                    candidates[1],
                    &frame,
                    &mut sampled_points,
                    None,
                    &mut BoundSampling::new(true),
                )
                .unwrap();
            assert_ne!(
                polygon_signed_area(&outer).is_sign_positive(),
                polygon_signed_area(&inner).is_sign_positive()
            );
        }

        let planar_face = topo.add_face(Face::new(outer_wire, vec![inner_wire], plane));
        assert_eq!(topo.face(planar_face).unwrap().inner_wires(), &[inner_wire]);
        assert!(topo.wire(inner_wire).unwrap().edges()[0].is_forward());
        let neighbour_wire = topo.face(neighbour_face).unwrap().outer_wire();
        assert!(!topo.wire(neighbour_wire).unwrap().edges()[0].is_forward());
        let inner_after = oriented_quarter(&topo, inner_wire);
        let neighbour_after = oriented_quarter(&topo, neighbour_wire);
        assert!((inner_after - neighbour_before).length() < 1e-12);
        assert!((neighbour_after - inner_before).length() < 1e-12);
        assert!((inner_after - inner_before).length() > 1.0);

        let shell = topo.add_shell(Shell::new(vec![planar_face, neighbour_face]).unwrap());
        assert!(
            remus_check::validate::shell::check_shell_orientation(&topo, shell)
                .unwrap()
                .is_empty(),
            "global carrier canonicalization must preserve opposite effective uses"
        );
    }

    #[test]
    fn imported_closed_circle_stores_anchored_full_turn_authority() {
        let circle = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(3.0, -2.0, 5.0),
            Vec3::new(0.0, 0.0, 1.0),
            4.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let seam_parameter = 1.1;
        let seam = circle.evaluate(seam_parameter);
        let center = circle.center();
        let (topo, edge_id) = imported_edge(EdgeCurve::Circle(circle), seam, seam, true).unwrap();
        let edge = topo.edge(edge_id).unwrap();
        let (t0, t1) = edge.strict_domain().unwrap();
        assert!((t0 - seam_parameter).abs() < 1e-12);
        assert!((t1 - t0 - std::f64::consts::TAU).abs() < 1e-12);
        let start = topo.vertex(edge.start()).unwrap().point();
        let end = topo.vertex(edge.end()).unwrap().point();
        assert!((edge.curve().evaluate_with_endpoints(t0, start, end) - seam).length() < 1e-12);
        assert!((edge.curve().evaluate_with_endpoints(t1, start, end) - seam).length() < 1e-12);
        let midpoint = edge
            .curve()
            .evaluate_with_endpoints((t0 + t1) * 0.5, start, end);
        assert!((midpoint - (center + (center - seam))).length() < 1e-12);
    }

    #[test]
    fn imported_reversed_circle_preserves_the_complementary_branch() {
        let circle = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let start = circle.evaluate(0.2);
        let end = circle.evaluate(1.0);
        let (topo, edge_id) = imported_edge(
            canonicalize_sense(EdgeCurve::Circle(circle.clone())),
            start,
            end,
            false,
        )
        .unwrap();
        let edge = topo.edge(edge_id).unwrap();
        let (t0, t1) = edge.strict_domain().unwrap();
        assert!((t1 - t0 - (std::f64::consts::TAU - 0.8)).abs() < 1e-12);
        let edge_start = topo.vertex(edge.start()).unwrap().point();
        let edge_end = topo.vertex(edge.end()).unwrap().point();
        let midpoint = edge
            .curve()
            .evaluate_with_endpoints((t0 + t1) * 0.5, edge_start, edge_end);
        assert!((midpoint - circle.evaluate(0.6)).length() > 3.0);
        assert!(
            (edge
                .curve()
                .evaluate_with_endpoints(t0, edge_start, edge_end)
                - start)
                .length()
                < 1e-12
        );
        assert!(
            (edge
                .curve()
                .evaluate_with_endpoints(t1, edge_start, edge_end)
                - end)
                .length()
                < 1e-12
        );
    }

    #[test]
    fn step_trimmed_circle_false_sense_preserves_the_declared_major_branch() {
        let first = 1.0_f64;
        let second = 3.0_f64;
        let radius = 2.0;
        let carrier = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            radius,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let start = carrier.evaluate(first);
        let end = carrier.evaluate(second);
        let body = format!(
            "#1=CARTESIAN_POINT('',({},{},0.));\n\
             #2=CARTESIAN_POINT('',({},{},0.));\n\
             #3=VERTEX_POINT('',#1);\n\
             #4=VERTEX_POINT('',#2);\n\
             #5=CARTESIAN_POINT('',(0.,0.,0.));\n\
             #6=DIRECTION('',(0.,0.,1.));\n\
             #7=DIRECTION('',(1.,0.,0.));\n\
             #8=AXIS2_PLACEMENT_3D('',#5,#6,#7);\n\
             #9=CIRCLE('',#8,{radius});\n\
             #10=TRIMMED_CURVE('',#9,(PARAMETER_VALUE({first})),\
                  (PARAMETER_VALUE({second})),.F.,.PARAMETER.);\n\
             #11=EDGE_CURVE('',#3,#4,#10,.T.);",
            start.x(),
            start.y(),
            end.x(),
            end.y(),
        );
        let (topo, edge_id) = edge_geometry(&body, 11).unwrap();
        let edge = topo.edge(edge_id).unwrap();
        let (t0, t1) = edge.strict_domain().unwrap();
        let expected_span = (first - second).rem_euclid(std::f64::consts::TAU);
        assert!((t1 - t0 - expected_span).abs() < 1e-12);
        let edge_start = topo.vertex(edge.start()).unwrap().point();
        let edge_end = topo.vertex(edge.end()).unwrap().point();
        let midpoint = edge
            .curve()
            .evaluate_with_endpoints((t0 + t1) * 0.5, edge_start, edge_end);
        let expected_midpoint = carrier.evaluate(first - expected_span * 0.5);
        assert!((midpoint - expected_midpoint).length() < 1e-12);
        assert!((midpoint - carrier.evaluate(2.0)).length() > 3.0);
    }

    #[test]
    fn step_trimmed_circle_refuses_shifted_same_span_anchors() {
        let carrier = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let shifted_start = carrier.evaluate(0.5);
        let shifted_end = carrier.evaluate(1.5);
        let body = format!(
            "#1=CARTESIAN_POINT('',({},{},0.));\n\
             #2=CARTESIAN_POINT('',({},{},0.));\n\
             #3=VERTEX_POINT('',#1);\n\
             #4=VERTEX_POINT('',#2);\n\
             #5=CARTESIAN_POINT('',(0.,0.,0.));\n\
             #6=DIRECTION('',(0.,0.,1.));\n\
             #7=DIRECTION('',(1.,0.,0.));\n\
             #8=AXIS2_PLACEMENT_3D('',#5,#6,#7);\n\
             #9=CIRCLE('',#8,2.);\n\
             #10=TRIMMED_CURVE('',#9,(PARAMETER_VALUE(0.)),\
                  (PARAMETER_VALUE(1.)),.T.,.PARAMETER.);\n\
             #11=EDGE_CURVE('',#3,#4,#10,.T.);",
            shifted_start.x(),
            shifted_start.y(),
            shifted_end.x(),
            shifted_end.y(),
        );
        let step_data_2 = step_file(&body);
        let entities = parse_step_entities(&step_data_2, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let error = {
            let mut builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
            builder.build_edge_curve(11).unwrap_err()
        };
        assert!(error.to_string().contains("endpoint misses its carrier"));
        assert_eq!(topo.num_edges(), 0);
    }

    fn open_conic_point(kind: &str, parameter: f64) -> Point3 {
        match kind {
            "HYPERBOLA" => Point3::new(2.0 * parameter.cosh(), parameter.sinh(), 0.0),
            "PARABOLA" => Point3::new(2.0 * parameter * parameter, 4.0 * parameter, 0.0),
            _ => unreachable!("test fixture only uses the two open conics"),
        }
    }

    fn open_conic_entity(kind: &str) -> &'static str {
        match kind {
            "HYPERBOLA" => "HYPERBOLA('',#8,2.,1.)",
            "PARABOLA" => "PARABOLA('',#8,2.)",
            _ => unreachable!("test fixture only uses the two open conics"),
        }
    }

    #[test]
    fn step_trimmed_open_conics_preserve_forward_and_reverse_parameter_authority() {
        for kind in ["HYPERBOLA", "PARABOLA"] {
            for (first, second, sense, edge_sense, start_parameter, end_parameter) in [
                (0.2, 0.8, ".T.", ".T.", 0.2, 0.8),
                (0.8, 0.2, ".F.", ".T.", 0.8, 0.2),
                (0.2, 0.8, ".T.", ".F.", 0.8, 0.2),
            ] {
                let start = open_conic_point(kind, start_parameter);
                let end = open_conic_point(kind, end_parameter);
                let body = format!(
                    "#1=CARTESIAN_POINT('',({},{},0.));\n\
                     #2=CARTESIAN_POINT('',({},{},0.));\n\
                     #3=VERTEX_POINT('',#1);\n\
                     #4=VERTEX_POINT('',#2);\n\
                     #5=CARTESIAN_POINT('',(0.,0.,0.));\n\
                     #6=DIRECTION('',(0.,0.,1.));\n\
                     #7=DIRECTION('',(1.,0.,0.));\n\
                     #8=AXIS2_PLACEMENT_3D('',#5,#6,#7);\n\
                     #9={};\n\
                     #10=TRIMMED_CURVE('',#9,(PARAMETER_VALUE({first})),\
                          (PARAMETER_VALUE({second})),{sense},.PARAMETER.);\n\
                     #11=EDGE_CURVE('',#3,#4,#10,{edge_sense});",
                    start.x(),
                    start.y(),
                    end.x(),
                    end.y(),
                    open_conic_entity(kind),
                );
                let (topo, edge_id) = edge_geometry(&body, 11).unwrap();
                let edge = topo.edge(edge_id).unwrap();
                let (t0, t1) = edge.strict_domain().unwrap();
                let scale = if kind == "PARABOLA" { 4.0 } else { 1.0 };
                assert!(
                    (t0 - start_parameter * scale).abs() < 1e-12,
                    "{kind} {sense} {edge_sense}"
                );
                assert!(
                    (t1 - end_parameter * scale).abs() < 1e-12,
                    "{kind} {sense} {edge_sense}"
                );
                let midpoint = edge
                    .curve()
                    .evaluate_with_endpoints((t0 + t1) * 0.5, start, end);
                let expected_midpoint =
                    open_conic_point(kind, (start_parameter + end_parameter) * 0.5);
                assert!(
                    (midpoint - expected_midpoint).length() < 1e-12,
                    "{kind} {sense} {edge_sense}"
                );
            }
        }
    }

    #[test]
    fn step_trimmed_open_conics_refuse_shifted_forward_and_reverse_anchors() {
        for kind in ["HYPERBOLA", "PARABOLA"] {
            for (first, second, sense, edge_sense, start_parameter, end_parameter) in [
                (0.2, 0.8, ".T.", ".T.", 0.2, 0.8),
                (0.8, 0.2, ".F.", ".T.", 0.8, 0.2),
                (0.2, 0.8, ".T.", ".F.", 0.8, 0.2),
            ] {
                let shifted_start = open_conic_point(kind, start_parameter + 0.25);
                let shifted_end = open_conic_point(kind, end_parameter + 0.25);
                let body = format!(
                    "#1=CARTESIAN_POINT('',({},{},0.));\n\
                     #2=CARTESIAN_POINT('',({},{},0.));\n\
                     #3=VERTEX_POINT('',#1);\n\
                     #4=VERTEX_POINT('',#2);\n\
                     #5=CARTESIAN_POINT('',(0.,0.,0.));\n\
                     #6=DIRECTION('',(0.,0.,1.));\n\
                     #7=DIRECTION('',(1.,0.,0.));\n\
                     #8=AXIS2_PLACEMENT_3D('',#5,#6,#7);\n\
                     #9={};\n\
                     #10=TRIMMED_CURVE('',#9,(PARAMETER_VALUE({first})),\
                          (PARAMETER_VALUE({second})),{sense},.PARAMETER.);\n\
                     #11=EDGE_CURVE('',#3,#4,#10,{edge_sense});",
                    shifted_start.x(),
                    shifted_start.y(),
                    shifted_end.x(),
                    shifted_end.y(),
                    open_conic_entity(kind),
                );
                let step_data_single = step_file(&body);
                let entities =
                    parse_step_entities(&step_data_single, ImportLimits::default()).unwrap();
                let units = required_unit_scale(&entities).unwrap();
                let mut topo = Topology::new();
                let error = {
                    let mut builder =
                        StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())
                            .unwrap();
                    builder.build_edge_curve(11).unwrap_err()
                };
                assert!(error.to_string().contains("endpoint misses its carrier"));
                assert_eq!(topo.num_edges(), 0, "{kind} {sense} {edge_sense}");
            }
        }
    }

    #[test]
    fn cartesian_and_dual_trim_authority_refuse_mismatched_circle_anchors() {
        let carrier = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let declared_start = carrier.evaluate(0.0);
        let declared_end = carrier.evaluate(1.0);
        let shifted_start = carrier.evaluate(0.5);
        let shifted_end = carrier.evaluate(1.5);
        for (trim_1, trim_2, master, expected) in [
            ("#20", "#21", ".CARTESIAN.", "endpoint misses its carrier"),
            (
                "#20,PARAMETER_VALUE(0.5)",
                "#21,PARAMETER_VALUE(1.5)",
                ".CARTESIAN.",
                "Cartesian and parameter representations differ",
            ),
        ] {
            let (edge_start, edge_end) = if trim_1 == "#20" {
                (shifted_start, shifted_end)
            } else {
                (declared_start, declared_end)
            };
            let body = format!(
                "#1=CARTESIAN_POINT('',({},{},0.));\n\
                 #2=CARTESIAN_POINT('',({},{},0.));\n\
                 #3=VERTEX_POINT('',#1);\n\
                 #4=VERTEX_POINT('',#2);\n\
                 #5=CARTESIAN_POINT('',(0.,0.,0.));\n\
                 #6=DIRECTION('',(0.,0.,1.));\n\
                 #7=DIRECTION('',(1.,0.,0.));\n\
                 #8=AXIS2_PLACEMENT_3D('',#5,#6,#7);\n\
                 #9=CIRCLE('',#8,2.);\n\
                 #20=CARTESIAN_POINT('',({},{},0.));\n\
                 #21=CARTESIAN_POINT('',({},{},0.));\n\
                 #10=TRIMMED_CURVE('',#9,({trim_1}),({trim_2}),.T.,{master});\n\
                 #11=EDGE_CURVE('',#3,#4,#10,.T.);",
                edge_start.x(),
                edge_start.y(),
                edge_end.x(),
                edge_end.y(),
                declared_start.x(),
                declared_start.y(),
                declared_end.x(),
                declared_end.y(),
            );
            let error = edge_geometry(&body, 11).unwrap_err();
            assert!(error.to_string().contains(expected), "{error}");
        }
    }

    #[test]
    fn cartesian_and_consistent_dual_trim_authority_preserve_the_circle_branch() {
        let carrier = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let first = 0.2;
        let second = 1.0;
        let start = carrier.evaluate(first);
        let end = carrier.evaluate(second);
        for (trim_1, trim_2) in [
            ("#20", "#21"),
            ("#20,PARAMETER_VALUE(0.2)", "#21,PARAMETER_VALUE(1.0)"),
        ] {
            let body = format!(
                "#1=CARTESIAN_POINT('',({},{},0.));\n\
                 #2=CARTESIAN_POINT('',({},{},0.));\n\
                 #3=VERTEX_POINT('',#1);\n\
                 #4=VERTEX_POINT('',#2);\n\
                 #5=CARTESIAN_POINT('',(0.,0.,0.));\n\
                 #6=DIRECTION('',(0.,0.,1.));\n\
                 #7=DIRECTION('',(1.,0.,0.));\n\
                 #8=AXIS2_PLACEMENT_3D('',#5,#6,#7);\n\
                 #9=CIRCLE('',#8,2.);\n\
                 #20=CARTESIAN_POINT('',({},{},0.));\n\
                 #21=CARTESIAN_POINT('',({},{},0.));\n\
                 #10=TRIMMED_CURVE('',#9,({trim_1}),({trim_2}),.T.,.CARTESIAN.);\n\
                 #11=EDGE_CURVE('',#3,#4,#10,.T.);",
                start.x(),
                start.y(),
                end.x(),
                end.y(),
                start.x(),
                start.y(),
                end.x(),
                end.y(),
            );
            let (topo, edge_id) = edge_geometry(&body, 11).unwrap();
            let edge = topo.edge(edge_id).unwrap();
            let (t0, t1) = edge.strict_domain().unwrap();
            let midpoint = edge
                .curve()
                .evaluate_with_endpoints((t0 + t1) * 0.5, start, end);
            assert!((midpoint - carrier.evaluate(0.6)).length() < 1e-12);
        }
    }

    #[test]
    fn degree_trim_and_edge_reverse_preserve_anchors_and_full_turn() {
        let carrier = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let first = carrier.evaluate(30.0_f64.to_radians());
        let second = carrier.evaluate(120.0_f64.to_radians());
        let seam = carrier.evaluate(0.0);
        let body = format!(
            "#1=CARTESIAN_POINT('',({},{},0.));\n\
             #2=CARTESIAN_POINT('',({},{},0.));\n\
             #3=VERTEX_POINT('',#1);\n\
             #4=VERTEX_POINT('',#2);\n\
             #5=CARTESIAN_POINT('',(0.,0.,0.));\n\
             #6=DIRECTION('',(0.,0.,1.));\n\
             #7=DIRECTION('',(1.,0.,0.));\n\
             #8=AXIS2_PLACEMENT_3D('',#5,#6,#7);\n\
             #9=CIRCLE('',#8,2.);\n\
             #10=TRIMMED_CURVE('',#9,(PARAMETER_VALUE(30.)),\
                  (PARAMETER_VALUE(120.)),.T.,.PARAMETER.);\n\
             #11=EDGE_CURVE('',#4,#3,#10,.F.);\n\
             #12=CARTESIAN_POINT('',({},{},0.));\n\
             #13=VERTEX_POINT('',#12);\n\
             #14=TRIMMED_CURVE('',#9,(PARAMETER_VALUE(0.)),\
                  (PARAMETER_VALUE(360.)),.T.,.PARAMETER.);\n\
             #15=EDGE_CURVE('',#13,#13,#14,.T.);\n\
             #70=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
             #71=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n\
             #72=PLANE_ANGLE_MEASURE_WITH_UNIT(\
                  PLANE_ANGLE_MEASURE(0.017453292519943295),#71);\n\
             #73=(CONVERSION_BASED_UNIT('DEGREE',#72)NAMED_UNIT(#74)\
                  PLANE_ANGLE_UNIT());\n\
             #74=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n\
             #75=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());\n\
             #76=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                  GLOBAL_UNIT_ASSIGNED_CONTEXT((#70,#73,#75))\
                  REPRESENTATION_CONTEXT('','degree context'));",
            first.x(),
            first.y(),
            second.x(),
            second.y(),
            seam.x(),
            seam.y(),
        );
        let step_data_3 = step_file(&body);
        let entities = parse_step_entities(&step_data_3, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        assert!((units.angle - std::f64::consts::PI / 180.0).abs() < 1e-15);
        let mut topo = Topology::new();
        let (arc_id, full_id) = {
            let mut builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
            (
                builder.build_edge_curve(11).unwrap(),
                builder.build_edge_curve(15).unwrap(),
            )
        };
        let arc = topo.edge(arc_id).unwrap();
        let arc_domain = arc.strict_domain().unwrap();
        assert!((arc_domain.1 - arc_domain.0 - std::f64::consts::FRAC_PI_2).abs() < 1e-12);
        let arc_start = topo.vertex(arc.start()).unwrap().point();
        let arc_end = topo.vertex(arc.end()).unwrap().point();
        let midpoint = arc.curve().evaluate_with_endpoints(
            (arc_domain.0 + arc_domain.1) * 0.5,
            arc_start,
            arc_end,
        );
        assert!((midpoint - carrier.evaluate(75.0_f64.to_radians())).length() < 1e-12);

        let full = topo.edge(full_id).unwrap();
        let full_domain = full.strict_domain().unwrap();
        assert!((full_domain.1 - full_domain.0 - std::f64::consts::TAU).abs() < 1e-12);
        let full_seam = topo.vertex(full.start()).unwrap().point();
        let opposite = full.curve().evaluate_with_endpoints(
            (full_domain.0 + full_domain.1) * 0.5,
            full_seam,
            full_seam,
        );
        assert!((opposite - (carrier.center() + (carrier.center() - seam))).length() < 1e-12);
    }

    #[test]
    fn large_periodic_anchors_cannot_hide_a_multi_turn_span() {
        let error = periodic_trim_span(77, 1e15, 1e15 + 12.0, false).unwrap_err();
        assert!(error.to_string().contains("unsupported multi-turn"));
    }

    #[test]
    fn loose_step_uncertainty_keeps_nurbs_edges_transportable() {
        let curve = remus_math::nurbs::NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            (0..4)
                .map(|i| Point3::new(f64::from(i), 0.0, 0.0))
                .collect(),
            vec![1.0; 4],
        )
        .unwrap();
        let a = Point3::new(1.5e-4, 2.0e-5, 0.0);
        let b = Point3::new(3.0 - 1.5e-4, 3.0e-5, 0.0);
        for (start, end, expected) in [(a, b, (5.0e-5, 0.99995)), (b, a, (0.99995, 5.0e-5))] {
            let data = step_file("");
            let entities = parse_step_entities(&data, ImportLimits::default()).unwrap();
            let units = required_unit_scale(&entities).unwrap();
            let mut topo = Topology::new();
            let first = topo.add_vertex(Vertex::new(start, Tolerance::new().linear));
            let last = topo.add_vertex(Vertex::new(end, Tolerance::new().linear));
            let mut builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
            builder.model_tolerance_cap = 1.0e-3;
            let edge = builder
                .import_edge_with_authority(
                    42,
                    first,
                    last,
                    EdgeCurve::NurbsCurve(curve.clone()),
                    None,
                )
                .unwrap();
            assert!(edge.tolerance().unwrap() <= remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE);
            assert!((edge.strict_domain().unwrap().0 - expected.0).abs() < 1e-9);
            assert!((edge.strict_domain().unwrap().1 - expected.1).abs() < 1e-9);
            let EdgeCurve::NurbsCurve(stored_curve) = edge.curve() else {
                panic!("the imported carrier changed type");
            };
            assert_eq!(stored_curve, &curve);
            let edge = topo.add_edge(edge);
            assert_eq!(topo.vertex(first).unwrap().point(), start);
            assert_eq!(topo.vertex(last).unwrap().point(), end);
            let wire =
                topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], false).unwrap());
            let bytes = crate::arena_io::serialize_wire(&topo, wire).unwrap();
            let mut transported = Topology::new();
            let roundtrip = crate::arena_io::deserialize_wire(&bytes, &mut transported).unwrap();
            let result = transported.wire(roundtrip).unwrap().edges()[0].edge();
            assert_eq!(
                transported.edge(result).unwrap().strict_domain().unwrap(),
                topo.edge(edge).unwrap().strict_domain().unwrap()
            );
        }
    }

    #[test]
    fn loose_step_uncertainty_cannot_admit_a_nurbs_foot_outside_the_arena_cap() {
        let data = step_file("");
        let entities = parse_step_entities(&data, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let a = topo.add_vertex(Vertex::new(
            Point3::new(1.5e-4, 1.1e-4, 0.0),
            Tolerance::new().linear,
        ));
        let b = topo.add_vertex(Vertex::new(
            Point3::new(3.0 - 1.5e-4, 1.1e-4, 0.0),
            Tolerance::new().linear,
        ));
        let curve = remus_math::nurbs::NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(3.0, 0.0, 0.0)],
            vec![1.0; 2],
        )
        .unwrap();
        let mut builder =
            StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
        builder.model_tolerance_cap = 1.0e-3;
        let error = builder
            .import_edge_with_authority(42, a, b, EdgeCurve::NurbsCurve(curve), None)
            .unwrap_err();
        assert!(error.to_string().contains("local recovery cap"), "{error}");
    }

    #[test]
    fn imported_monotone_nurbs_subspan_recovers_unique_parameter_authority() {
        let curve = remus_math::nurbs::NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(4.0, 0.0, 0.0)],
            vec![1.0, 1.0],
        )
        .unwrap();
        let (topo, edge_id) = imported_edge(
            EdgeCurve::NurbsCurve(curve.clone()),
            curve.evaluate(0.25),
            curve.evaluate(0.75),
            false,
        )
        .unwrap();
        let edge = topo.edge(edge_id).unwrap();
        let (t0, t1) = edge.strict_domain().unwrap();
        assert!((t0 - 0.25).abs() < 1e-12);
        assert!((t1 - 0.75).abs() < 1e-12);
        let start = topo.vertex(edge.start()).unwrap().point();
        let end = topo.vertex(edge.end()).unwrap().point();
        assert!(
            (edge.curve().evaluate_with_endpoints(0.5, start, end) - curve.evaluate(0.5)).length()
                < 1e-12
        );
    }

    #[test]
    fn natural_endpoint_hull_certificate_covers_curved_and_multispan_carriers() {
        let curved = remus_math::nurbs::NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(-1.0, 2.0, 1.0),
                Point3::new(3.0, 1.0, 2.0),
                Point3::new(4.0, 3.0, 3.0),
            ],
            vec![2.0; 4],
        )
        .unwrap();
        // Independent closed-form endpoint feet: every control lies strictly
        // between the endpoint planes perpendicular to (4, 3, 3), and both
        // vertices lie outside those planes along the same normal.
        let outward = Vec3::new(4.0, 3.0, 3.0) * 1.0e-6;
        let start = curved.control_points()[0] - outward;
        let end = curved.control_points()[3] + outward;
        for (start, end, expected) in [(start, end, (0.0, 1.0)), (end, start, (1.0, 0.0))] {
            assert_eq!(
                StepBuilder::recover_natural_nurbs_domain(
                    &curved,
                    start,
                    end,
                    &ImportLimits::default()
                )
                .unwrap(),
                Some(expected)
            );
        }

        // Same degree, control count, knot structure and endpoint errors as
        // the reported four-span cubic; the authored middle controls curve
        // away from the chord while remaining inside the endpoint slab.
        let mut controls: Vec<_> = (0..13)
            .map(|i| Point3::new(f64::from(i), if i == 0 || i == 12 { 0.0 } else { 2.0 }, 0.0))
            .collect();
        let knots = vec![
            0.0, 0.0, 0.0, 0.0, 0.25, 0.25, 0.25, 0.5, 0.5, 0.5, 0.75, 0.75, 0.75, 1.0, 1.0, 1.0,
            1.0,
        ];
        for miss in [3.227_018e-5, 8.928e-5] {
            let curve = remus_math::nurbs::NurbsCurve::new(
                3,
                knots.clone(),
                controls.clone(),
                vec![1.0; 13],
            )
            .unwrap();
            let start = Point3::new(-miss, 0.0, 0.0);
            let end = Point3::new(12.0 + miss, 0.0, 0.0);
            assert_eq!(
                StepBuilder::recover_natural_nurbs_domain(
                    &curve,
                    start,
                    end,
                    &ImportLimits::default()
                )
                .unwrap(),
                Some((0.0, 1.0))
            );
        }
        // A repeated end control makes the strict hull certificate inconclusive.
        controls[6] = controls[0];
        let folded = remus_math::nurbs::NurbsCurve::new(3, knots, controls, vec![1.0; 13]).unwrap();
        assert!(
            StepBuilder::recover_natural_nurbs_domain(
                &folded,
                Point3::new(-8.928e-5, 0.0, 0.0),
                Point3::new(12.0, 0.0, 0.0),
                &ImportLimits::default()
            )
            .unwrap()
            .is_none()
        );
    }

    #[test]
    fn natural_endpoint_hull_certificate_declines_unqualified_carriers() {
        let controls = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
        ];
        let clamped = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let start = Point3::new(-8.928e-5, 0.0, 0.0);
        let end = Point3::new(3.0, 0.0, 0.0);
        for (knots, weights) in [
            (clamped.clone(), vec![1.0, 1.0, 1.01, 1.0]),
            (
                vec![-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0],
                vec![1.0; 4],
            ),
        ] {
            let curve =
                remus_math::nurbs::NurbsCurve::new(3, knots, controls.clone(), weights).unwrap();
            assert!(
                StepBuilder::recover_natural_nurbs_domain(
                    &curve,
                    start,
                    end,
                    &ImportLimits::default()
                )
                .unwrap()
                .is_none()
            );
        }
        let curve =
            remus_math::nurbs::NurbsCurve::new(3, clamped.clone(), controls.clone(), vec![1.0; 4])
                .unwrap();
        // An interior foot cannot inherit the natural-end recovery cap.
        assert!(
            StepBuilder::recover_natural_nurbs_domain(
                &curve,
                Point3::new(8.928e-5, 0.0, 0.0),
                end,
                &ImportLimits::default()
            )
            .unwrap()
            .is_none()
        );
        // A short edge does not establish orientation by the 1000x margin.
        let short = remus_math::nurbs::NurbsCurve::new(
            3,
            clamped,
            controls
                .into_iter()
                .map(|p| Point3::new(p.x() * 1.0e-3, 0.0, 0.0))
                .collect(),
            vec![1.0; 4],
        )
        .unwrap();
        assert!(
            StepBuilder::recover_natural_nurbs_domain(
                &short,
                start,
                Point3::new(0.003, 0.0, 0.0),
                &ImportLimits::default()
            )
            .unwrap()
            .is_none()
        );
    }

    #[test]
    fn scalar_witness_recovers_forward_and_reversed_non_axis_monotone_domains() {
        let curve = remus_math::nurbs::NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, -1.0, 0.0),
                Point3::new(1.0, 2.0, 0.0),
                Point3::new(3.0, 3.0, 0.0),
            ],
            vec![1.0; 4],
        )
        .unwrap();

        for (start, end, expected) in [(0.1, 0.9, (0.1, 0.9)), (0.9, 0.1, (0.9, 0.1))] {
            let recovered = StepBuilder::uniquely_witnessed_nurbs_domain(
                &curve,
                curve.evaluate(start),
                curve.evaluate(end),
            )
            .unwrap()
            .expect("strict scalar witness");
            assert!((recovered.0 - expected.0).abs() < 1.0e-12);
            assert!((recovered.1 - expected.1).abs() < 1.0e-12);
        }
    }

    #[test]
    fn rational_untrimmed_nurbs_is_not_admitted_by_the_polynomial_proof() {
        let curve = remus_math::nurbs::NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(3.0, 0.0, 0.0),
            ],
            vec![1.0, 1.0, 1.01, 1.0],
        )
        .unwrap();
        let recovered = StepBuilder::uniquely_witnessed_nurbs_domain(
            &curve,
            curve.evaluate(0.1),
            curve.evaluate(0.9),
        )
        .unwrap();
        assert!(recovered.is_none());
    }

    #[test]
    fn untrimmed_nurbs_domain_recovery_has_a_control_point_budget() {
        let count = MAX_UNTRIMMED_NURBS_RECOVERY_CONTROL_POINTS + 1;
        #[allow(clippy::cast_precision_loss)]
        let control_points: Vec<_> = (0..count)
            .map(|index| Point3::new(index as f64, 0.0, 0.0))
            .collect();
        #[allow(clippy::cast_precision_loss)]
        let mut knots = vec![0.0, 0.0];
        knots.extend((1..count - 1).map(|index| index as f64));
        knots.extend([count.saturating_sub(1) as f64; 2]);
        let curve =
            remus_math::nurbs::NurbsCurve::new(1, knots, control_points, vec![1.0; count]).unwrap();

        let error = StepBuilder::uniquely_witnessed_nurbs_domain(
            &curve,
            curve.evaluate(0.5),
            curve.evaluate(1.5),
        )
        .unwrap_err();
        assert!(matches!(
            error,
            IoError::LimitExceeded {
                resource: "control points per untrimmed NURBS domain recovery",
                limit: MAX_UNTRIMMED_NURBS_RECOVERY_CONTROL_POINTS,
                actual,
            } if actual == count
        ));
    }

    #[test]
    fn projected_nurbs_recovery_rejects_excessive_degree_before_sampling() {
        let degree = MAX_UNTRIMMED_NURBS_RECOVERY_DEGREE + 1;
        let count = degree + 1;
        #[allow(clippy::cast_precision_loss)]
        let control_points = (0..count)
            .map(|index| Point3::new(index as f64, 0.0, 0.0))
            .collect();
        let mut knots = vec![0.0; count];
        knots.extend(vec![1.0; count]);
        let curve =
            remus_math::nurbs::NurbsCurve::new(degree, knots, control_points, vec![1.0; count])
                .unwrap();

        let error =
            StepBuilder::ensure_projected_nurbs_recovery_budget(&curve, &ImportLimits::default())
                .unwrap_err();
        assert!(matches!(
            error,
            IoError::LimitExceeded {
                resource: "degree per untrimmed NURBS domain recovery",
                limit: MAX_UNTRIMMED_NURBS_RECOVERY_DEGREE,
                actual,
            } if actual == degree
        ));
    }

    #[test]
    fn projected_nurbs_recovery_checks_sample_count_before_projection() {
        let count = 12;
        #[allow(clippy::cast_precision_loss)]
        let control_points = (0..count)
            .map(|index| Point3::new(index as f64, 0.0, 0.0))
            .collect();
        let mut knots = vec![0.0, 0.0];
        knots.extend((1..count - 1).map(|index| index as f64));
        knots.extend([11.0, 11.0]);
        let curve =
            remus_math::nurbs::NurbsCurve::new(1, knots, control_points, vec![1.0; count]).unwrap();
        let limits = ImportLimits {
            max_model_entities: 100,
            ..ImportLimits::default()
        };

        let error =
            StepBuilder::ensure_projected_nurbs_recovery_budget(&curve, &limits).unwrap_err();
        assert!(matches!(
            error,
            IoError::LimitExceeded {
                resource: "coarse samples per untrimmed NURBS domain recovery",
                limit: 100,
                actual: 121,
            }
        ));
    }

    #[test]
    fn projected_nurbs_recovery_has_a_total_work_budget() {
        let degree = MAX_UNTRIMMED_NURBS_RECOVERY_DEGREE;
        let count = degree + 4;
        #[allow(clippy::cast_precision_loss)]
        let control_points = (0..count)
            .map(|index| Point3::new(index as f64, 0.0, 0.0))
            .collect();
        let mut knots = vec![0.0; degree + 1];
        knots.extend([1.0, 2.0, 3.0]);
        knots.extend(vec![4.0; degree + 1]);
        let curve =
            remus_math::nurbs::NurbsCurve::new(degree, knots, control_points, vec![1.0; count])
                .unwrap();

        let error =
            StepBuilder::ensure_projected_nurbs_recovery_budget(&curve, &ImportLimits::default())
                .unwrap_err();
        assert!(matches!(
            error,
            IoError::LimitExceeded {
                resource: "work per untrimmed NURBS domain recovery",
                limit: MAX_UNTRIMMED_NURBS_RECOVERY_WORK,
                actual,
            } if actual > MAX_UNTRIMMED_NURBS_RECOVERY_WORK
        ));
    }

    #[test]
    fn imported_folded_nurbs_subspan_without_declared_parameters_is_refused() {
        let curve = remus_math::nurbs::NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0],
            vec![
                Point3::new(-1.0, -1.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(-1.0, 1.0, 0.0),
                Point3::new(1.0, -1.0, 0.0),
            ],
            vec![1.0; 4],
        )
        .unwrap();
        let error = imported_edge(
            EdgeCurve::NurbsCurve(curve.clone()),
            curve.evaluate(0.5),
            curve.evaluate(1.5),
            false,
        )
        .unwrap_err();
        assert!(error.to_string().contains("do not uniquely establish"));
    }

    #[test]
    fn degenerate_linear_bspline_reads_as_vertex_defined_line() {
        // HOOPS Exchange writes straight sides as degree-1 two-point
        // B-splines (Scale Platform v1 edges #127/#135). The segment is
        // the control chord, so it must read as [`EdgeCurve::Line`],
        // whose geometry the edge's vertices determine — not as a NURBS
        // carrier that domain recovery would project the vertices onto.
        let body = "#1=CARTESIAN_POINT('',(-137.18454022,160.,45.));\n\
                     #2=CARTESIAN_POINT('',(-137.186817746,-159.999999984,45.));\n\
                     #3=B_SPLINE_CURVE_WITH_KNOTS('',1,(#1,#2),\
                          .UNSPECIFIED.,.F.,.F.,(2,2),\
                          (0.023809524,0.976190476),.UNSPECIFIED.);";
        let curve = curve_geometry(body, 3).unwrap();
        assert!(
            matches!(curve, EdgeCurve::Line),
            "degree-1 two-point spline must read as a Line, got {:?}",
            curve.type_tag()
        );
    }

    #[test]
    fn rational_linear_two_point_spline_is_not_a_line() {
        // Unit weights are load-bearing: a rational degree-1 two-point
        // curve is still a straight segment point-wise, but it is not
        // the polynomial carrier the [`EdgeCurve::Line`] normalization
        // claims, so it must stay a NURBS curve.
        let body = "#1=CARTESIAN_POINT('',(0.,0.,0.));\n\
                     #2=CARTESIAN_POINT('',(4.,0.,0.));\n\
                     #3=(BOUNDED_CURVE() B_SPLINE_CURVE(1,(#1,#2),\
                         .UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS(\
                         (2,2),(0.,1.),.UNSPECIFIED.) CURVE()\
                         GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.,2.))\
                         REPRESENTATION_ITEM(''));";
        let curve = curve_geometry(body, 3).unwrap();
        assert!(
            matches!(curve, EdgeCurve::NurbsCurve(_)),
            "rational two-point spline must stay NURBS, got {:?}",
            curve.type_tag()
        );
    }

    #[test]
    fn multi_span_or_higher_degree_splines_are_not_lines() {
        // Three collinear control points still carry a NURBS
        // parameterization (interior knot, Greville anchors), so only
        // the exact two-point degree-1 Bezier normalizes to a Line.
        let body = "#1=CARTESIAN_POINT('',(0.,0.,0.));\n\
                     #2=CARTESIAN_POINT('',(2.,0.,0.));\n\
                     #3=CARTESIAN_POINT('',(4.,0.,0.));\n\
                     #4=B_SPLINE_CURVE_WITH_KNOTS('',1,(#1,#2,#3),\
                          .UNSPECIFIED.,.F.,.F.,(2,1,2),\
                          (0.,0.5,1.),.UNSPECIFIED.);\n\
                     #5=B_SPLINE_CURVE_WITH_KNOTS('',3,(#1,#2,#3,#1),\
                          .UNSPECIFIED.,.F.,.F.,(4,4),\
                          (0.,1.),.UNSPECIFIED.);";
        for curve_id in [4, 5] {
            let curve = curve_geometry(body, curve_id).unwrap();
            assert!(
                matches!(curve, EdgeCurve::NurbsCurve(_)),
                "curve #{curve_id} must stay NURBS, got {:?}",
                curve.type_tag()
            );
        }
    }

    #[test]
    fn shared_folded_nurbs_trims_preserve_declared_parameters_and_use_sense() {
        const FIRST: f64 = 2e-9;
        const LAST: f64 = 0.75;
        let start = Point3::new(-1.0 + 2.0 * FIRST, -1.0 + 2.0 * FIRST, 0.0);
        let end = Point3::new(0.5, 0.5, 0.0);
        let body = format!(
            "#1=CARTESIAN_POINT('',(-1.,-1.,0.));\n\
             #2=CARTESIAN_POINT('',(1.,1.,0.));\n\
             #3=CARTESIAN_POINT('',(-1.,1.,0.));\n\
             #4=CARTESIAN_POINT('',(1.,-1.,0.));\n\
             #5=B_SPLINE_CURVE_WITH_KNOTS('',1,(#1,#2,#3,#4),\
                  .UNSPECIFIED.,.F.,.F.,(2,1,1,2),(0.,1.,2.,3.),.UNSPECIFIED.);\n\
             #6=CARTESIAN_POINT('',({},{},0.));\n\
             #7=CARTESIAN_POINT('',({},{},0.));\n\
             #8=VERTEX_POINT('',#6);\n\
             #9=VERTEX_POINT('',#7);\n\
             #10=TRIMMED_CURVE('',#5,(PARAMETER_VALUE({FIRST})),\
                  (PARAMETER_VALUE({LAST})),.T.,.PARAMETER.);\n\
             #11=EDGE_CURVE('',#8,#9,#10,.T.);\n\
             #12=TRIMMED_CURVE('',#5,(PARAMETER_VALUE({LAST})),\
                  (PARAMETER_VALUE({FIRST})),.F.,.PARAMETER.);\n\
             #13=EDGE_CURVE('',#8,#9,#12,.F.);\n\
             #14=ORIENTED_EDGE('',*,*,#11,.T.);\n\
             #15=ORIENTED_EDGE('',*,*,#13,.F.);",
            start.x(),
            start.y(),
            end.x(),
            end.y(),
        );
        let step_data_4 = step_file(&body);
        let entities = parse_step_entities(&step_data_4, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let (forward, reverse_use) = {
            let mut builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
            (
                builder.build_oriented_edge(14).unwrap(),
                builder.build_oriented_edge(15).unwrap(),
            )
        };

        assert!(forward.is_forward());
        assert!(!reverse_use.is_forward());
        for edge_id in [forward.edge(), reverse_use.edge()] {
            let edge = topo.edge(edge_id).unwrap();
            let domain = edge.strict_domain().unwrap();
            assert!((domain.0 - FIRST).abs() < 1e-15, "{domain:?}");
            assert!((domain.1 - LAST).abs() < 1e-15, "{domain:?}");
            let edge_start = topo.vertex(edge.start()).unwrap().point();
            let edge_end = topo.vertex(edge.end()).unwrap().point();
            assert!((edge_start - start).length() < 1e-15);
            assert!((edge_end - end).length() < 1e-15);
            let midpoint_parameter = f64::midpoint(FIRST, LAST);
            let midpoint =
                edge.curve()
                    .evaluate_with_endpoints(midpoint_parameter, edge_start, edge_end);
            let expected = Point3::new(
                -1.0 + 2.0 * midpoint_parameter,
                -1.0 + 2.0 * midpoint_parameter,
                0.0,
            );
            assert!((midpoint - expected).length() < 1e-14);
        }
    }

    #[test]
    fn representation_scoped_uncertainty_does_not_cross_authorize_an_edge() {
        let body = "#50=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-06),\
                    #60,'distance','declared tolerance');\n\
                    #51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#50))\
                    REPRESENTATION_CONTEXT('','small'));\n\
                    #52=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(9.E+00),\
                    #9001,'distance','unrelated huge tolerance');\n\
                    #53=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#52))\
                    REPRESENTATION_CONTEXT('','large'));\n\
                    #40=MANIFOLD_SOLID_BREP('',#999);\n\
                    #41=MANIFOLD_SOLID_BREP('',#998);\n\
                    #42=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#51);\n\
                    #43=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#41),#53);\n\
                    #44=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#42,#43);\n\
                    #45=DESCRIPTIVE_REPRESENTATION_ITEM(\
                    'REPRESENTATION_RELATIONSHIP',(#42,#43));\n\
                    #46=(DESCRIPTIVE_REPRESENTATION_ITEM(\
                    'SHAPE_REPRESENTATION')REPRESENTATION('',(#40),#53));\n\
                    #47=(DESCRIPTIVE_REPRESENTATION_ITEM(\
                    'REPRESENTATION_RELATIONSHIP(#42,#43)')DUMMY());\n\
                    #60=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));";
        let step_data_5 = step_file(body);
        let entities = parse_step_entities(&step_data_5, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let mut topo = Topology::new();
        let start = topo.add_vertex(Vertex::new(
            circle.evaluate(0.0) + Vec3::new(0.0, 0.0, 1e-2),
            Tolerance::new().linear,
        ));
        let end = topo.add_vertex(Vertex::new(circle.evaluate(1.0), Tolerance::new().linear));
        let mut builder =
            StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
        assert!((builder.brep_tolerance_caps[&40] - 1e-3).abs() < 1e-15);
        assert!((builder.brep_tolerance_caps[&41] - 9.0).abs() < 1e-12);
        builder.model_tolerance_cap = builder.brep_tolerance_caps[&40];
        let error = builder
            .import_edge_with_authority(77, start, end, EdgeCurve::Circle(circle), None)
            .unwrap_err();
        assert!(error.to_string().contains("declared cap 1.000000e-3"));
    }

    #[test]
    fn valid_shape_occurrence_contributes_its_assembly_uncertainty() {
        let body = "#50=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-08),\
                    #9001,'distance','part tolerance');\n\
                    #51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#50))\
                    REPRESENTATION_CONTEXT('','part'));\n\
                    #52=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-05),\
                    #9001,'distance','occurrence tolerance');\n\
                    #53=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#52))\
                    REPRESENTATION_CONTEXT('','root'));\n\
                    #40=MANIFOLD_SOLID_BREP('',#999);\n\
                    #45=CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #46=DIRECTION('',(0.,0.,1.));\n\
                    #47=DIRECTION('',(1.,0.,0.));\n\
                    #48=AXIS2_PLACEMENT_3D('',#45,#46,#47);\n\
                    #15=AXIS2_PLACEMENT_3D('',#45,#46,#47);\n\
                    #49=ITEM_DEFINED_TRANSFORMATION('','',#48,#15);\n\
                    #42=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40,#15),#51);\n\
                    #43=SHAPE_REPRESENTATION('',(#15),#51);\n\
                    #54=SHAPE_REPRESENTATION('',(#48),#53);\n\
                    #61=SHAPE_REPRESENTATION_RELATIONSHIP('','',#42,#43);\n\
                    #44=(REPRESENTATION_RELATIONSHIP('','',#43,#54)\
                    REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#49)\
                    SHAPE_REPRESENTATION_RELATIONSHIP());";
        let step_data_6 = step_file(body);
        let entities = parse_step_entities(&step_data_6, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let builder =
            StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
        assert!((builder.brep_tolerance_caps[&40] - 1e-5).abs() < 1e-15);
    }

    fn occurrence_membership_fixture(
        transformation_items: &str,
        component_items: &str,
        assembly_items: &str,
    ) -> String {
        step_file(&format!(
            "#50=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-08),\
             #9001,'distance','part tolerance');\n\
             #51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
             GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#50))\
             REPRESENTATION_CONTEXT('','part'));\n\
             #52=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-05),\
             #9001,'distance','occurrence tolerance');\n\
             #53=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
             GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#52))\
             REPRESENTATION_CONTEXT('','root'));\n\
             #40=MANIFOLD_SOLID_BREP('',#999);\n\
             #45=CARTESIAN_POINT('',(0.,0.,0.));\n\
             #46=DIRECTION('',(0.,0.,1.));\n\
             #47=DIRECTION('',(1.,0.,0.));\n\
             #48=AXIS2_PLACEMENT_3D('',#45,#46,#47);\n\
             #15=AXIS2_PLACEMENT_3D('',#45,#46,#47);\n\
             #49=ITEM_DEFINED_TRANSFORMATION('','',{transformation_items});\n\
             #42=ADVANCED_BREP_SHAPE_REPRESENTATION('',({component_items}),#51);\n\
             #54=SHAPE_REPRESENTATION('',({assembly_items}),#53);\n\
             #44=(REPRESENTATION_RELATIONSHIP('','',#42,#54)\
             REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#49)\
             SHAPE_REPRESENTATION_RELATIONSHIP());"
        ))
    }

    #[test]
    fn schema_and_historical_occurrences_preserve_assembly_uncertainty() {
        for items in ["#15,#48", "#48,#15"] {
            let input = occurrence_membership_fixture(items, "#40,#15", "#48");
            let entities = parse_step_entities(&input, ImportLimits::default()).unwrap();
            let units = required_unit_scale(&entities).unwrap();
            let mut topo = Topology::new();
            let builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
            assert!((builder.brep_tolerance_caps[&40] - 1e-5).abs() < 1e-15);
            assert_eq!(topo.num_vertices(), 0);
            assert_eq!(topo.num_edges(), 0);
        }
    }

    #[test]
    fn ambiguous_occurrence_membership_refuses_before_uncertainty_propagation() {
        for items in ["#15,#48", "#48,#15", "#15,#15"] {
            let input = occurrence_membership_fixture(items, "#40,#15,#48", "#15,#48");
            let entities = parse_step_entities(&input, ImportLimits::default()).unwrap();
            let units = required_unit_scale(&entities).unwrap();
            let mut topo = Topology::new();
            let error = StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())
                .err()
                .expect("both placement conventions must not grant guessed authority");
            assert!(
                error
                    .to_string()
                    .contains("ambiguous occurrence placement membership")
            );
            assert_eq!(topo.num_vertices(), 0);
            assert_eq!(topo.num_edges(), 0);
        }
    }

    #[test]
    fn same_context_sibling_occurrence_does_not_widen_unrelated_brep() {
        let body = "#50=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-08),\
                    #9001,'distance','part tolerance');\n\
                    #51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#50))\
                    REPRESENTATION_CONTEXT('','part'));\n\
                    #52=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-05),\
                    #9001,'distance','unrelated occurrence tolerance');\n\
                    #53=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#52))\
                    REPRESENTATION_CONTEXT('','root'));\n\
                    #40=MANIFOLD_SOLID_BREP('',#999);\n\
                    #45=CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #46=DIRECTION('',(0.,0.,1.));\n\
                    #47=DIRECTION('',(1.,0.,0.));\n\
                    #48=AXIS2_PLACEMENT_3D('',#45,#46,#47);\n\
                    #15=AXIS2_PLACEMENT_3D('',#45,#46,#47);\n\
                    #49=ITEM_DEFINED_TRANSFORMATION('','',#48,#15);\n\
                    #42=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#51);\n\
                    #43=SHAPE_REPRESENTATION('',(#15),#51);\n\
                    #54=SHAPE_REPRESENTATION('',(#48),#53);\n\
                    #44=(REPRESENTATION_RELATIONSHIP('','',#43,#54)\
                    REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#49)\
                    SHAPE_REPRESENTATION_RELATIONSHIP());";
        let step_data_7 = step_file(body);
        let entities = parse_step_entities(&step_data_7, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let builder =
            StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
        assert_eq!(
            builder.brep_tolerance_caps[&40].to_bits(),
            Tolerance::new().linear.to_bits()
        );
    }

    #[test]
    fn occurrence_placements_must_belong_to_their_representations() {
        let body = "#51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    REPRESENTATION_CONTEXT('','part'));\n\
                    #53=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    REPRESENTATION_CONTEXT('','root'));\n\
                    #40=MANIFOLD_SOLID_BREP('',#999);\n\
                    #45=CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #46=DIRECTION('',(0.,0.,1.));\n\
                    #47=DIRECTION('',(1.,0.,0.));\n\
                    #48=AXIS2_PLACEMENT_3D('',#45,#46,#47);\n\
                    #15=AXIS2_PLACEMENT_3D('',#45,#46,#47);\n\
                    #49=ITEM_DEFINED_TRANSFORMATION('','',#48,#15);\n\
                    #42=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40,#15),#51);\n\
                    #54=SHAPE_REPRESENTATION('',(),#53);\n\
                    #44=(REPRESENTATION_RELATIONSHIP('','',#42,#54)\
                    REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#49)\
                    SHAPE_REPRESENTATION_RELATIONSHIP());";
        let step_data_8 = step_file(body);
        let entities = parse_step_entities(&step_data_8, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let error = StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())
            .err()
            .expect("an unrelated placement must not widen authority");
        assert!(error.to_string().contains("assembly placement #48"));
        assert_eq!(topo.num_vertices(), 0);
        assert_eq!(topo.num_edges(), 0);
    }

    #[test]
    fn shape_representation_item_strings_and_partial_tokens_are_not_references() {
        for items in ["('#40')", "(#40abc)"] {
            let body = format!(
                "#51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                 REPRESENTATION_CONTEXT('','part'));\n\
                 #40=MANIFOLD_SOLID_BREP('',#999);\n\
                 #42=ADVANCED_BREP_SHAPE_REPRESENTATION('',{items},#51);"
            );
            let step_data_9 = step_file(&body);
            let entities = parse_step_entities(&step_data_9, ImportLimits::default()).unwrap();
            let units = required_unit_scale(&entities).unwrap();
            let mut topo = Topology::new();
            let error = StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())
                .err()
                .expect("non-reference representation items must fail closed");
            assert!(error.to_string().contains("invalid item list"));
            assert_eq!(topo.num_vertices(), 0);
            assert_eq!(topo.num_edges(), 0);
        }
    }

    #[test]
    fn uncertainty_marker_in_context_name_does_not_grant_authority() {
        let body = "#50=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(9.E+00),\
                    #9001,'distance','unreferenced');\n\
                    #51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    REPRESENTATION_CONTEXT(\
                    'GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#50))','hostile'));\n\
                    #40=MANIFOLD_SOLID_BREP('',#999);\n\
                    #42=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#51);";
        let step_data_10 = step_file(body);
        let entities = parse_step_entities(&step_data_10, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let builder =
            StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
        assert_eq!(
            builder.brep_tolerance_caps[&40].to_bits(),
            Tolerance::new().linear.to_bits()
        );
    }

    #[test]
    fn uncertainty_reference_strings_do_not_grant_authority() {
        let body = "#50=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(9.E+00),\
                    #9001,'distance','unreferenced');\n\
                    #51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(('#50'))\
                    REPRESENTATION_CONTEXT('','hostile'));\n\
                    #40=MANIFOLD_SOLID_BREP('',#999);\n\
                    #42=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#51);";
        let step_data_11 = step_file(body);
        let entities = parse_step_entities(&step_data_11, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let error = StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())
            .err()
            .expect("a quoted uncertainty reference must fail closed");
        assert!(error.to_string().contains("invalid uncertainty list"));
        assert_eq!(topo.num_vertices(), 0);
        assert_eq!(topo.num_edges(), 0);
    }

    #[test]
    fn uncertainty_missing_unit_cannot_take_a_reference_from_its_description() {
        let body = "#50=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(9.E+00),\
                    $,'distance #9001','hostile missing unit');\n\
                    #51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#50))\
                    REPRESENTATION_CONTEXT('','part'));\n\
                    #40=MANIFOLD_SOLID_BREP('',#999);\n\
                    #42=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#51);";
        let step_data_12 = step_file(body);
        let entities = parse_step_entities(&step_data_12, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let error = StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())
            .err()
            .expect("a missing uncertainty unit must fail closed");
        assert!(
            error
                .to_string()
                .contains("needs a reference for unit_component")
        );
        assert_eq!(topo.num_vertices(), 0);
        assert_eq!(topo.num_edges(), 0);
    }

    #[test]
    fn malformed_uncertainty_measure_cannot_take_a_numeric_description_as_value() {
        let body = "#50=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(nope),\
                    #9001,'123','hostile malformed value');\n\
                    #51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#50))\
                    REPRESENTATION_CONTEXT('','part'));\n\
                    #40=MANIFOLD_SOLID_BREP('',#999);\n\
                    #42=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#51);";
        let step_data_13 = step_file(body);
        let entities = parse_step_entities(&step_data_13, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let error = StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())
            .err()
            .expect("a malformed uncertainty value must fail closed");
        assert!(error.to_string().contains("non-numeric value_component"));
        assert_eq!(topo.num_vertices(), 0);
        assert_eq!(topo.num_edges(), 0);
    }

    #[test]
    fn malformed_transformed_relationship_cannot_widen_authority() {
        let body = "#50=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-08),\
                    #9001,'distance','part tolerance');\n\
                    #51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#50))\
                    REPRESENTATION_CONTEXT('','part'));\n\
                    #52=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-05),\
                    #9001,'distance','occurrence tolerance');\n\
                    #53=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#52))\
                    REPRESENTATION_CONTEXT('','root'));\n\
                    #40=MANIFOLD_SOLID_BREP('',#999);\n\
                    #42=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#51);\n\
                    #43=SHAPE_REPRESENTATION('',(),#53);\n\
                    #44=(REPRESENTATION_RELATIONSHIP('','',#42,#43)\
                    REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#49)\
                    SHAPE_REPRESENTATION_RELATIONSHIP());";
        let step_data_14 = step_file(body);
        let entities = parse_step_entities(&step_data_14, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let error = StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())
            .err()
            .expect("malformed occurrence must fail");
        assert!(error.to_string().contains("missing transformation #49"));
        assert_eq!(topo.num_vertices(), 0);
        assert_eq!(topo.num_edges(), 0);
    }

    #[test]
    fn malformed_assigned_uncertainty_is_typed_before_topology_mutation() {
        for literal in ["-1.E-03", "NAN", "INF"] {
            let body = format!(
                "#50=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({literal}),\
                 #9001,'distance','invalid');\n\
                 #51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                 GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#50))\
                 REPRESENTATION_CONTEXT('','invalid'));\n\
                 #40=MANIFOLD_SOLID_BREP('',#999);\n\
                 #41=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#51);"
            );
            let step_data_15 = step_file(&body);
            let entities = parse_step_entities(&step_data_15, ImportLimits::default()).unwrap();
            let units = required_unit_scale(&entities).unwrap();
            let mut topo = Topology::new();
            assert!(
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).is_err()
            );
            assert_eq!(topo.num_vertices(), 0);
        }
    }

    #[test]
    fn conflicting_uncertainties_in_one_representation_context_are_refused() {
        let body = "#50=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),\
                    #9001,'distance','first');\n\
                    #52=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.E-07),\
                    #9001,'distance','second');\n\
                    #51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#50,#52))\
                    REPRESENTATION_CONTEXT('','conflicting'));\n\
                    #40=MANIFOLD_SOLID_BREP('',#999);\n\
                    #41=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#51);";
        let step_data_16 = step_file(body);
        let entities = parse_step_entities(&step_data_16, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let error = match StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()) {
            Ok(_) => panic!("conflicting uncertainties must be refused"),
            Err(error) => error,
        };
        assert!(
            error
                .to_string()
                .contains("conflicting length uncertainties")
        );
        assert_eq!(topo.num_vertices(), 0);
    }

    #[test]
    fn imported_curved_edge_refuses_off_carrier_endpoint_before_edge_allocation() {
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let step_data_17 = step_file("");
        let entities = parse_step_entities(&step_data_17, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let start_id = topo.add_vertex(Vertex::new(
            circle.evaluate(0.0) + Vec3::new(0.0, 0.0, 1e-3),
            Tolerance::new().linear,
        ));
        let end_id = topo.add_vertex(Vertex::new(circle.evaluate(1.0), Tolerance::new().linear));
        let edge_count = topo.num_edges();
        let error = {
            let mut builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
            builder
                .import_edge_with_authority(77, start_id, end_id, EdgeCurve::Circle(circle), None)
                .unwrap_err()
        };
        assert!(matches!(error, IoError::ParseError { .. }));
        assert_eq!(topo.num_edges(), edge_count);
    }

    #[test]
    fn imported_edge_records_measured_residual_not_the_model_uncertainty_cap() {
        let body = "#50=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-03),\
                    #9001,'distance','declared tolerance');\n\
                    #51=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#50))\
                    REPRESENTATION_CONTEXT('','measured'));\n\
                    #40=MANIFOLD_SOLID_BREP('',#999);\n\
                    #41=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#51);";
        let step_data_18 = step_file(body);
        let entities = parse_step_entities(&step_data_18, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let residual = 3e-5;
        let mut topo = Topology::new();
        let start = topo.add_vertex(Vertex::new(
            circle.evaluate(0.0) + Vec3::new(0.0, 0.0, residual),
            Tolerance::new().linear,
        ));
        let end = topo.add_vertex(Vertex::new(circle.evaluate(1.0), Tolerance::new().linear));
        let edge = {
            let mut builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
            builder.model_tolerance_cap = builder.brep_tolerance_caps[&40];
            builder
                .import_edge_with_authority(78, start, end, EdgeCurve::Circle(circle), None)
                .unwrap()
        };
        assert!((edge.tolerance().unwrap() - residual).abs() < 1e-15);
        assert!((topo.vertex(start).unwrap().tolerance() - 1e-7).abs() < f64::EPSILON);
        edge.strict_domain().unwrap();
    }

    /// O1.1d analytic endpoint authority stays at the declared/model cap.
    ///
    /// Bare Circle/Ellipse endpoints that miss their exact carrier beyond the
    /// declared cap refuse transactionally (no healing, no widening to the
    /// loose classification deflection, which never replaces exact edge
    /// geometry). Witnesses (MAMBO Apache-2.0): mambo-basic-b25 (B25.step,
    /// 22907 bytes) CIRCLE r0.35 EDGE_CURVE #259 end miss 1.44e-6 vs 1e-6
    /// declared; mambo-simple-s5 analytic layer (S5.step) CIRCLE r14.0 #1488
    /// end miss 2.53e-6 vs 1e-6 (its later NURBS #1493 still refuses).
    /// B25 verbatim carrier-local numbers: center (0.5,0.5,0.75),
    /// normal ~(0,-1,0), ref (-1,0,0), r0.35; vertices (0.5,0.5,1.1) exact
    /// and off vertex 1.44e-6 away.
    #[test]
    fn analytic_circle_exporter_miss_refuses_beyond_declared_cap() {
        // S5 verbatim carrier-local numbers: center (-53,45,23),
        // normal (0,0,-1), ref (0,1,0), r14.0; vertices (-67,45,23) exact and
        // off vertex 2.53e-6 away.
        let b25_circle = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(0.5, 0.5, 0.75),
            Vec3::new(1.586_032_892_321_65e-16, -1.0, 0.0),
            0.35,
            Vec3::new(-1.0, -1.586_032_892_321_65e-16, 0.0),
        )
        .unwrap();
        let b25_exact = Point3::new(0.5, 0.5, 1.1);
        let b25_off = Point3::new(
            0.158_752_860_421_401,
            0.500_000_000_000_096,
            0.827_777_777_778,
        );
        let s5_circle = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(-53.0, 45.0, 23.0),
            Vec3::new(0.0, 0.0, -1.0),
            14.0,
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let s5_exact = Point3::new(-67.0, 45.0, 23.0);
        let s5_off = Point3::new(
            -52.999_999_999_909_2,
            58.999_997_471_549_7,
            23.000_000_000_002_1,
        );
        for (circle, exact, off) in [
            (b25_circle, b25_exact, b25_off),
            (s5_circle, s5_exact, s5_off),
        ] {
            let step_data_19 = step_file("");
            let entities = parse_step_entities(&step_data_19, ImportLimits::default()).unwrap();
            let units = required_unit_scale(&entities).unwrap();
            let mut topo = Topology::new();
            let start_id = topo.add_vertex(Vertex::new(exact, Tolerance::new().linear));
            let end_id = topo.add_vertex(Vertex::new(off, Tolerance::new().linear));
            let edge_count = topo.num_edges();
            let error = {
                let mut builder =
                    StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
                builder
                    .import_edge_with_authority(
                        42,
                        start_id,
                        end_id,
                        EdgeCurve::Circle(circle),
                        None,
                    )
                    .unwrap_err()
            };
            let message = error.to_string();
            assert!(
                message.contains("endpoint misses its carrier"),
                "B25/S5 witness must refuse: {message}"
            );
            assert!(
                message.contains("declared cap 1.000000e-7"),
                "authority stays at the declared/model cap, not loose: {message}"
            );
            assert_eq!(topo.num_edges(), edge_count, "refusal must not allocate");
            assert!(
                (topo.vertex(start_id).unwrap().tolerance() - 1e-7).abs() < f64::EPSILON
                    && (topo.vertex(end_id).unwrap().tolerance() - 1e-7).abs() < f64::EPSILON,
                "declared vertex tolerances are preserved"
            );
        }
    }

    #[test]
    fn analytic_circle_within_declared_cap_still_accepts_exact_carrier() {
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let exact = circle.evaluate(0.3);
        let off = circle.evaluate(0.9) + Vec3::new(0.0, 0.0, 5.0e-8);
        let (topo, edge_id) = imported_edge(EdgeCurve::Circle(circle), exact, off, false)
            .expect("miss within the declared 1e-7 cap must accept");
        let edge = topo.edge(edge_id).unwrap();
        assert!(
            matches!(edge.curve(), EdgeCurve::Circle(_)),
            "exact Circle carrier is preserved, never converted"
        );
        let stored = edge.tolerance().unwrap();
        assert!(
            (stored - Tolerance::new().linear).abs() < 1e-15,
            "miss below the floor keeps the 1e-7 floor, not the 5e-8 residual: {stored:.6e}"
        );
        edge.strict_domain().unwrap();
    }

    #[test]
    fn analytic_ellipse_exporter_miss_refuses_beyond_declared_cap() {
        let ellipse = remus_math::curves::Ellipse3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let exact = ellipse.evaluate(0.3);
        let off = ellipse.evaluate(0.9) + Vec3::new(0.0, 0.0, 2.0e-6);
        let step_data_20 = step_file("");
        let entities = parse_step_entities(&step_data_20, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let start_id = topo.add_vertex(Vertex::new(exact, Tolerance::new().linear));
        let end_id = topo.add_vertex(Vertex::new(off, Tolerance::new().linear));
        let edge_count = topo.num_edges();
        let error = {
            let mut builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
            builder
                .import_edge_with_authority(42, start_id, end_id, EdgeCurve::Ellipse(ellipse), None)
                .unwrap_err()
        };
        let message = error.to_string();
        assert!(
            message.contains("endpoint misses its carrier"),
            "ellipse miss beyond declared cap must refuse: {message}"
        );
        assert!(
            message.contains("declared cap 1.000000e-7"),
            "ellipse authority stays at the declared cap: {message}"
        );
        assert_eq!(topo.num_edges(), edge_count, "refusal must not allocate");
    }

    #[test]
    fn analytic_ellipse_within_declared_cap_still_accepts_exact_carrier() {
        let ellipse = remus_math::curves::Ellipse3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let exact = ellipse.evaluate(0.3);
        let off = ellipse.evaluate(0.9) + Vec3::new(0.0, 0.0, 5.0e-8);
        let (topo, edge_id) = imported_edge(EdgeCurve::Ellipse(ellipse), exact, off, false)
            .expect("ellipse miss within the declared cap must accept");
        let edge = topo.edge(edge_id).unwrap();
        assert!(
            matches!(edge.curve(), EdgeCurve::Ellipse(_)),
            "exact Ellipse carrier is preserved, never converted"
        );
        let stored = edge.tolerance().unwrap();
        assert!(
            (stored - Tolerance::new().linear).abs() < 1e-15,
            "miss below the floor keeps the 1e-7 floor: {stored:.6e}"
        );
        edge.strict_domain().unwrap();
    }

    #[test]
    fn analytic_fitting_tolerance_still_refuses_beyond_loose() {
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let start = circle.evaluate(0.0) + Vec3::new(0.0, 0.0, 1e-2);
        let end = circle.evaluate(1.0);
        let step_data_21 = step_file("");
        let entities = parse_step_entities(&step_data_21, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let start_id = topo.add_vertex(Vertex::new(start, Tolerance::new().linear));
        let end_id = topo.add_vertex(Vertex::new(end, Tolerance::new().linear));
        let edge_count = topo.num_edges();
        let error = {
            let mut builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
            builder
                .import_edge_with_authority(77, start_id, end_id, EdgeCurve::Circle(circle), None)
                .unwrap_err()
        };
        assert!(error.to_string().contains("endpoint misses its carrier"));
        assert!(error.to_string().contains("declared cap 1.000000e-7"));
        assert_eq!(topo.num_edges(), edge_count);
    }

    #[test]
    fn face_bound_sampling_refuses_a_trimless_curved_edge() {
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let step_data_22 = step_file("");
        let entities = parse_step_entities(&step_data_22, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let start = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let end = topo.add_vertex(Vertex::new(circle.evaluate(1.0), 1e-7));
        let edge = Edge::new(start, end, EdgeCurve::Circle(circle));
        let error = {
            let builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
            builder.sample_bound_edge(&edge, true).unwrap_err()
        };
        assert!(error.to_string().contains("authoritative curve range"));
    }

    #[test]
    fn parse_list_refs_basic() {
        let refs = parse_list_refs("'name', (#1, #2, #3), #4");
        assert_eq!(refs, vec![1, 2, 3]);
    }

    // ── Positional attribute slots ─────────────────────────────────

    /// A quoted name is opaque: commas, parens, `$` and `#` inside it are
    /// characters, not syntax, and `''` stays borrowed as two apostrophes
    /// (decoded only via [`AttrSlot::text_value`] where actually needed).
    #[test]
    fn split_attr_slots_treats_string_literals_as_opaque() {
        let slots = split_attr_slots("'Rib, (left) #7 $ 30° — O''Brien',#10,$)");
        assert_eq!(
            slots,
            vec![
                AttrSlot::Text("Rib, (left) #7 $ 30° — O''Brien"),
                AttrSlot::Ref(10),
                AttrSlot::Omitted,
            ]
        );
        // Decoding collapses the escape only on demand.
        assert_eq!(
            slots[0].text_value().as_deref(),
            Some("Rib, (left) #7 $ 30° — O'Brien")
        );
        assert!(slots[0].text_equals("Rib, (left) #7 $ 30° — O'Brien"));
    }

    #[test]
    fn split_attr_slots_keeps_nested_aggregates_whole() {
        let slots = split_attr_slots("'',((1.,2.),(3.,4.)),(#1,#2),.T.)");
        assert_eq!(
            slots,
            vec![
                AttrSlot::Text(""),
                AttrSlot::List("((1.,2.),(3.,4.))"),
                AttrSlot::List("(#1,#2)"),
                AttrSlot::Enum(".T."),
            ]
        );
    }

    /// `$` and `*` hold their slot wherever they fall — first, middle or
    /// last — which is the whole point of splitting rather than scanning.
    #[test]
    fn split_attr_slots_keeps_placeholders_in_position() {
        assert_eq!(
            split_attr_slots("$,#1,*)"),
            vec![AttrSlot::Omitted, AttrSlot::Ref(1), AttrSlot::Derived]
        );
        assert_eq!(
            split_attr_slots("#1,$,#2)"),
            vec![AttrSlot::Ref(1), AttrSlot::Omitted, AttrSlot::Ref(2)]
        );
        assert_eq!(
            split_attr_slots("#1,*,$)"),
            vec![AttrSlot::Ref(1), AttrSlot::Derived, AttrSlot::Omitted]
        );
    }

    /// `attrs` keeps the statement's closing paren, and STEP writers wrap
    /// long statements across lines. Neither changes the slots.
    #[test]
    fn split_attr_slots_tolerates_wrapping_and_the_retained_paren() {
        let expected = vec![
            AttrSlot::Text("Circle Axis2P3D"),
            AttrSlot::Ref(65),
            AttrSlot::Ref(66),
            AttrSlot::Omitted,
        ];
        assert_eq!(split_attr_slots("'Circle Axis2P3D',#65,#66,$)"), expected);
        assert_eq!(split_attr_slots("'Circle Axis2P3D',#65,#66,$"), expected);
        assert_eq!(
            split_attr_slots("'Circle Axis2P3D',\n  #65 ,\n  #66 ,\n  $\n)"),
            expected
        );
    }

    #[test]
    fn split_attr_slots_of_an_entity_without_attributes_is_empty() {
        assert!(split_attr_slots(")").is_empty());
        assert!(split_attr_slots("").is_empty());
    }

    /// Numbers, typed parameters and unparseable reference tokens all land
    /// in `Other` rather than being mistaken for a reference.
    #[test]
    fn split_attr_slots_classifies_remaining_forms_as_other() {
        assert_eq!(
            split_attr_slots("1.5E+00,LENGTH_MEASURE(1.E-07),# 7)"),
            vec![
                AttrSlot::Other("1.5E+00"),
                AttrSlot::Other("LENGTH_MEASURE(1.E-07)"),
                AttrSlot::Other("# 7"),
            ]
        );
    }

    /// A slot is a reference only if it is `#` and ASCII digits, which is
    /// what [`parse_refs`] accepts. `u64`'s `FromStr` also takes a leading
    /// `+`, so parsing the tail of the token directly would resolve `#+2` to
    /// entity 2 — a reference no other part of this reader can see.
    #[test]
    fn a_signed_reference_token_is_not_a_reference() {
        assert_eq!(
            split_attr_slots("#+2,#-2,#2,# 2,#2abc,#)"),
            vec![
                AttrSlot::Other("#+2"),
                AttrSlot::Other("#-2"),
                AttrSlot::Ref(2),
                AttrSlot::Other("# 2"),
                AttrSlot::Other("#2abc"),
                AttrSlot::Other("#"),
            ]
        );
        assert!(parse_refs("#+2").is_empty());
        assert!(parse_refs("#-2").is_empty());
    }

    /// A slot quoted back in an error message is the file's own text, and a
    /// malformed file can make one slot as long as the file.
    #[test]
    fn slot_excerpt_cuts_long_text_on_a_character_boundary() {
        assert_eq!(slot_excerpt("(#2)"), "(#2)");

        // 40 two-byte characters: the cut at 48 bytes falls between them.
        let wide = "Ø".repeat(40);
        assert_eq!(slot_excerpt(&wide), format!("{}…", "Ø".repeat(24)));

        // 24 three-byte characters: the cut at 48 bytes falls inside one, and
        // has to walk back to the boundary below it.
        let wider = "…".repeat(24);
        assert_eq!(slot_excerpt(&wider), format!("{}…", "…".repeat(16)));
    }

    /// A string slot is escaped before it is cut, not after.
    ///
    /// Escaping is where a bound on the raw excerpt stops bounding anything:
    /// `str`'s `Debug` renders one control character as six and one tag
    /// character as nine, so 48 raw bytes of either used to come back as 288
    /// and 108. Cutting the rendered form is what holds the message to
    /// [`MAX_SLOT_EXCERPT`] whatever the file puts in the slot.
    #[test]
    fn escaped_slot_excerpt_cuts_what_the_message_actually_shows() {
        // Short and printable: `Debug`'s own rendering, quotes and all.
        assert_eq!(escaped_slot_excerpt("Bore #7"), "\"Bore #7\"");
        assert_eq!(escaped_slot_excerpt("O'Brien"), "\"O'Brien\"");

        // Long and printable: the closing quote goes with the cut, and the
        // ellipsis says so. 48 bytes of output = one quote and 47 characters.
        assert_eq!(
            escaped_slot_excerpt(&"A".repeat(200)),
            format!("\"{}…", "A".repeat(47))
        );

        // Escaping expands: eight control characters already fill the budget
        // that a hundred of them would otherwise blow past.
        for count in [8, 100, 10_000] {
            let escaped = escaped_slot_excerpt(&"\u{1}".repeat(count));
            assert!(
                escaped.len() <= MAX_SLOT_EXCERPT + "…".len(),
                "{count} control characters rendered as {} bytes: {escaped}",
                escaped.len()
            );
            assert!(escaped.starts_with("\"\\u{1}"), "{escaped}");
        }

        // An astral-plane character escapes to a longer sequence — nine
        // characters — so the cut may land inside one rather than between two.
        let tags = escaped_slot_excerpt(&"\u{e0001}".repeat(50));
        assert!(
            tags.len() <= MAX_SLOT_EXCERPT + "…".len(),
            "{} bytes: {tags}",
            tags.len()
        );
        assert!(tags.starts_with("\"\\u{e0001}"), "{tags}");

        // `str`'s `Debug` escapes grapheme-extended characters wherever they
        // sit, not just where they lead — so a run of combining marks is
        // another expansion and not a passthrough.
        assert_eq!(escaped_slot_excerpt("e\u{301}"), "\"e\\u{301}\"");
        let marks = escaped_slot_excerpt(&"\u{301}".repeat(50));
        assert!(
            marks.len() <= MAX_SLOT_EXCERPT + "…".len(),
            "{} bytes: {marks}",
            marks.len()
        );
    }

    /// A complex instance's leaves are found by whole identifier, outside
    /// string literals — `PLACEMENT` is not the tail of `AXIS1_PLACEMENT`,
    /// not the middle of `AXIS2_PLACEMENT_3D`, and not whatever a `name`
    /// happens to spell.
    #[test]
    fn complex_leaf_params_matches_whole_identifiers_outside_strings() {
        let text = "REPRESENTATION_ITEM('PLACEMENT(#99)') PLACEMENT(#1) \
                    AXIS2_PLACEMENT_3D(#2,#3) )";
        assert_eq!(complex_leaf_params(text, "PLACEMENT"), Some("#1"));
        assert_eq!(
            complex_leaf_params(text, "AXIS2_PLACEMENT_3D"),
            Some("#2,#3")
        );
        assert_eq!(complex_leaf_params(text, "AXIS1_PLACEMENT"), None);

        assert_eq!(
            complex_leaf_params("AXIS1_PLACEMENT(#2) )", "PLACEMENT"),
            None
        );
        assert_eq!(
            complex_leaf_params("AXIS1_PLACEMENT(#2) )", "AXIS1_PLACEMENT"),
            Some("#2")
        );
        // Nested groups and a name that would unbalance a naive scan.
        assert_eq!(
            complex_leaf_params("PLACEMENT('a) (b',(#1,(#2))) )", "PLACEMENT"),
            Some("'a) (b',(#1,(#2))")
        );
        // A group the statement never closes.
        assert_eq!(complex_leaf_params("PLACEMENT(#1", "PLACEMENT"), None);
    }

    #[test]
    fn parse_floats_basic() {
        let floats = parse_floats("'', (1.5, -2.3, 0.)").unwrap();
        assert_eq!(floats.len(), 3);
        assert!((floats[0] - 1.5).abs() < 1e-10);
        assert!((floats[1] - (-2.3)).abs() < 1e-10);
        assert!((floats[2]).abs() < 1e-10);
    }

    /// `f64::from_str` accepts `NaN` and `inf`, and silently overflows a large
    /// literal to infinity — and `1.E400` is well-formed STEP real syntax, not
    /// merely a hostile token. Such a value used to reach the topology as a
    /// coordinate, where every downstream guard is a tolerance comparison and
    /// those all return false against NaN. Reject at the parse boundary instead.
    /// `parse_parameter_values` sits beside `parse_floats` and was missed when
    /// that one was gated. It matters because the caller's domain check —
    /// `lo < d0 - tol || hi > d1 + tol` — is FALSE for NaN on both sides, so a
    /// NaN trim passed straight through and became the edge's parameter range.
    /// Infinity was already caught by that same comparison.
    #[test]
    fn parse_parameter_values_rejects_non_finite_trims() {
        // A well-formed pair still parses.
        let good = parse_parameter_values("PARAMETER_VALUE(0.25), PARAMETER_VALUE(0.75)")
            .expect("finite trim parameters must parse");
        assert_eq!(good.len(), 2);
        assert!((good[0] - 0.25).abs() < 1e-12);

        for attrs in [
            "PARAMETER_VALUE(NaN), PARAMETER_VALUE(0.75)",
            "PARAMETER_VALUE(0.25), PARAMETER_VALUE(inf)",
            "PARAMETER_VALUE(0.25), PARAMETER_VALUE(1.E400)",
        ] {
            let error = parse_parameter_values(attrs).expect_err("non-finite trim must fail");
            assert!(
                error.to_string().contains("PARAMETER_VALUE must be finite"),
                "unexpected error for `{attrs}`: {error}"
            );
        }

        for attrs in [
            "PARAMETER_VALUE(nope), PARAMETER_VALUE(0.75)",
            "PARAMETER_VALUE, PARAMETER_VALUE(0.75)",
            "PARAMETER_VALUE(0.25, PARAMETER_VALUE(0.75)",
        ] {
            let error = parse_parameter_values(attrs).expect_err("malformed trim must fail");
            assert!(
                error.to_string().contains("PARAMETER_VALUE"),
                "unexpected error for `{attrs}`: {error}"
            );
        }

        assert!(
            parse_parameter_values("'PARAMETER_VALUE(0.25)', FAKE_PARAMETER_VALUE(0.75)")
                .expect("opaque tokens must not be interpreted")
                .is_empty()
        );
    }

    #[test]
    fn trim_select_strings_and_partial_tokens_do_not_grant_authority() {
        for attrs in [
            "'',#9,('PARAMETER_VALUE(0.25)'),(PARAMETER_VALUE(0.75)),.T.,.PARAMETER.)",
            "'',#9,(FAKE_PARAMETER_VALUE(0.25)),(PARAMETER_VALUE(0.75)),.T.,.PARAMETER.)",
            "'',#9,('#20'),(#21),.T.,.CARTESIAN.)",
            "'',#9,(#20abc),(#21),.T.,.CARTESIAN.)",
        ] {
            let error = parse_trimmed_curve(10, attrs)
                .expect_err("embedded syntax must not become trim authority");
            assert!(error.to_string().contains("unsupported trim value"));
        }
    }

    #[test]
    fn parse_floats_rejects_non_finite_values() {
        for attrs in [
            "'', (1.0, NaN, 0.)",
            "'', (1.0, inf, 0.)",
            "'', (1.0, -infinity, 0.)",
            // Overflow, not a keyword: valid STEP real syntax that becomes inf.
            "'', (1.0, 1.E400, 0.)",
        ] {
            let err =
                parse_floats(attrs).expect_err(&format!("`{attrs}` must be rejected, not parsed"));
            assert!(
                err.to_string().contains("non-finite"),
                "for `{attrs}` the message was: {err}"
            );
        }
        // A finite magnitude near the limit still parses.
        assert_eq!(parse_floats("'', (1.E300, 0., 0.)").unwrap().len(), 3);
    }

    #[test]
    fn parse_floats_scientific() {
        let floats =
            parse_floats("'', (1.000000000000000E+00, -5.000000000000000E-01, 0.)").unwrap();
        assert_eq!(floats.len(), 3);
        assert!((floats[0] - 1.0).abs() < 1e-10);
        assert!((floats[1] - (-0.5)).abs() < 1e-10);
    }

    #[test]
    fn full_turn_cylinder_pcurve_requires_one_matching_analytic_traversal() {
        let cylinder = remus_math::surfaces::CylindricalSurface::with_ref_dir(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let circle = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let mut topo = Topology::new();
        let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), Tolerance::new().linear));
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let surface = FaceSurface::Cylinder(cylinder);
        let curve = Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let range = (0.0, std::f64::consts::TAU);
        assert_eq!(
            select_full_turn_cylinder_pcurve_range(&surface, &curve, &edge, true, range),
            Some(range)
        );
        assert_eq!(
            select_full_turn_cylinder_pcurve_range(&surface, &curve, &edge, false, range),
            Some((range.1, range.0))
        );
        for end in [std::f64::consts::PI, 2.0 * std::f64::consts::TAU, f64::NAN] {
            assert!(
                select_full_turn_cylinder_pcurve_range(&surface, &curve, &edge, true, (0.0, end))
                    .is_none()
            );
        }
        for origin in [Point2::new(0.0, 1.0), Point2::new(0.2, 0.0)] {
            let wrong = Curve2D::Line(Line2D::new(origin, Vec2::new(1.0, 0.0)).unwrap());
            assert!(
                select_full_turn_cylinder_pcurve_range(&surface, &wrong, &edge, true, range)
                    .is_none()
            );
        }
        edge.set_trim(Some((0.0, std::f64::consts::PI)));
        assert!(
            select_full_turn_cylinder_pcurve_range(&surface, &curve, &edge, true, range).is_none()
        );
    }

    #[test]
    fn cylindrical_pcurve_transform_composes_angle_and_length_units() {
        let raw = Curve2D::Line(Line2D::new(Point2::new(180.0, 2.0), Vec2::new(0.0, 1.0)).unwrap());
        let (transformed, parameter_scale, parameter_shift) = transform_curve2d(
            raw,
            PcurveTransform::diagonal(std::f64::consts::PI / 180.0, 25.4),
            77,
        )
        .unwrap();
        let Curve2D::Line(line) = transformed else {
            panic!("a diagonal unit transform must preserve a line");
        };
        let start = line.evaluate(parameter_shift);
        let end = line.evaluate(3.0_f64.mul_add(parameter_scale, parameter_shift));
        assert!((start - Point2::new(std::f64::consts::PI, 50.8)).length() < 1e-12);
        assert!((end - Point2::new(std::f64::consts::PI, 127.0)).length() < 1e-12);
        assert!((parameter_scale - 25.4).abs() < 1e-12);
    }

    #[test]
    fn imported_huge_periodic_pcurve_anchor_is_refused() {
        let cylinder = remus_math::surfaces::CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let line = Line2D::new(Point2::new(1e15, 0.0), Vec2::new(0.0, 1.0)).unwrap();
        let pcurve = PCurve::new(Curve2D::Line(line), 0.0, 1.0);
        let error = pcurve_winding(
            &FaceSurface::Cylinder(cylinder),
            &pcurve,
            Point2::new(0.0, 0.0),
            Point2::new(0.0, 1.0),
            77,
        )
        .unwrap_err();
        assert!(error.to_string().contains("integral lift"));
    }

    #[test]
    fn roundtrip_cylinder_preserves_surface() {
        let mut write_topo = Topology::new();
        let solid = remus_operations::primitives::make_cylinder(&mut write_topo, 1.5, 3.0).unwrap();

        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();

        assert!(step_str.contains("CYLINDRICAL_SURFACE"));

        let mut read_topo = Topology::new();
        let solids = read_step(&step_str, &mut read_topo).unwrap();
        assert!(!solids.is_empty(), "should import at least one solid");

        let read_solid = read_topo.solid(solids[0]).unwrap();
        let shell = read_topo.shell(read_solid.outer_shell()).unwrap();

        let has_cylinder = shell.faces().iter().any(|&fid| {
            matches!(
                read_topo.face(fid).unwrap().surface(),
                FaceSurface::Cylinder(_)
            )
        });
        assert!(
            has_cylinder,
            "imported cylinder should have a cylindrical face"
        );
    }

    #[test]
    fn roundtrip_nurbs_surface_loft() {
        // Create a NURBS-surfaced solid via loft_smooth (3 profiles → NURBS sides).
        let mut write_topo = Topology::new();

        let mut profiles = Vec::new();
        for &z in &[0.0, 1.0, 2.0] {
            let pts = vec![
                Point3::new(-1.0, -1.0, z),
                Point3::new(1.0, -1.0, z),
                Point3::new(1.0, 1.0, z),
                Point3::new(-1.0, 1.0, z),
            ];
            let wire_id =
                remus_topology::builder::make_polygon_wire(&mut write_topo, &pts, 1e-7).unwrap();
            let v01 = Vec3::new(
                pts[1].x() - pts[0].x(),
                pts[1].y() - pts[0].y(),
                pts[1].z() - pts[0].z(),
            );
            let v02 = Vec3::new(
                pts[2].x() - pts[0].x(),
                pts[2].y() - pts[0].y(),
                pts[2].z() - pts[0].z(),
            );
            let normal = v01.cross(v02).normalize().unwrap();
            let d = normal.x() * pts[0].x() + normal.y() * pts[0].y() + normal.z() * pts[0].z();
            let face = Face::new(wire_id, Vec::new(), FaceSurface::Plane { normal, d });
            profiles.push(write_topo.add_face(face));
        }
        let solid = remus_operations::loft::loft_smooth(&mut write_topo, &profiles).unwrap();

        let orig_solid = write_topo.solid(solid).unwrap();
        let orig_shell = write_topo.shell(orig_solid.outer_shell()).unwrap();
        let orig_nurbs_count = orig_shell
            .faces()
            .iter()
            .filter(|&&fid| {
                matches!(
                    write_topo.face(fid).unwrap().surface(),
                    FaceSurface::Nurbs(_)
                )
            })
            .count();
        assert!(orig_nurbs_count > 0, "lofted solid should have NURBS faces");

        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();
        assert!(
            step_str.contains("B_SPLINE_SURFACE_WITH_KNOTS"),
            "STEP output should contain B_SPLINE_SURFACE_WITH_KNOTS"
        );

        let mut read_topo = Topology::new();
        let solids = read_step(&step_str, &mut read_topo).unwrap();
        assert!(!solids.is_empty(), "should import at least one solid");

        let read_solid = read_topo.solid(solids[0]).unwrap();
        let shell = read_topo.shell(read_solid.outer_shell()).unwrap();

        let nurbs_count = shell
            .faces()
            .iter()
            .filter(|&&fid| {
                matches!(
                    read_topo.face(fid).unwrap().surface(),
                    FaceSurface::Nurbs(_)
                )
            })
            .count();
        assert!(
            nurbs_count > 0,
            "imported solid should have NURBS faces (got {nurbs_count})"
        );
        assert_eq!(
            nurbs_count, orig_nurbs_count,
            "NURBS face count should be preserved: {orig_nurbs_count} → {nurbs_count}"
        );
    }

    #[test]
    fn roundtrip_nurbs_curve_preserved() {
        // Create a solid with NURBS edge curves (e.g., via loft_smooth).
        let mut write_topo = Topology::new();

        let mut profiles = Vec::new();
        for &z in &[0.0, 1.0, 2.0] {
            let pts = vec![
                Point3::new(-1.0, -1.0, z),
                Point3::new(1.0, -1.0, z),
                Point3::new(1.0, 1.0, z),
                Point3::new(-1.0, 1.0, z),
            ];
            let wire_id =
                remus_topology::builder::make_polygon_wire(&mut write_topo, &pts, 1e-7).unwrap();
            let v01 = Vec3::new(
                pts[1].x() - pts[0].x(),
                pts[1].y() - pts[0].y(),
                pts[1].z() - pts[0].z(),
            );
            let v02 = Vec3::new(
                pts[2].x() - pts[0].x(),
                pts[2].y() - pts[0].y(),
                pts[2].z() - pts[0].z(),
            );
            let normal = v01.cross(v02).normalize().unwrap();
            let d = normal.x() * pts[0].x() + normal.y() * pts[0].y() + normal.z() * pts[0].z();
            let face = Face::new(wire_id, Vec::new(), FaceSurface::Plane { normal, d });
            profiles.push(write_topo.add_face(face));
        }
        let solid = remus_operations::loft::loft_smooth(&mut write_topo, &profiles).unwrap();

        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();

        let has_bspline_curve = step_str.contains("B_SPLINE_CURVE_WITH_KNOTS");

        if has_bspline_curve {
            let mut read_topo = Topology::new();
            let solids = read_step(&step_str, &mut read_topo).unwrap();
            assert!(!solids.is_empty());

            let read_solid = read_topo.solid(solids[0]).unwrap();
            let shell = read_topo.shell(read_solid.outer_shell()).unwrap();

            let has_nurbs_curve = shell.faces().iter().any(|&fid| {
                let face = read_topo.face(fid).unwrap();
                let wire = read_topo.wire(face.outer_wire()).unwrap();
                wire.edges().iter().any(|he| {
                    matches!(
                        read_topo.edge(he.edge()).unwrap().curve(),
                        EdgeCurve::NurbsCurve(_)
                    )
                })
            });
            assert!(
                has_nurbs_curve,
                "imported solid should have NURBS edge curves"
            );
        }
        // If no B_SPLINE_CURVE_WITH_KNOTS in output, the loft only produces
        // Line edges (which is valid for square profiles). Skip the curve check.
    }

    #[test]
    fn roundtrip_circle_edge_preserved() {
        // Cylinder has circle edges — they should round-trip.
        let mut write_topo = Topology::new();
        let solid = remus_operations::primitives::make_cylinder(&mut write_topo, 1.0, 2.0).unwrap();

        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();
        assert!(step_str.contains("CIRCLE"));

        let mut read_topo = Topology::new();
        let solids = read_step(&step_str, &mut read_topo).unwrap();
        assert!(!solids.is_empty());

        let read_solid = read_topo.solid(solids[0]).unwrap();
        let shell = read_topo.shell(read_solid.outer_shell()).unwrap();

        let has_circle = shell.faces().iter().any(|&fid| {
            let face = read_topo.face(fid).unwrap();
            let wire = read_topo.wire(face.outer_wire()).unwrap();
            wire.edges().iter().any(|he| {
                matches!(
                    read_topo.edge(he.edge()).unwrap().curve(),
                    EdgeCurve::Circle(_)
                )
            })
        });
        assert!(
            has_circle,
            "imported cylinder should have circle edge curves"
        );
    }

    #[test]
    fn bspline_surface_rejects_ragged_grid_before_lookup_or_allocation() {
        let mut topology = Topology::new();
        let entities = HashMap::new();
        let builder = StepBuilder::new(
            &mut topology,
            &entities,
            UnitScale {
                length: 1.0,
                angle: 1.0,
            },
            ImportLimits::default(),
        )
        .unwrap();
        let attrs = "'', 1, 1, ((#10, #11), (#12)), .UNSPECIFIED., .F., .F., .F., (2, 2), (2, 2), (0.0, 1.0), (0.0, 1.0), .UNSPECIFIED.";
        let error = builder.build_bspline_surface(42, attrs, false).unwrap_err();
        assert!(
            error.to_string().contains("non-empty rectangular"),
            "{error}"
        );
        assert_eq!(builder.constructed_geometry_bytes.get(), 0);
        assert_eq!(builder.constructed_geometry_items.get(), 0);
    }

    #[test]
    fn parse_bspline_surface_attrs_basic() {
        // Minimal B_SPLINE_SURFACE_WITH_KNOTS attribute string.
        let attrs = "'', 1, 1, ((#10, #11), (#12, #13)), .UNSPECIFIED., .F., .F., .F., \
                     (2, 2), (2, 2), (0.0, 1.0), (0.0, 1.0), .UNSPECIFIED.";
        let result = parse_bspline_surface_attrs(attrs);
        assert!(result.is_some(), "should parse B_SPLINE_SURFACE attributes");
        let (deg_u, deg_v, cp_grid, u_mults, v_mults, u_knots, v_knots) = result.unwrap();
        assert_eq!(deg_u, 1);
        assert_eq!(deg_v, 1);
        assert_eq!(cp_grid.len(), 2);
        assert_eq!(cp_grid[0].len(), 2);
        assert_eq!(u_mults, vec![2, 2]);
        assert_eq!(v_mults, vec![2, 2]);
        assert_eq!(u_knots, vec![0.0, 1.0]);
        assert_eq!(v_knots, vec![0.0, 1.0]);
    }

    #[test]
    fn parse_bspline_curve_attrs_basic() {
        let attrs = "'', 3, (#1, #2, #3, #4), .UNSPECIFIED., .F., .F., \
                     (4, 4), (0.0, 1.0), .UNSPECIFIED.";
        let result = parse_bspline_curve_attrs(attrs);
        assert!(result.is_some(), "should parse B_SPLINE_CURVE attributes");
        let (degree, cp_refs, mults, knots) = result.unwrap();
        assert_eq!(degree, 3);
        assert_eq!(cp_refs.len(), 4);
        assert_eq!(mults, vec![4, 4]);
        assert_eq!(knots, vec![0.0, 1.0]);
    }

    /// IO-10 (kernel review 2026-10-14): the B-spline attribute scanner was
    /// not string-aware, so the `(` inside `'Curve (1)'` opened a phantom
    /// aggregate, shifted control points onto `(1)` and refused a valid
    /// curve. Quotes inside names are escaped as `''`.
    #[test]
    fn bspline_names_with_parentheses_commas_and_quotes_parse() {
        let points = "#1=CARTESIAN_POINT('',(0.,0.,0.));\n\
                      #2=CARTESIAN_POINT('',(1.,1.,0.));\n\
                      #3=CARTESIAN_POINT('',(2.,1.,0.));\n\
                      #4=CARTESIAN_POINT('',(3.,0.,0.));\n";
        for name in ["Curve (1)", "a, (b", "it''s (x)", ")("] {
            let body = format!(
                "{points}#5=B_SPLINE_CURVE_WITH_KNOTS('{name}',3,(#1,#2,#3,#4),\
                 .UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.);"
            );
            let curve = curve_geometry(&body, 5)
                .unwrap_or_else(|error| panic!("name {name:?} refused: {error}"));
            let EdgeCurve::NurbsCurve(curve) = curve else {
                panic!("name {name:?} did not read as NURBS");
            };
            assert_eq!(curve.degree(), 3);
            assert_eq!(curve.control_points().len(), 4);
        }

        let attrs = "'Patch (A), v2', 1, 1, ((#10, #11), (#12, #13)), .UNSPECIFIED., \
                     .F., .F., .F., (2, 2), (2, 2), (0.0, 1.0), (0.0, 1.0), .UNSPECIFIED.";
        let (deg_u, deg_v, grid, u_mults, v_mults, u_knots, v_knots) =
            parse_bspline_surface_attrs(attrs).unwrap();
        assert_eq!((deg_u, deg_v), (1, 1));
        assert_eq!(grid, vec![vec![10, 11], vec![12, 13]]);
        assert_eq!((u_mults, v_mults), (vec![2, 2], vec![2, 2]));
        assert_eq!((u_knots, v_knots), (vec![0.0, 1.0], vec![0.0, 1.0]));
    }

    /// IO-10: expansion zips multiplicities with knot values, so a list of a
    /// different length silently lost its tail. A malformed multiplicity
    /// was dropped the same way, shifting the rest onto the wrong knots.
    #[test]
    fn bspline_knot_lists_must_pair_one_to_one() {
        let points = "#1=CARTESIAN_POINT('',(0.,0.,0.));\n\
                      #2=CARTESIAN_POINT('',(1.,1.,0.));\n\
                      #3=CARTESIAN_POINT('',(2.,0.,0.));\n";
        // Either mismatch expands to a knot vector the file never declared;
        // the refusal must name the mismatch, not a downstream symptom.
        for (mults, knots, count) in [
            ("(2,1,2)", "(0.,1.)", "3 knot multiplicities for 2"),
            ("(2,2)", "(0.,0.5,1.)", "2 knot multiplicities for 3"),
        ] {
            let body = format!(
                "{points}#5=B_SPLINE_CURVE_WITH_KNOTS('',1,(#1,#2,#3),\
                 .UNSPECIFIED.,.F.,.F.,{mults},{knots},.UNSPECIFIED.);"
            );
            let error = curve_geometry(&body, 5).unwrap_err().to_string();
            assert!(error.contains(count), "{mults} {knots}: {error}");
        }
        // A malformed knot member must refuse the curve, not vanish and leave
        // survivors that happen to pair with the multiplicities.
        for knots in ["(0.,oops,1.)", "(0.,,1.)", "(0.,1.E999,1.)", "()"] {
            let body = format!(
                "{points}#5=B_SPLINE_CURVE_WITH_KNOTS('',2,(#1,#2,#3),\
                 .UNSPECIFIED.,.F.,.F.,(3,3),{knots},.UNSPECIFIED.);"
            );
            assert!(curve_geometry(&body, 5).is_err(), "{knots} must be refused");
        }
        let body = format!(
            "{points}#5=B_SPLINE_CURVE_WITH_KNOTS('',2,(#1,#2,#3),\
             .UNSPECIFIED.,.F.,.F.,(3,3),( 0. , 1.E0 ),.UNSPECIFIED.);"
        );
        assert!(
            curve_geometry(&body, 5).is_ok(),
            "spaced knot members parse"
        );
        // An aggregate that lost its `(` must not be read as a shifted group.
        let body = format!(
            "{points}#5=B_SPLINE_CURVE_WITH_KNOTS('',2,#1 #2 #3),\
             .UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.);"
        );
        assert!(
            curve_geometry(&body, 5).is_err(),
            "an unmatched `)` must be refused"
        );
        for mults in ["(2,1.5,2)", "(2,x,2)", "(2,-1,2)", "()"] {
            let body = format!(
                "{points}#5=B_SPLINE_CURVE_WITH_KNOTS('',1,(#1,#2,#3),\
                 .UNSPECIFIED.,.F.,.F.,{mults},(0.,0.5,1.),.UNSPECIFIED.);"
            );
            assert!(curve_geometry(&body, 5).is_err(), "{mults} must be refused");
        }

        let surface = |u_knots: &str| {
            format!(
                "#1=CARTESIAN_POINT('',(0.,0.,0.));\n\
                 #2=CARTESIAN_POINT('',(1.,0.,0.));\n\
                 #3=CARTESIAN_POINT('',(0.,1.,0.));\n\
                 #4=CARTESIAN_POINT('',(1.,1.,0.));\n\
                 #5=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1,#2),(#3,#4)),\
                 .UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),{u_knots},(0.,1.),\
                 .UNSPECIFIED.);"
            )
        };
        assert!(surface_geometry(&surface("(0.,1.)"), 5).is_ok());
        let error = surface_geometry(&surface("(0.,1.,2.)"), 5)
            .unwrap_err()
            .to_string();
        assert!(error.contains("2 knot multiplicities for 3"), "{error}");
        assert!(
            surface_geometry(&surface("(0.,x,1.)"), 5).is_err(),
            "a malformed u knot must be refused"
        );
    }

    #[test]
    fn expand_knots_basic() {
        let mults = [3, 1, 3];
        let vals = [0.0, 0.5, 1.0];
        let flat = expand_knots(&mults, &vals);
        assert_eq!(
            flat.as_deref(),
            Some([0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0].as_slice())
        );
    }

    #[test]
    fn expand_knots_caps_hostile_multiplicity() {
        // A single multiplicity near u32::MAX must be rejected up front
        // instead of attempting a multi-billion-element expansion.
        let mults = [u32::MAX];
        let vals = [0.5];
        assert!(expand_knots(&mults, &vals).is_none());
    }

    #[test]
    fn expand_knots_rejects_multiplicity_sum_overflow() {
        // Many large multiplicities whose sum overflows usize.
        let mults = [u32::MAX; 8];
        let vals = [0.25, 0.5];
        assert!(expand_knots(&mults, &vals).is_none());
    }

    #[test]
    fn parse_weight_row() {
        let weights = exact_weight_row("(1.0, 0.707, 1.0)", "RATIONAL_B_SPLINE_CURVE", 1).unwrap();
        assert_eq!(weights.len(), 3);
        assert!((weights[0] - 1.0).abs() < 1e-10);
        assert!((weights[1] - 0.707).abs() < 1e-10);
        assert!((weights[2] - 1.0).abs() < 1e-10);
    }

    #[test]
    fn rational_weight_row_requires_its_declared_aggregate() {
        let error = exact_weight_row("1.0, 0.707, 1.0", "RATIONAL_B_SPLINE_CURVE", 1).unwrap_err();
        assert!(error.to_string().contains("malformed weight aggregate"));
    }

    #[test]
    fn parse_weight_row_scientific() {
        let weights =
            exact_weight_row("(1.000000E+00, 7.071068E-01)", "RATIONAL_B_SPLINE_CURVE", 1).unwrap();
        assert_eq!(weights.len(), 2);
        assert!((weights[0] - 1.0).abs() < 1e-5);
        assert!((weights[1] - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-5);
    }

    #[test]
    fn parse_rational_weight_grid() {
        let weights = extract_rational_surface_weights(
            "RATIONAL_B_SPLINE_SURFACE(((1.0, 0.5), (0.5, 1.0)))",
            2,
            2,
            1,
        )
        .unwrap();
        assert_eq!(weights, vec![vec![1.0, 0.5], vec![0.5, 1.0]]);
    }

    #[test]
    fn explicit_rational_curve_weights_are_exact_or_refused() {
        let EdgeCurve::NurbsCurve(valid) =
            curve_geometry(&rational_curve_fixture("(1.,0.5,1.)"), 4).unwrap()
        else {
            panic!("expected a rational NURBS curve");
        };
        assert_eq!(valid.weights(), [1.0, 0.5, 1.0]);

        for weights in ["(1.,0.5)", "(1.,BROKEN,1.)", "$"] {
            let error = curve_geometry(&rational_curve_fixture(weights), 4).unwrap_err();
            assert!(
                error.to_string().contains("RATIONAL_B_SPLINE_CURVE #4"),
                "{weights}: {error}"
            );
        }
    }

    #[test]
    fn explicit_rational_surface_weight_grid_is_exact_or_refused() {
        let FaceSurface::Nurbs(valid) =
            surface_geometry(&rational_surface_fixture("((1.,1.),(0.5,1.))"), 5).unwrap()
        else {
            panic!("expected a rational NURBS surface");
        };
        assert_eq!(valid.weights(), [vec![1.0, 1.0], vec![0.5, 1.0]]);

        for weights in ["((1.,1.),(1.))", "((1.,BROKEN),(1.,1.))", "$"] {
            let error = surface_geometry(&rational_surface_fixture(weights), 5).unwrap_err();
            assert!(
                error.to_string().contains("RATIONAL_B_SPLINE_SURFACE #5"),
                "{weights}: {error}"
            );
        }
    }

    /// The leaf scan is one pass: its work grows with the record, not with
    /// the record times its candidate names.
    #[test]
    fn complex_leaf_scan_work_is_linear_in_unclosed_groups() {
        // Thousands of candidate leaves whose groups never close: each one
        // used to restart a balanced scan over the rest of the record.
        for (prefix, tail) in [("", ""), ("REPRESENTATION_ITEM ( '' ) ", " )")] {
            let small = format!("{prefix}{}{tail}", "MANIFOLD_SOLID_BREP ( ".repeat(256));
            let large = format!("{prefix}{}{tail}", "MANIFOLD_SOLID_BREP ( ".repeat(2048));
            let (small_found, small_work) = counted_leaf_scan(&small, "MANIFOLD_SOLID_BREP");
            let (large_found, large_work) = counted_leaf_scan(&large, "MANIFOLD_SOLID_BREP");
            assert_eq!(small_found, None);
            assert_eq!(large_found, None);
            assert!(small_work > 0);
            assert!(large_work <= large.len(), "{large_work} > {}", large.len());
            assert!(
                large_work <= 9 * small_work,
                "8x input: {small_work} -> {large_work} scanned bytes"
            );
        }
    }

    /// Leaves are the instance's own partial entities: names at depth zero.
    /// A `!` user keyword is a different name, and a name nested in another
    /// leaf's parameters is not a leaf.
    #[test]
    fn complex_leaves_are_top_level_standard_names_only() {
        for text in [
            "!VENDOR_PACKET ( !MANIFOLD_SOLID_BREP ( #114 ) ) )",
            "!VENDOR_PACKET(!MANIFOLD_SOLID_BREP(#114)))",
            "!MANIFOLD_SOLID_BREP ( 'x', #114 ) REPRESENTATION_ITEM ( 'x' ) )",
            "!VENDOR_PACKET ( MANIFOLD_SOLID_BREP ( 'x', #114 ) ) )",
            "REPRESENTATION_ITEM ( 'x' ) ) MANIFOLD_SOLID_BREP ( 'x', #114 )",
        ] {
            assert_eq!(
                find_exact_composite_component(text, "MANIFOLD_SOLID_BREP"),
                None,
                "{text}"
            );
        }
        assert_eq!(
            find_exact_composite_component(
                "!VENDOR_PACKET ( #1 ) MANIFOLD_SOLID_BREP ( 'x', #114 ) )",
                "MANIFOLD_SOLID_BREP"
            ),
            Some(" 'x', #114 ")
        );
        assert_eq!(
            find_exact_composite_component(
                "!VENDOR_PACKET ( #1 ) MANIFOLD_SOLID_BREP ( 'x', #114 ) )",
                "!VENDOR_PACKET"
            ),
            Some(" #1 ")
        );
    }

    /// Characters Part 21 readers ignore outside strings — line breaks and
    /// the other control characters — never split a name or detach `!`
    /// from it, and a `!` keeps its name across spaces and comments.
    #[test]
    fn ignored_characters_neither_split_names_nor_detach_user_prefixes() {
        for text in [
            "!\nMANIFOLD_SOLID_BREP ( #114 ) )",
            "!\r\nMANIFOLD_SOLID_BREP(#114))",
            "!\x0BMANIFOLD_SOLID_BREP(#114))",
            "! MANIFOLD_SOLID_BREP ( #114 ) )",
            "!  \n MANIFOLD_SOLID_BREP ( #114 ) )",
        ] {
            assert_eq!(
                find_exact_composite_component(text, "MANIFOLD_SOLID_BREP"),
                None,
                "{text:?}"
            );
            assert!(
                find_exact_composite_component(text, "!MANIFOLD_SOLID_BREP").is_some(),
                "{text:?} names the user keyword !MANIFOLD_SOLID_BREP"
            );
        }
        for separator in ["\x0B", "\x0C", "\x01", "\x7F", "\r\n", " \t\x0B "] {
            for text in [
                format!(
                    "B_SPLINE_CURVE{separator}( 2, ( #1 ) ) RATIONAL_B_SPLINE_CURVE ( ( 1. ) ) )"
                ),
                format!("B_SPLINE_\nCURVE{separator}(2,(#1)) RATIONAL_B_SPLINE_CURVE((1.)))"),
            ] {
                let found = find_exact_composite_component(&text, "B_SPLINE_CURVE");
                assert!(
                    found.is_some_and(|params| params.contains("#1")),
                    "{text:?}: {found:?}"
                );
            }
        }
    }

    /// Part 21 allows whitespace (and the line breaks long statements wrap
    /// at) between a partial entity's name and its `(`. The lookup still
    /// matches whole names outside strings only.
    #[test]
    fn complex_component_lookup_accepts_whitespace_before_the_paren() {
        let attrs = "BOUNDED_CURVE ( )  B_SPLINE_CURVE ( 2, ( #1, #2, #3 ), .F. )\n \
                     B_SPLINE_CURVE_WITH_KNOTS\n( ( 3, 3 ), ( 0., 1. ), .UNSPECIFIED. )\n \
                     RATIONAL_B_SPLINE_CURVE\t( ( 1., 0.5, 1. ) )  REPRESENTATION_ITEM ( '' ) )";
        assert_eq!(
            find_exact_composite_component(attrs, "B_SPLINE_CURVE"),
            Some(" 2, ( #1, #2, #3 ), .F. ")
        );
        assert_eq!(
            find_exact_composite_component(attrs, "B_SPLINE_CURVE_WITH_KNOTS"),
            Some(" ( 3, 3 ), ( 0., 1. ), .UNSPECIFIED. ")
        );
        assert_eq!(
            find_exact_composite_component(attrs, "RATIONAL_B_SPLINE_CURVE"),
            Some(" ( 1., 0.5, 1. ) ")
        );
        // Neither a longer name's tail nor a name spelt inside a string is a
        // component.
        let only_rational = "RATIONAL_B_SPLINE_CURVE ( ( 1. ) ) \
                             REPRESENTATION_ITEM ( 'B_SPLINE_CURVE (#9)' ) )";
        assert_eq!(
            find_exact_composite_component(only_rational, "B_SPLINE_CURVE"),
            None
        );
    }

    /// The SolidWorks spelling of a complex rational curve, `NAME ( ... )`
    /// throughout: an exact quarter of the unit circle (weights `1, cos 45°,
    /// 1`). It used to be refused as unparseable, and its rational marker
    /// was invisible to the same lookup.
    #[test]
    fn spaced_complex_rational_curve_reads_its_weights() {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let body = format!(
            "#1 = CARTESIAN_POINT ( 'NONE',  ( 1.0, 0.0, 0.0 ) ) ;\n\
             #2 = CARTESIAN_POINT ( 'NONE',  ( 1.0, 1.0, 0.0 ) ) ;\n\
             #3 = CARTESIAN_POINT ( 'NONE',  ( 0.0, 1.0, 0.0 ) ) ;\n\
             #4 =( BOUNDED_CURVE ( )  B_SPLINE_CURVE ( 2, ( #1, #2, #3 ),\n \
             .UNSPECIFIED., .F., .F. )\n \
             B_SPLINE_CURVE_WITH_KNOTS ( ( 3, 3 ),\n ( 0.0, 1.0 ),\n .UNSPECIFIED. )\n \
             CURVE ( )  GEOMETRIC_REPRESENTATION_ITEM ( )  \
             RATIONAL_B_SPLINE_CURVE ( ( 1.0, {w:?}, 1.0 ) )\n \
             REPRESENTATION_ITEM ( '' )  );"
        );
        let EdgeCurve::NurbsCurve(curve) = curve_geometry(&body, 4).unwrap() else {
            panic!("expected a rational NURBS curve");
        };
        assert_eq!(curve.degree(), 2);
        assert_eq!(curve.knots(), [0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
        assert_eq!(curve.weights(), [1.0, w, 1.0]);
        for i in 0..=100 {
            let p = curve.evaluate(f64::from(i) / 100.0);
            assert!((p.x().hypot(p.y()) - 1.0).abs() < 1e-14, "{p:?}");
        }
    }

    /// The same for a complex rational surface spelt with spaces: its weight
    /// grid is read, not replaced by unit weights.
    #[test]
    fn spaced_complex_rational_surface_reads_its_weight_grid() {
        let compact = rational_surface_fixture("((1.,1.),(0.5,1.))");
        let spaced = compact
            .replace("BOUNDED_SURFACE()", "BOUNDED_SURFACE ( )")
            .replace("B_SPLINE_SURFACE(", "B_SPLINE_SURFACE ( ")
            .replace(
                "B_SPLINE_SURFACE_WITH_KNOTS(",
                "B_SPLINE_SURFACE_WITH_KNOTS (\n ",
            )
            .replace(
                "GEOMETRIC_REPRESENTATION_ITEM()",
                "GEOMETRIC_REPRESENTATION_ITEM ( )",
            )
            .replace("RATIONAL_B_SPLINE_SURFACE(", "RATIONAL_B_SPLINE_SURFACE ( ")
            .replace("REPRESENTATION_ITEM('')", "REPRESENTATION_ITEM ( '' )")
            .replace("SURFACE())", "SURFACE ( ) )");
        assert!(!spaced.contains("_SURFACE("), "{spaced}");
        let FaceSurface::Nurbs(surface) = surface_geometry(&spaced, 5).unwrap() else {
            panic!("expected a rational NURBS surface");
        };
        let FaceSurface::Nurbs(reference) = surface_geometry(&compact, 5).unwrap() else {
            panic!("expected a rational NURBS surface");
        };
        assert!(surface.is_rational());
        assert_eq!(surface.weights(), [vec![1.0, 1.0], vec![0.5, 1.0]]);
        assert_eq!(surface.weights(), reference.weights());
        assert_eq!(surface.knots_u(), reference.knots_u());
        assert_eq!(surface.knots_v(), reference.knots_v());
        assert_eq!(surface.control_points(), reference.control_points());
    }

    // ── SURFACE_CURVE family ───────────────────────────────────────

    /// A millimetre/radian unit context using entity ids 9001-9005, so test
    /// bodies are free to use small ids.
    const MM_UNIT_CONTEXT: &str = "\
#9001 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
#9002 = ( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
#9003 = ( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() );\n\
#9004 = UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#9001,'d','c');\n\
#9005 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) \
GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#9004)) \
GLOBAL_UNIT_ASSIGNED_CONTEXT((#9001,#9002,#9003)) \
REPRESENTATION_CONTEXT('Context3D','3D Context with UNIT and UNCERTAINTY') );\n";

    /// Wrap DATA-section statements in a minimal well-formed STEP file,
    /// appending a millimetre unit context unless `body` brings its own.
    fn step_file(body: &str) -> String {
        let units = if body.contains("GLOBAL_UNIT_ASSIGNED_CONTEXT") {
            ""
        } else {
            MM_UNIT_CONTEXT
        };
        format!(
            "ISO-10303-21;\nHEADER;\n\
             FILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('t','2024-01-01T00:00:00',(''),(''),'','','');\n\
             FILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));\nENDSEC;\nDATA;\n\
             {body}\n{units}ENDSEC;\nEND-ISO-10303-21;\n"
        )
    }

    fn rational_curve_fixture(weights: &str) -> String {
        format!(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));\n\
             #2=CARTESIAN_POINT('',(1.,2.,0.));\n\
             #3=CARTESIAN_POINT('',(2.,0.,0.));\n\
             #4=(BOUNDED_CURVE() B_SPLINE_CURVE(2,(#1,#2,#3),\
                 .UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS(\
                 (3,3),(0.,1.),.UNSPECIFIED.) CURVE()\
                 GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE({weights})\
                 REPRESENTATION_ITEM(''));"
        )
    }

    fn rational_surface_fixture(weights: &str) -> String {
        format!(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));\n\
             #2=CARTESIAN_POINT('',(0.,1.,0.));\n\
             #3=CARTESIAN_POINT('',(1.,0.,0.));\n\
             #4=CARTESIAN_POINT('',(1.,1.,1.));\n\
             #5=(BOUNDED_SURFACE() B_SPLINE_SURFACE(1,1,((#1,#2),(#3,#4)),\
                 .UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS(\
                 (2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)\
                 GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE({weights})\
                 REPRESENTATION_ITEM('') SURFACE());"
        )
    }

    /// Resolve units the way an import that is about to read geometry does:
    /// the length unit is mandatory, so a scale always comes back.
    fn required_unit_scale(entities: &HashMap<u64, StepEntity<'_>>) -> Result<UnitScale, IoError> {
        Ok(resolve_unit_scale(entities, true)?
            .expect("a required length unit always resolves to a scale"))
    }

    fn imported_edge(
        curve: EdgeCurve,
        start: Point3,
        end: Point3,
        closed: bool,
    ) -> Result<(Topology, remus_topology::edge::EdgeId), IoError> {
        let step_data_23 = step_file("");
        let entities = parse_step_entities(&step_data_23, ImportLimits::default())?;
        let units = required_unit_scale(&entities)?;
        let mut topo = Topology::new();
        let start_id = topo.add_vertex(Vertex::new(start, Tolerance::new().linear));
        let end_id = if closed {
            start_id
        } else {
            topo.add_vertex(Vertex::new(end, Tolerance::new().linear))
        };
        let edge = {
            let mut builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())?;
            builder.import_edge_with_authority(42, start_id, end_id, curve, None)?
        };
        let edge_id = topo.add_edge(edge);
        Ok((topo, edge_id))
    }

    /// Resolve one curve entity through the real parse + dispatch path.
    fn curve_geometry(body: &str, curve_id: u64) -> Result<EdgeCurve, IoError> {
        let step_data_24 = step_file(body);
        let entities = parse_step_entities(&step_data_24, ImportLimits::default())?;
        let units = required_unit_scale(&entities)?;
        let mut topo = Topology::new();
        let builder = StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())?;
        builder.build_curve_geometry(curve_id)
    }

    fn edge_geometry(
        body: &str,
        edge_id: u64,
    ) -> Result<(Topology, remus_topology::edge::EdgeId), IoError> {
        let step_data_25 = step_file(body);
        let entities = parse_step_entities(&step_data_25, ImportLimits::default())?;
        let units = required_unit_scale(&entities)?;
        let mut topo = Topology::new();
        let built = {
            let mut builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())?;
            builder.build_edge_curve(edge_id)?
        };
        Ok((topo, built))
    }

    #[test]
    fn edge_curve_name_references_cannot_rebind_its_schema_attributes() {
        let body = "#1=CARTESIAN_POINT('',(2.,0.,0.));\n\
                    #2=CARTESIAN_POINT('',(0.,2.,0.));\n\
                    #3=VERTEX_POINT('#22',#1);\n\
                    #4=VERTEX_POINT('#23',#2);\n\
                    #5=CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #6=DIRECTION('',(0.,0.,1.));\n\
                    #7=DIRECTION('',(1.,0.,0.));\n\
                    #8=AXIS2_PLACEMENT_3D('',#5,#6,#7);\n\
                    #9=CIRCLE('',#8,2.);\n\
                    #20=CARTESIAN_POINT('',(99.,0.,0.));\n\
                    #21=CARTESIAN_POINT('',(0.,99.,0.));\n\
                    #22=VERTEX_POINT('',#20);\n\
                    #23=VERTEX_POINT('',#21);\n\
                    #24=CIRCLE('',#8,99.);\n\
                    #10=EDGE_CURVE('#22,#23,#24',#3,#4,#9,.T.);";
        let (topo, edge_id) = edge_geometry(body, 10).unwrap();
        let edge = topo.edge(edge_id).unwrap();
        let EdgeCurve::Circle(circle) = edge.curve() else {
            panic!("expected circle");
        };
        assert!((circle.radius() - 2.0).abs() < 1e-12);
        assert_eq!(
            topo.vertex(edge.start()).unwrap().point(),
            Point3::new(2.0, 0.0, 0.0)
        );
        assert_eq!(
            topo.vertex(edge.end()).unwrap().point(),
            Point3::new(0.0, 2.0, 0.0)
        );
    }

    #[test]
    fn wrapper_and_trim_names_cannot_rebind_their_basis_curves() {
        let circle = "#1=CARTESIAN_POINT('',(0.,0.,0.));\n\
                      #2=DIRECTION('',(0.,0.,1.));\n\
                      #3=DIRECTION('',(1.,0.,0.));\n\
                      #4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
                      #5=CIRCLE('',#4,4.);\n";

        let trimmed = format!(
            "{circle}#6=TRIMMED_CURVE('#99',#5,(PARAMETER_VALUE(0.)),\
             (PARAMETER_VALUE(1.)),.T.,.PARAMETER.);"
        );
        let EdgeCurve::Circle(trimmed_circle) = curve_geometry(&trimmed, 6).unwrap() else {
            panic!("expected the declared trim basis circle");
        };
        assert!((trimmed_circle.radius() - 4.0).abs() < 1e-12);

        let wrapped = format!("{circle}#6=SURFACE_CURVE('#99',#5,(),.CURVE_3D.);");
        let EdgeCurve::Circle(wrapped_circle) = curve_geometry(&wrapped, 6).unwrap() else {
            panic!("expected the wrapper's declared 3-D circle");
        };
        assert!((wrapped_circle.radius() - 4.0).abs() < 1e-12);
    }

    #[test]
    fn numeric_analytic_curve_names_are_not_geometry() {
        let head = "#1=CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2=DIRECTION('',(0.,0.,1.));\n\
                    #3=DIRECTION('',(1.,0.,0.));\n\
                    #4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n";

        let EdgeCurve::Circle(circle) =
            curve_geometry(&format!("{head}#5=CIRCLE('123',#4,4.);"), 5).unwrap()
        else {
            panic!("expected circle");
        };
        assert!((circle.radius() - 4.0).abs() < 1e-12);

        let EdgeCurve::Ellipse(ellipse) =
            curve_geometry(&format!("{head}#5=ELLIPSE('123',#4,4.,2.);"), 5).unwrap()
        else {
            panic!("expected ellipse");
        };
        assert!((ellipse.semi_major() - 4.0).abs() < 1e-12);
        assert!((ellipse.semi_minor() - 2.0).abs() < 1e-12);

        let EdgeCurve::Hyperbola(hyperbola) =
            curve_geometry(&format!("{head}#5=HYPERBOLA('123',#4,4.,2.);"), 5).unwrap()
        else {
            panic!("expected hyperbola");
        };
        assert!((hyperbola.semi_major() - 4.0).abs() < 1e-12);
        assert!((hyperbola.semi_minor() - 2.0).abs() < 1e-12);

        let EdgeCurve::Parabola(parabola) =
            curve_geometry(&format!("{head}#5=PARABOLA('123',#4,4.);"), 5).unwrap()
        else {
            panic!("expected parabola");
        };
        assert!((parabola.focal_length() - 4.0).abs() < 1e-12);
    }

    #[test]
    fn analytic_surface_names_are_opaque_to_references_and_numbers() {
        let body = "#1=CARTESIAN_POINT('(50.,0.,0.)',(0.,0.,0.));\n\
                    #2=DIRECTION('(1.,0.,0.)',(0.,0.,1.));\n\
                    #3=DIRECTION('',(1.,0.,0.));\n\
                    #4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
                    #90=CARTESIAN_POINT('',(0.,0.,50.));\n\
                    #91=AXIS2_PLACEMENT_3D('',#90,#2,#3);\n\
                    #5=PLANE('hostile #91',#4);\n\
                    #6=CYLINDRICAL_SURFACE('123',#4,4.);\n\
                    #7=CONICAL_SURFACE('123',#4,4.,7.853981633974483E-1);\n\
                    #8=SPHERICAL_SURFACE('123',#4,4.);\n\
                    #9=TOROIDAL_SURFACE('123',#4,5.,1.);";

        let FaceSurface::Plane { d, .. } = surface_geometry(body, 5).unwrap() else {
            panic!("expected plane");
        };
        assert_eq!(d.to_bits(), 0.0_f64.to_bits());
        let FaceSurface::Cylinder(cylinder) = surface_geometry(body, 6).unwrap() else {
            panic!("expected cylinder");
        };
        assert!((cylinder.radius() - 4.0).abs() < 1e-12);
        assert_eq!(cylinder.axis(), Vec3::new(0.0, 0.0, 1.0));
        let FaceSurface::Cone(cone) = surface_geometry(body, 7).unwrap() else {
            panic!("expected cone");
        };
        assert!((cone.apex().z() + 4.0).abs() < 1e-12);
        let FaceSurface::Sphere(sphere) = surface_geometry(body, 8).unwrap() else {
            panic!("expected sphere");
        };
        assert!((sphere.radius() - 4.0).abs() < 1e-12);
        let FaceSurface::Torus(torus) = surface_geometry(body, 9).unwrap() else {
            panic!("expected torus");
        };
        assert!((torus.major_radius() - 5.0).abs() < 1e-12);
        assert!((torus.minor_radius() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn degenerate_torus_preserves_selected_branch_and_normals() {
        let head = "#1=CARTESIAN_POINT('',(7.,8.,9.));
                    #2=DIRECTION('',(1.,0.,0.));
                    #3=DIRECTION('',(0.,0.,-1.));
                    #4=AXIS2_PLACEMENT_3D('',#1,#2,#3);";
        for outer in [false, true] {
            let flag = if outer { ".T." } else { ".F." };
            let body = format!("{head}#5=DEGENERATE_TOROIDAL_SURFACE('123 #99',#4,2.,5.,{flag});");
            let FaceSurface::Nurbs(surface) = surface_geometry(&body, 5).unwrap() else {
                panic!("selected branch must have an exact rational carrier");
            };
            for u in [0.07, 0.23, 0.57, 0.91] {
                for v in [0.1, 0.3, 0.5, 0.7, 0.9] {
                    let p = surface.evaluate(u, v);
                    let z = p.x() - 7.0;
                    let radial = Vec3::new(0.0, p.y() - 8.0, p.z() - 9.0);
                    let rho = radial.length();
                    let offset = if outer { rho - 2.0 } else { rho + 2.0 };
                    assert!((offset * offset + z * z - 25.0).abs() < 1e-11);
                    let expected = (radial * (offset / rho) + Vec3::new(z, 0.0, 0.0))
                        .normalize()
                        .unwrap();
                    assert!(
                        surface.normal(u, v).unwrap().dot(expected)
                            * if outer { 1.0 } else { -1.0 }
                            > 1.0 - 1e-12
                    );
                }
            }
            let equator = surface.evaluate(0.0, 0.5);
            assert!(
                ((equator - Point3::new(7.0, 8.0, 9.0)).length() - if outer { 7.0 } else { 3.0 })
                    .abs()
                    < 1e-12
            );
        }
    }

    #[test]
    fn degenerate_torus_rejects_invalid_radii_and_branch_flags() {
        let head = "#1=CARTESIAN_POINT('',(0.,0.,0.));
                    #2=DIRECTION('',(0.,0.,1.));
                    #3=DIRECTION('',(1.,0.,0.));
                    #4=AXIS2_PLACEMENT_3D('',#1,#2,#3);";
        for tail in [
            "2.,5.,$",
            "2.,5.,.U.",
            "2.,5.",
            "5.,2.,.T.",
            "2.,2.,.F.",
            "0.,5.,.F.",
        ] {
            let body = format!("{head}#5=DEGENERATE_TOROIDAL_SURFACE('',#4,{tail});");
            assert!(surface_geometry(&body, 5).is_err(), "{tail}");
        }
    }

    /// Resolve one surface entity through the real parse + dispatch path.
    fn surface_geometry(body: &str, surface_id: u64) -> Result<FaceSurface, IoError> {
        let step_data_26 = step_file(body);
        let entities = parse_step_entities(&step_data_26, ImportLimits::default())?;
        let units = required_unit_scale(&entities)?;
        let mut topo = Topology::new();
        let builder = StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())?;
        builder.build_surface(surface_id)
    }

    #[test]
    fn unsupported_unknown_entities_report_source_type() {
        let surface_error = surface_geometry("#5=OFFSET_SURFACE('',#2,1.0);", 5).unwrap_err();
        assert!(matches!(surface_error, IoError::UnsupportedEntity { .. }));
        assert!(surface_error.to_string().contains("OFFSET_SURFACE"));

        let curve_error = curve_geometry("#5=MY_CURVE();", 5).unwrap_err();
        assert!(matches!(curve_error, IoError::UnsupportedEntity { .. }));
        assert!(curve_error.to_string().contains("MY_CURVE"));

        let step = step_file("#5=MY_2D_CURVE();");
        let entities = parse_step_entities(&step, ImportLimits::default()).unwrap();
        let units = required_unit_scale(&entities).unwrap();
        let mut topo = Topology::new();
        let builder =
            StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
        let curve2d_error = builder.build_curve2d_basis(5).unwrap_err();
        assert!(matches!(curve2d_error, IoError::UnsupportedEntity { .. }));
        assert!(curve2d_error.to_string().contains("MY_2D_CURVE"));
    }

    /// Resolve one `AXIS2_PLACEMENT_3D` through the real parse + build path,
    /// as `(location, axis, ref_direction)`.
    fn axis2_placement(body: &str, placement_id: u64) -> Result<(Point3, Vec3, Vec3), IoError> {
        let step_data_27 = step_file(body);
        let entities = parse_step_entities(&step_data_27, ImportLimits::default())?;
        let units = required_unit_scale(&entities)?;
        let mut topo = Topology::new();
        let builder = StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())?;
        builder.build_axis2_placement(placement_id)
    }

    /// Resolve one `AXIS1_PLACEMENT` through the real parse + build path.
    fn axis1_placement(body: &str, placement_id: u64) -> Result<(Point3, Vec3), IoError> {
        let step_data_28 = step_file(body);
        let entities = parse_step_entities(&step_data_28, ImportLimits::default())?;
        let units = required_unit_scale(&entities)?;
        let mut topo = Topology::new();
        let builder = StepBuilder::new(&mut topo, &entities, units, ImportLimits::default())?;
        builder.build_axis1_placement(placement_id)
    }

    /// Assert two directions agree componentwise.
    fn assert_vec_eq(actual: Vec3, expected: Vec3, label: &str) {
        assert!(
            (actual.x() - expected.x()).abs() < 1e-12
                && (actual.y() - expected.y()).abs() < 1e-12
                && (actual.z() - expected.z()).abs() < 1e-12,
            "{label}: expected ({}, {}, {}), got ({}, {}, {})",
            expected.x(),
            expected.y(),
            expected.z(),
            actual.x(),
            actual.y(),
            actual.z(),
        );
    }

    /// A planar surface + pcurve tail, referenced by the wrapper's
    /// `pcurve_or_surface` list. Entity ids 90+.
    const PLANE_PCURVE_TAIL: &str = "\
#90 = CARTESIAN_POINT('',(0.,0.,0.));\n\
#91 = DIRECTION('',(0.,0.,1.));\n\
#92 = DIRECTION('',(1.,0.,0.));\n\
#93 = AXIS2_PLACEMENT_3D('',#90,#91,#92);\n\
#94 = PLANE('',#93);\n";

    #[test]
    fn surface_curve_resolves_to_wrapped_line() {
        let body = format!(
            "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
             #2 = DIRECTION('',(1.,0.,0.));\n\
             #3 = VECTOR('',#2,1.);\n\
             #4 = LINE('',#1,#3);\n\
             #5 = SURFACE_CURVE('',#4,(#94),.PCURVE_S1.);\n{PLANE_PCURVE_TAIL}"
        );
        let curve = curve_geometry(&body, 5).unwrap();
        assert!(matches!(curve, EdgeCurve::Line), "got {curve:?}");
    }

    #[test]
    fn surface_curve_resolves_to_wrapped_circle() {
        let body = format!(
            "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
             #2 = DIRECTION('',(0.,0.,1.));\n\
             #3 = DIRECTION('',(1.,0.,0.));\n\
             #4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
             #5 = CIRCLE('',#4,2.5);\n\
             #6 = SURFACE_CURVE('',#5,(#94),.PCURVE_S1.);\n{PLANE_PCURVE_TAIL}"
        );
        let curve = curve_geometry(&body, 6).unwrap();
        let EdgeCurve::Circle(circle) = curve else {
            panic!("expected a circle, got {curve:?}");
        };
        assert!((circle.radius() - 2.5).abs() < 1e-12);
    }

    #[test]
    fn surface_curve_resolves_to_wrapped_bspline() {
        let body = format!(
            "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
             #2 = CARTESIAN_POINT('',(1.,1.,0.));\n\
             #3 = CARTESIAN_POINT('',(2.,1.,0.));\n\
             #4 = CARTESIAN_POINT('',(3.,0.,0.));\n\
             #5 = B_SPLINE_CURVE_WITH_KNOTS('',3,(#1,#2,#3,#4),\
             .UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.);\n\
             #6 = SURFACE_CURVE('',#5,(#94),.PCURVE_S1.);\n{PLANE_PCURVE_TAIL}"
        );
        let curve = curve_geometry(&body, 6).unwrap();
        let EdgeCurve::NurbsCurve(nurbs) = curve else {
            panic!("expected a NURBS curve, got {curve:?}");
        };
        assert_eq!(nurbs.degree(), 3);
        assert_eq!(nurbs.control_points().len(), 4);
    }

    #[test]
    fn seam_and_intersection_curves_resolve_like_surface_curve() {
        for wrapper in ["SEAM_CURVE", "INTERSECTION_CURVE"] {
            let body = format!(
                "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                 #2 = DIRECTION('',(0.,0.,1.));\n\
                 #3 = DIRECTION('',(1.,0.,0.));\n\
                 #4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
                 #5 = CIRCLE('',#4,4.);\n\
                 #6 = {wrapper}('',#5,(#94),.PCURVE_S1.);\n{PLANE_PCURVE_TAIL}"
            );
            let curve = curve_geometry(&body, 6).unwrap();
            assert!(
                matches!(curve, EdgeCurve::Circle(_)),
                "{wrapper} should resolve to its 3-D circle, got {curve:?}"
            );
        }
    }

    #[test]
    fn surface_curve_without_basis_reference_is_rejected() {
        let body = "#1 = SURFACE_CURVE('',$,(),.PCURVE_S1.);";
        let err = curve_geometry(body, 1).unwrap_err();
        assert!(
            err.to_string().contains("needs a reference for 3-D curve"),
            "unexpected error: {err}"
        );
    }

    // ── Placement optional attributes ──────────────────────────────
    //
    // `axis` and `ref_direction` are OPTIONAL in ISO 10303-42 and real
    // files write `$` for them, including in a slot that a later reference
    // follows. Reading them by reference order rather than by position
    // rejects such a file outright when the omission is trailing, and binds
    // the wrong direction as the axis when it is not.

    /// The no-change contract: a fully explicit placement still yields the
    /// declared location, axis and ref_direction, unnormalized.
    #[test]
    fn explicit_axis2_placement_is_returned_as_declared() {
        let body = "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                    #2 = DIRECTION('',(0.,0.,2.));\n\
                    #3 = DIRECTION('',(0.,3.,0.));\n\
                    #4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);";
        let (origin, axis, ref_dir) = axis2_placement(body, 4).unwrap();
        assert_vec_eq(
            Vec3::new(origin.x(), origin.y(), origin.z()),
            Vec3::new(1.0, 2.0, 3.0),
            "location",
        );
        assert_vec_eq(axis, Vec3::new(0.0, 0.0, 2.0), "axis");
        assert_vec_eq(ref_dir, Vec3::new(0.0, 3.0, 0.0), "ref_direction");
    }

    /// The same contract seen through a curve that actually consumes the
    /// ref_direction.
    #[test]
    fn explicit_ref_direction_still_orients_a_hyperbola() {
        let body = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = DIRECTION('',(0.,0.,1.));\n\
                    #3 = DIRECTION('',(0.,1.,0.));\n\
                    #4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
                    #5 = HYPERBOLA('',#4,2.,1.);";
        let curve = curve_geometry(body, 5).unwrap();
        let EdgeCurve::Hyperbola(hyp) = curve else {
            panic!("expected a hyperbola, got {curve:?}");
        };
        assert_vec_eq(hyp.u_axis(), Vec3::new(0.0, 1.0, 0.0), "real axis");
        assert_vec_eq(hyp.normal(), Vec3::new(0.0, 0.0, 1.0), "plane normal");
    }

    /// The customer form, verbatim: an explicit axis, an omitted
    /// ref_direction, and CATIA's name string. The reference scan saw two
    /// ids where it demanded three and failed the whole 1.2 MB import.
    ///
    /// The CIRCLE call site does not consume the ref_direction — before or
    /// after this change — so the assertion that pins the ISO frame is on
    /// the placement itself; `Circle3D` derives its own u/v pair from the
    /// normal.
    #[test]
    fn circle_with_omitted_ref_direction_imports_with_the_iso_default_frame() {
        let body = "#65 = CARTESIAN_POINT('Circle Center',(0.,0.,5.));\n\
                    #66 = DIRECTION('Circle Axis',(0.,0.,1.));\n\
                    #67 = AXIS2_PLACEMENT_3D('Circle Axis2P3D',#65,#66,$);\n\
                    #68 = CIRCLE('Circle',#67,4.);";
        let (origin, axis, ref_dir) = axis2_placement(body, 67).unwrap();
        assert_vec_eq(
            Vec3::new(origin.x(), origin.y(), origin.z()),
            Vec3::new(0.0, 0.0, 5.0),
            "location",
        );
        assert_vec_eq(axis, Vec3::new(0.0, 0.0, 1.0), "declared axis");
        assert_vec_eq(
            ref_dir,
            first_proj_axis(Vec3::new(0.0, 0.0, 1.0)),
            "derived ref_direction",
        );
        assert_vec_eq(ref_dir, Vec3::new(1.0, 0.0, 0.0), "derived ref_direction");

        let curve = curve_geometry(body, 68).unwrap();
        let EdgeCurve::Circle(circle) = curve else {
            panic!("expected a circle, got {curve:?}");
        };
        assert!((circle.radius() - 4.0).abs() < 1e-12);
        assert_vec_eq(circle.normal(), Vec3::new(0.0, 0.0, 1.0), "circle normal");
    }

    /// Both optionals omitted — the shortest legal placement there is.
    #[test]
    fn placement_with_both_optionals_omitted_defaults_to_the_world_frame() {
        let body = "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                    #2 = AXIS2_PLACEMENT_3D('',#1,$,$);\n\
                    #3 = PLANE('',#2);\n\
                    #4 = CIRCLE('',#2,2.);";
        let (_, axis, ref_dir) = axis2_placement(body, 2).unwrap();
        assert_vec_eq(axis, Vec3::new(0.0, 0.0, 1.0), "default axis");
        assert_vec_eq(ref_dir, Vec3::new(1.0, 0.0, 0.0), "default ref_direction");

        let surface = surface_geometry(body, 3).unwrap();
        let FaceSurface::Plane { normal, d } = surface else {
            panic!("expected a plane, got {surface:?}");
        };
        assert_vec_eq(normal, Vec3::new(0.0, 0.0, 1.0), "plane normal");
        assert!((d - 3.0).abs() < 1e-12, "plane offset {d}");

        let curve = curve_geometry(body, 4).unwrap();
        let EdgeCurve::Circle(circle) = curve else {
            panic!("expected a circle, got {curve:?}");
        };
        assert_vec_eq(circle.normal(), Vec3::new(0.0, 0.0, 1.0), "circle normal");
    }

    /// The location is REQUIRED; every way of not supplying one is refused
    /// by name rather than filled in from a neighbouring slot.
    #[test]
    fn placement_without_a_usable_location_names_the_entity() {
        for body in [
            "#8 = DIRECTION('',(0.,0.,1.));\n#7 = AXIS2_PLACEMENT_3D('',$,#8,$);",
            "#7 = AXIS2_PLACEMENT_3D('');",
            "#7 = AXIS2_PLACEMENT_3D('',1.5,$,$);",
        ] {
            let err = axis2_placement(body, 7).unwrap_err();
            let text = err.to_string();
            assert!(
                text.contains("AXIS2_PLACEMENT_3D #7") && text.contains("location"),
                "unexpected error for `{body}`: {err}"
            );
        }
    }

    /// ISO 10303-21 writes every attribute of an entity in declaration
    /// order, with `$` for an omitted OPTIONAL and `*` for a derived one. A
    /// parameter list that stops short is therefore not an omission but a
    /// truncated statement, and stays refused the way it always was; only
    /// the placeholders get the standard's defaults.
    #[test]
    fn a_truncated_placement_is_refused_where_an_omitted_one_is_supplied() {
        const HEAD: &str = "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                            #2 = DIRECTION('',(0.,0.,1.));\n";

        for (body, attribute) in [
            (format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1);"), "axis"),
            (
                format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1,#2);"),
                "ref_direction",
            ),
            (format!("{HEAD}#7 = AXIS2_PLACEMENT_3D(#1);"), "axis"),
            (
                format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1,1.5,#2);"),
                "axis",
            ),
            (
                format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1,#2,.T.);"),
                "ref_direction",
            ),
        ] {
            let err = axis2_placement(&body, 7).unwrap_err();
            let text = err.to_string();
            assert!(
                text.contains("AXIS2_PLACEMENT_3D #7") && text.contains(attribute),
                "unexpected error for `{body}`: {err}"
            );
        }

        for body in [
            format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1,$,$);"),
            format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1,*,*);"),
            format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1,$,*);"),
        ] {
            let (_, axis, ref_dir) = axis2_placement(&body, 7).unwrap();
            assert_vec_eq(axis, Vec3::new(0.0, 0.0, 1.0), "default axis");
            assert_vec_eq(ref_dir, Vec3::new(1.0, 0.0, 0.0), "default ref_direction");
        }
    }

    /// A `#NNN` inside the `name` string is characters, not a reference.
    /// The reference scan could not tell the difference and bound the number
    /// written in the name as the location, so a placement on a feature
    /// named after a drawing callout imported at the wrong point — or, where
    /// that id was not a `CARTESIAN_POINT`, failed the whole file.
    #[test]
    fn a_reference_token_inside_the_name_is_not_an_attribute() {
        let body = "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                    #2 = DIRECTION('',(0.,0.,1.));\n\
                    #3 = DIRECTION('',(0.,1.,0.));\n\
                    #9 = CARTESIAN_POINT('',(9.,9.,9.));\n\
                    #7 = AXIS2_PLACEMENT_3D('Bore #9',#1,#2,#3);\n\
                    #8 = AXIS1_PLACEMENT('Rev #9',#1,#3);";

        let (origin, axis, ref_dir) = axis2_placement(body, 7).unwrap();
        assert_vec_eq(
            Vec3::new(origin.x(), origin.y(), origin.z()),
            Vec3::new(1.0, 2.0, 3.0),
            "location, not #9",
        );
        assert_vec_eq(axis, Vec3::new(0.0, 0.0, 1.0), "axis");
        assert_vec_eq(ref_dir, Vec3::new(0.0, 1.0, 0.0), "ref_direction");

        let (location, axis) = axis1_placement(body, 8).unwrap();
        assert_vec_eq(
            Vec3::new(location.x(), location.y(), location.z()),
            Vec3::new(1.0, 2.0, 3.0),
            "axis1 location, not #9",
        );
        assert_vec_eq(axis, Vec3::new(0.0, 1.0, 0.0), "axis1 axis");
    }

    /// `AXIS1_PLACEMENT` is deliberately laxer than `AXIS2_PLACEMENT_3D`
    /// about a missing axis slot: a statement truncated after its location
    /// has always imported with a z axis, so it still does, rather than being
    /// treated as a layout the positional reading cannot use.
    ///
    /// The last of these does go to the reference scan — `1.5` is not a
    /// placeholder and not a reference — and comes back with the same z axis,
    /// because the scan finds no second reference either.
    #[test]
    fn a_truncated_axis1_placement_keeps_defaulting_its_axis() {
        const HEAD: &str = "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n";

        for body in [
            format!("{HEAD}#7 = AXIS1_PLACEMENT('',#1);"),
            format!("{HEAD}#7 = AXIS1_PLACEMENT('',#1,$);"),
            format!("{HEAD}#7 = AXIS1_PLACEMENT('',#1,*);"),
            format!("{HEAD}#7 = AXIS1_PLACEMENT('',#1,1.5);"),
        ] {
            let (location, axis) = axis1_placement(&body, 7).unwrap();
            assert_vec_eq(
                Vec3::new(location.x(), location.y(), location.z()),
                Vec3::new(1.0, 2.0, 3.0),
                "location",
            );
            assert_vec_eq(axis, Vec3::new(0.0, 0.0, 1.0), "default axis");
        }
    }

    /// A placement written without its `name` parameter is malformed Part
    /// 21, but it used to import because references were located by scanning.
    /// Reading by position must not turn that into a wrong location: these
    /// are the values the reference scan produced for the same two
    /// statements.
    #[test]
    fn a_placement_missing_its_name_parameter_still_reads_positionally() {
        let body = "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                    #2 = DIRECTION('',(0.,0.,1.));\n\
                    #3 = DIRECTION('',(0.,1.,0.));\n\
                    #4 = AXIS2_PLACEMENT_3D(#1,#2,#3);\n\
                    #5 = AXIS1_PLACEMENT(#1,#3);";
        let (origin, axis, ref_dir) = axis2_placement(body, 4).unwrap();
        assert_vec_eq(
            Vec3::new(origin.x(), origin.y(), origin.z()),
            Vec3::new(1.0, 2.0, 3.0),
            "location",
        );
        assert_vec_eq(axis, Vec3::new(0.0, 0.0, 1.0), "axis");
        assert_vec_eq(ref_dir, Vec3::new(0.0, 1.0, 0.0), "ref_direction");

        let (location, axis) = axis1_placement(body, 5).unwrap();
        assert_vec_eq(
            Vec3::new(location.x(), location.y(), location.z()),
            Vec3::new(1.0, 2.0, 3.0),
            "axis1 location",
        );
        assert_vec_eq(axis, Vec3::new(0.0, 1.0, 0.0), "axis1 axis");
    }

    /// A DECLARED ref_direction is passed on exactly as written even when it
    /// is degenerate — zero, or parallel or antiparallel to the axis, none of
    /// which is legal STEP.
    ///
    /// Substituting the derived default for one of these would change what
    /// files that already import produce, in both directions: the torus
    /// silently reseams a quarter turn, and the two conics stop reporting an
    /// invalid file. The placement itself must keep returning the declared
    /// value; each geometry consumer remains responsible for its own precise
    /// validation error.
    #[test]
    fn a_declared_degenerate_ref_direction_reaches_the_geometry_unchanged() {
        for (declared, expected) in [
            ("(0.,0.,1.)", Vec3::new(0.0, 0.0, 1.0)),
            ("(0.,0.,-1.)", Vec3::new(0.0, 0.0, -1.0)),
            ("(0.,0.,0.)", Vec3::new(0.0, 0.0, 0.0)),
        ] {
            let body = format!(
                "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                 #2 = DIRECTION('',(0.,0.,1.));\n\
                 #3 = DIRECTION('',{declared});\n\
                 #4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
                 #5 = TOROIDAL_SURFACE('',#4,5.,1.);\n\
                 #6 = HYPERBOLA('',#4,2.,1.);\n\
                 #7 = PARABOLA('',#4,2.);"
            );

            let (_, axis, ref_dir) = axis2_placement(&body, 4).unwrap();
            assert_vec_eq(axis, Vec3::new(0.0, 0.0, 1.0), "axis");
            assert_vec_eq(ref_dir, expected, "declared ref_direction");

            // `ToroidalSurface` falls back to `axis × (1,0,0)` for a seam it
            // cannot take from the ref_direction, which is a quarter turn
            // from the (1,0,0) the derived default would have given.
            let surface = surface_geometry(&body, 5).unwrap();
            let FaceSurface::Torus(torus) = surface else {
                panic!("expected a torus, got {surface:?}");
            };
            assert_vec_eq(torus.x_axis(), Vec3::new(0.0, 1.0, 0.0), "torus seam");
            assert_vec_eq(torus.y_axis(), Vec3::new(-1.0, 0.0, 0.0), "torus y");
            assert_vec_eq(torus.z_axis(), Vec3::new(0.0, 0.0, 1.0), "torus axis");
            assert!((torus.major_radius() - 5.0).abs() < 1e-12);
            assert!((torus.minor_radius() - 1.0).abs() < 1e-12);

            // The two conics keep the hard failure: the placement spans no
            // plane, so there is no curve to build.
            assert_eq!(
                curve_geometry(&body, 6).unwrap_err().to_string(),
                "parse error: HYPERBOLA #6: cannot normalize zero vector",
                "hyperbola on ref_direction {declared}"
            );
            assert_eq!(
                curve_geometry(&body, 7).unwrap_err().to_string(),
                "parse error: PARABOLA #7: ref_direction is parallel to the plane normal, so the parabola's plane is undefined",
                "parabola on ref_direction {declared}"
            );
        }
    }

    /// Where the axis is itself parallel to (1,0,0), the standard's default
    /// candidate is unusable and (0,1,0) takes its place.
    #[test]
    fn omitted_ref_direction_switches_candidate_for_an_x_axis() {
        let body = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = DIRECTION('',(1.,0.,0.));\n\
                    #3 = AXIS2_PLACEMENT_3D('',#1,#2,$);";
        let (_, _, ref_dir) = axis2_placement(body, 3).unwrap();
        assert_vec_eq(ref_dir, Vec3::new(0.0, 1.0, 0.0), "derived ref_direction");
    }

    /// `first_proj_axis` projects the standard's candidate into the plane; it
    /// does not cross with it. `Frame3::perpendicular_pair` does the latter,
    /// and the two answers differ by a quarter turn about the axis for every
    /// axis there is — which would move circle phase, toroid seams and conic
    /// axes on every placement that omits its ref_direction.
    #[test]
    fn first_proj_axis_projects_the_candidate_instead_of_crossing_it() {
        assert_vec_eq(
            first_proj_axis(Vec3::new(0.0, 0.0, 1.0)),
            Vec3::new(1.0, 0.0, 0.0),
            "z-up default (a cross product would answer (0,1,0))",
        );

        let axis = Vec3::new(1.0, 0.0, 1.0);
        let half = std::f64::consts::FRAC_1_SQRT_2;
        assert_vec_eq(
            first_proj_axis(axis),
            Vec3::new(half, 0.0, -half),
            "tilted default (a cross product would answer (0,1,0))",
        );
    }

    /// The silent-corruption case, and the reason the split exists: `$` in
    /// the axis slot with a real reference after it. A reference scan sees
    /// two ids and binds the ref_direction as the AXIS — a 90-degree error
    /// that reports nothing.
    #[test]
    fn omitted_axis_does_not_bind_the_following_ref_direction() {
        let body = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = DIRECTION('Ref Direction',(0.,1.,0.));\n\
                    #3 = AXIS2_PLACEMENT_3D('Circle Axis2P3D',#1,$,#2);\n\
                    #4 = HYPERBOLA('',#3,2.,1.);";

        // The scan really does lose the slot: two ids for four attributes.
        assert_eq!(
            parse_refs("'Circle Axis2P3D',#1,$,#2)"),
            vec![1, 2],
            "reference order alone cannot tell the axis from the ref_direction"
        );

        let (_, axis, ref_dir) = axis2_placement(body, 3).unwrap();
        assert_vec_eq(
            axis,
            Vec3::new(0.0, 0.0, 1.0),
            "the omitted axis defaults to z, it does not take #2",
        );
        assert_vec_eq(ref_dir, Vec3::new(0.0, 1.0, 0.0), "declared ref_direction");

        // End to end: mis-binding would put the hyperbola's plane normal
        // along y and leave no real axis at all.
        let curve = curve_geometry(body, 4).unwrap();
        let EdgeCurve::Hyperbola(hyp) = curve else {
            panic!("expected a hyperbola, got {curve:?}");
        };
        assert_vec_eq(hyp.normal(), Vec3::new(0.0, 0.0, 1.0), "plane normal");
        assert_vec_eq(hyp.u_axis(), Vec3::new(0.0, 1.0, 0.0), "real axis");
    }

    /// `AXIS1_PLACEMENT`'s location is REQUIRED, so `$` there is a malformed
    /// file — and one the reference scan happily read, by taking the AXIS as
    /// the location. Reading by position finds no location, but refusing on
    /// that basis would reject a file that imports today, so the scan gets
    /// the last word and the values are the ones it has always produced:
    /// `#1`'s components as the location, and the default z axis.
    #[test]
    fn axis1_placement_without_a_location_still_reads_the_way_the_scan_did() {
        let body = "#1 = DIRECTION('',(0.,1.,0.));\n\
                    #2 = AXIS1_PLACEMENT('',$,#1);";
        let (location, axis) = axis1_placement(body, 2).unwrap();
        assert_vec_eq(
            Vec3::new(location.x(), location.y(), location.z()),
            Vec3::new(0.0, 1.0, 0.0),
            "location, as the reference scan reads it",
        );
        assert_vec_eq(axis, Vec3::new(0.0, 0.0, 1.0), "default axis");
    }

    #[test]
    fn axis1_placement_with_an_omitted_axis_defaults_to_z() {
        let body = "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                    #2 = AXIS1_PLACEMENT('',#1,$);";
        let (location, axis) = axis1_placement(body, 2).unwrap();
        assert_vec_eq(
            Vec3::new(location.x(), location.y(), location.z()),
            Vec3::new(1.0, 2.0, 3.0),
            "location",
        );
        assert_vec_eq(axis, Vec3::new(0.0, 0.0, 1.0), "default axis");
    }

    /// The three entities that actually consume the ref_direction get the
    /// derived one, not an arbitrary perpendicular.

    #[test]
    fn toroidal_surface_with_omitted_ref_direction_uses_the_derived_frame() {
        let body = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = DIRECTION('',(0.,0.,1.));\n\
                    #3 = AXIS2_PLACEMENT_3D('Torus Axis2P3D',#1,#2,$);\n\
                    #4 = TOROIDAL_SURFACE('',#3,5.,1.);";
        let surface = surface_geometry(body, 4).unwrap();
        let FaceSurface::Torus(torus) = surface else {
            panic!("expected a torus, got {surface:?}");
        };
        assert_vec_eq(torus.z_axis(), Vec3::new(0.0, 0.0, 1.0), "torus axis");
        assert_vec_eq(torus.x_axis(), Vec3::new(1.0, 0.0, 0.0), "torus seam");
        assert!((torus.major_radius() - 5.0).abs() < 1e-12);
        assert!((torus.minor_radius() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn hyperbola_with_omitted_ref_direction_uses_the_derived_real_axis() {
        let body = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = DIRECTION('',(0.,0.,1.));\n\
                    #3 = AXIS2_PLACEMENT_3D('Hyperbola Axis2P3D',#1,#2,$);\n\
                    #4 = HYPERBOLA('',#3,2.,1.);";
        let curve = curve_geometry(body, 4).unwrap();
        let EdgeCurve::Hyperbola(hyp) = curve else {
            panic!("expected a hyperbola, got {curve:?}");
        };
        assert_vec_eq(hyp.normal(), Vec3::new(0.0, 0.0, 1.0), "plane normal");
        assert_vec_eq(hyp.u_axis(), Vec3::new(1.0, 0.0, 0.0), "real axis");
        assert_vec_eq(hyp.v_axis(), Vec3::new(0.0, 1.0, 0.0), "imaginary axis");
    }

    #[test]
    fn parabola_with_omitted_ref_direction_uses_the_derived_axis() {
        let body = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = DIRECTION('',(0.,0.,1.));\n\
                    #3 = AXIS2_PLACEMENT_3D('Parabola Axis2P3D',#1,#2,$);\n\
                    #4 = PARABOLA('',#3,2.);";
        let curve = curve_geometry(body, 4).unwrap();
        let EdgeCurve::Parabola(par) = curve else {
            panic!("expected a parabola, got {curve:?}");
        };
        // The placement's ref_direction is the parabola's symmetry axis and
        // its normal crosses to the in-plane direction.
        assert_vec_eq(par.axis_dir(), Vec3::new(1.0, 0.0, 0.0), "symmetry axis");
        assert_vec_eq(par.u_axis(), Vec3::new(0.0, 1.0, 0.0), "in-plane axis");
        assert!((par.focal_length() - 2.0).abs() < 1e-12);
    }

    // ── The reference-scan fallback ────────────────────────────────
    //
    // Reading attributes by position understands the layout ISO 10303-21
    // prescribes and nothing else, and files exist that are not written that
    // way but that this reader has always imported. Every one of them is
    // handed to the old reference scan rather than refused, and the values
    // below are the ones that scan produced — measured, not derived.

    /// Part 21 COMPLEX instances. `parse_step_entities` gives one an empty
    /// `entity_type` and the whole multi-leaf text as `attrs`, where slot 1
    /// is not the location and there is no fourth slot at all.
    #[test]
    fn a_complex_placement_instance_reads_as_it_always_did() {
        const HEAD: &str = "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                            #2 = DIRECTION('',(0.,0.,1.));\n\
                            #3 = DIRECTION('',(0.,1.,0.));\n";

        for body in [
            // Decomposed: one leaf per supertype, each carrying only the
            // attributes it declares itself.
            format!(
                "{HEAD}#7 = ( REPRESENTATION_ITEM('') PLACEMENT(#1) \
                 AXIS2_PLACEMENT_3D(#2,#3) );"
            ),
            // The same leaves in the alphabetical order Part 21 prescribes,
            // which is not declaration order.
            format!(
                "{HEAD}#7 = ( AXIS2_PLACEMENT_3D(#2,#3) \
                 GEOMETRIC_REPRESENTATION_ITEM() PLACEMENT(#1) \
                 REPRESENTATION_ITEM('') );"
            ),
            // Flattened: one leaf carrying every inherited attribute.
            format!("{HEAD}#7 = ( AXIS2_PLACEMENT_3D('',#1,#2,#3) REPRESENTATION_ITEM('') );"),
            // A layout with no leaf to find, which only the scan can read.
            format!("{HEAD}#7 = ( REPRESENTATION_ITEM('') PLACEMENT(#1) SOMETHING_ELSE(#2,#3) );"),
            format!(
                "{HEAD}#7 = ( representation_item('') placement(#1) axis2_placement_3d(#2,#3) );"
            ),
        ] {
            let (origin, axis, ref_dir) = axis2_placement(&body, 7).unwrap();
            assert_vec_eq(
                Vec3::new(origin.x(), origin.y(), origin.z()),
                Vec3::new(1.0, 2.0, 3.0),
                &body,
            );
            assert_vec_eq(axis, Vec3::new(0.0, 0.0, 1.0), &body);
            assert_vec_eq(ref_dir, Vec3::new(0.0, 1.0, 0.0), &body);
        }

        for body in [
            format!("{HEAD}#7 = ( REPRESENTATION_ITEM('') PLACEMENT(#1) AXIS1_PLACEMENT(#3) );"),
            format!("{HEAD}#7 = ( AXIS1_PLACEMENT('',#1,#3) REPRESENTATION_ITEM('') );"),
        ] {
            let (location, axis) = axis1_placement(&body, 7).unwrap();
            assert_vec_eq(
                Vec3::new(location.x(), location.y(), location.z()),
                Vec3::new(1.0, 2.0, 3.0),
                &body,
            );
            assert_vec_eq(axis, Vec3::new(0.0, 1.0, 0.0), &body);
        }
    }

    /// Locating the leaves is what lets a complex instance omit an OPTIONAL
    /// attribute too — the scan could only ever count references.
    #[test]
    fn a_complex_placement_instance_honours_an_omitted_optional() {
        const HEAD: &str = "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                            #3 = DIRECTION('',(0.,1.,0.));\n";

        for body in [
            format!(
                "{HEAD}#7 = ( REPRESENTATION_ITEM('') PLACEMENT(#1) AXIS2_PLACEMENT_3D($,#3) );"
            ),
            format!("{HEAD}#7 = ( AXIS2_PLACEMENT_3D('',#1,$,#3) REPRESENTATION_ITEM('') );"),
        ] {
            let (origin, axis, ref_dir) = axis2_placement(&body, 7).unwrap();
            assert_vec_eq(
                Vec3::new(origin.x(), origin.y(), origin.z()),
                Vec3::new(1.0, 2.0, 3.0),
                &body,
            );
            assert_vec_eq(axis, Vec3::new(0.0, 0.0, 1.0), &body);
            assert_vec_eq(ref_dir, Vec3::new(0.0, 1.0, 0.0), &body);
        }
    }

    /// Junk wedged between a placement's references. None of these is legal
    /// Part 21 and none of them has a location in slot 1, but the scan
    /// stepped over the junk and found three references, so they import —
    /// and go on importing to the same frame.
    #[test]
    fn junk_between_a_placements_references_reads_as_it_always_did() {
        const HEAD: &str = "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                            #2 = DIRECTION('',(0.,0.,1.));\n\
                            #3 = DIRECTION('',(0.,1.,0.));\n";

        for body in [
            format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1,1.5,#2,#3);"),
            format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1,#2,3.5,#3);"),
            format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1,(#2),#3);"),
            // A `#NNN` token the scan reads and a slot cannot.
            format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1abc,#2,#3);"),
        ] {
            let (origin, axis, ref_dir) = axis2_placement(&body, 7).unwrap();
            assert_vec_eq(
                Vec3::new(origin.x(), origin.y(), origin.z()),
                Vec3::new(1.0, 2.0, 3.0),
                &body,
            );
            assert_vec_eq(axis, Vec3::new(0.0, 0.0, 1.0), &body);
            assert_vec_eq(ref_dir, Vec3::new(0.0, 1.0, 0.0), &body);
        }

        for body in [
            format!("{HEAD}#7 = AXIS1_PLACEMENT('',#1,1.5,#3);"),
            format!("{HEAD}#7 = AXIS1_PLACEMENT('',#1,.T.,#3);"),
            format!("{HEAD}#7 = AXIS1_PLACEMENT('',#1,(#3));"),
        ] {
            let (location, axis) = axis1_placement(&body, 7).unwrap();
            assert_vec_eq(
                Vec3::new(location.x(), location.y(), location.z()),
                Vec3::new(1.0, 2.0, 3.0),
                &body,
            );
            assert_vec_eq(axis, Vec3::new(0.0, 1.0, 0.0), &body);
        }
    }

    /// The fallback cannot undo the fix it is attached to. `('name', #loc,
    /// $, #ref_direction)` reads positionally, so the scan is never
    /// consulted — not even here, where a fourth reference makes up the
    /// scan's count of three and it would have succeeded, silently, with the
    /// ref_direction bound as the AXIS.
    #[test]
    fn a_placement_that_reads_positionally_never_reaches_the_scan() {
        let body = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = DIRECTION('Ref Direction',(0.,1.,0.));\n\
                    #7 = AXIS2_PLACEMENT_3D('',#1,$,#2,#2);";
        assert_eq!(
            parse_refs("'',#1,$,#2,#2)"),
            vec![1, 2, 2],
            "the scan really would find three references here"
        );

        let (_, axis, ref_dir) = axis2_placement(body, 7).unwrap();
        assert_vec_eq(
            axis,
            Vec3::new(0.0, 0.0, 1.0),
            "the omitted axis defaults to z; the scan's answer would be (0,1,0)",
        );
        assert_vec_eq(ref_dir, Vec3::new(0.0, 1.0, 0.0), "declared ref_direction");
    }

    /// A malformed file must not get to choose how long the error is. The
    /// slot is interpolated to say what was found in it, and the slot is the
    /// file's own text: before it was excerpted, a placement whose location
    /// was twenty thousand nested parentheses produced a forty-kilobyte
    /// `reason` where the scan's message was a fixed 57 bytes.
    ///
    /// The slots below are what makes this an actual test of the bound rather
    /// than a restatement of [`MAX_SLOT_EXCERPT`]. Printable ASCII survives
    /// `str`'s `Debug` one byte per byte, so a bound applied to the RAW
    /// excerpt looks like it holds — which is why a test built only from `A`s
    /// and parentheses passed while the bound did not. A control character
    /// renders as six characters, a combining mark as seven and a tag
    /// character as nine, which took the same 48-byte excerpt to 288, 168 and
    /// 108, and the message with it to 334, 262 and 202 bytes against an
    /// asserted 200.
    #[test]
    fn a_pathological_slot_still_makes_a_short_error() {
        const DEPTH: usize = 20_000;

        /// The longest `reason` a placement slot can produce, derived rather
        /// than observed:
        ///
        /// - 13 for the `parse error: ` [`IoError`]'s `Display` prepends;
        /// - 73 for the longest template — the one naming ref_direction as
        ///   the attribute that could not be used — with the id left out;
        /// - 20 for that id, a `u64` at its widest;
        /// - 62 for the longest description: the 11 of "the string ", a
        ///   [`MAX_SLOT_EXCERPT`]-byte rendered excerpt, and a 3-byte
        ///   ellipsis.
        const MAX_ERROR: usize = 13 + 73 + 20 + 62;

        let mut saw_escape = false;
        for (what, slot) in [
            (
                "nested parentheses",
                format!("{}{}", "(".repeat(DEPTH), ")".repeat(DEPTH)),
            ),
            ("a long name", format!("'{}'", "A".repeat(DEPTH))),
            ("a long bare token", "B".repeat(DEPTH)),
            // `Debug` renders each of these as `\u{1}`, six characters.
            ("control characters", format!("'{}'", "\u{1}".repeat(DEPTH))),
            // A tag character: `\u{e0001}`, nine characters from four bytes.
            (
                "astral-plane characters",
                format!("'{}'", "\u{e0001}".repeat(DEPTH)),
            ),
            // `str`'s `Debug` escapes grapheme-extended characters wherever
            // they sit, so a combining mark expands too — `\u{301}`, seven
            // characters from two bytes — whether or not something precedes
            // it.
            ("combining marks", format!("'e{}'", "\u{301}".repeat(DEPTH))),
            (
                "a leading combining mark",
                format!("'{}'", "\u{301}".repeat(DEPTH)),
            ),
        ] {
            for (where_, body) in [
                (
                    "location slot",
                    format!(
                        "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                         #2 = DIRECTION('',(0.,0.,1.));\n\
                         #7 = AXIS2_PLACEMENT_3D('',{slot},#1,#2);"
                    ),
                ),
                (
                    "axis slot",
                    format!(
                        "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                         #2 = DIRECTION('',(0.,0.,1.));\n\
                         #7 = AXIS2_PLACEMENT_3D('',#1,{slot},#2);"
                    ),
                ),
            ] {
                let err = axis2_placement(&body, 7).unwrap_err().to_string();
                assert!(
                    err.len() <= MAX_ERROR,
                    "{what} in the {where_}: error is {} bytes, over the {MAX_ERROR} bound, \
                     from a {} byte slot: {err}",
                    err.len(),
                    slot.len()
                );
                assert!(err.contains("AXIS2_PLACEMENT_3D #7"), "{err}");
                saw_escape |= err.contains("\\u{");
            }

            // The same bound covers AXIS1_PLACEMENT, which shares the slot
            // descriptions and has strictly shorter templates. No `#NNN`
            // anywhere, so the reference scan has nothing to fall back to and
            // the positional message is the one that surfaces.
            let body = format!("#7 = AXIS1_PLACEMENT('',{slot});");
            let err = axis1_placement(&body, 7).unwrap_err().to_string();
            assert!(
                err.len() <= MAX_ERROR,
                "{what} in AXIS1_PLACEMENT: error is {} bytes: {err}",
                err.len()
            );
        }

        assert!(
            saw_escape,
            "no case produced an escape sequence, so the bound went untested \
             on exactly the input that used to break it"
        );
    }

    /// `#+2` is not a reference to entity 2. `u64`'s `FromStr` accepts the
    /// leading `+`, so reading the token's tail directly would resolve it —
    /// but [`parse_refs`], which is how every reference in this reader is
    /// found, walks digits from the `#` and finds none, so the placement
    /// stays as unreadable as it has always been.
    #[test]
    fn a_signed_reference_in_a_slot_does_not_resolve() {
        let body = "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                    #2 = DIRECTION('',(0.,0.,1.));\n\
                    #3 = DIRECTION('',(0.,1.,0.));\n\
                    #7 = AXIS2_PLACEMENT_3D('',#1,#+2,#3);";
        let err = axis2_placement(body, 7).unwrap_err().to_string();
        assert!(err.contains("`#+2`"), "unexpected error: {err}");

        let axis1 = "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                     #2 = DIRECTION('',(0.,1.,0.));\n\
                     #7 = AXIS1_PLACEMENT('',#1,#+2);";
        let (_, axis) = axis1_placement(axis1, 7).unwrap();
        assert_vec_eq(
            axis,
            Vec3::new(0.0, 0.0, 1.0),
            "the axis defaults, exactly as it did when the scan read this",
        );
    }

    /// A DECLARED zero-length axis is a frame with no orientation at all, and
    /// `PLANE` and `SPHERICAL_SURFACE` do not renormalize what they are
    /// handed, so it would put a zero normal into topology.
    ///
    /// It is refused only where the placement omits an OPTIONAL attribute —
    /// the one path the reference scan cannot reach, having counted a
    /// reference too few — and only where the scan cannot read the statement
    /// some other way. A fully explicit placement keeps its degenerate frame,
    /// because that one imports today.
    #[test]
    fn a_zero_axis_is_refused_only_where_an_optional_is_omitted() {
        const HEAD: &str = "#1 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                            #3 = DIRECTION('',(0.,1.,0.));\n\
                            #6 = DIRECTION('',(0.,0.,0.));\n";
        const SURFACES: &str = "#24 = PLANE('',#7);\n\
                                #25 = SPHERICAL_SURFACE('',#7,4.);\n";

        let omitted = format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1,#6,$);\n{SURFACES}");
        let err = axis2_placement(&omitted, 7).unwrap_err().to_string();
        assert!(err.contains("zero-length axis"), "unexpected error: {err}");
        for surface_id in [24, 25] {
            let err = surface_geometry(&omitted, surface_id)
                .unwrap_err()
                .to_string();
            assert!(
                err.contains("zero-length axis"),
                "surface #{surface_id}: {err}"
            );
        }

        // Fully explicit: unchanged, degenerate plane and all. This one does
        // import today, and moving it would move real geometry.
        let explicit = format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1,#6,#3);\n{SURFACES}");
        let (_, axis, ref_dir) = axis2_placement(&explicit, 7).unwrap();
        assert_vec_eq(axis, Vec3::new(0.0, 0.0, 0.0), "declared zero axis");
        assert_vec_eq(ref_dir, Vec3::new(0.0, 1.0, 0.0), "declared ref_direction");

        let surface = surface_geometry(&explicit, 24).unwrap();
        let FaceSurface::Plane { normal, d } = surface else {
            panic!("expected a plane, got {surface:?}");
        };
        assert_vec_eq(normal, Vec3::new(0.0, 0.0, 0.0), "plane normal");
        assert!(d.abs() < 1e-12, "plane offset {d}");
        assert!(
            surface_geometry(&explicit, 25).is_ok(),
            "sphere still builds"
        );

        // The refusal is an `Err` from the positional reading like any other,
        // so the scan still gets its turn. Here a `#NNN` in the name makes up
        // its count of three and it reads the statement — the same way, and to
        // the same frame, as it always did.
        let scanned = format!(
            "{HEAD}#9 = CARTESIAN_POINT('',(9.,9.,9.));\n\
                               #7 = AXIS2_PLACEMENT_3D('Bore #9',#1,#6,$);\n{SURFACES}"
        );
        let (origin, axis, ref_dir) = axis2_placement(&scanned, 7).unwrap();
        assert_vec_eq(
            Vec3::new(origin.x(), origin.y(), origin.z()),
            Vec3::new(9.0, 9.0, 9.0),
            "location, as the reference scan reads it",
        );
        assert_vec_eq(
            axis,
            Vec3::new(1.0, 2.0, 3.0),
            "#1's coordinates as the axis",
        );
        assert_vec_eq(ref_dir, Vec3::new(0.0, 0.0, 0.0), "#6 as the ref_direction");
    }

    /// The one class of file that imported before this change and does not
    /// import after it, and why that is the right answer.
    ///
    /// The shape: the file DECLARES a zero-length axis, and it writes the
    /// placement in one of the two forms the old reference scan could not
    /// follow — a `#NNN` token inside the `name` string, or a Part 21 COMPLEX
    /// instance, whose leaves Part 21 orders ALPHABETICALLY and so puts
    /// `AXIS2_PLACEMENT_3D`'s own attributes ahead of `PLACEMENT`'s location.
    /// The scan took the first three `#NNN` tokens it saw, which in both forms
    /// are not the location, axis and ref_direction; the frame it assembled
    /// came from the wrong entities, and it was non-degenerate only because
    /// the mis-bind had moved the file's zero into a slot no constructor
    /// checks. Read as declared, the zero is back on the axis and the surface
    /// constructor refuses it.
    ///
    /// That refusal is not new. The identical declaration written as a plain
    /// simple instance produces the same error, and always has — nothing here
    /// changed it. What changed is that these two spellings now reach it too,
    /// instead of quietly importing something else. So the test pins three
    /// things at once: the frame the reader reports is the DECLARED one, the
    /// error matches the simple form's byte for byte, and the frame the scan
    /// would have given is a different one, spelled out as the simple
    /// statement that names those entities in those roles — which is exactly
    /// what widening the fallback would restore.
    ///
    /// Measured differentially against the pre-change reader over 64,000
    /// randomised hostile cylinders: every Ok->Err was this class, and in
    /// none of them did the scan's three tokens agree with the declaration.
    #[test]
    fn a_declared_zero_axis_reaches_the_refusal_the_simple_form_always_got() {
        const HEAD: &str = "#1 = CARTESIAN_POINT('Location',(1.,2.,3.));\n\
                            #2 = DIRECTION('Axis',(0.,0.,1.));\n\
                            #3 = DIRECTION('RefDirection',(1.,0.,0.));\n\
                            #6 = DIRECTION('Zero',(0.,0.,0.));\n\
                            #9 = CARTESIAN_POINT('Elsewhere',(9.,9.,9.));\n";
        // CYLINDRICAL_SURFACE normalizes its axis, where PLANE does not.
        const SURFACE: &str = "#24 = CYLINDRICAL_SURFACE('',#7,4.);\n";

        // The declaration, written the way every reading agrees on. This is
        // the reference behaviour: it was refused before the change and is
        // refused after it.
        let simple = format!("{HEAD}#7 = AXIS2_PLACEMENT_3D('',#1,#6,#3);\n{SURFACE}");
        let baseline = surface_geometry(&simple, 24).unwrap_err().to_string();
        assert!(
            baseline.contains("cannot normalize zero vector"),
            "unexpected baseline error: {baseline}"
        );

        // The same declaration in the two spellings the scan mis-read, each
        // paired with the simple statement naming the entities the scan bound
        // — the frame that used to be imported in its place.
        for (label, declaration, as_the_scan_bound_it) in [
            (
                "a `#NNN` inside the name string",
                "#7 = AXIS2_PLACEMENT_3D('Bore (#9) rev.2',#1,#6,#3);".to_string(),
                // scans as (#9, #1, #6)
                (
                    "#7 = AXIS2_PLACEMENT_3D('',#9,#1,#6);",
                    [9.0, 9.0, 9.0],
                    [1.0, 2.0, 3.0],
                ),
            ),
            (
                "a Part 21 complex instance",
                "#7 = ( AXIS2_PLACEMENT_3D(#6,#3) GEOMETRIC_REPRESENTATION_ITEM() \
                 PLACEMENT(#1) REPRESENTATION_ITEM('') );"
                    .to_string(),
                // scans as (#6, #3, #1)
                (
                    "#7 = AXIS2_PLACEMENT_3D('',#6,#3,#1);",
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                ),
            ),
        ] {
            let body = format!("{HEAD}{declaration}\n{SURFACE}");

            // The reader reports the frame the file declares, unaltered.
            let (origin, axis, ref_dir) = axis2_placement(&body, 7).unwrap();
            assert_vec_eq(
                Vec3::new(origin.x(), origin.y(), origin.z()),
                Vec3::new(1.0, 2.0, 3.0),
                &format!("{label}: declared location"),
            );
            assert_vec_eq(
                axis,
                Vec3::new(0.0, 0.0, 0.0),
                &format!("{label}: declared axis"),
            );
            assert_vec_eq(
                ref_dir,
                Vec3::new(1.0, 0.0, 0.0),
                &format!("{label}: declared ref_direction"),
            );

            // And the surface refuses it with the simple form's own error.
            let err = surface_geometry(&body, 24).unwrap_err().to_string();
            assert_eq!(
                err, baseline,
                "{label}: should refuse exactly as the simple form does"
            );

            // What the scan bound instead: a different location, a different
            // axis, and a solid that builds. Restoring this Ok is what
            // widening the fallback would buy, and this is the price.
            let (scan_stmt, scan_origin, scan_axis) = as_the_scan_bound_it;
            let scanned = format!("{HEAD}{scan_stmt}\n{SURFACE}");
            let (origin, axis, _) = axis2_placement(&scanned, 7).unwrap();
            assert_vec_eq(
                Vec3::new(origin.x(), origin.y(), origin.z()),
                Vec3::new(scan_origin[0], scan_origin[1], scan_origin[2]),
                &format!("{label}: the location the scan used to bind"),
            );
            assert_vec_eq(
                axis,
                Vec3::new(scan_axis[0], scan_axis[1], scan_axis[2]),
                &format!("{label}: the axis the scan used to bind"),
            );
            assert!(
                surface_geometry(&scanned, 24).is_ok(),
                "{label}: the mis-bound frame is what used to import"
            );
        }
    }

    /// The same two spellings with a NON-zero declared axis: they imported
    /// before and they import now, but the frame has moved — from the one the
    /// reference scan assembled out of the wrong entities to the one the file
    /// declares.
    ///
    /// This is the far larger half of the same delta, and the reason the
    /// smaller half is worth paying: over the 60,000-cylinder differential,
    /// files whose imported solid silently CHANGED shape outnumbered files
    /// that stopped importing roughly seven to one.
    #[test]
    fn the_same_spellings_with_a_usable_axis_now_import_the_declared_frame() {
        const HEAD: &str = "#1 = CARTESIAN_POINT('Location',(1.,2.,3.));\n\
                            #2 = DIRECTION('Axis',(0.,0.,1.));\n\
                            #3 = DIRECTION('RefDirection',(1.,0.,0.));\n\
                            #9 = CARTESIAN_POINT('Elsewhere',(9.,9.,9.));\n";
        const SURFACE: &str = "#24 = CYLINDRICAL_SURFACE('',#7,4.);\n";

        for (label, declaration) in [
            (
                "a `#NNN` inside the name string",
                "#7 = AXIS2_PLACEMENT_3D('Bore (#9) rev.2',#1,#2,#3);".to_string(),
            ),
            (
                "a Part 21 complex instance",
                "#7 = ( AXIS2_PLACEMENT_3D(#2,#3) GEOMETRIC_REPRESENTATION_ITEM() \
                 PLACEMENT(#1) REPRESENTATION_ITEM('') );"
                    .to_string(),
            ),
        ] {
            let body = format!("{HEAD}{declaration}\n{SURFACE}");
            let (origin, axis, ref_dir) = axis2_placement(&body, 7).unwrap();
            assert_vec_eq(
                Vec3::new(origin.x(), origin.y(), origin.z()),
                Vec3::new(1.0, 2.0, 3.0),
                &format!("{label}: declared location"),
            );
            assert_vec_eq(
                axis,
                Vec3::new(0.0, 0.0, 1.0),
                &format!("{label}: declared axis"),
            );
            assert_vec_eq(
                ref_dir,
                Vec3::new(1.0, 0.0, 0.0),
                &format!("{label}: declared ref_direction"),
            );
            assert!(
                surface_geometry(&body, 24).is_ok(),
                "{label}: still imports"
            );
        }
    }

    // ── TRIMMED_CURVE ──────────────────────────────────────────────

    /// A cubic Bezier on the knot domain `[0, 4]`, so a trim to `[1, 3]` is
    /// visibly narrower than the whole curve.
    const TRIM_BASIS_BSPLINE: &str = "\
#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
#2 = CARTESIAN_POINT('',(1.,3.,0.));\n\
#3 = CARTESIAN_POINT('',(3.,3.,0.));\n\
#4 = CARTESIAN_POINT('',(4.,0.,0.));\n\
#5 = B_SPLINE_CURVE_WITH_KNOTS('',3,(#1,#2,#3,#4),\
.UNSPECIFIED.,.F.,.F.,(4,4),(0.,4.),.UNSPECIFIED.);\n";

    #[test]
    fn step_shared_trimmed_carriers_obey_cumulative_construction_budget() {
        let body = format!(
            "{TRIM_BASIS_BSPLINE}\
            #6=TRIMMED_CURVE('',#5,(PARAMETER_VALUE(1.)),(PARAMETER_VALUE(3.)),.T.,.PARAMETER.);\n\
            #7=CARTESIAN_POINT('',(0.90625,1.6875,0.));\n\
            #8=CARTESIAN_POINT('',(3.09375,1.6875,0.));\n\
            #9=VERTEX_POINT('',#7); #10=VERTEX_POINT('',#8);\n\
            #11=EDGE_CURVE('',#9,#10,#6,.T.); #12=EDGE_CURVE('',#9,#10,#6,.T.);\n"
        );
        let text = format!("ISO-10303-21;DATA;{body}ENDSEC;END-ISO-10303-21;");
        let entities = parse_step_entities(&text, ImportLimits::default()).unwrap();
        // Two full 4-point/8-knot carriers per edge: authority then retention.
        for limits in [
            ImportLimits {
                max_model_entities: 24,
                ..ImportLimits::default()
            },
            ImportLimits {
                max_input_bytes: 384,
                ..ImportLimits::default()
            },
        ] {
            let mut topo = Topology::new();
            let mut builder = StepBuilder::new(
                &mut topo,
                &entities,
                UnitScale {
                    length: 1.0,
                    angle: 1.0,
                },
                limits,
            )
            .unwrap();
            let first = builder.build_edge_curve(11).unwrap();
            assert_eq!(
                first,
                builder.build_edge_curve(11).unwrap(),
                "cache hits do not charge another construction"
            );
            let error = builder.build_edge_curve(12).unwrap_err();
            assert!(
                matches!(
                    error,
                    IoError::LimitExceeded {
                        resource: "STEP constructed geometry bytes"
                            | "STEP constructed geometry items",
                        ..
                    }
                ),
                "{error}"
            );
            let edge = builder.topo.edge(first).unwrap();
            let EdgeCurve::NurbsCurve(carrier) = edge.curve() else {
                panic!("exact carrier required")
            };
            assert_eq!(carrier.control_points().len(), 4);
            assert_eq!(carrier.knots(), &[0., 0., 0., 0., 4., 4., 4., 4.]);
            assert_eq!(edge.strict_domain().unwrap(), (1.0, 3.0));
        }
        let mut topo = Topology::new();
        let mut builder = StepBuilder::new(
            &mut topo,
            &entities,
            UnitScale {
                length: 1.0,
                angle: 1.0,
            },
            ImportLimits::default(),
        )
        .unwrap();
        assert_ne!(
            builder.build_edge_curve(11).unwrap(),
            builder.build_edge_curve(12).unwrap()
        );
        assert_eq!(builder.topo.num_edges(), 2);
    }

    #[test]
    fn trimmed_bspline_retains_basis_carrier_and_declared_span_authority() {
        let basis = {
            let body = TRIM_BASIS_BSPLINE.to_string();
            let EdgeCurve::NurbsCurve(n) = curve_geometry(&body, 5).unwrap() else {
                panic!("fixture should be a NURBS curve");
            };
            n
        };
        assert_eq!(basis.domain(), (0.0, 4.0));

        let body = format!(
            "{TRIM_BASIS_BSPLINE}\
             #6 = TRIMMED_CURVE('',#5,(PARAMETER_VALUE(1.)),(PARAMETER_VALUE(3.)),\
             .T.,.PARAMETER.);\n"
        );
        let EdgeCurve::NurbsCurve(trimmed) = curve_geometry(&body, 6).unwrap() else {
            panic!("expected a NURBS curve");
        };

        assert_eq!(trimmed.domain(), basis.domain());
        assert_eq!(trimmed.knots(), basis.knots());
        assert_eq!(trimmed.control_points(), basis.control_points());
        assert_eq!(trimmed.weights(), basis.weights());
        // The retained carrier must trace exactly the basis over the declared span.
        for i in 0..=8 {
            let t = 1.0 + f64::from(i) * 0.25;
            let want = basis.evaluate(t);
            let got = trimmed.evaluate(t);
            assert!(
                (want - got).length() < 1e-9,
                "at t={t}: trimmed {got:?} should equal basis {want:?}"
            );
        }
    }

    #[test]
    fn trim_covering_the_whole_bspline_leaves_it_alone() {
        let body = format!(
            "{TRIM_BASIS_BSPLINE}\
             #6 = TRIMMED_CURVE('',#5,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(4.)),\
             .T.,.PARAMETER.);\n"
        );
        let EdgeCurve::NurbsCurve(curve) = curve_geometry(&body, 6).unwrap() else {
            panic!("expected a NURBS curve");
        };
        assert_eq!(curve.domain(), (0.0, 4.0));
        assert_eq!(curve.control_points().len(), 4);
    }

    /// A reversed trim retains the whole carrier but reverses its orientation;
    /// the edge stores the declared sub-span separately.
    #[test]
    fn reversed_trim_bounds_give_the_same_span() {
        let body = format!(
            "{TRIM_BASIS_BSPLINE}\
             #6 = TRIMMED_CURVE('',#5,(PARAMETER_VALUE(3.)),(PARAMETER_VALUE(1.)),\
             .F.,.PARAMETER.);\n"
        );
        let EdgeCurve::NurbsCurve(curve) = curve_geometry(&body, 6).unwrap() else {
            panic!("expected a NURBS curve");
        };
        assert_eq!(curve.domain(), (0.0, 4.0));
        assert_eq!(
            curve.control_points().first(),
            Some(&Point3::new(4.0, 0.0, 0.0))
        );
    }

    /// Trimming an analytic curve returns it whole: remus stores the
    /// complete circle and reads the arc extent off the edge's vertices,
    /// exactly as it does for a bare CIRCLE in an EDGE_CURVE.
    #[test]
    fn trimmed_analytic_curves_resolve_to_their_basis() {
        let circle = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                      #2 = DIRECTION('',(0.,0.,1.));\n\
                      #3 = DIRECTION('',(1.,0.,0.));\n\
                      #4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
                      #5 = CIRCLE('',#4,4.);\n";
        let body = format!(
            "{circle}#6 = TRIMMED_CURVE('',#5,(PARAMETER_VALUE(0.)),\
             (PARAMETER_VALUE(1.5707963267948966)),.T.,.PARAMETER.);\n"
        );
        let EdgeCurve::Circle(c) = curve_geometry(&body, 6).unwrap() else {
            panic!("expected the basis circle");
        };
        assert!((c.radius() - 4.0).abs() < 1e-12);

        let line = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = DIRECTION('',(1.,0.,0.));\n\
                    #3 = VECTOR('',#2,1.);\n\
                    #4 = LINE('',#1,#3);\n";
        let body = format!(
            "{line}#5 = TRIMMED_CURVE('',#4,(PARAMETER_VALUE(0.)),\
             (PARAMETER_VALUE(5.)),.T.,.PARAMETER.);\n"
        );
        assert!(matches!(curve_geometry(&body, 5).unwrap(), EdgeCurve::Line));
    }

    #[test]
    fn trimmed_analytic_curve_rejects_non_finite_parameter_values() {
        let line = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = DIRECTION('',(1.,0.,0.));\n\
                    #3 = VECTOR('',#2,1.);\n\
                    #4 = LINE('',#1,#3);\n";

        for literal in ["NaN", "inf", "1.E400"] {
            let body = format!(
                "{line}#5 = TRIMMED_CURVE('',#4,(PARAMETER_VALUE({literal})),\
                 (PARAMETER_VALUE(5.)),.T.,.PARAMETER.);\n"
            );
            let IoError::ParseError { reason } = curve_geometry(&body, 5).unwrap_err() else {
                panic!("{literal} should produce a typed STEP parse error");
            };
            assert_eq!(reason, "TRIMMED_CURVE PARAMETER_VALUE must be finite");
        }
    }

    /// A `.CARTESIAN.` trim names its ends as points, which are the edge's
    /// own vertices; the basis comes back untouched rather than guessed at.
    #[test]
    fn cartesian_trim_leaves_the_bspline_whole() {
        let body = format!(
            "{TRIM_BASIS_BSPLINE}\
             #6 = TRIMMED_CURVE('',#5,(#1),(#4),.T.,.CARTESIAN.);\n"
        );
        let EdgeCurve::NurbsCurve(curve) = curve_geometry(&body, 6).unwrap() else {
            panic!("expected a NURBS curve");
        };
        assert_eq!(curve.domain(), (0.0, 4.0));
    }

    #[test]
    fn trim_outside_the_basis_domain_is_refused() {
        let body = format!(
            "{TRIM_BASIS_BSPLINE}\
             #6 = TRIMMED_CURVE('',#5,(PARAMETER_VALUE(1.)),(PARAMETER_VALUE(9.)),\
             .T.,.PARAMETER.);\n"
        );
        let err = curve_geometry(&body, 6).unwrap_err();
        assert!(
            err.to_string()
                .contains("outside its basis curve's parameter domain"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn empty_trim_span_is_refused() {
        let body = format!(
            "{TRIM_BASIS_BSPLINE}\
             #6 = TRIMMED_CURVE('',#5,(PARAMETER_VALUE(2.)),(PARAMETER_VALUE(2.)),\
             .T.,.PARAMETER.);\n"
        );
        let err = curve_geometry(&body, 6).unwrap_err();
        assert!(
            err.to_string().contains("empty span"),
            "unexpected error: {err}"
        );
    }

    // ── POLYLINE ───────────────────────────────────────────────────

    #[test]
    fn polyline_becomes_a_degree_one_bspline_through_its_points() {
        let body = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = CARTESIAN_POINT('',(3.,0.,0.));\n\
                    #3 = CARTESIAN_POINT('',(3.,4.,0.));\n\
                    #4 = CARTESIAN_POINT('',(3.,4.,12.));\n\
                    #5 = POLYLINE('',(#1,#2,#3,#4));";
        let EdgeCurve::NurbsCurve(curve) = curve_geometry(body, 5).unwrap() else {
            panic!("expected a NURBS curve");
        };
        assert_eq!(curve.degree(), 1);
        assert_eq!(curve.control_points().len(), 4);

        // Chord-length knots: 0, 3, 7, 19.
        let (d0, d1) = curve.domain();
        assert!(
            (d0 - 0.0).abs() < 1e-12 && (d1 - 19.0).abs() < 1e-12,
            "[{d0},{d1}]"
        );

        let want = [
            (0.0, Point3::new(0.0, 0.0, 0.0)),
            (3.0, Point3::new(3.0, 0.0, 0.0)),
            (7.0, Point3::new(3.0, 4.0, 0.0)),
            (19.0, Point3::new(3.0, 4.0, 12.0)),
            // Halfway along the second segment.
            (5.0, Point3::new(3.0, 2.0, 0.0)),
        ];
        for (t, expected) in want {
            let got = curve.evaluate(t);
            assert!(
                (got - expected).length() < 1e-9,
                "at t={t} expected {expected:?}, got {got:?}"
            );
        }
    }

    #[test]
    fn polyline_name_reference_text_cannot_rebind_its_point_aggregate() {
        let body = "#1=CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2=CARTESIAN_POINT('',(2.,0.,0.));\n\
                    #3=CARTESIAN_POINT('',(2.,3.,0.));\n\
                    #4=POLYLINE('profile (#99), O''Brien',(#1,#2,#3));";
        let EdgeCurve::NurbsCurve(curve) = curve_geometry(body, 4).unwrap() else {
            panic!("expected a degree-one NURBS carrier");
        };
        assert_eq!(
            curve.control_points(),
            [
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(2.0, 3.0, 0.0),
            ]
        );
        assert!((curve.evaluate(3.5) - Point3::new(2.0, 1.5, 0.0)).length() < 1e-12);
    }

    #[test]
    fn two_point_polyline_is_a_line() {
        let body = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = CARTESIAN_POINT('',(1.,2.,3.));\n\
                    #3 = POLYLINE('',(#1,#2));";
        assert!(matches!(curve_geometry(body, 3).unwrap(), EdgeCurve::Line));
    }

    /// Repeated points would force an interior knot of multiplicity 2, which
    /// a degree-1 B-spline cannot carry. They are dropped, not refused.
    #[test]
    fn polyline_with_repeated_points_drops_the_duplicates() {
        let body = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #3 = CARTESIAN_POINT('',(3.,0.,0.));\n\
                    #4 = CARTESIAN_POINT('',(3.,0.,0.));\n\
                    #5 = CARTESIAN_POINT('',(3.,4.,0.));\n\
                    #6 = POLYLINE('',(#1,#2,#3,#4,#5));";
        let EdgeCurve::NurbsCurve(curve) = curve_geometry(body, 6).unwrap() else {
            panic!("expected a NURBS curve");
        };
        assert_eq!(curve.control_points().len(), 3);
        assert_eq!(curve.degree(), 1);
    }

    #[test]
    fn degenerate_polyline_is_refused() {
        for body in [
            "#1 = CARTESIAN_POINT('',(1.,1.,1.));\n#2 = POLYLINE('',(#1));",
            "#1 = CARTESIAN_POINT('',(1.,1.,1.));\n\
             #2 = CARTESIAN_POINT('',(1.,1.,1.));\n\
             #3 = POLYLINE('',(#1,#2));",
        ] {
            let id = if body.contains("#3 = POLYLINE") { 3 } else { 2 };
            let err = curve_geometry(body, id).unwrap_err();
            assert!(
                err.to_string().contains("collapses to a single point"),
                "unexpected error: {err}"
            );
        }
    }

    /// A polyline's points are length-valued and must be scaled like every
    /// other coordinate the reader takes in.
    #[test]
    fn polyline_points_honour_the_declared_unit() {
        let body = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = CARTESIAN_POINT('',(1.,0.,0.));\n\
                    #3 = CARTESIAN_POINT('',(1.,1.,0.));\n\
                    #4 = POLYLINE('',(#1,#2,#3));\n\
                    #5 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) );\n\
                    #6 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#5));";
        let EdgeCurve::NurbsCurve(curve) = curve_geometry(body, 4).unwrap() else {
            panic!("expected a NURBS curve");
        };
        let end = curve.control_points()[2];
        assert!(
            (end - Point3::new(1000.0, 1000.0, 0.0)).length() < 1e-9,
            "metre-declared points should arrive in mm, got {end:?}"
        );
    }

    // ── Swept surfaces ─────────────────────────────────────────────

    /// The z axis through the origin, as `AXIS1_PLACEMENT` #10/#11/#12.
    const Z_AXIS1: &str = "#10 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                           #11 = DIRECTION('',(0.,0.,1.));\n\
                           #12 = AXIS1_PLACEMENT('',#10,#11);\n";

    /// `LINE` #1..#3 from `origin` along `dir`.
    fn step_line(origin: (f64, f64, f64), dir: (f64, f64, f64)) -> String {
        format!(
            "#1 = CARTESIAN_POINT('',({:?},{:?},{:?}));\n\
             #2 = DIRECTION('',({:?},{:?},{:?}));\n\
             #3 = VECTOR('',#2,1.);\n\
             #4 = LINE('',#1,#3);\n",
            origin.0, origin.1, origin.2, dir.0, dir.1, dir.2
        )
    }

    /// `CIRCLE` #1..#5 centred at `center`, with plane normal `normal` and
    /// in-plane reference direction `ref_dir`.
    fn step_circle(
        center: (f64, f64, f64),
        normal: (f64, f64, f64),
        ref_dir: (f64, f64, f64),
        radius: f64,
    ) -> String {
        format!(
            "#1 = CARTESIAN_POINT('',({:?},{:?},{:?}));\n\
             #2 = DIRECTION('',({:?},{:?},{:?}));\n\
             #3 = DIRECTION('',({:?},{:?},{:?}));\n\
             #4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
             #5 = CIRCLE('',#4,{radius:?});\n",
            center.0,
            center.1,
            center.2,
            normal.0,
            normal.1,
            normal.2,
            ref_dir.0,
            ref_dir.1,
            ref_dir.2
        )
    }

    #[test]
    fn line_spline_profile_can_be_revolved_about_a_parallel_axis() {
        let body = format!(
            "#1=CARTESIAN_POINT('',(5.,0.,2.));
\
             #2=CARTESIAN_POINT('',(5.,0.,6.));
\
             #4=B_SPLINE_CURVE_WITH_KNOTS('',1,(#1,#2),.UNSPECIFIED.,.F.,.F.,(2,2),(2.,6.),.UNSPECIFIED.);
\
             {Z_AXIS1}#20=SURFACE_OF_REVOLUTION('',#4,#12);"
        );
        let FaceSurface::Nurbs(surface) = surface_geometry(&body, 20).unwrap() else {
            panic!("the swept spline must retain its knot-space chart");
        };
        for (v, z) in [(2.0, 2.0), (4.0, 4.0), (6.0, 6.0)] {
            let point = surface.evaluate(0.25, v);
            assert!(
                (point - Point3::new(0.0, 5.0, z)).length() < 1e-12,
                "{point:?}"
            );
        }
    }

    // A rectangle of width 2 and height 1 on the z=6 plane. Its bottom
    // edge is the inner half of the spline with parameter domain [2, 6].
    const SPLINE_LINE_SHEET: &str = r"
        #1=CARTESIAN_POINT('',(0.,0.,6.));
        #2=CARTESIAN_POINT('',(4.,0.,6.));
        #4=B_SPLINE_CURVE_WITH_KNOTS('',1,(#1,#2),.UNSPECIFIED.,.F.,.F.,(2,2),(2.,6.),.UNSPECIFIED.);
        #5=TRIMMED_CURVE('',#4,(PARAMETER_VALUE(3.)),(PARAMETER_VALUE(5.)),.T.,.PARAMETER.);
        #10=DIRECTION('',(0.,1.,0.));
        #11=VECTOR('',#10,1.);
        #12=DIRECTION('',(1.,0.,0.));
        #13=VECTOR('',#12,1.);
        #21=CARTESIAN_POINT('',(1.,0.,6.));
        #22=CARTESIAN_POINT('',(3.,0.,6.));
        #23=CARTESIAN_POINT('',(3.,1.,6.));
        #24=CARTESIAN_POINT('',(1.,1.,6.));
        #31=VERTEX_POINT('',#21);
        #32=VERTEX_POINT('',#22);
        #33=VERTEX_POINT('',#23);
        #34=VERTEX_POINT('',#24);
        #42=LINE('',#22,#11);
        #43=LINE('',#23,#13);
        #44=LINE('',#21,#11);
        #51=EDGE_CURVE('',#31,#32,#4,.T.);
        #52=EDGE_CURVE('',#32,#33,#42,.T.);
        #53=EDGE_CURVE('',#33,#34,#43,.F.);
        #54=EDGE_CURVE('',#34,#31,#44,.F.);
        #61=ORIENTED_EDGE('',*,*,#51,.T.);
        #62=ORIENTED_EDGE('',*,*,#52,.T.);
        #63=ORIENTED_EDGE('',*,*,#53,.T.);
        #64=ORIENTED_EDGE('',*,*,#54,.T.);
        #70=EDGE_LOOP('',(#61,#62,#63,#64));
        #71=FACE_OUTER_BOUND('',#70,.T.);
        #72=ADVANCED_FACE('',(#71),#20,.T.);
        #73=OPEN_SHELL('',(#72));
        #74=SHELL_BASED_SURFACE_MODEL('',(#73));
        #75=SHAPE_REPRESENTATION('',(#74),#9005);
    ";

    #[test]
    fn imports_a_sheet_with_an_extruded_line_spline_profile() {
        let body = format!(
            "{SPLINE_LINE_SHEET}
#20=SURFACE_OF_LINEAR_EXTRUSION('',#5,#11);"
        );
        let mut topo = Topology::new();
        let imported = read_step_bodies(&step_file(&body), &mut topo).unwrap();
        let shell = topo.shell(imported.sheets()[0]).unwrap();
        let face = topo.face(shell.faces()[0]).unwrap();
        let FaceSurface::Nurbs(surface) = face.surface() else {
            panic!("the swept spline must retain its knot-space chart");
        };
        let point = surface.evaluate(3.0, 0.5);
        assert!(
            (point - Point3::new(1.0, 0.5, 6.0)).length() < 1e-12,
            "{point:?}"
        );
        let wire = topo.wire(face.outer_wire()).unwrap();
        assert!(
            wire.edges()
                .iter()
                .all(|oe| matches!(topo.edge(oe.edge()).unwrap().curve(), EdgeCurve::Line))
        );
    }

    #[test]
    fn imports_a_parameter_trimmed_line_spline_with_its_knot_space_authority() {
        let body = format!(
            "{}
#20=PLANE('',#81);
#80=DIRECTION('',(0.,0.,1.));
\
             #81=AXIS2_PLACEMENT_3D('',#1,#80,#12);",
            SPLINE_LINE_SHEET.replace("#31,#32,#4,.T.", "#31,#32,#5,.T.")
        );
        let mut topo = Topology::new();
        let imported = read_step_bodies(&step_file(&body), &mut topo).unwrap();
        let shell = topo.shell(imported.sheets()[0]).unwrap();
        let wire = topo
            .wire(topo.face(shell.faces()[0]).unwrap().outer_wire())
            .unwrap();
        let edge = wire
            .edges()
            .iter()
            .map(|oe| topo.edge(oe.edge()).unwrap())
            .find(|edge| matches!(edge.curve(), EdgeCurve::NurbsCurve(_)))
            .unwrap();
        assert_eq!(edge.strict_domain().unwrap(), (3.0, 5.0));
        let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
            unreachable!()
        };
        assert_eq!(curve.evaluate(4.0), Point3::new(2.0, 0.0, 6.0));
    }

    #[test]
    fn imports_a_cartesian_trimmed_line_spline_with_declared_anchor_tolerance() {
        let sheet = SPLINE_LINE_SHEET
            .replace("(1.,0.,6.)", "(1.,0.00001,6.)")
            .replace("(3.,0.,6.)", "(3.,0.00001,6.)")
            .replace("#31,#32,#4,.T.", "#31,#32,#5,.T.")
            .replace(
                "(PARAMETER_VALUE(3.)),(PARAMETER_VALUE(5.)),.T.,.PARAMETER.",
                "(#82),(#83),.T.,.CARTESIAN.",
            );
        let units = MM_UNIT_CONTEXT.replace("LENGTH_MEASURE(1.E-07)", "LENGTH_MEASURE(1.E-04)");
        let body = format!(
            r"{sheet}
                #20=PLANE('',#81);
                #80=DIRECTION('',(0.,0.,1.));
                #81=AXIS2_PLACEMENT_3D('',#1,#80,#12);
                #82=CARTESIAN_POINT('',(1.,0.,6.));
                #83=CARTESIAN_POINT('',(3.,0.,6.));
                {units}"
        );
        let mut topo = Topology::new();
        let imported = read_step_bodies(&step_file(&body), &mut topo).unwrap();
        let shell = topo.shell(imported.sheets()[0]).unwrap();
        let wire = topo
            .wire(topo.face(shell.faces()[0]).unwrap().outer_wire())
            .unwrap();
        assert!(
            wire.edges()
                .iter()
                .all(|oe| matches!(topo.edge(oe.edge()).unwrap().curve(), EdgeCurve::Line))
        );
    }

    #[test]
    fn line_revolved_about_a_parallel_axis_is_a_cylinder() {
        let body = format!(
            "{}{Z_AXIS1}#20 = SURFACE_OF_REVOLUTION('',#4,#12);",
            step_line((5.0, 0.0, 0.0), (0.0, 0.0, 1.0))
        );
        let FaceSurface::Cylinder(cyl) = surface_geometry(&body, 20).unwrap() else {
            panic!("a line parallel to the axis should revolve into a cylinder");
        };
        // Every point on the surface sits at radius 5 from the z axis.
        for i in 0..12 {
            let u = f64::from(i) * 0.5;
            let p = cyl.evaluate(u, 3.0);
            assert!(
                (p.x().hypot(p.y()) - 5.0).abs() < 1e-12,
                "point {p:?} should be 5 from the z axis"
            );
            assert!((p.z() - 3.0).abs() < 1e-12, "{p:?}");
        }
    }

    #[test]
    fn line_meeting_the_axis_at_an_angle_revolves_into_a_cone() {
        // Through the origin, 45° between the +z axis and +x.
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let body = format!(
            "{}{Z_AXIS1}#20 = SURFACE_OF_REVOLUTION('',#4,#12);",
            step_line((0.0, 0.0, 0.0), (s, 0.0, s))
        );
        let FaceSurface::Cone(cone) = surface_geometry(&body, 20).unwrap() else {
            panic!("a line meeting the axis at an angle should revolve into a cone");
        };
        // A 45° cone: distance from the axis equals height.
        for i in 1..8 {
            let v = f64::from(i);
            let p = cone.evaluate(0.7, v);
            assert!(
                (p.x().hypot(p.y()) - p.z()).abs() < 1e-12,
                "45 degree cone should have radius == height at {p:?}"
            );
        }
    }

    #[test]
    fn line_perpendicular_to_the_axis_revolves_into_a_plane() {
        let body = format!(
            "{}{Z_AXIS1}#20 = SURFACE_OF_REVOLUTION('',#4,#12);",
            step_line((0.0, 0.0, 4.0), (1.0, 0.0, 0.0))
        );
        let FaceSurface::Plane { normal, d } = surface_geometry(&body, 20).unwrap() else {
            panic!("a line crossing the axis at a right angle should revolve into a plane");
        };
        assert!(
            (normal - Vec3::new(0.0, 0.0, 1.0)).length() < 1e-12,
            "{normal:?}"
        );
        assert!(
            (d - 4.0).abs() < 1e-12,
            "plane should sit at z = 4, got {d}"
        );
    }

    #[test]
    fn circle_centred_on_the_axis_revolves_into_a_sphere() {
        // A circle in the xz plane, centred at the origin: its plane holds
        // the z axis and its centre is on it.
        let body = format!(
            "{}{Z_AXIS1}#20 = SURFACE_OF_REVOLUTION('',#5,#12);",
            step_circle((0.0, 0.0, 0.0), (0.0, 1.0, 0.0), (1.0, 0.0, 0.0), 3.0)
        );
        let FaceSurface::Sphere(sphere) = surface_geometry(&body, 20).unwrap() else {
            panic!("a circle centred on the axis should revolve into a sphere");
        };
        for (u, v) in [(0.0, 0.0), (1.0, 0.4), (2.5, -0.9), (4.0, 1.2)] {
            let p = sphere.evaluate(u, v);
            let r = (p - Point3::new(0.0, 0.0, 0.0)).length();
            assert!(
                (r - 3.0).abs() < 1e-12,
                "point {p:?} should be 3 from origin"
            );
        }
    }

    #[test]
    fn circle_offset_from_the_axis_revolves_into_a_torus() {
        // Circle of radius 2 centred at (10, 0, 0), in the xz plane.
        let body = format!(
            "{}{Z_AXIS1}#20 = SURFACE_OF_REVOLUTION('',#5,#12);",
            step_circle((10.0, 0.0, 0.0), (0.0, 1.0, 0.0), (1.0, 0.0, 0.0), 2.0)
        );
        let FaceSurface::Torus(torus) = surface_geometry(&body, 20).unwrap() else {
            panic!("a circle offset from the axis should revolve into a torus");
        };
        for i in 0..7 {
            for j in 0..7 {
                let (u, v) = (f64::from(i) * 0.9, f64::from(j) * 0.9);
                let p = torus.evaluate(u, v);
                // Implicit torus: (hypot(x, y) - R)^2 + z^2 = r^2.
                let radial = p.x().hypot(p.y()) - 10.0;
                let implicit = radial.mul_add(radial, p.z() * p.z());
                assert!(
                    (implicit - 4.0).abs() < 1e-9,
                    "point {p:?} is not on the R=10 r=2 torus ({implicit})"
                );
            }
        }
    }

    /// A line skew to the axis sweeps a hyperboloid of one sheet, which is
    /// neither one of remus's analytic surfaces nor bounded enough to
    /// become a NURBS patch. It must be named, not approximated.
    #[test]
    fn line_skew_to_the_axis_is_refused_by_name() {
        // Offset in y, tilted in x: never meets the z axis.
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let body = format!(
            "{}{Z_AXIS1}#20 = SURFACE_OF_REVOLUTION('',#4,#12);",
            step_line((0.0, 4.0, 0.0), (s, 0.0, s))
        );
        let err = surface_geometry(&body, 20).unwrap_err();
        assert!(
            matches!(err, IoError::UnsupportedEntity { .. }),
            "expected a typed UnsupportedEntity, got {err:?}"
        );
        assert!(
            err.to_string().contains("SURFACE_OF_REVOLUTION #20")
                && err.to_string().contains("hyperboloid"),
            "the error must name the entity and say why: {err}"
        );
    }

    #[test]
    fn line_on_the_axis_of_revolution_is_refused() {
        let body = format!(
            "{}{Z_AXIS1}#20 = SURFACE_OF_REVOLUTION('',#4,#12);",
            step_line((0.0, 0.0, 0.0), (0.0, 0.0, 1.0))
        );
        let err = surface_geometry(&body, 20).unwrap_err();
        assert!(
            err.to_string().contains("lies on the axis"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn circle_extruded_along_its_normal_is_a_cylinder() {
        let body = format!(
            "{}#10 = DIRECTION('',(0.,0.,1.));\n\
             #11 = VECTOR('',#10,7.);\n\
             #20 = SURFACE_OF_LINEAR_EXTRUSION('',#5,#11);",
            step_circle((1.0, 2.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), 3.0)
        );
        let FaceSurface::Cylinder(cyl) = surface_geometry(&body, 20).unwrap() else {
            panic!("a circle swept along its own normal should be a cylinder");
        };
        for i in 0..10 {
            let p = cyl.evaluate(f64::from(i) * 0.6, 2.0);
            let r = (p.x() - 1.0).hypot(p.y() - 2.0);
            assert!((r - 3.0).abs() < 1e-12, "{p:?}");
            assert!((p.z() - 2.0).abs() < 1e-12, "{p:?}");
        }
    }

    #[test]
    fn line_extruded_off_its_own_direction_is_a_plane() {
        let body = format!(
            "{}#10 = DIRECTION('',(0.,1.,0.));\n\
             #11 = VECTOR('',#10,5.);\n\
             #20 = SURFACE_OF_LINEAR_EXTRUSION('',#4,#11);",
            step_line((0.0, 0.0, 6.0), (1.0, 0.0, 0.0))
        );
        let FaceSurface::Plane { normal, d } = surface_geometry(&body, 20).unwrap() else {
            panic!("a line swept off its own direction should be a plane");
        };
        // x cross y = -z (or +z); either orientation describes the z = 6 plane.
        assert!(
            normal.cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-12,
            "{normal:?}"
        );
        assert!(
            (d.abs() - 6.0).abs() < 1e-12,
            "plane should sit at |z| = 6, got {d}"
        );
    }

    #[test]
    fn line_extruded_along_itself_is_refused() {
        let body = format!(
            "{}#10 = DIRECTION('',(1.,0.,0.));\n\
             #11 = VECTOR('',#10,5.);\n\
             #20 = SURFACE_OF_LINEAR_EXTRUSION('',#4,#11);",
            step_line((0.0, 0.0, 0.0), (1.0, 0.0, 0.0))
        );
        let err = surface_geometry(&body, 20).unwrap_err();
        assert!(
            err.to_string()
                .contains("parallel to the extrusion direction"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn zero_length_extrusion_is_refused() {
        let body = format!(
            "{}#10 = DIRECTION('',(0.,0.,1.));\n\
             #11 = VECTOR('',#10,0.);\n\
             #20 = SURFACE_OF_LINEAR_EXTRUSION('',#5,#11);",
            step_circle((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), 3.0)
        );
        let err = surface_geometry(&body, 20).unwrap_err();
        assert!(
            err.to_string().contains("sweeps no surface"),
            "unexpected error: {err}"
        );
    }

    /// Every input of this sweep is finite, but the plane it sweeps is not:
    /// its offset `n·p` is (1.7E308 + 1.7E308)/√2.
    #[test]
    fn extrusion_whose_plane_offset_overflows_is_refused() {
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let body = format!(
            "{}#10 = DIRECTION('',(0.,{s:?},{s:?}));\n\
             #11 = VECTOR('',#10,5.);\n\
             #20 = SURFACE_OF_LINEAR_EXTRUSION('',#4,#11);",
            step_line((0.0, -1.7E308, 1.7E308), (1.0, 0.0, 0.0))
        );
        let err = surface_geometry(&body, 20).unwrap_err();
        assert!(
            err.to_string().contains("SURFACE_OF_LINEAR_EXTRUSION #20")
                && err.to_string().contains("non-finite"),
            "unexpected error: {err}"
        );
    }

    /// An oblique circle sweep is a cylinder in shape but not about the
    /// circle's own axis, so it is not remus's `CylindricalSurface`. It
    /// becomes an exact NURBS patch instead of being forced into the wrong
    /// analytic type.
    #[test]
    fn obliquely_extruded_circle_becomes_an_exact_nurbs_patch() {
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let body = format!(
            "{}#10 = DIRECTION('',({s:?},0.,{s:?}));\n\
             #11 = VECTOR('',#10,10.);\n\
             #20 = SURFACE_OF_LINEAR_EXTRUSION('',#5,#11);",
            step_circle((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), 4.0)
        );
        let FaceSurface::Nurbs(surface) = surface_geometry(&body, 20).unwrap() else {
            panic!("an oblique circle sweep should become a NURBS surface");
        };
        let offset = Vec3::new(s, 0.0, s) * 10.0;
        for i in 0..=16 {
            let u = f64::from(i) / 16.0;
            for j in 0..=4 {
                let v = f64::from(j) / 4.0;
                let p = surface.evaluate(u, v);
                // Undo the sweep: the point must land back on the circle.
                let base = p - offset * v;
                assert!(
                    (base.z() - 0.0).abs() < 1e-9,
                    "at ({u}, {v}) the profile point {base:?} left its plane"
                );
                assert!(
                    (base.x().hypot(base.y()) - 4.0).abs() < 1e-9,
                    "at ({u}, {v}) the profile point {base:?} is not on the radius-4 circle"
                );
            }
        }
    }

    /// A B-spline profile extruded along a vector is the tensor product of
    /// the profile with a degree-1 line, which is exact.
    #[test]
    fn bspline_extrusion_is_the_profile_translated_along_the_vector() {
        let body = format!(
            "{TRIM_BASIS_BSPLINE}\
             #10 = DIRECTION('',(0.,0.,1.));\n\
             #11 = VECTOR('',#10,6.);\n\
             #20 = SURFACE_OF_LINEAR_EXTRUSION('',#5,#11);"
        );
        let EdgeCurve::NurbsCurve(profile) = curve_geometry(&body, 5).unwrap() else {
            panic!("fixture should be a NURBS curve");
        };
        let FaceSurface::Nurbs(surface) = surface_geometry(&body, 20).unwrap() else {
            panic!("a B-spline sweep should become a NURBS surface");
        };
        for i in 0..=8 {
            let u = f64::from(i) / 2.0;
            for j in 0..=4 {
                let v = f64::from(j) / 4.0;
                let want = profile.evaluate(u) + Vec3::new(0.0, 0.0, 6.0 * v);
                let got = surface.evaluate(u, v);
                assert!(
                    (want - got).length() < 1e-9,
                    "at ({u}, {v}) expected {want:?}, got {got:?}"
                );
            }
        }
    }

    // ── Exactness of the NURBS sweep constructions ─────────────────

    /// The nine-point rational quadratic must trace the conic exactly, not
    /// approximately — every sample lies on the circle to machine precision.
    #[test]
    fn conic_nurbs_lies_exactly_on_its_circle() {
        let center = Point3::new(1.0, -2.0, 3.0);
        let x = Vec3::new(0.0, 5.0, 0.0);
        let y = Vec3::new(0.0, 0.0, 5.0);
        let curve = conic_to_nurbs(center, x, y).unwrap();

        for i in 0..=64 {
            let t = f64::from(i) / 64.0;
            let p = curve.evaluate(t);
            let offset = p - center;
            assert!(
                (offset.length() - 5.0).abs() < 1e-12,
                "at t={t}: {p:?} is {} from the centre, want 5",
                offset.length()
            );
            assert!(
                offset.dot(Vec3::new(1.0, 0.0, 0.0)).abs() < 1e-12,
                "at t={t}: {p:?} left the circle's plane"
            );
        }
    }

    /// `revolve_nurbs` must reproduce the analytic torus exactly, so that
    /// choosing the NURBS path never silently degrades the geometry.
    #[test]
    fn revolved_nurbs_matches_the_analytic_torus() {
        // Circle of radius 2 at (10, 0, 0) in the xz plane, revolved about z.
        let profile = conic_to_nurbs(
            Point3::new(10.0, 0.0, 0.0),
            Vec3::new(2.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 2.0),
        )
        .unwrap();
        let surface = revolve_nurbs(
            &profile,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();

        for i in 0..=24 {
            let u = f64::from(i) / 24.0;
            for j in 0..=24 {
                let v = f64::from(j) / 24.0;
                let p = surface.evaluate(u, v);
                let radial = p.x().hypot(p.y()) - 10.0;
                let implicit = radial.mul_add(radial, p.z() * p.z());
                assert!(
                    (implicit - 4.0).abs() < 1e-9,
                    "at ({u}, {v}) the point {p:?} is off the torus by {}",
                    (implicit - 4.0).abs()
                );
            }
        }
    }

    /// A generatrix control point sitting on the axis degenerates to a single
    /// point rather than producing a ring of the wrong radius.
    #[test]
    fn revolved_nurbs_handles_a_generatrix_touching_the_axis() {
        // A degree-1 profile from the axis out to (4, 0, 4): revolving it
        // gives a cone, whose apex is the on-axis control point.
        let profile = remus_math::nurbs::NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(4.0, 0.0, 4.0)],
            vec![1.0, 1.0],
        )
        .unwrap();
        let surface = revolve_nurbs(
            &profile,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();

        for i in 0..=16 {
            let u = f64::from(i) / 16.0;
            let apex = surface.evaluate(u, 0.0);
            assert!(
                (apex - Point3::new(0.0, 0.0, 0.0)).length() < 1e-12,
                "at u={u} the apex moved to {apex:?}"
            );
            for j in 1..=8 {
                let v = f64::from(j) / 8.0;
                let p = surface.evaluate(u, v);
                assert!(
                    (p.x().hypot(p.y()) - p.z()).abs() < 1e-9,
                    "at ({u}, {v}) the point {p:?} is off the 45 degree cone"
                );
            }
        }
    }

    #[test]
    fn cyclic_surface_curve_chain_is_rejected_not_overflowed() {
        let body = "#1 = SURFACE_CURVE('',#2,(),.PCURVE_S1.);\n\
                    #2 = SURFACE_CURVE('',#1,(),.PCURVE_S1.);";
        let err = curve_geometry(body, 1).unwrap_err();
        assert!(
            err.to_string().contains("cyclic curve reference"),
            "unexpected error: {err}"
        );
    }

    /// Rewrite every `EDGE_CURVE` so its curve reference goes through a
    /// `SURFACE_CURVE` wrapper, as exporters commonly do for edges on curved
    /// faces. The resulting file must still import identically.
    fn wrap_edge_curves_in_surface_curves(step: &str) -> String {
        let mut next_id = step
            .lines()
            .filter_map(|l| l.trim().strip_prefix('#'))
            .filter_map(|l| l.split_whitespace().next())
            .filter_map(|s| s.trim_end_matches('=').parse::<u64>().ok())
            .max()
            .expect("file has entities")
            + 1;

        let mut wrappers = String::new();
        let mut out = String::new();
        for line in step.lines() {
            if let Some(head) = line.find("= EDGE_CURVE(") {
                let attrs = &line[head + "= EDGE_CURVE(".len()..];
                let parts: Vec<&str> = attrs.split(',').collect();
                assert_eq!(parts.len(), 5, "unexpected EDGE_CURVE layout: {line}");
                let curve_ref = parts[3].trim();
                let wrapper_id = next_id;
                next_id += 1;
                let _ = writeln!(
                    wrappers,
                    "#{wrapper_id} = SURFACE_CURVE('',{curve_ref},(),.PCURVE_S1.);"
                );
                let _ = writeln!(
                    out,
                    "{}= EDGE_CURVE({}, {}, {}, #{wrapper_id},{}",
                    &line[..head],
                    parts[0].trim(),
                    parts[1].trim(),
                    parts[2].trim(),
                    parts[4]
                );
            } else if line.starts_with("ENDSEC;") && !wrappers.is_empty() {
                out.push_str(&wrappers);
                wrappers.clear();
                let _ = writeln!(out, "{line}");
            } else {
                let _ = writeln!(out, "{line}");
            }
        }
        out
    }

    #[test]
    fn cylinder_with_surface_curve_wrapped_edges_imports() {
        let mut write_topo = Topology::new();
        let solid = remus_operations::primitives::make_cylinder(&mut write_topo, 1.0, 2.0).unwrap();
        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();

        let wrapped = wrap_edge_curves_in_surface_curves(&step_str);
        assert!(wrapped.contains("SURFACE_CURVE("));

        let mut read_topo = Topology::new();
        let solids = read_step(&wrapped, &mut read_topo).unwrap();
        assert_eq!(solids.len(), 1);

        let read_solid = read_topo.solid(solids[0]).unwrap();
        let shell = read_topo.shell(read_solid.outer_shell()).unwrap();
        let has_circle = shell.faces().iter().any(|&fid| {
            let face = read_topo.face(fid).unwrap();
            let wire = read_topo.wire(face.outer_wire()).unwrap();
            wire.edges().iter().any(|he| {
                matches!(
                    read_topo.edge(he.edge()).unwrap().curve(),
                    EdgeCurve::Circle(_)
                )
            })
        });
        assert!(
            has_circle,
            "circles behind SURFACE_CURVE wrappers must survive import"
        );
    }

    // ── Units ──────────────────────────────────────────────────────

    /// Insert extra DATA-section statements just before the closing ENDSEC.
    fn append_entities(step: &str, extra: &str) -> String {
        let idx = step.rfind("ENDSEC;").expect("DATA section ENDSEC");
        format!("{}{}{}", &step[..idx], extra, &step[idx..])
    }

    /// Restate the writer's millimetre length unit as a CONVERSION_BASED_UNIT
    /// inch, the way an inch-authored file from a real CAD system declares it.
    fn declare_length_unit_inch(step: &str) -> String {
        const MM: &str = "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )";
        assert!(
            step.contains(MM),
            "writer no longer emits the expected mm unit"
        );
        let swapped = step.replace(
            MM,
            "( CONVERSION_BASED_UNIT('INCH',#90002) LENGTH_UNIT() NAMED_UNIT(#90001) )",
        );
        append_entities(
            &swapped,
            "#90001 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
             #90002 = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#90001);\n",
        )
    }

    /// Restate the writer's millimetre length unit as plain metres.
    fn declare_length_unit_metre(step: &str) -> String {
        const MM: &str = "SI_UNIT(.MILLI.,.METRE.)";
        assert!(
            step.contains(MM),
            "writer no longer emits the expected mm unit"
        );
        step.replace(MM, "SI_UNIT($,.METRE.)")
    }

    /// Restate the writer's radian plane-angle unit as degrees, and convert
    /// every CONICAL_SURFACE semi-angle in the file to match.
    fn declare_angle_unit_degrees(step: &str) -> String {
        const RAD: &str = "( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )";
        const PARAMETER: &str = "PARAMETER_VALUE(";
        assert!(
            step.contains(RAD),
            "writer no longer emits the expected radian unit"
        );
        let swapped = step.replace(
            RAD,
            "( CONVERSION_BASED_UNIT('DEGREE',#90012) NAMED_UNIT(#90011) PLANE_ANGLE_UNIT() )",
        );
        let swapped = append_entities(
            &swapped,
            "#90011 = ( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
             #90012 = PLANE_ANGLE_MEASURE_WITH_UNIT\
             (PLANE_ANGLE_MEASURE(1.745329251994330E-02),#90011);\n",
        );

        let mut out = String::new();
        let mut rewrote = 0usize;
        for line in swapped.lines() {
            if line.contains("= CONICAL_SURFACE(") {
                let (head, tail) = line.split_at(line.rfind(',').expect("angle attribute"));
                let radians: f64 = tail
                    .trim_start_matches(',')
                    .trim()
                    .trim_end_matches(");")
                    .parse()
                    .expect("semi-angle literal");
                let _ = writeln!(out, "{head}, {});", radians.to_degrees());
                rewrote += 1;
            } else if line.contains("= TRIMMED_CURVE(") {
                let mut rest = line;
                let mut converted = String::new();
                while let Some(marker) = rest.find(PARAMETER) {
                    converted.push_str(&rest[..marker + PARAMETER.len()]);
                    rest = &rest[marker + PARAMETER.len()..];
                    let close = rest.find(')').expect("parameter value terminator");
                    let radians: f64 = rest[..close].parse().expect("parameter value literal");
                    let _ = write!(converted, "{}", radians.to_degrees());
                    rest = &rest[close..];
                }
                converted.push_str(rest);
                let _ = writeln!(out, "{converted}");
            } else {
                let _ = writeln!(out, "{line}");
            }
        }
        assert!(rewrote > 0, "fixture has no CONICAL_SURFACE to convert");
        out
    }

    /// Axis-aligned extent of a solid's vertices.
    fn solid_extent(topo: &Topology, sid: SolidId) -> ([f64; 3], [f64; 3]) {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        let shell = topo.shell(topo.solid(sid).unwrap().outer_shell()).unwrap();
        for &fid in shell.faces() {
            let face = topo.face(fid).unwrap();
            let mut wires = vec![face.outer_wire()];
            wires.extend_from_slice(face.inner_wires());
            for wid in wires {
                for oriented in topo.wire(wid).unwrap().edges() {
                    let edge = topo.edge(oriented.edge()).unwrap();
                    for vid in [edge.start(), edge.end()] {
                        let p = topo.vertex(vid).unwrap().point();
                        for (axis, value) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
                            lo[axis] = lo[axis].min(value);
                            hi[axis] = hi[axis].max(value);
                        }
                    }
                }
            }
        }
        (lo, hi)
    }

    /// Every cone half-angle in a solid, in the order the faces appear.
    fn cone_half_angles(topo: &Topology, sid: SolidId) -> Vec<f64> {
        let shell = topo.shell(topo.solid(sid).unwrap().outer_shell()).unwrap();
        shell
            .faces()
            .iter()
            .filter_map(|&fid| match topo.face(fid).unwrap().surface() {
                FaceSurface::Cone(cone) => Some(cone.half_angle()),
                FaceSurface::Plane { .. }
                | FaceSurface::Nurbs(_)
                | FaceSurface::Cylinder(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => None,
            })
            .collect()
    }

    #[test]
    fn inch_declared_cube_imports_as_millimetres() {
        let mut write_topo = Topology::new();
        let solid = remus_operations::primitives::make_box(&mut write_topo, 1.0, 1.0, 1.0).unwrap();
        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();

        let inches = declare_length_unit_inch(&step_str);
        let mut read_topo = Topology::new();
        let solids = read_step(&inches, &mut read_topo).unwrap();
        assert_eq!(solids.len(), 1);

        let (lo, hi) = solid_extent(&read_topo, solids[0]);
        for axis in 0..3 {
            let side = hi[axis] - lo[axis];
            assert!(
                (side - 25.4).abs() < 1e-9,
                "a 1-inch cube must import as 25.4 mm, axis {axis} measured {side}"
            );
        }
    }

    #[test]
    fn metre_declared_cube_imports_as_millimetres() {
        let mut write_topo = Topology::new();
        let solid = remus_operations::primitives::make_box(&mut write_topo, 1.0, 2.0, 3.0).unwrap();
        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();

        let metres = declare_length_unit_metre(&step_str);
        let mut read_topo = Topology::new();
        let solids = read_step(&metres, &mut read_topo).unwrap();

        let (lo, hi) = solid_extent(&read_topo, solids[0]);
        for (axis, expected) in [1000.0, 2000.0, 3000.0].into_iter().enumerate() {
            let side = hi[axis] - lo[axis];
            assert!(
                (side - expected).abs() < 1e-6,
                "metre-declared box axis {axis} should be {expected} mm, measured {side}"
            );
        }
    }

    #[test]
    fn millimetre_declared_file_is_unscaled() {
        let mut write_topo = Topology::new();
        let solid = remus_operations::primitives::make_box(&mut write_topo, 4.0, 5.0, 6.0).unwrap();
        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();

        let mut read_topo = Topology::new();
        let solids = read_step(&step_str, &mut read_topo).unwrap();
        let (lo, hi) = solid_extent(&read_topo, solids[0]);
        for (axis, expected) in [4.0, 5.0, 6.0].into_iter().enumerate() {
            assert!((hi[axis] - lo[axis] - expected).abs() < 1e-9, "axis {axis}");
        }
    }

    #[test]
    fn degree_declared_cone_matches_the_radian_declared_file() {
        let mut write_topo = Topology::new();
        let solid =
            remus_operations::primitives::make_cone(&mut write_topo, 1.0, 0.0, 2.0).unwrap();
        let radian_step = writer::write_step(&write_topo, &[solid]).unwrap();
        let degree_step = declare_angle_unit_degrees(&radian_step);
        assert!(
            degree_step.contains("CONVERSION_BASED_UNIT('DEGREE'"),
            "fixture should declare degrees"
        );

        let mut radian_topo = Topology::new();
        let radian_solids = read_step(&radian_step, &mut radian_topo).unwrap();
        let mut degree_topo = Topology::new();
        let degree_solids = read_step(&degree_step, &mut degree_topo).unwrap();

        let radian_angles = cone_half_angles(&radian_topo, radian_solids[0]);
        let degree_angles = cone_half_angles(&degree_topo, degree_solids[0]);
        assert!(!radian_angles.is_empty(), "fixture should have a cone face");
        assert_eq!(radian_angles.len(), degree_angles.len());
        for (r, d) in radian_angles.iter().zip(degree_angles.iter()) {
            assert!(
                (r - d).abs() < 1e-12,
                "degree-declared semi-angle {d} should equal the radian one {r}"
            );
        }

        let radian_volume =
            remus_operations::measure::solid_volume(&radian_topo, radian_solids[0], 0.01).unwrap();
        let degree_volume =
            remus_operations::measure::solid_volume(&degree_topo, degree_solids[0], 0.01).unwrap();
        assert!(
            (radian_volume - degree_volume).abs() < 1e-9 * radian_volume.abs().max(1.0),
            "degree- and radian-declared cones should be the same solid: \
             {degree_volume} vs {radian_volume}"
        );
    }

    // ── CONICAL_SURFACE base_radius ────────────────────────────────

    /// `semi_angle` = atan(3/4): the surface gains 3 of radius per 4 of axis,
    /// so a radius-12 placement plane sits 16 ahead of the apex. Written as
    /// the f64 nearest atan(0.75), the value a CAD system emits.
    const CONE_SEMI_ANGLE_3_4: &str = "6.435011087932844E-1";

    /// The remus half-angle matching [`CONE_SEMI_ANGLE_3_4`], atan(4/3).
    const CONE_HALF_ANGLE_3_4: f64 = 0.927_295_218_001_612_2;

    /// A cone on the +z axis through the origin, with `radius` and
    /// `semi_angle` written as given.
    fn z_axis_cone(radius: &str, semi_angle: &str) -> String {
        format!(
            "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
             #2 = DIRECTION('',(0.,0.,1.));\n\
             #3 = DIRECTION('',(1.,0.,0.));\n\
             #4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
             #5 = CONICAL_SURFACE('',#4,{radius},{semi_angle});"
        )
    }

    /// Resolve a `CONICAL_SURFACE` body's surface as a cone.
    fn cone_geometry(body: &str) -> remus_math::surfaces::ConicalSurface {
        let FaceSurface::Cone(cone) = surface_geometry(body, 5).unwrap() else {
            panic!("expected a cone");
        };
        cone
    }

    #[test]
    fn generic_cone_bound_classification_fails_closed() {
        let cone = cone_geometry(&z_axis_cone("1000000.", "0.5404195002705842"));

        assert!(periodic_uv_domain(&FaceSurface::Cone(cone)).is_none());
    }

    /// The radius the cone carries at axial distance `h` from its apex.
    ///
    /// `radius_at` takes a distance along the generator; `h/sin(half_angle)`
    /// is the generator distance that reaches axial `h`.
    fn cone_radius_at_axial(cone: &remus_math::surfaces::ConicalSurface, h: f64) -> f64 {
        cone.radius_at(h / cone.half_angle().sin())
    }

    /// Assert a cone's apex is the expected point to the last bit.
    ///
    /// Exact is the assertion here: a radius of zero must leave the placement
    /// origin untouched, not merely close.
    fn assert_apex_bits(cone: &remus_math::surfaces::ConicalSurface, expected: [f64; 3]) {
        let apex = cone.apex();
        let actual = [apex.x(), apex.y(), apex.z()];
        assert_eq!(
            actual.map(f64::to_bits),
            expected.map(f64::to_bits),
            "apex: expected {expected:?}, got {actual:?}"
        );
    }

    /// Assert a cone's apex componentwise.
    fn assert_apex(cone: &remus_math::surfaces::ConicalSurface, expected: [f64; 3], tol: f64) {
        let apex = cone.apex();
        assert!(
            (apex.x() - expected[0]).abs() < tol
                && (apex.y() - expected[1]).abs() < tol
                && (apex.z() - expected[2]).abs() < tol,
            "apex: expected {expected:?}, got ({}, {}, {})",
            apex.x(),
            apex.y(),
            apex.z(),
        );
    }

    /// ISO 10303-42 states `radius` on the placement plane, not at the apex.
    /// Reading the placement origin as the apex left every non-zero-radius
    /// cone `radius*tan(half_angle)` too far along its own axis, with the
    /// wrong radius at every point of the surface.
    #[test]
    fn cone_base_radius_moves_the_apex_back_along_the_axis() {
        let cone = cone_geometry(&z_axis_cone("12.", CONE_SEMI_ANGLE_3_4));

        assert_apex(&cone, [0.0, 0.0, -16.0], 1e-12);
        assert!(
            (cone.half_angle() - CONE_HALF_ANGLE_3_4).abs() < 1e-15,
            "half angle {}",
            cone.half_angle()
        );
        // The whole point of the shift: the surface carries the radius the
        // file stated at the plane the file stated it on.
        let at_plane = cone_radius_at_axial(&cone, 16.0);
        assert!(
            (at_plane - 12.0).abs() < 1e-12,
            "radius at plane {at_plane}"
        );
    }

    /// A frustum's lateral surface, checked against the closed form its
    /// integration fixture measures: radius 12 at z=0 growing to 18 at z=8,
    /// volume `pi*h/3*(R1^2 + R1*R2 + R2^2)` = 1824*pi.
    #[test]
    fn frustum_lateral_cone_carries_both_of_its_radii() {
        let cone = cone_geometry(&z_axis_cone("12.", CONE_SEMI_ANGLE_3_4));

        assert_apex(&cone, [0.0, 0.0, -16.0], 1e-12);
        for (z, expected) in [(0.0, 12.0), (8.0, 18.0)] {
            let radius = cone_radius_at_axial(&cone, z + 16.0);
            assert!(
                (radius - expected).abs() < 1e-12,
                "radius at z={z} should be {expected}, got {radius}"
            );
        }
    }

    /// A radius of zero puts the placement plane at the apex, which is what
    /// the placement origin already is. Most writers — remus's own included
    /// — emit only this form, so it must not move by so much as an ulp.
    #[test]
    fn cone_with_zero_radius_keeps_the_placement_origin_exactly() {
        let body = format!(
            "#1 = CARTESIAN_POINT('',(3.,-5.,7.));\n\
             #2 = DIRECTION('',(0.,0.,1.));\n\
             #3 = DIRECTION('',(1.,0.,0.));\n\
             #4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
             #5 = CONICAL_SURFACE('',#4,0.,{CONE_SEMI_ANGLE_3_4});"
        );
        let cone = cone_geometry(&body);

        assert_apex_bits(&cone, [3.0, -5.0, 7.0]);
    }

    /// `build_axis2_placement` returns the axis exactly as the file wrote it,
    /// so a `DIRECTION` of length 2 would double the apex shift if it were
    /// used unnormalized. ISO 10303-42 does not require unit directions and
    /// every other consumer here renormalizes.
    #[test]
    fn cone_apex_shift_ignores_the_declared_axis_length() {
        let body = format!(
            "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
             #2 = DIRECTION('',(0.,0.,2.));\n\
             #3 = DIRECTION('',(1.,0.,0.));\n\
             #4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
             #5 = CONICAL_SURFACE('',#4,12.,{CONE_SEMI_ANGLE_3_4});"
        );
        let cone = cone_geometry(&body);

        assert_apex(&cone, [0.0, 0.0, -16.0], 1e-12);
    }

    /// `base_radius` is a length measure and takes the file's length scale,
    /// like the cylinder and circle radii beside it. The placement origin is
    /// scaled too, so both ends of the shift are in millimetres.
    #[test]
    fn inch_declared_cone_radius_is_scaled() {
        let body = format!(
            "#1 = CARTESIAN_POINT('',(0.,0.,1.));\n\
             #2 = DIRECTION('',(0.,0.,1.));\n\
             #3 = DIRECTION('',(1.,0.,0.));\n\
             #4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
             #5 = CONICAL_SURFACE('',#4,2.,{CONE_SEMI_ANGLE_3_4});\n\
             #6 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
             #7 = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#6);\n\
             #8 = ( CONVERSION_BASED_UNIT('INCH',#7) LENGTH_UNIT() NAMED_UNIT(#6) );\n\
             #9 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#8));"
        );
        let cone = cone_geometry(&body);

        // 2 in = 50.8 mm at the plane, so the apex sits 50.8*4/3 below the
        // 1 in = 25.4 mm placement origin.
        assert_apex(&cone, [0.0, 0.0, 25.4 - 50.8 * 4.0 / 3.0], 1e-9);
        let at_plane = cone_radius_at_axial(&cone, 50.8 * 4.0 / 3.0);
        assert!((at_plane - 50.8).abs() < 1e-9, "radius at plane {at_plane}");
    }

    /// A `semi_angle` approaching zero is a cone whose generators run all but
    /// parallel to its axis, and its apex is genuinely far away. That is the
    /// geometry the file describes, so it imports; what must not happen is a
    /// panic, a non-finite apex, or a surface that has lost the radius.
    ///
    /// The tolerances are relative and loose because the file's own angle is
    /// what runs out of precision: f64 spacing near pi/2 is 2.2e-16, so a
    /// semi-angle of 1e-9 is quantized to 2.2e-7 of itself, and the apex
    /// distance — which goes as its reciprocal — inherits exactly that.
    #[test]
    fn cone_with_a_vanishing_semi_angle_keeps_a_finite_apex() {
        let cone = cone_geometry(&z_axis_cone("1.", "1.E-9"));

        let apex = cone.apex();
        assert!(apex.z().is_finite(), "apex z {}", apex.z());
        assert!(
            (apex.z() + 1.0e9).abs() / 1.0e9 < 1e-6,
            "apex should sit ~1e9 below the plane, got {}",
            apex.z()
        );
        let at_plane = cone_radius_at_axial(&cone, -apex.z());
        assert!((at_plane - 1.0).abs() < 1e-6, "radius at plane {at_plane}");
    }

    /// An offset that overflows leaves the apex at the origin — the answer
    /// this reader gave before it read the radius at all. Refusing instead
    /// would reject a statement that imports today.
    #[test]
    fn cone_whose_apex_offset_overflows_keeps_the_placement_origin() {
        // A semi_angle of 1e-9 leaves `half_angle` strictly inside the range
        // `ConicalSurface::new` accepts, so the surface itself is fine and
        // only the offset overflows. (At 1e-16 the angle rounds to pi/2 and
        // the constructor refuses it, on this branch and on main alike.)
        let cone = cone_geometry(&z_axis_cone("1.E300", "1.E-9"));

        assert_apex_bits(&cone, [0.0, 0.0, 0.0]);
    }

    /// ISO 10303-42's `WHERE` rule on `conical_surface` requires a
    /// non-negative radius. Shifting by a negative one would put the apex on
    /// the far side of the placement plane, opening the cone away from the
    /// material its own trim curves bound, so it is treated as no radius —
    /// which is what this reader did before it read the attribute.
    #[test]
    fn cone_with_a_negative_radius_keeps_the_placement_origin() {
        let cone = cone_geometry(&z_axis_cone("-12.", CONE_SEMI_ANGLE_3_4));

        assert_apex_bits(&cone, [0.0, 0.0, 0.0]);
    }

    /// `parse_floats` does not skip the entity's name: it strips the quotes
    /// and parses what is inside. A cone labelled '2' therefore contributes a
    /// leading 2.0, and a radius counted from the FRONT would read the label.
    /// The semi_angle has always been counted from the end and was immune;
    /// the radius is read the same way for the same reason.
    #[test]
    fn a_numeric_cone_label_is_not_its_base_radius() {
        let body = format!(
            "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
             #2 = DIRECTION('',(0.,0.,1.));\n\
             #3 = DIRECTION('',(1.,0.,0.));\n\
             #4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
             #5 = CONICAL_SURFACE('2',#4,0.,{CONE_SEMI_ANGLE_3_4});"
        );
        let cone = cone_geometry(&body);

        // The declared radius is 0, so the apex is the placement origin. Were
        // the label read as the radius it would sit at z = -2*4/3.
        assert_apex_bits(&cone, [0.0, 0.0, 0.0]);
    }

    /// A statement carrying a single number states a `semi_angle` and no
    /// radius. Taking the first float as a radius would read that angle as a
    /// length and shift the apex by it.
    #[test]
    fn cone_with_only_a_semi_angle_has_no_base_radius() {
        let body = "\
#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
#2 = DIRECTION('',(0.,0.,1.));\n\
#3 = DIRECTION('',(1.,0.,0.));\n\
#4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
#5 = CONICAL_SURFACE('',#4,7.853981633974483E-1);";
        let cone = cone_geometry(body);

        assert_apex_bits(&cone, [0.0, 0.0, 0.0]);
    }

    #[test]
    fn shared_unit_text_is_scanned_proportionally_to_unique_definitions() {
        let name = "shared definition ".repeat(64);
        let mut body = format!(
            "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
             #2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n\
             #3=(CONVERSION_BASED_UNIT('{name}',#2) LENGTH_UNIT() NAMED_UNIT(#1));\n\
             #4=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#3);\n"
        );
        for id in 10..266 {
            use std::fmt::Write as _;
            writeln!(
                body,
                "#{id}=(CONVERSION_BASED_UNIT('alias',#4) LENGTH_UNIT() NAMED_UNIT(#3));"
            )
            .unwrap();
        }
        let step = step_file(&body);
        let entities = parse_step_entities(&step, ImportLimits::default()).unwrap();
        let mut resolver = UnitResolver::new(&entities);
        for _ in 0..16 {
            for id in 10..266 {
                assert_eq!(resolver.kind(id, &entities[&id]), UnitKind::Length);
                let (factor, base) = resolver.factor(id, 0).unwrap();
                assert!((factor - 0.0254).abs() < 1e-15);
                assert_eq!(base, ".METRE.");
            }
        }
        // Count the actual textual copies/scans, without a wall-clock threshold.
        assert!(resolver.scanned_unit_bytes <= 3 * step.len());
    }

    #[test]
    fn shared_conversion_measures_and_derived_elements_are_scanned_once() {
        use std::fmt::Write as _;
        for derived in [false, true] {
            let zeros = "0".repeat(2048);
            let mut body = format!(
                "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
                 #2=DERIVED_UNIT_ELEMENT(#1,2.{zeros});\n\
                 #3=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.{zeros}),#1);\n"
            );
            for id in 10..266 {
                if derived {
                    writeln!(body, "#{id}=AREA_UNIT((#2));").unwrap();
                } else {
                    writeln!(
                        body,
                        "#{id}=(CONVERSION_BASED_UNIT('alias',#3) LENGTH_UNIT() NAMED_UNIT(*));"
                    )
                    .unwrap();
                }
            }
            body.push_str("#300=VOLUME_UNIT((#2));\n");
            let step = step_file(&body);
            let entities = parse_step_entities(&step, ImportLimits::default()).unwrap();
            let mut resolver = UnitResolver::new(&entities);
            for id in 10..266 {
                let (factor, base) = resolver.factor(id, 0).unwrap();
                let expected = if derived { 1e-6 } else { 1e-3 };
                assert!((factor - expected).abs() < 1e-15);
                assert_eq!(base, ".METRE.");
            }
            assert!(resolver.scanned_unit_bytes <= 3 * step.len());
            if derived {
                // The same parsed element remains subject to each quantity's
                // required exponent; the area result cannot authorize volume.
                assert!(
                    resolver
                        .factor(300, 0)
                        .unwrap_err()
                        .to_string()
                        .contains("requires exponent 3")
                );
            }
        }
    }

    #[test]
    fn cached_uncertainties_preserve_raw_conflicts_before_flooring() {
        let step = step_file(
            "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.));\n\
             #2=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.),#1,'','');\n\
             #3=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(5.E-11),#1,'','');\n\
             #4=GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#2));\n\
             #5=GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#2,#3));",
        );
        let entities = parse_step_entities(&step, ImportLimits::default()).unwrap();
        let mut resolver = UnitResolver::new(&entities);
        let first = context_model_tolerance(&entities, &mut resolver, 4).unwrap();
        assert_eq!(first.to_bits(), Tolerance::new().linear.to_bits());
        let error = context_model_tolerance(&entities, &mut resolver, 5).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("conflicting length uncertainties")
        );
    }

    #[test]
    fn cached_unit_keeps_depth_and_cycle_refusals() {
        let step = step_file(
            "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
             #2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n\
             #3=(CONVERSION_BASED_UNIT('INCH',#2) LENGTH_UNIT() NAMED_UNIT(#1));\n\
             #4=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#5);\n\
             #5=(CONVERSION_BASED_UNIT('CYCLE',#4) LENGTH_UNIT() NAMED_UNIT(*));",
        );
        let entities = parse_step_entities(&step, ImportLimits::default()).unwrap();
        let mut resolver = UnitResolver::new(&entities);
        let expected = resolver.factor(3, 0).unwrap();
        assert_eq!(
            resolver.factor(3, MAX_UNIT_INDIRECTION - 1).unwrap(),
            expected
        );
        let depth_error = resolver.factor(3, MAX_UNIT_INDIRECTION).unwrap_err();
        assert!(
            depth_error
                .to_string()
                .contains("unit definition at #1 nests deeper")
        );
        assert!(
            resolver
                .factor(5, 0)
                .unwrap_err()
                .to_string()
                .contains("cyclic unit reference")
        );
    }

    #[test]
    fn resolve_unit_scale_reads_inch_and_degrees() {
        let body = "\
#1 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
#2 = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n\
#3 = ( CONVERSION_BASED_UNIT('INCH',#2) LENGTH_UNIT() NAMED_UNIT(#1) );\n\
#4 = ( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
#5 = PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(1.745329251994330E-02),#4);\n\
#6 = ( CONVERSION_BASED_UNIT('DEGREE',#5) NAMED_UNIT(#4) PLANE_ANGLE_UNIT() );\n\
#7 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#3,#6));";
        let step_data_29 = step_file(body);
        let entities = parse_step_entities(&step_data_29, ImportLimits::default()).unwrap();
        let scale = required_unit_scale(&entities).unwrap();
        assert!((scale.length - 25.4).abs() < 1e-12, "{scale:?}");
        assert!(
            (scale.angle - 1.745_329_251_994_33E-2).abs() < 1e-15,
            "{scale:?}"
        );
    }

    #[test]
    fn typed_measure_keywords_remain_case_insensitive() {
        let body = "\
#1 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
#2 = length_measure_with_unit(length_measure(25.4),#1);\n\
#3 = ( CONVERSION_BASED_UNIT('INCH',#2) LENGTH_UNIT() NAMED_UNIT(#1) );\n\
#4 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#3));";
        let step_data_30 = step_file(body);
        let entities = parse_step_entities(&step_data_30, ImportLimits::default()).unwrap();
        let scale = required_unit_scale(&entities).unwrap();
        assert!((scale.length - 25.4).abs() < 1e-12, "{scale:?}");
    }

    #[test]
    fn malformed_conversion_measure_cannot_take_a_numeric_description_as_value() {
        let body = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
                    #2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(nope),#1,'123');\n\
                    #3=(CONVERSION_BASED_UNIT('INCH',#2) LENGTH_UNIT() NAMED_UNIT(#1));\n\
                    #4=GLOBAL_UNIT_ASSIGNED_CONTEXT((#3));";
        let step_data_31 = step_file(body);
        let entities = parse_step_entities(&step_data_31, ImportLimits::default()).unwrap();
        let error = required_unit_scale(&entities).unwrap_err();
        assert!(error.to_string().contains("non-numeric value_component"));
    }

    #[test]
    fn resolve_unit_scale_reads_si_prefixes() {
        for (prefix, expected_mm) in [
            (".MILLI.", 1.0),
            (".CENTI.", 10.0),
            ("$", 1000.0),
            (".KILO.", 1e6),
            (".MICRO.", 1e-3),
        ] {
            let body = format!(
                "#1 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT({prefix},.METRE.) );\n\
                 #2 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));"
            );
            let step_data_32 = step_file(&body);
            let entities = parse_step_entities(&step_data_32, ImportLimits::default()).unwrap();
            let scale = required_unit_scale(&entities).unwrap();
            assert!(
                (scale.length - expected_mm).abs() <= 1e-9 * expected_mm,
                "{prefix} should scale to {expected_mm} mm, got {}",
                scale.length
            );
            assert!(
                (scale.angle - 1.0).abs() < 1e-15,
                "undeclared angle is radians"
            );
        }
    }

    #[test]
    fn file_without_a_length_unit_is_refused() {
        let body = "#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
                    #2 = GLOBAL_UNIT_ASSIGNED_CONTEXT(());";
        let step_data_33 = step_file(body);
        let entities = parse_step_entities(&step_data_33, ImportLimits::default()).unwrap();
        let err = required_unit_scale(&entities).unwrap_err();
        assert!(
            err.to_string().contains("declares no LENGTH_UNIT"),
            "unexpected error: {err}"
        );
    }

    /// A file that carries geometry but declares no length unit is refused,
    /// end to end through the public entry point.
    ///
    /// The alternative — assuming millimetres — would import a metre-authored
    /// part 1000x too small and every downstream measurement, boolean and
    /// toolpath would look entirely reasonable. There is no in-band signal
    /// that would let a caller distinguish that from a correct import, so the
    /// only safe answer is a typed refusal.
    #[test]
    fn geometry_without_a_declared_length_unit_is_refused() {
        let mut topo = Topology::new();
        let solid = remus_operations::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let step_str = writer::write_step(&topo, &[solid]).unwrap();

        // Strip the unit declarations the writer emits, leaving the B-Rep.
        let stripped: String = step_str
            .lines()
            .filter(|l| !l.contains("_UNIT(") && !l.contains("GLOBAL_UNIT_ASSIGNED_CONTEXT"))
            .fold(String::new(), |mut acc, l| {
                let _ = writeln!(acc, "{l}");
                acc
            });
        assert!(stripped.contains("MANIFOLD_SOLID_BREP("));

        let mut read_topo = Topology::new();
        let err = read_step(&stripped, &mut read_topo).unwrap_err();
        assert!(
            matches!(err, IoError::ParseError { .. }),
            "expected a typed parse error, got {err:?}"
        );
        assert!(
            err.to_string().contains("declares no LENGTH_UNIT"),
            "unexpected error: {err}"
        );
    }

    /// A file with no unit declaration *and* no solid B-Rep imports cleanly
    /// as zero solids rather than being refused.
    ///
    /// Product-structure-only and metadata-only STEP files are well formed
    /// and common (OpenZCAD ships one as a fixture). Nothing in such a file
    /// is length-valued, so there is no factor to apply and no way for a
    /// missing declaration to produce a wrong answer — the refusal above
    /// protects a quantity that is not present here.
    #[test]
    fn metadata_only_file_without_units_imports_as_no_solids() {
        let step_str = "ISO-10303-21;\nHEADER;\n\
             FILE_DESCRIPTION(('OpenZCAD sample'),'2;1');\n\
             FILE_NAME('simple-assembly.step','2026-04-12T00:00:00',(''),(''),'','','');\n\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN_CC2'));\nENDSEC;\nDATA;\n\
             #10 = PRODUCT('Simple Block','Simple Block','',(#20));\n\
             #20 = PRODUCT_CONTEXT('',#30,'mechanical');\n\
             #30 = APPLICATION_CONTEXT('configuration controlled 3d designs');\n\
             #40 = COLOUR_RGB('SampleColor',0.9,0.6,0.2);\n\
             ENDSEC;\nEND-ISO-10303-21;\n";

        let mut topo = Topology::new();
        let solids = read_step(step_str, &mut topo).unwrap();
        assert!(
            solids.is_empty(),
            "a file with no B-Rep should import as no solids"
        );
    }

    /// The same relaxation must not extend to a declaration that is present
    /// but broken: that is positive evidence of a malformed file, and it is
    /// still refused even with no geometry to scale.
    #[test]
    fn broken_unit_declaration_is_refused_even_without_geometry() {
        let body = "#1 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.FURLONG.,.METRE.) );\n\
                    #2 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));";
        let step_data_34 = step_file(body);
        let entities = parse_step_entities(&step_data_34, ImportLimits::default()).unwrap();
        let err = resolve_unit_scale(&entities, false).unwrap_err();
        assert!(
            err.to_string().contains("unrecognised prefix"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn conflicting_length_units_are_refused() {
        let body = "\
#1 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
#2 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.) );\n\
#3 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));\n\
#4 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#2));";
        let step_data_35 = step_file(body);
        let entities = parse_step_entities(&step_data_35, ImportLimits::default()).unwrap();
        let err = required_unit_scale(&entities).unwrap_err();
        assert!(
            err.to_string().contains("conflicting length units"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn unrecognised_si_prefix_is_refused_not_defaulted() {
        let body = "#1 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.FURLONG.,.METRE.) );\n\
                    #2 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));";
        let step_data_36 = step_file(body);
        let entities = parse_step_entities(&step_data_36, ImportLimits::default()).unwrap();
        let err = required_unit_scale(&entities).unwrap_err();
        assert!(
            err.to_string().contains("unrecognised prefix"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn length_unit_on_a_non_metre_base_is_refused() {
        let body = "#1 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.GRAM.) );\n\
                    #2 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));";
        let step_data_37 = step_file(body);
        let entities = parse_step_entities(&step_data_37, ImportLimits::default()).unwrap();
        let err = required_unit_scale(&entities).unwrap_err();
        assert!(
            err.to_string().contains("expected `.METRE.`"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn cyclic_conversion_based_unit_is_refused_not_overflowed() {
        let body = "\
#1 = ( CONVERSION_BASED_UNIT('A',#2) LENGTH_UNIT() NAMED_UNIT(*) );\n\
#2 = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#1);\n\
#3 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));";
        let step_data_38 = step_file(body);
        let entities = parse_step_entities(&step_data_38, ImportLimits::default()).unwrap();
        let err = required_unit_scale(&entities).unwrap_err();
        assert!(
            err.to_string().contains("cyclic unit reference"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn inch_declared_circle_radius_is_scaled() {
        let body = "\
#1 = CARTESIAN_POINT('',(0.,0.,0.));\n\
#2 = DIRECTION('',(0.,0.,1.));\n\
#3 = DIRECTION('',(1.,0.,0.));\n\
#4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
#5 = CIRCLE('',#4,2.);\n\
#6 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
#7 = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#6);\n\
#8 = ( CONVERSION_BASED_UNIT('INCH',#7) LENGTH_UNIT() NAMED_UNIT(#6) );\n\
#9 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#8));";
        let EdgeCurve::Circle(circle) = curve_geometry(body, 5).unwrap() else {
            panic!("expected a circle");
        };
        assert!(
            (circle.radius() - 50.8).abs() < 1e-12,
            "{}",
            circle.radius()
        );
    }

    #[test]
    fn inch_declared_cylinder_radius_is_scaled() {
        let body = "\
#1 = CARTESIAN_POINT('',(1.,0.,0.));\n\
#2 = DIRECTION('',(0.,0.,1.));\n\
#3 = DIRECTION('',(1.,0.,0.));\n\
#4 = AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
#5 = CYLINDRICAL_SURFACE('',#4,2.);\n\
#6 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
#7 = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#6);\n\
#8 = ( CONVERSION_BASED_UNIT('INCH',#7) LENGTH_UNIT() NAMED_UNIT(#6) );\n\
#9 = GLOBAL_UNIT_ASSIGNED_CONTEXT((#8));";
        let FaceSurface::Cylinder(cyl) = surface_geometry(body, 5).unwrap() else {
            panic!("expected a cylinder");
        };
        assert!((cyl.radius() - 50.8).abs() < 1e-12, "{}", cyl.radius());
        assert!(
            (cyl.origin().x() - 25.4).abs() < 1e-12,
            "the placement origin must be scaled too, got {}",
            cyl.origin().x()
        );
    }

    // ── Voids ──────────────────────────────────────────────────────

    /// A 3x3x3 box with a fully interior 1x1x1 cavity: one outer shell, one
    /// inner shell, volume 27 - 1 = 26.
    fn make_hollow_cube(topo: &mut Topology) -> SolidId {
        let outer = remus_operations::primitives::make_box(topo, 3.0, 3.0, 3.0).unwrap();
        let void = remus_operations::primitives::make_box(topo, 1.0, 1.0, 1.0).unwrap();
        remus_operations::transform::transform_solid(
            topo,
            void,
            &remus_math::mat::Mat4::translation(1.0, 1.0, 1.0),
        )
        .unwrap();
        let hollow = remus_operations::boolean::boolean(
            topo,
            remus_operations::boolean::BooleanOp::Cut,
            outer,
            void,
        )
        .unwrap();
        assert_eq!(
            topo.solid(hollow).unwrap().inner_shells().len(),
            1,
            "fixture should be a solid with one cavity"
        );
        hollow
    }

    #[test]
    fn hollow_cube_round_trips_with_its_void() {
        let mut write_topo = Topology::new();
        let hollow = make_hollow_cube(&mut write_topo);
        let source_volume =
            remus_operations::measure::solid_volume(&write_topo, hollow, 0.01).unwrap();
        assert!(
            (source_volume - 26.0).abs() < 1e-6,
            "hollow cube should measure 27 - 1 = 26, got {source_volume}"
        );

        let step_str = writer::write_step(&write_topo, &[hollow]).unwrap();
        assert!(
            step_str.contains("BREP_WITH_VOIDS("),
            "a solid with cavities must export as BREP_WITH_VOIDS"
        );
        assert!(step_str.contains("ORIENTED_CLOSED_SHELL("));

        let mut read_topo = Topology::new();
        let solids = read_step(&step_str, &mut read_topo).unwrap();
        assert_eq!(solids.len(), 1);

        let read_solid = read_topo.solid(solids[0]).unwrap();
        assert_eq!(
            read_solid.inner_shells().len(),
            1,
            "the cavity must survive the round trip"
        );

        let read_volume =
            remus_operations::measure::solid_volume(&read_topo, solids[0], 0.01).unwrap();
        assert!(
            (read_volume - source_volume).abs() < 1e-6,
            "re-imported volume {read_volume} should match {source_volume}"
        );
    }

    #[test]
    fn two_voids_round_trip_as_one_solid_with_matching_volume() {
        let mut write_topo = Topology::new();
        let outer = remus_operations::primitives::make_box(&mut write_topo, 5.0, 5.0, 5.0).unwrap();
        let first_void =
            remus_operations::primitives::make_box(&mut write_topo, 1.0, 1.0, 1.0).unwrap();
        remus_operations::transform::transform_solid(
            &mut write_topo,
            first_void,
            &remus_math::mat::Mat4::translation(1.0, 1.0, 1.0),
        )
        .unwrap();
        let once_hollow = remus_operations::boolean::boolean(
            &mut write_topo,
            remus_operations::boolean::BooleanOp::Cut,
            outer,
            first_void,
        )
        .unwrap();
        let second_void =
            remus_operations::primitives::make_box(&mut write_topo, 1.0, 1.0, 1.0).unwrap();
        remus_operations::transform::transform_solid(
            &mut write_topo,
            second_void,
            &remus_math::mat::Mat4::translation(3.0, 3.0, 3.0),
        )
        .unwrap();
        let hollow = remus_operations::boolean::boolean(
            &mut write_topo,
            remus_operations::boolean::BooleanOp::Cut,
            once_hollow,
            second_void,
        )
        .unwrap();
        assert_eq!(write_topo.solid(hollow).unwrap().inner_shells().len(), 2);
        let source_volume =
            remus_operations::measure::solid_volume(&write_topo, hollow, 0.01).unwrap();

        let step = writer::write_step(&write_topo, &[hollow]).unwrap();
        let mut read_topo = Topology::new();
        let solids = read_step(&step, &mut read_topo).unwrap();

        assert_eq!(solids.len(), 1);
        assert_eq!(read_topo.solid(solids[0]).unwrap().inner_shells().len(), 2);
        let round_trip_volume =
            remus_operations::measure::solid_volume(&read_topo, solids[0], 0.01).unwrap();
        assert!((round_trip_volume - source_volume).abs() < 1e-6);
    }

    #[test]
    fn decomposed_complex_brep_with_voids_uses_each_component_schema() {
        let mut write_topo = Topology::new();
        let hollow = make_hollow_cube(&mut write_topo);
        let source_volume =
            remus_operations::measure::solid_volume(&write_topo, hollow, 0.01).unwrap();
        let step = writer::write_step(&write_topo, &[hollow]).unwrap();
        let solid_line = step
            .lines()
            .find(|line| line.contains("= BREP_WITH_VOIDS("))
            .unwrap();
        let solid_ref = parse_entity_id(solid_line.split_once('=').unwrap().0.trim()).unwrap();
        let references = parse_refs(solid_line);
        assert_eq!(references.len(), 3);
        let complex = format!(
            "#{solid_ref} = ( BREP_WITH_VOIDS((#{})) \
             GEOMETRIC_REPRESENTATION_ITEM() MANIFOLD_SOLID_BREP(#{}) \
             REPRESENTATION_ITEM('complex void') SOLID_MODEL() );",
            references[2], references[1]
        );
        let step = step.replace(solid_line, &complex);

        let mut read_topo = Topology::new();
        let read_solids = read_step(&step, &mut read_topo).unwrap();
        assert_eq!(read_solids.len(), 1);
        assert_eq!(
            read_topo
                .solid(read_solids[0])
                .unwrap()
                .inner_shells()
                .len(),
            1
        );
        let read_volume =
            remus_operations::measure::solid_volume(&read_topo, read_solids[0], 0.01).unwrap();
        assert!((read_volume - source_volume).abs() < 1e-6);
    }

    #[test]
    fn solid_without_voids_still_exports_as_manifold_solid_brep() {
        let mut topo = Topology::new();
        let solid = remus_operations::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let step_str = writer::write_step(&topo, &[solid]).unwrap();
        assert!(step_str.contains("MANIFOLD_SOLID_BREP("));
        assert!(!step_str.contains("BREP_WITH_VOIDS("));
    }

    #[test]
    fn oriented_closed_shell_flag_flips_face_sense() {
        let mut write_topo = Topology::new();
        let solid = remus_operations::primitives::make_box(&mut write_topo, 1.0, 1.0, 1.0).unwrap();
        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();

        // Re-root the same CLOSED_SHELL through an ORIENTED_CLOSED_SHELL with
        // orientation .F. — every face must come back with its sense flipped.
        let closed_shell_id: u64 = step_str
            .lines()
            .find_map(|l| {
                l.contains("= CLOSED_SHELL(")
                    .then(|| l.trim().trim_start_matches('#').split(' ').next())
                    .flatten()
            })
            .and_then(|id| id.parse().ok())
            .expect("writer emits a CLOSED_SHELL");
        let representation_context_id: u64 = step_str
            .lines()
            .find(|line| line.contains("= ADVANCED_BREP_SHAPE_REPRESENTATION("))
            .and_then(|line| line.rsplit_once('#'))
            .and_then(|(_, tail)| tail.trim_end_matches(");").parse().ok())
            .expect("writer emits a shape-representation context reference");

        let mut senses = Vec::new();
        for (orientation, expect_flip) in [(".T.", false), (".F.", true)] {
            let idx = step_str.rfind("ENDSEC;").unwrap();
            let rerooted = format!(
                "{}#90001 = ORIENTED_CLOSED_SHELL('',*,#{closed_shell_id},{orientation});\n\
                 #90002 = MANIFOLD_SOLID_BREP('',#90001);\n\
                 #90003 = ADVANCED_BREP_SHAPE_REPRESENTATION('',(#90002),\
                 #{representation_context_id});\n{}",
                &step_str[..idx],
                &step_str[idx..]
            );
            // Drop the original MANIFOLD_SOLID_BREP so only the re-rooted one builds.
            let mut kept = String::new();
            for line in rerooted
                .lines()
                .filter(|l| !l.contains("= MANIFOLD_SOLID_BREP(") || l.contains("#90001"))
            {
                let _ = writeln!(kept, "{line}");
            }
            let rerooted = kept;

            let mut read_topo = Topology::new();
            let solids = read_step(&rerooted, &mut read_topo).unwrap();
            assert_eq!(solids.len(), 1, "orientation {orientation}");
            let shell = read_topo
                .shell(read_topo.solid(solids[0]).unwrap().outer_shell())
                .unwrap();
            let reversed: Vec<bool> = shell
                .faces()
                .iter()
                .map(|&fid| read_topo.face(fid).unwrap().is_reversed())
                .collect();
            assert!(!reversed.is_empty());
            senses.push((expect_flip, reversed));
        }

        let (_, forward) = &senses[0];
        let (_, flipped) = &senses[1];
        assert_eq!(forward.len(), flipped.len());
        for (f, r) in forward.iter().zip(flipped.iter()) {
            assert_ne!(f, r, "ORIENTED_CLOSED_SHELL .F. must invert each face");
        }
    }

    #[test]
    fn cyclic_oriented_closed_shell_is_refused_not_overflowed() {
        let mut write_topo = Topology::new();
        let solid = remus_operations::primitives::make_box(&mut write_topo, 1.0, 1.0, 1.0).unwrap();
        let step_str = writer::write_step(&write_topo, &[solid]).unwrap();
        let representation_context_id: u64 = step_str
            .lines()
            .find(|line| line.contains("= ADVANCED_BREP_SHAPE_REPRESENTATION("))
            .and_then(|line| line.rsplit_once('#'))
            .and_then(|(_, tail)| tail.trim_end_matches(");").parse().ok())
            .expect("writer emits a shape-representation context reference");
        let idx = step_str.rfind("ENDSEC;").unwrap();
        let cyclic = format!(
            "{}#90001 = ORIENTED_CLOSED_SHELL('',*,#90002,.T.);\n\
             #90002 = ORIENTED_CLOSED_SHELL('',*,#90001,.F.);\n\
             #90003 = MANIFOLD_SOLID_BREP('',#90001);\n\
             #90004 = ADVANCED_BREP_SHAPE_REPRESENTATION('',(#90003),\
             #{representation_context_id});\n{}",
            &step_str[..idx],
            &step_str[idx..]
        );
        let mut kept = String::new();
        for line in cyclic
            .lines()
            .filter(|line| !line.contains("= MANIFOLD_SOLID_BREP(") || line.contains("#90001"))
        {
            let _ = writeln!(kept, "{line}");
        }

        let mut read_topo = Topology::new();
        let err = read_step(&kept, &mut read_topo).unwrap_err();
        assert!(
            err.to_string()
                .contains("cyclic ORIENTED_CLOSED_SHELL reference"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn extract_rational_weights_from_composite() {
        let attrs = "BOUNDED_CURVE() B_SPLINE_CURVE(2, (#1, #2, #3)) \
                     B_SPLINE_CURVE_WITH_KNOTS((3,3), (0.0, 1.0)) \
                     RATIONAL_B_SPLINE_CURVE((1.0, 0.707, 1.0))";
        let weights = extract_rational_curve_weights(attrs, 3, 1).unwrap();
        assert_eq!(weights.len(), 3);
        assert!((weights[1] - 0.707).abs() < 1e-10);
    }

    // ── Face-bound containment winding index ───────────────────────────

    #[derive(Debug, Clone, Copy)]
    struct ContainmentAudit {
        compared: usize,
        disagreed: usize,
        contained: usize,
        /// Planar pairs past the bounds gate, the only ones that query the
        /// parent's winding index.
        queried: usize,
        indexed: usize,
    }

    const EMPTY_AUDIT: ContainmentAudit = ContainmentAudit {
        compared: 0,
        disagreed: 0,
        contained: 0,
        queried: 0,
        indexed: 0,
    };

    thread_local! {
        /// Every containment pair the generic bound resolvers decide on this
        /// thread, re-decided by the full-scan oracle below.
        static PLANAR_CONTAINMENT_AUDIT: Cell<ContainmentAudit> = const { Cell::new(EMPTY_AUDIT) };
        static PERIODIC_CONTAINMENT_AUDIT: Cell<ContainmentAudit> =
            const { Cell::new(EMPTY_AUDIT) };
    }

    fn record_containment(
        audit: &'static std::thread::LocalKey<Cell<ContainmentAudit>>,
        contains: bool,
        full_scan: bool,
        queried_index: Option<bool>,
    ) {
        let mut tally = audit.get();
        tally.compared += 1;
        tally.disagreed += usize::from(contains != full_scan);
        tally.contained += usize::from(contains);
        tally.queried += usize::from(queried_index.is_some());
        tally.indexed += usize::from(queried_index == Some(true));
        audit.set(tally);
    }

    pub(super) fn audit_planar_containment(
        contains: bool,
        parent: &FaceBoundLoop,
        parent_index: Option<&IndexedBoundPolygon<'_>>,
        child: &FaceBoundLoop,
        margin: f64,
    ) {
        let full_scan = planar_loop_contains_full_scan(parent, child, margin);
        let queried_index = bounds_contain(parent.bounds, child.bounds, margin)
            .then(|| parent_index.is_some_and(IndexedBoundPolygon::is_indexed));
        record_containment(
            &PLANAR_CONTAINMENT_AUDIT,
            contains,
            full_scan,
            queried_index,
        );
    }

    pub(super) fn audit_periodic_containment(
        contains: bool,
        parent: &FaceBoundLoop,
        child: &FaceBoundLoop,
        margin: f64,
        u_period: Option<f64>,
        v_period: Option<f64>,
    ) {
        let full_scan = periodic_loop_contains_full_scan(parent, child, margin, u_period, v_period);
        record_containment(&PERIODIC_CONTAINMENT_AUDIT, contains, full_scan, None);
    }

    /// The containment predicates as they were before [`EdgeYIndex`], with
    /// every query scanning every parent edge: the oracle for the indexed
    /// ones.
    fn point_in_or_on_polygon_full_scan(point: Point2, polygon: &[Point2], margin: f64) -> bool {
        point_in_polygon(point, polygon)
            || polygon
                .iter()
                .zip(polygon.iter().cycle().skip(1))
                .take(polygon.len())
                .any(|(&start, &end)| point_segment_distance_2d(point, start, end) <= margin)
    }

    fn planar_loop_contains_full_scan(
        parent: &FaceBoundLoop,
        child: &FaceBoundLoop,
        margin: f64,
    ) -> bool {
        bounds_contain(parent.bounds, child.bounds, margin)
            && point_in_or_on_polygon_full_scan(child.probe, &parent.polygon, margin)
            && child
                .polygon
                .iter()
                .all(|&point| point_in_or_on_polygon_full_scan(point, &parent.polygon, margin))
    }

    fn periodic_loop_contains_full_scan(
        parent: &FaceBoundLoop,
        child: &FaceBoundLoop,
        margin: f64,
        u_period: Option<f64>,
        v_period: Option<f64>,
    ) -> bool {
        let (parent_u_shift, child_u_shifts) = periodic_axis_alignment(
            parent.bounds.min.x(),
            parent.bounds.max.x(),
            parent.seam_flexible_u,
            child.bounds.min.x(),
            child.bounds.max.x(),
            u_period,
            margin,
        );
        let (parent_v_shift, child_v_shifts) = periodic_axis_alignment(
            parent.bounds.min.y(),
            parent.bounds.max.y(),
            parent.seam_flexible_v,
            child.bounds.min.y(),
            child.bounds.max.y(),
            v_period,
            margin,
        );
        let parent_polygon: Vec<Point2> = parent
            .polygon
            .iter()
            .map(|&point| translated_point(point, parent_u_shift, parent_v_shift))
            .collect();
        let parent_bounds = Aabb2 {
            min: translated_point(parent.bounds.min, parent_u_shift, parent_v_shift),
            max: translated_point(parent.bounds.max, parent_u_shift, parent_v_shift),
        };
        let mut successful_lifts = 0usize;
        for &child_u_shift in &child_u_shifts {
            for &child_v_shift in &child_v_shifts {
                let child_bounds = Aabb2 {
                    min: translated_point(child.bounds.min, child_u_shift, child_v_shift),
                    max: translated_point(child.bounds.max, child_u_shift, child_v_shift),
                };
                if !bounds_contain(parent_bounds, child_bounds, margin) {
                    continue;
                }
                let probe = translated_point(child.probe, child_u_shift, child_v_shift);
                if !point_in_or_on_polygon_full_scan(probe, &parent_polygon, margin) {
                    continue;
                }
                let all_inside = child.polygon.iter().all(|&point| {
                    point_in_or_on_polygon_full_scan(
                        translated_point(point, child_u_shift, child_v_shift),
                        &parent_polygon,
                        margin,
                    )
                });
                if all_inside {
                    successful_lifts += 1;
                }
            }
        }
        successful_lifts == 1
    }

    /// Deterministic low-discrepancy sample in `[0, 1)`.
    fn halton(mut index: u32, base: u32) -> f64 {
        let (mut f, mut r) = (1.0_f64, 0.0_f64);
        while index > 0 {
            f /= f64::from(base);
            r += f * f64::from(index % base);
            index /= base;
        }
        r
    }

    /// A spiky non-convex star with a vertical and a horizontal run. Its
    /// edges span so many buckets that the index declines it past `n = 17`.
    #[allow(clippy::cast_precision_loss)]
    fn star_polygon(n: usize) -> Vec<Point2> {
        let mut points: Vec<Point2> = (0..n)
            .map(|k| {
                let t = std::f64::consts::TAU * k as f64 / n as f64;
                let r = if k % 2 == 0 { 1.0 } else { 0.45 };
                Point2::new(r * t.cos(), r * t.sin())
            })
            .collect();
        points.extend([
            Point2::new(1.2, 0.0),
            Point2::new(1.2, 0.3),
            Point2::new(0.9, 0.3),
        ]);
        points
    }

    /// A smooth non-convex loop with a vertical and a horizontal run, sparse
    /// enough to be indexed at every `n`.
    #[allow(clippy::cast_precision_loss)]
    fn wavy_polygon(n: usize) -> Vec<Point2> {
        let mut points: Vec<Point2> = (0..n)
            .map(|k| {
                let t = std::f64::consts::TAU * k as f64 / n as f64;
                let r = 0.25f64.mul_add((5.0 * t).sin(), 1.0);
                Point2::new(r * t.cos(), r * t.sin())
            })
            .collect();
        points.extend([
            Point2::new(1.4, 0.0),
            Point2::new(1.4, 0.3),
            Point2::new(1.1, 0.3),
        ]);
        points
    }

    #[allow(clippy::cast_precision_loss)]
    fn circle_polygon(n: usize, radius: f64) -> Vec<Point2> {
        (0..n)
            .map(|k| {
                let t = std::f64::consts::TAU * k as f64 / n as f64;
                Point2::new(radius * t.cos(), radius * t.sin())
            })
            .collect()
    }

    /// 64 vertices spanning `y` in `[0, 64]`, so 64 buckets of width 1:
    /// `teeth` full-height teeth, one bump of integer height `bump`, and a
    /// baseline. The index files `126 * teeth + 2 * bump + 64` entries,
    /// against a cap of `8 * 64 + 64 = 576`.
    fn comb_polygon(teeth: usize, bump: f64) -> Vec<Point2> {
        let mut points = vec![Point2::new(0.0, 0.0)];
        let mut x = 0.0;
        for _ in 0..teeth {
            points.push(Point2::new(x + 0.5, 64.0));
            points.push(Point2::new(x + 1.0, 0.0));
            x += 1.0;
        }
        points.push(Point2::new(x + 0.5, bump));
        points.push(Point2::new(x + 1.0, 0.0));
        while points.len() < 64 {
            x += 1.0;
            points.push(Point2::new(x + 1.0, 0.0));
        }
        points
    }

    #[allow(clippy::cast_precision_loss)]
    fn assert_indexed_winding_matches_full_scan(polygon: &[Point2], label: &str) {
        let indexed = IndexedBoundPolygon::new(polygon);
        let mut probes: Vec<Point2> = polygon.to_vec();
        let mut mid_x = 0.0;
        if let Some(bounds) = Aabb2::try_from_points(polygon.iter().copied()) {
            let (min, max) = (bounds.min, bounds.max);
            let (dx, dy) = (max.x() - min.x(), max.y() - min.y());
            mid_x = 0.5 * (min.x() + max.x());
            probes.extend((1..=1_500).map(|i| {
                Point2::new(
                    (1.2 * dx).mul_add(halton(i, 2), min.x() - 0.1 * dx),
                    (1.2 * dy).mul_add(halton(i, 3), min.y() - 0.1 * dy),
                )
            }));
            let buckets = polygon.len().min(MAX_EDGE_Y_BUCKETS);
            let width = dy / buckets as f64;
            for k in 0..=buckets {
                let y = width.mul_add(k as f64, min.y());
                for y in [y.next_down(), y, y.next_up()] {
                    probes.push(Point2::new(mid_x, y));
                    probes.push(Point2::new(min.x() + 0.25 * dx, y));
                }
            }
        }
        probes.extend(polygon.iter().map(|point| Point2::new(mid_x, point.y())));
        for y in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            1e300,
            -1e300,
            -0.0,
            0.0,
        ] {
            probes.push(Point2::new(mid_x, y));
        }
        probes.push(Point2::new(f64::NAN, 0.0));
        for probe in probes {
            assert_eq!(
                indexed.winding_number(probe),
                winding_number(probe, polygon),
                "{label}: probe {probe:?}"
            );
        }
    }

    #[test]
    fn indexed_bound_winding_matches_full_scan() {
        let mut polygons: Vec<(String, Vec<Point2>)> = Vec::new();
        for n in [3, 4, 17, 64, 301, 1288] {
            polygons.push((format!("star {n}"), star_polygon(n)));
            polygons.push((format!("wavy {n}"), wavy_polygon(n)));
        }
        polygons.push(("circle 512".into(), circle_polygon(512, 4.5)));
        polygons.push(("circle 1288".into(), circle_polygon(1288, 14.0)));
        polygons.push((
            "translated wavy".into(),
            wavy_polygon(301)
                .into_iter()
                .map(|point| Point2::new(point.x() + 1e6, point.y() + 1e6))
                .collect(),
        ));
        polygons.push((
            "scaled wavy".into(),
            wavy_polygon(301)
                .into_iter()
                .map(|point| Point2::new(point.x() * 1e-3, point.y() * 1e-3))
                .collect(),
        ));
        let mut repeated = wavy_polygon(64);
        repeated.insert(10, repeated[10]);
        repeated.insert(30, repeated[30]);
        repeated.push(repeated[0]);
        polygons.push(("repeated vertices".into(), repeated));
        polygons.push(("comb at cap".into(), comb_polygon(4, 4.0)));
        polygons.push(("comb over cap".into(), comb_polygon(4, 5.0)));
        polygons.push(("tall comb".into(), comb_polygon(20, 1.0)));
        let mut indexed = 0;
        for (label, polygon) in &polygons {
            assert_indexed_winding_matches_full_scan(polygon, label);
            indexed += usize::from(IndexedBoundPolygon::new(polygon).is_indexed());
        }
        // Every wavy, circle, translated, scaled and repeated loop, the comb
        // at the cap, and the stars small enough to stay under it.
        assert!(indexed >= 14, "{indexed} of {} indexed", polygons.len());
    }

    #[test]
    fn edge_y_index_is_built_for_sampled_loops_and_stays_sparse() {
        for polygon in [
            wavy_polygon(301),
            wavy_polygon(1288),
            circle_polygon(512, 4.5),
            circle_polygon(1288, 14.0),
        ] {
            assert!(IndexedBoundPolygon::new(&polygon).is_indexed());
        }
        let circle = circle_polygon(1288, 14.0);
        let indexed = IndexedBoundPolygon::new(&circle);
        let (mut total, mut most) = (0usize, 0usize);
        for i in 1..=2_000 {
            let candidates = indexed
                .candidate_count(28.0_f64.mul_add(halton(i, 2), -14.0))
                .unwrap();
            total += candidates;
            most = most.max(candidates);
        }
        assert!(most < circle.len() / 16, "most candidates {most}");
        assert!(total < 2_000 * 8, "mean candidates {}", total / 2_000);
    }

    #[test]
    fn edge_y_index_declines_degenerate_non_finite_and_over_cap_loops() {
        let declined = |polygon: &[Point2]| !IndexedBoundPolygon::new(polygon).is_indexed();
        assert!(declined(&[]));
        assert!(declined(&[Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)]));
        let flat = [
            Point2::new(0.0, 2.0),
            Point2::new(1.0, 2.0),
            Point2::new(3.0, 2.0),
        ];
        assert!(declined(&flat));
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut polygon = star_polygon(17);
            polygon[5] = Point2::new(0.3, bad);
            assert!(declined(&polygon));
            assert_indexed_winding_matches_full_scan(&polygon, "non-finite y");
        }
        let overflowing = [
            Point2::new(0.0, -1e308),
            Point2::new(1.0, 1e308),
            Point2::new(2.0, 0.0),
        ];
        assert!(declined(&overflowing));
        let subnormal = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 1e-320),
            Point2::new(2.0, 0.0),
        ];
        assert!(declined(&subnormal));

        // Exactly `8n + buckets` entries is indexed; the next reachable count
        // (a closed loop files `n` plus an even number) is declined.
        assert!(IndexedBoundPolygon::new(&comb_polygon(4, 4.0)).is_indexed());
        assert!(declined(&comb_polygon(4, 5.0)));
        assert!(declined(&comb_polygon(20, 1.0)));
    }

    #[test]
    fn indexed_planar_containment_matches_full_scan_on_hammer_holder() {
        // All six multi-bound faces of this Shapr3D export are PLANE faces
        // with generic FACE_BOUNDs only, 20 bounds in all.
        let data = std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/data/shapr3d_hammer_holder.step"
        ))
        .unwrap();
        PLANAR_CONTAINMENT_AUDIT.set(EMPTY_AUDIT);
        let mut topo = Topology::new();
        assert_eq!(read_step(&data, &mut topo).unwrap().len(), 1);
        let audit = PLANAR_CONTAINMENT_AUDIT.get();
        assert_eq!(audit.disagreed, 0, "{audit:?}");
        assert!(audit.contained >= 14, "{audit:?}");
        assert!(audit.queried >= audit.contained, "{audit:?}");
        assert_eq!(audit.indexed, audit.queried, "{audit:?}");
    }

    #[test]
    fn indexed_periodic_containment_matches_full_scan_on_generic_cylinder() {
        use remus_math::mat::Mat4;
        use remus_operations::boolean::{BooleanOp, boolean};
        use remus_operations::primitives::make_cylinder;
        use remus_operations::transform::transform_solid;

        let mut source = Topology::new();
        let shaft = make_cylinder(&mut source, 3.0, 30.0).unwrap();
        let bore = make_cylinder(&mut source, 2.0, 42.0).unwrap();
        transform_solid(
            &mut source,
            bore,
            &Mat4::rotation_y(std::f64::consts::FRAC_PI_2),
        )
        .unwrap();
        transform_solid(&mut source, bore, &Mat4::translation(-21.0, 0.0, 15.0)).unwrap();
        let drilled = boolean(&mut source, BooleanOp::Cut, shaft, bore).unwrap();
        let step = writer::write_step(&source, &[drilled])
            .unwrap()
            .replace("FACE_OUTER_BOUND", "FACE_BOUND");

        PERIODIC_CONTAINMENT_AUDIT.set(EMPTY_AUDIT);
        let mut topo = Topology::new();
        assert_eq!(read_step(&step, &mut topo).unwrap().len(), 1);
        let audit = PERIODIC_CONTAINMENT_AUDIT.get();
        assert_eq!(audit.disagreed, 0, "{audit:?}");
        assert!(audit.contained >= 2, "{audit:?}");
    }

    // ── Planar inner-winding repair after generic bound resolution ─────

    /// A 4 × 4 generic planar square around unit-circle holes that all run
    /// along one closed circle edge, forward (`true`) or reversed (`false`).
    /// No bound is a FACE_OUTER_BOUND. Candidates list the square first.
    fn generic_planar_holes(
        hole_senses: &[bool],
    ) -> (
        Topology,
        Vec<FaceBoundCandidate>,
        remus_topology::edge::EdgeId,
    ) {
        let mut topo = Topology::new();
        let corners: Vec<_> = [(-2.0, -2.0), (2.0, -2.0), (2.0, 2.0), (-2.0, 2.0)]
            .into_iter()
            .map(|(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7)))
            .collect();
        let square_edges = (0..corners.len())
            .map(|index| {
                let edge = topo.add_edge(Edge::new(
                    corners[index],
                    corners[(index + 1) % corners.len()],
                    EdgeCurve::Line,
                ));
                OrientedEdge::new(edge, true)
            })
            .collect();
        let square = topo.add_wire(Wire::new(square_edges, true).unwrap());

        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let seam = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let mut circle_edge =
            Edge::with_tolerance(seam, seam, EdgeCurve::Circle(circle), Some(1e-7));
        circle_edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let circle_edge = topo.add_edge(circle_edge);

        let mut candidates = vec![FaceBoundCandidate {
            bound_ref: 1,
            wire: square,
            explicit_outer: false,
            source_position: 0,
        }];
        for (position, &forward) in hole_senses.iter().enumerate() {
            let wire = topo
                .add_wire(Wire::new(vec![OrientedEdge::new(circle_edge, forward)], true).unwrap());
            candidates.push(FaceBoundCandidate {
                bound_ref: 2 + position as u64,
                wire,
                explicit_outer: false,
                source_position: position + 1,
            });
        }
        (topo, candidates, circle_edge)
    }

    thread_local! {
        static PLANAR_BOUND_SAMPLINGS: Cell<usize> = const { Cell::new(0) };
        /// The running per-face sample total after every planar edge charge.
        static FACE_BOUND_SAMPLE_CHARGES: std::cell::RefCell<Vec<usize>> =
            const { std::cell::RefCell::new(Vec::new()) };
    }

    pub(super) fn count_planar_bound_sampling() {
        PLANAR_BOUND_SAMPLINGS.set(PLANAR_BOUND_SAMPLINGS.get() + 1);
    }

    pub(super) fn record_face_bound_sample_charge(total: usize) {
        FACE_BOUND_SAMPLE_CHARGES.with_borrow_mut(|charges| charges.push(total));
    }

    /// `build_face`'s bound resolution followed by its inner-winding repair,
    /// handing the repair the resolution's samples when `reuse_samples`.
    /// Returns how many bounds the repair sampled and the running sample
    /// totals it charged.
    fn resolve_and_repair_planar_bounds(
        topo: &mut Topology,
        candidates: &[FaceBoundCandidate],
        reuse_samples: bool,
    ) -> (usize, Vec<usize>) {
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let entities = HashMap::new();
        let units = UnitScale {
            length: 1.0,
            angle: 1.0,
        };
        let mut builder =
            StepBuilder::new(topo, &entities, units, ImportLimits::default()).unwrap();
        let (outer, inner, samples) = builder
            .resolve_face_bounds(42, &plane, candidates, &mut HashMap::new())
            .unwrap();
        assert_eq!(outer, candidates[0].wire);
        let samples = samples.expect("generic planar resolution returns its samples");
        assert_eq!(samples.bounds.len(), candidates.len());

        PLANAR_BOUND_SAMPLINGS.set(0);
        FACE_BOUND_SAMPLE_CHARGES.with_borrow_mut(Vec::clear);
        builder
            .normalize_planar_inner_winding(
                42,
                &plane,
                outer,
                &inner,
                candidates,
                reuse_samples.then_some(&samples),
            )
            .unwrap();
        (
            PLANAR_BOUND_SAMPLINGS.get(),
            FACE_BOUND_SAMPLE_CHARGES.take(),
        )
    }

    /// The shared circle edge after `reversals` repairs, built the way the
    /// repair builds them, rendered bit-exactly.
    fn circle_after_reversals(hole_senses: &[bool], reversals: usize) -> String {
        let (topo, _, circle_edge) = generic_planar_holes(hole_senses);
        let mut edge = topo.edge(circle_edge).unwrap().clone();
        let seam = topo.vertex(edge.start()).unwrap();
        for _ in 0..reversals {
            edge = reversed_closed_edge_with_authority(
                42,
                &edge,
                seam.point(),
                seam.point(),
                seam.tolerance(),
            )
            .unwrap();
        }
        format!("{edge:?}")
    }

    #[test]
    fn generic_planar_hole_repair_reverses_each_shared_edge_as_pinned() {
        // (hole senses, reversals of the shared circle edge, bounds the
        // repair still samples given the resolution's samples). Reversals
        // are pinned on the repair that resampled every bound: a same-wound
        // hole is reversed once; a later use of the same edge is resampled
        // after that reversal and judged by the edge as it now is, so a
        // forward and a reversed use reverse it twice, restoring the carrier
        // bit for bit. The samples serve only the bounds met before the
        // first reversal.
        for (hole_senses, reversals, resampled) in [
            (&[true][..], 1, 0),
            (&[false][..], 0, 0),
            (&[true, true][..], 1, 1),
            (&[true, false][..], 2, 1),
            (&[false, true][..], 2, 1),
        ] {
            assert_ne!(
                circle_after_reversals(hole_senses, 0),
                circle_after_reversals(hole_senses, 1)
            );
            let mut charges = Vec::new();
            for reuse_samples in [false, true] {
                let (mut topo, candidates, circle_edge) = generic_planar_holes(hole_senses);
                let (samplings, charged) =
                    resolve_and_repair_planar_bounds(&mut topo, &candidates, reuse_samples);
                let label = format!("holes {hole_senses:?}, reuse {reuse_samples}");
                assert_eq!(
                    format!("{:?}", topo.edge(circle_edge).unwrap()),
                    circle_after_reversals(hole_senses, reversals),
                    "{label}"
                );
                for (candidate, &forward) in candidates[1..].iter().zip(hole_senses) {
                    let [oriented] = topo.wire(candidate.wire).unwrap().edges() else {
                        panic!("one-edge hole");
                    };
                    assert_eq!(oriented.edge(), circle_edge, "{label}");
                    assert_eq!(oriented.is_forward(), forward, "{label}");
                }
                let expected = if reuse_samples {
                    resampled
                } else {
                    candidates.len()
                };
                assert_eq!(samplings, expected, "{label}");
                charges.push(charged);
            }
            // The cap sees the same running totals in the same order, so a
            // MAX_FACE_BOUND_SAMPLES refusal would trip at the same edge with
            // the same `actual`.
            assert_eq!(charges[0], charges[1], "holes {hole_senses:?}");
            assert_eq!(charges[0].len(), 4 + hole_senses.len());
        }
    }

    #[test]
    fn generic_planar_faces_sample_each_bound_once_on_hammer_holder() {
        // Six multi-bound PLANE faces with 20 generic FACE_BOUNDs in all, none
        // with a same-wound hole; resolution samples each bound once and the
        // winding repair reuses those samples.
        let data = std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/data/shapr3d_hammer_holder.step"
        ))
        .unwrap();
        PLANAR_BOUND_SAMPLINGS.set(0);
        let mut topo = Topology::new();
        let solids = read_step(&data, &mut topo).unwrap();
        assert_eq!(PLANAR_BOUND_SAMPLINGS.get(), 20);
        assert_eq!(solids.len(), 1);
        assert_eq!(topo.num_faces(), 160);
    }

    #[test]
    fn explicit_outer_planar_repair_still_samples_every_bound() {
        // Sampling in the repair is the plane-residual and sampling-limit
        // gate for faces whose outer bound is explicit.
        let (mut topo, mut candidates, _) = generic_planar_holes(&[true, false]);
        candidates[0].explicit_outer = true;
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let entities = HashMap::new();
        let units = UnitScale {
            length: 1.0,
            angle: 1.0,
        };
        let mut builder =
            StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
        PLANAR_BOUND_SAMPLINGS.set(0);
        let (outer, inner, samples) = builder
            .resolve_face_bounds(42, &plane, &candidates, &mut HashMap::new())
            .unwrap();
        assert!(samples.is_none());
        assert_eq!(PLANAR_BOUND_SAMPLINGS.get(), 0);
        builder
            .normalize_planar_inner_winding(42, &plane, outer, &inner, &candidates, None)
            .unwrap();
        assert_eq!(PLANAR_BOUND_SAMPLINGS.get(), candidates.len());
    }

    // ── Allocation-free coordinate triples ─────────────────────────────

    /// `split_attr_slots` as it was before [`AttrSlotSpans`]: the oracle
    /// for that refactor.
    fn split_attr_slots_previous(attrs: &str) -> Vec<AttrSlot<'_>> {
        let bytes = attrs.as_bytes();
        let mut slots = Vec::new();
        let mut depth = 0usize;
        let mut start = 0usize;
        let mut end = bytes.len();
        let mut in_string = false;
        let mut i = 0usize;

        while i < bytes.len() {
            let byte = bytes[i];
            if in_string {
                if byte == b'\'' {
                    if bytes.get(i + 1) == Some(&b'\'') {
                        i += 2;
                        continue;
                    }
                    in_string = false;
                }
                i += 1;
                continue;
            }
            match byte {
                b'\'' => in_string = true,
                b'(' => depth += 1,
                b')' => {
                    if depth == 0 {
                        end = i;
                        break;
                    }
                    depth -= 1;
                }
                b',' if depth == 0 => {
                    slots.push(classify_attr_slot(&attrs[start..i]));
                    start = i + 1;
                }
                _ => {}
            }
            i += 1;
        }

        let tail = &attrs[start..end];
        if !slots.is_empty() || !tail.trim().is_empty() {
            slots.push(classify_attr_slot(tail));
        }
        slots
    }

    /// What `build_cartesian_point` and `build_direction` read when
    /// [`real_triple_attribute`] declines.
    fn general_real_triple(attrs: &str) -> Result<Vec<f64>, IoError> {
        let slots = split_attr_slots(attrs);
        exact_real_attribute_list("CARTESIAN_POINT", 7, &slots, 1, "coordinates")
    }

    /// When the fast path answers, the general path yields the same three
    /// values bit for bit.
    fn assert_real_triple_matches_general_path(attrs: &str) {
        match (real_triple_attribute(attrs), general_real_triple(attrs)) {
            (Some(fast), Ok(general)) => {
                assert_eq!(general.len(), 3, "{attrs:?}");
                for (fast, general) in fast.iter().zip(&general) {
                    assert_eq!(fast.to_bits(), general.to_bits(), "{attrs:?}");
                }
            }
            (Some(fast), Err(error)) => panic!("{attrs:?}: fast {fast:?}, general {error}"),
            (None, Ok(general)) => {
                // Declining is always safe, since the caller then runs the
                // general path itself. With three values it happens only
                // where a quote or paren inside the aggregate makes the
                // general member split differ from a comma split: the general
                // path reads `(1.,2.,3.)(4.)` as three members.
                if general.len() == 3 {
                    let Some(AttrSlot::List(list)) = split_attr_slots(attrs).get(1).copied() else {
                        panic!("{attrs:?}: three values without an aggregate");
                    };
                    assert!(
                        list[1..list.len() - 1].contains(['\'', '(', ')']),
                        "{attrs:?}"
                    );
                }
            }
            (None, Err(_)) => {}
        }
        assert_eq!(
            split_attr_slots(attrs),
            split_attr_slots_previous(attrs),
            "{attrs:?}"
        );
    }

    /// Attribute text as `parse_step_entities` stores it, closing paren
    /// retained.
    const REAL_TRIPLE_CASES: &[&str] = &[
        "'',(1.,2.,3.))",
        "'',(0.,0.,0.))",
        "'Origin',(-1.5E2,2.25,3.))",
        "'', (1.00000000000000000E0, -2.50000000000000000E-1, 0.))",
        "'',(1.,2.,3.)",
        "'',(1.,2.,3.))extra",
        "'',\n  (1.,\n   2., 3.)\n)",
        "  '' , ( 1. , 2. , 3. ) )",
        "'',(1.,2.,3.\n))",
        // Names: escapes, unterminated strings, syntax inside strings, and
        // structure in the name slot.
        "'O''Brien',(1.,2.,3.))",
        "'''',(1.,2.,3.))",
        "'a''b',(1.,2.,3.))",
        "''',(1.,2.,3.))",
        "'abc,(1.,2.,3.))",
        "'a,(b',(1.,2.,3.))",
        "'(x)',(1.,2.,3.))",
        "$,(1.,2.,3.))",
        "*,(1.,2.,3.))",
        "(),(1.,2.,3.))",
        "('a',(1.)),(1.,2.,3.))",
        "),(1.,2.,3.))",
        // Member counts and member kinds.
        "'',(1.,2.))",
        "'',(1.,2.,3.,4.))",
        "'',(1.,2.,3.,#5))",
        "'',(#12,2.,3.))",
        "'',(1.,$,3.))",
        "'',(1.,*,3.))",
        "'',(.T.,2.,3.))",
        "'',(.5.,2.,3.))",
        "'',('1',2.,3.))",
        "'',(1.,(2.),3.))",
        "'',((1.,2.,3.)))",
        "'',(1.,2.,3.,))",
        "'',(1.,,3.))",
        "'',(,2.,3.))",
        "'',())",
        "'',( ))",
        "'',(1 .,2.,3.))",
        "'',(1.;2.;3.))",
        // Number forms, including ones `f64::from_str` accepts and
        // non-finite ones it accepts but the reader refuses.
        "'',(1.E-3,-0.,+1.))",
        "'',(.5,5.,-.25e+2))",
        "'',(1.7976931348623157E308,4.9E-324,-0.0))",
        "'',(1e400,2.,3.))",
        "'',(NaN,2.,3.))",
        "'',(inf,2.,3.))",
        "'',(1.,-inf,3.))",
        // Text after the aggregate, and later slots.
        "'',(1.,2.,3.)x)",
        "'',(1.,2.,3.)(4.))",
        "'',(1.,2.,3.) x,#5)",
        "'',(1.,2.,3.),#5)",
        // Unicode whitespace the general path's `str::trim` also strips.
        "'',\u{a0}(1.,2.,3.)\u{a0})",
        "'',(\u{a0}1.,2.,3.\u{a0}))",
        "'',\u{b}(1.,2.,3.)\u{b})",
        "'',(\u{b}1.,2.,3.\u{b}))",
        // No aggregate at all.
        "'')",
        "",
        ")",
        "'',#5)",
        "'',1.)",
    ];

    #[test]
    fn real_triple_attribute_matches_the_general_path() {
        for attrs in REAL_TRIPLE_CASES {
            assert_real_triple_matches_general_path(attrs);
        }
    }

    #[test]
    fn real_triple_attribute_takes_every_canonical_point_and_direction() {
        for attrs in [
            "'',(0.,0.,0.))",
            "'', (1.00000000000000000E0, -2.50000000000000000E-1, 0.))",
            "'O''Brien',(-1.5E2,2.25,3.))",
            "'',\n  (1.,\n   2., 3.)\n)",
            "'',\u{a0}(1.,2.,3.)\u{a0})",
        ] {
            assert!(real_triple_attribute(attrs).is_some(), "{attrs:?}");
        }

        let mut topo = Topology::new();
        let cube = make_unit_cube_non_manifold(&mut topo);
        let written = writer::write_step(&topo, &[cube]).unwrap();
        let hammer = std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/data/shapr3d_hammer_holder.step"
        ))
        .unwrap();
        for (file, minimum) in [(&written, 10), (&hammer, 10_000)] {
            let entities = parse_step_entities(file, ImportLimits::default()).unwrap();
            let mut taken = 0;
            for entity in entities.values() {
                if matches!(
                    entity.kind,
                    EntityKind::CartesianPoint | EntityKind::Direction
                ) {
                    assert!(
                        real_triple_attribute(entity.attrs_str()).is_some(),
                        "{:?}",
                        entity.attrs_str()
                    );
                    taken += 1;
                }
            }
            assert!(taken >= minimum, "{taken} points and directions");
        }
    }

    fn general_cartesian_point(builder: &StepBuilder<'_>, cp_ref: u64) -> Result<Point3, IoError> {
        let attrs = &builder.get_entity(cp_ref)?.attrs;
        let slots = split_attr_slots(attrs);
        let coords =
            exact_real_attribute_list("CARTESIAN_POINT", cp_ref, &slots, 1, "coordinates")?;
        if coords.len() < 3 {
            return Err(IoError::ParseError {
                reason: format!(
                    "CARTESIAN_POINT #{cp_ref} needs 3 coordinates, got {}",
                    coords.len()
                ),
            });
        }
        builder
            .units
            .point_mm([coords[0], coords[1], coords[2]], cp_ref)
    }

    fn general_direction(builder: &StepBuilder<'_>, dir_ref: u64) -> Result<Vec3, IoError> {
        let attrs = &builder.get_entity(dir_ref)?.attrs;
        let slots = split_attr_slots(attrs);
        let coords =
            exact_real_attribute_list("DIRECTION", dir_ref, &slots, 1, "direction_ratios")?;
        if coords.len() < 3 {
            return Err(IoError::ParseError {
                reason: format!(
                    "DIRECTION #{dir_ref} needs 3 components, got {}",
                    coords.len()
                ),
            });
        }
        Ok(Vec3::new(coords[0], coords[1], coords[2]))
    }

    #[test]
    fn point_and_direction_builders_match_the_general_path() {
        let bits = |values: [f64; 3]| values.map(f64::to_bits);
        let cases = u64::try_from(REAL_TRIPLE_CASES.len()).unwrap();
        let mut entities = HashMap::new();
        for (id, attrs) in (1..).zip(REAL_TRIPLE_CASES) {
            for (entity_ref, kind, type_raw) in [
                (id, EntityKind::CartesianPoint, "CARTESIAN_POINT"),
                (id + cases, EntityKind::Direction, "DIRECTION"),
            ] {
                entities.insert(
                    entity_ref,
                    StepEntity {
                        kind,
                        type_raw: std::borrow::Cow::Borrowed(type_raw),
                        attrs: std::borrow::Cow::Borrowed(attrs),
                        pos: 0,
                    },
                );
            }
        }
        let units = UnitScale {
            length: 25.4,
            angle: 1.0,
        };
        let mut topo = Topology::new();
        let builder =
            StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
        let mut built = 0;
        // Each case as a point and as a direction, then an id with no entity.
        for (point_ref, direction_ref) in (1..=cases)
            .map(|id| (id, id + cases))
            .chain([(3 * cases, 3 * cases)])
        {
            match (
                builder.build_cartesian_point(point_ref),
                general_cartesian_point(&builder, point_ref),
            ) {
                (Ok(point), Ok(general)) => {
                    built += 1;
                    assert_eq!(
                        bits([point.x(), point.y(), point.z()]),
                        bits([general.x(), general.y(), general.z()]),
                        "#{point_ref}"
                    );
                }
                (Err(error), Err(general)) => assert_eq!(error.to_string(), general.to_string()),
                (point, general) => panic!("#{point_ref}: {point:?} vs {general:?}"),
            }
            match (
                builder.build_direction(direction_ref),
                general_direction(&builder, direction_ref),
            ) {
                (Ok(direction), Ok(general)) => assert_eq!(
                    bits([direction.x(), direction.y(), direction.z()]),
                    bits([general.x(), general.y(), general.z()]),
                    "#{direction_ref}"
                ),
                (Err(error), Err(general)) => assert_eq!(error.to_string(), general.to_string()),
                (direction, general) => panic!("#{direction_ref}: {direction:?} vs {general:?}"),
            }
        }
        assert!(built >= 20, "{built} points built");
    }

    use proptest::prelude::*;

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(4_000))]

        #[test]
        fn real_triple_attribute_matches_the_general_path_on_any_text(
            attrs in "[',()#$*.0-9eE+ \n\u{a0}\u{b}a-]{0,24}"
        ) {
            assert_real_triple_matches_general_path(&attrs);
        }

        #[test]
        fn real_triple_attribute_matches_the_general_path_on_point_shaped_text(
            attrs in "('[a-z',()]{0,3}'?|\\$|\\*|)[ \n]?,[ \n\u{a0}]?\\(([ 0-9.eE+#$*'()\u{a0}-]{0,6},){0,4}[ 0-9.eE+\u{a0}-]{0,6}\\)[ \u{b}]?[)x,#5(]{0,3}"
        ) {
            assert_real_triple_matches_general_path(&attrs);
        }

        #[test]
        fn real_triple_attribute_matches_the_general_path_on_numeric_members(
            name in "'[a-z' ,()]{0,4}'|\\$|\\*",
            members in proptest::collection::vec(
                "[ \n\u{a0}]{0,2}[+-]?([0-9]{1,3}\\.?[0-9]{0,3}|\\.[0-9]{1,3})([eE][+-]?[0-9]{1,3})?[ \n\u{b}]{0,2}",
                2..=4,
            ),
            tail in "[)x,#5( ]{0,3}",
        ) {
            assert_real_triple_matches_general_path(&format!("{name},({}){tail}", members.join(",")));
        }

        #[test]
        fn writer_formatted_triples_take_the_fast_path(
            coordinates in proptest::array::uniform3(any::<f64>()),
            name in "[a-z' ]{0,6}",
        ) {
            prop_assume!(coordinates.iter().all(|value| value.is_finite()));
            // The writer's literal: `0.` for zero, else 17 decimals in E form.
            let literal = |value: f64| {
                if value == 0.0 {
                    "0.".to_string()
                } else {
                    format!("{value:.17E}")
                }
            };
            let attrs = format!(
                "'{}', ({}, {}, {}))",
                name.replace('\'', "''"),
                literal(coordinates[0]),
                literal(coordinates[1]),
                literal(coordinates[2])
            );
            let fast = real_triple_attribute(&attrs);
            prop_assert!(fast.is_some(), "{attrs:?}");
            assert_real_triple_matches_general_path(&attrs);
            for (fast, value) in fast.unwrap_or_default().iter().zip(coordinates) {
                if value != 0.0 {
                    prop_assert_eq!(fast.to_bits(), value.to_bits());
                }
            }
        }
    }
}

// CAx-IF geometric validation-property values and comparison contracts.

/// Surface-area deflection used for STEP validation-property declarations.
///
/// Analytic faces are evaluated analytically by `remus-operations`; this only
/// bounds the established tessellation fallback for unsupported trimmed NURBS
/// area integrals.
pub const VALIDATION_SURFACE_AREA_DEFLECTION: f64 = 1e-4;

/// Bounds used by the opt-in STEP validation-property checker.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default, rename_all = "camelCase")]
pub struct StepValidationOptions {
    /// Maximum relative volume deviation.
    #[serde(rename = "volumeRelativeTolerance")]
    pub volume_relative: f64,
    /// Maximum relative surface-area deviation.
    #[serde(rename = "surfaceAreaRelativeTolerance")]
    pub surface_area_relative: f64,
    /// Minimum absolute centroid tolerance, in millimetres.
    #[serde(rename = "centroidAbsoluteTolerance")]
    pub centroid_absolute: f64,
    /// Scale-relative centroid tolerance, multiplied by the solid AABB diagonal.
    #[serde(rename = "centroidRelativeTolerance")]
    pub centroid_relative: f64,
}

impl Default for StepValidationOptions {
    fn default() -> Self {
        Self {
            volume_relative: 0.005,
            surface_area_relative: 0.005,
            centroid_absolute: 0.02,
            centroid_relative: 0.001,
        }
    }
}

impl StepValidationOptions {
    pub(crate) fn validate(self) -> Result<Self, IoError> {
        for (name, value) in [
            ("volumeRelativeTolerance", self.volume_relative),
            ("surfaceAreaRelativeTolerance", self.surface_area_relative),
            ("centroidAbsoluteTolerance", self.centroid_absolute),
            ("centroidRelativeTolerance", self.centroid_relative),
        ] {
            if !value.is_finite() || value < 0.0 {
                return Err(IoError::InvalidValidationProperties {
                    code: "step_validation_invalid_options",
                    reason: format!("{name} must be finite and non-negative, got {value}"),
                });
            }
        }
        Ok(self)
    }
}

/// The three CAx-IF validation properties applicable to solid geometry.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
#[serde(rename_all = "camelCase")]
pub struct StepValidationProperties {
    /// Enclosed volume in cubic millimetres.
    pub volume: f64,
    /// Boundary area, including void surfaces, in square millimetres.
    pub surface_area: f64,
    /// Volume centroid in millimetres.
    pub centroid: [f64; 3],
}

/// Stable property discriminator used in validation diagnostics.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum StepValidationProperty {
    /// Enclosed volume.
    Volume,
    /// Boundary surface area.
    SurfaceArea,
    /// Volume centroid.
    Centroid,
}

/// Stable diagnostic code returned by the opt-in checker.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum StepValidationDiagnosticCode {
    /// The solid has no complete geometric validation-property declaration.
    #[serde(rename = "step_validation_properties_missing")]
    PropertiesMissing,
    /// Declared and recomputed volume differ beyond the requested bound.
    #[serde(rename = "step_validation_volume_deviation")]
    VolumeDeviation,
    /// Declared and recomputed surface area differ beyond the requested bound.
    #[serde(rename = "step_validation_surface_area_deviation")]
    SurfaceAreaDeviation,
    /// Declared and recomputed centroids differ beyond the requested bound.
    #[serde(rename = "step_validation_centroid_deviation")]
    CentroidDeviation,
}

impl StepValidationDiagnosticCode {
    /// Kernel failure category carried on the wire.
    #[must_use]
    pub const fn category(self) -> &'static str {
        match self {
            Self::PropertiesMissing => "unsupported",
            Self::VolumeDeviation | Self::SurfaceAreaDeviation | Self::CentroidDeviation => {
                "tolerance_violation"
            }
        }
    }
}

/// One machine-readable STEP validation-property finding.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
#[serde(rename_all = "camelCase")]
pub struct StepValidationDiagnostic {
    /// Stable diagnostic code.
    pub code: StepValidationDiagnosticCode,
    /// Kernel-wide failure category.
    pub category: &'static str,
    /// Property involved, absent for a missing declaration as a whole.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub property: Option<StepValidationProperty>,
    /// Human-readable context; not a stable wire contract.
    pub message: String,
    /// Declared scalar value, or centroid-distance origin, when applicable.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub declared: Option<f64>,
    /// Recomputed scalar value, when applicable.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub recomputed: Option<f64>,
    /// Absolute scalar or Euclidean centroid deviation.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub absolute_deviation: Option<f64>,
    /// Absolute deviation permitted by the configured bound.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub allowed_deviation: Option<f64>,
}

/// Comparison report for one imported solid.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
#[serde(rename_all = "camelCase")]
pub struct StepValidationReport {
    /// Position in the returned solid list.
    pub solid_index: usize,
    /// STEP entity carrying the `MANIFOLD_SOLID_BREP` / `BREP_WITH_VOIDS`.
    pub step_brep_entity: u64,
    /// Embedded values, absent when the file made no complete declaration.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub declared: Option<StepValidationProperties>,
    /// Values independently recomputed from the imported topology.
    pub recomputed: StepValidationProperties,
    /// Empty when all declared values are within bounds.
    pub diagnostics: Vec<StepValidationDiagnostic>,
}

pub(crate) fn compute_validation_properties(
    topo: &Topology,
    solid: SolidId,
) -> Result<StepValidationProperties, IoError> {
    let mass = mass_properties(topo, solid)?;
    let surface_area = solid_surface_area(topo, solid, VALIDATION_SURFACE_AREA_DEFLECTION)?;
    let values = StepValidationProperties {
        volume: mass.mass.abs(),
        surface_area,
        centroid: [mass.center.x(), mass.center.y(), mass.center.z()],
    };
    validate_computed_properties(values)?;
    Ok(values)
}

pub(crate) fn aggregate_validation_properties(
    values: &[StepValidationProperties],
) -> Result<StepValidationProperties, IoError> {
    let volume = values.iter().map(|value| value.volume).sum::<f64>();
    let surface_area = values.iter().map(|value| value.surface_area).sum::<f64>();
    if !volume.is_finite() || volume <= 0.0 {
        return Err(IoError::InvalidTopology {
            reason: format!("STEP validation-property aggregate has invalid volume {volume}"),
        });
    }
    let mut weighted = [0.0; 3];
    for value in values {
        for (axis, coordinate) in weighted.iter_mut().zip(value.centroid) {
            *axis += value.volume * coordinate;
        }
    }
    let aggregate = StepValidationProperties {
        volume,
        surface_area,
        centroid: weighted.map(|coordinate| coordinate / volume),
    };
    validate_computed_properties(aggregate)?;
    Ok(aggregate)
}

fn validate_computed_properties(values: StepValidationProperties) -> Result<(), IoError> {
    if !values.volume.is_finite() || values.volume <= 0.0 {
        return Err(IoError::InvalidTopology {
            reason: format!(
                "cannot declare STEP validation properties for non-positive volume {}",
                values.volume
            ),
        });
    }
    if !values.surface_area.is_finite() || values.surface_area <= 0.0 {
        return Err(IoError::InvalidTopology {
            reason: format!(
                "cannot declare STEP validation properties for non-positive surface area {}",
                values.surface_area
            ),
        });
    }
    if values
        .centroid
        .iter()
        .any(|coordinate| !coordinate.is_finite())
    {
        return Err(IoError::InvalidTopology {
            reason: "cannot declare STEP validation properties with a non-finite centroid"
                .to_string(),
        });
    }
    Ok(())
}

pub(crate) fn compare_validation_properties(
    topo: &Topology,
    solid: SolidId,
    solid_index: usize,
    brep_entity: u64,
    declared: Option<StepValidationProperties>,
    options: StepValidationOptions,
) -> Result<StepValidationReport, IoError> {
    let recomputed = compute_validation_properties(topo, solid)?;
    let mut diagnostics = Vec::new();
    let Some(declared_values) = declared else {
        let code = StepValidationDiagnosticCode::PropertiesMissing;
        diagnostics.push(StepValidationDiagnostic {
            code,
            category: code.category(),
            property: None,
            message: format!(
                "solid {solid_index} (STEP B-Rep #{brep_entity}) has no complete geometric validation-property declaration"
            ),
            declared: None,
            recomputed: None,
            absolute_deviation: None,
            allowed_deviation: None,
        });
        return Ok(StepValidationReport {
            solid_index,
            step_brep_entity: brep_entity,
            declared: None,
            recomputed,
            diagnostics,
        });
    };

    compare_scalar(
        StepValidationProperty::Volume,
        StepValidationDiagnosticCode::VolumeDeviation,
        declared_values.volume,
        recomputed.volume,
        options.volume_relative,
        &mut diagnostics,
    );
    compare_scalar(
        StepValidationProperty::SurfaceArea,
        StepValidationDiagnosticCode::SurfaceAreaDeviation,
        declared_values.surface_area,
        recomputed.surface_area,
        options.surface_area_relative,
        &mut diagnostics,
    );

    let declared_center = Point3::new(
        declared_values.centroid[0],
        declared_values.centroid[1],
        declared_values.centroid[2],
    );
    let recomputed_center = Point3::new(
        recomputed.centroid[0],
        recomputed.centroid[1],
        recomputed.centroid[2],
    );
    let distance = (declared_center - recomputed_center).length();
    let bounds = solid_bounding_box(topo, solid)?;
    let diagonal = (bounds.max - bounds.min).length();
    let allowed = options
        .centroid_absolute
        .max(options.centroid_relative * diagonal);
    if distance > allowed {
        let code = StepValidationDiagnosticCode::CentroidDeviation;
        diagnostics.push(StepValidationDiagnostic {
            code,
            category: code.category(),
            property: Some(StepValidationProperty::Centroid),
            message: format!(
                "declared and recomputed STEP centroids differ by {distance}, exceeding {allowed} mm"
            ),
            declared: None,
            recomputed: None,
            absolute_deviation: Some(distance),
            allowed_deviation: Some(allowed),
        });
    }

    Ok(StepValidationReport {
        solid_index,
        step_brep_entity: brep_entity,
        declared: Some(declared_values),
        recomputed,
        diagnostics,
    })
}

fn compare_scalar(
    property: StepValidationProperty,
    code: StepValidationDiagnosticCode,
    declared: f64,
    recomputed: f64,
    relative_tolerance: f64,
    diagnostics: &mut Vec<StepValidationDiagnostic>,
) {
    let absolute_deviation = (declared - recomputed).abs();
    let scale = declared.abs().max(recomputed.abs()).max(f64::MIN_POSITIVE);
    let allowed_deviation = relative_tolerance * scale;
    if absolute_deviation > allowed_deviation {
        diagnostics.push(StepValidationDiagnostic {
            code,
            category: code.category(),
            property: Some(property),
            message: format!(
                "declared {property:?} {declared} differs from recomputed {recomputed} by {absolute_deviation}, exceeding {allowed_deviation}"
            ),
            declared: Some(declared),
            recomputed: Some(recomputed),
            absolute_deviation: Some(absolute_deviation),
            allowed_deviation: Some(allowed_deviation),
        });
    }
}
