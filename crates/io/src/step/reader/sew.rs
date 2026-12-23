// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Isolated import of loose, straight-edged planar STEP faces.

mod weld;

use std::collections::{HashMap, HashSet};

use remus_math::curves::Line3D;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

use super::{
    AttrSlot, EntityKind, ImportLimits, IoError, MAX_CURVE_INDIRECTION, StepBuilder, StepEntity,
    TESSELLATED_BODY_TYPES, diagnostic_entity_type, ensure_input_size, ensure_limit,
    exact_reference_list, is_instance_of_any, is_solid_brep, parse_step_entities,
    placement_location_slot, placement_slots, required_logical_attribute,
    required_reference_attribute, resolve_unit_scale, split_attr_slots,
};

/// Sew loose planar STEP faces into one outward solid in `topo`.
/// Existing handles are preserved. On error, no new live entities remain.
///
/// The file must supply one coordinate system and length units. Each
/// `ADVANCED_FACE` must carry one closed loop of straight edges. Three
/// independent planes must meet at each corner. Both the gap between
/// corresponding endpoints and their displacement onto the common corner
/// are bounded by `tolerance` in millimetres.
///
/// # Errors
///
/// Rejects invalid or unsupported STEP, non-positive or non-finite tolerance,
/// ambiguous or incomplete matches, and shells that cannot be qualified as
/// one closed solid. The quadratic matching pass admits up to 4096 edge uses.
pub fn sew_step(text: &str, tolerance: f64, topo: &mut Topology) -> Result<SolidId, IoError> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(invalid("expected a finite positive sewing tolerance"));
    }
    let limits = ImportLimits::default();
    ensure_input_size(text.len(), limits)?;
    let entities = parse_step_entities(text, limits)?;
    let roots = loose_faces(&entities)?;
    let units = resolve_unit_scale(&entities, true)?.ok_or_else(|| invalid("missing units"))?;
    let mut source = Topology::new();
    let mut reader = StepBuilder::new(&mut source, &entities, units, limits)?;
    let mut polygons = Vec::new();
    let mut uses = 0;
    let mut incidence = HashMap::new();
    for root in roots {
        let count = check_boundary(&reader, root)?;
        uses += count;
        ensure_limit("STEP sewing edge uses", uses, MAX_USES)?;
        polygons.push(read_polygon(&mut reader, root, count, &mut incidence)?);
    }
    validate_lines(&reader, incidence)?;
    weld::assemble(&polygons, tolerance, topo)
}

const MAX_USES: usize = 4096;

fn invalid(reason: &str) -> IoError {
    IoError::ParseError {
        reason: format!("STEP sewing: {reason}"),
    }
}

fn members(entity: &StepEntity<'_>) -> Result<Vec<u64>, IoError> {
    let slots = split_attr_slots(&entity.attrs);
    let Some(AttrSlot::List(list)) = slots.get(1) else {
        return Err(invalid("missing member list"));
    };
    let ids = exact_reference_list(list).map_err(|reason| invalid(&reason))?;
    if ids.is_empty() {
        return Err(invalid("empty member list"));
    }
    Ok(ids)
}

// A loose file may have no shell roots at all. Where containers are
// declared they must account for the same faces exactly once.
fn loose_faces(entities: &HashMap<u64, StepEntity<'_>>) -> Result<Vec<u64>, IoError> {
    let mut faces = Vec::new();
    let mut sets = HashSet::new();
    let mut owned_faces = HashSet::new();
    let mut owned_sets = HashSet::new();
    for (&id, entity) in entities {
        if is_solid_brep(entity)
            || matches!(
                entity.kind,
                EntityKind::ClosedShell
                    | EntityKind::OrientedClosedShell
                    | EntityKind::RepresentationRelationshipWithTransformation
                    | EntityKind::ItemDefinedTransformation
            )
            || is_instance_of_any(entity, &TESSELLATED_BODY_TYPES)
            || is_instance_of_any(
                entity,
                &[
                    "FACETED_BREP",
                    "SOLID_MODEL",
                    "CSG_SOLID",
                    "FACE",
                    "FACE_SURFACE",
                    "ORIENTED_FACE",
                    "MAPPED_ITEM",
                    "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
                    "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
                ],
            )
        {
            return Err(IoError::UnsupportedEntity {
                entity: diagnostic_entity_type(entity),
            });
        }
        if entity.kind == EntityKind::AdvancedFace {
            faces.push(id);
        } else if entity.kind == EntityKind::OpenShell
            || entity.type_str().eq_ignore_ascii_case("CONNECTED_FACE_SET")
        {
            sets.insert(id);
            for face in members(entity)? {
                if !owned_faces.insert(face) {
                    return Err(invalid("face occurs in multiple shell positions"));
                }
            }
        } else if entity.kind == EntityKind::ShellBasedSurfaceModel
            || entity
                .type_str()
                .eq_ignore_ascii_case("FACE_BASED_SURFACE_MODEL")
        {
            for set in members(entity)? {
                if !owned_sets.insert(set) {
                    return Err(invalid("repeated surface model constituent"));
                }
            }
        }
    }
    if faces.len() < 4
        || (!owned_sets.is_empty() && owned_sets != sets)
        || (!owned_faces.is_empty()
            && (owned_faces.len() != faces.len()
                || faces.iter().any(|id| !owned_faces.contains(id))))
    {
        return Err(invalid("incomplete or mixed loose face set"));
    }
    ensure_limit("STEP sewing faces", faces.len(), MAX_USES / 3)?;
    faces.sort_unstable();
    Ok(faces)
}

struct Polygon {
    normal: Vec3,
    d: f64,
    points: Vec<Point3>,
}

impl Polygon {
    fn offset(&self, p: Point3) -> f64 {
        self.normal.dot(Vec3::new(p.x(), p.y(), p.z())) - self.d
    }
}

// The general reader accepts several records by attribute shape. Sewing
// needs the declared types as well, even for identical numeric triples.
fn typed_ref(
    reader: &StepBuilder<'_>,
    slot: Option<&AttrSlot<'_>>,
    kind: EntityKind,
) -> Result<u64, IoError> {
    if let Some(&AttrSlot::Ref(id)) = slot
        && reader.get_entity(id)?.kind == kind
    {
        return Ok(id);
    }
    Err(invalid(&format!("expected a {} reference", kind.as_str())))
}

fn check_plane(reader: &StepBuilder<'_>, plane: u64) -> Result<(), IoError> {
    let slots = split_attr_slots(&reader.get_entity(plane)?.attrs);
    let id = required_reference_attribute("PLANE", plane, &slots, 1, "position")?;
    let placement = reader.get_entity(id)?;
    if placement.kind != EntityKind::Axis2Placement3d && !placement.is_complex() {
        return Err(invalid("expected AXIS2_PLACEMENT_3D"));
    }
    // For a complex placement this also requires the named subtype leaf.
    let slots = placement_slots(
        &placement.attrs,
        placement.is_complex(),
        "AXIS2_PLACEMENT_3D",
    );
    let location = placement_location_slot(&slots);
    typed_ref(reader, slots.get(location), EntityKind::CartesianPoint)?;
    for slot in [location + 1, location + 2] {
        if !matches!(slots.get(slot), Some(AttrSlot::Omitted)) {
            typed_ref(reader, slots.get(slot), EntityKind::Direction)?;
        }
    }
    // Do not let the general reader fall back to scanning unrelated references.
    reader.axis2_placement_from_slots(id, &slots)?;
    Ok(())
}

// Some general reader helpers consume records positionally. Before
// building a loose face, require the supported boundary types explicitly
// and charge its edge list to the work budget.
fn check_boundary(reader: &StepBuilder<'_>, root: u64) -> Result<usize, IoError> {
    let entity = reader.get_entity(root)?;
    let slots = split_attr_slots(&entity.attrs);
    let plane = required_reference_attribute("ADVANCED_FACE", root, &slots, 2, "face_geometry")?;
    let bounds = members(entity)?;
    if reader.get_entity(plane)?.kind != EntityKind::Plane || bounds.len() != 1 {
        return Err(invalid("expected a plane with one bound"));
    }
    check_plane(reader, plane)?;
    let bound = reader.get_entity(bounds[0])?;
    if !matches!(
        bound.kind,
        EntityKind::FaceBound | EntityKind::FaceOuterBound
    ) {
        return Err(invalid("unsupported face bound"));
    }
    let slots = split_attr_slots(&bound.attrs);
    let wire = required_reference_attribute(bound.kind.as_str(), bounds[0], &slots, 1, "bound")?;
    let wire = reader.get_entity(wire)?;
    if wire.kind != EntityKind::EdgeLoop {
        return Err(invalid("expected an EDGE_LOOP"));
    }
    let edges = members(wire)?;
    ensure_limit("STEP sewing edges per face", edges.len(), MAX_USES)?;
    for &id in &edges {
        if reader.get_entity(id)?.kind != EntityKind::OrientedEdge {
            return Err(invalid("expected ORIENTED_EDGE uses"));
        }
    }
    Ok(edges.len())
}

// At most one face in each effective direction of a source edge.
type Incidence = HashMap<EdgeId, [Option<u64>; 2]>;

fn read_polygon(
    reader: &mut StepBuilder<'_>,
    root: u64,
    count: usize,
    incidence: &mut Incidence,
) -> Result<Polygon, IoError> {
    let face_id = reader.build_face(root, false)?;
    let face = reader.topo.face(face_id)?;
    let FaceSurface::Plane { normal, d } = *face.surface() else {
        return Err(invalid("expected a planar face"));
    };
    let wire = reader.topo.wire(face.outer_wire())?;
    let edges = wire.edges();
    if edges.len() != count
        || edges.len() < 3
        || !face.inner_wires().is_empty()
        || !normal.length().is_finite()
        || normal.length() <= 0.0
    {
        return Err(invalid("expected one non-degenerate polygon"));
    }
    let mut polygon = Polygon {
        normal,
        d,
        points: Vec::with_capacity(edges.len()),
    };
    for (current, next) in edges.iter().zip(edges.iter().cycle().skip(1)) {
        // Wire orientation already incorporates FACE_BOUND.orientation.
        // Compose the face sense back in to compare uses across faces.
        let side = usize::from(current.is_forward() != face.is_reversed());
        let faces = incidence.entry(current.edge()).or_default();
        if faces[side].is_some() || faces[1 - side] == Some(root) {
            return Err(invalid("shared edge needs opposite uses on distinct faces"));
        }
        faces[side] = Some(root);
        let edge = reader.topo.edge(current.edge())?;
        if !matches!(edge.curve(), EdgeCurve::Line)
            || edge.strict_domain().is_err()
            || current.oriented_end(edge) != next.oriented_start(reader.topo.edge(next.edge())?)
        {
            return Err(invalid("expected connected straight trims"));
        }
        let p = reader.topo.vertex(current.oriented_start(edge))?.point();
        let residual = polygon.offset(p).abs();
        if !residual.is_finite() || residual > Tolerance::new().linear {
            return Err(invalid("trim is off the face plane"));
        }
        polygon.points.push(p);
    }
    Ok(polygon)
}

fn read_line(reader: &StepBuilder<'_>, mut id: u64) -> Result<Line3D, IoError> {
    for _ in 0..=MAX_CURVE_INDIRECTION {
        let entity = reader.get_entity(id)?;
        let slots = split_attr_slots(&entity.attrs);
        match entity.kind {
            EntityKind::SurfaceCurve | EntityKind::SeamCurve | EntityKind::IntersectionCurve => {
                id =
                    required_reference_attribute(entity.kind.as_str(), id, &slots, 1, "3-D curve")?;
            }
            EntityKind::Line => {
                typed_ref(reader, slots.get(1), EntityKind::CartesianPoint)?;
                let vector = typed_ref(reader, slots.get(2), EntityKind::Vector)?;
                let vector_slots = split_attr_slots(&reader.get_entity(vector)?.attrs);
                typed_ref(reader, vector_slots.get(1), EntityKind::Direction)?;
                return reader.build_line(id, &entity.attrs);
            }
            _ => break,
        }
    }
    Err(invalid("expected a LINE carrier"))
}

// The arena encodes a line by its two vertices. Check the actual STEP
// carrier as well, before losing its placement and parameter sense.
fn validate_lines(reader: &StepBuilder<'_>, mut incidence: Incidence) -> Result<(), IoError> {
    for &id in reader.vertex_cache.keys() {
        let vertex = reader.get_entity(id)?;
        if vertex.kind != EntityKind::VertexPoint {
            return Err(invalid("expected VERTEX_POINT endpoints"));
        }
        let slots = split_attr_slots(&vertex.attrs);
        typed_ref(reader, slots.get(1), EntityKind::CartesianPoint)?;
    }
    // Qualify each distinct EDGE_CURVE exactly once, including shared ones.
    if reader.edge_cache.len() != incidence.len() {
        return Err(invalid("incomplete edge coverage"));
    }
    for (&id, &edge_id) in &reader.edge_cache {
        if incidence.remove(&edge_id).is_none() {
            return Err(invalid("unaccounted edge"));
        }
        let entity = reader.get_entity(id)?;
        if entity.kind != EntityKind::EdgeCurve {
            return Err(invalid("expected EDGE_CURVE trims"));
        }
        let slots = split_attr_slots(&entity.attrs);
        let curve = required_reference_attribute("EDGE_CURVE", id, &slots, 3, "edge_geometry")?;
        let forward = required_logical_attribute("EDGE_CURVE", id, &slots, 4, "same_sense")?;
        let line = read_line(reader, curve)?;
        let edge = reader.topo.edge(edge_id)?;
        let start = reader.topo.vertex(edge.start())?.point();
        let end = reader.topo.vertex(edge.end())?.point();
        let run = (end - start).dot(line.direction());
        if !run.is_finite()
            || run.abs() <= Tolerance::new().linear
            || (run > 0.0) != forward
            || [start, end].iter().any(|&p| {
                let miss = line.distance_to_point(p);
                !miss.is_finite() || miss > Tolerance::new().linear
            })
        {
            return Err(invalid("endpoints disagree with the STEP line"));
        }
    }
    Ok(())
}
