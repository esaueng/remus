// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Edge chamfering (cutting edges at an angle).
//!
//! Chamfer replaces each target edge with a flat bevel face. The algorithm
//! works by rebuilding face polygons with offset vertices and inserting new
//! quadrilateral chamfer faces, then assembling the result using the same
//! spatial-hash dedup pattern as [`crate::boolean`].
//!
//! Only the faces the bevel actually cuts back are rebuilt. A face the
//! chamfer does not move — including every curved face — is carried through
//! verbatim, keeping its exact surface, its curved edges, its orientation and
//! all of its inner wires. A face the chamfer *does* move gets a replacement
//! outer wire and still keeps its inner wires; if the bevel would cut into one
//! of those holes the operation is refused rather than approximated. Only the
//! bevel strips and corner patches are newly minted geometry, and new geometry
//! cannot carry a hole.
//!
//! An isolated orthogonal planar ridge and a complete three-edge corner also
//! have an exact plane-clipping construction after earlier fillets. That path preserves curved
//! carriers and untouched hole boundaries; it never facets a blend.

use remus_math::compact_sort::{CollectBTreeSet, CompactSort};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use remus_blend::BlendFaceOrigins;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;
use remus_topology::wire::WireId;

use crate::OperationsError;
use crate::boolean::{FaceSpec, assemble_solid_mixed_with_history};
use crate::dot_normal_point;

pub(crate) mod analytic_tools;
mod curved_corner;
pub(crate) use curved_corner::same_curve;
mod orthogonal;
pub(crate) mod outline_rim;

/// Operation name carried by [`OperationsError::Unsupported`] refusals.
const OP: &str = "chamfer";

/// Deflection for the closing volume check. Only the sign and gross magnitude
/// matter, so this is deliberately coarse.
const VOLUME_DEFLECTION: f64 = 0.05;

/// Samples taken along a closed inner-wire curve when testing whether the
/// bevel cuts into it. Matches the boolean pipeline's own sampling so a bore
/// rim is tested against the same polygon the rest of the kernel sees.
const HOLE_SAMPLES: usize = 32;

enum FaceSpecOrigin {
    Modified(FaceId),
    Generated(Vec<FaceId>),
}

fn push_face_spec(
    specs: &mut Vec<FaceSpec>,
    origins: &mut Vec<FaceSpecOrigin>,
    spec: FaceSpec,
    origin: FaceSpecOrigin,
) {
    specs.push(spec);
    origins.push(origin);
}

fn unsupported(reason: impl Into<String>) -> OperationsError {
    OperationsError::Unsupported {
        operation: OP,
        reason: reason.into(),
    }
}

/// Whether `from -> to` occurs as one boundary segment in a positional face
/// specification. The mixed assembler shares edges by position, so orienting
/// a new bevel against this traversal is stronger than inferring its winding
/// from a near-cancelling pair of face normals at an obtuse edge.
fn has_directed_segment(spec: &FaceSpec, from: Point3, to: Point3, eps: f64) -> bool {
    let vertices = spec.vertices();
    !vertices.is_empty()
        && vertices.iter().enumerate().any(|(i, &start)| {
            let end = vertices[(i + 1) % vertices.len()];
            (start - from).length() <= eps && (end - to).length() <= eps
        })
}

/// Chamfer one or more edges of a solid.
///
/// Each target edge is replaced by a flat bevel face. The `distance`
/// parameter controls how far from each vertex the bevel is placed
/// along the adjacent edges.
///
/// Faces the bevel does not move are carried through verbatim — exact
/// surface, curved edges, orientation and every inner wire. Faces it does
/// move keep their inner wires while their outer wire is rebuilt. The result
/// is checked with [`crate::validate::validate_solid`] and required to enclose
/// a positive volume strictly smaller than the input's before it is returned.
/// The whole call runs in a topology transaction: on any error the arena and
/// the input solid are restored exactly, so a refused chamfer is a true no-op.
///
/// The whole smooth closed outline, no circle, of a flat face whose walls
/// stand square on it — the rim of an elliptic or spline prism, the mouth of
/// such a hole, or the foot of such a boss, which gains material instead — is
/// cut straight in every plane square to it: by planes, cones and ruled
/// surfaces. Every edge of the outline has to be named; no other is cut.
///
/// So is an edge the body has one section along: a straight edge between
/// planes and cylinders that run along it, capped square at both ends, by a
/// plane; and a whole circle between planes, cylinders, cones, spheres and
/// tori about its axis, by a cone, a cylinder or a plane. On a curved face the
/// distance is the straight one, from the edge to the cut. A concave edge is
/// filled. A circle between a plane and a cylinder is not taken here.
///
/// Both are tried once nothing above has a construction.
///
/// # Errors
///
/// Returns [`OperationsError::InvalidInput`] if `distance` is zero or
/// negative, no edges are given, none of them is shared by exactly two faces,
/// or a setback does not fit on the face it slides across.
///
/// Returns [`OperationsError::Unsupported`] when the bevel has no
/// construction here — a target edge on a curved face or on a hole's rim that
/// is no such outline and has no such section, or whose cut is not proven clear of the rest of the body, a
/// corner of a bevelled edge that also lies on an unqualified curved face or
/// on a hole's rim, a rebuilt boundary carrying a curved edge outside the
/// qualified isolated orthogonal ridge or complete corner, a bevel that would cut into
/// a hole in the face it trims, or a result that fails validation, encloses no
/// volume, or does not come back smaller than the input.
pub fn chamfer(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    distance: f64,
) -> Result<SolidId, crate::OperationsError> {
    match chamfer_with_origins(topo, solid, edges, distance) {
        Ok((result, _)) => Ok(result),
        Err(refusal) => from_section(topo, solid, edges, (distance, distance), refusal),
    }
}

/// [`chamfer`] with construction-derived face provenance.
pub(crate) fn chamfer_with_origins(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    distance: f64,
) -> Result<(SolidId, BlendFaceOrigins), crate::OperationsError> {
    if !distance.is_finite() || distance <= 0.0 {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("chamfer distance must be finite and positive, got {distance}"),
        });
    }
    if edges.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "no edges specified for chamfer".into(),
        });
    }
    keeping_ridge_continuations(topo, solid, edges, |topo| {
        let planar = remus_topology::transaction::run_transacted(topo, |t| {
            chamfer_core(t, solid, edges, ChamferDistances::Symmetric(distance))
        });
        finish_with_curved_corner(topo, solid, edges, distance, planar)
    })
}

/// Bevel picked chains together, with one equal-sided setback per pick.
///
/// On a convex, straight-edged polyhedron, each pick follows the closest
/// continuing ridge within five degrees in either direction. The setback is
/// measured perpendicular to the ridge on each support. All cuts are made
/// against the original solid and meet in planar miters. The original solid
/// remains available and an error rolls back the entire operation.
///
/// # Errors
///
/// Returns [`OperationsError::InvalidInput`] for empty or mismatched lists,
/// nonpositive or nonfinite distances, foreign edges, conflicting assignments
/// or setbacks that overrun the available material. Unsupported geometry
/// (including holes, concavities and curved faces), lost contacts and
/// unqualified intersections are refused without approximating the result.
pub fn chamfer_distances(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    distances: &[f64],
) -> Result<SolidId, OperationsError> {
    if edges.is_empty()
        || edges.len() != distances.len()
        || distances.iter().any(|d| !d.is_finite() || *d <= 0.0)
    {
        return Err(OperationsError::InvalidInput {
            reason: "chamfer requires at least one edge and one finite positive distance per pick"
                .into(),
        });
    }
    remus_topology::transaction::run_transacted(topo, |topo| {
        let tol = Tolerance::new();
        let ChamferInput {
            before,
            shell_face_ids,
            face_polygons,
            edge_to_faces,
            curved_faces,
            inner_wire_edges,
            ..
        } = chamfer_input(topo, solid)?;
        if !curved_faces.is_empty() || !inner_wire_edges.is_empty() {
            return Err(unsupported(
                "independent chamfers require hole-free planar faces",
            ));
        }
        let (specs, origins) = chain_bevels(
            topo,
            &shell_face_ids,
            &face_polygons,
            &edge_to_faces,
            edges,
            distances,
            tol,
        )?;
        let assembly = assemble_solid_mixed_with_history(topo, &specs, tol)?;
        // The assembler welds by model scale. A tiny bevel or a short
        // miter can disappear while the remaining shell is still closed.
        for (spec, face) in specs.iter().zip(&assembly.faces_by_spec) {
            let face = face.ok_or_else(|| unsupported("assembly lost a chamfer face"))?;
            let actual = wire_points(topo, topo.face(face)?.outer_wire())?;
            if actual.len() != spec.vertices().len()
                || spec
                    .vertices()
                    .iter()
                    .any(|&p| !actual.iter().any(|&q| (p - q).length() <= tol.linear))
            {
                return Err(unsupported("assembly changed a chamfer boundary"));
            }
        }
        finish_chamfer(
            topo,
            solid,
            assembly,
            origins,
            before,
            ChamferChecks {
                all_convex: true,
                all_concave: false,
                twisted_bevel: false,
            },
        )
        .map(|(result, _)| result)
    })
}

/// Asymmetric chamfer: `d1` on the first adjacent face, `d2` on the second.
///
/// Each target edge is replaced by a flat bevel face. Unlike [`chamfer()`],
/// the two adjacent faces can have different setback distances, producing
/// a non-symmetric bevel. Faces, holes and orientation are preserved exactly
/// as described for [`chamfer()`], and the result passes the same gates. A
/// whole smooth outline, and an edge with one section along it, are cut here
/// too.
///
/// # Errors
///
/// Returns [`OperationsError::InvalidInput`] if either distance is zero or
/// negative, no edges are given, none of them is shared by exactly two faces,
/// or a setback does not fit on the face it slides across.
///
/// Returns [`OperationsError::Unsupported`] for the same configurations
/// [`chamfer()`] declines.
pub fn chamfer_asymmetric(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<SolidId, crate::OperationsError> {
    match chamfer_asymmetric_with_origins(topo, solid, edges, d1, d2) {
        Ok((result, _)) => Ok(result),
        Err(refusal) => from_section(topo, solid, edges, (d1, d2), refusal),
    }
}

/// [`chamfer_asymmetric`] with construction-derived face provenance.
pub(crate) fn chamfer_asymmetric_with_origins(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<(SolidId, BlendFaceOrigins), crate::OperationsError> {
    if !d1.is_finite() || !d2.is_finite() || d1 <= 0.0 || d2 <= 0.0 {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("chamfer distances must be finite and positive, got d1={d1}, d2={d2}"),
        });
    }
    if edges.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "no edges specified for chamfer".into(),
        });
    }
    keeping_ridge_continuations(topo, solid, edges, |topo| {
        let planar = remus_topology::transaction::run_transacted(topo, |t| {
            chamfer_core(t, solid, edges, ChamferDistances::Asymmetric { d1, d2 })
        });
        if d1.to_bits() == d2.to_bits() {
            finish_with_curved_corner(topo, solid, edges, d1, planar)
        } else {
            planar
        }
    })
}

/// Chamfer the edges from the body's own section
/// ([`crate::blend_ops::section_chamfer`]), or return `refusal`.
fn from_section(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    (d1, d2): (f64, f64),
    refusal: OperationsError,
) -> Result<SolidId, OperationsError> {
    crate::blend_ops::section_chamfer(topo, solid, edges, d1, d2)
        .map(|result| result.solid)
        .or(Err(refusal))
}

/// Run `chamfer`, then refuse its result, with the arena restored, when it
/// bevelled an unselected edge continuing a selected edge's ridge between
/// the same two faces (#2443).
fn keeping_ridge_continuations(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    chamfer: impl FnOnce(&mut Topology) -> Result<(SolidId, BlendFaceOrigins), OperationsError>,
) -> Result<(SolidId, BlendFaceOrigins), OperationsError> {
    let continuations =
        crate::blend_ops::ridge_continuation::RidgeContinuations::capture(topo, solid, edges)?;
    if continuations.is_empty() {
        return chamfer(topo);
    }
    let snapshot = remus_topology::transaction::RollbackSnapshot::capture(topo);
    let (result, origins) = chamfer(topo)?;
    if let Err(refusal) = continuations.require_kept(topo, result, edges) {
        snapshot.restore(topo);
        return Err(refusal);
    }
    Ok((result, origins))
}

fn finish_with_curved_corner(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    distance: f64,
    planar: Result<(SolidId, BlendFaceOrigins), OperationsError>,
) -> Result<(SolidId, BlendFaceOrigins), OperationsError> {
    if matches!(&planar, Err(OperationsError::Unsupported { .. }))
        && let Some(result) = curved_corner::try_chamfer(topo, solid, edges, distance)?
    {
        return Ok(result);
    }
    planar
}

/// How chamfer distances are assigned to edges.
enum ChamferDistances {
    /// Same distance on both adjacent faces.
    Symmetric(f64),
    /// `d1` on face\[0\], `d2` on face\[1\] (per `edge_to_faces` order).
    Asymmetric { d1: f64, d2: f64 },
}

impl ChamferDistances {
    /// Resolve the chamfer distance for a specific edge on a specific face.
    fn distance_for(
        &self,
        edge_index: usize,
        face_id: FaceId,
        edge_to_faces: &HashMap<usize, Vec<FaceId>>,
    ) -> f64 {
        match self {
            Self::Symmetric(d) => *d,
            Self::Asymmetric { d1, d2 } => {
                if let Some(faces) = edge_to_faces.get(&edge_index)
                    && faces.len() == 2
                {
                    if faces[0] == face_id {
                        return *d1;
                    }
                    if faces[1] == face_id {
                        return *d2;
                    }
                }
                // Fallback (shouldn't happen for filtered manifold edges).
                *d1
            }
        }
    }

    /// Maximum distance across all faces (used for side-face corner offsets).
    fn max_distance(&self) -> f64 {
        match self {
            Self::Symmetric(d) => *d,
            Self::Asymmetric { d1, d2 } => d1.max(*d2),
        }
    }
}

// Both bevel modes inspect the same source before building any faces.
// Keeping their dispatch outside this pass leaves the independent chain
// builder unreachable from clients of the uniform API alone.
struct ChamferInput {
    before: f64,
    shell_face_ids: Vec<FaceId>,
    edge_to_faces: HashMap<usize, Vec<FaceId>>,
    face_polygons: HashMap<usize, FacePolygon>,
    curved_faces: BTreeSet<usize>,
    faces_at_vertex: BTreeMap<usize, BTreeSet<usize>>,
    inner_wire_edges: BTreeSet<usize>,
    inner_wire_vertices: BTreeSet<usize>,
}

fn chamfer_input(topo: &Topology, solid: SolidId) -> Result<ChamferInput, OperationsError> {
    crate::refuse_cavity_shells(topo, solid, OP)?;

    // Measured before anything is built so the closing gate can insist the
    // bevel actually took material off.
    let before = crate::measure::solid_volume(topo, solid, VOLUME_DEFLECTION)?;

    let solid_data = topo.solid(solid)?;
    let shell = topo.shell(solid_data.outer_shell())?;
    let shell_face_ids: Vec<FaceId> = shell.faces().to_vec();

    let mut edge_to_faces: HashMap<usize, Vec<FaceId>> = HashMap::new();
    let mut face_polygons: HashMap<usize, FacePolygon> = HashMap::new();
    // Faces the polygon rebuild cannot express, kept so a bevel that would
    // need one re-trimmed can be refused by name instead of leaving it behind.
    let mut curved_faces: BTreeSet<usize> = BTreeSet::new();
    // Which faces meet each vertex, over every wire — a corner shared with a
    // curved face or with a hole's rim is not one this rebuild can relocate.
    let mut faces_at_vertex: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    // Edges and vertices that belong to some face's inner wire. The rebuild
    // below only ever touches outer wires.
    let mut inner_wire_edges: BTreeSet<usize> = BTreeSet::new();
    let mut inner_wire_vertices: BTreeSet<usize> = BTreeSet::new();

    for &face_id in &shell_face_ids {
        let face = topo.face(face_id)?;

        let wire = topo.wire(face.outer_wire())?;
        let mut vertex_ids = Vec::with_capacity(wire.edges().len());
        let mut positions = Vec::with_capacity(wire.edges().len());
        let mut wire_edge_ids = Vec::with_capacity(wire.edges().len());

        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            let vid = oe.oriented_start(edge);
            vertex_ids.push(vid);
            positions.push(topo.vertex(vid)?.point());
            wire_edge_ids.push(oe.edge());

            edge_to_faces
                .entry(oe.edge().index())
                .or_default()
                .push(face_id);
            for v in [edge.start(), edge.end()] {
                faces_at_vertex
                    .entry(v.index())
                    .or_default()
                    .insert(face_id.index());
            }
        }

        // Include inner wire edges in adjacency map so hole-boundary
        // edges are correctly counted as shared by 2 faces.
        for &inner_wire_id in face.inner_wires() {
            let inner_wire = topo.wire(inner_wire_id)?;
            for oe in inner_wire.edges() {
                edge_to_faces
                    .entry(oe.edge().index())
                    .or_default()
                    .push(face_id);
                inner_wire_edges.insert(oe.edge().index());
                let edge = topo.edge(oe.edge())?;
                for v in [edge.start(), edge.end()] {
                    inner_wire_vertices.insert(v.index());
                    faces_at_vertex
                        .entry(v.index())
                        .or_default()
                        .insert(face_id.index());
                }
            }
        }

        // Only build polygon data for planar faces. Non-planar faces are
        // carried through verbatim, so they may not be touched by the bevel.
        let FaceSurface::Plane { normal, .. } = face.surface() else {
            curved_faces.insert(face_id.index());
            continue;
        };
        let normal = *normal;

        face_polygons.insert(
            face_id.index(),
            FacePolygon {
                vertex_ids,
                positions,
                wire_edge_ids,
                normal,
                // Reversing a face flips its outward direction without
                // changing the support plane or the stored wire.
                outward: if face.is_reversed() { -normal } else { normal },
            },
        );
    }

    Ok(ChamferInput {
        before,
        shell_face_ids,
        edge_to_faces,
        face_polygons,
        curved_faces,
        faces_at_vertex,
        inner_wire_edges,
        inner_wire_vertices,
    })
}

/// Transaction body of the flat-bevel chamfer. The public entry points run it
/// inside [`remus_topology::transaction::run_transacted`], so a refusal at any
/// stage — including the closing validation gate — leaves the arena and the
/// input solid exactly as they were instead of leaking the half-built result.
#[allow(clippy::too_many_lines)]
fn chamfer_core(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    distances: ChamferDistances,
) -> Result<(SolidId, BlendFaceOrigins), crate::OperationsError> {
    let tol = Tolerance::new();
    let ChamferInput {
        before,
        shell_face_ids,
        edge_to_faces,
        face_polygons,
        curved_faces,
        faces_at_vertex,
        inner_wire_edges,
        inner_wire_vertices,
    } = chamfer_input(topo, solid)?;

    // Like fillet, silently skip non-manifold edges (shared by != 2 faces)
    // which commonly occur in boolean operation output.
    let filtered_edges: Vec<EdgeId> = edges
        .iter()
        .copied()
        .filter(|edge_id| {
            edge_to_faces
                .get(&edge_id.index())
                .is_some_and(|faces| faces.len() == 2)
        })
        .collect();

    if filtered_edges.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "no manifold edges to chamfer (all edges are boundary or missing)".into(),
        });
    }

    // Record convexity while the input topology is untouched. The exact
    // planar construction supports both material-removing convex bevels and
    // material-filling concave notch bevels; its closing sign gate must not
    // misclassify the latter as a folded result.
    let mut convexity_by_edge: HashMap<usize, bool> = HashMap::default();
    // One index and one classifier serve every edge (the classifier
    // tessellates the input once rather than once per probe point).
    if let Ok(adjacency) = topo.build_adjacency(solid) {
        let mut classifier = crate::classify::RobustClassifier::new(topo, solid, 0.01, 1e-7);
        for &edge in &filtered_edges {
            if let Some(convex) = crate::blend_ops::edge_is_convex(
                topo,
                &adjacency,
                edge,
                distances.max_distance() * 0.25,
                &mut classifier,
            )? {
                convexity_by_edge.insert(edge.index(), convex);
            }
        }
    }
    let all_convex = convexity_by_edge.len() == filtered_edges.len()
        && convexity_by_edge.values().all(|&convex| convex);
    let all_concave = convexity_by_edge.len() == filtered_edges.len()
        && convexity_by_edge.values().all(|&convex| !convex);

    let target_set: HashSet<usize> = filtered_edges.iter().map(|e| e.index()).collect();

    // Everything the bevel touches has to be rebuildable exactly. Walk the
    // targets in the caller's order so the edge named in a refusal never
    // depends on hash order.
    for &edge_id in &filtered_edges {
        if inner_wire_edges.contains(&edge_id.index()) {
            return Err(unsupported(format!(
                "edge {} is part of a hole's rim; bevelling it would have to rebuild \
                 an inner wire, and this chamfer only re-trims outer boundaries",
                edge_id.index()
            )));
        }
        for face_id in &edge_to_faces[&edge_id.index()] {
            if curved_faces.contains(&face_id.index()) {
                return Err(unsupported(format!(
                    "edge {} lies on curved face {}; a bevel is cut from the two \
                     planes meeting at the edge, and this one has no plane",
                    edge_id.index(),
                    face_id.index()
                )));
            }
        }
        let edge = topo.edge(edge_id)?;
        for vid in [edge.start(), edge.end()] {
            if inner_wire_vertices.contains(&vid.index()) {
                return Err(unsupported(format!(
                    "corner {} of bevelled edge {} sits on a hole's rim; moving it \
                     would drag the hole off the wall that owns it",
                    vid.index(),
                    edge_id.index()
                )));
            }
            let Some(at) = faces_at_vertex.get(&vid.index()) else {
                continue;
            };
            for &pos in at {
                if curved_faces.contains(&pos) {
                    return Err(unsupported(format!(
                        "corner {} of bevelled edge {} also lies on curved face {}; \
                         re-trimming a curved neighbour against the bevel is not \
                         implemented",
                        vid.index(),
                        edge_id.index(),
                        pos
                    )));
                }
            }
        }
    }

    // Vertices at endpoints of chamfered edges (used to detect side-face corners).
    let mut vertex_chamfer_endpoints: HashSet<usize> = HashSet::new();
    // For side-face corners, compute max distance from any chamfered edge meeting
    // at each vertex so the offset stays consistent with the largest adjacent bevel.
    let mut vertex_max_distance: HashMap<usize, f64> = HashMap::new();
    // Which chamfered edges meet each vertex. A side-face corner needs this to
    // work out, per direction, which neighbouring face's setback it must match.
    let mut vertex_chamfer_edges: HashMap<usize, Vec<EdgeId>> = HashMap::new();
    for &edge_id in &filtered_edges {
        let edge = topo.edge(edge_id)?;
        let max_d = distances.max_distance();
        for vid in [edge.start(), edge.end()] {
            vertex_chamfer_endpoints.insert(vid.index());
            let entry = vertex_max_distance.entry(vid.index()).or_insert(0.0_f64);
            if max_d > *entry {
                *entry = max_d;
            }
            vertex_chamfer_edges
                .entry(vid.index())
                .or_default()
                .push(edge_id);
        }
    }

    // A setback larger than the face it slides across produces an inverted
    // polygon, not a chamfer. Reject before touching the arena so the caller
    // gets a precise error instead of a plausible-looking wrong solid.
    SetbackCheck {
        edge_to_faces: &edge_to_faces,
        target_set: &target_set,
        distances: &distances,
        vertex_chamfer_endpoints: &vertex_chamfer_endpoints,
        vertex_max_distance: &vertex_max_distance,
        vertex_chamfer_edges: &vertex_chamfer_edges,
    }
    .run(&shell_face_ids, &face_polygons, tol)?;

    // For a lone bevel the support, not the end face, determines which
    // way to slide along their common edge. Record that choice once for
    // both uses. Keep the conservative length check above on both ends.
    let mut extensions = BTreeSet::new();
    if let [edge] = filtered_edges.as_slice() {
        for &face in &edge_to_faces[&edge.index()] {
            let poly = &face_polygons[&face.index()];
            if topo.face(face)?.inner_wires().is_empty() {
                poly.rim_extensions(*edge, &mut extensions, tol)?;
            }
        }
    }

    let mut chamfer_data: HashMap<usize, ChamferEdgeData> = HashMap::new();
    let mut result_specs: Vec<FaceSpec> = Vec::new();
    let mut result_spec_origins: Vec<FaceSpecOrigin> = Vec::new();

    // Track corner vertices where all adjacent edges are chamfered.
    // Maps vertex_id → the (face, trim-plane intersection) each face contributed.
    // Ordered so the emitted face list never depends on hash iteration order.
    let mut corner_data: BTreeMap<usize, Vec<(FaceId, Point3)>> = BTreeMap::new();

    // Count how many faces reference each vertex (to detect full-corner chamfer).
    let mut vertex_face_count: HashMap<usize, usize> = HashMap::new();
    for poly in face_polygons.values() {
        for vid in &poly.vertex_ids {
            *vertex_face_count.entry(vid.index()).or_default() += 1;
        }
    }

    // Scale-relative slack for "is this point still on that plane", following
    // the crate's own `approx_eq` convention. Never loosened to admit a case.
    let eps = tol.linear.max(model_span(&face_polygons) * tol.relative);

    // A complete orthogonal corner with one concave ridge closes with a
    // quadrilateral cap. The face opposite that ridge contributes two points,
    // rather than extending its trim lines through the corner's material.
    let symmetric = match distances {
        ChamferDistances::Symmetric(_) => true,
        ChamferDistances::Asymmetric { d1, d2 } => d1.to_bits() == d2.to_bits(),
    };
    let mut reflex_caps = BTreeMap::new();
    if symmetric {
        for (&vertex, edges) in &vertex_chamfer_edges {
            if edges.len() != 3
                || edges
                    .iter()
                    .filter(|e| convexity_by_edge.get(&e.index()) == Some(&false))
                    .count()
                    != 1
                || edges
                    .iter()
                    .filter(|e| convexity_by_edge.get(&e.index()) == Some(&true))
                    .count()
                    != 2
            {
                continue;
            }
            let Some(faces) = faces_at_vertex.get(&vertex) else {
                continue;
            };
            if faces.len() != 3 {
                continue;
            }
            let normals: Vec<_> = faces
                .iter()
                .filter_map(|face| face_polygons.get(face).map(|poly| poly.outward))
                .collect();
            if normals.len() != 3
                || (0..3)
                    .any(|i| (i + 1..3).any(|j| normals[i].dot(normals[j]).abs() > tol.angular))
            {
                continue;
            }
            let edge = topo.edge(edges[0])?;
            let vid = if edge.start().index() == vertex {
                edge.start()
            } else {
                edge.end()
            };
            let normal = normals
                .into_iter()
                .fold(Vec3::new(0.0, 0.0, 0.0), |a, b| a + b)
                .normalize()?;
            reflex_caps.insert(
                vertex,
                (normal, dot_normal_point(normal, topo.vertex(vid)?.point())),
            );
        }
    }

    for &face_id in &shell_face_ids {
        // A curved face is never moved by the bevel — the checks above refused
        // every configuration that would need one re-trimmed — so it travels
        // verbatim: exact surface, curved edges, orientation, inner wires.
        let Some(poly) = face_polygons.get(&face_id.index()) else {
            push_face_spec(
                &mut result_specs,
                &mut result_spec_origins,
                FaceSpec::Existing {
                    face: face_id,
                    outer: None,
                },
                FaceSpecOrigin::Modified(face_id),
            );
            continue;
        };
        // A planar face none of whose corners the bevel disturbs is likewise
        // carried through whole rather than rebuilt from its corner positions,
        // which is the only way its holes survive at all.
        if !poly
            .vertex_ids
            .iter()
            .any(|v| vertex_chamfer_endpoints.contains(&v.index()))
        {
            push_face_spec(
                &mut result_specs,
                &mut result_spec_origins,
                FaceSpec::Existing {
                    face: face_id,
                    outer: None,
                },
                FaceSpecOrigin::Modified(face_id),
            );
            continue;
        }
        // This face's boundary is about to be rebuilt from corner positions,
        // which can only express straight chords.
        require_line_outer_wire(topo, face_id)?;
        let n = poly.positions.len();
        let mut new_verts: Vec<Point3> = Vec::with_capacity(n + target_set.len());
        let mut contacts = Vec::new();

        for i in 0..n {
            let prev_i = if i == 0 { n - 1 } else { i - 1 };
            let next_i = (i + 1) % n;

            // Edge before vertex i: wire_edge_ids[prev_i] connects V[prev_i]→V[i]
            // Edge after vertex i:  wire_edge_ids[i]      connects V[i]→V[next_i]
            let before_chamfered = target_set.contains(&poly.wire_edge_ids[prev_i].index());
            let after_chamfered = target_set.contains(&poly.wire_edge_ids[i].index());

            let pos = poly.positions[i];
            let prev_pos = poly.positions[prev_i];
            let next_pos = poly.positions[next_i];

            let at_chamfer_endpoint =
                vertex_chamfer_endpoints.contains(&poly.vertex_ids[i].index());

            let first = new_verts.len();
            let slide = |j: usize, toward: Point3, dist: f64| -> Result<Point3, OperationsError> {
                let dir = (toward - pos).normalize()?;
                let extend = extensions.contains(&(poly.vertex_ids[i], poly.wire_edge_ids[j]));
                Ok(pos + dir * if extend { -dist } else { dist })
            };
            match (before_chamfered, after_chamfered, at_chamfer_endpoint) {
                (false, false, false) => {
                    // No chamfer at this vertex — keep as-is.
                    new_verts.push(pos);
                }
                (false, false, true) => {
                    // Side face corner: the vertex is at a chamfered edge's
                    // endpoint, but neither of THIS face's edges is chamfered.
                    // It splits into two points, one along each of its edges.
                    //
                    // Each of those edges is shared with a face that is being
                    // bevelled, and that neighbour has already placed its own
                    // chamfer point along the same edge — at *its* setback. The
                    // split point has to land on top of it or the two faces stop
                    // sharing a boundary and the shell opens up. So each
                    // direction takes the setback of the face across that edge,
                    // which is what makes an asymmetric chamfer close.
                    let fallback = vertex_max_distance
                        .get(&poly.vertex_ids[i].index())
                        .copied()
                        .unwrap_or_else(|| distances.max_distance());
                    let side_dist = |wire_edge: EdgeId| -> f64 {
                        neighbour_setback(
                            wire_edge,
                            face_id,
                            poly.vertex_ids[i],
                            &vertex_chamfer_edges,
                            &edge_to_faces,
                            &distances,
                        )
                        .unwrap_or(fallback)
                    };

                    new_verts.push(slide(
                        prev_i,
                        prev_pos,
                        side_dist(poly.wire_edge_ids[prev_i]),
                    )?);
                    new_verts.push(slide(i, next_pos, side_dist(poly.wire_edge_ids[i]))?);
                }
                (true, false, _) => {
                    // Only the edge before is chamfered. Slide on the line to V[next].
                    let dist = distances.distance_for(
                        poly.wire_edge_ids[prev_i].index(),
                        face_id,
                        &edge_to_faces,
                    );
                    let c = slide(i, next_pos, dist)?;
                    new_verts.push(c);

                    record_chamfer_point(
                        &mut chamfer_data,
                        poly.wire_edge_ids[prev_i].index(),
                        poly.vertex_ids[i],
                        face_id,
                        c,
                    );
                }
                (false, true, _) => {
                    // Only the edge after is chamfered. Slide on the line to V[prev].
                    let dist = distances.distance_for(
                        poly.wire_edge_ids[i].index(),
                        face_id,
                        &edge_to_faces,
                    );
                    let c = slide(prev_i, prev_pos, dist)?;
                    new_verts.push(c);

                    record_chamfer_point(
                        &mut chamfer_data,
                        poly.wire_edge_ids[i].index(),
                        poly.vertex_ids[i],
                        face_id,
                        c,
                    );
                }
                (true, true, _) => {
                    // Both adjacent edges are chamfered. Compute a single
                    // intersection point where the two trim planes meet on
                    // this face, rather than two separate offset points.
                    let dist_after = distances.distance_for(
                        poly.wire_edge_ids[i].index(),
                        face_id,
                        &edge_to_faces,
                    );
                    let dist_before = distances.distance_for(
                        poly.wire_edge_ids[prev_i].index(),
                        face_id,
                        &edge_to_faces,
                    );

                    let dir_next = (next_pos - pos).normalize()?;
                    let dir_from_prev = (pos - prev_pos).normalize()?;

                    // Inward perpendiculars within the face plane.
                    // For CCW winding (matching outward normal), inward = n × d.
                    let p1 = poly.normal.cross(dir_next);
                    let p2 = poly.normal.cross(dir_from_prev);

                    let cos_angle = p1.dot(p2);
                    let denom = 1.0 + cos_angle;

                    let intersection = if denom.abs() < 1e-12 {
                        // Nearly antiparallel — fall back to midpoint.
                        let mid = Point3::new(
                            (prev_pos.x() + next_pos.x()) * 0.5,
                            (prev_pos.y() + next_pos.y()) * 0.5,
                            (prev_pos.z() + next_pos.z()) * 0.5,
                        );
                        let dir = (mid - pos).normalize()?;
                        let avg_dist = (dist_before + dist_after) * 0.5;
                        pos + dir * avg_dist
                    } else {
                        // General asymmetric case: find intersection of two
                        // offset lines in the face plane.
                        //
                        // Trim line from "after" edge: pos + dist_after * p1 + t * dir_next
                        // Trim line from "before" edge: pos + dist_before * p2 + s * (-dir_from_prev)
                        //
                        // Equating and solving in the 2D face-plane basis
                        // (p1, dir_next) vs (p2, dir_from_prev):
                        //
                        // For the symmetric case (dist_after == dist_before == d):
                        //   intersection = pos + d * (p1 + p2) / (1 + cos_angle)
                        //
                        // For asymmetric, we solve the 2×2 system directly.
                        // The offset vectors from `pos` are:
                        //   a = dist_after * p1 (point on after-trim-line)
                        //   b = dist_before * p2 (point on before-trim-line)
                        // The directions along the trim lines are:
                        //   u = dir_next (along after-edge direction)
                        //   v = -dir_from_prev (along before-edge direction, toward prev)
                        //
                        // We need: a + t*u = b + s*v
                        //   => t*u - s*v = b - a
                        //
                        // Using cross products (projected onto face normal) to solve:
                        let a = p1 * dist_after;
                        let b = p2 * dist_before;
                        let diff = b - a;
                        let v = dir_from_prev * (-1.0); // direction along before-trim-line

                        // t = (diff × v) · n / (u × v) · n
                        let u_cross_v = dir_next.cross(v);
                        let det = u_cross_v.dot(poly.normal);

                        if det.abs() < 1e-12 {
                            // Parallel trim lines — use weighted average.
                            pos + (a + b) * 0.5
                        } else {
                            let diff_cross_v = diff.cross(v);
                            let t = diff_cross_v.dot(poly.normal) / det;
                            pos + a + dir_next * t
                        }
                    };

                    if let Some(&(normal, d)) = reflex_caps.get(&poly.vertex_ids[i].index())
                        && (dot_normal_point(normal, intersection) - d).abs() > eps
                    {
                        let cut = |base: Point3,
                                   direction: Vec3|
                         -> Result<Point3, OperationsError> {
                            let denominator = normal.dot(direction);
                            if denominator.abs() <= tol.angular {
                                return Err(unsupported(
                                    "reflex chamfer cap is parallel to its trim line",
                                ));
                            }
                            Ok(base
                                + direction * ((d - dot_normal_point(normal, base)) / denominator))
                        };
                        let before = cut(pos + p2 * dist_before, -dir_from_prev)?;
                        let after = cut(pos + p1 * dist_after, dir_next)?;
                        new_verts.extend([before, after]);
                        record_chamfer_point(
                            &mut chamfer_data,
                            poly.wire_edge_ids[prev_i].index(),
                            poly.vertex_ids[i],
                            face_id,
                            before,
                        );
                        record_chamfer_point(
                            &mut chamfer_data,
                            poly.wire_edge_ids[i].index(),
                            poly.vertex_ids[i],
                            face_id,
                            after,
                        );
                        corner_data
                            .entry(poly.vertex_ids[i].index())
                            .or_default()
                            .extend([(face_id, before), (face_id, after)]);
                        continue;
                    }
                    new_verts.push(intersection);

                    // Record this point for both adjacent chamfered edges.
                    record_chamfer_point(
                        &mut chamfer_data,
                        poly.wire_edge_ids[i].index(),
                        poly.vertex_ids[i],
                        face_id,
                        intersection,
                    );
                    record_chamfer_point(
                        &mut chamfer_data,
                        poly.wire_edge_ids[prev_i].index(),
                        poly.vertex_ids[i],
                        face_id,
                        intersection,
                    );

                    // Track for corner triangle generation.
                    corner_data
                        .entry(poly.vertex_ids[i].index())
                        .or_default()
                        .push((face_id, intersection));
                }
            }
            if at_chamfer_endpoint && !extensions.is_empty() {
                contacts.extend(first..new_verts.len());
            }
        }

        if new_verts.len() < 3 {
            return Err(unsupported(format!(
                "the bevel collapses face {} to {} corner(s)",
                face_id.index(),
                new_verts.len()
            )));
        }
        // Every corner slid along an edge of the face, so the rebuilt boundary
        // must still lie on the face's own plane; the face therefore keeps its
        // surface exactly, rather than being handed a freshly derived one.
        let plane_d = dot_normal_point(poly.normal, poly.positions[0]);
        for p in &new_verts {
            if (dot_normal_point(poly.normal, *p) - plane_d).abs() > eps {
                return Err(unsupported(format!(
                    "re-trimming face {} against the bevel would pull it off its own \
                     plane",
                    face_id.index()
                )));
            }
        }
        require_clear_contacts(&new_verts, &contacts, eps)?;
        require_holes_clear_of_trim(topo, face_id, poly, &new_verts, eps)?;
        // Replacement outer wire; inner wires copied verbatim, holes and all.
        push_face_spec(
            &mut result_specs,
            &mut result_spec_origins,
            FaceSpec::Existing {
                face: face_id,
                outer: Some(new_verts),
            },
            FaceSpecOrigin::Modified(face_id),
        );
    }

    let mut twisted_bevel = false;
    for &edge_id in &filtered_edges {
        let data = chamfer_data.get(&edge_id.index()).ok_or_else(|| {
            crate::OperationsError::InvalidInput {
                reason: format!(
                    "failed to compute chamfer data for edge {}",
                    edge_id.index()
                ),
            }
        })?;

        let edge = topo.edge(edge_id)?;
        let v_start = edge.start();
        let v_end = edge.end();

        let face_list = &edge_to_faces[&edge_id.index()];
        let f1 = face_list[0];
        let f2 = face_list[1];

        let c1_start = data.get_point(f1, v_start)?;
        let c1_end = data.get_point(f1, v_end)?;
        let c2_start = data.get_point(f2, v_start)?;
        let c2_end = data.get_point(f2, v_end)?;

        // Build the chamfer quad. Prefer the structural answer: the bevel must
        // traverse its shared contact edge opposite to the rebuilt adjacent
        // face. This stays well-conditioned on a near-flat concave ridge where
        // the two outward normals nearly cancel. Fall back to the normal test
        // only if the positional spec no longer exposes that contact segment.
        let n1 = face_polygons[&f1.index()].outward;
        let n2 = face_polygons[&f2.index()].outward;
        let avg_normal = n1 + n2;

        let edge_a = c2_start - c1_start;
        let edge_b = c1_end - c1_start;
        let raw_normal = edge_a.cross(edge_b);

        let f1_spec = result_spec_origins
            .iter()
            .zip(&result_specs)
            .find_map(|(origin, spec)| {
                matches!(origin, FaceSpecOrigin::Modified(source) if *source == f1).then_some(spec)
            });
        let f1_runs_start_to_end =
            f1_spec.is_some_and(|spec| has_directed_segment(spec, c1_start, c1_end, eps));
        let f1_runs_end_to_start =
            f1_spec.is_some_and(|spec| has_directed_segment(spec, c1_end, c1_start, eps));
        // Preserve the fork's fail-closed convex modifier contract. The
        // structural repair is specific to concave notches; convex and
        // unclassified edges keep the established normal-based winding and
        // its existing validation refusal where that construction is unsound.
        let edge_is_concave = convexity_by_edge.get(&edge_id.index()) == Some(&false);
        let use_raw_winding = if edge_is_concave && f1_runs_start_to_end {
            true
        } else if edge_is_concave && f1_runs_end_to_start {
            false
        } else {
            raw_normal.dot(avg_normal) >= 0.0
        };

        let quad = if use_raw_winding {
            vec![c1_start, c2_start, c2_end, c1_end]
        } else {
            vec![c1_start, c1_end, c2_end, c2_start]
        };
        // The boundary order above is constrained by shared-edge traversal,
        // while the plane normal is constrained by which side is outside the
        // solid. Those are independent on a concave edge: forcing the surface
        // normal to follow the structurally correct wire points it into the
        // material and corrupts signed volume by the whole bevel-face prism.
        let normal = if raw_normal.dot(avg_normal) >= 0.0 {
            raw_normal.normalize()?
        } else {
            (-raw_normal).normalize()?
        };

        // Three corners determine this plane. A closed shell alone cannot
        // certify the fourth, especially on multiply trimmed supports where
        // extending a rim through other boundaries is not qualified here.
        if filtered_edges.len() == 1 && normal.dot(c2_end - c1_start).abs() > eps {
            twisted_bevel = true;
        }
        if !extensions.is_empty() {
            require_clear_extension(
                topo,
                &result_specs,
                &face_polygons,
                [
                    topo.vertex(v_start)?.point(),
                    topo.vertex(v_end)?.point(),
                    c1_start,
                    c1_end,
                    c2_start,
                    c2_end,
                ],
                normal,
                eps,
            )?;
        }
        let d = dot_normal_point(normal, quad[0]);
        push_face_spec(
            &mut result_specs,
            &mut result_spec_origins,
            FaceSpec::Planar {
                vertices: quad,
                normal,
                d,
                inner_wires: vec![],
            },
            FaceSpecOrigin::Generated(vec![f1, f2]),
        );
    }

    // At each original vertex where ALL adjacent edges are chamfered,
    // the trim-plane intersections from each face create a polygonal gap
    // (triangle for box vertices, k-gon for degree-k vertices).
    for (vid, entries) in corner_data {
        // Only create a corner face if ALL faces at this vertex contributed
        // (i.e. all edges at this vertex are chamfered).
        let expected = vertex_face_count.get(&vid).copied().unwrap_or(0);
        let contributors: BTreeSet<_> = entries.iter().map(|(face, _)| *face).collect_btree_set();
        if contributors.len() != expected || entries.len() < 3 {
            continue;
        }

        // Which way is out, taken from the faces that meet at this corner
        // rather than from the body's centroid: a corner of a pocket faces
        // into the cavity, and a centroid cannot tell that apart from a
        // corner of the block. Each face contributes its outward normal, so
        // reversed faces point the patch the right way round.
        let outward = contributors
            .iter()
            .fold(Vec3::new(0.0, 0.0, 0.0), |acc, fid| {
                acc + face_polygons[&fid.index()].outward
            })
            .normalize()
            .map_err(|_| {
                unsupported(format!(
                    "the faces meeting at corner {vid} face in opposing directions, so \
                     the corner patch closing the bevels there has no outward side"
                ))
            })?;

        // For a triangle (3 entries), compute the normal and ensure it agrees
        // with the outward direction worked out above.
        let pts: Vec<Point3> = entries.iter().map(|(_, p)| *p).collect();
        let e1 = pts[1] - pts[0];
        let e2 = pts[2] - pts[0];
        let tri_normal = e1.cross(e2);

        let mut corner_verts: Vec<Point3> = if tri_normal.dot(outward) >= 0.0 {
            pts
        } else {
            let mut rev = pts;
            rev.reverse();
            rev
        };

        // For k > 3 corner faces, sort by angle around the outward axis.
        if corner_verts.len() > 3 {
            let center = Point3::new(
                corner_verts.iter().map(|p| p.x()).sum::<f64>() / corner_verts.len() as f64,
                corner_verts.iter().map(|p| p.y()).sum::<f64>() / corner_verts.len() as f64,
                corner_verts.iter().map(|p| p.z()).sum::<f64>() / corner_verts.len() as f64,
            );
            // Pick a reference direction in the corner face plane.
            let ref_dir = (corner_verts[0] - center)
                .normalize()
                .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
            let binormal = outward.cross(ref_dir);
            corner_verts.compact_sort_by(|a, b| {
                let da = *a - center;
                let db = *b - center;
                let angle_a = da.dot(binormal).atan2(da.dot(ref_dir));
                let angle_b = db.dot(binormal).atan2(db.dot(ref_dir));
                angle_a
                    .partial_cmp(&angle_b)
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            // Re-check winding after sort.
            let se1 = corner_verts[1] - corner_verts[0];
            let se2 = corner_verts[2] - corner_verts[0];
            if se1.cross(se2).dot(outward) < 0.0 {
                corner_verts.reverse();
            }
        }

        let cn = {
            let ce1 = corner_verts[1] - corner_verts[0];
            let ce2 = corner_verts[2] - corner_verts[0];
            ce1.cross(ce2)
                .normalize()
                .unwrap_or(Vec3::new(0.0, 0.0, 1.0))
        };
        let cd = dot_normal_point(cn, corner_verts[0]);
        // Newly minted geometry: a corner patch is a fresh polygon spanning
        // the gap the bevels leave, so it has no hole to carry.
        push_face_spec(
            &mut result_specs,
            &mut result_spec_origins,
            FaceSpec::Planar {
                vertices: corner_verts,
                normal: cn,
                d: cd,
                inner_wires: vec![],
            },
            FaceSpecOrigin::Generated(entries.iter().map(|(face, _)| *face).collect()),
        );
    }

    let assembly = assemble_solid_mixed_with_history(topo, &result_specs, tol)?;
    finish_chamfer(
        topo,
        solid,
        assembly,
        result_spec_origins,
        before,
        ChamferChecks {
            all_convex,
            all_concave,
            twisted_bevel,
        },
    )
}

struct ChamferChecks {
    all_convex: bool,
    all_concave: bool,
    twisted_bevel: bool,
}

fn finish_chamfer(
    topo: &mut Topology,
    solid: SolidId,
    assembly: crate::boolean::assembly::MixedAssemblyResult,
    result_spec_origins: Vec<FaceSpecOrigin>,
    before: f64,
    checks: ChamferChecks,
) -> Result<(SolidId, BlendFaceOrigins), OperationsError> {
    let result = assembly.solid;
    let ChamferChecks {
        all_convex,
        all_concave,
        twisted_bevel,
    } = checks;

    analytic_tools::normalize_new_planar_wires(topo, solid, result)?;

    let report = crate::validate::validate_solid(topo, result)?;
    if !report.is_valid() {
        let detail: Vec<&str> = report
            .issues
            .iter()
            .filter(|i| i.severity == crate::validate::Severity::Error)
            .map(|i| i.description.as_str())
            .collect();
        return Err(unsupported(format!(
            "chamfered shell failed validation ({})",
            detail.join("; ")
        )));
    }
    // Keep the existing structural diagnostics ahead of the geometry check.
    if twisted_bevel {
        return Err(unsupported("the bevel contacts are not coplanar"));
    }
    // A shell can pass the structural checks and still be turned inside out,
    // and a chamfer that comes back no smaller than its input did not cut a
    // bevel — it folded, or it filled something in.
    let after = crate::measure::solid_volume(topo, result, VOLUME_DEFLECTION)?;
    if !after.is_finite() || after <= 0.0 {
        return Err(unsupported(format!(
            "chamfered shell encloses no volume ({after}); the bevel turned the body \
             inside out"
        )));
    }
    if all_convex && after >= before {
        return Err(unsupported(format!(
            "a chamfer removes material, but the result encloses {after} against the \
             input's {before}"
        )));
    }
    if all_concave && after <= before {
        return Err(unsupported(format!(
            "a chamfer on concave edges adds material, but the result encloses {after} \
             against the input's {before}"
        )));
    }

    let mut face_origins = BlendFaceOrigins::default();
    let mut named: HashSet<usize> = HashSet::new();
    let mut modified_presence: HashMap<usize, (FaceId, bool)> = HashMap::new();
    for (origin, face) in result_spec_origins.iter().zip(&assembly.faces_by_spec) {
        if let FaceSpecOrigin::Modified(source) = origin {
            modified_presence
                .entry(source.index())
                .and_modify(|(_, present)| *present |= face.is_some())
                .or_insert_with(|| (*source, face.is_some()));
        }
        let Some(face) = face else { continue };
        named.insert(face.index());
        match origin {
            FaceSpecOrigin::Modified(source) => face_origins.survived.push((*source, *face)),
            FaceSpecOrigin::Generated(sources) => {
                let mut sources = sources.clone();
                sources.compact_sort_by_key(|source| source.index());
                sources.dedup();
                if sources.is_empty() {
                    face_origins.created_unattributed.push(*face);
                } else {
                    face_origins.created.push((*face, sources));
                }
            }
        }
    }
    face_origins.deleted = modified_presence
        .into_values()
        .filter_map(|(source, present)| (!present).then_some(source))
        .collect();
    face_origins
        .deleted
        .compact_sort_by_key(|source| source.index());
    for face in remus_topology::explorer::solid_faces(topo, result)? {
        if !named.contains(&face.index()) {
            face_origins.created_unattributed.push(face);
        }
    }

    Ok((result, face_origins))
}

/// All ridges of the qualified body are convex. Follow each pick in both
/// directions, taking only the nearest continuation at each vertex. Track
/// directions separately since the nearest choice need not be reciprocal.
fn chain_assignments(
    topo: &Topology,
    incident: &BTreeMap<VertexId, Vec<(EdgeId, Vec3)>>,
    picks: &[EdgeId],
    distances: &[f64],
) -> Result<BTreeMap<EdgeId, f64>, OperationsError> {
    let mut assigned = BTreeMap::<EdgeId, f64>::new();
    let mut walked = BTreeSet::new();
    let limit = (std::f64::consts::PI / 36.0).cos();
    for (&pick, &distance) in picks.iter().zip(distances) {
        let mut pending = vec![(pick, None)];
        while let Some((id, from)) = pending.pop() {
            if let Some(previous) = assigned.insert(id, distance)
                && previous.to_bits() != distance.to_bits()
            {
                return Err(OperationsError::InvalidInput {
                    reason: "conflicting distances on one chamfer chain".into(),
                });
            }
            let edge = topo.edge(id)?;
            let direction = (topo.vertex(edge.end())?.point() - topo.vertex(edge.start())?.point())
                .normalize()?;
            for (vertex, incoming) in [(edge.start(), -direction), (edge.end(), direction)] {
                if from == Some(vertex) || !walked.insert((id, vertex)) {
                    continue;
                }
                if let Some((next, _)) = incident[&vertex]
                    .iter()
                    .map(|&(edge, dir)| (edge, incoming.dot(dir)))
                    .filter(|&(_, cosine)| cosine >= limit)
                    .max_by(|a, b| a.1.total_cmp(&b.1))
                {
                    pending.push((next, Some(vertex)));
                }
            }
        }
    }
    Ok(assigned)
}

/// One original ridge (possibly split between the same pair of planes).
/// Measure from a point on it so a distant placement cancels locally.
struct RidgeCut {
    origin: Point3,
    normal: Vec3,
    depth: f64,
    distance: f64,
    vertices: BTreeSet<VertexId>,
}

impl RidgeCut {
    fn signed(&self, point: Point3) -> f64 {
        self.normal.dot(point - self.origin) + self.depth
    }

    /// Clip a convex polygon and collect its intersections with the cutting
    /// plane. Endpoints on the plane belong to both the polygon and the cap.
    fn clip(
        &self,
        polygon: &mut Vec<Point3>,
        cap: &mut Vec<Point3>,
        eps: f64,
    ) -> Result<(), OperationsError> {
        let mut kept = Vec::new();
        for (i, &a) in polygon.iter().enumerate() {
            let b = polygon[(i + 1) % polygon.len()];
            let da = self.signed(a);
            let db = self.signed(b);
            if da <= eps {
                kept.push(a);
                if da.abs() <= eps {
                    cap.push(a);
                }
            }
            if (da > eps && db < -eps) || (db > eps && da < -eps) {
                // Interpolate from the same endpoint on both wire uses.
                let p = if da > eps {
                    a + (b - a) * (da / (da - db))
                } else {
                    b + (a - b) * (db / (db - da))
                };
                kept.push(p);
                cap.push(p);
            }
        }
        if kept.len() < 3 {
            return Err(unsupported("a chamfer would consume a face"));
        }
        *polygon = kept;
        Ok(())
    }

    fn order_cap(&self, points: Vec<Point3>, eps: f64) -> Result<Vec<Point3>, OperationsError> {
        let mut cap = Vec::new();
        for p in points {
            if !cap.iter().any(|&q: &Point3| (p - q).length() <= eps) {
                cap.push(p);
            }
        }
        if cap.len() < 3 {
            return Err(unsupported("a chamfer has no resolved bevel face"));
        }
        let (u, v) = plane_basis(self.normal)?;
        let center = cap
            .iter()
            .fold(Vec3::new(0.0, 0.0, 0.0), |sum, &p| sum + (p - self.origin))
            * (cap.len() as f64).recip();
        let angle = |p: Point3| {
            let r = (p - self.origin) - center;
            v.dot(r).atan2(u.dot(r))
        };
        cap.compact_sort_by(|a, b| angle(*a).total_cmp(&angle(*b)));
        Ok(cap)
    }
}

/// Intersect the original body with the bevel half-spaces. A single polygon
/// per carrier suffices only for a convex shell with no inner wires.
#[allow(clippy::too_many_lines)]
fn chain_bevels(
    topo: &Topology,
    faces: &[FaceId],
    polygons: &HashMap<usize, FacePolygon>,
    adjacency: &HashMap<usize, Vec<FaceId>>,
    picks: &[EdgeId],
    distances: &[f64],
    tol: Tolerance,
) -> Result<(Vec<FaceSpec>, Vec<FaceSpecOrigin>), OperationsError> {
    let eps = tol.linear;
    if picks.iter().any(|e| !adjacency.contains_key(&e.index())) {
        return Err(OperationsError::InvalidInput {
            reason: "picked edge is not on the chamfered solid".into(),
        });
    }
    let mut incident = BTreeMap::<VertexId, Vec<(EdgeId, Vec3)>>::new();
    let mut supports = BTreeMap::new();
    let mut boundaries = Vec::new();
    for &face in faces {
        require_line_outer_wire(topo, face)?;
        let poly = &polygons[&face.index()];
        if poly.positions.len() < 3
            || polygons
                .values()
                .flat_map(|p| &p.positions)
                .any(|&p| poly.outward.dot(p - poly.positions[0]) > eps)
        {
            return Err(unsupported(
                "independent chamfers require convex planar supports",
            ));
        }
        boundaries.push(poly.positions.clone());
        for &id in &poly.wire_edge_ids {
            if supports.contains_key(&id) {
                continue;
            }
            let [a, b] = adjacency[&id.index()][..] else {
                return Err(unsupported("independent chamfers require manifold ridges"));
            };
            let n1 = polygons[&a.index()].outward;
            let n2 = polygons[&b.index()].outward;
            if n1.cross(n2).length() <= tol.angular {
                return Err(unsupported("parallel supports do not define a sharp ridge"));
            }
            supports.insert(id, [a, b]);
            let edge = topo.edge(id)?;
            let dir = (topo.vertex(edge.end())?.point() - topo.vertex(edge.start())?.point())
                .normalize()?;
            incident.entry(edge.start()).or_default().push((id, dir));
            incident.entry(edge.end()).or_default().push((id, -dir));
        }
    }
    let mut cuts = BTreeMap::new();
    for (id, distance) in chain_assignments(topo, &incident, picks, distances)? {
        let edge = topo.edge(id)?;
        let [a, b] = supports[&id];
        let n1 = polygons[&a.index()].outward.normalize()?;
        let n2 = polygons[&b.index()].outward.normalize()?;
        // The unit bisector projects onto either support with length
        // sin(angle(n1,n2)/2). This gives the true perpendicular setback.
        let depth = distance * ((n1 - n2).length() * 0.5);
        let cut = cuts.entry([a, b]).or_insert(RidgeCut {
            origin: topo.vertex(edge.start())?.point(),
            normal: (n1 + n2).normalize()?,
            depth,
            distance,
            vertices: BTreeSet::new(),
        });
        if depth <= eps || depth.to_bits() != cut.depth.to_bits() {
            return Err(unsupported("unresolved or inconsistent ridge setback"));
        }
        cut.vertices.extend([edge.start(), edge.end()]);
    }

    for (i, cut) in cuts.values().enumerate() {
        // Require the plane to separate just the selected ridge from all
        // other original vertices. This also excludes an overrun of either
        // support at an oblique end.
        for &id in incident.keys() {
            if !cut.vertices.contains(&id) && cut.signed(topo.vertex(id)?.point()) >= -eps {
                return Err(OperationsError::InvalidInput {
                    reason: "chamfer setback reaches a non-ridge vertex".into(),
                });
            }
        }
        for (other, boundary) in cuts.values().take(i).zip(&boundaries[faces.len()..]) {
            if cut.vertices.is_disjoint(&other.vertices)
                && boundary.iter().any(|&p| cut.signed(p) >= -eps)
            {
                return Err(OperationsError::InvalidInput {
                    reason: "nonincident chamfers collide".into(),
                });
            }
        }
        let mut cap = Vec::new();
        for boundary in &mut boundaries {
            cut.clip(boundary, &mut cap, eps)?;
        }
        boundaries.push(cut.order_cap(cap, eps)?);
    }
    let mut specs = Vec::new();
    let mut origins = Vec::new();
    for (&face, boundary) in faces.iter().zip(boundaries.drain(..faces.len())) {
        push_face_spec(
            &mut specs,
            &mut origins,
            FaceSpec::Existing {
                face,
                outer: Some(boundary),
            },
            FaceSpecOrigin::Modified(face),
        );
    }
    for ((pair, cut), boundary) in cuts.iter().zip(boundaries) {
        // A small residual at a shallow dihedral can still place the
        // contact far from its requested offset. Check both actual rails.
        let tangent = polygons[&pair[0].index()]
            .outward
            .cross(polygons[&pair[1].index()].outward)
            .normalize()?;
        if boundary.iter().any(|&p| cut.signed(p).abs() > eps) {
            return Err(unsupported("chamfer vertices left their cutting plane"));
        }
        for id in pair {
            let poly = &polygons[&id.index()];
            let mut contacts = boundary
                .iter()
                .filter(|&&p| poly.outward.dot(p - poly.positions[0]).abs() <= eps);
            if contacts.clone().count() < 2
                || contacts
                    .any(|&p| ((p - cut.origin).cross(tangent).length() - cut.distance).abs() > eps)
            {
                return Err(unsupported("chamfer lost a support contact"));
            }
        }
        push_face_spec(
            &mut specs,
            &mut origins,
            FaceSpec::Planar {
                normal: cut.normal,
                d: dot_normal_point(cut.normal, cut.origin) - cut.depth,
                vertices: boundary,
                inner_wires: Vec::new(),
            },
            FaceSpecOrigin::Generated(pair.to_vec()),
        );
    }
    Ok((specs, origins))
}

/// Per-face polygon data collected from the solid.
struct FacePolygon {
    vertex_ids: Vec<VertexId>,
    positions: Vec<Point3>,
    /// The `EdgeId` for each wire edge: `wire_edge_ids[i]` connects
    /// `vertex_ids[i]` to `vertex_ids[(i+1) % n]`.
    wire_edge_ids: Vec<EdgeId>,
    /// The face's stored surface normal, independent of face reversal.
    normal: Vec3,
    /// The face's outward normal — [`Self::normal`] flipped when the face is
    /// reversed. What the bevel has to face away from.
    outward: Vec3,
}

impl FacePolygon {
    /// At a reflex corner, following the neighbouring edge heads *out* of
    /// the support across the selected rim. Its extension intersects the
    /// inward trim instead. Use the wire's own winding: a Boolean can
    /// reverse the face and an extrusion can start with a clockwise wire.
    fn rim_extensions(
        &self,
        rim: EdgeId,
        extensions: &mut BTreeSet<(VertexId, EdgeId)>,
        tol: Tolerance,
    ) -> Result<(), OperationsError> {
        let Some(i) = self.wire_edge_ids.iter().position(|&edge| edge == rim) else {
            return Err(unsupported("the rim is missing from its support"));
        };
        let n = self.positions.len();
        let j = (i + 1) % n;
        let prev = (i + n - 1) % n;
        let wire_normal = if crate::winding::is_cw_winding(&self.positions, &self.normal) {
            -self.normal
        } else {
            self.normal
        };
        let inward = wire_normal.cross((self.positions[j] - self.positions[i]).normalize()?);
        for (end, other, side) in [(i, prev, prev), (j, (j + 1) % n, j)] {
            let along = (self.positions[other] - self.positions[end]).normalize()?;
            if inward.dot(along) < -tol.angular {
                extensions.insert((self.vertex_ids[end], self.wire_edge_ids[side]));
            }
        }
        Ok(())
    }
}

/// Bounding-box diagonal over every planar face corner, used to scale the
/// "is this point still on that plane" slack with the model.
fn model_span(face_polygons: &HashMap<usize, FacePolygon>) -> f64 {
    let mut bounds: Option<(Point3, Point3)> = None;
    for poly in face_polygons.values() {
        for &p in &poly.positions {
            bounds = Some(match bounds {
                None => (p, p),
                Some((lo, hi)) => (
                    Point3::new(lo.x().min(p.x()), lo.y().min(p.y()), lo.z().min(p.z())),
                    Point3::new(hi.x().max(p.x()), hi.y().max(p.y()), hi.z().max(p.z())),
                ),
            });
        }
    }
    bounds.map_or(0.0, |(lo, hi)| (hi - lo).length())
}

/// Refuse a face whose boundary the bevel must rebuild when that boundary is
/// not made of straight edges to begin with.
///
/// The rebuild describes a wire as a list of corner positions, so the
/// assembler can only mint chords between them; an arc in the boundary would
/// come back flattened.
fn require_line_outer_wire(topo: &Topology, fid: FaceId) -> Result<(), OperationsError> {
    let wire = topo.face(fid)?.outer_wire();
    for oe in topo.wire(wire)?.edges() {
        if !matches!(topo.edge(oe.edge())?.curve(), EdgeCurve::Line) {
            return Err(unsupported(format!(
                "the chamfer has to rebuild the boundary of face {}, which carries a \
                 curved edge; re-trimming a curved boundary against the bevel is not \
                 implemented",
                fid.index()
            )));
        }
    }
    Ok(())
}

/// The points of `wire`, sampling any closed curve edge.
///
/// A drilled hole's rim is a single closed circle edge whose start and end are
/// the same vertex — one position. Testing that one point against the trimmed
/// boundary would say nothing about the rest of the circle, so closed curves
/// are sampled the way the boolean pipeline samples them.
fn wire_points(topo: &Topology, wire: WireId) -> Result<Vec<Point3>, OperationsError> {
    let mut pts = Vec::new();
    for oe in topo.wire(wire)?.edges() {
        let edge = topo.edge(oe.edge())?;
        let closed = edge.start() == edge.end()
            && matches!(
                edge.curve(),
                EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) | EdgeCurve::NurbsCurve(_)
            );
        if closed {
            pts.extend(crate::boolean::sample_edge_curve(
                edge.curve(),
                HOLE_SAMPLES,
            ));
        } else {
            pts.push(topo.vertex(oe.oriented_start(edge))?.point());
        }
    }
    Ok(pts)
}

/// An orthonormal basis of the plane with normal `n`.
fn plane_basis(n: Vec3) -> Result<(Vec3, Vec3), OperationsError> {
    let seed = if n.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let u = n.cross(seed).normalize()?;
    Ok((u, n.cross(u)))
}

/// Whether `p` is inside the closed polygon `poly` by the even-odd rule.
fn point_in_polygon(p: (f64, f64), poly: &[(f64, f64)]) -> bool {
    let mut inside = false;
    let n = poly.len();
    for i in 0..n {
        let (xi, yi) = poly[i];
        let (xj, yj) = poly[(i + n - 1) % n];
        if (yi > p.1) != (yj > p.1) {
            let t = (p.1 - yi) / (yj - yi);
            if p.0 < t.mul_add(xj - xi, xi) {
                inside = !inside;
            }
        }
    }
    inside
}

/// Whether the closed segments `a[i]→a[i+1]` and `b[j]→b[j+1]` ever cross.
fn polylines_cross(a: &[(f64, f64)], b: &[(f64, f64)]) -> bool {
    let cross = |o: (f64, f64), p: (f64, f64), q: (f64, f64)| {
        (p.0 - o.0).mul_add(q.1 - o.1, -((p.1 - o.1) * (q.0 - o.0)))
    };
    let straddles = |p1, p2, q1, q2| {
        let d1 = cross(q1, q2, p1);
        let d2 = cross(q1, q2, p2);
        let d3 = cross(p1, p2, q1);
        let d4 = cross(p1, p2, q2);
        ((d1 > 0.0) != (d2 > 0.0)) && ((d3 > 0.0) != (d4 > 0.0))
    };
    for i in 0..a.len() {
        let (p1, p2) = (a[i], a[(i + 1) % a.len()]);
        for j in 0..b.len() {
            let (q1, q2) = (b[j], b[(j + 1) % b.len()]);
            if straddles(p1, p2, q1, q2) {
                return true;
            }
        }
    }
    false
}

/// The endpoint length test cannot see a bay cutting across the new rim.
/// Check only the segments incident to the new contacts (constant in
/// number for a lone bevel) against non-neighbours in this outer wire.
fn require_clear_contacts(
    points: &[Point3],
    contacts: &[usize],
    eps: f64,
) -> Result<(), OperationsError> {
    let n = points.len();
    for &contact in contacts {
        for i in [(contact + n - 1) % n, contact] {
            let next = (i + 1) % n;
            for j in 0..n {
                let end = (j + 1) % n;
                if i == j || next == j || end == i {
                    continue;
                }
                let (gap, _, _) = remus_geometry::extrema::segment_segment_distance(
                    points[i],
                    points[next],
                    points[j],
                    points[end],
                );
                if !gap.is_finite() || gap <= eps {
                    return Err(unsupported("the extended bevel crosses the face boundary"));
                }
            }
        }
    }
    Ok(())
}

/// A blind pocket can enter the bevel between the contact wires. The convex
/// hull of the old edge and the four contacts encloses the entire wedge.
/// A face carried over verbatim must be provably separate from that hull,
/// otherwise leave the intersection and re-trimming to the analytic cut.
fn require_clear_extension(
    topo: &Topology,
    specs: &[FaceSpec],
    polygons: &HashMap<usize, FacePolygon>,
    wedge: [Point3; 6],
    normal: Vec3,
    eps: f64,
) -> Result<(), OperationsError> {
    let reach = remus_math::aabb::Aabb3::from_points(wedge).expanded(eps);
    for spec in specs {
        let FaceSpec::Existing { face, outer: None } = spec else {
            continue;
        };
        if let Ok(Some(bounds)) = crate::blend_ops::face_containment_box(topo, *face)
            && !reach.intersects(bounds)
        {
            continue;
        }
        // Overlapping boxes need not mean contact. Only a straight-edged
        // planar face is enclosed by the hull of its outer vertices.
        if let Some(poly) = polygons.get(&face.index())
            && require_line_outer_wire(topo, *face).is_ok()
            && wedge_separated_from_polygon(
                &wedge,
                normal,
                poly.normal,
                poly.positions.iter().copied(),
                eps,
            )
        {
            continue;
        }
        return Err(unsupported(format!(
            "cannot establish clearance between the extended bevel and face {}",
            face.index()
        )));
    }
    Ok(())
}

/// Test separating axes in the part's frame. Every candidate has to
/// separate *all* vertices of the two hulls by more than the linear tolerance.
/// An inconclusive search only declines the bevel.
fn wedge_separated_from_polygon(
    wedge: &[Point3; 6],
    bevel: Vec3,
    face_normal: Vec3,
    vertices: impl Iterator<Item = Point3> + Clone,
    eps: f64,
) -> bool {
    let differences = vertices.flat_map(|v| wedge.iter().map(move |&p| v - p));
    let separates = |direction: Vec3| {
        let Ok(axis) = direction.normalize() else {
            return false;
        };
        [axis, -axis]
            .into_iter()
            .any(|axis| differences.clone().all(|d| axis.dot(d) > eps))
    };
    let [start, end, a, b, c, d] = *wedge;
    let rim = end - start;
    // The gap may run along the rim, even when the world boxes overlap.
    // Also test the face, bevel, both supports and both (possibly skew) ends.
    if [
        rim,
        face_normal,
        bevel,
        rim.cross(a - start),
        rim.cross(c - start),
        (a - start).cross(c - start),
        (b - end).cross(d - end),
    ]
    .into_iter()
    .any(separates)
    {
        return true;
    }
    // A separating axis from a skew edge pair is perpendicular to one
    // of these nine edges. Find one candidate per edge, regardless of
    // how many distinct directions occur in the polygon.
    let edges = [
        rim,
        b - a,
        d - c,
        a - start,
        c - start,
        c - a,
        b - end,
        d - end,
        d - b,
    ];
    edges
        .into_iter()
        .filter_map(|edge| perpendicular_candidate(edge, differences.clone(), eps))
        .any(separates)
}

/// In the plane normal to `edge`, each vertex difference `d` allows
/// directions within acos(eps / |projected d|) of its projection. Measure
/// angles from the first projection. Its open half-circle excludes the
/// angle wrap, so each constraint clips a single interval. Only the caller's
/// original 3D dot-product check can certify the resulting direction.
fn perpendicular_candidate(
    edge: Vec3,
    differences: impl Iterator<Item = Vec3> + Clone,
    eps: f64,
) -> Option<Vec3> {
    use std::f64::consts::FRAC_PI_2;

    let edge = edge.normalize().ok()?;
    // With a nearly parallel seed, normalizing the first cross product
    // amplifies its axial roundoff. Project the seed onto the normal plane
    // first, then build both unit axes from well-separated directions.
    let transverse = edge.cross(differences.clone().next()?);
    let x = transverse.cross(edge).normalize().ok()?;
    let y = edge.cross(x);
    let (mut low, mut high) = (-FRAC_PI_2, FRAC_PI_2);
    for d in differences {
        let (u, v) = (x.dot(d), y.dot(d));
        let radius = u.hypot(v);
        if !radius.is_finite() || radius <= eps {
            return None;
        }
        let centre = v.atan2(u);
        let half = (eps / radius).acos();
        low = low.max(centre - half);
        high = high.min(centre + half);
        if low >= high {
            return None;
        }
    }
    let (sin, cos) = ((low + high) * 0.5).sin_cos();
    Some(x * cos + y * sin)
}

/// Refuse a bevel that would cut into a hole in the face it trims.
///
/// The rebuilt face keeps its inner wires verbatim, which is only honest while
/// those holes still fit inside the trimmed boundary. A setback wide enough to
/// reach a bore would leave the rim floating across the new edge — a face
/// whose hole is no longer in it. That has no exact construction here, so it
/// is named rather than approximated.
fn require_holes_clear_of_trim(
    topo: &Topology,
    face_id: FaceId,
    poly: &FacePolygon,
    new_outer: &[Point3],
    eps: f64,
) -> Result<(), OperationsError> {
    let inner = topo.face(face_id)?.inner_wires().to_vec();
    if inner.is_empty() {
        return Ok(());
    }
    let (u, v) = plane_basis(poly.normal)?;
    let flatten = |p: Point3| (dot_normal_point(u, p), dot_normal_point(v, p));
    let outer2: Vec<(f64, f64)> = new_outer.iter().map(|&p| flatten(p)).collect();

    for (slot, &wid) in inner.iter().enumerate() {
        let pts = wire_points(topo, wid)?;
        let inner2: Vec<(f64, f64)> = pts.iter().map(|&p| flatten(p)).collect();
        if inner2.len() < 3 {
            continue;
        }
        let escaped = inner2.iter().any(|p| !point_in_polygon(*p, &outer2));
        if escaped || polylines_cross(&inner2, &outer2) {
            return Err(unsupported(format!(
                "the bevel cuts into inner wire {slot} of face {}; the setback reaches \
                 the hole, so the trimmed face can no longer carry it",
                face_id.index()
            )));
        }
        // A hole that merely grazes the new boundary is no better: the rim and
        // the trimmed edge would land on top of each other.
        let touching = inner2.iter().any(|p| {
            (0..outer2.len()).any(|i| {
                point_segment_distance(*p, outer2[i], outer2[(i + 1) % outer2.len()]) <= eps
            })
        });
        if touching {
            return Err(unsupported(format!(
                "the bevel lands on inner wire {slot} of face {}; the trimmed boundary \
                 and the hole's rim coincide",
                face_id.index()
            )));
        }
    }
    Ok(())
}

/// Distance from `p` to the segment `a`–`b`.
fn point_segment_distance(p: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let len_sq = dx.mul_add(dx, dy * dy);
    let t = if len_sq <= f64::MIN_POSITIVE {
        0.0
    } else {
        (((p.0 - a.0) * dx + (p.1 - a.1) * dy) / len_sq).clamp(0.0, 1.0)
    };
    let (qx, qy) = (t.mul_add(dx, a.0), t.mul_add(dy, a.1));
    (p.0 - qx).hypot(p.1 - qy)
}

/// The setback that governs how far a side-face corner travels along one of
/// its own edges.
///
/// `wire_edge` is an edge of `this_face` running out of `vertex`, and `vertex`
/// is the endpoint of some chamfered edge. The face on the far side of
/// `wire_edge` is the one being bevelled there, so its setback is the distance
/// the split point must travel to meet the chamfer point that face placed on
/// the same edge.
///
/// Returns `None` when the answer would be a guess: more than one chamfered
/// edge meeting the vertex (so which bevel governs is ambiguous), or a
/// non-manifold wire edge. Callers fall back to the previous behaviour there.
fn neighbour_setback(
    wire_edge: EdgeId,
    this_face: FaceId,
    vertex: VertexId,
    vertex_chamfer_edges: &HashMap<usize, Vec<EdgeId>>,
    edge_to_faces: &HashMap<usize, Vec<FaceId>>,
    distances: &ChamferDistances,
) -> Option<f64> {
    let chamfered = vertex_chamfer_edges.get(&vertex.index())?;
    let [chamfered_edge] = chamfered.as_slice() else {
        return None;
    };

    let faces = edge_to_faces.get(&wire_edge.index())?;
    let [a, b] = faces.as_slice() else {
        return None;
    };
    let neighbour = if *a == this_face {
        *b
    } else if *b == this_face {
        *a
    } else {
        return None;
    };

    Some(distances.distance_for(chamfered_edge.index(), neighbour, edge_to_faces))
}

/// How far a face vertex slides along each of its two incident wire edges.
///
/// Mirrors the offsetting arms in [`chamfer_core`] one-for-one, so the check
/// stays true to what the builder will actually do.
#[derive(Debug, Clone, Copy, Default)]
struct VertexSlide {
    /// Distance travelled toward the previous vertex, i.e. consumed from the
    /// wire edge entering this vertex.
    toward_prev: f64,
    /// Distance travelled toward the next vertex, i.e. consumed from the wire
    /// edge leaving this vertex.
    toward_next: f64,
}

/// Shared lookups for the setback fit check.
struct SetbackCheck<'a> {
    edge_to_faces: &'a HashMap<usize, Vec<FaceId>>,
    target_set: &'a HashSet<usize>,
    distances: &'a ChamferDistances,
    vertex_chamfer_endpoints: &'a HashSet<usize>,
    vertex_max_distance: &'a HashMap<usize, f64>,
    vertex_chamfer_edges: &'a HashMap<usize, Vec<EdgeId>>,
}

impl SetbackCheck<'_> {
    /// How far vertex `i` of `poly` slides along its incident wire edges.
    fn vertex_slide(&self, poly: &FacePolygon, i: usize, face_id: FaceId) -> VertexSlide {
        let n = poly.positions.len();
        let prev_i = if i == 0 { n - 1 } else { i - 1 };

        let before_chamfered = self
            .target_set
            .contains(&poly.wire_edge_ids[prev_i].index());
        let after_chamfered = self.target_set.contains(&poly.wire_edge_ids[i].index());
        let at_endpoint = self
            .vertex_chamfer_endpoints
            .contains(&poly.vertex_ids[i].index());

        match (before_chamfered, after_chamfered, at_endpoint) {
            // Untouched vertex.
            (false, false, false) => VertexSlide::default(),
            // Side-face corner: splits into two points, one along each edge,
            // each travelling by the setback of the face across that edge.
            (false, false, true) => {
                let fallback = self
                    .vertex_max_distance
                    .get(&poly.vertex_ids[i].index())
                    .copied()
                    .unwrap_or_else(|| self.distances.max_distance());
                let side_dist = |wire_edge: EdgeId| -> f64 {
                    neighbour_setback(
                        wire_edge,
                        face_id,
                        poly.vertex_ids[i],
                        self.vertex_chamfer_edges,
                        self.edge_to_faces,
                        self.distances,
                    )
                    .unwrap_or(fallback)
                };
                VertexSlide {
                    toward_prev: side_dist(poly.wire_edge_ids[prev_i]),
                    toward_next: side_dist(poly.wire_edge_ids[i]),
                }
            }
            // Only the entering edge is chamfered: slides toward the next vertex.
            (true, false, _) => VertexSlide {
                toward_prev: 0.0,
                toward_next: self.distances.distance_for(
                    poly.wire_edge_ids[prev_i].index(),
                    face_id,
                    self.edge_to_faces,
                ),
            },
            // Only the leaving edge is chamfered: slides toward the previous vertex.
            (false, true, _) => VertexSlide {
                toward_prev: self.distances.distance_for(
                    poly.wire_edge_ids[i].index(),
                    face_id,
                    self.edge_to_faces,
                ),
                toward_next: 0.0,
            },
            // Both adjacent edges chamfered: the vertex moves inward to where
            // the two trim lines meet. That point still displaces along both
            // incident edges, and by more than the setback once the corner is
            // acute — so the displacement is computed exactly rather than
            // approximated by the distances themselves.
            (true, true, _) => {
                let next_i = (i + 1) % n;
                let dist_after = self.distances.distance_for(
                    poly.wire_edge_ids[i].index(),
                    face_id,
                    self.edge_to_faces,
                );
                let dist_before = self.distances.distance_for(
                    poly.wire_edge_ids[prev_i].index(),
                    face_id,
                    self.edge_to_faces,
                );

                let pos = poly.positions[i];
                let (Ok(u), Ok(v)) = (
                    (pos - poly.positions[prev_i]).normalize(),
                    (poly.positions[next_i] - pos).normalize(),
                ) else {
                    return VertexSlide::default();
                };

                // The trim lines are offset from each incident edge by its own
                // setback; their intersection sits `d/sin` along each edge,
                // skewed by how far the corner is from square.
                let cos_phi = u.dot(v);
                let sin_phi = u.cross(v).length();
                if sin_phi < 1e-9 {
                    // Collinear edges: the builder falls back to a midpoint
                    // average, which does not slide along either edge.
                    return VertexSlide::default();
                }

                VertexSlide {
                    toward_prev: (dist_before.mul_add(cos_phi, -dist_after) / sin_phi).abs(),
                    toward_next: (dist_after.mul_add(cos_phi, -dist_before) / sin_phi).abs(),
                }
            }
        }
    }

    /// Reject setbacks that do not fit on the faces they slide across.
    ///
    /// Each chamfered edge pushes its neighbouring face vertices along the
    /// wire edges that meet it. If the two ends of one wire edge together
    /// travel at least its whole length, the rebuilt polygon folds through
    /// itself: the result is still a closed, manifold, "valid" solid, but it
    /// is not a chamfer — on a 10 mm box a 40 mm setback came back *larger*
    /// than the input. Catch it here, before the arena is touched, where the
    /// offending distance and the length it overran can both be named.
    fn run(
        &self,
        shell_face_ids: &[FaceId],
        face_polygons: &HashMap<usize, FacePolygon>,
        tol: Tolerance,
    ) -> Result<(), crate::OperationsError> {
        // Walk shell order so the reported edge never depends on hash order.
        for &face_id in shell_face_ids {
            let Some(poly) = face_polygons.get(&face_id.index()) else {
                continue;
            };
            let n = poly.positions.len();
            if n < 3 {
                continue;
            }

            let slides: Vec<VertexSlide> = (0..n)
                .map(|i| self.vertex_slide(poly, i, face_id))
                .collect();

            // Every wire edge is checked, chamfered ones included. A chamfered
            // edge is replaced by its bevel, but the bevel still spans what is
            // left of the original edge after both endpoints have moved; when
            // neighbouring chamfers eat it from both ends the bevel inverts.
            // Endpoints of a chamfered edge only slide along it when the
            // *adjacent* edge is chamfered too, so a lone chamfer scores zero
            // here and is never wrongly refused.
            for i in 0..n {
                let next_i = (i + 1) % n;
                let length = (poly.positions[next_i] - poly.positions[i]).length();
                let consumed = slides[i].toward_next + slides[next_i].toward_prev;

                // Scale the guard with the edge so it means the same thing on
                // a 0.1 mm feature and a 1 m one.
                let slack = tol.linear * length.max(1.0);
                if consumed + slack >= length {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: format!(
                            "chamfer setback does not fit: {consumed:.6} of material must be \
                             taken from an edge only {length:.6} long. Reduce the chamfer \
                             distance below {length:.6}."
                        ),
                    });
                }
            }
        }

        Ok(())
    }
}

/// Chamfer point data collected during polygon rebuilding.
///
/// Maps `(face_index, vertex_index)` → chamfer point position.
struct ChamferEdgeData {
    points: HashMap<(usize, usize), Point3>,
}

impl ChamferEdgeData {
    fn new() -> Self {
        Self {
            points: HashMap::new(),
        }
    }

    fn insert(&mut self, face_id: FaceId, vertex_id: VertexId, point: Point3) {
        self.points
            .insert((face_id.index(), vertex_id.index()), point);
    }

    fn get_point(
        &self,
        face_id: FaceId,
        vertex_id: VertexId,
    ) -> Result<Point3, crate::OperationsError> {
        self.points
            .get(&(face_id.index(), vertex_id.index()))
            .copied()
            .ok_or_else(|| crate::OperationsError::InvalidInput {
                reason: format!(
                    "missing chamfer point for face {} vertex {}",
                    face_id.index(),
                    vertex_id.index()
                ),
            })
    }
}

/// Record a chamfer point for a target edge at a specific face and vertex.
fn record_chamfer_point(
    data: &mut HashMap<usize, ChamferEdgeData>,
    edge_index: usize,
    vertex_id: VertexId,
    face_id: FaceId,
    point: Point3,
) {
    data.entry(edge_index)
        .or_insert_with(ChamferEdgeData::new)
        .insert(face_id, vertex_id, point);
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::unwrap_used, clippy::panic, deprecated)]
mod tests {
    use remus_topology::test_utils::make_unit_cube_manifold;
    use remus_topology::validation::validate_shell_manifold;

    use super::*;

    #[test]
    fn chamfer_clearance_is_independent_of_a_nearly_parallel_first_difference() {
        use remus_math::{aabb::Aabb3, mat::Mat4};

        let p = Point3::new;
        let s = 200.0;
        let tol = Tolerance::new();
        let n = Vec3::new(0.0, 1.0, 1.0).normalize().unwrap();
        let w = Vec3::new(0.0, -1.0, 1.0).normalize().unwrap();
        let wedge = [
            p(0.0, 0.0, 0.0),
            p(0.0, 4.0 * s, 0.0),
            p(-s, 0.0, 0.0),
            p(-s, 4.0 * s, 0.0),
            p(0.0, 0.0, s),
            p(0.0, 4.0 * s, s),
        ];
        // For a positive gap, -n separates the two hulls. The midpoint
        // of the triangle's base is exactly that far from (-s/2, 0, 0)
        // on the wedge. At a negative gap the midpoint is inside it.
        for (gap, clear) in [
            (2.0 * tol.linear, true),
            (0.5 * tol.linear, false),
            (0.0, false),
            (-2.0 * tol.linear, false),
        ] {
            let triangle = [
                p(s, 0.0, 0.0) - n * (5.0 * gap) + w * (2.0 * gap),
                p(-0.5 * s, 0.0, 0.0) - n * gap + w * (0.4 * s),
                p(-0.5 * s, 0.0, 0.0) - n * gap - w * (0.4 * s),
            ];
            for pose in [
                Mat4::identity(),
                Mat4::rotation_z(0.28) * Mat4::rotation_y(0.84) * Mat4::rotation_x(0.23),
                Mat4::rotation_x(-0.91) * Mat4::rotation_y(0.38),
            ] {
                let wedge = wedge.map(|v| pose.mul_point(v));
                let mut poly = triangle.map(|v| pose.mul_point(v));
                let bounds = Aabb3::from_points(wedge.into_iter().chain(poly));
                let eps = tol
                    .linear
                    .max(tol.relative * (bounds.max - bounds.min).length());
                let axis = (pose.mul_point(p(0.0, -1.0, -1.0)) - p(0.0, 0.0, 0.0))
                    .normalize()
                    .unwrap();
                assert_eq!(
                    poly.iter()
                        .all(|&v| wedge.iter().all(|&q| axis.dot(v - q) > eps)),
                    clear
                );
                let bevel = pose.mul_point(p(1.0, 0.0, -1.0)) - p(0.0, 0.0, 0.0);
                for start in 0..3 {
                    let normal = (poly[1] - poly[0])
                        .cross(poly[2] - poly[0])
                        .normalize()
                        .unwrap();
                    assert_eq!(
                        wedge_separated_from_polygon(&wedge, bevel, normal, poly.into_iter(), eps),
                        clear,
                        "gap {gap}, eps {eps}, start {start}, pose {pose:?}"
                    );
                    poly.rotate_left(1);
                }
            }
        }
    }

    #[test]
    fn scaling_chamfer_clearance_scans_a_bounded_number_of_times() {
        // The crossing pocket floor in #2021, starting on its far edge.
        // Every extra segment used to cause another scan of this long prefix.
        let p = Point3::new;
        let wedge = [
            p(15.0, 3.0, 0.0),
            p(15.0, 7.0, 0.0),
            p(14.0, 3.0, 0.0),
            p(14.0, 7.0, 0.0),
            p(15.0, 3.0, 1.0),
            p(15.0, 7.0, 1.0),
        ];
        let eps = Tolerance::new().linear;
        for segments in [2_000, 8_000] {
            // Both a straight subdivision and a bowed polyline with distinct sides.
            for bow in [0.0, 0.25] {
                let mut floor = Vec::new();
                for i in 0..=segments {
                    let t = f64::from(i) / f64::from(segments);
                    floor.push(p(bow * t * (1.0 - t), 4.0 + 2.0 * t, 0.1));
                }
                floor.extend([p(14.8, 6.0, 0.1), p(14.8, 4.0, 0.1)]);
                let visits = std::cell::Cell::new(0);
                let vertices = floor
                    .iter()
                    .copied()
                    .inspect(|_| visits.set(visits.get() + 1));
                assert!(!wedge_separated_from_polygon(
                    &wedge,
                    Vec3::new(1.0, 0.0, -1.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    vertices,
                    eps,
                ));
                // Seven fixed axes in both senses. For each of nine wedge edges,
                // one seed, one interval scan and at most two verification scans.
                let bound = (2 * 7 + 3 * 9) * floor.len() + 9;
                assert!(
                    (floor.len()..=bound).contains(&visits.get()),
                    "{} vertex visits for {segments} segments",
                    visits.get()
                );
            }
        }
    }

    /// Helper: get all unique edge IDs from a solid's outer shell.
    fn solid_edge_ids(topo: &Topology, solid_id: SolidId) -> Vec<EdgeId> {
        let solid = topo.solid(solid_id).expect("test solid");
        let shell = topo.shell(solid.outer_shell()).expect("test shell");
        let mut seen = HashSet::new();
        let mut edges = Vec::new();
        for &fid in shell.faces() {
            let face = topo.face(fid).expect("test face");
            let wire = topo.wire(face.outer_wire()).expect("test wire");
            for oe in wire.edges() {
                if seen.insert(oe.edge().index()) {
                    edges.push(oe.edge());
                }
            }
        }
        edges
    }

    fn ridge_at(topo: &Topology, solid: SolidId, midpoint: Point3) -> EdgeId {
        solid_edge_ids(topo, solid)
            .into_iter()
            .find(|&id| {
                let edge = topo.edge(id).unwrap();
                let a = topo.vertex(edge.start()).unwrap().point();
                let b = topo.vertex(edge.end()).unwrap().point();
                (a + (b - a) * 0.5 - midpoint).length() < 1e-9
            })
            .expect("unique ridge at the given midpoint")
    }

    fn assert_measures(topo: &Topology, solid: SolidId, volume: f64, area: f64) {
        let v = crate::measure::solid_volume(topo, solid, VOLUME_DEFLECTION).unwrap();
        let a = crate::measure::solid_surface_area(topo, solid, VOLUME_DEFLECTION).unwrap();
        assert!((v - volume).abs() < 1e-9, "volume {v} != {volume}");
        assert!((a - area).abs() < 1e-9, "area {a} != {area}");
        assert!(
            crate::validate::validate_solid(topo, solid)
                .unwrap()
                .is_valid()
        );
    }

    fn assert_material(topo: &Topology, solid: SolidId, point: Point3, inside: bool) {
        use crate::classify::{
            PointClassification::{Inside, Outside},
            classify_point,
        };
        let at = classify_point(
            topo,
            solid,
            point,
            VOLUME_DEFLECTION,
            Tolerance::new().linear,
        )
        .unwrap();
        assert_eq!(at, if inside { Inside } else { Outside }, "{point:?}");
    }

    #[test]
    fn independent_parallel_bevels_preserve_the_source() {
        let mut t = Topology::new();
        let s = crate::primitives::make_box(&mut t, 10., 20., 30.).unwrap();
        let p = Point3::new;
        let a = ridge_at(&t, s, p(0., 0., 15.));
        let b = ridge_at(&t, s, p(10., 0., 15.));
        let r = chamfer_distances(&mut t, s, &[a, b, a], &[1., 2., 1.]).unwrap();
        // Two triangular prisms. Each loses two legs and adds a hypotenuse.
        assert_measures(
            &t,
            r,
            6000. - 30. * 2.5,
            2200. - 5. - 90. * (2. - 2_f64.sqrt()),
        );
        assert_material(&t, r, p(0.75, 0.75, 15.), true);
        assert_material(&t, r, p(9.25, 0.75, 15.), false);
        assert_material(&t, r, p(9., 1.1, 15.), true);
        assert_measures(&t, s, 6000., 2200.);
        assert_material(&t, s, p(9.25, 0.75, 15.), true);
    }

    #[test]
    fn independent_bevels_measure_the_setback_on_oblique_supports() {
        let mut t = Topology::new();
        let p = Point3::new;
        let face = remus_topology::builder::make_planar_face(
            &mut t,
            &[p(0., 0., 0.), p(8., 0., 0.), p(0., 8., 0.)],
            Tolerance::new().linear,
        )
        .unwrap();
        let s = crate::extrude::extrude(&mut t, face, Vec3::new(0., 0., 1.), 7.).unwrap();
        let a = ridge_at(&t, s, p(0., 0., 3.5));
        let b = ridge_at(&t, s, p(8., 0., 3.5));
        let r = chamfer_distances(&mut t, s, &[a, b], &[1., 2.]).unwrap();
        // Right and 45-degree wedges. Each removes d² sin(theta)/2
        // of section and replaces two legs by their opposite chord.
        let root = 2_f64.sqrt();
        let section = 32. - 0.5 - root;
        let perimeter = 16. + 8. * root - 6. + root + 2. * (2. - root).sqrt();
        assert_measures(&t, r, 7. * section, 2. * section + 7. * perimeter);
    }

    #[test]
    fn independent_corner_meets_along_the_intersection_of_both_planes() {
        let mut t = Topology::new();
        let s = crate::primitives::make_box(&mut t, 10., 20., 30.).unwrap();
        let p = Point3::new;
        let z = ridge_at(&t, s, p(0., 0., 15.));
        let x = ridge_at(&t, s, p(5., 0., 0.));
        for (edges, distances) in [([z, x], [1., 2.]), ([x, z], [2., 1.])] {
            let r = chamfer_distances(&mut t, s, &edges, &distances).unwrap();
            // Removed wedges x+y < 1, y+z < 2 overlap by the integral
            // of (1-y)(2-y) over [0,1]. Their bevels project onto 48
            // square units on y=0, losing the 1x2 overlap only once.
            let overlap = 5. / 6.;
            let projected = 30. + 20. - 2.;
            let old_loss = projected + (30. + 0.5) + 20. + 0.5 + 2.;
            assert_measures(
                &t,
                r,
                6000. - 15. - 20. + overlap,
                2200. - old_loss + projected * 2_f64.sqrt(),
            );
            for (point, inside) in [
                (p(0.4, 0.5, 1.7), false),
                (p(0.6, 0.5, 1.4), false),
                (p(0.6, 0.5, 1.7), true),
                (p(0.1, 1.2, 0.9), true),
            ] {
                assert_material(&t, r, point, inside);
            }
        }
    }

    #[test]
    fn independent_three_way_miter_runs_to_the_common_point() {
        let mut t = Topology::new();
        let s = crate::primitives::make_box(&mut t, 10., 20., 30.).unwrap();
        let p = Point3::new;
        let edges = [p(0., 0., 15.), p(5., 0., 0.), p(0., 10., 0.)].map(|q| ridge_at(&t, s, q));
        let r = chamfer_distances(&mut t, s, &edges, &[2., 3., 4.]).unwrap();
        // x+y=2, y+z=3, x+z=4.
        assert_material(&t, r, p(1.51, 0.51, 2.51), true);
        for q in [p(1.49, 0.49, 2.6), p(1.6, 0.49, 2.49), p(1.49, 0.6, 2.49)] {
            assert_material(&t, r, q, false);
        }
    }

    fn live(t: &Topology) -> [usize; 9] {
        [
            t.num_vertices(),
            t.num_edges(),
            t.num_wires(),
            t.num_faces(),
            t.num_shells(),
            t.num_solids(),
            t.num_loops(),
            t.num_coedges(),
            t.num_pcurves(),
        ]
    }

    #[test]
    fn independent_setback_refuses_concave_body_even_on_a_convex_ridge() {
        let mut t = Topology::new();
        let p = Point3::new;
        let face = remus_topology::builder::make_planar_face(
            &mut t,
            &[
                p(0., 0., 0.),
                p(6., 0., 0.),
                p(6., 2., 0.),
                p(2., 2., 0.),
                p(2., 6., 0.),
                p(0., 6., 0.),
            ],
            Tolerance::new().linear,
        )
        .unwrap();
        let s = crate::extrude::extrude(&mut t, face, Vec3::new(0., 0., 1.), 5.).unwrap();
        let ridge = ridge_at(&t, s, p(0., 0., 2.5));
        let before = live(&t);
        assert!(matches!(
            chamfer_distances(&mut t, s, &[ridge], &[0.25]),
            Err(OperationsError::Unsupported { .. })
        ));
        assert_eq!(live(&t), before);
        assert_measures(&t, s, 100., 160.);
        assert_material(&t, s, p(0.01, 0.01, 2.5), true);
        assert_material(&t, s, p(3., 3., 2.5), false);
    }

    #[test]
    fn independent_setbacks_reject_malformed_or_colliding_picks_atomically() {
        let mut t = Topology::new();
        let s = crate::primitives::make_box(&mut t, 10., 20., 30.).unwrap();
        let a = ridge_at(&t, s, Point3::new(0., 0., 15.));
        let b = ridge_at(&t, s, Point3::new(10., 0., 15.));
        let other = make_unit_cube_manifold(&mut t);
        let foreign = solid_edge_ids(&t, other)[0];
        let before = live(&t);
        let invalid: &[(&[EdgeId], &[f64])] = &[
            (&[], &[]),
            (&[a], &[]),
            (&[a, b], &[1.]),
            (&[a], &[1., 2.]),
            (&[a, a], &[1., 2.]),
            (&[a, foreign], &[1., 2.]),
            (&[a, b], &[1., 0.]),
            (&[a, b], &[1., -1.]),
            (&[a, b], &[1., f64::NAN]),
            (&[a, b], &[f64::INFINITY, 1.]),
            (&[a, b], &[1., 11.]),
            (&[a, b], &[4., 6.]),
            (&[a, b], &[4., 7.]),
        ];
        for &(edges, distances) in invalid {
            let result = chamfer_distances(&mut t, s, edges, distances);
            assert!(
                matches!(result, Err(OperationsError::InvalidInput { .. })),
                "{distances:?} -> {result:?}"
            );
            assert_eq!(live(&t), before);
        }
        // This small second cut fits the face but its two contacts fall
        // in one assembly cell. Even a late refusal retires every new entity.
        let slots = t.allocated_slot_count();
        assert!(chamfer_distances(&mut t, s, &[b, a], &[1., 5e-7]).is_err());
        assert!(t.allocated_slot_count() > slots);
        assert_eq!(live(&t), before);
        assert_measures(&t, s, 6000., 2200.);
    }

    #[test]
    fn independent_chains_follow_small_kinks_and_stop_at_sharp_turns() {
        for (rise, follows) in [(0.6, true), (1.2, false)] {
            let mut t = Topology::new();
            let p = Point3::new;
            let face = remus_topology::builder::make_planar_face(
                &mut t,
                &[
                    p(0., 0., 0.),
                    p(10., 0., 0.),
                    p(20., rise, 0.),
                    p(20., 10., 0.),
                    p(0., 10., 0.),
                ],
                Tolerance::new().linear,
            )
            .unwrap();
            let s = crate::extrude::extrude(&mut t, face, Vec3::new(0., 0., 1.), 5.).unwrap();
            let a = ridge_at(&t, s, p(5., 0., 5.));
            let b = ridge_at(&t, s, p(15., 0.5 * rise, 5.));
            let r = chamfer_distances(&mut t, s, &[a], &[0.2]).unwrap();
            assert_material(&t, r, p(5., 0.05, 4.95), false);
            assert_material(&t, r, p(15., 0.5 * rise + 0.05, 4.95), !follows);
            if follows {
                assert!(matches!(
                    chamfer_distances(&mut t, s, &[b, a], &[0.1, 0.2]),
                    Err(OperationsError::InvalidInput { .. })
                ));
            }
        }
    }

    #[test]
    fn chamfer_single_edge() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);

        let edges = solid_edge_ids(&topo, cube);
        let target = edges[0];

        let result = chamfer(&mut topo, cube, &[target], 0.2).expect("chamfer should succeed");

        // Original cube has 6 faces. Chamfering one edge modifies 2 faces
        // (they keep same vertex count, just shifted) and adds 1 chamfer face → 7.
        let result_solid = topo.solid(result).expect("result solid");
        let result_shell = topo.shell(result_solid.outer_shell()).expect("shell");
        assert_eq!(
            result_shell.faces().len(),
            7,
            "expected 7 faces after single-edge chamfer"
        );
    }

    #[test]
    fn chamfer_zero_distance_error() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);
        let edges = solid_edge_ids(&topo, cube);

        let result = chamfer(&mut topo, cube, &[edges[0]], 0.0);
        assert!(result.is_err(), "zero distance should fail");
    }

    #[test]
    fn chamfer_negative_distance_error() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);
        let edges = solid_edge_ids(&topo, cube);

        let result = chamfer(&mut topo, cube, &[edges[0]], -0.5);
        assert!(result.is_err(), "negative distance should fail");
    }

    #[test]
    fn chamfer_invalid_edge_error() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);

        // Create a stray edge not part of the cube.
        let v0 = topo.add_vertex(remus_topology::vertex::Vertex::new(
            Point3::new(99.0, 99.0, 99.0),
            1e-7,
        ));
        let v1 = topo.add_vertex(remus_topology::vertex::Vertex::new(
            Point3::new(100.0, 100.0, 100.0),
            1e-7,
        ));
        let stray = topo.add_edge(remus_topology::edge::Edge::new(
            v0,
            v1,
            remus_topology::edge::EdgeCurve::Line,
        ));

        let result = chamfer(&mut topo, cube, &[stray], 0.2);
        assert!(result.is_err(), "invalid edge should fail");
    }

    #[test]
    fn chamfer_result_is_manifold() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);
        let edges = solid_edge_ids(&topo, cube);

        let result = chamfer(&mut topo, cube, &[edges[0]], 0.2).expect("chamfer should succeed");

        let result_solid = topo.solid(result).expect("result solid");
        let result_shell = topo.shell(result_solid.outer_shell()).expect("shell");
        validate_shell_manifold(result_shell, &topo).expect("result should be manifold");
    }

    #[test]
    fn chamfer_parallel_edges() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);
        let edges = solid_edge_ids(&topo, cube);

        // Find two edges that don't share a vertex (parallel on a cube).
        let mut pair = None;
        'outer: for (i, &ea) in edges.iter().enumerate() {
            let data_a = topo.edge(ea).expect("edge");
            let va = [data_a.start().index(), data_a.end().index()];
            for &eb in &edges[i + 1..] {
                let data_b = topo.edge(eb).expect("edge");
                let vb = [data_b.start().index(), data_b.end().index()];
                if !va.iter().any(|v| vb.contains(v)) {
                    pair = Some([ea, eb]);
                    break 'outer;
                }
            }
        }
        let targets = pair.expect("should find non-adjacent edges on a cube");

        let result =
            chamfer(&mut topo, cube, &targets, 0.2).expect("parallel chamfer should succeed");

        // 2 chamfered edges → 2 new chamfer faces.
        // Non-adjacent edges on a cube: 6 original + 2 chamfer = 8 faces.
        let result_solid = topo.solid(result).expect("result solid");
        let result_shell = topo.shell(result_solid.outer_shell()).expect("shell");
        assert_eq!(
            result_shell.faces().len(),
            8,
            "expected 8 faces after 2 non-adjacent chamfers"
        );

        validate_shell_manifold(result_shell, &topo).expect("result should be manifold");
    }

    /// Chamfer all 12 edges of a 10³ box with d=1.0.
    ///
    /// Volume derivation for 10³ box chamfered at d=1:
    ///   Each edge removes a right-triangular prism with legs d, length L-2d=8:
    ///     12 × (d²/2) × (L-2d) = 12 × 0.5 × 8 = 48
    ///   Each corner removes a tetrahedron with volume d³/6:
    ///     8 × (1/6) ≈ 1.333
    ///   Total removed ≈ 49.333, expected ≈ 950.7
    ///
    /// Use 5% tolerance to account for implementation variations in corner
    /// treatment (the actual value depends on whether edge prisms use full
    /// edge length L=10 or trimmed L-2d=8).
    #[test]
    fn chamfer_all_edges_volume() {
        let mut topo = Topology::new();
        let cube = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let edges = solid_edge_ids(&topo, cube);

        assert_eq!(edges.len(), 12, "box should have 12 edges");
        let result = chamfer(&mut topo, cube, &edges, 1.0).unwrap();

        let s = topo.solid(result).unwrap();
        let sh = topo.shell(s.outer_shell()).unwrap();

        // 6 trimmed faces + 12 chamfer strips + 8 corner triangles = 26 faces.
        assert_eq!(sh.faces().len(), 26, "chamfered box should have 26 faces");

        let vol = crate::measure::solid_volume(&topo, result, 0.1).unwrap();
        // Expected ≈ 950.7 (see doc comment). 5% tolerance window
        // covers the range [903, 998], catching gross errors while
        // allowing for implementation variations in corner treatment.
        let expected = 950.0;
        let rel_err = (vol - expected).abs() / expected;
        assert!(
            rel_err < 0.05,
            "chamfered 10³ box with d=1 should have volume ~{expected}, got {vol} \
             (rel_err={rel_err:.2e}). Was previously 800-1000 tolerance."
        );
    }

    /// Single-edge chamfer on a unit cube: d=0.2.
    ///
    /// Removes a right-triangular prism: legs = 0.2, length = 1.0.
    /// V_removed = (0.2²/2) × 1.0 = 0.02.
    /// V_expected = 1.0 - 0.02 = 0.98.
    #[test]
    fn chamfer_single_edge_volume() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);
        let edges = solid_edge_ids(&topo, cube);

        let result = chamfer(&mut topo, cube, &[edges[0]], 0.2).unwrap();

        let vol = crate::measure::solid_volume(&topo, result, 0.01).unwrap();
        // V = 1.0 - (0.2²/2 × 1.0) = 1.0 - 0.02 = 0.98
        let expected = 0.98;
        let rel_err = (vol - expected).abs() / expected;
        assert!(
            rel_err < 1e-4,
            "single-edge chamfer d=0.2 on unit cube: expected {expected}, got {vol} \
             (rel_err={rel_err:.2e})"
        );
    }

    #[test]
    fn chamfer_asymmetric_single_edge() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);
        let edges = solid_edge_ids(&topo, cube);

        let result = chamfer_asymmetric(&mut topo, cube, &[edges[0]], 0.2, 0.3)
            .expect("asymmetric chamfer should succeed");

        let result_solid = topo.solid(result).expect("result solid");
        let result_shell = topo.shell(result_solid.outer_shell()).expect("shell");
        assert_eq!(
            result_shell.faces().len(),
            7,
            "expected 7 faces after single-edge chamfer"
        );

        validate_shell_manifold(result_shell, &topo).expect("result should be manifold");
    }

    /// Asymmetric single-edge chamfer volume on a unit cube.
    ///
    /// Removes a right-triangular prism with legs d1=0.2 and d2=0.3 over the
    /// edge's length 1.0, so `V = 1 - (d1·d2/2)·L = 0.97` exactly. There is
    /// nothing else to take: a chamfer of one edge touches no other feature.
    ///
    /// This previously expected 0.965 and explained the 0.005 as "extra
    /// triangular wedges" from the side-face corners using `max(d1, d2)`.
    /// Those wedges were the defect, not a design choice — the same offsets
    /// left the shell open with 6 free edges and Euler 0. The test only ever
    /// measured volume, so it passed on a solid that was not closed, which is
    /// how the bug survived. It now checks closure too.
    #[test]
    fn chamfer_asymmetric_single_edge_volume() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);
        let edges = solid_edge_ids(&topo, cube);

        let result = chamfer_asymmetric(&mut topo, cube, &[edges[0]], 0.2, 0.3).unwrap();

        let report = remus_check::validate::validate_solid(
            &topo,
            result,
            &remus_check::validate::ValidateOptions::default(),
        )
        .expect("validation should run");
        assert!(
            report.is_valid(),
            "asymmetric chamfer must produce a closed solid: {:#?}",
            report.issues
        );

        let vol = crate::measure::solid_volume(&topo, result, 0.01).unwrap();
        let expected = 1.0 - 0.5 * 0.2 * 0.3;
        assert!(
            (vol - expected).abs() < 1e-9,
            "asymmetric chamfer d1=0.2, d2=0.3 on unit cube: expected {expected}, got {vol}"
        );
    }

    /// Asymmetric chamfer with d1 == d2 should match symmetric chamfer.
    #[test]
    fn chamfer_asymmetric_equal_matches_symmetric() {
        let mut topo_sym = Topology::new();
        let cube_sym = make_unit_cube_manifold(&mut topo_sym);
        let edges_sym = solid_edge_ids(&topo_sym, cube_sym);
        let result_sym = chamfer(&mut topo_sym, cube_sym, &[edges_sym[0]], 0.2).unwrap();
        let vol_sym = crate::measure::solid_volume(&topo_sym, result_sym, 0.01).unwrap();

        let mut topo_asym = Topology::new();
        let cube_asym = make_unit_cube_manifold(&mut topo_asym);
        let edges_asym = solid_edge_ids(&topo_asym, cube_asym);
        let result_asym =
            chamfer_asymmetric(&mut topo_asym, cube_asym, &[edges_asym[0]], 0.2, 0.2).unwrap();
        let vol_asym = crate::measure::solid_volume(&topo_asym, result_asym, 0.01).unwrap();

        let rel_err = (vol_sym - vol_asym).abs() / vol_sym;
        assert!(
            rel_err < 1e-6,
            "asymmetric(d,d) should match symmetric(d): sym={vol_sym}, asym={vol_asym} \
             (rel_err={rel_err:.2e})"
        );
    }

    #[test]
    fn chamfer_asymmetric_zero_d1_error() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);
        let edges = solid_edge_ids(&topo, cube);

        let result = chamfer_asymmetric(&mut topo, cube, &[edges[0]], 0.0, 0.3);
        assert!(result.is_err(), "zero d1 should fail");
    }

    #[test]
    fn chamfer_asymmetric_negative_d2_error() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);
        let edges = solid_edge_ids(&topo, cube);

        let result = chamfer_asymmetric(&mut topo, cube, &[edges[0]], 0.2, -0.1);
        assert!(result.is_err(), "negative d2 should fail");
    }

    /// A setback wider than the face it cuts across is refused outright
    /// rather than folding the polygon through itself.
    ///
    /// On the unit cube every wire edge is 1 long, so any setback at or above
    /// 1 overruns. This is the unit-level guard behind the
    /// `regress_failed_blend_leaves_input_intact` regression, where an
    /// oversized chamfer used to come back as a *larger* solid that still
    /// passed `validate_solid`.
    #[test]
    fn chamfer_setback_wider_than_the_face_is_refused() {
        for d in [1.0, 1.5, 4.0] {
            let mut topo = Topology::new();
            let cube = make_unit_cube_manifold(&mut topo);
            let edges = solid_edge_ids(&topo, cube);

            let result = chamfer(&mut topo, cube, &[edges[0]], d);
            match result {
                Err(e) => assert!(
                    e.to_string().contains("does not fit"),
                    "d={d} should be refused by the fit check, got: {e}"
                ),
                Ok(_) => panic!("d={d} overruns a unit face and must be refused"),
            }
        }
    }

    /// The guard must not narrow the working range: setbacks that do fit are
    /// still accepted and still remove exactly the right prism.
    #[test]
    fn chamfer_setback_that_fits_is_still_accepted() {
        for d in [0.05, 0.25, 0.49] {
            let mut topo = Topology::new();
            let cube = make_unit_cube_manifold(&mut topo);
            let edges = solid_edge_ids(&topo, cube);

            let result = chamfer(&mut topo, cube, &[edges[0]], d)
                .unwrap_or_else(|e| panic!("d={d} fits on a unit face but was refused: {e}"));
            let volume = crate::measure::solid_volume(&topo, result, 0.01).unwrap();
            // One edge of a unit cube: a triangular prism of 0.5*d*d*1.
            let expected = 1.0 - 0.5 * d * d;
            assert!(
                (volume - expected).abs() < 1e-9,
                "d={d}: expected {expected}, got {volume}"
            );
        }
    }

    /// A lopsided chamfer must apply *both* setbacks, not one of them twice.
    ///
    /// The side faces at each end of a chamfered edge split their corner into
    /// two points, one per adjacent face. Those points have to land on the
    /// chamfer points the neighbouring faces placed, which sit at that face's
    /// own setback — so the split has to use d1 in one direction and d2 in the
    /// other. Using a single distance for both (previously `max(d1, d2)`) tore
    /// the shell open at every asymmetric chamfer.
    ///
    /// Volume is the oracle: `1 - (d1·d2/2)·L` is only reached when both
    /// setbacks are honoured. Using max twice would give `1 - max²/2`, using
    /// min twice `1 - min²/2`; at 40:1 those are far apart and easy to tell.
    #[test]
    fn asymmetric_chamfer_applies_both_setbacks() {
        for (d1, d2) in [(0.2, 0.3), (0.05, 0.4), (0.4, 0.05), (0.02, 0.8)] {
            let mut topo = Topology::new();
            let cube = make_unit_cube_manifold(&mut topo);
            let edges = solid_edge_ids(&topo, cube);

            let result = chamfer_asymmetric(&mut topo, cube, &[edges[0]], d1, d2)
                .unwrap_or_else(|e| panic!("d1={d1}, d2={d2} should chamfer cleanly: {e}"));

            let report = remus_check::validate::validate_solid(
                &topo,
                result,
                &remus_check::validate::ValidateOptions::default(),
            )
            .expect("validation should run");
            assert!(
                report.is_valid(),
                "d1={d1}, d2={d2}: shell must close, got {:#?}",
                report.issues
            );

            let vol = crate::measure::solid_volume(&topo, result, 0.01).unwrap();
            let expected = 1.0 - 0.5 * d1 * d2;
            assert!(
                (vol - expected).abs() < 1e-9,
                "d1={d1}, d2={d2}: expected {expected}, got {vol} \
                 (max-twice would give {}, min-twice {})",
                1.0 - 0.5 * d1.max(d2) * d1.max(d2),
                1.0 - 0.5 * d1.min(d2) * d1.min(d2)
            );
        }
    }

    /// Swapping the two distances mirrors the bevel; it must not change how
    /// much material comes off, and both orders must close.
    #[test]
    fn asymmetric_chamfer_is_order_independent_in_volume() {
        let measure = |d1: f64, d2: f64| {
            let mut topo = Topology::new();
            let cube = make_unit_cube_manifold(&mut topo);
            let edges = solid_edge_ids(&topo, cube);
            let result = chamfer_asymmetric(&mut topo, cube, &[edges[0]], d1, d2).unwrap();
            let report = remus_check::validate::validate_solid(
                &topo,
                result,
                &remus_check::validate::ValidateOptions::default(),
            )
            .unwrap();
            assert!(report.is_valid(), "d1={d1}, d2={d2} must close");
            crate::measure::solid_volume(&topo, result, 0.01).unwrap()
        };

        let forward = measure(0.15, 0.45);
        let reversed = measure(0.45, 0.15);
        assert!(
            (forward - reversed).abs() < 1e-9,
            "swapping d1/d2 must remove the same volume: {forward} vs {reversed}"
        );
    }
}
