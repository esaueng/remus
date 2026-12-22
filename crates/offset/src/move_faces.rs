//! Topology-preserving planar face moves.

mod multi;
mod partial_cylinder;
mod quarter_cylinder;
mod wall_corners;

pub use multi::{
    MAX_MULTI_MOVE_FACES, coplanar_group_distance, move_faces_multi,
    move_faces_multi_with_entity_map, move_faces_multi_with_face_map,
};

use remus_math::compact_sort::CompactSort;
use std::collections::{HashMap, HashSet};

use remus_math::analytic_intersection::{
    AnalyticSurface, ExactIntersectionCurve, exact_plane_analytic,
};
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{
    edge_to_face_map, face_wires, solid_edges, solid_entity_counts, solid_faces, solid_vertices,
};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use crate::data::{OffsetData, OffsetFace, OffsetOptions, OffsetStatus};
use crate::error::{OffsetError, UnsupportedMoveCause};

/// A topology-preserving face move and its construction-derived face map.
#[derive(Debug)]
pub struct MoveFacesResult {
    /// Edited solid.
    pub solid: SolidId,
    /// Source face index to the one result face that carries it.
    pub face_map: HashMap<usize, FaceId>,
}

/// A topology-preserving edit with construction-derived entity correspondence.
#[derive(Debug)]
pub struct MoveFacesEntityResult {
    /// Edited solid.
    pub solid: SolidId,
    /// Source face index to its rebuilt face.
    pub face_map: HashMap<usize, FaceId>,
    /// Source edge index to its rebuilt edge.
    pub edge_map: HashMap<usize, EdgeId>,
    /// Source vertex index to its rebuilt vertex.
    pub vertex_map: HashMap<usize, VertexId>,
}

impl From<MoveFacesEntityResult> for MoveFacesResult {
    fn from(result: MoveFacesEntityResult) -> Self {
        Self {
            solid: result.solid,
            face_map: result.face_map,
        }
    }
}

struct BoundaryMaps {
    edges: HashMap<usize, EdgeId>,
    vertices: HashMap<usize, VertexId>,
}

/// Move a coplanar group of planar faces by a signed distance along their
/// common outward normal.
///
/// The selected surfaces move while every other support surface stays fixed.
/// Each source edge is then rebuilt from the intersection of its two support
/// surfaces, so adjacent faces extend or shrink without changing the source
/// adjacency graph.
///
/// This first-phase implementation accepts planar selected faces and planar
/// or cylindrical adjacent faces. Other selected/support surface
/// configurations are refused before a result is returned.
///
/// # Errors
///
/// Returns [`OffsetError::UnsupportedMoveFace`] for unsupported surfaces and
/// [`OffsetError::TopologyChange`] when the requested distance collapses,
/// splits, or otherwise changes a source face, wire, or edge.
pub fn move_faces(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Result<SolidId, OffsetError> {
    Ok(move_faces_with_face_map(topo, solid, faces, distance)?.solid)
}

/// [`move_faces`] with the exact source-to-result face correspondence.
///
/// # Errors
///
/// Returns the same typed refusals as [`move_faces`].
pub fn move_faces_with_face_map(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Result<MoveFacesResult, OffsetError> {
    move_faces_with_entity_map(topo, solid, faces, distance).map(Into::into)
}

/// [`move_faces`] with construction-derived face, edge, and vertex maps.
///
/// # Errors
///
/// Returns the same typed refusals as [`move_faces`].
pub fn move_faces_with_entity_map(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Result<MoveFacesEntityResult, OffsetError> {
    let snapshot = remus_topology::transaction::RollbackSnapshot::capture(topo);
    let result = move_faces_impl(topo, solid, faces, distance);
    if result.is_err() {
        snapshot.restore(topo);
    }
    result
}

/// Replace one face's support surface and re-limit its existing adjacency.
///
/// The qualified cell accepts plane-to-plane and coaxial
/// cylinder-to-cylinder replacements whose neighboring supports are planar
/// or cylindrical. Every source edge is rebuilt from the new pair of support
/// surfaces, while the face, wire, edge, vertex, and shell counts remain
/// unchanged.
///
/// # Errors
///
/// Returns a typed refusal naming the source face or adjacency when the
/// replacement is unsupported, loses an edge, changes a wire, or opens the
/// shell. Failure restores the exact pre-call topology.
pub fn replace_surface_with_face_map(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    replacement: FaceSurface,
) -> Result<MoveFacesResult, OffsetError> {
    replace_surface_with_entity_map(topo, solid, face, replacement).map(Into::into)
}

/// [`replace_surface_with_face_map`] with exact edge and vertex correspondence.
///
/// # Errors
///
/// Returns the same typed refusals as [`replace_surface_with_face_map`].
pub fn replace_surface_with_entity_map(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    replacement: FaceSurface,
) -> Result<MoveFacesEntityResult, OffsetError> {
    replace_surface_transacted(topo, solid, face, replacement, Clearance::Certify)
        .map(|deferred| deferred.result)
}

/// A replacement built with its sweep-clearance certificate deferred.
///
/// See [`replace_surface_deferring_clearance`].
#[derive(Debug)]
pub struct DeferredReplacement {
    /// The topology-preserving rebuild.
    pub result: MoveFacesEntityResult,
    /// `None` when the clearance certificate passed, so `result` is what
    /// [`replace_surface_with_entity_map`] returns. Otherwise the
    /// certificate's `unproven` refusal, exactly as that call returns it:
    /// `result` was rebuilt without the clearance check (every other check
    /// and postcondition, the hidden-corner limits included, still passed)
    /// and is unverified. The caller must verify it independently, and
    /// discard it and return this refusal when the verification fails.
    pub unverified: Option<OffsetError>,
}

/// [`replace_surface_with_entity_map`] with a partial-wall resize's sweep
/// clearance certificate deferred to the caller (the verify-after fallback
/// of the direct-edit program).
///
/// When the certificate passes, or refuses with any kind but
/// [`crate::RefusalKind::Unproven`], this returns exactly what
/// [`replace_surface_with_entity_map`] returns. When it refuses `unproven`,
/// the rebuild runs without it, and a rebuild that every other check accepts
/// comes back with the refusal in [`DeferredReplacement::unverified`]. A
/// rebuild that any later check refuses returns the certificate's refusal
/// unchanged, so no refusal changes on the wire. Every error restores the
/// exact pre-call topology.
///
/// # Errors
///
/// The same typed refusals as [`replace_surface_with_entity_map`].
pub fn replace_surface_deferring_clearance(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    replacement: FaceSurface,
) -> Result<DeferredReplacement, OffsetError> {
    replace_surface_transacted(topo, solid, face, replacement, Clearance::Defer)
}

/// Whether [`replace_surface_impl`] enforces the partial-wall sweep
/// clearance certificate or defers its `unproven` refusals to the caller.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Clearance {
    Certify,
    Defer,
}

fn replace_surface_transacted(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    replacement: FaceSurface,
    clearance: Clearance,
) -> Result<DeferredReplacement, OffsetError> {
    let snapshot = remus_topology::transaction::RollbackSnapshot::capture(topo);
    let result = replace_surface_impl(topo, solid, face, replacement, clearance);
    if result.is_err() {
        // Lands where the full-copy restore this replaced did: the rewind
        // leaves the attempt's own slots as that restore left them, and the
        // index rebuild it always applied follows (a no-op on a restore
        // fixed point).
        snapshot.restore_like_copy(topo);
        topo.normalize_as_restored();
    } else {
        snapshot.commit(topo);
    }
    result
}

#[allow(clippy::too_many_lines)]
fn replace_surface_impl(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    replacement: FaceSurface,
    clearance: Clearance,
) -> Result<DeferredReplacement, OffsetError> {
    let options = OffsetOptions::default();
    let source_faces = solid_faces(topo, solid)?;
    if !source_faces.contains(&face) {
        return Err(OffsetError::FaceNotInSolid { face, solid });
    }
    let replacement = validate_replacement(topo, face, replacement, options.tolerance)?;
    let displacement = replacement_displacement(topo, face, &replacement)?;
    if displacement <= options.tolerance.linear {
        return Err(OffsetError::InvalidInput {
            reason: format!("replacement surface for face {} is unchanged", face.index()),
        });
    }

    let selected = HashSet::from([face.index()]);
    let source_counts = solid_entity_counts(topo, solid)?;
    let source_shell_sizes = shell_face_counts(topo, solid)?;
    let source_wire_shapes = source_faces
        .iter()
        .map(|&source_face| Ok((source_face, wire_shape(topo, source_face)?)))
        .collect::<Result<HashMap<_, _>, OffsetError>>()?;
    let source_edge_faces = edge_to_face_map(topo, solid)?;
    validate_source_edges(topo, &source_edge_faces, &selected)?;
    // Only a partial wall's sweep certificate is deferred: its `unproven`
    // refusals say the over-approximated sweep could not be cleared, not
    // that the rebuild is invalid. Every other refusal stands.
    let deferred = match validate_replacement_clearance(
        topo,
        face,
        &replacement,
        &source_edge_faces,
        options.tolerance,
    ) {
        Ok(()) => None,
        Err(refusal)
            if clearance == Clearance::Defer
                && refusal.refusal_kind() == crate::RefusalKind::Unproven
                && partial_wall_resize(topo, face, &replacement)? =>
        {
            Some(refusal)
        }
        Err(refusal) => return Err(refusal),
    };
    let rebuilt = replace_surface_rebuild(
        topo,
        solid,
        face,
        replacement,
        &selected,
        displacement,
        source_counts,
        &source_shell_sizes,
        &source_wire_shapes,
        &source_edge_faces,
    );
    match (rebuilt, deferred) {
        (Ok(result), unverified) => Ok(DeferredReplacement { result, unverified }),
        // A rebuild the deferred certificate would have stopped keeps the
        // certificate's refusal, whatever stopped it later.
        (Err(_), Some(refusal)) => Err(refusal),
        (Err(error), None) => Err(error),
    }
}

/// Whether replacing `face` by `replacement` resizes an outward wall that
/// takes the general partial-turn clearance certificate
/// ([`partial_cylinder::validate_clearance`]).
fn partial_wall_resize(
    topo: &Topology,
    face: FaceId,
    replacement: &FaceSurface,
) -> Result<bool, OffsetError> {
    let data = topo.face(face)?;
    if !matches!(replacement, FaceSurface::Cylinder(_)) || data.is_reversed() {
        return Ok(false);
    }
    Ok(!quarter_shaped(topo, face)?)
}

/// Whether an outward wall is laid out as a quarter sector: one wire of four
/// different edges. A full-turn wall opened along its seam also has four
/// edge uses (rim, seam, rim, seam) but only three edges; it takes the
/// general certificate, whose slab is the full annulus it sweeps.
fn quarter_shaped(topo: &Topology, face: FaceId) -> Result<bool, OffsetError> {
    let data = topo.face(face)?;
    let edges = topo.wire(data.outer_wire())?.edges();
    Ok(data.inner_wires().is_empty()
        && edges.len() == 4
        && edges
            .iter()
            .enumerate()
            .all(|(index, one)| edges[..index].iter().all(|two| one.edge() != two.edge())))
}

/// [`replace_surface_impl`] after the clearance certificate: the rebuild and
/// its postconditions.
#[allow(clippy::too_many_arguments)]
fn replace_surface_rebuild<V: std::ops::Deref<Target = [FaceId]>>(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    replacement: FaceSurface,
    selected: &HashSet<usize>,
    displacement: f64,
    source_counts: (usize, usize, usize),
    source_shell_sizes: &[usize],
    source_wire_shapes: &HashMap<FaceId, Vec<usize>>,
    source_edge_faces: &std::collections::BTreeMap<usize, V>,
) -> Result<MoveFacesEntityResult, OffsetError> {
    let options = OffsetOptions::default();
    // Read from the untouched source; refuse only once every other check
    // has passed, so their refusals keep their reasons.
    let mut moved_plane = std::collections::BTreeMap::new();
    let wall_corners = wall_corners::certify(
        topo,
        source_edge_faces,
        &match &replacement {
            FaceSurface::Cylinder(cylinder) => wall_corners::Motion::Resize {
                wall: face,
                radius: cylinder.radius(),
            },
            FaceSurface::Plane { normal, d } => {
                moved_plane.insert(face.index(), (*normal, *d));
                wall_corners::Motion::Planes(&moved_plane)
            }
            FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => wall_corners::Motion::Planes(&moved_plane),
        },
        options.tolerance,
    );

    let marker = displacement.max(2.0 * options.tolerance.linear);
    let mut data = OffsetData::new(marker, options, Vec::new());
    populate_replacement_surfaces(topo, solid, face, replacement, marker, &mut data)?;
    let all_surfaces = data.offset_faces.clone();
    let relevant_faces = move_neighborhood(source_edge_faces, selected);
    data.offset_faces
        .retain(|candidate, _| relevant_faces.contains(&candidate.index()));
    crate::inter3d::intersect_faces_3d(topo, solid, &mut data)?;
    data.offset_faces = all_surfaces;
    crate::inter2d::intersect_pcurves_2d(topo, solid, &mut data)?;
    restore_exact_plane_cylinder_edges::<true>(
        topo,
        &MoveShifts::uniform(Vec3::new(0.0, 0.0, 0.0)),
        &mut data,
    )?;
    validate_rebuilt_edges::<true, _>(topo, source_edge_faces, selected, &data)?;
    let boundary_maps = build_topology_preserving_wires::<true, _>(
        topo,
        solid,
        &MoveShifts::uniform(Vec3::new(0.0, 0.0, 0.0)),
        source_edge_faces,
        &mut data,
    )?;
    validate_rebuilt_wires(topo, source_wire_shapes, &data)?;

    let result = crate::assemble::assemble_solid_with_face_map(topo, &data)?;
    super::validate_offset_result(topo, result.solid)?;
    validate_result_topology(topo, result.solid, source_counts, source_shell_sizes)?;
    wall_corners?;
    Ok(MoveFacesEntityResult {
        solid: result.solid,
        face_map: result.face_map,
        edge_map: boundary_maps.edges,
        vertex_map: boundary_maps.vertices,
    })
}

fn move_faces_impl(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Result<MoveFacesEntityResult, OffsetError> {
    let options = OffsetOptions::default();
    if !distance.is_finite() || distance.abs() <= options.tolerance.linear {
        return Err(OffsetError::InvalidInput {
            reason: "move-face distance must be non-zero and finite".into(),
        });
    }
    if faces.is_empty() {
        return Err(OffsetError::InvalidInput {
            reason: "move-face requires at least one selected face".into(),
        });
    }

    let source_faces = solid_faces(topo, solid)?;
    let source_face_set: HashSet<_> = source_faces.iter().map(|face| face.index()).collect();
    let mut selected = HashSet::with_capacity(faces.len());
    for &face in faces {
        if !source_face_set.contains(&face.index()) {
            return Err(OffsetError::FaceNotInSolid { face, solid });
        }
        if !selected.insert(face.index()) {
            return Err(OffsetError::InvalidInput {
                reason: format!(
                    "move-face selection contains face {} more than once",
                    face.index()
                ),
            });
        }
    }

    let reference = faces[0];
    let (reference_normal, reference_d) = effective_plane(topo, reference)?;
    for &face in faces.iter().skip(1) {
        let (normal, d) = effective_plane(topo, face)?;
        if normal.dot(reference_normal) < 1.0 - options.tolerance.angular {
            return Err(OffsetError::MoveGroupMismatch {
                reference,
                face,
                reason: "selected faces do not have the same outward normal".into(),
            });
        }
        if !options.tolerance.approx_eq(d, reference_d) {
            return Err(OffsetError::MoveGroupMismatch {
                reference,
                face,
                reason: "selected faces are parallel but not coplanar".into(),
            });
        }
    }

    let distances: HashMap<usize, f64> = selected.iter().map(|&face| (face, distance)).collect();
    rebuild_planar_moves(
        topo,
        solid,
        &source_faces,
        &selected,
        &distances,
        &MoveShifts::uniform(reference_normal * distance),
        distance,
    )
}

/// How far each selected face's support moves: one translation shared by
/// the whole selection (a coplanar group), or one per selected face (each
/// along its own outward normal).
struct MoveShifts {
    uniform: Option<Vec3>,
    faces: HashMap<usize, Vec3>,
}

impl MoveShifts {
    fn uniform(shift: Vec3) -> Self {
        Self {
            uniform: Some(shift),
            faces: HashMap::new(),
        }
    }

    const fn per_face(faces: HashMap<usize, Vec3>) -> Self {
        Self {
            uniform: None,
            faces,
        }
    }

    /// The translation of `face`'s support (zero for a fixed face of a
    /// per-face move).
    fn face(&self, face: FaceId) -> Vec3 {
        self.uniform.unwrap_or_else(|| {
            self.faces
                .get(&face.index())
                .copied()
                .unwrap_or(Vec3::new(0.0, 0.0, 0.0))
        })
    }

    /// The translation of whichever of two support faces moves.
    fn pair(&self, first: FaceId, second: FaceId) -> Vec3 {
        self.uniform.unwrap_or_else(|| {
            self.faces
                .get(&first.index())
                .or_else(|| self.faces.get(&second.index()))
                .copied()
                .unwrap_or(Vec3::new(0.0, 0.0, 0.0))
        })
    }

    const fn is_per_face(&self) -> bool {
        self.uniform.is_none()
    }
}

/// Offset every selected planar support by its own signed distance, keep
/// every other support fixed, and rebuild each source edge and vertex once
/// from its final supports.
#[allow(clippy::too_many_arguments)]
fn rebuild_planar_moves(
    topo: &mut Topology,
    solid: SolidId,
    source_faces: &[FaceId],
    selected: &HashSet<usize>,
    distances: &HashMap<usize, f64>,
    shifts: &MoveShifts,
    data_distance: f64,
) -> Result<MoveFacesEntityResult, OffsetError> {
    let options = OffsetOptions::default();
    let source_counts = solid_entity_counts(topo, solid)?;
    let source_shell_sizes = shell_face_counts(topo, solid)?;
    let source_wire_shapes = source_faces
        .iter()
        .map(|&face| Ok((face, wire_shape(topo, face)?)))
        .collect::<Result<HashMap<_, _>, OffsetError>>()?;
    let source_edge_faces = edge_to_face_map(topo, solid)?;
    validate_source_edges(topo, &source_edge_faces, selected)?;
    // Read from the untouched source; refuse only once every other check
    // has passed, so their refusals keep their reasons.
    let mut moved_planes = std::collections::BTreeMap::new();
    for &index in selected {
        let Some(face) = source_faces
            .iter()
            .copied()
            .find(|face| face.index() == index)
        else {
            continue;
        };
        if let FaceSurface::Plane { normal, d } = topo.face(face)?.surface() {
            moved_planes.insert(index, (*normal, d + normal.dot(shifts.face(face))));
        }
    }
    let wall_corners = wall_corners::certify(
        topo,
        &source_edge_faces,
        &wall_corners::Motion::Planes(&moved_planes),
        options.tolerance,
    );

    validate_conical_cap_displacement(
        topo,
        &source_edge_faces,
        selected,
        shifts,
        options.tolerance,
    )?;
    let mut data = OffsetData::new(data_distance, options, Vec::new());
    populate_surfaces(topo, solid, distances, &mut data)?;
    let all_surfaces = data.offset_faces.clone();
    let relevant_faces = move_neighborhood(&source_edge_faces, selected);
    data.offset_faces
        .retain(|face, _| relevant_faces.contains(&face.index()));
    crate::inter3d::intersect_faces_3d(topo, solid, &mut data)?;
    data.offset_faces = all_surfaces;
    crate::inter2d::intersect_pcurves_2d(topo, solid, &mut data)?;
    restore_exact_plane_cylinder_edges::<false>(topo, shifts, &mut data)?;
    validate_rebuilt_edges::<false, _>(topo, &source_edge_faces, selected, &data)?;
    let boundary_maps = build_topology_preserving_wires::<false, _>(
        topo,
        solid,
        shifts,
        &source_edge_faces,
        &mut data,
    )?;
    validate_rebuilt_wires(topo, &source_wire_shapes, &data)?;
    // A uniform move folds too: a cap pushed past the apex of converging
    // planar walls (a drafted block or a tapered prism) turns its rebuilt
    // edges around while every count, the loop-containment check (it reads
    // only faces with inner loops) and watertightness still pass.
    multi::validate_edge_directions(
        topo,
        &source_edge_faces,
        |face| selected.contains(&face),
        &boundary_maps,
    )?;

    let result = crate::assemble::assemble_solid_with_face_map(topo, &data)?;
    super::validate_offset_result(topo, result.solid)?;
    validate_result_topology(
        topo,
        result.solid,
        source_counts,
        source_shell_sizes.as_slice(),
    )?;
    wall_corners?;
    Ok(MoveFacesEntityResult {
        solid: result.solid,
        face_map: result.face_map,
        edge_map: boundary_maps.edges,
        vertex_map: boundary_maps.vertices,
    })
}

fn move_neighborhood<V: std::ops::Deref<Target = [FaceId]>>(
    edge_faces: &std::collections::BTreeMap<usize, V>,
    selected: &HashSet<usize>,
) -> HashSet<usize> {
    let mut relevant = selected.clone();
    for faces in edge_faces.values() {
        if faces.iter().any(|face| selected.contains(&face.index())) {
            relevant.extend(faces.iter().map(|face| face.index()));
        }
    }
    relevant
}

fn restore_exact_plane_cylinder_edges<const REPLACEMENT: bool>(
    topo: &mut Topology,
    shifts: &MoveShifts,
    data: &mut OffsetData,
) -> Result<(), OffsetError> {
    for index in 0..data.intersections.len() {
        let intersection = &data.intersections[index];
        let face_a = data.offset_faces.get(&intersection.face_a).ok_or_else(|| {
            OffsetError::TopologyChange {
                kind: crate::RefusalKind::Unproven,
                face: Some(intersection.face_a),
                edge: Some(intersection.original_edge),
                reason: "first support surface is unavailable".into(),
            }
        })?;
        let face_b = data.offset_faces.get(&intersection.face_b).ok_or_else(|| {
            OffsetError::TopologyChange {
                kind: crate::RefusalKind::Unproven,
                face: Some(intersection.face_b),
                edge: Some(intersection.original_edge),
                reason: "second support surface is unavailable".into(),
            }
        })?;
        let cone_pair = match (&face_a.surface, &face_b.surface) {
            (FaceSurface::Plane { normal, d }, FaceSurface::Cone(cone))
            | (FaceSurface::Cone(cone), FaceSurface::Plane { normal, d }) => {
                Some((*normal, *d, cone.clone()))
            }
            (
                FaceSurface::Plane { .. }
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Nurbs(_),
                FaceSurface::Plane { .. }
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Nurbs(_),
            ) => None,
        };
        if let Some((normal, plane_d, cone)) = cone_pair {
            let source = topo.edge(intersection.original_edge)?.clone();
            let EdgeCurve::Circle(source_circle) = source.curve() else {
                continue;
            };
            let exact = exact_plane_analytic(AnalyticSurface::Cone(&cone), normal, plane_d)?;
            let [ExactIntersectionCurve::Circle(circle)] = exact.as_slice() else {
                continue;
            };
            let tolerance = data.options.tolerance;
            let before_height = (source_circle.center() - cone.apex()).dot(cone.axis());
            let after_height = (circle.center() - cone.apex()).dot(cone.axis());
            if circle.radius() <= tolerance.linear || before_height * after_height <= 0.0 {
                return Err(OffsetError::TopologyChange {
                    kind: conical_cap_refusal_kind(before_height, after_height),
                    face: Some(intersection.face_a),
                    edge: Some(intersection.original_edge),
                    reason: "conical cap reaches or crosses its support apex".into(),
                });
            }
            let curve = EdgeCurve::Circle(Circle3D::new_with_ref(
                circle.center(),
                source_circle.normal(),
                circle.radius(),
                source_circle.u_axis(),
            )?);
            let shift = if REPLACEMENT {
                Vec3::new(0.0, 0.0, 0.0)
            } else {
                shifts.pair(intersection.face_a, intersection.face_b)
            };
            let range = source
                .strict_domain()
                .map_err(|error| OffsetError::TopologyChange {
                    kind: crate::RefusalKind::InvalidInput,
                    face: Some(intersection.face_a),
                    edge: Some(intersection.original_edge),
                    reason: format!("source conical rim has no parameter authority: {error}"),
                })?;
            let edge = add_projected_curve_edge(
                topo,
                intersection.original_edge,
                source.start(),
                source.end(),
                source.tolerance(),
                source.curve(),
                range,
                curve,
                shift,
                data.options.tolerance.linear,
            )?;
            data.intersections[index].new_edges = vec![edge];
            continue;
        }
        let (normal, plane_d, cylinder) = match (&face_a.surface, &face_b.surface) {
            (FaceSurface::Plane { normal, d }, FaceSurface::Cylinder(cylinder))
            | (FaceSurface::Cylinder(cylinder), FaceSurface::Plane { normal, d }) => {
                (*normal, *d, cylinder.clone())
            }
            _ => continue,
        };
        let shift = if REPLACEMENT {
            Vec3::new(0.0, 0.0, 0.0)
        } else if face_a.distance != 0.0 || face_b.distance != 0.0 {
            shifts.pair(intersection.face_a, intersection.face_b)
        } else {
            Vec3::new(0.0, 0.0, 0.0)
        };
        if let Some(edge) = exact_plane_cylinder_edge::<REPLACEMENT>(
            topo,
            intersection.original_edge,
            normal,
            plane_d,
            &cylinder,
            shift,
            data.options.tolerance.linear,
        )? {
            data.intersections[index].new_edges = vec![edge];
        }
    }
    Ok(())
}

fn exact_plane_cylinder_edge<const REPLACEMENT: bool>(
    topo: &mut Topology,
    source_edge: EdgeId,
    normal: Vec3,
    plane_d: f64,
    cylinder: &CylindricalSurface,
    shift: Vec3,
    tolerance: f64,
) -> Result<Option<EdgeId>, OffsetError> {
    let source = topo.edge(source_edge)?;
    let source_curve = source.curve().clone();
    let source_start = source.start();
    let source_end = source.end();
    let source_tolerance = source.tolerance();
    let source_range = source
        .strict_domain()
        .map_err(|error| OffsetError::TopologyChange {
            kind: crate::RefusalKind::InvalidInput,
            face: None,
            edge: Some(source_edge),
            reason: format!("source edge has no valid parameter authority: {error}"),
        })?;

    if matches!(source_curve, EdgeCurve::Line) {
        return parallel_plane_cylinder_edge(
            topo,
            source_start,
            source_end,
            source_tolerance,
            normal,
            plane_d,
            cylinder,
            shift,
            tolerance,
        );
    }

    let exact = exact_plane_analytic(AnalyticSurface::Cylinder(cylinder), normal, plane_d)?;
    let curve = match (&source_curve, exact.as_slice()) {
        (EdgeCurve::Circle(source_circle), [ExactIntersectionCurve::Circle(circle)]) => {
            EdgeCurve::Circle(Circle3D::new_with_ref(
                circle.center(),
                source_circle.normal(),
                circle.radius(),
                source_circle.u_axis(),
            )?)
        }
        (EdgeCurve::Ellipse(source_ellipse), [ExactIntersectionCurve::Ellipse(ellipse)]) => {
            EdgeCurve::Ellipse(Ellipse3D::with_axes(
                ellipse.center(),
                source_ellipse.normal(),
                ellipse.semi_major(),
                ellipse.semi_minor(),
                source_ellipse.u_axis(),
                source_ellipse.v_axis(),
            )?)
        }
        (EdgeCurve::Circle(_), [ExactIntersectionCurve::Ellipse(ellipse)]) if REPLACEMENT => {
            EdgeCurve::Ellipse(ellipse.clone())
        }
        _ => return Ok(None),
    };
    if REPLACEMENT && source_curve.type_tag() != curve.type_tag() {
        return Ok(Some(add_reparameterized_curve_edge(
            topo,
            source_edge,
            source_start,
            source_end,
            source_tolerance,
            source_range,
            curve,
            tolerance,
        )?));
    }
    Ok(Some(add_projected_curve_edge(
        topo,
        source_edge,
        source_start,
        source_end,
        source_tolerance,
        &source_curve,
        source_range,
        curve,
        shift,
        tolerance,
    )?))
}

#[allow(clippy::too_many_arguments)]
fn add_reparameterized_curve_edge(
    topo: &mut Topology,
    source_edge: EdgeId,
    source_start: VertexId,
    source_end: VertexId,
    edge_tolerance: Option<f64>,
    source_range: (f64, f64),
    curve: EdgeCurve,
    tolerance: f64,
) -> Result<EdgeId, OffsetError> {
    let start_vertex = topo.vertex(source_start)?;
    let start_point = start_vertex.point();
    let start_tolerance = start_vertex.tolerance();
    let end_vertex = topo.vertex(source_end)?;
    let end_point = end_vertex.point();
    let end_tolerance = end_vertex.tolerance();
    let vertex_tolerance =
        replacement_vertex_tolerance(start_tolerance, end_tolerance, edge_tolerance, tolerance)
            .map_err(|reason| OffsetError::TopologyChange {
                kind: crate::RefusalKind::Unproven,
                face: None,
                edge: Some(source_edge),
                reason,
            })?;

    let project = |point| match &curve {
        EdgeCurve::Circle(circle) => Some(circle.project(point)),
        EdgeCurve::Ellipse(ellipse) => Some(ellipse.project(point)),
        _ => None,
    };
    let start_parameter = project(start_point).ok_or_else(|| OffsetError::TopologyChange {
        kind: crate::RefusalKind::Unsupported,
        face: None,
        edge: Some(source_edge),
        reason: "changed intersection curve has no exact parameter projector".into(),
    })?;
    let source_span = source_range.1 - source_range.0;
    let end_parameter = if source_start == source_end {
        start_parameter + source_span.signum() * std::f64::consts::TAU
    } else {
        let raw_end = project(end_point).ok_or_else(|| OffsetError::TopologyChange {
            kind: crate::RefusalKind::Unsupported,
            face: None,
            edge: Some(source_edge),
            reason: "changed intersection curve end has no exact parameter projector".into(),
        })?;
        let delta = if source_span.is_sign_negative() {
            -((start_parameter - raw_end).rem_euclid(std::f64::consts::TAU))
        } else {
            (raw_end - start_parameter).rem_euclid(std::f64::consts::TAU)
        };
        start_parameter + delta
    };
    if !start_parameter.is_finite()
        || !end_parameter.is_finite()
        || (end_parameter - start_parameter).abs() <= f64::EPSILON
    {
        return Err(OffsetError::TopologyChange {
            kind: crate::RefusalKind::Unproven,
            face: None,
            edge: Some(source_edge),
            reason: "changed intersection curve has no finite non-zero trim".into(),
        });
    }

    let new_start = curve.evaluate_with_endpoints(start_parameter, start_point, end_point);
    let new_end = curve.evaluate_with_endpoints(end_parameter, start_point, end_point);
    let start = topo.add_vertex(Vertex::new(new_start, vertex_tolerance));
    let end = if source_start == source_end {
        start
    } else {
        topo.add_vertex(Vertex::new(new_end, vertex_tolerance))
    };
    let mut edge = Edge::with_tolerance(start, end, curve, edge_tolerance);
    edge.set_trim(Some((start_parameter, end_parameter)));
    edge.strict_domain()
        .map_err(|error| OffsetError::TopologyChange {
            kind: crate::RefusalKind::Unproven,
            face: None,
            edge: Some(source_edge),
            reason: format!("changed intersection curve has invalid trim authority: {error}"),
        })?;
    Ok(topo.add_edge(edge))
}

#[allow(clippy::too_many_arguments)]
fn parallel_plane_cylinder_edge(
    topo: &mut Topology,
    source_start: VertexId,
    source_end: VertexId,
    edge_tolerance: Option<f64>,
    normal: Vec3,
    plane_d: f64,
    cylinder: &CylindricalSurface,
    shift: Vec3,
    tolerance: f64,
) -> Result<Option<EdgeId>, OffsetError> {
    let axis = cylinder.axis();
    let perpendicular = normal - axis * normal.dot(axis);
    let perpendicular_length = perpendicular.length();
    if perpendicular_length <= tolerance {
        return Ok(None);
    }
    let radial_normal = perpendicular * (1.0 / perpendicular_length);
    let radial_distance = (plane_d - normal.dot(cylinder.origin() - Point3::new(0.0, 0.0, 0.0)))
        / perpendicular_length;
    if radial_distance.abs() > cylinder.radius() + tolerance {
        return Ok(None);
    }
    let foot = cylinder.origin() + radial_normal * radial_distance;
    let branch_direction = axis.cross(radial_normal).normalize()?;
    // A tangent plane (a blend seam) touches along the foot line. Rounding in
    // r² − d² is amplified by the square root, so a plane that is tangent
    // within tolerance would otherwise split into two branches ~1e-7 apart and
    // leave the rebuilt seam off its own vertices.
    let half_span = if (cylinder.radius() - radial_distance.abs()).abs() <= tolerance {
        0.0
    } else {
        cylinder
            .radius()
            .mul_add(cylinder.radius(), -(radial_distance * radial_distance))
            .max(0.0)
            .sqrt()
    };
    let branches = [
        foot + branch_direction * half_span,
        foot - branch_direction * half_span,
    ];
    let source_start_vertex = topo.vertex(source_start)?;
    let source_start_point = source_start_vertex.point() + shift;
    let source_start_tolerance = source_start_vertex.tolerance();
    let source_end_vertex = topo.vertex(source_end)?;
    let source_end_point = source_end_vertex.point() + shift;
    let source_end_tolerance = source_end_vertex.tolerance();
    let vertex_tolerance = replacement_vertex_tolerance(
        source_start_tolerance,
        source_end_tolerance,
        edge_tolerance,
        tolerance,
    )
    .map_err(|reason| OffsetError::TopologyChange {
        kind: crate::RefusalKind::Unproven,
        face: None,
        edge: None,
        reason,
    })?;
    let midpoint = source_start_point + (source_end_point - source_start_point) * 0.5;
    let branch = branches
        .into_iter()
        .min_by(|first, second| {
            distance_to_line(midpoint, *first, axis)
                .total_cmp(&distance_to_line(midpoint, *second, axis))
        })
        .ok_or_else(|| OffsetError::TopologyChange {
            kind: crate::RefusalKind::Unproven,
            face: None,
            edge: None,
            reason: "plane-cylinder intersection has no line branch".into(),
        })?;
    let project = |point: Point3| branch + axis * (point - branch).dot(axis);
    let start = topo.add_vertex(Vertex::new(project(source_start_point), vertex_tolerance));
    let end = topo.add_vertex(Vertex::new(project(source_end_point), vertex_tolerance));
    Ok(Some(topo.add_edge(Edge::with_tolerance(
        start,
        end,
        EdgeCurve::Line,
        edge_tolerance,
    ))))
}

#[allow(clippy::too_many_arguments)]
fn add_projected_curve_edge(
    topo: &mut Topology,
    source_edge: EdgeId,
    source_start: VertexId,
    source_end: VertexId,
    edge_tolerance: Option<f64>,
    source_curve: &EdgeCurve,
    source_range: (f64, f64),
    curve: EdgeCurve,
    shift: Vec3,
    tolerance: f64,
) -> Result<EdgeId, OffsetError> {
    let source_start_vertex = topo.vertex(source_start)?;
    let source_end_vertex = topo.vertex(source_end)?;
    let source_start_point = source_start_vertex.point();
    let source_end_point = source_end_vertex.point();
    let vertex_tolerance = replacement_vertex_tolerance(
        source_start_vertex.tolerance(),
        source_end_vertex.tolerance(),
        edge_tolerance,
        tolerance,
    )
    .map_err(|reason| OffsetError::TopologyChange {
        kind: crate::RefusalKind::Unproven,
        face: None,
        edge: Some(source_edge),
        reason,
    })?;

    let midpoint_parameter = (source_range.1 - source_range.0).mul_add(0.5, source_range.0);
    if !midpoint_parameter.is_finite() {
        return Err(OffsetError::TopologyChange {
            kind: crate::RefusalKind::InvalidInput,
            face: None,
            edge: Some(source_edge),
            reason: "source analytic edge midpoint parameter is not finite".into(),
        });
    }
    for (label, parameter, expected) in [
        ("start", source_range.0, source_start_point),
        ("end", source_range.1, source_end_point),
    ] {
        let actual =
            source_curve.evaluate_with_endpoints(parameter, source_start_point, source_end_point);
        let residual = (actual - expected).length();
        if !residual.is_finite() || residual > vertex_tolerance {
            return Err(OffsetError::TopologyChange {
                kind: crate::RefusalKind::InvalidInput,
                face: None,
                edge: Some(source_edge),
                reason: format!(
                    "source analytic edge {label} misses its parameter authority by {residual} \
                     (tolerance {vertex_tolerance})"
                ),
            });
        }
    }
    let start_point = curve.evaluate_with_endpoints(
        source_range.0,
        source_start_point + shift,
        source_end_point + shift,
    );
    let midpoint = curve.evaluate_with_endpoints(
        midpoint_parameter,
        source_start_point + shift,
        source_end_point + shift,
    );
    let end_point = curve.evaluate_with_endpoints(
        source_range.1,
        source_start_point + shift,
        source_end_point + shift,
    );
    for (label, point) in [
        ("start", start_point),
        ("midpoint", midpoint),
        ("end", end_point),
    ] {
        if point.0.iter().any(|coordinate| !coordinate.is_finite()) {
            return Err(OffsetError::TopologyChange {
                kind: crate::RefusalKind::Unproven,
                face: None,
                edge: Some(source_edge),
                reason: format!("projected analytic edge {label} is not finite"),
            });
        }
    }

    let mut authority_probe =
        Edge::with_tolerance(source_start, source_end, curve.clone(), edge_tolerance);
    authority_probe.set_trim(Some(source_range));
    authority_probe
        .strict_domain()
        .map_err(|error| OffsetError::TopologyChange {
            kind: crate::RefusalKind::Unproven,
            face: None,
            edge: Some(source_edge),
            reason: format!("projected analytic edge has invalid parameter authority: {error}"),
        })?;

    let start = topo.add_vertex(Vertex::new(start_point, vertex_tolerance));
    let end = if source_start == source_end {
        start
    } else {
        topo.add_vertex(Vertex::new(end_point, vertex_tolerance))
    };
    let mut edge = Edge::with_tolerance(start, end, curve, edge_tolerance);
    edge.set_trim(Some(source_range));
    Ok(topo.add_edge(edge))
}

fn replacement_vertex_tolerance(
    start_tolerance: f64,
    end_tolerance: f64,
    edge_tolerance: Option<f64>,
    operation_floor: f64,
) -> Result<f64, String> {
    if !start_tolerance.is_finite()
        || start_tolerance < 0.0
        || !end_tolerance.is_finite()
        || end_tolerance < 0.0
        || edge_tolerance.is_some_and(|value| !value.is_finite() || value < 0.0)
        || !operation_floor.is_finite()
        || operation_floor < 0.0
    {
        return Err(format!(
            "source edge has invalid tolerance authority (start {start_tolerance}, end \
             {end_tolerance}, edge {edge_tolerance:?}, operation floor {operation_floor})"
        ));
    }
    Ok(edge_tolerance.unwrap_or_else(|| start_tolerance.max(end_tolerance).max(operation_floor)))
}

fn distance_to_line(point: Point3, origin: Point3, direction: Vec3) -> f64 {
    let delta = point - origin;
    (delta - direction * delta.dot(direction)).length()
}

#[allow(clippy::too_many_lines)]
fn build_topology_preserving_wires<
    const REPLACEMENT: bool,
    V: std::ops::Deref<Target = [FaceId]>,
>(
    topo: &mut Topology,
    solid: SolidId,
    shifts: &MoveShifts,
    source_edge_faces: &std::collections::BTreeMap<usize, V>,
    data: &mut OffsetData,
) -> Result<BoundaryMaps, OffsetError> {
    let source_edges = solid_edges(topo, solid)?;
    let source_vertices = solid_vertices(topo, solid)?;
    let mut preliminary = HashMap::new();
    for intersection in &data.intersections {
        let [replacement] = intersection.new_edges.as_slice() else {
            return Err(OffsetError::TopologyChange {
                kind: crate::RefusalKind::Unproven,
                face: Some(intersection.face_a),
                edge: Some(intersection.original_edge),
                reason: format!(
                    "support-surface intersection produced {} replacement edges",
                    intersection.new_edges.len()
                ),
            });
        };
        if keeps_source_line(topo, intersection.original_edge, source_edge_faces, data)? {
            continue;
        }
        preliminary.insert(intersection.original_edge.index(), *replacement);
    }

    let selected_vertices: HashSet<_> = data
        .offset_faces
        .iter()
        .filter(|(_, face)| face.distance != 0.0)
        .map(|(&face, _)| remus_topology::explorer::face_vertices(topo, face))
        .collect::<Result<Vec<_>, _>>()?
        .into_iter()
        .flatten()
        .map(remus_topology::arena::Id::index)
        .collect();

    let mut incident_edges: HashMap<usize, Vec<EdgeId>> = HashMap::new();
    for &edge_id in &source_edges {
        let edge = topo.edge(edge_id)?;
        incident_edges
            .entry(edge.start().index())
            .or_default()
            .push(edge_id);
        if edge.end() != edge.start() {
            incident_edges
                .entry(edge.end().index())
                .or_default()
                .push(edge_id);
        }
    }

    let mut vertex_map = HashMap::with_capacity(source_vertices.len());
    for source_vertex in source_vertices {
        let source = topo.vertex(source_vertex)?;
        let point = if selected_vertices.contains(&source_vertex.index()) {
            let predicted = if REPLACEMENT {
                project_to_changed_surface(
                    source.point(),
                    incident_edges
                        .get(&source_vertex.index())
                        .map_or(&[][..], Vec::as_slice),
                    source_edge_faces,
                    data,
                )?
            } else if let Some(shift) = shifts.uniform {
                source.point() + shift
            } else {
                multi::predict_vertex(
                    source.point(),
                    incident_edges
                        .get(&source_vertex.index())
                        .map_or(&[][..], Vec::as_slice),
                    source_edge_faces,
                    data,
                )
            };
            rebuild_vertex_point::<REPLACEMENT, _>(
                topo,
                source_vertex,
                predicted,
                incident_edges
                    .get(&source_vertex.index())
                    .map_or(&[][..], Vec::as_slice),
                &preliminary,
                source_edge_faces,
                data,
            )?
        } else {
            source.point()
        };
        vertex_map.insert(
            source_vertex.index(),
            topo.add_vertex(Vertex::new(point, source.tolerance())),
        );
    }

    let mut edge_map = HashMap::with_capacity(source_edges.len());
    for source_edge in source_edges {
        let source = topo.edge(source_edge)?;
        let start = vertex_map[&source.start().index()];
        let end = vertex_map[&source.end().index()];
        if source.start() != source.end()
            && (topo.vertex(start)?.point() - topo.vertex(end)?.point()).length()
                <= data.options.tolerance.linear
        {
            return Err(OffsetError::TopologyChange {
                kind: crate::RefusalKind::Limit,
                face: source_edge_faces
                    .get(&source_edge.index())
                    .and_then(|faces| multi::named_face(faces, data, shifts.is_per_face())),
                edge: Some(source_edge),
                reason: "move collapsed a non-degenerate source edge".into(),
            });
        }
        let replacement = preliminary.get(&source_edge.index()).copied();
        let curve = replacement.map_or_else(
            || Ok::<_, OffsetError>(source.curve().clone()),
            |replacement| Ok(topo.edge(replacement)?.curve().clone()),
        )?;
        let mut rebuilt = Edge::with_tolerance(start, end, curve, source.tolerance());
        rebuilt.set_trim(if REPLACEMENT && let Some(replacement) = replacement {
            topo.edge(replacement)?.trim()
        } else {
            source.trim()
        });
        reanchor_rebuilt_curve_trim(
            topo,
            source_edge,
            &mut rebuilt,
            data.options.tolerance.linear,
        )?;
        edge_map.insert(source_edge.index(), topo.add_edge(rebuilt));
    }

    let mut wire_map: HashMap<usize, WireId> = HashMap::new();
    let mut faces: Vec<_> = data.offset_faces.keys().copied().collect();
    faces.compact_sort_by_key(|face| face.index());
    for face in faces {
        let source_wires = face_wires(topo, face)?;
        let mut rebuilt_wires = Vec::with_capacity(source_wires.len());
        for source_wire in source_wires {
            let rebuilt = if let Some(&wire) = wire_map.get(&source_wire.index()) {
                wire
            } else {
                let source = topo.wire(source_wire)?;
                let edges = source
                    .edges()
                    .iter()
                    .map(|oriented| {
                        OrientedEdge::new(edge_map[&oriented.edge().index()], oriented.is_forward())
                    })
                    .collect();
                let wire = topo.add_wire(Wire::new(edges, source.is_closed())?);
                wire_map.insert(source_wire.index(), wire);
                wire
            };
            rebuilt_wires.push(rebuilt);
        }
        data.face_wires.insert(face, rebuilt_wires);
    }
    Ok(BoundaryMaps {
        edges: edge_map,
        vertices: vertex_map,
    })
}

/// Whether a straight edge keeps its source carrier instead of the one
/// re-intersected from its faces.
///
/// When neither face moves, the source line is already exact. Re-intersecting
/// two tangent supports (a blend meeting its wall along a ruling) is
/// ill-conditioned: the recomputed line tilts by about the square root of the
/// solver tolerance, and the moved endpoint follows it off the exact
/// line/plane point. A later translation then refuses that edge as not
/// parallel to its move.
fn keeps_source_line<V: std::ops::Deref<Target = [FaceId]>>(
    topo: &Topology,
    edge: EdgeId,
    source_edge_faces: &std::collections::BTreeMap<usize, V>,
    data: &OffsetData,
) -> Result<bool, OffsetError> {
    if !matches!(topo.edge(edge)?.curve(), EdgeCurve::Line) {
        return Ok(false);
    }
    let Some(faces) = source_edge_faces.get(&edge.index()) else {
        return Ok(false);
    };
    // `populate_*surfaces` marks every face it leaves in place with exactly 0.
    Ok(!faces.is_empty()
        && faces.iter().all(|face| {
            data.offset_faces
                .get(face)
                .is_some_and(|surface| surface.distance == 0.0)
        }))
}

/// Vertex reconstruction can slide a shared endpoint along an analytic carrier.
/// Its old angular trim then names a different point even though the new vertex
/// still lies on every incident support. Carry the original branch and winding,
/// but anchor its parameters to the vertices actually installed in the wire.
fn reanchor_rebuilt_curve_trim(
    topo: &Topology,
    source_edge: EdgeId,
    edge: &mut Edge,
    tolerance: f64,
) -> Result<(), OffsetError> {
    let Some(range) = edge.trim() else {
        return Ok(());
    };
    let start_vertex = topo.vertex(edge.start())?;
    let end_vertex = topo.vertex(edge.end())?;
    let start = start_vertex.point();
    let end = end_vertex.point();
    let project = |point| match edge.curve() {
        EdgeCurve::Circle(circle) => Some(circle.project(point)),
        EdgeCurve::Ellipse(ellipse) => Some(ellipse.project(point)),
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => None,
    };
    let Some(start_parameter) = project(start) else {
        return Ok(());
    };
    let end_parameter = project(end).ok_or_else(|| OffsetError::TopologyChange {
        kind: crate::RefusalKind::Unsupported,
        face: None,
        edge: Some(source_edge),
        reason: "rebuilt analytic edge has no endpoint projector".into(),
    })?;
    let nearest_branch = |parameter: f64, reference: f64| {
        reference + (parameter - reference + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU)
            - std::f64::consts::PI
    };
    let first = nearest_branch(start_parameter, range.0);
    let last = if edge.start() == edge.end() {
        first + (range.1 - range.0)
    } else {
        nearest_branch(end_parameter, range.1)
    };
    if !first.is_finite() || !last.is_finite() || (last - first) * (range.1 - range.0) <= 0.0 {
        return Err(OffsetError::TopologyChange {
            kind: crate::RefusalKind::Unproven,
            face: None,
            edge: Some(source_edge),
            reason: "rebuilt analytic edge lost its source trim branch".into(),
        });
    }
    let endpoint_tolerance = replacement_vertex_tolerance(
        start_vertex.tolerance(),
        end_vertex.tolerance(),
        edge.tolerance(),
        tolerance,
    )
    .map_err(|reason| OffsetError::TopologyChange {
        kind: crate::RefusalKind::Unproven,
        face: None,
        edge: Some(source_edge),
        reason,
    })?;
    for (parameter, expected) in [(first, start), (last, end)] {
        let residual =
            (edge.curve().evaluate_with_endpoints(parameter, start, end) - expected).length();
        if !residual.is_finite() || residual > endpoint_tolerance {
            return Err(OffsetError::TopologyChange {
                kind: crate::RefusalKind::Unproven,
                face: None,
                edge: Some(source_edge),
                reason: "rebuilt analytic edge endpoint misses its carrier".into(),
            });
        }
    }
    edge.set_trim(Some((first, last)));
    edge.strict_domain()
        .map_err(|error| OffsetError::TopologyChange {
            kind: crate::RefusalKind::Unproven,
            face: None,
            edge: Some(source_edge),
            reason: format!("rebuilt analytic edge has invalid trim authority: {error}"),
        })?;
    Ok(())
}

fn project_to_changed_surface<V: std::ops::Deref<Target = [FaceId]>>(
    point: Point3,
    incident_edges: &[EdgeId],
    source_edge_faces: &std::collections::BTreeMap<usize, V>,
    data: &OffsetData,
) -> Result<Point3, OffsetError> {
    let changed = incident_edges.iter().find_map(|edge| {
        source_edge_faces.get(&edge.index()).and_then(|faces| {
            faces.iter().find_map(|face| {
                data.offset_faces
                    .get(face)
                    .filter(|candidate| candidate.distance != 0.0)
            })
        })
    });
    let Some(changed) = changed else {
        return Ok(point);
    };
    project_point_to_surface(point, &changed.surface, changed.original)
}

fn project_point_to_surface(
    point: Point3,
    surface: &FaceSurface,
    face: FaceId,
) -> Result<Point3, OffsetError> {
    match surface {
        FaceSurface::Plane { normal, d } => {
            let length_sq = normal.dot(*normal);
            if !length_sq.is_finite() || length_sq <= f64::EPSILON {
                return Err(OffsetError::InvalidInput {
                    reason: "replacement plane has a zero or non-finite normal".into(),
                });
            }
            let origin = Point3::new(0.0, 0.0, 0.0);
            Ok(point + *normal * ((*d - normal.dot(point - origin)) / length_sq))
        }
        FaceSurface::Cylinder(cylinder) => {
            let (u, v) = cylinder.project_point(point);
            Ok(cylinder.evaluate(u, v))
        }
        other => Err(OffsetError::UnsupportedMoveFace {
            face,
            surface_type: other.type_tag(),
            cause: UnsupportedMoveCause::VertexProjectionSurface,
            reason: "replacement vertex projection supports planes and cylinders only".into(),
        }),
    }
}

#[allow(clippy::too_many_arguments)]
fn rebuild_vertex_point<const REPLACEMENT: bool, V: std::ops::Deref<Target = [FaceId]>>(
    topo: &Topology,
    source_vertex: VertexId,
    predicted: Point3,
    incident_edges: &[EdgeId],
    preliminary: &HashMap<usize, EdgeId>,
    source_edge_faces: &std::collections::BTreeMap<usize, V>,
    data: &OffsetData,
) -> Result<Point3, OffsetError> {
    let curves: Vec<_> = incident_edges
        .iter()
        .filter_map(|edge| {
            preliminary.get(&edge.index()).copied().or_else(|| {
                if !REPLACEMENT {
                    return Some(*edge);
                }
                let faces = source_edge_faces.get(&edge.index())?;
                let selected_self_seam = faces.iter().all(|face| {
                    data.offset_faces
                        .get(face)
                        .is_some_and(|surface| surface.distance != 0.0)
                });
                (!selected_self_seam).then_some(*edge)
            })
        })
        .collect();

    let mut candidates = Vec::new();
    candidates.extend(intersect_incident_lines_with_moved_planes(
        topo,
        incident_edges,
        source_edge_faces,
        data,
    )?);
    for (index, &first) in curves.iter().enumerate() {
        for &second in curves.iter().skip(index + 1) {
            if let Some(point) = intersect_replacement_lines(topo, first, second, data)? {
                candidates.push(point);
            }
        }
    }
    candidates
        .compact_sort_by(|a, b| distance_sq(*a, predicted).total_cmp(&distance_sq(*b, predicted)));

    let point = if let Some(point) = candidates
        .into_iter()
        .find(|&point| point_on_curves(topo, point, &curves, data.options.tolerance.linear))
    {
        point
    } else if curves.is_empty() {
        predicted
    } else {
        let mut point = predicted;
        for _ in 0..24 {
            let before = point;
            for &edge in &curves {
                point = project_to_edge(topo, edge, point)?;
            }
            if distance_sq(point, before) <= data.options.tolerance.linear_sq() {
                break;
            }
        }
        point
    };

    if !point_on_curves(topo, point, &curves, data.options.tolerance.linear) {
        // Name a moved face at the vertex (the supports that no longer
        // meet in one point include it), in incident-edge order.
        let vertex_faces: Vec<FaceId> = incident_edges
            .iter()
            .filter_map(|edge| source_edge_faces.get(&edge.index()))
            .flat_map(|faces| faces.iter().copied())
            .collect();
        return Err(OffsetError::TopologyChange {
            kind: crate::RefusalKind::Unproven,
            face: multi::named_face(&vertex_faces, data, true),
            edge: incident_edges.first().copied(),
            reason: format!(
                "moved source vertex {} does not lie on every rebuilt incident edge",
                source_vertex.index()
            ),
        });
    }
    validate_vertex_supports(
        source_vertex,
        point,
        incident_edges,
        source_edge_faces,
        data,
    )?;
    Ok(point)
}

fn intersect_incident_lines_with_moved_planes<V: std::ops::Deref<Target = [FaceId]>>(
    topo: &Topology,
    incident_edges: &[EdgeId],
    source_edge_faces: &std::collections::BTreeMap<usize, V>,
    data: &OffsetData,
) -> Result<Vec<Point3>, OffsetError> {
    let mut moved_planes = Vec::new();
    for edge in incident_edges {
        let Some(faces) = source_edge_faces.get(&edge.index()) else {
            continue;
        };
        for face in faces.iter() {
            let Some(offset_face) = data.offset_faces.get(face) else {
                continue;
            };
            if offset_face.distance == 0.0 {
                continue;
            }
            if let FaceSurface::Plane { normal, d } = offset_face.surface {
                moved_planes.push((normal, d));
            }
        }
    }

    let origin = Point3::new(0.0, 0.0, 0.0);
    let mut candidates = Vec::new();
    for edge in incident_edges {
        let edge = topo.edge(*edge)?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            continue;
        }
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let direction = end - start;
        for &(normal, d) in &moved_planes {
            let denominator = normal.dot(direction);
            if denominator.abs() <= f64::EPSILON * direction.length().max(1.0) {
                continue;
            }
            let parameter = (d - normal.dot(start - origin)) / denominator;
            candidates.push(start + direction * parameter);
        }
    }
    Ok(candidates)
}

fn intersect_replacement_lines(
    topo: &Topology,
    first: EdgeId,
    second: EdgeId,
    data: &OffsetData,
) -> Result<Option<Point3>, OffsetError> {
    let first_edge = topo.edge(first)?;
    let second_edge = topo.edge(second)?;
    if !matches!(first_edge.curve(), EdgeCurve::Line)
        || !matches!(second_edge.curve(), EdgeCurve::Line)
    {
        return Ok(None);
    }
    let p1 = topo.vertex(first_edge.start())?.point();
    let p2 = topo.vertex(first_edge.end())?.point();
    let q1 = topo.vertex(second_edge.start())?.point();
    let q2 = topo.vertex(second_edge.end())?.point();
    let u = p2 - p1;
    let v = q2 - q1;
    let w = p1 - q1;
    let a = u.dot(u);
    let b = u.dot(v);
    let c = v.dot(v);
    let d = u.dot(w);
    let e = v.dot(w);
    let denominator = a.mul_add(c, -(b * b));
    if denominator.abs() <= f64::EPSILON * a.max(c).max(1.0) {
        return Ok(None);
    }
    let s = b.mul_add(e, -(c * d)) / denominator;
    let t = a.mul_add(e, -(b * d)) / denominator;
    let on_first = p1 + u * s;
    let on_second = q1 + v * t;
    if (on_first - on_second).length() > data.options.tolerance.linear {
        return Ok(None);
    }
    Ok(Some(Point3::new(
        0.5 * (on_first.x() + on_second.x()),
        0.5 * (on_first.y() + on_second.y()),
        0.5 * (on_first.z() + on_second.z()),
    )))
}

fn point_on_curves(topo: &Topology, point: Point3, curves: &[EdgeId], tolerance: f64) -> bool {
    curves.iter().all(|&edge| {
        project_to_edge(topo, edge, point)
            .is_ok_and(|projected| (projected - point).length() <= tolerance)
    })
}

fn project_to_edge(topo: &Topology, edge_id: EdgeId, point: Point3) -> Result<Point3, OffsetError> {
    let edge = topo.edge(edge_id)?;
    match edge.curve() {
        EdgeCurve::Line => {
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            let direction = end - start;
            let length_sq = direction.dot(direction);
            if length_sq <= f64::EPSILON {
                return Ok(start);
            }
            Ok(start + direction * ((point - start).dot(direction) / length_sq))
        }
        EdgeCurve::Circle(circle) => Ok(circle.evaluate(circle.project(point))),
        EdgeCurve::Ellipse(ellipse) => Ok(ellipse.evaluate(ellipse.project(point))),
        EdgeCurve::Hyperbola(hyperbola) => Ok(hyperbola.evaluate(hyperbola.project(point))),
        EdgeCurve::Parabola(parabola) => Ok(parabola.evaluate(parabola.project(point))),
        EdgeCurve::NurbsCurve(_) => Err(OffsetError::TopologyChange {
            kind: crate::RefusalKind::Unsupported,
            face: None,
            edge: Some(edge_id),
            reason: "move-face vertex reconstruction does not approximate NURBS edges".into(),
        }),
    }
}

fn validate_vertex_supports<V: std::ops::Deref<Target = [FaceId]>>(
    source_vertex: VertexId,
    point: Point3,
    incident_edges: &[EdgeId],
    source_edge_faces: &std::collections::BTreeMap<usize, V>,
    data: &OffsetData,
) -> Result<(), OffsetError> {
    let mut faces = HashSet::new();
    for edge in incident_edges {
        if let Some(adjacent) = source_edge_faces.get(&edge.index()) {
            faces.extend(adjacent.iter().copied());
        }
    }
    let tolerance = data.options.tolerance;
    for face in faces {
        let Some(offset_face) = data.offset_faces.get(&face) else {
            continue;
        };
        let residual = match &offset_face.surface {
            FaceSurface::Plane { normal, d } => {
                let vector = point - Point3::new(0.0, 0.0, 0.0);
                (normal.dot(vector) - d).abs()
            }
            FaceSurface::Cylinder(cylinder) => {
                let delta = point - cylinder.origin();
                let radial = delta - cylinder.axis() * delta.dot(cylinder.axis());
                (radial.length() - cylinder.radius()).abs()
            }
            FaceSurface::Cone(cone) => {
                let (u, v) = cone.project_point(point);
                (cone.evaluate(u, v) - point).length()
            }
            other => {
                return Err(OffsetError::UnsupportedMoveFace {
                    face,
                    surface_type: other.type_tag(),
                    cause: UnsupportedMoveCause::VertexSupportSurface,
                    reason: format!(
                        "surface constrains moved source vertex {}",
                        source_vertex.index()
                    ),
                });
            }
        };
        let scale = [point.x().abs(), point.y().abs(), point.z().abs(), 1.0]
            .into_iter()
            .fold(1.0_f64, f64::max);
        if residual > tolerance.linear.max(tolerance.relative * scale) {
            return Err(OffsetError::TopologyChange {
                kind: crate::RefusalKind::Unproven,
                face: Some(face),
                edge: incident_edges.first().copied(),
                reason: format!(
                    "moved source vertex {} misses its support surface by {residual}",
                    source_vertex.index()
                ),
            });
        }
    }
    Ok(())
}

fn distance_sq(first: Point3, second: Point3) -> f64 {
    let delta = first - second;
    delta.dot(delta)
}

fn effective_plane(topo: &Topology, face: FaceId) -> Result<(Vec3, f64), OffsetError> {
    let face_data = topo.face(face)?;
    let FaceSurface::Plane { normal, d } = face_data.surface() else {
        return Err(OffsetError::UnsupportedMoveFace {
            face,
            surface_type: face_data.surface().type_tag(),
            cause: UnsupportedMoveCause::NonPlanarSelection,
            reason: "phase 4.1 moves planar faces only".into(),
        });
    };
    if face_data.is_reversed() {
        Ok((-*normal, -*d))
    } else {
        Ok((*normal, *d))
    }
}

fn validate_replacement(
    topo: &Topology,
    face: FaceId,
    replacement: FaceSurface,
    tolerance: remus_math::tolerance::Tolerance,
) -> Result<FaceSurface, OffsetError> {
    let source = topo.face(face)?.surface();
    match (source, replacement) {
        (
            FaceSurface::Plane {
                normal: source_normal,
                ..
            },
            FaceSurface::Plane { normal, d },
        ) => {
            if normal.0.iter().any(|value| !value.is_finite()) || !d.is_finite() {
                return Err(OffsetError::InvalidInput {
                    reason: "replacement plane must be finite".into(),
                });
            }
            let length = normal.length();
            if length <= f64::EPSILON {
                return Err(OffsetError::InvalidInput {
                    reason: "replacement plane normal must be non-zero".into(),
                });
            }
            let normal = normal * (1.0 / length);
            let source_normal = source_normal.normalize()?;
            if normal.dot(source_normal) <= tolerance.angular {
                return Err(OffsetError::UnsupportedMoveFace {
                    face,
                    surface_type: "plane",
                    cause: UnsupportedMoveCause::ReplacementPlaneOrientation,
                    reason: "replacement plane reverses or turns through the source face".into(),
                });
            }
            Ok(FaceSurface::Plane {
                normal,
                d: d / length,
            })
        }
        (FaceSurface::Cylinder(source), FaceSurface::Cylinder(replacement)) => {
            if !replacement.radius().is_finite()
                || replacement.radius() <= tolerance.linear
                || replacement
                    .origin()
                    .0
                    .iter()
                    .any(|value| !value.is_finite())
                || replacement.axis().0.iter().any(|value| !value.is_finite())
            {
                return Err(OffsetError::InvalidInput {
                    reason: "replacement cylinder must be finite with a positive radius".into(),
                });
            }
            if source.axis().dot(replacement.axis()) < 1.0 - tolerance.angular {
                return Err(OffsetError::UnsupportedMoveFace {
                    face,
                    surface_type: "cylinder",
                    cause: UnsupportedMoveCause::ReplacementCylinderAxisDirection,
                    reason: "qualified replacement cylinders preserve the source axis direction"
                        .into(),
                });
            }
            let delta = replacement.origin() - source.origin();
            let radial = delta - source.axis() * delta.dot(source.axis());
            if radial.length() > tolerance.linear {
                return Err(OffsetError::UnsupportedMoveFace {
                    face,
                    surface_type: "cylinder",
                    cause: UnsupportedMoveCause::ReplacementCylinderAxisOffset,
                    reason: "qualified replacement cylinders are coaxial with the source".into(),
                });
            }
            Ok(FaceSurface::Cylinder(replacement))
        }
        (source, replacement) => Err(OffsetError::UnsupportedMoveFace {
            face,
            surface_type: replacement.type_tag(),
            cause: UnsupportedMoveCause::ReplacementSurfacePair,
            reason: format!(
                "qualified replace-surface does not change {} to {}",
                source.type_tag(),
                replacement.type_tag()
            ),
        }),
    }
}

fn replacement_displacement(
    topo: &Topology,
    face: FaceId,
    replacement: &FaceSurface,
) -> Result<f64, OffsetError> {
    let vertices = remus_topology::explorer::face_vertices(topo, face)?;
    if vertices.is_empty() {
        return Err(OffsetError::TopologyChange {
            kind: crate::RefusalKind::InvalidInput,
            face: Some(face),
            edge: None,
            reason: "replacement face has no boundary vertices".into(),
        });
    }
    vertices.into_iter().try_fold(0.0_f64, |maximum, vertex| {
        let point = topo.vertex(vertex)?.point();
        let projected = project_point_to_surface(point, replacement, face)?;
        Ok(maximum.max((projected - point).length()))
    })
}

fn validate_replacement_clearance<V: std::ops::Deref<Target = [FaceId]>>(
    topo: &Topology,
    selected: FaceId,
    replacement: &FaceSurface,
    edge_faces: &std::collections::BTreeMap<usize, V>,
    tolerance: remus_math::tolerance::Tolerance,
) -> Result<(), OffsetError> {
    let selected_face = topo.face(selected)?;
    let selected_vertices: HashSet<_> = remus_topology::explorer::face_vertices(topo, selected)?
        .into_iter()
        .map(VertexId::index)
        .collect();
    if let FaceSurface::Cylinder(cylinder) = replacement
        && !selected_face.is_reversed()
    {
        // The four-edge quarter sector keeps its sector-exact certificate;
        // every other outward wall takes the general partial-turn one.
        return if quarter_shaped(topo, selected)? {
            quarter_cylinder::validate_clearance(topo, selected, cylinder, edge_faces, tolerance)
        } else {
            partial_cylinder::validate_clearance(topo, selected, cylinder, edge_faces, tolerance)
        };
    }

    for (&edge_index, faces) in edge_faces {
        if faces.contains(&selected) {
            continue;
        }
        let edge_id =
            topo.edge_id_from_index(edge_index)
                .ok_or_else(|| OffsetError::TopologyChange {
                    kind: crate::RefusalKind::InvalidInput,
                    face: Some(selected),
                    edge: None,
                    reason: format!("source edge {edge_index} is unavailable"),
                })?;
        let edge = topo.edge(edge_id)?;
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let scale = [
            start.x().abs(),
            start.y().abs(),
            start.z().abs(),
            end.x().abs(),
            end.y().abs(),
            end.z().abs(),
            1.0,
        ]
        .into_iter()
        .fold(1.0_f64, f64::max);
        let linear = tolerance.linear.max(tolerance.relative * scale);
        let clear = match replacement {
            FaceSurface::Plane { normal, d } => {
                let orientation = if selected_face.is_reversed() {
                    -1.0
                } else {
                    1.0
                };
                let normal = *normal * orientation;
                let d = *d * orientation;
                let origin = Point3::new(0.0, 0.0, 0.0);
                let center_value = |point: Point3| normal.dot(point - origin) - d;
                let maximum = match edge.curve() {
                    EdgeCurve::Line => [
                        (!selected_vertices.contains(&edge.start().index()))
                            .then(|| center_value(start)),
                        (!selected_vertices.contains(&edge.end().index()))
                            .then(|| center_value(end)),
                    ]
                    .into_iter()
                    .flatten()
                    .fold(f64::NEG_INFINITY, f64::max),
                    EdgeCurve::Circle(circle) => {
                        let radial = circle.radius()
                            * normal
                                .dot(circle.u_axis())
                                .hypot(normal.dot(circle.v_axis()));
                        center_value(circle.center()) + radial
                    }
                    EdgeCurve::Ellipse(ellipse) => {
                        let u = ellipse.semi_major() * normal.dot(ellipse.u_axis());
                        let v = ellipse.semi_minor() * normal.dot(ellipse.v_axis());
                        center_value(ellipse.center()) + u.hypot(v)
                    }
                    other => {
                        return Err(OffsetError::TopologyChange {
                            kind: crate::RefusalKind::Unproven,
                            face: Some(selected),
                            edge: Some(edge_id),
                            reason: format!(
                                "cannot prove replacement-plane clearance against a nonadjacent {} edge",
                                other.type_tag()
                            ),
                        });
                    }
                };
                maximum <= linear
            }
            FaceSurface::Cylinder(cylinder) => match edge.curve() {
                EdgeCurve::Line => {
                    // Tangency creates a new contact and cannot preserve the
                    // source adjacency graph, even without crossing the edge.
                    minimum_segment_axis_distance(start, end, cylinder) > cylinder.radius() + linear
                }
                other => {
                    return Err(OffsetError::TopologyChange {
                        kind: crate::RefusalKind::Unproven,
                        face: Some(selected),
                        edge: Some(edge_id),
                        reason: format!(
                            "cannot prove replacement-bore clearance against a nonadjacent {} edge",
                            other.type_tag()
                        ),
                    });
                }
            },
            _ => unreachable!("replacement validation limits the surface variants"),
        };
        if !clear {
            return Err(OffsetError::TopologyChange {
                kind: crate::RefusalKind::Unproven,
                face: Some(selected),
                edge: Some(edge_id),
                reason: "replacement surface crosses a nonadjacent source boundary".into(),
            });
        }
    }
    Ok(())
}

fn minimum_segment_axis_distance(start: Point3, end: Point3, cylinder: &CylindricalSurface) -> f64 {
    let axis = cylinder.axis();
    let offset = start - cylinder.origin();
    let direction = end - start;
    let radial_offset = offset - axis * offset.dot(axis);
    let radial_direction = direction - axis * direction.dot(axis);
    let denominator = radial_direction.dot(radial_direction);
    let parameter = if denominator <= f64::EPSILON {
        0.0
    } else {
        (-radial_offset.dot(radial_direction) / denominator).clamp(0.0, 1.0)
    };
    (radial_offset + radial_direction * parameter).length()
}

fn populate_replacement_surfaces(
    topo: &Topology,
    solid: SolidId,
    selected: FaceId,
    replacement: FaceSurface,
    marker: f64,
    data: &mut OffsetData,
) -> Result<(), OffsetError> {
    let solid_data = topo.solid(solid)?;
    for shell_id in
        std::iter::once(solid_data.outer_shell()).chain(solid_data.inner_shells().iter().copied())
    {
        let faces = topo.shell(shell_id)?.faces().to_vec();
        data.shell_faces.push(faces.clone());
        for face_id in faces {
            let face = topo.face(face_id)?;
            data.offset_faces.insert(
                face_id,
                OffsetFace {
                    original: face_id,
                    surface: if face_id == selected {
                        replacement.clone()
                    } else {
                        face.surface().clone()
                    },
                    distance: if face_id == selected { marker } else { 0.0 },
                    status: OffsetStatus::Done,
                },
            );
        }
    }
    Ok(())
}

fn populate_surfaces(
    topo: &Topology,
    solid: SolidId,
    distances: &HashMap<usize, f64>,
    data: &mut OffsetData,
) -> Result<(), OffsetError> {
    let solid_data = topo.solid(solid)?;
    for shell_id in
        std::iter::once(solid_data.outer_shell()).chain(solid_data.inner_shells().iter().copied())
    {
        let faces = topo.shell(shell_id)?.faces().to_vec();
        data.shell_faces.push(faces.clone());
        for face_id in faces {
            let face = topo.face(face_id)?;
            let mut surface = face.surface().clone();
            let face_distance = if let Some(&distance) = distances.get(&face_id.index()) {
                let FaceSurface::Plane { d, .. } = &mut surface else {
                    return Err(OffsetError::UnsupportedMoveFace {
                        face: face_id,
                        surface_type: face.surface().type_tag(),
                        cause: UnsupportedMoveCause::NonPlanarSelection,
                        reason: "phase 4.1 moves planar faces only".into(),
                    });
                };
                let signed = if face.is_reversed() {
                    -distance
                } else {
                    distance
                };
                *d += signed;
                signed
            } else {
                0.0
            };
            data.offset_faces.insert(
                face_id,
                OffsetFace {
                    original: face_id,
                    surface,
                    distance: face_distance,
                    status: OffsetStatus::Done,
                },
            );
        }
    }
    Ok(())
}

fn validate_source_edges<V: std::ops::Deref<Target = [FaceId]>>(
    topo: &Topology,
    edge_faces: &std::collections::BTreeMap<usize, V>,
    selected: &HashSet<usize>,
) -> Result<(), OffsetError> {
    for (&edge_index, faces) in edge_faces {
        let edge =
            topo.edge_id_from_index(edge_index)
                .ok_or_else(|| OffsetError::TopologyChange {
                    kind: crate::RefusalKind::InvalidInput,
                    face: None,
                    edge: None,
                    reason: format!("source edge {edge_index} is unavailable"),
                })?;
        if faces.len() != 2 {
            return Err(OffsetError::TopologyChange {
                kind: crate::RefusalKind::InvalidInput,
                face: faces.first().copied(),
                edge: Some(edge),
                reason: format!("source edge has {} face uses, expected 2", faces.len()),
            });
        }
        if faces[0] == faces[1] {
            continue;
        }
        let boundary = selected.contains(&faces[0].index()) ^ selected.contains(&faces[1].index());
        if !boundary {
            continue;
        }
        let (selected_face, neighbor) = if selected.contains(&faces[0].index()) {
            (faces[0], faces[1])
        } else {
            (faces[1], faces[0])
        };
        let neighbor_face = topo.face(neighbor)?;
        let axial_cone = if let FaceSurface::Cone(cone) = neighbor_face.surface() {
            let normal = topo.face(selected_face)?.effective_plane_normal();
            normal.is_some_and(|normal| {
                normal.cross(cone.axis()).length() <= Tolerance::new().angular
            }) && matches!(topo.edge(edge)?.curve(), EdgeCurve::Circle(circle)
                    if circle.normal().cross(cone.axis()).length() <= Tolerance::new().angular)
        } else {
            false
        };
        if !axial_cone
            && !matches!(
                neighbor_face.surface(),
                FaceSurface::Plane { .. } | FaceSurface::Cylinder(_)
            )
        {
            return Err(OffsetError::UnsupportedMoveFace {
                face: neighbor,
                surface_type: neighbor_face.surface().type_tag(),
                cause: UnsupportedMoveCause::UnsupportedNeighbor {
                    selected: selected_face,
                    selected_surface_type: topo.face(selected_face)?.surface().type_tag(),
                    edge,
                },
                reason: format!(
                    "face is adjacent to selected move boundary edge {}",
                    edge.index()
                ),
            });
        }
    }
    Ok(())
}

/// Distinguish apex contact or a nappe change from the radius clearance margin.
fn conical_cap_refusal_kind(before: f64, after: f64) -> crate::RefusalKind {
    if after == 0.0 || (before < 0.0 && after > 0.0) || (before > 0.0 && after < 0.0) {
        crate::RefusalKind::Limit
    } else {
        crate::RefusalKind::Unproven
    }
}

/// Check the cone's supported nappe before intersection and vertex projection.
/// Otherwise a cap past the tip can fail later with an unrelated projection
/// residual instead of reporting its actual travel limit.
fn validate_conical_cap_displacement<V: std::ops::Deref<Target = [FaceId]>>(
    topo: &Topology,
    edge_faces: &std::collections::BTreeMap<usize, V>,
    selected: &HashSet<usize>,
    shifts: &MoveShifts,
    tolerance: Tolerance,
) -> Result<(), OffsetError> {
    for (&index, faces) in edge_faces {
        let Some(&face) = faces.iter().find(|face| selected.contains(&face.index())) else {
            continue;
        };
        let Some(&support) = faces.iter().find(|face| !selected.contains(&face.index())) else {
            continue;
        };
        let FaceSurface::Cone(cone) = topo.face(support)?.surface() else {
            continue;
        };
        let edge = topo
            .edge_id_from_index(index)
            .ok_or_else(|| OffsetError::TopologyChange {
                kind: crate::RefusalKind::InvalidInput,
                face: Some(face),
                edge: None,
                reason: "conical cap lost its source edge".into(),
            })?;
        let EdgeCurve::Circle(circle) = topo.edge(edge)?.curve() else {
            continue;
        };
        let before = (circle.center() - cone.apex()).dot(cone.axis());
        let after = before + shifts.face(face).dot(cone.axis());
        if before * after <= 0.0 || after.abs() * cone.half_angle().tan() <= tolerance.linear {
            return Err(OffsetError::TopologyChange {
                kind: conical_cap_refusal_kind(before, after),
                face: Some(face),
                edge: Some(edge),
                reason: "conical cap reaches or crosses its support apex".into(),
            });
        }
    }
    Ok(())
}

fn validate_rebuilt_edges<const ALLOW_CONIC_CHANGE: bool, V: std::ops::Deref<Target = [FaceId]>>(
    topo: &Topology,
    source_edge_faces: &std::collections::BTreeMap<usize, V>,
    selected: &HashSet<usize>,
    data: &OffsetData,
) -> Result<(), OffsetError> {
    for (&edge_index, faces) in source_edge_faces {
        if faces.len() == 2 && faces[0] == faces[1] {
            continue;
        }
        let edge =
            topo.edge_id_from_index(edge_index)
                .ok_or_else(|| OffsetError::TopologyChange {
                    kind: crate::RefusalKind::InvalidInput,
                    face: faces.first().copied(),
                    edge: None,
                    reason: format!("source edge {edge_index} is unavailable"),
                })?;
        let matches: Vec<_> = data
            .intersections
            .iter()
            .filter(|intersection| intersection.original_edge == edge)
            .collect();
        let affected = faces.iter().any(|face| selected.contains(&face.index()));
        if !affected && matches.is_empty() {
            continue;
        }
        if matches.len() != 1 || matches[0].new_edges.len() != 1 {
            return Err(OffsetError::TopologyChange {
                kind: crate::RefusalKind::Unproven,
                face: faces.first().copied(),
                edge: Some(edge),
                reason: format!(
                    "support-surface intersection produced {} records and {} replacement edges",
                    matches.len(),
                    matches.first().map_or(0, |item| item.new_edges.len())
                ),
            });
        }
        let source_curve = topo.edge(edge)?.curve();
        let source_kind = source_curve.type_tag();
        let replacement = matches[0].new_edges[0];
        let replacement_curve = topo.edge(replacement)?.curve();
        let replacement_kind = replacement_curve.type_tag();
        let qualified_conic_change = matches!(
            (source_curve, replacement_curve),
            (EdgeCurve::Circle(_), EdgeCurve::Ellipse(_))
        );
        if source_kind != replacement_kind && !(ALLOW_CONIC_CHANGE && qualified_conic_change) {
            return Err(OffsetError::TopologyChange {
                kind: crate::RefusalKind::Unproven,
                face: faces.first().copied(),
                edge: Some(edge),
                reason: format!(
                    "intersection curve changed from {source_kind} to {replacement_kind}"
                ),
            });
        }
    }
    Ok(())
}

fn validate_rebuilt_wires(
    topo: &Topology,
    source_wire_shapes: &HashMap<FaceId, Vec<usize>>,
    data: &OffsetData,
) -> Result<(), OffsetError> {
    for (&face, expected) in source_wire_shapes {
        let Some(wires) = data.face_wires.get(&face) else {
            return Err(OffsetError::TopologyChange {
                kind: crate::RefusalKind::Unproven,
                face: Some(face),
                edge: None,
                reason: "support-surface intersections did not form a closed face".into(),
            });
        };
        let mut actual = wires
            .iter()
            .map(|&wire| topo.wire(wire).map(|item| item.edges().len()))
            .collect::<Result<Vec<_>, _>>()?;
        actual.compact_sort_unstable();
        if &actual != expected {
            return Err(OffsetError::TopologyChange {
                kind: crate::RefusalKind::Unproven,
                face: Some(face),
                edge: None,
                reason: format!("wire edge counts changed from {expected:?} to {actual:?}"),
            });
        }
    }
    Ok(())
}

fn validate_result_topology(
    topo: &Topology,
    result: SolidId,
    source_counts: (usize, usize, usize),
    source_shell_sizes: &[usize],
) -> Result<(), OffsetError> {
    let result_counts = solid_entity_counts(topo, result)?;
    if result_counts != source_counts {
        return Err(OffsetError::TopologyChange {
            kind: crate::RefusalKind::Unproven,
            face: None,
            edge: None,
            reason: format!(
                "entity counts changed from {source_counts:?} to {result_counts:?} (F, E, V)"
            ),
        });
    }
    let result_shell_sizes = shell_face_counts(topo, result)?;
    if result_shell_sizes != source_shell_sizes {
        return Err(OffsetError::TopologyChange {
            kind: crate::RefusalKind::Unproven,
            face: None,
            edge: None,
            reason: format!(
                "shell face counts changed from {source_shell_sizes:?} to {result_shell_sizes:?}"
            ),
        });
    }
    Ok(())
}

fn shell_face_counts(topo: &Topology, solid: SolidId) -> Result<Vec<usize>, OffsetError> {
    let solid_data = topo.solid(solid)?;
    std::iter::once(solid_data.outer_shell())
        .chain(solid_data.inner_shells().iter().copied())
        .map(|shell| Ok(topo.shell(shell)?.faces().len()))
        .collect()
}

fn wire_shape(topo: &Topology, face: FaceId) -> Result<Vec<usize>, OffsetError> {
    let mut shape = face_wires(topo, face)?
        .into_iter()
        .map(|wire| Ok(topo.wire(wire)?.edges().len()))
        .collect::<Result<Vec<_>, OffsetError>>()?;
    shape.compact_sort_unstable();
    Ok(shape)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::expect_used, clippy::unwrap_used)]

    use super::*;

    /// `replace_surface_with_entity_map` before its rollback scope, verbatim.
    fn legacy_replace_surface_with_entity_map(
        topo: &mut Topology,
        solid: SolidId,
        face: FaceId,
        replacement: FaceSurface,
    ) -> Result<MoveFacesEntityResult, OffsetError> {
        let snapshot = topo.clone();
        let result = replace_surface_impl(topo, solid, face, replacement, Clearance::Certify)
            .map(|deferred| deferred.result);
        if result.is_err() {
            topo.restore_preserving_handle_slots(&snapshot);
        }
        result
    }

    /// The operation under its rollback scope, or under the full-copy
    /// restore it replaced (`legacy`). A `late_fault` refuses a committed
    /// result after every write: the dirtiest refusal the operation can
    /// make, which its own corpus refusals (all pre-write) never reach.
    fn replace_surface_under(
        legacy: bool,
        late_fault: bool,
        topo: &mut Topology,
        (solid, face, replacement): (SolidId, FaceId, FaceSurface),
    ) -> Result<MoveFacesEntityResult, OffsetError> {
        if !late_fault {
            return if legacy {
                legacy_replace_surface_with_entity_map(topo, solid, face, replacement)
            } else {
                replace_surface_with_entity_map(topo, solid, face, replacement)
            };
        }
        let fault = |result: Result<MoveFacesEntityResult, OffsetError>| {
            result.and_then(|_| {
                Err(OffsetError::InvalidInput {
                    reason: "late fault".into(),
                })
            })
        };
        if legacy {
            let snapshot = topo.clone();
            let result = fault(
                replace_surface_impl(topo, solid, face, replacement, Clearance::Certify)
                    .map(|deferred| deferred.result),
            );
            if result.is_err() {
                topo.restore_preserving_handle_slots(&snapshot);
            }
            result
        } else {
            let snapshot = remus_topology::transaction::RollbackSnapshot::capture(topo);
            let result = fault(
                replace_surface_impl(topo, solid, face, replacement, Clearance::Certify)
                    .map(|deferred| deferred.result),
            );
            if result.is_err() {
                snapshot.restore_like_copy(topo);
                topo.normalize_as_restored();
            } else {
                snapshot.commit(topo);
            }
            result
        }
    }

    fn outcome(result: &Result<MoveFacesEntityResult, OffsetError>) -> String {
        fn sorted<V: std::fmt::Debug>(map: &HashMap<usize, V>) -> Vec<(usize, &V)> {
            let mut entries: Vec<_> = map.iter().map(|(k, v)| (*k, v)).collect();
            entries.sort_unstable_by_key(|(k, _)| *k);
            entries
        }
        match result {
            Ok(r) => format!(
                "{:?} {:?} {:?} {:?}",
                r.solid,
                sorted(&r.face_map),
                sorted(&r.edge_map),
                sorted(&r.vertex_map)
            ),
            Err(error) => format!("refused: {error}"),
        }
    }

    #[test]
    fn replace_surface_rollback_scope_matches_the_full_copy_restore() {
        use remus_operations::{boolean, primitives, transform};
        let mut base = Topology::new();
        let blank = primitives::make_box(&mut base, 60.0, 40.0, 10.0).unwrap();
        let tool = primitives::make_cylinder(&mut base, 4.0, 30.0).unwrap();
        transform::transform_solid(
            &mut base,
            tool,
            &remus_math::mat::Mat4::translation(10.0, 10.0, -10.0),
        )
        .unwrap();
        let plate = boolean::boolean(&mut base, boolean::BooleanOp::Cut, blank, tool).unwrap();
        let mut cases = Vec::new();
        for face in solid_faces(&base, plate).unwrap() {
            let surface = base.face(face).unwrap().surface();
            if let FaceSurface::Plane { normal, d } = surface {
                for delta in [-60.0, -5.0, -0.5, 0.25, 3.0, 45.0] {
                    let (normal, d) = (*normal, d + delta);
                    cases.push((face, FaceSurface::Plane { normal, d }));
                }
                // Tilted supports through a point of the source plane.
                let through = Point3::new(0.0, 0.0, 0.0) + *normal * *d;
                let side = if normal.x().abs() < 0.9 {
                    Vec3::new(1.0, 0.0, 0.0)
                } else {
                    Vec3::new(0.0, 1.0, 0.0)
                };
                for tilt in [0.05, 0.4, 2.0, 8.0] {
                    for shift in [0.0, 2.0] {
                        let normal = *normal + side * tilt;
                        let d = normal.dot(through - Point3::new(0.0, 0.0, 0.0)) + shift;
                        cases.push((face, FaceSurface::Plane { normal, d }));
                    }
                }
            } else if let FaceSurface::Cylinder(c) = surface {
                for radius in [1.0, 3.5, 5.0, 9.0, 11.0, 50.0] {
                    let cylinder =
                        CylindricalSurface::with_ref_dir(c.origin(), c.axis(), radius, c.x_axis())
                            .unwrap();
                    cases.push((face, FaceSurface::Cylinder(cylinder)));
                }
            }
        }
        // The same document taken off the restore fixed point, as a sketch
        // workflow did before `delete_solid` retained a loose face's
        // boundary: a profile face extruded (its edges shared with the
        // bottom cap), then the extrusion deleted. That deletion dropped the
        // standalone profile face's index entries while its loops stayed
        // live, so the full-copy restore rebuilt them on every refusal. The
        // delete now keeps the profile, so its old retirement is applied
        // directly.
        let mut off_fixed_point = base.clone();
        let square = [
            (100.0, 100.0),
            (104.0, 100.0),
            (104.0, 103.0),
            (100.0, 103.0),
        ]
        .map(|(x, y)| Point3::new(x, y, 0.0));
        let profile =
            remus_topology::builder::make_polygon_wire(&mut off_fixed_point, &square, 1e-7)
                .and_then(|wire| {
                    remus_topology::builder::make_face_from_wire(&mut off_fixed_point, wire)
                })
                .unwrap();
        let extruded = remus_operations::extrude::extrude(
            &mut off_fixed_point,
            profile,
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
        )
        .unwrap();
        off_fixed_point.delete_solid(extruded).unwrap();
        assert!(off_fixed_point.is_restore_fixed_point());
        off_fixed_point
            .retire_loose_face_boundary_like_legacy_delete(profile)
            .unwrap();
        assert!(base.is_restore_fixed_point());
        assert!(!off_fixed_point.is_restore_fixed_point());
        let (mut refusals, mut late_faults, mut rebuilt) = (0, 0, 0);
        for base in [&base, &off_fixed_point] {
            for scoped in [false, true] {
                for late_fault in [false, true] {
                    for (face, replacement) in &cases {
                        let mut current = base.clone();
                        let mut legacy = base.clone();
                        let outer = scoped.then(|| {
                            (
                                remus_topology::transaction::RollbackSnapshot::capture(
                                    &mut current,
                                ),
                                remus_topology::transaction::RollbackSnapshot::capture(&mut legacy),
                            )
                        });
                        let call = (plate, *face, replacement.clone());
                        let new =
                            replace_surface_under(false, late_fault, &mut current, call.clone());
                        let old = replace_surface_under(true, late_fault, &mut legacy, call);
                        let context = format!("{face:?} {replacement:?} late fault {late_fault}");
                        assert_eq!(outcome(&new), outcome(&old), "{context}");
                        assert_eq!(format!("{current:?}"), format!("{legacy:?}"), "{context}");
                        if new.is_err() {
                            refusals += 1;
                            late_faults += usize::from(outcome(&new).ends_with("late fault"));
                            if base.is_restore_fixed_point() {
                                remus_topology::validation::validate_boundary_authority(&current)
                                    .unwrap();
                            } else {
                                assert!(current.is_restore_fixed_point(), "{context}");
                                rebuilt += 1;
                            }
                            assert_eq!(
                                solid_faces(&current, plate).unwrap(),
                                solid_faces(base, plate).unwrap()
                            );
                        }
                        if let Some((current_scope, legacy_scope)) = outer {
                            current_scope.restore(&mut current);
                            legacy_scope.restore(&mut legacy);
                            assert_eq!(format!("{current:?}"), format!("{legacy:?}"), "{context}");
                        }
                    }
                }
            }
        }
        // Corpus refusals all happen before the first write; the injected
        // late faults roll back every write of a committed edit. Half of the
        // refusals start off the fixed point.
        assert!(
            refusals > late_faults && late_faults >= 16 && rebuilt * 2 == refusals,
            "{refusals} {late_faults} {rebuilt}"
        );
    }

    fn assert_edge_oracles(topo: &Topology, edge_id: EdgeId, expected_range: (f64, f64)) {
        let edge = topo.edge(edge_id).unwrap();
        let range = edge.strict_domain().expect("explicit projected authority");
        assert_eq!(range.0.to_bits(), expected_range.0.to_bits());
        assert_eq!(range.1.to_bits(), expected_range.1.to_bits());
        let start = topo.vertex(edge.start()).unwrap().point();
        let end = topo.vertex(edge.end()).unwrap().point();
        assert!(
            (edge.curve().evaluate_with_endpoints(range.0, start, end) - start).length() < 1e-9
        );
        assert!((edge.curve().evaluate_with_endpoints(range.1, start, end) - end).length() < 1e-9);
    }

    #[test]
    fn rebuilt_analytic_trims_follow_shared_vertices_without_changing_the_branch() {
        for ellipse in [false, true] {
            for range in [(0.4, 1.6), (5.8, 6.8), (1.6, 0.4), (6.8, 5.8)] {
                let mut topo = Topology::new();
                let curve = if ellipse {
                    EdgeCurve::Ellipse(
                        Ellipse3D::with_axes(
                            Point3::new(0.0, 0.0, -15.0),
                            Vec3::new(0.0, 0.0, 1.0),
                            6.0,
                            3.0,
                            Vec3::new(1.0, 0.0, 0.0),
                            Vec3::new(0.0, 1.0, 0.0),
                        )
                        .unwrap(),
                    )
                } else {
                    EdgeCurve::Circle(
                        Circle3D::new_with_ref(
                            Point3::new(0.0, 0.0, -15.0),
                            Vec3::new(0.0, 0.0, 1.0),
                            6.0,
                            Vec3::new(1.0, 0.0, 0.0),
                        )
                        .unwrap(),
                    )
                };
                let expected = (range.0 + 1e-6, range.1 - 2e-6);
                let point = |t: f64| {
                    Point3::new(
                        6.0 * t.cos(),
                        if ellipse { 3.0 } else { 6.0 } * t.sin(),
                        -15.0,
                    )
                };
                let start = topo.add_vertex(Vertex::new(point(expected.0), 1e-7));
                let end = topo.add_vertex(Vertex::new(point(expected.1), 1e-7));
                let mut edge = Edge::with_tolerance(start, end, curve.clone(), None);
                edge.set_trim(Some(range));
                let source = topo.add_edge(edge.clone());
                reanchor_rebuilt_curve_trim(&topo, source, &mut edge, 1e-7).unwrap();
                let actual = edge.strict_domain().unwrap();
                assert!((actual.0 - expected.0).abs() < 1e-12);
                assert!((actual.1 - expected.1).abs() < 1e-12);
                assert_eq!(
                    (actual.1 - actual.0).is_sign_positive(),
                    (range.1 - range.0).is_sign_positive()
                );
                assert_eq!(topo.vertex(start).unwrap().point(), point(expected.0));
                assert_eq!(topo.vertex(end).unwrap().point(), point(expected.1));
                let anchored = topo.add_edge(edge);
                assert_edge_oracles(&topo, anchored, actual);
                // The next move keeps the strict source-authority guard.
                add_projected_curve_edge(
                    &mut topo,
                    anchored,
                    start,
                    end,
                    None,
                    &curve,
                    actual,
                    curve.clone(),
                    Vec3::new(0.0, 0.0, 0.0),
                    1e-7,
                )
                .unwrap();
            }
        }
    }

    #[test]
    fn reanchoring_preserves_a_closed_seam_and_refuses_an_off_carrier_vertex() {
        let mut topo = Topology::new();
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            6.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let range = (2.8, 2.8 - std::f64::consts::TAU);
        let seam = topo.add_vertex(Vertex::new(circle.evaluate(range.0 + 1e-6), 1e-7));
        let mut edge = Edge::with_tolerance(seam, seam, EdgeCurve::Circle(circle.clone()), None);
        edge.set_trim(Some(range));
        let source = topo.add_edge(edge.clone());
        reanchor_rebuilt_curve_trim(&topo, source, &mut edge, 1e-7).unwrap();
        let actual = edge.strict_domain().unwrap();
        assert!((actual.0 - (range.0 + 1e-6)).abs() < 1e-12);
        assert!((actual.1 - actual.0 + std::f64::consts::TAU).abs() < 1e-12);

        let off = topo.add_vertex(Vertex::new(
            circle.evaluate(0.4) + Vec3::new(0.001, 0.0, 0.0),
            1e-7,
        ));
        let end = topo.add_vertex(Vertex::new(circle.evaluate(1.6), 1e-7));
        let mut invalid = Edge::with_tolerance(off, end, EdgeCurve::Circle(circle), None);
        invalid.set_trim(Some((0.4, 1.6)));
        assert!(
            reanchor_rebuilt_curve_trim(&topo, source, &mut invalid, 1e-7)
                .unwrap_err()
                .to_string()
                .contains("misses its carrier")
        );
    }

    #[test]
    fn projected_curves_preserve_anchored_seam_and_reversed_branch() {
        let shift = Vec3::new(7.0, -3.0, 2.0);

        let mut topo = Topology::new();
        let source_circle = Circle3D::new_with_ref(
            Point3::new(10.0, 20.0, 30.0),
            Vec3::new(0.0, 0.0, 1.0),
            4.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let circle_range = (2.8, 2.8 + std::f64::consts::TAU);
        let seam = topo.add_vertex(Vertex::new(source_circle.evaluate(circle_range.0), 1e-9));
        let mut source =
            Edge::with_tolerance(seam, seam, EdgeCurve::Circle(source_circle.clone()), None);
        source.set_trim(Some(circle_range));
        let source_id = topo.add_edge(source);
        let result_circle = Circle3D::new_with_ref(
            source_circle.center() + shift,
            source_circle.normal(),
            6.0,
            source_circle.u_axis(),
        )
        .unwrap();
        let result_curve = EdgeCurve::Circle(result_circle);
        let projected = add_projected_curve_edge(
            &mut topo,
            source_id,
            seam,
            seam,
            None,
            &EdgeCurve::Circle(source_circle),
            circle_range,
            result_curve,
            shift,
            1e-7,
        )
        .expect("anchored closed circle");
        assert_edge_oracles(&topo, projected, circle_range);
        let projected_circle_edge = topo.edge(projected).unwrap();
        assert_eq!(projected_circle_edge.tolerance(), None);
        assert_eq!(
            topo.vertex(projected_circle_edge.start())
                .unwrap()
                .tolerance()
                .to_bits(),
            1e-7_f64.to_bits(),
            "an inherited edge must retain the operation tolerance floor"
        );
        let circle_midpoint = (circle_range.0 + circle_range.1) * 0.5;
        let expected_circle_midpoint = Point3::new(
            17.0 + 6.0 * circle_midpoint.cos(),
            17.0 + 6.0 * circle_midpoint.sin(),
            32.0,
        );
        let projected_edge = topo.edge(projected).unwrap();
        let projected_start = topo.vertex(projected_edge.start()).unwrap().point();
        assert!(
            (projected_start
                - Point3::new(
                    17.0 + 6.0 * circle_range.0.cos(),
                    17.0 + 6.0 * circle_range.0.sin(),
                    32.0,
                ))
            .length()
                < 1e-12
        );
        assert!(
            (projected_edge.curve().evaluate_with_endpoints(
                circle_midpoint,
                projected_start,
                projected_start,
            ) - expected_circle_midpoint)
                .length()
                < 1e-12
        );

        let source_ellipse = Ellipse3D::with_axes(
            Point3::new(-8.0, 5.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
            5.0,
            2.0,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let ellipse_range = (2.4, 0.6);
        let ellipse_start =
            topo.add_vertex(Vertex::new(source_ellipse.evaluate(ellipse_range.0), 5e-4));
        let ellipse_end =
            topo.add_vertex(Vertex::new(source_ellipse.evaluate(ellipse_range.1), 2e-4));
        let mut source = Edge::with_tolerance(
            ellipse_start,
            ellipse_end,
            EdgeCurve::Ellipse(source_ellipse.clone()),
            None,
        );
        source.set_trim(Some(ellipse_range));
        let source_id = topo.add_edge(source);
        let result_ellipse = Ellipse3D::with_axes(
            source_ellipse.center() + shift,
            source_ellipse.normal(),
            7.5,
            3.0,
            source_ellipse.u_axis(),
            source_ellipse.v_axis(),
        )
        .unwrap();
        let result_curve = EdgeCurve::Ellipse(result_ellipse);
        let projected = add_projected_curve_edge(
            &mut topo,
            source_id,
            ellipse_start,
            ellipse_end,
            None,
            &EdgeCurve::Ellipse(source_ellipse),
            ellipse_range,
            result_curve,
            shift,
            1e-7,
        )
        .expect("reversed ellipse branch");
        assert_edge_oracles(&topo, projected, ellipse_range);
        let projected_ellipse_edge = topo.edge(projected).unwrap();
        assert_eq!(projected_ellipse_edge.tolerance(), None);
        for vertex in [projected_ellipse_edge.start(), projected_ellipse_edge.end()] {
            assert_eq!(
                topo.vertex(vertex).unwrap().tolerance().to_bits(),
                5e-4_f64.to_bits(),
                "an inherited edge must retain the maximum endpoint tolerance"
            );
        }
        let ellipse_midpoint = (ellipse_range.0 + ellipse_range.1) * 0.5;
        let expected_ellipse_midpoint = Point3::new(
            -1.0 + 7.5 * ellipse_midpoint.cos(),
            2.0 + 3.0 * ellipse_midpoint.sin(),
            3.0,
        );
        let projected_edge = topo.edge(projected).unwrap();
        let projected_start = topo.vertex(projected_edge.start()).unwrap().point();
        let projected_end = topo.vertex(projected_edge.end()).unwrap().point();
        assert!(
            (projected_start
                - Point3::new(
                    -1.0 + 7.5 * ellipse_range.0.cos(),
                    2.0 + 3.0 * ellipse_range.0.sin(),
                    3.0,
                ))
            .length()
                < 1e-12
        );
        assert!(
            (projected_end
                - Point3::new(
                    -1.0 + 7.5 * ellipse_range.1.cos(),
                    2.0 + 3.0 * ellipse_range.1.sin(),
                    3.0,
                ))
            .length()
                < 1e-12
        );
        assert!(
            (projected_edge.curve().evaluate_with_endpoints(
                ellipse_midpoint,
                projected_start,
                projected_end,
            ) - expected_ellipse_midpoint)
                .length()
                < 1e-12
        );
    }
}
