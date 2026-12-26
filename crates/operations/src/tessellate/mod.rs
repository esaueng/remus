// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Tessellation: convert B-Rep faces to triangle meshes.

#![allow(
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::suboptimal_flops,
    clippy::needless_range_loop,
    clippy::cast_precision_loss,
    clippy::doc_markdown,
    clippy::cast_possible_truncation,
    clippy::manual_let_else,
    clippy::tuple_array_conversions,
    clippy::imprecise_flops,
    clippy::too_many_lines,
    clippy::option_if_let_else,
    clippy::bool_to_int_with_if,
    clippy::if_same_then_else,
    clippy::used_underscore_binding,
    clippy::map_unwrap_or
)]

pub(crate) mod boundary_plan;
pub(crate) mod certified_grid;
mod cone_chart;
#[cfg(not(target_arch = "wasm32"))]
mod display;
#[cfg(test)]
pub(crate) use cone_chart::chart_decisions;
pub(crate) use cone_chart::chart_face;
pub(crate) mod edge_sampling;
mod face;
mod face_cache;
#[cfg(test)]
mod measurement_tests;
#[cfg(test)]
pub(crate) mod mesh_audit;
mod mesh_ops;
mod nonplanar;
mod nurbs;
mod planar;
mod planar_crossings;
mod pool_index;
mod reuse;
pub(crate) mod rim_chain;
mod shared_chord;
mod solid;
mod sphere_pole_patch;
mod sphere_region_patch;
pub(crate) mod surface_normal;
#[cfg(test)]
mod swept_fixtures;
#[cfg(test)]
mod tests;

use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::FaceId;

// Re-export all public items.
#[cfg(not(target_arch = "wasm32"))]
pub use display::{DisplayEdge, SolidDisplay, solid_display};
pub use edge_sampling::edge_param_span;
#[cfg(test)]
pub(crate) use nonplanar::LADDERS as NARROW_BAND_LADDERS;
pub(crate) use planar::with_triangle_allowance;
pub use planar::{MAX_EAR_CLIP_POINT_TESTS, triangulate_polygon};

/// Fixed-count samples in edge traversal order. Lines have two points. Closed
/// circles and ellipses omit the duplicate seam sample for polyline clients.
///
/// # Errors
/// Returns an error for an invalid edge, missing trim or excessive sample count.
pub fn sample_edge_fixed(
    topo: &Topology,
    edge: remus_topology::EdgeId,
    count: usize,
) -> Result<Vec<Point3>, crate::OperationsError> {
    use remus_topology::edge::EdgeCurve;
    let edge = topo.edge(edge)?;
    let omit_seam =
        edge.is_closed() && matches!(edge.curve(), EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_));
    let n = count.max(2).saturating_add(usize::from(omit_seam));
    edge_sampling::enforce_edge_sample_limit(n)?;
    let mut points = edge_sampling::sample_edge_at_count(topo, edge, n)?;
    if omit_seam {
        points.pop();
    }
    Ok(points)
}
pub use face::{tessellate_face_of, tessellate_with_uvs, tessellate_with_uvs_a};
pub(crate) use face::{tessellate_within_trim, tessellate_within_trim_held};
pub use face_cache::{
    DEFAULT_FACE_MESH_CACHE_BYTES, DEFAULT_FACE_MESH_CACHE_ENTRIES, FaceMeshCacheStats,
    clear_face_mesh_cache, disable_face_mesh_cache, enable_face_mesh_cache,
    enable_face_mesh_cache_with_limits, face_mesh_cache_stats,
};
pub(crate) use mesh_ops::{COINCIDENT_DEDUPE_GRID, is_wireframe_edge};
pub use mesh_ops::{
    EdgeLines, MeshEdgeCensus, WeldedMeshQuality, boundary_edge_count, edge_census, is_watertight,
    non_manifold_edge_count, sample_solid_edges, sample_solid_edges_filtered, welded_mesh_quality,
};
pub(crate) use nurbs::torus_band_tube_window;
pub use remus_check::classify::BodyShells;
pub use reuse::{
    DEFAULT_MESH_REUSE_BYTES, DEFAULT_MESH_REUSE_ENTRIES, MeshReuseStats, clear_mesh_reuse,
    disable_mesh_reuse, enable_mesh_reuse, enable_mesh_reuse_with_limits, mesh_reuse_stats,
};
pub use solid::{
    tessellate_body_with_tolerance, tessellate_sheet, tessellate_sheet_with_tolerance,
    tessellate_solid, tessellate_solid_for_analysis, tessellate_solid_for_boolean,
    tessellate_solid_grouped_positions, tessellate_solid_grouped_sparse_display,
    tessellate_solid_grouped_with_tolerance, tessellate_solid_with_tolerance,
};
pub(crate) use solid::{
    tessellate_closed_face_set, tessellate_face_for_measurement,
    tessellate_solid_for_boolean_with_faces, tessellate_solid_for_measurement,
};

/// The pole of a horn torus (major radius equal to the minor, as a
/// foot-corner fillet builds): its centre, where the inner equator closes on
/// the axis and `u` is undefined. `None` for any other torus, however near:
/// a ring torus's inner equator is a real circle (see
/// [`remus_check::classify::torus_pole`]).
pub(crate) fn horn_torus_pole(torus: &remus_math::surfaces::ToroidalSurface) -> Option<Point3> {
    remus_check::classify::torus_pole(torus).map(|_| torus.center())
}

/// The tessellation merge map from a [`point_merge_key`] cell to its global
/// vertex id. It is only ever looked up, inserted into and filtered, never
/// iterated for order, so it uses the faster word-wise lookup hasher (see
/// [`remus_math::det_hash::DetLookupHasher`]).
pub(crate) type PointMergeMap = remus_math::det_hash::DetLookupHashMap<(i64, i64, i64), u32>;

/// Merge-grid cell size for tolerance-based vertex deduplication.
///
/// Vertices within this distance are quantized to the same grid cell and share
/// a single global vertex index. This catches near-identical vertices produced
/// when boolean operations create separate edge entities for the same curve.
const MERGE_GRID: f64 = 1e-7;

/// Quantize a 3D point to a spatial grid cell for tolerance-based deduplication.
///
/// Two points whose coordinates differ by less than `grid` will (usually) map to
/// the same `(i64, i64, i64)` key. Grid-boundary splits are possible but rare,
/// and the subsequent CDT / weld phases handle any remaining gaps.
pub(super) fn point_merge_key(pt: Point3, grid: f64) -> (i64, i64, i64) {
    #[allow(clippy::cast_possible_truncation)]
    (
        (pt.x() / grid).round() as i64,
        (pt.y() / grid).round() as i64,
        (pt.z() / grid).round() as i64,
    )
}

/// A triangle mesh produced by tessellation.
#[derive(Debug, Clone, Default)]
pub struct TriangleMesh {
    /// Vertex positions.
    pub positions: Vec<Point3>,
    /// Per-vertex normals.
    pub normals: Vec<Vec3>,
    /// Triangle indices (groups of 3).
    pub indices: Vec<u32>,
}

/// A triangle mesh with per-vertex UV coordinates.
#[derive(Debug, Clone, Default)]
pub struct TriangleMeshUV {
    /// The base mesh (positions, normals, indices).
    pub mesh: TriangleMesh,
    /// Per-vertex UV coordinates (same length as `mesh.positions`).
    pub uvs: Vec<[f64; 2]>,
}

/// Kind of special handling needed for analytic surface tessellation.
pub(super) enum AnalyticKind {
    /// Standard quad grid with no degenerate handling.
    General,
    /// Triangle fan at v extremes (sphere poles at v_min and v_max).
    SpherePole,
    /// Triangle fan at v_min (cone apex at v = 0).
    ConeApex,
    /// Triangle fan at v_max only (sphere north pole for a hemisphere face).
    VMaxPole,
}

/// Tessellate a face into a triangle mesh.
///
/// For planar faces, this performs fan triangulation from the first vertex,
/// which produces correct results for convex polygons.
///
/// For NURBS faces, the surface is sampled on a uniform (u, v) grid whose
/// density is derived from `deflection` — smaller values produce finer meshes.
///
/// # Errors
///
/// Returns an error if the face geometry cannot be tessellated.
pub fn tessellate(
    topo: &Topology,
    face: FaceId,
    deflection: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    tessellate_with_uvs(topo, face, deflection).map(|uv| uv.mesh)
}

/// Tessellate a face with explicit linear and angular tolerances.
///
/// `angular_tol` (radians) caps the per-segment tangent turn; pass `0.0` to
/// disable the angular criterion (linear-only path).
///
/// # Errors
///
/// Returns an error if the face geometry cannot be tessellated.
pub fn tessellate_with_tolerance(
    topo: &Topology,
    face: FaceId,
    deflection: f64,
    angular_tol: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    face::tessellate_with_uvs_a(topo, face, deflection, angular_tol).map(|uv| uv.mesh)
}

/// Check if a mesh is watertight (every edge shared by exactly 2 triangles).
///
/// Returns `true` if the mesh is a closed 2-manifold: every half-edge
/// `(a, b)` in the mesh has a corresponding reverse half-edge `(b, a)`.
///
/// This is useful for validating that `tessellate_solid` produces
/// gap-free meshes.
#[cfg(test)]
#[must_use]
pub(super) fn position_based_boundary_count(mesh: &TriangleMesh) -> usize {
    /// 1um grid -- intentionally coarser than `MERGE_GRID` (1e-7) to catch
    /// gaps the production pipeline should have closed.
    const DIAGNOSTIC_GRID: f64 = 1e-6;

    use remus_math::det_hash::{DetHashMap, DetHashSet};

    // Build canonical vertex ID from snapped position.
    let mut pos_to_canonical: DetHashMap<(i64, i64, i64), u32> = DetHashMap::default();
    let mut canonical_ids: Vec<u32> = Vec::with_capacity(mesh.positions.len());
    let mut next_id: u32 = 0;

    for pos in &mesh.positions {
        let key = point_merge_key(*pos, DIAGNOSTIC_GRID);
        let id = *pos_to_canonical.entry(key).or_insert_with(|| {
            let id = next_id;
            next_id += 1;
            id
        });
        canonical_ids.push(id);
    }

    // Build half-edge set using canonical IDs.
    let mut half_edges: DetHashSet<(u32, u32)> = DetHashSet::default();
    for tri in mesh.indices.chunks_exact(3) {
        let i0 = canonical_ids[tri[0] as usize];
        let i1 = canonical_ids[tri[1] as usize];
        let i2 = canonical_ids[tri[2] as usize];
        half_edges.insert((i0, i1));
        half_edges.insert((i1, i2));
        half_edges.insert((i2, i0));
    }

    half_edges
        .iter()
        .filter(|&&(a, b)| !half_edges.contains(&(b, a)))
        .count()
}

/// Sample a single edge's polyline at the given deflection.
///
/// Walks exactly the edge's own parameter span (stored trim, closed-edge
/// full period, or the endpoint-trimmed convention) — the same sampler the
/// solid wireframe uses, exposed for consumers that rebuild one edge's
/// geometry outside the kernel (e.g. a 2D drawing export's spline
/// fallback). Sampling the raw curve domain instead traces a closed
/// section's whole parent curve.
///
/// # Errors
///
/// Returns an error if the edge lookup fails or the sampling budget is
/// exceeded at this deflection.
pub fn sample_edge_polyline(
    topo: &remus_topology::Topology,
    edge: remus_topology::edge::EdgeId,
    deflection: f64,
    angular_tol: f64,
) -> Result<Vec<remus_math::vec::Point3>, crate::OperationsError> {
    let edge_data = topo.edge(edge)?;
    edge_sampling::sample_edge(topo, edge_data, deflection, angular_tol, false)
}
