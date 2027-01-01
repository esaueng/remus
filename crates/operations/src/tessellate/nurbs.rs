// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! NURBS adaptive quadtree tessellation.

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::DetHashMap;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;

use super::rim_chain::{collect_full_turn_rim_cycles, collect_full_turn_rim_cycles_any};
use super::{TriangleMesh, TriangleMeshUV};

/// A cell in the adaptive quadtree for NURBS tessellation.
pub(super) struct AdaptiveCell {
    u_min: f64,
    u_max: f64,
    v_min: f64,
    v_max: f64,
    depth: u8,
    /// Indices into the cell vec; `None` means this is a leaf cell.
    children: Option<[usize; 4]>,
}

/// Maximum recursion depth for adaptive subdivision.
const MAX_DEPTH: u8 = 6;

/// Initial grid resolution (cells per direction).
const INITIAL_CELLS: usize = 4;

/// Compute the v-parameter range for a surface by projecting boundary vertices.
///
/// `project_v` maps a 3D point to its v-parameter on the surface.
/// Falls back to (-1.0, 1.0) if the face has no usable vertices.
pub(super) fn compute_v_param_range(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    project_v: impl Fn(Point3) -> f64,
) -> (f64, f64) {
    let mut v_min = f64::MAX;
    let mut v_max = f64::MIN;

    if let Ok(wire) = topo.wire(face_data.outer_wire()) {
        for oe in wire.edges() {
            if let Ok(edge) = topo.edge(oe.edge()) {
                for &vid in &[edge.start(), edge.end()] {
                    if let Ok(vertex) = topo.vertex(vid) {
                        let v = project_v(vertex.point());
                        v_min = v_min.min(v);
                        v_max = v_max.max(v);
                    }
                }
            }
        }
    }

    if v_min < v_max {
        (v_min, v_max)
    } else {
        (-1.0, 1.0) // fallback
    }
}

/// Chart radius for a cone face meshed by `tessellate_revolved_with_holes`:
/// the largest ring radius among its outer-wire vertices.
///
/// This is `radius_at` of the far end of [`compute_v_param_range`] whenever
/// the outer wire spans two levels. A pointed cone whose only outer wire is
/// its base rim (the face closes on the apex and carries holes as inner
/// wires) has every vertex at one level, and the range's `(-1, 1)` fallback
/// read `radius_at(1)`, a unit-scale constant: the chart's column count
/// stopped following the model, so the same body at 10× and 1000× meshed
/// its cone with rows growing linearly in scale, chords sagging up to 12×
/// the (scaled) deflection, and its mesh volume 1 % low at 1000×.
pub(super) fn cone_chart_radius(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    cone: &remus_math::surfaces::ConicalSurface,
) -> f64 {
    let mut radius = 0.0_f64;
    if let Ok(wire) = topo.wire(face_data.outer_wire()) {
        for oe in wire.edges() {
            if let Ok(edge) = topo.edge(oe.edge()) {
                for vid in [edge.start(), edge.end()] {
                    if let Ok(vertex) = topo.vertex(vid) {
                        let v = cone.project_point(vertex.point()).1;
                        radius = radius.max(cone.radius_at(v.abs()));
                    }
                }
            }
        }
    }
    if radius > 0.0 {
        radius
    } else {
        cone.radius_at(1.0)
    }
}

/// Compute the tube-angle (v) range for a toroidal face from its wire boundary.
///
/// A full torus has no boundary constraint on v, so the default is the full
/// tube `(0, TAU)`. A toroidal *band* (see [`torus_band_tube_window`])
/// fills the arc between its two rims. Returns `(0, TAU)` whenever the
/// boundary doesn't clearly describe such a band (preserving full-tube
/// tessellation for every other toroidal face).
pub(super) fn compute_torus_v_range(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    torus: &remus_math::surfaces::ToroidalSurface,
) -> Result<(f64, f64), crate::OperationsError> {
    Ok(torus_band_tube_window(topo, face_data, torus)?
        .map_or((0.0, std::f64::consts::TAU), |band| band.range))
}

/// The tube-angle window of a torus latitude band, as read by
/// [`torus_band_tube_window`].
#[derive(Debug, Clone, Copy)]
pub struct TorusBandWindow {
    /// `(v_start, v_end)` with `v_start < v_end <= v_start + TAU`; the band
    /// covers the tube angles between them.
    pub range: (f64, f64),
    /// `true` when the band's own seam edges picked the arc and the wire is
    /// nothing but the two rims and that seam. `false` when the wire carries
    /// no seam and the shorter arc was assumed (a rim-fillet quarter torus),
    /// a convention rather than evidence, or carries other boundary too.
    pub seam_decided: bool,
}

/// Read a toroidal *band* face: one bounded by two circular boundary groups
/// at distinct constant tube angles `v`, each one closed circle or an open
/// arc chain turning fully around the ring. The band fills one of the two
/// arcs between them (v is periodic). When the wire has seam edges (open
/// edges traversed twice, running between the rims across the material, as
/// a closed torus split into bands carries) their side decides, whichever
/// arc is longer. Without a seam the band is the shorter arc (a rim-fillet
/// quarter torus spans π/2). `None` when the boundary is not such a band.
pub fn torus_band_tube_window(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    torus: &remus_math::surfaces::ToroidalSurface,
) -> Result<Option<TorusBandWindow>, crate::OperationsError> {
    use remus_topology::edge::EdgeCurve;
    use std::f64::consts::{PI, TAU};

    let wire = topo.wire(face_data.outer_wire())?;
    let mut use_counts: DetHashMap<usize, usize> = DetHashMap::default();
    for oe in wire.edges() {
        *use_counts.entry(oe.edge().index()).or_default() += 1;
    }
    let mut seen = std::collections::HashSet::new();
    let mut curved = Vec::new();
    let mut other_boundary = false;
    for oe in wire.edges() {
        if !seen.insert(oe.edge().index()) || use_counts.get(&oe.edge().index()) != Some(&1) {
            continue;
        }
        let edge = topo.edge(oe.edge())?;
        if matches!(edge.curve(), EdgeCurve::Circle(_)) {
            curved.push((oe.edge().index(), edge.start(), edge.end()));
        } else {
            other_boundary = true;
        }
    }
    // Only a wire of rims and seams is wholly described by the band window.
    other_boundary |= use_counts.values().any(|&uses| uses > 2);
    let project_u = |point| torus.project_point(point).0;
    let Some(cycles) = collect_full_turn_rim_cycles(topo, &curved, &project_u, 2)? else {
        return Ok(None);
    };

    // Each accepted cycle must also remain at one constant tube angle between
    // its vertices. Sampling the curve quarters prevents partial or tilted
    // circles whose endpoints happen to share a v value from narrowing the
    // torus snap range.
    let mut circle_vs = Vec::with_capacity(2);
    for cycle in cycles {
        let mut samples = Vec::new();
        for edge_index in cycle.edge_indices {
            let Some(edge_id) = topo.edge_id_from_index(edge_index) else {
                return Ok(None);
            };
            let edge = topo.edge(edge_id)?;
            let start = topo.vertex(edge.start())?;
            let end = topo.vertex(edge.end())?;
            let (t0, t1) = crate::authoritative_edge_domain(edge, "torus rim sampling")?;
            for fraction in [0.0, 0.25, 0.5, 0.75] {
                let point = edge.curve().evaluate_with_endpoints(
                    t0 + (t1 - t0) * fraction,
                    start.point(),
                    end.point(),
                );
                samples.push(torus.project_point(point).1.rem_euclid(TAU));
            }
        }
        let (sin_sum, cos_sum) = samples.iter().fold((0.0_f64, 0.0_f64), |acc, &v| {
            (acc.0 + v.sin(), acc.1 + v.cos())
        });
        if sin_sum.hypot(cos_sum) <= 1e-12 {
            return Ok(None);
        }
        let level = sin_sum.atan2(cos_sum).rem_euclid(TAU);
        if samples
            .iter()
            .any(|&v| ((v - level + PI).rem_euclid(TAU) - PI).abs() > 1e-6)
        {
            return Ok(None);
        }
        circle_vs.push(level);
    }

    let (va, vb) = (circle_vs[0], circle_vs[1]);

    // Two candidate arcs between the circles: lo -> hi without wrap, and the
    // wrapped hi -> lo + TAU.
    let (lo, hi) = if va <= vb { (va, vb) } else { (vb, va) };
    let forward_span = hi - lo;

    // The band's seam (its open edges, each traversed twice) runs between
    // the rims across the material, so its interior picks the covered arc.
    // Either arc can be the band: a box cut by a torus whose plane sits off
    // the tube centre keeps a band wider than half the tube.
    let mut seam_votes = (0_usize, 0_usize);
    let mut seen_seams = remus_math::det_hash::DetHashSet::default();
    for oe in wire.edges() {
        let index = oe.edge().index();
        if use_counts.get(&index) != Some(&2) || !seen_seams.insert(index) {
            continue;
        }
        let edge = topo.edge(oe.edge())?;
        if edge.start() == edge.end() {
            continue;
        }
        let (t0, t1) = crate::authoritative_edge_domain(edge, "torus band seam")?;
        let mid = edge.curve().evaluate_with_endpoints(
            f64::midpoint(t0, t1),
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
        );
        let v = torus.project_point(mid).1.rem_euclid(TAU);
        if v > lo && v < hi {
            seam_votes.0 += 1;
        } else {
            seam_votes.1 += 1;
        }
    }
    let unwrapped = match seam_votes {
        (0, 0) => forward_span <= PI,
        (_, 0) => true,
        (0, _) => false,
        // Seam pieces on both arcs: not a single band.
        _ => return Ok(None),
    };
    Ok(Some(TorusBandWindow {
        range: if unwrapped { (lo, hi) } else { (hi, lo + TAU) },
        seam_decided: seam_votes != (0, 0) && !other_boundary,
    }))
}

/// Compute the v-range (axial extent) for an analytic surface from its face
/// wire boundary vertices.
///
/// Projects all wire vertices onto the surface axis and returns (v_min, v_max).
/// Falls back to (-1.0, 1.0) if the face has no usable vertices.
pub(super) fn compute_axial_range(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    origin: Point3,
    axis: Vec3,
) -> (f64, f64) {
    let mut v_min = f64::MAX;
    let mut v_max = f64::MIN;

    if let Ok(wire) = topo.wire(face_data.outer_wire()) {
        for oe in wire.edges() {
            if let Ok(edge) = topo.edge(oe.edge()) {
                for &vid in &[edge.start(), edge.end()] {
                    if let Ok(vertex) = topo.vertex(vid) {
                        let pt = vertex.point();
                        let to_pt = Vec3::new(
                            pt.x() - origin.x(),
                            pt.y() - origin.y(),
                            pt.z() - origin.z(),
                        );
                        let v = axis.dot(to_pt);
                        v_min = v_min.min(v);
                        v_max = v_max.max(v);
                    }
                }
            }
        }
    }

    if v_min < v_max {
        (v_min, v_max)
    } else {
        (-1.0, 1.0) // fallback
    }
}

/// Where a full-revolution analytic grid must put its `u` origin.
///
/// A closed rim edge's polyline starts at the edge's own start vertex
/// (`edge_sampling::circle_param_range`), because the face boundary walk enters
/// the rim through that vertex. The analytic grid that fills the face between
/// its rims has to agree: its columns are what
/// `tessellate::nonplanar::tessellate_nonplanar_snap` reconciles against the
/// shared edge pool by 1 um proximity, and a grid anchored anywhere else lands
/// every column between two pool samples, snaps nothing, and leaves the face
/// sharing no rim vertex at all with its neighbours.
///
/// So the first preference is the start vertex of the first CLOSED conic edge
/// on the outer wire -- the same vertex `circle_param_range` anchors the
/// polyline on.
///
/// If no closed conic exists, an endpoint-connected full-turn chain of open
/// circle arcs is safe too. Its anchor is the STORED start vertex of the
/// minimum-index edge in the chain. That choice is independent of either
/// face's wire orientation, so neighbours sharing the arc chain derive the
/// same anchor. Arbitrary "first boundary vertex" choices remain unsafe:
/// `make_sphere`'s two hemispheres share one equatorial loop but walk it in
/// opposite directions, so such a choice pulls their grids apart instead of
/// together (measured: two tangent unit balls fused read 6.03 against 8.38).
fn full_turn_anchor<F>(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    project: &F,
) -> Result<Option<f64>, crate::OperationsError>
where
    F: Fn(Point3) -> (f64, f64),
{
    use remus_topology::edge::EdgeCurve;

    let wire = topo.wire(face_data.outer_wire())?;
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        if edge.start() != edge.end()
            || !matches!(edge.curve(), EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_))
        {
            continue;
        }
        let sv = topo.vertex(edge.start())?;
        return Ok(Some(project(sv.point()).0));
    }

    let mut use_counts: DetHashMap<usize, usize> = DetHashMap::default();
    for oe in wire.edges() {
        *use_counts.entry(oe.edge().index()).or_default() += 1;
    }
    let mut seen = std::collections::HashSet::new();
    let mut curved = Vec::new();
    for oe in wire.edges() {
        if !seen.insert(oe.edge().index()) || use_counts.get(&oe.edge().index()) != Some(&1) {
            continue;
        }
        let edge = topo.edge(oe.edge())?;
        if edge.start() != edge.end() && matches!(edge.curve(), EdgeCurve::Circle(_)) {
            curved.push((oe.edge().index(), edge.start(), edge.end()));
        }
    }
    let project_u = |point| project(point).0;
    let Some(cycles) = collect_full_turn_rim_cycles_any(topo, &curved, &project_u)? else {
        return Ok(None);
    };
    let Some(anchor_edge_index) = cycles
        .iter()
        .filter(|cycle| !cycle.has_closed_edge)
        .flat_map(|cycle| cycle.edge_indices.iter().copied())
        .min()
    else {
        return Ok(None);
    };
    let Some(anchor_edge_id) = topo.edge_id_from_index(anchor_edge_index) else {
        return Ok(None);
    };
    let anchor_edge = topo.edge(anchor_edge_id)?;
    let anchor = topo.vertex(anchor_edge.start())?;
    Ok(Some(project(anchor.point()).0))
}

/// Compute the angular (u) range for an analytic face from its wire boundary.
///
/// Projects boundary edge vertices -- and midpoints of curved edges -- onto
/// the surface and collects their u-parameters. If the face doesn't span
/// the full revolution, returns the tighter `[u_min, u_max]` range.
/// Returns a full `2*pi` for full-circle faces and when fewer than 3 boundary
/// vertices exist — ANCHORED AT THE FACE'S SEAM when the wire names one (see
/// [`full_turn_anchor`]), at the surface frame's `u = 0` when it does not.
pub(super) fn compute_angular_range<F>(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    project: F,
) -> Result<(f64, f64), crate::OperationsError>
where
    F: Fn(Point3) -> (f64, f64),
{
    compute_projected_range(topo, face_data, &project)
}

// Share the wire walk and full-turn handling across the analytic carriers
// in the browser kernel. Keep native projection calls statically dispatched.
fn compute_projected_range(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    #[cfg(target_arch = "wasm32")] project: &dyn Fn(Point3) -> (f64, f64),
    #[cfg(not(target_arch = "wasm32"))] project: &impl Fn(Point3) -> (f64, f64),
) -> Result<(f64, f64), crate::OperationsError> {
    use remus_topology::edge::EdgeCurve;
    use std::f64::consts::TAU;

    let full_turn = || -> Result<(f64, f64), crate::OperationsError> {
        let a = full_turn_anchor(topo, face_data, &project)?.unwrap_or(0.0);
        Ok((a, a + TAU))
    };

    let mut angles: Vec<f64> = Vec::new();

    if let Ok(wire) = topo.wire(face_data.outer_wire()) {
        // Two endpoints plus at most one midpoint per edge.
        angles.reserve(wire.edges().len().saturating_mul(3));
        for oe in wire.edges() {
            if let Ok(edge) = topo.edge(oe.edge()) {
                for &vid in &[edge.start(), edge.end()] {
                    if let Ok(vertex) = topo.vertex(vid) {
                        let (u, _v) = project(vertex.point());
                        angles.push(u);
                    }
                }

                // Sample edge midpoints to provide angular coverage
                // between vertices.
                if !edge.is_closed() {
                    match edge.curve() {
                        EdgeCurve::Circle(circle) => {
                            let (ts, te) =
                                crate::authoritative_edge_domain(edge, "angular range circle")?;
                            let mid_t = f64::midpoint(ts, te);
                            let mid = circle.evaluate(mid_t);
                            let (u, _) = project(mid);
                            angles.push(u);
                        }
                        EdgeCurve::Ellipse(ellipse) => {
                            let (ts, te) =
                                crate::authoritative_edge_domain(edge, "angular range ellipse")?;
                            let mid_t = f64::midpoint(ts, te);
                            let mid = ellipse.evaluate(mid_t);
                            let (u, _) = project(mid);
                            angles.push(u);
                        }
                        EdgeCurve::NurbsCurve(nurbs) => {
                            let (t0, t1) =
                                crate::authoritative_edge_domain(edge, "angular range NURBS")?;
                            let mid = nurbs.evaluate(f64::midpoint(t0, t1));
                            let (u, _) = project(mid);
                            angles.push(u);
                        }
                        // Midpoint of the trimmed sub-arc; `project` is an
                        // exact inverse for both, so no wrap correction is
                        // needed as for the periodic conics above.
                        EdgeCurve::Hyperbola(h) => {
                            let (ts, te) =
                                crate::authoritative_edge_domain(edge, "angular range hyperbola")?;
                            let (u, _) = project(h.evaluate(f64::midpoint(ts, te)));
                            angles.push(u);
                        }
                        EdgeCurve::Parabola(pb) => {
                            let (ts, te) =
                                crate::authoritative_edge_domain(edge, "angular range parabola")?;
                            let (u, _) = project(pb.evaluate(f64::midpoint(ts, te)));
                            angles.push(u);
                        }
                        EdgeCurve::Line => {}
                    }
                }
            }
        }
    }

    if angles.len() < 3 {
        return full_turn();
    }

    angles.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    angles.dedup_by(|a, b| (*a - *b).abs() < remus_math::tolerance::Tolerance::default().linear);

    if angles.len() < 3 {
        return full_turn();
    }

    let mut max_gap = 0.0_f64;
    let mut gap_end_idx = 0_usize;
    for i in 0..angles.len() {
        let j = (i + 1) % angles.len();
        let gap = if j > i {
            angles[j] - angles[i]
        } else {
            angles[j] + TAU - angles[i]
        };
        if gap > max_gap {
            max_gap = gap;
            gap_end_idx = j;
        }
    }

    let n_angles = angles.len() as f64;
    let even_gap = TAU / n_angles;
    let gap_threshold = (2.5 * even_gap).min(TAU / 3.0);
    if max_gap < gap_threshold {
        return full_turn();
    }

    let u_start = angles[gap_end_idx];
    let gap_start_idx = if gap_end_idx == 0 {
        angles.len() - 1
    } else {
        gap_end_idx - 1
    };
    let u_end = angles[gap_start_idx];

    if u_end > u_start {
        Ok((u_start, u_end))
    } else {
        Ok((u_start, u_end + TAU))
    }
}

/// Compute the latitude (v) range for a sphere face from its wire boundary.
#[must_use]
pub fn compute_sphere_v_range(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    sphere: &remus_math::surfaces::SphericalSurface,
) -> (f64, f64) {
    use std::f64::consts::FRAC_PI_2;

    let mut wire_pts = Vec::new();
    if let Ok(wire) = topo.wire(face_data.outer_wire()) {
        wire_pts.reserve(wire.edges().len());
        for oe in wire.edges() {
            if let Ok(edge) = topo.edge(oe.edge())
                && let Ok(vertex) = topo.vertex(edge.start())
            {
                wire_pts.push(vertex.point());
            }
        }
    }

    if wire_pts.len() < 3 {
        return (-FRAC_PI_2, FRAC_PI_2);
    }

    let avg_v: f64 = wire_pts
        .iter()
        .map(|pt| sphere.project_point(*pt).1)
        .sum::<f64>()
        / wire_pts.len() as f64;

    // Which pole the face covers is the wire's winding about the sphere's OWN
    // axis. Projecting onto the world XY plane assumed an unrotated frame: a
    // sphere whose equator lies in a plane normal to world Y projects to a
    // degenerate line whose signed area is rounding noise, and far from the
    // origin that noise gave both hemispheres of a rotated primitive the same
    // sign, so both swept the same half and the solid meshed open (B41).
    let winding: f64 = wire_pts
        .iter()
        .zip(wire_pts.iter().cycle().skip(1))
        .map(|(a, b)| {
            (*a - sphere.center())
                .cross(*b - sphere.center())
                .dot(sphere.z_axis())
        })
        .sum();
    if winding > 0.0 {
        (avg_v, FRAC_PI_2)
    } else {
        (-FRAC_PI_2, avg_v)
    }
}

/// Determine the [`AnalyticKind`] for sphere tessellation based on v-range.
pub(super) fn sphere_analytic_kind(v_range: (f64, f64)) -> super::AnalyticKind {
    use super::AnalyticKind;
    use std::f64::consts::FRAC_PI_2;
    let eps = 1e-6;
    let has_south_pole = (v_range.0 + FRAC_PI_2).abs() < eps;
    let has_north_pole = (v_range.1 - FRAC_PI_2).abs() < eps;
    match (has_south_pole, has_north_pole) {
        (true, true) => AnalyticKind::SpherePole,
        (true, false) => AnalyticKind::ConeApex,
        (false, true) => AnalyticKind::VMaxPole,
        (false, false) => AnalyticKind::General,
    }
}

/// Evaluate the surface normal at `(u, v)`, returning a fallback for degenerate points.
fn safe_normal(surface: &remus_math::nurbs::surface::NurbsSurface, u: f64, v: f64) -> Vec3 {
    surface.normal(u, v).unwrap_or(Vec3::new(0.0, 0.0, 1.0))
}

/// `(surface.evaluate(u, v), safe_normal(surface, u, v))` from one basis solve.
fn point_and_safe_normal(
    surface: &remus_math::nurbs::surface::NurbsSurface,
    u: f64,
    v: f64,
) -> (Point3, Vec3) {
    let (point, normal) = surface.point_and_normal(u, v);
    (point, normal.unwrap_or(Vec3::new(0.0, 0.0, 1.0)))
}

/// Whether a quad cell's normals turn by more than `angular_tol` across any
/// pair of its sampled corners/center.
///
/// `angular_tol <= 0` disables the angular criterion.
#[allow(clippy::similar_names)]
fn cell_exceeds_angular(
    surface: &remus_math::nurbs::surface::NurbsSurface,
    u_min: f64,
    u_max: f64,
    v_min: f64,
    v_max: f64,
    angular_tol: f64,
) -> bool {
    if angular_tol <= 0.0 {
        return false;
    }
    let u_mid = 0.5 * (u_min + u_max);
    let v_mid = 0.5 * (v_min + v_max);
    let normals = [
        safe_normal(surface, u_min, v_min),
        safe_normal(surface, u_max, v_min),
        safe_normal(surface, u_max, v_max),
        safe_normal(surface, u_min, v_max),
        safe_normal(surface, u_mid, v_mid),
    ];
    let mut min_dot = 1.0_f64;
    for i in 0..normals.len() {
        for j in (i + 1)..normals.len() {
            min_dot = min_dot.min(normals[i].dot(normals[j]));
        }
    }
    min_dot.clamp(-1.0, 1.0).acos() > angular_tol
}

/// Compute the refinement error for a quad cell using combined metrics.
#[allow(clippy::similar_names)]
fn cell_refinement_error(
    surface: &remus_math::nurbs::surface::NurbsSurface,
    u_min: f64,
    u_max: f64,
    v_min: f64,
    v_max: f64,
) -> f64 {
    let u_mid = 0.5 * (u_min + u_max);
    let v_mid = 0.5 * (v_min + v_max);

    let (p00, n00) = point_and_safe_normal(surface, u_min, v_min);
    let (p10, n10) = point_and_safe_normal(surface, u_max, v_min);
    let (p11, n11) = point_and_safe_normal(surface, u_max, v_max);
    let (p01, n01) = point_and_safe_normal(surface, u_min, v_max);
    let (p_mid, n_mid) = point_and_safe_normal(surface, u_mid, v_mid);

    let bilinear_mid = Point3::new(
        0.25 * (p00.x() + p10.x() + p11.x() + p01.x()),
        0.25 * (p00.y() + p10.y() + p11.y() + p01.y()),
        0.25 * (p00.z() + p10.z() + p11.z() + p01.z()),
    );
    let sag = (p_mid - bilinear_mid).length();

    let normals = [n00, n10, n11, n01, n_mid];

    let mut max_normal_dev = 0.0_f64;
    for i in 0..normals.len() {
        for j in (i + 1)..normals.len() {
            let dev = 1.0 - normals[i].dot(normals[j]);
            max_normal_dev = max_normal_dev.max(dev);
        }
    }

    let edge_mids = [
        surface.evaluate(u_mid, v_min),
        surface.evaluate(u_mid, v_max),
        surface.evaluate(u_min, v_mid),
        surface.evaluate(u_max, v_mid),
    ];

    let edge_linear_mids = [
        lerp_point(p00, p10),
        lerp_point(p01, p11),
        lerp_point(p00, p01),
        lerp_point(p10, p11),
    ];

    let mut max_edge_sag = 0.0_f64;
    for i in 0..4 {
        let edge_sag = (edge_mids[i] - edge_linear_mids[i]).length();
        max_edge_sag = max_edge_sag.max(edge_sag);
    }

    let diag = (p11 - p00).length().max((p10 - p01).length());
    let normal_sag = max_normal_dev * diag * 0.5;

    // Two flat triangles stand off a cell that leaves the plane of its corners,
    // even where every line of the surface is straight: at the middle, by a
    // quarter of what the corners miss a parallelogram by.
    let warp = ((p00 - p10) - (p01 - p11)).dot(n_mid).abs() / 4.0;

    sag.max(max_edge_sag).max(normal_sag).max(warp)
}

/// Linear interpolation (midpoint) of two points.
fn lerp_point(a: Point3, b: Point3) -> Point3 {
    Point3::new(
        0.5 * (a.x() + b.x()),
        0.5 * (a.y() + b.y()),
        0.5 * (a.z() + b.z()),
    )
}

/// Build the adaptive quadtree by recursive subdivision. Returns whether every
/// cell got within the limits before the depth ran out.
#[allow(clippy::similar_names)]
fn build_quadtree(
    surface: &remus_math::nurbs::surface::NurbsSurface,
    cells: &mut Vec<AdaptiveCell>,
    cell_idx: usize,
    threshold: f64,
    angular_tol: f64,
) -> bool {
    let cell = &cells[cell_idx];

    let u_min = cell.u_min;
    let u_max = cell.u_max;
    let v_min = cell.v_min;
    let v_max = cell.v_max;
    let depth = cell.depth;

    let error = cell_refinement_error(surface, u_min, u_max, v_min, v_max);
    let angular_exceeded = cell_exceeds_angular(surface, u_min, u_max, v_min, v_max, angular_tol);
    if error <= threshold && !angular_exceeded {
        return true;
    }
    if depth >= MAX_DEPTH {
        return false;
    }

    let u_mid = 0.5 * (u_min + u_max);
    let v_mid = 0.5 * (v_min + v_max);
    let child_depth = depth + 1;

    let c0 = cells.len();
    cells.push(AdaptiveCell {
        u_min,
        u_max: u_mid,
        v_min,
        v_max: v_mid,
        depth: child_depth,
        children: None,
    });
    cells.push(AdaptiveCell {
        u_min: u_mid,
        u_max,
        v_min,
        v_max: v_mid,
        depth: child_depth,
        children: None,
    });
    cells.push(AdaptiveCell {
        u_min,
        u_max: u_mid,
        v_min: v_mid,
        v_max,
        depth: child_depth,
        children: None,
    });
    cells.push(AdaptiveCell {
        u_min: u_mid,
        u_max,
        v_min: v_mid,
        v_max,
        depth: child_depth,
        children: None,
    });

    cells[cell_idx].children = Some([c0, c0 + 1, c0 + 2, c0 + 3]);

    let mut within = true;
    for i in 0..4 {
        within &= build_quadtree(surface, cells, c0 + i, threshold, angular_tol);
    }
    within
}

/// Conforming pass: ensure no more than 1 level difference between adjacent leaf cells.
fn conforming_pass(
    surface: &remus_math::nurbs::surface::NurbsSurface,
    cells: &mut Vec<AdaptiveCell>,
) {
    for _pass in 0..MAX_DEPTH {
        let mut to_subdivide = Vec::new();

        let len = cells.len();
        for i in 0..len {
            if cells[i].children.is_some() {
                continue;
            }

            let depth = cells[i].depth;
            let u_min = cells[i].u_min;
            let u_max = cells[i].u_max;
            let v_min = cells[i].v_min;
            let v_max = cells[i].v_max;

            if needs_conforming_subdivision(cells, i, depth, u_min, u_max, v_min, v_max) {
                to_subdivide.push(i);
            }
        }

        if to_subdivide.is_empty() {
            break;
        }

        for &cell_idx in &to_subdivide {
            if cells[cell_idx].children.is_some() {
                continue;
            }
            force_subdivide(surface, cells, cell_idx);
        }
    }
}

/// Check if a leaf cell needs conforming subdivision (neighbor is 2+ levels deeper).
#[allow(clippy::similar_names)]
fn needs_conforming_subdivision(
    cells: &[AdaptiveCell],
    _cell_idx: usize,
    depth: u8,
    u_min: f64,
    u_max: f64,
    v_min: f64,
    v_max: f64,
) -> bool {
    let eps = (u_max - u_min) * 0.01;
    let u_mid = 0.5 * (u_min + u_max);
    let v_mid = 0.5 * (v_min + v_max);

    let probes = [
        (u_mid, v_min - eps),
        (u_mid, v_max + eps),
        (u_min - eps, v_mid),
        (u_max + eps, v_mid),
    ];

    for &(pu, pv) in &probes {
        if let Some(neighbor_depth) = find_leaf_depth_at(cells, pu, pv)
            && neighbor_depth > depth + 1
        {
            return true;
        }
    }
    false
}

/// Find the depth of the leaf cell containing the given parameter point.
fn find_leaf_depth_at(cells: &[AdaptiveCell], u: f64, v: f64) -> Option<u8> {
    let n_roots = INITIAL_CELLS * INITIAL_CELLS;
    for root_idx in 0..n_roots.min(cells.len()) {
        if let Some(depth) = find_leaf_depth_recursive(cells, root_idx, u, v) {
            return Some(depth);
        }
    }
    None
}

/// Recursively find the leaf depth at a given point within a cell subtree.
fn find_leaf_depth_recursive(cells: &[AdaptiveCell], idx: usize, u: f64, v: f64) -> Option<u8> {
    let cell = &cells[idx];
    if u < cell.u_min || u > cell.u_max || v < cell.v_min || v > cell.v_max {
        return None;
    }

    match cell.children {
        None => Some(cell.depth),
        Some(children) => {
            for &child in &children {
                if let Some(d) = find_leaf_depth_recursive(cells, child, u, v) {
                    return Some(d);
                }
            }
            Some(cell.depth + 1)
        }
    }
}

/// Force-subdivide a leaf cell (for conforming pass, no curvature check).
#[allow(clippy::similar_names)]
fn force_subdivide(
    surface: &remus_math::nurbs::surface::NurbsSurface,
    cells: &mut Vec<AdaptiveCell>,
    cell_idx: usize,
) {
    let cell = &cells[cell_idx];
    if cell.depth >= MAX_DEPTH + 2 {
        return;
    }
    let u_min = cell.u_min;
    let u_max = cell.u_max;
    let v_min = cell.v_min;
    let v_max = cell.v_max;
    let child_depth = cell.depth + 1;

    let u_mid = 0.5 * (u_min + u_max);
    let v_mid = 0.5 * (v_min + v_max);

    let c0 = cells.len();
    cells.push(AdaptiveCell {
        u_min,
        u_max: u_mid,
        v_min,
        v_max: v_mid,
        depth: child_depth,
        children: None,
    });
    cells.push(AdaptiveCell {
        u_min: u_mid,
        u_max,
        v_min,
        v_max: v_mid,
        depth: child_depth,
        children: None,
    });
    cells.push(AdaptiveCell {
        u_min,
        u_max: u_mid,
        v_min: v_mid,
        v_max,
        depth: child_depth,
        children: None,
    });
    cells.push(AdaptiveCell {
        u_min: u_mid,
        u_max,
        v_min: v_mid,
        v_max,
        depth: child_depth,
        children: None,
    });

    cells[cell_idx].children = Some([c0, c0 + 1, c0 + 2, c0 + 3]);

    let _ = surface;
}

/// Tessellate a NURBS surface via curvature-adaptive subdivision.
#[allow(clippy::too_many_lines)]
pub(super) fn tessellate_nurbs(
    surface: &remus_math::nurbs::surface::NurbsSurface,
    deflection: f64,
    angular_tol: f64,
) -> TriangleMeshUV {
    let (u_lo, u_hi) = surface.domain_u();
    let (v_lo, v_hi) = surface.domain_v();

    let mut cells = Vec::with_capacity(256);

    #[allow(clippy::cast_precision_loss)]
    let du = (u_hi - u_lo) / INITIAL_CELLS as f64;
    #[allow(clippy::cast_precision_loss)]
    let dv = (v_hi - v_lo) / INITIAL_CELLS as f64;

    for i in 0..INITIAL_CELLS {
        for j in 0..INITIAL_CELLS {
            #[allow(clippy::cast_precision_loss)]
            let u_min = u_lo + (i as f64) * du;
            #[allow(clippy::cast_precision_loss)]
            let u_max = u_lo + ((i + 1) as f64) * du;
            #[allow(clippy::cast_precision_loss)]
            let v_min = v_lo + (j as f64) * dv;
            #[allow(clippy::cast_precision_loss)]
            let v_max = v_lo + ((j + 1) as f64) * dv;

            cells.push(AdaptiveCell {
                u_min,
                u_max,
                v_min,
                v_max,
                depth: 0,
                children: None,
            });
        }
    }

    let n_roots = INITIAL_CELLS * INITIAL_CELLS;
    let mut within = true;
    for i in 0..n_roots {
        within &= build_quadtree(surface, &mut cells, i, deflection, angular_tol);
    }
    // The tree halves the parameters to a fixed depth, and a twist can be
    // narrower than that. Lines and triangles placed by it are not so limited.
    if !within
        && let Some(facets) =
            super::nonplanar::whole_twisted_surface(surface, deflection, angular_tol)
    {
        let mut mesh = TriangleMesh::default();
        for &(u, v) in &facets.uvs {
            let (point, normal) = point_and_safe_normal(surface, u, v);
            mesh.positions.push(point);
            mesh.normals.push(normal);
        }
        #[allow(clippy::cast_possible_truncation)]
        mesh.indices.extend(
            facets
                .triangles
                .iter()
                .flatten()
                .map(|&corner| corner as u32),
        );
        let uvs = facets.uvs.into_iter().map(|(u, v)| [u, v]).collect();
        return TriangleMeshUV { mesh, uvs };
    }

    conforming_pass(surface, &mut cells);

    let leaf_count = cells.iter().filter(|c| c.children.is_none()).count();
    let mut eval_cache: DetHashMap<(u64, u64), (Point3, Vec3)> = DetHashMap::default();
    let mut positions = Vec::with_capacity(leaf_count * 4);
    let mut normals = Vec::with_capacity(leaf_count * 4);
    let mut uvs: Vec<[f64; 2]> = Vec::with_capacity(leaf_count * 4);
    let mut indices = Vec::with_capacity(leaf_count * 6);
    let mut vertex_map: DetHashMap<(u64, u64), u32> = DetHashMap::default();

    let get_or_insert_vertex = |u: f64,
                                v: f64,
                                eval_cache: &mut DetHashMap<(u64, u64), (Point3, Vec3)>,
                                positions: &mut Vec<Point3>,
                                normals: &mut Vec<Vec3>,
                                uvs: &mut Vec<[f64; 2]>,
                                vertex_map: &mut DetHashMap<(u64, u64), u32>|
     -> u32 {
        let key = (u.to_bits(), v.to_bits());
        if let Some(&idx) = vertex_map.get(&key) {
            return idx;
        }
        let &mut (pos, nrm) = eval_cache
            .entry(key)
            .or_insert_with(|| point_and_safe_normal(surface, u, v));
        #[allow(clippy::cast_possible_truncation)]
        let idx = positions.len() as u32;
        positions.push(pos);
        normals.push(nrm);
        uvs.push([u, v]);
        vertex_map.insert(key, idx);
        idx
    };

    for cell in &cells {
        if cell.children.is_some() {
            continue;
        }

        let i00 = get_or_insert_vertex(
            cell.u_min,
            cell.v_min,
            &mut eval_cache,
            &mut positions,
            &mut normals,
            &mut uvs,
            &mut vertex_map,
        );
        let i10 = get_or_insert_vertex(
            cell.u_max,
            cell.v_min,
            &mut eval_cache,
            &mut positions,
            &mut normals,
            &mut uvs,
            &mut vertex_map,
        );
        let i11 = get_or_insert_vertex(
            cell.u_max,
            cell.v_max,
            &mut eval_cache,
            &mut positions,
            &mut normals,
            &mut uvs,
            &mut vertex_map,
        );
        let i01 = get_or_insert_vertex(
            cell.u_min,
            cell.v_max,
            &mut eval_cache,
            &mut positions,
            &mut normals,
            &mut uvs,
            &mut vertex_map,
        );

        indices.push(i00);
        indices.push(i10);
        indices.push(i11);

        indices.push(i00);
        indices.push(i11);
        indices.push(i01);
    }

    TriangleMeshUV {
        mesh: TriangleMesh {
            positions,
            normals,
            indices,
        },
        uvs,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::cell::Cell;
    use std::f64::consts::{PI, TAU};

    use remus_math::curves::Circle3D;
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    use super::*;

    #[test]
    fn split_rim_anchor_collects_all_cycles_once() {
        const CYCLE_COUNT: usize = 32;

        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
        let seam_parameter = 0.7;
        let mut topo = Topology::new();
        let mut oriented = Vec::with_capacity(CYCLE_COUNT * 2);
        let mut expected_anchor = None;
        for _ in 0..CYCLE_COUNT {
            let start = topo.add_vertex(Vertex::new(circle.evaluate(seam_parameter), 1e-7));
            let split = topo.add_vertex(Vertex::new(circle.evaluate(seam_parameter + PI), 1e-7));
            let mut first_edge = Edge::new(start, split, EdgeCurve::Circle(circle.clone()));
            first_edge.set_trim(Some((seam_parameter, seam_parameter + PI)));
            let first = topo.add_edge(first_edge);
            let mut second_edge = Edge::new(split, start, EdgeCurve::Circle(circle.clone()));
            second_edge.set_trim(Some((seam_parameter + PI, seam_parameter + TAU)));
            let second = topo.add_edge(second_edge);
            expected_anchor.get_or_insert(start);
            oriented.push(OrientedEdge::new(first, true));
            oriented.push(OrientedEdge::new(second, true));
        }
        let wire = topo.add_wire(Wire::new(oriented, true).unwrap());
        let face = topo.add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));

        let projections = Cell::new(0_usize);
        let project = |point| {
            projections.set(projections.get() + 1);
            (circle.project(point), 0.0)
        };
        let anchor = full_turn_anchor(&topo, topo.face(face).unwrap(), &project)
            .unwrap()
            .unwrap();
        let expected = circle.project(topo.vertex(expected_anchor.unwrap()).unwrap().point());
        let offset = (anchor - expected).rem_euclid(TAU);
        assert!(offset.min(TAU - offset) < 1e-12);
        assert_eq!(projections.get(), CYCLE_COUNT * 2 * 3 + 1);
    }
}
