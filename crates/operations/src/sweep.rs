// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Path sweep: sweep a profile along a NURBS curve.
//!
//! Creates a solid by moving a planar profile along an arbitrary NURBS curve
//! path, keeping the profile perpendicular to the path tangent at each sample
//! point. Uses rotation-minimizing frames (double-reflection method) to avoid
//! Frenet-frame singularities on straight segments and inflection points.

use std::borrow::Cow;

use remus_math::compact_sort::CompactSort;
use remus_math::mat::Mat4;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface_fitting::interpolate_surface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};
use remus_topology::{BodyClass, BodyId, Topology};

use crate::dot_normal_point;
pub use crate::exact_sweep::spline_path::sweep_spline_path;

/// A coordinate frame at a point along the path.
struct Frame {
    origin: Point3,
    tangent: Vec3,
    up: Vec3,
    right: Vec3,
}

/// A clamped single span has only two distinct endpoint knots. Replacing
/// those blocks with 0/1 is an exact affine chart change: control points and
/// weights are unchanged. It avoids both quantized native sample stations and
/// underflow in derivatives of curves whose native span is enormous. Leave
/// unit charts and general knot vectors untouched (no interior-knot rounding).
#[allow(clippy::float_cmp)] // Knot/domain identity is exact, not geometric proximity.
fn sweep_path(path: &NurbsCurve) -> Result<Cow<'_, NurbsCurve>, crate::OperationsError> {
    let (start, end) = path.domain();
    if !start.is_finite() || !end.is_finite() || end <= start {
        return Err(crate::OperationsError::InvalidInput {
            reason: "sweep path requires a finite increasing native domain".into(),
        });
    }
    if start == 0.0 && end == 1.0 {
        return Ok(Cow::Borrowed(path));
    }
    let block = path.degree() + 1;
    if path.control_points().len() == block
        && path.knots()[..block].iter().all(|&u| u == start)
        && path.knots()[block..].iter().all(|&u| u == end)
    {
        let knots = std::iter::repeat_n(0.0, block)
            .chain(std::iter::repeat_n(1.0, block))
            .collect();
        return Ok(Cow::Owned(NurbsCurve::new(
            path.degree(),
            knots,
            path.control_points().to_vec(),
            path.weights().to_vec(),
        )?));
    }
    Ok(Cow::Borrowed(path))
}

/// Map normalized progress to a curve's retained native chart. Endpoints are
/// copied exactly; opposite-sign spans that overflow subtraction use a convex
/// combination instead. Actual station order is checked by `sample_parameters`.
fn native_parameter(path: &NurbsCurve, q: f64) -> f64 {
    parameter_at(path.domain(), q)
}

fn parameter_at((start, end): (f64, f64), q: f64) -> f64 {
    if q <= 0.0 {
        start
    } else if q >= 1.0 {
        end
    } else if (end - start).is_finite() {
        start + (end - start) * q
    } else {
        start * (1.0 - q) + end * q
    }
}

fn sample_parameters(
    path: &NurbsCurve,
    segments: usize,
    closed: bool,
) -> Result<Vec<f64>, crate::OperationsError> {
    interval_parameters(path.domain(), segments, closed)
}

fn interval_parameters(
    domain: (f64, f64),
    segments: usize,
    closed: bool,
) -> Result<Vec<f64>, crate::OperationsError> {
    let count = segments.saturating_add(usize::from(!closed));
    let limit = isize::MAX as usize / size_of::<Frame>();
    if count > limit {
        return Err(remus_math::MathError::ResourceLimitExceeded {
            resource: "sweep parameter samples",
            limit,
            actual: count,
        }
        .into());
    }
    // Check endpoint-adjacent stations before allocating: coarse charts (or a
    // count beyond f64's integer resolution) can alias before the full walk.
    if segments > 1 {
        #[allow(clippy::cast_precision_loss)]
        let first = parameter_at(domain, 1.0 / segments as f64);
        #[allow(clippy::cast_precision_loss)]
        let last = parameter_at(domain, (segments - 1) as f64 / segments as f64);
        let (start, end) = domain;
        if first <= start || last >= end {
            return Err(unresolved_path_samples());
        }
    }
    let mut parameters = Vec::with_capacity(count);
    for k in 0..count {
        #[allow(clippy::cast_precision_loss)]
        let q = k as f64 / segments as f64;
        let u = parameter_at(domain, q);
        if !u.is_finite() || parameters.last().is_some_and(|previous| u <= *previous) {
            return Err(unresolved_path_samples());
        }
        parameters.push(u);
    }
    Ok(parameters)
}

fn unresolved_path_samples() -> crate::OperationsError {
    crate::OperationsError::Unsupported {
        operation: "sweep",
        reason: "requested sample stations cannot be resolved in the native path domain".into(),
    }
}

/// Keep failed evaluation numerics out of topology, including contact modes
/// that retain their historical tangent fallback at a stationary point.
fn validate_frames(frames: &[Frame]) -> Result<(), crate::OperationsError> {
    for frame in frames {
        let p = frame.origin;
        let vectors = [frame.tangent, frame.up, frame.right];
        if ![p.x(), p.y(), p.z()].into_iter().all(f64::is_finite)
            || vectors
                .iter()
                .any(|v| ![v.x(), v.y(), v.z()].into_iter().all(f64::is_finite))
        {
            return Err(crate::OperationsError::Unsupported {
                operation: "sweep",
                reason: "native path sampling produced non-finite geometry".into(),
            });
        }
    }
    Ok(())
}

/// Native parameter labels define the guide correspondence. Near-equal labels
/// are not a certificate of the same correspondence, so no model tolerance is
/// applied to this API identity check.
#[allow(clippy::float_cmp)]
fn check_guide_domain(path: &NurbsCurve, aux: &NurbsCurve) -> Result<(), crate::OperationsError> {
    if path.domain() != aux.domain() {
        return Err(crate::OperationsError::Unsupported {
            operation: "sweep_guided",
            reason: "main and auxiliary spines must have matching native parameter domains".into(),
        });
    }
    Ok(())
}

/// Compute rotation-minimizing frames along a NURBS path.
///
/// Samples the path at evenly-spaced parameter values across its domain and
/// propagates the initial up-vector using the double-reflection method to
/// produce smooth, twist-free frames. For open paths, produces
/// `num_segments + 1` frames (domain start through domain end). For closed
/// paths, produces `num_segments` frames, omitting the last since it
/// duplicates the first. The path's domain need not be [0, 1] — sub-curves
/// from `curve_split` keep the parent parameterization.
fn compute_frames(
    path: &NurbsCurve,
    num_segments: usize,
    initial_up: Vec3,
    is_closed: bool,
) -> Result<Vec<Frame>, crate::OperationsError> {
    let parameters = sample_parameters(path, num_segments, is_closed)?;
    let mut samples = Vec::with_capacity(parameters.len());
    for u in parameters {
        samples.push((path.evaluate(u), path.tangent(u)?));
    }

    let frames = frames_from_samples(&samples, initial_up);
    validate_frames(&frames)?;
    Ok(frames)
}

/// Build rotation-minimizing frames from an ordered `(origin, tangent)` sample
/// list.
///
/// The samples need not come from a single curve — corner-rounded paths splice
/// straight runs and arc runs together — so this works on the sampled sequence
/// rather than on a parameter range. Uses the same double-reflection propagation
/// as [`compute_frames`], which is exact (zero twist) on a planar circular arc.
fn frames_from_samples(samples: &[(Point3, Vec3)], initial_up: Vec3) -> Vec<Frame> {
    let mut frames = Vec::with_capacity(samples.len());
    let Some(&(origin0, t0)) = samples.first() else {
        return frames;
    };
    let up0 = orthogonalize(initial_up, t0);
    let right0 = t0.cross(up0);
    frames.push(Frame {
        origin: origin0,
        tangent: t0,
        up: up0,
        right: right0,
    });

    // Propagate frames using the double-reflection method (Wang et al. 2008).
    //
    // Two reflections per step:
    //   1. Reflect across the plane bisecting consecutive origins (position change).
    //   2. Reflect across the plane bisecting the reflected tangent and new tangent.
    for k in 1..samples.len() {
        let (origin, tangent) = samples[k];

        let prev = &frames[k - 1];

        // Reflection 1: across the plane bisecting the two consecutive origins.
        let v1 = origin - prev.origin;
        let c1 = v1.dot(v1);
        let (up_l, tangent_l) = if c1 < 1e-30 {
            (prev.up, prev.tangent)
        } else {
            let up_r = prev.up - v1 * (2.0 * v1.dot(prev.up) / c1);
            let t_r = prev.tangent - v1 * (2.0 * v1.dot(prev.tangent) / c1);
            (up_r, t_r)
        };

        // Reflection 2: across the plane bisecting the reflected tangent
        // and the actual tangent at the new sample.
        let v2 = tangent - tangent_l;
        let c2 = v2.dot(v2);
        let up = if c2 < 1e-30 {
            orthogonalize(up_l, tangent)
        } else {
            let reflected = up_l - v2 * (2.0 * v2.dot(up_l) / c2);
            orthogonalize(reflected, tangent)
        };

        let right = tangent.cross(up);
        frames.push(Frame {
            origin,
            tangent,
            up,
            right,
        });
    }

    frames
}

/// The profile's own orthonormal basis `(right, up, tangent)` for mapping its 2D
/// shape onto the path's perpendicular plane.
///
/// `tangent` is the profile normal, so a planar profile has ~zero tangent
/// component and is mapped entirely into `right`/`up`; the profile is then swept
/// perpendicular to the path regardless of how its plane was oriented relative
/// to the path (an edge-on profile no longer collapses to a flat ribbon). For a
/// profile already perpendicular to the path this equals the path frame's basis,
/// leaving such sweeps unchanged.
fn profile_basis(input_normal: Vec3) -> (Vec3, Vec3, Vec3) {
    let tangent = input_normal
        .normalize()
        .unwrap_or_else(|_| Vec3::new(0.0, 0.0, 1.0));
    let up = orthogonalize(pick_reference_axis(tangent), tangent);
    let right = tangent.cross(up);
    (right, up, tangent)
}

/// Project `v` to be perpendicular to `tangent`, then normalize.
///
/// Falls back to a world-axis-based vector if the projection is degenerate.
fn orthogonalize(v: Vec3, tangent: Vec3) -> Vec3 {
    let projected = v - tangent * tangent.dot(v);
    // A normalized tangent can have length 1 +/- one rounding unit. For
    // exactly parallel inputs the subtraction above then leaves a tiny
    // *parallel* residual; normalizing it would collapse the frame's right
    // vector. Detect exact collinearity independently before that subtraction
    // is allowed to choose the up-vector. Non-collinear frames keep the
    // existing projection arithmetic.
    if v.cross(tangent).length_squared() > 0.0
        && let Ok(up) = projected.normalize()
    {
        return up;
    }
    // Fallback: pick a world axis that isn't parallel to the tangent.
    let candidate = if tangent.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let proj2 = candidate - tangent * tangent.dot(candidate);
    // This should always succeed since candidate is chosen to not be
    // parallel to tangent.
    proj2.normalize().unwrap_or(Vec3::new(0.0, 0.0, 1.0))
}

/// Transform a profile vertex from its original position to a frame location.
///
/// The vertex's offset from the profile centroid is decomposed into the
/// initial frame's coordinate system (right, up, tangent), then
/// reconstructed in the target frame. Including the tangent component
/// ensures correct geometry even when the profile plane is not
/// perpendicular to the initial path tangent.
fn transform_point(
    point: Point3,
    centroid: Point3,
    initial_right: Vec3,
    initial_up: Vec3,
    initial_tangent: Vec3,
    frame: &Frame,
) -> Point3 {
    let offset = point - centroid;
    let local_r = initial_right.dot(offset);
    let local_u = initial_up.dot(offset);
    let local_t = initial_tangent.dot(offset);
    frame.origin + frame.right * local_r + frame.up * local_u + frame.tangent * local_t
}

/// Scale every boundary about the same frame origin. Scale is dimensionless;
/// a model-space linear tolerance must not suppress a requested scale change.
fn scale_about_frame(point: Point3, frame: &Frame, scale: f64) -> Point3 {
    if scale.to_bits() == 1.0_f64.to_bits() {
        point
    } else {
        frame.origin + (point - frame.origin) * scale
    }
}

/// Data from sweeping a single wire through frames.
struct SweptWireData {
    ring_verts: Vec<Vec<VertexId>>,
    ring_edges: Vec<Vec<remus_topology::edge::EdgeId>>,
    path_edges: Vec<Vec<remus_topology::edge::EdgeId>>,
    n: usize,
}

/// Sweep a wire's vertices through the given frames, creating ring vertices,
/// ring edges, and path edges.
///
/// `centroid`, `initial_right/up/tangent` define the local coordinate system
/// from which profile offsets are measured.
#[allow(clippy::too_many_arguments)]
fn sweep_wire_through_frames(
    topo: &mut Topology,
    wire_id: remus_topology::wire::WireId,
    centroid: Point3,
    initial_right: Vec3,
    initial_up: Vec3,
    initial_tangent: Vec3,
    frames: &[Frame],
    scales: Option<&[f64]>,
    num_segments: usize,
    is_closed: bool,
) -> Result<SweptWireData, crate::OperationsError> {
    let tol = Tolerance::new();

    let wire = topo.wire(wire_id)?;
    let oriented: Vec<_> = wire.edges().to_vec();
    let n = oriented.len();

    let mut verts: Vec<VertexId> = Vec::with_capacity(n);
    for oe in &oriented {
        let edge = topo.edge(oe.edge())?;
        let vid = oe.oriented_start(edge);
        verts.push(vid);
    }

    let mut positions: Vec<Point3> = verts
        .iter()
        .map(|&vid| topo.vertex(vid).map(remus_topology::vertex::Vertex::point))
        .collect::<Result<_, _>>()?;
    // This helper builds inner boundaries only. Normalize their winding in
    // the profile basis before creating ring edges, so both caps and walls
    // use the same material-side orientation for either stored hole winding.
    if crate::winding::newell_normal(&positions).dot(initial_tangent) > 0.0 {
        positions.reverse();
    }

    let mut ring_verts: Vec<Vec<VertexId>> = Vec::with_capacity(num_segments + 1);
    for (ring_index, frame) in frames.iter().enumerate() {
        let ring: Vec<VertexId> = positions
            .iter()
            .map(|&pos| {
                let transformed = transform_point(
                    pos,
                    centroid,
                    initial_right,
                    initial_up,
                    initial_tangent,
                    frame,
                );
                let scale = scales.map_or(1.0, |values| values[ring_index]);
                topo.add_vertex(Vertex::new(
                    scale_about_frame(transformed, frame, scale),
                    tol.linear,
                ))
            })
            .collect();
        ring_verts.push(ring);
    }

    // For closed paths, alias first ring as last so indexing works unchanged.
    if is_closed {
        ring_verts.push(ring_verts[0].clone());
    }

    let real_ring_count = if is_closed {
        ring_verts.len() - 1
    } else {
        ring_verts.len()
    };
    let mut ring_edges: Vec<Vec<remus_topology::edge::EdgeId>> =
        Vec::with_capacity(num_segments + 1);
    for ring in &ring_verts[..real_ring_count] {
        let edges: Vec<_> = (0..n)
            .map(|i| {
                let next = (i + 1) % n;
                topo.add_edge(Edge::new(ring[i], ring[next], EdgeCurve::Line))
            })
            .collect();
        ring_edges.push(edges);
    }
    if is_closed {
        ring_edges.push(ring_edges[0].clone());
    }

    let mut path_edges: Vec<Vec<remus_topology::edge::EdgeId>> = Vec::with_capacity(num_segments);
    for seg in 0..num_segments {
        let edges: Vec<_> = (0..n)
            .map(|i| {
                topo.add_edge(Edge::new(
                    ring_verts[seg][i],
                    ring_verts[seg + 1][i],
                    EdgeCurve::Line,
                ))
            })
            .collect();
        path_edges.push(edges);
    }

    Ok(SweptWireData {
        ring_verts,
        ring_edges,
        path_edges,
        n,
    })
}

/// Build inward-facing side faces for an inner wire swept through frames.
fn build_inner_side_faces(
    topo: &mut Topology,
    iwd: &SweptWireData,
    num_segments: usize,
) -> Result<Vec<FaceId>, crate::OperationsError> {
    let mut faces = Vec::new();

    for seg in 0..num_segments {
        let ring_points: Vec<Point3> = iwd.ring_verts[seg]
            .iter()
            .map(|&vertex| topo.vertex(vertex).map(Vertex::point))
            .collect::<Result<_, _>>()?;
        let path_hint = topo.vertex(iwd.ring_verts[seg + 1][0])?.point() - ring_points[0];
        let follows_path_winding =
            crate::winding::newell_normal(&ring_points).dot(path_hint) >= 0.0;
        for i in 0..iwd.n {
            let next_i = (i + 1) % iwd.n;

            let p0 = topo.vertex(iwd.ring_verts[seg][i])?.point();
            let p1 = topo.vertex(iwd.ring_verts[seg][next_i])?.point();
            let p_next = topo.vertex(iwd.ring_verts[seg + 1][i])?.point();
            let p1_next = topo.vertex(iwd.ring_verts[seg + 1][next_i])?.point();
            let edge_dir = p1 - p0;
            let path_dir = p_next - p0;
            // Inner loops are accepted in either stored winding. Point the
            // wall into the opening instead of assuming that the caller has
            // already normalized it against the outer boundary.
            let side_normal = if follows_path_winding {
                path_dir.cross(edge_dir)
            } else {
                edge_dir.cross(path_dir)
            }
            .normalize()
            .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
            let surface =
                if (p1_next - p0).dot(side_normal).abs() <= Tolerance::new().linear * 100.0 {
                    FaceSurface::Plane {
                        normal: side_normal,
                        d: dot_normal_point(side_normal, p0),
                    }
                } else {
                    FaceSurface::Nurbs(crate::cap::bilinear_cap_patch(&[p0, p1, p1_next, p_next])?)
                };

            // Match the outer wall's edge traversal so each cap sees the
            // opposite use of its ring edge. `side_normal` above supplies the
            // material-side orientation independently of stored loop winding.
            let side_wire = Wire::new(
                vec![
                    OrientedEdge::new(iwd.ring_edges[seg][i], true),
                    OrientedEdge::new(iwd.path_edges[seg][next_i], true),
                    OrientedEdge::new(iwd.ring_edges[seg + 1][i], false),
                    OrientedEdge::new(iwd.path_edges[seg][i], false),
                ],
                true,
            )
            .map_err(crate::OperationsError::Topology)?;

            let side_wire_id = topo.add_wire(side_wire);
            let fid = topo.add_face(Face::new(side_wire_id, vec![], surface));
            faces.push(fid);
        }
    }

    Ok(faces)
}

/// Build inner wire loops for a cap face at the given ring index.
fn build_inner_cap_wires(
    topo: &mut Topology,
    inner_data: &[SweptWireData],
    ring_idx: usize,
    reversed: bool,
) -> Result<Vec<remus_topology::wire::WireId>, crate::OperationsError> {
    let mut wires = Vec::new();
    for iwd in inner_data {
        let edges: Vec<OrientedEdge> = if reversed {
            (0..iwd.n)
                .rev()
                .map(|i| OrientedEdge::new(iwd.ring_edges[ring_idx][i], false))
                .collect()
        } else {
            (0..iwd.n)
                .map(|i| OrientedEdge::new(iwd.ring_edges[ring_idx][i], true))
                .collect()
        };
        let wire = Wire::new(edges, true).map_err(crate::OperationsError::Topology)?;
        wires.push(topo.add_wire(wire));
    }
    Ok(wires)
}

/// Insert interior points into a polyline so no gap exceeds a small multiple
/// of the typical (median) sample spacing.
///
/// A single global interpolating NURBS fit through unevenly-spaced points
/// overshoots wildly where a long, sparsely-sampled span (e.g. a long straight
/// spine edge sampled only at its endpoints) sits between densely-sampled
/// high-curvature corners — chord-length parameterization does not prevent this
/// when one span is orders of magnitude longer than its neighbours. Bounding
/// the max gap keeps the fit well-conditioned. The threshold is derived from
/// the median gap, so it is scale-invariant. Both per-segment insertion and
/// total output are capped to keep the subsequent global interpolation
/// bounded on pathological inputs.
#[must_use]
pub fn densify_path_points(points: &[Point3]) -> Vec<Point3> {
    const GAP_RATIO: f64 = 4.0;
    const MAX_INSERT_PER_SEGMENT: usize = 256;
    const MAX_DENSIFIED_POINTS: usize = 256;

    if points.len() < 3 {
        return points.to_vec();
    }

    let mut gaps: Vec<f64> = points
        .windows(2)
        .map(|w| (w[1] - w[0]).length())
        .filter(|d| *d > 1e-12)
        .collect();
    if gaps.is_empty() {
        return points.to_vec();
    }
    gaps.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let median = gaps[gaps.len() / 2];
    let max_gap = median * GAP_RATIO;
    if max_gap <= 0.0 {
        return points.to_vec();
    }

    let insertion_budget = MAX_DENSIFIED_POINTS.saturating_sub(points.len());
    let mut inserted = 0;
    let mut out: Vec<Point3> = Vec::with_capacity(points.len() + insertion_budget);
    for w in points.windows(2) {
        let (a, b) = (w[0], w[1]);
        out.push(a);
        let seg = (b - a).length();
        if seg > max_gap {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let steps = ((seg / max_gap).ceil() as usize).min(MAX_INSERT_PER_SEGMENT);
            let insertions = (steps - 1).min(insertion_budget - inserted);
            for s in 1..=insertions {
                #[allow(clippy::cast_precision_loss)]
                let f = (s as f64) / (steps as f64);
                out.push(a + (b - a) * f);
            }
            inserted += insertions;
        }
    }
    if let Some(&last) = points.last() {
        out.push(last);
    }
    out
}

/// Interior samples used to confirm a path is a straight segment.
const STRAIGHT_SAMPLES: usize = 8;

/// Approximate the centroid of a planar profile's outer boundary by sampling
/// its edges.
///
/// Sampling (rather than averaging stored vertices) is needed for a single
/// closed circle, whose start and end vertex coincide at the seam — the seam
/// point is not the center.
fn profile_outer_centroid(
    topo: &Topology,
    profile: FaceId,
) -> Result<Point3, crate::OperationsError> {
    let face = topo.face(profile)?;
    let wire = topo.wire(face.outer_wire())?;
    let (mut sx, mut sy, mut sz) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut count = 0_usize;
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let (t0, t1) = crate::authoritative_edge_domain(edge, "sweep profile-centroid sampling")?;
        // Four samples per edge span a closed circle's full sweep.
        for k in 0..4 {
            let t = t0 + (t1 - t0) * (f64::from(k) / 4.0);
            let p = edge.curve().evaluate_with_endpoints(t, start, end);
            sx += p.x();
            sy += p.y();
            sz += p.z();
            count += 1;
        }
    }
    if count == 0 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "sweep profile has no outer-wire edges".into(),
        });
    }
    #[allow(clippy::cast_precision_loss)]
    let n = count as f64;
    Ok(Point3::new(sx / n, sy / n, sz / n))
}

/// Fast exact path for a straight, perpendicular sweep: it is a prism, so
/// delegate to [`crate::extrude::extrude`], which builds exact analytic side
/// faces (a circular profile becomes a true cylinder matching π·r²·L). The
/// general sweep inscribes a curved profile as a polygon and undercounts its
/// volume by ~2% (gh #965).
///
/// Returns `Ok(None)` — fall back to the general sweep — when the path is not
/// straight or the profile plane is not perpendicular to it (an oblique sweep
/// is not a prism and has different semantics).
fn try_straight_extrude(
    topo: &mut Topology,
    profile: FaceId,
    path: &NurbsCurve,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let tol = Tolerance::new();

    let normal = match topo.face(profile)?.surface() {
        FaceSurface::Plane { normal, .. } => *normal,
        _ => return Ok(None),
    };

    let start = path.evaluate(native_parameter(path, 0.0));
    let end = path.evaluate(native_parameter(path, 1.0));
    let chord = end - start;
    let length = chord.length();
    if length < tol.linear {
        return Ok(None); // closed or degenerate path
    }
    let Ok(dir) = chord.normalize() else {
        return Ok(None);
    };

    // Confirm straightness: every interior sample stays on the start→end line
    // and advances monotonically along it.
    for k in 1..STRAIGHT_SAMPLES {
        #[allow(clippy::cast_precision_loss)]
        let t = k as f64 / STRAIGHT_SAMPLES as f64;
        let v = path.evaluate(native_parameter(path, t)) - start;
        let along = v.dot(dir);
        let perp = (v - dir * along).length();
        if perp > tol.linear * 100.0 || along < -tol.linear || along > length + tol.linear {
            return Ok(None);
        }
    }

    // The profile must be perpendicular to the path (normal parallel to the
    // direction); an oblique profile is not a prism.
    if normal.dot(dir).abs() < 1.0 - 1e-6 {
        return Ok(None);
    }

    // Position a copy of the profile so its centroid lands on the path start —
    // matching the general sweep's frame[0] placement — then extrude.
    let centroid = profile_outer_centroid(topo, profile)?;
    let moved = crate::copy::copy_face(topo, profile)?;
    let shift = start - centroid;
    crate::transform::transform_face(
        topo,
        moved,
        &Mat4::translation(shift.x(), shift.y(), shift.z()),
    )?;

    Ok(Some(crate::extrude::extrude(topo, moved, dir, length)?))
}

/// Sweep a face along a path curve to produce a solid.
///
/// Creates a solid by moving a profile along a NURBS curve, with the profile
/// oriented perpendicular to the path tangent at each sample point. Side faces
/// are planar quads connecting consecutive profile rings. The profile surface
/// may be planar or curved — only its boundary is used; the end caps are filled
/// from that boundary (a planar ring gets a `Plane` cap, a non-planar 4-sided
/// ring a bilinear patch).
///
/// # Errors
///
/// Returns an error if the path has fewer than 2 control points, a degenerate
/// tangent is encountered, or a non-planar section hole is not a disjoint
/// rectangular iso-parametric loop on a four-sided bilinear cap.
#[allow(clippy::too_many_lines)]
pub fn sweep(
    topo: &mut Topology,
    profile: FaceId,
    path: &NurbsCurve,
) -> Result<SolidId, crate::OperationsError> {
    let path = sweep_path(path)?;
    remus_topology::transaction::run_transacted(topo, |topo| sweep_impl(topo, profile, &path))
}

fn sweep_impl(
    topo: &mut Topology,
    profile: FaceId,
    path: &NurbsCurve,
) -> Result<SolidId, crate::OperationsError> {
    let tol = Tolerance::new();

    if path.control_points().len() < 2 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "sweep path must have at least 2 control points".into(),
        });
    }

    // A straight perpendicular sweep is a prism — build it exactly via extrude.
    if let Some(solid) = try_straight_extrude(topo, profile, path)? {
        return Ok(solid);
    }

    let face_data = topo.face(profile)?;
    let input_wire_id = face_data.outer_wire();
    let inner_wire_ids: Vec<remus_topology::wire::WireId> = face_data.inner_wires().to_vec();

    let start_end_coincide = tol.approx_eq(
        (path.evaluate(native_parameter(path, 1.0)) - path.evaluate(native_parameter(path, 0.0)))
            .length_squared(),
        0.0,
    );
    let is_closed = if start_end_coincide {
        // Distinguish closed loop (midpoint differs from start) from degenerate
        // (all control points coincident, truly zero arc length).
        let mid = path.evaluate(native_parameter(path, 0.5));
        let mid_dist_sq = (mid - path.evaluate(native_parameter(path, 0.0))).length_squared();
        if tol.approx_eq(mid_dist_sq, 0.0) {
            return Err(crate::OperationsError::InvalidInput {
                reason: "sweep path has zero length (start and end coincide)".into(),
            });
        }
        true
    } else {
        false
    };

    let input_wire = topo.wire(input_wire_id)?;
    let original_oriented: Vec<_> = input_wire.edges().to_vec();

    if original_oriented.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "sweep profile has no edges".into(),
        });
    }

    // Split closed edges (e.g. full circles) into multiple line segments
    // so that the sweep can create proper side faces.
    let input_oriented = crate::extrude::maybe_split_closed_wire(
        topo,
        &original_oriented,
        tol.linear,
        crate::extrude::DEFAULT_DEFLECTION,
    )?;
    let n = input_oriented.len();

    let mut input_verts: Vec<VertexId> = Vec::with_capacity(n);
    for oe in &input_oriented {
        let edge = topo.edge(oe.edge())?;
        let vid = oe.oriented_start(edge);
        input_verts.push(vid);
    }

    let mut input_positions: Vec<Point3> = input_verts
        .iter()
        .map(|&vid| topo.vertex(vid).map(remus_topology::vertex::Vertex::point))
        .collect::<Result<_, _>>()?;

    // Up-hint for the rotation-minimizing frame: the section boundary's own
    // normal (Newell), which works for planar and non-planar profiles alike —
    // a profile's stored surface is no longer required to be a plane.
    let mut input_normal = crate::winding::newell_normal(&input_positions)
        .normalize()
        .unwrap_or(Vec3::new(0.0, 0.0, 1.0));

    // Ensure CCW winding relative to the path direction at t=0.
    // CW-wound profiles (e.g. from brepjs) make `edge_dir.cross(path_dir)` point
    // inward instead of outward, producing inside-out side faces.
    let path_tangent_0 = path.tangent(native_parameter(path, 0.0))?;
    if crate::winding::ensure_ccw_positions(&mut input_positions, path_tangent_0) {
        // Positions were reversed → boundary normal flips with them.
        input_normal = -input_normal;
    }

    let centroid = crate::winding::polygon_centroid(&input_positions);

    let num_segments = (path.control_points().len() * 2).max(4);

    // Seed the first frame's up-vector from the profile normal, projected
    // perpendicular to the path tangent at t=0.
    let up_hint = orthogonalize(input_normal, path_tangent_0);

    let frames = compute_frames(path, num_segments, up_hint, is_closed)?;

    // The first frame's basis vectors define the local coordinate system
    // in which profile vertex offsets are expressed.
    // Map the profile's 2D shape onto the path's perpendicular plane using the
    // profile's own basis, so a profile whose plane is not perpendicular to the
    // path is still swept perpendicular (rather than collapsing to a ribbon).
    let (initial_right, initial_up, initial_tangent) = profile_basis(input_normal);

    // ring_verts[k][i] = vertex at path sample k, profile vertex i.
    // For closed paths, frames has num_segments entries; we append a copy
    // of the first ring so indexing ring_verts[num_segments] works unchanged.
    let mut ring_verts: Vec<Vec<VertexId>> = Vec::with_capacity(num_segments + 1);

    for frame in &frames {
        let ring: Vec<VertexId> = input_positions
            .iter()
            .map(|&pos| {
                let transformed = transform_point(
                    pos,
                    centroid,
                    initial_right,
                    initial_up,
                    initial_tangent,
                    frame,
                );
                topo.add_vertex(Vertex::new(transformed, tol.linear))
            })
            .collect();
        ring_verts.push(ring);
    }

    // For closed paths, alias the first ring as the "last" so that
    // ring_verts[num_segments] == ring_verts[0] by vertex ID.
    if is_closed {
        ring_verts.push(ring_verts[0].clone());
    }

    // ring_edges[k][i] = edge from ring_verts[k][i] to ring_verts[k][(i+1)%n].
    let real_ring_count = if is_closed {
        num_segments
    } else {
        num_segments + 1
    };
    let mut ring_edges: Vec<Vec<remus_topology::edge::EdgeId>> =
        Vec::with_capacity(num_segments + 1);
    for ring in &ring_verts[..real_ring_count] {
        let edges: Vec<_> = (0..n)
            .map(|i| {
                let next = (i + 1) % n;
                topo.add_edge(Edge::new(ring[i], ring[next], EdgeCurve::Line))
            })
            .collect();
        ring_edges.push(edges);
    }
    // For closed paths, alias the first ring's edges as the last ring's edges.
    if is_closed {
        ring_edges.push(ring_edges[0].clone());
    }

    // path_edges[seg][i] = edge from ring_verts[seg][i] to ring_verts[seg+1][i].
    let mut path_edges: Vec<Vec<remus_topology::edge::EdgeId>> = Vec::with_capacity(num_segments);
    for seg in 0..num_segments {
        let edges: Vec<_> = (0..n)
            .map(|i| {
                topo.add_edge(Edge::new(
                    ring_verts[seg][i],
                    ring_verts[seg + 1][i],
                    EdgeCurve::Line,
                ))
            })
            .collect();
        path_edges.push(edges);
    }

    let mut inner_swept: Vec<SweptWireData> = Vec::new();
    for &iw_id in &inner_wire_ids {
        inner_swept.push(sweep_wire_through_frames(
            topo,
            iw_id,
            centroid,
            initial_right,
            initial_up,
            initial_tangent,
            &frames,
            None,
            num_segments,
            is_closed,
        )?);
    }

    let mut all_faces = Vec::with_capacity(num_segments * n + if is_closed { 0 } else { 2 });

    // Start cap (open paths only — closed paths have no caps).
    if !is_closed {
        let start_inner_wires = build_inner_cap_wires(topo, &inner_swept, 0, true)?;
        let start_verts = crate::cap::ring_point_positions(topo, &ring_verts[0])?;
        let outward = crate::cap::outward_normal(&start_verts, -frames[0].tangent)?;
        all_faces.push(crate::cap::build_cap_face(
            topo,
            &ring_edges[0],
            start_inner_wires,
            &start_verts,
            outward,
            true,
        )?);
    }

    // Side faces: one quad per profile-edge × path-segment.
    // Winding: ring_edge[seg][i](fwd) → path_edge[seg][next_i](fwd) →
    //          ring_edge[seg+1][i](rev) → path_edge[seg][i](rev).
    for seg in 0..num_segments {
        for i in 0..n {
            let next_i = (i + 1) % n;

            let p0 = topo.vertex(ring_verts[seg][i])?.point();
            let p1 = topo.vertex(ring_verts[seg][next_i])?.point();
            let p_next = topo.vertex(ring_verts[seg + 1][i])?.point();
            let p1_next = topo.vertex(ring_verts[seg + 1][next_i])?.point();
            let edge_dir = p1 - p0;
            let path_dir = p_next - p0;
            let side_normal = edge_dir
                .cross(path_dir)
                .normalize()
                .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
            let surface = if (p1_next - p0).dot(side_normal).abs() <= tol.linear * 100.0 {
                FaceSurface::Plane {
                    normal: side_normal,
                    d: dot_normal_point(side_normal, p0),
                }
            } else {
                FaceSurface::Nurbs(crate::cap::bilinear_cap_patch(&[p0, p_next, p1_next, p1])?)
            };

            let side_wire = Wire::new(
                vec![
                    OrientedEdge::new(ring_edges[seg][i], true),
                    OrientedEdge::new(path_edges[seg][next_i], true),
                    OrientedEdge::new(ring_edges[seg + 1][i], false),
                    OrientedEdge::new(path_edges[seg][i], false),
                ],
                true,
            )
            .map_err(crate::OperationsError::Topology)?;

            let side_wire_id = topo.add_wire(side_wire);
            let side_face = topo.add_face(Face::new(side_wire_id, vec![], surface));
            all_faces.push(side_face);
        }
    }

    for iwd in &inner_swept {
        let inner_faces = build_inner_side_faces(topo, iwd, num_segments)?;
        all_faces.extend(inner_faces);
    }

    // End cap (open paths only).
    if !is_closed {
        let end_inner_wires = build_inner_cap_wires(topo, &inner_swept, num_segments, false)?;
        let end_verts = crate::cap::ring_point_positions(topo, &ring_verts[num_segments])?;
        let outward = crate::cap::outward_normal(&end_verts, frames[num_segments].tangent)?;
        all_faces.push(crate::cap::build_cap_face(
            topo,
            &ring_edges[num_segments],
            end_inner_wires,
            &end_verts,
            outward,
            false,
        )?);
    }

    let shell = Shell::new(all_faces).map_err(crate::OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    let solid = topo.add_solid(Solid::new(shell_id, vec![]));

    Ok(solid)
}

/// Sweep a closed planar wire body along a path curve to produce a solid.
///
/// This is the body-class entry point for wire profiles. It snapshots the
/// profile into a private planar face so the resulting operation cannot alias
/// or mutate the caller's first-class wire root. Open and non-planar wire
/// profiles remain explicitly unqualified.
///
/// # Errors
///
/// Returns a typed unsupported error for an open or non-planar profile, a
/// body-validation error for an invalid wire, or any error from [`sweep`]. All
/// topology mutations roll back on failure.
pub fn sweep_wire(
    topo: &mut Topology,
    profile: WireId,
    path: &NurbsCurve,
) -> Result<SolidId, crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let actual = topo.body_class_of(BodyId::Wire(profile))?;
        if actual != BodyClass::Wire {
            return Err(crate::OperationsError::BodyClassOperationUnsupported {
                operation: "sweep wire profile",
                actual: actual.as_str(),
            });
        }
        if !topo.wire(profile)?.is_closed() {
            return Err(crate::OperationsError::Unsupported {
                operation: "sweep_wire",
                reason: "open wire profiles require sheet-result sweep assembly".into(),
            });
        }
        match remus_topology::builder::wire_plane(topo, profile) {
            Ok(_) => {}
            Err(remus_topology::TopologyError::NotPlanar) => {
                return Err(crate::OperationsError::Unsupported {
                    operation: "sweep_wire",
                    reason: "non-planar wire profiles require an explicit section surface".into(),
                });
            }
            Err(error) => return Err(error.into()),
        }

        let report = remus_check::validate::validate_wire_body(
            topo,
            profile,
            &remus_check::validate::ValidateOptions::default(),
        )?;
        if report.error_count() != 0 {
            return Err(crate::OperationsError::BodyValidationFailed {
                body_class: BodyClass::Wire.as_str(),
                error_count: report.error_count(),
            });
        }

        let copied = crate::copy::copy_wire(topo, profile)?;
        let face = remus_topology::builder::make_planar_face_from_wire(topo, copied)?;
        let solid = sweep(topo, face, path)?;
        let result_report = remus_check::validate::validate_solid(
            topo,
            solid,
            &remus_check::validate::ValidateOptions::default(),
        )?;
        if !result_report.is_valid() {
            return Err(crate::OperationsError::BodyValidationFailed {
                body_class: BodyClass::Solid.as_str(),
                error_count: result_report.error_count(),
            });
        }
        Ok(solid)
    })
}

/// Sweep a face along a path with smooth NURBS side surfaces.
///
/// Like [`sweep`], but produces a single NURBS surface per edge strip
/// instead of `N` flat quads. The side surfaces interpolate through all
/// ring positions using tensor-product surface fitting, giving smooth
/// geometry that tessellates to arbitrary quality.
///
/// This produces `n + 2` faces (n NURBS sides + 2 caps) instead of
/// `num_segments × n + 2` flat faces, making the topology significantly
/// more compact while improving geometric quality.
///
/// The profile surface may be planar or curved — only its boundary is used; the
/// end caps are filled from that boundary (planar ring → `Plane`, non-planar
/// 4-edge ring → bilinear patch).
///
/// # Errors
///
/// Returns an error if the path has fewer than 2 control points, surface
/// fitting fails, or a non-planar section hole is not a disjoint rectangular
/// iso-parametric loop on a four-sided bilinear cap.
#[allow(clippy::too_many_lines)]
pub fn sweep_smooth(
    topo: &mut Topology,
    profile: FaceId,
    path: &NurbsCurve,
) -> Result<SolidId, crate::OperationsError> {
    let path = sweep_path(path)?;
    remus_topology::transaction::run_transacted(topo, |topo| {
        sweep_smooth_impl(topo, profile, &path)
    })
}

fn sweep_smooth_impl(
    topo: &mut Topology,
    profile: FaceId,
    path: &NurbsCurve,
) -> Result<SolidId, crate::OperationsError> {
    let tol = Tolerance::new();

    if path.control_points().len() < 2 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "sweep path must have at least 2 control points".into(),
        });
    }

    let face_data = topo.face(profile)?;
    let input_wire_id = face_data.outer_wire();
    let inner_wire_ids_smooth: Vec<remus_topology::wire::WireId> = face_data.inner_wires().to_vec();

    // Detect closed vs degenerate paths.
    let start_end_coincide_smooth = tol.approx_eq(
        (path.evaluate(native_parameter(path, 1.0)) - path.evaluate(native_parameter(path, 0.0)))
            .length_squared(),
        0.0,
    );
    let is_closed = if start_end_coincide_smooth {
        let mid = path.evaluate(native_parameter(path, 0.5));
        let mid_dist_sq = (mid - path.evaluate(native_parameter(path, 0.0))).length_squared();
        if tol.approx_eq(mid_dist_sq, 0.0) {
            return Err(crate::OperationsError::InvalidInput {
                reason: "sweep path has zero length".into(),
            });
        }
        true
    } else {
        false
    };

    let input_wire = topo.wire(input_wire_id)?;
    let original_oriented: Vec<_> = input_wire.edges().to_vec();

    if original_oriented.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "sweep profile has no edges".into(),
        });
    }

    let input_oriented = crate::extrude::maybe_split_closed_wire(
        topo,
        &original_oriented,
        tol.linear,
        crate::extrude::DEFAULT_DEFLECTION,
    )?;
    let n = input_oriented.len();

    let mut input_verts: Vec<VertexId> = Vec::with_capacity(n);
    for oe in &input_oriented {
        let edge = topo.edge(oe.edge())?;
        let vid = oe.oriented_start(edge);
        input_verts.push(vid);
    }

    let mut input_positions: Vec<Point3> = input_verts
        .iter()
        .map(|&vid| topo.vertex(vid).map(remus_topology::vertex::Vertex::point))
        .collect::<Result<_, _>>()?;

    // Profile normal from the section boundary (planar or non-planar alike); the
    // gate that required a planar surface is gone.
    let mut input_normal = crate::winding::newell_normal(&input_positions)
        .normalize()
        .unwrap_or(Vec3::new(0.0, 0.0, 1.0));

    // Ensure CCW winding relative to path direction (same fix as sweep()).
    let path_tangent_0 = path.tangent(native_parameter(path, 0.0))?;
    if crate::winding::ensure_ccw_positions(&mut input_positions, path_tangent_0) {
        input_normal = -input_normal;
    }

    let centroid = crate::winding::polygon_centroid(&input_positions);

    let num_segments = (path.control_points().len() * 2).max(4);
    let up_hint = orthogonalize(input_normal, path_tangent_0);
    let frames = compute_frames(path, num_segments, up_hint, is_closed)?;

    // Map the profile's 2D shape onto the path's perpendicular plane using the
    // profile's own basis, so a profile whose plane is not perpendicular to the
    // path is still swept perpendicular (rather than collapsing to a ribbon).
    let (initial_right, initial_up, initial_tangent) = profile_basis(input_normal);

    // Compute all ring positions (without allocating vertices yet).
    let num_rings = frames.len();
    let ring_positions: Vec<Vec<Point3>> = frames
        .iter()
        .map(|frame| {
            input_positions
                .iter()
                .map(|&pos| {
                    transform_point(
                        pos,
                        centroid,
                        initial_right,
                        initial_up,
                        initial_tangent,
                        frame,
                    )
                })
                .collect()
        })
        .collect();

    // For closed paths, delegate to non-smooth sweep which already handles
    // closed topology properly. Smooth closed sweep (periodic NURBS surfaces)
    // is more complex and can be added later.
    if is_closed {
        return sweep(topo, profile, path);
    }

    // Create vertices for first and last rings only (for edge topology).
    let first_ring: Vec<VertexId> = ring_positions[0]
        .iter()
        .map(|&p| topo.add_vertex(Vertex::new(p, tol.linear)))
        .collect();
    let last_ring: Vec<VertexId> = ring_positions[num_rings - 1]
        .iter()
        .map(|&p| topo.add_vertex(Vertex::new(p, tol.linear)))
        .collect();

    let first_ring_edges: Vec<_> = (0..n)
        .map(|i| {
            let next = (i + 1) % n;
            topo.add_edge(Edge::new(first_ring[i], first_ring[next], EdgeCurve::Line))
        })
        .collect();
    let last_ring_edges: Vec<_> = (0..n)
        .map(|i| {
            let next = (i + 1) % n;
            topo.add_edge(Edge::new(last_ring[i], last_ring[next], EdgeCurve::Line))
        })
        .collect();

    let mut inner_swept_smooth: Vec<SweptWireData> = Vec::new();
    for &iw_id in &inner_wire_ids_smooth {
        inner_swept_smooth.push(sweep_wire_through_frames(
            topo,
            iw_id,
            centroid,
            initial_right,
            initial_up,
            initial_tangent,
            &frames,
            None,
            num_segments,
            is_closed,
        )?);
    }

    let mut all_faces = Vec::with_capacity(n + 2);

    let start_inner_wires_smooth = build_inner_cap_wires(topo, &inner_swept_smooth, 0, true)?;
    let start_outward = crate::cap::outward_normal(&ring_positions[0], -frames[0].tangent)?;
    all_faces.push(crate::cap::build_cap_face(
        topo,
        &first_ring_edges,
        start_inner_wires_smooth,
        &ring_positions[0],
        start_outward,
        true,
    )?);

    // NURBS side faces: one surface per edge index spanning all rings.
    let degree_u = (num_rings - 1).min(3);
    let degree_v = 1;

    // Rail edges, one per profile vertex (the swept-vertex path from the first
    // to the last ring), shared between the two adjacent side faces so the shell
    // is manifold.
    let rail_edges: Vec<_> = (0..n)
        .map(|i| topo.add_edge(Edge::new(first_ring[i], last_ring[i], EdgeCurve::Line)))
        .collect();

    for i in 0..n {
        let next_i = (i + 1) % n;

        // Build interpolation grid: rings × 2 (edge endpoints).
        let grid: Vec<Vec<Point3>> = (0..num_rings)
            .map(|k| vec![ring_positions[k][i], ring_positions[k][next_i]])
            .collect();

        let surface =
            interpolate_surface(&grid, degree_u, degree_v).map_err(crate::OperationsError::Math)?;

        // The surface normal ∂u×∂v = path×edge points *into* the swept body for
        // a CCW profile; reverse the face when it opposes the geometric outward
        // so the solid's faces are consistently outward. Probe everything at the
        // start ring (u=0), mid-edge (v=0.5): the edge tangent crossed with the
        // local path direction *at the edge midpoint*. If they are parallel (the
        // edge runs along the path) the cross product vanishes, so fall back to
        // the radial direction from the ring centroid.
        let mid0 = ring_positions[0][i] + (ring_positions[0][next_i] - ring_positions[0][i]) * 0.5;
        let mid1 = ring_positions[1][i] + (ring_positions[1][next_i] - ring_positions[1][i]) * 0.5;
        let edge_dir = ring_positions[0][next_i] - ring_positions[0][i];
        let mut outward = edge_dir.cross(mid1 - mid0);
        if outward.length() < tol.linear {
            outward = mid0 - crate::winding::polygon_centroid(&ring_positions[0]);
        }
        let reversed = surface
            .normal(0.0, 0.5)
            .map(|nrm| nrm.dot(outward) < 0.0)
            .unwrap_or(false);

        // A reversed face flips every edge's effective traversal, so its wire
        // must be built with reversed winding or the face traverses the ring
        // edges in the same effective sense as the caps.
        let side_wire = if reversed {
            Wire::new(
                vec![
                    OrientedEdge::new(rail_edges[i], true),
                    OrientedEdge::new(last_ring_edges[i], true),
                    OrientedEdge::new(rail_edges[next_i], false),
                    OrientedEdge::new(first_ring_edges[i], false),
                ],
                true,
            )
        } else {
            Wire::new(
                vec![
                    OrientedEdge::new(first_ring_edges[i], true),
                    OrientedEdge::new(rail_edges[next_i], true),
                    OrientedEdge::new(last_ring_edges[i], false),
                    OrientedEdge::new(rail_edges[i], false),
                ],
                true,
            )
        }
        .map_err(crate::OperationsError::Topology)?;

        let side_wire_id = topo.add_wire(side_wire);
        let mut face = Face::new(side_wire_id, vec![], FaceSurface::Nurbs(surface));
        if reversed {
            face.set_reversed(true);
        }
        all_faces.push(topo.add_face(face));
    }

    for iwd in &inner_swept_smooth {
        let inner_faces = build_inner_side_faces(topo, iwd, num_segments)?;
        all_faces.extend(inner_faces);
    }

    let end_inner_wires_smooth =
        build_inner_cap_wires(topo, &inner_swept_smooth, num_segments, false)?;
    let end_outward =
        crate::cap::outward_normal(&ring_positions[num_rings - 1], frames[num_segments].tangent)?;
    all_faces.push(crate::cap::build_cap_face(
        topo,
        &last_ring_edges,
        end_inner_wires_smooth,
        &ring_positions[num_rings - 1],
        end_outward,
        false,
    )?);

    let shell = Shell::new(all_faces).map_err(crate::OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    Ok(topo.add_solid(Solid::new(shell_id, vec![])))
}

/// Contact mode for advanced sweep operations.
///
/// Determines how the profile is oriented as it moves along the path.
#[derive(Debug, Clone, Copy, Default)]
pub enum SweepContactMode {
    /// Rotation-minimizing frames (default, twist-free).
    #[default]
    RotationMinimizing,
    /// Fixed orientation: profile does not rotate along the path.
    Fixed,
    /// Profile normal stays aligned to a given direction.
    ConstantNormal(Vec3),
}

/// Corner handling mode for sweep operations.
///
/// When a path has sharp corners (tangent discontinuities), this controls
/// how the swept solid handles the transition between path segments.
#[derive(Debug, Clone, Copy, Default)]
pub enum SweepCornerMode {
    /// Smooth interpolation through corners (default behavior).
    /// May produce self-intersections at sharp corners.
    #[default]
    Smooth,
    /// Miter joints at sharp corners.
    /// Each path segment is swept independently, and adjacent segments
    /// are joined by miter faces on the bisector plane of the two
    /// tangent directions. Produces clean geometry at sharp turns.
    Miter,
    /// Rounded joints at sharp corners.
    ///
    /// Each kink in the path is replaced by a circular arc of `radius` that is
    /// tangent to both adjacent path directions, and the profile is carried
    /// around that arc. A circular profile of radius `r` swept this way over a
    /// turn of angle `θ` produces exactly a torus sector: major radius
    /// `radius`, minor radius `r`, angle `θ`.
    ///
    /// The arc eats `radius · tan(θ/2)` of path on each side of the kink, so
    /// the adjacent path runs must be at least that long — and straight over
    /// that length. `radius` must also exceed the profile's reach toward the
    /// inside of the turn, or the swept solid would fold through its own
    /// rotation axis. Sweeping reports each of these as an error rather than
    /// falling back to another corner mode.
    Round {
        /// Radius of the corner arc, in model units. Must be positive.
        radius: f64,
    },
}

/// Options for advanced sweep operations.
#[derive(Default)]
pub struct SweepOptions {
    /// Contact mode for profile orientation.
    pub contact_mode: SweepContactMode,
    /// Corner handling mode for path kinks.
    pub corner_mode: SweepCornerMode,
    /// Scale function: maps path parameter `t ∈ [0, 1]` to a scale factor.
    /// `None` means uniform scale (1.0 everywhere).
    /// The function is sampled at section rings; a nonlinear law between
    /// rings has no continuous approximation-error certificate. Straight-path
    /// polygonal tapers are qualified on +Z paths with XY profiles and fixed
    /// contact for linear laws, or piecewise-linear laws whose breakpoints
    /// coincide with section rings. All outer and inner boundaries scale
    /// about the same profile centroid. General initial roll and profile
    /// placement remain unqualified.
    pub scale_law: Option<Box<dyn Fn(f64) -> f64 + Send + Sync>>,
    /// Number of path segments (0 = auto from control point count).
    pub segments: usize,
    /// Auxiliary spine (guide curve). When set, the profile is oriented so its
    /// up-vector points toward this curve at each path parameter — a guided
    /// (two-rail) sweep — overriding `contact_mode`. Sampled at the same
    /// normalized progress as the main path, which must have exactly the same
    /// native parameter domain before internal chart normalization.
    pub aux_spine: Option<NurbsCurve>,
}

impl std::fmt::Debug for SweepOptions {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SweepOptions")
            .field("contact_mode", &self.contact_mode)
            .field("corner_mode", &self.corner_mode)
            .field(
                "scale_law",
                &self.scale_law.as_ref().map(|_| "fn(f64)->f64"),
            )
            .field("segments", &self.segments)
            .field("aux_spine", &self.aux_spine.as_ref().map(|_| "NurbsCurve"))
            .finish()
    }
}

/// Refuse a scale law that returned a non-finite or non-positive scale: a NaN
/// read as "no scaling" and an infinite one put the profile at infinity.
fn validate_scales(scales: &[f64]) -> Result<(), crate::OperationsError> {
    match scales.iter().find(|s| !s.is_finite() || **s <= 0.0) {
        Some(scale) => Err(crate::OperationsError::InvalidInput {
            reason: format!("sweep scale law must return finite positive scales, got {scale}"),
        }),
        None => Ok(()),
    }
}

/// Sweep a face along a path with advanced options.
///
/// Supports scaling laws (tapered sweep) and multiple contact modes. Scale laws
/// receive normalized progress in `[0, 1]`, independent of the native path
/// domain. Auxiliary guides must have exactly the same original native domain.
///
/// # Errors
///
/// Returns errors for invalid input (see [`sweep`]).
pub fn sweep_with_options(
    topo: &mut Topology,
    profile: FaceId,
    path: &NurbsCurve,
    options: &SweepOptions,
) -> Result<SolidId, crate::OperationsError> {
    // Every branch below, including the corner and closed-path builders that
    // never evaluate the law, refuses a law that is non-finite or non-positive
    // at the probe parameters k/64, before the profile is touched. The probe
    // is a consistent refusal, not a certificate (no sampling certifies a
    // closure): the scales a branch actually builds with are checked again,
    // inside the transaction, and a branch that never evaluates the law
    // cannot build with a non-finite scale.
    if let Some(law) = options.scale_law.as_ref() {
        #[allow(clippy::cast_precision_loss)]
        let sampled: Vec<f64> = (0..=SCALE_LAW_PROBES)
            .map(|k| law(k as f64 / SCALE_LAW_PROBES as f64))
            .collect();
        validate_scales(&sampled)?;
    }
    if let Some(aux) = options.aux_spine.as_ref() {
        check_guide_domain(path, aux)?;
    }
    let path = sweep_path(path)?;
    let aux = options.aux_spine.as_ref().map(sweep_path).transpose()?;
    remus_topology::transaction::run_transacted(topo, |topo| {
        sweep_with_options_impl(topo, profile, &path, options, aux.as_deref())
    })
}

/// Parameters at which [`sweep_with_options`] checks a scale law up front.
const SCALE_LAW_PROBES: usize = 64;

#[allow(clippy::too_many_lines)]
fn sweep_with_options_impl(
    topo: &mut Topology,
    profile: FaceId,
    path: &NurbsCurve,
    options: &SweepOptions,
    aux_spine: Option<&NurbsCurve>,
) -> Result<SolidId, crate::OperationsError> {
    let tol = Tolerance::new();

    if path.control_points().len() < 2 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "sweep path must have at least 2 control points".into(),
        });
    }

    // Dispatch to the corner-aware builders, but only if the path actually has
    // kinks. A kink-free path has no corner to treat, and entering the corner
    // builder just to fall back to the smooth sweep would drop the caller's
    // scale_law (Box<dyn Fn> is not Clone).
    if !matches!(options.corner_mode, SweepCornerMode::Smooth) && !detect_kinks(path)?.is_empty() {
        match options.corner_mode {
            SweepCornerMode::Miter => return sweep_miter(topo, profile, path, options),
            SweepCornerMode::Round { radius } => {
                return sweep_round(topo, profile, path, options, radius);
            }
            SweepCornerMode::Smooth => unreachable!("guarded above"),
        }
    }

    // Detect closed paths — delegate to basic sweep for now since advanced
    // options (scale laws, contact modes) with closed paths needs more work.
    let start_end_coincide_opts = tol.approx_eq(
        (path.evaluate(native_parameter(path, 1.0)) - path.evaluate(native_parameter(path, 0.0)))
            .length_squared(),
        0.0,
    );
    if start_end_coincide_opts {
        let mid = path.evaluate(native_parameter(path, 0.5));
        let mid_dist_sq = (mid - path.evaluate(native_parameter(path, 0.0))).length_squared();
        if tol.approx_eq(mid_dist_sq, 0.0) {
            return Err(crate::OperationsError::InvalidInput {
                reason: "sweep path has zero length (start and end coincide)".into(),
            });
        }
        return sweep(topo, profile, path);
    }

    // A straight perpendicular sweep is a prism — build it exactly via extrude.
    // Only when no scale law or guide spine applies, since either makes the
    // result non-prismatic.
    if options.scale_law.is_none()
        && aux_spine.is_none()
        && let Some(solid) = try_straight_extrude(topo, profile, path)?
    {
        return Ok(solid);
    }

    let path_tangent_0 = path.tangent(native_parameter(path, 0.0))?;
    let SweptProfile {
        positions: input_positions,
        inner_wire_ids: inner_wire_ids_opts,
        normal: input_normal,
        centroid,
    } = prepare_profile(topo, profile, path_tangent_0)?;

    let num_segments = if options.segments > 0 {
        options.segments
    } else {
        (path.control_points().len() * 2).max(4)
    };

    // Compute frames based on contact mode (open paths only at this point).
    let parameters = sample_parameters(path, num_segments, false)?;
    let frames: Vec<Frame> = if let Some(aux) = aux_spine {
        let aux_parameters = sample_parameters(aux, num_segments, false)?;
        // Guided (two-rail) sweep: orient the profile so its up-vector points
        // toward the auxiliary spine at each path parameter. The tangent still
        // follows the main path, so this overrides `contact_mode`.
        let mut out = Vec::with_capacity(num_segments + 1);
        let mut prev_up: Option<Vec3> = None;
        for (&u, aux_u) in parameters.iter().zip(aux_parameters) {
            let origin = path.evaluate(u);
            let tangent = path.tangent(u).unwrap_or(path_tangent_0);
            let guide_dir = aux.evaluate(aux_u) - origin;
            // Where the guide momentarily coincides with the spine the up-vector
            // is undefined; carry the previous frame's up (re-orthogonalized) so
            // orientation stays continuous instead of snapping to a world axis.
            let up = if guide_dir.length() < 1e-9 {
                let seed = prev_up.unwrap_or_else(|| pick_reference_axis(tangent));
                orthogonalize(seed, tangent)
            } else {
                orthogonalize(guide_dir, tangent)
            };
            prev_up = Some(up);
            out.push(Frame {
                origin,
                tangent,
                up,
                right: tangent.cross(up),
            });
        }
        out
    } else {
        match options.contact_mode {
            SweepContactMode::RotationMinimizing => {
                let up_hint = orthogonalize(input_normal, path_tangent_0);
                compute_frames(path, num_segments, up_hint, false)?
            }
            SweepContactMode::Fixed => {
                // Fixed: use the same orientation at every point
                let tangent0 = path_tangent_0;
                let up = orthogonalize(input_normal, tangent0);
                let right = tangent0.cross(up);

                parameters
                    .iter()
                    .map(|&u| Frame {
                        origin: path.evaluate(u),
                        tangent: path.tangent(u).unwrap_or(tangent0),
                        up,
                        right,
                    })
                    .collect()
            }
            SweepContactMode::ConstantNormal(normal_dir) => {
                // Constant normal: up vector stays aligned to normal_dir
                parameters
                    .iter()
                    .map(|&u| {
                        let tangent = path.tangent(u).unwrap_or(Vec3::new(0.0, 0.0, 1.0));
                        let up = orthogonalize(normal_dir, tangent);
                        let right = tangent.cross(up);
                        Frame {
                            origin: path.evaluate(u),
                            tangent,
                            up,
                            right,
                        }
                    })
                    .collect()
            }
        }
    };

    validate_frames(&frames)?;
    let scales: Vec<f64> = (0..=num_segments)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let t = k as f64 / num_segments as f64;
            options.scale_law.as_ref().map_or(1.0, |law| law(t))
        })
        .collect();
    validate_scales(&scales)?;

    assemble_swept_solid(
        topo,
        &input_positions,
        &inner_wire_ids_opts,
        centroid,
        input_normal,
        &frames,
        &scales,
    )
}

/// A profile boundary prepared for sweeping: the outer wire sampled as a
/// polygon, its inner wires, and the centroid / normal derived from it.
struct SweptProfile {
    positions: Vec<Point3>,
    inner_wire_ids: Vec<remus_topology::wire::WireId>,
    normal: Vec3,
    centroid: Point3,
}

/// Read `profile`'s boundary and orient it for a sweep that starts along
/// `path_tangent_0`.
///
/// Closed (single-edge) boundary curves are split into a polygon first, so the
/// caller always gets one position per swept ring corner.
fn prepare_profile(
    topo: &mut Topology,
    profile: FaceId,
    path_tangent_0: Vec3,
) -> Result<SweptProfile, crate::OperationsError> {
    let tol = Tolerance::new();

    let face_data = topo.face(profile)?;
    let input_wire_id = face_data.outer_wire();
    let inner_wire_ids: Vec<remus_topology::wire::WireId> = face_data.inner_wires().to_vec();

    let input_wire = topo.wire(input_wire_id)?;
    let original_oriented: Vec<_> = input_wire.edges().to_vec();
    if original_oriented.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "sweep profile has no edges".into(),
        });
    }

    let input_oriented = crate::extrude::maybe_split_closed_wire(
        topo,
        &original_oriented,
        tol.linear,
        crate::extrude::DEFAULT_DEFLECTION,
    )?;

    let mut positions: Vec<Point3> = Vec::with_capacity(input_oriented.len());
    for oe in &input_oriented {
        let edge = topo.edge(oe.edge())?;
        let vid = oe.oriented_start(edge);
        positions.push(topo.vertex(vid)?.point());
    }

    // Profile normal from the section boundary (planar or non-planar alike); the
    // gate that required a planar surface is gone.
    let mut normal = crate::winding::newell_normal(&positions)
        .normalize()
        .unwrap_or(Vec3::new(0.0, 0.0, 1.0));

    // Ensure CCW winding relative to path direction (same fix as sweep()).
    if crate::winding::ensure_ccw_positions(&mut positions, path_tangent_0) {
        normal = -normal;
    }

    let centroid = crate::winding::polygon_centroid(&positions);

    Ok(SweptProfile {
        positions,
        inner_wire_ids,
        normal,
        centroid,
    })
}

/// Build the swept solid from a prepared profile and an explicit frame
/// sequence.
///
/// `frames` carries one frame per ring, so `frames.len() - 1` segments are
/// built; `scales` is the per-ring scale factor and must be the same length.
/// Splitting this out lets every frame-generating strategy (rotation-minimizing
/// sweep, guided sweep, rounded corners) share one assembly, so caps, inner
/// wires and side-face orientation cannot drift apart between them.
fn assemble_swept_solid(
    topo: &mut Topology,
    input_positions: &[Point3],
    inner_wire_ids: &[remus_topology::wire::WireId],
    centroid: Point3,
    input_normal: Vec3,
    frames: &[Frame],
    scales: &[f64],
) -> Result<SolidId, crate::OperationsError> {
    let tol = Tolerance::new();
    let n = input_positions.len();
    debug_assert_eq!(frames.len(), scales.len());
    if frames.len() < 2 || n < 3 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "sweep needs at least two frames and a three-point profile".into(),
        });
    }
    let num_segments = frames.len() - 1;

    // Map the profile's 2D shape onto the path's perpendicular plane using the
    // profile's own basis, so a profile whose plane is not perpendicular to the
    // path is still swept perpendicular (rather than collapsing to a ribbon).
    let (initial_right, initial_up, initial_tangent) = profile_basis(input_normal);

    let mut ring_verts: Vec<Vec<VertexId>> = Vec::with_capacity(num_segments + 1);

    for (frame, &scale) in frames.iter().zip(scales) {
        let ring: Vec<VertexId> = input_positions
            .iter()
            .map(|&pos| {
                let transformed = transform_point(
                    pos,
                    centroid,
                    initial_right,
                    initial_up,
                    initial_tangent,
                    frame,
                );
                topo.add_vertex(Vertex::new(
                    scale_about_frame(transformed, frame, scale),
                    tol.linear,
                ))
            })
            .collect();
        ring_verts.push(ring);
    }

    let mut ring_edges: Vec<Vec<remus_topology::edge::EdgeId>> =
        Vec::with_capacity(num_segments + 1);
    for ring in &ring_verts {
        let edges: Vec<_> = (0..n)
            .map(|i| {
                let next = (i + 1) % n;
                topo.add_edge(Edge::new(ring[i], ring[next], EdgeCurve::Line))
            })
            .collect();
        ring_edges.push(edges);
    }

    let mut path_edges: Vec<Vec<remus_topology::edge::EdgeId>> = Vec::with_capacity(num_segments);
    for seg in 0..num_segments {
        let edges: Vec<_> = (0..n)
            .map(|i| {
                topo.add_edge(Edge::new(
                    ring_verts[seg][i],
                    ring_verts[seg + 1][i],
                    EdgeCurve::Line,
                ))
            })
            .collect();
        path_edges.push(edges);
    }

    // Closed paths are delegated to sweep() earlier, so is_closed is always false here.
    let mut inner_swept: Vec<SweptWireData> = Vec::new();
    for &iw_id in inner_wire_ids {
        inner_swept.push(sweep_wire_through_frames(
            topo,
            iw_id,
            centroid,
            initial_right,
            initial_up,
            initial_tangent,
            frames,
            Some(scales),
            num_segments,
            false,
        )?);
    }

    let mut all_faces = Vec::with_capacity(num_segments * n + 2);

    let start_inner_wires = build_inner_cap_wires(topo, &inner_swept, 0, true)?;
    let start_verts = crate::cap::ring_point_positions(topo, &ring_verts[0])?;
    let start_outward = crate::cap::outward_normal(&start_verts, -frames[0].tangent)?;
    all_faces.push(crate::cap::build_cap_face(
        topo,
        &ring_edges[0],
        start_inner_wires,
        &start_verts,
        start_outward,
        true,
    )?);

    for seg in 0..num_segments {
        for i in 0..n {
            let next_i = (i + 1) % n;
            let p0 = topo.vertex(ring_verts[seg][i])?.point();
            let p1 = topo.vertex(ring_verts[seg][next_i])?.point();
            let p_next = topo.vertex(ring_verts[seg + 1][i])?.point();
            let edge_dir = p1 - p0;
            let path_dir = p_next - p0;
            let side_normal = edge_dir
                .cross(path_dir)
                .normalize()
                .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
            let side_d = dot_normal_point(side_normal, p0);

            let side_wire = Wire::new(
                vec![
                    OrientedEdge::new(ring_edges[seg][i], true),
                    OrientedEdge::new(path_edges[seg][next_i], true),
                    OrientedEdge::new(ring_edges[seg + 1][i], false),
                    OrientedEdge::new(path_edges[seg][i], false),
                ],
                true,
            )
            .map_err(crate::OperationsError::Topology)?;

            let side_wire_id = topo.add_wire(side_wire);
            let side_face = topo.add_face(Face::new(
                side_wire_id,
                vec![],
                FaceSurface::Plane {
                    normal: side_normal,
                    d: side_d,
                },
            ));
            all_faces.push(side_face);
        }
    }

    for iwd in &inner_swept {
        let inner_faces = build_inner_side_faces(topo, iwd, num_segments)?;
        all_faces.extend(inner_faces);
    }

    let end_inner_wires = build_inner_cap_wires(topo, &inner_swept, num_segments, false)?;
    let end_verts = crate::cap::ring_point_positions(topo, &ring_verts[num_segments])?;
    let end_outward = crate::cap::outward_normal(&end_verts, frames[num_segments].tangent)?;
    all_faces.push(crate::cap::build_cap_face(
        topo,
        &ring_edges[num_segments],
        end_inner_wires,
        &end_verts,
        end_outward,
        false,
    )?);

    let shell = Shell::new(all_faces).map_err(crate::OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    Ok(topo.add_solid(Solid::new(shell_id, vec![])))
}

/// Refuse a chart that cannot distinguish near-knot side probes. Moving to a
/// distant representable neighbour could compare curvature away from the join
/// and manufacture a kink, so there is deliberately no next_up/down fallback.
fn unresolved_corner_chart(reason: &str) -> crate::OperationsError {
    crate::OperationsError::Unsupported {
        operation: "sweep",
        reason: format!("native knot chart cannot resolve {reason}"),
    }
}

fn corner_tangents(path: &NurbsCurve, u: f64) -> Result<(Vec3, Vec3), crate::OperationsError> {
    let knots = path.knots();
    let first = knots.partition_point(|&k| k < u);
    let after = knots.partition_point(|&k| k <= u);
    if after - first == path.degree() {
        // At multiplicity degree the knot is interpolatory: its shared control
        // point is first-1. One-sided endpoint derivatives are positive scalar
        // multiples of its adjacent control-point differences (also rational:
        // positive weights affect magnitude, not direction). Use these exact
        // endpoint directions, never curvature sampled a distant ULP away.
        let points = path.control_points();
        let Some(left) = first.checked_sub(2).and_then(|i| points.get(i)) else {
            return Err(unresolved_corner_chart("interpolatory corner tangents"));
        };
        let Some(join) = points.get(first - 1) else {
            return Err(unresolved_corner_chart("interpolatory corner tangents"));
        };
        let Some(right) = points.get(first) else {
            return Err(unresolved_corner_chart("interpolatory corner tangents"));
        };
        if let (Ok(incoming), Ok(outgoing)) =
            ((*join - *left).normalize(), (*right - *join).normalize())
        {
            return Ok((incoming, outgoing));
        }
        // A zero endpoint derivative does not define a direction. Keep the
        // existing near-side fallback only when that chart resolves it closely.
    }
    let Some(&previous) = first.checked_sub(1).and_then(|i| knots.get(i)) else {
        return Err(unresolved_corner_chart("corner tangent probes"));
    };
    let Some(&next) = knots.get(after) else {
        return Err(unresolved_corner_chart("corner tangent probes"));
    };
    // This is a dimensionless parameter-probe fraction, not a geometry
    // tolerance. Keep the probe close in BOTH adjacent knot spans, regardless
    // of chart offset/scale, and require its rounded displacement to stay close.
    let step = (u - previous).min(next - u) * 1e-8;
    let before = u - step;
    let after = u + step;
    if !step.is_finite()
        || step <= 0.0
        || !(previous < before && before < u && u < after && after < next)
        || u - before > 2.0 * step
        || after - u > 2.0 * step
    {
        return Err(unresolved_corner_chart("corner tangent probes"));
    }
    let incoming = path
        .tangent(before)
        .map_err(|_| unresolved_corner_chart("corner tangent evaluation"))?;
    let outgoing = path
        .tangent(after)
        .map_err(|_| unresolved_corner_chart("corner tangent evaluation"))?;
    Ok((incoming, outgoing))
}

/// Detect kink parameters in a NURBS path.
///
/// A kink is an internal knot where the tangent direction changes
/// discontinuously (C0 but not C1 continuity). For a degree-`p` curve,
/// this happens at knots with multiplicity >= `p`. For degree-1 (polyline)
/// paths, every internal knot is a kink where the line direction changes.
///
/// Returns the kink parameter values (not including the path endpoints).
#[allow(clippy::float_cmp)] // Knot multiplicity is exact parameter identity.
fn detect_kinks(path: &NurbsCurve) -> Result<Vec<f64>, crate::OperationsError> {
    /// Angular threshold for tangent discontinuity detection (~1 degree).
    const KINK_ANGLE_RAD: f64 = 0.0175;
    let degree = path.degree();
    let knots = path.knots();
    let (start, end) = path.domain();
    let mut kinks = Vec::new();
    let mut i = 0;
    while i < knots.len() {
        let u = knots[i];
        let mut multiplicity = 1;
        while i + multiplicity < knots.len() && knots[i + multiplicity] == u {
            multiplicity += 1;
        }
        if u > start && u < end && multiplicity >= degree {
            let (incoming, outgoing) = corner_tangents(path, u)?;
            if incoming.dot(outgoing).clamp(-1.0, 1.0).acos() > KINK_ANGLE_RAD {
                kinks.push(u);
            }
        }
        i += multiplicity;
    }
    Ok(kinks)
}

/// Sweep a face along a path with miter joints at sharp corners.
///
/// Detects kinks (tangent discontinuities) in the path, sweeps each
/// smooth segment independently, and joins them with miter faces on
/// the bisector plane between adjacent tangent directions.
///
/// # Errors
///
/// Returns an error if the profile is invalid, path has fewer than 2
/// control points, or the path has no kinks (falls back to smooth sweep).
#[allow(clippy::too_many_lines)]
fn sweep_miter(
    topo: &mut Topology,
    profile: FaceId,
    path: &NurbsCurve,
    options: &SweepOptions,
) -> Result<SolidId, crate::OperationsError> {
    use remus_math::nurbs::knot_ops::curve_split;

    let tol = Tolerance::new();

    // Detect kinks in the path. The caller (sweep_with_options) already
    // checks for empty kinks before dispatching here.
    let kinks = detect_kinks(path)?;
    debug_assert!(
        !kinks.is_empty(),
        "sweep_miter should only be called when the path has kinks"
    );

    let face_data = topo.face(profile)?;
    let mut input_normal = match face_data.surface() {
        FaceSurface::Plane { normal, .. } => *normal,
        _ => {
            return Err(crate::OperationsError::InvalidInput {
                reason: "sweep of non-planar faces is not supported".into(),
            });
        }
    };
    let input_wire_id = face_data.outer_wire();
    let inner_wire_ids: Vec<remus_topology::wire::WireId> = face_data.inner_wires().to_vec();

    let input_wire = topo.wire(input_wire_id)?;
    let original_oriented: Vec<_> = input_wire.edges().to_vec();
    if original_oriented.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "sweep profile has no edges".into(),
        });
    }
    let input_oriented = crate::extrude::maybe_split_closed_wire(
        topo,
        &original_oriented,
        tol.linear,
        crate::extrude::DEFAULT_DEFLECTION,
    )?;
    let n = input_oriented.len();

    let mut input_verts: Vec<VertexId> = Vec::with_capacity(n);
    for oe in &input_oriented {
        let edge = topo.edge(oe.edge())?;
        let vid = oe.oriented_start(edge);
        input_verts.push(vid);
    }
    let mut input_positions: Vec<Point3> = input_verts
        .iter()
        .map(|&vid| topo.vertex(vid).map(remus_topology::vertex::Vertex::point))
        .collect::<Result<_, _>>()?;

    // Ensure CCW winding relative to the path direction at domain start.
    let (domain_start, _domain_end) = path.domain();
    let path_tangent_0 = path.tangent(domain_start)?;
    if crate::winding::ensure_ccw_positions(&mut input_positions, path_tangent_0) {
        input_normal = -input_normal;
    }

    let centroid = crate::winding::polygon_centroid(&input_positions);

    // Split the path at each kink to get smooth sub-curves.
    let mut sub_paths: Vec<NurbsCurve> = Vec::with_capacity(kinks.len() + 1);
    let mut remaining = path.clone();
    let mut offset = domain_start;

    for &kink_u in &kinks {
        // The kink parameter is in the original domain. After splitting,
        // the remaining curve's domain starts at the split point.
        // curve_split takes a parameter in the current curve's domain.
        let split_u = kink_u - offset + remaining.domain().0;
        let (left, right) = curve_split(&remaining, split_u).map_err(|error| {
            if matches!(error, remus_math::MathError::ParameterOutOfRange { .. }) {
                unresolved_corner_chart("miter splitting at an interior knot")
            } else {
                error.into()
            }
        })?;
        sub_paths.push(left);
        offset = kink_u;
        remaining = right;
    }
    sub_paths.push(remaining);

    let mut all_faces: Vec<FaceId> = Vec::new();

    // Track the ring vertices at the end of each segment / start of the next
    // so we can connect them via miter faces.
    let mut prev_end_ring: Option<Vec<VertexId>> = None;
    let mut prev_end_ring_edges: Option<Vec<remus_topology::edge::EdgeId>> = None;
    // The previous segment's end frame (tangent, up), used to transport the
    // frame orientation through each kink so ring corner `i` on both sides of
    // a miter is the image of the same profile corner.
    let mut prev_end_frame: Option<(Vec3, Vec3)> = None;

    for (seg_idx, sub_path) in sub_paths.iter().enumerate() {
        let is_first = seg_idx == 0;
        let is_last = seg_idx == sub_paths.len() - 1;

        let sub_tangent_0 = sub_path.tangent(sub_path.domain().0)?;
        // For the first segment, seed the frame up from the profile normal.
        // For later segments, transport the previous end frame's up through
        // the kink by the proper rotation taking the incoming tangent to the
        // outgoing one (Rodrigues about their cross product); re-deriving up
        // from the profile normal would rotate the cross-section relative to
        // the previous segment and break the miter-ring corner
        // correspondence.
        let up_hint = match prev_end_frame {
            None => orthogonalize(input_normal, sub_tangent_0),
            Some((prev_tangent, prev_up)) => {
                let transported = match prev_tangent.cross(sub_tangent_0).normalize() {
                    Ok(axis) => {
                        let angle = prev_tangent.dot(sub_tangent_0).clamp(-1.0, 1.0).acos();
                        let (sin_a, cos_a) = angle.sin_cos();
                        prev_up * cos_a
                            + axis.cross(prev_up) * sin_a
                            + axis * (axis.dot(prev_up) * (1.0 - cos_a))
                    }
                    // Parallel tangents: no rotation at the kink.
                    Err(_) => prev_up,
                };
                orthogonalize(transported, sub_tangent_0)
            }
        };

        let num_segments = if options.segments > 0 {
            options.segments
        } else {
            (sub_path.control_points().len() * 2).max(4)
        };

        let sub_parameters = sample_parameters(sub_path, num_segments, false)?;
        let sub_frames = match options.contact_mode {
            SweepContactMode::RotationMinimizing => {
                compute_frames(sub_path, num_segments, up_hint, false)?
            }
            SweepContactMode::Fixed => {
                let up = orthogonalize(input_normal, sub_tangent_0);
                let right = sub_tangent_0.cross(up);
                sub_parameters
                    .iter()
                    .map(|&t| Frame {
                        origin: sub_path.evaluate(t),
                        tangent: sub_path.tangent(t).unwrap_or(sub_tangent_0),
                        up,
                        right,
                    })
                    .collect()
            }
            SweepContactMode::ConstantNormal(normal_dir) => sub_parameters
                .iter()
                .map(|&t| {
                    let tangent = sub_path.tangent(t).unwrap_or(Vec3::new(0.0, 0.0, 1.0));
                    let up = orthogonalize(normal_dir, tangent);
                    let right = tangent.cross(up);
                    Frame {
                        origin: sub_path.evaluate(t),
                        tangent,
                        up,
                        right,
                    }
                })
                .collect(),
        };

        validate_frames(&sub_frames)?;

        // Decompose profile offsets in the profile's own basis (as the other
        // sweep variants do), not the segment frame's basis: a segment whose
        // tangent is not parallel to the profile normal would otherwise map
        // the profile edge-on and collapse the ring to a flat ribbon.
        let (initial_right, initial_up, initial_tangent) = profile_basis(input_normal);

        // Create ring vertices for this segment.
        let mut ring_verts: Vec<Vec<VertexId>> = Vec::with_capacity(num_segments + 1);
        for frame in &sub_frames {
            let ring: Vec<VertexId> = input_positions
                .iter()
                .map(|&pos| {
                    let transformed = transform_point(
                        pos,
                        centroid,
                        initial_right,
                        initial_up,
                        initial_tangent,
                        frame,
                    );
                    topo.add_vertex(Vertex::new(transformed, tol.linear))
                })
                .collect();
            ring_verts.push(ring);
        }

        // If the previous segment ended on a miter ring, this segment starts
        // from that same ring: replace the freshly built start ring and reuse
        // the miter ring's edges so both segments' side faces share the same
        // edge entities.
        let miter_ring_edges_for_reuse: Option<Vec<remus_topology::edge::EdgeId>> =
            if let Some(prev_ring) = prev_end_ring.take() {
                ring_verts[0] = prev_ring;
                prev_end_ring_edges.take()
            } else {
                None
            };

        // If another segment follows, trim this segment at the kink: project
        // each end-ring vertex along this segment's end tangent onto the
        // bisector plane. The next segment starts from the same projected
        // ring, so the join is the true miter cross-section and needs no
        // transition faces. (A transition band from an untrimmed end ring to
        // the miter ring would fold into self-intersecting bowtie quads on
        // the sides parallel to both tangents, since the miter plane crosses
        // the end ring at the kink point.)
        if !is_last {
            let kink_u = kinks[seg_idx];
            // Use the same resolved side probes as dispatch; the bisector
            // plane's normal is the average of those tangent directions.
            let (t_before, t_after) = corner_tangents(path, kink_u)?;
            let bisector = (t_before + t_after).normalize().unwrap_or(t_before);
            let kink_point = path.evaluate(kink_u);

            let denom = bisector.dot(t_before);
            for vid in &mut ring_verts[num_segments] {
                let pos = topo.vertex(*vid)?.point();
                // Line-plane intersection along the end tangent. If the
                // tangent is parallel to the plane (a near-reversal), leave
                // the vertex untrimmed rather than collapsing it.
                if denom.abs() > tol.linear {
                    let d = bisector.dot(kink_point - pos);
                    let miter_pos = pos + t_before * (d / denom);
                    *vid = topo.add_vertex(Vertex::new(miter_pos, tol.linear));
                }
            }
        }

        // Create ring edges. If the start ring was carried over from the
        // previous segment's miter, reuse its edges.
        let mut ring_edges: Vec<Vec<remus_topology::edge::EdgeId>> =
            Vec::with_capacity(num_segments + 1);
        for (ring_idx, ring) in ring_verts.iter().enumerate() {
            if ring_idx == 0 {
                if let Some(ref reused) = miter_ring_edges_for_reuse {
                    ring_edges.push(reused.clone());
                } else {
                    let edges: Vec<_> = (0..n)
                        .map(|i| {
                            let next = (i + 1) % n;
                            topo.add_edge(Edge::new(ring[i], ring[next], EdgeCurve::Line))
                        })
                        .collect();
                    ring_edges.push(edges);
                }
            } else {
                let edges: Vec<_> = (0..n)
                    .map(|i| {
                        let next = (i + 1) % n;
                        topo.add_edge(Edge::new(ring[i], ring[next], EdgeCurve::Line))
                    })
                    .collect();
                ring_edges.push(edges);
            }
        }

        let mut path_edges: Vec<Vec<remus_topology::edge::EdgeId>> =
            Vec::with_capacity(num_segments);
        for seg in 0..num_segments {
            let edges: Vec<_> = (0..n)
                .map(|i| {
                    topo.add_edge(Edge::new(
                        ring_verts[seg][i],
                        ring_verts[seg + 1][i],
                        EdgeCurve::Line,
                    ))
                })
                .collect();
            path_edges.push(edges);
        }

        let mut inner_swept: Vec<SweptWireData> = Vec::new();
        for &iw_id in &inner_wire_ids {
            inner_swept.push(sweep_wire_through_frames(
                topo,
                iw_id,
                centroid,
                initial_right,
                initial_up,
                initial_tangent,
                &sub_frames,
                None,
                num_segments,
                false,
            )?);
        }

        // Start cap (only for the first segment).
        if is_first {
            let start_reversed_edges: Vec<OrientedEdge> = (0..n)
                .rev()
                .map(|i| OrientedEdge::new(ring_edges[0][i], false))
                .collect();
            let start_wire =
                Wire::new(start_reversed_edges, true).map_err(crate::OperationsError::Topology)?;
            let start_wire_id = topo.add_wire(start_wire);
            let start_inner_wires = build_inner_cap_wires(topo, &inner_swept, 0, true)?;

            let start_normal = -sub_frames[0].tangent;
            let start_d = dot_normal_point(start_normal, topo.vertex(ring_verts[0][0])?.point());
            all_faces.push(topo.add_face(Face::new(
                start_wire_id,
                start_inner_wires,
                FaceSurface::Plane {
                    normal: start_normal,
                    d: start_d,
                },
            )));
        }

        for seg in 0..num_segments {
            for i in 0..n {
                let next_i = (i + 1) % n;
                let p0 = topo.vertex(ring_verts[seg][i])?.point();
                let p1 = topo.vertex(ring_verts[seg][next_i])?.point();
                let p_next = topo.vertex(ring_verts[seg + 1][i])?.point();
                let edge_dir = p1 - p0;
                let path_dir = p_next - p0;
                let side_normal = edge_dir
                    .cross(path_dir)
                    .normalize()
                    .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
                let side_d = dot_normal_point(side_normal, p0);

                let side_wire = Wire::new(
                    vec![
                        OrientedEdge::new(ring_edges[seg][i], true),
                        OrientedEdge::new(path_edges[seg][next_i], true),
                        OrientedEdge::new(ring_edges[seg + 1][i], false),
                        OrientedEdge::new(path_edges[seg][i], false),
                    ],
                    true,
                )
                .map_err(crate::OperationsError::Topology)?;

                let side_wire_id = topo.add_wire(side_wire);
                all_faces.push(topo.add_face(Face::new(
                    side_wire_id,
                    vec![],
                    FaceSurface::Plane {
                        normal: side_normal,
                        d: side_d,
                    },
                )));
            }
        }

        for iwd in &inner_swept {
            let inner_faces = build_inner_side_faces(topo, iwd, num_segments)?;
            all_faces.extend(inner_faces);
        }

        // End cap (only for the last segment).
        if is_last {
            let end_edges: Vec<OrientedEdge> = (0..n)
                .map(|i| OrientedEdge::new(ring_edges[num_segments][i], true))
                .collect();
            let end_wire = Wire::new(end_edges, true).map_err(crate::OperationsError::Topology)?;
            let end_wire_id = topo.add_wire(end_wire);
            let end_inner_wires = build_inner_cap_wires(topo, &inner_swept, num_segments, false)?;

            let end_normal = sub_frames[num_segments].tangent;
            let end_d = dot_normal_point(
                end_normal,
                topo.vertex(ring_verts[num_segments][0])?.point(),
            );
            all_faces.push(topo.add_face(Face::new(
                end_wire_id,
                end_inner_wires,
                FaceSurface::Plane {
                    normal: end_normal,
                    d: end_d,
                },
            )));
        }

        // Save the end ring and frame for the next segment's miter connection.
        prev_end_ring = Some(ring_verts[num_segments].clone());
        prev_end_ring_edges = Some(ring_edges[num_segments].clone());
        prev_end_frame = Some((
            sub_frames[num_segments].tangent,
            sub_frames[num_segments].up,
        ));
    }

    let shell = Shell::new(all_faces).map_err(crate::OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    Ok(topo.add_solid(Solid::new(shell_id, vec![])))
}

/// Angular resolution of a corner arc: one ring per this many radians.
///
/// A quarter turn therefore gets 32 rings, whose chorded volume is within
/// ~0.04% of the exact torus sector.
const ROUND_ARC_STEP_RAD: f64 = std::f64::consts::PI / 64.0;

/// Minimum number of angular steps across a corner arc, however shallow.
const ROUND_ARC_MIN_STEPS: usize = 4;

/// Half-angle of a reversal beyond which a corner arc is not constructible:
/// the setback `radius · tan(θ/2)` diverges as `θ → π`.
const ROUND_MAX_TURN_RAD: f64 = std::f64::consts::PI * 0.995;

/// Geometry of one rounded corner: where the arc leaves and rejoins the path,
/// and the rotation that carries the profile between them.
struct RoundedCorner {
    /// Path parameter where the arc departs the incoming run.
    u_in: f64,
    /// Path parameter where the arc rejoins the outgoing run.
    u_out: f64,
    /// Tangent point on the incoming run (the arc's start).
    p_in: Point3,
    /// Arc centre.
    centre: Point3,
    /// Rotation axis (`t_in × t_out`, normalized).
    axis: Vec3,
    /// Incoming tangent at `p_in`.
    t_in: Vec3,
    /// Turn angle swept by the arc.
    angle: f64,
}

/// Rotate `v` about the unit `axis` by `angle` (Rodrigues).
fn rotate_about(v: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let (sin_a, cos_a) = angle.sin_cos();
    v * cos_a + axis.cross(v) * sin_a + axis * (axis.dot(v) * (1.0 - cos_a))
}

/// Find the parameter between `u_kink` and `u_far` whose point sits `dist` away
/// from the point at `u_kink`.
///
/// The distance grows monotonically away from the kink along a straight run —
/// which [`sweep_round`] verifies separately — so a bisection converges. Returns
/// `None` when the run is shorter than `dist`.
fn param_at_distance(path: &NurbsCurve, u_kink: f64, u_far: f64, dist: f64) -> Option<f64> {
    let anchor = path.evaluate(u_kink);
    if (path.evaluate(u_far) - anchor).length() <= dist {
        return None;
    }
    let (mut near, mut far) = (u_kink, u_far);
    for _ in 0..64 {
        let mid = 0.5 * (near + far);
        if (path.evaluate(mid) - anchor).length() < dist {
            near = mid;
        } else {
            far = mid;
        }
    }
    Some(0.5 * (near + far))
}

/// Check that the path run between `u_kink` and `u_end` is the straight line
/// through `anchor` with direction `dir`.
fn run_is_straight(
    path: &NurbsCurve,
    u_kink: f64,
    u_end: f64,
    anchor: Point3,
    dir: Vec3,
    tol: f64,
) -> bool {
    const SAMPLES: usize = 12;
    (0..=SAMPLES).all(|k| {
        #[allow(clippy::cast_precision_loss)]
        let u = u_kink + (u_end - u_kink) * (k as f64 / SAMPLES as f64);
        let v = path.evaluate(u) - anchor;
        (v - dir * v.dot(dir)).length() <= tol
    })
}

/// Sweep a face along a path whose kinks are rounded by circular arcs.
///
/// Each kink is replaced by an arc of `radius` tangent to both adjacent path
/// runs, and the profile is carried around it by rotating rigidly about the
/// arc's axis. For a circular profile this reproduces the exact torus sector,
/// so an L-shaped path yields two cylinders joined by a torus quadrant.
///
/// # Errors
///
/// Returns [`crate::OperationsError::InvalidInput`] for a non-positive radius
/// and [`crate::OperationsError::Unsupported`] when no such arc exists: the
/// radius eats more path than a run has, the runs adjacent to a kink are
/// curved, the path reverses on itself, or the profile reaches past the
/// rotation axis so the rounded corner would fold through itself. It never
/// falls back to another corner mode — a caller asking for `Round` either gets
/// rounded corners or an error saying why it could not have them.
#[allow(clippy::too_many_lines)]
fn sweep_round(
    topo: &mut Topology,
    profile: FaceId,
    path: &NurbsCurve,
    options: &SweepOptions,
    radius: f64,
) -> Result<SolidId, crate::OperationsError> {
    let tol = Tolerance::new();

    if !radius.is_finite() || radius <= tol.linear {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("sweep corner radius must be a positive length, got {radius}"),
        });
    }
    if options.aux_spine.is_some() {
        return Err(crate::OperationsError::Unsupported {
            operation: "sweep",
            reason: "rounded corners and a guide spine cannot be combined: the guide is sampled \
                     on the original path, which the corner arcs replace"
                .into(),
        });
    }

    let kinks = detect_kinks(path)?;
    debug_assert!(
        !kinks.is_empty(),
        "sweep_round should only be called when the path has kinks"
    );

    let (u_min, u_max) = path.domain();

    // Resolve each kink into an arc: tangent points, centre and rotation.
    let mut corners: Vec<RoundedCorner> = Vec::with_capacity(kinks.len());
    for (j, &u_kink) in kinks.iter().enumerate() {
        let (t_in, t_out) = corner_tangents(path, u_kink)?;
        let angle = t_in.dot(t_out).clamp(-1.0, 1.0).acos();
        if angle >= ROUND_MAX_TURN_RAD {
            return Err(crate::OperationsError::Unsupported {
                operation: "sweep",
                reason: format!(
                    "cannot round a corner that reverses the path: turn angle {:.1}° at path \
                     parameter {u_kink}",
                    angle.to_degrees()
                ),
            });
        }
        let Ok(axis) = t_in.cross(t_out).normalize() else {
            return Err(crate::OperationsError::Unsupported {
                operation: "sweep",
                reason: format!("corner at path parameter {u_kink} has no turn plane to round in"),
            });
        };

        let setback = radius * (0.5 * angle).tan();
        let kink_point = path.evaluate(u_kink);

        // Search only within the neighbouring kinks so one corner cannot claim
        // path that belongs to the next.
        let u_before = if j == 0 { u_min } else { kinks[j - 1] };
        let u_after = if j + 1 == kinks.len() {
            u_max
        } else {
            kinks[j + 1]
        };

        let too_long = |side: &str| crate::OperationsError::Unsupported {
            operation: "sweep",
            reason: format!(
                "corner radius {radius} needs {setback:.6} of straight path on the {side} of \
                 the corner at path parameter {u_kink}, which is longer than that run"
            ),
        };
        let u_in = param_at_distance(path, u_kink, u_before, setback)
            .ok_or_else(|| too_long("start side"))?;
        let u_out = param_at_distance(path, u_kink, u_after, setback)
            .ok_or_else(|| too_long("end side"))?;

        // Bisection cannot manufacture native coordinates between adjacent
        // floats. Require the actual stored parameters to reach both physical
        // arc tangent points within the existing model tolerance; otherwise a
        // coarse chart would leave a gap or a bridge to a different point.
        let incoming_error = (path.evaluate(u_in) - (kink_point - t_in * setback)).length();
        let outgoing_error = (path.evaluate(u_out) - (kink_point + t_out * setback)).length();
        if !incoming_error.is_finite()
            || !outgoing_error.is_finite()
            || incoming_error > tol.linear
            || outgoing_error > tol.linear
        {
            return Err(unresolved_corner_chart("rounded-corner tangent stations"));
        }

        // The arc is tangent to the *lines* through the kink, so the runs it
        // replaces have to be straight. Rounding a curved run would need a
        // variable-radius blend, which this construction does not do.
        let straight_tol = tol.linear.max(setback * 1e-6);
        if !run_is_straight(path, u_kink, u_in, kink_point, t_in, straight_tol)
            || !run_is_straight(path, u_kink, u_out, kink_point, t_out, straight_tol)
        {
            return Err(crate::OperationsError::Unsupported {
                operation: "sweep",
                reason: format!(
                    "the path curves within {setback:.6} of the corner at path parameter \
                     {u_kink}; rounding needs straight runs on both sides of a kink"
                ),
            });
        }

        // The two runs leave the kink along -t_in and +t_out; the arc centre sits
        // on their bisector at radius / cos(angle / 2).
        let bisector = (t_out - t_in)
            .normalize()
            .unwrap_or_else(|_| axis.cross(t_in));
        let centre = kink_point + bisector * (radius / (0.5 * angle).cos());

        corners.push(RoundedCorner {
            u_in,
            u_out,
            p_in: kink_point - t_in * setback,
            centre,
            axis,
            t_in,
            angle,
        });
    }

    for pair in corners.windows(2) {
        if pair[0].u_out >= pair[1].u_in {
            return Err(crate::OperationsError::Unsupported {
                operation: "sweep",
                reason: format!(
                    "corner radius {radius} makes adjacent corner arcs overlap on the path run \
                     between path parameters {} and {}",
                    pair[0].u_out, pair[1].u_in
                ),
            });
        }
    }

    let path_tangent_0 = path.tangent(u_min)?;
    let prof = prepare_profile(topo, profile, path_tangent_0)?;

    // Sample the rounded path: straight runs from the original curve, corner
    // arcs from the rotation. Junction samples are shared, so each piece after
    // the first contributes from its second sample on.
    let run_segments = if options.segments > 0 {
        options.segments
    } else {
        (path.control_points().len() * 2).max(4)
    };

    let mut samples: Vec<(Point3, Vec3)> = Vec::new();
    // Frame index at which each corner arc starts, for the fold check below.
    let mut corner_start_idx: Vec<usize> = Vec::with_capacity(corners.len());

    for i in 0..=corners.len() {
        let run_start = if i == 0 { u_min } else { corners[i - 1].u_out };
        let run_end = if i == corners.len() {
            u_max
        } else {
            corners[i].u_in
        };
        for (k, u) in interval_parameters((run_start, run_end), run_segments, false)?
            .into_iter()
            .enumerate()
        {
            if k == 0 && !samples.is_empty() {
                continue;
            }
            samples.push((path.evaluate(u), path.tangent(u)?));
        }

        if let Some(corner) = corners.get(i) {
            corner_start_idx.push(samples.len() - 1);
            #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
            let steps =
                ((corner.angle / ROUND_ARC_STEP_RAD).ceil() as usize).max(ROUND_ARC_MIN_STEPS);
            let radial = corner.p_in - corner.centre;
            for k in 1..=steps {
                #[allow(clippy::cast_precision_loss)]
                let phi = corner.angle * (k as f64 / steps as f64);
                samples.push((
                    corner.centre + rotate_about(radial, corner.axis, phi),
                    rotate_about(corner.t_in, corner.axis, phi),
                ));
            }
        }
    }

    let frames: Vec<Frame> = match options.contact_mode {
        SweepContactMode::RotationMinimizing => {
            let up_hint = orthogonalize(prof.normal, path_tangent_0);
            frames_from_samples(&samples, up_hint)
        }
        SweepContactMode::Fixed => {
            let up = orthogonalize(prof.normal, path_tangent_0);
            let right = path_tangent_0.cross(up);
            samples
                .iter()
                .map(|&(origin, tangent)| Frame {
                    origin,
                    tangent,
                    up,
                    right,
                })
                .collect()
        }
        SweepContactMode::ConstantNormal(normal_dir) => samples
            .iter()
            .map(|&(origin, tangent)| {
                let up = orthogonalize(normal_dir, tangent);
                Frame {
                    origin,
                    tangent,
                    up,
                    right: tangent.cross(up),
                }
            })
            .collect(),
    };

    validate_frames(&frames)?;

    // Reject a corner the profile cannot turn: every ring point must stay on the
    // outboard side of the rotation axis, or the arc folds the solid through
    // itself. The signed radius of a ring point is `radius + offset · r̂`, where
    // r̂ points from the arc centre to the tangent point.
    let (initial_right, initial_up, initial_tangent) = profile_basis(prof.normal);
    for (corner, &idx) in corners.iter().zip(&corner_start_idx) {
        let frame = &frames[idx];
        let Ok(r_hat) = (corner.p_in - corner.centre).normalize() else {
            continue;
        };
        for &pos in &prof.positions {
            let v = transform_point(
                pos,
                prof.centroid,
                initial_right,
                initial_up,
                initial_tangent,
                frame,
            );
            let signed_radius = radius + (v - frame.origin).dot(r_hat);
            if signed_radius <= tol.linear {
                return Err(crate::OperationsError::Unsupported {
                    operation: "sweep",
                    reason: format!(
                        "corner radius {radius} is smaller than the profile's reach into the \
                         corner, so the rounded corner would fold through its own axis"
                    ),
                });
            }
        }
    }

    // Scale law is parameterized by normalized distance along the rounded path,
    // which is what the caller means by `t` once the corners have replaced the
    // original path parameterization.
    let scales: Vec<f64> = if let Some(law) = options.scale_law.as_ref() {
        let mut travelled = Vec::with_capacity(frames.len());
        let mut total = 0.0;
        for (k, frame) in frames.iter().enumerate() {
            if k > 0 {
                total += (frame.origin - frames[k - 1].origin).length();
            }
            travelled.push(total);
        }
        if total <= tol.linear {
            return Err(crate::OperationsError::InvalidInput {
                reason: "sweep path has zero length".into(),
            });
        }
        travelled.iter().map(|&d| law(d / total)).collect()
    } else {
        vec![1.0; frames.len()]
    };
    validate_scales(&scales)?;

    assemble_swept_solid(
        topo,
        &prof.positions,
        &prof.inner_wire_ids,
        prof.centroid,
        prof.normal,
        &frames,
        &scales,
    )
}

/// Sweep through multiple section profiles along a `spine`, lofting the
/// positioned profiles.
///
/// Each planar profile is placed rigidly at its parameter along the spine: its
/// centroid maps to the spine point, its normal to the spine tangent, and its
/// plane to the frame's right/up plane. Orientation uses a rotation-minimizing
/// frame so profiles stay twist-free on curved spines (unlike a per-section
/// swing rotation). The placed profiles are then lofted — ruled (planar bands)
/// or smooth (NURBS).
///
/// `sections` pairs each profile face with normalized progress in `[0, 1]`
/// across the spine's complete native parameter domain.
///
/// # Errors
///
/// Returns [`crate::OperationsError::InvalidInput`] for fewer than two
/// sections, a parameter outside `[0, 1]`, or a spine with fewer than two
/// control points; propagates loft errors otherwise. Sections may be planar or
/// non-planar (they are joined by [`crate::loft::loft`], which supports both).
pub fn multi_section_sweep(
    topo: &mut Topology,
    spine: &NurbsCurve,
    sections: &[(FaceId, f64)],
    ruled: bool,
) -> Result<SolidId, crate::OperationsError> {
    let spine = sweep_path(spine)?;
    remus_topology::transaction::run_transacted(topo, |topo| {
        multi_section_sweep_impl(topo, &spine, sections, ruled)
    })
}

fn multi_section_sweep_impl(
    topo: &mut Topology,
    spine: &NurbsCurve,
    sections: &[(FaceId, f64)],
    ruled: bool,
) -> Result<SolidId, crate::OperationsError> {
    if sections.len() < 2 {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "multi-section sweep requires at least 2 sections, got {}",
                sections.len()
            ),
        });
    }
    if spine.control_points().len() < 2 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "multi-section sweep spine must have at least 2 control points".into(),
        });
    }
    for &(_, p) in sections {
        if !(0.0..=1.0).contains(&p) {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!("section parameter {p} is outside [0, 1]"),
            });
        }
    }

    // Dense rotation-minimizing frame for twist-free orientation; the exact
    // origin/tangent per section is taken directly from the spine.
    let dense_segments: usize = 64;
    let t_start = spine.tangent(native_parameter(spine, 0.0))?;
    let initial_up = orthogonalize(pick_reference_axis(t_start), t_start);
    let dense = compute_frames(spine, dense_segments, initial_up, false)?;

    // The loft joins profiles in order along the spine, so place them by
    // ascending parameter regardless of the caller's ordering.
    let mut ordered: Vec<(FaceId, f64)> = sections.to_vec();
    ordered.compact_sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));

    let mut placed: Vec<FaceId> = Vec::with_capacity(ordered.len());
    for (face_id, p) in ordered {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let idx = ((p * dense_segments as f64).round() as usize).min(dense_segments);
        let u = native_parameter(spine, p);
        let tangent = spine.tangent(u)?;
        let up = orthogonalize(dense[idx].up, tangent);
        let frame = Frame {
            origin: spine.evaluate(u),
            tangent,
            up,
            right: tangent.cross(up),
        };
        let mat = profile_to_frame_matrix(topo, face_id, &frame)?;
        let placed_face = crate::copy::copy_face(topo, face_id)?;
        crate::transform::transform_face(topo, placed_face, &mat)?;
        placed.push(placed_face);
    }

    if ruled {
        crate::loft::loft(topo, &placed)
    } else {
        crate::loft::loft_smooth(topo, &placed)
    }
}

/// Pick a world axis not nearly parallel to `dir`, for seeding a frame.
fn pick_reference_axis(dir: Vec3) -> Vec3 {
    if dir.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    }
}

/// Rigid transform placing a profile face into `frame`: centroid →
/// `frame.origin`, normal → tangent, in-plane axes → right/up. A planar profile
/// uses its stored plane normal; a non-planar section uses its boundary's
/// Newell normal.
fn profile_to_frame_matrix(
    topo: &Topology,
    face_id: FaceId,
    frame: &Frame,
) -> Result<Mat4, crate::OperationsError> {
    // Centroid of the sampled boundary — robust for a circle profile whose
    // outer wire is a single closed edge (where averaging start vertices would
    // collapse to the seam point).
    let boundary = crate::polygon::face_polygon(topo, face_id)?;
    if boundary.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "multi-section sweep profile has no boundary".into(),
        });
    }
    // A planar profile uses its stored plane normal; a non-planar section's
    // orientation normal is its boundary's Newell normal (the planar-only gate
    // is gone — the placed sections are joined by `loft`, which handles
    // non-planar profiles).
    let normal = match topo.face(face_id)?.surface() {
        FaceSurface::Plane { normal, .. } => normal.normalize().unwrap_or(*normal),
        _ => crate::winding::newell_normal(&boundary)
            .normalize()
            .unwrap_or(Vec3::new(0.0, 0.0, 1.0)),
    };
    let centroid = crate::winding::polygon_centroid(&boundary);

    // Profile in-plane basis from a consistent world reference, so all profiles
    // share an orientation and the RMF alone controls twist along the spine.
    // `p_y = p_x × normal` makes (p_x, p_y, normal) left-handed to match the
    // target frame (right, up, tangent) — so R is a proper rotation (det +1)
    // and asymmetric profiles are not mirrored.
    let p_x = orthogonalize(pick_reference_axis(normal), normal);
    let p_y = p_x.cross(normal);

    // R maps the profile basis (p_x, p_y, normal) onto (right, up, tangent):
    // R = right⊗p_x + up⊗p_y + tangent⊗normal.
    let t_cols = [
        [frame.right.x(), frame.up.x(), frame.tangent.x()],
        [frame.right.y(), frame.up.y(), frame.tangent.y()],
        [frame.right.z(), frame.up.z(), frame.tangent.z()],
    ];
    let l_cols = [
        [p_x.x(), p_y.x(), normal.x()],
        [p_x.y(), p_y.y(), normal.y()],
        [p_x.z(), p_y.z(), normal.z()],
    ];
    let mut rot = [[0.0_f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            rot[i][j] = (0..3).map(|k| t_cols[i][k] * l_cols[j][k]).sum();
        }
    }

    // translation = origin − R·centroid
    let c = [centroid.x(), centroid.y(), centroid.z()];
    let o = [frame.origin.x(), frame.origin.y(), frame.origin.z()];
    let trans: [f64; 3] =
        std::array::from_fn(|i| o[i] - (0..3).map(|k| rot[i][k] * c[k]).sum::<f64>());

    Ok(Mat4([
        [rot[0][0], rot[0][1], rot[0][2], trans[0]],
        [rot[1][0], rot[1][1], rot[1][2], trans[1]],
        [rot[2][0], rot[2][1], rot[2][2], trans[2]],
        [0.0, 0.0, 0.0, 1.0],
    ]))
}

/// Guided (two-rail) sweep of `profile` along `spine`, oriented by `aux`.
///
/// At each path parameter the profile's up-vector points toward the auxiliary
/// spine `aux`, so the profile rolls to track the guide curve rather than
/// holding a fixed or rotation-minimizing orientation. Thin wrapper over
/// [`sweep_with_options`] with `aux_spine` set.
///
/// # Errors
///
/// Propagates [`sweep_with_options`] errors (e.g. a degenerate path or an
/// unsupported non-planar cap).
pub fn sweep_guided(
    topo: &mut Topology,
    profile: FaceId,
    spine: &NurbsCurve,
    aux: NurbsCurve,
) -> Result<SolidId, crate::OperationsError> {
    sweep_with_options(
        topo,
        profile,
        spine,
        &SweepOptions {
            aux_spine: Some(aux),
            ..Default::default()
        },
    )
}

#[cfg(test)]
mod tests;
