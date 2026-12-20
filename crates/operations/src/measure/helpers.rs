// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Shared helpers for measurement operations.

use std::f64::consts::TAU;

use crate::OperationsError;
use remus_math::curves::Circle3D;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{Face, FaceId};
use remus_topology::solid::SolidId;

/// A complete biquadratic patch between poles. Require the two distinct
/// full meridian rows as edges. The face integrator independently checks
/// the closed wire, clamping and full boundary coverage before integrating.
pub fn polar_patch(topo: &Topology, face: &Face) -> bool {
    let remus_topology::face::FaceSurface::Nurbs(s) = face.surface() else {
        return false;
    };
    let rows = s.control_points();
    if !face.inner_wires().is_empty()
        || s.degree_u() != 2
        || s.degree_v() != 2
        || rows.len() != 3
        || rows[0] == rows[2]
        || rows[0].first() == rows[0].last()
        || !rows
            .iter()
            .all(|row| row.first() == rows[0].first() && row.last() == rows[0].last())
    {
        return false;
    }
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    if wire.edges().len() != 2 || !wire.is_closed() {
        return false;
    }
    [0, 2].into_iter().all(|i| {
        wire.edges().iter().any(|oe| {
            topo.edge(oe.edge()).is_ok_and(|e| {
                let EdgeCurve::NurbsCurve(c) = e.curve() else {
                    return false;
                };
                c.degree() == 2
                    && c.knots() == s.knots_v()
                    && c.weights() == s.weights()[i]
                    && c.control_points() == rows[i]
                    && e.strict_domain().ok() == Some(s.domain_v())
            })
        })
    })
}

/// A pole-to-parallel patch built by splitting a complete polar
/// sector. Both meridians and the entire remaining parallel are the
/// exact rows and column. The integrator independently checks the wire.
pub(super) fn polar_cap_patch(topo: &Topology, face: &Face) -> bool {
    let remus_topology::face::FaceSurface::Nurbs(s) = face.surface() else {
        return false;
    };
    let rows = s.control_points();
    if s.degree_u() != 2 || s.degree_v() != 2 || rows.len() != 3 || !face.inner_wires().is_empty() {
        return false;
    }
    let n = rows[0].len() - 1;
    let collapsed = |j: usize| rows.iter().all(|r| r[j] == rows[0][j]);
    let j = match (collapsed(0), collapsed(n)) {
        (true, false) => n,
        (false, true) => 0,
        _ => return false,
    };
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    wire.is_closed()
        && wire.edges().len() == 3
        && [0, 1, 2].into_iter().all(|i| {
            wire.edges().iter().any(|oe| {
                topo.edge(oe.edge()).is_ok_and(|e| {
                    let EdgeCurve::NurbsCurve(c) = e.curve() else {
                        return false;
                    };
                    c.degree() == 2
                        && e.strict_domain().ok() == Some(c.domain())
                        && if i == 1 {
                            c.knots() == s.knots_u()
                                && (0..3).all(|k| {
                                    c.control_points()[k] == rows[k][j]
                                        && c.weights()[k].to_bits() == s.weights()[k][j].to_bits()
                                })
                        } else {
                            c.knots() == s.knots_v()
                                && c.control_points() == rows[i]
                                && c.weights() == s.weights()[i]
                        }
                })
            })
        })
}

/// Collect deduplicated vertex positions from a solid.
pub(super) fn collect_solid_vertex_points(
    topo: &Topology,
    solid: SolidId,
) -> Result<Vec<Point3>, crate::OperationsError> {
    // Gathered, then sorted and deduplicated: no hashing, and the points come
    // back in vertex-id order rather than a per-run hash order.
    let mut vertex_ids = Vec::new();
    let solid_data = topo.solid(solid)?;

    for shell_id in
        std::iter::once(solid_data.outer_shell()).chain(solid_data.inner_shells().iter().copied())
    {
        let shell = topo.shell(shell_id)?;
        for &fid in shell.faces() {
            let face = topo.face(fid)?;
            for wire_id in
                std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let wire = topo.wire(wire_id)?;
                for oe in wire.edges() {
                    let edge = topo.edge(oe.edge())?;
                    vertex_ids.push(edge.start());
                    vertex_ids.push(edge.end());
                }
            }
        }
    }
    // hot: ~4,129,000 n*log2(n) work, n up to 4,592 in one criterion --test + native perf pass.
    #[allow(clippy::disallowed_methods)]
    vertex_ids.sort_unstable();
    vertex_ids.dedup();

    let mut points = Vec::with_capacity(vertex_ids.len());
    for vid in vertex_ids {
        points.push(topo.vertex(vid)?.point());
    }
    Ok(points)
}

/// Collect all face IDs from a solid's shells.
pub(super) fn collect_solid_face_ids(
    topo: &Topology,
    solid: SolidId,
) -> Result<Vec<FaceId>, crate::OperationsError> {
    let mut face_ids = Vec::new();
    let solid_data = topo.solid(solid)?;

    for shell_id in
        std::iter::once(solid_data.outer_shell()).chain(solid_data.inner_shells().iter().copied())
    {
        let shell = topo.shell(shell_id)?;
        face_ids.extend_from_slice(shell.faces());
    }
    Ok(face_ids)
}

/// Collect ordered vertex positions from a wire.
pub(super) fn collect_wire_positions(
    topo: &Topology,
    wire: &remus_topology::wire::Wire,
) -> Result<Vec<Point3>, crate::OperationsError> {
    use remus_topology::edge::EdgeCurve;

    let mut positions = Vec::new();
    let n_samples = 256_usize;
    let tol = 1e-10;

    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        match edge.curve() {
            EdgeCurve::Line => {
                let vid = if oe.is_forward() {
                    edge.start()
                } else {
                    edge.end()
                };
                let pt = topo.vertex(vid)?.point();
                if positions
                    .last()
                    .is_none_or(|p: &Point3| (*p - pt).length() > tol)
                {
                    positions.push(pt);
                }
            }
            EdgeCurve::Circle(c) => {
                let (t0, t1) = if edge.is_closed() {
                    (0.0, std::f64::consts::TAU)
                } else {
                    let sp = topo.vertex(edge.start())?.point();
                    let ep = topo.vertex(edge.end())?.point();
                    let ts = c.project(sp);
                    let mut te = c.project(ep);
                    if te <= ts {
                        te += std::f64::consts::TAU;
                    }
                    (ts, te)
                };
                sample_edge_curve(
                    &|t| c.evaluate(t),
                    t0,
                    t1,
                    n_samples,
                    oe.is_forward(),
                    tol,
                    &mut positions,
                );
            }
            EdgeCurve::Ellipse(e) => {
                let (t0, t1) = if edge.is_closed() {
                    (0.0, std::f64::consts::TAU)
                } else {
                    let sp = topo.vertex(edge.start())?.point();
                    let ep = topo.vertex(edge.end())?.point();
                    let ts = e.project(sp);
                    let mut te = e.project(ep);
                    if te <= ts {
                        te += std::f64::consts::TAU;
                    }
                    (ts, te)
                };
                sample_edge_curve(
                    &|t| e.evaluate(t),
                    t0,
                    t1,
                    n_samples,
                    oe.is_forward(),
                    tol,
                    &mut positions,
                );
            }
            // Unbounded branches: `project` inverts the parameterization
            // exactly, so the arc is the straight parameter interval between
            // the two vertices — no periodic wrap correction.
            EdgeCurve::Hyperbola(h) => {
                let sp = topo.vertex(edge.start())?.point();
                let ep = topo.vertex(edge.end())?.point();
                sample_edge_curve(
                    &|t| h.evaluate(t),
                    h.project(sp),
                    h.project(ep),
                    n_samples,
                    oe.is_forward(),
                    tol,
                    &mut positions,
                );
            }
            EdgeCurve::Parabola(p) => {
                let sp = topo.vertex(edge.start())?.point();
                let ep = topo.vertex(edge.end())?.point();
                sample_edge_curve(
                    &|t| p.evaluate(t),
                    p.project(sp),
                    p.project(ep),
                    n_samples,
                    oe.is_forward(),
                    tol,
                    &mut positions,
                );
            }
            EdgeCurve::NurbsCurve(nc) => {
                let (u0, u1) = nc.domain();
                sample_edge_curve(
                    &|t| nc.evaluate(t),
                    u0,
                    u1,
                    n_samples,
                    oe.is_forward(),
                    tol,
                    &mut positions,
                );
            }
        }
    }
    Ok(positions)
}

/// Sample points along a parametric curve for area/distance calculations.
///
/// Uses open-endpoint sampling (`i / n_samples`, NOT `i / (n-1)`) so that
/// closed curves (full circles) do not duplicate the start/end point.
#[allow(clippy::cast_precision_loss)]
fn sample_edge_curve(
    evaluate: &dyn Fn(f64) -> Point3,
    t0: f64,
    t1: f64,
    n_samples: usize,
    forward: bool,
    tol: f64,
    positions: &mut Vec<Point3>,
) {
    // Endpoint-INCLUSIVE: the final sample is a polygon corner where the
    // next boundary edge attaches, and skipping it shortcuts the corner
    // with a chord whose area bite scales with the NEIGHBOUR edge's
    // length, not the sample pitch (a 256-sample quarter arc lost 0.064
    // of a notched cap's area this way). The dedup guard below absorbs
    // the coincidence with the next edge's start vertex.
    let indices: Box<dyn Iterator<Item = usize>> = if forward {
        Box::new(0..=n_samples)
    } else {
        Box::new((0..=n_samples).rev())
    };
    for i in indices {
        let t = t0 + (t1 - t0) * (i as f64) / (n_samples as f64);
        let pt = evaluate(t);
        if positions
            .last()
            .is_none_or(|p: &Point3| (*p - pt).length() > tol)
        {
            positions.push(pt);
        }
    }
}

/// Compute the angular range `(u_start, u_end)` from a set of projected u values.
///
/// Detects the largest angular gap and treats it as the boundary between the
/// face's angular extent. For full revolutions (no significant gap), returns
/// `(0, 2*pi)`.
pub(super) fn compute_angular_range(u_vals: &mut Vec<f64>) -> (f64, f64) {
    use std::f64::consts::TAU;
    let tol_lin = remus_math::tolerance::Tolerance::default().linear;

    // hot: ~33k n*log2(n) work in one criterion --test + native perf pass.
    #[allow(clippy::disallowed_methods)]
    u_vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    u_vals.dedup_by(|a, b| (*a - *b).abs() < tol_lin);

    if u_vals.len() < 3 {
        return (0.0, TAU);
    }

    let mut max_gap = 0.0_f64;
    let mut gap_end_idx = 0_usize;
    for i in 0..u_vals.len() {
        let j = (i + 1) % u_vals.len();
        let gap = if j > i {
            u_vals[j] - u_vals[i]
        } else {
            u_vals[j] + TAU - u_vals[i]
        };
        if gap > max_gap {
            max_gap = gap;
            gap_end_idx = j;
        }
    }
    let n_angles = u_vals.len() as f64;
    let even_gap = TAU / n_angles;
    let gap_threshold = (2.5 * even_gap).min(TAU / 3.0);
    if max_gap < gap_threshold {
        (0.0, TAU)
    } else {
        let u_start = u_vals[gap_end_idx];
        let gap_start_idx = if gap_end_idx == 0 {
            u_vals.len() - 1
        } else {
            gap_end_idx - 1
        };
        let u_end = u_vals[gap_start_idx];
        if u_end > u_start {
            (u_start, u_end)
        } else {
            (u_start, u_end + TAU)
        }
    }
}

/// A complete two-rim band: its rims' levels along the axis, low then
/// high, and their circles in the same order.
pub struct AxialBand {
    pub(crate) low: f64,
    pub(crate) high: f64,
    pub(crate) rims: [Circle3D; 2],
}

/// Recognize a periodic band bounded by two full circular rims and a paired
/// axial seam. Closed endpoint identity alone does not certify a full turn:
/// each authoritative circle span, carrier, endpoint and wire use is checked.
pub fn axial_band(
    topo: &Topology,
    face: &Face,
    cylinder: &CylindricalSurface,
    tol: Tolerance,
    operation: &'static str,
) -> Result<AxialBand, OperationsError> {
    let refuse = || OperationsError::Unsupported {
        operation,
        reason: "cylindrical section requires a complete two-rim band without holes".into(),
    };
    if !face.inner_wires().is_empty() {
        return Err(refuse());
    }
    let wire = topo.wire(face.outer_wire())?;
    let uses = wire.edges();
    if uses.len() != 4 || !wire.is_closed() {
        return Err(refuse());
    }
    let mut rims = Vec::new();
    let mut seam_uses = Vec::new();
    let mut winding = 0.0;
    for (i, oriented) in uses.iter().enumerate() {
        let edge = topo.edge(oriented.edge())?;
        let next = uses[(i + 1) % uses.len()];
        if oriented.oriented_end(edge) != next.oriented_start(topo.edge(next.edge())?) {
            return Err(refuse());
        }
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let (lo, hi) = crate::authoritative_edge_domain(edge, "cylindrical section boundary")?;
        if (edge.curve().evaluate_with_endpoints(lo, start, end) - start).length() > tol.linear
            || (edge.curve().evaluate_with_endpoints(hi, start, end) - end).length() > tol.linear
        {
            return Err(refuse());
        }
        match edge.curve() {
            EdgeCurve::Circle(circle) => {
                if edge.start() != edge.end()
                    || ((hi - lo).abs() - TAU).abs() > tol.angular
                    || !circle.radius().is_finite()
                    || circle.center().0.iter().any(|x| !x.is_finite())
                    || circle.normal().0.iter().any(|x| !x.is_finite())
                    || (circle.radius() - cylinder.radius()).abs() > tol.linear
                    || circle.normal().cross(cylinder.axis()).length() > tol.angular
                {
                    return Err(refuse());
                }
                let delta = circle.center() - cylinder.origin();
                let level = delta.dot(cylinder.axis());
                if !level.is_finite() || (delta - cylinder.axis() * level).length() > tol.linear {
                    return Err(refuse());
                }
                rims.push((edge.start(), level, circle));
                winding += (hi - lo).signum()
                    * circle.normal().dot(cylinder.axis()).signum()
                    * if oriented.is_forward() { 1.0 } else { -1.0 };
            }
            EdgeCurve::Line => {
                if edge.start() == edge.end()
                    || (end - start).cross(cylinder.axis()).length() > tol.linear
                {
                    return Err(refuse());
                }
                seam_uses.push(*oriented);
            }
            EdgeCurve::Ellipse(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::Hyperbola(_) => return Err(refuse()),
        }
    }
    if rims.len() != 2
        || seam_uses.len() != 2
        || winding.abs() > tol.angular
        || seam_uses[0].edge() != seam_uses[1].edge()
        || seam_uses[0].is_forward() == seam_uses[1].is_forward()
    {
        return Err(refuse());
    }
    let seam = topo.edge(seam_uses[0].edge())?;
    if !rims.iter().any(|&(vertex, _, _)| vertex == seam.start())
        || !rims.iter().any(|&(vertex, _, _)| vertex == seam.end())
    {
        return Err(refuse());
    }
    if rims[1].1 < rims[0].1 {
        rims.swap(0, 1);
    }
    let (low, high) = (rims[0].1, rims[1].1);
    if high - low <= tol.linear {
        return Err(refuse());
    }
    Ok(AxialBand {
        low,
        high,
        rims: [rims[0].2.clone(), rims[1].2.clone()],
    })
}
