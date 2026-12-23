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

/// A face of any trim, without holes, on the carrier of a [`polar_patch`]:
/// a biquadratic net, one span in `u`, `u` not periodic, whose two ends of
/// `v` each collapse to one pole, distinct, and whose every column is one
/// rational circular arc short of a half turn about the line through the
/// poles: square to it, centred on it, of the half angle `α` its weights
/// state (one weight ratio `cos α` in every column, the end rows' weights
/// equal), its ends at one radius `ρ` from it and `2ρ sin α` apart, and
/// its middle control point where their tangents meet. All columns have
/// the same start and end meridians in the same order. The weights alone
/// certify no arc; the net is held to this in model units, within the
/// rounding of its own coordinates, so the carrier is a sheet of revolution
/// about the poles' axis. These are the pieces a cut leaves of a lemon or an apple (the
/// sheets of a spindle torus turned from pole to pole), with a pole or
/// without one: a cap, the rest of the body, a band between two parallels.
///
/// The face integrator reads such a trim on its carrier and runs the trim
/// along a pole's whole side where it reaches one
/// (`face_integrator::NurbsPoles`), which [`super::mass_properties`] already
/// reads these faces by. Every edge must state its trim.
pub fn polar_lune_face(topo: &Topology, face: &Face) -> bool {
    let remus_topology::face::FaceSurface::Nurbs(s) = face.surface() else {
        return false;
    };
    let rows = s.control_points();
    let weights = s.weights();
    if !face.inner_wires().is_empty()
        || s.degree_u() != 2
        || s.degree_v() != 2
        || s.is_periodic_u()
        || rows.len() != 3
        || weights.len() != 3
        || rows[0] == rows[2]
    {
        return false;
    }
    let (Some(&first), Some(&last)) = (rows[0].first(), rows[0].last()) else {
        return false;
    };
    if first == last
        || weights.iter().any(|w| w.len() != rows[0].len())
        || !rows
            .iter()
            .all(|row| row.first() == Some(&first) && row.last() == Some(&last))
    {
        return false;
    }
    // One circular arc of the turn in every column: the middle weight a
    // common fraction of the end weights, which agree.
    let ratio = weights[1][0] / weights[0][0];
    if !(ratio > 0.
        && ratio < 1.
        && (0..weights[0].len()).all(|j| {
            weights[0][j] > 0.
                && weights[2][j].to_bits() == weights[0][j].to_bits()
                && (weights[1][j] / weights[0][j] - ratio).abs() <= 4. * f64::EPSILON
        }))
    {
        return false;
    }
    let knots = s.knots_u();
    if knots.len() != 6
        || knots[..3].iter().any(|k| k.to_bits() != knots[0].to_bits())
        || knots[3..].iter().any(|k| k.to_bits() != knots[5].to_bits())
        || !revolves_about_poles(rows, ratio)
    {
        return false;
    }
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    wire.is_closed()
        && wire.edges().iter().all(|oe| {
            topo.edge(oe.edge())
                .is_ok_and(|e| e.strict_domain().is_ok())
        })
}

/// Whether every column `(P₀, P₁, P₂)` of a three-row net whose rows all
/// start at one pole and end at another is the circular arc of half angle
/// `α` (`cos α = ratio`) about the line through the poles: the three points
/// at one height along it, `P₀` and `P₂` at one radius `ρ`, `2ρ sin α` apart,
/// and `P₁` where the arc's end tangents meet (`2 cos²α · r₁ = r₀ + r₂` for
/// the radial parts `rₖ`). Every comparison is a length, allowed the
/// rounding of the net's coordinates (a placed copy keeps its reading), and
/// some column must stand off the axis by more than that.
fn revolves_about_poles(rows: &[Vec<Point3>], ratio: f64) -> bool {
    let (Some(&a), Some(&b)) = (rows[0].first(), rows[0].last()) else {
        return false;
    };
    let size = rows
        .iter()
        .flatten()
        .flat_map(|p| p.0)
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    let slack = 256.0 * f64::EPSILON * size;
    let Ok(axis) = (b - a).normalize() else {
        return false;
    };
    if (b - a).length() <= slack {
        return false;
    }
    let sine = (1.0 - ratio * ratio).max(0.0).sqrt();
    // Compare the end directions to the widest arc. A twist of a single
    // column or reversing its turn preserves all the individual arc tests.
    let split = |p: Point3| {
        let along = (p - a).dot(axis);
        (along, (p - a) - axis * along)
    };
    let Some((j, widest)) = rows[0]
        .iter()
        .enumerate()
        .map(|(j, &p)| (j, split(p).1.length()))
        .max_by(|a, b| a.1.total_cmp(&b.1))
    else {
        return false;
    };
    let Some(&last) = rows[2].get(j) else {
        return false;
    };
    if !widest.is_finite() || widest <= 16.0 * slack {
        return false;
    }
    let start = split(rows[0][j]).1;
    let end = split(last).1;
    let columns = rows[0].len();
    (0..columns).all(|j| {
        let (Some(&p0), Some(&p1), Some(&p2)) = (rows[0].get(j), rows[1].get(j), rows[2].get(j))
        else {
            return false;
        };
        let ((h0, r0), (h1, r1), (h2, r2)) = (split(p0), split(p1), split(p2));
        let rho = r0.length();
        let scale = rho / widest;
        (h1 - h0).abs() <= slack
            && (h2 - h0).abs() <= slack
            && (r0 - start * scale).length() <= 4.0 * slack
            && (r2 - end * scale).length() <= 4.0 * slack
            && (r2.length() - rho).abs() <= slack
            && ((r2 - r0).length() - 2.0 * rho * sine).abs() <= slack
            && (r1 * (2.0 * ratio * ratio) - (r0 + r2)).length() <= 4.0 * slack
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

/// How far an edge turns about an axis, signed, between the angles of its two
/// `vertices`. The edge runs over `domain`, never turns back and makes at most
/// one turn. `None` where it does not leave its start by more than `apart`.
///
/// The way round comes from the curve alone. A vertex may be a tolerance off
/// the end of its curve, and a short edge's middle is then not between them.
pub(super) fn turn_between(
    vertices: (f64, f64),
    domain: (f64, f64),
    apart: f64,
    mut angle_at: impl FnMut(f64) -> f64,
) -> Option<f64> {
    use std::f64::consts::TAU;
    /// Parts of the domain between which to look for a point off the ends.
    const PARTS: u32 = 16;
    let (start, end) = domain;
    let (from, to) = (angle_at(start), angle_at(end));
    let turn = if turned_off(from, to) >= apart {
        open_turn((start, from), (end, to), &mut angle_at)?
    } else {
        // A whole turn, or none. The point farthest from where the ends meet
        // parts a whole one in two that have both their ends apart.
        let (mut half, mut at) = (start, from);
        for part in 1..PARTS {
            let t = (end - start).mul_add(f64::from(part) / f64::from(PARTS), start);
            let angle = angle_at(t);
            if turned_off(from, angle) > turned_off(from, at) {
                (half, at) = (t, angle);
            }
        }
        if turned_off(from, at) < apart || turned_off(at, to) < apart {
            return None;
        }
        open_turn((start, from), (half, at), &mut angle_at)?
            + open_turn((half, at), (end, to), &mut angle_at)?
    };
    let between = vertices.1 - vertices.0;
    let whole = ((turn - between) / TAU).round();
    whole.is_finite().then(|| whole.mul_add(TAU, between))
}

/// The angle between two directions, either way round.
fn turned_off(from: f64, to: f64) -> f64 {
    use std::f64::consts::TAU;
    let turned = (to - from).rem_euclid(TAU);
    turned.min(TAU - turned)
}

/// [`turn_between`] two points of the curve, each a parameter and its angle,
/// that are apart from each other.
///
/// They leave only the way round open. They part the turn into two arcs, and
/// any point between them lies on the one the edge takes. Where the middle is
/// still at an end, because the speed is uneven, the search goes on in the half
/// that has the rest of the run. So the cost does not grow with the knots.
fn open_turn(
    (mut near, from): (f64, f64),
    (mut far, to): (f64, f64),
    angle_at: &mut impl FnMut(f64) -> f64,
) -> Option<f64> {
    use std::f64::consts::TAU;
    /// Halvings that take any domain down to neighbouring numbers.
    const HALVINGS: u32 = 64;
    let ahead = (to - from).rem_euclid(TAU);
    // Far enough from both ends to be on neither, whatever the rounding.
    let margin = turned_off(from, to) / 4.0;
    for _ in 0..HALVINGS {
        let middle = f64::midpoint(near, far);
        let angle = angle_at(middle);
        let turned = (angle - from).rem_euclid(TAU);
        if turned_off(from, angle) < margin {
            near = middle;
        } else if turned_off(to, angle) < margin {
            far = middle;
        } else if turned < ahead {
            return Some(ahead);
        } else if turned > ahead {
            return Some(ahead - TAU);
        } else {
            return None; // not a number
        }
    }
    None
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
    remus_math::sort_by_partial_order(u_vals);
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

#[cfg(test)]
mod tests {
    use super::turn_between;
    use std::f64::consts::TAU;

    /// Both ways round, however unevenly the edge runs over its domain, and
    /// from one point where it runs evenly.
    #[test]
    fn a_turn_is_told_by_a_point_between_its_ends() {
        /// The part of the run that is done at a part of the domain.
        type Pace = fn(f64) -> f64;
        fn all_at(s: f64, at: f64, within: f64) -> f64 {
            let creep = 1e-15 * s;
            creep + (1.0 - 1e-15) * ((s - at) / within).clamp(0.0, 1.0)
        }
        let paces: [(Pace, u32); 6] = [
            (|s| s, 1),
            (|s| s * s, 3),
            (|s| 1.0 - (1.0 - s).powi(8), 6),
            (|s| all_at(s, 0.5, 0.125), 6),
            (|s| all_at(s, 0.7, 1e-12), 64),
            (|s| all_at(s, 0.0, 1e-9), 64),
        ];
        for (at, (pace, most)) in paces.iter().enumerate() {
            for turn in [1e-6_f64, 1.0, 90.0, 180.0, 195.0, 270.0, 359.999] {
                for start in [0.0_f64, 100.0, 359.5] {
                    for sign in [1.0, -1.0] {
                        let run = (sign * turn).to_radians();
                        let angle = |s: f64| (start.to_radians() + run * s).rem_euclid(TAU);
                        for domain in [(0.0, 1.0), (5.0, 2.0)] {
                            let mut read = 0;
                            let got = turn_between((angle(0.0), angle(1.0)), domain, 1e-9, |t| {
                                read += 1;
                                angle(pace((t - domain.0) / (domain.1 - domain.0)))
                            });
                            let what = format!("pace {at}, {turn} from {start}, {sign}: {got:?}");
                            assert!(got.is_some_and(|got| (got - run).abs() < 1e-12), "{what}");
                            assert!(read <= *most + 2, "{what} took {read} points");
                        }
                    }
                }
            }
        }
    }

    /// A vertex may be a tolerance off its curve. On an arc not much longer
    /// than that, the curve's middle is then not between its vertices.
    #[test]
    fn a_short_arc_keeps_its_way_round_with_its_vertices_off_its_ends() {
        for radius in [1.0_f64, 10.0, 1e3, 1e6] {
            let tolerance = 1e-7 / radius;
            for length in [1.5, 2.5, 10.0] {
                for sign in [1.0, -1.0] {
                    let run = sign * length * tolerance;
                    for gap in [run, run - sign * TAU] {
                        for (a, b) in [(0.0, 0.0), (0.9, -0.5), (0.9, 0.9), (-0.9, 0.9)] {
                            let vertices = (a * tolerance, run + b * tolerance);
                            let got = turn_between(vertices, (0.0, 1.0), tolerance, |t| {
                                (gap * t).rem_euclid(TAU)
                            });
                            let want = gap + (b - a) * tolerance;
                            let what = format!("{gap} at {radius}, {a} and {b} off: {got:?}");
                            assert!(got.is_some_and(|got| (got - want).abs() < 1e-14), "{what}");
                        }
                    }
                }
            }
        }
    }

    /// The ends of a whole turn meet, and so do those of an edge that stands
    /// still.
    #[test]
    fn a_whole_turn_is_told_from_none() {
        type Angle = fn(f64) -> f64;
        let read = |angle: Angle| turn_between((1.0, 1.0), (0.0, 1.0), 1e-9, angle);
        let whole: [(Angle, f64); 6] = [
            (|t| 1.0 + t * TAU, TAU),
            (|t| 1.0 - t * TAU, -TAU),
            (|t| 1.0 + t.powi(4) * TAU, TAU),
            (|t| 1.0 - t.powi(4) * TAU, -TAU),
            (|t| 1.0 + t * (TAU - 1e-12), TAU),
            (|t| 1.0 - ((t - 0.5) / 0.125).clamp(0.0, 1.0) * TAU, -TAU),
        ];
        for (at, (angle, want)) in whole.into_iter().enumerate() {
            let got = read(angle);
            assert!(
                got.is_some_and(|got| (got - want).abs() < 1e-12),
                "{at}: {got:?}"
            );
        }
        assert_eq!(read(|_| 1.0), None);
        assert_eq!(read(|t| 1.0 + 1e-12 * t), None);
        assert_eq!(read(|_| f64::NAN), None);
        let broken = |t: f64| if t > 0.0 && t < 1.0 { f64::NAN } else { t };
        assert_eq!(read(broken), None);
    }
}
