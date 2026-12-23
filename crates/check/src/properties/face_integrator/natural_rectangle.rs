//! Natural degree-(1, p) and degree-(2, p) domains witnessed by complete boundary images.

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceId;

use crate::CheckError;

pub(super) fn clamped(knots: &[f64], degree: usize, range: (f64, f64)) -> bool {
    knots
        .iter()
        .take(degree + 1)
        .all(|&x| x.to_bits() == range.0.to_bits())
        && knots
            .iter()
            .rev()
            .take(degree + 1)
            .all(|&x| x.to_bits() == range.1.to_bits())
}

fn close_point(a: Point3, b: Point3, tolerance: f64) -> bool {
    (a - b).length() <= tolerance
}

fn same_curve(a: &NurbsCurve, b: &NurbsCurve, tolerance: f64) -> bool {
    a.degree() == b.degree()
        && a.knots() == b.knots()
        && a.weights() == b.weights()
        && a.control_points().len() == b.control_points().len()
        && a.control_points()
            .iter()
            .zip(b.control_points())
            .all(|(&a, &b)| close_point(a, b, tolerance))
}

/// A quadratic iso section is a minor circular arc, not an arbitrary conic.
fn circular_section_matches(
    iso: &NurbsCurve,
    circle: &remus_math::curves::Circle3D,
    range: (f64, f64),
    tolerance: f64,
) -> bool {
    let points = iso.control_points();
    let weights = iso.weights();
    if iso.degree() != 2
        || points.len() != 3
        || weights.len() != 3
        || !clamped(iso.knots(), 2, iso.domain())
        || weights[0].to_bits() != weights[2].to_bits()
        || weights[0] <= 0.0
    {
        return false;
    }
    let w = weights[1] / weights[0];
    if !(0.05..0.999_999).contains(&w) {
        return false;
    }
    let midpoint = points[0] + (points[2] - points[0]) * 0.5;
    let center = midpoint + (midpoint - points[1]) * (w * w / (1.0 - w * w));
    let r = (points[0] - center).length();
    if !r.is_finite()
        || r <= tolerance
        || (r - (points[2] - center).length()).abs() > tolerance
        || ((midpoint - center).length() - r * w).abs() > tolerance
        || !close_point(center, circle.center(), tolerance)
        || (circle.radius() - r).abs() > tolerance
    {
        return false;
    }
    let a = points[0] - center;
    let b = points[2] - center;
    let angle = a.cross(b).length().atan2(a.dot(b));
    // The ends are held to `tolerance` below, which pins the angle to about
    // `2 · tolerance / r`; an absolute 128 ulps refused the rims a glued gear
    // ring rebuilds, whose trims round 3–5e-14 off the arc's angle while
    // their ends sit within 1e-14 of it.
    if (angle - (range.1 - range.0).abs()).abs() > (4.0 * tolerance / r).max(128.0 * f64::EPSILON) {
        return false;
    }
    let normal = match a.cross(b).normalize() {
        Ok(n) => n,
        Err(_) => return false,
    };
    if normal.cross(circle.normal()).length() > 128.0 * f64::EPSILON {
        return false;
    }
    let first = circle.evaluate(range.0);
    let last = circle.evaluate(range.1);
    let ends = (close_point(first, points[0], tolerance)
        && close_point(last, points[2], tolerance))
        || (close_point(first, points[2], tolerance) && close_point(last, points[0], tolerance));
    ends && close_point(
        circle.evaluate(f64::midpoint(range.0, range.1)),
        iso.evaluate(f64::midpoint(iso.domain().0, iso.domain().1)),
        tolerance,
    )
}

/// A ruled full-turn band: two rows joined by straight rails, each row the
/// whole of one closed circle edge, and the band closed in v on one straight
/// seam whose two uses are both v-boundaries (the oblique circle loft band).
///
/// The rows are witnessed exactly: a circle edge must convert, over its own
/// full-turn domain, to the row's curve bit for bit in knots and weights and
/// within `tolerance` in control points; a NURBS edge must be that row over
/// its whole domain. Nothing here samples or projects.
pub(super) fn ruled_full_turn_is_complete(
    topo: &Topology,
    face: FaceId,
    s: &NurbsSurface,
) -> Result<bool, CheckError> {
    let f = topo.face(face)?;
    if !f.inner_wires().is_empty()
        || s.degree_u() != 1
        || s.control_points().len() != 2
        || s.degree_v() == 0
        || s.control_points()[0].len() < 3
        || s.control_points()[1].len() != s.control_points()[0].len()
        || s.is_periodic_u()
        || !s.is_periodic_v()
        || !clamped(s.knots_u(), 1, s.domain_u())
        || !clamped(s.knots_v(), s.degree_v(), s.domain_v())
    {
        return Ok(false);
    }
    let points = s.control_points();
    let weights = s.weights();
    let n = points[0].len();
    let magnitude = points
        .iter()
        .flatten()
        .map(|p| p.x().abs().max(p.y().abs()).max(p.z().abs()))
        .fold(1.0_f64, f64::max);
    let tolerance = (128.0 * f64::EPSILON * magnitude).min(1e-7);
    if points
        .iter()
        .any(|row| !close_point(row[0], row[n - 1], tolerance))
    {
        return Ok(false);
    }
    let rows = [
        NurbsCurve::new(
            s.degree_v(),
            s.knots_v().to_vec(),
            points[0].clone(),
            weights[0].clone(),
        )?,
        NurbsCurve::new(
            s.degree_v(),
            s.knots_v().to_vec(),
            points[1].clone(),
            weights[1].clone(),
        )?,
    ];
    let seam = (points[0][0], points[1][0]);
    let wire = topo.wire(f.outer_wire())?;
    if wire.edges().len() != 4
        || remus_topology::validation::validate_wire_closed(wire, topo).is_err()
    {
        return Ok(false);
    }
    let turn = std::f64::consts::TAU;
    let mut row_uses = [0_usize; 2];
    let mut seam_uses = Vec::with_capacity(2);
    for oe in wire.edges() {
        let e = topo.edge(oe.edge())?;
        let Ok(range) = e.strict_domain() else {
            return Ok(false);
        };
        let start = topo.vertex(e.start())?.point();
        let end = topo.vertex(e.end())?.point();
        if !close_point(
            e.curve().evaluate_with_endpoints(range.0, start, end),
            start,
            tolerance,
        ) || !close_point(
            e.curve().evaluate_with_endpoints(range.1, start, end),
            end,
            tolerance,
        ) {
            return Ok(false);
        }
        let row = match e.curve() {
            EdgeCurve::Line => {
                let along =
                    close_point(start, seam.0, tolerance) && close_point(end, seam.1, tolerance);
                let against =
                    close_point(start, seam.1, tolerance) && close_point(end, seam.0, tolerance);
                if !along && !against {
                    return Ok(false);
                }
                seam_uses.push((oe.edge(), oe.is_forward()));
                continue;
            }
            EdgeCurve::Circle(circle) => {
                if e.start() != e.end()
                    || ((range.1 - range.0).abs() - turn).abs() > 128.0 * f64::EPSILON * turn
                {
                    return Ok(false);
                }
                let Ok(rim) = remus_geometry::convert::circle_to_nurbs(circle, range.0, range.1)
                else {
                    return Ok(false);
                };
                rows.iter().position(|row| same_curve(row, &rim, tolerance))
            }
            EdgeCurve::NurbsCurve(curve) => {
                let whole = curve.domain();
                if e.start() != e.end()
                    || range.0.min(range.1).to_bits() != whole.0.to_bits()
                    || range.0.max(range.1).to_bits() != whole.1.to_bits()
                {
                    return Ok(false);
                }
                rows.iter()
                    .position(|row| same_curve(row, curve, tolerance))
            }
            EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => None,
        };
        let Some(row) = row else {
            return Ok(false);
        };
        row_uses[row] += 1;
    }
    Ok(row_uses == [1, 1]
        && matches!(
            seam_uses.as_slice(),
            [(first, first_forward), (second, second_forward)]
                if first == second && first_forward != second_forward
        ))
}

/// `edge` is `iso` traced the other way: degree and weights (reversed) bit
/// for bit, the mirrored knots to rounding (mirroring `k ↦ k₀ + k₁ − k` is
/// not exact in floating point), control points (reversed) within
/// `tolerance`.
fn same_curve_reversed(iso: &NurbsCurve, edge: &NurbsCurve, tolerance: f64) -> bool {
    let knots = iso.knots();
    let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
        return false;
    };
    let knot_tolerance = 128.0 * f64::EPSILON * first.abs().max(last.abs()).max(1.0);
    iso.degree() == edge.degree()
        && knots.len() == edge.knots().len()
        && knots
            .iter()
            .rev()
            .zip(edge.knots())
            .all(|(&k, &e)| ((first + last - k) - e).abs() <= knot_tolerance)
        && iso.weights().len() == edge.weights().len()
        && iso
            .weights()
            .iter()
            .rev()
            .zip(edge.weights())
            .all(|(a, b)| a.to_bits() == b.to_bits())
        && iso.control_points().len() == edge.control_points().len()
        && iso
            .control_points()
            .iter()
            .rev()
            .zip(edge.control_points())
            .all(|(&a, &b)| close_point(a, b, tolerance))
}

/// The straight side of a degree-one iso curve with two control points: a
/// `Line` edge between exactly its two ends (either way round) traces it
/// whole.
fn line_traces_iso(iso: &NurbsCurve, start: Point3, end: Point3, tolerance: f64) -> bool {
    let points = iso.control_points();
    iso.degree() == 1
        && points.len() == 2
        && ((close_point(start, points[0], tolerance) && close_point(end, points[1], tolerance))
            || (close_point(start, points[1], tolerance) && close_point(end, points[0], tolerance)))
}

/// An outer-wire edge along one of its carrier's boundary iso curves, with
/// the carrier parameters its start and end vertices have on that side.
pub(super) struct IsoEdge {
    pub(super) edge: remus_topology::edge::EdgeId,
    pub(super) start: (f64, f64),
    pub(super) end: (f64, f64),
}

/// The outer wire's NURBS edges that lie along one of the carrier's four
/// boundary iso curves over some piece of it, forwards or reversed: each is a
/// straight, axis-parallel segment of the carrier's parameter rectangle, so
/// its projected outline needs only its ends. Compared as the witnesses
/// compare (knots and weights bit for bit, control points within the witness
/// tolerance); an edge of another degree or size is never built against.
pub(super) fn outer_iso_edges(
    topo: &Topology,
    face: FaceId,
    s: &NurbsSurface,
) -> Result<Vec<IsoEdge>, CheckError> {
    let points = s.control_points();
    // Only a clamped carrier's end rows and columns are its boundary iso
    // curves; an unclamped one's need not even be iso curves.
    if points.len() < 2
        || points[0].len() < 2
        || s.degree_u() == 0
        || s.degree_v() == 0
        || !clamped(s.knots_u(), s.degree_u(), s.domain_u())
        || !clamped(s.knots_v(), s.degree_v(), s.domain_v())
    {
        return Ok(Vec::new());
    }
    let (m, n) = (points.len(), points[0].len());
    // A side running along a closed direction can cover more than half its
    // period, and the outline's shortest-step unwrap reads two ends that far
    // apart the wrong way round; only sides along an open direction are
    // chords. Rows run along `v`, columns along `u`.
    let side_shapes = [
        (!s.is_periodic_v()).then_some((s.degree_v(), n)),
        (!s.is_periodic_u()).then_some((s.degree_u(), m)),
    ];
    let wire = topo.wire(topo.face(face)?.outer_wire())?;
    let uses = wire.edges();
    let mut candidates = Vec::new();
    for (i, oe) in uses.iter().enumerate() {
        let edge = topo.edge(oe.edge())?;
        // The outline is half-open: an edge's far end is the next edge's
        // first point. A chord is laid down only where the wire chains there
        // by vertex; across a gap the edge keeps its dense samples, which
        // reach its far end without it.
        let next = &uses[(i + 1) % uses.len()];
        let chains = oe.oriented_end(edge) == next.oriented_start(topo.edge(next.edge())?);
        if chains
            && let EdgeCurve::NurbsCurve(c) = edge.curve()
            && side_shapes.contains(&Some((c.degree(), c.control_points().len())))
        {
            candidates.push(oe.edge());
        }
    }
    if candidates.is_empty() {
        return Ok(Vec::new());
    }
    let weights = s.weights();
    let magnitude = points
        .iter()
        .flatten()
        .map(|p| p.x().abs().max(p.y().abs()).max(p.z().abs()))
        .fold(1.0_f64, f64::max);
    let tolerance = (128.0 * f64::EPSILON * magnitude).min(1e-7);
    let iso = [
        NurbsCurve::new(
            s.degree_v(),
            s.knots_v().to_vec(),
            points[0].clone(),
            weights[0].clone(),
        )?,
        NurbsCurve::new(
            s.degree_v(),
            s.knots_v().to_vec(),
            points[m - 1].clone(),
            weights[m - 1].clone(),
        )?,
        NurbsCurve::new(
            s.degree_u(),
            s.knots_u().to_vec(),
            points.iter().map(|r| r[0]).collect(),
            weights.iter().map(|r| r[0]).collect(),
        )?,
        NurbsCurve::new(
            s.degree_u(),
            s.knots_u().to_vec(),
            points.iter().map(|r| r[n - 1]).collect(),
            weights.iter().map(|r| r[n - 1]).collect(),
        )?,
    ];
    // A side collapsed to a point (a blend band running out at a corner)
    // projects to any `u` there, so an outline vertex on it is arbitrary;
    // dense samples along the neighbouring sides keep that harmless, a chord
    // to it does not (a collapsed fillet corner lost a 0.73 sliver). Such a
    // carrier gets no chords.
    if iso.iter().any(|side| {
        let p = side.control_points();
        p.iter().all(|&q| close_point(q, p[0], tolerance))
    }) {
        return Ok(Vec::new());
    }
    let (du, dv) = (s.domain_u(), s.domain_v());
    let open = [
        !s.is_periodic_v(),
        !s.is_periodic_v(),
        !s.is_periodic_u(),
        !s.is_periodic_u(),
    ];
    let mut found = Vec::with_capacity(candidates.len());
    for edge_id in candidates {
        let edge = topo.edge(edge_id)?;
        let EdgeCurve::NurbsCurve(c) = edge.curve() else {
            continue;
        };
        let Ok((t0, t1)) = edge.strict_domain() else {
            continue;
        };
        for (side, curve) in iso.iter().enumerate() {
            if !open[side] {
                continue;
            }
            // The side's own parameter at the edge's start and end.
            let (a, b) = curve.domain();
            let along = if same_curve(curve, c, tolerance) {
                Some((t0, t1))
            } else if same_curve_reversed(curve, c, tolerance) {
                Some((a + b - t0, a + b - t1))
            } else {
                None
            };
            let Some((s0, s1)) = along else {
                continue;
            };
            let at = |t: f64| match side {
                0 => (du.0, t),
                1 => (du.1, t),
                2 => (t, dv.0),
                _ => (t, dv.1),
            };
            found.push(IsoEdge {
                edge: edge_id,
                start: at(s0),
                end: at(s1),
            });
            break;
        }
    }
    Ok(found)
}

/// Any clamped, non-periodic carrier whose outer wire runs along its four
/// iso boundaries, each covered once from end to end: every edge is a NURBS
/// edge equal to a side's iso curve (knots and weights bit for bit, control
/// points within the witness tolerance) over a piece of its domain, a `Line`
/// tracing a straight side, or a circle equal to a quadratic side. Nothing
/// here samples or projects.
pub(super) fn iso_bounded_is_complete(
    topo: &Topology,
    face: FaceId,
    s: &NurbsSurface,
) -> Result<bool, CheckError> {
    let f = topo.face(face)?;
    let points = s.control_points();
    if !f.inner_wires().is_empty()
        || s.degree_u() == 0
        || s.degree_v() == 0
        || points.len() < 2
        || points[0].len() < 2
        || s.is_periodic_u()
        || s.is_periodic_v()
        || !clamped(s.knots_u(), s.degree_u(), s.domain_u())
        || !clamped(s.knots_v(), s.degree_v(), s.domain_v())
    {
        return Ok(false);
    }
    let (m, n) = (points.len(), points[0].len());
    // Before any iso curve is built: every edge must be of a kind and size
    // that some side could be. A side along `v` has `degree_v` and `n`
    // control points, one along `u` has `degree_u` and `m`; a line traces
    // only a two-point degree-one side and a circle only a three-point
    // quadratic one.
    let side_shapes = [(s.degree_v(), n), (s.degree_u(), m)];
    let wire = topo.wire(f.outer_wire())?;
    for oe in wire.edges() {
        let fits = match topo.edge(oe.edge())?.curve() {
            EdgeCurve::NurbsCurve(c) => {
                side_shapes.contains(&(c.degree(), c.control_points().len()))
            }
            EdgeCurve::Line => side_shapes.contains(&(1, 2)),
            EdgeCurve::Circle(_) => side_shapes.contains(&(2, 3)),
            EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => false,
        };
        if !fits {
            return Ok(false);
        }
    }
    let weights = s.weights();
    let magnitude = points
        .iter()
        .flatten()
        .map(|p| p.x().abs().max(p.y().abs()).max(p.z().abs()))
        .fold(1.0_f64, f64::max);
    let tolerance = (128.0 * f64::EPSILON * magnitude).min(1e-7);
    let iso = [
        NurbsCurve::new(
            s.degree_v(),
            s.knots_v().to_vec(),
            points[0].clone(),
            weights[0].clone(),
        )?,
        NurbsCurve::new(
            s.degree_v(),
            s.knots_v().to_vec(),
            points[m - 1].clone(),
            weights[m - 1].clone(),
        )?,
        NurbsCurve::new(
            s.degree_u(),
            s.knots_u().to_vec(),
            points.iter().map(|r| r[0]).collect(),
            weights.iter().map(|r| r[0]).collect(),
        )?,
        NurbsCurve::new(
            s.degree_u(),
            s.knots_u().to_vec(),
            points.iter().map(|r| r[n - 1]).collect(),
            weights.iter().map(|r| r[n - 1]).collect(),
        )?,
    ];
    if remus_topology::validation::validate_wire_closed(wire, topo).is_err() {
        return Ok(false);
    }
    let mut coverage: [Vec<(f64, f64)>; 4] = std::array::from_fn(|_| Vec::new());
    for oe in wire.edges() {
        let e = topo.edge(oe.edge())?;
        let start = topo.vertex(e.start())?.point();
        let end = topo.vertex(e.end())?.point();
        let range = if matches!(e.curve(), EdgeCurve::Line) {
            (0.0, 1.0)
        } else {
            let Ok(range) = e.strict_domain() else {
                return Ok(false);
            };
            if !close_point(
                e.curve().evaluate_with_endpoints(range.0, start, end),
                start,
                tolerance,
            ) || !close_point(
                e.curve().evaluate_with_endpoints(range.1, start, end),
                end,
                tolerance,
            ) {
                return Ok(false);
            }
            range
        };
        let mut claims = Vec::new();
        for (side, curve) in iso.iter().enumerate() {
            match e.curve() {
                EdgeCurve::NurbsCurve(edge_curve) if same_curve(curve, edge_curve, tolerance) => {
                    let (a, b) = curve.domain();
                    let low = range.0.min(range.1);
                    let high = range.0.max(range.1);
                    if low >= a && high <= b && high > low {
                        claims.push((side, (low, high)));
                    }
                }
                EdgeCurve::NurbsCurve(edge_curve)
                    if same_curve_reversed(curve, edge_curve, tolerance) =>
                {
                    // The edge's `t` is the side's `a + b − t`.
                    let (a, b) = curve.domain();
                    let low = a + b - range.0.max(range.1);
                    let high = a + b - range.0.min(range.1);
                    let eps = 128.0 * f64::EPSILON * a.abs().max(b.abs()).max(1.0);
                    if low >= a - eps && high <= b + eps && high > low {
                        claims.push((side, (low.max(a), high.min(b))));
                    }
                }
                EdgeCurve::Line if line_traces_iso(curve, start, end, tolerance) => {
                    claims.push((side, curve.domain()));
                }
                EdgeCurve::Circle(circle)
                    if circular_section_matches(curve, circle, range, tolerance) =>
                {
                    claims.push((side, curve.domain()));
                }
                EdgeCurve::Line
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => {}
            }
        }
        // An edge two sides could claim (a collapsed or doubled side) is not
        // a witness of either.
        let [claim] = claims.as_slice() else {
            return Ok(false);
        };
        coverage[claim.0].push(claim.1);
    }
    for (side, spans) in coverage.iter_mut().enumerate() {
        spans.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        let domain = iso[side].domain();
        let mut end = domain.0;
        for &(a, b) in spans.iter() {
            if (a - end).abs() > 128.0 * f64::EPSILON * domain.1.abs().max(1.0) {
                return Ok(false);
            }
            end = b;
        }
        if spans.is_empty()
            || (end - domain.1).abs() > 128.0 * f64::EPSILON * domain.1.abs().max(1.0)
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `a` and `b` are one point set traced whole: the same degree, weights bit
/// for bit and control points within `tolerance`, in the same order or
/// reversed, and knot vectors equal to rounding once each is mapped onto
/// `[0, 1]`. An affine change of parameter leaves a NURBS curve's points
/// where they are, so a circle converted over `[0, 1]` traces the same rim
/// as a carrier's iso curve over `[0, 2π]`.
fn same_image(a: &NurbsCurve, b: &NurbsCurve, tolerance: f64) -> bool {
    let normalized = |c: &NurbsCurve| -> Option<Vec<f64>> {
        let knots = c.knots();
        let (&first, &last) = (knots.first()?, knots.last()?);
        let span = last - first;
        (span.is_finite() && span > 0.0).then(|| knots.iter().map(|k| (k - first) / span).collect())
    };
    let (Some(ka), Some(kb)) = (normalized(a), normalized(b)) else {
        return false;
    };
    let knot_tolerance = 128.0 * f64::EPSILON;
    let (pa, pb) = (a.control_points(), b.control_points());
    let (wa, wb) = (a.weights(), b.weights());
    if a.degree() != b.degree()
        || ka.len() != kb.len()
        || pa.len() != pb.len()
        || wa.len() != wb.len()
    {
        return false;
    }
    let forward = ka
        .iter()
        .zip(&kb)
        .all(|(x, y)| (x - y).abs() <= knot_tolerance)
        && wa.iter().zip(wb).all(|(x, y)| x.to_bits() == y.to_bits())
        && pa
            .iter()
            .zip(pb)
            .all(|(&x, &y)| close_point(x, y, tolerance));
    forward
        || (ka
            .iter()
            .rev()
            .zip(&kb)
            .all(|(x, y)| ((1.0 - x) - y).abs() <= knot_tolerance)
            && wa
                .iter()
                .rev()
                .zip(wb)
                .all(|(x, y)| x.to_bits() == y.to_bits())
            && pa
                .iter()
                .rev()
                .zip(pb)
                .all(|(&x, &y)| close_point(x, y, tolerance)))
}

/// `edge`, over `range`, traces `iso` whole, either way round.
fn traces_whole(iso: &NurbsCurve, edge: &NurbsCurve, range: (f64, f64), tolerance: f64) -> bool {
    let whole = edge.domain();
    let eps = 128.0 * f64::EPSILON * whole.0.abs().max(whole.1.abs()).max(1.0);
    let covers = (range.0.min(range.1) - whole.0).abs() <= eps
        && (range.0.max(range.1) - whole.1).abs() <= eps;
    covers && same_image(iso, edge, tolerance)
}

/// A band closed in exactly one parameter direction (an in-place helical
/// sweep of a circle, a full-turn swept or lofted wall): each end of the open
/// direction is one closed rim edge tracing that end's iso curve whole, and
/// the band closes on one seam edge, used once each way, tracing the closing
/// iso curve whole. Rims are circle edges converted over their own full-turn
/// domain or NURBS edges, compared as [`ruled_full_turn_is_complete`] does;
/// a seam is a NURBS edge or a `Line` along a straight seam. Nothing here
/// samples or projects.
pub(super) fn periodic_band_is_complete(
    topo: &Topology,
    face: FaceId,
    s: &NurbsSurface,
) -> Result<bool, CheckError> {
    let f = topo.face(face)?;
    let points = s.control_points();
    let closed_u = s.is_periodic_u();
    if !f.inner_wires().is_empty()
        || closed_u == s.is_periodic_v()
        || s.degree_u() == 0
        || s.degree_v() == 0
        || points.len() < 2
        || points[0].len() < 2
        || !clamped(s.knots_u(), s.degree_u(), s.domain_u())
        || !clamped(s.knots_v(), s.degree_v(), s.domain_v())
    {
        return Ok(false);
    }
    let (m, n) = (points.len(), points[0].len());
    // `is_periodic_*` compares control points only. The seam is checked
    // against the carrier's first iso row, so its last must be the same curve:
    // the same weights too, or a seam of degree two or more opens a slit
    // between the two.
    let w = s.weights();
    let same = |a: f64, b: f64| (a - b).abs() <= 128.0 * f64::EPSILON * a.abs().max(b.abs());
    let closes = if closed_u {
        w[0].len() == w[m - 1].len() && w[0].iter().zip(&w[m - 1]).all(|(&a, &b)| same(a, b))
    } else {
        w.iter().all(|row| same(row[0], row[n - 1]))
    };
    if !closes {
        return Ok(false);
    }
    // Before any rim or seam is built: two rims and the seam twice make four
    // edge uses, each of a kind and size its part could be. Closed in `u`,
    // a rim runs along `u` (`degree_u`, `m` control points) and the seam
    // along `v` (`degree_v`, `n`); closed in `v`, the other way round. A line
    // can only be a two-point degree-one seam, a circle only a quadratic rim.
    let (rim_shape, seam_shape) = if closed_u {
        ((s.degree_u(), m), (s.degree_v(), n))
    } else {
        ((s.degree_v(), n), (s.degree_u(), m))
    };
    let wire = topo.wire(f.outer_wire())?;
    if wire.edges().len() != 4 {
        return Ok(false);
    }
    for oe in wire.edges() {
        let e = topo.edge(oe.edge())?;
        let fits = match e.curve() {
            EdgeCurve::NurbsCurve(c) => {
                let shape = (c.degree(), c.control_points().len());
                if e.start() == e.end() {
                    shape == rim_shape
                } else {
                    shape == seam_shape
                }
            }
            EdgeCurve::Line => seam_shape == (1, 2),
            EdgeCurve::Circle(_) => rim_shape.0 == 2,
            EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => false,
        };
        if !fits {
            return Ok(false);
        }
    }
    let weights = s.weights();
    let magnitude = points
        .iter()
        .flatten()
        .map(|p| p.x().abs().max(p.y().abs()).max(p.z().abs()))
        .fold(1.0_f64, f64::max);
    let tolerance = (128.0 * f64::EPSILON * magnitude).min(1e-7);
    let row = |i: usize| {
        NurbsCurve::new(
            s.degree_v(),
            s.knots_v().to_vec(),
            points[i].clone(),
            weights[i].clone(),
        )
    };
    let column = |j: usize| {
        NurbsCurve::new(
            s.degree_u(),
            s.knots_u().to_vec(),
            points.iter().map(|r| r[j]).collect(),
            weights.iter().map(|r| r[j]).collect(),
        )
    };
    // Closed in u: the rims are the columns at the ends of v, the seam the
    // row at u's start (which, closed, is also the row at its end).
    let (rims, seam) = if closed_u {
        ([column(0)?, column(n - 1)?], row(0)?)
    } else {
        ([row(0)?, row(m - 1)?], column(0)?)
    };
    if remus_topology::validation::validate_wire_closed(wire, topo).is_err() {
        return Ok(false);
    }
    let turn = std::f64::consts::TAU;
    let mut rim_uses = [0_usize; 2];
    let mut seam_uses = Vec::with_capacity(2);
    for oe in wire.edges() {
        let e = topo.edge(oe.edge())?;
        let start = topo.vertex(e.start())?.point();
        let end = topo.vertex(e.end())?.point();
        if matches!(e.curve(), EdgeCurve::Line) {
            if !line_traces_iso(&seam, start, end, tolerance) {
                return Ok(false);
            }
            seam_uses.push((oe.edge(), oe.is_forward()));
            continue;
        }
        let Ok(range) = e.strict_domain() else {
            return Ok(false);
        };
        let rim = match e.curve() {
            EdgeCurve::Circle(circle) => {
                if e.start() != e.end()
                    || ((range.1 - range.0).abs() - turn).abs() > 128.0 * f64::EPSILON * turn
                {
                    return Ok(false);
                }
                let Ok(converted) =
                    remus_geometry::convert::circle_to_nurbs(circle, range.0, range.1)
                else {
                    return Ok(false);
                };
                rims.iter()
                    .position(|rim| same_image(rim, &converted, tolerance))
            }
            EdgeCurve::NurbsCurve(curve) => {
                if e.start() == e.end() {
                    rims.iter()
                        .position(|rim| traces_whole(rim, curve, range, tolerance))
                } else {
                    if !traces_whole(&seam, curve, range, tolerance) {
                        return Ok(false);
                    }
                    seam_uses.push((oe.edge(), oe.is_forward()));
                    continue;
                }
            }
            EdgeCurve::Line
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => None,
        };
        let Some(rim) = rim else {
            return Ok(false);
        };
        rim_uses[rim] += 1;
    }
    Ok(rim_uses == [1, 1]
        && matches!(
            seam_uses.as_slice(),
            [(first, first_forward), (second, second_forward)]
                if first == second && first_forward != second_forward
        ))
}

/// Complete side coverage is a domain witness; no sampled projection decides it.
pub(super) fn is_complete(
    topo: &Topology,
    face: FaceId,
    s: &NurbsSurface,
) -> Result<bool, CheckError> {
    if s.degree_u() == 1 {
        return ruled_full_turn_is_complete(topo, face, s);
    }
    let f = topo.face(face)?;
    if !f.inner_wires().is_empty()
        || s.degree_u() != 2
        || s.degree_v() == 0
        || s.control_points().len() != 3
        || s.control_points()[0].len() < 2
        || !clamped(s.knots_u(), 2, s.domain_u())
        || !clamped(s.knots_v(), s.degree_v(), s.domain_v())
    {
        return Ok(false);
    }
    let points = s.control_points();
    let weights = s.weights();
    let n = points[0].len();
    let wire = topo.wire(f.outer_wire())?;
    // A thin lune can look periodic at the linear tolerance. Only
    // distinct rows with both ends collapsed to distinct points can
    // override that heuristic, and both whole rows must match exactly.
    let polar = wire.edges().len() == 2
        && s.degree_v() == 2
        && points[0] != points[2]
        && points[0][0] != points[0][n - 1]
        && points
            .iter()
            .all(|row| row[0] == points[0][0] && row[n - 1] == points[0][n - 1]);
    // A full biquadratic triangle has two meridians and one
    // transverse edge. A constant last column needs no fourth edge.
    let tip = wire.edges().len() == 3
        && s.degree_v() == 2
        && n == 3
        && points.iter().all(|row| row[2] == points[0][2])
        && points[0][0] != points[2][0];
    if !polar && s.is_periodic_u() {
        return Ok(false);
    }
    let magnitude = points
        .iter()
        .flatten()
        .map(|p| p.x().abs().max(p.y().abs()).max(p.z().abs()))
        .fold(1.0_f64, f64::max);
    let tolerance = (128.0 * f64::EPSILON * magnitude).min(1e-7);
    let iso = [
        NurbsCurve::new(
            s.degree_v(),
            s.knots_v().to_vec(),
            points[0].clone(),
            weights[0].clone(),
        )?,
        NurbsCurve::new(
            s.degree_v(),
            s.knots_v().to_vec(),
            points[2].clone(),
            weights[2].clone(),
        )?,
        NurbsCurve::new(
            2,
            s.knots_u().to_vec(),
            points.iter().map(|r| r[0]).collect(),
            weights.iter().map(|r| r[0]).collect(),
        )?,
        NurbsCurve::new(
            2,
            s.knots_u().to_vec(),
            points.iter().map(|r| r[n - 1]).collect(),
            weights.iter().map(|r| r[n - 1]).collect(),
        )?,
    ];
    let mut coverage: [Vec<(f64, f64)>; 4] = std::array::from_fn(|_| Vec::new());
    if remus_topology::validation::validate_wire_closed(wire, topo).is_err() {
        return Ok(false);
    }
    for oe in wire.edges() {
        let e = topo.edge(oe.edge())?;
        let Ok(range) = e.strict_domain() else {
            return Ok(false);
        };
        let start = topo.vertex(e.start())?.point();
        let end = topo.vertex(e.end())?.point();
        if polar {
            let EdgeCurve::NurbsCurve(edge) = e.curve() else {
                return Ok(false);
            };
            let Some(side) = iso[..2].iter().position(|row| row == edge) else {
                return Ok(false);
            };
            let (a, b) = edge.domain();
            let (lo, hi) = (points[0][0], points[0][n - 1]);
            if !((range == (a, b) && start == lo && end == hi)
                || (range == (b, a) && start == hi && end == lo))
            {
                return Ok(false);
            }
            coverage[side].push((a, b));
            continue;
        }
        if !close_point(
            e.curve().evaluate_with_endpoints(range.0, start, end),
            start,
            tolerance,
        ) || !close_point(
            e.curve().evaluate_with_endpoints(range.1, start, end),
            end,
            tolerance,
        ) {
            return Ok(false);
        }
        let mut claims = Vec::new();
        for (side, curve) in iso.iter().enumerate() {
            match e.curve() {
                EdgeCurve::NurbsCurve(edge_curve) if same_curve(curve, edge_curve, tolerance) => {
                    let (a, b) = curve.domain();
                    let low = range.0.min(range.1);
                    let high = range.0.max(range.1);
                    if low >= a && high <= b && high > low {
                        claims.push((side, (low, high)));
                    }
                }
                EdgeCurve::Circle(circle)
                    if (side >= 2 || tip)
                        && circular_section_matches(curve, circle, range, tolerance) =>
                {
                    claims.push((side, curve.domain()));
                }
                EdgeCurve::Line
                    if tip
                        && side == 2
                        && curve.control_points()[1]
                            == points[0][0] + (points[2][0] - points[0][0]) * 0.5
                        && ((curve.control_points()[0] == start
                            && curve.control_points()[2] == end)
                            || (curve.control_points()[0] == end
                                && curve.control_points()[2] == start)) =>
                {
                    claims.push((side, curve.domain()));
                }
                EdgeCurve::Line
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => {}
            }
        }
        // A full-turn band (periodic in v) closes on one seam section: its
        // two v-boundaries are the same arc, and the seam edge's two uses
        // cover them one each.
        let claim = match claims.as_slice() {
            [only] => *only,
            [(2, first), (3, second)] if s.is_periodic_v() => {
                if coverage[2].is_empty() {
                    (2, *first)
                } else {
                    (3, *second)
                }
            }
            _ => return Ok(false),
        };
        coverage[claim.0].push(claim.1);
    }
    if tip {
        coverage[3].push(iso[3].domain());
    }
    if polar {
        return Ok(coverage[0] == [iso[0].domain()] && coverage[1] == [iso[1].domain()]);
    }
    for (side, spans) in coverage.iter_mut().enumerate() {
        spans.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        let domain = iso[side].domain();
        let mut end = domain.0;
        for &(a, b) in spans.iter() {
            if (a - end).abs() > 128.0 * f64::EPSILON * domain.1.abs().max(1.0) {
                return Ok(false);
            }
            end = b;
        }
        if spans.is_empty()
            || (end - domain.1).abs() > 128.0 * f64::EPSILON * domain.1.abs().max(1.0)
        {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    #![allow(
        clippy::unwrap_used,
        clippy::expect_used,
        clippy::panic,
        clippy::cast_precision_loss
    )]
    use super::*;
    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;
    use remus_topology::edge::Edge;
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    #[test]
    fn close_meridians_at_large_coordinates_need_distinct_exact_rows() {
        // Quarter turn of a radius-five segment with a 1e-8 sagitta.
        // Its two meridians are closer than both the periodicity and
        // translated control-point thresholds.
        let mut t = Topology::new();
        let h = 1e-8_f64;
        let w = 1. - h / 5.;
        let half_chord = (h * (10. - h)).sqrt();
        let mid = Point3::new(0., 0., 1e8);
        let dz = Vec3::new(0., 0., half_chord);
        let (lo, hi) = (mid - dz, mid + dz);
        let a = t.add_vertex(Vertex::new(lo, 1e-7));
        let b = t.add_vertex(Vertex::new(hi, 1e-7));
        let knots = vec![0., 0., 0., 1., 1., 1.];
        let r = h * (1. + w) / w;
        let q = std::f64::consts::FRAC_1_SQRT_2;
        let points = vec![
            vec![lo, mid + Vec3::new(r, 0., 0.), hi],
            vec![lo, mid + Vec3::new(r, r, 0.), hi],
            vec![lo, mid + Vec3::new(0., r, 0.), hi],
        ];
        let weights = vec![1., w, 1.];
        let s = NurbsSurface::new(
            2,
            2,
            knots.clone(),
            knots.clone(),
            points.clone(),
            vec![weights.clone(), vec![q, q * w, q], weights.clone()],
        )
        .unwrap();
        let edge = |row: usize| {
            let curve =
                NurbsCurve::new(2, knots.clone(), points[row].clone(), weights.clone()).unwrap();
            let mut edge = Edge::new(a, b, EdgeCurve::NurbsCurve(curve));
            edge.set_trim(Some((0., 1.)));
            edge
        };
        let left = t.add_edge(edge(0));
        let right = t.add_edge(edge(2));
        let w = t.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(right, true),
                    OrientedEdge::new(left, false),
                ],
                true,
            )
            .unwrap(),
        );
        let f = t.add_face(Face::new(w, vec![], FaceSurface::Nurbs(s.clone())));
        assert!(s.is_periodic_u());
        assert!(is_complete(&t, f, &s).unwrap());
        *t.edge_mut(right).unwrap() = edge(1);
        assert!(!is_complete(&t, f, &s).unwrap());
        *t.edge_mut(right).unwrap() = edge(0);
        assert!(!is_complete(&t, f, &s).unwrap());
    }

    #[test]
    fn two_meridians_require_both_poles_and_the_full_span() {
        let mut t = Topology::new();
        let lo = Point3::new(0., 0., -1.);
        let hi = Point3::new(0., 0., 1.);
        let a = t.add_vertex(Vertex::new(lo, 1e-7));
        let b = t.add_vertex(Vertex::new(hi, 1e-7));
        let knots = vec![0., 0., 0., 1., 1., 1.];
        let points = vec![
            vec![lo, Point3::new(1., 0., 0.), hi],
            vec![lo, Point3::new(1., 1., 0.), hi],
            vec![lo, Point3::new(0., 1., 0.), hi],
        ];
        let surface = NurbsSurface::new(
            2,
            2,
            knots.clone(),
            knots.clone(),
            points.clone(),
            vec![vec![1.; 3]; 3],
        )
        .unwrap();
        let mut add = |i: usize| {
            let c = NurbsCurve::new(2, knots.clone(), points[i].clone(), vec![1.; 3]).unwrap();
            let mut edge = Edge::new(a, b, EdgeCurve::NurbsCurve(c));
            edge.set_trim(Some((0., 1.)));
            t.add_edge(edge)
        };
        let left = add(0);
        let right = add(2);
        let w = t.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(right, true),
                    OrientedEdge::new(left, false),
                ],
                true,
            )
            .unwrap(),
        );
        let f = t.add_face(Face::new(w, vec![], FaceSurface::Nurbs(surface.clone())));
        assert!(is_complete(&t, f, &surface).unwrap());
        for j in [0, 2] {
            let mut moved = points.clone();
            moved[1][j] = moved[1][j] + Vec3::new(1e-12, 0., 0.);
            assert!(!is_complete(&t, f, &surface.with_control_points(moved).unwrap()).unwrap());
        }
        t.edge_mut(right).unwrap().set_trim(Some((0., 0.9)));
        assert!(!is_complete(&t, f, &surface).unwrap());
    }

    fn quarter_cylinder(split: bool) -> (Topology, FaceId, NurbsSurface) {
        let mut t = Topology::new();
        let n = 514;
        let z = |j: usize| 4.0 * j as f64 / (n - 1) as f64;
        let cp = vec![
            (0..n).map(|j| Point3::new(2.0, 0.0, z(j))).collect(),
            (0..n).map(|j| Point3::new(2.0, 2.0, z(j))).collect(),
            (0..n).map(|j| Point3::new(0.0, 2.0, z(j))).collect(),
        ];
        let weights = vec![
            vec![1.0; n],
            vec![std::f64::consts::FRAC_1_SQRT_2; n],
            vec![1.0; n],
        ];
        let mut kv = vec![0.0, 0.0];
        kv.extend((1..n - 1).map(|j| j as f64 / (n - 1) as f64));
        kv.extend([1.0, 1.0]);
        let surface = NurbsSurface::new(
            2,
            1,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            kv.clone(),
            cp.clone(),
            weights.clone(),
        )
        .unwrap();
        let points = [
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(0.0, 2.0, 0.0),
            Point3::new(0.0, 2.0, 4.0),
            Point3::new(2.0, 0.0, 4.0),
        ];
        let v: Vec<_> = points
            .into_iter()
            .map(|p| t.add_vertex(Vertex::new(p, 1e-7)))
            .collect();
        let mut add = |a, b, curve, range| {
            let mut e = Edge::new(a, b, curve);
            e.set_trim(Some(range));
            t.add_edge(e)
        };
        let bottom = add(
            v[0],
            v[1],
            EdgeCurve::Circle(
                Circle3D::new_with_ref(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    2.0,
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
            ),
            (0.0, std::f64::consts::FRAC_PI_2),
        );
        let right = add(
            v[1],
            v[2],
            EdgeCurve::NurbsCurve(
                NurbsCurve::new(1, kv.clone(), cp[2].clone(), weights[2].clone()).unwrap(),
            ),
            (0.0, 1.0),
        );
        let top = add(
            v[3],
            v[2],
            EdgeCurve::Circle(
                Circle3D::new_with_ref(
                    Point3::new(0.0, 0.0, 4.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    2.0,
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
            ),
            (0.0, std::f64::consts::FRAC_PI_2),
        );
        let curve = NurbsCurve::new(1, kv, cp[0].clone(), weights[0].clone()).unwrap();
        let mut wire = vec![
            OrientedEdge::new(bottom, true),
            OrientedEdge::new(right, true),
            OrientedEdge::new(top, false),
        ];
        if split {
            let middle = t.add_vertex(Vertex::new(curve.evaluate(0.37), 1e-7));
            let mut a = Edge::new(v[0], middle, EdgeCurve::NurbsCurve(curve.clone()));
            a.set_trim(Some((0.0, 0.37)));
            let a = t.add_edge(a);
            let mut b = Edge::new(middle, v[3], EdgeCurve::NurbsCurve(curve));
            b.set_trim(Some((0.37, 1.0)));
            let b = t.add_edge(b);
            wire.extend([OrientedEdge::new(b, false), OrientedEdge::new(a, false)]);
        } else {
            let mut e = Edge::new(v[0], v[3], EdgeCurve::NurbsCurve(curve));
            e.set_trim(Some((0.0, 1.0)));
            wire.push(OrientedEdge::new(t.add_edge(e), false));
        }
        let wire = t.add_wire(Wire::new(wire, true).unwrap());
        let face = t.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone())));
        (t, face, surface)
    }

    #[test]
    fn dense_natural_rectangle_and_split_row_match_cylinder_area() {
        for split in [false, true] {
            let (t, face, s) = quarter_cylinder(split);
            assert!(is_complete(&t, face, &s).unwrap());
            let area = super::super::integrate_face_area(&t, face, 5).unwrap();
            assert!((area - 4.0 * std::f64::consts::PI).abs() < 1e-8, "{area}");
        }
    }

    #[test]
    fn holes_partial_sections_and_changed_row_carriers_decline() {
        let (mut t, face, s) = quarter_cylinder(false);
        let outer = t.face(face).unwrap().outer_wire();
        t.set_face_boundary_wires(face, outer, vec![outer]).unwrap();
        assert!(!is_complete(&t, face, &s).unwrap());
        t.set_face_boundary_wires(face, outer, vec![]).unwrap();
        let edge = t.wire(outer).unwrap().edges()[0].edge();
        t.edge_mut(edge)
            .unwrap()
            .set_trim(Some((0.1, std::f64::consts::FRAC_PI_2)));
        assert!(!is_complete(&t, face, &s).unwrap());
        let (t, face, s) = quarter_cylinder(false);
        let mut points = s.control_points().to_vec();
        points[0][2] = points[0][2] + Vec3::new(0.02, 0.0, 0.0);
        let changed = NurbsSurface::new(
            2,
            1,
            s.knots_u().to_vec(),
            s.knots_v().to_vec(),
            points,
            s.weights().to_vec(),
        )
        .unwrap();
        assert!(!is_complete(&t, face, &changed).unwrap());
    }

    /// The oblique circle loft band: rows are full turns of two parallel
    /// circles sharing a reference direction, closed on one straight seam.
    fn oblique_band(rim_range: (f64, f64)) -> (Topology, FaceId, NurbsSurface) {
        let mut t = Topology::new();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let lower = Circle3D::new_with_ref(Point3::new(0.0, 0.0, 0.0), z, 25.0, x).unwrap();
        let upper = Circle3D::new_with_ref(Point3::new(12.0, 0.0, 60.0), z, 10.0, x).unwrap();
        let turn = std::f64::consts::TAU;
        let rims = [&upper, &lower]
            .map(|c| remus_geometry::convert::circle_to_nurbs(c, 0.0, turn).unwrap());
        let surface = NurbsSurface::new(
            1,
            2,
            vec![0.0, 0.0, 1.0, 1.0],
            rims[0].knots().to_vec(),
            rims.iter().map(|r| r.control_points().to_vec()).collect(),
            rims.iter().map(|r| r.weights().to_vec()).collect(),
        )
        .unwrap();
        let low = t.add_vertex(Vertex::new(lower.evaluate(0.0), 1e-7));
        let high = t.add_vertex(Vertex::new(upper.evaluate(0.0), 1e-7));
        let mut ring = |v, c: &Circle3D, range| {
            let mut e = Edge::new(v, v, EdgeCurve::Circle(c.clone()));
            e.set_trim(Some(range));
            t.add_edge(e)
        };
        let bottom = ring(low, &lower, rim_range);
        let top = ring(high, &upper, (0.0, turn));
        let seam = t.add_edge(Edge::new(low, high, EdgeCurve::Line));
        let wire = t.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(bottom, true),
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(top, false),
                    OrientedEdge::new(seam, false),
                ],
                true,
            )
            .unwrap(),
        );
        let face = t.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone())));
        (t, face, surface)
    }

    #[test]
    fn ruled_full_turn_band_is_its_natural_rectangle() {
        let turn = std::f64::consts::TAU;
        let (t, face, s) = oblique_band((0.0, turn));
        assert!(is_complete(&t, face, &s).unwrap());

        // A rim that is not the row's whole turn is not a domain witness.
        let (t, face, s) = oblique_band((0.0, turn - 0.25));
        assert!(!is_complete(&t, face, &s).unwrap());

        // Rows that moved off the stored rims decline.
        let (t, face, s) = oblique_band((0.0, turn));
        let mut points = s.control_points().to_vec();
        points[1][3] = points[1][3] + Vec3::new(0.0, 0.0, 0.01);
        let changed = NurbsSurface::new(
            1,
            2,
            s.knots_u().to_vec(),
            s.knots_v().to_vec(),
            points,
            s.weights().to_vec(),
        )
        .unwrap();
        assert!(!is_complete(&t, face, &changed).unwrap());

        // A hole leaves the rectangle incomplete.
        let (mut t, face, s) = oblique_band((0.0, turn));
        let outer = t.face(face).unwrap().outer_wire();
        t.set_face_boundary_wires(face, outer, vec![outer]).unwrap();
        assert!(!is_complete(&t, face, &s).unwrap());
    }

    /// A straight cubic B-spline profile of `spans` spans along x (uneven
    /// speed, collinear control points), swept up z by `height`: a flat
    /// rectangle `length × height` stored as a degree-(3, 1) carrier bounded
    /// by its own four iso sides (two NURBS rows, two lines). `top_reversed`
    /// stores the top edge's curve traced the other way.
    fn straight_sheet(
        spans: usize,
        top_reversed: bool,
        top_range: (f64, f64),
    ) -> (Topology, FaceId, NurbsSurface, f64) {
        const HEIGHT: f64 = 2.5;
        let mut t = Topology::new();
        let n = spans + 3;
        let mut knots = vec![0.0; 4];
        knots.extend((1..spans).map(|i| (i as f64 / spans as f64).powf(1.3)));
        knots.extend([1.0; 4]);
        let xs: Vec<f64> = (0..n)
            .map(|i| 3.0 * (i as f64 / (n - 1) as f64).powi(2))
            .collect();
        let base: Vec<Point3> = xs.iter().map(|&x| Point3::new(x, 1.0, 0.0)).collect();
        let lift = |p: Point3| Point3::new(p.x(), p.y(), HEIGHT);
        let surface = NurbsSurface::new(
            3,
            1,
            knots.clone(),
            vec![0.0, 0.0, 1.0, 1.0],
            base.iter().map(|&p| vec![p, lift(p)]).collect(),
            vec![vec![1.0, 1.0]; n],
        )
        .unwrap();
        let bottom = NurbsCurve::new(3, knots.clone(), base.clone(), vec![1.0; n]).unwrap();
        let top = NurbsCurve::new(
            3,
            knots,
            base.iter().map(|&p| lift(p)).collect(),
            vec![1.0; n],
        )
        .unwrap();
        let corners = [
            bottom.evaluate(0.0),
            bottom.evaluate(1.0),
            top.evaluate(1.0),
            top.evaluate(top_range.0),
        ];
        let v: Vec<_> = corners
            .iter()
            .map(|&p| t.add_vertex(Vertex::new(p, 1e-7)))
            .collect();
        let mut bottom_edge = Edge::new(v[0], v[1], EdgeCurve::NurbsCurve(bottom));
        bottom_edge.set_trim(Some((0.0, 1.0)));
        let bottom_edge = t.add_edge(bottom_edge);
        // Stored either way round, the top edge runs from v[2] to v[3].
        let (top_curve, top_trim) = if top_reversed {
            (top.reversed(), (1.0 - top_range.1, 1.0 - top_range.0))
        } else {
            (top, top_range)
        };
        let (a, b) = if top_reversed {
            (v[2], v[3])
        } else {
            (v[3], v[2])
        };
        let mut top_edge = Edge::new(a, b, EdgeCurve::NurbsCurve(top_curve));
        top_edge.set_trim(Some(top_trim));
        let top_edge = t.add_edge(top_edge);
        let right = t.add_edge(Edge::new(v[1], v[2], EdgeCurve::Line));
        let left = t.add_edge(Edge::new(v[3], v[0], EdgeCurve::Line));
        let wire = t.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(bottom_edge, true),
                    OrientedEdge::new(right, true),
                    OrientedEdge::new(top_edge, top_reversed),
                    OrientedEdge::new(left, true),
                ],
                true,
            )
            .unwrap(),
        );
        let face = t.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone())));
        (t, face, surface, xs[n - 1] * HEIGHT)
    }

    #[test]
    fn iso_bounded_sheet_is_its_natural_rectangle_either_way_round() {
        for spans in [1, 7, 40] {
            for top_reversed in [false, true] {
                let (t, face, s, area) = straight_sheet(spans, top_reversed, (0.0, 1.0));
                assert!(!is_complete(&t, face, &s).unwrap());
                assert!(
                    iso_bounded_is_complete(&t, face, &s).unwrap(),
                    "{spans} spans, reversed {top_reversed}"
                );
                let measured = super::super::integrate_face_area(&t, face, 5).unwrap();
                assert!(
                    (measured - area).abs() <= 1e-12 * area,
                    "{spans} spans, reversed {top_reversed}: {measured} vs {area}"
                );
            }
        }
    }

    #[test]
    fn outer_iso_edges_finds_whole_and_partial_sides_either_way_round() {
        for top_reversed in [false, true] {
            // A top edge over part of its side is still straight in the
            // carrier's rectangle; the two lines are not NURBS edges.
            let (t, face, s, _) = straight_sheet(7, top_reversed, (0.1, 1.0));
            let wire = t.wire(t.face(face).unwrap().outer_wire()).unwrap();
            let nurbs: Vec<_> = wire
                .edges()
                .iter()
                .map(OrientedEdge::edge)
                .filter(|&e| matches!(t.edge(e).unwrap().curve(), EdgeCurve::NurbsCurve(_)))
                .collect();
            assert_eq!(nurbs.len(), 2);
            let found = outer_iso_edges(&t, face, &s).unwrap();
            assert_eq!(found.iter().map(|e| e.edge).collect::<Vec<_>>(), nurbs);
            // Each side's parameters at the edge's own ends: the bottom row
            // runs `u` from 0 to 1 at `v = 0`, the top one at `v = 1` from
            // 0.1, whichever way its curve is stored.
            for iso in &found {
                let edge = t.edge(iso.edge).unwrap();
                for (vertex, (u, v)) in [(edge.start(), iso.start), (edge.end(), iso.end)] {
                    let at = s.evaluate(u, v);
                    assert!((at - t.vertex(vertex).unwrap().point()).length() < 1e-12);
                }
            }
        }
        // A carrier whose bottom row moved off its edge keeps only the top.
        let (t, face, s, _) = straight_sheet(7, false, (0.0, 1.0));
        let mut points = s.control_points().to_vec();
        points[3][0] = points[3][0] + Vec3::new(0.0, 0.01, 0.0);
        let moved = NurbsSurface::new(
            3,
            1,
            s.knots_u().to_vec(),
            s.knots_v().to_vec(),
            points,
            s.weights().to_vec(),
        )
        .unwrap();
        assert_eq!(outer_iso_edges(&t, face, &moved).unwrap().len(), 1);
    }

    fn face_of(t: &mut Topology, s: &NurbsSurface, uses: Vec<OrientedEdge>) -> FaceId {
        let wire = t.add_wire(Wire::new(uses, true).unwrap());
        t.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(s.clone())))
    }

    /// An unclamped carrier's first control row is not its `u = u₀` iso
    /// curve, so an edge equal to it is not straight in the carrier's
    /// parameters. Here the row is `C(v) = (k v², v)` on a flat uniform cubic
    /// carrier, bounding the region `x ∈ [k y², ½]`, `y ∈ [0, 1]` of area
    /// `½ − k/3`; laid down as a chord, it read about 0.347 (review of the
    /// chord change).
    #[test]
    fn unclamped_rows_are_not_chords() {
        let k = 114.0 / 383.0;
        let (a, b, q) = ([0.0, -1.0, 1.0, 0.0], [1.0, 0.0, 0.0, 0.0], [0.0, 0.0, k]);
        let points: Vec<Vec<Point3>> = (0..4)
            .map(|i| {
                (0..3)
                    .map(|j| Point3::new(a[i] + b[i] * q[j], j as f64 / 2.0, 0.0))
                    .collect()
            })
            .collect();
        let s = NurbsSurface::new(
            3,
            2,
            vec![-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            points.clone(),
            vec![vec![1.0; 3]; 4],
        )
        .unwrap();
        let mut t = Topology::new();
        let row = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            points[0].clone(),
            vec![1.0; 3],
        )
        .unwrap();
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(k, 1.0, 0.0),
            Point3::new(0.5, 1.0, 0.0),
            Point3::new(0.5, 0.0, 0.0),
        ];
        let v: Vec<_> = corners
            .iter()
            .map(|&p| t.add_vertex(Vertex::new(p, 1e-7)))
            .collect();
        let mut left = Edge::new(v[0], v[1], EdgeCurve::NurbsCurve(row));
        left.set_trim(Some((0.0, 1.0)));
        let left = t.add_edge(left);
        let lines: Vec<_> = (1..4)
            .map(|i| t.add_edge(Edge::new(v[i], v[(i + 1) % 4], EdgeCurve::Line)))
            .collect();
        let mut uses = vec![OrientedEdge::new(left, true)];
        uses.extend(lines.iter().map(|&e| OrientedEdge::new(e, true)));
        let face = face_of(&mut t, &s, uses);
        assert!(outer_iso_edges(&t, face, &s).unwrap().is_empty());
        let area = super::super::integrate_face_area(&t, face, 5).unwrap();
        let exact = 0.5 - k / 3.0;
        assert!((area - exact).abs() < 1e-4 * exact, "{area} vs {exact}");
    }

    /// On `S(u, v) = (u v, v, 0)` the line `v = 0` collapses to the origin,
    /// inside the carrier's domain, where no side check sees it. The
    /// triangle from the origin up to `v = 1` between the rows `u = 0` and
    /// `u = 1` is the whole square `[0, 1]²` in `(u, v)`, of area ½. The
    /// origin projects to `u = 0`, so a chord along the `u = 1` row from it
    /// cut the square to a triangle and read ⅓ (review of the chord change).
    #[test]
    fn a_chord_needs_both_vertices_where_its_side_puts_them() {
        let rows = [
            vec![Point3::new(0.0, -1.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(-1.0, -1.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ];
        let s = NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![-1.0, -1.0, 1.0, 1.0],
            rows.to_vec(),
            vec![vec![1.0; 2]; 2],
        )
        .unwrap();
        let mut t = Topology::new();
        let apex = t.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let far = t.add_vertex(Vertex::new(Point3::new(1.0, 1.0, 0.0), 1e-7));
        let near = t.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), 1e-7));
        let row = |r: &Vec<Point3>| {
            NurbsCurve::new(1, vec![-1.0, -1.0, 1.0, 1.0], r.clone(), vec![1.0; 2]).unwrap()
        };
        let mut outer = Edge::new(apex, far, EdgeCurve::NurbsCurve(row(&rows[1])));
        outer.set_trim(Some((0.0, 1.0)));
        let outer = t.add_edge(outer);
        let top = t.add_edge(Edge::new(far, near, EdgeCurve::Line));
        let mut inner = Edge::new(apex, near, EdgeCurve::NurbsCurve(row(&rows[0])));
        inner.set_trim(Some((0.0, 1.0)));
        let inner = t.add_edge(inner);
        let face = face_of(
            &mut t,
            &s,
            vec![
                OrientedEdge::new(outer, true),
                OrientedEdge::new(top, true),
                OrientedEdge::new(inner, false),
            ],
        );
        // Both rows are iso sides; the projection check is what keeps the
        // one whose vertex sits on the collapsed line from being a chord.
        assert_eq!(outer_iso_edges(&t, face, &s).unwrap().len(), 2);
        let area = super::super::integrate_face_area(&t, face, 5).unwrap();
        assert!((area - 0.5).abs() < 1e-4, "{area}");
    }

    #[test]
    fn iso_bounded_declines_partial_sides_holes_and_moved_carriers() {
        // A top edge stopping short of the side's end leaves the rectangle
        // incomplete, either way round.
        for top_reversed in [false, true] {
            let (t, face, s, _) = straight_sheet(7, top_reversed, (0.1, 1.0));
            assert!(!iso_bounded_is_complete(&t, face, &s).unwrap());
        }
        // A hole.
        let (mut t, face, s, _) = straight_sheet(7, false, (0.0, 1.0));
        let outer = t.face(face).unwrap().outer_wire();
        t.set_face_boundary_wires(face, outer, vec![outer]).unwrap();
        assert!(!iso_bounded_is_complete(&t, face, &s).unwrap());
        // A carrier whose bottom row moved off the stored edge.
        let (t, face, s, _) = straight_sheet(7, false, (0.0, 1.0));
        let mut points = s.control_points().to_vec();
        points[3][0] = points[3][0] + Vec3::new(0.0, 0.01, 0.0);
        let moved = NurbsSurface::new(
            3,
            1,
            s.knots_u().to_vec(),
            s.knots_v().to_vec(),
            points,
            s.weights().to_vec(),
        )
        .unwrap();
        assert!(!iso_bounded_is_complete(&t, face, &moved).unwrap());
    }

    /// A radius-2 cylinder wall of height 3 stored as a degree-(2, 1) carrier
    /// closed in `u` (the circle's rows) and bounded by two whole circle rims
    /// and one straight seam used each way. The rims are converted over
    /// `[0, 2π]` but the carrier's `u` knots run over `[0, 1]`.
    fn closed_band(rim_range: (f64, f64)) -> (Topology, FaceId, NurbsSurface) {
        let mut t = Topology::new();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let lower = Circle3D::new_with_ref(Point3::new(0.0, 0.0, 0.0), z, 2.0, x).unwrap();
        let upper = Circle3D::new_with_ref(Point3::new(0.0, 0.0, 3.0), z, 2.0, x).unwrap();
        let turn = std::f64::consts::TAU;
        let rims = [&lower, &upper]
            .map(|c| remus_geometry::convert::circle_to_nurbs(c, 0.0, turn).unwrap());
        let k = rims[0].knots();
        let span = k[k.len() - 1] - k[0];
        let surface = NurbsSurface::new(
            2,
            1,
            k.iter().map(|x| (x - k[0]) / span).collect(),
            vec![0.0, 0.0, 1.0, 1.0],
            (0..rims[0].control_points().len())
                .map(|i| vec![rims[0].control_points()[i], rims[1].control_points()[i]])
                .collect(),
            (0..rims[0].weights().len())
                .map(|i| vec![rims[0].weights()[i], rims[1].weights()[i]])
                .collect(),
        )
        .unwrap();
        let low = t.add_vertex(Vertex::new(lower.evaluate(0.0), 1e-7));
        let high = t.add_vertex(Vertex::new(upper.evaluate(0.0), 1e-7));
        let mut ring = |v, c: &Circle3D, range| {
            let mut e = Edge::new(v, v, EdgeCurve::Circle(c.clone()));
            e.set_trim(Some(range));
            t.add_edge(e)
        };
        let bottom = ring(low, &lower, rim_range);
        let top = ring(high, &upper, (0.0, turn));
        let seam = t.add_edge(Edge::new(low, high, EdgeCurve::Line));
        let wire = t.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(bottom, true),
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(top, false),
                    OrientedEdge::new(seam, false),
                ],
                true,
            )
            .unwrap(),
        );
        let face = t.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone())));
        (t, face, surface)
    }

    #[test]
    fn closed_band_is_its_natural_rectangle() {
        let turn = std::f64::consts::TAU;
        let (t, face, s) = closed_band((0.0, turn));
        assert!(s.is_periodic_u() && !s.is_periodic_v());
        assert!(!is_complete(&t, face, &s).unwrap());
        assert!(periodic_band_is_complete(&t, face, &s).unwrap());
        let area = super::super::integrate_face_area(&t, face, 5).unwrap();
        let exact = 2.0 * std::f64::consts::PI * 2.0 * 3.0;
        assert!((area - exact).abs() <= 1e-9 * exact, "{area} vs {exact}");
    }

    #[test]
    fn closed_band_declines_partial_rims_holes_and_moved_carriers() {
        let turn = std::f64::consts::TAU;
        let (t, face, s) = closed_band((0.0, turn - 0.25));
        assert!(!periodic_band_is_complete(&t, face, &s).unwrap());

        let (mut t, face, s) = closed_band((0.0, turn));
        let outer = t.face(face).unwrap().outer_wire();
        t.set_face_boundary_wires(face, outer, vec![outer]).unwrap();
        assert!(!periodic_band_is_complete(&t, face, &s).unwrap());

        let (t, face, s) = closed_band((0.0, turn));
        let mut points = s.control_points().to_vec();
        points[4][1] = points[4][1] + Vec3::new(0.0, 0.0, 0.01);
        let moved = NurbsSurface::new(
            2,
            1,
            s.knots_u().to_vec(),
            s.knots_v().to_vec(),
            points,
            s.weights().to_vec(),
        )
        .unwrap();
        assert!(!periodic_band_is_complete(&t, face, &moved).unwrap());
    }

    /// A barrel wall closed in `u`: a degree-(2, 2) carrier whose rows run
    /// from a radius-2 circle at `z = 0` through a radius-2.5 control circle
    /// at `z = 1.5` to a radius-2 circle at `z = 3`, bounded by the two
    /// circles and one curved seam (the first row) used each way. `last_mid`
    /// scales the middle weight of the last row, which `is_periodic_u` (points
    /// only) does not see.
    fn barrel_band(last_mid: f64) -> (Topology, FaceId, NurbsSurface) {
        let mut t = Topology::new();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let turn = std::f64::consts::TAU;
        let circles = [(0.0, 2.0), (1.5, 2.5), (3.0, 2.0)]
            .map(|(h, r)| Circle3D::new_with_ref(Point3::new(0.0, 0.0, h), z, r, x).unwrap());
        let nets = circles
            .each_ref()
            .map(|c| remus_geometry::convert::circle_to_nurbs(c, 0.0, turn).unwrap());
        let m = nets[0].control_points().len();
        let mut weights: Vec<Vec<f64>> = nets[0].weights().iter().map(|&w| vec![w; 3]).collect();
        weights[m - 1][1] *= last_mid;
        let surface = NurbsSurface::new(
            2,
            2,
            nets[0].knots().to_vec(),
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            (0..m)
                .map(|i| nets.iter().map(|c| c.control_points()[i]).collect())
                .collect(),
            weights,
        )
        .unwrap();
        let seam_curve = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            nets.iter().map(|c| c.control_points()[0]).collect(),
            vec![nets[0].weights()[0]; 3],
        )
        .unwrap();
        let low = t.add_vertex(Vertex::new(circles[0].evaluate(0.0), 1e-7));
        let high = t.add_vertex(Vertex::new(circles[2].evaluate(0.0), 1e-7));
        let mut ring = |v, c: &Circle3D| {
            let mut e = Edge::new(v, v, EdgeCurve::Circle(c.clone()));
            e.set_trim(Some((0.0, turn)));
            t.add_edge(e)
        };
        let bottom = ring(low, &circles[0]);
        let top = ring(high, &circles[2]);
        let mut seam = Edge::new(low, high, EdgeCurve::NurbsCurve(seam_curve));
        seam.set_trim(Some((0.0, 1.0)));
        let seam = t.add_edge(seam);
        let wire = t.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(bottom, true),
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(top, false),
                    OrientedEdge::new(seam, false),
                ],
                true,
            )
            .unwrap(),
        );
        let face = t.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone())));
        (t, face, surface)
    }

    /// The last row of a closed band must be the first row's curve, weights
    /// included: with its control points equal but its middle weight doubled
    /// it bulges off the seam, so the band is open along a slit.
    #[test]
    fn closed_band_declines_a_last_row_with_other_weights() {
        let (t, face, s) = barrel_band(1.0);
        assert!(s.is_periodic_u() && !s.is_periodic_v());
        assert!(periodic_band_is_complete(&t, face, &s).unwrap());
        let (t, face, s) = barrel_band(2.0);
        assert!(s.is_periodic_u());
        let (u0, u1) = s.domain_u();
        let gap = s.evaluate(u0, 0.5) - s.evaluate(u1, 0.5);
        assert!(gap.length() > 0.05, "the slit opens: {gap:?}");
        assert!(!periodic_band_is_complete(&t, face, &s).unwrap());
    }
}
