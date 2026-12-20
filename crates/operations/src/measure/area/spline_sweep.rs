//! Native area of the walls made by `sweep_spline_path`, complete or with
//! their ends cut back by cap blends, and of the whole blend bands beside them.
//!
//! A cap round or chamfer trims the wall along a contact curve near one rim.
//! The carrier is unchanged, so the trimmed wall's area is the complete wall's
//! less the strip between that rim and the contact: by Green's theorem in the
//! carrier's parameters with `F(u, v) = ∫ |S_u × S_v| dv` from the rim, the
//! strip is `|∮ F du|` along the contact, whose feet are found by projection.
//! The blend band itself is certified as its carrier's whole rectangle.

use remus_check::properties::face_integrator::nurbs_face_is_full_turn_band;
use remus_math::nurbs::basis::ders_basis_funs_first_into;
use remus_math::nurbs::{
    DerivativeScratch, NurbsSurface, project_point_to_surface, project_point_to_surface_seeded,
};
use remus_math::quadrature::gauss_kronrod_points;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Vec3;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::wire::OrientedEdge;
use std::cmp::Ordering;
use std::f64::consts::TAU;

use remus_geometry::convert::{circle_to_nurbs, line_to_nurbs};

pub(super) fn area(topo: &Topology, faces: &[FaceId], deflection: f64) -> Option<f64> {
    if !(deflection.is_finite() && deflection > 0.) {
        return None;
    }
    let mut walls = Vec::new();
    let mut caps = Vec::new();
    let mut trimmed = Vec::new();
    let mut bands = Vec::new();
    for &id in faces {
        match topo.face(id).ok()?.surface() {
            FaceSurface::Plane { .. } => caps.push(id),
            FaceSurface::Nurbs(s) if complete(topo, id, s) => walls.push(s),
            FaceSurface::Nurbs(s) if matches!(s.degree_u(), 1 | 2) && s.degree_v() == 7 => {
                trimmed.push((id, s));
            }
            FaceSurface::Nurbs(s) if nurbs_face_is_full_turn_band(topo, id).ok()? => bands.push(s),
            FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_) => return None,
        }
    }
    // An uncut sweep has its two caps. Once a blend cuts a wall back, the
    // planar faces are whatever the blends and booleans left.
    if trimmed.is_empty() && (caps.len() != 2 || !bands.is_empty()) {
        return None;
    }
    let mut sum = 0.;
    for cap in caps {
        sum += super::face_area(topo, cap, deflection).ok()?;
    }
    for wall in walls {
        sum += wall_area(wall)?;
    }
    for (id, wall) in trimmed {
        sum += trimmed_wall_area(topo, id, wall)?;
    }
    for band in bands {
        sum += band_area(band)?;
    }
    sum.is_finite().then_some(sum)
}

// The constructor orders the sides as lower rim, right rail, upper rim
// backwards, left rail backwards. Compare the entire boundary curves, not
// just their vertices. A trimmed wall must keep the ordinary reading.
fn complete(topo: &Topology, id: FaceId, s: &NurbsSurface) -> bool {
    let Ok(face) = topo.face(id) else {
        return false;
    };
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    let [bottom, right, top, left] = wire.edges() else {
        return false;
    };
    if !septic_carrier(s)
        || !face.inner_wires().is_empty()
        || !wire.is_closed()
        || !bottom.is_forward()
        || !right.is_forward()
        || top.is_forward()
        || left.is_forward()
        || wire.edges().iter().any(|oe| {
            topo.pcurve_oriented(oe.edge(), id, oe.is_forward())
                .is_some()
        })
        || remus_topology::validation::validate_wire_closed(wire, topo).is_err()
    {
        return false;
    }
    let closed = left.edge() == right.edge();
    let points = s.control_points();
    let last = points[0].len() - 1;
    for (oe, i) in [(left, 0), (right, points.len() - 1)] {
        if rail_range(topo, oe, s, i) != Some(s.domain_v()) {
            return false;
        }
    }
    let rounding = rounding(s);
    [(bottom, 0), (top, last)]
        .into_iter()
        .all(|(oe, j)| rim_matches(topo, oe, s, j, closed, rounding))
}

// The transported frame is a chain of clamped septic Bézier spans, its
// weights constant along it.
fn septic_carrier(s: &NurbsSurface) -> bool {
    let kv = s.knots_v();
    let last = s.control_points()[0].len() - 1;
    matches!(s.degree_u(), 1 | 2)
        && s.degree_v() == 7
        && !s
            .weights()
            .iter()
            .any(|row| row.iter().any(|w| w.to_bits() != row[0].to_bits()))
        && s.domain_v() == (0., 1.)
        && kv.first() == Some(&0.)
        && kv.last() == Some(&1.)
        && (kv.len() - 2).is_multiple_of(7)
        && !kv[1..kv.len() - 1]
            .chunks_exact(7)
            .any(|block| block.iter().any(|k| k.to_bits() != block[0].to_bits()))
        && !(7..=last).step_by(7).any(|j| kv[j] >= kv[j + 1])
}

// The trim of an edge whose curve is the carrier's column `i`, the rail.
fn rail_range(
    topo: &Topology,
    oe: &OrientedEdge,
    s: &NurbsSurface,
    i: usize,
) -> Option<(f64, f64)> {
    let edge = topo.edge(oe.edge()).ok()?;
    let EdgeCurve::NurbsCurve(rail) = edge.curve() else {
        return None;
    };
    (rail.degree() == 7
        && rail.knots() == s.knots_v()
        && rail.control_points() == s.control_points()[i]
        && rail.weights() == s.weights()[i])
        .then(|| edge.trim())
        .flatten()
}

// The end cap applies the terminal rigid motion to the analytic arc.
// Converting that arc to poles commutes with placement up to rounding.
fn rounding(s: &NurbsSurface) -> f64 {
    let magnitude = s
        .control_points()
        .iter()
        .flatten()
        .flat_map(|p| p.0)
        .map(f64::abs)
        .fold(1., f64::max);
    (128. * f64::EPSILON * magnitude).min(1e-7)
}

// Whether the edge is the carrier's whole row `j`, run along increasing u.
fn rim_matches(
    topo: &Topology,
    oe: &OrientedEdge,
    s: &NurbsSurface,
    j: usize,
    closed: bool,
    rounding: f64,
) -> bool {
    let points = s.control_points();
    let Ok(edge) = topo.edge(oe.edge()) else {
        return false;
    };
    let (Ok(a), Ok(b), Ok(range)) = (
        topo.vertex(edge.start()),
        topo.vertex(edge.end()),
        edge.strict_domain(),
    ) else {
        return false;
    };
    if edge.is_closed() != closed {
        return false;
    }
    let (lo, hi) = range;
    let Ok(rim) = (match edge.curve() {
        EdgeCurve::Line => line_to_nurbs(a.point(), b.point()),
        EdgeCurve::Circle(c) if lo <= hi => circle_to_nurbs(c, lo, hi),
        EdgeCurve::Circle(c) => circle_to_nurbs(c, hi, lo).map(|rim| rim.reversed()),
        EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return false,
    }) else {
        return false;
    };
    // A closed edge's normalized knots are scaled to a full turn.
    let scale = if closed { TAU } else { 1. };
    rim.degree() == s.degree_u()
        && rim.knots().len() == s.knots_u().len()
        && rim
            .knots()
            .iter()
            .zip(s.knots_u())
            .all(|(&k, &u)| (k * scale).to_bits() == u.to_bits())
        && (a.point() - points[0][j]).length() <= rounding
        && (b.point() - points[points.len() - 1][j]).length() <= rounding
        && rim.control_points().iter().enumerate().all(|(i, &p)| {
            rim.weights()[i].to_bits() == s.weights()[i][j].to_bits()
                && (points[i][j] - p).length() <= rounding
        })
}

// `wall_area` reads each profile span as a line or as a rational quadratic
// Bézier with end weights one. A complete wall proves that through its rims;
// a wall cut back at both ends has to show it on the net.
fn profile_spans(s: &NurbsSurface) -> bool {
    let ku = s.knots_u();
    let weights = s.weights();
    let rows = weights.len();
    let (lo, hi) = s.domain_u();
    if lo.is_nan() || hi.is_nan() || lo >= hi {
        return false;
    }
    if s.degree_u() == 1 {
        // Equal weights make every span affine; simple knots keep it whole.
        return ku.len() == rows + 2
            && ku[1..=rows].windows(2).all(|k| k[0] < k[1])
            && weights
                .iter()
                .all(|row| row[0].to_bits() == weights[0][0].to_bits());
    }
    s.degree_u() == 2
        && rows % 2 == 1
        && ku.len() == rows + 3
        && ku[..3].iter().all(|k| k.to_bits() == ku[0].to_bits())
        && ku[rows..].iter().all(|k| k.to_bits() == ku[rows].to_bits())
        && ku[2..=rows].chunks_exact(2).all(|k| k[0] < k[1])
        && ku[3..rows]
            .chunks_exact(2)
            .all(|k| k[0].to_bits() == k[1].to_bits())
        && weights.iter().enumerate().all(|(i, row)| {
            if i % 2 == 0 {
                row[0].to_bits() == 1_f64.to_bits()
            } else {
                row[0].is_finite() && row[0] > 0.
            }
        })
}

// A wall of `sweep_spline_path` whose ends blends may have cut back. Its
// boundary is the two rail uses (one seam both ways round a closed profile)
// and a run between them at each end: the whole rim, or edges on the carrier
// that cross it once from rail to rail. The area is the complete wall's less
// each cut strip, by Green's theorem with the primitive `∫ J dv` taken from
// that strip's own rim, so only the strip is integrated along the contact.
fn trimmed_wall_area(topo: &Topology, id: FaceId, s: &NurbsSurface) -> Option<f64> {
    let face = topo.face(id).ok()?;
    let wire = topo.wire(face.outer_wire()).ok()?;
    let uses = wire.edges();
    if !septic_carrier(s)
        || !profile_spans(s)
        || !face.inner_wires().is_empty()
        || !wire.is_closed()
        || uses.iter().any(|oe| {
            topo.pcurve_oriented(oe.edge(), id, oe.is_forward())
                .is_some()
        })
        || remus_topology::validation::validate_wire_closed(wire, topo).is_err()
    {
        return None;
    }
    let points = s.control_points();
    let last = points[0].len() - 1;
    // Each rail use, the stretch of v it runs along the wire, and which
    // columns its curve is.
    let mut rails = Vec::new();
    for (k, oe) in uses.iter().enumerate() {
        let columns = [0, points.len() - 1].map(|i| rail_range(topo, oe, s, i));
        let Some((a, b)) = columns[0].or(columns[1]) else {
            continue;
        };
        if !(0. ..=1.).contains(&a)
            || !(0. ..=1.).contains(&b)
            || a.partial_cmp(&b) == Some(Ordering::Equal)
        {
            return None;
        }
        let run = if oe.is_forward() { (a, b) } else { (b, a) };
        rails.push((k, run, columns.map(|c| c.is_some())));
    }
    let [(k0, run0, at0), (k1, run1, at1)] = rails[..] else {
        return None;
    };
    // An open profile has a rail on each side; a closed one, its seam twice.
    let closed = at0 == [true, true];
    if closed != (at1 == [true, true])
        || (!closed && at0 == at1)
        || (closed && uses[k0].edge() != uses[k1].edge())
    {
        return None;
    }
    let runs: [Vec<OrientedEdge>; 2] = [
        uses[k0 + 1..k1].to_vec(),
        uses[k1 + 1..].iter().chain(&uses[..k0]).copied().collect(),
    ];
    // A run starts where the rail before it ends and ends where the rail
    // after it starts: at the top when the rail before it climbs.
    let meets = [[run0.1, run1.0], [run1.1, run0.0]];
    let tops = [run0.1 > run0.0, run1.1 > run1.0];
    if tops[0] == tops[1] || runs.iter().any(Vec::is_empty) {
        return None;
    }
    let wall = wall_area(s)?;
    let (u0, u1) = s.domain_u();
    let width = u1 - u0;
    let rounding = rounding(s);
    // The highest foot of a bottom contact and the lowest of a top one.
    let mut reach = [0., 1.];
    let mut travel = [0.; 2];
    let mut strips = [0.; 2];
    for (r, run) in runs.iter().enumerate() {
        let top = tops[r];
        let (row, rim) = if top { (last, 1.) } else { (0, 0.) };
        if let [only] = run[..]
            && rim_matches(topo, &only, s, row, closed, rounding)
        {
            if meets[r]
                .iter()
                .any(|m| m.partial_cmp(&rim) != Some(Ordering::Equal))
            {
                return None;
            }
            travel[r] = if only.is_forward() { width } else { -width };
            continue;
        }
        if meets[r].contains(&rim) {
            return None;
        }
        // Wire closure checks only the vertices. Also require the actual
        // oriented contact trims to join all the way from rail to rail.
        // On a closed wall both columns describe the same seam.
        let column = |at: [bool; 2]| if at[0] { u0 } else { u1 };
        let mut joint = s.evaluate(column([at0, at1][r]), meets[r][0]);
        let end = s.evaluate(column([at1, at0][r]), meets[r][1]);
        let mut previous = 0_f64;
        for oe in run {
            let edge = topo.edge(oe.edge()).ok()?;
            let EdgeCurve::NurbsCurve(c) = edge.curve() else {
                return None;
            };
            let (a, b) = edge.strict_domain().ok()?;
            let (start, finish) = if oe.is_forward() { (a, b) } else { (b, a) };
            let near = edge.tolerance().unwrap_or(Tolerance::new().linear);
            ((c.evaluate(start) - joint).length() <= near.max(previous)).then_some(())?;
            joint = c.evaluate(finish);
            previous = near;
            let [f, du] = contact(topo, oe, s, top, [1e-10 * wall, 1e-8 * width], &mut reach)?;
            strips[r] += f;
            travel[r] += du;
        }
        ((joint - end).length() <= previous).then_some(())?;
    }
    // Each run crosses the carrier once, the two in opposite senses, and the
    // strips stay apart.
    let sense = travel[usize::from(tops[0])].signum();
    if travel
        .iter()
        .any(|t| (t.abs() - width).abs() > 1e-3 * width)
        || travel[0] * travel[1] >= 0.
        || reach[0] >= reach[1]
    {
        return None;
    }
    let mut area = wall;
    for (r, strip) in strips.into_iter().enumerate() {
        // Against the wire's own sense, `F du` runs out along the bottom and
        // back along the top: the strip's area either way, never negative.
        let cut = if tops[r] {
            -sense * strip
        } else {
            sense * strip
        };
        if cut.is_nan() || cut < 0. {
            return None;
        }
        area -= cut;
    }
    (area.is_finite() && area > 0.).then_some(area)
}

// Along one oriented contact edge, `∫ F du` and `∫ du` in the wire's sense,
// `F(u, v)` the column integral of the Jacobian from the edge's own rim (v = 0
// at the bottom, v = 1 at the top) to its foot on the carrier. Each foot must
// lie within the edge's tolerance of the carrier and inside its v range.
fn contact(
    topo: &Topology,
    oe: &OrientedEdge,
    s: &NurbsSurface,
    top: bool,
    targets: [f64; 2],
    reach: &mut [f64; 2],
) -> Option<[f64; 2]> {
    let edge = topo.edge(oe.edge()).ok()?;
    let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
        return None;
    };
    let (a, b) = edge.strict_domain().ok()?;
    let (lo, hi) = (a.min(b), a.max(b));
    let sign = if (b > a) == oe.is_forward() { 1. } else { -1. };
    let near = edge.tolerance().unwrap_or(Tolerance::new().linear);
    let columns = breaks(s.knots_v(), s.domain_v());
    let mut seed = None;
    let mut scratch = DerivativeScratch::new();
    let mut table = vec![vec![Vec3::new(0., 0., 0.); 2]; 2];
    let mut budget = 1 << 22;
    let mut sum = [0.; 2];
    for span in breaks(curve.knots(), (lo, hi)).windows(2) {
        let share = (span[1] - span[0]) / (hi - lo);
        let part = integrate_signed(
            span[0],
            span[1],
            12,
            &mut budget,
            targets.map(|t| t * share),
            &mut |t, work| {
                let d = curve.derivatives(t, 1);
                let p = curve.evaluate(t);
                let foot = seed
                    .and_then(|from| project_point_to_surface_seeded(s, p, 1e-12, from).ok())
                    .filter(|f| f.distance <= near)
                    .or_else(|| project_point_to_surface(s, p, 1e-12).ok())?;
                if !(foot.distance <= near && foot.v > 0. && foot.v < 1.) {
                    return None;
                }
                seed = Some((foot.u, foot.v));
                if top {
                    reach[1] = foot.v.min(reach[1]);
                } else {
                    reach[0] = foot.v.max(reach[0]);
                }
                s.derivatives_into(foot.u, foot.v, 1, &mut scratch, &mut table);
                let (su, sv) = (table[1][0], table[0][1]);
                // The foot's speed in u, from the curve's velocity resolved
                // in the tangent plane.
                let (uu, uv, vv) = (su.dot(su), su.dot(sv), sv.dot(sv));
                let det = uu.mul_add(vv, -uv * uv);
                if det.is_nan() || det <= 0. {
                    return None;
                }
                let du = su.dot(d[1]).mul_add(vv, -sv.dot(d[1]) * uv) / det;
                let (from, to) = if top { (foot.v, 1.) } else { (0., foot.v) };
                let mut column = 0.;
                for piece in columns.windows(2) {
                    let (x, y) = (piece[0].max(from), piece[1].min(to));
                    if x < y {
                        column += integrate(x, y, 12, work, &mut |v, _| {
                            Some(jacobian(s, foot.u, v, &mut scratch, &mut table))
                        })?;
                    }
                }
                Some([column * du, du])
            },
        )?;
        sum = [sum[0] + part[0], sum[1] + part[1]];
    }
    Some(sum.map(|x| sign * x))
}

// A face certified as its carrier's whole parameter rectangle (a blend band
// closed round a rim), integrated span by span.
fn band_area(s: &NurbsSurface) -> Option<f64> {
    let mut scratch = DerivativeScratch::new();
    let mut table = vec![vec![Vec3::new(0., 0., 0.); 2]; 2];
    let mut budget = 1 << 22;
    let rows = breaks(s.knots_v(), s.domain_v());
    let mut sum = 0.;
    for us in breaks(s.knots_u(), s.domain_u()).windows(2) {
        for vs in rows.windows(2) {
            sum += integrate(us[0], us[1], 12, &mut budget, &mut |u, work| {
                integrate(vs[0], vs[1], 12, work, &mut |v, _| {
                    Some(jacobian(s, u, v, &mut scratch, &mut table))
                })
            })?;
        }
    }
    sum.is_finite().then_some(sum)
}

fn jacobian(
    s: &NurbsSurface,
    u: f64,
    v: f64,
    scratch: &mut DerivativeScratch,
    table: &mut [Vec<Vec3>],
) -> f64 {
    s.derivatives_into(u, v, 1, scratch, table);
    table[1][0].cross(table[0][1]).length()
}

// The distinct knots strictly inside `range`, with its ends.
fn breaks(knots: &[f64], (lo, hi): (f64, f64)) -> Vec<f64> {
    let mut out = vec![lo];
    out.extend(knots.iter().copied().filter(|&k| k > lo && k < hi));
    out.push(hi);
    out.dedup();
    out
}

// `integrate` for a pair of signed integrands, each to an absolute target
// shared out between the halves of a refined panel.
fn integrate_signed(
    a: f64,
    b: f64,
    depth: u8,
    budget: &mut usize,
    targets: [f64; 2],
    f: &mut impl FnMut(f64, &mut usize) -> Option<[f64; 2]>,
) -> Option<[f64; 2]> {
    *budget = budget.checked_sub(1)?;
    let rule = gauss_kronrod_points(7);
    let mid = a.midpoint(b);
    let half = (b - a) * 0.5;
    let (mut fine, mut coarse) = ([0.; 2], [0.; 2]);
    for (i, node) in rule.kronrod.iter().enumerate() {
        let value = f(half.mul_add(node.x, mid), budget)?;
        for k in 0..2 {
            fine[k] += node.w * value[k];
            if i % 2 == 1 {
                coarse[k] += rule.gauss[i / 2].w * value[k];
            }
        }
    }
    if !fine.iter().all(|x| x.is_finite()) {
        return None;
    }
    if (0..2).all(|k| ((fine[k] - coarse[k]) * half).abs() <= targets[k]) {
        return Some(fine.map(|x| x * half));
    }
    let next = depth.checked_sub(1)?;
    let halves = targets.map(|t| t * 0.5);
    let left = integrate_signed(a, mid, next, budget, halves, f)?;
    let right = integrate_signed(mid, b, next, budget, halves, f)?;
    Some([left[0] + right[0], left[1] + right[1]])
}

// Nested Gauss–Kronrod 7/15 on positive densities. The difference is an
// error estimate, not a proof. Refine each axis independently: rapid twist
// can put a sharp minimum inside a profile span on *every* path span.
fn integrate(
    a: f64,
    b: f64,
    depth: u8,
    budget: &mut usize,
    f: &mut impl FnMut(f64, &mut usize) -> Option<f64>,
) -> Option<f64> {
    *budget = budget.checked_sub(1)?;
    let rule = gauss_kronrod_points(7);
    let mid = a.midpoint(b);
    let half = (b - a) * 0.5;
    let (mut fine, mut coarse) = (0., 0.);
    for (i, node) in rule.kronrod.iter().enumerate() {
        let value = f(half.mul_add(node.x, mid), budget)?;
        fine += node.w * value;
        if i % 2 == 1 {
            coarse += rule.gauss[i / 2].w * value;
        }
    }
    if !fine.is_finite() {
        return None;
    }
    if (fine - coarse).abs() <= 1e-9 * fine {
        return Some(half * fine);
    }
    let next = depth.checked_sub(1)?;
    Some(integrate(a, mid, next, budget, f)? + integrate(mid, b, next, budget, f)?)
}

fn wall_area(s: &NurbsSurface) -> Option<f64> {
    let mut sum = 0.;
    // Bound all nested panels together, including rejected panels.
    let mut budget = 1 << 22;
    let degree = s.degree_u();
    // Each profile piece is either a line or a chain of rational quadratic
    // Bézier arcs. Integrate each span in its own unit parameter.
    for j in (7..s.control_points()[0].len()).step_by(7) {
        for i in (0..s.control_points().len() - 1).step_by(degree) {
            let origin = s.control_points()[i][j - 7];
            sum += integrate(
                s.knots_v()[j],
                s.knots_v()[j + 1],
                12,
                &mut budget,
                &mut |t, work| {
                    // Weights are constant along v. Contract the polynomial
                    // rows once per station, relative to a nearby pole.
                    let mut basis = [0.; 16];
                    ders_basis_funs_first_into(j, t, 7, s.knots_v(), &mut basis);
                    let zero = Vec3::new(0., 0., 0.);
                    let mut position = [zero; 3];
                    let mut velocity = [zero; 3];
                    for k in 0..=degree {
                        let row = &s.control_points()[i + k];
                        for l in 0..8 {
                            let delta = row[j - 7 + l] - origin;
                            position[k] += delta * basis[l];
                            velocity[k] += delta * basis[8 + l];
                        }
                    }
                    let [a, b, c] = position;
                    let [da, db, dc] = velocity;
                    if degree == 1 {
                        return integrate(0., 1., 12, work, &mut |x, _| {
                            Some((b - a).cross(da * (1. - x) + db * x).length())
                        });
                    }
                    // For weights (1,w,1), differentiate the rational Bézier
                    // as differences of poles. The denominators of the profile
                    // tangent and station velocity are W² and W, respectively.
                    let w = s.weights()[i + 1][0];
                    let ab = (b - a) * w;
                    let bc = (c - b) * w;
                    let ac = c - a;
                    integrate(0., 1., 12, work, &mut |x, _| {
                        let y = 1. - x;
                        let (xx, xy, yy) = (x * x, x * y, y * y);
                        let denom = yy + 2. * w * xy + xx;
                        let tangent = ab * yy + ac * xy + bc * xx;
                        let speed = da * yy + db * (2. * w * xy) + dc * xx;
                        Some(2. * tangent.cross(speed).length() / denom.powi(3))
                    })
                },
            )?;
        }
    }
    Some(sum)
}

#[cfg(test)]
mod tests;
