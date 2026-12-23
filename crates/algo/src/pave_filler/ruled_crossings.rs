//! Certified crossings of right ruled walls.
//!
//! A wall made by translating a planar profile `C(v)` along a direction `D`
//! square to the profile's plane (`extrude_preserving_curves`) is the net
//! `S(u, v) = C(v) + u D`: degree one in `u`, two rows of equal weights, the
//! second row the first moved by `D`. Two such walls with parallel rulings meet
//! only along rulings, over the points where their profiles cross in a plane
//! square to `D`; an edge lying in such a plane meets a wall only where it
//! crosses the wall's profile there. Both questions are crossings of two
//! planar rational Bézier curves, which [`planar_crossings`] answers with a
//! certificate or declines.
//!
//! # The certificate
//!
//! Both curves are cut into positive-weight Bézier windows and projected along
//! `D`. A window lies in the convex hull of its control points, and its
//! velocity in the cone spanned by the differences `P_j − P_i`, `i < j`, of
//! those points: for positive weights the numerator of the rational
//! derivative is `Σ_{i<j} w_i w_j B_i B_j (j − i) / (t (1 − t)) (P_j − P_i)`,
//! a nonnegative combination. A pair of windows is resolved when
//!
//! - their hulls are separated by more than the rounding guard: no crossing;
//! - or both cones are narrower than a half turn and disjoint even after
//!   turning one by a half turn. Two crossings `p ≠ q` would put `q − p` in
//!   both cones (each is the integral of a velocity), so the pair holds at
//!   most one; Newton's method from the windows' middles finds it, and a root
//!   it reaches inside both windows with a residual under the guard is kept.
//!
//! Any other pair is bisected; a pair that is still unresolved past the depth
//! or work budget declines the whole question (a tangency, an overlap or a
//! crossing too shallow for `f64`). Two kept roots that could be one root
//! found from neighbouring windows (their parameters within the error each
//! root's residual and certified crossing angle allow) are one only when the
//! cones over the union of their windows still certify at most one crossing;
//! otherwise the question declines. So a returned list holds every crossing,
//! each once.

// Comparisons written `!(a < b)` reject NaN with the failed order.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::f64::consts::PI;

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::curve_to_bezier_segments;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};

/// Pairs of windows examined before a question declines.
const MAX_PAIRS: usize = 1 << 17;
/// Bisections of one window before a question declines.
const MAX_DEPTH: u32 = 48;
/// Newton iterations on one certified pair.
const MAX_NEWTON: usize = 40;

/// A wall `S(u, v) = C(v) + u D` whose profile `C` lies in a plane square to
/// `D`.
#[derive(Debug, Clone)]
pub(crate) struct RightWall {
    /// The first row as a curve over the surface's `v` knots.
    pub(crate) profile: NurbsCurve,
    /// The second row, the profile moved along the wall.
    pub(crate) far_profile: NurbsCurve,
    /// Unit ruling direction, from the first row to the second.
    pub(crate) axis: Vec3,
    /// Height of the first row along `axis`.
    pub(crate) lo: f64,
    /// Height of the second row along `axis`.
    pub(crate) hi: f64,
    /// Bound on the rounding of every height read from the net.
    pub(crate) roundoff: f64,
}

/// Height of `p` along `axis`.
fn height(axis: Vec3, p: Point3) -> f64 {
    axis.dot(Vec3::new(p.x(), p.y(), p.z()))
}

/// Largest coordinate magnitude of `points`, at least one.
fn magnitude<'a>(points: impl IntoIterator<Item = &'a Point3>) -> f64 {
    points.into_iter().fold(1.0_f64, |m, p| {
        m.max(p.x().abs()).max(p.y().abs()).max(p.z().abs())
    })
}

/// Read `surface` as a right ruled wall, or `None`.
///
/// The net must be degree one in `u` over two rows with bitwise equal
/// weights, the second row the first moved by one vector `D` to within the
/// rounding of its coordinates, and the first row level along `D` to the same
/// rounding. Any other net, a vanishing `D` or a non-finite one, declines.
#[allow(clippy::float_cmp)] // Weight and knot identity are algebraic preconditions.
pub(crate) fn right_wall(surface: &NurbsSurface) -> Option<RightWall> {
    let points = surface.control_points();
    let weights = surface.weights();
    let knots = surface.knots_u();
    if surface.degree_u() != 1
        || points.len() != 2
        || weights.len() != 2
        || weights[0] != weights[1]
        || knots.len() != 4
        || knots[0] != knots[1]
        || knots[2] != knots[3]
        || knots[0] >= knots[2]
        || points[0].len() != points[1].len()
        || points[0].is_empty()
    {
        return None;
    }
    let scale = magnitude(points.iter().flatten());
    let roundoff = 64.0 * f64::EPSILON * scale;
    let offset = points[1][0] - points[0][0];
    let length = offset.length();
    if !scale.is_finite() || !length.is_finite() || length <= 1e6 * roundoff {
        return None;
    }
    if points[0]
        .iter()
        .zip(&points[1])
        .any(|(&a, &b)| ((b - a) - offset).length() > roundoff)
    {
        return None;
    }
    let axis = offset * (1.0 / length);
    let lo = height(axis, points[0][0]);
    if points[0]
        .iter()
        .any(|&p| (height(axis, p) - lo).abs() > roundoff)
    {
        return None;
    }
    let profile = NurbsCurve::new(
        surface.degree_v(),
        surface.knots_v().to_vec(),
        points[0].clone(),
        weights[0].clone(),
    )
    .ok()?;
    let far_profile = NurbsCurve::new(
        surface.degree_v(),
        surface.knots_v().to_vec(),
        points[1].clone(),
        weights[1].clone(),
    )
    .ok()?;
    if profile
        .weights()
        .iter()
        .any(|&w| !(w > 0.0 && w.is_finite()))
    {
        return None;
    }
    Some(RightWall {
        profile,
        far_profile,
        axis,
        lo,
        hi: lo + length,
        roundoff,
    })
}

/// Whether `curve` has `reference`'s degree, knots and weights and control
/// points within `roundoff` of its.
#[allow(clippy::float_cmp)] // Knot and weight identity are algebraic preconditions.
fn same_curve(curve: &NurbsCurve, reference: &NurbsCurve, roundoff: f64) -> bool {
    curve.degree() == reference.degree()
        && curve.knots() == reference.knots()
        && curve.weights() == reference.weights()
        && curve.control_points().len() == reference.control_points().len()
        && curve
            .control_points()
            .iter()
            .zip(reference.control_points())
            .all(|(&a, &b)| (a - b).length() <= roundoff)
}

/// Read face `fid` as a whole right ruled wall: its surface a [`RightWall`]
/// and its boundary exactly the net's rectangle — no inner wire, and an outer
/// wire of four edges: the two rows over the whole `v` domain and two lines
/// joining their ends along the rulings. Anything else is `None`, so a point
/// of the carrier inside the rectangle is a point of the face.
pub(crate) fn whole_right_wall(topo: &Topology, fid: FaceId, linear: f64) -> Option<RightWall> {
    let face = topo.face(fid).ok()?;
    let FaceSurface::Nurbs(surface) = face.surface() else {
        return None;
    };
    let wall = right_wall(surface)?;
    if !face.inner_wires().is_empty() {
        return None;
    }
    let wire = topo.wire(face.outer_wire()).ok()?;
    if wire.edges().len() != 4 {
        return None;
    }
    let domain = wall.profile.domain();
    let corners = [
        wall.profile.evaluate(domain.0),
        wall.profile.evaluate(domain.1),
        wall.far_profile.evaluate(domain.0),
        wall.far_profile.evaluate(domain.1),
    ];
    let near = |p: Point3, q: Point3| (p - q).length() <= linear;
    let (mut rows, mut lines) = ([false; 2], [false; 2]);
    for oriented in wire.edges() {
        let edge = topo.edge(oriented.edge()).ok()?;
        let start = topo.vertex(edge.start()).ok()?.point();
        let end = topo.vertex(edge.end()).ok()?.point();
        match edge.curve() {
            EdgeCurve::NurbsCurve(curve) => {
                let row = if same_curve(curve, &wall.profile, wall.roundoff) {
                    0
                } else if same_curve(curve, &wall.far_profile, wall.roundoff) {
                    1
                } else {
                    return None;
                };
                let (a, b) = edge.trim()?;
                // Exactly the carrier's own domain: a whole span, never a trim.
                #[allow(clippy::float_cmp)]
                let whole = (a == domain.0 && b == domain.1) || (a == domain.1 && b == domain.0);
                let (p, q) = (corners[2 * row], corners[2 * row + 1]);
                let ends = (near(start, p) && near(end, q)) || (near(start, q) && near(end, p));
                if !whole || !ends || rows[row] {
                    return None;
                }
                rows[row] = true;
            }
            EdgeCurve::Line => {
                let side = if (near(start, corners[0]) && near(end, corners[2]))
                    || (near(start, corners[2]) && near(end, corners[0]))
                {
                    0
                } else if (near(start, corners[1]) && near(end, corners[3]))
                    || (near(start, corners[3]) && near(end, corners[1]))
                {
                    1
                } else {
                    return None;
                };
                if lines[side] {
                    return None;
                }
                lines[side] = true;
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        }
    }
    (rows == [true; 2] && lines == [true; 2]).then_some(wall)
}

/// Height of a curve lying in a plane square to `axis`, or `None` when its
/// control points (a positive-weight curve lies in their hull) are not level
/// to within the rounding of their coordinates.
pub(crate) fn level_height(curve: &NurbsCurve, axis: Vec3) -> Option<(f64, f64)> {
    if curve.weights().iter().any(|&w| !(w > 0.0 && w.is_finite())) {
        return None;
    }
    let points = curve.control_points();
    let first = *points.first()?;
    let roundoff = 64.0 * f64::EPSILON * magnitude(points);
    let h = height(axis, first);
    points
        .iter()
        .all(|&p| (height(axis, p) - h).abs() <= roundoff)
        .then_some((h, roundoff))
}

/// Read level lines and spline edges in the same parameterization used to
/// clip the opposing wall against their cap in phase FF.
pub(crate) fn profile_crossings(
    curve: &EdgeCurve,
    start: Point3,
    end: Point3,
    range: (f64, f64),
    wall: &RightWall,
    margin: f64,
) -> Option<Vec<(f64, Point3)>> {
    let segment;
    let profile = match curve {
        EdgeCurve::Line => {
            segment = segment_curve(start, end)?;
            &segment
        }
        EdgeCurve::NurbsCurve(c) => c,
        EdgeCurve::Circle(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Parabola(_)
        | EdgeCurve::Hyperbola(_) => return None,
    };
    edge_wall_crossings(profile, range, wall, margin)
}

/// Every crossing of a NURBS edge with a whole right wall, as `(t, point)`
/// on the edge over `(t0, t1)`: the wall is the cylinder over its profile
/// along its axis, so the edge crosses its carrier exactly where it crosses
/// the profile in plan, and the wall itself where that crossing's height lies
/// between the rows. A level edge is read at its one height (`Some` of none
/// when that is clear of the rows); any other edge crossing by crossing (see
/// [`oblique_edge_wall_crossings`]). `None` (the caller's general scan) when a
/// crossing lies within `margin` of a row's height or of the wall's side
/// rulings, or the crossings cannot be certified.
fn edge_wall_crossings(
    curve: &NurbsCurve,
    (t0, t1): (f64, f64),
    wall: &RightWall,
    margin: f64,
) -> Option<Vec<(f64, Point3)>> {
    let Some((h, roundoff)) = level_height(curve, wall.axis) else {
        return oblique_edge_wall_crossings(curve, (t0, t1), wall, margin);
    };
    let slack = margin + roundoff + wall.roundoff;
    if h < wall.lo - slack || h > wall.hi + slack {
        return Some(Vec::new());
    }
    if h <= wall.lo + slack || h >= wall.hi - slack {
        return None;
    }
    let found = planar_crossings(
        curve,
        (t0, t1),
        &wall.profile,
        wall.profile.domain(),
        wall.axis,
    )?;
    let (s0, s1) = wall.profile.domain();
    let (side0, side1) = (wall.profile.evaluate(s0), wall.profile.evaluate(s1));
    let mut out = Vec::with_capacity(found.len());
    for crossing in found {
        let on_profile = wall.profile.evaluate(crossing.s);
        let plan = |p: Point3| {
            let d = p - on_profile;
            (d - wall.axis * wall.axis.dot(d)).length()
        };
        if plan(side0) <= margin || plan(side1) <= margin {
            return None;
        }
        out.push((crossing.t, curve.evaluate(crossing.t)));
    }
    Some(out)
}

/// [`edge_wall_crossings`] for an edge that is not level along the wall:
/// every certified plan crossing of the edge with the profile, kept when its
/// height lies between the rows. `None` when a crossing's height lies within
/// `margin` (and rounding) of a row's, or its plan position within `margin` of
/// a side ruling, or the crossings cannot be certified.
fn oblique_edge_wall_crossings(
    curve: &NurbsCurve,
    range: (f64, f64),
    wall: &RightWall,
    margin: f64,
) -> Option<Vec<(f64, Point3)>> {
    if curve.weights().iter().any(|&w| !(w > 0.0 && w.is_finite())) {
        return None;
    }
    let roundoff = 64.0 * f64::EPSILON * magnitude(curve.control_points());
    let slack = margin + roundoff + wall.roundoff;
    let found = planar_crossings(
        curve,
        range,
        &wall.profile,
        wall.profile.domain(),
        wall.axis,
    )?;
    let (s0, s1) = wall.profile.domain();
    let sides = [wall.profile.evaluate(s0), wall.profile.evaluate(s1)];
    let mut out = Vec::with_capacity(found.len());
    for crossing in found {
        let point = curve.evaluate(crossing.t);
        let h = height(wall.axis, point);
        if h < wall.lo - slack || h > wall.hi + slack {
            continue;
        }
        if h <= wall.lo + slack || h >= wall.hi - slack {
            return None;
        }
        let on_profile = wall.profile.evaluate(crossing.s);
        if sides
            .iter()
            .any(|&q| plan_distance(wall.axis, q, on_profile) <= margin)
        {
            return None;
        }
        out.push((crossing.t, point));
    }
    Some(out)
}

/// The rulings two whole right walls with parallel axes share, as segment
/// ends: one at each crossing of their profiles, over the heights both walls
/// span. `Some` of none when those heights are apart by more than `margin`;
/// `None` (the caller's general intersection) when the axes are not parallel,
/// the walls only touch along a row, a crossing lies within `margin` of
/// either wall's side rulings, or the crossings cannot be certified.
pub(crate) fn parallel_wall_rulings(
    a: &RightWall,
    b: &RightWall,
    margin: f64,
) -> Option<Vec<(Point3, Point3)>> {
    if a.axis.cross(b.axis).length() > 1e-12 {
        return None;
    }
    // Both of `b`'s rows read along `a`'s axis, each level on it.
    let (near, near_round) = level_height(&b.profile, a.axis)?;
    let (far, far_round) = level_height(&b.far_profile, a.axis)?;
    let slack = margin + a.roundoff + near_round.max(far_round);
    let (lo, hi) = (a.lo.max(near.min(far)), a.hi.min(near.max(far)));
    if hi - lo < -slack {
        return Some(Vec::new());
    }
    if hi - lo <= slack {
        return None;
    }
    let found = planar_crossings(
        &a.profile,
        a.profile.domain(),
        &b.profile,
        b.profile.domain(),
        a.axis,
    )?;
    let plan = |axis: Vec3, p: Point3, q: Point3| {
        let d = p - q;
        (d - axis * axis.dot(d)).length()
    };
    let sides = |wall: &RightWall| {
        let (s0, s1) = wall.profile.domain();
        [wall.profile.evaluate(s0), wall.profile.evaluate(s1)]
    };
    let (sides_a, sides_b) = (sides(a), sides(b));
    let mut out = Vec::with_capacity(found.len());
    for crossing in found {
        let pa = a.profile.evaluate(crossing.t);
        let pb = b.profile.evaluate(crossing.s);
        if sides_a.iter().any(|&q| plan(a.axis, q, pa) <= margin)
            || sides_b.iter().any(|&q| plan(a.axis, q, pb) <= margin)
        {
            return None;
        }
        let at = height(a.axis, pa);
        out.push((pa + a.axis * (lo - at), pa + a.axis * (hi - at)));
    }
    Some(out)
}

/// The straight segment from `p` to `q` as a degree-one curve over `[0, 1]`.
pub(crate) fn segment_curve(p: Point3, q: Point3) -> Option<NurbsCurve> {
    NurbsCurve::new(1, vec![0.0, 0.0, 1.0, 1.0], vec![p, q], vec![1.0, 1.0]).ok()
}

/// Distance between `p` and `q` square to `axis`.
fn plan_distance(axis: Vec3, p: Point3, q: Point3) -> f64 {
    let d = p - q;
    (d - axis * axis.dot(d)).length()
}

/// The section of `wall` with a planar region square to its axis at height
/// `h`, bounded by `boundary` (every edge of every wire, each a curve over its
/// trim): the pieces of the wall's profile moved to that height that lie in
/// the region, as `(curve, range)`.
///
/// The profile leaves the region only where it crosses a boundary edge, so
/// its pieces between the certified crossings are each wholly in or out; the
/// middle of each is read by the parity of a ray's certified crossings with
/// the boundary. `None` (the caller's general intersection) when `h` is not
/// strictly between the wall's rows, an edge is not level at `h`, a crossing
/// lies within `margin` of a wall's side ruling or of a boundary vertex,
/// a kept ruling end lies within that margin of the boundary, or
/// any crossing cannot be certified.
pub(crate) fn level_region_sections(
    wall: &RightWall,
    h: f64,
    boundary: &[(NurbsCurve, (f64, f64))],
    margin: f64,
) -> Option<Vec<(NurbsCurve, (f64, f64))>> {
    if boundary.is_empty() {
        return None;
    }
    let mut slack = margin + wall.roundoff;
    let mut vertices = Vec::with_capacity(2 * boundary.len());
    for (curve, (t0, t1)) in boundary {
        let (at, roundoff) = level_height(curve, wall.axis)?;
        if (at - h).abs() > margin + roundoff + wall.roundoff {
            return None;
        }
        slack = slack.max(margin + roundoff + wall.roundoff);
        vertices.push(curve.evaluate(*t0));
        vertices.push(curve.evaluate(*t1));
    }
    if h <= wall.lo + slack || h >= wall.hi - slack {
        return None;
    }
    // Use the stored generator of each pole. Under rigid placement their
    // displacements can differ by an ulp. A single translated row would
    // no longer be the surface iso-curve replayed by the ray classifier.
    let u = (h - wall.lo) / (wall.hi - wall.lo);
    let level = NurbsCurve::new(
        wall.profile.degree(),
        wall.profile.knots().to_vec(),
        wall.profile
            .control_points()
            .iter()
            .zip(wall.far_profile.control_points())
            .map(|(&p, &q)| p + (q - p) * u)
            .collect(),
        wall.profile.weights().to_vec(),
    )
    .ok()?;
    let (s0, s1) = level.domain();
    let sides = [level.evaluate(s0), level.evaluate(s1)];
    let mut cuts = vec![s0, s1];
    for (curve, range) in boundary {
        for crossing in planar_crossings(&level, (s0, s1), curve, *range, wall.axis)? {
            let point = level.evaluate(crossing.t);
            if sides
                .iter()
                .chain(&vertices)
                .any(|&q| plan_distance(wall.axis, q, point) <= margin)
            {
                return None;
            }
            cuts.push(crossing.t);
        }
    }
    cuts.compact_sort_by(f64::total_cmp);
    let mut out = Vec::new();
    for pair in cuts.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        if !(a < b) {
            return None;
        }
        if region_holds(
            level.evaluate(f64::midpoint(a, b)),
            boundary,
            &vertices,
            wall.axis,
            margin,
        )? {
            // Only the first and last cuts are side rulings. A cap edge
            // can pass just beyond the ruling without crossing the profile.
            for (end, side, point) in [(a, s0, sides[0]), (b, s1, sides[1])] {
                if end.to_bits() == side.to_bits()
                    && !clear_in_plan(point, boundary, &vertices, wall.axis, margin)?
                {
                    return None;
                }
            }
            out.push((level.clone(), (a, b)));
        }
    }
    Some(out)
}

/// The section of `wall` with a planar region oblique to its axis: the plane
/// `normal · x = offset` (`normal` a unit vector) bounded by `boundary`
/// (every edge of every wire, each a curve over its trim and lying in the
/// plane), as `(curve, range)` pieces.
///
/// The plane meets the wall's carrier exactly in the profile projected onto
/// it along the axis: control points `P_i + D (offset − n · P_i) / (n · D)`
/// with the profile's own knots and weights, so the section shares the
/// profile's parameter. Its height on the wall is affine in its points, so it
/// enters and leaves the wall only where it crosses the plane's lines through
/// the two rows, and leaves the region only where it crosses a boundary
/// edge; both are crossings with the profile in plan (projected along the
/// axis, a bijection of the plane), the boundary ones the very crossings
/// phase EF certifies for those edges against this wall. The pieces between
/// those cuts are each wholly in or out, read at their middles: by height
/// between the rows and by the region's ray parity.
///
/// `None` (the caller's general intersection) when the plane is within about
/// a milliradian of square to the axis or of parallel to it, a boundary edge
/// leaves the plane, a cut lies within `margin` of a side ruling, a boundary
/// vertex or a row, a kept piece's end on a side ruling lies within `margin`
/// of a row or the boundary, or any crossing cannot be certified.
pub(crate) fn oblique_region_sections(
    wall: &RightWall,
    normal: Vec3,
    offset: f64,
    boundary: &[(NurbsCurve, (f64, f64))],
    margin: f64,
) -> Option<Vec<(NurbsCurve, (f64, f64))>> {
    let c = normal.dot(wall.axis);
    let sine_sq = c.mul_add(-c, 1.0);
    if boundary.is_empty() || !(c.abs() > 1e-3) || !(sine_sq > 1e-6) {
        return None;
    }
    let mut slack = margin + wall.roundoff;
    let mut vertices = Vec::with_capacity(2 * boundary.len());
    for (curve, (t0, t1)) in boundary {
        if curve.weights().iter().any(|&w| !(w > 0.0 && w.is_finite())) {
            return None;
        }
        let roundoff = 64.0 * f64::EPSILON * magnitude(curve.control_points());
        if curve
            .control_points()
            .iter()
            .any(|&p| (height(normal, p) - offset).abs() > margin + roundoff + wall.roundoff)
        {
            return None;
        }
        slack = slack.max(margin + roundoff + wall.roundoff);
        vertices.push(curve.evaluate(*t0));
        vertices.push(curve.evaluate(*t1));
    }
    let section = NurbsCurve::new(
        wall.profile.degree(),
        wall.profile.knots().to_vec(),
        wall.profile
            .control_points()
            .iter()
            .map(|&p| p + wall.axis * ((offset - height(normal, p)) / c))
            .collect(),
        wall.profile.weights().to_vec(),
    )
    .ok()?;
    let (s0, s1) = section.domain();
    let sides = [wall.profile.evaluate(s0), wall.profile.evaluate(s1)];
    let near_side = |s: f64| {
        let on_profile = wall.profile.evaluate(s);
        sides
            .iter()
            .any(|&q| plan_distance(wall.axis, q, on_profile) <= margin)
    };
    let near_vertex = |point: Point3| vertices.iter().any(|&q| (q - point).length() <= margin);
    let mut cuts = vec![s0, s1];
    // Where the section meets the rows: its crossings with the plane's lines
    // at the rows' heights, straight lines in plan.
    let along = normal.cross(wall.axis).normalize().ok()?;
    for row in [wall.lo, wall.hi] {
        let alpha = c.mul_add(-row, offset) / sine_sq;
        let beta = c.mul_add(-offset, row) / sine_sq;
        let foot = Point3::new(0.0, 0.0, 0.0) + normal * alpha + wall.axis * beta;
        let reach = 2.0
            * wall
                .profile
                .control_points()
                .iter()
                .map(|&q| plan_distance(wall.axis, q, foot))
                .fold(margin, f64::max);
        let line = segment_curve(foot - along * reach, foot + along * reach)?;
        for crossing in planar_crossings(&wall.profile, (s0, s1), &line, (0.0, 1.0), wall.axis)? {
            if near_side(crossing.t) || near_vertex(section.evaluate(crossing.t)) {
                return None;
            }
            cuts.push(crossing.t);
        }
    }
    // Where it meets the region's boundary, as phase EF reads each edge
    // against the wall.
    for (curve, range) in boundary {
        for crossing in planar_crossings(
            curve,
            *range,
            &wall.profile,
            wall.profile.domain(),
            wall.axis,
        )? {
            let point = section.evaluate(crossing.s);
            if near_side(crossing.s) || near_vertex(point) {
                return None;
            }
            let h = height(wall.axis, point);
            if (h - wall.lo).abs() <= slack || (h - wall.hi).abs() <= slack {
                return None;
            }
            cuts.push(crossing.s);
        }
    }
    cuts.compact_sort_by(f64::total_cmp);
    let mut out = Vec::new();
    for pair in cuts.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        if !(a < b) {
            return None;
        }
        let middle = section.evaluate(f64::midpoint(a, b));
        let h = height(wall.axis, middle);
        if h < wall.lo - slack || h > wall.hi + slack {
            continue;
        }
        if h <= wall.lo + slack || h >= wall.hi - slack {
            return None;
        }
        if region_holds(middle, boundary, &vertices, normal, margin)? {
            // A kept piece ending on a side ruling ends where no cut was
            // read: a row or boundary edge that meets the carrier just past
            // the ruling, outside the profile's domain, is missed by the
            // crossings above (and by phase EF), so the end must be clear
            // of both by the margin, or the pair is left to the general
            // intersection.
            for end in [a, b] {
                #[allow(clippy::float_cmp)] // The cut list holds `s0`, `s1` themselves.
                let on_side = end == s0 || end == s1;
                if on_side {
                    let point = section.evaluate(end);
                    let h = height(wall.axis, point);
                    let clear = h > wall.lo + slack
                        && h < wall.hi - slack
                        && clear_in_plan(point, boundary, &vertices, wall.axis, margin)?;
                    if !clear {
                        return None;
                    }
                }
            }
            out.push((section.clone(), (a, b)));
        }
    }
    Some(out)
}

/// Whether no point of `boundary` (each curve over its trim, with its trim
/// ends among `vertices`) lies within `margin` of `p` in plan along `axis`:
/// the square of half-width `margin` about `p` holds that disk, and a curve
/// meets the square only by crossing one of its sides or by holding a vertex
/// inside it. `None` when a side's crossings cannot be certified.
fn clear_in_plan(
    p: Point3,
    boundary: &[(NurbsCurve, (f64, f64))],
    vertices: &[Point3],
    axis: Vec3,
    margin: f64,
) -> Option<bool> {
    let (e1, e2) = frame(axis)?;
    if vertices.iter().any(|&q| {
        let d = q - p;
        e1.dot(d).abs() <= margin && e2.dot(d).abs() <= margin
    }) {
        return Some(false);
    }
    let corners = [
        p + e1 * margin + e2 * margin,
        p - e1 * margin + e2 * margin,
        p - e1 * margin - e2 * margin,
        p + e1 * margin - e2 * margin,
    ];
    for i in 0..4 {
        let side = segment_curve(corners[i], corners[(i + 1) % 4])?;
        for (curve, range) in boundary {
            if !planar_crossings(&side, (0.0, 1.0), curve, *range, axis)?.is_empty() {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// Whether `p`, in the plane of a level region, lies in it: the parity of a
/// ray's certified crossings with the boundary, read along the first of a few
/// directions whose ray crosses no edge within `margin` of `p` or of a
/// boundary vertex. `None` when no direction gives a certified count.
fn region_holds(
    p: Point3,
    boundary: &[(NurbsCurve, (f64, f64))],
    vertices: &[Point3],
    axis: Vec3,
    margin: f64,
) -> Option<bool> {
    let (e1, e2) = frame(axis)?;
    let reach = 2.0
        * boundary
            .iter()
            .flat_map(|(curve, _)| curve.control_points().iter())
            .map(|&q| plan_distance(axis, q, p))
            .fold(margin, f64::max);
    // Directions at irrational fractions of a turn, so no two coincide and
    // none follows the frame.
    'direction: for k in 1..=7_u32 {
        let angle = f64::from(k) * 0.618_033_988_749_894_9 * std::f64::consts::TAU;
        let ray = segment_curve(p, p + (e1 * angle.cos() + e2 * angle.sin()) * reach)?;
        let mut count = 0_usize;
        for (curve, range) in boundary {
            let Some(found) = planar_crossings(&ray, (0.0, 1.0), curve, *range, axis) else {
                continue 'direction;
            };
            for crossing in found {
                let point = ray.evaluate(crossing.t);
                if plan_distance(axis, point, p) <= margin
                    || vertices
                        .iter()
                        .any(|&q| plan_distance(axis, q, point) <= margin)
                {
                    continue 'direction;
                }
                count += 1;
            }
        }
        return Some(count % 2 == 1);
    }
    None
}

/// One crossing of two planar curves: its parameter on each.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct PlanarCrossing {
    /// Parameter on the first curve.
    pub(crate) t: f64,
    /// Parameter on the second curve.
    pub(crate) s: f64,
}

/// A homogeneous planar Bézier window `(w x, w y, w)` over curve parameters
/// `[lo, hi]`, in coordinates local to `origin` so that splitting rounds at
/// the window's own size, not at the part's.
#[derive(Debug, Clone)]
struct Window {
    origin: [f64; 2],
    cps: Vec<[f64; 3]>,
    lo: f64,
    hi: f64,
    depth: u32,
    /// Angular rounding inherited from the projection of the whole segment.
    base_pad: f64,
}

impl Window {
    /// Move the local origin to the first control point.
    fn recentred(mut self) -> Self {
        let o = dehom(self.cps[0]);
        for q in &mut self.cps {
            q[0] -= q[2] * o[0];
            q[1] -= q[2] * o[1];
        }
        self.origin = [self.origin[0] + o[0], self.origin[1] + o[1]];
        self
    }

    /// The two halves, each recentred.
    fn halves(&self) -> [Self; 2] {
        let (left, right) = split(&self.cps, 0.5);
        let mid = f64::midpoint(self.lo, self.hi);
        let half = |cps, lo, hi| {
            Self {
                origin: self.origin,
                cps,
                lo,
                hi,
                depth: self.depth + 1,
                base_pad: self.base_pad,
            }
            .recentred()
        };
        [half(left, self.lo, mid), half(right, mid, self.hi)]
    }

    /// Hull points in this window's local coordinates.
    fn points(&self) -> Vec<[f64; 2]> {
        self.cps.iter().map(|&p| dehom(p)).collect()
    }
}

fn lerp(a: [f64; 3], b: [f64; 3], s: f64) -> [f64; 3] {
    let r = 1.0 - s;
    [
        r * a[0] + s * b[0],
        r * a[1] + s * b[1],
        r * a[2] + s * b[2],
    ]
}

/// De Casteljau split of homogeneous control points at `s`.
fn split(cps: &[[f64; 3]], s: f64) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
    let n = cps.len();
    let mut level = cps.to_vec();
    let mut left = Vec::with_capacity(n);
    let mut right = Vec::with_capacity(n);
    left.push(level[0]);
    right.push(level[n - 1]);
    for k in 1..n {
        for i in 0..n - k {
            level[i] = lerp(level[i], level[i + 1], s);
        }
        left.push(level[0]);
        right.push(level[n - 1 - k]);
    }
    right.reverse();
    (left, right)
}

/// The control points over local `[a, b] ⊆ [0, 1]`.
fn sub(cps: &[[f64; 3]], a: f64, b: f64) -> Vec<[f64; 3]> {
    let upper = if b < 1.0 {
        split(cps, b).0
    } else {
        cps.to_vec()
    };
    if a > 0.0 {
        split(&upper, a / b).1
    } else {
        upper
    }
}

fn dehom(p: [f64; 3]) -> [f64; 2] {
    [p[0] / p[2], p[1] / p[2]]
}

/// Point and derivative of homogeneous control points at local `s`.
fn evaluate(cps: &[[f64; 3]], s: f64) -> ([f64; 2], [f64; 2]) {
    let n = cps.len();
    if n < 2 {
        return (dehom(cps[0]), [0.0, 0.0]);
    }
    let mut level = cps.to_vec();
    for k in 1..n - 1 {
        for i in 0..n - k {
            level[i] = lerp(level[i], level[i + 1], s);
        }
    }
    let (q0, q1) = (level[0], level[1]);
    let h = lerp(q0, q1, s);
    #[allow(clippy::cast_precision_loss)]
    let degree = (n - 1) as f64;
    let dh = [
        degree * (q1[0] - q0[0]),
        degree * (q1[1] - q0[1]),
        degree * (q1[2] - q0[2]),
    ];
    let c = [h[0] / h[2], h[1] / h[2]];
    let dc = [(dh[0] - c[0] * dh[2]) / h[2], (dh[1] - c[1] * dh[2]) / h[2]];
    (c, dc)
}

fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn norm(a: [f64; 2]) -> f64 {
    a[0].hypot(a[1])
}

/// An arc of directions: start angle and width, rounding included.
#[derive(Debug, Clone, Copy)]
struct Cone {
    start: f64,
    width: f64,
}

/// The velocity cone of a positive-weight window: the smallest arc holding
/// every `P_j − P_i`, `i < j`, of its local hull points, widened by their
/// rounding (`base_pad` from the projection, and a local term for rounding at
/// the window's own size). `None` when a difference is too short for its
/// direction to be read.
fn cone(points: &[[f64; 2]], base_pad: f64) -> Option<Cone> {
    let size = points
        .iter()
        .fold(0.0_f64, |m, p| m.max(p[0].abs()).max(p[1].abs()));
    let mut angles = Vec::with_capacity(points.len() * points.len() / 2);
    let mut pad = base_pad;
    for (i, p) in points.iter().enumerate() {
        for q in &points[i + 1..] {
            let d = [q[0] - p[0], q[1] - p[1]];
            let len = norm(d);
            if !(len > 1e-6 * size) {
                return None;
            }
            pad = pad.max(base_pad + 256.0 * f64::EPSILON * size / len);
            angles.push(d[1].atan2(d[0]));
        }
    }
    if angles.is_empty() {
        return None;
    }
    angles.compact_sort_unstable_by(f64::total_cmp);
    // The arc is the circle less its largest empty gap.
    let n = angles.len();
    let (mut gap, mut start) = (angles[0] + 2.0 * PI - angles[n - 1], angles[0]);
    for k in 1..n {
        let g = angles[k] - angles[k - 1];
        if g > gap {
            gap = g;
            start = angles[k];
        }
    }
    Some(Cone {
        start: start - pad,
        width: 2.0f64.mul_add(pad, 2.0 * PI - gap),
    })
}

/// The smallest arc holding both `a` and `b`, when it is under a half turn.
fn union(a: Cone, b: Cone) -> Option<Cone> {
    let rel = (b.start - a.start + PI).rem_euclid(2.0 * PI) - PI;
    let start = rel.min(0.0);
    let end = a.width.max(rel + b.width);
    let width = end - start;
    (width < PI).then_some(Cone {
        start: a.start + start,
        width,
    })
}

/// The angular gap by which `a` misses both `b` and `b` turned a half turn,
/// when both are narrower than a half turn and that gap is positive.
fn transversal_gap(a: Cone, b: Cone) -> Option<f64> {
    if !(a.width < PI && b.width < PI) {
        return None;
    }
    let x = (b.start - a.start).rem_euclid(PI);
    let gap = (x - a.width).min(PI - x - b.width);
    (gap > 0.0).then_some(gap)
}

/// Whether the hulls of `a` and `b` (one frame) are separated by more than
/// `guard`: an axis normal to a difference of two points of either set along
/// which the projections leave that gap.
fn separated(a: &[[f64; 2]], b: &[[f64; 2]], guard: f64) -> bool {
    let range = |pts: &[[f64; 2]], n: [f64; 2]| {
        pts.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                let x = n[0].mul_add(p[0], n[1] * p[1]);
                (lo.min(x), hi.max(x))
            })
    };
    let axes = |pts: &[[f64; 2]]| {
        let mut out = vec![[1.0, 0.0], [0.0, 1.0]];
        for (i, p) in pts.iter().enumerate() {
            for q in &pts[i + 1..] {
                out.push([p[1] - q[1], q[0] - p[0]]);
            }
        }
        out
    };
    axes(a).into_iter().chain(axes(b)).any(|n| {
        let len = norm(n);
        if !(len > 0.0) {
            return false;
        }
        let (alo, ahi) = range(a, n);
        let (blo, bhi) = range(b, n);
        guard.mul_add(len, ahi) < blo || guard.mul_add(len, bhi) < alo
    })
}

fn diameter(points: &[[f64; 2]]) -> f64 {
    let mut d = 0.0_f64;
    for (i, p) in points.iter().enumerate() {
        for q in &points[i + 1..] {
            d = d.max(norm([q[0] - p[0], q[1] - p[1]]));
        }
    }
    d
}

/// Orthonormal frame of the plane square to `axis`.
fn frame(axis: Vec3) -> Option<(Vec3, Vec3)> {
    let helper = if axis.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let e1 = axis.cross(helper).normalize().ok()?;
    let e2 = axis.cross(e1).normalize().ok()?;
    Some((e1, e2))
}

/// The positive-weight Bézier windows of `curve` over `range`, projected into
/// the plane `(origin, e1, e2)`.
fn windows(
    curve: &NurbsCurve,
    range: (f64, f64),
    origin: Point3,
    (e1, e2): (Vec3, Vec3),
    scale: f64,
) -> Option<Vec<Window>> {
    let (lo, hi) = (range.0.min(range.1), range.0.max(range.1));
    if !(lo < hi) {
        return None;
    }
    let mut out = Vec::new();
    for segment in curve_to_bezier_segments(curve).ok()? {
        let (a, b) = segment.domain();
        if b <= lo || a >= hi {
            continue;
        }
        if !(a < b) {
            return None;
        }
        let first = *segment.control_points().first()?;
        let mut cps = Vec::with_capacity(segment.control_points().len());
        for (&p, &w) in segment.control_points().iter().zip(segment.weights()) {
            if !(w > 0.0 && w.is_finite()) {
                return None;
            }
            let d = p - first;
            cps.push([d.dot(e1) * w, d.dot(e2) * w, w]);
        }
        let at = first - origin;
        let size = diameter(&cps.iter().map(|&q| dehom(q)).collect::<Vec<_>>());
        if !(size > 0.0) {
            return None;
        }
        let (wlo, whi) = (a.max(lo), b.min(hi));
        out.push(
            Window {
                origin: [at.dot(e1), at.dot(e2)],
                cps: sub(&cps, (wlo - a) / (b - a), (whi - a) / (b - a)),
                lo: wlo,
                hi: whi,
                depth: 0,
                base_pad: 256.0 * f64::EPSILON * scale / size,
            }
            .recentred(),
        );
    }
    (!out.is_empty()).then_some(out)
}

/// The cone over `[lo, hi]` of the curve whose base windows are `base`.
fn range_cone(base: &[Window], lo: f64, hi: f64) -> Option<Cone> {
    let mut acc: Option<Cone> = None;
    for w in base {
        let (a, b) = (lo.max(w.lo), hi.min(w.hi));
        if b < a {
            continue;
        }
        let span = w.hi - w.lo;
        let (sa, sb) = ((a - w.lo) / span, (b - w.lo) / span);
        // A single point still has its velocity in the cone of a short
        // stretch about it.
        let (sa, sb) = if sb - sa < 1e-9 {
            ((sa - 1e-9).max(0.0), (sb + 1e-9).min(1.0))
        } else {
            (sa, sb)
        };
        let piece = Window {
            cps: sub(&w.cps, sa, sb),
            ..w.clone()
        }
        .recentred();
        let k = cone(&piece.points(), w.base_pad)?;
        acc = Some(match acc {
            None => k,
            Some(c) => union(c, k)?,
        });
    }
    acc
}

/// A crossing kept from one transversal pair, as the parameter ranges that
/// hold it: about a Newton root by the error its residual and crossing angle
/// allow (`certain`), or a whole pair of windows within that error of each
/// other where Newton found no root (not `certain`: such a pair holds at most
/// one crossing, which must be one a certain root accounts for).
#[derive(Debug, Clone, Copy)]
struct Root {
    t: f64,
    s: f64,
    lo_t: f64,
    hi_t: f64,
    lo_s: f64,
    hi_s: f64,
    certain: bool,
}

/// Slack, in window parameters, within which a root at a window's end is
/// still kept by that window (a neighbour finding it too merges with it).
const END_SLACK: f64 = 1e-9;

/// Newton's method on the pair from the windows' middles: the local
/// parameters of a root inside both windows whose residual is under `guard`,
/// and that residual.
fn newton(a: &Window, b: &Window, guard: f64) -> Option<(f64, f64, f64)> {
    let shift = [a.origin[0] - b.origin[0], a.origin[1] - b.origin[1]];
    let residual_at = |s1: f64, s2: f64| {
        let (p, dp) = evaluate(&a.cps, s1);
        let (q, dq) = evaluate(&b.cps, s2);
        ([shift[0] + (p[0] - q[0]), shift[1] + (p[1] - q[1])], dp, dq)
    };
    let (mut s1, mut s2) = (0.5_f64, 0.5_f64);
    for _ in 0..MAX_NEWTON {
        let (f, dp, dq) = residual_at(s1, s2);
        if norm(f) <= guard / 64.0 {
            break;
        }
        let det = cross(dq, dp);
        if !(det.abs() > 0.0 && det.is_finite()) {
            return None;
        }
        // Solve dp ds1 − dq ds2 = −f.
        s1 = (s1 + cross(f, dq) / det).clamp(-0.5, 1.5);
        s2 = (s2 + cross(f, dp) / det).clamp(-0.5, 1.5);
    }
    let (f, _, _) = residual_at(s1, s2);
    let residual = norm(f);
    let inside = |s: f64| (-END_SLACK..=1.0 + END_SLACK).contains(&s);
    (inside(s1) && inside(s2) && residual <= guard).then_some((s1, s2, residual))
}

/// Every crossing of `a` over `a_range` with `b` over `b_range`, both
/// projected along `axis`, sorted by `t`; `None` when they cannot be
/// certified (see the module docs). The parameters are each curve's own,
/// within its range.
pub(crate) fn planar_crossings(
    a: &NurbsCurve,
    a_range: (f64, f64),
    b: &NurbsCurve,
    b_range: (f64, f64),
    axis: Vec3,
) -> Option<Vec<PlanarCrossing>> {
    let plane = frame(axis)?;
    let origin = *a.control_points().first()?;
    let scale = magnitude(a.control_points().iter().chain(b.control_points()));
    if !scale.is_finite() {
        return None;
    }
    let base_a = windows(a, a_range, origin, plane, scale)?;
    let base_b = windows(b, b_range, origin, plane, scale)?;
    // Rounding of positions: the projection and the origins summed over
    // every bisection, both at the part's magnitude.
    let guard = 256.0 * f64::EPSILON * scale;

    let mut stack: Vec<(Window, Window)> = Vec::new();
    for wa in &base_a {
        for wb in &base_b {
            stack.push((wa.clone(), wb.clone()));
        }
    }
    let (alo, ahi) = (a_range.0.min(a_range.1), a_range.0.max(a_range.1));
    let (blo, bhi) = (b_range.0.min(b_range.1), b_range.0.max(b_range.1));
    let mut roots: Vec<Root> = Vec::new();
    let mut pending: Vec<Root> = Vec::new();
    let mut pairs = 0_usize;
    while let Some((wa, wb)) = stack.pop() {
        pairs += 1;
        if pairs > MAX_PAIRS {
            return None;
        }
        let (ha, hb) = (wa.points(), wb.points());
        let shift = [wb.origin[0] - wa.origin[0], wb.origin[1] - wa.origin[1]];
        let hb_in_a: Vec<[f64; 2]> = hb
            .iter()
            .map(|p| [p[0] + shift[0], p[1] + shift[1]])
            .collect();
        if separated(&ha, &hb_in_a, guard) {
            continue;
        }
        if let (Some(ka), Some(kb)) = (cone(&ha, wa.base_pad), cone(&hb, wb.base_pad))
            && let Some(gap) = transversal_gap(ka, kb)
        {
            // Points `p` of `a` and `q` of `b` in the pair within `r` of each
            // other lie within `r / sin(gap)` of the pair's crossing `c`:
            // `c − p` and `c − q` run along the two cones, at least `gap`
            // apart, so the triangle's sides follow from the law of sines.
            let reach = guard / gap.sin();
            if let Some((s1, s2, residual)) = newton(&wa, &wb, guard) {
                let reach = reach + residual / gap.sin();
                let speed_a = least_speed(&wa, &ha, ka)?;
                let speed_b = least_speed(&wb, &hb, kb)?;
                let t = (wa.hi - wa.lo).mul_add(s1, wa.lo).clamp(alo, ahi);
                let s = (wb.hi - wb.lo).mul_add(s2, wb.lo).clamp(blo, bhi);
                let root = Root {
                    t,
                    s,
                    lo_t: t - reach / speed_a,
                    hi_t: t + reach / speed_a,
                    lo_s: s - reach / speed_b,
                    hi_s: s + reach / speed_b,
                    certain: true,
                };
                merge(&mut roots, root, &base_a, &base_b)?;
                continue;
            }
            if diameter(&ha).max(diameter(&hb)) <= reach {
                pending.push(Root {
                    t: f64::midpoint(wa.lo, wa.hi),
                    s: f64::midpoint(wb.lo, wb.hi),
                    lo_t: wa.lo,
                    hi_t: wa.hi,
                    lo_s: wb.lo,
                    hi_s: wb.hi,
                    certain: false,
                });
                continue;
            }
        }
        // Unresolved: bisect the larger window that may still be bisected.
        let split_a = match (wa.depth < MAX_DEPTH, wb.depth < MAX_DEPTH) {
            (false, false) => return None,
            (true, false) => true,
            (false, true) => false,
            (true, true) => diameter(&ha) >= diameter(&hb),
        };
        if split_a {
            for half in wa.halves() {
                stack.push((half, wb.clone()));
            }
        } else {
            for half in wb.halves() {
                stack.push((wa.clone(), half));
            }
        }
    }
    for candidate in pending {
        merge(&mut roots, candidate, &base_a, &base_b)?;
    }
    let mut out: Vec<PlanarCrossing> = roots
        .iter()
        .map(|r| PlanarCrossing { t: r.t, s: r.s })
        .collect();
    out.compact_sort_by(|x, y| x.t.total_cmp(&y.t));
    Some(out)
}

/// Lower bound on forward speed along the cone bisector. Every adjacent
/// pair of Cartesian controls advances by at least its length times the
/// cosine of the half angle. A pair i < j thus advances at least j - i
/// times the smallest such step.
///
/// In the derivative of the rational Bernstein quotient, pair i,j has
/// coefficient w_i w_j B_i B_j (j - i) / (W² t (1-t)), W = sum w_i B_i.
/// Sum B_i B_j (j - i)² over i < j to get the binomial variance n t (1-t).
/// The same bound holds at the ends by continuity. The cone already
/// includes angular rounding. Keep half the length bound for rounding of
/// the controls, whose differences have passed the cone's resolution test.
fn least_speed(w: &Window, points: &[[f64; 2]], directions: Cone) -> Option<f64> {
    let step = points
        .windows(2)
        .map(|pair| norm([pair[1][0] - pair[0][0], pair[1][1] - pair[0][1]]))
        .fold(f64::INFINITY, f64::min);
    let (low, high) = w.cps.iter().fold((f64::INFINITY, 0.0_f64), |(lo, hi), p| {
        (lo.min(p[2]), hi.max(p[2]))
    });
    let cosine = (0.5 * directions.width).cos();
    if !(cosine > 64. * f64::EPSILON && low > 0.) {
        return None;
    }
    let degree = f64::from(u32::try_from(points.len() - 1).ok()?);
    let speed = 0.5 * step * cosine * (low / high).powi(2) * degree / (w.hi - w.lo);
    (speed > 0.0 && speed.is_finite()).then_some(speed)
}

/// Add `root` unless its ranges meet those of a certain root already kept and
/// the cones over the union of both ranges still certify at most one crossing
/// there (so the two are one crossing). A certain root meeting none is kept;
/// a pair left without a root (not `certain`) meeting none, or ranges that
/// meet but cannot be told apart, decline the question.
fn merge(roots: &mut Vec<Root>, root: Root, base_a: &[Window], base_b: &[Window]) -> Option<()> {
    for kept in roots.iter_mut() {
        let meets = kept.lo_t <= root.hi_t
            && root.lo_t <= kept.hi_t
            && kept.lo_s <= root.hi_s
            && root.lo_s <= kept.hi_s;
        if !meets {
            continue;
        }
        let (lo_t, hi_t) = (kept.lo_t.min(root.lo_t), kept.hi_t.max(root.hi_t));
        let (lo_s, hi_s) = (kept.lo_s.min(root.lo_s), kept.hi_s.max(root.hi_s));
        transversal_gap(
            range_cone(base_a, lo_t, hi_t)?,
            range_cone(base_b, lo_s, hi_s)?,
        )?;
        // The group's one crossing lies anywhere in the merged ranges.
        *kept = Root {
            lo_t,
            hi_t,
            lo_s,
            hi_s,
            ..*kept
        };
        return Some(());
    }
    if !root.certain {
        return None;
    }
    roots.push(root);
    Some(())
}

mod skew;
pub(crate) use skew::skew_wall_sections;

#[cfg(test)]
mod tests;
