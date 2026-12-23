//! Exact trims of sphere faces bounded by latitudes and meridians.
//!
//! A sphere face whose every outer edge is a circle of one family in some
//! frame of the sphere, a latitude (a circle about the polar axis) or a
//! meridian (a great circle through both poles), is a rectilinear polygon in
//! that frame's `(u, v)`. The polygon is exact, so the fixed rule's chord
//! reading of it leaves only the Gauss rule's error on a smooth integrand.
//!
//! The sampled trim the general sphere path reads misses such a face where
//! the boundary meets a pole. There `u` is undefined: the pole projects to an
//! arbitrary `u`, and the polygon cuts a corner of the face that the true
//! boundary, a segment along the pole's `v`, keeps (#2303). A ball sunk
//! halfway into a box face read each of its two quarter faces about `1e-4`
//! off in area. On chords those errors cancelled between the two faces that
//! share the pole. The curved limits of RFC 0011 read the two faces'
//! corners on different cubics, so they no longer cancelled, and the ball
//! read `8.6e-6` off its closed form.
//!
//! Here each pole visit becomes that segment. It runs from the meridian the
//! boundary arrives on to the one it departs on, keeping the face on its
//! left: a face's outer loop runs counter-clockwise in the sphere's
//! right-handed `(u, v)`, the orientation the polar-cap reading already
//! takes. Near the north pole the face lies below the segment, which
//! therefore runs toward decreasing `u`, and near the south pole toward
//! increasing `u`.
//!
//! The reading is taken only where it is certified; every other face keeps
//! the general path unchanged:
//!
//! - Each edge is an exact circle (an ellipse, however round, has an
//!   eccentricity nothing here measures), a latitude or a meridian of the
//!   frame, measured on the circle it evaluates (its axes' plane, not its
//!   stored normal). A circle's departure from the iso-line it is read as
//!   (its plane's tilt, its centre's offset, its radius off the sphere)
//!   moves the face's area by at most that departure times the arc's
//!   angular length, to first order; the polygon's segments that are not
//!   exactly axis-parallel (sampling rounding) move it by at most
//!   `|Δu| |Δv|` each, and the rounding of each chart coordinate moves it by
//!   that rounding times the area's first-order sensitivity to it (#2308
//!   re-check: a wedge `2e-7` wide read 1.6e-9 low on its longitudes'
//!   rounding alone). Their sum must stay within [`CERTIFIED`] of the area.
//! - If world-coordinate rounding costs the certificate, open arcs sharing
//!   the sphere's centre can be evaluated again about that centre. Only
//!   the chart is local: the moments still use the placed sphere.
//! - A meridian's samples take their longitude from its plane, which fixes
//!   it to a few ulps of a unit vector, not from their positions, whose
//!   rounding turns `u` by that rounding over the sample's distance from the
//!   axis (#2310: an octant split `2e-7` below its pole was charged 4.3e-12
//!   for the longitude of the split, which its plane already fixed, and fell
//!   back to a reading 2.5e-5 low). What reading a circle as its meridian
//!   moves is its departure, charged above.
//! - Only a sample of a certified meridian can be a pole: a meridian runs
//!   through both poles by construction, a latitude never comes within
//!   [`MIN_COLATITUDE`] of one (#2308 review: a latitude `8e-8` from the
//!   pole read as the pole filled its sector to it, 19 % high).
//! - Every side of the polygon and every pole segment spans at least
//!   [`MIN_EXTENT`], far above the rounding of the chart (#2308 review: a
//!   pole wedge `5e-10` wide rounded to nothing and a chord cut across it).
//! - The face has no inner wires, its boundary does not wind about the axis
//!   (a polar cap or band, which the general path reads exactly), and its
//!   polygon closes and runs counter-clockwise.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::Face;

use super::{FaceContribution, FaceUv, IntegrationRule, PatchScale, TRIM_SAMPLES, UvLoop, UvTrim};
use crate::CheckError;

#[cfg(test)]
mod tests;

/// Relative tolerance that classifies a circle as a latitude or a meridian,
/// as the sphere arm's framing reads its great circles. Classification
/// alone certifies nothing: the departure it admits is charged against
/// [`CERTIFIED`].
const ISO_TOL: f64 = 1e-10;

/// A meridian sample within this fraction of the radius of the polar axis is
/// at the pole. Boundary samples are about a degree apart, so only a vertex
/// at the pole, or a sample on it, comes this close.
const POLE_TOL: f64 = 1e-7;

/// How far, in radians, a segment of the polygon may lean from `u` or `v`
/// and still be read as running along it. What the lean moves is charged
/// against [`CERTIFIED`].
const RECTILINEAR_TOL: f64 = 1e-9;

/// Steps in `u` within this of a half turn pass over a pole: two samples of
/// one meridian on either side of it.
const POLE_PASS_TOL: f64 = 1e-6;

/// The least angular extent, in radians, of any side of the polygon or any
/// pole segment.
const MIN_EXTENT: f64 = 1e-8;

/// The least colatitude, in radians, of a latitude edge.
const MIN_COLATITUDE: f64 = 1e-6;

/// The bound, relative to the face's area, on what the circles' departures
/// from their iso-lines and the polygon's leaning segments can move it.
const CERTIFIED: f64 = 1e-12;

/// A circle on the sphere, in units of the sphere's radius.
struct Ring {
    normal: Vec3,
    /// The circle's centre less the sphere's.
    offset: Vec3,
    radius: f64,
    /// How far the circle lies off the sphere.
    off_sphere: f64,
}

impl Ring {
    fn great(&self) -> bool {
        self.offset.length() <= ISO_TOL
    }

    /// This circle's departure from the latitude about `axis` it is read as,
    /// or `None` when it is no latitude.
    fn latitude_departure(&self, axis: Vec3) -> Option<f64> {
        let tilt = self.normal.cross(axis).length();
        (tilt <= ISO_TOL).then(|| tilt + self.offset.cross(axis).length() + self.off_sphere)
    }

    /// This circle's departure from the meridian of `axis` it is read as,
    /// or `None` when it is no meridian.
    fn meridian_departure(&self, axis: Vec3) -> Option<f64> {
        let lean = self.normal.dot(axis).abs();
        (lean <= ISO_TOL && self.great())
            .then(|| lean + self.offset.length() + (self.radius - 1.0).abs() + self.off_sphere)
    }

    fn is_iso(&self, axis: Vec3) -> bool {
        self.meridian_departure(axis).is_some() || self.latitude_departure(axis).is_some()
    }
}

/// `curve` as a circle lying on `sphere`, or `None` when it is no such
/// circle.
///
/// The circle is the one the curve evaluates: its plane is its evaluation
/// axes' span, whatever normal it stores, and axes off orthonormal make it
/// an ellipse whose radius strays by at most that defect, charged as lying
/// off the sphere (#2318 review: a stored normal turned `1e-8` from the
/// axes' read the meridian it bounds `1e-8` off, 6.4e-9 of an octant).
fn ring(curve: &EdgeCurve, sphere: &SphericalSurface) -> Option<Ring> {
    let reach = sphere.radius();
    let (centre, (x, y), radius) = match curve {
        EdgeCurve::Circle(c) => (c.center(), (c.u_axis(), c.v_axis()), c.radius()),
        // An ellipse, even one whose semiaxes agree to the tolerance, has
        // an eccentricity no departure here measures (#2308 re-check).
        EdgeCurve::Ellipse(_)
        | EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return None,
    };
    let normal = x.cross(y).normalize().ok()?;
    // The singular values of the axes stray from 1 by at most this.
    let defect = (x.dot(x) - 1.0).abs() + (y.dot(y) - 1.0).abs() + 2.0 * x.dot(y).abs();
    let offset = (centre - sphere.center()) * reach.recip();
    let radius = radius / reach;
    // On the sphere: centred on the sphere's diameter along its normal, at
    // the radius that diameter's section has there.
    let off_sphere = offset.cross(normal).length()
        + (radius.hypot(offset.length()) - 1.0).abs()
        + radius * defect;
    (off_sphere <= 2.0 * ISO_TOL).then_some(Ring {
        normal,
        offset,
        radius,
        off_sphere,
    })
}

/// A polar axis about which every ring is a latitude or a meridian: each
/// ring's own normal, then the line where two great circles meet.
fn iso_axis(rings: &[Ring]) -> Option<Vec3> {
    let mut tried: Vec<Vec3> = Vec::new();
    let mut fits = |axis: Vec3| {
        if tried.iter().any(|t| t.cross(axis).length() <= ISO_TOL) {
            return false;
        }
        tried.push(axis);
        rings.iter().all(|r| r.is_iso(axis))
    };
    for r in rings {
        if fits(r.normal) {
            return Some(r.normal);
        }
    }
    for (i, a) in rings.iter().enumerate().filter(|(_, r)| r.great()) {
        for b in rings[i + 1..].iter().filter(|r| r.great()) {
            if let Ok(axis) = a.normal.cross(b.normal).normalize()
                && fits(axis)
            {
                return Some(axis);
            }
        }
    }
    None
}

/// `x` moved by whole turns into `(-π, π]`.
fn wrap(x: f64) -> f64 {
    x - TAU * ((x + PI) / TAU).ceil() + TAU
}

/// The pole segment at `pole_v` from `last`'s `u` to the meridian at
/// `u_next`, the face on its left (see the module notes), or `None` when the
/// segment would span less than [`MIN_EXTENT`] of either turn.
fn pole_segment(last: Point2, pole_v: f64, u_next: f64) -> Option<[Point2; 2]> {
    let ahead = (u_next - last.x()).rem_euclid(TAU);
    if !(MIN_EXTENT..=TAU - MIN_EXTENT).contains(&ahead) {
        return None;
    }
    let step = if pole_v > 0.0 { ahead - TAU } else { ahead };
    Some([
        Point2::new(last.x(), pole_v),
        Point2::new(last.x() + step, pole_v),
    ])
}

/// A bound, in radians, on the rounding of a chart coordinate of a sample
/// whose position (relative to the sphere's centre, in units of its radius)
/// is off by `position`, at distance `rho` from the axis (also in units of
/// the radius), that reads `value` after unwrapping: the position error turns
/// `u` by `position / rho` and `v` by `position`; `atan2`, the unwrap and its
/// whole-turn shifts each round by a few ulps of the angles involved.
fn chart_rounding(position: f64, rho: f64, value: f64) -> f64 {
    position / rho + 8.0 * f64::EPSILON * (value.abs() + TAU)
}

/// The longitude in `frame` of the meridian whose plane has `normal`, on the
/// side of it where the sample at `(x, y)` (frame coordinates) lies, and the
/// length of the normal's projection off the axis, which scales the
/// longitude's rounding as a sample's distance from the axis scales its
/// position's. `None` when the sample lies more than 60° from either side's
/// half-plane, which no sample of the meridian can.
fn meridian_longitude(
    normal: Vec3,
    frame: &SphericalSurface,
    x: f64,
    y: f64,
) -> Option<(f64, f64)> {
    let (a, b) = (frame.x_axis().dot(normal), frame.y_axis().dot(normal));
    let across = a.hypot(b);
    // The plane meets the equator along `±(−b, a)`; the sample picks a sign.
    let side = a * y - b * x;
    let sign = side.signum();
    (side.abs() >= 0.5 * across * x.hypot(y)).then(|| ((a * sign).atan2(-b * sign), across))
}

/// A face's exact `(u, v)` polygon.
struct ExactLoop {
    points: Vec<Point2>,
    /// Its area on the unit sphere.
    area: f64,
    /// What its segments' lean off `u` or `v` can move that area.
    lean: f64,
    /// What the rounding of its coordinates can move that area.
    rounding: f64,
}

/// The exact `(u, v)` polygon of a boundary sampled at `points` on `frame`,
/// every edge of which is a latitude or a meridian there (`meridians` gives
/// each meridian sample its circle's normal), or `None` when it does not
/// close in one chart as a counter-clockwise rectilinear polygon whose every
/// side spans at least [`MIN_EXTENT`].
fn exact_loop(
    points: &[Point3],
    meridians: &[Option<Vec3>],
    frame: &SphericalSurface,
) -> Option<ExactLoop> {
    read_loop(points, meridians, frame, true)
}

/// [`exact_loop`], its meridians' longitudes read from their planes when
/// `planes`, otherwise from their samples (the reading #2310 replaced).
fn read_loop(
    points: &[Point3],
    meridians: &[Option<Vec3>],
    frame: &SphericalSurface,
    planes: bool,
) -> Option<ExactLoop> {
    let n = points.len();
    if meridians.len() != n {
        return None;
    }
    let reach = frame.radius();
    // A sample's position error relative to the radius: its evaluation on its
    // circle, the subtraction of the centre and the frame's dot products,
    // each a few ulps of the coordinates, which reach `|C| + R`.
    let position = 16.0
        * f64::EPSILON
        * (2.0 + (frame.center() - Point3::new(0.0, 0.0, 0.0)).length() / reach);
    // `u`, `v`, the distance from the axis, and what divides the position
    // error in the rounding of `u`: `v` is read with `atan2` so it keeps its
    // digits near the poles, `u` from a meridian's plane or a latitude
    // sample's position.
    let mut chart: Vec<(f64, f64, f64, f64)> = Vec::with_capacity(n);
    for (&p, &plane) in points.iter().zip(meridians) {
        let d = p - frame.center();
        let (x, y, z) = (
            frame.x_axis().dot(d),
            frame.y_axis().dot(d),
            frame.z_axis().dot(d),
        );
        let rho = x.hypot(y);
        let (u, across) = match plane.filter(|_| planes) {
            // A pole sample's side is undefined; the walk skips it.
            Some(normal) if rho > POLE_TOL * reach => meridian_longitude(normal, frame, x, y)?,
            _ => (y.atan2(x), rho / reach),
        };
        chart.push((u, z.atan2(rho), rho, across));
    }
    let on_meridian = |i: usize| meridians[i].is_some();
    let at_pole = |i: usize| on_meridian(i) && chart[i].2 <= POLE_TOL * reach;
    let start = (0..n).find(|&i| !at_pole(i))?;
    let (u0, v0, _, _) = chart[start];
    let mut out = vec![Point2::new(u0, v0)];
    // What divides the position error in the rounding of each point's `u`:
    // a pole point takes that of the sample whose `u` it copies.
    let mut rho = vec![chart[start].3];
    let mut last_on_meridian = on_meridian(start);
    // The pole the walk is at, between a regular sample and the next.
    let mut pole: Option<f64> = None;
    for k in 1..=n {
        let i = (start + k) % n;
        let (u, v, _, here) = chart[i];
        let last = *out.last()?;
        if at_pole(i) {
            let here = FRAC_PI_2.copysign(v);
            if pole.is_some_and(|p| p.is_sign_positive() != here.is_sign_positive()) {
                return None;
            }
            pole = Some(here);
            continue;
        }
        let step = wrap(u - last.x());
        let segment = if let Some(pole_v) = pole.take() {
            Some(pole_segment(last, pole_v, u)?)
        } else if step.abs() >= PI - POLE_PASS_TOL {
            // One meridian passing over a pole between two samples.
            if !(last_on_meridian && on_meridian(i))
                || last.y().signum() != v.signum()
                || v.abs() < FRAC_PI_2 / 2.0
            {
                return None;
            }
            Some(pole_segment(last, FRAC_PI_2.copysign(v), u)?)
        } else if step.abs() > FRAC_PI_2 {
            return None;
        } else {
            None
        };
        if let Some([arrive, depart]) = segment {
            let arriving = *rho.last()?;
            out.extend([arrive, depart]);
            rho.extend([arriving, here]);
        }
        let last = *out.last()?;
        out.push(Point2::new(last.x() + wrap(u - last.x()), v));
        rho.push(here);
        last_on_meridian = on_meridian(i);
    }
    // The walk ends on its first sample again: a loop that winds about the
    // axis ends a whole turn away.
    let end = out.pop()?;
    rho.pop();
    if (end.x() - u0).abs() > RECTILINEAR_TOL || (end.y() - v0).abs() > RECTILINEAR_TOL {
        return None;
    }
    let m = out.len();
    let (mut area, mut lean) = (0.0, 0.0);
    // Maximal runs along one axis in one direction: (along `u`, length).
    let mut sides: Vec<(bool, f64)> = Vec::new();
    for i in 0..m {
        let (p, q) = (out[i], out[(i + 1) % m]);
        let (du, dv) = (q.x() - p.x(), q.y() - p.y());
        // Green's theorem on the unit sphere: ∮ −sin v du.
        area -= du * f64::midpoint(p.y(), q.y()).sin();
        lean += (du * dv).abs();
        let (along_u, along_v) = (dv.abs() <= RECTILINEAR_TOL, du.abs() <= RECTILINEAR_TOL);
        if along_u && along_v {
            continue;
        }
        if !(along_u || along_v) {
            return None;
        }
        let length = if along_u { du } else { dv };
        match sides.last_mut() {
            Some((axis, run)) if *axis == along_u && run.signum() == length.signum() => {
                *run += length;
            }
            _ => sides.push((along_u, length)),
        }
    }
    // The walk may start inside a side: join its two ends.
    if let (Some(&first), Some(&last)) = (sides.first(), sides.last())
        && sides.len() > 1
        && first.0 == last.0
        && first.1.signum() == last.1.signum()
    {
        sides[0].1 += last.1;
        sides.pop();
    }
    let wide = sides.len() >= 4 && sides.iter().all(|s| s.1.abs() >= MIN_EXTENT);
    // The area is `−∮ sin v du = Σ uᵢ (sᵢ − sᵢ₋₁)`, with `sᵢ` the sine at the
    // middle of segment `i`: a point's `u` moves it by `|sᵢ − sᵢ₋₁|` times
    // its rounding, its `v` by half the `|cos| |Δu|` of its two segments.
    let segment = |i: usize| {
        let (p, q) = (out[i % m], out[(i + 1) % m]);
        (f64::midpoint(p.y(), q.y()), q.x() - p.x())
    };
    let mut rounding = 0.0;
    for i in 0..m {
        let ((v_before, du_before), (v_after, du_after)) = (segment(i + m - 1), segment(i));
        let p = out[i];
        rounding += chart_rounding(position, rho[i], p.x())
            * (v_after.sin() - v_before.sin()).abs()
            + chart_rounding(position, 1.0, p.y())
                * 0.5
                * (v_before.cos().abs() * du_before.abs() + v_after.cos().abs() * du_after.abs());
    }
    (wide && area > 0.0).then_some(ExactLoop {
        points: out,
        area,
        lean,
        rounding,
    })
}

/// Re-evaluate the wire sampler's half-open arcs about the sphere centre.
/// Use the actual evaluation axes and radius, never a reconstructed circle.
/// Require the omitted ends to meet the next starts to local roundoff:
/// a junction hidden by world-coordinate rounding need not close locally.
#[allow(clippy::cast_precision_loss)] // Fixed TRIM_SAMPLES.
fn local_circle_samples(
    topo: &Topology,
    face: &Face,
    sphere: &SphericalSurface,
    points: &mut [Point3],
) -> Option<()> {
    let edges = topo.wire(face.outer_wire()).ok()?.edges();
    if edges.len().checked_mul(TRIM_SAMPLES)? != points.len() {
        return None;
    }
    let origin = Point3::new(0.0, 0.0, 0.0);
    let mut previous = None;
    let joins =
        |a: Point3, b: Point3| ((a - b) * sphere.radius().recip()).length() <= 32.0 * f64::EPSILON;
    for (oe, samples) in edges.iter().zip(points.chunks_exact_mut(TRIM_SAMPLES)) {
        let edge = topo.edge(oe.edge()).ok()?;
        let EdgeCurve::Circle(c) = edge.curve() else {
            return None;
        };
        if edge.is_closed() || c.center() != sphere.center() {
            return None;
        }
        let (a, b) = edge.strict_domain().ok()?;
        let span = b - a;
        if !span.is_finite() || span.abs() > TAU {
            return None;
        }
        // Match the sampler's positional reversal, even on descending
        // trims. Its last evaluation can round differently from c(b).
        let parameter = |i: usize| span.mul_add(i as f64 / TRIM_SAMPLES as f64, a);
        let reversed = match (
            samples[0] == c.evaluate(a),
            samples[0] == c.evaluate(parameter(TRIM_SAMPLES)),
        ) {
            (true, false) => false,
            (false, true) => true,
            _ => return None,
        };
        let local = |t: f64| {
            origin + c.u_axis() * (c.radius() * t.cos()) + c.v_axis() * (c.radius() * t.sin())
        };
        // Anchor interpolation to the actual periodic phase. Adding a short
        // step to a parameter many turns away can consume the local error
        // budget. Keep the endpoints themselves for the join checks.
        let phase = a.sin().atan2(a.cos());
        for (i, p) in samples.iter_mut().enumerate() {
            let t = if i == 0 {
                if reversed { b } else { a }
            } else {
                let step = if reversed { TRIM_SAMPLES - i } else { i };
                span.mul_add(step as f64 / TRIM_SAMPLES as f64, phase)
            };
            *p = local(t);
        }
        if previous.is_some_and(|end| !joins(end, samples[0])) {
            return None;
        }
        previous = Some(local(if reversed { a } else { b }));
    }
    joins(previous?, *points.first()?).then_some(())
}

/// The moments of a sphere face read on its exact `(u, v)` polygon, or
/// `None` when the face is outside this reading (see the module notes).
pub(super) fn integrate<const AREA_ONLY: bool>(
    topo: &Topology,
    face: &Face,
    sphere: &SphericalSurface,
    rule: IntegrationRule<'_>,
    sign: f64,
) -> Result<Option<FaceContribution>, CheckError> {
    integrate_polygon(topo, face, sphere, rule, sign, AREA_ONLY)
}

/// The face's exact `(u, v)` polygon in the frame of its iso axis, and the
/// polygon's extent: everything [`integrate_polygon`] reads before its first
/// row, none of it depending on the order. Binds the frame, the extent and
/// the exact loop to the names given, or returns `Ok(None)` from the
/// enclosing function when the face is outside this reading (see the module
/// notes). The face has no inner wires. A macro, so the browser kernel's one
/// reading stays inline as it was.
macro_rules! exact_polygon {
    (
        $topo:ident, $face:ident, $sphere:ident =>
        $frame:ident, $u_range:ident, $v_range:ident, $exact:ident
    ) => {
        // Each edge's circle and its arc's angular extent: one turn where the
        // edge stores no domain, which no arc exceeds.
        let mut rings = Vec::new();
        let mut extents = Vec::new();
        for oriented in $topo.wire($face.outer_wire())?.edges() {
            let edge = $topo.edge(oriented.edge())?;
            match ring(edge.curve(), $sphere) {
                Some(r) => rings.push(r),
                None => return Ok(None),
            }
            extents.push(edge.strict_domain().map_or(TAU, |(t0, t1)| (t1 - t0).abs()));
        }
        let Some(axis) = iso_axis(&rings) else {
            return Ok(None);
        };
        // Each edge's departure from its iso-line, times its arc's angular
        // length, bounds what reading it as the line moves the area: a meridian
        // arc may run past a pole for more than a half turn (#2318 review: an arc
        // of `π + 2.4` charged over `π` passed a 1.5e-12 error), a latitude's
        // never exceeds a turn.
        let mut departure = 0.0;
        // Each edge's meridian normal, `None` on a latitude.
        let mut meridians = Vec::with_capacity(rings.len());
        for (r, &extent) in rings.iter().zip(&extents) {
            if let Some(d) = r.meridian_departure(axis) {
                departure += extent.max(PI) * d;
                meridians.push(Some(r.normal));
            } else if let Some(d) = r.latitude_departure(axis)
                && r.radius >= MIN_COLATITUDE.sin()
            {
                departure += TAU * d;
                meridians.push(None);
            } else {
                return Ok(None);
            }
        }
        // Latitudes alone bound a cap or a band, whose loop winds about the axis.
        if meridians.iter().all(Option::is_none) {
            return Ok(None);
        }
        let $frame = SphericalSurface::with_axis($sphere.center(), $sphere.radius(), axis)?;
        let (mut points, junctions) = crate::util::wire_polygon_curve_sampled_with_junctions(
            $topo,
            $face.outer_wire(),
            TRIM_SAMPLES,
            TRIM_SAMPLES,
            &[],
        )?;
        if junctions.len() != meridians.len() || junctions.first() != Some(&0) {
            return Ok(None);
        }
        // Each sample's meridian normal, `None` on a latitude.
        let mut sample_meridians = vec![None; points.len()];
        for (e, &from) in junctions.iter().enumerate() {
            let to = junctions.get(e + 1).copied().unwrap_or(points.len());
            let Some(samples) = sample_meridians.get_mut(from..to) else {
                return Ok(None);
            };
            samples.fill(meridians[e]);
        }
        // A bound that is not a number certifies nothing.
        let certified =
            |exact: &ExactLoop| departure + exact.lean + exact.rounding <= CERTIFIED * exact.area;
        let $exact = exact_loop(&points, &sample_meridians, &$frame).filter(certified);
        let Some($exact) = $exact.or_else(|| {
            let origin = Point3::new(0.0, 0.0, 0.0);
            if $sphere.center() == origin {
                return None;
            }
            local_circle_samples($topo, $face, $sphere, &mut points)?;
            let local = SphericalSurface::with_axis(origin, $sphere.radius(), axis).ok()?;
            exact_loop(&points, &sample_meridians, &local).filter(certified)
        }) else {
            return Ok(None);
        };
        let (mut $u_range, mut $v_range) = (
            (f64::INFINITY, f64::NEG_INFINITY),
            (f64::INFINITY, f64::NEG_INFINITY),
        );
        for p in &$exact.points {
            $u_range = ($u_range.0.min(p.x()), $u_range.1.max(p.x()));
            $v_range = ($v_range.0.min(p.y()), $v_range.1.max(p.y()));
        }
        if $u_range.1 - $u_range.0 > TAU + RECTILINEAR_TOL {
            return Ok(None);
        }
    };
}

/// What `exact_polygon!` reads from a face, kept by native builds for the
/// face's next order.
#[cfg(not(target_arch = "wasm32"))]
#[derive(Clone)]
pub(super) struct ExactPolygon {
    frame: SphericalSurface,
    u_range: (f64, f64),
    v_range: (f64, f64),
    points: Vec<Point2>,
}

/// The face's [`ExactPolygon`], or `None` when the face is outside this
/// reading.
#[cfg(not(target_arch = "wasm32"))]
fn exact_polygon(
    topo: &Topology,
    face: &Face,
    sphere: &SphericalSurface,
) -> Result<Option<ExactPolygon>, CheckError> {
    exact_polygon!(topo, face, sphere => frame, u_range, v_range, exact);
    Ok(Some(ExactPolygon {
        frame,
        u_range,
        v_range,
        points: exact.points,
    }))
}

/// Everything [`exact_polygon`] reads: the sphere's stored frame, and every
/// edge of the outer wire in order with its direction, domain, exact circle,
/// end points, and its end vertices numbered by first use in the wire (the
/// sampler chains edges by vertex identity). No topology handles enter the
/// key. `None` for a face whose polygon is not kept: an edge that is no
/// circle (declined before any sampling), a domain without authority, an
/// unreadable entity, or a long wire.
#[cfg(not(target_arch = "wasm32"))]
fn polygon_key(topo: &Topology, face: &Face, sphere: &SphericalSurface) -> Option<Vec<u64>> {
    /// Past this many edges a wire's numbering costs more than it saves.
    const MAX_EDGES: usize = 64;
    let edges = topo.wire(face.outer_wire()).ok()?.edges();
    if edges.len() > MAX_EDGES {
        return None;
    }
    let mut key = Vec::with_capacity(14 + 24 * edges.len());
    key.extend([edges.len() as u64, sphere.radius().to_bits()]);
    for v in [
        sphere.center().0,
        sphere.x_axis().0,
        sphere.y_axis().0,
        sphere.z_axis().0,
    ] {
        key.extend(v.map(f64::to_bits));
    }
    let mut vertices = Vec::with_capacity(2 * edges.len());
    let mut number = |id| {
        let n = vertices.iter().position(|&v| v == id).unwrap_or_else(|| {
            vertices.push(id);
            vertices.len() - 1
        });
        n as u64
    };
    for oriented in edges {
        let edge = topo.edge(oriented.edge()).ok()?;
        let EdgeCurve::Circle(c) = edge.curve() else {
            return None;
        };
        let (t0, t1) = edge.strict_domain().ok()?;
        key.extend([
            u64::from(oriented.is_forward()),
            number(edge.start()),
            number(edge.end()),
            t0.to_bits(),
            t1.to_bits(),
            c.radius().to_bits(),
        ]);
        for v in [
            topo.vertex(edge.start()).ok()?.point().0,
            topo.vertex(edge.end()).ok()?.point().0,
            c.center().0,
            c.normal().0,
            c.u_axis().0,
            c.v_axis().0,
        ] {
            key.extend(v.map(f64::to_bits));
        }
    }
    Some(key)
}

// Share the exact polygon construction, keeping the Gauss loops specialized.
#[inline(never)]
fn integrate_polygon(
    topo: &Topology,
    face: &Face,
    sphere: &SphericalSurface,
    rule: IntegrationRule<'_>,
    sign: f64,
    area_only: bool,
) -> Result<Option<FaceContribution>, CheckError> {
    if !face.inner_wires().is_empty() {
        return Ok(None);
    }
    // The polygon does not depend on the order: native builds keep it for
    // the face's next order (`prepared_trims`).
    #[cfg(not(target_arch = "wasm32"))]
    let Some(ExactPolygon {
        frame,
        u_range,
        v_range,
        points,
    }) = super::prepared_trims::exact_polygon(
        || polygon_key(topo, face, sphere),
        || exact_polygon(topo, face, sphere),
    )?
    else {
        return Ok(None);
    };
    #[cfg(target_arch = "wasm32")]
    exact_polygon!(topo, face, sphere => frame, u_range, v_range, exact);
    #[cfg(target_arch = "wasm32")]
    let points = exact.points;
    // No sampler provenance: every vertex is a corner, read on its chords,
    // which are the boundary itself.
    let uv = FaceUv {
        boundary: UvLoop::new(points, false, false),
        u_periodic: false,
        seamless_outer: true,
        ..FaceUv::default()
    };
    by_area_mode!(area_only, AREA_ONLY, {
        #[cfg(not(target_arch = "wasm32"))]
        let integrate = super::integrate_sphere_parametric::<AREA_ONLY>;
        #[cfg(target_arch = "wasm32")]
        let integrate = super::integrate_parametric::<SphericalSurface, AREA_ONLY>;
        integrate(
            &frame,
            u_range,
            v_range,
            rule,
            sign,
            &UvTrim::boundary_of(&uv),
            PatchScale::ANGULAR,
        )
    })
    .map(Some)
}
