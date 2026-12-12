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
//! A face this cannot read exactly keeps the general path: an edge that is
//! no circle on the sphere, no frame making every edge a latitude or a
//! meridian, inner wires, a boundary that winds about the axis (a polar cap
//! or band, which the general path reads exactly), or a polygon that is not
//! rectilinear, does not close, or runs clockwise.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::Face;

use super::{
    FaceContribution, FaceUv, IntegrationRule, PatchScale, TRIM_SAMPLES, UvLoop, UvTrim,
    integrate_parametric,
};
use crate::CheckError;

/// Relative tolerance of the circle tests, as the sphere arm's framing reads
/// its great circles.
const ISO_TOL: f64 = 1e-10;

/// A sample within this fraction of the radius of the polar axis is at the
/// pole. Boundary samples are about a degree apart, so only a vertex at the
/// pole comes this close.
const POLE_TOL: f64 = 1e-7;

/// How far, in radians, a segment of the polygon may turn from `u` or `v`
/// and still be read as running along it.
const RECTILINEAR_TOL: f64 = 1e-9;

/// Steps in `u` within this of a half turn pass over a pole: two samples of
/// one meridian on either side of it.
const POLE_PASS_TOL: f64 = 1e-6;

/// A circle on the sphere: its unit normal, and whether it is a great circle.
struct Ring {
    normal: Vec3,
    great: bool,
}

impl Ring {
    /// Whether this circle is a latitude or a meridian about `axis`.
    fn is_iso(&self, axis: Vec3) -> bool {
        self.normal.cross(axis).length() <= ISO_TOL
            || (self.great && self.normal.dot(axis).abs() <= ISO_TOL)
    }
}

/// `curve` as a circle lying on `sphere`, or `None` when it is no such
/// circle.
fn ring(curve: &EdgeCurve, sphere: &SphericalSurface) -> Option<Ring> {
    let (centre, normal, radius) = match curve {
        EdgeCurve::Circle(c) => (c.center(), c.normal(), c.radius()),
        EdgeCurve::Ellipse(e)
            if (e.semi_major() - e.semi_minor()).abs() <= sphere.radius() * ISO_TOL =>
        {
            (e.center(), e.normal(), e.semi_major())
        }
        _ => return None,
    };
    let normal = normal.normalize().ok()?;
    let offset = centre - sphere.center();
    let reach = sphere.radius();
    // On the sphere: centred on the sphere's diameter along its normal, at
    // the radius that diameter's section has there.
    let on_sphere = offset.cross(normal).length() <= ISO_TOL * reach
        && (radius.hypot(offset.length()) - reach).abs() <= ISO_TOL * reach;
    on_sphere.then_some(Ring {
        normal,
        great: offset.length() <= ISO_TOL * reach,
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
    for (i, a) in rings.iter().enumerate().filter(|(_, r)| r.great) {
        for b in rings[i + 1..].iter().filter(|r| r.great) {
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

/// Append the pole segment at `pole_v` from `last`'s `u` to the meridian at
/// `u_next`, the face on its left (see the module notes).
fn push_pole(out: &mut Vec<Point2>, last: Point2, pole_v: f64, u_next: f64) {
    let ahead = (u_next - last.x()).rem_euclid(TAU);
    let step = if ahead <= RECTILINEAR_TOL || ahead >= TAU - RECTILINEAR_TOL {
        0.0
    } else if pole_v > 0.0 {
        ahead - TAU
    } else {
        ahead
    };
    out.push(Point2::new(last.x(), pole_v));
    out.push(Point2::new(last.x() + step, pole_v));
}

/// The exact `(u, v)` polygon of a boundary sampled at `points` on `frame`,
/// every edge of which is a latitude or a meridian there, or `None` when it
/// does not close in one chart as a counter-clockwise rectilinear polygon.
fn exact_loop(points: &[Point3], frame: &SphericalSurface) -> Option<Vec<Point2>> {
    let n = points.len();
    let reach = frame.radius();
    // `u`, `v` and the distance from the axis, read with `atan2` so the
    // latitude keeps its digits near the poles.
    let chart: Vec<(f64, f64, f64)> = points
        .iter()
        .map(|&p| {
            let d = p - frame.center();
            let (x, y, z) = (
                frame.x_axis().dot(d),
                frame.y_axis().dot(d),
                frame.z_axis().dot(d),
            );
            let rho = x.hypot(y);
            (y.atan2(x), z.atan2(rho), rho)
        })
        .collect();
    let at_pole = |&(_, _, rho): &(f64, f64, f64)| rho <= POLE_TOL * reach;
    let start = chart.iter().position(|c| !at_pole(c))?;
    let (u0, v0, _) = chart[start];
    let mut out = vec![Point2::new(u0, v0)];
    // The pole the walk is at, between a regular sample and the next.
    let mut pole: Option<f64> = None;
    for k in 1..=n {
        let c = chart[(start + k) % n];
        let (u, v, _) = c;
        let last = *out.last()?;
        if at_pole(&c) {
            let here = FRAC_PI_2.copysign(v);
            if pole.is_some_and(|p| p.is_sign_positive() != here.is_sign_positive()) {
                return None;
            }
            pole = Some(here);
            continue;
        }
        let step = wrap(u - last.x());
        if let Some(pole_v) = pole.take() {
            push_pole(&mut out, last, pole_v, u);
        } else if step.abs() >= PI - POLE_PASS_TOL {
            // One meridian passing over a pole between two samples.
            if last.y().signum() != v.signum() || v.abs() < FRAC_PI_2 / 2.0 {
                return None;
            }
            push_pole(&mut out, last, FRAC_PI_2.copysign(v), u);
        } else if step.abs() > FRAC_PI_2 {
            return None;
        }
        let last = *out.last()?;
        out.push(Point2::new(last.x() + wrap(u - last.x()), v));
    }
    // The walk ends on its first sample again: a loop that winds about the
    // axis ends a whole turn away.
    let end = out.pop()?;
    if (end.x() - u0).abs() > RECTILINEAR_TOL || (end.y() - v0).abs() > RECTILINEAR_TOL {
        return None;
    }
    let m = out.len();
    let mut twice_area = 0.0;
    for i in 0..m {
        let (p, q) = (out[i], out[(i + 1) % m]);
        if (q.x() - p.x()).abs() > RECTILINEAR_TOL && (q.y() - p.y()).abs() > RECTILINEAR_TOL {
            return None;
        }
        twice_area += p.x() * q.y() - q.x() * p.y();
    }
    (m >= 4 && twice_area > 0.0).then_some(out)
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
    if !face.inner_wires().is_empty() {
        return Ok(None);
    }
    let mut rings = Vec::new();
    for oriented in topo.wire(face.outer_wire())?.edges() {
        match ring(topo.edge(oriented.edge())?.curve(), sphere) {
            Some(r) => rings.push(r),
            None => return Ok(None),
        }
    }
    let Some(axis) = iso_axis(&rings) else {
        return Ok(None);
    };
    // Latitudes alone bound a cap or a band, whose loop winds about the axis.
    if rings
        .iter()
        .all(|r| r.normal.cross(axis).length() <= ISO_TOL)
    {
        return Ok(None);
    }
    let frame = SphericalSurface::with_axis(sphere.center(), sphere.radius(), axis)?;
    let points = crate::util::wire_polygon_curve_sampled_except(
        topo,
        face.outer_wire(),
        TRIM_SAMPLES,
        TRIM_SAMPLES,
        &[],
    )?;
    let Some(points) = exact_loop(&points, &frame) else {
        return Ok(None);
    };
    let (mut u_range, mut v_range) = (
        (f64::INFINITY, f64::NEG_INFINITY),
        (f64::INFINITY, f64::NEG_INFINITY),
    );
    for p in &points {
        u_range = (u_range.0.min(p.x()), u_range.1.max(p.x()));
        v_range = (v_range.0.min(p.y()), v_range.1.max(p.y()));
    }
    if u_range.1 - u_range.0 > TAU + RECTILINEAR_TOL {
        return Ok(None);
    }
    // No sampler provenance: every vertex is a corner, read on its chords,
    // which are the boundary itself.
    let uv = FaceUv {
        boundary: UvLoop::new(points, false, false),
        u_periodic: false,
        seamless_outer: true,
        ..FaceUv::default()
    };
    integrate_parametric::<_, AREA_ONLY>(
        &frame,
        u_range,
        v_range,
        rule,
        sign,
        &UvTrim::boundary_of(&uv),
        PatchScale::ANGULAR,
    )
    .map(Some)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn frame() -> SphericalSurface {
        SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.0).unwrap()
    }

    /// Samples of the great circle in the plane through the axis at `u`,
    /// from latitude `from` to `to`, over the pole when the walk passes it.
    fn meridian(u: f64, from: f64, to: f64, n: usize) -> Vec<Point3> {
        (0..n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let t = from + (to - from) * i as f64 / n as f64;
                // Past the pole the great circle runs down the far meridian.
                let (s, c) = t.sin_cos();
                Point3::new(c * u.cos(), c * u.sin(), s)
            })
            .collect()
    }

    fn latitude(v: f64, from: f64, to: f64, n: usize) -> Vec<Point3> {
        (0..n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let u = from + (to - from) * i as f64 / n as f64;
                Point3::new(v.cos() * u.cos(), v.cos() * u.sin(), v.sin())
            })
            .collect()
    }

    fn twice_area(points: &[Point2]) -> f64 {
        let m = points.len();
        (0..m)
            .map(|i| {
                let (p, q) = (points[i], points[(i + 1) % m]);
                p.x() * q.y() - q.x() * p.y()
            })
            .sum()
    }

    /// A quarter of the northern hemisphere: the equator from `u = 0` to
    /// `π/2`, up the meridian at `π/2` to the pole sample, down the one at
    /// `0`. The pole becomes the segment from `π/2` back to `0`.
    #[test]
    fn a_pole_vertex_becomes_the_segment_the_face_keeps() {
        let mut points = latitude(0.0, 0.0, FRAC_PI_2, 16);
        points.extend(meridian(FRAC_PI_2, 0.0, FRAC_PI_2, 16));
        points.extend(meridian(0.0, FRAC_PI_2, 0.0, 16));
        let poly = exact_loop(&points, &frame()).unwrap();
        // The rectangle [0, π/2] × [0, π/2] exactly.
        assert!((twice_area(&poly) - 2.0 * FRAC_PI_2 * FRAC_PI_2).abs() < 1e-12);
        let top: Vec<_> = poly
            .iter()
            .filter(|p| (p.y() - FRAC_PI_2).abs() < 1e-12)
            .collect();
        assert_eq!(top.len(), 2);
        assert!((top[0].x() - FRAC_PI_2).abs() < 1e-12 && top[1].x().abs() < 1e-12);
    }

    /// The same quarter of the southern hemisphere, wound the other way
    /// about the axis: the pole segment runs toward increasing `u`.
    #[test]
    fn a_south_pole_segment_runs_toward_increasing_u() {
        let mut points = latitude(0.0, FRAC_PI_2, 0.0, 16);
        points.extend(meridian(0.0, 0.0, -FRAC_PI_2, 16));
        points.extend(meridian(FRAC_PI_2, -FRAC_PI_2, 0.0, 16));
        let poly = exact_loop(&points, &frame()).unwrap();
        assert!((twice_area(&poly) - 2.0 * FRAC_PI_2 * FRAC_PI_2).abs() < 1e-12);
    }

    /// One great circle through the poles, sampled off them: the walk
    /// passes each pole between two samples. Up the meridian at `a`, the face
    /// lies toward decreasing `u`, so it is the hemisphere `[a − π, a]`.
    #[test]
    fn a_meridian_passing_over_a_pole_between_samples_gets_its_segment() {
        let a = 0.3;
        let from = -FRAC_PI_2 + 0.01;
        let points = meridian(a, from, from + TAU, 64);
        let poly = exact_loop(&points, &frame()).unwrap();
        let (lo, hi) = poly
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p.x()), hi.max(p.x()))
            });
        assert!(
            (lo - (a - PI)).abs() < 1e-12 && (hi - a).abs() < 1e-12,
            "spans {lo}..{hi}"
        );
        assert!((twice_area(&poly) - 2.0 * PI * PI).abs() < 1e-12);
        assert_eq!(
            poly.iter()
                .filter(|p| (p.y().abs() - FRAC_PI_2).abs() < 1e-12)
                .count(),
            4
        );
    }

    /// A boundary that winds about the axis (a polar cap's rim) or runs
    /// clockwise is left to the general path.
    #[test]
    fn winding_and_clockwise_loops_are_declined() {
        assert!(exact_loop(&latitude(0.5, 0.0, TAU, 64), &frame()).is_none());
        let mut points = latitude(0.0, 0.0, FRAC_PI_2, 16);
        points.extend(meridian(FRAC_PI_2, 0.0, 1.0, 16));
        points.extend(latitude(1.0, FRAC_PI_2, 0.0, 16));
        points.extend(meridian(0.0, 1.0, 0.0, 16));
        assert!(exact_loop(&points, &frame()).is_some());
        points.reverse();
        assert!(exact_loop(&points, &frame()).is_none());
    }
}
