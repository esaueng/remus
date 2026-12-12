//! Certificates for the tangent column a walked piece of a ridge band gains
//! beside an exact run (`walked_band`).
//!
//! [`RunForm::tangent_column`] sizes the column and turns down cases it can
//! judge cheaply. The checks here judge the column by the band actually
//! built from it, and they decide: a column is kept only when all three
//! pass, and otherwise that join keeps the chord to the next station (the
//! crease the band had before the column was added). The join is G1 only
//! where it is certified.
//!
//! - [`simple_trims`]: each side's contact row, the polyline the support is
//!   trimmed along, still runs forward along the run past the shared circle
//!   and crosses no other segment of the row.
//! - [`trims_on_supports`]: the carried contact and the two new trim
//!   segments lie on the face the walked contact edge actually trims there,
//!   which at a handover is not the run's own support.
//! - [`join_is_g1`]: the band and the run's exact face pass the public G1
//!   query's test at the query's own samples of the shared circle, and a
//!   direct normal check at more points of it.
//!
//! Those run before the band is assembled, on the section's own contacts.
//! Assembly may then place the shared circle's ends on boundary vertices a
//! short way off them, so [`assembled_join_is_g1`] runs the query's test
//! again on the circle edge as assembled, and a column that fails it is
//! dropped there (`blend_one`).

use remus_math::curves::Circle3D;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::ToroidalSurface;
use remus_math::traits::{ParametricCurve, ParametricSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::FaceSurface;

use super::exact_runs::{RunForm, SUPPORT_SHARE};
use crate::BlendError;
use crate::fillet_builder::end_arc_span;
use crate::section::CircSection;

mod expansion;

use expansion::{ExactVec, Expansion};

/// The public G1 query's threshold on `1 − cos` of the angle between the
/// two faces' normals (`remus_operations::query::edge_is_g1`).
pub(super) const G1_QUERY: f64 = 1e-10;

/// The share of [`G1_QUERY`] a certified join may use: a quarter of its
/// `1 − cos`, half its angle. The margin covers the circle's vertices, which
/// the trims may place a rounding away from the section's contacts.
pub(super) const G1_SHARE: f64 = 0.25;

/// How many times the linear tolerance two segments of a contact row must
/// stay apart, and the radius round a shared vertex inside which two
/// neighbouring segments are not compared.
const SEPARATION: f64 = 1.0;

/// One end of a walked piece that meets an exact run.
#[derive(Clone, Copy)]
pub(super) struct Join<'a> {
    /// The run.
    pub form: &'a RunForm,
    /// The faces the piece's contact edges trim next to the shared circle,
    /// side 0's then side 1's. At a handover that is the next face, not the
    /// run's own support.
    pub supports: [&'a FaceSurface; 2],
}

/// Which certificate a column failed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Failure {
    /// A contact row turns back along the run or crosses itself.
    Trims,
    /// A carried contact or a new trim segment is off its support face.
    Supports,
    /// The public G1 query, or the direct normal check, finds a crease.
    G1,
}

/// One end's columns in a built band.
#[derive(Debug, Clone, Copy)]
pub(super) struct End {
    /// The shared circle's column.
    pub join: usize,
    /// The carried column, beside it.
    pub carried: usize,
    /// The column after the carried one, walking into the piece.
    pub next: usize,
    /// `1` when the run's level grows from the shared circle into the
    /// piece (the piece follows the run), `−1` when it shrinks.
    pub away: f64,
    /// The band's `v` at the shared circle.
    pub v: f64,
}

/// Certify the column at `end` of the band `surface`, built from the
/// piece's sections with the carried columns at `inserted`. `section` is
/// the shared circle's section and `neighbour` the next section's, whose
/// contacts the chord ran to before the column was added.
#[allow(clippy::too_many_arguments)]
pub(super) fn certify(
    join: Join<'_>,
    end: End,
    surface: &NurbsSurface,
    inserted: &[usize],
    section: &CircSection,
    neighbour: &CircSection,
    linear: f64,
) -> Result<(), Failure> {
    let rows = surface.control_points();
    if !simple_trims(join.form, [&rows[0], &rows[2]], end, inserted, linear) {
        return Err(Failure::Trims);
    }
    if !trims_on_supports(
        join.supports,
        [&rows[0], &rows[2]],
        end,
        [neighbour.p1, neighbour.p2],
        linear,
    ) {
        return Err(Failure::Supports);
    }
    if !join_is_g1(join.form, section, surface, end.v) {
        return Err(Failure::G1);
    }
    Ok(())
}

/// Whether each side's contact row (`rows`, side 0's then side 1's) is a
/// simple, monotone trim at `end`:
///
/// - Along the run's level the shared contact, the carried one and the next
///   one advance strictly into the piece, so the new segment continues the
///   run's own contact edge instead of retracing it, and the one after it
///   does not turn back past the carried contact.
/// - No segment the carried columns (`inserted`) start or end comes within
///   [`SEPARATION`] times `linear` of another segment of the row, by a gap
///   rounding cannot raise ([`segment_gap`]). Two neighbouring segments are
///   compared outside that radius of the vertex they share, where they
///   meet by construction.
pub(super) fn simple_trims(
    form: &RunForm,
    rows: [&[Point3]; 2],
    end: End,
    inserted: &[usize],
    linear: f64,
) -> bool {
    let apart = SEPARATION * linear;
    rows.iter().all(|row| {
        let (shared, carried, next) = (row[end.join], row[end.carried], row[end.next]);
        let first = end.away * form.advance(shared, carried);
        let second = end.away * form.advance(carried, next);
        if !(first > 0.0 && second > 0.0) {
            return false;
        }
        let segments = row.len() - 1;
        let new = |i: usize| inserted.contains(&i) || inserted.contains(&(i + 1));
        (0..segments).filter(|&j| new(j)).all(|j| {
            (0..segments).filter(|&i| i != j).all(|i| {
                let (a, b) = (row[j], row[j + 1]);
                let (p, q) = (row[i], row[i + 1]);
                if i.abs_diff(j) == 1 {
                    // They share one vertex; compare what lies outside its
                    // radius.
                    let (vertex, far_j, far_i) = if i == j + 1 { (b, a, q) } else { (a, b, p) };
                    match (clipped(vertex, far_j, apart), clipped(vertex, far_i, apart)) {
                        (Some(from_j), Some(from_i)) => {
                            segment_gap(from_j, far_j, from_i, far_i) > apart
                        }
                        _ => true,
                    }
                } else {
                    segment_gap(a, b, p, q) > apart
                }
            })
        })
    })
}

/// The point `radius` from `vertex` toward `far`, or `None` when `far` is
/// within it.
fn clipped(vertex: Point3, far: Point3, radius: f64) -> Option<Point3> {
    let along = far - vertex;
    let length = along.length();
    (length > radius).then(|| vertex + along * (radius / length))
}

/// How many roundings (`f64::EPSILON` times the size of what is rounded)
/// [`segment_gap`] allows each quantity it reads: several times the few
/// each one takes.
const ROUNDING: f64 = 64.0;

/// A lower bound on the distance between the segments `[a, b]` and
/// `[p, q]` that rounding cannot raise, so a gap it reports is there.
///
/// The distance is the least of the four ends' distances to the other
/// segment, unless the closest points of the segments' lines lie inside
/// both segments, when it is the lines' distance `|r · n| / |n|`. Those
/// closest points are `n · (d₂ × r) / |n|²` along the first and
/// `n · (d₁ × r) / |n|²` along the second (`d₁ = b − a`, `d₂ = q − p`,
/// `n = d₁ × d₂`, `r = a − p`).
///
/// For nearly parallel segments rounding decides that wrongly: the usual
/// closed form's determinant `|d₁|²|d₂|² − (d₁ · d₂)²` rounds to zero for
/// (0, 0) → (64, 0) against (0, −2⁻²²) → (64, 2⁻²²), and it then read
/// 2⁻²² for two segments that cross at (32, 0). So the decision is filtered
/// (Shewchuk): taken in rounded arithmetic where it is further from its
/// boundary than its rounding, and otherwise in exact arithmetic
/// ([`expansion`]). The lines' distance is then a bound below it, its
/// rounding taken off, and the result is lowered by the rounding of the
/// ends' distances.
pub(super) fn segment_gap(a: Point3, b: Point3, p: Point3, q: Point3) -> f64 {
    let size = [a, b, p, q]
        .iter()
        .flat_map(|point| point.0)
        .fold(0.0_f64, |size, x| size.max(x.abs()));
    let gap = |distance: f64| (ROUNDING * f64::EPSILON).mul_add(-size, distance).max(0.0);
    let ends = point_segment_distance(a, p, q)
        .min(point_segment_distance(b, p, q))
        .min(point_segment_distance(p, a, b))
        .min(point_segment_distance(q, a, b));
    let (d1, d2, r) = (b - a, q - p, a - p);
    let (l1, l2, lr) = (d1.length(), d2.length(), r.length());
    if !(l1 > 0.0 && l2 > 0.0) {
        // A point against a segment: its ends' distance.
        return gap(ends);
    }
    let slack = ROUNDING * f64::EPSILON;
    let normal = d1.cross(d2);
    let length = normal.length();
    let normal_error = slack * l1 * l2;
    let square = length * length;
    let square_error = slack * (l1 * l2) * (l1 * l2);
    // Each closest point's numerator, against `0` and `|n|²`, beyond its
    // rounding and the denominator's.
    let along = [
        (normal.dot(d2.cross(r)), slack * l1 * l2 * l2 * lr),
        (normal.dot(d1.cross(r)), slack * l1 * l2 * l1 * lr),
    ];
    if along.iter().any(|&(numerator, error)| {
        numerator + error < 0.0 || numerator - error > square + square_error
    }) {
        return gap(ends);
    }
    if length > normal_error
        && along.iter().all(|&(numerator, error)| {
            numerator - error >= 0.0 && numerator + error <= square - square_error
        })
    {
        let line = (r.dot(normal).abs() - slack * lr * l1 * l2) / (length + normal_error);
        return gap(ends.min(line));
    }
    match exact_line_distance(a, b, p, q) {
        Some(line) => gap(ends.min(line)),
        None => gap(ends),
    }
}

/// The distance between the lines of `[a, b]` and `[p, q]`, less its
/// rounding, when their closest points lie inside both segments, decided
/// exactly; `None` when they do not, or the lines are parallel.
fn exact_line_distance(a: Point3, b: Point3, p: Point3, q: Point3) -> Option<f64> {
    let (d1, d2, r) = (
        ExactVec::between(a, b),
        ExactVec::between(p, q),
        ExactVec::between(p, a),
    );
    let normal = d1.cross(&d2);
    let square = normal.dot(&normal);
    if square.sign() == 0 {
        return None;
    }
    let inside =
        |numerator: Expansion| numerator.sign() >= 0 && square.minus(&numerator).sign() >= 0;
    if !(inside(normal.dot(&d2.cross(&r))) && inside(normal.dot(&d1.cross(&r)))) {
        return None;
    }
    // Each estimate is within a few roundings of its exact value.
    let line = normal.dot(&r).estimate().abs() / square.estimate().sqrt();
    Some(line * 16.0f64.mul_add(-f64::EPSILON, 1.0))
}

/// The distance from `point` to the segment `[p, q]`.
fn point_segment_distance(point: Point3, p: Point3, q: Point3) -> f64 {
    let along = q - p;
    let square = along.length_squared();
    let t = if square > 0.0 {
        ((point - p).dot(along) / square).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (point - (p + along * t)).length()
}

/// Whether each side's carried contact lies within [`SUPPORT_SHARE`] of
/// `linear` of the face that side's walked contact edge trims there
/// (`supports`), and the two new trim segments beside it within `linear`
/// of it, or, on a curved face whose chord to the next station (`chord_to`)
/// already strayed further, within that chord's own deviation (plus the
/// carried contact's share). A new segment's deviation is its largest, in
/// closed form or a bound above it ([`segment_deviation`]); a face it has
/// none for is not certified. The chord's, which only widens the
/// allowance, is a bound below it ([`segment_deviation_floor`]): on a
/// torus the bound above may be several times the chord's true deviation,
/// and an allowance read from it would pass a segment further off the face
/// than both `linear` and the chord.
pub(super) fn trims_on_supports(
    supports: [&FaceSurface; 2],
    rows: [&[Point3]; 2],
    end: End,
    chord_to: [Point3; 2],
    linear: f64,
) -> bool {
    (0..2).all(|k| {
        let row = rows[k];
        let (shared, carried, next) = (row[end.join], row[end.carried], row[end.next]);
        let face = supports[k];
        let (Some(at_carried), Some(chord)) = (
            segment_deviation(face, carried, carried),
            segment_deviation_floor(face, shared, chord_to[k]),
        ) else {
            return false;
        };
        let allowance = linear.max(chord) + SUPPORT_SHARE * linear;
        at_carried <= SUPPORT_SHARE * linear
            && [(shared, carried), (carried, next)]
                .iter()
                .all(|&(a, b)| segment_deviation(face, a, b).is_some_and(|off| off <= allowance))
    })
}

/// The largest distance of the segment `[a, b]` from `face`'s surface:
/// exact for a plane, a cylinder or a sphere, and a bound for a torus (the
/// ends' exact distances plus the sag the torus's curvature allows over the
/// segment). `None` for a surface it has no closed form or bound for (a
/// cone or a NURBS surface), or a torus segment that reaches its axis or
/// its centre circle.
pub(super) fn segment_deviation(face: &FaceSurface, a: Point3, b: Point3) -> Option<f64> {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let span = b - a;
    match face {
        FaceSurface::Plane { normal, d } => {
            let length = normal.length();
            if length <= 0.0 || !length.is_finite() {
                return None;
            }
            let off = |point: Point3| ((point - origin).dot(*normal) - d).abs() / length;
            Some(off(a).max(off(b)))
        }
        FaceSurface::Cylinder(cylinder) => {
            let axis = cylinder.axis().normalize().ok()?;
            let flat = |v: Vec3| v - axis * v.dot(axis);
            Some(round_deviation(
                flat(a - cylinder.origin()),
                flat(span),
                cylinder.radius(),
            ))
        }
        FaceSurface::Sphere(sphere) => {
            Some(round_deviation(a - sphere.center(), span, sphere.radius()))
        }
        FaceSurface::Torus(torus) => {
            let (major, minor) = (torus.major_radius(), torus.minor_radius());
            // The distance from the torus's centre circle, which is
            // 1-Lipschitz, and whose Hessian's eigenvalues are 0, 1/g round
            // the tube and at most 1/(major − g) along the circle.
            let core = torus_core(torus)?;
            let (from, to) = (core(a), core(b));
            let ends = (from - minor).abs().max((to - minor).abs());
            let length = span.length();
            if length == 0.0 {
                return Some(ends);
            }
            let low = from.min(to) - 0.5 * length;
            let high = from.max(to) + 0.5 * length;
            if low <= 0.0 || high >= major {
                return None;
            }
            let curvature = (1.0 / low).max(1.0 / (major - high));
            Some(ends + curvature * length * length / 8.0)
        }
        FaceSurface::Cone(_) | FaceSurface::Nurbs(_) => None,
    }
}

/// The distance of a point from `torus`'s centre circle, the circle its
/// tube's centre runs round; `None` for a torus without an axis.
fn torus_core(torus: &ToroidalSurface) -> Option<impl Fn(Point3) -> f64 + '_> {
    let axis = torus.z_axis().normalize().ok()?;
    let major = torus.major_radius();
    Some(move |point: Point3| {
        let offset = point - torus.center();
        let height = offset.dot(axis);
        ((offset - axis * height).length() - major).hypot(height)
    })
}

/// How many spans [`segment_deviation_floor`] cuts a torus segment into.
const FLOOR_SPANS: u32 = 16;

/// A bound below the largest distance of the segment `[a, b]` from `face`'s
/// surface: [`segment_deviation`] itself where that is exact (a plane, a
/// cylinder or a sphere), and on a torus the largest exact distance from it
/// of the points that cut the segment into [`FLOOR_SPANS`] equal spans, its
/// ends included. `None` where [`segment_deviation`] has none.
pub(super) fn segment_deviation_floor(face: &FaceSurface, a: Point3, b: Point3) -> Option<f64> {
    let FaceSurface::Torus(torus) = face else {
        return segment_deviation(face, a, b);
    };
    segment_deviation(face, a, b)?;
    let core = torus_core(torus)?;
    let minor = torus.minor_radius();
    Some(
        (0..=FLOOR_SPANS)
            .map(|i| (core(a + (b - a) * (f64::from(i) / f64::from(FLOOR_SPANS))) - minor).abs())
            .fold(0.0, f64::max),
    )
}

/// The largest `|ρ − radius|` along `start + t · span`, `t ∈ [0, 1]`, where
/// `ρ` is the length of that vector: convex in `t`, so largest beyond the
/// radius at an end and largest inside it at the closest point.
fn round_deviation(start: Vec3, span: Vec3, radius: f64) -> f64 {
    let ends = (start.length() - radius)
        .abs()
        .max(((start + span).length() - radius).abs());
    let square = span.length_squared();
    let t = if square > 0.0 {
        (-start.dot(span) / square).clamp(0.0, 1.0)
    } else {
        0.0
    };
    ends.max(radius - (start + span * t).length())
}

/// Whether `surface` meets `form`'s exact face G1 along the circle of
/// `section`, the band's column at `v`, as the public G1 query reads it:
///
/// - At the query's samples, a quarter, half and three quarters along the
///   circle edge the band's loop uses, with each face's normal found the
///   way the query finds it (`FaceSurface::project_point`, then
///   `FaceSurface::normal`).
/// - At nine points of the band's own column, with the band's normal there
///   evaluated directly, which a projection that stops early cannot hide.
///
/// Both within [`G1_SHARE`] of [`G1_QUERY`]. Normals are compared up to
/// sign; the faces' orientation is decided apart from the column.
pub(super) fn join_is_g1(
    form: &RunForm,
    section: &CircSection,
    surface: &NurbsSurface,
    v: f64,
) -> bool {
    let (Some(normal), Some(corner), Ok(exact)) = (
        form.section_normal(section.center),
        form.corner(section.center),
        form.surface(),
    ) else {
        return false;
    };
    let Ok(circle) = Circle3D::new(section.center, normal, section.radius) else {
        return false;
    };
    let band = FaceSurface::Nurbs(surface.clone());
    let queried = |face: &FaceSurface, point: Point3| -> Option<Vec3> {
        let (u, v) = face.project_point(point)?;
        face.normal(u, v).normalize().ok()
    };
    let aligned = |a: Option<Vec3>, b: Option<Vec3>| match (a, b) {
        (Some(a), Some(b)) => 1.0 - a.dot(b).abs() <= G1_SHARE * G1_QUERY,
        _ => false,
    };
    let (_, start, sweep) = end_arc_span(&circle, section.p1, section.p2, corner);
    let at_samples = [0.25, 0.5, 0.75].iter().all(|&fraction| {
        let point = ParametricCurve::evaluate(&circle, sweep.mul_add(fraction, start));
        aligned(queried(&exact, point), queried(&band, point))
    });
    at_samples
        && (0..=8).all(|i| {
            let u = f64::from(i) / 8.0;
            let point = ParametricSurface::evaluate(surface, u, v);
            aligned(
                queried(&exact, point),
                ParametricSurface::normal(surface, u, v).normalize().ok(),
            )
        })
}

/// Whether the circle edge `edge`, as assembled, joins the run's `exact`
/// face and the walked `band` G1 as the public G1 query reads it
/// (`remus_operations::query::edge_is_g1`): at the edge's own samples, a
/// quarter, half and three quarters along its stored domain between its
/// vertices, each face's normal found by projecting the sample onto it
/// (`FaceSurface::project_point`, then `FaceSurface::normal`), the two
/// within [`G1_SHARE`] of [`G1_QUERY`]. Normals are compared up to sign, as
/// in [`join_is_g1`]. An edge without an authoritative domain, or a sample
/// either face cannot place, is not G1.
///
/// # Errors
///
/// `edge` or one of its vertices is not in `topo`.
pub(super) fn assembled_join_is_g1(
    topo: &Topology,
    edge: EdgeId,
    exact: &FaceSurface,
    band: &FaceSurface,
) -> Result<bool, BlendError> {
    let edge = topo.edge(edge)?;
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    let Ok((t0, t1)) = edge.strict_domain() else {
        return Ok(false);
    };
    let normal = |face: &FaceSurface, point: Point3| -> Option<Vec3> {
        let (u, v) = face.project_point(point)?;
        face.normal(u, v).normalize().ok()
    };
    Ok([0.25, 0.5, 0.75].iter().all(|&fraction| {
        let point =
            edge.curve()
                .evaluate_with_endpoints((t1 - t0).mul_add(fraction, t0), start, end);
        match (normal(exact, point), normal(band, point)) {
            (Some(a), Some(b)) => 1.0 - a.dot(b).abs() <= G1_SHARE * G1_QUERY,
            _ => false,
        }
    }))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::surfaces::{CylindricalSurface, SphericalSurface};

    use super::*;

    #[test]
    fn a_chord_of_a_round_sags_by_its_sagitta() {
        let cylinder = FaceSurface::Cylinder(
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 10.0)
                .unwrap(),
        );
        // A chord of 0.2 rad, rising along the axis as it goes.
        let (a, b) = (
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0 * 0.2_f64.cos(), 10.0 * 0.2_f64.sin(), 3.0),
        );
        let sagitta = 10.0 * (1.0 - 0.1_f64.cos());
        let off = segment_deviation(&cylinder, a, b).unwrap();
        assert!((off - sagitta).abs() < 1e-12, "{off} {sagitta}");
        // Outside the round the ends are furthest.
        let out = Point3::new(10.5, 0.0, 0.0);
        assert!((segment_deviation(&cylinder, out, out).unwrap() - 0.5).abs() < 1e-12);
        let sphere =
            FaceSurface::Sphere(SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 10.0).unwrap());
        let b = Point3::new(10.0 * 0.2_f64.cos(), 10.0 * 0.2_f64.sin(), 0.0);
        assert!((segment_deviation(&sphere, a, b).unwrap() - sagitta).abs() < 1e-12);
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 2.0),
            d: 2.0,
        };
        let (low, high) = (Point3::new(0.0, 0.0, 0.5), Point3::new(5.0, 0.0, 1.25));
        assert!((segment_deviation(&plane, low, high).unwrap() - 0.5).abs() < 1e-15);
        // No closed form for a free-form face: not certified.
        assert!(
            segment_deviation(
                &FaceSurface::Cone(
                    remus_math::surfaces::ConicalSurface::new(
                        Point3::new(0.0, 0.0, 0.0),
                        Vec3::new(0.0, 0.0, 1.0),
                        0.3
                    )
                    .unwrap()
                ),
                a,
                b
            )
            .is_none()
        );
    }

    #[test]
    fn a_torus_bound_holds_the_sampled_deviation() {
        let torus = ToroidalSurface::new(Point3::new(1.0, 2.0, 3.0), 5.0, 1.0).unwrap();
        let face = FaceSurface::Torus(torus.clone());
        let on = |u: f64, v: f64| ParametricSurface::evaluate(&torus, u, v);
        for (from, to) in [
            ((0.0, 0.0), (0.05, 0.0)),
            ((0.0, 1.0), (0.02, 1.2)),
            ((1.0, 3.0), (1.01, 3.3)),
        ] {
            let (a, b) = (on(from.0, from.1), on(to.0, to.1));
            let bound = segment_deviation(&face, a, b).unwrap();
            // The point's distance from the torus, sampled finely.
            let sampled = (0..=256)
                .map(|i| {
                    let offset = a + (b - a) * (f64::from(i) / 256.0) - torus.center();
                    let height = offset.dot(torus.z_axis());
                    let radial = (offset - torus.z_axis() * height).length();
                    ((radial - 5.0).hypot(height) - 1.0).abs()
                })
                .fold(0.0, f64::max);
            assert!(sampled > 0.0 && bound >= sampled, "{bound} {sampled}");
            // A bound, not a wild one.
            assert!(bound < 10.0 * sampled, "{bound} {sampled}");
        }
    }

    #[test]
    fn segment_gaps_sit_just_below_their_closest_points() {
        let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        // At or below the distance, by no more than the rounding allowed.
        let below = |gap: f64, distance: f64| gap <= distance && distance - gap < 1e-12;
        // Crossing lines, 2 apart.
        assert!(below(
            segment_gap(
                p(-1.0, 0.0, 0.0),
                p(1.0, 0.0, 0.0),
                p(0.0, -1.0, 2.0),
                p(0.0, 1.0, 2.0)
            ),
            2.0
        ));
        // Parallel, overlapping.
        assert!(below(
            segment_gap(
                p(0.0, 0.0, 0.0),
                p(2.0, 0.0, 0.0),
                p(1.0, 0.5, 0.0),
                p(3.0, 0.5, 0.0)
            ),
            0.5
        ));
        // Apart along their line: end to end.
        assert!(below(
            segment_gap(
                p(0.0, 0.0, 0.0),
                p(1.0, 0.0, 0.0),
                p(3.0, 0.0, 0.0),
                p(4.0, 0.0, 0.0)
            ),
            2.0
        ));
        // A point against a segment.
        assert!(below(
            segment_gap(
                p(0.5, 1.0, 0.0),
                p(0.5, 1.0, 0.0),
                p(0.0, 0.0, 0.0),
                p(1.0, 0.0, 0.0)
            ),
            1.0
        ));
    }

    /// The distance between two segments, its closest point found along
    /// the first by ternary search: the distance from a point moving along
    /// one segment to the other is convex.
    fn searched_distance(a: Point3, b: Point3, p: Point3, q: Point3) -> f64 {
        let at = |s: f64| point_segment_distance(a + (b - a) * s, p, q);
        let (mut low, mut high) = (0.0, 1.0);
        for _ in 0..200 {
            let (m1, m2) = ((2.0 * low + high) / 3.0, (low + 2.0 * high) / 3.0);
            if at(m1) <= at(m2) {
                high = m2;
            } else {
                low = m1;
            }
        }
        at(0.5 * (low + high)).min(at(0.0)).min(at(1.0))
    }

    /// #2306, finding 1: two nearly parallel segments that cross. The
    /// closed form's determinant `|d₁|²|d₂|² − (d₁·d₂)²` rounds to zero for
    /// them, and it read the ends' 2⁻²² apart for segments that meet at
    /// (32, 0).
    #[test]
    fn nearly_parallel_segments_that_cross_leave_no_gap() {
        let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        let tiny = 2.0_f64.powi(-22);
        let (a, b) = (p(0.0, 0.0, 0.0), p(64.0, 0.0, 0.0));
        let (c, d) = (p(0.0, -tiny, 0.0), p(64.0, tiny, 0.0));
        let (d1, d2) = (b - a, d - c);
        assert_eq!(
            d1.length_squared()
                .mul_add(d2.length_squared(), -(d1.dot(d2) * d1.dot(d2)))
                .to_bits(),
            0.0_f64.to_bits(),
            "the determinant rounds away"
        );
        for (first, second) in [((a, b), (c, d)), ((c, d), (a, b)), ((b, a), (c, d))] {
            assert_eq!(
                segment_gap(first.0, first.1, second.0, second.1).to_bits(),
                0.0_f64.to_bits()
            );
        }
        // Lifted 1e-9 off each other, they pass that far apart, no
        // further.
        let lift = Vec3::new(0.0, 0.0, 1e-9);
        let gap = segment_gap(a, b, c + lift, d + lift);
        assert!(gap <= 1e-9, "{gap}");
    }

    /// The gap stays at or below the distance for segments in every
    /// relation, nearly parallel ones included, and close below it where
    /// the segments meet at an angle.
    #[test]
    fn segment_gaps_never_exceed_the_distance() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            #[allow(clippy::cast_precision_loss)]
            let unit = (state >> 11) as f64 / (1_u64 << 53) as f64;
            2.0f64.mul_add(unit, -1.0)
        };
        for case in 0..4000 {
            let mut point =
                |scale: f64| Point3::new(scale * next(), scale * next(), scale * next());
            let (a, b) = (point(50.0), point(50.0));
            let (p, q) = if case % 2 == 0 {
                // Nearly parallel to the first, offset and tilted a little.
                let shift = Vec3::new(next(), next(), next()) * 1e-6;
                let tilt =
                    Vec3::new(next(), next(), next()) * 10f64.powf(-3.0 - 9.0 * next().abs());
                (a + shift + (b - a) * (0.3 * next()), b + shift + tilt)
            } else {
                (point(50.0), point(50.0))
            };
            let gap = segment_gap(a, b, p, q);
            let distance = searched_distance(a, b, p, q).min(searched_distance(p, q, a, b));
            assert!(gap <= distance, "case {case}: gap {gap} above {distance}");
            let (d1, d2) = (b - a, q - p);
            let sine = d1.cross(d2).length() / (d1.length() * d2.length());
            if sine > 1e-3 {
                assert!(
                    distance - gap < 1e-9,
                    "case {case}: gap {gap} far below {distance}"
                );
            }
        }
    }

    /// A cylinder run along the x axis, for its level.
    fn along_x() -> RunForm {
        RunForm::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(1.0, 0.0, 0.0),
            radius: 1.0,
            normals: [Vec3::new(0.0, -1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)],
            edge_point: Point3::new(0.0, -1.0, 1.0),
        }
    }

    /// #2306, finding 1, in a contact row: the new segment from the shared
    /// contact to the carried one crosses the row's return, nearly parallel
    /// to it, 2⁻²² from its ends. The closed form read that as further apart
    /// than the linear tolerance (1e-7) and certified the row. Every other
    /// pair of segments is that far apart or more: the row climbs out of
    /// the plane before it returns, so it doubles back on nothing else.
    #[test]
    fn a_row_crossing_itself_nearly_parallel_is_not_simple() {
        let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        let tiny = 2.0_f64.powi(-22);
        let row = [
            p(0.0, -tiny, 0.0),
            p(64.0, tiny, 0.0),
            p(128.0, 0.0, 0.0),
            p(128.0, 0.0, 1.0),
            p(64.0, 0.0, 0.0),
            p(0.0, 0.0, 0.0),
        ];
        let end = End {
            join: 0,
            carried: 1,
            next: 2,
            away: 1.0,
            v: 0.0,
        };
        assert!(!simple_trims(&along_x(), [&row, &row], end, &[1], 1e-7));
        // Without the return the same row is simple.
        assert!(simple_trims(
            &along_x(),
            [&row[..3], &row[..3]],
            end,
            &[1],
            1e-7
        ));
    }

    /// #2306, finding 3: a torus chord's bound above can be several times
    /// its true deviation. Read as the allowance, it passed a new trim
    /// segment 8e-6 off the torus beside a chord only 2.1e-6 off it.
    #[test]
    fn a_torus_chord_widens_the_allowance_only_by_its_own_deviation() {
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 5.0, 1.0).unwrap();
        let face = FaceSurface::Torus(torus);
        // The chord runs 0.01 round the outer equator, radius 6.
        let turn = 0.01_f64 / 6.0;
        let shared = Point3::new(6.0, 0.0, 0.0);
        let chord_to = Point3::new(6.0 * turn.cos(), 6.0 * turn.sin(), 0.0);
        let chord_off = 6.0 * (1.0 - (0.5 * turn).cos());
        let chord_bound = segment_deviation(&face, shared, chord_to).unwrap();
        assert!(chord_bound > 5.0 * chord_off, "{chord_bound} {chord_off}");
        let floor = segment_deviation_floor(&face, shared, chord_to).unwrap();
        assert!((floor - chord_off).abs() < 1e-12, "{floor} {chord_off}");
        // The carried contact 8e-3 round the tube: on the torus, and its
        // segment from the shared contact sags 1 − cos 4e-3 ≈ 8e-6 off it.
        let across = 8e-3_f64;
        let carried = Point3::new(5.0 + across.cos(), 0.0, across.sin());
        let sag = 1.0 - (0.5 * across).cos();
        let bound = segment_deviation(&face, shared, carried).unwrap();
        assert!(
            sag > chord_off + 1e-7 && bound < chord_bound,
            "{sag} {bound}"
        );
        let row = [shared, carried, carried];
        let end = End {
            join: 0,
            carried: 1,
            next: 2,
            away: 1.0,
            v: 0.0,
        };
        assert!(!trims_on_supports(
            [&face, &face],
            [&row, &row],
            end,
            [chord_to, chord_to],
            1e-7
        ));
        // A carried contact whose segment sags no more than the chord is
        // kept.
        let across = 1e-3_f64;
        let carried = Point3::new(5.0 + across.cos(), 0.0, across.sin());
        let row = [shared, carried, carried];
        assert!(trims_on_supports(
            [&face, &face],
            [&row, &row],
            end,
            [chord_to, chord_to],
            1e-7
        ));
    }
}
