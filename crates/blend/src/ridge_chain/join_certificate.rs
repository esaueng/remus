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

use remus_math::curves::Circle3D;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::traits::{ParametricCurve, ParametricSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::face::FaceSurface;

use super::exact_runs::{RunForm, SUPPORT_SHARE};
use crate::fillet_builder::end_arc_span;
use crate::section::CircSection;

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
///   [`SEPARATION`] times `linear` of another segment of the row. Two
///   neighbouring segments are compared outside that radius of the vertex
///   they share, where they meet by construction.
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
                            segment_distance(from_j, far_j, from_i, far_i) > apart
                        }
                        _ => true,
                    }
                } else {
                    segment_distance(a, b, p, q) > apart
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

/// The distance between the segments `[a, b]` and `[p, q]`, by the closest
/// points of their lines clamped to the segments (Ericson, *Real-Time
/// Collision Detection*, §5.1.9).
pub(super) fn segment_distance(a: Point3, b: Point3, p: Point3, q: Point3) -> f64 {
    let d1 = b - a;
    let d2 = q - p;
    let r = a - p;
    let (aa, ee, f) = (d1.length_squared(), d2.length_squared(), d2.dot(r));
    let (s, t) = if aa <= f64::MIN_POSITIVE && ee <= f64::MIN_POSITIVE {
        (0.0, 0.0)
    } else if aa <= f64::MIN_POSITIVE {
        (0.0, (f / ee).clamp(0.0, 1.0))
    } else {
        let c = d1.dot(r);
        if ee <= f64::MIN_POSITIVE {
            ((-c / aa).clamp(0.0, 1.0), 0.0)
        } else {
            let bb = d1.dot(d2);
            let denom = aa.mul_add(ee, -(bb * bb));
            let mut s = if denom > 0.0 {
                (bb.mul_add(f, -(c * ee)) / denom).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let mut t = bb.mul_add(s, f) / ee;
            if t < 0.0 {
                t = 0.0;
                s = (-c / aa).clamp(0.0, 1.0);
            } else if t > 1.0 {
                t = 1.0;
                s = ((bb - c) / aa).clamp(0.0, 1.0);
            }
            (s, t)
        }
    };
    ((a + d1 * s) - (p + d2 * t)).length()
}

/// Whether each side's carried contact lies within [`SUPPORT_SHARE`] of
/// `linear` of the face that side's walked contact edge trims there
/// (`supports`), and the two new trim segments beside it within `linear`
/// of it, or, on a curved face whose chord to the next station (`chord_to`)
/// already strayed further, within that chord's own deviation (plus the
/// carried contact's share). Every deviation is the segment's largest, in
/// closed form or a bound ([`segment_deviation`]); a face it has none for
/// is not certified.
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
            segment_deviation(face, shared, chord_to[k]),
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
            let axis = torus.z_axis().normalize().ok()?;
            let (major, minor) = (torus.major_radius(), torus.minor_radius());
            // The distance from the torus's centre circle, which is
            // 1-Lipschitz, and whose Hessian's eigenvalues are 0, 1/g round
            // the tube and at most 1/(major − g) along the circle.
            let core = |point: Point3| {
                let offset = point - torus.center();
                let height = offset.dot(axis);
                ((offset - axis * height).length() - major).hypot(height)
            };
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::surfaces::{CylindricalSurface, SphericalSurface, ToroidalSurface};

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
    fn segments_measure_their_closest_points() {
        let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        // Crossing lines, 2 apart.
        assert!(
            (segment_distance(
                p(-1.0, 0.0, 0.0),
                p(1.0, 0.0, 0.0),
                p(0.0, -1.0, 2.0),
                p(0.0, 1.0, 2.0)
            ) - 2.0)
                .abs()
                < 1e-15
        );
        // Parallel, overlapping.
        assert!(
            (segment_distance(
                p(0.0, 0.0, 0.0),
                p(2.0, 0.0, 0.0),
                p(1.0, 0.5, 0.0),
                p(3.0, 0.5, 0.0)
            ) - 0.5)
                .abs()
                < 1e-15
        );
        // Apart along their line: end to end.
        assert!(
            (segment_distance(
                p(0.0, 0.0, 0.0),
                p(1.0, 0.0, 0.0),
                p(3.0, 0.0, 0.0),
                p(4.0, 0.0, 0.0)
            ) - 2.0)
                .abs()
                < 1e-15
        );
        // A point against a segment.
        assert!(
            (segment_distance(
                p(0.5, 1.0, 0.0),
                p(0.5, 1.0, 0.0),
                p(0.0, 0.0, 0.0),
                p(1.0, 0.0, 0.0)
            ) - 1.0)
                .abs()
                < 1e-15
        );
    }
}
