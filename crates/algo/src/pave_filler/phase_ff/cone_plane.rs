//! Sections of a cone by planes parallel to its axis (rational hyperbolas)
//! and by planes through its apex (rulings).
use super::{RawCurve, circle_bbox};
use remus_math::{
    aabb::Aabb3,
    curves::Circle3D,
    nurbs::curve::NurbsCurve,
    surfaces::ConicalSurface,
    vec::{Point3, Vec3},
};
use remus_topology::edge::EdgeCurve;

/// Central projection of a rational circle arc preserves its degree and
/// yields the exact hyperbola, rather than interpolating samples on it.
pub(super) fn parallel_section(
    cone: &ConicalSurface,
    normal: Vec3,
    d: f64,
    v_max: f64,
) -> Option<Vec<RawCurve>> {
    let length = normal.length();
    if !length.is_finite() || length <= 0.0 || !v_max.is_finite() || v_max <= 0.0 {
        return None;
    }
    let normal = normal * (1.0 / length);
    let d = d / length;
    let axis = cone.axis();
    if normal.dot(axis).abs() > 1e-12 {
        return None;
    }
    let apex = cone.apex();
    let distance = d - normal.dot(apex - Point3::new(0.0, 0.0, 0.0));
    if distance.abs() <= 1e-12 {
        return None;
    }
    let radial = (normal - axis * normal.dot(axis)).normalize().ok()? * distance.signum();
    let tangent = axis.cross(radial);
    let (s, c) = cone.half_angle().sin_cos();
    let fraction = distance.abs() / (v_max * c);
    if !(0.0..1.0).contains(&fraction) {
        return Some(Vec::new());
    }
    let limit = fraction.acos();
    // Two arcs keep every projective control weight positive, even when
    // the finite section approaches the asymptotes.
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (arc, (lo, hi)) in [(-limit, 0.0), (0.0, limit)].into_iter().enumerate() {
        let mid = f64::midpoint(lo, hi);
        let w = ((hi - lo) / 2.0).cos();
        for (control, (u, cw)) in [(lo, 1.0), (mid, w), (hi, 1.0)].into_iter().enumerate() {
            if arc == 1 && control == 0 {
                continue;
            }
            let g = axis * s + (radial * u.cos() + tangent * u.sin()) * (c / cw);
            let denominator = normal.dot(g);
            let weight = cw * denominator / distance;
            if !weight.is_finite() || weight <= 0.0 {
                return None;
            }
            points.push(apex + g * (distance / denominator));
            weights.push(weight);
        }
    }
    let curve = NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        points,
        weights,
    )
    .ok()?;
    let p_start = curve.evaluate(0.0);
    let p_end = curve.evaluate(1.0);
    let bbox = Aabb3::try_from_points(curve.control_points().iter().copied())?;
    Some(vec![RawCurve {
        curve: EdgeCurve::NurbsCurve(curve),
        bbox,
        t_range: (0.0, 1.0),
        p_start,
        p_end,
    }])
}

/// The section of a cone by a plane through its apex: the two rulings the
/// plane holds, from the apex out to `v_max`. Empty where the plane meets the
/// cone at the apex alone or touches it along one ruling, to the rounding of
/// its numbers, neither of which splits a face.
///
/// `None` where the plane misses the apex by more than `tol`, as the apex
/// vertex is not on the plane for the earlier phases either; where it passes
/// nearer, but what it really cuts strays from this reading by more than
/// `tol` (8e-8 off the apex of a cone 5e-5 high and 6 in radius, it cuts a
/// circle of radius 1e-2); where it cuts into the cone's far rim by more than
/// rounding but less than `tol` and a billionth of the rim's radius, where the
/// rulings it holds are far apart by then (1e-9 into a rim of 6 they end 2e-4
/// apart); and for a face whose generator interval `band` reaches below the
/// apex, which the ruling splitter leaves alone.
///
/// A generator `g(u) = a sin α + cos α (x cos u + y sin u)` lies in the plane
/// where `n · g(u) = 0`, that is `|p| cos(u − φ) = −(n · a) tan α` with `p`
/// the part of `n` square to the axis `a` and `φ` its angle. A plane `o` off
/// the apex meets it at the slant `o / (n · g(u))` instead. That is nearest
/// the apex on one of the two generators square to the rulings' plane, no
/// farther than `|o| / (|p| cos α − |n · a| sin α)` from it, and each branch
/// runs on from there nearer than that to the ruling it stands for.
pub(super) fn section_through_apex(
    cone: &ConicalSurface,
    normal: Vec3,
    d: f64,
    band: Option<(f64, f64)>,
    v_max: f64,
    tol: f64,
) -> Option<Vec<RawCurve>> {
    let length = normal.length();
    if !length.is_finite() || length <= 0.0 || !v_max.is_finite() || v_max <= 0.0 {
        return None;
    }
    if band.is_some_and(|(low, _)| low < -tol) {
        return None;
    }
    let normal = normal * (1.0 / length);
    let apex = cone.apex();
    let offset = d / length - normal.dot(apex - Point3::new(0.0, 0.0, 0.0));
    if !offset.is_finite() || offset.abs() > tol {
        return None;
    }
    let axis = cone.axis();
    // A direction stated 1e-162 long rounds as it is made a unit one, and
    // keeps neither its length nor its way.
    let unit = |v: Vec3| (v.length() - 1.0).abs() <= 1e-12;
    if !(unit(normal) && unit(axis)) {
        return None;
    }
    let along = normal.dot(axis);
    let radial = normal - axis * along;
    let across = radial.length();
    let (s, c) = cone.half_angle().sin_cos();
    let reach = offset.abs() / (across * c - along.abs() * s).abs();
    if across * c <= f64::EPSILON {
        return (reach <= tol).then(Vec::new);
    }
    let ratio = -(along * s) / (across * c);
    // The plane passes `ratio` of the rim's radius from the axis there, give
    // or take its own offset, and as much nearer the apex.
    let rim = v_max * c;
    let dip = rim * (1.0 - ratio.abs());
    // What the numbers round: the plane's lean over the cone's length, and
    // the coordinates of the apex the plane's equation reads. A cut no deeper
    // than that is none, as long as that is within the tolerance too. Over a
    // longer cone (one 1e11 long rounds by 2e-5), or farther out, a cut so
    // shallow may be real: nothing beyond one spacing is read as none there,
    // and what cannot be told is left to the general section.
    let read = |n: f64, at: f64| (n * at).abs();
    let spacing = f64::EPSILON * v_max;
    let own = (16.0 * spacing).min(tol).max(spacing);
    let placed = 16.0
        * f64::EPSILON
        * (read(normal.x(), apex.x()) + read(normal.y(), apex.y()) + read(normal.z(), apex.z()));
    let touches = dip.max(0.0) + offset.abs() / across <= own + placed.min(1e-12 * rim).min(tol);
    if touches || (dip < 0.0 && reach <= tol) {
        return Some(Vec::new());
    }
    // Both move the plane along its normal, and the cut by that over `across`:
    // on a cone 2e-8 from flat, 5e7 times as far.
    let told = 4.0f64.mul_add(spacing, placed) / across;
    if dip <= tol.min(1e-9 * rim).max(told) || 2.0 * reach > tol {
        return None;
    }
    let e1 = radial * (1.0 / across);
    let e2 = axis.cross(e1);
    let half = (1.0 - ratio * ratio).sqrt();
    Some(
        [half, -half]
            .into_iter()
            .map(|side| {
                let ruling = axis * s + (e1 * ratio + e2 * side) * c;
                let end = apex + ruling * v_max;
                RawCurve {
                    curve: EdgeCurve::Line,
                    bbox: Aabb3::from_points([apex, end]),
                    t_range: (0.0, v_max),
                    p_start: apex,
                    p_end: end,
                }
            })
            .collect(),
    )
}

/// The circle a plane square to the cone's axis but for rounding cuts from
/// it, about where the axis meets the plane; empty where that is behind the
/// apex.
///
/// A placement turns a plane's normal and a cone's axis by a few roundings
/// each, and the closed form of `remus_math` names the section a circle only
/// within four of them, and an ellipse from `1e-12` rad: between the two it
/// is left to a sampled chain, whose fitted spline does not split a wall
/// from rim to rim. The circle lies in the plane, and off the cone by at most
/// the tilt over its radius, along the axis and across it.
///
/// `None` for any other plane, one through the apex among them.
pub(super) fn section_across(
    cone: &ConicalSurface,
    normal: Vec3,
    d: f64,
    tol: f64,
) -> Option<Vec<RawCurve>> {
    let axis = cone.axis();
    let tilt = normal.cross(axis).length() / normal.length();
    if !(4.0 * f64::EPSILON..1e-12).contains(&tilt) {
        return None;
    }
    let apex = cone.apex();
    let height = (d - normal.dot(apex - Point3::new(0.0, 0.0, 0.0))) / normal.dot(axis);
    if !height.is_finite() || height.abs() <= tol {
        return None;
    }
    if height < 0.0 {
        return Some(Vec::new());
    }
    let slope = cone.half_angle().tan().recip();
    let radius = height * slope;
    if tilt * radius * slope.max(1.0) > tol / 16.0 {
        return None;
    }
    let circle = Circle3D::new(apex + axis * height, normal, radius).ok()?;
    let t_range = (0.0, std::f64::consts::TAU);
    Some(vec![RawCurve {
        bbox: circle_bbox(&circle),
        p_start: circle.evaluate(t_range.0),
        p_end: circle.evaluate(t_range.1),
        curve: EdgeCurve::Circle(circle),
        t_range,
    }])
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// The independent cone equation and plane equation hold between knots,
    /// including on reversed and rigidly placed carriers. Interpolating a
    /// chain of cone samples does not satisfy these identities.
    #[test]
    fn rational_sections_satisfy_both_carriers_between_knots() {
        for axis in [
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 0.0, -1.0),
            Vec3::new(0.6, 0.0, 0.8),
        ] {
            let apex = Point3::new(13.0, -7.0, 9.0);
            let cone = ConicalSurface::new(apex, axis, 1.0).unwrap();
            let n = Vec3::new(0.0, 1.0, 0.0);
            for offset in [-0.4, 0.25] {
                let d = n.dot(apex - Point3::new(0.0, 0.0, 0.0)) + offset;
                for normal_scale in [1.0, 3.0] {
                    let sections =
                        parallel_section(&cone, n * normal_scale, d * normal_scale, 8.0).unwrap();
                    assert_eq!(sections.len(), 1);
                    let EdgeCurve::NurbsCurve(curve) = &sections[0].curve else {
                        unreachable!()
                    };
                    assert_eq!(curve.degree(), 2);
                    assert!(curve.is_rational());
                    for k in 0..=80 {
                        let point = curve.evaluate(f64::from(k) / 80.0);
                        let relative = point - apex;
                        let axial = relative.dot(axis);
                        let radial = (relative - axis * axial).length();
                        assert!((n.dot(point - Point3::new(0.0, 0.0, 0.0)) - d).abs() < 2e-13);
                        assert!((radial - axial / 1.0_f64.tan()).abs() < 2e-13);
                        assert!(axial > 0.0);
                        assert!(relative.length() <= 8.0 + 2e-12);
                    }
                }
            }
        }
    }

    #[test]
    fn singular_and_oblique_planes_do_not_claim_parallel_section() {
        let cone =
            ConicalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        assert!(parallel_section(&cone, Vec3::new(1.0, 0.0, 0.0), 0.0, 8.0).is_none());
        assert!(parallel_section(&cone, Vec3::new(1.0, 0.0, 0.1), 0.5, 8.0).is_none());
        assert!(parallel_section(&cone, Vec3::new(1.0, 0.0, 0.0), 0.5, f64::NAN).is_none());
        assert!(
            parallel_section(&cone, Vec3::new(1.0, 0.0, 0.0), 9.0, 8.0)
                .unwrap()
                .is_empty()
        );
    }

    /// The two rulings of a plane through the apex run from there to the far
    /// end, for any placement.
    #[test]
    fn a_plane_through_the_apex_holds_two_rulings() {
        let apex = Point3::new(13.0, -7.0, 9.0);
        let origin = Point3::new(0.0, 0.0, 0.0);
        for axis in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.6, 0.0, -0.8)] {
            for half_angle in [0.2, 1.0, 1.4] {
                let cone = ConicalSurface::new(apex, axis, half_angle).unwrap();
                for band in [(0.0, 8.0), (3.0, 8.0)] {
                    for (u0, u1) in [(0.3, 2.0), (1.0, 1.0 + 3.0), (4.0, 4.001)] {
                        // The plane through two rulings picked by hand.
                        let [a, b] = [u0, u1].map(|u| cone.evaluate(u, 1.0) - apex);
                        let normal = a.cross(b) * 7.0;
                        let d = normal.dot(apex - origin);
                        let found =
                            section_through_apex(&cone, normal, d, Some(band), 8.0, 1e-7).unwrap();
                        assert_eq!(found.len(), 2);
                        for want in [a, b] {
                            let miss = found
                                .iter()
                                .map(|curve| (curve.p_end - apex - want * 8.0).length())
                                .fold(f64::INFINITY, f64::min);
                            assert!(miss < 1e-9, "{axis:?} {half_angle} {u0} {u1}: {miss}");
                        }
                        for curve in found {
                            assert!(matches!(curve.curve, EdgeCurve::Line));
                            assert!((curve.p_start - apex).length() < 1e-15);
                            assert!((curve.t_range.1 - 8.0).abs() < 1e-15);
                        }
                    }
                }
            }
        }
    }

    /// A plane that meets the cone at its apex alone, or along one ruling,
    /// splits nothing. One that misses the apex, and a face that reaches below
    /// it, are left to the other readings.
    #[test]
    fn only_a_plane_through_the_apex_is_read_as_rulings() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let cone = ConicalSurface::new(origin, Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let read = |normal: Vec3, d: f64, band: (f64, f64)| {
            section_through_apex(&cone, normal, d, Some(band), 8.0, 1e-7).map(|found| found.len())
        };
        let up = (0.0, 8.0);
        let square = Vec3::new(0.0, 0.0, 1.0);
        let tangent = cone.normal(0.4, 1.0);
        assert_eq!(read(square, 0.0, up), Some(0));
        assert_eq!(read(tangent, 0.0, up), Some(0));
        assert_eq!(read(tangent - square * 0.01, 0.0, up), Some(0));
        assert_eq!(read(tangent + square * 0.01, 0.0, up), Some(2));
        let along = Vec3::new(1.0, 0.0, 0.0);
        // Off the apex, a plane along the axis cuts a hyperbola whose vertex
        // is `d / cos α` from it.
        let near = 1.0_f64.cos() * 0.5e-7;
        assert_eq!(read(along, 0.99 * near, up), Some(2));
        assert_eq!(read(along, 1.01 * near, up), None);
        assert_eq!(read(along, 1.1e-7, up), None);
        for band in [(-8.0, 8.0), (-8.0, 0.0), (-8.0, -3.0)] {
            assert_eq!(read(along, 0.0, band), None);
        }
        assert_eq!(read(along, f64::NAN, up), None);
        assert!(section_through_apex(&cone, along, 0.0, Some(up), f64::NAN, 1e-7).is_none());
    }

    /// A plane that misses the apex by less than the tolerance still cuts a
    /// real circle from a cone flat enough, or a real strip along the ruling
    /// it nearly touches (review of #2927). Each is empty only where all of
    /// the section is within the tolerance of the apex, or of the ruling.
    #[test]
    fn a_plane_near_the_apex_of_a_flat_cone_is_not_read_as_empty() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let read = |half_angle: f64, normal: Vec3, d: f64| {
            let cone = ConicalSurface::new(origin, up, half_angle).unwrap();
            let v_max = 6.0 / half_angle.cos();
            section_through_apex(&cone, normal, d, Some((0.0, v_max)), v_max, 1e-7)
                .map(|found| found.len())
        };
        for height in [5e-5_f64, 1.5e-6] {
            let half_angle = (height / 6.0).atan();
            for d in [8e-8, -8e-8, 1e-12] {
                assert_eq!(read(half_angle, up, d), None, "{height:e} high, {d:e} off");
            }
            assert_eq!(read(half_angle, up, 0.0), Some(0));
            // The circle stays within the tolerance of the apex.
            assert_eq!(read(half_angle, up, 0.9e-7 * half_angle.sin()), Some(0));
        }
        assert_eq!(read(1.0, up, 8e-8), Some(0));
        // The plane along the ruling at `u = 0`, moved into the cone and off it.
        let tangent = ConicalSurface::new(origin, up, 1.0)
            .unwrap()
            .normal(0.0, 1.0);
        // Even 1e-9 into it, the section ends 1.2e-4 either side of the ruling.
        for d in [1e-12, -1e-12, 1e-9, -1e-9, 1e-8, -1e-8, 9e-8] {
            assert_eq!(read(1.0, tangent, d), None, "{d:e} off a tangent plane");
        }
        assert_eq!(read(1.0, tangent, 0.0), Some(0));
    }

    /// A cone far out is no reason to read a sliver of it as nothing: not
    /// along the plane, where the plane's equation does not see how far, nor
    /// across it, where the equation rounds by more than the sliver is thick
    /// (re-check of #2927). A plane that touches a cone is still told in a
    /// part a thousand out.
    #[test]
    fn a_sliver_cut_from_a_cone_far_out_is_not_read_as_empty() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let read = |to: Vec3, normal: Vec3, off: f64| {
            let cone = ConicalSurface::new(origin + to, up, std::f64::consts::FRAC_PI_4).unwrap();
            let d = normal.dot(to) + off;
            section_through_apex(&cone, normal, d, Some((0.0, 4.0)), 4.0, 1e-7)
                .map(|found| found.len())
        };
        let nearly = Vec3::new(1.0, 0.0, -1.000_000_02);
        for to in [(0.0, 0.0), (0.0, 1e8), (0.0, -1e6), (1e8, 0.0), (1e8, 1e8)] {
            let to = Vec3::new(to.0, to.1, 0.0);
            assert_eq!(read(to, nearly, -5e-8), None, "{to:?}");
        }
        let touching = Vec3::new(1.0, 0.0, -1.0);
        for to in [(0.0, 0.0, 0.0), (1e3, 0.0, -7e2), (0.0, 1e8, 0.0)] {
            let to = Vec3::new(to.0, to.1, to.2);
            assert_eq!(read(to, touching, 0.0), Some(0), "{to:?}");
        }
    }

    /// A needle of a cone, 1e11 long and 1e4 in radius, touched along one
    /// ruling: the plane's lean rounds by 1e-5 over that length, so the two
    /// rulings its numbers give, 0.2 apart at the rim, are none (re-check of
    /// #2927). A plane that really cuts it holds two, and one placed too far
    /// out to tell is left to the general section.
    #[test]
    fn a_plane_touching_a_needle_of_a_cone_holds_no_rulings() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let half_angle = std::f64::consts::FRAC_PI_2 - 1e-7;
        for axis in [
            Vec3::new(1.0, 3.0, 4.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(-2.0, 0.3, 1.0),
        ] {
            for turn in 0..40 {
                let turn = 0.079 + 0.157 * f64::from(turn);
                let read = |out: f64, lean: f64| {
                    let apex = origin + Vec3::new(0.3, -1.0, 0.7) * out;
                    let cone = ConicalSurface::new(apex, axis, half_angle).unwrap();
                    let touching = cone.normal(turn, 1.0).normalize().unwrap();
                    let normal = touching + cone.axis() * lean;
                    let normal = normal * (1.0 / normal.length());
                    let d = normal.dot(apex - origin);
                    section_through_apex(&cone, normal, d, Some((0.0, 1e11)), 1e11, 1e-7)
                        .map(|found| found.len())
                };
                assert_ne!(read(0.0, 0.0), Some(2), "{axis:?} {turn}");
                assert_ne!(read(1e12, 0.0), Some(2), "{axis:?} {turn}");
                let leans = [2e-8, -2e-8].map(|lean| read(0.0, lean));
                assert!(leans.contains(&Some(2)), "{axis:?} {turn}: {leans:?}");
            }
        }
    }

    /// A plane that cuts 3.1e-4 into the rim of a needle 2e11 long, fourteen
    /// times what one spacing of its numbers moves it by, holds two rulings
    /// 5 apart there, both on the plane and the cone (re-check of #2927).
    #[test]
    fn a_shallow_cut_of_a_long_needle_is_not_read_as_a_touch() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let half_angle = std::f64::consts::FRAC_PI_2 - 1e-7;
        let cone = ConicalSurface::new(origin, Vec3::new(0.0, 0.0, 1.0), half_angle).unwrap();
        let normal = Vec3::new(1.0, 0.0, -9.999_999_701_961_939e-8);
        let found = section_through_apex(&cone, normal, 0.0, Some((0.0, 1e11)), 2e11, 1e-7);
        let found = found.unwrap();
        assert_eq!(found.len(), 2);
        assert!((found[0].p_end - found[1].p_end).length() > 4.0);
        for ruling in &found {
            let end = ruling.p_end;
            let from = end - origin;
            assert!(normal.dot(from).abs() < 1e-4, "{end:?} is off the plane");
            let (sine, cosine) = half_angle.sin_cos();
            let off = end.x().hypot(end.y()) * sine - end.z() * cosine;
            assert!(off.abs() < 1e-4, "{end:?} is {off} off the cone");
        }
    }

    /// A plane that meets a flat cone at its apex alone, a third of a spacing
    /// of its normal from touching it along a ruling, holds no two rulings:
    /// its lean across the axis rounds by as much as any number, and the cut
    /// moves by that over so small a lean (re-check of #2927).
    #[test]
    fn a_plane_beside_tangent_to_a_flat_cone_cuts_no_rulings() {
        let axis = Vec3::new(1.0, 3.0, 4.0);
        for (apex, half_angle, v_max, normal, d) in [
            (
                Point3::new(0.0, 0.0, 0.0),
                0.03,
                2e11,
                Vec3::new(
                    -0.216_888_213_283_375_7,
                    -0.602_497_560_351_223_3,
                    -0.768_086_058_140_342_4,
                ),
                0.0,
            ),
            (
                Point3::new(524_288.0, 0.0, 0.0),
                2e-8,
                0.338_573_595_058_365,
                Vec3::new(
                    -0.196_116_144_219_018_8,
                    -0.588_348_390_143_399_7,
                    -0.784_464_549_735_891_5,
                ),
                -102_821.341_020_300_93,
            ),
        ] {
            let cone = ConicalSurface::new(apex, axis, half_angle).unwrap();
            let found = section_through_apex(&cone, normal, d, Some((0.0, v_max)), v_max, 1e-7);
            assert_ne!(found.map(|found| found.len()), Some(2), "{half_angle}");
        }
    }

    /// Directions so short that their lengths round, the axis a fifth longer
    /// than a unit one once made such, tell no section: both planes miss the
    /// cone but for its apex, by 1.2e7 and by 3.5e-5 at its rim (re-check of
    /// #2927).
    #[test]
    fn directions_too_short_to_be_made_unit_ones_tell_no_section() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let short = Vec3::new(0.0, 0.0, 1.667_069_062_113_808e-162);
        let cone = ConicalSurface::new(origin, short, 1.5).unwrap();
        for (normal, v_max) in [
            (
                Vec3::new(0.0, 2.622_855_324_392_391_3e-162, 2.482_116_335_667_67e-163),
                2e11,
            ),
            (Vec3::new(0.0, 1.0, 0.0946), 1.0),
        ] {
            let found = section_through_apex(&cone, normal, 0.0, Some((0.0, v_max)), v_max, 1e-7);
            assert!(found.is_none(), "{v_max}");
        }
    }

    /// A plane that dips into a cone's rim by more than rounding is no tangent
    /// one, and by more than the linear tolerance it cuts two rulings, however
    /// large the cone.
    #[test]
    fn a_plane_that_cuts_the_rim_is_not_read_as_tangent() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let cone = ConicalSurface::new(origin, Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        for (radius, depth, rulings) in [
            (1e4, 5e-7, Some(2)),
            (1e4, 5e-8, None),
            (1e6, 5e-7, Some(2)),
            (1.0, 5e-9, Some(2)),
            (1.0, 5e-10, None),
            (1.0, 0.0, Some(0)),
        ] {
            // The plane passes `radius − depth` from the axis at the rim.
            let height = radius * 1.0_f64.tan();
            let normal = Vec3::new(height, 0.0, -(radius - depth));
            let slant = radius / 1.0_f64.cos();
            let found = section_through_apex(&cone, normal, 0.0, Some((0.0, slant)), slant, 1e-7)
                .map(|found| found.len());
            assert_eq!(found, rulings, "{depth} into a rim of {radius}");
        }
    }

    /// A plane turned from square by a few roundings cuts the circle the cone
    /// has at that height, on either side of its own normal.
    #[test]
    fn a_plane_square_but_for_rounding_cuts_a_circle() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let apex = Point3::new(13.0, -7.0, 9.0);
        for axis in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.6, 0.0, -0.8)] {
            let across = axis.cross(Vec3::new(0.0, 1.0, 0.0));
            for half_angle in [0.2, 1.0, 1.4] {
                let cone = ConicalSurface::new(apex, axis, half_angle).unwrap();
                for (tilt, length) in [(1e-15, 1.0), (3e-14, -5.0), (9e-13, 0.1)] {
                    let normal = (axis + across * tilt) * length;
                    let d = normal.dot(apex + axis * 8.0 - origin);
                    let found = section_across(&cone, normal, d, 1e-7).unwrap();
                    assert_eq!(found.len(), 1);
                    let EdgeCurve::Circle(circle) = &found[0].curve else {
                        unreachable!()
                    };
                    assert!((circle.radius() - 8.0 / half_angle.tan()).abs() < 1e-10);
                    for k in 0..16 {
                        let point = circle.evaluate(f64::from(k) * 0.4);
                        let relative = point - apex;
                        let axial = relative.dot(axis);
                        let radial = (relative - axis * axial).length();
                        assert!((normal.dot(point - origin) - d).abs() < 1e-12 * length.abs());
                        assert!((radial - axial / half_angle.tan()).abs() < 1e-7 / 16.0);
                    }
                    let behind = normal.dot(apex - axis * 8.0 - origin);
                    assert!(
                        section_across(&cone, normal, behind, 1e-7)
                            .unwrap()
                            .is_empty()
                    );
                }
            }
        }
    }

    /// Planes the closed forms already read, ones through the apex and ones
    /// whose circle would leave the cone by more than its share of the
    /// tolerance are not read as circles.
    #[test]
    fn only_a_plane_nearly_square_is_read_as_a_circle() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let cone = ConicalSurface::new(origin, Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let read = |tilt: f64, height: f64| {
            section_across(&cone, Vec3::new(tilt, 0.0, 1.0), height, 1e-7).is_some()
        };
        assert!(read(1e-14, 8.0));
        assert!(!read(0.0, 8.0));
        assert!(!read(2e-12, 8.0));
        assert!(!read(1e-14, 0.0));
        assert!(!read(1e-14, 0.9e-7));
        assert!(read(1e-14, 1e5));
        assert!(!read(9e-13, 1e5));
        assert!(!read(1e-14, f64::NAN));
        assert!(!read(f64::NAN, 8.0));
    }
}
