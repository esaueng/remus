#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;

/// A full circle of radius `r` about `(cx, cy, z)` as the rational quadratic
/// over `[0, 1]` with nine poles (exact).
fn circle(cx: f64, cy: f64, z: f64, r: f64) -> NurbsCurve {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let offsets = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let points = offsets
        .iter()
        .map(|&(x, y)| Point3::new(r.mul_add(x, cx), r.mul_add(y, cy), z))
        .collect();
    let weights = vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsCurve::new(2, knots, points, weights).unwrap()
}

fn z_axis() -> Vec3 {
    Vec3::new(0.0, 0.0, 1.0)
}

/// The closed-form crossings of unit circles about the origin and `(d, 0)`:
/// `(d / 2, ±√(1 − d²/4))`.
fn assert_two_circle_crossings(d: f64, origin: (f64, f64), scale: f64) {
    let a = circle(origin.0, origin.1, 0.5, scale);
    let b = circle(origin.0 + d * scale, origin.1, -3.0, scale);
    let found = planar_crossings(&a, a.domain(), &b, b.domain(), z_axis())
        .unwrap_or_else(|| panic!("declined for d = {d}"));
    assert_eq!(found.len(), 2, "d = {d}: {found:?}");
    let y = (1.0 - d * d / 4.0).sqrt() * scale;
    let mut ys = Vec::new();
    for c in &found {
        let p = a.evaluate(c.t);
        let q = b.evaluate(c.s);
        let tol = 1e-9 * scale.max(origin.0.abs()).max(origin.1.abs()).max(1.0);
        assert!((p.x() - q.x()).abs() <= tol && (p.y() - q.y()).abs() <= tol);
        assert!(
            (p.x() - (origin.0 + d * scale / 2.0)).abs() <= tol,
            "d = {d}: {p:?}"
        );
        ys.push(p.y() - origin.1);
    }
    ys.compact_sort_by(f64::total_cmp);
    // A shallow crossing is fixed along the curves only to the residual over
    // the crossing angle `d`.
    let along = 1e-9 * scale.max(1.0) / d.min(1.0);
    assert!(
        (ys[0] + y).abs() <= along && (ys[1] - y).abs() <= along,
        "{ys:?} vs ±{y}"
    );
}

#[test]
fn shifted_circles_cross_at_closed_form_points() {
    for d in [1.5, 1.0, 0.53, 0.1, 1e-3, 1e-5, 2.9e-6] {
        assert_two_circle_crossings(d, (0.0, 0.0), 1.0);
    }
}

#[test]
fn crossings_too_shallow_to_certify_decline_or_are_exact() {
    // Below about `√(curvature × rounding)` the crossing's position along the
    // curves is uncertain by more than the curves turn: never a wrong count.
    for d in [1e-6, 3e-7, 1e-8, 1e-12] {
        let a = circle(0.0, 0.0, 0.5, 1.0);
        let b = circle(d, 0.0, -3.0, 1.0);
        if planar_crossings(&a, a.domain(), &b, b.domain(), z_axis()).is_some() {
            assert_two_circle_crossings(d, (0.0, 0.0), 1.0);
        }
    }
}

#[test]
fn shifted_circles_cross_at_any_scale_and_placement() {
    for (origin, scale) in [((1e3, -2e3), 1.0), ((0.0, 0.0), 1e-3), ((5e4, 5e4), 1e3)] {
        for d in [0.53, 1e-4] {
            assert_two_circle_crossings(d, origin, scale);
        }
    }
}

#[test]
fn disjoint_circles_have_no_crossing() {
    let a = circle(0.0, 0.0, 0.0, 1.0);
    for d in [2.5, 3.0, 10.0] {
        let b = circle(d, 0.0, 1.0, 1.0);
        let found = planar_crossings(&a, a.domain(), &b, b.domain(), z_axis()).unwrap();
        assert!(found.is_empty());
    }
    // Nested, apart.
    let inner = circle(0.1, 0.0, 0.0, 0.5);
    let found = planar_crossings(&a, a.domain(), &inner, inner.domain(), z_axis()).unwrap();
    assert!(found.is_empty());
}

#[test]
fn tangent_and_coincident_circles_decline() {
    let a = circle(0.0, 0.0, 0.0, 1.0);
    let outside = circle(2.0, 0.0, 0.0, 1.0);
    assert!(planar_crossings(&a, a.domain(), &outside, outside.domain(), z_axis()).is_none());
    let inside = circle(0.5, 0.0, 0.0, 0.5);
    assert!(planar_crossings(&a, a.domain(), &inside, inside.domain(), z_axis()).is_none());
    let same = circle(0.0, 0.0, 2.0, 1.0);
    assert!(planar_crossings(&a, a.domain(), &same, same.domain(), z_axis()).is_none());
}

#[test]
fn ranges_restrict_the_crossings() {
    // Crossings at parameters 1/6 and 5/6 of `a` (angles ±60°) for d = 1.
    let a = circle(0.0, 0.0, 0.0, 1.0);
    let b = circle(1.0, 0.0, 0.0, 1.0);
    let upper = planar_crossings(&a, (0.0, 0.5), &b, b.domain(), z_axis()).unwrap();
    assert_eq!(upper.len(), 1);
    assert!(a.evaluate(upper[0].t).y() > 0.5);
    let lower = planar_crossings(&a, (0.5, 1.0), &b, b.domain(), z_axis()).unwrap();
    assert_eq!(lower.len(), 1);
    assert!(a.evaluate(lower[0].t).y() < -0.5);
    let none = planar_crossings(&a, (0.3, 0.7), &b, b.domain(), z_axis()).unwrap();
    assert!(none.is_empty());
}

#[test]
fn projection_follows_the_axis() {
    // Circles in planes square to a tilted axis, displaced along it.
    let axis = Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let (e1, e2) = frame(axis).unwrap();
    let ring = |c: Point3, r: f64| {
        let base = circle(0.0, 0.0, 0.0, 1.0);
        let points = base
            .control_points()
            .iter()
            .map(|p| c + e1 * (r * p.x()) + e2 * (r * p.y()))
            .collect();
        NurbsCurve::new(2, base.knots().to_vec(), points, base.weights().to_vec()).unwrap()
    };
    let a = ring(Point3::new(1.0, 1.0, 1.0), 1.0);
    let b = ring(Point3::new(1.0, 1.0, 1.0) + e1 * 0.53 + axis * 4.0, 1.0);
    let found = planar_crossings(&a, a.domain(), &b, b.domain(), axis).unwrap();
    assert_eq!(found.len(), 2);
    for c in found {
        let gap = b.evaluate(c.s) - a.evaluate(c.t);
        assert!((gap - axis * 4.0).length() < 1e-9);
    }
}

#[test]
fn level_curves_report_their_height() {
    let a = circle(0.0, 0.0, 2.5, 1.0);
    let (h, roundoff) = level_height(&a, z_axis()).unwrap();
    assert!((h - 2.5).abs() <= roundoff);
    let tilted = circle(0.0, 0.0, 0.0, 1.0);
    let mut points = tilted.control_points().to_vec();
    points[2] = Point3::new(points[2].x(), points[2].y(), 1e-6);
    let bent = NurbsCurve::new(
        2,
        tilted.knots().to_vec(),
        points,
        tilted.weights().to_vec(),
    )
    .unwrap();
    assert!(level_height(&bent, z_axis()).is_none());
}

fn wall_surface(profile: &NurbsCurve, offset: Vec3) -> NurbsSurface {
    let bottom = profile.control_points().to_vec();
    let top = bottom.iter().map(|&p| p + offset).collect();
    NurbsSurface::new(
        1,
        profile.degree(),
        vec![0.0, 0.0, 1.0, 1.0],
        profile.knots().to_vec(),
        vec![bottom, top],
        vec![profile.weights().to_vec(), profile.weights().to_vec()],
    )
    .unwrap()
}

#[test]
fn right_walls_are_recognized() {
    let profile = circle(1.0, -2.0, 3.0, 2.0);
    let wall = right_wall(&wall_surface(&profile, Vec3::new(0.0, 0.0, 5.0))).unwrap();
    assert!((wall.axis - z_axis()).length() < 1e-15);
    assert!((wall.lo - 3.0).abs() <= wall.roundoff);
    assert!((wall.hi - 8.0).abs() <= wall.roundoff);
    // Downward walls read their axis downward.
    let down = right_wall(&wall_surface(&profile, Vec3::new(0.0, 0.0, -5.0))).unwrap();
    assert!((down.axis + z_axis()).length() < 1e-15);
}

#[test]
fn oblique_and_skewed_walls_are_not_right_walls() {
    let profile = circle(0.0, 0.0, 0.0, 1.0);
    // Leaning rulings: the profile is not square to them.
    assert!(right_wall(&wall_surface(&profile, Vec3::new(0.1, 0.0, 1.0))).is_none());
    // A top row that is not a translate.
    let mut surface = wall_surface(&profile, Vec3::new(0.0, 0.0, 1.0));
    let mut rows = surface.control_points().to_vec();
    rows[1][3] = rows[1][3] + Vec3::new(1e-6, 0.0, 0.0);
    surface = NurbsSurface::new(
        1,
        2,
        vec![0.0, 0.0, 1.0, 1.0],
        profile.knots().to_vec(),
        rows,
        surface.weights().to_vec(),
    )
    .unwrap();
    assert!(right_wall(&surface).is_none());
}

/// The closed boundary of the axis-aligned rectangle `[x0, x1] × [y0, y1]`
/// at height `z`, as degree-one segments over `[0, 1]`.
fn rectangle(x0: f64, y0: f64, x1: f64, y1: f64, z: f64) -> Vec<(NurbsCurve, (f64, f64))> {
    let corners = [
        Point3::new(x0, y0, z),
        Point3::new(x1, y0, z),
        Point3::new(x1, y1, z),
        Point3::new(x0, y1, z),
    ];
    (0..4)
        .map(|i| {
            (
                segment_curve(corners[i], corners[(i + 1) % 4]).unwrap(),
                (0.0, 1.0),
            )
        })
        .collect()
}

/// A unit-circle wall about the origin from `z = 0` to `z = 5`.
fn circle_wall() -> RightWall {
    right_wall(&wall_surface(
        &circle(0.0, 0.0, 0.0, 1.0),
        Vec3::new(0.0, 0.0, 5.0),
    ))
    .unwrap()
}

#[test]
fn a_level_region_keeps_the_profile_inside_it() {
    let wall = circle_wall();
    // A rectangle holding the right half of the circle: the section is the
    // half circle `x ≥ 0` at the cap's height, ending at `(0, ±1)`.
    let pieces =
        level_region_sections(&wall, 2.0, &rectangle(0.0, -3.0, 3.0, 3.0, 2.0), 1e-7).unwrap();
    assert!(!pieces.is_empty());
    let mut length = 0.0;
    let mut ends = Vec::new();
    for (curve, (a, b)) in &pieces {
        let steps = 2000;
        let mut previous = curve.evaluate(*a);
        for i in 1..=steps {
            let p = curve.evaluate(a + (b - a) * f64::from(i) / f64::from(steps));
            assert!((p.z() - 2.0).abs() < 1e-12 && p.x() >= -1e-12, "{p:?}");
            assert!((p.x().hypot(p.y()) - 1.0).abs() < 1e-12);
            length += (p - previous).length();
            previous = p;
        }
        for t in [*a, *b] {
            let p = curve.evaluate(t);
            if p.x().abs() < 1e-9 {
                ends.push(p.y());
            }
        }
    }
    assert!((length - std::f64::consts::PI).abs() < 1e-5, "{length}");
    ends.compact_sort_by(f64::total_cmp);
    assert_eq!(ends.len(), 2, "{ends:?}");
    assert!((ends[0] + 1.0).abs() < 1e-12 && (ends[1] - 1.0).abs() < 1e-12);
}

#[test]
fn a_level_region_holding_the_whole_profile_keeps_all_of_it() {
    let wall = circle_wall();
    let pieces =
        level_region_sections(&wall, 4.5, &rectangle(-2.0, -2.0, 2.0, 2.0, 4.5), 1e-7).unwrap();
    let (s0, s1) = wall.profile.domain();
    let covered: f64 = pieces.iter().map(|(_, (a, b))| b - a).sum();
    assert!((covered - (s1 - s0)).abs() < 1e-15);
    // A region clear of the profile keeps none of it.
    let none =
        level_region_sections(&wall, 4.5, &rectangle(3.0, 3.0, 4.0, 4.0, 4.5), 1e-7).unwrap();
    assert!(none.is_empty());
}

#[test]
fn level_curve_follows_each_stored_generator() {
    let profile = circle(0.0, 0.0, 0.0, 1.0);
    let bottom = profile.control_points().to_vec();
    let mut top: Vec<_> = bottom
        .iter()
        .map(|&p| p + Vec3::new(0.0, 0.0, 5.0))
        .collect();
    // One extra rounded coordinate in the far row, within the wall's
    // placement allowance. The cut at four fifths must retain that step.
    top[1] = Point3::new(1.0_f64.next_up(), 1.0, 5.0);
    let surface = NurbsSurface::new(
        1,
        profile.degree(),
        vec![0.0, 0.0, 1.0, 1.0],
        profile.knots().to_vec(),
        vec![bottom, top],
        vec![profile.weights().to_vec(), profile.weights().to_vec()],
    )
    .unwrap();
    let wall = right_wall(&surface).unwrap();
    let pieces =
        level_region_sections(&wall, 4.0, &rectangle(-2.0, -2.0, 2.0, 2.0, 4.0), 1e-7).unwrap();
    assert_eq!(pieces.len(), 1);
    assert_eq!(
        pieces[0].0.control_points()[1],
        Point3::new(1.0_f64.next_up(), 1.0, 4.0)
    );
}

#[test]
fn level_regions_off_the_wall_or_tilted_decline() {
    let wall = circle_wall();
    // At or past a row of the wall: the general intersection decides.
    for h in [0.0, 5.0, 6.0, -1.0] {
        assert!(
            level_region_sections(&wall, h, &rectangle(0.0, -3.0, 3.0, 3.0, h), 1e-7).is_none()
        );
    }
    // An edge off the region's height.
    let mut tilted = rectangle(0.0, -3.0, 3.0, 3.0, 2.0);
    tilted[1] = (
        segment_curve(Point3::new(3.0, -3.0, 2.0), Point3::new(3.0, 3.0, 2.1)).unwrap(),
        (0.0, 1.0),
    );
    assert!(level_region_sections(&wall, 2.0, &tilted, 1e-7).is_none());
    // A boundary vertex on the profile: no certified side there.
    assert!(level_region_sections(&wall, 2.0, &rectangle(1.0, 0.0, 3.0, 3.0, 2.0), 1e-7).is_none());
    // A crossing at the profile's own ends (its seam at `(1, 0)`).
    assert!(
        level_region_sections(&wall, 2.0, &rectangle(-3.0, 0.0, 3.0, 3.0, 2.0), 1e-7).is_none()
    );
}

#[test]
fn a_slow_interior_interval_bounds_the_parameter_reach() {
    // The speed is 4 at the start and even larger at the middle and end.
    // At t = 1/4 it drops below 2.26, despite the straight velocity cone.
    let w = Window {
        origin: [0., 0.],
        cps: [0., 1., 1.001, 1.002, 10.002].map(|x| [x, 0., 1.]).to_vec(),
        lo: 0.,
        hi: 1.,
        depth: 0,
        base_pad: 0.,
    };
    let points = w.points();
    let bound = least_speed(&w, &points, cone(&points, w.base_pad).unwrap()).unwrap();
    let actual = norm(evaluate(&w.cps, 0.25).1);
    assert!(
        actual < 2.26 && bound > 0. && bound <= actual,
        "{bound} > {actual}"
    );
}

#[test]
fn a_short_chord_on_a_level_line_finds_both_paves() {
    // The two crossings near the top of the tube fit between uniform samples.
    let y = 1.0_f64 - 1e-6;
    let p = Point3::new(-1.813, y, 2.);
    let q = Point3::new(2.187, y, 2.);
    let wall = circle_wall();
    let hits = profile_crossings(&EdgeCurve::Line, p, q, (0., 1.), &wall, 4e-7).unwrap();
    assert_eq!(hits.len(), 2);
    let x = (1. - y * y).sqrt();
    for ((t, point), root) in hits.into_iter().zip([-x, x]) {
        let expected = Point3::new(root, y, 2.);
        assert!((point - expected).length() < 1e-9);
        assert!((p + (q - p) * t - expected).length() < 1e-9);
    }
}
