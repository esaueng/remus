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

/// The plane `z = slope x + z0` as a unit normal and offset.
fn tilted_plane(slope: f64, z0: f64) -> (Vec3, f64) {
    let length = slope.hypot(1.0);
    (Vec3::new(-slope / length, 0.0, 1.0 / length), z0 / length)
}

/// The rectangle `[x0, x1] × [y0, y1]` lifted onto `z = slope x + z0`.
fn tilted_rectangle(
    (x0, y0, x1, y1): (f64, f64, f64, f64),
    slope: f64,
    z0: f64,
) -> Vec<(NurbsCurve, (f64, f64))> {
    let lift = |x: f64, y: f64| Point3::new(x, y, slope.mul_add(x, z0));
    let corners = [lift(x0, y0), lift(x1, y0), lift(x1, y1), lift(x0, y1)];
    (0..4)
        .map(|i| {
            (
                segment_curve(corners[i], corners[(i + 1) % 4]).unwrap(),
                (0.0, 1.0),
            )
        })
        .collect()
}

/// Every point of the pieces on the unit cylinder and on the plane, and the
/// angles about the axis they cover.
fn oblique_coverage(pieces: &[(NurbsCurve, (f64, f64))], slope: f64, z0: f64) -> f64 {
    let mut covered = 0.0;
    for (curve, (a, b)) in pieces {
        let steps = 4000;
        let mut previous = curve.evaluate(*a);
        for i in 1..=steps {
            let p = curve.evaluate(a + (b - a) * f64::from(i) / f64::from(steps));
            assert!((p.x().hypot(p.y()) - 1.0).abs() < 1e-12, "{p:?}");
            assert!((p.z() - slope.mul_add(p.x(), z0)).abs() < 1e-12, "{p:?}");
            assert!(p.z() > -1e-12 && p.z() < 5.0 + 1e-12, "{p:?}");
            let turn = previous.y().atan2(previous.x()) - p.y().atan2(p.x());
            covered += turn.sin().asin().abs();
            previous = p;
        }
    }
    covered
}

#[test]
fn an_oblique_region_keeps_the_projected_profile() {
    // The plane `z = 0.5 x + 2.5` meets the unit cylinder in the ellipse
    // `(cos θ, sin θ, 2.5 + 0.5 cos θ)`, wholly between the rows.
    let wall = circle_wall();
    let (normal, offset) = tilted_plane(0.5, 2.5);
    let whole = oblique_region_sections(
        &wall,
        normal,
        offset,
        &tilted_rectangle((-2.0, -2.0, 2.0, 2.0), 0.5, 2.5),
        1e-7,
    )
    .unwrap();
    let turned = oblique_coverage(&whole, 0.5, 2.5);
    assert!((turned - std::f64::consts::TAU).abs() < 1e-5, "{turned}");
    // Half the plane keeps the half `x ≥ 0`, ending on `(0, ±1, 2.5)`.
    let half = oblique_region_sections(
        &wall,
        normal,
        offset,
        &tilted_rectangle((0.0, -2.0, 2.0, 2.0), 0.5, 2.5),
        1e-7,
    )
    .unwrap();
    let turned = oblique_coverage(&half, 0.5, 2.5);
    assert!((turned - std::f64::consts::PI).abs() < 1e-5, "{turned}");
    for (curve, (a, b)) in &half {
        for t in [*a, *b] {
            let p = curve.evaluate(t);
            if p.x().abs() < 1e-9 {
                assert!((p.y().abs() - 1.0).abs() < 1e-12 && (p.z() - 2.5).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn an_oblique_region_is_cut_at_the_rows() {
    // `z = 4 x + 2.5` leaves the wall `0 ≤ z ≤ 5` where `|cos θ| > 0.625`:
    // the kept arcs turn `2 (π − 2 acos 0.625)` and end on the rows.
    let wall = circle_wall();
    let (normal, offset) = tilted_plane(4.0, 2.5);
    let pieces = oblique_region_sections(
        &wall,
        normal,
        offset,
        &tilted_rectangle((-2.0, -2.0, 2.0, 2.0), 4.0, 2.5),
        1e-7,
    )
    .unwrap();
    assert_eq!(pieces.len(), 2, "{pieces:?}");
    let turned = oblique_coverage(&pieces, 4.0, 2.5);
    let expected = 2.0 * 2.0f64.mul_add(-0.625f64.acos(), std::f64::consts::PI);
    assert!((turned - expected).abs() < 1e-5, "{turned} vs {expected}");
    for (curve, (a, b)) in &pieces {
        for t in [*a, *b] {
            let z = curve.evaluate(t).z();
            assert!(z.abs() < 1e-12 || (z - 5.0).abs() < 1e-12, "{z}");
        }
    }
}

#[test]
fn oblique_regions_too_steep_or_off_their_plane_decline() {
    let wall = circle_wall();
    // A plane holding the rulings meets the wall along rulings: left to the
    // general path.
    let (normal, offset) = (Vec3::new(1.0, 0.0, 0.0), 0.25);
    let along = vec![(
        segment_curve(Point3::new(0.25, -2.0, 1.0), Point3::new(0.25, 2.0, 1.0)).unwrap(),
        (0.0, 1.0),
    )];
    assert!(oblique_region_sections(&wall, normal, offset, &along, 1e-7).is_none());
    // A boundary that leaves the plane.
    let (normal, offset) = tilted_plane(0.5, 2.5);
    let off = tilted_rectangle((-2.0, -2.0, 2.0, 2.0), 0.5, 2.6);
    assert!(oblique_region_sections(&wall, normal, offset, &off, 1e-7).is_none());
}

#[test]
fn a_sloping_edge_crosses_a_wall_at_its_plan_crossings() {
    let wall = circle_wall();
    // From `(−2, −1, z0)` to `(2, 1, z0 + 2)`: its plan `(4t − 2, 2t − 1)`
    // meets the unit circle where `t² − t + 1/5 = 0`, at `(∓2, ∓1)/√5`.
    let sloping = |z0: f64| {
        segment_curve(Point3::new(-2.0, -1.0, z0), Point3::new(2.0, 1.0, z0 + 2.0)).unwrap()
    };
    let root = 0.2f64.sqrt();
    let t = [f64::midpoint(1.0, -root), f64::midpoint(1.0, root)];
    let mut found = edge_wall_crossings(&sloping(1.0), (0.0, 1.0), &wall, 1e-7).unwrap();
    found.compact_sort_by(|x, y| x.0.total_cmp(&y.0));
    assert_eq!(found.len(), 2, "{found:?}");
    for ((parameter, point), (t, sign)) in found.iter().zip(t.into_iter().zip([-1.0, 1.0])) {
        assert!((parameter - t).abs() < 1e-14, "{parameter} vs {t}");
        let expected = Point3::new(sign * 2.0 * root, sign * root, 2.0f64.mul_add(t, 1.0));
        assert!((*point - expected).length() < 1e-14, "{point:?}");
    }
    // Above the wall's top row: crossings of the carrier only.
    assert!(
        edge_wall_crossings(&sloping(6.0), (0.0, 1.0), &wall, 1e-7)
            .unwrap()
            .is_empty()
    );
    // A crossing at the top row's height is a corner, left to the general
    // scan.
    let corner = sloping(4.0 - root);
    assert!(edge_wall_crossings(&corner, (0.0, 1.0), &wall, 1e-7).is_none());
    // So is one on the wall's side ruling, where its profile starts at
    // `(1, 0)`.
    let seam = segment_curve(Point3::new(-2.0, 0.0, 1.0), Point3::new(2.0, 0.0, 3.0)).unwrap();
    assert!(edge_wall_crossings(&seam, (0.0, 1.0), &wall, 1e-7).is_none());
}

/// Arcs of the circle of radius `r` about the origin in the plane spanned
/// by `e1` and `e2`, through the points at `angles` (radians from `e1`
/// toward `e2`, increasing, each step under a half turn): one rational
/// quadratic span per step over `[0, 1]`.
fn circle_arcs(r: f64, e1: Vec3, e2: Vec3, angles: &[f64]) -> NurbsCurve {
    let at = |a: f64, radius: f64| {
        Point3::new(0.0, 0.0, 0.0) + e1 * (radius * a.cos()) + e2 * (radius * a.sin())
    };
    let spans = angles.len() - 1;
    let mut points = vec![at(angles[0], r)];
    let mut weights = vec![1.0];
    let mut knots = vec![0.0; 3];
    for (k, step) in angles.windows(2).enumerate() {
        let half = 0.5 * (step[1] - step[0]);
        points.push(at(step[0] + half, r / half.cos()));
        weights.push(half.cos());
        points.push(at(step[1], r));
        weights.push(1.0);
        #[allow(clippy::cast_precision_loss)]
        let knot = (k + 1) as f64 / spans as f64;
        let copies = if k + 1 == spans { 3 } else { 2 };
        knots.extend(std::iter::repeat_n(knot, copies));
    }
    NurbsCurve::new(2, knots, points, weights).unwrap()
}

fn translated(curve: &NurbsCurve, by: Vec3) -> NurbsCurve {
    NurbsCurve::new(
        curve.degree(),
        curve.knots().to_vec(),
        curve.control_points().iter().map(|&p| p + by).collect(),
        curve.weights().to_vec(),
    )
    .unwrap()
}

/// Wall `A`: the half unit cylinder `x ≥ 0` about `z`, from `z = −2` to
/// `top`, its two spans meeting at `junction` radians. Wall `B`: the half
/// cylinder of radius 1.5 about `x`, `z ≥ 0`, from `x = −3` to `x = 3`, its
/// spans meeting on `z`. They meet in `(cos θ, sin θ, √(2.25 − sin² θ))`.
fn skew_pair(top: f64, junction: f64) -> (RightWall, RightWall) {
    let quarter = std::f64::consts::FRAC_PI_2;
    skew_walls(
        (-2.0, top),
        (-3.0, 3.0),
        quarter,
        junction,
        Vec3::new(0.0, 0.0, 0.0),
    )
}

/// [`skew_pair`] with `A`'s rows at heights `a_rows` along `z`, `B`'s at
/// `b_rows` along `x`, `B`'s profile ending at `b_end` radians from `+z`
/// toward `+y`, and both walls moved by `shift`.
fn skew_walls(
    a_rows: (f64, f64),
    b_rows: (f64, f64),
    b_end: f64,
    junction: f64,
    shift: Vec3,
) -> (RightWall, RightWall) {
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let quarter = std::f64::consts::FRAC_PI_2;
    let profile_a = translated(
        &circle_arcs(1.0, x, y, &[-quarter, junction, quarter]),
        z * a_rows.0 + shift,
    );
    let a = right_wall(&wall_surface(&profile_a, z * (a_rows.1 - a_rows.0))).unwrap();
    // `B`'s profile from `−y` over `+z` toward `+y`.
    let profile_b = translated(
        &circle_arcs(1.5, z, y, &[-quarter, 0.0, b_end]),
        x * b_rows.0 + shift,
    );
    let b = right_wall(&wall_surface(&profile_b, x * (b_rows.1 - b_rows.0))).unwrap();
    (a, b)
}

/// `A`'s junction, away from `B`'s height `y = 0`.
const JUNCTION: f64 = std::f64::consts::FRAC_PI_6;

/// Dense checks of fitted skew sections: on both cylinders within `fit`,
/// between both walls' rows, and their lengths' sum.
fn check_skew_pieces(pieces: &[(NurbsCurve, (f64, f64))], top: f64, fit: f64) -> f64 {
    check_skew_pieces_at(pieces, top, fit, Vec3::new(0.0, 0.0, 0.0))
}

/// [`check_skew_pieces`] for walls moved by `shift`.
fn check_skew_pieces_at(
    pieces: &[(NurbsCurve, (f64, f64))],
    top: f64,
    fit: f64,
    shift: Vec3,
) -> f64 {
    let mut length = 0.0;
    for (curve, (a, b)) in pieces {
        let steps = 4000;
        let mut previous = curve.evaluate(*a) - shift;
        for i in 0..=steps {
            let p = curve.evaluate(a + (b - a) * f64::from(i) / f64::from(steps)) - shift;
            assert!((p.x().hypot(p.y()) - 1.0).abs() <= 2.0 * fit, "{p:?}");
            assert!((p.y().hypot(p.z()) - 1.5).abs() <= 2.0 * fit, "{p:?}");
            assert!(p.x() >= -2.0 * fit && p.z() >= -2.0 * fit, "{p:?}");
            assert!(p.z() <= top + 2.0 * fit, "{p:?}");
            length += (p - previous).length();
            previous = p;
        }
    }
    length
}

/// Length of `(cos θ, sin θ, √(2.25 − sin² θ))` over `θ ∈ [θ0, θ1]`, by
/// composite Simpson.
fn skew_arc_length(t0: f64, t1: f64) -> f64 {
    let speed = |t: f64| {
        let (s, c) = t.sin_cos();
        let dz = -s * c / s.mul_add(-s, 2.25).sqrt();
        dz.hypot(1.0)
    };
    let n = 20_000;
    let h = (t1 - t0) / f64::from(n);
    let mut sum = speed(t0) + speed(t1);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * speed(h.mul_add(f64::from(i), t0));
    }
    sum * h / 3.0
}

#[test]
fn skew_walls_meet_in_their_carriers_section() {
    let (a, b) = skew_pair(2.0, JUNCTION);
    let fit = 1e-9;
    let pieces = skew_wall_sections(&a, &b, 1e-7, fit).unwrap();
    assert_eq!(pieces.len(), 1, "{pieces:?}");
    let length = check_skew_pieces(&pieces, 2.0, fit);
    let expected = skew_arc_length(-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2);
    assert!((length - expected).abs() < 1e-6, "{length} vs {expected}");
    // The section ends on `A`'s side rulings, `(0, ±1, √1.25)`.
    let (curve, (s, t)) = &pieces[0];
    let mut ends = [curve.evaluate(*s), curve.evaluate(*t)];
    ends.compact_sort_by(|p, q| p.y().total_cmp(&q.y()));
    for (p, y) in ends.iter().zip([-1.0, 1.0]) {
        assert!(
            (*p - Point3::new(0.0, y, 1.25f64.sqrt())).length() < 1e-12,
            "{p:?}"
        );
    }
}

#[test]
fn skew_walls_are_cut_where_a_row_crosses() {
    // `A` ends at `z = 1.3`: the section `z = √(2.25 − sin² θ)` stays on it
    // where `sin² θ > 0.56`, two arcs ending on that row.
    let (a, b) = skew_pair(1.3, JUNCTION);
    let fit = 1e-9;
    let pieces = skew_wall_sections(&a, &b, 1e-7, fit).unwrap();
    assert_eq!(pieces.len(), 2, "{pieces:?}");
    let length = check_skew_pieces(&pieces, 1.3, fit);
    let cut = 0.56f64.sqrt().asin();
    let expected = 2.0 * skew_arc_length(cut, std::f64::consts::FRAC_PI_2);
    assert!((length - expected).abs() < 1e-6, "{length} vs {expected}");
    let on_row = pieces
        .iter()
        .flat_map(|(c, (s, t))| [c.evaluate(*s), c.evaluate(*t)])
        .filter(|p| (p.z() - 1.3).abs() < 1e-12)
        .count();
    assert_eq!(on_row, 2);
    // Swapping the walls gives the same section.
    let swapped = skew_wall_sections(&b, &a, 1e-7, fit).unwrap();
    assert_eq!(swapped.len(), 2);
    let again = check_skew_pieces(&swapped, 1.3, fit);
    assert!((again - expected).abs() < 1e-6, "{again} vs {expected}");
}

#[test]
fn skew_walls_apart_or_parallel() {
    // `A` below `z = 1`: the section (at `z ≥ √1.25`) misses it.
    let (a, b) = skew_pair(1.0, JUNCTION);
    assert!(skew_wall_sections(&a, &b, 1e-7, 1e-9).unwrap().is_empty());
    // Parallel axes are the ruling path's question.
    let (a, _) = skew_pair(2.0, JUNCTION);
    assert!(skew_wall_sections(&a, &a, 1e-7, 1e-9).is_none());
    // Both walls' junctions at one height along `A × B`: the zero set
    // passes through a corner of two cells, left to the general path.
    let (a, b) = skew_pair(2.0, 0.0);
    assert!(skew_wall_sections(&a, &b, 1e-7, 1e-9).is_none());
}

// Review of the skew and oblique sections: a piece ending on a side ruling
// ends where no cut was read, so a row or edge meeting the carrier just past
// the ruling (outside the profile's domain, where neither the crossings nor
// phase EF look) must not leave that end within the margin of it.

#[test]
fn skew_sections_ending_beside_a_row_decline() {
    let quarter = std::f64::consts::FRAC_PI_2;
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let end = 1.25f64.sqrt();
    // `A`'s bottom row just under the section's ends `(0, ±1, √1.25)` on its
    // side rulings: the row meets `B` only past those rulings.
    for gap in [1e-9, 5e-8, 9e-8] {
        let (a, b) = skew_walls((end - gap, 2.0), (-3.0, 3.0), quarter, JUNCTION, zero);
        assert!(
            skew_wall_sections(&a, &b, 1e-7, 1e-9).is_none(),
            "A's row {gap} under the ends"
        );
    }
    let (a, b) = skew_walls((end - 1e-3, 2.0), (-3.0, 3.0), quarter, JUNCTION, zero);
    let pieces = skew_wall_sections(&a, &b, 1e-7, 1e-9).unwrap();
    assert_eq!(pieces.len(), 1, "{pieces:?}");
    // `B`'s near row just behind `A`'s side rulings at `x = 0`: it meets `A`'s
    // carrier only past them.
    for gap in [1e-9, 5e-8, 9e-8] {
        let (a, b) = skew_walls((-2.0, 2.0), (-gap, 3.0), quarter, JUNCTION, zero);
        assert!(
            skew_wall_sections(&a, &b, 1e-7, 1e-9).is_none(),
            "B's row {gap} behind the ends"
        );
    }
    let (a, b) = skew_walls((-2.0, 2.0), (-1e-3, 3.0), quarter, JUNCTION, zero);
    let pieces = skew_wall_sections(&a, &b, 1e-7, 1e-9).unwrap();
    assert_eq!(pieces.len(), 1, "{pieces:?}");
    let length = check_skew_pieces(&pieces, 2.0, 1e-9);
    let expected = skew_arc_length(-quarter, quarter);
    assert!((length - expected).abs() < 1e-6, "{length} vs {expected}");
}

#[test]
fn skew_sections_ending_beside_the_other_side_ruling_decline() {
    // `B`'s profile ends just past the section's end at `(0, 1, √1.25)`,
    // which lies at `asin(2/3)` on it: the end on `A`'s side ruling is within
    // the margin of `B`'s.
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let at = (2.0f64 / 3.0).asin();
    for past in [3e-8, 6e-8] {
        let (a, b) = skew_walls((-2.0, 2.0), (-3.0, 3.0), at + past, JUNCTION, zero);
        assert!(
            skew_wall_sections(&a, &b, 1e-7, 1e-9).is_none(),
            "B ends {past} past the section"
        );
        assert!(skew_wall_sections(&b, &a, 1e-7, 1e-9).is_none());
    }
    let (a, b) = skew_walls((-2.0, 2.0), (-3.0, 3.0), at + 1e-3, JUNCTION, zero);
    let pieces = skew_wall_sections(&a, &b, 1e-7, 1e-9).unwrap();
    assert_eq!(pieces.len(), 1, "{pieces:?}");
}

#[test]
fn skew_sections_hold_the_fit_asked_for_far_out() {
    let quarter = std::f64::consts::FRAC_PI_2;
    // A thousand out the fit is held to the target.
    let near = Vec3::new(1e3, -2e3, 500.0);
    let (a, b) = skew_walls((-2.0, 2.0), (-3.0, 3.0), quarter, JUNCTION, near);
    let fit = 1e-9;
    let pieces = skew_wall_sections(&a, &b, 1e-7, fit).unwrap();
    assert_eq!(pieces.len(), 1, "{pieces:?}");
    let length = check_skew_pieces_at(&pieces, 2.0, fit, near);
    let expected = skew_arc_length(-quarter, quarter);
    assert!((length - expected).abs() < 1e-6, "{length} vs {expected}");
    // Ten million out, coordinates round past a target of a sixteenth of the
    // linear tolerance: declined, never fitted to a looser one.
    let far = Vec3::new(1e7, -1e7, 1e7);
    let (a, b) = skew_walls((-2.0, 2.0), (-3.0, 3.0), quarter, JUNCTION, far);
    assert!(skew_wall_sections(&a, &b, 4e-7, 1e-7 / 16.0).is_none());
    assert!(skew_wall_sections(&a, &b, 1e-7, fit).is_none());
}

/// The half unit cylinder `x ≥ 0` about `z`, from `z = lo` to `z = 5`.
fn half_circle_wall(lo: f64) -> RightWall {
    let quarter = std::f64::consts::FRAC_PI_2;
    let profile = translated(
        &circle_arcs(
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            &[-quarter, 0.0, quarter],
        ),
        Vec3::new(0.0, 0.0, lo),
    );
    right_wall(&wall_surface(&profile, Vec3::new(0.0, 0.0, 5.0 - lo))).unwrap()
}

#[test]
fn oblique_sections_ending_beside_an_edge_or_row_decline() {
    // `z = 0.5 x + 2.5` meets the half cylinder in a half ellipse ending on
    // its side rulings at `(0, ±1, 2.5)`.
    let (normal, offset) = tilted_plane(0.5, 2.5);
    // The region's edge `x = −gap` meets the carrier only past the rulings.
    for gap in [1e-9, 5e-8, 9e-8] {
        let region = tilted_rectangle((-gap, -2.0, 2.0, 2.0), 0.5, 2.5);
        assert!(
            oblique_region_sections(&half_circle_wall(0.0), normal, offset, &region, 1e-7)
                .is_none(),
            "edge {gap} behind the ends"
        );
    }
    let region = tilted_rectangle((-1e-3, -2.0, 2.0, 2.0), 0.5, 2.5);
    let pieces =
        oblique_region_sections(&half_circle_wall(0.0), normal, offset, &region, 1e-7).unwrap();
    let turned = oblique_coverage(&pieces, 0.5, 2.5);
    assert!((turned - std::f64::consts::PI).abs() < 1e-5, "{turned}");
    // The wall's bottom row just under the ends: the plane's line at that
    // height meets the carrier only past the rulings.
    let region = tilted_rectangle((-2.0, -2.0, 2.0, 2.0), 0.5, 2.5);
    for gap in [1e-9, 5e-8, 9e-8] {
        assert!(
            oblique_region_sections(&half_circle_wall(2.5 - gap), normal, offset, &region, 1e-7)
                .is_none(),
            "row {gap} under the ends"
        );
    }
    let pieces =
        oblique_region_sections(&half_circle_wall(2.4), normal, offset, &region, 1e-7).unwrap();
    let turned = oblique_coverage(&pieces, 0.5, 2.5);
    assert!((turned - std::f64::consts::PI).abs() < 1e-5, "{turned}");
}

#[test]
fn level_sections_ending_beside_an_edge_decline() {
    let wall = half_circle_wall(0.0);
    let near = rectangle(-5e-8, -2.0, 2.0, 2.0, 2.5);
    assert!(level_region_sections(&wall, 2.5, &near, 1e-7).is_none());
    let clear = rectangle(-1e-3, -2.0, 2.0, 2.0, 2.5);
    let pieces = level_region_sections(&wall, 2.5, &clear, 1e-7).unwrap();
    assert_eq!(pieces.len(), 1);
    assert_eq!(pieces[0].1, wall.profile.domain());
}

#[test]
fn skew_sections_check_the_precision_at_both_far_rows() {
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let quarter = std::f64::consts::FRAC_PI_2;
    for (a_top, b_top) in [(1e7, 3.0), (2.0, 1e7)] {
        let (a, b) = skew_walls((-2.0, a_top), (-3.0, b_top), quarter, JUNCTION, zero);
        assert!(skew_wall_sections(&a, &b, 4e-7, 1e-7 / 16.0).is_none());
        let pieces = skew_wall_sections(&a, &b, 4e-7, 1e-6).unwrap();
        assert_eq!(pieces.len(), 1);
    }
}
