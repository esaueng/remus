//! Strict SameParameter and SameRange for pcurves that run straight through
//! UV, stated as a line or as a two-pole B-spline, and for conics in a plane.
#![allow(clippy::unwrap_used, missing_docs)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI, TAU};

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::curves2d::{Circle2D, Curve2D, Ellipse2D, Line2D, NurbsCurve2D};
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::pcurve::PCurve;
use remus_topology::validation::{
    CurveUseValidationError, check_same_parameter_strict, check_same_range_strict,
};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// One use of an edge on a face, with its pcurve.
struct Use {
    topo: Topology,
    edge: EdgeId,
    face: FaceId,
    forward: bool,
}

impl Use {
    /// `curve` over `domain` on `surface`, used `forward` or not, with
    /// `pcurve` running the way the use does.
    fn new(
        surface: FaceSurface,
        curve: EdgeCurve,
        domain: (f64, f64),
        forward: bool,
        pcurve: PCurve,
        ends: (Point3, Point3),
    ) -> Self {
        let mut topo = Topology::new();
        let start = topo.add_vertex(Vertex::new(ends.0, 1e-7));
        let end = topo.add_vertex(Vertex::new(ends.1, 1e-7));
        let trim = (!matches!(curve, EdgeCurve::Line)).then_some(domain);
        let mut edge = Edge::new(start, end, curve);
        edge.set_trim(trim);
        let edge = topo.add_edge(edge);
        let wire = Wire::new(vec![OrientedEdge::new(edge, forward)], false).unwrap();
        let wire = topo.add_wire(wire);
        let face = topo.add_face(Face::new(wire, vec![], surface));
        topo.set_pcurve_oriented(edge, face, forward, pcurve)
            .unwrap();
        Self {
            topo,
            edge,
            face,
            forward,
        }
    }

    fn deviation(&self) -> Result<f64, CurveUseValidationError> {
        check_same_parameter_strict(&self.topo, self.edge, self.face, self.forward, 0)
            .map(|report| report.unwrap().max_deviation)
    }

    fn range(&self) -> Result<f64, CurveUseValidationError> {
        check_same_range_strict(&self.topo, self.edge, self.face, self.forward).map(Option::unwrap)
    }

    fn assert_proved(&self, what: &str) {
        let (deviation, range) = (self.deviation(), self.range());
        assert!(
            matches!(deviation, Ok(gap) if gap <= 1e-7),
            "{what}: {deviation:?}"
        );
        assert!(matches!(range, Ok(gap) if gap < 1e-9), "{what}: {range:?}");
    }

    /// Refused, or measured beyond the strict tolerance: never certified.
    fn assert_not_certified(&self, what: &str) {
        let deviation = self.deviation();
        assert!(
            matches!(
                deviation,
                Err(CurveUseValidationError::SameParameterProofUnavailable { .. })
            ) || matches!(deviation, Ok(gap) if gap > 1e-7),
            "{what}: {deviation:?}"
        );
    }
}

/// The straight UV segment as a line and as a two-pole B-spline, whose knots
/// and common weight are not the ordinary ones.
fn straight(from: Point2, to: Point2) -> [(&'static str, PCurve); 3] {
    let line = Line2D::new(from, to - from).unwrap();
    let spline = |k0: f64, k1: f64, weight: f64| {
        Curve2D::Nurbs(
            NurbsCurve2D::new(1, vec![k0, k0, k1, k1], vec![from, to], vec![weight; 2]).unwrap(),
        )
    };
    [
        (
            "line",
            PCurve::new(Curve2D::Line(line), 0.0, (to - from).length()),
        ),
        ("spline", PCurve::new(spline(0.0, 1.0, 1.0), 0.0, 1.0)),
        (
            "spline on its own knots",
            PCurve::new(spline(-3.0, 4.5, 0.25), -3.0, 4.5),
        ),
    ]
}

/// A carrier, the edge on it over its domain, and the UV of the edge's ends.
type Case = (
    &'static str,
    FaceSurface,
    EdgeCurve,
    (f64, f64),
    (Point2, Point2),
);

fn cases() -> Vec<Case> {
    let origin = Point3::new(12.0, -7.0, 3.0);
    let (x, z) = (Vec3::new(0.6, 0.8, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let y = z.cross(x);
    let cylinder = CylindricalSurface::with_ref_dir(origin, z, 4.0, x).unwrap();
    let cone = ConicalSurface::with_ref_dir(origin, z, FRAC_PI_3, x).unwrap();
    let sphere = SphericalSurface::with_axis(origin, 5.0, z).unwrap();
    let torus = ToroidalSurface::with_axis_and_ref_dir(origin, 9.0, 2.0, z, x).unwrap();
    // A circle whose own zero is a quarter turn past the surface's.
    let ring = |height: f64, radius: f64, zero: Vec3| {
        let circle = Circle3D::new_with_ref(origin + z * height, z, radius, zero).unwrap();
        EdgeCurve::Circle(circle)
    };
    let uv = Point2::new;
    let meridian = sphere.x_axis() * 0.3_f64.cos() + sphere.y_axis() * 0.3_f64.sin();
    let great = Circle3D::new_with_ref(origin, meridian.cross(z), 5.0, meridian).unwrap();
    let (sin, cos) = FRAC_PI_3.sin_cos();
    let (parallel_sin, parallel_cos) = 0.4_f64.sin_cos();
    vec![
        (
            "cylinder generator",
            FaceSurface::Cylinder(cylinder.clone()),
            EdgeCurve::Line,
            (0.0, 1.0),
            (uv(1.1, -2.0), uv(1.1, 6.0)),
        ),
        (
            "cylinder ring",
            FaceSurface::Cylinder(cylinder),
            ring(2.5, 4.0, y),
            (-0.4, 1.9),
            (uv(FRAC_PI_2 - 0.4, 2.5), uv(FRAC_PI_2 + 1.9, 2.5)),
        ),
        (
            "cone generator from the apex",
            FaceSurface::Cone(cone.clone()),
            EdgeCurve::Line,
            (0.0, 1.0),
            (uv(5.0, 0.0), uv(5.0, 8.0)),
        ),
        (
            "cone ring",
            FaceSurface::Cone(cone),
            ring(6.0 * sin, 6.0 * cos, y),
            (0.2, 0.2 + PI),
            (uv(FRAC_PI_2 + 0.2, 6.0), uv(FRAC_PI_2 + 0.2 + PI, 6.0)),
        ),
        (
            "sphere parallel",
            FaceSurface::Sphere(sphere.clone()),
            ring(5.0 * parallel_sin, 5.0 * parallel_cos, sphere.x_axis()),
            (1.0, 3.0),
            (uv(1.0, 0.4), uv(3.0, 0.4)),
        ),
        (
            "sphere meridian through the equator",
            FaceSurface::Sphere(sphere),
            EdgeCurve::Circle(great.clone()),
            (-1.2, 0.9),
            if great.v_axis().dot(z) > 0.0 {
                (uv(0.3, -1.2), uv(0.3, 0.9))
            } else {
                (uv(0.3, 1.2), uv(0.3, -0.9))
            },
        ),
        (
            "torus parallel",
            FaceSurface::Torus(torus),
            ring(2.0 * parallel_sin, 9.0 + 2.0 * parallel_cos, x),
            (0.0, TAU),
            (uv(0.0, 0.4), uv(TAU, 0.4)),
        ),
    ]
}

fn at(curve: &EdgeCurve, t: f64) -> Option<Point3> {
    match curve {
        EdgeCurve::Circle(circle) => Some(circle.evaluate(t)),
        EdgeCurve::Ellipse(ellipse) => Some(ellipse.evaluate(t)),
        _ => None,
    }
}

fn ends(case: &Case) -> (Point3, Point3) {
    let (_, surface, curve, domain, uv) = case;
    let on = |uv: Point2| surface.evaluate(uv.x(), uv.y()).unwrap();
    (
        at(curve, domain.0).unwrap_or_else(|| on(uv.0)),
        at(curve, domain.1).unwrap_or_else(|| on(uv.1)),
    )
}

#[test]
fn a_straight_trace_is_proved_on_every_analytic_surface_in_every_form() {
    for case in cases() {
        let ends = ends(&case);
        let (name, surface, curve, domain, uv) = case;
        for forward in [true, false] {
            let (from, to) = if forward { uv } else { (uv.1, uv.0) };
            for (form, pcurve) in straight(from, to) {
                let use_of = Use::new(
                    surface.clone(),
                    curve.clone(),
                    domain,
                    forward,
                    pcurve,
                    ends,
                );
                use_of.assert_proved(&format!("{name}, {form}, forward {forward}"));
            }
        }
    }
}

#[test]
fn a_straight_trace_off_its_edge_is_never_certified() {
    for case in cases() {
        let ends = ends(&case);
        let (name, surface, curve, domain, (from, to)) = case;
        let shift = |by: (f64, f64)| {
            let by = Point2::new(by.0, by.1) - Point2::new(0.0, 0.0);
            (from + by, to + by)
        };
        // Beside the edge in u and in v, half of it, and run the wrong way.
        let half = Point2::new((from.x() + to.x()) * 0.5, (from.y() + to.y()) * 0.5);
        for (what, (a, b)) in [
            ("beside in u", shift((1e-5, 0.0))),
            ("beside in v", shift((0.0, 1e-5))),
            ("half of it", (from, half)),
            ("reversed", (to, from)),
        ] {
            for (form, pcurve) in straight(a, b) {
                Use::new(surface.clone(), curve.clone(), domain, true, pcurve, ends)
                    .assert_not_certified(&format!("{name}, {form}, {what}"));
            }
        }
    }
}

/// A circle's other arc has the same ends, and so has a trace that goes once
/// more round: only the interior tells them apart.
#[test]
fn the_other_arc_between_the_same_ends_is_never_certified() {
    for case in cases() {
        let ends = ends(&case);
        let (name, surface, curve, domain, (from, to)) = case;
        if !matches!(curve, EdgeCurve::Circle(_)) || (to.x() - from.x()).abs() < 1e-3 {
            continue;
        }
        for turn in [-TAU, TAU] {
            let to = Point2::new(to.x() + turn, to.y());
            if (to - from).length() < 1e-9 {
                continue;
            }
            for (form, pcurve) in straight(from, to) {
                let use_of = Use::new(surface.clone(), curve.clone(), domain, true, pcurve, ends);
                assert!(use_of.range().unwrap() < 1e-9, "{name}: the ends agree");
                use_of.assert_not_certified(&format!("{name}, {form}, turn {turn}"));
            }
        }
    }
}

/// A straight edge between two points of a helix has the trace's ends exactly
/// and leaves it in between: by an eighth of `radius * turn^2` on a cylinder,
/// and in proportion to the turn on a cone.
#[test]
fn a_trace_that_crosses_the_generators_is_charged_for_its_bow() {
    for case in cases() {
        let (name, surface, curve, domain, (from, to)) = case;
        if !matches!(curve, EdgeCurve::Line) {
            continue;
        }
        let on = |uv: Point2| surface.evaluate(uv.x(), uv.y()).unwrap();
        for turn in [1e-8, 3e-4, 1e-2] {
            let to = Point2::new(to.x() + turn, to.y());
            let ends = (on(from), on(to));
            let middle = on(Point2::new(
                (from.x() + to.x()) * 0.5,
                (from.y() + to.y()) * 0.5,
            ));
            let bow = (middle - (ends.0 + (ends.1 - ends.0) * 0.5)).length();
            for (form, pcurve) in straight(from, to) {
                let use_of = Use::new(surface.clone(), curve.clone(), domain, true, pcurve, ends);
                let what = format!("{name}, {form}, turn {turn}");
                let deviation = use_of.deviation();
                if bow < 5e-8 {
                    assert!(
                        matches!(deviation, Ok(gap) if (bow..1e-7).contains(&gap)),
                        "{what}: {deviation:?} against {bow:e}"
                    );
                } else {
                    assert!(bow > 1e-6, "{what}: {bow:e} is too near the tolerance");
                    use_of.assert_not_certified(&what);
                }
            }
        }
    }
}

/// The trace leaves its edge along the coordinate that should stand still:
/// at its start, at its end, or by as much either way, where the middle of
/// the use and the mean of its ends are exactly right.
#[test]
fn a_trace_that_drifts_off_its_edge_is_held_to_the_drift() {
    for case in cases() {
        let ends = ends(&case);
        let (name, surface, curve, domain, (from, to)) = case;
        let along_u = (to.x() - from.x()).abs() > (to.y() - from.y()).abs();
        let off = |uv: Point2, by: f64| {
            if along_u {
                Point2::new(uv.x(), uv.y() + by)
            } else {
                Point2::new(uv.x() + by, uv.y())
            }
        };
        for (at_start, at_end) in [(1.0, 0.0), (0.0, 1.0), (-1.0, 1.0)] {
            for drift in [1e-9, 1e-5] {
                let (a, b) = (off(from, at_start * drift), off(to, at_end * drift));
                let on = |uv: Point2| surface.evaluate(uv.x(), uv.y()).unwrap();
                let gap = (on(a) - ends.0).length().max((on(b) - ends.1).length());
                for (form, pcurve) in straight(a, b) {
                    let use_of =
                        Use::new(surface.clone(), curve.clone(), domain, true, pcurve, ends);
                    let what = format!("{name}, {form}, {at_start}, {at_end}, {drift}");
                    if drift < 1e-8 {
                        let deviation = use_of.deviation();
                        assert!(
                            matches!(deviation, Ok(bound) if bound < 1e-7 && bound > gap * 0.999),
                            "{what}: {deviation:?} against {gap:e}"
                        );
                    } else if gap > 1e-7 {
                        use_of.assert_not_certified(&what);
                    }
                }
            }
        }
    }
}

#[test]
fn a_spline_trimmed_inside_its_knots_is_proved() {
    for case in cases() {
        let ends = ends(&case);
        let (name, surface, curve, domain, (from, to)) = case;
        // Twice as long as the use, with a quarter to spare on either side.
        let spare = (to - from) * 0.5;
        let spline = NurbsCurve2D::new(
            1,
            vec![10.0, 10.0, 14.0, 14.0],
            vec![from + spare * -1.0, to + spare],
            vec![1.0; 2],
        );
        let pcurve = PCurve::new(Curve2D::Nurbs(spline.unwrap()), 11.0, 13.0);
        Use::new(surface, curve, domain, true, pcurve, ends).assert_proved(name);
    }
}

/// The canonical chart of `z = height`: `u` along `y`, `v` against `x`, and
/// the other way round for the opposite normal.
fn plane(height: f64, up: bool) -> (FaceSurface, impl Fn(Vec3) -> (f64, f64)) {
    let normal = Vec3::new(0.0, 0.0, if up { 1.0 } else { -1.0 });
    let u = normal.cross(Vec3::new(1.0, 0.0, 0.0));
    let v = normal.cross(u);
    let d = if up { height } else { -height };
    (FaceSurface::Plane { normal, d }, move |along: Vec3| {
        (along.dot(u), along.dot(v))
    })
}

#[test]
fn a_straight_spline_in_a_plane_is_proved_and_held_to_its_edge() {
    let (from, to) = (Point3::new(3.0, -2.0, 5.0), Point3::new(-4.0, 9.0, 5.0));
    for up in [true, false] {
        let (surface, chart) = plane(5.0, up);
        let uv = |p: Point3| {
            let (u, v) = chart(p - Point3::new(0.0, 0.0, 5.0));
            Point2::new(u, v)
        };
        for (form, pcurve) in straight(uv(from), uv(to)) {
            Use::new(
                surface.clone(),
                EdgeCurve::Line,
                (0.0, 1.0),
                true,
                pcurve,
                (from, to),
            )
            .assert_proved(form);
        }
        let beside = to + Vec3::new(0.0, 1e-3, 0.0);
        for (form, pcurve) in straight(uv(from), uv(beside)) {
            let use_of = Use::new(
                surface.clone(),
                EdgeCurve::Line,
                (0.0, 1.0),
                true,
                pcurve,
                (from, to),
            );
            let gap = use_of.deviation().unwrap();
            assert!((gap - 1e-3).abs() < 1e-9, "{form}: {gap}");
        }
    }
}

#[test]
fn a_conic_in_a_plane_is_proved_whichever_way_it_runs() {
    let center = Point3::new(6.0, -1.0, 5.0);
    let major = Vec3::new(0.8, 0.6, 0.0);
    for up in [true, false] {
        let (surface, chart) = plane(5.0, up);
        let in_chart = chart(center - Point3::new(0.0, 0.0, 5.0));
        let in_chart = Point2::new(in_chart.0, in_chart.1);
        for edge_up in [true, false] {
            let axis = Vec3::new(0.0, 0.0, if edge_up { 1.0 } else { -1.0 });
            let edge = Ellipse3D::with_axes(center, axis, 7.0, 2.0, major, axis.cross(major));
            let edge = edge.unwrap();
            // The chart ellipse turns with the plane's normal, the edge with
            // its own.
            let sense = if up == edge_up { 1.0 } else { -1.0 };
            for (t0, t1) in [(0.3, 2.9), (0.0, TAU), (-2.0, 1.0)] {
                // Its major axis stated either way round.
                for half_turn in [0.0, PI] {
                    let (u, v) = chart(major);
                    let rotation = v.atan2(u) + half_turn;
                    let curve = Ellipse2D::new(in_chart, 7.0, 2.0, rotation).unwrap();
                    let own = |t: f64| t.mul_add(sense, half_turn);
                    for forward in [true, false] {
                        let (a, b) = if forward { (t0, t1) } else { (t1, t0) };
                        let use_of = |curve: Ellipse2D, a: f64, b: f64| {
                            Use::new(
                                surface.clone(),
                                EdgeCurve::Ellipse(edge.clone()),
                                (t0, t1),
                                forward,
                                PCurve::new(Curve2D::Ellipse(curve), a, b),
                                (edge.evaluate(t0), edge.evaluate(t1)),
                            )
                        };
                        let what = format!("up {up} {edge_up}, {t0}..{t1}, {half_turn}, {forward}");
                        use_of(curve.clone(), own(a), own(b)).assert_proved(&what);
                        // The other arc, the opposite point, one of another
                        // size or turn, and one beside it.
                        use_of(
                            curve.clone(),
                            own(a),
                            own(b) - (own(b) - own(a)).signum() * TAU,
                        )
                        .assert_not_certified(&what);
                        use_of(curve.clone(), own(a) + PI, own(b) + PI).assert_not_certified(&what);
                        for (major, minor, turn) in [
                            (7.0, 2.0 + 1e-5, 0.0),
                            (7.0 + 1e-5, 2.0, 0.0),
                            (7.0, 2.0, 1e-5),
                        ] {
                            let other = Ellipse2D::new(in_chart, major, minor, rotation + turn);
                            use_of(other.unwrap(), own(a), own(b)).assert_not_certified(&what);
                        }
                        let beside = in_chart + (Point2::new(1e-5, 0.0) - Point2::new(0.0, 0.0));
                        let beside = Ellipse2D::new(beside, 7.0, 2.0, rotation).unwrap();
                        use_of(beside, own(a), own(b)).assert_not_certified(&what);
                    }
                }
            }
        }
    }
}

/// Right ends do not vouch for a use whose interior is off.
#[test]
fn a_planar_range_reports_an_interior_that_leaves_the_edge() {
    let (from, to) = (Point3::new(0.0, 0.0, 5.0), Point3::new(4.0, 0.0, 5.0));
    let (surface, chart) = plane(5.0, true);
    let uv = |p: Point3| {
        let (u, v) = chart(p - Point3::new(0.0, 0.0, 5.0));
        Point2::new(u, v)
    };
    let bent = |by: f64| {
        let poles = vec![uv(from), uv(Point3::new(2.0, by, 5.0)), uv(to)];
        let knots = vec![0.0, 0.0, 0.5, 1.0, 1.0];
        let spline = NurbsCurve2D::new(1, knots, poles, vec![1.0; 3]).unwrap();
        Use::new(
            surface.clone(),
            EdgeCurve::Line,
            (0.0, 1.0),
            true,
            PCurve::new(Curve2D::Nurbs(spline), 0.0, 1.0),
            (from, to),
        )
    };
    bent(0.0).assert_proved("straight");
    for by in [1e-5, 1.0] {
        for gap in [bent(by).deviation(), bent(by).range()] {
            assert!(
                matches!(gap, Ok(gap) if (gap - by).abs() < 2e-2 * by + 2e-7),
                "{by}: {gap:?}"
            );
        }
    }
}

/// A round ellipse is a circle to its pcurve, and the other way round.
#[test]
fn a_circle_and_an_ellipse_of_equal_axes_prove_each_other() {
    let center = Point3::new(6.0, -1.0, 5.0);
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let (surface, chart) = plane(5.0, true);
    let (u, v) = chart(center - Point3::new(0.0, 0.0, 5.0));
    let (from, to) = (0.4, 2.2);
    let ellipse = Ellipse3D::with_axes(center, z, 3.0, 3.0, x, y).unwrap();
    let circle = Circle3D::new_with_ref(center, z, 3.0, x).unwrap();
    // The edges start along x, which the chart has against its v axis.
    let turn = -FRAC_PI_2;
    let round = Circle2D::new(Point2::new(u, v), 3.0).unwrap();
    let oval = Ellipse2D::new(Point2::new(u, v), 3.0, 3.0, turn).unwrap();
    for (what, edge, pcurve, shift) in [
        (
            "ellipse edge",
            EdgeCurve::Ellipse(ellipse),
            Curve2D::Circle(round),
            turn,
        ),
        (
            "circle edge",
            EdgeCurve::Circle(circle),
            Curve2D::Ellipse(oval),
            0.0,
        ),
    ] {
        let ends = (at(&edge, from).unwrap(), at(&edge, to).unwrap());
        let pcurve = PCurve::new(pcurve, from + shift, to + shift);
        Use::new(surface.clone(), edge, (from, to), true, pcurve, ends).assert_proved(what);
    }
}
