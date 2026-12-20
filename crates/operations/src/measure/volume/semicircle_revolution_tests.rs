//! Partial turns of a profile whose meridian is a circular arc closed by a
//! chord square to the radial direction: a D, and segments a hair either side
//! of it. The arc sweeps a torus band; its copy at the far end of the turn
//! runs the arc the other way down its trim. A semicircle's ends lie exactly
//! half a turn apart on its circle, so the torus window reader's shorter-arc
//! guess for the copy's middle was a tie, broken toward the tube's inner
//! equator: a half turn of the D with its arc facing away from the axis (its
//! chord sweeping a reversed cylinder, which sends the body to the per-face
//! reading) measured 2204.8 against Pappus's 3983.0, and three-quarter turns
//! a fifth of their volume. The arc now gives its middle from its own trim.
//!
//! Oracle: Pappus, `θ · A · x̄`, with the circular segment's closed-form area
//! `r² (2α − sin 2α) / 2` and centroid `4 r sin³α / (3 (2α − sin 2α))` from the
//! circle's centre, for the arc's half-angle `α`. `mass_properties` reads the
//! same bodies on another route and is held to the same oracle.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use super::*;
use remus_math::curves::Circle3D;
use remus_topology::edge::Edge;
use remus_topology::face::Face;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// The profile plane: `x` runs out from the axis, `y` along it.
struct Sketch {
    origin: Point3,
    x: Vec3,
    y: Vec3,
}

impl Sketch {
    fn at(&self, q: [f64; 2]) -> Point3 {
        self.origin + self.x * q[0] + self.y * q[1]
    }
}

fn sketches() -> Vec<Sketch> {
    vec![
        Sketch {
            origin: Point3::new(0., 0., 0.),
            x: Vec3::new(1., 0., 0.),
            y: Vec3::new(0., 0., 1.),
        },
        // A 3-4-5 basis turned out of every coordinate plane.
        Sketch {
            origin: Point3::new(0., 0., 0.),
            x: Vec3::new(0.8, -0.6, 0.),
            y: Vec3::new(0.48, 0.64, 0.6),
        },
        Sketch {
            origin: Point3::new(1e3, -2e3, 5e2),
            x: Vec3::new(0., 1., 0.),
            y: Vec3::new(1., 0., 0.),
        },
        Sketch {
            origin: Point3::new(-3e4, 7e4, 2e4),
            x: Vec3::new(0.8, -0.6, 0.),
            y: Vec3::new(0.48, 0.64, 0.6),
        },
    ]
}

/// One circular segment of the profile.
#[derive(Clone, Copy, Debug)]
struct Segment {
    /// Distance of the circle's centre from the axis, and its height.
    centre: [f64; 2],
    radius: f64,
    /// Half the arc's sweep; `π/2` is the D.
    half_angle: f64,
    /// `1` when the arc bulges away from the axis, `-1` toward it.
    side: f64,
}

impl Segment {
    fn area(self) -> f64 {
        let a = self.half_angle;
        self.radius * self.radius * (2. * a - (2. * a).sin()) / 2.
    }

    /// The centroid's distance from the axis.
    fn centroid(self) -> f64 {
        let a = self.half_angle;
        let from_centre = 4. * self.radius * a.sin().powi(3) / (3. * (2. * a - (2. * a).sin()));
        self.centre[0] + self.side * from_centre
    }
}

/// The segment as a planar face: the arc from the chord's lower end round to
/// its upper end, then the chord; `reversed` runs the loop the other way.
fn segment_face(t: &mut Topology, s: &Sketch, seg: Segment, reversed: bool) -> FaceId {
    let tol = remus_math::tolerance::Tolerance::new().linear;
    let [c, h] = seg.centre;
    let (r, a) = (seg.radius, seg.half_angle);
    let chord = c + seg.side * r * a.cos();
    let lower = t.add_vertex(Vertex::new(s.at([chord, h - r * a.sin()]), tol));
    let upper = t.add_vertex(Vertex::new(s.at([chord, h + r * a.sin()]), tol));
    // On the mirrored circle when the arc bulges toward the axis, so the
    // trim still rises from the lower end.
    let normal = s.x.cross(s.y) * seg.side;
    let circle = Circle3D::with_axes(s.at([c, h]), normal, r, s.x * seg.side, s.y).unwrap();
    let mut arc = Edge::with_tolerance(lower, upper, EdgeCurve::Circle(circle), Some(tol));
    arc.set_trim(Some((-a, a)));
    let arc = t.add_edge(arc);
    let line = t.add_edge(Edge::with_tolerance(upper, lower, EdgeCurve::Line, None));
    let edges = if reversed {
        vec![
            OrientedEdge::new(line, false),
            OrientedEdge::new(arc, false),
        ]
    } else {
        vec![OrientedEdge::new(arc, true), OrientedEdge::new(line, true)]
    };
    let wire = t.add_wire(Wire::new(edges, true).unwrap());
    let (normal, d) = remus_topology::builder::wire_plane(t, wire).unwrap();
    t.add_face(Face::new(
        wire,
        Vec::new(),
        FaceSurface::Plane { normal, d },
    ))
}

fn close(got: f64, expected: f64, what: &str) {
    assert!(
        (got - expected).abs() <= 1e-9 * expected.abs(),
        "{what}: {got} against {expected}"
    );
}

fn check(s: &Sketch, seg: Segment, angle: f64, axis: Vec3, reversed: bool) {
    let what = format!(
        "origin {:?}, x {:?}, {seg:?}, turn {angle}, axis {axis:?}, reversed {reversed}",
        s.origin, s.x
    );
    let mut t = Topology::new();
    let face = segment_face(&mut t, s, seg, reversed);
    let solid = crate::revolve::revolve(&mut t, face, s.origin, axis, angle).unwrap();
    let expected = angle * seg.area() * seg.centroid();
    close(
        crate::measure::solid_volume(&t, solid, 1e-3).unwrap(),
        expected,
        &format!("{what}: volume"),
    );
    close(
        crate::measure::mass_properties(&t, solid).unwrap().mass,
        expected,
        &format!("{what}: mass"),
    );
}

const K: f64 = 1.584_083_807_111_453_8;

fn segment(half_angle: f64, side: f64) -> Segment {
    Segment {
        centre: [if side > 0. { 6. * K } else { 16. * K }, 6. * K],
        radius: 5. * K,
        half_angle,
        side,
    }
}

/// The D bulging away from the axis or toward it, through every turn, in
/// every placement, about either sense of the axis, wound either way.
#[test]
fn semicircular_meridian_turns_measure_pappus() {
    for s in sketches() {
        for side in [1.0, -1.0] {
            for angle in [FRAC_PI_2, PI, 1.5 * PI, 1.9 * PI, TAU] {
                for axis in [s.y, -s.y] {
                    for reversed in [false, true] {
                        check(&s, segment(FRAC_PI_2, side), angle, axis, reversed);
                    }
                }
            }
        }
    }
}

/// Segments `1e-3` and `1e-7` either side of the D: the shorter-arc guess
/// read the larger ones' far-end copies on the wrong side as well.
#[test]
fn near_semicircular_meridian_turns_measure_pappus() {
    let placements = sketches();
    for s in [&placements[1], &placements[3]] {
        for delta in [-1e-3, 1e-3, -1e-7, 1e-7] {
            for side in [1.0, -1.0] {
                for angle in [PI, 1.5 * PI] {
                    for axis in [s.y, -s.y] {
                        check(s, segment(FRAC_PI_2 + delta, side), angle, axis, false);
                    }
                }
            }
        }
    }
}

/// The reader's middle of a circular edge: the stored trim's middle when the
/// trim runs between the vertices either way, the shorter arc otherwise.
#[test]
fn circle_edge_midpoint_follows_a_matching_trim() {
    let tol = 1e-7;
    let circle = Circle3D::with_axes(
        Point3::new(1., 2., 3.),
        Vec3::new(0., 0., 1.),
        2.,
        Vec3::new(1., 0., 0.),
        Vec3::new(0., 1., 0.),
    )
    .unwrap();
    let on = |a: f64| circle.evaluate(a);
    let mut t = Topology::new();
    let mut mid_of = |a0: f64, a1: f64, trim: Option<(f64, f64)>| {
        let v0 = t.add_vertex(Vertex::new(on(a0), tol));
        let v1 = t.add_vertex(Vertex::new(on(a1), tol));
        let mut edge = Edge::with_tolerance(v0, v1, EdgeCurve::Circle(circle.clone()), Some(tol));
        edge.set_trim(trim);
        let (sv, ev) = (t.vertex(v0).unwrap(), t.vertex(v1).unwrap());
        circle_edge_midpoint(&edge, &circle, sv, ev)
    };
    let near = |p: Point3, a: f64| (p - on(a)).length() < 1e-12;
    // A semicircle either way down its trim: the middle is the trim's.
    assert!(near(
        mid_of(FRAC_PI_2, -FRAC_PI_2, Some((FRAC_PI_2, -FRAC_PI_2))),
        0.
    ));
    assert!(near(
        mid_of(-FRAC_PI_2, FRAC_PI_2, Some((-FRAC_PI_2, FRAC_PI_2))),
        0.
    ));
    assert!(near(
        mid_of(FRAC_PI_2, 1.5 * PI, Some((FRAC_PI_2, 1.5 * PI))),
        PI
    ));
    // A major arc keeps its own side.
    assert!(near(mid_of(0.1, -0.1, Some((0.1, TAU - 0.1))), PI));
    // No trim, or one that does not end on the vertices: the shorter arc.
    assert!(near(mid_of(0.1, -0.1, None), 0.));
    assert!(near(mid_of(0.1, -0.1, Some((0.2, TAU - 0.2))), 0.));
    assert!(near(mid_of(0.1, 0.5, Some((0.1, 0.1 + TAU))), 0.3));
}

/// Endpoints transformed independently of the carrier can round to different
/// stored coordinates. The vertex's tolerance alone may be smaller than this.
#[test]
fn distant_trim_keeps_its_semicircle() {
    let centre = Point3::new(1e9, 2., 3.);
    let circle = Circle3D::with_axes(
        centre,
        Vec3::new(0., 0., 1.),
        2.,
        Vec3::new(1., 0., 0.),
        Vec3::new(0., 1., 0.),
    )
    .unwrap();
    let mut t = Topology::new();
    let tol = 1e-7;
    let a = t.add_vertex(Vertex::new(Point3::new(1e9, 4., 3.), tol));
    let b = t.add_vertex(Vertex::new(Point3::new(1e9_f64.next_down(), 0., 3.), tol));
    let c = t.add_vertex(Vertex::new(
        Point3::new(1e9_f64.next_down().next_down(), 0., 3.),
        tol,
    ));
    let d = t.add_vertex(Vertex::new(Point3::new(1e9_f64.next_down(), 8e-8, 3.), tol));
    for (start, end) in [(a, b), (b, a), (a, c), (c, a), (a, d), (d, a)] {
        let mut edge =
            Edge::with_tolerance(start, end, EdgeCurve::Circle(circle.clone()), Some(tol));
        edge.set_trim(Some((FRAC_PI_2, -FRAC_PI_2)));
        let mid = circle_edge_midpoint(
            &edge,
            &circle,
            t.vertex(start).unwrap(),
            t.vertex(end).unwrap(),
        );
        assert_eq!(mid, circle.evaluate(0.));
    }

    // An unrelated major arc, with a gap just beyond the allowance
    // or a full radius away, still takes the shorter-arc fallback.
    for gap in [1.1e-6, 2.] {
        let c = t.add_vertex(Vertex::new(Point3::new(1e9 + 2., 2. + gap, 3.), tol));
        let mut edge = Edge::with_tolerance(c, a, EdgeCurve::Circle(circle.clone()), Some(tol));
        edge.set_trim(Some((TAU, FRAC_PI_2)));
        let mid = circle_edge_midpoint(&edge, &circle, t.vertex(c).unwrap(), t.vertex(a).unwrap());
        assert!(mid.x() > centre.x() && mid.y() > centre.y());
    }

    // Here the same placement allowance would swallow most of the
    // radius. Do not use it to admit a major arc off by half a radius.
    let tiny = Circle3D::with_axes(
        centre,
        Vec3::new(0., 0., 1.),
        1e-6,
        Vec3::new(1., 0., 0.),
        Vec3::new(0., 1., 0.),
    )
    .unwrap();
    let start = t.add_vertex(Vertex::new(tiny.evaluate(0.5), tol));
    let end = t.add_vertex(Vertex::new(tiny.evaluate(FRAC_PI_2), tol));
    let mut edge = Edge::with_tolerance(start, end, EdgeCurve::Circle(tiny.clone()), Some(tol));
    edge.set_trim(Some((TAU, FRAC_PI_2)));
    let mid = circle_edge_midpoint(
        &edge,
        &tiny,
        t.vertex(start).unwrap(),
        t.vertex(end).unwrap(),
    );
    assert!(mid.x() > centre.x() && mid.y() > centre.y());
}

/// Independently transform the side carrier, the meridian and its ends.
#[test]
fn distant_transformed_turn_measures_pappus() {
    let s = &sketches()[1];
    let seg = segment(FRAC_PI_2, 1.);
    let mut t = Topology::new();
    let face = segment_face(&mut t, s, seg, false);
    let solid = crate::revolve::revolve(&mut t, face, s.origin, s.y, PI).unwrap();
    let shift = remus_math::mat::Mat4::translation(1e9, -2e8, 4e8);
    crate::transform::transform_solid(&mut t, solid, &shift).unwrap();
    let expected = PI * seg.area() * seg.centroid();
    let got = crate::measure::solid_volume(&t, solid, 1e-3).unwrap();
    // At 1e9 the spacing of the stored coordinates is about 1.2e-7.
    assert!(
        (got - expected).abs() < 1e-7 * expected,
        "{got} against {expected}"
    );
}
