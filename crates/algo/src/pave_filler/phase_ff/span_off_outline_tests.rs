//! Closed-form oracles for `plane_span_off_outline`: a span of a section
//! circle certified off a planar face by the face's own outline, and the
//! meets whose rounding is too large to certify anything (tests).
#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId};
use remus_topology::wire::{OrientedEdge, Wire};

use super::plane_hole_tests::{circle_wire, plane_at, vertex};
use super::plane_span_off_outline;

const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn circle((x, y): (f64, f64), r: f64) -> Circle3D {
    Circle3D::new(Point3::new(x, y, 0.0), Z, r).unwrap()
}

/// The lower half of a disc of radius `r` about `(x, y)`: its bottom
/// semicircle and the diameter along `y`, counterclockwise.
fn lower_half_disc(topo: &mut Topology, (x, y): (f64, f64), r: f64) -> FaceId {
    let rim = circle((x, y), r);
    let (left_p, right_p) = (Point3::new(x - r, y, 0.0), Point3::new(x + r, y, 0.0));
    // Counterclockwise from the left end to the right one runs under the
    // centre.
    let t_left = rim.project(left_p);
    let t_right = t_left + (rim.project(right_p) - t_left).rem_euclid(TAU);
    let left = vertex(topo, left_p);
    let right = vertex(topo, right_p);
    let mut arc = Edge::new(left, right, EdgeCurve::Circle(rim));
    arc.set_trim(Some((t_left, t_right)));
    let arc = topo.add_edge(arc);
    let diameter = topo.add_edge(Edge::new(right, left, EdgeCurve::Line));
    let wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(arc, true),
                OrientedEdge::new(diameter, true),
            ],
            true,
        )
        .unwrap(),
    );
    topo.add_face(Face::new(wire, Vec::new(), plane_at(0.0)))
}

/// The parameter span of `section` from `from` to `to` radians about its
/// own centre, counterclockwise.
fn span(section: &Circle3D, from: f64, to: f64) -> (f64, f64) {
    let at = |a: f64| {
        let (s, c) = a.sin_cos();
        section.project(section.center() + Vec3::new(c, s, 0.0) * section.radius())
    };
    let t0 = at(from);
    (t0, t0 + (at(to) - t0).rem_euclid(TAU))
}

/// A pin's circle on the lower half of a split end face: its upper half is
/// off the face (the diameter meets it at the span's ends only), its lower
/// half and any span reaching across the diameter are not, at the origin
/// and 1e3 out.
#[test]
fn a_half_circle_beyond_a_split_line_is_off_the_face() {
    let tol = Tolerance::new();
    for at in [(0.0, 0.0), (1000.0, -1000.0)] {
        let mut topo = Topology::new();
        let face = lower_half_disc(&mut topo, at, 7.5);
        let pin = circle(at, 2.0);
        for (from, to, off) in [
            (0.0, PI, true),
            (0.3, 2.5, true),
            (PI, TAU, false),
            (-0.3, PI, false),
            (FRAC_PI_2, 1.5 * PI, false),
        ] {
            assert_eq!(
                plane_span_off_outline(&topo, face, &pin, span(&pin, from, to), tol).unwrap(),
                off,
                "at {at:?}: span {from} .. {to}"
            );
        }
    }
}

/// Two circles of radius 1e8 whose centres lie 1.1 apart meet at
/// `x = 0.55`; a centre's rounding moves that meet by units. A span from
/// `x = 0.7` on the upper half round to `π` holds the true meet 0.15 from
/// its start, where the face's material reaches it: it is never certified
/// off the face.
#[test]
fn an_ill_conditioned_meet_certifies_nothing() {
    let tol = Tolerance {
        linear: 1e-4,
        ..Tolerance::new()
    };
    let r = 1e8;
    let mut topo = Topology::new();
    let wire = circle_wire(&mut topo, &circle((1.1, 0.0), r), true);
    let face = topo.add_face(Face::new(wire, Vec::new(), plane_at(0.0)));
    let section = circle((0.0, 0.0), r);
    let from = (0.7 / r).acos();
    assert!(!plane_span_off_outline(&topo, face, &section, span(&section, from, PI), tol).unwrap());
}

/// A meet's uncertainty must lie wholly within the band of an end: on the
/// split disc 1e3 out, a span starting inside the band of the diameter's
/// meet by less than the meet's rounding bound is not certified, while one
/// starting on the meet is.
#[test]
fn a_meet_is_at_an_end_only_with_its_whole_rounding() {
    let tol = Tolerance::new();
    let mut topo = Topology::new();
    let at = (1000.0, -1000.0);
    let face = lower_half_disc(&mut topo, at, 7.5);
    let pin = circle(at, 2.0);
    let margin = 10.0 * tol.linear / 2.0;
    assert!(plane_span_off_outline(&topo, face, &pin, span(&pin, 0.0, PI), tol).unwrap());
    let inside = margin * (1.0 - 1e-9);
    assert!(
        !plane_span_off_outline(&topo, face, &pin, span(&pin, -inside, PI), tol).unwrap(),
        "a meet at the band's edge, its rounding reaching into the span"
    );
}
