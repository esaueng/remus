#![allow(clippy::unwrap_used)]

use crate::measure::solid_area_with_ruled_walls;
use crate::sweep::sweep_spline_path;
use remus_math::curves::Circle3D;
use remus_math::nurbs::NurbsCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::builder::make_circle_edge_with_ref;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use std::f64::consts::{PI, TAU};

const O: Point3 = Point3::new(0., 0., 0.);
const X: Vec3 = Vec3::new(1., 0., 0.);
const Y: Vec3 = Vec3::new(0., 1., 0.);
const Z: Vec3 = Vec3::new(0., 0., 1.);

fn sweep(t: &mut Topology, edges: Vec<OrientedEdge>, poles: &[Point3], twist: f64) -> SolidId {
    let wire = t.add_wire(Wire::new(edges, true).unwrap());
    let profile = t.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: Z, d: 0. },
    ));
    let n = poles.len();
    let mut knots = vec![0.; n];
    knots.extend(vec![1.; n]);
    let path = NurbsCurve::new(n - 1, knots, poles.to_vec(), vec![1.; n]).unwrap();
    sweep_spline_path(t, profile, &path, twist, 1e-7).unwrap()
}

#[test]
fn eccentric_disc_twist_resolves_narrow_minima_inside_profile_spans() {
    // The normal component of the centre's rotational velocity is
    // offset * twist * sin(theta). Rotation about the centre is tangential.
    // Integrate in physical angle by the periodic trapezoid rule.
    let mut t = Topology::new();
    let twist = 16. * TAU;
    let edge = make_circle_edge_with_ref(&mut t, O + X * 1.5, Z, 0.5, X + Y, 1e-7).unwrap();
    let solid = sweep(
        &mut t,
        vec![OrientedEdge::new(edge, true)],
        &[O, O + Z * 10.],
        twist,
    );
    let n = 16384;
    let stretch = (0..n)
        .map(|i| {
            let theta = TAU * f64::from(i) / f64::from(n);
            10_f64.hypot(1.5 * twist * theta.sin())
        })
        .sum::<f64>()
        / f64::from(n);
    let expected = PI * (stretch + 0.5);
    let area = solid_area_with_ruled_walls(&t, solid, 1e-4).unwrap();
    assert!(
        (area - expected).abs() < 1e-8 * expected,
        "{area} vs {expected}"
    );
}

#[test]
fn bent_half_disc_includes_both_the_diameter_and_the_curved_wall() {
    // P(t)=(2t²,0,4t) bends towards X. On both the upper semicircle
    // and its diameter the signed bend correction integrates to zero
    // by reflection across Y. Each wall contributes length × perimeter.
    let mut t = Topology::new();
    let a = t.add_vertex(Vertex::new(O + X, 1e-7));
    let b = t.add_vertex(Vertex::new(O - X, 1e-7));
    let mut arc = Edge::new(
        a,
        b,
        EdgeCurve::Circle(Circle3D::with_axes(O, Z, 1., X, Y).unwrap()),
    );
    arc.set_trim(Some((0., PI)));
    let arc = t.add_edge(arc);
    let line = t.add_edge(Edge::new(b, a, EdgeCurve::Line));
    let solid = sweep(
        &mut t,
        vec![OrientedEdge::new(arc, true), OrientedEdge::new(line, true)],
        &[O, O + Z * 2., O + X * 2. + Z * 4.],
        0.,
    );
    let expected = PI + (PI + 2.) * 2. * (2_f64.sqrt() + 1_f64.asinh());
    let area = solid_area_with_ruled_walls(&t, solid, 1e-4).unwrap();
    assert!(
        (area - expected).abs() < 1e-8 * expected,
        "{area} vs {expected}"
    );
}

#[test]
fn whole_rims_do_not_qualify_a_shortened_seam_or_an_inner_trim() {
    use remus_topology::explorer::solid_faces;
    let mut t = Topology::new();
    let edge = make_circle_edge_with_ref(&mut t, O, Z, 0.25, X, 1e-7).unwrap();
    let solid = sweep(
        &mut t,
        vec![OrientedEdge::new(edge, true)],
        &[O, O + Z * 2., O + X * 2. + Z * 4.],
        -1.,
    );
    let faces = solid_faces(&t, solid).unwrap();
    let wall = faces[0];
    let outer = t.face(wall).unwrap().outer_wire();
    let seam = t.wire(outer).unwrap().edges()[1].edge();
    let expected = TAU * 0.25 * (2. * (2_f64.sqrt() + 1_f64.asinh()) + 0.25);
    let area = super::area(&t, &faces, 1e-4).unwrap();
    assert!(
        (area - expected).abs() < 1e-8 * expected,
        "{area} vs {expected}"
    );
    t.edge_mut(seam).unwrap().set_trim(Some((0., 0.75)));
    assert!(super::area(&t, &faces, 1e-4).is_none());
    t.edge_mut(seam).unwrap().set_trim(Some((0., 1.)));
    let hole = t.face(faces[1]).unwrap().outer_wire();
    t.set_face_boundary_wires(wall, outer, vec![hole]).unwrap();
    assert!(super::area(&t, &faces, 1e-4).is_none());
}

#[test]
fn square_twist_resolves_the_slow_point_on_each_side() {
    let mut t = Topology::new();
    let twist = 16. * TAU;
    let corners = [O - X - Y, O + X - Y, O + X + Y, O - X + Y];
    let w = remus_topology::builder::make_polygon_wire(&mut t, &corners, 1e-7).unwrap();
    let edges = t.wire(w).unwrap().edges().to_vec();
    let solid = sweep(&mut t, edges, &[O, O + Z * 10.], twist);
    // On each of four sides the Jacobian at abscissa x is
    // hypot(10, twist*x). Integrate from -1 to 1 and include both caps.
    let side = 10_f64.hypot(twist) + 100. / twist * (twist / 10.).asinh();
    let expected = 8. + 4. * side;
    let faces = remus_topology::explorer::solid_faces(&t, solid).unwrap();
    let adaptive = super::area(&t, &faces, 1e-4).unwrap();
    assert_eq!(
        solid_area_with_ruled_walls(&t, solid, 1e-4)
            .unwrap()
            .to_bits(),
        adaptive.to_bits()
    );
    let area = solid_area_with_ruled_walls(&t, solid, 1e-4).unwrap();
    assert!(
        (area - expected).abs() < 1e-8 * expected,
        "{area} vs {expected}"
    );
}
