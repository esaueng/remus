#![allow(clippy::unwrap_used, clippy::panic)]

use super::*;
use crate::measure::mass_properties;
use remus_math::curves::Circle3D;
use remus_math::nurbs::knot_ops::curve_knot_insert;
use remus_topology::builder::{make_circle_edge_with_ref, make_polygon_wire};
use remus_topology::explorer::solid_faces;
use std::f64::consts::{FRAC_PI_2, PI};

const O: Point3 = Point3::new(0., 0., 0.);
const X: Vec3 = Vec3::new(1., 0., 0.);
const Y: Vec3 = Vec3::new(0., 1., 0.);
const Z: Vec3 = Vec3::new(0., 0., 1.);

fn bezier(poles: &[Point3]) -> NurbsCurve {
    let n = poles.len();
    let mut knots = vec![-2.; n];
    knots.extend(vec![3.; n]);
    NurbsCurve::new(n - 1, knots, poles.to_vec(), vec![1.; n]).unwrap()
}

fn circle(
    topo: &mut Topology,
    center: Point3,
    normal: Vec3,
    reference: Vec3,
    radius: f64,
) -> WireId {
    let edge = make_circle_edge_with_ref(topo, center, normal, radius, reference, 1e-7).unwrap();
    topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap())
}

fn plane(topo: &mut Topology, wire: WireId, holes: Vec<WireId>, normal: Vec3) -> FaceId {
    topo.add_face(Face::new(wire, holes, FaceSurface::Plane { normal, d: 0. }))
}

#[test]
fn spatial_cubic_matches_closed_form_bishop_frame_and_arc_length_twist() {
    // Pythagorean hodograph. Speed 6(1+t²), tangent on a latitude
    // (.6 cos h, .6 sin h, .8), h = 2 atan t. The meridian basis
    // spins by .8 h, so subtract that to obtain parallel transport.
    let path = bezier(&[
        O,
        Point3::new(1.2, 0., 1.6),
        Point3::new(2.4, 1.2, 3.2),
        Point3::new(2.4, 3.6, 6.4),
    ]);
    let path = curve_knot_insert(&path, -0.7, 1).unwrap();
    let path = curve_knot_insert(&path, 1.35, 1).unwrap();
    for twist in [0., -2.7, 1.5] {
        let mut topo = Topology::new();
        let normal = X * 0.6 + Z * 0.8;
        let wire = circle(&mut topo, O, normal, X * 0.8 - Z * 0.6, 0.6);
        let profile = plane(&mut topo, wire, vec![], normal);
        let solid =
            crate::sweep::sweep_spline_path(&mut topo, profile, &path, twist, 1e-8).unwrap();
        let faces = solid_faces(&topo, solid).unwrap();
        assert_eq!(faces.len(), 3);
        let face = topo.face(faces[0]).unwrap();
        let FaceSurface::Nurbs(side) = face.surface() else {
            panic!("missing wall")
        };
        let edges = topo.wire(face.outer_wire()).unwrap().edges();
        assert_eq!(edges[1].edge(), edges[3].edge());
        let EdgeCurve::NurbsCurve(rail) = topo.edge(edges[1].edge()).unwrap().curve() else {
            panic!("missing seam")
        };
        for i in 0..=103 {
            let t = f64::from(i) / 103.;
            let h = 2. * t.atan();
            let (sin, cos) = h.sin_cos();
            let length = 6. * t + 2. * t.powi(3);
            let (sy, cx) = (twist * length / 8. - 0.8 * h).sin_cos();
            let center = Point3::new(3.6 * t - 1.2 * t.powi(3), 3.6 * t * t, 0.8 * length);
            let meridian = Vec3::new(0.8 * cos, 0.8 * sin, -0.6);
            let east = Vec3::new(-sin, cos, 0.);
            let expected = center + (meridian * cx + east * sy) * 0.6;
            for actual in [
                rail.evaluate(t),
                side.evaluate(0., t),
                side.evaluate(2. * PI, t),
            ] {
                assert!(
                    (actual - expected).length() < 1e-8,
                    "t={t}, got {actual:?}, expected {expected:?}"
                );
            }
        }
        let volume = mass_properties(&topo, solid).unwrap().mass;
        assert!((volume - PI * 0.36 * 8.).abs() < 1e-6, "volume {volume}");
    }
}

#[test]
fn eccentric_annulus_uses_the_signed_bend_correction() {
    // P=(2t²,0,4t), with total bend pi/4. The centre of the
    // annulus runs inward of the path by .35 over the whole turn.
    let mut topo = Topology::new();
    let path = bezier(&[O, O + Z * 2., O + X * 2. + Z * 4.]);
    let outer = circle(&mut topo, O + X * 0.35, Z, X, 0.5);
    let inner = circle(&mut topo, O + X * 0.35, Z, X, 0.2);
    let profile = plane(&mut topo, outer, vec![inner], -Z);
    let solid = sweep_spline_path(&mut topo, profile, &path, 0., 1e-7).unwrap();
    let length = 2. * (2_f64.sqrt() + 1_f64.asinh());
    let expected = PI * (0.25 - 0.04) * (length - 0.35 * PI / 4.);
    let actual = mass_properties(&topo, solid).unwrap().mass;
    assert!((expected - actual).abs() < 1e-6, "{expected} vs {actual}");
}

#[test]
fn mixed_arc_and_line_edges_share_their_rails() {
    let mut topo = Topology::new();
    let a = topo.add_vertex(Vertex::new(O + X, 1e-7));
    let b = topo.add_vertex(Vertex::new(O - X, 1e-7));
    let mut arc = Edge::new(
        a,
        b,
        EdgeCurve::Circle(Circle3D::with_axes(O, Z, 1., X, Y).unwrap()),
    );
    arc.set_trim(Some((0., PI)));
    let arc = topo.add_edge(arc);
    let line = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
    let wire = topo.add_wire(
        Wire::new(
            vec![OrientedEdge::new(line, true), OrientedEdge::new(arc, false)],
            true,
        )
        .unwrap(),
    );
    let profile = plane(&mut topo, wire, vec![], Z);
    let path = bezier(&[O, O + Z, O + Z * 3., O + Z * 8.]);
    let solid = sweep_spline_path(&mut topo, profile, &path, FRAC_PI_2, 1e-7).unwrap();
    assert_eq!(solid_faces(&topo, solid).unwrap().len(), 4);
    let volume = mass_properties(&topo, solid).unwrap().mass;
    assert!((volume - 4. * PI).abs() < 1e-6, "volume {volume}");
}

#[test]
fn invalid_and_unqualified_sweeps_leave_the_arena_alone() {
    let mut topo = Topology::new();
    let wire = make_polygon_wire(
        &mut topo,
        &[O - X - Y, O + X - Y, O + X + Y, O - X + Y],
        1e-7,
    )
    .unwrap();
    let face = plane(&mut topo, wire, vec![], Z);
    let slots = topo.allocated_slot_count();
    let straight = bezier(&[O, O + Z * 4.]);
    let rational = NurbsCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![O, O + Z, O + Z * 4.],
        vec![1., 0.9, 1.],
    )
    .unwrap();
    for path in [
        rational,
        bezier(&[O, O, O + Z * 4.]),
        bezier(&[O, O + X, O + Z * 4.]),
        bezier(&[O + Z, O + Z * 4.]),
        bezier(&[O, O + Z * 0.1, O + Z * 2. + X]),
        bezier(&[O, O + Z * 3., O - Z, O + Z * 2.]),
        bezier(&[O, O + Z, O, O + Z]), // stationary at the middle with no reversal
        bezier(&[O, O + Z * 4., O + X * 4., O]), // return to the same section
        curve_knot_insert(&bezier(&[O, O + Z, O + Z * 2., O + Z * 3.]), 0., 2).unwrap(),
    ] {
        assert!(sweep_spline_path(&mut topo, face, &path, 0., 1e-7).is_err());
    }
    for (angle, tol) in [
        (0., 0.),
        (0., f64::NAN),
        (f64::INFINITY, 1e-6),
        (1e8, 1e-6),
        (0., 1e-22),
    ] {
        assert!(sweep_spline_path(&mut topo, face, &straight, angle, tol).is_err());
    }
    assert_eq!(topo.allocated_slot_count(), slots);
    let solid = sweep_spline_path(&mut topo, face, &straight, 0., 1e-7).unwrap();
    assert!((mass_properties(&topo, solid).unwrap().mass - 16.).abs() < 1e-8);
}

#[test]
fn translated_multispan_rectangle_has_pappus_volume() {
    // A genuine piecewise cubic with an inflection and two interior knots.
    let start = Point3::new(13., -7., 2.);
    let path = NurbsCurve::new(
        3,
        vec![2., 2., 2., 2., 3., 5., 6., 6., 6., 6.],
        vec![
            start,
            start + Z * 2.,
            start + X + Z * 4.,
            start - X + Z * 7.,
            start + Y + Z * 9.,
            start + Y + Z * 11.,
        ],
        vec![1.; 6],
    )
    .unwrap();
    let mut topo = Topology::new();
    let x = X * 0.3;
    let y = Y * 0.5;
    let wire = make_polygon_wire(
        &mut topo,
        &[start - x - y, start + x - y, start + x + y, start - x + y],
        1e-7,
    )
    .unwrap();
    let profile = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: Z, d: 2. },
    ));
    let solid = sweep_spline_path(&mut topo, profile, &path, -1.7, 1e-9).unwrap();
    let expected = 0.6 * path.arc_length(4096);
    let actual = mass_properties(&topo, solid).unwrap().mass;
    assert!((expected - actual).abs() < 1e-6, "{expected} vs {actual}");
}

#[test]
fn tight_fit_rejects_an_axial_profile_offset_without_allocating() {
    let path = bezier(&[O, O + Z]);
    for dz in [5e-8, -5e-8] {
        let mut topo = Topology::new();
        let p = O + Z * dz;
        let wire = make_polygon_wire(
            &mut topo,
            &[p - X - Y, p + X - Y, p + X + Y, p - X + Y],
            1e-7,
        )
        .unwrap();
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane { normal: Z, d: dz },
        ));
        let before = topo.allocated_slot_count();
        assert!(matches!(
            sweep_spline_path(&mut topo, face, &path, 0., 1e-9),
            Err(OperationsError::InvalidInput { .. })
        ));
        assert_eq!(topo.allocated_slot_count(), before);
    }
}
