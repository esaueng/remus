//! Issue #2032. Compare with analytic dimensions, independent of the
//! parameterization or sampling of the profile.
use super::*;
use remus_topology::builder::{make_circle_edge_with_ref, make_ellipse_edge_with_ref};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const NORMAL: Vec3 = Vec3::new(0.0, -1.0, 0.0);

fn refused(topo: &mut Topology, face: FaceId, o: Point3, axis: Vec3, pitch: f64, turns: f64) {
    // Include retired slots, attributes, p-curves and journal in the comparison.
    let snapshot = |t: &Topology| {
        remus_io::snapshot::write_snapshot(t, "clearance", &[], remus_io::ImportLimits::default())
            .unwrap()
    };
    let before = snapshot(topo);
    let result = helical_sweep_in_place(topo, face, o, axis, pitch, turns);
    assert!(
        matches!(&result, Err(OperationsError::InvalidInput { reason }) if reason.contains("overlap")),
        "pitch {pitch} turns {turns}: {result:?}"
    );
    assert_eq!(snapshot(topo), before);
}

#[test]
fn oblique_diameter_three_is_independent_of_seam_and_placement() {
    let (sin, cos) = 0.09_f64.sin_cos();
    let axis = Z * cos + X * sin;
    let radial = X * cos - Z * sin;
    for (scale, o) in [
        (1., origin()),
        (0.01, Point3::new(4., 5., 6.)),
        (100., Point3::new(1e6, 2e6, -3e6)),
    ] {
        for seam in [Z, radial, (Z + X).normalize().unwrap()] {
            let mut topo = Topology::new();
            let center = o + radial * (12. * scale) + axis * (2. * scale);
            let edge =
                make_circle_edge_with_ref(&mut topo, center, NORMAL, 1.5 * scale, seam, 1e-7)
                    .unwrap();
            let face = face_from_edges(
                &mut topo,
                vec![OrientedEdge::new(edge, true)],
                NORMAL,
                center,
            );
            refused(&mut topo, face, o, axis, 2.997 * scale, 1.);
            refused(&mut topo, face, o, -axis, -3. * scale, 2.5);
            for (pitch, turns) in [(2.997, 0.98), (-3.003, 2.5)] {
                let solid =
                    helical_sweep_in_place(&mut topo, face, o, axis, pitch * scale, turns).unwrap();
                assert_valid(&topo, solid, "oblique circle");
            }
        }
    }
}

#[test]
fn six_arcs_with_extrema_just_after_a_join() {
    let mut topo = Topology::new();
    let center = Point3::new(12., 0., 0.);
    let circle = Circle3D::new_with_ref(center, NORMAL, 1.5, Z).unwrap();
    let angle = |i: i32| TAU * f64::from(i) / 6. - 0.01;
    let vertices: Vec<_> = (0..6)
        .map(|i| topo.add_vertex(Vertex::new(circle.evaluate(angle(i)), 1e-7)))
        .collect();
    let mut edges = Vec::new();
    for i in 0..6 {
        let mut edge = Edge::new(
            vertices[i],
            vertices[(i + 1) % 6],
            EdgeCurve::Circle(circle.clone()),
        );
        let j = i32::try_from(i).unwrap();
        edge.set_trim(Some((angle(j), angle(j + 1))));
        edges.push(OrientedEdge::new(topo.add_edge(edge), true));
    }
    let face = face_from_edges(&mut topo, edges, NORMAL, center);
    refused(&mut topo, face, origin(), Z, 2.999_925, 1.);
    refused(&mut topo, face, origin(), Z, -3., 3.);
    let solid = helical_sweep_in_place(&mut topo, face, origin(), Z, 3.000_075, 1.).unwrap();
    assert_valid(&topo, solid, "six arcs");
}

#[test]
fn slanted_ellipse_uses_the_longest_axial_chord() {
    let mut topo = Topology::new();
    let center = Point3::new(12., 0., 0.);
    let (s, c) = 0.75_f64.sin_cos();
    let edge = make_ellipse_edge_with_ref(&mut topo, center, NORMAL, 4., 0.5, X * c + Z * s, 1e-7)
        .unwrap();
    let face = face_from_edges(
        &mut topo,
        vec![OrientedEdge::new(edge, true)],
        NORMAL,
        center,
    );
    // Central axial chord from the ellipse equation. Height is 5.502.
    let chord = 2. / (s / 4.).hypot(c / 0.5);
    for (pitch, turns) in [(3., 1.), (-3., 2.25), (chord + 1e-4, 4.)] {
        let solid = helical_sweep_in_place(&mut topo, face, origin(), Z, pitch, turns).unwrap();
        assert_valid(&topo, solid, "slanted ellipse");
    }
    refused(&mut topo, face, origin(), Z, chord, 1.);
    refused(&mut topo, face, origin(), Z, -chord + 1e-4, 2.);
}

#[test]
fn sloping_strip_with_a_hole_is_clear_across_many_translates() {
    let mut topo = Topology::new();
    let outside = [(6., 0.), (14., 8.), (14., 9.), (6., 1.)];
    let outer = xz_polygon(&mut topo, &outside);
    let inner = xz_polygon(
        &mut topo,
        &[(8., 2.25), (8., 2.75), (12., 6.75), (12., 6.25)],
    );
    let face = topo.add_face(Face::new(
        topo.face(outer).unwrap().outer_wire(),
        vec![topo.face(inner).unwrap().outer_wire()],
        FaceSurface::Plane {
            normal: NORMAL,
            d: 0.,
        },
    ));
    let solid = helical_sweep_in_place(&mut topo, face, origin(), Z, -1.25, 8.5).unwrap();
    assert_valid(&topo, solid, "holed strip");
    refused(&mut topo, face, origin(), Z, 0.99, 2.);
}

#[test]
fn narrow_rational_span_between_samples_is_not_skipped() {
    let mut topo = Topology::new();
    let p = |x, z| Point3::new(x, 0., z);
    let v = [p(8., 0.), p(12., 0.), p(12., 1.), p(8., 1.)]
        .map(|point| topo.add_vertex(Vertex::new(point, 1e-7)));
    // The middle quadratic span reaches z=3 exactly halfway through it.
    let n = NurbsCurve::new(
        2,
        vec![0., 0., 0., 0.41, 0.41, 0.410_001, 0.410_001, 1., 1., 1.],
        vec![
            p(12., 1.),
            p(11.5, 1.),
            p(11., 1.),
            p(10., 4.),
            p(9., 1.),
            p(8.5, 1.),
            p(8., 1.),
        ],
        vec![1., 1., 1., 2., 1., 1., 1.],
    )
    .unwrap();
    let mut top = Edge::new(v[2], v[3], EdgeCurve::NurbsCurve(n));
    top.set_trim(Some((0., 1.)));
    let edges = [
        Edge::new(v[0], v[1], EdgeCurve::Line),
        Edge::new(v[1], v[2], EdgeCurve::Line),
        top,
        Edge::new(v[3], v[0], EdgeCurve::Line),
    ]
    .map(|edge| OrientedEdge::new(topo.add_edge(edge), true));
    let face = face_from_edges(&mut topo, edges.to_vec(), NORMAL, p(10., 0.));
    refused(&mut topo, face, origin(), Z, 2.99, 1.);
    let solid = helical_sweep_in_place(&mut topo, face, origin(), Z, 3.01, 1.).unwrap();
    assert_valid(&topo, solid, "narrow rational span");
}

#[test]
fn offset_plane_retains_the_angular_extent_check_before_one_turn() {
    let mut topo = Topology::new();
    let face = circle_face(&mut topo, Point3::new(10., 2., 0.), NORMAL, 1.5);
    refused(&mut topo, face, origin(), Z, 2., 0.999);
    let solid = helical_sweep_in_place(&mut topo, face, origin(), Z, 4., 1.5).unwrap();
    assert_valid(&topo, solid, "offset plane");
}

#[test]
fn tilted_radial_plane_stays_radial_after_translation() {
    let mut topo = Topology::new();
    let o = Point3::new(1e6, -2e6, 3e6);
    let axis = Vec3::new(1., -2., 2.).normalize().unwrap();
    let radial = axis.cross(X).normalize().unwrap();
    let normal = radial.cross(axis);
    let center = o + radial * 12.;
    let (s, c) = 0.75_f64.sin_cos();
    let edge = make_ellipse_edge_with_ref(
        &mut topo,
        center,
        normal,
        4.,
        0.5,
        radial * c + axis * s,
        1e-7,
    )
    .unwrap();
    let face = face_from_edges(
        &mut topo,
        vec![OrientedEdge::new(edge, true)],
        normal,
        center,
    );
    refused(&mut topo, face, o, axis, 1.35, 1.);
    let solid = helical_sweep_in_place(&mut topo, face, o, axis * 3., 3., 2.).unwrap();
    assert_valid(&topo, solid, "tilted translated ellipse");
}
