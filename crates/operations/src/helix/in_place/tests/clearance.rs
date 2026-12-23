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

#[test]
fn review_coil_residual_angle_reaches_inside_the_caps_before_one_turn() {
    // M_phi(x, -s*z, z) is back on the profile plane at
    // x = s * (z * (cos(phi)-1) - pitch*turns) / sin(phi).
    let turns = 1. - 1e-13;
    let (sin, cos) = (TAU * turns).sin_cos();
    for (placement, pitch) in [(1e6, 2.), (-1e6, -2.), (3e6, 2.)] {
        let slope = 4e-13 * pitch;
        let z = 2. - pitch * turns / 2.;
        let x = slope * (z * (cos - 1.) - pitch * turns) / sin;
        assert!((2. ..3.).contains(&x));
        assert!((2. ..3.).contains(&(x * cos + slope * z * sin)));
        let mut topo = Topology::new();
        let o = Point3::new(placement, 0., 0.);
        let points =
            [(2., 0.), (3., 0.), (3., 4.), (2., 4.)].map(|(r, h)| o + Vec3::new(r, -slope * h, h));
        let wire = make_polygon_wire(&mut topo, &points, 1e-7).unwrap();
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0., -1., -slope),
                d: 0.,
            },
        ));
        refused(&mut topo, face, o, Z, pitch, turns);
        for (rise, count) in [(pitch, 0.75), (pitch, 1. - 1e-10), (pitch * 3., turns)] {
            helical_sweep_in_place(&mut topo, face, o, Z, rise, count).unwrap();
        }
    }
    // With no residual angle even this small gap is real.
    let mut topo = Topology::new();
    let face = xz_polygon(&mut topo, &[(2., 0.), (3., 0.), (3., 4.), (2., 4.)]);
    helical_sweep_in_place(&mut topo, face, origin(), Z, 2., turns).unwrap();
}

fn quadratic_roof(topo: &mut Topology, count: u32, mid: f64, weights: [f64; 3]) -> FaceId {
    let p = |r, z| Point3::new(r, 0., z);
    let roof = NurbsCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![p(14., 0.5), p(10., mid), p(6., 0.5)],
        weights.to_vec(),
    )
    .unwrap();
    spline_roof(topo, count, roof)
}

fn spline_roof(topo: &mut Topology, count: u32, roof: NurbsCurve) -> FaceId {
    let p = |r, z| Point3::new(r, 0., z);
    let mut vertices: Vec<_> = (0..=count)
        .map(|i| p(6. + 8. * f64::from(i) / f64::from(count), 0.))
        .chain([p(14., 0.5), p(6., 0.5)])
        .map(|pt| topo.add_vertex(Vertex::new(pt, 1e-7)))
        .collect();
    vertices.push(vertices[0]);
    let mut edges = Vec::new();
    for (i, v) in vertices.windows(2).enumerate() {
        let edge = if i == count as usize + 1 {
            let mut e = Edge::new(v[0], v[1], EdgeCurve::NurbsCurve(roof.clone()));
            e.set_trim(Some((0., 1.)));
            e
        } else {
            Edge::new(v[0], v[1], EdgeCurve::Line)
        };
        edges.push(OrientedEdge::new(topo.add_edge(edge), true));
    }
    face_from_edges(topo, edges, NORMAL, p(6., 0.))
}

#[test]
fn review_coil_subdividing_the_floor_keeps_the_same_clearance() {
    for count in [10, 2000] {
        let mut topo = Topology::new();
        let face = quadratic_roof(&mut topo, count, 2., [1.; 3]);
        // The quadratic reaches exactly 1.25 at u=1/2.
        refused(&mut topo, face, origin(), Z, 1.25, 1.);
        refused(&mut topo, face, origin(), Z, -1.24, 1.);
        helical_sweep_in_place(&mut topo, face, origin(), Z, 1.5, 1.).unwrap();
    }
}

fn scaled_roof(scale: f64) {
    for (mid, ratio, height) in [(0.5, 1., 0.5), (2., 2., 1.5)] {
        let mut topo = Topology::new();
        let face = quadratic_roof(&mut topo, 10, mid, [scale, ratio * scale, scale]);
        helical_sweep_in_place(&mut topo, face, origin(), Z, height + 0.1, 1.).unwrap();
        refused(&mut topo, face, origin(), Z, height, 1.);
        refused(&mut topo, face, origin(), Z, height - 0.1, 1.);
    }
}

#[test]
fn review_coil_unit_weights() {
    scaled_roof(1.);
}

#[test]
fn review_coil_small_weights() {
    scaled_roof(1e-110);
}

#[test]
fn review_coil_large_weights() {
    scaled_roof(1e110);
}

#[test]
fn review_coil_unrepresentable_weight_ratio_refuses_atomically() {
    // Both inputs are finite and positive, but the ratio at the
    // endpoint underflows to zero in the local homogeneous chart.
    let mut topo = Topology::new();
    let face = quadratic_roof(&mut topo, 10, 0.5, [1e-220, 1e110, 1.]);
    refused(&mut topo, face, origin(), Z, 1.5, 1.);
    refused(&mut topo, face, origin(), Z, 1.5, 0.25);
}

#[test]
fn review_coil_near_turn_includes_unsnapped_cap_ends() {
    let mut topo = Topology::new();
    let points = [(2., 0.), (3., 0.), (3., 4.), (2., 4.)].map(|(x, z)| Point3::new(x, 0., z));
    let v = points.map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
    // The side snaps both end controls onto the radial plane. The cap
    // keeps their original positions, within the supplied tolerance.
    let offset = Vec3::new(0., -1e-8, 0.);
    let curve = NurbsCurve::new(
        1,
        vec![0., 0., 1., 1.],
        vec![points[2] + offset, points[3] + offset],
        vec![1., 1.],
    )
    .unwrap();
    let mut cap = Edge::new(v[2], v[3], EdgeCurve::NurbsCurve(curve));
    cap.set_trim(Some((0., 1.)));
    let edges = [
        Edge::new(v[0], v[1], EdgeCurve::Line),
        Edge::new(v[1], v[2], EdgeCurve::Line),
        cap,
        Edge::new(v[3], v[0], EdgeCurve::Line),
    ]
    .map(|edge| OrientedEdge::new(topo.add_edge(edge), true));
    let face = face_from_edges(&mut topo, edges.to_vec(), NORMAL, points[0]);
    refused(&mut topo, face, origin(), Z, 2., 1. - 1e-10);
    helical_sweep_in_place(&mut topo, face, origin(), Z, 2., 1. - 1e-6).unwrap();
}

#[test]
fn scaling_review_coil_prunes_floor_segments_before_refinement() {
    use super::super::clearance::{check, radial_chart};
    let margin = Tolerance::new().linear;
    let work = |count| {
        let mut topo = Topology::new();
        let face = quadratic_roof(&mut topo, count, 2., [1.; 3]);
        let outer = read_loop(&topo, topo.face(face).unwrap().outer_wire(), true).unwrap();
        let screw = Screw::new(origin(), Z, 1.5, 1., 70);
        let chart = radial_chart(&outer, &screw, NORMAL, X, margin).unwrap();
        check(&outer, chart, 1.5, 1., margin, 0.).unwrap()
    };
    let small = work(1000);
    let large = work(2000);
    assert!(
        large < 3 * small && large < 400_000,
        "floor segments 1000: {small}, 2000: {large}"
    );
}

/// Compare the actual side boundaries with the two incident rails and
/// both cap rims, including the middle of the first rational screw span.
fn check_roof_incidence(topo: &Topology, solid: SolidId) {
    for id in solid_faces(topo, solid).unwrap() {
        let face = topo.face(id).unwrap();
        let FaceSurface::Nurbs(side) = face.surface() else {
            continue;
        };
        let edges = topo.wire(face.outer_wire()).unwrap().edges();
        let curve = |i: usize| topo.edge(edges[i].edge()).unwrap().curve();
        let EdgeCurve::NurbsCurve(start) = curve(0) else {
            continue;
        };
        let EdgeCurve::NurbsCurve(end) = curve(2) else {
            panic!("missing end roof")
        };
        let (u0, u1) = side.domain_u();
        for (i, u) in [(1, u1), (3, u0)] {
            let EdgeCurve::NurbsCurve(rail) = curve(i) else {
                panic!("missing rail")
            };
            for knot in side.knots_v().windows(2) {
                for v in [knot[0], knot[0].midpoint(knot[1]), knot[1]] {
                    let gap = (side.evaluate(u, v) - rail.evaluate(v)).length();
                    assert!(gap < 1e-7, "rail {i} gap {gap} at v={v}");
                }
            }
        }
        for j in 0..=32 {
            let u = f64::from(j) / 32.;
            for (v, rim) in [(0., start), (1., end)] {
                let gap = (side.evaluate(u, v) - rim.evaluate(u)).length();
                assert!(gap < 1e-7, "rim gap {gap} at {u}, {v}");
            }
        }
        return;
    }
    panic!("missing roof");
}

#[test]
fn recheck_coil_side_and_rails_share_the_screw_weights() {
    for scale in [f64::from_bits(1), 1e-110, 1., 1e110] {
        for middle in [1., 2.] {
            for turns in [1., 0.25] {
                let mut topo = Topology::new();
                let face = quadratic_roof(&mut topo, 1, 0.5, [scale, scale * middle, scale]);
                let solid =
                    helical_sweep_in_place(&mut topo, face, origin(), Z, 1.5, turns).unwrap();
                check_roof_incidence(&topo, solid);
            }
        }
    }
}

#[test]
fn recheck_coil_rounded_end_plane_does_not_cut_the_start_cap() {
    for sign in [1., -1.] {
        let y = sign * 1e6;
        let o = Point3::new(-2.5, y, 0.);
        let pts = [(0., 0.), (0.5, 0.), (0.5, 4.), (-0.5, 4.), (-0.5, 0.)]
            .map(|(x, z)| Point3::new(x, y, z));
        let mut topo = Topology::new();
        let wire = make_polygon_wire(&mut topo, &pts, 1e-7).unwrap();
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: NORMAL,
                d: -y,
            },
        ));
        let turns = 1. - 1e-13;
        let screw = Screw::new(o, Z, 2. * sign, turns, 70);
        let n = screw.end_vector(NORMAL);
        let witness = Point3::new(0., y, 2. + sign);
        assert!(
            pts.iter()
                .all(|&p| screw.end_point(p).y().to_bits() == y.to_bits())
        );
        assert_eq!(
            crate::dot_normal_point(n, witness).to_bits(),
            crate::dot_normal_point(n, screw.end_point(pts[0])).to_bits()
        );
        refused(&mut topo, face, o, Z, 2. * sign, turns);
        for (pitch, count) in [(2., 1. - 1e-9), (5., turns), (2., 0.25)] {
            helical_sweep_in_place(&mut topo, face, o, Z, pitch * sign, count).unwrap();
        }
    }
}

fn flat_roof(degree: usize, spans: u32) -> NurbsCurve {
    let mut knots = vec![0.; degree + 1];
    knots.extend((1..spans).map(|i| f64::from(i) / f64::from(spans)));
    knots.extend(vec![1.; degree + 1]);
    let last = spans + u32::try_from(degree).unwrap() - 1;
    let controls = (0..=last)
        .map(|i| Point3::new(14. - 8. * f64::from(i) / f64::from(last), 0., 0.5))
        .collect();
    let mut weights = vec![1.; last as usize + 1];
    if degree == 4 {
        weights[2] = 1e-300;
    }
    NurbsCurve::new(degree, knots, controls, weights).unwrap()
}

fn partial_roof(degree: usize, spans: u32) {
    let roof = flat_roof(degree, spans);
    let mut topo = Topology::new();
    let face = spline_roof(&mut topo, 1, roof);
    let solid = helical_sweep_in_place(&mut topo, face, origin(), Z, 2., 0.25).unwrap();
    check_roof_incidence(&topo, solid);
    refused(&mut topo, face, origin(), Z, 0.4, 1.);
}

#[test]
fn recheck_coil_clear_quarter_turn_with_small_interior_weight() {
    partial_roof(4, 1);
}

#[test]
fn recheck_coil_clear_quarter_turn_with_many_high_degree_spans() {
    partial_roof(32, 112);
}

#[test]
fn round3_coil_normal_screw_products_with_subnormal_weight_ratio() {
    for end in [1e7, 1e8] {
        for y in [-1., 0.] {
            let mut topo = Topology::new();
            let face = quadratic_roof(&mut topo, 1, 0.5, [end, 1e-300, end]);
            let o = Point3::new(0., y, 0.);
            let solid = helical_sweep_in_place(&mut topo, face, o, Z, 2., 0.25)
                .unwrap_or_else(|e| panic!("end {end}, axis y {y}: {e}"));
            check_roof_incidence(&topo, solid);
        }
    }
}

#[test]
fn round3_coil_radial_translation_preserves_axial_gap() {
    for x in [0., 1e12, -1e12] {
        for height in [2., 2.001, 1.999] {
            let mut topo = Topology::new();
            let face = xz_polygon(
                &mut topo,
                &[
                    (x + 6., 0.),
                    (x + 14., 0.),
                    (x + 14., height),
                    (x + 6., height),
                ],
            );
            let o = Point3::new(x, 0., 0.);
            for pitch in [2., -2.] {
                if height < 2. {
                    helical_sweep_in_place(&mut topo, face, o, Z, pitch, 1.)
                        .unwrap_or_else(|e| panic!("x {x}, pitch {pitch}: {e}"));
                } else {
                    refused(&mut topo, face, o, Z, pitch, 1.);
                }
            }
        }
    }
}

#[test]
fn round3_coil_partial_sweep_control_dimensions() {
    // Only build the 112-span control. Extrapolate the side net alone
    // arithmetically, without allocating the million-span input or output.
    let mut topo = Topology::new();
    let face = spline_roof(&mut topo, 1, flat_roof(32, 112));
    let solid = helical_sweep_in_place(&mut topo, face, origin(), Z, 2., 0.99).unwrap();
    let roof = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find_map(|id| match topo.face(id).unwrap().surface() {
            FaceSurface::Nurbs(s) if s.control_points().len() == 144 => Some(s),
            _ => None,
        })
        .unwrap();
    let rows = roof.control_points()[0].len();
    assert_eq!(rows, 141);
    assert!(roof.control_points().iter().all(|row| row.len() == rows));
    assert!(roof.weights().iter().all(|row| row.len() == rows));
    let bytes = 1_000_032_u64 * u64::try_from(rows).unwrap() * 32;
    assert_eq!(bytes, 4_512_144_384);
    assert!(bytes > u64::from(u32::MAX));
}

#[test]
fn round3_coil_construction_arithmetic_is_checked_before_allocation() {
    let limit = MAX_SWEEP_CONTROLS;
    let check = |width, segments| check_construction(std::iter::once(width), segments, limit);
    assert!(check(1_000_032, 70).is_err());
    assert!(check(usize::MAX, 1).is_err());
    assert!(check(2, usize::MAX).is_err());
    // With three rows and two rims each piece costs 5w + 3. Five
    // pieces total 4,000,000 controls, two wider ones total 4,000,001.
    let exact = [2, 2, 2, 2, 799_989];
    let over = [2, 799_997];
    check_construction(exact.into_iter(), 1, limit).unwrap();
    assert!(check_construction(over.into_iter(), 1, limit).is_err());
    check_construction(over.into_iter(), 1, limit + 1).unwrap();
}

#[test]
fn round3_coil_partial_budget_includes_hole_and_both_caps() {
    let mut topo = Topology::new();
    let face = holed_profile(&mut topo);
    // Four lines and a four-arc circular hole, five rails, 18 spans.
    let cost = (8 + 9 + 5) * 37 + 2 * (8 + 9);
    let run = |t: &mut Topology, limit| {
        remus_topology::transaction::run_transacted(t, |t| {
            helical_sweep_in_place_impl(t, face, origin(), Z, 4., 0.25, limit)
        })
    };
    let snapshot = |t: &Topology| {
        remus_io::snapshot::write_snapshot(
            t,
            "construction",
            &[],
            remus_io::ImportLimits::default(),
        )
        .unwrap()
    };
    let before = snapshot(&topo);
    let error = run(&mut topo, cost - 1).unwrap_err();
    assert!(error.to_string().contains("construction"), "{error}");
    assert_eq!(snapshot(&topo), before);
    let solid = run(&mut topo, cost).unwrap();
    assert_eq!(solid_faces(&topo, solid).unwrap().len(), 7);
}
