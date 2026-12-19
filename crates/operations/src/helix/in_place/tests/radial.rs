use super::*;

const X: Vec3 = Vec3::new(1., 0., 0.);
const Y: Vec3 = Vec3::new(0., 1., 0.);
const EPS: f64 = 1e-7;

fn rectangle(t: &mut Topology, r: f64) -> FaceId {
    xz_polygon(t, &[(r, 0.), (r + 1., 0.), (r + 1., 1.), (r, 1.)])
}

fn snapshot(t: &Topology) -> Vec<u8> {
    remus_io::snapshot::write_snapshot(t, "radial", &[], remus_io::ImportLimits::default()).unwrap()
}

/// Unwind by the measured angle, independently of the rational motion
/// parameter. Probe both leading-order extrema on every span, including
/// the boundary rows shared with the vertex rails.
fn rectangle_error(t: &Topology, solid: SolidId, pitch: f64, turns: f64) -> f64 {
    let mut sides = 0;
    let mut worst = 0_f64;
    let fraction = (1. - 1. / 3_f64.sqrt()) / 2.;
    for face in solid_faces(t, solid).unwrap() {
        let FaceSurface::Nurbs(s) = t.face(face).unwrap().surface() else {
            continue;
        };
        sides += 1;
        for u in [0., 0.5, 1.] {
            let start = s.evaluate(u, 0.);
            for span in s.knots_v().windows(2).filter(|k| k[0] < k[1]) {
                for f in [fraction, 1. - fraction] {
                    let v = (span[1] - span[0]).mul_add(f, span[0]);
                    let q = s.evaluate(u, v);
                    let angle = q.y().atan2(q.x()) / TAU;
                    let winding = (turns * v - angle).round();
                    let dz = pitch.mul_add(angle + winding, start.z()) - q.z();
                    let dr = q.x().hypot(q.y()) - start.x();
                    worst = worst.max(dz.hypot(dr));
                }
            }
        }
    }
    assert_eq!(sides, 4);
    worst
}

#[test]
fn absolute_rise_in_every_span_and_default_unchanged() {
    let mut t = Topology::new();
    let face = rectangle(&mut t, 5.);
    let old = helical_sweep_in_place(&mut t, face, origin(), Z, 5., 2.).unwrap();
    let old_error = rectangle_error(&t, old, 5., 2.);
    assert!((4e-6..5e-6).contains(&old_error));
    for (pitch, turns, accuracy) in [(5., 2., EPS), (-5., 1.25, 1e-8), (125., 0.375, EPS)] {
        let solid = radial_screw(&mut t, face, origin(), Z, X, pitch, turns, accuracy).unwrap();
        assert_valid(&t, solid, "radial rectangle");
        let worst = rectangle_error(&t, solid, pitch, turns);
        assert!(worst <= accuracy, "pitch {pitch} error {worst}");
        assert!(rel(volume(&t, solid), 5.5 * TAU * turns) < 1e-9);
    }
}

#[test]
fn direction_magnitude_does_not_change_the_sweep() {
    let sweep = |axis, radial| {
        let mut t = Topology::new();
        let face = rectangle(&mut t, 5.);
        let solid = radial_screw(&mut t, face, origin(), axis, radial, 5., 0.5, EPS).unwrap();
        assert_valid(&t, solid, "rescaled directions");
        snapshot(&t)
    };
    let reference = sweep(Z, X);
    for magnitude in [1e-8, f64::from_bits(1), f64::MAX] {
        assert_eq!(sweep(Z * magnitude, X), reference);
        assert_eq!(sweep(Z, X * magnitude), reference);
    }
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn round_screw_area_is_independent_of_mesh_deflection() {
    // In cylindrical coordinates the ideal wall has radius R + r cos(t)
    // and height r sin(t) + h φ, where h is the rise per radian. Its area
    // element is r hypot(R + r cos(t), h sin(t)) dt dφ. Integrate over the
    // circle by periodic trapezoids, independently of the NURBS chart.
    for (radius, wire, pitch, turns) in [(3.5, 0.75, 3., 1.25), (1.75, 1., -6., 0.375)] {
        let reference = |n: u32| {
            let step = TAU / f64::from(n);
            let sum: f64 = (0..n)
                .map(|i| {
                    let (sin, cos) = (f64::from(i) * step).sin_cos();
                    (radius + wire * cos).hypot(pitch / TAU * sin)
                })
                .sum();
            TAU * wire * wire + TAU * turns * wire * step * sum
        };
        let expected = reference(256);
        assert!(rel(reference(128), expected) < 1e-13);
        let mut t = Topology::new();
        let profile = circle_face(&mut t, Point3::new(radius, 0., 1.), -Y, wire);
        let solid = radial_screw(&mut t, profile, origin(), Z, X, pitch, turns, EPS).unwrap();
        assert_valid(&t, solid, "round screw");
        let area = |d| crate::measure::solid_area_with_ruled_walls(&t, solid, d).unwrap();
        let measured = area(0.05);
        assert!(rel(measured, expected) < 1e-9, "{measured} vs {expected}");
        assert_eq!(measured.to_bits(), area(1e-5).to_bits());
    }
}

#[test]
fn tilted_frame_and_both_rise_directions() {
    let mut t = Topology::new();
    let o = Point3::new(20., -8., 4.);
    let axis = Vec3::new(0., 0.6, 0.8);
    let tangent = axis.cross(X);
    let points = [o + X * 5., o + X * 6., o + X * 6. + axis, o + X * 5. + axis];
    let wire = make_polygon_wire(&mut t, &points, EPS).unwrap();
    let face = t.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal: tangent,
            d: crate::dot_normal_point(tangent, o),
        },
    ));
    for pitch in [-2.5, 2.5] {
        let solid = radial_screw(&mut t, face, o, axis * 3., X * 2., pitch, 1.25, EPS).unwrap();
        assert_valid(&t, solid, "tilted screw");
        assert_eq!(census(&t, solid), (2, 4, 0));
        for id in solid_faces(&t, solid).unwrap() {
            let FaceSurface::Nurbs(s) = t.face(id).unwrap().surface() else {
                continue;
            };
            let d = s.evaluate(0.5, 0.) - o;
            let end = o + tangent * d.dot(X) + axis * pitch.mul_add(1.25, d.dot(axis));
            assert!((s.evaluate(0.5, 1.) - end).length() < 1e-12);
        }
        assert!(rel(volume(&t, solid), 5.5 * TAU * 1.25) < 1e-9);
    }
}

#[test]
fn partial_turn_still_needs_positive_radius_and_full_height() {
    let mut t = Topology::new();
    for r in [-6., -0.5, 0., EPS] {
        let profile = rectangle(&mut t, r);
        assert!(radial_screw(&mut t, profile, origin(), Z, X, 3., 0.25, EPS).is_err());
    }
    let face = rectangle(&mut t, 5.);
    for pitch in [1., -1.] {
        let solid = radial_screw(&mut t, face, origin(), Z, X, pitch, 0.25, EPS).unwrap();
        assert_valid(&t, solid, "equal pitch, separated caps");
        let before = snapshot(&t);
        for (p, turns) in [
            (pitch * 0.5, 0.25),
            (pitch * 1_f64.next_down(), 0.25),
            (pitch, 1.),
            (pitch, 2.),
        ] {
            assert!(radial_screw(&mut t, face, origin(), Z, X, p, turns, EPS).is_err());
            assert_eq!(snapshot(&t), before);
        }
    }
    // 1 + 2^-55 rounds down to one.
    let low = -2_f64.powi(-55);
    let face = xz_polygon(&mut t, &[(5., low), (6., low), (6., 1.), (5., 1.)]);
    assert!(radial_screw(&mut t, face, origin(), Z, X, 1., 0.25, EPS).is_err());
}

#[test]
fn isolated_tip_traces_one_axial_rail() {
    let mut t = Topology::new();
    let mut triangle = [(0., 0.), (2., -0.5), (2., 0.5)];
    for pitch in [PI, -PI] {
        for turns in [0.25, 1.25] {
            let profile = xz_polygon(&mut t, &triangle);
            let solid = radial_screw(&mut t, profile, origin(), Z, X, pitch, turns, EPS).unwrap();
            assert_valid(&t, solid, "isolated axial tip");
            // The triangle has area 1 and radial centroid 4/3.
            assert!(rel(volume(&t, solid), (4. / 3.) * TAU * turns) < 1e-8);
            triangle.rotate_left(1);
        }
        triangle.reverse();
    }
    let profile = xz_polygon(&mut t, &triangle);
    assert!(radial_screw(&mut t, profile, origin(), Z, X, 1., 1.25, EPS).is_err());
}

#[test]
fn unresolved_construction_accuracy_is_a_numerical_failure() {
    let mut t = Topology::new();
    let profile = rectangle(&mut t, 1_000_005.);
    let o = Point3::new(1_000_000., 0., 0.);
    let before = snapshot(&t);
    assert!(matches!(
        radial_screw(&mut t, profile, o, Z, X, PI, 2., EPS),
        Err(OperationsError::Math(
            remus_math::MathError::ConvergenceFailure { .. }
        ))
    ));
    assert_eq!(snapshot(&t), before);
}

#[test]
fn circular_extrema_between_samples_and_snapped_seam() {
    use remus_topology::builder::make_circle_edge_with_ref;
    let mut t = Topology::new();
    let hole = holed_profile(&mut t);
    let solid = radial_screw(&mut t, hole, origin(), Z, X, -4., 1.25, EPS).unwrap();
    assert_valid(&t, solid, "circular hole");
    assert_eq!(census(&t, solid), (2, 5, 0));

    let phase = PI / 32.;
    let seam = X * phase.cos() + Z * phase.sin();
    for (r, pitch) in [(0.9999, 4.), (5., 1.9999), (5., 3.)] {
        let center = Point3::new(r, 0., 0.);
        let edge = make_circle_edge_with_ref(&mut t, center, -Y, 1., seam, EPS).unwrap();
        let face = face_from_edges(&mut t, vec![OrientedEdge::new(edge, true)], -Y, center);
        let result = radial_screw(&mut t, face, origin(), Z, X, pitch, 0.25, EPS);
        if pitch < 2. || r < 1. {
            assert!(result.is_err());
            continue;
        }
        assert_valid(&t, result.unwrap(), "rotated seam");
        let v = t.edge(edge).unwrap().start();
        let p = t.vertex(v).unwrap().point();
        t.vertex_mut(v).unwrap().set_point(p + Z * (3. * EPS));
        let before = snapshot(&t);
        assert!(radial_screw(&mut t, face, origin(), Z, X, pitch, 0.25, EPS).is_err());
        assert_eq!(snapshot(&t), before);
    }
}

#[test]
fn unsupported_frames_scalars_and_scales_leave_a_live_solid_unchanged() {
    let mut t = Topology::new();
    let face = rectangle(&mut t, 5.);
    let solid = radial_screw(&mut t, face, origin(), Z, X, 2., 0.25, EPS).unwrap();
    let before = snapshot(&t);
    let mut refuse = |o, axis, radial, pitch, turns, accuracy| {
        assert!(radial_screw(&mut t, face, o, axis, radial, pitch, turns, accuracy).is_err());
        assert_eq!(snapshot(&t), before);
    };
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        refuse(Point3::new(bad, 0., 0.), Z, X, 2., 1., EPS);
        refuse(origin(), Z * bad, X, 2., 1., EPS);
        refuse(origin(), Z, X * bad, 2., 1., EPS);
        refuse(origin(), Z, X, bad, 1., EPS);
        refuse(origin(), Z, X, 2., bad, EPS);
        refuse(origin(), Z, X, 2., 1., bad);
    }
    for radial in [X * 0., -X, Y, X + Z, Z] {
        refuse(origin(), Z, radial, 2., 1., EPS);
    }
    for bad in [0., -1.] {
        refuse(origin(), Z, X, 2., bad, EPS);
        refuse(origin(), Z, X, 2., 1., bad);
    }
    refuse(origin(), Z * 0., X, 2., 1., EPS);
    refuse(origin() + Y * 0.1, Z, X, 2., 1., EPS);
    refuse(origin() + Z * 1e16, Z, X, 2., 1., EPS);
    refuse(origin(), Z, X, f64::MAX, 2., EPS);
    refuse(origin(), Z, X, 0., 2., EPS);
    refuse(origin(), Z, X, 2., 1e-20, EPS);
    refuse(origin(), Z, X, 2., 1., 1e-17);
    assert_valid(&t, solid, "surviving solid");
}

#[test]
fn span_and_control_caps_precede_construction() {
    let mut t = Topology::new();
    let profile = xz_polygon(
        &mut t,
        &[
            (5., 0.),
            (6., 0.),
            (6.5, 0.25),
            (6.5, 0.75),
            (6., 1.),
            (5., 1.),
            (4.5, 0.75),
            (4.5, 0.25),
        ],
    );
    let before = snapshot(&t);
    for (turns, message) in [(360., "control limit"), (500., "too many spans")] {
        let error = radial_screw(&mut t, profile, origin(), Z, X, 5., turns, EPS).unwrap_err();
        assert!(error.to_string().contains(message), "{error}");
        assert_eq!(snapshot(&t), before);
    }
}

#[test]
fn descending_semicircle_and_unqualified_boundaries() {
    let mut t = Topology::new();
    let center = Point3::new(7., 0., 0.);
    let c = Circle3D::new_with_ref(center, -Y, 1., X).unwrap();
    let a = t.add_vertex(Vertex::new(c.evaluate(PI), EPS));
    let b = t.add_vertex(Vertex::new(c.evaluate(0.), EPS));
    let mut arc = Edge::new(a, b, EdgeCurve::Circle(c));
    arc.set_trim(Some((PI, 0.)));
    let arc = t.add_edge(arc);
    let chord = t.add_edge(Edge::new(b, a, EdgeCurve::Line));
    let face = face_from_edges(
        &mut t,
        vec![OrientedEdge::new(arc, true), OrientedEdge::new(chord, true)],
        Y,
        center,
    );
    let solid = radial_screw(&mut t, face, origin(), Z, X, 2., 0.75, EPS).unwrap();
    assert_valid(&t, solid, "descending arc");
    assert!(rel(volume(&t, solid), 0.5 * PI * TAU * 7. * 0.75) < 1e-5);
    // A partial arc produces a biquadratic wall too, but no closed band.
    let area = crate::measure::solid_area_with_ruled_walls(&t, solid, 0.05).unwrap();
    let mesh = crate::measure::solid_surface_area(&t, solid, 0.05).unwrap();
    assert_eq!(area.to_bits(), mesh.to_bits());
    t.edge_mut(arc).unwrap().set_trim(None);
    assert!(radial_screw(&mut t, face, origin(), Z, X, 2., 0.75, EPS).is_err());

    let ellipse =
        remus_topology::builder::make_ellipse_edge_with_ref(&mut t, center, Y, 1., 0.5, X, EPS)
            .unwrap();
    let face = face_from_edges(&mut t, vec![OrientedEdge::new(ellipse, true)], Y, center);
    assert!(radial_screw(&mut t, face, origin(), Z, X, 2., 0.75, EPS).is_err());
}

#[test]
fn construction_error_rolls_back_rails_and_caps() {
    let mut t = Topology::new();
    let profile = rectangle(&mut t, 5.);
    let solid = radial_screw(&mut t, profile, origin(), Z, X, 5., 0.25, EPS).unwrap();
    let broken = rectangle(&mut t, 8.);
    let wire = t.face(broken).unwrap().outer_wire();
    let edge = t.edge(t.wire(wire).unwrap().edges()[2].edge()).unwrap();
    let end = edge.end();
    let point = t.vertex(edge.start()).unwrap().point();
    // The third edge has no tangent. Construction has added the rails
    // and two side faces by the time the builder asks for it.
    t.vertex_mut(end).unwrap().set_point(point);
    let live = |t: &Topology| {
        (
            t.num_vertices(),
            t.num_edges(),
            t.num_wires(),
            t.num_faces(),
            t.num_shells(),
            t.num_solids(),
        )
    };
    let before = live(&t);
    assert!(radial_screw(&mut t, broken, origin(), Z, X, 5., 0.25, EPS).is_err());
    assert_eq!(live(&t), before);
    assert_valid(&t, solid, "surviving solid");
}
