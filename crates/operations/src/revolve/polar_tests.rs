//! Circular and rational quadratic meridians spun around their chords.
#![allow(clippy::unwrap_used)]
use super::*;
use crate::{measure, validate};
use remus_math::curves::Circle3D;

fn segment(
    t: &mut Topology,
    origin: Point3,
    x: Vec3,
    z: Vec3,
    offset: f64,
    radius: f64,
    reverse: bool,
) -> FaceId {
    let normal = x.cross(z);
    let circle = Circle3D::with_axes(origin + x * offset, normal, radius, x, z).unwrap();
    let half_angle = (-offset / radius).acos();
    let h = (radius * radius - offset * offset).sqrt();
    let lo = t.add_vertex(Vertex::new(origin - z * h, Tolerance::new().linear));
    let hi = t.add_vertex(Vertex::new(origin + z * h, Tolerance::new().linear));
    let mut arc = Edge::new(lo, hi, EdgeCurve::Circle(circle));
    arc.set_trim(Some((-half_angle, half_angle)));
    let arc = t.add_edge(arc);
    let chord = t.add_edge(Edge::new(hi, lo, EdgeCurve::Line));
    let wire = t.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(arc, !reverse),
                OrientedEdge::new(chord, !reverse),
            ],
            true,
        )
        .unwrap(),
    );
    let normal = if reverse { -normal } else { normal };
    t.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal,
            d: dot_normal_point(normal, origin),
        },
    ))
}

#[test]
fn circular_segments_turned_about_the_chord() {
    let z = Vec3::new(2., -1., 3.).normalize().unwrap();
    let x = Vec3::new(1., 2., 0.).normalize().unwrap();
    for (origin, x, z) in [
        (
            Point3::new(0., 0., 0.),
            Vec3::new(1., 0., 0.),
            Vec3::new(0., 0., 1.),
        ),
        (Point3::new(-4., 7., 1.5), x, z),
    ] {
        for (r, d) in [(5_f64, -3_f64), (5., 3.), (2., -0.4), (2., 0.4)] {
            // Pappus: first moment about the chord equals the segment's
            // area times the signed centre offset plus its moment about
            // the parallel diameter, 2 h³/3. The arc centroid lies h/α
            // from the circle centre.
            let h = (r * r - d * d).sqrt();
            let alpha = h.atan2(-d);
            let section = r * r * alpha + d * h;
            let volume = 2. * PI * (d * section + 2. * h.powi(3) / 3.);
            let area = 4. * PI * r * (alpha * d + h);
            for (axis, reverse) in [(z, false), (-z, false), (z, true), (-z, true)] {
                let mut t = Topology::new();
                let face = segment(&mut t, origin, x, z, d, r, reverse);
                let solid = revolve(&mut t, face, origin, axis, 2. * PI).unwrap();
                let opts = measure::mass_properties_default_options();
                let signed = remus_check::properties::solid_volume(&t, solid, &opts).unwrap();
                assert!(
                    (signed - volume).abs() < 1e-9 * volume,
                    "{signed} vs {volume}"
                );
                let props = measure::mass_properties(&t, solid).unwrap();
                assert!((props.mass - volume).abs() < 1e-9 * volume);
                assert!((props.center - origin).length() < 1e-9 * r);
                let skin = remus_check::properties::solid_area(&t, solid, &opts).unwrap();
                assert!((skin - area).abs() < 1e-9 * area, "{skin} vs {area}");
                assert_eq!(validate::solid_betti_numbers(&t, solid).unwrap(), [1, 0, 0]);
                let report = validate::validate_solid(&t, solid).unwrap();
                assert!(report.issues.is_empty(), "{report:?}");
                let measured = measure::solid_volume(&t, solid, 0.01).unwrap();
                assert!(
                    (measured - volume).abs() < 1e-9 * volume,
                    "{measured} vs {volume}"
                );
                let measured = measure::solid_surface_area(&t, solid, 0.01).unwrap();
                assert!(
                    (measured - area).abs() < 1e-9 * area,
                    "{measured} vs {area}"
                );
            }
        }
    }
}

#[test]
fn quarter_turn_nets_follow_the_source_arc_in_both_directions() {
    let x = Vec3::new(1., 0., 0.);
    let z = Vec3::new(0., 0., 1.);
    let origin = Point3::new(-3., 8., 0.);
    let near_quarter = -5. * (0.5 * (FRAC_PI_2 + 5e-13)).cos();
    for offset in [-4., -1., 2., 4., near_quarter] {
        for axis in [z, -z] {
            let mut t = Topology::new();
            let f = segment(&mut t, origin, x, z, offset, 5., false);
            let s = revolve(&mut t, f, origin, axis, 2. * PI).unwrap();
            let faces = t.shell(t.solid(s).unwrap().outer_shell()).unwrap().faces();
            assert_eq!(faces.len(), 4);
            for (i, &face) in faces.iter().enumerate() {
                let net = match t.face(face).unwrap().surface() {
                    FaceSurface::Nurbs(net) => Some(net),
                    FaceSurface::Plane { .. }
                    | FaceSurface::Cylinder(_)
                    | FaceSurface::Cone(_)
                    | FaceSurface::Sphere(_)
                    | FaceSurface::Torus(_) => None,
                }
                .unwrap();
                let end = (-offset / 5.).acos();
                assert_eq!(net.domain_v(), (-end, end));
                if offset.to_bits() == near_quarter.to_bits() {
                    assert_eq!(net.knots_v().len(), 6);
                }
                for oe in t.wire(t.face(face).unwrap().outer_wire()).unwrap().edges() {
                    assert_eq!(
                        t.edge(oe.edge()).unwrap().strict_domain().unwrap(),
                        net.domain_v()
                    );
                }
                let quarter = f64::from(u32::try_from(i).unwrap()) * PI / 2.;
                for u in [0., 0.5, 1.] {
                    let (sin, cos) = (quarter + u * PI / 2.).sin_cos();
                    let outward = x * cos + axis.cross(x) * sin;
                    for k in 0..=32 {
                        let delta = net.evaluate(u, end * (f64::from(k) / 16. - 1.)) - origin;
                        let radial = delta.dot(outward);
                        let height = delta.dot(axis);
                        assert!(radial >= -1e-12);
                        assert!((delta - outward * radial - axis * height).length() < 1e-12);
                        assert!(((radial - offset).hypot(height) - 5.).abs() < 1e-12);
                    }
                }
            }
        }
    }
}

#[test]
fn a_resolved_axis_offset_does_not_collapse_the_chord() {
    let mut t = Topology::new();
    let origin = Point3::new(0., 0., 0.);
    let x = Vec3::new(1., 0., 0.);
    let z = Vec3::new(0., 0., 1.);
    let profile = segment(&mut t, origin, x, z, -3., 5., false);
    assert!(
        polar::try_segment(&mut t, profile, origin - x * 1e-10, z)
            .unwrap()
            .is_none()
    );
}

#[test]
fn moving_the_axis_origin_along_the_chord_preserves_every_control() {
    let origin = Point3::new(0., 0., 0.);
    let x = Vec3::new(0., 0., 1.);
    // Unequal components also exercise the product roundoff, and
    // rounding of the direction ratios if normalized before the test.
    for dir in [Vec3::new(1., 1., 0.), Vec3::new(1.3, 2.7, 0.)] {
        let far = origin + dir * 2_f64.powi(30);
        let z = dir.normalize().unwrap();
        for d in [-3., 3.] {
            for axis in [dir, -dir] {
                let mut t = Topology::new();
                let profile = segment(&mut t, origin, x, z, d, 5., false);
                let near = revolve(&mut t, profile, origin, axis, 2. * PI).unwrap();
                let shifted = revolve(&mut t, profile, far, axis, 2. * PI).unwrap();
                let faces = |id| t.shell(t.solid(id).unwrap().outer_shell()).unwrap().faces();
                assert_eq!(faces(shifted).len(), 4);
                for (&a, &b) in faces(near).iter().zip(faces(shifted)) {
                    let patch = |f| match t.face(f).unwrap().surface() {
                        FaceSurface::Nurbs(s) => Some(s),
                        FaceSurface::Plane { .. }
                        | FaceSurface::Cylinder(_)
                        | FaceSurface::Cone(_)
                        | FaceSurface::Sphere(_)
                        | FaceSurface::Torus(_) => None,
                    };
                    assert_eq!(patch(a).unwrap(), patch(b).unwrap());
                }
                assert!(supports_analytic_full_revolution(&t, profile, far, axis).unwrap());
                assert!(
                    !supports_analytic_full_revolution(
                        &t,
                        profile,
                        origin - z * 4.,
                        axis + x * 1e-10
                    )
                    .unwrap()
                );
                // A sub-ulp transverse shift of the poles disappears from
                // ordinary subtraction against this far origin.
                let displaced = segment(
                    &mut t,
                    origin + Vec3::new(1e-10, 0., 0.),
                    x,
                    z,
                    d,
                    5.,
                    false,
                );
                assert!(!supports_analytic_full_revolution(&t, displaced, far, axis).unwrap());
                assert!(
                    polar::try_segment(&mut t, displaced, far, axis)
                        .unwrap()
                        .is_none()
                );
            }
        }
    }
}

#[test]
fn thin_translated_segment_keeps_the_complete_quarter_turns() {
    let origin = Point3::new(0., 0., 1e8);
    let x = Vec3::new(1., 0., 0.);
    let z = Vec3::new(0., 0., 1.);
    let mut t = Topology::new();
    let h = 1e-8;
    let profile = segment(&mut t, origin, x, z, h - 5., 5., false);
    let solid = revolve(&mut t, profile, origin, z, 2. * PI).unwrap();
    // Leading term of 4πR²(sin α − α cos α), with relative error O(h/R).
    // The z coordinates themselves are quantized to about 1.5e-8 here.
    let expected = 8. * PI * h * (10. * h).sqrt() / 3.;
    let area = measure::solid_surface_area(&t, solid, 0.01).unwrap();
    assert!(
        (area - expected).abs() < 1e-3 * expected,
        "{area} vs {expected}"
    );
}

const QUARTER: f64 = std::f64::consts::FRAC_1_SQRT_2;

fn conics(
    t: &mut Topology,
    points: [Point3; 5],
    weights: [f64; 5],
    normal: Vec3,
    joined: bool,
    reverse: bool,
) -> FaceId {
    let vertex = |p| Vertex::new(p, Tolerance::new().linear);
    let bottom = t.add_vertex(vertex(points[0]));
    let top = t.add_vertex(vertex(points[4]));
    let chord = t.add_edge(Edge::new(top, bottom, EdgeCurve::Line));
    let mut edges = vec![OrientedEdge::new(chord, !reverse)];
    let mut add =
        |t: &mut Topology, from, to, range: std::ops::RangeInclusive<usize>, descending| {
            let knots = if joined {
                vec![-2., -2., -2., 0., 0., 5., 5., 5.]
            } else {
                vec![-2., -2., -2., 5., 5., 5.]
            };
            let mut cp = points[range.clone()].to_vec();
            let mut w = weights[range].to_vec();
            if descending {
                cp.reverse();
                w.reverse();
            }
            let curve = NurbsCurve::new(2, knots, cp, w).unwrap();
            let mut edge = Edge::new(from, to, EdgeCurve::NurbsCurve(curve));
            edge.set_trim(Some(if descending { (5., -2.) } else { (-2., 5.) }));
            edges.push(OrientedEdge::new(t.add_edge(edge), !reverse));
        };
    if joined {
        add(t, bottom, top, 0..=4, true);
    } else {
        let waist = t.add_vertex(vertex(points[2]));
        add(t, bottom, waist, 0..=2, false);
        add(t, waist, top, 2..=4, true);
    }
    if reverse {
        edges.reverse();
    }
    edges.rotate_left(1);
    let wire = t.add_wire(Wire::new(edges, true).unwrap());
    let normal = if reverse { -normal } else { normal };
    t.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal,
            d: dot_normal_point(normal, points[0]),
        },
    ))
}

#[test]
fn rational_quarters_turn_into_exact_spheroids() {
    let z = Vec3::new(2., -1., 3.).normalize().unwrap();
    let x = Vec3::new(1., 2., 0.).normalize().unwrap();
    for (a, c, joined, reverse) in [
        (2.5, 7., false, false),
        (7., 2.5, false, true),
        (4., 4., false, false),
        (0.003, 0.005, true, true),
        (1200., 725., true, false),
    ] {
        let origin = Point3::new(-4.2 * a, 1.2 * a, 3.7 * a);
        let axis = if joined { z } else { -z * 3. };
        let points = [
            origin - z * c,
            origin - z * c + x * a,
            origin + x * a,
            origin + z * c + x * a,
            origin + z * c,
        ];
        // Vary the endpoint weights by a geometric progression, i.e.
        // reparametrize each conic without changing its image.
        let weights = if joined {
            [1., 2. * QUARTER, 4., 8. * QUARTER, 16.]
        } else {
            [1., QUARTER, 1., QUARTER, 1.]
        };
        let mut t = Topology::new();
        let profile = conics(&mut t, points, weights, x.cross(z), joined, reverse);
        assert!(supports_analytic_full_revolution(&t, profile, origin, axis).unwrap());
        let solid = revolve(&mut t, profile, origin, axis, 2. * PI).unwrap();
        let faces = t
            .shell(t.solid(solid).unwrap().outer_shell())
            .unwrap()
            .faces();
        assert_eq!(faces.len(), 4);
        for &face in faces {
            let FaceSurface::Nurbs(s) = t.face(face).unwrap().surface() else {
                unreachable!("expected a biquadratic polar patch")
            };
            for u in [0., 0.37, 1.] {
                for v in [0., 0.17, 0.5, 0.81, 1.] {
                    let delta = s.evaluate(u, v) - origin;
                    let h = delta.dot(z);
                    let r = (delta - z * h).length();
                    assert!(((r / a).powi(2) + (h / c).powi(2) - 1.).abs() < 1e-13);
                }
            }
        }
        assert_eq!(validate::solid_betti_numbers(&t, solid).unwrap(), [1, 0, 0]);
        let report = validate::validate_solid(&t, solid).unwrap();
        assert!(report.issues.is_empty(), "{report:?}");
        let volume = 4. * PI * a * a * c / 3.;
        let area = if a < c {
            let e = (1. - (a / c).powi(2)).sqrt();
            2. * PI * a * (a + c * e.asin() / e)
        } else if a > c {
            let e = (1. - (c / a).powi(2)).sqrt();
            2. * PI * (a * a + c * c * e.atanh() / e)
        } else {
            4. * PI * a * a
        };
        let opts = measure::mass_properties_default_options();
        let signed = remus_check::properties::solid_volume(&t, solid, &opts).unwrap();
        let props = measure::mass_properties(&t, solid).unwrap();
        for actual in [
            signed,
            props.mass,
            measure::solid_volume(&t, solid, 0.01).unwrap(),
        ] {
            assert!(
                (actual - volume).abs() < 1e-9 * volume,
                "{actual} vs {volume}"
            );
        }
        assert!((props.center - origin).length() < 1e-9 * a);
        let skin = measure::solid_surface_area(&t, solid, 0.01).unwrap();
        assert!((skin - area).abs() < 1e-9 * area, "{skin} vs {area}");
    }
}

fn example_controls() -> [Point3; 5] {
    [
        Point3::new(0., 0., -3.),
        Point3::new(5., 0., -3.),
        Point3::new(5., 0., 0.),
        Point3::new(5., 0., 3.),
        Point3::new(0., 0., 3.),
    ]
}

#[test]
fn non_elliptic_quarters_keep_their_own_weights_and_join() {
    let mut t = Topology::new();
    let origin = Point3::new(0., 0., 0.);
    let z = Vec3::new(0., 0., 1.);
    let mut cp = example_controls();
    cp[2] = cp[2] + z;
    let profile = conics(
        &mut t,
        cp,
        [1., 1., 1., 1.5, 1.],
        Vec3::new(0., -1., 0.),
        false,
        false,
    );
    assert!(supports_analytic_full_revolution(&t, profile, origin, z).unwrap());
    let solid = revolve(&mut t, profile, origin, z, 2. * PI).unwrap();
    let id = t
        .shell(t.solid(solid).unwrap().outer_shell())
        .unwrap()
        .faces()[0];
    let FaceSurface::Nurbs(s) = t.face(id).unwrap().surface() else {
        unreachable!("expected the exact conic")
    };
    // Evaluate the two original rational Bernstein forms at t = 1/2.
    assert!((s.evaluate(0., 0.25) - Point3::new(3.75, 0., -2.)).length() < 1e-14);
    assert!((s.evaluate(0., 0.75) - Point3::new(4., 0., 2.6)).length() < 1e-14);
}

#[test]
fn polar_conics_require_the_whole_one_sided_planar_meridian() {
    let origin = Point3::new(0., 0., 0.);
    let z = Vec3::new(0., 0., 1.);
    let normal = Vec3::new(0., -1., 0.);
    let x = Vec3::new(1., 0., 0.);
    let w = [1., QUARTER, 1., QUARTER, 1.];
    for (index, delta) in [
        (0, x * 1e-10),      // offset pole
        (1, normal * 1e-10), // a control off the profile plane
        (1, -x * 6.),        // crosses the axis
        (2, z * 4.),         // turns back past the upper pole
        (3, x * 1e-10),      // broken tangent at the join
    ] {
        let mut cp = example_controls();
        cp[index] = cp[index] + delta;
        let mut t = Topology::new();
        let profile = conics(&mut t, cp, w, normal, false, false);
        assert!(!supports_analytic_full_revolution(&t, profile, origin, z).unwrap());
        assert!(
            polar::try_segment(&mut t, profile, origin, z)
                .unwrap()
                .is_none()
        );
    }
    let mut t = Topology::new();
    let profile = conics(&mut t, example_controls(), w, normal, false, false);
    assert!(!supports_analytic_full_revolution(&t, profile, origin + x * 1e-10, z).unwrap());
    assert!(!supports_analytic_full_revolution(&t, profile, origin, z + x * 1e-10).unwrap());
    let edge = t
        .wire(t.face(profile).unwrap().outer_wire())
        .unwrap()
        .edges()[0]
        .edge();
    t.edge_mut(edge).unwrap().set_trim(Some((-2., 5. - 1e-10)));
    assert!(!supports_analytic_full_revolution(&t, profile, origin, z).unwrap());
    t.edge_mut(edge).unwrap().set_trim(Some((-2., 5.)));
    let waist = t.edge(edge).unwrap().end();
    t.vertex_mut(waist)
        .unwrap()
        .set_point(example_controls()[2] + x * 1e-10);
    assert!(!supports_analytic_full_revolution(&t, profile, origin, z).unwrap());
}

#[test]
fn unqualified_polar_weights_never_sweep_endpoint_chords() {
    let mut t = Topology::new();
    let origin = Point3::new(0., 0., 0.);
    let z = Vec3::new(0., 0., 1.);
    for joined in [false, true] {
        let profile = conics(
            &mut t,
            example_controls(),
            [1., 3., 1., 1.5, 1.],
            Vec3::new(0., -1., 0.),
            joined,
            false,
        );
        let counts = |t: &Topology| {
            (
                t.num_solids(),
                t.num_faces(),
                t.num_edges(),
                t.num_vertices(),
            )
        };
        let before = counts(&t);
        assert!(!supports_analytic_full_revolution(&t, profile, origin, z).unwrap());
        let result = revolve(&mut t, profile, origin, z, 2. * PI);
        assert!(
            matches!(result, Err(crate::OperationsError::Unsupported { .. })),
            "{result:?}"
        );
        assert_eq!(counts(&t), before);
    }
}

#[test]
fn polar_axis_displacement_is_not_scaled_by_the_waist() {
    for scale in [1_000., 10_000.] {
        let mut t = Topology::new();
        let cp =
            example_controls().map(|p| Point3::new(p.x() * scale, p.y() * scale, p.z() * scale));
        let profile = conics(
            &mut t,
            cp,
            [1., QUARTER, 1., QUARTER, 1.],
            Vec3::new(0., -1., 0.),
            false,
            false,
        );
        let z = Vec3::new(0., 0., 1.);
        let origin = Point3::new(0., 0., 0.);
        assert!(supports_analytic_full_revolution(&t, profile, origin, z).unwrap());
        for delta in [5e-10, 1e-10] {
            let shifted = Point3::new(delta, 0., 0.);
            assert!(
                !supports_analytic_full_revolution(&t, profile, shifted, z).unwrap(),
                "scale {scale}, offset {delta}"
            );
            assert!(revolve(&mut t, profile, shifted, z, 2. * PI).is_err());
        }
    }
}

#[test]
fn polar_eligibility_obeys_the_constructor_axis_check() {
    let mut t = Topology::new();
    let profile = conics(
        &mut t,
        example_controls(),
        [1., QUARTER, 1., QUARTER, 1.],
        Vec3::new(0., -1., 0.),
        false,
        false,
    );
    let origin = Point3::new(0., 0., 0.);
    let z = Vec3::new(0., 0., 1e-4);
    assert!(matches!(
        revolve(&mut t, profile, origin, z, 2. * PI),
        Err(crate::OperationsError::InvalidInput { .. })
    ));
    assert!(!supports_analytic_full_revolution(&t, profile, origin, z).unwrap());
}

#[test]
fn control_polygon_alone_does_not_qualify_a_spline() {
    let mut t = Topology::new();
    let origin = Point3::new(0., 0., 0.);
    let z = Vec3::new(0., 0., 1.);
    let normal = Vec3::new(0., -1., 0.);
    let cp = example_controls();
    let w = [1., QUARTER, 1., QUARTER, 1.];
    let profile = conics(&mut t, cp, w, normal, true, false);
    let wire = t.face(profile).unwrap().outer_wire();
    let edge = t.wire(wire).unwrap().edges()[0].edge();
    let mut edges = t.wire(wire).unwrap().edges().to_vec();
    edges[0] = OrientedEdge::new(edge, false);
    let broken_wire = t.add_wire(Wire::new(edges, true).unwrap());
    let broken = t.add_face(Face::new(
        broken_wire,
        vec![],
        t.face(profile).unwrap().surface().clone(),
    ));
    assert!(!supports_analytic_full_revolution(&t, broken, origin, z).unwrap());
    for knots in [
        vec![-2., -2., -2., 0., 1., 5., 5., 5.], // Two simple knots
        vec![-3., -2., -2., 0., 0., 5., 5., 5.], // Unclamped start
    ] {
        let curve = NurbsCurve::new(2, knots, cp.to_vec(), w.to_vec()).unwrap();
        let e = t.edge_mut(edge).unwrap();
        e.set_curve(EdgeCurve::NurbsCurve(curve));
        e.set_trim(Some((-2., 5.)));
        assert!(!supports_analytic_full_revolution(&t, profile, origin, z).unwrap());
    }
    let profile = conics(
        &mut t,
        cp,
        [1., 1e-12, 1., QUARTER, 1.],
        normal,
        false,
        false,
    );
    assert!(!supports_analytic_full_revolution(&t, profile, origin, z).unwrap());
}

fn turned(t: &mut Topology, o: Point3, x: Vec3, z: Vec3, r: f64, h: f64) -> SolidId {
    let f = conics(
        t,
        [
            o - z * h,
            o - z * h + x * r,
            o + x * r,
            o + z * h + x * r,
            o + z * h,
        ],
        [1., QUARTER, 1., QUARTER, 1.],
        x.cross(z),
        false,
        false,
    );
    revolve(t, f, o, z, 2. * PI).unwrap()
}

#[test]
fn complete_sectors_keep_the_full_longitude_at_both_poles() {
    use remus_check::classify::{
        ClassifyOptions, PointClassification, PreparedSolid, classify_point,
    };
    let mut t = Topology::new();
    let o = Point3::new(-4.93, -1.63, 4.67);
    let z = Vec3::new(0.01548, -0.99559, 0.09254).normalize().unwrap();
    let x = Vec3::new(-0.62618, -0.08181, -0.77537);
    let x = (x - z * x.dot(z)).normalize().unwrap();
    let s = turned(&mut t, o, x, z, 6., 3.);
    let prepared = PreparedSolid::prepare(&t, s).unwrap();
    let opts = ClassifyOptions::default();
    for (p, want) in [
        (
            Point3::new(-3.917, -4.715, 3.847),
            PointClassification::Outside,
        ),
        (
            Point3::new(-4.721, -5.278, 3.958),
            PointClassification::Outside,
        ),
        (o + z * 2.99, PointClassification::Inside),
        (o - z * 2.99, PointClassification::Inside),
    ] {
        if want == PointClassification::Outside {
            assert!((p - o).dot(z) > 3.);
        }
        assert_eq!(prepared.classify_point(p, &opts).unwrap(), want);
        assert_eq!(classify_point(&t, s, p, &opts).unwrap(), want);
    }
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn polar_caps_conserve_material_in_both_orders() {
    use crate::boolean::{
        BooleanOp::{Cut, Fuse, Intersect},
        boolean,
    };
    use remus_math::mat::Mat4;
    let x = Vec3::new(1., 2., 0.).normalize().unwrap();
    let z = Vec3::new(2., -1., 3.).normalize().unwrap();
    let y = z.cross(x);
    for (r, h, q) in [
        (5., 2.5, -0.27),
        (2.5, 5., 0.999_999),
        (3.5, 3.5, 0.),
        (2.5, 5., 0.7),
    ] {
        for (o, x, y, z) in [
            (
                Point3::new(0., 0., 0.),
                Vec3::new(1., 0., 0.),
                Vec3::new(0., 1., 0.),
                Vec3::new(0., 0., 1.),
            ),
            (Point3::new(-7., 3., 8.), x, y, z),
        ] {
            let mut t = Topology::new();
            let a = turned(&mut t, o, x, z, r, h);
            let p = o - x * 8. - y * 8. + z * (q * h);
            let m = Mat4(std::array::from_fn(|i| {
                if i == 3 {
                    [0., 0., 0., 1.]
                } else {
                    [x.0[i], y.0[i], z.0[i], p.0[i]]
                }
            }));
            let b = crate::primitives::make_box(&mut t, 16., 16., 8.).unwrap();
            crate::transform::transform_solid(&mut t, b, &m).unwrap();
            let full = 4. * PI * r * r * h / 3.;
            let cap = PI * r * r * h * (1. - q).powi(2) * (2. + q) / 3.;
            let block = 16. * 16. * 8.;
            for (op, lhs, rhs, expected) in [
                (Intersect, a, b, cap),
                (Intersect, b, a, cap),
                (Cut, a, b, full - cap),
                (Cut, b, a, block - cap),
                (Fuse, a, b, full + block - cap),
            ] {
                let s = boolean(&mut t, op, lhs, rhs).unwrap();
                let report = validate::validate_solid(&t, s).unwrap();
                assert!(report.issues.is_empty(), "{op:?} q={q} {report:?}");
                assert_eq!(validate::solid_betti_numbers(&t, s).unwrap(), [1, 0, 0]);
                let mass = measure::mass_properties(&t, s).unwrap();
                let volume = measure::solid_volume(&t, s, 0.01).unwrap();
                for actual in [mass.mass, volume] {
                    assert!(
                        (actual - expected).abs() < 1e-9 * expected + 1e-12,
                        "{op:?} q={q} {actual} vs {expected}"
                    );
                }
                if op == Intersect {
                    use remus_check::classify::{
                        ClassifyOptions, PointClassification, PreparedSolid,
                    };
                    let prepared = PreparedSolid::prepare(&t, s).unwrap();
                    let options = ClassifyOptions::default();
                    let mid = o + z * (h * (1. + q) * 0.5);
                    assert_eq!(
                        prepared.classify_point(mid, &options).unwrap(),
                        PointClassification::Inside,
                        "q={q} mid"
                    );
                    assert_eq!(
                        prepared.classify_point(o + z * h, &options).unwrap(),
                        PointClassification::OnBoundary,
                        "q={q} pole"
                    );
                    // First moment from integrating z times the disk area.
                    let first = PI * r * r * h * h * (1. - q * q).powi(2) / 4.;
                    assert!(((mass.center - o) * mass.mass - z * first).length() < 1e-8);
                    if r.to_bits() == h.to_bits() {
                        let expected = 2. * PI * r * r * (1. - q) + PI * r * r * (1. - q * q);
                        let area = measure::solid_surface_area(&t, s, 0.01).unwrap();
                        assert!((area - expected).abs() < 1e-8, "{area} vs {expected}");
                    }
                }
            }
        }
    }
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn separating_polar_hulls_distinguish_contacts_from_penetration() {
    use crate::boolean::{
        BooleanOp::{Cut, Fuse, Intersect},
        boolean,
    };
    let mut t = Topology::new();
    let o = Point3::new(2., -4., 7.);
    let x = Vec3::new(1., 2., 0.).normalize().unwrap();
    let z = Vec3::new(2., -1., 3.).normalize().unwrap();
    let a = turned(&mut t, o, x, z, 5., 2.);
    let full = 4. * PI * 25. * 2. / 3.;
    for shift in [z * 4., x * 10.] {
        let b = turned(&mut t, o + shift, x, z, 5., 2.);
        let union = boolean(&mut t, Fuse, a, b).unwrap();
        let report = validate::validate_solid(&t, union).unwrap();
        assert!(report.issues.is_empty(), "{report:?}");
        assert!((measure::mass_properties(&t, union).unwrap().mass - 2. * full).abs() < 1e-8);
        let intersection = boolean(&mut t, Intersect, b, a).unwrap();
        assert!(t.is_empty_solid(intersection));
        let cut = boolean(&mut t, Cut, b, a).unwrap();
        assert!((measure::mass_properties(&t, cut).unwrap().mass - full).abs() < 1e-8);
        let overlapping = turned(&mut t, o + shift * 0.99, x, z, 5., 2.);
        let faces = |s| remus_topology::explorer::solid_faces(&t, s).unwrap();
        assert!(validate::polar_hull_overlap(&t, &faces(a), &faces(overlapping)).unwrap() > 0.01);
    }
    let (sin, cos) = 0.61_f64.sin_cos();
    let b = turned(&mut t, o, x * cos + z.cross(x) * sin, z, 5., 2.);
    for op in [Fuse, Intersect] {
        let s = boolean(&mut t, op, a, b).unwrap();
        assert_eq!(validate::solid_betti_numbers(&t, s).unwrap(), [1, 0, 0]);
        assert!((measure::mass_properties(&t, s).unwrap().mass - full).abs() < 1e-8);
    }
    assert!(matches!(
        boolean(&mut t, Cut, a, b),
        Err(crate::OperationsError::EmptyResult { .. })
    ));
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn polar_pair_rejects_inconsistent_meridian_uses() {
    use crate::boolean::{BooleanOp::Intersect, boolean};
    let mut t = Topology::new();
    let o = Point3::new(0., 0., 0.);
    let x = Vec3::new(1., 0., 0.);
    let z = Vec3::new(0., 0., 1.);
    let a = turned(&mut t, o, x, z, 5., 2.);
    let b = turned(&mut t, o, x, z, 5., 2.);
    let shell = t.solid(a).unwrap().outer_shell();
    let first = t.shell(shell).unwrap().faces()[0];
    t.reverse_face_boundaries(&[first]).unwrap();
    remus_topology::validation::validate_shell_closed(t.shell(shell).unwrap(), &t).unwrap();
    assert!(
        !remus_check::validate::shell::check_shell_orientation(&t, shell)
            .unwrap()
            .is_empty()
    );
    let before = remus_topology::topology::live_state(&t);
    for (left, right) in [(a, b), (b, a)] {
        assert!(matches!(
            boolean(&mut t, Intersect, left, right),
            Err(crate::OperationsError::InvalidInput { .. })
        ));
        assert_eq!(remus_topology::topology::live_state(&t), before);
    }
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn polar_pair_equatorial_contact_is_independent_of_seam() {
    use crate::boolean::{
        BooleanOp::{Cut, Fuse, Intersect},
        boolean,
    };
    let mut t = Topology::new();
    let o = Point3::new(0., 0., 0.);
    let z = Vec3::new(0., 0., 1.);
    let x = Vec3::new(1., 1., 0.).normalize().unwrap();
    let a = turned(&mut t, o, x, z, 5., 2.);
    let b = turned(&mut t, o + Vec3::new(10., 0., 0.), x, z, 5., 2.);
    let overlap = turned(&mut t, o + Vec3::new(9.99, 0., 0.), x, z, 5., 2.);
    let faces = |s| remus_topology::explorer::solid_faces(&t, s).unwrap();
    assert!(validate::polar_hull_overlap(&t, &faces(a), &faces(overlap)).unwrap() > 0.009);
    assert!(
        validate::polar_hull_overlap(&t, &faces(a), &faces(b))
            .unwrap()
            .abs()
            < 2e-13
    );
    let full = 4. * PI * 25. * 2. / 3.;
    for (left, right) in [(a, b), (b, a)] {
        let union = boolean(&mut t, Fuse, left, right).unwrap();
        assert!(
            validate::validate_solid(&t, union)
                .unwrap()
                .issues
                .is_empty()
        );
        assert!((measure::mass_properties(&t, union).unwrap().mass - 2. * full).abs() < 1e-8);
        let intersection = boolean(&mut t, Intersect, left, right).unwrap();
        assert!(t.is_empty_solid(intersection));
        let cut = boolean(&mut t, Cut, left, right).unwrap();
        assert!((measure::mass_properties(&t, cut).unwrap().mass - full).abs() < 1e-8);
    }
}
