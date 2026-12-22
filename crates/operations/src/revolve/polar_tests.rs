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

/// The plain route refuses a turn whose sectors disagree about their shared
/// meridian, also against itself. No route that copies the turn and names its
/// sources may hand it back instead.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn polar_turn_with_inconsistent_meridian_uses_is_not_copied() {
    use crate::boolean::{
        BooleanOp::{Fuse, Intersect},
        boolean, boolean_regions, boolean_with_entity_evolution, boolean_with_evolution,
    };
    let mut t = Topology::new();
    let o = Point3::new(0., 0., 0.);
    let (x, z) = (Vec3::new(1., 0., 0.), Vec3::new(0., 0., 1.));
    let sound = turned(&mut t, o, x, z, 5., 2.);
    let a = turned(&mut t, o, x, z, 5., 2.);
    let shell = t.solid(a).unwrap().outer_shell();
    let first = t.shell(shell).unwrap().faces()[0];
    t.reverse_face_boundaries(&[first]).unwrap();
    let refuse = |t: &mut Topology| {
        for op in [Fuse, Intersect] {
            for refusal in [
                boolean(t, op, a, a).unwrap_err(),
                boolean_with_evolution(t, op, a, a).unwrap_err(),
            ] {
                assert!(matches!(
                    refusal,
                    crate::OperationsError::InvalidInput { .. }
                ));
            }
            boolean_with_entity_evolution(t, op, a, a).unwrap_err();
            boolean_regions(t, op, a, a).unwrap_err();
        }
    };
    // The first pass fills the surfaces' lazy caches, which `live_state` prints.
    refuse(&mut t);
    let before = remus_topology::topology::live_state(&t);
    refuse(&mut t);
    assert_eq!(remus_topology::topology::live_state(&t), before);
    for op in [Fuse, Intersect] {
        let (copy, evolution) = boolean_with_evolution(&mut t, op, sound, sound).unwrap();
        assert!(validate::validate_solid(&t, copy).unwrap().is_valid());
        assert_eq!(evolution.modified.len(), 4);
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

/// The part of the spindle `segment(.., d, r, ..)` turned whole that lies
/// above `z = z0` (`0 ≤ z0 < r`, past the poles only for an apple), in
/// closed form: its volume, the area of the spindle's skin above the plane,
/// and the area of the plane's section (a disc below the poles, a ring
/// between the apple's two sheets above them).
fn spindle_above(d: f64, r: f64, z0: f64) -> (f64, f64, f64) {
    let h = (r * r - d * d).sqrt();
    let s = |z: f64| (r * r - z * z).sqrt();
    // π∫(d + s)² dz: discs out to the outer sheet.
    let discs =
        |z: f64| (d * d + r * r) * z - z.powi(3) / 3. + d * (z * s(z) + r * r * (z / r).asin());
    // π∫(d + s)² − (d − s)² dz from `z` to `r`: rings between the sheets.
    let rings = |z: f64| 2. * PI * d * (r * r * (z / r).acos() - z * s(z));
    // 2π∫ρ r dt along the meridian `(d + r cos t, r sin t)`.
    let skin = |t0: f64, t1: f64| 2. * PI * r * (d * (t1 - t0) + r * (t1.sin() - t0.sin()));
    let t0 = (z0 / r).asin();
    if z0 < h {
        let above_poles = if d > 0. { rings(h) } else { 0. };
        (
            PI * (discs(h) - discs(z0)) + above_poles,
            skin(t0, (-d / r).acos()),
            PI * (d + s(z0)).powi(2),
        )
    } else {
        (rings(z0), skin(t0, PI - t0), 4. * PI * d * s(z0))
    }
}

/// A lemon (the inner sheet of a spindle torus) and an apple (its outer
/// sheet) cut by a box square to the axis just past either pole. Every
/// piece that keeps a pole is read along the pole's whole side, by the
/// mass properties and by the volume and area measures alike: the measures
/// once read a lemon's 1.85e-6 cap as the whole lemon (57.297) off an open
/// mesh, and the skins 8.8e-4 (a lemon less its cap) and 2.8e-5 (an
/// apple's ring above its pole) short off inscribed meshes.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn spindle_pieces_keeping_a_pole_conserve_material() {
    use crate::boolean::{
        BooleanOp::{Cut, Fuse, Intersect},
        boolean,
    };
    use remus_math::mat::Mat4;
    let (r, a, h, e) = (5_f64, 3_f64, 4_f64, 1e-2);
    let opts = measure::mass_properties_default_options();
    let tilted = (
        Point3::new(-2.5, 3.8, -2.),
        Vec3::new(0.45, -0.6, -0.65),
        Vec3::new(-0.7, -0.7, 0.16),
    );
    for (o, x, z) in [
        (
            Point3::new(0., 0., 0.),
            Vec3::new(1., 0., 0.),
            Vec3::new(0., 0., 1.),
        ),
        tilted,
    ] {
        let z = z.normalize().unwrap();
        let x = (x - z * x.dot(z)).normalize().unwrap();
        let y = z.cross(x);
        for (d, sign) in [(-a, 1.), (-a, -1.), (a, 1.), (a, -1.)] {
            let mut t = Topology::new();
            let f = segment(&mut t, o, x, z, d, r, false);
            let lemon = d < 0.;
            let body = revolve(&mut t, f, o, z, 2. * PI).unwrap();
            let z0 = if lemon { h - e } else { h + e };
            let (zb, zt) = if sign > 0. { (z0, 9.) } else { (-9., -z0) };
            let p = o - x * 9. - y * 9. + z * zb;
            let m = Mat4(std::array::from_fn(|i| {
                if i == 3 {
                    [0., 0., 0., 1.]
                } else {
                    [x.0[i], y.0[i], z.0[i], p.0[i]]
                }
            }));
            let block = crate::primitives::make_box(&mut t, 18., 18., zt - zb).unwrap();
            crate::transform::transform_solid(&mut t, block, &m).unwrap();
            let alpha = (r * r - d * d).sqrt().atan2(-d);
            let full = 2. * PI * (d * (r * r * alpha + d * h) + 2. * h.powi(3) / 3.);
            let skin = 4. * PI * r * (alpha * d + h);
            let (part, cap, lid) = spindle_above(d, r, z0);
            if lemon {
                // The slices of the test as first written.
                let g = |z: f64| {
                    (r * r + a * a) * z
                        - z.powi(3) / 3.
                        - a * (z * (r * r - z * z).sqrt() + r * r * (z / r).asin())
                };
                assert!((part - PI * (g(h) - g(z0))).abs() < 1e-12);
            }
            assert!((2. * spindle_above(d, r, 0.).0 - full).abs() < 1e-12 * full);
            assert!((2. * spindle_above(d, r, 0.).1 - skin).abs() < 1e-12 * skin);
            let cube = 18. * 18. * (zt - zb);
            let walls = 2. * (18. * 18. + 2. * 18. * (zt - zb));
            let mut cases = vec![
                (Intersect, body, block, part, cap + lid),
                (Cut, body, block, full - part, skin - cap + lid),
                (Cut, block, body, cube - part, walls - lid + cap),
            ];
            if lemon {
                cases.push((
                    Fuse,
                    body,
                    block,
                    full + cube - part,
                    skin - cap + walls - lid,
                ));
            }
            for (op, lhs, rhs, expected, area) in cases {
                let s = boolean(&mut t, op, lhs, rhs).unwrap();
                let report = validate::validate_solid(&t, s).unwrap();
                assert!(report.issues.is_empty(), "{op:?} d={d} {report:?}");
                let mass = measure::mass_properties(&t, s).unwrap().mass;
                let volume = measure::solid_volume(&t, s, 0.01).unwrap();
                for (route, got) in [("mass", mass), ("volume", volume)] {
                    assert!(
                        (got - expected).abs() < 1e-8 * full.max(expected),
                        "{route} {op:?} d={d} sign={sign}: {got} vs {expected}"
                    );
                }
                let measured = measure::solid_surface_area(&t, s, 0.01).unwrap();
                let integrated = remus_check::properties::solid_area(&t, s, &opts).unwrap();
                for (route, got) in [("area", measured), ("check area", integrated)] {
                    assert!(
                        (got - area).abs() < 1e-6 * area,
                        "{route} {op:?} d={d} sign={sign}: {got} vs {area}"
                    );
                }
            }
        }
    }
}

/// Cuts of a lemon and an apple away from their poles, square to the axis
/// (through the lemon, through an apple's ring above its pole), read on the
/// measures' integral route like the cuts past a pole, also once the piece
/// is turned and carried far from the origin. Every curved face of a piece
/// is a trim of the spindle's lunes; a box face is not.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn spindle_cuts_away_from_the_poles_measure_on_their_trims() {
    use crate::boolean::{
        BooleanOp::{Cut, Intersect},
        boolean,
    };
    use remus_math::mat::Mat4;
    let r = 5_f64;
    let far = Mat4::translation(1e5, -2e5, 7e4)
        * crate::transform::rotation_degrees(Vec3::new(1., 2., 2.), 40., Point3::new(0., 0., 0.))
            .unwrap();
    for (k, (o, x, z)) in spindle_frames().into_iter().enumerate() {
        let y = z.cross(x);
        // Below the plane for the second frame: the other pole's side.
        let sign = if k == 0 { 1. } else { -1. };
        for (d, z0) in [(-3_f64, 1.5_f64), (-3., 3.), (3., 4.1), (3., 4.3)] {
            let mut t = Topology::new();
            let f = segment(&mut t, o, x, z, d, r, false);
            let body = revolve(&mut t, f, o, z, 2. * PI).unwrap();
            let (zb, zt) = if sign > 0. { (z0, 9.) } else { (-9., -z0) };
            let p = o - x * 9. - y * 9. + z * zb;
            let m = Mat4(std::array::from_fn(|i| {
                if i == 3 {
                    [0., 0., 0., 1.]
                } else {
                    [x.0[i], y.0[i], z.0[i], p.0[i]]
                }
            }));
            let block = crate::primitives::make_box(&mut t, 18., 18., zt - zb).unwrap();
            crate::transform::transform_solid(&mut t, block, &m).unwrap();
            let (full, skin, _) = spindle_above(d, r, 0.);
            let (full, skin) = (2. * full, 2. * skin);
            let (part, cap, lid) = spindle_above(d, r, z0);
            for (op, expected, area) in [
                (Intersect, part, cap + lid),
                (Cut, full - part, skin - cap + lid),
            ] {
                // The far placement can already fail in the exact Boolean.
                // Still measure every result it produces. Both original
                // frames must build and are also measured after placement.
                let s = match boolean(&mut t, op, body, block) {
                    Err(crate::OperationsError::ExactOnlyUnattainable { .. }) if k == 2 => continue,
                    result => result.unwrap(),
                };
                for id in remus_topology::explorer::solid_faces(&t, s).unwrap() {
                    let face = t.face(id).unwrap();
                    assert_eq!(
                        crate::measure::helpers::polar_lune_face(&t, face),
                        !matches!(face.surface(), FaceSurface::Plane { .. })
                    );
                }
                for placed in [false, true] {
                    if placed {
                        crate::transform::transform_solid(&mut t, s, &far).unwrap();
                    }
                    let volume = measure::solid_volume(&t, s, 0.01).unwrap();
                    let mass = measure::mass_properties(&t, s).unwrap().mass;
                    for got in [volume, mass] {
                        assert!(
                            (got - expected).abs() < 1e-8 * full,
                            "{op:?} d={d} z0={z0} placed={placed}: {got} vs {expected}"
                        );
                    }
                    let measured = measure::solid_surface_area(&t, s, 0.01).unwrap();
                    assert!(
                        (measured - area).abs() < 1e-6 * area,
                        "{op:?} d={d} z0={z0} placed={placed}: {measured} vs {area}"
                    );
                }
            }
            for id in remus_topology::explorer::solid_faces(&t, block).unwrap() {
                assert!(!crate::measure::helpers::polar_lune_face(
                    &t,
                    t.face(id).unwrap()
                ));
            }
        }
    }
}

/// A change to one control point of a net, by row and column.
type NetEdit<'a> = dyn Fn(usize, usize, Point3) -> Point3 + 'a;

/// Each turned lune of a lemon and an apple is a sheet of revolution about
/// its poles' axis, as built and placed far from the origin. A net with the
/// same weights, knots, poles and wire whose columns are no longer circular
/// arcs about that axis (the middle row moved off the arcs' tangents along
/// the axis or out of it, the last row stretched out of the radius or turned
/// past the weights' angle, the whole net stretched across the axis) is not:
/// weights alone certify no arc.
#[test]
fn polar_lune_carriers_are_held_to_arcs_about_the_poles() {
    use remus_math::mat::Mat4;
    let far = Mat4::translation(1e5, -2e5, 7e4)
        * crate::transform::rotation_degrees(Vec3::new(1., 2., 2.), 40., Point3::new(0., 0., 0.))
            .unwrap();
    for (o, x, z) in spindle_frames() {
        for d in [-3_f64, 3.] {
            let mut t = Topology::new();
            let f = segment(&mut t, o, x, z, d, 5., false);
            let body = revolve(&mut t, f, o, z, 2. * PI).unwrap();
            for placed in [false, true] {
                if placed {
                    crate::transform::transform_solid(&mut t, body, &far).unwrap();
                }
                for id in remus_topology::explorer::solid_faces(&t, body).unwrap() {
                    let face = t.face(id).unwrap();
                    assert!(crate::measure::helpers::polar_patch(&t, face));
                    assert!(
                        crate::measure::helpers::polar_lune_face(&t, face),
                        "d={d} placed={placed}"
                    );
                    let FaceSurface::Nurbs(s) = face.surface() else {
                        unreachable!()
                    };
                    let rows = s.control_points();
                    let (a, b) = (rows[0][0], *rows[0].last().unwrap());
                    let axis = (b - a).normalize().unwrap();
                    let m = rows[0].len() / 2;
                    let radial = |p: Point3| (p - a) - axis * (p - a).dot(axis);
                    let out = radial(rows[0][m]).normalize().unwrap();
                    let side = axis.cross(out);
                    let rebuilt = |edit: &NetEdit<'_>| {
                        let net: Vec<Vec<Point3>> = (0..3)
                            .map(|i| (0..rows[i].len()).map(|j| edit(i, j, rows[i][j])).collect())
                            .collect();
                        let surface = remus_math::nurbs::NurbsSurface::new(
                            2,
                            2,
                            s.knots_u().to_vec(),
                            s.knots_v().to_vec(),
                            net,
                            s.weights().to_vec(),
                        )
                        .unwrap();
                        Face::new(face.outer_wire(), vec![], FaceSurface::Nurbs(surface))
                    };
                    let unchanged = rebuilt(&|_, _, p| p);
                    assert!(crate::measure::helpers::polar_lune_face(&t, &unchanged));
                    // The radius at which a column of the last row stands.
                    let rho = |p: Point3| radial(p).length();
                    let edits: [(&str, &NetEdit<'_>); 7] = [
                        ("one arc twisted about the axis", &|_, j, p| {
                            if j != m {
                                return p;
                            }
                            let r = radial(p);
                            let (sin, cos) = 1e-3_f64.sin_cos();
                            p + r * (cos - 1.0) + axis.cross(r) * sin
                        }),
                        ("one arc turns the other way", &|_, j, p| {
                            if j == m {
                                p - side * (2.0 * radial(p).dot(side))
                            } else {
                                p
                            }
                        }),
                        ("middle row along the axis", &|i, j, p| {
                            if i == 1 && j == m { p + axis * 1e-3 } else { p }
                        }),
                        ("middle row out of the axis", &|i, j, p| {
                            if i == 1 && j == m { p + out * 1e-3 } else { p }
                        }),
                        ("last row out of the radius", &|i, j, p| {
                            if i == 2 && j == m {
                                p + radial(p) * (1e-3 / rho(p))
                            } else {
                                p
                            }
                        }),
                        ("last row past the angle", &|i, j, p| {
                            if i == 2 && j == m { p + side * 1e-3 } else { p }
                        }),
                        ("whole net stretched across the axis", &|_, _, p| {
                            p + out * (radial(p).dot(out) * 0.25)
                        }),
                    ];
                    for (what, edit) in edits {
                        assert!(
                            !crate::measure::helpers::polar_lune_face(&t, &rebuilt(edit)),
                            "{what}: d={d} placed={placed}"
                        );
                    }
                }
            }
        }
    }
}

/// The part of the spindle `segment(.., d, r, ..)` turned whole that lies
/// above the plane `z = z0 + x tan θ` (`0 < θ < π/2`) of its frame, by
/// adaptive Simpson quadrature of closed-form slices: its volume (each
/// slice of the disc, or of the apple's ring past its poles, on the side
/// `x < (z − z0) / tan θ`) and the area of its skin there (each parallel's
/// arc on that side).
fn spindle_above_oblique(d: f64, r: f64, z0: f64, theta: f64) -> (f64, f64) {
    fn simpson(
        f: &dyn Fn(f64) -> f64,
        a: f64,
        b: f64,
        fa: f64,
        fm: f64,
        fb: f64,
        depth: u32,
    ) -> f64 {
        let m = 0.5 * (a + b);
        let (lm, rm) = (f(0.5 * (a + m)), f(0.5 * (m + b)));
        let whole = (b - a) / 6. * (fa + 4. * fm + fb);
        let halves = (b - a) / 12. * (fa + 4. * lm + 2. * fm + 4. * rm + fb);
        // Stop at the rounding of the samples (no deeper split helps) or
        // well below the measures' own accuracy.
        let noise = (1e-13 + 64. * f64::EPSILON * (fa.abs() + 4. * fm.abs() + fb.abs())) * (b - a);
        if depth == 0 || (halves - whole).abs() <= noise {
            halves + (halves - whole) / 15.
        } else {
            simpson(f, a, m, fa, lm, fm, depth - 1) + simpson(f, m, b, fm, rm, fb, depth - 1)
        }
    }
    let integrate = |f: &dyn Fn(f64) -> f64, a: f64, b: f64| {
        // Many first cells, so no kink hides between the first samples.
        let n = 512_u32;
        (0..n)
            .map(|k| {
                let at = |k: u32| a + (b - a) * f64::from(k) / f64::from(n);
                let (lo, hi) = (at(k), at(k + 1));
                simpson(f, lo, hi, f(lo), f(0.5 * (lo + hi)), f(hi), 30)
            })
            .sum::<f64>()
    };
    let tan = theta.tan();
    let h = (r * r - d * d).sqrt();
    // Area of the disc of radius `rho` on the side `x < c`.
    let disc = |rho: f64, c: f64| {
        if rho <= 0. || c <= -rho {
            0.
        } else if c >= rho {
            PI * rho * rho
        } else {
            PI * rho * rho - (rho * rho * (c / rho).acos() - c * (rho * rho - c * c).sqrt())
        }
    };
    let top = if d > 0. { r } else { h };
    let volume = integrate(
        &|z: f64| {
            let s = (r * r - z * z).max(0.).sqrt();
            let c = (z - z0) / tan;
            let inner = if d > 0. && z.abs() > h { d - s } else { 0. };
            disc(d + s, c) - disc(inner, c)
        },
        -top,
        top,
    );
    let alpha = (-d / r).acos();
    let skin = integrate(
        &|t: f64| {
            let rho = d + r * t.cos();
            if rho <= 0. {
                return 0.;
            }
            let c = (r * t.sin() - z0) / tan;
            let off = (c / rho).clamp(-1., 1.).acos();
            rho * r * (2. * PI - 2. * off)
        },
        -alpha,
        alpha,
    );
    (volume, skin)
}

/// A lemon and an apple cut square to their axis a hair past a pole (a cap
/// 1e-4 tall below the lemon's, a ring 1e-4 above the apple's) and by
/// planes oblique to it near and through a pole. Every piece the boolean
/// builds is read by `solid_volume`, `mass_properties` and its lune trims'
/// `face_area` against closed-form slices (the oblique ones by adaptive
/// quadrature), and the whole bodies keep their whole-patch readings. The
/// thin lemon cap once read as the whole lemon (57.2976 for 1.875e-12): its
/// face integrals close to only 7.9e-5 of its area and decline, and the
/// whole-solid mesh at its deflection skinned the whole carriers. It reads
/// within 1 % (the pole's linear tolerance is 6e-4 of its slant height).
/// Square cuts in the plain frame must build; the exact booleans refuse
/// every oblique cut today, and the thin lemon cap in the tilted frame, so
/// those are measured once they build.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn spindle_thin_and_oblique_cuts_measure_on_their_trims() {
    use crate::boolean::{
        BooleanOp::{Cut, Intersect},
        boolean,
    };
    use remus_math::mat::Mat4;
    let r = 5_f64;
    // The oblique reference tends to the square closed form as θ → 0.
    for (d, z0) in [(-3_f64, 3.5_f64), (3., 4.5), (3., 2.)] {
        let (v, a) = spindle_above_oblique(d, r, z0, 1e-9);
        let (cv, ca, _) = spindle_above(d, r, z0);
        assert!(
            (v - cv).abs() < 1e-7 * cv && (a - ca).abs() < 1e-7 * ca,
            "{v} {cv} {a} {ca}"
        );
    }
    for (k, (o, x, z)) in spindle_frames().into_iter().enumerate() {
        let y = z.cross(x);
        for d in [-3_f64, 3.] {
            let h = (r * r - d * d).sqrt();
            let (full, skin, _) = spindle_above(d, r, 0.);
            let (full, skin) = (2. * full, 2. * skin);
            // The whole body: its patches' own route, and its lunes' areas.
            {
                let mut t = Topology::new();
                let f = segment(&mut t, o, x, z, d, r, false);
                let body = revolve(&mut t, f, o, z, 2. * PI).unwrap();
                let volume = measure::solid_volume(&t, body, 0.01).unwrap();
                assert!(
                    (volume - full).abs() < 1e-8 * full,
                    "whole d={d}: {volume} vs {full}"
                );
                let area = measure::solid_surface_area(&t, body, 0.01).unwrap();
                assert!(
                    (area - skin).abs() < 1e-8 * skin,
                    "whole d={d}: {area} vs {skin}"
                );
            }
            // (z0, θ, volume and skin above the plane); θ = 0 is square.
            let thin = if d < 0. { h - 1e-4 } else { h + 1e-4 };
            let (v, a, _) = spindle_above(d, r, thin);
            let mut cuts = vec![(thin, 0_f64, v, a)];
            // A lemon's tip is a cone 37° off the plane square to its axis: a
            // shallower plane through its pole only touches it.
            let oblique: &[(f64, f64)] = if d < 0. {
                &[(h - 0.05, 20.), (h, 60.), (h + 0.05, 60.)]
            } else {
                &[(h - 0.05, 20.), (h, 20.), (h, 60.)]
            };
            for &(z0, degrees) in oblique {
                let (v, a) = spindle_above_oblique(d, r, z0, degrees.to_radians());
                cuts.push((z0, degrees.to_radians(), v, a));
            }
            for (z0, theta, part, cap) in cuts {
                let must_build = k == 0 && theta < 1e-12;
                let mut t = Topology::new();
                let f = segment(&mut t, o, x, z, d, r, false);
                let body = revolve(&mut t, f, o, z, 2. * PI).unwrap();
                // The box's own frame: its bottom on the plane through `z0`
                // on the axis, tilted by θ about `y`.
                let ex = x * theta.cos() + z * theta.sin();
                let ez = z * theta.cos() - x * theta.sin();
                let p = o + z * z0 - ex * 15. - y * 15.;
                let m = Mat4(std::array::from_fn(|i| {
                    if i == 3 {
                        [0., 0., 0., 1.]
                    } else {
                        [ex.0[i], y.0[i], ez.0[i], p.0[i]]
                    }
                }));
                let block = crate::primitives::make_box(&mut t, 30., 30., 30.).unwrap();
                crate::transform::transform_solid(&mut t, block, &m).unwrap();
                for (op, expected, lunes) in
                    [(Intersect, part, cap), (Cut, full - part, skin - cap)]
                {
                    let case = format!("{op:?} d={d} z0={z0} θ={theta}");
                    let s = match boolean(&mut t, op, body, block) {
                        Ok(s) => s,
                        Err(e) => {
                            assert!(!must_build, "{case}: {e}");
                            continue;
                        }
                    };
                    let report = validate::validate_solid(&t, s).unwrap();
                    assert!(report.issues.is_empty(), "{case} {report:?}");
                    // The thin lemon cap is read to the pole's tolerance;
                    // everything else to the integrals' own accuracy.
                    let (volume_tol, area_tol) = if expected < 1e-9 {
                        (1e-2, 1e-3)
                    } else {
                        (1e-7, 1e-6)
                    };
                    let volume = measure::solid_volume(&t, s, 0.01).unwrap();
                    let mass = measure::mass_properties(&t, s).unwrap().mass;
                    for (route, got) in [("volume", volume), ("mass", mass)] {
                        assert!(
                            (got - expected).abs() < volume_tol * expected,
                            "{route} {case}: {got} vs {expected}"
                        );
                    }
                    let mut curved = 0.;
                    for id in remus_topology::explorer::solid_faces(&t, s).unwrap() {
                        let face = t.face(id).unwrap();
                        if matches!(face.surface(), FaceSurface::Plane { .. }) {
                            continue;
                        }
                        assert!(crate::measure::helpers::polar_lune_face(&t, face), "{case}");
                        curved += measure::face_area(&t, id, 0.01).unwrap();
                    }
                    assert!(
                        (curved - lunes).abs() < area_tol * lunes,
                        "area {case}: {curved} vs {lunes}"
                    );
                }
            }
        }
    }
}

/// The spindle frames: plain, tilted, and tilted far from the origin.
fn spindle_frames() -> [(Point3, Vec3, Vec3); 3] {
    let tilt = |o: Point3| {
        let z = Vec3::new(0.45, -0.6, -0.65).normalize().unwrap();
        let x = Vec3::new(-0.7, -0.7, 0.16);
        let x = (x - z * x.dot(z)).normalize().unwrap();
        (o, x, z)
    };
    [
        (
            Point3::new(0., 0., 0.),
            Vec3::new(1., 0., 0.),
            Vec3::new(0., 0., 1.),
        ),
        tilt(Point3::new(-2.5, 3.8, -2.)),
        tilt(Point3::new(4e5, -7e5, 3e5)),
    ]
}

/// A quarter turn of the spindle `segment(.., d, r, ..)` turned about `z`
/// through `o`, as built: its carrier and sense, the two meridian uses of its
/// stored wire (each the carrier's own side, from pole to pole) with their
/// longitudes, and its two pole vertices.
struct Lune {
    o: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    d: f64,
    r: f64,
    /// Meridian parameter of the upper pole on the turned circle.
    alpha: f64,
    surface: FaceSurface,
    reversed: bool,
    uses: [OrientedEdge; 2],
    angles: [f64; 2],
    /// The pole (`±1` along `z`) the first use leaves.
    start: f64,
    /// Store the shifted arc opposite to the vertex order, as on a marched conic.
    reverse_moved: bool,
    /// The vertex at the lower and the upper pole.
    poles: [remus_topology::vertex::VertexId; 2],
}

/// Where a notch is cut from one meridian of a [`Lune`]: the patch
/// `[θ, θ ± width] × [lo, hi]` of longitude and meridian parameter, `θ` the
/// longitude of the wire's use `meridian`, turned into the lune.
#[derive(Clone, Copy, Debug)]
struct Notch {
    meridian: usize,
    width: f64,
    lo: f64,
    hi: f64,
}

/// The vertices laid down for a notched lune, by the exact bits of their
/// longitude and meridian parameter.
type Laid = Vec<((u64, u64), remus_topology::vertex::VertexId)>;

/// One arc of a notched lune's outline, from one parameter to another: the
/// lune's own meridian `k`, another meridian at a longitude, or a parallel at
/// a meridian parameter between two longitudes.
#[derive(Clone, Copy)]
enum Run {
    Side(usize, f64, f64),
    Meridian(f64, f64, f64),
    Parallel(f64, f64, f64),
}

// Poles and laid vertices are matched by their exact parameters.
#[allow(clippy::float_cmp)]
impl Lune {
    fn new(t: &mut Topology, o: Point3, x: Vec3, z: Vec3, d: f64, r: f64, quarter: usize) -> Self {
        let y = z.cross(x);
        let f = segment(t, o, x, z, d, r, false);
        let body = revolve(t, f, o, z, 2. * PI).unwrap();
        let face = t
            .shell(t.solid(body).unwrap().outer_shell())
            .unwrap()
            .faces()[quarter];
        let face = t.face(face).unwrap().clone();
        let uses = t.wire(face.outer_wire()).unwrap().edges().to_vec();
        assert_eq!(uses.len(), 2);
        let mut angles = [0.; 2];
        let mut start = 0.;
        let mut poles = [None; 2];
        for (k, used) in uses.iter().enumerate() {
            let edge = t.edge(used.edge()).unwrap();
            assert!(matches!(edge.curve(), EdgeCurve::NurbsCurve(_)));
            let (a, b) = edge.strict_domain().unwrap();
            let p = t.vertex(edge.start()).unwrap().point();
            let q = t.vertex(edge.end()).unwrap().point();
            let m = edge.curve().evaluate_with_endpoints(0.5 * (a + b), p, q) - o;
            angles[k] = m.dot(y).atan2(m.dot(x));
            for v in [edge.start(), edge.end()] {
                let up = (t.vertex(v).unwrap().point() - o).dot(z) > 0.;
                poles[usize::from(up)] = Some(v);
            }
            if k == 0 {
                start = (t.vertex(used.oriented_start(edge)).unwrap().point() - o)
                    .dot(z)
                    .signum();
            }
        }
        // The second meridian lies a quarter turn from the first.
        angles[1] = angles[0] + (angles[1] - angles[0] + PI).rem_euclid(2. * PI) - PI;
        assert!(((angles[1] - angles[0]).abs() - FRAC_PI_2).abs() < 1e-9);
        Self {
            o,
            x,
            y,
            z,
            d,
            r,
            alpha: (-d / r).acos(),
            surface: face.surface().clone(),
            reversed: face.is_reversed(),
            uses: [uses[0], uses[1]],
            angles,
            start,
            reverse_moved: false,
            poles: poles.map(Option::unwrap),
        }
    }

    /// `r [d φ + r sin φ]` from `lo` to `hi`: the area of the band between
    /// those meridian parameters per unit of longitude.
    fn band(&self, lo: f64, hi: f64) -> f64 {
        let f = |phi: f64| self.d * phi + self.r * phi.sin();
        self.r * (f(hi) - f(lo))
    }

    fn point(&self, theta: f64, phi: f64) -> Point3 {
        let e = self.x * theta.cos() + self.y * theta.sin();
        self.o + e * (self.d + self.r * phi.cos()) + self.z * (self.r * phi.sin())
    }

    fn meridian(&self, theta: f64) -> Circle3D {
        let e = self.x * theta.cos() + self.y * theta.sin();
        Circle3D::with_axes(self.o + e * self.d, e.cross(self.z), self.r, e, self.z).unwrap()
    }

    /// The parallel at meridian parameter `phi` (a circle about the axis).
    fn parallel(&self, phi: f64) -> Circle3D {
        let rho = self.d + self.r * phi.cos();
        Circle3D::with_axes(
            self.o + self.z * (self.r * phi.sin()),
            self.z,
            rho,
            self.x,
            self.y,
        )
        .unwrap()
    }

    /// The parameter of meridian use `k`'s own curve at meridian parameter
    /// `phi`, by bisection on the curve's turn about its circle's centre.
    fn side_parameter(&self, t: &Topology, k: usize, phi: f64) -> f64 {
        let edge = t.edge(self.uses[k].edge()).unwrap();
        let EdgeCurve::NurbsCurve(c) = edge.curve() else {
            unreachable!()
        };
        let (a, b) = edge.strict_domain().unwrap();
        let theta = self.angles[k];
        let e = self.x * theta.cos() + self.y * theta.sin();
        let centre = self.o + e * self.d;
        let turn = |s: f64| {
            let p = c.evaluate(s) - centre;
            p.dot(self.z).atan2(p.dot(e))
        };
        let rising = turn(b) > turn(a);
        let (mut lo, mut hi) = (a, b);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if (turn(mid) < phi) == rising {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// The face on the lune's carrier and sense whose outer wire runs the
    /// stored wire's way, with `notch` cut from it (`keep`), or the notch
    /// alone. The lune's own meridians stay its carrier's sides (a whole
    /// one as stored, a notched one in pieces of its own curve); the notch's
    /// other sides are circles, its meridian moved `shift` towards the
    /// lune's middle, stating twice that as its tolerance and its ends'.
    fn face(&self, t: &mut Topology, notch: Option<Notch>, keep: bool, shift: f64) -> FaceId {
        let pole = |sign: f64| sign * self.alpha;
        let ends = [
            (pole(self.start), pole(-self.start)),
            (pole(-self.start), pole(self.start)),
        ];
        let mut uses = Vec::new();
        let mut laid = Vec::new();
        let mut path = Vec::new();
        for (k, &(from, to)) in ends.iter().enumerate() {
            let theta = self.angles[k];
            match notch {
                Some(n) if n.meridian == k => {
                    let turn = (self.angles[1 - k] - theta).signum();
                    let side = n.width.mul_add(turn, theta);
                    let (near, far) = if from < to {
                        (n.lo, n.hi)
                    } else {
                        (n.hi, n.lo)
                    };
                    if keep {
                        path.extend([
                            Run::Side(k, from, near),
                            Run::Parallel(near, theta, side),
                            Run::Meridian(side, near, far),
                            Run::Parallel(far, side, theta),
                            Run::Side(k, far, to),
                        ]);
                    } else {
                        path.extend([
                            Run::Side(k, near, far),
                            Run::Parallel(far, theta, side),
                            Run::Meridian(side, far, near),
                            Run::Parallel(near, side, theta),
                        ]);
                    }
                }
                _ if keep => {
                    // Flush what the notch put down before this use.
                    for run in std::mem::take(&mut path) {
                        self.lay(t, run, &mut uses, &mut laid, shift);
                    }
                    uses.push(self.uses[k]);
                }
                _ => {}
            }
        }
        for run in path {
            self.lay(t, run, &mut uses, &mut laid, shift);
        }
        let wire = t.add_wire(Wire::new(uses, true).unwrap());
        let mut face = Face::new(wire, vec![], self.surface.clone());
        face.set_reversed(self.reversed);
        t.add_face(face)
    }

    /// Lay one run down as an edge used along it, unless it has no length.
    /// Runs meet at the same `(longitude, meridian parameter)`: `laid` holds
    /// the vertex put down at each.
    fn lay(
        &self,
        t: &mut Topology,
        run: Run,
        uses: &mut Vec<OrientedEdge>,
        laid: &mut Laid,
        shift: f64,
    ) {
        let mut vertex = |t: &mut Topology, theta: f64, phi: f64| {
            if phi.abs() == self.alpha {
                return self.poles[usize::from(phi > 0.)];
            }
            let key = (theta.to_bits(), phi.to_bits());
            if let Some(&(_, v)) = laid.iter().find(|(k, _)| *k == key) {
                return v;
            }
            let v = t.add_vertex(Vertex::new(self.point(theta, phi), Tolerance::new().linear));
            laid.push((key, v));
            v
        };
        let (curve, a, b, va, vb) = match run {
            Run::Side(k, a, b) => {
                if a == b {
                    return;
                }
                let edge = t.edge(self.uses[k].edge()).unwrap().clone();
                let (sa, sb) = (self.side_parameter(t, k, a), self.side_parameter(t, k, b));
                let theta = self.angles[k];
                let (va, vb) = (vertex(t, theta, a), vertex(t, theta, b));
                (edge.curve().clone(), sa, sb, va, vb)
            }
            Run::Meridian(theta, a, b) => {
                if a == b {
                    return;
                }
                let (va, vb) = (vertex(t, theta, a), vertex(t, theta, b));
                let mut circle = self.meridian(theta);
                if shift > 0. {
                    // Into the lune, so a sample off the pole reads on
                    // the face beside it, at the lune's middle longitude.
                    let middle = 0.5 * (self.angles[0] + self.angles[1]);
                    let inward = self.x * middle.cos() + self.y * middle.sin();
                    circle = Circle3D::with_axes(
                        circle.center() + inward * shift,
                        circle.normal(),
                        self.r,
                        circle.u_axis(),
                        circle.v_axis(),
                    )
                    .unwrap();
                    for v in [va, vb] {
                        t.vertex_mut(v).unwrap().set_tolerance(2. * shift).unwrap();
                    }
                }
                (EdgeCurve::Circle(circle), a, b, va, vb)
            }
            Run::Parallel(phi, a, b) => {
                // A parallel through a pole has no length.
                if a == b || phi.abs() == self.alpha {
                    return;
                }
                let (va, vb) = (vertex(t, a, phi), vertex(t, b, phi));
                (EdgeCurve::Circle(self.parallel(phi)), a, b, va, vb)
            }
        };
        let (s, e, lo, hi, forward) = if a < b {
            (va, vb, a, b, true)
        } else {
            (vb, va, b, a, false)
        };
        let ends = (t.vertex(s).unwrap().point(), t.vertex(e).unwrap().point());
        for (v, at) in [(ends.0, lo), (ends.1, hi)] {
            let gap = v - curve.evaluate_with_endpoints(at, ends.0, ends.1);
            assert!(
                gap.length() < 1e-9 * (1. + self.o.0[0].abs()) + shift,
                "{gap:?}"
            );
        }
        let moved = shift > 0. && matches!(run, Run::Meridian(..));
        let (s, e, forward) = if moved && self.reverse_moved {
            (e, s, !forward)
        } else {
            (s, e, forward)
        };
        let mut edge = Edge::new(s, e, curve);
        edge.set_trim(Some((lo, hi)));
        if moved {
            edge.set_tolerance(Some(2. * shift)).unwrap();
        }
        uses.push(OrientedEdge::new(t.add_edge(edge), forward));
    }
}

/// Integrate a lune's quarter, the quarter less `notch` and the notch alone:
/// the quarter less the notch has the area of its closed form (`band` per
/// unit of longitude), and the two parts add up to the quarter in every
/// moment. With `shift`, the notch's meridian is moved that far, within the
/// tolerance it states; it moves the area by at most `shift` per unit of
/// its length on each side.
fn check_notched_lune(
    frame: (Point3, Vec3, Vec3),
    d: f64,
    quarter: usize,
    notch: Notch,
    shift: f64,
) {
    use remus_check::properties::face_integrator::{FaceContribution, integrate_face};
    let (o, x, z) = frame;
    let mut t = Topology::new();
    let lune = Lune::new(&mut t, o, x, z, d, 5., quarter);
    let whole = lune.face(&mut t, None, true, 0.);
    let kept = lune.face(&mut t, Some(notch), true, shift);
    let cut = lune.face(&mut t, Some(notch), false, shift);
    let read = |face| integrate_face(&t, face, 8).unwrap();
    let quarter = 0.5 * PI * lune.band(-lune.alpha, lune.alpha);
    let removed = notch.width * lune.band(notch.lo, notch.hi);
    let (whole, kept, cut) = (read(whole), read(kept), read(cut));
    let label = format!("{notch:?} d={d} at {o:?} shift={shift:e}");
    assert!(
        (whole.area.abs() - quarter).abs() < 1e-9 * quarter,
        "{label}: {} vs {quarter}",
        whole.area
    );
    // The trimmed rule's own resolution at order 8 is about 2e-9 here;
    // a corner cut off along a chord, or a lost wedge, is far larger.
    let moved = 2. * shift * lune.r * (notch.hi - notch.lo);
    assert!(
        (kept.area.abs() - (quarter - removed)).abs() < 1e-8 * quarter + moved,
        "{label}: {} vs {}",
        kept.area,
        quarter - removed
    );
    let parts = |c: &FaceContribution| {
        [
            c.area,
            c.volume,
            c.volume_moment_x,
            c.volume_moment_y,
            c.volume_moment_z,
        ]
    };
    // Each moment against the size it is of: area, then a length more for
    // the volume and two for the first moments.
    let size = (o - Point3::new(0., 0., 0.)).length() + lune.r;
    let floors = [quarter, quarter * size, quarter * size * size];
    let floors = [floors[0], floors[1], floors[2], floors[2], floors[2]];
    let sums = parts(&whole).into_iter().zip(parts(&kept)).zip(parts(&cut));
    for (((w, k), c), floor) in sums.zip(floors) {
        assert!(
            (k + c - w).abs() < 1e-8 * floor,
            "{label}: {k} + {c} vs {w}"
        );
    }
}

/// A notch cut from one meridian of a lemon's (and an apple's) quarter turn
/// leaves the other meridian whole from pole to pole, its carrier's own side:
/// laid down as a chord, the outline steps from one pole straight to the
/// other along it. Notches in the middle, a hair clear of a pole, within
/// reach of it, reaching it, and reaching both.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn spindle_quarter_less_a_notch_keeps_its_whole_meridian() {
    for frame in spindle_frames() {
        for d in [-3., 3.] {
            let a = (-d / 5_f64).acos();
            for quarter in [0, 1] {
                for meridian in [0, 1] {
                    for (lo, hi) in [
                        (-0.4, 0.5),
                        (-a + 1e-3, 0.5),
                        (-a + 1e-8, 0.5),
                        (-a, 0.5),
                        (-0.4, a),
                        (-a, a),
                    ] {
                        let notch = Notch {
                            meridian,
                            width: 0.5,
                            lo,
                            hi,
                        };
                        check_notched_lune(frame, d, quarter, notch, 0.);
                    }
                }
            }
        }
    }
}

/// The notch's meridian reaching a pole moved off it by up to `1e-6`,
/// within the tolerance it and the pole's vertex state: its samples still
/// reach the pole there, wherever the part lies, and the outline opens along
/// the pole rather than cutting the corner to a sample read at another `u`.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn spindle_quarter_pole_within_a_stated_tolerance() {
    for frame in spindle_frames() {
        for d in [-3., 3.] {
            let a = (-d / 5_f64).acos();
            for meridian in [0, 1] {
                for (lo, hi) in [(-a, 0.5), (-0.4, a)] {
                    let notch = Notch {
                        meridian,
                        width: 0.5,
                        lo,
                        hi,
                    };
                    for shift in [3e-7, 1e-6] {
                        check_notched_lune(frame, d, 0, notch, shift);
                    }
                }
            }
        }
    }
}

/// What states a loose tolerance at a spindle lune's pole: the pieces of
/// the notched meridian that end on that pole alone, the lune's other
/// (whole) meridian, or the pole's vertex.
#[derive(Clone, Copy, Debug)]
enum Loose {
    Piece(usize),
    Whole,
    Pole(usize),
}

/// A lune of radius `0.1` whose boundary states `1e-2` (a tenth of the
/// radius) where it reaches one pole, by a meridian edge or the pole's
/// vertex, its geometry exact. That reach belongs to the ends that state
/// it: a notch's corners and parallels within `1e-2` of either pole, none
/// of them an end of those edges, are read where they lie. Every face reads
/// bit for bit as it does with no loose tolerance stated, the face less the
/// notch keeps its closed form, and the parts add up to the quarter.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn spindle_pole_reach_stays_with_the_stating_ends() {
    use remus_check::properties::face_integrator::{FaceContribution, integrate_face};
    let (r, loose, delta) = (0.1_f64, 1e-2_f64, 0.05_f64);
    let parts = |c: &FaceContribution| {
        [
            c.area,
            c.volume,
            c.volume_moment_x,
            c.volume_moment_y,
            c.volume_moment_z,
        ]
    };
    for (o, x, z) in spindle_frames().into_iter().take(2) {
        for d in [-0.06, 0.06] {
            let a = (-d / r).acos();
            for meridian in [0, 1] {
                for (lo, hi) in [(-a + delta, 0.), (0., a - delta), (-a + delta, a - delta)] {
                    let notch = Notch {
                        meridian,
                        width: 0.5,
                        lo,
                        hi,
                    };
                    for how in [
                        Loose::Piece(0),
                        Loose::Piece(1),
                        Loose::Whole,
                        Loose::Pole(0),
                        Loose::Pole(1),
                    ] {
                        let label = format!("{how:?} {notch:?} d={d} at {o:?}");
                        let mut t = Topology::new();
                        let lune = Lune::new(&mut t, o, x, z, d, r, 0);
                        let faces = [
                            lune.face(&mut t, None, true, 0.),
                            lune.face(&mut t, Some(notch), true, 0.),
                            lune.face(&mut t, Some(notch), false, 0.),
                        ];
                        let read = |t: &Topology| {
                            faces.map(|face| parts(&integrate_face(t, face, 8).unwrap()))
                        };
                        let control = read(&t);
                        let wire = t.face(faces[1]).unwrap().outer_wire();
                        let other = lune.uses[1 - meridian].edge();
                        let mut stating = Vec::new();
                        match how {
                            Loose::Piece(p) => {
                                for used in t.wire(wire).unwrap().edges() {
                                    let edge = t.edge(used.edge()).unwrap();
                                    let ends = [edge.start(), edge.end()];
                                    if used.edge() != other
                                        && ends.contains(&lune.poles[p])
                                        && !ends.contains(&lune.poles[1 - p])
                                    {
                                        stating.push(used.edge());
                                    }
                                }
                                assert_eq!(stating.len(), 1, "{label}");
                            }
                            Loose::Whole => stating.push(other),
                            Loose::Pole(p) => {
                                t.vertex_mut(lune.poles[p])
                                    .unwrap()
                                    .set_tolerance(loose)
                                    .unwrap();
                            }
                        }
                        for e in stating {
                            t.edge_mut(e).unwrap().set_tolerance(Some(loose)).unwrap();
                        }
                        let [whole, kept, cut] = read(&t);
                        for (got, was) in [whole, kept, cut].iter().zip(&control) {
                            for (g, w) in got.iter().zip(was) {
                                assert_eq!(g.to_bits(), w.to_bits(), "{label}: {got:?} vs {was:?}");
                            }
                        }
                        let quarter = 0.5 * PI * lune.band(-lune.alpha, lune.alpha);
                        let removed = notch.width * lune.band(notch.lo, notch.hi);
                        assert!(
                            (whole[0].abs() - quarter).abs() < 1e-8 * quarter,
                            "{label}: {} vs {quarter}",
                            whole[0]
                        );
                        // The trimmed rule's own resolution beside a pole is
                        // about 4e-8 here; a corner read on the pole moves
                        // the area by 8e-4 of it.
                        assert!(
                            (kept[0].abs() - (quarter - removed)).abs() < 1e-7 * quarter,
                            "{label}: {} vs {}",
                            kept[0],
                            quarter - removed
                        );
                        let size = (o - Point3::new(0., 0., 0.)).length() + r;
                        let floors = [quarter, quarter * size, quarter * size * size];
                        let floors = [floors[0], floors[1], floors[2], floors[2], floors[2]];
                        for (k, floor) in floors.into_iter().enumerate() {
                            let (w, kk, c) = (whole[k], kept[k], cut[k]);
                            assert!(
                                (kk + c - w).abs() < 1e-7 * floor,
                                "{label}: {kk} + {c} vs {w}"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// Reversing vertex storage keeps the same shifted curve and traversal.
/// Compare both orders and check the area against the analytic lune.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn shifted_pole_end_follows_the_arc_in_either_vertex_order() {
    use remus_check::properties::face_integrator::integrate_face;
    for (o, x, z) in spindle_frames().into_iter().take(2) {
        for (r, d, shift) in [(5., -3., 3e-7), (0.1, -0.06, 1e-3), (0.1, 0.06, 1e-3)] {
            let mut t = Topology::new();
            let mut lune = Lune::new(&mut t, o, x, z, d, r, 0);
            let a = lune.alpha;
            for (lo, hi) in [(-a, a - 0.05), (-a + 0.05, a)] {
                for meridian in [0, 1] {
                    let notch = Notch {
                        meridian,
                        width: 0.5,
                        lo,
                        hi,
                    };
                    // The translated arc leaves a gap at the parallel.
                    // Opposite half-open walks sample opposite sides of
                    // that gap. Check exact conservation on the coincident
                    // control and bound each displaced area by its sweep.
                    for shift in [0., shift] {
                        let readings = [false, true].map(|reverse| {
                            lune.reverse_moved = reverse;
                            [true, false].map(|keep| {
                                let face = lune.face(&mut t, Some(notch), keep, shift);
                                let c = integrate_face(&t, face, 8).unwrap();
                                [
                                    c.area,
                                    c.volume,
                                    c.volume_moment_x,
                                    c.volume_moment_y,
                                    c.volume_moment_z,
                                ]
                                .map(f64::to_bits)
                            })
                        });
                        assert_eq!(readings[0], readings[1], "{notch:?}, {shift:e}");
                        let quarter = 0.5 * PI * lune.band(-a, a);
                        let removed = notch.width * lune.band(lo, hi);
                        // Trim projection uses an absolute length tolerance.
                        // Bound the swept strip on both sides of the meridian
                        // in area units, including the projection of each end.
                        let strip = 2. * (shift + Tolerance::new().linear) * r * (hi - lo);
                        let area_error = 1e-8 * quarter + strip;
                        let [kept, cut] = readings[0].map(|c| f64::from_bits(c[0]).abs());
                        assert!(
                            (kept - (quarter - removed)).abs() < area_error,
                            "{notch:?}, {shift:e}: {kept} vs {}",
                            quarter - removed
                        );
                        assert!(
                            (cut - removed).abs() < area_error,
                            "{notch:?}, {shift:e}: {cut} vs {removed}"
                        );
                        assert!(
                            (kept + cut - quarter).abs() < area_error,
                            "{notch:?}, {shift:e}: {kept} + {cut} vs {quarter}"
                        );
                    }
                }
            }
        }
    }
}
