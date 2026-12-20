//! A circular segment spun around its chord, including the major segment
//! whose surface turns back towards each pole.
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
