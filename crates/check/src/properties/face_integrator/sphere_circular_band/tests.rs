//! Closed-form oracles for a hemisphere less a circular hole that touches
//! the hemisphere's rim from inside, as a hole or spliced into the outer
//! wire at a vertex the two circles share.
#![allow(clippy::unwrap_used)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_topology::edge::Edge;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::*;
use crate::properties::face_integrator::{integrate_face_area, integrate_face_fixed_about};

thread_local! {
    /// Patches sampled along their boundary on this thread.
    static SAMPLED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Called where [`circular_patch`] samples a boundary to find its middle.
pub(super) fn count_sampled_patch() {
    SAMPLED.set(SAMPLED.get() + 1);
}

fn direction(m: Mat4, v: Vec3) -> Vec3 {
    Vec3::new(
        m.0[0][0] * v.x() + m.0[0][1] * v.y() + m.0[0][2] * v.z(),
        m.0[1][0] * v.x() + m.0[1][1] * v.y() + m.0[1][2] * v.z(),
        m.0[2][0] * v.x() + m.0[2][1] * v.y() + m.0[2][2] * v.z(),
    )
}

/// A complete circle of the sphere, cut into `count` arcs, run
/// counter-clockwise about `normal`.
fn ring(topo: &mut Topology, circle: &Circle3D, count: usize) -> WireId {
    #[allow(clippy::cast_precision_loss)]
    let at = |i: usize| TAU * i as f64 / count as f64;
    let vertices: Vec<_> = (0..count)
        .map(|i| topo.add_vertex(Vertex::new(circle.evaluate(at(i)), 1e-7)))
        .collect();
    let edges = (0..count)
        .map(|i| {
            let mut edge = Edge::new(
                vertices[i],
                vertices[(i + 1) % count],
                EdgeCurve::Circle(circle.clone()),
            );
            edge.set_trim(Some((at(i), at(i + 1))));
            OrientedEdge::new(topo.add_edge(edge), true)
        })
        .collect();
    topo.add_wire(Wire::new(edges, true).unwrap())
}

/// The northern hemisphere of a sphere of `radius`, its equator in `count`
/// arcs, less the cap of angular radius 45° about an axis `tilt` from the
/// pole at `azimuth`. At `tilt` 45° the hole's rim runs through the pole and
/// touches the equator. Returns the face, the sphere centre, the hole's
/// axis and the placement.
fn holed_hemisphere(
    radius: f64,
    tilt: f64,
    azimuth: f64,
    count: usize,
    m: Mat4,
) -> (Topology, FaceId, Point3, Vec3) {
    let mut topo = Topology::new();
    let centre = m.mul_point(Point3::new(0.0, 0.0, 0.0));
    let (x, y, z) = (
        direction(m, Vec3::new(1.0, 0.0, 0.0)),
        direction(m, Vec3::new(0.0, 1.0, 0.0)),
        direction(m, Vec3::new(0.0, 0.0, 1.0)),
    );
    let equator = Circle3D::with_axes(centre, z, radius, x, y).unwrap();
    let outer = ring(&mut topo, &equator, count);
    let axis = z * tilt.cos() + (x * azimuth.cos() + y * azimuth.sin()) * tilt.sin();
    let u = z.cross(axis).normalize().unwrap();
    let v = axis.cross(u);
    // Run clockwise about the hole's own outward axis.
    let rim = Circle3D::with_axes(
        centre + axis * (radius * FRAC_PI_4.cos()),
        -axis,
        radius * FRAC_PI_4.sin(),
        v,
        u,
    )
    .unwrap();
    let hole = ring(&mut topo, &rim, 1);
    let sphere = SphericalSurface::with_axis(centre, radius, z).unwrap();
    let face = topo.add_face(Face::new(outer, vec![hole], FaceSurface::Sphere(sphere)));
    (topo, face, centre, axis)
}

/// A northern hemisphere less the cap about an axis `tilt` from the pole
/// at `azimuth` that touches the equator (angular radius 90° less `tilt`),
/// its circle one closed edge spliced into the outer wire at the equator
/// vertex it touches, after `at` of the equator's `count` arcs.
fn spliced_hemisphere(
    radius: f64,
    tilt: f64,
    azimuth: f64,
    count: usize,
    at: usize,
    m: Mat4,
) -> (Topology, FaceId, Point3, Vec3) {
    let mut topo = Topology::new();
    let centre = m.mul_point(Point3::new(0.0, 0.0, 0.0));
    let (x, y, z) = (
        direction(m, Vec3::new(1.0, 0.0, 0.0)),
        direction(m, Vec3::new(0.0, 1.0, 0.0)),
        direction(m, Vec3::new(0.0, 0.0, 1.0)),
    );
    // Equator vertex `at` lies at `azimuth`.
    #[allow(clippy::cast_precision_loss)]
    let start = azimuth - TAU * at as f64 / count as f64;
    let d = x * start.cos() + y * start.sin();
    let equator = Circle3D::with_axes(centre, z, radius, d, z.cross(d)).unwrap();
    let outer = ring(&mut topo, &equator, count);
    let mut edges = topo.wire(outer).unwrap().edges().to_vec();
    let touch = topo.edge(edges[at % count].edge()).unwrap().start();
    let d = x * azimuth.cos() + y * azimuth.sin();
    let axis = z * tilt.cos() + d * tilt.sin();
    let u = z.cross(axis).normalize().unwrap();
    let v = axis.cross(u);
    // Clockwise about the hole's outward axis, from the touching vertex.
    let rim = Circle3D::with_axes(
        centre + axis * (radius * tilt.sin()),
        -axis,
        radius * tilt.cos(),
        -v,
        -u,
    )
    .unwrap();
    let mut edge = Edge::new(touch, touch, EdgeCurve::Circle(rim));
    edge.set_trim(Some((0.0, TAU)));
    edges.insert(at, OrientedEdge::new(topo.add_edge(edge), true));
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let sphere = SphericalSurface::with_axis(centre, radius, z).unwrap();
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Sphere(sphere)));
    (topo, face, centre, axis)
}

fn rule(reference: Point3) -> IntegrationRule<'static> {
    IntegrationRule {
        order: 8,
        adaptive: None,
        knots: None,
        reference,
        moments: MomentRequest::Full,
        ruled_guard: false,
        flux: None,
        cone_apex: None,
        boundary: None,
    }
}

fn placements(radius: f64) -> [Mat4; 2] {
    [
        Mat4::identity(),
        Mat4::translation(1e3 * radius, -7e2 * radius, 3e2 * radius)
            * Mat4::rotation_x(0.37)
            * Mat4::rotation_z(0.23),
    ]
}

/// Area, volume and centroid moment about `reference` against the closed
/// form of the hemisphere about `pole` less the cap of angular radius
/// `cap` about `axis`.
fn assert_cap_difference(
    topo: &Topology,
    face_id: FaceId,
    radius: f64,
    centre: Point3,
    (pole, axis, cap): (Vec3, Vec3, f64),
    reference: Point3,
    label: &str,
) {
    let r2 = radius * radius;
    let area = TAU * r2 * cap.cos();
    let flux = pole * (PI * r2) - axis * (PI * r2 * cap.sin().powi(2));
    let volume = (radius * area + (centre - reference).dot(flux)) / 3.0;
    let reading = integrate_face_fixed_about(topo, face_id, 8, reference).unwrap();
    assert!(
        (reading.area - area).abs() < 1e-12 * r2,
        "{label}: {} vs {area}",
        reading.area
    );
    assert!(
        (reading.volume - volume).abs() < 1e-11 * r2 * radius,
        "{label}: {} vs {volume}",
        reading.volume
    );
    // The centroid moment ∫ p dA = area·c + R·flux.
    let moment = Vec3::new(reading.centroid_x, reading.centroid_y, reading.centroid_z);
    let expected = (centre - reference) * area + flux * radius;
    assert!(
        (moment - expected).length() < 1e-11 * r2 * radius,
        "{label}: {moment:?} vs {expected:?}"
    );
}

#[test]
fn a_hole_touching_the_rim_from_inside_is_read_on_its_circles() {
    for radius in [1e-3, 1.0, 10.0] {
        for m in placements(radius) {
            for (tilt, azimuth, count) in [
                (FRAC_PI_4, 0.3, 2),
                (FRAC_PI_4, 2.0, 16),
                // One closed edge each: the band rule declines the tangency.
                (FRAC_PI_4, 1.2, 1),
                // Clear of the rim: already read exactly before, a single
                // edge each by the band rule.
                (0.6, 4.1, 16),
                (0.6, 4.1, 1),
            ] {
                let (mut topo, face_id, centre, axis) =
                    holed_hemisphere(radius, tilt, azimuth, count, m);
                let label = format!("{radius} {tilt} {azimuth} {count}");
                let face = topo.face(face_id).unwrap();
                let FaceSurface::Sphere(sphere) = face.surface() else {
                    unreachable!()
                };
                let reference = centre + Vec3::new(0.4, -0.7, 0.2) * radius;
                let touching = (tilt - FRAC_PI_4).abs() < 1e-12;
                assert_eq!(
                    circular_patch(&topo, face, sphere, rule(reference), 1.0, false).is_some(),
                    touching || count > 1,
                    "{label}"
                );
                if count == 1 {
                    assert_eq!(
                        Band::read(&topo, face, sphere).unwrap().is_some(),
                        !touching,
                        "{label}"
                    );
                }
                let z = direction(m, Vec3::new(0.0, 0.0, 1.0));
                assert_cap_difference(
                    &topo,
                    face_id,
                    radius,
                    centre,
                    (z, axis, FRAC_PI_4),
                    reference,
                    &label,
                );
                // A reversed face reads the same patch with its volume terms
                // negated.
                let forward = integrate_face_fixed_about(&topo, face_id, 8, reference).unwrap();
                topo.face_mut(face_id).unwrap().set_reversed(true);
                let reversed = integrate_face_fixed_about(&topo, face_id, 8, reference).unwrap();
                assert_eq!(reversed.area.to_bits(), forward.area.to_bits(), "{label}");
                assert_eq!(
                    reversed.volume.to_bits(),
                    (-forward.volume).to_bits(),
                    "{label}"
                );
            }
        }
    }
}

#[test]
fn a_hole_crossing_the_rim_is_not_read_as_a_cap_difference() {
    for radius in [1e-3, 1.0, 10.0] {
        for m in placements(radius) {
            for past in [1e-9, 1e-6, 1e-3] {
                let (topo, face_id, centre, _) =
                    holed_hemisphere(radius, FRAC_PI_4 + past, 0.3, 16, m);
                let face = topo.face(face_id).unwrap();
                let FaceSurface::Sphere(sphere) = face.surface() else {
                    unreachable!()
                };
                assert!(
                    circular_patch(&topo, face, sphere, rule(centre), 1.0, false).is_none(),
                    "{radius} {past}"
                );
            }
        }
    }
}

#[test]
fn a_hole_spliced_into_the_rim_at_a_shared_vertex_is_read_on_its_circles() {
    for radius in [1e-3, 1.0, 10.0] {
        for m in placements(radius) {
            // 45° runs the circle through the pole as well.
            for (tilt, azimuth, count, at) in [
                (FRAC_PI_4, 0.3, 16, 0),
                (FRAC_PI_4, 2.0, 16, 7),
                (FRAC_PI_4, 4.1, 2, 1),
                (FRAC_PI_4, 5.0, 3, 3),
                (0.3, 1.1, 16, 5),
                (1.2, 3.3, 4, 2),
            ] {
                let (topo, face_id, centre, axis) =
                    spliced_hemisphere(radius, tilt, azimuth, count, at, m);
                let face = topo.face(face_id).unwrap();
                let FaceSurface::Sphere(sphere) = face.surface() else {
                    unreachable!()
                };
                let reference = centre + Vec3::new(0.4, -0.7, 0.2) * radius;
                let label = format!("{radius} {tilt} {azimuth} {count} {at}");
                assert!(
                    circular_patch(&topo, face, sphere, rule(reference), 1.0, false).is_some(),
                    "{label}"
                );
                let z = direction(m, Vec3::new(0.0, 0.0, 1.0));
                assert_cap_difference(
                    &topo,
                    face_id,
                    radius,
                    centre,
                    (z, axis, FRAC_PI_2 - tilt),
                    reference,
                    &label,
                );
            }
        }
    }
}

// The two great semicircles bound y >= 0, z >= 0. Their intersection
// is a quarter sphere. Place the hole at a known angle from each side.
fn holed_quarter(
    radius: f64,
    m: Mat4,
    angle: f64,
    tilt: f64,
    count: usize,
    reverse_rim: bool,
) -> (Topology, FaceId, Point3, Vec3) {
    let centre = m.mul_point(Point3::new(0., 0., 0.));
    let x = direction(m, Vec3::new(1., 0., 0.));
    let y = direction(m, Vec3::new(0., 1., 0.));
    let z = direction(m, Vec3::new(0., 0., 1.));
    let mut t = Topology::new();
    let a = t.add_vertex(Vertex::new(centre + x * radius, 1e-7));
    let b = t.add_vertex(Vertex::new(centre - x * radius, 1e-7));
    let edges = [(a, b, z, x, y), (b, a, y, -x, z)]
        .into_iter()
        .map(|(start, end, axis, u, v)| {
            let circle = Circle3D::with_axes(centre, axis, radius, u, v).unwrap();
            let mut e = Edge::new(start, end, EdgeCurve::Circle(circle));
            e.set_trim(Some((0., PI)));
            OrientedEdge::new(t.add_edge(e), true)
        })
        .collect();
    let outer = t.add_wire(Wire::new(edges, true).unwrap());
    let pole = y * tilt.cos() + z * tilt.sin();
    let axis = if reverse_rim { pole } else { -pole };
    let rim = Circle3D::with_axes(
        centre + pole * (radius * angle.cos()),
        axis,
        radius * angle.sin(),
        x,
        axis.cross(x),
    )
    .unwrap();
    let hole = ring(&mut t, &rim, count);
    let sphere = SphericalSurface::with_axis(centre, radius, z).unwrap();
    let id = t.add_face(Face::new(outer, vec![hole], FaceSurface::Sphere(sphere)));
    (t, id, centre, pole)
}

#[test]
fn circular_hole_inside_two_semicircles_contributes_area_flux_and_moments() {
    for radius in [0.001, 1., 10.] {
        for m in placements(radius) {
            for count in [1, 3] {
                let angle = 0.4;
                let (mut t, id, centre, pole) = holed_quarter(radius, m, angle, 0.6, count, false);
                let r2 = radius * radius;
                let area = PI * r2 - TAU * r2 * (1. - angle.cos());
                // The two planar cut faces each contribute half a disk.
                let flux = direction(m, Vec3::new(0., 1., 1.)) * (PI * r2 / 2.)
                    - pole * (PI * r2 * angle.sin().powi(2));
                let reference = centre + Vec3::new(0.4, -0.7, 0.2) * radius;
                let expected = (centre - reference) * area + flux * radius;
                let volume = (radius * area + (centre - reference).dot(flux)) / 3.;
                let face = t.face(id).unwrap();
                let FaceSurface::Sphere(sphere) = face.surface() else {
                    unreachable!()
                };
                assert!(has_holed_lens(&t, face, sphere));
                let surface = circular_patch(&t, face, sphere, rule(reference), 1., true).unwrap();
                let reading = integrate_face_fixed_about(&t, id, 8, reference).unwrap();
                assert!((surface.area - area).abs() < 1e-11 * r2);
                assert!((reading.area - area).abs() < 1e-11 * r2);
                assert!((reading.volume - volume).abs() < 1e-11 * r2 * radius);
                let moment = Vec3::new(reading.centroid_x, reading.centroid_y, reading.centroid_z);
                assert!((moment - expected).length() < 1e-11 * r2 * radius);
                t.face_mut(id).unwrap().set_reversed(true);
                let reverse = integrate_face_fixed_about(&t, id, 8, reference).unwrap();
                assert_eq!(reading.area.to_bits(), reverse.area.to_bits());
                assert_eq!((-reading.volume).to_bits(), reverse.volume.to_bits());
            }
        }
    }
}

#[test]
fn a_hole_must_clear_both_sides_and_turn_clockwise_about_its_pole() {
    for (angle, tilt, reverse) in [
        (0.4, 0.39, false),
        (0.4, FRAC_PI_2 - 0.39, false),
        (0.4, 0.4, false),
        (0.4, FRAC_PI_2 - 0.4, false),
        (0.4, -0.6, false),
        (0.4, 0.6, true),
    ] {
        let (t, id, centre, _) = holed_quarter(1., Mat4::identity(), angle, tilt, 2, reverse);
        let face = t.face(id).unwrap();
        let FaceSurface::Sphere(sphere) = face.surface() else {
            unreachable!()
        };
        assert!(!has_holed_lens(&t, face, sphere));
        assert!(circular_patch(&t, face, sphere, rule(centre), 1., false).is_none());
    }
}

#[test]
fn a_small_cap_just_clear_of_either_side_keeps_its_area() {
    for angle in [0.0001_f64, 0.4] {
        let gap = 1e-8;
        for tilt in [angle + gap, FRAC_PI_2 - angle - gap] {
            let (t, id, centre, _) = holed_quarter(1., Mat4::identity(), angle, tilt, 3, false);
            let area = PI - TAU * angle.sin().powi(2) / (1. + angle.cos());
            let face = t.face(id).unwrap();
            let FaceSurface::Sphere(sphere) = face.surface() else {
                unreachable!()
            };
            assert!(has_holed_lens(&t, face, sphere));
            let read = integrate_face_fixed_about(&t, id, 8, centre).unwrap();
            assert!((read.area - area).abs() < 1e-13);
            assert!((read.volume - area / 3.).abs() < 1e-13);
        }
    }
}

/// A quarter of a cap cut out by two meridians. Start halfway round
/// the small circle so the first and last edges form one side together.
fn quarter_cap(radius: f64, m: Mat4, h: f64, extra: f64) -> (Topology, FaceId) {
    let c = m.mul_point(Point3::new(0., 0., 0.));
    let x = direction(m, Vec3::new(1., 0., 0.));
    let y = direction(m, Vec3::new(0., 1., 0.));
    let z = direction(m, Vec3::new(0., 0., 1.));
    let rho = (radius * radius - h * h).sqrt();
    let arc = (h / radius).acos();
    let rim = Circle3D::new_with_ref(c + z * h, z, rho, x).unwrap();
    let side = Circle3D::new_with_ref(c, x, radius, (y * rho + z * h) * radius.recip()).unwrap();
    let end = Circle3D::new_with_ref(c, y, radius, z).unwrap();
    let spans = [
        (rim.clone(), FRAC_PI_4, FRAC_PI_2),
        (side, 0., arc + extra),
        (end, 0., arc),
        (rim, 0., FRAC_PI_4),
    ];
    patch(c, radius, z, spans)
}

fn patch<const N: usize>(
    c: Point3,
    radius: f64,
    z: Vec3,
    spans: [(Circle3D, f64, f64); N],
) -> (Topology, FaceId) {
    let mut t = Topology::new();
    let ids = spans
        .each_ref()
        .map(|(circle, a, _)| t.add_vertex(Vertex::new(circle.evaluate(*a), 1e-7)));
    let edges = spans
        .into_iter()
        .enumerate()
        .map(|(i, (curve, a, b))| {
            let mut e = Edge::new(ids[i], ids[(i + 1) % ids.len()], EdgeCurve::Circle(curve));
            e.set_trim(Some((a, b)));
            OrientedEdge::new(t.add_edge(e), true)
        })
        .collect();
    let outer = t.add_wire(Wire::new(edges, true).unwrap());
    let sphere = SphericalSurface::with_axis(c, radius, z).unwrap();
    let id = t.add_face(Face::new(outer, vec![], FaceSurface::Sphere(sphere)));
    (t, id)
}

#[test]
fn a_three_arc_corner_has_the_area_and_moments_of_a_quarter_cap() {
    for radius in [0.001, 1., 10.] {
        for m in placements(radius) {
            for h in [0.6 * radius, 0., -0.6 * radius] {
                let (mut t, id) = quarter_cap(radius, m, h, 0.);
                let face = t.face(id).unwrap();
                let FaceSurface::Sphere(sphere) = face.surface() else {
                    unreachable!()
                };
                let c = sphere.center();
                let reference = c + Vec3::new(-0.2, 0.5, 0.7) * radius;
                let r2 = radius * radius;
                let rho2 = r2 - h * h;
                let area = FRAC_PI_2 * radius * (radius - h);
                // By the divergence theorem the flux cancels that of
                // a quarter disk and two half circular segments.
                let segment = 0.5 * (r2 * (h / radius).acos() - h * rho2.sqrt());
                let flux = direction(m, Vec3::new(segment, segment, FRAC_PI_4 * rho2));
                let volume = (radius * area + (c - reference).dot(flux)) / 3.;
                let moment = (c - reference) * area + flux * radius;
                let patch = circular_patch(&t, face, sphere, rule(reference), 1., true).unwrap();
                let reading = integrate_face_fixed_about(&t, id, 8, reference).unwrap();
                let got = Vec3::new(reading.centroid_x, reading.centroid_y, reading.centroid_z);
                assert!((patch.area - area).abs() < 1e-11 * r2);
                assert!((reading.area - area).abs() < 1e-11 * r2);
                assert!((reading.volume - volume).abs() < 1e-11 * r2 * radius);
                assert!((got - moment).length() < 1e-11 * r2 * radius);
                t.face_mut(id).unwrap().set_reversed(true);
                let reverse = integrate_face_fixed_about(&t, id, 8, reference).unwrap();
                assert_eq!(reading.area.to_bits(), reverse.area.to_bits());
                assert_eq!((-reading.volume).to_bits(), reverse.volume.to_bits());
            }
        }
    }
}

#[test]
fn an_extra_winding_does_not_bound_a_spherical_triangle() {
    let (t, id) = quarter_cap(1., Mat4::identity(), 0.6, TAU);
    let face = t.face(id).unwrap();
    let FaceSurface::Sphere(sphere) = face.surface() else {
        unreachable!()
    };
    assert!(circular_domain(&t, face, sphere).is_none());
}

// A spherical strip in the first quadrant. Both the top and bottom
// edges are small circles, traversed in opposite senses about z.
#[test]
fn a_corner_divided_by_a_seam_can_have_four_sides() {
    for radius in [0.001, 1., 10.] {
        for m in placements(radius) {
            let c = m.mul_point(Point3::new(0., 0., 0.));
            let x = direction(m, Vec3::new(1., 0., 0.));
            let y = direction(m, Vec3::new(0., 1., 0.));
            let z = direction(m, Vec3::new(0., 0., 1.));
            let h = radius * 0.6;
            let rho = radius * 0.8;
            let step = 2. * (h / radius).asin();
            let arc = |axis, start| Circle3D::new_with_ref(c, axis, radius, start).unwrap();
            let south = Circle3D::new_with_ref(c - z * h, z, rho, x).unwrap();
            let north = Circle3D::new_with_ref(c + z * h, -z, rho, y).unwrap();
            let (mut t, id) = patch(
                c,
                radius,
                z,
                [
                    (south.clone(), FRAC_PI_4, FRAC_PI_2),
                    (arc(x, y * 0.8 - z * 0.6), 0., step),
                    (north, 0., FRAC_PI_2),
                    (arc(y, x * 0.8 + z * 0.6), 0., step),
                    (south, 0., FRAC_PI_4),
                ],
            );
            let face = t.face(id).unwrap();
            let FaceSurface::Sphere(sphere) = face.surface() else {
                unreachable!()
            };
            let reference = c + Vec3::new(0.5, -0.1, 0.25) * radius;
            // The planar side walls each occupy half a disk strip.
            let flux = (x + y) * (h * rho + radius * radius * step / 2.);
            let area = PI * h * radius;
            let volume = (radius * area + (c - reference).dot(flux)) / 3.;
            let moment = (c - reference) * area + flux * radius;
            let direct = circular_patch(&t, face, sphere, rule(reference), 1., false).unwrap();
            let r = integrate_face_fixed_about(&t, id, 8, reference).unwrap();
            let got = Vec3::new(r.centroid_x, r.centroid_y, r.centroid_z);
            assert!((direct.area - area).abs() < 1e-11 * radius.powi(2));
            assert!((r.volume - volume).abs() < 1e-11 * radius.powi(3));
            assert!((got - moment).length() < 1e-11 * radius.powi(3));
            t.face_mut(id).unwrap().set_reversed(true);
            let reverse = integrate_face_fixed_about(&t, id, 8, reference).unwrap();
            assert_eq!(r.area.to_bits(), reverse.area.to_bits());
            assert_eq!((-r.volume).to_bits(), reverse.volume.to_bits());
        }
    }
}

#[test]
fn opposite_sides_can_cross_twice_despite_four_left_turns() {
    // The cut x+y+z <= 1.25 contains both ends of the equator
    // quadrant, but excludes its midpoint where x+y = sqrt(2).
    let x = Vec3::new(1., 0., 0.);
    let y = Vec3::new(0., 1., 0.);
    let z = Vec3::new(0., 0., 1.);
    let n = (-(x + y + z)).normalize().unwrap();
    let h = (1.25 - (2_f64 - 1.25 * 1.25).sqrt()) * 0.5;
    let a = y * (1.25 - h) + z * h;
    let b = x * (1.25 - h) + z * h;
    let arc = |axis: Vec3, p: Vec3, q: Vec3| {
        let height = axis.dot(p);
        let radial = (p - axis * height).length();
        let start = (p - axis * height).normalize().unwrap();
        let sweep = axis.cross(start).dot(q).atan2(start.dot(q)).rem_euclid(TAU);
        Arc {
            axis,
            height,
            radial,
            start,
            sweep,
        }
    };
    let sides = [arc(z, x, y), arc(x, y, a), arc(n, a, b), arc(y, b, x)];
    for (i, side) in sides.iter().enumerate() {
        let next = &sides[(i + 1) % 4];
        let p = next.point(0.);
        assert!(side.axis.cross(p).cross(next.axis.cross(p)).dot(p) > 0.);
        for j in [2, 3] {
            let cap = &sides[(i + j) % 4];
            assert!(cap.axis.dot(p) > cap.height);
        }
    }
    assert!(corner_area(&sides, 32. * f64::EPSILON).is_none());
}

/// Each arc of a corner blend is stated by its own faces, so where those come
/// out of larger bodies it misses the sphere by more than the corner's own
/// placement rounds. The closed form is off by no more than the misfit.
#[test]
fn a_corner_whose_arcs_miss_the_sphere_is_read_to_its_misfit() {
    let mut read = 0;
    for radius in [0.001_f64, 1., 10.] {
        for misfit in [1e-13, 1e-12, 1e-11, 6e-11] {
            let (c, h) = (Point3::new(0., 0., 0.), 0.6 * radius);
            let axes = [(1., 0., 0.), (0., 1., 0.), (0., 0., 1.)];
            let [x, y, z] = axes.map(|(a, b, c)| Vec3::new(a, b, c));
            let rho = (radius * radius - h * h).sqrt();
            let arc = (h / radius).acos();
            let off = misfit * radius / 3_f64.sqrt();
            let circle = |centre: Point3, axis, r: f64, start, [dx, dy, dz]: [f64; 3]| {
                let centre = centre + Vec3::new(dx, dy, dz) * off;
                Circle3D::new_with_ref(centre, axis, r, start).unwrap()
            };
            let side = (y * rho + z * h) * radius.recip();
            let spans = [
                (circle(c + z * h, z, rho, x, [1., -1., 1.]), 0., FRAC_PI_2),
                (circle(c, x, radius, side, [-1., 1., 1.]), 0., arc),
                (circle(c, y, radius, z, [1., 1., -1.]), 0., arc),
            ];
            let (t, id) = patch(c, radius, z, spans);
            let face = t.face(id).unwrap();
            let FaceSurface::Sphere(sphere) = face.surface() else {
                unreachable!()
            };
            assert!(rounded_domain(&t, face, sphere, 32. * f64::EPSILON).is_none());
            let reference = Point3::new(-0.2 * radius, 0.5 * radius, 0.7 * radius);
            let r2 = radius * radius;
            let area = FRAC_PI_2 * radius * (radius - h);
            let segment = 0.5 * (r2 * arc - h * rho);
            let flux = Vec3::new(segment, segment, FRAC_PI_4 * rho * rho);
            let volume = (radius * area + (c - reference).dot(flux)) / 3.;
            let got = integrate_face_fixed_about(&t, id, 8, reference).unwrap();
            let slack = 8. * misfit + 1e-13;
            assert!(
                (got.area - area).abs() < slack * r2,
                "radius {radius}, misfit {misfit:e}: area off {:e}",
                (got.area - area) / r2
            );
            assert!((got.volume - volume).abs() < slack * r2 * radius);
            read += 1;
        }
    }
    assert_eq!(read, 12);
}

#[test]
fn a_corner_past_the_misfit_budget_keeps_its_sampled_outline() {
    let (mut t, id) = quarter_cap(1., Mat4::identity(), 0.6, 0.);
    let outer = t.face(id).unwrap().outer_wire();
    let edge = t.wire(outer).unwrap().edges()[1].edge();
    let EdgeCurve::Circle(circle) = t.edge(edge).unwrap().curve().clone() else {
        unreachable!()
    };
    for (misfit, read) in [(5e-11, true), (2e-10, false)] {
        let centre = circle.center() + circle.normal() * misfit;
        let moved =
            Circle3D::new_with_ref(centre, circle.normal(), circle.radius(), circle.u_axis())
                .unwrap();
        let trim = t.edge(edge).unwrap().trim();
        t.edge_mut(edge)
            .unwrap()
            .set_curve(EdgeCurve::Circle(moved));
        t.edge_mut(edge).unwrap().set_trim(trim);
        let face = t.face(id).unwrap();
        let FaceSurface::Sphere(sphere) = face.surface() else {
            unreachable!()
        };
        assert_eq!(circular_domain(&t, face, sphere).is_some(), read);
    }
}

/// The strip of the unit sphere above the equator between two meridians
/// `width` apart, up to a small circle about the pole at height `top`. That
/// circle is stated on a sphere `scaled` times too large, its arc ends `short` radians
/// before the last meridian, and the last meridian runs `past` it.
fn polar_strip(centre: Point3, width: f64, top: f64, misfit: [f64; 3]) -> (Topology, FaceId) {
    let rho = ((1. - top) * (1. + top)).sqrt();
    turned_strip(centre, Mat4::identity(), width, [top, rho], misfit)
}

/// The same strip turned by `m`, its small circle at height `top` and of
/// radius `rho`.
fn turned_strip(
    centre: Point3,
    m: Mat4,
    width: f64,
    [top, rho]: [f64; 2],
    [scaled, short, past]: [f64; 3],
) -> (Topology, FaceId) {
    let [x, y, z] = [(1., 0., 0.), (0., 1., 0.), (0., 0., 1.)]
        .map(|(a, b, c)| direction(m, Vec3::new(a, b, c)));
    let along = x * width.cos() + y * width.sin();
    let up = top.atan2(rho);
    let circle = |c, axis, r, start| Circle3D::new_with_ref(c, axis, r, start).unwrap();
    let spans = [
        (circle(centre, z, 1., x), 0., width),
        (circle(centre, along.cross(z), 1., along), 0., up),
        (
            circle(
                centre + z * (top * (1. + scaled)),
                -z,
                rho * (1. + scaled),
                along,
            ),
            0.,
            width - short,
        ),
        (
            circle(centre, -x.cross(z), 1., x * rho + z * top),
            -past,
            up,
        ),
    ];
    patch(centre, 1., z, spans)
}

/// Around a rim of radius 1e-5 a gap of 5e-11 is an angle of 5e-6, and the
/// closed form read the strip that much too large or too small. It is off by
/// no more than the misfit itself.
#[test]
fn a_gap_on_a_small_rim_costs_no_more_than_its_length() {
    let origin = Point3::new(0., 0., 0.);
    for depth in [1e-10_f64, 1e-8, 1e-4] {
        let top = (1. - depth).sqrt();
        let rho = depth.sqrt();
        for turn in [5e-11 / rho, -5e-11 / rho, 0.] {
            for past in [0., 5e-11] {
                let (t, id) = polar_strip(origin, FRAC_PI_2, top, [5e-11, turn, past]);
                let label = format!("depth {depth:e}, turn {turn:e}, past {past:e}");
                let area = FRAC_PI_2 * top;
                let got = integrate_face_fixed_about(&t, id, 8, origin).unwrap();
                assert!((got.area - area).abs() < 1e-9, "{label}: area {}", got.area);
                assert!((got.volume - area / 3.).abs() < 1e-9, "{label}");
                // The integral of (x^4 + y^4 + z^4) / 3 over the strip.
                let (cubed, fifth) = (top.powi(3) / 3., top.powi(5) / 5.);
                let fourth = (0.75 * (top - 2. * cubed + fifth) + fifth) * FRAC_PI_2 / 3.;
                let second =
                    got.volume_second_x + got.volume_second_y + got.volume_second_z - fourth;
                assert!(
                    second.abs() < 1e-9,
                    "{label}: second moments off {second:e}"
                );
            }
        }
    }
}

/// A gap between two sides belongs to the boundary of every integral or of
/// none: about the sphere's centre the volume is a third of the area. With
/// the gap closed in the area alone, one of 8e-11 parted them by 3.6e-9 of
/// this strip.
#[test]
fn a_gap_moves_the_volume_with_the_area() {
    let (low, top, width) = (0.11_f64, 0.1156_f64, 0.38_f64);
    let radial = |h: f64| ((1. - h) * (1. + h)).sqrt();
    let m = Mat4::rotation_y(0.39) * Mat4::rotation_x(0.27);
    let [x, y, z] = [(1., 0., 0.), (0., 1., 0.), (0., 0., 1.)]
        .map(|(a, b, c)| direction(m, Vec3::new(a, b, c)));
    let along = x * width.cos() + y * width.sin();
    let (from, to) = (low.asin(), top.asin());
    for (centre, slack) in [(0., 1e-13), (8192., 1e-10)] {
        let centre = Point3::new(centre, 0., 0.);
        for side in 0..4 {
            for gap in [0., 1e-12, 1e-11, 8e-11, 1e-10, 1e-9, 1e-8, 1e-7] {
                for (reversed, sign) in [(false, 1.), (true, -1.)] {
                    let circle =
                        |c, axis, r, start| Circle3D::new_with_ref(c, axis, r, start).unwrap();
                    let mut spans = [
                        (circle(centre + z * low, z, radial(low), x), 0., width),
                        (circle(centre, along.cross(z), 1., along), from, to),
                        (circle(centre + z * top, -z, radial(top), along), 0., width),
                        (
                            circle(centre, -x.cross(z), 1., x * radial(top) + z * top),
                            0.,
                            to - from,
                        ),
                    ];
                    spans[side].2 -= gap;
                    let (mut t, id) = patch(centre, 1., z, spans);
                    t.face_mut(id).unwrap().set_reversed(reversed);
                    let label = format!("side {side}, gap {gap:e} at {centre:?}");
                    let got = integrate_face_fixed_about(&t, id, 8, centre).unwrap();
                    let area = integrate_face_area(&t, id, 8).unwrap();
                    let expected = width * (top - low);
                    assert!(
                        (got.area - expected).abs() < slack + gap,
                        "{label}: {}",
                        got.area
                    );
                    let parted = (3. * sign * got.volume / got.area - 1.).abs();
                    assert!(
                        parted < 1e-14,
                        "{label}: volume and area part by {parted:e}"
                    );
                    let parted = (area / got.area - 1.).abs();
                    assert!(parted < 1e-14, "{label}: areas part by {parted:e}");
                }
            }
        }
    }
}

/// Only a small face is sampled to find its middle, and for its area alone
/// only one with corners. Either way both requests read one area.
#[test]
fn only_a_face_that_needs_its_middle_is_sampled() {
    let origin = Point3::new(0., 0., 0.);
    let cap = |degrees: f64| {
        let (sin, cos) = degrees.to_radians().sin_cos();
        let axis = Vec3::new(0.4, 0.2, 0.9).normalize().unwrap();
        let mut t = Topology::new();
        let circle = Circle3D::new(origin + axis * cos, axis, sin).unwrap();
        let outer = ring(&mut t, &circle, 2);
        let sphere = SphericalSurface::new(origin, 1.).unwrap();
        let id = t.add_face(Face::new(outer, vec![], FaceSurface::Sphere(sphere)));
        // 1 - cos, without its cancellation.
        (t, id, TAU * 2. * (0.5 * degrees.to_radians()).sin().powi(2))
    };
    // A triangle of great circles, none square to another, with its corners
    // at `z` and at two points of the plane `z = 1`.
    let triangle = |p: (f64, f64), q: (f64, f64)| {
        let [a, b, c] =
            [(0., 0.), p, q].map(|(x, y): (f64, f64)| Vec3::new(x, y, 1.).normalize().unwrap());
        let side = |a: Vec3, b: Vec3| {
            let axis = a.cross(b).normalize().unwrap();
            let circle = Circle3D::new_with_ref(origin, axis, 1., a).unwrap();
            (circle, 0., a.cross(b).length().atan2(a.dot(b)))
        };
        let frame = Vec3::new(0.4, 0.2, 0.9).normalize().unwrap();
        let (t, id) = patch(origin, 1., frame, [side(a, b), side(b, c), side(c, a)]);
        let half = a.cross(b).dot(c).atan2(1. + a.dot(b) + b.dot(c) + c.dot(a));
        (t, id, 2. * half)
    };
    // The samplings an area alone takes, and those the moments take.
    for (label, (t, id, expected), counts) in [
        ("cap of 1 degree", cap(1.), [0, 1]),
        ("cap of 10 degrees", cap(10.), [0, 1]),
        ("cap of 13 degrees", cap(13.), [0, 0]),
        ("cap of 45 degrees", cap(45.), [0, 0]),
        ("cap of 170 degrees", cap(170.), [0, 0]),
        ("small corner", triangle((0.1, 0.01), (0.03, 0.12)), [1, 1]),
        ("large corner", triangle((1., 0.1), (0.3, 1.2)), [0, 0]),
        // No larger than a small face, but a radian long.
        ("long corner", triangle((1.5, 0.1), (1.5, 0.2)), [0, 0]),
    ] {
        SAMPLED.set(0);
        let area = integrate_face_area(&t, id, 8).unwrap();
        assert_eq!(SAMPLED.replace(0), counts[0], "{label}: area alone");
        let got = integrate_face_fixed_about(&t, id, 8, origin).unwrap();
        assert_eq!(SAMPLED.get(), counts[1], "{label}: moments");
        assert_eq!(area.to_bits(), got.area.to_bits(), "{label}");
        assert!((area / expected - 1.).abs() < 1e-13, "{label}: {area}");
        assert!((3. * got.volume / area - 1.).abs() < 1e-13, "{label}");
    }
}

/// A face that is long and very narrow, between two points of the plane `y = 0`
/// and two close to the pole between them, has moments across it many orders
/// below its area. They are lost unless it is read about its own middle, also
/// where its two far corners, which no sample stands on, lie farther from the
/// middle than any sample may.
#[test]
fn a_long_narrow_corner_keeps_the_moment_across_it() {
    let origin = Point3::new(0., 0., 0.);
    let pole = Point3::new(0., 0., 1.);
    for reach in [0.1_f64, 0.2, 0.2021] {
        for wide in [2e-4, 2e-3] {
            let long = reach.tan();
            let corners = [(long, 0.), (0., wide), (-long, 0.), (0., -wide)]
                .map(|(x, y): (f64, f64)| Vec3::new(x, y, 1.).normalize().unwrap());
            let spans = [0, 1, 2, 3].map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                let axis = a.cross(b).normalize().unwrap();
                let circle = Circle3D::new_with_ref(origin, axis, 1., a).unwrap();
                (circle, 0., a.cross(b).length().atan2(a.dot(b)))
            });
            let frame = Vec3::new(0.4, 0.2, 0.9).normalize().unwrap();
            let (t, id) = patch(origin, 1., frame, spans);
            // In the plane `z = 1`, seen from the centre, the face is a
            // rhombus and `dS = dx dy / (1 + x² + y²)^1.5`. Four equal
            // quarters; about the pole `∫ y² dV` is `∫ n_y⁴ dS / 3`.
            let (mut area, mut second) = (0., 0.);
            for g in gauss_legendre_points(20) {
                for h in gauss_legendre_points(20) {
                    let x = 0.5 * (g.x + 1.);
                    let width = wide * (1. - x);
                    let (x, y) = (long * x, 0.5 * (h.x + 1.) * width);
                    let far = 1. + x * x + y * y;
                    let weight = 0.25 * g.w * h.w * long * width / far.powf(1.5);
                    area += 4. * weight;
                    second += 4. * weight * y.powi(4) / (3. * far * far);
                }
            }
            let got = integrate_face_fixed_about(&t, id, 8, pole).unwrap();
            let label = format!("{reach} long, {wide} wide");
            assert!(
                (got.area / area - 1.).abs() < 1e-11,
                "{label}: {}",
                got.area
            );
            let off = got.volume_second_y / second - 1.;
            assert!(
                off.abs() < 1e-9,
                "{label}: {} is {off:e} off",
                got.volume_second_y
            );
        }
    }
}

/// The boundary every integral reads is one closed curve: along it the steps
/// `(n × dn) × n` add up to nothing.
#[test]
fn a_boundary_with_gaps_is_closed_once_for_every_integral() {
    let [x, y, z] = [(1., 0., 0.), (0., 1., 0.), (0., 0., 1.)].map(|(a, b, c)| Vec3::new(a, b, c));
    let side = |axis: Vec3, start: Vec3, short: f64| Arc {
        axis,
        height: 0.,
        radial: 1.,
        start,
        sweep: FRAC_PI_2 - short,
    };
    let rim = || Arc {
        axis: -(x + y + z).normalize().unwrap(),
        height: -0.96,
        radial: 0.28,
        start: (x - y).normalize().unwrap(),
        sweep: TAU,
    };
    let steps = |boundary: &[Arc]| {
        let samples = boundary.iter().flat_map(Arc::fine_samples);
        let zero = Vec3::new(0., 0., 0.);
        samples.fold(zero, |sum, (n, w)| sum + w.cross(n)).length()
    };
    for gap in [0., 1e-12, 8e-11, 1e-10] {
        let open = vec![
            side(z, x, gap),
            side(x, y, 0.),
            side(y, z, 0.5 * gap),
            rim(),
        ];
        assert!((steps(&open) - gap * 1.25_f64.sqrt()).abs() < 2e-15);
        let shut = closed(open);
        assert_eq!(shut.len(), if gap > 0. { 6 } else { 4 });
        assert!(steps(&shut) < 2e-15, "{gap:e}: {:e}", steps(&shut));
    }
}

/// A reading moved to another placement is one the face would give there.
#[test]
fn a_misfit_corner_reads_the_same_wherever_it_lies() {
    let top = (1. - 1e-10_f64).sqrt();
    let read = |x: f64| {
        let centre = Point3::new(x, 0., 0.);
        let (t, id) = polar_strip(centre, 0.35, top, [2e-12, 2e-7, 0.]);
        integrate_face_fixed_about(&t, id, 8, centre).unwrap()
    };
    let (near, far) = (read(0.), read(8192.));
    assert!((near.volume - 0.35 * top / 3.).abs() < 1e-11);
    assert!((near.volume - far.volume).abs() < 1e-11);
    assert!((near.area - far.area).abs() < 1e-11);
}

/// On a tilted rim of radius 3e-9 the rounding of a vertex turns the direction
/// its turn leaves in by about 1e-8. A sweep read from the arc's own start kept
/// that angle in the area; between the directions of its two turns it cancels.
#[test]
fn a_tiny_tilted_rim_is_read_between_its_turns() {
    let (width, rho) = (2.8, 3e-9_f64);
    let m = Mat4::rotation_y(0.39) * Mat4::rotation_x(0.27);
    let read = |x: f64, misfit| {
        let centre = Point3::new(x, 0., 0.);
        let (t, id) = turned_strip(centre, m, width, [1., rho], misfit);
        integrate_face_fixed_about(&t, id, 8, centre).unwrap()
    };
    // The first is read on its rounding alone, the others to their misfit.
    let turn = 1e-13 / rho;
    for misfit in [[0.; 3], [1e-14, turn, 0.], [1e-14, -turn, 0.]] {
        for x in [0., 128.] {
            let got = read(x, misfit);
            let label = format!("misfit {misfit:?} at {x}");
            assert!(
                (got.area - width).abs() < 2e-11,
                "{label}: area off {:e}",
                got.area - width
            );
            assert!((got.volume - width / 3.).abs() < 2e-11, "{label}");
        }
    }
}

/// `32 * f64::EPSILON * 1e-310` is zero, a budget no factor ever widens.
#[test]
fn a_corner_on_a_vanishing_sphere_returns() {
    let radius = 1e-310;
    let (c, z) = (Point3::new(0., 0., 0.), Vec3::new(0., 0., 1.));
    let [x, y] = [(1., 0., 0.), (0., 1., 0.)].map(|(a, b, c)| Vec3::new(a, b, c));
    let circle = |axis, start| Circle3D::new_with_ref(c, axis, radius, start).unwrap();
    let spans = [(z, x), (x, y), (y, z)].map(|(axis, start)| (circle(axis, start), 0., FRAC_PI_2));
    let (t, id) = patch(c, radius, z, spans);
    let area = crate::properties::face_integrator::integrate_face_area(&t, id, 8);
    assert!(area.is_ok_and(|area| area == 0.0));
}
