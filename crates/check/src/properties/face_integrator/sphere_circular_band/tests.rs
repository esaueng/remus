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
use crate::properties::face_integrator::integrate_face_fixed_about;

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
