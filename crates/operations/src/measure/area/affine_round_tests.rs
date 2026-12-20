//! Independent area oracles in physical angles, before rational conversion.
#![allow(clippy::unwrap_used)]

use super::*;
use crate::copy::copy_and_transform_solid_detailed;
use crate::measure::mass_properties;
use crate::primitives::{make_sphere, make_torus};
use crate::transform::TransformPolicy;
use remus_math::mat::Mat4;
use std::f64::consts::{PI, TAU};

fn check(topo: &mut Topology, source: SolidId, map: Mat4, expected: f64, volume: f64) {
    let (solid, _) =
        copy_and_transform_solid_detailed(topo, source, &map, TransformPolicy::ExactOnly).unwrap();
    let mass = mass_properties(topo, solid).unwrap().mass;
    assert!((mass - volume * map.determinant().abs()).abs() < 1e-10 * volume);
    for deflection in [0.05, 0.001] {
        let area = solid_area_with_ruled_walls(topo, solid, deflection).unwrap();
        assert!(
            (area - expected).abs() < 1e-11 * expected,
            "{area} vs {expected}"
        );
        assert_eq!(
            area.to_bits(),
            solid_surface_area(topo, solid, deflection)
                .unwrap()
                .to_bits()
        );
    }
}

#[test]
fn sheared_ring_uses_the_transformed_area_element() {
    let mut topo = Topology::new();
    let (major, minor) = (4., 0.75);
    let source = make_torus(&mut topo, major, minor, 16).unwrap();
    for shear in [2e-8, 0.35] {
        // Shear x by y after tilting the ring. The oriented area vector n
        // maps to (nx, ny - shear * nx, nz) before the final reflection.
        let tilt = 0.6_f64;
        let mut map = Mat4::identity();
        map.0[0][1] = shear;
        let map = Mat4::translation(13., 5., -21.)
            * Mat4::scale(-1., 1., 1.)
            * map
            * Mat4::rotation_x(tilt)
            * Mat4::rotation_y(tilt);
        let (s, c) = tilt.sin_cos();
        let angle = |i| (TAU * f64::from(i) / 128.).sin_cos();
        let mut sum = 0.;
        for i in 0..128 {
            let (su, cu) = angle(i);
            for j in 0..128 {
                let (sv, cv) = angle(j);
                let x = c * cu * cv + s * sv;
                let y = c * su * cv - s * (c * sv - s * cu * cv);
                let stretch = (1. + shear * x * (shear * x - 2. * y)).sqrt();
                sum += minor * (major + minor * cv) * stretch;
            }
        }
        check(
            &mut topo,
            source,
            map,
            sum * (TAU / 128.).powi(2),
            2. * PI * PI * major * minor * minor,
        );
    }
}

#[test]
fn tilted_spheroid_keeps_even_a_small_axis_stretch() {
    let mut topo = Topology::new();
    let r = 2.;
    let source = make_sphere(&mut topo, r, 16).unwrap();
    for a in [1. + 2e-8, 1.5] {
        // Stretch an oblique axis, so the mapped equator needs rational arcs.
        let map =
            Mat4::translation(-31., 17., 3.) * Mat4::scale(-a, 1., 1.) * Mat4::rotation_z(0.6);
        let e = (1. - 1. / (a * a)).sqrt();
        let expected = TAU * r * r * (1. + a * e.asin() / e);
        check(&mut topo, source, map, expected, 4. * PI * r.powi(3) / 3.);
    }
}

#[test]
fn periodic_carriers_with_real_trims_keep_the_trimmed_path() {
    use remus_math::vec::Vec3;
    use remus_topology::builder::make_circle_edge;
    use remus_topology::face::Face;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let sphere = make_sphere(&mut topo, 1., 16).unwrap();
    let torus = make_torus(&mut topo, 4., 1., 16).unwrap();
    let map = Mat4::scale(1., 1., 2.);
    for source in [sphere, torus] {
        let (solid, _) =
            copy_and_transform_solid_detailed(&mut topo, source, &map, TransformPolicy::ExactOnly)
                .unwrap();
        let id = collect_solid_face_ids(&topo, solid).unwrap()[0];
        let face = topo.face(id).unwrap();
        let FaceSurface::Nurbs(s) = face.surface().clone() else {
            unreachable!()
        };
        assert!(affine_round::area(&topo, id, &s).is_some());
        let outer = face.outer_wire();
        let mut circle = |z, r, forward| {
            let e = make_circle_edge(
                &mut topo,
                Point3::new(0., 0., z),
                Vec3::new(0., 0., 1.),
                r,
                1e-7,
            )
            .unwrap();
            topo.add_wire(Wire::new(vec![OrientedEdge::new(e, forward)], true).unwrap())
        };
        // A latitude inside the cap, or the two parallels of the upper
        // half of a ring. The carrier and periodicity have not changed.
        if source == sphere {
            let z = s.control_points()[0][2].z();
            let latitude = circle(if z > 0. { 1.2 } else { -1.2 }, 0.8, z > 0.);
            let cap = topo.add_face(Face::new(latitude, vec![], FaceSurface::Nurbs(s.clone())));
            assert!(affine_round::area(&topo, cap, &s).is_none());
            let band = topo.add_face(Face::new(
                outer,
                vec![latitude],
                FaceSurface::Nurbs(s.clone()),
            ));
            assert!(affine_round::area(&topo, band, &s).is_none());
        } else {
            let a = circle(0., 5., true);
            let b = circle(0., 3., false);
            let band = topo.add_face(Face::new(a, vec![b], FaceSurface::Nurbs(s.clone())));
            assert!(affine_round::area(&topo, band, &s).is_none());
        }
    }
}

#[test]
fn paired_seams_require_the_chart_corner() {
    let mut topo = Topology::new();
    let torus = make_torus(&mut topo, 4., 1., 16).unwrap();
    let (solid, _) = copy_and_transform_solid_detailed(
        &mut topo,
        torus,
        &Mat4::scale(1., 1., 2.),
        TransformPolicy::ExactOnly,
    )
    .unwrap();
    let id = collect_solid_face_ids(&topo, solid).unwrap()[0];
    let face = topo.face(id).unwrap();
    let FaceSurface::Nurbs(s) = face.surface().clone() else {
        unreachable!()
    };
    let wire = topo.wire(face.outer_wire()).unwrap();
    let vertex = topo.edge(wire.edges()[0].edge()).unwrap().start();
    assert!(affine_round::area(&topo, id, &s).is_some());
    let (u, v) = (s.domain_u(), s.domain_v());
    let p = s.evaluate(0.5 * (u.0 + u.1), 0.5 * (v.0 + v.1));
    topo.vertex_mut(vertex).unwrap().set_point(p);
    assert!(affine_round::area(&topo, id, &s).is_none());
}

#[test]
fn near_equatorial_latitude_is_not_the_complete_rim() {
    use remus_check::properties::face_integrator::nurbs_face_is_complete_cap;
    use remus_math::vec::Vec3;
    use remus_topology::builder::make_circle_edge;
    use remus_topology::face::Face;
    use remus_topology::wire::{OrientedEdge, Wire};
    let mut topo = Topology::new();
    let source = make_sphere(&mut topo, 1., 16).unwrap();
    let x = 524_288.;
    let map = Mat4::translation(x, 0., 0.) * Mat4::scale(1., 1., 2.);
    let (solid, _) =
        copy_and_transform_solid_detailed(&mut topo, source, &map, TransformPolicy::ExactOnly)
            .unwrap();
    let id = collect_solid_face_ids(&topo, solid).unwrap()[0];
    let FaceSurface::Nurbs(s) = topo.face(id).unwrap().surface().clone() else {
        unreachable!()
    };
    let z = s.control_points()[0]
        .iter()
        .find(|p| p.z().abs() > 1.)
        .unwrap()
        .z()
        .signum()
        * 8e-9;
    assert!(nurbs_face_is_complete_cap(&topo, id).unwrap());
    // At this placement, a displacement of 8e-9 would fit a global
    // coordinate rounding band, but it is resolved along Z.
    let edge = make_circle_edge(
        &mut topo,
        Point3::new(x, 0., z),
        Vec3::new(0., 0., 1.),
        1.,
        1e-7,
    )
    .unwrap();
    let rim = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, z > 0.)], true).unwrap());
    let cap = topo.add_face(Face::new(rim, vec![], FaceSurface::Nurbs(s.clone())));
    assert!(!nurbs_face_is_complete_cap(&topo, cap).unwrap());
    assert!(affine_round::area(&topo, cap, &s).is_none());
}

/// Compose two rotated placements. A relative stretch of 1e-13 on one
/// axis forces conversion to a rational net. It changes both area and
/// volume by at most 1e-13 relative to the similarity used as the oracle.
fn placed_ring_image(case: usize) -> (Topology, SolidId, FaceId, f64, f64) {
    let (angle, scale, offset) = [(0.73, 1.25, 2.1), (-1.2, 0.7, -6.4), (0.35, 3.0, 1e4)][case];
    let (major, minor) = (4.25, 0.625);
    let mut topo = Topology::new();
    let source = make_torus(&mut topo, major, minor, 32).unwrap();
    let place =
        Mat4::translation(offset, 0.8, 3.1) * Mat4::rotation_y(angle) * Mat4::rotation_x(0.31);
    crate::transform::transform_solid(&mut topo, source, &place).unwrap();
    let map = Mat4::rotation_z(0.56)
        * Mat4::rotation_y(0.8)
        * Mat4::scale(scale, scale, scale * (1. + 1e-13));
    let (solid, _) =
        copy_and_transform_solid_detailed(&mut topo, source, &map, TransformPolicy::ExactOnly)
            .unwrap();
    let area = 4. * PI * PI * major * minor * scale * scale;
    let volume = 2. * PI * PI * major * minor * minor * scale.powi(3);
    let id = collect_solid_face_ids(&topo, solid).unwrap()[0];
    (topo, solid, id, area, volume)
}

fn ring_net_and_vertex(
    topo: &Topology,
    id: FaceId,
) -> (remus_math::nurbs::NurbsSurface, remus_topology::VertexId) {
    let face = topo.face(id).unwrap();
    let FaceSurface::Nurbs(s) = face.surface().clone() else {
        unreachable!()
    };
    let wire = topo.wire(face.outer_wire()).unwrap();
    (s, topo.edge(wire.edges()[0].edge()).unwrap().start())
}

#[test]
fn rotated_ring_images_take_the_corner_within_rounding() {
    for case in 0..3 {
        let (topo, solid, id, expected, volume) = placed_ring_image(case);
        let (s, vertex) = ring_net_and_vertex(&topo, id);
        let delta = topo.vertex(vertex).unwrap().point() - s.control_points()[0][0];
        assert!(
            delta.length() <= topo.vertex(vertex).unwrap().tolerance(),
            "case {case}"
        );
        assert!(affine_round::area(&topo, id, &s).is_some(), "case {case}");
        let mass = mass_properties(&topo, solid).unwrap().mass;
        assert!((mass - volume).abs() < 1e-10 * volume, "case {case}");
        for deflection in [0.05, 1e-4] {
            let area = solid_area_with_ruled_walls(&topo, solid, deflection).unwrap();
            assert!(
                (area - expected).abs() < 1e-8 * expected,
                "case {case}: {area} vs {expected}"
            );
        }
    }
}

#[test]
fn ring_corner_requires_both_roundoff_and_vertex_coverage() {
    let (mut topo, _, id, _, _) = placed_ring_image(0);
    let (s, vertex) = ring_net_and_vertex(&topo, id);
    let corner = s.control_points()[0][0];
    let near = remus_math::vec::Point3::new(corner.x().next_up(), corner.y(), corner.z());
    let gap = (near - corner).length();
    // A deliberately displaced seam must not be admitted by a loose
    // imported vertex tolerance, even if the vertex stays on the carrier.
    let (u, _) = s.domain_u();
    let (v, _) = s.domain_v();
    let shifted = s.evaluate(u, v + 1e-5);
    assert!((shifted - corner).length() < 1e-3);
    for (point, tol, accepted) in [
        (corner, 0., true),
        (near, 2. * gap, true),
        (near, 0.5 * gap, false),
        (shifted, 1e-3, false),
        (
            corner + remus_math::vec::Vec3::new(1e-8, 0., 0.),
            1e-7,
            false,
        ),
    ] {
        let vert = topo.vertex_mut(vertex).unwrap();
        vert.set_point(point);
        vert.set_tolerance(tol).unwrap();
        assert_eq!(
            affine_round::area(&topo, id, &s).is_some(),
            accepted,
            "{point:?}, tol={tol}"
        );
    }
}
