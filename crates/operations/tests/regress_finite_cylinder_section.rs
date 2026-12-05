//! Finite cylinder section bounds, placement, and unsupported trim foils.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::measure::face_area;
use remus_operations::primitives::make_cylinder;
use remus_operations::section::section;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;

#[test]
fn axial_sections_respect_caps_at_all_scales_and_placements() {
    for scale in [1e-3, 1., 1e3] {
        for placed in [false, true] {
            for height in [-1., 0., 1., 2., 3.] {
                for sense in [-1., 1.] {
                    let mut topo = Topology::new();
                    let solid = make_cylinder(&mut topo, scale, 2. * scale).unwrap();
                    let matrix = if placed {
                        Mat4::translation(10. * scale, -3. * scale, 5. * scale)
                            * Mat4::rotation_x(0.37)
                            * Mat4::rotation_y(0.28)
                    } else {
                        Mat4::identity()
                    };
                    transform_solid(&mut topo, solid, &matrix).unwrap();
                    let point = matrix.mul_point(Point3::new(0., 0., height * scale));
                    let normal = Vec3::new(matrix.0[0][2], matrix.0[1][2], matrix.0[2][2]) * sense;
                    let result = section(&mut topo, solid, point, normal).unwrap();
                    if (0. ..=2.).contains(&height) {
                        assert_eq!(result.faces.len(), 1);
                        // The section is the wall's circle itself (it was a
                        // 64-chord polygon inscribed in it).
                        let area = face_area(&topo, result.faces[0], 1e-3 * scale).unwrap();
                        let expected = std::f64::consts::PI * scale * scale;
                        assert!((area / expected - 1.).abs() < 1e-10);
                        for oriented in topo
                            .wire(topo.face(result.faces[0]).unwrap().outer_wire())
                            .unwrap()
                            .edges()
                        {
                            let vertex = topo
                                .vertex(topo.edge(oriented.edge()).unwrap().start())
                                .unwrap()
                                .point();
                            assert!((vertex - point).dot(normal).abs() < 1e-7);
                        }
                    } else {
                        assert!(
                            result.faces.is_empty(),
                            "scale={scale}, height={height}, placed={placed}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn contained_oblique_section_matches_ellipse_area() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 1., 4.).unwrap();
    let normal = Vec3::new(0.25, 0., 1.).normalize().unwrap();
    let result = section(&mut topo, solid, Point3::new(0., 0., 2.), normal).unwrap();
    assert_eq!(result.faces.len(), 1);
    // The ellipse with semi-axes 1 and 1 / cos(tilt), not a polygon in it.
    let expected = std::f64::consts::PI / normal.z();
    assert!((face_area(&topo, result.faces[0], 1e-3).unwrap() / expected - 1.).abs() < 1e-12);
}

#[test]
fn cuts_crossing_caps_refuse_without_arena_mutation() {
    for (point, normal) in [
        (Point3::new(0., 0., 0.1), Vec3::new(1., 0., 1.)),
        (Point3::new(0., 0., 1.9), Vec3::new(0., -2., 1.)),
    ] {
        let mut topo = Topology::new();
        let solid = make_cylinder(&mut topo, 1., 2.).unwrap();
        let counts = (
            topo.vertices().len(),
            topo.edges().len(),
            topo.wires().len(),
            topo.faces().len(),
        );
        assert!(matches!(
            section(&mut topo, solid, point, normal),
            Err(OperationsError::Unsupported {
                operation: "section",
                ..
            })
        ));
        assert_eq!(
            counts,
            (
                topo.vertices().len(),
                topo.edges().len(),
                topo.wires().len(),
                topo.faces().len()
            )
        );
    }
}

/// Planes parallel to the axis, at every scale and placement and both
/// senses: off the axis by `c·r` they cut the rectangle `2r√(1 − c²) × h`
/// between two rulings, rim to rim; outside they cut nothing, and tangent
/// (`|c| = 1`, where the placed carrier is only tangent to rounding) at most
/// a rounding sliver.
#[test]
#[allow(clippy::float_cmp)] // `c` is one of the listed literals.
fn axial_planes_cut_rectangles_between_rulings_at_all_scales_and_placements() {
    for scale in [1e-3, 1., 1e3] {
        for placed in [false, true] {
            for c in [-1.5, -1., -0.6, 0., 0.3, 0.999, 1., 1. + 1e-6] {
                for sense in [-1., 1.] {
                    let label = format!("scale={scale}, placed={placed}, c={c}, sense={sense}");
                    let mut topo = Topology::new();
                    let solid = make_cylinder(&mut topo, scale, 2. * scale).unwrap();
                    let matrix = if placed {
                        Mat4::translation(10. * scale, -3. * scale, 5. * scale)
                            * Mat4::rotation_x(0.37)
                            * Mat4::rotation_y(0.28)
                    } else {
                        Mat4::identity()
                    };
                    transform_solid(&mut topo, solid, &matrix).unwrap();
                    let point = matrix.mul_point(Point3::new(c * scale, 0., 0.7 * scale));
                    let normal = Vec3::new(matrix.0[0][0], matrix.0[1][0], matrix.0[2][0]) * sense;
                    let result = section(&mut topo, solid, point, normal)
                        .unwrap_or_else(|error| panic!("{label}: {error}"));
                    if f64::abs(c) > 1. {
                        assert!(result.faces.is_empty(), "{label}: no material is cut");
                        continue;
                    }
                    if f64::abs(c) == 1. {
                        // Tangent to rounding: the caps and the wall agree on
                        // the plane's crossings, so the section is empty or a
                        // sliver as wide as rounding lets the plane dip in
                        // (√(2r·δ) for a dip δ ~ 1e-13·r), never an error.
                        let area: f64 = result
                            .faces
                            .iter()
                            .map(|&face| face_area(&topo, face, 1e-3 * scale).unwrap())
                            .sum();
                        assert!(
                            result.faces.len() <= 1 && area <= 1e-5 * scale * scale,
                            "{label}: {} faces of area {area}",
                            result.faces.len()
                        );
                        continue;
                    }
                    assert_eq!(result.faces.len(), 1, "{label}");
                    let area = face_area(&topo, result.faces[0], 1e-3 * scale).unwrap();
                    let expected = 2. * (1. - c * c).sqrt() * 2. * scale * scale;
                    assert!(
                        (area / expected - 1.).abs() < 1e-9,
                        "{label}: area {area}, expected {expected}"
                    );
                    let outline = topo
                        .wire(topo.face(result.faces[0]).unwrap().outer_wire())
                        .unwrap();
                    assert_eq!(outline.edges().len(), 4, "{label}: a rectangle");
                    for oriented in outline.edges() {
                        let vertex = topo
                            .vertex(topo.edge(oriented.edge()).unwrap().start())
                            .unwrap()
                            .point();
                        assert!((vertex - point).dot(normal).abs() < 1e-9 * scale.max(1.));
                    }
                }
            }
        }
    }
}

#[test]
fn cylindrical_partial_rim_is_not_promoted_to_a_full_section() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 1., 2.).unwrap();
    let lateral = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    let rim = topo
        .wire(topo.face(lateral).unwrap().outer_wire())
        .unwrap()
        .edges()[0]
        .edge();
    let trim = topo.edge(rim).unwrap().trim().unwrap();
    topo.edge_mut(rim)
        .unwrap()
        .set_trim(Some((trim.0, trim.0 + std::f64::consts::PI)));
    assert!(
        section(
            &mut topo,
            solid,
            Point3::new(0., 0., 1.),
            Vec3::new(0., 0., 1.)
        )
        .is_err()
    );
}

#[test]
fn cylindrical_band_with_a_hole_refuses() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 1., 2.).unwrap();
    let lateral = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    let boundary = topo.face(lateral).unwrap().outer_wire();
    // A full band shortcut must never silently erase an inner boundary.
    topo.set_face_boundary_wires(lateral, boundary, vec![boundary])
        .unwrap();
    assert!(matches!(
        section(
            &mut topo,
            solid,
            Point3::new(0., 0., 1.),
            Vec3::new(0., 0., 1.)
        ),
        Err(OperationsError::Unsupported { .. })
    ));
}

#[test]
fn carrier_misses_do_not_require_qualified_cylindrical_trims() {
    for scale in [1e-3, 1., 1e3] {
        for with_hole in [false, true] {
            let mut topo = Topology::new();
            let solid = make_cylinder(&mut topo, scale, 2. * scale).unwrap();
            let lateral = solid_faces(&topo, solid)
                .unwrap()
                .into_iter()
                .find(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Cylinder(_)))
                .unwrap();
            let boundary = topo.face(lateral).unwrap().outer_wire();
            if with_hole {
                topo.set_face_boundary_wires(lateral, boundary, vec![boundary])
                    .unwrap();
            } else {
                let rim = topo.wire(boundary).unwrap().edges()[0].edge();
                let trim = topo.edge(rim).unwrap().trim().unwrap();
                topo.edge_mut(rim)
                    .unwrap()
                    .set_trim(Some((trim.0, trim.0 + std::f64::consts::PI)));
            }
            let counts = (
                topo.vertices().len(),
                topo.edges().len(),
                topo.wires().len(),
                topo.faces().len(),
            );
            for sense in [-1., 1.] {
                let result = section(
                    &mut topo,
                    solid,
                    Point3::new(2. * scale, 0., scale),
                    Vec3::new(sense, 0., 0.),
                )
                .unwrap();
                assert!(result.faces.is_empty());
                assert_eq!(
                    counts,
                    (
                        topo.vertices().len(),
                        topo.edges().len(),
                        topo.wires().len(),
                        topo.faces().len()
                    )
                );
            }
        }
    }
}

#[test]
fn nearly_parallel_planes_still_require_qualified_trims() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 1., 2.).unwrap();
    let lateral = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    let rim = topo
        .wire(topo.face(lateral).unwrap().outer_wire())
        .unwrap()
        .edges()[0]
        .edge();
    let trim = topo.edge(rim).unwrap().trim().unwrap();
    topo.edge_mut(rim)
        .unwrap()
        .set_trim(Some((trim.0, trim.0 + std::f64::consts::PI)));
    // A nonzero axial component can reach the infinite carrier arbitrarily
    // far along its axis, even below the ordinary angular tolerance.
    assert!(
        section(
            &mut topo,
            solid,
            Point3::new(2., 0., 1.),
            Vec3::new(1., 0., 5e-13)
        )
        .is_err()
    );
}
