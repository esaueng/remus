#![allow(clippy::unwrap_used)]

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, PI};

use super::*;
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_box, make_cone, make_cylinder, make_sphere};
use crate::transform::transform_solid;
use remus_math::mat::Mat4;

const DEFLECTION: f64 = 0.01;

fn check(topo: &Topology, solid: SolidId, volume: f64, area: f64) -> SolidDisplay {
    let display = solid_display(topo, solid, DEFLECTION).unwrap();
    assert_eq!(
        display.faces.len(),
        explorer::solid_faces(topo, solid).unwrap().len()
    );
    let mut directed = BTreeSet::new();
    let mut measured = 0.0;
    for mesh in &display.faces {
        assert_eq!(mesh.positions.len(), mesh.normals.len());
        assert!(mesh.normals.iter().all(|n| (n.length() - 1.).abs() < 1e-12));
        for tri in mesh.indices.chunks_exact(3) {
            let p = [tri[0], tri[1], tri[2]].map(|i| mesh.positions[i as usize]);
            let cross = (p[1] - p[0]).cross(p[2] - p[0]);
            measured += cross.dot(p[0] - Point3::new(0., 0., 0.)) / 6.;
            for k in 0..3 {
                assert!(cross.dot(mesh.normals[tri[k] as usize]) > 0.);
                let key = |p: Point3| p.0.map(|x| if x == 0. { 0 } else { x.to_bits() });
                let side = (key(p[k]), key(p[(k + 1) % 3]));
                assert!(directed.insert(side));
            }
        }
    }
    assert!(directed.iter().all(|&(a, b)| directed.contains(&(b, a))));
    assert!(
        (measured - volume).abs() <= area * DEFLECTION,
        "{measured} vs {volume}"
    );
    for edge in &display.edges {
        assert_ne!(edge.faces[0], edge.faces[1]);
        for f in edge.faces {
            let face = &display.faces[f as usize];
            assert!(edge.points.iter().all(|&p| {
                face.indices.chunks_exact(3).any(|tri| {
                    let [a, b, c] = [tri[0], tri[1], tri[2]].map(|i| face.positions[i as usize]);
                    let q = crate::triangle_intersection::closest_point_on_triangle(p, a, b, c);
                    (p - q).length() < 2. * DEFLECTION
                })
            }));
        }
    }
    display
}

fn turn(edge: &DisplayEdge, expected: f64) {
    assert!(
        edge.turn.iter().all(|&x| (x - expected).abs() < 1e-10),
        "{edge:?}"
    );
}

#[test]
fn box_sharp_joins_and_invalid_tolerances() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10., 20., 30.).unwrap();
    let d = check(&topo, solid, 6000., 2200.);
    assert_eq!((d.faces.len(), d.edges.len(), d.seams.len()), (6, 12, 0));
    for e in &d.edges {
        turn(e, FRAC_PI_2);
        assert_eq!(e.points.len(), 2);
        assert!(!e.split);
    }
    for t in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(solid_display(&topo, solid, t).is_err());
    }
}

#[test]
fn cylinder_seam_closed_rims_and_sample_limit() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 5., 10.).unwrap();
    let d = check(&topo, solid, 250. * PI, 150. * PI);
    assert_eq!((d.faces.len(), d.edges.len(), d.seams.len()), (3, 2, 1));
    assert_eq!(d.seams[0].len(), 2);
    for edge in &d.edges {
        turn(edge, FRAC_PI_2);
        assert!(!edge.split);
        assert_eq!(edge.points.first(), edge.points.last());
        for pair in edge.points.windows(2) {
            let p = pair[0] + (pair[1] - pair[0]) * 0.5;
            assert!((p.x().hypot(p.y()) - 5.).abs() <= DEFLECTION);
        }
    }
    for t in [1e-10, 1e-30] {
        assert!(solid_display(&topo, solid, t).is_err());
    }
}

#[test]
fn cone_rim_and_per_triangle_apex_rulings() {
    for (bottom, top, z, sign) in [(3., 0., 4., 1.), (0., 3., 0., -1.)] {
        let mut topo = Topology::new();
        let solid = make_cone(&mut topo, bottom, top, 4.).unwrap();
        let d = check(&topo, solid, 12. * PI, 24. * PI);
        assert_eq!((d.faces.len(), d.edges.len(), d.seams.len()), (2, 1, 1));
        turn(&d.edges[0], FRAC_PI_2 + 3.0_f64.atan2(4.));
        let mut tips = BTreeSet::new();
        for face in &d.faces {
            for tri in face.indices.chunks_exact(3) {
                for (i, &v) in tri.iter().enumerate() {
                    if face.positions[v as usize] == Point3::new(0., 0., z) {
                        assert!(tips.insert(v));
                        let a = face.positions[tri[(i + 1) % 3] as usize];
                        let b = face.positions[tri[(i + 2) % 3] as usize];
                        let radial = Vec3::new(a.x() + b.x(), a.y() + b.y(), 0.)
                            .normalize()
                            .unwrap();
                        let expected = radial * 0.8 + Vec3::new(0., 0., 0.6 * sign);
                        assert!((expected - face.normals[v as usize]).length() < 1e-12);
                    }
                }
            }
        }
        assert!(tips.len() > 4);
    }
}

#[test]
fn ball_has_only_equator_splits() {
    let mut topo = Topology::new();
    let solid = make_sphere(&mut topo, 5., 16).unwrap();
    let d = check(&topo, solid, 500. * PI / 3., 100. * PI);
    assert_eq!(d.edges.len(), 16);
    for e in &d.edges {
        assert!(e.split);
        turn(e, 0.);
    }
    for face in d.faces {
        for (p, n) in face.positions.iter().zip(face.normals) {
            assert!((*p - Point3::new(0., 0., 0.) - n * 5.).length() < 1e-10);
        }
    }
}

#[test]
fn through_and_blind_bores_shade_inward_and_turn_at_the_floor() {
    for start in [-2., 2.] {
        let mut topo = Topology::new();
        let plate = make_box(&mut topo, 20., 20., 6.).unwrap();
        let tool = make_cylinder(&mut topo, 3., 10.).unwrap();
        transform_solid(&mut topo, tool, &Mat4::translation(10., 10., start)).unwrap();
        let solid = boolean(&mut topo, BooleanOp::Cut, plate, tool).unwrap();
        let depth = 6. - start.max(0.);
        let d = check(
            &topo,
            solid,
            2400. - 9. * PI * depth,
            1280. + 6. * PI * depth,
        );
        assert_eq!(d.seams.len(), 1);
        let mut rims = 0;
        for edge in &d.edges {
            let z = edge.points[0].z();
            if edge.points.len() > 2 {
                rims += 1;
            }
            turn(
                edge,
                if (z - 2.).abs() < 1e-9 {
                    -FRAC_PI_2
                } else {
                    FRAC_PI_2
                },
            );
        }
        assert_eq!(rims, 2);
        let wall = d
            .faces
            .iter()
            .find(|m| {
                m.normals
                    .iter()
                    .any(|n| n.x().abs() > 0.1 && n.y().abs() > 0.1)
            })
            .unwrap();
        for (p, n) in wall.positions.iter().zip(&wall.normals) {
            assert!((*p - Point3::new(10., 10., p.z()) + *n * 3.).length() < 1e-10);
        }
    }
}

#[test]
fn split_prism_side() {
    let mut topo = Topology::new();
    let points =
        [(0., 0.), (5., 0.), (10., 0.), (10., 8.), (0., 8.)].map(|(x, y)| Point3::new(x, y, 0.));
    let face = remus_topology::builder::make_planar_face(&mut topo, &points, 1e-7).unwrap();
    let solid = crate::extrude::extrude(&mut topo, face, Vec3::new(0., 0., 1.), 4.).unwrap();
    let d = check(&topo, solid, 320., 304.);
    assert_eq!(d.seams.len(), 0);
    assert_eq!(d.edges.iter().filter(|e| e.split).count(), 1);
    for edge in &d.edges {
        turn(edge, if edge.split { 0. } else { FRAC_PI_2 });
    }
}

#[test]
fn cylindrical_rounds_have_eight_tangent_joins() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 10., 10., 10.).unwrap();
    let uprights: Vec<_> = explorer::solid_edges(&topo, block)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let e = topo.edge(id).unwrap();
            (topo.vertex(e.start()).unwrap().point().z()
                - topo.vertex(e.end()).unwrap().point().z())
            .abs()
                > 9.
        })
        .collect();
    let solid = crate::blend_ops::fillet_v2(&mut topo, block, &uprights, 1.)
        .unwrap()
        .solid;
    let d = check(
        &topo,
        solid,
        (96. + PI) * 10.,
        2. * (96. + PI) + 10. * (32. + 2. * PI),
    );
    assert!(d.seams.is_empty());
    assert!(d.edges.iter().all(|e| !e.split));
    assert_eq!(
        d.edges.iter().filter(|e| e.turn[1].abs() < 1e-10).count(),
        8
    );
    for e in &d.edges {
        turn(
            e,
            if (e.points[0].z() - e.points[1].z()).abs() > 9. {
                0.
            } else {
                FRAC_PI_2
            },
        );
    }
}

#[test]
fn thin_plate_does_not_probe_past_its_other_side() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 100., 50., 0.1).unwrap();
    let d = check(&topo, solid, 500., 10030.);
    for edge in &d.edges {
        turn(edge, FRAC_PI_2);
    }
}

#[test]
fn enclosed_void_has_concave_edges() {
    let mut topo = Topology::new();
    let outer = make_box(&mut topo, 10., 10., 10.).unwrap();
    let inner = make_box(&mut topo, 4., 4., 4.).unwrap();
    transform_solid(&mut topo, inner, &Mat4::translation(3., 3., 3.)).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, outer, inner).unwrap();
    let d = check(&topo, solid, 936., 696.);
    assert_eq!(d.faces.len(), 12);
    assert_eq!(d.edges.len(), 24);
    for edge in &d.edges {
        let inside = edge.points[0].0.iter().all(|&x| x > 0. && x < 10.);
        turn(edge, if inside { -FRAC_PI_2 } else { FRAC_PI_2 });
    }
}

#[test]
fn unsupported_carrier_refuses_the_whole_display() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_torus(&mut topo, 5., 1., 16).unwrap();
    assert!(matches!(
        solid_display(&topo, solid, DEFLECTION),
        Err(OperationsError::Unsupported { .. })
    ));
}

#[test]
fn nearby_holes_do_not_change_a_reentrant_turn() {
    let mut topo = Topology::new();
    let outline = [
        (0., 0.),
        (10., 0.),
        (10., 5.),
        (5., 5.),
        (5., 10.),
        (0., 10.),
    ]
    .map(|(x, y)| Point3::new(x, y, 0.));
    let face = remus_topology::builder::make_planar_face(&mut topo, &outline, 1e-7).unwrap();
    // Both adjacent walls are 5 by 4. Remove two of the three material
    // quadrants sampled at 5% of their diagonal, leaving the join intact.
    let d = 0.05 * 5_f64.hypot(4.);
    let holes = [(-d, d), (d, -d)].map(|(dx, dy)| {
        let corners = [(-0.05, -0.05), (-0.05, 0.05), (0.05, 0.05), (0.05, -0.05)]
            .map(|(x, y)| Point3::new(5. + dx + x, 5. + dy + y, 0.));
        remus_topology::builder::make_polygon_wire(&mut topo, &corners, 1e-7).unwrap()
    });
    let outer = topo.face(face).unwrap().outer_wire();
    topo.set_face_boundary_wires(face, outer, holes.to_vec())
        .unwrap();
    let solid = crate::extrude::extrude(&mut topo, face, Vec3::new(0., 0., 1.), 4.).unwrap();
    let display = check(&topo, solid, 4. * 74.98, 2. * 74.98 + 4. * 40.8);
    let corner = display
        .edges
        .iter()
        .find(|e| e.points.iter().all(|p| *p == Point3::new(5., 5., p.z())))
        .unwrap();
    turn(corner, -FRAC_PI_2);
}

#[test]
fn shallow_prism_turns_keep_their_sign() {
    for angle in [1e-6_f64, -1e-6] {
        let mut topo = Topology::new();
        let points = [
            (0., 0.),
            (5., 0.),
            (10., 5. * angle.tan()),
            (10., 8.),
            (0., 8.),
        ]
        .map(|(x, y)| Point3::new(x, y, 0.));
        let face = remus_topology::builder::make_planar_face(&mut topo, &points, 1e-7).unwrap();
        let solid = crate::extrude::extrude(&mut topo, face, Vec3::new(0., 0., 1.), 4.).unwrap();
        let display = solid_display(&topo, solid, DEFLECTION).unwrap();
        let join = display
            .edges
            .iter()
            .find(|e| e.points.iter().all(|p| *p == Point3::new(5., 0., p.z())))
            .unwrap();
        turn(join, angle);
        assert!(!join.split);
    }
}

#[test]
fn snapped_circle_endpoint_spends_the_remaining_sag_budget() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 5., 10.).unwrap();
    // Fifty chords meet the ideal sag, with less than one vertex
    // tolerance left. Moving the rim vertex inward consumes the margin.
    let sag = 10. * (PI / 100.).sin().powi(2);
    let tolerance = sag + 1e-8;
    let display = solid_display(&topo, solid, tolerance).unwrap();
    assert_eq!(display.edges[0].points.len(), 51);
    let rim = explorer::solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .map(|id| topo.edge(id).unwrap())
        .find(|edge| edge.is_closed())
        .unwrap()
        .start();
    let vertex = topo.vertex_mut(rim).unwrap();
    vertex.set_point(vertex.point() - Vec3::new(8e-8, 0., 0.));
    assert!(matches!(solid_display(&topo, solid, tolerance),
        Err(OperationsError::Unsupported { reason, .. }) if reason.contains("circle sampling")));
}

#[test]
fn contradicting_rim_directions_refuse_a_sign() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 5., 10.).unwrap();
    let wall = explorer::solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    topo.reverse_face_boundaries(&[wall]).unwrap();
    assert!(matches!(solid_display(&topo, solid, DEFLECTION),
        Err(OperationsError::Unsupported { reason, .. }) if reason.contains("boundary directions")));
}
