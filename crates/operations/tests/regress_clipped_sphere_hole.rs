//! A second planar cut inside a spherical pocket leaves a circular hole
//! inside a hemisphere already clipped by the stock wall.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_sphere};
use remus_operations::tessellate::tessellate_solid_grouped_with_tolerance;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// Start with the pocket open at y=0. Fill its small cap by hand, sharing
/// a single exact circle between the new planar floor and the pocket wall.
/// This construction needs no second Boolean or fitted curves.
fn pocket(scale: f64, side: f64, trim: (f64, f64)) -> (Topology, SolidId, Point3) {
    let mut t = Topology::new();
    let center = Point3::new(10. * scale, scale, 10. * scale);
    let r = 2. * scale;
    let stock = make_box(&mut t, 20. * scale, 20. * scale, 20. * scale).unwrap();
    let ball = make_sphere(&mut t, r, 8).unwrap();
    transform_solid(
        &mut t,
        ball,
        &Mat4::translation(center.x(), center.y(), center.z()),
    )
    .unwrap();
    let blank = boolean(&mut t, BooleanOp::Cut, stock, ball).unwrap();
    let mut faces = solid_faces(&t, blank).unwrap();
    let wall = faces
        .iter_mut()
        .find(|id| {
            let face = t.face(**id).unwrap();
            if !matches!(face.surface(), FaceSurface::Sphere(_)) {
                return false;
            }
            let wire = t.wire(face.outer_wire()).unwrap();
            wire.edges().iter().any(|oe| {
                let edge = t.edge(oe.edge()).unwrap();
                let (a, b) = edge.strict_domain().unwrap();
                matches!(edge.curve(), EdgeCurve::Circle(c)
                if (c.evaluate(a.midpoint(b)) - center).z() * side > scale * 0.1)
            })
        })
        .unwrap();
    let normal = Vec3::new(0., -0.6, -0.8 * side);
    let height = 1.8 * scale;
    let origin = center - normal * height;
    let rim = Circle3D::new(origin, normal, (r * r - height * height).sqrt()).unwrap();
    let vertex = t.add_vertex(Vertex::new(rim.evaluate(trim.0), 1e-7));
    let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(rim));
    edge.set_trim(Some(trim));
    let edge = t.add_edge(edge);
    let wire = t.add_wire(Wire::new(vec![OrientedEdge::new(edge, trim.1 > trim.0)], true).unwrap());
    let face = t.face(*wall).unwrap();
    assert!(face.is_reversed() && face.inner_wires().is_empty());
    *wall = t.add_face(Face::new_reversed(
        face.outer_wire(),
        vec![wire],
        face.surface().clone(),
    ));
    faces.push(t.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal,
            d: (origin - Point3::new(0., 0., 0.)).dot(normal),
        },
    )));
    let shell = t.add_shell(Shell::new(faces).unwrap());
    let solid = t.add_solid(Solid::new(shell, vec![]));
    (t, solid, center)
}

#[test]
fn clipped_pocket_keeps_the_shared_rim_and_faces_the_void() {
    check_pocket((0., TAU));
}

#[test]
fn anchored_turn_keeps_the_rim_in_both_parameter_directions() {
    // A closed circle anchored at a nonzero phase (as on STEP import)
    // can subtract to one ULP over a turn. Reverse its use with its trim.
    let phase = 2.3;
    let end = phase + TAU;
    assert_eq!((end - phase).to_bits(), TAU.next_up().to_bits());
    check_pocket((phase, end));
    check_pocket((end, phase));
}

#[test]
fn a_second_turn_is_not_a_closed_rim() {
    let (t, s, _) = pocket(1., 1., (2.3, 2.3 + 2. * TAU));
    assert!(matches!(
        tessellate_solid_grouped_with_tolerance(&t, s, 0.02, 0.35),
        Err(remus_operations::OperationsError::InvalidInput { .. })
    ));
}

fn check_pocket(trim: (f64, f64)) {
    for scale in [0.05, 1., 10.] {
        for side in [-1., 1.] {
            for placed in [false, true] {
                let (mut t, s, mut center) = pocket(scale, side, trim);
                if placed {
                    let m = Mat4::translation(11. * scale, -23. * scale, 37. * scale)
                        * Mat4::rotation_x(0.7)
                        * Mat4::rotation_z(0.21);
                    transform_solid(&mut t, s, &m).unwrap();
                    center = m.mul_point(center);
                }
                let report = validate_solid(&t, s).unwrap();
                assert!(report.is_valid(), "{:?}", report.issues);
                for deflection in [0.02 * scale, 0.004 * scale] {
                    let (mesh, groups) =
                        tessellate_solid_grouped_with_tolerance(&t, s, deflection, 0.35).unwrap();
                    let mut edges = BTreeMap::new();
                    let mut volume = 0.;
                    let mut worst = 0.0_f64;
                    for (i, id) in solid_faces(&t, s).unwrap().into_iter().enumerate() {
                        let face = t.face(id).unwrap();
                        let tris = &mesh.indices[groups[i] as usize..groups[i + 1] as usize];
                        assert!(!tris.is_empty());
                        for tri in tris.chunks_exact(3) {
                            let [a, b, c] = [tri[0], tri[1], tri[2]]
                                .map(|id| mesh.positions[id as usize] - center);
                            let n = (b - a).cross(c - a);
                            volume += n.dot(a) / 6.;
                            if matches!(face.surface(), FaceSurface::Sphere(_)) {
                                assert!(n.dot(a) < 0.);
                                for p in [a, b, c] {
                                    assert!((p.length() - 2. * scale).abs() < scale * 1e-9);
                                }
                                // The minimum radius occurs at the projection of
                                // the centre onto the facet if inside it, otherwise
                                // on a chord (at its midpoint for equal radii).
                                let pairs = [(a, b), (b, c), (c, a)];
                                if pairs.iter().all(|&(p, q)| p.cross(q).dot(n) >= 0.) {
                                    worst = worst.max(2. * scale + n.dot(a) / n.length());
                                }
                                for (p, q) in pairs {
                                    worst = worst.max(2. * scale - ((p + q) * 0.5).length());
                                }
                            } else {
                                assert!(n.dot(face.effective_plane_normal().unwrap()) > 0.);
                            }
                            for j in 0..3 {
                                let (a, b) = (tri[j], tri[(j + 1) % 3]);
                                *edges.entry((a, b)).or_insert(0) += 1;
                            }
                        }
                    }
                    assert!(
                        edges
                            .iter()
                            .all(|(&(a, b), &count)| count == 1 && edges.get(&(b, a)) == Some(&1))
                    );
                    let cap = |h: f64| PI * h * h * (6. - h) / 3.;
                    let exact = (8000. - 32. * PI / 3. + cap(1.) + cap(0.2)) * scale.powi(3);
                    assert!(worst <= deflection, "radial error {worst} > {deflection}");
                    // Bound work by the area in units of the chord grid.
                    assert!((mesh.indices.len() / 3) as f64 <= 60. * scale / deflection);
                    assert!((volume - exact).abs() < 16. * PI * scale * scale * deflection);
                }
            }
        }
    }
}
