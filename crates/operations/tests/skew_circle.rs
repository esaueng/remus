//! Circular profiles swept obliquely (#2089).
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use remus_math::{
    curves::Circle3D,
    nurbs::curve_degree_elevate,
    vec::{Point3, Vec3},
};
use remus_operations::{
    OperationsError,
    extrude::extrude,
    journal_ops::extrude_journaled,
    measure::{mass_properties, solid_volume},
    tessellate::{TriangleMesh, is_watertight, tessellate_solid, tessellate_solid_with_tolerance},
    validate::validate_solid,
};
use remus_topology::{
    SolidId, Topology, WireId,
    builder::{make_circle_edge, make_planar_face_from_wire},
    edge::{Edge, EdgeCurve},
    explorer::solid_faces,
    face::{Face, FaceSurface},
    vertex::Vertex,
    wire::{OrientedEdge, Wire},
};

const Z: Vec3 = Vec3::new(0., 0., 1.);
const ORIGIN: Point3 = Point3::new(0., 0., 0.);
const SKEW: Vec3 = Vec3::new(1., 0., 1.);

fn ring(topo: &mut Topology, center: Point3, normal: Vec3, radius: f64, forward: bool) -> WireId {
    let edge = make_circle_edge(topo, center, normal, radius, 1e-7).unwrap();
    topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap())
}

fn check_solid(topo: &Topology, solid: SolidId, center: Point3, radius: f64, expected: f64) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{report:?}");
    let volume = solid_volume(topo, solid, radius * 0.1).unwrap();
    let mass = mass_properties(topo, solid).unwrap().mass;
    for measured in [volume, mass] {
        assert!(
            (measured / expected - 1.).abs() < 1e-8,
            "{measured} vs {expected}"
        );
    }

    // The two shared rim pools must agree at the seam and run the same way.
    // A crossed strip can still have an outward B-Rep normal.
    let mesh = tessellate_solid(topo, solid, radius * 0.002).unwrap();
    assert!(is_watertight(&mesh));
    let signed: f64 = mesh
        .indices
        .chunks_exact(3)
        .map(|tri| {
            let [a, b, c] = [0, 1, 2].map(|i| mesh.positions[tri[i] as usize] - center);
            a.dot(b.cross(c)) / 6.
        })
        .sum();
    assert!(
        (signed / expected - 1.).abs() < 0.01,
        "mesh {signed} vs {expected}"
    );
}

fn check_wall(face: &Face, center: Point3, axis: Vec3, offset: Vec3, radius: f64, hole: bool) {
    let FaceSurface::Nurbs(wall) = face.surface() else {
        panic!("expected a ruled circular sweep, got {:?}", face.surface());
    };
    assert_eq!(wall.degree_u(), 1);
    let eps = radius * 1e-9;
    let (lo, hi) = wall.domain_v();
    for i in 0..=32 {
        let v = lo + (hi - lo) * f64::from(i) / 32.;
        let radial = wall.evaluate(0., v) - center;
        assert!(radial.dot(axis).abs() < eps);
        assert!((radial.length() - radius).abs() < eps);
        for u in [0., 0.375, 1.] {
            let residual = wall.evaluate(u, v) - (center + offset * u) - radial;
            assert!(residual.length() < eps, "{residual:?}");
            let n = wall.normal(u, v).unwrap() * if face.is_reversed() { -1. } else { 1. };
            assert!(n.dot(offset).abs() < 1e-8 * offset.length());
            assert!(n.dot(axis.cross(radial)).abs() < 1e-8 * radius);
            assert!(if hole {
                n.dot(radial) < 0.
            } else {
                n.dot(radial) > 0.
            });
        }
    }
}

#[test]
fn skew_circle_preserves_each_translated_section() {
    for (center, normal, radius, direction, distance, forward) in [
        (ORIGIN, Z, 1., SKEW, 1., true),
        (ORIGIN, Z, 1., SKEW, -2., false),
        (ORIGIN, Z, 1., Vec3::new(1e-9, 0., 1.), 1., true),
        (ORIGIN, Z, 0.001, SKEW, 0.001, true),
        (Point3::new(1e6, -1e6, 1e6), Z, 1., SKEW, 1., true),
        (
            Point3::new(1e5, -2e5, 3e5),
            Vec3::new(1., 2., 3.).normalize().unwrap(),
            1000.,
            Vec3::new(0.5, 0., -1.),
            1000.,
            true,
        ),
    ] {
        let mut topo = Topology::new();
        let wire = ring(&mut topo, center, normal, radius, forward);
        let profile = make_planar_face_from_wire(&mut topo, wire).unwrap();
        let solid = extrude(&mut topo, profile, direction, distance).unwrap();
        let offset = direction * distance;
        let faces = solid_faces(&topo, solid).unwrap();
        assert_eq!(faces.len(), 3);
        let mut walls = 0;
        for id in faces {
            let face = topo.face(id).unwrap();
            if !matches!(face.surface(), FaceSurface::Plane { .. }) {
                check_wall(face, center, normal, offset, radius, false);
                walls += 1;
            }
        }
        assert_eq!(walls, 1);
        check_solid(
            &topo,
            solid,
            center,
            radius,
            PI * radius * radius * normal.dot(offset).abs(),
        );
    }
}

#[test]
fn skew_hole_faces_the_void_for_either_winding() {
    for forward in [false, true] {
        let mut topo = Topology::new();
        let outer = ring(&mut topo, ORIGIN, Z, 1., true);
        let inner = ring(&mut topo, ORIGIN, Z, 0.5, forward);
        let profile = topo.add_face(Face::new(
            outer,
            vec![inner],
            FaceSurface::Plane { normal: Z, d: 0. },
        ));
        let solid = extrude(&mut topo, profile, SKEW, 1.).unwrap();
        let mut radii = Vec::new();
        for id in solid_faces(&topo, solid).unwrap() {
            let face = topo.face(id).unwrap();
            if let FaceSurface::Nurbs(wall) = face.surface() {
                let hole = (wall.evaluate(0., 0.) - ORIGIN).length() < 0.75;
                let radius = if hole { 0.5 } else { 1. };
                check_wall(face, ORIGIN, Z, SKEW, radius, hole);
                radii.push(radius);
            }
        }
        assert_eq!(radii, [1., 0.5]);
        check_solid(&topo, solid, ORIGIN, 1., 0.75 * PI);
    }
}

#[test]
fn skew_arc_keeps_the_directed_trim_and_its_complement_out() {
    for (span, forward) in [(PI, false), (-PI, true), (1.5 * PI, false)] {
        let mut topo = Topology::new();
        let circle = Circle3D::new(ORIGIN, Z, 1.).unwrap();
        let start = 0.35;
        let end = start + span;
        let a = topo.add_vertex(Vertex::new(circle.evaluate(start), 1e-7));
        let b = topo.add_vertex(Vertex::new(circle.evaluate(end), 1e-7));
        let mut arc = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
        arc.set_trim(Some((start, end)));
        let edges = vec![
            OrientedEdge::new(topo.add_edge(arc), forward),
            OrientedEdge::new(topo.add_edge(Edge::new(b, a, EdgeCurve::Line)), forward),
        ];
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        let profile = make_planar_face_from_wire(&mut topo, wire).unwrap();
        let solid = extrude(&mut topo, profile, SKEW, 1.).unwrap();
        let faces = solid_faces(&topo, solid).unwrap();
        let face = faces
            .iter()
            .map(|&id| topo.face(id).unwrap())
            .find(|f| matches!(f.surface(), FaceSurface::Nurbs(_)))
            .unwrap();
        check_wall(face, ORIGIN, Z, SKEW, 1., false);
        for v in [0., 0.5, 1.] {
            let top = face.surface().evaluate(1., v).unwrap();
            assert!((top - circle.evaluate(start + span * v) - SKEW).length() < 1e-12);
        }
        check_solid(&topo, solid, ORIGIN, 1., 0.5 * (span - span.sin()).abs());
    }
}

#[test]
fn recognized_spline_circle_retains_its_own_skew_carrier() {
    let mut topo = Topology::new();
    let circle = Circle3D::new(ORIGIN, Z, 1.).unwrap();
    let rim = remus_geometry::convert::circle_to_nurbs(&circle, 0., TAU).unwrap();
    // Elevation keeps this on the recognition path after the quadratic
    // profile normalization pass.
    let cubic = curve_degree_elevate(&rim, 1).unwrap();
    let v = topo.add_vertex(Vertex::new(circle.evaluate(0.), 1e-7));
    let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(cubic.clone()));
    edge.set_trim(Some(cubic.domain()));
    let edge = topo.add_edge(edge);
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    let profile = make_planar_face_from_wire(&mut topo, wire).unwrap();
    let solid = extrude(&mut topo, profile, SKEW, 1.).unwrap();
    let faces = solid_faces(&topo, solid).unwrap();
    let face = faces
        .iter()
        .map(|&id| topo.face(id).unwrap())
        .find(|f| matches!(f.surface(), FaceSurface::Nurbs(_)))
        .unwrap();
    check_wall(face, ORIGIN, Z, SKEW, 1., false);
    let FaceSurface::Nurbs(wall) = face.surface() else {
        unreachable!()
    };
    assert_eq!(wall.degree_v(), 3);
    assert_eq!(wall.control_points()[0], cubic.control_points());
    check_solid(&topo, solid, ORIGIN, 1., PI);
}

#[test]
fn axial_circles_stay_cylinders_and_flat_sweeps_roll_back() {
    let mut topo = Topology::new();
    let wire = ring(&mut topo, ORIGIN, Z, 1., true);
    let profile = make_planar_face_from_wire(&mut topo, wire).unwrap();
    for distance in [1., -1.] {
        let solid = extrude(&mut topo, profile, Z, distance).unwrap();
        assert!(
            solid_faces(&topo, solid)
                .unwrap()
                .iter()
                .any(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Cylinder(_)))
        );
        check_solid(&topo, solid, ORIGIN, 1., PI);
    }
    let counts = |t: &Topology| {
        (
            t.num_vertices(),
            t.num_edges(),
            t.num_wires(),
            t.num_faces(),
            t.num_shells(),
            t.num_solids(),
            t.journal().len(),
        )
    };
    let before = counts(&topo);
    for height in [0., 1e-9] {
        let result = extrude_journaled(&mut topo, profile, Vec3::new(1., 0., height), 1.);
        assert!(matches!(
            result,
            Err(OperationsError::Unsupported {
                operation: "extrude",
                ..
            })
        ));
        assert_eq!(counts(&topo), before);
    }
}

fn cubic_circle(center: Point3, normal: Vec3) -> remus_math::nurbs::NurbsCurve {
    let circle = Circle3D::new(center, normal, 1.).unwrap();
    let quadratic = remus_geometry::convert::circle_to_nurbs(&circle, 0., TAU).unwrap();
    curve_degree_elevate(&quadratic, 1).unwrap()
}

fn placed_profile(topo: &mut Topology, normal: Vec3) -> remus_topology::FaceId {
    let center = Point3::new(1e5, -2e5, 3e5);
    let cubic = cubic_circle(center, normal);
    let v = topo.add_vertex(Vertex::new(cubic.evaluate(0.), 1e-7));
    let domain = cubic.domain();
    let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(cubic));
    edge.set_trim(Some(domain));
    let edge = topo.add_edge(edge);
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal,
            d: normal.dot(center - ORIGIN),
        },
    ))
}

#[test]
fn placed_cubic_circle_refuses_coplanar_sweeps() {
    let mut topo = Topology::new();
    let normal = Vec3::new(1., 2., 3.).normalize().unwrap();
    let profile = placed_profile(&mut topo, normal);
    let before = format!("{:?}", topo.image_view());
    for sign in [1., -1.] {
        let flat = Vec3::new(20000., -10000., 0.);
        for journaled in [false, true] {
            let result = if journaled {
                extrude_journaled(&mut topo, profile, flat, sign).map(|op| op.solid)
            } else {
                extrude(&mut topo, profile, flat, sign)
            };
            assert!(
                matches!(
                    result,
                    Err(OperationsError::Unsupported {
                        operation: "extrude",
                        ..
                    })
                ),
                "{result:?}"
            );
            assert_eq!(format!("{:?}", topo.image_view()), before);
        }
    }
}

#[test]
fn placed_cubic_circle_preserves_axial_cylinders() {
    let mut topo = Topology::new();
    let normal = Vec3::new(1., 2., 3.).normalize().unwrap();
    let profile = placed_profile(&mut topo, normal);
    for sign in [1., -1.] {
        let solid = extrude(&mut topo, profile, normal, sign).unwrap();
        assert!(
            solid_faces(&topo, solid)
                .unwrap()
                .iter()
                .any(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Cylinder(_)))
        );
    }
}

#[test]
fn shifted_cubic_arc_keeps_both_trim_endpoints() {
    let cubic = cubic_circle(ORIGIN, Z);
    for shift in [1e12, 0., -1e12] {
        let rim = remus_math::nurbs::NurbsCurve::new(
            3,
            cubic.knots().iter().map(|k| k + shift).collect(),
            cubic.control_points().to_vec(),
            cubic.weights().to_vec(),
        )
        .unwrap();
        let (lo, hi) = (shift + 1. / 128., shift + 5. / 8.);
        for (start, end, forward) in [
            (lo, hi, true),
            (hi, lo, true),
            (lo, hi, false),
            (lo, shift + 1. - 1. / 128., true),
        ] {
            let mut topo = Topology::new();
            let a = topo.add_vertex(Vertex::new(rim.evaluate(start), 1e-7));
            let b = topo.add_vertex(Vertex::new(rim.evaluate(end), 1e-7));
            let mut arc = Edge::new(a, b, EdgeCurve::NurbsCurve(rim.clone()));
            arc.set_trim(Some((start, end)));
            let edges = vec![
                OrientedEdge::new(topo.add_edge(arc), forward),
                OrientedEdge::new(topo.add_edge(Edge::new(b, a, EdgeCurve::Line)), forward),
            ];
            let wire = topo.add_wire(Wire::new(edges, true).unwrap());
            let profile = make_planar_face_from_wire(&mut topo, wire).unwrap();
            let solid = extrude(&mut topo, profile, SKEW, 1.).unwrap();
            let wall = solid_faces(&topo, solid)
                .unwrap()
                .into_iter()
                .find_map(|id| match topo.face(id).unwrap().surface() {
                    FaceSurface::Nurbs(wall) => Some(wall),
                    _ => None,
                })
                .unwrap();
            let (v0, v1) = wall.domain_v();
            for (v, t) in [(v0, start), (v1, end)] {
                for u in [0., 1.] {
                    let gap = (wall.evaluate(u, v) - rim.evaluate(t) - SKEW * u).length();
                    assert!(gap < 1e-12, "{gap} at {v} vs {t}");
                }
            }
            assert_eq!((v0, v1), (start.min(end), start.max(end)));
        }
    }
}

#[test]
fn shallow_circle_mesh_has_outward_triangles_and_directed_closure() {
    for forward in [false, true] {
        for (seam, span) in [(0.37, TAU), (0., TAU), (2.1, TAU), (0.37, -TAU)] {
            for height in [0.01, -0.01, 0.005, 0.02] {
                let mut topo = Topology::new();
                let circle = Circle3D::new(ORIGIN, Z, 1.).unwrap();
                let v = topo.add_vertex(Vertex::new(circle.evaluate(seam), 1e-7));
                let mut edge = Edge::new(v, v, EdgeCurve::Circle(circle));
                edge.set_trim(Some((seam, seam + span)));
                let edge = topo.add_edge(edge);
                let wire =
                    topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap());
                let profile = make_planar_face_from_wire(&mut topo, wire).unwrap();
                let offset = Vec3::new(1., 0., height);
                let solid = extrude(&mut topo, profile, offset, 1.).unwrap();
                let mesh = tessellate_solid(&topo, solid, 0.002).unwrap();
                let mut balance = std::collections::BTreeMap::new();
                let mut inward = 0;
                for tri in mesh.indices.chunks_exact(3) {
                    let [a, b, c] = [0, 1, 2].map(|i| mesh.positions[tri[i] as usize] - ORIGIN);
                    if a.z().to_bits() != b.z().to_bits() || a.z().to_bits() != c.z().to_bits() {
                        let p = (a + b + c) * (1. / 3.);
                        let radial = p - offset * (p.z() / height);
                        if (b - a).cross(c - a).dot(radial) <= 0. {
                            inward += 1;
                        }
                    }
                    for (x, y) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
                        *balance.entry((x.min(y), x.max(y))).or_insert(0) +=
                            if x < y { 1 } else { -1 };
                    }
                }
                let open = balance.values().filter(|&&n| n != 0).count();
                assert_eq!((inward, open), (0, 0), "{forward} {seam} {height}");
                check_solid(&topo, solid, ORIGIN, 1., PI * height.abs());
            }
        }
    }
}

fn split_ring(topo: &mut Topology, radius: f64, forward: bool) -> WireId {
    let circle = Circle3D::new(ORIGIN, Z, radius).unwrap();
    let [a, b] = [0., PI].map(|t| topo.add_vertex(Vertex::new(circle.evaluate(t), 1e-7)));
    let edges = [(a, b, 0., PI), (b, a, PI, TAU)].map(|(v, w, start, end)| {
        let mut arc = Edge::new(v, w, EdgeCurve::Circle(circle.clone()));
        arc.set_trim(Some((start, end)));
        OrientedEdge::new(topo.add_edge(arc), forward)
    });
    topo.add_wire(Wire::new(edges.to_vec(), true).unwrap())
}

fn check_annulus(radius: f64, offset: Vec3, split: bool) {
    for forward in [true, false] {
        for sign in [1., -1.] {
            let mut topo = Topology::new();
            let outer = ring(&mut topo, ORIGIN, Z, radius, true);
            let inner = if split {
                split_ring(&mut topo, radius * 0.5, forward)
            } else {
                ring(&mut topo, ORIGIN, Z, radius * 0.5, forward)
            };
            let profile = topo.add_face(Face::new(
                outer,
                vec![inner],
                FaceSurface::Plane { normal: Z, d: 0. },
            ));
            let solid = extrude(&mut topo, profile, offset, sign).unwrap();
            let report = validate_solid(&topo, solid).unwrap();
            assert!(report.is_valid(), "{forward} {sign} {report:?}");
            let walls = solid_faces(&topo, solid)
                .unwrap()
                .into_iter()
                .filter(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Nurbs(_)))
                .count();
            assert_eq!(
                walls,
                if offset == Z {
                    0
                } else if split {
                    3
                } else {
                    2
                }
            );
            check_solid(
                &topo,
                solid,
                ORIGIN,
                radius,
                0.75 * PI * radius * radius * offset.z().abs(),
            );
        }
    }
}

#[test]
fn split_annulus_orients_both_cap_holes() {
    check_annulus(1., SKEW, true);
    check_annulus(1., Z, true);
    check_annulus(1., Z, false);
}

#[test]
fn large_annulus_resolves_sub_angular_tilt() {
    for split in [false, true] {
        check_annulus(1e6, Vec3::new(5e-7, 0., 1e6), split);
    }
}

#[test]
fn nested_split_annulus_keeps_the_island() {
    for sign in [1., -1.] {
        let mut topo = Topology::new();
        let outer = ring(&mut topo, ORIGIN, Z, 1., true);
        let hole = split_ring(&mut topo, 0.5, true);
        let island = ring(&mut topo, ORIGIN, Z, 0.25, false);
        let profile = topo.add_face(Face::new(
            outer,
            vec![hole, island],
            FaceSurface::Plane { normal: Z, d: 0. },
        ));
        let solid = extrude(&mut topo, profile, SKEW, sign).unwrap();
        check_solid(&topo, solid, ORIGIN, 1., PI * (1. - 0.25 + 0.0625));
    }
}

/// Move the loft's shared seam and optionally reverse the storage of
/// either full turn. Flip both incident uses so the boundary is unchanged.
fn loft_with_rim_storage(seam: f64, reverse: [bool; 2]) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let profiles = [(ORIGIN, 1.), (Point3::new(0.2, 0., 1.), 0.8)].map(|(center, radius)| {
        let wire = ring(&mut topo, center, Z, radius, true);
        make_planar_face_from_wire(&mut topo, wire).unwrap()
    });
    let solid = remus_operations::loft::loft(&mut topo, &profiles).unwrap();
    let mut rims = 0;
    for id in remus_topology::explorer::solid_edges(&topo, solid).unwrap() {
        let edge = topo.edge(id).unwrap();
        let EdgeCurve::Circle(circle) = edge.curve() else {
            continue;
        };
        rims += 1;
        let reversed = reverse[usize::from(circle.center().z() > 0.)];
        let vertex = edge.start();
        let point = circle.evaluate(seam);
        topo.vertex_mut(vertex).unwrap().set_point(point);
        let range = if reversed {
            (seam + TAU, seam)
        } else {
            (seam, seam + TAU)
        };
        topo.edge_mut(id).unwrap().set_trim(Some(range));
        if reversed {
            let mut uses = 0;
            for fid in solid_faces(&topo, solid).unwrap() {
                let wire_id = topo.face(fid).unwrap().outer_wire();
                let mut wire = topo.wire(wire_id).unwrap().clone();
                if let Some(oe) = wire.edges_mut().iter_mut().find(|oe| oe.edge() == id) {
                    *oe = OrientedEdge::new(id, !oe.is_forward());
                    topo.replace_boundary_wire(wire_id, wire).unwrap();
                    uses += 1;
                }
            }
            assert_eq!(uses, 2);
        }
    }
    assert_eq!(rims, 2);
    (topo, solid)
}

// Multiplying an entire row by a constant reparameterizes each straight
// generator without changing the section circles or their outward normals.
fn scale_loft_rows(topo: &mut Topology, solid: SolidId, factors: [f64; 2], shift: f64) {
    for id in solid_faces(topo, solid).unwrap() {
        let FaceSurface::Nurbs(s) = topo.face(id).unwrap().surface() else {
            continue;
        };
        let mut weights = s.weights().to_vec();
        for (row, factor) in weights.iter_mut().zip(factors) {
            for weight in row {
                *weight *= factor;
            }
        }
        let reparameterized = remus_math::nurbs::NurbsSurface::new(
            s.degree_u(),
            s.degree_v(),
            s.knots_u().to_vec(),
            s.knots_v().iter().map(|k| k + shift).collect(),
            s.control_points().to_vec(),
            weights,
        )
        .unwrap();
        for (&k, &shifted) in s.knots_v().iter().zip(reparameterized.knots_v()) {
            assert_eq!((shifted - shift).to_bits(), k.to_bits());
        }
        topo.face_mut(id)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(reparameterized));
        return;
    }
    panic!("missing loft band")
}

// Only the stored trim changes. Keep the seam vertex and the carrier fixed.
fn offset_lower_trim(topo: &mut Topology, solid: SolidId, delta: f64, tolerance: f64) {
    for id in remus_topology::explorer::solid_edges(topo, solid).unwrap() {
        let edge = topo.edge_mut(id).unwrap();
        let EdgeCurve::Circle(circle) = edge.curve() else {
            continue;
        };
        if circle.center().z() > 0. {
            continue;
        }
        let offset = Circle3D::with_axes(
            circle.center(),
            circle.normal(),
            circle.radius() + delta,
            circle.u_axis(),
            circle.v_axis(),
        )
        .unwrap();
        let trim = edge.trim();
        edge.set_curve(EdgeCurve::Circle(offset));
        edge.set_trim(trim);
        edge.set_tolerance(Some(tolerance)).unwrap();
        let vertex = edge.start();
        if delta != 0. {
            topo.vertex_mut(vertex)
                .unwrap()
                .set_tolerance(tolerance)
                .unwrap();
        }
        return;
    }
    panic!("missing lower trim")
}

fn check_tapered_loft(seam: f64, factors: Option<[f64; 2]>) {
    check_loft_variant(seam, factors, 0., None);
}

fn check_loft_variant(
    seam: f64,
    factors: Option<[f64; 2]>,
    shift: f64,
    offset_trim: Option<(f64, f64)>,
) {
    let expected = PI * (1. + 0.8 + 0.64) / 3.;
    let deflection = 0.002;
    let mut control = None;
    for reverse in [[false, false], [false, true], [true, false], [true, true]] {
        let (mut topo, solid) = loft_with_rim_storage(seam, reverse);
        if let Some(weights) = factors {
            scale_loft_rows(&mut topo, solid, weights, shift);
        }
        if let Some((delta, tol)) = offset_trim {
            offset_lower_trim(&mut topo, solid, delta, tol);
        }
        let report = validate_solid(&topo, solid).unwrap();
        assert!(report.is_valid(), "{report:?}");
        let volume = solid_volume(&topo, solid, deflection).unwrap();
        let mesh = tessellate_solid(&topo, solid, deflection).unwrap();
        let census = remus_operations::tessellate::edge_census(&mesh);
        let mut inward = 0;
        let mut lower_gap = 0_f64;
        let mut signed = 0.;
        let mut gap = 0_f64;
        for tri in mesh.indices.chunks_exact(3) {
            let [a, b, c] = [0, 1, 2].map(|i| mesh.positions[tri[i] as usize] - ORIGIN);
            signed += a.dot(b.cross(c)) / 6.;
            if a.z().to_bits() != b.z().to_bits() || a.z().to_bits() != c.z().to_bits() {
                for (x, y) in [(a, b), (b, c), (c, a)] {
                    if x.z() == 0. && y.z() == 0. {
                        lower_gap = lower_gap.max((1. - ((x + y) * 0.5).length()).abs());
                    }
                }
                let p = (a + b + c) * (1. / 3.);
                let radial = p - Vec3::new(0.2, 0., 1.) * p.z();
                gap = gap.max((radial.length() - (1. - 0.2 * p.z())).abs());
                if (b - a).cross(c - a).dot(radial) <= 0. {
                    inward += 1;
                }
            }
        }
        let case = format!(
            "seam {seam}, reversed {reverse:?}, weights {factors:?}, shift {shift}, offset {offset_trim:?}, lower gap {lower_gap}, volume {volume}, mesh {signed}, gap {gap}"
        );
        assert_eq!(
            (inward, census.boundary_edges, census.non_manifold_edges),
            (0, 0, 0),
            "{case}"
        );
        if factors.is_some() {
            // Ensure the test connects different rim counts through interior
            // rows, rather than only stitching the two boundary pools.
            let count_at = |z: f64| {
                mesh.positions
                    .iter()
                    .filter(|p| p.z().to_bits() == z.to_bits())
                    .count()
            };
            let (lower, upper) = (count_at(0.), count_at(1.));
            if let Some((delta, _)) = offset_trim
                && delta < 0.
            {
                // Every lower sample except the authoritative seam stays
                // on the stored trim, shared between the wall and the cap.
                let on_trim = mesh
                    .positions
                    .iter()
                    .filter(|p| {
                        p.z() == 0. && (((**p - ORIGIN).length() - (1. + delta)).abs() < 1e-12)
                    })
                    .count();
                assert_eq!(on_trim, lower - 1, "{case}");
            }
            assert_ne!(lower, upper);
            assert!(mesh.positions.len() > lower + upper);
        }
        assert!(lower_gap <= deflection, "{case}");
        assert!(gap <= deflection, "{case}");
        // Integrate the area change from expanding every section by the
        // deflection. The mean radius is 0.9 and the height is one.
        let bound = PI * deflection * (1.8 + deflection);
        let reference = control.get_or_insert([volume, signed]);
        for (v, ordinary) in [volume, signed].into_iter().zip(*reference) {
            assert!((v - expected).abs() <= bound, "{case}");
            assert!((v - ordinary).abs() < 1e-12, "{case} vs {ordinary}");
        }
    }
}

#[test]
fn tapered_loft_aligns_reversed_rim_pools() {
    check_tapered_loft(0., None);
}

#[test]
fn tapered_loft_aligns_reversed_rim_pools_at_a_shifted_seam() {
    check_tapered_loft(0.37, None);
}

#[test]
fn weighted_loft_aligns_rims_with_interior_rows() {
    for factors in [[1., 2.], [3., 1.]] {
        check_tapered_loft(0., Some(factors));
    }
}

#[test]
fn weighted_loft_aligns_shifted_seam_with_interior_rows() {
    for factors in [[1., 2.], [3., 1.]] {
        check_tapered_loft(0.37, Some(factors));
    }
}

#[test]
fn weighted_loft_recovers_stations_at_far_knot_origins() {
    for seam in [0., 0.37] {
        for shift in [1e9, -1e9] {
            check_loft_variant(seam, Some([1.25, 1.]), shift, None);
        }
    }
}

#[test]
fn weighted_loft_recovers_stations_within_trim_tolerance() {
    for seam in [0., 0.37] {
        for shift in [0., 1e9] {
            check_loft_variant(seam, Some([1.25, 1.]), shift, Some((5e-7, 1e-6)));
        }
    }
}

#[test]
fn weighted_loft_exact_rim_with_roundoff_scale_tolerance() {
    for seam in [0.37, 0.] {
        for shift in [0., 1e9] {
            check_loft_variant(seam, Some([1., 1.25]), shift, Some((0., 5e-16)));
        }
    }
}

#[test]
fn weighted_loft_inset_rim_budget_includes_chord_sag() {
    for seam in [0., 0.37] {
        for shift in [0., 1e9] {
            check_loft_variant(seam, Some([1., 1.25]), shift, Some((-0.0018, 0.0019)));
        }
    }
}

#[test]
fn inset_loft_rim_respects_the_shared_sampling_limit() {
    let (mut topo, solid) = loft_with_rim_storage(0., [false; 2]);
    scale_loft_rows(&mut topo, solid, [1., 1.25], 0.);
    offset_lower_trim(&mut topo, solid, -0.0018, 0.0019);
    // The remaining 1e-10 would require over 200,000 segments.
    assert!(matches!(
        tessellate_solid(&topo, solid, 0.0018 + 1e-10),
        Err(OperationsError::InvalidInput { .. })
    ));
    let mesh = tessellate_solid(&topo, solid, 0.002).unwrap();
    assert!(is_watertight(&mesh));
}

#[test]
fn inset_loft_at_volume_resolution_uses_the_common_disk_boundary() {
    let (mut topo, solid) = loft_with_rim_storage(0.37, [true, false]);
    scale_loft_rows(&mut topo, solid, [1., 1.25], 1e9);
    offset_lower_trim(&mut topo, solid, -0.0018, 0.0019);
    // The volume clamp for this fixture is smaller than the model gap.
    // The two carriers intersect at radius 1, through the fixed seam.
    let fine = tessellate_solid(&topo, solid, 1. / 8192.).unwrap();
    assert!(is_watertight(&fine));
    let mut count = 0;
    for &p in &fine.positions {
        if p.z() == 0. {
            count += 1;
            assert!(((p - ORIGIN).length() - 1.).abs() < 1e-12);
        }
    }
    assert!(count > 150);
    // Neither sampling choice edits the trim or relaxes its tolerance.
    let coarse = tessellate_solid(&topo, solid, 0.002).unwrap();
    assert!(
        coarse
            .positions
            .iter()
            .any(|&p| p.z() == 0. && ((p - ORIGIN).length() - 0.9982).abs() < 1e-12)
    );
}

// Directed closure alone cannot detect an overlapping cap fan. Measure all
// three face orientations and the signed volume about the translated origin.
fn check_refined_rim(
    delta: f64,
    deflection: f64,
    shift: f64,
    seam: f64,
    reverse: [bool; 2],
) -> usize {
    let (topo, solid) = placed_rim(delta, shift, seam, reverse, None);
    let chords = check_rim_mesh(&topo, solid, deflection, shift);
    let volume = solid_volume(&topo, solid, deflection).unwrap();
    let exact = PI * (1. + 0.8 + 0.64) / 3.;
    assert!((volume - exact).abs() < 0.001, "{volume} vs {exact}");
    chords
}

fn placed_rim(
    delta: f64,
    shift: f64,
    seam: f64,
    reverse: [bool; 2],
    inset_pin: Option<(f64, Option<f64>)>,
) -> (Topology, SolidId) {
    weighted_placed_rim(delta, shift, seam, reverse, inset_pin, 1.25)
}

fn weighted_placed_rim(
    delta: f64,
    shift: f64,
    seam: f64,
    reverse: [bool; 2],
    inset_pin: Option<(f64, Option<f64>)>,
    factor: f64,
) -> (Topology, SolidId) {
    let (mut topo, solid) = loft_with_rim_storage(seam, reverse);
    scale_loft_rows(&mut topo, solid, [1., factor], 0.);
    offset_lower_trim(&mut topo, solid, delta, 0.0019);
    if let Some((inset, tol)) = inset_pin {
        for id in remus_topology::explorer::solid_edges(&topo, solid).unwrap() {
            let edge = topo.edge_mut(id).unwrap();
            if let EdgeCurve::Circle(c) = edge.curve()
                && c.center().z() == 0.
            {
                edge.set_tolerance(tol).unwrap();
                let vertex = edge.start();
                let v = topo.vertex_mut(vertex).unwrap();
                v.set_point(ORIGIN + (v.point() - ORIGIN) * (1. - inset));
                break;
            }
        }
    }
    if shift != 0. {
        remus_operations::transform::transform_solid(
            &mut topo,
            solid,
            &remus_math::mat::Mat4::translation(shift, shift, 0.),
        )
        .unwrap();
    }
    (topo, solid)
}

fn check_rim_mesh(topo: &Topology, solid: SolidId, deflection: f64, shift: f64) -> usize {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{report:?}");
    let mesh = tessellate_solid(topo, solid, deflection).unwrap();
    assert_rim_mesh(topo, solid, deflection, shift, &mesh)
}

fn assert_rim_mesh(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    shift: f64,
    mesh: &TriangleMesh,
) -> usize {
    let center = Point3::new(shift, shift, 0.);
    for vertex in remus_topology::explorer::solid_vertices(topo, solid).unwrap() {
        let seam_point = topo.vertex(vertex).unwrap().point();
        assert!(
            mesh.indices
                .iter()
                .any(|&i| mesh.positions[i as usize] == seam_point)
        );
    }
    let census = remus_operations::tessellate::edge_census(mesh);
    assert_eq!((census.boundary_edges, census.non_manifold_edges), (0, 0));
    let mut signed = 0.;
    let mut inverted = [0; 3];
    let mut counts = [0; 3];
    let mut chord_gap = 0_f64;
    let mut midpoint_gap = 0_f64;
    let mut chords = 0;
    for tri in mesh.indices.chunks_exact(3) {
        let [a, b, c] = [0, 1, 2].map(|i| mesh.positions[tri[i] as usize] - center);
        let normal = (b - a).cross(c - a);
        signed += a.dot(b.cross(c)) / 6.;
        let (face, out) =
            if a.z().to_bits() == b.z().to_bits() && a.z().to_bits() == c.z().to_bits() {
                if a.z() == 0. { (0, -Z) } else { (1, Z) }
            } else {
                for (x, y) in [(a, b), (b, c), (c, a)] {
                    if x.z().to_bits() == y.z().to_bits()
                        && (x.z() == 0. || x.z().to_bits() == 1_f64.to_bits())
                    {
                        chords += usize::from(x.z() == 0.);
                        let axis = Vec3::new(0.2, 0., 1.) * x.z();
                        let radius = 1. - 0.2 * x.z();
                        let start = x - axis;
                        let step = y - x;
                        // The pinned seam changes the minimum-radius station.
                        // Check the whole chord, including both endpoints.
                        let t = (-start.dot(step) / step.length_squared()).clamp(0., 1.);
                        let gap = |f| ((start + step * f).length() - radius).abs();
                        chord_gap = chord_gap.max(gap(0.)).max(gap(1.)).max(gap(t));
                        midpoint_gap = midpoint_gap.max(gap(0.5));
                    }
                }
                let p = (a + b + c) * (1. / 3.);
                (2, p - Vec3::new(0.2, 0., 1.) * p.z())
            };
        counts[face] += 1;
        inverted[face] += usize::from(normal.dot(out) <= 0.);
    }
    let case = format!(
        "at {shift}, d={deflection}, chords={chords}, gap={chord_gap}, mid={midpoint_gap}, mesh={signed}, inverted={inverted:?}"
    );
    assert_eq!(inverted, [0; 3], "{case}");
    assert!(counts.into_iter().all(|n| n > 0), "{case}");
    assert!(
        chords > 0 && chord_gap <= deflection && midpoint_gap <= deflection,
        "{case}"
    );
    let exact = PI * (1. + 0.8 + 0.64) / 3.;
    assert!(
        (signed - exact).abs() <= PI * deflection * (1.8 + deflection),
        "{case}"
    );
    chords
}

#[test]
fn refined_rim_outward_offset_and_sag_have_opposite_signs() {
    let n = check_refined_rim(0.0018, 0.001_800_000_1, 0., 0., [false; 2]);
    assert_eq!(n, 53);
    for reverse in [[true, false], [false, true], [true, true]] {
        assert_eq!(
            check_refined_rim(0.00179, 0.001_800_000_1, 0., 0.37, reverse),
            53
        );
    }
}

#[test]
fn refined_rim_translated_inset_has_outward_caps() {
    use remus_operations::tessellate::{
        disable_face_mesh_cache, disable_mesh_reuse, enable_face_mesh_cache, enable_mesh_reuse,
        face_mesh_cache_stats, mesh_reuse_stats,
    };
    enable_mesh_reuse();
    enable_face_mesh_cache();
    for (shift, seam, reverse) in [
        (1_000_000.1, 0., [false; 2]),
        (-1_000_000.1, 0.37, [true, false]),
        (1_000_000.1, 0.37, [false, true]),
        (0., 0.37, [true; 2]),
    ] {
        for _ in 0..2 {
            assert_eq!(check_refined_rim(-0.0018, 0.002, shift, seam, reverse), 158);
        }
    }
    assert!(mesh_reuse_stats().unwrap().boundary_hits >= 4);
    assert!(face_mesh_cache_stats().unwrap().exact_hits >= 4);
    disable_face_mesh_cache();
    disable_mesh_reuse();
}

#[test]
fn refined_rim_rounding_at_a_segment_threshold() {
    let d = 0.003_170_465_245_426_149_f64;
    for request in [d, d.next_down(), d.next_up(), d.next_up().next_up()] {
        let n = check_refined_rim(-0.0018, request, 0., 0., [false; 2]);
        assert!((60..=61).contains(&n));
        let sag = |count: usize| 2. * (PI / (2. * count as f64)).sin().powi(2);
        let budget = request - (1. - 0.9982);
        assert!(sag(n) <= budget && sag(n - 1) > budget);
    }
}

#[test]
fn refined_rim_at_the_outward_deflection_limit() {
    let d = 1.0018_f64 - 1.;
    for (seam, reverse) in [(0., [false; 2]), (0.37, [true, false]), (0.37, [true; 2])] {
        for shift in [0., 1e8] {
            // At the far placement even the larger request has less
            // headroom than one coordinate ulp. At the origin it fits.
            for request in [d.next_down(), d, d.next_up(), 0.001_800_000_1] {
                assert_eq!(check_refined_rim(0.0018, request, shift, seam, reverse), 53);
            }
        }
    }
}

#[test]
fn refined_rim_with_displaced_pin() {
    for shift in [1e8, -1e8] {
        let tight = Some(1.01e-5);
        for (delta, pin, tolerance) in [
            (1e-5, 0.00014, tight),
            (1e-5, 0.00014, Some(1.09e-5)),
            (1e-5, 0.00014, None),
            (1e-5, -0.00014, tight),
            (-1e-5, 0.00014, tight),
            (-1e-5, -0.00014, tight),
        ] {
            let (topo, solid) =
                placed_rim(delta, shift, 0.37, [true, false], Some((pin, tolerance)));
            assert_eq!(check_rim_mesh(&topo, solid, 0.0002, shift), 287);
        }
        // The 0.00014 pin is outside the volume clamp. Verify a pin that
        // both the display mesh and the finer volume mesh can retain.
        let (topo, solid) = placed_rim(1e-5, shift, 0.37, [true, false], Some((0.0001, tight)));
        let fine = 1. / 8192.;
        check_rim_mesh(&topo, solid, fine, shift);
        let volume = solid_volume(&topo, solid, 0.0002).unwrap();
        assert!(
            (volume - PI * (1. + 0.8 + 0.64) / 3.).abs() < 0.001,
            "{volume}"
        );
    }
}

#[test]
fn refined_rim_after_coordinate_rounding() {
    let delta = 0.000_160_157_877_512_334_68;
    let d = 0.000_161_157_877_512_287_f64;
    for shift in [1e9, -1e9] {
        // The ideal 175-segment polygon fits. Its stored chords do not.
        for request in [d, d.next_down(), d.next_up()] {
            assert_eq!(
                check_refined_rim(delta, request, shift, 0., [true, false]),
                176
            );
        }
        // An inset of the same magnitude leaves only 1e-6 for sag.
        check_refined_rim(-delta, d, shift, 0., [true, false]);
    }
}

fn check_rim_choice(
    shift: f64,
    seam: f64,
    delta: f64,
    inset: f64,
    tolerance: f64,
    deflection: f64,
) -> usize {
    let (mut topo, solid) = placed_rim(
        delta,
        shift,
        seam,
        [true, false],
        Some((inset, Some(tolerance))),
    );
    for id in remus_topology::explorer::solid_vertices(&topo, solid).unwrap() {
        topo.vertex_mut(id).unwrap().set_tolerance(0.0019).unwrap();
    }
    check_rim_mesh(&topo, solid, deflection, shift)
}

#[test]
fn refined_rim_keeps_a_projectable_chain() {
    let delta = 0.000_144_281_897_955_123_03;
    let pin = 0.000_029_886_189_713_466_787;
    let d = 0.000_144_283_073_817_831_47_f64;
    let shift = 1e7_f64;
    // The 209-chord refinement meets the radial bound but a rounded
    // surface evaluation exceeds d. All 185 original stations fit.
    for request in [d, d.next_down(), d.next_up()] {
        assert_eq!(
            check_rim_choice(shift, 0.37, delta, pin, 0.0019, request),
            185
        );
    }
    for inset in [0., -pin] {
        check_rim_choice(shift, 0.37, delta, inset, 0.0019, d);
    }
    // Refinement is still usable at the opposite placement or with
    // four more coordinate spacings of headroom.
    check_rim_choice(-shift, 0.37, delta, pin, 0.0019, d);
    check_rim_choice(
        shift,
        0.37,
        delta,
        pin,
        0.0019,
        d + 4. * (shift.next_up() - shift),
    );
}

#[test]
fn refined_rim_checks_outward_pin_before_the_sample_limit() {
    let d = 0.000_139_996_409_416_198_73_f64;
    for shift in [1e8_f64, -1e8] {
        // Charging the outward pin as an inset would spend almost all
        // the budget, even though all 188 original chords fit.
        for request in [
            d,
            d.next_up(),
            d + 1e-10,
            d + 4. * (shift.next_up() - shift),
        ] {
            assert_eq!(
                check_rim_choice(shift, 0., 1e-5, -0.00014, 1.01e-5, request),
                188
            );
        }
    }
}

#[test]
fn refined_rim_keeps_valid_chords_when_resampling_rounds_outside() {
    let d = 0.000_400_007_450_580_552_87_f64;
    for pin in [0.00015, -0.00015] {
        for request in [d, d.next_down(), d.next_up()] {
            assert_eq!(
                check_rim_choice(1e8, 0.37, 0.0004, pin, 0.0019, request),
                112
            );
        }
    }
}

// On each wall triangle radius and centre vary linearly with z. Bound
// outward error at the vertices by convexity and inward error everywhere
// by projecting the three radial vectors onto one common unit direction.
fn wall_radial_bound(mesh: &TriangleMesh, shift: f64) -> f64 {
    let mut bound = 0_f64;
    for tri in mesh.indices.chunks_exact(3) {
        let points =
            [0, 1, 2].map(|i| mesh.positions[tri[i] as usize] - Point3::new(shift, shift, 0.));
        if points
            .iter()
            .all(|p| p.z().to_bits() == points[0].z().to_bits())
        {
            continue;
        }
        let radial = points.map(|p| p - Vec3::new(0.2, 0., 1.) * p.z());
        // Each direction gives a bound for the entire triangle. Try
        // several because the pin can move the worst point off centre.
        let mut inner = f64::INFINITY;
        for (a, b) in [(0, 1), (1, 2), (2, 0)] {
            for j in 0..=32 {
                let dir = (radial[a] + (radial[b] - radial[a]) * (f64::from(j) / 32.))
                    .normalize()
                    .unwrap();
                let mut deficit = 0_f64;
                for (r, p) in radial.into_iter().zip(points) {
                    let radius = 1. - 0.2 * p.z();
                    bound = bound.max(r.length() - radius);
                    deficit = deficit.max(radius - r.dot(dir));
                }
                inner = inner.min(deficit);
            }
        }
        bound = bound.max(inner);
    }
    bound
}

fn transition_loft(factor: f64, tolerance: f64, reverse: [bool; 2]) -> (Topology, SolidId) {
    let (topo, solid) = weighted_placed_rim(
        1e-5,
        1e8,
        0.,
        reverse,
        Some((0.00014, Some(tolerance))),
        factor,
    );
    let report = validate_solid(&topo, solid).unwrap();
    assert!(report.is_valid(), "{report:?}");
    (topo, solid)
}

fn check_transition_mesh(
    topo: &Topology,
    solid: SolidId,
    angle: f64,
    lower: usize,
    interior: usize,
) {
    let d = 0.0002;
    let mesh = tessellate_solid_with_tolerance(topo, solid, d, angle).unwrap();
    assert_eq!(assert_rim_mesh(topo, solid, d, 1e8, &mesh), lower);
    assert_eq!(
        mesh.positions
            .iter()
            .filter(|p| p.z() != 0. && p.z().to_bits() != 1_f64.to_bits())
            .count(),
        interior
    );
    let bound = wall_radial_bound(&mesh, 1e8);
    assert!(bound <= d, "{bound}");
}

#[test]
fn refined_rim_without_interior_stations() {
    use remus_operations::tessellate::{
        disable_face_mesh_cache, disable_mesh_reuse, enable_face_mesh_cache, enable_mesh_reuse,
        face_mesh_cache_stats, mesh_reuse_stats,
    };
    enable_mesh_reuse();
    enable_face_mesh_cache();
    for reverse in [[true, false], [false, true], [true, true], [false, false]] {
        let (topo, solid) = transition_loft(1.0005, 1.00001e-5, reverse);
        // The trim is within deflection. Its projection would miss the
        // edge tolerance at several samples, but this strip uses no feet.
        for angle in [0.03, 0.03, 0.0299, 0.0301] {
            check_transition_mesh(&topo, solid, angle, 287, 0);
        }
    }
    assert!(mesh_reuse_stats().unwrap().boundary_hits >= 4);
    assert!(face_mesh_cache_stats().unwrap().exact_hits >= 4);
    disable_face_mesh_cache();
    disable_mesh_reuse();
}

#[test]
fn refined_rim_checks_the_station_source_across_the_row_transition() {
    for reverse in [[true, false], [false, true], [true, true], [false, false]] {
        let (topo, solid) = transition_loft(1.000_743, 1.00001e-5, reverse);
        check_transition_mesh(&topo, solid, 0.03, 287, 0);

        // One interior row. The 287-chord lower pool fails projection.
        // With equal original counts the upper rim supplies the stations.
        let (topo, solid) = transition_loft(1.00075, 1.00001e-5, reverse);
        check_transition_mesh(&topo, solid, 0.03, 210, 210);
        // At this coarser angle the original chords no longer fit either.
        assert!(matches!(
            tessellate_solid_with_tolerance(&topo, solid, 0.0002, 0.032),
            Err(OperationsError::InvalidInput { .. })
        ));

        // With enough edge tolerance the same refinement supplies the grid.
        let (topo, solid) = transition_loft(1.00075, 1.01e-5, reverse);
        check_transition_mesh(&topo, solid, 0.03, 287, 287);
    }
}

// A cyclic change of the initial coedge leaves the directed wire intact.
fn rotate_wall(topo: &mut Topology, solid: SolidId, rotation: usize) {
    for fid in solid_faces(topo, solid).unwrap() {
        let face = topo.face(fid).unwrap();
        if matches!(face.surface(), FaceSurface::Nurbs(_)) {
            let wid = face.outer_wire();
            let mut wire = topo.wire(wid).unwrap().clone();
            assert_eq!(wire.edges().len(), 4);
            wire.edges_mut().rotate_left(rotation);
            topo.replace_boundary_wire(wid, wire).unwrap();
            let report = validate_solid(topo, solid).unwrap();
            assert!(report.is_valid(), "{report:?}");
            return;
        }
    }
    panic!("missing wall")
}

fn rotated_band(rotation: usize, reversed: [bool; 2], both: bool) -> (Topology, SolidId) {
    let (mut topo, solid) = placed_rim(1e-5, 1e8, 0., reversed, Some((0., Some(1.00001e-5))));
    if both {
        for id in remus_topology::explorer::solid_edges(&topo, solid).unwrap() {
            let edge = topo.edge_mut(id).unwrap();
            if let EdgeCurve::Circle(c) = edge.curve()
                && c.center().z() > 0.
            {
                let offset = Circle3D::with_axes(
                    c.center(),
                    c.normal(),
                    c.radius() + 1e-5,
                    c.u_axis(),
                    c.v_axis(),
                )
                .unwrap();
                let trim = edge.trim();
                edge.set_curve(EdgeCurve::Circle(offset));
                edge.set_trim(trim);
                edge.set_tolerance(Some(1.0004e-5)).unwrap();
            }
        }
    }
    for id in remus_topology::explorer::solid_vertices(&topo, solid).unwrap() {
        topo.vertex_mut(id).unwrap().set_tolerance(0.0019).unwrap();
    }
    rotate_wall(&mut topo, solid, rotation);
    (topo, solid)
}

fn check_rotated_rims(both: bool) {
    use remus_math::compact_sort::CompactSort;
    let (angle, lower, upper) = if both {
        (0.03, 210, 210)
    } else {
        (0.1, 158, 141)
    };
    let d = 0.0002;
    for reversed in [[true, false], [false, true], [false, false], [true, true]] {
        let mut baseline = None;
        for rotation in 0..4 {
            let (topo, solid) = rotated_band(rotation, reversed, both);
            let mesh = tessellate_solid_with_tolerance(&topo, solid, d, angle).unwrap();
            assert_eq!(assert_rim_mesh(&topo, solid, d, 1e8, &mesh), lower);
            assert_eq!(
                mesh.positions
                    .iter()
                    .filter(|p| p.z().to_bits() == 1_f64.to_bits())
                    .count(),
                upper
            );
            let bound = wall_radial_bound(&mesh, 1e8);
            assert!(bound <= d, "{reversed:?} rotation {rotation} bound {bound}");
            // Include interior samples as well as the two complete rims.
            let mut points = mesh
                .positions
                .iter()
                .map(|p| p.0.map(f64::to_bits))
                .collect::<Vec<_>>();
            points.compact_sort_unstable();
            if let Some(expected) = &baseline {
                assert!(expected == &points, "{reversed:?} rotation {rotation}");
            } else {
                baseline = Some(points);
            }
        }
    }
}

#[test]
fn rotated_wall_qualifies_the_denser_rim_after_both_plans() {
    check_rotated_rims(false);
}

#[test]
fn rotated_wall_qualifies_tied_offset_rims_after_both_plans() {
    check_rotated_rims(true);
}

#[test]
fn rotated_wall_preserves_the_station_transition_and_refusal() {
    use remus_operations::tessellate::{
        disable_face_mesh_cache, disable_mesh_reuse, enable_face_mesh_cache, enable_mesh_reuse,
        face_mesh_cache_stats, mesh_reuse_stats,
    };
    enable_mesh_reuse();
    enable_face_mesh_cache();
    for rotation in 0..4 {
        for (factor, lower, interior) in [(1.0005, 287, 0), (1.00075, 210, 210)] {
            let (mut topo, solid) = transition_loft(factor, 1.00001e-5, [true, false]);
            rotate_wall(&mut topo, solid, rotation);
            for _ in 0..2 {
                check_transition_mesh(&topo, solid, 0.03, lower, interior);
            }
            if interior > 0 {
                assert!(matches!(
                    tessellate_solid_with_tolerance(&topo, solid, 0.0002, 0.032),
                    Err(OperationsError::InvalidInput { .. })
                ));
            }
        }
    }
    assert!(mesh_reuse_stats().unwrap().boundary_hits >= 8);
    assert!(face_mesh_cache_stats().unwrap().exact_hits >= 8);
    disable_face_mesh_cache();
    disable_mesh_reuse();
}
