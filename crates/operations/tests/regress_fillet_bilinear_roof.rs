//! A slab whose flat roof is a bilinear spline with straight sides, as a
//! STEP file writes a flat patch, rounded along one roof edge (conformance
//! case `fixture-slab-rounded`).
//!
//! The affine-roof route reads a spline roof that is exactly a plane as its
//! plane, but it took only bicubic nets with spline sides; the bilinear roof
//! went to the walking engine as a curved support, and the round ended on
//! sections square to the edge, its end faces' vertices `0.0995` off their
//! own planes. Held to the closed-form spandrel times the edge's length
//! between the end planes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade_mitered;
use remus_operations::distance::point_to_edge;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::make_height_field;
use remus_operations::tessellate::tessellate_solid;
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// The edge nearest `p`.
fn edge_at(topo: &Topology, solid: SolidId, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for edge in solid_edges(topo, solid).unwrap() {
        let distance = point_to_edge(topo, p, edge).unwrap().distance;
        if distance < best.0 {
            best = (distance, Some(edge));
        }
    }
    best.1.unwrap()
}

/// Valid, with a closed and consistently wound display mesh.
fn assert_sound(topo: &Topology, solid: SolidId, label: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let mesh = tessellate_solid(topo, solid, 1e-2).unwrap();
    let mut uses: BTreeMap<(u32, u32), (u32, i32)> = BTreeMap::new();
    for triangle in mesh.indices.chunks(3) {
        for i in 0..3 {
            let (a, b) = (triangle[i], triangle[(i + 1) % 3]);
            let entry = uses.entry((a.min(b), a.max(b))).or_default();
            entry.0 += 1;
            entry.1 += if a < b { 1 } else { -1 };
        }
    }
    let open = uses
        .values()
        .filter(|&&(n, turn)| n != 2 || turn != 0)
        .count();
    assert_eq!(
        open, 0,
        "{label}: mesh edges not shared by two triangles each way"
    );
}

/// The material a round of radius `r` takes off a straight convex edge whose
/// faces meet at the interior angle `theta`, per unit length.
fn spandrel(r: f64, theta: f64) -> f64 {
    r * r * (1.0 / (theta / 2.0).tan() - (PI - theta) / 2.0)
}

/// A 20 × 20 slab under the plane `z = 5 + x/10 + y/20`.
fn plane_roofed_slab(topo: &mut Topology) -> SolidId {
    let heights: Vec<Vec<f64>> = (0..4)
        .map(|i| {
            (0..4)
                .map(|j| 5.0 + 2.0 * f64::from(i) / 3.0 + f64::from(j) / 3.0)
                .collect()
        })
        .collect();
    let bezier = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    make_height_field(topo, [20.0, 20.0], &bezier, &bezier, &heights).unwrap()
}

/// The slab's spline roof.
fn roof_face(topo: &Topology, slab: SolidId) -> FaceId {
    solid_faces(topo, slab)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
        .unwrap()
}

/// The corners of the slab's roof net, `[u][v]`.
fn roof_corners(topo: &Topology, slab: SolidId) -> Vec<Vec<Point3>> {
    let FaceSurface::Nurbs(net) = topo.face(roof_face(topo, slab)).unwrap().surface() else {
        unreachable!()
    };
    let p = net.control_points();
    let (nu, nv) = (p.len() - 1, p[0].len() - 1);
    vec![vec![p[0][0], p[0][nv]], vec![p[nu][0], p[nu][nv]]]
}

/// A Bézier net of degree `(du, dv)` with unit weights.
fn bezier_net(du: usize, dv: usize, poles: Vec<Vec<Point3>>) -> NurbsSurface {
    let knots = |d: usize| -> Vec<f64> {
        std::iter::repeat_n(0.0, d + 1)
            .chain(std::iter::repeat_n(1.0, d + 1))
            .collect()
    };
    NurbsSurface::new(
        du,
        dv,
        knots(du),
        knots(dv),
        poles,
        vec![vec![1.0; dv + 1]; du + 1],
    )
    .unwrap()
}

/// The slab's roof replaced by `net`, its four sides straight lines with
/// no p-curves, as a STEP file writes a flat patch.
fn replace_roof(topo: &mut Topology, slab: SolidId, net: NurbsSurface) {
    let roof = roof_face(topo, slab);
    let sides: Vec<EdgeId> = topo
        .wire(topo.face(roof).unwrap().outer_wire())
        .unwrap()
        .edges()
        .iter()
        .map(remus_topology::wire::OrientedEdge::edge)
        .collect();
    topo.face_mut(roof)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(net));
    for side in sides {
        let uses: Vec<_> = topo
            .pcurves_for_edge(side)
            .into_iter()
            .map(|(face, forward, _)| (face, forward))
            .collect();
        for (face, forward) in uses {
            topo.remove_pcurve_oriented(side, face, forward).unwrap();
        }
        let edge = topo.edge_mut(side).unwrap();
        edge.set_curve(EdgeCurve::Line);
        edge.set_trim(None);
    }
}

/// The slab's roof written as a STEP file writes a flat patch: one bilinear
/// spline net, its four sides straight lines with no p-curves.
fn as_bilinear_roof(topo: &mut Topology, slab: SolidId) {
    let corners = roof_corners(topo, slab);
    replace_roof(topo, slab, bezier_net(1, 1, corners));
}

/// The closed form of the round along the roof's `y = 0` edge, `√404` long
/// between its end planes.
fn closed_form() -> f64 {
    let side = Vec3::new(0.0, -1.0, 0.0);
    let roof = Vec3::new(-0.1, -0.05, 1.0).normalize().unwrap();
    let theta = PI - side.dot(roof).acos();
    spandrel(1.0, theta) * 404f64.sqrt()
}

/// No face of `solid` is a spline: the roof was read as its plane and the
/// round along a straight edge between planes is a cylinder.
fn read_as_plane(topo: &Topology, solid: SolidId) -> bool {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .all(|f| !matches!(topo.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
}

#[test]
fn bilinear_spline_roof_with_straight_sides_rounds_as_its_plane() {
    let mut topo = Topology::new();
    let slab = plane_roofed_slab(&mut topo);
    as_bilinear_roof(&mut topo, slab);
    let edge = edge_at(&topo, slab, Point3::new(10.0, 0.0, 6.0));
    assert!(matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Line));
    let before = mass_properties(&topo, slab).unwrap().mass;
    let rounded = fillet_cascade_mitered(&mut topo, slab, &[edge], 1.0)
        .unwrap()
        .solid;
    assert_sound(&topo, rounded, "bilinear roof");

    // The side y = 0 (outward −y) meets the roof (outward along
    // (−0.1, −0.05, 1)) along a line of slope 1/10 between the end planes
    // x = 0 and x = 20: the round is a prism √404 long between two parallel
    // planes.
    let want = closed_form();
    let removed = before - mass_properties(&topo, rounded).unwrap().mass;
    assert!(
        (removed - want).abs() <= 1e-9,
        "removed {removed}, closed form {want}"
    );
    // Every vertex of the end faces lies on its own plane.
    for face in solid_faces(&topo, rounded).unwrap() {
        let surface = topo.face(face).unwrap().surface();
        let FaceSurface::Plane { normal, d } = surface else {
            continue;
        };
        if normal.x().abs() < 0.5 {
            continue;
        }
        let wire = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
        for used in wire.edges() {
            let edge = topo.edge(used.edge()).unwrap();
            for vertex in [edge.start(), edge.end()] {
                let p = topo.vertex(vertex).unwrap().point();
                let off = normal.dot(Vec3::new(p.x(), p.y(), p.z())) - d;
                assert!(
                    off.abs() <= 1e-9,
                    "end-face vertex {p:?} {off:e} off its plane"
                );
            }
        }
    }
}

/// The bilinear roof degree-elevated to `(2, 1)` is the same plane, and
/// rounds as it.
#[test]
fn elevated_bilinear_roof_rounds_as_its_plane() {
    let mut topo = Topology::new();
    let slab = plane_roofed_slab(&mut topo);
    let c = roof_corners(&topo, slab);
    let mid = |a: Point3, b: Point3| a + (b - a) * 0.5;
    let poles = vec![
        c[0].clone(),
        vec![mid(c[0][0], c[1][0]), mid(c[0][1], c[1][1])],
        c[1].clone(),
    ];
    replace_roof(&mut topo, slab, bezier_net(2, 1, poles));
    let edge = edge_at(&topo, slab, Point3::new(10.0, 0.0, 6.0));
    let before = mass_properties(&topo, slab).unwrap().mass;
    let rounded = fillet_cascade_mitered(&mut topo, slab, &[edge], 1.0)
        .unwrap()
        .solid;
    assert_sound(&topo, rounded, "elevated roof");
    assert!(read_as_plane(&topo, rounded));
    let removed = before - mass_properties(&topo, rounded).unwrap().mass;
    let want = closed_form();
    assert!(
        (removed - want).abs() <= 1e-9,
        "removed {removed}, closed form {want}"
    );
}

/// A change to the slab's roof.
type Perturb = fn(&mut Topology, SolidId);

/// Roofs that are not exactly an affine plane patch, each by a hair the
/// rounding of a STEP file could leave, are never read as a plane: the
/// round either walks the spline or is refused.
#[test]
fn near_flat_roofs_are_not_read_as_a_plane() {
    let cases: [(&str, Perturb); 4] = [
        // One corner raised: a twist. The corner's vertex tolerance is
        // loosened so the straight sides still reach it, leaving only the
        // net's own reading to decline it.
        ("corner raised 1e-6", |topo, slab| {
            let mut c = roof_corners(topo, slab);
            let raised = c[1][1];
            c[1][1] = raised + Vec3::new(0.0, 0.0, 1e-6);
            replace_roof(topo, slab, bezier_net(1, 1, c));
            for edge in solid_edges(topo, slab).unwrap() {
                let e = topo.edge(edge).unwrap();
                for vertex in [e.start(), e.end()] {
                    if (topo.vertex(vertex).unwrap().point() - raised).length() < 1e-9 {
                        topo.vertex_mut(vertex)
                            .unwrap()
                            .set_tolerance(1e-5)
                            .unwrap();
                    }
                }
            }
        }),
        ("one weight 1.0000001", |topo, slab| {
            let c = roof_corners(topo, slab);
            let net = bezier_net(1, 1, c);
            let mut weights = vec![vec![1.0; 2]; 2];
            weights[1][1] = 1.000_000_1;
            let net = NurbsSurface::new(
                1,
                1,
                net.knots_u().to_vec(),
                net.knots_v().to_vec(),
                net.control_points().to_vec(),
                weights,
            )
            .unwrap();
            replace_roof(topo, slab, net);
        }),
        ("(2, 1) net, middle row lifted 1e-6", |topo, slab| {
            let c = roof_corners(topo, slab);
            let mid = |a: Point3, b: Point3| a + (b - a) * 0.5 + Vec3::new(0.0, 0.0, 1e-6);
            let poles = vec![
                c[0].clone(),
                vec![mid(c[0][0], c[1][0]), mid(c[0][1], c[1][1])],
                c[1].clone(),
            ];
            replace_roof(topo, slab, bezier_net(2, 1, poles));
        }),
        // The whole net slid 1e-3 along its own plane: still an affine
        // patch of the roof's plane, but its corners 1e-3 off the vertices
        // the straight sides end on.
        ("net slid 1e-3 off the sides' corners", |topo, slab| {
            let c = roof_corners(topo, slab);
            let along = (c[1][0] - c[0][0]).normalize().unwrap() * 1e-3;
            let slid = c
                .iter()
                .map(|row| row.iter().map(|&p| p + along).collect())
                .collect();
            replace_roof(topo, slab, bezier_net(1, 1, slid));
        }),
    ];
    for (label, perturb) in cases {
        let mut topo = Topology::new();
        let slab = plane_roofed_slab(&mut topo);
        perturb(&mut topo, slab);
        let edge = edge_at(&topo, slab, Point3::new(10.0, 0.0, 6.0));
        if let Ok(result) = fillet_cascade_mitered(&mut topo, slab, &[edge], 1.0) {
            assert!(
                !read_as_plane(&topo, result.solid),
                "{label}: the roof was read as a plane"
            );
        }
    }
}

/// The bilinear slab moved out and turned about a skew axis rounds to the
/// same closed form.
#[test]
fn placed_bilinear_roof_rounds_as_its_plane() {
    let mut topo = Topology::new();
    let slab = plane_roofed_slab(&mut topo);
    as_bilinear_roof(&mut topo, slab);
    let turn =
        rotation_degrees(Vec3::new(1.0, -2.0, 0.5), 29.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
    let placed = Mat4::translation(1e4, -3e4, 2e4) * turn;
    transform_solid(&mut topo, slab, &placed).unwrap();
    let edge = edge_at(&topo, slab, placed.mul_point(Point3::new(10.0, 0.0, 6.0)));
    let before = mass_properties(&topo, slab).unwrap().mass;
    let rounded = fillet_cascade_mitered(&mut topo, slab, &[edge], 1.0)
        .unwrap()
        .solid;
    assert_sound(&topo, rounded, "placed bilinear roof");
    assert!(read_as_plane(&topo, rounded));
    let want = closed_form();
    let removed = before - mass_properties(&topo, rounded).unwrap().mass;
    assert!(
        (removed - want).abs() <= 1e-7,
        "removed {removed}, closed form {want}"
    );
    for face in solid_faces(&topo, rounded).unwrap() {
        let FaceSurface::Plane { normal, d } = topo.face(face).unwrap().surface() else {
            continue;
        };
        let wire = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
        for used in wire.edges() {
            let edge = topo.edge(used.edge()).unwrap();
            for vertex in [edge.start(), edge.end()] {
                let p = topo.vertex(vertex).unwrap().point();
                let off = normal.dot(Vec3::new(p.x(), p.y(), p.z())) - d;
                assert!(off.abs() <= 1e-8, "vertex {p:?} {off:e} off its plane");
            }
        }
    }
}
