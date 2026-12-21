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

use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade_mitered;
use remus_operations::distance::point_to_edge;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::make_height_field;
use remus_operations::tessellate::tessellate_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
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

/// The slab's roof written as a STEP file writes a flat patch: one bilinear
/// spline net, its four sides straight lines with no p-curves.
fn as_bilinear_roof(topo: &mut Topology, slab: SolidId) {
    let roof = solid_faces(topo, slab)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
        .unwrap();
    let FaceSurface::Nurbs(net) = topo.face(roof).unwrap().surface() else {
        unreachable!()
    };
    let p = net.control_points();
    let (nu, nv) = (p.len() - 1, p[0].len() - 1);
    let corners = vec![vec![p[0][0], p[0][nv]], vec![p[nu][0], p[nu][nv]]];
    let bilinear = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        corners,
        vec![vec![1.0; 2]; 2],
    )
    .unwrap();
    let sides: Vec<EdgeId> = topo
        .wire(topo.face(roof).unwrap().outer_wire())
        .unwrap()
        .edges()
        .iter()
        .map(remus_topology::wire::OrientedEdge::edge)
        .collect();
    topo.face_mut(roof)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(bilinear));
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
    let side = Vec3::new(0.0, -1.0, 0.0);
    let roof = Vec3::new(-0.1, -0.05, 1.0).normalize().unwrap();
    let theta = PI - side.dot(roof).acos();
    let want = spandrel(1.0, theta) * 404f64.sqrt();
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
