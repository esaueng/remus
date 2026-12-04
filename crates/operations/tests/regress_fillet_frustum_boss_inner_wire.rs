//! Regression: a fillet that unifies a flush-fuse imprint seam is correct.
//!
//! Fuzz Smoke 2026-11-29 (#2143; `modifier_ops`, seed
//! `fuzz/corpus/modifier_ops/fillet-after-box-fused-flush-on-frustum-base`)
//! reported this fillet as "dropped inner wires": the base body has one inner
//! wire, the result none. The base body is an 8 x 1 x 1 box fused with a
//! frustum (r 8 to 5.5, height 5) laid along +X, whose base disk at x = 0 the
//! box's end face sits flush on. The fuse leaves that disk as an annulus whose
//! inner wire bounds the box's own coplanar end face: a seam inside one flat
//! patch of material, not a hole. The rolling-ball rebuild unifies the two
//! faces into one full disk on its result, which fills nothing.
//!
//! This pins the kernel side of that verdict on measurements, so the harness
//! fix (an imprint seam is not a hole mouth) cannot hide a real filled hole:
//! the removed volume is the closed-form fillet wedge, the merged disk has the
//! full disk's area, material probes on both sides of the old seam agree with
//! the base body, and the result is closed and watertight.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_v2;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{face_area, solid_volume};
use remus_operations::primitives;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const RADIUS: f64 = 0.05;

/// The fuzz seed's base body, decoded: `Cuboid { 8, 1, 1 }` fused with
/// `Cone { r0: 8, r1: 5.5, h: 5 }` rotated a quarter turn about Y and moved
/// to (0, 3, -4).
fn base(topo: &mut Topology) -> SolidId {
    let stock = primitives::make_box(topo, 8.0, 1.0, 1.0).unwrap();
    let tool = primitives::make_cone(topo, 8.0, 5.5, 5.0).unwrap();
    let place = Mat4::translation(0.0, 3.0, -4.0) * Mat4::rotation_y(FRAC_PI_2);
    transform_solid(topo, tool, &place).unwrap();
    boolean(topo, BooleanOp::Fuse, stock, tool).unwrap()
}

/// Planar faces of `solid` lying on x = 0 with outward normal -X.
fn faces_on_base_plane(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&fid| {
            let face = topo.face(fid).unwrap();
            let FaceSurface::Plane { normal, d } = face.surface() else {
                return false;
            };
            let n = if face.is_reversed() {
                -*normal
            } else {
                *normal
            };
            let on_plane = if face.is_reversed() { -*d } else { *d };
            n.dot(Vec3::new(-1.0, 0.0, 0.0)) > 1.0 - 1e-9 && on_plane.abs() < 1e-9
        })
        .collect()
}

/// The straight box edge from (5, 0, 0) to (8, 0, 0): the fuzz case's
/// `solid_edges(..)[0]`, chosen here by geometry so arena order cannot move it.
fn box_floor_edge(topo: &Topology, solid: SolidId) -> EdgeId {
    let near = |p: Point3, q: Point3| (p - q).length() < 1e-9;
    let (a, b) = (Point3::new(5.0, 0.0, 0.0), Point3::new(8.0, 0.0, 0.0));
    explorer::solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&eid| {
            let e = topo.edge(eid).unwrap();
            let p = topo.vertex(e.start()).unwrap().point();
            let q = topo.vertex(e.end()).unwrap().point();
            matches!(e.curve(), EdgeCurve::Line)
                && ((near(p, a) && near(q, b)) || (near(p, b) && near(q, a)))
        })
        .expect("the box floor edge (5,0,0)-(8,0,0)")
}

fn free_and_overshared_edges(topo: &Topology, solid: SolidId) -> (usize, usize) {
    let map = explorer::edge_to_face_map(topo, solid).unwrap();
    (
        map.values().filter(|uses| uses.len() == 1).count(),
        map.values().filter(|uses| uses.len() > 2).count(),
    )
}

#[test]
fn fillet_merging_a_flush_fuse_imprint_keeps_every_region() {
    let mut topo = Topology::new();
    let body = base(&mut topo);

    // The premise: the fuse leaves the frustum's base disk split into an
    // annulus whose single inner wire bounds the box's coplanar end face.
    let base_disk = faces_on_base_plane(&topo, body);
    assert_eq!(base_disk.len(), 2, "annulus plus the box's flush end face");
    let inner: usize = base_disk
        .iter()
        .map(|&f| topo.face(f).unwrap().inner_wires().len())
        .sum();
    assert_eq!(
        inner, 1,
        "the imprint seam is the base body's one inner wire"
    );

    let edge = box_floor_edge(&topo, body);
    let v_before = solid_volume(&topo, body, 1e-4).unwrap();
    let probes = [
        Point3::new(0.01, 0.5, 0.5),  // box material just inside the old seam
        Point3::new(-0.01, 0.5, 0.5), // just outside it
        Point3::new(0.01, 3.0, -4.0), // frustum material on its axis
        Point3::new(-0.01, 3.0, -4.0),
        Point3::new(6.0, 0.5, 0.5), // box material clear of the fillet
    ];
    let opts = ClassifyOptions::default();
    let before: Vec<_> = probes
        .iter()
        .map(|&p| classify_point(&topo, body, p, &opts).unwrap())
        .collect();

    let result = fillet_v2(&mut topo, body, &[edge], RADIUS).unwrap();
    assert!(!result.is_partial && result.skipped.is_empty());
    let solid = result.solid;

    // Closed, manifold, valid, watertight.
    assert_eq!(free_and_overshared_edges(&topo, solid), (0, 0));
    let report = validate_solid(&topo, solid).unwrap();
    assert!(report.issues.is_empty(), "{:?}", report.issues);
    let mesh = tessellate_solid(&topo, solid, 0.01).unwrap();
    assert_eq!(
        (boundary_edge_count(&mesh), non_manifold_edge_count(&mesh)),
        (0, 0)
    );

    // The only material removed is the fillet wedge: (1 - pi/4) r^2 over the
    // 3-unit edge, which ends square on the frustum's top cap at x = 5.
    let wedge = (1.0 - FRAC_PI_4) * RADIUS * RADIUS * 3.0;
    for deflection in [1e-4, 2e-5] {
        let removed = v_before - solid_volume(&topo, solid, deflection).unwrap();
        assert!(
            (removed - wedge).abs() < 1e-9,
            "deflection {deflection}: removed {removed:.12}, closed form {wedge:.12}"
        );
    }

    // The two coplanar faces became one whole disk of radius 8: no hole was
    // filled because none was there, and none was opened either.
    let disk = faces_on_base_plane(&topo, solid);
    assert_eq!(disk.len(), 1, "the imprint seam was unified away");
    assert!(topo.face(disk[0]).unwrap().inner_wires().is_empty());
    let area = face_area(&topo, disk[0], 1e-4).unwrap();
    assert!(
        (area - PI * 64.0).abs() < 1e-6 * PI * 64.0,
        "merged base disk area {area}, full disk {}",
        PI * 64.0
    );

    // Material on both sides of the old seam is where it was.
    for (p, was) in probes.iter().zip(&before) {
        let now = classify_point(&topo, solid, *p, &opts).unwrap();
        assert_eq!(now, *was, "probe {p:?}");
    }
    assert_eq!(before[0], PointClassification::Inside);
    assert_eq!(before[1], PointClassification::Outside);
    // And the fillet did round the edge: the corner just inside it is gone.
    assert_eq!(
        classify_point(&topo, solid, Point3::new(6.0, 0.01, 0.01), &opts).unwrap(),
        PointClassification::Outside
    );
}
