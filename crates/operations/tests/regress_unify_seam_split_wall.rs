//! Regression: `unify_faces` on a wall a boolean split AT its seam.
//!
//! A boss standing flush on a shaft's base cuts a notch into the shaft wall
//! that reaches the bottom rim. The fuse hands back the wall in three pieces
//! — two below the boss's top, split from each other along the wall's seam,
//! and the band above — plus the full ring the notch's ceiling severs. Those
//! pieces lie on one cylinder, so `unify_faces` merges them, and it used to:
//!
//! - drop the seam edge below the notch's ceiling as an internal shared edge
//!   (it is shared between the two lower pieces like any other), so the
//!   merged face kept a seam that ran only part of the height; and
//! - walk the remaining boundary into a notch loop plus a loop of the top
//!   rim with the seam stub, filing the latter as an inner wire.
//!
//! The result validated at 90° and 180° round the shaft and failed only in
//! the periodic tessellator, which produced an open mesh from it (72 boundary
//! edges); at 0° it failed the Euler check. OpenZCAD adopted the unified copy
//! on validation alone and then refused the whole union as open.
//!
//! The merged wall must come back as one face with the conventional band
//! wire — notched bottom, seam up, top rim, seam down — that validates,
//! tessellates closed at several deflections, and keeps the exact volume.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::HashMap;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::heal::unify_faces;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::make_cylinder;
use remus_operations::tessellate::{TriangleMesh, tessellate_solid_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::face::FaceSurface;

/// Open and non-manifold or inconsistently wound edges after welding
/// positions, the way a display or export consumer reads the mesh.
fn mesh_defects(mesh: &TriangleMesh) -> (usize, usize) {
    let key = |p: Point3| {
        (
            (p.x() * 1e6).round() as i64,
            (p.y() * 1e6).round() as i64,
            (p.z() * 1e6).round() as i64,
        )
    };
    let mut ids: HashMap<(i64, i64, i64), usize> = HashMap::new();
    let remap: Vec<usize> = mesh
        .positions
        .iter()
        .map(|p| {
            let next = ids.len();
            *ids.entry(key(*p)).or_insert(next)
        })
        .collect();
    let mut uses: HashMap<(usize, usize), (usize, usize)> = HashMap::new();
    for tri in mesh.indices.chunks(3) {
        let v = [
            remap[tri[0] as usize],
            remap[tri[1] as usize],
            remap[tri[2] as usize],
        ];
        for k in 0..3 {
            let (a, b) = (v[k], v[(k + 1) % 3]);
            if a == b {
                continue;
            }
            let entry = uses.entry((a.min(b), a.max(b))).or_insert((0, 0));
            if a < b {
                entry.0 += 1;
            } else {
                entry.1 += 1;
            }
        }
    }
    let open = uses.values().filter(|(f, b)| f + b == 1).count();
    let bad = uses
        .values()
        .filter(|(f, b)| f + b > 2 || (f + b == 2 && f != b))
        .count();
    (open, bad)
}

#[test]
fn unified_seam_split_wall_stays_one_closed_band() {
    let exact = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for deg in [0.0_f64, 90.0, 180.0] {
        let a = deg.to_radians();
        let mut topo = Topology::new();
        let shaft = make_cylinder(&mut topo, 15.0, 60.0).unwrap();
        let boss = make_cylinder(&mut topo, 7.5, 20.0).unwrap();
        transform_solid(
            &mut topo,
            boss,
            &Mat4::translation(15.0 * a.cos(), 15.0 * a.sin(), 0.0),
        )
        .unwrap();
        let fused = boolean_with_context(&mut topo, BooleanOp::Fuse, shaft, boss, &exact)
            .unwrap()
            .solid;
        let volume_before = mass_properties(&topo, fused).unwrap().mass;
        let walls_before = cylinder_faces(&topo, fused);

        let merged = unify_faces(&mut topo, fused).unwrap();
        assert!(merged > 0, "{deg}°: nothing merged");

        let report = validate_solid(&topo, fused).unwrap();
        assert!(report.is_valid(), "{deg}°: {:?}", report.issues);
        let walls_after = cylinder_faces(&topo, fused);
        assert!(
            walls_after < walls_before,
            "{deg}°: the wall pieces did not merge ({walls_before} -> {walls_after} cylindrical faces)"
        );
        let volume_after = mass_properties(&topo, fused).unwrap().mass;
        assert!(
            ((volume_after - volume_before) / volume_before).abs() < 1e-9,
            "{deg}°: unify changed the exact volume {volume_before} -> {volume_after}"
        );
        for deflection in [0.1, 0.02, 0.005] {
            let mesh = tessellate_solid_with_tolerance(&topo, fused, deflection, 0.1).unwrap();
            let (open, bad) = mesh_defects(&mesh);
            assert_eq!(
                (open, bad),
                (0, 0),
                "{deg}° at deflection {deflection}: {open} open, {bad} non-manifold edges"
            );
        }
    }
}

fn cylinder_faces(topo: &Topology, solid: remus_topology::solid::SolidId) -> usize {
    remus_topology::explorer::solid_faces(topo, solid)
        .unwrap()
        .iter()
        .filter(|f| matches!(topo.face(**f).unwrap().surface(), FaceSurface::Cylinder(_)))
        .count()
}

/// The bore crosses the join of two full bands, away from their aligned
/// seams. The merged wall needs one seam connecting both circular rims,
/// plus one inner wire for the blind bore.
#[test]
fn stacked_bands_with_a_cross_drill_keep_both_rims() {
    let mut topo = Topology::new();
    let exact = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let shaft = make_cylinder(&mut topo, 15.0, 40.0).unwrap();
    let drill = make_cylinder(&mut topo, 3.0, 25.0).unwrap();
    let placement =
        Mat4::translation(0.0, -25.0, 20.0) * Mat4::rotation_x(-std::f64::consts::FRAC_PI_2);
    transform_solid(&mut topo, drill, &placement).unwrap();
    let part = boolean_with_context(&mut topo, BooleanOp::Cut, shaft, drill, &exact)
        .unwrap()
        .solid;
    let before = mass_properties(&topo, part).unwrap().mass;
    let walls = |topo: &Topology| {
        remus_topology::explorer::solid_faces(topo, part)
            .unwrap()
            .into_iter()
            .filter(|&f| {
                let surface = topo.face(f).unwrap().surface();
                matches!(surface, FaceSurface::Cylinder(c) if c.radius() > 14.0)
            })
            .collect::<Vec<_>>()
    };
    let original = walls(&topo)[0];
    split_drilled_wall(&mut topo, part, original);
    assert_eq!(walls(&topo).len(), 2);
    assert!(validate_solid(&topo, part).unwrap().is_valid());
    assert!(unify_faces(&mut topo, part).unwrap() > 0);
    let merged = walls(&topo);
    assert_eq!(merged.len(), 1);
    let wall = topo.face(merged[0]).unwrap();
    assert_eq!(wall.inner_wires().len(), 1);
    let outer = topo.wire(wall.outer_wire()).unwrap();
    assert_eq!(
        outer
            .edges()
            .iter()
            .filter(|oe| {
                let edge = topo.edge(oe.edge()).unwrap();
                edge.start() == edge.end()
            })
            .count(),
        2
    );
    assert!(validate_solid(&topo, part).unwrap().is_valid());
    let after = mass_properties(&topo, part).unwrap().mass;
    assert!(
        (after - before).abs() < before * 1e-9,
        "{before} -> {after}"
    );
    let mesh = tessellate_solid_with_tolerance(&topo, part, 0.02, 0.1).unwrap();
    assert_eq!(mesh_defects(&mesh), (0, 0));
}

/// Split the wall at the bore's equator, using the two vertices the
/// intersection already has there. Leave the bore and both caps intact.
fn split_drilled_wall(
    topo: &mut Topology,
    solid: remus_topology::solid::SolidId,
    wall: remus_topology::face::FaceId,
) {
    use remus_math::{curves::Circle3D, vec::Vec3};
    use remus_topology::{
        edge::{Edge, EdgeCurve},
        face::Face,
        shell::Shell,
        vertex::Vertex,
        wire::{OrientedEdge, Wire},
    };
    let face = topo.face(wall).unwrap();
    assert!(!face.is_reversed());
    let surface = face.surface().clone();
    let [bottom, seam, top, _] =
        <[_; 4]>::try_from(topo.wire(face.outer_wire()).unwrap().edges()).unwrap();
    let [bl, tl, tr, br] =
        <[_; 4]>::try_from(topo.wire(face.inner_wires()[0]).unwrap().edges()).unwrap();
    let left = tl.oriented_start(topo.edge(tl.edge()).unwrap());
    let right = br.oriented_start(topo.edge(br.edge()).unwrap());
    let (foot, head) = {
        let e = topo.edge(seam.edge()).unwrap();
        (e.start(), e.end())
    };
    let mid = topo.add_vertex(Vertex::new(Point3::new(15.0, 0.0, 20.0), 1e-7));
    let circle =
        Circle3D::new(Point3::new(0.0, 0.0, 20.0), Vec3::new(0.0, 0.0, 1.0), 15.0).unwrap();
    let mut arc = |a, b| {
        let t = circle.project(topo.vertex(a).unwrap().point());
        let end = circle.project(topo.vertex(b).unwrap().point());
        let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
        edge.set_trim(Some((t, t + (end - t).rem_euclid(std::f64::consts::TAU))));
        topo.add_edge(edge)
    };
    let first = arc(mid, left);
    let last = arc(right, mid);
    let low = topo.add_edge(Edge::new(foot, mid, EdgeCurve::Line));
    let high = topo.add_edge(Edge::new(mid, head, EdgeCurve::Line));
    let f = |e| OrientedEdge::new(e, true);
    let r = |e| OrientedEdge::new(e, false);
    let mut band = |edges| {
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(Face::new(wire, vec![], surface.clone()))
    };
    let lower = band(vec![bottom, f(low), r(last), br, bl, r(first), r(low)]);
    let upper = band(vec![f(first), tl, tr, f(last), f(high), top, r(high)]);
    let shell = topo.solid(solid).unwrap().outer_shell();
    let faces = topo
        .shell(shell)
        .unwrap()
        .faces()
        .iter()
        .copied()
        .filter(|&id| id != wall)
        .chain([lower, upper])
        .collect();
    *topo.shell_mut(shell).unwrap() = Shell::new(faces).unwrap();
}
