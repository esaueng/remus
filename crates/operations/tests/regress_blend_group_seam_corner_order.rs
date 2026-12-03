//! Editing a boss whose seam round turns a box corner under a rounded box
//! edge, after later rounds closed the box's top.
//!
//! The part: a 35 x 28 x 22.5 block fused with an r15 boss (axis +Z, height
//! 37.5) on its x = 0, y = 0 corner edge. It is rounded R1 in the order the
//! app's user took: first the boss seams with the block's x = 0 face, its
//! y = 0 face and its top, together with the two block top edges that meet
//! them; then the block's three free vertical edges;
//! then the block's x = 35 top edge; then its y = 28 top edge.
//!
//! Resizing the boss or moving the block's y = 0 face goes through the blend
//! group: every round is removed to the sharp part, the edit is made on it,
//! and the group re-filleted. The planned orders (the whole group in one
//! call, or the concave seams first and every convex edge after) do not
//! build it: one call meets a corner of two stripes no vertex patch closes
//! where the x = 0 seam turns under the x = 0 top edge, and the convex
//! second stage cannot trim into the finished seam bands. Both edits were
//! refused. Re-filleting the seams together with the convex edges that meet
//! them, then the rest, builds the part again; the edits now match a fresh
//! construction of the edited sharp part in that order, and the boss stays
//! on its axis when the face moves.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::blend_cluster::{ReblendStage, StageBlend, reblend_restoration};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::heal::unify_faces;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::{move_faces, resize_cylindrical_face};
use remus_operations::tessellate::{is_watertight, tessellate_solid_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const X: f64 = 35.0;
const Y: f64 = 28.0;
const Z: f64 = 22.5;
const BOSS: f64 = 15.0;
const BOSS_HEIGHT: f64 = 37.5;
const ROUND: f64 = 1.0;

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

fn ends(topo: &Topology, edge: EdgeId) -> (Point3, Point3) {
    let data = topo.edge(edge).unwrap();
    (
        topo.vertex(data.start()).unwrap().point(),
        topo.vertex(data.end()).unwrap().point(),
    )
}

fn edges_where(
    topo: &Topology,
    solid: SolidId,
    keep: impl Fn(&EdgeCurve, Point3, Point3) -> bool,
) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let (a, b) = ends(topo, edge);
            keep(topo.edge(edge).unwrap().curve(), a, b)
        })
        .collect()
}

fn round(topo: &mut Topology, solid: SolidId, edges: &[EdgeId], count: usize) -> SolidId {
    assert_eq!(
        edges.len(),
        count,
        "picked edges {:?}",
        edges
            .iter()
            .map(|&edge| ends(topo, edge))
            .collect::<Vec<_>>()
    );
    fillet_cascade(topo, solid, edges, ROUND).unwrap().solid
}

/// The sharp part with its block's y = 0 face on `front` (the block keeps
/// its far faces) and the boss at `boss`.
fn sharp(topo: &mut Topology, front: f64, boss: f64) -> SolidId {
    let block = make_box(topo, X, Y - front, Z).unwrap();
    transform_solid(topo, block, &Mat4::translation(0.0, front, 0.0)).unwrap();
    let cylinder = make_cylinder(topo, boss, BOSS_HEIGHT).unwrap();
    let fused = boolean(topo, BooleanOp::Fuse, cylinder, block).unwrap();
    // As the app does after every boolean: the boss wall and the block faces
    // the fuse split are merged again.
    unify_faces(topo, fused).unwrap();
    fused
}

/// The boss seams with the block's x = 0 and y = `front` faces, the arc
/// where the boss leaves the block's top, and the two block top edges along
/// x = 0 and y = `front`.
fn seam_run(topo: &Topology, solid: SolidId, front: f64, boss: f64) -> Vec<EdgeId> {
    let on_boss = |p: Point3| near(p.x().hypot(p.y()), boss);
    let first = edges_where(topo, solid, |curve, a, b| {
        let seam = on_boss(a)
            && on_boss(b)
            && match curve {
                // On a block face: not the boss wall's own periodic seam.
                EdgeCurve::Line => {
                    near(a.x(), b.x())
                        && near(a.y(), b.y())
                        && (near(a.x(), 0.0) || near(a.y(), front))
                        && a.z().max(b.z()) <= Z + 1e-6
                }
                EdgeCurve::Circle(_) => near(a.z(), Z) && near(b.z(), Z),
                _ => false,
            };
        let top_edge = near(a.z(), Z)
            && near(b.z(), Z)
            && matches!(curve, EdgeCurve::Line)
            && ((near(a.x(), 0.0) && near(b.x(), 0.0))
                || (near(a.y(), front) && near(b.y(), front)));
        seam || top_edge
    });
    let lines = first
        .iter()
        .filter(|&&edge| matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Line))
        .count();
    assert_eq!(
        lines, 4,
        "the two vertical seams and the two block top edges"
    );
    first
}

/// The block's three free vertical edges and its x = X and y = Y top edges.
fn block_rest(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    let rest = edges_where(topo, solid, |curve, a, b| {
        let line = matches!(curve, EdgeCurve::Line);
        let vertical =
            near(a.x(), b.x()) && near(a.y(), b.y()) && (near(a.x(), X) || near(a.y(), Y));
        let top = near(a.z(), Z)
            && near(b.z(), Z)
            && ((near(a.x(), X) && near(b.x(), X)) || (near(a.y(), Y) && near(b.y(), Y)));
        line && (vertical || top)
    });
    assert_eq!(rest.len(), 5, "the block's other rounded edges");
    rest
}

/// [`sharp`] rounded as the app's user built it: the seam run first (the
/// top seam may come in more than one arc), then the rest of the block.
fn rounded(topo: &mut Topology, front: f64, boss: f64) -> SolidId {
    let mut solid = sharp(topo, front, boss);
    let first = seam_run(topo, solid, front, boss);
    let count = first.len();
    solid = round(topo, solid, &first, count);
    let rest = block_rest(topo, solid);
    round(topo, solid, &rest, 5)
}

fn boss_walls(topo: &Topology, solid: SolidId) -> Vec<(f64, Point3)> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|face| match topo.face(face).unwrap().surface() {
            FaceSurface::Cylinder(c) if c.radius() > 5.0 => Some((c.radius(), c.origin())),
            _ => None,
        })
        .collect()
}

fn boss_wall(topo: &Topology, solid: SolidId) -> FaceId {
    let walls: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(c) if c.radius() > 5.0)
        })
        .collect();
    assert_eq!(walls.len(), 1, "one boss wall");
    walls[0]
}

fn front_face(topo: &Topology, solid: SolidId, y: f64) -> FaceId {
    let faces: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Plane { normal, d }
                if normal.y() < -1.0 + 1e-9 && near(*d, -y))
        })
        .collect();
    assert_eq!(faces.len(), 1, "one block face on y = {y}");
    faces[0]
}

fn assert_sound(topo: &Topology, solid: SolidId, what: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{what}: {report:?}");
    let mesh = tessellate_solid_with_tolerance(topo, solid, 0.01, 0.08).unwrap();
    assert!(is_watertight(&mesh), "{what}: the mesh must close");
}

fn assert_matches_fresh(topo: &mut Topology, edited: SolidId, front: f64, boss: f64, what: &str) {
    assert_sound(topo, edited, what);
    let fresh = rounded(topo, front, boss);
    let (got, want) = (
        solid_volume(topo, edited, 0.01).unwrap(),
        solid_volume(topo, fresh, 0.01).unwrap(),
    );
    assert!(
        (got - want).abs() <= 1e-6 * want,
        "{what}: volume {got} against a fresh construction's {want}"
    );
    assert_eq!(
        solid_faces(topo, edited).unwrap().len(),
        solid_faces(topo, fresh).unwrap().len(),
        "{what}: face count against a fresh construction"
    );
    let walls = boss_walls(topo, edited);
    assert_eq!(walls.len(), 1, "{what}: one boss wall");
    let (radius, origin) = walls[0];
    assert!(near(radius, boss), "{what}: boss radius {radius}");
    assert!(
        near(origin.x(), 0.0) && near(origin.y(), 0.0),
        "{what}: the boss stays on its axis, found {origin:?}"
    );
}

#[test]
fn the_part_builds_in_the_users_order() {
    let mut topo = Topology::new();
    let part = rounded(&mut topo, 0.0, BOSS);
    assert_sound(&topo, part, "the rounded part");
}

#[test]
fn boss_resizes_through_the_group() {
    for diameter in [25.0, 31.0] {
        let mut topo = Topology::new();
        let part = rounded(&mut topo, 0.0, BOSS);
        let wall = boss_wall(&topo, part);
        let resized = resize_cylindrical_face(&mut topo, part, wall, diameter / 2.0)
            .unwrap_or_else(|error| panic!("diameter {diameter}: {error}"));
        assert_matches_fresh(
            &mut topo,
            resized,
            0.0,
            diameter / 2.0,
            &format!("diameter {diameter}"),
        );
    }
}

#[test]
fn front_face_moves_and_the_boss_stays() {
    for distance in [-3.0, 3.0] {
        let mut topo = Topology::new();
        let part = rounded(&mut topo, 0.0, BOSS);
        let front = front_face(&topo, part, 0.0);
        let moved = move_faces(&mut topo, part, &[front], distance)
            .unwrap_or_else(|error| panic!("move {distance}: {error}"));
        // The face moves along its outward normal, -y.
        assert_matches_fresh(
            &mut topo,
            moved,
            -distance,
            BOSS,
            &format!("move {distance}"),
        );
    }
}

/// The corner-joined retry only joins stages of one exact radius: a convex
/// edge asked for at a radius a hair off the seams' (within the linear
/// tolerance) is never rebuilt at the seams' radius.
#[test]
fn joined_stages_keep_each_requested_radius() {
    let mut topo = Topology::new();
    let part = sharp(&mut topo, 0.0, BOSS);
    let seams: Vec<EdgeId> = seam_run(&topo, part, 0.0, BOSS)
        .into_iter()
        .filter(|&edge| {
            let (a, b) = ends(&topo, edge);
            // The seams only: both ends on the boss.
            near(a.x().hypot(a.y()), BOSS) && near(b.x().hypot(b.y()), BOSS)
        })
        .collect();
    let convex: Vec<EdgeId> = seam_run(&topo, part, 0.0, BOSS)
        .into_iter()
        .filter(|edge| !seams.contains(edge))
        .chain(block_rest(&topo, part))
        .collect();
    let sharp_edges: Vec<Vec<EdgeId>> = seams.iter().chain(&convex).map(|&e| vec![e]).collect();
    let seam_indices: Vec<usize> = (0..seams.len()).collect();
    let convex_indices: Vec<usize> = (seams.len()..sharp_edges.len()).collect();
    let off = ROUND + 5e-8;
    let plan = vec![
        ReblendStage {
            radius: ROUND,
            blend: StageBlend::Fillet,
            sharp_edges: seam_indices.clone(),
            radii: Vec::new(),
        },
        ReblendStage {
            radius: off,
            blend: StageBlend::Fillet,
            sharp_edges: convex_indices.clone(),
            radii: Vec::new(),
        },
    ];
    if let Ok(rebuilt) = reblend_restoration(&mut topo, part, &sharp_edges, &[plan]) {
        for stage in &rebuilt.stages {
            let wanted = if stage.sharp_edges.iter().all(|i| seam_indices.contains(i)) {
                ROUND
            } else {
                assert!(
                    stage.sharp_edges.iter().all(|i| convex_indices.contains(i)),
                    "a stage mixed edges asked for at different radii: {stage:?}"
                );
                off
            };
            assert_eq!(stage.radius.to_bits(), wanted.to_bits(), "{stage:?}");
        }
    }
}
