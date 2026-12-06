//! Remus #2158: direct edits and chamfers whose booleans split a boss wall
//! that the established face splitter cannot partition.
//!
//! #2151 made the exact gate refuse a cylinder lateral whose established
//! split fails to tile it, discarded a wire loop, and has no chart rescue
//! (`SectionDropScope::unrescued_partitions`). Every case below meets that
//! report at #2151 (`48d96977`): the move boolean rung's slab fuse once per
//! failing face move (a history move or the edit itself), and the chamfer
//! cutter's booleans eight times. Before #2151
//! the same uncertified partitions built bodies that matched their twins. The
//! report is kept. The chart rescues now certify these walls (#2173 for the
//! slab fuses, which place straight sections and rulings, and the
//! partial-turn wall; #2187 for overlapping section rings), so the report no
//! longer fires on these inputs.
//!
//! Cases from the edit-qualify generator, at its placements: seed 238 rung 1,
//! seed 745 rung 0, seed 773 rung 5, and the chamfer constructions of seeds
//! 48 and 283. Seed 280 rung 5 is pinned in
//! `regress_move_face_past_boss_slab_fuse.rs`, and the OpenZCAD R5.001 cutter
//! in `regress_lug_oversize_cutter.rs`. Each result is checked against its
//! closed-form volume, with strict validation, a watertight mesh and ray-cast
//! probes. The three direct edits are also compared with the twin built
//! fresh at the edited parameters.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::blend_ops::{chamfer_v2, planar_chamfer_with_origins};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::{move_faces, resize_cylindrical_face};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use PointClassification::{Inside, Outside};

/// A block with its corner at `min` and a boss standing on the block's
/// bottom plane, fused and unified the way the generator builds a part.
fn block_with_boss(
    topo: &mut Topology,
    min: [f64; 2],
    size: [f64; 3],
    centre: [f64; 2],
    radius: f64,
    height: f64,
) -> SolidId {
    let block = make_box(topo, size[0], size[1], size[2]).unwrap();
    transform_solid(topo, block, &Mat4::translation(min[0], min[1], 0.0)).unwrap();
    let boss = make_cylinder(topo, radius, height).unwrap();
    transform_solid(topo, boss, &Mat4::translation(centre[0], centre[1], 0.0)).unwrap();
    let body = remus_operations::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
    remus_operations::heal::unify_faces_checked(topo, body).unwrap();
    body
}

/// The planar faces of `solid` on `axis = level` (`axis` 0 for x, 1 for y).
fn side_faces(topo: &Topology, solid: SolidId, axis: usize, level: f64) -> Vec<FaceId> {
    let faces: Vec<FaceId> = explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { normal, d } => {
                let along = [normal.x(), normal.y(), normal.z()][axis];
                (along.abs() - normal.length()).abs() < 1e-12 && (d / along - level).abs() < 1e-9
            }
            _ => false,
        })
        .collect();
    assert!(!faces.is_empty(), "a face on axis {axis} = {level}");
    faces
}

/// The one cylindrical face of `solid` of radius `radius`: the boss wall.
fn boss_wall(topo: &Topology, solid: SolidId, radius: f64) -> FaceId {
    let walls: Vec<FaceId> = explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(c) if (c.radius() - radius).abs() < 1e-9)
        })
        .collect();
    let [wall] = walls.as_slice() else {
        panic!("one boss wall of radius {radius}, found {}", walls.len());
    };
    *wall
}

/// The straight edges of `solid` lying on the line `axis = level`, `z = top`
/// (`axis` 0 for x, 1 for y): the block top edge the generator chamfers.
fn top_edges(topo: &Topology, solid: SolidId, axis: usize, level: f64, top: f64) -> Vec<EdgeId> {
    let edges: Vec<EdgeId> = explorer::solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            if !matches!(data.curve(), EdgeCurve::Line) {
                return false;
            }
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            [a, b].iter().all(|p| {
                let on = [p.x(), p.y()][axis];
                (on - level).abs() < 1e-9 && (p.z() - top).abs() < 1e-9
            })
        })
        .collect();
    assert!(!edges.is_empty(), "a top edge on axis {axis} = {level}");
    edges
}

/// `solid` chamfered along `edges` by the generator's route: the planar
/// bevel, then `chamfer_v2`, each kept only with a closed shell.
fn chamfer(topo: &mut Topology, solid: SolidId, edges: &[EdgeId], distance: f64) -> SolidId {
    let closed = |topo: &Topology, s: SolidId| {
        topo.solid(s)
            .and_then(|data| topo.shell(data.outer_shell()))
            .is_ok_and(|shell| {
                remus_topology::validation::validate_shell_closed(shell, topo).is_ok()
            })
    };
    let snapshot = topo.clone();
    if let Ok((result, _)) = planar_chamfer_with_origins(topo, solid, edges, distance)
        && closed(topo, result)
    {
        return result;
    }
    topo.restore_preserving_handle_slots(&snapshot);
    let result = chamfer_v2(topo, solid, edges, distance, distance)
        .unwrap_or_else(|error| panic!("chamfer refused: {error}"))
        .solid;
    assert!(closed(topo, result), "the chamfer closes its shell");
    result
}

/// `solid` is strictly valid, meshes watertight and classifies `probes` as
/// given.
fn assert_sound(
    topo: &Topology,
    solid: SolidId,
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "{label}: strict validation: {:?}",
        report.issues
    );
    let bounds = remus_operations::measure::solid_bounding_box(topo, solid).unwrap();
    let deflection = 1e-3 * (bounds.max - bounds.min).length();
    let mesh = remus_operations::tessellate::tessellate_solid(topo, solid, deflection).unwrap();
    assert!(
        remus_operations::tessellate::welded_mesh_quality(&mesh).is_watertight(),
        "{label}: mesh is not watertight"
    );
    let options = ClassifyOptions::default();
    for &([x, y, z], want) in probes {
        let got = classify_point(topo, solid, Point3::new(x, y, z), &options).unwrap();
        assert_eq!(got, want, "{label}: probe ({x}, {y}, {z})");
    }
}

/// `solid` has volume `expected` to 1e-9 relative.
fn assert_volume(topo: &Topology, solid: SolidId, expected: f64, label: &str) {
    let volume = remus_operations::measure::solid_volume(topo, solid, 1e-4).unwrap();
    assert!(
        (volume - expected).abs() <= 1e-9 * expected,
        "{label}: volume {volume}, closed form {expected}"
    );
}

/// `edited` has volume `expected`, as does `twin`, and both are sound with
/// `probes` as given.
fn assert_matches(
    (topo, edited): (&Topology, SolidId),
    (twin_topo, twin): (&Topology, SolidId),
    expected: f64,
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    assert_volume(topo, edited, expected, label);
    assert_volume(twin_topo, twin, expected, &format!("{label} (twin)"));
    assert_sound(topo, edited, probes, label);
    assert_sound(twin_topo, twin, probes, &format!("{label} (twin)"));
}

/// The area of the part of a disc of radius `r` beyond a chord `d` from its
/// centre (`0 ≤ d ≤ r`).
fn segment(r: f64, d: f64) -> f64 {
    r * r * (d / r).acos() - d * (r * r - d * d).sqrt()
}

/// The material a chamfer of `distance` along the block's top `x_max` edge
/// takes from the solid of [`chamfered_beside_a_corner_boss`], as the
/// chamfer engine builds the corner where the edge ends on the boss wall
/// (unchanged from before #2151, bit for bit at `8e68ca1`). The bevel's
/// triangle runs the edge's length and ends flat in the plane
/// `y = y0 + c`, `c = √(r² − d²)`, through the edge's end vertex. The
/// boss's top is clipped beyond the block's side, by the corner plane
/// through the edge's end vertex lowered by `distance` and rising at 2:1
/// (`z = top − distance + 2t` at `x = x_max + t`), back to that plane:
/// `∫₀^{distance/2} (distance − 2t)(√(r² − (t − d)²) − c) dt`.
fn corner_closure_cut(r: f64, d: f64, distance: f64, length: f64) -> f64 {
    let c = (r * r - d * d).sqrt();
    let root = |u: f64| (r * r - u * u).sqrt();
    // ∫ √(r² − u²) du = (u √(r² − u²) + r² asin(u / r)) / 2.
    let zeroth = |u: f64| 0.5 * (u * root(u) + r * r * (u / r).asin());
    // ∫ u √(r² − u²) du = −(r² − u²)^{3/2} / 3.
    let first = |u: f64| -root(u).powi(3) / 3.0;
    // With u = t − d over [−d, distance/2 − d]: (distance − 2t) is
    // (distance − 2d) − 2u, and ∫₀^{distance/2} (distance − 2t) dt is
    // distance² / 4.
    let (a, b) = (-d, 0.5 * distance - d);
    let sliver = (distance - 2.0 * d) * (zeroth(b) - zeroth(a))
        - 2.0 * (first(b) - first(a))
        - c * distance * distance / 4.0;
    distance * distance / 2.0 * (length - c) + sliver
}

/// Seed 773, rung 5: the block x[27, 85.5] y[-34.5, 30.5] z[0, 10.5] with a
/// boss r17.75 at (83, 21.25), 4 tall, over its `x_max`/`y_max` corner.
/// Moving `y_max` by 19.5 to 50 takes the boss in but for the segment past
/// `x = 85.5`.
#[test]
fn block_side_moved_past_a_low_corner_boss() {
    let (centre, r, h) = ([83.0, 21.25], 17.75, 4.0);
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, [27.0, -34.5], [58.5, 65.0, 10.5], centre, r, h);
    let faces = side_faces(&topo, body, 1, 30.5);
    let moved = move_faces(&mut topo, body, &faces, 19.5)
        .unwrap_or_else(|error| panic!("move refused: {error}"));

    let mut twin_topo = Topology::new();
    let twin = block_with_boss(
        &mut twin_topo,
        [27.0, -34.5],
        [58.5, 84.5, 10.5],
        centre,
        r,
        h,
    );

    let expected = 58.5 * 84.5 * 10.5 + segment(r, 2.5) * h;
    let probes = [
        ([60.0, 45.0, 10.0], Inside),
        ([84.0, 49.0, 5.0], Inside),
        ([90.0, 21.25, 2.0], Inside),
        ([90.0, 21.25, 5.0], Outside),
        ([60.0, 50.5, 5.0], Outside),
        ([86.0, 45.0, 2.0], Outside),
    ];
    assert_matches(
        (&topo, moved),
        (&twin_topo, twin),
        expected,
        &probes,
        "seed 773",
    );
}

/// Seed 238, rung 1: the block x[34, 66] y[24, 97] z[0, 17] with a boss r7
/// at (64, 94.25), 7 tall. The history move takes `y_max` by 8 to 105, past
/// the boss's far wall; the edit then moves `x_max` by -3.25 to 62.75, inside
/// the boss's axis.
#[test]
fn block_side_moved_past_a_boss_then_its_neighbour_moved_in() {
    let (centre, r, h) = ([64.0, 94.25], 7.0, 7.0);
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, [34.0, 24.0], [32.0, 73.0, 17.0], centre, r, h);
    let faces = side_faces(&topo, body, 1, 97.0);
    let grown = move_faces(&mut topo, body, &faces, 8.0)
        .unwrap_or_else(|error| panic!("history move refused: {error}"));
    assert_volume(
        &topo,
        grown,
        32.0 * 81.0 * 17.0 + segment(r, 2.0) * h,
        "seed 238 history move",
    );
    let faces = side_faces(&topo, grown, 0, 66.0);
    let moved = move_faces(&mut topo, grown, &faces, -3.25)
        .unwrap_or_else(|error| panic!("move refused: {error}"));

    let mut twin_topo = Topology::new();
    let twin = block_with_boss(
        &mut twin_topo,
        [34.0, 24.0],
        [28.75, 81.0, 17.0],
        centre,
        r,
        h,
    );

    let expected = 28.75 * 81.0 * 17.0 + (PI * r * r - segment(r, 1.25)) * h;
    let probes = [
        ([50.0, 100.0, 16.0], Inside),
        ([62.0, 104.5, 1.0], Inside),
        ([68.0, 94.25, 6.0], Inside),
        ([68.0, 94.25, 8.0], Outside),
        ([63.5, 103.0, 3.0], Outside),
        ([50.0, 105.5, 3.0], Outside),
    ];
    assert_matches(
        (&topo, moved),
        (&twin_topo, twin),
        expected,
        &probes,
        "seed 238",
    );
}

/// Seed 745, rung 0: the block x[12.5, 54.5] y[9.5, 52.5] z[0, 22] with a
/// boss r6.75 at (56, 48.5), 10 tall, over its `x_max`/`y_max` corner. The
/// history moves `y_max` by 5 to 57.5, past the boss; the block's top
/// `y_max` edge is chamfered 2; the edit shrinks the boss to r4.
#[test]
fn boss_shrunk_after_its_block_side_moved_past_it() {
    let (centre, h) = ([56.0, 48.5], 10.0);
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, [12.5, 9.5], [42.0, 43.0, 22.0], centre, 6.75, h);
    let faces = side_faces(&topo, body, 1, 52.5);
    let grown = move_faces(&mut topo, body, &faces, 5.0)
        .unwrap_or_else(|error| panic!("history move refused: {error}"));
    assert_volume(
        &topo,
        grown,
        42.0 * 48.0 * 22.0 + (PI * 6.75 * 6.75 - segment(6.75, 1.5)) * h,
        "seed 745 history move",
    );
    let edges = top_edges(&topo, grown, 1, 57.5, 22.0);
    let bevelled = chamfer(&mut topo, grown, &edges, 2.0);
    let wall = boss_wall(&topo, bevelled, 6.75);
    let resized = resize_cylindrical_face(&mut topo, bevelled, wall, 4.0)
        .unwrap_or_else(|error| panic!("resize refused: {error}"));

    let mut twin_topo = Topology::new();
    let twin = block_with_boss(
        &mut twin_topo,
        [12.5, 9.5],
        [42.0, 48.0, 22.0],
        centre,
        4.0,
        h,
    );
    let edges = top_edges(&twin_topo, twin, 1, 57.5, 22.0);
    let twin = chamfer(&mut twin_topo, twin, &edges, 2.0);

    let expected =
        42.0 * 48.0 * 22.0 - 2.0 * 2.0 / 2.0 * 42.0 + (PI * 16.0 - segment(4.0, 1.5)) * h;
    let probes = [
        ([30.0, 57.0, 19.0], Inside),
        ([59.5, 48.5, 5.0], Inside),
        ([59.5, 48.5, 10.5], Outside),
        ([30.0, 57.2, 21.8], Outside),
        ([30.0, 57.8, 10.0], Outside),
        ([60.5, 48.5, 5.0], Outside),
    ];
    assert_matches(
        (&topo, resized),
        (&twin_topo, twin),
        expected,
        &probes,
        "seed 745",
    );
}

/// The block x[x0, x1] y[y0, y1] z[0, top] with a boss of radius `r`, as
/// tall as the block, centred `d` past `x_max` on the `y_min` side, after a
/// 45° chamfer of `distance` along the block's top `x_max` edge, which ends
/// where the boss wall meets it (see [`corner_closure_cut`]).
fn chamfered_beside_a_corner_boss(
    [x0, x1]: [f64; 2],
    [y0, y1]: [f64; 2],
    top: f64,
    r: f64,
    d: f64,
    distance: f64,
) -> (Topology, SolidId, f64) {
    let centre = [x1 + d, y0];
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, [x0, y0], [x1 - x0, y1 - y0, top], centre, r, top);
    let edges = top_edges(&topo, body, 0, x1, top);
    let bevelled = chamfer(&mut topo, body, &edges, distance);
    // The boss outside the block: all but half the segment past the
    // block's side.
    let boss_outside = (PI * r * r - 0.5 * segment(r, d)) * top;
    let expected =
        (x1 - x0) * (y1 - y0) * top + boss_outside - corner_closure_cut(r, d, distance, y1 - y0);
    (topo, bevelled, expected)
}

/// Seed 48's construction: the block x[-3, 58] y[-16.5, 58.5] z[0, 24.5]
/// with a boss r4.5 at (59.5, -16.5), as tall as the block, its top `x_max`
/// edge chamfered 0.5 up to the boss wall.
#[test]
fn top_edge_chamfered_up_to_a_flush_corner_boss() {
    let (topo, solid, expected) =
        chamfered_beside_a_corner_boss([-3.0, 58.0], [-16.5, 58.5], 24.5, 4.5, 1.5, 0.5);
    assert_volume(&topo, solid, expected, "seed 48 chamfer");
    let probes = [
        ([57.9, 20.0, 24.0], Inside),
        ([57.95, 20.0, 24.45], Outside),
        ([57.95, -14.0, 24.45], Inside),
        ([62.0, -16.0, 24.0], Inside),
        ([62.0, -16.0, 24.6], Outside),
        ([58.5, 0.0, 12.0], Outside),
    ];
    assert_sound(&topo, solid, &probes, "seed 48 chamfer");
}

/// Seed 283's construction: the block x[14, 84.5] y[34, 113] z[0, 11] with
/// a boss r24.5 at (94.5, 34), as tall as the block, its top `x_max` edge
/// chamfered 1 up to the boss wall.
#[test]
fn top_edge_chamfered_up_to_a_wide_flush_corner_boss() {
    let (topo, solid, expected) =
        chamfered_beside_a_corner_boss([14.0, 84.5], [34.0, 113.0], 11.0, 24.5, 10.0, 1.0);
    assert_volume(&topo, solid, expected, "seed 283 chamfer");
    let probes = [
        ([84.0, 80.0, 10.2], Inside),
        ([84.4, 80.0, 10.9], Outside),
        ([84.4, 40.0, 10.9], Inside),
        ([100.0, 40.0, 10.0], Inside),
        ([100.0, 40.0, 11.1], Outside),
        ([85.0, 70.0, 5.0], Outside),
    ];
    assert_sound(&topo, solid, &probes, "seed 283 chamfer");
}
