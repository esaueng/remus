//! Regression: boss-diameter resizes on a block whose other edges are
//! rounded or chamfered, through the public `resize_cylindrical_face`.
//!
//! The partial-wall clearance certificate (`move_faces/partial_cylinder.rs`)
//! bounded every face it does not rebuild by the box of its boundary edges,
//! which holds a planar face but not a curved one, and refused every curved
//! face, and every edge other than a line or a circle, outright. The
//! edit-qualify generator's block-and-corner-boss family counted the
//! refusals as gaps, mostly for a round on a block top edge far from the
//! boss. The certificate now bounds a curved face by its carrier (a
//! cylinder's or cone's axis segment over its boundary's axial range, the
//! cone's widened to its apex; a sphere's or torus's whole carrier; a
//! rational patch's control hull), and a rational or elliptic edge by its
//! control hull or whole ellipse.
//!
//! It also refused an edge that joins a wall vertex to another point along
//! the line the vertex slides on, unless it ran outward past the sweep. A
//! chord of the wall between two vertices on one side plane (the cap of a
//! boss lower than its block, against a block side), or an edge from a wall
//! vertex along its side plane to a vertex that stays, is only shortened or
//! lengthened along that line, which the rebuild does; it is certified while
//! its ends keep their order.
//!
//! Each case is at the generator's placement and checked against its twin,
//! the part built fresh at the new radius with the same blends: strict
//! validation, a closed manifold mesh, the face census by surface type, the
//! volume within `1e-9`, and every B-rep vertex of each body on a face of
//! the other. Resizes whose sweep really meets a source edge refuse, and
//! leave the source byte for byte as it was, unless the verify-after rungs
//! build them (seed 57).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;

use remus_io::arena_io::serialize_solid;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::RefusalKind;
use remus_operations::blend_ops::{chamfer_v2, fillet_cascade, planar_chamfer_with_origins};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::resize_cylindrical_face;
use remus_operations::query::filter_filletable_edges;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// A block edge or edges a blend runs along.
#[derive(Clone, Copy, Debug)]
enum Target {
    /// The block top's edge on its `x_min`, `x_max`, `y_min` or `y_max`
    /// side.
    Top(Side),
    /// All four of the block top's edges.
    TopEdges,
    /// The boss's vertical seams with the block.
    BossSeams,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Side {
    XMin,
    XMax,
    YMin,
    YMax,
}

#[derive(Clone, Copy, Debug)]
enum Blend {
    Fillet(Target, f64),
    Chamfer(Target, f64),
}

/// A generator part: a block with its corner at `min` on `z = 0`, a boss on
/// the same plane, and the blends applied in order.
#[derive(Clone, Copy, Debug)]
struct Part {
    min: [f64; 2],
    size: [f64; 3],
    centre: [f64; 2],
    radius: f64,
    height: f64,
    blends: &'static [Blend],
}

const SELECT: f64 = 1e-6;

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= SELECT
}

fn sharp(topo: &mut Topology, part: Part) -> SolidId {
    let block = make_box(topo, part.size[0], part.size[1], part.size[2]).unwrap();
    transform_solid(
        topo,
        block,
        &Mat4::translation(part.min[0], part.min[1], 0.0),
    )
    .unwrap();
    let boss = make_cylinder(topo, part.radius, part.height).unwrap();
    transform_solid(
        topo,
        boss,
        &Mat4::translation(part.centre[0], part.centre[1], 0.0),
    )
    .unwrap();
    let fused = fuse_solids(topo, &[block, boss]).unwrap();
    unify_faces_checked(topo, fused).unwrap();
    fused
}

/// The edges `target` names, as the generator selects them.
fn select(topo: &Topology, solid: SolidId, part: Part, target: Target) -> Vec<EdgeId> {
    let top = part.size[2];
    let [x0, y0] = part.min;
    let (x1, y1) = (x0 + part.size[0], y0 + part.size[1]);
    let on_side = |side: Side, a: Point3, b: Point3| match side {
        Side::XMin => near(a.x(), x0) && near(b.x(), x0),
        Side::XMax => near(a.x(), x1) && near(b.x(), x1),
        Side::YMin => near(a.y(), y0) && near(b.y(), y0),
        Side::YMax => near(a.y(), y1) && near(b.y(), y1),
    };
    let radial = |p: Point3| (p.x() - part.centre[0]).hypot(p.y() - part.centre[1]);
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            if !matches!(data.curve(), EdgeCurve::Line) {
                return false;
            }
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            match target {
                Target::BossSeams => {
                    near(a.x(), b.x())
                        && near(a.y(), b.y())
                        && !near(a.z(), b.z())
                        && near(radial(a), part.radius)
                        && near(radial(b), part.radius)
                }
                Target::Top(side) => near(a.z(), top) && near(b.z(), top) && on_side(side, a, b),
                Target::TopEdges => {
                    near(a.z(), top)
                        && near(b.z(), top)
                        && [Side::XMin, Side::XMax, Side::YMin, Side::YMax]
                            .into_iter()
                            .any(|side| on_side(side, a, b))
                }
            }
        })
        .collect()
}

/// The part with its blends, through the generator's routes: the
/// filletable-edge filter and the fillet cascade; the planar bevel, then the
/// walking chamfer.
fn build(topo: &mut Topology, part: Part) -> SolidId {
    let mut solid = sharp(topo, part);
    for &blend in part.blends {
        match blend {
            Blend::Fillet(target, radius) => {
                let edges = select(topo, solid, part, target);
                let edges = filter_filletable_edges(topo, solid, &edges).unwrap();
                assert!(!edges.is_empty(), "{blend:?} selects nothing");
                solid = fillet_cascade(topo, solid, &edges, radius).unwrap().solid;
            }
            Blend::Chamfer(target, distance) => {
                let edges = select(topo, solid, part, target);
                assert!(!edges.is_empty(), "{blend:?} selects nothing");
                let snapshot = topo.clone();
                solid = if let Ok((result, _)) =
                    planar_chamfer_with_origins(topo, solid, &edges, distance)
                {
                    result
                } else {
                    topo.restore_preserving_handle_slots(&snapshot);
                    chamfer_v2(topo, solid, &edges, distance, distance)
                        .unwrap()
                        .solid
                };
            }
        }
    }
    solid
}

fn wall(topo: &Topology, solid: SolidId, part: Part) -> FaceId {
    let walls: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(
                topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(cylinder)
                    if near(cylinder.radius(), part.radius)
                        && near(cylinder.origin().x(), part.centre[0])
                        && near(cylinder.origin().y(), part.centre[1])
                        && cylinder.axis().z().abs() >= 1.0 - 1e-9
            )
        })
        .collect();
    assert_eq!(walls.len(), 1, "{part:?}: boss walls {walls:?}");
    walls[0]
}

fn census(topo: &Topology, solid: SolidId) -> BTreeMap<&'static str, usize> {
    let mut census = BTreeMap::new();
    for face in solid_faces(topo, solid).unwrap() {
        *census
            .entry(topo.face(face).unwrap().surface().type_tag())
            .or_default() += 1;
    }
    census
}

fn diagonal(part: Part) -> f64 {
    let x = part.size[0] + 4.0 * part.radius;
    let y = part.size[1] + 4.0 * part.radius;
    (x * x + y * y + part.size[2].max(part.height).powi(2)).sqrt()
}

/// Strictly valid, and its mesh closed and manifold.
fn assert_sound(topo: &Topology, solid: SolidId, label: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {report:?}");
    let mesh = tessellate_solid(topo, solid, 0.01).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{label}: open mesh");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{label}: non-manifold mesh"
    );
}

/// Every B-rep vertex of `a` lies on a face carrier of `b`, to `band`.
fn assert_vertices_on(a: (&Topology, SolidId), b: (&Topology, SolidId), band: f64, label: &str) {
    let faces = solid_faces(b.0, b.1).unwrap();
    for vertex in solid_vertices(a.0, a.1).unwrap() {
        let point = a.0.vertex(vertex).unwrap().point();
        let nearest = faces
            .iter()
            .filter_map(|&face| {
                let surface = b.0.face(face).unwrap().surface();
                if let FaceSurface::Plane { normal, d } = surface {
                    return Some(
                        (normal.dot(point - Point3::new(0.0, 0.0, 0.0)) - d).abs()
                            / normal.length(),
                    );
                }
                let (u, v) = surface.project_point(point)?;
                Some((surface.evaluate(u, v)? - point).length())
            })
            .fold(f64::INFINITY, f64::min);
        assert!(
            nearest <= band,
            "{label}: vertex {point:?} is {nearest:e} off the other body's faces"
        );
    }
}

/// Resize `part`'s boss to `radius` and check it against its twin.
fn assert_resize_matches_twin(part: Part, radius: f64) {
    let label = format!("{part:?} -> r{radius}");
    let mut topo = Topology::new();
    let body = build(&mut topo, part);
    let boss = wall(&topo, body, part);
    let result = resize_cylindrical_face(&mut topo, body, boss, radius)
        .unwrap_or_else(|error| panic!("{label}: {error}"));

    let twin_part = Part { radius, ..part };
    let mut twin_topo = Topology::new();
    let twin = build(&mut twin_topo, twin_part);

    assert_sound(&topo, result, &label);
    assert_sound(&twin_topo, twin, &format!("{label} twin"));
    assert_eq!(census(&topo, result), census(&twin_topo, twin), "{label}");
    let (volume, expected) = (
        solid_volume(&topo, result, 1e-3).unwrap(),
        solid_volume(&twin_topo, twin, 1e-3).unwrap(),
    );
    assert!(
        (volume - expected).abs() <= 1e-9 * expected,
        "{label}: volume {volume} against the twin's {expected}"
    );
    let band = 1e-7 * diagonal(twin_part) + 2e-7;
    assert_vertices_on((&topo, result), (&twin_topo, twin), band, &label);
    assert_vertices_on((&twin_topo, twin), (&topo, result), band, &label);
}

/// Resize `part`'s boss to `radius`, expect the refusal `kind` with
/// `reason` in its text, and the source unchanged byte for byte.
fn assert_refuses_unchanged(part: Part, radius: f64, kind: RefusalKind, reason: &str) {
    let label = format!("{part:?} -> r{radius}");
    let mut topo = Topology::new();
    let body = build(&mut topo, part);
    let boss = wall(&topo, body, part);
    let before = serialize_solid(&topo, body).unwrap();
    let error = resize_cylindrical_face(&mut topo, body, boss, radius)
        .map(|solid| panic!("{label}: built {solid:?}"))
        .unwrap_err();
    assert_eq!(error.refusal_kind(), kind, "{label}: {error}");
    assert!(error.to_string().contains(reason), "{label}: {error}");
    assert_eq!(
        serialize_solid(&topo, body).unwrap(),
        before,
        "{label}: the source changed"
    );
}

/// Seed 116: an r7.75 boss over the block's `x_min` side, the block's top
/// edge on `x_max` rounded R2 27 away.
const ROUNDED_FAR_EDGE: Part = Part {
    min: [3.0, -38.0],
    size: [34.5, 31.0, 29.5],
    centre: [0.25, -8.5],
    radius: 7.75,
    height: 29.5,
    blends: &[Blend::Fillet(Target::Top(Side::XMax), 2.0)],
};

/// Seed 75: an r19 boss on the block's corner, the top edge on `y_max`
/// rounded R3; the boss grows to half again its radius.
const ROUNDED_CORNER_BLOCK: Part = Part {
    min: [22.5, 36.0],
    size: [75.0, 56.0, 24.0],
    centre: [20.0, 36.0],
    radius: 19.0,
    height: 24.0,
    blends: &[Blend::Fillet(Target::Top(Side::YMax), 3.0)],
};

/// Seed 424: an r8.75 boss over the block's corner, its top edge on `x_max`
/// rounded R2 and the one on `y_max` chamfered 1.5; the chamfer runs into
/// the round along a curve the certificate reads by its control hull.
const ROUND_INTO_CHAMFER: Part = Part {
    min: [6.0, 33.0],
    size: [58.5, 71.5, 26.0],
    centre: [7.0, 34.5],
    radius: 8.75,
    height: 26.0,
    blends: &[
        Blend::Fillet(Target::Top(Side::XMax), 2.0),
        Blend::Chamfer(Target::Top(Side::YMax), 1.5),
    ],
};

/// Seed 537: an r27.25 boss lower than its block, beside the block's
/// `y_max` side. Its cap's edge along that side runs from a wall vertex
/// across the boss to a block corner standing on the cap, so the vertex
/// slides along it away from the corner as the boss grows.
const CAP_EDGE_TO_A_CORNER: Part = Part {
    min: [-25.0, -13.0],
    size: [79.0, 79.0, 22.5],
    centre: [-29.5, 61.0],
    radius: 27.25,
    height: 11.5,
    blends: &[Blend::Chamfer(Target::Top(Side::XMax), 2.0)],
};

/// Seed 162: an r16.5 boss lower than its block, across the block's
/// `y_min` side, with the block's top edges rounded and chamfered. The
/// boss cap's chord along that side joins two wall vertices, which slide
/// toward each other as the boss shrinks.
const CAP_CHORD: Part = Part {
    min: [-8.0, 24.5],
    size: [51.5, 48.5, 30.5],
    centre: [8.5, 14.75],
    radius: 16.5,
    height: 25.0,
    blends: &[
        Blend::Fillet(Target::Top(Side::YMax), 1.5),
        Blend::Chamfer(Target::Top(Side::XMin), 0.5),
        Blend::Fillet(Target::TopEdges, 2.0),
    ],
};

#[test]
fn a_boss_resizes_clear_of_a_rounded_top_edge() {
    for radius in [4.75, 11.75] {
        assert_resize_matches_twin(ROUNDED_FAR_EDGE, radius);
    }
    for radius in [11.5, 28.5] {
        assert_resize_matches_twin(ROUNDED_CORNER_BLOCK, radius);
    }
}

#[test]
fn a_boss_resizes_clear_of_a_round_run_into_a_chamfer() {
    for radius in [5.25, 13.25] {
        assert_resize_matches_twin(ROUND_INTO_CHAMFER, radius);
    }
}

#[test]
fn a_cap_edge_lengthens_as_its_wall_vertex_slides_away_from_a_corner() {
    for radius in [28.5, 32.75] {
        assert_resize_matches_twin(CAP_EDGE_TO_A_CORNER, radius);
    }
}

#[test]
fn a_cap_chord_shortens_as_the_boss_shrinks() {
    for radius in [10.0, 14.0] {
        assert_resize_matches_twin(CAP_CHORD, radius);
    }
}

/// Seed 57, rung 5: an r7.25 boss standing outside the block's corner, over
/// its `y_min` side, grows to r11 over that corner. The bottom edge of that
/// side really meets the sweep, so the certificate refuses as on main; the
/// boolean rung builds the new topology now that its witness builds
/// (`tests/regress_boss_resize_wall_contact.rs` has rung 4).
#[test]
fn a_growing_boss_that_swallows_a_block_corner_builds() {
    let part = Part {
        min: [16.5, -38.0],
        size: [45.0, 57.0, 22.0],
        centre: [65.75, -30.75],
        radius: 7.25,
        height: 44.0,
        blends: &[],
    };
    assert_resize_matches_twin(part, 11.0);
}

/// Seed 45, rung 5: the same with seam chamfers and a chamfered top edge,
/// whose planes the certificate now reads; the bottom edge still meets the
/// sweep.
#[test]
fn a_growing_chamfered_boss_that_swallows_a_block_corner_still_refuses() {
    let part = Part {
        min: [-10.0, 27.0],
        size: [59.5, 67.0, 30.0],
        centre: [49.5, 25.75],
        radius: 4.25,
        height: 30.0,
        blends: &[
            Blend::Chamfer(Target::BossSeams, 0.5),
            Blend::Chamfer(Target::Top(Side::YMin), 2.0),
        ],
    };
    assert_refuses_unchanged(
        part,
        6.5,
        RefusalKind::Unproven,
        "partial-wall sweep may contact a source edge",
    );
}

/// The unit normal and offset of each source plane tilted to both block
/// sides: the seam chamfers, which a boss resize keeps on their planes.
fn seam_chamfer_planes(topo: &Topology, solid: SolidId) -> Vec<[f64; 3]> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|face| {
            let FaceSurface::Plane { normal, d } = topo.face(face).unwrap().surface() else {
                return None;
            };
            let length = normal.length();
            let [x, y, z] = [normal.x(), normal.y(), normal.z()].map(|c| c / length);
            (x.abs() > 1e-6 && y.abs() > 1e-6 && z.abs() < 1e-12).then_some([x, y, d / length])
        })
        .collect()
}

/// Seed 766, rungs 1 and 2 (esaueng/remus#2448): an r5.75 boss over the
/// block's `(x_max, y_min)` corner, with chamfered seams and a rounded top
/// edge, shrunk to r5 and r5.5. The block corner stays inside the boss.
/// The plane of the `x_max` seam's chamfer crosses the block's `y_min`
/// plane past that corner, inside the wall; the shrinking wall uncovers the
/// crossing, which the hidden-corner certificate read as a block corner
/// crossing the wall and refused (`unproven`, retyped from a limit on a
/// blend plane). The `y_min` plane bounds no material past the block
/// corner, so the crossing is no corner. The resize builds as the growing
/// rungs 3 and 4 do: every face kept, the seam chamfers re-limited on their
/// planes against the new wall.
///
/// Checked against that reading in closed form: up to the block top the
/// section is the block's rectangle, each chamfer's triangle out to the
/// circle and the boss's arc between them; above it the boss's disc.
#[test]
fn a_crossing_on_a_seam_chamfer_plane_past_the_block_corner_is_no_corner() {
    let part = Part {
        min: [20.5, -27.5],
        size: [36.0, 80.0, 28.0],
        centre: [58.0, -28.25],
        radius: 5.75,
        height: 53.5,
        blends: &[
            Blend::Chamfer(Target::BossSeams, 1.5),
            Blend::Fillet(Target::Top(Side::XMin), 1.0),
        ],
    };
    let [x0, y0] = part.min;
    let (x1, y1) = (x0 + part.size[0], y0 + part.size[1]);
    let [cx, cy] = part.centre;
    for radius in [5.0, 5.5] {
        let label = format!("{part:?} -> r{radius}");
        let mut topo = Topology::new();
        let body = build(&mut topo, part);
        let boss = wall(&topo, body, part);
        let chamfers = seam_chamfer_planes(&topo, body);
        assert_eq!(chamfers.len(), 2, "{label}");
        let before = solid_volume(&topo, body, 1e-3).unwrap();
        let resized = resize_cylindrical_face(&mut topo, body, boss, radius)
            .unwrap_or_else(|error| panic!("{label}: {error}"));
        assert_sound(&topo, resized, &label);
        assert_eq!(census(&topo, resized), census(&topo, body), "{label}");
        let kept = seam_chamfer_planes(&topo, resized);
        for plane in &chamfers {
            assert!(
                kept.iter()
                    .any(|other| other.iter().zip(plane).all(|(a, b)| (a - b).abs() < 1e-12)),
                "{label}: a seam chamfer left its plane"
            );
        }

        // The section below the block top at wall radius `r`: the polygon
        // (x0, y0), E_y, W_y, W_x, E_x, (x1, y1), (x0, y1), where `E` is a
        // chamfer's edge on its block side and `W` its line's crossing with
        // the circle nearer `E`, with the circular segment over `W_y W_x`.
        let section = |r: f64| {
            let mut ends = [[0.0; 4]; 2];
            for &[nx, ny, d] in &chamfers {
                // The chamfer meets the block's `y = y0` side or its
                // `x = x1` side, whichever its line crosses on the block.
                let on_y = [(d - ny * y0) / nx, y0];
                let on_x = [x1, (d - nx * x1) / ny];
                let (edge, slot) = if (x0..=x1).contains(&on_y[0]) {
                    (on_y, 0)
                } else {
                    assert!((y0..=y1).contains(&on_x[1]), "{label}");
                    (on_x, 1)
                };
                // `edge + t (−ny, nx)` on the circle: `t² + 2 b t + c = 0`.
                let (fx, fy) = (edge[0] - cx, edge[1] - cy);
                let b = -ny * fx + nx * fy;
                let c = fx.mul_add(fx, fy * fy) - r * r;
                let root = b.mul_add(b, -c).sqrt();
                let t = if (-b - root).abs() < (-b + root).abs() {
                    -b - root
                } else {
                    -b + root
                };
                ends[slot] = [edge[0], edge[1], edge[0] - t * ny, edge[1] + t * nx];
            }
            let [[ey0, ey1, wy0, wy1], [ex0, ex1, wx0, wx1]] = ends;
            let polygon = [
                [x0, y0],
                [ey0, ey1],
                [wy0, wy1],
                [wx0, wx1],
                [ex0, ex1],
                [x1, y1],
                [x0, y1],
            ];
            let shoelace: f64 = (0..polygon.len())
                .map(|i| {
                    let [a, b] = polygon[i];
                    let [c, d] = polygon[(i + 1) % polygon.len()];
                    a * d - c * b
                })
                .sum::<f64>()
                / 2.0;
            let turn = ((wx1 - cy).atan2(wx0 - cx) - (wy1 - cy).atan2(wy0 - cx))
                .rem_euclid(std::f64::consts::TAU);
            shoelace + 0.5 * r * r * (turn - turn.sin())
        };
        let (low, high) = (part.size[2], part.height - part.size[2]);
        let expected = before
            + low * (section(radius) - section(part.radius))
            + high * std::f64::consts::PI * (radius * radius - part.radius * part.radius);
        let volume = solid_volume(&topo, resized, 1e-3).unwrap();
        assert!(
            (volume - expected).abs() <= 1e-9 * expected,
            "{label}: volume {volume}, the chamfers re-limited {expected}"
        );
    }
}
