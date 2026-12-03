//! Regression: resizing a corner boss whose seams with its block are
//! rounded, through the blend-group route (remove the rounds to the sharp
//! part, resize the sharp wall exactly, round the seams again).
//!
//! The edit-qualify generator's block-and-corner-boss family refused every
//! such resize with `wall_boundary_curve`: the partial-wall certificate reads
//! the rounds' contact lines (degree-one NURBS) as boundary curves it does
//! not support, which is right (the rounds must be re-solved, not
//! re-trimmed), but the group route that re-solves them declined on two
//! defects of the removal:
//!
//! - The fillet engine leaves each round's end cap as a face of its own,
//!   coplanar with the block top or bottom it continues. Removal read the
//!   cap as a retained face the seam's sharp vertex does not lie on, so the
//!   round had no sharp parent ("the retained boundary ... has no sharp
//!   image"). The cylinder route now retries on a private copy whose
//!   coplanar faces are merged first, which changes no point of the body.
//! - A walked contact stored with a descending trim runs against its
//!   curve's tangent; the removal read the tangent alone and restored the
//!   sharp seam backwards on both faces sharing it (seed 741).
//!
//! Each edit is checked against its twin, the part built from scratch at the
//! new radius and rounded the same way: strict validation, closed manifold
//! meshes, the same face census, volumes within `1e-9`, and every B-rep
//! vertex of each body on a face of the other. A resize whose rounds do not
//! build on the merged copy keeps the refusal it had without the route, and
//! leaves the source byte for byte as it was.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;

use remus_io::arena_io::serialize_solid;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_offset::{OffsetError, UnsupportedMoveCause};
use remus_operations::OperationsError;
use remus_operations::blend_cluster::{recognize_blend_cluster, resize_cylinder_through_group};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::journal_ops::{move_faces_journaled, resize_cylindrical_face_journaled};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_convex_hull, make_cylinder};
use remus_operations::push_pull::resize_cylindrical_face;
use remus_operations::query::filter_filletable_edges;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::EntityKind;
use remus_topology::naming::{PersistentRef, Resolution, resolve};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// A generator part: a block with its corner at `min` standing on `z = 0`,
/// and a boss on the same plane, its seams with the block rounded at
/// `round`.
#[derive(Clone, Copy, Debug)]
struct Part {
    min: [f64; 2],
    size: [f64; 3],
    centre: [f64; 2],
    radius: f64,
    height: f64,
    round: f64,
}

/// Seed 568: an r11 boss level with the block, over its `x_min` and
/// `y_max` sides; the rounds end on the block's top and bottom.
const LEVEL: Part = Part {
    min: [-39.5, 32.0],
    size: [46.5, 65.0, 13.0],
    centre: [-43.25, 95.5],
    radius: 11.0,
    height: 13.0,
    round: 0.5,
};

/// Seed 205: an r4.5 boss rising past the block's top, just inside `x_min`
/// and over `y_min`; the rounds end on the block top and bottom.
const TALL: Part = Part {
    min: [28.5, 35.0],
    size: [33.5, 40.5, 19.0],
    centre: [29.0, 33.0],
    radius: 4.5,
    height: 30.5,
    round: 0.5,
};

/// Seed 741: an r5 boss level with the block, its axis on the block's
/// corner edge. Its rounds' walked contacts carry descending trims.
const CORNER: Part = Part {
    min: [38.0, -36.0],
    size: [46.5, 78.5, 17.5],
    centre: [38.0, -36.0],
    radius: 5.0,
    height: 17.5,
    round: 0.5,
};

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

/// The seams: vertical lines on the boss wall.
fn seams(topo: &Topology, solid: SolidId, part: Part) -> Vec<EdgeId> {
    let radial = |p: Point3| (p.x() - part.centre[0]).hypot(p.y() - part.centre[1]);
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            matches!(data.curve(), EdgeCurve::Line)
                && (a.x() - b.x()).abs() < 1e-9
                && (a.y() - b.y()).abs() < 1e-9
                && (a.z() - b.z()).abs() > 1e-9
                && (radial(a) - part.radius).abs() < 1e-9
                && (radial(b) - part.radius).abs() < 1e-9
        })
        .collect()
}

/// The part with its seams rounded.
fn rounded(topo: &mut Topology, part: Part) -> SolidId {
    let body = sharp(topo, part);
    let edges = seams(topo, body, part);
    let edges = filter_filletable_edges(topo, body, &edges).unwrap();
    assert!(!edges.is_empty(), "{part:?} has no seam");
    fillet_cascade(topo, body, &edges, part.round)
        .unwrap()
        .solid
}

fn wall(topo: &Topology, solid: SolidId, part: Part) -> FaceId {
    let walls: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(c)
                if (c.radius() - part.radius).abs() < 1e-9
                    && (c.origin().x() - part.centre[0]).abs() < 1e-9
                    && (c.origin().y() - part.centre[1]).abs() < 1e-9)
        })
        .collect();
    let [wall] = walls.as_slice() else {
        panic!("{part:?}: {} boss walls", walls.len());
    };
    *wall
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
    let span = |lo: f64, hi: f64| hi - lo;
    let x = span(
        part.min[0].min(part.centre[0] - 2.0 * part.radius),
        (part.min[0] + part.size[0]).max(part.centre[0] + 2.0 * part.radius),
    );
    let y = span(
        part.min[1].min(part.centre[1] - 2.0 * part.radius),
        (part.min[1] + part.size[1]).max(part.centre[1] + 2.0 * part.radius),
    );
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

/// Resize the rounded `part`'s boss to `radius` and check it against its
/// twin.
fn assert_resize_matches_twin(part: Part, radius: f64) {
    let label = format!("{part:?} -> r{radius}");
    let mut topo = Topology::new();
    let body = rounded(&mut topo, part);
    let boss = wall(&topo, body, part);
    let result = resize_cylindrical_face(&mut topo, body, boss, radius)
        .unwrap_or_else(|error| panic!("{label}: {error}"));

    let twin_part = Part { radius, ..part };
    let mut twin_topo = Topology::new();
    let twin = rounded(&mut twin_topo, twin_part);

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

#[test]
fn a_level_boss_with_rounded_seams_resizes_through_its_rounds() {
    assert_resize_matches_twin(LEVEL, 6.5);
    assert_resize_matches_twin(LEVEL, 16.5);
}

#[test]
fn a_tall_boss_with_rounded_seams_resizes_through_its_rounds() {
    assert_resize_matches_twin(TALL, 2.75);
    assert_resize_matches_twin(TALL, 5.5);
}

#[test]
fn a_corner_boss_whose_round_contacts_descend_resizes_through_its_rounds() {
    assert_resize_matches_twin(CORNER, 3.0);
    assert_resize_matches_twin(CORNER, 7.5);
}

/// Seed 205 grown to r6.75: the rounds do not build on the resized sharp
/// part. A group found only on the merged copy answers only when it builds,
/// so the route declines and the resize keeps the partial-wall certificate's
/// own refusal, as without the route; the source is untouched.
#[test]
fn a_resize_whose_rounds_do_not_rebuild_keeps_its_refusal_and_the_source() {
    let mut topo = Topology::new();
    let body = rounded(&mut topo, TALL);
    let boss = wall(&topo, body, TALL);
    let before = serialize_solid(&topo, body).unwrap();
    assert!(matches!(
        resize_cylinder_through_group(&mut topo, body, boss, 6.75),
        Ok(None)
    ));
    assert_eq!(serialize_solid(&topo, body).unwrap(), before);
    let error = resize_cylindrical_face(&mut topo, body, boss, 6.75).unwrap_err();
    assert!(
        matches!(
            error,
            OperationsError::Offset(OffsetError::UnsupportedMoveFace {
                cause: UnsupportedMoveCause::WallBoundaryCurve,
                ..
            })
        ),
        "unexpected refusal: {error:?}"
    );
    assert_eq!(serialize_solid(&topo, body).unwrap(), before);
}

/// The merged copy's history is carried back to the caller's faces: every
/// face of the result has an origin, every result face carries forward
/// from at most one source face, the boss wall and its rounds keep their
/// images, each round's end cap (merged into the block face it continues)
/// is recorded deleted, and every other block top or bottom piece is
/// modified into a face of its plane.
#[test]
fn the_merged_route_reports_the_history_of_every_source_face() {
    let mut topo = Topology::new();
    let body = rounded(&mut topo, TALL);
    let boss = wall(&topo, body, TALL);
    let sources = solid_faces(&topo, body).unwrap();
    let cluster = recognize_blend_cluster(&topo, body, boss).unwrap();
    let caps: Vec<usize> = cluster.boundary_faces.iter().map(|f| f.index()).collect();
    assert!(!caps.is_empty(), "the rounds end in caps");
    let edit = resize_cylinder_through_group(&mut topo, body, boss, 2.75)
        .unwrap()
        .expect("the group route takes the rounded boss");
    let outputs: Vec<usize> = solid_faces(&topo, edit.solid)
        .unwrap()
        .into_iter()
        .map(remus_topology::arena::Id::index)
        .collect();
    let history = &edit.evolution;
    assert!(history.accounts_for_result(outputs.clone()), "{history:?}");
    let mut sources_of: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (&input, images) in &history.modified {
        for &image in images {
            sources_of.entry(image).or_default().push(input);
        }
    }
    for (image, inputs) in &sources_of {
        assert_eq!(inputs.len(), 1, "face {image} has sources {inputs:?}");
    }
    let new_boss = wall(
        &topo,
        edit.solid,
        Part {
            radius: 2.75,
            ..TALL
        },
    );
    assert_eq!(
        history.modified.get(&boss.index()),
        Some(&vec![new_boss.index()])
    );
    for face in cluster.faces() {
        assert_eq!(
            history.modified.get(&face.index()).map(Vec::len),
            Some(1),
            "round face {}: {history:?}",
            face.index()
        );
    }
    for &cap in &caps {
        assert!(history.deleted.contains(&cap), "cap {cap}: {history:?}");
        assert!(!history.modified.contains_key(&cap), "cap {cap}");
    }
    for &face in &sources {
        let FaceSurface::Plane { normal, d } = topo.face(face).unwrap().surface() else {
            continue;
        };
        if normal.x().abs() > 1e-9 || normal.y().abs() > 1e-9 || caps.contains(&face.index()) {
            continue;
        }
        let level = d / normal.z();
        let images = history
            .modified
            .get(&face.index())
            .unwrap_or_else(|| panic!("face {} at z = {level} has no image", face.index()));
        for &image in images {
            assert!(outputs.contains(&image));
            let image = topo.face_id_from_index(image).unwrap();
            let FaceSurface::Plane { normal, d } = topo.face(image).unwrap().surface() else {
                panic!("face {} is modified into a curved face", face.index());
            };
            assert!((d / normal.z() - level).abs() < 1e-9);
        }
    }
}

/// The far `x = 62` side of `TALL` with a 22 × 10 pyramid on it whose apex
/// stands 5e-5 off the side: its four faces are within the face merge's
/// tolerance of the side, but not on it.
fn tall_with_shallow_pyramid(topo: &mut Topology) -> SolidId {
    with_shallow_pyramid(topo, TALL)
}

/// `part` rounded, with the pyramid fused onto its `x_max` side.
fn with_shallow_pyramid(topo: &mut Topology, part: Part) -> SolidId {
    let body = rounded(topo, part);
    let x = part.min[0] + part.size[0];
    let pyramid = make_convex_hull(
        topo,
        &[
            Point3::new(x, 44.0, 4.5),
            Point3::new(x, 66.0, 4.5),
            Point3::new(x, 66.0, 14.5),
            Point3::new(x, 44.0, 14.5),
            Point3::new(x + 5e-5, 55.0, 9.5),
        ],
    )
    .unwrap();
    boolean(topo, BooleanOp::Fuse, body, pyramid).unwrap()
}

fn max_x(topo: &Topology, solid: SolidId) -> f64 {
    solid_vertices(topo, solid)
        .unwrap()
        .into_iter()
        .map(|vertex| topo.vertex(vertex).unwrap().point().x())
        .fold(f64::NEG_INFINITY, f64::max)
}

/// Review of #2132: the end-cap merge merges only the rounds' caps into the
/// faces they continue, never another face of the body. The pyramid's faces
/// lie within the general face merge's tolerance of the side they stand
/// on; merging them would flatten the pyramid. The resize keeps the apex
/// (and matches the part built fresh with it), or refuses and leaves the
/// source as it was.
#[test]
fn the_cap_merge_leaves_a_shallow_pyramid_on_another_face() {
    let mut topo = Topology::new();
    let body = tall_with_shallow_pyramid(&mut topo);
    let apex = TALL.min[0] + TALL.size[0] + 5e-5;
    assert!((max_x(&topo, body) - apex).abs() < 1e-12);
    let boss = wall(&topo, body, TALL);
    let before = serialize_solid(&topo, body).unwrap();
    match resize_cylindrical_face(&mut topo, body, boss, 2.75) {
        Ok(result) => {
            assert!(
                (max_x(&topo, result) - apex).abs() < 1e-12,
                "the pyramid's apex moved to x = {}",
                max_x(&topo, result)
            );
            assert_sound(&topo, result, "pyramid");
            let mut twin_topo = Topology::new();
            let twin = with_shallow_pyramid(
                &mut twin_topo,
                Part {
                    radius: 2.75,
                    ..TALL
                },
            );
            assert_eq!(census(&topo, result), census(&twin_topo, twin));
            let (volume, expected) = (
                solid_volume(&topo, result, 1e-3).unwrap(),
                solid_volume(&twin_topo, twin, 1e-3).unwrap(),
            );
            assert!((volume - expected).abs() <= 1e-9 * expected);
        }
        Err(error) => {
            assert_ne!(
                error.refusal_kind(),
                remus_operations::RefusalKind::Limit,
                "{error:?}"
            );
            assert_eq!(serialize_solid(&topo, body).unwrap(), before);
        }
    }
}

/// The edge of the block's bottom and `x_max` side, as `(start, end)` in
/// either order.
fn find_bottom_x_max_edge(topo: &Topology, solid: SolidId, y_max: f64) -> Option<EdgeId> {
    let x = TALL.min[0] + TALL.size[0];
    let want = |p: Point3, y: f64| {
        (p.x() - x).abs() < 1e-9 && (p.y() - y).abs() < 1e-9 && p.z().abs() < 1e-9
    };
    solid_edges(topo, solid).unwrap().into_iter().find(|&edge| {
        let data = topo.edge(edge).unwrap();
        let a = topo.vertex(data.start()).unwrap().point();
        let b = topo.vertex(data.end()).unwrap().point();
        (want(a, TALL.min[1]) && want(b, y_max)) || (want(b, TALL.min[1]) && want(a, y_max))
    })
}

/// Review of #2132: a persistent reference to an edge the resize leaves as
/// it was keeps resolving through the journaled resize. The block bottom
/// takes the rounds' end caps into itself on the private copy; its history
/// still comes from the one face it continues, so the edge it shares with
/// the `x_max` side keeps its one pair of source faces.
#[test]
fn a_journaled_resize_keeps_a_reference_to_an_untouched_edge() {
    let mut topo = Topology::new();
    let body = rounded(&mut topo, TALL);
    // Anchor: a journaled move of the block's `y_max` side, away from the
    // boss, records every edge of the body.
    let y_max = TALL.min[1] + TALL.size[1];
    let side = solid_faces(&topo, body)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Plane { normal, d }
                if (normal.y().abs() - 1.0).abs() < 1e-12 && (d.abs() - y_max).abs() < 1e-9)
        })
        .unwrap();
    let moved = move_faces_journaled(&mut topo, body, &[side], 1.0).unwrap();
    let edge = find_bottom_x_max_edge(&topo, moved.solid, y_max + 1.0).unwrap();
    let reference = (0..usize::MAX)
        .map(|index| PersistentRef::operation_output(moved.op, EntityKind::Edge, index))
        .take_while(|reference| !matches!(resolve(&topo, reference), Resolution::NoMatch { .. }))
        .find(|reference| {
            matches!(resolve(&topo, reference), Resolution::Bound { entity, .. }
                if entity.index == edge.index())
        })
        .expect("the move records the edge");
    let (start, end) = {
        let data = topo.edge(edge).unwrap();
        (
            topo.vertex(data.start()).unwrap().point(),
            topo.vertex(data.end()).unwrap().point(),
        )
    };

    let boss = wall(&topo, moved.solid, TALL);
    let resized = resize_cylindrical_face_journaled(&mut topo, moved.solid, boss, 2.75).unwrap();
    let after = find_bottom_x_max_edge(&topo, resized.solid, y_max + 1.0).unwrap();
    let data = topo.edge(after).unwrap();
    assert_eq!(topo.vertex(data.start()).unwrap().point(), start);
    assert_eq!(topo.vertex(data.end()).unwrap().point(), end);
    match resolve(&topo, &reference) {
        Resolution::Bound { entity, .. } => assert_eq!(entity.index, after.index()),
        other => panic!("the reference to the untouched edge: {other:?}"),
    }
}

/// `TALL` rounded, with the straight edge between the bottom round's end
/// cap and the block bottom, from (33.031129, 35, 0) to (33.769696, 35, 0),
/// replaced by two edges through `(38, 40, 0)`: a coplanar partition of the
/// bottom that reaches well past the round. Returns the body and the
/// detour vertex's position.
fn tall_with_detoured_cap(topo: &mut Topology) -> (SolidId, Point3) {
    let body = rounded(topo, TALL);
    let near = |p: Point3, x: f64| {
        (p.x() - x).abs() < 1e-5 && (p.y() - 35.0).abs() < 1e-9 && p.z().abs() < 1e-9
    };
    let edge = solid_edges(topo, body)
        .unwrap()
        .into_iter()
        .find(|&edge| {
            let data = topo.edge(edge).unwrap();
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            matches!(data.curve(), EdgeCurve::Line)
                && ((near(a, 33.031_129) && near(b, 33.769_696))
                    || (near(b, 33.031_129) && near(a, 33.769_696)))
        })
        .expect("the cap's straight edge");
    let (start, end) = {
        let data = topo.edge(edge).unwrap();
        (data.start(), data.end())
    };
    let detour = Point3::new(38.0, 40.0, 0.0);
    let via = topo.add_vertex(Vertex::new(detour, 1e-7));
    let first = topo.add_edge(Edge::new(start, via, EdgeCurve::Line));
    let second = topo.add_edge(Edge::new(via, end, EdgeCurve::Line));
    let faces: Vec<FaceId> = solid_faces(topo, body)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            let wire = topo.face(face).unwrap().outer_wire();
            topo.wire(wire)
                .unwrap()
                .edges()
                .iter()
                .any(|oe| oe.edge() == edge)
        })
        .collect();
    assert_eq!(faces.len(), 2, "the edge bounds the cap and the bottom");
    for face in faces {
        let wire = topo.face(face).unwrap().outer_wire();
        let mut edges = Vec::new();
        for &oe in topo.wire(wire).unwrap().edges() {
            if oe.edge() != edge {
                edges.push(oe);
            } else if oe.is_forward() {
                edges.push(OrientedEdge::new(first, true));
                edges.push(OrientedEdge::new(second, true));
            } else {
                edges.push(OrientedEdge::new(second, false));
                edges.push(OrientedEdge::new(first, false));
            }
        }
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        let holes = topo.face(face).unwrap().inner_wires().to_vec();
        topo.set_face_boundary_wires(face, wire, holes).unwrap();
    }
    assert!(validate_solid(topo, body).unwrap().is_valid());
    (body, detour)
}

/// Faces of `solid` with a vertex at `point`.
fn faces_at(topo: &Topology, solid: SolidId, point: Point3) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            let data = topo.face(face).unwrap();
            std::iter::once(data.outer_wire())
                .chain(data.inner_wires().iter().copied())
                .flat_map(|wire| topo.wire(wire).unwrap().edges().to_vec())
                .any(|oe| {
                    let edge = topo.edge(oe.edge()).unwrap();
                    [edge.start(), edge.end()]
                        .iter()
                        .any(|&v| (topo.vertex(v).unwrap().point() - point).length() < 1e-9)
                })
        })
        .collect()
}

/// Re-check of #2132: a coplanar face beside a round that is not the end
/// cap the round left (the bottom cap's straight edge rerouted through a
/// vertex 7 mm away) is never merged as one. The journaled resize keeps the
/// partition and references to both faces of it still resolve, or it
/// refuses with the source unchanged.
#[test]
fn a_coplanar_partition_past_the_round_is_not_merged_as_a_cap() {
    let mut topo = Topology::new();
    let (body, detour) = tall_with_detoured_cap(&mut topo);
    let y_max = TALL.min[1] + TALL.size[1];
    let side = solid_faces(&topo, body)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Plane { normal, d }
                if (normal.y().abs() - 1.0).abs() < 1e-12 && (d.abs() - y_max).abs() < 1e-9)
        })
        .unwrap();
    let moved = move_faces_journaled(&mut topo, body, &[side], 1.0).unwrap();
    let partition = faces_at(&topo, moved.solid, detour);
    assert_eq!(partition.len(), 2);
    let references: Vec<PersistentRef> = partition
        .iter()
        .map(|&face| {
            (0..usize::MAX)
                .map(|index| PersistentRef::operation_output(moved.op, EntityKind::Face, index))
                .take_while(|reference| {
                    !matches!(resolve(&topo, reference), Resolution::NoMatch { .. })
                })
                .find(|reference| {
                    matches!(resolve(&topo, reference), Resolution::Bound { entity, .. }
                        if entity.index == face.index())
                })
                .expect("the move records the face")
        })
        .collect();
    let boss = wall(&topo, moved.solid, TALL);
    let before = serialize_solid(&topo, moved.solid).unwrap();
    match resize_cylindrical_face_journaled(&mut topo, moved.solid, boss, 2.75) {
        Ok(resized) => {
            let kept = faces_at(&topo, resized.solid, detour);
            assert_eq!(kept.len(), 2, "the partition's vertex is gone");
            for reference in &references {
                match resolve(&topo, reference) {
                    Resolution::Bound { entity, .. } => assert!(
                        kept.iter().any(|face| face.index() == entity.index),
                        "{reference:?} moved off the partition"
                    ),
                    other => panic!("{reference:?}: {other:?}"),
                }
            }
            assert_sound(&topo, resized.solid, "partition");
        }
        Err(error) => {
            assert_ne!(
                error.refusal_kind(),
                remus_operations::RefusalKind::Limit,
                "{error:?}"
            );
            assert_eq!(serialize_solid(&topo, moved.solid).unwrap(), before);
        }
    }
}
