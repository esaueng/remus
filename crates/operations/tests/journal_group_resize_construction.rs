//! A boss resize that goes through its blend group journals construction
//! history, not inference.
//!
//! The part: a block with a boss standing on its corner edge and rising
//! past its top. The boss's seam with the block and the two block-top edges
//! that run into it are rounded in one fillet, and the boss's top rim in a
//! second. Resizing the boss wall then takes the group route (remove the
//! rounds, resize the sharp wall, round again).
//!
//! That route used to journal every binding as inferred, for two reasons:
//!
//! - the seam selection is several touching features, which the fillet
//!   builds a step at a time, and the stepwise fillet reported no face
//!   record at all, so the re-blend's history was read back from carriers;
//! - the rebuilt rounds were then matched to the removed ones by the
//!   result's adjacency.
//!
//! A consumer that accepts only construction history (an inferred binding
//! can move a stored selection onto a face the user never picked) lost
//! every name on the part to one resize. The stepwise fillet now composes
//! its steps' records, and the route names each rebuilt round from the
//! faces its builder was told to build it between.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeSet;

use remus_math::compact_sort::CompactSort;
use remus_math::vec::Vec3;
use remus_operations::blend_ops::{evolution_from_blend_origins, fillet_cascade};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::journal_ops::{
    ResizeRoute, resize_cylindrical_face_journaled_routed, solid_entity_keys,
};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{edge_to_face_map, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::{EntityKind, EventDraft, EvolutionDraft, OpId};
use remus_topology::naming::{PersistentRef, Provenance, Resolution, resolve};
use remus_topology::solid::SolidId;

const BOSS: f64 = 6.0;
const BLOCK_TOP: f64 = 26.0;
const BOSS_TOP: f64 = 35.0;
const ROUND: f64 = 2.0;

/// Whether `face` is the plane with outward `normal` at signed distance `d`.
fn is_plane(topo: &Topology, face: FaceId, normal: [f64; 3], d: f64) -> bool {
    let data = topo.face(face).unwrap();
    let &FaceSurface::Plane { normal: n, d: at } = data.surface() else {
        return false;
    };
    let sign = if data.is_reversed() { -1.0 } else { 1.0 };
    let outward = n * sign;
    (outward - Vec3::new(normal[0], normal[1], normal[2])).length() < 1e-9
        && (at * sign - d).abs() < 1e-9
}

fn is_wall(topo: &Topology, face: FaceId, radius: f64) -> bool {
    matches!(
        topo.face(face).unwrap().surface(),
        FaceSurface::Cylinder(cylinder) if (cylinder.radius() - radius).abs() < 1e-9
    )
}

/// The edges of `solid` between a face `a` accepts and a face `b` accepts.
fn edges_between(
    topo: &Topology,
    solid: SolidId,
    a: impl Fn(FaceId) -> bool,
    b: impl Fn(FaceId) -> bool,
) -> Vec<EdgeId> {
    let mut edges: Vec<EdgeId> = edge_to_face_map(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|(_, faces)| faces.iter().any(|&face| a(face)) && faces.iter().any(|&face| b(face)))
        .map(|(edge, _)| topo.edge_id_from_index(edge).unwrap())
        .collect();
    edges.compact_sort_by_key(|edge| edge.index());
    edges
}

/// The block with its corner boss, sharp.
fn sharp(topo: &mut Topology) -> SolidId {
    let block = make_box(topo, 30.0, 18.0, BLOCK_TOP).unwrap();
    let boss = make_cylinder(topo, BOSS, BOSS_TOP).unwrap();
    fuse_solids(topo, &[boss, block]).unwrap()
}

/// The boss's seam with the block and the two block-top edges meeting it.
fn seam(topo: &Topology, solid: SolidId, height: f64) -> Vec<EdgeId> {
    let top = |face| is_plane(topo, face, [0.0, 0.0, 1.0], height);
    let side = |face| {
        is_plane(topo, face, [-1.0, 0.0, 0.0], 0.0) || is_plane(topo, face, [0.0, -1.0, 0.0], 0.0)
    };
    let wall = |face| is_wall(topo, face, BOSS);
    let mut edges = edges_between(topo, solid, wall, |face| top(face) || side(face));
    edges.extend(edges_between(topo, solid, top, side));
    assert_eq!(edges.len(), 5, "the seam and the two top edges");
    edges
}

/// The part with its seam and its boss rim rounded.
fn rounded(topo: &mut Topology) -> SolidId {
    let sharp = sharp(topo);
    let seam = seam(topo, sharp, BLOCK_TOP);
    let seamed = fillet_cascade(topo, sharp, &seam, ROUND).unwrap().solid;
    round_rim(topo, seamed)
}

fn round_rim(topo: &mut Topology, seamed: SolidId) -> SolidId {
    let rim = edges_between(
        topo,
        seamed,
        |face| is_wall(topo, face, BOSS),
        |face| is_plane(topo, face, [0.0, 0.0, 1.0], BOSS_TOP),
    );
    assert!(!rim.is_empty(), "the boss keeps its top rim");
    fillet_cascade(topo, seamed, &rim, ROUND).unwrap().solid
}

/// Journals `solid` as one operation's output and returns that operation
/// with the solid's face and edge counts.
fn anchor(topo: &mut Topology, solid: SolidId) -> (OpId, usize, usize) {
    let keys = solid_entity_keys(topo, solid).unwrap();
    let pending = topo.journal_begin("fixture");
    let mut draft = EvolutionDraft::construction();
    draft.add_scope(keys.iter().copied());
    for &key in &keys {
        draft.push(key, EventDraft::Generated { sources: vec![] });
    }
    let op = topo.journal_record_evolution(pending, draft).unwrap();
    let count = |kind| keys.iter().filter(|key| key.kind == kind).count();
    (op, count(EntityKind::Face), count(EntityKind::Edge))
}

#[test]
fn a_stepwise_fillet_reports_the_composed_record_of_its_steps() {
    let mut topo = Topology::new();
    let sharp = sharp(&mut topo);
    let inputs: BTreeSet<usize> = solid_faces(&topo, sharp)
        .unwrap()
        .into_iter()
        .map(remus_topology::arena::Id::index)
        .collect();
    let seam = seam(&topo, sharp, BLOCK_TOP);
    let result = fillet_cascade(&mut topo, sharp, &seam, ROUND).unwrap();
    let origins = result
        .face_origins
        .as_ref()
        .expect("every step ran on a builder that records its faces");
    let map = evolution_from_blend_origins(&topo, result.solid, Some(origins), &[]).unwrap();
    assert!(map.origin.is_exact());
    assert!(map.unresolved.is_empty(), "{:?}", map.unresolved);
    assert!(map.deleted.is_empty(), "{:?}", map.deleted);
    // Every input face is carried by one result face, and the rounds are
    // the only other faces of the result.
    let carried: BTreeSet<usize> = map.modified.values().flatten().copied().collect();
    assert_eq!(
        map.modified.keys().copied().collect::<BTreeSet<_>>(),
        inputs
    );
    assert_eq!(carried.len(), inputs.len());
    let built: BTreeSet<usize> = map.generated.values().flatten().copied().collect();
    assert!(built.is_disjoint(&carried));
    let faces = solid_faces(&topo, result.solid).unwrap();
    assert_eq!(faces.len(), carried.len() + built.len());
    // A round is built between input faces, never between faces that only
    // an earlier step made.
    for sources in map.generated.keys() {
        assert!(inputs.contains(sources));
    }
    for &face in &built {
        let between = map
            .generated
            .values()
            .filter(|faces| faces.contains(&face))
            .count();
        assert!(
            (2..=3).contains(&between),
            "round {face} is built between {between} faces"
        );
    }
}

#[test]
fn a_boss_resize_through_its_blend_group_journals_construction_history() {
    let mut topo = Topology::new();
    let solid = rounded(&mut topo);
    let (op, face_count, edge_count) = anchor(&mut topo, solid);
    let kinds: Vec<&'static str> = (0..face_count)
        .map(|index| {
            let Resolution::Bound { entity, .. } = resolve(
                &topo,
                &PersistentRef::operation_output(op, EntityKind::Face, index),
            ) else {
                panic!("a fresh reference binds");
            };
            let face = topo.face_id_from_index(entity.index).unwrap();
            topo.face(face).unwrap().surface().type_tag()
        })
        .collect();
    let wall = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| is_wall(&topo, face, BOSS))
        .unwrap();

    let (resized, route) =
        resize_cylindrical_face_journaled_routed(&mut topo, solid, wall, 4.75).unwrap();

    // A consumer tells this history from a local resize's by the route.
    assert_eq!(route, ResizeRoute::Group);
    assert!(resized.map.origin.is_exact());
    assert!(resized.map.is_complete());
    let faces = solid_faces(&topo, resized.solid).unwrap();
    assert_eq!(faces.len(), face_count, "the edit keeps the face census");
    assert!(faces.iter().any(|&face| is_wall(&topo, face, 4.75)));
    let mut bound = BTreeSet::new();
    for (index, kind) in kinds.iter().enumerate() {
        let reference = PersistentRef::operation_output(op, EntityKind::Face, index);
        let Resolution::Bound {
            entity,
            provenance: Provenance::Construction,
        } = resolve(&topo, &reference)
        else {
            panic!("face {index}: {:?}", resolve(&topo, &reference));
        };
        let face = topo.face_id_from_index(entity.index).unwrap();
        assert!(faces.contains(&face));
        assert_eq!(topo.face(face).unwrap().surface().type_tag(), *kind);
        assert!(bound.insert(entity.index), "two names on one face");
    }
    // An edge either keeps its name by construction or is refused outright
    // (two edges between the same faces cannot be told apart by incidence);
    // none is carried by inference.
    let mut kept = 0;
    for index in 0..edge_count {
        match resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Edge, index),
        ) {
            Resolution::Bound {
                provenance: Provenance::Construction,
                ..
            } => kept += 1,
            Resolution::Bound { .. } => panic!("edge {index} is bound by inference"),
            _ => {}
        }
    }
    assert!(kept * 2 > edge_count, "{kept} of {edge_count} edges kept");
}

#[test]
fn a_wall_with_no_blend_group_reports_the_local_route() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, BOSS, BOSS_TOP).unwrap();
    let wall = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| is_wall(&topo, face, BOSS))
        .unwrap();
    let (resized, route) =
        resize_cylindrical_face_journaled_routed(&mut topo, solid, wall, 4.75).unwrap();
    assert_eq!(route, ResizeRoute::Local);
    assert!(resized.map.origin.is_exact());
}

/// OpenZCAD #3313. The consumer unifies the fuse before picking the five edges.
fn unified_junction(topo: &mut Topology, height: f64, cap: f64) -> SolidId {
    let block = make_box(topo, 30.0, 18.0, height).unwrap();
    let boss = make_cylinder(topo, BOSS, cap).unwrap();
    let sharp = fuse_solids(topo, &[boss, block]).unwrap();
    remus_operations::heal::unify_faces_checked(topo, sharp).unwrap();
    let edges = seam(topo, sharp, height);
    fillet_cascade(topo, sharp, &edges, ROUND).unwrap().solid
}

fn resize_wall(topo: &mut Topology, solid: SolidId, radius: f64) -> SolidId {
    let wall = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| is_wall(topo, f, BOSS))
        .unwrap();
    let resized =
        remus_operations::push_pull::resize_cylindrical_face(topo, solid, wall, radius).unwrap();
    assert!(
        solid_faces(topo, resized)
            .unwrap()
            .into_iter()
            .any(|f| is_wall(topo, f, radius))
    );
    resized
}

fn assert_plane(topo: &Topology, solid: SolidId, normal: [f64; 3], d: f64) -> FaceId {
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| is_plane(topo, f, normal, d))
        .expect("expected support plane")
}

/// A rebuilt seam at R9 used to drift one rounding step in U over its height,
/// leaving both directions of the generator without a SameParameter proof.
#[test]
fn replay_resize_after_front_move() {
    let topo = &mut Topology::new();
    let solid = unified_junction(topo, 24.0, 42.0);
    let normal = [0.0, -1.0, 0.0];
    let front = assert_plane(topo, solid, normal, 0.0);
    let moved = remus_operations::push_pull::move_faces(topo, solid, &[front], 3.0).unwrap();
    let before = remus_io::arena_io::serialize_solid(topo, moved).unwrap();
    let resized = resize_wall(topo, moved, 9.0);
    let wall = solid_faces(topo, resized)
        .unwrap()
        .into_iter()
        .find(|&f| is_wall(topo, f, 9.0))
        .unwrap();
    let uses = topo.pcurves_for_face(wall);
    assert!(uses.iter().any(|(edge, forward, _)| *forward
        && matches!(
            topo.edge(*edge).unwrap().curve(),
            remus_topology::edge::EdgeCurve::Line
        )
        && topo.pcurve_oriented(*edge, wall, false).is_some()));
    assert_plane(topo, resized, normal, 3.0);
    assert_eq!(
        before,
        remus_io::arena_io::serialize_solid(topo, moved).unwrap()
    );
}

/// The opposite vertical edge retains a line on each stationary plane.
/// Both uses must end at the new top even on the sampled cap-join route.
#[test]
fn replay_top_move_after_rimmed_boss_resize() {
    use remus_operations::face_move_quality::{
        FaceMoveApproximation, FaceMoveQuality, move_faces_with_quality,
    };
    let topo = &mut Topology::new();
    let solid = unified_junction(topo, BLOCK_TOP, BOSS_TOP);
    let rounded = round_rim(topo, solid);
    let resized = resize_wall(topo, rounded, 4.75);
    let normal = [0.0, 0.0, 1.0];
    let top = assert_plane(topo, resized, normal, BLOCK_TOP);
    let before = remus_io::arena_io::serialize_solid(topo, resized).unwrap();
    for (offset, expected) in [
        (-3.0, FaceMoveQuality::Exact),
        (2.0, FaceMoveQuality::Exact),
        (8.0, FaceMoveQuality::SampledCapJoin { stations: 256 }),
    ] {
        let moved = move_faces_with_quality(
            topo,
            resized,
            &[top],
            offset,
            Some(FaceMoveApproximation { stations: 256 }),
        )
        .unwrap();
        assert_eq!(moved.quality, expected);
        let image = moved.result.solid;
        assert_plane(topo, image, normal, BLOCK_TOP + offset);
        let uses = topo.pcurves_for_edge(far_edge(topo, image));
        assert_eq!(uses.len(), 2);
        assert_ne!(uses[0].1, uses[1].1);
        for (_, _, pc) in uses {
            assert!(((pc.t_end() - pc.t_start()).abs() - (BLOCK_TOP + offset)).abs() < 1e-9);
        }
        assert_eq!(
            before,
            remus_io::arena_io::serialize_solid(topo, resized).unwrap()
        );
    }
}

fn far_edge(topo: &Topology, solid: SolidId) -> EdgeId {
    let far = edges_between(
        topo,
        solid,
        |f| is_plane(topo, f, [1., 0., 0.], 30.),
        |f| is_plane(topo, f, [0., 1., 0.], 18.),
    );
    assert_eq!(far.len(), 1);
    far[0]
}

fn check_far_uses(topo: &Topology, solid: SolidId, edge: EdgeId) {
    use remus_topology::validation::{validate_same_parameter_strict, validate_same_range_strict};
    remus_io::step::write_step(topo, &[solid]).unwrap();
    let uses = topo.pcurves_for_edge(edge);
    assert_eq!(uses.len(), 2);
    for (face, forward, _) in uses {
        validate_same_parameter_strict(topo, edge, face, forward, 1e-7, 32).unwrap();
        validate_same_range_strict(topo, edge, face, forward, 1e-7).unwrap();
    }
}

fn move_saved_shoulder(scaled: bool) {
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::vec::Vec2;
    use remus_topology::pcurve::PCurve;
    let topo = &mut Topology::new();
    let solid = unified_junction(topo, BLOCK_TOP, BOSS_TOP);
    let rounded = round_rim(topo, solid);
    let resized = resize_wall(topo, rounded, 4.75);
    let edge = far_edge(topo, resized);
    let start_moves = topo
        .vertex(topo.edge(edge).unwrap().start())
        .unwrap()
        .point()
        .z()
        > 0.0;
    let uses: Vec<_> = topo
        .pcurves_for_edge(edge)
        .into_iter()
        .map(|(f, forward, p)| (f, forward, p.clone()))
        .collect();
    assert_eq!(uses.len(), 2);
    for (face, forward, pc) in uses {
        let Curve2D::Line(line) = pc.curve() else {
            panic!("expected line")
        };
        let (a, b) = (pc.t_start(), pc.t_end());
        let d = line.direction();
        let replacement = if scaled {
            // Saved lines can have a non-unit parameter speed. The normal
            // constructor would normalize it, so load the stored form.
            let mut data = serde_json::to_value(line).unwrap();
            data["direction"] = serde_json::to_value(d * 2.).unwrap();
            let loaded: Line2D = serde_json::from_value(data).unwrap();
            assert_eq!(loaded.direction(), d * 2.);
            PCurve::new(Curve2D::Line(loaded), a / 2., b / 2.)
        } else {
            let fixed = if start_moves == forward { b } else { a };
            let tilted = d + Vec2::new(-d.y(), d.x()) * 3.7e-9;
            let line = Line2D::new(line.evaluate(fixed) - tilted * fixed, tilted).unwrap();
            PCurve::new(Curve2D::Line(line), a, b)
        };
        topo.set_pcurve_oriented(edge, face, forward, replacement)
            .unwrap();
        if !scaled {
            break;
        }
    }
    let before = remus_io::arena_io::serialize_solid(topo, resized).unwrap();
    let topo = &mut Topology::new();
    let saved = remus_io::arena_io::deserialize_solid(&before, topo).unwrap();
    check_far_uses(topo, saved, far_edge(topo, saved));
    let original = remus_io::arena_io::serialize_solid(topo, saved).unwrap();
    let normal = [0., 0., 1.];
    let top = assert_plane(topo, saved, normal, BLOCK_TOP);
    let moved = remus_operations::push_pull::move_faces(topo, saved, &[top], 2.).unwrap();
    assert_plane(topo, moved, normal, BLOCK_TOP + 2.);
    check_far_uses(topo, moved, far_edge(topo, moved));
    assert_eq!(
        original,
        remus_io::arena_io::serialize_solid(topo, saved).unwrap()
    );
}

#[test]
fn replay_saved_scaled_line_parameters() {
    move_saved_shoulder(true);
}

#[test]
fn replay_saved_line_within_tolerance_at_the_old_top() {
    move_saved_shoulder(false);
}

#[test]
fn replay_oblique_planes_with_scaled_equations() {
    use remus_math::mat::Mat4;
    use remus_operations::transform::transform_solid;
    const SCALE: f64 = 32_768.;
    let topo = &mut Topology::new();
    let solid = unified_junction(topo, BLOCK_TOP, BOSS_TOP);
    let rounded = round_rim(topo, solid);
    let resized = resize_wall(topo, rounded, 4.75);
    let edge = far_edge(topo, resized);
    transform_solid(topo, resized, &Mat4::rotation_z(0.31)).unwrap();

    // Rescaling both sides of n · x = d leaves the plane unchanged.
    let faces = edge_to_face_map(topo, resized).unwrap();
    let sides = &faces[&edge.index()];
    assert_eq!(sides.len(), 2);
    for &face in sides {
        let &FaceSurface::Plane { normal, d } = topo.face(face).unwrap().surface() else {
            panic!("expected planar side")
        };
        topo.face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Plane {
                normal: normal * SCALE,
                d: d * SCALE,
            });
    }
    let normal = [0., 0., 1.];
    let top = assert_plane(topo, resized, normal, BLOCK_TOP);
    check_far_uses(topo, resized, edge);
    let moved = remus_operations::push_pull::move_faces(topo, resized, &[top], 2.).unwrap();
    assert_plane(topo, moved, normal, BLOCK_TOP + 2.);
    let side = |face: FaceId, distance: f64| {
        matches!(topo.face(face).unwrap().surface(),
        FaceSurface::Plane { d, .. } if (d.abs() / SCALE - distance).abs() < 1e-9)
    };
    let image = edges_between(topo, moved, |f| side(f, 30.), |f| side(f, 18.));
    assert_eq!(image.len(), 1);
    check_far_uses(topo, moved, image[0]);
    check_far_uses(topo, resized, edge);
}
