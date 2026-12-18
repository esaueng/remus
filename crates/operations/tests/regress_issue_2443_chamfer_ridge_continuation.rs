//! A chamfer of one piece of a split ridge must not bevel the rest (#2443).
//!
//! A boss tangent to a block side splits the block's edge along that side
//! at the tangent point: two collinear edges between the same two faces.
//! Chamfering the short piece alone used to come back from `chamfer_v2`'s
//! analytic prism cutter with the whole ridge bevelled, the unselected long
//! piece included (seeds 89 and 882 of the blend qualifier's block-boss
//! family, every rung). The selection ends inside its tangent chain, so the
//! answer is `ChamferTangentChainRequired` naming the chain, with the input
//! unchanged; the whole chain, and an edge that is a ridge of its own, still
//! chamfer.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeSet;

use remus_math::compact_sort::CompactSort;
use remus_math::mat::Mat4;
use remus_operations::OperationsError;
use remus_operations::blend_ops::{
    chamfer_v2, chamfer_v2_tangent_chain, planar_chamfer_with_origins,
};
use remus_operations::chamfer::{chamfer, chamfer_asymmetric};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::{face_content_digest, solid_volume};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::solid::SolidId;

/// A block with a boss tangent to one of its sides, as the qualifier builds
/// it: the boss fused on and the coplanar faces unified.
struct Part {
    block_min: [f64; 2],
    size: [f64; 3],
    center: [f64; 2],
    radius: f64,
    height: f64,
    /// `(y, z)` of the split ridge, which runs along `x`.
    ridge: [f64; 2],
    /// Where along `x` the boss touches the ridge's side.
    split: f64,
    /// The rung distances the qualifier tries.
    rungs: [f64; 6],
}

/// Seed 89: a full-height boss tangent to the back side, the split ridge
/// the back edge of the top.
const SEED_89: Part = Part {
    block_min: [-7.0, -3.0],
    size: [53.0, 69.0, 26.0],
    center: [42.0, 57.75],
    radius: 8.25,
    height: 26.0,
    ridge: [66.0, 26.0],
    split: 42.0,
    rungs: [0.34375, 0.65625, 1.25, 2.46875, 4.125, 6.59375],
};

/// Seed 882: a shorter boss tangent to the front side, the split ridge the
/// front edge of the bottom.
const SEED_882: Part = Part {
    block_min: [-7.0, 7.5],
    size: [33.0, 37.5, 33.5],
    center: [23.0, 15.0],
    radius: 7.5,
    height: 19.5,
    ridge: [7.5, 0.0],
    split: 23.0,
    rungs: [0.3125, 0.59375, 1.125, 2.25, 3.75, 6.0],
};

fn build(topo: &mut Topology, part: &Part) -> SolidId {
    let body = make_box(topo, part.size[0], part.size[1], part.size[2]).unwrap();
    transform_solid(
        topo,
        body,
        &Mat4::translation(part.block_min[0], part.block_min[1], 0.0),
    )
    .unwrap();
    let post = make_cylinder(topo, part.radius, part.height).unwrap();
    transform_solid(
        topo,
        post,
        &Mat4::translation(part.center[0], part.center[1], 0.0),
    )
    .unwrap();
    let fused = fuse_solids(topo, &[body, post]).unwrap();
    unify_faces_checked(topo, fused).unwrap();
    fused
}

/// The straight edges along `x` at `(y, z)`, as `(x_min, x_max, edge)`
/// sorted by `x`.
fn line_edges_along_x(topo: &Topology, body: SolidId, y: f64, z: f64) -> Vec<(f64, f64, EdgeId)> {
    let mut found: Vec<(f64, f64, EdgeId)> = solid_edges(topo, body)
        .unwrap()
        .into_iter()
        .filter_map(|id| {
            let edge = topo.edge(id).unwrap();
            if !matches!(edge.curve(), EdgeCurve::Line) {
                return None;
            }
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            let on = |p: remus_math::vec::Point3| (p.y() - y).abs() + (p.z() - z).abs() < 1e-9;
            (on(a) && on(b)).then(|| (a.x().min(b.x()), a.x().max(b.x()), id))
        })
        .collect();
    found.compact_sort_by(|p, q| p.0.total_cmp(&q.0));
    found
}

/// The split ridge's two pieces: `(short, long)`, the short one between the
/// tangent point and the block corner.
fn split_ridge(topo: &Topology, body: SolidId, part: &Part) -> (EdgeId, EdgeId) {
    let pieces = line_edges_along_x(topo, body, part.ridge[0], part.ridge[1]);
    let x_max = part.block_min[0] + part.size[0];
    assert_eq!(pieces.len(), 2, "the ridge is split once: {pieces:?}");
    let (long, short) = (pieces[0], pieces[1]);
    assert!((long.0 - part.block_min[0]).abs() < 1e-9 && (long.1 - part.split).abs() < 1e-9);
    assert!((short.0 - part.split).abs() < 1e-9 && (short.1 - x_max).abs() < 1e-9);
    (short.2, long.2)
}

/// Everything a refused chamfer must leave as it was.
fn fingerprint(topo: &Topology, body: SolidId) -> (Vec<String>, usize, u64) {
    let faces = solid_faces(topo, body)
        .unwrap()
        .into_iter()
        .map(|f| face_content_digest(topo, f).unwrap().to_hex())
        .collect();
    let edges = solid_edges(topo, body).unwrap().len();
    let volume = solid_volume(topo, body, 0.01).unwrap().to_bits();
    (faces, edges, volume)
}

fn assert_chain_required(
    result: Result<remus_operations::blend_ops::BlendResult, OperationsError>,
    short: EdgeId,
    long: EdgeId,
) {
    match result {
        Err(OperationsError::ChamferTangentChainRequired {
            selected, chain, ..
        }) => {
            assert_eq!(selected, [short.index()]);
            let chain: BTreeSet<usize> = chain.into_iter().collect();
            assert_eq!(chain, BTreeSet::from([short.index(), long.index()]));
        }
        Ok(result) => panic!(
            "expected the tangent chain to be required, got a {:?} result",
            result.engine
        ),
        Err(other) => panic!("expected the tangent chain to be required, got {other}"),
    }
}

/// Before #2443 `chamfer_v2` returned the ridge bevelled end to end through
/// its analytic cutter (volume ½d²·53 on seed 89 where the short piece
/// alone allows at most ½d²·4); every rung is now the typed refusal, with
/// the input unchanged.
#[test]
fn one_piece_of_a_split_ridge_names_its_chain_and_leaves_the_input() {
    for part in [&SEED_89, &SEED_882] {
        for &distance in &part.rungs {
            let mut topo = Topology::new();
            let body = build(&mut topo, part);
            let (short, long) = split_ridge(&topo, body, part);
            let before = fingerprint(&topo, body);
            assert_chain_required(
                chamfer_v2(&mut topo, body, &[short], distance, distance),
                short,
                long,
            );
            assert_eq!(fingerprint(&topo, body), before, "d={distance}");
            // Unequal setbacks take the same route.
            assert_chain_required(
                chamfer_v2(&mut topo, body, &[short], distance, 0.75 * distance),
                short,
                long,
            );
            assert_eq!(fingerprint(&topo, body), before, "d={distance}");
        }
    }
}

/// The route the WASM `chamfer` binding takes: the planar bevel first, then
/// `chamfer_v2`. Neither may return the ridge bevelled; the planar engines
/// refuse without touching the input.
#[test]
fn the_binding_route_and_the_planar_engine_refuse_too() {
    for part in [&SEED_89, &SEED_882] {
        for &distance in &part.rungs[..2] {
            let mut topo = Topology::new();
            let body = build(&mut topo, part);
            let (short, long) = split_ridge(&topo, body, part);
            let before = fingerprint(&topo, body);
            assert!(planar_chamfer_with_origins(&mut topo, body, &[short], distance).is_err());
            assert_eq!(fingerprint(&topo, body), before);
            assert!(chamfer(&mut topo, body, &[short], distance).is_err());
            assert_eq!(fingerprint(&topo, body), before);
            assert!(chamfer_asymmetric(&mut topo, body, &[short], distance, distance).is_err());
            assert_eq!(fingerprint(&topo, body), before);
            assert_chain_required(
                chamfer_v2(&mut topo, body, &[short], distance, distance),
                short,
                long,
            );
            assert_eq!(fingerprint(&topo, body), before);
        }
    }
}

/// The refusal does not depend on where the part lies or its size.
#[test]
fn the_refusal_holds_when_the_part_is_moved() {
    for scale in [0.01, 1.0, 100.0] {
        let mut topo = Topology::new();
        let body = build(&mut topo, &SEED_89);
        let (short, long) = split_ridge(&topo, body, &SEED_89);
        transform_solid(
            &mut topo,
            body,
            &(Mat4::translation(1.0e3 * scale, -2.0e3 * scale, 5.0e2 * scale)
                * Mat4::rotation_z(std::f64::consts::FRAC_PI_2)
                * Mat4::scale(scale, scale, scale)),
        )
        .unwrap();
        let before = fingerprint(&topo, body);
        let distance = 0.65625 * scale;
        assert_chain_required(
            chamfer_v2(&mut topo, body, &[short], distance, distance),
            short,
            long,
        );
        assert_eq!(fingerprint(&topo, body), before, "scale={scale}");
    }
}

/// Tilted off the axes, no engine builds the piece (the analytic cutters
/// qualify only this part's axis-aligned frame); it is still a refusal
/// with the input unchanged, never the ridge bevelled.
#[test]
fn a_tilted_part_refuses_without_change() {
    let mut topo = Topology::new();
    let body = build(&mut topo, &SEED_89);
    let (short, _) = split_ridge(&topo, body, &SEED_89);
    transform_solid(
        &mut topo,
        body,
        &(Mat4::translation(13.0, -7.0, 3.0) * Mat4::rotation_z(0.41) * Mat4::rotation_x(-0.27)),
    )
    .unwrap();
    let before = fingerprint(&topo, body);
    assert!(chamfer_v2(&mut topo, body, &[short], 0.65625, 0.65625).is_err());
    assert_eq!(fingerprint(&topo, body), before);
}

/// Removed volume of a right-angle ridge of length `length` chamfered by
/// `distance`, ends square to it.
fn prism(distance: f64, length: f64) -> f64 {
    0.5 * distance * distance * length
}

/// Selecting the whole chain, or asking for it, chamfers the whole ridge:
/// the boss is clear of the bevel at these sizes, so it removes the ridge's
/// prism exactly.
#[test]
fn the_whole_chain_still_chamfers() {
    for part in [&SEED_89, &SEED_882] {
        for &distance in &part.rungs[..2] {
            for whole in [false, true] {
                let mut topo = Topology::new();
                let body = build(&mut topo, part);
                let (short, long) = split_ridge(&topo, body, part);
                let volume = solid_volume(&topo, body, 0.001).unwrap();
                let result = if whole {
                    chamfer_v2(&mut topo, body, &[short, long], distance, distance)
                } else {
                    chamfer_v2_tangent_chain(&mut topo, body, &[short], distance, distance)
                }
                .expect("the whole ridge chamfers");
                assert!(!result.is_partial);
                assert!(validate_solid(&topo, result.solid).unwrap().is_valid());
                let removed = volume - solid_volume(&topo, result.solid, 0.001).unwrap();
                let expected = prism(distance, part.size[0]);
                assert!(
                    (removed - expected).abs() < 1e-6 * expected.max(1.0),
                    "d={distance}: removed {removed}, expected {expected}"
                );
            }
        }
    }
}

/// A ridge of its own on the same part (the edge opposite the split one,
/// along the whole block) chamfers as before.
#[test]
fn an_unsplit_ridge_on_the_same_part_still_chamfers() {
    for part in [&SEED_89, &SEED_882] {
        let opposite = part.block_min[1]
            + if (part.ridge[0] - part.block_min[1]).abs() < 1e-9 {
                part.size[1]
            } else {
                0.0
            };
        let distance = part.rungs[1];
        let mut topo = Topology::new();
        let body = build(&mut topo, part);
        let pieces = line_edges_along_x(&topo, body, opposite, part.ridge[1]);
        assert_eq!(pieces.len(), 1, "{pieces:?}");
        let edge = pieces[0].2;
        let volume = solid_volume(&topo, body, 0.001).unwrap();
        let result = chamfer_v2(&mut topo, body, &[edge], distance, distance)
            .expect("a ridge with nothing past its ends");
        assert_eq!(result.succeeded, [edge]);
        assert!(validate_solid(&topo, result.solid).unwrap().is_valid());
        let removed = volume - solid_volume(&topo, result.solid, 0.001).unwrap();
        let expected = prism(distance, part.size[0]);
        assert!(
            (removed - expected).abs() < 1e-6 * expected.max(1.0),
            "removed {removed}, expected {expected}"
        );
    }
}

// At this placement the cutter can refuse before producing a candidate.
// The translated-box unit test exercises the guard on a built bevel.
// Compare live geometry here: rollback deliberately retains retired slots.
#[test]
fn a_far_offset_refusal_preserves_live_geometry() {
    let live_geometry = |topo: &Topology| {
        let image = topo.image_view();
        format!(
            "{:?}{:?}{:?}",
            image
                .vertices
                .iter()
                .filter(|item| item.2)
                .collect::<Vec<_>>(),
            image.edges.iter().filter(|item| item.2).collect::<Vec<_>>(),
            image.faces.iter().filter(|item| item.2).collect::<Vec<_>>(),
        )
    };
    for x in [-1.0e12, 1.0e12] {
        let mut topo = Topology::new();
        let body = build(&mut topo, &SEED_89);
        let (short, _) = split_ridge(&topo, body, &SEED_89);
        transform_solid(&mut topo, body, &Mat4::translation(x, 0.0, 0.0)).unwrap();
        let before = solid_edges(&topo, body).unwrap();
        let geometry = live_geometry(&topo);
        assert!(matches!(
            chamfer_v2(&mut topo, body, &[short], 0.01, 0.01),
            Err(OperationsError::Unsupported {
                operation: "chamfer",
                ..
            })
        ));
        assert_eq!(solid_edges(&topo, body).unwrap(), before);
        assert_eq!(live_geometry(&topo), geometry);
    }
}

#[test]
fn split_ridge_diagnosis_requires_a_buildable_chain() {
    let mut topo = Topology::new();
    let body = build(&mut topo, &SEED_89);
    let (short, _) = split_ridge(&topo, body, &SEED_89);
    let before = fingerprint(&topo, body);
    for distance in [0.0, -1.0, f64::NAN, f64::INFINITY, 100.0] {
        assert!(matches!(
            chamfer_v2(&mut topo, body, &[short], distance, distance),
            Err(OperationsError::InvalidInput { .. })
        ));
        assert_eq!(fingerprint(&topo, body), before);
    }
}
