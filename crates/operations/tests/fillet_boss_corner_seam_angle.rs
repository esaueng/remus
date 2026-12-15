//! The boss corner wherever the boss's parameter seam lies.
//!
//! A 30 x 18 x 24 block fused with an R12 cylinder standing on its corner
//! edge: the cylinder meets the block in a concave ruling up the y = 0 wall,
//! a concave quarter arc across the top and a ruling down the x = 0 wall.
//! Rounding the straight convex top edge along y = 0 together with the arc
//! and the ruling below it is one corner: the seam blend builds the concave
//! runs and the convex round closes the corner over a rolling-ball patch
//! (`remus_blend`'s boss corner).
//!
//! `make_cylinder` puts the seam at +X, where the block's corner cuts the
//! cylinder, and the fuse then leaves the boss's side as one face. Turned
//! about its axis the cylinder is the same solid, but the fuse keeps its side
//! in pieces: the band above the block's top, the part beside the block
//! (split again where the seam runs down it) and the top arc cut where they
//! meet. The seam blend wants one face carrying the whole concave chain and
//! the boss corner one boss face, so the selection was refused
//! (`unsupported-vertex-blend`) for every seam angle but the corner's (and
//! 90°, which the fuse also leaves whole).
//!
//! At every seam angle — at the corner, beside it inside the corner patch,
//! on the block, at the far corner and out past the block — and at two
//! radii, the fillet must build the same faces as with the seam at the
//! corner, enclose the same material, validate and tessellate closed, keep
//! a face record that reads from the input's faces (each built face naming
//! only the boss pieces its run borders), leave no solids from a refused
//! attempt and leave the input as it was.
//!
//! The merged-boss retry must not widen a selection: one that stops partway
//! along the cut top arc stays refused, as does one whose blend keeps no
//! face record.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::{BTreeMap, BTreeSet};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::blend_ops::{BlendError, fillet_cascade};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceId;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;
use remus_topology::validation::validate_shell_closed;

const BOSS: f64 = 12.0;
const TOP: f64 = 24.0;

/// Seam angles about the boss axis, degrees from +X (the block's corner).
/// 2° puts the seam through the corner patch, away from its middle; −135°
/// is the far side of the boss, out past the block.
const SEAM_ANGLES: [f64; 6] = [0.0, 2.0, 30.0, 90.0, 180.0, -135.0];

const RADII: [f64; 2] = [1.0, 2.0];

/// The block with the boss turned `seam_deg` about its axis.
fn body(topo: &mut Topology, seam_deg: f64) -> SolidId {
    let boss = make_cylinder(topo, BOSS, 40.0).unwrap();
    transform_solid(topo, boss, &Mat4::rotation_z(seam_deg.to_radians())).unwrap();
    let block = make_box(topo, 30.0, 18.0, TOP).unwrap();
    boolean(topo, BooleanOp::Fuse, block, boss).unwrap()
}

fn ends(topo: &Topology, edge: EdgeId) -> (Point3, Point3) {
    let data = topo.edge(edge).unwrap();
    (
        topo.vertex(data.start()).unwrap().point(),
        topo.vertex(data.end()).unwrap().point(),
    )
}

fn edge_between(topo: &Topology, solid: SolidId, a: Point3, b: Point3) -> EdgeId {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&edge| {
            let (p, q) = ends(topo, edge);
            ((p - a).length() < 1e-6 && (q - b).length() < 1e-6)
                || ((p - b).length() < 1e-6 && (q - a).length() < 1e-6)
        })
        .unwrap_or_else(|| panic!("edge {a:?} -- {b:?}"))
}

/// The pieces of the concave top arc, each with the angles (degrees from
/// +X) of its two ends, lower first.
fn arc_pieces(topo: &Topology, solid: SolidId) -> Vec<(EdgeId, f64, f64)> {
    let on_arc = |q: Point3| {
        (q.z() - TOP).abs() < 1e-6
            && (q.x().hypot(q.y()) - BOSS).abs() < 1e-6
            && q.x() > -1e-6
            && q.y() > -1e-6
    };
    let angle = |q: Point3| q.y().atan2(q.x()).to_degrees();
    let pieces: Vec<(EdgeId, f64, f64)> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|edge| {
            let (a, b) = ends(topo, edge);
            (matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(_))
                && on_arc(a)
                && on_arc(b))
            .then(|| (edge, angle(a).min(angle(b)), angle(a).max(angle(b))))
        })
        .collect();
    assert!(!pieces.is_empty(), "no top arc");
    pieces
}

/// The convex top edge along y = 0, the concave ruling below its end and
/// the pieces of the concave top arc `keep` takes (by their end angles).
fn selection_keeping(
    topo: &Topology,
    solid: SolidId,
    keep: impl Fn(f64, f64) -> bool,
) -> Vec<EdgeId> {
    let p = Point3::new;
    let mut edges = vec![
        edge_between(topo, solid, p(BOSS, 0.0, TOP), p(30.0, 0.0, TOP)),
        edge_between(topo, solid, p(BOSS, 0.0, TOP), p(BOSS, 0.0, 0.0)),
    ];
    edges.extend(
        arc_pieces(topo, solid)
            .into_iter()
            .filter(|&(_, lo, hi)| keep(lo, hi))
            .map(|(edge, ..)| edge),
    );
    edges
}

/// The whole selection: every piece of the arc.
fn selection(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    selection_keeping(topo, solid, |_, _| true)
}

fn live_solids(topo: &Topology) -> usize {
    topo.solids().iter().count()
}

/// Live wires no live face holds as a boundary.
fn standalone_wires(topo: &Topology) -> usize {
    let held: BTreeSet<usize> = topo
        .faces()
        .iter()
        .flat_map(|(_, face)| {
            std::iter::once(face.outer_wire())
                .chain(face.inner_wires().iter().copied())
                .map(remus_topology::wire::WireId::index)
        })
        .collect();
    topo.wires()
        .iter()
        .filter(|(wire, _)| !held.contains(&wire.index()))
        .count()
}

/// Deletes every live solid, then counts what is still live: faces and
/// wires (loose faces the blend engine leaves, at every seam angle), and
/// edges no live wire uses and vertices no live edge uses, which nothing
/// can reach any more.
fn left_after_deleting_every_solid(topo: &mut Topology) -> [usize; 4] {
    let solids: Vec<SolidId> = topo.solids().iter().map(|(id, _)| id).collect();
    for solid in solids {
        topo.delete_solid(solid).unwrap();
    }
    let used_edges: BTreeSet<usize> = topo
        .wires()
        .iter()
        .flat_map(|(_, wire)| wire.edges().iter().map(|edge| edge.edge().index()))
        .collect();
    let used_vertices: BTreeSet<usize> = topo
        .edges()
        .iter()
        .flat_map(|(_, edge)| [edge.start().index(), edge.end().index()])
        .collect();
    [
        topo.faces().len(),
        topo.wires().len(),
        topo.edges()
            .iter()
            .filter(|(edge, _)| !used_edges.contains(&edge.index()))
            .count(),
        topo.vertices()
            .iter()
            .filter(|(vertex, _)| !used_vertices.contains(&vertex.index()))
            .count(),
    ]
}

/// The face sources each built face must name, by its surface: the faces
/// bordering the selected edges its run lies along.
fn expected_sources(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    edges: &[EdgeId],
    face: FaceId,
) -> BTreeSet<usize> {
    let faces_of = |edge: EdgeId, planar: bool| -> Vec<usize> {
        adjacency
            .faces_for_edge(edge)
            .iter()
            .filter(|f| topo.face(**f).unwrap().surface().is_planar() == planar)
            .map(|f| f.index())
            .collect()
    };
    let wall: BTreeSet<usize> = faces_of(edges[1], true).into_iter().collect();
    let ruling_piece: BTreeSet<usize> = faces_of(edges[1], false).into_iter().collect();
    let top: BTreeSet<usize> = faces_of(edges[2], true).into_iter().collect();
    let arc_pieces: BTreeSet<usize> = edges[2..]
        .iter()
        .flat_map(|&edge| faces_of(edge, false))
        .collect();
    let union = |sets: &[&BTreeSet<usize>]| sets.iter().flat_map(|s| s.iter().copied()).collect();
    match topo.face(face).unwrap().surface() {
        FaceSurface::Torus(_) => union(&[&top, &arc_pieces]),
        FaceSurface::Nurbs(_) => union(&[&top, &wall, &arc_pieces, &ruling_piece]),
        FaceSurface::Cylinder(c) if c.axis().z().abs() > 0.9 => union(&[&wall, &ruling_piece]),
        FaceSurface::Cylinder(_) => union(&[&top, &wall]),
        other => panic!("unexpected built face {}", other.type_tag()),
    }
}

fn census(topo: &Topology, solid: SolidId) -> BTreeMap<&'static str, usize> {
    let mut census = BTreeMap::new();
    for face in solid_faces(topo, solid).unwrap() {
        *census
            .entry(topo.face(face).unwrap().surface().type_tag())
            .or_insert(0) += 1;
    }
    census
}

/// Probes round the corner: through the convex round, the corner patch and
/// the concave bands on either side of it.
fn probes(radius: f64) -> Vec<Point3> {
    let t = |n: i32, lo: f64, hi: f64| lo + (hi - lo) * f64::from(n) / 5.0;
    let mut points = Vec::new();
    for i in 0..6 {
        for j in 0..6 {
            for k in 0..6 {
                points.push(Point3::new(
                    t(i, BOSS - 0.6 * radius, BOSS + 2.2 * radius),
                    t(j, -1.6 * radius, 1.6 * radius),
                    t(k, TOP - 1.6 * radius, TOP + 1.6 * radius),
                ));
            }
        }
    }
    points
}

struct Built {
    census: BTreeMap<&'static str, usize>,
    volume: f64,
    inside: Vec<Option<bool>>,
    /// Wires the fillet left live with no face holding them.
    standalone_wires: usize,
    /// Once every solid is deleted: faces and wires left, and edges and
    /// vertices left that nothing uses.
    left_after_delete: [usize; 4],
}

fn build(seam_deg: f64, radius: f64) -> Built {
    let label = format!("seam {seam_deg}°, R{radius}");
    let mut topo = Topology::new();
    let input = body(&mut topo, seam_deg);
    let input_faces = solid_faces(&topo, input).unwrap();
    let input_volume = solid_volume(&topo, input, 0.01).unwrap();
    let edges = selection(&topo, input);
    let adjacency = AdjacencyIndex::build(&topo, input).unwrap();
    let live_before = live_solids(&topo);
    let whole_boss = census(&topo, input)["cylinder"] == 1;

    let result = fillet_cascade(&mut topo, input, &edges, radius)
        .unwrap_or_else(|error| panic!("{label}: {error:?}"));
    let solid = result.solid;
    // On a whole boss both steps commit (seam and corner). On a split
    // boss the first attempt refuses and must leave nothing behind. The
    // merged-boss retry retires its own intermediates and keeps one result.
    let added = if whole_boss { 2 } else { 1 };
    assert_eq!(
        live_solids(&topo),
        live_before + added,
        "{label}: live solids"
    );

    // The input is untouched.
    assert_eq!(
        solid_faces(&topo, input).unwrap(),
        input_faces,
        "{label}: input faces"
    );
    assert!(
        validate_solid(&topo, input).unwrap().is_valid(),
        "{label}: input invalid"
    );

    let shell = topo
        .shell(topo.solid(solid).unwrap().outer_shell())
        .unwrap();
    assert!(
        validate_shell_closed(shell, &topo).is_ok(),
        "{label}: open shell"
    );
    let report = validate_solid(&topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let mesh = tessellate_solid(&topo, solid, 0.02).unwrap();
    assert_eq!(
        boundary_edge_count(&mesh),
        0,
        "{label}: mesh boundary edges"
    );
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{label}: non-manifold mesh edges"
    );

    // The record reads from the input's faces: each input face survives or
    // is deleted, and every face the fillet built names input faces.
    let origins = result
        .face_origins
        .as_ref()
        .unwrap_or_else(|| panic!("{label}: no face record"));
    let output: Vec<FaceId> = solid_faces(&topo, solid).unwrap();
    for face in &input_faces {
        assert!(
            origins.survived.iter().any(|(from, _)| from == face) || origins.deleted.contains(face),
            "{label}: input face {face:?} missing from the record"
        );
    }
    for (from, to) in &origins.survived {
        assert!(
            input_faces.contains(from),
            "{label}: survived from {from:?}"
        );
        assert!(output.contains(to), "{label}: survived into {to:?}");
    }
    assert!(!origins.created.is_empty(), "{label}: nothing created");
    for (face, sources) in &origins.created {
        assert!(
            output.contains(face),
            "{label}: created {face:?} not in the result"
        );
        assert!(
            !sources.is_empty() && sources.iter().all(|s| input_faces.contains(s)),
            "{label}: created {face:?} from {sources:?}"
        );
        // A plane the seam blend rebuilt at the chain's end names planes.
        if topo.face(*face).unwrap().surface().is_planar() {
            assert!(
                sources
                    .iter()
                    .all(|s| topo.face(*s).unwrap().surface().is_planar()),
                "{label}: created plane {face:?} from {sources:?}"
            );
            continue;
        }
        let named: BTreeSet<usize> = sources.iter().map(|s| s.index()).collect();
        assert_eq!(
            named,
            expected_sources(&topo, &adjacency, &edges, *face),
            "{label}: created {} {face:?} sources",
            topo.face(*face).unwrap().surface().type_tag()
        );
    }

    let volume = solid_volume(&topo, solid, 0.01).unwrap();
    assert!(
        volume > input_volume - 30.0 && volume < input_volume + 30.0,
        "{label}: volume {volume} against the input's {input_volume}"
    );
    let inside = probes(radius)
        .into_iter()
        .map(|point| {
            match classify_point(&topo, solid, point, &ClassifyOptions::default()).unwrap() {
                PointClassification::Inside => Some(true),
                PointClassification::Outside => Some(false),
                PointClassification::OnBoundary => None,
            }
        })
        .collect();
    let census = census(&topo, solid);
    let standalone_wires = standalone_wires(&topo);
    assert_eq!(standalone_wires, 0, "{label}: standalone wires");
    let left_after_delete = left_after_deleting_every_solid(&mut topo);
    Built {
        census,
        volume,
        inside,
        standalone_wires,
        left_after_delete,
    }
}

#[test]
fn boss_corner_builds_the_same_wherever_the_seam_lies() {
    for radius in RADII {
        let reference = build(0.0, radius);
        // The seam blend's two bands and the corner patch are there.
        assert_eq!(reference.census.get("torus"), Some(&1), "R{radius}");
        assert_eq!(reference.census.get("nurbs"), Some(&1), "R{radius}");
        let probe_points = probes(radius);
        for seam_deg in SEAM_ANGLES.into_iter().skip(1) {
            let label = format!("seam {seam_deg}°, R{radius}");
            let built = build(seam_deg, radius);
            assert_eq!(built.census, reference.census, "{label}: census");
            assert_eq!(
                built.standalone_wires, reference.standalone_wires,
                "{label}: standalone wires left live"
            );
            assert_eq!(
                built.left_after_delete, reference.left_after_delete,
                "{label}: faces, wires, unused edges, unused vertices after deleting every solid"
            );
            assert!(
                ((built.volume - reference.volume) / reference.volume).abs() < 1e-7,
                "{label}: volume {} against {}",
                built.volume,
                reference.volume
            );
            for ((here, there), point) in built
                .inside
                .iter()
                .zip(&reference.inside)
                .zip(&probe_points)
            {
                if let (Some(here), Some(there)) = (here, there) {
                    assert_eq!(
                        here, there,
                        "{label}: probe {point:?} classifies differently"
                    );
                }
            }
        }
    }
}

/// Which arc pieces a selection keeps, by their end angles.
type KeepPiece = fn(f64, f64) -> bool;

fn live_counts(topo: &Topology) -> [usize; 9] {
    [
        live_solids(topo),
        topo.num_shells(),
        topo.num_faces(),
        topo.num_wires(),
        topo.num_edges(),
        topo.num_vertices(),
        topo.num_loops(),
        topo.num_coedges(),
        topo.num_pcurves(),
    ]
}

fn live_bodies(topo: &Topology) -> Vec<(SolidId, Vec<FaceId>, u64)> {
    topo.solids()
        .iter()
        .map(|(id, _)| {
            let faces = solid_faces(topo, id).unwrap();
            let volume = solid_volume(topo, id, 0.01).unwrap();
            (id, faces, volume.to_bits())
        })
        .collect()
}

/// A selection that stops partway along the cut top arc (through 60° but
/// not the piece beyond, or skipping the piece from 30° to 60°) stays
/// refused: on the merged boss the band would run on over the pieces left
/// out, rounding edges nobody selected.
/// A first step can succeed before a later one refuses (#2356). Repeating
/// the request must preserve both operands, the fuse and journal continuity.
#[test]
fn a_partial_arc_selection_stays_refused() {
    let partial: [(&str, KeepPiece); 2] = [
        ("through 60°", |_, hi| hi < 60.0 + 1e-6),
        ("without 30°-60°", |lo, hi| {
            hi < 30.0 + 1e-6 || lo > 60.0 - 1e-6
        }),
    ];
    for (label, keep) in partial {
        let mut topo = Topology::new();
        let input = body(&mut topo, 30.0);
        let complete = selection(&topo, input);
        let edges = selection_keeping(&topo, input, keep);
        assert_eq!(
            edges.len() + 1,
            complete.len(),
            "{label}: omit one arc piece"
        );
        assert_eq!(live_solids(&topo), 3, "{label}: both operands and the fuse");
        assert_atomic_refusal(&mut topo, input, &edges, label);

        // The original handles still support a complete fillet after both refusals.
        let result = fillet_cascade(&mut topo, input, &complete, 1.0).unwrap();
        assert_eq!(live_solids(&topo), 4, "{label}: inputs and result");
        assert_ne!(result.solid, input);
        assert_eq!(result.succeeded, complete);
        assert!(validate_solid(&topo, result.solid).unwrap().is_valid());
    }
}

/// The boss blend can finish, but the added tab is too small for R1.
/// Exhausting retries on its edge must also discard the completed steps.
#[test]
fn exhausted_step_retries_roll_back_earlier_blends() {
    let mut topo = Topology::new();
    let boss = body(&mut topo, 0.0);
    let tab = make_box(&mut topo, 1.0, 0.5, 0.5).unwrap();
    transform_solid(&mut topo, tab, &Mat4::translation(29.5, 8.0, 10.0)).unwrap();
    let input = boolean(&mut topo, BooleanOp::Fuse, boss, tab).unwrap();
    let mut edges = selection(&topo, input);
    edges.push(edge_between(
        &topo,
        input,
        Point3::new(30.5, 8.0, 10.0),
        Point3::new(30.5, 8.0, 10.5),
    ));
    assert_eq!(live_solids(&topo), 5);
    assert_atomic_refusal(&mut topo, input, &edges, "exhausted retries");
}

fn assert_atomic_refusal(topo: &mut Topology, input: SolidId, edges: &[EdgeId], label: &str) {
    let pending = topo.journal_begin("fuse");
    topo.journal_record_barrier(pending, Vec::new());
    let journal = topo.journal().entries().to_vec();
    let ticks = topo.mutation_ticks();
    let before = live_counts(topo);
    let inputs = live_bodies(topo);
    for _ in 0..2 {
        let Err(error) = fillet_cascade(topo, input, edges, 1.0) else {
            panic!("{label}: unexpected fillet success");
        };
        assert!(
            matches!(
                error,
                OperationsError::Blend(BlendError::UnsupportedVertexBlend { .. })
            ),
            "{label}: {error:?}"
        );
        assert_eq!(live_counts(topo), before, "{label}: live entities");
        assert_eq!(topo.journal().entries(), journal, "{label}: journal");
        assert_eq!(topo.mutation_ticks(), ticks, "{label}: journal continuity");
        assert_eq!(live_bodies(topo), inputs, "{label}: input bodies");
    }
    assert_no_strays(&mut topo.clone(), label);
}

/// A refused selection leaves no wire without a face, and once every solid
/// is deleted no edge or vertex that nothing uses.
fn assert_no_strays(topo: &mut Topology, label: &str) {
    assert_eq!(standalone_wires(topo), 0, "{label}: standalone wires");
    let [.., edges, vertices] = left_after_deleting_every_solid(topo);
    assert_eq!(
        (edges, vertices),
        (0, 0),
        "{label}: unused edges and vertices after deleting every solid"
    );
}

/// A selection the retry builds only through a route that keeps no face
/// record (the corner plus a distant block edge, a mixed-engine build) is
/// not handed back without one: the retry stands down and the selection
/// keeps its refusal.
#[test]
fn a_retry_without_a_face_record_stands_down() {
    let mut topo = Topology::new();
    let input = body(&mut topo, 180.0);
    let mut edges = selection(&topo, input);
    let p = Point3::new;
    edges.push(edge_between(
        &topo,
        input,
        p(30.0, 18.0, 0.0),
        p(30.0, 18.0, TOP),
    ));
    if let Ok(result) = fillet_cascade(&mut topo, input, &edges, 1.0) {
        assert!(result.face_origins.is_some(), "built without a face record");
    }
    // The retry spliced the merged boss's cycles before it stood down.
    assert_no_strays(&mut topo, "seam 180°, R1, with the block edge");
}

/// The reviewer's case: an unrelated standalone wire over a retired edge,
/// over which solid deletion refuses. The retry cannot retire its scratch
/// solids (the private merged body, the holder of the cycles its splice
/// displaced), so it stands down and rolls back: no holder stays live and
/// the selection keeps its refusal.
#[test]
fn a_retry_whose_scratch_cannot_be_retired_stands_down() {
    use remus_topology::edge::Edge;
    use remus_topology::transaction::RollbackSnapshot;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let input = body(&mut topo, 180.0);
    let input_faces = solid_faces(&topo, input).unwrap();
    let edges = selection(&topo, input);
    let a = topo.add_vertex(Vertex::new(Point3::new(100.0, 0.0, 0.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(Point3::new(101.0, 0.0, 0.0), 1e-7));
    let snapshot = RollbackSnapshot::capture(&mut topo);
    let retired = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
    snapshot.restore(&mut topo);
    assert!(topo.edge(retired).is_err(), "the edge is retired");
    topo.add_wire(Wire::new(vec![OrientedEdge::new(retired, true)], false).unwrap());

    let one_face_solids = |topo: &Topology| {
        topo.solids()
            .iter()
            .filter(|(_, solid)| {
                topo.shell(solid.outer_shell())
                    .is_ok_and(|shell| shell.faces().len() == 1)
            })
            .count()
    };
    let outcome = fillet_cascade(&mut topo, input, &edges, 1.0);
    assert_eq!(one_face_solids(&topo), 0, "a holder stayed live");
    assert!(
        outcome.is_err(),
        "the retry stood over scratch it could not retire"
    );
    assert_eq!(
        solid_faces(&topo, input).unwrap(),
        input_faces,
        "input faces"
    );
}
