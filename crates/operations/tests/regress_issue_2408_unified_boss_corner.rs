//! The equal-radius boss corner on a boss `unify_faces` merged (#2408).
//!
//! A 30 x 18 x 24 block fused with an R12, 40-tall boss standing on its
//! corner edge, the boss turned `seam` degrees about its axis before the
//! fuse (the fixture of `fillet_boss_corner_seam_angle.rs`), then unified,
//! as OpenZCAD does after every union. Rounding the straight top edge along
//! y = 0, the concave ruling below its end and the concave top arc is one
//! corner: the seam blend builds the concave runs and the convex round
//! closes the corner over a smooth G1 carrier with its generating record
//! (`remus_blend`'s equal-radius boss corner).
//!
//! With the seam anywhere but (0°, 90°], unification leaves the boss's side
//! as one face stored as touching cycles: the part beside the block as its
//! outer wire, the seam slit and the ring above the block as inner wires
//! (`remus_topology::touching_cycles`). The corner read only outer wires
//! and refused a boss with any inner wire, so the round fell through to the
//! ridge chain's ruled band: degree (2, 1), no record, two boundaries off
//! G1, and +4.975 (R1) / +18.818 (R2) of material against +4.806 / +17.639
//! at every other seam angle. The corner now reads such a boss as its one
//! spliced walk, the same oriented edges and so the same region.
//!
//! Every unified case must build what the raw fuse with the seam at the
//! block's corner builds: the same carriers, the same volume to 1e-7
//! relative and the same material at probes round the corner; the corner
//! the smooth carrier with a verified record of the call's ball, G1 under
//! the exact gate to the boss, both bands and the round; valid under strict
//! validation with a closed, outward mesh; a face record that reads from the
//! input's faces; and the same answers as the unified boss with its seam at
//! the corner (which built right before) to the direct edits #2410 keeps
//! working beside a recorded corner. Controls: the raw fuse at the same seam
//! angles (the merged-boss retry), the unified boss with the seam at 0° and
//! 90° (no inner wires, the arc uncut), and a raw partial selection, which
//! stays refused and leaves the arena as it was.
//!
//! From the review of #2425: seams beside the concave seam band's boss
//! contact, either side of its touch distance and on either side of the
//! contact, down to within the validator's 1e-6 wire band of it, and under
//! the band. The band once welded its contact onto such a seam's foot; the
//! seam slit carries no geometry, and the band now moves it, in its result
//! only, from within its own width round the axis to a ruling clear of
//! every band, so each builds the reference corner with closed meshes at
//! every deflection and the same direct edits, its concave runs alone as
//! well; past the band's width the slit stays. Branches and windings given
//! to the boss's straight uses (both uses of each seam, the reverse one
//! lifted a period) are kept bit for bit by every use the seam band, the
//! slit move or the corner leaves, through either cut route and an arena
//! round trip, with none on the edges they cut or build; and a boss with a
//! real hole, which neither the corner nor the slit move reads, is refused
//! with the arena unchanged.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_blend::BlendError;
use remus_blend::cap_reblend::verified_corner_record;
use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_io::arena_io::{deserialize_solid, serialize_solid};
use remus_math::curves::Circle3D;
use remus_math::curves2d::{Curve2D, Line2D};
use remus_math::mat::Mat4;
use remus_math::vec::{Point2, Point3, Vec2};
use remus_operations::OperationsError;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::heal::unify_faces;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::move_faces;
use remus_operations::query::edge_is_g1;
use remus_operations::resize_blend::{blend_region, resize_blend};
use remus_operations::tessellate::{
    TriangleMesh, boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::coedge::{CoedgeId, PeriodicWinding};
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{
    face_edges, face_vertices, solid_edges, solid_faces, solid_vertices,
};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::pcurve::PCurve;
use remus_topology::solid::SolidId;
use remus_topology::validation::validate_shell_closed;
use remus_topology::vertex::VertexId;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

const BOSS: f64 = 12.0;
const TOP: f64 = 24.0;

/// Seams (degrees from +X, the block's corner) that unification stores as
/// touching cycles: the issue's 180° and −135°, +135°, just past the block
/// at 91°, round the far side, and near the corner at −20° and −45° (past
/// the concave seam band's sweep, which ends 4.4° (R1) and 8.2° (R2) below
/// the corner).
const UNIFIED_SEAMS: [f64; 8] = [180.0, -135.0, 135.0, 91.0, 270.0, -45.0, -20.0, 300.0];

/// Seams where unification leaves the boss one face with no inner wire.
const WHOLE_SEAMS: [f64; 2] = [0.0, 90.0];

const RADII: [f64; 2] = [1.0, 2.0];

/// The block fused with the boss turned `seam_deg` about its axis, unified
/// when `unify`.
fn body(topo: &mut Topology, seam_deg: f64, unify: bool) -> SolidId {
    let boss = make_cylinder(topo, BOSS, 40.0).unwrap();
    transform_solid(topo, boss, &Mat4::rotation_z(seam_deg.to_radians())).unwrap();
    let block = make_box(topo, 30.0, 18.0, TOP).unwrap();
    let fused = boolean(topo, BooleanOp::Fuse, block, boss).unwrap();
    if unify {
        unify_faces(topo, fused).unwrap();
    }
    fused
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

/// The boss's side faces: cylinders of the boss's radius.
fn boss_faces(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(c) if (c.radius() - BOSS).abs() < 1e-9)
        })
        .collect()
}

/// Face census by carrier, with radii.
fn census(topo: &Topology, solid: SolidId) -> BTreeMap<String, usize> {
    let mut counts = BTreeMap::new();
    for face in solid_faces(topo, solid).unwrap() {
        let key = match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { .. } => "plane".to_owned(),
            FaceSurface::Cylinder(c) => format!("cylinder {:.3}", c.radius()),
            FaceSurface::Torus(t) => {
                format!("torus {:.3}/{:.3}", t.major_radius(), t.minor_radius())
            }
            FaceSurface::Nurbs(n) => format!("nurbs ({}, {})", n.degree_u(), n.degree_v()),
            other => other.type_tag().to_owned(),
        };
        *counts.entry(key).or_insert(0) += 1;
    }
    counts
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

/// Signed volume of a triangle mesh: positive when it is wound outward.
fn mesh_volume(mesh: &TriangleMesh) -> f64 {
    let origin = mesh.positions[0];
    mesh.indices
        .chunks(3)
        .map(|tri| {
            let a = mesh.positions[tri[0] as usize] - origin;
            let b = mesh.positions[tri[1] as usize] - origin;
            let c = mesh.positions[tri[2] as usize] - origin;
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

/// The one NURBS face: the corner patch.
fn corner(topo: &Topology, solid: SolidId) -> FaceId {
    let patches: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Nurbs(_)))
        .collect();
    assert_eq!(patches.len(), 1, "one corner patch");
    patches[0]
}

/// The shoulder band: the torus of the call's radius.
fn shoulder(topo: &Topology, solid: SolidId, radius: f64) -> FaceId {
    let tori: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Torus(t) if (t.minor_radius() - radius).abs() < 1e-9)
        })
        .collect();
    assert_eq!(tori.len(), 1, "one shoulder torus");
    tori[0]
}

/// The block's front face, on y = 0.
fn front(topo: &Topology, solid: SolidId) -> FaceId {
    let faces: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            topo.face(face)
                .unwrap()
                .effective_plane_normal()
                .is_some_and(|normal| normal.y() < -0.999)
                && face_vertices(topo, face)
                    .unwrap()
                    .into_iter()
                    .all(|vertex| topo.vertex(vertex).unwrap().point().y().abs() < 1e-9)
        })
        .collect();
    assert_eq!(faces.len(), 1, "one front face");
    faces[0]
}

/// The corner is the smooth recorded carrier of the call's ball and meets
/// every neighbour G1 under the exact gate `blend_region` reads: the boss
/// (twice where the boss's seam crosses it), the seam band, the round and
/// the shoulder. Returns the neighbours' carriers.
fn assert_smooth_corner(
    topo: &Topology,
    solid: SolidId,
    radius: f64,
    label: &str,
) -> BTreeSet<String> {
    let patch = corner(topo, solid);
    let FaceSurface::Nurbs(nurbs) = topo.face(patch).unwrap().surface() else {
        unreachable!()
    };
    assert_eq!(
        (nurbs.degree_u(), nurbs.degree_v()),
        (2, 3),
        "{label}: smooth carrier"
    );
    let record = verified_corner_record(nurbs)
        .unwrap_or_else(|| panic!("{label}: no verified boss-corner record"));
    assert!((record.radius - radius).abs() < 1e-12, "{label}: ball");
    assert!((record.boss_radius - BOSS).abs() < 1e-9, "{label}: boss");
    let adjacency = AdjacencyIndex::build(topo, solid).unwrap();
    let mut neighbours = BTreeSet::new();
    for edge in face_edges(topo, patch).unwrap() {
        let across: Vec<FaceId> = adjacency
            .faces_for_edge(edge)
            .iter()
            .copied()
            .filter(|&face| face != patch)
            .collect();
        let [other] = across.as_slice() else {
            panic!("{label}: corner edge {edge:?} has neighbours {across:?}")
        };
        assert!(
            edge_is_g1(topo, edge, patch, *other).unwrap(),
            "{label}: corner not G1 across edge {edge:?} to {}",
            topo.face(*other).unwrap().surface().type_tag()
        );
        neighbours.insert(match topo.face(*other).unwrap().surface() {
            FaceSurface::Cylinder(c) => format!("cylinder {:.3}", c.radius()),
            FaceSurface::Torus(t) => format!("torus {:.3}", t.minor_radius()),
            other => other.type_tag().to_owned(),
        });
    }
    neighbours
}

/// Valid under both validators, a closed shell, and a closed manifold mesh
/// wound outward whose volume agrees with the solid's.
fn assert_valid_closed(topo: &Topology, solid: SolidId, label: &str) -> f64 {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let strict = remus_check::validate::validate_solid(
        topo,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .unwrap();
    assert!(strict.is_valid(), "{label}: {:?}", strict.issues);
    let shell = topo
        .shell(topo.solid(solid).unwrap().outer_shell())
        .unwrap();
    assert!(
        validate_shell_closed(shell, topo).is_ok(),
        "{label}: open shell"
    );
    let volume = solid_volume(topo, solid, 0.01).unwrap();
    let mesh = tessellate_solid(topo, solid, 0.02).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{label}: open mesh edges");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{label}: non-manifold mesh edges"
    );
    let enclosed = mesh_volume(&mesh);
    assert!(
        (enclosed - volume).abs() < 2e-3 * volume,
        "{label}: mesh encloses {enclosed} against {volume}"
    );
    volume
}

/// What a fillet built and what it answers to, for comparison with the
/// reference.
struct Built {
    census: BTreeMap<String, usize>,
    neighbours: BTreeSet<String>,
    added: f64,
    inside: Vec<Option<bool>>,
    edits: Vec<(String, Edit)>,
    /// The arena and the rounded solid, for checks of a family's own.
    topo: Topology,
    solid: SolidId,
}

/// The direct edits #2410 keeps working beside a recorded corner, each as
/// a comparable outcome: the shoulder's blend region, the shoulder resized
/// both ways, the front moved within and past the seam band's wall limit,
/// and the corner's record after an arena round trip.
/// `text` with the arena index after each `face` or `edge` replaced by `#`
/// and every other number rounded to 1e-9, so outcomes on different arenas
/// compare (a turned boss's radius reads 12.000000000000002).
fn without_ids(text: &str) -> String {
    let mut words: Vec<String> = Vec::new();
    for word in text.split(' ') {
        let entity = words
            .last()
            .is_some_and(|last| last.as_str() == "face" || last.as_str() == "edge");
        let digits = word
            .chars()
            .take_while(|c| c.is_ascii_digit() || *c == '.')
            .count();
        let number = word[..digits].trim_end_matches('.');
        let rest = &word[number.len()..];
        if entity && !number.is_empty() {
            words.push(format!("#{rest}"));
        } else if let Ok(value) = number.parse::<f64>() {
            words.push(format!("{}{rest}", (value * 1e9).round() / 1e9));
        } else {
            words.push(word.to_owned());
        }
    }
    words.join(" ")
}

/// How a direct edit came out: the edited solid's volume, or the refusal
/// without arena indices.
#[derive(Debug)]
enum Edit {
    Built(f64),
    Refused(String),
}

impl PartialEq for Edit {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Built(a), Self::Built(b)) => ((a - b) / b).abs() < 1e-7,
            (Self::Refused(a), Self::Refused(b)) => a == b,
            _ => false,
        }
    }
}

fn direct_edits(topo: &Topology, solid: SolidId, radius: f64, label: &str) -> Vec<(String, Edit)> {
    let mut outcomes = Vec::new();
    let torus = shoulder(topo, solid, radius);
    let region = blend_region(topo, solid, torus)
        .unwrap_or_else(|error| panic!("{label}: shoulder region: {error}"));
    assert_eq!(region.faces, vec![torus], "{label}: shoulder region");
    assert!(
        (region.radius - radius).abs() < 1e-12,
        "{label}: region radius"
    );
    outcomes.push((
        "shoulder region".to_owned(),
        Edit::Refused(format!("{} face", region.faces.len())),
    ));
    for new_radius in [0.75 * radius, 1.5 * radius] {
        let mut copy = topo.clone();
        let outcome = match resize_blend(&mut copy, solid, torus, radius, new_radius) {
            Ok(resized) => Edit::Built(assert_valid_closed(&copy, resized.solid, label)),
            Err(error) => Edit::Refused(without_ids(&error.to_string())),
        };
        outcomes.push((format!("shoulder to R{new_radius}"), outcome));
    }
    for distance in [1.0, 15.0] {
        let mut copy = topo.clone();
        let face = front(&copy, solid);
        let outcome = match move_faces(&mut copy, solid, &[face], distance) {
            Ok(moved) => Edit::Built(assert_valid_closed(&copy, moved, label)),
            Err(error) => {
                Edit::Refused(without_ids(&format!("{:?}: {error}", error.refusal_kind())))
            }
        };
        outcomes.push((format!("front out by {distance}"), outcome));
    }
    let bytes = serialize_solid(topo, solid).unwrap();
    let mut loaded = Topology::new();
    let restored = deserialize_solid(&bytes, &mut loaded).unwrap();
    let FaceSurface::Nurbs(nurbs) = loaded.face(corner(&loaded, restored)).unwrap().surface()
    else {
        unreachable!()
    };
    assert!(
        verified_corner_record(nurbs).is_some(),
        "{label}: record lost in the arena round trip"
    );
    outcomes
}

/// The fillet of the selection `keep` takes the arc pieces of, checked
/// on its own and summarised for comparison with the reference.
fn build_keeping(seam_deg: f64, unify: bool, radius: f64, keep: KeepPiece) -> Built {
    build_prepared(seam_deg, unify, radius, keep, &|_, _| {})
}

/// [`build_keeping`] of the body after `prepare` changed it.
fn build_prepared(
    seam_deg: f64,
    unify: bool,
    radius: f64,
    keep: KeepPiece,
    prepare: &dyn Fn(&mut Topology, SolidId),
) -> Built {
    let label = format!(
        "{} seam {seam_deg}°, R{radius}",
        if unify { "unified" } else { "raw" }
    );
    let mut topo = Topology::new();
    let input = body(&mut topo, seam_deg, unify);
    prepare(&mut topo, input);
    let input_faces = solid_faces(&topo, input).unwrap();
    let input_volume = solid_volume(&topo, input, 0.01).unwrap();
    let edges = selection_keeping(&topo, input, keep);

    let result = fillet_cascade(&mut topo, input, &edges, radius)
        .unwrap_or_else(|error| panic!("{label}: {error:?}"));
    let solid = result.solid;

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

    let volume = assert_valid_closed(&topo, solid, &label);
    let neighbours = assert_smooth_corner(&topo, solid, radius, &label);

    // The record reads from the input's faces, and the corner names the
    // boss face its contact runs on.
    let origins = result
        .face_origins
        .as_ref()
        .unwrap_or_else(|| panic!("{label}: no face record"));
    let output = solid_faces(&topo, solid).unwrap();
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
    let patch = corner(&topo, solid);
    let (_, sources) = origins
        .created
        .iter()
        .find(|(face, _)| *face == patch)
        .unwrap_or_else(|| panic!("{label}: corner not in the record"));
    assert!(
        sources.iter().all(|face| input_faces.contains(face)),
        "{label}: corner from {sources:?}"
    );
    let adjacency = AdjacencyIndex::build(&topo, input).unwrap();
    let boss_on_arc: BTreeSet<FaceId> = edges[2..]
        .iter()
        .flat_map(|&edge| adjacency.faces_for_edge(edge).iter().copied())
        .filter(|face| boss_faces(&topo, input).contains(face))
        .collect();
    assert!(
        boss_on_arc.iter().any(|face| sources.contains(face)),
        "{label}: corner names no boss face it runs on ({sources:?})"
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
    let edits = direct_edits(&topo, solid, radius, &label);
    Built {
        census: census(&topo, solid),
        neighbours,
        added: volume - input_volume,
        inside,
        edits,
        topo,
        solid,
    }
}

/// Which arc pieces a selection keeps, by their end angles.
type KeepPiece = fn(f64, f64) -> bool;

/// The whole selection: every piece of the arc.
fn build(seam_deg: f64, unify: bool, radius: f64) -> Built {
    build_keeping(seam_deg, unify, radius, |_, _| true)
}

/// `built` against the raw fuse with the seam at the block's corner: the
/// same curved carriers (unification also merges the block's coplanar
/// pieces, so the planes are counted against the unified reference),
/// neighbours, material and direct-edit answers.
fn assert_matches(built: &Built, reference: &Built, radius: f64, label: &str) {
    let curved = |census: &BTreeMap<String, usize>| {
        census
            .iter()
            .filter(|(key, _)| key.as_str() != "plane")
            .map(|(key, count)| (key.clone(), *count))
            .collect::<BTreeMap<_, _>>()
    };
    assert_eq!(
        curved(&built.census),
        curved(&reference.census),
        "{label}: census"
    );
    assert_eq!(
        built.neighbours, reference.neighbours,
        "{label}: neighbours"
    );
    assert!(
        ((built.added - reference.added) / reference.added).abs() < 1e-7,
        "{label}: added {} against {}",
        built.added,
        reference.added
    );
    for ((here, there), point) in built
        .inside
        .iter()
        .zip(&reference.inside)
        .zip(&probes(radius))
    {
        if let (Some(here), Some(there)) = (here, there) {
            assert_eq!(
                here, there,
                "{label}: probe {point:?} classifies differently"
            );
        }
    }
}

/// `built` against the reference of its own family (raw or unified), which
/// shares its planes: the same census and the same direct-edit answers.
fn assert_family(built: &Built, reference: &Built, label: &str) {
    assert_eq!(built.census, reference.census, "{label}: census");
    assert_eq!(built.edits, reference.edits, "{label}: direct edits");
}

/// The issue's cases: the unified boss with its seam off the block builds
/// the reference corner, at both radii.
#[test]
fn unified_boss_corner_matches_the_reference_wherever_the_seam_lies() {
    for radius in RADII {
        let reference = build(0.0, false, radius);
        // The unified boss with its seam at the block's corner: one face
        // and no inner wire, the corner as it built before #2408.
        let unified = build(0.0, true, radius);
        assert_matches(
            &unified,
            &reference,
            radius,
            &format!("unified 0°, R{radius}"),
        );
        // The issue's figures for the reference.
        let expected = if radius < 1.5 { 4.806 } else { 17.639 };
        assert!(
            (reference.added - expected).abs() < 1e-3,
            "R{radius}: reference adds {}",
            reference.added
        );
        for seam in UNIFIED_SEAMS {
            let label = format!("unified seam {seam}°, R{radius}");
            // The case under test: the boss is one face stored as touching
            // cycles.
            let mut topo = Topology::new();
            let input = body(&mut topo, seam, true);
            let bosses = boss_faces(&topo, input);
            assert_eq!(bosses.len(), 1, "{label}: one boss face");
            assert!(
                !topo.face(bosses[0]).unwrap().inner_wires().is_empty(),
                "{label}: the boss keeps its touching cycles"
            );
            let built = build(seam, true, radius);
            assert_family(&built, &unified, &label);
            assert_matches(&built, &reference, radius, &label);
        }
    }
}

/// Controls: the raw fuse at the same seams (the merged-boss retry), and
/// the unified boss whose seam the block's corner holds (one face, no inner
/// wire, the arc uncut or cut at the seam).
#[test]
fn raw_and_whole_boss_controls_build_the_same_corner() {
    for radius in RADII {
        let reference = build(0.0, false, radius);
        for seam in [180.0, -135.0, 135.0] {
            let label = format!("raw seam {seam}°, R{radius}");
            let built = build(seam, false, radius);
            assert_family(&built, &reference, &label);
            assert_matches(&built, &reference, radius, &label);
        }
        let unified = build(0.0, true, radius);
        for seam in WHOLE_SEAMS {
            let label = format!("unified seam {seam}°, R{radius}");
            let mut topo = Topology::new();
            let input = body(&mut topo, seam, true);
            let bosses = boss_faces(&topo, input);
            assert_eq!(bosses.len(), 1, "{label}: one boss face");
            assert!(
                topo.face(bosses[0]).unwrap().inner_wires().is_empty(),
                "{label}: no touching cycles"
            );
            let built = build(seam, true, radius);
            assert_family(&built, &unified, &label);
            assert_matches(&built, &reference, radius, &label);
        }
    }
}

fn live_counts(topo: &Topology) -> [usize; 9] {
    [
        topo.solids().iter().count(),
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

/// A raw selection that stops partway along the cut top arc stays refused,
/// and the refusal leaves the arena exactly as it was.
#[test]
fn a_raw_partial_arc_selection_stays_refused_and_rolls_back() {
    for seam in [180.0, -135.0] {
        for radius in RADII {
            let label = format!("raw seam {seam}°, R{radius}");
            let mut topo = Topology::new();
            let input = body(&mut topo, seam, false);
            let edges = selection_keeping(&topo, input, |_, hi| hi < 45.5);
            assert_eq!(edges.len(), 3, "{label}: one arc piece");
            let before = live_counts(&topo);
            let faces = solid_faces(&topo, input).unwrap();
            assert!(
                fillet_cascade(&mut topo, input, &edges, radius).is_err(),
                "{label}: partial selection built"
            );
            assert_eq!(live_counts(&topo), before, "{label}: arena changed");
            assert_eq!(solid_faces(&topo, input).unwrap(), faces, "{label}");
            assert!(validate_solid(&topo, input).unwrap().is_valid(), "{label}");
        }
    }
}

/// On the unified boss the arc's pieces lie between the same two faces and
/// meet tangentially, so a selection of one piece runs on along the other
/// as the walking engine's tangent chain does on any body (it built so
/// before #2408 too, with the ruled corner): the same corner as the whole
/// selection.
#[test]
fn a_unified_partial_arc_selection_runs_on_along_its_tangent_chain() {
    for radius in RADII {
        let reference = build(0.0, false, radius);
        for seam in [180.0, -135.0] {
            let label = format!("unified partial seam {seam}°, R{radius}");
            let mut topo = Topology::new();
            let input = body(&mut topo, seam, true);
            assert_eq!(
                selection_keeping(&topo, input, |_, hi| hi < 45.5).len(),
                3,
                "{label}: one arc piece"
            );
            let built = build_keeping(seam, true, radius, |_, hi| hi < 45.5);
            let whole = build(seam, true, radius);
            assert_family(&built, &whole, &label);
            assert!(
                ((built.added - whole.added) / whole.added).abs() < 1e-12,
                "{label}: added {} against the whole selection's {}",
                built.added,
                whole.added
            );
            assert_matches(&built, &reference, radius, &label);
        }
    }
}

/// Seams beside the concave seam band's boss contact, which stands
/// 4.41172578577° (R1) and 8.21321070174° (R2) below the corner, either side
/// of the band's touch distance (a millionth of its rail's radius, 1.2e-5 at
/// the boss: 5.7e-5° here) and on either side of the contact. The band used
/// to weld its contact's foot onto a seam's foot within that distance,
/// leaning its boss contact off the axis, and the corner then refused or was
/// replaced by the ruled band (#2425 review); with the contact kept on its
/// ruling, a seam slit within 1e-6 of it was two edges of the boss's wire
/// closer than the validator's wire band, one 5e-6 from it a sliver arc the
/// mesher welded shut at 0.01, one just past the touch distance an arc
/// 1.3e-5 long that the front face's move could not carry its corner past,
/// and one under the band a slit inside the band's region. The slit carries
/// no geometry: the band now moves it, in its result only, from within its
/// own width round the axis (the stretch from the chain to its contact) to
/// a ruling clear of every band (`remus_blend`'s `seam_slit`), joining the
/// rim arcs the old slit split. Every such seam builds the reference corner,
/// with closed meshes at every deflection, no rim arc left a sliver, and the
/// same direct-edit answers; a seam past the band's width keeps its slit
/// where it stands.
struct Threshold {
    radius: f64,
    /// Out of the corner: within the validator's 1e-6 of the contact, the
    /// band's edge (1.07e-6), the review's sliver seam, within the touch
    /// distance, and past it.
    outside: [f64; 6],
    /// On the corner's side: within the touch distance and under the band.
    covered: [f64; 4],
    /// Past the band's width: the slit stays.
    stays: f64,
}
// Angles to the digit that sets each seam's distance from the contact.
#[allow(clippy::unreadable_literal)]
const THRESHOLDS: [Threshold; 2] = [
    Threshold {
        radius: 1.0,
        outside: [-4.41173, -4.411731, -4.41175, -4.41178, -4.41179, -4.4118],
        covered: [-4.4117, -4.41168, -4.41, -2.0],
        stays: -10.0,
    },
    Threshold {
        radius: 2.0,
        outside: [-8.213215, -8.213216, -8.21322, -8.21325, -8.21327, -8.2133],
        covered: [-8.21321, -8.2132, -8.21315, -4.41175],
        stays: -20.0,
    },
];

/// Deflections every threshold result is meshed at, round the 0.01 the
/// blend group's edits mesh at.
const MESH_DEFLECTIONS: [f64; 6] = [0.5, 0.1, 0.05, 0.02, 0.01, 0.005];

/// The pieces of the seam slits of the boss's faces: the straight edges a
/// boss face uses once each way.
fn slit_pieces(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    boss_faces(topo, solid)
        .into_iter()
        .flat_map(|face| seams(topo, face))
        .collect()
}

/// The angles (degrees from +X) of the seam slits of the boss's faces, one
/// per ruling however many pieces stand on it.
fn slit_angles(topo: &Topology, solid: SolidId) -> Vec<f64> {
    let mut angles: Vec<f64> = Vec::new();
    for edge in slit_pieces(topo, solid) {
        let (a, _) = ends(topo, edge);
        let angle = a.y().atan2(a.x()).to_degrees();
        if !angles.iter().any(|&other| (other - angle).abs() < 1e-9) {
            angles.push(angle);
        }
    }
    angles
}

/// The shortest arc of a circle the boss's faces are bounded by.
fn shortest_boss_arc(topo: &Topology, solid: SolidId) -> f64 {
    let mut shortest = f64::INFINITY;
    for face in boss_faces(topo, solid) {
        for edge in face_edges(topo, face).unwrap() {
            let data = topo.edge(edge).unwrap();
            if let EdgeCurve::Circle(circle) = data.curve() {
                let (t0, t1) = data.strict_domain().unwrap();
                shortest = shortest.min((t1 - t0).abs() * circle.radius());
            }
        }
    }
    shortest
}

/// The display mesh of `solid` is closed and manifold at every deflection
/// of [`MESH_DEFLECTIONS`], and encloses the solid's volume to within the
/// deflection's chord slab.
fn assert_meshes_closed(topo: &Topology, solid: SolidId, label: &str) {
    let volume = solid_volume(topo, solid, 0.01).unwrap();
    for deflection in MESH_DEFLECTIONS {
        let mesh = tessellate_solid(topo, solid, deflection).unwrap();
        assert_eq!(
            (boundary_edge_count(&mesh), non_manifold_edge_count(&mesh)),
            (0, 0),
            "{label}: open or non-manifold mesh at {deflection}"
        );
        let area: f64 = mesh
            .indices
            .chunks(3)
            .map(|tri| {
                let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[tri[k] as usize]);
                0.5 * (b - a).cross(c - a).length()
            })
            .sum();
        let enclosed = mesh_volume(&mesh);
        assert!(
            enclosed > 0.0 && (enclosed - volume).abs() < deflection * area,
            "{label}: the mesh at {deflection} encloses {enclosed} against {volume}"
        );
    }
}

/// The whole selection.
fn whole_selection(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    selection_keeping(topo, solid, |_, _| true)
}

/// The seam band's concave runs alone.
fn concave_selection(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    whole_selection(topo, solid).into_iter().skip(1).collect()
}

/// The concave runs of the unified boss with its seam at `seam`, rounded on
/// their own: valid, closed at every deflection, the input untouched, and
/// the volume added.
fn concave_runs(seam: f64, radius: f64, label: &str) -> (f64, Vec<f64>) {
    concave_runs_of(seam, true, radius, label)
}

/// [`concave_runs`] of the raw fuse too, when not `unify`.
fn concave_runs_of(seam: f64, unify: bool, radius: f64, label: &str) -> (f64, Vec<f64>) {
    let mut topo = Topology::new();
    let input = body(&mut topo, seam, unify);
    let input_faces = solid_faces(&topo, input).unwrap();
    let input_volume = solid_volume(&topo, input, 0.01).unwrap();
    let edges = concave_selection(&topo, input);
    let rounded = fillet_cascade(&mut topo, input, &edges, radius)
        .unwrap_or_else(|error| panic!("{label}: concave runs: {error:?}"));
    assert_eq!(
        solid_faces(&topo, input).unwrap(),
        input_faces,
        "{label}: input faces"
    );
    assert!(
        validate_solid(&topo, input).unwrap().is_valid(),
        "{label}: input invalid"
    );
    let volume = assert_valid_closed(&topo, rounded.solid, label);
    assert_meshes_closed(&topo, rounded.solid, label);
    (volume - input_volume, slit_angles(&topo, rounded.solid))
}

/// Every seam of the case builds the reference corner, its concave runs
/// alone the unified corner seam's, the slit moved clear of the bands; past
/// the band's width the slit stays and the corner is the reference's still.
fn check_threshold(case: &Threshold) {
    let radius = case.radius;
    let reference = build(0.0, false, radius);
    let unified = build(0.0, true, radius);
    let (concave_added, _) = concave_runs(0.0, radius, &format!("unified 0°, R{radius}"));
    let contact = if radius < 1.5 {
        -4.411_725_785_77
    } else {
        -8.213_210_701_74
    };
    for &seam in case.outside.iter().chain(&case.covered) {
        let label = format!("unified seam {seam}°, R{radius}");
        let built = build(seam, true, radius);
        assert_eq!(built.census, unified.census, "{label}: census");
        assert_matches(&built, &reference, radius, &label);
        assert_eq!(built.edits, unified.edits, "{label}: direct edits");
        assert_meshes_closed(&built.topo, built.solid, &label);
        // The slit stands clear of the bands; no rim arc is left a sliver
        // beside the contact.
        let slits = slit_angles(&built.topo, built.solid);
        assert!(
            slits.len() == 1
                && (slits[0] - contact).abs() > 10.0
                && slits[0].rem_euclid(360.0) > 90.0,
            "{label}: slits {slits:?}"
        );
        let shortest = shortest_boss_arc(&built.topo, built.solid);
        assert!(shortest > 1e-3, "{label}: a boss arc {shortest} long");
        // The concave runs alone: the same band, the slit moved alike.
        let (added, concave_slits) = concave_runs(seam, radius, &format!("{label}, concave runs"));
        assert!(
            ((added - concave_added) / concave_added).abs() < 1e-7,
            "{label}: the concave runs add {added} against {concave_added}"
        );
        assert!(
            concave_slits.len() == 1 && (concave_slits[0] - contact).abs() > 10.0,
            "{label}: the concave runs' slits {concave_slits:?}"
        );
    }

    // Past the band's width the slit stays where it stands.
    let label = format!("unified seam {}°, R{radius}", case.stays);
    let built = build(case.stays, true, radius);
    assert_eq!(built.census, unified.census, "{label}: census");
    assert_matches(&built, &reference, radius, &label);
    assert_meshes_closed(&built.topo, built.solid, &label);
    let slits = slit_angles(&built.topo, built.solid);
    assert!(
        slits.len() == 1 && (slits[0] - case.stays).abs() < 1e-9,
        "{label}: slits {slits:?}"
    );
    let (added, concave_slits) =
        concave_runs(case.stays, radius, &format!("{label}, concave runs"));
    assert!(
        ((added - concave_added) / concave_added).abs() < 1e-7,
        "{label}: the concave runs add {added} against {concave_added}"
    );
    assert!(
        concave_slits.len() == 1 && (concave_slits[0] - case.stays).abs() < 1e-9,
        "{label}: the concave runs' slits {concave_slits:?}"
    );
    assert_eq!(built.edits, unified.edits, "{label}: direct edits");
}

#[test]
fn seams_beside_the_r1_seam_bands_contact_build_the_reference_corner() {
    check_threshold(&THRESHOLDS[0]);
}

#[test]
fn seams_beside_the_r2_seam_bands_contact_build_the_reference_corner() {
    check_threshold(&THRESHOLDS[1]);
}

/// From the recheck of #2425: a boss seam at twice the seam band's contact
/// angle, whose fuse cuts the boss's bottom rim at the middle of the arc from
/// the seam to the block, a hair beside where the band's contact meets the
/// rim (8.8e-7 at R1 −8.82346°, 1.2e-6 at R1 −8.82344°, 9.0e-7 at R2
/// −16.42643° and 1.5e-7 at R2 −16.42642°: within the band's touch distance,
/// outside the contact's own vertex tolerance). The band keeps its contact on
/// its ruling, so it once split the rim there and left an arc that long,
/// which the validator's wire band and the mesher cannot keep apart. That cut
/// carries nothing (two arcs of one circle meet there and nothing else does),
/// so the band joins it away and meets the rim exactly at its contact: the
/// raw fuse and the unified boss each build their family's corner and the
/// reference corner, with closed meshes at every deflection, no vertex left a
/// hair beside the contact, and their concave runs alone add what they add at
/// 0°. Controls: the cut within the contact's vertex tolerance (taken over,
/// as before) and past the touch distance (left where it is).
///
/// A unified seam the band's width leaves in place but that lies between the
/// contact and where moving the front out by 1 takes it (R1: 2c to
/// −asin(2/13), −8.8235° to −8.8503°) stands under the moved band; that one
/// edit refuses there with or without the cut (as at −8.84°, which has none),
/// so it is not compared for such seams.
#[test]
fn a_rim_cut_beside_the_seam_bands_end_is_joined_away() {
    // (radius, contact angle, seams whose cut is joined, the cut within the
    // vertex tolerance, the cut past the touch distance)
    let cases = [
        (
            1.0,
            -4.411_725_785_77_f64,
            [-8.823_46, -8.823_44],
            -8.823_451_6,
            -8.8237,
        ),
        (
            2.0,
            -8.213_210_701_74,
            [-16.426_43, -16.426_42],
            -16.426_421_4,
            -16.4268,
        ),
    ];
    for (radius, contact, joined, taken, left) in cases {
        let reference = build(0.0, false, radius);
        let unified = build(0.0, true, radius);
        let (raw_concave, _) = concave_runs_of(0.0, false, radius, &format!("raw 0°, R{radius}"));
        let (unified_concave, _) = concave_runs(0.0, radius, &format!("unified 0°, R{radius}"));
        let moved = -((1.0 + radius) / (BOSS + radius)).asin().to_degrees();
        let at_rim = Point3::new(
            BOSS * contact.to_radians().cos(),
            BOSS * contact.to_radians().sin(),
            0.0,
        );
        let near = |topo: &Topology, solid: SolidId| -> Vec<f64> {
            solid_vertices(topo, solid)
                .unwrap()
                .into_iter()
                .map(|vertex| (topo.vertex(vertex).unwrap().point() - at_rim).length())
                .filter(|&distance| distance < 1e-4)
                .collect()
        };
        let seams = [
            (joined[0], false),
            (joined[1], false),
            (taken, false),
            (left, true),
        ];
        for (seam, past_touch) in seams {
            let halfway = BOSS * (0.5 * seam - contact).to_radians().abs();
            for unify in [false, true] {
                let label = format!(
                    "{} seam {seam}°, R{radius}",
                    if unify { "unified" } else { "raw" }
                );
                // The fuse's cut of the rim at the middle of the arc from
                // the seam to the block.
                let mut topo = Topology::new();
                let input = body(&mut topo, seam, unify);
                let cut = near(&topo, input);
                assert!(
                    cut.len() == 1 && (cut[0] - halfway).abs() < 1e-9,
                    "{label}: the rim cut {cut:?} from the contact, not {halfway}"
                );

                let built = build(seam, unify, radius);
                if past_touch {
                    // Past the touch distance the cut stays where it is.
                    let kept = near(&built.topo, built.solid);
                    assert!(
                        kept.iter()
                            .any(|&distance| (distance - halfway).abs() < 1e-9),
                        "{label}: vertices {kept:?} from the contact's foot"
                    );
                    continue;
                }
                let family = if unify { &unified } else { &reference };
                assert_eq!(built.census, family.census, "{label}: census");
                let under_moved_band = unify && seam < 2.0 * contact && seam > moved;
                for ((name, here), (_, there)) in built.edits.iter().zip(&family.edits) {
                    if !(under_moved_band && name == "front out by 1") {
                        assert_eq!(here, there, "{label}: {name}");
                    }
                }
                assert_matches(&built, &reference, radius, &label);
                assert_meshes_closed(&built.topo, built.solid, &label);
                let shortest = shortest_boss_arc(&built.topo, built.solid);
                assert!(shortest > 1e-3, "{label}: a boss arc {shortest} long");
                // The contact meets the rim at a vertex of its own, with no
                // other vertex a hair beside it.
                let feet = near(&built.topo, built.solid);
                assert!(
                    feet.len() == 1 && feet[0] < 1e-7,
                    "{label}: vertices {feet:?} from the contact's foot"
                );
                let (added, _) =
                    concave_runs_of(seam, unify, radius, &format!("{label}, concave runs"));
                let expected = if unify { unified_concave } else { raw_concave };
                assert!(
                    ((added - expected) / expected).abs() < 1e-7,
                    "{label}: the concave runs add {added} against {expected}"
                );
            }
        }
    }
}

/// The boss's bottom rim arc from the seam to the fuse's cut at half the
/// seam angle (the side the seam band leaves standing).
fn seam_rim_arc(topo: &Topology, solid: SolidId, seam: f64) -> EdgeId {
    let half = 0.5 * seam;
    let angle = |q: Point3| q.y().atan2(q.x()).to_degrees();
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&edge| {
            let (a, b) = ends(topo, edge);
            matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(_))
                && a.z().abs() < 1e-9
                && b.z().abs() < 1e-9
                && (((angle(a) - half).abs() < 1e-6 && (angle(b) - seam).abs() < 1e-6)
                    || ((angle(b) - half).abs() < 1e-6 && (angle(a) - seam).abs() < 1e-6))
        })
        .expect("the rim arc from the seam to the cut")
}

/// [`seam_rim_arc`] moved onto another circle through the same two ends:
/// its centre `offset` along the arc's bisector, its radius and trim
/// recomputed, its far vertex (at the seam) given a tolerance of 9e-5.
/// Returns the arc.
fn move_rim_arc_off_its_circle(
    topo: &mut Topology,
    solid: SolidId,
    seam: f64,
    offset: f64,
) -> EdgeId {
    let edge = seam_rim_arc(topo, solid, seam);
    let (p, _) = ends(topo, edge);
    let angle = |q: Point3| q.y().atan2(q.x()).to_degrees();
    let data = topo.edge(edge).unwrap();
    let far = if (angle(p) - seam).abs() < 1e-6 {
        data.start()
    } else {
        data.end()
    };
    move_arc_off_its_circle(topo, edge, far, offset);
    edge
}

/// `edge` (an arc) moved onto another circle through the same two ends:
/// its centre `offset` along the arc's bisector (towards its middle), its
/// radius and trim recomputed, the vertex `far` given a tolerance of 9e-5.
fn move_arc_off_its_circle(topo: &mut Topology, edge: EdgeId, far: VertexId, offset: f64) {
    let data = topo.edge(edge).unwrap().clone();
    let EdgeCurve::Circle(circle) = data.curve().clone() else {
        unreachable!()
    };
    let (p, q) = ends(topo, edge);
    let (t0, t1) = data.strict_domain().unwrap();
    let bisector = circle.evaluate(f64::midpoint(t0, t1)) - circle.center();
    let centre = circle.center() + bisector * (offset / bisector.length());
    let moved = Circle3D::with_axes(
        centre,
        circle.normal(),
        (p - centre).length(),
        circle.u_axis(),
        circle.v_axis(),
    )
    .unwrap();
    let near = |t: f64, old: f64| old + (t - old + PI).rem_euclid(TAU) - PI;
    let trim = (near(moved.project(p), t0), near(moved.project(q), t1));
    assert!((moved.evaluate(trim.0) - p).length() < 1e-12);
    assert!((moved.evaluate(trim.1) - q).length() < 1e-12);
    let changed = topo.edge_mut(edge).unwrap();
    changed.set_curve(EdgeCurve::Circle(moved));
    changed.set_trim(Some(trim));
    topo.vertex_mut(far).unwrap().set_tolerance(9e-5).unwrap();
}

/// From the recheck of #2425: the cut beside the seam band's end is joined
/// away only where the two arcs meeting there are one circle, never two
/// circles that only the loose tolerance of a vertex holds together. With
/// the seam at −8.823564253240° the fuse cuts the rim 1.18e-5 beside the R1
/// band's contact, within its touch distance; with the arc from the seam to
/// that cut moved onto another circle through the same ends (8e-5 off, a
/// far vertex of 9e-5: both validators pass), joining the two arcs onto one
/// circle moved the arc's trim and the round refused with an unsupported
/// vertex blend. The arcs now stay apart: the raw fuse and the unified boss
/// each build the smooth recorded corner, valid and closed at every
/// deflection, the moved arc kept as it was, the input untouched. Control:
/// with the arc on its circle the cut is joined away as before.
#[test]
fn a_rim_arc_on_another_circle_is_not_joined_to_its_neighbour() {
    let seam = -8.823_564_253_240;
    let radius = 1.0;
    let reference = build(0.0, false, radius);
    for unify in [false, true] {
        let mut on_circle = None;
        for (offset, moved) in [(0.0, false), (8e-5, true), (-8e-5, true)] {
            let label = format!(
                "{} seam {seam}°, rim arc {offset} off",
                if unify { "unified" } else { "raw" }
            );
            let mut topo = Topology::new();
            let input = body(&mut topo, seam, unify);
            let arc = move_rim_arc_off_its_circle(&mut topo, input, seam, offset);
            let input_volume = assert_valid_closed(&topo, input, &format!("{label}: input"));
            let input_faces = solid_faces(&topo, input).unwrap();
            let kept = format!("{:?}", topo.edge(arc).unwrap());
            let edges = whole_selection(&topo, input);

            let rounded = fillet_cascade(&mut topo, input, &edges, radius)
                .unwrap_or_else(|error| panic!("{label}: {error:?}"));
            let solid = rounded.solid;
            assert_eq!(
                solid_faces(&topo, input).unwrap(),
                input_faces,
                "{label}: input faces"
            );
            assert_eq!(
                format!("{:?}", topo.edge(arc).unwrap()),
                kept,
                "{label}: input arc"
            );
            let volume = assert_valid_closed(&topo, solid, &label);
            assert_smooth_corner(&topo, solid, radius, &label);
            assert_meshes_closed(&topo, solid, &label);
            // The unmoved body adds the reference's material; a moved arc
            // (whose input `solid_volume` reads on its mesh) builds the same
            // solid as the unmoved one.
            let expected = *on_circle.get_or_insert(input_volume + reference.added);
            assert!(
                ((volume - expected) / expected).abs() < 1e-9,
                "{label}: {volume} against {expected}"
            );
            let result_edges = solid_edges(&topo, solid).unwrap();
            // The arc of another circle is kept as it was; on its own
            // circle the cut is joined away and the arc is gone.
            assert_eq!(result_edges.contains(&arc), moved, "{label}: the arc kept");
        }
    }
}

fn uses(topo: &Topology, face: FaceId) -> Vec<(EdgeId, bool, CoedgeId)> {
    let mut uses = Vec::new();
    for &loop_id in topo.loops_of_face(face).unwrap() {
        for &coedge in topo.face_loop(loop_id).unwrap().coedges() {
            let data = topo.coedge(coedge).unwrap();
            uses.push((data.edge(), data.is_forward(), coedge));
        }
    }
    uses
}

/// The straight edges `face` uses both ways: its seams.
fn seams(topo: &Topology, face: FaceId) -> Vec<EdgeId> {
    let uses = uses(topo, face);
    let mut seams: Vec<EdgeId> = uses
        .iter()
        .filter(|(edge, forward, _)| {
            *forward
                && matches!(topo.edge(*edge).unwrap().curve(), EdgeCurve::Line)
                && uses.iter().any(|(e, f, _)| e == edge && !f)
        })
        .map(|(edge, ..)| *edge)
        .collect();
    seams.dedup();
    seams
}

/// A straight use's branch on the boss's cylinder: the ruling at its `u`,
/// run the way the use runs, lifted a period when `lift`.
fn ruling_branch(topo: &Topology, face: FaceId, edge: EdgeId, forward: bool, lift: bool) -> PCurve {
    let FaceSurface::Cylinder(cylinder) = topo.face(face).unwrap().surface() else {
        unreachable!()
    };
    let (a, b) = ends(topo, edge);
    let (u, va) = cylinder.project_point(a);
    let (_, vb) = cylinder.project_point(b);
    let (from, to) = if forward { (va, vb) } else { (vb, va) };
    let u = if lift { u + TAU } else { u };
    PCurve::new(
        Curve2D::Line(Line2D::new(Point2::new(u, from), Vec2::new(0.0, to - from)).unwrap()),
        0.0,
        (to - from).abs(),
    )
}

/// The branch a use stores, as bits: its range and its ends and middle.
fn branch_bits(pcurve: &PCurve) -> [u64; 8] {
    let (s, e) = (pcurve.t_start(), pcurve.t_end());
    let [p, q, m] = [s, e, 0.5 * (s + e)].map(|t| pcurve.evaluate(t));
    [s, e, p.x(), p.y(), q.x(), q.y(), m.x(), m.y()].map(f64::to_bits)
}

/// Every branch stored on a boss face lies on its edge: its ends evaluate
/// on the cylinder to the edge's ends, so no use carries data from another
/// edge or from before a cut.
fn assert_branches_on_their_edges(topo: &Topology, solid: SolidId, label: &str) {
    for face in boss_faces(topo, solid) {
        let FaceSurface::Cylinder(cylinder) = topo.face(face).unwrap().surface() else {
            unreachable!()
        };
        for (edge, forward, coedge) in uses(topo, face) {
            let Some(pcurve) = topo.coedge(coedge).unwrap().pcurve() else {
                continue;
            };
            let (a, b) = ends(topo, edge);
            let (a, b) = if forward { (a, b) } else { (b, a) };
            let on = |t: f64| {
                let uv = pcurve.evaluate(t);
                cylinder.evaluate(uv.x(), uv.y())
            };
            assert!(
                (on(pcurve.t_start()) - a).length() < 1e-9
                    && (on(pcurve.t_end()) - b).length() < 1e-9,
                "{label}: the branch on edge {edge:?} misses it"
            );
        }
    }
}

/// A use's branch: its edge, its direction, its branch's bits and its
/// winding.
type Branch = (EdgeId, bool, [u64; 8], PeriodicWinding);

/// Every branch the boss's faces store.
fn boss_branches(topo: &Topology, solid: SolidId) -> Vec<Branch> {
    let mut found = Vec::new();
    for face in boss_faces(topo, solid) {
        for (edge, forward, coedge) in uses(topo, face) {
            let data = topo.coedge(coedge).unwrap();
            if let Some(pcurve) = data.pcurve() {
                found.push((edge, forward, branch_bits(pcurve), data.periodic_winding()));
            }
        }
    }
    found
}

/// Branches keyed by where their edge lies, which an arena round trip
/// keeps (handles it does not).
fn by_place(
    topo: &Topology,
    branches: &[Branch],
) -> BTreeMap<([i64; 3], bool), ([u64; 8], PeriodicWinding)> {
    branches
        .iter()
        .map(|(edge, forward, bits, winding)| {
            let (a, b) = ends(topo, *edge);
            let middle = a + (b - a) * 0.5;
            let key = [middle.x(), middle.y(), middle.z()].map(|c| (c * 1e6).round() as i64);
            ((key, *forward), (*bits, *winding))
        })
        .collect()
}

/// The convex top edge along y = 0 after the concave runs are rounded:
/// from the seam band's end to the block's far end.
fn front_edge(topo: &Topology, solid: SolidId) -> EdgeId {
    let edges: Vec<EdgeId> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let (a, b) = ends(topo, edge);
            matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Line)
                && [a, b]
                    .iter()
                    .all(|p| p.y().abs() < 1e-9 && (p.z() - TOP).abs() < 1e-9)
                && [a, b].iter().any(|p| (p.x() - 30.0).abs() < 1e-9)
        })
        .collect();
    assert_eq!(edges.len(), 1, "one front top edge");
    edges[0]
}

/// The review's sequence: round the concave runs first, give every straight
/// use of the boss a branch (both uses of each seam, the reverse one lifted
/// a period; the ruling down the block's x = 0 wall), then round the front
/// edge, which builds the corner. Each use the corner leaves on its edge
/// keeps its branch and winding bit for bit, through an arena round trip
/// too; the two uses of a seam keep their own; edges the corner cuts or
/// builds carry none, and no branch lands on an edge it does not lie on. At
/// 180° and −135° the boss is unified and cut along its walk; at 2° it is
/// one face whose seam crosses the corner and is replaced by a ruling there,
/// while the wall's ruling stays.
#[test]
fn boss_branches_survive_the_corner() {
    for (seam, crosses) in [
        (180.0, false),
        (-135.0, false),
        (2.0, true),
        // Seams the seam band moves its slit off: within its touch distance
        // of its boss contact at R1 and R2 (the R1 one under the R2 band),
        // and under both bands; and each within the other radius's width.
        (-4.41175, false),
        (-8.21322, false),
        (-2.0, false),
    ] {
        for radius in RADII {
            let label = format!("seam {seam}°, R{radius}");
            let mut topo = Topology::new();
            let input = body(&mut topo, seam, true);
            let concave: Vec<EdgeId> = selection_keeping(&topo, input, |_, _| true)
                .into_iter()
                .skip(1)
                .collect();
            let rounded = fillet_cascade(&mut topo, input, &concave, radius)
                .unwrap_or_else(|error| panic!("{label}: concave runs: {error:?}"))
                .solid;
            assert!(
                boss_branches(&topo, rounded).is_empty(),
                "{label}: branches already"
            );
            let mut given: Vec<(Branch, bool)> = Vec::new();
            for face in boss_faces(&topo, rounded) {
                let face_seams = seams(&topo, face);
                for (edge, forward, coedge) in uses(&topo, face) {
                    if !matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Line) {
                        continue;
                    }
                    let is_seam = face_seams.contains(&edge);
                    let lift = is_seam && !forward;
                    let branch = ruling_branch(&topo, face, edge, forward, lift);
                    let winding = if lift {
                        PeriodicWinding::new(1, 0)
                    } else {
                        PeriodicWinding::ZERO
                    };
                    given.push(((edge, forward, branch_bits(&branch), winding), is_seam));
                    topo.set_coedge_pcurve(coedge, branch).unwrap();
                    topo.set_coedge_periodic_winding(coedge, winding).unwrap();
                }
            }
            assert!(
                given.iter().filter(|(_, is_seam)| *is_seam).count() >= 2,
                "{label}: no boss seam"
            );
            assert_valid_closed(&topo, rounded, &label);
            assert_branches_on_their_edges(&topo, rounded, &label);

            let front = front_edge(&topo, rounded);
            let solid = fillet_cascade(&mut topo, rounded, &[front], radius)
                .unwrap_or_else(|error| panic!("{label}: front edge: {error:?}"))
                .solid;
            assert_valid_closed(&topo, solid, &label);
            assert_smooth_corner(&topo, solid, radius, &label);
            remus_topology::validation::validate_boundary_authority(&topo).unwrap();
            assert_branches_on_their_edges(&topo, solid, &label);

            let kept = boss_branches(&topo, solid);
            let live: BTreeSet<EdgeId> = boss_faces(&topo, solid)
                .into_iter()
                .flat_map(|face| face_edges(&topo, face).unwrap())
                .collect();
            let mut survived = (0, 0);
            for ((edge, forward, bits, winding), is_seam) in &given {
                if !live.contains(edge) {
                    assert!(!is_seam || crosses, "{label}: seam {edge:?} left the boss");
                    continue;
                }
                assert!(
                    kept.iter()
                        .any(|k| k == &(*edge, *forward, *bits, *winding)),
                    "{label}: the {} use of {} {edge:?} lost its branch or winding: {kept:?}",
                    if *forward { "forward" } else { "reverse" },
                    if *is_seam { "seam" } else { "ruling" }
                );
                if *is_seam {
                    survived.0 += 1;
                } else {
                    survived.1 += 1;
                }
            }
            // Only the uses given a branch carry one.
            assert_eq!(kept.len(), survived.0 + survived.1, "{label}: {kept:?}");
            if crosses {
                assert!(
                    given
                        .iter()
                        .any(|((edge, ..), is_seam)| *is_seam && !live.contains(edge)),
                    "{label}: the crossing seam stayed"
                );
                assert!(survived.1 > 0, "{label}: no ruling stayed");
            } else {
                assert!(survived.0 >= 2, "{label}: the seams' uses");
            }

            // Through an arena round trip.
            let bytes = serialize_solid(&topo, solid).unwrap();
            let mut loaded = Topology::new();
            let restored = deserialize_solid(&bytes, &mut loaded).unwrap();
            assert_eq!(
                by_place(&loaded, &boss_branches(&loaded, restored)),
                by_place(&topo, &kept),
                "{label}: after the arena round trip"
            );
        }
    }
}
/// The slit the seam band moves takes its branches with it and leaves every
/// other use's alone: the input's straight boss uses given branches (both
/// uses of each slit piece, the reverse one lifted a period; the ruling down
/// the block's x = 0 wall), the concave runs rounded with the slit beside
/// the band's contact or under the band. The input keeps every branch bit
/// for bit; in the result the wall's ruling keeps its branch and winding bit
/// for bit, through an arena round trip too, the old slit's edges are gone,
/// and no other use carries a branch.
#[test]
fn the_slit_move_keeps_the_branches_it_leaves() {
    for (seam, radius) in [
        (-4.41173, 1.0),
        (-2.0, 1.0),
        (-8.213_215, 2.0),
        (-4.41175, 2.0),
    ] {
        let label = format!("seam {seam}°, R{radius}");
        let mut topo = Topology::new();
        let input = body(&mut topo, seam, true);
        let mut given: Vec<(Branch, bool)> = Vec::new();
        for face in boss_faces(&topo, input) {
            let face_seams = seams(&topo, face);
            for (edge, forward, coedge) in uses(&topo, face) {
                if !matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Line) {
                    continue;
                }
                let is_seam = face_seams.contains(&edge);
                let lift = is_seam && !forward;
                let branch = ruling_branch(&topo, face, edge, forward, lift);
                let winding = if lift {
                    PeriodicWinding::new(1, 0)
                } else {
                    PeriodicWinding::ZERO
                };
                given.push(((edge, forward, branch_bits(&branch), winding), is_seam));
                topo.set_coedge_pcurve(coedge, branch).unwrap();
                topo.set_coedge_periodic_winding(coedge, winding).unwrap();
            }
        }
        assert!(
            given.iter().filter(|(_, is_seam)| *is_seam).count() >= 4,
            "{label}: the slit's pieces"
        );
        assert_valid_closed(&topo, input, &label);
        let before = boss_branches(&topo, input);
        let pieces = slit_pieces(&topo, input).len();

        let edges = concave_selection(&topo, input);
        let solid = fillet_cascade(&mut topo, input, &edges, radius)
            .unwrap_or_else(|error| panic!("{label}: concave runs: {error:?}"))
            .solid;
        assert_eq!(boss_branches(&topo, input), before, "{label}: the input");
        assert_valid_closed(&topo, solid, &label);
        remus_topology::validation::validate_boundary_authority(&topo).unwrap();
        assert_branches_on_their_edges(&topo, solid, &label);
        let slits = slit_angles(&topo, solid);
        assert!(
            slits.len() == 1 && (slits[0] - seam).abs() > 10.0,
            "{label}: slits {slits:?}"
        );
        assert_eq!(
            slit_pieces(&topo, solid).len(),
            pieces,
            "{label}: the moved slit's pieces"
        );

        let kept = boss_branches(&topo, solid);
        let live: BTreeSet<EdgeId> = boss_faces(&topo, solid)
            .into_iter()
            .flat_map(|face| face_edges(&topo, face).unwrap())
            .collect();
        let mut survived = 0;
        for ((edge, forward, bits, winding), is_seam) in &given {
            if *is_seam {
                assert!(
                    !live.contains(edge),
                    "{label}: the old slit {edge:?} stayed"
                );
                continue;
            }
            if !live.contains(edge) {
                continue;
            }
            assert!(
                kept.iter()
                    .any(|k| k == &(*edge, *forward, *bits, *winding)),
                "{label}: the ruling {edge:?} lost its branch or winding: {kept:?}"
            );
            survived += 1;
        }
        assert!(survived >= 1, "{label}: no ruling stayed");
        assert_eq!(kept.len(), survived, "{label}: {kept:?}");

        let bytes = serialize_solid(&topo, solid).unwrap();
        let mut loaded = Topology::new();
        let restored = deserialize_solid(&bytes, &mut loaded).unwrap();
        assert_eq!(
            by_place(&loaded, &boss_branches(&loaded, restored)),
            by_place(&topo, &kept),
            "{label}: after the arena round trip"
        );
    }
}

/// A boss with a real hole besides its touching cycles (a blind drill
/// through its side above the block, away from the corner) is no walk the
/// corner reads, so the round is what it was before #2408: refused, the
/// arena and the boss's hole as they were. Nor is it the layout whose slit
/// the seam band moves: with the seam beside the band's contact (within
/// the validator's band of it) or under the band, the concave runs alone
/// refuse too, with nothing changed.
#[test]
fn a_boss_with_a_real_hole_stays_refused_and_rolls_back() {
    for radius in RADII {
        let witness = if radius < 1.5 { -4.41173 } else { -8.213_215 };
        for (seam, concave_too) in [(180.0, false), (witness, true), (-2.0, true)] {
            let label = format!("drilled seam {seam}°, R{radius}");
            let mut topo = Topology::new();
            let boss = make_cylinder(&mut topo, BOSS, 40.0).unwrap();
            transform_solid(&mut topo, boss, &Mat4::rotation_z(f64::to_radians(seam))).unwrap();
            let block = make_box(&mut topo, 30.0, 18.0, TOP).unwrap();
            let fused = boolean(&mut topo, BooleanOp::Fuse, block, boss).unwrap();
            let drill = make_cylinder(&mut topo, 1.5, 15.0).unwrap();
            transform_solid(
                &mut topo,
                drill,
                &(Mat4::translation(-20.0, -5.0, 32.0) * Mat4::rotation_y(FRAC_PI_2)),
            )
            .unwrap();
            let input = boolean(&mut topo, BooleanOp::Cut, fused, drill).unwrap();
            unify_faces(&mut topo, input).unwrap();
            let bosses = boss_faces(&topo, input);
            assert_eq!(bosses.len(), 1, "{label}: one boss face");
            let walks = remus_topology::touching_cycles::chart_walks(
                &topo,
                topo.face(bosses[0]).unwrap(),
                true,
            )
            .unwrap();
            assert!(
                walks.spliced && !walks.holes.is_empty(),
                "{label}: no real hole"
            );
            let holes = walks.holes.len();
            let whole = selection_keeping(&topo, input, |_, _| true);
            let selections = if concave_too {
                vec![whole.clone(), whole[1..].to_vec()]
            } else {
                vec![whole]
            };
            for edges in selections {
                let before = live_counts(&topo);
                let faces = solid_faces(&topo, input).unwrap();
                // The corner leaves such a boss alone, as before #2408, and
                // the two stripes meeting there have no other vertex blend;
                // the seam band does not move its slit: refused, with
                // nothing changed.
                assert!(
                    fillet_cascade(&mut topo, input, &edges, radius).is_err(),
                    "{label}: {} edges built",
                    edges.len()
                );
                assert_eq!(live_counts(&topo), before, "{label}: arena changed");
                assert_eq!(solid_faces(&topo, input).unwrap(), faces, "{label}");
                assert!(validate_solid(&topo, input).unwrap().is_valid(), "{label}");
                let walks = remus_topology::touching_cycles::chart_walks(
                    &topo,
                    topo.face(bosses[0]).unwrap(),
                    true,
                )
                .unwrap();
                assert_eq!(walks.holes.len(), holes, "{label}: the drill's hole");
            }
        }
    }
}

/// `edge` (an arc) stored the other way round, as the recheck of #2425
/// stored it: its circle's frame reversed, its ends exchanged, its trim
/// `(t₀, t₁)` made `(−t₁, −t₀)` and every use of it flipped. Each use runs
/// through the same points in the same order as before (checked), so it
/// keeps its branch and winding, which trace the use.
fn store_reversed(topo: &mut Topology, solid: SolidId, edge: EdgeId) {
    let data = topo.edge(edge).unwrap().clone();
    let EdgeCurve::Circle(circle) = data.curve().clone() else {
        panic!("not an arc")
    };
    let (t0, t1) = data.strict_domain().unwrap();
    let mut wires: Vec<WireId> = Vec::new();
    let mut kept = Vec::new();
    for face in solid_faces(topo, solid).unwrap() {
        let face_data = topo.face(face).unwrap();
        for wire in std::iter::once(face_data.outer_wire()).chain(face_data.inner_wires().to_vec())
        {
            let uses_it = topo
                .wire(wire)
                .unwrap()
                .edges()
                .iter()
                .any(|oe| oe.edge() == edge);
            if uses_it && !wires.contains(&wire) {
                wires.push(wire);
            }
        }
        for (used, forward, coedge) in uses(topo, face) {
            if used == edge {
                let coedge = topo.coedge(coedge).unwrap();
                kept.push((
                    face,
                    forward,
                    coedge.pcurve().cloned(),
                    coedge.periodic_winding(),
                ));
            }
        }
    }
    assert!(!kept.is_empty(), "the arc is not used");
    let changed = topo.edge_mut(edge).unwrap();
    changed.set_curve(EdgeCurve::Circle(circle.reversed()));
    changed.set_trim(Some((-t1, -t0)));
    changed.set_start(data.end());
    changed.set_end(data.start());
    for wire in wires {
        let old = topo.wire(wire).unwrap();
        let flipped = old
            .edges()
            .iter()
            .map(|oe| {
                if oe.edge() == edge {
                    OrientedEdge::new(edge, !oe.is_forward())
                } else {
                    *oe
                }
            })
            .collect();
        let replacement = Wire::new(flipped, old.is_closed()).unwrap();
        topo.replace_boundary_wire(wire, replacement).unwrap();
    }
    for (face, forward, pcurve, winding) in kept {
        if let Some(pcurve) = pcurve {
            topo.set_pcurve_oriented(edge, face, !forward, pcurve)
                .unwrap();
        }
        let (.., coedge) = uses(topo, face)
            .into_iter()
            .find(|&(used, f, _)| used == edge && f != forward)
            .unwrap();
        topo.set_coedge_periodic_winding(coedge, winding).unwrap();
    }
    // The same points in the same order along the edge's uses: the stored
    // edge now runs from its old end to its old start.
    let stored = topo.edge(edge).unwrap();
    let EdgeCurve::Circle(reversed) = stored.curve() else {
        unreachable!()
    };
    let (s0, s1) = stored.strict_domain().unwrap();
    for f in [0.0_f64, 0.25, 0.5, 0.75, 1.0] {
        let old = circle.evaluate(f.mul_add(t1 - t0, t0));
        let new = reversed.evaluate(f.mul_add(s0 - s1, s1));
        assert!((old - new).length() < 1e-12, "the arc moved");
    }
}

/// The arcs of the boss's faces that end where its seam slit meets the
/// bottom rim or the ring, in the boss faces' order: the arcs the slit move
/// joins.
fn slit_end_arcs(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    let mut ends_of_slit: Vec<VertexId> = Vec::new();
    for edge in slit_pieces(topo, solid) {
        let data = topo.edge(edge).unwrap();
        ends_of_slit.extend([data.start(), data.end()]);
    }
    let height = |vertex: VertexId| topo.vertex(vertex).unwrap().point().z();
    let foot = *ends_of_slit
        .iter()
        .min_by(|a, b| height(**a).total_cmp(&height(**b)))
        .unwrap();
    let top = *ends_of_slit
        .iter()
        .max_by(|a, b| height(**a).total_cmp(&height(**b)))
        .unwrap();
    let mut arcs: Vec<EdgeId> = Vec::new();
    for face in boss_faces(topo, solid) {
        for edge in face_edges(topo, face).unwrap() {
            let data = topo.edge(edge).unwrap();
            if matches!(data.curve(), EdgeCurve::Circle(_))
                && [foot, top]
                    .iter()
                    .any(|&v| data.start() == v || data.end() == v)
                && !arcs.contains(&edge)
            {
                arcs.push(edge);
            }
        }
    }
    assert_eq!(arcs.len(), 4, "the arcs at the slit's ends");
    arcs
}

/// Bodies whose arcs the corner's joins read: the unified seams beside the
/// band's contact whose slit the band moves, joining the arcs at its ends
/// (each arc there), and the seams whose fuse cuts the rim beside the
/// band's end, raw and unified (the arc from the seam to the cut). The
/// arena is built the same way each time, so an arc's handle names it in
/// every build. `(seam, unify, radius, arcs)`.
fn joined_arcs() -> Vec<(f64, bool, f64, Vec<EdgeId>)> {
    let mut cases = Vec::new();
    for (seam, unify, radius, slit) in [
        (-4.411_73, true, 1.0, true),
        (-8.213_215, true, 2.0, true),
        (-8.823_564_253_240, false, 1.0, false),
        (-8.823_564_253_240, true, 1.0, false),
        (-16.426_43, false, 2.0, false),
        (-16.426_43, true, 2.0, false),
    ] {
        let mut topo = Topology::new();
        let input = body(&mut topo, seam, unify);
        let arcs = if slit {
            slit_end_arcs(&topo, input)
        } else {
            vec![seam_rim_arc(&topo, input, seam)]
        };
        cases.push((seam, unify, radius, arcs));
    }
    cases
}

/// From the recheck of #2425: an arc stored the other way round (its
/// circle's frame reversed, its ends exchanged, its trim `(−t₁, −t₀)`, its
/// uses flipped) runs through the same points in the same order, and is
/// joined as before. Reading the circles' normals alone refused such a join:
/// the slit move at unified R1 −4.41173° and R2 −8.213215° failed, and the
/// rim cut beside the band's end stayed. Each arc the slit move or the rim
/// cut joins, stored so, builds what the body as built does: valid inputs,
/// the same census, neighbours, material probes, direct edits, volume, slit,
/// shortest boss arc and vertex count, the arc joined away alike, the corner
/// smooth and recorded (G1 to every neighbour, a face record from the
/// input's faces), branches on their edges and closed meshes at every
/// deflection.
#[test]
fn an_arc_stored_the_other_way_round_is_joined_as_before() {
    for (seam, unify, radius, arcs) in joined_arcs() {
        let reference = build(seam, unify, radius);
        let reference_edges = solid_edges(&reference.topo, reference.solid).unwrap();
        let reference_volume = solid_volume(&reference.topo, reference.solid, 0.01).unwrap();
        for arc in arcs {
            let label = format!(
                "{} seam {seam}°, R{radius}, arc {arc:?} reversed",
                if unify { "unified" } else { "raw" }
            );
            let built = build_prepared(seam, unify, radius, |_, _| true, &|topo, input| {
                store_reversed(topo, input, arc);
                assert_valid_closed(topo, input, "the reversed input");
            });
            assert_eq!(built.census, reference.census, "{label}: census");
            assert_eq!(built.neighbours, reference.neighbours, "{label}");
            assert_eq!(built.inside, reference.inside, "{label}: probes");
            assert_eq!(built.edits, reference.edits, "{label}: direct edits");
            let volume = solid_volume(&built.topo, built.solid, 0.01).unwrap();
            assert!(
                ((volume - reference_volume) / reference_volume).abs() < 1e-9,
                "{label}: {volume} against {reference_volume}"
            );
            assert_eq!(
                slit_angles(&built.topo, built.solid),
                slit_angles(&reference.topo, reference.solid),
                "{label}: slits"
            );
            let shortest = shortest_boss_arc(&built.topo, built.solid);
            let expected = shortest_boss_arc(&reference.topo, reference.solid);
            assert!(
                shortest > 1e-3 && (shortest - expected).abs() < 1e-9,
                "{label}: shortest boss arc {shortest} against {expected}"
            );
            assert_eq!(
                solid_vertices(&built.topo, built.solid).unwrap().len(),
                solid_vertices(&reference.topo, reference.solid)
                    .unwrap()
                    .len(),
                "{label}: vertices"
            );
            let edges = solid_edges(&built.topo, built.solid).unwrap();
            assert_eq!(
                edges.contains(&arc),
                reference_edges.contains(&arc),
                "{label}: the arc joined alike"
            );
            assert_branches_on_their_edges(&built.topo, built.solid, &label);
            assert_meshes_closed(&built.topo, built.solid, &label);
        }
    }
}

/// The bottom rim's arcs the slit move joins, each moved onto another circle
/// through the same two ends (8e-5 off, its far end's vertex given 9e-5;
/// both validators pass), at the unified R1 −4.41173° and R2 −8.213215°
/// witnesses. They are never joined, so the slit cannot leave the band's
/// width and the round refuses (an unsupported vertex blend, as it did
/// before the slit move joined arcs by their carriers) with the arena, the
/// input and the arc as they were. (The ring's arcs, moved so, mesh open:
/// no valid input.)
#[test]
fn an_arc_at_the_slit_on_another_circle_is_not_joined() {
    for (seam, unify, radius, arcs) in joined_arcs().into_iter().take(2) {
        for arc in arcs {
            let label = format!("unified seam {seam}°, R{radius}, arc {arc:?} 8e-5 off");
            let mut topo = Topology::new();
            let input = body(&mut topo, seam, unify);
            let (a, b) = ends(&topo, arc);
            if a.z().abs() > 1e-9 || b.z().abs() > 1e-9 {
                // The ring's arcs: moved, the input meshes open.
                continue;
            }
            let data = topo.edge(arc).unwrap();
            let on_slit = slit_pieces(&topo, input).into_iter().any(|piece| {
                let piece = topo.edge(piece).unwrap();
                [piece.start(), piece.end()].contains(&data.start())
            });
            let far = if on_slit { data.end() } else { data.start() };
            move_arc_off_its_circle(&mut topo, arc, far, 8e-5);
            assert_valid_closed(&topo, input, &format!("{label}: input"));
            let input_faces = solid_faces(&topo, input).unwrap();
            let kept = format!("{:?}", topo.edge(arc).unwrap());
            let before = live_counts(&topo);
            let edges = whole_selection(&topo, input);
            let Err(error) = fillet_cascade(&mut topo, input, &edges, radius) else {
                panic!("{label}: the slit moved over a joined arc");
            };
            assert!(
                matches!(
                    error,
                    OperationsError::Blend(BlendError::UnsupportedVertexBlend { .. })
                ),
                "{label}: {error:?}"
            );
            assert_eq!(live_counts(&topo), before, "{label}: arena changed");
            assert_eq!(solid_faces(&topo, input).unwrap(), input_faces, "{label}");
            assert_eq!(format!("{:?}", topo.edge(arc).unwrap()), kept, "{label}");
            assert!(validate_solid(&topo, input).unwrap().is_valid(), "{label}");
        }
    }
}
