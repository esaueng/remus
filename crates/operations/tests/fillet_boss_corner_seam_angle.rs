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
//! a face record that reads from the input's faces, and leave the input as
//! it was.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceId;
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

/// The selection: the convex top edge along y = 0, the concave ruling below
/// its end and every piece of the concave top arc.
fn selection(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    let p = Point3::new;
    let mut edges = vec![
        edge_between(topo, solid, p(BOSS, 0.0, TOP), p(30.0, 0.0, TOP)),
        edge_between(topo, solid, p(BOSS, 0.0, TOP), p(BOSS, 0.0, 0.0)),
    ];
    let on_arc = |q: Point3| {
        (q.z() - TOP).abs() < 1e-6
            && (q.x().hypot(q.y()) - BOSS).abs() < 1e-6
            && q.x() > -1e-6
            && q.y() > -1e-6
    };
    let arc: Vec<EdgeId> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let (a, b) = ends(topo, edge);
            matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(_))
                && on_arc(a)
                && on_arc(b)
        })
        .collect();
    assert!(!arc.is_empty(), "no top arc");
    edges.extend(arc);
    edges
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
}

fn build(seam_deg: f64, radius: f64) -> Built {
    let label = format!("seam {seam_deg}°, R{radius}");
    let mut topo = Topology::new();
    let input = body(&mut topo, seam_deg);
    let input_faces = solid_faces(&topo, input).unwrap();
    let input_volume = solid_volume(&topo, input, 0.01).unwrap();
    let edges = selection(&topo, input);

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
    Built {
        census: census(&topo, solid),
        volume,
        inside,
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
