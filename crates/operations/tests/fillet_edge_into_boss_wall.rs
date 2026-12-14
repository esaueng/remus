//! Fillets of a block's straight top edge that dead-ends in a round boss.
//!
//! A cylinder fused onto the corner of a block, and rising past its top,
//! leaves the block two convex top edges that each run straight into the
//! boss's wall. Rounding one is an ordinary edge fillet everywhere but at
//! that end, where the rolling ball stops against the wall: the band is the
//! ball's cylinder cut by the boss's, and the boss wall grows over the
//! sliver the band uncovers. The rebuild used to leave the wall untouched
//! (`shell has 5 free (boundary) edges`) and the walking builder then
//! refused the edge (`trimming-failure`).
//!
//! These tests hold the result to exact faces only (planes and cylinders),
//! the band's end to the curve where the two cylinders cross, and the
//! material removed to its closed form, wherever the boss's parameter seam
//! happens to lie: on the block's corner (a primitive boss), elsewhere on
//! the wall, or inside the sliver itself.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::blend_ops::{BlendEngine, BlendResult, fillet_cascade};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::transform::transform_solid;
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::validation::validate_shell_closed;

const BOSS: f64 = 12.0;
const BOSS_HEIGHT: f64 = 40.0;
const BLOCK: (f64, f64, f64) = (30.0, 18.0, 24.0);
const MEASURE_DEFLECTION: f64 = 0.002;

/// The block's two top edges that end on the boss.
#[derive(Clone, Copy, Debug, PartialEq)]
enum TopEdge {
    /// Along x on the front wall `y = 0`, ending at `(BOSS, 0, top)`.
    Front,
    /// Along y on the side wall `x = 0`, ending at `(0, BOSS, top)`.
    Side,
}

impl TopEdge {
    /// `(along, across, down)` of a point: its distance along the edge from
    /// the boss's axis plane, across the block's top from the edge, and down
    /// the wall from the edge.
    fn frame(self, p: Point3) -> (f64, f64, f64) {
        match self {
            Self::Front => (p.x(), p.y(), BLOCK.2 - p.z()),
            Self::Side => (p.y(), p.x(), BLOCK.2 - p.z()),
        }
    }

    fn point(self, along: f64, across: f64, down: f64) -> Point3 {
        match self {
            Self::Front => Point3::new(along, across, BLOCK.2 - down),
            Self::Side => Point3::new(across, along, BLOCK.2 - down),
        }
    }

    /// The edge's length measured from the boss's axis plane.
    fn reach(self) -> f64 {
        match self {
            Self::Front => BLOCK.0,
            Self::Side => BLOCK.1,
        }
    }
}

/// The boss on the block's corner, its seam turned `seam_degrees` about its
/// axis from the block's front wall.
fn body(topo: &mut Topology, seam_degrees: f64) -> SolidId {
    let boss = make_cylinder(topo, BOSS, BOSS_HEIGHT).unwrap();
    if seam_degrees != 0.0 {
        transform_solid(topo, boss, &Mat4::rotation_z(seam_degrees.to_radians())).unwrap();
    }
    let block = make_box(topo, BLOCK.0, BLOCK.1, BLOCK.2).unwrap();
    boolean(topo, BooleanOp::Fuse, block, boss).unwrap()
}

fn top_edge(topo: &Topology, solid: SolidId, which: TopEdge) -> EdgeId {
    let (a, b) = (
        which.point(BOSS, 0.0, 0.0),
        which.point(which.reach(), 0.0, 0.0),
    );
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&edge_id| {
            let edge = topo.edge(edge_id).unwrap();
            let start = topo.vertex(edge.start()).unwrap().point();
            let end = topo.vertex(edge.end()).unwrap().point();
            ((start - a).length() < 1e-6 && (end - b).length() < 1e-6)
                || ((start - b).length() < 1e-6 && (end - a).length() < 1e-6)
        })
        .unwrap_or_else(|| panic!("edge {a:?} -- {b:?}"))
}

fn has_vertex(topo: &Topology, solid: SolidId, at: Point3) -> bool {
    solid_vertices(topo, solid)
        .unwrap()
        .into_iter()
        .any(|v| (topo.vertex(v).unwrap().point() - at).length() < 1e-6)
}

/// The material a fillet of radius `r` takes off `which`: the corner's
/// section outside the ball, swept from the edge's far end to the boss wall.
///
/// At `across = r(1 − sin φ)` the section is `r(1 − cos φ)` deep and the
/// wall stands `√(BOSS² − across²)` from the axis plane (Simpson over `φ`,
/// in which the integrand is smooth).
fn removed_volume(which: TopEdge, r: f64) -> f64 {
    let section = (1.0 - PI / 4.0) * r * r;
    let behind_wall = |phi: f64| {
        let across = r * (1.0 - phi.sin());
        r * (1.0 - phi.cos()) * BOSS.mul_add(BOSS, -(across * across)).sqrt() * r * phi.cos()
    };
    let steps = 2000_u32;
    let h = FRAC_PI_2 / f64::from(steps);
    let mut sum = behind_wall(0.0) + behind_wall(FRAC_PI_2);
    for k in 1..steps {
        let weight = if k % 2 == 1 { 4.0 } else { 2.0 };
        sum += weight * behind_wall(f64::from(k) * h);
    }
    which.reach().mul_add(section, -(sum * h / 3.0))
}

/// The filleted body is closed, valid, and carries no issue but the
/// validator's standing note on a seamed wall whose foot is not a whole rim
/// (the fused body has it before any fillet when the seam is on the corner).
fn assert_valid(topo: &Topology, solid: SolidId, label: &str) -> usize {
    let shell = topo
        .shell(topo.solid(solid).unwrap().outer_shell())
        .unwrap();
    assert!(
        validate_shell_closed(shell, topo).is_ok(),
        "{label}: open shell"
    );
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    for issue in &report.issues {
        assert!(
            issue.severity == Severity::Warning
                && issue.description.contains("full-turn rim cycles"),
            "{label}: {issue:?}"
        );
    }
    report.issues.len()
}

/// Every face is a plane or a cylinder: nothing sampled, nothing fitted.
fn assert_exact_faces(topo: &Topology, solid: SolidId, label: &str) {
    for face in solid_faces(topo, solid).unwrap() {
        let surface = topo.face(face).unwrap().surface();
        assert!(
            matches!(
                surface,
                FaceSurface::Plane { .. } | FaceSurface::Cylinder(_)
            ),
            "{label}: face {} is a {}",
            face.index(),
            surface.type_tag()
        );
    }
}

/// The band of `which`: the one cylinder of radius `r` along the edge.
fn band(topo: &Topology, solid: SolidId, which: TopEdge, r: f64, label: &str) -> FaceId {
    let along = which.point(1.0, 0.0, 0.0) - which.point(0.0, 0.0, 0.0);
    let bands: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| match topo.face(face).unwrap().surface() {
            FaceSurface::Cylinder(cylinder) => {
                (cylinder.radius() - r).abs() < 1e-9 && cylinder.axis().cross(along).length() < 1e-9
            }
            _ => false,
        })
        .collect();
    assert_eq!(bands.len(), 1, "{label}: bands of {which:?}");
    bands[0]
}

/// The band ends on the boss: its contacts stand on the wall, and the curve
/// between them lies on both cylinders along its whole length.
fn assert_band_ends_on_the_wall(
    topo: &Topology,
    solid: SolidId,
    which: TopEdge,
    r: f64,
    label: &str,
) {
    let on_top = which.point(BOSS.mul_add(BOSS, -(r * r)).sqrt(), r, 0.0);
    let on_wall = which.point(BOSS, 0.0, r);
    assert!(has_vertex(topo, solid, on_top), "{label}: top contact");
    assert!(has_vertex(topo, solid, on_wall), "{label}: wall contact");

    let face = band(topo, solid, which, r, label);
    let wire = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
    let mut end_pieces = 0;
    let (mut reached_top, mut reached_wall) = (false, false);
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).unwrap();
        let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
            continue;
        };
        end_pieces += 1;
        for vertex in [edge.start(), edge.end()] {
            let p = topo.vertex(vertex).unwrap().point();
            reached_top |= (p - on_top).length() < 1e-6;
            reached_wall |= (p - on_wall).length() < 1e-6;
        }
        let (t0, t1) = curve.domain();
        for k in 0..=64 {
            let p = curve.evaluate((t1 - t0).mul_add(f64::from(k) / 64.0, t0));
            let (along, across, down) = which.frame(p);
            let off_boss = (along.hypot(across) - BOSS).abs();
            let off_band = ((across - r).hypot(down - r) - r).abs();
            assert!(
                off_boss < 1e-7 && off_band < 1e-7,
                "{label}: end boundary strays {off_boss:.2e} from the boss, \
                 {off_band:.2e} from the band"
            );
        }
    }
    // One piece, or two where the boss's seam crosses the end.
    assert!(
        (1..=2).contains(&end_pieces),
        "{label}: {end_pieces} end pieces"
    );
    assert!(reached_top && reached_wall, "{label}: end boundary's ends");
}

struct Filleted {
    topo: Topology,
    result: BlendResult,
    /// Volume before, and after.
    volumes: (f64, f64),
    /// Issues the fused body carried before the fillet.
    standing_issues: usize,
}

fn fillet(seam_degrees: f64, edges: &[TopEdge], r: f64) -> Filleted {
    let mut topo = Topology::new();
    let solid = body(&mut topo, seam_degrees);
    let standing_issues = validate_solid(&topo, solid).unwrap().issues.len();
    let before = solid_volume(&topo, solid, MEASURE_DEFLECTION).unwrap();
    let ids: Vec<EdgeId> = edges
        .iter()
        .map(|&which| top_edge(&topo, solid, which))
        .collect();
    let result = fillet_cascade(&mut topo, solid, &ids, r)
        .unwrap_or_else(|error| panic!("seam {seam_degrees}° {edges:?} r={r}: {error}"));
    assert_eq!(result.succeeded, ids);
    assert!(!result.is_partial && result.failed.is_empty());
    let after = solid_volume(&topo, result.solid, MEASURE_DEFLECTION).unwrap();
    Filleted {
        topo,
        result,
        volumes: (before, after),
        standing_issues,
    }
}

/// Everything one fillet is held to. Returns the issues it validates with.
fn assert_exact_fillet(seam_degrees: f64, edges: &[TopEdge], r: f64) -> (usize, usize) {
    let label = format!("seam {seam_degrees}° {edges:?} r={r}");
    let Filleted {
        topo,
        result,
        volumes: (before, after),
        standing_issues,
    } = fillet(seam_degrees, edges, r);
    assert_eq!(result.engine, BlendEngine::RollingBall, "{label}");
    let issues = assert_valid(&topo, result.solid, &label);
    assert_exact_faces(&topo, result.solid, &label);
    for &which in edges {
        assert_band_ends_on_the_wall(&topo, result.solid, which, r, &label);
    }
    let removed: f64 = edges.iter().map(|&which| removed_volume(which, r)).sum();
    assert!(
        (before - after - removed).abs() < 2e-3,
        "{label}: removed {} of {removed}",
        before - after
    );
    // Each band is a new face owed to its edge's two walls; nothing else is
    // new and nothing is orphaned.
    let origins = result.face_origins.expect("the rebuild reports lineage");
    assert!(origins.created_unattributed.is_empty(), "{label}");
    assert_eq!(origins.created.len(), edges.len(), "{label}");
    for (_, sources) in &origins.created {
        assert_eq!(sources.len(), 2, "{label}: a band's sources");
    }
    (standing_issues, issues)
}

#[test]
fn edge_into_a_primitive_boss_fillets_exactly_at_each_radius() {
    for r in [0.5, 1.0, 2.0, 3.0] {
        for which in [TopEdge::Front, TopEdge::Side] {
            let (standing, issues) = assert_exact_fillet(0.0, &[which], r);
            assert!(issues <= standing, "{which:?} r={r}: new validator issues");
        }
    }
}

#[test]
fn both_edges_into_the_boss_fillet_together() {
    for r in [1.0, 3.0] {
        for seam in [0.0, 2.0, 200.0] {
            let (standing, issues) = assert_exact_fillet(seam, &[TopEdge::Front, TopEdge::Side], r);
            assert!(
                issues <= standing,
                "seam {seam}° r={r}: new validator issues"
            );
        }
    }
}

#[test]
fn seam_elsewhere_on_the_boss_changes_nothing() {
    // Over the block's top, at the far corner, and round the back.
    for seam in [30.0, 90.0, 180.0, 357.0] {
        for which in [TopEdge::Front, TopEdge::Side] {
            assert_exact_fillet(seam, &[which], 1.0);
        }
    }
    // Clear of the block the wall keeps whole rims: nothing to note at all.
    for seam in [180.0, 357.0] {
        let (_, issues) = assert_exact_fillet(seam, &[TopEdge::Front], 2.0);
        assert_eq!(issues, 0, "seam {seam}°");
    }
}

#[test]
fn seam_inside_the_uncovered_sliver_stays_where_it_is() {
    // The band of radius r uncovers the wall out to asin(r / BOSS) from the
    // edge's own wall: 4.78° at r = 1, 14.48° at r = 3.
    for (seam, which, r) in [
        (2.0, TopEdge::Front, 1.0),
        (4.0, TopEdge::Front, 3.0),
        (10.0, TopEdge::Front, 3.0),
        (88.0, TopEdge::Side, 1.0),
        (80.0, TopEdge::Side, 3.0),
    ] {
        let (_, issues) = assert_exact_fillet(seam, &[which], r);
        assert_eq!(issues, 0, "seam {seam}° {which:?} r={r}");
    }
    // On the band's own contact.
    let at_contact = (1.0_f64 / BOSS).asin().to_degrees();
    assert_exact_fillet(at_contact, &[TopEdge::Front], 1.0);
}

#[test]
fn seam_position_does_not_change_the_solid() {
    let volume = |seam: f64| {
        let filleted = fillet(seam, &[TopEdge::Front, TopEdge::Side], 2.0);
        filleted.volumes.1
    };
    let reference = volume(0.0);
    for seam in [2.0, 45.0, 88.0, 200.0] {
        assert!(
            (volume(seam) - reference).abs() < 1e-3,
            "seam {seam}°: {} against {reference}",
            volume(seam)
        );
    }
}
