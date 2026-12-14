//! Fillets of a straight convex edge that dead-ends in a round wall.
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
//! The same end from the inside: a tongue standing on a block's floor and
//! reaching into a round bore has two top edges that run into the bore's
//! wall, which the ball meets from within.
//!
//! These tests hold the result to exact faces only (planes and cylinders),
//! the band's end to the curve where the two cylinders cross, and the
//! material removed to its closed form, wherever the wall's parameter seam
//! happens to lie: on the block's corner (a primitive boss), elsewhere on
//! the wall, or inside the sliver itself.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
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

const MEASURE_DEFLECTION: f64 = 0.002;

/// How far the band's fitted end may stray from either cylinder: a tenth of
/// the kernel's linear tolerance.
const END_FIT: f64 = 1e-8;

const BOSS: f64 = 12.0;
const BOSS_HEIGHT: f64 = 40.0;
const BLOCK: (f64, f64, f64) = (30.0, 18.0, 24.0);

const BORE: f64 = 12.0;
const BORE_AXIS: (f64, f64) = (30.0, 30.0);
const BORED_BLOCK: (f64, f64, f64) = (60.0, 60.0, 40.0);
/// The tongue's free end, its root inside the block, and its top.
const TONGUE: (f64, f64, f64) = (36.0, 50.0, 20.0);
/// A tongue's two walls: uneven about the bore's axis, so its edges meet the
/// wall at different slants, or even about it.
const UNEVEN: [f64; 2] = [25.0, 32.0];
const EVEN: [f64; 2] = [27.0, 33.0];

/// A horizontal convex edge running end-on into a round wall about a
/// vertical axis.
#[derive(Clone, Copy, Debug)]
struct Run {
    /// The edge's end on the wall.
    corner: Point3,
    /// Its other end, on a face square to it.
    far: Point3,
    /// Across the top from the edge, into the body (unit).
    across: Vec3,
    /// The wall's axis, and its radius.
    axis: (f64, f64),
    wall: f64,
}

impl Run {
    /// Along the edge towards the wall (unit).
    fn along(&self) -> Vec3 {
        (self.corner - self.far).normalize().unwrap()
    }

    fn radial_distance(&self, p: Point3) -> f64 {
        (p.x() - self.axis.0).hypot(p.y() - self.axis.1)
    }

    /// How far past the corner (along the edge) the wall stands at `across`
    /// from the edge: the nearer of the line's two crossings.
    fn wall_past_corner(&self, across: f64) -> f64 {
        let start = self.corner + self.across * across;
        let along = self.along();
        let (qx, qy) = (start.x() - self.axis.0, start.y() - self.axis.1);
        let b = qx.mul_add(along.x(), qy * along.y());
        let c = self.wall.mul_add(-self.wall, qx.mul_add(qx, qy * qy));
        let root = b.mul_add(b, -c).sqrt();
        let (near, far) = (-b - root, -b + root);
        if near.abs() <= far.abs() { near } else { far }
    }

    /// The band's contact on the top face, where it meets the wall.
    fn top_contact(&self, r: f64) -> Point3 {
        self.corner + self.across * r + self.along() * self.wall_past_corner(r)
    }

    /// Its contact down the edge's own wall.
    fn wall_contact(&self, r: f64) -> Point3 {
        Point3::new(self.corner.x(), self.corner.y(), self.corner.z() - r)
    }

    /// The material a fillet of radius `r` takes off the edge: the corner's
    /// section outside the ball, swept from the edge's far end to the wall.
    ///
    /// At `across = r(1 − sin φ)` the section is `r(1 − cos φ)` deep and the
    /// wall stands `wall_past_corner(across)` beyond the edge's own length
    /// (Simpson over `φ`, in which the integrand is smooth).
    fn removed_volume(&self, r: f64) -> f64 {
        let length = (self.corner - self.far).length();
        let slice = |phi: f64| {
            let across = r * (1.0 - phi.sin());
            r * (1.0 - phi.cos()) * (length + self.wall_past_corner(across)) * r * phi.cos()
        };
        let steps = 2000_u32;
        let h = FRAC_PI_2 / f64::from(steps);
        let mut sum = slice(0.0) + slice(FRAC_PI_2);
        for k in 1..steps {
            let weight = if k % 2 == 1 { 4.0 } else { 2.0 };
            sum += weight * slice(f64::from(k) * h);
        }
        sum * h / 3.0
    }
}

/// The block's top edge along x on its front wall, ending at the boss.
const FRONT: Run = Run {
    corner: Point3::new(BOSS, 0.0, BLOCK.2),
    far: Point3::new(BLOCK.0, 0.0, BLOCK.2),
    across: Vec3::new(0.0, 1.0, 0.0),
    axis: (0.0, 0.0),
    wall: BOSS,
};

/// The block's top edge along y on its side wall, ending at the boss.
const SIDE: Run = Run {
    corner: Point3::new(0.0, BOSS, BLOCK.2),
    far: Point3::new(0.0, BLOCK.1, BLOCK.2),
    across: Vec3::new(1.0, 0.0, 0.0),
    axis: (0.0, 0.0),
    wall: BOSS,
};

/// One of the two top edges of the tongue between `walls`, ending on the
/// bore.
fn tongue_edge(walls: [f64; 2], which: usize) -> Run {
    let y = walls[which];
    let reach = BORE
        .mul_add(BORE, -((y - BORE_AXIS.1) * (y - BORE_AXIS.1)))
        .sqrt();
    Run {
        corner: Point3::new(BORE_AXIS.0 + reach, y, TONGUE.2),
        far: Point3::new(TONGUE.0, y, TONGUE.2),
        across: Vec3::new(0.0, if which == 0 { 1.0 } else { -1.0 }, 0.0),
        axis: BORE_AXIS,
        wall: BORE,
    }
}

/// The boss on the block's corner, its seam turned `seam_degrees` about its
/// axis from the block's front wall.
fn boss_body(topo: &mut Topology, seam_degrees: f64) -> SolidId {
    let boss = make_cylinder(topo, BOSS, BOSS_HEIGHT).unwrap();
    if seam_degrees != 0.0 {
        transform_solid(topo, boss, &Mat4::rotation_z(seam_degrees.to_radians())).unwrap();
    }
    let block = make_box(topo, BLOCK.0, BLOCK.1, BLOCK.2).unwrap();
    boolean(topo, BooleanOp::Fuse, block, boss).unwrap()
}

/// A block with a round through-bore and a tongue between `walls` standing
/// on its floor, rooted in the bore's wall and reaching into the bore. The
/// bore's seam is turned `seam_degrees` from the direction the tongue points
/// back along.
fn bore_body(topo: &mut Topology, seam_degrees: f64, walls: [f64; 2]) -> SolidId {
    let block = make_box(topo, BORED_BLOCK.0, BORED_BLOCK.1, BORED_BLOCK.2).unwrap();
    let bore = make_cylinder(topo, BORE, BORED_BLOCK.2 + 20.0).unwrap();
    if seam_degrees != 0.0 {
        transform_solid(topo, bore, &Mat4::rotation_z(seam_degrees.to_radians())).unwrap();
    }
    transform_solid(
        topo,
        bore,
        &Mat4::translation(BORE_AXIS.0, BORE_AXIS.1, -10.0),
    )
    .unwrap();
    let drilled = boolean(topo, BooleanOp::Cut, block, bore).unwrap();
    let tongue = make_box(topo, TONGUE.1 - TONGUE.0, walls[1] - walls[0], TONGUE.2).unwrap();
    transform_solid(topo, tongue, &Mat4::translation(TONGUE.0, walls[0], 0.0)).unwrap();
    boolean(topo, BooleanOp::Fuse, drilled, tongue).unwrap()
}

fn edge_of(topo: &Topology, solid: SolidId, run: &Run) -> EdgeId {
    let (a, b) = (run.corner, run.far);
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

/// The filleted body is closed, valid, and carries no issue but the
/// validator's standing note on a seamed wall whose foot is not a whole rim
/// (a body with its seam on the corner has it before any fillet, and the
/// rebuild's face merge leaves it on any fillet of one whose seam crosses
/// the block). Returns how many issues it carries.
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

/// The band of `run`: the one cylinder of radius `r` whose axis is the
/// rolling ball's path along the edge.
fn band(topo: &Topology, solid: SolidId, run: &Run, r: f64, label: &str) -> FaceId {
    let along = run.along();
    let centre = run.corner + run.across * r - Vec3::new(0.0, 0.0, r);
    let bands: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| match topo.face(face).unwrap().surface() {
            FaceSurface::Cylinder(cylinder) => {
                let offset = cylinder.origin() - centre;
                (cylinder.radius() - r).abs() < 1e-9
                    && cylinder.axis().cross(along).length() < 1e-9
                    && offset.cross(along).length() < 1e-6
            }
            _ => false,
        })
        .collect();
    assert_eq!(bands.len(), 1, "{label}: bands of {run:?}");
    bands[0]
}

/// The band ends on the wall: its contacts stand there, and the curve
/// between them stays within [`END_FIT`] of both cylinders along its whole
/// length.
fn assert_band_ends_on_the_wall(topo: &Topology, solid: SolidId, run: &Run, r: f64, label: &str) {
    let (on_top, on_wall) = (run.top_contact(r), run.wall_contact(r));
    assert!(has_vertex(topo, solid, on_top), "{label}: top contact");
    assert!(has_vertex(topo, solid, on_wall), "{label}: wall contact");

    let face = band(topo, solid, run, r, label);
    let wire = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
    let mut end_pieces = 0;
    let (mut reached_top, mut reached_wall) = (false, false);
    let mut worst = 0.0_f64;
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
        for k in 0..=4096 {
            let p = curve.evaluate((t1 - t0).mul_add(f64::from(k) / 4096.0, t0));
            let across = (p - run.corner).dot(run.across);
            let down = run.corner.z() - p.z();
            let off_wall = (run.radial_distance(p) - run.wall).abs();
            let off_band = ((across - r).hypot(down - r) - r).abs();
            worst = worst.max(off_wall).max(off_band);
        }
    }
    assert!(
        worst <= END_FIT,
        "{label}: the end boundary strays {worst:.3e} from a cylinder"
    );
    // One piece, or two where the wall's seam crosses the end.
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
    /// Issues the body carried before the fillet.
    standing_issues: usize,
}

fn fillet(mut topo: Topology, solid: SolidId, runs: &[Run], r: f64, label: &str) -> Filleted {
    let standing_issues = validate_solid(&topo, solid).unwrap().issues.len();
    let before = solid_volume(&topo, solid, MEASURE_DEFLECTION).unwrap();
    let ids: Vec<EdgeId> = runs.iter().map(|run| edge_of(&topo, solid, run)).collect();
    let result = fillet_cascade(&mut topo, solid, &ids, r)
        .unwrap_or_else(|error| panic!("{label}: {error}"));
    assert_eq!(result.succeeded, ids, "{label}");
    assert!(!result.is_partial && result.failed.is_empty(), "{label}");
    let after = solid_volume(&topo, result.solid, MEASURE_DEFLECTION).unwrap();
    Filleted {
        topo,
        result,
        volumes: (before, after),
        standing_issues,
    }
}

/// Everything one fillet is held to. Returns the issues the body carried
/// before, and those the result validates with.
fn assert_exact_fillet(
    topo: Topology,
    solid: SolidId,
    runs: &[Run],
    r: f64,
    label: &str,
) -> (usize, usize) {
    let Filleted {
        topo,
        result,
        volumes: (before, after),
        standing_issues,
    } = fillet(topo, solid, runs, r, label);
    assert_eq!(result.engine, BlendEngine::RollingBall, "{label}");
    let issues = assert_valid(&topo, result.solid, label);
    assert_exact_faces(&topo, result.solid, label);
    for run in runs {
        assert_band_ends_on_the_wall(&topo, result.solid, run, r, label);
    }
    let removed: f64 = runs.iter().map(|run| run.removed_volume(r)).sum();
    assert!(
        (before - after - removed).abs() < 2e-3,
        "{label}: removed {} of {removed}",
        before - after
    );
    // Each band is a new face owed to its edge's two walls; nothing else is
    // new and nothing is orphaned.
    let origins = result.face_origins.expect("the rebuild reports lineage");
    assert!(origins.created_unattributed.is_empty(), "{label}");
    assert_eq!(origins.created.len(), runs.len(), "{label}");
    for (_, sources) in &origins.created {
        assert_eq!(sources.len(), 2, "{label}: a band's sources");
    }
    (standing_issues, issues)
}

fn boss_fillet(seam_degrees: f64, runs: &[Run], r: f64) -> (usize, usize) {
    let mut topo = Topology::new();
    let solid = boss_body(&mut topo, seam_degrees);
    let label = format!("boss, seam {seam_degrees}°, {} edge(s), r={r}", runs.len());
    assert_exact_fillet(topo, solid, runs, r, &label)
}

fn bore_fillet(seam_degrees: f64, walls: [f64; 2], edges: &[usize], r: f64) -> (usize, usize) {
    let mut topo = Topology::new();
    let solid = bore_body(&mut topo, seam_degrees, walls);
    let runs: Vec<Run> = edges
        .iter()
        .map(|&which| tongue_edge(walls, which))
        .collect();
    let runs = runs.as_slice();
    let label = format!("bore, seam {seam_degrees}°, walls {walls:?}, edges {edges:?}, r={r}");
    assert_exact_fillet(topo, solid, runs, r, &label)
}

#[test]
fn closed_form_checks_out_by_hand() {
    // No wall in the way: the section times the length.
    let plain = Run {
        wall: 1e9,
        axis: (1e9 + BOSS, 0.0),
        ..FRONT
    };
    let section = (1.0 - PI / 4.0) * 4.0;
    assert!((plain.removed_volume(2.0) - section * (BLOCK.0 - BOSS)).abs() < 1e-5);
    // The boss stands back from the corner by BOSS − √(BOSS² − across²).
    assert!(
        (FRONT.top_contact(3.0) - Point3::new(135.0_f64.sqrt(), 3.0, BLOCK.2)).length() < 1e-12
    );
    // The bore's wall stands further out beside the edge, not nearer.
    let low = tongue_edge(UNEVEN, 0);
    assert!(low.wall_past_corner(2.0) > 0.0 && FRONT.wall_past_corner(2.0) > 0.0);
    assert!((low.radial_distance(low.top_contact(2.0)) - BORE).abs() < 1e-12);
}

#[test]
fn edge_into_a_primitive_boss_fillets_exactly_at_each_radius() {
    for r in [0.5, 1.0, 2.0, 3.0] {
        for run in [FRONT, SIDE] {
            let (standing, issues) = boss_fillet(0.0, &[run], r);
            assert!(issues <= standing, "{run:?} r={r}: new validator issues");
        }
    }
}

#[test]
fn both_edges_into_the_boss_fillet_together() {
    for r in [1.0, 3.0] {
        for seam in [0.0, 2.0, 200.0] {
            let (standing, issues) = boss_fillet(seam, &[FRONT, SIDE], r);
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
        for run in [FRONT, SIDE] {
            boss_fillet(seam, &[run], 1.0);
        }
    }
    // Clear of the block the wall keeps whole rims: nothing to note at all.
    for seam in [180.0, 357.0] {
        let (_, issues) = boss_fillet(seam, &[FRONT], 2.0);
        assert_eq!(issues, 0, "seam {seam}°");
    }
}

#[test]
fn seam_inside_the_uncovered_sliver_stays_where_it_is() {
    // The band of radius r uncovers the wall out to asin(r / BOSS) from the
    // edge's own wall: 4.78° at r = 1, 14.48° at r = 3.
    for (seam, run, r) in [
        (2.0, FRONT, 1.0),
        (4.0, FRONT, 3.0),
        (10.0, FRONT, 3.0),
        (88.0, SIDE, 1.0),
        (80.0, SIDE, 3.0),
    ] {
        let (_, issues) = boss_fillet(seam, &[run], r);
        assert_eq!(issues, 0, "seam {seam}° {run:?} r={r}");
    }
    // On the band's own contact.
    let at_contact = (1.0_f64 / BOSS).asin().to_degrees();
    boss_fillet(at_contact, &[FRONT], 1.0);
}

#[test]
fn seam_position_does_not_change_the_solid() {
    let volume = |seam: f64| {
        let mut topo = Topology::new();
        let solid = boss_body(&mut topo, seam);
        let label = format!("seam {seam}°");
        fillet(topo, solid, &[FRONT, SIDE], 2.0, &label).volumes.1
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

/// The steeper the band meets the wall, the faster its end boundary turns
/// near the top contact. Read at the middle of each fitted span only, the
/// fit at r = 6.48 was accepted 1.06e-8 off the band there, past the tenth
/// of the tolerance it is held to.
#[test]
fn end_boundary_holds_its_fit_target_where_it_turns_fastest() {
    for r in [6.48, 8.0, 10.0, 11.0, 11.5] {
        boss_fillet(0.0, &[FRONT], r);
    }
}

/// The ball meets a bore's wall from within: the band runs on to the
/// farther crossing of the bore, and the wall grows over the sliver just as
/// a boss's does.
#[test]
fn edge_into_a_bore_wall_fillets_exactly_at_each_radius() {
    for seam in [45.0, 90.0, 180.0, 270.0] {
        for r in [0.5, 1.0, 2.0] {
            for which in [0, 1] {
                bore_fillet(seam, UNEVEN, &[which], r);
            }
        }
    }
}

#[test]
fn both_tongue_edges_into_the_bore_fillet_together() {
    for seam in [90.0, 180.0] {
        bore_fillet(seam, UNEVEN, &[0, 1], 1.0);
        bore_fillet(seam, UNEVEN, &[0, 1], 2.5);
    }
}

/// The bore's seam stands on the tongue's top, at its middle: beside the
/// sliver at small radii, inside it once the band is wider than half the
/// tongue.
#[test]
fn bore_seam_on_the_tongue_stays_where_it_is() {
    for (which, r) in [(0, 1.0), (1, 2.0), (0, 3.5), (1, 4.5)] {
        bore_fillet(0.0, EVEN, &[which], r);
    }
}
