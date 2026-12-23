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

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, PI, SQRT_2};

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::{BlendEngine, BlendResult, blend_failure_code, fillet_cascade};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::{PointClassification, classify_points};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{edge_census, tessellate, tessellate_solid};
use remus_operations::transform::transform_solid;
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_entity_counts, solid_faces, solid_vertices};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::SolidId;
use remus_topology::validation::validate_shell_closed;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

const MEASURE_DEFLECTION: f64 = 0.002;
/// The deflection the result is meshed at to see that it closes.
const MESH_DEFLECTION: f64 = 0.01;
/// How near a face a point still counts as on it, for the material probes.
const ON_BOUNDARY: f64 = 1e-7;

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

    /// The point `across` the top from the edge and `down` its wall,
    /// `along` the edge past its corner.
    fn at(&self, across: f64, down: f64, along: f64) -> Point3 {
        self.corner + self.across * across - Vec3::new(0.0, 0.0, down) + self.along() * along
    }

    /// Points a fillet of radius `r` leaves in the open, and points it
    /// leaves in material.
    ///
    /// Both sets sit on the section's diagonal: the open ones halfway through
    /// what the ball takes off the corner, the others a fifth of the radius
    /// inside the band. Each is read at the middle of the edge, level with
    /// its corner, and at half and nine tenths of the way on from there to
    /// the wall, where the wall has grown over the sliver. One more point
    /// stands behind the wall, past the open ones.
    fn probes(&self, r: f64) -> (Vec<Point3>, Vec<Point3>) {
        let open = r * (1.0 - (1.0 + SQRT_2) / (2.0 * SQRT_2));
        let kept = r * (1.0 - 0.8 / SQRT_2);
        let middle = -(self.corner - self.far).length() / 2.0;
        let stations = |offset: f64| {
            let reach = self.wall_past_corner(offset);
            [middle, 0.0, 0.5 * reach, 0.9 * reach].map(|along| self.at(offset, offset, along))
        };
        let mut in_material = stations(kept).to_vec();
        in_material.push(self.at(open, open, self.wall_past_corner(open) + 0.05));
        (stations(open).to_vec(), in_material)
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
/// (a body with its seam on the corner has it before any fillet). Returns
/// how many issues it carries.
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

/// The body meshes closed at a fine deflection: every face gives triangles
/// and no triangle edge is left unmatched.
fn assert_meshes_closed(topo: &Topology, solid: SolidId, label: &str) {
    for face in solid_faces(topo, solid).unwrap() {
        let mesh = tessellate(topo, face, MESH_DEFLECTION)
            .unwrap_or_else(|error| panic!("{label}: face {}: {error}", face.index()));
        assert!(
            !mesh.indices.is_empty(),
            "{label}: face {} ({}) meshes to nothing",
            face.index(),
            topo.face(face).unwrap().surface().type_tag()
        );
    }
    let mesh = tessellate_solid(topo, solid, MESH_DEFLECTION).unwrap();
    let census = edge_census(&mesh);
    assert!(
        census.boundary_edges == 0 && census.non_manifold_edges == 0,
        "{label}: the mesh has {} open and {} branching edges",
        census.boundary_edges,
        census.non_manifold_edges
    );
}

/// What each band took off is open, and what it left is material.
fn assert_material(topo: &Topology, solid: SolidId, runs: &[Run], r: f64, label: &str) {
    for run in runs {
        let (open, in_material) = run.probes(r);
        for (points, expected) in [
            (open, PointClassification::Outside),
            (in_material, PointClassification::Inside),
        ] {
            let found = classify_points(topo, solid, &points, MESH_DEFLECTION, ON_BOUNDARY)
                .unwrap_or_else(|error| panic!("{label}: {error}"));
            for (point, class) in points.iter().zip(found) {
                assert_eq!(class, expected, "{label}: {point:?} of {run:?}");
            }
        }
    }
}

/// Whether `p` lies on `surface`, a plane or a cylinder.
fn lies_on(surface: &FaceSurface, p: Point3) -> bool {
    match surface {
        FaceSurface::Plane { normal, d } => {
            let height = normal
                .x()
                .mul_add(p.x(), normal.y().mul_add(p.y(), normal.z() * p.z()));
            (height - d).abs() < 1e-6
        }
        FaceSurface::Cylinder(cylinder) => {
            let from_axis = (p - cylinder.origin()).cross(cylinder.axis()).length();
            (from_axis - cylinder.radius()).abs() < 1e-6
        }
        _ => false,
    }
}

/// The faces of `solid` with `edge` in their boundary.
fn faces_along(topo: &Topology, solid: SolidId, edge: EdgeId) -> BTreeSet<usize> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| face_edges(topo, face).contains(&edge))
        .map(FaceId::index)
        .collect()
}

/// Where the vertices of `face` stand.
fn face_points(topo: &Topology, face: FaceId) -> Vec<Point3> {
    face_edges(topo, face)
        .into_iter()
        .flat_map(|edge| {
            let edge = topo.edge(edge).unwrap();
            [edge.start(), edge.end()]
        })
        .map(|vertex| topo.vertex(vertex).unwrap().point())
        .collect()
}

/// Whether `surface` is the round wall `run` ends on.
fn is_round_wall(surface: &FaceSurface, run: &Run) -> bool {
    matches!(
        surface,
        FaceSurface::Cylinder(cylinder)
            if (cylinder.radius() - run.wall).abs() < 1e-9
                && cylinder.axis().cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-9
                && run.radial_distance(cylinder.origin()) < 1e-6
    )
}

fn face_edges(topo: &Topology, face: FaceId) -> Vec<EdgeId> {
    let face = topo.face(face).unwrap();
    std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .flat_map(|wire| topo.wire(wire).unwrap().edges().to_vec())
        .map(|oe| oe.edge())
        .collect()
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
    /// The body's faces before the fillet, and for each run the two its edge
    /// lay between.
    input_faces: Vec<FaceId>,
    between: Vec<BTreeSet<usize>>,
    /// Volume before, and after.
    volumes: (f64, f64),
    /// Issues the body carried before the fillet.
    standing_issues: usize,
}

fn fillet(mut topo: Topology, solid: SolidId, runs: &[Run], r: f64, label: &str) -> Filleted {
    let standing_issues = validate_solid(&topo, solid).unwrap().issues.len();
    let before = solid_volume(&topo, solid, MEASURE_DEFLECTION).unwrap();
    let ids: Vec<EdgeId> = runs.iter().map(|run| edge_of(&topo, solid, run)).collect();
    let input_faces = solid_faces(&topo, solid).unwrap();
    let between: Vec<BTreeSet<usize>> = ids
        .iter()
        .map(|&edge| faces_along(&topo, solid, edge))
        .collect();
    let result = fillet_cascade(&mut topo, solid, &ids, r)
        .unwrap_or_else(|error| panic!("{label}: {error}"));
    assert_eq!(result.succeeded, ids, "{label}");
    assert!(!result.is_partial && result.failed.is_empty(), "{label}");
    let after = solid_volume(&topo, result.solid, MEASURE_DEFLECTION).unwrap();
    Filleted {
        topo,
        result,
        input_faces,
        between,
        volumes: (before, after),
        standing_issues,
    }
}

/// What a checked fillet left behind.
struct Checked {
    /// Issues the body carried before, and those the result validates with.
    standing: usize,
    issues: usize,
    /// Faces of the result on the round wall.
    walls: usize,
}

/// Everything one fillet is held to.
fn assert_exact_fillet(
    topo: Topology,
    solid: SolidId,
    runs: &[Run],
    r: f64,
    label: &str,
) -> Checked {
    let Filleted {
        topo,
        result,
        input_faces,
        between,
        volumes: (before, after),
        standing_issues,
    } = fillet(topo, solid, runs, r, label);
    assert_eq!(result.engine, BlendEngine::RollingBall, "{label}");
    let issues = assert_valid(&topo, result.solid, label);
    // The walls stay the faces they were, so the fillet adds no note of its
    // own: a body with clean rims keeps them.
    assert!(
        issues <= standing_issues,
        "{label}: {issues} validator issues, {standing_issues} before"
    );
    assert_exact_faces(&topo, result.solid, label);
    assert_meshes_closed(&topo, result.solid, label);
    assert_material(&topo, result.solid, runs, r, label);
    for run in runs {
        assert_band_ends_on_the_wall(&topo, result.solid, run, r, label);
    }
    let removed: f64 = runs.iter().map(|run| run.removed_volume(r)).sum();
    assert!(
        (before - after - removed).abs() < 2e-3,
        "{label}: removed {} of {removed}",
        before - after
    );
    assert_lineage(&topo, &result, runs, r, &input_faces, &between, label);
    let walls = solid_faces(&topo, result.solid)
        .unwrap()
        .into_iter()
        .filter(|&face| is_round_wall(topo.face(face).unwrap().surface(), &runs[0]))
        .count();
    Checked {
        standing: standing_issues,
        issues,
        walls,
    }
}

/// Each band is a new face owed to the two faces its own edge lay between;
/// every face of the body before is carried by a face of the result on the
/// same surface, the wall that grew among them; and the result has no face
/// beyond those.
///
/// Two faces of the one round wall lie on the same surface, so each is
/// also held to its own rim: every vertex it had that the result still has
/// stands on the face that carries it. The wall beside the block keeps its
/// foot and the wall above keeps its top, which the other never had.
fn assert_lineage(
    topo: &Topology,
    result: &BlendResult,
    runs: &[Run],
    r: f64,
    input_faces: &[FaceId],
    between: &[BTreeSet<usize>],
    label: &str,
) {
    let origins = result
        .face_origins
        .as_ref()
        .expect("the rebuild reports lineage");
    let result_faces: BTreeSet<usize> = solid_faces(topo, result.solid)
        .unwrap()
        .into_iter()
        .map(FaceId::index)
        .collect();
    assert!(origins.created_unattributed.is_empty(), "{label}");
    assert!(origins.deleted.is_empty(), "{label}: {:?}", origins.deleted);

    assert_eq!(origins.created.len(), runs.len(), "{label}");
    let mut accounted = BTreeSet::new();
    let mut end_edges = Vec::new();
    for (run, expected) in runs.iter().zip(between) {
        let face = band(topo, result.solid, run, r, label);
        let sources: Vec<BTreeSet<usize>> = origins
            .created
            .iter()
            .filter(|(created, _)| *created == face)
            .map(|(_, sources)| sources.iter().map(|source| source.index()).collect())
            .collect();
        assert_eq!(
            sources.as_slice(),
            std::slice::from_ref(expected),
            "{label}: the band of {run:?}"
        );
        assert_eq!(expected.len(), 2, "{label}: faces along {run:?}");
        accounted.insert(face.index());
        end_edges.extend(
            face_edges(topo, face).into_iter().filter(|&edge| {
                matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::NurbsCurve(_))
            }),
        );
    }

    let carried: BTreeSet<usize> = origins
        .survived
        .iter()
        .map(|(from, _)| from.index())
        .collect();
    let expected: BTreeSet<usize> = input_faces.iter().map(|face| face.index()).collect();
    assert_eq!(carried, expected, "{label}: faces carried over");
    assert_eq!(
        origins.survived.len(),
        input_faces.len(),
        "{label}: a face is carried twice"
    );
    let result_points: Vec<Point3> = solid_vertices(topo, result.solid)
        .unwrap()
        .into_iter()
        .map(|vertex| topo.vertex(vertex).unwrap().point())
        .collect();
    let among = |points: &[Point3], p: Point3| points.iter().any(|q| (*q - p).length() < 1e-6);
    let mut grown = BTreeSet::new();
    for &(from, to) in &origins.survived {
        assert!(
            result_faces.contains(&to.index()),
            "{label}: face {} is carried by {}, which is not in the result",
            from.index(),
            to.index()
        );
        let surface = topo.face(from).unwrap().surface();
        let stays = face_edges(topo, to).into_iter().all(|edge| {
            let edge = topo.edge(edge).unwrap();
            [edge.start(), edge.end()]
                .into_iter()
                .all(|vertex| lies_on(surface, topo.vertex(vertex).unwrap().point()))
        });
        assert!(
            stays && surface.type_tag() == topo.face(to).unwrap().surface().type_tag(),
            "{label}: face {} is carried by {}, which lies elsewhere",
            from.index(),
            to.index()
        );
        accounted.insert(to.index());
        let is_wall = is_round_wall(surface, &runs[0]);
        if is_wall {
            let carried = face_points(topo, to);
            let kept: Vec<Point3> = face_points(topo, from)
                .into_iter()
                .filter(|&p| among(&result_points, p))
                .collect();
            assert!(
                !kept.is_empty(),
                "{label}: wall {} kept no vertex",
                from.index()
            );
            for p in kept {
                assert!(
                    among(&carried, p),
                    "{label}: wall {} is carried by {}, which does not reach its vertex {p:?}",
                    from.index(),
                    to.index()
                );
            }
        }
        // The wall: it carries the round wall it was, and now ends on the
        // band's end boundary.
        if face_edges(topo, to)
            .iter()
            .any(|edge| end_edges.contains(edge))
        {
            assert!(
                is_wall,
                "{label}: face {} took the end boundary",
                from.index()
            );
            grown.insert(to.index());
        }
    }
    assert_eq!(accounted, result_faces, "{label}: faces of the result");
    // Every end boundary lies between its band and a wall.
    for edge in end_edges {
        let holders = faces_along(topo, result.solid, edge);
        assert!(
            holders.len() == 2 && holders.iter().any(|face| grown.contains(face)),
            "{label}: an end boundary lies between {holders:?}"
        );
    }
}

fn boss_fillet(seam_degrees: f64, runs: &[Run], r: f64) -> Checked {
    let mut topo = Topology::new();
    let solid = boss_body(&mut topo, seam_degrees);
    let label = format!("boss, seam {seam_degrees}°, {} edge(s), r={r}", runs.len());
    assert_exact_fillet(topo, solid, runs, r, &label)
}

fn bore_fillet(seam_degrees: f64, walls: [f64; 2], edges: &[usize], r: f64) -> Checked {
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
            let done = boss_fillet(0.0, &[run], r);
            assert!(
                done.issues <= done.standing,
                "{run:?} r={r}: new validator issues"
            );
        }
    }
}

#[test]
fn both_edges_into_the_boss_fillet_together() {
    for r in [1.0, 3.0] {
        for seam in [0.0, 2.0, 200.0] {
            let done = boss_fillet(seam, &[FRONT, SIDE], r);
            assert!(
                done.issues <= done.standing,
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
        let done = boss_fillet(seam, &[FRONT], 2.0);
        assert_eq!(done.issues, 0, "seam {seam}°");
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
        let done = boss_fillet(seam, &[run], r);
        assert_eq!(done.issues, 0, "seam {seam}° {run:?} r={r}");
        // The wall beside the block has grown under the seam's foot: one
        // face with the wall above it would have a seam that stops short
        // inside it. The rebuild merges no wall it restated, so the two
        // stay two.
        assert_eq!(done.walls, 2, "seam {seam}° {run:?} r={r}");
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
///
/// Either way the wall under the tongue's top and the wall above stay the
/// two faces the body had: the rebuild keeps the walls it restated out of
/// its face merge. Inside the sliver the lower wall has grown under the
/// seam's foot, and merged there the seam would stop short inside the face
/// (it meshed to nothing and read its removed sliver as material).
#[test]
fn bore_seam_on_the_tongue_stays_where_it_is() {
    for (which, r) in [(0, 1.0), (1, 2.0), (0, 3.5), (1, 4.5)] {
        let done = bore_fillet(0.0, EVEN, &[which], r);
        assert_eq!(done.walls, 2, "edge {which} r={r}");
    }
}

/// The boss's foot already rounded, at a smaller radius than the edge's:
/// the band cannot reach the wall past the foot's round, so the rebuild
/// refuses with the typed cliff and leaves the body as it was.
///
/// The band-fit guard holds that cliff until the runout verdict. A later
/// check of the rebuild (here the foot round's curvature against the band's
/// radius) used to fail first, the cascade went on to the walking builder,
/// and the edge was refused with an untyped tangent-seam failure instead
/// (seeds 443 and 726 of the edit qualifier's block-boss family).
#[test]
fn edge_into_a_rounded_boss_foot_refuses_with_the_cliff() {
    let mut topo = Topology::new();
    let body = boss_body(&mut topo, 0.0);
    let faces = solid_faces(&topo, body).unwrap();
    let wall_faces: Vec<FaceId> = faces
        .iter()
        .copied()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
        .collect();
    let top_faces: Vec<FaceId> = faces
        .iter()
        .copied()
        .filter(|&face| {
            matches!(
                topo.face(face).unwrap().surface(),
                FaceSurface::Plane { .. }
            ) && face_points(&topo, face)
                .iter()
                .all(|p| (p.z() - BLOCK.2).abs() < 1e-9)
        })
        .collect();
    let foot: Vec<EdgeId> = solid_edges(&topo, body)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let on = |set: &[FaceId]| set.iter().any(|&f| face_edges(&topo, f).contains(&edge));
            on(&wall_faces) && on(&top_faces)
        })
        .collect();
    assert!(!foot.is_empty(), "the boss's foot on the block's top");
    let body = fillet_cascade(&mut topo, body, &foot, 0.5)
        .expect("the foot rounds")
        .solid;

    // The front edge now ends on the foot's round, a little short of the
    // wall.
    let front = solid_edges(&topo, body)
        .unwrap()
        .into_iter()
        .find(|&edge| {
            let edge = topo.edge(edge).unwrap();
            let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
            ends.iter().any(|p| (*p - FRONT.far).length() < 1e-6)
                && ends
                    .iter()
                    .all(|p| p.y().abs() < 1e-9 && (p.z() - BLOCK.2).abs() < 1e-9)
        })
        .expect("the block's front top edge");
    let counts = solid_entity_counts(&topo, body).unwrap();
    let volume = solid_volume(&topo, body, MEASURE_DEFLECTION).unwrap();
    let Err(error) = fillet_cascade(&mut topo, body, &[front], 1.5) else {
        panic!("a band wider than the foot's round cannot end against the wall");
    };
    assert_eq!(blend_failure_code(&error), "cliff-encountered", "{error}");
    assert_eq!(solid_entity_counts(&topo, body).unwrap(), counts);
    assert!((solid_volume(&topo, body, MEASURE_DEFLECTION).unwrap() - volume).abs() < 1e-9);
}

/// Put `pieces` in place of `face` in the solid's shell.
fn replace_face(topo: &mut Topology, solid: SolidId, face: FaceId, pieces: &[FaceId]) {
    let shell = topo.solid(solid).unwrap().outer_shell();
    let faces: Vec<FaceId> = topo
        .shell(shell)
        .unwrap()
        .faces()
        .iter()
        .flat_map(|&held| {
            if held == face {
                pieces.to_vec()
            } else {
                vec![held]
            }
        })
        .collect();
    *topo.shell_mut(shell).unwrap() = Shell::new(faces).unwrap();
}

/// A face on `face`'s surface, facing as it does, bounded by `edges`.
fn face_like(topo: &mut Topology, face: FaceId, edges: Vec<OrientedEdge>) -> FaceId {
    let (surface, reversed) = {
        let face = topo.face(face).unwrap();
        (face.surface().clone(), face.is_reversed())
    };
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    topo.add_face(if reversed {
        Face::new_reversed(wire, vec![], surface)
    } else {
        Face::new(wire, vec![], surface)
    })
}

/// Where an oriented edge starts and ends.
fn oriented_ends(topo: &Topology, oe: OrientedEdge) -> (VertexId, VertexId) {
    let edge = topo.edge(oe.edge()).unwrap();
    if oe.is_forward() {
        (edge.start(), edge.end())
    } else {
        (edge.end(), edge.start())
    }
}

/// Split the straight edge `edge` at height `z`: every face of the solid
/// that runs it is restated with the two pieces in its place. None of the
/// bodies here has such a face with a hole.
fn split_ruling(topo: &mut Topology, solid: SolidId, edge: EdgeId, z: f64) {
    let (start, end) = {
        let edge = topo.edge(edge).unwrap();
        (edge.start(), edge.end())
    };
    let (from, to) = (
        topo.vertex(start).unwrap().point(),
        topo.vertex(end).unwrap().point(),
    );
    let middle = from + (to - from) * ((z - from.z()) / (to.z() - from.z()));
    let middle = topo.add_vertex(Vertex::new(middle, 1e-7));
    let first = topo.add_edge(Edge::new(start, middle, EdgeCurve::Line));
    let second = topo.add_edge(Edge::new(middle, end, EdgeCurve::Line));
    for face in solid_faces(topo, solid).unwrap() {
        let (edges, holes) = {
            let face = topo.face(face).unwrap();
            (
                topo.wire(face.outer_wire()).unwrap().edges().to_vec(),
                face.inner_wires().len(),
            )
        };
        if !edges.iter().any(|oe| oe.edge() == edge) {
            continue;
        }
        assert_eq!(holes, 0);
        let edges: Vec<OrientedEdge> = edges
            .into_iter()
            .flat_map(|oe| {
                if oe.edge() != edge {
                    vec![oe]
                } else if oe.is_forward() {
                    vec![
                        OrientedEdge::new(first, true),
                        OrientedEdge::new(second, true),
                    ]
                } else {
                    vec![
                        OrientedEdge::new(second, false),
                        OrientedEdge::new(first, false),
                    ]
                }
            })
            .collect();
        let restated = face_like(topo, face, edges);
        replace_face(topo, solid, face, &[restated]);
    }
}

/// Split every face of the boss's wall that spans height `z` into the band
/// below it and the band above, along the wall's circle there.
fn split_boss_wall(topo: &mut Topology, solid: SolidId, z: f64) {
    let height = |topo: &Topology, vertex: VertexId| topo.vertex(vertex).unwrap().point().z();
    let spanning = |topo: &Topology| {
        solid_faces(topo, solid).unwrap().into_iter().find(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)) && {
                let heights: Vec<f64> = face_points(topo, face).iter().map(|p| p.z()).collect();
                heights.iter().any(|&h| h < z - 1e-6) && heights.iter().any(|&h| h > z + 1e-6)
            }
        })
    };
    while let Some(wall) = spanning(topo) {
        // The rulings that cross the height: two, or the one seam.
        let crossing: BTreeSet<EdgeId> = face_edges(topo, wall)
            .into_iter()
            .filter(|&edge| {
                let edge = topo.edge(edge).unwrap();
                let (a, b) = (height(topo, edge.start()), height(topo, edge.end()));
                matches!(edge.curve(), EdgeCurve::Line) && (a - z) * (b - z) < 0.0
            })
            .collect();
        for edge in crossing {
            split_ruling(topo, solid, edge, z);
        }
        // The wall as its rulings' split restated it.
        let wall = spanning(topo).unwrap();
        // The loop from its first step below the height that follows one
        // above it: the lower run, then the upper.
        let mut edges = topo
            .wire(topo.face(wall).unwrap().outer_wire())
            .unwrap()
            .edges()
            .to_vec();
        let below = |topo: &Topology, oe: OrientedEdge| {
            let (a, b) = oriented_ends(topo, oe);
            height(topo, a).max(height(topo, b)) < z + 1e-6
        };
        let first = (0..edges.len())
            .find(|&at| {
                below(topo, edges[at]) && !below(topo, edges[(at + edges.len() - 1) % edges.len()])
            })
            .unwrap();
        edges.rotate_left(first);
        let upper = edges.iter().position(|&oe| !below(topo, oe)).unwrap();
        let (low, high) = edges.split_at(upper);
        let (from, to) = (
            oriented_ends(topo, low[0]).0,
            oriented_ends(topo, high[0]).0,
        );
        // Which way round the lower run takes the wall's rim.
        let turns_left = low
            .iter()
            .find_map(|&oe| {
                let edge = topo.edge(oe.edge()).unwrap();
                let EdgeCurve::Circle(circle) = edge.curve() else {
                    return None;
                };
                let (t0, t1) = edge.trim().unwrap();
                let (p, q) = (circle.evaluate(t0), circle.evaluate(0.5 * (t0 + t1)));
                Some((p.x() * q.y() - p.y() * q.x() > 0.0) == oe.is_forward())
            })
            .unwrap();
        // The wall's circle at the height, run the way the lower rim is.
        let (start, end) = if turns_left { (from, to) } else { (to, from) };
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, z), Vec3::new(0.0, 0.0, 1.0), BOSS).unwrap();
        let t0 = circle.project(topo.vertex(start).unwrap().point());
        let mut t1 = circle.project(topo.vertex(end).unwrap().point());
        if t1 < t0 + 1e-9 {
            t1 += 2.0 * PI;
        }
        let mut cut = Edge::new(start, end, EdgeCurve::Circle(circle));
        cut.set_trim(Some((t0, t1)));
        let cut = topo.add_edge(cut);
        let mut low = low.to_vec();
        let mut high = high.to_vec();
        low.push(OrientedEdge::new(cut, !turns_left));
        high.push(OrientedEdge::new(cut, turns_left));
        let pieces = [face_like(topo, wall, low), face_like(topo, wall, high)];
        replace_face(topo, solid, wall, &pieces);
    }
}

/// Whether `face` is the block's far end.
fn is_far_end(topo: &Topology, face: FaceId) -> bool {
    face_points(topo, face)
        .iter()
        .all(|p| (p.x() - BLOCK.0).abs() < 1e-9)
}

/// Divide the block's far end, a rectangle, into two triangles.
fn split_far_end(topo: &mut Topology, solid: SolidId) {
    let far = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| is_far_end(topo, face))
        .unwrap();
    let edges = topo
        .wire(topo.face(far).unwrap().outer_wire())
        .unwrap()
        .edges()
        .to_vec();
    assert_eq!(edges.len(), 4);
    let (corner, opposite) = (
        oriented_ends(topo, edges[0]).0,
        oriented_ends(topo, edges[2]).0,
    );
    let diagonal = topo.add_edge(Edge::new(opposite, corner, EdgeCurve::Line));
    let pieces = [
        face_like(
            topo,
            far,
            vec![edges[0], edges[1], OrientedEdge::new(diagonal, true)],
        ),
        face_like(
            topo,
            far,
            vec![edges[2], edges[3], OrientedEdge::new(diagonal, false)],
        ),
    ];
    replace_face(topo, solid, far, &pieces);
}

/// The rebuild merges the faces it may have split, and leaves the walls it
/// restated out of that merge. Leaving them out must not cost any other
/// merge: with the wall cut into bands above and below the two restated
/// ones, what was left of the wall's group no longer hung together, and
/// merged as one face it failed validation and took every other merge of
/// the pass back with it, the far end's two triangles among them. The
/// wall's whole group now stays as it stands, bands included.
#[test]
fn restated_walls_do_not_hold_up_other_merges() {
    // The seam is inside the sliver, so the wall beside the block and the
    // band above it are both restated. One cut on each side leaves a lone
    // band below and a lone band above; two leave a pair on each side.
    for cuts in [&[12.0, 32.0][..], &[6.0, 12.0, 32.0, 36.0]] {
        let mut topo = Topology::new();
        let solid = boss_body(&mut topo, 2.0);
        for &z in cuts {
            split_boss_wall(&mut topo, solid, z);
        }
        split_far_end(&mut topo, solid);
        assert_eq!(
            validate_solid(&topo, solid).unwrap().issues.len(),
            0,
            "cuts {cuts:?}: the cut body"
        );
        let label = format!("boss, seam 2°, wall cut at {cuts:?}, r=1");
        let Filleted {
            topo,
            result,
            input_faces,
            between,
            volumes: (before, after),
            ..
        } = fillet(topo, solid, &[FRONT], 1.0, &label);
        assert_eq!(result.engine, BlendEngine::RollingBall, "{label}");
        assert_eq!(assert_valid(&topo, result.solid, &label), 0, "{label}");
        assert_exact_faces(&topo, result.solid, &label);
        assert_meshes_closed(&topo, result.solid, &label);
        assert_material(&topo, result.solid, &[FRONT], 1.0, &label);
        assert!(
            (before - after - FRONT.removed_volume(1.0)).abs() < 2e-3,
            "{label}: removed {}",
            before - after
        );
        assert_lineage(
            &topo,
            &result,
            &[FRONT],
            1.0,
            &input_faces,
            &between,
            &label,
        );
        let faces = solid_faces(&topo, result.solid).unwrap();
        let far_ends = faces
            .iter()
            .filter(|&&face| is_far_end(&topo, face))
            .count();
        assert_eq!(far_ends, 1, "{label}: the far end's triangles");
        // The two restated walls and every band the body had beside them.
        let walls = faces
            .iter()
            .filter(|&&face| is_round_wall(topo.face(face).unwrap().surface(), &FRONT))
            .count();
        assert_eq!(walls, cuts.len() + 2, "{label}: wall faces");
    }
}
