//! Resizing the walls of an equal-diameter pipe tee whose walls a STEP import
//! splits into patches.
//!
//! The tee is a run of outer diameter 30 and bore 24 along x from -50 to 50
//! and a branch of the same diameters along z from 0 to 50 standing on it:
//! the run and branch cylinders unioned, less their bores. A STEP structure
//! import (`read_step_structure`) gives each wall five cylindrical patches,
//! four on the run's carrier (two quarter strips below the run's axis plane,
//! the upper half either side of the branch) and one on the branch's. At
//! 7968ac36 every resize of every patch was refused: each outer patch to
//! diameters 28, 31, 40 and 50 and each bore patch to 10, 20, 23, 25 and 26,
//! 45 cases, with `wall_support_surface`, `wall_boundary_curve` or
//! `partial_reversed_wall`.
//!
//! Two fixtures carry the tee: `data/pipe-tee.step`, exported by Remus, and
//! `data/pipe-tee-independent.step`, written from closed form by
//! `scripts/generate-pipe-tee-step.py` with no part of Remus involved (its own
//! edge directions, carrier frames and loop order, the same patch layout).
//!
//! The acceptance target: resizing any patch resizes the wall of the pipe it
//! belongs to, so the result is the tee rebuilt with that one radius changed.
//! It is checked against an independent oracle of that tee: its volume (by
//! cross-sections in closed form, one quadrature along the branch's axis, held
//! to the Steinmetz closed form at equal radii) and the material at probe
//! points clear of every primitive's boundary. A result must also be valid,
//! watertight with the source's Euler characteristic, carry exact cylinders
//! of the requested radius on the resized wall and no other new radius, keep
//! the opposite wall (the bore for an outer resize, the outer wall for a bore
//! resize) as it was, keep the air passage through the run and up the branch
//! connected, and leave the source untouched.
//!
//! What runs in CI holds every case to "correct or refuse": a result passes
//! the whole bar, a refusal leaves the source unchanged and does not call a
//! valid diameter invalid input. Requests that make a wall vanish or invert
//! must refuse; near-degenerate requests (walls a hair thick, radii a hair
//! off the equal-radius seam) may refuse but never return a wrong body. The
//! ignored `*_resize_exactly` tests are the ready repros that require all 45
//! cases to succeed on each fixture.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stderr
)]

use std::f64::consts::PI;

use remus_io::arena_io::serialize_solid;
use remus_io::step::read_step_structure;
use remus_math::vec::{Point3, Vec3};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::{face_area, solid_volume};
use remus_operations::push_pull::resize_cylindrical_face;
use remus_operations::tessellate::{tessellate_solid, welded_mesh_quality};
use remus_operations::validate::validate_solid;
use remus_operations::{OffsetError, OperationsError, RefusalKind};
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// Half the run's length: the run spans `-RUN_HALF..RUN_HALF` along x.
const RUN_HALF: f64 = 50.0;
/// The branch's height: it spans `0..BRANCH_TOP` along z.
const BRANCH_TOP: f64 = 50.0;
/// Outer and bore radii of both pipes in the fixtures.
const OUTER: f64 = 15.0;
const BORE: f64 = 12.0;

/// The diameters every outer patch and every bore patch is resized to.
const OUTER_DIAMETERS: [f64; 4] = [28.0, 31.0, 40.0, 50.0];
const BORE_DIAMETERS: [f64; 5] = [10.0, 20.0, 23.0, 25.0, 26.0];

/// The source must measure within this of the oracle, and so must a result.
const VOLUME_RELATIVE: f64 = 1e-6;
/// Probe points lie at least this far from every primitive's boundary.
const PROBE_MARGIN: f64 = 0.25;

// ---------------------------------------------------------------------------
// The independent oracle.

/// The tee as constructive geometry: `(run ∪ branch) − (run bore ∪ branch
/// bore)`, the run `|x| ≤ RUN_HALF` about the x axis, the branch
/// `0 ≤ z ≤ BRANCH_TOP` about the z axis.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Tee {
    run_outer: f64,
    run_bore: f64,
    branch_outer: f64,
    branch_bore: f64,
}

impl Tee {
    const SOURCE: Self = Self {
        run_outer: OUTER,
        run_bore: BORE,
        branch_outer: OUTER,
        branch_bore: BORE,
    };

    /// The tee with `patch`'s wall at `radius`.
    fn resized(self, patch: Patch, radius: f64) -> Self {
        let mut tee = self;
        let slot = match (patch.pipe(), patch.wall) {
            (Pipe::Run, Wall::Outer) => &mut tee.run_outer,
            (Pipe::Run, Wall::Bore) => &mut tee.run_bore,
            (Pipe::Branch, Wall::Outer) => &mut tee.branch_outer,
            (Pipe::Branch, Wall::Bore) => &mut tee.branch_bore,
        };
        *slot = radius;
        tee
    }

    fn volume(self) -> f64 {
        union_volume(self.run_outer, self.branch_outer)
            - union_volume(self.run_bore, self.branch_bore)
    }

    /// Material at `p`, and a lower bound on its distance to the boundary
    /// (the least distance to any primitive's boundary).
    fn material(self, p: Point3) -> (bool, f64) {
        let (x, y, z) = (p.x(), p.y(), p.z());
        let run_r = y.hypot(z);
        let branch_r = x.hypot(y);
        let in_run = |r: f64| x.abs() <= RUN_HALF && run_r <= r;
        let in_branch = |r: f64| (0.0..=BRANCH_TOP).contains(&z) && branch_r <= r;
        let inside = (in_run(self.run_outer) || in_branch(self.branch_outer))
            && !(in_run(self.run_bore) || in_branch(self.branch_bore));
        let margin = [
            (run_r - self.run_outer).abs(),
            (run_r - self.run_bore).abs(),
            (x.abs() - RUN_HALF).abs(),
            (branch_r - self.branch_outer).abs(),
            (branch_r - self.branch_bore).abs(),
            z.abs(),
            (z - BRANCH_TOP).abs(),
        ]
        .into_iter()
        .fold(f64::INFINITY, f64::min);
        (inside, margin)
    }
}

/// Volume of a run of radius `r` unioned with a branch of radius `big_r`.
///
/// Across z, the run's section is the strip `|y| ≤ √(r² − z²)` over
/// `|x| ≤ RUN_HALF` and the branch's (for `0 ≤ z ≤ BRANCH_TOP`) the disc of
/// radius `big_r`, which the strip's length always spans. So the union is
/// the run plus the branch less the strip–disc overlap, whose area is closed
/// form; only that overlap is integrated, along z.
fn union_volume(r: f64, big_r: f64) -> f64 {
    2.0 * RUN_HALF * PI * r * r + BRANCH_TOP * PI * big_r * big_r - strip_disc_overlap(r, big_r)
}

/// `∫₀^r A(√(r² − z²), R) dz`, `A(a, R)` the area of the disc of radius `R`
/// within `|y| ≤ a`.
///
/// With `z = r sin θ` the integrand is smooth but at `a = R`, where the
/// interval is split. Composite Simpson on each piece.
fn strip_disc_overlap(r: f64, big_r: f64) -> f64 {
    let area = |a: f64| {
        if a >= big_r {
            PI * big_r * big_r
        } else {
            2.0 * (a * (big_r * big_r - a * a).sqrt() + big_r * big_r * (a / big_r).asin())
        }
    };
    let integrand = |theta: f64| area(r * theta.cos()) * r * theta.cos();
    let simpson = |from: f64, to: f64| {
        const PANELS: usize = 1 << 14;
        #[allow(clippy::cast_precision_loss)]
        let h = (to - from) / PANELS as f64;
        let mut sum = integrand(from) + integrand(to);
        for i in 1..PANELS {
            #[allow(clippy::cast_precision_loss)]
            let t = (i as f64).mul_add(h, from);
            sum += if i % 2 == 1 { 4.0 } else { 2.0 } * integrand(t);
        }
        sum * h / 3.0
    };
    if r > big_r {
        let kink = (big_r / r).acos();
        simpson(0.0, kink) + simpson(kink, PI / 2.0)
    } else {
        simpson(0.0, PI / 2.0)
    }
}

/// Probe points around both pipes and the junction, kept where they lie
/// clear of every primitive's boundary of `tee`.
fn probes(tee: Tee) -> Vec<(Point3, bool)> {
    let mut points = Vec::new();
    let radii =
        |inner: f64, outer: f64| [inner - 0.5, 0.5 * (inner + outer), outer + 0.5, 0.5 * inner];
    for x in [-45.0, -32.0, -21.0, -9.0, 0.0, 9.0, 21.0, 32.0, 45.0] {
        for k in 0..12 {
            let theta = f64::from(k).mul_add(PI / 6.0, 0.1);
            for rho in radii(tee.run_bore, tee.run_outer) {
                points.push(Point3::new(x, rho * theta.cos(), rho * theta.sin()));
            }
        }
    }
    for z in [6.0, 14.0, 22.0, 35.0, 48.0] {
        for k in 0..12 {
            let theta = f64::from(k).mul_add(PI / 6.0, 0.2);
            for rho in radii(tee.branch_bore, tee.branch_outer) {
                points.push(Point3::new(rho * theta.cos(), rho * theta.sin(), z));
            }
        }
    }
    points
        .into_iter()
        .filter_map(|p| {
            let (inside, margin) = tee.material(p);
            (margin >= PROBE_MARGIN).then_some((p, inside))
        })
        .collect()
}

#[test]
fn oracle_matches_closed_forms() {
    // Equal radii: the overlap is half a Steinmetz solid, 8R³/3.
    for radius in [OUTER, BORE, 5.0, 25.0] {
        let overlap = strip_disc_overlap(radius, radius);
        let exact = 8.0 * radius.powi(3) / 3.0;
        assert!(
            (overlap - exact).abs() < 1e-9 * exact,
            "R{radius}: {overlap} vs {exact}"
        );
    }
    // A thin branch inside a fat run: the disc lies in the strip until
    // `z = √(r² − R²)`, so the overlap is at least `π R² √(r² − R²)` and at
    // most `π R² r`.
    let (r, big_r) = (20.0_f64, 1.0_f64);
    let overlap = strip_disc_overlap(r, big_r);
    let low = PI * big_r * big_r * (r * r - big_r * big_r).sqrt();
    assert!(overlap > low && overlap < PI * big_r * big_r * r);
    // The overlap grows with either radius.
    assert!(strip_disc_overlap(14.0, 15.0) < strip_disc_overlap(15.0, 15.0));
    assert!(strip_disc_overlap(15.0, 14.0) < strip_disc_overlap(15.0, 15.0));
    // The source tee in closed form.
    let source = (2.0 * RUN_HALF + BRANCH_TOP) * PI * (OUTER * OUTER - BORE * BORE)
        - 8.0 * (OUTER.powi(3) - BORE.powi(3)) / 3.0;
    assert!((Tee::SOURCE.volume() - source).abs() < 1e-9 * source);
}

// ---------------------------------------------------------------------------
// Fixtures and patches.

#[derive(Clone, Copy, Debug)]
enum Fixture {
    /// `data/pipe-tee.step`, exported by Remus.
    RemusExport,
    /// `data/pipe-tee-independent.step`, from `scripts/generate-pipe-tee-step.py`.
    Independent,
}

const FIXTURES: [Fixture; 2] = [Fixture::RemusExport, Fixture::Independent];

impl Fixture {
    const fn text(self) -> &'static str {
        match self {
            Self::RemusExport => include_str!("data/pipe-tee.step"),
            Self::Independent => include_str!("data/pipe-tee-independent.step"),
        }
    }
}

fn load(fixture: Fixture) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let read = read_step_structure(fixture.text(), &mut topo).unwrap();
    assert_eq!(read.solids.len(), 1, "{fixture:?}");
    (topo, read.solids[0])
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Wall {
    Outer,
    Bore,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Pipe {
    Run,
    Branch,
}

/// Where a patch lies on its wall.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Place {
    /// The run's quarter strip below its axis plane with `y < 0`.
    RunLowerYNeg,
    /// The run's quarter strip below its axis plane with `y > 0`.
    RunLowerYPos,
    /// The run's upper half on the `x < 0` side of the branch.
    RunUpperXNeg,
    /// The run's upper half on the `x > 0` side of the branch.
    RunUpperXPos,
    /// The branch's wall.
    Branch,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Patch {
    face: FaceId,
    wall: Wall,
    place: Place,
}

impl Patch {
    fn pipe(self) -> Pipe {
        if self.place == Place::Branch {
            Pipe::Branch
        } else {
            Pipe::Run
        }
    }
}

/// The cylindrical faces of `solid`, each with its pipe, wall and place.
fn patches(topo: &Topology, solid: SolidId) -> Vec<Patch> {
    let mut found = Vec::new();
    for face in solid_faces(topo, solid).unwrap() {
        let FaceSurface::Cylinder(cylinder) = topo.face(face).unwrap().surface() else {
            continue;
        };
        let wall = if (cylinder.radius() - OUTER).abs() < 1e-9 {
            Wall::Outer
        } else {
            assert!((cylinder.radius() - BORE).abs() < 1e-9);
            Wall::Bore
        };
        let vertices = wire_points(topo, face);
        #[allow(clippy::cast_precision_loss)]
        let n = vertices.len() as f64;
        let mean = vertices.iter().fold(Vec3::new(0.0, 0.0, 0.0), |sum, p| {
            sum + (*p - Point3::new(0.0, 0.0, 0.0))
        }) * (1.0 / n);
        let place = if cylinder.axis().cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-9 {
            Place::Branch
        } else {
            assert!(cylinder.axis().cross(Vec3::new(1.0, 0.0, 0.0)).length() < 1e-9);
            match (mean.z() < 0.0, mean.y() < 0.0, mean.x() < 0.0) {
                (true, true, _) => Place::RunLowerYNeg,
                (true, false, _) => Place::RunLowerYPos,
                (false, _, true) => Place::RunUpperXNeg,
                (false, _, false) => Place::RunUpperXPos,
            }
        };
        found.push(Patch { face, wall, place });
    }
    found.sort_by_key(|patch| (patch.wall == Wall::Bore, patch.place));
    found
}

fn wire_points(topo: &Topology, face: FaceId) -> Vec<Point3> {
    topo.wire(topo.face(face).unwrap().outer_wire())
        .unwrap()
        .edges()
        .iter()
        .map(|oriented| {
            let edge = topo.edge(oriented.edge()).unwrap();
            topo.vertex(edge.start()).unwrap().point()
        })
        .collect()
}

/// The patch layout the 7968ac36 import produced: per wall, four run patches
/// and one branch patch, one in each place.
fn assert_layout(patches: &[Patch], label: &str) {
    let places = [
        Place::RunLowerYNeg,
        Place::RunLowerYPos,
        Place::RunUpperXNeg,
        Place::RunUpperXPos,
        Place::Branch,
    ];
    for wall in [Wall::Outer, Wall::Bore] {
        let found: Vec<Place> = patches
            .iter()
            .filter(|patch| patch.wall == wall)
            .map(|patch| patch.place)
            .collect();
        assert_eq!(found, places, "{label}: {wall:?} patches");
    }
}

// ---------------------------------------------------------------------------
// The success bar.

/// Cylindrical faces of `solid` as (pipe, radius, area), with the carriers'
/// axes checked to be the run's or the branch's.
fn cylinders(topo: &Topology, solid: SolidId) -> Vec<(Pipe, f64, f64)> {
    let mut found = Vec::new();
    for face in solid_faces(topo, solid).unwrap() {
        match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { .. } => {}
            FaceSurface::Cylinder(cylinder) => {
                let axis = cylinder.axis();
                let origin = cylinder.origin() - Point3::new(0.0, 0.0, 0.0);
                let pipe = if axis.cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-9 {
                    assert!(
                        origin.x().abs() < 1e-9 && origin.y().abs() < 1e-9,
                        "branch axis"
                    );
                    Pipe::Branch
                } else {
                    assert!(
                        axis.cross(Vec3::new(1.0, 0.0, 0.0)).length() < 1e-9,
                        "cylinder off both axes: {axis:?}"
                    );
                    assert!(
                        origin.y().abs() < 1e-9 && origin.z().abs() < 1e-9,
                        "run axis"
                    );
                    Pipe::Run
                };
                let area = face_area(topo, face, 0.005).unwrap();
                found.push((pipe, cylinder.radius(), area));
            }
            other => panic!("not an exact plane or cylinder: {}", other.type_tag()),
        }
    }
    found
}

/// Total area of the cylinders of `pipe` at `radius`.
fn wall_area(cylinders: &[(Pipe, f64, f64)], pipe: Pipe, radius: f64) -> f64 {
    cylinders
        .iter()
        .filter(|(p, r, _)| *p == pipe && (r - radius).abs() < 1e-9)
        .map(|(_, _, area)| area)
        .sum()
}

/// Everything a successful resize to `expected` must satisfy.
fn assert_success(
    topo: &Topology,
    source: SolidId,
    result: SolidId,
    patch: Patch,
    expected: Tee,
    label: &str,
) {
    assert_ne!(result, source, "{label}: the source was returned");
    let report = validate_solid(topo, result).unwrap();
    assert_eq!(report.error_count(), 0, "{label}: {report:?}");

    // Exact cylinders: the resized wall at its new radius, every other wall
    // at its own, nothing else.
    let found = cylinders(topo, result);
    let walls = [
        (Pipe::Run, expected.run_outer),
        (Pipe::Run, expected.run_bore),
        (Pipe::Branch, expected.branch_outer),
        (Pipe::Branch, expected.branch_bore),
    ];
    for &(pipe, radius, _) in &found {
        assert!(
            walls
                .iter()
                .any(|&(p, r)| p == pipe && (radius - r).abs() < 1e-9),
            "{label}: stray {pipe:?} cylinder of radius {radius}"
        );
    }
    for (pipe, radius) in walls {
        assert!(
            wall_area(&found, pipe, radius) > 0.0,
            "{label}: no {pipe:?} wall of radius {radius}"
        );
    }

    // The opposite wall keeps its carriers and its area.
    let opposite = |tee: Tee| match patch.wall {
        Wall::Outer => [(Pipe::Run, tee.run_bore), (Pipe::Branch, tee.branch_bore)],
        Wall::Bore => [(Pipe::Run, tee.run_outer), (Pipe::Branch, tee.branch_outer)],
    };
    let before = cylinders(topo, source);
    for ((pipe, radius), (_, unchanged)) in
        opposite(expected).into_iter().zip(opposite(Tee::SOURCE))
    {
        assert!((radius - unchanged).abs() < 1e-12);
        let (was, now) = (
            wall_area(&before, pipe, radius),
            wall_area(&found, pipe, radius),
        );
        assert!(
            (was - now).abs() < 1e-6 * was,
            "{label}: opposite {pipe:?} wall area {was} -> {now}"
        );
    }

    // Volume against the oracle.
    let volume = solid_volume(topo, result, 0.01).unwrap();
    let target = expected.volume();
    assert!(
        (volume - target).abs() < VOLUME_RELATIVE * target,
        "{label}: volume {volume} vs oracle {target}"
    );

    // Watertight, with the source's topology (a tee: genus two).
    let euler =
        welded_mesh_quality(&tessellate_solid(topo, source, 0.02).unwrap()).euler_characteristic;
    for deflection in [0.02, 0.005] {
        let quality = welded_mesh_quality(&tessellate_solid(topo, result, deflection).unwrap());
        assert!(
            quality.is_watertight(),
            "{label} at {deflection}: {quality:?}"
        );
        assert_eq!(
            quality.euler_characteristic, euler,
            "{label} at {deflection}"
        );
    }

    assert_material(topo, result, expected, label);
}

/// The material at every probe, and the air along both pipes' axes.
fn assert_material(topo: &Topology, solid: SolidId, tee: Tee, label: &str) {
    let classify = |p: Point3| classify_point(topo, solid, p, 0.005, 1e-7).unwrap();
    for (p, inside) in probes(tee) {
        let want = if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(classify(p), want, "{label}: probe {p:?}");
    }
    // The passage: air the length of the run and up the branch, which meet
    // at the origin.
    for k in -24..=24 {
        let p = Point3::new(f64::from(k) * 2.0, 0.0, 0.0);
        assert_eq!(
            classify(p),
            PointClassification::Outside,
            "{label}: run passage {p:?}"
        );
    }
    for k in 1..=24 {
        let p = Point3::new(0.0, 0.0, f64::from(k) * 2.0);
        assert_eq!(
            classify(p),
            PointClassification::Outside,
            "{label}: branch passage {p:?}"
        );
    }
}

// ---------------------------------------------------------------------------
// The cases.

/// Every (patch, diameter) case of the 45, per wall.
fn cases(patches: &[Patch], wall: Wall) -> Vec<(Patch, f64)> {
    let diameters: &[f64] = match wall {
        Wall::Outer => &OUTER_DIAMETERS,
        Wall::Bore => &BORE_DIAMETERS,
    };
    patches
        .iter()
        .filter(|patch| patch.wall == wall)
        .flat_map(|&patch| diameters.iter().map(move |&diameter| (patch, diameter)))
        .collect()
}

/// What one resize did: a result that passed the bar, or a refusal.
enum Outcome {
    Built,
    Refused(String),
}

fn refusal_code(error: &OperationsError) -> String {
    match error {
        OperationsError::Offset(OffsetError::UnsupportedMoveFace { cause, .. }) => {
            cause.code().to_owned()
        }
        other => format!("{}: {other}", other.refusal_kind().code()),
    }
}

/// Resize `patch` of a fresh import of `fixture` to `diameter`: a result
/// must pass the whole bar, a refusal must leave the source unchanged.
fn run_case(fixture: Fixture, place: Place, wall: Wall, diameter: f64) -> Outcome {
    let (mut topo, source) = load(fixture);
    let patch = patches(&topo, source)
        .into_iter()
        .find(|patch| patch.place == place && patch.wall == wall)
        .unwrap();
    let label = format!("{fixture:?} {wall:?} {place:?} to Ø{diameter}");
    let before = serialize_solid(&topo, source).unwrap();
    let outcome = match resize_cylindrical_face(&mut topo, source, patch.face, diameter / 2.0) {
        Ok(result) => {
            let expected = Tee::SOURCE.resized(patch, diameter / 2.0);
            assert_success(&topo, source, result, patch, expected, &label);
            Outcome::Built
        }
        Err(error) => Outcome::Refused(refusal_code(&error)),
    };
    assert_eq!(
        before,
        serialize_solid(&topo, source).unwrap(),
        "{label}: the source changed"
    );
    eprintln!(
        "{label}: {}",
        match &outcome {
            Outcome::Built => "built",
            Outcome::Refused(code) => code,
        }
    );
    outcome
}

/// Each fixture imports as the tee, in the baseline patch layout, with the
/// oracle's volume and material, watertight.
#[test]
fn fixtures_import_as_the_tee() {
    for fixture in FIXTURES {
        let label = format!("{fixture:?}");
        let (topo, solid) = load(fixture);
        let report = validate_solid(&topo, solid).unwrap();
        assert_eq!(report.error_count(), 0, "{label}: {report:?}");
        let faces = solid_faces(&topo, solid).unwrap();
        assert_eq!(faces.len(), 13, "{label}");
        let planes = faces
            .iter()
            .filter(|&&face| {
                matches!(
                    topo.face(face).unwrap().surface(),
                    FaceSurface::Plane { .. }
                )
            })
            .count();
        assert_eq!(planes, 3, "{label}");
        let found = patches(&topo, solid);
        assert_eq!(found.len(), 10, "{label}");
        assert_layout(&found, &label);
        let found = cylinders(&topo, solid);
        for (pipe, radius) in [
            (Pipe::Run, OUTER),
            (Pipe::Run, BORE),
            (Pipe::Branch, OUTER),
            (Pipe::Branch, BORE),
        ] {
            assert!(
                wall_area(&found, pipe, radius) > 0.0,
                "{label}: {pipe:?} R{radius}"
            );
        }
        let volume = solid_volume(&topo, solid, 0.01).unwrap();
        let target = Tee::SOURCE.volume();
        assert!(
            (volume - target).abs() < VOLUME_RELATIVE * target,
            "{label}: volume {volume} vs oracle {target}"
        );
        for deflection in [0.02, 0.005] {
            let quality = welded_mesh_quality(&tessellate_solid(&topo, solid, deflection).unwrap());
            assert!(
                quality.is_watertight(),
                "{label} at {deflection}: {quality:?}"
            );
            assert_eq!(
                quality.euler_characteristic, -2,
                "{label}: a tee is genus two"
            );
        }
        assert_material(&topo, solid, Tee::SOURCE, &label);
    }
}

/// The two fixtures are the same solid: the same face areas per wall.
#[test]
fn fixtures_agree() {
    let (remus, remus_solid) = load(Fixture::RemusExport);
    let (independent, independent_solid) = load(Fixture::Independent);
    let a = cylinders(&remus, remus_solid);
    let b = cylinders(&independent, independent_solid);
    for (pipe, radius) in [
        (Pipe::Run, OUTER),
        (Pipe::Run, BORE),
        (Pipe::Branch, OUTER),
        (Pipe::Branch, BORE),
    ] {
        let (x, y) = (wall_area(&a, pipe, radius), wall_area(&b, pipe, radius));
        assert!((x - y).abs() < 1e-6 * x, "{pipe:?} R{radius}: {x} vs {y}");
    }
}

/// All 45 cases on both fixtures: correct or refused, never wrong, and the
/// source untouched either way. Run with `--nocapture` for each outcome.
#[test]
fn every_patch_resize_is_correct_or_refused() {
    for fixture in FIXTURES {
        let (topo, source) = load(fixture);
        let found = patches(&topo, source);
        let mut refused = 0;
        for wall in [Wall::Outer, Wall::Bore] {
            for (patch, diameter) in cases(&found, wall) {
                if let Outcome::Refused(code) = run_case(fixture, patch.place, wall, diameter) {
                    assert!(
                        !code.starts_with("invalid_input"),
                        "{fixture:?} {wall:?} {:?} to Ø{diameter}: a valid diameter refused as {code}",
                        patch.place
                    );
                    refused += 1;
                }
            }
        }
        eprintln!("{fixture:?}: {refused} of 45 refused");
    }
}

/// Every case of `wall` on `fixture` must build and pass the bar.
fn assert_all_build(fixture: Fixture, wall: Wall) {
    let (topo, source) = load(fixture);
    let found = patches(&topo, source);
    let refusals: Vec<String> = cases(&found, wall)
        .into_iter()
        .filter_map(
            |(patch, diameter)| match run_case(fixture, patch.place, wall, diameter) {
                Outcome::Built => None,
                Outcome::Refused(code) => Some(format!("{:?} to Ø{diameter}: {code}", patch.place)),
            },
        )
        .collect();
    assert!(refusals.is_empty(), "{fixture:?} {wall:?}: {refusals:#?}");
}

#[test]
#[ignore = "open: tee wall patches refuse resize (wall_support_surface, wall_boundary_curve)"]
fn remus_export_outer_patches_resize_exactly() {
    assert_all_build(Fixture::RemusExport, Wall::Outer);
}

#[test]
#[ignore = "open: tee bore patches refuse resize (partial_reversed_wall)"]
fn remus_export_bore_patches_resize_exactly() {
    assert_all_build(Fixture::RemusExport, Wall::Bore);
}

#[test]
#[ignore = "open: tee wall patches refuse resize (wall_support_surface, wall_boundary_curve)"]
fn independent_outer_patches_resize_exactly() {
    assert_all_build(Fixture::Independent, Wall::Outer);
}

#[test]
#[ignore = "open: tee bore patches refuse resize (partial_reversed_wall)"]
fn independent_bore_patches_resize_exactly() {
    assert_all_build(Fixture::Independent, Wall::Bore);
}

// ---------------------------------------------------------------------------
// Invalid and near-degenerate requests.

/// Diameters that are no request at all are invalid input, on every patch.
#[test]
fn invalid_diameters_are_refused_as_invalid_input() {
    let (topo, source) = load(Fixture::Independent);
    for patch in patches(&topo, source) {
        let current = match patch.wall {
            Wall::Outer => 2.0 * OUTER,
            Wall::Bore => 2.0 * BORE,
        };
        for diameter in [0.0, -10.0, f64::NAN, f64::INFINITY, current] {
            let (mut topo, source) = load(Fixture::Independent);
            let before = serialize_solid(&topo, source).unwrap();
            let error = resize_cylindrical_face(&mut topo, source, patch.face, diameter / 2.0)
                .expect_err("an invalid diameter was accepted");
            assert_eq!(
                error.refusal_kind(),
                RefusalKind::InvalidInput,
                "{:?} {:?} to Ø{diameter}: {error}",
                patch.wall,
                patch.place
            );
            assert_eq!(before, serialize_solid(&topo, source).unwrap());
        }
    }
}

/// A wall that would vanish or invert (outer meeting or passing the bore,
/// bore meeting or passing the outer wall) is refused with the source
/// unchanged.
#[test]
fn vanishing_or_inverted_walls_are_refused() {
    for fixture in FIXTURES {
        let (topo, source) = load(fixture);
        for patch in patches(&topo, source) {
            let diameters: &[f64] = match patch.wall {
                Wall::Outer => &[2.0 * BORE, 20.0],
                Wall::Bore => &[2.0 * OUTER, 36.0],
            };
            for &diameter in diameters {
                let (mut topo, source) = load(fixture);
                let before = serialize_solid(&topo, source).unwrap();
                let result = resize_cylindrical_face(&mut topo, source, patch.face, diameter / 2.0);
                assert!(
                    result.is_err(),
                    "{fixture:?} {:?} {:?} to Ø{diameter} was accepted",
                    patch.wall,
                    patch.place
                );
                assert_eq!(before, serialize_solid(&topo, source).unwrap());
            }
        }
    }
}

/// Walls a hair thick, and radii a hair off the equal-radius seam (where the
/// seam's two crossing ellipses split into two loops): correct or refused.
#[test]
fn near_degenerate_resizes_are_correct_or_refused() {
    let near: [(Wall, f64); 6] = [
        (Wall::Outer, 2.0 * BORE + 2e-4),
        (Wall::Outer, 2.0 * BORE + 2e-6),
        (Wall::Outer, 2.0 * OUTER + 2e-6),
        (Wall::Outer, 2.0 * OUTER - 2e-6),
        (Wall::Bore, 2.0 * OUTER - 2e-4),
        (Wall::Bore, 2.0 * BORE + 2e-6),
    ];
    for fixture in FIXTURES {
        let (topo, source) = load(fixture);
        for patch in patches(&topo, source) {
            for &(wall, diameter) in &near {
                if wall != patch.wall {
                    continue;
                }
                if let Outcome::Refused(code) = run_case(fixture, patch.place, wall, diameter) {
                    assert!(
                        !code.starts_with("invalid_input"),
                        "{fixture:?} {wall:?} {:?} to Ø{diameter}: refused as {code}",
                        patch.place
                    );
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// The success bar itself, which no resize reaches while every case refuses.

/// A tee built natively from cylinders by booleans, into `topo`.
fn native_tee(topo: &mut Topology, tee: Tee) -> SolidId {
    use remus_math::mat::Mat4;
    use remus_operations::boolean::{BooleanOp, boolean};
    use remus_operations::primitives::make_cylinder;
    use remus_operations::transform::transform_solid;

    // A cylinder of `radius` along x over `from..from + length`.
    let along_x = |topo: &mut Topology, radius: f64, from: f64, length: f64| {
        let solid = make_cylinder(topo, radius, length).unwrap();
        let placement = Mat4::translation(from, 0.0, 0.0) * Mat4::rotation_y(PI / 2.0);
        transform_solid(topo, solid, &placement).unwrap();
        solid
    };
    let run = along_x(topo, tee.run_outer, -RUN_HALF, 2.0 * RUN_HALF);
    let branch = make_cylinder(topo, tee.branch_outer, BRANCH_TOP).unwrap();
    let body = boolean(topo, BooleanOp::Fuse, run, branch).unwrap();
    let run_bore = along_x(topo, tee.run_bore, -RUN_HALF - 2.0, 2.0 * RUN_HALF + 4.0);
    let body = boolean(topo, BooleanOp::Cut, body, run_bore).unwrap();
    let branch_bore = make_cylinder(topo, tee.branch_bore, BRANCH_TOP + 2.0).unwrap();
    boolean(topo, BooleanOp::Cut, body, branch_bore).unwrap()
}

/// The bar accepts a tee that is what a resize should build (an unchanged
/// copy of the source, and tees built natively with one wall resized, which
/// also holds the unequal-radius oracle to the boolean engine), and rejects
/// a body whose wall is not at the requested radius.
#[test]
fn success_bar_accepts_the_right_tee_and_only_it() {
    let (mut topo, source) = load(Fixture::Independent);
    let found = patches(&topo, source);
    let find = |wall: Wall, place: Place| {
        *found
            .iter()
            .find(|patch| patch.wall == wall && patch.place == place)
            .unwrap()
    };

    let copy = remus_operations::copy::copy_solid(&mut topo, source).unwrap();
    let outer = find(Wall::Outer, Place::RunUpperXNeg);
    assert_success(&topo, source, copy, outer, Tee::SOURCE, "copy");
    for (patch, diameter) in [
        (outer, 40.0),
        (find(Wall::Bore, Place::RunLowerYPos), 20.0),
        (find(Wall::Outer, Place::Branch), 40.0),
        (find(Wall::Bore, Place::Branch), 23.0),
    ] {
        let expected = Tee::SOURCE.resized(patch, diameter / 2.0);
        let native = native_tee(&mut topo, expected);
        let label = format!("native {:?} {:?} Ø{diameter}", patch.wall, patch.place);
        assert_success(&topo, source, native, patch, expected, &label);

        // The unresized copy fails the bar for this request.
        let wrong = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            assert_success(&topo, source, copy, patch, expected, "copy as resized");
        }));
        assert!(wrong.is_err(), "{label}: the bar passed an unresized body");
    }
}
