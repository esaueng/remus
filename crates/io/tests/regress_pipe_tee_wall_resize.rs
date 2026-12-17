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
//! of the requested radius on the resized wall and no other new radius, carry
//! planes only where the tee has them (the run's annular end caps at
//! `x = ±50`, the branch's at `z = 50` and, where one pipe's foot stands
//! proud of the other, the plane `z = 0`), each of the oracle's area and
//! facing, keep the opposite wall (the bore for an outer resize, the outer
//! wall for a bore resize) as it was, keep the air passage along both pipes'
//! axes clear of the boundary throughout (not only at sample points), and
//! leave the source untouched: the same content, and the same face handles,
//! still the source's own and still resolving (the serialization renumbers
//! handles, so it alone cannot tell).
//!
//! What runs in CI holds every case to "correct or refuse": a result passes
//! the whole bar, a refusal leaves the source unchanged and does not call a
//! valid diameter invalid input. Requests that make a wall vanish or invert
//! must refuse; near-degenerate requests (walls a hair thick, radii a hair
//! off the equal-radius seam) may refuse but never return a wrong body. The
//! exterior tests require all 20 cases per fixture to succeed. The 25 bore
//! successes per fixture remain ignored repros.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stderr
)]

use std::f64::consts::PI;

use remus_check::classify::surface_point_in_face;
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

    /// The area of the tee's boundary on `plane`.
    ///
    /// The end caps are annuli. On `z = 0` the boundary is where the
    /// material just above (the branch's foot, less both bores) differs from
    /// the material just below (the run's wall). Within the branch's outer
    /// disc `D_o` that is, row by row in y: for `rb < |y| ≤ ro`, material
    /// below and air above over the branch bore's disc `D_b`; for `|y| > ro`,
    /// air below and material above over `D_o \ D_b`. Each is a difference
    /// of discs within strips, in closed form.
    fn plane_area(self, plane: PlaneAt) -> f64 {
        let annulus = |outer: f64, inner: f64| PI * (outer * outer - inner * inner);
        let disc_outside_run =
            |radius: f64| PI * radius * radius - disc_within_strip(self.run_outer, radius);
        match plane {
            PlaneAt::RunStart | PlaneAt::RunEnd => annulus(self.run_outer, self.run_bore),
            PlaneAt::BranchTop => annulus(self.branch_outer, self.branch_bore),
            PlaneAt::FootFacingUp => {
                disc_within_strip(self.run_outer, self.branch_bore)
                    - disc_within_strip(self.run_bore, self.branch_bore)
            }
            PlaneAt::FootFacingDown => {
                disc_outside_run(self.branch_outer) - disc_outside_run(self.branch_bore)
            }
        }
    }
}

/// The planes the tee's boundary may lie on, the foot split by its facing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PlaneAt {
    /// `x = -RUN_HALF`, facing `-x`.
    RunStart,
    /// `x = RUN_HALF`, facing `+x`.
    RunEnd,
    /// `z = BRANCH_TOP`, facing `+z`.
    BranchTop,
    /// `z = 0` facing `+z`: run wall below, branch bore above.
    FootFacingUp,
    /// `z = 0` facing `-z`: air below, branch wall above.
    FootFacingDown,
}

const PLANES: [PlaneAt; 5] = [
    PlaneAt::RunStart,
    PlaneAt::RunEnd,
    PlaneAt::BranchTop,
    PlaneAt::FootFacingUp,
    PlaneAt::FootFacingDown,
];

impl PlaneAt {
    /// The outward normal of the tee's boundary on this plane.
    fn outward(self) -> Vec3 {
        match self {
            Self::RunStart => Vec3::new(-1.0, 0.0, 0.0),
            Self::RunEnd => Vec3::new(1.0, 0.0, 0.0),
            Self::BranchTop | Self::FootFacingUp => Vec3::new(0.0, 0.0, 1.0),
            Self::FootFacingDown => Vec3::new(0.0, 0.0, -1.0),
        }
    }
}

/// `A(a, R)`: the area of the disc of radius `R` within the strip `|y| ≤ a`.
fn disc_within_strip(a: f64, big_r: f64) -> f64 {
    if a >= big_r {
        PI * big_r * big_r
    } else {
        2.0 * (a * (big_r * big_r - a * a).sqrt() + big_r * big_r * (a / big_r).asin())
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
    let integrand = |theta: f64| disc_within_strip(r * theta.cos(), big_r) * r * theta.cos();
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
    // Equal radii leave no foot on z = 0; a wider branch, or a branch bore
    // wider or narrower than the run's, does.
    for foot in [PlaneAt::FootFacingUp, PlaneAt::FootFacingDown] {
        assert!(Tee::SOURCE.plane_area(foot).abs() < 1e-9, "{foot:?}");
    }
    let wide_branch = Tee {
        branch_outer: 20.0,
        ..Tee::SOURCE
    };
    assert!(wide_branch.plane_area(PlaneAt::FootFacingDown) > 1.0);
    assert!(wide_branch.plane_area(PlaneAt::FootFacingUp).abs() < 1e-9);
    for run_bore in [10.0, 11.5] {
        let narrow_run_bore = Tee {
            run_bore,
            ..Tee::SOURCE
        };
        assert!(narrow_run_bore.plane_area(PlaneAt::FootFacingUp) > 1.0);
        assert!(narrow_run_bore.plane_area(PlaneAt::FootFacingDown).abs() < 1e-9);
    }
    // A branch bore just wider than the run's: the two slivers
    // `12 < |y| ≤ 13` of its disc, each `∫ 2√(13² − y²) dy` over that range.
    let wide_branch_bore = Tee {
        branch_bore: 13.0,
        ..Tee::SOURCE
    };
    let sliver = |y: f64| y * (169.0 - y * y).sqrt() + 169.0 * (y / 13.0).asin();
    let slivers = 2.0 * (sliver(13.0) - sliver(12.0));
    let foot = wide_branch_bore.plane_area(PlaneAt::FootFacingUp);
    assert!(
        (foot - slivers).abs() < 1e-9 * slivers,
        "{foot} vs {slivers}"
    );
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

/// The planar faces of `solid` must lie on the tee's planes, each wholly on
/// its plane and facing out of the material, with the oracle's area per
/// plane: the annular end caps at `x = ±50` and `z = 50` (their vertices on
/// the pipe's two circles), and on `z = 0` only the foot the oracle has. A
/// plane anywhere else, a cap moved along its pipe, or a foot where the tee
/// has none fails.
fn assert_planes(topo: &Topology, solid: SolidId, tee: Tee, label: &str) {
    let defects = plane_defects(topo, solid, tee);
    assert!(defects.is_empty(), "{label}: {defects:#?}");
}

/// Where the planar faces of `solid` depart from `tee`'s planes.
fn plane_defects(topo: &Topology, solid: SolidId, tee: Tee) -> Vec<String> {
    let mut defects = Vec::new();
    let mut area = [0.0; PLANES.len()];
    let mut count = [0_usize; PLANES.len()];
    for face in solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        let &FaceSurface::Plane { normal, d } = data.surface() else {
            continue;
        };
        let unit = normal.normalize().unwrap();
        let level = d / normal.length();
        let at = if unit.cross(Vec3::new(1.0, 0.0, 0.0)).length() < 1e-9 {
            let x = unit.x() * level;
            if (x + RUN_HALF).abs() < 1e-9 {
                PlaneAt::RunStart
            } else if (x - RUN_HALF).abs() < 1e-9 {
                PlaneAt::RunEnd
            } else {
                defects.push(format!("unexpected plane x = {x}"));
                continue;
            }
        } else if unit.cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-9 {
            let z = unit.z() * level;
            if (z - BRANCH_TOP).abs() < 1e-9 {
                PlaneAt::BranchTop
            } else if z.abs() < 1e-9 {
                if data.effective_plane_normal().unwrap().z() > 0.0 {
                    PlaneAt::FootFacingUp
                } else {
                    PlaneAt::FootFacingDown
                }
            } else {
                defects.push(format!("unexpected plane z = {z}"));
                continue;
            }
        } else {
            defects.push(format!("unexpected plane with normal {normal:?}"));
            continue;
        };
        let outward = data.effective_plane_normal().unwrap().normalize().unwrap();
        if outward.dot(at.outward()) < 1.0 - 1e-9 {
            defects.push(format!("{at:?} face facing {outward:?}"));
        }
        for p in face_points(topo, face) {
            let off = (p - Point3::new(0.0, 0.0, 0.0)).dot(unit) - level;
            if off.abs() > 1e-7 {
                defects.push(format!("{at:?} vertex {p:?} lies {off} off its plane"));
            }
            // A cap's boundary is its pipe's two circles.
            let rings = match at {
                PlaneAt::RunStart | PlaneAt::RunEnd => {
                    Some((p.y().hypot(p.z()), tee.run_bore, tee.run_outer))
                }
                PlaneAt::BranchTop => Some((p.x().hypot(p.y()), tee.branch_bore, tee.branch_outer)),
                PlaneAt::FootFacingUp | PlaneAt::FootFacingDown => None,
            };
            if let Some((radius, inner, outer)) = rings
                && (radius - inner).abs() > 1e-7
                && (radius - outer).abs() > 1e-7
            {
                defects.push(format!(
                    "{at:?} vertex {p:?} off both of its pipe's circles"
                ));
            }
        }
        let slot = PLANES.iter().position(|&plane| plane == at).unwrap();
        area[slot] += face_area(topo, face, 0.005).unwrap();
        count[slot] += 1;
    }
    for (slot, plane) in PLANES.into_iter().enumerate() {
        let target = tee.plane_area(plane);
        if target < 1e-9 {
            if count[slot] > 0 {
                defects.push(format!(
                    "{} {plane:?} face(s), area {}, where the tee has none",
                    count[slot], area[slot]
                ));
            }
        } else {
            // Relative to the smallest cap, so a foot a sliver wide may be
            // there or not.
            let scale = target.max(PI * (OUTER * OUTER - BORE * BORE));
            if (area[slot] - target).abs() > 1e-6 * scale {
                defects.push(format!("{plane:?} area {} vs oracle {target}", area[slot]));
            }
        }
    }
    defects
}

/// The vertices of every wire of `face`.
fn face_points(topo: &Topology, face: FaceId) -> Vec<Point3> {
    let data = topo.face(face).unwrap();
    std::iter::once(data.outer_wire())
        .chain(data.inner_wires().iter().copied())
        .flat_map(|wire| topo.wire(wire).unwrap().edges().to_vec())
        .map(|oriented| {
            let edge = topo.edge(oriented.edge()).unwrap();
            topo.vertex(edge.start()).unwrap().point()
        })
        .collect()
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

    // Exact planes: the caps and the foot where the tee has them.
    assert_planes(topo, result, expected, label);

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
    assert_probes(topo, solid, tee, label);
    assert_passage_clear(topo, solid, label);
}

/// The run's passage runs `PASSAGE_DROP` below its axis, so it crosses the
/// plane `z = 0` (where the tee may have a foot) only where the branch's
/// passage does, instead of lying in it.
const PASSAGE_DROP: f64 = 1.0;
/// Each crossing of a passage with a face's carrier must lie at least this
/// far outside the face, along the carrier.
const PASSAGE_MARGIN: f64 = 0.5;

/// The passage through the run and up the branch, proved clear throughout:
/// the run's passage from cap to cap, `(x, 0, -PASSAGE_DROP)` for
/// `|x| ≤ RUN_HALF`, and the branch's from there to its top,
/// `(0, 0, z)` for `-PASSAGE_DROP ≤ z ≤ BRANCH_TOP`, each inside its bore.
///
/// Each face lies on a plane or a cylinder (any other carrier fails), whose
/// crossings with a straight passage are closed form: a passage lying in a
/// carrier fails, and each crossing point must lie, with its neighbours
/// `PASSAGE_MARGIN` away on the carrier, outside the face's trim. With no
/// boundary point on either passage, each lies in one component of the
/// complement of the boundary; they meet at `(0, 0, -PASSAGE_DROP)`, which is
/// air, so both are air from end to end, ending in the caps' openings. A
/// diaphragm however thin, between whatever samples, is crossed.
fn assert_passage_clear(topo: &Topology, solid: SolidId, label: &str) {
    if let Some((p, reason)) = passage_obstruction(topo, solid) {
        panic!("{label}: passage blocked at {p:?}: {reason}");
    }
    assert_eq!(
        classify_point(
            topo,
            solid,
            Point3::new(0.0, 0.0, -PASSAGE_DROP),
            0.005,
            1e-7
        )
        .unwrap(),
        PointClassification::Outside,
        "{label}: the passages' junction is not air"
    );
}

/// The first point at which a passage meets, or cannot be shown clear of, a
/// face of `solid`, with the reason.
fn passage_obstruction(topo: &Topology, solid: SolidId) -> Option<(Point3, String)> {
    let passages = [
        (
            Point3::new(-RUN_HALF, 0.0, -PASSAGE_DROP),
            Vec3::new(1.0, 0.0, 0.0),
            2.0 * RUN_HALF,
        ),
        (
            Point3::new(0.0, 0.0, -PASSAGE_DROP),
            Vec3::new(0.0, 0.0, 1.0),
            BRANCH_TOP + PASSAGE_DROP,
        ),
    ];
    for face in solid_faces(topo, solid).unwrap() {
        let surface = topo.face(face).unwrap().surface();
        for (start, direction, length) in passages {
            let crossings = match carrier_crossings(surface, start, direction, length) {
                Ok(crossings) => crossings,
                Err(reason) => return Some((start, format!("face {face:?}: {reason}"))),
            };
            for q in crossings {
                for p in std::iter::once(q).chain(carrier_neighbours(surface, q)) {
                    if surface_point_in_face(topo, face, p).unwrap() {
                        return Some((q, format!("face {face:?} holds {p:?}")));
                    }
                }
            }
        }
    }
    None
}

/// Where the passage `start + t·direction`, `0 ≤ t ≤ length` (`direction`
/// a unit vector), crosses a plane or cylinder carrier; an error if it lies
/// in the carrier, or the carrier is neither.
fn carrier_crossings(
    surface: &FaceSurface,
    start: Point3,
    direction: Vec3,
    length: f64,
) -> Result<Vec<Point3>, String> {
    let from_origin = start - Point3::new(0.0, 0.0, 0.0);
    let ts = match surface {
        &FaceSurface::Plane { normal, d } => {
            let along = normal.dot(direction);
            let off = from_origin.dot(normal) - d;
            if along.abs() < 1e-12 * normal.length() {
                if off.abs() < 1e-9 * normal.length() {
                    return Err("the passage lies in its plane".into());
                }
                vec![]
            } else {
                vec![-off / along]
            }
        }
        FaceSurface::Cylinder(cylinder) => {
            let axis = cylinder.axis().normalize().unwrap();
            let radius = cylinder.radius();
            let across = |v: Vec3| v - axis * v.dot(axis);
            let (w, u) = (across(start - cylinder.origin()), across(direction));
            let a = u.dot(u);
            let b = 2.0 * w.dot(u);
            let c = w.dot(w) - radius * radius;
            if a < 1e-18 {
                if (w.length() - radius).abs() < 1e-9 {
                    return Err("the passage lies in its cylinder".into());
                }
                vec![]
            } else {
                let disc = b.mul_add(b, -4.0 * a * c);
                if disc < 0.0 {
                    vec![]
                } else {
                    let root = disc.sqrt();
                    vec![(-b - root) / (2.0 * a), (-b + root) / (2.0 * a)]
                }
            }
        }
        other => {
            return Err(format!(
                "not an exact plane or cylinder: {}",
                other.type_tag()
            ));
        }
    };
    Ok(ts
        .into_iter()
        .filter(|t| (-1e-9..=length + 1e-9).contains(t))
        .map(|t| start + direction * t)
        .collect())
}

/// Four points `PASSAGE_MARGIN` from `q` on its plane or cylinder carrier:
/// two each way along two directions in it.
fn carrier_neighbours(surface: &FaceSurface, q: Point3) -> Vec<Point3> {
    match surface {
        &FaceSurface::Plane { normal, .. } => {
            let n = normal.normalize().unwrap();
            let seed = if n.x().abs() < 0.9 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            let e1 = n.cross(seed).normalize().unwrap();
            let e2 = n.cross(e1);
            [e1, -e1, e2, -e2]
                .into_iter()
                .map(|e| q + e * PASSAGE_MARGIN)
                .collect()
        }
        FaceSurface::Cylinder(cylinder) => {
            let axis = cylinder.axis().normalize().unwrap();
            let offset = q - cylinder.origin();
            let foot = cylinder.origin() + axis * offset.dot(axis);
            let radial = (q - foot).normalize().unwrap();
            let tangent = axis.cross(radial);
            let radius = cylinder.radius();
            let turn = PASSAGE_MARGIN / radius;
            let around =
                |angle: f64| foot + (radial * angle.cos() + tangent * angle.sin()) * radius;
            vec![
                q + axis * PASSAGE_MARGIN,
                q - axis * PASSAGE_MARGIN,
                around(turn),
                around(-turn),
            ]
        }
        _ => vec![],
    }
}

/// The material at every probe, and the air at points 2 apart along both
/// pipes' axes.
fn assert_probes(topo: &Topology, solid: SolidId, tee: Tee, label: &str) {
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

/// The source as a resize must leave it: its content, which the
/// serialization holds (renumbering handles as it goes), and its face
/// handles, in order.
struct SourceState {
    bytes: Vec<u8>,
    faces: Vec<FaceId>,
}

impl SourceState {
    fn of(topo: &Topology, source: SolidId) -> Self {
        Self {
            bytes: serialize_solid(topo, source).unwrap(),
            faces: solid_faces(topo, source).unwrap(),
        }
    }

    /// `solid` is the recorded source: the same content, and the same faces,
    /// each still resolving with its wires, in the same order.
    fn assert_unchanged(&self, topo: &Topology, solid: SolidId, label: &str) {
        assert_eq!(
            self.bytes,
            serialize_solid(topo, solid).unwrap(),
            "{label}: the source changed"
        );
        assert_eq!(
            self.faces,
            solid_faces(topo, solid).unwrap(),
            "{label}: the source's face handles changed"
        );
        for &face in &self.faces {
            let data = topo
                .face(face)
                .unwrap_or_else(|error| panic!("{label}: source face {face:?}: {error}"));
            for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied())
            {
                assert!(
                    topo.wire(wire).is_ok(),
                    "{label}: source face {face:?} lost wire {wire:?}"
                );
            }
        }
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
    let before = SourceState::of(&topo, source);
    assert!(before.faces.contains(&patch.face));
    let outcome = match resize_cylindrical_face(&mut topo, source, patch.face, diameter / 2.0) {
        Ok(result) => {
            let expected = Tee::SOURCE.resized(patch, diameter / 2.0);
            assert_success(&topo, source, result, patch, expected, &label);
            Outcome::Built
        }
        Err(error) => Outcome::Refused(refusal_code(&error)),
    };
    before.assert_unchanged(&topo, source, &label);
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
fn remus_export_outer_patches_resize_exactly() {
    assert_all_build(Fixture::RemusExport, Wall::Outer);
}

#[test]
#[ignore = "open: tee bore patches refuse resize (partial_reversed_wall)"]
fn remus_export_bore_patches_resize_exactly() {
    assert_all_build(Fixture::RemusExport, Wall::Bore);
}

#[test]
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
            let label = format!("{:?} {:?} to Ø{diameter}", patch.wall, patch.place);
            let before = SourceState::of(&topo, source);
            let error = resize_cylindrical_face(&mut topo, source, patch.face, diameter / 2.0)
                .expect_err("an invalid diameter was accepted");
            assert_eq!(
                error.refusal_kind(),
                RefusalKind::InvalidInput,
                "{label}: {error}"
            );
            before.assert_unchanged(&topo, source, &label);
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
                let label = format!(
                    "{fixture:?} {:?} {:?} to Ø{diameter}",
                    patch.wall, patch.place
                );
                let before = SourceState::of(&topo, source);
                let result = resize_cylindrical_face(&mut topo, source, patch.face, diameter / 2.0);
                assert!(result.is_err(), "{label} was accepted");
                before.assert_unchanged(&topo, source, &label);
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
// The success bar itself, exercised against independent controls.

/// A cylinder of `radius` along x over `from..from + length`, its axis
/// through `(0, y, 0)`.
fn cylinder_along_x(topo: &mut Topology, radius: f64, from: f64, length: f64, y: f64) -> SolidId {
    use remus_math::mat::Mat4;
    use remus_operations::primitives::make_cylinder;
    use remus_operations::transform::transform_solid;

    let solid = make_cylinder(topo, radius, length).unwrap();
    let placement = Mat4::translation(from, y, 0.0) * Mat4::rotation_y(PI / 2.0);
    transform_solid(topo, solid, &placement).unwrap();
    solid
}

fn fuse(topo: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    use remus_operations::boolean::{BooleanOp, boolean};
    boolean(topo, BooleanOp::Fuse, a, b).unwrap()
}

fn cut(topo: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    use remus_operations::boolean::{BooleanOp, boolean};
    boolean(topo, BooleanOp::Cut, a, b).unwrap()
}

/// A tee built natively from cylinders by booleans, into `topo`.
fn native_tee(topo: &mut Topology, tee: Tee) -> SolidId {
    native_tee_placed(topo, tee, 0.0, 0.0, BRANCH_TOP)
}

/// [`native_tee`] with the run moved `run_shift` along x and the branch's
/// outer cylinder standing from `branch_foot` instead of 0 (its bore still
/// from 0) up to `branch_top`: the negative controls' bodies.
fn native_tee_placed(
    topo: &mut Topology,
    tee: Tee,
    run_shift: f64,
    branch_foot: f64,
    branch_top: f64,
) -> SolidId {
    use remus_math::mat::Mat4;
    use remus_operations::primitives::make_cylinder;
    use remus_operations::transform::transform_solid;

    let run = cylinder_along_x(
        topo,
        tee.run_outer,
        run_shift - RUN_HALF,
        2.0 * RUN_HALF,
        0.0,
    );
    let branch = make_cylinder(topo, tee.branch_outer, branch_top - branch_foot).unwrap();
    transform_solid(topo, branch, &Mat4::translation(0.0, 0.0, branch_foot)).unwrap();
    let body = fuse(topo, run, branch);
    let run_bore = cylinder_along_x(
        topo,
        tee.run_bore,
        run_shift - RUN_HALF - 2.0,
        2.0 * RUN_HALF + 4.0,
        0.0,
    );
    let body = cut(topo, body, run_bore);
    let branch_bore = make_cylinder(topo, tee.branch_bore, branch_top + 2.0).unwrap();
    cut(topo, body, branch_bore)
}

/// Whether `check` fails (panics) on its body.
fn fails(check: impl FnOnce()) -> bool {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(check)).is_err()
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
    // A wider run, a narrower run bore (a foot facing up on z = 0), a wider
    // branch (a foot facing down), a narrower and a wider branch bore (a foot
    // facing up).
    for (patch, diameter) in [
        (outer, 40.0),
        (find(Wall::Bore, Place::RunLowerYPos), 20.0),
        (find(Wall::Outer, Place::Branch), 40.0),
        (find(Wall::Bore, Place::Branch), 23.0),
        (find(Wall::Bore, Place::Branch), 26.0),
    ] {
        let expected = Tee::SOURCE.resized(patch, diameter / 2.0);
        let native = native_tee(&mut topo, expected);
        let label = format!("native {:?} {:?} Ø{diameter}", patch.wall, patch.place);
        assert_success(&topo, source, native, patch, expected, &label);

        // The unresized copy fails the bar for this request.
        assert!(
            fails(|| assert_success(&topo, source, copy, patch, expected, "copy as resized")),
            "{label}: the bar passed an unresized body"
        );
    }
}

/// A tee whose run is moved 1 along x, its caps at -49 and 51 (or -51 and
/// 49), has the oracle's volume, walls, probes and passage: only its caps
/// tell it from the tee, and the bar rejects it for them.
#[test]
fn success_bar_rejects_translated_caps() {
    let (mut topo, source) = load(Fixture::Independent);
    let outer = *patches(&topo, source)
        .iter()
        .find(|patch| patch.wall == Wall::Outer && patch.place == Place::RunUpperXNeg)
        .unwrap();
    for shift in [1.0, -1.0] {
        let label = format!("run moved {shift}");
        let moved = native_tee_placed(&mut topo, Tee::SOURCE, shift, 0.0, BRANCH_TOP);
        let volume = solid_volume(&topo, moved, 0.01).unwrap();
        let target = Tee::SOURCE.volume();
        assert!(
            (volume - target).abs() < VOLUME_RELATIVE * target,
            "{label}: volume {volume} vs oracle {target}"
        );
        assert_material(&topo, moved, Tee::SOURCE, &label);
        let defects = plane_defects(&topo, moved, Tee::SOURCE);
        for x in [shift - RUN_HALF, shift + RUN_HALF] {
            assert!(
                defects.contains(&format!("unexpected plane x = {x}")),
                "{label}: {defects:#?}"
            );
        }
        assert!(
            fails(|| assert_success(&topo, source, moved, outer, Tee::SOURCE, &label)),
            "{label}: the bar passed moved caps"
        );
    }
}

/// Planes the tee does not have are rejected: a branch standing from
/// `z = -5.6` (inside the run but for a sliver under 1e-6 of the volume,
/// whose foot is a plane at `z = -5.6`), a foot on `z = 0` checked against a
/// tee that has none, and a branch top at 51.
#[test]
fn success_bar_rejects_unexpected_planes() {
    let (mut topo, source) = load(Fixture::Independent);
    let branch_outer = *patches(&topo, source)
        .iter()
        .find(|patch| patch.wall == Wall::Outer && patch.place == Place::Branch)
        .unwrap();

    // The sunken branch: Ø28 within the Ø30 run down to z ≈ -5.39.
    let tee = Tee::SOURCE.resized(branch_outer, 14.0);
    let sunk = native_tee_placed(&mut topo, tee, 0.0, -5.6, BRANCH_TOP);
    let volume = solid_volume(&topo, sunk, 0.01).unwrap();
    assert!(
        (volume - tee.volume()).abs() < VOLUME_RELATIVE * tee.volume(),
        "sunken branch: volume {volume} vs oracle {}",
        tee.volume()
    );
    assert_material(&topo, sunk, tee, "sunken branch");
    let defects = plane_defects(&topo, sunk, tee);
    assert!(
        defects
            .iter()
            .all(|defect| defect.starts_with("unexpected plane z = -5.6")),
        "sunken branch: {defects:#?}"
    );
    assert!(
        !defects.is_empty(),
        "the plane check passed a plane at z = -5.6"
    );
    assert!(
        fails(|| assert_success(&topo, source, sunk, branch_outer, tee, "sunken branch")),
        "the bar passed a plane at z = -5.6"
    );

    // A foot facing up (a run bore narrower than the branch's), and the
    // same body read against a tee whose bores are equal, which has none.
    let narrow = Tee {
        run_bore: 10.0,
        ..Tee::SOURCE
    };
    let footed = native_tee(&mut topo, narrow);
    assert_planes(&topo, footed, narrow, "narrow run bore");
    let equal_bores = Tee {
        branch_bore: 10.0,
        ..narrow
    };
    assert!(equal_bores.plane_area(PlaneAt::FootFacingUp) < 1e-9);
    let defects = plane_defects(&topo, footed, equal_bores);
    assert!(
        defects
            .iter()
            .any(|defect| defect.contains("FootFacingUp face(s)")
                && defect.ends_with("where the tee has none")),
        "the plane check passed a foot where the tee has none: {defects:#?}"
    );

    // A branch top moved to 51.
    let tall = native_tee_placed(&mut topo, Tee::SOURCE, 0.0, 0.0, BRANCH_TOP + 1.0);
    let defects = plane_defects(&topo, tall, Tee::SOURCE);
    assert!(
        defects.contains(&"unexpected plane z = 51".to_owned()),
        "the plane check passed a branch top at 51: {defects:#?}"
    );
}

/// A diaphragm 0.5 thick across the run's bore at x = 23.5, between the
/// passage samples at 22 and 24, with a vent through it off the axis (so air
/// still gets past, and a vent elsewhere could make the volume up): every
/// sample point is air, yet the axial passage is blocked, and the continuous
/// passage proof says so.
#[test]
fn passage_proof_rejects_a_diaphragm_between_samples() {
    let mut topo = Topology::new();
    let tee = native_tee(&mut topo, Tee::SOURCE);
    let diaphragm = cylinder_along_x(&mut topo, 0.5 * (BORE + OUTER), 23.25, 0.5, 0.0);
    let body = fuse(&mut topo, tee, diaphragm);
    let vent = cylinder_along_x(&mut topo, 2.0, 22.5, 2.0, 7.0);
    let body = cut(&mut topo, body, vent);
    assert_eq!(validate_solid(&topo, body).unwrap().error_count(), 0);
    assert_eq!(
        classify_point(&topo, body, Point3::new(23.5, 0.0, 0.0), 0.005, 1e-7).unwrap(),
        PointClassification::Inside,
        "the diaphragm is not there"
    );
    assert_eq!(
        classify_point(&topo, body, Point3::new(23.5, 7.0, 0.0), 0.005, 1e-7).unwrap(),
        PointClassification::Outside,
        "the vent is not there"
    );
    // The sampled checks alone pass it.
    assert_probes(&topo, body, Tee::SOURCE, "diaphragm");
    let (p, reason) =
        passage_obstruction(&topo, body).expect("the passage proof passed a diaphragm");
    assert!(
        [23.25, 23.75].iter().any(|x| (p.x() - x).abs() < 1e-9)
            && p.y().abs() < 1e-9
            && (p.z() + PASSAGE_DROP).abs() < 1e-9,
        "blocked at {p:?} ({reason}), not on the diaphragm"
    );
    assert!(fails(|| assert_passage_clear(&topo, body, "diaphragm")));
}

/// The serialization renumbers handles, so a copy of the source serializes
/// as the source does; the source check also holds the face handles, and
/// tells them apart.
#[test]
fn source_check_holds_face_handles() {
    let (mut topo, source) = load(Fixture::Independent);
    let before = SourceState::of(&topo, source);
    before.assert_unchanged(&topo, source, "source");
    let copy = remus_operations::copy::copy_solid(&mut topo, source).unwrap();
    assert_eq!(
        serialize_solid(&topo, copy).unwrap(),
        before.bytes,
        "a copy serializes as the source"
    );
    assert!(
        fails(|| before.assert_unchanged(&topo, copy, "copy")),
        "the source check passed a copy with other handles"
    );
}

/// Area hidden by the other outer cylinder. At y = r sin(t) the run
/// loses a strip of length 2 sqrt(other² - y²) on its upper half, the
/// branch a strip of half that length around its full circumference.
/// Both give 4r times the integral of sqrt(other² - y²) dt in the first
/// quadrant where y <= other. When r > other, set y = other sin(theta)
/// to remove the square-root endpoint before midpoint quadrature.
fn hidden_wall(r: f64, other: f64) -> f64 {
    const PANELS: u32 = 4096;
    let step = PI / (2.0 * f64::from(PANELS));
    let mut sum = 0.0;
    for i in 0..PANELS {
        let (s, c) = ((f64::from(i) + 0.5) * step).sin_cos();
        sum += if r <= other {
            (other * other - (r * s).powi(2)).sqrt()
        } else {
            (other * c).powi(2) / (r * r - (other * s).powi(2)).sqrt()
        };
    }
    4.0 * r * step * sum
}

/// On a shared saddle chord, proximity to the two infinite cylinders
/// separately can hide a shortcut through a cutout. Project the midpoint
/// radially onto the smaller cylinder, then solve for the missing coordinate
/// on the other one. Distance to this actual rim point bounds the distance
/// to both trimmed faces from above.
fn saddle_deviation(mid: Vec3, run: f64, branch: f64) -> f64 {
    let rim = if branch < run {
        let scale = branch / mid.x().hypot(mid.y());
        let y = mid.y() * scale;
        Vec3::new(mid.x() * scale, y, (run * run - y * y).sqrt())
    } else {
        let scale = run / mid.y().hypot(mid.z());
        let y = mid.y() * scale;
        Vec3::new(
            (branch * branch - y * y).sqrt().copysign(mid.x()),
            y,
            mid.z() * scale,
        )
    };
    (mid - rim).length()
}

#[test]
fn a_chord_across_the_waist_can_miss_the_trimmed_run() {
    let (run, branch, d) = (15.0_f64, 14.0_f64, 0.02);
    let x = 0.629_787;
    let y = (branch * branch - x * x).sqrt();
    let z = (run * run - y * y).sqrt();
    let mid = Vec3::new(0.0, y, z);
    assert!((run - y.hypot(z)).abs() < d && branch - y < d);
    // Within d, the run wall would require |x| <= d and z >= z_mid - d.
    // Even its largest possible x² + y² then lies inside the branch.
    assert!(d * d + run * run - (z - d).powi(2) < branch * branch);
    assert!(saddle_deviation(mid, run, branch) > d);
}

#[derive(Default)]
struct WallMesh {
    area: f64,
    max_sag: f64,
    max_centroid: f64,
}

impl WallMesh {
    fn add(&mut self, [a, b, c]: [Vec3; 3], pipe: Pipe, radius: f64, label: &str) {
        let radial = |p: Vec3| match pipe {
            Pipe::Run => Vec3::new(0.0, p.y(), p.z()),
            Pipe::Branch => Vec3::new(p.x(), p.y(), 0.0),
        };
        let normal = (b - a).cross(c - a);
        assert!(
            normal.dot(radial(a + b + c)) > 0.0,
            "{label} {pipe:?}: inward or degenerate"
        );
        self.area += normal.length() / 2.0;
        let centroid = radial(a + b + c) * (1.0 / 3.0);
        self.max_centroid = self.max_centroid.max((radius - centroid.length()).abs());
        // On a cylinder the projected vertices lie on one circle. For
        // these short arcs the widest chord's midpoint is the deepest
        // point of the projected triangle, even on a long axial diagonal.
        for (p, q) in [(a, b), (b, c), (c, a)] {
            assert!(
                (radial(p).length() - radius).abs() < 1e-9,
                "{label} {pipe:?}: off wall {p:?}"
            );
            self.max_sag = self.max_sag.max(radius - radial((p + q) * 0.5).length());
        }
    }

    fn check(&self, expected: f64, radius: f64, d: f64, label: &str) {
        // Allow the relative area change of moving the cylinder one
        // deflection radially, including the error at its clipped rim.
        assert!(
            (self.area - expected).abs() <= d * expected / radius,
            "{label}: triangle area {} vs {expected}",
            self.area
        );
        assert!(
            self.max_centroid <= d,
            "{label}: centroid deviation {} exceeds {d}",
            self.max_centroid
        );
        assert!(
            self.max_sag <= d,
            "{label}: chord sag {} exceeds {d}",
            self.max_sag
        );
    }
}

/// The larger branch used to mesh closed with nearly 9% excess branch
/// area. The smaller branch exposes long diagonals at the run's inner loop.
#[test]
fn resized_tee_mesh_tracks_both_exterior_walls_and_volume() {
    use remus_operations::tessellate::tessellate_solid_grouped_with_tolerance;

    // One selection per pipe covers each distinct pair of exterior
    // radii. Exercise the display default and the original 0.5 rad
    // branch witnesses at both resolutions.
    for fixture in FIXTURES {
        let standard = OUTER_DIAMETERS.into_iter().flat_map(|diameter| {
            [Place::RunLowerYNeg, Place::Branch]
                .map(|place| (place, diameter, remus_math::chord::DEFAULT_ANGULAR_TOL))
        });
        for (place, diameter, angular) in
            standard.chain([(Place::Branch, 50.0, 0.5), (Place::Branch, 28.0, 0.5)])
        {
            let radius = diameter * 0.5;
            let (mut topo, source) = load(fixture);
            let patch = patches(&topo, source)
                .into_iter()
                .find(|p| p.wall == Wall::Outer && p.place == place)
                .unwrap();
            let solid = resize_cylindrical_face(&mut topo, source, patch.face, radius).unwrap();
            let faces = solid_faces(&topo, solid).unwrap();
            let tee = Tee::SOURCE.resized(patch, radius);
            let (run_r, branch_r) = (tee.run_outer, tee.branch_outer);
            let run_area = 4.0 * PI * RUN_HALF * run_r - hidden_wall(run_r, branch_r);
            let branch_area = 2.0 * PI * BRANCH_TOP * branch_r - hidden_wall(branch_r, run_r);
            let volume = tee.volume();
            for d in [0.02, 0.005] {
                let label = format!("{fixture:?} {place:?} Ø{diameter} d={d} angle={angular}");
                let (mesh, offsets) =
                    tessellate_solid_grouped_with_tolerance(&topo, solid, d, angular).unwrap();
                assert!(welded_mesh_quality(&mesh).is_watertight(), "{label}");
                assert_eq!(faces.len() + 1, offsets.len());
                let mut rim_chords = 0;
                let on_rim =
                    |p: Vec3| p.z() >= -1e-9 && (p.x().hypot(p.y()) - branch_r).abs() < 1e-9;
                let mut run = WallMesh::default();
                let mut branch = WallMesh::default();
                let mut signed = 0.0;
                for (&face, range) in faces.iter().zip(offsets.windows(2)) {
                    let surface = topo.face(face).unwrap().surface();
                    let indices = &mesh.indices[range[0] as usize..range[1] as usize];
                    for tri in indices.chunks_exact(3) {
                        let [a, b, c] = [0, 1, 2]
                            .map(|i| mesh.positions[tri[i] as usize] - Point3::new(0.0, 0.0, 0.0));
                        signed += a.dot(b.cross(c)) / 6.0;
                        let FaceSurface::Cylinder(cyl) = surface else {
                            continue;
                        };
                        if (cyl.radius() - BORE).abs() < 1e-9 {
                            continue;
                        }
                        if cyl.axis().x().abs() > 1.0 - 1e-9 {
                            run.add([a, b, c], Pipe::Run, run_r, &label);
                            for (p, q) in [(a, b), (b, c), (c, a)] {
                                // A straight ruling at z=0 borders a foot, not the branch wall.
                                if on_rim(p) && on_rim(q) && p.z().max(q.z()) > 1e-9 {
                                    let distance = saddle_deviation((p + q) * 0.5, run_r, branch_r);
                                    assert!(
                                        distance <= d,
                                        "{label}: saddle deviation {distance} exceeds {d}"
                                    );
                                    rim_chords += 1;
                                }
                            }
                        } else {
                            assert!(cyl.axis().z().abs() > 1.0 - 1e-9);
                            branch.add([a, b, c], Pipe::Branch, branch_r, &label);
                        }
                    }
                }
                assert!(rim_chords > 0, "{label}: missing saddle chords");
                run.check(run_area, run_r, d, &format!("{label} run"));
                branch.check(branch_area, branch_r, d, &format!("{label} branch"));
                // One deflection over the exposed exterior walls, using
                // their analytic areas so an inflated mesh cannot relax it.
                assert!(
                    (signed - volume).abs() <= d * (run_area + branch_area),
                    "{label}: signed mesh volume {signed} vs {volume}"
                );
            }
        }
    }
}
