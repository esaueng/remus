//! Regression (#1742): two parallel r20 h30 cylinders must fuse exactly for
//! every axis separation below 2r, through both the pairwise boolean and
//! `fuse_solids` (wasm `fuseAll`), with the caps coplanar or offset.
//!
//! From 39 mm apart (an overlap of 1 mm or less) each cylinder wall meets
//! the other's cap in a circle that enters the cap for only a short lens arc
//! (26° at 39 mm, 8° at 39.9 mm). Phase FF's sampled graze test saw too few
//! in-face samples on it and dropped it as a tangency, so the caps were never
//! split and the exact pipeline refused the fuse.
//!
//! Every case is checked against the closed-form union volume
//! `2·π·r²·h − lens(d)·(h − dz)`, by exact integration and by tessellation,
//! with the second axis placed along +x and off-axis (so no sample lines up
//! with the lens by symmetry).
//!
//! B288: with the second cylinder raised, the exact Cut returned the blank
//! untouched for many overlaps up to 0.2 mm (r5) and 0.34 mm (r20). The
//! dropped circles left a closed, valid blank that every structural gate
//! passed, so no retry ran. Phase FF now hands the gate the points beside
//! each crossing it certified, the gate classifies them in the operands and
//! the result, and the contradicted blank goes to the thin cap-lens retry;
//! the retry's section builder reads a cap's material on its rim's arcs
//! instead of a chord polygon whose sagitta hid the lens wherever the tool
//! did not stand on the rim's seam. The second half of this file holds every
//! entry point to the lens itself, in every direction.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::make_cylinder;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const R: f64 = 20.0;
const H: f64 = 30.0;
const SEPARATIONS: [f64; 4] = [38.5, 39.0, 39.5, 39.9];
const CAP_OFFSETS: [f64; 2] = [0.0, 2.0];
/// Directions of the second axis from the first, in degrees.
const DIRECTIONS: [f64; 2] = [0.0, 37.0];

/// Area common to two discs of radius `r` with centres `d` apart.
fn lens(r: f64, d: f64) -> f64 {
    2.0 * r * r * (d / (2.0 * r)).acos() - 0.5 * d * (4.0 * r * r - d * d).sqrt()
}

fn expected_volume(d: f64, dz: f64) -> f64 {
    2.0 * std::f64::consts::PI * R * R * H - lens(R, d) * (H - dz)
}

fn operands(topo: &mut Topology, d: f64, dz: f64, degrees: f64) -> (SolidId, SolidId) {
    let a = make_cylinder(topo, R, H).unwrap();
    let b = make_cylinder(topo, R, H).unwrap();
    let (s, c) = degrees.to_radians().sin_cos();
    transform_solid(topo, b, &Mat4::translation(d * c, d * s, dz)).unwrap();
    (a, b)
}

fn check(topo: &Topology, solid: SolidId, what: &str, expected: f64) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{what}: {:?}", report.issues);
    let faces = remus_topology::explorer::solid_faces(topo, solid).unwrap();
    let cylinders = faces
        .iter()
        .filter(|f| matches!(topo.face(**f).unwrap().surface(), FaceSurface::Cylinder(_)))
        .count();
    assert!(
        cylinders >= 2 && faces.len() < 20,
        "{what}: not an analytic result ({} faces, {cylinders} cylindrical)",
        faces.len()
    );
    let exact = mass_properties(topo, solid).unwrap().mass;
    let tessellated = solid_volume(topo, solid, 1e-3).unwrap();
    for (label, value) in [("exact", exact), ("tessellated", tessellated)] {
        let rel = ((value - expected) / expected).abs();
        assert!(
            rel < 1e-6,
            "{what}: {label} volume {value}, expected {expected} (rel {rel:.2e})"
        );
    }
}

type Fuse =
    fn(&mut Topology, SolidId, SolidId) -> Result<SolidId, remus_operations::OperationsError>;

fn each_case(run: Fuse, entry: &str) {
    for degrees in DIRECTIONS {
        for d in SEPARATIONS {
            for dz in CAP_OFFSETS {
                let mut topo = Topology::new();
                let (a, b) = operands(&mut topo, d, dz, degrees);
                let what = format!("{entry} d={d} dz={dz} at {degrees}°");
                let fused = run(&mut topo, a, b).unwrap_or_else(|e| panic!("{what} refused: {e}"));
                check(&topo, fused, &what, expected_volume(d, dz));
            }
        }
    }
}

#[test]
fn pairwise_fuse_of_parallel_cylinders_with_thin_lens_is_exact() {
    each_case(|topo, a, b| boolean(topo, BooleanOp::Fuse, a, b), "fuse");
}

#[test]
fn fuse_solids_of_parallel_cylinders_with_thin_lens_is_exact() {
    each_case(|topo, a, b| fuse_solids(topo, &[a, b]), "fuse_solids");
}

/// The former mesh-fallback fixture of `fallback_policy.rs` and the batch
/// contract tests: two r5 h10 cylinders whose walls overlap by 1e-3, caps
/// flush or the second raised 3. Its lens is about 1e-6 of either volume, so
/// the result is held to the lens itself: the volume each Boolean removes
/// (or keeps, for the intersection) by exact integration against the closed
/// form, and the lens's middle classified on the right side.
#[test]
fn former_near_tangent_fallback_fixture_is_exact_and_right() {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    use remus_math::vec::Point3;
    use remus_operations::boolean::{BooleanOptions, compound_cut};

    const RADIUS: f64 = 5.0;
    const HEIGHT: f64 = 10.0;
    const D: f64 = 9.999;
    for dz in [0.0, 3.0] {
        let lens_volume = lens(RADIUS, D) * (HEIGHT - dz);
        let middle = Point3::new(D / 2.0, 0.0, dz + 0.5 * (HEIGHT - dz));
        for op in ["fuse", "cut", "intersect", "fuse_solids", "compound_cut"] {
            let what = format!("{op} dz={dz}");
            let mut topo = Topology::new();
            let a = make_cylinder(&mut topo, RADIUS, HEIGHT).unwrap();
            let b = make_cylinder(&mut topo, RADIUS, HEIGHT).unwrap();
            transform_solid(&mut topo, b, &Mat4::translation(D, 0.0, dz)).unwrap();
            let operand = mass_properties(&topo, a).unwrap().mass;
            let result = match op {
                "fuse" => boolean(&mut topo, BooleanOp::Fuse, a, b),
                "cut" => boolean(&mut topo, BooleanOp::Cut, a, b),
                "intersect" => boolean(&mut topo, BooleanOp::Intersect, a, b),
                "fuse_solids" => fuse_solids(&mut topo, &[a, b]),
                _ => compound_cut(&mut topo, a, &[b], BooleanOptions::default()),
            }
            .unwrap_or_else(|e| panic!("{what} refused: {e}"));
            let report = validate_solid(&topo, result).unwrap();
            assert!(report.is_valid(), "{what}: {:?}", report.issues);
            let volume = mass_properties(&topo, result).unwrap().mass;
            let (lens_seen, middle_inside) = match op {
                "fuse" | "fuse_solids" => (2.0 * operand - volume, true),
                "intersect" => (volume, true),
                _ => (operand - volume, false),
            };
            assert!(
                ((lens_seen - lens_volume) / lens_volume).abs() < 1e-6,
                "{what}: lens volume {lens_seen:e}, expected {lens_volume:e}"
            );
            let side = classify_point(&topo, result, middle, &ClassifyOptions::default()).unwrap();
            let wanted = if middle_inside {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            assert_eq!(side, wanted, "{what}: the lens's middle");
        }
    }
}

/// What the exact pipeline did on `main` before the thin cap-lens retry, for
/// a case of [`sweep_subset`]. Documentation only: the test holds the branch
/// to an exact, clean, right result either way.
#[derive(Clone, Copy, Debug)]
enum Main {
    /// Exact there too: the retry never runs, so the result is main's own.
    Exact,
    /// Refused there: the retry builds it.
    Refused,
}

/// Two parallel cylinders of radius `r` (height 10 for r5, 30 for r20),
/// axes `2r - overlap` apart along x, the second raised `dz`.
fn overlap_pair(topo: &mut Topology, r: f64, dz: f64, overlap: f64) -> (SolidId, SolidId, f64) {
    let height = if r < 10.0 { 10.0 } else { 30.0 };
    let a = make_cylinder(topo, r, height).unwrap();
    let b = make_cylinder(topo, r, height).unwrap();
    transform_solid(topo, b, &Mat4::translation(2.0 * r - overlap, 0.0, dz)).unwrap();
    (a, b, height)
}

fn run_op(
    topo: &mut Topology,
    op: &str,
    a: SolidId,
    b: SolidId,
) -> Result<SolidId, remus_operations::OperationsError> {
    use remus_operations::boolean::{BooleanOptions, compound_cut};
    match op {
        "fuse" => boolean(topo, BooleanOp::Fuse, a, b),
        "cut" => boolean(topo, BooleanOp::Cut, a, b),
        "intersect" => boolean(topo, BooleanOp::Intersect, a, b),
        "fuse_solids" => fuse_solids(topo, &[a, b]),
        "compound_cut" => compound_cut(topo, a, &[b], BooleanOptions::default()),
        _ => unreachable!("{op}"),
    }
}

/// The lens volume an `op` result accounts for: removed by a fuse or a cut,
/// kept by an intersection.
fn lens_seen(op: &str, operand: f64, volume: f64) -> f64 {
    match op {
        "fuse" | "fuse_solids" => 2.0 * operand - volume,
        "intersect" => volume,
        _ => operand - volume,
    }
}

/// Review of the depth gate (#1770): with the thin cap-lens keep applied on
/// every run, r5 walls overlapping by just over its depth (1.01e-5, 2e-5),
/// the second raised 3, were refused for the Cut. The keep became a retry
/// after a failed run, and what `main` then returned "exactly" was the blank
/// (B288): its lens, ~1e-9 of the volume, is under what a total volume shows.
/// The result is held to the lens itself.
#[test]
fn cut_just_past_the_depth_gate_removes_its_lens() {
    for overlap in [1.01e-5, 2e-5] {
        for op in ["cut", "compound_cut"] {
            let case = LensCase {
                r: 5.0,
                dz: 3.0,
                overlap,
                degrees: 0.0,
            };
            let what = format!("{op} overlap={overlap:e}");
            let mut topo = Topology::new();
            let (a, b) = case.operands(&mut topo);
            let operand = mass_properties(&topo, a).unwrap().mass;
            let result = run_op(&mut topo, op, a, b).unwrap_or_else(|e| panic!("{what}: {e}"));
            let report = validate_solid(&topo, result).unwrap();
            assert!(report.issues.is_empty(), "{what}: {:?}", report.issues);
            case.check(&topo, result, op, operand, &what);
        }
    }
}

/// A representative subset of the main-vs-branch sweep in PR #1770 (radius,
/// cap offset, wall overlap, operation, what `main` did): every case where
/// the branch is exact and its lens volume matches the closed form, at
/// overlaps either side of the depth gate up to 1.5 mm. Each must be exact,
/// carry no validation issue, and account for its lens to 1e-6.
fn sweep_subset() -> Vec<(f64, f64, f64, &'static str, Main)> {
    vec![
        (5.0, 0.0, 1e-4, "fuse", Main::Refused),
        (5.0, 0.0, 1e-4, "cut", Main::Refused),
        (5.0, 0.0, 1e-4, "intersect", Main::Refused),
        (5.0, 0.0, 1e-4, "fuse_solids", Main::Exact),
        (5.0, 0.0, 1e-4, "compound_cut", Main::Refused),
        (5.0, 0.0, 1e-3, "fuse", Main::Refused),
        (5.0, 0.0, 1e-3, "cut", Main::Refused),
        (5.0, 0.0, 1e-3, "intersect", Main::Refused),
        (5.0, 0.0, 1e-3, "fuse_solids", Main::Exact),
        (5.0, 0.0, 1e-3, "compound_cut", Main::Refused),
        (5.0, 0.0, grid(26), "fuse", Main::Refused),
        (5.0, 0.0, grid(26), "cut", Main::Refused),
        (5.0, 0.0, grid(26), "intersect", Main::Refused),
        (5.0, 0.0, grid(26), "fuse_solids", Main::Exact),
        (5.0, 0.0, grid(26), "compound_cut", Main::Refused),
        (5.0, 0.0, 1.0, "fuse", Main::Exact),
        (5.0, 0.0, 1.0, "cut", Main::Exact),
        (5.0, 0.0, 1.0, "intersect", Main::Exact),
        (5.0, 0.0, 1.0, "fuse_solids", Main::Exact),
        (5.0, 0.0, 1.0, "compound_cut", Main::Exact),
        (5.0, 0.0, 1.5, "fuse", Main::Exact),
        (5.0, 0.0, 1.5, "cut", Main::Exact),
        (5.0, 0.0, 1.5, "intersect", Main::Exact),
        (5.0, 0.0, 1.5, "fuse_solids", Main::Exact),
        (5.0, 0.0, 1.5, "compound_cut", Main::Exact),
        (5.0, 3.0, 1e-4, "fuse", Main::Refused),
        (5.0, 3.0, 1e-4, "intersect", Main::Refused),
        (5.0, 3.0, 1e-4, "fuse_solids", Main::Refused),
        (5.0, 3.0, 1e-3, "fuse", Main::Refused),
        (5.0, 3.0, 1e-3, "cut", Main::Refused),
        (5.0, 3.0, 1e-3, "intersect", Main::Refused),
        (5.0, 3.0, 1e-3, "fuse_solids", Main::Refused),
        (5.0, 3.0, 1e-3, "compound_cut", Main::Refused),
        (5.0, 3.0, grid(26), "fuse", Main::Refused),
        (5.0, 3.0, grid(26), "cut", Main::Refused),
        (5.0, 3.0, grid(26), "intersect", Main::Refused),
        (5.0, 3.0, grid(26), "fuse_solids", Main::Refused),
        (5.0, 3.0, grid(26), "compound_cut", Main::Refused),
        (5.0, 3.0, 1.0, "fuse", Main::Exact),
        (5.0, 3.0, 1.0, "cut", Main::Exact),
        (5.0, 3.0, 1.0, "intersect", Main::Exact),
        (5.0, 3.0, 1.0, "fuse_solids", Main::Exact),
        (5.0, 3.0, 1.0, "compound_cut", Main::Exact),
        (5.0, 3.0, 1.5, "fuse", Main::Exact),
        (5.0, 3.0, 1.5, "cut", Main::Exact),
        (5.0, 3.0, 1.5, "intersect", Main::Exact),
        (5.0, 3.0, 1.5, "fuse_solids", Main::Exact),
        (5.0, 3.0, 1.5, "compound_cut", Main::Exact),
        (20.0, 0.0, 1e-4, "fuse_solids", Main::Exact),
        (20.0, 0.0, 1e-3, "fuse", Main::Refused),
        (20.0, 0.0, 1e-3, "cut", Main::Refused),
        (20.0, 0.0, 1e-3, "intersect", Main::Refused),
        (20.0, 0.0, 1e-3, "fuse_solids", Main::Exact),
        (20.0, 0.0, 1e-3, "compound_cut", Main::Refused),
        (20.0, 0.0, grid(26), "fuse", Main::Refused),
        (20.0, 0.0, grid(26), "cut", Main::Refused),
        (20.0, 0.0, grid(26), "intersect", Main::Refused),
        (20.0, 0.0, grid(26), "fuse_solids", Main::Exact),
        (20.0, 0.0, grid(26), "compound_cut", Main::Refused),
        (20.0, 0.0, 1.0, "fuse", Main::Refused),
        (20.0, 0.0, 1.0, "cut", Main::Refused),
        (20.0, 0.0, 1.0, "intersect", Main::Refused),
        (20.0, 0.0, 1.0, "fuse_solids", Main::Exact),
        (20.0, 0.0, 1.0, "compound_cut", Main::Refused),
        (20.0, 0.0, 1.5, "fuse", Main::Exact),
        (20.0, 0.0, 1.5, "cut", Main::Exact),
        (20.0, 0.0, 1.5, "intersect", Main::Exact),
        (20.0, 0.0, 1.5, "fuse_solids", Main::Exact),
        (20.0, 0.0, 1.5, "compound_cut", Main::Exact),
        (20.0, 3.0, 1e-3, "fuse", Main::Refused),
        (20.0, 3.0, 1e-3, "intersect", Main::Refused),
        (20.0, 3.0, 1e-3, "fuse_solids", Main::Refused),
        (20.0, 3.0, grid(26), "fuse", Main::Refused),
        (20.0, 3.0, grid(26), "intersect", Main::Refused),
        (20.0, 3.0, grid(26), "fuse_solids", Main::Refused),
        (20.0, 3.0, 1.0, "fuse", Main::Refused),
        (20.0, 3.0, 1.0, "cut", Main::Refused),
        (20.0, 3.0, 1.0, "intersect", Main::Refused),
        (20.0, 3.0, 1.0, "fuse_solids", Main::Refused),
        (20.0, 3.0, 1.0, "compound_cut", Main::Refused),
        (20.0, 3.0, 1.5, "fuse", Main::Exact),
        (20.0, 3.0, 1.5, "cut", Main::Exact),
        (20.0, 3.0, 1.5, "intersect", Main::Exact),
        (20.0, 3.0, 1.5, "fuse_solids", Main::Exact),
        (20.0, 3.0, 1.5, "compound_cut", Main::Exact),
    ]
}

/// Overlap `k` of the sweep's log grid, `10^(-7 + 7k/30)` mm, bit for bit.
fn grid(k: u32) -> f64 {
    10f64.powf(-7.0 + 7.0 * f64::from(k) / 30.0)
}

#[test]
fn sweep_subset_is_exact_clean_and_right() {
    for (r, dz, overlap, op, main) in sweep_subset() {
        let what = format!("{op} r={r} dz={dz} overlap={overlap:e} (main: {main:?})");
        let mut topo = Topology::new();
        let (a, b, height) = overlap_pair(&mut topo, r, dz, overlap);
        let operand = mass_properties(&topo, a).unwrap().mass;
        let result = run_op(&mut topo, op, a, b).unwrap_or_else(|e| panic!("{what}: {e}"));
        let report = validate_solid(&topo, result).unwrap();
        assert!(report.issues.is_empty(), "{what}: {:?}", report.issues);
        let lens_volume = lens(r, 2.0 * r - overlap) * (height - dz);
        let seen = lens_seen(op, operand, mass_properties(&topo, result).unwrap().mass);
        assert!(
            ((seen - lens_volume) / lens_volume).abs() < 1e-6,
            "{what}: lens volume {seen:e}, expected {lens_volume:e}"
        );
    }
}

/// Two parallel cylinders of radius `r` (height 10 for r5 and below, 30 for
/// r20), axes `2r − overlap` apart in direction `degrees` from +x, the
/// second raised `dz`.
#[derive(Clone, Copy, Debug)]
struct LensCase {
    r: f64,
    dz: f64,
    overlap: f64,
    degrees: f64,
}

impl LensCase {
    fn height(&self) -> f64 {
        if self.r < 10.0 { 10.0 } else { 30.0 }
    }

    fn separation(&self) -> f64 {
        2.0 * self.r - self.overlap
    }

    fn operands(&self, topo: &mut Topology) -> (SolidId, SolidId) {
        let a = make_cylinder(topo, self.r, self.height()).unwrap();
        let b = make_cylinder(topo, self.r, self.height()).unwrap();
        let (s, c) = self.degrees.to_radians().sin_cos();
        let d = self.separation();
        transform_solid(topo, b, &Mat4::translation(d * c, d * s, self.dz)).unwrap();
        (a, b)
    }

    /// The middle of the lens both cylinders hold: halfway between the axes
    /// and halfway up the heights they share, `overlap / 2` inside each wall.
    fn lens_middle(&self) -> remus_math::vec::Point3 {
        let (s, c) = self.degrees.to_radians().sin_cos();
        let half = 0.5 * self.separation();
        remus_math::vec::Point3::new(half * c, half * s, 0.5 * (self.dz + self.height()))
    }

    fn lens_volume(&self) -> f64 {
        lens(self.r, self.separation()) * (self.height() - self.dz)
    }

    /// Holds a result of `op` to the lens: its middle on the right side by
    /// the analytic ray cast (the proof a cut happened: a blank returned
    /// whole holds material there), the volume the lens accounts for to 1e-6
    /// of itself plus what the operand's volume resolves, an analytic census
    /// and a closed mesh.
    fn check(&self, topo: &Topology, result: SolidId, op: &str, operand: f64, what: &str) {
        use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};

        let side = classify_point(
            topo,
            result,
            self.lens_middle(),
            &ClassifyOptions::default(),
        )
        .unwrap();
        let wanted = match op {
            "cut" | "compound_cut" => PointClassification::Outside,
            _ => PointClassification::Inside,
        };
        assert_eq!(side, wanted, "{what}: the lens's middle");

        let lens_volume = self.lens_volume();
        let seen = lens_seen(op, operand, mass_properties(topo, result).unwrap().mass);
        assert!(
            (seen - lens_volume).abs() <= 1e-6 * lens_volume + 1e-12 * operand,
            "{what}: lens volume {seen:e}, expected {lens_volume:e}"
        );

        let faces = remus_topology::explorer::solid_faces(topo, result).unwrap();
        let cylinders = faces
            .iter()
            .filter(|f| matches!(topo.face(**f).unwrap().surface(), FaceSurface::Cylinder(_)))
            .count();
        assert!(
            cylinders >= 2
                && faces.len() < 20
                && faces.iter().all(|f| matches!(
                    topo.face(*f).unwrap().surface(),
                    FaceSurface::Cylinder(_) | FaceSurface::Plane { .. }
                )),
            "{what}: not an exact plane and cylinder result ({} faces, {cylinders} cylindrical)",
            faces.len()
        );

        let bounds = remus_operations::measure::solid_bounding_box(topo, result).unwrap();
        let deflection = 1e-3 * (bounds.max - bounds.min).length();
        let mesh = remus_operations::tessellate::tessellate_solid(topo, result, deflection)
            .unwrap_or_else(|e| panic!("{what}: mesh: {e}"));
        assert!(
            remus_operations::tessellate::welded_mesh_quality(&mesh).is_watertight(),
            "{what}: mesh is not watertight"
        );
    }
}

/// No validation error. The one warning allowed is the validator's reading
/// of a wall the cut unified across a stepped rim with its seam beside the
/// notch (the outer wire runs the seam both ways and the rim's arcs are
/// joined by rulings, not into a cycle): a valid face, which other bodies
/// built this way carry too (`regress_boss_resize_wall_contact.rs`).
fn assert_no_defect(topo: &Topology, solid: SolidId, what: &str) {
    use remus_operations::validate::Severity;

    let report = validate_solid(topo, solid).unwrap();
    assert!(
        report.issues.iter().all(|issue| {
            issue.severity == Severity::Warning
                && issue
                    .description
                    .contains("does not form closed or full-turn rim cycles")
        }),
        "{what}: {:?}",
        report.issues
    );
}

/// B288, found by the sweep in PR #1770: an exact Cut by a parallel cylinder
/// raised 3 returned the blank untouched at many overlaps up to 0.2 mm (r5)
/// and 0.34 mm (r20), losing up to 32 mm³. The cut was accepted on the first
/// exact run, so the thin cap-lens retry never saw it. Each case must now
/// build, carry no validation issue and remove its lens.
#[test]
fn raised_parallel_cut_removes_its_lens() {
    for (r, overlap) in [
        (5.0, 1e-4),
        (5.0, grid(18)),
        (5.0, grid(27)),
        (5.0, 0.2),
        (20.0, grid(28)),
        (20.0, 0.34),
    ] {
        for op in ["cut", "compound_cut"] {
            let case = LensCase {
                r,
                dz: 3.0,
                overlap,
                degrees: 0.0,
            };
            let what = format!("{op} r={r} overlap={overlap:e}");
            let mut topo = Topology::new();
            let (a, b) = case.operands(&mut topo);
            let operand = mass_properties(&topo, a).unwrap().mass;
            let result = run_op(&mut topo, op, a, b).unwrap_or_else(|e| panic!("{what}: {e}"));
            let report = validate_solid(&topo, result).unwrap();
            assert!(report.issues.is_empty(), "{what}: {:?}", report.issues);
            case.check(&topo, result, op, operand, &what);
            // The operands are the caller's still.
            for (solid, name) in [(a, "blank"), (b, "tool")] {
                let volume = mass_properties(&topo, solid).unwrap().mass;
                assert!(
                    ((volume - operand) / operand).abs() < 1e-12,
                    "{what}: the {name} changed"
                );
            }
        }
    }
}

/// The lens wherever the tool stands round the blank. A cap's rim was read
/// as a 96-chord polygon by the section builder, so a lens arc survived only
/// where it met a polygon vertex (the rim's seam, along +x) and was dropped
/// as "outside the cap" elsewhere, up to an overlap of 1.6e-3 on an r5 rim:
/// 37° and 181° fall between vertices, 1.875° on a chord's middle, 359.5°
/// puts the rim's seam inside the lens. Overlaps run from just past the
/// depth gate (`grid(9)`, 1.26e-5) to 0.13, all three operations.
#[test]
fn raised_parallel_booleans_account_for_their_lens_in_every_direction() {
    for r in [5.0, 20.0] {
        for degrees in [37.0, 1.875, 181.0, 359.5] {
            for k in [9, 12, 15, 18, 21, 24, 27] {
                for op in ["cut", "fuse", "intersect"] {
                    let case = LensCase {
                        r,
                        dz: 3.0,
                        overlap: grid(k),
                        degrees,
                    };
                    let what = format!("{op} r={r} at {degrees}° overlap=grid({k})");
                    let mut topo = Topology::new();
                    let (a, b) = case.operands(&mut topo);
                    let operand = mass_properties(&topo, a).unwrap().mass;
                    let result =
                        run_op(&mut topo, op, a, b).unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert_no_defect(&topo, result, &what);
                    case.check(&topo, result, op, operand, &what);
                }
            }
        }
    }
}

/// The entry points that return history with their result gate it
/// themselves, and none retried: each accepted the blank as the cut. The
/// entity-evolution, face-evolution and journaled booleans now build the
/// lens; the cellular one may refuse (its edge lineage is incomplete on this
/// pair at any overlap), and must then leave both operands as they were.
#[test]
fn history_returning_cuts_never_hand_back_the_blank() {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    use remus_operations::boolean::{
        boolean_regions, boolean_with_entity_evolution, boolean_with_evolution,
    };
    use remus_operations::journal_ops::boolean_journaled_with_operation;

    for (r, dz, overlap, degrees) in [
        (5.0, 3.0, 1e-4, 0.0),
        (5.0, 3.0, grid(15), 37.0),
        (20.0, 3.0, 0.34, 181.0),
        // 0.001 of height shared (review of #2288).
        (5.0, 9.999, 0.02, 0.0),
    ] {
        let case = LensCase {
            r,
            dz,
            overlap,
            degrees,
        };
        for op in [BooleanOp::Cut, BooleanOp::Fuse, BooleanOp::Intersect] {
            let name = match op {
                BooleanOp::Cut => "cut",
                BooleanOp::Fuse => "fuse",
                BooleanOp::Intersect => "intersect",
            };
            for entry in ["entity evolution", "face evolution", "journaled"] {
                let what =
                    format!("{entry} {name} r={r} dz={dz} overlap={overlap:e} at {degrees}°");
                let mut topo = Topology::new();
                let (a, b) = case.operands(&mut topo);
                let operand = mass_properties(&topo, a).unwrap().mass;
                let result = match entry {
                    "entity evolution" => {
                        boolean_with_entity_evolution(&mut topo, op, a, b).map(|(solid, _)| solid)
                    }
                    "face evolution" => {
                        boolean_with_evolution(&mut topo, op, a, b).map(|(solid, _)| solid)
                    }
                    _ => boolean_journaled_with_operation(&mut topo, op, a, b)
                        .map(|journaled| journaled.solid),
                }
                .unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_no_defect(&topo, result, &what);
                case.check(&topo, result, name, operand, &what);
            }
        }

        let what = format!("cellular cut r={r} dz={dz} overlap={overlap:e} at {degrees}°");
        let mut topo = Topology::new();
        let (a, b) = case.operands(&mut topo);
        let operand = mass_properties(&topo, a).unwrap().mass;
        match boolean_regions(&mut topo, BooleanOp::Cut, a, b) {
            Ok(result) => {
                for region in &result.regions {
                    let side = classify_point(
                        &topo,
                        region.solid,
                        case.lens_middle(),
                        &ClassifyOptions::default(),
                    )
                    .unwrap();
                    assert_eq!(
                        side,
                        PointClassification::Outside,
                        "{what}: the lens's middle"
                    );
                }
            }
            Err(_) => {
                for (solid, name) in [(a, "blank"), (b, "tool")] {
                    let volume = mass_properties(&topo, solid).unwrap().mass;
                    assert!(
                        ((volume - operand) / operand).abs() < 1e-12,
                        "{what}: the {name} changed under a refusal"
                    );
                    assert!(validate_solid(&topo, solid).unwrap().issues.is_empty());
                }
            }
        }
    }
}

/// Review of #2288: the tool raised until the cylinders share only a thin
/// slab of height. The points the result is held to beside a certified
/// crossing first stood half the lens's clearance off the cap's plane (0.005
/// for walls overlapping by 0.02), past the 0.001 both cylinders hold, so
/// none lay in both and the cut came back as the blank again. They are now
/// read on a ladder toward the crossing. Shared heights run from 0.5 down to
/// 3e-6 (the re-check of #2288: the ladder first stopped at a step of 4e-6,
/// and cuts sharing 5e-6 and less came back as the blank); every cut, fuse
/// and intersection is held to the lens.
#[test]
fn raised_parallel_booleans_account_for_a_lens_thinner_than_its_width() {
    for (r, overlap, shared, degrees) in [
        (5.0, 0.02, 0.5, 0.0),
        (5.0, 0.02, 1e-2, 37.0),
        (5.0, 0.02, 1e-3, 0.0),
        (5.0, 0.2, 1e-3, 181.0),
        (5.0, 0.2, 1e-4, 0.0),
        (5.0, 1e-3, 1e-3, 1.875),
        (5.0, 0.02, 1e-5, 0.0),
        (5.0, 0.02, 5e-6, 0.0),
        (5.0, 0.02, 3e-6, 0.0),
        (20.0, 0.34, 1e-3, 37.0),
    ] {
        for op in ["cut", "compound_cut", "fuse", "intersect"] {
            let mut case = LensCase {
                r,
                dz: 0.0,
                overlap,
                degrees,
            };
            case.dz = case.height() - shared;
            let what = format!("{op} r={r} overlap={overlap:e} sharing {shared:e} at {degrees}°");
            let mut topo = Topology::new();
            let (a, b) = case.operands(&mut topo);
            let operand = mass_properties(&topo, a).unwrap().mass;
            let result = run_op(&mut topo, op, a, b).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_no_defect(&topo, result, &what);
            case.check(&topo, result, op, operand, &what);
        }
    }
}

/// The re-checks of #2288: the cylinders sharing a slab a few tolerances
/// thick, down to 2.5e-7, just over the 2.25 tolerances the ladder's last
/// step (1.25 tolerances, read with a band of one) decides. A slab of two
/// tolerances or less holds no point a tolerance clear of both its faces,
/// and analytic vertices weld at one tolerance, so thinner is contact. Each
/// entry point builds the lens or refuses with both operands as they were;
/// none hands back the blank as the cut, an operand as the union, or a body
/// without the lens as the intersection.
#[test]
fn a_slab_a_few_tolerances_thick_is_built_or_refused() {
    use remus_operations::boolean::{boolean_with_entity_evolution, boolean_with_evolution};
    use remus_operations::journal_ops::boolean_journaled_with_operation;

    for (r, overlap, degrees) in [(5.0, 0.02, 0.0), (5.0, 0.2, 181.0), (20.0, 0.34, 37.0)] {
        for shared in [2e-6, 1e-6, 6e-7, 3e-7, 2.5e-7] {
            let mut case = LensCase {
                r,
                dz: 0.0,
                overlap,
                degrees,
            };
            case.dz = case.height() - shared;
            for op in ["cut", "fuse", "intersect"] {
                for entry in [
                    "boolean",
                    "compound",
                    "entity evolution",
                    "face evolution",
                    "journaled",
                ] {
                    let what = format!(
                        "{entry} {op} r={r} overlap={overlap:e} sharing {shared:e} at {degrees}°"
                    );
                    let kind = match op {
                        "cut" => BooleanOp::Cut,
                        "fuse" => BooleanOp::Fuse,
                        _ => BooleanOp::Intersect,
                    };
                    let mut topo = Topology::new();
                    let (a, b) = case.operands(&mut topo);
                    let operand = mass_properties(&topo, a).unwrap().mass;
                    let result = match (entry, op) {
                        ("boolean", _) => run_op(&mut topo, op, a, b),
                        ("compound", "cut") => run_op(&mut topo, "compound_cut", a, b),
                        ("compound", "fuse") => run_op(&mut topo, "fuse_solids", a, b),
                        ("compound", _) => continue,
                        ("entity evolution", _) => {
                            boolean_with_entity_evolution(&mut topo, kind, a, b)
                                .map(|(solid, _)| solid)
                        }
                        ("face evolution", _) => {
                            boolean_with_evolution(&mut topo, kind, a, b).map(|(solid, _)| solid)
                        }
                        _ => boolean_journaled_with_operation(&mut topo, kind, a, b)
                            .map(|journaled| journaled.solid),
                    };
                    match result {
                        Ok(result) => {
                            let lens_volume = case.lens_volume();
                            let seen = lens_seen(
                                op,
                                operand,
                                mass_properties(&topo, result).unwrap().mass,
                            );
                            assert!(
                                (seen - lens_volume).abs() <= 0.25 * lens_volume,
                                "{what}: lens volume {seen:e}, expected {lens_volume:e}"
                            );
                            assert_no_defect(&topo, result, &what);
                        }
                        Err(_) => {
                            for (solid, name) in [(a, "blank"), (b, "tool")] {
                                let volume = mass_properties(&topo, solid).unwrap().mass;
                                assert!(
                                    ((volume - operand) / operand).abs() < 1e-12,
                                    "{what}: the {name} changed under a refusal"
                                );
                                assert!(validate_solid(&topo, solid).unwrap().issues.is_empty());
                            }
                        }
                    }
                }
            }
        }
    }
}
