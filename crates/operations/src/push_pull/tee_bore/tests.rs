//! Bore resize qualification on both #2456 fixtures. Check the regression
//! diameters and clearance cases on every patch against the cap wires,
//! frame, analytic clearance and independent volume. Also check sampled
//! containment, the branch bore wider than the run's exterior that would open
//! an outlet on the run's axis plane, near-contact targets, buried ends,
//! floored and upside-down bores, and the refusals: displaced axes, blends,
//! underside feet, exterior faces, foreign faces and cavities.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_math::mat::Mat4;
use remus_topology::edge::EdgeCurve;

use super::*;
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::make_cylinder;
use crate::transform::transform_solid;

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// The two #2456 fixtures: the Remus export and the closed-form file.
const FIXTURES: [(&str, &str); 2] = [
    (
        "remus export",
        include_str!("../../../../io/tests/data/pipe-tee.step"),
    ),
    (
        "independent",
        include_str!("../../../../io/tests/data/pipe-tee-independent.step"),
    ),
];

/// The fixtures' exterior and bore radii, both pipes alike.
const OUTER: f64 = 15.0;
const BORE: f64 = 12.0;

/// The target diameters every fixture bore patch is qualified at.
const DIAMETERS: [f64; 5] = [20.0, 22.0, 26.0, 28.0, 30.0];

/// Simpson panels for the sliced overlap.
const PANELS: usize = 1 << 14;

/// The native tees' run spans `-HALF..HALF` along x, their branch `0..TOP`
/// along z.
const HALF: f64 = 50.0;
const TOP: f64 = 50.0;

fn load(text: &str) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let read = remus_io::step::read_step_structure(text, &mut topo).unwrap();
    assert_eq!(read.solids.len(), 1);
    (topo, read.solids[0])
}

/// The cylindrical faces of `solid` of `radius` whose axis is along `axis`.
fn cylinder_faces(topo: &Topology, solid: SolidId, radius: f64, axis: Vec3) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| match topo.face(face).unwrap().surface() {
            FaceSurface::Cylinder(cylinder) => {
                (cylinder.radius() - radius).abs() < 1e-9
                    && cylinder.axis().cross(axis).length() < 1e-9
            }
            _ => false,
        })
        .collect()
}

/// A cylinder of `radius` along x over `from..from + length`, its axis
/// through `(0, y, z)`.
fn along_x(
    topo: &mut Topology,
    radius: f64,
    from: f64,
    length: f64,
    (y, z): (f64, f64),
) -> SolidId {
    let solid = make_cylinder(topo, radius, length).unwrap();
    let placement = Mat4::translation(from, y, z) * Mat4::rotation_y(FRAC_PI_2);
    transform_solid(topo, solid, &placement).unwrap();
    solid
}

/// A cylinder of `radius` along z over `from..to`, its axis through
/// `(x, y)`, its seam facing +y.
fn along_z(topo: &mut Topology, radius: f64, from: f64, to: f64, (x, y): (f64, f64)) -> SolidId {
    let solid = make_cylinder(topo, radius, to - from).unwrap();
    let placement = Mat4::translation(x, y, from) * Mat4::rotation_z(FRAC_PI_2);
    transform_solid(topo, solid, &placement).unwrap();
    solid
}

fn fuse(topo: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    boolean(topo, BooleanOp::Fuse, a, b).unwrap()
}

fn cut(topo: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    boolean(topo, BooleanOp::Cut, a, b).unwrap()
}

/// Where a native tee's bores lie: the run bore's axis through `(0, y, z)`,
/// the branch bore's through `(x, y)` from `branch_from` up.
#[derive(Clone, Copy)]
struct BoreAxes {
    run: (f64, f64),
    branch: (f64, f64),
    branch_from: f64,
}

const ON_AXIS: BoreAxes = BoreAxes {
    run: (0.0, 0.0),
    branch: (0.0, 0.0),
    branch_from: 0.0,
};

/// The tee of exterior radii `outer` (run, branch) by booleans, less bores of
/// radii `bore` (run, branch) placed by `axes`.
fn native_tee(topo: &mut Topology, outer: (f64, f64), bore: (f64, f64), axes: BoreAxes) -> SolidId {
    let run = along_x(topo, outer.0, -HALF, 2.0 * HALF, (0.0, 0.0));
    let branch = along_z(topo, outer.1, 0.0, TOP, (0.0, 0.0));
    let body = fuse(topo, run, branch);
    let run_bore = along_x(topo, bore.0, -HALF - 2.0, 2.0 * HALF + 4.0, axes.run);
    let body = cut(topo, body, run_bore);
    let branch_bore = along_z(topo, bore.1, axes.branch_from, TOP + 2.0, axes.branch);
    cut(topo, body, branch_bore)
}

/// The bore patches of `solid` of radii (run, branch): the run's first.
fn bore_patches(topo: &Topology, solid: SolidId, bore: (f64, f64)) -> (Vec<FaceId>, Vec<FaceId>) {
    let run = cylinder_faces(topo, solid, bore.0, X);
    let branch = cylinder_faces(topo, solid, bore.1, Z);
    assert!(!run.is_empty() && !branch.is_empty(), "bore patches");
    (run, branch)
}

fn plan(topo: &Topology, solid: SolidId, face: FaceId, radius: f64, label: &str) -> BorePlan {
    match qualify_bore_resize(topo, solid, face, radius).unwrap() {
        Ok(plan) => plan,
        Err(refusal) => panic!("{label}: refused {refusal:?}"),
    }
}

fn refusal(topo: &Topology, solid: SolidId, face: FaceId, radius: f64, label: &str) -> BoreRefusal {
    match qualify_bore_resize(topo, solid, face, radius).unwrap() {
        Ok(plan) => panic!("{label}: qualified {:?} {:?}", plan.target, plan.foot),
        Err(refusal) => refusal,
    }
}

// ---------------------------------------------------------------------------
// Independent oracles.

/// `2∫_{−m}^{m} √(m² − y²)√(M² − y²) dy`, the branch inside the run above the
/// run's axis plane, sliced across both axes by composite Simpson in
/// `y = m sin θ` (smooth, so no square-root endpoint).
fn overlap_by_slices(run: f64, branch: f64) -> f64 {
    let (m, big) = if run <= branch {
        (run, branch)
    } else {
        (branch, run)
    };
    let f = |theta: f64| {
        let y = m * theta.sin();
        2.0 * (m * theta.cos()) * (big * big - y * y).max(0.0).sqrt() * m * theta.cos()
    };
    let h = PI / PANELS as f64;
    let mut sum = f(-FRAC_PI_2) + f(FRAC_PI_2);
    for i in 1..PANELS {
        let theta = (i as f64).mul_add(h, -FRAC_PI_2);
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(theta);
    }
    sum * h / 3.0
}

/// The union of a run of radius `run` over `span` and a branch of radius
/// `branch` rising `rise` from the run's axis, by slices.
fn union_by_slices(radii: (f64, f64), span: f64, rise: f64) -> f64 {
    PI * (radii.0 * radii.0 * span + radii.1 * radii.1 * rise) - overlap_by_slices(radii.0, radii.1)
}

/// Whether `p` lies in the closed tee union of radii (run, branch): the run
/// over `|x| ≤ HALF`, the branch over `0 ≤ z ≤ TOP`.
fn in_union(radii: (f64, f64), p: Point3) -> bool {
    let (x, y, z) = (p.x(), p.y(), p.z());
    (x.abs() <= HALF && y.hypot(z) <= radii.0)
        || ((0.0..=TOP).contains(&z) && x.hypot(y) <= radii.1)
}

/// Points on the boundary of the bore `bore` (run, branch) clear of the caps
/// by `keep`: its run wall outside the branch bore, its branch wall above the
/// run's axis plane outside the run bore, and its floor where it has one.
fn bore_boundary(bore: (f64, f64), keep: f64) -> Vec<Point3> {
    let (r, s) = bore;
    let mut points = Vec::new();
    for i in 0..48 {
        let phi = f64::from(i) * PI / 24.0;
        let (sine, cosine) = phi.sin_cos();
        for j in -40..=40 {
            let x = f64::from(j) * (HALF - keep) / 40.0;
            let p = Point3::new(x, r * cosine, r * sine);
            if !(p.z() >= 0.0 && x.hypot(p.y()) < s) {
                points.push(p);
            }
        }
        for j in 0..=40 {
            let z = f64::from(j) * (TOP - keep) / 40.0;
            let p = Point3::new(s * cosine, s * sine, z);
            if p.y().hypot(z) >= r {
                points.push(p);
            }
        }
        if s > r {
            for j in 0..=20 {
                let rho = f64::from(j) * s / 20.0;
                let p = Point3::new(rho * cosine, rho * sine, 0.0);
                if p.y().abs() >= r {
                    points.push(p);
                }
            }
        }
    }
    points
}

/// Unit directions on a latitude–longitude grid, poles included.
fn directions() -> Vec<Vec3> {
    let mut out = vec![Z, -Z];
    for i in 1..12 {
        let polar = f64::from(i) * PI / 12.0;
        for j in 0..24 {
            let azimuth = f64::from(j) * PI / 12.0;
            out.push(Vec3::new(
                polar.sin() * azimuth.cos(),
                polar.sin() * azimuth.sin(),
                polar.cos(),
            ));
        }
    }
    out
}

/// The clearance of `bore` in `exterior` read without the module: every ball
/// about a sampled bore boundary point of radius just under the claimed
/// clearance stays in the exterior, and an explicit pair of points (one in
/// the bore, one outside the exterior) lies the claimed clearance apart.
fn assert_clearance_sampled(exterior: (f64, f64), bore: (f64, f64), label: &str) {
    let claimed = clearance(exterior, bore).least();
    assert!(claimed > 0.0, "{label}: {claimed}");
    let (big_r, big_s) = exterior;
    let (r, s) = bore;
    let inside = claimed * (1.0 - 1e-9);
    let dirs = directions();
    let mut probes = 0;
    for p in bore_boundary(bore, claimed + 1.0) {
        for &u in &dirs {
            let q = p + u * inside;
            assert!(in_union(exterior, q), "{label}: {p:?} + {u:?}·{inside}");
            probes += 1;
        }
    }
    assert!(probes > 100_000, "{label}: {probes}");

    // The witness: which clearance binds, and a pair that far apart.
    let tiny = 1e-9;
    let binds = |wall: f64| (claimed - wall).abs() <= 1e-12;
    let (p, q) = if binds(big_r - r) {
        (
            Point3::new(-HALF / 2.0, 0.0, -r),
            Point3::new(-HALF / 2.0, 0.0, -big_r - tiny),
        )
    } else if binds(big_s - s) {
        let z = f64::midpoint(TOP, big_r);
        (Point3::new(0.0, s, z), Point3::new(0.0, big_s + tiny, z))
    } else {
        (
            Point3::new(0.0, s, 0.0),
            Point3::new(0.0, big_r + tiny, -tiny),
        )
    };
    assert!(!in_union(exterior, q), "{label}: witness outside");
    assert!(
        ((p - q).length() - claimed).abs() <= 1e-6,
        "{label}: witness {} vs {claimed}",
        (p - q).length()
    );
}

// ---------------------------------------------------------------------------
// Cap invariants.

/// Points along `wire` in walk order.
fn wire_points(topo: &Topology, wire: WireId) -> Vec<Point3> {
    let mut points = Vec::new();
    for oriented in topo.wire(wire).unwrap().edges() {
        let data = topo.edge(oriented.edge()).unwrap();
        let start = topo.vertex(data.start()).unwrap().point();
        let end = topo.vertex(data.end()).unwrap().point();
        let (t0, t1) = data.strict_domain().unwrap();
        for i in 0..96 {
            let f = f64::from(i) / 96.0;
            let t = if oriented.is_forward() {
                t0 + (t1 - t0) * f
            } else {
                t1 - (t1 - t0) * f
            };
            points.push(data.curve().evaluate_with_endpoints(t, start, end));
        }
    }
    points
}

/// The signed area `wire` encloses about `normal` through `centre`.
fn signed_area(topo: &Topology, wire: WireId, centre: Point3, normal: Vec3) -> f64 {
    let e1 = if normal.cross(X).length() > 0.5 {
        normal.cross(X).normalize().unwrap()
    } else {
        normal.cross(Y).normalize().unwrap()
    };
    let e2 = normal.cross(e1);
    let flat: Vec<(f64, f64)> = wire_points(topo, wire)
        .into_iter()
        .map(|p| ((p - centre).dot(e1), (p - centre).dot(e2)))
        .collect();
    let mut twice = 0.0;
    for (i, a) in flat.iter().enumerate() {
        let b = flat[(i + 1) % flat.len()];
        twice += a.0 * b.1 - a.1 * b.0;
    }
    0.5 * twice
}

/// `cap` of the pipe along `axis`: every outer edge a circle of `outer`
/// about the axis at its level, every hole edge one of `bore`, the outer wire
/// running counterclockwise about the face's outward normal round `π outer²`
/// and the hole clockwise round `π bore²`.
fn assert_cap(
    topo: &Topology,
    plan: &BorePlan,
    cap: &CapWires,
    axis: Vec3,
    (outer, bore): (f64, f64),
    label: &str,
) {
    let centre = plan.centre + axis * cap.level;
    for (wire, radius) in [(cap.outer, outer), (cap.bore, bore)] {
        for oriented in topo.wire(wire).unwrap().edges() {
            let EdgeCurve::Circle(circle) = topo.edge(oriented.edge()).unwrap().curve() else {
                panic!("{label}: a cap edge is not a circle");
            };
            assert!((circle.radius() - radius).abs() < 1e-9, "{label}: radius");
            assert!(
                (circle.center() - centre).length() < 1e-7,
                "{label}: centre"
            );
            assert!(
                circle.normal().cross(axis).length() < 1e-9,
                "{label}: square"
            );
        }
    }
    let face = topo.face(cap.face).unwrap();
    let outward = face.effective_plane_normal().unwrap().normalize().unwrap();
    assert!(
        outward.dot(axis) * cap.level > 0.0,
        "{label}: faces away from the centre"
    );
    let outer_area = signed_area(topo, cap.outer, centre, outward);
    let bore_area = signed_area(topo, cap.bore, centre, outward);
    assert!(
        (outer_area / (PI * outer * outer) - 1.0).abs() < 1e-2,
        "{label}: outer wire {outer_area}"
    );
    assert!(
        (bore_area / (PI * bore * bore) + 1.0).abs() < 1e-2,
        "{label}: hole {bore_area}"
    );
}

// ---------------------------------------------------------------------------
// Fixtures.

/// What the fixtures' plan for `target` should be, by hand: the clearance
/// `min(R − r, S − s, R − s)` with `R = S = 15`, the foot from the radii.
fn fixture_expectation(target: (f64, f64)) -> Result<(f64, TargetFoot), BoreRefusal> {
    let (r, s) = target;
    if OUTER - r <= 0.0 {
        return Err(BoreRefusal::Wall {
            pipe: TeePipe::Run,
            clearance: OUTER - r,
        });
    }
    if OUTER - s <= 0.0 {
        return Err(BoreRefusal::Wall {
            pipe: TeePipe::Branch,
            clearance: OUTER - s,
        });
    }
    let foot = if r > s {
        TargetFoot::Buried
    } else if r < s {
        TargetFoot::Floor
    } else {
        TargetFoot::Junctions
    };
    Ok(((OUTER - r).min(OUTER - s), foot))
}

#[test]
fn fixture_bore_patches_qualify_by_analytic_clearance() {
    check_fixture_diameters(DIAMETERS, 40);
}

#[test]
fn original_bore_resize_matrix_qualifies() {
    // Keep in step with BORE_DIAMETERS in regress_pipe_tee_wall_resize.
    check_fixture_diameters([10.0, 20.0, 23.0, 25.0, 26.0], 50);
}

fn check_fixture_diameters(diameters: [f64; 5], expected_plans: usize) {
    let mut cases = 0;
    let mut qualified = 0;
    for (label, text) in FIXTURES {
        let (topo, solid) = load(text);
        let (run, branch) = bore_patches(&topo, solid, (BORE, BORE));
        assert_eq!(
            (run.len(), branch.len()),
            (4, 1),
            "{label}: five bore patches"
        );
        let all: Vec<FaceId> = {
            let mut all: Vec<FaceId> = run.iter().chain(&branch).copied().collect();
            all.sort();
            all
        };
        let mut first: Option<BorePlan> = None;
        for (&patch, pipe) in run
            .iter()
            .map(|p| (p, TeePipe::Run))
            .chain(branch.iter().map(|p| (p, TeePipe::Branch)))
        {
            for diameter in diameters {
                cases += 1;
                let radius = diameter / 2.0;
                let case = format!("{label} face {} to {diameter}", patch.index());
                let target = match pipe {
                    TeePipe::Run => (radius, BORE),
                    TeePipe::Branch => (BORE, radius),
                };
                let result = qualify_bore_resize(&topo, solid, patch, radius).unwrap();
                let (least, foot) = match fixture_expectation(target) {
                    Ok(expected) => expected,
                    Err(expected) => {
                        assert_eq!(result.err(), Some(expected), "{case}");
                        continue;
                    }
                };
                let plan = result.unwrap_or_else(|r| panic!("{case}: refused {r:?}"));
                qualified += 1;

                assert_eq!(plan.bore.selected, pipe, "{case}");
                assert_eq!(plan.source, (BORE, BORE), "{case}");
                assert_eq!(plan.target, target, "{case}");
                assert_eq!(plan.exterior_radii, (OUTER, OUTER), "{case}");
                assert_eq!(plan.foot, foot, "{case}");
                assert!((plan.clearance.least() - least).abs() < 1e-12, "{case}");
                assert_eq!(plan.removed, all, "{case}: every bore patch, nothing else");
                // The exterior is kept: the equal tee of the fixture, none of
                // whose faces is replaced; the margin is a few stated
                // tolerances, far below any wall here.
                assert_eq!(plan.exterior.concavity, Concavity::Boss, "{case}");
                assert_eq!(plan.exterior.order, RadiusOrder::Equal, "{case}");
                assert!(
                    plan.exterior
                        .run
                        .faces
                        .iter()
                        .chain(&plan.exterior.branch.faces)
                        .all(|face| plan.removed.binary_search(face).is_err()),
                    "{case}"
                );
                assert!(
                    plan.margin >= CONTACT_FACTOR * 1e-7 && plan.margin < 1e-3,
                    "{case}"
                );
                assert!(
                    plan.floors.is_empty() && plan.exterior_feet.is_empty(),
                    "{case}"
                );

                // The frame: the run along ±x, the branch up z, the junctions
                // across along ±y.
                assert!(plan.centre.x().abs() < 1e-9 && plan.centre.y().abs() < 1e-9);
                assert!(plan.centre.z().abs() < 1e-9, "{case}");
                assert!(plan.run_axis.cross(X).length() < 1e-12, "{case}");
                assert!((plan.branch_axis - Z).length() < 1e-12, "{case}");
                assert!((plan.across - plan.run_axis.cross(Z)).length() < 1e-12);

                // The caps: one at each end of the run, the top of the branch.
                let levels = (plan.run_caps[0].level, plan.run_caps[1].level);
                assert!(levels.0 < -OUTER && levels.1 > OUTER, "{case}: {levels:?}");
                assert!((levels.0 + levels.1).abs() < 1e-9, "{case}: symmetric run");
                assert!(plan.top.level > OUTER, "{case}");
                for cap in &plan.run_caps {
                    assert_cap(&topo, &plan, cap, plan.run_axis, (OUTER, BORE), &case);
                }
                assert_cap(
                    &topo,
                    &plan,
                    &plan.top,
                    plan.branch_axis,
                    (OUTER, BORE),
                    &case,
                );

                // The volume change against the independent slices.
                let span = levels.1 - levels.0;
                let expected = union_by_slices((BORE, BORE), span, plan.top.level)
                    - union_by_slices(target, span, plan.top.level);
                assert!(
                    (plan.volume_change - expected).abs()
                        <= 1e-9 * union_by_slices((OUTER, OUTER), span, plan.top.level),
                    "{case}: {} vs {expected}",
                    plan.volume_change
                );

                // Every patch reads the same tee.
                if let Some(first) = &first {
                    assert_eq!(plan.removed, first.removed, "{case}");
                    assert_eq!(plan.run_caps, first.run_caps, "{case}");
                    assert_eq!(plan.top, first.top, "{case}");
                    assert_eq!(plan.bore.junctions, first.bore.junctions, "{case}");
                } else {
                    // Read once per fixture: the caps and the formula give the
                    // source's measured volume.
                    let measured = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
                    let exterior = bore_volume((OUTER, OUTER), span, plan.top.level);
                    let oracle = exterior - bore_volume((BORE, BORE), span, plan.top.level);
                    assert!(
                        (measured - oracle).abs() <= 1e-6 * oracle,
                        "{label}: volume {measured} vs {oracle}"
                    );
                    first = Some(plan);
                }
            }
        }
    }
    assert_eq!(
        (cases, qualified),
        (50, expected_plans),
        "five patches, five diameters, two fixtures"
    );
}

#[test]
fn clearance_formula_holds_against_sampled_containment() {
    for (exterior, bore) in [
        ((15.0, 15.0), (10.0, 12.0)),
        ((15.0, 15.0), (14.0, 12.0)),
        ((15.0, 15.0), (12.0, 14.0)),
        ((15.0, 15.0), (12.0, 10.0)),
        ((12.0, 15.0), (9.0, 11.5)),
        ((12.0, 15.0), (9.0, 9.0)),
        ((12.0, 15.0), (11.0, 11.5)),
        ((20.0, 15.0), (9.0, 9.0)),
        ((20.0, 15.0), (18.0, 9.0)),
        ((20.0, 15.0), (9.0, 14.0)),
    ] {
        assert_clearance_sampled(exterior, bore, &format!("{exterior:?} {bore:?}"));
    }
}

#[test]
fn half_overlap_matches_the_slices() {
    for (run, branch) in [
        (12.0, 15.0),
        (15.0, 12.0),
        (15.0, 15.0),
        (12.0, 12.0 + 1e-6),
        (20.0, 3.0),
        (3.0, 20.0),
        (1.0, 1000.0),
    ] {
        let closed = half_overlap(run, branch);
        let slices = overlap_by_slices(run, branch);
        assert!(
            (closed - slices).abs() <= 1e-10 * slices,
            "{run} {branch}: {closed} vs {slices}"
        );
    }
    assert!((half_overlap(15.0, 15.0) - 8.0 * 15.0_f64.powi(3) / 3.0).abs() < 1e-9);
}

// ---------------------------------------------------------------------------
// Cross-pipe containment.

#[test]
fn branch_bore_past_the_run_exterior_would_open_the_axis_plane() {
    // A larger branch (exterior 12 run, 15 branch) with a 9 bore. The
    // branch's bore grown to 13 is below its own exterior (15) and the run's
    // bore below its own (12), yet wider than the run's exterior: its floor
    // would lie on the run's axis plane where the exterior's feet are.
    let outer = (12.0, 15.0);
    let mut topo = Topology::new();
    let solid = native_tee(&mut topo, outer, (9.0, 9.0), ON_AXIS);
    let (run, branch) = bore_patches(&topo, solid, (9.0, 9.0));

    // The outlet, read without the module: a point of the target bore just
    // above the plane and one just below it outside the exterior.
    let s = 13.0;
    assert!(
        s < outer.1 && 9.0 < outer.0,
        "each bore below its own exterior"
    );
    let above = Point3::new(0.0, 12.5, 1e-6);
    let below = Point3::new(0.0, 12.5, -1e-6);
    assert!(above.x().hypot(above.y()) < s && !in_union(outer, below));

    for &patch in &branch {
        let case = format!("face {}", patch.index());
        assert_eq!(
            refusal(&topo, solid, patch, s, &case),
            BoreRefusal::CrossPipe { clearance: -1.0 },
            "{case}"
        );
        // At and near contact with the run's exterior: within the tolerance,
        // and past it but within the contact margin.
        for near in [12.0, 12.0 - 1e-9, 12.0 - 1e-6] {
            assert!(
                matches!(
                    refusal(&topo, solid, patch, near, &case),
                    BoreRefusal::CrossPipe { clearance } if clearance < 1e-5
                ),
                "{case}: {near}"
            );
        }
        // Clear of it: the floor faces into the branch, the exterior's feet
        // away from it.
        let plan = plan(&topo, solid, patch, 11.5, &case);
        assert_eq!(plan.foot, TargetFoot::Floor, "{case}");
        assert_eq!(plan.order, RadiusOrder::BranchLarger, "{case}");
        assert!((plan.clearance.least() - 0.5).abs() < 1e-12, "{case}");
        assert!((plan.clearance.branch_on_run - 0.5).abs() < 1e-12, "{case}");
        assert!(!plan.exterior_feet.is_empty(), "{case}");
        for &foot in &plan.exterior_feet {
            let normal = topo.face(foot).unwrap().effective_plane_normal().unwrap();
            assert!(normal.normalize().unwrap().dot(plan.branch_axis) < -1.0 + 1e-12);
        }
        assert_clearance_sampled(outer, plan.target, &case);
    }

    // The run's bore against its own wall: a hair under it is near contact.
    for &patch in &run {
        let case = format!("run face {}", patch.index());
        let plan = plan(&topo, solid, patch, 11.0, &case);
        assert_eq!(plan.foot, TargetFoot::Buried, "{case}");
        for (radius, thin) in [(12.0, 0.0), (12.0 - 1e-6, 1e-6), (13.0, -1.0)] {
            let BoreRefusal::Wall { pipe, clearance } = refusal(&topo, solid, patch, radius, &case)
            else {
                panic!("{case}: {radius}");
            };
            assert_eq!(pipe, TeePipe::Run, "{case}");
            assert!((clearance - thin).abs() < 1e-12, "{case}: {clearance}");
        }
    }
}

// ---------------------------------------------------------------------------
// Where the branch bore ends.

#[test]
fn buried_bore_ends_stay_ambiguous() {
    // A larger run bore hides the branch bore's end anywhere within
    // `√(13² − 10²)` of the run's axis: a target that hides less is refused.
    let mut topo = Topology::new();
    let solid = native_tee(&mut topo, (15.0, 15.0), (13.0, 10.0), ON_AXIS);
    let (run, branch) = bore_patches(&topo, solid, (13.0, 10.0));
    for &patch in &run {
        let case = format!("run face {}", patch.index());
        assert_eq!(
            refusal(&topo, solid, patch, 12.0, &case),
            BoreRefusal::BuriedEnd
        );
        assert_eq!(
            refusal(&topo, solid, patch, 10.0, &case),
            BoreRefusal::BuriedEnd
        );
        let plan = plan(&topo, solid, patch, 14.0, &case);
        assert_eq!(plan.foot, TargetFoot::Buried, "{case}");
        assert!((plan.clearance.least() - 1.0).abs() < 1e-12, "{case}");
    }
    for &patch in &branch {
        let case = format!("branch face {}", patch.index());
        for radius in [11.0, 13.0] {
            assert_eq!(
                refusal(&topo, solid, patch, radius, &case),
                BoreRefusal::BuriedEnd,
                "{case}: {radius}"
            );
        }
        assert_eq!(
            refusal(&topo, solid, patch, 10.0, &case),
            BoreRefusal::Unchanged
        );
        let plan = plan(&topo, solid, patch, 8.0, &case);
        assert_eq!(plan.foot, TargetFoot::Buried, "{case}");
        assert_eq!(plan.target, (13.0, 8.0), "{case}");
    }
}

#[test]
fn floored_and_upside_down_bores_qualify() {
    // A branch bore larger than the run's has a floor on the run's axis
    // plane, facing into the branch; shrinking the branch bore replaces it.
    let mut topo = Topology::new();
    let solid = native_tee(&mut topo, (15.0, 15.0), (10.0, 11.5), ON_AXIS);
    let (run, branch) = bore_patches(&topo, solid, (10.0, 11.5));
    for &patch in &branch {
        let case = format!("branch face {}", patch.index());
        let plan = plan(&topo, solid, patch, 9.0, &case);
        assert_eq!(plan.foot, TargetFoot::Buried, "{case}");
        assert!(!plan.floors.is_empty(), "{case}");
        for &floor in &plan.floors {
            assert!(
                plan.removed.contains(&floor),
                "{case}: the floor is replaced"
            );
            let normal = topo.face(floor).unwrap().effective_plane_normal().unwrap();
            assert!(normal.normalize().unwrap().dot(Z) > 1.0 - 1e-12, "{case}");
        }
        assert!(plan.exterior_feet.is_empty(), "{case}");
    }
    for &patch in &run {
        let case = format!("run face {}", patch.index());
        // Within the tolerance of the branch bore: the equal tee, bit for bit.
        for radius in [11.5, 11.5 + 5e-8, 11.5 - 5e-8] {
            let plan = plan(&topo, solid, patch, radius, &case);
            assert_eq!(plan.target, (11.5, 11.5), "{case}: {radius}");
            assert_eq!(plan.foot, TargetFoot::Junctions, "{case}");
        }
        // Past the tolerance but within the margin: a near-tangent crossing.
        for radius in [11.5 + 1e-6, 11.5 - 1e-6] {
            assert_eq!(
                refusal(&topo, solid, patch, radius, &case),
                BoreRefusal::NearEqual,
                "{case}: {radius}"
            );
        }
    }

    // The fixtures' proportions turned over: the branch points down.
    let mut topo = Topology::new();
    let tee = native_tee(&mut topo, (15.0, 15.0), (12.0, 12.0), ON_AXIS);
    transform_solid(&mut topo, tee, &Mat4::rotation_x(PI)).unwrap();
    let run = cylinder_faces(&topo, tee, 12.0, X);
    assert!(!run.is_empty());
    for &patch in &run {
        let case = format!("upside down face {}", patch.index());
        let plan = plan(&topo, tee, patch, 10.0, &case);
        assert!((plan.branch_axis + Z).length() < 1e-12, "{case}");
        assert_eq!(plan.foot, TargetFoot::Floor, "{case}");
        assert!(plan.top.level > OUTER, "{case}");
    }
}

// ---------------------------------------------------------------------------
// Refusals.

#[test]
fn displaced_bore_axes_are_refused() {
    for (label, axes) in [
        (
            "bore shifted across",
            BoreAxes {
                run: (0.5, 0.0),
                branch: (0.0, 0.5),
                branch_from: 0.0,
            },
        ),
        (
            "bore shifted a hair",
            BoreAxes {
                run: (1e-5, 0.0),
                branch: (0.0, 1e-5),
                branch_from: 0.0,
            },
        ),
        (
            "branch bore shifted along the run",
            BoreAxes {
                run: (0.0, 0.0),
                branch: (0.5, 0.0),
                branch_from: 0.0,
            },
        ),
    ] {
        let mut topo = Topology::new();
        let solid = native_tee(&mut topo, (15.0, 15.0), (12.0, 12.0), axes);
        let (run, branch) = bore_patches(&topo, solid, (12.0, 12.0));
        for &patch in run.iter().chain(&branch) {
            let case = format!("{label} face {}", patch.index());
            let refused = refusal(&topo, solid, patch, 11.0, &case);
            assert_eq!(refused, BoreRefusal::DisplacedAxes, "{case}");
        }
    }
}

#[test]
fn blended_tees_are_refused() {
    // A round along the exterior's crossing: the bore is still a tee, but
    // what bounds it is not.
    let (mut topo, solid) = load(FIXTURES[0].1);
    let outer = cylinder_faces(&topo, solid, OUTER, X);
    let tee = pipe_tee(&topo, solid, outer[0]).unwrap().unwrap();
    let seam: Vec<EdgeId> = tee.run.crossings.iter().map(|c| c.edge).collect();
    let edges = crate::query::filter_filletable_edges(&topo, solid, &seam).unwrap();
    let rounded = crate::blend_ops::fillet_cascade(&mut topo, solid, &edges, 0.5)
        .unwrap()
        .solid;
    for face in cylinder_faces(&topo, rounded, BORE, X) {
        assert_eq!(
            refusal(&topo, rounded, face, 11.0, "rounded exterior"),
            BoreRefusal::ExteriorUnrecognized
        );
    }

    // The bore's own crossing rounded, as the exterior's above.
    let (mut topo, solid) = load(FIXTURES[0].1);
    let bore = cylinder_faces(&topo, solid, BORE, X);
    let tee = pipe_tee(&topo, solid, bore[0]).unwrap().unwrap();
    let crossing: Vec<EdgeId> = tee.run.crossings.iter().map(|c| c.edge).collect();
    let edges = crate::query::filter_filletable_edges(&topo, solid, &crossing).unwrap();
    let rounded = crate::blend_ops::fillet_cascade(&mut topo, solid, &edges, 0.5)
        .unwrap()
        .solid;
    for axis in [X, Z] {
        for face in cylinder_faces(&topo, rounded, BORE, axis) {
            assert_eq!(
                refusal(&topo, rounded, face, 11.0, "rounded bore crossing"),
                BoreRefusal::NotABoreTee
            );
        }
    }
}

#[test]
fn exterior_cap_and_underside_faces_are_no_bore() {
    // Faces that are not bore walls: the exterior, a cap, and a larger
    // branch's foot on the underside of the run's axis plane.
    let (topo, solid) = load(FIXTURES[0].1);
    for face in cylinder_faces(&topo, solid, OUTER, X) {
        assert_eq!(
            refusal(&topo, solid, face, 14.0, "exterior"),
            BoreRefusal::Exterior
        );
    }
    let bore = cylinder_faces(&topo, solid, BORE, X);
    let tee = pipe_tee(&topo, solid, bore[0]).unwrap().unwrap();
    assert_eq!(
        refusal(&topo, solid, tee.run.caps[0].neighbour, 11.0, "cap"),
        BoreRefusal::NotABoreTee
    );
    let mut topo = Topology::new();
    let solid = native_tee(&mut topo, (12.0, 15.0), (9.0, 9.0), ON_AXIS);
    let outer = cylinder_faces(&topo, solid, 15.0, Z);
    let exterior = pipe_tee(&topo, solid, outer[0]).unwrap().unwrap();
    let BranchFoot::Plane(feet) = &exterior.foot else {
        panic!("a larger branch has feet");
    };
    for &foot in feet {
        assert_eq!(
            refusal(&topo, solid, foot, 9.0, "underside"),
            BoreRefusal::NotABoreTee
        );
    }
}

#[test]
fn cavities_and_cap_holes_are_foreign() {
    // A cavity in the run's wall, and a blind hole in a run cap's annulus.
    let mut topo = Topology::new();
    let tee = native_tee(&mut topo, (15.0, 15.0), (12.0, 12.0), ON_AXIS);
    let ball = crate::primitives::make_sphere(&mut topo, 0.5, 16).unwrap();
    transform_solid(&mut topo, ball, &Mat4::translation(-30.0, 0.0, -13.5)).unwrap();
    let cavity = cut(&mut topo, tee, ball);
    for face in cylinder_faces(&topo, cavity, 12.0, X) {
        assert_eq!(
            refusal(&topo, cavity, face, 11.0, "cavity"),
            BoreRefusal::ForeignGeometry
        );
    }
    let mut topo = Topology::new();
    let tee = native_tee(&mut topo, (15.0, 15.0), (12.0, 12.0), ON_AXIS);
    let drill = along_x(&mut topo, 0.5, HALF - 5.0, 10.0, (0.0, -13.5));
    let drilled = cut(&mut topo, tee, drill);
    for face in cylinder_faces(&topo, drilled, 12.0, X) {
        assert_eq!(
            refusal(&topo, drilled, face, 11.0, "blind hole"),
            BoreRefusal::CapWires
        );
    }
}

#[test]
fn radii_that_are_no_resize_are_refused() {
    // Radii that are no resize.
    let (topo, solid) = load(FIXTURES[1].1);
    let face = cylinder_faces(&topo, solid, BORE, Z)[0];
    for radius in [f64::NAN, f64::INFINITY, -1.0, 0.0, 1e-8, 1e-6] {
        assert_eq!(
            refusal(&topo, solid, face, radius, "radius"),
            BoreRefusal::InvalidRadius,
            "{radius}"
        );
    }
    for radius in [BORE, BORE + 5e-8] {
        assert_eq!(
            refusal(&topo, solid, face, radius, "same"),
            BoreRefusal::Unchanged
        );
    }
    for radius in [OUTER, OUTER + 1.0, OUTER - 1e-9] {
        assert!(
            matches!(
                refusal(&topo, solid, face, radius, "disappearing wall"),
                BoreRefusal::Wall {
                    pipe: TeePipe::Branch,
                    ..
                }
            ),
            "{radius}"
        );
    }
}

#[test]
fn effective_radius_stays_above_contact_margin_after_snapping() {
    let margin = 6.4e-6;
    for other in [6.35e-6, margin] {
        assert_eq!(
            effective_radius(6.425e-6, other, 1e-7, margin),
            Err(BoreRefusal::InvalidRadius)
        );
    }
    assert_eq!(
        effective_radius(6.425e-6, 6.45e-6, 1e-7, margin),
        Ok(6.45e-6)
    );
}

#[test]
fn bore_change_is_independent_of_unchanged_pipe_length() {
    // Integrate the overlap separately, keeping the long unchanged pipe
    // out of the reference calculation.
    let old = 10.0;
    let new = 10.000_000_2;
    let expected = PI * (old - new) * (old + new) * 100.0
        + (overlap_by_slices(new, 9.0) - overlap_by_slices(old, 9.0));
    for length in [100.0, 1e12] {
        for (src, dst, span, rise) in [
            ((old, 9.0), (new, 9.0), 100.0, length),
            ((9.0, old), (9.0, new), length, 100.0),
        ] {
            let growth = bore_volume_change(src, dst, span, rise);
            let shrink = bore_volume_change(dst, src, span, rise);
            assert!((growth - expected).abs() < 1e-10, "{growth} vs {expected}");
            assert!(
                (shrink + expected).abs() < 1e-10,
                "{shrink} vs {}",
                -expected
            );
        }
    }
}

#[test]
fn run_larger_exterior_preserves_caps_when_branch_bore_shrinks() {
    let mut topo = Topology::new();
    let solid = native_tee(&mut topo, (20.0, 15.0), (12.0, 12.0), ON_AXIS);
    let (run, branch) = bore_patches(&topo, solid, (12.0, 12.0));
    let removed: BTreeSet<_> = run.iter().chain(&branch).copied().collect();
    for &patch in &branch {
        let label = "run larger, branch bore shrink";
        let p = plan(&topo, solid, patch, 11.0, label);
        assert_eq!(p.exterior.order, RadiusOrder::RunLarger);
        assert_eq!(p.foot, TargetFoot::Buried);
        assert_eq!(p.target, (12.0, 11.0));
        assert_eq!(p.removed.iter().copied().collect::<BTreeSet<_>>(), removed);
        for cap in &p.run_caps {
            assert_cap(&topo, &p, cap, p.run_axis, (20.0, 12.0), label);
            assert_eq!(topo.face(cap.face).unwrap().outer_wire(), cap.outer);
        }
        assert_cap(&topo, &p, &p.top, p.branch_axis, (15.0, 12.0), label);
        assert_eq!(topo.face(p.top.face).unwrap().outer_wire(), p.top.outer);
    }
}
