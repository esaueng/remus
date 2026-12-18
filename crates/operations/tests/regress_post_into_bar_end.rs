//! A round post fused into the end of a round bar across it (an AI-built
//! towel-bar hanger: an `R6` post along y standing on the bar's end, the
//! `R8` bar along x starting on the post's axis).
//!
//! Every such fuse was refused as `ExactOnlyUnattainable`. The post's wall
//! crosses the bar's wall in a fitted section that ends on the bar's end
//! cap, at the vertex it shares with the post's ruling along `x = 0`. The
//! periodic chart of the post's wall placed the section's end where the
//! fitted curve evaluates, about `8e-7` beside that shared vertex, so the
//! ruling, read from the vertex, no longer fitted the chart node, and the
//! chart rescue declined the wall. A section's ends are now charted from
//! the vertices they end on, as the ruling's are.
//!
//! Each result is read against an independent integral of the overlap at
//! three scales, at the origin and far from it, with the post as the first
//! operand and through the N-way fuse, the post ending on the bar's axis and
//! a unit either side of it: strict validation, `solid_volume`, a closed
//! edge-manifold display mesh and ray-cast material probes.
//!
//! With the bar as the first operand the marched section is seeded on the
//! bar's end cap, and its far crossing of the cap is read a few parameter
//! roundings (at scale 100, `2e-9`) past the knot it lies on: the fuse is
//! still refused, kept here as an ignored ready repro.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_cylinder;
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

const POST_R: f64 = 6.0;
const BAR_R: f64 = 8.0;
const BAR_LEN: f64 = 300.0;
/// The post runs along y from here to the bar's axis plus its reach.
const POST_FOOT: f64 = 5.0;
/// The bar's axis lies at `y = BAR_Y`, `z = 0`.
const BAR_Y: f64 = 30.0;
const SCALES: [f64; 3] = [0.01, 1.0, 100.0];
const FAR: [f64; 3] = [-1500.0, 700.0, 900.0];

/// Overlap of the post (`x² + z² ≤ 36`, `y ≤ 30 + reach`) with the bar
/// (`x ≥ 0`, `(y − 30)² + z² ≤ 64`): for each `z`, the half chord of the post
/// times the length of the bar's chord below the post's end,
/// `√(64 − z²) + reach`. With `z = 6 sin θ` the first term is
/// `∫ 36 cos²θ √(64 − 36 sin²θ) dθ` over a half turn, a smooth periodic
/// integrand the trapezoid rule reads to rounding.
fn overlap(reach: f64) -> f64 {
    let n = 4096;
    let h = PI / f64::from(n);
    let sum: f64 = (0..n)
        .map(|i| {
            let theta = -FRAC_PI_2 + h * f64::from(i);
            let (s, c) = theta.sin_cos();
            36.0 * c * c * (36.0f64.mul_add(-s * s, 64.0)).sqrt()
        })
        .sum();
    sum * h + reach * PI * POST_R * POST_R / 2.0
}

fn fused_volume(reach: f64) -> f64 {
    PI * BAR_R * BAR_R * BAR_LEN + PI * POST_R * POST_R * (BAR_Y + reach - POST_FOOT)
        - overlap(reach)
}

struct Scene {
    s: f64,
    off: [f64; 3],
}

impl Scene {
    fn world(&self, p: [f64; 3]) -> Point3 {
        Point3::new(
            (p[0] + self.off[0]) * self.s,
            (p[1] + self.off[1]) * self.s,
            (p[2] + self.off[2]) * self.s,
        )
    }

    /// A cylinder of radius `r` and length `len` whose axis runs from `at`
    /// along `axis` (`'x'` or `'y'`), built as the plans build it: a
    /// primitive along z turned onto the axis, then moved.
    fn cylinder(&self, topo: &mut Topology, r: f64, len: f64, axis: char, at: [f64; 3]) -> SolidId {
        let c = make_cylinder(topo, r * self.s, len * self.s).unwrap();
        // Exact quarter turns, as the plans write them: z onto x, or onto y.
        let turn = match axis {
            'x' => Mat4([
                [0.0, 0.0, 1.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [-1.0, 0.0, 0.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ]),
            _ => Mat4([
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, -1.0, 0.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ]),
        };
        transform_solid(topo, c, &turn).unwrap();
        let p = self.world(at);
        transform_solid(topo, c, &Mat4::translation(p.x(), p.y(), p.z())).unwrap();
        c
    }

    fn post(&self, topo: &mut Topology, reach: f64) -> SolidId {
        self.cylinder(
            topo,
            POST_R,
            BAR_Y + reach - POST_FOOT,
            'y',
            [0.0, POST_FOOT, 0.0],
        )
    }

    fn bar(&self, topo: &mut Topology) -> SolidId {
        self.cylinder(topo, BAR_R, BAR_LEN, 'x', [0.0, BAR_Y, 0.0])
    }
}

fn scenes() -> Vec<Scene> {
    SCALES
        .iter()
        .flat_map(|&s| [Scene { s, off: [0.0; 3] }, Scene { s, off: FAR }])
        .collect()
}

fn check_body(topo: &Topology, body: SolidId, s: f64, what: &str) {
    let report = validate_solid(topo, body).unwrap();
    assert!(
        report.is_valid(),
        "{what}: invalid B-rep: {:?}",
        report.issues
    );
    let (mesh, _) =
        tessellate_solid_grouped_with_tolerance(topo, body, 0.05 * s, DEFAULT_ANGULAR_TOL).unwrap();
    let census = edge_census(&mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{what}: open or non-manifold display mesh"
    );
}

/// Probes about the joint, each clear of every primitive's boundary.
fn check_probes(topo: &Topology, body: SolidId, scene: &Scene, reach: f64, what: &str) {
    let margin = 0.2;
    let mut read = 0;
    for i in 0..=12 {
        for j in 0..=12 {
            for k in 0..=8 {
                let p = [
                    -9.0 + 30.0 * f64::from(i) / 12.0,
                    2.0 + 38.0 * f64::from(j) / 12.0,
                    -9.0 + 18.0 * f64::from(k) / 8.0,
                ];
                let post = (p[0].hypot(p[2]) - POST_R)
                    .max(POST_FOOT - p[1])
                    .max(p[1] - BAR_Y - reach);
                let bar = ((p[1] - BAR_Y).hypot(p[2]) - BAR_R).max(-p[0]);
                if post.abs() < margin || bar.abs() < margin {
                    continue;
                }
                let want = if post < 0.0 || bar < 0.0 {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                let got = classify_point(topo, body, scene.world(p), &ClassifyOptions::default())
                    .unwrap();
                assert_eq!(got, want, "{what}: probe {p:?}");
                read += 1;
            }
        }
    }
    assert!(read > 600, "{what}: only {read} probes read");
}

/// Fuse the post into the bar by `route` (0: post first, 1: bar first,
/// 2: the N-way fuse) and read the result.
fn fuse_and_check(scene: &Scene, reach: f64, route: usize) {
    let what = format!(
        "post reaching {reach} (route {route}) at scale {} off {:?}",
        scene.s, scene.off
    );
    let mut topo = Topology::new();
    let post = scene.post(&mut topo, reach);
    let bar = scene.bar(&mut topo);
    let body = match route {
        0 => boolean(&mut topo, BooleanOp::Fuse, post, bar),
        1 => boolean(&mut topo, BooleanOp::Fuse, bar, post),
        _ => fuse_solids(&mut topo, &[post, bar]),
    }
    .unwrap_or_else(|e| panic!("{what}: {e}"));
    check_body(&topo, body, scene.s, &what);
    let want = fused_volume(reach) * scene.s.powi(3);
    let got = solid_volume(&topo, body, 0.01 * scene.s).unwrap();
    assert!(
        (got - want).abs() <= 1e-8 * want,
        "{what}: volume {got} against {want}"
    );
    check_probes(&topo, body, scene, reach, &what);
}

/// The post fused into the bar's end, ending on the bar's axis or a unit
/// either side of it, with the post first and through the N-way fuse.
#[test]
fn post_fused_into_the_end_of_a_bar() {
    for scene in scenes() {
        for reach in [0.0, 1.0, -1.0] {
            for route in [0, 2] {
                fuse_and_check(&scene, reach, route);
            }
        }
    }
}

/// Ready repro: the same fuse with the bar first. The marched section is
/// seeded on the bar's end cap; its far crossing of the cap is read a few
/// parameter roundings past the knot it lies on, and the post's wall is not
/// partitioned (the chart certificate runs out of pairs on the degenerate
/// sliver at scale 1 far out; at scale 100 the result leaves three free
/// edges; at scale 0.01 far out the periodic chart declines).
#[test]
#[ignore = "ready repro: the bar-first fuse is refused off the origin"]
fn post_fused_into_the_end_of_a_bar_bar_first() {
    for scene in scenes() {
        for reach in [0.0, 1.0, -1.0] {
            fuse_and_check(&scene, reach, 1);
        }
    }
}

/// The bar's end turned about its own axis: the post's section meets the
/// bar's end cap wherever the bar's seam lies.
#[test]
fn post_into_bar_end_whatever_the_bar_seam() {
    for turn in [0.3, 1.0, 2.5, 4.0] {
        let scene = Scene {
            s: 1.0,
            off: [0.0; 3],
        };
        let what = format!("bar turned {turn}");
        let mut topo = Topology::new();
        let post = scene.post(&mut topo, 0.0);
        let bar = scene.bar(&mut topo);
        let about_axis = Mat4::translation(0.0, BAR_Y, 0.0)
            * Mat4::rotation_x(turn)
            * Mat4::translation(0.0, -BAR_Y, 0.0);
        transform_solid(&mut topo, bar, &about_axis).unwrap();
        let body = boolean(&mut topo, BooleanOp::Fuse, post, bar)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        check_body(&topo, body, 1.0, &what);
        let want = fused_volume(0.0);
        let got = solid_volume(&topo, body, 0.01).unwrap();
        assert!(
            (got - want).abs() <= 1e-8 * want,
            "{what}: volume {got} against {want}"
        );
        check_probes(&topo, body, &scene, 0.0, &what);
    }
}
