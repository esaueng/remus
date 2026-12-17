//! A frustum standing on a pipe with its base rim crossing the pipe's wall.
//!
//! The remuskernel.com demo built a Ø30 pipe tee and was asked for a flared
//! collar round the branch: a cone `R20 → R15` coaxial with the branch,
//! its base below the run's crest. Every such fuse was refused as
//! `ExactOnlyUnattainable`. The smallest reproducer is the run alone with a
//! frustum `R12 → R8`, 10 tall, standing at `z = 10`: its base rim crosses
//! the run's wall at four points, and fuse, cut and intersect were all
//! refused.
//!
//! The cone × cylinder section is marched (their axes cross). The marcher
//! stopped each trace at its last in-band sample, up to a whole step (0.38
//! here) above the frustum's base rim, while the base plane's sections on
//! the run ended on the rim exactly. The pieces never met, the face
//! splitter kept no loop on the run's wall and the shell stayed open. A
//! frustum face is the whole band between its two rims, so a trace leaving
//! its band leaves through a rim: the marcher now ends it there.
//!
//! Every result is read against an independent slice integral of the
//! frustum's material inside the pipe (a disc against the strip the pipe
//! cuts from each plane square to the branch), at three scales and in both
//! operand orders: strict validation, `solid_volume`, a closed edge-manifold
//! display mesh, and ray-cast material probes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_cone, make_cylinder};
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

/// The run's radius and length (along x, centred on the origin).
const RUN_R: f64 = 15.0;
const RUN_LEN: f64 = 100.0;

/// A frustum coaxial with z: base radius, top radius, height, base height.
#[derive(Clone, Copy, Debug)]
struct Frustum {
    rb: f64,
    rt: f64,
    h: f64,
    z0: f64,
}

impl Frustum {
    fn radius(self, z: f64) -> f64 {
        self.rb + (self.rt - self.rb) * (z - self.z0) / self.h
    }

    fn volume(self) -> f64 {
        PI * self.h * (self.rb * self.rb + self.rb * self.rt + self.rt * self.rt) / 3.0
    }
}

/// The site's minimal reproducer and the collar the demo asked for.
const SMALL: Frustum = Frustum {
    rb: 12.0,
    rt: 8.0,
    h: 10.0,
    z0: 10.0,
};
const COLLAR: Frustum = Frustum {
    rb: 20.0,
    rt: 15.0,
    h: 10.0,
    z0: 10.0,
};

/// Area of a disc of radius `r` within the strip `|y| <= w`.
fn disc_in_strip(r: f64, w: f64) -> f64 {
    if w >= r {
        PI * r * r
    } else {
        2.0 * (w * (r * r - w * w).sqrt() + r * r * (w / r).asin())
    }
}

/// Composite Simpson over `[a, b]` with `n` (even) intervals.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut sum = f(a) + f(b);
    for i in 1..n {
        sum += f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

/// `∫ g(z) dz` over `[z0, z1]` of a slice area that falls like
/// `sqrt(R − z)` to the crest `z = R` of a pipe of radius `R`: read in
/// `z = R − s²` so the integrand is smooth there.
fn slice_integral(g: impl Fn(f64) -> f64, z0: f64, z1: f64, crest: f64) -> f64 {
    let n = 4000;
    if z1 < crest {
        return simpson(&g, z0, z1, n);
    }
    let s_max = (crest - z0).sqrt();
    simpson(|s| g(crest - s * s) * 2.0 * s, 0.0, s_max, n)
}

/// Volume of the frustum's material inside a pipe of radius `pipe_r` along
/// x (unit scale): each plane `z` cuts the strip `|y| <= sqrt(R² − z²)`.
fn frustum_in_pipe(f: Frustum, pipe_r: f64) -> f64 {
    let top = (f.z0 + f.h).min(pipe_r);
    if top <= f.z0 {
        return 0.0;
    }
    slice_integral(
        |z| disc_in_strip(f.radius(z), (pipe_r * pipe_r - z * z).max(0.0).sqrt()),
        f.z0,
        top,
        pipe_r,
    )
}

fn along_x(topo: &mut Topology, r: f64, len: f64, s: f64) -> SolidId {
    let c = make_cylinder(topo, r * s, len * s).unwrap();
    let m = Mat4([
        [0.0, 0.0, 1.0, -len * s / 2.0],
        [0.0, 1.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    transform_solid(topo, c, &m).unwrap();
    c
}

fn frustum(topo: &mut Topology, f: Frustum, s: f64) -> SolidId {
    let c = make_cone(topo, f.rb * s, f.rt * s, f.h * s).unwrap();
    transform_solid(topo, c, &Mat4::translation(0.0, 0.0, f.z0 * s)).unwrap();
    c
}

fn assert_close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: volume {got} against {want} (rel {:.2e})",
        (got - want).abs() / want.abs()
    );
}

/// Strictly valid, closed edge-manifold display mesh.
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

/// Material in the unit frame: inside the run, inside the frustum.
fn in_run(p: [f64; 3]) -> f64 {
    let r = (p[1] * p[1] + p[2] * p[2]).sqrt();
    (r - RUN_R).max(p[0].abs() - RUN_LEN / 2.0)
}

fn in_frustum(f: Frustum, p: [f64; 3]) -> f64 {
    let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
    let z = p[2];
    (r - f.radius(z)).max(f.z0 - z).max(z - f.z0 - f.h)
}

/// Ray-cast probes about the frustum's base rim, clear of every boundary by
/// `margin` (signed gaps, negative inside).
fn check_probes(
    topo: &Topology,
    body: SolidId,
    s: f64,
    expect: impl Fn(f64, f64) -> Option<bool>,
    f: Frustum,
    what: &str,
) {
    let margin = 0.3;
    let mut read = 0;
    for i in 0..=8 {
        for j in 0..=8 {
            for k in 0..=8 {
                let p = [
                    -f.rb - 2.0 + (2.0 * f.rb + 4.0) * f64::from(i) / 8.0,
                    -f.rb - 2.0 + (2.0 * f.rb + 4.0) * f64::from(j) / 8.0,
                    f.z0 - 4.0 + (f.h + 6.0) * f64::from(k) / 8.0,
                ];
                let (a, b) = (in_run(p), in_frustum(f, p));
                if a.abs() < margin || b.abs() < margin {
                    continue;
                }
                let Some(inside) = expect(a, b) else {
                    continue;
                };
                let world = Point3::new(p[0] * s, p[1] * s, p[2] * s);
                let got = classify_point(topo, body, world, &ClassifyOptions::default()).unwrap();
                let want = if inside {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                assert_eq!(got, want, "{what}: probe {p:?}");
                read += 1;
            }
        }
    }
    assert!(read > 100, "{what}: only {read} probes read");
}

/// One boolean of the run and a frustum: its name, operation, whether the
/// frustum is the first operand, the expected volume at scale 1, and the
/// result's material at a point from its signed gaps to the run and the
/// frustum.
type Case = (
    &'static str,
    BooleanOp,
    bool,
    f64,
    fn(f64, f64) -> Option<bool>,
);

/// Fuse, cut both ways and intersect the run with the frustum, in both
/// operand orders, against the slice integral.
fn run_against_frustum(f: Frustum, s: f64) {
    let run_volume = PI * RUN_R * RUN_R * RUN_LEN;
    let common = frustum_in_pipe(f, RUN_R);
    let s3 = s * s * s;
    let cases: [Case; 5] = [
        (
            "run ∪ frustum",
            BooleanOp::Fuse,
            false,
            run_volume + f.volume() - common,
            |a, b| Some(a < 0.0 || b < 0.0),
        ),
        (
            "frustum ∪ run",
            BooleanOp::Fuse,
            true,
            run_volume + f.volume() - common,
            |a, b| Some(a < 0.0 || b < 0.0),
        ),
        (
            "run − frustum",
            BooleanOp::Cut,
            false,
            run_volume - common,
            |a, b| Some(a < 0.0 && b > 0.0),
        ),
        (
            "frustum − run",
            BooleanOp::Cut,
            true,
            f.volume() - common,
            |a, b| Some(b < 0.0 && a > 0.0),
        ),
        (
            "run ∩ frustum",
            BooleanOp::Intersect,
            false,
            common,
            |a, b| Some(a < 0.0 && b < 0.0),
        ),
    ];
    for (label, op, swap, want, expect) in cases {
        let what = format!("{label} {f:?} at scale {s}");
        let mut topo = Topology::new();
        let run = along_x(&mut topo, RUN_R, RUN_LEN, s);
        let cone = frustum(&mut topo, f, s);
        let (a, b) = if swap { (cone, run) } else { (run, cone) };
        let body = boolean(&mut topo, op, a, b).unwrap_or_else(|e| panic!("{what}: {e}"));
        check_body(&topo, body, s, &what);
        assert_close(
            solid_volume(&topo, body, 0.01 * s).unwrap(),
            want * s3,
            1e-6,
            &what,
        );
        check_probes(&topo, body, s, expect, f, &what);
    }
}

#[test]
fn frustum_rim_across_pipe_wall() {
    for s in [0.01, 1.0, 10.0] {
        run_against_frustum(SMALL, s);
    }
}

#[test]
fn collar_rim_across_pipe_wall() {
    for s in [0.01, 1.0, 10.0] {
        run_against_frustum(COLLAR, s);
    }
}

/// The demo's tee (Ø30 run and branch, Ø24 bores) with the flared collar
/// round the branch, fused in one call and one pair at a time: the tee's
/// volume plus the collar's less the material they share, each read slice
/// by slice (the collar's discs against the run's strip and the branch's
/// disc, less the bores' strip and disc).
#[test]
fn pipe_tee_collar_fuse() {
    const BORE_R: f64 = 12.0;
    let steinmetz_half = |r: f64| 8.0 / 3.0 * r * r * r;
    let tee_outer = PI * RUN_R * RUN_R * (RUN_LEN + 50.0) - steinmetz_half(RUN_R);
    // The run bore is 104 long and the branch bore rises to 52: inside the
    // tee they read as the full bore cross-sections.
    let tee_bores = PI * BORE_R * BORE_R * (RUN_LEN + 50.0) - steinmetz_half(BORE_R);
    let tee = tee_outer - tee_bores;
    // Collar ∩ (run ∪ branch) for an outline holding the branch disc.
    let collar_in = |pipe_r: f64| {
        let f = COLLAR;
        let disc = PI * pipe_r * pipe_r;
        slice_integral(
            |z| {
                let w = (pipe_r * pipe_r - z * z).max(0.0).sqrt();
                disc_in_strip(f.radius(z), w) + disc - disc_in_strip(pipe_r, w)
            },
            f.z0,
            pipe_r.min(f.z0 + f.h),
            pipe_r,
        ) + disc * (f.z0 + f.h - pipe_r.max(f.z0)).max(0.0)
    };
    let shared = collar_in(RUN_R) - collar_in(BORE_R);
    let want = tee + COLLAR.volume() - shared;
    let mut refused = Vec::new();
    for s in [0.01, 1.0, 10.0] {
        for one_call in [true, false] {
            let what = format!("tee ∪ collar at scale {s}, one call {one_call}");
            let mut topo = Topology::new();
            let run = along_x(&mut topo, RUN_R, RUN_LEN, s);
            let branch = make_cylinder(&mut topo, RUN_R * s, 50.0 * s).unwrap();
            let outer = fuse_solids(&mut topo, &[run, branch]).unwrap();
            let run_bore = along_x(&mut topo, BORE_R, RUN_LEN + 4.0, s);
            let branch_bore = make_cylinder(&mut topo, BORE_R * s, 52.0 * s).unwrap();
            let bores = fuse_solids(&mut topo, &[run_bore, branch_bore]).unwrap();
            let tee_body = boolean(&mut topo, BooleanOp::Cut, outer, bores).unwrap();
            assert_close(
                solid_volume(&topo, tee_body, 0.01 * s).unwrap(),
                tee * s * s * s,
                1e-6,
                "tee",
            );
            let collar = frustum(&mut topo, COLLAR, s);
            let body = if one_call {
                fuse_solids(&mut topo, &[tee_body, collar])
            } else {
                boolean(&mut topo, BooleanOp::Fuse, tee_body, collar)
            };
            let body = match body {
                Ok(body) => body,
                Err(e) => {
                    refused.push(format!("{what}: {e}"));
                    continue;
                }
            };
            check_body(&topo, body, s, &what);
            assert_close(
                solid_volume(&topo, body, 0.01 * s).unwrap(),
                want * s * s * s,
                1e-6,
                &what,
            );
        }
    }
    assert!(refused.is_empty(), "{refused:#?}");
}
