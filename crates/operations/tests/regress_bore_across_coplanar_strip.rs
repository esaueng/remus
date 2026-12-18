//! A bore cut through a ring fused with a strip of ears along its bottom (an
//! AI-built pipe clamp: a `R19.5` cylinder fused with a 78 × 20 × 6 slab
//! centred under it, then bored `R12.5`).
//!
//! Every such cut was refused as `ExactOnlyUnattainable`. The bore's circle
//! on the body's bottom face crosses the slab's two long edges `y = ±10` at
//! four points symmetric about the axis. Phase FF kept those four crossings
//! out of the circle's split because they form a polygon inscribed in the
//! circle, a test meant to recognise a disc face whose rim polygon the circle
//! passes through at its vertices. Here the crossings lie in the middle of
//! straight edges, so the circle stayed whole on a face it leaves twice, and
//! the bottom face was never split. Inscribed crossings are now discounted
//! only when every one of them lies on a corner of the face's boundary.
//!
//! Each result is read against the closed form at three scales, at the
//! origin and far from it, with the strip as wide as the original and as
//! wide as makes the four crossings a square: strict validation,
//! `solid_volume`, a closed edge-manifold display mesh and ray-cast material
//! probes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_1_SQRT_2, PI};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

const R_OUT: f64 = 19.5;
const R_IN: f64 = 12.5;
const RING_H: f64 = 20.0;
const STRIP_LEN: f64 = 78.0;
const STRIP_H: f64 = 6.0;
const SCALES: [f64; 3] = [0.01, 1.0, 100.0];
const FAR: [f64; 3] = [1000.0, 1000.0, 1000.0];

/// Strip half widths: the plan's, and the one whose crossings with the bore
/// form a square.
fn half_widths() -> [f64; 2] {
    [10.0, R_IN * FRAC_1_SQRT_2]
}

/// Area of the disc of radius `r` within `|y| ≤ h`.
fn disc_in_strip(r: f64, h: f64) -> f64 {
    let f = |y: f64| y * (r * r - y * y).sqrt() + r * r * (y / r).asin();
    f(h) - f(-h)
}

fn body_volume(h: f64) -> f64 {
    PI * R_OUT * R_OUT * RING_H + STRIP_H * (STRIP_LEN * 2.0 * h - disc_in_strip(R_OUT, h))
}

fn bored_volume(h: f64) -> f64 {
    body_volume(h) - PI * R_IN * R_IN * RING_H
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

    fn place(&self, topo: &mut Topology, solid: SolidId, at: [f64; 3]) {
        let p = self.world(at);
        transform_solid(topo, solid, &Mat4::translation(p.x(), p.y(), p.z())).unwrap();
    }

    fn cylinder(&self, topo: &mut Topology, r: f64, h: f64, at: [f64; 3]) -> SolidId {
        let c = make_cylinder(topo, r * self.s, h * self.s).unwrap();
        self.place(topo, c, at);
        c
    }

    fn strip(&self, topo: &mut Topology, h: f64) -> SolidId {
        let b = make_box(topo, STRIP_LEN * self.s, 2.0 * h * self.s, STRIP_H * self.s).unwrap();
        self.place(topo, b, [-STRIP_LEN / 2.0, -h, 0.0]);
        b
    }
}

fn scenes() -> Vec<Scene> {
    SCALES
        .iter()
        .flat_map(|&s| [Scene { s, off: [0.0; 3] }, Scene { s, off: FAR }])
        .collect()
}

fn assert_close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-8 * want.abs(),
        "{what}: volume {got} against {want} (rel {:.2e})",
        (got - want).abs() / want.abs()
    );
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

/// Signed gaps in the unit frame (negative inside): ring cylinder, strip,
/// bore.
fn gaps(p: [f64; 3], h: f64) -> [f64; 3] {
    let r = p[0].hypot(p[1]);
    let ring = (r - R_OUT).max(-p[2]).max(p[2] - RING_H);
    let strip = (p[0].abs() - STRIP_LEN / 2.0)
        .max(p[1].abs() - h)
        .max(-p[2])
        .max(p[2] - STRIP_H);
    [ring, strip, r - R_IN]
}

fn check_probes(topo: &Topology, body: SolidId, scene: &Scene, h: f64, what: &str) {
    let margin = 0.25;
    let mut read = 0;
    for i in 0..=16 {
        for j in 0..=10 {
            for k in 0..=7 {
                let p = [
                    -42.0 + 84.0 * f64::from(i) / 16.0,
                    -21.0 + 42.0 * f64::from(j) / 10.0,
                    -1.0 + 22.0 * f64::from(k) / 7.0,
                ];
                let g = gaps(p, h);
                if g.iter().any(|v| v.abs() < margin) {
                    continue;
                }
                let inside = (g[0] < 0.0 || g[1] < 0.0) && g[2] > 0.0;
                let want = if inside {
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
    assert!(read > 500, "{what}: only {read} probes read");
}

/// The ring fused with the strip, then bored.
#[test]
fn bore_cut_across_a_strip_fused_under_the_ring() {
    for scene in scenes() {
        for h in half_widths() {
            let what = format!("strip ±{h} at scale {} off {:?}", scene.s, scene.off);
            let mut topo = Topology::new();
            let ring = scene.cylinder(&mut topo, R_OUT, RING_H, [0.0; 3]);
            let strip = scene.strip(&mut topo, h);
            let body = boolean(&mut topo, BooleanOp::Fuse, ring, strip).unwrap();
            let bore = scene.cylinder(&mut topo, R_IN, RING_H + 10.0, [0.0, 0.0, -5.0]);
            let part = boolean(&mut topo, BooleanOp::Cut, body, bore)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            check_body(&topo, part, scene.s, &what);
            assert_close(
                solid_volume(&topo, part, 0.01 * scene.s).unwrap(),
                bored_volume(h) * scene.s.powi(3),
                &what,
            );
            check_probes(&topo, part, &scene, h, &what);
        }
    }
}

/// The bore and the strip's two bolt holes cut in one call from the body
/// fused in one call, as the plan does.
#[test]
fn bore_and_bolt_holes_cut_together() {
    for scene in scenes() {
        let h = 10.0;
        let what = format!("clamp at scale {} off {:?}", scene.s, scene.off);
        let mut topo = Topology::new();
        let ring = scene.cylinder(&mut topo, R_OUT, RING_H, [0.0; 3]);
        let strip = scene.strip(&mut topo, h);
        let body = fuse_solids(&mut topo, &[ring, strip]).unwrap();
        let bore = scene.cylinder(&mut topo, R_IN, RING_H + 10.0, [0.0, 0.0, -5.0]);
        let h1 = scene.cylinder(&mut topo, 3.0, 14.0, [-29.0, 0.0, -4.0]);
        let h2 = scene.cylinder(&mut topo, 3.0, 14.0, [29.0, 0.0, -4.0]);
        let tools = fuse_solids(&mut topo, &[bore, h1, h2]).unwrap();
        let part = boolean(&mut topo, BooleanOp::Cut, body, tools)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        check_body(&topo, part, scene.s, &what);
        assert_close(
            solid_volume(&topo, part, 0.01 * scene.s).unwrap(),
            2.0f64.mul_add(-PI * 9.0 * STRIP_H, bored_volume(h)) * scene.s.powi(3),
            &what,
        );
    }
}
