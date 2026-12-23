//! A coaxial pin fused through a round cradle whose end faces are split
//! along a line through the pin's centre (an AI-built battery holder: an
//! `R7.5` cylinder along y with a 13 × 50 × 10 block standing on its upper
//! half, and an `R2` pin along the same axis reaching 10 past either end).
//!
//! Every such fuse was refused as `ExactOnlyUnattainable`. The cylinder and
//! block fuse leaves each end as two planar faces, the lower half disc and
//! the block's end, joined along the line `z = 9` through the axis. The pin's
//! circle on that plane crosses the line twice, and its halves were given to
//! faces by box alone: the lower face's box holds the whole circle, so the
//! upper half went to the lower face as well and was then skipped as a
//! duplicate for the upper face, which was never cut. A span is now also
//! read off a plane face whose outline is lines and circular arcs when its
//! midpoint lies outside that outline and no carrier of the outline meets
//! the circle inside the span.
//!
//! Each result is read against the closed form at three scales, at the
//! origin and far from it, in every fuse order and as a cut of the pin's
//! bore: strict validation, `solid_volume`, a closed edge-manifold display
//! mesh and ray-cast material probes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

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

/// The cradle's axis runs along y through `(AX, ·, AZ)`.
const AX: f64 = 9.0;
const AZ: f64 = 9.0;
const R: f64 = 7.5;
const LEN: f64 = 50.0;
const Y0: f64 = 4.0;
/// The block: `x ∈ [2.5, 15.5]`, `z ∈ [9, 19]` along the cradle.
const BLOCK_W: f64 = 13.0;
const BLOCK_H: f64 = 10.0;
const PIN_R: f64 = 2.0;
const PIN_OVER: f64 = 10.0;
const SCALES: [f64; 3] = [0.01, 1.0, 100.0];
const FAR: [f64; 3] = [-900.0, 400.0, 1300.0];

/// Cross-section of the cradle: the disc, the block, less the disc's upper
/// half within the block's width.
fn cradle_area() -> f64 {
    let h = BLOCK_W / 2.0;
    let f = |x: f64| x * (R * R - x * x).sqrt() + R * R * (x / R).asin();
    let disc_in_block = (f(h) - f(-h)) / 2.0;
    PI * R * R + BLOCK_W * BLOCK_H - disc_in_block
}

fn fused_volume() -> f64 {
    cradle_area() * LEN + PI * PIN_R * PIN_R * 2.0 * PIN_OVER
}

fn bored_volume() -> f64 {
    PI.mul_add(-PIN_R * PIN_R, cradle_area()) * LEN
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

    /// A cylinder along y from `y` on the cradle's axis, turned onto y by an
    /// exact quarter turn as the plan writes it.
    fn along_y(&self, topo: &mut Topology, r: f64, len: f64, y: f64) -> SolidId {
        let c = make_cylinder(topo, r * self.s, len * self.s).unwrap();
        let turn = Mat4([
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ]);
        transform_solid(topo, c, &turn).unwrap();
        self.place(topo, c, [AX, y, AZ]);
        c
    }

    fn block(&self, topo: &mut Topology) -> SolidId {
        let b = make_box(topo, BLOCK_W * self.s, LEN * self.s, BLOCK_H * self.s).unwrap();
        self.place(topo, b, [AX - BLOCK_W / 2.0, Y0, AZ]);
        b
    }

    fn pin(&self, topo: &mut Topology) -> SolidId {
        self.along_y(topo, PIN_R, LEN + 2.0 * PIN_OVER, Y0 - PIN_OVER)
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

/// Signed gaps (negative inside): cradle cylinder, block, pin.
fn gaps(p: [f64; 3]) -> [f64; 3] {
    let (dx, dz) = (p[0] - AX, p[2] - AZ);
    let along = (Y0 - p[1]).max(p[1] - Y0 - LEN);
    let cyl = (dx.hypot(dz) - R).max(along);
    let block = (dx.abs() - BLOCK_W / 2.0)
        .max(-dz)
        .max(dz - BLOCK_H)
        .max(along);
    let pin = (dx.hypot(dz) - PIN_R).max((Y0 - PIN_OVER - p[1]).max(p[1] - Y0 - LEN - PIN_OVER));
    [cyl, block, pin]
}

fn check_probes(
    topo: &Topology,
    body: SolidId,
    scene: &Scene,
    inside: &dyn Fn(&[f64; 3]) -> bool,
    what: &str,
) {
    let margin = 0.15;
    let mut read = 0;
    for i in 0..=12 {
        for j in 0..=14 {
            for k in 0..=12 {
                let p = [
                    AX - 9.0 + 18.0 * f64::from(i) / 12.0,
                    Y0 - 12.0 + 74.0 * f64::from(j) / 14.0,
                    AZ - 9.0 + 21.0 * f64::from(k) / 12.0,
                ];
                let g = gaps(p);
                if g.iter().any(|v| v.abs() < margin) {
                    continue;
                }
                let want = if inside(&g) {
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
    assert!(read > 900, "{what}: only {read} probes read");
}

/// The pin fused through the cradle: onto the fused cradle in both orders,
/// and the three bodies in one N-way fuse.
#[test]
fn pin_fused_through_a_cradle_with_split_end_faces() {
    for scene in scenes() {
        for route in 0..3 {
            let what = format!("route {route} at scale {} off {:?}", scene.s, scene.off);
            let mut topo = Topology::new();
            let cyl = scene.along_y(&mut topo, R, LEN, Y0);
            let block = scene.block(&mut topo);
            let pin = scene.pin(&mut topo);
            let body = match route {
                0 | 1 => {
                    let cradle = boolean(&mut topo, BooleanOp::Fuse, cyl, block).unwrap();
                    let (a, b) = if route == 0 {
                        (cradle, pin)
                    } else {
                        (pin, cradle)
                    };
                    boolean(&mut topo, BooleanOp::Fuse, a, b)
                }
                _ => fuse_solids(&mut topo, &[cyl, block, pin]),
            }
            .unwrap_or_else(|e| panic!("{what}: {e}"));
            check_body(&topo, body, scene.s, &what);
            assert_close(
                solid_volume(&topo, body, 0.01 * scene.s).unwrap(),
                fused_volume() * scene.s.powi(3),
                &what,
            );
            check_probes(&topo, body, &scene, &|g| g.iter().any(|&v| v < 0.0), &what);
        }
    }
}

/// The pin's bore cut through the cradle.
#[test]
fn pin_bore_cut_through_a_cradle_with_split_end_faces() {
    for scene in scenes() {
        let what = format!("bore at scale {} off {:?}", scene.s, scene.off);
        let mut topo = Topology::new();
        let cyl = scene.along_y(&mut topo, R, LEN, Y0);
        let block = scene.block(&mut topo);
        let cradle = boolean(&mut topo, BooleanOp::Fuse, cyl, block).unwrap();
        let pin = scene.pin(&mut topo);
        let body = boolean(&mut topo, BooleanOp::Cut, cradle, pin)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        check_body(&topo, body, scene.s, &what);
        assert_close(
            solid_volume(&topo, body, 0.01 * scene.s).unwrap(),
            bored_volume() * scene.s.powi(3),
            &what,
        );
        check_probes(
            &topo,
            body,
            &scene,
            &|g| (g[0] < 0.0 || g[1] < 0.0) && g[2] > 0.0,
            &what,
        );
    }
}
