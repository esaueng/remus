//! Pins whose axes lie in the side planes of a slot, cut from a block
//! together with the slot (an AI-built GoPro-style mount: a 50 × 30 × 44
//! block less a tool fused from a 40 × 40 × 2 slot box standing under the
//! block's bottom face, two `R3` pins at `x = ±20` through the whole block,
//! and an optional `R16` bore along y).
//!
//! Every such cut was refused as `ExactOnlyUnattainable`. The slot touches
//! the block's bottom face along `x = ±20`, and each pin's circle on that
//! face is split into two half circles where the line meets it. The face
//! splitter's greedy walk turned the wrong way at those junctions: each
//! half was traced into the other half's region, the disc between them
//! became a hole running one half back, and the face beside it was never
//! cut out. The partition still tiled the face, so it was kept, and the
//! result had free and non-manifold edges. A sub-face that runs one edge
//! of its outline back in a hole is now read as a spur (its material lies
//! on both sides of that edge), and the face is partitioned again by the
//! exact chart arrangement.
//!
//! Each result is read against the closed form at three scales, at the
//! origin and far from it: strict validation, `solid_volume`, a closed
//! edge-manifold display mesh and ray-cast material probes.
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

/// The block: `x ∈ [−25, 25]`, `y ∈ [−15, 15]`, `z ∈ [−22, 22]`.
const BX: f64 = 25.0;
const BY: f64 = 15.0;
const BZ: f64 = 22.0;
/// The slot box: `x, y ∈ [−20, 20]`, `z ∈ [−24, −22]`.
const SX: f64 = 20.0;
const SLOT_H: f64 = 2.0;
const PIN_R: f64 = 3.0;
const PIN_LEN: f64 = 60.0;
const BORE_R: f64 = 16.0;
const SCALES: [f64; 3] = [0.01, 1.0, 100.0];
const FAR: [f64; 3] = [-900.0, 400.0, 1300.0];

/// Which tools are fused before the cut.
#[derive(Clone, Copy, Debug)]
struct Tools {
    bore: bool,
    /// Pin centres in x.
    pins: &'static [f64],
}

const TOOL_SETS: [Tools; 4] = [
    Tools {
        bore: false,
        pins: &[-SX],
    },
    Tools {
        bore: false,
        pins: &[SX],
    },
    Tools {
        bore: false,
        pins: &[-SX, SX],
    },
    // The mount's own tool.
    Tools {
        bore: true,
        pins: &[-SX, SX],
    },
];

/// The block less the tools: the slot only touches the block, every pin
/// runs through it, and the bore lies clear of the pins.
fn cut_volume(tools: Tools) -> f64 {
    let block = 8.0 * BX * BY * BZ;
    let pins = f64::from(u8::try_from(tools.pins.len()).unwrap()) * PI * PIN_R * PIN_R * 2.0 * BZ;
    let bore = if tools.bore {
        PI * BORE_R * BORE_R * 2.0 * BY
    } else {
        0.0
    };
    block - pins - bore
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

    fn block(&self, topo: &mut Topology) -> SolidId {
        let b = make_box(
            topo,
            2.0 * BX * self.s,
            2.0 * BY * self.s,
            2.0 * BZ * self.s,
        )
        .unwrap();
        self.place(topo, b, [-BX, -BY, -BZ]);
        b
    }

    fn tools(&self, topo: &mut Topology, tools: Tools) -> Vec<SolidId> {
        let mut out = Vec::new();
        if tools.bore {
            // Along y by an exact quarter turn, as the plan writes it.
            let c = make_cylinder(topo, BORE_R * self.s, 40.0 * self.s).unwrap();
            let turn = Mat4([
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, -1.0, 0.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ]);
            transform_solid(topo, c, &turn).unwrap();
            self.place(topo, c, [0.0, -20.0, 0.0]);
            out.push(c);
        }
        let slot = make_box(topo, 2.0 * SX * self.s, 2.0 * SX * self.s, SLOT_H * self.s).unwrap();
        self.place(topo, slot, [-SX, -SX, -BZ - SLOT_H]);
        out.push(slot);
        for &x in tools.pins {
            let pin = make_cylinder(topo, PIN_R * self.s, PIN_LEN * self.s).unwrap();
            self.place(topo, pin, [x, 0.0, -PIN_LEN / 2.0]);
            out.push(pin);
        }
        out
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

/// Signed gap (negative inside) to the block, and the least gap to a tool.
fn gaps(p: [f64; 3], tools: Tools) -> (f64, f64) {
    let block = (p[0].abs() - BX).max(p[1].abs() - BY).max(p[2].abs() - BZ);
    let slot = (p[0].abs() - SX)
        .max(p[1].abs() - SX)
        .max((p[2] + BZ + SLOT_H / 2.0).abs() - SLOT_H / 2.0);
    let mut tool = slot;
    for &x in tools.pins {
        let pin = ((p[0] - x).hypot(p[1]) - PIN_R).max(p[2].abs() - PIN_LEN / 2.0);
        tool = tool.min(pin);
    }
    if tools.bore {
        let bore = (p[0].hypot(p[2]) - BORE_R).max(p[1].abs() - 20.0);
        tool = tool.min(bore);
    }
    (block, tool)
}

fn check_probes(topo: &Topology, body: SolidId, scene: &Scene, tools: Tools, what: &str) {
    let margin = 0.15;
    let mut read = 0;
    for i in 0..=16 {
        for j in 0..=10 {
            for k in 0..=14 {
                let p = [
                    -27.0 + 54.0 * f64::from(i) / 16.0,
                    -17.0 + 34.0 * f64::from(j) / 10.0,
                    -25.0 + 50.0 * f64::from(k) / 14.0,
                ];
                let (block, tool) = gaps(p, tools);
                if block.abs() < margin || tool.abs() < margin {
                    continue;
                }
                let want = if block < 0.0 && tool > 0.0 {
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
    assert!(read > 1500, "{what}: only {read} probes read");
}

/// The slot box fused with the lone `x = −20` pin far from the origin: that
/// fuse is refused (on `main` too, at every scale), before any cut, so the
/// placement is left to [`lone_left_pin_fused_with_the_slot_far_out`].
fn lone_left_pin_far_out(scene: &Scene, tools: Tools) -> bool {
    !tools.bore && tools.pins.len() == 1 && tools.pins[0] < 0.0 && scene.off[0] < 0.0
}

/// Ready repro: the slot box fused with the lone `x = −20` pin, whose axis
/// lies in the box's `x = −20` side plane, far from the origin, is refused
/// as `ExactOnlyUnattainable` at every scale (the `x = 20` pin, both pins
/// and the origin all build). A separate root cause from the face split
/// this file covers.
#[test]
#[ignore = "ready repro: the slot box and the x = -20 pin do not fuse far from the origin"]
fn lone_left_pin_fused_with_the_slot_far_out() {
    let scene = Scene { s: 1.0, off: FAR };
    let tools = TOOL_SETS[0];
    let mut topo = Topology::new();
    let parts = scene.tools(&mut topo, tools);
    let tool = fuse_solids(&mut topo, &parts).expect("slot box and pin fuse");
    let report = validate_solid(&topo, tool).unwrap();
    assert!(report.is_valid(), "invalid tool: {:?}", report.issues);
    // The slot box and the pin less its half inside the box.
    let slot = 4.0 * SX * SX * SLOT_H;
    let pin = PI * PIN_R * PIN_R * (PIN_LEN - SLOT_H / 2.0);
    assert_close(solid_volume(&topo, tool, 0.01).unwrap(), slot + pin, "tool");
}

/// The fused tool cut from the block, as the plan runs it.
#[test]
fn pins_on_a_slot_side_plane_cut_from_a_block() {
    for scene in scenes() {
        for tools in TOOL_SETS {
            if lone_left_pin_far_out(&scene, tools) {
                continue;
            }
            let what = format!("{tools:?} at scale {} off {:?}", scene.s, scene.off);
            let mut topo = Topology::new();
            let block = scene.block(&mut topo);
            let parts = scene.tools(&mut topo, tools);
            let tool =
                fuse_solids(&mut topo, &parts).unwrap_or_else(|e| panic!("{what}: tool {e}"));
            let body = boolean(&mut topo, BooleanOp::Cut, block, tool)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            check_body(&topo, body, scene.s, &what);
            assert_close(
                solid_volume(&topo, body, 0.01 * scene.s).unwrap(),
                cut_volume(tools) * scene.s.powi(3),
                &what,
            );
            check_probes(&topo, body, &scene, tools, &what);
        }
    }
}

/// The tools cut one at a time, pins first and the slot last, and the slot
/// first: the bottom face meets the pins' circles and the slot's lines in
/// either order.
#[test]
fn pins_and_slot_cut_one_at_a_time() {
    for scene in scenes() {
        for slot_first in [false, true] {
            let tools = TOOL_SETS[2];
            let what = format!(
                "slot first {slot_first} at scale {} off {:?}",
                scene.s, scene.off
            );
            let mut topo = Topology::new();
            let mut body = scene.block(&mut topo);
            let mut parts = scene.tools(&mut topo, tools);
            if !slot_first {
                parts.reverse();
            }
            for part in parts {
                body = boolean(&mut topo, BooleanOp::Cut, body, part)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
            }
            check_body(&topo, body, scene.s, &what);
            assert_close(
                solid_volume(&topo, body, 0.01 * scene.s).unwrap(),
                cut_volume(tools) * scene.s.powi(3),
                &what,
            );
            check_probes(&topo, body, &scene, tools, &what);
        }
    }
}
