//! Straight spokes fused across the round opening of a plate (an AI-built
//! fan guard: a 40 × 40 × 2 plate with a `R18` opening, spokes 1.5 wide
//! running rim to rim, and a hub).
//!
//! Every such fuse was refused as `ExactOnlyUnattainable`. A spoke's top and
//! bottom faces are coplanar with the plate's, so their long edges reach the
//! plate faces as straight sections. The face splitter's internal-loop path
//! for straight sections on a face with holes treated them as a closed loop
//! inside the face, though each runs across the opening's circle twice: the
//! loop it traced enclosed air, and the shell came out open. The path now
//! declines when a straight section crosses a curved hole edge, leaving the
//! face to the arrangement that weaves the sections through the hole.
//!
//! Each result is read against the closed form at three scales, at the
//! origin and far from it, in both operand orders and through the N-way fuse:
//! strict validation, `solid_volume`, a closed edge-manifold display mesh and
//! ray-cast material probes.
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

const PLATE: f64 = 40.0;
const THICK: f64 = 2.0;
const OPEN_R: f64 = 18.0;
const HUB_R: f64 = 4.5;
const SPOKE_LEN: f64 = 37.0;
const SPOKE_W: f64 = 1.5;
const SCALES: [f64; 3] = [0.01, 1.0, 100.0];
const FAR: [f64; 3] = [600.0, 900.0, -400.0];

/// Area of the disc of radius `r` about the origin between `y0` and `y1`.
fn disc_band(r: f64, y0: f64, y1: f64) -> f64 {
    let f = |y: f64| y * (r * r - y * y).sqrt() + r * r * (y / r).asin();
    f(y1) - f(y0)
}

fn frame_area() -> f64 {
    PLATE * PLATE - PI * OPEN_R * OPEN_R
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

    fn cuboid(&self, topo: &mut Topology, size: [f64; 3], at: [f64; 3]) -> SolidId {
        let b = make_box(topo, size[0] * self.s, size[1] * self.s, size[2] * self.s).unwrap();
        self.place(topo, b, at);
        b
    }

    fn frame(&self, topo: &mut Topology) -> SolidId {
        let plate = self.cuboid(
            topo,
            [PLATE, PLATE, THICK],
            [-PLATE / 2.0, -PLATE / 2.0, 0.0],
        );
        let open = self.cylinder(topo, OPEN_R, THICK + 4.0, [0.0, 0.0, -2.0]);
        boolean(topo, BooleanOp::Cut, plate, open).unwrap()
    }

    /// A spoke along x whose sides lie at `y0` and `y0 + SPOKE_W`.
    fn spoke_x(&self, topo: &mut Topology, y0: f64) -> SolidId {
        self.cuboid(
            topo,
            [SPOKE_LEN, SPOKE_W, THICK],
            [-SPOKE_LEN / 2.0, y0, 0.0],
        )
    }

    fn spoke_y(&self, topo: &mut Topology) -> SolidId {
        self.cuboid(
            topo,
            [SPOKE_W, SPOKE_LEN, THICK],
            [-SPOKE_W / 2.0, -SPOKE_LEN / 2.0, 0.0],
        )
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

/// Probes at mid-thickness over the plate, each clear of every boundary.
fn check_probes(
    topo: &Topology,
    body: SolidId,
    scene: &Scene,
    material: &dyn Fn(f64, f64) -> Option<bool>,
    what: &str,
) {
    let mut read = 0;
    for i in 0..=80 {
        for j in 0..=80 {
            let x = -21.0 + 42.0 * f64::from(i) / 80.0;
            let y = -21.0 + 42.0 * f64::from(j) / 80.0;
            let Some(inside) = material(x, y) else {
                continue;
            };
            let want = if inside {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            let got = classify_point(
                topo,
                body,
                scene.world([x, y, THICK / 2.0]),
                &ClassifyOptions::default(),
            )
            .unwrap();
            assert_eq!(got, want, "{what}: probe ({x}, {y})");
            read += 1;
        }
    }
    assert!(read > 2000, "{what}: only {read} probes read");
}

/// Material of the frame with spokes along x at `bands` and optionally one
/// along y and the hub; `None` within the margin of a boundary.
fn guard_material(x: f64, y: f64, bands: &[f64], cross: bool) -> Option<bool> {
    let m = 0.1;
    let r = x.hypot(y);
    let mut gaps = vec![
        (x.abs() - PLATE / 2.0)
            .max(y.abs() - PLATE / 2.0)
            .max(OPEN_R - r),
    ];
    for &y0 in bands {
        gaps.push(
            (x.abs() - SPOKE_LEN / 2.0)
                .max(y0 - y)
                .max(y - y0 - SPOKE_W),
        );
    }
    if cross {
        gaps.push((y.abs() - SPOKE_LEN / 2.0).max(x.abs() - SPOKE_W / 2.0));
        gaps.push(r - HUB_R);
    }
    if gaps.iter().any(|g| g.abs() < m) {
        return None;
    }
    Some(gaps.iter().any(|&g| g < 0.0))
}

/// One spoke across the opening, centred or off the axis on the side of
/// the opening's seam the plan's spokes lie, fused in both operand orders.
#[test]
fn spoke_fused_across_round_opening() {
    for scene in scenes() {
        for y0 in [-SPOKE_W / 2.0, 6.0, 12.5] {
            for spoke_first in [false, true] {
                let what = format!(
                    "spoke at y {y0} (first {spoke_first}) at scale {} off {:?}",
                    scene.s, scene.off
                );
                let mut topo = Topology::new();
                let frame = scene.frame(&mut topo);
                let spoke = scene.spoke_x(&mut topo, y0);
                let (a, b) = if spoke_first {
                    (spoke, frame)
                } else {
                    (frame, spoke)
                };
                let body = boolean(&mut topo, BooleanOp::Fuse, a, b)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                check_body(&topo, body, scene.s, &what);
                let area = frame_area() + disc_band(OPEN_R, y0, y0 + SPOKE_W);
                assert_close(
                    solid_volume(&topo, body, 0.01 * scene.s).unwrap(),
                    area * THICK * scene.s.powi(3),
                    &what,
                );
                check_probes(
                    &topo,
                    body,
                    &scene,
                    &|x, y| guard_material(x, y, &[y0], false),
                    &what,
                );
            }
        }
    }
}

/// The frame, the hub and two crossed spokes in one N-way fuse, as the fan
/// guard plan does.
#[test]
fn guard_with_hub_and_crossed_spokes() {
    for scene in scenes() {
        let what = format!("guard at scale {} off {:?}", scene.s, scene.off);
        let mut topo = Topology::new();
        let frame = scene.frame(&mut topo);
        let hub = scene.cylinder(&mut topo, HUB_R, THICK, [0.0; 3]);
        let sa = scene.spoke_x(&mut topo, -SPOKE_W / 2.0);
        let sb = scene.spoke_y(&mut topo);
        let body =
            fuse_solids(&mut topo, &[frame, hub, sa, sb]).unwrap_or_else(|e| panic!("{what}: {e}"));
        check_body(&topo, body, scene.s, &what);
        let h = SPOKE_W / 2.0;
        let spokes = 2.0 * disc_band(OPEN_R, -h, h) - SPOKE_W * SPOKE_W;
        let hub_out = PI * HUB_R * HUB_R - (2.0 * disc_band(HUB_R, -h, h) - SPOKE_W * SPOKE_W);
        assert_close(
            solid_volume(&topo, body, 0.01 * scene.s).unwrap(),
            (frame_area() + spokes + hub_out) * THICK * scene.s.powi(3),
            &what,
        );
        check_probes(
            &topo,
            body,
            &scene,
            &|x, y| guard_material(x, y, &[-h], true),
            &what,
        );
    }
}

/// Ready repro (ignored): a spoke off the axis on the other side, `y` from
/// −6 to −4.5, is still refused. Its rulings on the opening's wall lie
/// within a quarter turn below the wall's seam at `+x`; the established
/// splitter discards a wire loop there and the fused shell comes out
/// non-manifold. The failure follows the seam: with the frame turned a half
/// turn the same spoke builds, and turned 30° a spoke at `y = 6` fails too.
#[test]
#[ignore = "ready repro: an off-axis spoke whose rulings lie just below the opening's seam is refused"]
fn spoke_just_below_the_opening_seam() {
    let scene = Scene {
        s: 1.0,
        off: [0.0; 3],
    };
    let y0 = -6.0;
    let mut topo = Topology::new();
    let frame = scene.frame(&mut topo);
    let spoke = scene.spoke_x(&mut topo, y0);
    let body = boolean(&mut topo, BooleanOp::Fuse, frame, spoke).unwrap();
    check_body(&topo, body, 1.0, "spoke at y -6");
    let area = frame_area() + disc_band(OPEN_R, y0, y0 + SPOKE_W);
    assert_close(
        solid_volume(&topo, body, 0.01).unwrap(),
        area * THICK,
        "spoke at y -6",
    );
}
