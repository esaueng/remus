//! A chess rook cut with a cavity and two crossed slots (an AI-built plan:
//! an `R20` base, a cone, a collar and an `R15` top fused, then cut by an
//! `R10` cavity fused with two 6-wide boxes crossing over it).
//!
//! The cut was refused as `ExactOnlyUnattainable` once circle crossings
//! through straight edges counted (#2499). The top cap's circle `r = 10` at
//! `z = 56` meets the cavity wall of the fused tool, and crosses the eight
//! rulings where the slots cut that wall. Before #2499 those crossings were
//! read as a polygon inscribed in the circle and discounted, so the circle
//! stayed whole; counted, they split it into eight arcs. Phase FF kept an
//! arc where its midpoint lay in both faces' boxes, and the wall's box spans
//! the slots' gaps, so the four arcs across the gaps, where the wall has no
//! material, went to the wall, which could then not be partitioned. A
//! cylinder face read exactly by its rulings and coaxial arcs now proves a
//! span of its own cross-section off it.
//!
//! Each result is read against the closed form at three scales, at the
//! origin and far from it, with the plan's slots and wider ones, the
//! cavity's seam in a slot or turned out of it, the pieces fused in other
//! orders and the tools cut one at a time: strict validation,
//! `solid_volume`, a closed edge-manifold display mesh and ray-cast material
//! probes. Two variants refused before #2499 as well (the scene turned about
//! its axis, and wide slots beside a turned seam) are kept as ignored ready
//! repros.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_4, PI};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone, make_cylinder};
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

const SCALES: [f64; 3] = [0.01, 1.0, 100.0];
const FAR: [f64; 3] = [1000.0, -700.0, 1000.0];
/// Slot half widths with the cavity's turn about its axis: the plan's slots
/// with the seam in one (as built) and turned out of them, and slots whose
/// crossing square still lies inside the cavity.
const VARIANTS: [(f64, f64); 3] = [(3.0, 0.0), (3.0, FRAC_PI_4), (6.0, 0.0)];
/// The cone's radius where the collar stands on it.
const CONE_TOP: f64 = 15.0 - 5.0 * 32.0 / 34.0;

/// Area of the disc of radius `r` within `|y| ≤ a`.
fn disc_in_strip(r: f64, a: f64) -> f64 {
    let f = |y: f64| y * (r * r - y * y).sqrt() + r * r * (y / r).asin();
    f(a) - f(-a)
}

/// Base, cone to the collar, `R15` to the top, less the cavity's part in
/// the body and the slots' part in the annulus `10 ≤ r ≤ 15` (their crossing
/// square lies inside the cavity).
fn rook_volume(a: f64) -> f64 {
    let frustum = PI * 32.0 / 3.0 * CONE_TOP.mul_add(CONE_TOP, 15.0f64.mul_add(CONE_TOP, 225.0));
    let annulus = 2.0 * (disc_in_strip(15.0, a) - disc_in_strip(10.0, a));
    PI * 400.0 * 6.0 + frustum + PI * 225.0 * 18.0 - PI * 100.0 * 8.0 - 6.0 * annulus
}

struct Scene {
    s: f64,
    off: [f64; 3],
    turn: f64,
}

impl Scene {
    fn frame(&self) -> Mat4 {
        Mat4::translation(
            self.off[0] * self.s,
            self.off[1] * self.s,
            self.off[2] * self.s,
        ) * Mat4::rotation_z(self.turn)
    }

    fn world(&self, p: [f64; 3]) -> Point3 {
        self.frame()
            .mul_point(Point3::new(p[0] * self.s, p[1] * self.s, p[2] * self.s))
    }

    /// A solid built at the origin, turned about the axis by `spin`, moved
    /// to `at` and placed in the scene.
    fn place(&self, topo: &mut Topology, solid: SolidId, spin: f64, at: [f64; 3]) -> SolidId {
        let local = Mat4::translation(at[0] * self.s, at[1] * self.s, at[2] * self.s)
            * Mat4::rotation_z(spin);
        transform_solid(topo, solid, &(self.frame() * local)).unwrap();
        solid
    }

    fn cylinder(&self, topo: &mut Topology, r: f64, h: f64, spin: f64, z: f64) -> SolidId {
        let c = make_cylinder(topo, r * self.s, h * self.s).unwrap();
        self.place(topo, c, spin, [0.0, 0.0, z])
    }

    fn slab(&self, topo: &mut Topology, size: [f64; 3], at: [f64; 3]) -> SolidId {
        let b = make_box(topo, size[0] * self.s, size[1] * self.s, size[2] * self.s).unwrap();
        self.place(topo, b, 0.0, at)
    }

    /// The four body pieces of the plan, in its order.
    fn body_pieces(&self, topo: &mut Topology) -> [SolidId; 4] {
        let base = self.cylinder(topo, 20.0, 6.0, 0.0, 0.0);
        let cone = make_cone(topo, 15.0 * self.s, 10.0 * self.s, 34.0 * self.s).unwrap();
        let cone = self.place(topo, cone, 0.0, [0.0, 0.0, 6.0]);
        let collar = self.cylinder(topo, 15.0, 4.0, 0.0, 38.0);
        let top = self.cylinder(topo, 15.0, 14.0, 0.0, 42.0);
        [base, cone, collar, top]
    }

    /// The cavity (turned about its axis by `spin`) and the two slots, in
    /// the plan's order.
    fn tool_pieces(&self, topo: &mut Topology, a: f64, spin: f64) -> [SolidId; 3] {
        let cavity = self.cylinder(topo, 10.0, 10.0, spin, 48.0);
        let n1 = self.slab(topo, [40.0, 2.0 * a, 8.0], [-20.0, -a, 50.0]);
        let n2 = self.slab(topo, [2.0 * a, 40.0, 8.0], [-a, -20.0, 50.0]);
        [cavity, n1, n2]
    }
}

fn scenes() -> Vec<Scene> {
    SCALES
        .iter()
        .flat_map(|&s| {
            [
                Scene {
                    s,
                    off: [0.0; 3],
                    turn: 0.0,
                },
                Scene {
                    s,
                    off: FAR,
                    turn: 0.0,
                },
            ]
        })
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

/// Whether `p` (in the unit frame) lies in the rook, or `None` within
/// `margin` of any of its boundaries.
fn rook_holds(p: [f64; 3], a: f64, margin: f64) -> Option<bool> {
    let [x, y, z] = p;
    let r = x.hypot(y);
    let levels = [0.0, 6.0, 38.0, 48.0, 50.0, 56.0];
    if levels.iter().any(|level| (z - level).abs() < margin) {
        return None;
    }
    let reach = if z < 6.0 {
        20.0
    } else if z < 38.0 {
        15.0 - 5.0 * (z - 6.0) / 34.0
    } else {
        15.0
    };
    let walls = [r - reach, r - 10.0, x.abs() - a, y.abs() - a];
    if walls.iter().any(|gap| gap.abs() < margin) {
        return None;
    }
    let body = (0.0..56.0).contains(&z) && r < reach;
    let cavity = z > 48.0 && r < 10.0;
    let slots = z > 50.0 && (x.abs() < a || y.abs() < a);
    Some(body && !cavity && !slots)
}

fn check_probes(topo: &Topology, body: SolidId, scene: &Scene, a: f64, what: &str) {
    let zs = [
        -1.0, 3.0, 10.0, 25.0, 37.0, 40.0, 45.0, 49.0, 51.0, 53.0, 55.0, 57.0,
    ];
    let mut read = 0;
    for i in 0..=14 {
        for j in 0..=14 {
            for z in zs {
                let p = [
                    -21.0 + 3.0 * f64::from(i) + 0.5,
                    -21.0 + 3.0 * f64::from(j) + 0.25,
                    z,
                ];
                let Some(inside) = rook_holds(p, a, 0.25) else {
                    continue;
                };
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
    assert!(read > 1000, "{what}: only {read} probes read");
    // The slots' middles across the rim, and the wall between them.
    for (p, inside) in [
        ([12.5, 0.0, 53.0], false),
        ([0.0, -12.5, 53.0], false),
        ([-12.5, 0.0, 53.0], false),
        ([0.0, 12.5, 53.0], false),
        ([9.0, 9.0, 53.0], true),
        ([-9.0, 9.0, 53.0], true),
        ([0.0, 0.0, 52.0], false),
        ([0.0, 0.0, 47.0], true),
    ] {
        let want = if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        let got = classify_point(topo, body, scene.world(p), &ClassifyOptions::default()).unwrap();
        assert_eq!(got, want, "{what}: probe {p:?}");
    }
}

fn check_rook(topo: &Topology, part: SolidId, scene: &Scene, a: f64, what: &str) {
    check_body(topo, part, scene.s, what);
    assert_close(
        solid_volume(topo, part, 0.01 * scene.s).unwrap(),
        rook_volume(a) * scene.s.powi(3),
        what,
    );
    check_probes(topo, part, scene, a, what);
}

/// The plan: body fused in one call, tools fused in one call, one cut; the
/// cavity's seam in a slot (as built) and turned out of the slots.
#[test]
fn rook_cut_by_cavity_and_crossed_slots() {
    for scene in scenes() {
        for (a, spin) in VARIANTS {
            let what = format!(
                "slots ±{a}, cavity turned {spin}, scale {} off {:?}",
                scene.s, scene.off
            );
            build_and_check(&scene, a, spin, &what);
        }
    }
}

/// The plan's body and tools at `scene`, cut, and checked.
fn build_and_check(scene: &Scene, a: f64, spin: f64, what: &str) {
    let mut topo = Topology::new();
    let pieces = scene.body_pieces(&mut topo);
    let body = fuse_solids(&mut topo, &pieces).unwrap();
    let tool_pieces = scene.tool_pieces(&mut topo, a, spin);
    let tools = fuse_solids(&mut topo, &tool_pieces).unwrap_or_else(|e| panic!("{what}: {e}"));
    let part =
        boolean(&mut topo, BooleanOp::Cut, body, tools).unwrap_or_else(|e| panic!("{what}: {e}"));
    check_rook(&topo, part, scene, a, what);
}

/// Ready repro, refused before #2499 too: the whole scene turned about the
/// rook's axis, where the tools' own fuse is refused.
#[test]
#[ignore = "ready repro: the tool fuse of boxes turned off the axes is refused"]
fn rook_turned_about_its_axis() {
    let scene = Scene {
        s: 1.0,
        off: FAR,
        turn: 0.3,
    };
    build_and_check(&scene, 3.0, 0.0, "rook turned 0.3");
}

/// Ready repro, refused before #2499 too: slots ±6 with the cavity's seam
/// turned out of them, at the origin (an open six-face growth shell).
#[test]
#[ignore = "ready repro: assembly leaves an open six-face growth shell"]
fn wide_slots_beside_a_turned_seam() {
    let scene = Scene {
        s: 1.0,
        off: [0.0; 3],
        turn: 0.0,
    };
    build_and_check(&scene, 6.0, FRAC_PI_4, "slots ±6, cavity turned π/4");
}

/// The tools and the body fused in other orders.
#[test]
fn rook_with_pieces_fused_in_other_orders() {
    let orders: [([usize; 4], [usize; 3]); 3] = [
        ([3, 2, 1, 0], [1, 2, 0]),
        ([0, 1, 2, 3], [2, 0, 1]),
        ([2, 0, 3, 1], [0, 2, 1]),
    ];
    for scene in [
        Scene {
            s: 1.0,
            off: [0.0; 3],
            turn: 0.0,
        },
        Scene {
            s: 1.0,
            off: FAR,
            turn: 0.0,
        },
    ] {
        for (body_order, tool_order) in orders {
            let a = 3.0;
            let what = format!(
                "body {body_order:?} tools {tool_order:?} off {:?}",
                scene.off
            );
            let mut topo = Topology::new();
            let pieces = scene.body_pieces(&mut topo);
            let body = fuse_solids(&mut topo, &body_order.map(|i| pieces[i])).unwrap();
            let tool_pieces = scene.tool_pieces(&mut topo, a, 0.0);
            let tools = fuse_solids(&mut topo, &tool_order.map(|i| tool_pieces[i])).unwrap();
            let part = boolean(&mut topo, BooleanOp::Cut, body, tools)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            check_rook(&topo, part, &scene, a, &what);
        }
    }
}

/// The cavity cut first, then each slot on its own.
#[test]
fn rook_cut_one_tool_at_a_time() {
    for scene in scenes() {
        let a = 3.0;
        let what = format!("one at a time, scale {} off {:?}", scene.s, scene.off);
        let mut topo = Topology::new();
        let pieces = scene.body_pieces(&mut topo);
        let mut part = fuse_solids(&mut topo, &pieces).unwrap();
        for tool in scene.tool_pieces(&mut topo, a, 0.0) {
            part = boolean(&mut topo, BooleanOp::Cut, part, tool)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
        }
        check_rook(&topo, part, &scene, a, &what);
    }
}
