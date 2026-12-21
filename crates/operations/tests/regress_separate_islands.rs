//! Regression: a ball floating in the spherical cavity of a hollowed box,
//! fused with it (brep-conformance `booleans/sequences/separate-islands`).
//!
//! The union is two lumps: the box with its cavity, and the ball in that
//! cavity's air. The exact engine assembled it right (the box and the ball in
//! the outer shell, the cavity an inner shell), but the multi-region
//! acceptance gate read the ball as nested in the box by ray parity against
//! the box's outer faces alone, never the cavity, and refused it as "a blob
//! inside another piece". The gate now reads a nested piece against the
//! solid's cavities too: it is a separate lump when it crosses no cavity and
//! a probe on it, clear of every surface read, stands in one.
//!
//! Every union is held to its closed-form volume, both validators, a closed
//! manifold mesh, its Betti numbers (two pieces, one void, where the reader answers) and ray-cast
//! probes in the ball, in the gap round it, in the box's material and
//! outside, at three scales, near and far from the origin, in both operand
//! orders. A ball crossing the cavity wall still fuses into one lump.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_sphere};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::{solid_betti_numbers, validate_solid};
use remus_topology::Topology;
use remus_topology::solid::SolidId;

fn exact_only() -> OperationContext {
    let mut ctx = OperationContext::new();
    ctx.fallback = FallbackPolicy::ExactOnly;
    ctx.with_touching_results(true)
}

fn sphere_at(topo: &mut Topology, c: [f64; 3], r: f64) -> SolidId {
    let s = make_sphere(topo, r, 32).unwrap();
    transform_solid(topo, s, &Mat4::translation(c[0], c[1], c[2])).unwrap();
    s
}

fn box_at(topo: &mut Topology, lo: [f64; 3], w: f64) -> SolidId {
    let b = make_box(topo, w, w, w).unwrap();
    transform_solid(topo, b, &Mat4::translation(lo[0], lo[1], lo[2])).unwrap();
    b
}

/// One island case: a cube of side `w` at `lo`, hollowed by a ball of radius
/// `cavity` at its centre, and a ball of radius `rad` at `at`.
struct Island {
    lo: [f64; 3],
    w: f64,
    cavity: f64,
    at: [f64; 3],
    rad: f64,
}

impl Island {
    /// The suite's generator, from its fractions, scaled by `s` and moved to
    /// `lo`.
    fn drawn(
        w: f64,
        cavity_frac: f64,
        rad_frac: f64,
        e_frac: f64,
        turn: f64,
        s: f64,
        lo: [f64; 3],
    ) -> Self {
        let (w, c) = (w * s, w * s / 2.0);
        let cavity = c * cavity_frac;
        let rad = cavity * rad_frac;
        let e = (cavity - rad) * e_frac;
        let at = [
            lo[0] + c + e * turn.cos(),
            lo[1] + c + e * turn.sin(),
            lo[2] + c,
        ];
        Self {
            lo,
            w,
            cavity,
            at,
            rad,
        }
    }

    fn centre(&self) -> [f64; 3] {
        [
            self.lo[0] + self.w / 2.0,
            self.lo[1] + self.w / 2.0,
            self.lo[2] + self.w / 2.0,
        ]
    }

    fn build(&self, topo: &mut Topology, island_first: bool) -> Result<SolidId, String> {
        let ctx = exact_only();
        let bx = box_at(topo, self.lo, self.w);
        let cav = sphere_at(topo, self.centre(), self.cavity);
        let shell = boolean_with_context(topo, BooleanOp::Cut, bx, cav, &ctx)
            .map_err(|e| format!("hollow: {e}"))?
            .solid;
        let island = sphere_at(topo, self.at, self.rad);
        let (a, b) = if island_first {
            (island, shell)
        } else {
            (shell, island)
        };
        let out = boolean_with_context(topo, BooleanOp::Fuse, a, b, &ctx)
            .map_err(|e| format!("union: {e}"))?;
        assert!(matches!(out.quality, BooleanQuality::Exact));
        Ok(out.solid)
    }

    fn volume(&self) -> f64 {
        self.w.powi(3) - 4.0 / 3.0 * PI * (self.cavity.powi(3) - self.rad.powi(3))
    }
}

fn check(what: &str, topo: &Topology, body: SolidId, case: &Island) {
    let report = validate_solid(topo, body).unwrap();
    assert!(report.is_valid(), "{what}: {:#?}", report.issues);
    assert_eq!(
        topo.solid(body).unwrap().inner_shells().len(),
        1,
        "{what}: cavity shells"
    );
    // Two pieces, one void. The Betti reader cannot yet certify that the
    // island's box, inside the hollow box's, holds no contact, and refuses.
    match solid_betti_numbers(topo, body) {
        Ok(betti) => assert_eq!(betti, [2, 0, 1], "{what}: Betti numbers"),
        Err(e) => assert!(
            matches!(e, remus_operations::OperationsError::Unsupported { .. }),
            "{what}: {e}"
        ),
    }
    let volume = case.volume();
    let mesh = tessellate_solid(topo, body, 0.002 * case.w).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{what}: open mesh");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{what}: non-manifold mesh"
    );
    let mass = mass_properties(topo, body).unwrap().mass;
    assert!(
        (mass - volume).abs() <= 1e-9 * volume,
        "{what}: volume {mass} vs {volume}"
    );
    let c = case.centre();
    let p = |v: [f64; 3]| Point3::new(v[0], v[1], v[2]);
    // The gap between the ball and the cavity wall, on the side away from the
    // ball's offset (or anywhere when it is centred).
    let (dx, dy) = (case.at[0] - c[0], case.at[1] - c[1]);
    let off = dx.hypot(dy);
    let (ux, uy) = if off > 1e-12 {
        (-dx / off, -dy / off)
    } else {
        (1.0, 0.0)
    };
    let gap_r = f64::midpoint(case.cavity, case.rad - off);
    let probes = [
        (p(case.at), true),
        (p([c[0] + ux * gap_r, c[1] + uy * gap_r, c[2]]), false),
        (
            p([c[0], c[1], c[2] + f64::midpoint(case.cavity, case.w / 2.0)]),
            true,
        ),
        (p([case.lo[0] - 0.1 * case.w, c[1], c[2]]), false),
    ];
    for (q, inside) in probes {
        let got = classify_point(topo, body, q, &ClassifyOptions::default()).unwrap();
        let want = if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(got, want, "{what}: probe {q:?}");
    }
}

/// The suite's seed-1 cases at their own sizes, and a sweep of the generator's
/// range at four scales (down to the suite's smallest, a 0.0022 box), at the
/// origin and far from it, both operand orders.
#[test]
fn ball_in_cavity_unions_to_two_lumps() {
    let mut cases = vec![Island {
        lo: [0.0; 3],
        w: 10.436_472_246_484_787,
        cavity: 4.078_055_667_932_62,
        at: [
            5.577_788_463_353_158,
            6.038_462_847_555_064,
            5.218_236_123_242_393,
        ],
        rad: 2.832_708_180_455_629_3,
    }];
    for s in [2e-4, 0.01, 1.0, 100.0] {
        for lo in [[0.0; 3], [-700.0 * s, 300.0 * s, 45.0 * s]] {
            for (cf, rf, ef, turn) in [
                (0.4, 0.2, 0.0, 0.0),
                (0.8, 0.7, 0.8, 1.0),
                // Gap 0.15 of the clearance: 4e-5 on the 0.0022 box, under
                // the 1e-4 chord floor the gate once meshed with.
                (0.8, 0.7, 0.85, 1.0),
                (0.5, 0.3, 0.79, 2.5),
            ] {
                cases.push(Island::drawn(11.0, cf, rf, ef, turn, s, lo));
            }
        }
    }
    for (k, case) in cases.iter().enumerate() {
        for island_first in [false, true] {
            let what = format!("case {k} island_first {island_first}");
            let mut topo = Topology::new();
            let body = case
                .build(&mut topo, island_first)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            check(&what, &topo, body, case);
        }
    }
}

/// Control: a ball reaching through the cavity wall into the box's material
/// is no island. The exact engine refuses this fuse (as it did before the
/// gate read cavities); whatever it builds must be one lump holding the ball,
/// never two pieces.
#[test]
fn ball_through_cavity_wall_is_never_two_lumps() {
    let mut topo = Topology::new();
    let ctx = exact_only();
    let bx = box_at(&mut topo, [0.0; 3], 10.0);
    let cav = sphere_at(&mut topo, [5.0; 3], 3.0);
    let shell = boolean_with_context(&mut topo, BooleanOp::Cut, bx, cav, &ctx)
        .unwrap()
        .solid;
    let ball = sphere_at(&mut topo, [7.0, 5.0, 5.0], 1.5);
    let Ok(out) = boolean_with_context(&mut topo, BooleanOp::Fuse, shell, ball, &ctx) else {
        return;
    };
    let body = out.solid;
    let report = validate_solid(&topo, body).unwrap();
    assert!(report.is_valid(), "{:#?}", report.issues);
    if let Ok(betti) = solid_betti_numbers(&topo, body) {
        assert_eq!(betti, [1, 0, 1]);
    }
    let probe = |q: Point3| classify_point(&topo, body, q, &ClassifyOptions::default()).unwrap();
    assert_eq!(
        probe(Point3::new(7.0, 5.0, 5.0)),
        PointClassification::Inside
    );
    assert_eq!(
        probe(Point3::new(3.0, 5.0, 5.0)),
        PointClassification::Outside
    );
}
