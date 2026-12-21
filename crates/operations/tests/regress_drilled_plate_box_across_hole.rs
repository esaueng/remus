//! A box whose side plane crosses a hole drilled through a plate (the
//! conformance suite's `booleans/sequences/drilled-plates`).
//!
//! Phase FF clipped each plate-face × box-side line to the plate face's
//! outer outline only, so the lines along the plate's top and bottom ran
//! across the hole and reached the box side whole. There they ran past the
//! two rulings where the hole's wall meets the box side, ending nowhere the
//! box side's other sections met them; its loops never closed. With one hole
//! every operation was refused; with several the union came back with a
//! spurious face, the hole's wall missing and eight shared edges run the same
//! way by both their faces (a volume `−112` off by inclusion–exclusion). The
//! lines are now cut where they cross a hole of either planar face.
//!
//! The plate `[0, 32] × [0, 10] × [0, 3]` is drilled through with radius
//! `1.5` at `(22, 5)` (and, in the drilled-row variant, at `(6, 5)` and
//! `(14, 5)`); the box `[21, 34] × [−1, 11] × [−0.5, 4.5]` has its side
//! `x = 21` one unit left of the straddled hole's axis. Every operation is
//! read against the closed form at three scales, at the origin and far from
//! it: strict validation, `solid_volume`, a closed edge-manifold display mesh
//! and ray-cast material probes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

const PLATE: [f64; 3] = [32.0, 10.0, 3.0];
const R: f64 = 1.5;
const STRADDLED: (f64, f64) = (22.0, 5.0);
const BOX_LO: [f64; 3] = [21.0, -1.0, -0.5];
const BOX_HI: [f64; 3] = [34.0, 11.0, 4.5];
const SCALES: [f64; 3] = [0.01, 1.0, 100.0];
const FAR: [f64; 3] = [1000.0, -2000.0, 500.0];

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

    fn block(&self, topo: &mut Topology, lo: [f64; 3], hi: [f64; 3]) -> SolidId {
        let b = make_box(
            topo,
            (hi[0] - lo[0]) * self.s,
            (hi[1] - lo[1]) * self.s,
            (hi[2] - lo[2]) * self.s,
        )
        .unwrap();
        self.place(topo, b, lo);
        b
    }

    /// The plate drilled through at each of `holes`.
    fn plate(&self, topo: &mut Topology, holes: &[(f64, f64)]) -> SolidId {
        let mut plate = self.block(topo, [0.0; 3], PLATE);
        for &(x, y) in holes {
            let drill = make_cylinder(topo, R * self.s, (PLATE[2] + 2.0) * self.s).unwrap();
            self.place(topo, drill, [x, y, -1.0]);
            plate = exact(topo, BooleanOp::Cut, plate, drill, "drilling the plate");
        }
        plate
    }
}

fn scenes() -> Vec<Scene> {
    SCALES
        .iter()
        .flat_map(|&s| [Scene { s, off: [0.0; 3] }, Scene { s, off: FAR }])
        .collect()
}

fn context() -> OperationContext {
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    context.with_touching_results(true)
}

fn exact(topo: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId, what: &str) -> SolidId {
    let outcome =
        boolean_with_context(topo, op, a, b, &context()).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(
        matches!(outcome.quality, BooleanQuality::Exact),
        "{what}: not exact"
    );
    outcome.solid
}

/// Area of the hole's disc on the box's side of `x = BOX_LO[0]`.
fn hole_in_box() -> f64 {
    let h = BOX_LO[0] - STRADDLED.0; // signed offset of the chord from the axis
    // The segment beyond a chord at distance `|h|` from the centre.
    let a = h.abs();
    let segment = (a / R)
        .acos()
        .mul_add(R * R, -a * a.mul_add(-a, R * R).sqrt());
    if h < 0.0 {
        PI * R * R - segment
    } else {
        segment
    }
}

/// Closed-form volumes `(plate, box, plate ∩ box)` for `holes` drilled.
fn volumes(holes: usize) -> (f64, f64, f64) {
    let plate = (holes as f64).mul_add(-PI * R * R * PLATE[2], PLATE[0] * PLATE[1] * PLATE[2]);
    let block = (BOX_HI[0] - BOX_LO[0]) * (BOX_HI[1] - BOX_LO[1]) * (BOX_HI[2] - BOX_LO[2]);
    let common = (PLATE[0] - BOX_LO[0]).mul_add(PLATE[1] * PLATE[2], -hole_in_box() * PLATE[2]);
    (plate, block, common)
}

fn check_body(topo: &Topology, body: SolidId, scene: &Scene, want: f64, what: &str) {
    let report = validate_solid(topo, body).unwrap();
    assert!(
        report.is_valid(),
        "{what}: invalid B-rep: {:?}",
        report.issues
    );
    let got = solid_volume(topo, body, 0.01 * scene.s).unwrap();
    let want = want * scene.s.powi(3);
    assert!(
        (got - want).abs() <= 1e-8 * want.abs(),
        "{what}: volume {got} against {want}"
    );
    let (mesh, _) =
        tessellate_solid_grouped_with_tolerance(topo, body, 0.05 * scene.s, DEFAULT_ANGULAR_TOL)
            .unwrap();
    let census = edge_census(&mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{what}: open or non-manifold display mesh"
    );
}

/// Material probes, each read clear of every face by a quarter unit: in the
/// straddled hole on either side of the box side, in the plate on either
/// side, in the box above the plate, and outside everything.
fn check_probes(
    topo: &Topology,
    body: SolidId,
    scene: &Scene,
    op: BooleanOp,
    plate_first: bool,
    what: &str,
) {
    let (hx, hy) = STRADDLED;
    // (point, in the plate, in the box)
    let probes = [
        ([hx - 1.25, hy, 1.5], false, false), // the hole, left of the box side
        ([hx + 0.5, hy, 1.5], false, true),   // the hole, in the box
        ([hx - 1.5, hy + 2.5, 1.5], true, false),
        ([hx + 0.5, hy + 2.5, 1.5], true, true),
        ([10.0, 2.5, 1.5], true, false),
        ([27.0, 5.0, 4.0], false, true),
        ([33.0, 5.0, 1.5], false, true),
        ([10.0, 5.0, 4.0], false, false),
    ];
    for (p, in_plate, in_box) in probes {
        let (in_a, in_b) = if plate_first {
            (in_plate, in_box)
        } else {
            (in_box, in_plate)
        };
        let inside = match op {
            BooleanOp::Fuse => in_a || in_b,
            BooleanOp::Intersect => in_a && in_b,
            BooleanOp::Cut => in_a && !in_b,
        };
        let want = if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        let got = classify_point(topo, body, scene.world(p), &ClassifyOptions::default()).unwrap();
        assert_eq!(got, want, "{what}: probe {p:?}");
    }
}

fn run(holes: &[(f64, f64)]) {
    let (plate_volume, box_volume, common) = volumes(holes.len());
    for scene in scenes() {
        let cases = [
            (BooleanOp::Fuse, true, plate_volume + box_volume - common),
            (BooleanOp::Intersect, true, common),
            (BooleanOp::Cut, true, plate_volume - common),
            (BooleanOp::Cut, false, box_volume - common),
        ];
        for (op, plate_first, want) in cases {
            let what = format!(
                "{op:?} (plate first: {plate_first}) with {} hole(s) at scale {} off {:?}",
                holes.len(),
                scene.s,
                scene.off
            );
            let mut topo = Topology::new();
            let plate = scene.plate(&mut topo, holes);
            let block = scene.block(&mut topo, BOX_LO, BOX_HI);
            let (a, b) = if plate_first {
                (plate, block)
            } else {
                (block, plate)
            };
            let result = exact(&mut topo, op, a, b, &what);
            check_body(&topo, result, &scene, want, &what);
            check_probes(&topo, result, &scene, op, plate_first, &what);
        }
    }
}

/// One hole straddled by the box side: every operation was refused.
#[test]
fn box_side_across_the_only_hole() {
    run(&[STRADDLED]);
}

/// A row of holes, the last straddled by the box side: the union came back
/// with misoriented faces and the hole's wall missing.
#[test]
fn box_side_across_the_last_of_a_row_of_holes() {
    run(&[(6.0, 5.0), (14.0, 5.0), STRADDLED]);
}
