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
//! `x = 21` one unit left of the straddled hole's axis. Controls move the
//! box side clear of the hole (`x = 24`), tangent to it (`x = 20.5`) and
//! through its axis (`x = 22`). Every operation is read against the closed
//! form at three scales, at the origin and far from it: strict validation,
//! `solid_volume`, a closed edge-manifold display mesh and ray-cast material
//! probes. The tangent control's intersection pinches along the contact
//! line (the material either side of it meets in two cusps), so its mesh
//! may run edges there non-manifold; the control may also refuse with both
//! operands unchanged, as the plate-first operations are on `main` at a
//! hundredth of the scale at the origin.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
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
const BOX_SIDE: f64 = 21.0;
const BOX_LO: [f64; 3] = [BOX_SIDE, -1.0, -0.5];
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

/// The box with its side plane at `x = side`.
fn box_lo(side: f64) -> [f64; 3] {
    [side, BOX_LO[1], BOX_LO[2]]
}

/// Area of the hole's disc on the box's side of `x = side`.
fn hole_in_box(side: f64) -> f64 {
    let h = side - STRADDLED.0; // signed offset of the chord from the axis
    if h >= R {
        return 0.0;
    }
    if h <= -R {
        return PI * R * R;
    }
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

/// Closed-form volumes `(plate, box, plate ∩ box)` for `holes` drilled and
/// the box side at `x = side`.
fn volumes(holes: usize, side: f64) -> (f64, f64, f64) {
    let plate = (holes as f64).mul_add(-PI * R * R * PLATE[2], PLATE[0] * PLATE[1] * PLATE[2]);
    let block = (BOX_HI[0] - side) * (BOX_HI[1] - BOX_LO[1]) * (BOX_HI[2] - BOX_LO[2]);
    let common = (PLATE[0] - side).mul_add(PLATE[1] * PLATE[2], -hole_in_box(side) * PLATE[2]);
    (plate, block, common)
}

/// With `contact`, the box side at `x = contact` touches the hole along a
/// line: the material either side of it meets there in two cusps, and the
/// display mesh may run edges along that line non-manifold, nowhere else.
fn check_body(
    topo: &Topology,
    body: SolidId,
    scene: &Scene,
    want: f64,
    contact: Option<f64>,
    what: &str,
) {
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
    let Some(side) = contact else {
        assert_eq!(
            (census.boundary_edges, census.non_manifold_edges),
            (0, 0),
            "{what}: open or non-manifold display mesh"
        );
        return;
    };
    assert_eq!(census.boundary_edges, 0, "{what}: open display mesh");
    let mut uses = std::collections::BTreeMap::new();
    for t in mesh.indices.chunks_exact(3) {
        for (i, j) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            *uses.entry((i.min(j), i.max(j))).or_insert(0_usize) += 1;
        }
    }
    let line = scene.world([side, STRADDLED.1, 0.0]);
    let on_line = |k: u32| {
        let p = mesh.positions[k as usize];
        (p.x() - line.x()).abs() <= 1e-3 * scene.s && (p.y() - line.y()).abs() <= 1e-3 * scene.s
    };
    for (&(i, j), &n) in &uses {
        assert!(
            n <= 2 || (on_line(i) && on_line(j)),
            "{what}: non-manifold mesh edge off the contact line"
        );
    }
}

/// Material probes read in closed form and kept only where they lie a
/// fifth of a unit clear of every face (the plate's, the holes' walls and
/// the box's): in the straddled hole either side of the box side, in the
/// plate either side, in the box above the plate, and outside everything.
#[allow(clippy::too_many_arguments)]
fn check_probes(
    topo: &Topology,
    body: SolidId,
    scene: &Scene,
    op: BooleanOp,
    plate_first: bool,
    holes: &[(f64, f64)],
    side: f64,
    what: &str,
) {
    const CLEAR: f64 = 0.2;
    let lo = box_lo(side);
    let (hx, hy) = STRADDLED;
    let candidates = [
        [hx - 1.25, hy, 1.5],
        [hx - 0.5, hy, 1.5],
        [hx + 0.5, hy, 1.5],
        [hx + 1.25, hy, 1.5],
        [hx - 1.5, hy + 2.5, 1.5],
        [hx + 0.5, hy + 2.5, 1.5],
        [10.0, 2.5, 1.5],
        [27.0, 5.0, 4.0],
        [33.0, 5.0, 1.5],
        [10.0, 5.0, 4.0],
    ];
    let mut read = 0;
    for p in candidates {
        // Signed clearance from a box `[a, b]` (positive inside).
        let slab = |a: [f64; 3], b: [f64; 3]| {
            (0..3)
                .map(|k| (p[k] - a[k]).min(b[k] - p[k]))
                .fold(f64::INFINITY, f64::min)
        };
        let plate_slab = slab([0.0; 3], PLATE);
        // Signed clearance from the nearest hole wall (positive in the hole).
        let hole = holes
            .iter()
            .map(|&(x, y)| R - (p[0] - x).hypot(p[1] - y))
            .fold(f64::NEG_INFINITY, f64::max);
        let box_slab = slab(lo, BOX_HI);
        if plate_slab.abs() < CLEAR || hole.abs() < CLEAR || box_slab.abs() < CLEAR {
            continue;
        }
        read += 1;
        let in_plate = plate_slab > 0.0 && hole < 0.0;
        let in_box = box_slab > 0.0;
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
    assert!(read >= 6, "{what}: only {read} probes clear of every face");
}

/// Runs every operation; with `may_refuse`, an exact-only refusal is
/// accepted when it leaves both operands as they were, but most cases must
/// still build.
fn run(holes: &[(f64, f64)], side: f64, may_refuse: bool) {
    let (plate_volume, box_volume, common) = volumes(holes.len(), side);
    let mut built = 0;
    let mut refused = 0;
    for scene in scenes() {
        let cases = [
            (BooleanOp::Fuse, true, plate_volume + box_volume - common),
            (BooleanOp::Intersect, true, common),
            (BooleanOp::Cut, true, plate_volume - common),
            (BooleanOp::Cut, false, box_volume - common),
        ];
        for (op, plate_first, want) in cases {
            let what = format!(
                "{op:?} (plate first: {plate_first}) with {} hole(s), box side at x = {side}, \
                 at scale {} off {:?}",
                holes.len(),
                scene.s,
                scene.off
            );
            let mut topo = Topology::new();
            let plate = scene.plate(&mut topo, holes);
            let block = scene.block(&mut topo, box_lo(side), BOX_HI);
            let (a, b) = if plate_first {
                (plate, block)
            } else {
                (block, plate)
            };
            let result = if may_refuse {
                match boolean_with_context(&mut topo, op, a, b, &context()) {
                    Ok(outcome) => {
                        assert!(
                            matches!(outcome.quality, BooleanQuality::Exact),
                            "{what}: not exact"
                        );
                        outcome.solid
                    }
                    Err(e) => {
                        assert!(
                            matches!(e, OperationsError::ExactOnlyUnattainable { .. }),
                            "{what}: {e}"
                        );
                        let (va, vb) = if plate_first {
                            (plate_volume, box_volume)
                        } else {
                            (box_volume, plate_volume)
                        };
                        check_body(
                            &topo,
                            a,
                            &scene,
                            va,
                            None,
                            &format!("{what}: first operand"),
                        );
                        check_body(
                            &topo,
                            b,
                            &scene,
                            vb,
                            None,
                            &format!("{what}: second operand"),
                        );
                        refused += 1;
                        continue;
                    }
                }
            } else {
                exact(&mut topo, op, a, b, &what)
            };
            // Only the intersection keeps material on both sides of the
            // contact line.
            let contact = (may_refuse && op == BooleanOp::Intersect).then_some(side);
            check_body(&topo, result, &scene, want, contact, &what);
            check_probes(&topo, result, &scene, op, plate_first, holes, side, &what);
            built += 1;
        }
    }
    assert!(
        built >= 3 * refused,
        "{built} built against {refused} refused with the box side at x = {side}"
    );
}

/// One hole straddled by the box side: every operation was refused.
#[test]
fn box_side_across_the_only_hole() {
    run(&[STRADDLED], BOX_SIDE, false);
}

/// A row of holes, the last straddled by the box side: the union came back
/// with misoriented faces and the hole's wall missing.
#[test]
fn box_side_across_the_last_of_a_row_of_holes() {
    run(&[(6.0, 5.0), (14.0, 5.0), STRADDLED], BOX_SIDE, false);
}

/// Control: the box side clear of the hole, the hole wholly outside the box.
#[test]
fn box_side_clear_of_the_hole() {
    run(&[STRADDLED], 24.0, false);
}

/// Control: the box side through the hole's axis, half the hole in the box.
#[test]
fn box_side_through_the_hole_axis() {
    run(&[STRADDLED], STRADDLED.0, false);
}

/// Control: the box side tangent to the hole's wall, the hole wholly in the
/// box but for the line where the side touches it. A refusal must leave
/// both operands unchanged (see the module notes).
#[test]
fn box_side_tangent_to_the_hole() {
    run(&[STRADDLED], STRADDLED.0 - R, true);
}
