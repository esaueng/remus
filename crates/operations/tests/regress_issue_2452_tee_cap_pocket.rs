//! A small pocket cut into the annular end cap of a hollow pipe tee (#2452).
//!
//! The tee is #2429's equal tee as #2440 builds it: an r15 run along x from
//! −50 to 50 fused with an r15 branch 40 tall along z, then bored r12 through
//! both. Each end cap of the run is an annulus whose outline and bore are four
//! quarter arcs (the fuse splits the rims where the branch meets them).
//!
//! A 1 × 1 box cutting into a cap at 45° round the run's axis, flush with the
//! cap or standing out of it, crosses the cap along the four sides of a
//! square. On a plane face with holes, a straight section is clipped to the
//! outline by the outermost pair of crossings of its LINE with the outline's
//! chords, wherever along the line they fall. At 45° the lines of the
//! square's sides cross the quarter arcs' chords only behind the square, so
//! that pair clamped to an empty window and every side was dropped. A flush
//! box then came back as a success: the cap whole, a separate 1 × 1 face over
//! its opening wound like the cap, the strict validator reporting four
//! inconsistently oriented edges and the volume up by 100/3 − depth. A box
//! standing out of the cap was refused as exact-only. A section whose line
//! crosses an outline of lines and trimmed circular arcs only at or beyond
//! one of its ends now lies wholly inside or outside it, as its midpoint read
//! on the outline's own lines and arcs says.
//!
//! Every pocket here lies wholly in the cap's material, so the cut removes
//! exactly the box's overlap with the run: held to that closed form, to the
//! strict validator, to a closed manifold mesh, to the face census (the cap
//! keeps a square hole, the pocket adds four walls and a floor) and to
//! material probes in, beside and under the pocket. The controls: the same
//! pocket near the cap's 0° vertex (which the phantom crossings happened to
//! bracket), a box wholly in the bore (nothing removed), and the tee with no
//! bore, whose cap has no hole.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::FRAC_PI_2;

use remus_check::classify::PointClassification::{self, Inside, Outside};
use remus_check::classify::{ClassifyOptions, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;

const RUN_RADIUS: f64 = 15.0;
const BORE_RADIUS: f64 = 12.0;
const HALF_LENGTH: f64 = 50.0;
const BRANCH_HEIGHT: f64 = 40.0;

/// A cylinder along x from `x0` to `x0 + length`, axis through the origin.
fn run_cylinder(topo: &mut Topology, radius: f64, x0: f64, length: f64) -> SolidId {
    let solid = make_cylinder(topo, radius, length).unwrap();
    transform_solid(topo, solid, &Mat4::rotation_y(FRAC_PI_2)).unwrap();
    transform_solid(topo, solid, &Mat4::translation(x0, 0.0, 0.0)).unwrap();
    solid
}

/// The tee, bored (`hollow`) or solid.
fn tee(topo: &mut Topology, hollow: bool) -> SolidId {
    let run = run_cylinder(topo, RUN_RADIUS, -HALF_LENGTH, 2.0 * HALF_LENGTH);
    let branch = make_cylinder(topo, RUN_RADIUS, BRANCH_HEIGHT).unwrap();
    let solid = boolean(topo, BooleanOp::Fuse, run, branch).unwrap();
    if !hollow {
        return solid;
    }
    let overrun = RUN_RADIUS;
    let bore = run_cylinder(
        topo,
        BORE_RADIUS,
        -HALF_LENGTH - overrun,
        2.0f64.mul_add(HALF_LENGTH, 2.0 * overrun),
    );
    let solid = boolean(topo, BooleanOp::Cut, solid, bore).unwrap();
    let bore = make_cylinder(topo, BORE_RADIUS, BRANCH_HEIGHT + overrun).unwrap();
    boolean(topo, BooleanOp::Cut, solid, bore).unwrap()
}

fn classify(topo: &Topology, solid: SolidId, p: Point3) -> PointClassification {
    let options = ClassifyOptions {
        tolerance: 1e-7,
        ..Default::default()
    };
    classify_point(topo, solid, p, &options).unwrap()
}

/// A pocket cut into the cap at `x = cap`, its `1 × 1` mouth at `(y, z)`,
/// `depth` into the run and `standout` out of it.
struct Pocket {
    cap: f64,
    y: f64,
    z: f64,
    depth: f64,
    standout: f64,
}

impl Pocket {
    /// Inward from the cap along x.
    fn inward(&self) -> f64 {
        -self.cap.signum()
    }

    /// The tool box's x range.
    fn x_range(&self) -> (f64, f64) {
        let inner = self.inward().mul_add(self.depth, self.cap);
        let outer = self.inward().mul_add(-self.standout, self.cap);
        (inner.min(outer), inner.max(outer))
    }
}

/// Cut `pocket` from a copy of `source` and hold the result to the closed
/// form. The mouth lies wholly in the cap's material.
fn cut_and_check(source: &Topology, solid: SolidId, pocket: &Pocket) {
    let mut topo = source.clone();
    let before = solid_volume(&topo, solid, 0.01).unwrap();
    let faces_before = solid_faces(&topo, solid).unwrap().len();
    let (x0, x1) = pocket.x_range();
    let tool = make_box(&mut topo, x1 - x0, 1.0, 1.0).unwrap();
    transform_solid(&mut topo, tool, &Mat4::translation(x0, pocket.y, pocket.z)).unwrap();
    let label = format!(
        "pocket at x = {}, (y, z) = ({}, {}), depth {}, standout {}",
        pocket.cap, pocket.y, pocket.z, pocket.depth, pocket.standout
    );
    let result = boolean(&mut topo, BooleanOp::Cut, solid, tool)
        .unwrap_or_else(|e| panic!("{label}: refused: {e}"));

    let report = validate_solid(&topo, result).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let removed = before - solid_volume(&topo, result, 0.01).unwrap();
    assert!(
        (removed - pocket.depth).abs() <= 1e-7,
        "{label}: removed {removed}, expected {}",
        pocket.depth
    );
    // The cap keeps a square hole; the pocket adds four walls and a floor.
    assert_eq!(
        solid_faces(&topo, result).unwrap().len(),
        faces_before + 5,
        "{label}"
    );
    let mesh = tessellate_solid(&topo, result, 0.05).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{label}: open mesh");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{label}: non-manifold mesh"
    );

    let inward = pocket.inward();
    let at = |depth: f64, dy: f64, dz: f64| {
        Point3::new(
            inward.mul_add(depth, pocket.cap),
            pocket.y + dy,
            pocket.z + dz,
        )
    };
    // In the pocket, beside it in the cap, and under its floor.
    assert_eq!(
        classify(&topo, result, at(0.5 * pocket.depth, 0.5, 0.5)),
        Outside,
        "{label}: pocket"
    );
    for (dy, dz) in [(-0.25, 0.5), (1.25, 0.5), (0.5, -0.25), (0.5, 1.25)] {
        assert_eq!(
            classify(&topo, result, at(0.5 * pocket.depth, dy, dz)),
            Inside,
            "{label}: beside ({dy}, {dz})"
        );
    }
    assert_eq!(
        classify(&topo, result, at(pocket.depth + 0.25, 0.5, 0.5)),
        Inside,
        "{label}: under the floor"
    );
}

#[test]
fn pockets_at_45_degrees_in_either_annular_cap_are_cut() {
    let mut topo = Topology::new();
    let tee = tee(&mut topo, true);
    for cap in [-HALF_LENGTH, HALF_LENGTH] {
        // Every quadrant: each mouth straddles a 45° line, between the
        // quarter arcs' chords and the outline.
        for (y, z) in [(9.0, 9.0), (-10.0, 9.0), (9.0, -10.0), (-10.0, -10.0)] {
            cut_and_check(
                &topo,
                tee,
                &Pocket {
                    cap,
                    y,
                    z,
                    depth: 0.012,
                    standout: 0.0,
                },
            );
        }
    }
}

#[test]
fn pockets_at_45_degrees_keep_their_depth_and_standout() {
    let mut topo = Topology::new();
    let tee = tee(&mut topo, true);
    for (depth, standout) in [(0.1, 0.0), (1.0, 0.0), (0.012, 1.0), (1.0, 0.012)] {
        cut_and_check(
            &topo,
            tee,
            &Pocket {
                cap: -HALF_LENGTH,
                y: 9.0,
                z: 9.0,
                depth,
                standout,
            },
        );
    }
}

#[test]
fn controls_near_the_rim_vertex_in_the_bore_and_on_a_solid_tee() {
    let mut topo = Topology::new();
    let hollow = tee(&mut topo, true);
    // By the cap's 0° vertex, where the phantom crossings bracketed the
    // section and it was kept already.
    cut_and_check(
        &topo,
        hollow,
        &Pocket {
            cap: -HALF_LENGTH,
            y: 13.0,
            z: -0.5,
            depth: 0.012,
            standout: 1.0,
        },
    );

    // A box wholly in the bore removes nothing.
    let mut cut = topo.clone();
    let before = solid_volume(&cut, hollow, 0.01).unwrap();
    let tool = make_box(&mut cut, 1.012, 4.0, 4.0).unwrap();
    transform_solid(
        &mut cut,
        tool,
        &Mat4::translation(-HALF_LENGTH - 1.0, -2.0, -2.0),
    )
    .unwrap();
    let result = boolean(&mut cut, BooleanOp::Cut, hollow, tool).unwrap();
    assert!(validate_solid(&cut, result).unwrap().is_valid());
    let after = solid_volume(&cut, result, 0.01).unwrap();
    assert!((before - after).abs() <= 1e-7, "{before} -> {after}");

    // The tee with no bore: its caps have no hole.
    let mut topo = Topology::new();
    let solid = tee(&mut topo, false);
    cut_and_check(
        &topo,
        solid,
        &Pocket {
            cap: HALF_LENGTH,
            y: 9.0,
            z: 9.0,
            depth: 0.012,
            standout: 0.0,
        },
    );
}
