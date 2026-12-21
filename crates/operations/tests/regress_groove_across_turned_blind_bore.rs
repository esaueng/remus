//! remus#2035: a side-opening Ø12 groove across a blind Ø8 bore must give
//! the exact body or a typed refusal, never a wrong body reported valid.
//!
//! Native port of the bare-kernel repro in esaueng/OpenZCAD#2461 (the
//! OpenZCAD#2075 fixture). A 96 × 36 × 56 block takes a blind R4 bore up the
//! z axis at (12, y), from z = −2 to 38; an R6 groove along +x at (y, z = 18)
//! runs from x = −53 to 53 and, at y = 5, breaks out through the y = 0 face.
//! The groove crosses the bore, so the bore wall cuts two closed loops into
//! the groove wall, the lower one across the groove wall's seam.
//!
//! Before the fix the groove wall's established partition dropped the upper
//! loop (its pieces were placed in two different 2π branches, so the wire
//! builder could not close them), no chart re-partition admitted the face,
//! and assembly closed the shell by discarding the bore's upper wall and cap:
//! - the Subtract with the bore turned 90° about its own axis returned a
//!   closed, valid 10-face body of 187,056.19 with the bore above the groove
//!   filled back in (expected 186,437.82);
//! - the Intersect returned the groove inside the block, 5,755.58, with the
//!   bore kept (expected 5,188.09).
//!
//! The groove wall now reports its unproven partition and the boolean
//! refuses (`ExactOnlyUnattainable`, rolled back). Each case below holds the
//! contract either way: a success must be the exact body.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::copy::copy_and_transform_solid;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_topology::Topology;
use remus_topology::solid::SolidId;

use PointClassification::{Inside, Outside};

/// The JS repro's `RZ(deg, x, y, z)`: a turn about +z, then a translation.
fn rz(degrees: f64, x: f64, y: f64, z: f64) -> Mat4 {
    let (s, c) = degrees.to_radians().sin_cos();
    Mat4([
        [c, -s, 0.0, x],
        [s, c, 0.0, y],
        [0.0, 0.0, 1.0, z],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// The JS repro's `X(x, y, z)`: local +z onto world +x, then a translation.
fn onto_x(x: f64, y: f64, z: f64) -> Mat4 {
    Mat4([
        [0.0, 0.0, 1.0, x],
        [0.0, 1.0, 0.0, y],
        [-1.0, 0.0, 0.0, z],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// Edges used once (free) and more than twice (over-shared) by the solid's
/// faces.
fn edge_use_census(topo: &Topology, solid: SolidId) -> (usize, usize) {
    let mut uses = std::collections::BTreeMap::new();
    for f in remus_topology::explorer::solid_faces(topo, solid).unwrap() {
        let face = topo.face(f).unwrap();
        for w in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for edge in topo.wire(w).unwrap().edges() {
                *uses.entry(edge.edge()).or_insert(0_usize) += 1;
            }
        }
    }
    let free = uses.values().filter(|&&n| n == 1).count();
    let over = uses.values().filter(|&&n| n > 2).count();
    (free, over)
}

fn bored(topo: &mut Topology, y: f64, turn: f64) -> SolidId {
    let block = make_box(topo, 96.0, 36.0, 56.0).unwrap();
    let bore = make_cylinder(topo, 4.0, 40.0).unwrap();
    let bore = copy_and_transform_solid(topo, bore, &rz(turn, 12.0, y, -2.0)).unwrap();
    boolean(topo, BooleanOp::Cut, block, bore).unwrap()
}

fn groove(topo: &mut Topology, y: f64) -> SolidId {
    let tool = make_cylinder(topo, 6.0, 106.0).unwrap();
    copy_and_transform_solid(topo, tool, &onto_x(-53.0, y, 18.0)).unwrap()
}

/// Volume common to the R4 bore and the R6 groove, whose axes cross at right
/// angles: `∫ 2√(16 − y²) · 2√(36 − y²) dy` over `|y| ≤ 4`. With
/// `y = 4 sin θ` the integrand is `64 cos²θ √(36 − 16 sin²θ)`, smooth, and
/// composite Simpson converges far below the test tolerance.
fn bore_groove_overlap() -> f64 {
    use std::f64::consts::{FRAC_PI_2, PI};
    let n = 4000;
    let h = PI / f64::from(n);
    let f = |t: f64| 64.0 * t.cos().powi(2) * 16.0f64.mul_add(-t.sin().powi(2), 36.0).sqrt();
    let mut sum = f(-FRAC_PI_2) + f(FRAC_PI_2);
    for k in 1..n {
        let t = f64::from(k).mul_add(h, -FRAC_PI_2);
        sum += if k % 2 == 1 { 4.0 } else { 2.0 } * f(t);
    }
    sum * h / 3.0
}

/// The groove's volume inside the block: its R6 disc less the segment past
/// the y = 0 face (the axis 5 from it at y = 5, clear of it at y = 16), over
/// x 0..53.
fn groove_in_block(y: f64) -> f64 {
    let r: f64 = 6.0;
    let segment = if y < r {
        (r * r).mul_add((y / r).acos(), -(y * (r * r - y * y).sqrt()))
    } else {
        0.0
    };
    53.0 * (r * r).mul_add(std::f64::consts::PI, -segment)
}

const BLOCK: f64 = 96.0 * 36.0 * 56.0;
/// The bore inside the block: R4 over z 0..38.
const BORE: f64 = 16.0 * std::f64::consts::PI * 38.0;

/// Holds the exact-only contract for one boolean: either the typed refusal,
/// with the topology rolled back, or the exact body, closed and manifold,
/// with the expected volume and material at every probe. Returns whether it
/// built.
fn exact_or_refused(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    expected: f64,
    probes: &[(Point3, PointClassification)],
    what: &str,
) -> bool {
    let counts = |topo: &Topology| {
        (
            topo.num_vertices(),
            topo.num_edges(),
            topo.num_faces(),
            topo.num_solids(),
        )
    };
    let before = counts(topo);
    let operands = remus_io::arena_io::serialize_solids(topo, &[a, b]).unwrap();
    match boolean(topo, op, a, b) {
        Err(OperationsError::ExactOnlyUnattainable { .. }) => {
            assert_eq!(counts(topo), before, "{what}: refusal must roll back");
            assert_eq!(
                remus_io::arena_io::serialize_solids(topo, &[a, b]).unwrap(),
                operands,
                "{what}: refusal must leave the operands untouched"
            );
            false
        }
        Err(other) => panic!("{what}: refused with an untyped error {other:?}"),
        Ok(result) => {
            assert_eq!(edge_use_census(topo, result), (0, 0), "{what}: B-Rep");
            assert!(
                remus_operations::validate::validate_solid(topo, result)
                    .unwrap()
                    .is_valid(),
                "{what}: validation"
            );
            let mesh = tessellate_solid(topo, result, 0.01).unwrap();
            assert_eq!(boundary_edge_count(&mesh), 0, "{what}: mesh boundary");
            assert_eq!(non_manifold_edge_count(&mesh), 0, "{what}: mesh manifold");
            let options = ClassifyOptions::default();
            for &(point, want) in probes {
                assert_eq!(
                    classify_point(topo, result, point, &options).unwrap(),
                    want,
                    "{what}: material at {point:?}"
                );
            }
            let volume = solid_volume(topo, result, 1e-3).unwrap();
            assert!(
                (volume - expected).abs() <= 1e-6 * expected,
                "{what}: volume {volume} against {expected}"
            );
            true
        }
    }
}

#[test]
fn independent_volumes_match_the_repro_references() {
    // The repro's references (OpenZCAD#2461), from its own quadrature.
    let overlap = bore_groove_overlap();
    assert!((BLOCK - BORE - groove_in_block(5.0) + overlap - 186_437.824).abs() < 1e-3);
    assert!((groove_in_block(5.0) - overlap - 5_188.087).abs() < 1e-3);
    assert!((BLOCK - BORE - groove_in_block(16.0) + overlap - 186_199.242).abs() < 1e-3);
    // The wrong Intersect kept the bore: exactly the groove in the block.
    assert!((groove_in_block(5.0) - 5_755.576).abs() < 1e-3);
}

/// Material of the cut at y = 5: the bore above, inside and below the groove
/// is empty, the groove is empty, the block beside both is solid.
fn cut_probes() -> Vec<(Point3, PointClassification)> {
    vec![
        (Point3::new(12.0, 5.0, 30.0), Outside),
        (Point3::new(12.0, 5.0, 36.0), Outside),
        (Point3::new(12.0, 5.0, 18.0), Outside),
        (Point3::new(12.0, 5.0, 6.0), Outside),
        (Point3::new(30.0, 5.0, 18.0), Outside),
        (Point3::new(12.0, 12.0, 30.0), Inside),
        (Point3::new(30.0, 20.0, 30.0), Inside),
        (Point3::new(70.0, 5.0, 18.0), Inside),
    ]
}

#[test]
fn groove_cut_across_turned_blind_bore_is_exact_or_refused() {
    let expected = BLOCK - BORE - groove_in_block(5.0) + bore_groove_overlap();
    for turn in [0.0, 90.0] {
        let mut topo = Topology::new();
        let a = bored(&mut topo, 5.0, turn);
        let b = groove(&mut topo, 5.0);
        // Both operands are closed manifold bodies.
        assert_eq!(edge_use_census(&topo, a), (0, 0));
        assert_eq!(edge_use_census(&topo, b), (0, 0));
        exact_or_refused(
            &mut topo,
            BooleanOp::Cut,
            a,
            b,
            expected,
            &cut_probes(),
            &format!("cut, bore turned {turn}°"),
        );
    }
}

#[test]
fn groove_intersect_across_blind_bore_is_exact_or_refused() {
    let expected = groove_in_block(5.0) - bore_groove_overlap();
    let probes = [
        (Point3::new(30.0, 5.0, 18.0), Inside),
        (Point3::new(12.0, 0.5, 18.0), Inside),
        (Point3::new(12.0, 5.0, 18.0), Outside),
        (Point3::new(12.0, 5.0, 22.0), Outside),
        (Point3::new(12.0, 5.0, 30.0), Outside),
        (Point3::new(-10.0, 5.0, 18.0), Outside),
    ];
    for turn in [0.0, 90.0] {
        let mut topo = Topology::new();
        let a = bored(&mut topo, 5.0, turn);
        let b = groove(&mut topo, 5.0);
        exact_or_refused(
            &mut topo,
            BooleanOp::Intersect,
            a,
            b,
            expected,
            &probes,
            &format!("intersect, bore turned {turn}°"),
        );
    }
}

/// The repro's control: the groove at y = 16 crosses the bore without
/// breaking out, and builds exactly; the new report must not refuse it.
#[test]
fn groove_crossing_the_bore_without_breakout_still_builds() {
    let expected = BLOCK - BORE - groove_in_block(16.0) + bore_groove_overlap();
    let probes = [
        (Point3::new(12.0, 16.0, 30.0), Outside),
        (Point3::new(12.0, 16.0, 18.0), Outside),
        (Point3::new(12.0, 16.0, 6.0), Outside),
        (Point3::new(30.0, 16.0, 18.0), Outside),
        (Point3::new(30.0, 5.0, 18.0), Inside),
        (Point3::new(12.0, 23.0, 30.0), Inside),
    ];
    let mut topo = Topology::new();
    let a = bored(&mut topo, 16.0, 0.0);
    let b = groove(&mut topo, 16.0);
    assert!(
        exact_or_refused(
            &mut topo,
            BooleanOp::Cut,
            a,
            b,
            expected,
            &probes,
            "cut at y = 16"
        ),
        "the y = 16 control builds"
    );
}
