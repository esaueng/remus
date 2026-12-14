//! Cross drills tangent to the wall or cap they cross (#2375).
//!
//! **K10.** A radius-7 drill along `z` at `y = 3` through a radius-10 bar
//! along `x` touches the bar's wall from inside at the one point
//! `(0, 10, 0)` (`|d| = r₁ − r₂`). The cut's boundary pinches there: the two
//! section loops each run through the point inside a fitted edge, with no
//! vertex on it, so the result validated while its mesh carried
//! non-manifold edges at every deflection. The cut is now refused, as the
//! tangent line-contact gate (#1739) refuses a result touching itself
//! along a line; the intersection and union at the same placement, and cuts
//! either side of the tangency, stay exact.
//!
//! **Puck.** A radius-2 drill along `x` whose axis is 2 above the floor of
//! a radius-10 puck grazes the floor along a whole line. Before #2341 the
//! cut built (1320.7204, 0.0115 short of the closed form) only because the
//! drill's seam lay on that line: its sections stopped 2.3e-5 above the
//! floor, the puck wall was closed by a 2.3e-5 degenerate line edge, and
//! the trim test read the contact line as off the drill's wall, so the
//! #1739 gate did not see a zero-thickness result. With the drill turned
//! about its own axis by any angle the same build refused under that gate.
//! The earlier result cannot be restored under #1739; the zero-thickness
//! cut is refused whatever the seam, and cuts on both sides of the contact
//! are exact against an independent volume.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::boolean::{
    BooleanOp, BooleanQuality, boolean, boolean_with_context, boolean_with_entity_evolution,
    boolean_with_evolution,
};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_cylinder;
use remus_operations::tessellate::{tessellate_solid, welded_mesh_quality};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

use PointClassification::{Inside, Outside};

/// Composite Simpson rule on `n` (even) intervals.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 200_000;
    let h = (b - a) / f64::from(n);
    let mut sum = f(a) + f(b);
    for i in 1..n {
        sum += f(a + f64::from(i) * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

/// Volume shared by the radius-10 bar along `x` (|x| ≤ 30) and a drill of
/// radius `r` along `z` (|z| ≤ 30) at `y = offset`: over the drill's disc
/// (`x = r cos θ`, `y = offset + r sin θ`) the bar is `2√(100 − y²)` deep.
fn shared_volume(r: f64, offset: f64) -> f64 {
    let f = |t: f64| {
        let y = r.mul_add(t.sin(), offset);
        2.0 * (100.0 - y * y).max(0.0).sqrt() * 2.0 * r * t.cos() * r * t.cos()
    };
    let top = (10.0 - offset) / r;
    if top < 1.0 {
        let kink = top.asin();
        simpson(f, -FRAC_PI_2, kink) + simpson(f, kink, FRAC_PI_2)
    } else {
        simpson(f, -FRAC_PI_2, FRAC_PI_2)
    }
}

fn bar_volume() -> f64 {
    PI * 100.0 * 60.0
}

fn place(topo: &mut Topology, solid: SolidId, steps: &[Mat4]) {
    for step in steps {
        transform_solid(topo, solid, step).unwrap();
    }
}

/// The K10 bar and drill at `scale`, the drill's axis at `y = offset`, each
/// turned about its own axis by `spin` (moving its seam).
fn bar_and_drill(
    topo: &mut Topology,
    r: f64,
    offset: f64,
    scale: f64,
    spin: [f64; 2],
) -> (SolidId, SolidId) {
    let bar = make_cylinder(topo, 10.0 * scale, 60.0 * scale).unwrap();
    place(
        topo,
        bar,
        &[
            Mat4::rotation_z(spin[0]),
            Mat4::rotation_y(FRAC_PI_2),
            Mat4::translation(-30.0 * scale, 0.0, 0.0),
        ],
    );
    let drill = make_cylinder(topo, r * scale, 60.0 * scale).unwrap();
    place(
        topo,
        drill,
        &[
            Mat4::rotation_z(spin[1]),
            Mat4::translation(0.0, offset * scale, -30.0 * scale),
        ],
    );
    (bar, drill)
}

fn live_counts(topo: &Topology) -> [usize; 6] {
    [
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_wires(),
        topo.num_faces(),
        topo.num_shells(),
        topo.num_solids(),
    ]
}

fn exact_only() -> OperationContext {
    OperationContext::new().with_fallback(FallbackPolicy::ExactOnly)
}

/// A valid solid of volume `expected`, watertight and manifold at two
/// deflections, with material where `probes` say.
fn assert_exact_solid(
    topo: &Topology,
    solid: SolidId,
    expected: f64,
    deflection: f64,
    probes: &[(Point3, PointClassification)],
    label: &str,
) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: validation {report:?}");
    let volume = solid_volume(topo, solid, deflection * 0.02).unwrap();
    assert!(
        (volume - expected).abs() <= 1e-6 * expected,
        "{label}: volume {volume:.9}, closed form {expected:.9}"
    );
    for d in [deflection, deflection * 0.2] {
        let mesh = tessellate_solid(topo, solid, d).unwrap();
        let quality = welded_mesh_quality(&mesh);
        assert!(
            quality.is_watertight(),
            "{label}: mesh at deflection {d}: {quality:?}"
        );
    }
    let options = ClassifyOptions::default();
    for &(point, want) in probes {
        let got = classify_point(topo, solid, point, &options).unwrap();
        assert_eq!(got, want, "{label}: classify {point:?}");
    }
}

#[test]
fn bar_cut_by_an_internally_tangent_drill_is_refused() {
    for scale in [1e-2, 1.0, 1e2] {
        for spin in [[0.0, 0.0], [0.7, 0.0], [0.0, 2.3]] {
            let label = format!("scale {scale} spin {spin:?}");
            let mut topo = Topology::new();
            let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0, scale, spin);
            let before = live_counts(&topo);
            let operands = [
                solid_volume(&topo, bar, 1e-3 * scale).unwrap(),
                solid_volume(&topo, drill, 1e-3 * scale).unwrap(),
            ];

            assert!(
                matches!(
                    boolean(&mut topo, BooleanOp::Cut, bar, drill),
                    Err(OperationsError::ExactOnlyUnattainable)
                ),
                "{label}: the default cut must refuse"
            );
            assert!(
                matches!(
                    boolean_with_context(&mut topo, BooleanOp::Cut, bar, drill, &exact_only()),
                    Err(OperationsError::ExactOnlyUnattainable)
                ),
                "{label}: the exact-only cut must refuse"
            );
            // With the fallback allowed the refusal is final where the exact
            // pipeline reaches the gate. At scale 100 the section marcher
            // fails first and the mesh fallback stops at its work limit: a
            // refusal too, never a solid.
            match boolean_with_context(
                &mut topo,
                BooleanOp::Cut,
                bar,
                drill,
                &OperationContext::new(),
            ) {
                Err(OperationsError::NonManifoldResult) => {}
                Err(_) if scale > 1.0 => {}
                other => panic!(
                    "{label}: the permissive cut must refuse as non-manifold, got {:?}",
                    other.map(|o| o.quality)
                ),
            }
            assert!(
                boolean_with_entity_evolution(&mut topo, BooleanOp::Cut, bar, drill).is_err(),
                "{label}: the entity-evolution cut must refuse"
            );
            assert!(
                boolean_with_evolution(&mut topo, BooleanOp::Cut, bar, drill).is_err(),
                "{label}: the evolution cut must refuse"
            );

            assert_eq!(live_counts(&topo), before, "{label}: the arena changed");
            let after = [
                solid_volume(&topo, bar, 1e-3 * scale).unwrap(),
                solid_volume(&topo, drill, 1e-3 * scale).unwrap(),
            ];
            assert!(
                after
                    .iter()
                    .zip(&operands)
                    .all(|(x, y)| x.to_bits() == y.to_bits()),
                "{label}: an operand changed: {after:?} vs {operands:?}"
            );
        }
    }
}

#[test]
fn intersection_and_union_with_the_tangent_drill_stay_exact() {
    let shared = shared_volume(7.0, 3.0);
    assert!((shared - 2_684.248_081).abs() < 1e-5, "oracle {shared}");
    let drill = PI * 49.0 * 60.0;
    for (op, expected, probes) in [
        (
            BooleanOp::Intersect,
            shared,
            vec![
                (Point3::new(0.0, 3.0, 0.0), Inside),
                (Point3::new(0.0, 9.0, 0.0), Inside),
                (Point3::new(0.0, -8.0, 0.0), Outside),
                (Point3::new(20.0, 3.0, 0.0), Outside),
                (Point3::new(0.0, 3.0, 20.0), Outside),
            ],
        ),
        (
            BooleanOp::Fuse,
            bar_volume() + drill - shared,
            vec![
                (Point3::new(20.0, 0.0, 0.0), Inside),
                (Point3::new(0.0, 3.0, 25.0), Inside),
                (Point3::new(0.0, 9.0, 0.0), Inside),
                (Point3::new(0.0, 12.0, 12.0), Outside),
                (Point3::new(35.0, 0.0, 0.0), Outside),
            ],
        ),
    ] {
        let mut topo = Topology::new();
        let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0, 1.0, [0.0, 0.0]);
        let outcome = boolean_with_context(&mut topo, op, bar, drill, &exact_only())
            .unwrap_or_else(|e| panic!("{op:?}: {e}"));
        assert_eq!(outcome.quality, BooleanQuality::Exact, "{op:?}");
        assert_exact_solid(
            &topo,
            outcome.solid,
            expected,
            0.05,
            &probes,
            &format!("{op:?}"),
        );
    }
}

#[test]
fn neighbouring_cuts_stay_exact() {
    // A drill clear of the wall, and the tangent one moved either side of
    // the contact (through the wall, or short of it).
    let mut cases = vec![(6.0, 3.0)];
    for dy in [-1e-3, -1e-5, 1e-5, 1e-3] {
        cases.push((7.0, 3.0 + dy));
    }
    for (r, offset) in cases {
        let label = format!("r {r} offset {offset}");
        let mut topo = Topology::new();
        let (bar, drill) = bar_and_drill(&mut topo, r, offset, 1.0, [0.0, 0.0]);
        let solid = boolean(&mut topo, BooleanOp::Cut, bar, drill)
            .unwrap_or_else(|e| panic!("{label}: {e}"));
        let probes = [
            (Point3::new(0.0, offset, 0.0), Outside),
            (Point3::new(0.0, -9.0, 0.0), Inside),
            (Point3::new(20.0, 9.0, 0.0), Inside),
        ];
        let expected = bar_volume() - shared_volume(r, offset);
        assert_exact_solid(&topo, solid, expected, 0.05, &probes, &label);
    }

    // The drill less the bar: two pieces, one either side of the bar.
    let mut topo = Topology::new();
    let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0, 1.0, [0.0, 0.0]);
    let solid = boolean(&mut topo, BooleanOp::Cut, drill, bar).unwrap();
    let expected = PI * 49.0 * 60.0 - shared_volume(7.0, 3.0);
    let probes = [
        (Point3::new(0.0, 3.0, 20.0), Inside),
        (Point3::new(0.0, 3.0, -20.0), Inside),
        (Point3::new(0.0, 3.0, 0.0), Outside),
    ];
    assert_exact_solid(&topo, solid, expected, 0.05, &probes, "drill less bar");
}

/// A radius-10, 5 tall puck and a radius-2 drill along `x` with its axis at
/// `z = 2 + dz`, turned about its own axis by `spin` (moving its seam).
fn drilled_puck(topo: &mut Topology, dz: f64, spin: f64) -> (SolidId, SolidId) {
    let puck = make_cylinder(topo, 10.0, 5.0).unwrap();
    let drill = make_cylinder(topo, 2.0, 40.0).unwrap();
    place(
        topo,
        drill,
        &[
            Mat4::rotation_z(spin),
            Mat4::rotation_y(FRAC_PI_2),
            Mat4::translation(-20.0, 0.0, 2.0 + dz),
        ],
    );
    (puck, drill)
}

/// Volume of the puck less a drill whose axis is `c` above its floor: over
/// the drill's section (`y = 2 sin θ`, `z ∈ c ± 2 cos θ`, clipped to the
/// floor) the puck is `2√(100 − y²)` long.
fn drilled_puck_volume(c: f64) -> f64 {
    let f = |t: f64| {
        let half = 2.0 * t.cos();
        let span = (c + half) - (c - half).max(0.0);
        let y = 2.0 * t.sin();
        2.0 * (100.0 - y * y).sqrt() * span * half
    };
    let removed = if c >= 2.0 {
        2.0 * simpson(f, 0.0, FRAC_PI_2)
    } else {
        let kink = (c / 2.0).acos();
        2.0 * (simpson(f, 0.0, kink) + simpson(f, kink, FRAC_PI_2))
    };
    PI * 100.0 * 5.0 - removed
}

#[test]
fn cross_drill_grazing_the_floor_is_refused_whatever_the_seam() {
    for spin in [0.0, 1e-3, 0.3, FRAC_PI_2, 1.0] {
        let mut topo = Topology::new();
        let (puck, drill) = drilled_puck(&mut topo, 0.0, spin);
        let before = live_counts(&topo);
        assert!(
            matches!(
                boolean(&mut topo, BooleanOp::Cut, puck, drill),
                Err(OperationsError::ExactOnlyUnattainable)
            ),
            "spin {spin}: the zero-thickness cut must refuse"
        );
        assert!(
            boolean_with_entity_evolution(&mut topo, BooleanOp::Cut, puck, drill).is_err(),
            "spin {spin}: the entity-evolution cut must refuse"
        );
        assert_eq!(live_counts(&topo), before, "spin {spin}: the arena changed");
        let volume = solid_volume(&topo, puck, 1e-3).unwrap();
        assert!(
            (volume - PI * 500.0).abs() < 1e-6,
            "spin {spin}: puck {volume}"
        );
    }

    let mut topo = Topology::new();
    let (puck, drill) = drilled_puck(&mut topo, 0.0, 0.0);
    assert!(matches!(
        boolean_with_context(
            &mut topo,
            BooleanOp::Cut,
            puck,
            drill,
            &OperationContext::new()
        ),
        Err(OperationsError::NonManifoldResult)
    ));
}

/// With the fallback allowed, the grazing cut with the drill's seam turned
/// off the contact line comes back as an approximate mesh (1320.28) rather
/// than the `NonManifoldResult` refusal the seam-on-line placement gives.
#[test]
#[ignore = "ready repro: permissive grazing cut depends on the drill's seam"]
fn permissive_grazing_cut_with_the_seam_moved_is_refused() {
    let mut topo = Topology::new();
    let (puck, drill) = drilled_puck(&mut topo, 0.0, 0.3);
    assert!(matches!(
        boolean_with_context(
            &mut topo,
            BooleanOp::Cut,
            puck,
            drill,
            &OperationContext::new()
        ),
        Err(OperationsError::NonManifoldResult)
    ));
}

#[test]
fn cross_drill_either_side_of_the_floor_is_exact() {
    let clear = drilled_puck_volume(2.0);
    assert!((clear - 1_320.731_914_698).abs() < 1e-6, "oracle {clear}");
    // Clear of the floor (any gap) and breaking through it.
    for dz in [1e-5, 1e-3, 0.1, 0.5, -0.1, -0.5] {
        for spin in [0.0, 0.3] {
            let label = format!("dz {dz} spin {spin}");
            let mut topo = Topology::new();
            let (puck, drill) = drilled_puck(&mut topo, dz, spin);
            let solid = boolean(&mut topo, BooleanOp::Cut, puck, drill)
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            let c = 2.0 + dz;
            let probes = [
                (Point3::new(0.0, 0.0, c), Outside),
                (Point3::new(5.0, 0.0, c + 2.2), Inside),
                (Point3::new(0.0, 3.0, c), Inside),
                (Point3::new(-5.0, 6.0, 1.0), Inside),
            ];
            assert_exact_solid(&topo, solid, drilled_puck_volume(c), 0.05, &probes, &label);
        }
    }
}

/// Breaking through the floor by 1e-2 or less, the exact pipeline either
/// builds the right body or refuses with the operands unchanged.
#[test]
fn shallow_breakthrough_is_exact_or_refused() {
    for dz in [-1e-2, -1e-3, -1e-5] {
        let label = format!("dz {dz}");
        let mut topo = Topology::new();
        let (puck, drill) = drilled_puck(&mut topo, dz, 0.0);
        let before = live_counts(&topo);
        match boolean(&mut topo, BooleanOp::Cut, puck, drill) {
            Ok(solid) => {
                let c = 2.0 + dz;
                let probes = [(Point3::new(0.0, 0.0, c), Outside)];
                assert_exact_solid(&topo, solid, drilled_puck_volume(c), 0.05, &probes, &label);
            }
            Err(OperationsError::ExactOnlyUnattainable) => {
                assert_eq!(live_counts(&topo), before, "{label}: the arena changed");
            }
            Err(e) => panic!("{label}: {e}"),
        }
    }
}

/// A 40 × 30 × 30 block bored along `x` by the radius-10 bar, and the
/// radius-`r` drill along `z` at `y = offset`.
fn bored_block_and_drill(topo: &mut Topology, r: f64, offset: f64) -> (SolidId, SolidId) {
    let block = remus_operations::primitives::make_box(topo, 40.0, 30.0, 30.0).unwrap();
    place(topo, block, &[Mat4::translation(-20.0, -15.0, -15.0)]);
    let (bar, drill) = bar_and_drill(topo, r, offset, 1.0, [0.0, 0.0]);
    let bored = boolean(topo, BooleanOp::Cut, block, bar).unwrap();
    (bored, drill)
}

/// The bore's wall is a reversed face (the block's material lies outside its
/// radius). The drill touching it from inside, fused into the block, leaves
/// the bore less the drill as air: two wedges of air meeting at the contact,
/// the K10 cut's pinch seen from the other side. Refused; short of the wall
/// by 1e-3, or through it by 0.1, it fuses exact. (Through it by 1e-3 to
/// 1e-2 the established assembly fails before any result exists, as on
/// `main`, and the exact-only fuse refuses.)
#[test]
fn drill_fused_into_a_bore_it_touches_from_inside_is_refused() {
    let mut topo = Topology::new();
    let (bored, drill) = bored_block_and_drill(&mut topo, 7.0, 3.0);
    let before = live_counts(&topo);
    assert!(matches!(
        boolean(&mut topo, BooleanOp::Fuse, bored, drill),
        Err(OperationsError::ExactOnlyUnattainable)
    ));
    assert_eq!(live_counts(&topo), before);

    for offset in [3.0 - 1e-3, 3.1] {
        let label = format!("offset {offset}");
        let mut topo = Topology::new();
        let (bored, drill) = bored_block_and_drill(&mut topo, 7.0, offset);
        let solid = boolean(&mut topo, BooleanOp::Fuse, bored, drill)
            .unwrap_or_else(|e| panic!("{label}: {e}"));
        // Block less the bore over its 40 length, plus the drill outside the
        // block (60 − 30 of its length) and the drill inside the bore.
        let expected =
            40.0 * 30.0 * 30.0 - PI * 100.0 * 40.0 + PI * 49.0 * 30.0 + shared_volume(7.0, offset);
        let probes = [
            (Point3::new(0.0, offset, 0.0), Inside),
            (Point3::new(0.0, -8.0, 0.0), Outside),
            (Point3::new(15.0, 0.0, 0.0), Outside),
            (Point3::new(0.0, 13.0, 5.0), Inside),
        ];
        assert_exact_solid(&topo, solid, expected, 0.05, &probes, &label);
    }
}
