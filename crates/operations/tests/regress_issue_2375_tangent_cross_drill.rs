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

use remus_algo::error::AlgoError;
use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::MathError;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::boolean::{
    BooleanOp, BooleanOptions, BooleanQuality, BooleanRegionsResult, boolean,
    boolean_compound_regions, boolean_outcome_with_options, boolean_regions, boolean_with_context,
    boolean_with_entity_evolution, boolean_with_evolution,
};
use remus_operations::measure::{solid_surface_area, solid_volume};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{tessellate_solid, welded_mesh_quality};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::compound::Compound;
use remus_topology::face::FaceSurface;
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
                    Err(OperationsError::ExactOnlyUnattainable { .. })
                ),
                "{label}: the default cut must refuse"
            );
            assert!(
                matches!(
                    boolean_with_context(&mut topo, BooleanOp::Cut, bar, drill, &exact_only()),
                    Err(OperationsError::ExactOnlyUnattainable { .. })
                ),
                "{label}: the exact-only cut must refuse"
            );
            // With the fallback allowed the refusal is final: the exact
            // result's pinch is read at the point. At scale 100 the exact
            // pipeline fails before any result exists, and the mesh fallback
            // stops at its own work limit before any mesh exists, so nothing
            // shows whether the two sectors are one body: its error stands,
            // as on `main` (a mesh within budget refuses as non-manifold:
            // see `reversed_cut_through_the_mesh_keeps_its_two_pieces`).
            match boolean_with_context(
                &mut topo,
                BooleanOp::Cut,
                bar,
                drill,
                &OperationContext::new(),
            ) {
                Err(OperationsError::NonManifoldResult) if scale <= 1.0 => {}
                Err(OperationsError::InvalidInput { reason })
                    if scale > 1.0 && reason.contains("mesh boolean work limit exceeded") => {}
                other => panic!(
                    "{label}: the permissive cut must refuse (non-manifold, or the mesh work \
                     limit at scale 100), got {:?}",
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
                Err(OperationsError::ExactOnlyUnattainable { .. })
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

/// With the fallback allowed, or run alone, the grazing cut refuses as
/// non-manifold whatever the seam: its zero thickness is proven from the
/// operands (the floor and the drill's wall tangent along a line), and the
/// mesh built for it is one body, so it touches itself there. With the seam
/// off the contact line it came back as an approximate mesh (1320.28, spin
/// 0.3) on `main`.
#[test]
fn permissive_grazing_cut_is_refused_whatever_the_seam() {
    for spin in [0.0, 1e-3, 0.3, FRAC_PI_2, 1.0] {
        for (route, context) in [
            ("allowed", OperationContext::new()),
            ("alone", approximate_only(0.1)),
        ] {
            let mut topo = Topology::new();
            let (puck, drill) = drilled_puck(&mut topo, 0.0, spin);
            let before = live_counts(&topo);
            let outcome = boolean_with_context(&mut topo, BooleanOp::Cut, puck, drill, &context);
            assert!(
                matches!(outcome, Err(OperationsError::NonManifoldResult)),
                "spin {spin}, fallback {route}: {:?}",
                outcome.map(|o| o.quality)
            );
            assert_eq!(
                live_counts(&topo),
                before,
                "spin {spin}, fallback {route}: the arena changed"
            );
        }
    }
}

/// Breaking through the floor by 1e-3 the exact pipeline refuses (on every
/// revision), and the permissive fallback's mesh body depended on the
/// drill's seam: with the seam on the slot (spin 0) the slot was open, as in
/// the true body (Euler characteristic 2, a point in the slot outside);
/// turned by 0.3 the tunnel stayed closed (characteristic 0, the slot
/// material), because the drill's inscribed mesh stopped short of the floor
/// between its rulings. The slot is 1e-3 deep and 0.063 half wide, well
/// inside the fallback's disclosed 0.1 deflection. The fallback now samples
/// a cylinder wall lying along a plane of the other operand within the
/// deflection on its ruling nearest that plane, wherever its seam lies, so
/// the slot opens at every spin.
#[test]
fn permissive_shallow_breakthrough_opens_the_slot_whatever_the_seam() {
    let options = ClassifyOptions::default();
    for spin in [0.0, 0.3] {
        let mut topo = Topology::new();
        let (puck, drill) = drilled_puck(&mut topo, -1e-3, spin);
        let outcome = boolean_with_context(
            &mut topo,
            BooleanOp::Cut,
            puck,
            drill,
            &OperationContext::new(),
        )
        .unwrap();
        let mesh = tessellate_solid(&topo, outcome.solid, 0.1).unwrap();
        let quality = welded_mesh_quality(&mesh);
        assert_eq!(quality.euler_characteristic, 2, "spin {spin}: {quality:?}");
        let slot = Point3::new(0.0, 0.0, 5e-4);
        let got = classify_point(&topo, outcome.solid, slot, &options).unwrap();
        assert_eq!(got, Outside, "spin {spin}: the slot");
    }
}

/// The puck and drill of [`drilled_puck`] at `scale`, then both moved by
/// `frame`.
fn framed_drilled_puck(
    topo: &mut Topology,
    dz: f64,
    spin: f64,
    scale: f64,
    frame: &[Mat4],
) -> (SolidId, SolidId) {
    let puck = make_cylinder(topo, 10.0 * scale, 5.0 * scale).unwrap();
    let drill = make_cylinder(topo, 2.0 * scale, 40.0 * scale).unwrap();
    place(
        topo,
        drill,
        &[
            Mat4::rotation_z(spin),
            Mat4::rotation_y(FRAC_PI_2),
            Mat4::translation(-20.0 * scale, 0.0, (2.0 + dz) * scale),
        ],
    );
    place(topo, puck, frame);
    place(topo, drill, frame);
    (puck, drill)
}

fn framed(point: Point3, frame: &[Mat4]) -> Point3 {
    frame.iter().fold(point, |p, step| step.mul_point(p))
}

/// The cut of [`framed_drilled_puck`] under `context`, held to the true
/// body's connectivity: a closed, manifold mesh at `budget` of Euler
/// characteristic 2 when the drill breaks through the floor (`dz < 0`: a
/// slot along the floor) and 0 when it stays above it (a tunnel), the slot
/// (or the floor under the tunnel) where it lies, material about it, the
/// volume within the deflection's slab of the closed form, and both operands
/// as built.
#[allow(clippy::too_many_arguments)]
fn assert_true_connectivity(
    dz: f64,
    spin: f64,
    scale: f64,
    frame: &[Mat4],
    context: &OperationContext,
    budget: f64,
    label: &str,
) {
    let mut topo = Topology::new();
    let (puck, drill) = framed_drilled_puck(&mut topo, dz, spin, scale, frame);
    let outcome = boolean_with_context(&mut topo, BooleanOp::Cut, puck, drill, context)
        .unwrap_or_else(|e| panic!("{label}: {e}"));
    let solid = outcome.solid;
    // The operands are untouched: the seam is moved on a private copy.
    for (operand, closed_form) in [(puck, PI * 500.0), (drill, PI * 160.0)] {
        assert!(
            validate_solid(&topo, operand).unwrap().is_valid(),
            "{label}"
        );
        let volume = solid_volume(&topo, operand, budget * 0.01).unwrap();
        let expected = closed_form * scale.powi(3);
        assert!(
            (volume - expected).abs() <= 1e-9 * expected,
            "{label}: operand volume {volume}, closed form {expected}"
        );
    }
    let report = validate_solid(&topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: validation {report:?}");
    let mesh = tessellate_solid(&topo, solid, budget).unwrap();
    let quality = welded_mesh_quality(&mesh);
    assert!(quality.is_watertight(), "{label}: {quality:?}");
    let euler = if dz < 0.0 { 2 } else { 0 };
    assert_eq!(quality.euler_characteristic, euler, "{label}: {quality:?}");

    let c = 2.0 + dz;
    let floor = if dz < 0.0 { Outside } else { Inside };
    let probes = [
        (Point3::new(0.0, 0.0, dz.abs() / 2.0), floor),
        (Point3::new(0.0, 0.0, c), Outside),
        (Point3::new(0.0, 0.0, 4.5), Inside),
        (Point3::new(0.0, 3.0, 1.0), Inside),
        (Point3::new(5.0, 0.0, c + 2.2), Inside),
        (Point3::new(0.0, 11.0, 1.0), Outside),
    ];
    let options = ClassifyOptions::default();
    for (point, want) in probes {
        let scaled = Point3::new(point.x() * scale, point.y() * scale, point.z() * scale);
        let at = framed(scaled, frame);
        let got = classify_point(&topo, solid, at, &options).unwrap();
        assert_eq!(got, want, "{label}: classify {point:?}");
    }

    let volume = solid_volume(&topo, solid, budget * 0.02).unwrap();
    let area = solid_surface_area(&topo, solid, budget * 0.02).unwrap();
    let expected = drilled_puck_volume(c) * scale.powi(3);
    assert!(
        (volume - expected).abs() <= budget * area,
        "{label}: volume {volume}, closed form {expected}, slab {}",
        budget * area
    );
}

/// Through the floor by 5e-2 down to 1e-5, with the mesh fallback allowed
/// or run alone, the cut opens the slot along the floor at every seam
/// angle, as the true body does.
#[test]
fn permissive_breakthroughs_open_the_slot_whatever_the_seam() {
    for dz in [-5e-2, -1e-2, -1e-3, -1e-4, -1e-5] {
        for spin in [0.0, 1e-3, 0.3, FRAC_PI_2, 1.0, 2.5, PI] {
            for (route, context) in [
                ("allowed", OperationContext::new()),
                ("alone", approximate_only(0.1)),
            ] {
                let label = format!("dz {dz} spin {spin} fallback {route}");
                assert_true_connectivity(dz, spin, 1.0, &[], &context, 0.1, &label);
            }
        }
    }
}

/// Short of the floor by 1e-5 to 5e-2, within the fallback's
/// deflection, the mesh fallback run alone keeps the tunnel closed at every
/// seam angle: the ruling it samples nearest the floor stands off it, as the
/// drill does.
#[test]
fn fallback_short_of_the_floor_keeps_the_tunnel_closed() {
    for dz in [1e-5, 1e-4, 1e-3, 1e-2, 5e-2] {
        for spin in [0.0, 0.3, FRAC_PI_2, PI] {
            let label = format!("dz {dz} spin {spin}");
            assert_true_connectivity(dz, spin, 1.0, &[], &approximate_only(0.1), 0.1, &label);
        }
    }
}

/// The shallow breakthrough read the same at scales 1e-2 to 1e2 (the
/// fallback's budget scaled with the part), as built and turned and moved
/// off the origin.
#[test]
fn fallback_breakthrough_opens_the_slot_scaled_and_moved() {
    for scale in [1e-2, 1.0, 1e2] {
        let budget = 0.1 * scale;
        let frames: [Vec<Mat4>; 2] = [
            Vec::new(),
            vec![
                Mat4::rotation_x(0.4),
                Mat4::rotation_z(1.1),
                Mat4::translation(7.0 * scale, -3.0 * scale, 2.0 * scale),
            ],
        ];
        for (index, frame) in frames.iter().enumerate() {
            for spin in [0.0, 0.3] {
                for (route, context) in [
                    (
                        "allowed",
                        OperationContext::new()
                            .with_fallback(FallbackPolicy::AllowApproximate { budget }),
                    ),
                    ("alone", approximate_only(budget)),
                ] {
                    let label = format!("scale {scale} frame {index} spin {spin} fallback {route}");
                    assert_true_connectivity(-1e-3, spin, scale, frame, &context, budget, &label);
                }
            }
        }
    }
}

/// A seam turned a hair off the floor (±1e-6, ±1e-5) neither tears the
/// fallback's mesh nor changes its reading: the tunnel 1e-3 above the floor
/// stays closed and watertight (as on `main`), and the 1e-3 breakthrough
/// opens the slot (review of #2392: a ruling re-cut 2e-6 from the seam left
/// an empty wire, 2e-5 from it free edges).
#[test]
fn seam_a_hair_off_the_floor_keeps_the_fallback_whole() {
    for dz in [1e-3, -1e-3] {
        for spin in [1e-6, -1e-6, 1e-5, -1e-5] {
            for (route, context) in [
                (
                    "allowed",
                    OperationContext::new()
                        .with_fallback(FallbackPolicy::AllowApproximate { budget: 0.1 }),
                ),
                ("alone", approximate_only(0.1)),
            ] {
                let label = format!("dz {dz} spin {spin} fallback {route}");
                assert_true_connectivity(dz, spin, 1.0, &[], &context, 0.1, &label);
            }
        }
    }
}

/// A box `x ∈ [−10, 10]`, `y ∈ [y0, 10]`, `z ∈ [z0, z1]`.
fn slab(topo: &mut Topology, y0: f64, z0: f64, z1: f64) -> SolidId {
    let solid = make_box(topo, 20.0, 10.0 - y0, z1 - z0).unwrap();
    place(topo, solid, &[Mat4::translation(-10.0, y0, z0)]);
    solid
}

/// A radius-2 drill along `x` from `x0` over `length`, its axis at
/// `(y, z) = (0, axis_z)`, turned about its own axis by `spin`.
fn x_drill(topo: &mut Topology, x0: f64, length: f64, axis_z: f64, spin: f64) -> SolidId {
    let drill = make_cylinder(topo, 2.0, length).unwrap();
    place(
        topo,
        drill,
        &[
            Mat4::rotation_z(spin),
            Mat4::rotation_y(FRAC_PI_2),
            Mat4::translation(x0, 0.0, axis_z),
        ],
    );
    drill
}

/// `blank − tool` under `context`, held to the true body's connectivity: a
/// valid result whose mesh at `budget` is closed and manifold with Euler
/// characteristic `euler`, material where `probes` say, and both operands
/// as they were.
#[allow(clippy::too_many_arguments)]
fn assert_fallback_cut(
    topo: &mut Topology,
    blank: SolidId,
    tool: SolidId,
    context: &OperationContext,
    budget: f64,
    euler: i64,
    probes: &[(Point3, PointClassification)],
    label: &str,
) {
    let before = [blank, tool].map(|operand| solid_volume(topo, operand, 1e-3).unwrap());
    let outcome = boolean_with_context(topo, BooleanOp::Cut, blank, tool, context)
        .unwrap_or_else(|e| panic!("{label}: {e}"));
    for (operand, volume) in [blank, tool].into_iter().zip(before) {
        assert!(validate_solid(topo, operand).unwrap().is_valid(), "{label}");
        let after = solid_volume(topo, operand, 1e-3).unwrap();
        assert!(
            (after - volume).abs() <= 1e-9 * volume,
            "{label}: operand volume {after}, was {volume}"
        );
    }
    let solid = outcome.solid;
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: validation {report:?}");
    let quality = welded_mesh_quality(&tessellate_solid(topo, solid, budget).unwrap());
    assert!(quality.is_watertight(), "{label}: {quality:?}");
    assert_eq!(quality.euler_characteristic, euler, "{label}: {quality:?}");
    let options = ClassifyOptions::default();
    for &(point, want) in probes {
        let got = classify_point(topo, solid, point, &options).unwrap();
        assert_eq!(got, want, "{label}: classify {point:?}");
    }
}

fn fallback_routes(budget: f64) -> [(&'static str, OperationContext); 2] {
    [
        (
            "allowed",
            OperationContext::new().with_fallback(FallbackPolicy::AllowApproximate { budget }),
        ),
        ("alone", approximate_only(budget)),
    ]
}

/// A drill breaking 1e-3 through a box's floor beside a side it stands
/// 5e-4 inside of: the nearer stand-off does not hide the breakthrough, and
/// the slot opens with the thin side wall kept (review of #2392: the side,
/// nearer the drill, took the one re-cut seam and the tunnel stayed shut).
#[test]
fn a_side_the_drill_stands_off_does_not_hide_the_floor_breakthrough() {
    for spin in [0.0, 0.3, 1.0] {
        for (route, context) in fallback_routes(0.1) {
            let label = format!("spin {spin} fallback {route}");
            let mut topo = Topology::new();
            let blank = slab(&mut topo, -2.0005, 0.0, 5.0);
            let drill = x_drill(&mut topo, -20.0, 40.0, 1.999, spin);
            let probes = [
                (Point3::new(0.0, 0.0, 5e-4), Outside),
                (Point3::new(0.0, 0.0, 1.999), Outside),
                (Point3::new(0.0, -2.0003, 1.999), Inside),
                (Point3::new(0.0, 5.0, 1.0), Inside),
                (Point3::new(0.0, 0.0, 4.5), Inside),
            ];
            assert_fallback_cut(&mut topo, blank, drill, &context, 0.1, 2, &probes, &label);
        }
    }
}

/// A stepped block whose upper side's plane (`y = −1.95`) the drill
/// crosses, though the drill never reaches that finite face (it stands at
/// `z ≥ 3`, where the drill is under 1.73 wide): the floor breakthrough
/// still opens its slot.
#[test]
fn a_side_plane_crossed_off_its_face_does_not_hide_the_floor_breakthrough() {
    for spin in [0.0, 0.3, 1.0] {
        for (route, context) in fallback_routes(0.1) {
            let label = format!("spin {spin} fallback {route}");
            let mut topo = Topology::new();
            let lower = slab(&mut topo, -5.0, 0.0, 3.0);
            let upper = slab(&mut topo, -1.95, 3.0, 5.0);
            let blank = boolean(&mut topo, BooleanOp::Fuse, lower, upper).unwrap();
            let drill = x_drill(&mut topo, -20.0, 40.0, 1.999, spin);
            let probes = [
                (Point3::new(0.0, 0.0, 5e-4), Outside),
                (Point3::new(0.0, -3.0, 1.0), Inside),
                (Point3::new(0.0, -1.9, 4.0), Inside),
                (Point3::new(0.0, -3.0, 4.0), Outside),
            ];
            assert_fallback_cut(&mut topo, blank, drill, &context, 0.1, 2, &probes, &label);
        }
    }
}

/// A slab the drill breaks through both faces of, by 1e-3 at the floor and
/// 2e-3 at the ceiling, with the drill's ends inside the slab: both slots
/// open into one window through the slab (Euler characteristic 0), not a
/// blind pocket (2) or a sealed void.
#[test]
fn a_drill_through_floor_and_ceiling_opens_both() {
    for spin in [0.0, 0.3, FRAC_PI_2, 2.5] {
        for (route, context) in fallback_routes(0.1) {
            let label = format!("spin {spin} fallback {route}");
            let mut topo = Topology::new();
            let blank = slab(&mut topo, -10.0, 0.0, 3.997);
            let drill = x_drill(&mut topo, -5.0, 10.0, 1.999, spin);
            let probes = [
                (Point3::new(0.0, 0.0, 5e-4), Outside),
                (Point3::new(0.0, 0.0, 3.9965), Outside),
                (Point3::new(0.0, 0.0, 1.999), Outside),
                (Point3::new(0.0, 3.0, 1.0), Inside),
                (Point3::new(8.0, 0.0, 2.0), Inside),
            ];
            assert_fallback_cut(&mut topo, blank, drill, &context, 0.1, 0, &probes, &label);
        }
    }
}

/// A drill ending inside a block, 1e-3 through its floor: a blind slot
/// between the drill's ends (the ruling runs on through the drill's end
/// caps).
#[test]
fn a_short_drill_opens_a_blind_slot() {
    for spin in [0.0, 0.3, 2.5] {
        for (route, context) in fallback_routes(0.1) {
            let label = format!("spin {spin} fallback {route}");
            let mut topo = Topology::new();
            let blank = slab(&mut topo, -10.0, 0.0, 5.0);
            let drill = x_drill(&mut topo, -5.0, 10.0, 1.999, spin);
            let probes = [
                (Point3::new(0.0, 0.0, 5e-4), Outside),
                (Point3::new(0.0, 0.0, 1.999), Outside),
                (Point3::new(8.0, 0.0, 5e-4), Inside),
                (Point3::new(0.0, 3.0, 1.0), Inside),
            ];
            assert_fallback_cut(&mut topo, blank, drill, &context, 0.1, 2, &probes, &label);
        }
    }
}

/// A drill shaved flat at `z = 5e-4` along its whole length, so it stands
/// clear of the floor it would otherwise break 1e-3 through: its wall's
/// deepest line is trimmed away, and a flat face spans the chord in its
/// place. The cut keeps the floor, a closed tunnel (Euler characteristic
/// 0), through the fallback (allowed or alone) as through the exact route
/// (review of #2392: the flat trim's chord crossed the ruling and was
/// lifted onto the cut-away line, opening a slot the tool does not cut).
#[test]
fn a_drill_shaved_clear_of_the_floor_keeps_it() {
    for spin in [0.3, 1.0, 2.5] {
        let mut routes = vec![("exact", exact_only())];
        routes.extend(fallback_routes(0.1));
        for (route, context) in routes {
            let label = format!("spin {spin} {route}");
            let mut topo = Topology::new();
            let blank = slab(&mut topo, -10.0, 0.0, 5.0);
            let drill = x_drill(&mut topo, -20.0, 40.0, 1.999, spin);
            let shaver = make_box(&mut topo, 42.0, 6.0, 2.0005).unwrap();
            place(&mut topo, shaver, &[Mat4::translation(-21.0, -3.0, -2.0)]);
            let tool =
                boolean_with_context(&mut topo, BooleanOp::Cut, drill, shaver, &exact_only())
                    .unwrap_or_else(|e| panic!("{label}: shave: {e}"))
                    .solid;
            assert!(validate_solid(&topo, tool).unwrap().is_valid(), "{label}");
            let options = ClassifyOptions::default();
            for (point, want) in [
                (Point3::new(0.0, 0.0, 2.5e-4), Outside),
                (Point3::new(0.0, 0.0, 1.999), Inside),
            ] {
                let got = classify_point(&topo, tool, point, &options).unwrap();
                assert_eq!(got, want, "{label}: tool at {point:?}");
            }
            let probes = [
                (Point3::new(0.0, 0.0, 2.5e-4), Inside),
                (Point3::new(5.0, 0.0, 2.5e-4), Inside),
                (Point3::new(0.0, 0.0, 1.999), Outside),
                (Point3::new(0.0, 5.0, 1.0), Inside),
            ];
            assert_fallback_cut(&mut topo, blank, tool, &context, 0.1, 0, &probes, &label);
        }
    }
}

/// Re-anchor every cylinder face of `solid` on its own axis `along` from
/// where it was (the frame and the wall unchanged; parameters on it shift,
/// so its stored pcurves are dropped).
fn shift_parameter_origin(topo: &mut Topology, solid: SolidId, along: f64) {
    for face in remus_topology::explorer::solid_faces(topo, solid).unwrap() {
        let FaceSurface::Cylinder(cylinder) = topo.face(face).unwrap().surface().clone() else {
            continue;
        };
        let moved = CylindricalSurface::with_ref_dir(
            cylinder.origin() + cylinder.axis() * along,
            cylinder.axis(),
            cylinder.radius(),
            cylinder.x_axis(),
        )
        .unwrap();
        let stale: Vec<_> = topo
            .pcurves_for_face(face)
            .into_iter()
            .map(|(edge, forward, _)| (edge, forward))
            .collect();
        for (edge, forward) in stale {
            topo.remove_pcurve_oriented(edge, face, forward).unwrap();
        }
        topo.face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Cylinder(moved));
    }
}

/// A drill tilted 5e-10 off the floor's plane breaking 1e-3 through it,
/// its cylinder anchored where it stands and 2e6 back along its axis: the
/// breakthrough is read where the wall is, so the slot opens either way
/// (review of #2392: read at the far anchor, the tilt moved the wall 1e-3
/// and the slot stayed shut).
#[test]
fn a_tilted_drill_reads_its_breakthrough_where_the_wall_is() {
    for along in [0.0, -1_999_980.0, 1_999_980.0] {
        for tilt in [5e-10, -5e-10] {
            for (route, context) in fallback_routes(0.1) {
                let label = format!("anchor {along} tilt {tilt} fallback {route}");
                let mut topo = Topology::new();
                let puck = make_cylinder(&mut topo, 10.0, 5.0).unwrap();
                let drill = make_cylinder(&mut topo, 2.0, 40.0).unwrap();
                place(
                    &mut topo,
                    drill,
                    &[
                        Mat4::rotation_z(0.3),
                        Mat4::rotation_y(FRAC_PI_2 + tilt),
                        Mat4::translation(-20.0, 0.0, 1.999),
                    ],
                );
                shift_parameter_origin(&mut topo, drill, along);
                let probes = [
                    (Point3::new(0.0, 0.0, 5e-4), Outside),
                    (Point3::new(0.0, 0.0, 1.999), Outside),
                    (Point3::new(0.0, 3.0, 1.0), Inside),
                    (Point3::new(5.0, 0.0, 4.2), Inside),
                ];
                assert_fallback_cut(&mut topo, puck, drill, &context, 0.1, 2, &probes, &label);
            }
        }
    }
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
            Err(OperationsError::ExactOnlyUnattainable { .. }) => {
                assert_eq!(live_counts(&topo), before, "{label}: the arena changed");
            }
            Err(e) => panic!("{label}: {e}"),
        }
    }
}

/// A 40 × 30 × 30 block bored along `x` by the radius-10 bar, and the
/// radius-`r` drill along `z` at `y = offset`.
fn bored_block_and_drill(topo: &mut Topology, r: f64, offset: f64) -> (SolidId, SolidId) {
    let block = make_box(topo, 40.0, 30.0, 30.0).unwrap();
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
        Err(OperationsError::ExactOnlyUnattainable { .. })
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

/// A 4-cube at `x = 60`, clear of everything else.
fn distant_cube(topo: &mut Topology) -> SolidId {
    let cube = make_box(topo, 4.0, 4.0, 4.0).unwrap();
    place(topo, cube, &[Mat4::translation(60.0, 0.0, 0.0)]);
    cube
}

/// The refusals every route owes a pinched result: the default and
/// exact-only booleans refuse as exact-only, the permissive one as
/// non-manifold, and the arena and operands are left as they were.
fn assert_refused(topo: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId, label: &str) {
    let before = live_counts(topo);
    let operands = [
        solid_volume(topo, a, 1e-3).unwrap(),
        solid_volume(topo, b, 1e-3).unwrap(),
    ];
    assert!(
        matches!(
            boolean(topo, op, a, b),
            Err(OperationsError::ExactOnlyUnattainable { .. })
        ),
        "{label}: the default boolean must refuse"
    );
    assert!(
        matches!(
            boolean_with_context(topo, op, a, b, &exact_only()),
            Err(OperationsError::ExactOnlyUnattainable { .. })
        ),
        "{label}: the exact-only boolean must refuse"
    );
    let permissive = boolean_with_context(topo, op, a, b, &OperationContext::new());
    assert!(
        matches!(permissive, Err(OperationsError::NonManifoldResult)),
        "{label}: the permissive boolean must refuse as non-manifold, got {:?}",
        permissive.map(|o| o.quality)
    );
    assert_eq!(live_counts(topo), before, "{label}: the arena changed");
    let after = [
        solid_volume(topo, a, 1e-3).unwrap(),
        solid_volume(topo, b, 1e-3).unwrap(),
    ];
    assert!(
        after
            .iter()
            .zip(&operands)
            .all(|(x, y)| x.to_bits() == y.to_bits()),
        "{label}: an operand changed: {after:?} vs {operands:?}"
    );
}

/// A lump elsewhere in an operand does not hide the pinch: the result is
/// two bodies, one of them touching itself (review of #2383, finding 1).
/// With the drill clear of the wall the same operands cut exact.
#[test]
fn a_distant_lump_does_not_hide_the_pinch() {
    let mut topo = Topology::new();
    let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0, 1.0, [0.0, 0.0]);
    let cube = distant_cube(&mut topo);
    let both = boolean(&mut topo, BooleanOp::Fuse, bar, cube).unwrap();
    assert_refused(
        &mut topo,
        BooleanOp::Cut,
        both,
        drill,
        "bar and cube less the drill",
    );

    let mut topo = Topology::new();
    let (bar, drill) = bar_and_drill(&mut topo, 6.0, 3.0, 1.0, [0.0, 0.0]);
    let cube = distant_cube(&mut topo);
    let both = boolean(&mut topo, BooleanOp::Fuse, bar, cube).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, both, drill).unwrap();
    let probes = [
        (Point3::new(62.0, 2.0, 2.0), Inside),
        (Point3::new(0.0, 3.0, 0.0), Outside),
        (Point3::new(0.0, -9.0, 0.0), Inside),
        (Point3::new(45.0, 0.0, 0.0), Outside),
    ];
    let expected = bar_volume() + 64.0 - shared_volume(6.0, 3.0);
    assert_exact_solid(&topo, solid, expected, 0.05, &probes, "r6 control");

    // The bore seen from the other side, with the cube fused to the block
    // first: still refused; through the wall by 0.1, exact.
    let mut topo = Topology::new();
    let (bored, drill) = bored_block_and_drill(&mut topo, 7.0, 3.0);
    let cube = distant_cube(&mut topo);
    let both = boolean(&mut topo, BooleanOp::Fuse, bored, cube).unwrap();
    assert_refused(
        &mut topo,
        BooleanOp::Fuse,
        both,
        drill,
        "bored block and cube with the drill",
    );

    let mut topo = Topology::new();
    let (bored, drill) = bored_block_and_drill(&mut topo, 7.0, 3.1);
    let cube = distant_cube(&mut topo);
    let both = boolean(&mut topo, BooleanOp::Fuse, bored, cube).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Fuse, both, drill).unwrap();
    let expected =
        40.0 * 30.0 * 30.0 - PI * 100.0 * 40.0 + PI * 49.0 * 30.0 + shared_volume(7.0, 3.1) + 64.0;
    let probes = [
        (Point3::new(62.0, 2.0, 2.0), Inside),
        (Point3::new(0.0, 3.1, 0.0), Inside),
        (Point3::new(0.0, -8.0, 0.0), Outside),
    ];
    assert_exact_solid(&topo, solid, expected, 0.05, &probes, "offset 3.1 control");
}

/// The bar, and the radius-7 drill at `y = 17` touching its wall from
/// outside at `(0, 10, 0)`, with `bridge` fused to the bar first.
fn bar_and_outer_drill(topo: &mut Topology, bridge: Option<SolidId>) -> (SolidId, SolidId) {
    let (bar, drill) = bar_and_drill(topo, 7.0, 17.0, 1.0, [0.0, 0.0]);
    let bar = match bridge {
        Some(other) => boolean(topo, BooleanOp::Fuse, bar, other).unwrap(),
        None => bar,
    };
    (bar, drill)
}

/// Walls touching from outside: their union is two sectors of material
/// meeting at the point. Left alone when they are separate bodies there
/// (the bar and drill alone, or with a lump elsewhere); refused once a
/// block joins them elsewhere, so the union is one body touching itself
/// (review of #2383, finding 4).
#[test]
fn union_of_walls_touching_from_outside_is_refused_once_joined_elsewhere() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 24.0, 16.0, 12.0).unwrap();
    place(&mut topo, block, &[Mat4::translation(-12.0, 4.0, 4.0)]);
    let (bar, drill) = bar_and_outer_drill(&mut topo, Some(block));
    assert_refused(
        &mut topo,
        BooleanOp::Fuse,
        bar,
        drill,
        "bar and block with the drill",
    );
    // Through the mesh fallback alone too: it came back as one approximate
    // body (Euler characteristic 2) on every earlier revision.
    let before = live_counts(&topo);
    let mesh = boolean_with_context(
        &mut topo,
        BooleanOp::Fuse,
        bar,
        drill,
        &approximate_only(0.02),
    );
    assert!(
        matches!(mesh, Err(OperationsError::NonManifoldResult)),
        "bar and block with the drill: the mesh fallback must refuse, got {:?}",
        mesh.map(|o| o.quality)
    );
    assert_eq!(live_counts(&topo), before, "the arena changed");

    let separate = bar_volume() + PI * 49.0 * 60.0;
    assert!(
        (separate - 28_085.838_323).abs() < 1e-5,
        "oracle {separate}"
    );
    let probes = [
        (Point3::new(0.0, 5.0, 0.0), Inside),
        (Point3::new(0.0, 17.0, 0.0), Inside),
        (Point3::new(0.0, 9.9, 3.0), Outside),
    ];
    for (label, cube) in [("alone", false), ("with a distant cube", true)] {
        let mut topo = Topology::new();
        let cube = cube.then(|| distant_cube(&mut topo));
        let (bar, drill) = bar_and_outer_drill(&mut topo, cube);
        let outcome = boolean_with_context(&mut topo, BooleanOp::Fuse, bar, drill, &exact_only())
            .unwrap_or_else(|e| panic!("{label}: {e}"));
        assert_eq!(outcome.quality, BooleanQuality::Exact, "{label}");
        let expected = separate + if cube.is_some() { 64.0 } else { 0.0 };
        let report = validate_solid(&topo, outcome.solid).unwrap();
        assert!(report.is_valid(), "{label}: validation {report:?}");
        let volume = solid_volume(&topo, outcome.solid, 1e-3).unwrap();
        assert!(
            (volume - expected).abs() <= 1e-6 * expected,
            "{label}: volume {volume:.9}, closed form {expected:.9}"
        );
        let options = ClassifyOptions::default();
        for &(point, want) in &probes {
            let got = classify_point(&topo, outcome.solid, point, &options).unwrap();
            assert_eq!(got, want, "{label}: classify {point:?}");
        }

        // The mesh fallback alone keeps the bodies apart, as they are.
        let mut topo = Topology::new();
        let cube = cube.is_some().then(|| distant_cube(&mut topo));
        let (bar, drill) = bar_and_outer_drill(&mut topo, cube);
        let outcome = boolean_with_context(
            &mut topo,
            BooleanOp::Fuse,
            bar,
            drill,
            &approximate_only(0.02),
        )
        .unwrap_or_else(|e| panic!("{label}, mesh: {e}"));
        assert!(
            matches!(outcome.quality, BooleanQuality::Approximate { .. }),
            "{label}, mesh: {:?}",
            outcome.quality
        );
        let mesh = tessellate_solid(&topo, outcome.solid, 0.02).unwrap();
        let quality = welded_mesh_quality(&mesh);
        let pieces = if cube.is_some() { 3 } else { 2 };
        assert!(quality.is_watertight(), "{label}, mesh: {quality:?}");
        assert_eq!(
            quality.euler_characteristic,
            2 * pieces,
            "{label}, mesh: {pieces} closed pieces"
        );
        for &(point, want) in &probes {
            let got = classify_point(&topo, outcome.solid, point, &options).unwrap();
            assert_eq!(got, want, "{label}, mesh: classify {point:?}");
        }
    }
}

/// A body elsewhere on one of the walls, or hovering beside one, fused to
/// the bar: the radius-10 cylinder coaxial with the bar past its end
/// (`x` from 40 to 50), and boxes 0.01 off the bar's wall, off the drill's
/// and off the bar's wall 1.1 from the point. With the block joining the
/// bar and drill, the union touches itself whatever else is in it: refused
/// on every route, the mesh fallback alone included (it came back as two
/// closed pieces on `c07fe509`, the extra body counted as the second
/// sector). Without the block, the three bodies stay apart, exact and
/// through the fallback alone (review of #2383, round 3).
#[test]
fn a_body_elsewhere_on_a_wall_does_not_hide_the_pinch() {
    type Extra = fn(&mut Topology) -> SolidId;
    let remote: Extra = |topo| {
        let cylinder = make_cylinder(topo, 10.0, 10.0).unwrap();
        place(
            topo,
            cylinder,
            &[
                Mat4::rotation_y(FRAC_PI_2),
                Mat4::translation(40.0, 0.0, 0.0),
            ],
        );
        cylinder
    };
    let off_bar: Extra = |topo| {
        let cube = make_box(topo, 0.5, 0.5, 0.5).unwrap();
        place(topo, cube, &[Mat4::translation(4.75, 10.01, -0.25)]);
        cube
    };
    let off_drill: Extra = |topo| {
        let cube = make_box(topo, 0.5, 0.5, 0.5).unwrap();
        place(topo, cube, &[Mat4::translation(7.01, 16.75, -0.25)]);
        cube
    };
    let beside_the_point: Extra = |topo| {
        let slab = make_box(topo, 0.2, 0.05, 0.2).unwrap();
        place(topo, slab, &[Mat4::translation(-1.3, 10.01, -0.1)]);
        slab
    };
    let separate = bar_volume() + PI * 49.0 * 60.0;
    for (label, extra, volume, point) in [
        (
            "coaxial cylinder past the bar",
            remote,
            PI * 100.0 * 10.0,
            Point3::new(45.0, 0.0, 0.0),
        ),
        (
            "box off the bar",
            off_bar,
            0.125,
            Point3::new(5.0, 10.25, 0.0),
        ),
        (
            "box off the drill",
            off_drill,
            0.125,
            Point3::new(7.25, 17.0, 0.0),
        ),
        (
            "slab beside the point",
            beside_the_point,
            0.002,
            Point3::new(-1.2, 10.035, 0.0),
        ),
    ] {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 24.0, 16.0, 12.0).unwrap();
        place(&mut topo, block, &[Mat4::translation(-12.0, 4.0, 4.0)]);
        let (bar, drill) = bar_and_outer_drill(&mut topo, Some(block));
        let other = extra(&mut topo);
        let bar = boolean(&mut topo, BooleanOp::Fuse, bar, other).unwrap();
        assert_refused(&mut topo, BooleanOp::Fuse, bar, drill, label);
        let before = live_counts(&topo);
        let mesh = boolean_with_context(
            &mut topo,
            BooleanOp::Fuse,
            bar,
            drill,
            &approximate_only(0.02),
        );
        assert!(
            matches!(mesh, Err(OperationsError::NonManifoldResult)),
            "{label}, bridged: the mesh fallback must refuse, got {:?}",
            mesh.map(|o| o.quality)
        );
        assert_eq!(live_counts(&topo), before, "{label}: the arena changed");

        // Without the block: three bodies, exact and through the fallback.
        let expected = separate + volume;
        let probes = [
            (Point3::new(0.0, 5.0, 0.0), Inside),
            (Point3::new(0.0, 17.0, 0.0), Inside),
            (point, Inside),
            (Point3::new(0.0, 9.9, 3.0), Outside),
        ];
        let options = ClassifyOptions::default();
        for (context, exact) in [(exact_only(), true), (approximate_only(0.02), false)] {
            let mut topo = Topology::new();
            let (bar, drill) = bar_and_outer_drill(&mut topo, None);
            let other = extra(&mut topo);
            let bar = boolean(&mut topo, BooleanOp::Fuse, bar, other).unwrap();
            let outcome = boolean_with_context(&mut topo, BooleanOp::Fuse, bar, drill, &context)
                .unwrap_or_else(|e| panic!("{label}, exact {exact}: {e}"));
            let got = solid_volume(&topo, outcome.solid, 1e-3).unwrap();
            if exact {
                assert_eq!(outcome.quality, BooleanQuality::Exact, "{label}");
                let report = validate_solid(&topo, outcome.solid).unwrap();
                assert!(report.is_valid(), "{label}: validation {report:?}");
                assert!(
                    (got - expected).abs() <= 1e-6 * expected,
                    "{label}: volume {got:.9}, closed form {expected:.9}"
                );
            } else {
                assert!(
                    matches!(outcome.quality, BooleanQuality::Approximate { .. }),
                    "{label}, mesh: {:?}",
                    outcome.quality
                );
                let area = solid_surface_area(&topo, outcome.solid, 1e-3).unwrap();
                assert!(
                    (got - expected).abs() <= 0.02 * area,
                    "{label}, mesh: volume {got:.6}, closed form {expected:.6}"
                );
            }
            let mesh = tessellate_solid(&topo, outcome.solid, 0.02).unwrap();
            let quality = welded_mesh_quality(&mesh);
            assert!(
                quality.is_watertight(),
                "{label}, exact {exact}: {quality:?}"
            );
            assert_eq!(
                quality.euler_characteristic, 6,
                "{label}, exact {exact}: three closed pieces"
            );
            for &(at, want) in &probes {
                let got = classify_point(&topo, outcome.solid, at, &options).unwrap();
                assert_eq!(got, want, "{label}, exact {exact}: classify {at:?}");
            }
        }
    }
}

/// The bar and the radius-7 drill at `y = 17` touching it from outside at
/// `(0, 10, 0)`, each `length` long and centred on the point, the bar fused
/// first with `extra` (a box `(size, corner)`) and, when `bridged`, with the
/// block joining it to the drill elsewhere (`length` 60 only).
fn walls_with_a_box(
    topo: &mut Topology,
    length: f64,
    bridged: bool,
    (size, corner): ([f64; 3], [f64; 3]),
) -> (SolidId, SolidId) {
    let bar = make_cylinder(topo, 10.0, length).unwrap();
    place(
        topo,
        bar,
        &[
            Mat4::rotation_y(FRAC_PI_2),
            Mat4::translation(-length / 2.0, 0.0, 0.0),
        ],
    );
    let drill = make_cylinder(topo, 7.0, length).unwrap();
    place(topo, drill, &[Mat4::translation(0.0, 17.0, -length / 2.0)]);
    let mut bar = bar;
    if bridged {
        let block = make_box(topo, 24.0, 16.0, 12.0).unwrap();
        place(topo, block, &[Mat4::translation(-12.0, 4.0, 4.0)]);
        bar = boolean(topo, BooleanOp::Fuse, bar, block).unwrap();
    }
    let extra = make_box(topo, size[0], size[1], size[2]).unwrap();
    place(
        topo,
        extra,
        &[Mat4::translation(corner[0], corner[1], corner[2])],
    );
    (boolean(topo, BooleanOp::Fuse, bar, extra).unwrap(), drill)
}

/// A box in the gap between walls touching from outside, within the mesh
/// fallback's deflection of one wall or both but no sample of either
/// (review of #2383, round 4). The mesh reading took any face within the
/// deflection of a wall for a face on it:
///
/// - **P1.** With the block joining the bar and drill, a slab
///   `0.04 × 0.012 × 0.10` at `(0.78, 10.024592881, −0.05)`, 0.007 clear of
///   the drill, was read as the drill's wall nearest the point, and the
///   drill's own face there (a strip of merged facets 0.0025 from the point,
///   read by its nearest vertex, 4 away) fell outside the reach: the union
///   touching itself came back from the fallback (`283b2ecaf`).
/// - **P2.** Without the block, a box `0.04 × 0.052 × 0.10` at
///   `(0.98, 10.01, −0.05)`, within the deflection of both walls, was read
///   as one piece on both and the three bodies were refused, at lengths 3
///   and 60; so was the bar with that box as a tab fused to it.
///
/// A wall face must now hold a sample of the wall (a vertex on its carrier
/// within the linear tolerance), and a face's distance is read to its
/// polygon. Bridged, each case is refused on every route, the fallback
/// alone included, the arena unchanged; unbridged, the bodies stay apart,
/// exact and through the fallback alone, at clearances from 0.007 down to
/// `2e-7`.
#[test]
fn a_box_between_walls_touching_from_outside_is_no_wall() {
    // The P1 slab, `clear` from the drill at its near top corner.
    let slab = |clear: f64| {
        let top = 17.0 - ((7.0 + clear) * (7.0 + clear) - 0.78 * 0.78_f64).sqrt();
        ([0.04, 0.012, 0.10], [0.78, top - 0.012, -0.05])
    };
    let p1 = ([0.04, 0.012, 0.10], [0.78, 10.024_592_881, -0.05]);
    let gap_box = |gap: f64| ([0.04, 0.052, 0.10], [0.98, 10.0 + gap, -0.05]);
    let tab = ([0.04, 0.072, 0.10], [0.98, 9.99, -0.05]);

    for (label, extra) in [
        ("P1 slab 0.007 off the drill", p1),
        ("P1 slab 2e-7 off the drill", slab(2e-7)),
        ("P2 box 0.01 off the bar", gap_box(0.01)),
        ("bar tab", tab),
    ] {
        let mut topo = Topology::new();
        let (bar, drill) = walls_with_a_box(&mut topo, 60.0, true, extra);
        assert_refused(&mut topo, BooleanOp::Fuse, bar, drill, label);
        let before = live_counts(&topo);
        let mesh = boolean_with_context(
            &mut topo,
            BooleanOp::Fuse,
            bar,
            drill,
            &approximate_only(0.02),
        );
        assert!(
            matches!(mesh, Err(OperationsError::NonManifoldResult)),
            "{label}, bridged: the mesh fallback must refuse, got {:?}",
            mesh.map(|o| o.quality)
        );
        assert_eq!(live_counts(&topo), before, "{label}: the arena changed");
    }

    // The tab's material outside the bar: its box less the bar's part.
    let inside_bar = 0.04 * simpson(|z| (100.0 - z * z).sqrt() - 9.99, -0.05, 0.05);
    let options = ClassifyOptions::default();
    for (label, extra, lengths, pieces) in [
        ("P1 slab 0.007 off the drill", p1, &[3.0, 60.0][..], 3),
        ("P1 slab 2e-7 off the drill", slab(2e-7), &[60.0][..], 3),
        (
            "P2 box 0.01 off the bar",
            gap_box(0.01),
            &[3.0, 60.0][..],
            3,
        ),
        ("P2 box 1e-3 off the bar", gap_box(1e-3), &[3.0][..], 3),
        ("P2 box 2e-7 off the bar", gap_box(2e-7), &[3.0][..], 3),
        ("bar tab", tab, &[3.0, 60.0][..], 2),
    ] {
        let (size, corner) = extra;
        let box_volume = size[0] * size[1] * size[2];
        let added = if pieces == 2 {
            box_volume - inside_bar
        } else {
            box_volume
        };
        let middle = Point3::new(
            corner[0] + size[0] / 2.0,
            corner[1] + size[1] / 2.0 + if pieces == 2 { 0.01 } else { 0.0 },
            0.0,
        );
        let probes = [
            (Point3::new(0.0, 5.0, 0.0), Inside),
            (Point3::new(0.0, 17.0, 0.0), Inside),
            (middle, Inside),
            (Point3::new(0.0, 9.9, 3.0), Outside),
        ];
        for &length in lengths {
            let expected = PI * (100.0 + 49.0) * length + added;
            for (context, exact) in [(exact_only(), true), (approximate_only(0.02), false)] {
                let label = format!("{label}, length {length}, exact {exact}");
                let mut topo = Topology::new();
                let (bar, drill) = walls_with_a_box(&mut topo, length, false, extra);
                let outcome =
                    boolean_with_context(&mut topo, BooleanOp::Fuse, bar, drill, &context)
                        .unwrap_or_else(|e| panic!("{label}: {e}"));
                let got = solid_volume(&topo, outcome.solid, 1e-3).unwrap();
                if exact {
                    assert_eq!(outcome.quality, BooleanQuality::Exact, "{label}");
                    let report = validate_solid(&topo, outcome.solid).unwrap();
                    assert!(report.is_valid(), "{label}: validation {report:?}");
                    assert!(
                        (got - expected).abs() <= 1e-6 * expected,
                        "{label}: volume {got:.9}, closed form {expected:.9}"
                    );
                } else {
                    assert!(
                        matches!(outcome.quality, BooleanQuality::Approximate { .. }),
                        "{label}: {:?}",
                        outcome.quality
                    );
                    let area = solid_surface_area(&topo, outcome.solid, 1e-3).unwrap();
                    assert!(
                        (got - expected).abs() <= 0.02 * area,
                        "{label}: volume {got:.6}, closed form {expected:.6}"
                    );
                }
                let mesh = tessellate_solid(&topo, outcome.solid, 0.02).unwrap();
                let quality = welded_mesh_quality(&mesh);
                assert!(quality.is_watertight(), "{label}: {quality:?}");
                assert_eq!(
                    quality.euler_characteristic,
                    2 * pieces,
                    "{label}: {pieces} closed pieces"
                );
                for &(at, want) in &probes {
                    let got = classify_point(&topo, outcome.solid, at, &options).unwrap();
                    assert_eq!(got, want, "{label}: classify {at:?}");
                }
            }
        }
    }
}

/// A slab past the ends of short walls touching from outside, its corners
/// on both walls' carriers (review of #2383, round 5). The bar and drill
/// are 1.2 long, centred on the point; the slab spans `x, z ∈ [c, c + 0.04]`
/// past both ends and `y` from the bar's carrier to the drill's at `c`, so
/// its bottom corners lie on the bar's carrier and its top corners on the
/// drill's, at least 0.08 (for `c = 0.68`) from either finite wall. On
/// `b1ae520c8` those corners counted as samples of the walls, the slab as
/// one piece on both, and the three bodies were refused by the mesh
/// fallback with either face-unification setting. A sample must now lie on
/// one of the operand's faces on the carrier. Exact and through the
/// fallback, with faces unified or not, the slab's faces moved 1e-5 inward
/// and the slab nearer the ends: three closed bodies.
#[test]
fn a_slab_past_the_walls_ends_on_their_carriers_is_no_wall() {
    let length = 1.2;
    let options = ClassifyOptions::default();
    for (label, corner, inset) in [
        ("slab at 0.68 on both carriers", 0.68_f64, [0.0_f64, 0.0]),
        ("slab at 0.68, faces 1e-5 in", 0.68, [1e-5, 1e-5]),
        (
            "slab at 0.68, bottom on the bar's carrier",
            0.68,
            [0.0, 1e-5],
        ),
        ("slab at 0.62 on both carriers", 0.62, [0.0, 0.0]),
    ] {
        let low = (100.0 - corner * corner).sqrt() + inset[0];
        let high = 17.0 - (49.0 - corner * corner).sqrt() - inset[1];
        let expected = PI * (100.0 + 49.0) * length + 0.04 * (high - low) * 0.04;
        let probes = [
            (Point3::new(0.0, 5.0, 0.0), Inside),
            (Point3::new(0.0, 17.0, 0.0), Inside),
            (
                Point3::new(corner + 0.02, f64::midpoint(low, high), corner + 0.02),
                Inside,
            ),
            (Point3::new(corner + 0.02, 9.0, corner + 0.02), Outside),
            (Point3::new(0.0, 9.9, 3.0), Outside),
        ];
        for unify_faces in [true, false] {
            for (context, exact) in [(exact_only(), true), (approximate_only(0.02), false)] {
                let label = format!("{label}, unify {unify_faces}, exact {exact}");
                let mut topo = Topology::new();
                let bar = make_cylinder(&mut topo, 10.0, length).unwrap();
                place(
                    &mut topo,
                    bar,
                    &[
                        Mat4::rotation_y(FRAC_PI_2),
                        Mat4::translation(-length / 2.0, 0.0, 0.0),
                    ],
                );
                let drill = make_cylinder(&mut topo, 7.0, length).unwrap();
                place(
                    &mut topo,
                    drill,
                    &[Mat4::translation(0.0, 17.0, -length / 2.0)],
                );
                let slab = make_box(&mut topo, 0.04, high - low, 0.04).unwrap();
                place(&mut topo, slab, &[Mat4::translation(corner, low, corner)]);
                let bar = boolean(&mut topo, BooleanOp::Fuse, bar, slab).unwrap();
                let opts = BooleanOptions {
                    unify_faces,
                    ..BooleanOptions::default()
                };
                let outcome = boolean_outcome_with_options(
                    &mut topo,
                    BooleanOp::Fuse,
                    bar,
                    drill,
                    &opts,
                    &context,
                )
                .unwrap_or_else(|e| panic!("{label}: {e}"));
                let got = solid_volume(&topo, outcome.solid, 1e-3).unwrap();
                if exact {
                    assert_eq!(outcome.quality, BooleanQuality::Exact, "{label}");
                    let report = validate_solid(&topo, outcome.solid).unwrap();
                    assert!(report.is_valid(), "{label}: validation {report:?}");
                    assert!(
                        (got - expected).abs() <= 1e-6 * expected,
                        "{label}: volume {got:.9}, closed form {expected:.9}"
                    );
                } else {
                    assert!(
                        matches!(outcome.quality, BooleanQuality::Approximate { .. }),
                        "{label}: {:?}",
                        outcome.quality
                    );
                    let area = solid_surface_area(&topo, outcome.solid, 1e-3).unwrap();
                    assert!(
                        (got - expected).abs() <= 0.02 * area,
                        "{label}: volume {got:.6}, closed form {expected:.6}"
                    );
                }
                let mesh = tessellate_solid(&topo, outcome.solid, 0.02).unwrap();
                let quality = welded_mesh_quality(&mesh);
                assert!(quality.is_watertight(), "{label}: {quality:?}");
                assert_eq!(
                    quality.euler_characteristic, 6,
                    "{label}: three closed bodies"
                );
                for &(at, want) in &probes {
                    let got = classify_point(&topo, outcome.solid, at, &options).unwrap();
                    assert_eq!(got, want, "{label}: classify {at:?}");
                }
            }
        }
    }
}

fn region_volumes(topo: &Topology, result: &BooleanRegionsResult) -> Vec<f64> {
    result
        .regions
        .iter()
        .map(|region| solid_volume(topo, region.solid, 1e-3).unwrap())
        .collect()
}

/// The region routes refuse the pinched cut as the plain boolean does, the
/// arena unchanged (review of #2383, finding 2); the intersection, the cut
/// with the drill clear of the wall and the drill less the bar (two regions
/// touching at the point, one sector each) stay exact.
#[test]
fn region_routes_refuse_the_pinched_cut() {
    for compound in [false, true] {
        let label = if compound {
            "compound regions"
        } else {
            "regions"
        };
        let run = |topo: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId| {
            if compound {
                let a = topo.add_compound(Compound::new(vec![a]));
                let b = topo.add_compound(Compound::new(vec![b]));
                boolean_compound_regions(topo, op, a, b)
            } else {
                boolean_regions(topo, op, a, b)
            }
        };

        // Live counts leave compounds out, so the refused call's own
        // one-member compounds do not count as a change.
        let mut topo = Topology::new();
        let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0, 1.0, [0.0, 0.0]);
        let before = live_counts(&topo);
        assert!(
            matches!(
                run(&mut topo, BooleanOp::Cut, bar, drill),
                Err(OperationsError::ExactOnlyUnattainable { .. })
            ),
            "{label}: the pinched cut must refuse"
        );
        assert_eq!(live_counts(&topo), before, "{label}: the arena changed");

        for (op, r, a_is_bar, expected) in [
            (
                BooleanOp::Cut,
                6.0,
                true,
                vec![bar_volume() - shared_volume(6.0, 3.0)],
            ),
            (
                BooleanOp::Intersect,
                7.0,
                true,
                vec![shared_volume(7.0, 3.0)],
            ),
            (BooleanOp::Cut, 7.0, false, {
                let half = (PI * 49.0 * 60.0 - shared_volume(7.0, 3.0)) / 2.0;
                vec![half, half]
            }),
        ] {
            let case = format!("{label}: {op:?} r {r}");
            let mut topo = Topology::new();
            let (bar, drill) = bar_and_drill(&mut topo, r, 3.0, 1.0, [0.0, 0.0]);
            let (a, b) = if a_is_bar { (bar, drill) } else { (drill, bar) };
            let result = run(&mut topo, op, a, b).unwrap_or_else(|e| panic!("{case}: {e}"));
            let volumes = region_volumes(&topo, &result);
            assert_eq!(volumes.len(), expected.len(), "{case}: regions {volumes:?}");
            for (volume, want) in volumes.iter().zip(&expected) {
                assert!(
                    (volume - want).abs() <= 1e-6 * want,
                    "{case}: region volume {volume:.9}, closed form {want:.9}"
                );
            }
            for region in &result.regions {
                let report = validate_solid(&topo, region.solid).unwrap();
                assert!(report.is_valid(), "{case}: validation {report:?}");
                let mesh = tessellate_solid(&topo, region.solid, 0.05).unwrap();
                let quality = welded_mesh_quality(&mesh);
                assert!(quality.is_watertight(), "{case}: mesh {quality:?}");
            }
        }
    }
}

fn approximate_only(budget: f64) -> OperationContext {
    OperationContext::new().with_fallback(FallbackPolicy::ApproximateOnly { budget })
}

/// [`assert_refused`], and the region routes (plain, and with each operand
/// a one-member compound) and the mesh fallback run alone within `budget`
/// refusing too, the arena unchanged.
fn assert_refused_everywhere(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    budget: f64,
    label: &str,
) {
    assert_refused(topo, op, a, b, label);
    let before = live_counts(topo);
    assert!(
        matches!(
            boolean_regions(topo, op, a, b),
            Err(OperationsError::ExactOnlyUnattainable { .. })
        ),
        "{label}: the regions route must refuse"
    );
    let (ca, cb) = (
        topo.add_compound(Compound::new(vec![a])),
        topo.add_compound(Compound::new(vec![b])),
    );
    assert!(
        matches!(
            boolean_compound_regions(topo, op, ca, cb),
            Err(OperationsError::ExactOnlyUnattainable { .. })
        ),
        "{label}: the compound regions route must refuse"
    );
    let mesh = boolean_with_context(topo, op, a, b, &approximate_only(budget));
    assert!(
        matches!(mesh, Err(OperationsError::NonManifoldResult)),
        "{label}: the mesh fallback must refuse as non-manifold, got {:?}",
        mesh.map(|o| o.quality)
    );
    assert_eq!(live_counts(topo), before, "{label}: the arena changed");
}

/// The K10 bar and a radius-`r` drill at a hundredth of the scale, the bar
/// first fused with a 0.004 cube whose floor is `gap` above the contact
/// point `(0, 0.1, 0)`: a lump of its own, clear of the drill.
fn bar_and_cube_beside_the_contact(topo: &mut Topology, r: f64, gap: f64) -> (SolidId, SolidId) {
    let (bar, drill) = bar_and_drill(topo, r, 3.0, 0.01, [0.0, 0.0]);
    let cube = make_box(topo, 0.004, 0.004, 0.004).unwrap();
    place(topo, cube, &[Mat4::translation(-0.002, 0.1 + gap, -0.002)]);
    (boolean(topo, BooleanOp::Fuse, bar, cube).unwrap(), drill)
}

/// A lump beside the contact does not hide the pinch, however near it lies
/// (review of #2383, round 2, finding 1). On `e7523e53b` the pieces were read
/// from every result face near the point, so a cube 4e-4 above it (inside
/// the reach set by the walls, which stop 3.47e-4 short) counted as a
/// second piece and the pinched cut was kept exact by the plain, region and
/// one-member compound routes. Only the faces on the two walls count now,
/// and the walls' own faces are all that decide whether the contact is
/// read, so the cube refuses from 2e-3 down to 1e-8 away (either side of
/// the linear tolerance and of every margin the gate has used), on every
/// route and through the mesh fallback alone. With the drill clear of the
/// wall the same operands cut exact, and the drill less the bar and cube is
/// the two bodies touching at the point.
#[test]
fn a_lump_beside_the_contact_does_not_hide_the_pinch() {
    for gap in [2e-3, 4e-4, 1e-4, 1.1e-6, 9e-7, 5e-7, 1.1e-7, 9e-8, 1e-8] {
        let mut topo = Topology::new();
        let (both, drill) = bar_and_cube_beside_the_contact(&mut topo, 7.0, gap);
        assert_refused_everywhere(
            &mut topo,
            BooleanOp::Cut,
            both,
            drill,
            2e-4,
            &format!("cube {gap:e} above the point"),
        );
    }

    // The bar and the cube as separate members of a compound.
    let mut topo = Topology::new();
    let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0, 0.01, [0.0, 0.0]);
    let cube = make_box(&mut topo, 0.004, 0.004, 0.004).unwrap();
    place(
        &mut topo,
        cube,
        &[Mat4::translation(-0.002, 0.1004, -0.002)],
    );
    let before = live_counts(&topo);
    let (ca, cb) = (
        topo.add_compound(Compound::new(vec![bar, cube])),
        topo.add_compound(Compound::new(vec![drill])),
    );
    assert!(
        matches!(
            boolean_compound_regions(&mut topo, BooleanOp::Cut, ca, cb),
            Err(OperationsError::ExactOnlyUnattainable { .. })
        ),
        "two-member compound: the pinched cut must refuse"
    );
    assert_eq!(
        live_counts(&topo),
        before,
        "two-member compound: the arena changed"
    );

    let s3 = 1e-6;
    for gap in [4e-4, 1e-6] {
        let label = format!("r6 control, cube {gap:e} above the point");
        let mut topo = Topology::new();
        let (both, drill) = bar_and_cube_beside_the_contact(&mut topo, 6.0, gap);
        let solid = boolean(&mut topo, BooleanOp::Cut, both, drill)
            .unwrap_or_else(|e| panic!("{label}: {e}"));
        let expected = (bar_volume() - shared_volume(6.0, 3.0)).mul_add(s3, 6.4e-8);
        let probes = [
            (Point3::new(0.0, 0.102 + gap, 0.0), Inside),
            (Point3::new(0.0, 0.03, 0.0), Outside),
            (Point3::new(0.0, -0.09, 0.0), Inside),
            (Point3::new(0.0, 0.0995, 0.0), Inside),
        ];
        assert_exact_solid(&topo, solid, expected, 5e-4, &probes, &label);

        let label = format!("drill less bar and cube {gap:e} above the point");
        let mut topo = Topology::new();
        let (both, drill) = bar_and_cube_beside_the_contact(&mut topo, 7.0, gap);
        let result = boolean_regions(&mut topo, BooleanOp::Cut, drill, both)
            .unwrap_or_else(|e| panic!("{label}: {e}"));
        let half = (PI * 49.0 * 60.0 - shared_volume(7.0, 3.0)) * s3 / 2.0;
        let volumes = region_volumes(&topo, &result);
        assert_eq!(volumes.len(), 2, "{label}: regions {volumes:?}");
        for volume in volumes {
            assert!(
                (volume - half).abs() <= 1e-6 * half,
                "{label}: region volume {volume:e}, closed form {half:e}"
            );
        }
    }
}

/// The drill less the bar is two bodies touching at the point, one sector
/// of material each. With the exact pipeline skipped (`ApproximateOnly`)
/// the mesh fallback builds them apart and they stand (review of #2383,
/// round 2, finding 2): valid, two closed pieces (Euler characteristic 4),
/// material in each and air between, the volume within the deflection
/// times the area of the closed form, at three scales. On `e7523e53b` the
/// zero thickness proven from the operands refused it before any mesh was
/// built; the mesh is read now, and only one body touching itself is
/// refused: the bar less the drill, the arena unchanged. A fallback that
/// builds no mesh (its work limit at scale 100) keeps its own error.
#[test]
fn reversed_cut_through_the_mesh_keeps_its_two_pieces() {
    let options = ClassifyOptions::default();
    for scale in [0.01, 1.0, 100.0] {
        let label = format!("scale {scale}");
        let budget = 0.02 * scale;
        let mut topo = Topology::new();
        let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0, scale, [0.0, 0.0]);
        let outcome = boolean_with_context(
            &mut topo,
            BooleanOp::Cut,
            drill,
            bar,
            &approximate_only(budget),
        )
        .unwrap_or_else(|e| panic!("{label}: {e}"));
        assert!(
            matches!(outcome.quality, BooleanQuality::Approximate { .. }),
            "{label}: {:?}",
            outcome.quality
        );
        let solid = outcome.solid;
        let report = validate_solid(&topo, solid).unwrap();
        assert!(report.is_valid(), "{label}: validation {report:?}");
        let mesh = tessellate_solid(&topo, solid, budget).unwrap();
        let quality = welded_mesh_quality(&mesh);
        assert!(quality.is_watertight(), "{label}: mesh {quality:?}");
        assert_eq!(
            quality.euler_characteristic, 4,
            "{label}: two closed pieces"
        );
        let s3 = scale * scale * scale;
        let expected = (PI * 49.0 * 60.0 - shared_volume(7.0, 3.0)) * s3;
        let volume = solid_volume(&topo, solid, budget).unwrap();
        let area = solid_surface_area(&topo, solid, budget).unwrap();
        assert!(
            (volume - expected).abs() <= budget * area,
            "{label}: volume {volume:e}, closed form {expected:e}, slab {:e}",
            budget * area
        );
        for (point, want) in [
            (Point3::new(0.0, 3.0, 20.0), Inside),
            (Point3::new(0.0, 3.0, -20.0), Inside),
            (Point3::new(0.0, 3.0, 0.0), Outside),
            (Point3::new(0.0, 3.0, 35.0), Outside),
        ] {
            let point = Point3::new(point.x() * scale, point.y() * scale, point.z() * scale);
            let got = classify_point(&topo, solid, point, &options).unwrap();
            assert_eq!(got, want, "{label}: classify {point:?}");
        }

        // With the fallback allowed the exact pipeline answers at scales
        // 0.01 and 1 (the two bodies, exact). At scale 100 it fails, and the
        // mesh fallback at its default deflection stops at its work limit:
        // that error stands, never a non-manifold label on the valid split
        // (`e7523e53b` refused it as non-manifold before building a mesh).
        let mut topo = Topology::new();
        let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0, scale, [0.0, 0.0]);
        let before = live_counts(&topo);
        match boolean_with_context(
            &mut topo,
            BooleanOp::Cut,
            drill,
            bar,
            &OperationContext::new(),
        ) {
            Ok(outcome) if scale <= 1.0 => {
                assert_eq!(outcome.quality, BooleanQuality::Exact, "{label}, allowed");
                let volume = solid_volume(&topo, outcome.solid, 1e-3 * scale).unwrap();
                assert!(
                    (volume - expected).abs() <= 1e-6 * expected,
                    "{label}, allowed: volume {volume:e}, closed form {expected:e}"
                );
            }
            Err(OperationsError::InvalidInput { reason })
                if scale > 1.0 && reason.contains("mesh boolean work limit exceeded") =>
            {
                assert_eq!(
                    live_counts(&topo),
                    before,
                    "{label}, allowed: the arena changed"
                );
            }
            other => panic!(
                "{label}, allowed: the two bodies, or the mesh work limit at scale 100, got {:?}",
                other.map(|o| o.quality)
            ),
        }

        let mut topo = Topology::new();
        let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0, scale, [0.0, 0.0]);
        let before = live_counts(&topo);
        let pinched = boolean_with_context(
            &mut topo,
            BooleanOp::Cut,
            bar,
            drill,
            &approximate_only(budget),
        );
        assert!(
            matches!(pinched, Err(OperationsError::NonManifoldResult)),
            "{label}: the bar less the drill must refuse, got {:?}",
            pinched.map(|o| o.quality)
        );
        assert_eq!(live_counts(&topo), before, "{label}: the arena changed");
    }
}

/// The K10 drill moved off the contact by `dy`.
fn offset_cut(topo: &mut Topology, dy: f64) -> Result<SolidId, OperationsError> {
    let (bar, drill) = bar_and_drill(topo, 7.0, 3.0 + dy, 1.0, [0.0, 0.0]);
    boolean(topo, BooleanOp::Cut, bar, drill)
}

/// The tangent point is found within phase FF's tangency band, `1e-9` of
/// `r₁ + r₂` (1.7e-8 here), not the 1e-7 linear tolerance (review of #2383,
/// finding 5). Within the band, 1e-8 either side, the cut is the contact
/// and refused. Past it, at 3e-8 and 5e-8 (inside the linear tolerance) and
/// at 2e-7 (outside), the B-rep is no pinch: valid, of its closed-form
/// volume, with material where it should be. Its section edges pass
/// 3.7e-4 to 1e-3 from the point and no two of them come within 8.9e-4 of
/// each other there. At 2e-7 the display mesh is watertight too, and at
/// 3e-8 it is since the tessellator splits the chords two faces shared
/// across the sliver (see below).
#[test]
fn offsets_about_the_tangency_band() {
    for dy in [-1e-8, 1e-8] {
        let mut topo = Topology::new();
        let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0 + dy, 1.0, [0.0, 0.0]);
        assert_refused(&mut topo, BooleanOp::Cut, bar, drill, &format!("dy {dy}"));
    }
    let options = ClassifyOptions::default();
    for dy in [-5e-8, -3e-8, 3e-8, 5e-8] {
        let label = format!("dy {dy}");
        let mut topo = Topology::new();
        let solid = offset_cut(&mut topo, dy).unwrap_or_else(|e| panic!("{label}: {e}"));
        let report = validate_solid(&topo, solid).unwrap();
        assert!(report.is_valid(), "{label}: validation {report:?}");
        let expected = bar_volume() - shared_volume(7.0, 3.0 + dy);
        let volume = solid_volume(&topo, solid, 1e-3).unwrap();
        assert!(
            (volume - expected).abs() <= 1e-6 * expected,
            "{label}: volume {volume:.9}, closed form {expected:.9}"
        );
        for (point, want) in [
            (Point3::new(0.0, 3.0, 0.0), Outside),
            (Point3::new(0.0, -9.0, 0.0), Inside),
            (Point3::new(20.0, 9.0, 0.0), Inside),
            (Point3::new(0.0, 9.0, 0.0), Outside),
        ] {
            let got = classify_point(&topo, solid, point, &options).unwrap();
            assert_eq!(got, want, "{label}: classify {point:?}");
        }
    }
    for dy in [-2e-7, 2e-7] {
        let label = format!("dy {dy}");
        let mut topo = Topology::new();
        let solid = offset_cut(&mut topo, dy).unwrap_or_else(|e| panic!("{label}: {e}"));
        let probes = [
            (Point3::new(0.0, 3.0, 0.0), Outside),
            (Point3::new(0.0, -9.0, 0.0), Inside),
            (Point3::new(20.0, 9.0, 0.0), Inside),
        ];
        let expected = bar_volume() - shared_volume(7.0, 3.0 + dy);
        assert_exact_solid(&topo, solid, expected, 0.05, &probes, &label);
    }
}

/// The 3e-8 cut's B-rep is valid and of its closed-form volume. Its
/// display mesh at 0.05 welded into four non-manifold edges: near the point
/// the bar wall and the drill wall bound a tongue at most 1.3e-4 thick
/// between the same two stretches of the section loop, and both faces
/// triangulated it with no interior vertex, drawing the same four chords
/// between the loop's samples. The tessellator now splits such a chord on
/// all but one face, at that face's own surface point.
#[test]
fn display_mesh_just_past_the_tangency_band_is_watertight() {
    let mut topo = Topology::new();
    let solid = offset_cut(&mut topo, 3e-8).unwrap();
    let mesh = tessellate_solid(&topo, solid, 0.05).unwrap();
    let quality = welded_mesh_quality(&mesh);
    assert!(quality.is_watertight(), "{quality:?}");
}

/// Signed volume enclosed by a triangle mesh (divergence theorem).
fn mesh_volume(mesh: &remus_operations::tessellate::TriangleMesh) -> f64 {
    mesh.indices
        .chunks_exact(3)
        .map(|t| {
            let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
            let (a, b, c) = (
                [a.x(), a.y(), a.z()],
                [b.x(), b.y(), b.z()],
                [c.x(), c.y(), c.z()],
            );
            (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        })
        .sum()
}

/// Every half-edge of the mesh, its vertices welded on the 1 µm grid
/// `welded_mesh_quality` uses, runs once and has its reverse: the mesh is a
/// closed, consistently wound 2-manifold.
fn assert_consistently_wound(mesh: &remus_operations::tessellate::TriangleMesh, label: &str) {
    use std::collections::BTreeMap;
    #[allow(clippy::cast_possible_truncation)]
    let key = |i: u32| {
        let p = mesh.positions[i as usize];
        [p.x(), p.y(), p.z()].map(|c| (c * 1e6).round() as i64)
    };
    let mut half_edges: BTreeMap<([i64; 3], [i64; 3]), u32> = BTreeMap::new();
    for t in mesh.indices.chunks_exact(3) {
        let k = [key(t[0]), key(t[1]), key(t[2])];
        if k[0] == k[1] || k[1] == k[2] || k[2] == k[0] {
            continue;
        }
        for (a, b) in [(k[0], k[1]), (k[1], k[2]), (k[2], k[0])] {
            *half_edges.entry((a, b)).or_default() += 1;
        }
    }
    for (&(a, b), &n) in &half_edges {
        assert_eq!(n, 1, "{label}: half-edge {a:?} -> {b:?} runs {n} times");
        assert!(
            half_edges.contains_key(&(b, a)),
            "{label}: half-edge {a:?} -> {b:?} has no reverse"
        );
    }
}

/// The K10 cut either side of the tangency band, the drill's axis at
/// `y = 3 + dy`, both seams turned, at three deflections: each display mesh
/// is closed and consistently wound with or without welding, of the B-rep's
/// topology (one body, a slot when the drill breaks through the wall and a
/// tunnel under a bridge when it does not), enclosing the closed-form volume
/// within the chord slab, and not much larger than the mesh of the cut 2e-7
/// past the band on the same side. Before the shared chords were split, the
/// coincident-triangle pass cancelled the two faces' triangles across the
/// sliver, so most of these meshes, those at ±2e-7 included, closed with
/// extra handles (Euler characteristic up to 14). The B-rep stays exact:
/// valid, of its closed-form volume, with material where it should be.
#[test]
fn display_meshes_about_the_tangency_band() {
    let options = ClassifyOptions::default();
    for spin in [[0.0, 0.0], [0.7, 0.0], [0.0, 1.3], [2.0, 2.5]] {
        let mut sizes: Vec<(f64, f64, usize)> = Vec::new();
        for dy in [-2e-7, -5e-8, -3e-8, 3e-8, 5e-8, 2e-7] {
            let label = format!("spin {spin:?}, dy {dy}");
            let mut topo = Topology::new();
            let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0 + dy, 1.0, spin);
            let solid = boolean(&mut topo, BooleanOp::Cut, bar, drill)
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            let report = validate_solid(&topo, solid).unwrap();
            assert!(report.is_valid(), "{label}: validation {report:?}");
            let expected = bar_volume() - shared_volume(7.0, 3.0 + dy);
            let volume = solid_volume(&topo, solid, 1e-3).unwrap();
            assert!(
                (volume - expected).abs() <= 1e-6 * expected,
                "{label}: volume {volume:.9}, closed form {expected:.9}"
            );
            for (point, want) in [
                (Point3::new(0.0, 3.0, 0.0), Outside),
                (Point3::new(0.0, -9.0, 0.0), Inside),
                (Point3::new(20.0, 9.0, 0.0), Inside),
                (Point3::new(-20.0, 9.0, 0.0), Inside),
            ] {
                let got = classify_point(&topo, solid, point, &options).unwrap();
                assert_eq!(got, want, "{label}: classify {point:?}");
            }
            let area = solid_surface_area(&topo, solid, 1e-3).unwrap();
            for d in [0.5, 0.05, 0.01] {
                let label = format!("{label}, deflection {d}");
                let mesh = tessellate_solid(&topo, solid, d).unwrap();
                let quality = welded_mesh_quality(&mesh);
                assert!(quality.is_watertight(), "{label}: {quality:?}");
                // A slot through the wall (sphere-like) or a tunnel under the
                // wall's bridge (torus-like).
                let euler = if dy > 0.0 { 2 } else { 0 };
                assert_eq!(quality.euler_characteristic, euler, "{label}: {quality:?}");
                let census = remus_operations::tessellate::edge_census(&mesh);
                assert_eq!(census.boundary_edges, 0, "{label}: unwelded {census:?}");
                assert_eq!(census.non_manifold_edges, 0, "{label}: unwelded {census:?}");
                assert_consistently_wound(&mesh, &label);
                let enclosed = mesh_volume(&mesh);
                assert!(
                    (enclosed - expected).abs() <= d * area,
                    "{label}: mesh volume {enclosed:.6}, closed form {expected:.6}"
                );
                sizes.push((dy, d, quality.triangle_count));
            }
        }
        // A split adds one vertex and two triangles per shared chord (the
        // tessellator's unit tests bound the work exactly): the mesh near the
        // band stays within a quarter of the mesh past it.
        for &(dy, d, n) in &sizes {
            let far = 2e-7_f64.copysign(dy);
            let (_, _, reference) = sizes
                .iter()
                .copied()
                .find(|&(y, e, _)| y.to_bits() == far.to_bits() && e.to_bits() == d.to_bits())
                .unwrap();
            assert!(
                n * 4 <= reference * 5,
                "spin {spin:?}, dy {dy}, deflection {d}: {n} triangles, {reference} at {far}"
            );
        }
    }
}

/// The same cuts at a hundredth of the scale mesh closed and consistently
/// wound, enclosing the closed-form volume within the chord slab.
///
/// The offsets are applied before scaling, so the drill's axis lies
/// `dy / 100` off tangency here (3e-10 to 2e-9), outside the tangency band
/// (`1.7e-10`). The B-rep keeps the bridge (`dy < 0`) and opens the slot
/// (`dy > 0`) as at full scale (see
/// [`small_scale_cuts_keep_the_bridge_or_open_the_slot`]); the bridge is far
/// thinner than the 1 µm grid `welded_mesh_quality` welds on, so the welded
/// mesh's Euler characteristic is not read here.
#[test]
fn display_meshes_about_the_tangency_band_at_small_scale() {
    let scale = 0.01;
    for dy in [-2e-7, -3e-8, 3e-8, 2e-7] {
        let label = format!("scale {scale}, dy {dy}");
        let mut topo = Topology::new();
        let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0 + dy, scale, [0.0, 0.0]);
        let solid = boolean(&mut topo, BooleanOp::Cut, bar, drill)
            .unwrap_or_else(|e| panic!("{label}: {e}"));
        let report = validate_solid(&topo, solid).unwrap();
        assert!(report.is_valid(), "{label}: validation {report:?}");
        let expected = (bar_volume() - shared_volume(7.0, 3.0 + dy)) * scale.powi(3);
        let area = solid_surface_area(&topo, solid, 1e-3 * scale).unwrap();
        for d in [0.5 * scale, 0.05 * scale] {
            let label = format!("{label}, deflection {d}");
            let mesh = tessellate_solid(&topo, solid, d).unwrap();
            let quality = welded_mesh_quality(&mesh);
            assert!(quality.is_watertight(), "{label}: {quality:?}");
            assert_consistently_wound(&mesh, &label);
            let enclosed = mesh_volume(&mesh);
            assert!(
                (enclosed - expected).abs() <= d * area,
                "{label}: mesh volume {enclosed:.9}, closed form {expected:.9}"
            );
        }
    }
}

/// The B-rep of a solid read without meshing: `V − E + 2F − L` (2 for a
/// ball, 0 for a solid torus), the components of the section where a face
/// on the bar's carrier (radius `10 · scale`) meets one on the drill's
/// (`7 · scale`), and whether the bar's wall holds the contact point
/// `(x, 10 · scale, 0)` in its trim, the pair moved by `x` along the bar.
struct Census {
    faces: usize,
    loops: usize,
    edges: usize,
    vertices: usize,
    euler: i64,
    section_loops: usize,
    wall_at_contact: bool,
}

fn census(topo: &Topology, solid: SolidId, scale: f64, x: f64) -> Census {
    use std::collections::{BTreeMap, BTreeSet};
    let faces = remus_topology::explorer::solid_faces(topo, solid).unwrap();
    let carrier = |face: remus_topology::face::FaceId| match topo.face(face).unwrap().surface() {
        FaceSurface::Cylinder(c) if (c.radius() - 10.0 * scale).abs() <= 1e-9 * scale => Some(0),
        FaceSurface::Cylinder(c) if (c.radius() - 7.0 * scale).abs() <= 1e-9 * scale => Some(1),
        _ => None,
    };
    let (mut loops, mut edges, mut vertices) = (0, BTreeSet::new(), BTreeSet::new());
    let mut sides: BTreeMap<usize, [bool; 2]> = BTreeMap::new();
    let mut ends = BTreeMap::new();
    let mut wall_at_contact = false;
    let contact = Point3::new(x, 10.0 * scale, 0.0);
    for &face in &faces {
        let data = topo.face(face).unwrap();
        let side = carrier(face);
        if side == Some(0) {
            wall_at_contact |=
                remus_check::classify::surface_point_in_face(topo, face, contact).unwrap();
        }
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            loops += 1;
            for used in topo.wire(wire).unwrap().edges() {
                let edge = topo.edge(used.edge()).unwrap();
                let key = used.edge().index();
                edges.insert(key);
                vertices.insert(edge.start().index());
                vertices.insert(edge.end().index());
                ends.insert(key, (edge.start().index(), edge.end().index()));
                if let Some(k) = side {
                    sides.entry(key).or_default()[k] = true;
                }
            }
        }
    }
    // Union-find over the section's vertices: a component per root.
    let mut parent: BTreeMap<usize, usize> = BTreeMap::new();
    let root = |parent: &BTreeMap<usize, usize>, mut x: usize| {
        while let Some(&up) = parent.get(&x).filter(|&&up| up != x) {
            x = up;
        }
        x
    };
    for (key, on) in &sides {
        if on[0] && on[1] {
            let (a, b) = ends[key];
            parent.entry(a).or_insert(a);
            parent.entry(b).or_insert(b);
            let (ra, rb) = (root(&parent, a), root(&parent, b));
            parent.insert(ra, rb);
        }
    }
    let section_loops = parent.iter().filter(|(k, up)| k == up).count();
    let count = |n: usize| i64::try_from(n).unwrap();
    Census {
        faces: faces.len(),
        loops,
        edges: edges.len(),
        vertices: vertices.len(),
        euler: count(vertices.len()) - count(edges.len()) + 2 * count(faces.len()) - count(loops),
        section_loops,
        wall_at_contact,
    }
}

/// A cut that keeps the bridge (`dy < 0`: one body with a tunnel, two
/// section loops, the bar's wall over the contact point) or opens the slot
/// (`dy > 0`: a ball, one loop, the contact point in the opening), valid, of
/// its closed-form volume, with material where it should be, the pair moved
/// by `x` along the bar after scaling.
fn assert_bridge_or_slot(
    topo: &Topology,
    solid: SolidId,
    scale: f64,
    x: f64,
    dy: f64,
    label: &str,
) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: validation {report:?}");
    let c = census(topo, solid, scale, x);
    let bridge = dy < 0.0;
    assert_eq!(
        c.euler,
        if bridge { 0 } else { 2 },
        "{label}: V − E + 2F − L"
    );
    assert_eq!(
        c.section_loops,
        if bridge { 2 } else { 1 },
        "{label}: section loops"
    );
    assert_eq!(
        c.wall_at_contact, bridge,
        "{label}: bar wall at the contact point"
    );
    let expected = (bar_volume() - shared_volume(7.0, 3.0 + dy)) * scale.powi(3);
    let volume = solid_volume(topo, solid, 1e-3 * scale).unwrap();
    assert!(
        (volume - expected).abs() <= 1e-6 * expected,
        "{label}: volume {volume:e}, closed form {expected:e}"
    );
    let options = ClassifyOptions::default();
    for (point, want) in [
        (Point3::new(0.0, 3.0, 0.0), Outside),
        (Point3::new(0.0, -9.0, 0.0), Inside),
        (Point3::new(20.0, 9.0, 0.0), Inside),
        (Point3::new(-20.0, 9.0, 0.0), Inside),
        (Point3::new(0.0, 3.0, 9.0), Outside),
        (Point3::new(0.0, 9.5, 0.0), Outside),
    ] {
        let point = Point3::new(
            point.x().mul_add(scale, x),
            point.y() * scale,
            point.z() * scale,
        );
        let got = classify_point(topo, solid, point, &options).unwrap();
        assert_eq!(got, want, "{label}: classify {point:?}");
    }
}

/// The K10 cut `|dy|` off tangency (before scaling) keeps the bridge below
/// it and opens the slot above it at every scale the section's welds
/// resolve, read on the B-rep alone, every seam: down to `1e-3` the loops
/// either side of the bridge lie `1.5e-6` apart or more. Before, from a
/// tenth of the scale down (where the drill stops `3e-9` short of the wall)
/// the cylinder pair's sampler read the gap as contact and every bridge
/// came out a slot through the wall. A context with a tighter linear
/// tolerance builds the same bodies.
#[test]
fn small_scale_cuts_keep_the_bridge_or_open_the_slot() {
    for scale in [0.1, 0.01, 1e-3] {
        for spin in [[0.0, 0.0], [0.7, 0.0], [0.0, 1.3], [2.0, 2.5]] {
            for dy in [-2e-7, -3e-8, 3e-8, 2e-7] {
                let label = format!("scale {scale}, spin {spin:?}, dy {dy}");
                let mut topo = Topology::new();
                let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0 + dy, scale, spin);
                let solid = boolean(&mut topo, BooleanOp::Cut, bar, drill)
                    .unwrap_or_else(|e| panic!("{label}: {e}"));
                assert_bridge_or_slot(&topo, solid, scale, 0.0, dy, &label);
            }
        }
        for dy in [-3e-8, 3e-8] {
            let label = format!("scale {scale}, dy {dy}, linear tolerance 1e-10");
            let mut topo = Topology::new();
            let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0 + dy, scale, [0.0, 0.0]);
            let tight = exact_only().with_tolerance(Tolerance {
                linear: 1e-10,
                ..Tolerance::new()
            });
            let outcome = boolean_with_context(&mut topo, BooleanOp::Cut, bar, drill, &tight)
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            assert_eq!(outcome.quality, BooleanQuality::Exact, "{label}");
            assert_bridge_or_slot(&topo, outcome.solid, scale, 0.0, dy, &label);
        }
    }
}

/// Every region of a K10 operation at `scale`, moved by `x` along the bar
/// after scaling (the drill's axis at `y = 3 + dy`, operands swapped or not)
/// through the plain boolean (`route` 0), the region route (1) or one-member
/// compounds (2): its census (faces, loops, edges, vertices), `V − E + 2F −
/// L`, section loops and volume over `scale³`, each region valid; or the
/// refusal, with the arena and operands unchanged.
type Read = Result<Vec<([usize; 4], i64, usize, f64)>, String>;

fn read_op(scale: f64, x: f64, dy: f64, op: BooleanOp, swap: bool, route: usize) -> Read {
    let mut topo = Topology::new();
    let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0 + dy, scale, [0.0, 0.0]);
    if x != 0.0 {
        for s in [bar, drill] {
            place(&mut topo, s, &[Mat4::translation(x, 0.0, 0.0)]);
        }
    }
    let (a, b) = if swap { (drill, bar) } else { (bar, drill) };
    let before = live_counts(&topo);
    let operands = [a, b].map(|s| solid_volume(&topo, s, 1e-3 * scale).unwrap().to_bits());
    let solids = match route {
        0 => boolean(&mut topo, op, a, b).map(|s| vec![s]),
        1 => boolean_regions(&mut topo, op, a, b)
            .map(|r| r.regions.iter().map(|g| g.solid).collect()),
        _ => {
            let (ca, cb) = (
                topo.add_compound(Compound::new(vec![a])),
                topo.add_compound(Compound::new(vec![b])),
            );
            boolean_compound_regions(&mut topo, op, ca, cb)
                .map(|r| r.regions.iter().map(|g| g.solid).collect())
        }
    };
    let solids = match solids {
        Ok(solids) => solids,
        Err(e) => {
            assert_eq!(live_counts(&topo), before, "the arena changed on {e}");
            let after = [a, b].map(|s| solid_volume(&topo, s, 1e-3 * scale).unwrap().to_bits());
            assert_eq!(after, operands, "an operand changed on {e}");
            return Err(format!("{e:?}"));
        }
    };
    Ok(solids
        .into_iter()
        .map(|solid| {
            assert!(validate_solid(&topo, solid).unwrap().is_valid());
            let c = census(&topo, solid, scale, x);
            let volume = solid_volume(&topo, solid, 1e-3 * scale).unwrap() / scale.powi(3);
            (
                [c.faces, c.loops, c.edges, c.vertices],
                c.euler,
                c.section_loops,
                volume,
            )
        })
        .collect())
}

/// Every operation, in both operand orders, through the plain boolean and
/// the region routes (one-member compounds too), reads at a hundredth of the
/// scale as at full scale: the same regions with the same B-rep census
/// (faces, loops, edges, vertices, `V − E + 2F − L`, section loops), valid,
/// of the full-scale volumes scaled (the slot's intersection, which keeps
/// only a sliver of the bar's wall, a closed two-face shell); where full
/// scale refuses, the small scale refuses alike with the arena and operands
/// unchanged. Before, at the small
/// scale the bridge's cut was a slot, its union read one section loop or two
/// by operand order, and its intersection was refused in one order only.
#[test]
fn small_scale_operations_read_as_full_scale() {
    for dy in [-3e-8, 3e-8, -2e-7, 2e-7] {
        for op in [BooleanOp::Cut, BooleanOp::Fuse, BooleanOp::Intersect] {
            for swap in [false, true] {
                for route in 0..3 {
                    let label = format!("dy {dy}, {op:?}, swapped {swap}, route {route}");
                    let full = read_op(1.0, 0.0, dy, op, swap, route);
                    let small = read_op(0.01, 0.0, dy, op, swap, route);
                    match (&full, &small) {
                        (Ok(full), Ok(small)) => {
                            assert_eq!(full.len(), small.len(), "{label}: regions");
                            for (f, s) in full.iter().zip(small) {
                                assert_eq!((f.0, f.1, f.2), (s.0, s.1, s.2), "{label}: census");
                                assert!(
                                    (f.3 - s.3).abs() <= 1e-6 * f.3,
                                    "{label}: volume {} scaled, {} at full scale",
                                    s.3,
                                    f.3
                                );
                            }
                        }
                        (Err(f), Err(s)) => assert_eq!(f, s, "{label}: refusals"),
                        _ => panic!("{label}: full scale {full:?}, small {small:?}"),
                    }
                }
            }
        }
    }
}

/// Within the tangency band at a hundredth of the scale (`1e-8` before
/// scaling, `1e-10` after, inside the band's `1.7e-10`) the cut is the
/// contact and refused on every route, as at full scale. Ten times smaller
/// still (`1e-4`), where the bridge's loops would pass `4e-7` apart and
/// the exact pipeline does not resolve them, every cut is refused as
/// exact-only, under a tighter linear tolerance too, with the arena and
/// operands unchanged, as on `main`: never an exact body of the wrong shape.
/// The region route, refused as exact-only on `main`, now meets the
/// cylinder sampler's refusal (`ConvergenceFailure`: the gap's reading is
/// under the rounding) first.
#[test]
fn below_the_resolved_scales_the_cut_is_refused() {
    for dy in [-1e-8, 1e-8] {
        let mut topo = Topology::new();
        let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0 + dy, 0.01, [0.0, 0.0]);
        assert_refused(
            &mut topo,
            BooleanOp::Cut,
            bar,
            drill,
            &format!("scale 0.01, dy {dy}"),
        );
    }
    for dy in [-2e-7, -3e-8, 3e-8, 2e-7] {
        for linear in [1e-7, 1e-10] {
            let label = format!("scale 1e-4, dy {dy}, linear tolerance {linear}");
            let mut topo = Topology::new();
            let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0 + dy, 1e-4, [0.0, 0.0]);
            let before = live_counts(&topo);
            let operands = [bar, drill].map(|s| solid_volume(&topo, s, 1e-7).unwrap().to_bits());
            let context = exact_only().with_tolerance(Tolerance {
                linear,
                ..Tolerance::new()
            });
            let refused = boolean_with_context(&mut topo, BooleanOp::Cut, bar, drill, &context);
            assert!(
                matches!(refused, Err(OperationsError::ExactOnlyUnattainable { .. })),
                "{label}: got {:?}",
                refused.map(|o| o.quality)
            );
            // The region routes meet the sampler's own refusal first, and
            // report it as the plain cut does: a quality refusal, not a
            // solver that failed (#2375 review, round 4).
            let refused = boolean_regions(&mut topo, BooleanOp::Cut, bar, drill);
            assert!(
                matches!(refused, Err(OperationsError::ExactOnlyUnattainable { .. })),
                "{label}: regions {:?}",
                refused.map(|r| r.regions.len())
            );
            let (ca, cb) = (
                topo.add_compound(Compound::new(vec![bar])),
                topo.add_compound(Compound::new(vec![drill])),
            );
            let refused = boolean_compound_regions(&mut topo, BooleanOp::Cut, ca, cb);
            assert!(
                matches!(refused, Err(OperationsError::ExactOnlyUnattainable { .. })),
                "{label}: compound regions {:?}",
                refused.map(|r| r.regions.len())
            );
            let refused = boolean_with_entity_evolution(&mut topo, BooleanOp::Cut, bar, drill);
            assert!(
                matches!(refused, Err(OperationsError::ExactOnlyUnattainable { .. })),
                "{label}: entity evolution {:?}",
                refused.map(|r| r.0)
            );
            assert_eq!(live_counts(&topo), before, "{label}: the arena changed");
            let after = [bar, drill].map(|s| solid_volume(&topo, s, 1e-7).unwrap().to_bits());
            assert_eq!(after, operands, "{label}: an operand changed");
        }
    }
}

/// #2375 review: the K10 pair at a hundredth of the scale moved 2000 and
/// 5000 along the bar after scaling reads every operation, in both operand
/// orders, through the plain boolean and the region routes, as where it
/// lies: the same regions with the same B-rep census and volume, and the
/// same refusals with the arena and operands unchanged. The cut keeps its
/// bridge (or opens its slot) at every seam, with material where it should
/// be. Before, about the stored origins 2000 out, their rounding (`2.4e-10`
/// in squared lengths) hid the bridge's dip (`-1.7e-10`): every route cut a
/// slot through the wall, the union read one section loop, and 5000 out the
/// slot's intersection built two loops in one order.
#[test]
fn far_placed_operations_read_as_where_they_lie() {
    for dy in [-3e-8, 3e-8, -2e-7, 2e-7] {
        for op in [BooleanOp::Cut, BooleanOp::Fuse, BooleanOp::Intersect] {
            for swap in [false, true] {
                for route in 0..3 {
                    let here = read_op(0.01, 0.0, dy, op, swap, route);
                    for x in [2000.0, 5000.0] {
                        let label =
                            format!("x {x}, dy {dy}, {op:?}, swapped {swap}, route {route}");
                        let far = read_op(0.01, x, dy, op, swap, route);
                        match (&here, &far) {
                            (Ok(here), Ok(far)) => {
                                assert_eq!(here.len(), far.len(), "{label}: regions");
                                for (h, f) in here.iter().zip(far) {
                                    assert_eq!((h.0, h.1, h.2), (f.0, f.1, f.2), "{label}: census");
                                    assert!(
                                        (h.3 - f.3).abs() <= 1e-6 * h.3,
                                        "{label}: volume {} out, {} where it lies",
                                        f.3,
                                        h.3
                                    );
                                }
                            }
                            (Err(h), Err(f)) => assert_eq!(h, f, "{label}: refusals"),
                            _ => panic!("{label}: where it lies {here:?}, out {far:?}"),
                        }
                    }
                }
            }
        }
    }
    for x in [2000.0, 5000.0] {
        for spin in [[0.0, 0.0], [0.7, 0.0], [0.0, 1.3], [2.0, 2.5]] {
            for dy in [-3e-8, 3e-8] {
                let label = format!("x {x}, spin {spin:?}, dy {dy}");
                let mut topo = Topology::new();
                let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0 + dy, 0.01, spin);
                for s in [bar, drill] {
                    place(&mut topo, s, &[Mat4::translation(x, 0.0, 0.0)]);
                }
                let solid = boolean(&mut topo, BooleanOp::Cut, bar, drill)
                    .unwrap_or_else(|e| panic!("{label}: {e}"));
                assert_bridge_or_slot(&topo, solid, 0.01, x, dy, &label);
            }
        }
    }
}

/// A K10 cut at `scale`, moved by `x`: the bridge or the slot, or refused
/// with the arena and operands unchanged. Returns whether it was built.
fn cut_reads_or_refuses(scale: f64, x: f64, dy: f64, spin: [f64; 2], route: usize) -> bool {
    let label = format!("scale {scale}, x {x}, spin {spin:?}, dy {dy}, route {route}");
    let mut topo = Topology::new();
    let (bar, drill) = bar_and_drill(&mut topo, 7.0, 3.0 + dy, scale, spin);
    if x != 0.0 {
        for s in [bar, drill] {
            place(&mut topo, s, &[Mat4::translation(x, 0.0, 0.0)]);
        }
    }
    let before = live_counts(&topo);
    let operands = [bar, drill].map(|s| solid_volume(&topo, s, 1e-3 * scale).unwrap().to_bits());
    let built = if route == 0 {
        boolean(&mut topo, BooleanOp::Cut, bar, drill).map(|s| vec![s])
    } else {
        boolean_regions(&mut topo, BooleanOp::Cut, bar, drill)
            .map(|r| r.regions.iter().map(|g| g.solid).collect::<Vec<_>>())
    };
    match built {
        Ok(solids) => {
            assert_eq!(solids.len(), 1, "{label}: regions");
            assert_bridge_or_slot(&topo, solids[0], scale, x, dy, &label);
            true
        }
        Err(e) => {
            assert_eq!(
                live_counts(&topo),
                before,
                "{label}: the arena changed on {e}"
            );
            let after =
                [bar, drill].map(|s| solid_volume(&topo, s, 1e-3 * scale).unwrap().to_bits());
            assert_eq!(after, operands, "{label}: an operand changed on {e}");
            false
        }
    }
}

/// #2375 review: below a thousandth of the scale the cut keeps its bridge
/// wherever the section's loops resolve. At `8e-4` and `7e-4` (loops `1.1e-6`
/// apart) the bridge is built at every seam on both routes; before, at
/// `7e-4` the flanks' discriminants (`8.3e-8`) fell under the absolute
/// `1e-7` the sampler held them to, and it cut a slot through the wall. The
/// slot just past the wall (`3e-8` before scaling) opens a neck within the
/// fit target at `7e-4` and is refused, as is either side at `5e-4`; the
/// cuts `2e-7` off tangency are built. Moved 2000 along the bar, the `7e-4`
/// bridge is built or refused, never a slot. Every refusal leaves the arena
/// and operands unchanged.
#[test]
fn below_a_thousandth_the_cut_is_exact_or_refused() {
    for spin in [[0.0, 0.0], [0.7, 0.0], [0.0, 1.3], [2.0, 2.5]] {
        for route in 0..2 {
            for scale in [8e-4, 7e-4] {
                for dy in [-2e-7, -3e-8] {
                    assert!(
                        cut_reads_or_refuses(scale, 0.0, dy, spin, route),
                        "scale {scale}, spin {spin:?}, dy {dy}, route {route}: refused"
                    );
                }
            }
            for (scale, dy) in [(7e-4, 3e-8), (5e-4, -3e-8), (5e-4, 3e-8)] {
                assert!(
                    !cut_reads_or_refuses(scale, 0.0, dy, spin, route),
                    "scale {scale}, spin {spin:?}, dy {dy}, route {route}: built"
                );
            }
            for (scale, dy) in [(7e-4, 2e-7), (5e-4, -2e-7), (5e-4, 2e-7)] {
                assert!(
                    cut_reads_or_refuses(scale, 0.0, dy, spin, route),
                    "scale {scale}, spin {spin:?}, dy {dy}, route {route}: refused"
                );
            }
            for dy in [-2e-7, -3e-8] {
                cut_reads_or_refuses(7e-4, 2000.0, dy, spin, route);
            }
        }
    }
}

/// The K10 bar over `x ∈ [bar_x.0, bar_x.1]` and drill over
/// `z ∈ [drill_z.0, drill_z.1]` at `scale`, the drill's axis at `y = 3 + dy`.
fn trimmed_bar_and_drill(
    topo: &mut Topology,
    scale: f64,
    dy: f64,
    bar_x: (f64, f64),
    drill_z: (f64, f64),
) -> (SolidId, SolidId) {
    let bar = make_cylinder(topo, 10.0 * scale, (bar_x.1 - bar_x.0) * scale).unwrap();
    place(
        topo,
        bar,
        &[
            Mat4::rotation_y(FRAC_PI_2),
            Mat4::translation(bar_x.0 * scale, 0.0, 0.0),
        ],
    );
    let drill = make_cylinder(topo, 7.0 * scale, (drill_z.1 - drill_z.0) * scale).unwrap();
    place(
        topo,
        drill,
        &[Mat4::translation(
            0.0,
            (3.0 + dy) * scale,
            drill_z.0 * scale,
        )],
    );
    (bar, drill)
}

/// The face counts of `solid`'s shells, its volume over `scale³` and its
/// strict validity.
fn shape(topo: &Topology, solid: SolidId, scale: f64) -> (usize, f64, bool) {
    (
        remus_topology::explorer::solid_faces(topo, solid)
            .unwrap()
            .len(),
        solid_volume(topo, solid, 1e-3 * scale).unwrap() / scale.powi(3),
        validate_solid(topo, solid).unwrap().is_valid(),
    )
}

/// The least distance from the edges of `solid` (each sampled at 33
/// parameters over its trim, ends included) to a finite solid cylinder of
/// radius `r` about the line through `centre` along `axis` (`0` for `x`, `2`
/// for `z`), between `lo` and `hi` along it: `0` for a sample inside it. A
/// section edge of the two operands lies on both, so a result carrying one
/// reads `0`.
fn edge_clearance(
    topo: &Topology,
    solid: SolidId,
    axis: usize,
    centre: [f64; 2],
    r: f64,
    (lo, hi): (f64, f64),
) -> f64 {
    let distance = |p: Point3| {
        let c = [p.x(), p.y(), p.z()];
        let (along, across) = if axis == 0 {
            (c[0], [c[1], c[2]])
        } else {
            (c[2], [c[0], c[1]])
        };
        let radial = ((across[0] - centre[0]).hypot(across[1] - centre[1]) - r).max(0.0);
        let axial = (lo - along).max(along - hi).max(0.0);
        radial.hypot(axial)
    };
    let mut least = f64::INFINITY;
    for id in remus_topology::explorer::solid_edges(topo, solid).unwrap() {
        let edge = topo.edge(id).unwrap();
        let (p0, p1) = (
            topo.vertex(edge.start()).unwrap().point(),
            topo.vertex(edge.end()).unwrap().point(),
        );
        let (t0, t1) = edge.strict_domain().expect("edge parameter authority");
        for k in 0..=32 {
            let t = t0 + (t1 - t0) * f64::from(k) / 32.0;
            least = least.min(distance(edge.curve().evaluate_with_endpoints(t, p0, p1)));
        }
    }
    least
}

/// Whether every face of `solid` lies on a carrier of the cylinder of radius
/// `r` along `axis` (`0` for `x`, `2` for `z`): its wall, or a plane square
/// to the axis.
fn faces_on_own_carriers(topo: &Topology, solid: SolidId, axis: usize, r: f64) -> bool {
    remus_topology::explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .all(|id| match topo.face(id).unwrap().surface() {
            FaceSurface::Cylinder(c) => {
                let a = c.axis();
                let along = if axis == 0 { a.x() } else { a.z() };
                (c.radius() - r).abs() <= 1e-9 * r && (along.abs() - 1.0).abs() <= 1e-12
            }
            FaceSurface::Plane { normal, .. } => {
                let along = if axis == 0 { normal.x() } else { normal.z() };
                (along.abs() - 1.0).abs() <= 1e-12
            }
            _ => false,
        })
}

/// #2375 review (round 4): the bar trimmed to `x ∈ [6.8, 30]` and the drill
/// to `z ∈ [9.95, 30]` lie `0.0351` apart (times the scale; the bar's
/// `x = 6.8` rim and the drill's `z = 9.95` rim are nearest, `0.34` apart
/// where their extents overlap); their carriers touch at `(0, 10, 0)`, far
/// from both
/// faces. Every cut returns its blank, valid, of its own volume (its faces
/// kept, some split where the other's box crosses them), with no section
/// edge (every edge, sampled, at least `0.03` from the other operand, every
/// face on the blank's own carriers), and the fuse the
/// two lumps, valid, at every scale down to
/// `1e-4`, either side of the tangency, through the exact-only and the
/// default plain boolean, with the operands unchanged. The intersection, in
/// either order, is the empty solid with nothing else added: the operands
/// are certified apart by a clear gap past the tolerance (it was refused
/// atomically before that certificate). Before, at `7e-4` and `1e-4` the
/// neck where the carriers touch refused every operation.
#[test]
fn trimmed_clear_of_the_contact_every_operation_reads_its_lumps() {
    let mut empty_intersections = 0;
    for scale in [1.0, 1e-2, 7e-4, 1e-4] {
        for dy in [-3e-8, 3e-8, 2e-7] {
            let mut topo = Topology::new();
            let (bar, drill) =
                trimmed_bar_and_drill(&mut topo, scale, dy, (6.8, 30.0), (9.95, 30.0));
            let lumps = [bar, drill].map(|s| shape(&topo, s, scale));
            let operands =
                [bar, drill].map(|s| solid_volume(&topo, s, 1e-3 * scale).unwrap().to_bits());
            assert!(
                (lumps[0].1 - PI * 100.0 * 23.2).abs() <= 1e-9 * lumps[0].1,
                "bar volume {}",
                lumps[0].1
            );
            for exact in [true, false] {
                for (op, a, b, want) in [
                    (BooleanOp::Cut, bar, drill, Some(lumps[0])),
                    (BooleanOp::Cut, drill, bar, Some(lumps[1])),
                    (
                        BooleanOp::Fuse,
                        bar,
                        drill,
                        Some((lumps[0].0 + lumps[1].0, lumps[0].1 + lumps[1].1, true)),
                    ),
                    (BooleanOp::Intersect, bar, drill, None),
                    (BooleanOp::Intersect, drill, bar, None),
                ] {
                    let label = format!("scale {scale}, dy {dy}, {op:?}, exact-only {exact}");
                    let before = live_counts(&topo);
                    let result = if exact {
                        boolean_with_context(&mut topo, op, a, b, &exact_only()).map(|o| o.solid)
                    } else {
                        boolean(&mut topo, op, a, b)
                    };
                    match (result, want) {
                        (Ok(solid), Some((faces, volume, valid))) => {
                            let got = shape(&topo, solid, scale);
                            // No section edge: every edge of a cut stays clear
                            // of the other operand by their `0.0351` separation,
                            // and every face lies on its blank's own carriers.
                            let drill_solid = |t: &Topology, s: SolidId| {
                                edge_clearance(
                                    t,
                                    s,
                                    2,
                                    [0.0, (3.0 + dy) * scale],
                                    7.0 * scale,
                                    (9.95 * scale, 30.0 * scale),
                                )
                            };
                            let bar_solid = |t: &Topology, s: SolidId| {
                                edge_clearance(
                                    t,
                                    s,
                                    0,
                                    [0.0, 0.0],
                                    10.0 * scale,
                                    (6.8 * scale, 30.0 * scale),
                                )
                            };
                            if matches!(op, BooleanOp::Cut) {
                                let (clear, own) = if a == bar {
                                    (
                                        drill_solid(&topo, solid),
                                        faces_on_own_carriers(&topo, solid, 0, 10.0 * scale),
                                    )
                                } else {
                                    (
                                        bar_solid(&topo, solid),
                                        faces_on_own_carriers(&topo, solid, 2, 7.0 * scale),
                                    )
                                };
                                assert!(
                                    clear >= 0.03 * scale,
                                    "{label}: an edge {clear:e} from the other operand"
                                );
                                assert!(own, "{label}: a face off the blank's carriers");
                            }
                            // The boolean may split a face where the other
                            // operand's box crosses it; it never drops one.
                            assert!(got.0 >= faces, "{label}: {} faces, below {faces}", got.0);
                            assert!(
                                (got.1 - volume).abs() <= 1e-9 * volume,
                                "{label}: volume {} vs {volume}",
                                got.1
                            );
                            assert_eq!(got.2, valid, "{label}: valid");
                        }
                        (Ok(solid), None) => {
                            // Newly proven: the operands are apart by
                            // `0.0351` times the scale, far past the
                            // tolerance, along an oblique plane. Nothing but
                            // the empty sentinel (one shell, one solid) is
                            // added.
                            assert!(topo.is_empty_solid(solid), "{label}: not empty");
                            let mut grown = before;
                            grown[4] += 1;
                            grown[5] += 1;
                            assert_eq!(live_counts(&topo), grown, "{label}: the arena changed");
                            empty_intersections += 1;
                        }
                        (Err(OperationsError::ExactOnlyUnattainable { .. }), None) if exact => {
                            assert_eq!(live_counts(&topo), before, "{label}: the arena changed");
                        }
                        (Err(e), None) if !exact => {
                            assert_eq!(
                                live_counts(&topo),
                                before,
                                "{label}: {e}: the arena changed"
                            );
                        }
                        (got, _) => panic!("{label}: {:?}", got.map(|s| shape(&topo, s, scale))),
                    }
                    let after = [bar, drill]
                        .map(|s| solid_volume(&topo, s, 1e-3 * scale).unwrap().to_bits());
                    assert_eq!(after, operands, "{label}: an operand changed");
                }
            }
        }
    }
    // Every intersection, at every scale and placement, in both orders and
    // under both policies, is the certified empty solid: none falls back to
    // the refusal arms above.
    assert_eq!(empty_intersections, 4 * 3 * 2 * 2);
    // The invariant sees a section: the drill less the bar trimmed to
    // `x ≥ 6.8` alone, which crosses it, keeps edges on the bar's wall.
    let mut topo = Topology::new();
    let (bar, drill) = trimmed_bar_and_drill(&mut topo, 1.0, -3e-8, (6.8, 30.0), (-30.0, 30.0));
    let cut = boolean(&mut topo, BooleanOp::Cut, drill, bar).unwrap();
    assert!(edge_clearance(&topo, cut, 0, [0.0, 0.0], 10.0, (6.8, 30.0)) <= 1e-9);
    assert!(!faces_on_own_carriers(&topo, cut, 2, 7.0));
}

/// #2375 review (round 4): a trim that keeps only one face clear of the
/// neck (the bar from `x = 6.8`, which still crosses the drill at
/// `x ∈ [6.8, 7]`, or the drill from `z = 9.95`, which still crosses the
/// bar under its crest) reads as `461ca2dd` read it at `7e-4` and `1e-4`:
/// the plain boolean refuses with `ExactOnlyUnattainable`, as it does at
/// full scale, and no route reports the neck's unresolved section as a
/// solver failure; every refusal leaves the arena and operands unchanged.
#[test]
fn a_single_trim_clear_of_the_neck_reads_as_before() {
    for (bar_x, drill_z) in [((6.8, 30.0), (-30.0, 30.0)), ((-30.0, 30.0), (9.95, 30.0))] {
        for scale in [7e-4, 1e-4] {
            for dy in [-3e-8, 3e-8] {
                for op in [BooleanOp::Cut, BooleanOp::Fuse, BooleanOp::Intersect] {
                    for swap in [false, true] {
                        let label = format!(
                            "bar {bar_x:?}, drill {drill_z:?}, scale {scale}, dy {dy}, {op:?}, swapped {swap}"
                        );
                        let mut topo = Topology::new();
                        let (bar, drill) =
                            trimmed_bar_and_drill(&mut topo, scale, dy, bar_x, drill_z);
                        let (a, b) = if swap { (drill, bar) } else { (bar, drill) };
                        let before = live_counts(&topo);
                        let plain = boolean_with_context(&mut topo, op, a, b, &exact_only());
                        assert!(
                            matches!(plain, Err(OperationsError::ExactOnlyUnattainable { .. })),
                            "{label}: {:?}",
                            plain.map(|o| o.quality)
                        );
                        let regions = boolean_regions(&mut topo, op, a, b);
                        match regions {
                            Err(OperationsError::Algo(AlgoError::Math(
                                MathError::ConvergenceFailure { iterations: 0 },
                            ))) => panic!("{label}: the neck's refusal read as a solver failure"),
                            Err(_) => {}
                            Ok(r) => panic!("{label}: regions {}", r.regions.len()),
                        }
                        assert_eq!(live_counts(&topo), before, "{label}: the arena changed");
                    }
                }
            }
        }
    }
}
