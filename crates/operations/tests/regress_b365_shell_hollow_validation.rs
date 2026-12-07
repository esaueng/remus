//! `shell` returned closed hollows whose cavity skin crossed itself (B365).
//!
//! Found 2026-12-06 by a local `modifier_ops` run at the CI budget. Two
//! inputs, both shelled closed:
//!
//! - an r6 h6 cylinder with a blind r1.5 pocket cut 3.5 deep from its top,
//!   centred 4.27 off the axis, so 0.228 of wall stands between the pocket and
//!   the outside; shelled at 0.25;
//! - a 1 x 6.5 x 1.5 box fused with a 6 x 1.5 x 3.5 box turned 45 degrees
//!   about Z and moved to (-2, 2.5, -0.5); shelled at 0.6, more than half the
//!   first box's width.
//!
//! Each inner face is placed by the miter positions of its own vertices and
//! knows nothing of the faces it might cross, so where a wall is thinner than
//! twice the thickness the offset faces pass through each other. The edges
//! still pair up, so the shell's closing gate (edge uses plus the RELAXED
//! validator) accepted both. Strict validation does not: the pocket's cavity
//! top carries a hole that crosses its outer loop, and the fused boxes' cavity
//! carries an inner wire that breaks its cap's nesting parity. Both meshed
//! open (41 and 8 boundary half-edges at the harness deflection).
//!
//! Fix: the gate runs the strict validator, with the generated inner skin
//! declared as cavity, read as a cavity shell would be: exempt only from the
//! veto on one outer component nested inside another, which reports every
//! correct closed hollow as a disconnected shell because `shell` stores the
//! cavity skin in the outer shell. Neither body has a cavity at those
//! thicknesses that this construction can build, so both now refuse typed
//! with the source unchanged. Thicknesses where the wall is wider than twice
//! the thickness still build, valid and closed, against closed-form volumes.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stderr,
    missing_docs
)]

use std::f64::consts::{FRAC_PI_4, PI};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{mass_properties, solid_bounding_box, solid_volume};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::shell_op::shell;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::{Severity, validate_solid, validate_solid_relaxed};
use remus_topology::Topology;
use remus_topology::explorer;
use remus_topology::solid::SolidId;

/// The pocketed cylinder at scale `s`, translated by `at`.
fn pocket(topo: &mut Topology, s: f64, at: [f64; 3]) -> SolidId {
    let stock = make_cylinder(topo, 6.0 * s, 6.0 * s).unwrap();
    let tool = make_cylinder(topo, 1.5 * s, 6.0 * s).unwrap();
    transform_solid(topo, tool, &Mat4::translation(-4.0 * s, -1.5 * s, 2.5 * s)).unwrap();
    let body = boolean(topo, BooleanOp::Cut, stock, tool).unwrap();
    transform_solid(topo, body, &Mat4::translation(at[0], at[1], at[2])).unwrap();
    body
}

/// A point in the pocket's wall skin, half a thickness out from the pocket on
/// the ray from the axis through the pocket's centre, at mid pocket height.
fn pocket_wall_skin(t: f64, p: &impl Fn(f64, f64, f64) -> Point3) -> Point3 {
    let d = (4.0f64 * 4.0 + 1.5 * 1.5).sqrt();
    let k = (d + 1.5 + 0.5 * t) / d;
    p(-4.0 * k, -1.5 * k, 4.0)
}

/// Closed form of the pocketed cylinder at scale 1.
fn pocket_volume() -> f64 {
    PI * 6.0f64.powi(2) * 6.0 - PI * 1.5f64.powi(2) * 3.5
}

/// Closed form of the pocketed cylinder hollowed closed at `t` while the
/// cavity exists (`t` below half the 0.228 wall): the outer wall offset to
/// `6 - t` over `[t, 6 - t]`, less the pocket widened to `1.5 + t` from its
/// floor lowered to `2.5 - t` up to the cavity's top at `6 - t`.
fn pocket_hollow_volume(t: f64) -> f64 {
    let cavity = PI * (6.0 - t).powi(2) * (6.0 - 2.0 * t) - PI * (1.5 + t).powi(2) * 3.5;
    pocket_volume() - cavity
}

fn fused_boxes(topo: &mut Topology) -> SolidId {
    let stock = make_box(topo, 1.0, 6.5, 1.5).unwrap();
    let tool = make_box(topo, 6.0, 1.5, 3.5).unwrap();
    let place = Mat4::translation(-2.0, 2.5, -0.5) * Mat4::rotation_z(FRAC_PI_4);
    transform_solid(topo, tool, &place).unwrap();
    boolean(topo, BooleanOp::Fuse, stock, tool).unwrap()
}

fn harness_deflection(topo: &Topology, solid: SolidId) -> f64 {
    let bb = solid_bounding_box(topo, solid).unwrap();
    ((bb.max - bb.min).length() * 4e-5).max(1e-7) * 4.0
}

fn assert_closed_mesh(topo: &Topology, solid: SolidId, what: &str) {
    for d in [0.1, 0.01, harness_deflection(topo, solid)] {
        let mesh = tessellate_solid(topo, solid, d).unwrap();
        assert_eq!(boundary_edge_count(&mesh), 0, "{what}: open mesh at {d}");
        assert_eq!(non_manifold_edge_count(&mesh), 0, "{what}: at {d}");
    }
}

fn classify(topo: &Topology, solid: SolidId, p: Point3) -> PointClassification {
    classify_point(topo, solid, p, &ClassifyOptions::default()).unwrap()
}

/// Strict errors other than the disconnected-shell report every closed
/// `shell` result carries, its cavity skin being stored in the outer shell.
fn strict_errors_beyond_disconnection(topo: &Topology, solid: SolidId) -> Vec<String> {
    validate_solid(topo, solid)
        .unwrap()
        .issues
        .into_iter()
        .filter(|i| i.severity == Severity::Error)
        .map(|i| i.description)
        .filter(|d| !d.starts_with("shell is disconnected"))
        .collect()
}

/// `shell` refuses, typed, with the source arena unchanged, and the refusal
/// names the strict check the crossed skin fails.
fn assert_refused(topo: &mut Topology, body: SolidId, t: f64, check: &str, what: &str) {
    let before = remus_io::arena_io::serialize_solid(topo, body).unwrap();
    let err = shell(topo, body, t, &[]).expect_err(what);
    let OperationsError::Unsupported { operation, reason } = &err else {
        panic!("{what}: expected a typed Unsupported refusal, got {err}");
    };
    assert_eq!(*operation, "shell");
    assert!(
        reason.contains("strict validation") && reason.contains(check),
        "{what}: {reason}"
    );
    let after = remus_io::arena_io::serialize_solid(topo, body).unwrap();
    assert_eq!(before, after, "{what}: the refusal changed the source");
}

/// The two base bodies are sound: the defect is the shell's, not the
/// boolean's.
#[test]
fn base_bodies_are_valid_closed_and_measured() {
    let mut topo = Topology::new();
    let body = pocket(&mut topo, 1.0, [0.0; 3]);
    assert!(validate_solid(&topo, body).unwrap().is_valid());
    assert_closed_mesh(&topo, body, "pocket base");
    let v = solid_volume(&topo, body, 1e-3).unwrap();
    assert!((v - pocket_volume()).abs() < 1e-9 * pocket_volume(), "{v}");

    let mut topo = Topology::new();
    let body = fused_boxes(&mut topo);
    assert!(validate_solid(&topo, body).unwrap().is_valid());
    assert_closed_mesh(&topo, body, "fused base");
    // 9.75 + 31.5 less the 2.25 the turned box overlaps the first one by. Over
    // the first box's x in [0, 1] the turned box lies between its long sides
    // y = x + 4.5 and y = x + 4.5 + 1.5 sqrt2 (past the end y = 6.5), so the
    // overlap is the band from y = x + 4.5 to 6.5, of area
    // integral_0^1 (2 - x) dx = 1.5, through the first box's height 1.5.
    let v = solid_volume(&topo, body, 1e-3).unwrap();
    assert!((v - 39.0).abs() < 1e-9 * 39.0, "{v}");
}

/// The minimized fuzz inputs refuse, typed and transactional. Before the fix
/// both returned `Ok` with a mesh open at every deflection.
#[test]
fn fuzz_inputs_refuse_with_the_source_unchanged() {
    let mut topo = Topology::new();
    let body = pocket(&mut topo, 1.0, [0.0; 3]);
    assert_refused(
        &mut topo,
        body,
        0.25,
        "leaves the outer loop",
        "pocket 0.25",
    );

    let mut topo = Topology::new();
    let body = fused_boxes(&mut topo);
    assert_refused(&mut topo, body, 0.6, "nesting parity", "fused boxes 0.6");
}

/// The pocket's whole crossing range refuses, at three scales and off the
/// origin: from just past half the wall (0.114) up to past the wall itself,
/// where the widened pocket also crosses the outside skin.
#[test]
fn pocket_refuses_wherever_the_cavity_skin_crosses() {
    for s in [1e-3, 1.0, 1e3] {
        for at in [[0.0; 3], [1e3 * s, -2e3 * s, 5e2 * s]] {
            for t in [0.115, 0.12, 0.2, 0.25, 0.3] {
                let mut topo = Topology::new();
                let body = pocket(&mut topo, s, at);
                assert_refused(
                    &mut topo,
                    body,
                    t * s,
                    "leaves the outer loop",
                    &format!("pocket s={s} at={at:?} t={t}"),
                );
            }
        }
    }
}

/// Short of the crossing the pocket still hollows: valid, closed, its volume
/// the closed form, with material and voids where they belong.
#[test]
fn pocket_hollows_exactly_short_of_the_crossing() {
    for s in [1e-3, 1.0, 1e3] {
        for at in [[0.0; 3], [1e3 * s, -2e3 * s, 5e2 * s]] {
            for t in [0.05, 0.1, 0.11] {
                let what = format!("pocket s={s} at={at:?} t={t}");
                let mut topo = Topology::new();
                let body = pocket(&mut topo, s, at);
                let hollow = shell(&mut topo, body, t * s, &[]).expect(&what);
                assert!(validate_solid_relaxed(&topo, hollow).unwrap().is_valid());
                let errors = strict_errors_beyond_disconnection(&topo, hollow);
                assert!(errors.is_empty(), "{what}: {errors:?}");
                assert_closed_mesh(&topo, hollow, &what);

                let expected = pocket_hollow_volume(t) * s.powi(3);
                let m = mass_properties(&topo, hollow).unwrap().mass;
                assert!((m - expected).abs() < 1e-9 * expected, "{what}: mass {m}");
                // `solid_volume` reads the inner skin's vertices, which the
                // miter places from points rounded to a 1e-7 absolute grid,
                // so below unit scale it drifts (4.5e-5 relative at 1e-3,
                // B367); `mass_properties` integrates the exact carriers.
                if s >= 1.0 {
                    let v = solid_volume(&topo, hollow, 1e-3 * s).unwrap();
                    assert!(
                        (v - expected).abs() < 1e-7 * expected,
                        "{what}: {v} vs {expected}"
                    );
                }

                let p = |x: f64, y: f64, z: f64| {
                    Point3::new(x * s + at[0], y * s + at[1], z * s + at[2])
                };
                for (point, class) in [
                    (p(0.0, 0.0, 3.0), PointClassification::Outside), // cavity
                    (p(2.0, 3.0, 1.0), PointClassification::Outside), // cavity
                    (p(-4.0, -1.5, 5.0), PointClassification::Outside), // pocket
                    (p(0.0, 0.0, 10.0), PointClassification::Outside), // far field
                    (p(0.0, 0.0, 0.5 * t), PointClassification::Inside), // floor
                    (p(0.0, 0.0, 6.0 - 0.5 * t), PointClassification::Inside), // top
                    (p(6.0 - 0.5 * t, 0.0, 3.0), PointClassification::Inside), // wall
                    (p(-4.0, -1.5, 2.5 - 0.5 * t), PointClassification::Inside), // pocket floor
                    // In the pocket's own wall skin, on the side of the thin
                    // wall: past the cavity's narrowest gap at every `t`.
                    (pocket_wall_skin(t, &p), PointClassification::Inside),
                ] {
                    assert_eq!(classify(&topo, hollow, point), class, "{what} {point:?}");
                }
            }
        }
    }
}

/// The fused boxes refuse once the 1-wide arm is thinner than twice the
/// thickness, and hollow below it.
#[test]
fn fused_boxes_refuse_past_half_the_arm_and_hollow_below_it() {
    for t in [0.51, 0.6, 0.7] {
        let mut topo = Topology::new();
        let body = fused_boxes(&mut topo);
        assert_refused(
            &mut topo,
            body,
            t,
            "nesting parity",
            &format!("fused t={t}"),
        );
    }
    // At exactly half the arm the arm's inner walls coincide; the shell
    // refuses that too, typed, with the source unchanged.
    let mut topo = Topology::new();
    let body = fused_boxes(&mut topo);
    let before = remus_io::arena_io::serialize_solid(&topo, body).unwrap();
    let err = shell(&mut topo, body, 0.5, &[]).expect_err("fused t=0.5");
    assert!(matches!(err, OperationsError::Unsupported { .. }), "{err}");
    assert_eq!(
        before,
        remus_io::arena_io::serialize_solid(&topo, body).unwrap()
    );

    for t in [0.1, 0.3, 0.49] {
        let what = format!("fused t={t}");
        let mut topo = Topology::new();
        let body = fused_boxes(&mut topo);
        let hollow = shell(&mut topo, body, t, &[]).expect(&what);
        let errors = strict_errors_beyond_disconnection(&topo, hollow);
        assert!(errors.is_empty(), "{what}: {errors:?}");
        assert_closed_mesh(&topo, hollow, &what);
        let v = solid_volume(&topo, hollow, 1e-3).unwrap();
        let m = mass_properties(&topo, hollow).unwrap().mass;
        assert!(v > 0.0 && v < 39.0, "{what}: {v}");
        assert!((v - m).abs() < 1e-6 * v, "{what}: {v} vs {m}");
        // The first box's arm, 2 clear of the turned box: void on its
        // mid-line, metal in its skins.
        for (point, class) in [
            (Point3::new(0.5, 2.0, 0.75), PointClassification::Outside),
            (Point3::new(0.5 * t, 2.0, 0.75), PointClassification::Inside),
            (
                Point3::new(0.5, 2.0, 1.5 - 0.5 * t),
                PointClassification::Inside,
            ),
            (Point3::new(0.5, 2.0, 0.5 * t), PointClassification::Inside),
        ] {
            assert_eq!(classify(&topo, hollow, point), class, "{what} {point:?}");
        }
    }
}

/// The face count of a refused shell is the source's: nothing was added.
#[test]
fn refusal_leaves_the_face_count_alone() {
    let mut topo = Topology::new();
    let body = pocket(&mut topo, 1.0, [0.0; 3]);
    let faces = explorer::solid_faces(&topo, body).unwrap().len();
    let _ = shell(&mut topo, body, 0.25, &[]).unwrap_err();
    assert_eq!(explorer::solid_faces(&topo, body).unwrap().len(), faces);
}
