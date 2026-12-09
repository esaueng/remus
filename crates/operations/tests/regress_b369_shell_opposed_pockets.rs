//! `shell` returned closed hollows whose cavity skin passed through itself
//! between two pockets that face each other (B369).
//!
//! Found 2026-12-06 by the independent review of the B365 PR: a 10 x 10 x 6
//! box with an r1.5 blind pocket from its top (centre (4.75, 5), floor at
//! z = 3.25) and one from its bottom (centre (5.25, 5), roof at z = 2.75),
//! 0.5 of material between them, shelled closed at `t`. Each inner face is
//! the offset of one source face and knows nothing of the others, so from
//! t > 0.25 the widened top pocket's floor (3.25 - t) passes below the
//! widened bottom pocket's roof (2.75 + t): the floor cuts the bottom
//! pocket's wall and the roof the top pocket's wall. Every face and every
//! component stays valid, the edges pair up and the mesh is closed, so the
//! B365 gate accepted it, and the body measured the overlap of the two
//! widened pockets twice (183.371 at 0.4 by `solid_volume` and
//! `mass_properties` alike; the true hollow is 180.537).
//!
//! Fix: the shell's closing gate refuses a cavity skin two of whose faces,
//! sharing no edge, pass through each other (`shell_op/cavity_crossing.rs`),
//! typed, with the source unchanged. Up to and at half the web (0.25, where
//! the floor and roof touch in one plane) the hollow still builds, valid and
//! closed, against its closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stderr,
    missing_docs
)]

use std::f64::consts::PI;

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
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
use remus_topology::solid::SolidId;

/// Where a body is put after it is built at scale `s`.
#[derive(Clone, Copy, Debug)]
enum Place {
    Origin,
    Moved,
    Turned,
}

impl Place {
    fn matrix(self, s: f64) -> Mat4 {
        match self {
            Self::Origin => Mat4::identity(),
            Self::Moved => Mat4::translation(1e3 * s, -2e3 * s, 5e2 * s),
            Self::Turned => {
                Mat4::translation(3e2 * s, 1e2 * s, -4e2 * s)
                    * Mat4::rotation_x(0.7)
                    * Mat4::rotation_z(-1.1)
            }
        }
    }
}

/// The placements run at scale `s`. The turned body at 1e3 is left out: the
/// shell's assembler refuses it at every thickness, legal or not ("cylindrical
/// face boundary is diagonal or degenerate in parameter space"), before the
/// gate this regression covers is reached (#2279).
fn places(s: f64) -> &'static [Place] {
    if s > 1.0 {
        &[Place::Origin, Place::Moved]
    } else {
        &[Place::Origin, Place::Moved, Place::Turned]
    }
}

fn moved(topo: &mut Topology, solid: SolidId, m: Mat4) {
    transform_solid(topo, solid, &m).unwrap();
}

/// The fuzz-review body: the box with its two opposed round pockets.
fn opposed_pockets(topo: &mut Topology, s: f64, place: Place) -> SolidId {
    let stock = make_box(topo, 10.0 * s, 10.0 * s, 6.0 * s).unwrap();
    let top = make_cylinder(topo, 1.5 * s, 3.75 * s).unwrap();
    moved(topo, top, Mat4::translation(4.75 * s, 5.0 * s, 3.25 * s));
    let body = boolean(topo, BooleanOp::Cut, stock, top).unwrap();
    let bottom = make_cylinder(topo, 1.5 * s, 3.75 * s).unwrap();
    moved(topo, bottom, Mat4::translation(5.25 * s, 5.0 * s, -s));
    let body = boolean(topo, BooleanOp::Cut, body, bottom).unwrap();
    moved(topo, body, place.matrix(s));
    body
}

fn source_volume() -> f64 {
    600.0 - 2.0 * PI * 1.5f64.powi(2) * 2.75
}

/// The box hollowed at `t` up to half the web: the cavity is the box shrunk
/// by `t`, less the two pockets widened to `1.5 + t`, each still 2.75 deep.
fn hollow_volume(t: f64) -> f64 {
    let cavity = (10.0 - 2.0 * t).powi(2) * (6.0 - 2.0 * t) - 2.0 * PI * (1.5 + t).powi(2) * 2.75;
    source_volume() - cavity
}

/// A second witness of the class, not a box with round pockets: an r6 h6
/// cylinder with a 3 x 2 rectangular pocket from its top (floor at 3.25) and
/// an r1.5 round pocket from its bottom (roof at 2.75) whose outlines
/// overlap.
fn mixed_pockets(topo: &mut Topology) -> SolidId {
    let stock = make_cylinder(topo, 6.0, 6.0).unwrap();
    let top = make_box(topo, 3.0, 2.0, 3.75).unwrap();
    moved(topo, top, Mat4::translation(-2.5, -1.0, 3.25));
    let body = boolean(topo, BooleanOp::Cut, stock, top).unwrap();
    let bottom = make_cylinder(topo, 1.5, 3.75).unwrap();
    moved(topo, bottom, Mat4::translation(0.5, 0.0, -1.0));
    boolean(topo, BooleanOp::Cut, body, bottom).unwrap()
}

fn mixed_source_volume() -> f64 {
    PI * 36.0 * 6.0 - 6.0 * 2.75 - PI * 1.5f64.powi(2) * 2.75
}

fn mixed_hollow_volume(t: f64) -> f64 {
    let cavity = PI * (6.0 - t).powi(2) * (6.0 - 2.0 * t)
        - (3.0 + 2.0 * t) * (2.0 + 2.0 * t) * 2.75
        - PI * (1.5 + t).powi(2) * 2.75;
    mixed_source_volume() - cavity
}

fn harness_deflection(topo: &Topology, solid: SolidId) -> f64 {
    let bb = solid_bounding_box(topo, solid).unwrap();
    ((bb.max - bb.min).length() * 4e-5).max(1e-7) * 4.0
}

fn assert_closed_mesh(topo: &Topology, solid: SolidId, s: f64, what: &str) {
    for d in [0.1 * s, 0.01 * s, harness_deflection(topo, solid)] {
        let mesh = tessellate_solid(topo, solid, d).unwrap();
        assert_eq!(boundary_edge_count(&mesh), 0, "{what}: open mesh at {d}");
        assert_eq!(non_manifold_edge_count(&mesh), 0, "{what}: at {d}");
    }
}

/// Strict errors other than the disconnected-shell report every closed
/// `shell` result carries (B368).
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

fn classify(topo: &Topology, solid: SolidId, p: Point3) -> PointClassification {
    classify_point(topo, solid, p, &ClassifyOptions::default()).unwrap()
}

/// `shell` refuses typed, names the crossing, and leaves the source alone.
fn assert_refused(topo: &mut Topology, body: SolidId, t: f64, what: &str) {
    let before = remus_io::arena_io::serialize_solid(topo, body).unwrap();
    let err = shell(topo, body, t, &[]).expect_err(what);
    let OperationsError::Unsupported { operation, reason } = &err else {
        panic!("{what}: expected a typed Unsupported refusal, got {err}");
    };
    assert_eq!(*operation, "shell", "{what}");
    assert!(
        reason.contains("cavity skin crosses itself"),
        "{what}: {reason}"
    );
    let after = remus_io::arena_io::serialize_solid(topo, body).unwrap();
    assert_eq!(before, after, "{what}: the refusal changed the source");
}

/// The base bodies are sound: the defect is the shell's.
#[test]
fn base_bodies_are_valid_closed_and_measured() {
    let mut topo = Topology::new();
    let body = opposed_pockets(&mut topo, 1.0, Place::Origin);
    assert!(validate_solid(&topo, body).unwrap().is_valid());
    assert_closed_mesh(&topo, body, 1.0, "box base");
    let v = solid_volume(&topo, body, 1e-3).unwrap();
    assert!((v - source_volume()).abs() < 1e-9 * source_volume(), "{v}");

    let mut topo = Topology::new();
    let body = mixed_pockets(&mut topo);
    assert!(validate_solid(&topo, body).unwrap().is_valid());
    assert_closed_mesh(&topo, body, 1.0, "cylinder base");
    let expected = mixed_source_volume();
    let v = solid_volume(&topo, body, 1e-3).unwrap();
    assert!((v - expected).abs() < 1e-9 * expected, "{v} vs {expected}");
}

/// The reviewed input refuses at 0.4, where it used to return 183.371.
#[test]
fn reviewed_input_refuses_with_the_source_unchanged() {
    let mut topo = Topology::new();
    let body = opposed_pockets(&mut topo, 1.0, Place::Origin);
    assert_refused(&mut topo, body, 0.4, "box t=0.4");
    // The refusal names the same crossing every time: the skin is walked in
    // index order, not hash order.
    let reasons: Vec<String> = (0..8)
        .map(|_| shell(&mut topo, body, 0.4, &[]).unwrap_err().to_string())
        .collect();
    assert!(reasons.iter().all(|r| *r == reasons[0]), "{reasons:#?}");
    // Just past half the web, where the crossing is 0.002 deep.
    let mut topo = Topology::new();
    let body = opposed_pockets(&mut topo, 1.0, Place::Origin);
    assert_refused(&mut topo, body, 0.251, "box t=0.251");
}

/// Past half the web the pockets' skins cross at every scale and placement.
#[test]
fn opposed_pockets_refuse_past_half_the_web() {
    for s in [1e-3, 1.0, 1e3] {
        for &place in places(s) {
            for t in [0.26, 0.3, 0.4] {
                let mut topo = Topology::new();
                let body = opposed_pockets(&mut topo, s, place);
                assert_refused(
                    &mut topo,
                    body,
                    t * s,
                    &format!("box s={s} {place:?} t={t}"),
                );
            }
        }
    }
}

/// Up to and at half the web the box hollows exactly: valid, closed, its
/// closed-form volume, with metal in the web's skins and voids where they
/// belong.
#[test]
fn opposed_pockets_hollow_exactly_up_to_half_the_web() {
    for s in [1e-3, 1.0, 1e3] {
        for &place in places(s) {
            for t in [0.1, 0.2, 0.24, 0.249, 0.25] {
                let what = format!("box s={s} {place:?} t={t}");
                let mut topo = Topology::new();
                let body = opposed_pockets(&mut topo, s, place);
                let hollow = shell(&mut topo, body, t * s, &[]).expect(&what);
                let errors = strict_errors_beyond_disconnection(&topo, hollow);
                assert!(errors.is_empty(), "{what}: {errors:?}");
                assert_closed_mesh(&topo, hollow, s, &what);

                let expected = hollow_volume(t) * s.powi(3);
                let m = mass_properties(&topo, hollow).unwrap().mass;
                // In the turned frame the inner skin keeps the rounding of
                // the 1e-7 grid its vertices are placed from (B367): 1.8e-5
                // relative at 1e-3, 3.2e-8 at 1.
                let bound = match (place, s < 1.0) {
                    (Place::Turned, true) => 1e-4,
                    (Place::Turned, false) => 1e-7,
                    _ => 1e-9,
                };
                assert!((m - expected).abs() < bound * expected, "{what}: mass {m}");
                // `solid_volume` drifts below unit scale (B367).
                if s >= 1.0 {
                    let v = solid_volume(&topo, hollow, 1e-3 * s).unwrap();
                    assert!(
                        (v - expected).abs() < 1e-7 * expected,
                        "{what}: {v} vs {expected}"
                    );
                }

                let m4 = place.matrix(s);
                let p = |x: f64, y: f64, z: f64| m4.mul_point(Point3::new(x * s, y * s, z * s));
                let mut probes = vec![
                    (p(2.0, 2.0, 1.5), PointClassification::Outside), // cavity
                    (p(4.75, 5.0, 5.0), PointClassification::Outside), // top pocket
                    (p(5.25, 5.0, 1.0), PointClassification::Outside), // bottom pocket
                    (p(5.0, 5.0, 20.0), PointClassification::Outside), // far field
                    (p(0.5 * t, 5.0, 3.0), PointClassification::Inside), // side wall
                    (p(2.0, 2.0, 6.0 - 0.5 * t), PointClassification::Inside), // top
                    // The top pocket's wall skin, away from the other pocket.
                    (
                        p(4.75 - 1.5 - 0.5 * t, 5.0, 4.5),
                        PointClassification::Inside,
                    ),
                ];
                // The web between the pockets keeps a skin under the floor
                // and over the roof; short of half the web its middle is
                // hollowed with the rest of the body.
                probes.push((p(5.0, 5.0, 3.25 - 0.5 * t), PointClassification::Inside));
                probes.push((p(5.0, 5.0, 2.75 + 0.5 * t), PointClassification::Inside));
                if t < 0.24 {
                    probes.push((p(5.0, 5.0, 3.0), PointClassification::Outside));
                }
                for (point, class) in probes {
                    assert_eq!(classify(&topo, hollow, point), class, "{what} {point:?}");
                }
            }
        }
    }
}

/// A rectangular pocket over a round one in a cylinder: the same class,
/// refused past half its web and hollowed exactly below it.
#[test]
fn mixed_pockets_refuse_past_half_the_web_and_hollow_below_it() {
    for t in [0.26, 0.4] {
        let mut topo = Topology::new();
        let body = mixed_pockets(&mut topo);
        assert_refused(&mut topo, body, t, &format!("cylinder t={t}"));
    }
    for t in [0.1, 0.2, 0.25] {
        let what = format!("cylinder t={t}");
        let mut topo = Topology::new();
        let body = mixed_pockets(&mut topo);
        let hollow = shell(&mut topo, body, t, &[]).expect(&what);
        let errors = strict_errors_beyond_disconnection(&topo, hollow);
        assert!(errors.is_empty(), "{what}: {errors:?}");
        assert_closed_mesh(&topo, hollow, 1.0, &what);
        let expected = mixed_hollow_volume(t);
        let m = mass_properties(&topo, hollow).unwrap().mass;
        assert!((m - expected).abs() < 1e-9 * expected, "{what}: mass {m}");
        let v = solid_volume(&topo, hollow, 1e-3).unwrap();
        assert!((v - expected).abs() < 1e-7 * expected, "{what}: {v}");
    }
}
