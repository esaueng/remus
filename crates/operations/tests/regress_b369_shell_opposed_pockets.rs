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
//! typed, with the source unchanged, deciding each pair from its carriers
//! and exact boundaries. The first fix compared chordal meshes, and its
//! review found crossings shallower than the chord error passing (two
//! pockets side by side across a 0.2 web, their walls crossing radially by
//! 1e-5 to 1e-4, depending on where the cylinder seam fell) and a contact
//! margin that did not shrink with the body (every t in (0.25, 0.2508] s
//! built at scale 1e-3). Both witnesses are pinned here at every scale.
//!
//! The contact margin is 1e-8 of the cavity skin's box diagonal (about
//! 1.45e-7 s on the opposed pockets, 1.5e-7 s side by side), widened only to
//! twice the faces' own placement error where that is larger: in the turned
//! frame at 1e-3, where the miter grid (B367) scatters the rims of each
//! pocket wall by about 2e-8 absolute, no crossing shallower than that is
//! told from a contact.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stderr,
    missing_docs
)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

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

const SCALES: [f64; 3] = [1e-3, 1.0, 1e3];

/// Where a body is put after it is built at scale `s`.
#[derive(Clone, Copy, Debug, PartialEq)]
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

/// The placements the opposed pockets run at, scale `s`. The turned body at
/// 1e3 is left out: the shell's assembler refuses it at every thickness,
/// legal or not ("cylindrical face boundary is diagonal or degenerate in
/// parameter space"), before the gate this regression covers (#2279).
fn places(s: f64) -> &'static [Place] {
    if s > 1.0 {
        &[Place::Origin, Place::Moved]
    } else {
        &[Place::Origin, Place::Moved, Place::Turned]
    }
}

/// Whether the shell assembles the turned side-by-side body at scale `s`
/// and angle `ang` at all (#2279 refuses the rest at every thickness).
fn turned_side_by_side_assembles(s: f64, ang: f64) -> bool {
    let near = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs();
    let diagonal = near(ang, FRAC_PI_4);
    (near(s, 1.0) && diagonal) || (near(s, 1e-3) && !diagonal)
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

/// The review's second witness: the box with an r1.5 pocket from its top
/// (floor at z = 2) and one from its bottom (roof at z = 4), axes 3.2 apart
/// along the direction at angle `ang` about the box's centre, so a 0.2 web
/// stands between their walls. Shelled at `(0.2 + overlap) / 2`, the widened
/// walls cross radially by `overlap` over a height of about 2.2.
fn side_by_side(topo: &mut Topology, s: f64, ang: f64, place: Place) -> SolidId {
    let (dx, dy) = (1.6 * ang.cos(), 1.6 * ang.sin());
    let stock = make_box(topo, 10.0 * s, 10.0 * s, 6.0 * s).unwrap();
    let top = make_cylinder(topo, 1.5 * s, 5.0 * s).unwrap();
    moved(
        topo,
        top,
        Mat4::translation((5.0 - dx) * s, (5.0 - dy) * s, 2.0 * s),
    );
    let body = boolean(topo, BooleanOp::Cut, stock, top).unwrap();
    let bottom = make_cylinder(topo, 1.5 * s, 5.0 * s).unwrap();
    moved(
        topo,
        bottom,
        Mat4::translation((5.0 + dx) * s, (5.0 + dy) * s, -s),
    );
    let body = boolean(topo, BooleanOp::Cut, body, bottom).unwrap();
    moved(topo, body, place.matrix(s));
    body
}

fn side_source_volume() -> f64 {
    600.0 - 2.0 * PI * 1.5f64.powi(2) * 4.0
}

/// The side-by-side box hollowed at `t` while the widened walls do not
/// overlap (t <= 0.1): the box shrunk by `t` less both pockets widened to
/// `1.5 + t`, each 4 deep.
fn side_hollow_volume(t: f64) -> f64 {
    let cavity = (10.0 - 2.0 * t).powi(2) * (6.0 - 2.0 * t) - 2.0 * PI * (1.5 + t).powi(2) * 4.0;
    side_source_volume() - cavity
}

/// The thickness at which the side-by-side walls overlap by `overlap`.
fn side_thickness(overlap: f64) -> f64 {
    f64::midpoint(0.2, overlap)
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

/// `shell` refuses typed with `phrase` in its reason and leaves the source
/// alone.
fn assert_refused_as(topo: &mut Topology, body: SolidId, t: f64, phrase: &str, what: &str) {
    let before = remus_io::arena_io::serialize_solid(topo, body).unwrap();
    let err = shell(topo, body, t, &[]).expect_err(what);
    let OperationsError::Unsupported { operation, reason } = &err else {
        panic!("{what}: expected a typed Unsupported refusal, got {err}");
    };
    assert_eq!(*operation, "shell", "{what}");
    assert!(reason.contains(phrase), "{what}: {reason}");
    let after = remus_io::arena_io::serialize_solid(topo, body).unwrap();
    assert_eq!(before, after, "{what}: the refusal changed the source");
}

/// `shell` refuses typed, names the crossing, and leaves the source alone.
fn assert_refused(topo: &mut Topology, body: SolidId, t: f64, what: &str) {
    assert_refused_as(topo, body, t, "cavity skin crosses itself", what);
}

/// The hollow is strictly valid beyond B368, closed, and of the expected
/// mass to `bound` (relative).
fn assert_hollow(
    topo: &mut Topology,
    body: SolidId,
    t: f64,
    s: f64,
    expected: f64,
    bound: f64,
    what: &str,
) -> SolidId {
    let hollow = shell(topo, body, t, &[]).expect(what);
    let errors = strict_errors_beyond_disconnection(topo, hollow);
    assert!(errors.is_empty(), "{what}: {errors:?}");
    assert_closed_mesh(topo, hollow, s, what);
    let m = mass_properties(topo, hollow).unwrap().mass;
    assert!(
        (m - expected).abs() < bound * expected,
        "{what}: mass {m} vs {expected}"
    );
    hollow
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

    for ang in [0.0, 0.3, FRAC_PI_4] {
        let mut topo = Topology::new();
        let body = side_by_side(&mut topo, 1.0, ang, Place::Origin);
        assert!(validate_solid(&topo, body).unwrap().is_valid());
        assert_closed_mesh(&topo, body, 1.0, "side-by-side base");
        let v = solid_volume(&topo, body, 1e-3).unwrap();
        let expected = side_source_volume();
        assert!((v - expected).abs() < 1e-9 * expected, "{ang}: {v}");
    }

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

/// Past half the web the pockets' skins cross at every scale and placement,
/// down to a crossing of 2e-7 s (1.4 times the margin): the floor sits
/// 2 (t - 0.25) s inside the other pocket's wall.
#[test]
fn opposed_pockets_refuse_past_half_the_web() {
    for s in SCALES {
        for &place in places(s) {
            let ts: &[f64] = match (place, s < 1.0) {
                // B367 scatters this frame's rims by about 2e-8 absolute, so
                // its margin is twice that: crossings from 1e-6 s refuse.
                (Place::Turned, true) => &[0.2505, 0.251, 0.26, 0.4],
                // The turned skin's box is wider than the axis-aligned one.
                (Place::Turned, false) => &[0.250_000_5, 0.250_002, 0.2505, 0.251, 0.26, 0.4],
                _ => &[
                    0.250_000_1,
                    0.250_000_5,
                    0.250_002,
                    0.2505,
                    0.251,
                    0.26,
                    0.4,
                ],
            };
            for &t in ts {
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
    for s in SCALES {
        for &place in places(s) {
            for t in [0.1, 0.2, 0.24, 0.249, 0.25] {
                let what = format!("box s={s} {place:?} t={t}");
                let mut topo = Topology::new();
                let body = opposed_pockets(&mut topo, s, place);
                // In the turned frame the inner skin keeps the rounding of
                // the 1e-7 grid its vertices are placed from (B367): 1.8e-5
                // relative at 1e-3, 3.2e-8 at 1.
                let bound = match (place, s < 1.0) {
                    (Place::Turned, true) => 1e-4,
                    (Place::Turned, false) => 1e-7,
                    _ => 1e-9,
                };
                let expected = hollow_volume(t) * s.powi(3);
                let hollow = assert_hollow(&mut topo, body, t * s, s, expected, bound, &what);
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

/// The review's side-by-side witness: walls crossing radially by 3e-7 (twice
/// the margin) to 1e-2 refuse whatever the angle, so wherever the cylinder
/// seams fall, at every scale, in place and moved; turned where the shell
/// assembles the body at all.
#[test]
fn side_by_side_pockets_refuse_any_overlap_past_the_margin() {
    const OVERLAPS: [f64; 7] = [3e-7, 1e-6, 1e-5, 1e-4, 5e-4, 2e-3, 1e-2];
    for s in SCALES {
        for ang in [0.0, 0.3, FRAC_PI_4] {
            for place in [Place::Origin, Place::Moved, Place::Turned] {
                let overlaps: &[f64] = match place {
                    Place::Turned if !turned_side_by_side_assembles(s, ang) => &[],
                    // B367's rim scatter: overlaps from 5e-4 s refuse.
                    Place::Turned if s < 1.0 => &OVERLAPS[4..],
                    // The turned skin's box is wider (margin about 3.2e-7 s).
                    Place::Turned => &OVERLAPS[1..],
                    _ => &OVERLAPS,
                };
                for &overlap in overlaps {
                    let mut topo = Topology::new();
                    let body = side_by_side(&mut topo, s, ang, place);
                    assert_refused(
                        &mut topo,
                        body,
                        side_thickness(overlap) * s,
                        &format!("side by side s={s} ang={ang} {place:?} overlap={overlap}"),
                    );
                }
            }
        }
    }
}

/// Short of the walls meeting, and exactly at it, the side-by-side box
/// hollows to its closed form.
#[test]
fn side_by_side_pockets_hollow_exactly_up_to_contact() {
    for s in SCALES {
        for ang in [0.0, 0.3, FRAC_PI_4] {
            for place in [Place::Origin, Place::Moved, Place::Turned] {
                if place == Place::Turned && !turned_side_by_side_assembles(s, ang) {
                    continue;
                }
                let bound = match (place, s < 1.0) {
                    (Place::Turned, true) => 1e-4,
                    (Place::Turned, false) => 1e-7,
                    _ => 1e-9,
                };
                for overlap in [-0.05, -0.01, 0.0] {
                    let what = format!("side by side s={s} ang={ang} {place:?} overlap={overlap}");
                    let t = side_thickness(overlap);
                    let mut topo = Topology::new();
                    let body = side_by_side(&mut topo, s, ang, place);
                    let expected = side_hollow_volume(t) * s.powi(3);
                    assert_hollow(&mut topo, body, t * s, s, expected, bound, &what);
                }
            }
        }
    }
}

/// The margin itself, the same fraction of the body at every scale: a
/// crossing of about 0.7 of it (1e-7 s on bodies whose skin diagonal is
/// about 15 s) is a contact and builds; 1.4 times it refuses (the opposed
/// pockets at t = 0.250_000_1, above) and so does twice it (side by side at
/// 3e-7, above).
#[test]
fn a_crossing_within_the_contact_margin_builds_at_every_scale() {
    for s in SCALES {
        for place in [Place::Origin, Place::Moved] {
            let what = format!("box s={s} {place:?} t=0.25000005");
            let t = 0.250_000_05;
            let mut topo = Topology::new();
            let body = opposed_pockets(&mut topo, s, place);
            // The floor and roof overlap by 1e-7 over the lens of the two
            // widened pockets (about 7.9), counted twice.
            assert_hollow(
                &mut topo,
                body,
                t * s,
                s,
                hollow_volume(t) * s.powi(3),
                1e-8,
                &what,
            );

            let overlap = 1e-7;
            let what = format!("side by side s={s} {place:?} overlap={overlap}");
            let t = side_thickness(overlap);
            let mut topo = Topology::new();
            let body = side_by_side(&mut topo, s, 0.3, place);
            assert_hollow(
                &mut topo,
                body,
                t * s,
                s,
                side_hollow_volume(t) * s.powi(3),
                1e-8,
                &what,
            );
        }
    }
}

/// A rectangular pocket over a round one in a cylinder: the same class,
/// refused past half its web and hollowed exactly below it.
#[test]
fn mixed_pockets_refuse_past_half_the_web_and_hollow_below_it() {
    for t in [0.250_000_5, 0.26, 0.4] {
        let mut topo = Topology::new();
        let body = mixed_pockets(&mut topo);
        assert_refused(&mut topo, body, t, &format!("cylinder t={t}"));
    }
    for t in [0.1, 0.2, 0.25] {
        let what = format!("cylinder t={t}");
        let mut topo = Topology::new();
        let body = mixed_pockets(&mut topo);
        let expected = mixed_hollow_volume(t);
        let hollow = assert_hollow(&mut topo, body, t, 1.0, expected, 1e-9, &what);
        let v = solid_volume(&topo, hollow, 1e-3).unwrap();
        assert!((v - expected).abs() < 1e-7 * expected, "{what}: {v}");
    }
}

/// A D-shaped pocket (half round, half square) over a round one, 0.5 of
/// material between them: the D's half-round wall is a partial cylinder,
/// bounded by two axial side lines, which the check decides exactly like a
/// whole band. Past half the web the skins cross and the shell refuses;
/// at exactly half the web the floor and roof only touch, and the hollow
/// builds.
#[test]
fn a_partial_cylinder_is_decided_exactly() {
    let d_pocket = |topo: &mut Topology| {
        let stock = make_box(topo, 10.0, 10.0, 6.0).unwrap();
        let round = make_cylinder(topo, 1.5, 3.75).unwrap();
        moved(topo, round, Mat4::translation(4.75, 5.0, 3.25));
        let square = make_box(topo, 1.5, 3.0, 3.75).unwrap();
        moved(topo, square, Mat4::translation(4.75, 3.5, 3.25));
        let tool = boolean(topo, BooleanOp::Fuse, round, square).unwrap();
        let body = boolean(topo, BooleanOp::Cut, stock, tool).unwrap();
        let bottom = make_cylinder(topo, 1.5, 3.75).unwrap();
        moved(topo, bottom, Mat4::translation(5.25, 5.0, -1.0));
        boolean(topo, BooleanOp::Cut, body, bottom).unwrap()
    };
    for t in [0.250_000_5, 0.26, 0.4] {
        let mut topo = Topology::new();
        let body = d_pocket(&mut topo);
        assert_refused(&mut topo, body, t, &format!("D pocket t={t}"));
    }
    for t in [0.1, 0.2, 0.25] {
        let what = format!("D pocket t={t}");
        let mut topo = Topology::new();
        let body = d_pocket(&mut topo);
        let hollow = shell(&mut topo, body, t, &[]).expect(&what);
        let errors = strict_errors_beyond_disconnection(&topo, hollow);
        assert!(errors.is_empty(), "{what}: {errors:?}");
        assert_closed_mesh(&topo, hollow, 1.0, &what);
    }
}

/// A blind bore from the side (r1 along x at y = 5.2, z = 3, ending at
/// x = 7) beside a round pocket from the bottom (r1 at (5, 3), roof at
/// z = 5), 0.2 of material between the two walls where they pass closest:
/// two cylinders on skew axes are outside the pairs the check decides
/// exactly, so once the two walls' skins come within reach of each other
/// (from half the web, contact included) the shell refuses typed rather
/// than passing them on an approximation; short of that it hollows as
/// before.
#[test]
fn a_pair_the_check_cannot_decide_refuses_conservatively() {
    let crossed = |topo: &mut Topology| {
        let stock = make_box(topo, 10.0, 10.0, 6.0).unwrap();
        let bore = make_cylinder(topo, 1.0, 8.0).unwrap();
        moved(
            topo,
            bore,
            Mat4::translation(-1.0, 5.2, 3.0) * Mat4::rotation_y(FRAC_PI_2),
        );
        let body = boolean(topo, BooleanOp::Cut, stock, bore).unwrap();
        let pocket = make_cylinder(topo, 1.0, 6.0).unwrap();
        moved(topo, pocket, Mat4::translation(5.0, 3.0, -1.0));
        boolean(topo, BooleanOp::Cut, body, pocket).unwrap()
    };
    for t in [0.15, 0.3] {
        let mut topo = Topology::new();
        let body = crossed(&mut topo);
        assert_refused_as(
            &mut topo,
            body,
            t,
            "could not be checked for crossing itself",
            &format!("skew bores t={t}"),
        );
    }
    for t in [0.02, 0.05] {
        let what = format!("skew bores t={t}");
        let mut topo = Topology::new();
        let body = crossed(&mut topo);
        let hollow = shell(&mut topo, body, t, &[]).expect(&what);
        let errors = strict_errors_beyond_disconnection(&topo, hollow);
        assert!(errors.is_empty(), "{what}: {errors:?}");
        assert_closed_mesh(&topo, hollow, 1.0, &what);
    }
}
