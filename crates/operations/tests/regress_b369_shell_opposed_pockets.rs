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
//! The second fix refused every pair it could not decide exactly, and its
//! review found legal hollows that `main` builds refused that way, some only
//! when the body was turned about z (a drafted enclosure with a bore, a
//! chamfered edge over a pocket, two bores on skew axes). Only a proven
//! crossing is refused now, and every verdict is the same however the body
//! is placed; those witnesses build here at `main`'s volume, turned or not.
//!
//! The contact margin is 1e-8 of the cavity skin's extent (twice the
//! farthest skin vertex from their centroid: about 1.45e-7 s on the opposed
//! pockets, 1.5e-7 s side by side), widened only to twice the faces' own
//! placement error where that is larger, which is rounding. The third review
//! found legal contacts refused at 1e-3 in some turns about z: the shell
//! placed its inner skin from outer points rounded to an absolute 1e-7 grid
//! (B367), which moved inner planes and their boundaries 2e-8 to 4e-8 into
//! cylinders they only touch. B367 is fixed alongside (see
//! `regress_b367_shell_inner_points_unrounded`), so every body here runs
//! in place, translated and turned with the same refusal edges and volume
//! bounds, and the review's two contact bodies build through sweeps of
//! turns at every scale.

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
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::blend_ops::fillet_v2;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::chamfer::chamfer;
use remus_operations::draft::draft;
use remus_operations::measure::{mass_properties, solid_bounding_box, solid_volume};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::shell_op::shell;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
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

/// Every placement a body runs at.
const PLACES: [Place; 3] = [Place::Origin, Place::Moved, Place::Turned];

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
fn assert_refused_as(
    topo: &mut Topology,
    body: SolidId,
    t: f64,
    open: &[FaceId],
    phrase: &str,
    what: &str,
) {
    let before = remus_io::arena_io::serialize_solid(topo, body).unwrap();
    let err = shell(topo, body, t, open).expect_err(what);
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
    assert_refused_as(topo, body, t, &[], "cavity skin crosses itself", what);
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
        for place in PLACES {
            for t in [
                0.250_000_1,
                0.250_000_5,
                0.250_002,
                0.2505,
                0.251,
                0.26,
                0.4,
            ] {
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
        for place in PLACES {
            for t in [0.1, 0.2, 0.24, 0.249, 0.25] {
                let what = format!("box s={s} {place:?} t={t}");
                let mut topo = Topology::new();
                let body = opposed_pockets(&mut topo, s, place);
                let expected = hollow_volume(t) * s.powi(3);
                let hollow = assert_hollow(&mut topo, body, t * s, s, expected, 1e-9, &what);
                let v = solid_volume(&topo, hollow, 1e-3 * s).unwrap();
                assert!(
                    (v - expected).abs() < 1e-9 * expected,
                    "{what}: {v} vs {expected}"
                );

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
    const OVERLAPS: [f64; 8] = [3e-7, 1e-6, 1e-5, 1e-4, 2e-4, 5e-4, 2e-3, 1e-2];
    for s in SCALES {
        for ang in [0.0, 0.3, FRAC_PI_4] {
            for place in PLACES {
                for overlap in OVERLAPS {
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
            for place in PLACES {
                for overlap in [-0.05, -0.01, 0.0] {
                    let what = format!("side by side s={s} ang={ang} {place:?} overlap={overlap}");
                    let t = side_thickness(overlap);
                    let mut topo = Topology::new();
                    let body = side_by_side(&mut topo, s, ang, place);
                    let expected = side_hollow_volume(t) * s.powi(3);
                    assert_hollow(&mut topo, body, t * s, s, expected, 1e-9, &what);
                }
            }
        }
    }
}

/// The margin itself, the same fraction of the body at every scale: a
/// crossing of about 0.7 of it (1e-7 s on bodies whose skin extent is
/// about 15 s) is a contact and builds; 1.4 times it refuses (the opposed
/// pockets at t = 0.250_000_1, above) and so does twice it (side by side at
/// 3e-7, above).
#[test]
fn a_crossing_within_the_contact_margin_builds_at_every_scale() {
    for s in SCALES {
        for place in PLACES {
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
/// z = 5): their walls, on skew axes, come within 0.2 where they pass
/// closest.
fn crossed_bores(topo: &mut Topology) -> SolidId {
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
}

/// Two bores on skew axes cross once their widened walls meet (half the
/// 0.2 between them): no closed form is used for that pair, but a crossing
/// is proven at points of the curve the two cylinders share and refused.
/// Short of it, and at the contact, the box hollows.
#[test]
fn bores_on_skew_axes_refuse_once_their_walls_cross() {
    for t in [0.15, 0.3] {
        let mut topo = Topology::new();
        let body = crossed_bores(&mut topo);
        assert_refused(&mut topo, body, t, &format!("skew bores t={t}"));
    }
    for t in [0.02, 0.05, 0.1] {
        let what = format!("skew bores t={t}");
        let mut topo = Topology::new();
        let body = crossed_bores(&mut topo);
        let hollow = shell(&mut topo, body, t, &[]).expect(&what);
        let errors = strict_errors_beyond_disconnection(&topo, hollow);
        assert!(errors.is_empty(), "{what}: {errors:?}");
        assert_closed_mesh(&topo, hollow, 1.0, &what);
    }
}

/// The planar face with outward normal `n` through `p`.
fn plane_face(topo: &Topology, solid: SolidId, n: Vec3, p: Point3) -> FaceId {
    let hits: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| {
            let face = topo.face(f).unwrap();
            let FaceSurface::Plane { normal, d } = face.surface() else {
                return false;
            };
            let outward = if face.is_reversed() {
                -*normal
            } else {
                *normal
            };
            (outward - n).length() < 1e-9
                && (normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - d).abs() < 1e-9
        })
        .collect();
    assert_eq!(
        hits.len(),
        1,
        "one plane face with normal {n:?} through {p:?}"
    );
    hits[0]
}

/// The review's drafted enclosure: a 40 x 40 x 20 box, its sides drafted
/// 2 degrees, with an r3 bore from the bottom to z = 8 centred (34, 20),
/// then placed by `m`. Its drafted walls lean over the bore's wall,
/// obliquely, about 0.7 clear of it at thickness 1.
fn drafted_enclosure(topo: &mut Topology, m: Mat4) -> SolidId {
    let body = make_box(topo, 40.0, 40.0, 20.0).unwrap();
    let sides = [
        (Vec3::new(1.0, 0.0, 0.0), Point3::new(40.0, 20.0, 10.0)),
        (Vec3::new(-1.0, 0.0, 0.0), Point3::new(0.0, 20.0, 10.0)),
        (Vec3::new(0.0, 1.0, 0.0), Point3::new(20.0, 40.0, 10.0)),
        (Vec3::new(0.0, -1.0, 0.0), Point3::new(20.0, 0.0, 10.0)),
    ]
    .map(|(n, p)| plane_face(topo, body, n, p));
    let body = draft(
        topo,
        body,
        &sides,
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(0.0, 0.0, 0.0),
        2f64.to_radians(),
    )
    .unwrap();
    let bore = make_cylinder(topo, 3.0, 9.0).unwrap();
    moved(topo, bore, Mat4::translation(34.0, 20.0, -1.0));
    let body = boolean(topo, BooleanOp::Cut, body, bore).unwrap();
    moved(topo, body, m);
    body
}

/// The review's chamfered box: 10 x 10 x 6, its top edge at x = 10
/// chamfered 1 x 1, with an r1 pocket from the bottom to z = 5 at (8, 5),
/// then placed by `m`. The chamfer's skin leans over the pocket's rim; the
/// two skins cross from t = 1 / (2 + sqrt 2), about 0.293.
fn chamfered_pocket(topo: &mut Topology, m: Mat4) -> SolidId {
    let body = make_box(topo, 10.0, 10.0, 6.0).unwrap();
    let edge = solid_edges(topo, body)
        .unwrap()
        .into_iter()
        .find(|&e| {
            let edge = topo.edge(e).unwrap();
            [edge.start(), edge.end()].iter().all(|&v| {
                let p = topo.vertex(v).unwrap().point();
                (p.x() - 10.0).abs() < 1e-9 && (p.z() - 6.0).abs() < 1e-9
            })
        })
        .unwrap();
    let body = chamfer(topo, body, &[edge], 1.0).unwrap();
    let pocket = make_cylinder(topo, 1.0, 6.0).unwrap();
    moved(topo, pocket, Mat4::translation(8.0, 5.0, -1.0));
    let body = boolean(topo, BooleanOp::Cut, body, pocket).unwrap();
    moved(topo, body, m);
    body
}

/// The review's skew bores: a 10 x 10 x 6 box with an r1 pocket from the
/// bottom to z = 4 at (5, 5) and an r1 blind bore along x at y = 7.5,
/// z = 3 from the side to x = 4, then placed by `m`. The bore's end rim
/// passes the pocket's wall about 0.2 clear at t = 0.25; the skins cross
/// from about t = 0.35.
fn skew_bores(topo: &mut Topology, m: Mat4) -> SolidId {
    let body = make_box(topo, 10.0, 10.0, 6.0).unwrap();
    let pocket = make_cylinder(topo, 1.0, 5.0).unwrap();
    moved(topo, pocket, Mat4::translation(5.0, 5.0, -1.0));
    let body = boolean(topo, BooleanOp::Cut, body, pocket).unwrap();
    let bore = make_cylinder(topo, 1.0, 5.0).unwrap();
    moved(
        topo,
        bore,
        Mat4::translation(-1.0, 7.5, 3.0) * Mat4::rotation_y(FRAC_PI_2),
    );
    let body = boolean(topo, BooleanOp::Cut, body, bore).unwrap();
    moved(topo, body, m);
    body
}

/// Rigid placements about skew axes, off the origin.
fn skew_turns() -> [(&'static str, Mat4); 2] {
    [
        (
            "turned about a skew axis",
            Mat4::translation(3.0, -2.0, 1.0)
                * Mat4::rotation_x(0.4)
                * Mat4::rotation_y(0.7)
                * Mat4::rotation_z(0.3),
        ),
        (
            "turned about another skew axis",
            Mat4::translation(-1.0, 4.0, 2.0)
                * Mat4::rotation_x(0.2)
                * Mat4::rotation_y(0.1)
                * Mat4::rotation_z(0.5),
        ),
    ]
}

/// The turns about z the review's witnesses run at; the first is none.
const TURNS: [f64; 4] = [0.0, 0.1, 0.5, 1.0];

/// One of the review's witness bodies, by name, placed by `m`.
fn witness(topo: &mut Topology, name: &str, m: Mat4) -> SolidId {
    match name {
        "drafted enclosure" => drafted_enclosure(topo, m),
        "chamfered pocket" => chamfered_pocket(topo, m),
        "skew bores" => skew_bores(topo, m),
        _ => panic!("no witness {name}"),
    }
}

/// The face to leave open: the top, at height `z` before the turn about z.
fn open_top(topo: &Topology, body: SolidId, top: Option<f64>) -> Vec<FaceId> {
    top.map(|z| {
        plane_face(
            topo,
            body,
            Vec3::new(0.0, 0.0, 1.0),
            Point3::new(0.0, 0.0, z),
        )
    })
    .into_iter()
    .collect()
}

/// The review's witnesses that `main` hollows validly, each as (body,
/// thickness, top left open at that height, `main`'s volume unturned by
/// `solid_volume` at 1e-3). `main` is this check switched off.
const LEGAL: [(&str, f64, Option<f64>, f64); 7] = [
    ("drafted enclosure", 1.0, Some(20.0), 4_800.252_309_81),
    ("chamfered pocket", 0.05, None, 23.015_348_26),
    ("chamfered pocket", 0.05, Some(6.0), 18.607_725_05),
    ("chamfered pocket", 0.2, None, 89.556_677_73),
    ("chamfered pocket", 0.2, Some(6.0), 73.011_735_74),
    ("skew bores", 0.25, None, 117.762_166_72),
    ("skew bores", 0.3, None, 140.197_591_22),
];

/// The second fix refused these legal hollows, which `main` builds, as
/// pairs outside its exact cases, and whether it did depended on how the
/// body was turned about z. Each now builds, turned or not and about two
/// skew axes, strictly valid beyond B368: unturned at `main`'s volume up to
/// B367's rounding there (under 1e-7 relative), and turned at the unturned
/// volume to 1e-9.
#[test]
fn legal_hollows_build_at_mains_volume_however_placed() {
    for (name, t, top, main) in LEGAL {
        let mut unturned = None;
        for (place, m) in placements(top.is_none()) {
            let what = format!("{name} t={t} open={} {place}", top.is_some());
            let mut topo = Topology::new();
            let body = witness(&mut topo, name, m);
            let open = open_top(&topo, body, top);
            let Outcome::Hollow(v) = outcome(&mut topo, body, t, &open, &what) else {
                panic!("{what}: a legal hollow refused as crossing");
            };
            let base = *unturned.get_or_insert(v);
            assert!(
                (base - main).abs() < 1e-7 * main,
                "{what}: unturned {base} vs main's {main}"
            );
            assert!(
                (v - base).abs() < 1e-9 * base,
                "{what}: volume {v} vs unturned {base}"
            );
        }
    }
}

/// Past the clearance the review measured, the chamfer's skin and the
/// pocket's, and the skew bores' skins, do cross (`main` builds both and
/// counts the overlap twice). The crossing is proven and refused, with the
/// source unchanged, however the body is placed.
#[test]
fn crossings_proven_outside_the_exact_cases_refuse_however_placed() {
    for (name, t, top) in [
        ("chamfered pocket", 0.3, None),
        ("chamfered pocket", 0.3, Some(6.0)),
        ("skew bores", 0.4, None),
    ] {
        for (place, m) in placements(top.is_none()) {
            let what = format!("{name} t={t} open={} {place}", top.is_some());
            let mut topo = Topology::new();
            let body = witness(&mut topo, name, m);
            let open = open_top(&topo, body, top);
            if let Outcome::Hollow(v) = outcome(&mut topo, body, t, &open, &what) {
                panic!("{what}: a crossing skin built, volume {v}");
            }
        }
    }
}

/// The placements the review's witnesses run at: turned about z by each of
/// [`TURNS`] (the first, none), and, for a closed hollow (no top to find),
/// about two skew axes.
fn placements(closed: bool) -> Vec<(String, Mat4)> {
    let mut all: Vec<(String, Mat4)> = TURNS
        .iter()
        .map(|&a| (format!("turned {a} about z"), Mat4::rotation_z(a)))
        .collect();
    if closed {
        all.extend(skew_turns().map(|(name, m)| (name.to_owned(), m)));
    }
    all
}

/// Whether `shell` builds (and to what volume) or refuses a crossing.
#[derive(Debug)]
enum Outcome {
    Hollow(f64),
    Crosses,
}

fn outcome(topo: &mut Topology, body: SolidId, t: f64, open: &[FaceId], what: &str) -> Outcome {
    outcome_at(topo, body, t, 1.0, open, what)
}

/// [`outcome`] for a body at scale `s`, its volume measured at `1e-3 s`.
fn outcome_at(
    topo: &mut Topology,
    body: SolidId,
    t: f64,
    s: f64,
    open: &[FaceId],
    what: &str,
) -> Outcome {
    let before = remus_io::arena_io::serialize_solid(topo, body).unwrap();
    let result = shell(topo, body, t, open);
    if result.is_err() {
        let after = remus_io::arena_io::serialize_solid(topo, body).unwrap();
        assert_eq!(before, after, "{what}: the refusal changed the source");
    }
    match result {
        Ok(hollow) => {
            let errors = strict_errors_beyond_disconnection(topo, hollow);
            assert!(errors.is_empty(), "{what}: {errors:?}");
            Outcome::Hollow(solid_volume(topo, hollow, 1e-3 * s).unwrap())
        }
        Err(OperationsError::Unsupported { reason, .. })
            if reason.contains("cavity skin crosses itself") =>
        {
            Outcome::Crosses
        }
        Err(e) => panic!("{what}: {e}"),
    }
}

/// Every body here, on each side of its crossing, gets the same verdict
/// placed as built, turned about z through several angles, and turned about
/// two skew axes off the origin; a hollow keeps its volume to 1e-9.
#[test]
fn verdicts_do_not_depend_on_placement() {
    type Build = fn(&mut Topology) -> SolidId;
    let cases: [(&str, Build, f64); 12] = [
        ("opposed", |t| opposed_pockets(t, 1.0, Place::Origin), 0.2),
        ("opposed", |t| opposed_pockets(t, 1.0, Place::Origin), 0.3),
        (
            "side by side",
            |t| side_by_side(t, 1.0, 0.3, Place::Origin),
            side_thickness(-0.05),
        ),
        (
            "side by side",
            |t| side_by_side(t, 1.0, 0.3, Place::Origin),
            side_thickness(1e-2),
        ),
        ("crossed bores", crossed_bores, 0.05),
        ("crossed bores", crossed_bores, 0.3),
        (
            "chamfered pocket",
            |t| chamfered_pocket(t, Mat4::identity()),
            0.2,
        ),
        (
            "chamfered pocket",
            |t| chamfered_pocket(t, Mat4::identity()),
            0.3,
        ),
        ("skew bores", |t| skew_bores(t, Mat4::identity()), 0.25),
        ("skew bores", |t| skew_bores(t, Mat4::identity()), 0.4),
        ("mixed", mixed_pockets, 0.2),
        ("mixed", mixed_pockets, 0.3),
    ];
    let placements = [
        ("turned 0.1 about z", Mat4::rotation_z(0.1)),
        ("turned 0.5 about z", Mat4::rotation_z(0.5)),
        ("turned 1.0 about z", Mat4::rotation_z(1.0)),
        ("turned 2.0 about z", Mat4::rotation_z(2.0)),
        skew_turns()[0],
        skew_turns()[1],
    ];
    for (name, build, t) in cases {
        let mut topo = Topology::new();
        let body = build(&mut topo);
        let base = outcome(&mut topo, body, t, &[], &format!("{name} t={t}"));
        for (place, m) in placements {
            let what = format!("{name} t={t} {place}");
            let mut topo = Topology::new();
            let body = build(&mut topo);
            moved(&mut topo, body, m);
            match (&base, outcome(&mut topo, body, t, &[], &what)) {
                (Outcome::Crosses, Outcome::Crosses) => {}
                (Outcome::Hollow(a), Outcome::Hollow(b)) => {
                    assert!((a - b).abs() < 1e-9 * a, "{what}: volume {b} vs {a}");
                }
                (base, turned) => panic!("{what}: {turned:?}, placed as built {base:?}"),
            }
        }
    }
}

/// The second review's first body at scale `s`: a 3 x 3 pocket from the
/// top (x 2 to 5, y 3.5 to 6.5, floor at z = 2) beside an r1.5 pocket from
/// the bottom at (6.7, 5), roof at z = 4: 0.2 of web between the plane
/// x = 5 and the cylinder, so t = 0.1 is exact contact. Before B367 was
/// fixed the inner pocket's planes, and their boundaries, sat 2e-8 to 4e-8
/// into the widened cylinder in some turns about z at 1e-3, and the check
/// refused the contact there.
fn rect_beside_round(topo: &mut Topology, s: f64) -> SolidId {
    let stock = make_box(topo, 10.0 * s, 10.0 * s, 6.0 * s).unwrap();
    let top = make_box(topo, 3.0 * s, 3.0 * s, 5.0 * s).unwrap();
    moved(topo, top, Mat4::translation(2.0 * s, 3.5 * s, 2.0 * s));
    let body = boolean(topo, BooleanOp::Cut, stock, top).unwrap();
    let bottom = make_cylinder(topo, 1.5 * s, 5.0 * s).unwrap();
    moved(topo, bottom, Mat4::translation(6.7 * s, 5.0 * s, -s));
    boolean(topo, BooleanOp::Cut, body, bottom).unwrap()
}

/// The second review's other body at scale `s`: a 10 x 8 x 8 pocket from
/// the top of a 20 x 20 x 10 box, its vertical corners filleted r2 (from
/// (5, 6, 4)), beside an r1.5 pocket from the bottom at (10, 16.5), roof at
/// z = 5: 1.0 of web between the plane y = 14 and the cylinder, so t = 0.5
/// is exact contact.
fn filleted_beside_round(topo: &mut Topology, s: f64) -> SolidId {
    let tool = make_box(topo, 10.0 * s, 8.0 * s, 8.0 * s).unwrap();
    let corners: Vec<_> = solid_edges(topo, tool)
        .unwrap()
        .into_iter()
        .filter(|&e| {
            let edge = topo.edge(e).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            (a.x() - b.x()).abs() < 1e-9 * s && (a.y() - b.y()).abs() < 1e-9 * s
        })
        .collect();
    let rounded = fillet_v2(topo, tool, &corners, 2.0 * s).unwrap();
    assert!(rounded.failed.is_empty(), "every corner rounds");
    let tool = rounded.solid;
    moved(topo, tool, Mat4::translation(5.0 * s, 6.0 * s, 4.0 * s));
    let stock = make_box(topo, 20.0 * s, 20.0 * s, 10.0 * s).unwrap();
    let body = boolean(topo, BooleanOp::Cut, stock, tool).unwrap();
    let bottom = make_cylinder(topo, 1.5 * s, 6.0 * s).unwrap();
    moved(topo, bottom, Mat4::translation(10.0 * s, 16.5 * s, -s));
    boolean(topo, BooleanOp::Cut, body, bottom).unwrap()
}

/// Where the contact bodies run at scale `s`: as built; turned about z by
/// 0.1, 0.3, 0.5, 1.0 and 2.0 (and, at 1e-3, through 63 steps of 0.1 from
/// 0 to 6.2); and about two skew axes.
fn contact_placements(s: f64) -> Vec<(String, Mat4)> {
    let mut turns = vec![0.0, 0.1, 0.3, 0.5, 1.0, 2.0];
    if s < 1.0 {
        turns.extend((1..63).map(|k| 0.1 * f64::from(k)));
    }
    let mut all: Vec<(String, Mat4)> = turns
        .into_iter()
        .map(|a| (format!("turned {a:.1} about z"), Mat4::rotation_z(a)))
        .collect();
    all.extend(skew_turns().map(|(name, m)| (name.to_owned(), m)));
    all
}

type Scaled = fn(&mut Topology, f64) -> SolidId;

/// At exact contact and just short of it the two review bodies build at
/// every scale, however they are placed, each placement at the volume of
/// the body as built to 1e-9.
#[test]
fn contacts_build_however_placed() {
    let bodies: [(&str, Scaled, &[f64]); 2] = [
        (
            "rect beside round",
            rect_beside_round,
            &[0.1, 0.099_999, 0.099_99, 0.0999],
        ),
        ("filleted beside round", filleted_beside_round, &[0.5]),
    ];
    for s in SCALES {
        for (name, build, ts) in bodies {
            for &t in ts {
                let mut base = None;
                for (place, m) in contact_placements(s) {
                    let what = format!("{name} s={s} t={t} {place}");
                    let mut topo = Topology::new();
                    let body = build(&mut topo, s);
                    moved(&mut topo, body, m);
                    let Outcome::Hollow(v) = outcome_at(&mut topo, body, t * s, s, &[], &what)
                    else {
                        panic!("{what}: a contact refused as crossing");
                    };
                    let base = *base.get_or_insert(v);
                    assert!(
                        (v - base).abs() < 1e-9 * base,
                        "{what}: volume {v} vs {base} as built"
                    );
                }
            }
        }
    }
}

/// Just past contact (about three times the margin) and well past it, the
/// same bodies refuse in every placement at every scale, the source
/// unchanged.
#[test]
fn crossings_just_past_contact_refuse_however_placed() {
    let bodies: [(&str, Scaled, &[f64]); 2] = [
        (
            "rect beside round",
            rect_beside_round,
            &[0.100_000_2, 0.101],
        ),
        (
            "filleted beside round",
            filleted_beside_round,
            &[0.500_000_5, 0.51],
        ),
    ];
    for s in SCALES {
        for (name, build, ts) in bodies {
            for &t in ts {
                for (place, m) in contact_placements(s) {
                    let what = format!("{name} s={s} t={t} {place}");
                    let mut topo = Topology::new();
                    let body = build(&mut topo, s);
                    moved(&mut topo, body, m);
                    if let Outcome::Hollow(v) = outcome_at(&mut topo, body, t * s, s, &[], &what) {
                        panic!("{what}: a crossing skin built, volume {v}");
                    }
                }
            }
        }
    }
}
