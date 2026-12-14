//! #2284: a cavity skin that crosses itself only where a plane meets a
//! cylindrical band obliquely, two bands on skew axes meet, or a plane
//! meets a sphere, refuses.
//!
//! The B369 check (`shell_op/cavity_crossing.rs`) used to visit those two
//! intersection curves at 256 evenly spread angles of one band, and passed
//! a crossing that fell between two of them. Both bodies below cross only
//! through such a pair, in a small loop around the point where their walls
//! first meet, and `main` (76bbf38c0) returned a closed, strictly valid
//! hollow that counts the loop's region twice:
//!
//! - the grooved tube (a V-groove across the top of a box, over a bore along
//!   the box): the bore's widened wall rises through both inner faces of the
//!   groove, each oblique to the bore's axis, from t = 1 / (2 (1 + √2));
//!   `main` built it at that plus 2e-6 to 2e-5;
//! - the crossed bores (a side bore and a bottom pocket on perpendicular
//!   axes 2.2 apart, radius 1): their widened walls meet from t = 0.1;
//!   `main` built it at 0.1 plus 2e-6 to 3e-5.
//!
//! The check did not look at sphere faces at all, and a third body crosses
//! only through one:
//!
//! - the ball over a roof (a ball-ended pocket from the top over a
//!   flat-roofed pocket from the bottom, 0.5 apart): the widened ball meets
//!   the lowered roof from t = 0.25; `main` built it at 0.26, 0.3 and 0.4.
//!
//! The curves are now searched exactly (`cavity_crossing/curve.rs`), sphere
//! faces included. Each body refuses typed just past its contact, with the
//! source unchanged, at scales 1e-3 (the ball, 1e-2), 1 and 1e3, in place,
//! moved, turned and tilted; at and just short of the contact it hollows strictly valid beyond
//! B368, closed, and at the closed-form mass.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::fmt::Write as _;

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, SQRT_2};

use remus_math::mat::Mat4;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{mass_properties, solid_bounding_box};
use remus_operations::primitives::{make_box, make_cylinder, make_sphere};
use remus_operations::shell_op::shell;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
use remus_topology::explorer::{face_wires, solid_faces};
use remus_topology::solid::SolidId;

const SCALES: [f64; 3] = [1e-3, 1.0, 1e3];

/// Where a body is put after it is built at scale `s`.
#[derive(Clone, Copy, Debug)]
enum Place {
    Origin,
    Moved,
    Turned,
    Tilted,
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
            // Turned about three axes through the origin, not moved.
            Self::Tilted => Mat4::rotation_y(0.4) * Mat4::rotation_x(-0.3) * Mat4::rotation_z(0.9),
        }
    }

    /// The shell's assembler refuses these bodies turned and moved 5e5 away
    /// at scale 1e3, before the cavity check runs, as it refuses the B369
    /// skew bores there (#2279, open): the circle arcs of their bores' rims
    /// land off their curves by more than the linear tolerance. Turned about
    /// the origin ([`Place::Tilted`]) they reach the check at 1e3 too.
    fn refused_before_the_gate(self, s: f64) -> Option<&'static str> {
        (matches!(self, Self::Turned) && s > 1.0).then_some("open circle arc endpoints")
    }

    /// The assembler also refuses the ball over a roof turned and moved at
    /// scales 1 and 1e3, and tilted at 1e3, at every thickness, before the
    /// cavity check runs: the shank's offset cylinder face gets a boundary
    /// it cannot place in its parameter space.
    fn ball_refused_before_the_gate(self, s: f64) -> Option<&'static str> {
        (matches!(self, Self::Turned) && s >= 1.0 || matches!(self, Self::Tilted) && s > 1.0)
            .then_some("cylindrical face boundary is diagonal or degenerate")
    }
}

const PLACES: [Place; 4] = [Place::Origin, Place::Moved, Place::Turned, Place::Tilted];

fn moved(topo: &mut Topology, solid: SolidId, m: Mat4) {
    transform_solid(topo, solid, &m).unwrap();
}

/// A 10 x 10 x 6 box with a 45-degree V-groove along x across its top
/// (bottom line at y = 5, z = 4, 4 wide at the top) and an r1 bore along y
/// through it at x = 5, z = 2.5, built at scale `s` and placed.
fn grooved_tube(topo: &mut Topology, s: f64, place: Place) -> SolidId {
    let body = make_box(topo, 10.0 * s, 10.0 * s, 6.0 * s).unwrap();
    let groove = make_box(topo, 12.0 * s, 3.0 * s, 3.0 * s).unwrap();
    moved(
        topo,
        groove,
        Mat4::translation(-s, 5.0 * s, 4.0 * s) * Mat4::rotation_x(FRAC_PI_4),
    );
    let body = boolean(topo, BooleanOp::Cut, body, groove).unwrap();
    let tube = make_cylinder(topo, s, 12.0 * s).unwrap();
    moved(
        topo,
        tube,
        Mat4::translation(5.0 * s, -s, 2.5 * s) * Mat4::rotation_x(-FRAC_PI_2),
    );
    let body = boolean(topo, BooleanOp::Cut, body, tube).unwrap();
    moved(topo, body, place.matrix(s));
    body
}

/// The thickness at which the widened bore first touches the groove's
/// inner faces: its top, 3.5 + t, meets their bottom line, 4 - t √2.
fn groove_contact() -> f64 {
    0.5 / (1.0 + SQRT_2)
}

/// The grooved tube hollowed at `t` up to the contact (scale 1): the box
/// shrunk by `t` less the groove's inner prism, less the bore widened to
/// `1 + t` between the shrunk side walls.
fn groove_hollow_volume(t: f64) -> f64 {
    let source = 600.0 - 40.0 - 10.0 * PI;
    let depth = 2.0 - t + t * SQRT_2;
    let len = 10.0 - 2.0 * t;
    let shrunk = len * len * (6.0 - 2.0 * t) - len * depth * depth;
    source - (shrunk - PI * (1.0 + t).powi(2) * len)
}

/// A 10 x 10 x 6 box with an r1 bore from its side along x (y = 5.2,
/// z = 3, to x = 7) and an r1 pocket from its bottom (x = 5, y = 3, to
/// z = 5): their walls, on perpendicular axes 2.2 apart, pass 0.2 apart.
fn crossed_bores(topo: &mut Topology, s: f64, place: Place) -> SolidId {
    let stock = make_box(topo, 10.0 * s, 10.0 * s, 6.0 * s).unwrap();
    let bore = make_cylinder(topo, s, 8.0 * s).unwrap();
    moved(
        topo,
        bore,
        Mat4::translation(-s, 5.2 * s, 3.0 * s) * Mat4::rotation_y(FRAC_PI_2),
    );
    let body = boolean(topo, BooleanOp::Cut, stock, bore).unwrap();
    let pocket = make_cylinder(topo, s, 6.0 * s).unwrap();
    moved(topo, pocket, Mat4::translation(5.0 * s, 3.0 * s, -s));
    let body = boolean(topo, BooleanOp::Cut, body, pocket).unwrap();
    moved(topo, body, place.matrix(s));
    body
}

/// The crossed bores hollowed at `t` up to the contact (scale 1): the box
/// shrunk by `t` less the bore (7 long) and pocket (5 deep) widened to
/// `1 + t`.
fn bores_hollow_volume(t: f64) -> f64 {
    let source = 600.0 - 12.0 * PI;
    let shrunk = (10.0 - 2.0 * t).powi(2) * (6.0 - 2.0 * t);
    source - (shrunk - 12.0 * PI * (1.0 + t).powi(2))
}

const BORES_CONTACT: f64 = 0.1;

/// A 10 x 10 x 6 box with a ball-ended r1.5 pocket from its top (axis
/// x = 4.75, y = 5, the ball's centre at z = 4, its bottom at 2.5) and an
/// r1.5 pocket from its bottom with a flat roof at z = 2 (axis x = 5.25,
/// y = 5): the ball's bottom hangs 0.5 over the roof, inside its rim.
fn ball_over_roof(topo: &mut Topology, s: f64, place: Place) -> SolidId {
    ball_over_roof_at(topo, s, place, 2.0)
}

/// [`ball_over_roof`] with the roof at height `roof`.
fn ball_over_roof_at(topo: &mut Topology, s: f64, place: Place, roof: f64) -> SolidId {
    let stock = make_box(topo, 10.0 * s, 10.0 * s, 6.0 * s).unwrap();
    let shank = make_cylinder(topo, 1.5 * s, 3.0 * s).unwrap();
    moved(topo, shank, Mat4::translation(4.75 * s, 5.0 * s, 4.0 * s));
    let ball = make_sphere(topo, 1.5 * s, 16).unwrap();
    moved(topo, ball, Mat4::translation(4.75 * s, 5.0 * s, 4.0 * s));
    let tool = boolean(topo, BooleanOp::Fuse, shank, ball).unwrap();
    let body = boolean(topo, BooleanOp::Cut, stock, tool).unwrap();
    let pocket = make_cylinder(topo, 1.5 * s, (roof + 1.0) * s).unwrap();
    moved(topo, pocket, Mat4::translation(5.25 * s, 5.0 * s, -s));
    let body = boolean(topo, BooleanOp::Cut, body, pocket).unwrap();
    moved(topo, body, place.matrix(s));
    body
}

/// The ball over a roof hollowed at `t` up to the contact (scale 1): the box
/// shrunk by `t` less the ball-ended pocket and the roofed pocket widened to
/// `1.5 + t` (the ball's bottom lowered to 2.5 - t, the roof raised to
/// 2 + t), each cut off by the shrunk box.
fn ball_hollow_volume(t: f64) -> f64 {
    let source = 600.0 - (2.0 * 2.25 + 2.0 / 3.0 * 3.375 + 2.0 * 2.25) * PI;
    let r = 1.5 + t;
    let ended = PI * r * r * (2.0 - t) + 2.0 / 3.0 * PI * r.powi(3);
    let roofed = PI * r * r * 2.0;
    let shrunk = (10.0 - 2.0 * t).powi(2) * (6.0 - 2.0 * t);
    source - (shrunk - ended - roofed)
}

const BALL_CONTACT: f64 = 0.25;

/// The cut that makes the ball-ended pocket fails at scale 1e-3, before
/// any shell (`ExactOnlyUnattainable` from the boolean), so the ball over a
/// roof is built at 1e-2 instead.
const BALL_SCALES: [f64; 3] = [1e-2, 1.0, 1e3];

/// Everything the source's faces are made of, to the bit: each face's
/// surface and sense, and each of its wires' oriented edges with their
/// curves and end points. (The arena serializer refuses sphere faces.)
fn fingerprint(topo: &Topology, body: SolidId) -> String {
    let mut out = String::new();
    for fid in solid_faces(topo, body).unwrap() {
        let face = topo.face(fid).unwrap();
        writeln!(out, "{fid:?} {:?} {}", face.surface(), face.is_reversed()).unwrap();
        for wid in face_wires(topo, fid).unwrap() {
            for oe in topo.wire(wid).unwrap().edges() {
                let edge = topo.edge(oe.edge()).unwrap();
                let start = topo.vertex(edge.start()).unwrap().point();
                let end = topo.vertex(edge.end()).unwrap().point();
                writeln!(out, "  {oe:?} {:?} {start:?} {end:?}", edge.curve()).unwrap();
            }
        }
    }
    out
}

/// `shell` refuses typed, names the crossing (or, where the assembler
/// refuses first, the reason `before_gate` it gives), and leaves the source
/// alone.
fn assert_refused(
    topo: &mut Topology,
    body: SolidId,
    t: f64,
    before_gate: Option<&str>,
    what: &str,
) {
    let before = fingerprint(topo, body);
    let err = shell(topo, body, t, &[]).expect_err(what);
    let OperationsError::Unsupported { operation, reason } = &err else {
        panic!("{what}: expected a typed Unsupported refusal, got {err}");
    };
    if let Some(expected) = before_gate {
        assert_eq!(*operation, "assemble_solid_mixed", "{what}: {reason}");
        assert!(reason.contains(expected), "{what}: {reason}");
    } else {
        assert_eq!(*operation, "shell", "{what}");
        assert!(
            reason.contains("cavity skin crosses itself"),
            "{what}: {reason}"
        );
    }
    let after = fingerprint(topo, body);
    assert_eq!(before, after, "{what}: the refusal changed the source");
}

/// The hollow is strictly valid beyond B368 (the disconnected-shell report
/// every closed `shell` result carries), closed at three deflections, and
/// of mass `expected` to 1e-9.
fn assert_hollow(topo: &mut Topology, body: SolidId, t: f64, s: f64, expected: f64, what: &str) {
    let hollow = shell(topo, body, t, &[]).expect(what);
    let errors: Vec<String> = validate_solid(topo, hollow)
        .unwrap()
        .issues
        .into_iter()
        .filter(|i| i.severity == Severity::Error)
        .map(|i| i.description)
        .filter(|d| !d.starts_with("shell is disconnected"))
        .collect();
    assert!(errors.is_empty(), "{what}: {errors:?}");
    let bb = solid_bounding_box(topo, hollow).unwrap();
    let fine = ((bb.max - bb.min).length() * 4e-5).max(1e-7) * 4.0;
    for d in [0.1 * s, 0.01 * s, fine] {
        let mesh = tessellate_solid(topo, hollow, d).unwrap();
        assert_eq!(boundary_edge_count(&mesh), 0, "{what}: open mesh at {d}");
        assert_eq!(non_manifold_edge_count(&mesh), 0, "{what}: at {d}");
    }
    let mass = mass_properties(topo, hollow).unwrap().mass;
    assert!(
        (mass - expected).abs() < 1e-9 * expected,
        "{what}: mass {mass} vs {expected}"
    );
}

/// Just past the contact the bore's skin rises through the groove's: a
/// loop narrower than the 256 old witnesses' spacing at the smaller
/// overshoots. Refused at every scale and placement.
#[test]
fn grooved_tube_refuses_just_past_contact_however_placed() {
    for s in SCALES {
        for place in PLACES {
            for past in [2e-6, 5e-6, 2e-5, 1e-3] {
                let t = (groove_contact() + past) * s;
                let what = format!("grooved tube s={s} {place:?} t=contact+{past}");
                let mut topo = Topology::new();
                let body = grooved_tube(&mut topo, s, place);
                assert_refused(&mut topo, body, t, place.refused_before_the_gate(s), &what);
            }
        }
    }
}

/// At and short of the contact the grooved tube hollows exactly.
#[test]
fn grooved_tube_hollows_up_to_contact_however_placed() {
    for s in SCALES {
        for place in PLACES {
            if place.refused_before_the_gate(s).is_some() {
                continue;
            }
            for short in [1e-3, 1e-6, 0.0] {
                let t = groove_contact() - short;
                let what = format!("grooved tube s={s} {place:?} t=contact-{short}");
                let mut topo = Topology::new();
                let body = grooved_tube(&mut topo, s, place);
                let expected = groove_hollow_volume(t) * s.powi(3);
                assert_hollow(&mut topo, body, t * s, s, expected, &what);
            }
        }
    }
}

/// Just past their contact the crossed bores' widened walls meet in a loop
/// around their closest point, on skew axes. Refused at every scale and
/// placement.
#[test]
fn crossed_bores_refuse_just_past_contact_however_placed() {
    for s in SCALES {
        for place in PLACES {
            for past in [2e-6, 1e-5, 3e-5, 1e-3] {
                let t = (BORES_CONTACT + past) * s;
                let what = format!("crossed bores s={s} {place:?} t=0.1+{past}");
                let mut topo = Topology::new();
                let body = crossed_bores(&mut topo, s, place);
                assert_refused(&mut topo, body, t, place.refused_before_the_gate(s), &what);
            }
        }
    }
}

/// At and short of their contact the crossed bores hollow exactly.
#[test]
fn crossed_bores_hollow_up_to_contact_however_placed() {
    for s in SCALES {
        for place in PLACES {
            if place.refused_before_the_gate(s).is_some() {
                continue;
            }
            for short in [1e-3, 1e-6, 0.0] {
                let t = BORES_CONTACT - short;
                let what = format!("crossed bores s={s} {place:?} t=0.1-{short}");
                let mut topo = Topology::new();
                let body = crossed_bores(&mut topo, s, place);
                let expected = bores_hollow_volume(t) * s.powi(3);
                assert_hollow(&mut topo, body, t * s, s, expected, &what);
            }
        }
    }
}

/// Just past their contact the widened ball dips through the raised roof,
/// a plane meeting a sphere. Refused at every scale and placement, from an
/// overshoot of 2e-6 to 0.15.
#[test]
fn ball_over_roof_refuses_just_past_contact_however_placed() {
    for s in BALL_SCALES {
        for place in PLACES {
            for past in [2e-6, 1e-4, 0.01, 0.15] {
                let t = (BALL_CONTACT + past) * s;
                let what = format!("ball over roof s={s} {place:?} t=0.25+{past}");
                let mut topo = Topology::new();
                let body = ball_over_roof(&mut topo, s, place);
                assert_refused(
                    &mut topo,
                    body,
                    t,
                    place.ball_refused_before_the_gate(s),
                    &what,
                );
            }
        }
    }
}

/// At and short of their contact the ball over a roof hollows exactly: the
/// sphere's cap is modelled on its own side, so a sphere face is never
/// refused for the part of its sphere the pocket does not use.
#[test]
fn ball_over_roof_hollows_up_to_contact_however_placed() {
    for s in BALL_SCALES {
        for place in PLACES {
            if place.ball_refused_before_the_gate(s).is_some() {
                continue;
            }
            for short in [0.1, 1e-3, 1e-6, 0.0] {
                let t = BALL_CONTACT - short;
                let what = format!("ball over roof s={s} {place:?} t=0.25-{short}");
                let mut topo = Topology::new();
                let body = ball_over_roof(&mut topo, s, place);
                let expected = ball_hollow_volume(t) * s.powi(3);
                assert_hollow(&mut topo, body, t * s, s, expected, &what);
            }
        }
    }
}

/// Past contact by less than the margin (1e-8 of the skin's extent) the
/// skins overlap too thinly to be told from touching, and every body still
/// hollows exactly: the ball and roof by 2e-9, near tangency, where the
/// sphere turns back before it is the margin deep; the groove and the bores
/// by 2.4e-8 and 2e-8.
#[test]
fn every_body_hollows_past_contact_within_the_margin() {
    for s in BALL_SCALES {
        for place in PLACES {
            if place.ball_refused_before_the_gate(s).is_none() {
                let t = BALL_CONTACT + 1e-9;
                let what = format!("ball over roof s={s} {place:?} t=0.25+1e-9");
                let mut topo = Topology::new();
                let body = ball_over_roof(&mut topo, s, place);
                let expected = ball_hollow_volume(t) * s.powi(3);
                assert_hollow(&mut topo, body, t * s, s, expected, &what);
            }
            if place.refused_before_the_gate(s).is_none() {
                let t = groove_contact() + 1e-8;
                let what = format!("grooved tube s={s} {place:?} t=contact+1e-8");
                let mut topo = Topology::new();
                let body = grooved_tube(&mut topo, s, place);
                let expected = groove_hollow_volume(t) * s.powi(3);
                assert_hollow(&mut topo, body, t * s, s, expected, &what);
                let t = BORES_CONTACT + 1e-8;
                let what = format!("crossed bores s={s} {place:?} t=0.1+1e-8");
                let mut topo = Topology::new();
                let body = crossed_bores(&mut topo, s, place);
                let expected = bores_hollow_volume(t) * s.powi(3);
                assert_hollow(&mut topo, body, t * s, s, expected, &what);
            }
        }
    }
}

/// With the roof at 2.14115427318801066 and t = 0.3 the widened ball meets
/// the raised roof in a circle whose meeting sine is exactly one half, the
/// search's first level, and dips 0.24 through it. The sine condition is
/// then zero all round the circle, which exhausted the root isolation, and
/// the exhausted sphere pair passed. Refused at every scale and placement,
/// with the roof nudged 1e-11 either way too.
#[test]
fn ball_meeting_a_roof_at_a_level_sine_refuses() {
    for s in BALL_SCALES {
        for place in PLACES {
            for nudge in [0.0, 1e-11, -1e-11] {
                // 3.7 - 0.9 √3, rounded: the widened ball (r 1.8) meets the raised
                // roof 0.9 √3 under its centre, in a circle of radius 0.9.
                let roof = 2.141_154_273_188_010_7 + nudge;
                let what = format!("ball over roof s={s} {place:?} roof {roof} t=0.3");
                let mut topo = Topology::new();
                let body = ball_over_roof_at(&mut topo, s, place, roof);
                assert_refused(
                    &mut topo,
                    body,
                    0.3 * s,
                    place.ball_refused_before_the_gate(s),
                    &what,
                );
            }
        }
    }
}

/// The ball over a roof refuses from the margin up, and hollows below it:
/// the skin's margin here is 1.46e-7 of the scale, and the overlap is twice
/// the overshoot past t = 0.25. Near tangency the sphere and roof meet at a
/// sine of a few 1e-4; the exact depth along each face, not the linearised
/// reach, decides them, so an overlap of 1.7e-7 refuses (as e58f2be2b did)
/// and one of 1.3e-7 passes.
#[test]
fn ball_over_roof_refuses_exactly_from_the_margin() {
    for s in BALL_SCALES {
        for place in PLACES {
            let before = place.ball_refused_before_the_gate(s);
            for past in [8.5e-8, 1e-7, 2e-7] {
                let t = BALL_CONTACT + past;
                let what = format!("ball over roof s={s} {place:?} t=0.25+{past}");
                let mut topo = Topology::new();
                let body = ball_over_roof(&mut topo, s, place);
                assert_refused(&mut topo, body, t * s, before, &what);
            }
            if before.is_some() {
                continue;
            }
            for past in [5e-8, 6.5e-8] {
                let t = BALL_CONTACT + past;
                let what = format!("ball over roof s={s} {place:?} t=0.25+{past}");
                let mut topo = Topology::new();
                let body = ball_over_roof(&mut topo, s, place);
                let expected = ball_hollow_volume(t) * s.powi(3);
                assert_hollow(&mut topo, body, t * s, s, expected, &what);
            }
        }
    }
}
