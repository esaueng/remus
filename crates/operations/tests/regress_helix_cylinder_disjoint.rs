//! A screw tube of 2.77 turns and a cylinder threaded through its axis
//! 0.037 apart (kernel-bench `helices-fa184c2d6e740974`, seed 1).
//!
//! Every point of the tube's boundary lies more than 0.03 outside the
//! cylinder (a Lipschitz-bounded scan of the cylinder's distance lower bound
//! `max(ρ − r, −t, t − h)` over the tube and both end caps; its least local
//! minimum is 0.0373), and the cylinder's axis point `(0, 0, 8.71)` lies
//! outside the coil, so the two are disjoint. Their exact union keeps each
//! operand whole, two components of one shell, and is valid only while the
//! overlap veto reads them apart. It read them as overlapping: the coil's
//! wall, one NURBS face over every turn, was triangulated inside its
//! boundary for the veto, and at the third refinement that mesh alone
//! passed one side's triangle budget, which fails closed. The wall is its
//! carrier's whole parameter rectangle, so the veto meshes its carrier, on a
//! grid certified within the deflection: the adaptive quadtree's carrier
//! mesh, its depth capped, sagged past it on many turns and let a rod
//! reaching into a 16-turn coil pass (below).
//!
//! Raised by 0.2, the cylinder holds a point of the tube's boundary 0.155
//! inside it (by the same field), so the pair shares material and the same
//! two-component shell must still fail strict validation.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::unreadable_literal
)]

use std::f64::consts::{PI, TAU};

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::helix::radial_screw;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_cylinder;
use remus_operations::transform::transform_solid;
use remus_operations::validate::{ValidationReport, validate_solid};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const TOL: f64 = 1e-7;
const CENTRE: [f64; 2] = [4.476822766170089, 0.9849509381468043];
const PROFILE_R: f64 = 0.9653249394891023;
const RISE: f64 = 0.8867112035832384;
const ANGLE: f64 = 17.432004432275207;
const ORIGIN: [f64; 3] = [5.313161707795766, 0.5091238626569238, 9.775637545292398];
const FX: [f64; 3] = [
    -0.09173702892886804,
    0.9956143938373314,
    -0.018338383440947226,
];
const FY: [f64; 3] = [
    0.19602340155071543,
    3.469446951953614e-18,
    -0.9805992178481925,
];
const FZ: [f64; 3] = [
    -0.9762986958752894,
    -0.09355201111640081,
    -0.19516372011284733,
];
const RADIUS: f64 = 0.5580781477710949;
const HEIGHT: f64 = 10.884295411318382;
/// The cylinder raised into the coil's next turn (see the module docs).
const OVERLAP_RISE: f64 = 0.2;
const DEFLECTION: f64 = 1e-4;

/// The tube's volume: a screw motion of a meridian region sweeps
/// `angle · area · centroid radius`, as a revolution does.
fn screw_volume() -> f64 {
    ANGLE * PI * PROFILE_R * PROFILE_R * CENTRE[0]
}

fn cylinder_volume() -> f64 {
    PI * RADIUS * RADIUS * HEIGHT
}

/// The screw tube: a circle in the xz plane swept right-handed about z.
fn screw(t: &mut Topology) -> SolidId {
    let (x, y) = (Vec3::new(1., 0., 0.), Vec3::new(0., 0., 1.));
    let at = |u: f64, v: f64| Point3::new(u, 0., v);
    let c = Circle3D::with_axes(at(CENTRE[0], CENTRE[1]), x.cross(y), PROFILE_R, x, y).unwrap();
    let v = t.add_vertex(Vertex::new(at(CENTRE[0] + PROFILE_R, CENTRE[1]), TOL));
    let mut edge = Edge::with_tolerance(v, v, EdgeCurve::Circle(c), Some(TOL));
    edge.set_trim(Some((0., TAU)));
    let e = t.add_edge(edge);
    let w = t.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap());
    let (normal, d) = remus_topology::builder::wire_plane(t, w).unwrap();
    let face = t.add_face(Face::new(w, vec![], FaceSurface::Plane { normal, d }));
    radial_screw(
        t,
        face,
        Point3::new(0., 0., 0.),
        y,
        x,
        TAU * RISE,
        ANGLE / TAU,
        TOL,
    )
    .unwrap()
}

fn cylinder(t: &mut Topology, rise: f64) -> SolidId {
    let s = make_cylinder(t, RADIUS, HEIGHT).unwrap();
    let m = Mat4([
        [FX[0], FY[0], FZ[0], ORIGIN[0]],
        [FX[1], FY[1], FZ[1], ORIGIN[1]],
        [FX[2], FY[2], FZ[2], ORIGIN[2] + rise],
        [0., 0., 0., 1.],
    ]);
    transform_solid(t, s, &m).unwrap();
    s
}

fn exact() -> OperationContext {
    let mut c = OperationContext::new();
    c.fallback = FallbackPolicy::ExactOnly;
    c
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn errors(report: &ValidationReport) -> Vec<String> {
    report
        .issues
        .iter()
        .filter(|i| i.severity == remus_operations::validate::Severity::Error)
        .map(|i| i.description.clone())
        .collect()
}

/// One solid whose single shell holds both operands' faces, as the exact
/// union of disjoint operands stores them.
fn one_shell_of(t: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    let mut faces = solid_faces(t, a).unwrap();
    faces.extend(solid_faces(t, b).unwrap());
    let shell = t.add_shell(Shell::new(faces).unwrap());
    t.add_solid(Solid::new(shell, vec![]))
}

#[test]
fn operands_match_their_closed_forms() {
    let mut t = Topology::new();
    let (a, b) = (screw(&mut t), cylinder(&mut t, 0.));
    assert!(rel(solid_volume(&t, a, DEFLECTION).unwrap(), screw_volume()) < 1e-9);
    assert!(rel(solid_volume(&t, b, DEFLECTION).unwrap(), cylinder_volume()) < 1e-9);
    for s in [a, b] {
        assert!(errors(&validate_solid(&t, s).unwrap()).is_empty());
    }
}

#[test]
fn disjoint_union_is_both_operands_and_valid() {
    let mut t = Topology::new();
    let (a, b) = (screw(&mut t), cylinder(&mut t, 0.));
    for (p, q) in [(a, b), (b, a)] {
        let out = boolean_with_context(&mut t, BooleanOp::Fuse, p, q, &exact()).unwrap();
        assert!(matches!(out.quality, BooleanQuality::Exact));
        let issues = errors(&validate_solid(&t, out.solid).unwrap());
        assert!(issues.is_empty(), "union {p:?} ∪ {q:?}: {issues:?}");
        let volume = solid_volume(&t, out.solid, DEFLECTION).unwrap();
        let expected = screw_volume() + cylinder_volume();
        assert!(rel(volume, expected) < 1e-9, "{volume} against {expected}");
    }
    // The operands are left as they were.
    assert!(rel(solid_volume(&t, a, DEFLECTION).unwrap(), screw_volume()) < 1e-9);
    assert!(rel(solid_volume(&t, b, DEFLECTION).unwrap(), cylinder_volume()) < 1e-9);
}

#[test]
fn disjoint_cuts_return_the_blank() {
    let mut t = Topology::new();
    let (a, b) = (screw(&mut t), cylinder(&mut t, 0.));
    for (p, q, expected) in [(a, b, screw_volume()), (b, a, cylinder_volume())] {
        let out = boolean_with_context(&mut t, BooleanOp::Cut, p, q, &exact()).unwrap();
        let issues = errors(&validate_solid(&t, out.solid).unwrap());
        assert!(issues.is_empty(), "cut {p:?} ∖ {q:?}: {issues:?}");
        let volume = solid_volume(&t, out.solid, DEFLECTION).unwrap();
        assert!(rel(volume, expected) < 1e-9, "{volume} against {expected}");
    }
}

/// The common material is empty. No certificate proves the rod threaded
/// through the coil clear of it, so the exact pipeline may refuse; it must
/// never return material.
#[test]
fn disjoint_intersection_is_empty_or_refused() {
    let mut t = Topology::new();
    let (a, b) = (screw(&mut t), cylinder(&mut t, 0.));
    for (p, q) in [(a, b), (b, a)] {
        match boolean_with_context(&mut t, BooleanOp::Intersect, p, q, &exact()) {
            Ok(out) => assert!(t.is_empty_solid(out.solid), "{p:?} ∩ {q:?} holds material"),
            Err(
                OperationsError::EmptyResult { .. } | OperationsError::ExactOnlyUnattainable { .. },
            ) => {}
            Err(e) => panic!("{p:?} ∩ {q:?}: {e}"),
        }
    }
}

/// Validator controls on the same two-component shell, free of the boolean:
/// apart it is valid, raised into the coil (shared material) it is not.
#[test]
fn two_component_shell_is_valid_only_while_apart() {
    let mut t = Topology::new();
    let a = screw(&mut t);
    let apart = cylinder(&mut t, 0.);
    let into = cylinder(&mut t, OVERLAP_RISE);

    let disjoint = one_shell_of(&mut t, a, apart);
    let issues = errors(&validate_solid(&t, disjoint).unwrap());
    assert!(issues.is_empty(), "{issues:?}");

    let overlapping = one_shell_of(&mut t, a, into);
    let issues = errors(&validate_solid(&t, overlapping).unwrap());
    assert!(
        issues
            .iter()
            .any(|i| i.starts_with("shell is disconnected")),
        "overlapping components passed: {issues:?}"
    );
}

/// With the cylinder raised into the coil the union shares material: it is
/// refused, or valid with less than the two operands' volume, never their
/// sum as one shell.
#[test]
fn overlapping_union_never_returns_both_operands_whole() {
    let mut t = Topology::new();
    let (a, b) = (screw(&mut t), cylinder(&mut t, OVERLAP_RISE));
    for (p, q) in [(a, b), (b, a)] {
        // A refusal is an accepted outcome (at the time of writing, both
        // orders refuse under the exact-only policy).
        if let Ok(out) = boolean_with_context(&mut t, BooleanOp::Fuse, p, q, &exact()) {
            let issues = errors(&validate_solid(&t, out.solid).unwrap());
            assert!(issues.is_empty(), "union {p:?} ∪ {q:?}: {issues:?}");
            let volume = solid_volume(&t, out.solid, DEFLECTION).unwrap();
            let sum = screw_volume() + cylinder_volume();
            assert!(volume < sum * (1. - 1e-6), "{volume} against the sum {sum}");
        }
    }
}

/// A coil of `turns` turns (a radius-1 circle at major radius 5, pitch 2.5)
/// and a cylinder of radius `rod` standing beside it along its axis, at
/// `angle` about it, its wall `gap` outside the coil's outer crest (radius 6).
fn coil_and_rod(t: &mut Topology, turns: f64, rod: f64, angle: f64, gap: f64) -> SolidId {
    let (x, y) = (Vec3::new(1., 0., 0.), Vec3::new(0., 0., 1.));
    let c = Circle3D::with_axes(Point3::new(5., 0., 1.), x.cross(y), 1., x, y).unwrap();
    let v = t.add_vertex(Vertex::new(Point3::new(6., 0., 1.), TOL));
    let mut edge = Edge::with_tolerance(v, v, EdgeCurve::Circle(c), Some(TOL));
    edge.set_trim(Some((0., TAU)));
    let e = t.add_edge(edge);
    let w = t.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap());
    let (normal, d) = remus_topology::builder::wire_plane(t, w).unwrap();
    let face = t.add_face(Face::new(w, vec![], FaceSurface::Plane { normal, d }));
    let coil = radial_screw(t, face, Point3::new(0., 0., 0.), y, x, 2.5, turns, TOL).unwrap();
    let height = 2.5 * turns + 4.;
    let cyl = make_cylinder(t, rod, height).unwrap();
    let r = 6. + gap + rod;
    let m = Mat4([
        [1., 0., 0., r * angle.cos()],
        [0., 1., 0., r * angle.sin()],
        [0., 0., 1., -1.],
        [0., 0., 0., 1.],
    ]);
    transform_solid(t, cyl, &m).unwrap();
    one_shell_of(t, coil, cyl)
}

/// A 16-turn coil and a radius-0.2 rod beside it reaching 0.05 or 0.1 into
/// its outer crest, at 11.25° about the axis: the two share material, so the
/// shell is refused. The rod stands midway between the samples, 22.5° apart
/// on every turn, of the adaptive quadtree's carrier mesh (256 cells along
/// the coil, its depth cap): its chords sag 0.115 off the crest, so the
/// rod's mesh stood clear of the coil's and the overlap veto read the pair as
/// touching, which it passes. The coil's wall is now meshed on a grid
/// certified within the deflection.
#[test]
fn many_turn_coil_reaching_into_a_rod_is_refused() {
    for gap in [-0.05, -0.1] {
        let mut t = Topology::new();
        let shell = coil_and_rod(&mut t, 16., 0.2, TAU / 32., gap);
        let issues = errors(&validate_solid(&t, shell).unwrap());
        assert!(
            issues
                .iter()
                .any(|i| i.starts_with("shell is disconnected")),
            "{gap}: overlapping components passed: {issues:?}"
        );
    }
    // The review's case: a 20-turn coil, a radius-0.3 rod 0.1 into its crest.
    let mut t = Topology::new();
    let shell = coil_and_rod(&mut t, 20., 0.3, 0., -0.1);
    let issues = errors(&validate_solid(&t, shell).unwrap());
    assert!(
        issues
            .iter()
            .any(|i| i.starts_with("shell is disconnected")),
        "overlapping components passed: {issues:?}"
    );
}

/// The same rod 0.05 clear of a 2-turn coil passes, and 0.05 into it is
/// refused. (Clear of 4 or 16 turns, the coil's certified grid passes one
/// side's triangle budget at the third refinement and the veto fails closed:
/// refused, never passed. The 2.77-turn coil above, 0.037 clear, passes.)
#[test]
fn rod_beside_a_two_turn_coil_is_valid_only_while_clear() {
    let mut t = Topology::new();
    let shell = coil_and_rod(&mut t, 2., 0.2, TAU / 32., 0.05);
    let issues = errors(&validate_solid(&t, shell).unwrap());
    assert!(issues.is_empty(), "{issues:?}");
    let mut t = Topology::new();
    let shell = coil_and_rod(&mut t, 2., 0.2, TAU / 32., -0.05);
    let issues = errors(&validate_solid(&t, shell).unwrap());
    assert!(
        issues
            .iter()
            .any(|i| i.starts_with("shell is disconnected")),
        "overlapping components passed: {issues:?}"
    );
}
