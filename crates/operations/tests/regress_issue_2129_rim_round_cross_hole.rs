//! A boss's top rim rounded through a cross-hole under it (#2129).
//!
//! A 60 × 40 × 20 block fused with an r8 boss 45 tall standing on its back
//! face at (30, 40), faces unified: the boss's top rim is four arcs in the
//! wall's outer wire, which the closed-rim rebuild of #2126 leaves to the
//! older paths. An r1 hole drilled along x at y = 40, z = 43 crosses the
//! wall twice, its top 1 below the rim. A round of the rim puts its wall
//! contact `r` below the rim all the way round, so from `r = 1` on the band
//! runs into the hole, where the wall has no material.
//!
//! The walking builder refused that rim, and the rolling-ball fallback
//! rounded it straight through the hole: a "valid" body with an open mesh
//! (45 to 62 boundary edges at 0.05) and the hole-free volume. The setback
//! guard now reads the wall's boundaries in the band a rim round cuts off,
//! as the closed-rim rebuild already did for a rim in an inner wire: a round
//! that reaches the hole is refused with `CliffEncountered` naming the wall
//! and the clearance, the topology as it was; a round that clears it keeps
//! the hole and closes, against its closed-form volume.
//!
//! The controls: the same part without the hole, the boss turned so its seam
//! and the rim's split points move (three arcs), a lone cylinder whose rim
//! is one closed circle, and the corner layout whose rim lies in an inner
//! wire of the unified wall (the exact booleans do not cut a cross-hole
//! there; its band check is held with the block top in the band instead).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_blend::BlendError;
use remus_check::classify::PointClassification::{self, Inside, Outside};
use remus_check::classify::{ClassifyOptions, classify_point};
use remus_math::context::OperationContext;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::blend_ops::{
    blend_failure_code, chamfer_v2, fillet_cascade, fillet_cascade_radii,
    fillet_cascade_with_context, fillet_v2,
};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const WIDTH: f64 = 60.0;
const DEPTH: f64 = 40.0;
const TOP: f64 = 20.0;
const R: f64 = 8.0;
const H: f64 = 45.0;
/// The cross-hole's radius and the height of its axis: its top is 1 below
/// the rim.
const HOLE_R: f64 = 1.0;
const HOLE_Z: f64 = 43.0;

/// How the part is made.
#[derive(Clone, Copy, Debug)]
struct Part {
    /// The boss's axis.
    axis: (f64, f64),
    /// The boss's height.
    height: f64,
    /// The boss turned about its own axis before the fuse, which moves its
    /// seam and the rim's split points.
    turn: f64,
    /// Whether the cross-hole is drilled.
    hole: bool,
}

/// The issue's part: the boss on the back face, the hole drilled.
const ISSUE: Part = Part {
    axis: (WIDTH / 2.0, DEPTH),
    height: H,
    turn: 0.0,
    hole: true,
};

impl Part {
    fn build(self, topo: &mut Topology) -> SolidId {
        let block = make_box(topo, WIDTH, DEPTH, TOP).unwrap();
        let boss = make_cylinder(topo, R, self.height).unwrap();
        transform_solid(topo, boss, &Mat4::rotation_z(self.turn)).unwrap();
        transform_solid(
            topo,
            boss,
            &Mat4::translation(self.axis.0, self.axis.1, 0.0),
        )
        .unwrap();
        let fused = fuse_solids(topo, &[block, boss]).unwrap();
        unify_faces_checked(topo, fused).unwrap();
        if !self.hole {
            return fused;
        }
        drill(topo, fused, self.axis)
    }

    /// The volume of the sharp part without the hole: the block, plus the
    /// boss less what of it the block covers.
    fn hole_free_volume(self) -> f64 {
        let covered = if (self.axis.0 - WIDTH).abs() < 1e-9 {
            0.25
        } else {
            0.5
        };
        (PI * R * R).mul_add(
            self.height - covered * TOP.min(self.height),
            WIDTH * DEPTH * TOP,
        )
    }
}

/// The r1 cross-hole along x through the boss at `axis`, 1 below its rim.
fn drill(topo: &mut Topology, body: SolidId, axis: (f64, f64)) -> SolidId {
    let hole = make_cylinder(topo, HOLE_R, 4.0 * R).unwrap();
    transform_solid(topo, hole, &Mat4::rotation_y(FRAC_PI_2)).unwrap();
    transform_solid(
        topo,
        hole,
        &Mat4::translation(axis.0 - 2.0 * R, axis.1, HOLE_Z),
    )
    .unwrap();
    boolean(topo, BooleanOp::Cut, body, hole).unwrap()
}

/// The circle edges of radius `R` at `height`: the boss's top rim.
fn rim_at(topo: &Topology, solid: SolidId, height: f64) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(circle)
                if (circle.radius() - R).abs() < 1e-9
                    && (circle.center().z() - height).abs() < 1e-9)
        })
        .collect()
}

/// The volume a round of radius `r` takes off a rim of radius `R`: the
/// solid of revolution of the spandrel `r²(1 − π/4)`, whose centroid lies
/// `r(10 − 3π)/(12 − 3π)` in from the rim.
fn round_removes(r: f64) -> f64 {
    let spandrel = r * r * (1.0 - PI / 4.0);
    let centroid = r * 3.0f64.mul_add(-PI, 10.0) / 3.0f64.mul_add(-PI, 12.0);
    TAU * spandrel * (R - centroid)
}

fn image(topo: &Topology) -> String {
    format!("{:?}", topo.to_image())
}

fn classify(topo: &Topology, solid: SolidId, point: Point3) -> PointClassification {
    classify_point(topo, solid, point, &ClassifyOptions::default()).unwrap()
}

/// A point at radius `rho` from the boss's axis, `theta` round from `+x`, at
/// height `z`.
fn at(part: Part, rho: f64, theta: f64, z: f64) -> Point3 {
    Point3::new(
        rho.mul_add(theta.cos(), part.axis.0),
        rho.mul_add(theta.sin(), part.axis.1),
        z,
    )
}

/// Strict validation, closed manifold meshes at the issue's deflection and
/// a finer one, the expected volume, and one torus band.
fn assert_sound(topo: &Topology, solid: SolidId, expected: f64, context: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert_eq!(report.error_count(), 0, "{context}: {report:?}");
    for deflection in [0.05, 0.01] {
        let mesh = tessellate_solid(topo, solid, deflection).unwrap();
        assert_eq!(
            boundary_edge_count(&mesh),
            0,
            "{context}: open mesh at {deflection}"
        );
        assert_eq!(
            non_manifold_edge_count(&mesh),
            0,
            "{context}: non-manifold mesh at {deflection}"
        );
    }
    let volume = solid_volume(topo, solid, 0.01).unwrap();
    assert!(
        (volume - expected).abs() <= 1e-9 * expected,
        "{context}: volume {volume}, expected {expected}"
    );
    let tori = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Torus(_)))
        .count();
    assert_eq!(tori, 1, "{context}: one torus band");
}

/// Probes round the rounded rim, across every split point: the sharp
/// corner 0.05 in from both faces is gone, the boss 1.5 in and 0.3 down
/// stays, nothing stands above the rim.
fn assert_round_probes(topo: &Topology, solid: SolidId, part: Part, context: &str) {
    for step in 0..24 {
        let theta = f64::from(step) * TAU / 24.0 + 0.01;
        let gone = at(part, R - 0.05, theta, H - 0.05);
        let stays = at(part, R - 1.5, theta, H - 0.3);
        let above = at(part, R - 1.5, theta, H + 0.1);
        assert_eq!(classify(topo, solid, gone), Outside, "{context}: {gone:?}");
        assert_eq!(classify(topo, solid, stays), Inside, "{context}: {stays:?}");
        assert_eq!(
            classify(topo, solid, above),
            Outside,
            "{context}: {above:?}"
        );
    }
}

/// The cross-hole is still open through the boss: its axis is void across
/// the whole boss, the wall either side of it, under it and over it is
/// material.
fn assert_hole_kept(topo: &Topology, solid: SolidId, part: Part, context: &str) {
    for x in [-7.5, -4.0, 0.0, 4.0, 7.5] {
        let void = Point3::new(part.axis.0 + x, part.axis.1, HOLE_Z);
        assert_eq!(classify(topo, solid, void), Outside, "{context}: {void:?}");
        for dz in [-1.2, 1.2] {
            let wall = Point3::new(part.axis.0 + x, part.axis.1, HOLE_Z + dz);
            assert_eq!(classify(topo, solid, wall), Inside, "{context}: {wall:?}");
        }
    }
}

/// The refusal every rim round that reaches the hole must give: a cliff on
/// the boss wall at the rim, the available radius the hole's clearance (1,
/// from the hole's carrier hull a hair under), the topology untouched.
fn assert_cliff(
    topo: &Topology,
    before: &str,
    rim: &[EdgeId],
    radius: f64,
    clearance: (f64, f64),
    error: &OperationsError,
    context: &str,
) {
    let OperationsError::Blend(BlendError::CliffEncountered {
        edge,
        face,
        requested_radius,
        available_radius,
        margin_only,
    }) = error
    else {
        panic!("{context}: expected a blend cliff, got {error}");
    };
    assert!(rim.contains(edge), "{context}: cliff at {edge:?}");
    assert!(
        matches!(topo.face(*face).unwrap().surface(), FaceSurface::Cylinder(c)
            if (c.radius() - R).abs() < 1e-9),
        "{context}: the cliff names the boss wall"
    );
    assert!(
        (requested_radius - radius).abs() < 1e-12,
        "{context}: {requested_radius}"
    );
    assert!(
        (clearance.0..=clearance.1).contains(available_radius),
        "{context}: available radius {available_radius}"
    );
    assert!(!margin_only, "{context}");
    assert_eq!(blend_failure_code(error), "cliff-encountered", "{context}");
    assert!(
        image(topo) == before,
        "{context}: the refusal changed the arena"
    );
}

/// The issue's rounds, and larger: refused with a typed cliff through every
/// fillet entry point, the arena as it was. The chamfer of the rim already
/// refused and still does, the arena as it was.
#[test]
fn a_rim_round_into_the_cross_hole_is_refused() {
    let mut topo = Topology::new();
    let sharp = ISSUE.build(&mut topo);
    let rim = rim_at(&topo, sharp, H);
    assert_eq!(rim.len(), 4, "the fuse splits the rim in four");
    let wall_holds_rim_in_outer_wire = solid_faces(&topo, sharp).unwrap().into_iter().any(|f| {
        let face = topo.face(f).unwrap();
        matches!(face.surface(), FaceSurface::Cylinder(c) if (c.radius() - R).abs() < 1e-9)
            && topo
                .wire(face.outer_wire())
                .unwrap()
                .edges()
                .iter()
                .any(|use_| rim.contains(&use_.edge()))
    });
    assert!(
        wall_holds_rim_in_outer_wire,
        "the rim is in the wall's outer wire"
    );
    let before = image(&topo);
    let clearance = (HOLE_R - 1e-6, HOLE_R + 1e-6);

    for radius in [1.0, 1.1, 1.5, 2.0] {
        let context = format!("fillet_cascade {radius}");
        let error = fillet_cascade(&mut topo, sharp, &rim, radius)
            .err()
            .expect("refused");
        assert_cliff(&topo, &before, &rim, radius, clearance, &error, &context);
    }
    // One arc chains round the whole rim, so it is refused alike.
    for arc in &rim {
        let error = fillet_cascade(&mut topo, sharp, &[*arc], 1.5)
            .err()
            .expect("refused");
        assert_cliff(&topo, &before, &rim, 1.5, clearance, &error, "one arc");
    }
    let error = fillet_v2(&mut topo, sharp, &rim, 1.5)
        .err()
        .expect("refused");
    assert_cliff(&topo, &before, &rim, 1.5, clearance, &error, "fillet_v2");
    let error = fillet_cascade_with_context(&mut topo, sharp, &rim, 1.5, &OperationContext::new())
        .err()
        .expect("refused");
    assert_cliff(&topo, &before, &rim, 1.5, clearance, &error, "with context");
    let sets = [(rim[..2].to_vec(), 1.5), (rim[2..].to_vec(), 1.6)];
    let error = fillet_cascade_radii(&mut topo, sharp, &sets)
        .err()
        .expect("refused");
    assert!(
        matches!(
            error,
            OperationsError::Blend(BlendError::CliffEncountered { .. })
        ),
        "radii: {error}"
    );
    assert!(
        image(&topo) == before,
        "radii: the refusal changed the arena"
    );

    for setback in [0.5, 1.5] {
        assert!(
            chamfer_v2(&mut topo, sharp, &rim, setback, setback).is_err(),
            "chamfer {setback} built"
        );
        assert!(
            image(&topo) == before,
            "chamfer {setback} changed the arena"
        );
    }
}

/// Rounds that stay above the hole build, keep the hole open and close:
/// the holed part's volume less the round's closed form.
#[test]
fn a_rim_round_clear_of_the_cross_hole_keeps_it() {
    for radius in [0.25, 0.5, 0.9] {
        let context = format!("fillet {radius}");
        let mut topo = Topology::new();
        let sharp = ISSUE.build(&mut topo);
        let rim = rim_at(&topo, sharp, H);
        let holed = solid_volume(&topo, sharp, 0.01).unwrap();
        // The hole takes a little under two radius-1 cylinders' worth out of
        // the boss (it runs 2 × 8 through it, its ends curved by the wall).
        let drilled = ISSUE.hole_free_volume() - holed;
        assert!(
            drilled > PI * HOLE_R * HOLE_R * (2.0 * R - 0.2) && drilled < PI * 2.0 * R,
            "{context}: the hole took {drilled}"
        );
        let result = fillet_cascade(&mut topo, sharp, &rim, radius)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        assert!(!result.is_partial, "{context}: {:?}", result.failed);
        assert_sound(&topo, result.solid, holed - round_removes(radius), &context);
        assert_hole_kept(&topo, result.solid, ISSUE, &context);
        assert_round_probes(&topo, result.solid, ISSUE, &context);
    }
}

/// The part without the hole: the R1.5 round the hole refuses builds, one
/// torus all round, against its closed form.
#[test]
fn the_hole_free_rim_still_rounds() {
    let part = Part {
        hole: false,
        ..ISSUE
    };
    let mut topo = Topology::new();
    let sharp = part.build(&mut topo);
    let rim = rim_at(&topo, sharp, H);
    assert_eq!(rim.len(), 4);
    let result = fillet_cascade(&mut topo, sharp, &rim, 1.5).unwrap();
    assert!(!result.is_partial);
    let expected = part.hole_free_volume() - round_removes(1.5);
    assert_sound(&topo, result.solid, expected, "hole-free 1.5");
    assert_round_probes(&topo, result.solid, part, "hole-free 1.5");
}

/// The boss turned before the fuse: the seam and the rim's split points
/// move (the rim comes in three arcs), and the hole still refuses the round
/// that reaches it and keeps the one that does not.
#[test]
fn a_turned_boss_reads_the_hole_alike() {
    let part = Part {
        turn: -0.4,
        ..ISSUE
    };
    let mut topo = Topology::new();
    let sharp = part.build(&mut topo);
    let rim = rim_at(&topo, sharp, H);
    assert_eq!(rim.len(), 3, "the turned boss's rim arcs");
    let before = image(&topo);
    let error = fillet_cascade(&mut topo, sharp, &rim, 1.5)
        .err()
        .expect("refused");
    assert_cliff(
        &topo,
        &before,
        &rim,
        1.5,
        (HOLE_R - 1e-6, HOLE_R + 1e-6),
        &error,
        "turned 1.5",
    );

    let holed = solid_volume(&topo, sharp, 0.01).unwrap();
    let result = fillet_cascade(&mut topo, sharp, &rim, 0.5).unwrap();
    assert!(!result.is_partial);
    assert_sound(
        &topo,
        result.solid,
        holed - round_removes(0.5),
        "turned 0.5",
    );
    assert_hole_kept(&topo, result.solid, part, "turned 0.5");
    assert_round_probes(&topo, result.solid, part, "turned 0.5");
}

/// A lone boss drilled the same way: its rim is one closed circle, which the
/// closed-rim rebuild takes, and the hole refuses and keeps alike.
#[test]
fn an_unsplit_rim_reads_the_hole_alike() {
    let axis = (WIDTH / 2.0, DEPTH);
    let lone = |topo: &mut Topology| {
        let boss = make_cylinder(topo, R, H).unwrap();
        transform_solid(topo, boss, &Mat4::translation(axis.0, axis.1, 0.0)).unwrap();
        drill(topo, boss, axis)
    };
    let mut topo = Topology::new();
    let sharp = lone(&mut topo);
    let rim = rim_at(&topo, sharp, H);
    assert_eq!(rim.len(), 1, "one closed rim");
    let before = image(&topo);
    let error = fillet_cascade(&mut topo, sharp, &rim, 1.5)
        .err()
        .expect("refused");
    assert_cliff(
        &topo,
        &before,
        &rim,
        1.5,
        (HOLE_R - 1e-6, HOLE_R + 1e-6),
        &error,
        "lone 1.5",
    );

    let holed = solid_volume(&topo, sharp, 0.01).unwrap();
    let result = fillet_cascade(&mut topo, sharp, &rim, 0.5).unwrap();
    assert!(!result.is_partial);
    let part = Part {
        hole: true,
        ..ISSUE
    };
    assert_sound(&topo, result.solid, holed - round_removes(0.5), "lone 0.5");
    assert_hole_kept(&topo, result.solid, part, "lone 0.5");
    assert_round_probes(&topo, result.solid, part, "lone 0.5");
}

/// The boss on the block's corner: the unified wall carries the rim in an
/// inner wire (#2126's rebuild). Its round still builds, and a boss 1 above
/// the block, whose round would reach below the block top where the wall is
/// not exposed all round, is refused with a cliff at that clearance, the
/// arena as it was.
#[test]
fn an_inner_wire_rim_keeps_its_band_check() {
    let corner = Part {
        axis: (WIDTH, DEPTH),
        hole: false,
        ..ISSUE
    };
    let mut topo = Topology::new();
    let sharp = corner.build(&mut topo);
    let rim = rim_at(&topo, sharp, H);
    assert!(rim.len() > 1, "the fuse splits the rim");
    let in_inner_wire = solid_faces(&topo, sharp).unwrap().into_iter().any(|f| {
        let face = topo.face(f).unwrap();
        face.inner_wires().iter().any(|&w| {
            topo.wire(w)
                .unwrap()
                .edges()
                .iter()
                .any(|use_| rim.contains(&use_.edge()))
        })
    });
    assert!(in_inner_wire, "the corner rim lies in an inner wire");
    let result = fillet_cascade(&mut topo, sharp, &rim, 1.5).unwrap();
    assert!(!result.is_partial);
    let expected = corner.hole_free_volume() - round_removes(1.5);
    assert_sound(&topo, result.solid, expected, "corner 1.5");

    let low = Part {
        height: TOP + 1.0,
        ..corner
    };
    let mut topo = Topology::new();
    let sharp = low.build(&mut topo);
    let rim = rim_at(&topo, sharp, low.height);
    let before = image(&topo);
    let error = fillet_cascade(&mut topo, sharp, &rim, 1.5)
        .err()
        .expect("refused");
    assert_cliff(
        &topo,
        &before,
        &rim,
        1.5,
        (1.0 - 1e-9, 1.0 + 1e-9),
        &error,
        "low corner",
    );
}

/// Rounds a hair short of the hole's clearance (1): the band check reads the
/// hole's edges on their trimmed curves to well within the tolerance, so
/// they build, keep the hole and close, while R1 itself (the band touching
/// the hole) is refused above.
#[test]
fn a_round_just_short_of_the_hole_builds() {
    for radius in [0.9999, 0.99999] {
        let context = format!("fillet {radius}");
        let mut topo = Topology::new();
        let sharp = ISSUE.build(&mut topo);
        let rim = rim_at(&topo, sharp, H);
        let holed = solid_volume(&topo, sharp, 0.01).unwrap();
        let result = fillet_cascade(&mut topo, sharp, &rim, radius)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        assert!(!result.is_partial, "{context}: {:?}", result.failed);
        assert_sound(&topo, result.solid, holed - round_removes(radius), &context);
        assert_hole_kept(&topo, result.solid, ISSUE, &context);
        assert_round_probes(&topo, result.solid, ISSUE, &context);
    }
}

/// The issue's part turned upside down: the boss hangs under the block, its
/// rim at the bottom and its wall running up from it, so the band lies on
/// the other side of the rim along the axis. The rounds that reach the hole
/// are refused at the same clearance, the arena as it was. (Rounds of this
/// turned rim that clear the hole, and of the turned hole-free part, build
/// with open meshes on `main` as well: a separate defect, so the turned
/// side's builds are held on the lone boss below.)
#[test]
fn a_hanging_boss_reads_the_hole_from_below() {
    let mut topo = Topology::new();
    let sharp = ISSUE.build(&mut topo);
    transform_solid(&mut topo, sharp, &Mat4::rotation_x(PI)).unwrap();
    let rim = rim_at(&topo, sharp, -H);
    assert_eq!(rim.len(), 4, "the turned part's rim arcs");
    let before = image(&topo);
    for radius in [1.0, 1.5] {
        let error = fillet_cascade(&mut topo, sharp, &rim, radius)
            .err()
            .expect("refused");
        let context = format!("hanging {radius}");
        assert_cliff(
            &topo,
            &before,
            &rim,
            radius,
            (HOLE_R - 1e-6, HOLE_R + 1e-6),
            &error,
            &context,
        );
    }
}

/// A lone boss drilled 1 above its bottom rim: the wall runs up from the
/// rim, the other way along the axis from the top rim's. The rounds that
/// reach the hole are refused at its clearance; those that clear it, a hair
/// short included, build, keep the hole and close.
#[test]
fn a_bottom_rim_reads_the_hole_above_it() {
    let axis = (WIDTH / 2.0, DEPTH);
    let z = 2.0 * HOLE_R;
    let lone = |topo: &mut Topology| {
        let boss = make_cylinder(topo, R, H).unwrap();
        transform_solid(topo, boss, &Mat4::translation(axis.0, axis.1, 0.0)).unwrap();
        let hole = make_cylinder(topo, HOLE_R, 4.0 * R).unwrap();
        transform_solid(topo, hole, &Mat4::rotation_y(FRAC_PI_2)).unwrap();
        transform_solid(topo, hole, &Mat4::translation(axis.0 - 2.0 * R, axis.1, z)).unwrap();
        boolean(topo, BooleanOp::Cut, boss, hole).unwrap()
    };
    let mut topo = Topology::new();
    let sharp = lone(&mut topo);
    let rim = rim_at(&topo, sharp, 0.0);
    assert_eq!(rim.len(), 1, "one closed rim");
    let before = image(&topo);
    for radius in [1.0, 1.5] {
        let error = fillet_cascade(&mut topo, sharp, &rim, radius)
            .err()
            .expect("refused");
        let context = format!("bottom {radius}");
        assert_cliff(
            &topo,
            &before,
            &rim,
            radius,
            (HOLE_R - 1e-6, HOLE_R + 1e-6),
            &error,
            &context,
        );
    }
    for radius in [0.5, 0.99999] {
        let context = format!("bottom {radius}");
        let mut topo = Topology::new();
        let sharp = lone(&mut topo);
        let rim = rim_at(&topo, sharp, 0.0);
        let holed = solid_volume(&topo, sharp, 0.01).unwrap();
        let result = fillet_cascade(&mut topo, sharp, &rim, radius)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        assert!(!result.is_partial, "{context}");
        assert_sound(&topo, result.solid, holed - round_removes(radius), &context);
        for x in [-7.5, 0.0, 7.5] {
            let void = Point3::new(axis.0 + x, axis.1, z);
            assert_eq!(classify(&topo, result.solid, void), Outside, "{context}");
            let wall = Point3::new(axis.0 + x, axis.1, z + 1.2);
            assert_eq!(classify(&topo, result.solid, wall), Inside, "{context}");
        }
        for step in 0..24 {
            let theta = f64::from(step) * TAU / 24.0 + 0.01;
            let part = ISSUE;
            let gone = at(part, R - 0.05, theta, 0.05);
            let stays = at(part, R - 1.5, theta, 0.3);
            assert_eq!(classify(&topo, result.solid, gone), Outside, "{context}");
            assert_eq!(classify(&topo, result.solid, stays), Inside, "{context}");
            // 1.5 in from the wall at the hole's axis height plus 0.3: in the
            // hole where it crosses, material elsewhere round the boss.
            let level = at(part, R - 1.5, theta, z + 0.3);
            let from_hole = ((R - 1.5) * theta.sin()).hypot(0.3);
            if from_hole < HOLE_R - 0.05 {
                assert_eq!(classify(&topo, result.solid, level), Outside, "{context}");
            } else if from_hole > HOLE_R + 0.05 {
                assert_eq!(classify(&topo, result.solid, level), Inside, "{context}");
            }
        }
    }
}

/// Every NURBS edge of the boss wall (the hole's two rims) moved onto a
/// carrier that runs on past the edge's end, up over the boss's rim, with
/// the edge's trim, and so the edge itself, as it was. The band check reads
/// the edge, not its carrier: the R0.5 round still builds round the hole,
/// and the R1.5 round is refused at the hole's clearance.
#[test]
fn a_hole_rim_on_a_longer_carrier_is_read_on_its_trim() {
    let mut topo = Topology::new();
    let sharp = ISSUE.build(&mut topo);
    let extended = extend_wall_carriers(&mut topo, sharp, 1.0, 3.0);
    assert!(extended >= 2, "the hole's rims on the wall: {extended}");
    let rim = rim_at(&topo, sharp, H);
    let before = image(&topo);
    let error = fillet_cascade(&mut topo, sharp, &rim, 1.5)
        .err()
        .expect("refused");
    assert_cliff(
        &topo,
        &before,
        &rim,
        1.5,
        (HOLE_R - 1e-6, HOLE_R + 1e-6),
        &error,
        "longer carrier 1.5",
    );

    let holed = solid_volume(&topo, sharp, 0.01).unwrap();
    let result = fillet_cascade(&mut topo, sharp, &rim, 0.5)
        .unwrap_or_else(|error| panic!("longer carrier 0.5 refused: {error}"));
    assert!(!result.is_partial);
    assert_sound(
        &topo,
        result.solid,
        holed - round_removes(0.5),
        "longer carrier 0.5",
    );
    assert_hole_kept(&topo, result.solid, ISSUE, "longer carrier 0.5");
    assert_round_probes(&topo, result.solid, ISSUE, "longer carrier 0.5");
}

#[test]
fn a_hole_rim_on_a_carrier_running_on_a_hair_is_read_on_its_trim() {
    // The carrier climbs 3 past the trim over a span 5e-13 wide: far
    // narrower than the trim's reading once cut at, and never read now.
    // The round that fits is checked first, so a refusal above cannot
    // hide one here.
    let mut topo = Topology::new();
    let sharp = ISSUE.build(&mut topo);
    let extended = extend_wall_carriers(&mut topo, sharp, 5e-13, 3.0);
    assert!(extended >= 2, "the hole's rims on the wall: {extended}");
    let rim = rim_at(&topo, sharp, H);
    let holed = solid_volume(&topo, sharp, 0.01).unwrap();
    for radius in [0.5, 0.99999] {
        let mut scratch = topo.clone();
        let result = fillet_cascade(&mut scratch, sharp, &rim, radius)
            .unwrap_or_else(|error| panic!("hair carrier {radius} refused: {error}"));
        assert!(!result.is_partial);
        let context = format!("hair carrier {radius}");
        assert_sound(
            &scratch,
            result.solid,
            holed - round_removes(radius),
            &context,
        );
        assert_hole_kept(&scratch, result.solid, ISSUE, &context);
        assert_round_probes(&scratch, result.solid, ISSUE, &context);
    }

    for radius in [1.0, 1.5] {
        let before = image(&topo);
        let error = fillet_cascade(&mut topo, sharp, &rim, radius)
            .err()
            .expect("refused");
        assert_cliff(
            &topo,
            &before,
            &rim,
            radius,
            (HOLE_R - 1e-6, HOLE_R + 1e-6),
            &error,
            &format!("hair carrier {radius}"),
        );
    }
}

/// Moves every NURBS edge of the boss wall onto a carrier with one more
/// Bézier span, `span` wide in parameter, past its end, climbing `rise`
/// above the end: the curve over the edge's trim, and the trim, are
/// unchanged. Returns how many edges.
fn extend_wall_carriers(topo: &mut Topology, solid: SolidId, span: f64, rise: f64) -> usize {
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_math::vec::Vec3;

    let wall = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| {
            matches!(topo.face(f).unwrap().surface(), FaceSurface::Cylinder(c)
                if (c.radius() - R).abs() < 1e-9)
        })
        .unwrap();
    let face = topo.face(wall).unwrap();
    let mut edges: Vec<EdgeId> = Vec::new();
    for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
        for use_ in topo.wire(wire).unwrap().edges() {
            if !edges.contains(&use_.edge())
                && matches!(
                    topo.edge(use_.edge()).unwrap().curve(),
                    EdgeCurve::NurbsCurve(_)
                )
            {
                edges.push(use_.edge());
            }
        }
    }
    for &id in &edges {
        let edge = topo.edge(id).unwrap();
        let trim = edge.strict_domain().unwrap();
        let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
            unreachable!()
        };
        let p = curve.degree();
        let knots = curve.knots();
        let end = knots[knots.len() - 1];
        assert!(
            knots[knots.len() - p - 1..]
                .iter()
                .all(|&k| (k - end).abs() == 0.0),
            "a clamped carrier"
        );
        let mut new_knots = knots[..knots.len() - 1].to_vec();
        new_knots.extend(std::iter::repeat_n(end + span, p + 1));
        assert!(end + span > end, "the span is wider than the end's spacing");
        let mut points = curve.control_points().to_vec();
        let last = points[points.len() - 1];
        points.extend((1..=p).map(|j| last + Vec3::new(0.0, 0.0, rise * j as f64 / p as f64)));
        let mut weights = curve.weights().to_vec();
        weights.extend(std::iter::repeat_n(1.0, p));
        let longer = NurbsCurve::new(p, new_knots, points, weights).unwrap();
        for t in [trim.0, 0.5 * (trim.0 + trim.1), trim.1] {
            assert!(
                (longer.evaluate(t) - curve.evaluate(t)).length() < 1e-12,
                "the edge's curve is unchanged at {t}"
            );
        }
        assert!(
            longer.domain().1 > trim.0.max(trim.1),
            "the carrier runs on"
        );
        let edge = topo.edge_mut(id).unwrap();
        edge.set_curve(EdgeCurve::NurbsCurve(longer));
        edge.set_trim(Some(trim));
    }
    edges.len()
}
