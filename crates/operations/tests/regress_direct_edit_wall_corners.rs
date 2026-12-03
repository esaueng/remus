//! Direct edits that move a hidden block corner across a boss wall.
//!
//! A block fused with a vertical boss near one of its corners absorbs that
//! corner: the block's two faces stop where they meet the wall, and the
//! vertical edge where they met lies inside the boss. Shrinking the boss,
//! or moving one of those faces, can bring the corner back out. The result
//! then needs a corner edge the source does not have, and the
//! topology-preserving rebuild instead cuts the corner's material away (a
//! sliver between the two faces and the wall) while still validating clean.
//! A face move can also carry the absorbed corner, and with it the block's
//! hidden face, out of the boss altogether, so the boss detaches (or only
//! touches) while a seam chamfer is stretched into a bridge to it.
//!
//! Each of these must refuse as a typed `limit` and leave the source
//! unchanged; the neighbours just short of the event build and match the
//! closed-form union of the block and the disc exactly, with material on
//! both sides of the restored geometry.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::RefusalKind;
use remus_operations::blend_ops::{chamfer_v2, planar_chamfer_with_origins};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::{solid_bounding_box, solid_volume};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::{move_faces, resize_cylindrical_face};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{solid_edges, solid_entity_counts, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// A block `[x0, x1] × [y0, y1] × [0, top]` and a boss of `radius` about
/// the vertical line through `center`, standing from `z = 0` to `height`.
#[derive(Clone, Copy, Debug)]
struct Part {
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
    top: f64,
    center: [f64; 2],
    radius: f64,
    height: f64,
}

/// A block face by its outward normal.
#[derive(Clone, Copy, Debug)]
enum Side {
    XMin,
    YMin,
    YMax,
}

impl Part {
    fn build(self, topo: &mut Topology) -> SolidId {
        let block = make_box(topo, self.x1 - self.x0, self.y1 - self.y0, self.top).unwrap();
        transform_solid(topo, block, &Mat4::translation(self.x0, self.y0, 0.0)).unwrap();
        let boss = make_cylinder(topo, self.radius, self.height).unwrap();
        transform_solid(
            topo,
            boss,
            &Mat4::translation(self.center[0], self.center[1], 0.0),
        )
        .unwrap();
        let fused = fuse_solids(topo, &[block, boss]).unwrap();
        unify_faces_checked(topo, fused).unwrap();
        fused
    }

    /// The part with `side` moved by `distance` along its outward normal.
    fn moved(mut self, side: Side, distance: f64) -> Self {
        match side {
            Side::XMin => self.x0 -= distance,
            Side::YMin => self.y0 -= distance,
            Side::YMax => self.y1 += distance,
        }
        self
    }

    const fn with_radius(mut self, radius: f64) -> Self {
        self.radius = radius;
        self
    }

    /// Area of the disc inside the block's rectangle, which must hold at
    /// most one of its corners inside the disc and meet the disc only near
    /// that corner (`[x0, x1]` and `[y0, y1]` each reach past the disc on
    /// the side away from it).
    fn overlap_area(self) -> f64 {
        let [cx, cy] = self.center;
        let r = self.radius;
        // The disc's area with `x ≥ a` and `y ≥ b` in the frame of its centre,
        // mirrored so the block's quadrant faces up and right.
        let (a, flip_x) = if self.x1 >= cx + r {
            (self.x0 - cx, false)
        } else {
            (cx - self.x1, true)
        };
        let (b, flip_y) = if self.y1 >= cy + r {
            (self.y0 - cy, false)
        } else {
            (cy - self.y1, true)
        };
        assert!(
            (flip_x && self.x0 <= cx - r || !flip_x && self.x1 >= cx + r)
                && (flip_y && self.y0 <= cy - r || !flip_y && self.y1 >= cy + r),
            "the closed form covers one corner only: {self:?}"
        );
        quadrant_area(r, a, b)
    }

    /// Exact volume of the block ∪ boss.
    fn volume(self) -> f64 {
        let block = (self.x1 - self.x0) * (self.y1 - self.y0);
        let disc = PI * self.radius * self.radius;
        let low = self.top.min(self.height);
        let section = block + disc - self.overlap_area();
        section * low
            + if self.height > self.top {
                disc * (self.height - self.top)
            } else {
                block * (self.top - self.height)
            }
    }
}

/// `∫ √(R² − x²) dx`.
fn half_chord_integral(radius: f64, x: f64) -> f64 {
    let x = x.clamp(-radius, radius);
    0.5 * x.mul_add(
        radius.mul_add(radius, -x * x).max(0.0).sqrt(),
        radius * radius * (x / radius).asin(),
    )
}

/// Area of the disc of `radius` about the origin with `x ≥ a` and `y ≥ b`.
fn quadrant_area(radius: f64, a: f64, b: f64) -> f64 {
    // ∫ over x ∈ [a, R] of the chord's length above y = b. Split where y = b meets the circle: inside |x| < √(R² − b²) the chord
    // is cut by y = b, outside it lies wholly above (b < 0) or below (b > 0).
    let edge = radius.mul_add(radius, -b * b).max(0.0).sqrt();
    let lo = a.max(-radius);
    if b >= radius {
        return 0.0;
    }
    let cut_lo = lo.max(-edge);
    let cut_hi = edge.max(cut_lo);
    let mut area = half_chord_integral(radius, cut_hi)
        - half_chord_integral(radius, cut_lo)
        - b * (cut_hi - cut_lo);
    if b < 0.0 {
        // Beyond the cut the whole chord counts.
        for (from, to) in [(lo, -edge), (edge.max(lo), radius)] {
            if to > from {
                area += 2.0 * (half_chord_integral(radius, to) - half_chord_integral(radius, from));
            }
        }
    }
    area
}

fn boss_wall(topo: &Topology, solid: SolidId, part: Part) -> FaceId {
    let walls: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(cylinder)
                    if (cylinder.radius() - part.radius).abs() < 1e-9
                        && (cylinder.origin().x() - part.center[0])
                            .hypot(cylinder.origin().y() - part.center[1]) < 1e-9)
        })
        .collect();
    assert_eq!(walls.len(), 1, "one boss wall at r{}", part.radius);
    walls[0]
}

fn block_faces(topo: &Topology, solid: SolidId, part: Part, side: Side) -> Vec<FaceId> {
    let (axis, sign, offset) = match side {
        Side::XMin => (0, -1.0, part.x0),
        Side::YMin => (1, -1.0, part.y0),
        Side::YMax => (1, 1.0, part.y1),
    };
    let faces: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            let data = topo.face(face).unwrap();
            let FaceSurface::Plane { normal, d } = data.surface() else {
                return false;
            };
            let flip = if data.is_reversed() { -1.0 } else { 1.0 };
            let unit = normal.normalize().unwrap() * flip;
            unit.0[axis] * sign > 1.0 - 1e-9
                && (flip * d / normal.length() - sign * offset).abs() < 1e-9
        })
        .collect();
    assert!(!faces.is_empty(), "block face {side:?} of {part:?}");
    faces
}

/// The body's volume, counts and validity, for "unchanged" comparisons.
fn fingerprint(topo: &Topology, solid: SolidId) -> (f64, [usize; 3]) {
    let (faces, edges, vertices) = solid_entity_counts(topo, solid).unwrap();
    (
        solid_volume(topo, solid, 1e-3).unwrap(),
        [faces, edges, vertices],
    )
}

fn assert_refusal(result: Result<SolidId, OperationsError>, kind: RefusalKind, context: &str) {
    match result {
        Ok(_) => panic!("{context}: built a body; expected a typed {kind:?}"),
        Err(error) => assert_eq!(error.refusal_kind(), kind, "{context}: {error}"),
    }
}

/// `edit` refuses as `kind` and leaves `solid` as it was.
fn assert_refuses_unchanged(
    topo: &mut Topology,
    solid: SolidId,
    edit: impl FnOnce(&mut Topology) -> Result<SolidId, OperationsError>,
    kind: RefusalKind,
    context: &str,
) {
    let before = fingerprint(topo, solid);
    assert_refusal(edit(topo), kind, context);
    let after = fingerprint(topo, solid);
    assert_eq!(after.1, before.1, "{context}: source counts changed");
    assert!(
        (after.0 - before.0).abs() <= 1e-9 * before.0,
        "{context}: source volume {} -> {}",
        before.0,
        after.0
    );
    assert_eq!(
        validate_solid(topo, solid).unwrap().error_count(),
        0,
        "{context}: source no longer validates"
    );
}

/// The built `result` is the exact union `expected`, and `inside` points
/// (material the rebuilt corner must keep) classify inside.
fn assert_exact(
    topo: &Topology,
    result: SolidId,
    expected: Part,
    inside: &[[f64; 3]],
    context: &str,
) {
    let report = validate_solid(topo, result).unwrap();
    assert_eq!(report.error_count(), 0, "{context}: {report:?}");
    let volume = solid_volume(topo, result, 1e-3).unwrap();
    let exact = expected.volume();
    assert!(
        (volume - exact).abs() <= 1e-9 * exact,
        "{context}: volume {volume}, closed form {exact}, difference {}",
        volume - exact
    );
    for &[x, y, z] in inside {
        assert_eq!(
            classify_point(
                topo,
                result,
                Point3::new(x, y, z),
                &ClassifyOptions::default()
            )
            .unwrap(),
            PointClassification::Inside,
            "{context}: ({x}, {y}, {z})"
        );
    }
}

// ---- Boss resize -------------------------------------------------------

/// The reported part: the block's corner `(64, 0)` lies 5.35 from the
/// boss axis, inside the r8.5 boss, on two side planes off the axis
/// (`x = 64` at 4.25, `y = 0` at 3.25).
const CORNER_BOSS: Part = Part {
    x0: 0.0,
    x1: 64.0,
    y0: 0.0,
    y1: 36.0,
    top: 21.0,
    center: [59.75, 3.25],
    radius: 8.5,
    height: 34.0,
};

/// `√(4.25² + 3.25²)`.
fn corner_radius() -> f64 {
    4.25_f64.hypot(3.25)
}

#[test]
fn shrinking_a_boss_past_its_absorbed_block_corner_refuses() {
    for radius in [5.0, corner_radius() - 0.05, corner_radius() - 1e-4] {
        let mut topo = Topology::new();
        let solid = CORNER_BOSS.build(&mut topo);
        let wall = boss_wall(&topo, solid, CORNER_BOSS);
        assert_refuses_unchanged(
            &mut topo,
            solid,
            |topo| resize_cylindrical_face(topo, solid, wall, radius),
            RefusalKind::Limit,
            &format!("r8.5 -> r{radius}"),
        );
    }
}

#[test]
fn shrinking_a_boss_short_of_its_absorbed_block_corner_is_exact() {
    for radius in [corner_radius() + 0.05, 7.0, 10.0] {
        let context = format!("r8.5 -> r{radius}");
        let mut topo = Topology::new();
        let solid = CORNER_BOSS.build(&mut topo);
        assert!(
            (fingerprint(&topo, solid).0 - CORNER_BOSS.volume()).abs()
                <= 1e-9 * CORNER_BOSS.volume(),
            "source volume"
        );
        let wall = boss_wall(&topo, solid, CORNER_BOSS);
        let resized = resize_cylindrical_face(&mut topo, solid, wall, radius)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        // Block material right beside the corner.
        assert_exact(
            &topo,
            resized,
            CORNER_BOSS.with_radius(radius),
            &[[63.9, 0.1, 10.0], [63.5, 0.5, 20.0]],
            &context,
        );
    }
}

/// The boss stands inside the block near a corner it does not reach: it
/// pokes out through `x = 64` and through `y = 0` as two separate bumps, the
/// corner `(64, 0)` 4.85 from its axis. Growing past the corner swallows it:
/// the sweep's clearance check refuses (the corner is a source edge outside
/// the old wall), and the plain resize's boolean rung builds the block fused
/// with the new boss.
#[test]
fn growing_a_boss_over_a_block_corner_between_its_bumps_is_exact() {
    let part = Part {
        center: [60.0, 2.75],
        radius: 4.5,
        ..CORNER_BOSS
    };
    let corner = 4.0_f64.hypot(2.75);
    let mut topo = Topology::new();
    let solid = part.build(&mut topo);
    let walls: Vec<_> = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
        .collect();
    assert_eq!(walls.len(), 1);
    // Points that tell the part from its mirror image about the boss axis's
    // `x = 60`: block material at the far end, air past the block's right
    // side, and the boss above the block and below `y = 0`.
    let source_inside = [
        [1.0, 18.0, 10.0],
        [63.9, 0.1, 10.0],
        [60.0, 2.75, 30.0],
        [60.0, -1.5, 10.0],
        [64.3, 2.75, 10.0],
    ];
    let source_outside = [[70.0, 18.0, 10.0], [63.5, 30.0, 25.0], [65.0, 2.75, 30.0]];
    let source = source_geometry(&topo, solid);
    assert_probes(&topo, solid, &source_inside, &source_outside, "source");
    for radius in [corner + 0.05, 6.0] {
        let context = format!("r4.5 -> r{radius}");
        let before = fingerprint(&topo, solid);
        let resized = resize_cylindrical_face(&mut topo, solid, walls[0], radius)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        assert_eq!(fingerprint(&topo, solid), before, "{context}: source");
        assert_eq!(
            source_geometry(&topo, solid),
            source,
            "{context}: source box"
        );
        assert_probes(
            &topo,
            solid,
            &source_inside,
            &source_outside,
            &format!("{context}: source"),
        );
        // Block material at the swallowed corner, and on the axis.
        assert_exact(
            &topo,
            resized,
            part.with_radius(radius),
            &[[63.9, 0.1, 10.0], [60.0, 2.75, 10.0]],
            &context,
        );
        // The same probes on the result, which a mirror image fails.
        assert_probes(
            &topo,
            resized,
            &[
                [1.0, 18.0, 10.0],
                [60.0, 2.85 - radius, 10.0],
                [59.9 + radius, 2.75, 30.0],
            ],
            &[
                [70.0, 18.0, 10.0],
                [63.5, 30.0, 25.0],
                [60.0, 2.85 + radius, 30.0],
                [59.9 - radius, 2.75, 30.0],
            ],
            &context,
        );
    }
}

/// The body's bounding box corners, for "unchanged" comparisons by
/// geometry.
fn source_geometry(topo: &Topology, solid: SolidId) -> [[f64; 3]; 2] {
    let aabb = solid_bounding_box(topo, solid).unwrap();
    [
        [aabb.min.x(), aabb.min.y(), aabb.min.z()],
        [aabb.max.x(), aabb.max.y(), aabb.max.z()],
    ]
}

/// `inside` points classify inside `solid`, `outside` points outside.
fn assert_probes(
    topo: &Topology,
    solid: SolidId,
    inside: &[[f64; 3]],
    outside: &[[f64; 3]],
    context: &str,
) {
    for (points, expected) in [
        (inside, PointClassification::Inside),
        (outside, PointClassification::Outside),
    ] {
        for &[x, y, z] in points {
            assert_eq!(
                classify_point(
                    topo,
                    solid,
                    Point3::new(x, y, z),
                    &ClassifyOptions::default()
                )
                .unwrap(),
                expected,
                "{context}: ({x}, {y}, {z})"
            );
        }
    }
}

// ---- Block face moves --------------------------------------------------

/// The block's front face passes through the boss axis, and the corner
/// `(0, 0)` lies 6.5 from it inside the r14 boss.
const FRONT_BOSS: Part = Part {
    x0: 0.0,
    x1: 48.0,
    y0: 0.0,
    y1: 44.0,
    top: 29.5,
    center: [6.5, 0.0],
    radius: 14.0,
    height: 29.5,
};

#[test]
fn moving_a_side_face_until_the_corner_leaves_the_boss_refuses() {
    // The corner (0, y) leaves the r14 disc at |y| = √(14² − 6.5²) = 12.40.
    for distance in [-13.0, -12.45, 12.45, 13.0] {
        let mut topo = Topology::new();
        let solid = FRONT_BOSS.build(&mut topo);
        let faces = block_faces(&topo, solid, FRONT_BOSS, Side::YMin);
        assert_refuses_unchanged(
            &mut topo,
            solid,
            |topo| move_faces(topo, solid, &faces, distance),
            RefusalKind::Limit,
            &format!("y_min by {distance}"),
        );
    }
}

#[test]
fn moving_a_side_face_short_of_the_boss_rim_is_exact() {
    for distance in [-12.35, -6.0, 6.0, 12.35] {
        let context = format!("y_min by {distance}");
        let mut topo = Topology::new();
        let solid = FRONT_BOSS.build(&mut topo);
        let faces = block_faces(&topo, solid, FRONT_BOSS, Side::YMin);
        let moved = move_faces(&mut topo, solid, &faces, distance)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        let expected = FRONT_BOSS.moved(Side::YMin, distance);
        assert_exact(
            &topo,
            moved,
            expected,
            &[[0.1, expected.y0 + 0.1, 15.0]],
            &context,
        );
    }
}

/// The block's front face through the boss axis moved outward until the
/// corner `(37.5, 3.75)` lies 7.0045 from the axis, just outside the r7
/// boss: the edited body missed a 3.6e-4 mm³ sliver (generator seed 549).
const SLIVER_BOSS: Part = Part {
    x0: 2.0,
    x1: 37.5,
    y0: 9.5,
    y1: 66.0,
    top: 17.0,
    center: [33.5, 9.5],
    radius: 7.0,
    height: 17.0,
};

#[test]
fn a_corner_just_outside_the_boss_refuses() {
    let mut topo = Topology::new();
    let solid = SLIVER_BOSS.build(&mut topo);
    let faces = block_faces(&topo, solid, SLIVER_BOSS, Side::YMin);
    assert_refuses_unchanged(
        &mut topo,
        solid,
        |topo| move_faces(topo, solid, &faces, 5.75),
        RefusalKind::Limit,
        "y_min by 5.75",
    );
}

#[test]
fn a_corner_just_inside_the_boss_is_exact() {
    // (37.5, 9.5 − 5.7) lies √(4² + 5.7²) = 6.9635 from the axis.
    let mut topo = Topology::new();
    let solid = SLIVER_BOSS.build(&mut topo);
    let faces = block_faces(&topo, solid, SLIVER_BOSS, Side::YMin);
    let moved = move_faces(&mut topo, solid, &faces, 5.7).unwrap();
    let expected = SLIVER_BOSS.moved(Side::YMin, 5.7);
    assert_exact(
        &topo,
        moved,
        expected,
        &[[37.45, 3.85, 8.0]],
        "y_min by 5.7",
    );
}

/// The boss wall is tangent to the block's right face `x = 61.5` at the
/// block corner `(61.5, 7)`; moving the back face outward leaves that
/// corner outside the boss.
#[test]
fn moving_a_face_off_a_tangent_corner_refuses() {
    let part = Part {
        x0: -16.0,
        x1: 61.5,
        y0: -37.0,
        y1: 7.0,
        top: 21.0,
        center: [49.5, 7.0],
        radius: 12.0,
        height: 28.5,
    };
    let mut topo = Topology::new();
    let solid = part.build(&mut topo);
    let faces = block_faces(&topo, solid, part, Side::YMax);
    assert_refuses_unchanged(
        &mut topo,
        solid,
        |topo| move_faces(topo, solid, &faces, 4.5),
        RefusalKind::Limit,
        "y_max by 4.5",
    );
}

// ---- Detaching bosses --------------------------------------------------

/// An r10 boss overhanging the block's left face `x = 0` (axis 4 outside
/// it) with the block's front face at `y = 2`, their corner 8.94 from the
/// axis.
const OVERHANG_BOSS: Part = Part {
    x0: 0.0,
    x1: 43.0,
    y0: 2.0,
    y1: 34.0,
    top: 18.0,
    center: [-4.0, 10.0],
    radius: 10.0,
    height: 18.0,
};

/// Chamfer the boss's vertical seams with the block, as the editor does:
/// the planar bevel, then the walking chamfer.
fn chamfer_seams(topo: &mut Topology, solid: SolidId, part: Part, distance: f64) -> SolidId {
    let seams: Vec<_> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            let radial = |p: Point3| (p.x() - part.center[0]).hypot(p.y() - part.center[1]);
            matches!(data.curve(), EdgeCurve::Line)
                && (a.x() - b.x()).abs() < 1e-9
                && (a.y() - b.y()).abs() < 1e-9
                && (radial(a) - part.radius).abs() < 1e-6
        })
        .collect();
    assert_eq!(seams.len(), 2, "two boss seams");
    let snapshot = topo.clone();
    if let Ok((result, _)) = planar_chamfer_with_origins(topo, solid, &seams, distance)
        && validate_solid(topo, result).unwrap().error_count() == 0
    {
        return result;
    }
    topo.restore_preserving_handle_slots(&snapshot);
    chamfer_v2(topo, solid, &seams, distance, distance)
        .unwrap()
        .solid
}

#[test]
fn moving_a_face_until_the_boss_detaches_refuses() {
    // At x = 7 the plane passes the boss's right extreme x = 6.
    // Without the chamfer the boss wall's side lies on the moved face, whose
    // edge with it can no longer be rebuilt: that refusal stands.
    for (chamfer, distance, kind) in [
        (Some(1.0), -7.0, RefusalKind::Limit),
        (Some(1.0), -4.0, RefusalKind::Limit),
        (None, -7.0, RefusalKind::Unproven),
        (None, -4.0, RefusalKind::Limit),
    ] {
        let mut topo = Topology::new();
        let mut solid = OVERHANG_BOSS.build(&mut topo);
        if let Some(size) = chamfer {
            solid = chamfer_seams(&mut topo, solid, OVERHANG_BOSS, size);
        }
        let faces = block_faces(&topo, solid, OVERHANG_BOSS, Side::XMin);
        assert_refuses_unchanged(
            &mut topo,
            solid,
            |topo| move_faces(topo, solid, &faces, distance),
            kind,
            &format!("chamfer {chamfer:?}: x_min by {distance}"),
        );
    }
}

#[test]
fn moving_a_face_short_of_the_hidden_corner_is_exact() {
    // The corner (x, 2) leaves the disc at x = 2; at x = 1.5 it lies 9.71
    // from the axis.
    let mut topo = Topology::new();
    let solid = OVERHANG_BOSS.build(&mut topo);
    let faces = block_faces(&topo, solid, OVERHANG_BOSS, Side::XMin);
    let moved = move_faces(&mut topo, solid, &faces, -1.5).unwrap();
    let expected = OVERHANG_BOSS.moved(Side::XMin, -1.5);
    assert_exact(&topo, moved, expected, &[[1.6, 2.1, 9.0]], "x_min by -1.5");
}

/// The back face moved in until the r15 boss only touches it (generator
/// seed 251): the boss stands on the face's line `y = 49.75`.
#[test]
fn moving_a_face_until_the_boss_only_touches_refuses() {
    let part = Part {
        x0: 0.0,
        x1: 53.0,
        y0: 0.0,
        y1: 71.0,
        top: 21.0,
        center: [0.0, 64.75],
        radius: 15.0,
        height: 21.0,
    };
    let mut topo = Topology::new();
    let solid = part.build(&mut topo);
    let faces = block_faces(&topo, solid, part, Side::YMax);
    assert_refuses_unchanged(
        &mut topo,
        solid,
        |topo| move_faces(topo, solid, &faces, -21.25),
        RefusalKind::Limit,
        "y_max by -21.25",
    );
}

/// The boss wall is tangent to the block's left face at the block corner
/// `(11.5, 74)` (generator seed 762). Moving that face inward puts the
/// corner inside the boss, which is how the source already reads it (the
/// corner is a vertex of the wall), so the move still builds.
#[test]
fn moving_a_tangent_corner_into_the_boss_is_exact() {
    let part = Part {
        x0: 11.5,
        x1: 46.0,
        y0: 12.5,
        y1: 74.0,
        top: 13.0,
        center: [18.75, 74.0],
        radius: 7.25,
        height: 25.0,
    };
    for distance in [-0.75, -3.5] {
        let context = format!("x_min by {distance}");
        let mut topo = Topology::new();
        let solid = part.build(&mut topo);
        let faces = block_faces(&topo, solid, part, Side::XMin);
        let moved = move_faces(&mut topo, solid, &faces, distance)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        let expected = part.moved(Side::XMin, distance);
        assert_exact(
            &topo,
            moved,
            expected,
            &[[expected.x0 + 0.1, 73.9, 6.0]],
            &context,
        );
    }
}

// ---- Review reproducers ------------------------------------------------

/// The chamfered overhang boss with its left face re-limited to the drafted
/// plane `x = z/10000` (review finding 1), its chamfer supports and every
/// other face kept: the face's top edge moves `0.0018` along the top and
/// the chamfer plane, its bottom edge stays. Moved in by 7 the face lies at
/// `x ≥ 7`, past the boss's right extreme `x = 6`, so the boss detaches;
/// the certificate must read a face whose normal is not exactly across the
/// axis rather than skip it.
fn drafted_overhang(topo: &mut Topology) -> (SolidId, FaceId) {
    drafted(topo, OVERHANG_BOSS, 1.0, 1e-4)
}

/// `part` with its seams chamfered by `chamfer` and its left face re-limited
/// to the plane `x = slope · z`, every other face kept.
fn drafted(topo: &mut Topology, part: Part, chamfer: f64, slope: f64) -> (SolidId, FaceId) {
    let mut solid = part.build(topo);
    solid = chamfer_seams(topo, solid, part, chamfer);
    let left = block_faces(topo, solid, part, Side::XMin);
    assert_eq!(left.len(), 1, "one left face");
    let face = left[0];
    let top = part.top;
    // Each top vertex slides along the line where its other two faces meet.
    for vertex in remus_topology::explorer::face_vertices(topo, face).unwrap() {
        let point = topo.vertex(vertex).unwrap().point();
        if (point.z() - top).abs() > 1e-9 * top {
            continue;
        }
        let x = slope * top;
        let other = solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .find(|&candidate| {
                candidate != face
                    && remus_topology::explorer::face_vertices(topo, candidate)
                        .unwrap()
                        .contains(&vertex)
                    && matches!(topo.face(candidate).unwrap().surface(),
                        FaceSurface::Plane { normal, .. } if normal.z().abs() < 1e-9)
            })
            .expect("the vertex's vertical neighbour");
        let FaceSurface::Plane { normal, d } = *topo.face(other).unwrap().surface() else {
            unreachable!()
        };
        // normal · (x, y, top) = d.
        let y = normal.z().mul_add(-top, normal.x().mul_add(-x, d)) / normal.y();
        topo.vertex_mut(vertex)
            .unwrap()
            .set_point(Point3::new(x, y, top));
    }
    let FaceSurface::Plane { normal, .. } = *topo.face(face).unwrap().surface() else {
        unreachable!()
    };
    let sign = normal.x().signum();
    topo.face_mut(face)
        .unwrap()
        .set_surface(FaceSurface::Plane {
            normal: remus_math::vec::Vec3::new(sign, 0.0, -sign * slope),
            d: 0.0,
        });
    let report = validate_solid(topo, solid).unwrap();
    assert_eq!(report.error_count(), 0, "drafted source: {report:?}");
    (solid, face)
}

#[test]
fn a_slightly_drafted_face_moved_until_the_boss_detaches_refuses() {
    for distance in [-7.0, -4.0] {
        let mut topo = Topology::new();
        let (solid, face) = drafted_overhang(&mut topo);
        assert_refuses_unchanged(
            &mut topo,
            solid,
            |topo| move_faces(topo, solid, &[face], distance),
            RefusalKind::Limit,
            &format!("drafted x_min by {distance}"),
        );
    }
}

/// The chamfered overhang boss scaled by 100 across the axis and only
/// 0.0001 tall, its left face on the plane `x = 10⁶ · z` (review re-check):
/// the face's unit normal is within `5e-13` of the axis, but it is no rim.
/// Moved in by 0.0007 it lies at `x ≥ 700`, past the boss's right extreme
/// `x = 600`, so the boss detaches.
#[test]
fn a_steeply_drafted_face_moved_until_the_boss_detaches_refuses() {
    let part = Part {
        x0: 0.0,
        x1: 4300.0,
        y0: 200.0,
        y1: 3400.0,
        top: 1e-4,
        center: [-400.0, 1000.0],
        radius: 1000.0,
        height: 1e-4,
    };
    let mut topo = Topology::new();
    let (solid, face) = drafted(&mut topo, part, 100.0, 1e6);
    let FaceSurface::Plane { normal, .. } = *topo.face(face).unwrap().surface() else {
        unreachable!()
    };
    let axial = normal.normalize().unwrap().z().abs();
    assert!(
        axial > 1.0 - 1e-12 && axial < 1.0,
        "the face's normal is within the angular tolerance of the axis: {axial}"
    );
    assert_refuses_unchanged(
        &mut topo,
        solid,
        |topo| move_faces(topo, solid, &[face], -7e-4),
        // Read as a side plane its line drifts by 100 over the height, and
        // at every height (`x ∈ [700, 800]`) it is past the boss: a limit.
        RefusalKind::Limit,
        "steeply drafted x_min by -0.0007",
    );
}

/// An r6 boss over `z ∈ [0, 10]` fused with two plates whose ends are buried
/// in it: `[0, 12] × [4, 4.2] × [0, 5]` and `[−3.2, −3] × [0, 12] × [4, 10]`
/// (review finding 3), shrunk to r4.8 with both ends still buried.
fn two_plates(topo: &mut Topology, first_from: f64) -> SolidId {
    let boss = make_cylinder(topo, 6.0, 10.0).unwrap();
    let first = make_box(topo, 12.0 - first_from, 0.2, 5.0).unwrap();
    transform_solid(topo, first, &Mat4::translation(first_from, 4.0, 0.0)).unwrap();
    let second = make_box(topo, 0.2, 12.0, 6.0).unwrap();
    transform_solid(topo, second, &Mat4::translation(-3.2, 0.0, 4.0)).unwrap();
    let fused = fuse_solids(topo, &[boss, first, second]).unwrap();
    unify_faces_checked(topo, fused).unwrap();
    fused
}

/// The planes `x = −3.2` and `y = 4.2` cross 5.28 from the axis, inside the
/// swept band, but no cap joins the plates beside the wall: the crossing is
/// no proven block corner. Nor is it proven absent, since the same B-rep is
/// an L-shaped body whose first arm runs on to `x = −3.2` inside the boss,
/// and that body's corner would come out: the two sources match face for
/// face and in volume while their shrunk bodies differ. So the shrink may
/// only refuse as unproven, never as a limit (the certificate's own reading
/// of these planes is pinned by `only_a_convex_block_corner_is_a_limit` in
/// `remus-offset`). Through this route the rebuild's trim-branch guard
/// refuses first, as it does on `main`.
#[test]
fn plates_whose_planes_cross_inside_the_boss_refuse_as_unproven() {
    let mut topo = Topology::new();
    let solid = two_plates(&mut topo, 0.0);
    let part = Part {
        x0: 0.0,
        x1: 0.0,
        y0: 0.0,
        y1: 0.0,
        top: 0.0,
        center: [0.0, 0.0],
        radius: 6.0,
        height: 10.0,
    };
    let wall = boss_wall(&topo, solid, part);
    assert_refuses_unchanged(
        &mut topo,
        solid,
        |topo| resize_cylindrical_face(topo, solid, wall, 4.8),
        RefusalKind::Unproven,
        "two plates, r6 -> r4.8",
    );

    // The L-shaped body: the same source, a different answer.
    let mut other = Topology::new();
    let l_shaped = two_plates(&mut other, -3.2);
    let (volume, counts) = fingerprint(&topo, solid);
    let (l_volume, l_counts) = fingerprint(&other, l_shaped);
    assert_eq!(counts, l_counts, "the two sources share their topology");
    assert!(
        (volume - l_volume).abs() <= 1e-9 * volume,
        "the two sources share their volume: {volume} and {l_volume}"
    );
    let shrunk = |topo: &mut Topology, first_from: f64| {
        let boss = make_cylinder(topo, 4.8, 10.0).unwrap();
        let first = make_box(topo, 12.0 - first_from, 0.2, 5.0).unwrap();
        transform_solid(topo, first, &Mat4::translation(first_from, 4.0, 0.0)).unwrap();
        let second = make_box(topo, 0.2, 12.0, 6.0).unwrap();
        transform_solid(topo, second, &Mat4::translation(-3.2, 0.0, 4.0)).unwrap();
        let fused = fuse_solids(topo, &[boss, first, second]).unwrap();
        solid_volume(topo, fused, 1e-3).unwrap()
    };
    let mut twins = Topology::new();
    let plates_twin = shrunk(&mut twins, 0.0);
    let l_twin = shrunk(&mut twins, -3.2);
    assert!(
        l_twin - plates_twin > 1e-3,
        "the shrunk bodies differ: plates {plates_twin}, L {l_twin}"
    );
}
