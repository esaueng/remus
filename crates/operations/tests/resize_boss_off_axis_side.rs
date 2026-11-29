//! Resizing a boss wall whose side lies on a block face off the boss's axis.
//!
//! A block stands with a corner near the axis of a taller boss sharing its
//! bottom. When the block's faces pass through the axis, the boss wall's sides
//! lie on planes through it and slide radially as the wall is resized. Once a
//! face is moved off the axis (the OpenZCAD part behind this test had its
//! front face offset 10 mm), the wall's side on it is a plane parallel to the
//! axis at that distance, and the side has to slide along the plane instead.
//! The partial-wall certificate only admitted planes through the axis, so
//! every diameter of that boss was refused, sharp or rounded.
//!
//! The oracle is closed form: the part's section below the block top is the
//! block's rectangle and the disc, less the disc's corner inside the block.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::resize_cylindrical_face;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const BOTTOM: f64 = -12.0;
const TOP: f64 = 22.5;
const BOSS_TOP: f64 = 44.0;
const RIGHT: f64 = 62.0;
const BACK: f64 = 46.0;

/// Where the block's left and front faces stand.
#[derive(Clone, Copy, Debug)]
struct Layout {
    left: f64,
    front: f64,
}

fn part(topo: &mut Topology, radius: f64, layout: Layout) -> SolidId {
    let boss = make_cylinder(topo, radius, BOSS_TOP - BOTTOM).unwrap();
    transform_solid(topo, boss, &Mat4::translation(0.0, 0.0, BOTTOM)).unwrap();
    let block = make_box(topo, RIGHT - layout.left, BACK - layout.front, TOP - BOTTOM).unwrap();
    transform_solid(
        topo,
        block,
        &Mat4::translation(layout.left, layout.front, BOTTOM),
    )
    .unwrap();
    let fused = fuse_solids(topo, &[boss, block]).unwrap();
    unify_faces_checked(topo, fused).unwrap();
    fused
}

/// `∫ √(R² − x²) dx`.
fn half_chord_integral(radius: f64, x: f64) -> f64 {
    0.5 * x.mul_add(
        radius.mul_add(radius, -x * x).max(0.0).sqrt(),
        radius * radius * (x / radius).clamp(-1.0, 1.0).asin(),
    )
}

/// Area of the disc of `radius` about the origin with `x ≥ a` and `y ≥ b`,
/// for a corner `(a, b)` inside the disc.
fn disc_corner_area(radius: f64, a: f64, b: f64) -> f64 {
    let edge = radius.mul_add(radius, -b * b).sqrt();
    // Above `y = b` the disc spans `√(R² − x²) − b` up to `x = √(R² − b²)`;
    // a corner below the centre also keeps the disc's whole height past it.
    let above = half_chord_integral(radius, edge) - half_chord_integral(radius, a) - b * (edge - a);
    if b >= 0.0 {
        above
    } else {
        above + 2.0 * (half_chord_integral(radius, radius) - half_chord_integral(radius, edge))
    }
}

fn expected_volume(radius: f64, layout: Layout) -> f64 {
    let block = (RIGHT - layout.left) * (BACK - layout.front);
    let disc = PI * radius * radius;
    let section = block + disc - disc_corner_area(radius, layout.left, layout.front);
    section * (TOP - BOTTOM) + disc * (BOSS_TOP - TOP)
}

fn boss_wall(topo: &Topology, solid: SolidId, radius: f64) -> FaceId {
    let walls: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(cylinder)
                    if (cylinder.radius() - radius).abs() < 1e-9
                        && cylinder.origin().x().hypot(cylinder.origin().y()) < 1e-9)
        })
        .collect();
    assert_eq!(walls.len(), 1, "one boss wall at r{radius}");
    walls[0]
}

fn assert_resizes(layout: Layout, from: f64, to: f64) {
    let context = format!("{layout:?}: r{from} -> r{to}");
    let mut topo = Topology::new();
    let solid = part(&mut topo, from, layout);
    let before = solid_volume(&topo, solid, 0.01).unwrap();
    let expected_before = expected_volume(from, layout);
    assert!(
        (before - expected_before).abs() <= 1e-9 * expected_before,
        "{context}: source volume {before}, closed form {expected_before}"
    );
    let faces = solid_faces(&topo, solid).unwrap().len();
    let wall = boss_wall(&topo, solid, from);
    let resized = resize_cylindrical_face(&mut topo, solid, wall, to)
        .unwrap_or_else(|error| panic!("{context} refused: {error}"));

    let report = validate_solid(&topo, resized).unwrap();
    assert_eq!(report.error_count(), 0, "{context}: {report:?}");
    assert_eq!(
        solid_faces(&topo, resized).unwrap().len(),
        faces,
        "{context}"
    );
    boss_wall(&topo, resized, to);
    let actual = solid_volume(&topo, resized, 0.01).unwrap();
    let expected = expected_volume(to, layout);
    assert!(
        (actual - expected).abs() <= 1e-9 * expected,
        "{context}: volume {actual}, closed form {expected}"
    );
    // The source is untouched.
    assert!((solid_volume(&topo, solid, 0.01).unwrap() - before).abs() <= 1e-9 * before);
}

/// The reported layout: the front face moved 10 mm off the boss axis.
/// Shrinking and growing both slide the seam along the front face.
#[test]
fn a_boss_resizes_with_its_front_side_off_the_axis() {
    let layout = Layout {
        left: 0.0,
        front: -10.0,
    };
    for to in [27.0, 35.0, 12.0] {
        assert_resizes(layout, 31.0, to);
    }
}

/// Both sides off the axis, the corner in front of it and behind it.
#[test]
fn a_boss_resizes_with_both_sides_off_the_axis() {
    for (left, front) in [(-5.0, -10.0), (4.0, 7.0)] {
        let layout = Layout { left, front };
        for to in [26.0, 34.0] {
            assert_resizes(layout, 31.0, to);
        }
    }
}

/// A wall shrunk to within the front face's distance from its axis would
/// leave that face: the resize refuses and the part is unchanged.
#[test]
fn a_boss_shrunk_past_its_side_plane_refuses() {
    let layout = Layout {
        left: 0.0,
        front: -10.0,
    };
    let mut topo = Topology::new();
    let solid = part(&mut topo, 31.0, layout);
    let before = solid_volume(&topo, solid, 0.01).unwrap();
    let wall = boss_wall(&topo, solid, 31.0);
    for to in [10.0, 9.0] {
        let error = resize_cylindrical_face(&mut topo, solid, wall, to)
            .expect_err("a wall that no longer meets its side plane");
        assert!(
            error.to_string().contains("no longer cuts its side plane"),
            "r{to}: {error}"
        );
    }
    assert!((solid_volume(&topo, solid, 0.01).unwrap() - before).abs() <= 1e-9 * before);
    assert_eq!(validate_solid(&topo, solid).unwrap().error_count(), 0);
}

/// An r6 boss of height 10 with two thin plates at right angles: A along
/// `x` at `y ∈ [4, 4.2]`, `z ∈ [0, 5]`, and B along `y` at `x ∈ [3, 3.2]`,
/// `z ∈ [b, 10]`. Where their heights overlap (or, at `b = 5`, touch) they
/// meet at about r5.1, inside the boss, so the plates' faces stop at its
/// wall.
fn crossing_plates(topo: &mut Topology, radius: f64, b: f64) -> SolidId {
    let boss = make_cylinder(topo, radius, 10.0).unwrap();
    let along_x = make_box(topo, 12.0, 0.2, 5.0).unwrap();
    transform_solid(topo, along_x, &Mat4::translation(0.0, 4.0, 0.0)).unwrap();
    let along_y = make_box(topo, 0.2, 12.0, 10.0 - b).unwrap();
    transform_solid(topo, along_y, &Mat4::translation(3.0, 0.0, b)).unwrap();
    let fused = fuse_solids(topo, &[boss, along_x, along_y]).unwrap();
    unify_faces_checked(topo, fused).unwrap();
    fused
}

/// Shrinking the boss below where the plates meet would bring them out of
/// the wall into each other: the plates' faces slide along their own planes
/// and their swept strips cross. Plates sharing heights would cross; plates
/// whose heights only touch would lay A's top on B's bottom. The resize
/// refuses and the part is unchanged. Review reproducers.
#[test]
fn attachments_that_would_cross_as_the_wall_shrinks_refuse() {
    for b in [4.0, 5.0] {
        let mut topo = Topology::new();
        let solid = crossing_plates(&mut topo, 6.0, b);
        let before = solid_volume(&topo, solid, 0.01).unwrap();
        let wall = boss_wall(&topo, solid, 6.0);
        let error = resize_cylindrical_face(&mut topo, solid, wall, 4.8)
            .expect_err("plates that would meet outside the wall");
        assert!(
            error.to_string().contains("would cross as they slide"),
            "B from z = {b}: {error}"
        );
        assert!((solid_volume(&topo, solid, 0.01).unwrap() - before).abs() <= 1e-9 * before);
        assert_eq!(validate_solid(&topo, solid).unwrap().error_count(), 0);
    }
}

fn edges_where(
    topo: &Topology,
    solid: SolidId,
    keep: impl Fn([f64; 3], [f64; 3]) -> bool,
) -> Vec<remus_topology::edge::EdgeId> {
    remus_topology::explorer::solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let edge = topo.edge(edge).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            keep([a.x(), a.y(), a.z()], [b.x(), b.y(), b.z()])
        })
        .collect()
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

/// The reported part: the block's front face 10 mm off the boss axis, R2 on
/// the boss's seams with the front and left faces, its arc with the block
/// top and the top edges running into it, R1 on every other edge (the
/// boss's top rim and its foot ring, past half a turn, included).
fn rounded_part(topo: &mut Topology, radius: f64) -> SolidId {
    let front = -10.0;
    let sharp = part(topo, radius, Layout { left: 0.0, front });
    let seam_x = radius.mul_add(radius, -front * front).sqrt();
    let r2 = edges_where(topo, sharp, |a, b| {
        let both = |f: &dyn Fn([f64; 3]) -> bool| f(a) && f(b);
        let up_to_top = a[2].max(b[2]) <= TOP + 1e-6;
        (up_to_top
            && (both(&|p| near(p[0], seam_x) && near(p[1], front))
                || both(&|p| near(p[0], 0.0) && near(p[1], radius))))
            || both(&|p| near(p[2], TOP) && near(p[0].hypot(p[1]), radius))
            || both(&|p| near(p[2], TOP) && near(p[1], front))
            || both(&|p| near(p[2], TOP) && near(p[0], 0.0))
    });
    assert!(r2.len() >= 5, "R2 edges: {}", r2.len());
    let rounded = remus_operations::blend_ops::fillet_cascade(topo, sharp, &r2, 2.0)
        .unwrap()
        .solid;
    let r1 = edges_where(topo, rounded, |a, b| {
        let both = |f: &dyn Fn([f64; 3]) -> bool| f(a) && f(b);
        both(&|p| near(p[2], BOTTOM))
            || both(&|p| near(p[2], BOSS_TOP))
            || both(&|p| near(p[0], RIGHT) && (near(p[1], front) || near(p[1], BACK)))
            || both(&|p| near(p[0], 0.0) && near(p[1], BACK))
            || both(&|p| near(p[0], RIGHT) && near(p[2], TOP))
            || both(&|p| near(p[1], BACK) && near(p[2], TOP))
    });
    remus_operations::blend_ops::fillet_cascade(topo, rounded, &r1, 1.0)
        .unwrap()
        .solid
}

/// The boss of the reported rounded part, Ø62 set to Ø54 and Ø66: the
/// rounds come off, the sharp wall slides along the front face, and the
/// rounds go back on. The part matches the one built at that diameter.
#[test]
fn the_rounded_part_resizes_through_its_blend_group() {
    for to in [27.0, 33.0] {
        let context = format!("r31 -> r{to}");
        let mut topo = Topology::new();
        let solid = rounded_part(&mut topo, 31.0);
        let faces = solid_faces(&topo, solid).unwrap().len();
        let wall = boss_wall(&topo, solid, 31.0);
        let resized = resize_cylindrical_face(&mut topo, solid, wall, to)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        assert_eq!(
            validate_solid(&topo, resized).unwrap().error_count(),
            0,
            "{context}"
        );
        assert_eq!(
            solid_faces(&topo, resized).unwrap().len(),
            faces,
            "{context}"
        );
        boss_wall(&topo, resized, to);

        let mut reference_topo = Topology::new();
        let reference = rounded_part(&mut reference_topo, to);
        let expected = solid_volume(&reference_topo, reference, 0.01).unwrap();
        let actual = solid_volume(&topo, resized, 0.01).unwrap();
        assert!(
            (actual - expected).abs() <= 1e-6 * expected,
            "{context}: volume {actual}, the part built there has {expected}"
        );
    }
}
