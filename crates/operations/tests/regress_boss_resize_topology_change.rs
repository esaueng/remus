//! Regression: boss-diameter resizes on a block whose result does not have
//! the source's topology, through the public `resize_cylindrical_face`.
//!
//! The partial-wall resize rebuilds the wall keeping every face, edge and
//! vertex (with its verify-after rung behind it), so it refused every resize
//! that changes the topology, though a part built fresh at the new radius
//! has a result. The edit-qualify generator counted them as gaps; one case
//! from each sub-cluster it found is here, at the generator's placement:
//!
//! - a boss tangent to a block side, which pinches the block's top and
//!   bottom into two faces each, shrinking off the side (seed 232, rung 0);
//! - a boss over a block corner it stands just outside, growing over it
//!   (seed 77, rung 3);
//! - a boss centred on one block side and tangent to another, growing past
//!   it (seed 246, rung 4);
//! - a boss centred on one block side growing past a second one, where the
//!   rebuild builds a body the boolean witness disagrees with (seed 470,
//!   rung 5).
//!
//! The second verify-after rung (`push_pull/wall_boolean.rs`) builds these
//! with the boolean engine and accepts them only when they match the edit's
//! reading point by point. Each result is checked against its closed-form
//! volume (the block plus the boss's footprint outside it, over the boss's
//! height), an exact plane and cylinder census, strict validation, a
//! watertight mesh and ray-cast probes. A shrink that would detach the boss
//! from its block (seed 299, rung 0, which the rung's boolean builds as two
//! lumps) still refuses and leaves the source as it was.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::resize_cylindrical_face;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// A block with its corner at `min` and a boss standing on the block's
/// bottom plane, fused and unified the way a fresh part is built.
fn block_with_boss(
    topo: &mut Topology,
    min: [f64; 2],
    size: [f64; 3],
    centre: [f64; 2],
    radius: f64,
    height: f64,
) -> SolidId {
    let block = make_box(topo, size[0], size[1], size[2]).unwrap();
    transform_solid(topo, block, &Mat4::translation(min[0], min[1], 0.0)).unwrap();
    let boss = make_cylinder(topo, radius, height).unwrap();
    transform_solid(topo, boss, &Mat4::translation(centre[0], centre[1], 0.0)).unwrap();
    let body = remus_operations::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
    remus_operations::heal::unify_faces_checked(topo, body).unwrap();
    body
}

/// The boss wall: the one cylindrical face of `radius`.
fn boss_wall(topo: &Topology, solid: SolidId, radius: f64) -> FaceId {
    let walls: Vec<FaceId> = explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(
                topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(cylinder) if (cylinder.radius() - radius).abs() < 1e-9
            )
        })
        .collect();
    assert_eq!(walls.len(), 1, "one boss wall of radius {radius}");
    walls[0]
}

/// The area of `{x ≥ a, y ≥ b, x² + y² ≤ r²}`, in closed form.
fn disc_quadrant(r: f64, a: f64, b: f64) -> f64 {
    // ∫ √(r² − x²) dx.
    let half = |x: f64| 0.5 * (x * (r * r - x * x).max(0.0).sqrt() + r * r * (x / r).asin());
    // ∫ over [x0, x1] of the chord length above `b`, which is
    // √(r² − x²) − max(b, −√(r² − x²)) where positive.
    let lo = a.clamp(-r, r);
    if b >= r || lo >= r {
        return 0.0;
    }
    if b <= -r {
        return 2.0 * (half(r) - half(lo));
    }
    let c = r.mul_add(r, -b * b).sqrt();
    let mut area = 0.0;
    // |x| < c: from b up to the circle.
    let (x0, x1) = (lo.max(-c), c);
    if x1 > x0 {
        area += half(x1) - half(x0) - b * (x1 - x0);
    }
    if b < 0.0 {
        // |x| ≥ c: the whole chord lies above b.
        for (x0, x1) in [(lo.max(-r), -c), (lo.max(c), r)] {
            if x1 > x0 {
                area += 2.0 * (half(x1) - half(x0));
            }
        }
    }
    area
}

/// `solid` is exact (a handful of plane and cylinder faces), strictly valid,
/// meshes watertight, has `volume`, and classifies `probes` as given.
fn assert_solid(
    topo: &Topology,
    solid: SolidId,
    volume: f64,
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    let faces = explorer::solid_faces(topo, solid).unwrap();
    assert!(
        faces.len() < 30
            && faces.iter().all(|&face| {
                matches!(
                    topo.face(face).unwrap().surface().type_tag(),
                    "plane" | "cylinder"
                )
            }),
        "{label}: {} faces, not an exact plane and cylinder result",
        faces.len()
    );
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(
        report.issues.is_empty(),
        "{label}: strict validation: {:?}",
        report.issues
    );
    let measured = remus_operations::measure::solid_volume(topo, solid, 1e-4).unwrap();
    assert!(
        (measured - volume).abs() <= 1e-9 * volume,
        "{label}: volume {measured}, expected {volume}"
    );
    let bounds = remus_operations::measure::solid_bounding_box(topo, solid).unwrap();
    let deflection = 1e-3 * (bounds.max - bounds.min).length();
    let mesh = remus_operations::tessellate::tessellate_solid(topo, solid, deflection).unwrap();
    assert!(
        remus_operations::tessellate::welded_mesh_quality(&mesh).is_watertight(),
        "{label}: mesh is not watertight"
    );
    let options = ClassifyOptions::default();
    for &([x, y, z], want) in probes {
        let got = classify_point(topo, solid, Point3::new(x, y, z), &options).unwrap();
        assert_eq!(got, want, "{label}: probe ({x}, {y}, {z})");
    }
}

/// A boss of `radius` at `centre` on a block at `min` of `size`, resized to
/// `new_radius`: the result has `volume` and `probes`, and a different
/// topology from the source.
#[allow(clippy::too_many_arguments)]
fn resize_case(
    min: [f64; 2],
    size: [f64; 3],
    centre: [f64; 2],
    (radius, height): (f64, f64),
    new_radius: f64,
    volume: f64,
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, min, size, centre, radius, height);
    let source_counts = explorer::solid_entity_counts(&topo, body).unwrap();
    let wall = boss_wall(&topo, body, radius);
    let resized = resize_cylindrical_face(&mut topo, body, wall, new_radius)
        .unwrap_or_else(|error| panic!("{label}: resize refused: {error}"));
    assert_ne!(
        explorer::solid_entity_counts(&topo, resized).unwrap(),
        source_counts,
        "{label}: the resize changes the topology"
    );
    boss_wall(&topo, resized, new_radius);
    assert_solid(&topo, resized, volume, probes, label);
}

use PointClassification::{Inside, Outside};

/// Seed 232, rung 0: a boss centred on the block's `x_max` side and tangent
/// to its `y_max` side shrinks from r7.25 to r4.25. Half the new disc stands
/// outside the block.
#[test]
fn tangent_boss_shrinks_off_the_side_it_touches() {
    let (r, h) = (4.25, 16.5);
    let volume = 63.5 * 79.5 * 16.5 + h * 0.5 * PI * r * r;
    resize_case(
        [25.5, -8.0],
        [63.5, 79.5, 16.5],
        [89.0, 64.25],
        (7.25, h),
        r,
        volume,
        &[
            // Inside the new boss, outside the block.
            ([91.0, 64.25, 8.0], Inside),
            // Inside the old boss only.
            ([95.0, 64.25, 8.0], Outside),
            ([90.0, 70.0, 8.0], Outside),
            // The block's corner region the old boss covered.
            ([88.5, 71.0, 8.0], Inside),
        ],
        "seed 232 rung 0",
    );
}

/// Seed 77, rung 3: a boss just outside the block's corner (by 0.024) and
/// tangent to its `y_min` side grows from r5.25 to r5.5 and swallows the
/// corner.
#[test]
fn growing_boss_swallows_the_block_corner_it_stands_outside() {
    let (centre, r, h): ([f64; 2], f64, f64) = ([-37.5, 30.25], 5.5, 30.0);
    let footprint = disc_quadrant(r, -37.0 - centre[0], 25.0 - centre[1]);
    let volume = h.mul_add(PI * r * r - footprint, 66.5 * 42.0 * 30.0);
    resize_case(
        [-37.0, 25.0],
        [66.5, 42.0, 30.0],
        centre,
        (5.25, h),
        r,
        volume,
        &[
            // Just outside the old corner, now inside the boss.
            ([-37.05, 24.95, 15.0], Inside),
            ([-42.6, 30.25, 15.0], Inside),
            ([-37.5, 24.6, 15.0], Outside),
            ([-20.0, 40.0, 15.0], Inside),
        ],
        "seed 77 rung 3",
    );
}

/// Seed 246, rung 4: a boss centred on the block's `x_max` side and tangent
/// to its `y_min` side, lower than the block, grows from r4.25 to r5 past
/// `y_min`.
#[test]
fn centred_boss_grows_past_the_side_it_touches() {
    let (centre, r, h): ([f64; 2], f64, f64) = ([32.5, -4.25], 5.0, 17.0);
    // The block's footprint about the centre is x ≤ 0, y ≥ −4.25; mirrored.
    let footprint = disc_quadrant(r, 0.0, -8.5 - centre[1]);
    let volume = h.mul_add(PI * r * r - footprint, 66.5 * 35.0 * 21.5);
    resize_case(
        [-34.0, -8.5],
        [66.5, 35.0, 21.5],
        centre,
        (4.25, h),
        r,
        volume,
        &[
            ([32.5, -9.0, 8.0], Inside),
            ([36.0, -4.25, 8.0], Inside),
            ([32.5, -9.0, 18.0], Outside),
            ([37.75, -4.25, 8.0], Outside),
        ],
        "seed 246 rung 4",
    );
}

/// Seed 470, rung 5: a boss centred on the block's `y_min` side grows from
/// r7.25 to r11 past its `x_max` side. The topology-preserving rebuild
/// builds a body 1e-3 off; the boolean construction is right.
#[test]
fn centred_boss_grows_past_a_second_side() {
    let (centre, r, h): ([f64; 2], f64, f64) = ([39.75, -36.5], 11.0, 32.5);
    // The block's footprint about the centre is x ≤ 7.25, y ≥ 0; mirrored.
    let footprint = disc_quadrant(r, -(47.0 - centre[0]), 0.0);
    let volume = h.mul_add(PI * r * r - footprint, 63.5 * 36.5 * 32.5);
    resize_case(
        [-16.5, -36.5],
        [63.5, 36.5, 32.5],
        centre,
        (7.25, h),
        r,
        volume,
        &[
            ([49.0, -36.0, 16.0], Inside),
            ([39.75, -47.0, 16.0], Inside),
            ([48.0, -26.0, 16.0], Outside),
            ([39.75, -48.0, 16.0], Outside),
        ],
        "seed 470 rung 5",
    );
}

/// Seed 299, rung 0: shrinking a boss over the block's corner from r13.5 to
/// r8 leaves it clear of the block (the corner is 9.30 from its axis). No
/// single solid has that shape; the resize refuses and leaves the source.
#[test]
fn shrink_that_detaches_the_boss_still_refuses() {
    let mut topo = Topology::new();
    let body = block_with_boss(
        &mut topo,
        [-28.5, 6.0],
        [49.5, 64.0, 27.0],
        [-36.0, 75.5],
        13.5,
        27.0,
    );
    let counts = explorer::solid_entity_counts(&topo, body).unwrap();
    let volume = remus_operations::measure::solid_volume(&topo, body, 1e-4).unwrap();
    let wall = boss_wall(&topo, body, 13.5);
    assert!(resize_cylindrical_face(&mut topo, body, wall, 8.0).is_err());
    assert_eq!(explorer::solid_entity_counts(&topo, body).unwrap(), counts);
    let after = remus_operations::measure::solid_volume(&topo, body, 1e-4).unwrap();
    assert!((after - volume).abs() <= 1e-12 * volume);
}

/// The closed-form footprint matches a direct quadrature.
#[test]
fn disc_quadrant_matches_quadrature() {
    let cases: [(f64, f64, f64); 6] = [
        (5.5, 0.5, -5.25),
        (5.0, 0.0, -4.25),
        (11.0, -7.25, 0.0),
        (3.0, -4.0, -4.0),
        (3.0, 1.0, 2.0),
        (3.0, -2.0, 1.5),
    ];
    for (r, a, b) in cases {
        // x = r sin θ from x = a keeps the integrand continuous.
        let start = (a / r).clamp(-1.0, 1.0).asin();
        let steps = 200_000;
        let dt = (0.5 * PI - start) / f64::from(steps);
        let mut quadrature = 0.0;
        for i in 0..steps {
            let theta = (f64::from(i) + 0.5).mul_add(dt, start);
            let g = r * theta.cos();
            quadrature += (g - b.max(-g)).max(0.0) * g * dt;
        }
        let closed = disc_quadrant(r, a, b);
        assert!(
            (closed - quadrature).abs() < 1e-8 * r * r,
            "r {r} a {a} b {b}: {closed} vs {quadrature}"
        );
    }
}

/// A 1 × 1 box feature of `height` with its base centred at `(x, y, z)`,
/// cut from (a pocket) or fused onto (a pad) `body`, and unified.
fn with_feature(
    topo: &mut Topology,
    body: SolidId,
    [x, y, z]: [f64; 3],
    height: f64,
    op: remus_operations::boolean::BooleanOp,
) -> SolidId {
    let feature = make_box(topo, 1.0, 1.0, height).unwrap();
    transform_solid(topo, feature, &Mat4::translation(x - 0.5, y - 0.5, z)).unwrap();
    let result = remus_operations::boolean::boolean(topo, op, body, feature).unwrap();
    remus_operations::heal::unify_faces_checked(topo, result).unwrap();
    result
}

/// Seed 246's part (a boss centred on the block's `x_max` side and tangent
/// to its `y_min` side, lower than the block) with a feature, and its boss
/// wall.
fn seed_246_with(
    topo: &mut Topology,
    base: [f64; 3],
    height: f64,
    op: remus_operations::boolean::BooleanOp,
) -> (SolidId, FaceId) {
    let body = block_with_boss(
        topo,
        [-34.0, -8.5],
        [66.5, 35.0, 21.5],
        [32.5, -4.25],
        4.25,
        17.0,
    );
    let body = with_feature(topo, body, base, height, op);
    let wall = boss_wall(topo, body, 4.25);
    (body, wall)
}

/// Seed 246 grown to r5 with a feature on the boss cap refuses `unproven`
/// and leaves the source as it was: the boolean construction would fill a
/// pocket or strip a pad there, so the rung does not run (review of #2076).
fn feature_on_the_cap_refuses(height: f64, op: remus_operations::boolean::BooleanOp, label: &str) {
    let mut topo = Topology::new();
    let base = if matches!(op, remus_operations::boolean::BooleanOp::Cut) {
        [34.5, -4.25, 17.0 - height]
    } else {
        [34.5, -4.25, 17.0]
    };
    let (body, wall) = seed_246_with(&mut topo, base, height, op);
    let counts = explorer::solid_entity_counts(&topo, body).unwrap();
    let volume = remus_operations::measure::solid_volume(&topo, body, 1e-4).unwrap();
    let error = resize_cylindrical_face(&mut topo, body, wall, 5.0)
        .expect_err(&format!("{label}: the resize must refuse"));
    assert_eq!(
        error.refusal_kind(),
        remus_operations::RefusalKind::Unproven,
        "{label}: {error}"
    );
    assert_eq!(
        explorer::solid_entity_counts(&topo, body).unwrap(),
        counts,
        "{label}"
    );
    let after = remus_operations::measure::solid_volume(&topo, body, 1e-4).unwrap();
    assert!(
        (after - volume).abs() <= 1e-12 * volume,
        "{label}: {after} vs {volume}"
    );
}

#[test]
fn a_pocket_in_the_boss_cap_refuses() {
    feature_on_the_cap_refuses(0.5, remus_operations::boolean::BooleanOp::Cut, "pocket");
}

#[test]
fn a_shallow_pad_on_the_boss_cap_refuses() {
    feature_on_the_cap_refuses(1e-4, remus_operations::boolean::BooleanOp::Fuse, "pad");
}

/// The same pocket and pad on the block's top, well clear of the boss, keep
/// the resize: the result is seed 246's at r5 less the pocket, or with the
/// pad.
#[test]
fn a_pocket_or_pad_clear_of_the_boss_keeps_the_resize() {
    use remus_operations::boolean::BooleanOp;
    let (centre, r, h): ([f64; 2], f64, f64) = ([32.5, -4.25], 5.0, 17.0);
    let footprint = disc_quadrant(r, 0.0, -8.5 - centre[1]);
    let base_volume = h.mul_add(PI * r * r - footprint, 66.5 * 35.0 * 21.5);
    for (base, height, op, change, label) in [
        (
            [0.0, 10.0, 21.0],
            0.5,
            BooleanOp::Cut,
            -0.5,
            "pocket clear of the boss",
        ),
        (
            [0.0, 10.0, 21.5],
            1e-4,
            BooleanOp::Fuse,
            1e-4,
            "pad clear of the boss",
        ),
    ] {
        let mut topo = Topology::new();
        let (body, wall) = seed_246_with(&mut topo, base, height, op);
        let resized = resize_cylindrical_face(&mut topo, body, wall, r)
            .unwrap_or_else(|error| panic!("{label}: resize refused: {error}"));
        assert_solid(
            &topo,
            resized,
            base_volume + change,
            &[([32.5, -9.0, 8.0], Inside), ([37.75, -4.25, 8.0], Outside)],
            label,
        );
    }
}

/// Seed 246's part with the box `[min, max]` cut from it (a flat, a
/// keyway or a corner of the boss), and its boss wall.
fn seed_246_cut(topo: &mut Topology, cuts: &[([f64; 3], [f64; 3])]) -> (SolidId, FaceId) {
    let mut body = block_with_boss(
        topo,
        [-34.0, -8.5],
        [66.5, 35.0, 21.5],
        [32.5, -4.25],
        4.25,
        17.0,
    );
    for &(min, max) in cuts {
        let tool = make_box(topo, max[0] - min[0], max[1] - min[1], max[2] - min[2]).unwrap();
        transform_solid(topo, tool, &Mat4::translation(min[0], min[1], min[2])).unwrap();
        body = remus_operations::boolean::boolean(
            topo,
            remus_operations::boolean::BooleanOp::Cut,
            body,
            tool,
        )
        .unwrap();
        remus_operations::heal::unify_faces_checked(topo, body).unwrap();
    }
    let wall = boss_wall(topo, body, 4.25);
    (body, wall)
}

/// Growing a boss whose wall is not a full turn of material beyond the
/// block refuses `unproven` with the source unchanged: the boolean rung
/// would fuse a full cylinder where the part has a flat, a keyway or a
/// second flat (re-check of #2076).
fn milled_boss_refuses(cuts: &[([f64; 3], [f64; 3])], label: &str) {
    let mut topo = Topology::new();
    let (body, wall) = seed_246_cut(&mut topo, cuts);
    let counts = explorer::solid_entity_counts(&topo, body).unwrap();
    let volume = remus_operations::measure::solid_volume(&topo, body, 1e-4).unwrap();
    let outcome = resize_cylindrical_face(&mut topo, body, wall, 5.0);
    let error = match outcome {
        Ok(resized) => {
            let built = remus_operations::measure::solid_volume(&topo, resized, 1e-4).unwrap();
            panic!("{label}: the resize built a body of volume {built} (source {volume})")
        }
        Err(error) => error,
    };
    assert_eq!(
        error.refusal_kind(),
        remus_operations::RefusalKind::Unproven,
        "{label}: {error}"
    );
    assert_eq!(
        explorer::solid_entity_counts(&topo, body).unwrap(),
        counts,
        "{label}"
    );
    let after = remus_operations::measure::solid_volume(&topo, body, 1e-4).unwrap();
    assert!(
        (after - volume).abs() <= 1e-12 * volume,
        "{label}: {after} vs {volume}"
    );
}

/// Seed 246's boss with a flat in the plane `y = −1.5` over its whole
/// height (the wall stays one face, from the block corner round to the
/// flat).
#[test]
fn a_boss_with_a_full_height_flat_refuses() {
    milled_boss_refuses(
        &[([32.5, -1.5, -1.0], [40.0, 2.0, 18.0])],
        "full-height flat",
    );
}

/// The same flat over the boss's upper half only.
#[test]
fn a_boss_with_a_flat_on_part_of_its_height_refuses() {
    milled_boss_refuses(
        &[([32.5, -1.5, 8.0], [40.0, 2.0, 18.0])],
        "part-height flat",
    );
}

/// That flat and a second one in the plane `x = 35.5`: the resize refuses
/// (the wall's rims are no longer read as a quarter wall's) and leaves the
/// source as it was.
#[test]
fn a_boss_with_two_flats_refuses() {
    let mut topo = Topology::new();
    let (body, wall) = seed_246_cut(
        &mut topo,
        &[
            ([32.5, -1.5, -1.0], [40.0, 2.0, 18.0]),
            ([35.5, -10.0, -1.0], [40.0, 2.0, 18.0]),
        ],
    );
    let counts = explorer::solid_entity_counts(&topo, body).unwrap();
    assert!(resize_cylindrical_face(&mut topo, body, wall, 5.0).is_err());
    assert_eq!(explorer::solid_entity_counts(&topo, body).unwrap(), counts);
}

/// A block with a milled boss fused on: a cylinder of `radius` and
/// `height` about `centre` less the box `[min, max]` (cut through the whole
/// cylinder first), fused with the block and unified.
fn block_with_milled_boss(
    topo: &mut Topology,
    block: ([f64; 2], [f64; 3]),
    (centre, radius, height): ([f64; 2], f64, f64),
    (min, max): ([f64; 3], [f64; 3]),
) -> SolidId {
    use remus_operations::boolean::{BooleanOp, boolean};
    let (corner, size) = block;
    let block = make_box(topo, size[0], size[1], size[2]).unwrap();
    transform_solid(topo, block, &Mat4::translation(corner[0], corner[1], 0.0)).unwrap();
    let boss = make_cylinder(topo, radius, height).unwrap();
    transform_solid(topo, boss, &Mat4::translation(centre[0], centre[1], 0.0)).unwrap();
    let tool = make_box(topo, max[0] - min[0], max[1] - min[1], max[2] - min[2]).unwrap();
    transform_solid(topo, tool, &Mat4::translation(min[0], min[1], min[2])).unwrap();
    let boss = boolean(topo, BooleanOp::Cut, boss, tool).unwrap();
    let body = remus_operations::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
    remus_operations::heal::unify_faces_checked(topo, body).unwrap();
    body
}

/// A half-cylinder boss (a cylinder cut along a plane through its axis)
/// standing in the block's footprint and taller than it, so above the block
/// its flat is the wall's only side plane (the re-check of #2076), and a
/// boss cut 2 short of its axis (less than half a turn). Grown, neither may
/// come back as a full cylinder. The half cylinder's flat runs through the
/// axis, so its chords along the flat (on the cap and on the block top)
/// join two wall vertices sliding radially apart along them: the clearance
/// certificate proves the rebuild, which keeps the flat (the block plus a
/// half disc over the height above it, as the part milled at r7).
#[test]
fn a_half_cylinder_boss_above_the_block_keeps_its_flat() {
    let mut topo = Topology::new();
    let body = block_with_milled_boss(
        &mut topo,
        ([0.0, 0.0], [40.0, 30.0, 10.0]),
        ([20.0, 15.0], 6.0, 20.0),
        ([20.0, 5.0, -1.0], [30.0, 25.0, 21.0]),
    );
    let wall = boss_wall(&topo, body, 6.0);
    let resized = resize_cylindrical_face(&mut topo, body, wall, 7.0).unwrap();
    assert_solid(
        &topo,
        resized,
        10.0f64.mul_add(0.5 * PI * 49.0, 40.0 * 30.0 * 10.0),
        &[
            ([13.5, 15.0, 15.0], Inside),
            ([19.5, 21.8, 15.0], Inside),
            ([20.5, 15.0, 15.0], Outside),
            ([20.0, 22.5, 15.0], Outside),
        ],
        "half cylinder",
    );

    // Short of a half turn, the wall is refused as unsupported before any
    // verify-after rung runs.
    let mut topo = Topology::new();
    let body = block_with_milled_boss(
        &mut topo,
        ([0.0, 0.0], [40.0, 30.0, 10.0]),
        ([20.0, 15.0], 6.0, 20.0),
        ([18.0, 5.0, -1.0], [30.0, 25.0, 21.0]),
    );
    assert_refuses_unchanged(
        &mut topo,
        body,
        6.0,
        7.0,
        remus_operations::RefusalKind::Unsupported,
        "boss short of a half turn",
    );
}

/// A boss over the block's `y_max` side, taller than the block, with a
/// keyway the length of its `−x` side: the wall stays one face. The
/// keyway's sides run from wall vertices toward the axis to its fixed
/// floor; the vertices slide outward along them, so the clearance
/// certificate proves the rebuild, which deepens the keyway to the grown
/// wall as the part milled at r7 has it.
#[test]
fn a_boss_with_a_keyway_keeps_its_keyway() {
    let mut topo = Topology::new();
    let body = block_with_milled_boss(
        &mut topo,
        ([0.0, 0.0], [40.0, 30.0, 10.0]),
        ([20.0, 32.0], 6.0, 20.0),
        ([12.0, 31.5, -1.0], [15.0, 32.5, 21.0]),
    );
    let wall = boss_wall(&topo, body, 6.0);
    let resized = resize_cylindrical_face(&mut topo, body, wall, 7.0).unwrap();
    // The disc of r7 two above the block's `y_max` side, less the part of it
    // over the block below the block top, less the keyway's slot from the
    // wall to its floor at x = 15 over the boss's height.
    let disc = PI * 49.0;
    let segment = 49.0 * (2.0f64 / 7.0).acos() - 2.0 * 45.0f64.sqrt();
    let chord = 0.5 * 48.75f64.sqrt() + 49.0 * (0.5f64 / 7.0).asin();
    let volume = 40.0 * 30.0 * 10.0 + 10.0 * (disc - segment) + 10.0 * disc - 20.0 * (chord - 5.0);
    assert_solid(
        &topo,
        resized,
        volume,
        &[
            ([14.5, 34.5, 15.0], Inside),
            ([26.5, 32.0, 15.0], Inside),
            ([14.0, 32.0, 15.0], Outside),
            ([20.0, 39.5, 15.0], Outside),
        ],
        "keyway",
    );
}

/// A boss over the block's corner whose flat lies in the block's `x_max`
/// plane, so the flat and the block side are one face: the boss outside the
/// block is a quarter cylinder. Grown to r7 it stays one (the block plus a
/// quarter disc over the height), with no material past the flat.
#[test]
fn a_boss_with_a_flat_in_a_block_side_keeps_the_flat() {
    let mut topo = Topology::new();
    let mut body = block_with_boss(
        &mut topo,
        [0.0, 0.0],
        [40.0, 30.0, 20.0],
        [40.0, 30.0],
        6.0,
        20.0,
    );
    let tool = make_box(&mut topo, 10.0, 16.0, 22.0).unwrap();
    transform_solid(&mut topo, tool, &Mat4::translation(40.0, 24.0, -1.0)).unwrap();
    body = remus_operations::boolean::boolean(
        &mut topo,
        remus_operations::boolean::BooleanOp::Cut,
        body,
        tool,
    )
    .unwrap();
    remus_operations::heal::unify_faces_checked(&mut topo, body).unwrap();
    let wall = boss_wall(&topo, body, 6.0);
    let resized = resize_cylindrical_face(&mut topo, body, wall, 7.0).unwrap();
    assert_solid(
        &topo,
        resized,
        20.0f64.mul_add(0.25 * PI * 49.0, 40.0 * 30.0 * 20.0),
        &[
            ([36.0, 35.5, 10.0], Inside),
            ([41.0, 31.0, 10.0], Outside),
            ([41.0, 29.0, 10.0], Outside),
        ],
        "flat in a block side",
    );
}

/// Resizing `body`'s boss wall of `radius` to `new_radius` refuses with
/// `kind` and leaves the source as it was.
fn assert_refuses_unchanged(
    topo: &mut Topology,
    body: SolidId,
    radius: f64,
    new_radius: f64,
    kind: remus_operations::RefusalKind,
    label: &str,
) {
    let wall = boss_wall(topo, body, radius);
    let counts = explorer::solid_entity_counts(topo, body).unwrap();
    let volume = remus_operations::measure::solid_volume(topo, body, 1e-4).unwrap();
    match resize_cylindrical_face(topo, body, wall, new_radius) {
        Ok(resized) => panic!(
            "{label}: built volume {} (source {volume})",
            remus_operations::measure::solid_volume(topo, resized, 1e-4).unwrap()
        ),
        Err(error) => assert_eq!(error.refusal_kind(), kind, "{label}: {error}"),
    }
    assert_eq!(
        explorer::solid_entity_counts(topo, body).unwrap(),
        counts,
        "{label}"
    );
    let after = remus_operations::measure::solid_volume(topo, body, 1e-4).unwrap();
    assert!(
        (after - volume).abs() <= 1e-12 * volume,
        "{label}: {after} vs {volume}"
    );
}
