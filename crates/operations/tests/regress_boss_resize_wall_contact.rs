//! Regression: boss-diameter resizes whose swept wall really meets the
//! block, built by the boolean verify-after rung through the public
//! `resize_cylindrical_face`.
//!
//! The partial-wall clearance certificate refuses these `unproven` (the
//! sweep may contact a source edge), and the boolean rung
//! (`push_pull/wall_boolean.rs`) declined them because its witness
//! construction failed in the boolean engine. Two root causes are fixed,
//! one case from each here at the edit-qualify generator's placement:
//!
//! - seed 57, rung 4: a boss standing over the block's `x_max` side and
//!   `y_min` corner, taller than the block, grown from r7.25 to r8.75. The
//!   coplanar phase projected the boss's foot arcs as chords where the
//!   section already carried them as longer arcs, the unified boss wall's
//!   interior sample fell off the wall, and the ray classifier read the wall
//!   (a band whose bottom rim steps round the block) as a polygon
//!   (`crates/algo/src/ruling_trim.rs`);
//! - seed 369, rung 4: a boss over the block's `y_max` side grown from
//!   r6.75 to r8. The witness's cutter put its seam on the wall's mirror
//!   line, where the engine refuses the cut; the construction now falls back
//!   to the next clearest seam directions (`push_pull/wall_witness.rs`).
//!
//! Each result is checked against its closed-form volume (the block plus
//! the boss's footprint outside it over the block's height, and the whole
//! disc above), an exact plane and cylinder census, strict validation, a
//! watertight mesh and ray-cast probes. A resize the witness still cannot
//! build (seed 31, rung 1) refuses and leaves the arena byte for byte as it
//! was.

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

/// `solid` is exact (a handful of plane and cylinder faces), valid,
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
    // No errors. The one warning allowed is the validator's reading of a
    // boss wall unified across the block's top, whose outer wire runs its
    // seam both ways round a stepped bottom rim: a fresh part built at the
    // new radius over seed 57's corner carries it too.
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(
        report.issues.iter().all(|issue| {
            issue.severity == remus_operations::validate::Severity::Warning
                && issue
                    .description
                    .contains("does not form closed or full-turn rim cycles")
        }),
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

/// A boss of `radius` and `height` at `centre` on a block at `min` of
/// `size`, resized to `new_radius`: the result has `volume` and `probes`.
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
    let wall = boss_wall(&topo, body, radius);
    let resized = resize_cylindrical_face(&mut topo, body, wall, new_radius)
        .unwrap_or_else(|error| panic!("{label}: resize refused: {error}"));
    boss_wall(&topo, resized, new_radius);
    assert_solid(&topo, resized, volume, probes, label);
}

use PointClassification::{Inside, Outside};

/// Seed 57, rung 4: the boss stands 4.25 past the block's `x_max` side and
/// over its `y_min` side, twice the block's height, and grows from r7.25 to
/// r8.75.
#[test]
fn boss_past_a_corner_grows_over_both_sides() {
    let (centre, r, h): ([f64; 2], f64, f64) = ([65.75, -30.75], 8.75, 44.0);
    let (min, size) = ([16.5, -38.0], [45.0, 57.0, 22.0]);
    // The block's footprint about the centre is x ≤ −4.25, y ≥ −7.25;
    // mirrored in x.
    let inside = disc_quadrant(r, centre[0] - (min[0] + size[0]), min[1] - centre[1]);
    let volume = size[2].mul_add(-inside, h.mul_add(PI * r * r, size[0] * size[1] * size[2]));
    resize_case(
        min,
        size,
        centre,
        (7.25, h),
        r,
        volume,
        &[
            // In the new boss only, beside and above the block.
            ([73.75, -30.75, 30.0], Inside),
            ([65.75, -39.2, 10.0], Inside),
            ([74.75, -30.75, 30.0], Outside),
            ([65.75, -39.6, 10.0], Outside),
            // The block, and above it clear of the boss.
            ([40.0, 0.0, 10.0], Inside),
            ([40.0, 0.0, 30.0], Outside),
        ],
        "seed 57 rung 4",
    );
}

/// Seed 369, rung 4: the boss stands 2 past the block's `y_max` side, near
/// its `x_min` side, taller than the block, and grows from r6.75 to r8,
/// past `x_min` too.
#[test]
fn boss_over_a_side_grows_with_its_cutter_seam_off_the_mirror_line() {
    let (centre, r, h): ([f64; 2], f64, f64) = ([27.25, 60.0], 8.0, 33.0);
    let (min, size) = ([20.5, -18.0], [33.0, 76.0, 24.0]);
    // The block's footprint about the centre is x ≥ −6.75, y ≤ −2;
    // mirrored in y.
    let inside = disc_quadrant(r, min[0] - centre[0], centre[1] - (min[1] + size[1]));
    let volume = size[2].mul_add(-inside, h.mul_add(PI * r * r, size[0] * size[1] * size[2]));
    resize_case(
        min,
        size,
        centre,
        (6.75, h),
        r,
        volume,
        &[
            ([27.25, 67.5, 10.0], Inside),
            ([19.6, 60.0, 10.0], Inside),
            ([34.75, 60.0, 30.0], Inside),
            ([27.25, 68.5, 10.0], Outside),
            ([40.0, 40.0, 30.0], Outside),
            ([40.0, 40.0, 10.0], Inside),
        ],
        "seed 369 rung 4",
    );
}

/// Seed 31, rung 1: the boss over the block's `x_min` side and tangent to
/// its `y_max` side, shrunk from r9 to r7.75, is one the witness still
/// cannot build (its strip fails in the boolean engine, and so does the
/// fuse that first grows the wall off the tangent side, next to the block's
/// corner). The resize refuses and leaves the arena, its handle slots
/// included, as it was. (Seed 561 rung 2, pinned here before, now builds:
/// `regress_boss_tangent_witness_booleans.rs`.)
#[test]
fn a_resize_the_witness_cannot_build_still_refuses_untouched() {
    let mut topo = Topology::new();
    let body = block_with_boss(
        &mut topo,
        [31.0, 25.0],
        [35.5, 45.5, 28.0],
        [32.25, 61.5],
        9.0,
        40.0,
    );
    let wall = boss_wall(&topo, body, 9.0);
    let image = format!("{:?}", topo.to_image());
    let error = resize_cylindrical_face(&mut topo, body, wall, 7.75)
        .expect_err("seed 31 rung 1 must refuse");
    assert_eq!(
        error.refusal_kind(),
        remus_operations::RefusalKind::Unproven,
        "{error}"
    );
    assert_eq!(format!("{:?}", topo.to_image()), image);
}

/// The closed-form footprint matches a direct quadrature on this file's
/// footprints.
#[test]
fn disc_quadrant_matches_quadrature() {
    let cases: [(f64, f64, f64); 3] = [(8.75, 4.25, -7.25), (8.0, -6.75, 2.0), (3.0, -2.0, 1.5)];
    for (r, a, b) in cases {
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
