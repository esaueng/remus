//! Regression (remus#2305): a box minus a sphere that leaves a small sliver
//! at each top corner, above the sphere, builds every sliver.
//!
//! A 10 × 10 prism from z = 0 to 47.25 is cut by a radius-10 sphere centred
//! at (0, 0, 40). The prism's corner edges (r = 5√2) leave the sphere at
//! z = 40 + 5√2 ≈ 47.071, under the top face, so the cut leaves five lumps:
//! the part below the sphere and four corner slivers above it, each bounded
//! by two wall pieces, a corner of the top face and a spherical triangle.
//!
//! Remus 2026.1.201 returned the part below the sphere alone, reported valid;
//! 2026.1.209 refused the cut. Three defects stood behind that:
//!
//! 1. Phase FF's in-both filter sampled each wall circle against the box
//!    shared by the wall and the upper hemisphere. The circle enters that box
//!    for a 0.3 arc of a 54 circle at each corner, between any two samples, so
//!    the walls lost their corner arcs. A circle now gets the exact test a line
//!    already had (`circle_meets_both_boxes`).
//! 2. The upper hemisphere's twelve arcs close into four separate triangles
//!    that touch neither the equator nor each other. Its splitter chains open
//!    arcs into one loop or builds on their boundary crossings, so it kept the
//!    hemisphere whole and the slivers came back as open three-face shells.
//!    Separate interior loops now take the internal-loops split.
//! 3. The exact arc trim the material witness classifies with read every
//!    reversed sphere patch beside an unreversed plane inside out, so a point
//!    in the cut-away ball read as material of the part below it (that, not
//!    the missing slivers, is what refused the cut on 2026.1.209). Its side
//!    now follows the shell validator's orientation convention.
//!
//! Oracles are closed forms. With `w = √(R² − a² − b²)`, the sphere over the
//! rectangle `[0, a] × [0, b]` holds
//! `Q = abw/3 + a(3R² − a²)/6·atan(b/w) + b(3R² − b²)/6·atan(a/w) − R³/3·atan(ab/(Rw))`,
//! so the part below the sphere is `4a²c − 4Q(a, a)` for a half-width `a` and
//! a centre height `c`. The slivers are the top slab less the sphere over the
//! square, the cap the top plane cuts off added back without the four
//! segments that stand past the walls: `4a²h − 4Q(a, a) + cap − 4·segment`,
//! `h` the top's height over the centre (see `segment_beyond_wall`).
#![allow(
    clippy::disallowed_methods,
    clippy::expect_used,
    clippy::panic,
    clippy::unwrap_used
)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid};
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_regions, boolean_with_context};
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_sphere};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid_grouped_with_tolerance,
};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// Half-width of the prism, sphere radius and centre height, at scale 1.
const HALF: f64 = 5.0;
const R: f64 = 10.0;
const CENTRE_Z: f64 = 40.0;

/// The sphere over `[0, a] × [0, b]`, for `a² + b² < R²`.
fn sphere_over_rectangle(r: f64, a: f64, b: f64) -> f64 {
    let w = (r * r - a * a - b * b).sqrt();
    a * b * w / 3.0
        + a * (3.0 * r * r - a * a) / 6.0 * (b / w).atan()
        + b * (3.0 * r * r - b * b) / 6.0 * (a / w).atan()
        - r.powi(3) / 3.0 * (a * b / (r * w)).atan()
}

/// The part of the cap above the plane `z = h` (about the centre) that stands
/// past the wall `x = a`, for `a < r0 = √(R² − h²)`.
///
/// Across the wall at `x` the cap's section is `ρ²·acos(h/ρ) − h·w`, with
/// `ρ² = R² − x²` and `w = √(r0² − x²)`. Integrated by parts against
/// `F = R²x − x³/3` it is `I(r0) − I(a)`, with
/// `I = F·acos(h/ρ) + h·(J₂/3 − 2R²J₀/3 + 2R³/(3h)·atan(hx/(Rw))) − h·(xw + r0²J₀)/2`,
/// `J₀ = asin(x/r0)` and `J₂ = r0²J₀/2 − xw/2`. At `x = r0` every inverse
/// function takes its end value exactly (`acos(1) = 0`, the others `π/2`),
/// which keeps the round-off of `ρ` near `h` out of the difference.
fn segment_beyond_wall(r: f64, h: f64, a: f64) -> f64 {
    let r0 = (r * r - h * h).sqrt();
    let at_wall = {
        let w = (r0 * r0 - a * a).sqrt();
        let rho = (r * r - a * a).sqrt();
        let j0 = (a / r0).asin();
        let j2 = r0 * r0 * j0 / 2.0 - a * w / 2.0;
        let f = r * r * a - a.powi(3) / 3.0;
        f * (h / rho).acos()
            + h * (j2 / 3.0 - 2.0 * r * r * j0 / 3.0
                + 2.0 * r.powi(3) / (3.0 * h) * (h * a / (r * w)).atan())
            - h * (a * w + r0 * r0 * j0) / 2.0
    };
    let at_rim = h
        * (r0 * r0 * FRAC_PI_2 / 6.0 - 2.0 * r * r * FRAC_PI_2 / 3.0
            + 2.0 * r.powi(3) / (3.0 * h) * FRAC_PI_2)
        - h * r0 * r0 * FRAC_PI_2 / 2.0;
    at_rim - at_wall
}

/// The part of the prism below the sphere.
fn lower_volume(s: f64) -> f64 {
    let (a, r) = (HALF * s, R * s);
    4.0 * a * a * CENTRE_Z * s - 4.0 * sphere_over_rectangle(r, a, a)
}

/// One corner sliver, for a top `h` over the centre (scale 1 units).
fn sliver_volume(s: f64, h: f64) -> f64 {
    let (a, r, h) = (HALF * s, R * s, h * s);
    let c = r - h;
    let cap = PI * c * c * (3.0 * r - c) / 3.0;
    (4.0 * a * a * h - 4.0 * sphere_over_rectangle(r, a, a) + cap
        - 4.0 * segment_beyond_wall(r, h, a))
        / 4.0
}

struct Cut {
    topo: Topology,
    prism: SolidId,
    ball: SolidId,
    body: SolidId,
}

/// The prism `[-5, 5]² × [0, top]` minus the sphere, both scaled by `s` and
/// moved by `offset`.
fn cut(s: f64, offset: [f64; 3], top: f64) -> Cut {
    let mut topo = Topology::new();
    let prism = make_box(&mut topo, 2.0 * HALF * s, 2.0 * HALF * s, top * s).unwrap();
    let ball = make_sphere(&mut topo, R * s, 32).unwrap();
    let place = Mat4::translation(offset[0], offset[1], offset[2]);
    transform_solid(
        &mut topo,
        prism,
        &(place * Mat4::translation(-HALF * s, -HALF * s, 0.0)),
    )
    .unwrap();
    transform_solid(
        &mut topo,
        ball,
        &(place * Mat4::translation(0.0, 0.0, CENTRE_Z * s)),
    )
    .unwrap();
    let outcome = boolean_with_context(
        &mut topo,
        BooleanOp::Cut,
        prism,
        ball,
        &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
    )
    .unwrap_or_else(|e| panic!("cut at scale {s}, top {top}: {e}"));
    assert!(matches!(outcome.quality, BooleanQuality::Exact));
    Cut {
        topo,
        prism,
        ball,
        body: outcome.solid,
    }
}

fn assert_rel(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} against the closed form {want} (relative {:e})",
        (got - want).abs() / want.abs()
    );
}

/// Both validators pass, the mesh is closed and manifold, and the faces are
/// planes and spheres only.
fn assert_sound(topo: &Topology, body: SolidId, s: f64, what: &str) {
    let report = remus_operations::validate::validate_solid(topo, body).unwrap();
    assert!(report.is_valid(), "{what}: {:?}", report.issues);
    // The pieces share one compatibility shell; each is checked as a
    // connected solid below through `boolean_regions`.
    let mut options = remus_check::validate::ValidateOptions::default();
    options
        .disabled_checks
        .insert(remus_check::validate::CheckId::ShellConnected);
    let report = remus_check::validate::validate_solid(topo, body, &options).unwrap();
    assert!(
        !report
            .issues
            .iter()
            .any(|i| i.severity == remus_check::validate::Severity::Error),
        "{what}: {:?}",
        report.issues
    );
    for deflection in [0.05, 0.005] {
        let (mesh, _) =
            tessellate_solid_grouped_with_tolerance(topo, body, deflection * s, 0.35).unwrap();
        assert!(!mesh.indices.is_empty(), "{what}: empty mesh");
        assert_eq!(
            boundary_edge_count(&mesh),
            0,
            "{what}: open mesh at {deflection}"
        );
        assert_eq!(
            non_manifold_edge_count(&mesh),
            0,
            "{what}: non-manifold at {deflection}"
        );
    }
    for face in remus_topology::explorer::solid_faces(topo, body).unwrap() {
        match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { .. } | FaceSurface::Sphere(_) => {}
            other => panic!("{what}: unexpected {} face", other.type_tag()),
        }
    }
}

/// The issue's points: inside a sliver, and in the ball just below it.
fn corner_points(s: f64, offset: [f64; 3], top: f64) -> Vec<(Point3, bool)> {
    let at = |x: f64, y: f64, z: f64| {
        Point3::new(x * s + offset[0], y * s + offset[1], z * s + offset[2])
    };
    let mut points = Vec::new();
    for (sx, sy) in [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)] {
        // (4.99, 4.99, 47.24): in the prism, |p − c|² = 102.2 > R².
        points.push((at(4.99 * sx, 4.99 * sy, top - 0.01), true));
        // (4.9, 4.9, 47.1): |p − c|² = 98.4 < R², cut away.
        points.push((at(4.9 * sx, 4.9 * sy, 47.1), false));
    }
    // Deep in the ball above the part below it (it once read as material).
    points.push((at(0.0, 0.0, 47.0), false));
    points.push((at(0.0, 0.0, 10.0), true));
    points
}

fn assert_classifies(topo: &Topology, body: SolidId, points: &[(Point3, bool)], what: &str) {
    let prepared = PreparedSolid::prepare(topo, body).unwrap();
    let options = ClassifyOptions::default();
    for &(p, inside) in points {
        let want = if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(
            prepared.classify_point(p, &options).unwrap(),
            want,
            "{what} at {p:?}"
        );
    }
}

/// Five lumps through `boolean_regions`: the part below the sphere and four
/// slivers, each at its closed form.
fn assert_regions(s: f64, offset: [f64; 3], top: f64, what: &str) {
    let Cut {
        mut topo,
        prism,
        ball,
        ..
    } = cut(s, offset, top);
    let regions = boolean_regions(&mut topo, BooleanOp::Cut, prism, ball)
        .unwrap_or_else(|e| panic!("{what}: regions {e}"));
    let mut volumes: Vec<f64> = regions
        .regions
        .iter()
        .map(|r| mass_properties(&topo, r.solid).unwrap().mass)
        .collect();
    volumes.sort_by(f64::total_cmp);
    assert_eq!(volumes.len(), 5, "{what}: {volumes:?}");
    let sliver = sliver_volume(s, top - CENTRE_Z);
    for &v in &volumes[..4] {
        assert_rel(v, sliver, 1e-6, &format!("{what}: sliver"));
    }
    // The part below the sphere has a pole-holding spherical face, which
    // `mass_properties` integrates on its chorded UV outline: it reads
    // 3089.04991 against 3089.03415 (5.1e-6 relative) at scale 1, with or
    // without the slivers and before this change alike.
    assert_rel(
        volumes[4],
        lower_volume(s),
        1e-5,
        &format!("{what}: lower part"),
    );
    for region in &regions.regions {
        let report = remus_operations::validate::validate_solid(&topo, region.solid).unwrap();
        assert!(report.is_valid(), "{what}: region {:?}", report.issues);
    }
}

#[test]
fn the_closed_forms_hold_their_own_checks() {
    // The sphere over the whole quarter disc is the hemisphere's quarter,
    // approached from inside the square's corner.
    let q = sphere_over_rectangle(10.0, 5.0, 5.0);
    assert!((q - 227.741_461_754_76).abs() < 1e-9, "{q}");
    assert_rel(lower_volume(1.0), 3_089.034_152_980_9, 1e-12, "lower part");
    // The segment past a wall at x = 5 against composite Simpson in
    // x = r0 − (r0 − 5)s² (which takes out the rim's square-root end), 2000
    // and 20000 panels agreeing to 1e-14; a wall through the centre leaves
    // half the cap.
    let (r, h) = (10.0_f64, 7.25_f64);
    assert_rel(
        segment_beyond_wall(r, h, 5.0),
        7.457_667_503_108_6,
        1e-12,
        "segment past x = 5",
    );
    let c = r - h;
    let cap = PI * c * c * (3.0 * r - c) / 3.0;
    assert_rel(
        segment_beyond_wall(r, h, 1e-12),
        cap / 2.0,
        1e-9,
        "half cap",
    );
    // A sliver scales with the cube.
    assert_rel(
        sliver_volume(10.0, 7.25),
        1000.0 * sliver_volume(1.0, 7.25),
        1e-9,
        "scaled sliver",
    );
}

/// The issue's cut builds all five lumps, sound, at their closed forms.
#[test]
fn box_minus_sphere_keeps_its_corner_slivers() {
    let top = 47.25;
    let Cut { topo, body, .. } = cut(1.0, [0.0; 3], top);
    let what = "issue cut";
    assert_sound(&topo, body, 1.0, what);
    let faces = remus_topology::explorer::solid_faces(&topo, body).unwrap();
    // Six below the sphere, four per sliver.
    assert_eq!(faces.len(), 22, "{what}: face census");
    assert_classifies(&topo, body, &corner_points(1.0, [0.0; 3], top), what);
    let sliver = sliver_volume(1.0, top - CENTRE_Z);
    assert_rel(sliver, 0.001_997_705_922_5, 1e-9, "sliver closed form");
    // The whole body's total is only a sanity bound: the lower part's
    // measurement residual (see `assert_regions`) moves with the point the
    // integrals are taken about, and here it is larger than all four slivers
    // (3089.04793 measured against 3089.04214). Each sliver is held to its
    // closed form as a lump of its own instead.
    assert_rel(
        mass_properties(&topo, body).unwrap().mass,
        lower_volume(1.0) + 4.0 * sliver,
        1e-5,
        "total",
    );
    assert_regions(1.0, [0.0; 3], top, what);
}

/// The same cut scaled and moved off the origin.
#[test]
fn scaled_and_moved_cuts_keep_their_slivers() {
    let top = 47.25;
    for (s, offset) in [
        (0.1, [3.0, -2.0, 7.5]),
        (10.0, [-120.0, 45.0, 310.0]),
        (1.0, [17.25, -8.5, -60.0]),
    ] {
        let what = format!("scale {s} at {offset:?}");
        let Cut { topo, body, .. } = cut(s, offset, top);
        assert_sound(&topo, body, s, &what);
        assert_eq!(
            remus_topology::explorer::solid_faces(&topo, body)
                .unwrap()
                .len(),
            22,
            "{what}: face census"
        );
        assert_classifies(&topo, body, &corner_points(s, offset, top), &what);
        assert_regions(s, offset, top, &what);
    }
}

/// Tops that stay under the corner edges' exit from the sphere leave no
/// slivers: the cut is the part below the sphere alone, exact and whole.
#[test]
fn without_slivers_the_cut_is_the_part_below_the_sphere() {
    // 5√2 + 40 = 47.0711 is where the corner edges leave the sphere.
    for top in [45.0, 47.0, 47.07] {
        let what = format!("top {top}");
        let Cut {
            mut topo,
            prism,
            ball,
            body,
        } = cut(1.0, [0.0; 3], top);
        assert_sound(&topo, body, 1.0, &what);
        assert_eq!(
            remus_topology::explorer::solid_faces(&topo, body)
                .unwrap()
                .len(),
            6,
            "{what}: face census"
        );
        assert_rel(
            mass_properties(&topo, body).unwrap().mass,
            lower_volume(1.0),
            1e-5,
            &what,
        );
        assert_classifies(
            &topo,
            body,
            &[
                (Point3::new(4.9, 4.9, 47.0_f64.min(top - 0.01)), false),
                (Point3::new(0.0, 0.0, 46.0), false),
                (Point3::new(4.9, 4.9, 10.0), true),
            ],
            &what,
        );
        let regions = boolean_regions(&mut topo, BooleanOp::Cut, prism, ball).unwrap();
        assert_eq!(regions.regions.len(), 1, "{what}: one lump");
    }
}

/// The four slab crossings on the -y wall can all round outside. The
/// section still has two genuine arcs, both shorter than the filter pitch.
#[test]
fn rectangular_prism_keeps_all_four_slivers_when_crossings_round_outward() {
    let (a, b, h) = (5.0164, 5.0217, 7.256);
    let mut topo = Topology::new();
    let prism = make_box(&mut topo, 2.0 * a, 2.0 * b, h + CENTRE_Z).unwrap();
    transform_solid(&mut topo, prism, &Mat4::translation(-a, -b, -CENTRE_Z)).unwrap();
    let ball = make_sphere(&mut topo, R, 32).unwrap();
    let cut = boolean_with_context(
        &mut topo,
        BooleanOp::Cut,
        prism,
        ball,
        &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
    )
    .unwrap();
    assert!(matches!(cut.quality, BooleanQuality::Exact));
    assert_sound(&topo, cut.solid, 1.0, "rectangular prism");
    assert_classifies(
        &topo,
        cut.solid,
        &corner_points(1.0, [0.0, 0.0, -CENTRE_Z], CENTRE_Z + h),
        "rectangular prism",
    );
    let pieces = boolean_regions(&mut topo, BooleanOp::Cut, prism, ball).unwrap();
    assert_eq!(pieces.regions.len(), 5);
    let cap = PI * (R - h).powi(2) * (2.0 * R + h) / 3.0;
    let expected = a * b * h - sphere_over_rectangle(R, a, b) + cap / 4.0
        - segment_beyond_wall(R, h, a).midpoint(segment_beyond_wall(R, h, b));
    let mut volumes: Vec<_> = pieces
        .regions
        .iter()
        .map(|p| mass_properties(&topo, p.solid).unwrap().mass)
        .collect();
    volumes.sort_by(f64::total_cmp);
    for &v in &volumes[..4] {
        assert_rel(v, expected, 1e-6, "rectangular sliver");
    }
}
