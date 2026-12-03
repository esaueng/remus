//! Regression (#2072): the partial boss-wall resize's witness booleans
//! (`push_pull/wall_witness.rs`) on a block whose boss stands over one side
//! and is tangent to another, through the public boolean API, and the
//! resizes they let the boolean rung build.
//!
//! A boss tangent to a block side pinches the block's top and bottom: a
//! small cusp face is left between the side, the tangent side and the boss
//! rim. The witness strips the boss with a cutter (the cylinder 2 % outside
//! the boss less the prism behind the wall's side plane), so the cutter's
//! rim runs just outside the boss rim, round the cusp. Four engine defects
//! refused that cut (or its fuse) on the edit-qualify generator's
//! boss-diameter cases; three are fixed:
//!
//! - The coplanar phase sectioned the block's top with the chord of the
//!   cutter's rim arc where the regular phase had already sectioned it with
//!   part of the arc itself; the chord crossed the cusp, which the arc
//!   passes by, and the splitter's overlapping pieces could not be
//!   assembled.
//! - The crescent between the boss rim and the cutter rim (0.18 wide on a
//!   r9 boss) was wound by the chord polygon of four samples per arc, whose
//!   sagitta is wider than the crescent: it came out reversed.
//! - Classifying that crescent sampled it against the polygon of its
//!   vertices, which crosses it, and landed in the boss disc: the fuse
//!   dropped it.
//!
//! The fourth is not: same-domain grouping joins the block's top and the
//! cusp, two faces of one operand that meet only at the tangent point,
//! through the cutter's coplanar face that overlaps both, and drops the
//! cusp as a copy of the top, so the shell comes out open. Nothing proves
//! two faces apart where they touch, so seeds 31 and 441 still refuse, as
//! typed failures; any result they return is checked like the others.
//!
//! Each result is checked against its closed-form volume, an exact plane and
//! cylinder census, strict validation, a watertight mesh and ray-cast
//! probes; the booleans at three scales.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::resize_cylindrical_face;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use PointClassification::{Inside, Outside};

const SCALES: [f64; 3] = [0.01, 1.0, 100.0];

/// The witness's outer reach and axial overrun (`OUTER_REACH`,
/// `AXIAL_REACH` in `wall_witness.rs`).
const REACH: f64 = 1.02;
const OVER: f64 = 0.05;

/// A generator part: a block with its corner at `min` and a boss standing
/// on its bottom plane.
#[derive(Clone, Copy)]
struct Part {
    min: [f64; 2],
    size: [f64; 3],
    centre: [f64; 2],
    radius: f64,
    height: f64,
}

impl Part {
    fn scaled(self, s: f64) -> Self {
        Self {
            min: self.min.map(|v| v * s),
            size: self.size.map(|v| v * s),
            centre: self.centre.map(|v| v * s),
            radius: self.radius * s,
            height: self.height * s,
        }
    }

    fn block_volume(self) -> f64 {
        self.size[0] * self.size[1] * self.size[2]
    }
}

/// Seed 31: a block with an r9 boss over its `x_min` side and tangent to its
/// `y_max` side, taller than the block.
const SEED_31: Part = Part {
    min: [31.0, 25.0],
    size: [35.5, 45.5, 28.0],
    centre: [32.25, 61.5],
    radius: 9.0,
    height: 40.0,
};

/// Seed 441: an r18.75 boss over the block's `x_min` side and tangent to its
/// `y_max` side.
const SEED_441: Part = Part {
    min: [11.5, 35.0],
    size: [70.0, 71.0, 28.5],
    centre: [20.25, 87.25],
    radius: 18.75,
    height: 43.5,
};

/// Seed 514: an r9.25 boss centred on the block's `y_min` side and tangent
/// to its `x_max` side at the block's corner.
const SEED_514: Part = Part {
    min: [22.0, -25.0],
    size: [38.5, 64.0, 26.0],
    centre: [51.25, -25.0],
    radius: 9.25,
    height: 42.5,
};

/// Seed 638: an r10.75 boss over the block's `y_min` side and tangent to its
/// `x_max` side, whose edits spent most of a second in the face splitter.
const SEED_638: Part = Part {
    min: [-27.0, 36.0],
    size: [70.0, 62.0, 28.0],
    centre: [32.25, 40.25],
    radius: 10.75,
    height: 41.5,
};

fn placed_box(topo: &mut Topology, min: [f64; 3], size: [f64; 3]) -> SolidId {
    let solid = make_box(topo, size[0], size[1], size[2]).unwrap();
    transform_solid(topo, solid, &Mat4::translation(min[0], min[1], min[2])).unwrap();
    solid
}

/// A cylinder about the vertical through `base`, its seam turned `seam`
/// radians from `+x` (the witness turns its cylinders' seams clear of the
/// prism).
fn placed_cylinder(
    topo: &mut Topology,
    base: [f64; 3],
    radius: f64,
    height: f64,
    seam: f64,
) -> SolidId {
    let solid = make_cylinder(topo, radius, height).unwrap();
    let placement = Mat4::translation(base[0], base[1], base[2]) * Mat4::rotation_z(seam);
    transform_solid(topo, solid, &placement).unwrap();
    solid
}

/// The part fused and unified the way a fresh part is built.
fn build(topo: &mut Topology, part: Part) -> SolidId {
    let block = placed_box(topo, [part.min[0], part.min[1], 0.0], part.size);
    let boss = placed_cylinder(
        topo,
        [part.centre[0], part.centre[1], 0.0],
        part.radius,
        part.height,
        0.0,
    );
    let body = remus_operations::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
    remus_operations::heal::unify_faces_checked(topo, body).unwrap();
    body
}

/// The witness's cutter for `part`: the cylinder of the boss's reach over the
/// boss's heights and the overrun past them, less the prism (`prism_min`,
/// `prism_max` in x and y) behind the wall's side plane, from below the
/// overrun up to the block's top.
fn cutter(
    topo: &mut Topology,
    part: Part,
    prism_min: [f64; 2],
    prism_max: [f64; 2],
    seam: f64,
) -> SolidId {
    let over = OVER * part.height;
    let reach = REACH * part.radius;
    let cylinder = placed_cylinder(
        topo,
        [part.centre[0], part.centre[1], -over],
        reach,
        over.mul_add(2.0, part.height),
        seam,
    );
    let prism = placed_box(
        topo,
        [prism_min[0], prism_min[1], -2.0 * over],
        [
            prism_max[0] - prism_min[0],
            prism_max[1] - prism_min[1],
            over.mul_add(2.0, part.size[2]),
        ],
    );
    boolean(topo, BooleanOp::Cut, cylinder, prism).unwrap()
}

/// The prism the witness keeps for a wall over the block's `x_min` side: the
/// square of half-width twice the reach about the axis, on the block's side.
fn prism_behind_x_min(part: Part) -> ([f64; 2], [f64; 2]) {
    let half = 2.0 * REACH * part.radius;
    (
        [part.min[0], part.centre[1] - half],
        [part.centre[0] + half, part.centre[1] + half],
    )
}

/// The same for a wall over the block's `y_min` side.
fn prism_behind_y_min(part: Part) -> ([f64; 2], [f64; 2]) {
    let half = 2.0 * REACH * part.radius;
    (
        [part.centre[0] - half, part.min[1]],
        [part.centre[0] + half, part.centre[1] + half],
    )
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
    assert_body(topo, solid, volume, probes, Validation::Strict, label);
}

/// What validation a result must pass.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Validation {
    /// No issue at all.
    Strict,
    /// No error. The resizes' unified boss wall keeps its seam slit and the
    /// ring above the block as cycles touching its outer wire (the boolean
    /// rung's `unify_faces_checked`, as a fresh part is built); the validator
    /// warns that such a periodic face's rims are not closed cycles of their
    /// own. The rung accepts it (`verify_after::sound` reads errors only).
    NoErrors,
}

fn assert_body(
    topo: &Topology,
    solid: SolidId,
    volume: f64,
    probes: &[([f64; 3], PointClassification)],
    validation: Validation,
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
        report.issues.is_empty() || (validation == Validation::NoErrors && report.is_valid()),
        "{label}: validation: {:?}",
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

/// The area of `{x ≥ a, y ≥ b, x² + y² ≤ r²}`, in closed form (checked against
/// quadrature in `regress_boss_resize_topology_change.rs`).
fn disc_quadrant(r: f64, a: f64, b: f64) -> f64 {
    // ∫ √(r² − x²) dx.
    let half = |x: f64| 0.5 * (x * (r * r - x * x).max(0.0).sqrt() + r * r * (x / r).asin());
    let lo = a.clamp(-r, r);
    if b >= r || lo >= r {
        return 0.0;
    }
    if b <= -r {
        return 2.0 * (half(r) - half(lo));
    }
    let c = r.mul_add(r, -b * b).sqrt();
    let mut area = 0.0;
    let (x0, x1) = (lo.max(-c), c);
    if x1 > x0 {
        area += half(x1) - half(x0) - b * (x1 - x0);
    }
    if b < 0.0 {
        for (x0, x1) in [(lo.max(-r), -c), (lo.max(c), r)] {
            if x1 > x0 {
                area += 2.0 * (half(x1) - half(x0));
            }
        }
    }
    area
}

/// The part with its boss at `radius`: the block, plus the disc over the
/// boss's height, less the disc's footprint inside the block (`inside`)
/// over the block's height.
fn part_volume(part: Part, radius: f64, inside: f64) -> f64 {
    part.size[2].mul_add(
        -inside,
        part.height
            .mul_add(PI * radius * radius, part.block_volume()),
    )
}

/// Strips `part`'s boss with the witness's cutter, checks the strip is the
/// block, then fuses a wall of `new_radius` back and checks it against
/// `inside` (the new disc's footprint inside the block).
#[allow(clippy::too_many_arguments)]
fn strip_and_regrow(
    part: Part,
    prism: fn(Part) -> ([f64; 2], [f64; 2]),
    seam: f64,
    strip_probes: &[([f64; 3], PointClassification)],
    new_radius: f64,
    inside: f64,
    fuse_probes: Option<&[([f64; 3], PointClassification)]>,
    refusable: &[f64],
    label: &str,
) {
    for s in SCALES {
        let part = part.scaled(s);
        let mut topo = Topology::new();
        let body = build(&mut topo, part);
        let (lo, hi) = prism(part);
        let tool = cutter(&mut topo, part, lo, hi, seam);
        let at = |probes: &[([f64; 3], PointClassification)]| {
            probes
                .iter()
                .map(|&(p, c)| (p.map(|v| v * s), c))
                .collect::<Vec<_>>()
        };
        let strip_label = format!("{label} strip at scale {s}");
        let stripped = match boolean(&mut topo, BooleanOp::Cut, body, tool) {
            Ok(stripped) => stripped,
            Err(_) if refusable.contains(&s) => {
                assert_source_untouched(&topo, body, part, &strip_label);
                continue;
            }
            Err(error) => panic!("{strip_label}: {error}"),
        };
        assert_solid(
            &topo,
            stripped,
            part.block_volume(),
            &at(strip_probes),
            &strip_label,
        );
        let Some(fuse_probes) = fuse_probes else {
            continue;
        };
        let wall = placed_cylinder(
            &mut topo,
            [part.centre[0], part.centre[1], 0.0],
            new_radius * s,
            part.height,
            seam,
        );
        let fuse_label = format!("{label} regrow at scale {s}");
        let regrown = boolean(&mut topo, BooleanOp::Fuse, stripped, wall)
            .unwrap_or_else(|error| panic!("{fuse_label}: {error}"));
        assert_solid(
            &topo,
            regrown,
            part_volume(part, new_radius * s, inside * s * s),
            &at(fuse_probes),
            &fuse_label,
        );
    }
}

/// After a refusal, `body` is still `part` as a fresh build makes it: the
/// same face, edge and vertex counts, the same bounding box to 1e-12 of its
/// size, the same validation report, and material where the part has it (in the block,
/// in the boss above it and beside it) but not beyond the block or above the
/// boss.
fn assert_source_untouched(topo: &Topology, body: SolidId, part: Part, label: &str) {
    let mut fresh_topo = Topology::new();
    let fresh = build(&mut fresh_topo, part);
    assert_eq!(
        explorer::solid_entity_counts(topo, body).unwrap(),
        explorer::solid_entity_counts(&fresh_topo, fresh).unwrap(),
        "{label}: refusal changed the source's face, edge and vertex counts"
    );
    let got = remus_operations::measure::solid_bounding_box(topo, body).unwrap();
    let want = remus_operations::measure::solid_bounding_box(&fresh_topo, fresh).unwrap();
    let size = (want.max - want.min).length();
    assert!(
        (got.min - want.min).length() <= 1e-12 * size
            && (got.max - want.max).length() <= 1e-12 * size,
        "{label}: refusal moved the source's box: {got:?}, fresh {want:?}"
    );
    let issues = |topo: &Topology, solid: SolidId| {
        remus_operations::validate::validate_solid(topo, solid)
            .unwrap()
            .issues
            .iter()
            .map(|issue| format!("{:?}: {}", issue.severity, issue.description))
            .collect::<Vec<_>>()
    };
    assert_eq!(
        issues(topo, body),
        issues(&fresh_topo, fresh),
        "{label}: refusal changed the source's validation report"
    );
    let [x0, y0] = part.min;
    let [sx, sy, top] = part.size;
    let [cx, cy] = part.centre;
    let (r, h) = (part.radius, part.height);
    // The boss beside the block: along the line from the block's centre
    // through the axis, most of a radius past the axis.
    let (bx, by) = (0.5f64.mul_add(sx, x0), 0.5f64.mul_add(sy, y0));
    let reach = (cx - bx).hypot(cy - by);
    let (ux, uy) = ((cx - bx) / reach, (cy - by) / reach);
    let probes = [
        ([bx, by, 0.5 * top], Inside),
        ([cx, cy, 0.5 * (top + h)], Inside),
        (
            [
                (0.9 * r).mul_add(ux, cx),
                (0.9 * r).mul_add(uy, cy),
                0.5 * top,
            ],
            Inside,
        ),
        ([cx, cy, 0.1f64.mul_add(r, h)], Outside),
        ([x0 + sx + r, by, 0.5 * top], Outside),
        ([x0 - 2.5 * r, by, 0.5 * top], Outside),
    ];
    let options = ClassifyOptions::default();
    for ([x, y, z], want) in probes {
        let point = Point3::new(x, y, z);
        assert_eq!(
            classify_point(&fresh_topo, fresh, point, &options).unwrap(),
            want,
            "{label}: fresh part at ({x}, {y}, {z})"
        );
        assert_eq!(
            classify_point(topo, body, point, &options).unwrap(),
            want,
            "{label}: source after the refusal at ({x}, {y}, {z})"
        );
    }
}

/// The refusal check is no weaker than the review asked: a source moved by
/// a millionth of its size along `x` is told apart from the fresh part.
#[test]
#[should_panic(expected = "refusal moved the source's box")]
fn a_translated_source_is_not_untouched() {
    let part = SEED_31;
    let mut moved = part;
    moved.min[0] += 1e-6 * part.size[0];
    moved.centre[0] += 1e-6 * part.size[0];
    let mut topo = Topology::new();
    let body = build(&mut topo, moved);
    assert_source_untouched(&topo, body, part, "translated");
}

/// The same check tells a boss of another radius apart from the part, by
/// its probes when its box does not move.
#[test]
#[should_panic(expected = "refusal")]
fn a_resized_source_is_not_untouched() {
    let part = SEED_514;
    let mut resized = part;
    resized.radius *= 0.5;
    let mut topo = Topology::new();
    let body = build(&mut topo, resized);
    assert_source_untouched(&topo, body, part, "resized");
}

/// Seed 31: the strip, if built, leaves the block whole, the cusp at its
/// `(x_min, y_max)` corner included, and an r5.5 wall fuses back over half a
/// disc segment outside the block. Same-domain grouping still drops the
/// cusp, so the cut refuses at every scale.
#[test]
fn seed_31_strip_keeps_the_cusp_and_regrows() {
    let r = 5.5;
    strip_and_regrow(
        SEED_31,
        prism_behind_x_min,
        PI,
        &[
            ([50.0, 50.0, 14.0], Inside),
            // The cusp between the sides and the boss rim, at mid-height and
            // just under the top.
            ([31.2, 70.47, 14.0], Inside),
            ([31.2, 70.47, 27.9], Inside),
            // The crescent between the boss rim and the cutter's.
            ([41.3, 61.5, 27.9], Inside),
            // The boss outside the block and above it.
            ([25.0, 61.5, 14.0], Outside),
            ([32.25, 61.5, 35.0], Outside),
        ],
        r,
        disc_quadrant(r, 31.0 - 32.25, -r - 1.0),
        Some(&[
            ([27.0, 61.5, 14.0], Inside),
            ([24.0, 61.5, 14.0], Outside),
            ([32.25, 61.5, 35.0], Inside),
            ([32.25, 68.0, 35.0], Outside),
            ([41.3, 61.5, 27.9], Inside),
            ([31.2, 70.47, 27.9], Inside),
        ]),
        &SCALES,
        "seed 31",
    );
}

/// Seed 441: the strip, if built, leaves the block whole (it comes apart
/// into an open growth shell of four faces, so the cut refuses).
#[test]
fn seed_441_strip_keeps_the_block() {
    strip_and_regrow(
        SEED_441,
        prism_behind_x_min,
        PI,
        &[
            ([40.0, 60.0, 14.0], Inside),
            ([11.7, 105.9, 14.0], Inside),
            ([11.7, 105.9, 28.4], Inside),
            ([39.2, 87.25, 28.4], Inside),
            ([5.0, 87.25, 14.0], Outside),
            ([20.25, 87.25, 35.0], Outside),
        ],
        11.25,
        0.0,
        None,
        &SCALES,
        "seed 441",
    );
}

/// Seed 514: the strip leaves the block whole, the corner where the boss is
/// tangent to the `x_max` side included, and an r5.5 wall fuses back over
/// half a disc outside the block.
#[test]
fn seed_514_strip_keeps_the_block_and_regrows() {
    let r = 5.5;
    strip_and_regrow(
        SEED_514,
        prism_behind_y_min,
        -FRAC_PI_2,
        &[
            ([40.0, 0.0, 13.0], Inside),
            ([60.4, -24.9, 13.0], Inside),
            ([60.4, -24.9, 25.9], Inside),
            ([51.25, -15.7, 25.9], Inside),
            ([51.25, -30.0, 13.0], Outside),
            ([51.25, -25.0, 35.0], Outside),
        ],
        r,
        disc_quadrant(r, -r - 1.0, 0.0),
        Some(&[
            ([51.25, -30.0, 13.0], Inside),
            ([51.25, -31.0, 13.0], Outside),
            ([51.25, -25.0, 35.0], Inside),
            ([51.25, -18.0, 35.0], Outside),
            ([60.4, -24.9, 25.9], Inside),
        ]),
        &[],
        "seed 514",
    );
}

/// Seed 638: the strip leaves the block whole, and decides it in
/// milliseconds rather than running the chart certificate out of spans
/// (most of a second per edit on main, ending in a refusal).
#[test]
fn seed_638_strip_keeps_the_block() {
    strip_and_regrow(
        SEED_638,
        prism_behind_y_min,
        -FRAC_PI_2,
        &[
            ([0.0, 60.0, 14.0], Inside),
            ([42.9, 36.2, 14.0], Inside),
            ([42.9, 36.2, 27.9], Inside),
            ([32.25, 51.1, 27.9], Inside),
            ([32.25, 31.0, 14.0], Outside),
            ([32.25, 40.25, 35.0], Outside),
        ],
        6.5,
        0.0,
        None,
        // At scale 100 the cutter's top face meets the block side at the
        // boss's tangent point, where the boss rim and the side leave the
        // pinch vertex along one direction; its established partition walks
        // through the pinch and fails the splitter's spur check, and no
        // chart reads line sections, so the cut refuses (a typed failure,
        // never a wrong solid: any result it returns is checked).
        &[100.0],
        "seed 638",
    );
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

/// `part`'s boss resized to `new_radius` through the public resize: the
/// result has the new wall, `inside` as its footprint in the block, and
/// `probes`.
fn resize_case(
    part: Part,
    new_radius: f64,
    inside: f64,
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    let mut topo = Topology::new();
    let body = build(&mut topo, part);
    let wall = boss_wall(&topo, body, part.radius);
    let resized = resize_cylindrical_face(&mut topo, body, wall, new_radius)
        .unwrap_or_else(|error| panic!("{label}: resize refused: {error}"));
    boss_wall(&topo, resized, new_radius);
    assert_body(
        &topo,
        resized,
        part_volume(part, new_radius, inside),
        probes,
        Validation::NoErrors,
        label,
    );
}

/// `part`'s boss resized to `new_radius` where the witness strip still
/// refuses: the resize either refuses and leaves the source as it was
/// ([`assert_source_untouched`]), or builds the body [`resize_case`] checks.
fn resize_case_or_refusal(
    part: Part,
    new_radius: f64,
    inside: f64,
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    let mut topo = Topology::new();
    let body = build(&mut topo, part);
    let wall = boss_wall(&topo, body, part.radius);
    if let Ok(resized) = resize_cylindrical_face(&mut topo, body, wall, new_radius) {
        boss_wall(&topo, resized, new_radius);
        assert_body(
            &topo,
            resized,
            part_volume(part, new_radius, inside),
            probes,
            Validation::NoErrors,
            label,
        );
    } else {
        assert_source_untouched(&topo, body, part, label);
    }
}

/// Seed 31, rung 3: the boss grows from r9 to r9.5, past the side it was
/// tangent to. The witness strip still refuses here.
#[test]
fn seed_31_boss_grows_past_its_tangent_side() {
    let r = 9.5;
    resize_case_or_refusal(
        SEED_31,
        r,
        // x ≥ 31 and y ≤ 70.5 about the centre (the second reflected).
        disc_quadrant(r, 31.0 - 32.25, 61.5 - 70.5),
        &[
            ([32.25, 70.8, 14.0], Inside),
            ([32.25, 71.2, 14.0], Outside),
            ([23.0, 61.5, 14.0], Inside),
            ([22.5, 61.5, 14.0], Outside),
            ([32.25, 61.5, 35.0], Inside),
        ],
        "seed 31 rung 3",
    );
}

/// Seed 441, rung 0: the boss shrinks from r18.75 to r11.25, off the side it
/// was tangent to. The witness strip still refuses here.
#[test]
fn seed_441_boss_shrinks_off_its_tangent_side() {
    let r = 11.25;
    resize_case_or_refusal(
        SEED_441,
        r,
        disc_quadrant(r, 11.5 - 20.25, -r - 1.0),
        &[
            ([10.0, 87.25, 14.0], Inside),
            ([5.0, 87.25, 14.0], Outside),
            ([20.25, 87.25, 40.0], Inside),
            ([20.25, 101.0, 40.0], Outside),
            ([11.7, 105.9, 14.0], Inside),
        ],
        "seed 441 rung 0",
    );
}

/// Seed 514, rungs 0 and 4: the boss shrinks to r5.5, off the corner it was
/// tangent to, and grows to r11, past the `x_max` side.
#[test]
fn seed_514_boss_shrinks_and_grows_through_its_tangent_corner() {
    let r = 5.5;
    resize_case(
        SEED_514,
        r,
        disc_quadrant(r, -r - 1.0, 0.0),
        &[
            ([51.25, -30.0, 13.0], Inside),
            ([51.25, -31.0, 13.0], Outside),
            ([51.25, -25.0, 35.0], Inside),
            ([51.25, -18.0, 35.0], Outside),
            ([60.4, -24.9, 13.0], Inside),
        ],
        "seed 514 rung 0",
    );
    let r = 11.0;
    resize_case(
        SEED_514,
        r,
        // y ≥ -25 and x ≤ 60.5 about the centre (the first reflected).
        disc_quadrant(r, 51.25 - 60.5, 0.0),
        &[
            ([61.5, -24.0, 13.0], Inside),
            ([62.4, -24.0, 13.0], Outside),
            ([51.25, -35.5, 13.0], Inside),
            ([51.25, -36.5, 13.0], Outside),
            ([51.25, -25.0, 35.0], Inside),
        ],
        "seed 514 rung 4",
    );
}

/// Seed 638, rungs 0 and 3: the boss shrinks to r6.5, off the side it was
/// tangent to, and grows to r11.25, past it.
#[test]
fn seed_638_boss_shrinks_and_grows_through_its_tangent_side() {
    let r = 6.5;
    resize_case(
        SEED_638,
        r,
        disc_quadrant(r, -r - 1.0, 36.0 - 40.25),
        &[
            ([32.25, 35.0, 14.0], Inside),
            ([32.25, 32.0, 14.0], Outside),
            ([32.25, 40.25, 35.0], Inside),
            ([32.25, 48.0, 35.0], Outside),
        ],
        "seed 638 rung 0",
    );
    let r = 11.25;
    resize_case(
        SEED_638,
        r,
        // y ≥ 36 and x ≤ 43 about the centre (the first reflected).
        disc_quadrant(r, 32.25 - 43.0, 36.0 - 40.25),
        &[
            ([43.3, 40.25, 14.0], Inside),
            ([43.6, 40.25, 14.0], Outside),
            ([32.25, 29.5, 14.0], Inside),
            ([32.25, 28.8, 14.0], Outside),
            ([32.25, 40.25, 35.0], Inside),
        ],
        "seed 638 rung 3",
    );
}
