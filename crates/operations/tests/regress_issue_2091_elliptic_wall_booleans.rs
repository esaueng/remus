//! Booleans on a cylinder stretched into an elliptic wall (#2091).
//!
//! A cylinder converted to B-splines (`convert_to_bspline`, the route the
//! transform's own refusal of skewed circle images names) and carried
//! through a non-uniform scale keeps the converted cylinder wall's NURBS
//! fingerprint: the matrix maps its exact rational net pole for pole. Stretched along the bisector of the
//! cylinder frame's x and y axes, the four cardinal poles stay at one
//! distance from the centre, and the boolean engine used to recognise the
//! ellipse as a circular cylinder of radius `√((1 + s²) / 2)`: a tool
//! outside the ellipse but inside that circle was taken for material, so an
//! exact-only fuse dropped it and an exact-only intersection returned it
//! whole. Under the exact-only policy every boolean must now be right or
//! refuse, never wrong, at three scales and two placements.
//!
//! The review of #2366 added a true wall the certificate must keep: a
//! converted cylinder far wider than tall, placed far from the origin,
//! halved by a slab across its axis.
//!
//! `solid_volume` declines a NURBS face closed in `u` on a range other than
//! `2π` with an edge crossing the parameter seam (the slab's halved wall);
//! the re-check of #2366 added the faces it must keep reading exactly: a
//! sheared sweep and a spring whose closed direction is rescaled to a unit
//! range, both whole bands whose seam lies on the carrier's own.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::FRAC_1_SQRT_2;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::exact_sweep::sweep_exact;
use remus_operations::heal::convert_to_bspline;
use remus_operations::helix::helical_sweep_in_place;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{is_watertight, tessellate_solid};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::builder::{make_circle_edge, make_line_edge};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::wire::{OrientedEdge, Wire};

const STRETCH: f64 = 2.0;
const HEIGHT: f64 = 3.0;

/// A scale of `s` along the unit vector `d` (`I + (s − 1) d dᵀ`).
fn stretch_along(d: Vec3, s: f64) -> Mat4 {
    let k = s - 1.0;
    let (x, y, z) = (d.x(), d.y(), d.z());
    Mat4([
        [1.0 + k * x * x, k * x * y, k * x * z, 0.0],
        [k * y * x, 1.0 + k * y * y, k * y * z, 0.0],
        [k * z * x, k * z * y, 1.0 + k * z * z, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// The cylinder wall's frame directions (stored on its carrier).
fn wall_frame(topo: &Topology, solid: SolidId) -> (Vec3, Vec3) {
    for fid in remus_topology::explorer::solid_faces(topo, solid).unwrap() {
        if let FaceSurface::Cylinder(cyl) = topo.face(fid).unwrap().surface() {
            return (cyl.x_axis(), cyl.y_axis());
        }
    }
    panic!("make_cylinder has a cylindrical wall");
}

struct Case {
    topo: Topology,
    blank: SolidId,
    /// Unit direction of the ellipse's long semi-axis (`STRETCH`).
    long: Vec3,
    /// Unit direction of its short semi-axis (1).
    short: Vec3,
    placement: Mat4,
}

/// A unit cylinder of height `HEIGHT` stretched by `STRETCH` along the
/// bisector of its frame's x and y axes, then scaled by `scale` and placed.
fn elliptic_blank(scale: f64, placed: bool) -> Case {
    let mut topo = Topology::new();
    let blank = make_cylinder(&mut topo, 1.0, HEIGHT).unwrap();
    let (x, y) = wall_frame(&topo, blank);
    let long = (x + y) * FRAC_1_SQRT_2;
    let short = Vec3::new(0.0, 0.0, 1.0).cross(long);
    convert_to_bspline(&mut topo, blank).unwrap();
    transform_solid(&mut topo, blank, &stretch_along(long, STRETCH)).unwrap();
    let placement = if placed {
        Mat4::translation(1e3, -2e3, 500.0) * Mat4::rotation_x(0.6) * Mat4::rotation_z(-0.3)
    } else {
        Mat4::identity()
    } * Mat4::scale(scale, scale, scale);
    transform_solid(&mut topo, blank, &placement).unwrap();
    Case {
        topo,
        blank,
        long,
        short,
        placement,
    }
}

impl Case {
    /// The volume of `solid` carried back to the unplaced, unscaled body:
    /// a second reading, independent of where the case is placed.
    fn unplaced_volume(&mut self, solid: SolidId) -> f64 {
        let back = self.placement.inverse().unwrap();
        transform_solid(&mut self.topo, solid, &back).unwrap();
        solid_volume(&self.topo, solid, 1e-3).unwrap_or(0.0)
    }

    /// The point `a·long + b·short + z·axis` of the unplaced body, placed.
    fn at(&self, a: f64, b: f64, z: f64) -> Point3 {
        let p = Point3::new(0.0, 0.0, z) + self.long * a + self.short * b;
        self.placement.mul_point(p)
    }

    /// A `0.2 × 0.2 × 1` box centred at `(a, b, 1.5)`, square to the axes.
    fn tool(&mut self, a: f64, b: f64) -> SolidId {
        let tool = make_box(&mut self.topo, 0.2, 0.2, 1.0).unwrap();
        let angle = self.long.y().atan2(self.long.x());
        let centre = Point3::new(0.0, 0.0, 0.0) + self.long * a + self.short * b;
        let frame = Mat4::translation(centre.x(), centre.y(), 1.0)
            * Mat4::rotation_z(angle)
            * Mat4::translation(-0.1, -0.1, 0.0);
        transform_solid(&mut self.topo, tool, &(self.placement * frame)).unwrap();
        tool
    }
}

fn exact() -> OperationContext {
    OperationContext::new().with_fallback(FallbackPolicy::ExactOnly)
}

/// Scale and placement of each case. A tool inside the ellipse is refused
/// by the exact engine everywhere today (on `main` too); the cases hold it
/// to never being answered wrong.
const CASES: [(f64, bool); 6] = [
    (1e-2, false),
    (1e-2, true),
    (1.0, false),
    (1.0, true),
    (1e2, false),
    (1e2, true),
];

const TOOL_VOLUME: f64 = 0.2 * 0.2 * 1.0;

/// The stretched blank's volume in closed form: an elliptic cylinder of
/// semi-axes `STRETCH` and 1, `HEIGHT` tall.
const BLANK_VOLUME: f64 = std::f64::consts::PI * STRETCH * HEIGHT;

/// Run `op` on the stretched blank and a tool centred at `(a, b)` (in the
/// blank's material when `tool_in_material`), and hold an accepted result
/// to `expected` (in units of the unscaled body, `None` for no material),
/// measured by `solid_volume` where the result stands and again carried
/// back to the unscaled body, or accept a typed exact-only refusal. At
/// least `min_exact` of the cases must be answered exactly.
fn exact_or_refused(
    op: BooleanOp,
    (a, b): (f64, f64),
    tool_in_material: bool,
    min_exact: usize,
    expected: Option<f64>,
) {
    // The measurement of the converted wall carries a bias of a few 1e-5 of
    // the blank; the tool is 2e-3 of it.
    let slack = 1e-4 * BLANK_VOLUME;
    let mut exact_answers = 0;
    for (scale, placed) in CASES {
        let mut case = elliptic_blank(scale, placed);
        let cube = scale.powi(3);
        let label = format!("{op:?} tool ({a}, {b}) scale {scale} placed {placed}");
        let blank = solid_volume(&case.topo, case.blank, 1e-3 * scale).unwrap() / cube;
        assert!(
            (blank - BLANK_VOLUME).abs() <= slack,
            "{label}: blank volume {blank}, expected {BLANK_VOLUME}"
        );
        let tool = case.tool(a, b);
        let result = boolean_with_context(&mut case.topo, op, case.blank, tool, &exact());
        let solid = match result {
            Ok(result) => result.solid,
            Err(OperationsError::ExactOnlyUnattainable { .. }) => continue,
            Err(e) => panic!("{label}: {e:?}"),
        };
        let probe = case.at(a, b, 1.5);
        let class = classify_point(&case.topo, solid, probe, 1e-3 * scale, 1e-7 * scale).unwrap();
        let in_place = solid_volume(&case.topo, solid, 1e-3 * scale).unwrap_or(0.0) / cube;
        let unplaced = case.unplaced_volume(solid);
        let expected = expected.unwrap_or(0.0);
        for (reading, volume) in [("in place", in_place), ("unplaced", unplaced)] {
            assert!(
                (volume - expected).abs() <= slack,
                "{label}: volume {volume} {reading}, expected {expected}"
            );
        }
        let inside = match op {
            BooleanOp::Cut => false,
            BooleanOp::Fuse => true,
            BooleanOp::Intersect => tool_in_material,
        };
        assert_eq!(
            class == PointClassification::Inside,
            inside,
            "{label}: tool centre classified {class:?}"
        );
        exact_answers += 1;
    }
    assert!(
        exact_answers >= min_exact,
        "{op:?} tool ({a}, {b}): {exact_answers} exact answers, expected at least {min_exact}"
    );
}

/// A box at 1.2..1.4 along the short semi-axis lies outside the ellipse
/// (which ends at 1) and inside the false circle of radius 1.58: air.
const AIR: (f64, f64) = (0.0, 1.3);

/// A box at 1.7..1.9 along the long semi-axis lies inside the ellipse
/// (which reaches 1.99 at its far corners) and outside the false circle.
const MATERIAL: (f64, f64) = (1.8, 0.0);

#[test]
fn cut_by_a_tool_outside_the_ellipse_keeps_the_blank() {
    exact_or_refused(BooleanOp::Cut, AIR, false, 6, Some(BLANK_VOLUME));
}

#[test]
fn fuse_with_a_tool_outside_the_ellipse_keeps_the_tool() {
    exact_or_refused(
        BooleanOp::Fuse,
        AIR,
        false,
        3,
        Some(BLANK_VOLUME + TOOL_VOLUME),
    );
}

#[test]
fn intersection_with_a_tool_outside_the_ellipse_is_empty() {
    exact_or_refused(BooleanOp::Intersect, AIR, false, 3, None);
}

#[test]
fn cut_by_a_tool_inside_the_ellipse_removes_it() {
    exact_or_refused(
        BooleanOp::Cut,
        MATERIAL,
        true,
        0,
        Some(BLANK_VOLUME - TOOL_VOLUME),
    );
}

#[test]
fn fuse_with_a_tool_inside_the_ellipse_keeps_the_blank() {
    exact_or_refused(BooleanOp::Fuse, MATERIAL, true, 0, Some(BLANK_VOLUME));
}

#[test]
fn intersection_with_a_tool_inside_the_ellipse_is_the_tool() {
    exact_or_refused(BooleanOp::Intersect, MATERIAL, true, 0, Some(TOOL_VOLUME));
}

/// A true cylinder converted to B-splines, radius 1000 and 0.03 tall, cut
/// by a slab across its axis through half its height (review of #2366),
/// placed where the review found it (turned and 1e6 out) and elsewhere.
///
/// Far out, the rounded ends of its short columns tilt them by about 1e-9;
/// an axis read from them put the rim 1.8e-6 off the wall's own ideal net,
/// the wall went unrecognised and the cut was refused
/// (`ExactOnlyUnattainable`, `NonManifoldResult` under the default policy).
/// Read from the rings' diameters, the axis certifies the wall and the cut
/// keeps the lower half exactly, under either policy.
///
/// The halved wall keeps the seam ruling `convert_to_bspline` put a quarter
/// turn round its carrier's parameter seam, and the face integrator, which
/// unwraps `u` by `2π`, read its full-turn trim as cancelling: `solid_volume`
/// read a third of the half (on `main` too, wherever the cut is placed but
/// the review's own placement, where the cut left an edge 80 off the wall).
/// It now declines such a face to the closed mesh.
#[test]
fn slab_across_a_short_wall_keeps_its_lower_half() {
    const RADIUS: f64 = 1000.0;
    const TALL: f64 = 0.03;
    let turn = Mat4::rotation_x(0.6) * Mat4::rotation_z(-0.3);
    let placements = [
        ("far, turned", Mat4::translation(1e6, -1e6, 5e5) * turn),
        ("near, turned", Mat4::translation(1e3, -1e3, 5e2) * turn),
        ("far", Mat4::translation(1e6, -1e6, 5e5)),
        ("turned", turn),
        ("unplaced", Mat4::identity()),
    ];
    let half = std::f64::consts::PI * RADIUS * RADIUS * 0.5 * TALL;
    for (place_label, place) in placements {
        for context in [exact(), OperationContext::new()] {
            let mut topo = Topology::new();
            let blank = make_cylinder(&mut topo, RADIUS, TALL).unwrap();
            convert_to_bspline(&mut topo, blank).unwrap();
            transform_solid(&mut topo, blank, &place).unwrap();
            let slab = make_box(&mut topo, 3.0 * RADIUS, 3.0 * RADIUS, 1.0).unwrap();
            let slab_frame = Mat4::translation(-1.5 * RADIUS, -1.5 * RADIUS, 0.5 * TALL);
            transform_solid(&mut topo, slab, &(place * slab_frame)).unwrap();
            let label = format!("{place_label}, {:?}", context.fallback);
            let result = boolean_with_context(&mut topo, BooleanOp::Cut, blank, slab, &context)
                .unwrap_or_else(|e| panic!("{label}: the slab cut was refused: {e:?}"));
            assert!(
                matches!(result.quality, BooleanQuality::Exact),
                "{label}: {:?}",
                result.quality
            );
            // The volume where the result stands, against the closed form.
            let volume = solid_volume(&topo, result.solid, 1e-3).unwrap();
            assert!(
                (volume - half).abs() <= 1e-5 * half,
                "{label}: solid_volume {volume}, expected {half}"
            );
            // A closed display mesh holds the same half: chords of
            // deflection 0.5 on a rim of radius 1000 cut 1e-3 of it.
            let mesh = tessellate_solid(&topo, result.solid, 0.5).unwrap();
            assert!(is_watertight(&mesh), "{label}: open result mesh");
            let base = mesh.positions[0];
            let mesh_volume: f64 = mesh
                .indices
                .chunks(3)
                .map(|t| {
                    let a = mesh.positions[t[0] as usize] - base;
                    let b = mesh.positions[t[1] as usize] - base;
                    let c = mesh.positions[t[2] as usize] - base;
                    a.dot(b.cross(c)) / 6.0
                })
                .sum();
            assert!(
                (mesh_volume - half).abs() <= 1e-3 * half,
                "{label}: mesh volume {mesh_volume}, expected {half}"
            );
            for k in 0..8 {
                let angle = f64::from(k) * std::f64::consts::FRAC_PI_4;
                let (s, c) = angle.sin_cos();
                for (radial, height, inside) in [
                    (0.5, 0.25, true),
                    (0.99, 0.25, true),
                    (0.5, 0.75, false),
                    (1.01, 0.25, false),
                ] {
                    let local =
                        Point3::new(radial * RADIUS * c, radial * RADIUS * s, height * TALL);
                    let class =
                        classify_point(&topo, result.solid, place.mul_point(local), 0.5, 1e-7)
                            .unwrap();
                    assert_eq!(
                        class == PointClassification::Inside,
                        inside,
                        "{label}: {local:?} classified {class:?}"
                    );
                }
            }
        }
    }
}

/// A tool straddling the ellipse: the box at `(0, 1.0)` reaches from 0.9 to
/// 1.1 along the short semi-axis, across the wall.
const STRADDLE: (f64, f64) = (0.0, 1.0);

/// A tool about the blank's own axis, deep in its material.
const CENTRE: (f64, f64) = (0.0, 0.0);

/// The part of the straddling tool inside the ellipse, by the midpoint
/// rule over the tool's width (its depth is `1 − a²/4` under the root).
fn straddle_inside() -> f64 {
    const STEPS: usize = 20_000;
    let step = 0.2 / STEPS as f64;
    (0..STEPS)
        .map(|i| {
            let a = -0.1 + (i as f64 + 0.5) * step;
            let reach = (1.0 - a * a / (STRETCH * STRETCH)).sqrt().min(1.1);
            (reach - 0.9).max(0.0) * step
        })
        .sum::<f64>()
}

/// The result's volume in units of the unscaled body, `None` for no
/// material.
fn expected_volume(op: BooleanOp, tool: (f64, f64)) -> Option<f64> {
    let inside = if tool == AIR {
        0.0
    } else if tool == STRADDLE {
        straddle_inside()
    } else {
        TOOL_VOLUME
    };
    let volume = match op {
        BooleanOp::Fuse => BLANK_VOLUME + TOOL_VOLUME - inside,
        BooleanOp::Cut => BLANK_VOLUME - inside,
        BooleanOp::Intersect => inside,
    };
    (volume > 0.0).then_some(volume)
}

/// Area vector, area, directed-edge imbalance and volume (about the mesh's
/// first vertex) of a triangle mesh.
fn mesh_census(mesh: &remus_operations::tessellate::TriangleMesh) -> (Vec3, f64, usize, f64) {
    let origin = mesh.positions[0];
    let mut area_vector = Vec3::new(0.0, 0.0, 0.0);
    let mut area = 0.0;
    let mut volume = 0.0;
    let mut directed = std::collections::BTreeMap::<(u32, u32), i32>::new();
    for t in mesh.indices.chunks_exact(3) {
        let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize] - origin);
        let n = (b - a).cross(c - a) * 0.5;
        area_vector += n;
        area += n.length();
        volume += a.dot(b.cross(c)) / 6.0;
        for k in 0..3 {
            let (from, to) = (t[k], t[(k + 1) % 3]);
            *directed.entry((from.min(to), from.max(to))).or_default() +=
                if from < to { 1 } else { -1 };
        }
    }
    let imbalance = directed.values().filter(|&&count| count != 0).count();
    (area_vector, area, imbalance, volume)
}

/// Review of #2366 (finding 3): under the default policy, the booleans the
/// exact engine refuses on the stretched blank go to the mesh fallback.
/// There a thin planar face 2e3 from the origin, its long sides sampled at
/// collinear points, was wound backwards by the planar tessellator, which
/// read the winding of a whole face from its first triangle (a sliver whose
/// sign is rounding): the fuse with the tool in the air measured 664 where
/// it holds 18.89, its display mesh 14 directed edges out of balance, and
/// every fallback result at that placement read wrong (on `main` too, for
/// the tool in the material, which `main` already sent there).
///
/// Every result, at the review's placements (scales 1 and 1e-2, turned and
/// 1e3 out) and unplaced, in both operand orders, must be a closed,
/// consistently wound solid that `solid_volume` measures where it stands
/// within the disclosed approximation of the closed form, classifying
/// material where it is certain; or be refused with the arena unchanged.
/// The fallback meshes the operands at its absolute deflection (0.1), so
/// the disclosed approximation is that deflection times the result's area:
/// at scale 1e-2 the deflection is wider than the body (a 1e-2 ellipse
/// becomes a coarse inscribed polygon about a tenth short of it), and only
/// what that polygon cannot move is held there. Under the exact-only
/// policy the same booleans stay exact or refused.
#[test]
fn approximate_results_are_closed_and_measured_where_they_stand() {
    let mut air_fuses = 0;
    for (scale, placed) in [(1.0, true), (1e-2, true), (1.0, false)] {
        for tool_at in [AIR, MATERIAL, STRADDLE, CENTRE] {
            for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
                for swap in [false, true] {
                    if swap && op == BooleanOp::Cut {
                        continue;
                    }
                    let mut case = elliptic_blank(scale, placed);
                    let tool = case.tool(tool_at.0, tool_at.1);
                    let (a, b) = if swap {
                        (tool, case.blank)
                    } else {
                        (case.blank, tool)
                    };
                    let label = format!(
                        "{op:?} tool {tool_at:?} swap {swap} scale {scale} placed {placed}"
                    );
                    let before = format!("{:?}", case.topo.to_image());
                    match boolean_with_context(&mut case.topo, op, a, b, &exact()) {
                        Ok(result) => assert_eq!(result.quality, BooleanQuality::Exact, "{label}"),
                        Err(OperationsError::ExactOnlyUnattainable { .. }) => assert_eq!(
                            format!("{:?}", case.topo.to_image()),
                            before,
                            "{label}: exact-only refusal changed the arena"
                        ),
                        Err(e) => panic!("{label}: exact-only {e:?}"),
                    }
                    let mut case = elliptic_blank(scale, placed);
                    let tool = case.tool(tool_at.0, tool_at.1);
                    let (a, b) = if swap {
                        (tool, case.blank)
                    } else {
                        (case.blank, tool)
                    };
                    let before = format!("{:?}", case.topo.to_image());
                    let result = match boolean_with_context(
                        &mut case.topo,
                        op,
                        a,
                        b,
                        &OperationContext::new(),
                    ) {
                        Ok(result) => result,
                        Err(e) => {
                            assert_eq!(
                                format!("{:?}", case.topo.to_image()),
                                before,
                                "{label}: refusal {e:?} changed the arena"
                            );
                            continue;
                        }
                    };
                    if tool_at == AIR && op == BooleanOp::Fuse {
                        air_fuses += 1;
                    }
                    let deflection = match result.quality {
                        BooleanQuality::Exact => 0.0,
                        BooleanQuality::Approximate { deflection } => deflection,
                    };
                    let cube = scale.powi(3);
                    let in_place = solid_volume(&case.topo, result.solid, 1e-3 * scale).unwrap();
                    let Some(expected) = expected_volume(op, tool_at) else {
                        assert!(in_place.abs() <= 1e-9 * cube, "{label}: volume {in_place}");
                        continue;
                    };
                    let mesh = tessellate_solid(&case.topo, result.solid, 1e-3 * scale).unwrap();
                    assert!(is_watertight(&mesh), "{label}: open mesh");
                    let (area_vector, area, imbalance, mesh_volume) = mesh_census(&mesh);
                    assert_eq!(imbalance, 0, "{label}: directed edges out of balance");
                    assert!(
                        area_vector.length() <= 1e-9 * area,
                        "{label}: area vector {} of area {area}",
                        area_vector.length()
                    );
                    let bound = deflection * area / cube + 1e-4 * BLANK_VOLUME;
                    let volume = in_place / cube;
                    assert!(
                        (volume - expected).abs() <= bound,
                        "{label}: volume {volume} where it stands, expected {expected} ± {bound}"
                    );
                    if deflection > 0.0 {
                        // Planar faces only: the display mesh is the solid.
                        assert!(
                            (mesh_volume - in_place).abs() <= 1e-9 * in_place,
                            "{label}: mesh {mesh_volume}, solid_volume {in_place}"
                        );
                    }
                    // Material probes, each with its clearance from both
                    // operands' boundaries in the unscaled body: held where
                    // the clearance exceeds the deflection. The air tool's
                    // centre lies outside the convex blank, which no
                    // inscribed polygon can reach, so it is always held.
                    let tool_inside =
                        op != BooleanOp::Cut && (op == BooleanOp::Fuse || tool_at != AIR);
                    let probes = [
                        ((-1.0, 0.0, 0.5), 0.4, op != BooleanOp::Intersect),
                        ((0.0, -1.5, 1.5), 0.5, false),
                        (
                            (tool_at.0, tool_at.1, 1.5),
                            if tool_at == AIR { f64::INFINITY } else { 0.0 },
                            tool_inside,
                        ),
                    ];
                    for ((pa, pb, pz), clearance, inside) in probes {
                        if clearance * scale <= deflection {
                            continue;
                        }
                        let class = classify_point(
                            &case.topo,
                            result.solid,
                            case.at(pa, pb, pz),
                            1e-3 * scale,
                            1e-7 * scale,
                        )
                        .unwrap();
                        assert_eq!(
                            class == PointClassification::Inside,
                            inside,
                            "{label}: ({pa}, {pb}, {pz}) classified {class:?}"
                        );
                    }
                }
            }
        }
    }
    assert_eq!(air_fuses, 6, "the air-tool fuses must all be answered");
}

/// A planar disc of `radius` about `center`, square to `normal`, bounded by
/// one whole circle edge.
fn circle_face(topo: &mut Topology, center: Point3, normal: Vec3, radius: f64) -> FaceId {
    let edge = make_circle_edge(topo, center, normal, radius, 1e-7).unwrap();
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    let normal = normal.normalize().unwrap();
    topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal,
            d: normal.dot(Vec3::new(center.x(), center.y(), center.z())),
        },
    ))
}

/// Divides the `u` knots of every NURBS face of `solid` closed in `u` over
/// `[0, 2π]` by `2π`, keeping its poles, weights and edges: the same surface
/// on a unit range, as a translator writing normalised knots leaves it.
/// Returns how many faces it rescaled.
fn rescale_closed_u_to_unit_range(topo: &mut Topology, solid: SolidId) -> usize {
    let tau = std::f64::consts::TAU;
    let mut rescaled = 0;
    for face in solid_faces(topo, solid).unwrap() {
        let FaceSurface::Nurbs(s) = topo.face(face).unwrap().surface() else {
            continue;
        };
        let (u0, u1) = s.domain_u();
        if !s.is_periodic_u() || u0.abs() > 1e-12 || (u1 - tau).abs() > 1e-12 {
            continue;
        }
        let unit = NurbsSurface::new(
            s.degree_u(),
            s.degree_v(),
            s.knots_u().iter().map(|k| k / tau).collect(),
            s.knots_v().to_vec(),
            s.control_points().to_vec(),
            s.weights().to_vec(),
        )
        .unwrap();
        assert!(
            unit.is_periodic_u(),
            "the rescaled carrier stays closed in u"
        );
        topo.face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(unit));
        rescaled += 1;
    }
    rescaled
}

fn relative(measured: f64, exact: f64) -> f64 {
    (measured - exact).abs() / exact.abs()
}

/// A radius-2 circle square to x swept along `(0, 0, 0) → (10, 5, 0)`: one
/// sheared NURBS side, a whole band whose seam lies on its carrier's own,
/// rescaled to a unit `u` range. The face integrals read it at every
/// deflection as `40π` (the disc times the run along its normal); the seam
/// gate once sent it to the mesh, 5e-6 short at deflection 0.05 (re-check
/// of #2366).
#[test]
fn a_unit_range_sheared_sweep_reads_its_closed_form() {
    let mut topo = Topology::new();
    let profile = circle_face(
        &mut topo,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        2.0,
    );
    let path = make_line_edge(
        &mut topo,
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 5.0, 0.0),
        1e-7,
    )
    .unwrap();
    let solid = sweep_exact(&mut topo, profile, &[path]).unwrap();
    assert_eq!(rescale_closed_u_to_unit_range(&mut topo, solid), 1);
    let exact = 40.0 * std::f64::consts::PI;
    for deflection in [0.05, 0.01, 1e-3] {
        let volume = solid_volume(&topo, solid, deflection).unwrap();
        assert!(
            relative(volume, exact) < 1e-12,
            "deflection {deflection}: {volume} vs {exact}"
        );
    }
}

/// The spring of the in-place helical sweep's own tests (a radius-1.5 wire
/// 12 from the axis, pitch 5, three turns), its closed direction rescaled
/// to a unit range: `162π²` (the wire's section times its centre's three
/// turns) at every deflection, where the seam gate once read 1598.4961.
#[test]
fn a_unit_range_spring_reads_its_closed_form() {
    let mut topo = Topology::new();
    let profile = circle_face(
        &mut topo,
        Point3::new(12.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        1.5,
    );
    let solid = helical_sweep_in_place(
        &mut topo,
        profile,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        5.0,
        3.0,
    )
    .unwrap();
    let before = solid_volume(&topo, solid, 0.05).unwrap();
    assert_eq!(rescale_closed_u_to_unit_range(&mut topo, solid), 1);
    let exact = 162.0 * std::f64::consts::PI * std::f64::consts::PI;
    assert!(relative(before, exact) < 1e-9, "{before} vs {exact}");
    for deflection in [0.05, 0.01] {
        let volume = solid_volume(&topo, solid, deflection).unwrap();
        assert!(
            relative(volume, exact) < 1e-9,
            "deflection {deflection}: {volume} vs {exact}"
        );
    }
}

/// The periodic wall of a shallow converted cylinder cut in half by a
/// slab. The whole rim crosses the carrier's seam in the middle of an
/// edge. Check the integrated mass, centroid and principal moments against
/// a cylinder of half the height, including a reversed carrier chart.
#[test]
fn mass_properties_of_a_halved_unit_range_wall() {
    const RADIUS: f64 = 1000.0;
    const TALL: f64 = 0.03;
    let height = TALL * 0.5;
    let half = std::f64::consts::PI * RADIUS * RADIUS * height;
    let axial = half * RADIUS * RADIUS * 0.5;
    let transverse = half * (3.0 * RADIUS * RADIUS + height * height) / 12.0;
    let turn = Mat4::rotation_x(0.6) * Mat4::rotation_z(-0.3);
    for place in [Mat4::translation(1e6, -1e6, 5e5) * turn, Mat4::identity()] {
        for reversed in [false, true] {
            let (mut topo, solid) = halved_wall(RADIUS, TALL, place);
            if reversed {
                reverse_wall_parameterization(&mut topo, solid);
            }
            #[cfg(feature = "perf-counters")]
            let _ = remus_check::perf::take_nurbs_trim_projections();
            let props = remus_operations::measure::mass_properties(&topo, solid).unwrap();
            #[cfg(feature = "perf-counters")]
            {
                let projections = remus_check::perf::take_nurbs_trim_projections();
                // The two 128-sample rims and the doubled seam, plus
                // endpoint checks for any chorded carrier iso edges.
                assert!(
                    (256..=266).contains(&projections),
                    "{projections} projections"
                );
            }
            let mass = props.mass;
            assert!(
                (mass - half).abs() <= 1e-5 * half,
                "mass_properties {mass}, expected {half}"
            );
            let center = place.mul_point(Point3::new(0.0, 0.0, height * 0.5));
            // The first moments cancel terms on the scale of the radius
            // to recover the centroid of this 0.015-high solid.
            let center_error = (props.center - center).length();
            assert!(
                center_error <= 2e-4 * height,
                "center {:?}, expected {center:?}, error {center_error:e}, reversed {reversed}",
                props.center
            );
            let (moments, _) = props.principal_inertia();
            for (moment, expected) in moments.into_iter().zip([transverse, transverse, axial]) {
                assert!(relative(moment, expected) <= 1e-5, "{moment} vs {expected}");
            }
        }
    }
}

/// The converted cylinder of radius `radius` and height `tall`, placed by
/// `place`, halved by a slab across its axis (the true wall of the review of
/// #2366): its NURBS wall, closed in `u` on a unit range, keeps the lower
/// half, `π r² tall / 2`.
fn halved_wall(radius: f64, tall: f64, place: Mat4) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let blank = make_cylinder(&mut topo, radius, tall).unwrap();
    convert_to_bspline(&mut topo, blank).unwrap();
    transform_solid(&mut topo, blank, &place).unwrap();
    let slab = make_box(&mut topo, 3.0 * radius, 3.0 * radius, 1.0).unwrap();
    let slab_frame = Mat4::translation(-1.5 * radius, -1.5 * radius, 0.5 * tall);
    transform_solid(&mut topo, slab, &(place * slab_frame)).unwrap();
    let result = boolean_with_context(
        &mut topo,
        BooleanOp::Cut,
        blank,
        slab,
        &OperationContext::new(),
    )
    .unwrap();
    (topo, result.solid)
}

/// The solid's one NURBS face and its carrier.
fn nurbs_wall(topo: &Topology, solid: SolidId) -> (FaceId, NurbsSurface) {
    for face in solid_faces(topo, solid).unwrap() {
        if let FaceSurface::Nurbs(s) = topo.face(face).unwrap().surface() {
            return (face, s.clone());
        }
    }
    panic!("the halved wall stays NURBS");
}

/// Splits every curved edge of the wall's outer wire where it crosses the
/// carrier's parameter seam, moved along the edge by `offset` of its
/// parameter range, in every face that uses it: the crossing found on 256
/// samples and bisected on the projected `u`, the new vertex on the curve
/// and both pieces keeping the curve, its tolerance and their share of its
/// trim. Returns how many edges it split.
fn split_rims_at_the_seam(topo: &mut Topology, solid: SolidId, offset: f64) -> usize {
    use remus_math::nurbs::projection::project_point_to_surface;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;
    let (wall, carrier) = nurbs_wall(topo, solid);
    let (u0, u1) = carrier.domain_u();
    let period = u1 - u0;
    let outer = topo.face(wall).unwrap().outer_wire();
    let edges: Vec<_> = topo
        .wire(outer)
        .unwrap()
        .edges()
        .iter()
        .map(OrientedEdge::edge)
        .collect();
    let mut replaced = Vec::new();
    for id in edges {
        let edge = topo.edge(id).unwrap().clone();
        if matches!(edge.curve(), EdgeCurve::Line) {
            continue;
        }
        let (t0, t1) = edge.strict_domain().unwrap();
        let a = topo.vertex(edge.start()).unwrap().point();
        let b = topo.vertex(edge.end()).unwrap().point();
        let u = |t: f64| {
            let point = edge.curve().evaluate_with_endpoints(t, a, b);
            project_point_to_surface(&carrier, point, 1e-9).unwrap().u
        };
        let steps = 256;
        let Some((mut lo, mut hi)) = (1..steps - 1)
            .map(|k| {
                let at = |k: i32| t0 + (t1 - t0) * f64::from(k) / f64::from(steps);
                (at(k), at(k + 1))
            })
            .find(|&(ta, tb)| (u(tb) - u(ta)).abs() > 0.5 * period)
        else {
            continue;
        };
        let u_lo = u(lo);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if (u(mid) - u_lo).abs() > 0.5 * period {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        let split = 0.5 * (lo + hi) + offset * (t1 - t0);
        let point = edge.curve().evaluate_with_endpoints(split, a, b);
        let middle = topo.add_vertex(Vertex::new(point, 1e-7));
        let mut first = Edge::new(edge.start(), middle, edge.curve().clone());
        first.set_trim(Some((t0, split)));
        first.set_tolerance(edge.tolerance()).unwrap();
        let mut second = Edge::new(middle, edge.end(), edge.curve().clone());
        second.set_trim(Some((split, t1)));
        second.set_tolerance(edge.tolerance()).unwrap();
        replaced.push((id, topo.add_edge(first), topo.add_edge(second)));
    }
    for face in solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        let wires: Vec<_> = std::iter::once(data.outer_wire())
            .chain(data.inner_wires().iter().copied())
            .collect();
        let mut changed = false;
        let mut rebuilt = Vec::new();
        for wire in wires {
            let stored = topo.wire(wire).unwrap();
            let closed = stored.is_closed();
            let mut uses = Vec::new();
            let mut hit = false;
            for oriented in stored.edges() {
                match replaced.iter().find(|r| r.0 == oriented.edge()) {
                    Some(&(_, first, second)) => {
                        hit = true;
                        if oriented.is_forward() {
                            uses.push(OrientedEdge::new(first, true));
                            uses.push(OrientedEdge::new(second, true));
                        } else {
                            uses.push(OrientedEdge::new(second, false));
                            uses.push(OrientedEdge::new(first, false));
                        }
                    }
                    None => uses.push(*oriented),
                }
            }
            if hit {
                changed = true;
                rebuilt.push(topo.add_wire(Wire::new(uses, closed).unwrap()));
            } else {
                rebuilt.push(wire);
            }
        }
        if changed {
            topo.set_face_boundary_wires(face, rebuilt[0], rebuilt[1..].to_vec())
                .unwrap();
        }
    }
    replaced.len()
}

/// Reverses the wall's `v` parameterization, its wires' traversal and its
/// face orientation together: the same surface, wound the same way.
fn reverse_wall_parameterization(topo: &mut Topology, solid: SolidId) {
    let (wall, s) = nurbs_wall(topo, solid);
    let (a, b) = s.domain_v();
    let reversed = NurbsSurface::new(
        s.degree_u(),
        s.degree_v(),
        s.knots_u().to_vec(),
        s.knots_v().iter().rev().map(|k| a + b - k).collect(),
        s.control_points()
            .iter()
            .map(|row| row.iter().rev().copied().collect())
            .collect(),
        s.weights()
            .iter()
            .map(|row| row.iter().rev().copied().collect())
            .collect(),
    )
    .unwrap();
    let flag = topo.face(wall).unwrap().is_reversed();
    topo.face_mut(wall)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(reversed));
    topo.face_mut(wall).unwrap().set_reversed(!flag);
    let data = topo.face(wall).unwrap();
    let wires: Vec<_> = std::iter::once(data.outer_wire())
        .chain(data.inner_wires().iter().copied())
        .collect();
    let mut rebuilt = Vec::new();
    for wire in wires {
        let stored = topo.wire(wire).unwrap();
        let closed = stored.is_closed();
        let uses = stored
            .edges()
            .iter()
            .rev()
            .map(|oriented| OrientedEdge::new(oriented.edge(), !oriented.is_forward()))
            .collect();
        rebuilt.push(topo.add_wire(Wire::new(uses, closed).unwrap()));
    }
    topo.set_face_boundary_wires(wall, rebuilt[0], rebuilt[1..].to_vec())
        .unwrap();
}

/// The halved wall with both rims split where they cross the carrier's
/// seam (the NURBS rim near a quarter of its range, the circle near `3π/2`),
/// as built and with its `v`, wires and orientation reversed together, at
/// the split and at near-seam splits either side of it (from 1e-12 of the
/// rim's range, inside the tolerance contract's reach of the seam, out to
/// 1e-4), at three scales, placed a thousand radii out and not, read at a
/// millionth of the radius (0.001 at radius 1000, the re-check's fixture,
/// which must read 47123.88980 to 1e-5). Each is a valid solid of the same
/// half. `solid_volume` read the reversed wall's split at the seam as a
/// third of it (15707.96 placed, 47096.36 unplaced, re-check of #2366): its
/// seam gate skipped samples on the seam and compared samples within each
/// edge only. Every reading must now be the half: from the face integrals
/// where they read the boundary as it is, from the closed mesh otherwise.
#[test]
fn rims_split_at_the_seam_read_their_half() {
    let turn = Mat4::rotation_x(0.6) * Mat4::rotation_z(-0.3);
    for (radius, tall) in [(1000.0, 0.03), (1.0, 0.25), (0.01, 0.002)] {
        let half = std::f64::consts::PI * radius * radius * 0.5 * tall;
        let deflection = 1e-6 * radius;
        // At radius 1000 the closed mesh reads the half to 6e-7. The smaller
        // walls' split rims mesh open at this deflection and the mesh clamps
        // coarser: 2.4502e-5 short at radius 1, 3.0639e-5 (1.9501e-5
        // unplaced) at radius 0.01, bit for bit what 739093bed reads on the
        // same fixtures where its gate sent them to the mesh too. Its
        // misreads of the reversed splits were 5.84e-4 and two thirds short.
        let bound = if radius >= 1000.0 { 1e-5 } else { 5e-5 };
        // Placed a thousand radii out, as the radius-1000 wall is at 1e6:
        // further out, a small wall's split rims mesh open at a deflection of
        // a millionth of its radius and the mesh clamps coarser.
        let far = 1e3 * radius;
        for (place_label, place) in [
            (
                "far, turned",
                Mat4::translation(far, -far, 0.5 * far) * turn,
            ),
            ("unplaced", Mat4::identity()),
        ] {
            for (offset, reversals) in [
                (0.0, [false, true].as_slice()),
                (1e-12, &[true]),
                (-1e-9, &[true]),
                (1e-6, &[false]),
                (-1e-4, &[true]),
            ] {
                for &reverse in reversals {
                    let label = format!(
                        "radius {radius}, {place_label}, offset {offset:e}, reversed {reverse}"
                    );
                    let (mut topo, solid) = halved_wall(radius, tall, place);
                    assert_eq!(
                        split_rims_at_the_seam(&mut topo, solid, offset),
                        2,
                        "{label}"
                    );
                    if reverse {
                        reverse_wall_parameterization(&mut topo, solid);
                    }
                    assert!(
                        remus_operations::validate::validate_solid(&topo, solid)
                            .unwrap()
                            .is_valid(),
                        "{label}: the fixture is a valid solid"
                    );
                    let volume = solid_volume(&topo, solid, deflection).unwrap();
                    assert!(
                        relative(volume, half) <= bound,
                        "{label}: solid_volume {volume}, expected {half}"
                    );
                }
            }
        }
    }
}

/// The unit-range sheared sweep with its straight seam's stored trim set to
/// `[0, 0.5]`: `strict_domain` refuses it (a line's span is `[0, 1]`), so the
/// seam certificate declines the side face before the full-turn band's
/// structural reading, which once took it as a whole band and read `40π`
/// through a seam the topology no longer establishes (re-check of #2366).
/// Before the corruption the side passes.
#[test]
fn a_seam_without_an_authoritative_domain_is_declined_first() {
    use remus_check::properties::face_integrator::nurbs_trim_steps_across_period;
    use remus_topology::edge::EdgeCurve;
    let mut topo = Topology::new();
    let profile = circle_face(
        &mut topo,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        2.0,
    );
    let path = make_line_edge(
        &mut topo,
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 5.0, 0.0),
        1e-7,
    )
    .unwrap();
    let solid = sweep_exact(&mut topo, profile, &[path]).unwrap();
    assert_eq!(rescale_closed_u_to_unit_range(&mut topo, solid), 1);
    let (side, _) = nurbs_wall(&topo, solid);
    assert!(!nurbs_trim_steps_across_period(&topo, side).unwrap());
    let outer = topo.face(side).unwrap().outer_wire();
    let seam = topo
        .wire(outer)
        .unwrap()
        .edges()
        .iter()
        .map(OrientedEdge::edge)
        .find(|&e| matches!(topo.edge(e).unwrap().curve(), EdgeCurve::Line))
        .unwrap();
    topo.edge_mut(seam).unwrap().set_trim(Some((0.0, 0.5)));
    assert!(topo.edge(seam).unwrap().strict_domain().is_err());
    assert!(nurbs_trim_steps_across_period(&topo, side).unwrap());
}

/// A cylinder of radius 1000 and height 0.015 whose side face is put on a
/// unit-range NURBS carrier twice as tall as the side reaches either way
/// (`CylindricalSurface::to_nurbs(−0.03, 0.03)`), its frame's reference
/// direction turned `seam_turn` about the axis from the side's own seam
/// ruling, keeping the side's rims and seam, the seam ruling then split
/// into `segments` lines used each way, and the solid placed by `place`.
fn band_on_a_taller_carrier(
    place: Mat4,
    seam_turn: f64,
    segments: usize,
) -> (Topology, SolidId, FaceId) {
    use remus_math::surfaces::CylindricalSurface;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 1000.0, 0.015).unwrap();
    let carrier = CylindricalSurface::with_ref_dir(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        1000.0,
        Vec3::new(seam_turn.cos(), seam_turn.sin(), 0.0),
    )
    .unwrap()
    .to_nurbs(-0.03, 0.03)
    .unwrap();
    let side = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    topo.face_mut(side)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(carrier));
    if segments > 1 {
        let stored = topo
            .wire(topo.face(side).unwrap().outer_wire())
            .unwrap()
            .clone();
        let seam = stored
            .edges()
            .iter()
            .map(OrientedEdge::edge)
            .find(|&e| matches!(topo.edge(e).unwrap().curve(), EdgeCurve::Line))
            .unwrap();
        let (a, b) = {
            let edge = topo.edge(seam).unwrap();
            (edge.start(), edge.end())
        };
        let (pa, pb) = (
            topo.vertex(a).unwrap().point(),
            topo.vertex(b).unwrap().point(),
        );
        let mut vertices = vec![a];
        for k in 1..segments {
            #[allow(clippy::cast_precision_loss)]
            let t = k as f64 / segments as f64;
            vertices.push(topo.add_vertex(Vertex::new(pa + (pb - pa) * t, 1e-7)));
        }
        vertices.push(b);
        let pieces: Vec<_> = vertices
            .windows(2)
            .map(|w| topo.add_edge(Edge::new(w[0], w[1], EdgeCurve::Line)))
            .collect();
        let mut uses = Vec::new();
        for oriented in stored.edges() {
            if oriented.edge() != seam {
                uses.push(*oriented);
            } else if oriented.is_forward() {
                uses.extend(pieces.iter().map(|&e| OrientedEdge::new(e, true)));
            } else {
                uses.extend(pieces.iter().rev().map(|&e| OrientedEdge::new(e, false)));
            }
        }
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        topo.set_face_boundary_wires(side, wire, vec![]).unwrap();
    }
    transform_solid(&mut topo, solid, &place).unwrap();
    (topo, solid, side)
}

/// The re-check of d498eec7: the side of a radius-1000 cylinder 0.015 tall
/// on a carrier reaching 0.03 past it either way, its rims and paired seam
/// kept, placed by `T(1e6, −1e6, 5e5) · Rx(0.6) · Rz(−0.3)` and not, as
/// built and with `v`, wires and orientation reversed together. Its seam
/// samples all read `u = 0`, so the rule's outline runs back across the
/// chart from each rim's end: placed, it encloses a sliver and the rule read
/// the side as empty (`solid_volume` 15707.96355 and 15707.96363 reversed,
/// a third of the solid); unplaced, it collapses and the rule integrated
/// the window it spans, `u ∈ [0, 0.992]` (2.1e-6 short). The certificate,
/// which compared seam neighbours with an image instead of the rule's
/// samples, passed both. It now reads the rule's own outline and window and
/// declines the side, whose closed mesh reads the solid to 6.2e-7.
#[test]
fn a_band_on_a_taller_carrier_is_read_whole_or_declined() {
    use remus_check::properties::face_integrator::nurbs_trim_steps_across_period;
    let exact = std::f64::consts::PI * 1e6 * 0.015;
    let turn = Mat4::rotation_x(0.6) * Mat4::rotation_z(-0.3);
    for (label, place) in [
        ("placed", Mat4::translation(1e6, -1e6, 5e5) * turn),
        ("unplaced", Mat4::identity()),
    ] {
        for reverse in [false, true] {
            let (mut topo, solid, _) = band_on_a_taller_carrier(place, 0.0, 1);
            if reverse {
                reverse_wall_parameterization(&mut topo, solid);
            }
            let (side, _) = nurbs_wall(&topo, solid);
            assert!(
                remus_operations::validate::validate_solid(&topo, solid)
                    .unwrap()
                    .is_valid(),
                "{label}, reversed {reverse}: the fixture is a valid solid"
            );
            assert!(
                nurbs_trim_steps_across_period(&topo, side).unwrap(),
                "{label}, reversed {reverse}: the rule's reading is not the band"
            );
            let volume = solid_volume(&topo, solid, 1e-3).unwrap();
            assert!(
                relative(volume, exact) <= 1e-5,
                "{label}, reversed {reverse}: solid_volume {volume}, expected {exact}"
            );
        }
    }
}

/// A seam-aligned ruling can project to the same image on both traversals.
/// Lifting one use restores the band even when the resulting outline fits
/// entirely inside the native knot domain.
#[test]
fn a_band_on_a_taller_carrier_preserves_mass_centroid_and_inertia() {
    let (radius, height) = (1000.0_f64, 0.015_f64);
    let volume_exact = std::f64::consts::PI * radius.powi(2) * height;
    let axial = volume_exact * radius.powi(2) * 0.5;
    let transverse = volume_exact * (3.0 * radius.powi(2) + height.powi(2)) / 12.0;
    let translation = Mat4::translation(1e6, -1e6, 5e5);
    let rotation = Mat4::rotation_x(0.6) * Mat4::rotation_z(-0.3);
    let mut failures = Vec::new();
    for (placement, place) in [
        ("origin", Mat4::identity()),
        ("rotated", rotation),
        ("translated", translation),
        ("translated and rotated", translation * rotation),
    ] {
        let center = place.mul_point(Point3::new(0.0, 0.0, height * 0.5));
        let axis = [place.0[0][2], place.0[1][2], place.0[2][2]];
        for (turn, segments) in [(0.0, 1), (0.0, 2), (0.0, 3), (0.3, 1), (0.3, 3)] {
            for reversed in [false, true] {
                let (mut topo, solid, _) = band_on_a_taller_carrier(place, turn, segments);
                if reversed {
                    reverse_wall_parameterization(&mut topo, solid);
                }
                let props = remus_operations::measure::mass_properties(&topo, solid).unwrap();
                let volume = solid_volume(&topo, solid, 1e-3).unwrap();
                let center_error = (props.center - center).length();
                let mut inertia_error = 0.0_f64;
                // Rotate the analytic cylinder's inertia tensor into the
                // placed frame, including the cross terms.
                for (i, row) in props.matrix_of_inertia().iter().enumerate() {
                    for (j, &entry) in row.iter().enumerate() {
                        assert!(entry.is_finite());
                        let diagonal = if i == j { transverse } else { 0.0 };
                        let expected = diagonal + (axial - transverse) * axis[i] * axis[j];
                        inertia_error = inertia_error.max((entry - expected).abs() / axial);
                    }
                }
                if !(relative(props.mass, volume_exact) <= 1e-5
                    && relative(volume, volume_exact) <= 1e-5
                    && center_error <= 2e-4 * height
                    && inertia_error <= 1e-5)
                {
                    failures.push(format!(
                        "{placement}, turn {turn}, {segments} pieces, reversed {reversed}: \
                         mass {}, volume {volume}, expected {volume_exact}, \
                         centroid error {center_error:e}, relative inertia error {inertia_error:e}",
                        props.mass
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The same band with its carrier's seam turned 0.3 into the rims, so the
/// rims cross it: the certificate declines the side, and the closed mesh
/// reads the solid to 6.2e-7 (main, c54111273, read 47111.48, 2.6e-4 short).
/// With the stored seam ruling split into 2048 lines, past the rule's
/// 4096-point trim budget once used each way, it is declined before any
/// reading (re-check of d498eec7). The subdivided band's volume and mesh
/// winding are checked below.
#[test]
fn a_seam_turned_into_the_rims_is_declined() {
    use remus_check::properties::face_integrator::nurbs_trim_steps_across_period;
    let exact = std::f64::consts::PI * 1e6 * 0.015;
    for segments in [1, 2048] {
        let (topo, solid, side) = band_on_a_taller_carrier(Mat4::identity(), 0.3, segments);
        assert!(
            nurbs_trim_steps_across_period(&topo, side).unwrap(),
            "{segments} pieces"
        );
        if segments == 1 {
            let volume = solid_volume(&topo, solid, 1e-3).unwrap();
            assert!(
                relative(volume, exact) <= 1e-5,
                "solid_volume {volume}, expected {exact}"
            );
        }
    }
}

/// Splitting the doubled ruling must preserve the shared rim facets and
/// the oriented volume of the mesh, even when the face integrator declines
/// the trim or its sample budget.
#[test]
fn a_seam_ruling_in_many_pieces_measures_its_solid() {
    let exact = std::f64::consts::PI * 1e6 * 0.015;
    let deflection = 1e-3;
    let turn = Mat4::rotation_x(0.6) * Mat4::rotation_z(-0.3);
    for place in [Mat4::identity(), Mat4::translation(1e6, -1e6, 5e5) * turn] {
        for reversed in [false, true] {
            for (turn, segments) in [(0.3, 1000), (0.3, 2048), (0.0, 2048)] {
                let (mut topo, solid, _) = band_on_a_taller_carrier(place, turn, segments);
                if reversed {
                    reverse_wall_parameterization(&mut topo, solid);
                }
                let volume = solid_volume(&topo, solid, deflection).unwrap();
                assert!(
                    relative(volume, exact) <= 1e-5,
                    "turn {turn}, {segments} pieces: solid_volume {volume}, expected {exact}"
                );
                let mesh = tessellate_solid(&topo, solid, deflection).unwrap();
                assert!(is_watertight(&mesh));
                let (_, _, imbalance, signed_volume) = mesh_census(&mesh);
                assert_eq!(imbalance, 0, "the stitched mesh is consistently oriented");
                assert!(
                    relative(signed_volume, exact) <= 1e-5,
                    "turn {turn}, {segments} pieces: signed mesh volume {signed_volume}"
                );
            }
        }
    }
}

/// The two triangles incident to the ruling add one triangle per interior
/// vertex on each side. The work on the rim sampling stays independent of
/// the number of ruling pieces.
#[test]
fn scaling_seam_ruling_only_subdivides_its_incident_triangles() {
    let triangles = |pieces| {
        let (topo, solid, _) = band_on_a_taller_carrier(Mat4::identity(), 0.3, pieces);
        tessellate_solid(&topo, solid, 1e-3).unwrap().indices.len() / 3
    };
    let single = triangles(1);
    for pieces in [1000, 2048, 8192] {
        assert_eq!(triangles(pieces), single + 2 * (pieces - 1));
    }
}

/// The certificate's work on the turned-seam band, by the trimmed rule's
/// projections: a face past the rule's trim budget (its ruling in 2048 or
/// 8192 pieces, each used twice, beside 256 rim samples) is declined before
/// any, where d498eec7 projected every sample and scanned the edge uses and
/// seam runs pairwise (109 ms and 861 ms in a debug build, against 0.13 ms
/// now); within the budget it projects each sample of the rule's outline
/// once, one per line use and 128 per rim, never more than the budget.
#[cfg(feature = "perf-counters")]
#[test]
fn scaling_seam_certificate_work_is_bounded_by_the_trim_budget() {
    use remus_check::properties::face_integrator::nurbs_trim_steps_across_period;
    for (segments, projections) in [(1, 2 + 256), (1000, 2000 + 256), (1900, 3800 + 256)] {
        let (topo, _, side) = band_on_a_taller_carrier(Mat4::identity(), 0.3, segments);
        let _ = remus_check::perf::take_nurbs_trim_projections();
        assert!(nurbs_trim_steps_across_period(&topo, side).unwrap());
        let taken = remus_check::perf::take_nurbs_trim_projections();
        assert_eq!(taken, projections, "{segments} pieces");
        assert!(taken <= 4096, "{segments} pieces");
    }
    for segments in [2048, 8192] {
        let (topo, _, side) = band_on_a_taller_carrier(Mat4::identity(), 0.3, segments);
        let _ = remus_check::perf::take_nurbs_trim_projections();
        assert!(nurbs_trim_steps_across_period(&topo, side).unwrap());
        assert_eq!(
            remus_check::perf::take_nurbs_trim_projections(),
            0,
            "{segments} pieces"
        );
    }
}

/// The circular segment of a radius-1000 circle cut off by the chord
/// `x = 970`, extruded 0.0005 along `z`, its wall on the converted NURBS
/// carrier `CylindricalSurface::with_ref_dir(0, +Z, 1000, seam)` over `v`
/// with its `u` knots moved onto `[0, period]`, the
/// profile's wire starting at positive `y` (its chord first), or traversed
/// the other way, placed by `place`.
fn segment_on_a_rescaled_carrier(
    seam: Vec3,
    period: f64,
    v: (f64, f64),
    reversed: bool,
    place: Mat4,
) -> (Topology, SolidId, FaceId) {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::CylindricalSurface;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;
    let mut topo = Topology::new();
    let r = 1000.0;
    let half = 0.97_f64.acos();
    let top = topo.add_vertex(Vertex::new(
        Point3::new(r * half.cos(), r * half.sin(), 0.0),
        1e-7,
    ));
    let bottom = topo.add_vertex(Vertex::new(
        Point3::new(r * half.cos(), -r * half.sin(), 0.0),
        1e-7,
    ));
    let chord = topo.add_edge(Edge::new(top, bottom, EdgeCurve::Line));
    let circle = Circle3D::new_with_ref(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        r,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mut arc = Edge::new(bottom, top, EdgeCurve::Circle(circle));
    arc.set_trim(Some((-half, half)));
    let arc = topo.add_edge(arc);
    let uses = if reversed {
        vec![
            OrientedEdge::new(arc, false),
            OrientedEdge::new(chord, false),
        ]
    } else {
        vec![OrientedEdge::new(chord, true), OrientedEdge::new(arc, true)]
    };
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let profile = remus_topology::builder::make_planar_face_from_wire(&mut topo, wire).unwrap();
    let solid =
        remus_operations::extrude::extrude(&mut topo, profile, Vec3::new(0.0, 0.0, 1.0), 0.0005)
            .unwrap();
    let side = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    let converted = CylindricalSurface::with_ref_dir(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        r,
        seam,
    )
    .unwrap()
    .to_nurbs(v.0, v.1)
    .unwrap();
    let (u0, u1) = converted.domain_u();
    let carrier = NurbsSurface::new(
        converted.degree_u(),
        converted.degree_v(),
        converted
            .knots_u()
            .iter()
            .map(|k| (k - u0) * period / (u1 - u0))
            .collect(),
        converted.knots_v().to_vec(),
        converted.control_points().to_vec(),
        converted.weights().to_vec(),
    )
    .unwrap();
    assert!(carrier.is_periodic_u(), "the carrier stays closed in u");
    topo.face_mut(side)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(carrier));
    transform_solid(&mut topo, solid, &place).unwrap();
    (topo, solid, side)
}

/// The segment's volume, `R² (θ − sin θ cos θ) h` with `cos θ = 0.97`.
fn segment_volume() -> f64 {
    let half = 0.97_f64.acos();
    1e6 * (half - half.sin() * half.cos()) * 0.0005
}

/// Re-check of 0f2c700a: the segment's wall crosses the seam of a carrier
/// whose `u` runs over `[0, 7]`. The rule unwraps its trim by `2π`, so the
/// samples past the seam (raw `u` near 7) land `2π` back, near 0.7: still
/// inside the domain, stepping less than half the period, spanning less
/// than `π`, and on no image of their points. The certificate, which read
/// only the unwrapped loop, accepted it and `solid_volume` read 3.15423440
/// (main, c54111273, too; d498eec7 declined it), 35 % short. It now declines
/// a loop the unwrap lifted by a turn, both ways round, placed by
/// `T(1e6, −1e6, 5e5) · Rx(0.6) · Rz(−0.3)` and not, on the wall's own
/// height and on a carrier reaching 0.03 past it, and the closed mesh reads
/// the solid within the chord slab of its arc at the deflection
/// (4.87680009, 1.5e-5 short). The same segment with the seam turned to
/// `−x`, off the wall, keeps the face integrals on periods 7, 1 and 0.5.
#[test]
fn a_segment_across_the_seam_of_a_period_seven_carrier_is_declined() {
    use remus_check::properties::face_integrator::nurbs_trim_steps_across_period;
    let exact = segment_volume();
    let deflection = 1e-3;
    let slab = deflection * 2000.0 * 0.97_f64.acos() * 0.0005;
    let turn = Mat4::rotation_x(0.6) * Mat4::rotation_z(-0.3);
    let places = [
        ("placed", Mat4::translation(1e6, -1e6, 5e5) * turn),
        ("unplaced", Mat4::identity()),
    ];
    for v in [(0.0, 0.0005), (-0.03, 0.03)] {
        for reversed in [false, true] {
            for (label, place) in places {
                let case = format!("{label}, v {v:?}, reversed {reversed}");
                let (topo, solid, side) = segment_on_a_rescaled_carrier(
                    Vec3::new(1.0, 0.0, 0.0),
                    7.0,
                    v,
                    reversed,
                    place,
                );
                assert!(
                    remus_operations::validate::validate_solid(&topo, solid)
                        .unwrap()
                        .is_valid(),
                    "{case}: the fixture is a valid solid"
                );
                assert!(
                    nurbs_trim_steps_across_period(&topo, side).unwrap(),
                    "{case}: the rule's unwrap lifts the wall's far side off its image"
                );
                let volume = solid_volume(&topo, solid, deflection).unwrap();
                assert!(
                    (volume - exact).abs() <= slab,
                    "{case}: solid_volume {volume}, expected {exact} within {slab}"
                );
                for period in [7.0, 1.0, 0.5] {
                    let (topo, solid, side) = segment_on_a_rescaled_carrier(
                        Vec3::new(-1.0, 0.0, 0.0),
                        period,
                        v,
                        reversed,
                        place,
                    );
                    assert!(
                        !nurbs_trim_steps_across_period(&topo, side).unwrap(),
                        "{case}, period {period}: a wall clear of the seam is read"
                    );
                    let volume = solid_volume(&topo, solid, deflection).unwrap();
                    assert!(
                        relative(volume, exact) <= 1e-6,
                        "{case}, period {period}: solid_volume {volume}, expected {exact}"
                    );
                }
            }
        }
    }
}

/// A converted carrier's parameter can span `2π` even though it is a
/// rational parameter and the evaluator clamps outside its knot domain.
#[test]
fn a_segment_across_the_seam_of_a_tau_range_carrier_measures_its_solid() {
    let exact = segment_volume();
    let deflection = 1e-3;
    let slab = deflection * 2000.0 * 0.97_f64.acos() * 0.0005;
    let turn = Mat4::rotation_x(0.6) * Mat4::rotation_z(-0.3);
    for place in [Mat4::identity(), Mat4::translation(1e6, -1e6, 5e5) * turn] {
        for reversed in [false, true] {
            let (mut topo, solid, _) = segment_on_a_rescaled_carrier(
                Vec3::new(1.0, 0.0, 0.0),
                std::f64::consts::TAU,
                (-0.03, 0.03),
                reversed,
                place,
            );
            if reversed {
                reverse_wall_parameterization(&mut topo, solid);
            }
            let volume = solid_volume(&topo, solid, deflection).unwrap();
            assert!(
                (volume - exact).abs() <= slab,
                "solid_volume {volume}, expected {exact} within {slab}"
            );
            let props = remus_operations::measure::mass_properties(&topo, solid).unwrap();
            assert!(
                relative(props.mass, exact) <= 1e-5,
                "mass_properties {}, expected {exact}",
                props.mass
            );
        }
    }
}
