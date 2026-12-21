//! Round cutters standing on the wall of a shelled box, and the bodies that
//! share its defects.
//!
//! The rim of an open shelled box is one planar face: a square outline with
//! the cavity opening as its hole. A cylinder standing on the wall crosses
//! both, and four things went wrong with it:
//!
//! 1. the rim × cylinder section was split only where it crosses the
//!    outline, so it ran on across the opening;
//! 2. a section ending on a hole edge found no vertex there, and the hole
//!    was attached whole;
//! 3. a span of a section that left a planar face by less than 1 % of the
//!    face's size was kept (over material it corrupts the partner cylinder:
//!    an L-bracket cut through its inner corner came back 0.6 % off,
//!    accepted);
//! 4. the single hole of a cylinder wall was wound by a 3D oracle that
//!    fails once the hole wraps well over half the wall (accepted with
//!    orientation errors).
//!
//! Every expected volume is a closed form: the area of a disc inside
//! axis-aligned rectangles, or the lens of two discs, times a height.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods,
    missing_docs
)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanOptions, boolean, compound_cut};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::shell_op::shell;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
    tessellate_solid_grouped_with_tolerance,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const SCALES: [f64; 3] = [0.1, 1.0, 10.0];
/// 100 × 100 × 50 less the 96 × 96 × 48 cavity.
const SHELL_VOLUME: f64 = 57_632.0;
const VOLUME_TOL: f64 = 1e-10;

// ── Closed forms ────────────────────────────────────────────────────────

/// Area of the disc of radius `r` about the origin inside
/// `[x0, x1] × [y0, y1]`.
///
/// Between the abscissae where the circle meets `y = y0` and `y = y1` each
/// bound of the strip is either a line or the circle, so the integral is a
/// sum of rectangles and of `∫ √(r² − x²) dx = ½ (x √(r² − x²) + r² asin(x/r))`.
fn disc_in_rect(r: f64, x0: f64, x1: f64, y0: f64, y1: f64) -> f64 {
    let (a, b) = (x0.max(-r), x1.min(r));
    if a >= b {
        return 0.0;
    }
    let mut cuts = vec![a, b];
    for y in [y0, y1] {
        if y.abs() < r {
            let x = (r * r - y * y).sqrt();
            cuts.extend([-x, x].into_iter().filter(|c| *c > a && *c < b));
        }
    }
    cuts.sort_by(f64::total_cmp);
    let half_disc = |x: f64| {
        0.5 * (x * (r * r - x * x).max(0.0).sqrt() + r * r * (x / r).clamp(-1.0, 1.0).asin())
    };
    let mut area = 0.0;
    for w in cuts.windows(2) {
        let (p, q) = (w[0], w[1]);
        let mid = 0.5 * (p + q);
        let s = (r * r - mid * mid).max(0.0).sqrt();
        let (top_on_circle, bottom_on_circle) = (s < y1, -s > y0);
        let top = if top_on_circle { s } else { y1 };
        let bottom = if bottom_on_circle { -s } else { y0 };
        if top <= bottom {
            continue;
        }
        let arc = half_disc(q) - half_disc(p);
        area += if top_on_circle { arc } else { y1 * (q - p) };
        area -= if bottom_on_circle { -arc } else { y0 * (q - p) };
    }
    area
}

/// Area common to discs of radii `r` and `big` whose centres are `d` apart.
fn lens(r: f64, big: f64, d: f64) -> f64 {
    if d >= r + big {
        return 0.0;
    }
    if d <= (big - r).abs() {
        return PI * r.min(big).powi(2);
    }
    r * r * ((d * d + r * r - big * big) / (2.0 * d * r)).acos()
        + big * big * ((d * d + big * big - r * r) / (2.0 * d * big)).acos()
        - 0.5 * ((-d + r + big) * (d + r - big) * (d - r + big) * (d + r + big)).sqrt()
}

/// Area of a disc at `(cx, cy)` inside the shelled box's footprint.
fn in_footprint(r: f64, cx: f64, cy: f64) -> f64 {
    disc_in_rect(r, -cx, 100.0 - cx, -cy, 100.0 - cy)
}

/// Area of a disc at `(cx, cy)` inside the shelled box's wall section (the
/// footprint less the cavity).
fn in_wall(r: f64, cx: f64, cy: f64) -> f64 {
    in_footprint(r, cx, cy) - disc_in_rect(r, 2.0 - cx, 98.0 - cx, 2.0 - cy, 98.0 - cy)
}

/// Volume a vertical cylinder shares with the shelled box (unit scale):
/// its footprint over the floor (z in 0..2) and its wall section above.
fn in_shell(r: f64, cx: f64, cy: f64, z0: f64, h: f64) -> f64 {
    let (lo, hi) = (z0.max(0.0), (z0 + h).min(50.0));
    let floor = (hi.min(2.0) - lo).max(0.0);
    let wall = (hi - lo.max(2.0)).max(0.0);
    floor * in_footprint(r, cx, cy) + wall * in_wall(r, cx, cy)
}

fn expected(op: BooleanOp, body: f64, tool: f64, common: f64) -> f64 {
    match op {
        BooleanOp::Cut => body - common,
        BooleanOp::Fuse => body + tool - common,
        BooleanOp::Intersect => common,
    }
}

// ── Bodies ──────────────────────────────────────────────────────────────

/// A 100 × 100 × 50 box at the origin, shelled 2 thick with its top open.
fn shelled_box(topo: &mut Topology, s: f64) -> SolidId {
    let solid = make_box(topo, 100.0 * s, 100.0 * s, 50.0 * s).unwrap();
    let top = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| {
            let face = topo.face(f).unwrap();
            matches!(face.surface(), FaceSurface::Plane { normal, .. }
                if normal.z() > 0.9 && !face.is_reversed())
        })
        .unwrap();
    let shelled = shell(topo, solid, 2.0 * s, &[top]).unwrap();
    let volume = solid_volume(topo, shelled, 0.01 * s).unwrap();
    let target = SHELL_VOLUME * s.powi(3);
    assert!(
        (volume - target).abs() <= VOLUME_TOL * target,
        "shell {volume}"
    );
    shelled
}

/// A plate 100 × 100 × 2 with a wall x in 98..100 standing on it to z = 50:
/// the shelled box's floor and one wall, with no holed face anywhere.
fn l_bracket(topo: &mut Topology, s: f64) -> SolidId {
    let plate = make_box(topo, 100.0 * s, 100.0 * s, 2.0 * s).unwrap();
    let wall = make_box(topo, 2.0 * s, 100.0 * s, 48.0 * s).unwrap();
    transform_solid(topo, wall, &Mat4::translation(98.0 * s, 0.0, 2.0 * s)).unwrap();
    boolean(topo, BooleanOp::Fuse, plate, wall).unwrap()
}
const L_BRACKET_VOLUME: f64 = 20_000.0 + 9_600.0;

/// Volume a vertical cylinder at `(cx, 50)` shares with the L-bracket.
fn in_l_bracket(r: f64, cx: f64, z0: f64, h: f64) -> f64 {
    let (lo, hi) = (z0.max(0.0), (z0 + h).min(50.0));
    let floor = (hi.min(2.0) - lo).max(0.0);
    let wall = (hi - lo.max(2.0)).max(0.0);
    floor * in_footprint(r, cx, 50.0) + wall * disc_in_rect(r, 98.0 - cx, 100.0 - cx, -50.0, 50.0)
}

/// A vertical cylinder of radius `r` from `z0` to `z0 + h` at `(cx, cy)`.
fn cylinder_at(
    topo: &mut Topology,
    s: f64,
    r: f64,
    (cx, cy): (f64, f64),
    z0: f64,
    h: f64,
) -> SolidId {
    let solid = make_cylinder(topo, r * s, h * s).unwrap();
    transform_solid(topo, solid, &Mat4::translation(cx * s, cy * s, z0 * s)).unwrap();
    solid
}

// ── The acceptance bar ──────────────────────────────────────────────────

/// The result is a small analytic body with at least `cylinders` cylinder
/// faces and no spline face, validates, tessellates watertight, and has the
/// closed-form `volume`.
fn assert_exact(
    topo: &Topology,
    solid: SolidId,
    volume: f64,
    s: f64,
    cylinders: usize,
    what: &str,
) {
    let faces = solid_faces(topo, solid).unwrap();
    let count = |tag: &str| {
        faces
            .iter()
            .filter(|&&f| topo.face(f).unwrap().surface().type_tag() == tag)
            .count()
    };
    assert!(faces.len() <= 64, "{what}: {} faces", faces.len());
    assert!(
        count("cylinder") >= cylinders,
        "{what}: {} cylinder faces, expected at least {cylinders}",
        count("cylinder")
    );
    assert_eq!(
        count("plane") + count("cylinder"),
        faces.len(),
        "{what}: a face is neither a plane nor a cylinder"
    );

    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{what}: {:?}", report.issues);
    assert_edge_uses(topo, solid, what);

    let mesh = tessellate_solid(topo, solid, 0.01 * s).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{what}: open mesh edges");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{what}: non-manifold mesh edges"
    );

    let measured = solid_volume(topo, solid, 0.01 * s).unwrap();
    assert!(
        (measured - volume).abs() <= VOLUME_TOL * volume,
        "{what}: volume {measured} vs closed form {volume}"
    );
}

/// The edge-use census of the boundary representation itself: every edge
/// of the solid is used exactly twice by its faces' loops (once each by two
/// faces, or both ways by one, as a seam is). A section vertex one face
/// carries and its neighbour does not shows here as an edge used once: the
/// neighbour kept its unsplit edge.
fn assert_edge_uses(topo: &Topology, solid: SolidId, what: &str) {
    let mut uses: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
    for face in solid_faces(topo, solid).unwrap() {
        let face = topo.face(face).unwrap();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire).unwrap().edges() {
                *uses.entry(oriented.edge().index()).or_default() += 1;
            }
        }
    }
    let odd: Vec<(usize, usize)> = uses.into_iter().filter(|(_, n)| *n != 2).collect();
    assert!(
        odd.is_empty(),
        "{what}: edges not used exactly twice (edge index, uses): {odd:?}"
    );
}

fn classify(
    topo: &Topology,
    solid: SolidId,
    s: f64,
    (x, y, z): (f64, f64, f64),
) -> PointClassification {
    classify_point(
        topo,
        solid,
        Point3::new(x * s, y * s, z * s),
        &ClassifyOptions::default(),
    )
    .unwrap()
}

/// One boolean of the shelled box with a vertical cylinder, held to
/// [`assert_exact`].
fn shell_case(
    s: f64,
    r: f64,
    at: (f64, f64),
    (z0, h): (f64, f64),
    op: BooleanOp,
) -> (Topology, SolidId) {
    let what = format!("shell {op:?} r={r} at {at:?} z0={z0} h={h} scale {s}");
    let mut topo = Topology::new();
    let body = shelled_box(&mut topo, s);
    let tool = cylinder_at(&mut topo, s, r, at, z0, h);
    let result = boolean(&mut topo, op, body, tool).unwrap_or_else(|e| panic!("{what}: {e}"));
    let volume = expected(
        op,
        SHELL_VOLUME,
        PI * r * r * h,
        in_shell(r, at.0, at.1, z0, h),
    );
    assert_exact(&topo, result, volume * s.powi(3), s, 1, &what);
    (topo, result)
}

const THROUGH: (f64, f64) = (-20.0, 100.0);
/// From z = 40 up: crosses the rim and the wall only.
const BLIND_FROM_TOP: (f64, f64) = (40.0, 40.0);
const MID_WALL: (f64, f64) = (99.0, 50.0);

// ── The reported bug ────────────────────────────────────────────────────

/// r = 0.5 fits inside the 2 mm wall, r = 2 is the wall thickness, r = 6
/// swallows it: through and blind from the top, cut and fused, at three
/// scales. Before the fix every case but r = 0.5 was refused.
#[test]
fn round_cutter_on_a_shelled_wall_is_exact() {
    for s in SCALES {
        for r in [0.5, 2.0, 6.0] {
            for span in [THROUGH, BLIND_FROM_TOP] {
                for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                    let (topo, result) = shell_case(s, r, MID_WALL, span, op);
                    // The cutter's axis runs through the wall: air after a
                    // cut, material after a fuse. The wall away from it is
                    // material either way, and so is the wall under a blind
                    // cutter's floor.
                    let in_cutter = classify(&topo, result, s, (99.0, 50.0, 45.0));
                    let wanted = if op == BooleanOp::Cut {
                        PointClassification::Outside
                    } else {
                        PointClassification::Inside
                    };
                    assert_eq!(in_cutter, wanted, "{op:?} r={r} {span:?} scale {s}");
                    assert_eq!(
                        classify(&topo, result, s, (99.0, 75.0, 25.0)),
                        PointClassification::Inside
                    );
                    if span == BLIND_FROM_TOP {
                        assert_eq!(
                            classify(&topo, result, s, (99.0, 50.0, 30.0)),
                            PointClassification::Inside
                        );
                    }
                }
            }
        }
    }
}

/// The same cutters stopping at other depths: above the floor (rim and wall
/// only) and inside it.
#[test]
fn blind_cutters_at_other_depths_are_exact() {
    for s in SCALES {
        for r in [2.0, 6.0] {
            for span in [(25.0, 60.0), (1.0, 60.0)] {
                for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                    shell_case(s, r, MID_WALL, span, op);
                }
            }
        }
    }
}

/// Cutters through two opposite walls in one cut: the one rim carries four
/// crossings of its hole and four of its outline.
#[test]
fn through_cuts_on_two_opposite_walls_in_one_go_are_exact() {
    for s in SCALES {
        for r in [2.0, 6.0] {
            let what = format!("two walls r={r} scale {s}");
            let mut topo = Topology::new();
            let body = shelled_box(&mut topo, s);
            let tools = [
                cylinder_at(&mut topo, s, r, (99.0, 50.0), -20.0, 100.0),
                cylinder_at(&mut topo, s, r, (1.0, 50.0), -20.0, 100.0),
            ];
            let result = compound_cut(&mut topo, body, &tools, BooleanOptions::default())
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let removed =
                in_shell(r, 99.0, 50.0, -20.0, 100.0) + in_shell(r, 1.0, 50.0, -20.0, 100.0);
            assert_exact(
                &topo,
                result,
                (SHELL_VOLUME - removed) * s.powi(3),
                s,
                2,
                &what,
            );
        }
    }
}

/// Cutters that meet the rim's hole on more than one edge, or only there:
/// over the cavity corner (two hole edges), overlapping the inner side of
/// the wall alone (the hole and nothing of the outline), and a bore nearly
/// as wide as the box (all four hole edges, eight crossings, none of the
/// outline).
#[test]
fn cutters_crossing_the_opening_elsewhere_are_exact() {
    for s in SCALES {
        for op in [BooleanOp::Cut, BooleanOp::Fuse] {
            for span in [THROUGH, BLIND_FROM_TOP] {
                shell_case(s, 3.0, (98.0, 98.0), span, op);
                shell_case(s, 1.5, (97.5, 50.0), span, op);
            }
            shell_case(s, 49.5, (50.0, 50.0), THROUGH, op);
        }
    }
}

// ── Tangent contacts ────────────────────────────────────────────────────

/// r = 1 touches both sides of the wall and crosses neither. The touches
/// are not crossings of the rim's hole, so this change leaves the case as
/// it was: either refused, or accepted with the closed-form volume. What
/// must never happen is an accepted body with a wrong volume.
///
/// Every accepted result is held to the bar without going through
/// `solid_volume`: it validates, the volume its mesh encloses at two
/// deflections is the closed form to within the deflection times the area
/// of its curved faces, and it is air or material where it should be. Two
/// known defects are named rather than skipped:
///
/// - a cut may mesh with one non-manifold edge, which must lie on a line
///   where the cutter touches the wall (x = 98 or 100, y = 50); no open
///   mesh edge is allowed (the acceptance gate does not read the mesh);
/// - at scale 0.1, `solid_volume` at the usual deflection (0.01 · s) fails
///   to converge on the through cut and fuse; at 0.002 · s it measures the
///   closed form. Follow-up: make the volume path converge there.
#[test]
fn a_cutter_tangent_to_both_wall_faces_is_exact_or_refused() {
    for s in SCALES {
        for span in [THROUGH, BLIND_FROM_TOP] {
            for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                let what = format!("tangent {op:?} {span:?} scale {s}");
                let mut topo = Topology::new();
                let body = shelled_box(&mut topo, s);
                let tool = cylinder_at(&mut topo, s, 1.0, MID_WALL, span.0, span.1);
                let result = match boolean(&mut topo, op, body, tool) {
                    Err(OperationsError::ExactOnlyUnattainable { .. }) => continue,
                    Err(other) => panic!("{what}: untyped refusal {other}"),
                    Ok(result) => result,
                };
                let volume = expected(
                    op,
                    SHELL_VOLUME,
                    PI * span.1,
                    in_shell(1.0, 99.0, 50.0, span.0, span.1),
                ) * s.powi(3);

                // Known defect: at most one non-manifold mesh edge, on a
                // line where the cutter touches the wall, and only on a
                // cut. Never an open one.
                let tangent_lines: &[(f64, f64)] = if op == BooleanOp::Cut {
                    &[(98.0, 50.0), (100.0, 50.0)]
                } else {
                    &[]
                };
                assert_mesh_geometry(&topo, result, volume, s, tangent_lines, &what);

                let in_cutter = classify(&topo, result, s, (99.0, 50.0, 45.0));
                let wanted = if op == BooleanOp::Cut {
                    PointClassification::Outside
                } else {
                    PointClassification::Inside
                };
                assert_eq!(in_cutter, wanted, "{what}: in the cutter");
                assert_eq!(
                    classify(&topo, result, s, (99.0, 75.0, 25.0)),
                    PointClassification::Inside,
                    "{what}: in the wall"
                );
                if span == BLIND_FROM_TOP {
                    assert_eq!(
                        classify(&topo, result, s, (99.0, 50.0, 30.0)),
                        PointClassification::Inside,
                        "{what}: under the cutter's floor"
                    );
                }

                let measured = match solid_volume(&topo, result, 0.01 * s) {
                    Ok(measured) => measured,
                    // Known: see the doc comment. Only this case, only this
                    // error, and the finer deflection must still measure it.
                    Err(error) if s < 1.0 && span == THROUGH => {
                        assert!(
                            matches!(
                                error,
                                OperationsError::Math(
                                    remus_math::MathError::ConvergenceFailure { .. }
                                )
                            ),
                            "{what}: {error:?}"
                        );
                        solid_volume(&topo, result, 0.002 * s)
                            .unwrap_or_else(|e| panic!("{what}: {e:?} at the finer deflection"))
                    }
                    Err(error) => panic!("{what}: solid_volume {error:?}"),
                };
                assert!(
                    (measured - volume).abs() <= VOLUME_TOL * volume,
                    "{what}: accepted with volume {measured} vs {volume}"
                );
            }
        }
    }
}

/// A cutter tangent to the outer side of the wall that crosses the cavity
/// side leaves a rim pinched to a point. Nothing downstream is qualified on
/// such a face (accepted with a volume 1e-6 off and an open mesh edge when
/// the crossings were first added), so the pair is refused by name.
#[test]
fn a_cutter_tangent_to_the_outline_that_crosses_the_opening_is_refused() {
    for s in SCALES {
        for (r, cx) in [(2.0, 98.0), (3.0, 97.0), (1.5, 98.5)] {
            for span in [THROUGH, BLIND_FROM_TOP] {
                for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                    let what = format!("pinch {op:?} r={r} cx={cx} {span:?} scale {s}");
                    let mut topo = Topology::new();
                    let body = shelled_box(&mut topo, s);
                    let tool = cylinder_at(&mut topo, s, r, (cx, 50.0), span.0, span.1);
                    let refusal = boolean(&mut topo, op, body, tool);
                    assert!(
                        matches!(refusal, Err(OperationsError::ExactOnlyUnattainable { .. })),
                        "{what}: {refusal:?}"
                    );
                }
            }
        }
    }
    // The engine names the reason.
    let mut topo = Topology::new();
    let body = shelled_box(&mut topo, 1.0);
    let tool = cylinder_at(&mut topo, 1.0, 2.0, (98.0, 50.0), 40.0, 40.0);
    let error = remus_algo::gfa::boolean(&mut topo, remus_algo::bop::BooleanOp::Cut, body, tool)
        .expect_err("pinched rim");
    assert!(error.to_string().contains("narrows to a point"), "{error}");
}

// ── Round holes ─────────────────────────────────────────────────────────

/// A 40 × 40 × 10 plate with a bore of radius 8 through its centre.
fn bored_plate(topo: &mut Topology, s: f64) -> SolidId {
    let plate = make_box(topo, 40.0 * s, 40.0 * s, 10.0 * s).unwrap();
    let bore = cylinder_at(topo, s, 8.0, (20.0, 20.0), -10.0, 30.0);
    boolean(topo, BooleanOp::Cut, plate, bore).unwrap()
}

/// A cylinder notching the rim of a round bore: the plate's caps are
/// squares with a circular hole, crossed at two points of the circle.
#[test]
fn a_cutter_crossing_a_round_bore_rim_is_exact() {
    let plate_volume = 16_000.0 - PI * 64.0 * 10.0;
    for s in SCALES {
        for (r, off) in [(3.0, 8.0), (3.0, 10.0), (8.0, 8.0)] {
            for (z0, h) in [(-5.0, 30.0), (5.0, 30.0), (-5.0, 10.0)] {
                for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                    let what = format!("bore {op:?} r={r} off={off} z0={z0} scale {s}");
                    let mut topo = Topology::new();
                    let body = bored_plate(&mut topo, s);
                    let tool = cylinder_at(&mut topo, s, r, (20.0 + off, 20.0), z0, h);
                    let result = boolean(&mut topo, op, body, tool)
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    let depth = (z0 + h).min(10.0) - z0.max(0.0);
                    let common = depth * (PI * r * r - lens(r, 8.0, off));
                    let volume = expected(op, plate_volume, PI * r * r * h, common);
                    assert_exact(&topo, result, volume * s.powi(3), s, 2, &what);
                }
            }
        }
    }
}

/// Three bores in one plate, one of them notched: the two the cutter does
/// not reach stay whole closed circles on the caps.
#[test]
fn untouched_bores_stay_whole_beside_a_notched_one() {
    for s in SCALES {
        let mut topo = Topology::new();
        let mut body = make_box(&mut topo, 60.0 * s, 40.0 * s, 10.0 * s).unwrap();
        for cx in [15.0, 30.0, 45.0] {
            let bore = cylinder_at(&mut topo, s, 5.0, (cx, 20.0), -10.0, 30.0);
            body = boolean(&mut topo, BooleanOp::Cut, body, bore).unwrap();
        }
        let tool = cylinder_at(&mut topo, s, 2.0, (35.0, 20.0), -5.0, 30.0);
        let result = boolean(&mut topo, BooleanOp::Cut, body, tool).unwrap();
        let volume = 24_000.0 - 3.0 * PI * 25.0 * 10.0 - 10.0 * (PI * 4.0 - lens(2.0, 5.0, 5.0));
        assert_exact(
            &topo,
            result,
            volume * s.powi(3),
            s,
            4,
            &format!("three bores scale {s}"),
        );

        // Each cap keeps the two untouched bores as one closed circle each.
        for face in solid_faces(&topo, result).unwrap() {
            let face = topo.face(face).unwrap();
            let FaceSurface::Plane { normal, .. } = face.surface() else {
                continue;
            };
            if normal.z().abs() < 0.9 {
                continue;
            }
            let closed_circles = face
                .inner_wires()
                .iter()
                .filter(|&&w| {
                    let wire = topo.wire(w).unwrap();
                    wire.edges().len() == 1
                        && topo.edge(wire.edges()[0].edge()).unwrap().is_closed()
                })
                .count();
            assert_eq!(closed_circles, 2, "untouched bores on a cap, scale {s}");
        }
    }
}

/// A tube's end faces are annuli: a circular outline with a circular hole,
/// which the closed-section path handles (`closed_circle_boundary_crossings`
/// read the outline only). A cutter on the bore rim crosses the hole alone.
#[test]
fn a_cutter_on_a_tube_bore_rim_is_exact() {
    let tube_volume = PI * (100.0 - 25.0) * 10.0;
    for s in SCALES {
        for (r, off) in [(2.0, 5.0), (1.5, 5.0), (2.0, 4.0)] {
            for (z0, h) in [(-5.0, 30.0), (5.0, 30.0)] {
                for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                    let what = format!("tube {op:?} r={r} off={off} z0={z0} scale {s}");
                    let mut topo = Topology::new();
                    let outer = make_cylinder(&mut topo, 10.0 * s, 10.0 * s).unwrap();
                    let bore = cylinder_at(&mut topo, s, 5.0, (0.0, 0.0), -10.0, 30.0);
                    let body = boolean(&mut topo, BooleanOp::Cut, outer, bore).unwrap();
                    let tool = cylinder_at(&mut topo, s, r, (off, 0.0), z0, h);
                    let result = boolean(&mut topo, op, body, tool)
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    let depth = (z0 + h).min(10.0) - z0.max(0.0);
                    let common = depth * (PI * r * r - lens(r, 5.0, off));
                    let volume = expected(op, tube_volume, PI * r * r * h, common);
                    assert_exact(&topo, result, volume * s.powi(3), s, 3, &what);
                }
            }
        }
    }
}

// ── The defects the rim was hiding ──────────────────────────────────────

/// A cutter through the inner corner of an L-bracket leaves the plate's top
/// face into the wall by less than 1 % of that face's size. The span of the
/// section inside the wall was kept, and the cylinder's band between the
/// plate and the wall top came back as two faces bounding nothing: a body
/// 0.6 % light, validator-clean, accepted. No face here has a hole.
#[test]
fn a_cutter_through_the_inner_corner_of_an_l_bracket_is_exact() {
    for s in SCALES {
        for (r, cx) in [(1.5, 97.5), (3.0, 96.5), (1.0, 97.5)] {
            for span in [THROUGH, BLIND_FROM_TOP] {
                for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                    let what = format!("L-bracket {op:?} r={r} cx={cx} {span:?} scale {s}");
                    let mut topo = Topology::new();
                    let body = l_bracket(&mut topo, s);
                    let tool = cylinder_at(&mut topo, s, r, (cx, 50.0), span.0, span.1);
                    let result = boolean(&mut topo, op, body, tool)
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    let volume = expected(
                        op,
                        L_BRACKET_VOLUME,
                        PI * r * r * span.1,
                        in_l_bracket(r, cx, span.0, span.1),
                    );
                    assert_exact(&topo, result, volume * s.powi(3), s, 1, &what);
                }
            }
        }
    }
}

/// A post fused through a slab off-centre keeps one cylinder face whose
/// single hole is the slab's footprint on it, wrapping well over half the
/// wall. The hole came back wound like the outer wire (nine shared edges
/// oriented the same way on both sides), accepted.
#[test]
fn a_post_fused_through_off_centre_keeps_its_wall_oriented() {
    for s in SCALES {
        for (r, cx) in [(6.0, 96.5), (3.0, 98.0), (3.0, 98.5)] {
            let what = format!("post r={r} cx={cx} scale {s}");
            let mut topo = Topology::new();
            let body = l_bracket(&mut topo, s);
            let tool = cylinder_at(&mut topo, s, r, (cx, 50.0), -20.0, 100.0);
            let result = boolean(&mut topo, BooleanOp::Fuse, body, tool)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let volume = L_BRACKET_VOLUME + PI * r * r * 100.0 - in_l_bracket(r, cx, -20.0, 100.0);
            assert_exact(
                &topo,
                result,
                volume * s.powi(3),
                s,
                1,
                &format!("L-bracket {what}"),
            );

            shell_case(s, r, (cx, 50.0), THROUGH, BooleanOp::Fuse);
        }
    }
}

// ── Independent geometry checks ─────────────────────────────────────────

/// Signed volume enclosed by a triangle mesh (divergence theorem).
fn mesh_volume(mesh: &remus_operations::tessellate::TriangleMesh) -> f64 {
    mesh.indices
        .chunks_exact(3)
        .map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(|i| {
                let p = mesh.positions[i as usize];
                remus_math::vec::Vec3::new(p.x(), p.y(), p.z())
            });
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

/// The mesh edges three or more triangles share, as their end positions
/// (keyed by vertex index, as `non_manifold_edge_count` keys them).
fn non_manifold_edges(mesh: &remus_operations::tessellate::TriangleMesh) -> Vec<(Point3, Point3)> {
    let mut uses: std::collections::BTreeMap<(u32, u32), usize> = std::collections::BTreeMap::new();
    for t in mesh.indices.chunks_exact(3) {
        for (p, q) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            *uses.entry((p.min(q), p.max(q))).or_default() += 1;
        }
    }
    uses.into_iter()
        .filter(|&(_, n)| n > 2)
        .map(|((p, q), _)| (mesh.positions[p as usize], mesh.positions[q as usize]))
        .collect()
}

/// Area of the result's non-planar faces in its own mesh, the only faces
/// whose mesh departs from the surface. `face_offsets` are those of
/// `tessellate_solid_grouped_with_tolerance`: face `i` of `solid_faces` owns
/// the indices from `face_offsets[i]` to `face_offsets[i + 1]`.
///
/// Read off the solid's mesh rather than by meshing each curved face again,
/// which took as long as the solid's mesh did.
fn curved_area(
    topo: &Topology,
    solid: SolidId,
    mesh: &remus_operations::tessellate::TriangleMesh,
    face_offsets: &[u32],
) -> f64 {
    let faces = solid_faces(topo, solid).unwrap();
    assert_eq!(face_offsets.len(), faces.len() + 1);
    faces
        .into_iter()
        .zip(face_offsets.windows(2))
        .filter(|&(f, _)| !topo.face(f).unwrap().surface().is_planar())
        .flat_map(|(_, range)| mesh.indices[range[0] as usize..range[1] as usize].chunks_exact(3))
        .map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize]);
            0.5 * (b - a).cross(c - a).length()
        })
        .sum()
}

/// What an accepted result looks like when it is measured without
/// `solid_volume`: validation, and at two deflections the mesh's open and
/// non-manifold edges and the volume it encloses, held to the closed form
/// within the volume between the curved faces and their mesh (at most the
/// deflection times their area).
///
/// No mesh edge may be open. `tangent_lines` are the vertical lines `(x, y)`
/// (unit scale) of a named defect: when it is not empty, at most one
/// non-manifold mesh edge is allowed, and both its ends must lie on one of
/// those lines; when it is empty (an exact result), none is.
fn assert_mesh_geometry(
    topo: &Topology,
    solid: SolidId,
    volume: f64,
    s: f64,
    tangent_lines: &[(f64, f64)],
    what: &str,
) {
    assert_mesh_geometry_at(
        topo,
        solid,
        volume,
        (s, &[0.01 * s, 0.002 * s]),
        tangent_lines,
        what,
    );
}

/// [`assert_mesh_geometry`] at the given deflections.
fn assert_mesh_geometry_at(
    topo: &Topology,
    solid: SolidId,
    volume: f64,
    (s, deflections): (f64, &[f64]),
    tangent_lines: &[(f64, f64)],
    what: &str,
) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{what}: {:?}", report.issues);
    for &deflection in deflections {
        // `tessellate_solid`'s mesh, with each face's triangles together.
        let (mesh, face_offsets) = tessellate_solid_grouped_with_tolerance(
            topo,
            solid,
            deflection,
            remus_math::chord::DEFAULT_ANGULAR_TOL,
        )
        .unwrap();
        assert_eq!(
            boundary_edge_count(&mesh),
            0,
            "{what}: open mesh edges at deflection {deflection}"
        );
        let branching = non_manifold_edges(&mesh);
        assert_eq!(branching.len(), non_manifold_edge_count(&mesh), "{what}");
        assert!(
            branching.len() <= usize::from(!tangent_lines.is_empty()),
            "{what}: non-manifold mesh edges {branching:?} at deflection {deflection}"
        );
        for (a, b) in &branching {
            let on_line = |&(x, y): &(f64, f64)| {
                [a, b]
                    .iter()
                    .all(|p| (p.x() - x * s).abs() <= 1e-9 * s && (p.y() - y * s).abs() <= 1e-9 * s)
            };
            assert!(
                tangent_lines.iter().any(on_line),
                "{what}: non-manifold mesh edge {a:?} – {b:?} is off the tangent lines \
                 {tangent_lines:?} at deflection {deflection}"
            );
        }
        let measured = mesh_volume(&mesh).abs();
        let bound =
            1.5 * deflection * curved_area(topo, solid, &mesh, &face_offsets) + VOLUME_TOL * volume;
        assert!(
            (measured - volume).abs() <= bound,
            "{what}: mesh volume {measured} vs {volume} (bound {bound}) at deflection {deflection}"
        );
    }
}

// ── Eccentric sections against a straight hole edge ─────────────────────

/// Plate thickness of the eccentric cases.
const SLAB: f64 = 0.05;
/// How far the section's major vertex reaches past the slot's near end on
/// the plate's top face: 100 × the default linear tolerance at unit scale.
const POKE: f64 = 1e-5;
/// The slot: x from `a − POKE` to `a + SLOT_LENGTH`, y within ±`SLOT_HALF`.
const SLOT_LENGTH: f64 = 3.0;
const SLOT_HALF: f64 = 0.25;

/// A slotted plate and a radius-1 cylinder tilted so that its section with
/// the plate's top face (z = `SLAB`) is an ellipse of semi-axes `(a, 1)`
/// centred on the origin, whose major vertex reaches `poke` past the slot's
/// near end (a negative `poke` stops short of it). Going down through the plate the section slides toward the
/// slot (by `tan θ` per unit height), so the cylinder also cuts the slot's
/// walls. Returns the plate, the cylinder and the cylinder's length.
fn eccentric_case(topo: &mut Topology, s: f64, a: f64, poke: f64) -> (SolidId, SolidId, f64) {
    eccentric_case_with_slot(topo, s, a, poke, (-SLOT_HALF, SLOT_HALF), -a - 1.0)
}

/// The plate's extent across the slot: y from −3 to 3, or to 2 past the
/// slot's far side.
fn plate_width((_, y1): (f64, f64)) -> (f64, f64) {
    (-3.0, (y1 + 2.0).max(3.0))
}

/// [`eccentric_case`] with the slot across `(y0, y1)` and the plate's near
/// end at `x_min` (`−a − 1` clears the section; past `−a` the section runs
/// off the plate there).
fn eccentric_case_with_slot(
    topo: &mut Topology,
    s: f64,
    a: f64,
    poke: f64,
    (y0, y1): (f64, f64),
    x_min: f64,
) -> (SolidId, SolidId, f64) {
    let tan = (a * a - 1.0).sqrt();
    let x_max = a + SLOT_LENGTH + SLAB * tan + 2.0;
    let (w0, w1) = plate_width((y0, y1));
    let plate = make_box(topo, (x_max - x_min) * s, (w1 - w0) * s, SLAB * s).unwrap();
    transform_solid(topo, plate, &Mat4::translation(x_min * s, w0 * s, 0.0)).unwrap();
    let slot = make_box(
        topo,
        (SLOT_LENGTH + poke) * s,
        (y1 - y0) * s,
        (SLAB + 2.0) * s,
    )
    .unwrap();
    transform_solid(topo, slot, &Mat4::translation((a - poke) * s, y0 * s, -s)).unwrap();
    let plate = boolean(topo, BooleanOp::Cut, plate, slot).unwrap();
    // The seam is turned to the side (+y), away from the slot.
    let (cylinder, length) = tilted_cylinder(topo, s, a, PI / 2.0);
    (plate, cylinder, length)
}

/// The radius-1 cylinder of [`eccentric_case`], its axis direction
/// (−sin θ, 0, cos θ) with cos θ = 1/a, through (0, 0, SLAB); the caps sit
/// at z = −2 and z = SLAB + 2, clear of the plate. Its seam is turned by
/// `seam` about its axis from the side of the sections' major vertex.
/// Returns the cylinder and its length (unit scale).
fn tilted_cylinder(topo: &mut Topology, s: f64, a: f64, seam: f64) -> (SolidId, f64) {
    let theta = (1.0 / a).acos();
    let below = (SLAB + 2.0) * a;
    let length = (SLAB + 4.0) * a;
    let cylinder = make_cylinder(topo, s, length * s).unwrap();
    let placement = Mat4::translation(0.0, 0.0, SLAB * s)
        * Mat4::rotation_y(-theta)
        * Mat4::translation(0.0, 0.0, -below * s)
        * Mat4::rotation_z(seam);
    transform_solid(topo, cylinder, &placement).unwrap();
    (cylinder, length)
}

/// Adaptive Simpson quadrature of a function that is smooth between the
/// given breakpoints.
fn integrate(f: &dyn Fn(f64) -> f64, breaks: &[f64], tol: f64) -> f64 {
    fn simpson(a: f64, b: f64, fa: f64, fm: f64, fb: f64) -> f64 {
        (b - a) / 6.0 * (fa + 4.0 * fm + fb)
    }
    fn recurse(
        f: &dyn Fn(f64) -> f64,
        (a, b): (f64, f64),
        (fa, fm, fb): (f64, f64, f64),
        whole: f64,
        tol: f64,
        depth: u32,
    ) -> f64 {
        let m = 0.5 * (a + b);
        let (lm, rm) = (0.5 * (a + m), 0.5 * (m + b));
        let (flm, frm) = (f(lm), f(rm));
        let left = simpson(a, m, fa, flm, fm);
        let right = simpson(m, b, fm, frm, fb);
        if depth == 0 || (left + right - whole).abs() <= 15.0 * tol {
            return left + right + (left + right - whole) / 15.0;
        }
        recurse(f, (a, m), (fa, flm, fm), left, 0.5 * tol, depth - 1)
            + recurse(f, (m, b), (fm, frm, fb), right, 0.5 * tol, depth - 1)
    }
    breaks
        .windows(2)
        .map(|w| {
            let (a, b) = (w[0], w[1]);
            let (fa, fm, fb) = (f(a), f(0.5 * (a + b)), f(b));
            let whole = simpson(a, b, fa, fm, fb);
            recurse(f, (a, b), (fa, fm, fb), whole, tol, 40)
        })
        .sum()
}

/// Volume (unit scale) the tilted cylinder of [`eccentric_case`] shares
/// with the slotted plate: by Cavalieri each horizontal section of the
/// cylinder is an ellipse of area `π a`, less what of it lies over the
/// slot — the unit disc inside the slot's rectangle mapped to the
/// ellipse's chart, times `a`.
fn eccentric_common(a: f64, poke: f64) -> f64 {
    let tan = (a * a - 1.0).sqrt();
    let (x0, x1) = (a - poke, a + SLOT_LENGTH);
    let centre = |z: f64| (SLAB - z) * tan;
    let over_slot = |z: f64| {
        let c = centre(z);
        a * disc_in_rect(1.0, (x0 - c) / a, (x1 - c) / a, -SLOT_HALF, SLOT_HALF)
    };
    // Where the slot's corners or its far end meet the section.
    let reach = (1.0 - SLOT_HALF * SLOT_HALF).sqrt() * a;
    let mut breaks = vec![0.0, SLAB];
    for c in [
        x0 - a,
        x1 - a,
        x0 - reach,
        x0 + reach,
        x1 - reach,
        x1 + reach,
    ] {
        let z = SLAB - c / tan;
        if z > 0.0 && z < SLAB {
            breaks.push(z);
        }
    }
    breaks.sort_by(f64::total_cmp);
    let slot = integrate(&over_slot, &breaks, 1e-15 * a);
    PI * a * SLAB - slot
}

fn eccentric_plate_volume(a: f64, poke: f64) -> f64 {
    eccentric_plate_volume_with_slot(a, poke, (-SLOT_HALF, SLOT_HALF), -a - 1.0)
}

fn eccentric_plate_volume_with_slot(a: f64, poke: f64, (y0, y1): (f64, f64), x_min: f64) -> f64 {
    let tan = (a * a - 1.0).sqrt();
    let length = a + SLOT_LENGTH + SLAB * tan + 2.0 - x_min;
    let (w0, w1) = plate_width((y0, y1));
    (length * (w1 - w0) - (SLOT_LENGTH + poke) * (y1 - y0)) * SLAB
}

/// One eccentric boolean: the operation's result, and the closed-form
/// volume (scaled).
fn eccentric_boolean(
    s: f64,
    a: f64,
    poke: f64,
    op: BooleanOp,
) -> (Topology, Result<SolidId, OperationsError>, f64) {
    let mut topo = Topology::new();
    let (plate, cylinder, length) = eccentric_case(&mut topo, s, a, poke);
    let volume = expected(
        op,
        eccentric_plate_volume(a, poke),
        PI * length,
        eccentric_common(a, poke),
    ) * s.powi(3);
    let result = boolean(&mut topo, op, plate, cylinder);
    (topo, result, volume)
}

/// An accepted eccentric result: exact by [`assert_exact`]'s bar (bar the
/// face census: the tunnel is one cylinder face), the same by the mesh, and
/// air or material where the tunnel runs through the plate.
fn assert_eccentric_exact(
    topo: &Topology,
    result: SolidId,
    volume: f64,
    s: f64,
    (a, op): (f64, BooleanOp),
    what: &str,
) {
    assert_eccentric_exact_at(
        topo,
        result,
        volume,
        (s, &[0.01 * s, 0.002 * s]),
        (a, op),
        what,
    );
}

/// [`assert_eccentric_exact`] with the mesh checked at `deflections`.
fn assert_eccentric_exact_at(
    topo: &Topology,
    result: SolidId,
    volume: f64,
    (s, deflections): (f64, &[f64]),
    (a, op): (f64, BooleanOp),
    what: &str,
) {
    let measured = solid_volume(topo, result, 0.002 * s).unwrap();
    assert!(
        (measured - volume).abs() <= 1e-9 * volume,
        "{what}: volume {measured} vs slicing integral {volume}"
    );
    assert_mesh_geometry_at(topo, result, volume, (s, deflections), &[], what);
    // On the cylinder's axis half-way through the plate, and in the plate
    // beside the tunnel.
    let tan = (a * a - 1.0).sqrt();
    let on_axis = classify(topo, result, s, (0.5 * SLAB * tan, 0.0, 0.5 * SLAB));
    let wanted = if op == BooleanOp::Cut {
        PointClassification::Outside
    } else {
        PointClassification::Inside
    };
    assert_eq!(on_axis, wanted, "{what}: on the axis");
    assert_eq!(
        classify(topo, result, s, (0.0, 2.0, 0.5 * SLAB)),
        PointClassification::Inside,
        "{what}: beside the tunnel"
    );
}

/// A tilted cylinder whose section with a slotted plate's top face is an
/// ellipse of axes (a, 1), its major vertex 1e-5 past the slot's near end:
/// 100 tolerances in the plane. Measured on the plane alone that is a
/// crossing; but the plane meets the cylinder at a grazing angle there, and
/// the edge enters the cylinder by only `1e-5 · s / a` (1e-8 for the axes
/// (1000, 1)). Where that is within the tolerance the two crossings and a
/// touch are the same contact, and the pair is refused by name; where it is
/// not, the result is exact. Nothing is accepted wrong.
///
/// The contact used to be measured in the chart that maps the ellipse to
/// the unit circle, scaled by the smaller semi-axis, and read as a touch
/// for (10, 1) at scale 0.1, (100, 1) up to scale 1 and (1000, 1) at every
/// scale: the hole's crossings were dropped and the trim kept spans across
/// the slot. The engine built wrong bodies (volume 12 % to 480 % off),
/// which the acceptance gate refused.
#[test]
fn an_eccentric_section_past_a_hole_edge_is_exact_or_refused() {
    let tol = remus_math::tolerance::Tolerance::new().linear;
    for a in [10.0, 100.0, 1000.0] {
        for s in SCALES {
            for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                let what = format!("eccentric {op:?} axes ({a}, 1) scale {s}");
                let (topo, result, volume) = eccentric_boolean(s, a, POKE, op);
                // How far the slot's near end enters the cylinder.
                let depth = POKE * s / a;
                match result {
                    Ok(result) => {
                        assert_eccentric_exact(&topo, result, volume, s, (a, op), &what);
                    }
                    Err(OperationsError::ExactOnlyUnattainable { .. }) => {
                        assert!(depth < 10.0 * tol, "{what}: refused at depth {depth:e}");
                    }
                    Err(other) => panic!("{what}: untyped refusal {other}"),
                }

                // The engine names the grazing contact rather than build a
                // body from half a reading of it.
                if depth <= 0.5 * tol {
                    let mut topo = Topology::new();
                    let (plate, cylinder, _) = eccentric_case(&mut topo, s, a, POKE);
                    let algo_op = if op == BooleanOp::Cut {
                        remus_algo::bop::BooleanOp::Cut
                    } else {
                        remus_algo::bop::BooleanOp::Fuse
                    };
                    let error = remus_algo::gfa::boolean(&mut topo, algo_op, plate, cylinder)
                        .expect_err("a hole edge grazing the cut surface");
                    assert!(
                        error.to_string().contains("cannot be told from a tangency"),
                        "{what}: {error}"
                    );
                }
            }
        }
    }
}

/// The milder eccentricities with the slot's near end well inside the
/// section (1e-3 past the vertex): exact at every scale.
#[test]
fn an_eccentric_section_well_past_a_hole_edge_is_exact() {
    for a in [10.0, 100.0] {
        for s in SCALES {
            for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                let what = format!("eccentric {op:?} axes ({a}, 1) poke 1e-3 scale {s}");
                let (topo, result, volume) = eccentric_boolean(s, a, 1e-3, op);
                let result = result.unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_eccentric_exact(&topo, result, volume, s, (a, op), &what);
            }
        }
    }
}

/// The scales of the B265 cases: the suite's three, a thousandth and a
/// thousand.
const WIDE_SCALES: [f64; 5] = [1e-3, 0.1, 1.0, 10.0, 1e3];

/// A B265 result: exact by [`assert_eccentric_exact_at`], with the
/// tunnel's (cut) or the tunnel's and the cylinder's two outside pieces'
/// (fuse) exact cylinder faces and planes for the rest. At scale 1e-3 the
/// plate is 5e-5 thick and the band of the cylinder's lateral between its
/// two sections is narrower in the cylinder's chart than the clearance the
/// certified re-partition keeps from its curves there (100 tolerances over
/// the smaller of the radius and 1): the engine refuses it, and the public
/// boolean with it, by name.
fn assert_b265_exact_or_refused(
    topo: &Topology,
    result: Result<SolidId, OperationsError>,
    volume: f64,
    (s, deflections): (f64, &[f64]),
    (a, op): (f64, BooleanOp),
    what: &str,
) {
    let result = match result {
        Ok(result) => result,
        Err(OperationsError::ExactOnlyUnattainable { .. }) if s < 0.01 => return,
        Err(other) => panic!("{what}: {other}"),
    };
    let faces = solid_faces(topo, result).unwrap();
    let cylinders = faces
        .iter()
        .filter(|&&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
        .count();
    let planes = faces
        .iter()
        .filter(|&&f| topo.face(f).unwrap().surface().is_planar())
        .count();
    let wanted = if op == BooleanOp::Cut { 1 } else { 2 };
    assert_eq!(cylinders, wanted, "{what}: cylinder faces");
    assert_eq!(cylinders + planes, faces.len(), "{what}: a face is neither");
    assert_eccentric_exact_at(topo, result, volume, (s, deflections), (a, op), what);
}

/// A tilted cylinder of axes (10, 1) whose top section stops short of the
/// slot (B265). Going down through the plate the section slides
/// `SLAB · tan θ` ≈ 0.4975 toward the slot, so a section stopping 0.3 or
/// 0.45 short at the top crosses the slot's near end below it: the cylinder
/// enters the slot through its end wall only, and the bottom face's section
/// crosses the slot's edge. Stopping 0.5 short (the case first reported) it
/// misses the slot, passing 2.3e-4 · s from its lower edge.
///
/// Each came out of the engine wrong (the fuse lost most of the cylinder),
/// and the acceptance gate refused it: the established splitter left the
/// cylinder's lateral face whole, without the closed section(s), and the
/// check for a section left out of a partition gave the face's straight
/// seam the slack of a curve's chord, a tenth of its length, which took in
/// the section's midpoint 0.14 · s away from it; the certified
/// re-partition was never tried. Measured against the slicing integral,
/// with the face census, validation, a watertight mesh at two deflections
/// and the material probes, cut and fused, at five scales.
#[test]
fn a_tilted_cylinder_entering_a_slot_below_the_top_face_is_exact() {
    for poke in [-0.5, -0.45, -0.3] {
        for s in WIDE_SCALES {
            for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                let what = format!("slot below the top {op:?} poke {poke} scale {s}");
                let (topo, result, volume) = eccentric_boolean(s, 10.0, poke, op);
                assert_b265_exact_or_refused(
                    &topo,
                    result,
                    volume,
                    (s, &[0.01 * s, 0.002 * s]),
                    (10.0, op),
                    &what,
                );
            }
        }
    }
}

/// The defect of B265 without a slot: a cylinder tilted so far from the
/// plate's normal (sections ellipses of axes (a, 1), from a ≈ 3.5 on) that
/// a tenth of its seam line's length reaches across its sections passed
/// through a plain plate with its lateral face whole and its sections
/// dropped. Each horizontal section lies whole in the plate, so the plate
/// shares the closed form `π a · SLAB` with the cylinder. The cylinder is
/// turned about its axis so that its seam runs beside the sections' minor
/// vertex (as in the slot cases), near their major vertex, and in between.
/// One boolean of the plain plate with the cylinder of axes (a, 1) of
/// [`tilted_cylinder`], its seam turned by `seam`: the topology, the result
/// and the closed-form volume (scaled). Each horizontal section lies whole
/// in the plate, so the plate shares `π a · SLAB` with the cylinder.
fn steep_plate_boolean(
    s: f64,
    a: f64,
    seam: f64,
    op: BooleanOp,
) -> (Topology, Result<SolidId, OperationsError>, f64) {
    let tan = (a * a - 1.0).sqrt();
    let (x_min, x_max) = (-a - 1.0, a + SLAB * tan + 1.0);
    let plate_volume = (x_max - x_min) * 6.0 * SLAB;
    let mut topo = Topology::new();
    let plate = make_box(&mut topo, (x_max - x_min) * s, 6.0 * s, SLAB * s).unwrap();
    let at = Mat4::translation(x_min * s, -3.0 * s, 0.0);
    transform_solid(&mut topo, plate, &at).unwrap();
    let (cylinder, length) = tilted_cylinder(&mut topo, s, a, seam);
    let volume = expected(op, plate_volume, PI * length, PI * a * SLAB) * s.powi(3);
    let result = boolean(&mut topo, op, plate, cylinder);
    (topo, result, volume)
}

/// The (100, 1) cylinder is 405 long: mesh it coarser.
fn steep_plate_mesh(a: f64, s: f64) -> [f64; 2] {
    if a > 50.0 {
        [0.05 * s, 0.02 * s]
    } else {
        [0.01 * s, 0.002 * s]
    }
}

#[test]
fn a_steeply_tilted_cylinder_through_a_plate_is_exact() {
    for a in [4.0_f64, 10.0, 100.0] {
        for seam in [0.5 * PI, 0.3, 2.0] {
            for s in WIDE_SCALES {
                for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                    let what = format!("steep cylinder {op:?} axes ({a}, 1) seam {seam} scale {s}");
                    let (topo, result, volume) = steep_plate_boolean(s, a, seam, op);
                    assert_b265_exact_or_refused(
                        &topo,
                        result,
                        volume,
                        (s, &steep_plate_mesh(a, s)),
                        (a, op),
                        &what,
                    );
                }
            }
        }
    }
}

/// The review of B265: the cylinder of axes (10, 1) through the plain
/// plate with its seam turned within the band of the generator through its
/// sections' midpoints (their far major vertices). The dropped sections'
/// midpoints then lay on the seam, the check read the seam as the sections,
/// the re-partition was skipped, and the gate refused the open result. Each
/// section is now read at eight interior samples, and a seam stands in for
/// a section only where it follows all of them.
#[test]
fn a_steep_cylinder_with_its_seam_beside_its_sections_midpoints_is_exact() {
    for seam in [5e-5, -5e-5, 1e-6] {
        for s in [0.1, 1.0, 10.0] {
            for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                let what = format!("seam beside the midpoints {op:?} seam {seam} scale {s}");
                let (topo, result, volume) = steep_plate_boolean(s, 10.0, seam, op);
                assert_b265_exact_or_refused(
                    &topo,
                    result,
                    volume,
                    (s, &steep_plate_mesh(10.0, s)),
                    (10.0, op),
                    &what,
                );
            }
        }
    }
}

/// Open: with the seam turned within about 1e-3 rad of the generator through
/// the sections' near major vertices (`π` from the midpoints), the boolean
/// builds a body that classifies right at 4000 random points round the
/// tunnel and meshes to the same volume as the other seam turns, but
/// `solid_volume` reads it through its face-tessellation route (the exact
/// analytic-face route declines) and comes back 0.08 % low for the fuse.
/// On `main` the boolean refused these placements.
#[test]
#[ignore = "open: solid_volume falls back to face tessellation for a seam within 1e-3 rad of a section vertex"]
fn a_steep_cylinder_with_its_seam_beside_its_sections_vertex_measures_exactly() {
    for seam in [PI + 5e-5, PI - 5e-5] {
        for op in [BooleanOp::Cut, BooleanOp::Fuse] {
            let what = format!("seam beside the vertex {op:?} seam {seam}");
            let (topo, result, volume) = steep_plate_boolean(1.0, 10.0, seam, op);
            assert_b265_exact_or_refused(
                &topo,
                result,
                volume,
                (1.0, &steep_plate_mesh(10.0, 1.0)),
                (10.0, op),
                &what,
            );
        }
    }
}

// ── Contacts of the finite edge and at a hole's corner ─────────────────────

/// The reviewer's disjoint hole through the public boolean: the tilted
/// cylinder of axes (1000, 1) and a slot whose near side stands 1e-5 inside
/// the section's major vertex, but across y = 10..11, where the section
/// (y = −1..1 at every height) never reaches it. The LINE of the slot's
/// near side grazes the section at y ≈ 0, and its chord there was tested
/// against the cylinder before the chord was found to miss the side: the
/// whole cut came back `ExactOnlyUnattainable`. With the chord held to the
/// side, the slot plays no part and the result is exact: the slicing
/// integral (each section the ellipse of axes (a, 1) cut off at the plate's
/// near end, the slot clear of all of them) with validation, a watertight
/// mesh and the material probes.
///
/// The plate ends at x = −a/2, so the top section also crosses the plate's
/// outline and is trimmed there. A section lying whole inside a plate face
/// (the plate running past −a) is refused by the acceptance gate with or
/// without the slot, on `main` as here: a separate defect of the closed
/// tilted section, not of the holes.
#[test]
fn an_eccentric_section_beside_a_remote_slot_is_exact() {
    let slot = (10.0, 11.0);
    // The (1000, 1) cylinder is 4050 long: its mesh at 0.002 · s passes the
    // tessellator's work limit, so it is meshed coarser (the volume is still
    // measured at 0.002 · s), and only at the reviewer's scale, 1, to keep
    // the test's run time down. At (100, 1) the slot's line enters the
    // cylinder by 1e-7 · s, which refused scales 0.1 and 1.
    for (a, mesh, scales) in [
        (100.0_f64, [0.01, 0.002], &SCALES[..]),
        (1000.0, [0.05, 0.02], &[1.0][..]),
    ] {
        let x_min = -0.5 * a;
        let tan = (a * a - 1.0).sqrt();
        // Each section is the ellipse of axes (a, 1) about
        // x = (SLAB − z) tan θ, of which the plate keeps x ≥ x_min.
        let on_plate = |z: f64| {
            let c = (SLAB - z) * tan;
            a * disc_in_rect(1.0, (x_min - c) / a, 2.0, -2.0, 2.0)
        };
        let common = integrate(&on_plate, &[0.0, SLAB], 1e-15 * a);
        for &s in scales {
            for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                let what = format!("remote slot {op:?} axes ({a}, 1) scale {s}");
                let mut topo = Topology::new();
                let (plate, cylinder, length) =
                    eccentric_case_with_slot(&mut topo, s, a, POKE, slot, x_min);
                let volume = expected(
                    op,
                    eccentric_plate_volume_with_slot(a, POKE, slot, x_min),
                    PI * length,
                    common,
                ) * s.powi(3);
                let result = boolean(&mut topo, op, plate, cylinder)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                let deflections = mesh.map(|d| d * s);
                assert_eccentric_exact_at(&topo, result, volume, (s, &deflections), (a, op), &what);
            }
        }
    }
}

/// Thickness of the needle plate.
const NEEDLE_SLAB: f64 = 1e-4;
/// The needle plate's extent: x from −0.5 to 3.5 (the top section runs off
/// its near end), y within ±1e-3.
const NEEDLE_PLATE: [f64; 3] = [-0.5, 3.5, 1e-3];
/// The needle's radius: the section's minor semi-axis.
const NEEDLE_R: f64 = 5e-5;
/// The slot of the needle plate: x from 0.996 to 1.1, y from the corner
/// where the top section crosses x = 0.996 up to 1e-4.
const NEEDLE_SLOT: [f64; 4] = [0.996, 1.1, -4.467_661_58e-6, 1e-4];

/// The reviewer's corner case through the public boolean: a plate
/// `NEEDLE_SLAB` thick with a through slot, and a cylinder of radius
/// `NEEDLE_R` laid nearly flat (its axis `cos θ = NEEDLE_R` from vertical,
/// through the origin of the top face), whose section with the top face is
/// the ellipse of axes (1, 5e-5) about the origin. The slot's corner is
/// where that ellipse crosses the slot's near side; the side's other
/// crossing is 8.9e-6 above it. Returns the plate, the cylinder and the
/// cylinder's length.
fn needle_case(topo: &mut Topology) -> (SolidId, SolidId, f64) {
    let [p0, p1, half] = NEEDLE_PLATE;
    let plate = make_box(topo, p1 - p0, 2.0 * half, NEEDLE_SLAB).unwrap();
    transform_solid(topo, plate, &Mat4::translation(p0, -half, 0.0)).unwrap();
    let [x0, x1, y0, y1] = NEEDLE_SLOT;
    let slot = make_box(topo, x1 - x0, y1 - y0, NEEDLE_SLAB + 2e-3).unwrap();
    transform_solid(topo, slot, &Mat4::translation(x0, y0, -1e-3)).unwrap();
    let plate = boolean(topo, BooleanOp::Cut, plate, slot).unwrap();

    // Caps 2e-4 above and below the plate, clear of it by more than the
    // needle's radius.
    let theta = NEEDLE_R.acos();
    let below = (NEEDLE_SLAB + 2e-4) / NEEDLE_R;
    let length = (NEEDLE_SLAB + 4e-4) / NEEDLE_R;
    let cylinder = make_cylinder(topo, NEEDLE_R, length).unwrap();
    let placement = Mat4::translation(0.0, 0.0, NEEDLE_SLAB)
        * Mat4::rotation_y(-theta)
        * Mat4::translation(0.0, 0.0, -below)
        * Mat4::rotation_z(PI / 2.0);
    transform_solid(topo, cylinder, &placement).unwrap();
    (plate, cylinder, length)
}

/// Volume the needle shares with the slotted plate: each horizontal
/// section is an ellipse of axes (a, b) = (1 / sin θ, b) (θ the axis's
/// angle from vertical), less what of it lies off the plate's ends or over
/// the slot (the unit disc in the ellipse's chart, times a · b).
fn needle_common() -> f64 {
    let b = NEEDLE_R;
    let a = 1.0 / (1.0 - b * b).sqrt();
    let tan = (1.0 - b * b).sqrt() / b;
    let [x0, x1, y0, y1] = NEEDLE_SLOT;
    let [p0, p1, half] = NEEDLE_PLATE;
    let section = |z: f64| {
        let c = (NEEDLE_SLAB - z) * tan;
        let chart = |u: f64| (u - c) / a;
        a * b
            * (disc_in_rect(1.0, chart(p0), chart(p1), -half / b, half / b)
                - disc_in_rect(1.0, chart(x0), chart(x1), y0 / b, y1 / b))
    };
    let mut breaks = vec![0.0, NEEDLE_SLAB];
    let corner = a * (1.0 - (y0 / b).powi(2)).sqrt();
    for x in [x0, x1, p0, p1] {
        for reach in [-a, a, -corner, corner] {
            let z = NEEDLE_SLAB - (x - reach) / tan;
            if z > 0.0 && z < NEEDLE_SLAB {
                breaks.push(z);
            }
        }
    }
    breaks.sort_by(f64::total_cmp);
    integrate(&section, &breaks, 1e-15 * PI * a * b * NEEDLE_SLAB)
}

/// The needle through the slot's corner: the two crossings of the slot's
/// near side are closer than the distance at which the trim takes two
/// crossings for one, and the section between them runs 4.5e-6 inside the
/// slot, so they are neither one crossing nor a touch. The engine refuses
/// the pair by name and the boolean is `ExactOnlyUnattainable`; it used to
/// exempt the side (its crossing at the corner deferred the count to the
/// neighbouring side) and keep both crossings, one of which the trim then
/// dropped. An accepted result would have to be exact by the slicing
/// integral; none is.
///
/// (The plate is 1e-4 thick: at 1e-5 the slot cut itself is refused by the
/// acceptance gate, so the needle never meets the slot.)
#[test]
fn a_needle_through_a_slot_corner_is_refused_by_name() {
    for op in [BooleanOp::Cut, BooleanOp::Fuse] {
        let what = format!("needle {op:?}");
        let mut topo = Topology::new();
        let (plate, cylinder, length) = needle_case(&mut topo);
        match boolean(&mut topo, op, plate, cylinder) {
            // Not reached today; an accepted result would have to be the
            // slicing integral, validated and watertight.
            Ok(result) => {
                let [x0, x1, y0, y1] = NEEDLE_SLOT;
                let [p0, p1, half] = NEEDLE_PLATE;
                let plate_volume = ((p1 - p0) * 2.0 * half - (x1 - x0) * (y1 - y0)) * NEEDLE_SLAB;
                let volume = expected(
                    op,
                    plate_volume,
                    PI * NEEDLE_R * NEEDLE_R * length,
                    needle_common(),
                );
                let measured = solid_volume(&topo, result, 1e-6).unwrap();
                assert!(
                    (measured - volume).abs() <= 1e-9 * volume,
                    "{what}: accepted with volume {measured} vs slicing integral {volume}"
                );
                assert_mesh_geometry(&topo, result, volume, 1e-4, &[], &what);
            }
            Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
            Err(other) => panic!("{what}: untyped refusal {other}"),
        }
        let mut topo = Topology::new();
        let (plate, cylinder, _) = needle_case(&mut topo);
        let algo_op = if op == BooleanOp::Cut {
            remus_algo::bop::BooleanOp::Cut
        } else {
            remus_algo::bop::BooleanOp::Fuse
        };
        let error = remus_algo::gfa::boolean(&mut topo, algo_op, plate, cylinder)
            .expect_err("crossings closer than the merge distance");
        assert!(
            error
                .to_string()
                .contains("the distance at which two crossings are one"),
            "{what}: {error}"
        );
    }
}

// ── A cutter in the plane of the inner wall ─────────────────────────────

/// A cutter whose axis lies in the plane of the shelled box's inner wall
/// (y = 98), half in the wall and half in the cavity.
///
/// Above the floor it leaves a half-round groove in the wall, which is
/// exact. Through the floor as well, the cutter's wall is one face made of
/// the ring through the floor and the half band above it, with the
/// cutter's seam lying on the inner wall's plane. The established split of
/// that face is wrong: a ring with one rim and nothing above it and a half
/// band that does not close. The body validated and was accepted (96 open
/// mesh edges, the volume off by more than the whole cut) for the radii
/// that leave the cavity floor by more than its extent margin; a cylinder
/// face with one rim has no end along its axis, and assembly refuses it by
/// name. The face splitter's chart rescue now partitions the half band, a
/// plain partial-turn wall, so these cuts build. Every one of them is exact
/// (the closed-form volume, validation, edge uses, a closed mesh, and
/// material in and beside the groove, through the floor too) or refused by
/// name, through the public boolean and the raw GFA. One cut through the
/// floor (scale 0.1, r = 0.5) is pinned to build.
#[test]
fn a_cutter_in_the_plane_of_the_inner_wall_is_exact_or_refused() {
    use PointClassification::{Inside, Outside};
    let assert_groove =
        |topo: &Topology, result: SolidId, s: f64, r: f64, through: bool, what: &str| {
            let cases = [
                // In the cutter, in the wall: cut.
                ((96.0, 98.0 + 0.5 * r, 15.0), Outside),
                // Beside the cutter, in the wall: kept.
                ((96.0, 99.0 + 0.5 * r, 15.0), Inside),
                // In the cutter, in the floor: cut only through the floor.
                (
                    (96.0, 98.0 - 0.5 * r, 1.0),
                    if through { Outside } else { Inside },
                ),
                // Beside the cutter, in the floor: kept.
                ((95.5 - r, 97.0, 1.0), Inside),
            ];
            for (at, want) in cases {
                assert_eq!(classify(topo, result, s, at), want, "{what}: probe {at:?}");
            }
        };
    for s in SCALES {
        for r in [0.5_f64, 1.0, 1.5] {
            for (span, through_the_floor) in [((10.0, 30.0), false), ((-10.0, 30.0), true)] {
                let what = format!("wall-plane cutter r={r} span={span:?} scale {s}");
                // Through the floor at scale 0.1, r = 0.5 builds exact: pinned.
                let pinned =
                    through_the_floor && (s - 0.1).abs() < 1e-12 && (r - 0.5).abs() < 1e-12;
                let at = (96.0, 98.0);
                let mut topo = Topology::new();
                let body = shelled_box(&mut topo, s);
                let tool = cylinder_at(&mut topo, s, r, at, span.0, span.1);
                let volume = SHELL_VOLUME - in_shell(r, at.0, at.1, span.0, span.1);
                match boolean(&mut topo, BooleanOp::Cut, body, tool) {
                    Ok(result) => {
                        assert_exact(&topo, result, volume * s.powi(3), s, 1, &what);
                        assert_groove(&topo, result, s, r, through_the_floor, &what);
                    }
                    Err(OperationsError::ExactOnlyUnattainable { .. }) => {
                        assert!(through_the_floor && !pinned, "{what}: refused");
                    }
                    Err(other) => panic!("{what}: untyped refusal {other}"),
                }
                if through_the_floor && s >= 1.0 {
                    let mut topo = Topology::new();
                    let body = shelled_box(&mut topo, s);
                    let tool = cylinder_at(&mut topo, s, r, at, span.0, span.1);
                    match remus_algo::gfa::boolean(
                        &mut topo,
                        remus_algo::bop::BooleanOp::Cut,
                        body,
                        tool,
                    ) {
                        Ok(result) => {
                            let what = format!("{what} (raw GFA)");
                            assert_exact(&topo, result, volume * s.powi(3), s, 1, &what);
                            assert_groove(&topo, result, s, r, true, &what);
                        }
                        Err(error) => assert!(
                            error.to_string().contains("not bounded along the axis"),
                            "{what}: {error}"
                        ),
                    }
                }
            }
        }
    }
}

// ── Certify or refuse: the third review round's reproducers ─────────────

/// Signed area of the triangle (origin, `a`, `b`) inside the disc of radius
/// `r` about the origin: triangles where the edge runs inside the disc,
/// sectors where it runs outside.
fn disc_in_triangle(r: f64, a: (f64, f64), b: (f64, f64)) -> f64 {
    let cross = |u: (f64, f64), v: (f64, f64)| u.0 * v.1 - u.1 * v.0;
    let dot = |u: (f64, f64), v: (f64, f64)| u.0 * v.0 + u.1 * v.1;
    let triangle = |u, v| 0.5 * cross(u, v);
    let sector = |u, v| 0.5 * r * r * cross(u, v).atan2(dot(u, v));
    let (inside_a, inside_b) = (dot(a, a) <= r * r, dot(b, b) <= r * r);
    if inside_a && inside_b {
        return triangle(a, b);
    }
    // Where the edge a + t (b − a) meets the circle.
    let d = (b.0 - a.0, b.1 - a.1);
    let (qa, qb, qc) = (dot(d, d), 2.0 * dot(a, d), dot(a, a) - r * r);
    let disc = qb * qb - 4.0 * qa * qc;
    if disc <= 0.0 {
        return sector(a, b);
    }
    let root = disc.sqrt();
    let (t1, t2) = ((-qb - root) / (2.0 * qa), (-qb + root) / (2.0 * qa));
    let at = |t: f64| (a.0 + t * d.0, a.1 + t * d.1);
    if inside_a {
        let p = at(t2);
        triangle(a, p) + sector(p, b)
    } else if inside_b {
        let p = at(t1);
        sector(a, p) + triangle(p, b)
    } else if t1 >= 1.0 || t2 <= 0.0 {
        sector(a, b)
    } else {
        let (p, q) = (at(t1), at(t2));
        sector(a, p) + triangle(p, q) + sector(q, b)
    }
}

/// Area of the disc of radius `r` about `centre` inside the simple polygon
/// `corners`.
fn disc_in_polygon(r: f64, centre: (f64, f64), corners: &[(f64, f64)]) -> f64 {
    let about = |p: (f64, f64)| (p.0 - centre.0, p.1 - centre.1);
    (0..corners.len())
        .map(|i| {
            disc_in_triangle(
                r,
                about(corners[i]),
                about(corners[(i + 1) % corners.len()]),
            )
        })
        .sum::<f64>()
        .abs()
}

fn polygon_area(corners: &[(f64, f64)]) -> f64 {
    (0..corners.len())
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % corners.len()]);
            0.5 * (a.0 * b.1 - a.1 * b.0)
        })
        .sum()
}

/// A plate over the rectangle `(x0, y0) .. (x1, y1)` from `z0` up
/// `thickness`, with a through hole of plan `hole`: one planar face with an
/// inner wire, extruded. Its own volume is checked against the polygons.
fn holed_plate(
    topo: &mut Topology,
    ((x0, y0), (x1, y1)): ((f64, f64), (f64, f64)),
    hole: &[(f64, f64)],
    (z0, thickness): (f64, f64),
) -> (SolidId, f64) {
    use remus_math::vec::Vec3;
    use remus_topology::builder::make_polygon_wire;
    use remus_topology::face::Face;

    let at = |&(x, y): &(f64, f64)| Point3::new(x, y, z0);
    let outline = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)];
    let outer: Vec<Point3> = outline.iter().map(at).collect();
    let mut inner: Vec<Point3> = hole.iter().map(at).collect();
    // A hole runs clockwise about the face's normal.
    if polygon_area(hole) > 0.0 {
        inner.reverse();
    }
    let outer = make_polygon_wire(topo, &outer, 1e-7).unwrap();
    let inner = make_polygon_wire(topo, &inner, 1e-7).unwrap();
    let normal = Vec3::new(0.0, 0.0, 1.0);
    let face = topo.add_face(Face::new(
        outer,
        vec![inner],
        FaceSurface::Plane { normal, d: z0 },
    ));
    let plate = remus_operations::extrude::extrude(topo, face, normal, thickness).unwrap();
    let volume = ((x1 - x0) * (y1 - y0) - polygon_area(hole).abs()) * thickness;
    let report = validate_solid(topo, plate).unwrap();
    assert!(report.is_valid(), "holed plate: {:?}", report.issues);
    (plate, volume)
}

/// What a boolean of a holed plate came to.
#[derive(Debug, PartialEq, Eq)]
enum Outcome {
    /// Accepted, and exact: the closed-form volume, valid, a watertight
    /// mesh at both deflections, air and material where asked.
    Exact,
    /// `ExactOnlyUnattainable`, with the engine's own refusal (empty when
    /// the engine built a body and the acceptance gate refused it).
    Refused(String),
}

/// One boolean of a plate and a tool built by `bodies`, held to exact or a
/// typed refusal: an accepted result has the volume `volume` (to the
/// relative `volume_tol` by `solid_volume`, and within the deflection times
/// the curved area by its mesh), validates, meshes watertight at
/// `deflections`, and classifies each of `probes` as stated (`true` is
/// material).
fn hold_to_the_bar(
    bodies: &dyn Fn(&mut Topology) -> (SolidId, SolidId),
    op: BooleanOp,
    (volume, volume_tol): (f64, f64),
    (size, deflections): (f64, &[f64]),
    probes: &[((f64, f64, f64), bool)],
    what: &str,
) -> Outcome {
    let mut topo = Topology::new();
    let (plate, tool) = bodies(&mut topo);
    match boolean(&mut topo, op, plate, tool) {
        Ok(result) => {
            let measured = solid_volume(&topo, result, deflections[0]).unwrap();
            assert!(
                (measured - volume).abs() <= volume_tol * volume,
                "{what}: accepted with volume {measured} vs closed form {volume}"
            );
            assert_mesh_geometry_at(&topo, result, volume, (size, deflections), &[], what);
            for &(at, material) in probes {
                let wanted = if material {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                assert_eq!(
                    classify(&topo, result, 1.0, at),
                    wanted,
                    "{what}: at {at:?}"
                );
            }
            Outcome::Exact
        }
        Err(OperationsError::ExactOnlyUnattainable { .. }) => {
            let mut topo = Topology::new();
            let (plate, tool) = bodies(&mut topo);
            let algo_op = match op {
                BooleanOp::Cut => remus_algo::bop::BooleanOp::Cut,
                BooleanOp::Fuse => remus_algo::bop::BooleanOp::Fuse,
                BooleanOp::Intersect => remus_algo::bop::BooleanOp::Intersect,
            };
            Outcome::Refused(
                remus_algo::gfa::boolean(&mut topo, algo_op, plate, tool)
                    .err()
                    .map(|error| error.to_string())
                    .unwrap_or_default(),
            )
        }
        Err(other) => panic!("{what}: untyped refusal {other}"),
    }
}

/// The slot of the first finding (see `notched_slot` in the algo crate's
/// `plane_hole_tests`): across the unit circle at (1, 0), spanning
/// y = 0 .. 8e-6 · stretch, its left side (3e-6 · stretch² from the circle)
/// notched inward to a tip 5e-8 short of the circle half-way up.
fn notched_slot(stretch: f64) -> Vec<(f64, f64)> {
    let y = |k: f64| k * 1e-6 * stretch;
    let left = 1.0 - 3e-6 * stretch * stretch;
    vec![
        (left, 0.0),
        (1.001, 0.0),
        (1.001, y(8.0)),
        (left, y(8.0)),
        (left, y(6.0)),
        (0.999_999_95, y(4.0)),
        (left, y(2.0)),
    ]
}

/// A unit cylinder through a plate 0.05 thick over `(−0.5, −2) .. (2, 2)`
/// with the through hole `hole`: the bodies, and the closed-form volume of
/// `op`'s result.
fn unit_cylinder_through(
    hole: &[(f64, f64)],
    op: BooleanOp,
) -> (impl Fn(&mut Topology) -> (SolidId, SolidId) + '_, f64) {
    let rect = ((-0.5, -2.0), (2.0, 2.0));
    let thickness = 0.05;
    let plate_volume = (2.5 * 4.0 - polygon_area(hole).abs()) * thickness;
    let common = thickness
        * (disc_in_rect(1.0, -0.5, 2.0, -2.0, 2.0) - disc_in_polygon(1.0, (0.0, 0.0), hole));
    let volume = expected(op, plate_volume, PI * 2.05, common);
    let bodies = move |topo: &mut Topology| {
        let (plate, built) = holed_plate(topo, rect, hole, (0.0, thickness));
        assert!((built - plate_volume).abs() <= 1e-12 * plate_volume);
        // The cylinder's seam is turned to (−1, 0), off the plate: a hole
        // side through the seam is a different degeneracy (the side's
        // plane then holds the seam edge).
        let tool = make_cylinder(topo, 1.0, 2.05).unwrap();
        let placement = Mat4::translation(0.0, 0.0, -1.0) * Mat4::rotation_z(PI);
        transform_solid(topo, tool, &placement).unwrap();
        (plate, tool)
    };
    (bodies, volume)
}

/// Finding 1 through the public boolean. The unit cylinder runs up through
/// a slot whose notch tip stands 5e-8 off it, half-way between the two
/// points where it crosses the slot.
///
/// With the crossings 8e-6 apart the pair is refused by name: they are two
/// vertices closer than any later stage keeps apart. (It used to be read as
/// a touch, and the section kept whole across the slot.) With them 8e-5
/// apart the result is exact, the tip a touch inside the slot.
#[test]
fn a_cylinder_through_a_notched_slot_is_exact_or_refused() {
    for op in [BooleanOp::Cut, BooleanOp::Fuse] {
        for stretch in [1.0, 10.0] {
            let what = format!("notched slot {op:?} stretch {stretch}");
            let hole = notched_slot(stretch);
            let (bodies, volume) = unit_cylinder_through(&hole, op);
            let top = 8e-6 * stretch;
            // In the slot beside the cylinder: air. In the plate beside
            // the slot: material.
            let probes = [
                ((1.0005, 0.5 * top, 0.025), false),
                ((1.0005, -1e-3, 0.025), true),
            ];
            let outcome = hold_to_the_bar(
                &bodies,
                op,
                (volume, 1e-9),
                (1.0, &[1e-3, 2e-4]),
                &probes,
                &what,
            );
            match outcome {
                Outcome::Exact => assert!(stretch > 1.0, "{what}: accepted"),
                Outcome::Refused(why) => {
                    assert!(stretch <= 1.0, "{what}: refused: {why}");
                    assert!(
                        why.contains("the distance at which two crossings are one"),
                        "{what}: {why}"
                    );
                }
            }
        }
    }
}

/// Finding 2 through the public boolean: the quadrilateral whose side runs
/// 5e-8 under the top of the unit cylinder and ends 5e-9 inside it. The
/// section crosses the hole twice, the first time at a shallow angle on
/// that side; one of the two used to be dropped, leaving a closed hole
/// crossed once. Exact, cut and fused.
#[test]
fn a_cylinder_grazing_a_hole_side_is_exact_or_refused() {
    let hole = [
        (-0.1, 0.999_999_95),
        (-0.0003, 0.999_999_95),
        (0.0997, 0.899_999_95),
        (-0.1, 1.1),
    ];
    for op in [BooleanOp::Cut, BooleanOp::Fuse] {
        let what = format!("grazed side {op:?}");
        let (bodies, volume) = unit_cylinder_through(&hole, op);
        // In the hole clear of the cylinder, and in the plate beside both.
        let probes = [((-0.05, 1.02, 0.025), false), ((0.3, 1.2, 0.025), true)];
        let outcome = hold_to_the_bar(
            &bodies,
            op,
            (volume, 1e-9),
            (1.0, &[1e-3, 2e-4]),
            &probes,
            &what,
        );
        assert_eq!(outcome, Outcome::Exact, "{what}");
    }
}

/// Finding 3 through the public boolean: a needle of radius `b` laid
/// nearly flat pokes through one side of a square hole 0.004 wide, crossing
/// it at y = ±`y`. At (5e-6, 1.5e-6) the two crossings are 3e-6 apart,
/// closer than the face splitter keeps two vertices apart on that side, and
/// the pair is refused by name. Fifty tolerances wider it is exact or
/// refused, never accepted wrong.
#[test]
fn a_needle_through_a_hole_side_is_exact_or_refused() {
    const SLAB: f64 = 1e-4;
    let a = 0.005_f64;
    let hole = [
        (-0.002, -0.002),
        (0.002, -0.002),
        (0.002, 0.002),
        (-0.002, 0.002),
    ];
    for (b, y, named) in [(5e-6_f64, 1.5e-6_f64, true), (5e-5, 1.8e-5, false)] {
        // The top section: semi-axes (a, b) about (cx, 0), crossing the
        // side x = 0.002 at ±y.
        let cx = 0.002 - a * (1.0 - (y / b).powi(2)).sqrt();
        let rect = ((cx - a - 1e-3, -0.004), (0.006, 0.004));
        let cos = b / a;
        let tan = (1.0 - cos * cos).sqrt() / cos;
        let below = (SLAB + 4.0 * b) / cos;
        let length = (SLAB + 8.0 * b) / cos;
        for op in [BooleanOp::Cut, BooleanOp::Fuse] {
            let what = format!("needle through a side {op:?} b = {b:e}");
            let bodies = |topo: &mut Topology| {
                let (plate, _) = holed_plate(topo, rect, &hole, (0.0, SLAB));
                let needle = make_cylinder(topo, b, length).unwrap();
                let placement = Mat4::translation(cx, 0.0, SLAB)
                    * Mat4::rotation_y(-cos.acos())
                    * Mat4::translation(0.0, 0.0, -below);
                transform_solid(topo, needle, &placement).unwrap();
                (plate, needle)
            };
            // Each horizontal section of the needle is the ellipse of
            // semi-axes (a, b), sliding by tan θ per unit height; what of
            // it lies on the plate is the unit disc in its chart inside
            // the plate's rectangle less the hole.
            let section = |z: f64| {
                let c = cx + (SLAB - z) * tan;
                let chart = |&(x, y): &(f64, f64)| ((x - c) / a, y / b);
                let (lo, hi) = (chart(&rect.0), chart(&rect.1));
                let mapped: Vec<(f64, f64)> = hole.iter().map(chart).collect();
                a * b
                    * (disc_in_rect(1.0, lo.0, hi.0, lo.1, hi.1)
                        - disc_in_polygon(1.0, (0.0, 0.0), &mapped))
            };
            let breaks: Vec<f64> = (0..=64).map(|k| SLAB * f64::from(k) / 64.0).collect();
            let common = integrate(&section, &breaks, 1e-15 * PI * a * b * SLAB);
            let plate_volume = ((rect.1.0 - rect.0.0) * 0.008 - 1.6e-5) * SLAB;
            let volume = expected(op, plate_volume, PI * b * b * length, common);
            let outcome = hold_to_the_bar(
                &bodies,
                op,
                (volume, 1e-9),
                (SLAB, &[1e-6, 2e-7]),
                &[],
                &what,
            );
            match outcome {
                Outcome::Exact => assert!(!named, "{what}: accepted"),
                Outcome::Refused(why) => {
                    if named {
                        assert!(
                            why.contains("cannot be told from a tangency"),
                            "{what}: {why}"
                        );
                    }
                }
            }
        }
    }
}

/// Finding 4 through the public boolean: a cylinder of radius 5e6, fifty
/// million units up, through a plate with a slot 1e-3 wide at (3e6, 4e6).
/// Its section crosses the slot at two points 1.25e-3 apart, which are
/// 2.5e-10 rad apart on the circle; the trim compared parameters at
/// 1e-9 rad, dropped one, and kept a span across the slot. Exact, cut and
/// fused: the slot stays air and the plate beside it material (the slot is
/// far below the volume's resolution, so the probes are what see it).
#[test]
fn a_large_cylinder_across_a_narrow_slot_is_exact_or_refused() {
    let (r, z0, thickness) = (5e6_f64, 49e6_f64, 1e6_f64);
    let slot = [
        (3e6 - 0.0005, 4e6 - 10.0),
        (3e6 + 0.0005, 4e6 - 10.0),
        (3e6 + 0.0005, 4e6 + 10.0),
        (3e6 - 0.0005, 4e6 + 10.0),
    ];
    let rect = ((-1e7, -1e7), (1e7, 1e7));
    for op in [BooleanOp::Cut, BooleanOp::Fuse] {
        let what = format!("large cylinder {op:?}");
        let bodies = |topo: &mut Topology| {
            let (plate, _) = holed_plate(topo, rect, &slot, (z0, thickness));
            let tool = make_cylinder(topo, r, 4e6).unwrap();
            transform_solid(topo, tool, &Mat4::translation(0.0, 0.0, 48e6)).unwrap();
            (plate, tool)
        };
        let plate_volume = (4e14 - polygon_area(&slot).abs()) * thickness;
        let common = thickness * (PI * r * r - disc_in_polygon(r, (0.0, 0.0), &slot));
        let volume = expected(op, plate_volume, PI * r * r * 4e6, common);
        // Outside the cylinder, in the slot and beside it.
        let probes = [
            ((3e6, 4e6 + 5.0, 49.5e6), false),
            ((3e6 + 1.0, 4e6 + 5.0, 49.5e6), true),
        ];
        // `solid_volume` is not exact on this body: the cylinder's wall is
        // one face with a gap 2.5e-10 rad wide where the slot opens, which
        // it integrates by sampled quadrature (2.2e-5 off at deflection
        // 1e4, 2.2e-7 at 100). The mesh's volume, the validator, the
        // watertight mesh and the probes carry the exactness here.
        let outcome = hold_to_the_bar(
            &bodies,
            op,
            (volume, 1e-4),
            (1e6, &[1e4, 2e3]),
            &probes,
            &what,
        );
        assert_eq!(outcome, Outcome::Exact, "{what}");
    }
}

// ── The fourth review round's reproducers ───────────────────────────────

/// A plate over the rectangle `(x0, y0) .. (x1, y1)` from z = 0 up
/// `thickness`, with a through hole whose plan is the arc of the circle of
/// radius `radius` about `(offset, 0)` over ±`half` rad and then straight
/// sides through `tail`, back to the arc's start. The plan's area is its
/// polygon's plus the circular segment between the arc and its chord.
fn plate_with_an_arc_hole(
    topo: &mut Topology,
    ((x0, y0), (x1, y1)): ((f64, f64), (f64, f64)),
    (offset, radius, half): (f64, f64, f64),
    tail: &[(f64, f64)],
    thickness: f64,
) -> (SolidId, f64) {
    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;
    use remus_topology::builder::make_polygon_wire;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let normal = Vec3::new(0.0, 0.0, 1.0);
    let outline: Vec<Point3> = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
        .iter()
        .map(|&(x, y)| Point3::new(x, y, 0.0))
        .collect();
    let outer = make_polygon_wire(topo, &outline, 1e-7).unwrap();
    let circle = Circle3D::new_with_ref(
        Point3::new(offset, 0.0, 0.0),
        normal,
        radius,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let (start, end) = (circle.evaluate(-half), circle.evaluate(half));
    let vertex = |topo: &mut Topology, p: Point3| topo.add_vertex(Vertex::new(p, 1e-7));
    let (first, last) = (vertex(topo, start), vertex(topo, end));
    let mut arc = Edge::new(first, last, EdgeCurve::Circle(circle));
    arc.set_trim(Some((-half, half)));
    // Counter-clockwise: the arc, then the sides.
    let mut edges = vec![topo.add_edge(arc)];
    let mut previous = last;
    for &(x, y) in tail {
        let next = vertex(topo, Point3::new(x, y, 0.0));
        edges.push(topo.add_edge(Edge::new(previous, next, EdgeCurve::Line)));
        previous = next;
    }
    edges.push(topo.add_edge(Edge::new(previous, first, EdgeCurve::Line)));
    // A hole runs clockwise about the face's normal: the same edges, the
    // other way round.
    let inner = Wire::new(
        edges
            .iter()
            .rev()
            .map(|&edge| OrientedEdge::new(edge, false))
            .collect(),
        true,
    )
    .unwrap();
    let inner = topo.add_wire(inner);
    let face = topo.add_face(Face::new(
        outer,
        vec![inner],
        FaceSurface::Plane { normal, d: 0.0 },
    ));
    let plate = remus_operations::extrude::extrude(topo, face, normal, thickness).unwrap();
    let mut corners = vec![(start.x(), start.y()), (end.x(), end.y())];
    corners.extend_from_slice(tail);
    let segment = 0.5 * radius * radius * (2.0 * half - (2.0 * half).sin());
    let plan = polygon_area(&corners).abs() + segment;
    let volume = ((x1 - x0) * (y1 - y0) - plan) * thickness;
    let report = validate_solid(topo, plate).unwrap();
    assert!(report.is_valid(), "arc-holed plate: {:?}", report.issues);
    let built = solid_volume(topo, plate, 1e-4).unwrap();
    assert!(
        (built - volume).abs() <= 1e-9 * volume,
        "arc-holed plate: volume {built} vs {volume}"
    );
    (plate, volume)
}

/// The fourth round's first finding through the public boolean: the unit
/// cylinder through a plate whose hole has, for one side, an arc of ±1e-4
/// rad of the cylinder's own circle (or of that circle moved by 1e-9), and
/// then runs on behind it: (1.001, 0.0003), (0.999, 0.00035).
///
/// The section of the plate's faces with the cylinder runs along the arc
/// and on into the hole, 9.8e-5 deep. The arc's zone used to reach 4.6e-4
/// rad either side of it, the two crossings fell in it and were read as a
/// touch, and the span across the hole was emitted. The crossing along the
/// arc cannot be placed, so the boolean is refused by name; a result, if
/// one were accepted, is held to the closed-form volume, a clean
/// validation, a watertight mesh and air in the hole.
#[test]
fn a_cylinder_along_a_short_arc_of_a_hole_is_exact_or_refused() {
    let half = 1e-4_f64;
    let tail = [(1.001, 0.0003), (0.999, 0.00035)];
    let rect = ((-0.5, -2.0), (2.0, 2.0));
    let thickness = 0.05;
    for offset in [0.0, 1e-9] {
        for op in [BooleanOp::Cut, BooleanOp::Fuse] {
            let what = format!("short arc, offset {offset}, {op:?}");
            let mut plate_volume = 0.0;
            let bodies = |topo: &mut Topology| {
                let (plate, _) =
                    plate_with_an_arc_hole(topo, rect, (offset, 1.0, half), &tail, thickness);
                let tool = make_cylinder(topo, 1.0, 2.05).unwrap();
                let placement = Mat4::translation(0.0, 0.0, -1.0) * Mat4::rotation_z(PI);
                transform_solid(topo, tool, &placement).unwrap();
                (plate, tool)
            };
            {
                let mut topo = Topology::new();
                plate_volume +=
                    plate_with_an_arc_hole(&mut topo, rect, (offset, 1.0, half), &tail, thickness)
                        .1;
            }
            // The hole's plan inside the unit disc: its polygon's part
            // there, and the sliver between the arc and its chord (inside
            // the disc to within the 1e-9 the arc's circle is moved by).
            let corners = [
                (offset + half.cos(), -half.sin()),
                (offset + half.cos(), half.sin()),
                tail[0],
                tail[1],
            ];
            let segment = 0.5 * (2.0 * half - (2.0 * half).sin());
            let in_hole = disc_in_polygon(1.0, (0.0, 0.0), &corners) + segment;
            let common = thickness * (disc_in_rect(1.0, -0.5, 2.0, -2.0, 2.0) - in_hole);
            let volume = expected(op, plate_volume, PI * 2.05, common);
            // In the hole beside the cylinder: air. In the plate: material.
            let probes = [((1.0004, 0.00025, 0.025), false), ((0.3, 1.2, 0.025), true)];
            let outcome = hold_to_the_bar(
                &bodies,
                op,
                (volume, 1e-9),
                (1.0, &[1e-3, 2e-4]),
                &probes,
                &what,
            );
            match outcome {
                Outcome::Exact => {}
                // By name, in phase FF: the crossing along the arc has the
                // arc's two ends within the tolerance of it and no root.
                Outcome::Refused(why) => assert!(
                    why.contains("2 of its vertices")
                        && why.contains("cannot be told from a tangency"),
                    "{what}: {why}"
                ),
            }
        }
    }
}

/// The fourth round's second finding through the public boolean: a
/// cylinder of radius 0.001 laid nearly flat, whose section with the
/// plate's top face is the ellipse `(cos t, 0.001 sin t)`, through a plate
/// with a triangular hole whose corner stands 4e-8 off that ellipse at
/// `t = 0.8`, pointing along it.
///
/// The crossing through the corner used to be re-projected from the corner
/// onto the section, 2e-5 past the true crossing and 3.5e-6 into the hole.
/// It keeps its own parameter now; but the corner is then a vertex whose
/// chart angle a later stage would read 2e-5 off, and the section may not
/// end on it: refused by name. A result, if one were accepted, is held to
/// the slicing integral of the cylinder's elliptical sections less the
/// triangle, over the plate's thickness.
#[test]
fn a_tilted_cylinder_through_a_hole_corner_is_exact_or_refused() {
    let (a, b) = (1.0_f64, 0.001_f64);
    let thickness = 5e-5;
    let tan = ((a / b) * (a / b) - 1.0).sqrt();
    let t0 = 0.8_f64;
    let on = (a * t0.cos(), b * t0.sin());
    let normal = {
        let (nx, ny) = (t0.cos() / a, t0.sin() / b);
        let length = nx.hypot(ny);
        (nx / length, ny / length)
    };
    let tangent = (-normal.1, normal.0);
    let reach = |along: f64, out: f64| {
        (
            on.0 + along * tangent.0 + out * normal.0,
            on.1 + along * tangent.1 + out * normal.1,
        )
    };
    let hole = [reach(0.0, 4e-8), reach(7e-4, 4e-4), reach(7e-4, -4e-4)];
    let rect = ((-1.3, -0.5), (1.4, 0.5));
    // Each horizontal section of the cylinder is the ellipse, slid along x
    // by `tan` per unit of depth below the top face: its area, less the
    // triangle's part of it (the unit disc against the triangle in the
    // chart that maps the ellipse to it, times a·b).
    let over_hole = |z: f64| {
        let centre = (thickness - z) * tan;
        let mapped: Vec<(f64, f64)> = hole
            .iter()
            .map(|&(x, y)| ((x - centre) / a, y / b))
            .collect();
        a * b * disc_in_polygon(1.0, (0.0, 0.0), &mapped)
    };
    let mut breaks = vec![0.0, thickness];
    for &(x, y) in &hole {
        let half = a * (1.0 - (y / b) * (y / b)).max(0.0).sqrt();
        for centre in [x - half, x + half] {
            let z = thickness - centre / tan;
            if z > 0.0 && z < thickness {
                breaks.push(z);
            }
        }
    }
    breaks.sort_by(f64::total_cmp);
    let common = PI * a * b * thickness - integrate(&over_hole, &breaks, 1e-18);
    for op in [BooleanOp::Cut, BooleanOp::Fuse] {
        let what = format!("tilted cylinder through a hole corner, {op:?}");
        let mut plate_volume = 0.0;
        {
            let mut topo = Topology::new();
            plate_volume += holed_plate(&mut topo, rect, &hole, (0.0, thickness)).1;
        }
        // The cylinder: radius `b`, its axis through the origin of the top
        // face, tilted so that the face cuts it in the ellipse; long enough
        // for its caps to clear the plate.
        let theta = (b / a).acos();
        let (below, length) = (2.0 * a, 4.0 * a);
        let bodies = |topo: &mut Topology| {
            let (plate, _) = holed_plate(topo, rect, &hole, (0.0, thickness));
            let tool = make_cylinder(topo, b, length).unwrap();
            let placement = Mat4::translation(0.0, 0.0, thickness)
                * Mat4::rotation_y(-theta)
                * Mat4::translation(0.0, 0.0, -below)
                * Mat4::rotation_z(PI / 2.0);
            transform_solid(topo, tool, &placement).unwrap();
            (plate, tool)
        };
        let volume = expected(op, plate_volume, PI * b * b * length, common);
        let probes = [((0.0, 0.3, 0.5 * thickness), true)];
        let outcome = hold_to_the_bar(
            &bodies,
            op,
            (volume, 1e-9),
            (1e-3, &[1e-5, 2e-6]),
            &probes,
            &what,
        );
        match outcome {
            Outcome::Exact => {}
            // By name, in phase FF: the corner the crossing is placed at
            // re-projects 2e-5 along the section, and the face splitter
            // reads a section end's parameter off its vertex.
            Outcome::Refused(why) => assert!(
                why.contains("re-projects") && why.contains("run past the crossing"),
                "{what}: {why}"
            ),
        }
    }
}

/// A cylinder whose top rim is an exact rational circle with crowded knots
/// (three of its quarter turns in three thousandths of its parameter
/// range), cut by a box at its foot.
///
/// The wall is bounded: a rim below, a rim above. Assembly's guard against
/// a cylinder face with no end counted the spline rim from thirty-two
/// uniform samples, which miss three of its quadrants, found one rim, and
/// refused the wall by name. Whatever else becomes of this boolean (exact,
/// against the closed form, or a typed refusal: a spline rim is not on the
/// exact path, and the face splitter refuses this one's carried range, as
/// it does without the guard), it is not that.
#[test]
fn a_cylinder_with_a_crowded_spline_rim_is_not_refused_for_having_no_end() {
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_topology::edge::EdgeCurve;
    use remus_topology::explorer::solid_edges;

    let (r, h) = (2.0_f64, 3.0_f64);
    let bodies = |topo: &mut Topology| {
        let cylinder = make_cylinder(topo, r, h).unwrap();
        for id in solid_edges(topo, cylinder).unwrap() {
            let edge = topo.edge(id).unwrap();
            let EdgeCurve::Circle(circle) = edge.curve() else {
                continue;
            };
            if circle.center().z() < h - 0.1 {
                continue;
            }
            let ring =
                remus_geometry::convert::curve_to_nurbs::circle_to_nurbs(circle, 0.0, 2.0 * PI)
                    .unwrap();
            let crowded = NurbsCurve::new(
                2,
                vec![
                    0.0, 0.0, 0.0, 0.001, 0.001, 0.002, 0.002, 0.003, 0.003, 1.0, 1.0, 1.0,
                ],
                ring.control_points().to_vec(),
                ring.weights().to_vec(),
            )
            .unwrap();
            // The circle still, at every parameter.
            for k in 0..=64 {
                let p = crowded.evaluate(f64::from(k) / 64.0);
                assert!((p.x().hypot(p.y()) - r).abs() < 1e-12 && (p.z() - h).abs() < 1e-12);
            }
            let edge = topo.edge_mut(id).unwrap();
            edge.set_curve(EdgeCurve::NurbsCurve(crowded));
            edge.set_trim(Some((0.0, 1.0)));
        }
        // Every wall of the body is bounded, by the guard's own count.
        for face in solid_faces(topo, cylinder).unwrap() {
            assert_ne!(
                remus_algo::cylinder_face_is_bounded(topo, face).unwrap(),
                Some(false)
            );
        }
        let tool = make_box(topo, 1.0, 1.0, 1.0).unwrap();
        transform_solid(topo, tool, &Mat4::translation(1.0, -0.5, -0.5)).unwrap();
        (cylinder, tool)
    };
    // The box's part of the cylinder: x in 1..2, |y| ≤ 0.5, z in 0..0.5.
    let common = 0.5 * disc_in_rect(r, 1.0, 2.0, -0.5, 0.5);
    let volume = expected(BooleanOp::Cut, PI * r * r * h, 1.0, common);
    let outcome = hold_to_the_bar(
        &bodies,
        BooleanOp::Cut,
        (volume, 1e-9),
        (1.0, &[0.01, 0.002]),
        &[((1.5, 0.0, 0.25), false), ((0.0, 0.0, 1.5), true)],
        "crowded spline rim",
    );
    match outcome {
        Outcome::Exact => {}
        Outcome::Refused(why) => assert!(
            !why.contains("not bounded along the axis"),
            "refused for a rim the guard miscounted: {why}"
        ),
    }
}
