//! Regression: blend radius edits and face moves through a blend group whose
//! seam rounds end in caps, and face moves whose rigid translation stops at
//! a face the move does not carry.
//!
//! The edit-qualify generator's block-and-corner-boss family refused these
//! as `resize-blend-failed` with no detail:
//!
//! - **Band radius edits on boss seam rounds.** The per-band path refuses a
//!   round that ends in caps ("plane/cylinder support contacts are not full
//!   closed loops"), and the blend-group route declined because the group
//!   did not remove to sharp: the fillet engine leaves each round's end as
//!   a cap of its own, coplanar with the block face it continues, and the
//!   removal reads it as a retained face the sharp vertex does not lie on.
//!   The boss resize already retried on a copy with those caps merged
//!   (esaueng/remus#2132); the band route now does the same. Where a second
//!   seam round's cap continues the same block face, that cap is told apart
//!   from the face the caps continue and left as it stands.
//!   A boss wall strip left outside the block between two seam rounds is
//!   tangent to both along a ruling, as a band is to its supports, and was
//!   read as a third band with no support of its own; it is now their
//!   support (the rounds' carriers never meet, so it rounded no edge).
//! - **Face moves through boss seam rounds.** The same caps stopped the
//!   move through the group; the move route now retries the same way.
//! - **Face moves beside a round that the boss does not touch.** A block
//!   face carrying a top-edge round and a boss wall: the round's rigid
//!   translation stops where the moving face's boundary meets the boss wall
//!   ("boundary edge reaches non-invariant unmoved face"), and the group
//!   route, which removes the round, moves the sharp face and rounds it
//!   again, was tried only when the round's own chain met such a face.
//!
//! Each edit is checked against its twin, the part built from scratch at
//! the edited parameters and rounded the same way: strict validation,
//! closed manifold meshes, the same face census, volumes within `1e-9`, and
//! every B-rep vertex of each body on a face of the other. Refusals leave
//! the source solid byte for byte as it was (its serialized document; the
//! rest of the arena is not checked).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;

use remus_io::arena_io::serialize_solid;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::RefusalKind;
use remus_operations::blend_cluster::{
    PreparedGroupEdit, recognize_blend_cluster, resize_band_through_group,
};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::journal_ops::{
    commit_prepared_group_edit_journaled, move_faces_journaled, resize_blend_journaled,
    resize_cylindrical_face_journaled,
};
use remus_operations::measure::solid_volume;
use remus_operations::prepared_move::PreparedFaceMove;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::{move_faces, resize_cylindrical_face};
use remus_operations::query::filter_filletable_edges;
use remus_operations::resize_blend::{resize_blend, resize_blend_failure_code};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::EntityKind;
use remus_topology::naming::{PersistentRef, Resolution, resolve};
use remus_topology::solid::SolidId;

/// A block side.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Side {
    XMin,
    XMax,
}

/// What a round is put on.
#[derive(Clone, Copy, Debug)]
enum Target {
    /// The boss's vertical seams with the block.
    Seams,
    /// The block's top edges on these sides, or all four when empty.
    TopEdges(&'static [Side]),
}

/// A generator part: a block with its corner at `min` standing on `z = 0`,
/// and a boss on the same plane, with `rounds` applied in order.
#[derive(Clone, Copy, Debug)]
struct Part {
    min: [f64; 2],
    size: [f64; 3],
    centre: [f64; 2],
    radius: f64,
    height: f64,
    rounds: &'static [(Target, f64)],
}

impl Part {
    /// The part with its block's `side` moved by `distance` along its
    /// outward normal.
    fn moved(self, side: Side, distance: f64) -> Self {
        let mut part = self;
        match side {
            Side::XMin => {
                part.min[0] -= distance;
                part.size[0] += distance;
            }
            Side::XMax => part.size[0] += distance,
        }
        part
    }

    /// The part with every round at `from` built at `to` instead.
    fn rerounded(self, from: f64, to: f64) -> Self {
        let rounds: Vec<(Target, f64)> = self
            .rounds
            .iter()
            .map(|&(target, r)| (target, if near(r, from) { to } else { r }))
            .collect();
        Self {
            rounds: Box::leak(rounds.into_boxed_slice()),
            ..self
        }
    }
}

/// Seed 21, shrunk: an r11 boss rising past a 40 × 32 × 26 block's corner,
/// its two seams rounded R2. Each round ends in a cap on the block's top
/// and one on its bottom, and both rounds' caps continue the same faces.
const TALL_CORNER: Part = Part {
    min: [0.0, 0.0],
    size: [40.0, 32.0, 26.0],
    centre: [38.0, 32.0],
    radius: 11.0,
    height: 47.0,
    rounds: &[(Target::Seams, 2.0)],
};

/// Seed 115: an r4 boss rising past the block's `y_max` side near its
/// `x_max` end, seams rounded R0.5.
const NARROW: Part = Part {
    min: [36.0, 2.5],
    size: [48.0, 77.5, 20.0],
    centre: [82.25, 80.0],
    radius: 4.0,
    height: 33.0,
    rounds: &[(Target::Seams, 0.5)],
};

/// Seed 353: an r13.25 boss level with the block, standing off its `x_max`
/// side and `y_min` corner, seams rounded R0.5. The `x_max` side is moved.
const LEVEL: Part = Part {
    min: [-26.5, -35.0],
    size: [61.5, 74.5, 12.5],
    centre: [35.0, -40.5],
    radius: 13.25,
    height: 12.5,
    rounds: &[(Target::Seams, 0.5)],
};

/// Seed 187: an r11 boss lower than the block on its `x_max` side, every
/// top edge rounded R1. The rounds do not reach the boss; the `x_max` side
/// is moved and its boundary slides along the boss wall.
const TOP_ROUNDS: Part = Part {
    min: [19.0, -1.5],
    size: [59.0, 41.0, 29.0],
    centre: [78.0, 43.75],
    radius: 11.0,
    height: 20.0,
    rounds: &[(Target::TopEdges(&[]), 1.0)],
};

/// Seed 998, shrunk: an r11 boss lower than the block, standing outside its
/// `x_min` side, and that side's top edge rounded R1. The side is moved.
const SIDE_ROUND: Part = Part {
    min: [0.0, 0.0],
    size: [35.0, 70.0, 18.0],
    centre: [-5.0, 60.0],
    radius: 11.0,
    height: 15.0,
    rounds: &[(Target::TopEdges(&[Side::XMin]), 1.0)],
};

/// Seed 114, shrunk: an r4.75 boss level with the block over its `x_min`
/// side, seams rounded R1. Moving that side 4.25 outward takes it past the
/// boss's far side, which the sharp move does not do.
const PAST_THE_BOSS: Part = Part {
    min: [0.0, 0.0],
    size: [42.5, 54.0, 11.5],
    centre: [1.5, 54.0],
    radius: 4.75,
    height: 11.5,
    rounds: &[(Target::Seams, 1.0)],
};

/// Seed 318 after its side move, shrunk: an r9.25 boss level with the block
/// standing through its `x_min` and `y_min` sides, all four seams rounded
/// R1.5. Outside each side the boss wall is a strip under a half turn
/// between two rounds.
const THROUGH_TWO_SIDES: Part = Part {
    min: [0.0, 0.0],
    size: [40.0, 36.0, 12.0],
    centre: [9.0, 5.25],
    radius: 9.25,
    height: 12.0,
    rounds: &[(Target::Seams, 1.5)],
};

fn sharp(topo: &mut Topology, part: Part) -> SolidId {
    let block = make_box(topo, part.size[0], part.size[1], part.size[2]).unwrap();
    transform_solid(
        topo,
        block,
        &Mat4::translation(part.min[0], part.min[1], 0.0),
    )
    .unwrap();
    let boss = make_cylinder(topo, part.radius, part.height).unwrap();
    transform_solid(
        topo,
        boss,
        &Mat4::translation(part.centre[0], part.centre[1], 0.0),
    )
    .unwrap();
    let fused = fuse_solids(topo, &[block, boss]).unwrap();
    unify_faces_checked(topo, fused).unwrap();
    fused
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-6
}

/// The edges `target` names, as the generator selects them.
fn target_edges(topo: &Topology, solid: SolidId, part: Part, target: Target) -> Vec<EdgeId> {
    let radial = |p: Point3| (p.x() - part.centre[0]).hypot(p.y() - part.centre[1]);
    let top = part.size[2];
    let (x0, x1) = (part.min[0], part.min[0] + part.size[0]);
    let (y0, y1) = (part.min[1], part.min[1] + part.size[1]);
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            if !matches!(data.curve(), EdgeCurve::Line) {
                return false;
            }
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            match target {
                Target::Seams => {
                    near(a.x(), b.x())
                        && near(a.y(), b.y())
                        && !near(a.z(), b.z())
                        && near(radial(a), part.radius)
                        && near(radial(b), part.radius)
                }
                Target::TopEdges(sides) => {
                    let on = |side: Side| match side {
                        Side::XMin => near(a.x(), x0) && near(b.x(), x0),
                        Side::XMax => near(a.x(), x1) && near(b.x(), x1),
                    };
                    near(a.z(), top)
                        && near(b.z(), top)
                        && if sides.is_empty() {
                            on(Side::XMin)
                                || on(Side::XMax)
                                || (near(a.y(), y0) && near(b.y(), y0))
                                || (near(a.y(), y1) && near(b.y(), y1))
                        } else {
                            sides.iter().any(|&side| on(side))
                        }
                }
            }
        })
        .collect()
}

/// The part with its rounds.
fn build(topo: &mut Topology, part: Part) -> SolidId {
    let mut body = sharp(topo, part);
    for &(target, radius) in part.rounds {
        let edges = target_edges(topo, body, part, target);
        let edges = filter_filletable_edges(topo, body, &edges).unwrap();
        assert!(!edges.is_empty(), "{part:?}: {target:?} names no edge");
        body = fillet_cascade(topo, body, &edges, radius).unwrap().solid;
    }
    body
}

/// The cylindrical round faces of `radius` (never the boss wall).
fn bands(topo: &Topology, solid: SolidId, part: Part, radius: f64) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(c)
                if near(c.radius(), radius) && !near(c.radius(), part.radius))
        })
        .collect()
}

/// The planar faces of the block side `side`.
fn side_faces(topo: &Topology, solid: SolidId, part: Part, side: Side) -> Vec<FaceId> {
    let (sign, level) = match side {
        Side::XMin => (-1.0, part.min[0]),
        Side::XMax => (1.0, part.min[0] + part.size[0]),
    };
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            let data = topo.face(face).unwrap();
            let FaceSurface::Plane { normal, d } = *data.surface() else {
                return false;
            };
            let flip = if data.is_reversed() { -1.0 } else { 1.0 };
            near(normal.x() * flip, sign) && near(d * flip, sign * level)
        })
        .collect()
}

fn census(topo: &Topology, solid: SolidId) -> BTreeMap<&'static str, usize> {
    let mut census = BTreeMap::new();
    for face in solid_faces(topo, solid).unwrap() {
        *census
            .entry(topo.face(face).unwrap().surface().type_tag())
            .or_default() += 1;
    }
    census
}

fn diagonal(part: Part) -> f64 {
    let x = (part.min[0] + part.size[0]).max(part.centre[0] + part.radius)
        - part.min[0].min(part.centre[0] - part.radius);
    let y = (part.min[1] + part.size[1]).max(part.centre[1] + part.radius)
        - part.min[1].min(part.centre[1] - part.radius);
    (x * x + y * y + part.size[2].max(part.height).powi(2)).sqrt()
}

/// Strictly valid, and its mesh closed and manifold.
fn assert_sound(topo: &Topology, solid: SolidId, label: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {report:?}");
    let mesh = tessellate_solid(topo, solid, 0.01).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{label}: open mesh");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{label}: non-manifold mesh"
    );
}

/// Every B-rep vertex of `a` lies on a face carrier of `b`, to `band`.
fn assert_vertices_on(a: (&Topology, SolidId), b: (&Topology, SolidId), band: f64, label: &str) {
    let faces = solid_faces(b.0, b.1).unwrap();
    for vertex in solid_vertices(a.0, a.1).unwrap() {
        let point = a.0.vertex(vertex).unwrap().point();
        let nearest = faces
            .iter()
            .filter_map(|&face| {
                let surface = b.0.face(face).unwrap().surface();
                if let FaceSurface::Plane { normal, d } = surface {
                    return Some(
                        (normal.dot(point - Point3::new(0.0, 0.0, 0.0)) - d).abs()
                            / normal.length(),
                    );
                }
                let (u, v) = surface.project_point(point)?;
                Some((surface.evaluate(u, v)? - point).length())
            })
            .fold(f64::INFINITY, f64::min);
        assert!(
            nearest <= band,
            "{label}: vertex {point:?} is {nearest:e} off the other body's faces"
        );
    }
}

/// `result` in `topo` against the part `twin` built from scratch.
fn assert_matches_twin(topo: &Topology, result: SolidId, twin: Part, label: &str) {
    let mut twin_topo = Topology::new();
    let twin_body = build(&mut twin_topo, twin);
    assert_sound(topo, result, label);
    assert_sound(&twin_topo, twin_body, &format!("{label} twin"));
    assert_eq!(
        census(topo, result),
        census(&twin_topo, twin_body),
        "{label}"
    );
    let (volume, expected) = (
        solid_volume(topo, result, 1e-3).unwrap(),
        solid_volume(&twin_topo, twin_body, 1e-3).unwrap(),
    );
    assert!(
        (volume - expected).abs() <= 1e-9 * expected,
        "{label}: volume {volume} against the twin's {expected}"
    );
    let band = 1e-7 * diagonal(twin) + 2e-7;
    assert_vertices_on((topo, result), (&twin_topo, twin_body), band, label);
    assert_vertices_on((&twin_topo, twin_body), (topo, result), band, label);
}

/// Resize every band of `part` at `from` to `to`, one band at a time, as
/// an editor resizes the band it is given.
fn resize_every_band(
    topo: &mut Topology,
    body: SolidId,
    part: Part,
    from: f64,
    to: f64,
) -> SolidId {
    let mut body = body;
    for _ in 0..8 {
        let Some(&band) = bands(topo, body, part, from).first() else {
            return body;
        };
        body = resize_blend(topo, body, band, from, to)
            .unwrap_or_else(|error| panic!("{part:?} r{from} -> r{to}: {error}"))
            .solid;
    }
    panic!("{part:?}: bands left at r{from}");
}

fn assert_band_resize_matches_twin(part: Part, from: f64, to: f64) {
    let label = format!("{part:?} r{from} -> r{to}");
    let mut topo = Topology::new();
    let body = build(&mut topo, part);
    assert!(
        bands(&topo, body, part, from).len() >= 2,
        "{label}: two rounds"
    );
    let result = resize_every_band(&mut topo, body, part, from, to);
    assert_matches_twin(&topo, result, part.rerounded(from, to), &label);
}

#[test]
fn seam_rounds_ending_in_shared_caps_resize_through_their_group() {
    for to in [1.0, 1.875, 3.0] {
        assert_band_resize_matches_twin(TALL_CORNER, 2.0, to);
    }
}

/// A boss wall strip between two seam rounds is their support, not a third
/// round: the group route refused every round beside one ("no band ends at
/// the corner, so its sharp vertex is unknown"), and with it the edit.
#[test]
fn seam_rounds_either_side_of_a_wall_strip_resize_through_their_group() {
    let part = THROUGH_TWO_SIDES;
    for to in [0.75, 2.0] {
        assert_band_resize_matches_twin(part, 1.5, to);
        // The twin is the same fillet engine; the closed form is not.
        let mut topo = Topology::new();
        let body = build(&mut topo, part);
        let result = resize_every_band(&mut topo, body, part, 1.5, to);
        let (volume, expected) = (
            solid_volume(&topo, result, 1e-3).unwrap(),
            through_two_sides_volume(part, to),
        );
        assert!(
            (volume - expected).abs() <= 1e-9 * expected,
            "r1.5 -> r{to}: volume {volume} against the closed form {expected}"
        );
    }
}

/// The volume of [`THROUGH_TWO_SIDES`] with its seams rounded at `round`,
/// in closed form: the block, the two segments of the boss outside its
/// `x_min` and `y_min` sides (which do not overlap: the block's corner is
/// outside the boss), and the four seam rounds' fills.
fn through_two_sides_volume(part: Part, round: f64) -> f64 {
    let radius = part.radius;
    // A side at distance `c` from the boss axis cuts the segment
    // `R² acos(c / R) − c √(R² − c²)` off the boss. Each of its two seams is
    // filled between the side, the wall and the round: with the axis at
    // `(0, c)` and the side on `y = 0`, the round's axis is at
    // `(√((R + r)² − (c + r)²), −r)`, and the fill is the quadrilateral
    // axis, seam, round's foot on the side, round's axis, less the wall's
    // sector and the round's sector inside it.
    let side = |c: f64| {
        let seam = radius.mul_add(radius, -c * c).sqrt();
        let segment = (radius * radius).mul_add((c / radius).acos(), -c * seam);
        let foot = ((radius + round).powi(2) - (c + round).powi(2)).sqrt();
        // Shoelace over (0, c), (seam, 0), (foot, 0), (foot, −round).
        let quad = 0.5 * c.mul_add(foot - seam, -foot * round).abs();
        let to_seam = (seam, -c);
        let to_round = (foot, -round - c);
        let wall_turn = (to_seam.0 * to_round.1 - to_seam.1 * to_round.0)
            .abs()
            .atan2(to_seam.0 * to_round.0 + to_seam.1 * to_round.1);
        // Between the round's radius to its foot, `(0, round)`, and its
        // radius toward the boss axis, `(−foot, c + round)`.
        let round_turn = foot.atan2(c + round);
        let fill = quad - 0.5 * radius * radius * wall_turn - 0.5 * round * round * round_turn;
        2.0f64.mul_add(fill, segment)
    };
    let [x_side, y_side] = [part.centre[0] - part.min[0], part.centre[1] - part.min[1]];
    part.size[2] * (part.size[0] * part.size[1] + side(x_side) + side(y_side))
}

#[test]
fn narrow_seam_rounds_resize_through_their_group() {
    for to in [0.25, 0.625, 1.0] {
        assert_band_resize_matches_twin(NARROW, 0.5, to);
    }
}

/// The band resize's history: the edited round's caps, merged into the
/// faces they continue, are recorded deleted; the other round and its caps
/// are carried one to one; no result face has two sources.
#[test]
fn a_band_resize_through_merged_caps_reports_every_source_face() {
    let mut topo = Topology::new();
    let body = build(&mut topo, TALL_CORNER);
    let edited = bands(&topo, body, TALL_CORNER, 2.0);
    let [first, second] = edited.as_slice() else {
        panic!("two rounds: {edited:?}");
    };
    let own = recognize_blend_cluster(&topo, body, *first).unwrap();
    let other = recognize_blend_cluster(&topo, body, *second).unwrap();
    let own_caps: Vec<usize> = own.boundary_faces.iter().map(|f| f.index()).collect();
    let other_caps: Vec<usize> = other.boundary_faces.iter().map(|f| f.index()).collect();
    assert_eq!(
        (own_caps.len(), other_caps.len()),
        (2, 2),
        "each round ends in two caps"
    );

    let result = resize_band_through_group(&mut topo, body, *first, 2.0, 1.875)
        .unwrap()
        .expect("the group route takes the round");
    let history = &result.evolution;
    let outputs: Vec<usize> = solid_faces(&topo, result.solid)
        .unwrap()
        .into_iter()
        .map(remus_topology::arena::Id::index)
        .collect();
    assert!(history.accounts_for_result(outputs.clone()), "{history:?}");
    let mut sources_of: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (&input, images) in &history.modified {
        for &image in images {
            sources_of.entry(image).or_default().push(input);
        }
    }
    for (image, inputs) in &sources_of {
        assert_eq!(inputs.len(), 1, "face {image} has sources {inputs:?}");
    }
    for cap in &own_caps {
        assert!(history.deleted.contains(cap), "own cap {cap}: {history:?}");
    }
    for face in other_caps.iter().chain([&second.index()]) {
        let images = history.modified.get(face).map(Vec::as_slice);
        let Some([image]) = images else {
            panic!("other round's face {face}: {history:?}");
        };
        assert!(outputs.contains(image));
    }
    // The other round still ends in its two caps.
    let resized = bands(&topo, result.solid, TALL_CORNER, 2.0);
    let [left] = resized.as_slice() else {
        panic!("one round left at R2: {resized:?}");
    };
    let left = recognize_blend_cluster(&topo, result.solid, *left).unwrap();
    assert_eq!(left.boundary_faces.len(), 2);
}

/// The journaled resize takes the same route and records it.
#[test]
fn the_journaled_band_resize_takes_the_merged_route() {
    let mut topo = Topology::new();
    let body = build(&mut topo, TALL_CORNER);
    let band = bands(&topo, body, TALL_CORNER, 2.0)[0];
    let mut direct = topo.clone();
    let expected = resize_blend(&mut direct, body, band, 2.0, 1.0)
        .unwrap()
        .solid;
    let journaled = resize_blend_journaled(&mut topo, body, band, 2.0, 1.0).unwrap();
    assert_sound(&topo, journaled.solid, "journaled");
    let (volume, expected) = (
        solid_volume(&topo, journaled.solid, 1e-3).unwrap(),
        solid_volume(&direct, expected, 1e-3).unwrap(),
    );
    assert!((volume - expected).abs() <= 1e-12 * expected);
}

/// A radius the round cannot take on the merged copy: the group route
/// declines, the resize keeps the per-band refusal it had without the
/// route, and the source is unchanged byte for byte.
#[test]
fn a_band_radius_that_does_not_rebuild_keeps_its_refusal_and_the_source() {
    let mut topo = Topology::new();
    let body = build(&mut topo, TALL_CORNER);
    let band = bands(&topo, body, TALL_CORNER, 2.0)[0];
    let before = serialize_solid(&topo, body).unwrap();
    assert!(matches!(
        resize_band_through_group(&mut topo, body, band, 2.0, 40.0),
        Ok(None)
    ));
    assert_eq!(serialize_solid(&topo, body).unwrap(), before);
    let error = resize_blend(&mut topo, body, band, 2.0, 40.0).unwrap_err();
    assert_eq!(
        resize_blend_failure_code(&error),
        "resize-blend-failed",
        "{error}"
    );
    assert!(
        error.to_string().contains("not full closed loops"),
        "unexpected refusal: {error}"
    );
    assert_eq!(serialize_solid(&topo, body).unwrap(), before);
}

fn assert_move_matches_twin(part: Part, side: Side, distance: f64) {
    let label = format!("{part:?} {side:?} by {distance}");
    let mut topo = Topology::new();
    let body = build(&mut topo, part);
    let faces = side_faces(&topo, body, part, side);
    assert!(!faces.is_empty(), "{label}: no side face");
    let result = move_faces(&mut topo, body, &faces, distance)
        .unwrap_or_else(|error| panic!("{label}: {error}"));
    assert_matches_twin(&topo, result, part.moved(side, distance), &label);
}

#[test]
fn a_block_side_moves_through_seam_rounds_ending_in_caps() {
    for distance in [-6.25, -1.25, 1.25, 6.25] {
        assert_move_matches_twin(LEVEL, Side::XMax, distance);
    }
}

#[test]
fn a_block_side_beside_a_boss_moves_through_its_top_rounds() {
    for distance in [-6.0, -1.25, 1.25, 6.0] {
        assert_move_matches_twin(TOP_ROUNDS, Side::XMax, distance);
    }
}

#[test]
fn a_rounded_block_side_carrying_a_lower_boss_moves() {
    for distance in [-3.5, -0.25] {
        assert_move_matches_twin(SIDE_ROUND, Side::XMin, distance);
    }
}

/// Moving the same side out by 0.75 slides the boss's seams off its wall,
/// which the sharp move refuses. The refusal names the group route's own
/// reason, and the source is unchanged byte for byte.
#[test]
fn a_group_route_refusal_is_named_in_the_move_refusal() {
    let mut topo = Topology::new();
    let body = build(&mut topo, SIDE_ROUND);
    let faces = side_faces(&topo, body, SIDE_ROUND, Side::XMin);
    let before = serialize_solid(&topo, body).unwrap();
    let error = move_faces(&mut topo, body, &faces, 0.75).unwrap_err();
    assert_eq!(
        resize_blend_failure_code(&error),
        "resize-blend-failed",
        "{error}"
    );
    assert!(
        error
            .to_string()
            .contains("; blend group route failed (offset: "),
        "unexpected refusal: {error}"
    );
    assert_eq!(serialize_solid(&topo, body).unwrap(), before);
}

/// The journaled and prepared moves take the same routes.
#[test]
fn journaled_and_prepared_moves_take_the_group_route() {
    for (part, side, distance) in [
        (LEVEL, Side::XMax, -1.25),
        (TOP_ROUNDS, Side::XMax, 1.25),
        (SIDE_ROUND, Side::XMin, -0.25),
    ] {
        let label = format!("{part:?} {side:?} by {distance}");
        let mut topo = Topology::new();
        let body = build(&mut topo, part);
        let faces = side_faces(&topo, body, part, side);
        let mut direct = topo.clone();
        let expected = move_faces(&mut direct, body, &faces, distance).unwrap();
        let expected = solid_volume(&direct, expected, 1e-3).unwrap();

        let mut journaled = topo.clone();
        let entry = move_faces_journaled(&mut journaled, body, &faces, distance)
            .unwrap_or_else(|error| panic!("{label} journaled: {error}"));
        assert_sound(&journaled, entry.solid, &label);
        let volume = solid_volume(&journaled, entry.solid, 1e-3).unwrap();
        assert!((volume - expected).abs() <= 1e-12 * expected, "{label}");

        let mut prepared_topo = topo.clone();
        let mut prepared = PreparedFaceMove::prepare(&prepared_topo, body, &faces).unwrap();
        let moved = prepared
            .move_faces(&mut prepared_topo, distance)
            .unwrap_or_else(|error| panic!("{label} prepared: {error}"));
        assert_sound(&prepared_topo, moved.solid, &label);
        let volume = solid_volume(&prepared_topo, moved.solid, 1e-3).unwrap();
        assert!((volume - expected).abs() <= 1e-12 * expected, "{label}");
    }
}

/// A move the sharp body cannot make (the side taken past the boss's far
/// side) still refuses through every route, and the source is unchanged
/// byte for byte.
#[test]
fn a_move_the_sharp_part_refuses_keeps_its_refusal_and_the_source() {
    let mut topo = Topology::new();
    let body = build(&mut topo, PAST_THE_BOSS);
    let faces = side_faces(&topo, body, PAST_THE_BOSS, Side::XMin);
    let before = serialize_solid(&topo, body).unwrap();
    let error = move_faces(&mut topo, body, &faces, 4.25).unwrap_err();
    assert_eq!(
        resize_blend_failure_code(&error),
        "resize-blend-failed",
        "{error}"
    );
    assert_eq!(serialize_solid(&topo, body).unwrap(), before);
}

/// Faces, edges and vertices of `solid`, its census and its volume: what a
/// prepared edit must reproduce of the unprepared one.
fn fingerprint(
    topo: &Topology,
    solid: SolidId,
) -> ((usize, usize, usize), BTreeMap<&'static str, usize>, f64) {
    (
        (
            solid_faces(topo, solid).unwrap().len(),
            solid_edges(topo, solid).unwrap().len(),
            solid_vertices(topo, solid).unwrap().len(),
        ),
        census(topo, solid),
        solid_volume(topo, solid, 1e-3).unwrap(),
    )
}

fn assert_same_body(a: (&Topology, SolidId), b: (&Topology, SolidId), label: &str) {
    let (counts_a, census_a, volume_a) = fingerprint(a.0, a.1);
    let (counts_b, census_b, volume_b) = fingerprint(b.0, b.1);
    assert_eq!(counts_a, counts_b, "{label}: F/E/V");
    assert_eq!(census_a, census_b, "{label}: census");
    assert!(
        (volume_a - volume_b).abs() <= 1e-9 * volume_b,
        "{label}: volume {volume_a} against {volume_b}"
    );
}

/// Review of #2152: a prepared band-radius edit of a seam round that ends
/// in caps takes the merged-cap route as the unprepared edit does. The
/// preview frame, the commit and the journaled commit each match
/// `resize_blend` (F/E/V, census, volume), and the commit matches the part
/// built at the new radius.
#[test]
fn a_prepared_band_resize_through_merged_caps_matches_the_unprepared_edit() {
    for to in [1.0, 3.0] {
        let label = format!("prepared r2 -> r{to}");
        let mut topo = Topology::new();
        let body = build(&mut topo, TALL_CORNER);
        let band = bands(&topo, body, TALL_CORNER, 2.0)[0];
        let mut direct = topo.clone();
        let expected = resize_blend(&mut direct, body, band, 2.0, to)
            .unwrap()
            .solid;

        let prepared = PreparedGroupEdit::prepare_band(&topo, body, band, 2.0)
            .unwrap_or_else(|error| panic!("{label}: {error}"));
        let mut frame_topo = topo.clone();
        let frame = prepared
            .preview(&mut frame_topo, to)
            .unwrap_or_else(|error| panic!("{label} preview: {error}"));
        assert_same_body((&frame_topo, frame), (&direct, expected), &label);

        let mut commit_topo = topo.clone();
        let committed = prepared
            .commit(&mut commit_topo, to)
            .unwrap_or_else(|error| panic!("{label} commit: {error}"));
        assert_same_body((&commit_topo, committed), (&direct, expected), &label);

        let journaled = commit_prepared_group_edit_journaled(&mut topo, &prepared, to)
            .unwrap_or_else(|error| panic!("{label} journaled commit: {error}"));
        assert_same_body((&topo, journaled.solid), (&direct, expected), &label);
        assert_eq!(
            journaled.map.deleted.len(),
            resize_blend(&mut direct.clone(), body, band, 2.0, to)
                .unwrap()
                .evolution
                .deleted
                .len(),
            "{label}: the absorbed caps are recorded deleted"
        );
    }
}

/// A prepared band resize the merged copy cannot rebuild commits with the
/// unprepared edit's refusal, and leaves the source solid byte for byte as
/// it was (its serialized document: the per-band attempt the edit makes
/// first still allocates arena slots, as on main). A preview frame skips the measuring guards (display-only blends),
/// so the commit after one runs them on its cached candidate first: the
/// refusal is the same either way, journaled or not.
#[test]
fn a_prepared_band_radius_that_does_not_rebuild_keeps_the_unprepared_refusal() {
    let mut topo = Topology::new();
    let body = build(&mut topo, TALL_CORNER);
    let band = bands(&topo, body, TALL_CORNER, 2.0)[0];
    let before = serialize_solid(&topo, body).unwrap();
    let expected = resize_blend(&mut topo.clone(), body, band, 2.0, 40.0)
        .unwrap_err()
        .to_string();
    let Err(expected_journaled) = resize_blend_journaled(&mut topo.clone(), body, band, 2.0, 40.0)
    else {
        panic!("the journaled resize refuses");
    };
    let expected_journaled = expected_journaled.to_string();
    for preview_first in [false, true] {
        let prepared = PreparedGroupEdit::prepare_band(&topo, body, band, 2.0).unwrap();
        if preview_first {
            let _ = prepared.preview(&mut topo.clone(), 40.0);
        }
        let commit = prepared.commit(&mut topo, 40.0).unwrap_err();
        assert_eq!(commit.to_string(), expected);
        assert_eq!(serialize_solid(&topo, body).unwrap(), before);
        let journaled =
            commit_prepared_group_edit_journaled(&mut topo, &prepared, 40.0).unwrap_err();
        assert_eq!(journaled.to_string(), expected_journaled);
        assert_eq!(serialize_solid(&topo, body).unwrap(), before);
    }
}

/// The vertical wall of the boss.
fn boss_wall(topo: &Topology, solid: SolidId, part: Part) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(c)
                if near(c.radius(), part.radius))
        })
        .unwrap()
}

/// The boss resize on the same body: a prepared cylinder edit also takes
/// the merged-cap route, so its frame and commits match
/// `resize_cylindrical_face` and its journaled variant.
#[test]
fn a_prepared_boss_resize_through_merged_caps_matches_the_unprepared_edit() {
    let mut topo = Topology::new();
    let body = build(&mut topo, TALL_CORNER);
    let wall = boss_wall(&topo, body, TALL_CORNER);
    let to = 10.0;
    let mut direct = topo.clone();
    let expected = resize_cylindrical_face(&mut direct, body, wall, to).unwrap();
    let prepared = PreparedGroupEdit::prepare_cylinder(&topo, body, wall)
        .unwrap_or_else(|error| panic!("prepare: {error}"));
    let mut frame_topo = topo.clone();
    let frame = prepared.preview(&mut frame_topo, to).unwrap();
    assert_same_body((&frame_topo, frame), (&direct, expected), "boss preview");
    let mut commit_topo = topo.clone();
    let committed = prepared.commit(&mut commit_topo, to).unwrap();
    assert_same_body(
        (&commit_topo, committed),
        (&direct, expected),
        "boss commit",
    );
    let mut journaled_direct = topo.clone();
    let journaled_expected =
        resize_cylindrical_face_journaled(&mut journaled_direct, body, wall, to).unwrap();
    let journaled = commit_prepared_group_edit_journaled(&mut topo, &prepared, to).unwrap();
    assert_same_body(
        (&topo, journaled.solid),
        (&journaled_direct, journaled_expected.solid),
        "boss journaled commit",
    );
    let ordered = |map: &remus_operations::evolution::EvolutionMap| {
        let deleted: std::collections::BTreeSet<usize> = map.deleted.iter().copied().collect();
        (
            map.modified.clone().into_iter().collect::<BTreeMap<_, _>>(),
            map.generated
                .clone()
                .into_iter()
                .collect::<BTreeMap<_, _>>(),
            deleted,
            map.unresolved.clone(),
        )
    };
    assert_eq!(
        ordered(&journaled.map),
        ordered(&journaled_expected.map),
        "boss journaled history"
    );
}

/// An entity of `kind` recorded by operation `op` that resolves to `index`.
fn reference_to(
    topo: &Topology,
    op: remus_topology::journal::OpId,
    kind: EntityKind,
    index: usize,
) -> PersistentRef {
    (0..usize::MAX)
        .map(|at| PersistentRef::operation_output(op, kind, at))
        .take_while(|reference| !matches!(resolve(topo, reference), Resolution::NoMatch { .. }))
        .find(|reference| {
            matches!(resolve(topo, reference), Resolution::Bound { entity, .. }
                if entity.index == index)
        })
        .unwrap_or_else(|| panic!("operation {op:?} records {kind:?} {index}"))
}

/// The edge of `solid` from `a` to `b` (either way round), and its vertex
/// at `a`.
fn edge_between(topo: &Topology, solid: SolidId, a: Point3, b: Point3) -> (EdgeId, usize) {
    let at = |p: Point3, q: Point3| (p - q).length() < 1e-9;
    for edge in solid_edges(topo, solid).unwrap() {
        let data = topo.edge(edge).unwrap();
        let (start, end) = (
            topo.vertex(data.start()).unwrap().point(),
            topo.vertex(data.end()).unwrap().point(),
        );
        if at(start, a) && at(end, b) {
            return (edge, data.start().index());
        }
        if at(start, b) && at(end, a) {
            return (edge, data.end().index());
        }
    }
    panic!("no edge from {a:?} to {b:?}");
}

/// Review of #2152: a journaled move through the blend group keeps the
/// persistent references to edges and vertices it leaves as they were, and
/// records every edge and vertex of its result. On `LEVEL`, moving the
/// `x_max` side through the seam rounds touches neither the block's bottom
/// `x_min` edge nor the boss's bottom rim arc on the far side from the
/// move: references to them and to their ends, recorded by an earlier
/// journaled move, still resolve to them after the plain and the prepared
/// journaled moves. The rim's arcs all lie between the boss wall and the
/// block bottom, and their ends on the same faces, so only their geometry
/// tells them apart (re-check of the review).
#[test]
fn a_journaled_group_move_keeps_references_to_untouched_edges_and_vertices() {
    let part = LEVEL;
    let x_min = part.min[0];
    let (y_min, y_max) = (part.min[1], part.min[1] + part.size[1]);
    let [cx, cy] = part.centre;
    let untouched = [
        // The block's bottom `x_min` edge, after the anchor moved it.
        (
            "block edge",
            Point3::new(x_min - 0.25, y_min, 0.0),
            Point3::new(x_min - 0.25, y_max, 0.0),
        ),
        // The quarter of the boss's bottom rim from `-y` round to `+x`.
        (
            "rim arc",
            Point3::new(cx, cy - part.radius, 0.0),
            Point3::new(cx + part.radius, cy, 0.0),
        ),
    ];
    for prepared in [false, true] {
        let label = if prepared { "prepared" } else { "plain" };
        let mut topo = Topology::new();
        let body = build(&mut topo, part);
        // Anchor: a journaled move of the `x_min` side records every edge
        // and vertex of the body.
        let x_min_faces = side_faces(&topo, body, part, Side::XMin);
        let anchor = move_faces_journaled(&mut topo, body, &x_min_faces, 0.25).unwrap();
        let references: Vec<_> = untouched
            .iter()
            .map(|&(name, a, b)| {
                let (edge, vertex) = edge_between(&topo, anchor.solid, a, b);
                (
                    name,
                    a,
                    b,
                    reference_to(&topo, anchor.op, EntityKind::Edge, edge.index()),
                    reference_to(&topo, anchor.op, EntityKind::Vertex, vertex),
                )
            })
            .collect();

        let moved_part = part.moved(Side::XMin, 0.25);
        let faces = side_faces(&topo, anchor.solid, moved_part, Side::XMax);
        let moved = if prepared {
            PreparedFaceMove::prepare(&topo, anchor.solid, &faces)
                .unwrap()
                .move_faces_journaled(&mut topo, -1.25)
                .unwrap_or_else(|error| panic!("{label}: {error}"))
        } else {
            move_faces_journaled(&mut topo, anchor.solid, &faces, -1.25)
                .unwrap_or_else(|error| panic!("{label}: {error}"))
        };
        assert_matches_twin(
            &topo,
            moved.solid,
            moved_part.moved(Side::XMax, -1.25),
            label,
        );
        for (name, a, b, edge_ref, vertex_ref) in &references {
            let (after, after_vertex) = edge_between(&topo, moved.solid, *a, *b);
            match resolve(&topo, edge_ref) {
                Resolution::Bound { entity, .. } => {
                    assert_eq!(entity.index, after.index(), "{label}: {name}");
                }
                other => panic!("{label}: the reference to the untouched {name}: {other:?}"),
            }
            match resolve(&topo, vertex_ref) {
                Resolution::Bound { entity, .. } => {
                    assert_eq!(entity.index, after_vertex, "{label}: {name} end");
                }
                other => panic!("{label}: the reference to the untouched {name} end: {other:?}"),
            }
        }
        // Every result edge and vertex is an output of the move.
        for edge in solid_edges(&topo, moved.solid).unwrap() {
            reference_to(&topo, moved.op, EntityKind::Edge, edge.index());
        }
        for vertex in solid_vertices(&topo, moved.solid).unwrap() {
            reference_to(&topo, moved.op, EntityKind::Vertex, vertex.index());
        }
    }
}

/// Review of #2152: a move through the merged-cap group that the sharp
/// move or the re-fillet refuses names the group route's refusal in the
/// move's refusal, as on the plain copy, with the kind and code unchanged
/// and the source byte for byte as it was. The side stands on the boss's
/// axis, so it cuts the wall up to 13.25 either way; 13 into the body the
/// R0.5 rounds no longer rebuild, a quarter short of that.
#[test]
fn a_merged_group_route_refusal_is_named_in_the_move_refusal() {
    let mut topo = Topology::new();
    let body = build(&mut topo, LEVEL);
    let faces = side_faces(&topo, body, LEVEL, Side::XMax);
    let before = serialize_solid(&topo, body).unwrap();
    let error = move_faces(&mut topo, body, &faces, -13.0).unwrap_err();
    assert_eq!(
        resize_blend_failure_code(&error),
        "resize-blend-failed",
        "{error}"
    );
    assert_eq!(error.refusal_kind(), RefusalKind::Unproven, "{error}");
    assert!(
        error.to_string().contains("; blend group route failed ("),
        "unexpected refusal: {error}"
    );
    assert_eq!(serialize_solid(&topo, body).unwrap(), before);
}

/// The seam rounds roll on the boss wall only while a ball of their radius
/// fits against both the side and the wall: its centre is 13.75 from the
/// axis and half a unit out, so the rounds run out 13.25 outward and 14.25
/// inward. A move that far refuses as a typed limit that names that
/// distance, in place of every route's own refusal, and leaves the source
/// byte for byte as it was. Between 13.25 and 14.25 inward the side has
/// left the wall's cylinder while the rounds still bridge the two; the
/// routes refuse there, and that is not a limit (review of #2249).
#[test]
fn a_side_moved_past_its_seam_rounds_reach_refuses_as_a_limit() {
    for (distance, limit) in [(14.0, 13.25), (-15.0, -14.25)] {
        let mut topo = Topology::new();
        let body = build(&mut topo, LEVEL);
        let faces = side_faces(&topo, body, LEVEL, Side::XMax);
        let before = serialize_solid(&topo, body).unwrap();
        let error = move_faces(&mut topo, body, &faces, distance).unwrap_err();
        assert_eq!(error.refusal_kind(), RefusalKind::Limit, "{error}");
        assert_eq!(
            resize_blend_failure_code(&error),
            "resize-blend-failed",
            "{error}"
        );
        let text = error.to_string();
        let (_, quoted) = text
            .split_once("the blend leaves the wall at a move of ")
            .unwrap_or_else(|| panic!("unexpected refusal: {text}"));
        let quoted: f64 = quoted.split(',').next().unwrap().parse().unwrap();
        assert!((quoted - limit).abs() < 1e-9, "{text}");
        assert!(
            text.ends_with(&format!(", and {distance} was asked")),
            "{text}"
        );
        assert!(!text.contains("route failed"), "{text}");
        assert_eq!(serialize_solid(&topo, body).unwrap(), before);
    }

    let mut topo = Topology::new();
    let body = build(&mut topo, LEVEL);
    let faces = side_faces(&topo, body, LEVEL, Side::XMax);
    let before = serialize_solid(&topo, body).unwrap();
    let error = move_faces(&mut topo, body, &faces, -14.0).unwrap_err();
    assert_ne!(error.refusal_kind(), RefusalKind::Limit, "{error}");
    assert_eq!(serialize_solid(&topo, body).unwrap(), before);
}
