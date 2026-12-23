//! The independent witness of a closure result (step 8 of the imported
//! feature editing plan, `docs/roadmap/imported-feature-editing.md`).
//!
//! The closure predicts every new edge and vertex; its checks prove the
//! result is a sound solid whose volume moved the right way, but not that it
//! is the solid the kept faces call for. The witness builds that solid a
//! second way, from the source and the kept faces' carriers alone, never
//! from anything the closure predicted, and accepts the closure's result
//! only when the two agree:
//!
//! 1. **Neighbours and mode.** The kept faces bordering the deleted ones
//!    are grouped by carrier and material side (a NURBS neighbour
//!    declines). Each neighbour's wound edges are read against the other
//!    groups' sides: inside all of them, the restored edges are convex and
//!    the material in the gap is the *intersection* of the groups' sides;
//!    outside all, concave, and it is their *union*; both, or a reading
//!    that cannot tell with several groups, declines.
//! 2. **Region `B`.** The deleted faces are covered by conservative boxes
//!    (planar faces by their certain boxes, analytic curved faces by the
//!    boxes of their mesh triangles grown past the mesh's chord error,
//!    NURBS faces span by span by their control hulls) together with the
//!    points where a ray from each wound edge, along its kept face into the
//!    gap, first meets another group's carrier (an estimate of the restored
//!    corner). The cover is cut into cells, each a box round the cover
//!    inside it grown by its own extent, and a cell is split in two until
//!    it is *clean*: every face of the source it may meet is a deleted face,
//!    a neighbour or another face on a neighbour's carrier and side (other
//!    faces miss it by their certain boxes, planes by the cell's corners,
//!    cylinders and spheres by the exact least and greatest distance from
//!    the cell to their axis or centre), and every edge between two
//!    neighbour groups it may meet turns the way the mode says. Clean cells
//!    whose hull is clean are merged. More than `MAX_CELLS` cells, or a cell
//!    split `MAX_DEPTH` times, declines.
//! 3. **Material `M`.** Each group's side is a primitive solid (a box for a
//!    plane, a cylinder, cone frustum, sphere or torus for a curved
//!    carrier) larger than `B` wherever it is not the carrier itself; `M ∩
//!    B` is `B` intersected with (or cut by) each of them, or for a union
//!    `B` less the region of a larger box outside every side.
//! 4. **Witness.** `W = (S ∖ B) ∪ (M ∩ B)` by exact booleans, in a scratch
//!    arena and a frame of the part's own directions. The cut must leave no
//!    piece of a deleted face. The fuse is trusted only when its volume is
//!    the sum of its pieces' and the unify of its faces keeps it, and no
//!    face of `W` lies on a cell wall (a wall left standing means `B` did
//!    not hold the closure, or `M` is not the part's material at the wall).
//! 5. **Comparison.** The closure's result `R` (copied into the same frame)
//!    and `W` are compared with [`crate::verify_after::compare_bodies`].
//!    When the fuse is not trusted, or `R` and `W` are equal as solids but
//!    split their faces differently, they are compared piece by piece
//!    instead: every cut held to its volume, `R ∖ B` as a solid against `S
//!    ∖ B` (a difference declines: the cells do not hold the closure), `M ∩
//!    B` against `S ∩ B` on every cell wall (the same area on each wall, and
//!    every edge of either there within the band of the other's), and `R ∩
//!    B` as a solid against `M ∩ B` ([`crate::verify_after::compare_shapes`]).
//!    A difference of `R` from `W`, or of `R ∩ B` from `M ∩ B`, as solids
//!    (volume, or surface points off the other's boundary) refuses with
//!    [`DeleteFacesError::WitnessDisagrees`](crate::delete_faces::DeleteFacesError::WitnessDisagrees),
//!    but only once the witness has answered for its own pieces (`S ∖ B`
//!    and `S ∩ B` make up `S` by volume, and `M ∩ B` classifies as the
//!    carriers' sides say on a grid in every cell); a piece that fails, or
//!    a reading that cannot decide, declines. Then, at the middle of every
//!    edge of `R` the delete made between two neighbour groups, a point a
//!    little inside and a little outside, each in `B` where `M` decides it,
//!    is classified in `R` by the exact classifier, and must read as `M`
//!    says, or the delete refuses.
//!
//! A witness that cannot be built (the budget, a carrier it has no side
//! for, a boolean that refuses) declines, and the closure's result stands
//! with the reason recorded in
//! [`WitnessVerdict::Declined`]. Nothing is allocated in the caller's
//! arena.

mod cells;
mod sides;
#[cfg(test)]
mod tests;

use remus_math::compact_sort::CollectBTreeSet;
use std::collections::{BTreeMap, BTreeSet};

use remus_math::aabb::Aabb3;
use remus_math::mat::Mat4;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::FaceId;
use remus_topology::journal::{EntityKey, EntityKind};
use remus_topology::solid::SolidId;

use super::carrier::Carrier;
use crate::OperationsError;
use crate::copy::copy_solid_between_with_entity_map;
use crate::error_payloads::DeleteFacesError;
use crate::verify_after::Comparison;

/// What the witness made of a closure result.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum WitnessVerdict {
    /// The independent witness agrees with the result.
    Agreed,
    /// The witness could not be built or could not decide; the result
    /// stands on the closure's own checks. The reason says why.
    Declined(String),
    /// The route has no witness (the fallback routes keep their own
    /// checks).
    NotRun,
}

impl WitnessVerdict {
    /// Stable lowercase name: `agreed`, `declined` or `not_run`.
    #[must_use]
    pub const fn as_str(&self) -> &'static str {
        match self {
            Self::Agreed => "agreed",
            Self::Declined(_) => "declined",
            Self::NotRun => "not_run",
        }
    }
}

/// Why the witness stopped.
#[derive(Debug)]
pub(super) enum Stop {
    /// It could not build or decide.
    Decline(String),
    /// The result is not the solid the kept faces call for.
    Differ(String),
}

impl From<OperationsError> for Stop {
    fn from(error: OperationsError) -> Self {
        Self::Decline(format!("the witness could not be read: {error}"))
    }
}

impl From<remus_check::CheckError> for Stop {
    fn from(error: remus_check::CheckError) -> Self {
        Self::Decline(format!("the witness could not be read: {error}"))
    }
}

impl From<remus_topology::TopologyError> for Stop {
    fn from(error: remus_topology::TopologyError) -> Self {
        Self::Decline(format!("the witness could not be read: {error}"))
    }
}

pub(super) fn decline<T>(reason: impl Into<String>) -> Result<T, Stop> {
    Err(Stop::Decline(reason.into()))
}

/// The gap's material: the intersection or the union of the neighbour
/// groups' sides.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Mode {
    /// Every restored edge convex: material where every side holds it.
    Intersection,
    /// Every restored edge concave: material where any side holds it.
    Union,
}

/// The material side of a neighbour group's carrier: negative inside the
/// material, positive outside, a length near the carrier (each implicit is
/// a signed distance there).
pub(super) fn outside(carrier: &Carrier, point: Point3) -> f64 {
    match carrier {
        Carrier::Plane(plane) => plane.offset(point),
        Carrier::Curved { surface, reversed } => {
            let value = surface.implicit(point);
            if *reversed { -value } else { value }
        }
    }
}

/// The outward gradient of [`outside`] at `point`, by central differences
/// at step `h` (it only places probes and rays; nothing is decided on it).
fn outward(carrier: &Carrier, point: Point3, h: f64) -> Option<Vec3> {
    let axis = |i: usize| {
        let mut v = [0.0; 3];
        v[i] = h;
        Vec3::new(v[0], v[1], v[2])
    };
    let g = Vec3::new(
        outside(carrier, point + axis(0)) - outside(carrier, point - axis(0)),
        outside(carrier, point + axis(1)) - outside(carrier, point - axis(1)),
        outside(carrier, point + axis(2)) - outside(carrier, point - axis(2)),
    );
    g.normalize().ok()
}

/// Whether `M` holds `point` (`Some(true)`), leaves it out (`Some(false)`),
/// or cannot tell because a side reads within `band` of its carrier.
pub(super) fn material(classes: &[Carrier], mode: Mode, point: Point3, band: f64) -> Option<bool> {
    let (mut inside, mut out, mut near) = (0usize, 0usize, 0usize);
    for carrier in classes {
        let value = outside(carrier, point);
        if value < -band {
            inside += 1;
        } else if value > band {
            out += 1;
        } else {
            near += 1;
        }
    }
    match mode {
        Mode::Intersection if out > 0 => Some(false),
        Mode::Intersection if near == 0 => Some(true),
        Mode::Union if inside > 0 => Some(true),
        Mode::Union if near == 0 => Some(false),
        _ => None,
    }
}

/// The neighbours of the deleted faces, read from one arena.
pub(super) struct Neighbours {
    /// One carrier per group (carrier and material side), in face order.
    pub(super) classes: Vec<Carrier>,
    /// Each neighbour face's group.
    pub(super) class_of: BTreeMap<FaceId, usize>,
    /// Each wound edge with the kept face it borders and whether that
    /// face's wire runs it forward.
    pub(super) wounds: Vec<(EdgeId, FaceId, bool)>,
}

/// Read the neighbours of `selected` in `solid`.
pub(super) fn neighbours(
    topo: &Topology,
    solid: SolidId,
    selected: &BTreeSet<FaceId>,
    eps: f64,
) -> Result<Neighbours, Stop> {
    let edge_faces = remus_topology::explorer::edge_to_face_map(topo, solid)?;
    let mut wound: BTreeSet<(usize, FaceId)> = BTreeSet::new();
    let mut edge_ids: BTreeMap<usize, EdgeId> = BTreeMap::new();
    for &face in selected {
        let data = topo.face(face)?;
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire)?.edges() {
                let edge = oriented.edge();
                edge_ids.insert(edge.index(), edge);
                for &other in edge_faces.get(&edge.index()).into_iter().flatten() {
                    if !selected.contains(&other) {
                        wound.insert((edge.index(), other));
                    }
                }
            }
        }
    }
    let mut classes: Vec<Carrier> = Vec::new();
    let mut class_of: BTreeMap<FaceId, usize> = BTreeMap::new();
    let mut wounds = Vec::new();
    for &(edge_index, face) in &wound {
        let edge = edge_ids[&edge_index];
        let data = topo.face(face)?;
        let mut forward = None;
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire)?.edges() {
                if oriented.edge() == edge {
                    forward = Some(oriented.is_forward());
                }
            }
        }
        let Some(forward) = forward else {
            return decline("a wound edge is missing from its kept face's wires");
        };
        wounds.push((edge, face, forward));
        if class_of.contains_key(&face) {
            continue;
        }
        let anchor = topo.vertex(topo.edge(edge)?.start())?.point();
        let Some(carrier) = Carrier::of_face(data, anchor) else {
            return decline(format!(
                "kept face {} is a NURBS face, whose side the witness cannot build",
                face.index()
            ));
        };
        let class = if let Some(class) = classes.iter().position(|c| c.same_class(&carrier, eps)) {
            class
        } else {
            classes.push(carrier);
            classes.len() - 1
        };
        class_of.insert(face, class);
    }
    if classes.is_empty() {
        return decline("the deleted faces border no kept face");
    }
    Ok(Neighbours {
        classes,
        class_of,
        wounds,
    })
}

/// `count` points of an edge in its own direction, ends included (a line's
/// evenly spaced between its vertices).
pub(super) fn edge_samples(
    topo: &Topology,
    edge: EdgeId,
    count: usize,
) -> Result<Vec<Point3>, Stop> {
    let points = crate::tessellate::sample_edge_fixed(topo, edge, count)?;
    if let [a, b] = points.as_slice()
        && count > 2
    {
        let (a, b) = (*a, *b);
        #[allow(clippy::cast_precision_loss)]
        let step = 1.0 / (count - 1) as f64;
        #[allow(clippy::cast_precision_loss)]
        return Ok((0..count)
            .map(|i| a + (b - a) * (i as f64 * step))
            .collect());
    }
    Ok(points)
}

/// Points of a wound edge read for the mode: its interior samples.
fn wound_samples(topo: &Topology, edge: EdgeId) -> Result<Vec<Point3>, Stop> {
    let points = edge_samples(topo, edge, 9)?;
    let count = points.len();
    Ok(points
        .into_iter()
        .enumerate()
        .filter(|&(i, _)| i != 0 && i + 1 != count)
        .map(|(_, p)| p)
        .collect())
}

/// Read the mode from each neighbour's wound edges against the other
/// groups' sides (see the module docs).
pub(super) fn mode(
    topo: &Topology,
    reading: &Neighbours,
    expected: super::checks::Expected,
    band: f64,
) -> Result<Mode, Stop> {
    if reading.classes.len() == 1 {
        return Ok(Mode::Intersection);
    }
    let (mut inside, mut out) = (0usize, 0usize);
    for &(edge, face, _) in &reading.wounds {
        let own = reading.class_of[&face];
        for point in wound_samples(topo, edge)? {
            for (index, carrier) in reading.classes.iter().enumerate() {
                if index == own {
                    continue;
                }
                let value = outside(carrier, point);
                if value < -band {
                    inside += 1;
                } else if value > band {
                    out += 1;
                }
            }
        }
    }
    match (inside, out, expected) {
        (i, 0, _) if i > 0 => Ok(Mode::Intersection),
        (0, o, _) if o > 0 => Ok(Mode::Union),
        (0, 0, super::checks::Expected::Grows) => Ok(Mode::Intersection),
        (0, 0, super::checks::Expected::Shrinks) => Ok(Mode::Union),
        (0, 0, super::checks::Expected::Either) => {
            decline("the wound edges do not say whether the restored edges are convex or concave")
        }
        _ => decline(format!(
            "the wound edges lie inside the other groups' material {inside} times and outside \
             {out} times: the restored edges are neither all convex nor all concave"
        )),
    }
}

/// An orthonormal right-handed frame of the part's own directions: the
/// neighbour groups' plane normals and axes, first come first.
fn frame(classes: &[Carrier]) -> [Vec3; 3] {
    let mut directions: Vec<Vec3> = Vec::new();
    for carrier in classes {
        match carrier {
            Carrier::Plane(plane) => directions.push(plane.normal),
            Carrier::Curved { surface, .. } => {
                if let Some((_, axis)) = surface.axis() {
                    directions.push(axis);
                }
            }
        }
    }
    let world = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let first = directions
        .first()
        .and_then(|d| d.normalize().ok())
        .unwrap_or(world[2]);
    let second = directions
        .iter()
        .find(|d| first.cross(**d).length() > 0.2)
        .copied()
        .unwrap_or_else(|| {
            let mut best = world[0];
            for axis in world {
                if axis.dot(first).abs() < best.dot(first).abs() {
                    best = axis;
                }
            }
            best
        });
    let second = (second - first * first.dot(second))
        .normalize()
        .unwrap_or(world[0]);
    let third = first.cross(second);
    [first, second, third]
}

/// The rigid map taking world points to the frame at `origin`.
fn to_frame(axes: [Vec3; 3], origin: Point3) -> Mat4 {
    let row = |a: Vec3| {
        let o = Vec3::new(origin.x(), origin.y(), origin.z());
        [a.x(), a.y(), a.z(), -a.dot(o)]
    };
    Mat4([
        row(axes[0]),
        row(axes[1]),
        row(axes[2]),
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// Judge a closure result: see the module docs.
///
/// # Errors
///
/// [`DeleteFacesError::WitnessDisagrees`] when the result is not the solid
/// the kept faces call for. Every other failure is a decline.
pub(super) fn judge(
    topo: &Topology,
    source: SolidId,
    selected: &BTreeSet<FaceId>,
    result: SolidId,
    history: &[(EntityKey, Option<EntityKey>)],
    expected: super::checks::Expected,
) -> Result<WitnessVerdict, OperationsError> {
    let _span = crate::performance::span("delete_faces_witness");
    match witness(topo, source, selected, result, history, expected) {
        Ok(()) => Ok(WitnessVerdict::Agreed),
        Err(Stop::Decline(reason)) => Ok(WitnessVerdict::Declined(reason)),
        Err(Stop::Differ(reason)) => Err(DeleteFacesError::WitnessDisagrees { reason }.into()),
    }
}

fn witness(
    topo: &Topology,
    source: SolidId,
    selected: &BTreeSet<FaceId>,
    result: SolidId,
    history: &[(EntityKey, Option<EntityKey>)],
    expected: super::checks::Expected,
) -> Result<(), Stop> {
    let diagonal = crate::verify_after::diagonal(topo, source).map_err(|d| Stop::Decline(d.0))?;
    let eps = Tolerance::new().linear.max(1e-9 * diagonal);

    // The frame: the part's own directions about the deleted faces' middle.
    let world = neighbours(topo, source, selected, eps)?;
    let mut middle: Option<Aabb3> = None;
    for &face in selected {
        let Some(bound) = super::checks::sure_box(topo, face)? else {
            return decline(format!("deleted face {} has no certain box", face.index()));
        };
        middle = Some(middle.map_or(bound, |m| m.union(bound)));
    }
    let Some(middle) = middle else {
        return decline("nothing is deleted");
    };
    let map = to_frame(frame(&world.classes), middle.center());

    // The scratch arena: source and result in that frame.
    let mut scratch = Topology::new();
    let copied = copy_solid_between_with_entity_map(topo, &mut scratch, source)?;
    crate::transform::transform_solid(&mut scratch, copied.solid, &map)?;
    let local_source = copied.solid;
    let local_selected: BTreeSet<FaceId> = selected
        .iter()
        .map(|face| copied.face_map.get(&face.index()).copied())
        .collect::<Option<_>>()
        .ok_or_else(|| Stop::Decline("a deleted face was not copied".into()))?;
    let copied_result = copy_solid_between_with_entity_map(topo, &mut scratch, result)?;
    crate::transform::transform_solid(&mut scratch, copied_result.solid, &map)?;
    let local_result = copied_result.solid;

    let reading = neighbours(&scratch, local_source, &local_selected, eps)?;
    let mode = mode(&scratch, &reading, expected, 16.0 * eps)?;
    let cover = cells::cover(
        &scratch,
        local_source,
        &local_selected,
        &reading,
        mode,
        diagonal,
    )?;
    let deflection = diagonal * crate::verify_after::DEFLECTION_REL;
    let built = sides::build(
        &mut scratch,
        local_source,
        &local_selected,
        &reading.classes,
        mode,
        &cover,
        deflection,
        eps,
    )?;

    match &built.witness {
        Ok(witness) => {
            match crate::verify_after::compare_bodies(&scratch, local_result, &scratch, *witness, 7)
            {
                // Equal as solids but not face for face (a witness face the
                // unify left split): the pieces do not depend on the unify.
                Comparison::Undecided(reason) => pieces(
                    &mut scratch,
                    local_source,
                    local_result,
                    &built,
                    &reading.classes,
                    mode,
                    &cover,
                    deflection,
                    eps,
                    &format!("the witness could not decide ({reason})"),
                )?,
                comparison => settle(
                    &mut scratch,
                    comparison,
                    local_source,
                    &built,
                    &reading.classes,
                    mode,
                    &cover,
                    deflection,
                )?,
            }
        }
        Err(reason) => pieces(
            &mut scratch,
            local_source,
            local_result,
            &built,
            &reading.classes,
            mode,
            &cover,
            deflection,
            eps,
            reason,
        )?,
    }

    // Probes beside every edge the delete made between two groups.
    let kept: BTreeSet<usize> = history
        .iter()
        .filter_map(|(_, image)| *image)
        .filter(|key| key.kind == EntityKind::Edge)
        .filter_map(|key| copied_result.edge_map.get(&key.index).map(|e| e.index()))
        .collect_btree_set();
    probes(
        &scratch,
        local_result,
        &reading.classes,
        mode,
        &cover,
        &kept,
        eps,
    )
}

/// Act on a comparison of the result with the witness, or of the result's
/// part in the cells with `M ∩ B`: a difference refuses once the witness's
/// own pieces pass [`audit`], an undecided reading declines.
#[allow(clippy::too_many_arguments)]
fn settle(
    scratch: &mut Topology,
    comparison: Comparison,
    source: SolidId,
    built: &sides::Built,
    classes: &[Carrier],
    mode: Mode,
    cover: &cells::Cover,
    deflection: f64,
) -> Result<(), Stop> {
    match comparison {
        Comparison::Same => Ok(()),
        Comparison::Different(reason) => {
            audit(scratch, source, built, classes, mode, cover, deflection)?;
            Err(Stop::Differ(format!(
                "the result is not the solid the kept faces call for: {reason}"
            )))
        }
        Comparison::Undecided(reason) => decline(format!("the witness could not decide: {reason}")),
    }
}

/// Compare the result with the witness piece by piece, when the fuse that
/// joins `W`'s two pieces is not trusted (named by `why`): `R ∖ B` must be
/// `S ∖ B` (else the cells do not hold the closure, and the witness
/// declines), `M ∩ B` must hold what `S ∩ B` holds on every cell wall
/// ([`sides::walls_agree`]), and `R ∩ B` is compared with `M ∩ B` as `R`
/// with `W` would be. Every cut is held to its volume.
#[allow(clippy::too_many_arguments)]
fn pieces(
    scratch: &mut Topology,
    source: SolidId,
    result: SolidId,
    built: &sides::Built,
    classes: &[Carrier],
    mode: Mode,
    cover: &cells::Cover,
    deflection: f64,
    eps: f64,
    why: &str,
) -> Result<(), Stop> {
    use crate::boolean::{BooleanOp, boolean};

    let mut cut = |op: BooleanOp, solid: SolidId| {
        boolean(scratch, op, solid, built.region).map_err(|error| {
            Stop::Decline(format!(
                "{why}, and the piecewise comparison's cut refused: {error}"
            ))
        })
    };
    let source_inside = cut(BooleanOp::Intersect, source)?;
    let result_inside = cut(BooleanOp::Intersect, result)?;
    let result_outside = cut(BooleanOp::Cut, result)?;
    for (whole, inside, outside, which) in [
        (source, source_inside, built.rest, "source"),
        (result, result_inside, result_outside, "result"),
    ] {
        let total = sides::volume(scratch, whole, deflection)?;
        let parts = sides::volume(scratch, inside, deflection)?
            + sides::volume(scratch, outside, deflection)?;
        if (parts - total).abs() > sides::VOLUME_AUDIT * total.abs() {
            return decline(format!(
                "{why}, and the cells cut the {which} into {parts}, not its {total}"
            ));
        }
    }
    sides::walls_agree(
        scratch,
        built.material,
        source_inside,
        cover,
        deflection,
        eps,
    )
    .map_err(|stop| Stop::Decline(format!("{why}, and {}", stop_reason(stop))))?;
    match crate::verify_after::compare_shapes(scratch, result_outside, scratch, built.rest, 11) {
        Comparison::Same => {}
        Comparison::Different(reason) | Comparison::Undecided(reason) => {
            return decline(format!(
                "{why}, and the result outside the cells is not the source's: {reason}"
            ));
        }
    }
    let comparison =
        crate::verify_after::compare_shapes(scratch, result_inside, scratch, built.material, 13);
    settle(
        scratch, comparison, source, built, classes, mode, cover, deflection,
    )
    .map_err(|stop| match stop {
        Stop::Decline(reason) => Stop::Decline(format!("{why}, and {reason}")),
        differ @ Stop::Differ(_) => differ,
    })
}

fn stop_reason(stop: Stop) -> String {
    match stop {
        Stop::Decline(reason) | Stop::Differ(reason) => reason,
    }
}

/// Points per cell side of the material audit's grid.
const AUDIT_GRID: usize = 5;

/// Hold the witness's pieces to what they must be before it refuses a
/// result: `S ∖ B` and `S ∩ B` make up `S` by volume, and `M ∩ B` holds
/// every point of a grid in each cell where the carriers' sides decide it
/// as they say. A piece that fails declines: a defect of the witness's
/// own booleans is never charged to the closure.
fn audit(
    scratch: &mut Topology,
    source: SolidId,
    built: &sides::Built,
    classes: &[Carrier],
    mode: Mode,
    cover: &cells::Cover,
    deflection: f64,
) -> Result<(), Stop> {
    use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid};

    let whole = sides::volume(scratch, source, deflection)?;
    let inside = crate::boolean::boolean(
        scratch,
        crate::boolean::BooleanOp::Intersect,
        source,
        built.region,
    )
    .map_err(|error| Stop::Decline(format!("the witness's audit cut refused: {error}")))?;
    let parts = sides::volume(scratch, built.rest, deflection)?
        + sides::volume(scratch, inside, deflection)?;
    if (parts - whole).abs() > sides::VOLUME_AUDIT * whole.abs() {
        return decline(format!(
            "the witness's cut of the cells reads {parts}, not the source's {whole}"
        ));
    }
    let classifier = PreparedSolid::prepare(scratch, built.material)
        .map_err(|error| Stop::Decline(format!("classifier preparation failed: {error}")))?;
    let options = ClassifyOptions::default();
    let band = 0.05 * cover.margin;
    for cell in &cover.cells {
        let size = cell.max - cell.min;
        for i in 0..AUDIT_GRID {
            for j in 0..AUDIT_GRID {
                for k in 0..AUDIT_GRID {
                    #[allow(clippy::cast_precision_loss)]
                    let at =
                        |n: usize, salt: f64| (n as f64 + 0.5 + 0.1 * salt) / AUDIT_GRID as f64;
                    let point = cell.min
                        + Vec3::new(
                            size.x() * at(i, 0.37),
                            size.y() * at(j, -0.21),
                            size.z() * at(k, 0.13),
                        );
                    let Some(holds) = material(classes, mode, point, band) else {
                        continue;
                    };
                    let read = classifier
                        .classify_point(point, &options)
                        .map_err(|error| {
                            Stop::Decline(format!("classification failed: {error}"))
                        })?;
                    let agrees = match read {
                        PointClassification::Inside => holds,
                        PointClassification::Outside => !holds,
                        PointClassification::OnBoundary => true,
                    };
                    if !agrees {
                        return decline(
                            "the witness's material does not match the carriers' sides",
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

/// Classify points beside the edges `R` gained between two groups; see the
/// module docs (step 5).
fn probes(
    scratch: &Topology,
    result: SolidId,
    classes: &[Carrier],
    mode: Mode,
    cover: &cells::Cover,
    kept_images: &BTreeSet<usize>,
    eps: f64,
) -> Result<(), Stop> {
    use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid};

    let edge_faces = remus_topology::explorer::edge_to_face_map(scratch, result)?;
    let step = 0.25 * cover.margin;
    let band = 0.05 * step;
    let classifier = PreparedSolid::prepare(scratch, result)
        .map_err(|error| Stop::Decline(format!("classifier preparation failed: {error}")))?;
    let options = ClassifyOptions::default();
    for edge in remus_topology::explorer::solid_edges(scratch, result)? {
        if kept_images.contains(&edge.index()) {
            continue;
        }
        let Some(faces) = edge_faces.get(&edge.index()) else {
            continue;
        };
        let [a, b] = faces.as_slice() else {
            continue;
        };
        let class = |face: FaceId| -> Result<Option<usize>, Stop> {
            let data = scratch.face(face)?;
            let anchor = scratch.vertex(scratch.edge(edge)?.start())?.point();
            Ok(Carrier::of_face(data, anchor)
                .and_then(|carrier| classes.iter().position(|c| c.same_class(&carrier, eps))))
        };
        let (Some(ca), Some(cb)) = (class(*a)?, class(*b)?) else {
            continue;
        };
        if ca == cb {
            continue;
        }
        // `edge_samples`, not the raw sampler: a straight edge samples to
        // its two ends there, and index 1 would probe a corner.
        let samples = edge_samples(scratch, edge, 3)?;
        let Some(&middle) = samples.get(1) else {
            continue;
        };
        let (Some(na), Some(nb)) = (
            outward(&classes[ca], middle, 1e-3 * step),
            outward(&classes[cb], middle, 1e-3 * step),
        ) else {
            continue;
        };
        let Ok(bisector) = (na + nb).normalize() else {
            continue;
        };
        for (point, wanted) in [
            (middle - bisector * step, PointClassification::Inside),
            (middle + bisector * step, PointClassification::Outside),
        ] {
            if !cover.cells.iter().any(|cell| cell.contains_point(point)) {
                continue;
            }
            let Some(holds) = material(classes, mode, point, band) else {
                continue;
            };
            let says = if holds {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            if says != wanted {
                // The sides do not hold the bisector the way the restored
                // edge turns; nothing to read here.
                continue;
            }
            let read = classifier
                .classify_point(point, &options)
                .map_err(|error| Stop::Decline(format!("classification failed: {error}")))?;
            if read != says {
                return Err(Stop::Differ(format!(
                    "beside new edge {}, a point the kept carriers hold {} reads {read:?} in the result",
                    edge.index(),
                    if holds {
                        "in the material"
                    } else {
                        "outside it"
                    }
                )));
            }
        }
    }
    Ok(())
}
