//! Whether the bore of a pipe tee can be resized as a whole, and the plan a
//! tee builder needs to do it.
//!
//! A pipe tee's bore is two cylindrical walls of holes crossing on the
//! exterior's axes ([`super::connected_wall::pipe_tee`]), each possibly stored
//! as several faces. Resizing one bore face resizes the bore of the pipe it
//! belongs to. [`qualify_bore_resize`] decides whether that resize is well
//! defined and leaves material where a tee needs it, and returns a
//! [`BorePlan`]: the faces to replace, the cap wires to rebuild, the frame,
//! the radii, where the branch's bore ends, the clearances and the volume
//! change. It builds nothing: a qualified plan is not a working resize, and
//! the builder that consumes it must still hold its result to validation, a
//! closed shell and [`BorePlan::volume_change`].
//!
//! # What qualifies
//!
//! The selected face's wall and the wall it crosses are a bore tee (material
//! outside both), inside an exterior tee on the same axes: the same centre and
//! parallel axes over the run's length, within the linear tolerance; any
//! larger offset, however small, is refused rather than guessed at. The solid
//! is exactly the two tees, the run's two end caps, the branch's top cap, the
//! exterior's feet and the bore's floors (no inner shell, no other face). Each
//! cap's outer wire is exactly the exterior's circles on it and its one hole
//! exactly the bore's: the builder replaces that hole and keeps the outer
//! wire.
//!
//! The branch ends on the plane through the run's axis. Where the branch is
//! the larger pipe that plane carries a flat face, facing opposite ways for
//! the two tees: the exterior's feet face away from the branch (material
//! above, in the branch), the bore's floor faces into it (material below, in
//! the run's wall). A face on that plane facing the other way is refused.
//!
//! # Clearance
//!
//! With the exterior's radii `R` (run) and `S` (branch) and the bore's target
//! radii `r` and `s`, the exterior is `E = run(R) ∪ branch(S, z ≥ 0)` and the
//! bore `B = run(r) ∪ branch(s, z ≥ 0)` (z along the branch from the run's
//! axis; a buried branch end lies inside the run, so either set is the same as
//! with the branch starting at `z = 0`). Away from the caps, where the bore
//! opens on purpose, the least distance from `B` to the outside of `E` is
//! `min(R − r, S − s, R − s)`:
//!
//! - a point of the run's bore is at least `R − r` from outside the run's
//!   wall, and the branch's exterior only adds material;
//! - a point of the branch's bore at `z ≥ 0` reaches outside `E` only through
//!   the branch's wall (at least `S − s` away, radially) or below the run's
//!   axis plane outside the run's wall, at least the distance in the run's
//!   section from `(|y| ≤ s, z ≥ 0)` to `(|y| ≥ R, z ≤ 0)`, `R − s`, reached
//!   at `(0, ±s, 0)` against `(0, ±R, 0)`.
//!
//! `R − s` binds only when `s > r`, where the branch's bore has a floor. Each
//! bore radius can then be below its own pipe's exterior radius while the
//! branch's bore is wider than the run's exterior (`R < s < S`, a larger
//! branch): its floor and the exterior's feet would share the run's axis plane
//! and open an outlet there. The plan is refused unless every clearance
//! exceeds the contact margin, [`CONTACT_FACTOR`] times the loosest tolerance
//! the solid's vertices and edges state (the linear tolerance at least); so is
//! a target within that margin of the other bore radius but not within the
//! linear tolerance (a near-tangent crossing; within the tolerance the target
//! takes the other radius exactly, the equal tee).
//!
//! # Where the branch's bore ends
//!
//! Where the source represents the branch bore's end (its floor, or the two
//! junctions of an equal tee), it lies on the run's axis plane, and any target
//! keeps it there. A buried end (a larger run bore) is not part of the
//! boundary: it lies anywhere the run's bore hides it, so a target must keep
//! hiding every such end (`r² − s²` does not drop), else the resize is
//! ambiguous and refused.
//!
//! # Integration
//!
//! Like `tee_resize` this is compiled for its tests only. A caller in
//! `resize_cylindrical_face` would try it for a hole face whose `pipe_tee` is
//! `Some`, before the full-turn routes, and fall through to them on a refusal,
//! so their answers stay. The shared tee builder takes the plan: it removes
//! [`BorePlan::removed`], builds the bore tee of [`BorePlan::target`] on the
//! plan's frame with the foot [`BorePlan::foot`], replaces each cap's
//! [`CapWires::bore`] hole with its new circles and keeps everything else.
//! The exterior route's own containment check (`tee_resize::bore_is_inside`,
//! every bore radius below the smaller new exterior radius) is stricter than
//! [`clearance`] and already excludes the shared-plane outlet; it could take
//! [`clearance`] with the new exterior radii instead of duplicating it, and
//! `tee_resize::tee_faces` and [`read_caps`] read the same caps and could
//! become one when both routes are wired in.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::wire::{OrientedEdge, WireId};

use super::Concavity;
use super::connected_wall::{BranchFoot, PipeTee, RadiusOrder, TeePipe, WallContact, pipe_tee};

/// How many times the loosest stated tolerance a clearance, a bore radius or
/// the gap between unequal bore radii must exceed.
pub(super) const CONTACT_FACTOR: f64 = 64.0;

/// Why a bore resize is not qualified.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum BoreRefusal {
    /// The target radius is not finite or not beyond the contact margin.
    InvalidRadius,
    /// The target is the selected bore's radius within the linear tolerance.
    Unchanged,
    /// The selected face is not a wall of a bore tee.
    NotABoreTee,
    /// The selected face is a wall of an exterior tee.
    Exterior,
    /// What bounds the bore's caps is not one exterior tee.
    ExteriorUnrecognized,
    /// The bore's axes are not the exterior's within the linear tolerance.
    DisplacedAxes,
    /// The solid holds a face or a shell that is neither tee's, nor a cap,
    /// foot or floor.
    ForeignGeometry,
    /// A cap is not bounded by the exterior's circles outside and the bore's
    /// as its one hole, or does not face out beyond the other pipe.
    CapWires,
    /// A face on the run's axis plane faces the wrong way, or is bounded by
    /// the other tee's edges.
    FootOrientation,
    /// A buried branch bore end the target would uncover.
    BuriedEnd,
    /// The target is within the contact margin of the other bore radius,
    /// outside the linear tolerance: a near-tangent crossing.
    NearEqual,
    /// The pipe's own wall (exterior less bore radius) is within the margin.
    Wall {
        /// The pipe whose wall is too thin.
        pipe: TeePipe,
        /// Its thickness, negative for a bore past the exterior.
        clearance: f64,
    },
    /// The branch's bore reaches the run's exterior on the run's axis plane
    /// (`R − s` within the margin): its floor would meet the exterior's feet.
    CrossPipe {
        /// `R − s`, negative for a branch bore wider than the run.
        clearance: f64,
    },
}

/// One cap of the tee: a plane square to a pipe's axis, its outer wire the
/// exterior's circles and its one hole the bore's.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct CapWires {
    /// The cap face.
    pub(super) face: FaceId,
    /// Its level along its pipe's unit axis from the centre.
    pub(super) level: f64,
    /// Its outer wire, the exterior's circles: kept.
    pub(super) outer: WireId,
    /// Its one hole, the bore's circles: replaced at the target radius.
    pub(super) bore: WireId,
}

/// Where the target bore's branch ends at the run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum TargetFoot {
    /// The run's bore is larger and hides the end.
    Buried,
    /// Equal radii: the two junctions across both axes.
    Junctions,
    /// The branch's bore is larger: a floor on the run's axis plane between
    /// the two bores, facing into the branch (along [`BorePlan::branch_axis`]).
    Floor,
}

/// Least material between the target bore and the outside of the exterior,
/// away from the caps (see the module documentation).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Clearance {
    /// The run's wall, `R − r`.
    pub(super) run_wall: f64,
    /// The branch's wall, `S − s`.
    pub(super) branch_wall: f64,
    /// The branch's bore against the run's exterior on the run's axis plane,
    /// `R − s`.
    pub(super) branch_on_run: f64,
}

impl Clearance {
    /// The least of the three.
    pub(super) fn least(&self) -> f64 {
        self.run_wall.min(self.branch_wall).min(self.branch_on_run)
    }
}

/// The clearances of a bore of radii `bore` (run, branch) inside an exterior
/// of radii `exterior` on the same axes, both branches starting at the run's
/// axis plane or buried in the run.
pub(super) fn clearance(exterior: (f64, f64), bore: (f64, f64)) -> Clearance {
    Clearance {
        run_wall: exterior.0 - bore.0,
        branch_wall: exterior.1 - bore.1,
        branch_on_run: exterior.0 - bore.1,
    }
}

/// A qualified bore resize: what the tee builder replaces and with what.
#[derive(Debug, Clone)]
pub(super) struct BorePlan {
    /// The source's bore tee.
    pub(super) bore: PipeTee,
    /// The source's exterior tee, kept.
    pub(super) exterior: PipeTee,
    /// Where the axes meet.
    pub(super) centre: Point3,
    /// The run's unit axis, from the lower run cap to the upper.
    pub(super) run_axis: Vec3,
    /// The branch's unit axis from the run into the branch, square to
    /// `run_axis`.
    pub(super) branch_axis: Vec3,
    /// `run_axis × branch_axis`: the junctions of equal radii lie along it.
    pub(super) across: Vec3,
    /// The exterior's radii (run, branch).
    pub(super) exterior_radii: (f64, f64),
    /// The bore's radii (run, branch) in the source.
    pub(super) source: (f64, f64),
    /// The bore's radii (run, branch) the resize builds; a target within the
    /// linear tolerance of the other radius is that radius bit for bit.
    pub(super) target: (f64, f64),
    /// How the target radii compare.
    pub(super) order: RadiusOrder,
    /// Where the target branch bore ends.
    pub(super) foot: TargetFoot,
    /// The run's end caps, the lower first.
    pub(super) run_caps: [CapWires; 2],
    /// The branch's top cap.
    pub(super) top: CapWires,
    /// The exterior's feet on the run's axis plane, facing away from the
    /// branch: kept.
    pub(super) exterior_feet: Vec<FaceId>,
    /// The source bore's floors on the run's axis plane, facing into the
    /// branch: replaced.
    pub(super) floors: Vec<FaceId>,
    /// Every face the builder replaces: the bore's walls and floors, in
    /// ascending handle order.
    pub(super) removed: Vec<FaceId>,
    /// The target's clearances.
    pub(super) clearance: Clearance,
    /// The contact margin every clearance exceeds.
    pub(super) margin: f64,
    /// The solid's volume change, closed form: positive when the bore
    /// shrinks.
    pub(super) volume_change: f64,
}

/// A qualification: the plan, or why there is none; an error only when the
/// topology cannot be read.
pub(super) type Qualified<T> = Result<Result<T, BoreRefusal>, crate::OperationsError>;

/// Unwrap a qualification step's plan, or return its refusal.
macro_rules! qualified {
    ($step:expr) => {
        match $step? {
            Ok(value) => value,
            Err(refusal) => return Ok(Err(refusal)),
        }
    };
}

/// Return `refusal` unless `condition` holds.
macro_rules! require {
    ($condition:expr, $refusal:expr) => {
        let holds: bool = $condition;
        if !holds {
            return Ok(Err($refusal));
        }
    };
}

/// Qualify resizing the bore of the pipe tee `face` belongs to, to
/// `new_radius` on that face's pipe (see the module documentation).
///
/// # Errors
///
/// Returns an error when the topology cannot be read.
pub(super) fn qualify_bore_resize(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
) -> Qualified<BorePlan> {
    let tol = Tolerance::new();
    require!(
        new_radius.is_finite() && new_radius > tol.linear,
        BoreRefusal::InvalidRadius
    );
    let Some(bore) = pipe_tee(topo, solid, face)? else {
        return Ok(Err(BoreRefusal::NotABoreTee));
    };
    require!(bore.concavity == Concavity::Hole, BoreRefusal::Exterior);
    let faces = solid_faces(topo, solid)?;
    let exterior = qualified!(exterior_of(topo, &faces, solid, &bore));
    let (run_axis, branch_axis) = qualified!(shared_frame(topo, &exterior, &bore, tol));
    let caps = qualified!(read_caps(
        topo,
        &exterior,
        &bore,
        (run_axis, branch_axis),
        tol
    ));
    let exterior_feet = qualified!(plane_feet(topo, &exterior, branch_axis, -1.0, tol));
    let floors = qualified!(plane_feet(topo, &bore, branch_axis, 1.0, tol));

    // The solid is the two tees, the caps, the feet and the floors.
    require!(
        topo.solid(solid)?.inner_shells().is_empty(),
        BoreRefusal::ForeignGeometry
    );
    let removed: BTreeSet<FaceId> = bore
        .run
        .faces
        .iter()
        .chain(&bore.branch.faces)
        .chain(&floors)
        .copied()
        .collect();
    let known: BTreeSet<FaceId> = exterior
        .run
        .faces
        .iter()
        .chain(&exterior.branch.faces)
        .chain(&exterior_feet)
        .copied()
        .chain([caps.run[0].face, caps.run[1].face, caps.top.face])
        .chain(removed.iter().copied())
        .collect();
    let all: BTreeSet<FaceId> = faces.iter().copied().collect();
    require!(known == all, BoreRefusal::ForeignGeometry);

    // The radii.
    let exterior_radii = (
        exterior.run.cylinder.radius(),
        exterior.branch.cylinder.radius(),
    );
    let source = (bore.run.cylinder.radius(), bore.branch.cylinder.radius());
    let (own, other) = match bore.selected {
        TeePipe::Run => (source.0, source.1),
        TeePipe::Branch => (source.1, source.0),
    };
    require!(
        (new_radius - own).abs() > tol.linear,
        BoreRefusal::Unchanged
    );
    let margin = CONTACT_FACTOR * loosest_tolerance(topo, &faces, tol)?;
    let snapped = match effective_radius(new_radius, other, tol.linear, margin) {
        Ok(radius) => radius,
        Err(reason) => return Ok(Err(reason)),
    };
    let target = match bore.selected {
        TeePipe::Run => (snapped, source.1),
        TeePipe::Branch => (source.0, snapped),
    };

    // A buried end stays hidden wherever the source's run bore could hide it.
    if bore.foot == BranchFoot::Buried {
        require!(
            target.0.mul_add(target.0, -target.1 * target.1)
                >= source.0.mul_add(source.0, -source.1 * source.1),
            BoreRefusal::BuriedEnd
        );
    }

    let walls = clearance(exterior_radii, target);
    require!(
        walls.run_wall > margin,
        BoreRefusal::Wall {
            pipe: TeePipe::Run,
            clearance: walls.run_wall,
        }
    );
    require!(
        walls.branch_wall > margin,
        BoreRefusal::Wall {
            pipe: TeePipe::Branch,
            clearance: walls.branch_wall,
        }
    );
    require!(
        walls.branch_on_run > margin,
        BoreRefusal::CrossPipe {
            clearance: walls.branch_on_run,
        }
    );
    // The caps lie beyond the other pipe's exterior, so the bore opens only
    // through its own caps.
    require!(
        caps.run[0].level < -(exterior_radii.1 + margin)
            && caps.run[1].level > exterior_radii.1 + margin
            && caps.top.level > exterior_radii.0 + margin,
        BoreRefusal::CapWires
    );

    // Equal only bit for bit: a target within the tolerance took the other
    // radius above.
    let (order, foot) = match target.0.total_cmp(&target.1) {
        std::cmp::Ordering::Equal => (RadiusOrder::Equal, TargetFoot::Junctions),
        std::cmp::Ordering::Greater => (RadiusOrder::RunLarger, TargetFoot::Buried),
        std::cmp::Ordering::Less => (RadiusOrder::BranchLarger, TargetFoot::Floor),
    };
    let span = caps.run[1].level - caps.run[0].level;
    let rise = caps.top.level;
    let volume_change = bore_volume_change(source, target, span, rise);
    let Ok(across) = run_axis.cross(branch_axis).normalize() else {
        return Ok(Err(BoreRefusal::DisplacedAxes));
    };
    Ok(Ok(BorePlan {
        centre: exterior.centre,
        run_axis,
        branch_axis,
        across,
        exterior_radii,
        source,
        target,
        order,
        foot,
        run_caps: caps.run,
        top: caps.top,
        exterior_feet,
        floors,
        removed: removed.into_iter().collect(),
        clearance: walls,
        margin,
        volume_change,
        bore,
        exterior,
    }))
}

/// The exterior tee whose run caps hold the bore's run: read from the wall
/// across the first edge of the first such cap's outer wire.
fn exterior_of(
    topo: &Topology,
    faces: &[FaceId],
    solid: SolidId,
    bore: &PipeTee,
) -> Qualified<PipeTee> {
    let Some(contact) = bore.run.caps.first() else {
        return Ok(Err(BoreRefusal::ExteriorUnrecognized));
    };
    let cap = topo.face(contact.neighbour)?;
    let Some(first) = topo
        .wire(cap.outer_wire())?
        .edges()
        .first()
        .map(OrientedEdge::edge)
    else {
        return Ok(Err(BoreRefusal::ExteriorUnrecognized));
    };
    let adjacency = AdjacencyIndex::build_from_faces(topo, faces)?;
    let &[a, b] = adjacency.faces_for_edge(first) else {
        return Ok(Err(BoreRefusal::ExteriorUnrecognized));
    };
    let wall = if a == contact.neighbour { b } else { a };
    match pipe_tee(topo, solid, wall)? {
        Some(exterior) if exterior.concavity == Concavity::Boss => Ok(Ok(exterior)),
        _ => Ok(Err(BoreRefusal::ExteriorUnrecognized)),
    }
}

/// The greatest distance from `centre` along unit `axis` of the vertices of
/// `faces`.
fn reach(
    topo: &Topology,
    faces: &[FaceId],
    centre: Point3,
    axis: Vec3,
) -> Result<f64, crate::OperationsError> {
    let mut reach = 0.0_f64;
    for &face in faces {
        for edge in face_edges(topo, face)? {
            let data = topo.edge(edge)?;
            for vertex in [data.start(), data.end()] {
                reach = reach.max((topo.vertex(vertex)?.point() - centre).dot(axis).abs());
            }
        }
    }
    Ok(reach)
}

/// The exterior's unit run axis and the branch's square to it, when the
/// bore's centre is the exterior's and its axes parallel to the exterior's
/// over both walls' reach, all within the linear tolerance, and the branches
/// point the same way.
fn shared_frame(
    topo: &Topology,
    exterior: &PipeTee,
    bore: &PipeTee,
    tol: Tolerance,
) -> Qualified<(Vec3, Vec3)> {
    let (Ok(run_axis), Ok(bore_run)) = (
        exterior.run.cylinder.axis().normalize(),
        bore.run.cylinder.axis().normalize(),
    ) else {
        return Ok(Err(BoreRefusal::DisplacedAxes));
    };
    let Ok(branch_axis) = (exterior.branch_direction
        - run_axis * exterior.branch_direction.dot(run_axis))
    .normalize() else {
        return Ok(Err(BoreRefusal::DisplacedAxes));
    };
    let span = reach(topo, &exterior.run.faces, exterior.centre, run_axis)?.max(reach(
        topo,
        &exterior.branch.faces,
        exterior.centre,
        branch_axis,
    )?);
    let same = (bore.centre - exterior.centre).length() <= tol.linear
        && run_axis.cross(bore_run).length() * span <= tol.linear
        && bore.branch_direction.dot(branch_axis) > 0.0
        && bore.branch_direction.cross(branch_axis).length() * span <= tol.linear;
    require!(same, BoreRefusal::DisplacedAxes);
    Ok(Ok((run_axis, branch_axis)))
}

/// The tee's three caps.
#[derive(Debug)]
struct Caps {
    run: [CapWires; 2],
    top: CapWires,
}

/// The edges of `contacts`, grouped by the face across each.
fn by_face(contacts: &[WallContact]) -> BTreeMap<FaceId, BTreeSet<EdgeId>> {
    let mut grouped: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
    for contact in contacts {
        grouped
            .entry(contact.neighbour)
            .or_default()
            .insert(contact.edge);
    }
    grouped
}

/// The edges of `wire`.
fn wire_edges(topo: &Topology, wire: WireId) -> Result<BTreeSet<EdgeId>, crate::OperationsError> {
    Ok(topo
        .wire(wire)?
        .edges()
        .iter()
        .map(OrientedEdge::edge)
        .collect())
}

/// The cap `face` of the pipe along unit `axis`: its level from `centre` and
/// wires, when it is a plane facing away from the centre along the axis, its
/// outer wire exactly `exterior_edges` and its one hole exactly `bore_edges`.
fn cap_wires(
    topo: &Topology,
    face: FaceId,
    centre: Point3,
    axis: Vec3,
    exterior_edges: &BTreeSet<EdgeId>,
    bore_edges: Option<&BTreeSet<EdgeId>>,
    tol: Tolerance,
) -> Qualified<CapWires> {
    let data = topo.face(face)?;
    let (FaceSurface::Plane { normal, d }, Some(effective)) =
        (data.surface(), data.effective_plane_normal())
    else {
        return Ok(Err(BoreRefusal::CapWires));
    };
    // The recognition held the plane square to the axis; its level and its
    // facing are read here.
    let along = normal.dot(axis);
    require!(along != 0.0, BoreRefusal::CapWires);
    let origin = centre - Point3::new(0.0, 0.0, 0.0);
    let level = (d - normal.dot(origin)) / along;
    require!(
        level.is_finite() && level.abs() > tol.linear && effective.dot(axis) * level > 0.0,
        BoreRefusal::CapWires
    );
    let (&[hole], Some(bore_edges)) = (data.inner_wires(), bore_edges) else {
        return Ok(Err(BoreRefusal::CapWires));
    };
    require!(
        wire_edges(topo, data.outer_wire())? == *exterior_edges
            && wire_edges(topo, hole)? == *bore_edges,
        BoreRefusal::CapWires
    );
    Ok(Ok(CapWires {
        face,
        level,
        outer: data.outer_wire(),
        bore: hole,
    }))
}

/// The exterior's run caps (one at each end, facing out) and top cap (facing
/// up the branch), each with its outer wire the exterior's cap circles and its
/// one hole the bore's; the bore's caps are on no other face but its floors.
fn read_caps(
    topo: &Topology,
    exterior: &PipeTee,
    bore: &PipeTee,
    (run_axis, branch_axis): (Vec3, Vec3),
    tol: Tolerance,
) -> Qualified<Caps> {
    let centre = exterior.centre;
    let exterior_run = by_face(&exterior.run.caps);
    let bore_run = by_face(&bore.run.caps);
    require!(
        exterior_run.len() == 2 && exterior_run.keys().eq(bore_run.keys()),
        BoreRefusal::CapWires
    );
    let mut run = Vec::with_capacity(2);
    for (&face, edges) in &exterior_run {
        run.push(qualified!(cap_wires(
            topo,
            face,
            centre,
            run_axis,
            edges,
            bore_run.get(&face),
            tol
        )));
    }
    run.sort_by(|a, b| a.level.total_cmp(&b.level));
    let [low, high] = run[..] else {
        return Ok(Err(BoreRefusal::CapWires));
    };
    // One cap at each end.
    require!(low.level < 0.0 && high.level > 0.0, BoreRefusal::CapWires);

    let feet: BTreeSet<FaceId> = match &exterior.foot {
        BranchFoot::Plane(faces) => faces.iter().copied().collect(),
        BranchFoot::Buried | BranchFoot::Junctions => BTreeSet::new(),
    };
    let floors: BTreeSet<FaceId> = match &bore.foot {
        BranchFoot::Plane(faces) => faces.iter().copied().collect(),
        BranchFoot::Buried | BranchFoot::Junctions => BTreeSet::new(),
    };
    let exterior_tops: Vec<_> = by_face(&exterior.branch.caps)
        .into_iter()
        .filter(|(face, _)| !feet.contains(face))
        .collect();
    let bore_tops: BTreeMap<FaceId, BTreeSet<EdgeId>> = by_face(&bore.branch.caps)
        .into_iter()
        .filter(|(face, _)| !floors.contains(face))
        .collect();
    let [(top_face, top_edges)] = &exterior_tops[..] else {
        return Ok(Err(BoreRefusal::CapWires));
    };
    require!(
        bore_tops.len() == 1 && bore_tops.contains_key(top_face),
        BoreRefusal::CapWires
    );
    let top = qualified!(cap_wires(
        topo,
        *top_face,
        centre,
        branch_axis,
        top_edges,
        bore_tops.get(top_face),
        tol
    ));
    require!(top.level > 0.0, BoreRefusal::CapWires);
    Ok(Ok(Caps {
        run: [low, high],
        top,
    }))
}

/// The plane feet of `tee` (its branch's caps on the run's axis plane), each
/// facing `facing` times unit `branch_axis` (`-1` for the exterior's, away
/// from the branch; `1` for the bore's floors, into it), on the plane through
/// the centre, with no hole, and bounded only by `tee`'s own edges.
fn plane_feet(
    topo: &Topology,
    tee: &PipeTee,
    branch_axis: Vec3,
    facing: f64,
    tol: Tolerance,
) -> Qualified<Vec<FaceId>> {
    let BranchFoot::Plane(feet) = &tee.foot else {
        return Ok(Ok(Vec::new()));
    };
    let own: BTreeSet<EdgeId> = tee
        .run
        .sides
        .iter()
        .chain(&tee.branch.caps)
        .map(|contact| contact.edge)
        .collect();
    let origin = tee.centre - Point3::new(0.0, 0.0, 0.0);
    for &foot in feet {
        let data = topo.face(foot)?;
        let (FaceSurface::Plane { normal, d }, Some(effective)) =
            (data.surface(), data.effective_plane_normal())
        else {
            return Ok(Err(BoreRefusal::FootOrientation));
        };
        let Ok(stored) = normal.normalize() else {
            return Ok(Err(BoreRefusal::FootOrientation));
        };
        // The recognition held the plane square to the branch; its facing and
        // its level are read here.
        let through_centre = (stored.dot(origin) - d / normal.length()).abs() <= tol.linear;
        require!(
            effective.dot(branch_axis) * facing > 0.0
                && through_centre
                && data.inner_wires().is_empty()
                && wire_edges(topo, data.outer_wire())?.is_subset(&own),
            BoreRefusal::FootOrientation
        );
    }
    Ok(Ok(feet.clone()))
}

/// The loosest tolerance any vertex or edge of `faces` states, the linear
/// tolerance at least.
fn loosest_tolerance(
    topo: &Topology,
    faces: &[FaceId],
    tol: Tolerance,
) -> Result<f64, crate::OperationsError> {
    let mut loosest = tol.linear;
    for &face in faces {
        for edge in face_edges(topo, face)? {
            let data = topo.edge(edge)?;
            loosest = loosest.max(data.tolerance().unwrap_or(0.0));
            for vertex in [data.start(), data.end()] {
                loosest = loosest.max(topo.vertex(vertex)?.tolerance());
            }
        }
    }
    Ok(loosest)
}

/// The volume of `{y² + z² ≤ run², x² + y² ≤ branch², z ≥ 0}`: the branch
/// above the run's axis plane inside the run (axes perpendicular, meeting at
/// the origin). Slicing across both axes at `y`, the section is a rectangle
/// `2√(branch² − y²) × √(run² − y²)`, so with `m` the smaller radius, `M` the
/// larger and `k = m / M` the volume is
/// `2∫_{−m}^{m} √(m² − y²)√(M² − y²) dy = (4M/3)[(m² + M²)E(k) − (M² − m²)K(k)]`,
/// the complete elliptic integrals by the arithmetic–geometric mean
/// (`E = K(1 − Σ 2ⁿ⁻¹ cₙ²)`), regrouped as `K[2m² − (m² + M²)Σ]` so a small
/// branch does not cancel. Equal radii give the Steinmetz half, `8r³/3`.
pub(super) fn half_overlap(run: f64, branch: f64) -> f64 {
    let (small, large) = if run <= branch {
        (run, branch)
    } else {
        (branch, run)
    };
    let k = small / large;
    let complement = ((1.0 - k) * (1.0 + k)).sqrt();
    if complement == 0.0 {
        return 8.0 * large * large * large / 3.0;
    }
    let (mut a, mut b) = (1.0_f64, complement);
    let mut sum = 0.5 * k * k;
    let mut weight = 0.5;
    for _ in 0..64 {
        let c = 0.5 * (a - b);
        (a, b) = (0.5 * (a + b), (a * b).sqrt());
        weight *= 2.0;
        sum += weight * c * c;
        if c.abs() <= f64::EPSILON * a {
            break;
        }
    }
    let k_integral = PI / (2.0 * a);
    let squares = small.mul_add(small, large * large);
    4.0 * large / 3.0 * k_integral * 2.0f64.mul_add(small * small, -squares * sum)
}

fn effective_radius(
    request: f64,
    other: f64,
    linear: f64,
    margin: f64,
) -> Result<f64, BoreRefusal> {
    let gap = (request - other).abs();
    let snapped = if gap <= linear { other } else { request };
    if request <= margin || snapped <= margin {
        return Err(BoreRefusal::InvalidRadius);
    }
    if gap > linear && gap <= margin {
        return Err(BoreRefusal::NearEqual);
    }
    Ok(snapped)
}

fn bore_volume_change(source: (f64, f64), target: (f64, f64), span: f64, rise: f64) -> f64 {
    // Subtract the squared radii before scaling by length. The unchanged
    // pipe then contributes exactly zero, even on a very long tee.
    let run = (source.0 - target.0) * (source.0 + target.0) * span;
    let branch = (source.1 - target.1) * (source.1 + target.1) * rise;
    let overlap_change = half_overlap(target.0, target.1) - half_overlap(source.0, source.1);
    PI.mul_add(run + branch, overlap_change)
}

/// The volume of a bore tee of radii (run, branch) whose run spans `span`
/// along its axis and whose branch rises `rise` above the run's axis.
pub(super) fn bore_volume(radii: (f64, f64), span: f64, rise: f64) -> f64 {
    let (run, branch) = radii;
    PI * run.mul_add(run * span, branch * branch * rise) - half_overlap(run, branch)
}

#[cfg(test)]
mod tests;
