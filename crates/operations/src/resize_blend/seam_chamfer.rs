//! Chamfer bands between a moved planar face and a fixed cylinder lying
//! across the move (esaueng/remus#2119).
//!
//! A block face that meets a boss standing over a block corner meets the
//! boss wall along a straight seam: the boss axis lies along the face, square
//! to the move. A chamfer along that seam is a plane through two lines
//! parallel to the axis, one in the face and one a ruling of the wall. The
//! planar offset engine keeps every unselected support fixed, so it keeps
//! the chamfer's plane and re-limits it against the moved face. The ruling
//! on the wall stays where it was while the seam moves along the wall, and a
//! 0.5 chamfer comes back as a facet several units wide: a valid solid, but
//! not the part with its chamfer re-cut. Carrying the chamfer means sliding
//! it round the wall with the seam, which no move route builds:
//! - blend groups read only chamfers that cut material away;
//! - the rim-band carry (`super::rim_chamfer`) needs a wall the move slides
//!   along.
//!
//! So the move reads such a band like a rim band with no exact carry. Its
//! history is read by the rule the blend-support refusals use
//! ([`crate::push_pull::blend_support::history`]):
//! - A band the journal traces to a blend (`chamfer`, `fillet`,
//!   `resize_blend`) refuses.
//! - A band the caller reads as a chamfer refuses too.
//! - A band whose whole lineage is known construction (extrusion, revolve,
//!   booleans, split) is a sketched facet, re-limited as it always was.
//! - A band without history, or with a kind the kernel does not know (an
//!   application's own entry), refuses with
//!   [`crate::OperationsError::AmbiguousRimChamfer`] naming it, unless the
//!   caller reads it as a draft; then it is re-limited.
//! - A legacy replay keeps the recorded behavior.
//!
//! A move that refuses as a proven limit with the band re-limited (a boss
//! that detaches, a hidden block corner crossing the wall) returns that
//! limit instead, on the single-face and the multi-face path: it holds
//! however the band is read. The limit is probed on a private copy of the
//! arena ([`crate::push_pull::seam_limit_or`]), so a refusal allocates
//! nothing in the caller's.
//!
//! Every selection is read, whatever else it holds: faces moving in the
//! same edit (the band's own end faces, the block top or bottom it stands
//! on, moved along their own normals) are read as ends of the band, never
//! as a reason to skip it.
//!
//! # Criterion
//!
//! A face `F` next to the selected cap `C` (outward normal `n`, the move
//! direction) is a **seam band** when all of these hold:
//!
//! 1. `F` is a plane tilted to the move: neither parallel to `n` (a block
//!    side the move slides along, which it lengthens or shortens) nor square
//!    to it. Every face it meets is one of three things:
//!    - the selection;
//!    - a planar face moving in the same edit, or a wall the move slides
//!      along (the band's ends);
//!    - exactly one other face `W`, a cylinder whose axis `a` is square to
//!      `n`.
//!
//!    `F`'s normal is square to `a`.
//! 2. With `S` the line where `C`'s plane cuts `W` nearer the band (the
//!    sharp seam the band replaced), the band's edges sit at one setback each:
//!    - every edge `F` shares with `C` is a line in `C`'s plane, parallel to
//!      `a`, at one nonzero distance from `S`;
//!    - every edge it shares with `W` is a ruling of `W` at one nonzero
//!      distance from `S`.
//!
//! The band's convexity is not read: a chamfer filling the concave seam of a
//! boss fused onto a block and one cutting a convex seam are re-limited
//! alike.

use crate::OperationsError;
use crate::push_pull::blend_support::{History, history};
use crate::push_pull::{AmbiguousRimBand, AmbiguousRimResolution};
use remus_math::compact_sort::CompactSort;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};

/// Relative rounding allowance per unit of coordinate magnitude, so a
/// translated body reads the same setbacks.
const ROUNDING_PER_UNIT: f64 = 1024.0 * f64::EPSILON;

/// A seam band the move must not re-limit.
#[derive(Debug, Clone, Copy)]
pub enum SeamBand {
    /// No history reads the band and the caller left the decision to the
    /// move.
    Ambiguous(AmbiguousRimBand),
    /// The band is a chamfer (by its history, or by the caller), which no
    /// move route can slide along its wall.
    Chamfer {
        /// The selected face the band meets.
        cap: FaceId,
        /// The band face.
        face: FaceId,
        /// The cylinder wall the band's other edge runs along.
        wall: FaceId,
    },
}

impl SeamBand {
    /// The refusal of a move by `operation` over this band.
    pub fn to_error(self, operation: &'static str) -> OperationsError {
        match self {
            Self::Ambiguous(band) => OperationsError::AmbiguousRimChamfer(band),
            Self::Chamfer { cap, face, wall } => OperationsError::Unsupported {
                operation,
                reason: Self::cannot_carry_reason(cap, face, wall),
            },
        }
    }

    /// Why the move refuses on a band read as a chamfer.
    fn cannot_carry_reason(cap: FaceId, face: FaceId, wall: FaceId) -> String {
        format!(
            "chamfer face {} joins face {} to cylinder face {}, which lies across the \
             move: the chamfer would have to slide round the cylinder with the seam, and \
             the move can only re-limit it",
            face.index(),
            cap.index(),
            wall.index()
        )
    }
}

/// Setbacks of one seam band.
struct Found {
    cap: FaceId,
    edge: EdgeId,
    wall: FaceId,
    cap_setback: f64,
    wall_setback: f64,
}

fn scale_of(point: Point3) -> f64 {
    point
        .x()
        .abs()
        .max(point.y().abs())
        .max(point.z().abs())
        .max(1.0)
}

/// The tolerance on distances read near `point`: the kernel's linear
/// tolerance, widened only by the rounding of coordinates far from the
/// origin.
fn tolerance_at(point: Point3) -> f64 {
    Tolerance::new()
        .linear
        .max(ROUNDING_PER_UNIT * scale_of(point))
}

fn close(a: f64, b: f64, point: Point3) -> bool {
    (a - b).abs() <= tolerance_at(point)
}

fn edge_ends(topo: &Topology, edge: EdgeId) -> Result<[Point3; 2], OperationsError> {
    let data = topo.edge(edge)?;
    Ok([
        topo.vertex(data.start())?.point(),
        topo.vertex(data.end())?.point(),
    ])
}

/// The first seam band (in face order) next to the cap `selected` (coplanar
/// planar faces facing `direction`) that the move must refuse on, read by
/// the ambiguous-rim resolution in force. `also_moving` faces move in the
/// same edit: planar ones bound the band as its ends, never hide it. `None`
/// while [`crate::push_pull::seam_limit_or`] probes for a limit with every
/// band re-limited.
pub(super) fn seam_band(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    selected: &[FaceId],
    direction: Vec3,
    also_moving: &[FaceId],
) -> Result<Option<SeamBand>, OperationsError> {
    let resolution = crate::push_pull::ambiguous_rim_resolution();
    if resolution == AmbiguousRimResolution::LegacyReplay || crate::push_pull::seam_probe_active() {
        return Ok(None);
    }
    let mut ordered = selected.to_vec();
    ordered.compact_sort_unstable_by_key(|face| face.index());
    ordered.dedup();
    let is_selected = |face: FaceId| ordered.binary_search(&face).is_ok();
    let moves_too = |face: FaceId| also_moving.contains(&face);

    let mut candidates = Vec::new();
    for &face in &ordered {
        for edge in super::face_edges(topo, face)? {
            for adjacent in super::distinct_faces(adjacency.faces_for_edge(edge)) {
                if !is_selected(adjacent)
                    && !moves_too(adjacent)
                    && matches!(topo.face(adjacent)?.surface(), FaceSurface::Plane { .. })
                {
                    candidates.push(adjacent);
                }
            }
        }
    }
    candidates.compact_sort_unstable_by_key(|face| face.index());
    candidates.dedup();

    for face in candidates {
        let Some(found) = read_band(topo, adjacency, &is_selected, &moves_too, face, direction)?
        else {
            continue;
        };
        let chamfer = SeamBand::Chamfer {
            cap: found.cap,
            face,
            wall: found.wall,
        };
        match history(topo, face) {
            History::Blend => return Ok(Some(chamfer)),
            // Known construction made it: a facet the move re-limits.
            History::Shaped => {}
            History::Unknown => match resolution {
                AmbiguousRimResolution::Refuse => {
                    return Ok(Some(SeamBand::Ambiguous(AmbiguousRimBand {
                        cap: found.cap,
                        face,
                        wall: found.wall,
                        edge: found.edge,
                        cap_setback: found.cap_setback,
                        wall_setback: found.wall_setback,
                    })));
                }
                AmbiguousRimResolution::TreatAsChamfer => return Ok(Some(chamfer)),
                AmbiguousRimResolution::TreatAsDraft | AmbiguousRimResolution::LegacyReplay => {}
            },
        }
    }
    Ok(None)
}

/// `face` read as a seam band of the cap, else `None`.
#[allow(clippy::too_many_lines)]
fn read_band(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    is_selected: &impl Fn(FaceId) -> bool,
    moves_too: &impl Fn(FaceId) -> bool,
    face: FaceId,
    direction: Vec3,
) -> Result<Option<Found>, OperationsError> {
    let angular = Tolerance::new().angular;
    let FaceSurface::Plane {
        normal: face_normal,
        ..
    } = *topo.face(face)?.surface()
    else {
        return Ok(None);
    };
    // A plane parallel to the move is a wall it slides along; one square
    // to it is another cap.
    let along = face_normal.dot(direction).abs() / face_normal.length();
    if !(along > angular && along < 1.0 - angular) {
        return Ok(None);
    }
    // The seam runs along the line where the band's plane and the move's
    // normal are both square to the wall's axis.
    let Ok(seam) = face_normal.cross(direction).normalize() else {
        return Ok(None);
    };
    let along_seam = |[start, end]: [Point3; 2]| {
        let Ok(along) = (end - start).normalize() else {
            return false;
        };
        along.cross(seam).length() <= angular.max(1e-9)
    };
    let mut cap_edges: Vec<(EdgeId, FaceId)> = Vec::new();
    let mut others: Vec<(FaceId, EdgeId)> = Vec::new();
    for edge in super::face_edges(topo, face)? {
        for other in super::distinct_faces(adjacency.faces_for_edge(edge)) {
            if other == face {
                continue;
            }
            if is_selected(other) {
                cap_edges.push((edge, other));
                continue;
            }
            let surface = topo.face(other)?.surface();
            if moves_too(other) {
                // A planar face moving too is an end of the band (the block
                // top or bottom it stands on); the band still has to slide
                // round the wall with the cap's seam.
                if matches!(surface, FaceSurface::Plane { .. }) {
                    continue;
                }
                return Ok(None);
            }
            if !matches!(surface, FaceSurface::Nurbs(_))
                && super::surface_translation_invariant(surface, direction)
            {
                // An end on a wall the move slides along.
                continue;
            }
            others.push((other, edge));
        }
    }
    // A face the band meets only across the seam, never along it, is an end
    // of the band too, whatever its surface (a round on the boss's foot
    // ring, standing where the band reaches the block top): the band still
    // runs between the cap and the wall from end to end.
    others.compact_sort_unstable_by_key(|&(other, edge)| (other.index(), edge.index()));
    let mut wall: Option<FaceId> = None;
    let mut wall_edges: Vec<EdgeId> = Vec::new();
    for run in others.chunk_by(|a, b| a.0 == b.0) {
        let other = run[0].0;
        let mut across_only = true;
        for &(_, edge) in run {
            if along_seam(edge_ends(topo, edge)?) {
                across_only = false;
            }
        }
        if across_only {
            continue;
        }
        if wall.is_some() {
            // Two faces besides the cap and the ends along the seam: not
            // one seam.
            return Ok(None);
        }
        wall = Some(other);
        wall_edges.extend(run.iter().map(|&(_, edge)| edge));
    }
    let (Some(&(cap_edge, cap)), Some(wall)) = (cap_edges.first(), wall) else {
        return Ok(None);
    };
    let FaceSurface::Cylinder(cylinder) = topo.face(wall)?.surface() else {
        return Ok(None);
    };
    let axis = cylinder.axis();
    let origin = cylinder.origin();
    let radius = cylinder.radius();
    if axis.dot(direction).abs() > angular
        || face_normal.dot(axis).abs() > angular * face_normal.length()
    {
        return Ok(None);
    }

    // The cap plane `n · p = level`, and the two lines where it cuts the
    // cylinder: `origin + n h + w u + t a` with `u = ±half`.
    let anchor = edge_ends(topo, cap_edge)?[0];
    let level = direction.dot(anchor - Point3::new(0.0, 0.0, 0.0));
    let height = level - direction.dot(origin - Point3::new(0.0, 0.0, 0.0));
    if height.abs() >= radius - tolerance_at(anchor) {
        return Ok(None);
    }
    let Ok(across) = axis.cross(direction).normalize() else {
        return Ok(None);
    };
    let half = height.mul_add(-height, radius * radius).sqrt();
    let across_of = |point: Point3| across.dot(point - origin);
    let parallel_to_axis = |[start, end]: [Point3; 2]| {
        let Ok(along) = (end - start).normalize() else {
            return false;
        };
        along.cross(axis).length() <= angular.max(1e-9)
    };

    // The cap edges: lines in the cap plane along the axis, at one setback
    // from the nearer section line.
    let side = if across_of(anchor) >= 0.0 {
        half
    } else {
        -half
    };
    let mut cap_setback: Option<f64> = None;
    for &(edge, _) in &cap_edges {
        if !matches!(topo.edge(edge)?.curve(), EdgeCurve::Line) {
            return Ok(None);
        }
        let ends = edge_ends(topo, edge)?;
        if !parallel_to_axis(ends) {
            return Ok(None);
        }
        for point in ends {
            let setback = (across_of(point) - side).abs();
            if !close(
                direction.dot(point - Point3::new(0.0, 0.0, 0.0)),
                level,
                point,
            ) || setback <= tolerance_at(point)
                || cap_setback.is_some_and(|before| !close(before, setback, point))
            {
                return Ok(None);
            }
            cap_setback.get_or_insert(setback);
        }
    }

    // The wall edges: rulings of the cylinder at one distance from the
    // section line.
    let section = origin + direction * height + across * side;
    let mut wall_setback: Option<f64> = None;
    for &edge in &wall_edges {
        if !matches!(topo.edge(edge)?.curve(), EdgeCurve::Line) {
            return Ok(None);
        }
        let ends = edge_ends(topo, edge)?;
        if !parallel_to_axis(ends) {
            return Ok(None);
        }
        for point in ends {
            let from_axis = point - origin;
            let radial = (from_axis - axis * from_axis.dot(axis)).length();
            let from_section = point - section;
            let setback = (from_section - axis * from_section.dot(axis)).length();
            if !close(radial, radius, point)
                || setback <= tolerance_at(point)
                || wall_setback.is_some_and(|before| !close(before, setback, point))
            {
                return Ok(None);
            }
            wall_setback.get_or_insert(setback);
        }
    }
    let (Some(cap_setback), Some(wall_setback)) = (cap_setback, wall_setback) else {
        return Ok(None);
    };
    Ok(Some(Found {
        cap,
        edge: cap_edge,
        wall,
        cap_setback,
        wall_setback,
    }))
}
