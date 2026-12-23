//! A cone face divided by rulings alone, cut into its sectors.
//!
//! A plane through a cone's apex meets it in two rulings, so every section it
//! leaves on a cone face runs along a generator, from the apex or the near
//! rim out to the far one. Such sections never cross. The face's sub-faces
//! are the sectors between consecutive rulings, in the order the far rim
//! meets them, and nothing has to be traced or certified to find them.
//!
//! The established splitters read this layout from a chart, and a cone's
//! chart is singular at the apex: the apex has no angle, so a pointed face's
//! rulings all seem to leave it at one. A ruling beside the face's own seam
//! failed on a frustum too, where the wire walk ran on across the seam and
//! gave back the whole face as one piece.
//!
//! The boundary has to be the plain one: a run of the far rim, a ruling in, a
//! run of the near rim (none on a pointed face, whose rulings meet at the
//! apex) and a ruling out, the rims parallels of the cone. A partial face's
//! two rulings are its sides. A full-turn face's are the two uses of its seam,
//! which bounds the sectors beside it where a section runs along it or only
//! one is clear of it, and lies inside the last one, and goes, where two or
//! more sections bound that one between them. Anything else is left to the
//! other splitters, as is a face below the apex, where a cone's `evaluate`
//! does not invert its `project_point`.

use remus_math::compact_sort::CompactSort;
use remus_math::curves2d::{Curve2D, Line2D};
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::{Point2, Point3, Vec2};
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};

use super::edge_splitting::split_boundary_edges_at_3d_points;
use super::{OrientedPCurveEdge, SectionEdge, SplitSubFace, is_cone_parallel};
use crate::ds::Rank;
use crate::error::AlgoError;

/// The runs of a plain cone boundary, in wire order from the far rim.
struct Boundary {
    /// The far rim, away from the apex.
    far: Vec<OrientedPCurveEdge>,
    /// The ruling from the far rim's end to the near rim or the apex.
    inward: Vec<OrientedPCurveEdge>,
    /// The near rim; empty on a pointed face.
    near: Vec<OrientedPCurveEdge>,
    /// The ruling back out to the far rim's start.
    outward: Vec<OrientedPCurveEdge>,
}

impl Boundary {
    /// Whether the two rulings are one seam, a whole turn apart.
    fn is_full_turn(&self, cone: &ConicalSurface, weld: f64) -> bool {
        let ends = self.far.first().zip(self.far.last());
        let closed = ends.is_some_and(|(a, b)| (a.start_3d - b.end_3d).length() <= weld);
        let turn: Option<f64> = self.far.iter().map(|arc| swept(cone, arc)).sum();
        closed && turn.is_some_and(|turn| (turn.abs() - std::f64::consts::TAU).abs() < 1e-6)
    }
}

/// A section as the ruling between the two rims' split points.
struct Ruling<'a> {
    section: &'a SectionEdge,
    /// The far rim's edge that starts at the ruling's outer end.
    far: usize,
    /// The near rim's edge that starts at its inner end; 0 on a pointed face.
    near: usize,
}

/// Split a cone face whose sections are all rulings into its sectors, or
/// `None` where the face or a section is not of the plain layout.
pub(super) fn split_cone_by_rulings(
    surface: &FaceSurface,
    boundary: &[OrientedPCurveEdge],
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    tol: f64,
) -> Result<Option<Vec<SplitSubFace>>, AlgoError> {
    let FaceSurface::Cone(cone) = surface else {
        return Ok(None);
    };
    if sections.is_empty()
        || !sections
            .iter()
            .all(|s| matches!(s.curve_3d, EdgeCurve::Line))
    {
        return Ok(None);
    }
    let weld = super::local_weld_band(tol, f64::INFINITY);
    let ends: Vec<Point3> = sections.iter().flat_map(|s| [s.start, s.end]).collect();
    let split = split_boundary_edges_at_3d_points(boundary.to_vec(), &ends, None, surface, tol)?;
    let Some(runs) = boundary_runs(cone, split, weld, tol) else {
        return Ok(None);
    };
    let Some((rulings, on_side)) = place_rulings(cone, &runs, sections, weld, tol) else {
        return Ok(None);
    };
    if rulings.is_empty() {
        return Ok(None);
    }
    let across_seam = rulings.len() > 1 && !on_side && runs.is_full_turn(cone, weld);
    let count = rulings.len();
    let pairs: Vec<_> = if across_seam {
        let next = |k: usize| rulings.get((k + 1) % count);
        (0..count).map(|k| (rulings.get(k), next(k))).collect()
    } else {
        let before = |k: usize| k.checked_sub(1).and_then(|i| rulings.get(i));
        (0..=count).map(|k| (before(k), rulings.get(k))).collect()
    };
    let mut sectors = Vec::with_capacity(pairs.len());
    for (before, after) in pairs {
        let Some(sector) = sector(cone, &runs, before, after) else {
            return Ok(None);
        };
        let (outer_wire, interior) = sector;
        sectors.push(SplitSubFace {
            surface: surface.clone(),
            outer_wire,
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(interior),
        });
    }
    log::debug!(
        "cone_rulings: face {face_id:?} split into {} sectors",
        sectors.len()
    );
    Ok(Some(sectors))
}

/// The distance from the apex along the generator through `p`.
fn reach(cone: &ConicalSurface, p: Point3) -> f64 {
    (p - cone.apex()).length()
}

/// Read a split outer wire as the runs of a plain cone boundary.
fn boundary_runs(
    cone: &ConicalSurface,
    wire: Vec<OrientedPCurveEdge>,
    weld: f64,
    tol: f64,
) -> Option<Boundary> {
    let count = wire.len();
    let chained =
        (0..count).all(|i| (wire[i].end_3d - wire[(i + 1) % count].start_3d).length() <= weld);
    if !chained {
        return None;
    }
    let straight = |e: &OrientedPCurveEdge| matches!(e.curve_3d, EdgeCurve::Line);
    for edge in &wire {
        let fits = if straight(edge) {
            on_one_ruling(cone, edge.start_3d, edge.end_3d, tol)
        } else {
            matches!(edge.curve_3d, EdgeCurve::Circle(_))
                && edge.trim.is_some()
                && is_cone_parallel(cone, &edge.curve_3d, tol)
        };
        if !fits {
            return None;
        }
    }
    // The far rim's run starts after the outward ruling: the arc farthest
    // from the apex that follows a straight edge.
    let start = (0..count)
        .filter(|&i| !straight(&wire[i]) && straight(&wire[(i + count - 1) % count]))
        .max_by(|&i, &j| reach(cone, wire[i].start_3d).total_cmp(&reach(cone, wire[j].start_3d)))?;
    let mut rest = wire;
    rest.rotate_left(start);
    let mut rest = rest.into_iter().peekable();
    let mut far = Vec::new();
    while let Some(edge) = rest.next_if(|e| !straight(e)) {
        far.push(edge);
    }
    let mut inward = Vec::new();
    let mut outward = Vec::new();
    let mut near = Vec::new();
    // Straight edges run inward up to the near rim or the apex, whichever
    // the wire turns at.
    while let Some(edge) =
        rest.next_if(|e| straight(e) && reach(cone, e.end_3d) < reach(cone, e.start_3d))
    {
        inward.push(edge);
    }
    while let Some(edge) = rest.next_if(|e| !straight(e)) {
        near.push(edge);
    }
    while let Some(edge) =
        rest.next_if(|e| straight(e) && reach(cone, e.end_3d) > reach(cone, e.start_3d))
    {
        outward.push(edge);
    }
    let turn = inward.last()?.end_3d;
    let above = far
        .iter()
        .all(|e| (e.start_3d - cone.apex()).dot(cone.axis()) > 0.0);
    let pointed = near.is_empty();
    if rest.next().is_some()
        || !above
        || outward.is_empty()
        || pointed != (reach(cone, turn) <= weld)
        || far
            .iter()
            .any(|e| (reach(cone, e.end_3d) - reach(cone, e.start_3d)).abs() > weld)
    {
        return None;
    }
    Some(Boundary {
        far,
        inward,
        near,
        outward,
    })
}

/// Whether `p` and `q` lie within `tol` of one generator of the cone, on one
/// nappe.
fn on_one_ruling(cone: &ConicalSurface, p: Point3, q: Point3, tol: f64) -> bool {
    let (outer, inner) = if reach(cone, p) >= reach(cone, q) {
        (p, q)
    } else {
        (q, p)
    };
    let length = reach(cone, outer);
    if !length.is_finite() || length <= tol {
        return false;
    }
    let along = (outer - cone.apex()) * (1.0 / length);
    let slant = cone.axis().dot(along).abs() - cone.half_angle().sin();
    let inner = inner - cone.apex();
    let height = inner.dot(along);
    slant.abs() * length <= tol && height >= -tol && (inner - along * height).length() <= tol
}

/// The sections as rulings between the rims' split points, in the order the
/// far rim meets them, less the ones on the boundary's own rulings, and
/// whether there are any of those. `None` when a section is not a whole ruling
/// of the face.
fn place_rulings<'a>(
    cone: &ConicalSurface,
    runs: &Boundary,
    sections: &'a [SectionEdge],
    weld: f64,
    tol: f64,
) -> Option<(Vec<Ruling<'a>>, bool)> {
    let near_to = |p: Point3, q: Point3| (p - q).length() <= weld;
    // The split point a rim's run has at `p`: 0 is its start, its length its
    // end.
    let place = |run: &[OrientedPCurveEdge], p: Point3| {
        run.iter()
            .map(|e| e.start_3d)
            .chain(run.last().map(|e| e.end_3d))
            .enumerate()
            .filter(|&(_, q)| near_to(p, q))
            .min_by(|(_, a), (_, b)| (p - *a).length().total_cmp(&(p - *b).length()))
            .map(|(i, _)| i)
    };
    let mut rulings: Vec<Ruling<'a>> = Vec::with_capacity(sections.len());
    let mut on_side = false;
    for section in sections {
        if !on_one_ruling(cone, section.start, section.end, tol) {
            return None;
        }
        let (outer, inner) = if reach(cone, section.start) >= reach(cone, section.end) {
            (section.start, section.end)
        } else {
            (section.end, section.start)
        };
        let far = place(&runs.far, outer)?;
        // A section on the seam or a side of the face divides nothing.
        if far == 0 || far == runs.far.len() {
            on_side = true;
            continue;
        }
        let near = if runs.near.is_empty() {
            if reach(cone, inner) > weld {
                return None;
            }
            0
        } else {
            let near = place(&runs.near, inner)?;
            if near == 0 || near == runs.near.len() {
                return None;
            }
            near
        };
        rulings.push(Ruling { section, far, near });
    }
    rulings.compact_sort_by_key(|r| r.far);
    rulings.dedup_by(|b, a| a.far == b.far && a.near == b.near);
    // The near rim runs the other way, so it meets the rulings in reverse.
    let ordered = rulings
        .windows(2)
        .all(|w| w[0].far < w[1].far && (runs.near.is_empty() || w[0].near > w[1].near));
    ordered.then_some((rulings, on_side))
}

/// The sector from one ruling round to another (`None` for the boundary's
/// own), as its wire and a point inside it. It runs on across the seam where
/// the second does not come after the first.
fn sector(
    cone: &ConicalSurface,
    runs: &Boundary,
    before: Option<&Ruling<'_>>,
    after: Option<&Ruling<'_>>,
) -> Option<(Vec<OrientedPCurveEdge>, Point3)> {
    let from = before.map_or(0, |r| r.far);
    let to = after.map_or(runs.far.len(), |r| r.far);
    let far: Vec<_> = stretch(&runs.far, from, to, from < to).collect();
    let near_from = after.map_or(0, |r| r.near);
    let near_to = before.map_or(runs.near.len(), |r| r.near);
    let near = stretch(&runs.near, near_from, near_to, from < to);
    // Angles are carried along the wire from the far rim's start, each arc
    // adding what it sweeps about the axis. A ruling keeps its angle to the
    // apex, where a projection has none.
    let (start, _) = cone.project_point(far.first()?.start_3d);
    let mut wire = Vec::new();
    let mut u = start;
    for arc in &far {
        u = push_arc(cone, &mut wire, arc, u)?;
    }
    let middle = sweep_middle(cone, &far, u - start)?;
    push_ruling(cone, &mut wire, &runs.inward, after, true, u);
    let near_turn = wire.last()?.end_3d;
    for arc in near {
        u = push_arc(cone, &mut wire, arc, u)?;
    }
    push_ruling(cone, &mut wire, &runs.outward, before, false, start);
    if (u - start).abs() > 1e-6 && !runs.near.is_empty() {
        // The two rims disagree about the angle the sector spans.
        return None;
    }
    let depth = f64::midpoint(reach(cone, near_turn) / reach(cone, middle), 1.0);
    Some((wire, cone.apex() + (middle - cone.apex()) * depth))
}

/// The edges of a rim's run from one split point to another, on across the
/// run's ends unless it is `direct`.
fn stretch(
    run: &[OrientedPCurveEdge],
    from: usize,
    to: usize,
    direct: bool,
) -> impl Iterator<Item = &OrientedPCurveEdge> {
    let (first, rest) = if direct {
        (from..to, 0..0)
    } else {
        (from..run.len(), 0..to)
    };
    run[first].iter().chain(&run[rest])
}

/// The signed angle an arc sweeps about the cone's axis, in wire order.
fn swept(cone: &ConicalSurface, arc: &OrientedPCurveEdge) -> Option<f64> {
    let EdgeCurve::Circle(circle) = &arc.curve_3d else {
        return None;
    };
    let (a, b) = arc.traversal_domain();
    Some((b - a) * circle.normal().dot(cone.axis()).signum())
}

/// The point of the far rim halfway round the run, which sweeps `total`.
fn sweep_middle(cone: &ConicalSurface, run: &[&OrientedPCurveEdge], total: f64) -> Option<Point3> {
    let mut left = total / 2.0;
    for arc in run {
        let EdgeCurve::Circle(circle) = &arc.curve_3d else {
            return None;
        };
        let turn = swept(cone, arc)?;
        if left.abs() <= turn.abs() {
            let (a, b) = arc.traversal_domain();
            return Some(circle.evaluate((b - a).mul_add(left / turn, a)));
        }
        left -= turn;
    }
    None
}

/// The chart line from `from` to `to`.
fn chart_line(from: Point2, to: Point2) -> Option<Curve2D> {
    let step = to - from;
    let length = step.length();
    let direction = Vec2::new(step.x() / length, step.y() / length);
    Line2D::new(from, direction).ok().map(Curve2D::Line)
}

/// Append a rim arc starting at angle `u`; its end's angle.
fn push_arc(
    cone: &ConicalSurface,
    wire: &mut Vec<OrientedPCurveEdge>,
    arc: &OrientedPCurveEdge,
    u: f64,
) -> Option<f64> {
    let end = u + swept(cone, arc)?;
    let (_, v) = cone.project_point(arc.start_3d);
    let (start_uv, end_uv) = (Point2::new(u, v), Point2::new(end, v));
    wire.push(OrientedPCurveEdge {
        start_uv,
        end_uv,
        pcurve: chart_line(start_uv, end_uv)?,
        ..arc.clone()
    });
    Some(end)
}

/// Append the ruling at angle `u` closing a sector: a section, or the
/// boundary's own run.
fn push_ruling(
    cone: &ConicalSurface,
    wire: &mut Vec<OrientedPCurveEdge>,
    run: &[OrientedPCurveEdge],
    section: Option<&Ruling<'_>>,
    inward: bool,
    u: f64,
) {
    let place = |edge: OrientedPCurveEdge| {
        let at = |p: Point3| Point2::new(u, cone.project_point(p).1);
        let (start_uv, end_uv) = (at(edge.start_3d), at(edge.end_3d));
        OrientedPCurveEdge {
            start_uv,
            end_uv,
            pcurve: chart_line(start_uv, end_uv).unwrap_or_else(|| edge.pcurve.clone()),
            ..edge
        }
    };
    let Some(ruling) = section else {
        wire.extend(run.iter().cloned().map(place));
        return;
    };
    let section = ruling.section;
    let forward = (reach(cone, section.end) < reach(cone, section.start)) == inward;
    let (start_3d, end_3d) = if forward {
        (section.start, section.end)
    } else {
        (section.end, section.start)
    };
    wire.push(place(OrientedPCurveEdge {
        curve_3d: EdgeCurve::Line,
        trim: section.trim,
        pcurve: section.pcurve_a.clone(),
        start_uv: Point2::new(u, 0.0),
        end_uv: Point2::new(u, 0.0),
        start_3d,
        end_3d,
        forward,
        source_edge_idx: None,
        pave_block_id: section.pave_block_id,
        source_topo_edge: None,
    }));
}

#[cfg(test)]
#[path = "cone_rulings_tests.rs"]
mod tests;
