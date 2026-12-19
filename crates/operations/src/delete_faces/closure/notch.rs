//! An open pocket interrupts a straight edge shared by a spline graph and
//! a plane. The plane fixes a footprint coordinate at its extreme, so it
//! meets the graph on exactly one clamped end row or column. If that entire
//! section is straight, there is only one segment between the shoulders.
//! No extrapolation, sampled intersection or change to a kept edge.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::{aabb::Aabb3, tolerance::Tolerance, vec::Point3};
use remus_topology::{
    Topology,
    edge::{EdgeCurve, EdgeId},
    face::{FaceId, FaceSurface},
    vertex::VertexId,
    wire::OrientedEdge,
};

use super::{Analysis, EdgeKind, Node, ResultEdge, TrimEdit, WoundEdge, unsupported, untrim};
use crate::{OperationsError, delete_faces::checks};

struct Run {
    kept: Vec<OrientedEdge>,
    start: VertexId,
    end: VertexId,
    interior: Vec<Point3>,
}

/// Split in stored wire order, including a gap across the wire origin.
fn split(
    topo: &Topology,
    face: FaceId,
    cut: &BTreeSet<EdgeId>,
    kept_at: &BTreeMap<VertexId, Vec<EdgeId>>,
) -> Result<Run, OperationsError> {
    let data = topo.face(face)?;
    let refuse = || {
        unsupported(
            face,
            data.surface().type_tag(),
            "expected a single open notch between two surviving edges",
        )
    };
    let mut uses = topo.wire(data.outer_wire())?.edges().to_vec();
    let n = uses.len();
    let first = (0..n)
        .find(|&i| cut.contains(&uses[i].edge()) && !cut.contains(&uses[(i + n - 1) % n].edge()))
        .ok_or_else(refuse)?;
    uses.rotate_left(first);
    if cut.len() < 2
        || n < cut.len() + 2
        || !uses[..cut.len()].iter().all(|oe| cut.contains(&oe.edge()))
    {
        return Err(refuse());
    }
    let kept = uses.split_off(cut.len());
    let start = uses[0].oriented_start(topo.edge(uses[0].edge())?);
    let last = uses[uses.len() - 1];
    let end = last.oriented_end(topo.edge(last.edge())?);
    if start == end
        || [start, end]
            .iter()
            .any(|v| kept_at.get(v).is_none_or(|es| es.len() != 1))
    {
        return Err(refuse());
    }
    let mut interior = Vec::new();
    for (i, oe) in uses.iter().enumerate() {
        let edge = topo.edge(oe.edge())?;
        let v = oe.oriented_start(edge);
        if !matches!(edge.curve(), EdgeCurve::Line) || (i > 0 && kept_at.contains_key(&v)) {
            return Err(refuse());
        }
        if i > 0 {
            interior.push(topo.vertex(v)?.point());
        }
    }
    Ok(Run {
        kept,
        start,
        end,
        interior,
    })
}

/// Coordinates defining the line must agree exactly, including on a
/// hidden bow smaller than the modelling tolerance. Signed zeros agree.
#[allow(clippy::float_cmp)]
fn section(
    roof: &FaceSurface,
    wall: &FaceSurface,
    a: Point3,
    b: Point3,
    top: &Run,
    side: &Run,
) -> Option<(usize, Aabb3)> {
    let (FaceSurface::Nurbs(surface), FaceSurface::Plane { normal, d }) = (roof, wall) else {
        return None;
    };
    let ([u, v, h], bounds) = untrim::graph(surface)?;
    let fixed = [u, v].into_iter().find(|&k| normal.0[k].abs() == 1.)?;
    let along = if fixed == u { v } else { u };
    let level = a.0[fixed];
    let z = a.0[h];
    if normal.0[along] != 0.
        || normal.0[h] != 0.
        || level * normal.0[fixed] != *d
        || b.0[fixed] != level
        || b.0[h] != z
        || (level != bounds.min.0[fixed] && level != bounds.max.0[fixed])
    {
        return None;
    }
    // Strict monotonicity identifies the entire end row (or column)
    // even with reversed parameters. Its convex hull is on this line.
    if surface
        .control_points()
        .iter()
        .flatten()
        .any(|p| p.0[fixed] == level && p.0[h] != z)
    {
        return None;
    }
    let eps = Tolerance::new().linear;
    let inside =
        |p: Point3, k: usize| p.0[k] > bounds.min.0[k] + eps && p.0[k] < bounds.max.0[k] - eps;
    if !inside(a, along)
        || !inside(b, along)
        || (a.0[along] - b.0[along]).abs() <= eps
        || !top
            .interior
            .iter()
            .all(|&p| inside(p, fixed) && inside(p, along))
        || !side.interior.iter().all(|p| p.0[fixed] == level)
        || !(side.interior.iter().all(|p| p.0[h] < z - eps)
            || side.interior.iter().all(|p| p.0[h] > z + eps))
    {
        return None;
    }
    // The two polygonal runs and the segment bound the patches in
    // projection. Include the whole control hull in the height direction.
    let mut reach = Aabb3::from_points(
        [a, b]
            .into_iter()
            .chain(top.interior.iter().chain(&side.interior).copied()),
    );
    reach.min.0[h] = reach.min.0[h].min(bounds.min.0[h]);
    reach.max.0[h] = reach.max.0[h].max(bounds.max.0[h]);
    Some((along, reach.expanded(eps)))
}

pub(super) fn analyse(
    topo: &Topology,
    outer_faces: Vec<FaceId>,
    selected: &BTreeSet<FaceId>,
    wounds: &[WoundEdge],
    kept_at: &BTreeMap<VertexId, Vec<EdgeId>>,
    roof: FaceId,
) -> Result<Analysis, OperationsError> {
    let refuse = |why: &str| unsupported(roof, "nurbs", why);
    let mut rims: BTreeMap<_, BTreeSet<_>> = BTreeMap::new();
    for w in wounds {
        rims.entry(w.kept).or_default().insert(w.edge);
    }
    let roof_edges = rims
        .remove(&roof)
        .ok_or_else(|| refuse("missing spline rim"))?;
    let mut others = rims.into_iter();
    let Some((wall, wall_edges)) = others.next() else {
        return Err(refuse("the open spline rim needs a planar neighbour"));
    };
    if others.next().is_some() || !matches!(topo.face(wall)?.surface(), FaceSurface::Plane { .. }) {
        return Err(refuse(
            "a NURBS notch requires exactly one planar neighbour",
        ));
    }
    let top = split(topo, roof, &roof_edges, kept_at)?;
    let side = split(topo, wall, &wall_edges, kept_at)?;
    // Stored orientation can agree when just one face is reversed.
    let forward = (top.start, top.end) == (side.start, side.end);
    if !forward && (top.start, top.end) != (side.end, side.start) {
        return Err(refuse("notch shoulders do not match"));
    }
    if forward == (topo.face(roof)?.is_reversed() == topo.face(wall)?.is_reversed()) {
        return Err(refuse(
            "the two runs disagree on the orientation of the seam",
        ));
    }
    let a = topo.vertex(top.start)?.point();
    let b = topo.vertex(top.end)?.point();
    let (along, reach) = section(
        topo.face(roof)?.surface(),
        topo.face(wall)?.surface(),
        a,
        b,
        &top,
        &side,
    )
    .ok_or_else(|| refuse("no unique straight section on the NURBS graph boundary"))?;
    // Only the two continuing line segments may touch the restored
    // patches. They must run away from the gap, never double back into it.
    for (v, p, q) in [(top.start, a, b), (top.end, b, a)] {
        let edge = topo.edge(kept_at[&v][0])?;
        let other = topo
            .vertex(if edge.start() == v {
                edge.end()
            } else {
                edge.start()
            })?
            .point();
        let mut projected = other;
        projected.0[along] = p.0[along];
        if !matches!(edge.curve(), EdgeCurve::Line)
            || projected != p
            || (other.0[along] - p.0[along]) * (q.0[along] - p.0[along]) >= 0.
        {
            return Err(refuse("the shared edge does not continue past the notch"));
        }
    }
    // Include any other common seam of these two faces. Such an edge
    // would escape the box check on the other faces below.
    for oe in &top.kept {
        let id = oe.edge();
        if id == kept_at[&top.start][0] || id == kept_at[&top.end][0] {
            continue;
        }
        let bound = remus_check::distance::face_bounds::edge_span_bound(topo, id)?;
        if !bound.is_prunable() || reach.intersects(bound.aabb()) {
            return Err(refuse("the restored notch may meet another boundary"));
        }
    }
    for &other in &outer_faces {
        if other != roof
            && other != wall
            && !selected.contains(&other)
            && checks::sure_box(topo, other)?.is_none_or(|b| reach.intersects(b))
        {
            return Err(refuse("the restored notch may meet another kept face"));
        }
    }
    let node = |v, point| Node {
        point,
        keep: Some(v),
        origins: vec![v],
        alive: true,
    };
    let bridge = |kept, forward| TrimEdit::Bridge {
        kept,
        edge: 0,
        forward,
    };
    Ok(Analysis {
        outer_faces,
        touched: BTreeSet::new(),
        nodes: vec![node(top.start, a), node(top.end, b)],
        node_of: BTreeMap::new(),
        edges: vec![ResultEdge {
            a: 0,
            b: 1,
            kind: EdgeKind::New,
            line: true,
            arc: None,
            mid: a + (b - a) * 0.5,
            sources: wounds.iter().map(|w| w.edge).collect(),
            alive: true,
            joined_into: None,
        }],
        kept_edge: BTreeMap::new(),
        wound_edge: wounds.iter().map(|w| (w.edge, Some(0))).collect(),
        groups: Vec::new(),
        untrim: BTreeMap::from([
            (roof, bridge(top.kept, true)),
            (wall, bridge(side.kept, forward)),
        ]),
    })
}
