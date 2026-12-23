//! An open pocket interrupts an edge shared by a spline graph and
//! a plane. The plane fixes a footprint coordinate at its extreme, so it
//! meets the graph on exactly one clamped end row or column. Strict monotonicity
//! gives a unique subcurve between the shoulders.
//! No extrapolation, sampled intersection or change to a kept edge.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::nurbs::{curve::NurbsCurve, surface::NurbsSurface};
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

struct Section {
    along: usize,
    reach: Aabb3,
    curve: Option<NurbsCurve>,
}

/// The clamped boundary has the varying direction's knots. At a knot
/// of multiplicity p the curve interpolates its corresponding control.
/// Between two such knots the original controls and interior knots
/// define the restriction exactly. Only the two ends need clamping.
#[allow(clippy::float_cmp)]
fn boundary_span(
    surface: &NurbsSurface,
    varies_u: bool,
    row: &[Point3],
    ends: [Point3; 2],
    h: usize,
    wall_below: bool,
) -> Option<NurbsCurve> {
    let (p, knots) = if varies_u {
        (surface.degree_u(), surface.knots_u())
    } else {
        (surface.degree_v(), surface.knots_v())
    };
    let i = row.iter().position(|pt| ends.contains(pt))?;
    let j = row.iter().rposition(|pt| ends.contains(pt))?;
    if j - i < p {
        return None;
    }
    let span = row.get(i..=j)?;
    let z = ends[0].0[h];
    if row[i] == row[j]
        || row[..i].iter().chain(&row[j + 1..]).any(|q| q.0[h] != z)
        || span
            .iter()
            .any(|q| if wall_below { q.0[h] < z } else { q.0[h] > z })
    {
        return None;
    }
    let (lo, hi) = (knots[i + p], knots[j + 1]);
    // One edge must not hide a potential corner. An internal knot
    // repeated p times only guarantees positional continuity.
    let interior = &knots[i + p + 1..=j];
    if lo >= hi
        || interior.windows(p).any(|w| w[0] == w[p - 1])
        || !knots[i + 1..=i + p].iter().all(|&k| k == lo)
        || !knots[j + 1..=j + p].iter().all(|&k| k == hi)
    {
        return None;
    }
    let mut clamped = vec![lo; p + 1];
    clamped.extend_from_slice(interior);
    clamped.extend(std::iter::repeat_n(hi, p + 1));
    // The clamped side starts at one of the net corners. The graph
    // certificate makes the first corner distinct from every other one.
    let first = row[0] == surface.control_points()[0][0];
    let net = surface.weights();
    let weights = if varies_u {
        let col = if first { 0 } else { net[0].len() - 1 };
        net[i..=j].iter().map(|r| r[col]).collect()
    } else {
        let index = if first { 0 } else { net.len() - 1 };
        net[index][i..=j].to_vec()
    };
    NurbsCurve::new(p, clamped, span.to_vec(), weights).ok()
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
) -> Option<Section> {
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
    let row: Vec<_> = surface
        .control_points()
        .iter()
        .flatten()
        .copied()
        .filter(|p| p.0[fixed] == level)
        .collect();
    let curve = if row.iter().all(|p| p.0[h] == z) {
        None
    } else {
        // The side run lies strictly on one side of the shoulder chord.
        // Keep the entire spline hull on the other side.
        Some(boundary_span(
            surface,
            along == u,
            &row,
            [a, b],
            h,
            side.interior[0].0[h] < z,
        )?)
    };
    Some(Section {
        along,
        reach: reach.expanded(eps),
        curve,
    })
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
    let Section {
        along,
        reach,
        curve,
    } = section(
        topo.face(roof)?.surface(),
        topo.face(wall)?.surface(),
        a,
        b,
        &top,
        &side,
    )
    .ok_or_else(|| {
        refuse("no unique straight section or certified boundary span on the NURBS graph boundary")
    })?;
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
    // Keep increasing knot order. Reverse the uses instead of reflecting
    // the knots and introducing rounding into the recovered section.
    let reverse = curve.as_ref().is_some_and(|c| c.control_points()[0] == b);
    let mid = curve.as_ref().map_or_else(
        || a + (b - a) * 0.5,
        |c| {
            let (lo, hi) = c.domain();
            c.evaluate(lo.midpoint(hi))
        },
    );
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
            a: usize::from(reverse),
            b: usize::from(!reverse),
            line: curve.is_none(),
            kind: curve.map_or(EdgeKind::New, |c| EdgeKind::Section(Box::new(c))),
            arc: None,
            mid,
            sources: wounds.iter().map(|w| w.edge).collect(),
            alive: true,
            joined_into: None,
        }],
        kept_edge: BTreeMap::new(),
        wound_edge: wounds.iter().map(|w| (w.edge, Some(0))).collect(),
        groups: Vec::new(),
        untrim: BTreeMap::from([
            (roof, bridge(top.kept, !reverse)),
            (wall, bridge(side.kept, forward != reverse)),
        ]),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[allow(clippy::unwrap_used)]
    fn shoulder_controls_alone_do_not_certify_a_span() {
        let row: Vec<_> = (0..7)
            .map(|i| Point3::new(f64::from(i), 0., if i == 3 { 1. } else { 0. }))
            .collect();
        let net = row
            .iter()
            .map(|&p| vec![p, Point3::new(p.x(), 1., 0.)])
            .collect();
        let s = NurbsSurface::new(
            2,
            1,
            vec![0., 0., 0., 0.2, 0.3, 0.7, 0.8, 1., 1., 1.],
            vec![0., 0., 1., 1.],
            net,
            vec![vec![1.; 2]; 7],
        )
        .unwrap();
        assert!(boundary_span(&s, true, &row, [row[2], row[4]], 2, true).is_none());
    }
}
