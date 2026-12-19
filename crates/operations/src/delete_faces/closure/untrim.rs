//! Close complete inner rims without intersecting or extending a NURBS.
//!
//! A graph over two world coordinates has one point over every point of
//! its rectangular footprint. The projected rim bounds the projection of
//! the filled patch, and the control hull bounds its remaining coordinate.
//! Reject even a possible contact with any other kept face. In particular
//! the general edge intrusion test alone would miss a bulge in the patch.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::{aabb::Aabb3, nurbs::surface::NurbsSurface, tolerance::Tolerance};
use remus_topology::{
    Topology,
    edge::EdgeId,
    face::{FaceId, FaceSurface},
    solid::SolidId,
    wire::WireId,
};

use super::{Analysis, TrimEdit, WoundEdge, unsupported};
use crate::{OperationsError, delete_faces::checks};

/// A fallback must never silently expose an unqualified spline patch.
pub(in crate::delete_faces) fn requires_certified_trim(
    topo: &Topology,
    solid: SolidId,
    selected: &BTreeSet<FaceId>,
) -> Result<bool, OperationsError> {
    let mut cut = BTreeSet::new();
    for &face in selected {
        cut.extend(remus_topology::explorer::face_edges(topo, face)?);
    }
    let mut outer = Vec::new();
    for &face in topo.shell(topo.solid(solid)?.outer_shell())?.faces() {
        let data = topo.face(face)?;
        if selected.contains(&face) {
            continue;
        }
        if topo
            .wire(data.outer_wire())?
            .edges()
            .iter()
            .any(|oe| cut.contains(&oe.edge()))
        {
            outer.push(data);
        }
        if !matches!(data.surface(), FaceSurface::Nurbs(_)) {
            continue;
        }
        for &wire in data.inner_wires() {
            if topo
                .wire(wire)?
                .edges()
                .iter()
                .all(|oe| cut.contains(&oe.edge()))
            {
                return Ok(true);
            }
        }
    }
    // A notch interrupts an existing seam. Do not block specialised
    // routes on unrelated selections merely because they touch a spline.
    let [a, b] = outer.as_slice() else {
        return Ok(false);
    };
    if !matches!(
        (a.surface(), b.surface()),
        (FaceSurface::Nurbs(_), FaceSurface::Plane { .. })
            | (FaceSurface::Plane { .. }, FaceSurface::Nurbs(_))
    ) {
        return Ok(false);
    }
    let kept: BTreeSet<_> = topo
        .wire(a.outer_wire())?
        .edges()
        .iter()
        .map(remus_topology::OrientedEdge::edge)
        .filter(|e| !cut.contains(e))
        .collect();
    Ok(topo
        .wire(b.outer_wire())?
        .edges()
        .iter()
        .filter(|oe| kept.contains(&oe.edge()))
        .count()
        >= 2)
}

pub(super) fn analyse(
    topo: &Topology,
    outer_faces: Vec<FaceId>,
    selected: &BTreeSet<FaceId>,
    wounds: &[WoundEdge],
) -> Result<Analysis, OperationsError> {
    let mut rims: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
    for wound in wounds {
        rims.entry(wound.kept).or_default().insert(wound.edge);
    }
    let mut untrim = BTreeMap::new();
    for (face, mut edges) in rims {
        let data = topo.face(face)?;
        let refuse = |why: &str| unsupported(face, data.surface().type_tag(), why);
        let mut omit = BTreeSet::new();
        for (i, &wire) in data.inner_wires().iter().enumerate() {
            let uses = topo.wire(wire)?.edges();
            if !uses.iter().any(|oe| edges.contains(&oe.edge())) {
                continue;
            }
            if !uses.iter().all(|oe| edges.remove(&oe.edge())) {
                return Err(refuse("the selection covers only part of an inner rim"));
            }
            omit.insert(i);
            let rim = wire_box(topo, wire)?
                .ok_or_else(|| refuse("an inner rim has no certain bounds"))?;
            let patch = match data.surface() {
                FaceSurface::Plane { .. } => rim,
                FaceSurface::Nurbs(surface) => patch_box(surface, rim)
                    .ok_or_else(|| refuse("the rim is not strictly inside a proven NURBS graph"))?,
                FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => {
                    return Err(refuse("a NURBS untrim requires planar or graph neighbours"));
                }
            };
            let reach = patch.expanded(Tolerance::new().linear);
            for &other in &outer_faces {
                if other == face || selected.contains(&other) {
                    continue;
                }
                if checks::sure_box(topo, other)?.is_none_or(|b| reach.intersects(b)) {
                    return Err(refuse(&format!(
                        "the restored patch may meet kept face {}",
                        other.index()
                    )));
                }
            }
        }
        if !edges.is_empty() {
            return Err(refuse(
                "the selection would change an outer wire beside a NURBS face",
            ));
        }
        untrim.insert(face, TrimEdit::RemoveInner(omit));
    }
    // No kept edge, vertex or outer wire changes. The ordinary builder
    // copies the survivors and records their exact source identities.
    Ok(Analysis {
        outer_faces,
        untrim,
        touched: BTreeSet::new(),
        nodes: Vec::new(),
        node_of: BTreeMap::new(),
        edges: Vec::new(),
        kept_edge: BTreeMap::new(),
        wound_edge: wounds.iter().map(|w| (w.edge, None)).collect(),
        groups: Vec::new(),
    })
}

fn wire_box(topo: &Topology, wire: WireId) -> Result<Option<Aabb3>, OperationsError> {
    let mut bounds: Option<Aabb3> = None;
    for oe in topo.wire(wire)?.edges() {
        let bound = remus_check::distance::face_bounds::edge_span_bound(topo, oe.edge())?;
        if !bound.is_prunable() {
            return Ok(None);
        }
        let span = bound.aabb();
        bounds = Some(bounds.map_or(span, |b| b.union(span)));
    }
    Ok(bounds)
}

/// Require clamped ends, a continuous spline and no backwards knot steps.
fn continuous(knots: &[f64], degree: usize) -> bool {
    let end = knots.len() - degree - 1;
    degree > 0
        && knots.iter().all(|k| k.is_finite())
        && knots.windows(2).all(|pair| pair[0] <= pair[1])
        && knots[0].to_bits() == knots[degree].to_bits()
        && knots[end].to_bits() == knots[knots.len() - 1].to_bits()
        && (1..end).all(|i| knots[i] < knots[i + degree])
}

/// With equal positive weights the tensor basis separates. A coordinate
/// constant across each row and strictly monotone down the rows is a
/// strictly monotone function of u alone (its derivative control values
/// all have the same strict sign). Likewise for columns and v. This proves
/// injectivity even over the part of the surface hidden by the trim.
pub(super) fn graph(surface: &NurbsSurface) -> Option<([usize; 3], Aabb3)> {
    let hull = remus_geometry::bounds::surface::nurbs_surface_bounds(surface, None, None);
    if !hull.is_prunable() {
        return None;
    }
    let net = surface.control_points();
    let weights = surface.weights();
    let w = weights[0][0];
    if !w.is_finite()
        || w <= 0.
        || !weights.iter().flatten().all(|v| v.to_bits() == w.to_bits())
        || !continuous(surface.knots_u(), surface.degree_u())
        || !continuous(surface.knots_v(), surface.degree_v())
    {
        return None;
    }
    let bounds = hull.aabb();
    let axis = |rows: bool| {
        (0..3).find(|&a| {
            let value = |k: usize| if rows { net[k][0].0[a] } else { net[0][k].0[a] };
            let count = if rows { net.len() } else { net[0].len() };
            let increasing = value(0) < value(count - 1);
            (1..count).all(|i| {
                if increasing {
                    value(i - 1) < value(i)
                } else {
                    value(i - 1) > value(i)
                }
            }) && net.iter().enumerate().all(|(i, row)| {
                row.iter()
                    .enumerate()
                    .all(|(j, p)| p.0[a].to_bits() == value(if rows { i } else { j }).to_bits())
            })
        })
    };
    let (u, v) = (axis(true)?, axis(false)?);
    let height = (0..3).find(|&a| a != u && a != v)?;
    Some(([u, v, height], bounds))
}

fn patch_box(surface: &NurbsSurface, mut rim: Aabb3) -> Option<Aabb3> {
    let ([u, v, height], bounds) = graph(surface)?;
    let expanded = rim.expanded(Tolerance::new().linear);
    for a in [u, v] {
        if expanded.min.0[a] <= bounds.min.0[a] || expanded.max.0[a] >= bounds.max.0[a] {
            return None;
        }
    }
    rim.min.0[height] = bounds.min.0[height];
    rim.max.0[height] = bounds.max.0[height];
    Some(rim)
}
