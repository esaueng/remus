//! Close complete inner rims without intersecting or extending a NURBS.
//!
//! A graph over two world coordinates has one point over every point of
//! its rectangular footprint. The projected rim bounds the projection of
//! the filled patch, and the control hull bounds its remaining coordinate.
//! Reject even a possible contact with any other kept face. In particular
//! the general edge intrusion test alone would miss a bulge in the patch.

use remus_math::compact_sort::CollectBTreeSet;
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
        .collect_btree_set();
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

/// Represent a positive finite binary64 as an odd mantissa and a power
/// of two. The common exponent bias cancels in the cross products below.
fn dyadic(x: f64) -> (u128, u32) {
    let bits = x.to_bits();
    let exponent = (bits >> 52) as u32;
    let hidden = 1_u64 << 52;
    let mantissa = (bits & (hidden - 1)) | if exponent == 0 { 0 } else { hidden };
    let shift = mantissa.trailing_zeros();
    (u128::from(mantissa >> shift), exponent.max(1) + shift)
}

/// Rank one iff `w[i,j] w[0,0] = w[i,0] w[0,j]` everywhere. Two 53-bit
/// mantissas fit in 106 bits, so neither rounding nor exponent extremes
/// can turn coupled weights into a certificate.
fn separable(weights: &[Vec<f64>]) -> bool {
    if !weights.iter().flatten().all(|w| w.is_finite() && *w > 0.) {
        return false;
    }
    let product = |a: f64, b: f64| {
        let (m, e) = dyadic(a);
        let (n, f) = dyadic(b);
        (m * n, e + f)
    };
    let first = &weights[0];
    weights.iter().skip(1).all(|row| {
        row.iter()
            .zip(first)
            .skip(1)
            .all(|(&w, &v)| product(w, first[0]) == product(row[0], v))
    })
}

/// With separable positive weights the normalized tensor basis factors
/// into two rational bases. Each footprint coordinate depends on only
/// one parameter. Strictly ordered controls stay strictly monotone:
/// knot insertion to Bézier spans takes ordered convex combinations in
/// homogeneous coordinates, and the rational Bernstein derivative has
/// the sign of the pairwise control differences for positive weights.
/// This proves injectivity even inside the removed trim.
pub(super) fn graph(surface: &NurbsSurface) -> Option<([usize; 3], Aabb3)> {
    let hull = remus_geometry::bounds::surface::nurbs_surface_bounds(surface, None, None);
    if !hull.is_prunable() {
        return None;
    }
    let net = surface.control_points();
    // First-order evaluation scales every weight by the global maximum.
    // Refuse ill-conditioned nets where a local span can lose its entire
    // denominator or a control's contribution falls below unit roundoff.
    let scale = surface.max_weight();
    if !separable(surface.weights())
        || surface
            .weights()
            .iter()
            .flatten()
            .any(|w| w / scale <= f64::EPSILON)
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

#[cfg(test)]
mod tests {
    use super::separable;
    #[test]
    fn exact_rank_even_when_rounded_products_coincide() {
        for w in [f64::from_bits(4), 1., 1e250] {
            let mut weights = vec![vec![w, w], vec![w, w]];
            assert!(separable(&weights));
            weights[1][1] = w.next_up();
            assert!(!separable(&weights));
        }
        // (1 + ulp)^2 and 1 + 2 ulps round to the same binary64.
        let a = 1_f64.next_up();
        assert!(!separable(&[vec![a, 1.], vec![a.next_up(), a]]));
        assert!(separable(&[vec![1.5, 2.5], vec![4.5, 7.5]]));
    }
}
