//! Support of a triangulated planar solid when the carrier rank test
//! cannot distinguish a triangulation seam from a shallow dihedral.

use remus_math::compact_sort::CompactSort;
use remus_math::predicates::orient3d;
use remus_math::vec::{Point3, Vec3};
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::{SolidId, Topology, VertexId};

use super::{ROUNDING, magnitude, plane_offset, widen};

struct Facet {
    points: [Point3; 3],
    normal: Vec3,
}

impl Facet {
    fn coplanar(&self, other: &Self) -> bool {
        let [a, b, c] = self.points;
        // Normal agreement alone could discard a real, narrow fold.
        // Require exact coplanarity of the finite triangles as well.
        (self.normal - other.normal).length() <= ROUNDING
            && other.points.iter().all(|&p| orient3d(a, b, c, p) == 0.)
    }
}

struct Incident {
    vertex: VertexId,
    facet: usize,
    residual: f64,
}

/// Called only for a qualified, closed all-line shell. A triangle is
/// bounded by its three explicit segments. Its deviation from the stored
/// carrier is affine, so the largest absolute residual is at a vertex.
pub(super) fn upper(
    topo: &Topology,
    solid: SolidId,
    apex: Point3,
    n: Vec3,
    envelope: f64,
) -> Option<f64> {
    let mut facets = Vec::new();
    let mut uses = Vec::new();
    for id in solid_faces(topo, solid).ok()? {
        let face = topo.face(id).ok()?;
        let FaceSurface::Plane { normal, d } = *face.surface() else {
            return None;
        };
        let [a, b, c] = topo.wire(face.outer_wire()).ok()?.edges() else {
            return None;
        };
        let mut points = [apex; 3];
        for (p, oe) in points.iter_mut().zip([a, b, c]) {
            let edge = topo.edge(oe.edge()).ok()?;
            let vertex = if oe.is_forward() {
                edge.start()
            } else {
                edge.end()
            };
            *p = topo.vertex(vertex).ok()?.point();
            // Keep exact orientation's degree-three products, including
            // their low parts, clear of overflow and underflow.
            if !p
                .0
                .iter()
                .all(|x| *x == 0. || (1e-60..=1e60).contains(&x.abs()))
            {
                return None;
            }
            let residual = plane_offset(normal, d, *p)?;
            if residual > ROUNDING * (magnitude(*p) + d.abs()) + f64::MIN_POSITIVE {
                return None;
            }
            uses.push(Incident {
                vertex,
                facet: facets.len(),
                residual,
            });
        }
        let [p, q, r] = points;
        // A degenerate triangle would give a zero orientation against
        // every point. Require an area resolved beyond cross-product
        // rounding before using the triangle as a plane.
        let (u, v) = (q - p, r - p);
        let area = u.cross(v);
        if area.length() <= ROUNDING * u.length() * v.length()
            || (normal - area.normalize().ok()?).length() > ROUNDING
        {
            return None;
        }
        facets.push(Facet {
            points,
            normal: normal.normalize().ok()?,
        });
    }

    uses.compact_sort_by(|a, b| a.vertex.cmp(&b.vertex));
    let mut upper = f64::NEG_INFINITY;
    for group in uses.chunk_by(|a, b| a.vertex == b.vertex) {
        let p = topo.vertex(group[0].vertex).ok()?.point();
        let charge = corner_charge(group, &facets, n, envelope)?;
        let projected = n.dot(p - apex) + charge;
        if !projected.is_finite() {
            return None;
        }
        upper = upper.max(projected);
    }
    upper.is_finite().then_some(upper)
}

/// Require exactly three independent geometric planes at each corner.
/// A diagonal inside one plane is a trim, not another plane constraint.
/// Keep *every* stored carrier as a possible representative of its plane.
fn corner_charge(group: &[Incident], facets: &[Facet], n: Vec3, envelope: f64) -> Option<f64> {
    if group.len() > 24 {
        return None;
    }
    let mut planes: [Vec<&Incident>; 3] = Default::default();
    for incident in group {
        let facet = &facets[incident.facet];
        let plane = planes.iter_mut().find(|plane| {
            plane
                .first()
                .is_none_or(|first| facet.coplanar(&facets[first.facet]))
        })?;
        plane.push(incident);
    }
    if planes.iter().any(Vec::is_empty) {
        return None;
    }
    let mut charge = 0.;
    for a in &planes[0] {
        for b in &planes[1] {
            for c in &planes[2] {
                let [u, v, w] = [a, b, c].map(|i| facets[i.facet].normal);
                // As in plane_junctions, bound displacement by Cramer's
                // rule. The triple bound also covers each pair since
                // |u.(v x w)| <= |v x w| for unit normals.
                let lower = u.dot(v.cross(w)).abs() - 128. * f64::EPSILON;
                if lower <= 0. {
                    return None;
                }
                let bound = (a.residual + b.residual + c.residual) * (1. + ROUNDING) / lower;
                if !bound.is_finite() || bound > envelope {
                    return None;
                }
                // A coordinate carrier pins this component of the
                // junction. Otherwise keep the full displacement.
                let projected = [a, b, c]
                    .into_iter()
                    .find(|i| facets[i.facet].normal == n)
                    .map_or(bound, |i| i.residual);
                widen(&mut charge, projected)?;
            }
        }
    }
    Some(charge)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::primitives::make_convex_hull;
    use remus_topology::explorer::solid_vertices;

    #[test]
    fn a_one_step_fold_is_not_a_triangulation_seam() {
        let mut t = Topology::new();
        let points: Vec<_> = [(6., -6.), (6., 6.), (-6., 6.), (-6., -6.)]
            .into_iter()
            .flat_map(|(x, y)| [Point3::new(x, y, 0.), Point3::new(1.5 * x, 1.5 * y, -2.)])
            .collect();
        let solid = make_convex_hull(&mut t, &points).unwrap();
        let n = Vec3::new(0., 0., 1.);
        let read = |t: &Topology| upper(t, solid, Point3::new(0., 0., 0.), n, 1e-9);
        assert!(read(&t).unwrap() < 1e-15);
        let id = solid_vertices(&t, solid)
            .unwrap()
            .into_iter()
            .find(|&v| t.vertex(v).unwrap().point() == points[0])
            .unwrap();
        // The two side triangles now have distinct supporting planes
        // even though the normals and trim residuals still agree to rounding.
        let mut p = points[0];
        p.0[0] = p.x().next_up();
        t.vertex_mut(id).unwrap().set_point(p);
        assert!(read(&t).is_none());
        t.vertex_mut(id).unwrap().set_point(points[0]);
        let top = solid_faces(&t,solid).unwrap().into_iter().find(|&f| {
            matches!(t.face(f).unwrap().surface(), FaceSurface::Plane{normal,..} if *normal==n)
        }).unwrap();
        // Keeping the points coplanar does not excuse a displaced carrier.
        t.face_mut(top).unwrap().set_surface(FaceSurface::Plane {
            normal: n,
            d: 1e-10,
        });
        assert!(read(&t).is_none());
    }
}
