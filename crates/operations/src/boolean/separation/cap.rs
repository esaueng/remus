//! Projected support of a closed polygonal shell. A side
//! diagonal can be a genuine fold. No two side planes are identified.

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;
use remus_topology::validation::validate_shell_closed;
use remus_topology::{SolidId, Topology};

use super::{ROUNDING, magnitude, plane_offset};

/// Every linear edge interpolates between its endpoint heights. Every
/// bounded planar face reaches its maximum on its boundary, even on a
/// concave wire. Thus the maximum over the entire closed solid is at a
/// vertex. Require a cap perpendicular to the tested axis at *every*
/// vertex, with the whole cap wire at one stored height. That coordinate
/// is fixed by the cap equation independently of the angle between the
/// adjoining sides. Charge every incident cap's measured residual. This
/// argument uses no extrapolated side intersection or convexity.
pub(in crate::boolean) fn upper(
    topo: &Topology,
    solid: SolidId,
    apex: Point3,
    n: Vec3,
    envelope: f64,
) -> Option<f64> {
    projected_upper(topo, solid, apex, n, envelope, None)
}

/// For an oblique support there need not be a level cap at every
/// vertex. Bound the full displacement of every pair and triple of
/// incident planes instead. Decline unresolved junctions.
pub(in crate::boolean) fn oblique_upper(
    topo: &Topology,
    solid: SolidId,
    apex: Point3,
    n: Vec3,
    envelope: f64,
) -> Option<f64> {
    let bound = super::planar_deviation(topo, solid)?;
    if bound > envelope {
        return None;
    }
    projected_upper(topo, solid, apex, n, envelope, Some(bound))
}

fn projected_upper(
    topo: &Topology,
    solid: SolidId,
    apex: Point3,
    n: Vec3,
    envelope: f64,
    displacement: Option<f64>,
) -> Option<f64> {
    let body = topo.solid(solid).ok()?;
    let shell = topo.shell(body.outer_shell()).ok()?;
    if !body.inner_shells().is_empty() || shell.faces().len() < 4 {
        return None;
    }
    validate_shell_closed(shell, topo).ok()?;
    let mut corners = Vec::new();
    let mut edges = Vec::new();
    for &id in shell.faces() {
        let face = topo.face(id).ok()?;
        let FaceSurface::Plane { normal, d } = *face.surface() else {
            return None;
        };
        let wire = topo.wire(face.outer_wire()).ok()?;
        if !face.inner_wires().is_empty()
            || wire.edges().len() < 3
            || (normal.length_squared() - 1.).abs() > ROUNDING
        {
            return None;
        }
        let cap = displacement.is_none() && normal.cross(n).0.iter().all(|&x| x == 0.);
        let mut first = None;
        let mut last = None;
        let mut area = Vec3::new(0., 0., 0.);
        let mut scale = 0.;
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge()).ok()?;
            if !matches!(edge.curve(), EdgeCurve::Line) {
                return None;
            }
            let (a, b) = if oe.is_forward() {
                (edge.start(), edge.end())
            } else {
                (edge.end(), edge.start())
            };
            if last.is_some_and(|v| a != v) || a == b {
                return None;
            }
            // The wire winds with the carrier. A cut can reverse the
            // face without changing the wire. Compare solid uses.
            edges.push((oe.edge(), oe.is_forward() != face.is_reversed(), id));
            last = Some(b);
            let p = topo.vertex(a).ok()?.point();
            let q = topo.vertex(b).ok()?.point();
            let (_, o) = *first.get_or_insert((a, p));
            if p == q || (cap && n.dot(p - o) != 0.) {
                return None;
            }
            // A plane residual on a straight boundary reaches its
            // largest magnitude at one of the stored vertices.
            let residual = plane_offset(normal, d, p)?;
            if residual > envelope
                || residual > ROUNDING * (magnitude(p) + d.abs()) + f64::MIN_POSITIVE
            {
                return None;
            }
            corners.push((a, cap.then_some(residual)));
            area += (p - o).cross(q - o);
            scale += (p - o).length() * (q - o).length();
        }
        if last != Some(first?.0)
            || !scale.is_finite()
            || !super::above(area.dot(normal), ROUNDING * scale)
            || (normal - area.normalize().ok()?).length() > ROUNDING
        {
            return None;
        }
    }
    // Two distinct faces, with opposite uses and exact vertex closure.
    edges.compact_sort_by(|a, b| a.0.cmp(&b.0));
    for pair in edges.chunks_exact(2) {
        if pair[0].0 != pair[1].0 || pair[0].1 == pair[1].1 || pair[0].2 == pair[1].2 {
            return None;
        }
    }
    corners.compact_sort_by(|a, b| a.0.cmp(&b.0));
    let mut upper = f64::NEG_INFINITY;
    for group in corners.chunk_by(|a, b| a.0 == b.0) {
        let delta = topo.vertex(group[0].0).ok()?.point() - apex;
        let charge = if let Some(bound) = displacement {
            // Each projected term undergoes one subtraction, one
            // multiplication and at most two additions. Charge their
            // absolute sum so cancellation cannot hide a raised corner.
            let scale =
                n.0.iter()
                    .zip(delta.0)
                    .map(|(a, b)| (a * b).abs())
                    .sum::<f64>();
            bound * (1. + ROUNDING) + 4. * f64::EPSILON * scale
        } else {
            group.iter().filter_map(|c| c.1).reduce(f64::max)?
        };
        let projected = n.dot(delta) + charge;
        if !projected.is_finite() {
            return None;
        }
        upper = upper.max(projected);
    }
    upper.is_finite().then_some(upper)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::primitives::make_box;
    use remus_topology::explorer::{solid_faces, solid_vertices};

    #[test]
    fn a_cap_requires_level_edges_and_a_matching_carrier() {
        let mut t = Topology::new();
        let solid = make_box(&mut t, 2., 3., 4.).unwrap();
        let n = Vec3::new(0., 0., 1.);
        let p = Point3::new(0., 0., 4.);
        let read = |t: &Topology| upper(t, solid, p, n, 1e-9);
        assert!(read(&t).unwrap() < 1e-15);
        let v = solid_vertices(&t, solid)
            .unwrap()
            .into_iter()
            .find(|&v| t.vertex(v).unwrap().point() == p)
            .unwrap();
        t.vertex_mut(v)
            .unwrap()
            .set_point(Point3::new(0., 0., 4_f64.next_up()));
        assert!(read(&t).is_none());
        t.vertex_mut(v).unwrap().set_point(p);
        let top = solid_faces(&t,solid).unwrap().into_iter().find(|&f| {
            matches!(t.face(f).unwrap().surface(), FaceSurface::Plane{normal,..} if *normal==n)
        }).unwrap();
        t.face_mut(top).unwrap().set_surface(FaceSurface::Plane {
            normal: n,
            d: 4. + 1e-10,
        });
        assert!(read(&t).is_none());
    }
}
