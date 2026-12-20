//! Quadrature candidates from exact rational images of closed primitives.
//! The face integrator owns the actual trim and knot-span integration.

use remus_math::nurbs::NurbsSurface;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceId;
use remus_topology::wire::{OrientedEdge, Wire};
use std::f64::consts::FRAC_1_SQRT_2;

pub(super) fn area(topo: &Topology, id: FaceId, s: &NurbsSurface) -> Option<f64> {
    // Four rational quarter turns around the axis, times one (cap)
    // or four (ring) around the meridian. An affine map leaves the
    // tensor weights intact, even when the u rows reverse.
    let weight = |i: usize| {
        if i.is_multiple_of(2) {
            1.
        } else {
            FRAC_1_SQRT_2
        }
    };
    let p = s.control_points();
    if s.degree_u() != 2
        || s.degree_v() != 2
        || p.len() != 9
        || !matches!(p[0].len(), 3 | 9)
        || p[0] != p[8]
        || !s.weights().iter().enumerate().all(|(i, row)| {
            row.iter()
                .enumerate()
                .all(|(j, w)| w.to_bits() == (weight(i) * weight(j)).to_bits())
        })
    {
        return None;
    }
    let face = topo.face(id).ok()?;
    let wire = topo.wire(face.outer_wire()).ok()?;
    if !face.inner_wires().is_empty()
        || remus_topology::validation::validate_wire_closed(wire, topo).is_err()
        || wire.edges().iter().any(|oe| {
            topo.pcurve_oriented(oe.edge(), id, oe.is_forward())
                .is_some()
        })
    {
        return None;
    }
    match p[0].len() {
        9 if p.iter().all(|r| r[0] == r[8]) && paired_seams(topo, wire, s) => {}
        3 if remus_check::properties::face_integrator::nurbs_face_is_complete_cap(topo, id)
            .ok()? => {}
        _ => return None,
    }
    let area = remus_check::properties::face_cache::integrate_face_area_memoized(
        topo,
        id,
        super::super::MASS_PROPERTIES_GAUSS_ORDER,
    )
    .ok()?
    .abs();
    (area.is_finite() && area > 0.).then_some(area)
}

// make_torus uses the fundamental polygon a b a^-1 b^-1 at one vertex.
// A doubly periodic carrier alone says nothing about a trimmed face.
fn paired_seams(topo: &Topology, wire: &Wire, net: &NurbsSurface) -> bool {
    let [a, b, c, d] = wire.edges() else {
        return false;
    };
    let opposite = |x: &OrientedEdge, y: &OrientedEdge| {
        x.edge() == y.edge() && x.is_forward() != y.is_forward()
    };
    let (Ok(first), Ok(second)) = (topo.edge(a.edge()), topo.edge(b.edge())) else {
        return false;
    };
    a.edge() != b.edge()
        && opposite(a, c)
        && opposite(b, d)
        && first.start() == second.start()
        // Conversion maps the seam vertex separately from the control
        // net. Require both roundoff-scale agreement and vertex coverage.
        // A loose imported tolerance cannot authorize a shifted seam.
        && topo.vertex(first.start()).is_ok_and(|v| {
            let poles = net.control_points();
            let scale = poles.iter().flatten().fold(0.0_f64, |m, p| {
                m.max(p.x().abs()).max(p.y().abs()).max(p.z().abs())
            });
            let roundoff = (128. * f64::EPSILON) * scale;
            let limit = roundoff.min(v.tolerance()).min(remus_math::tolerance::Tolerance::new().linear);
            let d = v.point() - poles[0][0];
            d.x().hypot(d.y()).hypot(d.z()) <= limit
        })
        && [first, second]
            .iter()
            .all(|e| e.is_closed() && e.trim().is_none() && matches!(e.curve(), EdgeCurve::Line))
}
