//! Partition the intersection line at every trim event. Testing the open
//! intervals also handles concavities, vertex hits and holes without
//! treating a tangent event as a parity change.

use remus_topology::edge::EdgeId;

use super::{
    BOTH, BTreeMap, CompactSort, Cut, EdgeCurve, Face, Limits, LoopOutline, Point3, Result, Span,
    Tolerance, Topology, Vec3, coincident_points, side, unsupported,
};

impl Cut {
    pub(super) fn planar(
        &self,
        topo: &Topology,
        face: &Face,
        normal: Vec3,
        limits: &mut Limits,
        on_plane: &mut BTreeMap<EdgeId, u8>,
        support: &super::BTreeSet<remus_topology::vertex::VertexId>,
    ) -> Result<()> {
        let tol = Tolerance::new();
        let axis = normal.cross(self.normal);
        // A coplanar patch has no transverse trace. Its incident walls
        // supply the two limiting outlines, including any hole rims.
        if axis.length() <= 32.0 * f64::EPSILON {
            return Ok(());
        }
        if axis.length() <= tol.angular {
            return Err(unsupported("unresolved near-parallel planar cut"));
        }
        let direction = axis.normalize()?;
        let mut events = Vec::new();
        let mut coincident = Vec::new();
        let mut trims = Vec::new();
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            if !wire.is_closed() || wire.edges().is_empty() {
                return Err(unsupported("open planar trim"));
            }
            let trim = LoopOutline::of(topo, wid, normal);
            let signed = trim.signed_area(normal);
            if !signed.is_finite() || signed == 0.0 {
                return Err(unsupported("degenerate planar trim"));
            }
            let inward = if wid == face.outer_wire() {
                signed.signum()
            } else {
                -signed.signum()
            };
            let mut lower_vertices = Vec::new();
            for (i, oe) in wire.edges().iter().enumerate() {
                let edge = topo.edge(oe.edge())?;
                let next = wire.edges()[(i + 1) % wire.edges().len()];
                if oe.oriented_end(edge) != next.oriented_start(topo.edge(next.edge())?) {
                    return Err(unsupported("disconnected planar trim"));
                }
                let a = topo.vertex(edge.start())?.point();
                let b = topo.vertex(edge.end())?.point();
                let (ha, hb) = (self.planar_height(a)?, self.planar_height(b)?);
                if !ha.is_finite() || !hb.is_finite() {
                    return Err(unsupported("nonfinite planar trim"));
                }
                let (on_a, on_b) = (
                    support.contains(&edge.start()) || ha == 0.,
                    support.contains(&edge.end()) || hb == 0.,
                );
                // Count a shared vertex once, at the outgoing use. A full
                // conic's seam is already covered by its analytic roots.
                if edge.start() != edge.end() {
                    if oe.is_forward() && on_a {
                        events.push(a);
                    } else if !oe.is_forward() && on_b {
                        events.push(b);
                    }
                }
                match edge.curve() {
                    EdgeCurve::Line => {
                        if on_a && on_b {
                            let along = if oe.is_forward() { b - a } else { a - b };
                            let h = normal.cross(along).dot(self.normal) * inward;
                            if h == 0.0 {
                                return Err(unsupported("ambiguous in-plane edge"));
                            }
                            // Two incident walls on the same side cancel
                            // (line contact). Opposite sides give a crossing.
                            *on_plane.entry(oe.edge()).or_default() ^= side(h);
                            coincident.push((a, b));
                        } else if !on_a && !on_b && ha.signum() != hb.signum() {
                            events.push(a + (b - a) * (ha / (ha - hb)));
                        }
                    }
                    EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => {
                        let (lo, hi) =
                            crate::authoritative_edge_domain(edge, "planar section trim")?;
                        if (edge.curve().evaluate_with_endpoints(lo, a, b) - a).length()
                            > tol.linear
                            || (edge.curve().evaluate_with_endpoints(hi, a, b) - b).length()
                                > tol.linear
                        {
                            return Err(unsupported("conic trim endpoints disagree"));
                        }
                        // holds() includes the lower parameter. On an open
                        // arc its vertex already has an outgoing use.
                        let (t, p, h) = if lo < hi { (lo, a, ha) } else { (hi, b, hb) };
                        lower_vertices
                            .push((edge.start() != edge.end() && h == 0.).then_some((t, p)));
                    }
                    EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                        return Err(unsupported("unqualified planar trim curve"));
                    }
                }
            }
            for (arc, lower) in trim.arcs.iter().zip(lower_vertices) {
                let x = arc.major.dot(self.normal);
                let y = arc.minor.dot(self.normal);
                let amplitude = x.hypot(y);
                if !amplitude.is_finite() || amplitude == 0.0 {
                    return Err(unsupported("unresolved conic crossing"));
                }
                let ratio = -self.height(arc.center) / amplitude;
                if ratio.abs() <= 1.0 {
                    let phase = y.atan2(x);
                    let half = ratio.acos();
                    for t in [phase - half, phase + half] {
                        if arc.holds(t) {
                            let p = arc.at(t);
                            // Suppress only the same root at the same vertex.
                            // A nearby interior crossing still counts.
                            if !lower.is_some_and(|(start, vertex)| {
                                p == vertex && (t - start) % super::TAU == 0.
                            }) {
                                events.push(p);
                            }
                        }
                        // At either extreme the two parameters name one tangent.
                        if ratio.abs() >= 1.0 {
                            break;
                        }
                    }
                }
            }
            trims.push(trim);
        }
        let Some(&reference) = events.first() else {
            return Ok(());
        };
        let along = |p: Point3| (p - reference).dot(direction);
        events.compact_sort_by(|a, b| along(*a).total_cmp(&along(*b)));
        for pair in events.windows(2) {
            // Distinct crossings can bound a positive-area corner even
            // when the endpoint matcher cannot separate them.
            if coincident_points(pair[0], pair[1], tol.linear) {
                return Err(unsupported("unresolved planar section events"));
            }
            let span = Span::line(pair[0], pair[1]);
            let p = span.middle();
            if coincident
                .iter()
                .any(|&(a, b)| (along(a) - along(p)) * (along(b) - along(p)) <= 0.0)
            {
                continue;
            }
            if trims.iter().filter(|trim| trim.contains(p, normal)).count() % 2 == 1 {
                limits.push(span, BOTH);
            }
        }
        Ok(())
    }
}
