//! A planar face re-partitioned as a certified arrangement in its own frame.
//!
//! The established planar paths weave sections into the boundary with a
//! greedy wire walker and dedicated hole integration. A section bridging the
//! outer boundary and a hole (an annular cap crossed by two arcs of a
//! plane × torus oval, OpenZCAD issue 1242) comes out of that weave as an
//! out-and-back spur, or not at all, and the face stays whole. Such a result
//! is never a partition, so the caller asks for this one instead.
//!
//! The face's own wires (outer and holes; lines and circles only) are split
//! exactly at the section endpoints lying on them, the sections are taken
//! whole, and [`super::chart_arrangement`] certifies and traces the
//! arrangement. A face is admitted when its wires are lines and circles and
//! its sections lines or supported exact curves; outside that the splitter reports
//! [`ChartSplit::Unsupported`]. An admitted face whose certificate fails
//! reports [`ChartSplit::Uncertified`]: the caller keeps its established
//! result and counts it for the operation's gate.

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point2, Point3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};

use super::super::plane_frame::PlaneFrame;
use super::super::split_types::{SectionEdge, SplitSubFace};
use super::chart_arrangement::ChartSplit;
use super::chart_arrangement::{
    Authority, FaceChart, GraphEdge, Node, Piece, interior_clearance, node_for, signed_area,
    trace_subfaces,
};
use super::chart_certificate::{CertConfig, ChartMap, exact_curve_supported};
use crate::ds::Rank;

/// Decline with the reason's source line in the debug log.
macro_rules! decline {
    () => {{
        log::debug!("plane_chart: declined at line {}", line!());
        return None;
    }};
}

/// Samples per curved boundary edge and per section polyline.
const CURVE_SAMPLES: usize = 128;

struct BoundaryEdge {
    curve: EdgeCurve,
    /// Native parameters at the traversal start and end.
    t_start: f64,
    t_end: f64,
    native_start: Point3,
    native_end: Point3,
    start: Point3,
    end: Point3,
    source: usize,
}

impl BoundaryEdge {
    fn at(&self, t: f64) -> Point3 {
        self.curve
            .evaluate_with_endpoints(t, self.native_start, self.native_end)
    }
}

/// Traversal parameter of `p` on a boundary edge, when it lies on it
/// strictly between its ends.
fn parameter_on(edge: &BoundaryEdge, p: Point3, merge: f64) -> Option<f64> {
    let (ta, tb) = (edge.t_start, edge.t_end);
    let t = match &edge.curve {
        EdgeCurve::Line => {
            let d = edge.native_end - edge.native_start;
            let len2 = d.length_squared();
            if len2 <= 0.0 {
                return None;
            }
            (p - edge.native_start).dot(d) / len2
        }
        EdgeCurve::Circle(circle) => {
            let raw = circle.project(p);
            let (lo, hi) = (ta.min(tb), ta.max(tb));
            raw + std::f64::consts::TAU * ((0.5 * (lo + hi) - raw) / std::f64::consts::TAU).round()
        }
        EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return None,
    };
    let f = (t - ta) / (tb - ta);
    if !(f > 1e-9 && f < 1.0 - 1e-9) {
        return None;
    }
    ((edge.at(t) - p).length() <= merge).then_some(t)
}

/// Re-partition a planar face by its sections.
pub(super) fn split_plane_face_by_chart(
    topo: &Topology,
    face_id: FaceId,
    sections: &[SectionEdge],
    rank: Rank,
    tol: f64,
) -> ChartSplit {
    let Ok(face) = topo.face(face_id) else {
        return ChartSplit::Unsupported;
    };
    let admitted = matches!(face.surface(), FaceSurface::Plane { .. })
        && !sections.is_empty()
        && sections
            .iter()
            .all(|s| matches!(s.curve_3d, EdgeCurve::Line) || exact_curve_supported(&s.curve_3d))
        && std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .all(|wid| {
                topo.wire(wid).is_ok_and(|w| {
                    w.edges().iter().all(|oe| {
                        topo.edge(oe.edge()).is_ok_and(|e| {
                            matches!(e.curve(), EdgeCurve::Line | EdgeCurve::Circle(_))
                        })
                    })
                })
            });
    if !admitted {
        return ChartSplit::Unsupported;
    }
    // The same straight section twice: no refinement of the two enclosures
    // separates them, so the certificate would bisect them until it ran out
    // of spans (0.3 s or more a face) and fail. That failure is the widened
    // family's, which leaves the face its established result
    // ([`ChartSplit::widened`]): give that answer without the bisection.
    if straight_section_repeated(sections, tol) {
        return ChartSplit::Unsupported;
    }
    // Admitted: from here on a decline is a failed certificate.
    // A straight section widens the family (see [`ChartSplit::widened`]).
    let parts = partition_admitted(topo, face_id, sections, rank, tol);
    if sections
        .iter()
        .any(|s| matches!(s.curve_3d, EdgeCurve::Line))
    {
        ChartSplit::widened(parts)
    } else {
        ChartSplit::admitted(parts)
    }
}

/// Whether two straight sections are one segment: each end of one within
/// `tol` of an end of the other, in either order, and longer than `tol`.
/// Only ends that already coincide are compared: sections that merely
/// overlap along a line can still certify once their ends are welded onto
/// the boundary (review of #2180).
fn straight_section_repeated(sections: &[SectionEdge], tol: f64) -> bool {
    let lines: Vec<(Point3, Point3)> = sections
        .iter()
        .filter(|s| matches!(s.curve_3d, EdgeCurve::Line))
        .map(|s| (s.start, s.end))
        .collect();
    let near = |p: Point3, q: Point3| (p - q).length() <= tol;
    lines.iter().enumerate().any(|(i, &(a, b))| {
        !near(a, b)
            && lines[i + 1..]
                .iter()
                .any(|&(c, d)| (near(a, c) && near(b, d)) || (near(a, d) && near(b, c)))
    })
}

/// The certified partition of an admitted planar face, or `None`.
#[allow(clippy::too_many_lines)]
fn partition_admitted(
    topo: &Topology,
    face_id: FaceId,
    sections: &[SectionEdge],
    rank: Rank,
    tol: f64,
) -> Option<Vec<SplitSubFace>> {
    let face = topo.face(face_id).ok()?;
    let surface = face.surface().clone();
    let FaceSurface::Plane { normal, d } = &surface else {
        return None;
    };
    if sections.is_empty() {
        return None;
    }
    let reversed = face.is_reversed();
    let origin = Point3::new(normal.x() * d, normal.y() * d, normal.z() * d);
    let frame = PlaneFrame::from_normal_and_point(*normal, origin);
    let merge = (tol * 10.0).max(1e-6);

    // The face's wires, in traversal order, with their chart polygons.
    let mut wires: Vec<Vec<BoundaryEdge>> = Vec::new();
    for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let wire = topo.wire(wid).ok()?;
        let mut out = Vec::with_capacity(wire.edges().len());
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge()).ok()?;
            if !matches!(edge.curve(), EdgeCurve::Line | EdgeCurve::Circle(_)) {
                decline!();
            }
            let ns = topo.vertex(edge.start()).ok()?.point();
            let ne = topo.vertex(edge.end()).ok()?.point();
            let (d0, d1) = match edge.curve() {
                EdgeCurve::Line => (0.0, 1.0),
                EdgeCurve::Circle(_)
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => edge.strict_domain().ok()?,
            };
            let (t_start, t_end, start, end) = if oe.is_forward() {
                (d0, d1, ns, ne)
            } else {
                (d1, d0, ne, ns)
            };
            out.push(BoundaryEdge {
                curve: edge.curve().clone(),
                t_start,
                t_end,
                native_start: ns,
                native_end: ne,
                start,
                end,
                source: oe.edge().index(),
            });
        }
        wires.push(out);
    }
    let sample = |e: &BoundaryEdge| -> Vec<Point2> {
        let n = if matches!(e.curve, EdgeCurve::Line) {
            8
        } else {
            CURVE_SAMPLES
        };
        (0..=n)
            .map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let f = k as f64 / n as f64;
                frame.project(e.at(e.t_start + (e.t_end - e.t_start) * f))
            })
            .collect()
    };
    let polygons: Vec<Vec<Point2>> = wires
        .iter()
        .map(|w| {
            let mut poly = Vec::new();
            for e in w {
                let s = sample(e);
                poly.extend_from_slice(&s[..s.len() - 1]);
            }
            poly
        })
        .collect();
    let outer_area = signed_area(&polygons[0]);
    if outer_area == 0.0 {
        decline!();
    }
    let orientation = outer_area.signum();

    // Nodes: boundary vertices, then section endpoints.
    let mut nodes: Vec<Node> = Vec::new();
    for e in wires.iter().flatten() {
        node_for(
            &mut nodes,
            frame.project(e.start),
            e.start,
            Authority::Boundary,
            merge,
            f64::MAX,
        );
        node_for(
            &mut nodes,
            frame.project(e.end),
            e.end,
            Authority::Boundary,
            merge,
            f64::MAX,
        );
    }
    let mut section_ends = Vec::with_capacity(sections.len());
    for s in sections {
        let a = node_for(
            &mut nodes,
            frame.project(s.start),
            s.start,
            Authority::SectionEnd,
            merge,
            f64::MAX,
        );
        let b = node_for(
            &mut nodes,
            frame.project(s.end),
            s.end,
            Authority::SectionEnd,
            merge,
            f64::MAX,
        );
        section_ends.push((a, b));
    }

    let mut edges: Vec<GraphEdge> = Vec::new();
    // Boundary edges split at the nodes lying on them.
    for e in wires.iter().flatten() {
        let a = node_for(
            &mut nodes,
            frame.project(e.start),
            e.start,
            Authority::Boundary,
            merge,
            f64::MAX,
        );
        let b = node_for(
            &mut nodes,
            frame.project(e.end),
            e.end,
            Authority::Boundary,
            merge,
            f64::MAX,
        );
        let mut cuts: Vec<(f64, usize)> = nodes
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != a && i != b)
            .filter_map(|(i, n)| parameter_on(e, n.p3, merge).map(|t| (t, i)))
            .collect();
        let frac = |t: f64| (t - e.t_start) / (e.t_end - e.t_start);
        cuts.compact_sort_by(|x, y| frac(x.0).total_cmp(&frac(y.0)));
        let mut chain = vec![(e.t_start, a)];
        chain.extend(cuts);
        chain.push((e.t_end, b));
        for w in chain.windows(2) {
            let ((ta, na), (tb, nb)) = (w[0], w[1]);
            if na == nb {
                decline!();
            }
            let piece_edge = BoundaryEdge {
                curve: e.curve.clone(),
                t_start: ta,
                t_end: tb,
                native_start: e.native_start,
                native_end: e.native_end,
                start: nodes[na].p3,
                end: nodes[nb].p3,
                source: e.source,
            };
            let mut poly = sample(&piece_edge);
            let last = poly.len() - 1;
            poly[0] = nodes[na].uv;
            poly[last] = nodes[nb].uv;
            // Line pieces carry their geometry in their endpoints.
            let (t_a, t_b) = if matches!(e.curve, EdgeCurve::Line) {
                (0.0, 1.0)
            } else {
                (ta, tb)
            };
            edges.push(GraphEdge {
                piece: Piece {
                    curve: e.curve.clone(),
                    t_a,
                    t_b,
                    p3_a: nodes[na].p3,
                    p3_b: nodes[nb].p3,
                    auth_a: Authority::Boundary,
                    auth_b: Authority::Boundary,
                    poly,
                    pave_block_id: None,
                    source_topo_edge: Some(piece_edge.source),
                    boundary: true,
                },
                node_a: na,
                node_b: nb,
            });
        }
    }
    // Sections, whole. A straight section is the segment between its end
    // nodes, as a boundary line piece is: certified only when what is
    // emitted stays within the tolerance of the section and of the face.
    // Each end node must stand within it of the section's own end (a weld
    // onto a boundary vertex up to the merge radius away would move it
    // further), of the plane at the node's chart point (the segment, the
    // section and the plane are affine, so their ends bound their distance
    // along the whole length), and of every boundary edge the node cuts
    // (the merge radius would attach an end further off). Every point is
    // read relative to the plane's own origin. The points themselves (the
    // section's ends, the nodes, the plane at a chart point) are world
    // coordinates, already rounded at their world magnitude, so the
    // rounding allowance counts that magnitude and the origin's as well as
    // the local reading's. It is taken from the tolerance, never added to
    // it, so a face too far from the world origin, or too large, for the
    // tolerance to be resolved there is declined.
    let within = |p: Point3, q: Point3| {
        let (lp, lq) = (p - origin, q - origin);
        let magnitude = [p, q, origin]
            .iter()
            .flat_map(|p| [p.x(), p.y(), p.z()])
            .chain([lp, lq].iter().flat_map(|v| [v.x(), v.y(), v.z()]))
            .fold(0.0_f64, |most, c| most.max(c.abs()));
        let rounding = 64.0 * f64::EPSILON * magnitude;
        (lp - lq).length() + rounding <= tol
    };
    let welded_within = |node: &Node, end: Point3| {
        let on_plane = frame.evaluate(node.uv.x(), node.uv.y());
        within(node.p3, end)
            && within(node.p3, on_plane)
            && wires
                .iter()
                .flatten()
                .all(|e| parameter_on(e, node.p3, merge).is_none_or(|t| within(node.p3, e.at(t))))
    };
    for (s, &(a, b)) in sections.iter().zip(&section_ends) {
        if matches!(s.curve_3d, EdgeCurve::Line) {
            if a == b || !welded_within(&nodes[a], s.start) || !welded_within(&nodes[b], s.end) {
                decline!();
            }
            let (ua, ub) = (nodes[a].uv, nodes[b].uv);
            let poly: Vec<Point2> = (0..=8)
                .map(|k| ua + (ub - ua) * (f64::from(k) / 8.0))
                .collect();
            edges.push(GraphEdge {
                piece: Piece {
                    curve: EdgeCurve::Line,
                    t_a: 0.0,
                    t_b: 1.0,
                    p3_a: nodes[a].p3,
                    p3_b: nodes[b].p3,
                    auth_a: Authority::SectionEnd,
                    auth_b: Authority::SectionEnd,
                    poly,
                    pave_block_id: s.pave_block_id,
                    source_topo_edge: None,
                    boundary: false,
                },
                node_a: a,
                node_b: b,
            });
            continue;
        }
        let (t0, t1) = s.domain();
        if !(t0.is_finite() && t1.is_finite()) || (t1 - t0).abs() <= 1e-12 {
            decline!();
        }
        let mut poly: Vec<Point2> = (0..=CURVE_SAMPLES)
            .map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let f = k as f64 / CURVE_SAMPLES as f64;
                frame.project(s.curve_3d.evaluate_with_endpoints(
                    t0 + (t1 - t0) * f,
                    s.start,
                    s.end,
                ))
            })
            .collect();
        let last = poly.len() - 1;
        poly[0] = nodes[a].uv;
        poly[last] = nodes[b].uv;
        edges.push(GraphEdge {
            piece: Piece {
                curve: s.curve_3d.clone(),
                t_a: t0,
                t_b: t1,
                p3_a: nodes[a].p3,
                p3_b: nodes[b].p3,
                auth_a: Authority::SectionEnd,
                auth_b: Authority::SectionEnd,
                poly,
                pave_block_id: s.pave_block_id,
                source_topo_edge: None,
                boundary: false,
            },
            node_a: a,
            node_b: b,
        });
    }

    let map = ChartMap::plane(&frame);
    let mismatch_cap = 2.0 * merge + 1e-9;
    let to_3d = |p: Point2| Some(frame.evaluate(p.x(), p.y()));
    let chart = FaceChart {
        surface: &surface,
        reversed,
        face_id,
        rank,
        orientation,
        map: &map,
        to_3d: &to_3d,
        cert: CertConfig {
            mismatch_cap,
            ball_cap: 100.0 * mismatch_cap,
        },
        min_clearance: interior_clearance(tol),
    };
    let out = trace_subfaces(&chart, &nodes, &edges)?;
    log::debug!(
        "plane_chart: face {face_id:?} split into {} regions",
        out.len()
    );
    Some(out)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::vec::{Point2, Point3, Vec2, Vec3};
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceId, FaceSurface};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire, WireId};

    use super::super::super::split_types::SectionEdge;
    use super::super::chart_arrangement::without_coincident_gate;
    use super::{ChartSplit, split_plane_face_by_chart};
    use crate::ds::Rank;
    use crate::perf::take_chart_pair_checks;

    /// The `[0, 10]²` square, its corners at tolerance 1e-7, moved by `[x, y, height]`, on the plane
    /// `z = height`.
    fn square_at([dx, dy, height]: [f64; 3]) -> (Topology, FaceId) {
        let mut topo = Topology::new();
        let corners: Vec<_> = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]
            .iter()
            .map(|&(x, y)| topo.add_vertex(Vertex::new(Point3::new(x + dx, y + dy, height), 1e-7)))
            .collect();
        let edges: Vec<_> = (0..4)
            .map(|k| topo.add_edge(Edge::new(corners[k], corners[(k + 1) % 4], EdgeCurve::Line)))
            .collect();
        let wire = topo.add_wire(
            Wire::new(
                edges.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
                true,
            )
            .unwrap(),
        );
        let face = topo.add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: height,
            },
        ));
        (topo, face)
    }

    /// The plane with normal `(0, 0.6, 0.8)` at distance `d` from the
    /// world origin, its chart axes `(1, 0, 0)` and `(0, 0.8, -0.6)` from
    /// the point `d · normal`.
    struct Tilted {
        d: f64,
    }

    impl Tilted {
        const NORMAL: [f64; 3] = [0.0, 0.6, 0.8];

        /// The point at chart coordinates `(x, y)`, `h` along the normal.
        fn at(&self, x: f64, y: f64, h: f64) -> Point3 {
            let [_, ny, nz] = Self::NORMAL;
            let along = self.d + h;
            Point3::new(x, ny * along + 0.8 * y, nz * along - 0.6 * y)
        }

        /// The `[0, 10]²` square in the plane, its corners at tolerance 1e-7.
        fn square(&self) -> (Topology, FaceId) {
            let mut topo = Topology::new();
            let corners: Vec<_> = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]
                .iter()
                .map(|&(x, y)| topo.add_vertex(Vertex::new(self.at(x, y, 0.0), 1e-7)))
                .collect();
            let edges: Vec<_> = (0..4)
                .map(|k| {
                    topo.add_edge(Edge::new(corners[k], corners[(k + 1) % 4], EdgeCurve::Line))
                })
                .collect();
            let wire = topo.add_wire(
                Wire::new(
                    edges.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
                    true,
                )
                .unwrap(),
            );
            let [nx, ny, nz] = Self::NORMAL;
            let face = topo.add_face(Face::new(
                wire,
                Vec::new(),
                FaceSurface::Plane {
                    normal: Vec3::new(nx, ny, nz),
                    d: self.d,
                },
            ));
            (topo, face)
        }
    }

    fn straight(start: Point3, end: Point3) -> SectionEdge {
        let dummy = Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        SectionEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve_a: dummy.clone(),
            pcurve_b: dummy,
            start,
            end,
            start_uv_a: None,
            end_uv_a: None,
            start_uv_b: None,
            end_uv_b: None,
            target_face: None,
            pave_block_id: None,
        }
    }

    /// The same straight section twice, as a boolean's face splitter hands
    /// it over (the analytic chamfer cutter beside a pocket rim produced
    /// `(14, 5)` to `(14, 10)` twice on one face): no refinement of the two
    /// enclosures separates them, and certifying the arrangement bisected
    /// them until it ran out of spans, about 0.4 s a face and eight faces to
    /// a refused chamfer, before failing. The repeat is recognised before
    /// the certificate, and the face is declined as that failure leaves it;
    /// the section taken once is still certified.
    #[test]
    fn a_repeated_straight_section_is_declined_before_the_certificate() {
        let tol = 1e-7;
        let (a, b) = (Point3::new(4.0, 0.0, 0.0), Point3::new(4.0, 10.0, 0.0));
        let nudged = Point3::new(4.0 + 0.5 * tol, 10.0, 0.0);
        for pair in [
            [straight(a, b), straight(a, b)],
            [straight(a, b), straight(b, a)],
            [straight(a, b), straight(a, nudged)],
        ] {
            assert!(super::straight_section_repeated(&pair, tol));
        }
        let (topo, face) = square_at([0.0, 0.0, 0.0]);
        let once = split_plane_face_by_chart(&topo, face, &[straight(a, b)], Rank::A, tol);
        assert!(matches!(once, ChartSplit::Certified(ref parts) if parts.len() == 2));
        let twice = [straight(a, b), straight(a, b)];
        let split = split_plane_face_by_chart(&topo, face, &twice, Rank::A, tol);
        assert!(matches!(split, ChartSplit::Unsupported));
    }

    /// Review of #2180, finding 1: two sections along `y = 5` that overlap by
    /// 1.5e-7 (more than the 1e-7 tolerance) across a V-notch's tip at
    /// `(5, 5)`. Each inner end welds onto the tip, 7.5e-8 away, and the
    /// two meet there: the face certifies into three regions, so they are
    /// not a repeated section, and neither are two sections that only touch
    /// end to end or share one end.
    #[test]
    fn sections_meeting_at_a_welded_tip_are_still_certified() {
        let tol = 1e-7;
        let mut topo = Topology::new();
        let outline = [
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (7.0, 10.0),
            (5.0, 5.0),
            (3.0, 10.0),
            (0.0, 10.0),
        ];
        let corners: Vec<_> = outline
            .iter()
            .map(|&(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7)))
            .collect();
        let edges: Vec<_> = (0..corners.len())
            .map(|k| {
                let next = corners[(k + 1) % corners.len()];
                topo.add_edge(Edge::new(corners[k], next, EdgeCurve::Line))
            })
            .collect();
        let wire = topo.add_wire(
            Wire::new(
                edges.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
                true,
            )
            .unwrap(),
        );
        let face = topo.add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let half = 0.75 * tol;
        let sections = [
            straight(
                Point3::new(0.0, 5.0, 0.0),
                Point3::new(5.0 + half, 5.0, 0.0),
            ),
            straight(
                Point3::new(5.0 - half, 5.0, 0.0),
                Point3::new(10.0, 5.0, 0.0),
            ),
        ];
        assert!(!super::straight_section_repeated(&sections, tol));
        let split = split_plane_face_by_chart(&topo, face, &sections, Rank::A, tol);
        assert!(matches!(split, ChartSplit::Certified(ref parts) if parts.len() == 3));
        let (p, q, r) = (
            Point3::new(0.0, 5.0, 0.0),
            Point3::new(5.0, 5.0, 0.0),
            Point3::new(10.0, 5.0, 0.0),
        );
        assert!(!super::straight_section_repeated(
            &[straight(p, q), straight(q, r)],
            tol
        ));
        assert!(!super::straight_section_repeated(
            &[straight(p, q), straight(p, r)],
            tol
        ));
    }

    /// Review of #2173, finding 3: a straight section from `(0, 5e-7)` to
    /// `(10, 5)` would weld its first end onto the corner `(0, 0)` (the
    /// 1e-6 merge radius), five times its 1e-7 tolerance away, and the
    /// segment certified would be the welded one: the chart declines it, so
    /// the face keeps its established split. From `(0, 0.5)` it is
    /// certified into two parts. Round 2: the same holds with the square
    /// translated to `z = 1e9`, where an allowance read from the world
    /// coordinates' magnitude (1.4e-5) admitted the weld. Round 3: with the
    /// square at `x = 6e6` (the plane's origin at the world origin), a
    /// weld of 1.5e-7 is declined: the 8.5e-8 rounding of reading it there
    /// is taken from the tolerance, not added to it. Round 5: at `z = 1e9`
    /// the coordinates themselves are rounded at 1.2e-7, past the
    /// tolerance, so the section clear of the corners is declined there too.
    #[test]
    fn a_straight_section_welded_past_its_tolerance_is_declined() {
        for (offset, gap, resolvable) in [
            ([0.0, 0.0, 0.0], 5e-7, true),
            ([0.0, 0.0, 1e9], 5e-7, false),
            ([0.0, 0.0, 0.0], 1.5e-7, true),
            ([6e6, 0.0, 0.0], 1.5e-7, true),
        ] {
            let (topo, face) = square_at(offset);
            let [dx, dy, height] = offset;
            let end = Point3::new(10.0 + dx, 5.0 + dy, height);
            let welded = split_plane_face_by_chart(
                &topo,
                face,
                &[straight(Point3::new(dx, gap + dy, height), end)],
                Rank::A,
                1e-7,
            );
            assert!(
                matches!(welded, ChartSplit::Unsupported),
                "the {gap} weld at {offset:?} is declined"
            );
            let clear = split_plane_face_by_chart(
                &topo,
                face,
                &[straight(Point3::new(dx, 0.5 + dy, height), end)],
                Rank::A,
                1e-7,
            );
            if !resolvable {
                assert!(
                    matches!(clear, ChartSplit::Unsupported),
                    "no section is certified at {offset:?}, where the tolerance is not resolved"
                );
                continue;
            }
            let ChartSplit::Certified(parts) = clear else {
                panic!("a section clear of the corners is certified at {offset:?}");
            };
            assert_eq!(parts.len(), 2);
        }
    }

    /// Review of #2173, round 4: the segment `(0, 3, 5e-7)` to
    /// `(10, 7, 5e-7)` has both ends on the square's sides in `x` and `y`
    /// but lies five times its 1e-7 tolerance off the plane `z = 0`. The
    /// merge radius attached its ends to the sides, and the weld guard
    /// compared each end with itself, so the two regions certified shared an
    /// edge off the face. A section whose end lies 5e-7 outside a side in the
    /// plane is declined too. The same segment `5e-8` off the plane, within
    /// the tolerance, is certified into two parts.
    #[test]
    fn a_straight_section_off_the_plane_or_the_boundary_is_declined() {
        let (topo, face) = square_at([0.0, 0.0, 0.0]);
        let split = |start: Point3, end: Point3| {
            split_plane_face_by_chart(&topo, face, &[straight(start, end)], Rank::A, 1e-7)
        };
        for (start, end, what) in [
            (
                Point3::new(0.0, 3.0, 5e-7),
                Point3::new(10.0, 7.0, 5e-7),
                "a section 5e-7 off the plane",
            ),
            (
                Point3::new(-5e-7, 3.0, 0.0),
                Point3::new(10.0, 7.0, 0.0),
                "a section ending 5e-7 outside a side",
            ),
        ] {
            assert!(
                matches!(split(start, end), ChartSplit::Unsupported),
                "{what} is declined"
            );
        }
        let ChartSplit::Certified(parts) =
            split(Point3::new(0.0, 3.0, 5e-8), Point3::new(10.0, 7.0, 5e-8))
        else {
            panic!("a section within the tolerance of the plane is certified");
        };
        assert_eq!(parts.len(), 2);
    }

    /// Review of #2173, round 5: on a tilted plane `2^34` from the world
    /// origin, every coordinate the chart reads (the section's ends, the
    /// nodes, the plane at a chart point) is rounded at that magnitude
    /// (`ulp(2^34)` is 3.8e-6), so comparing them relative to the plane's
    /// origin bounds nothing at a 1e-7 tolerance: a section `1e-6` off the
    /// plane was certified, its shared edge 9.5e-7 off the face. The
    /// rounding allowance now counts the world magnitude and the face is
    /// declined. The same tilted square near the origin still certifies a
    /// section on it and declines one `5e-7` off it.
    #[test]
    fn a_straight_section_on_a_far_tilted_plane_is_declined() {
        let split = |plane: &Tilted, h: f64| {
            let (topo, face) = plane.square();
            let section = straight(plane.at(0.0, 3.0, h), plane.at(10.0, 7.0, h));
            split_plane_face_by_chart(&topo, face, &[section], Rank::A, 1e-7)
        };
        let far = Tilted {
            d: f64::from(1_u32 << 31) * 8.0,
        };
        for h in [1e-6, -1e-6, 0.0] {
            assert!(
                matches!(split(&far, h), ChartSplit::Unsupported),
                "a section {h} off a plane 2^34 out is declined"
            );
        }
        let near = Tilted { d: 5.0 };
        assert!(
            matches!(split(&near, 5e-7), ChartSplit::Unsupported),
            "a section 5e-7 off the near plane is declined"
        );
        let ChartSplit::Certified(parts) = split(&near, 0.0) else {
            panic!("a section on the near tilted plane is certified");
        };
        assert_eq!(parts.len(), 2);
    }

    /// A closed polygon wire through `points` (at height `z`, tolerance 1e-7).
    fn polygon_wire(topo: &mut Topology, points: &[(f64, f64)], z: f64) -> WireId {
        let corners: Vec<_> = points
            .iter()
            .map(|&(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, z), 1e-7)))
            .collect();
        let n = corners.len();
        let edges: Vec<_> = (0..n)
            .map(|k| topo.add_edge(Edge::new(corners[k], corners[(k + 1) % n], EdgeCurve::Line)))
            .collect();
        topo.add_wire(
            Wire::new(
                edges.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
                true,
            )
            .unwrap(),
        )
    }

    /// The top `z = 10` of a 20×10 block notched by `[15, 20] × [5, 10]`,
    /// holed by `[3, 7]²`: the face a chamfer of the notch's top edge
    /// (`x = 15`, `y` from 5 to 10) splits in each of its trial booleans.
    fn notched_top() -> (Topology, FaceId) {
        let mut topo = Topology::new();
        let outer = polygon_wire(
            &mut topo,
            &[
                (0.0, 0.0),
                (20.0, 0.0),
                (20.0, 5.0),
                (15.0, 5.0),
                (15.0, 10.0),
                (0.0, 10.0),
            ],
            10.0,
        );
        let hole = polygon_wire(
            &mut topo,
            &[(3.0, 3.0), (3.0, 7.0), (7.0, 7.0), (7.0, 3.0)],
            10.0,
        );
        let face = topo.add_face(Face::new(
            outer,
            vec![hole],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 10.0,
            },
        ));
        (topo, face)
    }

    /// The notched block's chamfer handed its top the section `x = 14`
    /// twice (from two face pairs) beside the section along `y = 5`. Two
    /// copies of one segment can never be certified apart, and the
    /// certificate bisected them until its 2 000 000 pair checks ran out
    /// (~270 ms per face, eight faces per refused chamfer: 2.4 s, where the
    /// chamfer took 12 ms before straight sections were admitted). The
    /// rescue now declines the face before certifying it, with the outcome
    /// the certificate reaches (`Unsupported`: the face keeps its
    /// established split). Without the duplicate the same sections are still
    /// certified.
    #[test]
    fn a_straight_section_handed_to_a_face_twice_is_declined_before_certifying() {
        let (topo, face) = notched_top();
        let at = |x: f64, y: f64| Point3::new(x, y, 10.0);
        let corner = straight(at(14.0, 5.0), at(15.0, 5.0));
        let across = straight(at(14.0, 5.0), at(14.0, 10.0));
        let reversed = straight(at(14.0, 10.0), at(14.0, 5.0));
        let split = |sections: &[SectionEdge]| {
            split_plane_face_by_chart(&topo, face, sections, Rank::A, 1e-7)
        };
        // The same copy twice, and a reversed copy: one segment either way.
        for twice in [
            [corner.clone(), across.clone(), across.clone()],
            [corner.clone(), across.clone(), reversed],
        ] {
            let _ = take_chart_pair_checks();
            assert!(matches!(split(&twice), ChartSplit::Unsupported));
            assert_eq!(
                take_chart_pair_checks(),
                0,
                "the coincident sections are declined before the certificate runs"
            );
            // Oracle: the certificate itself declines the same arrangement,
            // after spending its whole pair budget.
            let ungated = without_coincident_gate(|| split(&twice));
            assert!(matches!(ungated, ChartSplit::Unsupported));
            assert!(
                take_chart_pair_checks() >= 1_000_000,
                "the ungated chart bisects the coincident sections to its budget"
            );
        }

        // Control: one copy of each section is certified into the notch's
        // corner strip and the rest of the top, with bounded work.
        let ChartSplit::Certified(parts) = split(&[corner, across]) else {
            panic!("the sections without the duplicate are certified");
        };
        assert_eq!(parts.len(), 2);
        assert!(
            (1..10_000).contains(&take_chart_pair_checks()),
            "splitting the face examines a bounded number of pairs"
        );
    }
}
