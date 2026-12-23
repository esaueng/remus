//! Torus, cylinder and cone faces cut open along their seams and partitioned
//! as a planar arrangement in the lifted `(u, v)` chart.
//!
//! A face whose boundary is made of iso-parameter curves and which is closed
//! in at least one direction (see [`crate::periodic_chart`]) — a swept or
//! imported tube bounded by its two end circles and a seam, a whole torus
//! bounded only by its two seam circles, a cylinder or cone lateral bounded
//! by its rims and seam line — lifts to an axis-aligned rectangle whose
//! periodic sides are copies of one seam edge. Torus faces of that family
//! take this path first; a cylinder or cone lateral takes it only when its
//! established partition fails (see `split_face_2d`).
//! The band, sector and internal-loop emitters each assume one layout of the
//! sections on such a face; sections that wrap the tube, cross a seam and
//! also end on each other (a plane and a cylinder cutting the same tube,
//! OpenZCAD issues 1242 and 1244) match none of them and were dropped as
//! orphaned arcs.
//!
//! Here the sections are cut exactly where they cross a seam (bisection on
//! the exact 3D curve), every piece is placed in the one chart cell, the seam
//! and boundary sides are split at the resulting nodes (a node on one copy of
//! a seam is a node of the other copy too), and the certified arrangement of
//! [`super::chart_arrangement`] is traced. Every emitted edge is a
//! sub-interval of an input edge's exact curve.
//!
//! The sampled checks below (a section leaving the bounded extent, grazing a
//! seam line, crossing both seams at one point, a piece outside the cell)
//! only decline early; they prove nothing. That the sections stay on the
//! face, cross seams and rims only at their nodes and touch nothing between
//! samples is proven by the arrangement's noding certificate, in which the
//! seam copies and rims are pieces like any other.
//!
//! A face is *admitted* when it is a torus, cylinder or cone face without
//! holes whose boundary lifts to a chart rectangle and whose sections are all
//! supported exact curves ([`super::chart_certificate::exact_curve_supported`])
//! or, on a cylinder or cone, rulings.
//! Outside that, the splitter reports [`ChartSplit::Unsupported`] and the
//! established paths own the face; an admitted face whose certificates fail
//! reports [`ChartSplit::Uncertified`], which the caller counts for the
//! operation's gate.
//!
//! Sub-faces never wrap a seam: a region the seam runs through is emitted as
//! the chart pieces on either side, sharing the seam piece as an ordinary
//! edge, and a region touching both copies of a seam piece uses that piece
//! twice, as the parent face did. A section cut at a seam gains a vertex
//! there; the partner face's copy of the same curve is refined at that vertex
//! by the builder's global collinear-vertex pass.

use std::f64::consts::TAU;

use remus_math::compact_sort::CompactSort;

use remus_math::vec::{Point2, Point3};
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};

use super::super::split_types::{OrientedPCurveEdge, SectionEdge, SplitSubFace};
use super::chart_arrangement::ChartSplit;
use super::chart_arrangement::{
    Authority, FaceChart, GraphEdge, Node, Piece, interior_clearance, node_for, trace_subfaces,
};
use super::chart_certificate::{CertConfig, ChartMap, LEFT_OUT_SHARE, exact_curve_supported};
use super::trimmed_cylinder_chart::split_at_nodes;
use crate::ds::Rank;
use crate::periodic_chart::{
    self, BoundaryUse, ChartCarrier, PeriodicChart, Side, lift_continuous, unwrap_near,
};

/// Decline with the reason's source line in the debug log.
macro_rules! decline {
    () => {{
        log::debug!("periodic_face_chart: declined at line {}", line!());
        return None;
    }};
}

/// Chart distance within which a section sample counts as touching a seam
/// line it does not cross. Such contacts are refused early; contacts between
/// samples are the noding certificate's to refuse.
const SEAM_GRAZE: f64 = 2e-3;

/// Chords measuring the stretch a seam-touching end would drop: the length
/// of the curve from that end to the resolved crossing.
const DROPPED_STRETCH_SAMPLES: usize = 32;

/// Samples per section along its whole trim before refinement.
const SECTION_SAMPLES: usize = 512;
/// Samples per emitted piece's chart polyline.
pub(super) const PIECE_SAMPLES: usize = 96;
/// Chart distance separating two copies of one 3D point.
pub(super) const CHART_COPY: f64 = 0.5;
/// Chart distance within which a node is snapped onto a side.
pub(super) const NODE_SNAP: f64 = 2e-6;

/// Lift the face's outer boundary (as the splitter received it) and
/// recognise the chart rectangle.
#[allow(clippy::type_complexity)]
fn lift_boundary(
    carrier: &ChartCarrier,
    boundary: &[OrientedPCurveEdge],
    tol: f64,
) -> Option<(PeriodicChart, f64, Vec<(Piece, Side)>)> {
    let mut uses = Vec::with_capacity(boundary.len());
    for be in boundary {
        if (be.start_3d - be.end_3d).length() <= tol && be.trim.is_none() {
            return None;
        }
        let (ns, ne) = if be.forward {
            (be.start_3d, be.end_3d)
        } else {
            (be.end_3d, be.start_3d)
        };
        let domain = be
            .trim
            .unwrap_or_else(|| be.curve_3d.reconstruct_domain_from_endpoints(ns, ne));
        let (t_start, t_end) = if be.forward {
            (domain.0, domain.1)
        } else {
            (domain.1, domain.0)
        };
        uses.push(BoundaryUse {
            curve: &be.curve_3d,
            t_start,
            t_end,
            native_start: ns,
            native_end: ne,
        });
    }
    let (chart, orientation, lifted) = periodic_chart::lift_boundary(carrier, &uses)?;
    let pieces = boundary
        .iter()
        .zip(uses.iter())
        .zip(lifted)
        .map(|((be, u), l)| {
            (
                Piece {
                    curve: be.curve_3d.clone(),
                    t_a: u.t_start,
                    t_b: u.t_end,
                    p3_a: be.start_3d,
                    p3_b: be.end_3d,
                    auth_a: Authority::Boundary,
                    auth_b: Authority::Boundary,
                    poly: l.poly,
                    pave_block_id: be.pave_block_id,
                    source_topo_edge: be.source_topo_edge,
                    boundary: true,
                },
                l.side,
            )
        })
        .collect();
    Some((chart, orientation, pieces))
}

/// One span of an exact curve to be placed in a chart: a section, or a
/// boundary edge that does not run along a side of the chart.
pub(super) struct CurveSpan<'a> {
    pub(super) curve: &'a EdgeCurve,
    /// Native parameters at the span's start and end.
    pub(super) t0: f64,
    pub(super) t1: f64,
    pub(super) start: Point3,
    pub(super) end: Point3,
    pub(super) pave_block_id: Option<usize>,
}

/// Cut one section at its seam crossings and place every piece in the chart.
fn section_pieces(
    carrier: &ChartCarrier,
    chart: &PeriodicChart,
    section: &SectionEdge,
    tol: f64,
) -> Option<Vec<Piece>> {
    if matches!(section.curve_3d, EdgeCurve::Line) {
        return ruling_piece(
            carrier,
            chart,
            section.start,
            section.end,
            section.pave_block_id,
            tol,
        )
        .map(|piece| vec![piece]);
    }
    let (t0, t1) = section.domain();
    curve_pieces(
        carrier,
        chart,
        &CurveSpan {
            curve: &section.curve_3d,
            t0,
            t1,
            start: section.start,
            end: section.end,
            pave_block_id: section.pave_block_id,
        },
        tol,
    )
}

/// Whether the straight edge from `start` to `end` lies within `tol`, in
/// model units, of the ruling `u` it is placed on, between the charted
/// heights `va` and `vb`. A cylinder's or cone's ruling is affine in `v`, so
/// the edge and the ruling's image of `[va, vb]` are two segments, and their
/// distance is at most the larger distance between corresponding ends. The
/// ends are measured in the carrier's own frame (relative to its origin or
/// apex, the ruling evaluated on the carrier moved there), so a carrier far
/// from the world origin is read as one at it. The rounding allowance counts
/// that local reading (at the ends' distance from the origin, the axial
/// height included) and the ends' and the origin's world magnitude, at which
/// the points compared were already rounded. It is taken from `tol`, never
/// added to it, so a carrier too large or too far out for it to stay within
/// `tol` is refused. The chart places both ends at the one angle
/// `u`, so a segment whose ends sit at slightly different angles of a large
/// carrier is refused here, not moved onto the ruling. A torus has no
/// rulings.
pub(super) fn ruling_fits(
    carrier: &ChartCarrier,
    u: f64,
    (va, vb): (f64, f64),
    (start, end): (Point3, Point3),
    tol: f64,
) -> bool {
    let (origin, local) = match carrier {
        ChartCarrier::Cylinder(c) => {
            let origin = c.origin();
            let at_zero = c.translated(Point3::new(0.0, 0.0, 0.0) - origin);
            (origin, ChartCarrier::Cylinder(at_zero))
        }
        ChartCarrier::Cone(c) => {
            let origin = c.apex();
            let at_zero = c.translated(Point3::new(0.0, 0.0, 0.0) - origin);
            (origin, ChartCarrier::Cone(at_zero))
        }
        ChartCarrier::Torus(_) => return false,
    };
    [(va, start), (vb, end)].into_iter().all(|(v, world)| {
        let q = local.evaluate(u, v);
        let p = world - origin;
        let magnitude = [p.x(), p.y(), p.z(), q.x(), q.y(), q.z()]
            .into_iter()
            .chain(world_coordinates(&[world, origin]))
            .fold(v.abs(), |m, c| m.max(c.abs()));
        let rounding = 64.0 * f64::EPSILON * magnitude;
        (q - Point3::new(0.0, 0.0, 0.0) - p).length() + rounding <= tol
    })
}

/// Whether the ruling emitted between nodes `a` and `b` lies within `tol` of
/// the carrier along its whole chart segment, in model units.
///
/// The nodes carry the angles of whichever pieces reached them first: a
/// rim arc's vertex and the matching vertex on another rim, projected apart,
/// can differ in the last bits of `u` on one and the same ruling (#2786), so
/// the angles are not compared but measured. The ruling at each node's angle
/// must fit both emitted ends ([`ruling_fits`]). The rulings between the two
/// angles then fit as well, up to the sagitta of an arc whose chord is at
/// most `2 tol`: second order in `tol`.
fn nodes_share_a_ruling(carrier: &ChartCarrier, a: &Node, b: &Node, tol: f64) -> bool {
    [a, b]
        .into_iter()
        .all(|n| ruling_fits(carrier, n.uv.x(), (a.uv.y(), b.uv.y()), (a.p3, b.p3), tol))
}

/// The node an end at chart point `uv` and 3D point `p3` was given: the
/// one `node_for` matched (3D within `merge`, the same chart copy), nearest
/// in the chart.
fn emitted_node(nodes: &[Node], uv: Point2, p3: Point3, merge: f64) -> Option<usize> {
    nodes
        .iter()
        .enumerate()
        .filter(|(_, n)| (n.p3 - p3).length() <= merge && (n.uv - uv).length() <= CHART_COPY)
        .min_by(|(_, x), (_, y)| (x.uv - uv).length().total_cmp(&(y.uv - uv).length()))
        .map(|(i, _)| i)
}

/// Whether `p` and `q` lie within `tol` of each other, read relative to the
/// carrier's origin (a cylinder's) or apex (a cone's) with the rounding of
/// that reading and of the points' world magnitude taken from `tol`, as
/// [`ruling_fits`] reads them. A torus has
/// no rulings, so nothing is read on it.
pub(super) fn within_tol(carrier: &ChartCarrier, p: Point3, q: Point3, tol: f64) -> bool {
    let origin = match carrier {
        ChartCarrier::Cylinder(c) => c.origin(),
        ChartCarrier::Cone(c) => c.apex(),
        ChartCarrier::Torus(_) => return false,
    };
    let (lp, lq) = (p - origin, q - origin);
    let magnitude = [lp.x(), lp.y(), lp.z(), lq.x(), lq.y(), lq.z()]
        .into_iter()
        .chain(world_coordinates(&[p, q, origin]))
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    (lp - lq).length() + 64.0 * f64::EPSILON * magnitude <= tol
}

/// The world coordinates of `points`, which the readings relative to a
/// carrier's origin count in their rounding allowance: the points compared
/// are world coordinates, already rounded at their world magnitude, so a
/// local reading alone does not bound their true distance.
fn world_coordinates(points: &[Point3]) -> impl Iterator<Item = f64> + '_ {
    points.iter().flat_map(|p| [p.x(), p.y(), p.z()])
}

/// Place a straight section in the chart cell: on a cylinder or cone a line
/// lies on the carrier only as a ruling (a generator), at one angle and
/// straight in `v`, so it is the vertical segment between its ends' charted
/// positions. Declines a carrier with no rulings (a torus), ends off the
/// carrier or at different angles (measured in model units by
/// [`ruling_fits`]), a ruling on a periodic seam (the chart
/// cannot tell its copies apart) and one leaving the bounded extent.
fn ruling_piece(
    carrier: &ChartCarrier,
    chart: &PeriodicChart,
    start: Point3,
    end: Point3,
    pave_block_id: Option<usize>,
    tol: f64,
) -> Option<Piece> {
    if !matches!(carrier, ChartCarrier::Cylinder(_) | ChartCarrier::Cone(_)) {
        decline!();
    }
    let merge = (tol * 10.0).max(1e-6);
    let middle = start + (end - start) * 0.5;
    for p in [start, middle, end] {
        let (u, v) = carrier.project(p);
        if (carrier.evaluate(u, v) - p).length() > merge {
            decline!();
        }
    }
    let mid = chart.place_uv(carrier.project(middle));
    let (ua, va) = carrier.project(start);
    let (ub, vb) = carrier.project(end);
    for u in [ua, ub] {
        if (unwrap_near(u, mid.x()) - mid.x()).abs() > 1e-6 {
            decline!();
        }
    }
    if chart.periodic_u
        && ((mid.x() - chart.u_lo).abs() <= 1e-6 || (mid.x() - chart.u_hi).abs() <= 1e-6)
    {
        decline!();
    }
    if (!chart.periodic_u && (mid.x() < chart.u_lo - 1e-6 || mid.x() > chart.u_hi + 1e-6))
        || [va, vb]
            .iter()
            .any(|&v| v < chart.v_lo - 1e-6 || v > chart.v_hi + 1e-6)
    {
        decline!();
    }
    if (va - vb).abs() <= 1e-12 || !ruling_fits(carrier, mid.x(), (va, vb), (start, end), tol) {
        decline!();
    }
    let poly: Vec<Point2> = (0..=8)
        .map(|k| Point2::new(mid.x(), (vb - va).mul_add(f64::from(k) / 8.0, va)))
        .collect();
    Some(Piece {
        curve: EdgeCurve::Line,
        t_a: 0.0,
        t_b: 1.0,
        p3_a: start,
        p3_b: end,
        auth_a: Authority::SectionEnd,
        auth_b: Authority::SectionEnd,
        poly,
        pave_block_id,
        source_topo_edge: None,
        boundary: false,
    })
}

/// Cut one curve span at its seam crossings and place every piece in the
/// chart. The pieces are section pieces; a caller placing a boundary edge
/// marks them so itself.
#[allow(clippy::too_many_lines)]
pub(super) fn curve_pieces(
    carrier: &ChartCarrier,
    chart: &PeriodicChart,
    section: &CurveSpan<'_>,
    tol: f64,
) -> Option<Vec<Piece>> {
    if matches!(section.curve, EdgeCurve::Line) {
        decline!();
    }
    let (t0, t1) = (section.t0, section.t1);
    if !(t0.is_finite() && t1.is_finite()) || (t1 - t0).abs() <= 1e-12 {
        decline!();
    }
    let at = |t: f64| {
        section
            .curve
            .evaluate_with_endpoints(t, section.start, section.end)
    };
    #[allow(clippy::cast_precision_loss)]
    let ts: Vec<f64> = (0..=SECTION_SAMPLES)
        .map(|k| t0 + (t1 - t0) * (k as f64) / (SECTION_SAMPLES as f64))
        .collect();
    let pts: Vec<Point3> = ts.iter().map(|&t| at(t)).collect();
    let first = chart.place_uv(carrier.project(pts[0]));
    let lifted = lift_continuous(carrier, &pts, first);

    // Bounded directions: the section stays on the face.
    for p in &lifted {
        if !chart.periodic_u && (p.x() < chart.u_lo - 1e-6 || p.x() > chart.u_hi + 1e-6) {
            decline!();
        }
        if !chart.periodic_v && (p.y() < chart.v_lo - 1e-6 || p.y() > chart.v_hi + 1e-6) {
            decline!();
        }
    }

    // Seam crossings, refined on the exact curve. `axis` 0 = u, 1 = v.
    let mut cuts: Vec<f64> = Vec::new();
    // Chart distance within which each section end (start, end) snaps onto
    // a seam line, per axis. An end exempted below as its own seam endpoint
    // snaps from as far as it actually sits.
    let mut end_snap = [[1e-6_f64; 2]; 2];
    for axis in 0..2 {
        let (periodic, lo) = if axis == 0 {
            (chart.periodic_u, chart.u_lo)
        } else {
            (chart.periodic_v, chart.v_lo)
        };
        if !periodic {
            continue;
        }
        let coord = |p: Point2| if axis == 0 { p.x() } else { p.y() };
        #[allow(clippy::cast_possible_truncation)]
        let cell = |x: f64| ((x - lo) / TAU).floor() as i64;
        let line_dist = |x: f64| {
            let r = (x - lo).rem_euclid(TAU);
            r.min(TAU - r)
        };
        let n = lifted.len();
        let mut crossing_at = vec![false; n];
        for i in 0..n - 1 {
            let (a, b) = (coord(lifted[i]), coord(lifted[i + 1]));
            let (ka, kb) = (cell(a), cell(b));
            if ka == kb {
                continue;
            }
            if ka.abs_diff(kb) > 1 {
                decline!();
            }
            #[allow(clippy::cast_precision_loss)]
            let line = lo + TAU * ka.max(kb) as f64;
            // An end within 1e-9 of the line in angle is the section's own
            // endpoint on the seam.
            let end_on_line = |end: usize| (coord(lifted[end]) - line).abs() <= 1e-9;
            if (i == 0 && end_on_line(0)) || (i + 1 == n - 1 && end_on_line(n - 1)) {
                continue;
            }
            let (mut lo_t, mut hi_t) = (ts[i], ts[i + 1]);
            let anchor = coord(lifted[i]);
            let side = |t: f64| {
                let (u, v) = carrier.project(at(t));
                let raw = if axis == 0 { u } else { v };
                unwrap_near(raw, anchor) - line
            };
            // The samples set the bracket's sides: the curve rises through
            // the line when the earlier sample lies in the lower cell. A
            // sample exactly on the line (a section whose parameter steps
            // land on the seam) may project a rounding to either side of
            // it; read from that projection, both ends could look alike and
            // the crossing would close on the bracket's far end, a whole
            // sample past the seam.
            let below = ka < kb;
            for _ in 0..100 {
                let mid = 0.5 * (lo_t + hi_t);
                if side(mid).is_sign_negative() == below {
                    lo_t = mid;
                } else {
                    hi_t = mid;
                }
            }
            let crossing = 0.5 * (lo_t + hi_t);
            // A vertex only sits on the seam to within the linear tolerance
            // (the tunnel-cutter section of the oblique B7 cut ends 4e-8
            // beside the cutter's seam, 5e-8 in angle), so an end that close
            // in model units may also be the section's own seam endpoint. It
            // is exempt from the cut only when the stretch it would drop, from
            // the end to the resolved crossing, is itself within the
            // tolerance; a curve that leaves the seam line slowly may still
            // run far along it before crossing (a real piece).
            let end = if i == 0 {
                Some(0)
            } else {
                (i + 1 == n - 1).then_some(n - 1)
            };
            if let Some(end) = end {
                let on_line = if axis == 0 {
                    carrier.evaluate(line, lifted[end].y())
                } else {
                    carrier.evaluate(lifted[end].x(), line)
                };
                if (on_line - pts[end]).length() <= tol {
                    let (from, to) = (ts[end], crossing);
                    #[allow(clippy::cast_precision_loss)]
                    let stretch: f64 = (1..=DROPPED_STRETCH_SAMPLES)
                        .map(|j| {
                            let f = |k: usize| {
                                at((to - from)
                                    .mul_add(k as f64 / DROPPED_STRETCH_SAMPLES as f64, from))
                            };
                            (f(j) - f(j - 1)).length()
                        })
                        .sum();
                    if stretch <= tol {
                        // The section's own seam end: the samples beside it
                        // meet the seam there, they do not graze it, and its
                        // chart point snaps onto the line it sits beside.
                        let slot = &mut end_snap[usize::from(end != 0)][axis];
                        *slot = slot.max((coord(lifted[end]) - line).abs() + 1e-12);
                        crossing_at[i] = true;
                        crossing_at[i + 1] = true;
                        continue;
                    }
                }
            }
            cuts.push(crossing);
            crossing_at[i] = true;
            crossing_at[i + 1] = true;
        }
        // A sample close to a seam line with no crossing beside it grazes the
        // seam: the arrangement cannot tell a touch from a double crossing.
        let dist: Vec<f64> = lifted.iter().map(|&p| line_dist(coord(p))).collect();
        for i in 1..n - 1 {
            let local_min = dist[i] <= dist[i - 1] && dist[i] <= dist[i + 1];
            if local_min && dist[i] < SEAM_GRAZE && !crossing_at[i] {
                decline!();
            }
        }
    }
    cuts.compact_sort_by(f64::total_cmp);
    if t1 < t0 {
        cuts.reverse();
    }
    // Two crossings at one point is a corner crossing: refuse.
    for w in cuts.windows(2) {
        if (at(w[0]) - at(w[1])).length() <= 1e-6 {
            decline!();
        }
    }
    let mut params = vec![t0];
    params.extend(cuts.iter().copied());
    params.push(t1);

    let mut out = Vec::with_capacity(params.len() - 1);
    for (k, w) in params.windows(2).enumerate() {
        let (ta, tb) = (w[0], w[1]);
        let last_piece = k + 2 == params.len();
        let p3_a = if k == 0 { section.start } else { at(ta) };
        let p3_b = if last_piece { section.end } else { at(tb) };
        if (p3_a - p3_b).length() <= tol && params.len() > 2 {
            decline!();
        }
        #[allow(clippy::cast_precision_loss)]
        let pts: Vec<Point3> = (0..=PIECE_SAMPLES)
            .map(|j| at(ta + (tb - ta) * (j as f64) / (PIECE_SAMPLES as f64)))
            .collect();
        // Place the piece's middle in the chart and unwrap outward from it.
        let mid = PIECE_SAMPLES / 2;
        let mid_uv = chart.place_uv(carrier.project(pts[mid]));
        let fwd = lift_continuous(carrier, &pts[mid..], mid_uv);
        let mut back_pts: Vec<Point3> = pts[..=mid].to_vec();
        back_pts.reverse();
        let mut back = lift_continuous(carrier, &back_pts, mid_uv);
        back.reverse();
        let mut poly = back;
        poly.extend_from_slice(&fwd[1..]);
        // Cut ends lie on a seam line exactly; snap them onto it.
        let snap = |p: Point2, within: [f64; 2]| {
            let mut x = p.x();
            let mut y = p.y();
            for s in [chart.u_lo, chart.u_hi] {
                if (x - s).abs() <= within[0] {
                    x = s;
                }
            }
            for s in [chart.v_lo, chart.v_hi] {
                if (y - s).abs() <= within[1] {
                    y = s;
                }
            }
            Point2::new(x, y)
        };
        let last = poly.len() - 1;
        // A section's own ends are its vertices, not its curve evaluated at
        // the trim: a fitted section can end a few tenths of a micron beside
        // the vertex it shares with a ruling, and the node keeps the
        // vertex. Chart those ends from the vertex, so the node's chart
        // point and its 3D point are one point of the carrier, wherever that
        // point, snapped, lies in the chart: a vertex a hair past a seam
        // line it shares with the curve (2e-6 in angle on a radius-0.01
        // wall, 2e-8 in length) keeps the curve's own end on the line.
        let charted = |p3: Point3, near: Point2, within: [f64; 2]| -> Point2 {
            let (u, v) = carrier.project(p3);
            let unwrap = |x: f64, n: f64| x + TAU * ((n - x) / TAU).round();
            let v = if matches!(carrier, ChartCarrier::Torus(_)) {
                unwrap(v, near.y())
            } else {
                v
            };
            // Near the curve's own end before either is snapped, and in the
            // chart once snapped.
            let q = Point2::new(unwrap(u, near.x()), v);
            let close = (q - near).length() <= 1e-4;
            let (q, near) = (snap(q, within), snap(near, within));
            if close && chart.contains(q, 1e-9) {
                q
            } else {
                near
            }
        };
        let (within_a, within_b) = (
            if k == 0 { end_snap[0] } else { [1e-6; 2] },
            if last_piece { end_snap[1] } else { [1e-6; 2] },
        );
        poly[0] = if k == 0 {
            charted(p3_a, poly[0], within_a)
        } else {
            snap(poly[0], within_a)
        };
        poly[last] = if last_piece {
            charted(p3_b, poly[last], within_b)
        } else {
            snap(poly[last], within_b)
        };
        if !poly.iter().all(|&p| chart.contains(p, 1e-9)) {
            decline!();
        }
        out.push(Piece {
            curve: section.curve.clone(),
            t_a: ta,
            t_b: tb,
            p3_a,
            p3_b,
            auth_a: if k == 0 {
                Authority::SectionEnd
            } else {
                Authority::Computed
            },
            auth_b: if last_piece {
                Authority::SectionEnd
            } else {
                Authority::Computed
            },
            poly,
            pave_block_id: section.pave_block_id,
            source_topo_edge: None,
            boundary: false,
        });
    }
    Some(out)
}

/// Split a torus or cylinder face as a planar arrangement in its cut-open
/// chart.
///
/// Returns `None` when the face or its sections fall outside the qualified
/// family (see the module docs); the caller then keeps its established paths.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
pub(super) fn split_periodic_face_by_chart(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    has_inner_wires: bool,
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    tol: f64,
) -> ChartSplit {
    let Some(carrier) = ChartCarrier::of(surface) else {
        return ChartSplit::Unsupported;
    };
    if has_inner_wires || sections.is_empty() || boundary_edges.is_empty() {
        return ChartSplit::Unsupported;
    }
    let Some((chart, orientation, boundary_pieces)) = lift_boundary(&carrier, boundary_edges, tol)
    else {
        return ChartSplit::Unsupported;
    };
    // A cone's `evaluate` inverts its `project_point` only on the nappe
    // `v > 0`: below the apex it places `(u, v)` on the opposite generator,
    // so the chart would put sub-face interior points half a turn away.
    if matches!(carrier, ChartCarrier::Cone(_))
        && chart.v_lo.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater)
    {
        return ChartSplit::Unsupported;
    }
    if !sections
        .iter()
        .all(|s| matches!(s.curve_3d, EdgeCurve::Line) || exact_curve_supported(&s.curve_3d))
    {
        return ChartSplit::Unsupported;
    }
    // Admitted: from here on a decline is a failed certificate, unless only
    // a ruling admitted the face (see [`ChartSplit::widened`]).
    let parts = partition_admitted(
        surface,
        &carrier,
        &chart,
        orientation,
        boundary_pieces,
        sections,
        rank,
        reversed,
        face_id,
        tol,
    );
    if sections
        .iter()
        .any(|s| matches!(s.curve_3d, EdgeCurve::Line))
    {
        ChartSplit::widened(parts)
    } else {
        ChartSplit::admitted(parts)
    }
}

/// The certified partition of an admitted face, or `None`.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn partition_admitted(
    surface: &FaceSurface,
    carrier: &ChartCarrier,
    chart: &PeriodicChart,
    orientation: f64,
    boundary_pieces: Vec<(Piece, Side)>,
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    tol: f64,
) -> Option<Vec<SplitSubFace>> {
    let merge = (tol * 10.0).max(1e-6);

    let mut section_list: Vec<Piece> = Vec::new();
    for section in sections {
        section_list.extend(section_pieces(carrier, chart, section, tol)?);
    }

    // Nodes: boundary endpoints first (they carry the face's own vertices),
    // then section endpoints and seam cuts.
    let mut nodes: Vec<Node> = Vec::new();
    for piece in boundary_pieces
        .iter()
        .map(|(p, _)| p)
        .chain(section_list.iter())
    {
        let last = piece.poly.len() - 1;
        node_for(
            &mut nodes,
            piece.poly[0],
            piece.p3_a,
            piece.auth_a,
            merge,
            CHART_COPY,
        );
        node_for(
            &mut nodes,
            piece.poly[last],
            piece.p3_b,
            piece.auth_b,
            merge,
            CHART_COPY,
        );
    }
    // A node on one copy of a seam is a vertex of the seam edge, so it is a
    // node of the other copy too.
    let originals = nodes.len();
    for i in 0..originals {
        let n = nodes[i].clone();
        let Some(side) = chart.side_of(n.uv) else {
            continue;
        };
        let mirror = match side {
            Side::Left if chart.periodic_u => Point2::new(chart.u_hi, n.uv.y()),
            Side::Right if chart.periodic_u => Point2::new(chart.u_lo, n.uv.y()),
            Side::Bottom if chart.periodic_v => Point2::new(n.uv.x(), chart.v_hi),
            Side::Top if chart.periodic_v => Point2::new(n.uv.x(), chart.v_lo),
            Side::Left | Side::Right | Side::Bottom | Side::Top => continue,
        };
        node_for(&mut nodes, mirror, n.p3, n.authority, merge, CHART_COPY);
    }
    // Copies of one 3D point share the most authoritative position.
    for i in 0..nodes.len() {
        for j in 0..nodes.len() {
            if i != j
                && (nodes[i].p3 - nodes[j].p3).length() <= merge
                && nodes[j].authority > nodes[i].authority
            {
                nodes[i].p3 = nodes[j].p3;
                nodes[i].authority = nodes[j].authority;
            }
        }
    }
    // Nodes on a side sit exactly on it.
    for n in &mut nodes {
        if let Some(side) = chart.side_of(n.uv) {
            n.uv = match side {
                Side::Left => Point2::new(chart.u_lo, n.uv.y()),
                Side::Right => Point2::new(chart.u_hi, n.uv.y()),
                Side::Bottom => Point2::new(n.uv.x(), chart.v_lo),
                Side::Top => Point2::new(n.uv.x(), chart.v_hi),
            };
        }
    }
    // A ruling is emitted as the segment between its end nodes' 3D points
    // and the chart segment between their (snapped) chart points, so it is
    // measured again on those: each node within the tolerance of the
    // section's own end, and the emitted ends within the tolerance of the
    // ruling at either node's angle ([`nodes_share_a_ruling`]). A snap onto a
    // rim or a weld onto another node that moved an end further is declined.
    for piece in section_list
        .iter()
        .filter(|p| matches!(p.curve, EdgeCurve::Line))
    {
        let last = piece.poly.len() - 1;
        let (Some(a), Some(b)) = (
            emitted_node(&nodes, piece.poly[0], piece.p3_a, merge),
            emitted_node(&nodes, piece.poly[last], piece.p3_b, merge),
        ) else {
            decline!();
        };
        let (na, nb) = (&nodes[a], &nodes[b]);
        if !nodes_share_a_ruling(carrier, na, nb, tol)
            || !within_tol(carrier, na.p3, piece.p3_a, tol)
            || !within_tol(carrier, nb.p3, piece.p3_b, tol)
        {
            decline!();
        }
    }

    // Split boundary pieces at the nodes lying on their side.
    let mut edges: Vec<GraphEdge> = Vec::new();
    // Boundary graph edges on a rim: a side the chart does not wrap, which
    // is a genuine boundary of the face rather than a seam copy.
    let mut rim_edges: Vec<usize> = Vec::new();
    for (piece, side) in &boundary_pieces {
        let rim = match side {
            Side::Left | Side::Right => !chart.periodic_u,
            Side::Bottom | Side::Top => !chart.periodic_v,
        };
        // Parameter of a node on the side's curve, inside the traversal span.
        let parameter_of = |p: Point3| -> Option<f64> {
            let (lo, hi) = (piece.t_a.min(piece.t_b), piece.t_a.max(piece.t_b));
            match &piece.curve {
                EdgeCurve::Circle(circle) => {
                    let raw = circle.project(p);
                    Some(raw + TAU * ((0.5 * (lo + hi) - raw) / TAU).round())
                }
                EdgeCurve::Line => {
                    let (ns, ne) = if piece.t_b > piece.t_a {
                        (piece.p3_a, piece.p3_b)
                    } else {
                        (piece.p3_b, piece.p3_a)
                    };
                    let d = ne - ns;
                    let len2 = d.length_squared();
                    (len2 > 0.0).then(|| (p - ns).dot(d) / len2)
                }
                EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => None,
            }
        };
        let along = |p: Point2| match side {
            Side::Left | Side::Right => p.y(),
            Side::Bottom | Side::Top => p.x(),
        };
        let last = piece.poly.len() - 1;
        let (sa, sb) = (along(piece.poly[0]), along(piece.poly[last]));
        let mut inner: Vec<(f64, usize)> = nodes
            .iter()
            .enumerate()
            .filter(|(_, n)| chart.side_of(n.uv) == Some(*side))
            .map(|(i, n)| (along(n.uv), i))
            .filter(|&(s, _)| {
                (s - sa) * (s - sb) < 0.0 && (s - sa).abs() > 1e-9 && (s - sb).abs() > 1e-9
            })
            .collect();
        inner.compact_sort_by(|x, y| ((x.0 - sa) / (sb - sa)).total_cmp(&((y.0 - sa) / (sb - sa))));
        let na = node_for(
            &mut nodes,
            piece.poly[0],
            piece.p3_a,
            piece.auth_a,
            merge,
            CHART_COPY,
        );
        let nb = node_for(
            &mut nodes,
            piece.poly[last],
            piece.p3_b,
            piece.auth_b,
            merge,
            CHART_COPY,
        );
        let (lo, hi) = (piece.t_a.min(piece.t_b), piece.t_a.max(piece.t_b));
        let mut chain = vec![(piece.t_a, na)];
        for &(_, ni) in &inner {
            let Some(t) = parameter_of(nodes[ni].p3) else {
                decline!();
            };
            if !(t > lo && t < hi) {
                decline!();
            }
            chain.push((t, ni));
        }
        chain.push((piece.t_b, nb));
        let frac = |t: f64| (t - piece.t_a) / (piece.t_b - piece.t_a);
        for w in chain.windows(2) {
            let ((ta, a), (tb, b)) = (w[0], w[1]);
            if frac(tb) <= frac(ta) {
                decline!();
            }
            let poly: Vec<Point2> = (0..=8)
                .map(|k| {
                    let f = f64::from(k) / 8.0;
                    nodes[a].uv + (nodes[b].uv - nodes[a].uv) * f
                })
                .collect();
            // Line pieces carry their geometry in their endpoints.
            let (ta, tb) = if matches!(piece.curve, EdgeCurve::Line) {
                (0.0, 1.0)
            } else {
                (ta, tb)
            };
            if rim {
                rim_edges.push(edges.len());
            }
            edges.push(GraphEdge {
                piece: Piece {
                    t_a: ta,
                    t_b: tb,
                    p3_a: nodes[a].p3,
                    p3_b: nodes[b].p3,
                    poly,
                    ..piece.clone()
                },
                node_a: a,
                node_b: b,
            });
        }
    }
    for mut piece in section_list {
        let last = piece.poly.len() - 1;
        let a = node_for(
            &mut nodes,
            piece.poly[0],
            piece.p3_a,
            piece.auth_a,
            merge,
            CHART_COPY,
        );
        let b = node_for(
            &mut nodes,
            piece.poly[last],
            piece.p3_b,
            piece.auth_b,
            merge,
            CHART_COPY,
        );
        piece.poly[0] = nodes[a].uv;
        piece.poly[last] = nodes[b].uv;
        let section = GraphEdge {
            piece,
            node_a: a,
            node_b: b,
        };
        // A section re-tracing a rim edge of the face (a plane holding the
        // rim circle meets the face only along it) cuts nothing: the rim
        // already bounds the face there. Its coincident exact curve can never
        // be separated from the rim by the noding certificate, so it leaves
        // the arrangement. Anything not proven identical stays a piece.
        if rim_edges
            .iter()
            .any(|&r| section_retraces_rim(&section, &edges[r], tol))
        {
            log::debug!("periodic_face_chart: face {face_id:?}: a section re-traces a rim edge");
            continue;
        }
        edges.push(section);
    }

    let map = ChartMap::of_carrier(carrier);
    // A chart step `(du, dv)` moves at least `floor·|(du, dv)|` in 3D: the
    // smaller of the two metric scales, times the chord factor `2/π` of an
    // angle step up to `π`. On a cone two points `(u₁, v₁)`, `(u₂, v₂)` lie
    // `√(Δv² + 4 v₁v₂ cos²α sin²(Δu/2))` apart, so its scale is the
    // smallest radius `v cos α` over the band (admitted only on `v > 0`).
    let floor = std::f64::consts::FRAC_2_PI
        * match carrier {
            ChartCarrier::Torus(t) => (t.major_radius() - t.minor_radius()).min(t.minor_radius()),
            ChartCarrier::Cylinder(c) => c.radius().min(1.0),
            ChartCarrier::Cone(c) => {
                if chart.v_lo.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
                    decline!();
                }
                (chart.v_lo * c.half_angle().cos()).min(1.0)
            }
        };
    if floor.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        decline!();
    }
    let mismatch_cap = NODE_SNAP + 2.0 * merge / floor;
    let to_3d = |p: Point2| Some(carrier.evaluate(p.x(), p.y()));
    let face = FaceChart {
        surface,
        reversed,
        face_id,
        rank,
        orientation,
        map: &map,
        to_3d: &to_3d,
        cert: CertConfig {
            mismatch_cap,
            ball_cap: 100.0 * mismatch_cap,
            left_out: LEFT_OUT_SHARE * merge,
        },
        min_clearance: interior_clearance(tol) / floor,
    };
    if chart.periodic_u && matches!(carrier, ChartCarrier::Cylinder(_)) {
        split_overlapping_rings(carrier, &mut edges, &mut nodes, merge, tol)?;
    }
    let out = trace_subfaces(&face, &nodes, &edges)?;
    log::debug!(
        "periodic_face_chart: face {face_id:?} split into {} regions",
        out.len()
    );
    Some(out)
}

/// Whether `section` is the same exact arc as the rim boundary edge `rim`.
///
/// Both must be circle arcs between the same two nodes, with an
/// analytically coincident carrier (see [`circles_coincide`]) and the same
/// arc of it. The two arcs of a circle between two points have antipodal
/// midpoints, so agreeing midpoints select the same arc; the section then
/// lies within `tol` of the rim everywhere. Shared pave-block identity is
/// required when the section carries one.
fn section_retraces_rim(section: &GraphEdge, rim: &GraphEdge, tol: f64) -> bool {
    if section.piece.boundary || !rim.piece.boundary {
        return false;
    }
    if section
        .piece
        .pave_block_id
        .is_some_and(|id| rim.piece.pave_block_id != Some(id))
    {
        return false;
    }
    same_circle_arc(section, rim, tol)
}

/// A full plane/cylinder section and the shorter arcs emitted by an
/// adjacent coplanar face can cover the same part of a wall. A ring also
/// meets any axial sections at the ring's height. Node the ring at the
/// existing endpoints, retaining the shorter section wherever it already
/// carries that arc. The certificate still checks every resulting contact.
/// Only unkeyed section curves qualify, so no pave-block identity is lost.
fn split_overlapping_rings(
    carrier: &ChartCarrier,
    edges: &mut Vec<GraphEdge>,
    nodes: &mut Vec<Node>,
    merge: f64,
    tol: f64,
) -> Option<()> {
    let unkeyed_section =
        |edge: &GraphEdge| !edge.piece.boundary && edge.piece.pave_block_id.is_none();
    let span = |edge: &GraphEdge| (edge.piece.t_b - edge.piece.t_a).abs();
    let original_count = edges.len();
    for i in (0..original_count).rev() {
        let ring = &edges[i];
        let EdgeCurve::Circle(circle) = &ring.piece.curve else {
            continue;
        };
        if !unkeyed_section(ring)
            || (span(ring) - TAU).abs() > 1e-12
            || !edges.iter().any(|arc| {
                unkeyed_section(arc)
                    && span(arc) < TAU - 1e-12
                    && matches!(&arc.piece.curve, EdgeCurve::Circle(c) if circles_coincide(circle, c, tol))
            })
        {
            continue;
        }
        let subarcs = split_at_nodes(carrier, &ring.piece, nodes, merge, tol)?;
        edges.remove(i);
        for child in subarcs {
            if !edges
                .iter()
                .any(|arc| unkeyed_section(arc) && same_circle_arc(&child, arc, tol))
            {
                edges.push(child);
            }
        }
    }
    Some(())
}

fn same_circle_arc(a: &GraphEdge, b: &GraphEdge, tol: f64) -> bool {
    let same_nodes = (a.node_a == b.node_a && a.node_b == b.node_b)
        || (a.node_a == b.node_b && a.node_b == b.node_a);
    if !same_nodes {
        return false;
    }
    let (EdgeCurve::Circle(cs), EdgeCurve::Circle(cr)) = (&a.piece.curve, &b.piece.curve) else {
        return false;
    };
    if !circles_coincide(cs, cr, tol) {
        return false;
    }
    let (ss, sr) = (
        (a.piece.t_b - a.piece.t_a).abs(),
        (b.piece.t_b - b.piece.t_a).abs(),
    );
    // Each arc spans more than nothing and at most one full turn.
    let turn = TAU * (1.0 + 1e-12);
    if !(ss > 0.0 && sr > 0.0 && ss <= turn && sr <= turn) {
        return false;
    }
    if (ss * cs.radius() - sr * cr.radius()).abs() > tol {
        return false;
    }
    let mid = |p: &Piece| {
        p.curve
            .evaluate_with_endpoints(0.5 * (p.t_a + p.t_b), p.p3_a, p.p3_b)
    };
    (mid(&a.piece) - mid(&b.piece)).length() <= tol
}

/// Whether two circles coincide within `tol`: an analytic bound on the
/// distance from every point of `a` to `b`.
///
/// A point `p = c_a + r_a w` of `a` lies at height `h ≤ |Δc| + r_a sin θ`
/// over `b`'s plane (`θ` the angle between the normals) and at in-plane
/// radius within `h + |Δc| + |Δr|` of `r_b`, so its distance to `b` is at
/// most `3|Δc| + |Δr| + 2 r_a sin θ`.
fn circles_coincide(
    a: &remus_math::curves::Circle3D,
    b: &remus_math::curves::Circle3D,
    tol: f64,
) -> bool {
    let (na, nb) = (a.normal(), b.normal());
    let scale = na.length() * nb.length();
    if !(scale.is_finite() && scale > 0.0) {
        return false;
    }
    let sin_theta = na.cross(nb).length() / scale;
    let bound = 3.0 * (a.center() - b.center()).length()
        + (a.radius() - b.radius()).abs()
        + 2.0 * a.radius().max(b.radius()) * sin_theta;
    bound.is_finite() && bound <= tol
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI};

    use remus_math::curves::Circle3D;
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::nurbs::interpolate;
    use remus_math::surfaces::{CylindricalSurface, ToroidalSurface};
    use remus_math::vec::Vec3;
    use remus_topology::Topology;

    use super::*;

    fn torus() -> ToroidalSurface {
        ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 10.0, 2.0).unwrap()
    }

    fn pcurve() -> Curve2D {
        Curve2D::Line(
            Line2D::new(Point2::new(0.0, 0.0), remus_math::vec::Vec2::new(1.0, 0.0)).unwrap(),
        )
    }

    fn parallel(v: f64) -> EdgeCurve {
        EdgeCurve::Circle(
            Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, 2.0 * v.sin()),
                Vec3::new(0.0, 0.0, 1.0),
                10.0 + 2.0 * v.cos(),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        )
    }

    /// The meridian at major angle `u`, parameterised by the minor angle.
    fn meridian(u: f64) -> EdgeCurve {
        let radial = Vec3::new(u.cos(), u.sin(), 0.0);
        EdgeCurve::Circle(
            Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, 0.0) + radial * 10.0,
                radial.cross(Vec3::new(0.0, 0.0, 1.0)),
                2.0,
                radial,
            )
            .unwrap(),
        )
    }

    fn use_of(curve: EdgeCurve, trim: (f64, f64), forward: bool) -> OrientedPCurveEdge {
        let o = Point3::new(0.0, 0.0, 0.0);
        let (s, e) = (
            curve.evaluate_with_endpoints(trim.0, o, o),
            curve.evaluate_with_endpoints(trim.1, o, o),
        );
        let (start_3d, end_3d) = if forward { (s, e) } else { (e, s) };
        OrientedPCurveEdge {
            curve_3d: curve,
            trim: Some(trim),
            pcurve: pcurve(),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(0.0, 0.0),
            start_3d,
            end_3d,
            forward,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        }
    }

    /// The band `0 ≤ v ≤ π/3` of the torus, closed around `u`.
    fn band() -> Vec<OrientedPCurveEdge> {
        vec![
            use_of(parallel(0.0), (0.0, TAU), true),
            use_of(meridian(0.0), (0.0, FRAC_PI_3), true),
            use_of(parallel(FRAC_PI_3), (0.0, TAU), false),
            use_of(meridian(0.0), (0.0, FRAC_PI_3), false),
        ]
    }

    fn section(curve: EdgeCurve, trim: (f64, f64)) -> SectionEdge {
        let o = Point3::new(0.0, 0.0, 0.0);
        SectionEdge {
            start: curve.evaluate_with_endpoints(trim.0, o, o),
            end: curve.evaluate_with_endpoints(trim.1, o, o),
            curve_3d: curve,
            trim: Some(trim),
            pcurve_a: pcurve(),
            pcurve_b: pcurve(),
            start_uv_a: None,
            end_uv_a: None,
            start_uv_b: None,
            end_uv_b: None,
            target_face: None,
            pave_block_id: None,
        }
    }

    fn split(sections: &[SectionEdge], holes: bool) -> ChartSplit {
        let surface = FaceSurface::Torus(torus());
        split_periodic_face_by_chart(
            &surface,
            &band(),
            holes,
            sections,
            Rank::A,
            false,
            super::super::chart_arrangement::tests::dummy_face(),
            1e-7,
        )
    }

    /// On a cylinder of radius 1e-4, the exact ellipse `z = k·y` (local
    /// frame) from angle `−0.0005` to `0.4`: its start lies 5e-8 from the
    /// seam ruling, inside the 1e-7 tolerance, and it crosses the seam at
    /// angle 0. With `k = 1e5` the curve climbs 0.005 before the crossing, a
    /// real piece; with `k = 1` the stretch is 7e-8, under the tolerance.
    fn seam_start_pieces(k: f64) -> Vec<Piece> {
        let r = 1e-4_f64;
        let carrier = ChartCarrier::Cylinder(
            CylindricalSurface::with_ref_dir(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                r,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        );
        let chart = PeriodicChart {
            u_lo: 0.0,
            u_hi: TAU,
            v_lo: -20.0,
            v_hi: 20.0,
            periodic_u: true,
            periodic_v: false,
            v_angular: false,
        };
        // `P(u) = r cos u x + r sin u y + k r sin u z` is the ellipse with
        // major axis along `(0, r, k r)` at `t = u − π/2`.
        let major = Vec3::new(0.0, r, k * r);
        let a = major.length();
        let along = major * (1.0 / a);
        let normal = along.cross(Vec3::new(-1.0, 0.0, 0.0));
        let ellipse = remus_math::curves::Ellipse3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            normal,
            a,
            r,
            along,
        )
        .unwrap();
        let curve = EdgeCurve::Ellipse(ellipse);
        let (t0, t1) = (-0.0005 - FRAC_PI_2, 0.4 - FRAC_PI_2);
        let o = Point3::new(0.0, 0.0, 0.0);
        let (start, end) = (
            curve.evaluate_with_endpoints(t0, o, o),
            curve.evaluate_with_endpoints(t1, o, o),
        );
        let on = |u: f64| Point3::new(r * u.cos(), r * u.sin(), k * r * u.sin());
        assert!(
            (start - on(-0.0005)).length() < 1e-12 && (end - on(0.4)).length() < 1e-12,
            "{:?} {:?} / {:?} {:?}",
            start,
            on(-0.0005),
            end,
            on(0.4)
        );
        curve_pieces(
            &carrier,
            &chart,
            &CurveSpan {
                curve: &curve,
                t0,
                t1,
                start,
                end,
                pave_block_id: None,
            },
            1e-7,
        )
        .unwrap()
    }

    /// A section on a radius-0.01 wall from the `u = 0` seam ruling into
    /// positive `u`, whose start vertex lies 2e-6 back across the seam in
    /// angle (2e-8 in length): charted from the vertex its end would leave
    /// the chart, so it keeps the curve's own end on the seam line.
    #[test]
    fn a_vertex_a_hair_past_the_seam_keeps_the_end_on_it() {
        let r = 0.01_f64;
        let carrier = ChartCarrier::Cylinder(
            CylindricalSurface::with_ref_dir(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                r,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        );
        let chart = PeriodicChart {
            u_lo: 0.0,
            u_hi: TAU,
            v_lo: -20.0,
            v_hi: 20.0,
            periodic_u: true,
            periodic_v: false,
            v_angular: false,
        };
        // The ellipse `P(u) = r cos u x + r sin u y + r sin u z` at
        // `t = u − π/2`, from `u = 0` to `u = 0.4`.
        let major = Vec3::new(0.0, r, r);
        let a = major.length();
        let along = major * (1.0 / a);
        let normal = along.cross(Vec3::new(-1.0, 0.0, 0.0));
        let ellipse = remus_math::curves::Ellipse3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            normal,
            a,
            r,
            along,
        )
        .unwrap();
        let curve = EdgeCurve::Ellipse(ellipse);
        let (t0, t1) = (-FRAC_PI_2, 0.4 - FRAC_PI_2);
        let on = |u: f64| Point3::new(r * u.cos(), r * u.sin(), r * u.sin());
        let o = Point3::new(0.0, 0.0, 0.0);
        let end = curve.evaluate_with_endpoints(t1, o, o);
        let pieces = curve_pieces(
            &carrier,
            &chart,
            &CurveSpan {
                curve: &curve,
                t0,
                t1,
                start: on(-2e-6),
                end,
                pave_block_id: None,
            },
            1e-7,
        );
        assert!(pieces.is_some(), "the section is charted");
        let first = pieces.unwrap()[0].poly[0];
        assert!(
            chart.contains(first, 1e-9) && first.x().min(TAU - first.x()) < 1e-6,
            "the start stays on the seam line: {first:?}"
        );
    }

    /// A vertex farther than `1e-4` in the chart from the curve's own end is
    /// not taken, even where snapping it onto the seam would bring it within
    /// `1e-4`: a section from `u = 9.95e-5` keeps that start, its vertex at
    /// `u = −9e-7` left aside.
    #[test]
    fn a_vertex_far_from_the_curve_end_is_not_snapped_into_reach() {
        let r = 1.0_f64;
        let carrier = ChartCarrier::Cylinder(
            CylindricalSurface::with_ref_dir(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                r,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        );
        let chart = PeriodicChart {
            u_lo: 0.0,
            u_hi: TAU,
            v_lo: -20.0,
            v_hi: 20.0,
            periodic_u: true,
            periodic_v: false,
            v_angular: false,
        };
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            r,
        )
        .unwrap();
        let on = |u: f64| Point3::new(r * u.cos(), r * u.sin(), 0.0);
        let (t0, t1) = (circle.project(on(9.95e-5)), circle.project(on(0.4)));
        let curve = EdgeCurve::Circle(circle);
        let pieces = curve_pieces(
            &carrier,
            &chart,
            &CurveSpan {
                curve: &curve,
                t0,
                t1,
                start: on(-9e-7),
                end: on(0.4),
                pave_block_id: None,
            },
            1e-7,
        );
        assert!(pieces.is_some(), "the section is charted");
        let first = pieces.unwrap()[0].poly[0];
        assert!(
            (first.x() - 9.95e-5).abs() < 1e-12,
            "the start stays at the curve's own end: {first:?}"
        );
    }

    /// An end within tolerance of the seam is exempt from a cut only when
    /// the stretch it would drop is itself under the tolerance: a curve that
    /// leaves the seam line slowly but climbs 0.005 along it before crossing
    /// keeps that crossing (two pieces), while a 7e-8 stretch is dropped.
    #[test]
    fn a_seam_touch_drops_only_a_sub_tolerance_stretch() {
        let steep = seam_start_pieces(1e5);
        assert_eq!(steep.len(), 2, "the crossing 0.005 along the curve is cut");
        let (a, b) = (steep[0].p3_a, steep[0].p3_b);
        assert!(
            (a - b).length() > 4e-3,
            "the first piece is the climb to the seam"
        );
        let gentle = seam_start_pieces(1.0);
        assert_eq!(gentle.len(), 1, "a sub-tolerance stretch is no piece");
        let first = gentle[0].poly[0];
        // The snap writes the seam coordinate itself.
        assert!(
            [0.0, TAU].contains(&first.x()),
            "the exempt end sits on the seam line in the chart: {first:?}"
        );
    }

    #[test]
    fn a_rim_to_rim_meridian_is_certified() {
        let cut = section(meridian(PI), (0.0, FRAC_PI_3));
        let ChartSplit::Certified(parts) = split(&[cut], false) else {
            panic!("an admitted, cleanly cut band is certified");
        };
        assert_eq!(
            parts.len(),
            2,
            "the seam and the cut bound two chart regions"
        );
    }

    #[test]
    fn crossing_sections_on_an_admitted_band_are_uncertified_not_unsupported() {
        // A diagonal section crossing the meridian away from any node.
        let t = torus();
        let pts: Vec<Point3> = (0..=64)
            .map(|k| {
                let s = f64::from(k) / 64.0;
                t.evaluate(PI - 0.3 + 0.6 * s, FRAC_PI_3 * s)
            })
            .collect();
        let diagonal = section(
            EdgeCurve::NurbsCurve(interpolate(&pts, 3).unwrap()),
            (0.0, 1.0),
        );
        let cut = section(meridian(PI), (0.0, FRAC_PI_3));
        assert!(matches!(
            split(&[cut, diagonal], false),
            ChartSplit::Uncertified
        ));
    }

    #[test]
    fn faces_or_sections_outside_the_family_are_unsupported() {
        let cut = section(meridian(PI), (0.0, FRAC_PI_3));
        assert!(matches!(
            split(std::slice::from_ref(&cut), true),
            ChartSplit::Unsupported
        ));
        let mut line = cut;
        line.curve_3d = EdgeCurve::Line;
        line.trim = None;
        assert!(matches!(split(&[line], false), ChartSplit::Unsupported));
        assert!(matches!(split(&[], false), ChartSplit::Unsupported));
    }

    /// A plane holding a rim circle meets the band only along that rim
    /// (the walking-stick foot's R20 band resize: the tool cap lies on the
    /// fillet's equator rim). Such sections cut nothing; their exact curves
    /// coincide with the rim, so the noding certificate cannot separate them
    /// and the admitted face was refused as uncertified.
    #[test]
    fn sections_retracing_a_rim_are_not_cuts() {
        let halves = [
            section(parallel(0.0), (0.0, PI)),
            section(parallel(0.0), (PI, TAU)),
        ];
        let ChartSplit::Certified(parts) = split(&halves, false) else {
            panic!("rim re-traces leave the band whole and certified");
        };
        assert_eq!(parts.len(), 1, "a rim re-trace splits nothing");
        let top = [section(parallel(FRAC_PI_3), (0.0, TAU))];
        let ChartSplit::Certified(parts) = split(&top, false) else {
            panic!("a whole-rim re-trace leaves the band whole and certified");
        };
        assert_eq!(parts.len(), 1);
    }

    /// A rim re-trace leaves the arrangement; a genuine cut stays in it.
    #[test]
    fn a_rim_retrace_beside_a_real_cut_keeps_the_cut() {
        let sections = [
            section(parallel(0.0), (0.0, PI)),
            section(parallel(0.0), (PI, TAU)),
            section(meridian(PI), (0.0, FRAC_PI_3)),
        ];
        let ChartSplit::Certified(parts) = split(&sections, false) else {
            panic!("the meridian cut is certified");
        };
        assert_eq!(parts.len(), 2, "the seam and the cut bound two regions");
    }

    /// A parallel off the rim by more than the tolerance is a genuine
    /// section, never a re-trace: it is not dropped as one.
    #[test]
    fn a_parallel_just_off_the_rim_is_not_a_retrace() {
        let off = [
            section(parallel(1e-4), (0.0, PI)),
            section(parallel(1e-4), (PI, TAU)),
        ];
        assert!(!matches!(
            split(&off, false),
            ChartSplit::Certified(ref parts) if parts.len() == 1
        ));
    }

    fn graph_edge(
        curve: EdgeCurve,
        t: (f64, f64),
        nodes: (usize, usize),
        boundary: bool,
    ) -> GraphEdge {
        let o = Point3::new(0.0, 0.0, 0.0);
        GraphEdge {
            piece: Piece {
                p3_a: curve.evaluate_with_endpoints(t.0, o, o),
                p3_b: curve.evaluate_with_endpoints(t.1, o, o),
                curve,
                t_a: t.0,
                t_b: t.1,
                auth_a: Authority::Boundary,
                auth_b: Authority::Boundary,
                poly: Vec::new(),
                pave_block_id: None,
                source_topo_edge: None,
                boundary,
            },
            node_a: nodes.0,
            node_b: nodes.1,
        }
    }

    #[test]
    fn only_the_same_arc_of_a_coincident_circle_is_a_retrace() {
        let tol = 1e-7;
        let rim = graph_edge(parallel(0.0), (0.0, PI), (0, 1), true);
        // The same arc, traversed either way.
        let same = graph_edge(parallel(0.0), (PI, 0.0), (1, 0), false);
        assert!(section_retraces_rim(&same, &rim, tol));
        // The complementary arc between the same two nodes.
        let other_half = graph_edge(parallel(0.0), (PI, TAU), (1, 0), false);
        assert!(!section_retraces_rim(&other_half, &rim, tol));
        // A circle off the rim by 1e-6 (> tol).
        let off = graph_edge(parallel(5e-7), (0.0, PI), (0, 1), false);
        assert!(!section_retraces_rim(&off, &rim, tol));
        // A different node pair, a boundary piece, or a foreign pave block.
        assert!(!section_retraces_rim(
            &graph_edge(parallel(0.0), (0.0, PI), (0, 2), false),
            &rim,
            tol
        ));
        assert!(!section_retraces_rim(
            &graph_edge(parallel(0.0), (0.0, PI), (0, 1), true),
            &rim,
            tol
        ));
        let mut foreign = graph_edge(parallel(0.0), (0.0, PI), (0, 1), false);
        foreign.piece.pave_block_id = Some(7);
        assert!(!section_retraces_rim(&foreign, &rim, tol));
        // A tilted circle through the same rim points is not the rim.
        let tilted = EdgeCurve::Circle(
            Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 1e-3, 1.0),
                12.0,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        );
        assert!(!section_retraces_rim(
            &graph_edge(tilted, (0.0, PI), (0, 1), false),
            &rim,
            tol
        ));
    }

    /// The frustum lateral `r(z) = 2 + z`, `z ∈ [−0.5, 0.5]` (apex
    /// `(0, 0, −2)`, half-angle 45°), seam on `+x`: bottom rim, seam up,
    /// top rim back, seam down.
    fn frustum() -> (FaceSurface, Vec<OrientedPCurveEdge>) {
        use remus_math::surfaces::ConicalSurface;
        let cone = ConicalSurface::new(
            Point3::new(0.0, 0.0, -2.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        let rim = |z: f64| {
            EdgeCurve::Circle(
                Circle3D::new_with_ref(
                    Point3::new(0.0, 0.0, z),
                    Vec3::new(0.0, 0.0, 1.0),
                    2.0 + z,
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
            )
        };
        let (bot, top) = (Point3::new(1.5, 0.0, -0.5), Point3::new(2.5, 0.0, 0.5));
        let seam = |forward: bool| OrientedPCurveEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve: pcurve(),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(0.0, 0.0),
            start_3d: if forward { bot } else { top },
            end_3d: if forward { top } else { bot },
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        };
        let boundary = vec![
            use_of(rim(-0.5), (0.0, TAU), true),
            seam(true),
            use_of(rim(0.5), (0.0, TAU), false),
            seam(false),
        ];
        (FaceSurface::Cone(cone), boundary)
    }

    /// An interpolated curve through exact frustum points `(θ(s), z(s))`.
    fn frustum_curve(theta: (f64, f64), z: (f64, f64)) -> SectionEdge {
        let pts: Vec<Point3> = (0..=32)
            .map(|k| {
                let s = f64::from(k) / 32.0;
                let (t, h) = (theta.0 + (theta.1 - theta.0) * s, z.0 + (z.1 - z.0) * s);
                Point3::new((2.0 + h) * t.cos(), (2.0 + h) * t.sin(), h)
            })
            .collect();
        section(
            EdgeCurve::NurbsCurve(interpolate(&pts, 3).unwrap()),
            (0.0, 1.0),
        )
    }

    /// B270: a frustum lateral notched from its top rim by a slanted side
    /// that crosses the seam mid-band, a parallel arc at `z = 0` and a
    /// second slanted side. The cone chart is the cone's own `(u, v)`; the
    /// notch straddles the seam, so it is emitted as the chart pieces on
    /// either side of it, beside the notched annulus: three regions.
    #[test]
    fn a_cone_notch_straddling_the_seam_is_certified_in_three_pieces() {
        let (surface, boundary) = frustum();
        let side_a = frustum_curve((-0.3, 0.3), (0.5, 0.0));
        let arc = section(
            EdgeCurve::Circle(
                Circle3D::new_with_ref(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    2.0,
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
            ),
            (0.3, 1.2),
        );
        let side_b = frustum_curve((1.2, 1.0), (0.0, 0.5));
        let ChartSplit::Certified(parts) = split_periodic_face_by_chart(
            &surface,
            &boundary,
            false,
            &[side_a, arc, side_b],
            Rank::A,
            false,
            super::super::chart_arrangement::tests::dummy_face(),
            1e-7,
        ) else {
            panic!("the straddling notch is certified");
        };
        assert_eq!(parts.len(), 3, "annulus plus the notch on each seam side");
        // Every chart node is the cone's own parameter of its 3D point.
        let FaceSurface::Cone(cone) = &surface else {
            unreachable!()
        };
        for part in &parts {
            for e in &part.outer_wire {
                for (uv, p) in [(e.start_uv, e.start_3d), (e.end_uv, e.end_3d)] {
                    let (u, v) = cone.project_point(p);
                    let du = (uv.x() - u).rem_euclid(TAU);
                    assert!(du.min(TAU - du) < 1e-9 && (uv.y() - v).abs() < 1e-9);
                }
            }
        }
        // The notch pieces lie between the arc and the top rim; the annulus
        // reaches the bottom rim.
        let low: Vec<bool> = parts
            .iter()
            .map(|p| p.outer_wire.iter().any(|e| e.start_3d.z() < -0.4))
            .collect();
        assert_eq!(low.iter().filter(|&&b| b).count(), 1);
    }

    /// The same notched frustum carried on the lower nappe (`v < 0`) of the
    /// reversed-axis cone. There `evaluate` does not invert `project_point`
    /// (it answers the opposite generator), so the chart's interior points
    /// would land half a turn away: the face is outside the chart family.
    #[test]
    fn a_cone_face_below_its_apex_is_unsupported() {
        let (surface, boundary) = frustum();
        let FaceSurface::Cone(cone) = &surface else {
            unreachable!()
        };
        let lower = FaceSurface::Cone(cone.with_reversed_axis());
        let FaceSurface::Cone(reversed) = &lower else {
            unreachable!()
        };
        assert!(reversed.project_point(Point3::new(2.5, 0.0, 0.5)).1 < 0.0);
        let side_a = frustum_curve((-0.3, 0.3), (0.5, 0.0));
        let side_b = frustum_curve((1.2, 1.0), (0.0, 0.5));
        let arc = section(
            EdgeCurve::Circle(
                Circle3D::new_with_ref(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    2.0,
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
            ),
            (0.3, 1.2),
        );
        assert!(matches!(
            split_periodic_face_by_chart(
                &lower,
                &boundary,
                false,
                &[side_a, arc, side_b],
                Rank::A,
                false,
                super::super::chart_arrangement::tests::dummy_face(),
                1e-7,
            ),
            ChartSplit::Unsupported
        ));
    }

    /// A band reaching the apex has no metric floor: the cone chart declines.
    #[test]
    fn a_cone_band_through_its_apex_is_not_certified() {
        use remus_math::surfaces::ConicalSurface;
        let cone = ConicalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        let carrier = ChartCarrier::Cone(cone);
        let chart = PeriodicChart {
            u_lo: 0.0,
            u_hi: TAU,
            v_lo: -1.0,
            v_hi: 1.0,
            periodic_u: true,
            periodic_v: false,
            v_angular: false,
        };
        assert!(
            partition_admitted(
                &FaceSurface::Cone(match &carrier {
                    ChartCarrier::Cone(c) => c.clone(),
                    ChartCarrier::Torus(_) | ChartCarrier::Cylinder(_) => unreachable!(),
                }),
                &carrier,
                &chart,
                1.0,
                Vec::new(),
                &[],
                Rank::A,
                false,
                super::super::chart_arrangement::tests::dummy_face(),
                1e-7,
            )
            .is_none()
        );
    }

    /// A straight section's chart ends, `((u0, v0), (u1, v1))`.
    type ChartSegment = ((f64, f64), (f64, f64));

    /// The chart split of the closed unit-cylinder band
    /// (`chart_trim::fixtures::wall(Trim::None)`, `v ∈ [0, 4]`, seam at
    /// `u = 0`) by straight sections from `ends` (chart `(u, v)` pairs).
    fn split_band_by_lines(ends: &[ChartSegment]) -> ChartSplit {
        split_band_of_radius_by_lines(1.0, ends)
    }

    /// [`split_band_by_lines`] on the band of `radius`.
    fn split_band_of_radius_by_lines(radius: f64, ends: &[ChartSegment]) -> ChartSplit {
        split_band_at_by_lines(radius, 0.0, ends)
    }

    /// [`split_band_of_radius_by_lines`] on the band whose cylinder's origin
    /// is at `z = height`.
    fn split_band_at_by_lines(radius: f64, height: f64, ends: &[ChartSegment]) -> ChartSplit {
        use crate::chart_trim::fixtures::{Trim, wall_at};
        split_wall_by_lines(wall_at(Trim::None, radius, height), ends)
    }

    /// The sections `ends` (chart `(u, v)` pairs) as straight lines across
    /// the face of `wall`, split by the periodic chart.
    fn split_wall_by_lines(
        (topo, face, cyl): (Topology, FaceId, CylindricalSurface),
        ends: &[ChartSegment],
    ) -> ChartSplit {
        let data = topo.face(face).unwrap();
        let surface = data.surface().clone();
        let points = super::super::conversion::collect_wire_points(&topo, data.outer_wire());
        let boundary = super::super::conversion::boundary_edges_to_pcurve(
            &topo,
            data.outer_wire(),
            &surface,
            &points,
            None,
        )
        .unwrap();
        let sections: Vec<SectionEdge> = ends
            .iter()
            .map(|&((u0, v0), (u1, v1))| SectionEdge {
                curve_3d: EdgeCurve::Line,
                trim: None,
                pcurve_a: pcurve(),
                pcurve_b: pcurve(),
                start: cyl.evaluate(u0, v0),
                end: cyl.evaluate(u1, v1),
                start_uv_a: None,
                end_uv_a: None,
                start_uv_b: None,
                end_uv_b: None,
                target_face: None,
                pave_block_id: None,
            })
            .collect();
        split_periodic_face_by_chart(
            &surface,
            &boundary,
            false,
            &sections,
            Rank::A,
            false,
            face,
            1e-7,
        )
    }

    /// A rim-to-rim segment on a band of radius 1e6 whose ends sit at the
    /// angles `2 ± 4e-7` passes within 8e-8 of the carrier at its middle,
    /// but a ruling at one angle through both ends would move each by 0.4
    /// model units, far past the tolerance: the chart cannot place it, and
    /// the face stays with the established split. With a true ruling at
    /// angle 2 in its place, the two rulings are certified.
    #[test]
    fn a_large_radius_segment_across_rulings_is_not_snapped_onto_one() {
        let skew = split_band_of_radius_by_lines(
            1e6,
            &[
                ((2.0 - 4e-7, 0.0), (2.0 + 4e-7, 4.0)),
                ((4.0, 0.0), (4.0, 4.0)),
            ],
        );
        assert!(
            matches!(skew, ChartSplit::Unsupported),
            "a segment 0.4 off any one ruling is never placed on one",
        );
        let straight = split_band_of_radius_by_lines(
            1e6,
            &[((2.0, 0.0), (2.0, 4.0)), ((4.0, 0.0), (4.0, 4.0))],
        );
        assert!(matches!(straight, ChartSplit::Certified(_)));
    }

    /// Review of #2173 round 2, finding 3: on a band of radius 12.5 a
    /// segment whose ends sit at the angles `2 ± 4e-7` would move each end
    /// 5e-6 onto one ruling. It is refused with the cylinder at the origin
    /// and with it translated to `z = 1e9`, where an allowance read from the
    /// world coordinates' magnitude (1.4e-5) admitted it. True rulings are
    /// certified at the origin; round 5: at `z = 1e9` the coordinates
    /// themselves are rounded at 1.2e-7, past the tolerance, so they are
    /// declined there too.
    #[test]
    fn a_segment_across_rulings_far_from_the_origin_is_not_snapped_onto_one() {
        for height in [0.0, 1e9] {
            let skew = split_band_at_by_lines(
                12.5,
                height,
                &[
                    ((2.0 - 4e-7, 0.0), (2.0 + 4e-7, 4.0)),
                    ((4.0, 0.0), (4.0, 4.0)),
                ],
            );
            assert!(
                matches!(skew, ChartSplit::Unsupported),
                "a segment 5e-6 off any one ruling is never placed on one at z = {height}",
            );
            let straight = split_band_at_by_lines(
                12.5,
                height,
                &[((2.0, 0.0), (2.0, 4.0)), ((4.0, 0.0), (4.0, 4.0))],
            );
            if height > 0.0 {
                assert!(
                    matches!(straight, ChartSplit::Unsupported),
                    "no ruling is certified at z = {height}, where the tolerance is not resolved"
                );
            } else {
                assert!(
                    matches!(straight, ChartSplit::Certified(_)),
                    "rulings are certified at z = {height}"
                );
            }
        }
    }

    /// Review of #2173 round 3, finding 4: a radius-12.5 band at heights
    /// `6e6` to `6e6 + 4` above its cylinder's origin, a segment whose ends
    /// sit at the angles `2 ± 1.2e-8`: placing it on one ruling moves each
    /// end 1.5e-7, past the 1e-7 tolerance. The rounding of reading the ends
    /// at that height (8.5e-8) once widened the tolerance and admitted it;
    /// it is now taken from the tolerance, so the segment is refused.
    #[test]
    fn a_ruling_allowance_is_taken_from_the_tolerance() {
        use crate::chart_trim::fixtures::band_raised;
        let rise = 6e6;
        let skew = split_wall_by_lines(
            band_raised(12.5, rise),
            &[
                ((2.0 - 1.2e-8, rise), (2.0 + 1.2e-8, rise + 4.0)),
                ((4.0, rise), (4.0, rise + 4.0)),
            ],
        );
        assert!(
            matches!(skew, ChartSplit::Unsupported),
            "a segment 1.5e-7 off any one ruling is never placed on one",
        );
    }

    /// The two nodes of one ruling can be charted a bit apart (#2786: 8.55
    /// and a neighbour a step or two down, on a radius-14 wall), which moves no
    /// end by more than its rounding. Whether they share the ruling is read
    /// from how far the emitted ends stand off it in model units, at either
    /// node's angle: half the tolerance is one ruling, three times it is not,
    /// and an angle that is nothing on a unit cylinder is not one a million
    /// across.
    #[test]
    fn nodes_a_rounding_apart_share_their_ruling() {
        let share = |radius: f64, u: (f64, f64)| {
            let cyl = CylindricalSurface::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                radius,
            )
            .unwrap();
            let node = |u: f64, v: f64| Node {
                uv: Point2::new(u, v),
                p3: cyl.evaluate(u, v),
                authority: Authority::SectionEnd,
            };
            let (a, b) = (node(u.0, 0.0), node(u.1, 24.0));
            let carrier = ChartCarrier::Cylinder(cyl.clone());
            let there = nodes_share_a_ruling(&carrier, &a, &b, 1e-7);
            assert_eq!(there, nodes_share_a_ruling(&carrier, &b, &a, 1e-7));
            there
        };
        let u = 8.552_204_107_337_044_f64;
        assert!(share(14.0, (u, u)));
        assert!(share(14.0, (u, u.next_down().next_down())));
        assert!(share(14.0, (u, u + 0.5e-7 / 14.0)));
        assert!(!share(14.0, (u, u + 3e-7 / 14.0)));
        assert!(share(1.0, (u, u + 1e-9)));
        assert!(!share(1e6, (u, u + 1e-9)));
    }

    /// Two rim-to-rim rulings (a block's sides cutting a boss wall) split the
    /// closed band into the two walls between them, certified: the wall
    /// `u ∈ [2, 4]`, and the one across the seam, emitted as its chart
    /// pieces either side of it.
    #[test]
    fn rulings_across_a_cylinder_band_are_certified() {
        let split = split_band_by_lines(&[((2.0, 0.0), (2.0, 4.0)), ((4.0, 0.0), (4.0, 4.0))]);
        let ChartSplit::Certified(parts) = split else {
            panic!("the band's split is certified");
        };
        assert_eq!(parts.len(), 3);
    }

    /// A straight section admitted the face only past the established family,
    /// so every ruling the chart cannot place leaves the face unsupported,
    /// never reported uncertified: a chord off the carrier (its middle inside
    /// the cylinder), a ruling on the seam (the chart cannot tell its copies
    /// apart), one leaving the band, and one ending inside the face.
    #[test]
    fn straight_sections_the_chart_cannot_place_stay_unsupported() {
        for ends in [
            ((1.0, 0.0), (2.0, 4.0)),
            ((0.0, 0.0), (0.0, 4.0)),
            ((2.0, 0.0), (2.0, 5.0)),
            ((2.0, 1.0), (2.0, 3.0)),
        ] {
            let split = split_band_by_lines(&[ends]);
            assert!(matches!(split, ChartSplit::Unsupported), "{ends:?}");
        }
    }

    /// Review of #2173, round 4: on the closed unit band `v ∈ [0, 4]`, a
    /// ruling at `u = 2` from `v = -5e-7` to `v = 4 + 5e-7` lies on the
    /// carrier, and was measured on those heights; the chart then snapped
    /// its end nodes onto the rims, so its p-curve ended at `v = 0` and
    /// `v = 4` while its 3D ends stayed five times the 1e-7 tolerance
    /// outside the face, and the three pieces were certified. It is now
    /// measured on the snapped nodes and declined. Ends `5e-8` outside the
    /// rims, within the tolerance, are certified as the exact rulings are.
    #[test]
    fn a_ruling_snapped_onto_the_rims_past_its_tolerance_is_declined() {
        let past =
            split_band_by_lines(&[((2.0, -5e-7), (2.0, 4.0 + 5e-7)), ((4.0, 0.0), (4.0, 4.0))]);
        assert!(
            matches!(past, ChartSplit::Unsupported),
            "a ruling 5e-7 past the rims is never snapped onto them",
        );
        let within =
            split_band_by_lines(&[((2.0, -5e-8), (2.0, 4.0 + 5e-8)), ((4.0, 0.0), (4.0, 4.0))]);
        let ChartSplit::Certified(parts) = within else {
            panic!("a ruling within the tolerance of the rims is certified");
        };
        assert_eq!(parts.len(), 3);
    }

    /// Review of #2179: `count` rulings at `u = 2` on the radius-10 band
    /// `v ∈ [0, 4]`, the `i`-th from `v = i · 2e-12` (all within the
    /// tolerance of the rim, so welded onto the same two nodes from distinct
    /// 3D starts), and the coincident-piece check's key comparisons.
    fn welded_rulings(count: u32) -> (ChartSplit, u64) {
        let ends: Vec<ChartSegment> = (0..count)
            .map(|i| ((2.0, f64::from(i) * 2e-12), (2.0, 4.0)))
            .collect();
        let _ = crate::perf::take_chart_coincidence_comparisons();
        let split = split_band_of_radius_by_lines(10.0, &ends);
        (split, crate::perf::take_chart_coincidence_comparisons())
    }

    /// Review of #2179: the coincident-piece check compared every pair of
    /// straight pieces sharing their two nodes, so 20 000 rulings welded
    /// onto one node pair cost 199 990 000 end point comparisons before the
    /// certificate ran (whose own budget is 2 000 000 pairs). It now sorts
    /// the pieces' keys: the comparisons grow as `n log n`, not `n²`. No
    /// two of these rulings are one segment, so the check passes them all
    /// on to the certificate, which never certifies them.
    #[test]
    fn scaling_rulings_welded_onto_one_node_pair_are_checked_in_n_log_n() {
        let (small, at_5k) = welded_rulings(5_000);
        let (large, at_20k) = welded_rulings(20_000);
        for split in [small, large] {
            assert!(!matches!(split, ChartSplit::Certified(_)));
        }
        // n log2 n is 61 000 and 286 000; the old pair scan was 12.5e6 and
        // 2e8.
        assert!(at_5k > 0 && at_5k < 5_000 * 32, "{at_5k} comparisons");
        assert!(at_20k < 20_000 * 32, "{at_20k} comparisons");
        assert!(
            at_20k < 5 * at_5k,
            "{at_5k} and {at_20k} comparisons for 5 000 and 20 000 rulings"
        );
    }
}
