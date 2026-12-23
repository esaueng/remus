//! Boundary wires of an analytic curved face as outlines in the surface's
//! own `(u, v)` chart.
//!
//! A cylinder wall an earlier cut left with a HOLE (an inner wire that closes
//! in the chart) or a BAY (an outer wire that is not a chart rectangle) is no
//! longer described by a height band and an angular gap. The section-pave
//! pass ([`crate::pave_filler::section_paves`]) and the ray-cast classifier
//! both need the face's true region there; this module samples a wire once
//! and answers the two questions they ask of it: is a chart point inside the
//! outline, and how far is a model point from it.
//! Every chord carries a whole-interval deviation bound; NURBS bounds reuse
//! the rounding-inclusive Bernstein certificates in `remus_math`. When a
//! bound is unavailable the outline cannot authorize section exclusion.
//!
//! The outline is lifted CONTINUOUSLY along the wire, so a seam-cut wall's
//! outer wire (which runs its seam edge once at each end of the period)
//! closes into one polygon, and a hole straddling the chart seam stays one
//! polygon. A wire that winds a period (a band rim, a loop around a sphere
//! pole) does not close and has no outline.

use std::f64::consts::TAU;

use remus_math::compact_sort::CompactSort;
use remus_math::context::OperationContext;
use remus_math::nurbs::knot_ops::curve_split;
use remus_math::nurbs::{NurbsCurve, reuse::bound_curve_position};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::WireId;

use crate::builder::classify_2d::point_in_polygon_2d;
use crate::builder::plane_frame::PlaneFrame;
use crate::periodic_chart::unwrap_near;

/// Samples per wire edge.
pub const SAMPLES_PER_EDGE: usize = 24;

/// Chart distance within which an outline sample counts as lying on a side
/// of the outline's bounding rectangle.
const RECTANGLE_EPS: f64 = 1e-7;

/// One wire of a curved face, sampled and lifted into the surface's chart.
#[derive(Debug, Clone)]
pub struct ChartLoop {
    /// Outline lifted continuously into `(u, v)`; closed implicitly.
    pub uv: Vec<Point2>,
    /// The same outline in model space.
    pub pts: Vec<Point3>,
    /// Lower chart bound of `uv`.
    pub lo: Point2,
    /// Upper chart bound of `uv`.
    pub hi: Point2,
    /// Whole-interval upper bound on the outline's chord error, in model
    /// units. Infinity means unavailable: no exclusion may rely on it.
    pub sagitta: f64,
}

/// Continuous enclosure about a parameter-matched polyline. For NURBS the
/// existing outward-rounded rational Bernstein certificate covers EVERY
/// common knot span, including spans between all the polyline's samples.
/// No sampled midpoint is evidence of a bound. An unavailable certificate
/// deliberately makes boundary proximity undecidable for all points.
fn polyline_error(curve: &EdgeCurve, parameters: &[f64], points: &[Point3]) -> Option<f64> {
    let step = parameters
        .windows(2)
        .map(|w| (w[1] - w[0]).abs())
        .fold(0.0, f64::max);
    let bound = match curve {
        EdgeCurve::Line => 0.0,
        EdgeCurve::Circle(c) if step <= TAU => {
            // Exact maximum distance to an arc chord, evaluated without
            // subtracting nearly equal numbers.
            2.0 * c.radius() * (step * 0.25).sin().powi(2)
        }
        EdgeCurve::Ellipse(e) => {
            // Linear interpolation remainder: max |c''| * step² / 8.
            e.semi_major().max(e.semi_minor()) * step.powi(2) / 8.0
        }
        EdgeCurve::NurbsCurve(n) => {
            let mut parameters = parameters.to_vec();
            let mut points = points.to_vec();
            // A stored trim can traverse the native domain backwards;
            // Bernstein comparison consumes an increasing interval.
            if parameters[0] > *parameters.last()? {
                parameters.reverse();
                points.reverse();
            }
            let mut knots = vec![parameters[0]];
            knots.extend_from_slice(&parameters);
            knots.push(*parameters.last()?);
            let weights = vec![1.0; points.len()];
            let polyline = NurbsCurve::new(1, knots, points, weights).ok()?;
            bound_curve_position(
                n,
                &polyline,
                (parameters[0], *parameters.last()?),
                1_000_000,
                &OperationContext::default(),
            )
            .ok()?
        }
        EdgeCurve::Circle(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
    };
    let scale = points
        .iter()
        .flat_map(|p| p.0)
        .fold(1.0_f64, |s, x| s.max(x.abs()));
    let bound = (bound + 1e-14 * scale).next_up();
    bound.is_finite().then_some(bound)
}

impl ChartLoop {
    /// Bytes the outline's points hold on the heap.
    pub(crate) const fn heap_bytes(&self) -> usize {
        self.uv.len() * std::mem::size_of::<Point2>()
            + self.pts.len() * std::mem::size_of::<Point3>()
    }

    /// Whether some periodic image of chart point `(u, v)` lies inside the
    /// outline (even-odd). `u` is always periodic; `v` only on a torus.
    pub fn contains(&self, (u, v): (f64, f64), v_periodic: bool) -> bool {
        let first_u = u + TAU * ((self.lo.x() - u) / TAU).ceil();
        let first_v = if v_periodic {
            v + TAU * ((self.lo.y() - v) / TAU).ceil()
        } else {
            v
        };
        // Whole periods between the first image and the outline's far side.
        let images = |first: f64, hi: f64, periodic: bool| -> i32 {
            if first > hi {
                0
            } else if periodic {
                #[allow(clippy::cast_possible_truncation)]
                let extra = ((hi - first) / TAU).floor() as i32;
                extra.saturating_add(1)
            } else {
                1
            }
        };
        let count_v = if v_periodic {
            images(first_v, self.hi.y(), true)
        } else {
            1
        };
        for i in 0..images(first_u, self.hi.x(), true) {
            for j in 0..count_v {
                let image = Point2::new(
                    f64::from(i).mul_add(TAU, first_u),
                    f64::from(j).mul_add(TAU, first_v),
                );
                if point_in_polygon_2d(image, &self.uv) {
                    return true;
                }
            }
        }
        false
    }

    /// Model-space distance from `p` to the outline.
    pub fn distance(&self, p: Point3) -> f64 {
        let n = self.pts.len();
        let mut best = f64::INFINITY;
        for i in 0..n {
            let (a, b) = (self.pts[i], self.pts[(i + 1) % n]);
            let ab = b - a;
            let len_sq = ab.length_squared();
            let foot = if len_sq > 0.0 {
                a + ab * ((p - a).dot(ab) / len_sq).clamp(0.0, 1.0)
            } else {
                a
            };
            best = best.min((p - foot).length());
        }
        best
    }

    /// Whether the outline is its own bounding rectangle in the chart: every
    /// sample lies on one of the rectangle's sides.
    pub fn is_chart_rectangle(&self) -> bool {
        self.uv.iter().all(|q| {
            (q.x() - self.lo.x()).abs() <= RECTANGLE_EPS
                || (q.x() - self.hi.x()).abs() <= RECTANGLE_EPS
                || (q.y() - self.lo.y()).abs() <= RECTANGLE_EPS
                || (q.y() - self.hi.y()).abs() <= RECTANGLE_EPS
        })
    }
}

/// Candidate interior points of a face bounded by `loops` (the outer
/// outline first, then its holes), in the chart, on `columns` chart lines
/// `u = const` evenly spaced across the outer outline's box.
///
/// First, on each column, the middle of the longest stretch of the line
/// inside the outer outline alone (even–odd over its crossings), longest
/// first: holes ignored, so a column a hole crosses can offer a point in
/// the hole. Then the middle of every stretch of each column inside the
/// outer outline and outside every hole (even–odd over all their
/// crossings, each hole read at every periodic image of the line within its
/// own lift), longest first, less any point already offered. The first
/// list never depends on the holes, so adding the second only adds
/// candidates after it.
///
/// Candidates only, read off the sampled outlines: a caller that needs a
/// point on the face decides each one before using it.
pub fn column_middles(loops: &[ChartLoop], columns: usize) -> Vec<(f64, f64)> {
    let Some(outer) = loops.first() else {
        return Vec::new();
    };
    // Where the chart line `u` crosses `outline`.
    let crossings = |outline: &ChartLoop, u: f64, levels: &mut Vec<f64>| {
        let n = outline.uv.len();
        for i in 0..n {
            let (a, b) = (outline.uv[i], outline.uv[(i + 1) % n]);
            if (a.x() <= u) != (b.x() <= u) {
                levels.push((u - a.x()).mul_add((b.y() - a.y()) / (b.x() - a.x()), a.y()));
            }
        }
    };
    // The stretches between consecutive pairs of sorted `levels`, as
    // `(length, middle)`.
    let stretches = |levels: &mut Vec<f64>, u: f64| {
        levels.compact_sort_by(f64::total_cmp);
        levels
            .chunks_exact(2)
            .map(|pair| {
                (
                    pair[1] - pair[0],
                    (u, 0.5f64.mul_add(pair[1] - pair[0], pair[0])),
                )
            })
            .filter(|&(length, _)| length > 0.0)
            .collect::<Vec<_>>()
    };
    let mut longest: Vec<(f64, (f64, f64))> = Vec::with_capacity(columns);
    let mut every: Vec<(f64, (f64, f64))> = Vec::new();
    for k in 0..columns {
        #[allow(clippy::cast_precision_loss)]
        let f = (k as f64 + 0.5) / columns as f64;
        let u = (outer.hi.x() - outer.lo.x()).mul_add(f, outer.lo.x());
        let mut levels = Vec::new();
        crossings(outer, u, &mut levels);
        longest.extend(
            stretches(&mut levels.clone(), u)
                .into_iter()
                .max_by(|a, b| a.0.total_cmp(&b.0)),
        );
        for hole in &loops[1..] {
            // The images of the line within the hole's lift: a lift spans at
            // most a few periods, so the count is small and finite.
            let first = ((hole.lo.x() - u) / TAU).ceil();
            let last = ((hole.hi.x() - u) / TAU).floor();
            if !(first.is_finite() && last.is_finite()) {
                continue;
            }
            #[allow(clippy::cast_possible_truncation)]
            let (first, last) = (first as i64, last as i64);
            for turn in first..=last {
                #[allow(clippy::cast_precision_loss)]
                crossings(hole, TAU.mul_add(turn as f64, u), &mut levels);
            }
        }
        every.extend(stretches(&mut levels, u));
    }
    longest.compact_sort_by(|a, b| b.0.total_cmp(&a.0));
    every.compact_sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut found: Vec<(f64, f64)> = longest.into_iter().map(|(_, uv)| uv).collect();
    let offered = found.len();
    for (_, uv) in every {
        let same =
            |q: &(f64, f64)| q.0.to_bits() == uv.0.to_bits() && q.1.to_bits() == uv.1.to_bits();
        if !found[..offered].iter().any(same) {
            found.push(uv);
        }
    }
    found
}

/// Whether `surface`'s chart is periodic in `v` as well as `u`. `None` for
/// surfaces this module does not chart (planes and NURBS).
pub fn chart_v_periodic(surface: &FaceSurface) -> Option<bool> {
    match surface {
        FaceSurface::Cylinder(_) | FaceSurface::Cone(_) | FaceSurface::Sphere(_) => Some(false),
        FaceSurface::Torus(_) => Some(true),
        FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => None,
    }
}

/// Sample `wire_id` on `surface` and lift it into the chart. `None` when the
/// wire does not close there (it winds a period) or cannot be sampled.
pub fn chart_loop(
    topo: &Topology,
    surface: &FaceSurface,
    wire_id: WireId,
    _tol: Tolerance,
) -> Option<ChartLoop> {
    chart_v_periodic(surface)?;
    let wire = topo.wire(wire_id).ok()?;
    let mut pts: Vec<Point3> = Vec::new();
    let mut sagitta = 0.0_f64;
    let mut previous_end: Option<Point3> = None;
    let mut join_error = 0.0_f64;
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        let sp = topo.vertex(edge.start()).ok()?.point();
        let ep = topo.vertex(edge.end()).ok()?.point();
        let (t0, t1) = edge.strict_domain().ok()?;
        #[allow(clippy::cast_precision_loss)]
        let n = SAMPLES_PER_EDGE as f64;
        // The grid ends exactly at `t1`; a grid rounding collapsed or
        // truncated (ends of very different magnitude) has no bound.
        #[allow(clippy::cast_precision_loss)]
        let parameters: Vec<f64> = (0..SAMPLES_PER_EDGE)
            .map(|k| (t1 - t0).mul_add(k as f64 / n, t0))
            .chain(std::iter::once(t1))
            .collect();
        let monotone = parameters.windows(2).all(|w| w[0] < w[1])
            || parameters.windows(2).all(|w| w[0] > w[1]);
        let mut samples: Vec<Point3> = parameters
            .iter()
            .map(|&t| edge.curve().evaluate_with_endpoints(t, sp, ep))
            .collect();
        sagitta = sagitta.max(if monotone {
            polyline_error(edge.curve(), &parameters, &samples).unwrap_or(f64::INFINITY)
        } else {
            f64::INFINITY
        });
        if !oe.is_forward() {
            samples.reverse();
        }
        if let Some(end) = previous_end {
            join_error = join_error.max((samples[0] - end).length());
        }
        previous_end = samples.last().copied();
        // Keep every sample: removing even a short segment would require
        // bounding the deviation to the replacement chord too.
        pts.extend_from_slice(&samples[..SAMPLES_PER_EDGE]);
    }
    if let (Some(&first), Some(end)) = (pts.first(), previous_end) {
        join_error = join_error.max((first - end).length());
    }
    sagitta = (sagitta + join_error).next_up();
    if pts.len() < 3 {
        return None;
    }

    loop_from_points(surface, pts, sagitta)
}

/// Chord certificates one exclusion outline may examine before it declines
/// (KEEP). At the section-pave error (`tol · WELD_FACTOR / 8`, 1.25e-6) one
/// full r 1.2 rim already takes 8,192 and an r 10 rim about 16,000; the plate
/// repro's tunnel-wall bay (a rim, two marched loop pieces and two seams)
/// takes about 32,000, so the former 32,768 left it at the mercy of the loop
/// pieces' knot layout. Four times that bounds the work without making a
/// moderate wire's outline a coin toss.
pub const EXCLUSION_WORK_LIMIT: usize = 131_072;

/// Refine ONLY the section-exclusion outline. Classifier and boundary-riding
/// samples remain unchanged. Each accepted chord bounds its complete native
/// interval; knot spans are seeded explicitly, so parameter compression cannot
/// conceal an excursion. Work exhaustion or any unavailable bound means KEEP.
///
/// The returned `sagitta` is a POINTWISE bound on the outline's deviation
/// from the boundary: the larger of the chord error (every accepted chord's
/// whole-interval bound, each at most `error`) and the largest JOIN GAP, the
/// distance between one edge's evaluated end and the next edge's evaluated
/// start. The outline keeps both points and bridges them with a segment, so
/// every bridge point lies within its gap of a boundary point; gaps combine
/// by maximum, not by sum. A gap is admitted when it is at most `error`, or
/// when the topology accounts for it: under the vertex ball-containment
/// invariant (RFC 0004, see `Vertex::set_tolerance`), each edge end lies
/// within its effective tolerance (the edge's own tolerance, else the
/// shared vertex's) of the shared vertex. Both ends are checked against that
/// claim here, not assumed, and the gap may be no larger than the larger of
/// the two tolerances. Any other gap refuses the outline.
///
/// A refined outline is a pure function of the surface, the wire's edges
/// and vertices and `error`; with the scope's [`crate::exclusion_memo`] on,
/// a cylinder wire's outline is read from it under the exact bits of all of
/// them, so a hit is the outline recomputing returns.
pub fn exclusion_loop(
    topo: &Topology,
    surface: &FaceSurface,
    wire_id: WireId,
    error: f64,
) -> Option<ChartLoop> {
    crate::exclusion_memo::memoized(
        || exclusion_key(topo, surface, wire_id, error),
        || refined_loop(topo, surface, wire_id, error),
    )
}

/// [`exclusion_loop`] computed.
fn refined_loop(
    topo: &Topology,
    surface: &FaceSurface,
    wire_id: WireId,
    error: f64,
) -> Option<ChartLoop> {
    let (pts, sagitta) = refined_outline(topo, wire_id, error)?;
    loop_from_points(surface, pts, sagitta)
}

/// A wire as a closed polyline in model space, and the pointwise bound on its
/// deviation that [`exclusion_loop`] describes.
fn refined_outline(topo: &Topology, wire_id: WireId, error: f64) -> Option<(Vec<Point3>, f64)> {
    let wire = topo.wire(wire_id).ok()?;
    let mut pts: Vec<Point3> = Vec::new();
    // The previous edge's evaluated end and its effective tolerance there;
    // the first edge's start, its vertex and tolerance, for the closing join.
    let mut previous_end: Option<(Point3, f64)> = None;
    let mut first_start: Option<(Point3, VertexId, f64)> = None;
    let mut sagitta = 0.0_f64;
    let mut work = 0;
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        let (start_v, end_v) = if oe.is_forward() {
            (edge.start(), edge.end())
        } else {
            (edge.end(), edge.start())
        };
        let tolerance_at =
            |v: VertexId| Some(edge.tolerance().unwrap_or(topo.vertex(v).ok()?.tolerance()));
        let (start_tol, end_tol) = (tolerance_at(start_v)?, tolerance_at(end_v)?);
        let sp = topo.vertex(edge.start()).ok()?.point();
        let ep = topo.vertex(edge.end()).ok()?.point();
        let (t0, t1) = edge.strict_domain().ok()?;
        let (lo, hi) = (t0.min(t1), t0.max(t1));
        let mut breaks = vec![lo];
        if let EdgeCurve::NurbsCurve(n) = edge.curve() {
            for &knot in n.knots() {
                if knot > *breaks.last()? && knot < hi {
                    breaks.push(knot);
                }
            }
        }
        breaks.push(hi);
        let at = |t| edge.curve().evaluate_with_endpoints(t, sp, ep);
        let midpoint = MidpointTest::new(edge.curve());
        let mut pending: Vec<_> = breaks.windows(2).rev().map(|w| (w[0], w[1])).collect();
        let mut samples = Vec::new();
        while let Some((a, b)) = pending.pop() {
            work += 1;
            if work > EXCLUSION_WORK_LIMIT {
                return None;
            }
            let (pa, pb) = (at(a), at(b));
            if let Some(m) = midpoint
                .as_ref()
                .and_then(|test| test.rejects((a, b), (pa, pb), &at, error))
            {
                // The chord's certificate bounds its deviation over the whole
                // chord, the midpoint's included, so it exceeds `error` too
                // and the chord splits there as it would.
                crate::perf::bump_exclusion_chord(true);
                pending.extend([(m, b), (a, m)]);
                continue;
            }
            crate::perf::bump_exclusion_chord(false);
            let bound = polyline_error(edge.curve(), &[a, b], &[pa, pb])?;
            if bound <= error {
                samples.push(pa);
                sagitta = sagitta.max(bound);
            } else {
                let m = f64::midpoint(a, b);
                if m <= a || m >= b {
                    return None;
                }
                pending.extend([(m, b), (a, m)]);
            }
        }
        samples.push(at(hi));
        if (t0 > t1) == oe.is_forward() {
            samples.reverse();
        }
        match previous_end {
            Some((end, end_tol_before)) => {
                let gap = admitted_join(
                    topo,
                    start_v,
                    (end, end_tol_before),
                    (samples[0], start_tol),
                    error,
                )?;
                if gap > 0.0 {
                    pts.push(end);
                }
                sagitta = sagitta.max(gap);
            }
            None => first_start = Some((samples[0], start_v, start_tol)),
        }
        previous_end = Some((*samples.last()?, end_tol));
        pts.extend_from_slice(&samples[..samples.len() - 1]);
    }
    let (start, start_v, start_tol) = first_start?;
    let (end, end_tol) = previous_end?;
    let gap = admitted_join(topo, start_v, (end, end_tol), (start, start_tol), error)?;
    if gap > 0.0 {
        pts.push(end);
    }
    sagitta = sagitta.max(gap).next_up();
    if pts.len() < 3 {
        return None;
    }
    Some((pts, sagitta))
}

/// The loops of a planar face as outlines in its own plane, to prove parts of
/// a section curve off the face.
pub struct PlaneRegion {
    frame: PlaneFrame,
    loops: Vec<PlaneLoop>,
}

/// One loop of a [`PlaneRegion`].
struct PlaneLoop {
    uv: Vec<Point2>,
    lo: Point2,
    hi: Point2,
    /// Pointwise bound on the outline's deviation from the loop.
    sagitta: f64,
}

/// Chord error of a [`PlaneRegion`]'s outlines, as a share of the face's size.
const PLANE_REGION_ERROR: f64 = 1e-4;

impl PlaneRegion {
    /// The region of `face_id`; `None` for a curved face, and for one with a
    /// loop whose deviation has no bound.
    pub fn of(topo: &Topology, face_id: FaceId) -> Option<Self> {
        let face = topo.face(face_id).ok()?;
        let FaceSurface::Plane { normal, .. } = face.surface() else {
            return None;
        };
        let wires = || std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied());
        // The outer loop's size, from points a quarter of each edge apart.
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        let mut origin = None;
        for oe in topo.wire(face.outer_wire()).ok()?.edges() {
            let edge = topo.edge(oe.edge()).ok()?;
            let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).map(Vertex::point));
            let [start, end] = [ends[0].as_ref().ok()?, ends[1].as_ref().ok()?].map(|p| *p);
            origin.get_or_insert(start);
            let (t0, t1) = edge.strict_domain().ok()?;
            for quarter in 0..=4 {
                let t = (t1 - t0).mul_add(0.25 * f64::from(quarter), t0);
                let p = edge.curve().evaluate_with_endpoints(t, start, end);
                for (k, x) in p.0.into_iter().enumerate() {
                    lo[k] = lo[k].min(x);
                    hi[k] = hi[k].max(x);
                }
            }
        }
        let size = (0..3).map(|k| hi[k] - lo[k]).fold(0.0, f64::max);
        let frame = PlaneFrame::from_normal_and_point(*normal, origin?);
        let loops = wires()
            .map(|wire| {
                let (pts, sagitta) = refined_outline(topo, wire, size * PLANE_REGION_ERROR)?;
                let uv: Vec<_> = pts.into_iter().map(|p| frame.project(p)).collect();
                let corner = |pick: fn(f64, f64) -> f64, from: f64| {
                    uv.iter().fold(Point2::new(from, from), |c, q| {
                        Point2::new(pick(c.x(), q.x()), pick(c.y(), q.y()))
                    })
                };
                let (lo, hi) = (
                    corner(f64::min, f64::INFINITY),
                    corner(f64::max, f64::NEG_INFINITY),
                );
                Some(PlaneLoop {
                    uv,
                    lo,
                    hi,
                    sagitta,
                })
            })
            .collect::<Option<Vec<_>>>()?;
        Some(Self { frame, loops })
    }

    /// Whether every point of a ball, carried square onto the plane, is
    /// proven off the face: its middle lies outside the material, and no loop
    /// comes as near as its radius.
    pub fn excludes(&self, center: Point3, radius: f64) -> bool {
        let p = self.frame.project(center);
        let scale = center
            .0
            .into_iter()
            .chain([p.x(), p.y()])
            .fold(1.0_f64, |s, x| s.max(x.abs()));
        let radius = radius + 1e-14 * scale;
        let mut inside = false;
        for outline in &self.loops {
            let reach = radius + 2.0 * outline.sagitta;
            let beside = (outline.lo.x() - p.x())
                .max(p.x() - outline.hi.x())
                .max(outline.lo.y() - p.y())
                .max(p.y() - outline.hi.y());
            if beside > reach {
                continue;
            }
            let n = outline.uv.len();
            let near = (0..n).any(|i| {
                let (a, b) = (outline.uv[i], outline.uv[(i + 1) % n]);
                let (ab, ap) = (b - a, p - a);
                let len_sq = ab.dot(ab);
                let along = if len_sq > 0.0 {
                    (ap.dot(ab) / len_sq).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                // Not proven farther: also where the distance is not a number.
                (ap - ab * along)
                    .length()
                    .partial_cmp(&reach)
                    .is_none_or(std::cmp::Ordering::is_le)
            });
            if near {
                return false;
            }
            inside ^= point_in_polygon_2d(p, &outline.uv);
        }
        !inside
    }
}

/// Most magnitude a control-net coordinate or a knot of a NURBS edge may
/// have, and the range its weights must lie in (`[1 / LIMIT, LIMIT]`), for
/// [`MidpointTest`] to skip a chord's certificate: `2^100`.
const MIDPOINT_TEST_LIMIT: f64 = 1_267_650_600_228_229_401_496_703_205_376.0;

/// A cheap lower bound on the chord error that [`polyline_error`] certifies
/// for a NURBS edge, so [`refined_loop`] can split a chord the certificate
/// would reject without running the certificate.
///
/// The certificate bounds `|C(t) - L(t)|` over the whole chord `[a, b]`,
/// where `C` is the edge's stored NURBS and `L` the chord through the
/// evaluated ends `pa`, `pb` at the same parameter, so at the parameter
/// midpoint `m` it is at least `|C(m) - L(m)|`. The midpoint's evaluated
/// distance from the evaluated chord point differs from that by the
/// evaluation's and the chord point's rounding, which [`MidpointTest::rejects`]
/// charges, so a chord it rejects is one the certificate rejects.
///
/// Skipping never changes what the certificate would have refused: it fails
/// only on its work budget, its range and curve checks (all alike for a
/// chord and its halves, which lie in one knot span: every knot seeds a
/// break) and on non-finite interval arithmetic, which a control net within
/// [`MIDPOINT_TEST_LIMIT`] cannot reach. A net outside it is never tested.
///
/// Knots within the limit keep gradual underflow out of the evaluation's
/// rounding: the basis recurrence divides by knot differences and multiplies
/// by parameter differences, both at most `2^101`, so an underflowed
/// intermediate (absolute error at most `2^-1074`) moves a basis value by at
/// most about `2^-973`, far below the charged slack. Knots near `2^1023`
/// leave a subnormal quotient that is multiplied back up by `2^1023`, and
/// its rounding is no longer relative; such an edge is never tested.
///
/// The basis functions are non-negative, and so the weighted denominator is
/// positive, only on a knot vector that never decreases. `NurbsCurve::new`
/// accepts a decreasing one (where the certificate refuses), so such an
/// edge is never tested either: a midpoint could fall where the denominator
/// is zero.
struct MidpointTest {
    /// The edge's degree.
    degree: usize,
    /// Largest control-net coordinate magnitude, at least one.
    scale: f64,
}

impl MidpointTest {
    /// The test for `curve`; `None` for a curve other than a NURBS, one
    /// whose net, knots or weights leave [`MIDPOINT_TEST_LIMIT`], or one
    /// whose knots decrease.
    fn new(curve: &EdgeCurve) -> Option<Self> {
        let EdgeCurve::NurbsCurve(n) = curve else {
            return None;
        };
        let weights_ok = n
            .weights()
            .iter()
            .all(|&w| (1.0 / MIDPOINT_TEST_LIMIT..=MIDPOINT_TEST_LIMIT).contains(&w))
            && n.knots()
                .iter()
                .all(|&k| (-MIDPOINT_TEST_LIMIT..=MIDPOINT_TEST_LIMIT).contains(&k))
            && n.knots().windows(2).all(|pair| pair[0] <= pair[1]);
        let mut scale = 1.0_f64;
        for p in n.control_points() {
            for x in [p.x(), p.y(), p.z()] {
                if !(x.is_finite() && x.abs() <= MIDPOINT_TEST_LIMIT) {
                    return None;
                }
                scale = scale.max(x.abs());
            }
        }
        weights_ok.then_some(Self {
            degree: n.degree(),
            scale,
        })
    }

    /// The parameter midpoint of `(a, b)` when the chord through the
    /// evaluated ends `(pa, pb)` is certain to deviate from the curve by
    /// more than `error` there; `None` when it is not certain.
    ///
    /// Rounding charged:
    ///
    /// - the evaluation of `C(m)`, a rational sum of non-negative basis
    ///   functions of degree `p` against a net of magnitude at most `S`:
    ///   within `(8p + 8) ε S` per coordinate;
    /// - the chord point `pa + (pb - pa) t`, `t = (m - a) / (b - a)`: within
    ///   `8 ε S` per coordinate, `S` also bounding `pa`, `pb`;
    ///
    /// both charged as `1024 (p + 2) ε S`, over a hundred times their sum
    /// (with the `√3` of three coordinates), and the distance's own relative
    /// rounding as `1 + 8ε`.
    fn rejects(
        &self,
        (a, b): (f64, f64),
        (pa, pb): (Point3, Point3),
        at: &impl Fn(f64) -> Point3,
        error: f64,
    ) -> Option<f64> {
        let m = f64::midpoint(a, b);
        if !(m > a && m < b) {
            return None;
        }
        let pm = at(m);
        let t = (m - a) / (b - a);
        let chord = pa + (pb - pa) * t;
        let deviation = (pm - chord).length();
        let scale = [pa, pb, pm]
            .iter()
            .flat_map(|p| [p.x(), p.y(), p.z()])
            .fold(self.scale, |s, x| s.max(x.abs()));
        #[allow(clippy::cast_precision_loss)]
        let slack = 1024.0 * (self.degree as f64 + 2.0) * f64::EPSILON * scale;
        let threshold = (error + slack) * 8.0f64.mul_add(f64::EPSILON, 1.0);
        (deviation > threshold).then_some(m)
    }
}

/// Exact bits of everything [`refined_loop`] reads for a wire on a
/// cylinder: the cylinder, `error`, and for each edge in wire order its
/// direction, domain, end vertices (points and tolerances), own tolerance
/// and curve. `None` for another surface or a hyperbola or parabola edge,
/// which are not memoized.
fn exclusion_key(
    topo: &Topology,
    surface: &FaceSurface,
    wire_id: WireId,
    error: f64,
) -> Option<crate::exclusion_memo::ExclusionKey> {
    fn words(key: &mut Vec<u64>, values: &[f64]) {
        key.extend(values.iter().map(|v| v.to_bits()));
    }
    fn point(key: &mut Vec<u64>, p: Point3) {
        words(key, &[p.x(), p.y(), p.z()]);
    }
    fn vector(key: &mut Vec<u64>, v: remus_math::vec::Vec3) {
        words(key, &[v.x(), v.y(), v.z()]);
    }
    let FaceSurface::Cylinder(cylinder) = surface else {
        return None;
    };
    let edges = topo.wire(wire_id).ok()?.edges();
    let mut key = Vec::with_capacity(16 + 24 * edges.len());
    words(&mut key, &[error, cylinder.radius()]);
    point(&mut key, cylinder.origin());
    vector(&mut key, cylinder.axis());
    vector(&mut key, cylinder.x_axis());
    vector(&mut key, cylinder.y_axis());
    key.push(edges.len() as u64);
    for oe in edges {
        let edge = topo.edge(oe.edge()).ok()?;
        let (t0, t1) = edge.strict_domain().ok()?;
        key.push(u64::from(oe.is_forward()));
        words(&mut key, &[t0, t1]);
        for vertex in [edge.start(), edge.end()] {
            let vertex = topo.vertex(vertex).ok()?;
            point(&mut key, vertex.point());
            words(&mut key, &[vertex.tolerance()]);
        }
        match edge.tolerance() {
            Some(t) => key.extend([1, t.to_bits()]),
            None => key.push(0),
        }
        match edge.curve() {
            EdgeCurve::Line => key.push(0),
            EdgeCurve::Circle(c) => {
                key.push(1);
                point(&mut key, c.center());
                vector(&mut key, c.normal());
                words(&mut key, &[c.radius()]);
                vector(&mut key, c.u_axis());
                vector(&mut key, c.v_axis());
            }
            EdgeCurve::Ellipse(e) => {
                key.push(2);
                point(&mut key, e.center());
                vector(&mut key, e.normal());
                words(&mut key, &[e.semi_major(), e.semi_minor()]);
                vector(&mut key, e.u_axis());
                vector(&mut key, e.v_axis());
            }
            EdgeCurve::NurbsCurve(n) => {
                key.push(3);
                key.push(n.degree() as u64);
                key.push(n.knots().len() as u64);
                words(&mut key, n.knots());
                key.push(n.control_points().len() as u64);
                for &p in n.control_points() {
                    point(&mut key, p);
                }
                key.push(n.weights().len() as u64);
                words(&mut key, n.weights());
            }
            EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
        }
    }
    Some(key)
}

/// The gap between the evaluated end `a` of one boundary edge and the
/// evaluated start `b` of the next at `vertex`, when admitted (see
/// [`exclusion_loop`]): within `error`, or both ends inside their effective
/// tolerance of the vertex point and the gap within the larger of the two.
fn admitted_join(
    topo: &Topology,
    vertex: VertexId,
    (a, tol_a): (Point3, f64),
    (b, tol_b): (Point3, f64),
    error: f64,
) -> Option<f64> {
    let gap = (b - a).length();
    if !gap.is_finite() {
        return None;
    }
    if gap <= error {
        return Some(gap);
    }
    let p = topo.vertex(vertex).ok()?.point();
    // A tolerance recorded as a measured distance may round one ulp below a
    // recomputation of the same distance.
    let within = |q: Point3, tol: f64| (q - p).length() <= (tol * (1.0 + 1e-12)).next_up();
    (within(a, tol_a) && within(b, tol_b) && gap <= tol_a.max(tol_b)).then_some(gap)
}

/// The part of `curve` over exactly `range` (either order) as its own
/// NURBS, cut out by knot insertion at every range end inside the domain, in
/// the curve's own parameterisation. Its control polygon bounds exactly that
/// span (with positive weights the span lies in the polygon's convex hull),
/// and a projection onto it finds the nearest point of the span, never of
/// the carrier outside it. The trim is honoured exactly: no parameter slack
/// is allowed, because a short knot span can carry a long stretch of curve.
/// `None` when the range leaves the domain, a split cannot represent it, or
/// a weight is not positive. The result is clamped at a split end only: at
/// an end the range shares with the domain it keeps the carrier's own knots,
/// so callers must take its ends by evaluation.
pub fn nurbs_span(curve: &NurbsCurve, range: (f64, f64)) -> Option<NurbsCurve> {
    let (lo, hi) = (range.0.min(range.1), range.0.max(range.1));
    let (d0, d1) = curve.domain();
    if !(lo.is_finite() && hi.is_finite()) || hi <= lo || lo < d0 || hi > d1 {
        return None;
    }
    let mut span = curve.clone();
    if lo > d0 {
        span = curve_split(&span, lo).ok()?.1;
    }
    if hi < d1 {
        span = curve_split(&span, hi).ok()?.0;
    }
    // A split keeps the inserted knot value exactly: anything else means the
    // span is not the trim.
    #[allow(clippy::float_cmp)]
    let exact = span.domain() == (lo, hi);
    (exact && span.weights().iter().all(|w| w.is_finite() && *w > 0.0)).then_some(span)
}

/// Samples per stored p-curve in [`pcurve_outline`].
pub const PCURVE_SAMPLES: usize = 32;

/// One wire of a cylinder face read from the p-curves its edges store on
/// the face, the trim the face's chart records, beside the projection of the
/// edges' model curves that [`chart_loop`] reads. The two can disagree by up
/// to the edges' stated tolerances, and by far more in the chart when a
/// tolerance is not small against the radius (a p-curve on the other side
/// of the cylinder can lie within it).
///
/// Distances are in the cylinder's developed chart, `(R u, v)`, where the
/// chart distance between two points is at least their model distance.
#[derive(Debug, Clone)]
pub struct PcurveOutline {
    /// The outline: `uv` in the chart, lifted continuously; `pts` the same
    /// samples developed to `(R u, v, 0)`.
    outline: ChartLoop,
    radius: f64,
}

impl PcurveOutline {
    /// Lower chart bound.
    #[must_use]
    pub const fn lo(&self) -> Point2 {
        self.outline.lo
    }

    /// Upper chart bound.
    #[must_use]
    pub const fn hi(&self) -> Point2 {
        self.outline.hi
    }

    /// Whole-interval bound on the developed outline's distance from the
    /// stored p-curves: every chord's bound plus the largest gap between
    /// one edge's p-curve end and the next one's start.
    #[must_use]
    pub const fn sagitta(&self) -> f64 {
        self.outline.sagitta
    }

    /// Whether some image of `(u, v)` lies inside the outline (even-odd).
    #[must_use]
    pub fn contains(&self, uv: (f64, f64)) -> bool {
        self.outline.contains(uv, false)
    }

    /// Developed distance from the nearest image of `(u, v)` to the
    /// outline.
    #[must_use]
    pub fn clearance(&self, (u, v): (f64, f64)) -> f64 {
        let mut best = f64::INFINITY;
        if !(u.is_finite() && v.is_finite()) {
            return 0.0;
        }
        let first = u + TAU * ((self.outline.lo.x() - TAU - u) / TAU).ceil();
        // Images from a period below the outline to a period above it.
        let span = ((self.outline.hi.x() + TAU - first) / TAU).floor();
        if !(0.0..=64.0).contains(&span) {
            return 0.0;
        }
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        for k in 0..=span as u32 {
            let image = TAU.mul_add(f64::from(k), first);
            best = best.min(
                self.outline
                    .distance(Point3::new(self.radius * image, v, 0.0)),
            );
        }
        best
    }
}

/// Bound on a sampled 2D curve's developed chord error, `None` when no
/// closed form applies. `metric` holds the samples developed to
/// `(R u, v, 0)`.
fn pcurve_chord_bound(
    curve: &remus_math::curves2d::Curve2D,
    parameters: &[f64],
    metric: &[Point3],
    radius: f64,
) -> Option<f64> {
    use remus_math::curves2d::Curve2D;
    let step = parameters
        .windows(2)
        .map(|w| (w[1] - w[0]).abs())
        .fold(0.0, f64::max);
    // Developing `u` by `R` stretches chart distances by at most `max(R, 1)`.
    let stretch = radius.max(1.0);
    // The developed samples' own rounding, as `polyline_error` adds it.
    let rounding = polyline_error(&EdgeCurve::Line, parameters, metric)?;
    let bound = match curve {
        Curve2D::Line(_) => 0.0,
        Curve2D::Circle(c) if step <= TAU => {
            stretch * 2.0 * c.radius() * (step * 0.25).sin().powi(2)
        }
        Curve2D::Ellipse(e) => stretch * e.semi_major().max(e.semi_minor()) * step.powi(2) / 8.0,
        Curve2D::Nurbs(n) => {
            let developed = NurbsCurve::new(
                n.degree(),
                n.knots().to_vec(),
                n.control_points()
                    .iter()
                    .map(|q| Point3::new(radius * q.x(), q.y(), 0.0))
                    .collect(),
                n.weights().to_vec(),
            )
            .ok()?;
            return polyline_error(&EdgeCurve::NurbsCurve(developed), parameters, metric);
        }
        Curve2D::Circle(_) => return None,
    };
    let bound = (bound.next_up() + rounding).next_up();
    bound.is_finite().then_some(bound)
}

/// Whether any edge use of `wire_id` stores a p-curve on `face_id`.
#[must_use]
pub fn wire_has_pcurves(
    topo: &Topology,
    face_id: remus_topology::face::FaceId,
    wire_id: WireId,
) -> bool {
    topo.wire(wire_id).is_ok_and(|wire| {
        wire.edges().iter().any(|oe| {
            topo.pcurve_oriented(oe.edge(), face_id, oe.is_forward())
                .is_some()
        })
    })
}

/// Largest sample count per edge [`pcurve_outline`] refines to.
const PCURVE_MAX_SAMPLES: usize = 4096;

/// Sample parameters over exactly the p-curve's trim `range` (either
/// order): its two ends, every knot of a NURBS p-curve strictly inside it,
/// and `n` steps spread over the pieces between them. `None` unless the
/// parameters strictly increase from one end of the range to the other
/// (rounding can collapse or truncate a grid over a range whose ends differ
/// greatly in magnitude), returned in the trim's own order.
fn pcurve_parameters(
    curve: &remus_math::curves2d::Curve2D,
    range: (f64, f64),
    n: usize,
) -> Option<Vec<f64>> {
    let (lo, hi) = (range.0.min(range.1), range.0.max(range.1));
    if !(lo.is_finite() && hi.is_finite() && lo < hi) {
        return None;
    }
    let mut breaks = vec![lo];
    if let remus_math::curves2d::Curve2D::Nurbs(nurbs) = curve {
        for &knot in nurbs.knots() {
            if knot > *breaks.last()? && knot < hi {
                breaks.push(knot);
            }
        }
    }
    breaks.push(hi);
    let pieces = breaks.len() - 1;
    let steps = n.div_ceil(pieces).max(1);
    if pieces.checked_mul(steps)? > 16 * PCURVE_MAX_SAMPLES {
        return None;
    }
    let mut parameters = vec![lo];
    for piece in breaks.windows(2) {
        let (a, b) = (piece[0], piece[1]);
        #[allow(clippy::cast_precision_loss)]
        for k in 1..steps {
            parameters.push((b - a).mul_add(k as f64 / steps as f64, a));
        }
        parameters.push(b);
    }
    if !parameters.windows(2).all(|w| w[0] < w[1]) {
        return None;
    }
    if range.0 > range.1 {
        parameters.reverse();
    }
    Some(parameters)
}

/// [`PcurveOutline`] of `wire_id` on cylinder face `face_id`, each edge's
/// stored p-curve sampled over exactly its trim (see [`pcurve_parameters`])
/// from [`PCURVE_SAMPLES`] steps, doubling until its chord bound is within
/// `error` or it reaches [`PCURVE_MAX_SAMPLES`] (keeping the bound it has).
/// `None` when an edge of the wire stores no p-curve on the face (a model
/// curve's projection has no simple bound on its developed chord error, so
/// a wire mixing the two is not read), a p-curve cannot be sampled or
/// bounded, or the wire winds a period.
#[must_use]
pub fn pcurve_outline(
    topo: &Topology,
    face_id: remus_topology::face::FaceId,
    surface: &remus_math::surfaces::CylindricalSurface,
    wire_id: WireId,
    error: f64,
) -> Option<PcurveOutline> {
    let radius = surface.radius();
    let develop = |q: Point2| Point3::new(radius * q.x(), q.y(), 0.0);
    let wire = topo.wire(wire_id).ok()?;
    let mut uv: Vec<Point2> = Vec::new();
    let mut chord = 0.0_f64;
    let mut join = 0.0_f64;
    let mut previous_end: Option<Point2> = None;
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        let sp = topo.vertex(edge.start()).ok()?.point();
        let ep = topo.vertex(edge.end()).ok()?.point();
        let (from, to) = if oe.is_forward() { (sp, ep) } else { (ep, sp) };
        let pcurve = topo.pcurve_oriented(oe.edge(), face_id, oe.is_forward())?;
        let mut n = PCURVE_SAMPLES;
        let (mut samples, bound) = loop {
            let parameters =
                pcurve_parameters(pcurve.curve(), (pcurve.t_start(), pcurve.t_end()), n)?;
            let samples: Vec<Point2> = parameters.iter().map(|&t| pcurve.evaluate(t)).collect();
            if samples
                .iter()
                .any(|q| !(q.x().is_finite() && q.y().is_finite()))
            {
                return None;
            }
            let metric: Vec<Point3> = samples.iter().map(|&q| develop(q)).collect();
            let bound = pcurve_chord_bound(pcurve.curve(), &parameters, &metric, radius)?;
            if bound <= error || n >= PCURVE_MAX_SAMPLES {
                break (samples, bound);
            }
            n *= 2;
        };
        chord = chord.max(bound);
        // Traverse the samples the way the wire runs: whichever end is
        // nearer the use's start vertex starts it.
        let (first, last) = (samples[0], samples[samples.len() - 1]);
        let (first, last) = (
            surface.evaluate(first.x(), first.y()),
            surface.evaluate(last.x(), last.y()),
        );
        if (first - to).length() + (last - from).length()
            < (first - from).length() + (last - to).length()
        {
            samples.reverse();
        }
        // Shift the whole edge by periods so it starts beside the previous
        // edge's end; its own run is kept as stored.
        if let Some(end) = previous_end {
            let shift = unwrap_near(samples[0].x(), end.x()) - samples[0].x();
            for q in &mut samples {
                *q = Point2::new(q.x() + shift, q.y());
            }
            join = join.max((develop(samples[0]) - develop(end)).length());
        }
        previous_end = samples.last().copied();
        uv.extend_from_slice(&samples[..samples.len() - 1]);
    }
    let (first, end) = (*uv.first()?, previous_end?);
    // A wire whose lift does not come back within half a period winds the
    // cylinder and has no inside.
    if (end.x() - first.x()).abs() > std::f64::consts::PI || uv.len() < 3 {
        return None;
    }
    join = join.max((develop(first) - develop(end)).length());
    let sagitta = (chord + join).next_up();
    if !sagitta.is_finite() {
        return None;
    }
    let (mut lo, mut hi) = (first, first);
    for q in &uv {
        lo = Point2::new(lo.x().min(q.x()), lo.y().min(q.y()));
        hi = Point2::new(hi.x().max(q.x()), hi.y().max(q.y()));
    }
    let pts = uv.iter().map(|&q| develop(q)).collect();
    Some(PcurveOutline {
        outline: ChartLoop {
            uv,
            pts,
            lo,
            hi,
            sagitta,
        },
        radius,
    })
}

/// Construct the same continuous chart lift for a certified model polyline.
fn loop_from_points(surface: &FaceSurface, pts: Vec<Point3>, sagitta: f64) -> Option<ChartLoop> {
    let v_periodic = chart_v_periodic(surface)?;
    let mut uv: Vec<Point2> = Vec::with_capacity(pts.len());
    for &p in &pts {
        let (u, v) = surface.project_point(p)?;
        let q = match uv.last() {
            Some(prev) => Point2::new(
                unwrap_near(u, prev.x()),
                if v_periodic {
                    unwrap_near(v, prev.y())
                } else {
                    v
                },
            ),
            None => Point2::new(u, v),
        };
        uv.push(q);
    }
    // A loop that winds a period does not close in the chart: it is a band
    // rim (or surrounds a pole) and has no inside to test against.
    let (first, last) = (uv[0], uv[uv.len() - 1]);
    if (unwrap_near(first.x(), last.x()) - first.x()).abs() > 1e-9 {
        return None;
    }
    if v_periodic && (unwrap_near(first.y(), last.y()) - first.y()).abs() > 1e-9 {
        return None;
    }
    let (mut lo, mut hi) = (first, first);
    for q in &uv {
        lo = Point2::new(lo.x().min(q.x()), lo.y().min(q.y()));
        hi = Point2::new(hi.x().max(q.x()), hi.y().max(q.y()));
    }
    Some(ChartLoop {
        uv,
        pts,
        lo,
        hi,
        sagitta,
    })
}

/// Unit cylinder walls (axis z, `v ∈ [0, 4]`, seam at `u = 0`) trimmed by a
/// chart rectangle, shared by this module's tests and its two consumers'.
#[cfg(test)]
pub mod fixtures {
    #![allow(clippy::unwrap_used)]

    use std::f64::consts::TAU;

    use remus_math::curves::Circle3D;
    use remus_math::surfaces::CylindricalSurface;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
    use remus_topology::face::{Face, FaceId, FaceSurface};
    use remus_topology::vertex::{Vertex, VertexId};
    use remus_topology::wire::{OrientedEdge, Wire, WireId};

    const TOL: f64 = 1e-7;

    /// How the wall is trimmed.
    #[derive(Clone, Copy, PartialEq, Eq)]
    pub enum Trim {
        /// The plain seam-cut lateral.
        None,
        /// A hole `u ∈ [1, 2] × v ∈ [1, 3]`.
        Hole,
        /// A bay `u ∈ [1, 2] × v ∈ [3, 4]` notched into the top rim.
        Bay,
        /// An inner wire that is a whole ring at `v = 2`: a band rim.
        Ring,
    }

    /// The unit cylinder about the z axis.
    pub fn cylinder() -> CylindricalSurface {
        cylinder_of_radius(1.0)
    }

    /// The cylinder of `radius` about the z axis.
    pub fn cylinder_of_radius(radius: f64) -> CylindricalSurface {
        cylinder_at(radius, 0.0)
    }

    /// The cylinder of `radius` about the z axis, its origin at `z = height`.
    pub fn cylinder_at(radius: f64, height: f64) -> CylindricalSurface {
        CylindricalSurface::new(
            Point3::new(0.0, 0.0, height),
            Vec3::new(0.0, 0.0, 1.0),
            radius,
        )
        .unwrap()
    }

    /// The iso-`v` circle at height `z` above the cylinder's origin,
    /// parameterised by the cylinder's `u`.
    pub fn ring(cyl: &CylindricalSurface, z: f64) -> Circle3D {
        let center = Point3::new(0.0, 0.0, cyl.origin().z() + z);
        Circle3D::new_with_ref(
            center,
            Vec3::new(0.0, 0.0, 1.0),
            cyl.radius(),
            cyl.evaluate(0.0, z) - center,
        )
        .unwrap()
    }

    fn arc(
        topo: &mut Topology,
        cyl: &CylindricalSurface,
        z: f64,
        (from, a): (VertexId, f64),
        (to, b): (VertexId, f64),
    ) -> EdgeId {
        let mut edge = Edge::new(from, to, EdgeCurve::Circle(ring(cyl, z)));
        edge.set_trim(Some((a, b)));
        topo.add_edge(edge)
    }

    fn rectangle_wire(
        topo: &mut Topology,
        cyl: &CylindricalSurface,
        (u0, u1): (f64, f64),
        (v0, v1): (f64, f64),
    ) -> WireId {
        let a = topo.add_vertex(Vertex::new(cyl.evaluate(u0, v0), TOL));
        let b = topo.add_vertex(Vertex::new(cyl.evaluate(u1, v0), TOL));
        let c = topo.add_vertex(Vertex::new(cyl.evaluate(u1, v1), TOL));
        let d = topo.add_vertex(Vertex::new(cyl.evaluate(u0, v1), TOL));
        let bottom = arc(topo, cyl, v0, (a, u0), (b, u1));
        let right = topo.add_edge(Edge::new(b, c, EdgeCurve::Line));
        let top = arc(topo, cyl, v1, (d, u0), (c, u1));
        let left = topo.add_edge(Edge::new(a, d, EdgeCurve::Line));
        topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(bottom, true),
                    OrientedEdge::new(right, true),
                    OrientedEdge::new(top, false),
                    OrientedEdge::new(left, false),
                ],
                true,
            )
            .unwrap(),
        )
    }

    /// The wall face trimmed as asked.
    pub fn wall(trim: Trim) -> (Topology, FaceId, CylindricalSurface) {
        wall_of_radius(trim, 1.0)
    }

    /// [`wall`] on the cylinder of `radius`.
    pub fn wall_of_radius(trim: Trim, radius: f64) -> (Topology, FaceId, CylindricalSurface) {
        wall_at(trim, radius, 0.0)
    }

    /// [`wall`] on the cylinder of `radius` whose origin is at `z = height`.
    pub fn wall_at(trim: Trim, radius: f64, height: f64) -> (Topology, FaceId, CylindricalSurface) {
        let mut topo = Topology::new();
        let cyl = cylinder_at(radius, height);
        let s0 = topo.add_vertex(Vertex::new(cyl.evaluate(0.0, 0.0), TOL));
        let s1 = topo.add_vertex(Vertex::new(cyl.evaluate(0.0, 4.0), TOL));
        let bottom = arc(&mut topo, &cyl, 0.0, (s0, 0.0), (s0, TAU));
        let seam = topo.add_edge(Edge::new(s0, s1, EdgeCurve::Line));
        let mut edges = vec![
            OrientedEdge::new(bottom, true),
            OrientedEdge::new(seam, true),
        ];
        if trim == Trim::Bay {
            let a = topo.add_vertex(Vertex::new(cyl.evaluate(1.0, 3.0), TOL));
            let b = topo.add_vertex(Vertex::new(cyl.evaluate(2.0, 3.0), TOL));
            let c = topo.add_vertex(Vertex::new(cyl.evaluate(2.0, 4.0), TOL));
            let d = topo.add_vertex(Vertex::new(cyl.evaluate(1.0, 4.0), TOL));
            let rim_far = arc(&mut topo, &cyl, 4.0, (c, 2.0), (s1, TAU));
            let right = topo.add_edge(Edge::new(b, c, EdgeCurve::Line));
            let floor = arc(&mut topo, &cyl, 3.0, (a, 1.0), (b, 2.0));
            let left = topo.add_edge(Edge::new(a, d, EdgeCurve::Line));
            let rim_near = arc(&mut topo, &cyl, 4.0, (s1, 0.0), (d, 1.0));
            edges.extend([
                OrientedEdge::new(rim_far, false),
                OrientedEdge::new(right, false),
                OrientedEdge::new(floor, false),
                OrientedEdge::new(left, true),
                OrientedEdge::new(rim_near, false),
            ]);
        } else {
            let top = arc(&mut topo, &cyl, 4.0, (s1, 0.0), (s1, TAU));
            edges.push(OrientedEdge::new(top, false));
        }
        edges.push(OrientedEdge::new(seam, false));
        let outer = topo.add_wire(Wire::new(edges, true).unwrap());
        let inner = match trim {
            Trim::Hole => vec![rectangle_wire(&mut topo, &cyl, (1.0, 2.0), (1.0, 3.0))],
            Trim::Ring => {
                let v = topo.add_vertex(Vertex::new(cyl.evaluate(0.0, 2.0), TOL));
                let ring = arc(&mut topo, &cyl, 2.0, (v, 0.0), (v, TAU));
                vec![topo.add_wire(Wire::new(vec![OrientedEdge::new(ring, true)], true).unwrap())]
            }
            Trim::None | Trim::Bay => Vec::new(),
        };
        let face = topo.add_face(Face::new(outer, inner, FaceSurface::Cylinder(cyl.clone())));
        (topo, face, cyl)
    }

    /// The plain seam-cut band `v ∈ [rise, rise + 4]` of the cylinder of
    /// `radius` about the z axis, its origin at the world origin.
    pub fn band_raised(radius: f64, rise: f64) -> (Topology, FaceId, CylindricalSurface) {
        let mut topo = Topology::new();
        let cyl = cylinder_of_radius(radius);
        let (low, high) = (rise, rise + 4.0);
        let s0 = topo.add_vertex(Vertex::new(cyl.evaluate(0.0, low), TOL));
        let s1 = topo.add_vertex(Vertex::new(cyl.evaluate(0.0, high), TOL));
        let bottom = arc(&mut topo, &cyl, low, (s0, 0.0), (s0, TAU));
        let seam = topo.add_edge(Edge::new(s0, s1, EdgeCurve::Line));
        let top = arc(&mut topo, &cyl, high, (s1, 0.0), (s1, TAU));
        let outer = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(bottom, true),
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(top, false),
                    OrientedEdge::new(seam, false),
                ],
                true,
            )
            .unwrap(),
        );
        let face = topo.add_face(Face::new(
            outer,
            Vec::new(),
            FaceSurface::Cylinder(cyl.clone()),
        ));
        (topo, face, cyl)
    }

    /// A partial-turn wall: the chart rectangle `u ∈ [u0, u1] × v ∈ [0, 4]`,
    /// bounded by two rulings and two arcs (a boss wall two block sides cut),
    /// on the cylinder of `radius`.
    pub fn partial_wall_of_radius(
        (u0, u1): (f64, f64),
        radius: f64,
    ) -> (Topology, FaceId, CylindricalSurface) {
        let mut topo = Topology::new();
        let cyl = cylinder_of_radius(radius);
        let outer = rectangle_wire(&mut topo, &cyl, (u0, u1), (0.0, 4.0));
        let face = topo.add_face(Face::new(
            outer,
            Vec::new(),
            FaceSurface::Cylinder(cyl.clone()),
        ));
        (topo, face, cyl)
    }

    /// A face on [`cylinder`] whose outer wire runs straight model lines
    /// through the chart `corners`, edge `k` storing `pcurves[k]` on the face
    /// when it is `Some`. Returns the face's edges in wire order too.
    pub fn pcurve_polygon(
        corners: &[(f64, f64)],
        pcurves: Vec<Option<remus_topology::pcurve::PCurve>>,
    ) -> (Topology, FaceId, Vec<EdgeId>) {
        let cyl = cylinder();
        let mut topo = Topology::new();
        let vertices: Vec<_> = corners
            .iter()
            .map(|&(u, v)| topo.add_vertex(Vertex::new(cyl.evaluate(u, v), TOL)))
            .collect();
        let edges: Vec<_> = (0..vertices.len())
            .map(|k| {
                topo.add_edge(Edge::new(
                    vertices[k],
                    vertices[(k + 1) % vertices.len()],
                    EdgeCurve::Line,
                ))
            })
            .collect();
        let wire = topo.add_wire(
            Wire::new(
                edges.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
                true,
            )
            .unwrap(),
        );
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Cylinder(cyl)));
        for (&edge, pcurve) in edges.iter().zip(pcurves) {
            if let Some(pcurve) = pcurve {
                topo.set_pcurve(edge, face, pcurve).unwrap();
            }
        }
        (topo, face, edges)
    }

    /// The straight p-curve from chart point `a` to `b`.
    pub fn straight(a: (f64, f64), b: (f64, f64)) -> remus_topology::pcurve::PCurve {
        use remus_math::curves2d::{Curve2D, Line2D};
        use remus_math::vec::{Point2, Vec2};
        let line = Line2D::new(Point2::new(a.0, a.1), Vec2::new(b.0 - a.0, b.1 - a.1)).unwrap();
        remus_topology::pcurve::PCurve::new(Curve2D::Line(line), 0.0, (b.0 - a.0).hypot(b.1 - a.1))
    }
}

#[cfg(test)]
mod exclusion_oracle_tests;

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::fixtures::{Trim, wall};
    use super::*;

    fn outer(trim: Trim) -> ChartLoop {
        let (topo, face, _) = wall(trim);
        let face = topo.face(face).unwrap();
        chart_loop(&topo, face.surface(), face.outer_wire(), Tolerance::new()).unwrap()
    }

    /// The hole `u in [1, 2] x v in [1, 3]` with exact rim arcs and MARCHED
    /// rulings: degree-1 NURBS whose ends sit `delta` up the axis from their
    /// vertices, as a marched trace ends off the vertex it was welded to.
    /// Every one of the four joins has a gap of `delta`. `edge_tolerance` is
    /// the rulings' own tolerance claim; the vertices keep 1e-7.
    fn marched_hole(delta: f64, edge_tolerance: Option<f64>) -> (Topology, FaceSurface, WireId) {
        use remus_topology::edge::Edge;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        let mut topo = Topology::new();
        let cyl = super::fixtures::cylinder();
        let corner = |topo: &mut Topology, u: f64, v: f64| {
            topo.add_vertex(Vertex::new(cyl.evaluate(u, v), 1e-7))
        };
        let (a, b) = (corner(&mut topo, 1.0, 1.0), corner(&mut topo, 2.0, 1.0));
        let (c, d) = (corner(&mut topo, 2.0, 3.0), corner(&mut topo, 1.0, 3.0));
        let arc = |topo: &mut Topology, z: f64, from, to| {
            let mut edge = Edge::new(from, to, EdgeCurve::Circle(super::fixtures::ring(&cyl, z)));
            edge.set_trim(Some((1.0, 2.0)));
            topo.add_edge(edge)
        };
        let ruling = |topo: &mut Topology, u: f64, from, to| {
            let n = NurbsCurve::new(
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![cyl.evaluate(u, 1.0 + delta), cyl.evaluate(u, 3.0 + delta)],
                vec![1.0; 2],
            )
            .unwrap();
            let mut edge = Edge::new(from, to, EdgeCurve::NurbsCurve(n));
            edge.set_trim(Some((0.0, 1.0)));
            edge.set_tolerance(edge_tolerance).unwrap();
            topo.add_edge(edge)
        };
        let bottom = arc(&mut topo, 1.0, a, b);
        let right = ruling(&mut topo, 2.0, b, c);
        let top = arc(&mut topo, 3.0, d, c);
        let left = ruling(&mut topo, 1.0, a, d);
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(bottom, true),
                    OrientedEdge::new(right, true),
                    OrientedEdge::new(top, false),
                    OrientedEdge::new(left, false),
                ],
                true,
            )
            .unwrap(),
        );
        (topo, FaceSurface::Cylinder(cyl), wire)
    }

    /// Review counterexample (#1733): a degree-1 carrier whose first knot
    /// span is 1e-13 long climbs a whole unit of height in it, so the trim
    /// start 5e-14, though within any parameter slack of the domain start,
    /// is half a unit up. The span must start there, not at the carrier's
    /// start.
    #[test]
    fn a_span_honours_a_trim_within_parameter_slack_of_the_domain() {
        let p = |z: f64| Point3::new(0.0, 0.0, z);
        let n = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1e-13, 1.0, 1.0],
            vec![p(0.0), p(1.0), p(2.0)],
            vec![1.0; 3],
        )
        .unwrap();
        let span = nurbs_span(&n, (5e-14, 1.0)).unwrap();
        let start = span.evaluate(span.domain().0);
        assert!(
            (start - n.evaluate(5e-14)).length() < 1e-7,
            "span starts at {start:?}"
        );
    }

    /// The section-pave pass's exclusion budget, `100 tol / 8`.
    const BUDGET: f64 = 1.25e-6;

    /// Four joins of 0.5e-6 each fit the budget one by one; their sum, 2e-6,
    /// does not. The deviation is pointwise, so the outline certifies, with
    /// the largest of the chord error and the gaps as its bound.
    #[test]
    fn join_gaps_that_each_fit_certify_though_their_sum_does_not() {
        let (topo, surface, wire) = marched_hole(0.5e-6, None);
        let outline = exclusion_loop(&topo, &surface, wire, BUDGET).unwrap();
        assert!(
            outline.sagitta >= 0.5e-6 && outline.sagitta <= BUDGET,
            "{}",
            outline.sagitta
        );
    }

    /// Gaps of 4e-6, past the budget, on rulings that claim a 5e-6
    /// tolerance and whose ends lie inside it: the topology accounts for
    /// them, and the bound is the gap.
    #[test]
    fn join_gaps_inside_the_edges_own_tolerance_certify() {
        let (topo, surface, wire) = marched_hole(4e-6, Some(5e-6));
        let outline = exclusion_loop(&topo, &surface, wire, BUDGET).unwrap();
        assert!(
            outline.sagitta >= 4e-6 && outline.sagitta < 4.1e-6,
            "{}",
            outline.sagitta
        );
    }

    /// Controls: the same 4e-6 gaps with no edge tolerance (the vertices
    /// claim 1e-7), or with rulings claiming less than their ends' actual
    /// distance from the vertices, are not accounted for, and refuse.
    #[test]
    fn join_gaps_no_tolerance_accounts_for_refuse() {
        for claim in [None, Some(3e-6)] {
            let (topo, surface, wire) = marched_hole(4e-6, claim);
            assert!(
                exclusion_loop(&topo, &surface, wire, BUDGET).is_none(),
                "{claim:?}"
            );
        }
    }

    #[test]
    fn a_seam_cut_outer_wire_closes_into_one_period_wide_rectangle() {
        let plain = outer(Trim::None);
        assert!(plain.is_chart_rectangle());
        assert!((plain.hi.x() - plain.lo.x() - TAU).abs() < 1e-12);
        assert!(plain.lo.y().abs() < 1e-12 && (plain.hi.y() - 4.0).abs() < 1e-12);
        // Rim circles are chorded into 24 segments; the seam ruling is not.
        let expected = 1.0 - (TAU / 48.0).cos();
        assert!(
            (plain.sagitta - expected).abs() < 1e-12,
            "{}",
            plain.sagitta
        );
    }

    #[test]
    fn a_bay_makes_the_outer_wire_something_other_than_a_rectangle() {
        let bayed = outer(Trim::Bay);
        assert!(!bayed.is_chart_rectangle());
        // Same bounds as the plain wall: the bay is inside them.
        assert!((bayed.hi.x() - bayed.lo.x() - TAU).abs() < 1e-12);
        assert!((bayed.hi.y() - 4.0).abs() < 1e-12);
        // On the wall, in the bay, above the rim; and one period away.
        assert!(bayed.contains((0.5, 3.5), false));
        assert!(!bayed.contains((1.5, 3.5), false));
        assert!(!bayed.contains((0.5, 4.5), false));
        assert!(bayed.contains((0.5 - TAU, 3.5), false));
        assert!(bayed.contains((0.5 + 3.0 * TAU, 3.5), false));
    }

    #[test]
    fn a_wire_that_winds_the_period_has_no_outline() {
        let (topo, face, _) = wall(Trim::Ring);
        let face = topo.face(face).unwrap();
        let ring = face.inner_wires()[0];
        assert!(chart_loop(&topo, face.surface(), ring, Tolerance::new()).is_none());
        // Nor does any wire of a plane or a NURBS face.
        assert!(
            chart_v_periodic(&FaceSurface::Plane {
                normal: remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            })
            .is_none()
        );
    }

    #[test]
    fn distance_is_measured_to_the_outline_in_model_space() {
        let (_, _, cyl) = wall(Trim::Bay);
        let bayed = outer(Trim::Bay);
        // From the bay's middle the two rulings at u = 1 and u = 2 are a
        // chord of half a radian away, nearer than the floor 0.5 below.
        let chord = 2.0 * 0.25_f64.sin();
        assert!((bayed.distance(cyl.evaluate(1.5, 3.5)) - chord).abs() < 1e-12);
        // Opposite the seam, at mid-height, the nearest outline point is the
        // bay's corner at (u, v) = (2, 3): a chord of π − 2 radians across
        // and 1 up, nearer than either rim 2 away.
        let far = cyl.evaluate(std::f64::consts::PI, 2.0);
        let corner = (2.0 * ((std::f64::consts::PI - 2.0) / 2.0).sin()).hypot(1.0);
        assert!((bayed.distance(far) - corner).abs() < 1e-12);
    }

    /// The re-check's mixed-wire repro: a wire whose edge from chart
    /// `(0, 0)` to `(0.4, 1)` on the unit cylinder is a model line storing no
    /// p-curve (its projection runs `6.8e-6` off its developed chord over a
    /// `1/32` subinterval, which no line chord bound sees) beside edges that
    /// store theirs. Its p-curve outline is not read; with that edge storing
    /// a p-curve too it is.
    #[test]
    fn a_wire_mixing_pcurves_and_model_curves_has_no_pcurve_outline() {
        use super::fixtures::{cylinder, pcurve_polygon, straight};
        let corners = [(0.0, 0.0), (0.4, 1.0), (0.0, 1.0)];
        let cyl = cylinder();
        // The projection's developed deviation from its chord over the first
        // thirty-second of the line.
        let (a, b) = (cyl.evaluate(0.0, 0.0), cyl.evaluate(0.4, 1.0));
        let developed = |t: f64| {
            let (u, v) = cyl.project_point(a + (b - a) * t);
            (u, v)
        };
        let (p, q) = (developed(0.0), developed(1.0 / 32.0));
        let off = (0..=1000)
            .map(|k| {
                let (u, v) = developed(f64::from(k) / 32_000.0);
                ((q.0 - p.0) * (v - p.1) - (q.1 - p.1) * (u - p.0)).abs()
                    / (q.0 - p.0).hypot(q.1 - p.1)
            })
            .fold(0.0, f64::max);
        assert!(off > 6e-6, "{off}");
        let pcurves = |first| {
            vec![
                first,
                Some(straight(corners[1], corners[2])),
                Some(straight(corners[2], corners[0])),
            ]
        };
        let (topo, face, _) = pcurve_polygon(&corners, pcurves(None));
        let wire = topo.face(face).unwrap().outer_wire();
        assert!(pcurve_outline(&topo, face, &cyl, wire, f64::INFINITY).is_none());
        let (topo, face, _) =
            pcurve_polygon(&corners, pcurves(Some(straight(corners[0], corners[1]))));
        let wire = topo.face(face).unwrap().outer_wire();
        assert!(pcurve_outline(&topo, face, &cyl, wire, f64::INFINITY).is_some());
    }

    /// The re-check's sampling repro: a degree-1 p-curve with knots
    /// `[-1e16, -1e16, 0, 0.5, 1, 1]`, trimmed to `[-1e16, 1]`, running out
    /// along `v = 0` to `(0.4, 0)` at `t = 0`, spiking `0.04` to
    /// `(0.38, 0.04)` at `t = 0.5` and back at `t = 1`. A grid spread over the
    /// trim ends at `0` (rounding), so the spike is never sampled or
    /// bounded; the outline must reach it within its certified error.
    #[test]
    fn a_pcurve_is_read_over_its_whole_trim() {
        use super::fixtures::{cylinder, pcurve_polygon, straight};
        use remus_math::curves2d::{Curve2D, NurbsCurve2D};
        let spike = (0.38, 0.04);
        let nurbs = NurbsCurve2D::new(
            1,
            vec![-1e16, -1e16, 0.0, 0.5, 1.0, 1.0],
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(0.4, 0.0),
                Point2::new(spike.0, spike.1),
                Point2::new(0.4, 0.0),
            ],
            vec![1.0; 4],
        )
        .unwrap();
        let corners = [(0.0, 0.0), (0.4, 0.0), (0.4, 1.0), (0.0, 1.0)];
        let (topo, face, _) = pcurve_polygon(
            &corners,
            vec![
                Some(remus_topology::pcurve::PCurve::new(
                    Curve2D::Nurbs(nurbs),
                    -1e16,
                    1.0,
                )),
                Some(straight(corners[1], corners[2])),
                Some(straight(corners[2], corners[3])),
                Some(straight(corners[3], corners[0])),
            ],
        );
        let wire = topo.face(face).unwrap().outer_wire();
        let outline = pcurve_outline(&topo, face, &cylinder(), wire, f64::INFINITY).unwrap();
        assert!(
            outline.clearance(spike) <= outline.sagitta(),
            "{} > {}",
            outline.clearance(spike),
            outline.sagitta()
        );
    }

    /// The p-curve grid runs over exactly the trim, strictly increasing,
    /// through every knot inside it, in the trim's own order; a trim rounding
    /// would collapse gives none.
    #[test]
    fn pcurve_parameters_end_exactly_at_the_trim() {
        use remus_math::curves2d::{Curve2D, Line2D, NurbsCurve2D};
        let nurbs = Curve2D::Nurbs(
            NurbsCurve2D::new(
                1,
                vec![-1e16, -1e16, 0.0, 0.5, 1.0, 1.0],
                vec![Point2::new(0.0, 0.0); 4],
                vec![1.0; 4],
            )
            .unwrap(),
        );
        let parameters = pcurve_parameters(&nurbs, (-1e16, 1.0), 32).unwrap();
        assert_eq!(parameters.first().copied(), Some(-1e16));
        assert_eq!(parameters.last().copied(), Some(1.0));
        assert!(parameters.contains(&0.0) && parameters.contains(&0.5));
        assert!(parameters.windows(2).all(|w| w[0] < w[1]));
        let reversed = pcurve_parameters(&nurbs, (1.0, -1e16), 32).unwrap();
        assert_eq!(reversed.first().copied(), Some(1.0));
        assert_eq!(reversed.last().copied(), Some(-1e16));
        let line = Curve2D::Line(
            Line2D::new(Point2::new(0.0, 0.0), remus_math::vec::Vec2::new(1.0, 0.0)).unwrap(),
        );
        // `1e16 + 2` is one ulp past `1e16`: a grid of 32 steps between
        // them cannot strictly increase.
        assert!(pcurve_parameters(&line, (1e16, 1e16 + 2.0), 32).is_none());
        assert!(pcurve_parameters(&line, (0.0, 0.0), 32).is_none());
    }
}
