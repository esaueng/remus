//! Curved-carrier sharp termination: where a plane-to-plane blend band ends
//! on a NURBS face, the exact corner the sharp edge reaches and the exact
//! traces that re-cut the end face's wire (esaueng/remus#2298).
//!
//! Removing a band between supports `S₀` and `S₁` restores their sharp edge,
//! the line `S₀ ∩ S₁`. Where the band ends on a face `E`, the edge stops at
//! the corner where that line meets `E`, and `E`'s boundary edges along the
//! supports (its traces `E ∩ Sₖ`, which used to stop at the band's springs)
//! run on to that corner, closing the region the band cut off. On a planar
//! end the corner is the three planes' common point and the traces are
//! lines. On a NURBS end both need curved geometry; this module builds it
//! exactly for the end faces that allow it and refuses the rest by name.
//!
//! **Scope (exact).** Each trace must be an iso-parametric curve of `E`'s
//! carrier, one in `u` and one in `v`. That is what a blend or swept patch
//! meeting its neighbours along its own parameter lines looks like, and it
//! makes everything closed-form:
//!
//! - the trace is the carrier's iso-curve, contracted exactly from the
//!   control net in homogeneous coordinates, and cut to its span by knot
//!   insertion, so it lies on `E` by construction;
//! - it lies in the support's plane by certificate: a positive-weight
//!   rational curve is a convex combination of its control points, so a
//!   control net within the linear tolerance of the plane bounds the whole
//!   curve (no sampling);
//! - the corner is the traces' crossing `E(u₁, v₀)`, proven on both support
//!   planes, hence on the sharp line: that is the line–surface piercing. It
//!   is found from the traces rather than by marching the line onto `E`, so
//!   an end face tangent to one support (a band ending on an earlier round
//!   that shares its top face, where the sharp line only touches `E`) is
//!   resolved as well as a transversal one.
//!
//! The existing trace edge must lie on the iso-curve it is replaced by
//! (probed at its vertices and interior samples, within the linear
//! tolerance): that check is about fidelity to the input only, since the
//! replacement's exactness never depends on it. A trace whose iso-curve is a
//! straight segment stays a `Line`.
//!
//! **Refused, with the measured reason** ([`TerminationRefusal`]): a trace
//! that is not iso-parametric (a general plane section of a NURBS surface is
//! not a NURBS curve of bounded degree; fitting one would be an
//! approximation), both traces along one parameter direction, a carrier
//! whose parameterization degenerates at the corner, traces crossing off the
//! sharp line, a trace that would have to fold back past the band to reach
//! the corner, and a sharp edge the carrier crosses again before it reaches
//! the corner.

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::basis;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::knot_ops::curve_split;
use remus_math::nurbs::projection::{project_point_to_curve, project_point_to_surface};
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::EdgeId;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::vertex::VertexId;
use remus_topology::wire::OrientedEdge;

use crate::OperationsError;

/// Least sine of the angle between the carrier's `u` and `v` directions at
/// the corner. Below it the parameterization is near-singular there (a
/// collapsed edge or pole): the two iso-curves through the corner run almost
/// together, so which pair of iso parameters names the corner is not
/// determined to the tolerance the traces are located with.
pub(super) const MIN_CORNER_CHART_SINE: f64 = 1e-3;

/// Probes per existing trace edge (vertices excluded) for the fidelity check.
const TRACE_PROBES: usize = 15;

/// Seed grid of the line–surface intersection used for the re-entry check.
const REENTRY_SEEDS: usize = 32;

/// Fraction of the sharp edge, at each end, inside which a line–surface hit
/// counts as its end (a grazing contact at the corner is reported as a pair
/// of nearby roots).
const REENTRY_END_FRACTION: f64 = 1e-3;

/// Which parameter an iso-curve holds fixed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum IsoDirection {
    /// `u` fixed; the curve runs in `v`.
    U,
    /// `v` fixed; the curve runs in `u`.
    V,
}

impl IsoDirection {
    const fn name(self) -> &'static str {
        match self {
            Self::U => "u",
            Self::V => "v",
        }
    }
}

/// Why a NURBS end face cannot be terminated exactly.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct TerminationRefusal(pub(super) String);

impl std::fmt::Display for TerminationRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

fn refuse<T>(reason: impl Into<String>) -> Result<T, TerminationRefusal> {
    Err(TerminationRefusal(reason.into()))
}

/// One support's trace on the end face, as the band leaves it.
pub(super) struct SupportTrace {
    /// The support's unit plane `n · p = d`.
    pub(super) plane: (Vec3, f64),
    /// The band vertex where the support's spring meets the end face.
    pub(super) near: Point3,
    /// The trace edge's other vertex, which the re-cut keeps.
    pub(super) far: Point3,
    /// Interior points of the existing trace edge.
    pub(super) probes: Vec<Point3>,
}

/// The geometry of a re-cut trace, oriented from its kept vertex to the
/// corner.
#[derive(Debug, Clone)]
pub(super) enum TraceGeometry {
    /// The iso-curve span is a straight segment.
    Line,
    /// The iso-curve span, cut to exactly the edge.
    Curve(NurbsCurve),
}

/// An exact termination on a NURBS end face.
#[derive(Debug, Clone)]
pub(super) struct Termination {
    /// The corner the sharp edge reaches.
    pub(super) corner: Point3,
    /// Re-cut traces, in the order of the supports given.
    pub(super) traces: [TraceGeometry; 2],
}

/// The carrier's iso-curve `direction = at`, exact: the control net is
/// contracted against the fixed parameter's basis in homogeneous
/// coordinates, so the curve is the surface's own parameter line.
pub(super) fn iso_curve(
    surface: &NurbsSurface,
    direction: IsoDirection,
    at: f64,
) -> Result<NurbsCurve, TerminationRefusal> {
    let net = surface.control_points();
    let weights = surface.weights();
    let (fixed_degree, fixed_knots, fixed_count, run_degree, run_knots, run_count) = match direction
    {
        IsoDirection::U => (
            surface.degree_u(),
            surface.knots_u(),
            net.len(),
            surface.degree_v(),
            surface.knots_v(),
            net.first().map_or(0, Vec::len),
        ),
        IsoDirection::V => (
            surface.degree_v(),
            surface.knots_v(),
            net.first().map_or(0, Vec::len),
            surface.degree_u(),
            surface.knots_u(),
            net.len(),
        ),
    };
    let span = basis::find_span(fixed_count, fixed_degree, at, fixed_knots);
    let basis_values = basis::basis_funs(span, at, fixed_degree, fixed_knots);
    let mut points = Vec::with_capacity(run_count);
    let mut curve_weights = Vec::with_capacity(run_count);
    for run in 0..run_count {
        let (mut x, mut y, mut z, mut w) = (0.0, 0.0, 0.0, 0.0);
        for (offset, value) in basis_values.iter().enumerate() {
            let fixed = span - fixed_degree + offset;
            let (point, weight) = match direction {
                IsoDirection::U => (net[fixed][run], weights[fixed][run]),
                IsoDirection::V => (net[run][fixed], weights[run][fixed]),
            };
            let scaled = value * weight;
            x += scaled * point.x();
            y += scaled * point.y();
            z += scaled * point.z();
            w += scaled;
        }
        if !(w.is_finite() && w > 0.0) {
            return refuse(format!(
                "the carrier's {}-iso-curve at {at} has a non-positive weight",
                direction.name()
            ));
        }
        points.push(Point3::new(x / w, y / w, z / w));
        curve_weights.push(w);
    }
    NurbsCurve::new(run_degree, run_knots.to_vec(), points, curve_weights).map_err(|error| {
        TerminationRefusal(format!(
            "the carrier's {}-iso-curve at {at} is not a valid curve: {error}",
            direction.name()
        ))
    })
}

/// `curve` cut to `[lo, hi]` by knot insertion, its parameterization kept.
fn sub_curve(curve: &NurbsCurve, lo: f64, hi: f64) -> Result<NurbsCurve, TerminationRefusal> {
    let split = |curve: &NurbsCurve, at: f64| {
        curve_split(curve, at)
            .map_err(|error| TerminationRefusal(format!("cutting a trace failed: {error}")))
    };
    let mut piece = curve.clone();
    let (start, end) = piece.domain();
    let eps = 1e-12 * (end - start).abs().max(1.0);
    if lo > start + eps {
        piece = split(&piece, lo)?.1;
    }
    let (_, end) = piece.domain();
    if hi < end - eps {
        piece = split(&piece, hi)?.0;
    }
    Ok(piece)
}

/// The iso-curve through the band vertex that carries the whole existing
/// trace, with the band vertex's and the kept vertex's parameters on it.
struct LocatedTrace {
    direction: IsoDirection,
    at: f64,
    curve: NurbsCurve,
    near: f64,
    far: f64,
}

fn locate_trace(
    surface: &NurbsSurface,
    trace: &SupportTrace,
    index: usize,
) -> Result<LocatedTrace, TerminationRefusal> {
    let tol = Tolerance::new();
    let foot = project_point_to_surface(surface, trace.near, 1e-12).map_err(|error| {
        TerminationRefusal(format!(
            "the band vertex on support {index} does not project onto the end face: {error}"
        ))
    })?;
    if foot.distance > tol.linear {
        return refuse(format!(
            "the band vertex on support {index} lies {:.3e} mm off the end face's carrier",
            foot.distance
        ));
    }
    let mut located = Vec::new();
    let mut nearest_miss = f64::INFINITY;
    for (direction, at, near) in [
        (IsoDirection::U, foot.u, foot.v),
        (IsoDirection::V, foot.v, foot.u),
    ] {
        let curve = iso_curve(surface, direction, at)?;
        let mut miss: f64 = 0.0;
        let mut far = None;
        for (i, point) in std::iter::once(trace.far)
            .chain(trace.probes.iter().copied())
            .enumerate()
        {
            let Ok(projection) = project_point_to_curve(&curve, point, 1e-12) else {
                miss = f64::INFINITY;
                break;
            };
            miss = miss.max(projection.distance);
            if i == 0 {
                far = Some(projection.parameter);
            }
        }
        nearest_miss = nearest_miss.min(miss);
        if let Some(far) = far
            && miss <= tol.linear
        {
            located.push(LocatedTrace {
                direction,
                at,
                curve,
                near,
                far,
            });
        }
    }
    match located.len() {
        1 => Ok(located.remove(0)),
        0 => refuse(format!(
            "its trace on support {index} is not an iso-parametric curve of the carrier (the \
             nearer iso-curve through the band vertex misses the trace by {nearest_miss:.3e} mm); \
             a general plane section of a NURBS surface has no exact NURBS form, and fitting one \
             would be an approximation"
        )),
        _ => refuse(format!(
            "its trace on support {index} lies on both iso-curves through the band vertex, so \
             its direction on the carrier is ambiguous"
        )),
    }
}

/// Resolve the termination of a band on the NURBS end face `surface`.
///
/// `traces` are the two supports' traces as the band leaves them, and
/// `line_direction` is the sharp line's direction (`n₀ × n₁`).
///
/// # Errors
///
/// A [`TerminationRefusal`] naming the measured reason the end face falls
/// outside the exact scope (see the module documentation).
pub(super) fn terminate(
    surface: &NurbsSurface,
    traces: [&SupportTrace; 2],
    line_direction: Vec3,
) -> Result<Termination, TerminationRefusal> {
    let tol = Tolerance::new();
    let located = [
        locate_trace(surface, traces[0], 0)?,
        locate_trace(surface, traces[1], 1)?,
    ];
    if located[0].direction == located[1].direction {
        return refuse(format!(
            "both of its traces are {}-iso-curves of the carrier, so they never cross",
            located[0].direction.name()
        ));
    }
    let (u, v) = if located[0].direction == IsoDirection::U {
        (located[0].at, located[1].at)
    } else {
        (located[1].at, located[0].at)
    };
    let corner = surface.evaluate(u, v);

    // The corner must be a regular point of the chart: there the two
    // iso-curves through it cross at a definite angle.
    let derivatives = surface.derivatives(u, v, 1);
    let (du, dv) = (derivatives[1][0], derivatives[0][1]);
    let chart_sine = du.cross(dv).length() / (du.length() * dv.length());
    if !(chart_sine.is_finite() && chart_sine >= MIN_CORNER_CHART_SINE) {
        return refuse(format!(
            "the carrier's parameterization degenerates at the corner (its u and v directions \
             there are {chart_sine:.3e} apart in sine, under {MIN_CORNER_CHART_SINE:.0e})"
        ));
    }

    // The traces' crossing lies on both supports, so on the sharp line: the
    // piercing.
    for (index, trace) in traces.iter().enumerate() {
        let residual = trace.plane.0.dot(corner - Point3::new(0.0, 0.0, 0.0)) - trace.plane.1;
        if residual.abs() > tol.linear {
            return refuse(format!(
                "its traces cross {:.3e} mm off support {index}, so they do not meet on the \
                 sharp line",
                residual.abs()
            ));
        }
    }
    if line_direction.normalize().is_err() {
        return refuse("the supports are parallel, so they have no sharp line");
    }

    let mut geometry = Vec::with_capacity(2);
    for (index, (trace, found)) in traces.iter().zip(&located).enumerate() {
        let at_corner = match found.direction {
            IsoDirection::U => v,
            IsoDirection::V => u,
        };
        // The band vertex lies strictly between the kept vertex and the
        // corner: the old trace is a sub-span of the re-cut one.
        let room = (found.near - found.far) * (at_corner - found.near);
        let scale = (at_corner - found.far).abs();
        if !(room > 0.0 && (found.near - found.far).abs() > 1e-12 * scale.max(1.0)) {
            return refuse(format!(
                "its trace on support {index} does not run on past the band vertex to the \
                 corner (it would fold back over the kept trace)"
            ));
        }
        let (lo, hi) = if found.far < at_corner {
            (found.far, at_corner)
        } else {
            (at_corner, found.far)
        };
        let piece = sub_curve(&found.curve, lo, hi)?;
        let (normal, d) = trace.plane;
        let off_plane = piece
            .control_points()
            .iter()
            .map(|point| (normal.dot(*point - Point3::new(0.0, 0.0, 0.0)) - d).abs())
            .fold(0.0_f64, f64::max);
        if off_plane > tol.linear {
            return refuse(format!(
                "the iso-curve carrying its trace on support {index} leaves the support's plane \
                 by up to {off_plane:.3e} mm (control net) before the corner"
            ));
        }
        let piece = if found.far > at_corner {
            piece.reversed()
        } else {
            piece
        };
        let (start, end) = piece.domain();
        let start_miss = (piece.evaluate(start) - trace.far).length();
        let end_miss = (piece.evaluate(end) - corner).length();
        if start_miss > tol.linear || end_miss > tol.linear {
            return refuse(format!(
                "the re-cut trace on support {index} misses its ends by {:.3e} mm",
                start_miss.max(end_miss)
            ));
        }
        let straight = piece.control_points().iter().all(|point| {
            super::point_line_distance(*point, trace.far, corner) <= tol.linear
                && (*point - trace.far).dot(corner - trace.far) >= -tol.linear
                && (*point - corner).dot(trace.far - corner) >= -tol.linear
        });
        geometry.push(if straight {
            TraceGeometry::Line
        } else {
            TraceGeometry::Curve(piece)
        });
    }
    let second = geometry.pop();
    let first = geometry.pop();
    let (Some(first), Some(second)) = (first, second) else {
        return refuse("a re-cut trace went missing");
    };
    Ok(Termination {
        corner,
        traces: [first, second],
    })
}

/// Refuse a sharp edge from `corner` to `other` that the end face's carrier
/// crosses away from its ends: the restored edge would pass through the end
/// face.
///
/// # Errors
///
/// A [`TerminationRefusal`] with the crossing's distance from the corner.
pub(super) fn sharp_edge_clear(
    surface: &NurbsSurface,
    corner: Point3,
    other: Point3,
) -> Result<(), TerminationRefusal> {
    let span = other - corner;
    let length = span.length();
    let Ok(direction) = span.normalize() else {
        return refuse("the sharp edge has no length");
    };
    let hits = remus_math::nurbs::intersection::intersect_line_nurbs(
        surface,
        corner,
        direction,
        REENTRY_SEEDS,
    )
    .map_err(|error| {
        TerminationRefusal(format!(
            "the sharp line could not be intersected with the end face: {error}"
        ))
    })?;
    let margin = REENTRY_END_FRACTION * length;
    for hit in hits {
        let along = (hit.point - corner).dot(direction);
        if along > margin && along < length - margin {
            return refuse(format!(
                "the end face's carrier crosses the restored sharp edge {along:.3e} mm from the \
                 corner, so the edge would pass through it"
            ));
        }
    }
    Ok(())
}

/// A re-cut trace edge: the existing edge `old`, kept at vertex `far`, runs
/// on to the corner along `geometry` (oriented from `far` to the corner).
pub(super) struct TraceRecut {
    pub(super) old: EdgeId,
    pub(super) far: VertexId,
    pub(super) geometry: TraceGeometry,
}

/// A band end on a NURBS face, resolved: the corner and both re-cut traces.
pub(super) struct NurbsEnd {
    pub(super) face: FaceId,
    pub(super) surface: NurbsSurface,
    pub(super) termination: Termination,
    pub(super) recuts: [TraceRecut; 2],
}

/// Interior samples of an edge's own curve over its authoritative domain, or
/// `None` when the edge carries no parameter authority (a curved edge
/// without a stored trim).
fn edge_probes(topo: &Topology, edge: EdgeId) -> Result<Option<Vec<Point3>>, OperationsError> {
    let data = topo.edge(edge)?;
    let start = topo.vertex(data.start())?.point();
    let end = topo.vertex(data.end())?.point();
    let Ok((t0, t1)) = data.strict_domain() else {
        return Ok(None);
    };
    Ok(Some(
        (1..=TRACE_PROBES)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let s = i as f64 / (TRACE_PROBES + 1) as f64;
                data.curve()
                    .evaluate_with_endpoints(t0 + (t1 - t0) * s, start, end)
            })
            .collect(),
    ))
}

/// Read the band's end on the NURBS face `end` and resolve its termination.
///
/// The end must meet the band along one contact edge whose vertices are the
/// two springs' ends, one per support, and at each of them the end face must
/// meet that support along one trace edge. `chain_ends[k]` are support `k`'s
/// spring-chain endpoints and `planes[k]` its unit plane.
///
/// # Errors
///
/// [`OperationsError::Unsupported`] (the curved-end refusal) naming what
/// falls outside the exact scope.
#[allow(clippy::too_many_arguments)]
pub(super) fn resolve_nurbs_end(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    end: FaceId,
    supports: [FaceId; 2],
    planes: [(Vec3, f64); 2],
    chain_ends: [[VertexId; 2]; 2],
    end_crosses: &[EdgeId],
) -> Result<NurbsEnd, OperationsError> {
    let refusal = |reason: String| super::nurbs_end_refusal(end, &reason);
    let FaceSurface::Nurbs(surface) = topo.face(end)?.surface() else {
        return Err(refusal("its carrier is not NURBS".to_string()));
    };
    let surface = surface.clone();
    let [cross] = end_crosses else {
        return Err(refusal(format!(
            "it meets the band along {} contact edges; the termination re-cuts one",
            end_crosses.len()
        )));
    };
    let cross_data = topo.edge(*cross)?;
    let cross_vertices = [cross_data.start(), cross_data.end()];
    if cross_vertices[0] == cross_vertices[1] {
        return Err(refusal(
            "its contact with the band is a closed loop".to_string(),
        ));
    }
    let all_chain_ends: Vec<VertexId> = chain_ends.iter().flatten().copied().collect();
    let face = topo.face(end)?;
    let mut face_edges = Vec::new();
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        face_edges.extend(topo.wire(wire)?.edges().iter().map(OrientedEdge::edge));
    }
    let mut traces = Vec::with_capacity(2);
    let mut recuts = Vec::with_capacity(2);
    for (k, ends) in chain_ends.iter().enumerate() {
        let near: Vec<VertexId> = cross_vertices
            .iter()
            .copied()
            .filter(|vertex| ends.contains(vertex))
            .collect();
        let [near] = near.as_slice() else {
            return Err(refusal(format!(
                "support {k}'s spring does not end at exactly one of its contact's vertices"
            )));
        };
        let mut candidates: Vec<EdgeId> = face_edges
            .iter()
            .copied()
            .filter(|edge| *edge != *cross)
            .filter(|edge| {
                topo.edge(*edge)
                    .is_ok_and(|data| data.start() == *near || data.end() == *near)
            })
            .collect();
        candidates.compact_sort_unstable_by_key(|edge| edge.index());
        candidates.dedup();
        let [trace_edge] = candidates.as_slice() else {
            return Err(refusal(format!(
                "it leaves support {k}'s band vertex along {} edges, not one trace",
                candidates.len()
            )));
        };
        let mut sharing: Vec<FaceId> = adjacency.faces_for_edge(*trace_edge).to_vec();
        sharing.compact_sort_unstable_by_key(|face| face.index());
        sharing.dedup();
        let mut expected = vec![end, supports[k]];
        expected.compact_sort_unstable_by_key(|face| face.index());
        if sharing != expected {
            return Err(refusal(format!(
                "its edge at support {k}'s band vertex is not its trace on that support"
            )));
        }
        let data = topo.edge(*trace_edge)?;
        let far = if data.start() == *near {
            data.end()
        } else {
            data.start()
        };
        if far == *near || cross_vertices.contains(&far) || all_chain_ends.contains(&far) {
            return Err(refusal(format!(
                "its trace on support {k} ends on the band at both vertices"
            )));
        }
        traces.push(SupportTrace {
            plane: planes[k],
            near: topo.vertex(*near)?.point(),
            far: topo.vertex(far)?.point(),
            probes: edge_probes(topo, *trace_edge)?.ok_or_else(|| {
                refusal(format!(
                    "its trace edge on support {k} has no stored parameter range to check \
                     against the carrier"
                ))
            })?,
        });
        recuts.push((*trace_edge, far));
    }
    let direction = planes[0].0.cross(planes[1].0);
    let termination = terminate(&surface, [&traces[0], &traces[1]], direction)
        .map_err(|reason| refusal(reason.0))?;
    let [first, second] = termination.traces.clone();
    Ok(NurbsEnd {
        face: end,
        surface,
        termination,
        recuts: [
            TraceRecut {
                old: recuts[0].0,
                far: recuts[0].1,
                geometry: first,
            },
            TraceRecut {
                old: recuts[1].0,
                far: recuts[1].1,
                geometry: second,
            },
        ],
    })
}

#[cfg(test)]
mod tests;
