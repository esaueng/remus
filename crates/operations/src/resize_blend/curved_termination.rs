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
//! The existing trace edge must be the iso-curve span it is extended along,
//! by certificate rather than by sampling, so the kept boundary does not
//! move: a `Line` against a control net within the linear tolerance of the
//! segment; a NURBS edge against the iso span by control net, once both are
//! on one normalized domain and one knot vector (same degree, weights equal
//! up to a common factor); a circular arc against the iso span as one
//! rational quadratic segment, by its middle control point and shape
//! factor. Any other edge, or a different parameterization, refuses. A
//! re-cut trace whose iso span is straight to round-off stays a `Line`.
//!
//! **Refused, with the measured reason** ([`TerminationRefusal`]): a trace
//! that is not iso-parametric (a general plane section of a NURBS surface is
//! not a NURBS curve of bounded degree; fitting one would be an
//! approximation), both traces along one parameter direction, a carrier
//! whose parameterization degenerates at the corner, traces crossing off the
//! sharp line, a trace that would have to fold back past the band to reach
//! the corner, an existing trace not certified to be its iso-curve, and a
//! sharp edge the carrier crosses again before it reaches the corner.

use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::nurbs::basis;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::knot_ops::curve_knot_insert;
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

/// Seed grid of the line–surface intersection used for the re-entry check.
const REENTRY_SEEDS: usize = 32;

/// Points (interior, evenly spaced) at which the sharp line is measured
/// against the carrier between the corner and a hit, to tell the corner's
/// own grazing contact from a separate crossing.
const CONTACT_PROBES: usize = 7;

/// Relative tolerance on weights (after a common rescale) for two control
/// nets to describe the same rational curve.
const WEIGHT_RELATIVE_TOL: f64 = 1e-9;

/// Knot values closer than this, on a domain normalized to `[0, 1]`, are one
/// knot.
const KNOT_MATCH: f64 = 1e-10;

/// Relative round-off (to the coordinates' magnitude) under which a re-cut
/// span's control net counts as on its chord, so the trace is stored as a
/// `Line`. Far below the linear tolerance on purpose: a span that bows by
/// anything measurable keeps its exact curve.
const STRAIGHT_ROUNDOFF: f64 = 1024.0 * f64::EPSILON;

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
    /// The existing trace edge's geometry.
    pub(super) existing: ExistingTrace,
}

/// The existing trace edge, as the identity certificate reads it.
#[derive(Debug, Clone)]
pub(super) enum ExistingTrace {
    /// The segment from the kept vertex to the band vertex.
    Line,
    /// A NURBS curve over exactly the edge's trim, from the kept vertex to
    /// the band vertex.
    Curve(NurbsCurve),
    /// A circular arc from the kept vertex to the band vertex through
    /// `midpoint`, subtending `angle`.
    Arc {
        circle: Circle3D,
        midpoint: Point3,
        angle: f64,
    },
    /// Any other curve type, named.
    Other(&'static str),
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
    // Weights matter only up to a common factor; dividing by the largest
    // keeps the homogeneous sums finite for any finite positive net.
    let max_weight = surface.max_weight();
    if !(max_weight.is_finite() && max_weight > 0.0) {
        return refuse("the carrier has no finite positive weight");
    }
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
            let scaled = value * (weight / max_weight);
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

/// `curve` split at the interior parameter `at` into its two pieces, each
/// keeping its parameterization. A knot already at `at` (to `eps`) is
/// raised to the degree by insertion; one already at full multiplicity
/// (`degree + 1`, a possible break) is split as it stands.
fn split_at(
    curve: &NurbsCurve,
    at: f64,
    eps: f64,
) -> Result<(NurbsCurve, NurbsCurve), TerminationRefusal> {
    let failed = |error: remus_math::MathError| {
        TerminationRefusal(format!("cutting a trace failed: {error}"))
    };
    let degree = curve.degree();
    let existing: Vec<f64> = curve
        .knots()
        .iter()
        .copied()
        .filter(|knot| (knot - at).abs() <= eps)
        .collect();
    // Snap to the stored knot so insertion counts it.
    let at = existing.first().copied().unwrap_or(at);
    let refined = if existing.len() < degree {
        curve_knot_insert(curve, at, degree - existing.len()).map_err(failed)?
    } else {
        curve.clone()
    };
    let knots = refined.knots();
    let points = refined.control_points();
    let weights = refined.weights();
    let Some(first) = knots.iter().position(|knot| (knot - at).abs() <= eps) else {
        return refuse("cutting a trace lost its knot");
    };
    let multiplicity = knots[first..]
        .iter()
        .take_while(|knot| (*knot - at).abs() <= eps)
        .count();
    if multiplicity < degree || first == 0 || first + multiplicity >= knots.len() {
        return refuse("cutting a trace left no interior knot of full multiplicity");
    }
    // Left: control points before the knot run; right: from the last point
    // the knot run leaves shared (the point at `at` for multiplicity
    // `degree`, the next one for `degree + 1`).
    let right_start = first + multiplicity - degree - 1;
    let mut left_knots = knots[..first].to_vec();
    left_knots.extend(std::iter::repeat_n(at, degree + 1));
    let mut right_knots = vec![at; degree + 1];
    right_knots.extend_from_slice(&knots[first + multiplicity..]);
    let left = NurbsCurve::new(
        degree,
        left_knots,
        points[..first].to_vec(),
        weights[..first].to_vec(),
    )
    .map_err(failed)?;
    let right = NurbsCurve::new(
        degree,
        right_knots,
        points[right_start..].to_vec(),
        weights[right_start..].to_vec(),
    )
    .map_err(failed)?;
    Ok((left, right))
}

/// `curve` cut to `[lo, hi]`, its parameterization kept.
fn sub_curve(curve: &NurbsCurve, lo: f64, hi: f64) -> Result<NurbsCurve, TerminationRefusal> {
    let mut piece = curve.clone();
    let (start, end) = piece.domain();
    let eps = 1e-12 * (end - start).abs().max(1.0);
    if lo > start + eps {
        piece = split_at(&piece, lo, eps)?.1;
    }
    let (_, end) = piece.domain();
    if hi < end - eps {
        piece = split_at(&piece, hi, eps)?.0;
    }
    Ok(piece)
}

/// `curve` reparameterized affinely onto `[0, 1]` (the same point set and
/// speed profile).
fn normalized(curve: &NurbsCurve) -> Result<NurbsCurve, TerminationRefusal> {
    let (start, end) = curve.domain();
    let length = end - start;
    if !(length.is_finite() && length > 0.0) {
        return refuse("a trace curve has an empty domain");
    }
    let knots = curve
        .knots()
        .iter()
        .map(|knot| ((knot - start) / length).clamp(0.0, 1.0))
        .collect();
    NurbsCurve::new(
        curve.degree(),
        knots,
        curve.control_points().to_vec(),
        curve.weights().to_vec(),
    )
    .map_err(|error| TerminationRefusal(format!("a trace curve does not normalize: {error}")))
}

/// Raise every knot of `curve` to the multiplicity it has in `target`
/// (matching values to [`KNOT_MATCH`]).
fn refined_to(curve: &NurbsCurve, target: &[f64]) -> Result<NurbsCurve, TerminationRefusal> {
    let mut refined = curve.clone();
    let mut index = 0;
    while index < target.len() {
        let value = target[index];
        let want = target[index..]
            .iter()
            .take_while(|knot| (*knot - value).abs() <= KNOT_MATCH)
            .count();
        index += want;
        let existing: Vec<f64> = refined
            .knots()
            .iter()
            .copied()
            .filter(|knot| (knot - value).abs() <= KNOT_MATCH)
            .collect();
        if existing.len() < want {
            let at = existing.first().copied().unwrap_or(value);
            refined = curve_knot_insert(&refined, at, want - existing.len()).map_err(|error| {
                TerminationRefusal(format!("refining a trace curve failed: {error}"))
            })?;
        }
    }
    Ok(refined)
}

/// The largest control-point distance between `first` and `second` when
/// both are one rational curve written on one normalized domain and one
/// knot vector, or the reason they are not.
fn same_curve(first: &NurbsCurve, second: &NurbsCurve) -> Result<f64, String> {
    if first.degree() != second.degree() {
        return Err(format!(
            "it has degree {} where the iso-curve has degree {}",
            second.degree(),
            first.degree()
        ));
    }
    let (first, second) = (
        normalized(first).map_err(|refusal| refusal.0)?,
        normalized(second).map_err(|refusal| refusal.0)?,
    );
    let first = refined_to(&first, second.knots()).map_err(|refusal| refusal.0)?;
    let second = refined_to(&second, first.knots()).map_err(|refusal| refusal.0)?;
    let knots_match = first.knots().len() == second.knots().len()
        && first
            .knots()
            .iter()
            .zip(second.knots())
            .all(|(a, b)| (a - b).abs() <= KNOT_MATCH);
    if !knots_match {
        return Err("its knot vector differs from the iso-curve's".to_string());
    }
    let (wa, wb) = (first.weights(), second.weights());
    let (scale_a, scale_b) = (wa[0], wb[0]);
    let weights_match = wa.iter().zip(wb).all(|(a, b)| {
        let (a, b) = (a / scale_a, b / scale_b);
        (a - b).abs() <= WEIGHT_RELATIVE_TOL * a.max(b)
    });
    if !weights_match {
        return Err(
            "its weights differ from the iso-curve's (another parameterization)".to_string(),
        );
    }
    Ok(first
        .control_points()
        .iter()
        .zip(second.control_points())
        .map(|(a, b)| (*a - *b).length())
        .fold(0.0_f64, f64::max))
}

/// Certify that the existing trace edge is the iso-curve span `piece`
/// (oriented from the kept vertex to the band vertex), or say why not.
fn certify_identity(piece: &NurbsCurve, trace: &SupportTrace) -> Result<(), String> {
    let tol = Tolerance::new().linear;
    let deviation = match &trace.existing {
        ExistingTrace::Line => piece
            .control_points()
            .iter()
            .map(|point| {
                let along = (*point - trace.far).dot(trace.near - trace.far);
                let beyond = if along < 0.0 {
                    (*point - trace.far).length()
                } else if along > (trace.near - trace.far).dot(trace.near - trace.far) {
                    (*point - trace.near).length()
                } else {
                    0.0
                };
                super::point_line_distance(*point, trace.far, trace.near).max(beyond)
            })
            .fold(0.0_f64, f64::max),
        ExistingTrace::Curve(existing) => same_curve(piece, existing)?,
        ExistingTrace::Arc {
            circle,
            midpoint,
            angle,
        } => {
            if !(*angle > 0.0 && *angle < std::f64::consts::PI - 1e-6) {
                return Err(format!(
                    "it is a circular arc of {angle:.6} rad; only arcs under a half turn are \
                     compared, as one rational quadratic segment"
                ));
            }
            let (points, weights) = (piece.control_points(), piece.weights());
            if piece.degree() != 2 || points.len() != 3 {
                return Err(
                    "it is a circular arc and its iso-curve span is not one rational quadratic \
                     segment"
                        .to_string(),
                );
            }
            // The arc as a rational quadratic with the piece's end weights:
            // middle point on the bisector at R / cos(θ/2), middle weight
            // cos(θ/2) · √(w₀ w₂).
            let half = 0.5 * angle;
            let bisector = (*midpoint - circle.center())
                .normalize()
                .map_err(|error| format!("its arc has no midpoint direction: {error}"))?;
            let middle = circle.center() + bisector * (circle.radius() / half.cos());
            let middle_weight = half.cos() * (weights[0] * weights[2]).sqrt();
            let arc = NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![trace.far, middle, trace.near],
                vec![weights[0], middle_weight, weights[2]],
            )
            .map_err(|error| format!("its arc has no rational form: {error}"))?;
            same_curve(piece, &arc)?
        }
        ExistingTrace::Other(kind) => {
            return Err(format!(
                "it is a {kind} edge, which is not compared with an iso-curve"
            ));
        }
    };
    if deviation > tol {
        return Err(format!(
            "it departs from the iso-curve through its ends by up to {deviation:.3e} mm \
             (control net)"
        ));
    }
    Ok(())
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
    let mut uncertified = None;
    for (direction, at, near) in [
        (IsoDirection::U, foot.u, foot.v),
        (IsoDirection::V, foot.v, foot.u),
    ] {
        let curve = iso_curve(surface, direction, at)?;
        let Ok(projection) = project_point_to_curve(&curve, trace.far, 1e-12) else {
            continue;
        };
        nearest_miss = nearest_miss.min(projection.distance);
        if projection.distance > tol.linear {
            continue;
        }
        let far = projection.parameter;
        // The kept trace must be this iso-curve's span from the kept vertex
        // to the band vertex, by certificate.
        let (lo, hi) = if far < near { (far, near) } else { (near, far) };
        if hi - lo <= 1e-12 * (hi.abs().max(lo.abs()).max(1.0)) {
            continue;
        }
        let span = sub_curve(&curve, lo, hi)?;
        let span = if far > near { span.reversed() } else { span };
        match certify_identity(&span, trace) {
            Ok(()) => located.push(LocatedTrace {
                direction,
                at,
                curve,
                near,
                far,
            }),
            Err(reason) => uncertified = Some(reason),
        }
    }
    match located.len() {
        1 => Ok(located.remove(0)),
        0 if nearest_miss <= tol.linear => refuse(format!(
            "its trace edge on support {index} is not certified to be the iso-curve through \
             its ends: {}",
            uncertified.unwrap_or_else(|| "no iso span to compare".to_string())
        )),
        0 => refuse(format!(
            "its trace on support {index} is not an iso-parametric curve of the carrier (the \
             nearer iso-curve through the band vertex misses its kept vertex by {nearest_miss:.3e} mm); \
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
        // A span straight to round-off (a ruling, or an iso-line of a
        // degree-one direction) stays a line; any measurable bow keeps the
        // exact curve rather than its chord.
        let scale = 1.0
            + [trace.far, corner]
                .iter()
                .flat_map(|point| [point.x().abs(), point.y().abs(), point.z().abs()])
                .fold(0.0_f64, f64::max);
        let flat = STRAIGHT_ROUNDOFF * scale;
        let straight = piece.control_points().iter().all(|point| {
            super::point_line_distance(*point, trace.far, corner) <= flat
                && (*point - trace.far).dot(corner - trace.far) >= -flat
                && (*point - corner).dot(trace.far - corner) >= -flat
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
    let tol = Tolerance::new().linear;
    for hit in hits {
        let along = (hit.point - corner).dot(direction);
        // Only the edge's own ends, to the linear tolerance, are not
        // crossings.
        if along <= tol || along >= length - tol {
            continue;
        }
        // A root reported beside the corner of an end face the sharp line
        // grazes (its tangent root, settled a little off): the line stays on
        // the carrier, to the linear tolerance, all the way from the corner
        // to it. A separate crossing has the carrier leave the line between.
        #[allow(clippy::cast_precision_loss)]
        let grazing = (1..=CONTACT_PROBES).all(|i| {
            let point = corner + direction * (along * i as f64 / (CONTACT_PROBES + 1) as f64);
            project_point_to_surface(surface, point, 1e-12).is_ok_and(|foot| foot.distance <= tol)
        });
        if !grazing {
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

/// The existing trace edge's geometry over its authoritative domain, from
/// the kept vertex `far` to the band vertex `near`, or why it cannot be
/// read (a curved edge without a stored trim, or one whose curve does not
/// run between its vertices).
fn existing_trace(
    topo: &Topology,
    edge: EdgeId,
    far: Point3,
    near: Point3,
) -> Result<Result<ExistingTrace, String>, OperationsError> {
    let tol = Tolerance::new().linear;
    let data = topo.edge(edge)?;
    let domain = data.strict_domain();
    Ok(match data.curve() {
        remus_topology::edge::EdgeCurve::Line => Ok(ExistingTrace::Line),
        remus_topology::edge::EdgeCurve::NurbsCurve(curve) => {
            let Ok((t0, t1)) = domain else {
                return Ok(Err("it has no stored parameter range".to_string()));
            };
            match sub_curve(curve, t0.min(t1), t0.max(t1)) {
                Ok(piece) => {
                    let (start, end) = piece.domain();
                    let piece = if (piece.evaluate(start) - far).length()
                        <= (piece.evaluate(end) - far).length()
                    {
                        piece
                    } else {
                        piece.reversed()
                    };
                    let (start, end) = piece.domain();
                    if (piece.evaluate(start) - far).length() > tol
                        || (piece.evaluate(end) - near).length() > tol
                    {
                        Err("its curve does not run between its vertices".to_string())
                    } else {
                        Ok(ExistingTrace::Curve(piece))
                    }
                }
                Err(refusal) => Err(refusal.0),
            }
        }
        remus_topology::edge::EdgeCurve::Circle(circle) => {
            let Ok((t0, t1)) = domain else {
                return Ok(Err("it has no stored parameter range".to_string()));
            };
            Ok(ExistingTrace::Arc {
                circle: circle.clone(),
                midpoint: circle.evaluate(0.5 * (t0 + t1)),
                angle: (t1 - t0).abs(),
            })
        }
        other => Ok(ExistingTrace::Other(other.type_tag())),
    })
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
        let (near_point, far_point) = (topo.vertex(*near)?.point(), topo.vertex(far)?.point());
        let existing = existing_trace(topo, *trace_edge, far_point, near_point)?
            .map_err(|reason| refusal(format!("its trace edge on support {k}: {reason}")))?;
        traces.push(SupportTrace {
            plane: planes[k],
            near: near_point,
            far: far_point,
            existing,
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
