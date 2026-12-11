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

/// Largest relative weight difference (after a common rescale) the
/// identity bound is evaluated for; the bound itself decides acceptance.
const WEIGHT_RELATIVE_LIMIT: f64 = 1e-3;

/// Largest ratio between the largest and smallest weight a conditioned net
/// may carry (see [`weights_conditioned`]).
pub(super) const MAX_WEIGHT_RATIO: f64 = 1e6;

/// Least gap between distinct knots of a conditioned knot vector, relative
/// to its domain length (see [`knots_conditioned`]).
pub(super) const MIN_KNOT_GAP: f64 = 1e-9;

/// Least domain length a conditioned knot vector may have, so its least
/// knot gap stays well above the absolute band `curve_knot_insert` counts
/// a knot's multiplicity in (1e-15).
const MIN_KNOT_DOMAIN: f64 = 1e-5;

/// Least knot gap of a conditioned knot vector in ulps of its largest knot
/// magnitude, so normalization (`(t − a) / L`) can neither merge nor reorder distinct
/// knots of a domain far from the origin.
const MIN_KNOT_GAP_ULPS: f64 = 64.0;

/// Largest control-point coordinate magnitude (mm) a conditioned net may
/// have, so homogeneous products stay far from overflow.
pub(super) const MAX_COORDINATE: f64 = 1e15;

/// Fraction of the linear tolerance a snapped cut may move the cut point by
/// (see [`snap_certified`]).
const SNAP_SLIVER: f64 = 1e-2;

/// Relative round-off (to the span's chord length, capped at a thousandth of
/// the linear tolerance) under which a re-cut span's control net counts as
/// on its chord, so the trace is stored as a `Line`. Far below the linear
/// tolerance on purpose: a span that bows by anything measurable keeps its
/// exact curve.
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

// ---------------------------------------------------------------------------
// Conditioning gates.
//
// The exact constructions below (contraction, knot insertion, splitting,
// reversal, the identity bound) are only as good as the floating-point data
// they read. Rather than repair each extreme, everything they touch must lie
// in a well-conditioned domain, and anything outside it refuses:
//
// - every weight is a normal positive `f64` and the largest is at most
//   [`MAX_WEIGHT_RATIO`] times the smallest; once rescaled so the largest is
//   one, every weight is in `[1e-6, 1]`, so no weight or weight sum is
//   subnormal, and knot insertion (convex combinations of weights) keeps
//   them in that range. A homogeneous product `N · w · P` can still be
//   subnormal when the basis value itself is, but its absolute error is
//   then below 2⁻¹⁰⁷⁴ against a weight sum of at least 1e-6;
// - every coordinate is finite and at most [`MAX_COORDINATE`];
// - every knot vector is non-decreasing over a domain at least
//   [`MIN_KNOT_DOMAIN`] long, and distinct knots are at least
//   [`MIN_KNOT_GAP`] times the domain length apart (equal knots exactly
//   equal), a gap that must also be [`MIN_KNOT_GAP_ULPS`] ulps of the
//   largest knot magnitude, so reflection, normalization and cutting never
//   merge or reorder distinct knots.

fn weights_conditioned(
    weights: impl IntoIterator<Item = f64>,
    what: &str,
) -> Result<(), TerminationRefusal> {
    let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
    for weight in weights {
        if !(weight.is_normal() && weight > 0.0) {
            return refuse(format!(
                "{what} has a weight {weight:e} that is not a normal positive number"
            ));
        }
        least = least.min(weight);
        most = most.max(weight);
    }
    if most / least > MAX_WEIGHT_RATIO {
        return refuse(format!(
            "{what}'s weights span a ratio of {:.3e}, over {MAX_WEIGHT_RATIO:.0e}",
            most / least
        ));
    }
    Ok(())
}

fn points_conditioned<'a>(
    points: impl IntoIterator<Item = &'a Point3>,
    what: &str,
) -> Result<(), TerminationRefusal> {
    for point in points {
        if [point.x(), point.y(), point.z()]
            .iter()
            .any(|value| !(value.is_finite() && value.abs() <= MAX_COORDINATE))
        {
            return refuse(format!(
                "{what} has a control point outside ±{MAX_COORDINATE:.0e} mm"
            ));
        }
    }
    Ok(())
}

/// The least gap between distinct knots of `knots`, or the refusal.
fn knots_conditioned(knots: &[f64], what: &str) -> Result<f64, TerminationRefusal> {
    let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
        return refuse(format!("{what} has no knots"));
    };
    let length = last - first;
    if !(length.is_finite() && length >= MIN_KNOT_DOMAIN) {
        return refuse(format!(
            "{what}'s knot domain is {length:e} long, under {MIN_KNOT_DOMAIN:.0e}"
        ));
    }
    let gap = MIN_KNOT_GAP * length;
    let magnitude = first.abs().max(last.abs());
    if gap < MIN_KNOT_GAP_ULPS * f64::EPSILON * magnitude {
        return refuse(format!(
            "{what}'s knot domain [{first}, {last}] is too short for its distance from \
             zero: its {gap:.3e} knot gap is under {MIN_KNOT_GAP_ULPS} ulps"
        ));
    }
    for pair in knots.windows(2) {
        let step = pair[1] - pair[0];
        if step.is_nan() || step < 0.0 {
            return refuse(format!("{what}'s knots decrease"));
        }
        if step != 0.0 && step < gap {
            return refuse(format!(
                "{what} has distinct knots {step:.3e} apart, under the {gap:.3e} knot gap"
            ));
        }
    }
    Ok(gap)
}

fn curve_conditioned(curve: &NurbsCurve, what: &str) -> Result<f64, TerminationRefusal> {
    weights_conditioned(curve.weights().iter().copied(), what)?;
    points_conditioned(curve.control_points(), what)?;
    knots_conditioned(curve.knots(), what)
}

/// The whole carrier inside the conditioned domain: weights, coordinates
/// and both knot vectors.
pub(super) fn surface_conditioned(surface: &NurbsSurface) -> Result<(), TerminationRefusal> {
    let what = "the end face's carrier";
    weights_conditioned(surface.weights().iter().flatten().copied(), what)?;
    points_conditioned(surface.control_points().iter().flatten(), what)?;
    knots_conditioned(surface.knots_u(), what)?;
    knots_conditioned(surface.knots_v(), what)?;
    Ok(())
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
    knots_conditioned(fixed_knots, "the end face's carrier")?;
    knots_conditioned(run_knots, "the end face's carrier")?;
    let span = basis::find_span(fixed_count, fixed_degree, at, fixed_knots);
    let basis_values = basis::basis_funs(span, at, fixed_degree, fixed_knots);
    let mut points = Vec::with_capacity(run_count);
    let mut curve_weights = Vec::with_capacity(run_count);
    let entry = |run: usize, offset: usize| {
        let fixed = span - fixed_degree + offset;
        match direction {
            IsoDirection::U => (net[fixed][run], weights[fixed][run]),
            IsoDirection::V => (net[run][fixed], weights[run][fixed]),
        }
    };
    // The rows the curve draws on (non-zero basis value) must be conditioned;
    // rows it does not reach are not read.
    let active: Vec<usize> = basis_values
        .iter()
        .enumerate()
        .filter(|(_, value)| **value != 0.0)
        .map(|(offset, _)| offset)
        .collect();
    weights_conditioned(
        (0..run_count)
            .flat_map(|run| active.iter().map(move |offset| (run, *offset)))
            .map(|(run, offset)| entry(run, offset).1),
        "the end face's carrier rows the iso-curve uses",
    )?;
    points_conditioned(
        (0..run_count)
            .flat_map(|run| active.iter().map(move |offset| (run, *offset)))
            .map(|(run, offset)| entry(run, offset).0)
            .collect::<Vec<_>>()
            .iter(),
        "the end face's carrier rows the iso-curve uses",
    )?;
    for run in 0..run_count {
        // Weights matter only up to a common factor per homogeneous point:
        // dividing by the largest weight among the entries this point
        // actually draws on (non-zero basis value) keeps the sums finite and
        // the active weights at full relative precision, whatever weights
        // the rest of the net carries.
        let scale = basis_values
            .iter()
            .enumerate()
            .filter(|(_, value)| **value != 0.0)
            .map(|(offset, _)| entry(run, offset).1)
            .fold(0.0_f64, f64::max);
        if !(scale.is_finite() && scale > 0.0) {
            return refuse(format!(
                "the carrier's {}-iso-curve at {at} has no finite positive weight",
                direction.name()
            ));
        }
        let (mut x, mut y, mut z, mut w) = (0.0, 0.0, 0.0, 0.0);
        for (offset, value) in basis_values.iter().enumerate() {
            if *value == 0.0 {
                // An entry the point does not draw on: its weight, divided
                // by the active scale, could overflow into `0 · ∞`.
                continue;
            }
            let (point, weight) = entry(run, offset);
            let scaled = value * (weight / scale);
            x += scaled * point.x();
            y += scaled * point.y();
            z += scaled * point.z();
            w += scaled;
        }
        let w_scaled = w;
        let w = w * scale;
        if !(w_scaled.is_finite() && w_scaled > 0.0 && w.is_finite() && w > 0.0) {
            return refuse(format!(
                "the carrier's {}-iso-curve at {at} has a non-positive weight",
                direction.name()
            ));
        }
        points.push(Point3::new(x / w_scaled, y / w_scaled, z / w_scaled));
        curve_weights.push(w);
    }
    // The curve's weights matter only up to a common factor too: bring the
    // largest to one so later knot insertion works in range.
    let largest = curve_weights.iter().copied().fold(0.0_f64, f64::max);
    for weight in &mut curve_weights {
        *weight /= largest;
    }
    NurbsCurve::new(run_degree, run_knots.to_vec(), points, curve_weights).map_err(|error| {
        TerminationRefusal(format!(
            "the carrier's {}-iso-curve at {at} is not a valid curve: {error}",
            direction.name()
        ))
    })
}

/// `curve` split at the interior parameter `at` into its two pieces, each
/// keeping its parameterization. A knot already at `at` is raised to the
/// degree by insertion; one already at full multiplicity (`degree + 1`, a
/// possible break) is split as it stands. Knot runs are read by exact
/// equality, so distinct knots are never merged; the curve must be
/// conditioned ([`curve_conditioned`]), and `at` snaps to a stored knot only
/// as [`snapped`] allows.
fn split_at(curve: &NurbsCurve, at: f64) -> Result<(NurbsCurve, NurbsCurve), TerminationRefusal> {
    let failed = |error: remus_math::MathError| {
        TerminationRefusal(format!("cutting a trace failed: {error}"))
    };
    let degree = curve.degree();
    let at = snapped(curve, at)?;
    #[allow(clippy::float_cmp)]
    let existing: Vec<f64> = curve
        .knots()
        .iter()
        .copied()
        .filter(|knot| *knot == at)
        .collect();
    let refined = if existing.len() < degree {
        curve_knot_insert(curve, at, degree - existing.len()).map_err(failed)?
    } else {
        curve.clone()
    };
    let knots = refined.knots();
    let points = refined.control_points();
    let weights = refined.weights();
    #[allow(clippy::float_cmp)]
    let Some(first) = knots.iter().position(|knot| *knot == at) else {
        return refuse("cutting a trace lost its knot");
    };
    #[allow(clippy::float_cmp)]
    let multiplicity = knots[first..]
        .iter()
        .take_while(|knot| **knot == at)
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

/// Traverse the curve in reverse with the parameter map `t → -t`. Negation
/// exactly preserves every knot interval, including on translated domains.
pub(super) fn reversed(curve: &NurbsCurve) -> Result<NurbsCurve, TerminationRefusal> {
    curve_conditioned(curve, "a trace curve")?;
    let knots = curve.knots().iter().rev().map(|knot| -knot).collect();
    let points: Vec<Point3> = curve.control_points().iter().rev().copied().collect();
    let weights: Vec<f64> = curve.weights().iter().rev().copied().collect();
    NurbsCurve::new(curve.degree(), knots, points, weights)
        .map_err(|error| TerminationRefusal(format!("reversing a trace curve failed: {error}")))
}

/// `curve` cut to `[lo, hi]`, its parameterization kept. A bound within the
/// knot gap of a stored knot (domain ends included) is that knot, by
/// [`snapped`].
fn sub_curve(curve: &NurbsCurve, lo: f64, hi: f64) -> Result<NurbsCurve, TerminationRefusal> {
    let mut piece = curve.clone();
    let (start, _) = piece.domain();
    let lo = snapped(&piece, lo)?;
    if lo > start {
        piece = split_at(&piece, lo)?.1;
    }
    let (_, end) = piece.domain();
    let hi = snapped(&piece, hi)?;
    if hi < end {
        piece = split_at(&piece, hi)?.0;
    }
    Ok(piece)
}

/// The parameter a cut of `curve` at `at` is made at: the stored knot
/// (domain ends included) when exactly one distinct knot lies within the
/// knot gap of `at` and the stretch of curve between them is certified to
/// stay within [`SNAP_SLIVER`] times the linear tolerance of that knot's point
/// ([`snap_certified`]); `at` itself when no knot is that close. Two knots
/// within the gap refuse as ambiguous.
fn snapped(curve: &NurbsCurve, at: f64) -> Result<f64, TerminationRefusal> {
    let gap = curve_conditioned(curve, "a trace curve")?;
    let mut near: Vec<f64> = curve
        .knots()
        .iter()
        .copied()
        .filter(|knot| (knot - at).abs() < gap)
        .collect();
    near.dedup();
    match near.as_slice() {
        [] => Ok(at),
        [knot] => {
            snap_certified(curve, at, *knot)?;
            Ok(*knot)
        }
        _ => refuse(format!(
            "cutting a trace at {at} is ambiguous between {} knots within the knot gap",
            near.len()
        )),
    }
}

/// Certify that moving a cut of `curve` from `at` to the stored knot `knot`
/// (within the knot gap of it) moves the cut point by at most
/// [`SNAP_SLIVER`] times the linear tolerance, or refuse.
///
/// On the piece of `curve` on `at`'s side of `knot`, clamped at `knot` with
/// control point `P₀ = C(knot)`, the first span `[knot, knot ± h]` reads
/// `C − P₀ = Σᵢ₌₁ᵖ Rᵢ (Pᵢ − P₀)`, and
/// `Σᵢ₌₁ᵖ Rᵢ ≤ (w_max / w_min)(1 − N₀) = (w_max / w_min)(1 − (1 − s)ᵖ)
/// ≤ (w_max / w_min) · p · s` for `s = |at − knot| / h`, so
/// `|C(t) − C(knot)| ≤ max |Pᵢ − P₀| · (w_max / w_min) · p · s` over the
/// whole stretch the snap skips or adds.
#[allow(clippy::float_cmp)]
fn snap_certified(curve: &NurbsCurve, at: f64, knot: f64) -> Result<(), TerminationRefusal> {
    let (start, end) = curve.domain();
    if at == knot || at <= start || at >= end {
        // Nothing moves, or the request lies outside the curve: no stretch
        // of curve is skipped.
        return Ok(());
    }
    let degree = curve.degree();
    if knot > start
        && knot < end
        && curve.knots().iter().filter(|&&value| value == knot).count() > degree
    {
        // The two one-sided endpoints need not coincide. A bound on the
        // sliver alone cannot protect a trim retaining the opposite side.
        return refuse("a cut cannot snap across a fully repeated interior knot");
    }
    let after = at > knot;
    let piece = if after {
        if knot == start {
            curve.clone()
        } else {
            split_at(curve, knot)?.1
        }
    } else if knot == end {
        curve.clone()
    } else {
        split_at(curve, knot)?.0
    };
    let (knots, points, weights) = (piece.knots(), piece.control_points(), piece.weights());
    let (count, knot_count) = (points.len(), knots.len());
    if degree == 0 || count <= degree || knot_count < 2 * (degree + 1) {
        return refuse("a trace curve is too short to bound a snapped cut on");
    }
    let (clamped, neighbour, anchor, others) = if after {
        (
            knots[..=degree].iter().all(|value| *value == knot),
            knots.iter().copied().find(|value| *value > knot),
            points[0],
            &points[1..=degree],
        )
    } else {
        (
            knots[knot_count - 1 - degree..]
                .iter()
                .all(|value| *value == knot),
            knots.iter().rev().copied().find(|value| *value < knot),
            points[count - 1],
            &points[count - 1 - degree..count - 1],
        )
    };
    let (true, Some(neighbour)) = (clamped, neighbour) else {
        return refuse("a trace curve is not clamped where a cut snaps to its end");
    };
    let fraction = (at - knot).abs() / (neighbour - knot).abs();
    let reach = others
        .iter()
        .map(|point| (*point - anchor).length())
        .fold(0.0_f64, f64::max);
    let (least, most) = weights
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(least, most), weight| {
            (least.min(*weight), most.max(*weight))
        });
    #[allow(clippy::cast_precision_loss)]
    let bound = reach * (most / least) * degree as f64 * fraction;
    let limit = SNAP_SLIVER * Tolerance::new().linear;
    if bound.is_nan() || bound > limit {
        return refuse(format!(
            "cutting a trace at {at} would snap to the knot {knot}, past a stretch of curve \
             up to {bound:.3e} mm long (certified bound), over {limit:.0e} mm"
        ));
    }
    Ok(())
}

/// `curve` reparameterized affinely onto `[0, 1]` (the same point set and
/// speed profile).
fn normalized(curve: &NurbsCurve) -> Result<NurbsCurve, TerminationRefusal> {
    let (start, end) = curve.domain();
    let length = end - start;
    if !(length.is_finite() && length > 0.0) {
        return refuse("a trace curve has an empty domain");
    }
    let knots = curve.knots();
    let order = curve.degree() + 1;
    #[allow(clippy::float_cmp)]
    let clamped = knots[..order].iter().all(|knot| *knot == start)
        && knots[knots.len() - order..].iter().all(|knot| *knot == end);
    if !clamped {
        return refuse("a trace curve must be clamped for the identity certificate");
    }
    let knots = knots.iter().map(|knot| (knot - start) / length).collect();
    // Weights only matter up to a common factor: bring the largest to one.
    let largest = curve.weights().iter().copied().fold(0.0_f64, f64::max);
    NurbsCurve::new(
        curve.degree(),
        knots,
        curve.control_points().to_vec(),
        curve
            .weights()
            .iter()
            .map(|weight| weight / largest)
            .collect(),
    )
    .map_err(|error| TerminationRefusal(format!("a trace curve does not normalize: {error}")))
}

/// Raise every knot of `curve` to the multiplicity it has in `target`,
/// values compared exactly (distinct knots are never matched).
#[allow(clippy::float_cmp)]
fn refined_to(curve: &NurbsCurve, target: &[f64]) -> Result<NurbsCurve, TerminationRefusal> {
    let mut refined = curve.clone();
    let mut index = 0;
    while index < target.len() {
        let value = target[index];
        let want = target[index..]
            .iter()
            .take_while(|knot| **knot == value)
            .count();
        index += want;
        let have = refined
            .knots()
            .iter()
            .filter(|knot| **knot == value)
            .count();
        if have < want {
            refined = curve_knot_insert(&refined, value, want - have).map_err(|error| {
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
    curve_conditioned(first, "the iso span").map_err(|refusal| refusal.0)?;
    curve_conditioned(second, "the existing trace").map_err(|refusal| refusal.0)?;
    let (first, second) = (
        normalized(first).map_err(|refusal| refusal.0)?,
        normalized(second).map_err(|refusal| refusal.0)?,
    );
    let first = refined_to(&first, second.knots()).map_err(|refusal| refusal.0)?;
    let second = refined_to(&second, first.knots()).map_err(|refusal| refusal.0)?;
    // Knots of the two that are distinct but closer than the knot gap leave
    // the shared basis ill-conditioned: refuse rather than compare on it.
    curve_conditioned(&first, "the iso span and the existing trace together")
        .map_err(|refusal| refusal.0)?;
    curve_conditioned(&second, "the iso span and the existing trace together")
        .map_err(|refusal| refusal.0)?;
    // One basis only: the knot vectors must be equal exactly (the union
    // refinement above inserts each curve's knots into the other).
    #[allow(clippy::float_cmp)]
    let knots_match = first.knots() == second.knots();
    if !knots_match {
        return Err("its knot vector cannot be brought to the iso-curve's".to_string());
    }
    // On one basis N with weights w (first) and w' = s·w·(1 + εᵢ) (second,
    // s the common factor), the rational bases satisfy
    // |R'ᵢ − Rᵢ| ≤ Rᵢ · 2ε/(1 − ε) for ε = max |εᵢ| < 1, so for any c
    //   |C − C'| ≤ max |Pᵢ − P'ᵢ| + 2ε/(1 − ε) · max |P'ᵢ − c|.
    let (wa, wb) = (first.weights(), second.weights());
    let ratio = wb[0] / wa[0];
    let epsilon = wa
        .iter()
        .zip(wb)
        .map(|(a, b)| (b / (a * ratio) - 1.0).abs())
        .fold(0.0_f64, f64::max);
    if !(epsilon.is_finite() && epsilon < WEIGHT_RELATIVE_LIMIT) {
        return Err(
            "its weights differ from the iso-curve's (another parameterization)".to_string(),
        );
    }
    let (pa, pb) = (first.control_points(), second.control_points());
    let count = pb.len() as f64;
    let centroid = pb.iter().fold(Vec3::new(0.0, 0.0, 0.0), |sum, point| {
        sum + (*point - Point3::new(0.0, 0.0, 0.0))
    }) * (1.0 / count);
    let center = Point3::new(centroid.x(), centroid.y(), centroid.z());
    let reach = pb
        .iter()
        .map(|point| (*point - center).length())
        .fold(0.0_f64, f64::max);
    let points = pa
        .iter()
        .zip(pb)
        .map(|(a, b)| (*a - *b).length())
        .fold(0.0_f64, f64::max);
    // A few ulps of slack for evaluating the bound itself.
    let epsilon = epsilon + 8.0 * f64::EPSILON;
    Ok(points + 2.0 * epsilon / (1.0 - epsilon) * reach)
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
             (certified bound)"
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
        let span = if far > near { reversed(&span)? } else { span };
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
    surface_conditioned(surface)?;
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
            reversed(&piece)?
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
        let straight = stays_line(&piece, trace.far, corner);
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

/// Whether the re-cut span `piece` from `far` to `corner` is straight to
/// round-off: every control point within [`STRAIGHT_ROUNDOFF`] of the
/// chord, measured relative to the chord's own length (never to how far the
/// span sits from the origin) and never above a thousandth of the linear
/// tolerance. Anything that bows more keeps its exact curve.
fn stays_line(piece: &NurbsCurve, far: Point3, corner: Point3) -> bool {
    let tol = Tolerance::new().linear;
    let flat = (STRAIGHT_ROUNDOFF * (corner - far).length()).min(1e-3 * tol);
    let chord = (corner - far).length();
    if chord <= 0.0 {
        return false;
    }
    // Overhang past either end, in mm: the projection onto the chord's unit
    // direction.
    piece.control_points().iter().all(|point| {
        super::point_line_distance(*point, far, corner) <= flat
            && (*point - far).dot(corner - far) / chord >= -flat
            && (*point - corner).dot(far - corner) / chord >= -flat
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
    // Only a hit at either end of the edge, to the linear tolerance, is not
    // a crossing. A grazing end face whose tangent root the solver reports a
    // little off the corner, on the edge's side, is therefore refused too:
    // refusing it is conservative, accepting a near-coincident second
    // crossing would not be.
    let tol = Tolerance::new().linear;
    for hit in hits {
        let along = (hit.point - corner).dot(direction);
        if along <= tol || along >= length - tol {
            continue;
        }
        return refuse(format!(
            "the end face's carrier crosses the restored sharp edge {along:.3e} mm from the \
             corner, so the edge would pass through it"
        ));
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
            if let Err(refusal) = curve_conditioned(curve, "its curve") {
                return Ok(Err(refusal.0));
            }
            match sub_curve(curve, t0.min(t1), t0.max(t1)) {
                Ok(piece) => {
                    let (start, end) = piece.domain();
                    let piece = if (piece.evaluate(start) - far).length()
                        <= (piece.evaluate(end) - far).length()
                    {
                        piece
                    } else {
                        match reversed(&piece) {
                            Ok(piece) => piece,
                            Err(refusal) => return Ok(Err(refusal.0)),
                        }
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
