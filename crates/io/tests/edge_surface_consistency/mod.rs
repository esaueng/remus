//! Opt-in geometry-consistency diagnostic for edge uses that carry no pcurve
//! (test support only; no production path calls it).
//!
//! Strict SameParameter validation
//! (`remus_topology::validation::check_same_parameter_strict`) compares a 3D
//! edge with its pcurve on a face. An edge use with no pcurve returns
//! `Ok(None)` there, so nothing checks that the edge lies on the face's
//! carrier at all. This module asks that question at sampled edge points
//! and answers it with bounds, never with an unchecked projection:
//!
//! - an **upper** bound on the point's distance to the carrier always comes
//!   from an actual evaluated carrier point (a Newton projection may seed it,
//!   but only the evaluated point's distance counts);
//! - a **lower** bound comes from closed forms (plane, cylinder, sphere: the
//!   distance to the carrier is `|n·p − d|`, `| |radial| − r |`,
//!   `| |p − c| − r |`, lengths formed scaled by the largest component so
//!   they neither overflow nor underflow) or, on NURBS carriers, from a
//!   branch and bound over rational Bézier sub-patches: with strictly positive
//!   weights a patch lies in the convex hull of its control points, so the
//!   distance to that hull's box, and to any plane separating the point from
//!   every control point, bounds the distance to the patch from below.
//!
//! Both bounds are widened by a rounding allowance: a fixed multiple of the
//! unit roundoff at the data's magnitude, grown with the subdivision depth
//! and the carrier's weight ratio. It is an estimate sized well above the
//! expected floating-point error, not a formally proven error bound. The
//! distance is to the face's whole carrier, not its trimmed region, which
//! only makes a mismatch lower bound weaker (the trimmed face is a subset),
//! so a [`UseVerdict::Mismatch`] witness is sound for the face as well.
//!
//! The NURBS lower bound is only taken where its inputs can be trusted:
//!
//! - weights are first divided by a power of two (exactly) so the largest
//!   lies in `[1, 2)`; a weight range that leaves a weight subnormal, or a
//!   ratio beyond `2⁶⁰`, is not bounded, so homogeneous products `w·P` never
//!   underflow into a collapsed control net;
//! - the Bézier decomposition compares knots to an absolute `1e-15`, so a
//!   knot vector with two distinct knots closer than `1e-12·(1 + |k|)` is not
//!   bounded, and the patches it returns must tile both parameter domains
//!   exactly, span for span, before any of them is used;
//! - control nets beyond `2⁵⁰⁰` in magnitude are not bounded (squared
//!   lengths would overflow), and any non-finite intermediate stops the
//!   search;
//! - an upper bound is never read as a lower one: a search whose certified
//!   lower bound exceeds an evaluated upper bound has contradicted itself
//!   and decides nothing.
//!
//! Each of these reports [`UseVerdict::Inconclusive`] with its own reason,
//! never either answer.
//!
//! What it does not claim:
//! - [`UseVerdict::NoMismatchAtSamples`] says each sampled edge point is
//!   within tolerance of the carrier; it is not a certificate for the edge
//!   between samples.
//! - Cone and torus carriers are reported [`UseVerdict::Unsupported`]: the
//!   kernel's closed-form point distances for them treat one nappe (cone) or
//!   are not proven global here, so they cannot serve as lower bounds.
//! - Running out of the per-sample work budget, or a bracket the rounding
//!   allowance cannot separate from the tolerance, is reported
//!   [`UseVerdict::Inconclusive`], never as either answer.

#![allow(dead_code)]

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use remus_math::nurbs::decompose::{BezierPatch, surface_to_bezier_patches};
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// Work and precision knobs.
#[derive(Debug, Clone, Copy)]
pub struct Options {
    /// Edge parameters sampled per use, ends included (at least 2).
    pub samples: usize,
    /// Sub-patch expansions allowed per sampled point on a NURBS carrier.
    pub max_expansions: usize,
    /// For a mismatch, refine until `upper − lower ≤ relative_bracket · upper`
    /// (or a quarter of the tolerance, whichever is larger).
    pub relative_bracket: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            samples: 33,
            max_expansions: 4096,
            relative_bracket: 1e-4,
        }
    }
}

/// Certified distance bracket from one edge point to a carrier.
#[derive(Debug, Clone, Copy)]
pub struct Witness {
    /// Edge parameter of the sampled point.
    pub t: f64,
    /// The sampled edge point.
    pub point: Point3,
    /// Certified lower bound on its distance to the carrier.
    pub lower: f64,
    /// Distance to an evaluated carrier point (upper bound).
    pub upper: f64,
    /// The tolerance the use was judged against.
    pub tolerance: f64,
}

/// Outcome for one edge use (or one edge against one carrier).
#[derive(Debug, Clone)]
pub enum UseVerdict {
    /// The use carries a pcurve: strict SameParameter owns it, not this check.
    HasPcurve,
    /// Every sampled point is within tolerance of the carrier (upper bounds).
    NoMismatchAtSamples {
        /// Largest upper bound over the samples.
        max_upper: f64,
        /// Samples taken.
        samples: usize,
    },
    /// At least one sampled point is certified farther than tolerance.
    Mismatch {
        /// The sample with the largest certified lower bound.
        witness: Witness,
        /// How many samples were certified off the carrier.
        off_samples: usize,
        /// Samples taken.
        samples: usize,
    },
    /// No sample is certified off, but at least one could not be decided.
    Inconclusive {
        /// Why: `"budget_exhausted"`, `"parameter_resolution"`,
        /// `"rounding_exceeds_tolerance"`, `"non_finite_arithmetic"`,
        /// `"contradictory_bounds"`, `"no_evaluated_carrier_point"`,
        /// `"knot_spacing_below_decomposition_resolution"`,
        /// `"bezier_decomposition_failed"`, `"bezier_coverage_mismatch"`,
        /// `"weight_range"` or `"magnitude_out_of_range"`.
        reason: &'static str,
        /// The first undecided sample's bracket.
        bracket: Witness,
    },
    /// The carrier or edge is outside what this check can bound.
    Unsupported {
        /// Machine-readable reason.
        reason: &'static str,
    },
}

/// One boundary use of an edge on a face.
#[derive(Debug, Clone)]
pub struct UseReport {
    /// The face.
    pub face: FaceId,
    /// The edge.
    pub edge: EdgeId,
    /// Orientation of the use.
    pub forward: bool,
    /// The verdict.
    pub verdict: UseVerdict,
}

/// Check every boundary use of every face of `solid`.
///
/// # Panics
///
/// On stale handles (test support).
#[must_use]
pub fn check_solid(topo: &Topology, solid: SolidId, options: Options) -> Vec<UseReport> {
    let mut reports = Vec::new();
    for face in solid_faces(topo, solid).expect("solid faces") {
        let face_data = topo.face(face).expect("face");
        for &loop_id in face_data.boundary_loops() {
            for &coedge_id in topo.face_loop(loop_id).expect("loop").coedges() {
                let coedge = topo.coedge(coedge_id).expect("coedge");
                let verdict = if coedge.pcurve().is_some() {
                    UseVerdict::HasPcurve
                } else {
                    check_edge_on_surface(topo, coedge.edge(), face_data.surface(), options)
                };
                reports.push(UseReport {
                    face,
                    edge: coedge.edge(),
                    forward: coedge.is_forward(),
                    verdict,
                });
            }
        }
    }
    reports
}

/// Check sampled points of `edge` against `surface`, whatever their pcurves.
///
/// The tolerance is the edge's effective tolerance (its own, else the larger
/// vertex tolerance), never below the kernel's linear tolerance.
///
/// # Panics
///
/// On stale handles (test support).
#[must_use]
pub fn check_edge_on_surface(
    topo: &Topology,
    edge_id: EdgeId,
    surface: &FaceSurface,
    options: Options,
) -> UseVerdict {
    let edge = topo.edge(edge_id).expect("edge");
    let start = topo.vertex(edge.start()).expect("start vertex");
    let end = topo.vertex(edge.end()).expect("end vertex");
    let tolerance = edge
        .effective_tolerance(start.tolerance().max(end.tolerance()))
        .max(Tolerance::new().linear);
    let Ok((t0, t1)) = edge.strict_domain() else {
        return UseVerdict::Unsupported {
            reason: "edge_domain_unavailable",
        };
    };
    let samples = options.samples.max(2);
    let mut max_upper = 0.0_f64;
    let mut best_off: Option<Witness> = None;
    let mut off_samples = 0;
    let mut undecided: Option<(&'static str, Witness)> = None;
    for i in 0..samples {
        #[allow(clippy::cast_precision_loss)]
        let s = i as f64 / (samples - 1) as f64;
        let t = if i + 1 == samples {
            t1
        } else {
            (t1 - t0).mul_add(s, t0)
        };
        let point = edge
            .curve()
            .evaluate_with_endpoints(t, start.point(), end.point());
        if !point.0.iter().all(|c| c.is_finite()) {
            return UseVerdict::Unsupported {
                reason: "non_finite_edge_sample",
            };
        }
        let bracket = match distance_bracket(point, surface, tolerance, options) {
            Ok(bracket) => bracket,
            Err(reason) => return UseVerdict::Unsupported { reason },
        };
        let witness = Witness {
            t,
            point,
            lower: bracket.lower,
            upper: bracket.upper,
            tolerance,
        };
        match bracket.decide(tolerance) {
            Decision::Off => {
                off_samples += 1;
                if best_off.is_none_or(|best| witness.lower > best.lower) {
                    best_off = Some(witness);
                }
            }
            Decision::On => max_upper = max_upper.max(bracket.upper),
            Decision::Undecided(reason) => {
                if undecided.is_none() {
                    undecided = Some((reason, witness));
                }
            }
        }
    }
    if let Some(witness) = best_off {
        UseVerdict::Mismatch {
            witness,
            off_samples,
            samples,
        }
    } else if let Some((reason, bracket)) = undecided {
        UseVerdict::Inconclusive { reason, bracket }
    } else {
        UseVerdict::NoMismatchAtSamples { max_upper, samples }
    }
}

#[derive(Debug, Clone, Copy)]
struct Bracket {
    lower: f64,
    upper: f64,
    /// Set when the bracket must not decide either way, whatever its values
    /// (a spent budget, non-finite arithmetic, contradictory bounds).
    unresolved: Option<&'static str>,
}

enum Decision {
    /// Certified farther than the tolerance.
    Off,
    /// Within the tolerance (upper bound).
    On,
    Undecided(&'static str),
}

impl Bracket {
    /// A bracket that decides nothing, for the given reason.
    const fn undecided(reason: &'static str) -> Self {
        Self {
            lower: 0.0,
            upper: f64::INFINITY,
            unresolved: Some(reason),
        }
    }

    /// Judge against `tolerance`. A side is taken only on a finite, ordered
    /// bracket: a lower bound past an upper bound, or an infinite upper
    /// bound (no evaluated carrier point), is evidence of a broken
    /// computation, not of a mismatch.
    fn decide(&self, tolerance: f64) -> Decision {
        if let Some(reason) = self.unresolved {
            return Decision::Undecided(reason);
        }
        if !(self.lower.is_finite() && self.upper.is_finite()) {
            return Decision::Undecided(if self.upper == f64::INFINITY && self.lower.is_finite() {
                "no_evaluated_carrier_point"
            } else {
                "non_finite_arithmetic"
            });
        }
        if self.lower > self.upper {
            return Decision::Undecided("contradictory_bounds");
        }
        if self.lower > tolerance {
            Decision::Off
        } else if self.upper <= tolerance {
            Decision::On
        } else {
            Decision::Undecided("rounding_exceeds_tolerance")
        }
    }
}

/// Rounding allowance for a handful of products and sums at magnitude `m`.
fn rounding(m: f64) -> f64 {
    64.0 * f64::EPSILON * (1.0 + m)
}

fn max_abs(p: Point3) -> f64 {
    p.x().abs().max(p.y().abs()).max(p.z().abs())
}

/// Euclidean length, scaled by the largest component so that it neither
/// overflows nor underflows for a finite vector; `None` when the vector or
/// its length is not finite.
fn scaled_length(v: Vec3) -> Option<f64> {
    let m = v.x().abs().max(v.y().abs()).max(v.z().abs());
    if !m.is_finite() {
        return None;
    }
    if m == 0.0 {
        return Some(0.0);
    }
    let (x, y, z) = (v.x() / m, v.y() / m, v.z() / m);
    let length = m * x.mul_add(x, y.mul_add(y, z * z)).sqrt();
    length.is_finite().then_some(length)
}

/// `a − b`, or `None` when a component overflows.
fn finite_difference(a: Point3, b: Point3) -> Option<Vec3> {
    let d = a - b;
    (d.x().is_finite() && d.y().is_finite() && d.z().is_finite()).then_some(d)
}

fn closed_form(distance: f64, magnitude: f64) -> Bracket {
    let slack = rounding(magnitude);
    if !(distance.is_finite() && slack.is_finite()) {
        return Bracket::undecided("non_finite_arithmetic");
    }
    Bracket {
        lower: (distance - slack).max(0.0),
        upper: distance + slack,
        unresolved: None,
    }
}

fn distance_bracket(
    point: Point3,
    surface: &FaceSurface,
    tolerance: f64,
    options: Options,
) -> Result<Bracket, &'static str> {
    let non_finite = Bracket::undecided("non_finite_arithmetic");
    match surface {
        FaceSurface::Plane { normal, d } => {
            if !(d.is_finite()
                && normal.x().is_finite()
                && normal.y().is_finite()
                && normal.z().is_finite())
            {
                return Err("degenerate_plane");
            }
            let Some(length) = scaled_length(*normal) else {
                return Ok(non_finite);
            };
            if length == 0.0 {
                return Err("degenerate_plane");
            }
            let unit = *normal * (1.0 / length);
            let offset = d / length;
            let signed = unit.dot(Vec3::new(point.x(), point.y(), point.z())) - offset;
            Ok(closed_form(signed.abs(), max_abs(point).max(offset.abs())))
        }
        FaceSurface::Cylinder(cylinder) => {
            let Some(axis_length) = scaled_length(cylinder.axis()) else {
                return Ok(non_finite);
            };
            if axis_length == 0.0 {
                return Err("degenerate_cylinder");
            }
            let axis = cylinder.axis() * (1.0 / axis_length);
            let Some(offset) = finite_difference(point, cylinder.origin()) else {
                return Ok(non_finite);
            };
            let radial = offset - axis * offset.dot(axis);
            let Some(radial_length) = scaled_length(radial) else {
                return Ok(non_finite);
            };
            let distance = (radial_length - cylinder.radius()).abs();
            let magnitude = max_abs(point)
                .max(max_abs(cylinder.origin()))
                .max(cylinder.radius());
            Ok(closed_form(distance, magnitude))
        }
        FaceSurface::Sphere(sphere) => {
            let Some(offset) = finite_difference(point, sphere.center()) else {
                return Ok(non_finite);
            };
            let Some(length) = scaled_length(offset) else {
                return Ok(non_finite);
            };
            let distance = (length - sphere.radius()).abs();
            let magnitude = max_abs(point)
                .max(max_abs(sphere.center()))
                .max(sphere.radius());
            Ok(closed_form(distance, magnitude))
        }
        FaceSurface::Cone(_) | FaceSurface::Torus(_) => Err("carrier_without_certified_distance"),
        FaceSurface::Nurbs(nurbs) => nurbs_bracket(point, nurbs, tolerance, options),
    }
}

/// A rational Bézier sub-patch in homogeneous coordinates `(w·x, w·y, w·z, w)`.
struct Patch {
    net: Vec<Vec<[f64; 4]>>,
    u: (f64, f64),
    v: (f64, f64),
    depth: u32,
    lower: f64,
}

impl PartialEq for Patch {
    fn eq(&self, other: &Self) -> bool {
        self.lower.total_cmp(&other.lower) == Ordering::Equal
    }
}
impl Eq for Patch {}
impl PartialOrd for Patch {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Patch {
    // Min-heap on the lower bound.
    fn cmp(&self, other: &Self) -> Ordering {
        other.lower.total_cmp(&self.lower)
    }
}

fn cartesian(h: [f64; 4]) -> Point3 {
    Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
}

fn split_column(column: &[[f64; 4]]) -> (Vec<[f64; 4]>, Vec<[f64; 4]>) {
    let n = column.len();
    let mut work = column.to_vec();
    let mut left = Vec::with_capacity(n);
    let mut right = vec![[0.0; 4]; n];
    left.push(work[0]);
    right[n - 1] = work[n - 1];
    for level in 1..n {
        for i in 0..n - level {
            for k in 0..4 {
                work[i][k] = 0.5 * (work[i][k] + work[i + 1][k]);
            }
        }
        left.push(work[0]);
        right[n - 1 - level] = work[n - 1 - level];
    }
    (left, right)
}

fn polygon_length(points: impl Iterator<Item = Point3>) -> f64 {
    let mut total = 0.0;
    let mut previous: Option<Point3> = None;
    for point in points {
        if let Some(prev) = previous {
            total += (point - prev).length();
        }
        previous = Some(point);
    }
    total
}

/// Split along the parameter whose control polygons are longer.
fn split(patch: &Patch) -> [Patch; 2] {
    let rows = patch.net.len();
    let cols = patch.net[0].len();
    let along_u: f64 = (0..cols)
        .map(|j| polygon_length((0..rows).map(|i| cartesian(patch.net[i][j]))))
        .sum();
    let along_v: f64 = patch
        .net
        .iter()
        .map(|row| polygon_length(row.iter().map(|h| cartesian(*h))))
        .sum();
    let depth = patch.depth + 1;
    if along_u * (cols as f64) >= along_v * (rows as f64) {
        let mut left = vec![vec![[0.0; 4]; cols]; rows];
        let mut right = vec![vec![[0.0; 4]; cols]; rows];
        for j in 0..cols {
            let column: Vec<_> = (0..rows).map(|i| patch.net[i][j]).collect();
            let (l, r) = split_column(&column);
            for i in 0..rows {
                left[i][j] = l[i];
                right[i][j] = r[i];
            }
        }
        let mid = 0.5 * (patch.u.0 + patch.u.1);
        [
            Patch {
                net: left,
                u: (patch.u.0, mid),
                v: patch.v,
                depth,
                lower: 0.0,
            },
            Patch {
                net: right,
                u: (mid, patch.u.1),
                v: patch.v,
                depth,
                lower: 0.0,
            },
        ]
    } else {
        let (left, right): (Vec<_>, Vec<_>) = patch.net.iter().map(|row| split_column(row)).unzip();
        let mid = 0.5 * (patch.v.0 + patch.v.1);
        [
            Patch {
                net: left,
                u: patch.u,
                v: (patch.v.0, mid),
                depth,
                lower: 0.0,
            },
            Patch {
                net: right,
                u: patch.u,
                v: (mid, patch.v.1),
                depth,
                lower: 0.0,
            },
        ]
    }
}

struct Search<'a> {
    surface: &'a NurbsSurface,
    point: Point3,
    /// Rounding allowance per subdivision level.
    slack_per_level: f64,
    upper: f64,
}

impl Search<'_> {
    fn slack(&self, depth: u32) -> f64 {
        self.slack_per_level * f64::from(depth + 4)
    }

    /// Distance to an evaluated carrier point: an upper bound.
    fn evaluate_upper(&mut self, u: f64, v: f64) -> Option<Point3> {
        let foot = self.surface.evaluate(u, v);
        let distance = scaled_length(finite_difference(foot, self.point)?)? + self.slack(0);
        if !distance.is_finite() {
            return None;
        }
        if distance < self.upper {
            self.upper = distance;
        }
        Some(foot)
    }

    /// Lower bound over the patch: the larger of the distance to its control
    /// box and the separation along the direction to its centre point.
    ///
    /// An error is a reason the bound cannot be trusted (the search then
    /// decides nothing): a weight that left the normal range or a
    /// non-finite coordinate.
    fn bound(&mut self, patch: &mut Patch) -> Result<(), &'static str> {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        let mut points = Vec::with_capacity(patch.net.len() * patch.net[0].len());
        for h in patch.net.iter().flatten() {
            if !(h[3].is_normal() && h[3] > 0.0) {
                return Err("weight_range");
            }
            let p = cartesian(*h);
            if !p.0.iter().all(|c| c.is_finite()) {
                return Err("non_finite_arithmetic");
            }
            for k in 0..3 {
                lo[k] = lo[k].min(p.0[k]);
                hi[k] = hi[k].max(p.0[k]);
            }
            points.push(p);
        }
        let mut gap2 = 0.0;
        for k in 0..3 {
            let excess = (lo[k] - self.point.0[k])
                .max(self.point.0[k] - hi[k])
                .max(0.0);
            gap2 += excess * excess;
        }
        let mut lower = gap2.sqrt();
        if !lower.is_finite() {
            return Err("non_finite_arithmetic");
        }
        let centre = (0.5 * (patch.u.0 + patch.u.1), 0.5 * (patch.v.0 + patch.v.1));
        if let Some(foot) = self.evaluate_upper(centre.0, centre.1) {
            let to_foot = foot - self.point;
            let length = scaled_length(to_foot).unwrap_or(0.0);
            if length > 0.0 {
                let n = to_foot * (1.0 / length);
                let separation = points
                    .iter()
                    .map(|p| n.dot(*p - self.point))
                    .fold(f64::INFINITY, f64::min);
                if !separation.is_finite() {
                    return Err("non_finite_arithmetic");
                }
                lower = lower.max(separation);
            }
        }
        patch.lower = (lower - self.slack(patch.depth)).max(0.0);
        Ok(())
    }
}

/// Magnitude past which a control net is not bounded: squared lengths of
/// coordinates up to `2⁵⁰⁰` (and of their differences) stay finite.
const MAX_MAGNITUDE: f64 = 3.273_390_607_896_142e150; // 2^500, exactly

/// Largest weight ratio bounded after normalisation; every weight then lies
/// in `[2⁻⁶⁰, 2)`, so the absolute error of an underflowing homogeneous
/// product (at most `2⁻¹⁰⁷⁴`) stays below `2⁻¹⁰¹⁴` once divided by a weight.
const MAX_WEIGHT_RATIO: f64 = 1.152_921_504_606_847e18; // 2^60, exactly

/// Relative spacing below which two distinct knots are not trusted to the
/// Bézier decomposition, which compares knots to an absolute `1e-15`.
const KNOT_RESOLUTION: f64 = 1e-12;

/// The binary exponent `e` with `2^e ≤ |x| < 2^(e+1)`, for a finite, nonzero
/// `x` (subnormals included).
fn binary_exponent(x: f64) -> i32 {
    let bits = x.abs().to_bits();
    #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
    let biased = (bits >> 52) as i32;
    if biased == 0 {
        // Subnormal: 2^-1074 times the mantissa.
        #[allow(clippy::cast_possible_wrap)]
        let top = 63 - bits.leading_zeros() as i32;
        top - 1074
    } else {
        biased - 1023
    }
}

/// `x · 2^e`, in steps that each keep the factor finite and normal. Exact
/// whenever the result is normal.
fn scale_by_power_of_two(mut x: f64, mut e: i32) -> f64 {
    while e != 0 {
        let step = e.clamp(-1000, 1000);
        x *= 2.0_f64.powi(step);
        e -= step;
    }
    x
}

/// The surface with every weight divided by the same power of two, so the
/// largest lies in `[1, 2)` (the same rational surface), or the reason the
/// weights cannot be normalised into a trustworthy range.
fn normalised_weights(surface: &NurbsSurface) -> Result<(NurbsSurface, f64), &'static str> {
    let w_max = surface
        .weights()
        .iter()
        .flatten()
        .copied()
        .fold(0.0_f64, f64::max);
    let shift = -binary_exponent(w_max);
    let weights: Vec<Vec<f64>> = surface
        .weights()
        .iter()
        .map(|row| {
            row.iter()
                .map(|&w| scale_by_power_of_two(w, shift))
                .collect()
        })
        .collect();
    let (mut lo, mut hi) = (f64::INFINITY, 0.0_f64);
    for &w in weights.iter().flatten() {
        if !w.is_normal() {
            return Err("weight_range");
        }
        lo = lo.min(w);
        hi = hi.max(w);
    }
    let ratio = hi / lo;
    if !(ratio.is_finite() && ratio <= MAX_WEIGHT_RATIO) {
        return Err("weight_range");
    }
    let normalised = NurbsSurface::new(
        surface.degree_u(),
        surface.degree_v(),
        surface.knots_u().to_vec(),
        surface.knots_v().to_vec(),
        surface.control_points().to_vec(),
        weights,
    )
    .map_err(|_| "weight_range")?;
    Ok((normalised, ratio))
}

/// Whether every two distinct knots are farther apart than the
/// decomposition's knot comparison can confuse.
// Exact comparison: equal knots are one knot, any other pair is distinct.
#[allow(clippy::float_cmp)]
fn knots_resolved(knots: &[f64]) -> bool {
    knots.windows(2).all(|pair| {
        pair[0] == pair[1]
            || pair[1] - pair[0] > KNOT_RESOLUTION * (1.0 + pair[0].abs().max(pair[1].abs()))
    })
}

/// The knot spans of `domain`: consecutive distinct knot values within it.
fn domain_spans(knots: &[f64], domain: (f64, f64)) -> Vec<(f64, f64)> {
    let mut values: Vec<f64> = knots
        .iter()
        .copied()
        .filter(|&k| domain.0 <= k && k <= domain.1)
        .collect();
    values.dedup();
    values.windows(2).map(|pair| (pair[0], pair[1])).collect()
}

/// Whether `patches` cover `surface`'s two domains exactly once, span for
/// span, each with a full `(p + 1) × (q + 1)` net.
fn patches_tile_domain(surface: &NurbsSurface, patches: &[BezierPatch]) -> bool {
    let spans_u = domain_spans(surface.knots_u(), surface.domain_u());
    let spans_v = domain_spans(surface.knots_v(), surface.domain_v());
    if spans_u.is_empty() || spans_v.is_empty() || patches.len() != spans_u.len() * spans_v.len() {
        return false;
    }
    let mut covered = vec![false; patches.len()];
    for patch in patches {
        let net = patch.surface.control_points();
        if net.len() != surface.degree_u() + 1
            || net.iter().any(|row| row.len() != surface.degree_v() + 1)
        {
            return false;
        }
        let (Some(iu), Some(iv)) = (
            spans_u.iter().position(|&span| span == patch.u_range),
            spans_v.iter().position(|&span| span == patch.v_range),
        ) else {
            return false;
        };
        let cell = &mut covered[iu * spans_v.len() + iv];
        if *cell {
            return false;
        }
        *cell = true;
    }
    true
}

/// A patch's net in homogeneous coordinates, or `None` when a product is
/// not finite or a weight is not normal.
fn homogeneous_net(patch: &BezierPatch) -> Option<Vec<Vec<[f64; 4]>>> {
    patch
        .surface
        .control_points()
        .iter()
        .zip(patch.surface.weights())
        .map(|(row, row_w)| {
            row.iter()
                .zip(row_w)
                .map(|(p, &w)| {
                    let h = [p.x() * w, p.y() * w, p.z() * w, w];
                    (w.is_normal() && h.iter().all(|c| c.is_finite())).then_some(h)
                })
                .collect()
        })
        .collect()
}

#[allow(clippy::too_many_lines)]
fn nurbs_bracket(
    point: Point3,
    surface: &NurbsSurface,
    tolerance: f64,
    options: Options,
) -> Result<Bracket, &'static str> {
    for &w in surface.weights().iter().flatten() {
        if !(w.is_finite() && w > 0.0) {
            return Err("non_positive_weight");
        }
    }
    let mut magnitude = max_abs(point);
    for p in surface.control_points().iter().flatten() {
        if !p.0.iter().all(|c| c.is_finite()) {
            return Err("non_finite_control_net");
        }
        magnitude = magnitude.max(max_abs(*p));
    }
    if magnitude > MAX_MAGNITUDE {
        return Ok(Bracket::undecided("magnitude_out_of_range"));
    }
    if !(knots_resolved(surface.knots_u()) && knots_resolved(surface.knots_v())) {
        return Ok(Bracket::undecided(
            "knot_spacing_below_decomposition_resolution",
        ));
    }
    let (surface, weight_ratio) = match normalised_weights(surface) {
        Ok(normalised) => normalised,
        Err(reason) => return Ok(Bracket::undecided(reason)),
    };
    let Ok(patches) = surface_to_bezier_patches(&surface) else {
        return Ok(Bracket::undecided("bezier_decomposition_failed"));
    };
    if !patches_tile_domain(&surface, &patches) {
        return Ok(Bracket::undecided("bezier_coverage_mismatch"));
    }
    let mut search = Search {
        surface: &surface,
        point,
        slack_per_level: rounding(magnitude) * weight_ratio,
        upper: f64::INFINITY,
    };
    // Seed the upper bound from a projection; only the evaluated point counts.
    if let Some((u, v)) = FaceSurface::Nurbs(surface.clone()).project_point(point) {
        let (u0, u1) = surface.domain_u();
        let (v0, v1) = surface.domain_v();
        if u.is_finite() && v.is_finite() {
            search.evaluate_upper(u.clamp(u0, u1), v.clamp(v0, v1));
        }
    }
    let mut heap = BinaryHeap::new();
    let mut pruned_lower = f64::INFINITY;
    for bezier in &patches {
        let Some(net) = homogeneous_net(bezier) else {
            return Ok(Bracket::undecided("weight_range"));
        };
        let mut patch = Patch {
            net,
            u: bezier.u_range,
            v: bezier.v_range,
            depth: 0,
            lower: 0.0,
        };
        if let Err(reason) = search.bound(&mut patch) {
            return Ok(Bracket::undecided(reason));
        }
        heap.push(patch);
    }
    let mut expansions = 0;
    loop {
        // Patches whose bound reaches the current upper cannot hold a closer
        // point; set them aside, keeping their bound in the global minimum.
        while heap.peek().is_some_and(|p| p.lower >= search.upper) {
            if let Some(p) = heap.pop() {
                pruned_lower = pruned_lower.min(p.lower);
            }
        }
        // The certified lower bound over the whole carrier. It is never
        // capped by the upper bound: the patch holding the evaluated point
        // bounds that point's distance from below, so a global lower bound
        // above an upper bound means one of them is wrong.
        let lower = heap
            .peek()
            .map_or(pruned_lower, |p| p.lower.min(pruned_lower));
        let upper = search.upper;
        if lower > upper {
            return Ok(Bracket::undecided("contradictory_bounds"));
        }
        if upper <= tolerance {
            return Ok(Bracket {
                lower,
                upper,
                unresolved: None,
            });
        }
        let target = (options.relative_bracket * upper).max(0.25 * tolerance);
        if lower > tolerance && upper - lower <= target {
            return Ok(Bracket {
                lower,
                upper,
                unresolved: None,
            });
        }
        let Some(patch) = heap.pop() else {
            // Every patch is set aside and none contradicts the upper bound.
            return Ok(Bracket {
                lower,
                upper,
                unresolved: None,
            });
        };
        let resolution = 1e-12 * (1.0 + patch.u.0.abs().max(patch.v.0.abs()));
        if expansions >= options.max_expansions
            || (patch.u.1 - patch.u.0 <= resolution && patch.v.1 - patch.v.0 <= resolution)
        {
            let reason = if expansions >= options.max_expansions {
                "budget_exhausted"
            } else {
                "parameter_resolution"
            };
            return Ok(Bracket {
                lower,
                upper,
                unresolved: (lower <= tolerance).then_some(reason),
            });
        }
        expansions += 1;
        for mut child in split(&patch) {
            if let Err(reason) = search.bound(&mut child) {
                return Ok(Bracket::undecided(reason));
            }
            if child.lower < search.upper {
                heap.push(child);
            } else {
                pruned_lower = pruned_lower.min(child.lower);
            }
        }
    }
}
