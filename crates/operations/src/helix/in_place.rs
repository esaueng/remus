//! Exact in-place helical sweep: a planar profile carried by a screw motion
//! about an axis line, starting where the profile sits.
//!
//! At turn angle `φ ∈ [0, Φ]` (`Φ = 2π · turns`, right-handed about the unit
//! axis `a` through `O`) every profile point `P = O + z·a + r` (`r ⟂ a`) moves
//! to
//!
//! ```text
//! M_φ(P) = O + (z + pitch · φ / 2π)·a + cos φ · r + sin φ · (a × r)
//! ```
//!
//! The radius is implied by where the profile sits; nothing is teleported.
//!
//! ## Construction
//!
//! Every profile boundary edge is converted to its **exact** NURBS form
//! (lines, circular and elliptic arcs, parabolic and hyperbolic arcs, NURBS
//! sub-spans). A closed edge is split into two exact halves so every side
//! face is a four-sided patch. Each edge's side face is the tensor product of
//! that NURBS with the rotation written as rational quadratic arc spans
//! (weights `[1, cos(α/2), 1]`, middle control point scaled radially by
//! `1 / cos(α/2)`, Piegl & Tiller's surface of revolution), with the axial
//! rise added per control row: `0`, `h/2` and `h` at a span's start, middle
//! and end. NURBS are affine invariant and the rotation part has the same
//! weights in every row, so each surface point is exactly `M_φ(C(u))` for the
//! angle `φ` the arc span reaches — the rotation is exact, the surfaces are
//! round, not faceted — **except** that the rise is not linear in that angle.
//! That axial offset is the construction's only approximation; see
//! [`rise_deviation_bound`] for its bound and [`segments_for`] for how the
//! span count keeps it below tolerance.
//!
//! One multi-span surface per profile edge covers every turn (double interior
//! knots at span joints, like [`super::make_helix_curve`]). Each profile
//! vertex's rail is the same construction applied to one point, so its
//! control points are the surfaces' boundary rows, bit for bit. The start cap
//! is the profile's own plane and edges; the end cap is the profile moved by
//! the full motion `M_Φ`, a rigid transform, with exactly transformed edges.
//!
//! ## Refusals
//!
//! A zero or non-finite axis, a zero or non-finite pitch, a non-positive,
//! non-finite or too-large turn count, a non-planar profile, a profile that
//! touches, straddles, encircles or wraps around the axis, a profile the
//! motion does not cross transversally (it would fold through itself), and
//! coils that would overlap (see [`check_profile`]).

use std::f64::consts::TAU;

use remus_math::curves::{Circle3D, Ellipse3D, Hyperbola3D, Parabola3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::knot_ops::curve_split;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use super::MAX_HELIX_SEGMENTS;
use crate::OperationsError;

mod clearance;
mod radial;

/// Target for the rise deviation, relative to `|pitch|`.
const RISE_RELATIVE_TOLERANCE: f64 = 1e-6;

/// Safety factor on the leading-order rise deviation. The exact maximum of
/// the deviation over a span of angle `α ≤ π/2`, divided by the leading-order
/// term `|h| α² / (72√3)`, rises monotonically from 1 (as `α → 0`) to 1.0659
/// at `α = π/2`; the factor covers that whole range (pinned by
/// `rise_deviation_bound_covers_the_exact_maximum`).
const RISE_BOUND_SAFETY: f64 = 1.07;

/// Samples per profile piece for the geometric refusal checks.
const CHECK_SAMPLES: usize = 32;

/// Relative scale for the geometric refusal margins.
const CHECK_RELATIVE_MARGIN: f64 = 1e-9;

/// Bound on the axial deviation `|z(t) − h · θ(t) / α|` of one rational
/// quadratic arc span of angle `α` (`0 < α ≤ π/2`) that rises `h`.
///
/// The arc's control rows rise `0`, `h/2`, `h` with weights `1`, `cos(α/2)`,
/// `1`. Writing the span parameter as `s = 2t − 1 ∈ [−1, 1]` and
/// `τ = tan(α/4)`, the arc's angle from the span middle is exactly
/// `θ − α/2 = 2·atan(τ s)` while the rational rise is
/// `z/h − 1/2 = s (1 + τ²) / (2 (1 + τ² s²))`. Their difference is odd in
/// `s`, vanishes at both ends and the middle, and expands as
/// `(α²/48)(s − s³) + O(α⁴)`, which peaks at `s = 1/√3`:
///
/// ```text
/// max |z − h θ/α| = |h| α² / (72√3) · (1 + O(α²))
/// ```
///
/// [`RISE_BOUND_SAFETY`] covers the `O(α²)` excess for every `α ≤ π/2`.
/// This is an **approximation bound**: the rise is the one quantity the
/// rational construction cannot reproduce exactly, and every surface and rail
/// point sits within this distance of the exact screw-motion point at the
/// same angle, displaced purely along the axis.
#[must_use]
fn rise_deviation_bound(alpha: f64, rise: f64) -> f64 {
    RISE_BOUND_SAFETY * rise.abs() * alpha * alpha / (72.0 * 3.0_f64.sqrt())
}

/// The axial-rise tolerance for a given pitch: `1e-6 · |pitch|`, but never
/// tighter than the kernel's linear tolerance.
///
/// **Deliberately looser than the linear tolerance** once `|pitch| > 0.1`:
/// at pitch 5 the side faces may sit up to 5 µm off the exact screw surface
/// (the [`rise_deviation_bound`], an axial offset only), not 0.1 µm. The
/// span count grows with the cube root of `|pitch| / tolerance`, so holding
/// 1e-7 would take 257 spans a turn at pitch 5 and about 700 at pitch 100
/// instead of 70. Every span is control rows in each side face, so that
/// multiplies the STEP size (a 3-turn spring is ~0.7 MB at 70 spans a turn)
/// and the cost of every intersection, projection and tessellation against
/// the faces, for an error far below any manufacturing or modelling
/// significance. The relative target also keeps the span count independent
/// of scale; the floor stops a tiny pitch from demanding precision below
/// what the kernel resolves (fewer spans a turn below `|pitch| = 0.1`).
/// Topology is unaffected: rails are the faces' own boundary rows and the
/// end cap is exact, so edges lie on their faces exactly.
fn rise_tolerance(pitch: f64) -> f64 {
    (RISE_RELATIVE_TOLERANCE * pitch.abs()).max(Tolerance::new().linear)
}

/// The smallest total span count whose rise deviation stays within
/// `tolerance`, with every span at most a quarter turn.
///
/// With `n` spans over `Φ = 2π·turns` rising `H = pitch·turns`, each span has
/// `α = Φ/n` and `h = H/n`, so [`rise_deviation_bound`] is
/// `C·|pitch|·turns·Φ²/n³`: the deviation falls with the cube of the span
/// count. Spans per turn are therefore `∛(4π²·C·|pitch| / tolerance)` with
/// `C` the bound's constant — 70 for the relative tolerance `1e-6`.
///
/// # Errors
///
/// [`OperationsError::InvalidInput`] when the count exceeds
/// [`MAX_HELIX_SEGMENTS`].
#[allow(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]
fn segments_for(pitch: f64, turns: f64, tolerance: f64) -> Result<usize, OperationsError> {
    let constant = RISE_BOUND_SAFETY / (72.0 * 3.0_f64.sqrt());
    let per_turn = (TAU * TAU * constant * pitch.abs() / tolerance).cbrt();
    let estimate = (turns * per_turn).ceil().max((turns * 4.0).ceil()).max(1.0);
    let too_many = || OperationsError::InvalidInput {
        reason: format!(
            "helical sweep needs too many spans: requested {estimate}, maximum is \
             {MAX_HELIX_SEGMENTS}"
        ),
    };
    if !estimate.is_finite() || estimate > MAX_HELIX_SEGMENTS as f64 {
        return Err(too_many());
    }
    let total = TAU * turns;
    let rise = pitch * turns;
    // The estimate is the closed form; step past any rounding at the
    // boundary so the returned count provably meets the bound.
    (estimate as usize..=MAX_HELIX_SEGMENTS)
        .find(|&n| rise_deviation_bound(total / n as f64, rise / n as f64) <= tolerance)
        .ok_or_else(too_many)
}

/// Independent of the span-refinement budget. Four million weighted
/// controls occupy 128 MB before knots, row descriptors and topology.
/// Keep the same limit on native and wasm32. A short partial turn can
/// avoid all clearance refinement and still produce a very wide net.
const MAX_SWEEP_CONTROLS: usize = 4_000_000;

/// Count the actual side columns, one rail per piece, and both cap
/// profiles (conservatively counting analytic rims as NURBS too).
/// Use the trimmed profile sizes, before allocating any screw rows,
/// surface nets or output topology. Include every inner wire.
fn check_construction(
    widths: impl Iterator<Item = usize>,
    segments: usize,
    limit: usize,
) -> Result<(), OperationsError> {
    let too_large = || {
        invalid(format!(
            "helical sweep construction exceeds the {limit}-control limit"
        ))
    };
    let rows = segments
        .checked_mul(2)
        .and_then(|n| n.checked_add(1))
        .ok_or_else(too_large)?;
    let mut remaining = limit;
    for width in widths {
        let cost = width
            .checked_mul(rows)
            .and_then(|n| n.checked_add(rows))
            .and_then(|n| n.checked_add(width))
            .and_then(|n| n.checked_add(width))
            .ok_or_else(too_large)?;
        remaining = remaining.checked_sub(cost).ok_or_else(too_large)?;
    }
    Ok(())
}

/// One control row of the screw direction.
#[derive(Debug, Clone, Copy)]
struct Row {
    cos: f64,
    sin: f64,
    /// Radial scale: 1 on span ends, `1 / cos(α/2)` on span middles.
    scale: f64,
    rise: f64,
    weight: f64,
}

/// The screw direction's control rows, knots and weights.
struct Screw {
    origin: Point3,
    axis: Vec3,
    rows: Vec<Row>,
    knots: Vec<f64>,
}

impl Screw {
    #[allow(clippy::cast_precision_loss)]
    fn new(origin: Point3, axis: Vec3, pitch: f64, turns: f64, segments: usize) -> Self {
        let total = TAU * turns;
        let height = pitch * turns;
        let n = segments as f64;
        let half = 0.5 * total / n;
        let weight = half.cos();
        let mut rows = Vec::with_capacity(2 * segments + 1);
        let row = |fraction: f64, scale: f64, weight: f64| {
            let (sin, cos) = (total * fraction).sin_cos();
            Row {
                cos,
                sin,
                scale,
                rise: height * fraction,
                weight,
            }
        };
        for k in 0..segments {
            let k = k as f64;
            rows.push(row(k / n, 1.0, 1.0));
            rows.push(row((k + 0.5) / n, 1.0 / weight, weight));
        }
        rows.push(row(1.0, 1.0, 1.0));

        let mut knots = Vec::with_capacity(2 * segments + 4);
        knots.extend([0.0; 3]);
        for k in 1..segments {
            let t = k as f64 / n;
            knots.extend([t, t]);
        }
        knots.extend([1.0; 3]);
        Self {
            origin,
            axis,
            rows,
            knots,
        }
    }

    /// The control point of `p`'s trajectory on `row`.
    fn point(&self, p: Point3, row: &Row) -> Point3 {
        let d = p - self.origin;
        let z = d.dot(self.axis);
        let radial = d - self.axis * z;
        let turned = radial * row.cos + self.axis.cross(radial) * row.sin;
        self.origin + self.axis * (z + row.rise) + turned * row.scale
    }

    fn last(&self) -> &Row {
        // `new` always pushes the final row.
        &self.rows[self.rows.len() - 1]
    }

    /// `p` moved by the full motion.
    fn end_point(&self, p: Point3) -> Point3 {
        self.point(p, self.last())
    }

    /// `v` turned by the full motion (a direction: no rise).
    fn end_vector(&self, v: Vec3) -> Vec3 {
        let row = self.last();
        let along = self.axis * v.dot(self.axis);
        let across = v - along;
        along + across * row.cos + self.axis.cross(across) * row.sin
    }

    fn weights(&self) -> Vec<f64> {
        self.rows.iter().map(|row| row.weight).collect()
    }

    /// The rail swept by one point.
    fn rail(&self, p: Point3) -> Result<NurbsCurve, OperationsError> {
        Ok(NurbsCurve::new(
            2,
            self.knots.clone(),
            self.rows.iter().map(|row| self.point(p, row)).collect(),
            self.weights(),
        )?)
    }

    /// The side surface swept by `curve`: `u` is the curve's own parameter,
    /// `v ∈ [0, 1]` runs along the motion.
    fn surface(&self, curve: &NurbsCurve) -> Result<NurbsSurface, OperationsError> {
        let row_weights = self.weights();
        let control_points: Vec<Vec<Point3>> = curve
            .control_points()
            .iter()
            .map(|&p| self.rows.iter().map(|row| self.point(p, row)).collect())
            .collect();
        let weights: Vec<Vec<f64>> = curve
            .weights()
            .iter()
            .map(|&w| row_weights.iter().map(|&rw| w * rw).collect())
            .collect();
        Ok(NurbsSurface::new(
            curve.degree(),
            2,
            curve.knots().to_vec(),
            self.knots.clone(),
            control_points,
            weights,
        )?)
    }

    /// `curve` moved rigidly by the full motion, keeping its parameterization.
    fn end_curve(&self, curve: &EdgeCurve) -> Result<EdgeCurve, OperationsError> {
        Ok(match curve {
            EdgeCurve::Line => EdgeCurve::Line,
            EdgeCurve::Circle(c) => EdgeCurve::Circle(Circle3D::with_axes(
                self.end_point(c.center()),
                self.end_vector(c.normal()),
                c.radius(),
                self.end_vector(c.u_axis()),
                self.end_vector(c.v_axis()),
            )?),
            EdgeCurve::Ellipse(e) => EdgeCurve::Ellipse(Ellipse3D::with_axes(
                self.end_point(e.center()),
                self.end_vector(e.normal()),
                e.semi_major(),
                e.semi_minor(),
                self.end_vector(e.u_axis()),
                self.end_vector(e.v_axis()),
            )?),
            EdgeCurve::Parabola(p) => EdgeCurve::Parabola(Parabola3D::with_axes(
                self.end_point(p.vertex()),
                self.end_vector(p.axis_dir()),
                self.end_vector(p.u_axis()),
                p.focal_length(),
            )?),
            EdgeCurve::Hyperbola(h) => EdgeCurve::Hyperbola(Hyperbola3D::with_axes(
                self.end_point(h.center()),
                self.end_vector(h.normal()),
                self.end_vector(h.u_axis()),
                h.semi_major(),
                h.semi_minor(),
            )?),
            EdgeCurve::NurbsCurve(n) => EdgeCurve::NurbsCurve(NurbsCurve::new(
                n.degree(),
                n.knots().to_vec(),
                n.control_points()
                    .iter()
                    .map(|&p| self.end_point(p))
                    .collect(),
                n.weights().to_vec(),
            )?),
        })
    }
}

/// One profile boundary piece: a source edge.
pub struct Piece {
    /// Start-cap edge geometry in the piece's natural direction.
    pub cap: EdgeCurve,
    pub trim: Option<(f64, f64)>,
    /// Exact NURBS form, natural direction, ends snapped to the vertices.
    pub nurbs: NurbsCurve,
    /// The loop traverses the piece in its natural direction.
    pub forward: bool,
}

/// One profile loop in traversal order.
pub struct Loop {
    pub pieces: Vec<Piece>,
    /// Traversal start point of each piece, and its vertex tolerance.
    pub points: Vec<(Point3, f64)>,
    pub outer: bool,
}

impl Loop {
    /// Indices of piece `i`'s natural start and end points.
    pub fn natural_ends(&self, i: usize) -> (usize, usize) {
        let next = (i + 1) % self.pieces.len();
        if self.pieces[i].forward {
            (i, next)
        } else {
            (next, i)
        }
    }

    /// Boundary samples in traversal order.
    #[allow(clippy::cast_precision_loss)]
    pub fn samples(&self) -> Vec<Point3> {
        let mut out = Vec::with_capacity(self.pieces.len() * CHECK_SAMPLES);
        for piece in &self.pieces {
            let (u0, u1) = piece.nurbs.domain();
            for j in 0..CHECK_SAMPLES {
                let f = j as f64 / CHECK_SAMPLES as f64;
                let f = if piece.forward { f } else { 1.0 - f };
                out.push(piece.nurbs.evaluate((u1 - u0).mul_add(f, u0)));
            }
        }
        out
    }
}

fn invalid(reason: impl Into<String>) -> OperationsError {
    OperationsError::InvalidInput {
        reason: reason.into(),
    }
}

/// Replace `curve`'s end control points by the vertex positions so rails and
/// surface boundaries share them exactly.
fn snap(
    curve: NurbsCurve,
    start: Point3,
    end: Point3,
    tolerance: f64,
    label: &str,
) -> Result<NurbsCurve, OperationsError> {
    let mut points = curve.control_points().to_vec();
    let last = points.len() - 1;
    let miss = (points[0] - start)
        .length()
        .max((points[last] - end).length());
    if miss.is_nan() || miss > tolerance {
        return Err(invalid(format!(
            "{label} profile edge misses its vertices by {miss} (tolerance {tolerance})"
        )));
    }
    points[0] = start;
    points[last] = end;
    Ok(NurbsCurve::new(
        curve.degree(),
        curve.knots().to_vec(),
        points,
        curve.weights().to_vec(),
    )?)
}

/// The sub-span `[lo, hi]` of `curve`, exactly (knot insertion).
fn nurbs_sub_span(curve: &NurbsCurve, lo: f64, hi: f64) -> Result<NurbsCurve, OperationsError> {
    let (d0, d1) = curve.domain();
    let eps = 1e-12 * (d1 - d0).abs().max(1.0);
    let mut piece = curve.clone();
    if lo > d0 + eps {
        piece = curve_split(&piece, lo)?.1;
    }
    if hi < d1 - eps {
        piece = curve_split(&piece, hi)?.0;
    }
    Ok(piece)
}

/// Start-cap geometry, its trim, and the exact NURBS of one piece.
pub type ExactPiece = (EdgeCurve, Option<(f64, f64)>, NurbsCurve);

/// The exact NURBS of `curve` over `[a, b]` (possibly descending), traced
/// from `curve(a)` to `curve(b)`, plus the start-cap geometry and trim.
pub fn exact_piece(
    curve: &EdgeCurve,
    (a, b): (f64, f64),
    start: Point3,
    end: Point3,
) -> Result<ExactPiece, OperationsError> {
    let (lo, hi) = (a.min(b), a.max(b));
    let ascending = |n: NurbsCurve| if a <= b { n } else { n.reversed() };
    Ok(match curve {
        EdgeCurve::Line => (
            EdgeCurve::Line,
            None,
            NurbsCurve::new(
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![start, end],
                vec![1.0, 1.0],
            )?,
        ),
        EdgeCurve::Circle(c) => (
            curve.clone(),
            Some((a, b)),
            ascending(remus_geometry::convert::circle_to_nurbs(c, lo, hi)?),
        ),
        EdgeCurve::Ellipse(e) => (
            curve.clone(),
            Some((a, b)),
            ascending(remus_geometry::convert::ellipse_to_nurbs(e, lo, hi)?),
        ),
        EdgeCurve::Parabola(p) => (
            curve.clone(),
            Some((a, b)),
            ascending(remus_heal::construct::convert_curve::parabola_to_nurbs(
                p, lo, hi,
            )?),
        ),
        EdgeCurve::Hyperbola(h) => (
            curve.clone(),
            Some((a, b)),
            ascending(remus_heal::construct::convert_curve::hyperbola_to_nurbs(
                h, lo, hi,
            )?),
        ),
        EdgeCurve::NurbsCurve(n) => {
            let piece = ascending(nurbs_sub_span(n, lo, hi)?);
            let domain = piece.domain();
            (EdgeCurve::NurbsCurve(piece.clone()), Some(domain), piece)
        }
    })
}

/// `curve` with its knots mapped affinely onto `[0, 2π]` (same points,
/// weights and shape; only the parameter is rescaled).
///
/// A closed profile edge sweeps into a side face closed in `u`, and the
/// kernel reads a closed direction's period as a full turn: the face
/// integrator unwraps a seam-straddling trim by `2π`. On a `[0, 1]` knot
/// domain the trim collapses onto the seam and the face integrates to
/// nothing; on `[0, 2π]` it is the whole domain.
fn full_turn_knots(curve: &NurbsCurve) -> Result<NurbsCurve, OperationsError> {
    let (d0, d1) = curve.domain();
    let scale = TAU / (d1 - d0);
    let knots = curve
        .knots()
        .iter()
        // The end knots land exactly on `2π`, not a rounding away.
        .map(|&k| {
            if k.to_bits() == d1.to_bits() {
                TAU
            } else {
                (k - d0) * scale
            }
        })
        .collect();
    Ok(NurbsCurve::new(
        curve.degree(),
        knots,
        curve.control_points().to_vec(),
        curve.weights().to_vec(),
    )?)
}

/// Read one profile wire into traversal-ordered pieces, one per edge.
fn read_loop(topo: &Topology, wire: WireId, outer: bool) -> Result<Loop, OperationsError> {
    let mut profile = read_profile_loop(topo, wire, outer, "helical sweep")?;
    for piece in &mut profile.pieces {
        prepare_screw_weights(&mut piece.nurbs)?;
        if let EdgeCurve::NurbsCurve(cap) = &mut piece.cap {
            prepare_screw_weights(cap)?;
        }
    }
    Ok(profile)
}

/// Preserve the screw factors when forming the tensor product. Each row
/// weight is at least cos(π/4), so twice the smallest normal leaves room
/// for every product. With subnormal profile weights, even the entire
/// difference between a middle row and an end row can round away.
/// Apply the same projective scaling to the side and both NURBS rims
/// before checking clearance, including on short sweeps and hole wires.
fn prepare_screw_weights(curve: &mut NurbsCurve) -> Result<(), OperationsError> {
    let min = curve
        .weights()
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let max = curve.max_weight();
    // The evaluator needs a nonzero normalized weight. A subnormal
    // ratio is fine here: the screw multiplies the original weights,
    // not the ratios. Span extraction has its own stricter bound.
    if min / max == 0. {
        return Err(invalid(
            "helical sweep cannot exclude overlap or construct consistent boundaries at this weight range",
        ));
    }
    if min < 2. * f64::MIN_POSITIVE {
        // The nonzero ratio above bounds max below 2^56 in this
        // branch. An exact 512-bit exponent shift leaves room on both
        // sides even for the smallest positive subnormal.
        let factor = 2.0_f64.powi(512);
        *curve = NurbsCurve::new(
            curve.degree(),
            curve.knots().to_vec(),
            curve.control_points().to_vec(),
            curve.weights().iter().map(|w| w * factor).collect(),
        )?;
    }
    Ok(())
}

/// Read one planar-profile wire into traversal-ordered pieces, one per edge,
/// naming the operation `label` in its refusals.
pub fn read_profile_loop(
    topo: &Topology,
    wire: WireId,
    outer: bool,
    label: &str,
) -> Result<Loop, OperationsError> {
    let linear = Tolerance::new().linear;
    let mut pieces = Vec::new();
    let mut points = Vec::new();
    for oe in topo.wire(wire)?.edges() {
        let edge = topo.edge(oe.edge())?;
        let start_vertex = topo.vertex(edge.start())?;
        let end_vertex = topo.vertex(edge.end())?;
        let (start, end) = (start_vertex.point(), end_vertex.point());
        let (start_tol, end_tol) = (
            start_vertex.tolerance().max(linear),
            end_vertex.tolerance().max(linear),
        );
        let domain = match edge.strict_domain() {
            Ok(domain) => domain,
            Err(_) => crate::reconstruct_legacy_edge_domain(
                topo,
                oe.edge(),
                &format!("{label} profile edge"),
            )?,
        };
        let snap_tol = 10.0 * start_tol.max(end_tol);
        // One piece per edge, in its natural direction. A closed edge stays
        // whole: its side face is closed across the profile and seamed by
        // the rail its one vertex sweeps, like a cylinder's wall.
        let (cap, trim, nurbs) = exact_piece(edge.curve(), domain, start, end)?;
        let nurbs = snap(nurbs, start, end, snap_tol, label)?;
        let nurbs = if edge.start() == edge.end() {
            full_turn_knots(&nurbs)?
        } else {
            nurbs
        };
        let forward = oe.is_forward();
        points.push(if forward {
            (start, start_tol)
        } else {
            (end, end_tol)
        });
        pieces.push(Piece {
            cap,
            trim,
            nurbs,
            forward,
        });
    }
    if pieces.is_empty() {
        return Err(invalid(format!("{label} profile wire has no edges")));
    }
    Ok(Loop {
        pieces,
        points,
        outer,
    })
}

/// Whether `samples` wind counter-clockwise about `normal`.
pub fn is_ccw(samples: &[Point3], normal: Vec3) -> bool {
    crate::winding::newell_normal(samples).dot(normal) >= 0.0
}

/// Refuse a profile that touches, straddles, encircles or wraps around the
/// axis, that the motion does not cross transversally, or whose coils would
/// overlap.
///
/// - **Touching**: any boundary sample within the margin of the axis.
/// - **Transversality**: the motion's velocity `V = a·pitch/2π + a × r`
///   must cross the profile plane with one sign everywhere. `V · n` is affine
///   on the plane, so its sign over the region is decided on the boundary.
///   For a profile in a plane containing the axis this is exactly the test
///   that the profile stays on one side of the axis.
/// - **Encircling / wrapping**: no loop may wind around the axis, and the
///   profile's angular extent about it must stay below a full turn.
/// - **Coil overlap**: test translated regions in a radial plane and
///   retain the unwound angular check for general planes.
fn check_profile(
    loops: &[Loop],
    screw: &Screw,
    normal: Vec3,
    pitch: f64,
    turns: f64,
    segments: usize,
) -> Result<(), OperationsError> {
    let (origin, axis) = (screw.origin, screw.axis);
    let samples: Vec<Vec<Point3>> = loops.iter().map(Loop::samples).collect();
    let mut max_radius: f64 = 0.0;
    let mut min_radius = f64::INFINITY;
    for &p in samples.iter().flatten() {
        let d = p - origin;
        let r = (d - axis * d.dot(axis)).length();
        max_radius = max_radius.max(r);
        min_radius = min_radius.min(r);
    }
    let scale = max_radius.max(pitch.abs()).max(1.0);
    let margin = (CHECK_RELATIVE_MARGIN * scale).max(Tolerance::new().linear);
    if min_radius <= margin {
        return Err(invalid(format!(
            "helical sweep profile touches or crosses the axis (closest boundary point is \
             {min_radius} from it)"
        )));
    }

    let across = normal.cross(axis);
    let lift = pitch / TAU * axis.dot(normal);
    let speeds = samples
        .iter()
        .flatten()
        .map(|&p| lift + (p - origin).dot(across));
    let (low, high) = speeds.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), s| {
        (lo.min(s), hi.max(s))
    });
    if !(low > margin || high < -margin) {
        return Err(invalid(
            "helical sweep profile straddles the axis or is not crossed transversally by the \
             screw motion (the sweep would fold through itself)",
        ));
    }

    // A plane parallel to, but offset from, the axis still has angular
    // extent. Only a radial half-plane admits the translation test.
    let radial = if low > margin { across } else { -across };
    if let Some(chart) = clearance::radial_chart(&loops[0], screw, normal, radial, margin) {
        // A small residual angle or endpoint snap can bring the caps
        // together just before one turn. Let the chart bound that reach.
        // When a turn spans an integer number of arc spans, the
        // approximated rise repeats at the same phase on every coil.
        // Otherwise allow for both sections' axial deviations.
        #[allow(clippy::cast_precision_loss)]
        let per_turn = segments as f64 / turns;
        let drift = if per_turn.fract() == 0. {
            0.
        } else {
            2. * rise_deviation_bound(TAU / per_turn, pitch / per_turn)
        };
        return clearance::check(&loops[0], chart, pitch, turns, margin, drift).map(|_| ());
    }
    check_coil_clearance(&samples, origin, axis, pitch, turns, margin)
}

/// Conservative fallback for a nonradial profile.
///
/// The quantity `w = z − pitch · θ / 2π` (axial coordinate minus the rise
/// the motion attaches to the angle `θ` about the axis) is invariant under
/// the motion. Two profile points `P`, `Q` land on the same point of space
/// after different turn counts only when `w_P − w_Q` is a non-zero multiple
/// of `pitch` and the angle that requires is within the sweep, which needs
/// the sweep plus the profile's angular extent `Δθ` to reach a full turn. So
/// the coils are refused as overlapping when `Φ + Δθ ≥ 2π` and the profile's
/// `w` extent reaches `|pitch|`. This can refuse interleaving profiles.
fn check_coil_clearance(
    samples: &[Vec<Point3>],
    origin: Point3,
    axis: Vec3,
    pitch: f64,
    turns: f64,
    margin: f64,
) -> Result<(), OperationsError> {
    let seed = if axis.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let e1 = (seed - axis * seed.dot(axis)).normalize()?;
    let e2 = axis.cross(e1);
    let angle = |p: Point3| {
        let d = p - origin;
        d.dot(e2).atan2(d.dot(e1))
    };
    let wrap = |delta: f64| delta - TAU * (delta / TAU).round();

    // Unwrap every loop continuously; the outer loop fixes the branch.
    let mut all: Vec<(f64, f64)> = Vec::new(); // (z, θ)
    let mut range = (f64::INFINITY, f64::NEG_INFINITY);
    for (index, lp) in samples.iter().enumerate() {
        let Some(&first) = lp.first() else {
            continue;
        };
        let mut previous = angle(first);
        // A hole lies inside the outer loop, whose span is under a full
        // turn: its continuous branch is the one inside that span.
        let mut theta = if index == 0 {
            previous
        } else {
            range.0 + (previous - range.0).rem_euclid(TAU)
        };
        let mut total = 0.0;
        for (k, &p) in lp.iter().enumerate() {
            if k > 0 {
                let current = angle(p);
                let step = wrap(current - previous);
                theta += step;
                total += step;
                previous = current;
            }
            all.push(((p - origin).dot(axis), theta));
            if index == 0 {
                range = (range.0.min(theta), range.1.max(theta));
            }
        }
        total += wrap(angle(first) - previous);
        if total.abs() > std::f64::consts::PI {
            return Err(invalid(
                "helical sweep profile encircles the axis; sweep a profile beside the axis",
            ));
        }
    }
    let spread = range.1 - range.0;
    if spread >= TAU {
        return Err(invalid(
            "helical sweep profile wraps a full turn around the axis",
        ));
    }
    let (w_lo, w_hi) = all
        .iter()
        .map(|&(z, theta)| pitch.mul_add(-theta / TAU, z))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), w| {
            (lo.min(w), hi.max(w))
        });
    let extent = w_hi - w_lo;
    if TAU.mul_add(turns, spread) >= TAU && extent >= pitch.abs() - margin {
        return Err(invalid(format!(
            "helical sweep coils would overlap: the profile spans {extent} along the axis, at \
             least the pitch {}",
            pitch.abs()
        )));
    }
    Ok(())
}

/// Sweep `profile` by a screw motion about the axis line through
/// `axis_origin` along `axis_dir`, starting where the profile sits.
///
/// At turn angle `φ ∈ [0, 2π·turns]` (right-handed about `axis_dir`) every
/// profile point `P` moves to `O + a·(z_P + pitch·φ/2π) + Rot(φ)·r_P`, with
/// `z_P` and `r_P` its axial and radial parts about the axis. The coil radius
/// is wherever the profile sits; a positive `pitch` climbs along `axis_dir`
/// and a negative one against it.
///
/// Each profile edge sweeps into one rational NURBS face over every turn:
/// the edge's exact NURBS across, rational quadratic arc spans around. The
/// faces are exactly round about the axis; the one approximation is the
/// axial rise along each arc span, which is not linear in the angle the span
/// reaches. Over a span of angle `α` rising `h` it deviates by at most
/// `1.07·|h|·α²/(72√3)`, displacing points purely along the axis, and the
/// span count keeps that within `1e-6·|pitch|` (never tighter than the
/// kernel's linear tolerance): 70 spans per turn for `|pitch| ≥ 0.1`. This
/// is deliberately looser than the linear tolerance (5 µm at pitch 5): the
/// tighter target would take 257 spans a turn there, multiplying STEP size
/// and intersection cost for no modelling gain. The
/// start cap is the profile's own plane and edges; the end cap is the
/// profile moved rigidly by the full motion.
///
/// For a profile in a plane through the axis, each reachable whole-turn
/// translate must clear the profile, including at the end caps. Contact
/// or an unresolved separation is refused. For other planes, the check
/// conservatively compares the unwound axial extent with the pitch if
/// the sweep plus the profile's angular extent reaches a full turn.
///
/// # Errors
///
/// [`OperationsError::InvalidInput`] for a zero or non-finite axis or origin,
/// a zero or non-finite pitch, non-positive, non-finite or too many turns, a
/// non-planar profile, a profile that touches, straddles, encircles or wraps
/// around the axis or that the motion does not cross transversally, or coils
/// that would overlap. Sweeps requiring more than four million weighted
/// controls across sides, rails and both rims are refused. Construction
/// errors propagate. Every error leaves the topology unchanged.
pub fn helical_sweep_in_place(
    topo: &mut Topology,
    profile: FaceId,
    axis_origin: Point3,
    axis_dir: Vec3,
    pitch: f64,
    turns: f64,
) -> Result<SolidId, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        helical_sweep_in_place_impl(
            topo,
            profile,
            axis_origin,
            axis_dir,
            pitch,
            turns,
            MAX_SWEEP_CONTROLS,
        )
    })
}

/// Sweep a planar region in the positive radial half-plane by a screw motion.
///
/// The profile must be valid and the radial and axis directions perpendicular.
/// Positive `turns` rotates right-handed about `axis_dir` through `axis_origin`.
/// Signed `pitch` is the axial displacement per turn.
///
/// `accuracy` is an absolute distance in model units. The rational side
/// faces and rails approximate the screw motion within this budget at
/// corresponding profile points and angles, including an allowance for
/// arithmetic and profile conversion. See [`helical_sweep_in_place`] for
/// the span construction. Its default tolerance does not apply here.
///
/// # Errors
///
/// Refuses nonfinite or degenerate inputs, unsupported boundaries (only
/// lines and explicitly trimmed circles are qualified), unresolved plane
/// or radius, a profile taller than `|pitch|` even for a partial
/// turn, and coil contact. Conservative control hulls can refuse valid
/// arcs. A single polygon with coordinate-aligned axes can touch the axis
/// at one vertex if pitch clears its full height with room for rounding.
/// Insufficient precision returns a numerical convergence error before
/// refinement. Unattainable accuracy and work above the in-place sweep limits
/// also fail. An error preserves the source and all other live topology.
/// Rolled-back allocations can advance the IDs returned by later calls.
#[allow(clippy::too_many_arguments)]
pub fn radial_screw(
    topo: &mut Topology,
    profile: FaceId,
    axis_origin: Point3,
    axis_dir: Vec3,
    radial_dir: Vec3,
    pitch: f64,
    turns: f64,
    accuracy: f64,
) -> Result<SolidId, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let (loops, screw, normal) = radial::plan(
            topo,
            profile,
            axis_origin,
            axis_dir,
            radial_dir,
            pitch,
            turns,
            accuracy,
        )?;
        build_sweep(topo, &loops, &screw, normal, pitch)
    })
}

fn helical_sweep_in_place_impl(
    topo: &mut Topology,
    profile: FaceId,
    axis_origin: Point3,
    axis_dir: Vec3,
    pitch: f64,
    turns: f64,
    control_limit: usize,
) -> Result<SolidId, OperationsError> {
    if ![axis_origin.x(), axis_origin.y(), axis_origin.z()]
        .iter()
        .all(|c| c.is_finite())
    {
        return Err(invalid("helical sweep axis origin must be finite"));
    }
    let length = axis_dir.length();
    if !length.is_finite() || length <= Tolerance::new().linear {
        return Err(invalid(format!(
            "helical sweep axis direction must be finite and non-zero, got length {length}"
        )));
    }
    let axis = axis_dir.normalize()?;
    if !pitch.is_finite() || pitch == 0.0 {
        return Err(invalid(format!(
            "helical sweep pitch must be finite and non-zero, got {pitch}"
        )));
    }
    if !turns.is_finite() || turns <= 0.0 {
        return Err(invalid(format!(
            "helical sweep turns must be finite and positive, got {turns}"
        )));
    }
    let segments = segments_for(pitch, turns, rise_tolerance(pitch))?;

    let face = topo.face(profile)?;
    let FaceSurface::Plane { normal, .. } = *face.surface() else {
        return Err(invalid(format!(
            "helical sweep in place needs a planar profile, got a {} face",
            face.surface().type_tag()
        )));
    };
    let normal = normal.normalize()?;
    let outer_wire = face.outer_wire();
    let inner_wires = face.inner_wires().to_vec();
    let mut loops = vec![read_loop(topo, outer_wire, true)?];
    for wire in inner_wires {
        loops.push(read_loop(topo, wire, false)?);
    }

    let widths = loops
        .iter()
        .flat_map(|lp| &lp.pieces)
        .map(|p| p.nurbs.control_points().len());
    check_construction(widths, segments, control_limit)?;
    let screw = Screw::new(axis_origin, axis, pitch, turns, segments);
    check_profile(&loops, &screw, normal, pitch, turns, segments)?;

    build_sweep(topo, &loops, &screw, normal, pitch)
}

#[allow(clippy::too_many_lines)]
fn build_sweep(
    topo: &mut Topology,
    loops: &[Loop],
    screw: &Screw,
    normal: Vec3,
    pitch: f64,
) -> Result<SolidId, OperationsError> {
    let (axis_origin, axis) = (screw.origin, screw.axis);
    // Which way the motion leaves the profile plane: σ = sign(V · n), uniform
    // over the profile after either qualification path.
    let sigma = {
        let (p, _) = loops[0].points[0];
        let speed =
            (pitch / TAU).mul_add(axis.dot(normal), (p - axis_origin).dot(normal.cross(axis)));
        if speed > 0.0 { 1.0 } else { -1.0 }
    };

    let start_normal = -normal * sigma;
    let end_normal = screw.end_vector(normal) * sigma;

    let mut side_faces = Vec::new();
    let mut start_wires: Vec<WireId> = Vec::new();
    let mut end_wires: Vec<WireId> = Vec::new();
    let mut start_point = None;
    let mut end_point = None;

    for lp in loops {
        let m = lp.pieces.len();
        let ccw = is_ccw(&lp.samples(), normal);
        let starts: Vec<VertexId> = lp
            .points
            .iter()
            .map(|&(p, tol)| topo.add_vertex(Vertex::new(p, tol)))
            .collect();
        let ends: Vec<VertexId> = lp
            .points
            .iter()
            .map(|&(p, tol)| topo.add_vertex(Vertex::new(screw.end_point(p), tol)))
            .collect();
        start_point.get_or_insert(lp.points[0].0);
        end_point.get_or_insert_with(|| screw.end_point(lp.points[0].0));

        let mut rails: Vec<EdgeId> = Vec::with_capacity(m);
        for (i, &(p, _)) in lp.points.iter().enumerate() {
            let rail = screw.rail(p)?;
            let domain = rail.domain();
            let mut edge = Edge::new(starts[i], ends[i], EdgeCurve::NurbsCurve(rail));
            edge.set_trim(Some(domain));
            rails.push(topo.add_edge(edge));
        }

        let mut start_edges = Vec::with_capacity(m);
        let mut end_edges = Vec::with_capacity(m);
        for (i, piece) in lp.pieces.iter().enumerate() {
            let (ns, ne) = lp.natural_ends(i);
            let mut start_edge = Edge::new(starts[ns], starts[ne], piece.cap.clone());
            start_edge.set_trim(piece.trim);
            let start_edge = topo.add_edge(start_edge);
            let mut end_edge = Edge::new(ends[ns], ends[ne], screw.end_curve(&piece.cap)?);
            end_edge.set_trim(piece.trim);
            let end_edge = topo.add_edge(end_edge);
            start_edges.push(start_edge);
            end_edges.push(end_edge);

            // Orient against the material: in the profile plane the material
            // lies left of the traversal about `normal` for a CCW outer loop
            // (and right of a CCW hole), so `T × n` scaled by that sign
            // points out of it.
            let surface = screw.surface(&piece.nurbs)?;
            let (u0, u1) = piece.nurbs.domain();
            let u_mid = f64::midpoint(u0, u1);
            let tangent = piece.nurbs.tangent(u_mid)?;
            let tangent = if piece.forward { tangent } else { -tangent };
            let side = if ccw == lp.outer { 1.0 } else { -1.0 };
            let outward = tangent.cross(normal) * side;
            let reversed = surface.normal(u_mid, 0.0)?.dot(outward) < 0.0;
            // The wire runs counter-clockwise about the surface's own normal
            // `∂u × ∂v` (bottom row, far rail, top row back, near rail
            // down); a reversed face flips both, so the wire is the same
            // either way.
            let edges = vec![
                OrientedEdge::new(start_edge, true),
                OrientedEdge::new(rails[ne], true),
                OrientedEdge::new(end_edge, false),
                OrientedEdge::new(rails[ns], false),
            ];
            let wire = topo.add_wire(Wire::new(edges, true)?);
            let mut face = Face::new(wire, vec![], FaceSurface::Nurbs(surface));
            if reversed {
                face.set_reversed(true);
            }
            side_faces.push(topo.add_face(face));
        }

        // Cap wires: an outer loop runs counter-clockwise about its cap's
        // outward normal, a hole clockwise.
        // `along_n`: the cap's outward normal points along `normal`.
        let cap_wire = |topo: &mut Topology,
                        edges: &[EdgeId],
                        along_n: bool|
         -> Result<WireId, OperationsError> {
            let oriented: Vec<OrientedEdge> = if (ccw == along_n) == lp.outer {
                edges
                    .iter()
                    .zip(&lp.pieces)
                    .map(|(&e, piece)| OrientedEdge::new(e, piece.forward))
                    .collect()
            } else {
                edges
                    .iter()
                    .zip(&lp.pieces)
                    .rev()
                    .map(|(&e, piece)| OrientedEdge::new(e, !piece.forward))
                    .collect()
            };
            Ok(topo.add_wire(Wire::new(oriented, true)?))
        };
        // The start cap faces −σ n; the end cap faces σ M_Φ(n), and the
        // rigid motion carries the loop's winding about n with it.
        start_wires.push(cap_wire(topo, &start_edges, sigma < 0.0)?);
        end_wires.push(cap_wire(topo, &end_edges, sigma > 0.0)?);
    }

    let (Some(start_point), Some(end_point)) = (start_point, end_point) else {
        return Err(invalid("helical sweep profile has no boundary"));
    };
    let start_cap = topo.add_face(Face::new(
        start_wires[0],
        start_wires[1..].to_vec(),
        FaceSurface::Plane {
            normal: start_normal,
            d: crate::dot_normal_point(start_normal, start_point),
        },
    ));
    let end_cap = topo.add_face(Face::new(
        end_wires[0],
        end_wires[1..].to_vec(),
        FaceSurface::Plane {
            normal: end_normal,
            d: crate::dot_normal_point(end_normal, end_point),
        },
    ));

    let mut faces = Vec::with_capacity(side_faces.len() + 2);
    faces.push(start_cap);
    faces.extend(side_faces);
    faces.push(end_cap);
    let shell = topo.add_shell(Shell::new(faces)?);
    Ok(topo.add_solid(Solid::new(shell, vec![])))
}

#[cfg(test)]
mod tests;
