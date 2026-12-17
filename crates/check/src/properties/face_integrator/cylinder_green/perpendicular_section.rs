//! Green boundary readings of an exact perpendicular cylinder section on
//! one of its two cylinders.
//!
//! Two cylinders whose axes meet at a right angle cut each other along
//! closed curves that `remus_math` gives in closed form
//! ([`PerpendicularCylinderSection`], with analytic first and second
//! derivatives). A face of either cylinder trimmed by such a curve is read
//! here by the same Green reduction as the face's other exact trims (see
//! the parent module): `−∮ F du` along the trim, `F(u, v) = ∫₀ᵛ f(u, s) ds`
//! by three Gauss points in `s`, `du/dt` the section's own velocity
//! projected on `∂P/∂u`. The section is evaluated where it lies; nothing is
//! fitted to it or sampled from it into another carrier.
//!
//! What is numerical is the line integral along the trim, and that is not
//! the fixed rule the parent module uses for conics. For unequal radii
//! `r < R` the section has two closest approaches, at `cos t = 0` in its
//! parameter, where its height off the crossing plane is
//! `h = hypot(gap, r cos t)`, `gap = √(R² − r²)`. As the radii approach
//! each other the height turns through a corner of width `gap / r` in `t`,
//! and on the larger cylinder the angular rate `du/dt = r cos t / h` turns
//! from −1 to 1 across it. Equal Gauss pieces do not resolve that corner:
//! on the larger cylinder's caps of radii a relative `1e-3` to `1e-8`
//! apart, the parent's fixed rule (16 pieces of 16 points) reads the area
//! up to `4e-5` off when the trim starts 0.3 past a quarter turn, and up to
//! `3e-7` off when it starts on one (see `tests`).
//!
//! So each trim is read by convergence-controlled subdivision:
//!
//! * The trim is cut at every quarter turn of the section's parameter it
//!   crosses, which holds the closest approaches `cos t = 0`, so a corner
//!   always sits at a break. Breaks are graded away from every quarter turn
//!   near the trim by doubling from the corner's width, measured from the
//!   section's own derivatives (`|C'| / |C''|`, which is `gap / r` there):
//!   a piece wider than the corner and ending at it reads the corner alike
//!   in both readings below, wrong by about `gap`, so the readings could
//!   agree on a wrong value. The rest is cut into pieces of at most an
//!   eighth of a half turn.
//! * Each piece is read by the 16-point Gauss rule and by the same rule on
//!   its two halves. Their disagreement in every term the accumulator
//!   carries, each term against its own power of the reading's length (the
//!   way `readings_agree` compares fitted readings), is the piece's error.
//! * The piece with the largest error is halved until the errors total at
//!   most [`SECTION_TOLERANCE`]; the reading kept is the sum of every
//!   piece's halved reading.
//!
//! The tolerance is fixed. When the pieces run out ([`MAX_PIECES`]), or a
//! piece can no longer be halved in `f64`, the trim is refused
//! ([`SectionRefusal::Exhausted`]); it is never read again more loosely.
//! A section that does not lie on the cylinder it is read against (beyond
//! the rounding of its evaluation), an invalid trim or reference, and any
//! reading that is not finite are refused too.
//!
//! The reading reports itself as numerically integrated
//! ([`NumericalQuadrature`]): how many pieces it took, its estimated error,
//! and the volume term's disagreement, the counterpart of a fitted edge's
//! span-by-span disagreement (`FittedBoundaryReading::span_disagreement`).
//!
//! No face or topology is read here: the caller states the support, the
//! section, the trim with its direction of travel, and the reference, and
//! absorbs the edge's reading into its face's accumulator with the face's
//! other edges (see `tests` for whole faces composed so).

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::analytic_intersection::PerpendicularCylinderSection;
use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::surface::DerivativeScratch;
use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::CylindricalSurface;
use remus_math::traits::{ParametricCurve, ParametricSurface};
use remus_math::vec::{Point3, Vec3};

use super::{AXIAL_ORDER, Accumulator, EDGE_ORDER};

/// The total, over a trim's pieces, of each piece's largest disagreement
/// between its whole and halved readings, every term against its own power
/// of the reading's length (see [`disagreement`]).
const SECTION_TOLERANCE: f64 = 1e-12;
/// Most pieces one trim may be cut into before it is refused.
const MAX_PIECES: usize = 2048;
/// Most halvings of one seed piece before the trim is refused.
const MAX_DEPTH: u32 = 60;
/// Widest seed piece: an eighth of a half turn of the section's parameter.
const SEED_WIDTH: f64 = PI / 8.0;
/// How many units in the last place of the magnitudes involved a quadrature
/// point's distance from the support's axis may differ from the support's
/// radius. It bounds the rounding of evaluating the section and of measuring
/// that distance (a few units each), with room to spare; a section on
/// another cylinder lies off by a model length.
const ON_SUPPORT_ULPS: f64 = 1024.0;

/// One use of a section by a face boundary: it runs from `start` to `end`
/// in the section's parameter, backwards when `end < start`. A trim is
/// given unwrapped and may cross the section's period (`start` negative),
/// but spans at most one period.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct OrientedTrim {
    pub(super) start: f64,
    pub(super) end: f64,
}

impl OrientedTrim {
    /// `(lo, hi, direction)`: the trim's interval in increasing order and
    /// `±1` for the direction it is run in.
    fn interval(self) -> Result<(f64, f64, f64), SectionRefusal> {
        let Self { start, end } = self;
        if !start.is_finite() || !end.is_finite() {
            return Err(SectionRefusal::InvalidTrim);
        }
        let (lo, hi, direction) = if start < end {
            (start, end, 1.0)
        } else if end < start {
            (end, start, -1.0)
        } else {
            return Err(SectionRefusal::InvalidTrim);
        };
        if hi - lo <= TAU {
            Ok((lo, hi, direction))
        } else {
            Err(SectionRefusal::InvalidTrim)
        }
    }
}

/// Why a trim is not read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SectionRefusal {
    /// The trim is not finite, is empty, or spans more than one period.
    InvalidTrim,
    /// The support's axis does not normalize.
    InvalidSupport,
    /// The curve gives no analytic derivative at a quadrature point.
    NoDerivative,
    /// A quadrature point lies off the support beyond the rounding of its
    /// evaluation: the section is not one of this cylinder's.
    OffSupport,
    /// The reference, the reading's length scale or a reading is not finite.
    NonFinite,
    /// The pieces ran out, or one could no longer be halved, before the
    /// readings agreed to [`SECTION_TOLERANCE`].
    Exhausted,
}

/// How a reading was integrated: numerically, along the exact section.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(super) struct NumericalQuadrature {
    /// Pieces the trim was cut into.
    pub(super) pieces: usize,
    /// The total of the pieces' disagreements, each term against its own
    /// power of [`Self::length`]; at most [`SECTION_TOLERANCE`].
    pub(super) estimated_error: f64,
    /// `Σ |V_whole − V_halved|` over the pieces, in volume units about the
    /// reading's reference.
    pub(super) volume_disagreement: f64,
    /// The length every term was compared against: the support's radius,
    /// plus how far its chart origin and the section lie from the reference.
    pub(super) length: f64,
}

impl NumericalQuadrature {
    /// Add another edge's report, for a face read on several.
    pub(super) fn merge(&mut self, other: &Self) {
        self.pieces += other.pieces;
        self.estimated_error += other.estimated_error;
        self.volume_disagreement += other.volume_disagreement;
        self.length = self.length.max(other.length);
    }
}

/// One trim's Green reading: every term the accumulator carries, about the
/// reference, with the trim's direction applied and no face sign.
pub(super) struct SectionEdgeReading {
    pub(super) reading: Accumulator,
    pub(super) quadrature: NumericalQuadrature,
}

/// Read `trim` of `section` on `support` about `reference`.
///
/// `support` must be one of the two cylinders `section` was computed from
/// (any chart of it: origin, reference direction and axis sense are free).
pub(super) fn read_section_edge(
    support: &CylindricalSurface,
    section: &PerpendicularCylinderSection,
    trim: OrientedTrim,
    reference: Point3,
) -> Result<SectionEdgeReading, SectionRefusal> {
    read_curve(support, section, trim, reference, MAX_PIECES)
}

/// [`read_section_edge`] for any curve with analytic derivatives on
/// `support`, within `max_pieces`.
fn read_curve<C: ParametricCurve + ?Sized>(
    support: &CylindricalSurface,
    curve: &C,
    trim: OrientedTrim,
    reference: Point3,
    max_pieces: usize,
) -> Result<SectionEdgeReading, SectionRefusal> {
    let (lo, hi, direction) = trim.interval()?;
    if !reference.0.iter().all(|x| x.is_finite()) {
        return Err(SectionRefusal::NonFinite);
    }
    let axis = support
        .axis()
        .normalize()
        .map_err(|_| SectionRefusal::InvalidSupport)?;
    let breaks = seed_breaks(curve, lo, hi);
    if breaks.len() - 1 > max_pieces {
        return Err(SectionRefusal::Exhausted);
    }
    let mut far = 0.0_f64;
    for &t in &breaks {
        let reach = (curve.evaluate(t) - reference).length();
        // Not through `f64::max`, which drops a NaN.
        if !reach.is_finite() {
            return Err(SectionRefusal::NonFinite);
        }
        far = far.max(reach);
    }
    let length = support.radius() + (support.origin() - reference).length() + far;
    // The highest power a term is compared at; past it a disagreement
    // would read as zero.
    if !length.powi(5).is_normal() {
        return Err(SectionRefusal::NonFinite);
    }
    let reader = Reader {
        support,
        axis,
        curve,
        reference,
        direction,
        length,
    };
    let mut scratch = DerivativeScratch::new();
    let mut pieces = Vec::with_capacity(breaks.len());
    for w in breaks.windows(2) {
        let whole = reader.piece(w[0], w[1], &mut scratch)?;
        pieces.push(reader.halve(w[0], w[1], 0, whole, &mut scratch)?);
    }
    loop {
        let total: f64 = pieces.iter().map(|p| p.error).sum();
        if total <= SECTION_TOLERANCE {
            break;
        }
        if pieces.len() >= max_pieces {
            return Err(SectionRefusal::Exhausted);
        }
        // The first of equal errors, so the cut is deterministic.
        let mut worst = 0;
        for (i, piece) in pieces.iter().enumerate() {
            if piece.error > pieces[worst].error {
                worst = i;
            }
        }
        let Piece {
            lo,
            mid,
            hi,
            depth,
            left,
            right,
            ..
        } = pieces.remove(worst);
        if depth >= MAX_DEPTH {
            return Err(SectionRefusal::Exhausted);
        }
        let first = reader.halve(lo, mid, depth + 1, left, &mut scratch)?;
        let second = reader.halve(mid, hi, depth + 1, right, &mut scratch)?;
        pieces.insert(worst, second);
        pieces.insert(worst, first);
    }
    // In parameter order (the pieces stay sorted), so a reading does not
    // depend on the order they were refined in.
    let mut reading = Accumulator::default();
    let mut quadrature = NumericalQuadrature {
        pieces: pieces.len(),
        length,
        ..NumericalQuadrature::default()
    };
    for piece in &pieces {
        reading.absorb(&piece.left);
        reading.absorb(&piece.right);
        quadrature.estimated_error += piece.error;
        quadrature.volume_disagreement += piece.volume_disagreement;
    }
    if !finite(&reading) {
        return Err(SectionRefusal::NonFinite);
    }
    Ok(SectionEdgeReading {
        reading,
        quadrature,
    })
}

/// The trim's seed breaks: `lo`, `hi`, every quarter turn between, and
/// about every quarter turn near the trim (within [`SEED_WIDTH`] of it),
/// breaks graded away from it by doubling from its corner's width (see
/// [`corner_width`]); then every part wider than [`SEED_WIDTH`] cut into
/// equal pieces. A break within the parameter's resolution of another (64
/// units in the last place) is left out: that sliver could not be halved,
/// and what it holds is at most its width times the integrand, below the
/// tolerance.
fn seed_breaks<C: ParametricCurve + ?Sized>(curve: &C, lo: f64, hi: f64) -> Vec<f64> {
    let sliver = |t: f64| 64.0 * f64::EPSILON * t.abs().max(1.0);
    let mut breaks = vec![lo, hi];
    let mut k = ((lo - SEED_WIDTH) / FRAC_PI_2).ceil();
    loop {
        let quarter = k * FRAC_PI_2;
        if quarter > hi + SEED_WIDTH {
            break;
        }
        k += 1.0;
        breaks.push(quarter);
        let mut distance = corner_width(curve, quarter).max(2.0 * sliver(quarter));
        // From at least two slivers to SEED_WIDTH: fewer than 64 doublings.
        for _ in 0..64 {
            if distance >= SEED_WIDTH {
                break;
            }
            breaks.push(quarter - distance);
            breaks.push(quarter + distance);
            distance *= 2.0;
        }
    }
    let is_end = |t: f64| t.to_bits() == lo.to_bits() || t.to_bits() == hi.to_bits();
    breaks.retain(|&t| is_end(t) || (t - lo > sliver(t) && hi - t > sliver(t)));
    breaks.compact_sort_by(f64::total_cmp);
    let mut kept: Vec<f64> = Vec::with_capacity(breaks.len());
    for t in breaks {
        match kept.last() {
            Some(&last) if t - last <= sliver(t) && t.to_bits() != hi.to_bits() => {}
            Some(&last) if t - last <= sliver(t) => {
                // `hi` replaces a break just short of it.
                kept.pop();
                kept.push(t);
            }
            _ => kept.push(t),
        }
    }
    let mut seeds = vec![lo];
    for w in kept.windows(2) {
        let (a, b) = (w[0], w[1]);
        // At least one piece; the trim spans at most one period, so at most
        // 16 pieces of SEED_WIDTH.
        let count = ((b - a) / SEED_WIDTH).ceil().max(1.0);
        let step = (b - a) / count;
        for i in 1..=16_u32 {
            let i = f64::from(i);
            if i >= count {
                break;
            }
            seeds.push(step.mul_add(i, a));
        }
        seeds.push(b);
    }
    seeds
}

/// The width in the parameter over which the curve turns at `t`:
/// `|C'| / |C''|`, at most [`SEED_WIDTH`].
///
/// At a closest approach of a section of radii `r < R` this is `gap / r`
/// (`|C'| = r`, `|C''| ≈ r² / gap`), the width of the corner its height
/// turns through, and the distance from `t` of the branch points of
/// `hypot(gap, r cos t)`. A piece no wider than its distance from them is
/// read by the Gauss rule to round-off, so its whole and halved readings
/// tell its error; a wider piece ending at the corner is not, and both of
/// its readings can miss the corner alike (each by about `gap`, differing
/// by about `gap² / width`).
fn corner_width<C: ParametricCurve + ?Sized>(curve: &C, t: f64) -> f64 {
    curve
        .derivative_pair(t)
        .map(|(d1, d2)| d1.length() / d2.length())
        .filter(|w| w.is_finite())
        .map_or(SEED_WIDTH, |w| w.min(SEED_WIDTH))
}

/// A piece of the trim and its two readings.
struct Piece {
    lo: f64,
    mid: f64,
    hi: f64,
    depth: u32,
    /// The rule on `[lo, mid]` and on `[mid, hi]`.
    left: Accumulator,
    right: Accumulator,
    /// The largest disagreement between the rule on the whole piece and the
    /// sum of `left` and `right` (see [`disagreement`]).
    error: f64,
    volume_disagreement: f64,
}

/// What every piece of one trim is read against.
struct Reader<'a, C: ?Sized> {
    support: &'a CylindricalSurface,
    axis: Vec3,
    curve: &'a C,
    reference: Point3,
    direction: f64,
    length: f64,
}

impl<C: ParametricCurve + ?Sized> Reader<'_, C> {
    /// `[lo, hi]` read whole (`whole`, already computed) and in halves.
    fn halve(
        &self,
        lo: f64,
        hi: f64,
        depth: u32,
        whole: Accumulator,
        scratch: &mut DerivativeScratch,
    ) -> Result<Piece, SectionRefusal> {
        let mid = lo + (hi - lo) / 2.0;
        if mid <= lo || mid >= hi {
            return Err(SectionRefusal::Exhausted);
        }
        let left = self.piece(lo, mid, scratch)?;
        let right = self.piece(mid, hi, scratch)?;
        let mut halved = left.clone();
        halved.absorb(&right);
        if !finite(&whole) || !finite(&halved) {
            return Err(SectionRefusal::NonFinite);
        }
        Ok(Piece {
            lo,
            mid,
            hi,
            depth,
            error: disagreement(&whole, &halved, self.length),
            volume_disagreement: (whole.vol - halved.vol).abs(),
            left,
            right,
        })
    }

    /// `−∫ F du` over `[p0, p1]` (run in the trim's direction) by the
    /// [`EDGE_ORDER`]-point Gauss rule, every term the accumulator carries.
    ///
    /// The per-point reduction is the parent module's for an exact trim,
    /// read where it lies: the point's chart coordinates by projection, the
    /// angular rate `dP/dt · ∂P/∂u / |∂P/∂u|²`.
    fn piece(
        &self,
        p0: f64,
        p1: f64,
        scratch: &mut DerivativeScratch,
    ) -> Result<Accumulator, SectionRefusal> {
        let support = self.support;
        let mut acc = Accumulator::default();
        let half = (p1 - p0) / 2.0;
        let mid = p0 + half;
        for gp in gauss_legendre_points(EDGE_ORDER) {
            let t = half.mul_add(gp.x, mid);
            let point = self.curve.evaluate(t);
            let Some((dp_dt, _)) = self.curve.derivative_pair(t) else {
                return Err(SectionRefusal::NoDerivative);
            };
            let offset = point - support.origin();
            let rho = (offset - self.axis * offset.dot(self.axis)).length();
            let rounding = ON_SUPPORT_ULPS
                * f64::EPSILON
                * (magnitude(point) + magnitude(support.origin()) + support.radius());
            if !rho.is_finite() || !dp_dt.length().is_finite() {
                return Err(SectionRefusal::NonFinite);
            }
            if (rho - support.radius()).abs() > rounding {
                return Err(SectionRefusal::OffSupport);
            }
            let (u, v) = support.project_point(point);
            let (_, du_vec, _, _, _) =
                support.span_hinted_point_and_partials_with_scratch(u, v, scratch);
            let du_dt = dp_dt.dot(du_vec) / du_vec.dot(du_vec);
            let line_weight = -(self.direction * gp.w * half) * du_dt * v;
            for sp in gauss_legendre_points(AXIAL_ORDER) {
                let s = 0.5 * (sp.x + 1.0);
                acc.add::<_, false>(
                    support,
                    u,
                    v * s,
                    line_weight * 0.5 * sp.w,
                    self.reference,
                    scratch,
                );
            }
        }
        Ok(acc)
    }
}

/// `|p|`, the distance of `p` from the world origin.
fn magnitude(p: Point3) -> f64 {
    Vec3::new(p.x(), p.y(), p.z()).length()
}

/// Every term `acc` carries with the power of a length it scales with.
fn terms(acc: &Accumulator) -> [(f64, i32); 17] {
    [
        (acc.area, 2),
        (acc.nx, 2),
        (acc.ny, 2),
        (acc.nz, 2),
        (acc.vol, 3),
        (acc.cx, 3),
        (acc.cy, 3),
        (acc.cz, 3),
        (acc.mx, 4),
        (acc.my, 4),
        (acc.mz, 4),
        (acc.qxx, 5),
        (acc.qyy, 5),
        (acc.qzz, 5),
        (acc.qxy, 5),
        (acc.qxz, 5),
        (acc.qyz, 5),
    ]
}

fn finite(acc: &Accumulator) -> bool {
    terms(acc).iter().all(|(x, _)| x.is_finite())
}

/// The largest `|a − b| / length^p` over the terms, `p` each term's power.
fn disagreement(whole: &Accumulator, halved: &Accumulator, length: f64) -> f64 {
    terms(whole)
        .iter()
        .zip(terms(halved))
        .map(|(&(a, power), (b, _))| (a - b).abs() / length.powi(power))
        .fold(0.0, f64::max)
}

#[cfg(test)]
mod tests;
