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
//! the rounding of its evaluation), an invalid trim or reference, a trim
//! whose parameter `f64` cannot resolve ([`SectionRefusal::Unresolved`]:
//! seeding is bounded and never loses an end), and any reading that is not
//! finite are refused too.
//!
//! The reading reports itself as numerically integrated
//! ([`NumericalQuadrature`]): how many pieces it took, its estimated error,
//! and the volume term's disagreement, the counterpart of a fitted edge's
//! span-by-span disagreement (`FittedBoundaryReading::span_disagreement`).
//!
//! The face's cylinder is proven to be one of the two the section is
//! defined by before anything is read ([`supports`]): from the carrier's
//! defining data (crossing, unit axes, radii), not from where the section's
//! points fall. Every quadrature point is then still checked to lie on it.
//!
//! No topology is read here: the caller (the parent module's `integrate`)
//! states the support, the stored carrier, one oriented use of its trim
//! with the vertices it runs between, and the reference, and absorbs the
//! edge's reading into its face's accumulator with the face's other edges.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::analytic_intersection::PerpendicularCylinderSectionCurve;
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
/// How many units in the last place of `TAU` a closed trim's span may
/// differ from `TAU`: the roundoff allowance `remus_topology` grants a
/// closed periodic edge's stored domain.
const CLOSED_SPAN_ULPS: f64 = 4.0;
/// Most quarter turns of the section's parameter a trim's seeding visits:
/// one period plus [`SEED_WIDTH`] either side holds at most six.
const MAX_QUARTERS: usize = 8;
/// Largest quarter-turn index seeding counts: below `2^52`, so stepping
/// the index by one always changes it.
const MAX_QUARTER_INDEX: f64 = 4_503_599_627_370_496.0;
/// How many units in the last place a face's cylinder may stand off the
/// section's defining cylinder (its axis direction, the crossing's distance
/// from its axis, its radius) and still be that cylinder: the rounding of
/// building both from one pair, or of moving both by one similarity, with
/// room to spare. Two distinct cylinders that both hold the section do not
/// exist (the only other quadric of the pencil is a hyperbolic cylinder),
/// so this only absorbs rounding.
const SUPPORT_ULPS: f64 = 1024.0;
/// How many units in the last place of the magnitudes involved a quadrature
/// point's distance from the support's axis may differ from the support's
/// radius. It bounds the rounding of evaluating the section and of measuring
/// that distance (a few units each), with room to spare; a section on
/// another cylinder lies off by a model length.
const ON_SUPPORT_ULPS: f64 = 1024.0;

/// One use of a section by a face boundary: it runs from `start` to `end`
/// in the section's parameter, backwards when `end < start`. A trim is
/// given unwrapped and may cross the section's period (`start` negative).
/// An open trim spans at most one period; a closed one (an edge from a
/// vertex back to itself) spans one, to the rounding topology allows it
/// (see [`OrientedTrim::interval`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct OrientedTrim {
    pub(super) start: f64,
    pub(super) end: f64,
}

impl OrientedTrim {
    /// `(lo, hi, direction)`: the trim's interval in increasing order and
    /// `±1` for the direction it is run in.
    ///
    /// The span is held to the rule the stored edge's domain is held to
    /// (`remus_topology`'s `Edge::strict_domain`): an open trim spans at
    /// most one period, exactly; a `closed` one spans one period within
    /// four units in the last place of `TAU`, because a full turn anchored
    /// away from zero (`[1.8, 1.8 + TAU]`) subtracts to an ulp over `TAU`.
    /// That allowance is never lent to an open trim. A closed trim's
    /// closure is checked where its ends are: both must land on the one
    /// vertex the edge runs from and back to ([`SectionRefusal::LooseEnd`]).
    fn interval(self, closed: bool) -> Result<(f64, f64, f64), SectionRefusal> {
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
        let span = hi - lo;
        let valid = if closed {
            (span - TAU).abs() <= CLOSED_SPAN_ULPS * f64::EPSILON * TAU
        } else {
            span <= TAU
        };
        if valid {
            Ok((lo, hi, direction))
        } else {
            Err(SectionRefusal::InvalidTrim)
        }
    }
}

/// Why a trim is not read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SectionRefusal {
    /// The trim is not finite, is empty, spans more than one period, or is
    /// closed and spans other than one period.
    InvalidTrim,
    /// The trim cannot be resolved in `f64`: its parameter is so large that
    /// its quarter turns cannot be counted one by one, or so narrow that
    /// its ends fall within the parameter's resolution of each other and
    /// its seed breaks would lose one.
    Unresolved,
    /// The support's axis does not normalize.
    InvalidSupport,
    /// The face's cylinder is not one of the two the section is defined by.
    Unsupported,
    /// An end of the trim is not the vertex the edge use runs from or to.
    LooseEnd,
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
    /// `Σ |V_whole − V_halved|` over the pieces, in volume units about the
    /// reading's reference: what the parent module's face certificate
    /// (`FittedEdges::add_numerical`) carries into the volume's error
    /// control.
    pub(super) volume_disagreement: f64,
    /// Pieces the trim was cut into.
    #[cfg(test)]
    pub(super) pieces: usize,
    /// The total of the pieces' disagreements, each term against its own
    /// power of the reading's length; at most [`SECTION_TOLERANCE`].
    #[cfg(test)]
    pub(super) estimated_error: f64,
}

#[cfg(test)]
impl NumericalQuadrature {
    /// Add another edge's report, for a face read on several.
    pub(super) fn merge(&mut self, other: &Self) {
        self.pieces += other.pieces;
        self.estimated_error += other.estimated_error;
        self.volume_disagreement += other.volume_disagreement;
    }
}

/// One use of a stored section edge by a face boundary: the carrier, the
/// trim in the direction the use runs, and the vertices it runs from and
/// to with their tolerances. `closed` when the edge runs from a vertex
/// back to itself (`Edge::is_closed`).
pub(super) struct SectionUse<'a> {
    pub(super) carrier: &'a PerpendicularCylinderSectionCurve,
    pub(super) trim: OrientedTrim,
    pub(super) closed: bool,
    pub(super) from: (Point3, f64),
    pub(super) to: (Point3, f64),
}

/// One trim's Green reading: every term the accumulator carries, about the
/// reference, with the trim's direction applied and no face sign.
pub(super) struct SectionEdgeReading {
    pub(super) reading: Accumulator,
    pub(super) quadrature: NumericalQuadrature,
}

/// Read one use of a section edge on the face's `support` about
/// `reference`.
///
/// `support` must be one of the two cylinders the carrier is defined by
/// (any chart of it: origin, reference direction and axis sense are free),
/// which [`supports`] proves from both sets of defining numbers. The trim's
/// ends must be the use's vertices, within their tolerances, so the face's
/// boundary closes where Green's theorem needs it to. The carrier's exact
/// section ([`PerpendicularCylinderSectionCurve::section`]) is what is read.
pub(super) fn read_section_edge(
    support: &CylindricalSurface,
    edge: &SectionUse<'_>,
    reference: Point3,
) -> Result<SectionEdgeReading, SectionRefusal> {
    edge.trim.interval(edge.closed)?;
    if !supports(edge.carrier, support)? {
        return Err(SectionRefusal::Unsupported);
    }
    let section = edge.carrier.section();
    let radius = edge.carrier.data().large_radius;
    for (t, (vertex, tolerance)) in [(edge.trim.start, edge.from), (edge.trim.end, edge.to)] {
        let gap = (section.evaluate(t) - vertex).length();
        // Evaluating at `t` rounds with the point's magnitude and, through
        // the angle, with `t` itself.
        let rounding =
            ON_SUPPORT_ULPS * f64::EPSILON * radius.mul_add(1.0 + t.abs(), magnitude(vertex));
        if !gap.is_finite() {
            return Err(SectionRefusal::NonFinite);
        }
        if gap > tolerance.max(0.0) + rounding {
            return Err(SectionRefusal::LooseEnd);
        }
    }
    read_trim(
        support,
        section,
        edge.trim,
        edge.closed,
        reference,
        piece_budget(),
    )
}

#[cfg(test)]
std::thread_local! {
    /// The piece budget [`read_section_edge`] reads under, lowered only by
    /// tests of a face whose section does not converge.
    static PIECE_BUDGET: std::cell::Cell<usize> = const { std::cell::Cell::new(MAX_PIECES) };
}

/// The piece budget of one trim: [`MAX_PIECES`] (lowered only by tests).
fn piece_budget() -> usize {
    #[cfg(test)]
    {
        PIECE_BUDGET.with(std::cell::Cell::get)
    }
    #[cfg(not(test))]
    {
        MAX_PIECES
    }
}

/// Run `f` with [`read_section_edge`]'s piece budget lowered to `budget`.
#[cfg(test)]
pub(super) fn with_piece_budget<T>(budget: usize, f: impl FnOnce() -> T) -> T {
    let previous = PIECE_BUDGET.with(|cell| cell.replace(budget));
    let out = f();
    PIECE_BUDGET.with(|cell| cell.set(previous));
    out
}

/// Whether `support` is one of the two cylinders `carrier` is defined by,
/// decided from their defining numbers alone: its axis along the small or
/// the large axis (either sense), the crossing on its axis line, and its
/// radius that axis's radius, each to [`SUPPORT_ULPS`] of its rounding.
/// The small and large axes are exactly perpendicular, so radii a unit in
/// the last place apart still name one cylinder.
///
/// # Errors
///
/// [`SectionRefusal::InvalidSupport`] when the support's axis does not
/// normalize, [`SectionRefusal::NonFinite`] when a measure is not finite.
pub(super) fn supports(
    carrier: &PerpendicularCylinderSectionCurve,
    support: &CylindricalSurface,
) -> Result<bool, SectionRefusal> {
    let data = carrier.data();
    let axis = support
        .axis()
        .normalize()
        .map_err(|_| SectionRefusal::InvalidSupport)?;
    let rounding = SUPPORT_ULPS * f64::EPSILON;
    let (off_axis, reach) = axis_distance(data.center, support.origin(), axis);
    let reach = reach + data.large_radius;
    if !off_axis.is_finite() || !reach.is_finite() || !support.radius().is_finite() {
        return Err(SectionRefusal::NonFinite);
    }
    if off_axis > rounding * reach {
        return Ok(false);
    }
    Ok([
        (data.small_axis, data.small_radius),
        (data.large_axis, data.large_radius),
    ]
    .into_iter()
    .any(|(own, radius)| {
        axis.cross(own).length() <= rounding
            && (support.radius() - radius).abs() <= rounding * radius
    }))
}

/// [`read_trim`] of an open trim.
#[cfg(test)]
fn read_curve<C: ParametricCurve + ?Sized>(
    support: &CylindricalSurface,
    curve: &C,
    trim: OrientedTrim,
    reference: Point3,
    max_pieces: usize,
) -> Result<SectionEdgeReading, SectionRefusal> {
    read_trim(support, curve, trim, false, reference, max_pieces)
}

/// [`read_section_edge`] for any curve with analytic derivatives on
/// `support`, within `max_pieces`; `closed` as [`OrientedTrim::interval`]
/// takes it.
fn read_trim<C: ParametricCurve + ?Sized>(
    support: &CylindricalSurface,
    curve: &C,
    trim: OrientedTrim,
    closed: bool,
    reference: Point3,
    max_pieces: usize,
) -> Result<SectionEdgeReading, SectionRefusal> {
    let (lo, hi, direction) = trim.interval(closed)?;
    if !reference.0.iter().all(|x| x.is_finite()) {
        return Err(SectionRefusal::NonFinite);
    }
    let axis = support
        .axis()
        .normalize()
        .map_err(|_| SectionRefusal::InvalidSupport)?;
    let breaks = seed_breaks(curve, lo, hi)?;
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
    let mut quadrature = NumericalQuadrature::default();
    #[cfg(test)]
    {
        quadrature.pieces = pieces.len();
    }
    for piece in &pieces {
        reading.absorb(&piece.left);
        reading.absorb(&piece.right);
        #[cfg(test)]
        {
            quadrature.estimated_error += piece.error;
        }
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
///
/// The seeding is bounded: at most [`MAX_QUARTERS`] quarter turns, each
/// counted by an index below [`MAX_QUARTER_INDEX`], so a step of one
/// always moves it.
///
/// # Errors
///
/// [`SectionRefusal::Unresolved`] when the trim's quarter turns cannot be
/// counted (an index past [`MAX_QUARTER_INDEX`], or more quarter turns than
/// a period holds), when a trim end does not survive as a break (the ends
/// within the parameter's resolution of each other), or when the breaks do
/// not strictly increase.
fn seed_breaks<C: ParametricCurve + ?Sized>(
    curve: &C,
    lo: f64,
    hi: f64,
) -> Result<Vec<f64>, SectionRefusal> {
    let sliver = |t: f64| 64.0 * f64::EPSILON * t.abs().max(1.0);
    let mut breaks = vec![lo, hi];
    let mut k = ((lo - SEED_WIDTH) / FRAC_PI_2).ceil();
    if !k.is_finite() || k.abs() > MAX_QUARTER_INDEX {
        return Err(SectionRefusal::Unresolved);
    }
    let mut counted = false;
    for _ in 0..=MAX_QUARTERS {
        let quarter = k * FRAC_PI_2;
        if quarter > hi + SEED_WIDTH {
            counted = true;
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
    if !counted {
        return Err(SectionRefusal::Unresolved);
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
    // Both ends must survive: a trim narrower than the parameter's
    // resolution keeps only `hi`, and reading it as no pieces would read it
    // as nothing.
    if kept.len() < 2
        || kept.first().map(|t| t.to_bits()) != Some(lo.to_bits())
        || kept.last().map(|t| t.to_bits()) != Some(hi.to_bits())
    {
        return Err(SectionRefusal::Unresolved);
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
    if seeds.windows(2).any(|w| w[0] >= w[1]) {
        return Err(SectionRefusal::Unresolved);
    }
    Ok(seeds)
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
            let (rho, reach) = axis_distance(point, support.origin(), self.axis);
            let rounding = ON_SUPPORT_ULPS * f64::EPSILON * (reach + support.radius());
            if !rho.is_finite() || !rounding.is_finite() || !dp_dt.length().is_finite() {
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

/// The distance of `point` from the line through `origin` along the unit
/// `axis`, and the magnitude its rounding scales with: the distance is
/// within a few units in the last place of that magnitude, the stored
/// numbers' own rounding included.
///
/// Every coordinate is rounded relative to its own size: of `point` and
/// `origin` as stored, of their difference, of the part along the axis
/// taken off it (and of the axis's components, over that length). Only the
/// part of a coordinate's error that lies off the axis moves the distance
/// (an error along it is projected out, here twice, so what is left of it
/// counts only to second order), so each coordinate's magnitude is weighted
/// by its direction's distance from the axis, `hypot` of the axis's other
/// two components. A chart whose origin lies far along its axis therefore
/// widens the magnitude only through the coordinates that change off the
/// axis: not at all along a coordinate axis, where those coordinates are
/// exact, and by the origin's own rounding across it otherwise.
fn axis_distance(point: Point3, origin: Point3, axis: Vec3) -> (f64, f64) {
    let offset = point - origin;
    let along = offset.dot(axis);
    let first = offset - axis * along;
    let perp = first - axis * first.dot(axis);
    let mut reach = 2.0 * first.length();
    for i in 0..3 {
        let off = axis.0[(i + 1) % 3].hypot(axis.0[(i + 2) % 3]);
        let size = point.0[i].abs()
            + origin.0[i].abs()
            + offset.0[i].abs()
            + 2.0 * (axis.0[i] * along).abs()
            + first.0[i].abs();
        reach = size.mul_add(off, reach);
    }
    (perp.length(), reach)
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
mod face_tests;
#[cfg(test)]
mod tests;
