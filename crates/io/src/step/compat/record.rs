//! The versioned Remus record that lets a Remus reader replace a certified
//! compatibility spline with the exact perpendicular cylinder section.
//!
//! The payload follows the generating-record precedent
//! ([`crate::step::generator_record`]): the version word `v2`, then every
//! number of the record's flat form as its IEEE-754 bit pattern in sixteen
//! lowercase hexadecimal digits, separated by single spaces. Its fields, in
//! order (37 numbers):
//!
//! | # | field |
//! |---|-------|
//! | 0 | length unit of the file, in millimetres |
//! | 1 | side `σ`, `+1` or `−1` |
//! | 2, 3 | smaller radius `r`, larger radius `R` |
//! | 4–6 | axis crossing `c` |
//! | 7–9, 10–12 | oriented smaller axis `S`, oriented larger axis `L` |
//! | 13–19 | run support: radius, origin, axis |
//! | 20–26 | branch support: radius, origin, axis |
//! | 27, 28, 29 | run and branch bound traversal and edge senses, `±1` |
//! | 30, 31 | trim on the section angle |
//! | 32, 33 | tolerance, certified bound |
//! | 34 | span count |
//! | 35, 36 | run and branch `ADVANCED_FACE.same_sense`, `±1` |
//!
//! Every length is in the file's length unit, before any conversion a
//! reader applies to millimetres; recovery works on the file's own values.
//!
//! Nothing in a record is trusted, and nothing in it widens what recovery
//! accepts: the record's tolerance and bound never serve as an acceptance
//! threshold. [`recover`] rederives the carrier from the *imported* support
//! surfaces (standard STEP geometry read on its own), requires every
//! recorded quantity to equal what it rederives, rebuilds the canonical
//! spline from those supports and the record's trim, tolerance and span
//! count, and requires the imported spline, its ends and the edge's
//! vertices to agree with it within a budget computed from the rebuild's
//! own rounding enclosures (a few ulps). Any disagreement refuses the
//! recovery and leaves the certified spline as the edge's geometry.

use std::fmt::Write as _;

use remus_math::analytic_intersection::PerpendicularCylinderSection;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};

use super::carrier::{Carrier, rederive};
use super::certify::{
    CertifiedSpline, MAX_SPANS, approximate, breaks_of, build, check_trim, distance_upper,
};
use super::interval::add_upper;
use super::{CompatibilityRequest, LengthUnit, Refusal, Side};

/// The name of the property that carries a record.
pub const PROPERTY_NAME: &str = "remus perpendicular cylinder section";
/// The payload's version word.
const VERSION: &str = "v2";
/// Hexadecimal digits of one number.
const WORD: usize = 16;
/// Numbers in a `v2` record.
const FIELDS: usize = 37;
/// The exact length of a canonical `v2` payload.
const PAYLOAD_LENGTH: usize = VERSION.len() + FIELDS * (WORD + 1);

/// A support cylinder as recorded.
#[derive(Debug, Clone, Copy)]
pub struct Support {
    pub radius: f64,
    pub origin: Point3,
    pub axis: Vec3,
}

impl Support {
    pub fn of(surface: &CylindricalSurface) -> Self {
        Self {
            radius: surface.radius(),
            origin: surface.origin(),
            axis: surface.axis(),
        }
    }

    fn values(&self) -> [f64; 7] {
        [
            self.radius,
            self.origin.x(),
            self.origin.y(),
            self.origin.z(),
            self.axis.x(),
            self.axis.y(),
            self.axis.z(),
        ]
    }
}

/// A decoded record. Its numbers are claims, not facts.
#[derive(Debug, Clone)]
pub struct SectionRecord {
    pub length_scale_to_mm: f64,
    pub side: Side,
    pub radius: f64,
    pub big: f64,
    pub center: Point3,
    pub small: Vec3,
    pub large: Vec3,
    pub run: Support,
    pub branch: Support,
    pub run_sense: bool,
    pub branch_sense: bool,
    pub face_senses: [bool; 2],
    pub edge_sense: bool,
    pub trim: (f64, f64),
    pub tolerance: f64,
    pub bound: f64,
    pub spans: usize,
}

const fn sense(value: bool) -> f64 {
    if value { 1.0 } else { -1.0 }
}

fn read_sense(value: f64) -> Option<bool> {
    match value.to_bits() {
        bits if bits == 1.0_f64.to_bits() => Some(true),
        bits if bits == (-1.0_f64).to_bits() => Some(false),
        _ => None,
    }
}

/// The v2 record requires positive normal radii, tolerance, bound and unit.
fn positive_normal(value: f64) -> bool {
    value.is_normal() && value > 0.0
}

/// Round up only the stored bound to v2's minimum. The tolerance is
/// already at least this large. Keep the tighter calculated error for
/// disclosure, recovery and all comparisons to the requested tolerance.
fn record_bound(spline: &CertifiedSpline) -> f64 {
    spline.certificate.total.max(f64::MIN_POSITIVE)
}

impl SectionRecord {
    /// The record of a certified spline built on `carrier`.
    pub fn issue(
        carrier: &Carrier,
        spline: &CertifiedSpline,
        supports: (&CylindricalSurface, &CylindricalSurface),
        senses: (bool, bool, bool),
        face_senses: [bool; 2],
    ) -> Self {
        let breaks = &spline.breaks;
        Self {
            length_scale_to_mm: spline.unit.scale_to_mm(),
            side: carrier.side,
            radius: carrier.radius,
            big: carrier.big,
            center: carrier.center,
            small: carrier.small,
            large: carrier.large,
            run: Support::of(supports.0),
            branch: Support::of(supports.1),
            run_sense: senses.0,
            branch_sense: senses.1,
            edge_sense: senses.2,
            face_senses,
            trim: (breaks[0], breaks[breaks.len() - 1]),
            tolerance: spline.certificate.tolerance,
            bound: record_bound(spline),
            spans: spline.certificate.spans,
        }
    }

    /// The record's flat number form.
    pub fn to_values(&self) -> Vec<f64> {
        let mut values = Vec::with_capacity(FIELDS);
        values.push(self.length_scale_to_mm);
        values.push(self.side.sign());
        values.extend([self.radius, self.big]);
        values.extend(self.center.0);
        values.extend(self.small.0);
        values.extend(self.large.0);
        values.extend(self.run.values());
        values.extend(self.branch.values());
        values.extend([
            sense(self.run_sense),
            sense(self.branch_sense),
            sense(self.edge_sense),
        ]);
        values.extend([self.trim.0, self.trim.1, self.tolerance, self.bound]);
        values.push(self.spans as f64);
        values.extend(self.face_senses.map(sense));
        values
    }

    /// A record from its flat form, or `None` unless it is well formed:
    /// exactly [`FIELDS`] finite numbers, signs exactly `±1`, positive
    /// normal radii with `r < R`, unit, tolerance and bound, a valid trim,
    /// a bound no larger than the tolerance, and a whole span count from
    /// one to [`MAX_SPANS`] (checked before it is converted).
    pub fn from_values(values: &[f64]) -> Option<Self> {
        if values.len() != FIELDS || !values.iter().all(|value| value.is_finite()) {
            return None;
        }
        let spans = values[34];
        if !(spans.fract() == 0.0 && spans >= 1.0 && spans <= MAX_SPANS as f64) {
            return None;
        }
        let point = |at: usize| Point3::new(values[at], values[at + 1], values[at + 2]);
        let vector = |at: usize| Vec3::new(values[at], values[at + 1], values[at + 2]);
        let support = |at: usize| Support {
            radius: values[at],
            origin: point(at + 1),
            axis: vector(at + 4),
        };
        let side = if read_sense(values[1])? {
            Side::Positive
        } else {
            Side::Negative
        };
        let record = Self {
            length_scale_to_mm: values[0],
            side,
            radius: values[2],
            big: values[3],
            center: point(4),
            small: vector(7),
            large: vector(10),
            run: support(13),
            branch: support(20),
            run_sense: read_sense(values[27])?,
            branch_sense: read_sense(values[28])?,
            edge_sense: read_sense(values[29])?,
            trim: (values[30], values[31]),
            tolerance: values[32],
            bound: values[33],
            spans: spans as usize,
            face_senses: [read_sense(values[35])?, read_sense(values[36])?],
        };
        let sound = [
            record.length_scale_to_mm,
            record.radius,
            record.big,
            record.run.radius,
            record.branch.radius,
            record.tolerance,
            record.bound,
        ]
        .into_iter()
        .all(positive_normal)
            && record.radius < record.big
            && record.bound <= record.tolerance
            && check_trim(record.trim).is_ok();
        sound.then_some(record)
    }

    /// Bit-for-bit equality of the flat forms.
    #[cfg(test)]
    pub fn same_bits(&self, other: &Self) -> bool {
        self.to_values()
            .iter()
            .zip(other.to_values())
            .all(|(a, b)| a.to_bits() == b.to_bits())
    }
}

/// The record's payload: the version word, then every number of its flat
/// form as its bit pattern.
pub fn encode(record: &SectionRecord) -> String {
    let values = record.to_values();
    let mut text = String::with_capacity(PAYLOAD_LENGTH);
    text.push_str(VERSION);
    for value in values {
        let _ = write!(text, " {:016x}", value.to_bits());
    }
    text
}

/// The record a payload [`encode`] wrote, or `None` for any other text.
/// The length is checked before anything is split or allocated.
pub fn decode(text: &str) -> Option<SectionRecord> {
    if text.len() != PAYLOAD_LENGTH {
        return None;
    }
    let mut words = text.split(' ');
    if words.next()? != VERSION {
        return None;
    }
    let mut values = [0.0_f64; FIELDS];
    let mut count = 0;
    for word in words {
        let lower_hex = word.len() == WORD
            && word
                .bytes()
                .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte));
        if !lower_hex || count == FIELDS {
            return None;
        }
        values[count] = f64::from_bits(u64::from_str_radix(word, 16).ok()?);
        count += 1;
    }
    if count != FIELDS {
        return None;
    }
    SectionRecord::from_values(&values)
}

/// An edge as imported from STEP, in the file's own length unit: the two
/// face supports read from their own `CYLINDRICAL_SURFACE` entities, the
/// face and edge senses, the edge's B-spline, the edge's start and end
/// vertex points in the edge's orientation, and the file's length unit.
#[derive(Debug, Clone, Copy)]
pub struct ImportedEdge<'a> {
    pub run: &'a CylindricalSurface,
    pub branch: &'a CylindricalSurface,
    pub run_sense: bool,
    pub branch_sense: bool,
    pub face_senses: [bool; 2],
    pub edge_sense: bool,
    pub curve: &'a NurbsCurve,
    pub start: Point3,
    pub end: Point3,
    pub length_scale_to_mm: f64,
}

/// The exact section a record was verified to describe.
#[derive(Debug, Clone)]
pub struct Recovered {
    /// The qualified section, rederived from the imported supports.
    pub section: PerpendicularCylinderSection,
    pub side: Side,
    /// The trim on the section angle.
    pub trim: (f64, f64),
    /// Whether the edge runs with the section's parameter.
    pub edge_sense: bool,
    /// The rebuilt bound on the imported spline's distance from the exact
    /// section over the trim, in the file's length unit.
    pub deviation: f64,
}

/// Verify a record against an imported edge and recover its exact section.
///
/// # Errors
///
/// [`Refusal::MalformedRecord`] for text that is not a canonical,
/// well-formed `v2` payload; [`Refusal::UnitMismatch`],
/// [`Refusal::SupportMismatch`] and [`Refusal::RecordMismatch`] when the
/// record disagrees with the file or with what the imported supports
/// rederive; [`Refusal::SplineMismatch`] when the imported spline is not the
/// canonical one; [`Refusal::AmbiguousSide`] when it would equally match
/// the other side; [`Refusal::EndpointMismatch`] when the edge's vertices
/// are not its ends in the edge's orientation; [`Refusal::BoundMismatch`]
/// when the recorded bound is not the rebuilt one; and any refusal of the
/// carrier rederivation or of the canonical rebuild itself.
pub fn recover(text: &str, edge: &ImportedEdge<'_>) -> Result<Recovered, Refusal> {
    let record = decode(text).ok_or(Refusal::MalformedRecord)?;
    let unit =
        LengthUnit::from_scale_to_mm(edge.length_scale_to_mm).map_err(|_| Refusal::UnitMismatch)?;
    if record.length_scale_to_mm.to_bits() != unit.scale_to_mm().to_bits() {
        return Err(Refusal::UnitMismatch);
    }
    let senses_agree = record.run_sense == edge.run_sense
        && record.branch_sense == edge.branch_sense
        && record.edge_sense == edge.edge_sense
        && record.face_senses == edge.face_senses;
    if !senses_agree
        || !same_support(&record.run, edge.run)
        || !same_support(&record.branch, edge.branch)
    {
        return Err(Refusal::SupportMismatch);
    }

    let (carrier, section) = rederive(edge.run, edge.branch, record.side)?;
    let same = |a: &[f64], b: &[f64]| a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits());
    if !(same(&[record.radius, record.big], &[carrier.radius, carrier.big])
        && same(&record.center.0, &carrier.center.0)
        && same(&record.small.0, &carrier.small.0)
        && same(&record.large.0, &carrier.large.0))
    {
        return Err(Refusal::RecordMismatch);
    }

    // The structure, span count and trim, before anything is rebuilt.
    let knots = edge.curve.knots().len();
    if knots != 2 * record.spans + 6 {
        return Err(Refusal::SplineMismatch);
    }
    let breaks = breaks_of(edge.curve).ok_or(Refusal::SplineMismatch)?;
    let ends = (breaks[0], breaks[breaks.len() - 1]);
    if ends.0.to_bits() != record.trim.0.to_bits() || ends.1.to_bits() != record.trim.1.to_bits() {
        return Err(Refusal::SplineMismatch);
    }

    // The canonical spline: what the writer's construction gives for the
    // imported supports, the recorded trim and tolerance and exactly the
    // recorded span count. Its knots must be the imported ones, so neither
    // the tolerance nor the span count can be inflated or deflated.
    let request = CompatibilityRequest {
        tolerance: record.tolerance,
        max_spans: record.spans,
        unit,
    };
    let canonical =
        approximate(&carrier, record.trim, &request).map_err(|_| Refusal::SplineMismatch)?;
    let same_knots = canonical.breaks.len() == breaks.len() && same(&canonical.breaks, &breaks);
    if !same_knots {
        return Err(Refusal::SplineMismatch);
    }
    let displacement = agreement(&canonical, edge.curve).ok_or(Refusal::SplineMismatch)?;
    if other_side_agrees(edge, &record, &breaks, unit) {
        return Err(Refusal::AmbiguousSide);
    }
    endpoints(&canonical, edge)?;
    if record.bound.to_bits() != record_bound(&canonical).to_bits() {
        return Err(Refusal::BoundMismatch);
    }

    let deviation = add_upper(&[canonical.certificate.total, displacement]);
    if !deviation.is_finite() {
        return Err(Refusal::SplineMismatch);
    }
    Ok(Recovered {
        section,
        side: record.side,
        trim: record.trim,
        edge_sense: record.edge_sense,
        deviation,
    })
}

/// The largest displacement of `curve`'s control points from the canonical
/// ones, or `None` if any exceeds twice its canonical budget. Both
/// splines' control points lie within their budgets of the same exact
/// control points (the budget covers the frame, evaluation, unit change
/// and decimal text), so twice the budget is the most two faithful copies
/// can differ; it is a few ulps of the model scale and never depends on
/// the record's tolerance or bound.
fn agreement(canonical: &CertifiedSpline, curve: &NurbsCurve) -> Option<f64> {
    let ours = canonical.curve.control_points();
    let theirs = curve.control_points();
    if ours.len() != theirs.len() || ours.len() != canonical.budgets.len() {
        return None;
    }
    let mut largest = 0.0_f64;
    for ((a, b), &budget) in ours.iter().zip(theirs).zip(&canonical.budgets) {
        let distance = distance_upper(*a, *b);
        if distance.is_nan() || distance > 2.0 * budget {
            return None;
        }
        largest = largest.max(distance);
    }
    Some(largest)
}

/// Whether the imported spline would also pass as the other side's
/// canonical spline on the same knots: then the sides cannot be told apart
/// at this scale and recovery is refused.
fn other_side_agrees(
    edge: &ImportedEdge<'_>,
    record: &SectionRecord,
    breaks: &[f64],
    unit: LengthUnit,
) -> bool {
    let Ok((other, _)) = rederive(edge.run, edge.branch, record.side.other()) else {
        return false;
    };
    build(&other, breaks, record.tolerance, unit)
        .ok()
        .and_then(|spline| agreement(&spline, edge.curve))
        .is_some()
}

/// The edge's vertices must be the canonical spline's ends, in the edge's
/// orientation, within twice the end control points' budgets.
fn endpoints(canonical: &CertifiedSpline, edge: &ImportedEdge<'_>) -> Result<(), Refusal> {
    let points = canonical.curve.control_points();
    let last = points.len() - 1;
    let (first, final_) = if edge.edge_sense {
        (0, last)
    } else {
        (last, 0)
    };
    let near =
        |vertex: Point3, i: usize| distance_upper(vertex, points[i]) <= 2.0 * canonical.budgets[i];
    if near(edge.start, first) && near(edge.end, final_) {
        Ok(())
    } else {
        Err(Refusal::EndpointMismatch)
    }
}

/// A recorded support agrees with an imported one bit for bit: radius,
/// origin and axis all travel as round-trip reals, and the canonical
/// rebuild is only reproducible from identical supports. A reader that
/// re-normalizes an axis therefore refuses recovery, and the spline stays.
fn same_support(recorded: &Support, imported: &CylindricalSurface) -> bool {
    recorded
        .values()
        .iter()
        .zip(Support::of(imported).values())
        .all(|(a, b)| a.to_bits() == b.to_bits())
}
