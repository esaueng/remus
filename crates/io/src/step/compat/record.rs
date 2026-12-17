//! The versioned Remus record that lets a Remus reader replace a certified
//! compatibility spline with the exact perpendicular cylinder section.
//!
//! The payload follows the generating-record precedent
//! ([`crate::step::generator_record`]): the version word `v1`, then every
//! number of the record's flat form as its IEEE-754 bit pattern in sixteen
//! lowercase hexadecimal digits, separated by single spaces. Its fields, in
//! order (35 numbers):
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
//! | 27, 28, 29 | run face, branch face and edge senses, `±1` |
//! | 30, 31 | trim on the section angle |
//! | 32, 33 | tolerance, certified bound |
//! | 34 | span count |
//!
//! Nothing in a record is trusted. [`recover`] rederives the carrier from
//! the *imported* support surfaces (standard STEP geometry read on its
//! own), requires every recorded quantity to agree with what it rederives,
//! rebuilds the spline the record describes and re-certifies the imported
//! spline against the exact section. Any disagreement refuses the recovery
//! and leaves the certified spline as the edge's geometry.

use std::fmt::Write as _;

use remus_math::analytic_intersection::PerpendicularCylinderSection;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};

use super::carrier::{Carrier, rederive};
use super::certify::{CertifiedSpline, MAX_SPANS, breaks_of, build, check_trim};
use super::{Refusal, Side};

/// The name of the property that carries a record.
pub const PROPERTY_NAME: &str = "remus perpendicular cylinder section";
/// The payload's version word.
const VERSION: &str = "v1";
/// Hexadecimal digits of one number.
const WORD: usize = 16;
/// Numbers in a `v1` record.
const FIELDS: usize = 35;

/// Relative slack allowed between a recorded bound and the recomputed one:
/// the imported supports may differ from the written ones by the reader's
/// re-normalization of an axis.
const BOUND_SLACK: f64 = 1e-6;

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

impl SectionRecord {
    /// The record of a certified spline built on `carrier`, written into a
    /// file whose length unit is `length_scale_to_mm` millimetres.
    pub fn issue(
        carrier: &Carrier,
        spline: &CertifiedSpline,
        supports: (&CylindricalSurface, &CylindricalSurface),
        senses: (bool, bool, bool),
        length_scale_to_mm: f64,
    ) -> Self {
        let breaks = &spline.breaks;
        Self {
            length_scale_to_mm,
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
            trim: (breaks[0], breaks[breaks.len() - 1]),
            tolerance: spline.certificate.tolerance,
            bound: spline.certificate.total,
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
        values
    }

    /// A record from its flat form, or `None` unless it is well formed:
    /// exactly [`FIELDS`] finite numbers, signs exactly `±1`, positive
    /// radii with `r < R`, a positive unit, a valid trim, a positive
    /// tolerance no smaller than the bound, and a whole span count within
    /// the ceiling.
    pub fn from_values(values: &[f64]) -> Option<Self> {
        if values.len() != FIELDS || !values.iter().all(|value| value.is_finite()) {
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
            spans: values[34] as usize,
        };
        let spans_whole = values[34].fract() == 0.0 && values[34] >= 1.0;
        let sound = record.length_scale_to_mm > 0.0
            && record.radius > 0.0
            && record.radius < record.big
            && record.run.radius > 0.0
            && record.branch.radius > 0.0
            && record.tolerance > 0.0
            && record.bound >= 0.0
            && record.bound <= record.tolerance
            && spans_whole
            && record.spans <= MAX_SPANS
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
    let mut text = String::with_capacity(VERSION.len() + values.len() * (WORD + 1));
    text.push_str(VERSION);
    for value in values {
        let _ = write!(text, " {:016x}", value.to_bits());
    }
    text
}

/// The record a payload [`encode`] wrote, or `None` for any other text.
pub fn decode(text: &str) -> Option<SectionRecord> {
    let mut words = text.split(' ');
    if words.next()? != VERSION {
        return None;
    }
    let values = words
        .map(|word| {
            let lower_hex = word.len() == WORD
                && word
                    .bytes()
                    .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte));
            if lower_hex {
                u64::from_str_radix(word, 16).ok().map(f64::from_bits)
            } else {
                None
            }
        })
        .collect::<Option<Vec<f64>>>()?;
    SectionRecord::from_values(&values)
}

/// An edge as imported from STEP: the two face supports read from their
/// own `CYLINDRICAL_SURFACE` entities, the face and edge senses, the edge's
/// B-spline and the file's length unit.
#[derive(Debug, Clone, Copy)]
pub struct ImportedEdge<'a> {
    pub run: &'a CylindricalSurface,
    pub branch: &'a CylindricalSurface,
    pub run_sense: bool,
    pub branch_sense: bool,
    pub edge_sense: bool,
    pub curve: &'a NurbsCurve,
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
    /// The recomputed bound on the imported spline's distance from the
    /// exact section over the trim.
    pub deviation: f64,
}

/// Verify a record against an imported edge and recover its exact section.
///
/// # Errors
///
/// [`Refusal::MalformedRecord`] for text that is not a canonical `v1`
/// payload; [`Refusal::UnitMismatch`], [`Refusal::SupportMismatch`] and
/// [`Refusal::RecordMismatch`] when the record disagrees with the file or
/// with what the imported supports rederive; [`Refusal::SplineMismatch`]
/// when the imported spline is not the one the record describes or lies
/// outside the tolerance; [`Refusal::BoundUnderstated`] when the recorded
/// bound is smaller than the recomputed one; and any refusal of the
/// carrier rederivation itself.
pub fn recover(text: &str, edge: &ImportedEdge<'_>) -> Result<Recovered, Refusal> {
    let record = decode(text).ok_or(Refusal::MalformedRecord)?;
    if record.length_scale_to_mm.to_bits() != edge.length_scale_to_mm.to_bits() {
        return Err(Refusal::UnitMismatch);
    }
    let senses_agree = record.run_sense == edge.run_sense
        && record.branch_sense == edge.branch_sense
        && record.edge_sense == edge.edge_sense;
    if !senses_agree
        || !same_support(&record.run, edge.run)
        || !same_support(&record.branch, edge.branch)
    {
        return Err(Refusal::SupportMismatch);
    }

    let (carrier, section) = rederive(edge.run, edge.branch, record.side)?;
    let axes_agree =
        near_axis(record.small, carrier.small) && near_axis(record.large, carrier.large);
    let center_agrees = (record.center - carrier.center).length() <= 2.0 * carrier.allowance;
    if record.radius.to_bits() != carrier.radius.to_bits()
        || record.big.to_bits() != carrier.big.to_bits()
        || !axes_agree
        || !center_agrees
    {
        return Err(Refusal::RecordMismatch);
    }

    let breaks = breaks_of(edge.curve).ok_or(Refusal::SplineMismatch)?;
    let ends = (breaks[0], breaks[breaks.len() - 1]);
    if breaks.len() - 1 != record.spans
        || ends.0.to_bits() != record.trim.0.to_bits()
        || ends.1.to_bits() != record.trim.1.to_bits()
    {
        return Err(Refusal::SplineMismatch);
    }
    let rebuilt = build(&carrier, &breaks, record.tolerance)?;
    let displacement = rebuilt
        .curve
        .control_points()
        .iter()
        .zip(edge.curve.control_points())
        .map(|(a, b)| (*a - *b).length())
        .fold(0.0_f64, f64::max);
    let deviation = rebuilt.certificate.total + displacement;
    if deviation.is_nan() || deviation > record.tolerance {
        return Err(Refusal::SplineMismatch);
    }
    if deviation > record.bound * (1.0 + BOUND_SLACK) + carrier.point_error {
        return Err(Refusal::BoundUnderstated);
    }
    Ok(Recovered {
        section,
        side: record.side,
        trim: record.trim,
        edge_sense: record.edge_sense,
        deviation,
    })
}

/// A recorded support agrees with an imported one: radius and origin bit
/// for bit (both travel as round-trip reals), the axis within the few ulps
/// a reader's re-normalization can move it.
fn same_support(recorded: &Support, imported: &CylindricalSurface) -> bool {
    let origin = imported.origin();
    recorded.radius.to_bits() == imported.radius().to_bits()
        && recorded
            .origin
            .0
            .iter()
            .zip(origin.0)
            .all(|(a, b)| a.to_bits() == b.to_bits())
        && near_axis(recorded.axis, imported.axis())
}

fn near_axis(a: Vec3, b: Vec3) -> bool {
    a.0.iter()
        .zip(b.0)
        .all(|(x, y)| (x - y).abs() <= 4.0 * f64::EPSILON)
}
