//! Arena format 6: the JSON form of a perpendicular cylinder section edge
//! carrier ([`PerpendicularSectionRecord`]).
//!
//! The carrier is the externally tagged edge-curve variant
//! `PerpendicularCylinderSection`, written exactly as `serde_json` writes
//! the derived record:
//!
//! ```json
//! {"PerpendicularCylinderSection":{"center":[x,y,z],"small_axis":[x,y,z],
//!   "large_axis":[x,y,z],"small_radius":r,"large_radius":R,"side":1}}
//! ```
//!
//! Every field is required. Unknown keys are skipped and repeated keys
//! refused, as for every other carrier. A record the section constructor
//! could not have built ([`record_defect`]) is refused, and so is a section
//! edge without an explicit trim: its trim is authoritative and never
//! derived. Documents of formats 1–5 refuse the variant name as an unknown
//! variant, exactly as before it existed.

use super::PerpendicularSectionRecord;
use crate::json::{Reader, Res, Writer};
use crate::perpendicular_section::{ARENA_SECTION_FORMAT_VERSION, record_defect};

/// The record's fields in schema (declaration) order.
const FIELDS: &[&str] = &[
    "center",
    "small_axis",
    "large_axis",
    "small_radius",
    "large_radius",
    "side",
];

/// Whether documents of `version` may hold section edges.
pub(super) const fn admits_sections(version: u32) -> bool {
    version >= ARENA_SECTION_FORMAT_VERSION
}

/// Reads a record's object (after its variant tag) and refuses a malformed
/// one.
#[inline(never)]
pub(super) fn read_section(reader: &mut Reader<'_>) -> Res<PerpendicularSectionRecord> {
    let mut center = None;
    let mut small_axis = None;
    let mut large_axis = None;
    let mut small_radius = None;
    let mut large_radius = None;
    let mut side = None;
    reader.read_struct(
        FIELDS,
        (1 << FIELDS.len()) - 1,
        FIELDS.len(),
        &mut |reader, index| {
            match index {
                0 => center = Some(remus_math::vec::Position(reader.read_f64s::<3>()?)),
                1 => small_axis = Some(remus_math::vec::Vector(reader.read_f64s::<3>()?)),
                2 => large_axis = Some(remus_math::vec::Vector(reader.read_f64s::<3>()?)),
                3 => small_radius = Some(reader.read_f64()?),
                4 => large_radius = Some(reader.read_f64()?),
                _ => {
                    let value = reader.read_i64()?;
                    side = Some(
                        i8::try_from(value)
                            .map_err(|_| reader.error("invalid value: expected i8"))?,
                    );
                }
            }
            Ok(())
        },
    )?;
    let (
        Some(center),
        Some(small_axis),
        Some(large_axis),
        Some(small_radius),
        Some(large_radius),
        Some(side),
    ) = (
        center,
        small_axis,
        large_axis,
        small_radius,
        large_radius,
        side,
    )
    else {
        return Err(reader.error("missing field"));
    };
    let record = PerpendicularSectionRecord {
        center,
        small_axis,
        large_axis,
        small_radius,
        large_radius,
        side,
    };
    match record_defect(&record) {
        Some(defect) => Err(reader.error(defect)),
        None => Ok(record),
    }
}

/// Writes the tagged variant. The caller has refused a malformed record
/// (see [`section_edge_defect`]).
#[inline(never)]
pub(super) fn write_section(w: &mut Writer, record: &PerpendicularSectionRecord) {
    w.key_f64s(
        b"{\"PerpendicularCylinderSection\":{\"center\":",
        &record.center.0,
    );
    w.key_f64s(b",\"small_axis\":", &record.small_axis.0);
    w.key_f64s(b",\"large_axis\":", &record.large_axis.0);
    w.key_f64(b",\"small_radius\":", record.small_radius);
    w.key_f64(b",\"large_radius\":", record.large_radius);
    w.key_i64(b",\"side\":", i64::from(record.side));
    w.raw(b"}}");
}

/// What keeps a section edge out of a document, if anything: a malformed
/// record, or a missing or non-finite trim (the trim is authoritative).
pub(super) fn section_edge_defect(
    record: &PerpendicularSectionRecord,
    trim: Option<(f64, f64)>,
) -> Option<&'static str> {
    record_defect(record).or_else(|| trim_defect(trim))
}

/// A section edge's trim must be stored, finite and nondegenerate.
// Exact equality is the point: any two distinct finite ends span an arc.
#[allow(clippy::float_cmp)]
pub(super) fn trim_defect(trim: Option<(f64, f64)>) -> Option<&'static str> {
    match trim {
        None => Some("a perpendicular cylinder section edge needs an explicit trim"),
        Some((start, end)) if !(start.is_finite() && end.is_finite()) => {
            Some("a perpendicular cylinder section edge has a non-finite trim")
        }
        Some((start, end)) if start == end => {
            Some("a perpendicular cylinder section edge has an empty trim")
        }
        Some(_) => None,
    }
}
