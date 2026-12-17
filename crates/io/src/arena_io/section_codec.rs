//! Arena format 6: the JSON form of a perpendicular cylinder section edge
//! carrier ([`PerpendicularCylinderSectionCurve`]).
//!
//! The carrier is the externally tagged edge-curve variant
//! `PerpendicularCylinderSection`, holding its defining data in schema
//! order, each number as `serde_json` writes an `f64` and the side as the
//! integer `1` or `-1`:
//!
//! ```json
//! {"PerpendicularCylinderSection":{"center":[x,y,z],"small_axis":[x,y,z],
//!   "large_axis":[x,y,z],"small_radius":r,"large_radius":R,"side":1}}
//! ```
//!
//! Every field is required. Unknown keys are skipped and repeated keys
//! refused, as for every other carrier. Data that
//! [`PerpendicularCylinderSectionCurve::new`] refuses is refused, and so is a
//! section edge without a valid explicit trim (see
//! [`crate::perpendicular_section::section_trim_defect`]): its trim is
//! authoritative and never derived. Documents of formats 1–5 refuse the
//! variant name as an unknown variant, exactly as before it existed.

use remus_math::analytic_intersection::{
    PerpendicularCylinderSectionCurve, PerpendicularCylinderSectionData,
};
use remus_math::vec::{Position, Vector};

use crate::json::{Reader, Res, Writer};
use crate::perpendicular_section::{
    ARENA_SECTION_FORMAT_VERSION, section_curve, side_from_integer, side_integer,
};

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

/// Reads a carrier's object (after its variant tag), refusing data the
/// section constructor refuses.
#[inline(never)]
pub(super) fn read_section(reader: &mut Reader<'_>) -> Res<Box<PerpendicularCylinderSectionCurve>> {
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
                0 => center = Some(Position(reader.read_f64s::<3>()?)),
                1 => small_axis = Some(Vector(reader.read_f64s::<3>()?)),
                2 => large_axis = Some(Vector(reader.read_f64s::<3>()?)),
                3 => small_radius = Some(reader.read_f64()?),
                4 => large_radius = Some(reader.read_f64()?),
                _ => {
                    let value = reader.read_i64()?;
                    side = Some(
                        side_from_integer(value)
                            .ok_or_else(|| reader.error("side is not +1 or -1"))?,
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
    section_curve(PerpendicularCylinderSectionData {
        center,
        small_axis,
        large_axis,
        small_radius,
        large_radius,
        side,
    })
    .map(Box::new)
    .map_err(|reason| reader.error(reason))
}

/// Writes the tagged variant from the carrier's defining data.
#[inline(never)]
pub(super) fn write_section(w: &mut Writer, section: &PerpendicularCylinderSectionCurve) {
    let data = section.data();
    w.key_f64s(
        b"{\"PerpendicularCylinderSection\":{\"center\":",
        &data.center.0,
    );
    w.key_f64s(b",\"small_axis\":", &data.small_axis.0);
    w.key_f64s(b",\"large_axis\":", &data.large_axis.0);
    w.key_f64(b",\"small_radius\":", data.small_radius);
    w.key_f64(b",\"large_radius\":", data.large_radius);
    w.key_i64(b",\"side\":", side_integer(data.side));
    w.raw(b"}}");
}

#[cfg(test)]
pub(super) mod derived {
    //! The `serde` form of the carrier for the derived (oracle) views: the
    //! same object the hand-written codec reads and writes.

    use super::{
        PerpendicularCylinderSectionCurve, PerpendicularCylinderSectionData, section_curve,
        side_from_integer, side_integer,
    };
    use remus_math::vec::{Point3, Vec3};
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    #[derive(Serialize, Deserialize)]
    struct Record {
        center: Point3,
        small_axis: Vec3,
        large_axis: Vec3,
        small_radius: f64,
        large_radius: f64,
        side: i64,
    }

    /// Serializes a boxed or borrowed carrier (the owned and view forms).
    pub fn serialize<C, S>(section: &C, serializer: S) -> Result<S::Ok, S::Error>
    where
        C: std::ops::Deref<Target = PerpendicularCylinderSectionCurve>,
        S: Serializer,
    {
        let data = section.data();
        Record {
            center: data.center,
            small_axis: data.small_axis,
            large_axis: data.large_axis,
            small_radius: data.small_radius,
            large_radius: data.large_radius,
            side: side_integer(data.side),
        }
        .serialize(serializer)
    }

    /// Deserializes and validates a carrier as the hand-written reader does.
    pub fn deserialize<'de, D: Deserializer<'de>>(
        deserializer: D,
    ) -> Result<Box<PerpendicularCylinderSectionCurve>, D::Error> {
        let record = Record::deserialize(deserializer)?;
        let side = side_from_integer(record.side)
            .ok_or_else(|| serde::de::Error::custom("side is not +1 or -1"))?;
        section_curve(PerpendicularCylinderSectionData {
            center: record.center,
            small_axis: record.small_axis,
            large_axis: record.large_axis,
            small_radius: record.small_radius,
            large_radius: record.large_radius,
            side,
        })
        .map(Box::new)
        .map_err(serde::de::Error::custom)
    }
}
