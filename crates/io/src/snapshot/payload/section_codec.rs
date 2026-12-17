//! Snapshot format 3: the binary form of a perpendicular cylinder section
//! edge carrier ([`PerpendicularCylinderSectionCurve`]).
//!
//! The carrier is edge-curve tag 7 ([`SNAPSHOT_SECTION_EDGE_TAG`]; tags 0–5
//! are the analytic and NURBS carriers, 6 a NURBS curve back-reference),
//! followed by its defining data in schema order as raw `f64` bits — centre,
//! small axis, large axis (three each), small radius, large radius — and one
//! side byte (0 for `+1`, 1 for `-1`): 89 bytes after the tag. The carrier is
//! small and is never interned. The edge's explicit trim follows in the
//! edge's own encoding and must be valid (see
//! [`crate::perpendicular_section::section_trim_defect`]).
//!
//! Formats 1 and 2 refuse tag 7 with the same `invalid edge curve` error as
//! before it existed. Data the section constructor refuses is refused.

use remus_math::analytic_intersection::{
    PerpendicularCylinderSectionCurve, PerpendicularCylinderSectionData, PerpendicularSectionSide,
};
use remus_math::vec::{Position, Vector};

use super::{In, Out, Res};
use crate::perpendicular_section::{
    SNAPSHOT_SECTION_EDGE_TAG, SNAPSHOT_SECTION_FORMAT_VERSION, section_curve,
};

/// Bytes a section carrier takes after its tag.
#[cfg(test)]
pub(super) const SECTION_BYTES: usize = 11 * 8 + 1;

/// Writes the tag and the carrier's defining data.
pub(super) fn write_section(out: &mut Out<'_>, section: &PerpendicularCylinderSectionCurve) {
    let data = section.data();
    out.byte(SNAPSHOT_SECTION_EDGE_TAG);
    out.coords(data.center.0);
    out.coords(data.small_axis.0);
    out.coords(data.large_axis.0);
    out.real(data.small_radius);
    out.real(data.large_radius);
    out.byte(match data.side {
        PerpendicularSectionSide::Positive => 0,
        PerpendicularSectionSide::Negative => 1,
    });
}

/// Reads a section carrier whose tag 7 has been read, refusing it under
/// formats 1 and 2 (as `invalid edge curve`, unchanged) and refusing data
/// the section constructor refuses.
pub(super) fn read_section(input: &mut In<'_>) -> Res<Box<PerpendicularCylinderSectionCurve>> {
    if input.version < SNAPSHOT_SECTION_FORMAT_VERSION {
        return input.fail("invalid edge curve");
    }
    let center = Position(input.coords()?);
    let small_axis = Vector(input.coords()?);
    let large_axis = Vector(input.coords()?);
    let small_radius = input.real()?;
    let large_radius = input.real()?;
    let side = match input.byte()? {
        0 => PerpendicularSectionSide::Positive,
        1 => PerpendicularSectionSide::Negative,
        _ => return input.fail("invalid section side"),
    };
    match section_curve(PerpendicularCylinderSectionData {
        center,
        small_axis,
        large_axis,
        small_radius,
        large_radius,
        side,
    }) {
        Ok(section) => Ok(Box::new(section)),
        Err(reason) => input.fail(&format!(
            "invalid perpendicular cylinder section ({reason})"
        )),
    }
}

/// The snapshot format a session needs: 3 when it holds a section edge,
/// else 2, so a session without one writes the same bytes as before.
pub(super) const fn required_format(has_section: bool) -> u32 {
    if has_section {
        SNAPSHOT_SECTION_FORMAT_VERSION
    } else {
        super::super::SNAPSHOT_FORMAT_VERSION
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::super::super::SnapshotError;
    use super::super::{Table, read_edge_curve};
    use super::*;
    use crate::perpendicular_section::test_support::{curve, tee, tilted};
    use remus_topology::edge::EdgeCurve;

    fn encoded(data: PerpendicularCylinderSectionData) -> Vec<u8> {
        let mut out = Out {
            bytes: Vec::new(),
            curves: Table::default(),
            surfaces: Table::default(),
            pcurves: Table::default(),
            pcurve_copies: 0,
            sections: false,
            section_defect: None,
            edge_slot: 0,
        };
        write_section(&mut out, &curve(data));
        out.bytes
    }

    /// Bytes for `data` without validating it (the writer only ever sees
    /// validated carriers).
    fn raw(data: PerpendicularCylinderSectionData, side: u8) -> Vec<u8> {
        let mut bytes = vec![SNAPSHOT_SECTION_EDGE_TAG];
        for value in data
            .center
            .0
            .iter()
            .chain(&data.small_axis.0)
            .chain(&data.large_axis.0)
            .chain([&data.small_radius, &data.large_radius])
        {
            bytes.extend_from_slice(&value.to_bits().to_le_bytes());
        }
        bytes.push(side);
        bytes
    }

    fn input(bytes: &[u8], version: u32) -> In<'_> {
        In {
            bytes,
            at: 0,
            budget: usize::MAX,
            curves: Vec::new(),
            surfaces: Vec::new(),
            pcurves: Vec::new(),
            pcurve_copies: 0,
            pcurve_copy_limit: usize::MAX,
            version,
        }
    }

    fn corrupt<T: std::fmt::Debug>(result: Res<T>) -> String {
        match result {
            Err(SnapshotError::Corrupt { reason }) => reason,
            other => panic!("expected a corrupt payload, got {other:?}"),
        }
    }

    #[test]
    fn carriers_round_trip_bit_for_bit_through_the_edge_reader() {
        for data in [tilted(1), tilted(-1), tee(1), tee(-1)] {
            let bytes = encoded(data);
            assert_eq!(bytes.len(), 1 + SECTION_BYTES);
            assert_eq!(bytes, raw(data, u8::from(data.side.sign() < 0.0)));
            let mut input = input(&bytes, SNAPSHOT_SECTION_FORMAT_VERSION);
            match read_edge_curve(&mut input).unwrap() {
                EdgeCurve::PerpendicularCylinderSection(decoded) => {
                    assert!(decoded.data().bits_eq(&data), "{decoded:?} vs {data:?}");
                }
                other => panic!("expected a section, got {other:?}"),
            }
            assert_eq!(input.remaining(), 0);
        }
    }

    #[test]
    fn formats_1_and_2_refuse_the_tag_as_before() {
        let bytes = encoded(tee(1));
        for version in [1, 2] {
            let mut input = input(&bytes, version);
            assert_eq!(
                corrupt(read_edge_curve(&mut input)),
                "invalid edge curve at payload offset 1"
            );
        }
    }

    #[test]
    fn malformed_carriers_are_refused() {
        // A side byte other than 0 or 1.
        let mut bytes = encoded(tee(1));
        *bytes.last_mut().unwrap() = 2;
        let mut reader = input(&bytes, SNAPSHOT_SECTION_FORMAT_VERSION);
        assert!(corrupt(read_edge_curve(&mut reader)).starts_with("invalid section side"));

        // Equal radii belong to ellipse edges; axes off exact
        // orthogonality; a non-unit axis; NaN centre.
        let mut equal = tee(1);
        equal.large_radius = equal.small_radius;
        let mut skew = tee(1);
        skew.large_axis = remus_math::vec::Vec3::new(1.0, 0.0, f64::EPSILON);
        let mut long = tee(1);
        long.small_axis = remus_math::vec::Vec3::new(0.0, 0.0, 1.5);
        let mut nan = tee(-1);
        nan.center = remus_math::vec::Point3::new(0.0, f64::NAN, 0.0);
        for (data, reason) in [
            (
                equal,
                "equal radii give elliptic sections; store them as ellipses",
            ),
            (skew, "axes are not exactly perpendicular"),
            (long, "axis is not unit length"),
            (nan, "perpendicular section data has a non-finite value"),
        ] {
            let bytes = raw(data, 0);
            let mut reader = input(&bytes, SNAPSHOT_SECTION_FORMAT_VERSION);
            assert_eq!(
                corrupt(read_edge_curve(&mut reader)),
                format!(
                    "invalid perpendicular cylinder section ({reason}) at payload offset {}",
                    1 + SECTION_BYTES
                )
            );
        }

        // Every truncation is refused, never read past the payload.
        let bytes = encoded(tilted(-1));
        for end in 1..bytes.len() {
            let mut reader = input(&bytes[..end], SNAPSHOT_SECTION_FORMAT_VERSION);
            assert!(corrupt(read_edge_curve(&mut reader)).starts_with("truncated value"));
        }
    }

    #[test]
    fn sessions_without_sections_keep_format_2() {
        assert_eq!(
            required_format(false),
            super::super::super::SNAPSHOT_FORMAT_VERSION
        );
        assert_eq!(required_format(false), 2);
        assert_eq!(required_format(true), SNAPSHOT_SECTION_FORMAT_VERSION);
    }
}
