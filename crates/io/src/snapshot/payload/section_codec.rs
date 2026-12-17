//! Snapshot format 3: the binary form of a perpendicular cylinder section
//! edge carrier ([`PerpendicularSectionRecord`]), staged.
//!
//! The carrier is edge-curve tag 7 ([`SNAPSHOT_SECTION_EDGE_TAG`]; tags 0–5
//! are the analytic and NURBS carriers, 6 a NURBS curve back-reference),
//! followed by the record's fields in schema order as raw `f64` bits —
//! center, small axis, large axis (three each), small radius, large radius —
//! and one side byte (0 for `+1`, 1 for `-1`): 89 bytes after the tag. The
//! record is small and is never interned. The edge's explicit trim follows
//! in the edge's own encoding and must be present.
//!
//! Formats 1 and 2 refuse tag 7 with the same `invalid edge curve` error as
//! before it existed. Nothing here is reachable from [`super::decode`] or
//! [`super::encode`] yet: the live edge has no variant to hold the record,
//! and the frame still refuses format 3. See
//! `docs/design/perpendicular-section-persistence.md`.

#![cfg_attr(not(test), allow(dead_code))]

use remus_math::vec::{Position, Vector};

use super::{In, Out, Res};
use crate::perpendicular_section::{
    PerpendicularSectionRecord, SNAPSHOT_SECTION_EDGE_TAG, SNAPSHOT_SECTION_FORMAT_VERSION,
    record_defect,
};

/// Bytes a section carrier takes after its tag.
pub(super) const SECTION_BYTES: usize = 11 * 8 + 1;

/// Writes the tag and the record. The caller has refused a malformed record
/// and a missing trim (the writer must refuse what the reader would).
pub(super) fn write_section(out: &mut Out<'_>, record: &PerpendicularSectionRecord) {
    out.byte(SNAPSHOT_SECTION_EDGE_TAG);
    out.coords(record.center.0);
    out.coords(record.small_axis.0);
    out.coords(record.large_axis.0);
    out.real(record.small_radius);
    out.real(record.large_radius);
    out.byte(u8::from(record.side < 0));
}

/// Reads a section carrier whose tag 7 has been read, refusing it under
/// formats 1 and 2 (as `invalid edge curve`, unchanged) and refusing a
/// malformed record.
pub(super) fn read_section(input: &mut In<'_>) -> Res<PerpendicularSectionRecord> {
    if input.version < SNAPSHOT_SECTION_FORMAT_VERSION {
        return input.fail("invalid edge curve");
    }
    let center = Position(input.coords()?);
    let small_axis = Vector(input.coords()?);
    let large_axis = Vector(input.coords()?);
    let small_radius = input.real()?;
    let large_radius = input.real()?;
    let side = match input.byte()? {
        0 => 1,
        1 => -1,
        _ => return input.fail("invalid section side"),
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
        Some(defect) => input.fail(&format!(
            "invalid perpendicular cylinder section ({defect})"
        )),
        None => Ok(record),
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

    use super::super::super::{
        SNAPSHOT_FORMAT_VERSION, SnapshotError, digest_of, read_snapshot, write_snapshot,
    };
    use super::super::{Table, read_edge_curve};
    use super::*;
    use crate::limits::ImportLimits;
    use crate::perpendicular_section::same_bits;
    use crate::perpendicular_section::test_support::{tee, tilted};

    fn encoded(record: &PerpendicularSectionRecord) -> Vec<u8> {
        let mut out = Out {
            bytes: Vec::new(),
            curves: Table::default(),
            surfaces: Table::default(),
            pcurves: Table::default(),
            pcurve_copies: 0,
        };
        write_section(&mut out, record);
        out.bytes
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

    fn corrupt(result: Res<PerpendicularSectionRecord>) -> String {
        match result {
            Err(SnapshotError::Corrupt { reason }) => reason,
            other => panic!("expected a corrupt payload, got {other:?}"),
        }
    }

    #[test]
    fn records_round_trip_bit_for_bit_under_format_3() {
        for record in [tilted(1), tilted(-1), tee(1), tee(-1)] {
            let bytes = encoded(&record);
            assert_eq!(bytes.len(), 1 + SECTION_BYTES);
            assert_eq!(bytes[0], SNAPSHOT_SECTION_EDGE_TAG);
            let mut input = input(&bytes, SNAPSHOT_SECTION_FORMAT_VERSION);
            assert_eq!(input.byte().unwrap(), SNAPSHOT_SECTION_EDGE_TAG);
            let decoded = read_section(&mut input).unwrap();
            assert!(same_bits(&decoded, &record), "{decoded:?} vs {record:?}");
            assert_eq!(input.remaining(), 0);
        }
    }

    #[test]
    fn formats_1_and_2_refuse_the_tag_as_before() {
        let bytes = encoded(&tee(1));
        for version in [1, 2] {
            let mut input = input(&bytes, version);
            input.byte().unwrap();
            assert_eq!(
                corrupt(read_section(&mut input)),
                "invalid edge curve at payload offset 1"
            );
        }
    }

    /// Until the live edge variant lands, the production edge reader knows
    /// no tag 7 in any format, so no payload can reach a section record.
    #[test]
    fn the_production_edge_reader_still_refuses_tag_7() {
        let bytes = encoded(&tee(1));
        for version in [1, 2, SNAPSHOT_SECTION_FORMAT_VERSION] {
            let mut input = input(&bytes, version);
            match read_edge_curve(&mut input) {
                Err(SnapshotError::Corrupt { reason }) => {
                    assert_eq!(reason, "invalid edge curve at payload offset 1");
                }
                other => panic!("format {version}: {other:?}"),
            }
        }
    }

    #[test]
    fn malformed_records_are_refused() {
        // A side byte other than 0 or 1.
        let mut bytes = encoded(&tee(1));
        *bytes.last_mut().unwrap() = 2;
        let mut reader = input(&bytes, SNAPSHOT_SECTION_FORMAT_VERSION);
        reader.byte().unwrap();
        assert!(corrupt(read_section(&mut reader)).starts_with("invalid section side"));

        // Equal radii belong to ellipse edges; a non-unit axis; NaN center.
        let mut equal = tee(1);
        equal.large_radius = equal.small_radius;
        let mut skewed = tee(1);
        skewed.small_axis = remus_math::vec::Vec3::new(0.0, 1e-3, 1.0);
        let mut nan = tee(-1);
        nan.center = remus_math::vec::Point3::new(0.0, f64::NAN, 0.0);
        for (record, defect) in [
            (equal, "equal radii are stored as ellipse edges"),
            (skewed, "small axis is not a finite unit vector"),
            (nan, "center is not finite"),
        ] {
            let bytes = encoded(&record);
            let mut reader = input(&bytes, SNAPSHOT_SECTION_FORMAT_VERSION);
            reader.byte().unwrap();
            assert_eq!(
                corrupt(read_section(&mut reader)),
                format!(
                    "invalid perpendicular cylinder section ({defect}) at payload offset {}",
                    1 + SECTION_BYTES
                )
            );
        }

        // Every truncation is refused, never read past the payload.
        let bytes = encoded(&tilted(-1));
        for end in 1..bytes.len() {
            let mut reader = input(&bytes[..end], SNAPSHOT_SECTION_FORMAT_VERSION);
            reader.byte().unwrap();
            assert!(corrupt(read_section(&mut reader)).starts_with("truncated value"));
        }
    }

    #[test]
    fn sessions_without_sections_keep_format_2() {
        assert_eq!(required_format(false), SNAPSHOT_FORMAT_VERSION);
        assert_eq!(SNAPSHOT_FORMAT_VERSION, 2);
        assert_eq!(required_format(true), SNAPSHOT_SECTION_FORMAT_VERSION);
    }

    /// The public reader still refuses format 3, digest intact, before any
    /// payload is decoded.
    #[test]
    fn the_frame_still_refuses_format_3() {
        let mut topo = remus_topology::Topology::new();
        remus_operations::primitives::make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
        let limits = ImportLimits::default();
        let mut bytes = write_snapshot(&topo, "build", &[7], limits).unwrap();
        bytes[8..12].copy_from_slice(&SNAPSHOT_SECTION_FORMAT_VERSION.to_le_bytes());
        let content = bytes.len() - 16;
        let digest = digest_of(&bytes[..content]);
        bytes[content..content + 8].copy_from_slice(&digest.0[0].to_le_bytes());
        bytes[content + 8..].copy_from_slice(&digest.0[1].to_le_bytes());
        assert_eq!(
            read_snapshot(&bytes, "build", limits).unwrap_err(),
            SnapshotError::UnsupportedFormat {
                found: SNAPSHOT_SECTION_FORMAT_VERSION,
                expected: SNAPSHOT_FORMAT_VERSION,
            }
        );
    }
}
