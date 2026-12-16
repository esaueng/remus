//! The generating record of a fitted B-spline surface
//! ([`SurfaceGenerator`]) as a Remus-namespaced STEP property.
//!
//! A fitted surface's record (the equal-radius boss corner's rolling ball)
//! is what cap edits read the corner from. STEP has no entity for it, so the
//! writer attaches it to the surface through the CAx-IF shape-aspect
//! property chain the geometric validation properties already use: a
//! `SHAPE_ASPECT` identifies the `B_SPLINE_SURFACE` through
//! `PROPERTY_DEFINITION('', 'Shape for Remus Surface Generator', ...)` →
//! `SHAPE_DEFINITION_REPRESENTATION` → `SHAPE_REPRESENTATION` (whose only
//! item is the surface), and a `PROPERTY_DEFINITION('remus surface
//! generator', ...)` on that aspect holds, through a
//! `PROPERTY_DEFINITION_REPRESENTATION`, a `REPRESENTATION` whose only item
//! is a `DESCRIPTIVE_REPRESENTATION_ITEM` carrying the record's flat number
//! form ([`SurfaceGenerator::to_values`], as the arena and snapshot formats
//! store it) as IEEE-754 bit patterns: `v1` and then each number as sixteen
//! lowercase hexadecimal digits, separated by single spaces. Readers that do
//! not know the property skip it as metadata they do not consume.
//!
//! The record is trusted on neither side for what it states. The writer
//! writes it only while it regenerates the stored carrier under the cap
//! reader's own check ([`verified_corner_record`]), and the reader attaches
//! it to the imported surface only when the same check passes on the
//! imported net; anything else (a stale record, a malformed or foreign
//! property, a record whose surface changed) is dropped without an error,
//! and the corner reads as unrecorded, as a STEP import read it before.

use std::fmt::Write as _;

use remus_math::nurbs::generator::SurfaceGenerator;
use remus_math::nurbs::surface::NurbsSurface;
use remus_operations::blend_ops::verified_corner_record;

/// The name of the `SHAPE_ASPECT` and of the `PROPERTY_DEFINITION` that
/// carry a record.
pub(super) const PROPERTY_NAME: &str = "remus surface generator";
/// The description of the `PROPERTY_DEFINITION` that assigns the aspect its
/// surface (the validation properties' `'Shape for Validation Properties'`).
pub(super) const ASSIGNMENT: &str = "Shape for Remus Surface Generator";
/// The record property's description.
pub(super) const PROPERTY_DESCRIPTION: &str = "generating record of a fitted surface";
/// The name of the `DESCRIPTIVE_REPRESENTATION_ITEM` holding the record.
pub(super) const ITEM_NAME: &str = "remus surface generator record";
/// The payload's version word.
const VERSION: &str = "v1";
/// Hexadecimal digits of one number.
const WORD: usize = 16;

/// The record `surface` carries, when it regenerates the stored net under
/// the cap reader's check; `None` otherwise (no record, or a stale one).
pub(super) fn trusted(surface: &NurbsSurface) -> Option<&SurfaceGenerator> {
    verified_corner_record(surface)?;
    surface.generator()
}

/// `surface` with `record` attached when the record regenerates it under
/// the cap reader's check, otherwise `surface` as it is.
pub(super) fn attach_verified(surface: NurbsSurface, record: &SurfaceGenerator) -> NurbsSurface {
    let recorded = surface.clone().with_generator(record.clone());
    if verified_corner_record(&recorded).is_some() {
        recorded
    } else {
        surface
    }
}

/// The record's payload: the version word, then every number of its flat
/// form as its bit pattern.
pub(super) fn encode(record: &SurfaceGenerator) -> String {
    let values = record.to_values();
    let mut text = String::with_capacity(VERSION.len() + values.len() * (WORD + 1));
    text.push_str(VERSION);
    for value in values {
        let _ = write!(text, " {:016x}", value.to_bits());
    }
    text
}

/// The record a payload [`encode`] wrote, or `None` for any other text: an
/// unknown version, a word that is not sixteen lowercase hexadecimal digits,
/// any other spacing, or numbers that are not a well-formed record
/// ([`SurfaceGenerator::from_values`]).
pub(super) fn decode(text: &str) -> Option<SurfaceGenerator> {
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
    SurfaceGenerator::from_values(&values)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use proptest::prelude::*;
    use remus_math::nurbs::generator::BossCornerBall;
    use remus_math::vec::{Point3, Vec3};

    use super::*;

    fn record() -> SurfaceGenerator {
        SurfaceGenerator::BossCornerBall(BossCornerBall {
            origin: Point3::new(1e5, -0.0, 3.0),
            x: Vec3::new(1.0, 0.0, 0.0),
            y: Vec3::new(0.0, 0.6, 0.8),
            z: Vec3::new(0.0, -0.8, 0.6),
            boss_radius: 12.0,
            radius: 0.1 + 0.2,
            target: 1e-7,
            stations: vec![0.0, 0.25, 1.0 / 3.0, 1.0],
        })
    }

    /// The payload reads back bit for bit, signed zeros included.
    #[test]
    fn the_payload_round_trips_bit_for_bit() {
        let text = encode(&record());
        assert!(text.starts_with("v1 3ff0000000000000 40f86a0000000000 8000000000000000 "));
        assert!(decode(&text).unwrap().same_bits(&record()));
    }

    /// Text that is not exactly a payload is refused, never guessed at.
    #[test]
    fn malformed_payloads_are_refused() {
        let good = encode(&record());
        let words: Vec<&str> = good.split(' ').collect();
        let with = |at: usize, word: &str| {
            let mut words = words.clone();
            words[at] = word;
            words.join(" ")
        };
        for bad in [
            String::new(),
            "v1".to_string(),
            good.replacen("v1", "v2", 1),
            good.replacen("v1 ", "v1  ", 1),
            format!(" {good}"),
            format!("{good} "),
            good.to_uppercase(),
            good[..good.len() - 1].to_string(),
            format!("{good}0"),
            with(1, "3ff000000000000g"),
            with(1, "+ff0000000000000"),
            // A NaN, a negative radius, a tag that names no record.
            with(5, "7ff8000000000000"),
            with(14, "bff0000000000000"),
            with(1, "4000000000000000"),
            words[..17].join(" "),
        ] {
            assert!(decode(&bad).is_none(), "{bad:?}");
        }
    }

    /// A finite number of any magnitude or sign, signed zeros included.
    fn finite() -> impl Strategy<Value = f64> {
        any::<u64>()
            .prop_map(f64::from_bits)
            .prop_filter("finite", |value| value.is_finite())
    }

    /// A positive finite number.
    fn positive() -> impl Strategy<Value = f64> {
        finite()
            .prop_map(f64::abs)
            .prop_filter("positive", |value| *value > 0.0)
    }

    /// A well-formed record: an exactly orthonormal frame of either
    /// handedness (signed coordinate axes in any order), positive radii and
    /// target, and stations rising strictly from 0 to 1.
    fn records() -> impl Strategy<Value = SurfaceGenerator> {
        (
            (finite(), finite(), finite()),
            (0usize..6, [any::<bool>(); 3]),
            (positive(), positive(), positive()),
            prop::collection::btree_set(1u64..(1 << 52), 0..40),
        )
            .prop_map(
                |(origin, (order, signs), (boss_radius, radius, target), inner)| {
                    let axes = [
                        [0, 1, 2],
                        [0, 2, 1],
                        [1, 0, 2],
                        [1, 2, 0],
                        [2, 0, 1],
                        [2, 1, 0],
                    ][order];
                    let axis = |at: usize| {
                        let mut unit = [0.0; 3];
                        unit[axes[at]] = if signs[at] { -1.0 } else { 1.0 };
                        Vec3::new(unit[0], unit[1], unit[2])
                    };
                    let mut stations = vec![0.0];
                    #[allow(clippy::cast_precision_loss)]
                    stations.extend(inner.iter().map(|&k| k as f64 / (1u64 << 52) as f64));
                    stations.push(1.0);
                    SurfaceGenerator::BossCornerBall(BossCornerBall {
                        origin: Point3::new(origin.0, origin.1, origin.2),
                        x: axis(0),
                        y: axis(1),
                        z: axis(2),
                        boss_radius,
                        radius,
                        target,
                        stations,
                    })
                },
            )
    }

    proptest! {
        /// Every well-formed record reads back bit for bit.
        #[test]
        fn every_record_round_trips(record in records()) {
            let text = encode(&record);
            let back = decode(&text);
            prop_assert!(back.is_some(), "{text}");
            prop_assert!(back.unwrap().same_bits(&record));
        }

        /// The reader accepts only the writer's own spelling: any text it
        /// reads is exactly what the writer writes for that record, and no
        /// text makes it panic.
        #[test]
        fn only_the_canonical_spelling_reads(
            words in prop::collection::vec(
                prop_oneof![
                    Just("v1".to_string()),
                    any::<u64>().prop_map(|bits| format!("{bits:016x}")),
                    Just("3ff0000000000000".to_string()),
                    Just("0000000000000000".to_string()),
                    "[0-9a-fA-F +x.-]{0,18}",
                ],
                0..40,
            ),
            separator in prop_oneof![Just(" "), Just("  "), Just(","), Just("\t")],
        ) {
            let text = words.join(separator);
            if let Some(record) = decode(&text) {
                prop_assert_eq!(encode(&record), text);
            }
        }

        /// A record's text with one character inserted, removed or
        /// replaced reads only if it is still some record's exact spelling.
        #[test]
        fn edited_records_read_only_when_canonical(
            record in records(),
            at in any::<prop::sample::Index>(),
            edit in 0u8..3,
            character in prop::char::range(' ', '~'),
        ) {
            let mut text = encode(&record);
            let at = at.index(text.len() + 1);
            match edit {
                0 => text.insert(at, character),
                1 if at < text.len() => {
                    text.remove(at);
                }
                _ if at < text.len() => text.replace_range(at..=at, &character.to_string()),
                _ => text.push(character),
            }
            if let Some(read) = decode(&text) {
                prop_assert_eq!(encode(&read), text);
            }
        }
    }
}
