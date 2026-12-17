//! Persisted form of an exact perpendicular cylinder section edge carrier
//! (staged for arena format 6 and snapshot format 3).
//!
//! `remus_math::analytic_intersection::exact_perpendicular_cylinder_sections`
//! builds, for two cylinders with exactly perpendicular, intersecting axes
//! and unequal radii `r < R`, the two closed quartic carriers
//!
//! ```text
//! C(t) = c + r cos t · L + r sin t · (S × L) + σ · S · sqrt((R − r)(R + r) + (r cos t)²)
//! ```
//!
//! where `c` is the axes' crossing, `S` the smaller cylinder's stored axis,
//! `L` the larger one's, and `σ = ±1` the side of the crossing plane. The
//! record keeps exactly those inputs — `c`, `S`, `L`, `r`, `R`, `σ` — with
//! every `f64` bit for bit and **no axis reorientation**: `S` and `L` are the
//! stored, signed axes, so the radial frame `(L, S × L)` and therefore the
//! curve parameter are reproduced exactly. Every derived quantity (the
//! scaled frame, the factored height gap) is recomputed from these by the
//! same expressions the constructor uses, so a carrier rebuilt from a record
//! evaluates bit for bit as the one that was written.
//!
//! Exactly equal radii give the two Steinmetz ellipses, which persist as
//! ordinary `Ellipse` edges; a record with equal radii is refused. The
//! section's trim is not part of the record: edges carrying this carrier
//! store their explicit, authoritative trim (unwrapped across the seam as
//! the edge uses it), and readers never derive one.
//!
//! # Staging
//!
//! There is no live `EdgeCurve` variant for this carrier yet. The arena
//! codec reads and writes the record under format 6 and the snapshot codec
//! under format 3, but the public readers keep their supported version
//! ranges (arena 1–5, snapshot 1–2) and the public writers can never meet
//! the record, so nothing observable changes until the live variant lands.
//! See `docs/design/perpendicular-section-persistence.md` for the
//! integration requirements.

use remus_math::vec::{Point3, Vec3};
#[cfg(test)]
use serde::{Deserialize, Serialize};

/// The arena document version that introduces section edges. Documents
/// without one keep their legacy version (3, 4 or 5), byte for byte.
pub const ARENA_SECTION_FORMAT_VERSION: u32 = 6;

/// The externally tagged variant name of a section edge curve in arena
/// format 6.
pub const ARENA_SECTION_VARIANT: &str = "PerpendicularCylinderSection";

/// The snapshot format version that introduces section edges. Snapshots
/// without one keep format 2, byte for byte.
#[cfg_attr(not(test), allow(dead_code))]
pub const SNAPSHOT_SECTION_FORMAT_VERSION: u32 = 3;

/// The snapshot payload's edge-curve tag of a section edge. Tags 0–5 are the
/// analytic and NURBS carriers and 6 is a NURBS curve back-reference.
#[cfg_attr(not(test), allow(dead_code))]
pub const SNAPSHOT_SECTION_EDGE_TAG: u8 = 7;

/// The persisted inputs of one unequal-radius perpendicular section carrier.
///
/// Field order is the arena schema's (`center`, `small_axis`, `large_axis`,
/// `small_radius`, `large_radius`, `side`) and the snapshot payload's.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
pub struct PerpendicularSectionRecord {
    /// The crossing of the two axes.
    pub center: Point3,
    /// The smaller cylinder's stored unit axis (signed, not reoriented).
    pub small_axis: Vec3,
    /// The larger cylinder's stored unit axis (signed, not reoriented).
    pub large_axis: Vec3,
    /// The smaller radius `r`.
    pub small_radius: f64,
    /// The larger radius `R > r`.
    pub large_radius: f64,
    /// `+1` for the loop on the side of `small_axis`, `-1` for the other.
    pub side: i8,
}

/// How far a stored axis may stray from unit length, as the section
/// constructor allows (`EXACT_SECTION_IDENTITY_EPS` in `remus-math`).
const AXIS_UNIT_EPS: f64 = 4.0 * f64::EPSILON;

/// What makes `record` one the section constructor could not have built, if
/// anything. The arena and snapshot readers refuse such a record and the
/// writers refuse to emit one, so both sides hold the same invariants.
///
/// The checks mirror the constructor's qualification gates (remus-math at
/// e5c76a1d): finite data, unit axes, exactly perpendicular axes (decided
/// by an exact expansion, never a tolerance), `MIN_POSITIVE <= r < R <=
/// MAX / 4`, a placement and radius within `r / sqrt(ε)`, and a height gap
/// resolved above sixteen units in the last place at that scale.
pub fn record_defect(record: &PerpendicularSectionRecord) -> Option<&'static str> {
    let PerpendicularSectionRecord {
        center,
        small_axis,
        large_axis,
        small_radius: r,
        large_radius: big,
        side,
    } = *record;
    if !center.0.iter().all(|x| x.is_finite()) {
        return Some("center is not finite");
    }
    for (axis, defect) in [
        (small_axis, "small axis is not a finite unit vector"),
        (large_axis, "large axis is not a finite unit vector"),
    ] {
        if !axis.0.iter().all(|x| x.is_finite()) || (axis.length() - 1.0).abs() > AXIS_UNIT_EPS {
            return Some(defect);
        }
    }
    match exact_dot_is_zero(small_axis, large_axis) {
        Some(true) => {}
        Some(false) => return Some("axes are not exactly perpendicular"),
        None => return Some("axis perpendicularity cannot be decided exactly"),
    }
    if !(r.is_finite() && r >= f64::MIN_POSITIVE) {
        return Some("small radius is not positive, normal and finite");
    }
    if !(big.is_finite() && big <= f64::MAX / 4.0) {
        return Some("large radius is not finite or exceeds the section range");
    }
    if r.to_bits() == big.to_bits() {
        return Some("equal radii are stored as ellipse edges");
    }
    if r > big {
        return Some("small radius exceeds large radius");
    }
    if side != 1 && side != -1 {
        return Some("side is not +1 or -1");
    }
    let limit = (r / f64::EPSILON.sqrt()).min(f64::MAX / 4.0);
    let scale = center.0.iter().fold(big, |s, x| s.max(x.abs()));
    if scale > limit {
        return Some("placement or large radius exceeds the resolved section scale");
    }
    let gap = section_gap(r, big);
    if !(r * (r / gap)).is_finite() || gap <= 16.0 * f64::EPSILON * scale {
        return Some("radii are too close to resolve the section");
    }
    None
}

/// The factored height gap `sqrt((R − r)(R + r))`, computed exactly as the
/// section constructor computes it so a rebuilt carrier matches bit for bit.
pub fn section_gap(r: f64, big: f64) -> f64 {
    big * (((big - r) / big) * (1.0 + r / big)).sqrt()
}

/// Bitwise equality of two records (`-0.0` and `0.0`, and NaN payloads, are
/// distinguished).
#[cfg_attr(not(test), allow(dead_code))]
pub fn same_bits(a: &PerpendicularSectionRecord, b: &PerpendicularSectionRecord) -> bool {
    let bits = |r: &PerpendicularSectionRecord| {
        let mut values = [0u64; 11];
        for (slot, value) in values.iter_mut().zip(
            r.center
                .0
                .iter()
                .chain(&r.small_axis.0)
                .chain(&r.large_axis.0)
                .chain([&r.small_radius, &r.large_radius]),
        ) {
            *slot = value.to_bits();
        }
        (values, r.side)
    };
    bits(a) == bits(b)
}

/// Whether `a · b` is exactly zero, deciding with an exact expansion of the
/// three products (Shewchuk's grow-expansion with zero elimination). `None`
/// when a product of nonzero factors falls outside `[2⁻⁹⁶⁰, 2¹⁰⁰⁰]`, where
/// its rounding error may not be representable; zero factors are exact.
fn exact_dot_is_zero(a: Vec3, b: Vec3) -> Option<bool> {
    let mut expansion: Vec<f64> = Vec::with_capacity(6);
    for (&x, &y) in a.0.iter().zip(&b.0) {
        if x == 0.0 || y == 0.0 {
            continue;
        }
        let product = x * y;
        if !(product.abs() >= 2.0_f64.powi(-960) && product.abs() <= 2.0_f64.powi(1000)) {
            return None;
        }
        let error = x.mul_add(y, -product);
        for mut q in [product, error] {
            let mut kept = 0;
            for index in 0..expansion.len() {
                let e = expansion[index];
                let sum = q + e;
                let virtual_b = sum - q;
                let residual = (q - (sum - virtual_b)) + (e - virtual_b);
                q = sum;
                if residual != 0.0 {
                    expansion[kept] = residual;
                    kept += 1;
                }
            }
            expansion.truncate(kept);
            if q != 0.0 {
                expansion.push(q);
            }
        }
    }
    Some(expansion.is_empty())
}

#[cfg(test)]
pub mod test_support {
    //! Records for the codec tests, and an independent evaluation of the
    //! carrier a record describes.

    use super::{PerpendicularSectionRecord, section_gap};
    use remus_math::vec::{Point3, Vec3};

    /// An off-origin, tilted record: the smaller axis along `(0.6, 0.8, 0)`
    /// and the larger along `(0, 0, -1)` (reversed), radii 12 and 15.
    pub fn tilted(side: i8) -> PerpendicularSectionRecord {
        PerpendicularSectionRecord {
            center: Point3::new(10.25, -3.5, 7.125),
            small_axis: Vec3::new(0.6, 0.8, 0.0),
            large_axis: Vec3::new(0.0, 0.0, -1.0),
            small_radius: 12.0,
            large_radius: 15.0,
            side,
        }
    }

    /// The pipe-tee carrier of #2456 (OD30 run along x, ID24 branch along
    /// z, crossing at the origin): branch smaller.
    pub fn tee(side: i8) -> PerpendicularSectionRecord {
        PerpendicularSectionRecord {
            center: Point3::new(0.0, 0.0, 0.0),
            small_axis: Vec3::new(0.0, 0.0, 1.0),
            large_axis: Vec3::new(1.0, 0.0, 0.0),
            small_radius: 12.0,
            large_radius: 15.0,
            side,
        }
    }

    /// The carrier point at `t`, evaluated with the section constructor's
    /// expressions (remus-math at e5c76a1d): `u = L r`, `v = (S × L) r`,
    /// side `σ S`, height `hypot(gap, r cos t)`.
    pub fn evaluate(record: &PerpendicularSectionRecord, t: f64) -> Point3 {
        let r = record.small_radius;
        let gap = section_gap(r, record.large_radius);
        let u = record.large_axis * r;
        let v = record.small_axis.cross(record.large_axis) * r;
        let side = if record.side < 0 {
            -record.small_axis
        } else {
            record.small_axis
        };
        let (s, c) = t.sin_cos();
        record.center + u * c + v * s + side * gap.hypot(r * c)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::test_support::{evaluate, tee, tilted};
    use super::*;
    use remus_math::analytic_intersection::exact_perpendicular_cylinder_sections;
    use remus_math::surfaces::CylindricalSurface;
    use remus_math::traits::ParametricCurve;

    #[test]
    fn kernel_built_records_have_no_defect() {
        for side in [1, -1] {
            assert_eq!(record_defect(&tilted(side)), None);
            assert_eq!(record_defect(&tee(side)), None);
        }
    }

    /// The record is sufficient: rebuilding the carrier from it evaluates
    /// bit for bit as the math constructor's sections, in both radius
    /// orders and with either axis reversed (no reorientation).
    #[test]
    fn records_reproduce_the_constructor_bit_for_bit() {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let origin = Point3::new(0.0, 0.0, 0.0);
        for (run_axis, branch_axis) in [(x, z), (-x, z), (x, -z), (-x, -z)] {
            for (run_radius, branch_radius) in [(15.0, 12.0), (12.0, 15.0), (1.0, 1.0 + 2e-6)] {
                let run = CylindricalSurface::new(origin, run_axis, run_radius).unwrap();
                let branch = CylindricalSurface::new(origin, branch_axis, branch_radius).unwrap();
                let sections = exact_perpendicular_cylinder_sections(&run, &branch)
                    .unwrap()
                    .expect("qualified pair");
                let branch_smaller = branch_radius < run_radius;
                let (small, large) = if branch_smaller {
                    (branch_axis, run_axis)
                } else {
                    (run_axis, branch_axis)
                };
                for (section, side) in sections.iter().zip([1_i8, -1]) {
                    let record = PerpendicularSectionRecord {
                        center: origin,
                        small_axis: small,
                        large_axis: large,
                        small_radius: run_radius.min(branch_radius),
                        large_radius: run_radius.max(branch_radius),
                        side,
                    };
                    assert_eq!(record_defect(&record), None);
                    for step in 0..257 {
                        let t = f64::from(step) * std::f64::consts::TAU / 256.0 - 0.5;
                        let expected = section.evaluate(t);
                        let actual = evaluate(&record, t);
                        assert!(
                            expected
                                .0
                                .iter()
                                .zip(&actual.0)
                                .all(|(a, b)| a.to_bits() == b.to_bits()),
                            "t {t}: {expected:?} vs {actual:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn malformed_records_are_named() {
        let base = tilted(1);
        let cases: Vec<(PerpendicularSectionRecord, &str)> = vec![
            (
                PerpendicularSectionRecord {
                    center: Point3::new(f64::NAN, 0.0, 0.0),
                    ..base
                },
                "center is not finite",
            ),
            (
                PerpendicularSectionRecord {
                    small_axis: Vec3::new(0.6, 0.8, 0.1),
                    ..base
                },
                "small axis is not a finite unit vector",
            ),
            (
                PerpendicularSectionRecord {
                    large_axis: Vec3::new(0.0, 0.0, f64::INFINITY),
                    ..base
                },
                "large axis is not a finite unit vector",
            ),
            (
                PerpendicularSectionRecord {
                    large_axis: Vec3::new(0.0, 1e-300, -1.0),
                    ..base
                },
                "axis perpendicularity cannot be decided exactly",
            ),
            (
                PerpendicularSectionRecord {
                    large_axis: Vec3::new(0.0, f64::EPSILON, -1.0),
                    ..base
                },
                "axes are not exactly perpendicular",
            ),
            (
                PerpendicularSectionRecord {
                    small_radius: 0.0,
                    ..base
                },
                "small radius is not positive, normal and finite",
            ),
            (
                PerpendicularSectionRecord {
                    small_radius: f64::MIN_POSITIVE / 2.0,
                    ..base
                },
                "small radius is not positive, normal and finite",
            ),
            (
                PerpendicularSectionRecord {
                    large_radius: f64::MAX,
                    ..base
                },
                "large radius is not finite or exceeds the section range",
            ),
            (
                PerpendicularSectionRecord {
                    large_radius: 12.0,
                    ..base
                },
                "equal radii are stored as ellipse edges",
            ),
            (
                PerpendicularSectionRecord {
                    large_radius: 11.0,
                    ..base
                },
                "small radius exceeds large radius",
            ),
            (
                PerpendicularSectionRecord { side: 0, ..base },
                "side is not +1 or -1",
            ),
            (
                PerpendicularSectionRecord { side: 2, ..base },
                "side is not +1 or -1",
            ),
            (
                PerpendicularSectionRecord {
                    center: Point3::new(1e18, 0.0, 0.0),
                    ..base
                },
                "placement or large radius exceeds the resolved section scale",
            ),
            (
                PerpendicularSectionRecord {
                    large_radius: 12.0_f64.next_up(),
                    center: Point3::new(5e8, 0.0, 0.0),
                    ..base
                },
                "radii are too close to resolve the section",
            ),
        ];
        for (record, defect) in cases {
            assert_eq!(record_defect(&record), Some(defect), "{record:?}");
        }
    }

    #[test]
    fn one_ulp_radius_gaps_are_kept_where_the_constructor_keeps_them() {
        let record = PerpendicularSectionRecord {
            small_radius: 1.0,
            large_radius: 1.0_f64.next_up(),
            center: Point3::new(0.0, 0.0, 0.0),
            ..tee(1)
        };
        assert_eq!(record_defect(&record), None);
    }

    #[test]
    fn same_bits_distinguishes_signed_zero_and_side() {
        let a = tee(1);
        let mut b = a;
        assert!(same_bits(&a, &b));
        b.center = Point3::new(-0.0, 0.0, 0.0);
        assert!(!same_bits(&a, &b));
        assert!(!same_bits(&a, &tee(-1)));
    }
}
