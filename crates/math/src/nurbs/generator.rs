//! The generating record a fitted [`NurbsSurface`](super::NurbsSurface)
//! carries from the engine that built it.
//!
//! A fitted surface approximates a closed form that has no exact NURBS
//! representation. The engine that fits it knows the closed form's
//! parameters; a consumer that needs the exact sections (rather than the
//! fitted net) reads them from this record instead of inferring them from
//! the net. Like [`ExactForm`](super::surface::ExactForm), the record is
//! provenance: only the constructing engine attaches it, clones keep it,
//! and any new net (an edit, a refit, an import) starts without it, unless
//! the format it came from carried the record and the reader verified it
//! against the imported net.
//!
//! Persistent formats (the arena and snapshot codecs, and STEP as a Remus
//! property of the surface) store it as the flat list of numbers
//! [`SurfaceGenerator::to_values`] writes and
//! [`SurfaceGenerator::from_values`] reads back bit for bit.

use crate::vec::{Point3, Vec3};

/// How the engine that built a fitted surface generated it.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SurfaceGenerator {
    /// The equal-radius rolling-ball corner where a convex round meets a
    /// cylindrical boss's concave seam and shoulder bands.
    BossCornerBall(BossCornerBall),
}

/// The closed form of an equal-radius rolling-ball boss corner and the fit
/// its carrier holds.
///
/// In the frame (`origin`; `x`, `y`, `z`), the ball of `radius` rolls
/// round the boss of `boss_radius` (axis along `z` through `origin`) at
/// parameter `t` in `[0, 1]`; the carrier's `v` is `t`, its `u` runs
/// between the two contacts. The sections are linear in the frame, so a
/// mirrored (left-handed) frame describes a mirrored corner, whose
/// carrier's `u` may run the other way. The carrier is the cubic Hermite fit
/// through the exact sections at `stations` (its `v` knots), held to
/// `target` on its sample grid.
#[derive(Debug, Clone, PartialEq)]
pub struct BossCornerBall {
    /// Frame origin: on the boss axis.
    pub origin: Point3,
    /// First frame axis.
    pub x: Vec3,
    /// Second frame axis.
    pub y: Vec3,
    /// Boss axis.
    pub z: Vec3,
    /// The boss cylinder's radius.
    pub boss_radius: f64,
    /// The rolling ball's radius.
    pub radius: f64,
    /// The deviation the carrier was fitted to. Informational: a reader
    /// never takes a tolerance from a record (it is untrusted input).
    pub target: f64,
    /// The carrier's stations (its distinct `v` knots), from 0 to 1.
    pub stations: Vec<f64>,
}

/// The tag of [`SurfaceGenerator::BossCornerBall`] in the flat form.
const BOSS_CORNER_BALL: f64 = 1.0;
/// Numbers before a boss corner's stations in the flat form.
const BOSS_CORNER_HEAD: usize = 16;
/// How far a record's frame may stray from orthonormal: unit axes and
/// pairwise right angles to this, which placements by similarities keep
/// (each rounds the frame by a few units in the last place).
const FRAME_ORTHONORMAL: f64 = 1e-10;

/// Whether `x`, `y`, `z` are orthonormal to [`FRAME_ORTHONORMAL`] (either
/// handedness: a mirrored record's frame is left-handed).
fn orthonormal(x: Vec3, y: Vec3, z: Vec3) -> bool {
    [x, y, z]
        .iter()
        .all(|axis| (axis.dot(*axis) - 1.0).abs() <= FRAME_ORTHONORMAL)
        && [x.dot(y), y.dot(z), z.dot(x)]
            .iter()
            .all(|dot| dot.abs() <= FRAME_ORTHONORMAL)
}

impl SurfaceGenerator {
    /// The record of the surface a similarity places: `point` maps
    /// positions and `vector` maps directions by the similarity's linear
    /// part. Lengths and the target scale by its factor, read off the
    /// frame; the stations stay. The caller vouches that the map is a
    /// similarity (a rigid motion, a reflection, a uniform scale or a
    /// composition); `None` for a degenerate or non-finite image.
    #[must_use]
    pub fn placed(
        &self,
        point: impl Fn(Point3) -> Point3,
        vector: impl Fn(Vec3) -> Vec3,
    ) -> Option<Self> {
        match self {
            Self::BossCornerBall(ball) => {
                let (x, y, z) = (vector(ball.x), vector(ball.y), vector(ball.z));
                let scale = x.length() / ball.x.length();
                if !scale.is_finite() || scale <= 0.0 {
                    return None;
                }
                let unit = 1.0 / scale;
                let placed = BossCornerBall {
                    origin: point(ball.origin),
                    x: x * unit,
                    y: y * unit,
                    z: z * unit,
                    boss_radius: ball.boss_radius * scale,
                    radius: ball.radius * scale,
                    target: ball.target * scale,
                    stations: ball.stations.clone(),
                };
                Self::from_values(&Self::BossCornerBall(placed).to_values())
            }
        }
    }

    /// The record as a flat list of numbers: a tag, then the variant's
    /// fields in declaration order (points and vectors as three numbers).
    #[must_use]
    pub fn to_values(&self) -> Vec<f64> {
        match self {
            Self::BossCornerBall(ball) => {
                let mut values = Vec::with_capacity(BOSS_CORNER_HEAD + ball.stations.len());
                values.push(BOSS_CORNER_BALL);
                for triple in [ball.origin.0, ball.x.0, ball.y.0, ball.z.0] {
                    values.extend(triple);
                }
                values.extend([ball.boss_radius, ball.radius, ball.target]);
                values.extend(&ball.stations);
                values
            }
        }
    }

    /// Whether two records are the same bit for bit (unlike `==`, which
    /// takes `0.0` and `-0.0` as equal): what a codec interning surfaces by
    /// their bits must compare.
    #[must_use]
    pub fn same_bits(&self, other: &Self) -> bool {
        let (a, b) = (self.to_values(), other.to_values());
        a.len() == b.len() && a.iter().zip(&b).all(|(p, q)| p.to_bits() == q.to_bits())
    }

    /// The record [`Self::to_values`] wrote, or `None` for a list that is
    /// not one: an unknown tag, a short list, a non-finite number, a frame
    /// that is not orthonormal, a non-positive radius or target, or
    /// stations that do not rise strictly from 0 to 1. A record that reads
    /// is well formed, not trusted: a reader still checks it regenerates
    /// its surface.
    #[must_use]
    pub fn from_values(values: &[f64]) -> Option<Self> {
        let (&tag, rest) = values.split_first()?;
        if tag.to_bits() != BOSS_CORNER_BALL.to_bits()
            || values.len() < BOSS_CORNER_HEAD + 2
            || values.iter().any(|value| !value.is_finite())
        {
            return None;
        }
        let point = |at: usize| Point3::new(rest[at], rest[at + 1], rest[at + 2]);
        let vector = |at: usize| Vec3::new(rest[at], rest[at + 1], rest[at + 2]);
        let (boss_radius, radius, target) = (rest[12], rest[13], rest[14]);
        let stations = rest[15..].to_vec();
        let rising = stations.windows(2).all(|pair| pair[0] < pair[1]);
        if !orthonormal(vector(3), vector(6), vector(9))
            || boss_radius <= 0.0
            || radius <= 0.0
            || target <= 0.0
            || !rising
            || stations.first()?.to_bits() != 0.0_f64.to_bits()
            || stations.last()?.to_bits() != 1.0_f64.to_bits()
        {
            return None;
        }
        Some(Self::BossCornerBall(BossCornerBall {
            origin: point(0),
            x: vector(3),
            y: vector(6),
            z: vector(9),
            boss_radius,
            radius,
            target,
            stations,
        }))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    fn record() -> SurfaceGenerator {
        SurfaceGenerator::BossCornerBall(BossCornerBall {
            origin: Point3::new(1e5, -0.1, 3.0),
            x: Vec3::new(1.0, 0.0, 0.0),
            y: Vec3::new(0.0, 0.6, 0.8),
            z: Vec3::new(0.0, -0.8, 0.6),
            boss_radius: 12.0,
            radius: 0.1 + 0.2,
            target: 1e-7,
            stations: vec![0.0, 0.25, 1.0 / 3.0, 1.0],
        })
    }

    /// The flat form reads back bit for bit.
    #[test]
    fn the_flat_form_round_trips_exactly() {
        let values = record().to_values();
        assert_eq!(values.len(), 16 + 4);
        let back = SurfaceGenerator::from_values(&values).unwrap();
        assert_eq!(back, record());
        let bits = |values: &[f64]| values.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&back.to_values()), bits(&values));
    }

    /// A mirrored (left-handed) orthonormal frame reads; records compare bit
    /// for bit by `same_bits`, where `==` takes signed zeros as equal.
    #[test]
    fn mirrored_frames_read_and_bits_compare_exactly() {
        let mut values = record().to_values();
        for value in &mut values[10..13] {
            *value = -*value;
        }
        assert!(SurfaceGenerator::from_values(&values).is_some());
        let mut signed = record().to_values();
        signed[5] = -0.0;
        let signed = SurfaceGenerator::from_values(&signed).unwrap();
        let unsigned = {
            let mut values = record().to_values();
            values[5] = 0.0;
            SurfaceGenerator::from_values(&values).unwrap()
        };
        assert_eq!(signed, unsigned);
        assert!(!signed.same_bits(&unsigned));
        assert!(signed.same_bits(&signed.clone()));
    }

    /// A list that is not a record is refused, not guessed at.
    #[test]
    fn malformed_flat_forms_are_refused() {
        let good = record().to_values();
        let with = |at: usize, value: f64| {
            let mut values = good.clone();
            values[at] = value;
            values
        };
        for bad in [
            vec![],
            good[..17].to_vec(),
            with(0, 2.0),
            with(4, f64::NAN),
            with(13, 0.0),
            with(14, -1.0),
            with(15, -1e-7),
            with(16, 0.1),
            with(17, 0.5),
            with(19, 0.9),
            // Frames that are not orthonormal: a long axis, a skewed axis.
            with(4, 1.001),
            with(8, 0.61),
            with(10, 0.1),
        ] {
            assert_eq!(SurfaceGenerator::from_values(&bad), None, "{bad:?}");
        }
    }
}
