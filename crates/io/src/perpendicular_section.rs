//! Persisted form of an exact perpendicular cylinder section edge
//! ([`EdgeCurve::PerpendicularCylinderSection`]): arena format 6 and
//! snapshot format 3.
//!
//! The carrier is stored as the six defining values of
//! [`PerpendicularCylinderSectionData`] — centre, the small and large
//! cylinders' signed unit axes, the two radii and the side — every `f64`
//! bit for bit, and rebuilt on read through
//! [`PerpendicularCylinderSectionCurve::new`], the same qualification the
//! math constructor applies (finite values, unequal ordered radii in range,
//! unit axes, axes exactly orthogonal by an exact predicate, and a placement
//! the construction resolves). A record that constructor refuses is refused,
//! never repaired, and no derived evaluator field is ever read from a file.
//!
//! The record holds no trim. A section edge stores its explicit trim (the
//! parameter at its start vertex, then at its end vertex), and readers never
//! derive one: a missing, non-finite, empty or over-long trim is refused on
//! write and on read, and so is a live edge whose trim's ends do not
//! evaluate to its vertices within its effective tolerance.
//!
//! Documents and sessions without a section edge keep their legacy version
//! and bytes. See `docs/design/perpendicular-section-persistence.md`.

use remus_math::analytic_intersection::{
    PerpendicularCylinderSectionCurve, PerpendicularCylinderSectionData, PerpendicularSectionSide,
};
use remus_math::vec::Point3;

/// The arena document version that introduces section edges. Documents
/// without one keep their legacy version (3, 4 or 5), byte for byte.
pub const ARENA_SECTION_FORMAT_VERSION: u32 = 6;

/// The externally tagged variant name of a section edge curve in arena
/// format 6.
pub const ARENA_SECTION_VARIANT: &str = "PerpendicularCylinderSection";

/// The snapshot format version that introduces section edges. Sessions
/// without one keep format 2, byte for byte.
pub const SNAPSHOT_SECTION_FORMAT_VERSION: u32 = 3;

/// The snapshot payload's edge-curve tag of a section edge. Tags 0–5 are the
/// analytic and NURBS carriers and 6 is a NURBS curve back-reference.
pub const SNAPSHOT_SECTION_EDGE_TAG: u8 = 7;

/// Rebuilds the carrier `data` describes, or names why the math constructor
/// refuses it.
pub fn section_curve(
    data: PerpendicularCylinderSectionData,
) -> Result<PerpendicularCylinderSectionCurve, &'static str> {
    PerpendicularCylinderSectionCurve::new(data).map_err(|error| error.reason())
}

/// The side for a stored integer: exactly `1` or `-1`.
pub const fn side_from_integer(value: i64) -> Option<PerpendicularSectionSide> {
    match value {
        1 => Some(PerpendicularSectionSide::Positive),
        -1 => Some(PerpendicularSectionSide::Negative),
        _ => None,
    }
}

/// The stored integer of a side: `1` or `-1`.
pub const fn side_integer(side: PerpendicularSectionSide) -> i64 {
    match side {
        PerpendicularSectionSide::Positive => 1,
        PerpendicularSectionSide::Negative => -1,
    }
}

/// What keeps a section edge's stored trim from being its parameter
/// authority, if anything: it must be stored, finite and nonempty, and
/// [`Edge::strict_domain`](remus_topology::edge::Edge::strict_domain) must
/// accept it for an edge of this carrier (an open arc spans at most one
/// period, a closed loop exactly one and closes within the edge's
/// tolerance). Readers apply this to every edge slot before admitting it,
/// and writers before emitting one, so both refuse the same trims. It reads
/// no vertex: see [`section_edge_defect`].
pub fn section_trim_defect(
    curve: &PerpendicularCylinderSectionCurve,
    trim: Option<(f64, f64)>,
    closed: bool,
    tolerance: Option<f64>,
) -> Option<&'static str> {
    remus_topology::edge::section_trim_defect(curve, trim, closed, tolerance)
}

/// What keeps a live section edge from being the edge its vertices bound,
/// if anything: [`section_trim_defect`], then the trim's ends against the
/// vertices' points (`(point, tolerance)`) within the effective tolerance
/// ([`remus_topology::edge::section_endpoint_defect`], the certificate
/// arena replay and [`Topology::from_image`](remus_topology::Topology::from_image)
/// apply). The writers check every live section edge with this, so they
/// never emit an edge a reader refuses.
pub fn section_edge_defect(
    curve: &PerpendicularCylinderSectionCurve,
    trim: Option<(f64, f64)>,
    closed: bool,
    tolerance: Option<f64>,
    start: (Point3, f64),
    end: (Point3, f64),
) -> Option<String> {
    if let Some(defect) = section_trim_defect(curve, trim, closed, tolerance) {
        return Some(defect.to_owned());
    }
    let trim = trim?;
    remus_topology::edge::section_endpoint_defect(curve, trim, start, end, tolerance)
}

#[cfg(test)]
pub mod test_support {
    //! Section carriers and edges for the codec tests.

    #![allow(clippy::unwrap_used)]

    use remus_math::analytic_intersection::{
        PerpendicularCylinderSectionCurve, PerpendicularCylinderSectionData,
        PerpendicularSectionSide,
    };
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::edge::EdgeCurve;

    /// The side of a sign, `±1`.
    pub fn side(sign: i8) -> PerpendicularSectionSide {
        PerpendicularSectionSide::from_sign(f64::from(sign)).unwrap()
    }

    /// An off-origin, tilted carrier: the smaller axis along
    /// `(0.6, 0.8, 0)` and the larger along `(0, 0, -1)` (reversed), radii
    /// 12 and 15.
    pub fn tilted(sign: i8) -> PerpendicularCylinderSectionData {
        PerpendicularCylinderSectionData {
            center: Point3::new(10.25, -3.5, 7.125),
            small_axis: Vec3::new(0.6, 0.8, 0.0),
            large_axis: Vec3::new(0.0, 0.0, -1.0),
            small_radius: 12.0,
            large_radius: 15.0,
            side: side(sign),
        }
    }

    /// The pipe-tee carrier of #2456 (OD30 run along x, ID24 branch along
    /// z, crossing at the origin): branch smaller.
    pub fn tee(sign: i8) -> PerpendicularCylinderSectionData {
        PerpendicularCylinderSectionData {
            center: Point3::new(0.0, 0.0, 0.0),
            small_axis: Vec3::new(0.0, 0.0, 1.0),
            large_axis: Vec3::new(1.0, 0.0, 0.0),
            small_radius: 12.0,
            large_radius: 15.0,
            side: side(sign),
        }
    }

    /// The carrier `data` describes.
    pub fn curve(data: PerpendicularCylinderSectionData) -> PerpendicularCylinderSectionCurve {
        PerpendicularCylinderSectionCurve::new(data).unwrap()
    }

    /// The edge curve `data` describes.
    pub fn edge_curve(data: PerpendicularCylinderSectionData) -> EdgeCurve {
        EdgeCurve::PerpendicularCylinderSection(Box::new(curve(data)))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::test_support::{curve, tee, tilted};
    use super::*;
    use remus_math::analytic_intersection::exact_perpendicular_cylinder_sections;
    use remus_math::surfaces::CylindricalSurface;
    use remus_math::traits::ParametricCurve;
    use remus_math::vec::{Point3, Vec3};
    use std::f64::consts::TAU;

    /// The stored data is sufficient: a carrier rebuilt from the six values
    /// of a constructor section evaluates bit for bit as that section, in
    /// both radius orders and with either axis reversed (no reorientation).
    #[test]
    fn stored_data_reproduces_the_constructor_bit_for_bit() {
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
                for section in &sections {
                    let live =
                        PerpendicularCylinderSectionCurve::from_section(&run, &branch, section)
                            .unwrap()
                            .expect("unequal radii");
                    let rebuilt = section_curve(*live.data()).unwrap();
                    assert!(rebuilt.data().bits_eq(live.data()));
                    for step in 0..257 {
                        let t = f64::from(step) * TAU / 256.0 - 0.5;
                        let (a, b) = (section.evaluate(t), rebuilt.evaluate(t));
                        assert!(
                            a.0.iter()
                                .zip(&b.0)
                                .all(|(p, q)| p.to_bits() == q.to_bits()),
                            "t {t}: {a:?} vs {b:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn refused_data_is_named_by_the_constructor() {
        let mut equal = tee(1);
        equal.large_radius = equal.small_radius;
        let mut skewed = tee(1);
        skewed.large_axis = Vec3::new(1.0, 0.0, f64::EPSILON);
        let mut nan = tilted(-1);
        nan.center = Point3::new(f64::NAN, 0.0, 0.0);
        for (data, reason) in [
            (
                equal,
                "equal radii give elliptic sections; store them as ellipses",
            ),
            (skewed, "axes are not exactly perpendicular"),
            (nan, "perpendicular section data has a non-finite value"),
        ] {
            assert_eq!(section_curve(data).unwrap_err(), reason, "{data:?}");
        }
    }

    #[test]
    fn sides_are_exactly_plus_or_minus_one() {
        for value in [1, -1] {
            assert_eq!(side_integer(side_from_integer(value).unwrap()), value);
        }
        for value in [0, 2, -2, i64::MAX, i64::MIN] {
            assert_eq!(side_from_integer(value), None);
        }
    }

    #[test]
    fn trims_are_explicit_finite_nonempty_and_within_one_loop() {
        let loop_ = curve(tee(1));
        let ok = |trim, closed| section_trim_defect(&loop_, Some(trim), closed, None);
        assert_eq!(ok((0.25, 2.0), false), None);
        assert_eq!(ok((2.0, 0.25), false), None);
        assert_eq!(ok((-0.5, TAU - 0.5), true), None);
        assert!(
            section_trim_defect(&loop_, None, false, None)
                .unwrap()
                .contains("explicit")
        );
        assert!(ok((0.0, f64::NAN), false).unwrap().contains("non-finite"));
        assert!(ok((1.0, 1.0), false).unwrap().contains("empty"));
        assert!(ok((0.0, -0.0), false).unwrap().contains("empty"));
        assert!(ok((0.0, TAU + 0.5), false).unwrap().contains("authority"));
        // A closed loop spans exactly one period.
        assert!(ok((0.0, 1.0), true).unwrap().contains("authority"));
    }
}
