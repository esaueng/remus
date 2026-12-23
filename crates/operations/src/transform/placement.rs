//! Exact rigid placements from an axis, an angle in degrees and a pivot.
//!
//! Callers that place parts — people writing scripts, and AI agents above
//! all — tend to write a rotation's matrix by hand, with `cos` and `sin`
//! rounded to a few digits. Such a matrix is not a rotation to `f64`
//! precision: [`super::is_similarity`] reads it as a slight stretch, every
//! analytic carrier then has to become a NURBS image, and some (a filleted
//! box's sphere corners) are refused. [`rotation_degrees`] builds the matrix
//! inside the kernel instead, so it is a similarity by construction, and
//! [`near_rotation_defect`] lets a caller explain a refusal of a matrix that
//! was meant to be one.

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};

use crate::OperationsError;

/// `(sin, cos)` of an angle in degrees, exact at every multiple of 90°.
///
/// The angle is first reduced into `(-360, 360)` with its sign kept, which
/// is exact in `f64` (so a tiny negative angle stays tiny). Quarter turns
/// then read their values from a table, so a 90° turn of an
/// axis-aligned part keeps its planes and axes axis-aligned bit for bit;
/// every other angle goes through `to_radians().sin_cos()`.
fn sin_cos_degrees(degrees: f64) -> (f64, f64) {
    let reduced = degrees % 360.0;
    #[allow(clippy::float_cmp)] // exact table lookup on an exactly reduced angle
    {
        if reduced == 0.0 {
            return (0.0, 1.0);
        }
        if reduced == 90.0 || reduced == -270.0 {
            return (1.0, 0.0);
        }
        if reduced == 180.0 || reduced == -180.0 {
            return (0.0, -1.0);
        }
        if reduced == 270.0 || reduced == -90.0 {
            return (-1.0, 0.0);
        }
    }
    reduced.to_radians().sin_cos()
}

/// The rotation by `degrees` about the line through `pivot` along `axis`.
///
/// Positive angles turn counter-clockwise looking down `axis` toward the
/// pivot (the right-hand rule). `axis` need not be unit length. A rotation
/// about a coordinate axis is written with exact zeros and ones off the
/// rotation plane, and quarter turns are exact; any other axis uses
/// Rodrigues' formula, which is orthonormal to rounding, so the result is
/// always a similarity ([`super::is_similarity`]) and carries analytic
/// carriers exactly.
///
/// # Errors
///
/// Returns [`OperationsError::InvalidInput`] when the angle, the axis or the
/// pivot is not finite, the axis has zero length, or the pivot is so far out
/// that the placement's translation overflows.
pub fn rotation_degrees(axis: Vec3, degrees: f64, pivot: Point3) -> Result<Mat4, OperationsError> {
    if !degrees.is_finite() {
        return Err(OperationsError::InvalidInput {
            reason: format!("rotation angle must be finite, got {degrees}"),
        });
    }
    let (ax, ay, az) = (axis.x(), axis.y(), axis.z());
    if !(ax.is_finite() && ay.is_finite() && az.is_finite()) {
        return Err(OperationsError::InvalidInput {
            reason: "rotation axis must be finite".to_string(),
        });
    }
    if !(pivot.x().is_finite() && pivot.y().is_finite() && pivot.z().is_finite()) {
        return Err(OperationsError::InvalidInput {
            reason: "rotation pivot must be finite".to_string(),
        });
    }
    let (s, c) = sin_cos_degrees(degrees);
    // A coordinate axis (one nonzero component) is written directly, so the
    // entries along it are exactly 0 and 1 (Rodrigues would round 1 - c).
    let linear = match (ax != 0.0, ay != 0.0, az != 0.0) {
        (true, false, false) => {
            let s = s * ax.signum();
            [[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]]
        }
        (false, true, false) => {
            let s = s * ay.signum();
            [[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]]
        }
        (false, false, true) => {
            let s = s * az.signum();
            [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]]
        }
        (false, false, false) => {
            return Err(OperationsError::InvalidInput {
                reason: "rotation axis must have nonzero length".to_string(),
            });
        }
        _ => {
            // Divide by the largest component first, so any nonzero finite
            // axis normalizes however short or long it is (its reciprocal
            // would overflow for a subnormal axis).
            let largest = ax.abs().max(ay.abs()).max(az.abs());
            let k = Vec3::new(ax / largest, ay / largest, az / largest)
                .normalize()
                .map_err(|_| OperationsError::InvalidInput {
                    reason: "rotation axis must have nonzero length".to_string(),
                })?;
            let (x, y, z) = (k.x(), k.y(), k.z());
            let t = 1.0 - c;
            [
                [t.mul_add(x * x, c), t * x * y - s * z, t * x * z + s * y],
                [t * x * y + s * z, t.mul_add(y * y, c), t * y * z - s * x],
                [t * x * z - s * y, t * y * z + s * x, t.mul_add(z * z, c)],
            ]
        }
    };
    // Translation p - R p keeps the pivot fixed.
    let (px, py, pz) = (pivot.x(), pivot.y(), pivot.z());
    let moved = |row: [f64; 3]| row[0] * px + row[1] * py + row[2] * pz;
    let mut rows = [[0.0; 4]; 4];
    for (i, row) in linear.iter().enumerate() {
        let p = [px, py, pz][i];
        rows[i] = [row[0], row[1], row[2], p - moved(*row)];
    }
    rows[3] = [0.0, 0.0, 0.0, 1.0];
    if rows.iter().flatten().any(|v| !v.is_finite()) {
        return Err(OperationsError::InvalidInput {
            reason: "rotation pivot is too far from the origin: the placement overflows"
                .to_string(),
        });
    }
    Ok(Mat4(rows))
}

/// How far a matrix meant as a rotation is from being one, when it is not.
///
/// Returns `Some(defect)` when the linear part is *nearly* conformal — its
/// columns are orthogonal and equally long to within `1e-2` (relative) —
/// but not to the rounding [`super::is_similarity`] allows; `defect` is the
/// largest relative departure found. Returns `None` for a similarity, and
/// for a matrix far from any rotation (a deliberate scale or shear) or whose
/// bottom row is not the affine `[0, 0, 0, 1]` (a projection). Used to
/// explain a refusal: a hand-written rotation with `cos`/`sin` rounded to a
/// few digits reads as a slight stretch.
#[must_use]
pub fn near_rotation_defect(matrix: &Mat4) -> Option<f64> {
    const NEAR: f64 = 1e-2;
    let m = &matrix.0;
    let affine = [0.0, 0.0, 0.0, 1.0]
        .iter()
        .zip(m[3])
        .all(|(want, got)| (got - want).abs() <= super::AFFINE_ROW_WOBBLE);
    if !affine || super::is_similarity(matrix) {
        return None;
    }
    let col = |j: usize| Vec3::new(m[0][j], m[1][j], m[2][j]);
    let cols = [col(0), col(1), col(2)];
    let norms = cols.map(Vec3::length);
    if norms.iter().any(|n| !n.is_finite() || *n <= 0.0) {
        return None;
    }
    let mean = (norms[0] + norms[1] + norms[2]) / 3.0;
    let mut defect: f64 = 0.0;
    for n in norms {
        defect = defect.max((n / mean - 1.0).abs());
    }
    for (a, b) in [(0, 1), (1, 2), (2, 0)] {
        defect = defect.max((cols[a].dot(cols[b]) / (norms[a] * norms[b])).abs());
    }
    (defect.is_finite() && defect < NEAR).then_some(defect)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::float_cmp)]
mod tests {
    use super::*;

    fn apply(m: &Mat4, p: Point3) -> Point3 {
        m.mul_point(p)
    }

    fn close(a: Point3, b: Point3) -> bool {
        (a - b).length() < 1e-12 * (1.0 + b.x().abs() + b.y().abs() + b.z().abs())
    }

    #[test]
    fn quarter_turns_are_exact() {
        let m =
            rotation_degrees(Vec3::new(0.0, 0.0, 1.0), 90.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
        assert_eq!(m.0[0], [0.0, -1.0, 0.0, 0.0]);
        assert_eq!(m.0[1], [1.0, 0.0, 0.0, 0.0]);
        assert_eq!(m.0[2], [0.0, 0.0, 1.0, 0.0]);
        for (deg, s, c) in [
            (-90.0, -1.0, 0.0),
            (450.0, 1.0, 0.0),
            (180.0, 0.0, -1.0),
            (-180.0, 0.0, -1.0),
            (-270.0, 1.0, 0.0),
            (-720.0, 0.0, 1.0),
        ] {
            assert_eq!(sin_cos_degrees(deg), (s, c), "{deg}");
        }
        // A negative coordinate axis turns the other way.
        let neg =
            rotation_degrees(Vec3::new(0.0, 0.0, -2.0), 90.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
        assert_eq!(
            apply(&neg, Point3::new(1.0, 0.0, 0.0)),
            Point3::new(0.0, -1.0, 0.0)
        );
    }

    #[test]
    fn right_hand_rule_about_each_axis() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let x = rotation_degrees(Vec3::new(1.0, 0.0, 0.0), 90.0, o).unwrap();
        assert_eq!(
            apply(&x, Point3::new(0.0, 1.0, 0.0)),
            Point3::new(0.0, 0.0, 1.0)
        );
        let y = rotation_degrees(Vec3::new(0.0, 1.0, 0.0), 90.0, o).unwrap();
        assert_eq!(
            apply(&y, Point3::new(0.0, 0.0, 1.0)),
            Point3::new(1.0, 0.0, 0.0)
        );
        let z = rotation_degrees(Vec3::new(0.0, 0.0, 1.0), 90.0, o).unwrap();
        assert_eq!(
            apply(&z, Point3::new(1.0, 0.0, 0.0)),
            Point3::new(0.0, 1.0, 0.0)
        );
    }

    #[test]
    fn every_rotation_is_a_similarity() {
        let pivot = Point3::new(3.0, -7.5, 1e4);
        for axis in [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, -3.0, 0.0),
            Vec3::new(1.0, 1.0, 1.0),
            Vec3::new(0.3, -0.2, 5.0),
            Vec3::new(1e-6, 1.0, 1e-9),
        ] {
            for deg in [
                1e-9, 0.1, 13.0, 20.0, 30.0, 45.0, 60.0, 89.999, 135.0, 271.3, -20.0,
            ] {
                let m = rotation_degrees(axis, deg, pivot).unwrap();
                assert!(super::super::is_similarity(&m), "{axis:?} {deg}");
                assert!(near_rotation_defect(&m).is_none());
                // The pivot stays put; a point on the axis line too.
                assert!(close(apply(&m, pivot), pivot), "{axis:?} {deg}");
                let on_axis = pivot + axis * 2.0;
                assert!(close(apply(&m, on_axis), on_axis), "{axis:?} {deg}");
            }
        }
    }

    #[test]
    fn general_axis_matches_the_closed_form() {
        // 120° about (1, 1, 1) cycles the coordinate axes.
        let m =
            rotation_degrees(Vec3::new(1.0, 1.0, 1.0), 120.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
        assert!(close(
            apply(&m, Point3::new(1.0, 0.0, 0.0)),
            Point3::new(0.0, 1.0, 0.0)
        ));
        assert!(close(
            apply(&m, Point3::new(0.0, 1.0, 0.0)),
            Point3::new(0.0, 0.0, 1.0)
        ));
    }

    #[test]
    fn pivot_offsets_the_rotation() {
        let m =
            rotation_degrees(Vec3::new(0.0, 0.0, 1.0), 180.0, Point3::new(10.0, 0.0, 5.0)).unwrap();
        assert_eq!(
            apply(&m, Point3::new(12.0, 1.0, 0.0)),
            Point3::new(8.0, -1.0, 0.0)
        );
    }

    #[test]
    fn invalid_inputs_are_refused() {
        let o = Point3::new(0.0, 0.0, 0.0);
        assert!(rotation_degrees(Vec3::new(0.0, 0.0, 0.0), 10.0, o).is_err());
        assert!(rotation_degrees(Vec3::new(1.0, 0.0, 0.0), f64::NAN, o).is_err());
        assert!(rotation_degrees(Vec3::new(f64::INFINITY, 0.0, 0.0), 10.0, o).is_err());
        assert!(
            rotation_degrees(
                Vec3::new(1.0, 0.0, 0.0),
                10.0,
                Point3::new(f64::NAN, 0.0, 0.0)
            )
            .is_err()
        );
        // A subnormal axis is the same direction as any other.
        let unit = rotation_degrees(Vec3::new(1.0, 1.0, 0.0), 10.0, o).unwrap();
        let tiny = rotation_degrees(Vec3::new(1e-310, 1e-310, 0.0), 10.0, o).unwrap();
        assert_eq!(tiny.0, unit.0);
        assert!(rotation_degrees(Vec3::new(1e300, 1e-300, 0.0), 10.0, o).is_ok());
        // A pivot whose translation overflows is refused, never infinite.
        let far = Point3::new(1.5e308, 1.5e308, 0.0);
        assert!(rotation_degrees(Vec3::new(0.0, 0.0, 1.0), -45.0, far).is_err());
    }

    #[test]
    fn tiny_angles_stay_tiny() {
        for deg in [-1e-15, 1e-15, -1e-300] {
            let (s, c) = sin_cos_degrees(deg);
            assert!(s.abs() < 1e-15 && (c - 1.0).abs() < 1e-15, "{deg}: {s} {c}");
            assert_eq!(s.signum(), deg.signum(), "{deg}");
        }
    }

    #[test]
    fn rounded_hand_written_rotations_are_near_rotations() {
        // cos/sin of 20° written to 4 digits: a 1e-5 stretch, not a rotation.
        let typed = Mat4([
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 0.9397, -0.342, 60.0],
            [0.0, 0.342, 0.9397, 4.0],
            [0.0, 0.0, 0.0, 1.0],
        ]);
        assert!(!super::super::is_similarity(&typed));
        let defect = near_rotation_defect(&typed).unwrap();
        assert!(defect > 1e-9 && defect < 1e-4, "{defect}");
        // A deliberate stretch or shear is not a near rotation.
        assert!(near_rotation_defect(&Mat4::scale(1.0, 1.0, 1.5)).is_none());
        let shear = Mat4([
            [1.0, 0.2, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ]);
        assert!(near_rotation_defect(&shear).is_none());
        // Nor is a uniform scale or the identity.
        assert!(near_rotation_defect(&Mat4::scale(2.0, 2.0, 2.0)).is_none());
        assert!(near_rotation_defect(&Mat4::identity()).is_none());
        // Nor is a projection, however rotation-like its linear part.
        let mut projective = typed;
        projective.0[3] = [0.0, 0.0, 0.5, 1.0];
        assert!(near_rotation_defect(&projective).is_none());
    }
}
