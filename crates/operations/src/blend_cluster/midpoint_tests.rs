//! Oracles for [`super::arc_midpoint`]: the side of a sharp circle a band
//! spans is voted on only by samples whose angle is decided (#2167,
//! re-check 7 finding 3).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::vec::{Point3, Vec3};

use super::arc_midpoint;
use super::sharp::Section;

fn unit_circle() -> Section {
    Section::Circle {
        center: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius: 1.0,
    }
}

/// Two samples a hair off the axis and one on the quarter arc from
/// `(1, 0, 0)` to `(0, 1, 0)`. `atan2` reads the axis samples at `π`, on
/// the long arc, and outvoted the one decided sample; they lie within the
/// rounding of the axis and no longer vote, so the quarter arc's middle is
/// returned.
#[test]
fn samples_on_the_axis_do_not_vote() {
    let samples = [
        Point3::new(-1e-16, 0.0, 1.0),
        Point3::new(-1e-16, 0.0, 2.0),
        Point3::new(0.6, 0.8, 0.0),
    ];
    let middle = arc_midpoint(
        unit_circle(),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        &samples,
        0.0,
    )
    .unwrap();
    let half = std::f64::consts::FRAC_1_SQRT_2;
    assert!(
        (middle - Point3::new(half, half, 0.0)).length() <= 1e-12,
        "{middle:?}"
    );
}

/// The long arc is still chosen when its decided samples outnumber the
/// short arc's.
#[test]
fn decided_samples_choose_the_long_arc() {
    let samples = [
        Point3::new(-1.0, 0.0, 0.5),
        Point3::new(0.0, -1.0, 0.5),
        Point3::new(0.6, 0.8, 0.5),
    ];
    let middle = arc_midpoint(
        unit_circle(),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        &samples,
        0.0,
    )
    .unwrap();
    let half = std::f64::consts::FRAC_1_SQRT_2;
    assert!(
        (middle - Point3::new(-half, -half, 0.0)).length() <= 1e-12,
        "{middle:?}"
    );
}

/// Samples only on the axis or at the arc's ends decide nothing: refused,
/// never guessed.
#[test]
fn undecided_samples_are_refused() {
    let samples = [
        Point3::new(-1e-16, 0.0, 1.0),
        Point3::new(1.0, 1e-9, 0.0),
        Point3::new(1e-9, 1.0, 0.0),
    ];
    assert!(
        arc_midpoint(
            unit_circle(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            &samples,
            0.0,
        )
        .is_err()
    );
}

/// A larger carried section error widens the margin: a sample `1e-6` past
/// an end decides with an exact section and not with one carried `1e-5`
/// off.
#[test]
fn the_margin_carries_the_section_error() {
    let samples = [Point3::new(1.0, -1e-6, 0.0)];
    let ends = (Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
    assert!(arc_midpoint(unit_circle(), ends.0, ends.1, &samples, 0.0).is_ok());
    assert!(arc_midpoint(unit_circle(), ends.0, ends.1, &samples, 1e-5).is_err());
}
