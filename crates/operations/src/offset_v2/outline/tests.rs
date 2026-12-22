//! The planar growth engine against areas and turned volumes with a closed
//! form, and the configurations it must refuse.
#![allow(clippy::unwrap_used)]

use super::*;

fn polygon(points: &[(f64, f64)]) -> Chain {
    let at = |i: usize| {
        let (x, y) = points[i % points.len()];
        Point2::new(x, y)
    };
    Chain {
        pieces: (0..points.len())
            .map(|i| Piece::Line {
                a: at(i),
                b: at(i + 1),
            })
            .collect(),
        closed: true,
    }
}

fn hole(x: f64, y: f64, radius: f64) -> Chain {
    Chain {
        pieces: vec![Piece::arc(Point2::new(x, y), radius, 0.0, -TAU)],
        closed: true,
    }
}

fn grown_area(chains: &[Chain], d: f64) -> f64 {
    let grown = grow(chains, d, false).unwrap();
    grown.iter().map(|g| area(&g.chain.pieces)).sum()
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-11 * b.abs(), "{a} vs {b}");
}

#[test]
fn a_square_grows_by_its_steiner_area() {
    let square = polygon(&[(0.0, 0.0), (3.0, 0.0), (3.0, 3.0), (0.0, 3.0)]);
    for d in [1e-3, 0.7, 40.0] {
        close(
            grown_area(std::slice::from_ref(&square), d),
            9.0 + 12.0 * d + PI * d * d,
        );
    }
    let grown = grow(&[square], 0.7, false).unwrap();
    assert_eq!(grown.len(), 1);
    assert_eq!(grown[0].chain.pieces.len(), 8);
}

#[test]
fn a_hole_narrows_and_then_is_gone() {
    let square = || polygon(&[(0.0, 0.0), (6.0, 0.0), (6.0, 6.0), (0.0, 6.0)]);
    let full = |d: f64| 36.0 + 24.0 * d + PI * d * d;
    let region = [square(), hole(2.0, 3.0, 1.0)];
    close(
        grown_area(&region, 0.6),
        full(0.6) - PI * (1.0_f64 - 0.6).powi(2),
    );
    close(grown_area(&region, 1.4), full(1.4));
    assert!(grow(&region, 1.0 + 1e-5, false).is_err());
    assert!(grow(&region, 1.0 - 1e-5, false).is_err());
}

#[test]
fn a_notch_is_bridged_by_the_arcs_at_its_mouth() {
    // A notch 1 wide and 2 deep in the top of a 5 x 3 block.
    let notched = polygon(&[
        (0.0, 0.0),
        (5.0, 0.0),
        (5.0, 3.0),
        (3.0, 3.0),
        (3.0, 1.0),
        (2.0, 1.0),
        (2.0, 3.0),
        (0.0, 3.0),
    ]);
    let d: f64 = 0.8;
    // Over the mouth the outline is two arcs meeting on the notch's middle.
    let (half, up) = (0.5, (d * d - 0.25_f64).sqrt());
    let under = 0.5 * (half * up + d * d * (half / d).asin());
    let expected = 15.0 + 16.0 * d + PI * d * d - (d - 2.0 * under);
    close(grown_area(std::slice::from_ref(&notched), d), expected);
    // The walls just touching, from either side.
    for d in [0.5 - 1e-8, 0.5, 0.5 + 1e-8] {
        assert!(grow(std::slice::from_ref(&notched), d, false).is_err());
    }
}

#[test]
fn a_section_is_cut_at_the_axis() {
    // A ball of radius 2 from a needle's end cap: half a disc about (0, 0).
    let half = Chain {
        pieces: vec![Piece::arc(Point2::new(0.0, 0.0), 1.0, -FRAC_PI_2, PI)],
        closed: false,
    };
    let grown = grow(&[half], 1.0, true).unwrap();
    assert_eq!(grown.len(), 1);
    assert!(!grown[0].chain.closed);
    close(turned_volume(&grown[0].chain.pieces), 32.0 / 3.0 * PI);
}

#[test]
fn joints_are_smooth_turned_or_refused() {
    let along = |a: f64| Vec2::new(a.cos(), a.sin());
    assert_eq!(joint(along(0.0), along(1e-9), 1.0), Ok(Joint::Smooth));
    assert!(joint(along(0.0), along(1e-7), 1.0).is_err());
    assert!(joint(along(0.0), along(PI), 1.0).is_err());
    assert!(
        matches!(joint(along(0.0), along(0.3), 1.0), Ok(Joint::Convex(t)) if (t - 0.3).abs() < 1e-12)
    );
    assert!(
        matches!(joint(along(0.3), along(0.0), 1.0), Ok(Joint::Reflex(t)) if (t - 0.3).abs() < 1e-12)
    );
}
