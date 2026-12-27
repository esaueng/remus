//! Rows along the straight direction of a spline wall between two rims in the
//! sparse display mesh (see `rows_between_level_rims`), and chart points read
//! off a pcurve that runs on past the carrier.

use remus_math::curves2d::{Curve2D, Line2D};
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point2, Point3, Vec2};
use remus_topology::face::FaceSurface;
use remus_topology::pcurve::PCurve;

use super::super::nonplanar::{project_via_pcurve, rows_between_level_rims};

/// A wall ruled between a quarter circle of radius 5 at the bottom and the
/// same turned by `twist` 40 above it; `u` runs around, `v` along.
fn wall(twist: f64) -> NurbsSurface {
    wall_up_to([(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)], twist)
}

/// The same up to the curve with the poles `top`, before it is turned.
fn wall_up_to(top: [(f64, f64); 3], twist: f64) -> NurbsSurface {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let row = |(bottom, top): ((f64, f64), (f64, f64))| {
        [(bottom, 0.0, 0.0), (top, twist, 40.0)]
            .map(|((x, y), turn, z): ((f64, f64), f64, f64)| {
                let (s, c) = turn.sin_cos();
                Point3::new(5.0 * (x * c - y * s), 5.0 * (x * s + y * c), z)
            })
            .to_vec()
    };
    NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
            .into_iter()
            .zip(top)
            .map(row)
            .collect(),
        [1.0, half, 1.0].map(|w| vec![w; 2]).to_vec(),
    )
    .unwrap()
}

fn rows(surface: &NurbsSurface, boundary: &[(f64, f64)]) -> (usize, usize) {
    rows_between_level_rims(
        &FaceSurface::Nurbs(surface.clone()),
        boundary,
        ((0.0, 1.0), (0.0, 1.0)),
        (40, 200),
        0.01,
        0.12,
    )
}

#[test]
fn a_straight_wall_between_its_rims_takes_few_rows_and_a_twisted_one_more() {
    let rims = [(0.0, 0.0), (0.5, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    assert_eq!(rows(&wall(0.0), &rims), (40, 8));
    let (around, along) = rows(&wall(2.0), &rims);
    assert_eq!(around, 40);
    assert!((9..=200).contains(&along), "{along} rows on a twisted wall");
    // A boundary that comes part of the way along keeps every row.
    let notched = [(0.0, 0.0), (1.0, 0.0), (1.0, 0.6), (0.4, 0.6), (0.0, 1.0)];
    assert_eq!(rows(&wall(0.0), &notched), (40, 200));
}

/// The chord across from an arc is sampled at its ends alone, and each end is
/// joined to half the columns of the first row: eight rows leave those fans
/// past the deflection. Sampled as closely as the arc it needs no more.
#[test]
fn a_rim_with_few_samples_gets_the_rows_that_hold_its_fans() {
    let to_chord = wall_up_to([(1.0, 0.0), (0.5, 0.5), (0.0, 1.0)], 0.0);
    let arc = (0..=40).map(|i| (f64::from(i) / 40.0, 0.0));
    let ends: Vec<_> = arc.clone().chain([(1.0, 1.0), (0.0, 1.0)]).collect();
    assert_eq!(rows(&to_chord, &ends), (40, 32));
    let close: Vec<_> = arc
        .clone()
        .chain(arc.map(|(across, _)| (1.0 - across, 1.0)))
        .collect();
    assert_eq!(rows(&to_chord, &close), (40, 8));
}

#[test]
fn a_pcurve_past_the_carrier_is_read_on_its_side() {
    let surface = wall(0.0);
    // Along the right side of the carrier, from well below it to well above.
    let line = Line2D::new(Point2::new(1.0, 0.0), Vec2::new(0.0, 1.0)).unwrap();
    let pcurve = PCurve::new(Curve2D::Line(line), -2.0, 3.0);
    let carrier = FaceSurface::Nurbs(surface.clone());
    for (v, within) in [(0.0, 0.0), (1.0, 0.0)] {
        let (at_u, at_v) = project_via_pcurve(&pcurve, surface.evaluate(1.0, v), &carrier).unwrap();
        assert!(
            (at_u - 1.0).abs() <= 1e-12 && (at_v - v).abs() <= within,
            "({at_u}, {at_v})"
        );
    }
}
