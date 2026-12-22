//! The stretch round its axis a pointed cone wall covers, and the sections
//! proven to lie off it.
//!
//! Oracles: the wall's own sweep, and 720 points along each section.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;

use super::{EdgeCurve, FaceExtent, Point3, Tolerance, Vec3, face_circumferential_u_gap};
use crate::classifier::pointed_sector_tests::{layouts, pointed_sector};

/// How far `a` lies from `b` round the circle.
fn apart(a: f64, b: f64) -> f64 {
    let turn = (a - b).rem_euclid(TAU);
    turn.min(TAU - turn)
}

#[test]
fn a_pointed_wall_covers_the_angles_its_rim_does() {
    for (from, sweep, arcs, frame) in layouts() {
        let (topo, _, wall) = pointed_sector(from, sweep, arcs, frame);
        let surface = topo.face(wall).unwrap().surface();
        let label = format!("{sweep} from {from} in {arcs}, frame {frame}");
        let gap = face_circumferential_u_gap(&topo, wall, surface).unwrap();
        let (first, last) = gap.unwrap_or_else(|| panic!("{label}: no gap"));
        // The cone's axis points down, so its angles run the other way: the
        // gap opens at the wall's first ruling and closes at its last.
        let angle = |longitude: f64| {
            let p = Point3::new(longitude.cos(), longitude.sin(), 0.0);
            surface.project_point(p).unwrap().0
        };
        assert!(
            apart(first, angle(from)) < 1e-9 && apart(last, angle(from + sweep)) < 1e-9,
            "{label}: {first} to {last}"
        );
    }
}

/// A hole's outline round the ruling at `longitude`, halfway up the wall, as
/// a closed spline, a circle and an ellipse that reach `half` radians to
/// either side.
fn outlines(longitude: f64, half: f64) -> [EdgeCurve; 3] {
    let out = Vec3::new(longitude.cos(), longitude.sin(), 0.0);
    let round = Vec3::new(-longitude.sin(), longitude.cos(), 0.0);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let center = Point3::new(0.0, 0.0, 0.5) + out * 0.5;
    let radius = 0.5 * half.sin();
    let circle = Circle3D::new(center, out, radius).unwrap();
    let ellipse = Ellipse3D::new_with_ref(center, out, radius, 0.5 * radius, round).unwrap();
    // A square of poles inside the circle's.
    let corners = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)];
    let poles = corners.map(|(x, z)| center + round * (radius * x) + up * (radius * z));
    let knots = vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0];
    let spline = NurbsCurve::new(2, knots, poles.to_vec(), vec![1.0; 5]).unwrap();
    [
        EdgeCurve::NurbsCurve(spline),
        EdgeCurve::Circle(circle),
        EdgeCurve::Ellipse(ellipse),
    ]
}

#[test]
fn only_a_section_off_the_wall_is_clear_of_it() {
    let tol = Tolerance::default();
    let (mut clear, mut kept) = (0, 0);
    for (from, sweep, arcs, frame) in layouts() {
        let (topo, _, wall) = pointed_sector(from, sweep, arcs, frame);
        let surface = topo.face(wall).unwrap().surface().clone();
        let extent = FaceExtent::new(&topo, wall, &surface, Some((0.0, 1.5)), tol);
        let extent = extent.unwrap().unwrap();
        for i in 0..24 {
            for half in [0.02, 0.3, 1.2] {
                let along = TAU * f64::from(i) / 24.0;
                for curve in outlines(from + along, half) {
                    let label = format!(
                        "{sweep} from {from}, frame {frame}: {} at {along}, {half} wide",
                        curve.type_tag()
                    );
                    let start = Point3::new(0.0, 0.0, 0.0);
                    let (t0, t1) = match &curve {
                        EdgeCurve::NurbsCurve(n) => n.domain(),
                        EdgeCurve::Line
                        | EdgeCurve::Circle(_)
                        | EdgeCurve::Ellipse(_)
                        | EdgeCurve::Hyperbola(_)
                        | EdgeCurve::Parabola(_) => (0.0, TAU),
                    };
                    let on = (0..720).any(|k| {
                        let t = f64::from(k).mul_add((t1 - t0) / 720.0, t0);
                        let p = curve.evaluate_with_endpoints(t, start, start);
                        (p.y().atan2(p.x()) - from).rem_euclid(TAU) < sweep
                    });
                    let proven = extent.clear_round_the_axis(&curve, tol);
                    assert!(!(on && proven), "{label}: dropped");
                    // A narrow one half a degree off the wall is proven.
                    let gap = (sweep + half + 0.01, TAU - half - 0.01);
                    if half < 1.0 && along > gap.0 && along < gap.1 {
                        assert!(proven, "{label}: kept");
                    }
                    clear += u32::from(proven);
                    kept += u32::from(!proven);
                }
            }
        }
    }
    assert!(clear > 1000 && kept > 1000, "{clear} clear, {kept} kept");
}
