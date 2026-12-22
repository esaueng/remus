//! The stretch round its axis a pointed cone wall covers, and the sections
//! proven to lie off it.
//!
//! Oracles: the wall's own sweep, and 720 points along each section.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;

use super::{EdgeCurve, FaceExtent, Point3, Tolerance, Vec3, face_circumferential_u_gap};
use remus_topology::edge::Edge;
use remus_topology::face::Face;
use remus_topology::wire::{OrientedEdge, Wire};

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
                    let proven = extent.clear_round_the_axis(&topo, wall, &curve, tol);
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

/// A rim that runs round half a turn in the first thousandth of its parameter
/// hides that half between two samples, so the stretch the wall seems to leave
/// free holds wall. A section there is never read as clear of it. The same rim
/// run evenly, as a partial revolve writes it, clears what the circle does.
#[test]
fn a_spline_rim_clears_only_what_it_leaves_free() {
    let tol = Tolerance::default();
    let sweep = 0.75 * TAU;
    let (mut topo, _, wall) = pointed_sector(0.0, sweep, 1, 0.0);
    let data = topo.face(wall).unwrap().clone();
    let edges = topo.wire(data.outer_wire()).unwrap().edges().to_vec();
    let corner = std::f64::consts::FRAC_1_SQRT_2;
    let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let poles = vec![
        at(1.0, 0.0),
        at(1.0, 1.0),
        at(0.0, 1.0),
        at(-1.0, 1.0),
        at(-1.0, 0.0),
        at(-1.0, -1.0),
        at(0.0, -1.0),
    ];
    let weights = vec![1.0, corner, 1.0, corner, 1.0, corner, 1.0];
    let surface = data.surface().clone();
    let mut splined = |[a, b]: [f64; 2]| {
        let knots = vec![0.0, 0.0, 0.0, a, a, b, b, 1.0, 1.0, 1.0];
        let rim = NurbsCurve::new(2, knots, poles.clone(), weights.clone()).unwrap();
        let uses = edges
            .iter()
            .map(|oe| {
                let edge = topo.edge(oe.edge()).unwrap().clone();
                if matches!(edge.curve(), EdgeCurve::Line) {
                    return *oe;
                }
                let curve = EdgeCurve::NurbsCurve(rim.clone());
                let mut spline = Edge::new(edge.start(), edge.end(), curve);
                spline.set_trim(Some((0.0, 1.0)));
                OrientedEdge::new(topo.add_edge(spline), oe.is_forward())
            })
            .collect();
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        topo.add_face(Face::new(wire, vec![], surface.clone()))
    };
    let even = splined([1.0 / 3.0, 2.0 / 3.0]);
    let uneven = splined([5e-4, 1e-3]);
    // The ruling at a quarter turn lies in the half the samples miss, the one
    // at seven eighths in the quarter the cone has lost.
    for (face, along, clear) in [
        (wall, 0.25, false),
        (wall, 0.875, true),
        (even, 0.25, false),
        (even, 0.875, true),
        (uneven, 0.25, false),
        (uneven, 0.875, false),
    ] {
        let extent = FaceExtent::new(&topo, face, &surface, Some((0.0, 1.5)), tol);
        let extent = extent.unwrap().unwrap();
        for curve in outlines(along * TAU, 0.1) {
            let proven = extent.clear_round_the_axis(&topo, face, &curve, tol);
            assert_eq!(proven, clear, "{} at {along}", curve.type_tag());
        }
    }
}
