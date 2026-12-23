//! The stretch round its axis a pointed cone wall covers, and the sections
//! proven to lie off it.
//!
//! Oracles: the wall's own sweep, and 720 points along each section.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;

use super::{
    EdgeCurve, FaceExtent, FaceId, FaceSurface, Point3, Tolerance, Topology, Vec3,
    face_circumferential_u_gap,
};
use remus_math::surfaces::ConicalSurface;
use remus_topology::edge::Edge;
use remus_topology::face::Face;
use remus_topology::vertex::Vertex;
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
                    let proven =
                        extent.clear_round_the_axis(&topo, wall, (&curve, [start; 2]), tol);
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

/// `wall` with its one rim arc drawn as `rim` over `trim`.
fn with_spline_rim(
    topo: &mut Topology,
    wall: FaceId,
    rim: &NurbsCurve,
    trim: (f64, f64),
) -> FaceId {
    let data = topo.face(wall).unwrap().clone();
    let edges = topo.wire(data.outer_wire()).unwrap().edges().to_vec();
    let uses = edges
        .iter()
        .map(|oe| {
            let edge = topo.edge(oe.edge()).unwrap().clone();
            if matches!(edge.curve(), EdgeCurve::Line) {
                return *oe;
            }
            let curve = EdgeCurve::NurbsCurve(rim.clone());
            let mut spline = Edge::new(edge.start(), edge.end(), curve);
            spline.set_trim(Some(trim));
            OrientedEdge::new(topo.add_edge(spline), oe.is_forward())
        })
        .collect();
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    topo.add_face(Face::new(wire, vec![], data.surface().clone()))
}

/// The unit circle in quarters from longitude 0, its spans between `inner`.
fn quarters(count: usize, inner: &[f64]) -> NurbsCurve {
    let ring = [
        (1, 0),
        (1, 1),
        (0, 1),
        (-1, 1),
        (-1, 0),
        (-1, -1),
        (0, -1),
        (1, -1),
    ];
    let poles = (0..=2 * count)
        .map(|i| {
            let (x, y) = ring[i % 8];
            Point3::new(f64::from(x), f64::from(y), 0.0)
        })
        .collect();
    let weights = (0..=2 * count)
        .map(|i| [1.0, std::f64::consts::FRAC_1_SQRT_2][i % 2])
        .collect();
    let mut knots = vec![0.0; 3];
    knots.extend(inner.iter().flat_map(|&u| [u, u]));
    knots.extend([1.0; 3]);
    NurbsCurve::new(2, knots, poles, weights).unwrap()
}

/// Whether outlines at `along` turns are proven clear of `face`.
fn proven(topo: &Topology, face: FaceId, along: f64) -> [bool; 3] {
    let tol = Tolerance::default();
    let surface = topo.face(face).unwrap().surface();
    let extent = FaceExtent::new(topo, face, surface, Some((0.0, 1.5)), tol);
    let extent = extent.unwrap().unwrap();
    let ends = [Point3::new(0.0, 0.0, 0.0); 2];
    outlines(along * TAU, 0.1)
        .map(|curve| extent.clear_round_the_axis(topo, face, (&curve, ends), tol))
}

/// A ruling off the wall shares the apex with it and nothing else. One on the
/// wall, on a side of it or within a thousandth of a radian of one is kept.
#[test]
fn a_ruling_off_the_wall_is_clear_of_it() {
    let tol = Tolerance::default();
    for (from, sweep, arcs, frame) in layouts() {
        let (topo, _, wall) = pointed_sector(from, sweep, arcs, frame);
        let surface = topo.face(wall).unwrap().surface().clone();
        let extent = FaceExtent::new(&topo, wall, &surface, Some((0.0, 1.5)), tol);
        let extent = extent.unwrap().unwrap();
        let apex = Point3::new(0.0, 0.0, 1.0);
        for i in 0..240 {
            let along = TAU * f64::from(i) / 240.0;
            for off in [0.0, 5e-4, -5e-4] {
                for at in [along + off, off, sweep + off] {
                    let rim = Point3::new((from + at).cos(), (from + at).sin(), 0.0);
                    let middle = apex + (rim - apex) * 0.5;
                    let at = at.rem_euclid(TAU);
                    let clear = at > sweep + 2e-3 && at < TAU - 2e-3;
                    let kept = at < sweep + 9e-4 || at > TAU - 9e-4;
                    for ends in [[apex, rim], [rim, apex], [middle, rim], [apex, middle]] {
                        let section = (&EdgeCurve::Line, ends);
                        let proven = extent.clear_round_the_axis(&topo, wall, section, tol);
                        let label = format!("{sweep} from {from}, frame {frame}: at {at}");
                        assert!(!(proven && kept), "{label}: dropped");
                        assert!(proven || !clear, "{label}: kept");
                    }
                }
            }
        }
    }
}

/// A rim that runs round half a turn in the first thousandth of its parameter
/// hides that half between two samples. It clears what the circle does all the
/// same, as does one run evenly, and the hidden half is never proven free.
#[test]
fn a_spline_rim_clears_only_what_it_leaves_free() {
    let (mut topo, _, wall) = pointed_sector(0.0, 0.75 * TAU, 1, 0.0);
    let mut splined = |inner| with_spline_rim(&mut topo, wall, &quarters(3, inner), (0.0, 1.0));
    let even = splined(&[1.0 / 3.0, 2.0 / 3.0]);
    let uneven = splined(&[5e-4, 1e-3]);
    // The ruling at a quarter turn lies in the half the samples miss, the one
    // at seven eighths in the quarter the cone has lost.
    for (face, along, clear) in [
        (wall, 0.25, false),
        (wall, 0.875, true),
        (even, 0.25, false),
        (even, 0.875, true),
        (uneven, 0.25, false),
        (uneven, 0.875, true),
    ] {
        assert_eq!(proven(&topo, face, along), [clear; 3], "at {along}");
    }
    let surface = topo.face(uneven).unwrap().surface();
    // The cone's axis points down, so its angles run the other way.
    let angle = |longitude: f64| {
        let p = Point3::new(longitude.cos(), longitude.sin(), 0.0);
        surface.project_point(p).unwrap().0
    };
    for (from, to, free) in [(0.5, 0.0, false), (1.0, 0.75, true)] {
        let gap = (angle(from * TAU), angle(to * TAU));
        let got = super::edges_leave_gap_free(&topo, uneven, surface, gap);
        assert_eq!(got, free, "from {from} back to {to}");
    }
}

/// A rim may be a stretch of a longer spline, a whole circle's: what the trim
/// leaves out is no part of the wall, wherever it ends in a span.
#[test]
fn a_trimmed_spline_rim_is_read_over_its_trim() {
    let whole = quarters(4, &[0.25, 0.5, 0.75]);
    for end in [0.2, 0.25, 0.375, 0.5, 0.6, 0.75, 0.8] {
        let last = whole.evaluate(end);
        let sweep = last.y().atan2(last.x()).rem_euclid(TAU);
        let (mut topo, _, wall) = pointed_sector(0.0, sweep, 1, 0.0);
        let trimmed = with_spline_rim(&mut topo, wall, &whole, (0.0, end));
        for i in 0..40 {
            let along = f64::from(i) / 40.0;
            let got = proven(&topo, trimmed, along);
            assert_eq!(got, proven(&topo, wall, along), "to {end}, at {along}");
            if along * TAU > sweep + 0.12 && along * TAU < TAU - 0.12 {
                assert_eq!(got, [true; 3], "to {end}, at {along}: kept");
            }
        }
    }
}

/// A rim is a circle whatever its weights share as a factor, and the wall is
/// read alike. A factor so small that the weights are whole numbers of the
/// smallest `f64` rounds the poles the trim is cut out by: they no longer hold
/// the rim, and nothing is proven. A rim that runs round half a turn between
/// two samples is read like any other.
#[test]
fn weights_too_small_to_blend_prove_nothing() {
    // The circle in arcs between Pythagorean points, its weights whole.
    let poles = [
        (1.0, 0.0),
        (1.0, 4.0 / 3.0),
        (-7.0 / 25.0, 24.0 / 25.0),
        (-1.0, 3.0 / 4.0),
        (-1.0, 0.0),
        (-1.0, -4.0 / 3.0),
        (7.0 / 25.0, -24.0 / 25.0),
        (1.0, -3.0 / 4.0),
        (1.0, 0.0),
    ]
    .map(|(x, y)| Point3::new(x, y, 0.0));
    let (even, uneven) = ([0.25, 0.5, 0.75], [5e-4, 1e-3, 0.9]);
    let mut clear = 0;
    for (factor, inner, blends) in [
        (1.0, even, true),
        (2_f64.powi(300), even, true),
        (2_f64.powi(-300), even, true),
        (f64::from_bits(16), even, false),
        (f64::from_bits(1), even, false),
        (1.0, uneven, true),
        (f64::from_bits(1), uneven, false),
    ] {
        let weights = [5.0, 3.0, 5.0, 4.0, 5.0, 3.0, 5.0, 4.0, 5.0].map(|w| w * factor);
        let mut knots = vec![0.0; 3];
        knots.extend(inner.iter().flat_map(|&u| [u, u]));
        knots.extend([1.0; 3]);
        let rim = NurbsCurve::new(2, knots, poles.to_vec(), weights.to_vec()).unwrap();
        let last = rim.evaluate(0.7);
        let sweep = last.y().atan2(last.x()).rem_euclid(TAU);
        let (mut topo, _, wall) = pointed_sector(0.0, sweep, 1, 0.0);
        let trimmed = with_spline_rim(&mut topo, wall, &rim, (0.0, 0.7));
        for i in 0..40 {
            let along = f64::from(i) / 40.0;
            let got = proven(&topo, trimmed, along);
            let want = if blends {
                proven(&topo, wall, along)
            } else {
                [false; 3]
            };
            assert_eq!(got, want, "weights times {factor:e}, {inner:?}, at {along}");
            clear += u32::from(got[0]);
        }
    }
    assert!(clear > 0);
}

/// The start of a trim may stand by the end of a long span whose weights fall
/// off along it. The blend that cuts it there rounds the light end's weight
/// away or keeps it, and the start moves up to a quarter turn. A wall is
/// clear of nothing where that is in doubt, and read as ever where it is not.
#[test]
fn weights_that_differ_too_much_to_blend_prove_nothing() {
    use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4, FRAC_PI_8, SQRT_2};
    let q = FRAC_1_SQRT_2;
    let poles = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (SQRT_2 - 1.0, -1.0),
        (q, -q),
    ]
    .map(|(x, y)| Point3::new(x, y, 0.0));
    let step = 2_f64.powi(-48);
    let trim = (-step, 63.0 * step);
    let mut clear = 0;
    for (spread, blends) in [(1.0, true), (1e3, true), (1e16, false), (1e40, false)] {
        let mut knots = vec![-128.0; 3];
        knots.extend([0.0, 21.0 * step, 42.0 * step].iter().flat_map(|&u| [u, u]));
        knots.extend([trim.1; 3]);
        let mut weights = vec![spread, q];
        weights.extend([1.0, q, 1.0, q, 1.0, FRAC_PI_8.cos(), 1.0].map(|w| w / spread));
        let rim = NurbsCurve::new(2, knots, poles.to_vec(), weights).unwrap();
        for i in 0..64 {
            let on = rim.evaluate(-128.0 + 2.0 * f64::from(i)) - Point3::new(0.0, 0.0, 0.0);
            assert!((on.length() - 1.0).abs() < 1e-12, "no circle at {spread:e}");
        }
        let first = rim.evaluate(trim.0);
        let from = first.y().atan2(first.x());
        let (mut topo, _, wall) = pointed_sector(from, 7.0 * FRAC_PI_4 - from, 1, 0.0);
        let trimmed = with_spline_rim(&mut topo, wall, &rim, trim);
        for i in 0..40 {
            let along = f64::from(i) / 40.0;
            let got = proven(&topo, trimmed, along);
            let want = if blends {
                proven(&topo, wall, along)
            } else {
                [false; 3]
            };
            assert_eq!(got, want, "spread {spread:e}, at {along}");
            clear += u32::from(got[0]);
        }
    }
    assert!(clear > 0);
}

/// The end of a rim may run through a third of a turn between knots closer
/// than any cutoff on their distance. Cutting the rim to its trim has to blend
/// there too, or the rim seems to end where that stretch begins and the wall
/// to be clear of what covers it.
#[test]
fn a_rim_that_ends_between_close_knots_is_read_to_its_end() {
    // Two turns of twice the arc tangent of 2, the first even in its
    // parameter and the second in the square of it, as poles of degree 4.
    let turn = 2.0 * 2_f64.atan();
    let pole = |start: f64, weight: f64, (s, squared): (f64, f64)| {
        let (x, y) = (1.0 - squared, 2.0 * s);
        let (sin, cos) = start.sin_cos();
        let turned = [x * cos - y * sin, x * sin + y * cos, 1.0 + squared];
        turned.map(|along| along * weight)
    };
    let squares = [0.0, 0.0, 1.0 / 6.0, 0.5, 1.0];
    let lines = [0.0, 0.25, 0.5, 0.75, 1.0].iter().zip(squares);
    let first = lines.map(|(y, yy)| pole(0.0, 1.0, (2.0 * y, 4.0 * yy)));
    // The second reaches 2 in the middle of its stretch, where the trim ends.
    let fourths = [0.0, 0.0, 0.0, 0.0, 1.0];
    let second = squares.iter().zip(fourths);
    let second = second.map(|(yy, y4)| pole(turn, 5.0, (8.0 * yy, 64.0 * y4)));
    let second: Vec<_> = second.collect();
    let halved = second.windows(2).map(|pair| {
        let middle = |i: usize| f64::midpoint(pair[0][i], pair[1][i]);
        [middle(0), middle(1), middle(2)]
    });
    // The rim rests between the two, so its samples reach the end of the
    // first, and again past the trim.
    let rest = [second[0]; 4];
    let poles = first.chain(rest).chain(halved).chain([second[4]; 5]);
    let poles: Vec<_> = poles.collect();
    let weights: Vec<_> = poles.iter().map(|p| p[2]).collect();
    let poles = poles.iter().map(|p| [p[0] / p[2], p[1] / p[2]]);
    let poles: Vec<_> = poles.map(|[x, y]| Point3::new(x, y, 0.0)).collect();
    let sweep = 2.0 * turn;
    let end = Point3::new(sweep.cos(), sweep.sin(), 0.0);
    let mut clear = 0;
    for h in [0.5, 1e-3, 1e-14, 2_f64.powi(-52), 1e-20] {
        let mut knots = vec![-1.0; 5];
        knots.extend([-0.75, -0.75, -0.75, -0.75, -h, -h, -h, -h]);
        knots.extend([0.0, h, h, h, h, 1.0, 1.0, 1.0, 1.0, 1.0]);
        let rim = NurbsCurve::new(4, knots, poles.clone(), weights.clone()).unwrap();
        for t in [-1.0, -0.8, -h, -0.7 * h, -0.2 * h, 0.0] {
            let on = rim.evaluate(t) - Point3::new(0.0, 0.0, 0.0);
            assert!((on.length() - 1.0).abs() < 1e-12, "{h:e}: off at {t:e}");
        }
        assert!((rim.evaluate(0.0) - end).length() < 1e-12);
        let (mut topo, _, wall) = pointed_sector(0.0, sweep, 1, 0.0);
        let trimmed = with_spline_rim(&mut topo, wall, &rim, (-1.0, 0.0));
        for i in 0..40 {
            let along = f64::from(i) / 40.0;
            let got = proven(&topo, trimmed, along);
            if along * TAU < sweep {
                assert_eq!(got, [false; 3], "{h:e}: dropped at {along}");
            }
            clear += u32::from(got[0]);
        }
    }
    assert!(clear > 0);
}

/// A knot interval longer than the largest number has no shares, so a rim cut
/// inside one is cut anywhere. It proves nothing. Nor does a rim whose knots
/// step back, which a spline's may by a few units of rounding: an interval
/// inside then outruns the whole, and a blend leaves its poles.
#[test]
fn knots_out_of_range_or_order_prove_nothing() {
    let quarter = 0.25 * TAU;
    let whole = quarters(3, &[1.0 / 3.0, 2.0 / 3.0]);
    let half = f64::MAX / 2.0;
    for (reach, back, proves) in [
        (1.0, 0, true),
        (1e99, 0, true),
        (1.0, 2, false),
        (half, 2, false),
        (1.7e308, 0, false),
    ] {
        let far = |t: f64| (2.0 * t - 1.0) * reach;
        let mut knots: Vec<f64> = whole.knots().iter().map(|&k| far(k)).collect();
        // The knot before the last ones, `back` units past them.
        let before = knots.iter().rposition(|&k| k < reach).unwrap();
        if back > 0 {
            knots[before] = f64::from_bits(reach.to_bits() + back);
        }
        let (poles, weights) = (whole.control_points(), whole.weights());
        let rim = NurbsCurve::new(2, knots, poles.to_vec(), weights.to_vec()).unwrap();
        for trim in [(0.0, 1.0), (0.1, 1.0), (0.0, 0.9), (0.45, 0.55)] {
            let (mut topo, _, wall) = pointed_sector(0.0, 3.0 * quarter, 1, 0.0);
            let trim = (far(trim.0), far(trim.1));
            let trimmed = with_spline_rim(&mut topo, wall, &rim, trim);
            let surface = topo.face(trimmed).unwrap().surface();
            // The cone's axis points down, so its angles run the other way.
            let gap = [TAU, 3.0 * quarter].map(|longitude| {
                let p = Point3::new(longitude.cos(), longitude.sin(), 0.0);
                surface.project_point(p).unwrap().0
            });
            let free = super::edges_leave_gap_free(&topo, trimmed, surface, (gap[0], gap[1]));
            assert_eq!(free, proves, "{reach:e}, {back} back, trimmed to {trim:?}");
        }
    }
}

/// So far out that the coordinates are whole numbers, a wall of radius 5
/// that runs all the way round has samples at a few angles only. The gap they
/// seem to leave holds wall, so nothing is clear of it.
#[test]
fn rounded_samples_leave_no_gap() {
    let tol = Tolerance::default();
    let mut gaps = 0;
    for far in [1e6, 2_f64.powi(48), 2_f64.powi(50), 2_f64.powi(52)] {
        let mut topo = Topology::new();
        let base = Point3::new(far, 0.0, 0.0);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let circle = Circle3D::new(base, up, 5.0).unwrap();
        let foot = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let tip = base + up * 5.0;
        let apex = topo.add_vertex(Vertex::new(tip, 1e-7));
        let mut rim = Edge::new(foot, foot, EdgeCurve::Circle(circle));
        rim.set_trim(Some((0.0, TAU)));
        let rim = topo.add_edge(rim);
        let seam = topo.add_edge(Edge::new(foot, apex, EdgeCurve::Line));
        let uses = [(rim, true), (seam, true), (seam, false)];
        let uses = uses.map(|(edge, on)| OrientedEdge::new(edge, on));
        let wire = topo.add_wire(Wire::new(uses.to_vec(), true).unwrap());
        let cone = ConicalSurface::new(tip, -up, std::f64::consts::FRAC_PI_4).unwrap();
        let surface = FaceSurface::Cone(cone);
        let wall = topo.add_face(Face::new(wire, vec![], surface.clone()));
        gaps += u32::from(
            face_circumferential_u_gap(&topo, wall, &surface)
                .unwrap()
                .is_some(),
        );
        let extent = FaceExtent::new(&topo, wall, &surface, Some((0.0, 8.0)), tol);
        let extent = extent.unwrap().unwrap();
        for i in 0..360 {
            let turn = f64::from(i).to_radians();
            let out = Vec3::new(turn.cos(), turn.sin(), 0.0);
            let hole = Circle3D::new(base + up * 2.5 + out * 2.5, out, 0.05).unwrap();
            let hole = EdgeCurve::Circle(hole);
            let proven = extent.clear_round_the_axis(&topo, wall, (&hole, [tip; 2]), tol);
            assert!(!proven, "{far:e} out, at {i} degrees: dropped");
        }
    }
    assert!(gaps > 0, "no placement leaves a seeming gap");
}

/// The least and greatest height of 720 points along `curve`.
fn heights(curve: &EdgeCurve) -> (f64, f64) {
    let start = Point3::new(0.0, 0.0, 0.0);
    let (t0, t1) = if let EdgeCurve::NurbsCurve(spline) = curve {
        spline.domain()
    } else {
        (0.0, std::f64::consts::TAU)
    };
    (0..720).fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), k| {
        let t = f64::from(k).mul_add((t1 - t0) / 720.0, t0);
        let z = curve.evaluate_with_endpoints(t, start, start).z();
        (low.min(z), high.max(z))
    })
}

/// Outlines of every make about the height `at`, square to the axis, along it
/// and leaning.
fn outlines_at(at: f64, size: f64) -> Vec<EdgeCurve> {
    let center = Point3::new(0.2, -0.1, at);
    let mut found = Vec::new();
    for lean in [0.0_f64, 0.4, 1.2, std::f64::consts::FRAC_PI_2, 2.5] {
        let normal = Vec3::new(lean.sin(), 0.0, lean.cos());
        let (level, rising) = (
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(lean.cos(), 0.0, -lean.sin()),
        );
        found.push(EdgeCurve::Circle(
            Circle3D::new(center, normal, size).unwrap(),
        ));
        for major in [level, rising, (level + rising).normalize().unwrap()] {
            let ellipse = Ellipse3D::new_with_ref(center, normal, size, 0.3 * size, major);
            found.push(EdgeCurve::Ellipse(ellipse.unwrap()));
        }
        let corners = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)];
        let poles = corners.map(|(x, y)| center + level * (size * x) + rising * (size * y));
        let knots = vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0];
        let spline = NurbsCurve::new(2, knots, poles.to_vec(), vec![1.0; 5]);
        found.push(EdgeCurve::NurbsCurve(spline.unwrap()));
    }
    found
}

/// A cylinder of radius 1 from `z = 0` to `z = 1`, its upper rim an inner
/// wire.
fn sleeve(topo: &mut Topology) -> FaceId {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let rims = [0.0, 1.0].map(|z| {
        let circle = Circle3D::new(Point3::new(0.0, 0.0, z), up, 1.0).unwrap();
        let foot = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let mut rim = Edge::new(foot, foot, EdgeCurve::Circle(circle));
        rim.set_trim(Some((0.0, TAU)));
        let rim = topo.add_edge(rim);
        topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, z < 0.5)], true).unwrap())
    });
    let origin = Point3::new(0.0, 0.0, 0.0);
    let wall = remus_math::surfaces::CylindricalSurface::new(origin, up, 1.0).unwrap();
    topo.add_face(Face::new(
        rims[0],
        vec![rims[1]],
        FaceSurface::Cylinder(wall),
    ))
}

/// A wall reaches from its lowest edge to its highest, or its apex. A section
/// with a point between them is never read as past them, and one a hundredth
/// past them always is.
#[test]
fn only_a_section_past_the_ends_of_a_wall_is_clear_along_its_axis() {
    let tol = Tolerance::default();
    let mut walls: Vec<_> = layouts()
        .step_by(5)
        .map(|(from, sweep, arcs, frame)| {
            let (topo, _, wall) = pointed_sector(from, sweep, arcs, frame);
            (topo, wall, format!("{sweep} from {from}, frame {frame}"))
        })
        .collect();
    let (mut topo, _, wall) = pointed_sector(0.0, 0.75 * TAU, 1, 0.0);
    let splined = with_spline_rim(
        &mut topo,
        wall,
        &quarters(3, &[1.0 / 3.0, 2.0 / 3.0]),
        (0.0, 1.0),
    );
    walls.push((topo, splined, "spline rim".into()));
    let mut topo = Topology::new();
    let wall = sleeve(&mut topo);
    walls.push((topo, wall, "sleeve".into()));
    let (mut past, mut kept) = (0, 0);
    for (topo, wall, label) in &walls {
        let surface = topo.face(*wall).unwrap().surface();
        let extent = FaceExtent::new(topo, *wall, surface, Some((0.0, 1.5)), tol);
        let extent = extent.unwrap().unwrap();
        for i in 0..60 {
            let at = f64::from(i).mul_add(0.05, -1.0);
            for curve in [0.01, 0.4].iter().flat_map(|&size| outlines_at(at, size)) {
                let (low, high) = heights(&curve);
                let ends = [Point3::new(0.0, 0.0, 0.0); 2];
                let proven = extent.clear_along_the_axis(topo, *wall, (&curve, ends), tol);
                let label = format!("{label}: {} from {low} to {high}", curve.type_tag());
                assert!(!proven || high < 0.0 || low > 1.0, "{label}: dropped");
                // The spline stays inside its poles, by a quarter of its size.
                let margin = if matches!(curve, EdgeCurve::NurbsCurve(_)) {
                    0.42
                } else {
                    0.01
                };
                assert!(
                    proven || high > -margin && low < 1.0 + margin,
                    "{label}: kept"
                );
                past += u32::from(proven);
                kept += u32::from(!proven);
            }
        }
    }
    assert!(past > 1000 && kept > 1000, "{past} past, {kept} kept");
}

/// A wall reaches as far past its edges as they say they are loose, and
/// nothing is past one with an open conic for an edge.
#[test]
fn a_loose_or_unread_edge_keeps_what_lies_just_past_it() {
    let tol = Tolerance::default();
    let (mut topo, _, wall) = pointed_sector(0.3, 1.2, 1, 0.0);
    let surface = topo.face(wall).unwrap().surface();
    let extent = FaceExtent::new(&topo, wall, surface, Some((0.0, 1.5)), tol);
    let extent = extent.unwrap().unwrap();
    let below = |topo: &Topology, depth: f64| {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let circle = Circle3D::new(Point3::new(0.0, 0.0, -depth), up, 1.0).unwrap();
        let section = (&EdgeCurve::Circle(circle), [Point3::new(0.0, 0.0, 0.0); 2]);
        extent.clear_along_the_axis(topo, wall, section, tol)
    };
    assert!(below(&topo, 0.05) && !below(&topo, 5e-4));
    let first = topo.wire(topo.face(wall).unwrap().outer_wire()).unwrap();
    let arc = first.edges()[0].edge();
    topo.edge_mut(arc)
        .unwrap()
        .set_tolerance(Some(0.1))
        .unwrap();
    assert!(!below(&topo, 0.05) && below(&topo, 0.2));
    topo.edge_mut(arc).unwrap().set_tolerance(None).unwrap();
    let foot = topo.edge(arc).unwrap().start();
    topo.vertex_mut(foot).unwrap().set_tolerance(0.1).unwrap();
    assert!(!below(&topo, 0.05) && below(&topo, 0.2));

    topo.vertex_mut(foot).unwrap().set_tolerance(1e-7).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let open = remus_math::curves::Hyperbola3D::new(Point3::new(0.0, 0.0, 0.0), up, 1.0, 1.0);
    let open = EdgeCurve::Hyperbola(open.unwrap());
    topo.edge_mut(arc).unwrap().set_curve(open);
    assert!(!below(&topo, 0.05) && !below(&topo, 5.0));
}

/// Heights along the axis of a wall a billion wide are known to a few
/// ten-millionths, however low the wall is and near the origin it stands.
#[test]
fn a_wide_low_wall_is_past_by_more_than_its_rounding() {
    let tol = Tolerance {
        linear: 1e-9,
        ..Tolerance::default()
    };
    let zero = Point3::new(0.0, 0.0, 0.0);
    let axis = Vec3::new(0.6, 0.48, 0.64);
    let mut proven = [0; 2];
    for radius in [1.0, 1e9] {
        let mut topo = Topology::new();
        let rims = [0.0, 1e-6].map(|z| {
            let circle = Circle3D::new(zero + axis * z, axis, radius).unwrap();
            let foot = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-9));
            let mut rim = Edge::new(foot, foot, EdgeCurve::Circle(circle));
            rim.set_trim(Some((0.0, TAU)));
            let rim = OrientedEdge::new(topo.add_edge(rim), z < 0.5e-6);
            topo.add_wire(Wire::new(vec![rim], true).unwrap())
        });
        let cylinder = remus_math::surfaces::CylindricalSurface::new(zero, axis, radius);
        let surface = FaceSurface::Cylinder(cylinder.unwrap());
        let extent = FaceExtent::Analytic {
            surface: surface.clone(),
            v0: 0.0,
            v1: 1e-6,
            margin: 1e-9,
            u_gap: None,
            proof: super::BandProof::Bounded,
        };
        let wall = topo.add_face(Face::new(rims[0], vec![rims[1]], surface));
        for (k, below) in [1e-7, 1e-4].into_iter().enumerate() {
            let section = Circle3D::new(zero - axis * below, axis, radius).unwrap();
            let section = EdgeCurve::Circle(section);
            let clear = extent.clear_along_the_axis(&topo, wall, (&section, [zero; 2]), tol);
            assert_eq!(
                clear,
                radius < 2.0 || k == 1,
                "{radius:e} wide, {below:e} below"
            );
            proven[k] += u32::from(clear);
        }
    }
    assert_eq!(proven, [1, 2]);
}
