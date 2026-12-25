//! The signed area of a loop against polygons drawn finely along its curves,
//! and the stretches of splines an estimate along the parameter would miss.

#![allow(clippy::unwrap_used)]

use std::f64::consts::PI;

use remus_math::curves::{Circle3D, Ellipse3D, Hyperbola3D, Parabola3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::vertex::Vertex;
use remus_topology::wire::OrientedEdge;

use super::{Stretch, halves, series_bulge, signed_area, straight};

/// `curve` from `a` to `b` closed by its chord: the loop.
fn closed(topo: &mut Topology, curve: &EdgeCurve, (a, b): (f64, f64)) -> [OrientedEdge; 2] {
    let zero = Point3::new(0.0, 0.0, 0.0);
    let at = |t| curve.evaluate_with_endpoints(t, zero, zero);
    let (from, to) = (at(a), at(b));
    let from = topo.add_vertex(Vertex::new(from, 1e-7));
    let to = topo.add_vertex(Vertex::new(to, 1e-7));
    let mut edge = Edge::new(from, to, curve.clone());
    edge.set_trim(Some((a, b)));
    let back = Edge::new(from, to, EdgeCurve::Line);
    [
        OrientedEdge::new(topo.add_edge(edge), true),
        OrientedEdge::new(topo.add_edge(back), false),
    ]
}

/// Area of the polygon through points of `curve` no farther apart than `gap`,
/// found by halving, however little of the parameter lies between them.
fn drawn(curve: &EdgeCurve, (a, b): (f64, f64), normal: Vec3, gap: f64) -> f64 {
    let zero = Point3::new(0.0, 0.0, 0.0);
    let at = |t| curve.evaluate_with_endpoints(t, zero, zero);
    let first = at(a);
    let (mut area, mut open) = (0.0, Vec::new());
    for i in (0..64).rev() {
        let t = |i: i32| (b - a).mul_add(f64::from(i) / 64.0, a);
        open.push((t(i), t(i + 1)));
    }
    while let Some((s, t)) = open.pop() {
        let (p, q) = (at(s), at(t));
        let mid = f64::midpoint(s, t);
        if (q - p).length() > gap && s.min(t) < mid && mid < s.max(t) {
            open.push((mid, t));
            open.push((s, mid));
        } else {
            area += (p - first).cross(q - first).dot(normal) / 2.0;
        }
    }
    area
}

#[test]
fn each_conic_has_its_closed_form() {
    let c = Point3::new(3.0, -2.0, 5.0);
    let n = Vec3::new(2.0, -1.0, 2.0).normalize().unwrap();
    let x = Vec3::new(1.0, 2.0, 0.0).normalize().unwrap();
    let conics = [
        EdgeCurve::Circle(Circle3D::new_with_ref(c, n, 2.5, x).unwrap()),
        EdgeCurve::Ellipse(Ellipse3D::new_with_ref(c, n, 2.5, 0.75, x).unwrap()),
        EdgeCurve::Hyperbola(Hyperbola3D::new(c, n, 1.5, 0.75).unwrap()),
        EdgeCurve::Parabola(Parabola3D::new(c, x, 0.5).unwrap()),
    ];
    for curve in &conics {
        let turns: &[(f64, f64)] = match curve {
            EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => {
                &[(-0.4, 0.3), (0.5, 3.5), (4.0, -2.0), (1.0, 1.0 + 1.9 * PI)]
            }
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => &[(-0.4, 0.3), (0.5, 2.0), (1.5, -1.0)],
        };
        for &range in turns {
            // The parabola says its own plane.
            let n = match curve {
                EdgeCurve::Parabola(p) => p.axis_dir().cross(p.u_axis()),
                EdgeCurve::Line
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_) => n,
            };
            for normal in [n, -n] {
                let mut topo = Topology::new();
                let uses = closed(&mut topo, curve, range);
                let read = signed_area(&topo, &uses, normal).unwrap();
                let wanted = drawn(curve, range, normal, 1e-4);
                assert!(
                    (read.value - wanted).abs() < 1e-7 && read.error < 1e-12,
                    "{} over {range:?}: {} for {wanted}",
                    curve.type_tag(),
                    read.value
                );
                assert_eq!(read.turns_ccw(), Some(wanted > 0.0));
            }
        }
    }
    // An arc of a circle so large that `x − sin x` cancels to nothing.
    let mut topo = Topology::new();
    let far = Point3::new(0.0, -1e9, 0.0);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let flat = Circle3D::new_with_ref(far, up, 1e9, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let uses = closed(&mut topo, &EdgeCurve::Circle(flat), (-1e-7, 1e-7));
    let read = signed_area(&topo, &uses, up).unwrap();
    let wanted = 1e18 * 8e-21 / 12.0;
    assert!((read.value / wanted - 1.0).abs() < 1e-9, "{}", read.value);
    assert_eq!(read.turns_ccw(), Some(true));
}

/// Splines of every degree to five whose weights range over twelve decades:
/// what is given is within its own error of the polygon drawn along them, and
/// so is the side it decides.
#[test]
fn a_splines_area_holds_whatever_its_weights() {
    let mut seed = 0x2931_u64;
    let mut next = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        #[allow(clippy::cast_precision_loss)]
        let unit = (seed >> 11) as f64 / (1_u64 << 53) as f64;
        unit
    };
    let normal = Vec3::new(0.0, 0.0, 1.0);
    let mut decided = 0;
    for case in 0..400 {
        let p = 1 + case % 5;
        let spans = 1 + case % 3;
        let mut knots = vec![0.0; p + 1];
        for i in 1..spans {
            #[allow(clippy::cast_precision_loss)]
            knots.push(i as f64 / spans as f64);
        }
        knots.extend(vec![1.0; p + 1]);
        let count = p + spans;
        let poles: Vec<_> = (0..count)
            .map(|_| Point3::new(next() * 4.0, next() * 4.0, 0.0))
            .collect();
        let weights = (0..count).map(|_| 10_f64.powf(-12.0 * next())).collect();
        let curve = EdgeCurve::NurbsCurve(NurbsCurve::new(p, knots, poles, weights).unwrap());
        let range = if case % 2 == 0 {
            (0.0, 1.0)
        } else {
            (0.9, 0.05)
        };
        let mut topo = Topology::new();
        let uses = closed(&mut topo, &curve, range);
        let read = signed_area(&topo, &uses, normal).unwrap();
        let wanted = drawn(&curve, range, normal, 4e-3);
        assert!(
            (read.value - wanted).abs() < read.error + 1e-4,
            "case {case}: {} ± {} for {wanted}",
            read.value,
            read.error
        );
        if let Some(ccw) = read.turns_ccw() {
            decided += 1;
            if wanted.abs() > 1e-4 {
                assert_eq!(ccw, wanted > 0.0, "case {case}");
            }
        }
    }
    // All but the segments, which enclose nothing.
    assert!(decided >= 330, "{decided}");
}

/// A quarter circle as a rational quadratic: what the series leaves out holds
/// its error at every cut, and falls by more than `2⁵` each time.
#[test]
fn a_rational_arc_nears_its_segment_as_it_is_cut() {
    let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let poles = vec![at(1.0, 0.0), at(1.0, 1.0), at(0.0, 1.0)];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let weights = vec![1.0, 0.5_f64.sqrt(), 1.0];
    let arc = NurbsCurve::new(2, knots, poles, weights).unwrap();
    // Twice the segment, and the triangle it leaves.
    let wanted = PI / 2.0 - 1.0;
    let from = at(1.0, 0.0);
    let mut open = vec![arc];
    let mut before = 0.05;
    for cuts in 0..7 {
        let (mut value, mut slack, mut rounding) = (0.0, 0.0, 0.0);
        for piece in &open {
            let bulge = series_bulge(piece).unwrap();
            value += bulge.value + Stretch::new(piece.clone(), from, 1.0).chord();
            slack += bulge.slack;
            rounding += bulge.rounding;
        }
        let off = (value - wanted).abs();
        assert!(off <= slack + rounding + 1e-15, "{cuts}: {off} for {slack}");
        assert!(rounding < 1e-13, "{cuts}: {rounding}");
        // A cut about halves how far the weights of a piece vary, and what is
        // left out goes with the sixth power of that.
        assert!(slack < before / 32.0, "{cuts}: {slack} after {before}");
        before = slack;
        open = open.iter().flat_map(|c| halves(c).unwrap()).collect();
    }
}

/// A curve run out and back encloses nothing, and says so.
#[test]
fn a_retraced_curve_has_no_side() {
    let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let poles = vec![at(0.0, 0.0), at(1.0, 2.0), at(3.0, 0.5)];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let curve = NurbsCurve::new(2, knots, poles, vec![1.0, 0.7, 1.0]).unwrap();
    let mut topo = Topology::new();
    let [out, _] = closed(&mut topo, &EdgeCurve::NurbsCurve(curve), (0.0, 1.0));
    let back = OrientedEdge::new(out.edge(), false);
    let read = signed_area(&topo, &[out, back], Vec3::new(0.0, 0.0, 1.0)).unwrap();
    assert_eq!(read.turns_ccw(), None);
}

#[test]
fn a_spline_is_straight_only_along_its_whole_chord() {
    let spline = |poles: &[[f64; 2]], weights: &[f64], trim| {
        let mut topo = Topology::new();
        let p = poles.len() - 1;
        let mut knots = vec![0.0; p + 1];
        knots.extend(vec![1.0; p + 1]);
        let poles = poles.iter().map(|q| Point3::new(q[0], q[1], 1e4)).collect();
        let curve = NurbsCurve::new(p, knots, poles, weights.to_vec()).unwrap();
        let [use_, _] = closed(&mut topo, &EdgeCurve::NurbsCurve(curve), trim);
        straight(
            &topo,
            topo.edge(use_.edge()).unwrap(),
            Point3::new(0.0, 0.0, -9.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let whole = (0.0, 1.0);
    let ones = [1.0; 3];
    assert!(spline(&[[1.0, 2.0], [4.0, 7.0]], &[1e-8, 1.0], (0.9, 0.2)));
    assert!(spline(&[[1.0, 2.0], [2.0, 3.0], [4.0, 5.0]], &ones, whole));
    // Bowed by more than its coordinates round.
    let bowed = [[1.0, 2.0], [2.0, 3.0 + 1e-9], [4.0, 5.0]];
    assert!(!spline(&bowed, &ones, whole));
    // Past its own end and back.
    let past = [[1.0, 2.0], [6.0, 7.0], [4.0, 5.0]];
    assert!(!spline(&past, &ones, whole));
    assert!(spline(&past, &ones, (0.0, 0.5)));
    // Not one way between its ends, but no farther than they are.
    let back = [[1.0, 2.0], [4.0, 5.0], [1.5, 2.5], [5.0, 6.0]];
    assert!(spline(&back, &[1.0; 4], whole));
    // A pole past the end, and the curve short of it.
    let pulled = [[1.0, 2.0], [5.4, 6.4], [4.6, 5.6], [5.0, 6.0]];
    assert!(spline(&pulled, &[1.0; 4], whole));
}

#[test]
fn a_short_leg_outside_the_edge_tolerance_is_kept_in_both_directions() {
    let mut topo = Topology::new();
    let start = Point3::new(2.0, 0.0, 0.0);
    let corner = Point3::new(2.0, 0.0, 5e-8);
    let end = Point3::new(4.0, 0.0, 5e-8);
    let curve = NurbsCurve::new(
        1,
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        vec![start, corner, end],
        vec![1.0; 3],
    )
    .unwrap();
    let [a, b] = [start, end].map(|point| topo.add_vertex(Vertex::new(point, 1e-10)));
    let edge = Edge::with_tolerance(a, b, EdgeCurve::NurbsCurve(curve), Some(1e-10));
    for range in [(0.0, 1.0), (1.0, 0.0)] {
        let pieces = super::forms(&edge, range, 1).unwrap();
        assert_eq!(pieces.len(), 2);
        let first = &pieces[0].2;
        assert!((first.evaluate(first.domain().1) - corner).length() < 1e-10);
    }
}
