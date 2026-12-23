//! Closed forms for trimmed spline faces read on their own boundary.
//!
//! The bowl `z = x² + y²` is one biquadratic patch, and a circle about its axis
//! lies on it at one height. Inside the circle of radius `r`
//! `area = π/6 ((1 + 4r²)^1.5 − 1)` and `∫ P·n/3 dA = −π r⁴ / 6` about the
//! origin; every other moment is an integral of a polynomial over a disc.

#![allow(clippy::unwrap_used, clippy::cast_precision_loss)]

use std::f64::consts::{PI, TAU};

use super::*;
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_topology::edge::Edge;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// The bowl over `[-2, 2]²`, cut into `spans` equal spans each way.
fn bowl(spans: usize) -> NurbsSurface {
    // The blossom of `t` and of `t²` at the knots either side of a pole.
    let mut knots = vec![-2.0; 3];
    knots.extend((1..spans).map(|k| 4.0 * k as f64 / spans as f64 - 2.0));
    knots.extend([2.0; 3]);
    let count = spans + 2;
    let pole = |k: usize| {
        (
            0.5 * (knots[k + 1] + knots[k + 2]),
            knots[k + 1] * knots[k + 2],
        )
    };
    let points = (0..count).map(|i| {
        let (x, xx) = pole(i);
        let row = (0..count).map(|j| {
            let (y, yy) = pole(j);
            Point3::new(x, y, xx + yy)
        });
        row.collect()
    });
    let points = points.collect();
    NurbsSurface::new(
        2,
        2,
        knots.clone(),
        knots.clone(),
        points,
        vec![vec![1.0; count]; count],
    )
    .unwrap()
}

/// A circle of radius `r` about the bowl's axis, in `parts` edges, the way
/// `forward` says.
fn rim(topo: &mut Topology, r: f64, parts: usize, forward: bool) -> remus_topology::wire::WireId {
    let circle = Circle3D::new_with_ref(
        Point3::new(0.0, 0.0, r * r),
        Vec3::new(0.0, 0.0, 1.0),
        r,
        Vec3::new(0.6, 0.8, 0.0),
    )
    .unwrap();
    let at = |k: usize| TAU * k as f64 / parts as f64;
    let vertices: Vec<_> = (0..parts)
        .map(|k| topo.add_vertex(Vertex::new(circle.evaluate(at(k)), 1e-7)))
        .collect();
    let mut uses: Vec<_> = (0..parts)
        .map(|k| {
            let curve = EdgeCurve::Circle(circle.clone());
            let mut edge = Edge::new(vertices[k], vertices[(k + 1) % parts], curve);
            edge.set_trim(Some((at(k), at(k + 1))));
            OrientedEdge::new(topo.add_edge(edge), forward)
        })
        .collect();
    if !forward {
        uses.reverse();
    }
    topo.add_wire(Wire::new(uses, true).unwrap())
}

#[test]
fn a_disc_and_a_ring_of_a_bowl_measure_their_closed_forms() {
    let area = |r: f64| PI / 6.0 * ((1.0 + 4.0 * r * r).powf(1.5) - 1.0);
    let volume = |r: f64| -PI * r.powi(4) / 6.0;
    for spans in [1, 3, 8] {
        for (outer, hole, parts) in [(1.0, 0.0, 1), (1.7, 0.6, 3), (0.9, 0.2, 2), (1.93, 1.9, 5)] {
            let mut topo = Topology::new();
            let wire = rim(&mut topo, outer, parts, true);
            let holes = if hole > 0.0 {
                vec![rim(&mut topo, hole, parts, false)]
            } else {
                vec![]
            };
            let face = topo.add_face(Face::new(wire, holes, FaceSurface::Nurbs(bowl(spans))));
            let read = integrate_face(&topo, face, 8).unwrap();
            let alone = integrate_face_area(&topo, face, 8).unwrap();
            let followed = nurbs_face_area_on_boundary(&topo, face).unwrap().unwrap();
            let what = format!("{spans} spans, {hole} to {outer} in {parts}");
            let (area, volume) = (area(outer) - area(hole), volume(outer) - volume(hole));
            for (name, got, exact) in [
                ("area", read.area, area),
                ("area alone", alone, area),
                ("area on the boundary", followed, area),
                ("volume", read.volume, volume),
                // `∫ x² n_x dV`-style terms: `x²/2 · (−2x)` integrates to
                // nothing over a disc, `z²/2 = r⁴/2` to `π r⁶ / 6`.
                ("x moment", read.volume_moment_x, 0.0),
                (
                    "z moment",
                    read.volume_moment_z,
                    PI / 6.0 * (outer.powi(6) - hole.powi(6)),
                ),
            ] {
                assert!(
                    (got - exact).abs() < 1e-12 * exact.abs().max(1.0),
                    "{what}, {name}: {got}, not {exact}"
                );
            }
        }
    }
}

/// A plane at a slant cuts the bowl over a disc about a point off its axis. The
/// cut is an ellipse, and the columns under it cross knot lines unevenly.
#[test]
fn a_slanted_cut_of_a_bowl_measures_its_closed_form() {
    for spans in [1, 4, 7] {
        for (lean, high) in [(0.8_f64, 1.0_f64), (-1.4, 0.7), (0.3, 0.02)] {
            // Under `z = lean x + high` lies `(x - lean/2)² + y² ≤ r²`.
            let (x, r) = (0.5 * lean, (high + 0.25 * lean * lean).sqrt());
            let centre = Point3::new(x, 0.0, lean.mul_add(x, high));
            let up = Vec3::new(-lean, 0.0, 1.0).normalize().unwrap();
            let long = Vec3::new(1.0, 0.0, lean).normalize().unwrap();
            let ellipse =
                Ellipse3D::new_with_ref(centre, up, r * lean.hypot(1.0), r, long).unwrap();
            let mut topo = Topology::new();
            let at = [0.4, 2.5, 5.1];
            let ends = at.map(|t| topo.add_vertex(Vertex::new(ellipse.evaluate(t), 1e-7)));
            let uses = [0, 1, 2].map(|k| {
                let curve = EdgeCurve::Ellipse(ellipse.clone());
                let mut edge = Edge::new(ends[k], ends[(k + 1) % 3], curve);
                let to = if k == 2 { at[0] + TAU } else { at[k + 1] };
                edge.set_trim(Some((at[k], to)));
                OrientedEdge::new(topo.add_edge(edge), true)
            });
            let wire = topo.add_wire(Wire::new(uses.to_vec(), true).unwrap());
            let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(bowl(spans))));
            let read = integrate_face(&topo, face, 8).unwrap();
            // Moments of the disc: `∫ x² + y² = π r² (x² + r²/2)`.
            let disc = PI * r * r;
            let round = disc * (x * x + 0.5 * r * r);
            for (name, got, exact) in [
                ("volume", read.volume, -round / 3.0),
                // `∫ x²/2 · (−2x) = −∫ x³ = −(x³ + 3x r²/4) π r²`.
                (
                    "x moment",
                    read.volume_moment_x,
                    -disc * (x.powi(3) + 0.75 * x * r * r),
                ),
                ("y moment", read.volume_moment_y, 0.0),
            ] {
                assert!(
                    (got - exact).abs() < 1e-12 * exact.abs().max(disc),
                    "{spans} spans, z = {lean} x + {high}, {name}: {got}, not {exact}"
                );
            }
        }
    }
}

/// A rim in more edges than the trimmed rule samples is still read.
#[test]
fn a_rim_in_many_edges_is_read_past_the_sample_budget() {
    let (r, parts) = (1.3_f64, 200);
    let mut topo = Topology::new();
    let wire = rim(&mut topo, r, parts, true);
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(bowl(5))));
    assert!(check_trim_point_budget(&topo, topo.face(face).unwrap()).is_err());
    let read = integrate_face(&topo, face, 8).unwrap();
    let area = PI / 6.0 * ((1.0 + 4.0 * r * r).powf(1.5) - 1.0);
    let volume = -PI * r.powi(4) / 6.0;
    for (got, exact) in [(read.area, area), (read.volume, volume)] {
        assert!((got / exact - 1.0).abs() < 1e-12, "{got}, not {exact}");
    }
}

/// A whole patch has no trim to follow, and a rim beside the carrier is not on
/// it: neither has an area on its boundary.
#[test]
fn an_area_on_the_boundary_is_told_apart_from_none() {
    let surface = bowl(1);
    let mut topo = Topology::new();
    let corners = [(-2.0, -2.0), (2.0, -2.0), (2.0, 2.0), (-2.0, 2.0)];
    let ends = corners.map(|(u, v)| topo.add_vertex(Vertex::new(surface.evaluate(u, v), 1e-7)));
    let uses = [(0, 1, true), (1, 2, true), (3, 2, false), (0, 3, false)].map(|(k, l, way)| {
        // Each side is a parabola, stored as the carrier's own iso curve: one
        // quadratic arc through its middle pole.
        let ((a, b), (c, d)) = (corners[k], corners[l]);
        let (p, q) = (surface.evaluate(a, b), surface.evaluate(c, d));
        let middle = Point3::new(0.5 * (a + c), 0.5 * (b + d), a.mul_add(c, b * d));
        let knots = vec![-2.0, -2.0, -2.0, 2.0, 2.0, 2.0];
        let curve =
            remus_math::nurbs::curve::NurbsCurve::new(2, knots, vec![p, middle, q], vec![1.0; 3])
                .unwrap();
        let mut edge = Edge::new(ends[k], ends[l], EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((-2.0, 2.0)));
        OrientedEdge::new(topo.add_edge(edge), way)
    });
    let wire = topo.add_wire(Wire::new(uses.to_vec(), true).unwrap());
    let whole = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone())));
    assert_eq!(nurbs_face_area_on_boundary(&topo, whole).unwrap(), None);
    // A rim of the bowl raised off it.
    let raised = Circle3D::new(Point3::new(0.0, 0.0, 1.2), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
    let vertex = topo.add_vertex(Vertex::new(raised.evaluate(0.0), 1e-7));
    let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(raised));
    edge.set_trim(Some((0.0, TAU)));
    let edge = topo.add_edge(edge);
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    let off = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface)));
    assert_eq!(nurbs_face_area_on_boundary(&topo, off).unwrap(), None);
}

/// The unit square at `z = 1` as one bilinear patch, its rows along `u` of the
/// weights given: `x` runs along `u`, all but `weights[0]` of its way within
/// about that share of the parameter.
fn square(weights: [f64; 2]) -> NurbsSurface {
    let row = |x: f64| vec![Point3::new(x, 0.0, 1.0), Point3::new(x, 1.0, 1.0)];
    NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![row(0.0), row(1.0)],
        weights.map(|w| vec![w; 2]).to_vec(),
    )
    .unwrap()
}

/// A wire of straight edges through points of the plane `z = 1`, a point met
/// twice as one vertex.
fn outline(topo: &mut Topology, points: &[(f64, f64)]) -> remus_topology::wire::WireId {
    let mut met: Vec<((f64, f64), remus_topology::vertex::VertexId)> = Vec::new();
    let vertices: Vec<_> = points
        .iter()
        .map(|&at| {
            if let Some(&(_, vertex)) = met.iter().find(|(place, _)| *place == at) {
                return vertex;
            }
            let vertex = topo.add_vertex(Vertex::new(Point3::new(at.0, at.1, 1.0), 1e-7));
            met.push((at, vertex));
            vertex
        })
        .collect();
    let uses = (0..points.len()).map(|k| {
        let next = vertices[(k + 1) % points.len()];
        let edge = Edge::new(vertices[k], next, EdgeCurve::Line);
        OrientedEdge::new(topo.add_edge(edge), true)
    });
    let uses = uses.collect();
    topo.add_wire(Wire::new(uses, true).unwrap())
}

/// A carrier that runs nearly all of its way in a thousandth of its parameter,
/// along the columns: halving the edges alone brings them no nearer. One in a
/// millionth is read as well as that, or left to the trimmed rule.
#[test]
fn columns_over_an_uneven_carrier_are_read_for_themselves() {
    for light in [1e-1, 1e-3, 1e-6] {
        for weights in [[light, 1.0], [1.0, light], [light, light]] {
            for cuts in [1, 4] {
                let mut topo = Topology::new();
                let along = |k: usize| k as f64 / cuts as f64;
                let mut points: Vec<_> = (0..=cuts).map(|k| (along(k), 0.2)).collect();
                points.extend((0..=cuts).rev().map(|k| (along(k), 0.8)));
                let wire = outline(&mut topo, &points);
                let surface = FaceSurface::Nurbs(square(weights));
                let face = topo.add_face(Face::new(wire, vec![], surface));
                let Some(followed) = nurbs_face_area_on_boundary(&topo, face).unwrap() else {
                    assert!(light < 1e-3, "weights {weights:?} in {cuts}");
                    continue;
                };
                let read = integrate_face(&topo, face, 8).unwrap();
                for (name, got, exact) in [
                    ("area on the boundary", followed, 0.6),
                    ("area", read.area, 0.6),
                    ("volume", read.volume, 0.2),
                    // `∫ x²/2 n_x` is nothing, `∫ z²/2 n_z` half the area.
                    ("z moment", read.volume_moment_z, 0.3),
                    ("centroid x", read.centroid_x, 0.3),
                ] {
                    assert!(
                        (got - exact).abs() < 1e-11,
                        "weights {weights:?} in {cuts}, {name}: {got}, not {exact}"
                    );
                }
            }
        }
    }
}

/// Lobes of one wire that turn the same way round are both material. One that
/// turns the other way would take from the rest, as would a wire in a hole:
/// such loops are the trimmed rule's to read.
#[test]
fn loops_that_take_from_each_other_are_left_to_the_trimmed_rule() {
    let first = [(0.5, 0.5), (0.1, 0.5), (0.1, 0.1), (0.5, 0.1)];
    let second = [(0.5, 0.5), (0.8, 0.5), (0.8, 0.8), (0.5, 0.8)];
    let mut turned = second;
    turned[1..].reverse();
    for (more, alike) in [(second, true), (turned, false)] {
        let mut topo = Topology::new();
        let wire = outline(&mut topo, &[first, more].concat());
        let surface = FaceSurface::Nurbs(square([1.0; 2]));
        let face = topo.add_face(Face::new(wire, vec![], surface));
        let followed = nurbs_face_area_on_boundary(&topo, face).unwrap();
        assert_eq!(followed.is_some(), alike);
        let area = integrate_face(&topo, face, 8).unwrap().area;
        assert!((area - 0.25).abs() < 1e-9, "alike {alike}: {area}");
    }
    let ring = |a: f64, b: f64| [(a, a), (b, a), (b, b), (a, b)];
    let mut topo = Topology::new();
    let outer = outline(&mut topo, &ring(0.1, 0.9));
    let hole = outline(&mut topo, &ring(0.2, 0.8));
    let surface = || FaceSurface::Nurbs(square([1.0; 2]));
    let pierced = topo.add_face(Face::new(outer, vec![hole], surface()));
    let followed = nurbs_face_area_on_boundary(&topo, pierced)
        .unwrap()
        .unwrap();
    assert!((followed - 0.28).abs() < 1e-12, "{followed}");
    let within = outline(&mut topo, &ring(0.3, 0.7));
    let nested = topo.add_face(Face::new(outer, vec![hole, within], surface()));
    assert_eq!(nurbs_face_area_on_boundary(&topo, nested).unwrap(), None);
    let area = integrate_face(&topo, nested, 8).unwrap().area;
    assert!((area - 0.28).abs() < 1e-9, "{area}");
}

/// Edges that cross between the heights of their ends: a wire that crosses
/// itself, and two holes that overlap, are the trimmed rule's too.
#[test]
fn loops_that_cross_between_their_corners_are_left_to_the_trimmed_rule() {
    let bow = [(0.1, 0.1), (0.9, 0.1), (0.3, 0.9), (0.7, 0.9)];
    let around = [(0.1, 0.1), (0.9, 0.1), (0.9, 0.9), (0.1, 0.9)];
    let first = [(0.2, 0.2), (0.6, 0.2), (0.2, 0.8)];
    let second = [(0.4, 0.2), (0.8, 0.2), (0.8, 0.8)];
    // The triangles share one of base 0.2, 0.15 high.
    let overlap = 0.64 - (0.12 + 0.12 - 0.015);
    let cases: [(&[_], &[&[_]], f64); 3] = [
        (&bow, &[], 4.0 / 15.0),
        (&around, &[&first, &second], overlap),
        (&around, &[&second, &first], overlap),
    ];
    for turned in [false, true] {
        let lay = |topo: &mut Topology, points: &[(f64, f64)]| {
            let points = points
                .iter()
                .map(|&(x, y)| if turned { (y, x) } else { (x, y) });
            outline(topo, &points.collect::<Vec<_>>())
        };
        for (outer, holes, exact) in cases {
            let mut topo = Topology::new();
            let wire = lay(&mut topo, outer);
            let holes = holes.iter().map(|hole| lay(&mut topo, hole)).collect();
            let surface = FaceSurface::Nurbs(square([1.0; 2]));
            let face = topo.add_face(Face::new(wire, holes, surface));
            assert_eq!(nurbs_face_area_on_boundary(&topo, face).unwrap(), None);
            // That rule rounds the corners it finds between its samples.
            let area = integrate_face(&topo, face, 8).unwrap().area;
            assert!((area - exact).abs() < 1e-4, "{area}, not {exact}");
        }
    }
}

/// A hole that leans out over the outer loop's side, by less than the reach
/// half way up and by more at the top, takes from outside the face: it is the
/// trimmed rule's, whatever else stands at whatever height.
#[test]
fn a_hole_leaning_out_of_the_outer_loop_is_left_to_the_trimmed_rule() {
    let plain = [(0.0005, 0.01), (0.99, 0.01), (0.99, 0.99), (0.0005, 0.99)];
    let notch = [(0.6, 0.99), (0.6, 0.75), (0.5, 0.75), (0.5, 0.99)];
    let notched = [&plain[..3], &notch, &plain[3..]].concat();
    let beside = [(0.04, 0.2), (0.05, 0.2), (0.05, 0.3), (0.04, 0.3)];
    // Laid out in the carrier's parameters.
    let lay = |topo: &mut Topology, points: &[(f64, f64)]| {
        let points = points
            .iter()
            .map(|&(u, v)| (u / 0.99f64.mul_add(u, 0.01), v));
        outline(topo, &points.collect::<Vec<_>>())
    };
    for (out, read) in [(1.7e-9, false), (1.7e-10, true)] {
        let leaning = [
            (0.0005 - 1.5e-10, 0.1),
            (0.02, 0.1),
            (0.02, 0.9),
            (0.0005 - out, 0.9),
        ];
        for outer in [&plain[..], &notched] {
            let mut topo = Topology::new();
            let wire = lay(&mut topo, outer);
            let holes = [leaning, beside].map(|hole| lay(&mut topo, &hole));
            let surface = FaceSurface::Nurbs(square([0.01, 1.0]));
            let face = topo.add_face(Face::new(wire, holes.to_vec(), surface));
            let followed = nurbs_face_area_on_boundary(&topo, face).unwrap();
            assert_eq!(followed.is_some(), read, "out by {out}");
        }
    }
}

/// Many holes side by side, no two at one height: each has to do with the
/// outer loop alone, so their number is no hindrance.
#[test]
fn a_row_of_many_holes_is_read_on_its_boundary() {
    let count = 180;
    let long = 3.0 * f64::from(count) + 2.0;
    for turned in [false, true] {
        let at = |x: f64, y: f64| if turned { (y, x) } else { (x, y) };
        let corner = |x: f64, y: f64| {
            let (x, y) = at(x, y);
            Point3::new(x, y, 1.0)
        };
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let net = [-1.0, long + 1.0].map(|x| vec![corner(x, -1.0), corner(x, 6.0)]);
        let weights = vec![vec![1.0; 2]; 2];
        let surface = NurbsSurface::new(1, 1, knots.clone(), knots, net.to_vec(), weights);
        let mut topo = Topology::new();
        let ring = [(0.0, 0.0), (long, 0.0), (long, 5.0), (0.0, 5.0)].map(|(x, y)| at(x, y));
        let outer = outline(&mut topo, &ring);
        let holes = (0..count).map(|k| {
            let centre = corner(3.0 * f64::from(k) + 2.0, 0.001 * f64::from(k) + 2.0);
            let circle = Circle3D::new(centre, Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
            let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
            let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
            edge.set_trim(Some((0.0, TAU)));
            let edge = topo.add_edge(edge);
            topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, turned)], true).unwrap())
        });
        let holes = holes.collect();
        let face = topo.add_face(Face::new(
            outer,
            holes,
            FaceSurface::Nurbs(surface.unwrap()),
        ));
        let area = nurbs_face_area_on_boundary(&topo, face).unwrap().unwrap();
        let exact = f64::from(count).mul_add(-PI, 5.0 * long);
        assert!((area / exact - 1.0).abs() < 1e-12, "{area}, not {exact}");
    }
}

/// Tall holes at one height between the slots of a comb that end at heights of
/// their own, over round ones: each is held against what of the outer loop
/// runs through its own box, not against every slot at every one's end.
#[test]
fn tall_holes_between_the_slots_of_a_comb_are_read_on_its_boundary() {
    for lean in [0.0, 2.0] {
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let net = [-1.0, 1001.0].map(|x| [-1.0, 101.0].map(|y| Point3::new(x, y, 1.0)).to_vec());
        let weights = vec![vec![1.0; 2]; 2];
        let surface = NurbsSurface::new(1, 1, knots.clone(), knots, net.to_vec(), weights);
        let mut topo = Topology::new();
        let mut ring = vec![(0.0, 0.0), (1000.0, 0.0), (1000.0, 100.0)];
        let mut exact = 100_000.0;
        for k in (0..180).rev() {
            let x = 5.4f64.mul_add(f64::from(k), 10.0);
            let deep = 0.1f64.mul_add(f64::from(k), 30.0);
            ring.extend([
                (x + 2.0, 100.0),
                (x + 2.0 + lean, 100.0 - deep),
                (x + lean, 100.0 - deep),
                (x, 100.0),
            ]);
            exact -= 2.0 * deep;
        }
        ring.push((0.0, 100.0));
        let outer = outline(&mut topo, &ring);
        let mut holes = Vec::new();
        for k in 0..140 {
            let x = 5.4f64.mul_add(f64::from(k), 14.2);
            holes.push(outline(
                &mut topo,
                &[(x, 45.0), (x, 75.0), (x + 1.0, 75.0), (x + 1.0, 45.0)],
            ));
            exact -= 30.0;
        }
        for k in 0..40 {
            let center = Point3::new(
                24.0f64.mul_add(f64::from(k), 20.0),
                0.1f64.mul_add(f64::from(k), 20.0),
                1.0,
            );
            let circle = Circle3D::new(center, Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
            let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
            let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
            edge.set_trim(Some((0.0, TAU)));
            let edge = topo.add_edge(edge);
            holes.push(
                topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, false)], true).unwrap()),
            );
            exact -= PI;
        }
        let face = topo.add_face(Face::new(
            outer,
            holes,
            FaceSurface::Nurbs(surface.unwrap()),
        ));
        let area = nurbs_face_area_on_boundary(&topo, face).unwrap().unwrap();
        assert!((area / exact - 1.0).abs() < 1e-12, "{area}, not {exact}");
    }
}
