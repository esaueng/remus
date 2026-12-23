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
