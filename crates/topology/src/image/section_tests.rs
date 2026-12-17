//! Live perpendicular cylinder section edges through [`Topology::from_image`]:
//! a trim is admitted only when it is its edge's parameter authority and
//! runs from the edge's start vertex to its end vertex, within an effective
//! tolerance every arena entity could carry. Tombstones are not certified
//! and never revived, and other carriers keep their unchecked ends.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::TAU;

use remus_math::analytic_intersection::{
    PerpendicularCylinderSectionCurve, PerpendicularCylinderSectionData, PerpendicularSectionSide,
};
use remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE;
use remus_math::curves::Circle3D;
use remus_math::traits::ParametricCurve;
use remus_math::vec::{Point3, Vec3};

use super::*;
use crate::edge::EdgeId;
use crate::wire::OrientedEdge;

const OPEN: (f64, f64) = (0.3125, 2.0625);
const CLOSED: (f64, f64) = (-0.5, TAU - 0.5);

fn carrier(side: f64) -> PerpendicularCylinderSectionCurve {
    PerpendicularCylinderSectionCurve::new(PerpendicularCylinderSectionData {
        center: Point3::new(10.25, -3.5, 7.125),
        small_axis: Vec3::new(0.6, 0.8, 0.0),
        large_axis: Vec3::new(0.0, 0.0, -1.0),
        small_radius: 12.0,
        large_radius: 15.0,
        side: PerpendicularSectionSide::from_sign(side).unwrap(),
    })
    .unwrap()
}

fn curve(side: f64) -> EdgeCurve {
    EdgeCurve::PerpendicularCylinderSection(Box::new(carrier(side)))
}

/// Adds a section edge with `trim`, its vertices where the trim's ends
/// evaluate (one vertex when `closed`).
fn add_section(
    topo: &mut Topology,
    side: f64,
    trim: (f64, f64),
    closed: bool,
    tolerance: Option<f64>,
) -> EdgeId {
    let section = carrier(side);
    let start = topo.add_vertex(Vertex::new(section.evaluate(trim.0), 1e-7));
    let end = if closed {
        start
    } else {
        topo.add_vertex(Vertex::new(section.evaluate(trim.1), 1e-7))
    };
    let mut edge = Edge::with_tolerance(start, end, curve(side), tolerance);
    edge.set_trim(Some(trim));
    topo.add_edge(edge)
}

fn refused(image: TopologyImage, needle: &str) {
    let error = Topology::from_image(image).unwrap_err();
    assert!(
        error.reason.contains(needle),
        "expected {needle:?} in {error}"
    );
}

fn bits((start, end): (f64, f64)) -> (u64, u64) {
    (start.to_bits(), end.to_bits())
}

/// Open and closed edges on both sides, either way round, with and without
/// their own tolerance, one used reversed by a wire: all admitted as built.
#[test]
fn section_edges_between_their_vertices_are_admitted_either_way_round() {
    let mut topo = Topology::new();
    let mut edges = Vec::new();
    for side in [1.0, -1.0] {
        edges.push(add_section(&mut topo, side, OPEN, false, None));
        edges.push(add_section(&mut topo, side, (OPEN.1, OPEN.0), false, None));
        edges.push(add_section(&mut topo, side, CLOSED, true, None));
        edges.push(add_section(
            &mut topo,
            side,
            (CLOSED.1, CLOSED.0),
            true,
            Some(1e-6),
        ));
    }
    let reversed = edges[1];
    topo.add_wire(Wire::new(vec![OrientedEdge::new(reversed, false)], false).unwrap());
    let copy = Topology::from_image(topo.to_image()).unwrap();
    assert_eq!(
        format!("{:?}", copy.to_image()),
        format!("{:?}", topo.to_image())
    );
    for edge in edges {
        let (a, b) = (topo.edge(edge).unwrap(), copy.edge(edge).unwrap());
        assert_eq!(a.trim().map(bits), b.trim().map(bits));
        assert_eq!(b.strict_domain().unwrap(), b.trim().unwrap());
    }
}

/// A trim moved off its vertices is refused, however it moved: shifted
/// along an open arc or a closed loop (still within one period), reversed
/// on an open arc, read on the other side's carrier, or run between other
/// vertices.
#[test]
fn section_trims_off_their_vertices_are_refused() {
    let mut topo = Topology::new();
    let open = add_section(&mut topo, 1.0, OPEN, false, None).index();
    let closed = add_section(&mut topo, -1.0, CLOSED, true, None).index();
    let stray = topo
        .add_vertex(Vertex::new(Point3::new(100.0, 0.0, 0.0), 1e-7))
        .index();
    assert!(Topology::from_image(topo.to_image()).is_ok());

    let edit = |edge: usize, change: &dyn Fn(&mut EdgeImage)| {
        let mut image = topo.to_image();
        change(&mut image.edges.items[edge]);
        image
    };
    let at = |edge: usize| format!("live edge {edge}: ");

    refused(
        edit(open, &|e| e.trim = Some((OPEN.0 + 0.25, OPEN.1 + 0.25))),
        "trim start lies",
    );
    refused(
        edit(open, &|e| e.trim = Some((OPEN.0, OPEN.1 + 0.25))),
        "trim end lies",
    );
    refused(
        edit(closed, &|e| {
            e.trim = Some((CLOSED.0 + 0.25, CLOSED.1 + 0.25));
        }),
        "trim start lies",
    );
    refused(edit(open, &|e| e.trim = Some((OPEN.1, OPEN.0))), &at(open));
    refused(edit(open, &|e| e.curve = curve(-1.0)), "trim start lies");
    refused(edit(closed, &|e| e.curve = curve(1.0)), "trim start lies");
    refused(
        edit(open, &|e| std::mem::swap(&mut e.start, &mut e.end)),
        "trim start lies",
    );
    refused(edit(open, &|e| e.end = stray), "trim end lies");
    // Authority is checked too: past one period, or no trim at all.
    refused(
        edit(open, &|e| e.trim = Some((OPEN.0, OPEN.0 + 7.0))),
        "no authority on its loop",
    );
    refused(edit(closed, &|e| e.trim = None), "needs an explicit trim");
}

/// The effective tolerance is the edge's, else the larger vertex
/// tolerance, and every tolerance it reads is finite, non-negative and
/// within the entity bound.
#[test]
fn section_tolerances_are_bounded_and_effective() {
    let mut topo = Topology::new();
    let edge = add_section(&mut topo, 1.0, OPEN, false, None).index();
    let start = topo
        .edge(topo.edges().id_from_index(edge).unwrap())
        .unwrap()
        .start()
        .index();
    let bad = [
        f64::NAN,
        f64::INFINITY,
        -1e-7,
        -0.0,
        2.0 * DEFAULT_MAX_ENTITY_TOLERANCE,
    ];
    for value in bad {
        let mut image = topo.to_image();
        image.vertices.items[start] = Vertex::new(image.vertices.items[start].point(), value);
        refused(image, "start vertex tolerance");
        let mut image = topo.to_image();
        image.edges.items[edge].tolerance = Some(value);
        refused(image, "own tolerance");
    }

    // The start vertex moved 5e-5 along x: within an 8e-5 tolerance (the
    // edge's, or the larger vertex's), beyond the default 1e-7.
    let moved = |image: &mut TopologyImage| {
        let vertex = &image.vertices.items[start];
        let point = vertex.point() + Vec3::new(5e-5, 0.0, 0.0);
        image.vertices.items[start] = Vertex::new(point, vertex.tolerance());
    };
    let mut image = topo.to_image();
    moved(&mut image);
    refused(image, "beyond the effective tolerance");
    let mut image = topo.to_image();
    moved(&mut image);
    image.edges.items[edge].tolerance = Some(8e-5);
    assert!(Topology::from_image(image).is_ok());
    let mut image = topo.to_image();
    moved(&mut image);
    let end = image.edges.items[edge].end;
    image.vertices.items[end] = Vertex::new(image.vertices.items[end].point(), 8e-5);
    assert!(Topology::from_image(image).is_ok());
    // The edge's own tolerance wins over a looser vertex's.
    let mut image = topo.to_image();
    moved(&mut image);
    image.vertices.items[end] = Vertex::new(image.vertices.items[end].point(), 8e-5);
    image.edges.items[edge].tolerance = Some(1e-6);
    refused(image, "beyond the effective tolerance 0.000001");
}

/// A retired section edge is a tombstone: its ends are not certified (a
/// vertex it shared moved after it was retired), it stays retired, and no
/// handle reaches it.
#[test]
fn section_tombstones_are_not_certified_or_revived() {
    let mut topo = Topology::new();
    let section = carrier(1.0);
    let start = topo.add_vertex(Vertex::new(section.evaluate(OPEN.0), 1e-7));
    let end = topo.add_vertex(Vertex::new(section.evaluate(OPEN.1), 1e-7));
    let checkpoint = topo.clone();
    let mut edge = Edge::new(start, end, curve(1.0));
    edge.set_trim(Some(OPEN));
    let edge = topo.add_edge(edge);
    topo.restore_preserving_handle_slots(&checkpoint);
    assert!(topo.edge(edge).is_err());
    topo.vertex_mut(start)
        .unwrap()
        .set_point(Point3::new(-50.0, 0.0, 0.0));

    let image = topo.to_image();
    assert!(!image.edges.live[edge.index()]);
    let copy = Topology::from_image(image).unwrap();
    assert!(copy.edge(edge).is_err());
    assert!(copy.edges().id_from_index(edge.index()).is_none());

    // A tombstone whose trim was shifted is not read either, and stays dead.
    let mut image = topo.to_image();
    image.edges.items[edge.index()].trim = Some((OPEN.0 + 0.25, OPEN.1 + 0.25));
    let copy = Topology::from_image(image).unwrap();
    assert!(copy.edge(edge).is_err());
    // Brought back to life by the image, it is certified like any edge.
    let mut image = topo.to_image();
    image.edges.live[edge.index()] = true;
    refused(image, "trim start lies");
}

/// Edges on other carriers keep their unchecked ends: a circle whose
/// vertices lie nowhere near its trim is admitted as before.
#[test]
fn other_carriers_are_not_certified_against_their_vertices() {
    let mut topo = Topology::new();
    let a = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(Point3::new(50.0, 0.0, 0.0), 1e-7));
    let circle = Circle3D::new(Point3::new(0.0, 0.0, 9.0), Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
    let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle));
    edge.set_trim(Some((0.25, 1.75)));
    topo.add_edge(edge);
    assert!(Topology::from_image(topo.to_image()).is_ok());
}
