//! Placing a cavity that touches its region by points beside it
//! (`touching_hole_region`), against regions whose material the probes can
//! step across: a C-shaped region whose slot, 0.002 wide, holds a plate
//! 0.001 thick hugging a box cavity.
//!
//! The cavity's sample points lie in the slot, outside the C-shaped region,
//! so it never belongs there; probes a long cavity's step away from its
//! faces land in the C's two arms. The answer is read from closed form: the
//! cavity lies in the plate, or, with no plate, in no region at all.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_topology::edge::Edge;
use remus_topology::vertex::Vertex;
use remus_topology::wire::Wire;

use super::{
    EdgeCurve, Face, FaceId, FaceSurface, OrientedEdge, Point3, Shell, Solid, SolidId, Topology,
    Vec3, touching_hole_region,
};

/// The closed prism over `polygon` (counter-clockwise about +z) between
/// `z0` and `z1`, every face wound counter-clockwise about its outward
/// normal and every edge shared by two faces. Returns the solid of its
/// shell alone and its faces.
fn prism(topo: &mut Topology, polygon: &[(f64, f64)], z0: f64, z1: f64) -> (SolidId, Vec<FaceId>) {
    let n = polygon.len();
    let bottom: Vec<_> = polygon
        .iter()
        .map(|&(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, z0), 1e-7)))
        .collect();
    let top: Vec<_> = polygon
        .iter()
        .map(|&(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, z1), 1e-7)))
        .collect();
    let ring = |topo: &mut Topology, ring: &[_]| -> Vec<_> {
        (0..n)
            .map(|i| topo.add_edge(Edge::new(ring[i], ring[(i + 1) % n], EdgeCurve::Line)))
            .collect()
    };
    let bottom_edges = ring(topo, &bottom);
    let top_edges = ring(topo, &top);
    let verticals: Vec<_> = (0..n)
        .map(|i| topo.add_edge(Edge::new(bottom[i], top[i], EdgeCurve::Line)))
        .collect();
    let mut faces = Vec::new();
    let mut face = |topo: &mut Topology, uses: Vec<OrientedEdge>, normal: Vec3, on: Point3| {
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        let d = normal.dot(on - Point3::new(0.0, 0.0, 0.0));
        faces.push(topo.add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane { normal, d },
        )));
    };
    let bottom_uses = (0..n)
        .rev()
        .map(|i| OrientedEdge::new(bottom_edges[i], false))
        .collect();
    let at = |i: usize, z: f64| Point3::new(polygon[i].0, polygon[i].1, z);
    face(topo, bottom_uses, Vec3::new(0.0, 0.0, -1.0), at(0, z0));
    let top_uses = (0..n)
        .map(|i| OrientedEdge::new(top_edges[i], true))
        .collect();
    face(topo, top_uses, Vec3::new(0.0, 0.0, 1.0), at(0, z1));
    for i in 0..n {
        let j = (i + 1) % n;
        let (dx, dy) = (polygon[j].0 - polygon[i].0, polygon[j].1 - polygon[i].1);
        let normal = Vec3::new(dy, -dx, 0.0).normalize().unwrap();
        let uses = vec![
            OrientedEdge::new(bottom_edges[i], true),
            OrientedEdge::new(verticals[j], true),
            OrientedEdge::new(top_edges[i], false),
            OrientedEdge::new(verticals[i], false),
        ];
        face(topo, uses, normal, at(i, z0));
    }
    let shell = topo.add_shell(Shell::new(faces.clone()).unwrap());
    (topo.add_solid(Solid::new(shell, Vec::new())), faces)
}

fn rectangle(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<(f64, f64)> {
    vec![(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
}

/// A C: two arms `y ∈ [0, 1]` and `y ∈ [1.002, 2.002]` joined at
/// `x ∈ [90, 100]`, the slot `1 < y < 1.002` open for `x < 90`.
fn c_shape(topo: &mut Topology) -> SolidId {
    let outline = [
        (0.0, 0.0),
        (100.0, 0.0),
        (100.0, 2.002),
        (0.0, 2.002),
        (0.0, 1.002),
        (90.0, 1.002),
        (90.0, 1.0),
        (0.0, 1.0),
    ];
    prism(topo, &outline, 0.0, 10.0).0
}

/// The cavity: a box 50 long in the slot, `y ∈ [1.0007, 1.0013]`. Its
/// diagonal makes a step of 1e-4 of it (0.005) cross the slot into both
/// arms.
fn cavity(topo: &mut Topology) -> Vec<FaceId> {
    prism(topo, &rectangle(20.0, 1.0007, 70.0, 1.0013), 4.0, 6.0).1
}

#[test]
fn a_cavity_in_a_plate_in_a_slot_goes_to_the_plate() {
    let mut topo = Topology::new();
    let c = c_shape(&mut topo);
    // The plate hugs the cavity: 2e-4 thick beside it across the slot,
    // 1e-3 at its ends and above and below it.
    let (plate, _) = prism(
        &mut topo,
        &rectangle(19.999, 1.0005, 70.001, 1.0015),
        3.999,
        6.001,
    );
    let hole = cavity(&mut topo);
    let regions = [c, plate];
    assert_eq!(
        touching_hole_region(&topo, &hole, &[0, 1], &regions).unwrap(),
        Some(1),
        "the cavity lies in the plate, not in the C round it"
    );
    // Read against the C alone, it is in no region.
    assert_eq!(
        touching_hole_region(&topo, &hole, &[0], &regions).unwrap(),
        None,
        "the cavity lies in the C's slot, outside its material"
    );
}

#[test]
fn a_cavity_in_a_slot_with_no_plate_is_not_placed() {
    let mut topo = Topology::new();
    let c = c_shape(&mut topo);
    let hole = cavity(&mut topo);
    assert_eq!(
        touching_hole_region(&topo, &hole, &[0], &[c]).unwrap(),
        None,
        "a cavity in the slot is outside the C and must not be given to it"
    );
}

#[test]
fn a_cavity_well_inside_one_region_is_placed_there() {
    let mut topo = Topology::new();
    let c = c_shape(&mut topo);
    let (block, _) = prism(&mut topo, &rectangle(0.0, 0.0, 10.0, 10.0), 20.0, 30.0);
    let hole = prism(&mut topo, &rectangle(2.0, 3.0, 7.0, 8.0), 22.0, 27.0).1;
    assert_eq!(
        touching_hole_region(&topo, &hole, &[0, 1], &[c, block]).unwrap(),
        Some(1)
    );
}
