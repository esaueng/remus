//! Placing a cavity that touches its region by points beside it
//! (`touching_hole_region`), against regions whose material the probes can
//! step across: a C-shaped region whose slot, 0.002 wide, holds a plate
//! 0.001 thick hugging a box cavity.
//!
//! The cavity's sample points lie in the slot, outside the C-shaped region,
//! so it never belongs there; probes a long cavity's step away from its
//! faces land in the C's two arms. The answer is read from closed form: the
//! cavity lies in the plate, or, with no plate, in no region at all.
//!
//! Regions nested in one another's voids, with a cavity touching the inner
//! one at the centres of its faces, at a convex corner or along a convex
//! edge turned 45° to the axes, at the origin and turned and moved out: the
//! classifier reads points on a region's shell either way (a box's corner
//! outside it), so the cavity goes to the innermost region only by readings
//! clear of each shell, never to an outer one.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_topology::edge::Edge;
use remus_topology::vertex::Vertex;
use remus_topology::wire::Wire;

use super::{
    EdgeCurve, Face, FaceId, FaceSurface, OrientedEdge, Point3, Shell, Solid, SolidId, Topology,
    Vec3, place_hole, shell_bounds, touching_hole_region,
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
fn c_shape(topo: &mut Topology) -> (SolidId, Vec<FaceId>) {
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
    prism(topo, &outline, 0.0, 10.0)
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
    let plate = prism(
        &mut topo,
        &rectangle(19.999, 1.0005, 70.001, 1.0015),
        3.999,
        6.001,
    );
    let hole = cavity(&mut topo);
    let faces = [c.1, plate.1];
    let regions = [c.0, plate.0];
    assert_eq!(
        touching_hole_region(&topo, &hole, &[0, 1], &faces, &regions).unwrap(),
        Some(1),
        "the cavity lies in the plate, not in the C round it"
    );
    // Read against the C alone, it is in no region.
    assert_eq!(
        touching_hole_region(&topo, &hole, &[0], &faces, &regions).unwrap(),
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
        touching_hole_region(&topo, &hole, &[0], &[c.1], &[c.0]).unwrap(),
        None,
        "a cavity in the slot is outside the C and must not be given to it"
    );
}

#[test]
fn a_cavity_well_inside_one_region_is_placed_there() {
    let mut topo = Topology::new();
    let c = c_shape(&mut topo);
    let block = prism(&mut topo, &rectangle(0.0, 0.0, 10.0, 10.0), 20.0, 30.0);
    let hole = prism(&mut topo, &rectangle(2.0, 3.0, 7.0, 8.0), 22.0, 27.0).1;
    assert_eq!(
        touching_hole_region(&topo, &hole, &[0, 1], &[c.1, block.1], &[c.0, block.0]).unwrap(),
        Some(1)
    );
}

// ── Nested regions ────────────────────────────────────────────────────────

/// A rigid placement of the nested-region fixtures: about the origin, or
/// turned about a skew axis and moved far out.
#[derive(Clone, Copy, Debug)]
enum Pose {
    Origin,
    Moved,
}

impl Pose {
    fn point(self, x: f64, y: f64, z: f64) -> Point3 {
        match self {
            Self::Origin => Point3::new(x, y, z),
            Self::Moved => {
                // Rodrigues' rotation by 0.7 rad about (1, 2, 3), then a
                // move 1e3 out.
                let k = Vec3::new(1.0, 2.0, 3.0).normalize().unwrap();
                let v = Vec3::new(x, y, z);
                let (sin, cos) = 0.7f64.sin_cos();
                let turned = v * cos + k.cross(v) * sin + k * (k.dot(v) * (1.0 - cos));
                Point3::new(1e3, -2e3, 5e2) + turned
            }
        }
    }
}

/// The closed polyhedron on `points` with `faces` (each a cycle of point
/// indices counter-clockwise about its outward normal), every edge shared
/// by two faces. Returns the solid of its shell alone and its faces.
fn polyhedron(
    topo: &mut Topology,
    points: &[Point3],
    faces: &[&[usize]],
) -> (SolidId, Vec<FaceId>) {
    let vertices: Vec<_> = points
        .iter()
        .map(|&p| topo.add_vertex(Vertex::new(p, 1e-7)))
        .collect();
    let mut edges = std::collections::BTreeMap::new();
    let mut face_ids = Vec::new();
    for cycle in faces {
        let n = cycle.len();
        let mut uses = Vec::new();
        for i in 0..n {
            let (a, b) = (cycle[i], cycle[(i + 1) % n]);
            let key = (a.min(b), a.max(b));
            let edge = *edges.entry(key).or_insert_with(|| {
                topo.add_edge(Edge::new(vertices[key.0], vertices[key.1], EdgeCurve::Line))
            });
            uses.push(OrientedEdge::new(edge, a < b));
        }
        // Newell's normal.
        let mut normal = Vec3::new(0.0, 0.0, 0.0);
        for i in 0..n {
            let (p, q) = (points[cycle[i]], points[cycle[(i + 1) % n]]);
            normal += Vec3::new(
                (p.y() - q.y()) * (p.z() + q.z()),
                (p.z() - q.z()) * (p.x() + q.x()),
                (p.x() - q.x()) * (p.y() + q.y()),
            );
        }
        let normal = normal.normalize().unwrap();
        let d = normal.dot(points[cycle[0]] - Point3::new(0.0, 0.0, 0.0));
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        face_ids.push(topo.add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane { normal, d },
        )));
    }
    let shell = topo.add_shell(Shell::new(face_ids.clone()).unwrap());
    (topo.add_solid(Solid::new(shell, Vec::new())), face_ids)
}

/// The box `[lo, hi]³` placed by `pose`.
fn cube(topo: &mut Topology, pose: Pose, lo: f64, hi: f64) -> (SolidId, Vec<FaceId>) {
    let corner = |i: usize| {
        let pick = |bit: usize| if i & bit == 0 { lo } else { hi };
        pose.point(pick(1), pick(2), pick(4))
    };
    let points: Vec<_> = (0..8).map(corner).collect();
    polyhedron(
        topo,
        &points,
        &[
            &[0, 2, 3, 1],
            &[4, 5, 7, 6],
            &[0, 1, 5, 4],
            &[2, 6, 7, 3],
            &[0, 4, 6, 2],
            &[1, 3, 7, 5],
        ],
    )
}

/// The octahedron through the centres of the faces of `[lo, hi]³`, its
/// first vertex the centre of the bottom face: a cavity touching that box at
/// six points.
fn octahedron(topo: &mut Topology, pose: Pose, lo: f64, hi: f64) -> Vec<FaceId> {
    let mid = 0.5 * (lo + hi);
    let points = [
        pose.point(mid, mid, lo),
        pose.point(hi, mid, mid),
        pose.point(mid, hi, mid),
        pose.point(lo, mid, mid),
        pose.point(mid, lo, mid),
        pose.point(mid, mid, hi),
    ];
    polyhedron(
        topo,
        &points,
        &[
            &[0, 2, 1],
            &[0, 3, 2],
            &[0, 4, 3],
            &[0, 1, 4],
            &[5, 1, 2],
            &[5, 2, 3],
            &[5, 3, 4],
            &[5, 4, 1],
        ],
    )
    .1
}

/// The tetrahedron on `apex` and `base` (counter-clockwise seen from
/// `apex`), its first vertex `apex` when `apex_first`.
fn tetrahedron(
    topo: &mut Topology,
    apex: Point3,
    base: [Point3; 3],
    apex_first: bool,
) -> Vec<FaceId> {
    let points = [apex, base[0], base[1], base[2]];
    let sides: [&[usize]; 3] = [&[0, 1, 2], &[0, 2, 3], &[0, 3, 1]];
    let bottom: &[usize] = &[1, 3, 2];
    let faces: Vec<&[usize]> = if apex_first {
        vec![sides[0], sides[1], sides[2], bottom]
    } else {
        vec![bottom, sides[0], sides[1], sides[2]]
    };
    polyhedron(topo, &points, &faces).1
}

/// Where the assembler puts `hole` among the regions `regions` (solids of
/// their outer shells, with their faces) with touching results allowed:
/// the region's index, or `None` when it refuses.
fn place(topo: &Topology, hole: &[FaceId], regions: &[(SolidId, Vec<FaceId>)]) -> Option<usize> {
    let _guard = crate::gfa::TouchingResults::enter();
    let region_faces: Vec<Vec<FaceId>> = regions.iter().map(|(_, faces)| faces.clone()).collect();
    let region_solids: Vec<SolidId> = regions.iter().map(|&(solid, _)| solid).collect();
    let region_bounds: Vec<_> = region_faces
        .iter()
        .map(|faces| shell_bounds(topo, faces).unwrap())
        .collect();
    place_hole(topo, hole, &region_faces, &region_bounds, &region_solids).ok()
}

/// A cavity touching a region nested in another's void at its probe point
/// goes to the region it touches, or is refused; never to the outer one.
#[test]
fn a_cavity_touching_a_nested_region_at_its_probe_is_not_given_to_the_outer_region() {
    for pose in [Pose::Origin, Pose::Moved] {
        let mut topo = Topology::new();
        let outer = cube(&mut topo, pose, 0.0, 10.0);
        let inner = cube(&mut topo, pose, 3.0, 7.0);
        let hole = octahedron(&mut topo, pose, 3.0, 7.0);
        let placed = place(&topo, &hole, &[outer, inner]);
        assert_eq!(
            placed,
            Some(1),
            "{pose:?}: the cavity belongs to the inner region"
        );
    }
}

/// Three regions nested in one another's voids, a cavity touching the
/// innermost at six points: never given to an outer region.
#[test]
fn a_cavity_touching_the_innermost_of_three_nested_regions_is_not_given_to_an_outer_one() {
    for pose in [Pose::Origin, Pose::Moved] {
        let mut topo = Topology::new();
        let regions = [
            cube(&mut topo, pose, 0.0, 20.0),
            cube(&mut topo, pose, 2.0, 18.0),
            cube(&mut topo, pose, 6.0, 14.0),
        ];
        let hole = octahedron(&mut topo, pose, 6.0, 14.0);
        let placed = place(&topo, &hole, &regions);
        assert_eq!(
            placed,
            Some(2),
            "{pose:?}: the cavity belongs to the innermost region"
        );
    }
}

/// A cavity touching a nested region at one of its convex corners, or along
/// a convex edge turned 45° to the axes, read with its probe on the contact
/// and off it: never given to the outer region.
#[test]
fn a_cavity_touching_a_nested_region_at_a_convex_corner_or_edge_is_not_given_to_the_outer_region() {
    for pose in [Pose::Origin, Pose::Moved] {
        for apex_first in [true, false] {
            let p = |x, y, z| pose.point(x, y, z);
            // At the corner (7, 7, 7) of [3, 7]³.
            let mut topo = Topology::new();
            let outer = cube(&mut topo, pose, 0.0, 10.0);
            let inner = cube(&mut topo, pose, 3.0, 7.0);
            let hole = tetrahedron(
                &mut topo,
                p(7.0, 7.0, 7.0),
                [p(6.0, 4.0, 4.0), p(4.0, 6.0, 4.0), p(4.0, 4.0, 6.0)],
                apex_first,
            );
            let placed = place(&topo, &hole, &[outer, inner]);
            assert_eq!(
                placed,
                Some(1),
                "{pose:?}, apex first {apex_first}: the corner cavity belongs to the inner region"
            );

            // Along the vertical edge x = 7, y = 5 of a square turned 45°.
            let mut topo = Topology::new();
            let outer = cube(&mut topo, pose, 0.0, 10.0);
            let diamond = [
                p(5.0, 3.0, 3.0),
                p(7.0, 5.0, 3.0),
                p(5.0, 7.0, 3.0),
                p(3.0, 5.0, 3.0),
                p(5.0, 3.0, 7.0),
                p(7.0, 5.0, 7.0),
                p(5.0, 7.0, 7.0),
                p(3.0, 5.0, 7.0),
            ];
            let inner = polyhedron(
                &mut topo,
                &diamond,
                &[
                    &[0, 3, 2, 1],
                    &[4, 5, 6, 7],
                    &[0, 1, 5, 4],
                    &[1, 2, 6, 5],
                    &[2, 3, 7, 6],
                    &[3, 0, 4, 7],
                ],
            );
            let hole = tetrahedron(
                &mut topo,
                p(7.0, 5.0, 5.0),
                [p(5.0, 4.5, 4.0), p(5.0, 5.5, 4.5), p(4.5, 5.0, 6.0)],
                apex_first,
            );
            let placed = place(&topo, &hole, &[outer, inner]);
            assert_eq!(
                placed,
                Some(1),
                "{pose:?}, apex first {apex_first}: the edge cavity belongs to the inner region"
            );
        }
    }
}

/// The cavity's own reading (`touching_hole_region`) of a cavity touching a
/// nested region at a convex corner: the corner reads outside the region
/// (the classifier is not reliable on a shell), and the points beside it
/// along the axes land on the region's edges, so a reach read from them
/// ruled the region out and gave the cavity to the outer one. Read by the
/// distance to the region's carriers, the corner decides nothing, and the
/// cavity goes to the region it touches, held by the outer one.
#[test]
fn a_cavity_read_at_its_own_points_goes_to_the_nested_region_whose_corner_it_touches() {
    for pose in [Pose::Origin, Pose::Moved] {
        let p = |x, y, z| pose.point(x, y, z);
        for apex_first in [true, false] {
            let mut topo = Topology::new();
            let outer = cube(&mut topo, pose, 0.0, 10.0);
            let inner = cube(&mut topo, pose, 3.0, 7.0);
            let hole = tetrahedron(
                &mut topo,
                p(7.0, 7.0, 7.0),
                [p(6.0, 4.0, 4.0), p(4.0, 6.0, 4.0), p(4.0, 4.0, 6.0)],
                apex_first,
            );
            let _guard = crate::gfa::TouchingResults::enter();
            assert_eq!(
                touching_hole_region(
                    &topo,
                    &hole,
                    &[0, 1],
                    &[outer.1, inner.1],
                    &[outer.0, inner.0]
                )
                .unwrap(),
                Some(1),
                "{pose:?}, apex first {apex_first}"
            );
        }
    }
}
