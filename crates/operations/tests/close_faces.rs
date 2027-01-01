//! [`close_faces`] on faces of its caller: what it reports of those it
//! cannot use, and that it leaves the arena alone where it refuses.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_box;
use remus_operations::solidify::{CloseOptions, CloseRefusal, close_faces};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_planar_face;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// The faces of a block of 960, each with its own edges, moved by `by`.
/// Bottom, top and the four sides.
fn block(topo: &mut Topology, by: Vec3) -> Vec<FaceId> {
    let p = |i: usize| {
        let pick = |bit: usize, size: f64| if i & bit == 0 { 0.0 } else { size };
        Point3::new(pick(1, 12.0), pick(2, 10.0), pick(4, 8.0)) + by
    };
    [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [1, 3, 7, 5],
        [3, 2, 6, 7],
        [2, 0, 4, 6],
    ]
    .iter()
    .map(|corners| make_planar_face(topo, &corners.map(p), 1e-7).unwrap())
    .collect()
}

fn origin() -> Vec3 {
    Vec3::new(0.0, 0.0, 0.0)
}

#[test]
fn faces_become_a_solid_and_stay_as_they_are() {
    let mut topo = Topology::new();
    let faces = block(&mut topo, origin());
    let closed = close_faces(&mut topo, &faces, CloseOptions::new(0.01)).unwrap();
    assert_eq!((closed.solids.len(), closed.loose.len()), (1, 0));
    assert_eq!(
        [closed.open_edges, closed.openings, closed.new_faces],
        [0; 3]
    );
    let solid = closed.solids[0];
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
    assert!((solid_volume(&topo, solid, 0.1).unwrap() - 960.0).abs() < 1e-9);
    let made = solid_faces(&topo, solid).unwrap();
    assert!(faces.iter().all(|face| !made.contains(face)));
    // Each is known by the one it was made from, on the same surface.
    let (new, old): (Vec<FaceId>, Vec<FaceId>) = closed.sources.iter().copied().unzip();
    assert_eq!((new, old.len()), (made, faces.len()));
    assert!(faces.iter().all(|face| old.contains(face)));
    for &(new, old) in &closed.sources {
        let [new, old] = [new, old].map(|face| topo.face(face).unwrap().surface().clone());
        assert_eq!(format!("{new:?}"), format!("{old:?}"));
    }
    // A cover was made from none.
    let open = close_faces(
        &mut topo,
        &faces[1..],
        CloseOptions::new(0.01).with_max_openings(4),
    )
    .unwrap();
    assert_eq!((open.new_faces, open.sources.len()), (1, 5));
    // Read again they give the same.
    let again = close_faces(&mut topo, &faces, CloseOptions::new(0.01)).unwrap();
    assert_eq!(again.solids.len(), 1);
}

#[test]
fn faces_no_solid_uses_are_handed_back() {
    let mut topo = Topology::new();
    let mut faces = block(&mut topo, origin());
    let beside = block(&mut topo, Vec3::new(30.0, 0.0, 0.0));
    faces.extend(&beside[..2]);
    // One solid is there, so nothing is covered.
    let options = CloseOptions::new(0.01).with_max_openings(16);
    let closed = close_faces(&mut topo, &faces, options).unwrap();
    assert_eq!(closed.solids.len(), 1);
    assert_eq!(closed.loose, beside[..2]);
    assert_eq!(
        [closed.open_edges, closed.openings, closed.new_faces],
        [8, 0, 0]
    );
}

/// A sheet is no opening: covering it would only lay a second one on it.
#[test]
fn flat_sheets_are_not_covered() {
    let mut topo = Topology::new();
    let faces = block(&mut topo, origin());
    let options = CloseOptions::new(0.01).with_max_openings(16);
    let closed = close_faces(&mut topo, &faces[..1], options).unwrap();
    assert_eq!((closed.solids.len(), closed.loose.len()), (0, 1));
    assert_eq!(
        [closed.open_edges, closed.openings, closed.new_faces],
        [4, 0, 0]
    );
    let none = close_faces(&mut topo, &[], options).unwrap();
    assert_eq!((none.solids.len(), none.loose.len()), (0, 0));
}

#[test]
fn a_refusal_leaves_the_arena_as_it_was() {
    let mut topo = Topology::new();
    let mut faces = block(&mut topo, origin());
    faces.remove(1);
    let mut other = block(&mut topo, Vec3::new(30.0, 0.0, 0.0));
    other.remove(1);
    faces.extend(other);
    let solids = topo.solids().iter().count();
    let live = topo.faces().iter().count();
    let options = CloseOptions::new(0.01).with_max_openings(1);
    let refused = close_faces(&mut topo, &faces, options).unwrap_err();
    assert!(matches!(
        refused,
        CloseRefusal::TooManyOpenings { found: 2, limit: 1 }
    ));
    for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let refused = close_faces(&mut topo, &faces, CloseOptions::new(tolerance));
        assert!(matches!(
            refused,
            Err(CloseRefusal::InvalidTolerance { .. })
        ));
    }
    assert_eq!(topo.solids().iter().count(), solids);
    assert_eq!(topo.faces().iter().count(), live);
}

/// The faces of a whole solid share their edges already.
#[test]
fn faces_that_share_their_edges_keep_them_apart_from_another_copy() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 12.0, 10.0, 8.0).unwrap();
    let faces = solid_faces(&topo, solid).unwrap();
    let closed = close_faces(&mut topo, &faces, CloseOptions::new(0.01)).unwrap();
    assert_eq!(closed.solids.len(), 1);
    assert_ne!(closed.solids[0], solid);
    assert_eq!(solid_faces(&topo, solid).unwrap(), faces);
}

/// How the arc of three quarters of a turn is stored, from a quarter turn to
/// a whole one.
#[derive(Debug, Clone, Copy)]
enum Arc {
    /// On a circle, the way it turns.
    Up,
    /// On a circle, from its far end back. Those two points taken for
    /// themselves bound the other quarter.
    Down,
    /// On a spline of two turns, which passes both ends twice: the part of
    /// its first or its second turn.
    Lap(u8),
    /// On a circle, without a trim.
    Untrimmed,
}

/// Radius and height of the part [`three_quarters`] makes.
const ROUND: (f64, f64) = (5.0, 8.0);

/// The arc at height `z`, whether it is stored from its near end to its far
/// end, and its trim.
fn arc(kind: Arc, z: f64) -> (EdgeCurve, bool, Option<(f64, f64)>) {
    let radius = ROUND.0;
    let circle = || {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let east = Vec3::new(1.0, 0.0, 0.0);
        let center = Point3::new(0.0, 0.0, z);
        EdgeCurve::Circle(Circle3D::new_with_ref(center, up, radius, east).unwrap())
    };
    match kind {
        Arc::Up => (circle(), true, Some((FRAC_PI_2, TAU))),
        Arc::Down => (circle(), false, Some((TAU, FRAC_PI_2))),
        Arc::Untrimmed => (circle(), true, None),
        Arc::Lap(lap) => {
            let square = [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1)];
            let square = [&square[..], &[(1, -1)]].concat();
            let points = (0..17)
                .map(|index| {
                    let (x, y) = square[index % 8];
                    Point3::new(f64::from(x) * radius, f64::from(y) * radius, z)
                })
                .collect();
            let weights = (0..17)
                .map(|index| if index % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 })
                .collect();
            let mut knots = vec![0.0];
            knots.extend((0..=8).flat_map(|quarter| [f64::from(quarter); 2]));
            knots.push(8.0);
            let curve = NurbsCurve::new(2, knots, points, weights).unwrap();
            let first = f64::from(lap) * 4.0;
            let trim = (first + 1.0, first + 4.0);
            (EdgeCurve::NurbsCurve(curve), true, Some(trim))
        }
    }
}

/// The faces of a round part with a quarter cut out, each with its own
/// edges: two flat ends whose arcs are `ends`, the wall whose arcs are
/// `wall`, and the two sides of the cut.
fn three_quarters(topo: &mut Topology, ends: Arc, wall: Arc) -> Vec<FaceId> {
    let (radius, height) = ROUND;
    // Axis, near end and far end of the arc; below, then above.
    let point = |corner: usize| {
        let (x, y) = [(0.0, 0.0), (0.0, radius), (radius, 0.0)][corner % 3];
        Point3::new(x, y, if corner < 3 { 0.0 } else { height })
    };
    let mut face = |sides: &[(usize, usize)], arcs: Arc, surface: FaceSurface| {
        let corners: Vec<_> = (0..6)
            .map(|corner| topo.add_vertex(Vertex::new(point(corner), 1e-7)))
            .collect();
        let mut uses = Vec::new();
        for &(from, to) in sides {
            let is_arc = from / 3 == to / 3 && from % 3 != 0 && to % 3 != 0;
            let (edge, forward) = if is_arc {
                let (curve, runs_up, trim) = arc(arcs, point(from).z());
                let goes_up = from % 3 == 1;
                let forward = goes_up == runs_up;
                let (start, end) = if forward { (from, to) } else { (to, from) };
                let mut edge = Edge::new(corners[start], corners[end], curve);
                edge.set_trim(trim);
                (edge, forward)
            } else {
                let edge = Edge::new(corners[from], corners[to], EdgeCurve::Line);
                (edge, true)
            };
            uses.push(OrientedEdge::new(topo.add_edge(edge), forward));
        }
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        topo.add_face(Face::new(wire, Vec::new(), surface))
    };
    let plane = |normal: Vec3, d: f64| FaceSurface::Plane { normal, d };
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let round = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), axis, radius).unwrap();
    vec![
        face(&[(0, 1), (1, 2), (2, 0)], ends, plane(axis, 0.0)),
        face(&[(3, 4), (4, 5), (5, 3)], ends, plane(axis, height)),
        face(
            &[(1, 2), (2, 5), (5, 4), (4, 1)],
            wall,
            FaceSurface::Cylinder(round),
        ),
        face(
            &[(0, 3), (3, 5), (5, 2), (2, 0)],
            ends,
            plane(Vec3::new(0.0, 1.0, 0.0), 0.0),
        ),
        face(
            &[(0, 1), (1, 4), (4, 3), (3, 0)],
            ends,
            plane(Vec3::new(1.0, 0.0, 0.0), 0.0),
        ),
    ]
}

/// An edge is the part of its curve its trim states, however else its two
/// ends could be joined along the curve.
#[test]
fn arcs_are_read_by_their_trims() {
    let volume = 0.75 * PI * ROUND.0 * ROUND.0 * ROUND.1;
    let kinds = [Arc::Up, Arc::Down, Arc::Lap(0), Arc::Lap(1)];
    for ends in kinds {
        for wall in kinds {
            let mut topo = Topology::new();
            let faces = three_quarters(&mut topo, ends, wall);
            let closed = close_faces(&mut topo, &faces, CloseOptions::new(0.01))
                .unwrap_or_else(|refused| panic!("{ends:?} {wall:?}: {refused}"));
            assert_eq!(
                [closed.solids.len(), closed.loose.len(), closed.new_faces],
                [1, 0, 0],
                "{ends:?} {wall:?}"
            );
            let solid = closed.solids[0];
            assert!(validate_solid(&topo, solid).unwrap().is_valid());
            let made = solid_volume(&topo, solid, 0.01).unwrap();
            assert!(
                (made / volume - 1.0).abs() < 1e-6,
                "{ends:?} {wall:?}: {made} of {volume}"
            );
        }
    }
}

/// Two points of a circle bound two arcs. Which one is meant is not guessed.
#[test]
fn an_arc_without_a_trim_is_refused() {
    let mut topo = Topology::new();
    let faces = three_quarters(&mut topo, Arc::Up, Arc::Untrimmed);
    let count = |topo: &Topology| {
        [
            topo.vertices().iter().count(),
            topo.edges().iter().count(),
            topo.faces().iter().count(),
            topo.solids().iter().count(),
        ]
    };
    let before = count(&topo);
    let refused = close_faces(&mut topo, &faces, CloseOptions::new(0.01)).unwrap_err();
    assert!(matches!(refused, CloseRefusal::Operation(_)), "{refused}");
    assert!(refused.to_string().contains("which part of its curve"));
    assert_eq!(count(&topo), before);
}

/// A flat face with its own edges.
fn flat(topo: &mut Topology, corners: &[(f64, f64, f64)]) -> FaceId {
    let corners: Vec<_> = corners
        .iter()
        .map(|&(x, y, z)| Point3::new(x, y, z))
        .collect();
    make_planar_face(topo, &corners, 1e-7).unwrap()
}

/// Faces stacked on each other are all near each other. They are refused
/// long before the square of them is looked at, and the arena stays as it
/// was. No pair is stored, so that what this takes is time alone.
#[test]
fn faces_stacked_on_each_other_are_refused_by_what_they_cost() {
    for step in [0.0, 1e-7] {
        let mut topo = Topology::new();
        let faces: Vec<_> = (0..3000)
            .map(|index| {
                let z = f64::from(index) * step;
                flat(&mut topo, &[(0.0, 0.0, z), (10.0, 0.0, z), (0.0, 10.0, z)])
            })
            .collect();
        let before = [
            topo.vertices().iter().count(),
            topo.edges().iter().count(),
            topo.faces().iter().count(),
        ];
        let options = CloseOptions::new(0.01).with_max_openings(16);
        let refused = close_faces(&mut topo, &faces, options).unwrap_err();
        let CloseRefusal::LimitExceeded { limit, .. } = refused else {
            panic!("{step}: {refused}");
        };
        // Each of 18,000 ends lies near each of 9,000 edges.
        assert!(limit < 18_000 * 9_000 / 5, "{step}: {limit}");
        let after = [
            topo.vertices().iter().count(),
            topo.edges().iter().count(),
            topo.faces().iter().count(),
        ];
        assert_eq!(after, before);
    }
}

/// The same faces beside each other, and a part of many faces, cost little.
#[test]
fn many_faces_that_lie_apart_are_joined() {
    let mut topo = Topology::new();
    let sheets: Vec<_> = (0..10_000)
        .map(|index| {
            let z = f64::from(index) * 0.1;
            flat(&mut topo, &[(0.0, 0.0, z), (10.0, 0.0, z), (0.0, 10.0, z)])
        })
        .collect();
    let closed = close_faces(&mut topo, &sheets, CloseOptions::new(0.01)).unwrap();
    assert_eq!((closed.solids.len(), closed.loose.len()), (0, 10_000));

    // A cube of 10 whose sides are 40 by 40 squares each.
    let mut topo = Topology::new();
    let mut squares = Vec::new();
    for side in 0..6 {
        for row in 0..40 {
            for column in 0..40 {
                let corner = |right: i32, up: i32| {
                    let (a, b) = (f64::from(row + right) / 4.0, f64::from(column + up) / 4.0);
                    match side {
                        0 => (a, b, 0.0),
                        1 => (a, b, 10.0),
                        2 => (0.0, a, b),
                        3 => (10.0, a, b),
                        4 => (a, 0.0, b),
                        _ => (a, 10.0, b),
                    }
                };
                let corners = [corner(0, 0), corner(1, 0), corner(1, 1), corner(0, 1)];
                squares.push(flat(&mut topo, &corners));
            }
        }
    }
    let closed = close_faces(&mut topo, &squares, CloseOptions::new(0.01)).unwrap();
    assert_eq!((closed.solids.len(), closed.loose.len()), (1, 0));
    let volume = solid_volume(&topo, closed.solids[0], 0.1).unwrap();
    assert!((volume - 1000.0).abs() < 1e-9, "{volume}");
}

/// One opening of many edges is one cover, and many openings at one corner
/// are told apart, neither by trying one edge against all others.
#[test]
fn openings_of_many_edges_and_many_at_one_corner_are_found() {
    let sides = 3000;
    let around = |index: i32, z: f64| {
        let angle = TAU * f64::from(index % sides) / f64::from(sides);
        (100.0 * angle.cos(), 100.0 * angle.sin(), z)
    };
    let mut topo = Topology::new();
    let bottom: Vec<_> = (0..sides).map(|index| around(index, 0.0)).collect();
    let mut faces = vec![flat(&mut topo, &bottom)];
    for index in 0..sides {
        let (a, b) = (around(index, 0.0), around(index + 1, 0.0));
        let (c, d) = (around(index + 1, 5.0), around(index, 5.0));
        faces.push(flat(&mut topo, &[a, b, c, d]));
    }
    let options = CloseOptions::new(0.01).with_max_openings(16);
    let closed = close_faces(&mut topo, &faces, options).unwrap();
    assert_eq!(
        [closed.solids.len(), closed.openings, closed.new_faces],
        [1, 1, 1]
    );
    let exact = f64::from(sides) * 100.0 * 100.0 * (TAU / f64::from(sides)).sin() / 2.0 * 5.0;
    let volume = solid_volume(&topo, closed.solids[0], 0.1).unwrap();
    assert!((volume / exact - 1.0).abs() < 1e-9, "{volume} of {exact}");

    // Spikes that meet in their tips, each without one of its sides.
    let mut topo = Topology::new();
    let mut faces = Vec::new();
    let tip = (0.0, 0.0, 0.0);
    for index in 0..1000 {
        let (a, b) = (around(3 * index, 0.0), around(3 * index + 2, 0.0));
        let top = around(3 * index + 1, 1.0);
        faces.push(flat(&mut topo, &[a, b, top]));
        faces.push(flat(&mut topo, &[tip, a, top]));
        faces.push(flat(&mut topo, &[tip, b, top]));
    }
    let refused = close_faces(&mut topo, &faces, options).unwrap_err();
    assert!(
        matches!(
            refused,
            CloseRefusal::TooManyOpenings {
                found: 1000,
                limit: 16
            }
        ),
        "{refused}"
    );
}
