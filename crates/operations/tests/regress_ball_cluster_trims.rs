//! Points on the faces of solids made of balls alone.
//!
//! The side of a sphere face was read from a flat face that shares an edge
//! with it. A cluster of balls has none, and `surface_point_in_face` then read
//! the face by its chorded boundary projected onto one plane, which does not
//! bound a strongly curved patch: points were put on the wrong side, and
//! distances to the solid went to an edge instead of the face.
//!
//! The solids are built here from the balls' own circles and corners, not by a
//! boolean. Oracles: a point of one ball is on the boundary of the union where
//! it lies in no other ball, and of what they share where it lies in every
//! other. From outside, the nearest point of the union is that of the nearest
//! ball.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::TAU;

use remus_check::classify::{
    ClassifyOptions, PointClassification, PreparedFaceTrim, classify_point, surface_point_in_face,
};
use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::distance::{point_to_solid_batch, point_to_solid_distance};
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::{Shell, ShellId};
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

type Ball = (Point3, f64);

/// Balls whose union, also of the first few, leaves each one face with one
/// loop.
const JOINED: [Ball; 7] = [
    (Point3::new(0.3, 1.1, -1.2), 2.8),
    (Point3::new(-1.0, -2.5, 2.3), 2.6),
    (Point3::new(2.5, -1.8, 0.1), 2.9),
    (Point3::new(-0.4, 0.8, 1.2), 2.9),
    (Point3::new(2.5, -2.1, -1.2), 2.5),
    (Point3::new(1.1, 1.0, 2.0), 2.6),
    (Point3::new(1.1, -0.7, -0.8), 2.5),
];

/// Balls that all share a middle.
const CROSSED: [Ball; 5] = [
    (Point3::new(0.9, -0.1, 0.6), 2.6),
    (Point3::new(-0.8, 1.3, -0.3), 3.1),
    (Point3::new(0.7, 1.0, 0.0), 2.7),
    (Point3::new(-1.2, -0.5, 0.7), 2.7),
    (Point3::new(0.0, -0.2, -0.5), 3.2),
];

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    /// All that any ball holds.
    Union,
    /// What every ball holds.
    Shared,
}

impl Kind {
    /// Whether a point of a ball's surface is on the boundary, by how deep in
    /// each other ball it lies.
    fn keeps(self, mut depths: impl Iterator<Item = f64>) -> bool {
        match self {
            Self::Union => depths.all(|depth| depth < 0.0),
            Self::Shared => depths.all(|depth| depth > 0.0),
        }
    }
}

/// How deep `point` lies in every ball but those in `leave`.
fn depths<'a>(
    balls: &'a [Ball],
    leave: &'a [usize],
    point: Point3,
) -> impl Iterator<Item = f64> + 'a {
    let others = balls.iter().enumerate();
    others
        .filter(|(i, _)| !leave.contains(i))
        .map(move |(_, &(centre, radius))| radius - (point - centre).length())
}

/// The two points three spheres share.
fn corners(balls: [Ball; 3]) -> Option<[Point3; 2]> {
    let [(a, ra), (b, rb), (c, rc)] = balls;
    let along = (b - a).normalize().ok()?;
    let far = (b - a).length();
    let i = (c - a).dot(along);
    let aside = (c - a) - along * i;
    let j = aside.length();
    let across = aside.normalize().ok()?;
    let x = (ra * ra - rb * rb + far * far) / (2.0 * far);
    let y = (ra * ra - rc * rc + i * i + j * j - 2.0 * i * x) / (2.0 * j);
    let height = (ra * ra - x * x - y * y).sqrt();
    let foot = a + along * x + across * y;
    let up = along.cross(across) * height;
    height.is_finite().then(|| [foot + up, foot - up])
}

/// The boundary of the balls' union, or of what they share: one face for each
/// ball, on the left of its loops, whichever way the shell faces.
fn shell_of(topo: &mut Topology, balls: &[Ball], kind: Kind, reversed: bool) -> ShellId {
    let count = balls.len();
    let mut met: Vec<([usize; 3], Point3, VertexId)> = Vec::new();
    for i in 0..count {
        for j in i + 1..count {
            for k in j + 1..count {
                for point in corners([balls[i], balls[j], balls[k]])
                    .into_iter()
                    .flatten()
                {
                    if kind.keeps(depths(balls, &[i, j, k], point)) {
                        let vertex = topo.add_vertex(Vertex::new(point, 1e-7));
                        met.push(([i, j, k], point, vertex));
                    }
                }
            }
        }
    }
    // Each ball's uses of the arcs that bound it: from, to, edge, forward.
    let mut uses: Vec<Vec<(VertexId, VertexId, EdgeId, bool)>> = vec![Vec::new(); count];
    for i in 0..count {
        for j in i + 1..count {
            let ((a, ra), (b, rb)) = (balls[i], balls[j]);
            let far = (b - a).length();
            let x = (ra * ra - rb * rb + far * far) / (2.0 * far);
            let normal = (b - a) * far.recip();
            let radius = (ra * ra - x * x).sqrt();
            let circle = Circle3D::new(a + normal * x, normal, radius).unwrap();
            let mut on: Vec<(f64, VertexId)> = met
                .iter()
                .filter(|(of, _, _)| of.contains(&i) && of.contains(&j))
                .map(|&(_, point, vertex)| (circle.project(point), vertex))
                .collect();
            on.compact_sort_by(|p, q| p.0.total_cmp(&q.0));
            if on.is_empty() {
                on.push((
                    0.0,
                    topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7)),
                ));
            }
            for (n, &(from, start)) in on.iter().enumerate() {
                let (to, end) = on[(n + 1) % on.len()];
                let to = if to > from { to } else { to + TAU };
                let middle = circle.evaluate(from.midpoint(to));
                if !kind.keeps(depths(balls, &[i, j], middle)) {
                    continue;
                }
                let mut arc = Edge::new(start, end, EdgeCurve::Circle(circle.clone()));
                arc.set_trim(Some((from, to)));
                let arc = topo.add_edge(arc);
                // The circle turns left round the second ball's centre, seen
                // from outside the first.
                let of_first = kind == Kind::Shared;
                for (ball, forward) in [(i, of_first), (j, !of_first)] {
                    let (a, b) = if forward { (start, end) } else { (end, start) };
                    uses[ball].push((a, b, arc, forward));
                }
            }
        }
    }
    let mut faces = Vec::new();
    for (&(centre, radius), mut left) in balls.iter().zip(uses) {
        let mut wires = Vec::new();
        while let Some((start, mut at, edge, forward)) = left.pop() {
            let mut wire = vec![OrientedEdge::new(edge, forward)];
            while at != start {
                let next = left.iter().position(|&(from, ..)| from == at).unwrap();
                let (_, to, edge, forward) = left.swap_remove(next);
                wire.push(OrientedEdge::new(edge, forward));
                at = to;
            }
            wires.push(topo.add_wire(Wire::new(wire, true).unwrap()));
        }
        if wires.is_empty() {
            continue;
        }
        let ball = FaceSurface::Sphere(SphericalSurface::new(centre, radius).unwrap());
        let mut face = Face::new(wires.remove(0), wires, ball);
        face.set_reversed(reversed);
        faces.push(topo.add_face(face));
    }
    topo.add_shell(Shell::new(faces).unwrap())
}

fn solid_of(topo: &mut Topology, balls: &[Ball], kind: Kind) -> SolidId {
    let shell = shell_of(topo, balls, kind, false);
    let solid = topo.add_solid(Solid::new(shell, Vec::new()));
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    solid
}

/// Points spread evenly over the unit ball's surface.
fn directions(count: u32) -> impl Iterator<Item = Vec3> {
    (0..count).map(move |i| {
        let z = 1.0 - (2.0 * f64::from(i) + 1.0) / f64::from(count);
        let turn = f64::from(i) * 2.399_963_229_728_653;
        let out = (1.0 - z * z).sqrt();
        Vec3::new(out * turn.cos(), out * turn.sin(), z)
    })
}

/// Holds every ball's surface to its face of `solid`.
fn assert_faces(topo: &Topology, solid: SolidId, balls: &[Ball], kind: Kind) {
    let (mut on, mut off) = (0, 0);
    for (i, &(centre, radius)) in balls.iter().enumerate() {
        let faces: Vec<FaceId> = solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&face| {
                matches!(topo.face(face).unwrap().surface(), FaceSurface::Sphere(s)
                    if (s.center() - centre).length() < 1e-9)
            })
            .collect();
        assert!(faces.len() <= 1);
        let Some(&face) = faces.first() else { continue };
        let trim = PreparedFaceTrim::new(topo, face).unwrap();
        for direction in directions(900) {
            let point = centre + direction * radius;
            if depths(balls, &[i], point).any(|depth| depth.abs() < 1e-3) {
                continue;
            }
            let expected = kind.keeps(depths(balls, &[i], point));
            let once = surface_point_in_face(topo, face, point).unwrap();
            let read = trim.contains(point).unwrap();
            assert_eq!((read, once), (expected, expected), "ball {i} at {point:?}");
            if expected { on += 1 } else { off += 1 }
        }
    }
    assert!(on > 100 && off > 30, "{on} on, {off} off");
}

#[test]
fn a_cluster_holds_the_points_no_other_ball_covers() {
    for count in 2..=JOINED.len() {
        let mut topo = Topology::new();
        let balls = &JOINED[..count];
        let cluster = solid_of(&mut topo, balls, Kind::Union);
        assert_faces(&topo, cluster, balls, Kind::Union);
    }
}

#[test]
fn what_balls_share_is_bounded_where_every_other_covers() {
    for count in 2..=CROSSED.len() {
        let mut topo = Topology::new();
        let balls = &CROSSED[..count];
        let core = solid_of(&mut topo, balls, Kind::Shared);
        assert_faces(&topo, core, balls, Kind::Shared);
    }
}

/// A void has a shell of reversed ball faces with no flat one, though its
/// block has; a mirrored cluster keeps the sides of its faces.
#[test]
fn a_void_and_a_mirror_image_read_alike() {
    let mut topo = Topology::new();
    let void = shell_of(&mut topo, &JOINED, Kind::Union, true);
    let block = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    transform_solid(&mut topo, block, &Mat4::translation(-10.0, -10.0, -10.0)).unwrap();
    let walls = topo.solid(block).unwrap().outer_shell();
    let hollow = topo.add_solid(Solid::new(walls, vec![void]));
    assert_faces(&topo, hollow, &JOINED, Kind::Union);

    let cluster = solid_of(&mut topo, &JOINED, Kind::Union);
    transform_solid(&mut topo, cluster, &Mat4::scale(-1.0, 1.0, 1.0)).unwrap();
    let turned = JOINED.map(|(c, r)| (Point3::new(-c.x(), c.y(), c.z()), r));
    assert_faces(&topo, cluster, &turned, Kind::Union);
}

#[test]
fn a_cluster_is_as_far_as_its_nearest_ball() {
    for count in 2..=JOINED.len() {
        let mut topo = Topology::new();
        let balls = &JOINED[..count];
        let cluster = solid_of(&mut topo, balls, Kind::Union);
        let middle = Point3::new(0.8, -0.4, 0.4);
        let points: Vec<Point3> = [6.5, 8.0, 20.0]
            .into_iter()
            .flat_map(|reach| directions(300).map(move |d| middle + d * reach))
            .collect();
        let batch = point_to_solid_batch(&topo, &points, cluster).unwrap();
        for (&point, answer) in points.iter().zip(&batch) {
            let expected = depths(balls, &[], point)
                .map(|depth| -depth)
                .fold(f64::INFINITY, f64::min);
            let once = point_to_solid_distance(&topo, point, cluster).unwrap();
            for read in [answer.distance, once.distance] {
                assert!(
                    (read - expected).abs() < 1e-9,
                    "{point:?}: {read} for {expected}"
                );
            }
        }
    }
}

#[test]
fn a_cluster_holds_what_any_ball_does() {
    let mut topo = Topology::new();
    let cluster = solid_of(&mut topo, &JOINED, Kind::Union);
    let options = ClassifyOptions::default();
    for reach in [0.5, 1.5, 2.5, 3.2, 4.0] {
        for direction in directions(200) {
            let point = Point3::new(0.8, -0.4, 0.4) + direction * reach;
            let deepest = depths(&JOINED, &[], point).fold(f64::NEG_INFINITY, f64::max);
            if deepest.abs() < 1e-3 {
                continue;
            }
            let expected = if deepest > 0.0 {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            let read = classify_point(&topo, cluster, point, &options).unwrap();
            assert_eq!(read, expected, "{point:?}");
        }
    }
}
