//! Meshes of faces that are straight along their parameter lines and twist.
//!
//! The interior grid of a NURBS face counted its lines from how the parameter
//! lines bend. A bilinear wall between two turned sections has none that do, so
//! it took one interior point and four triangles at any tolerance: the walls of
//! the loft below stood 3.33 off their surface where 0.2 was asked, and just as
//! far at 0.0125, with triangles 1.16 rad from facing as the surface does.
//!
//! Every body here is closed, its twist is asked for (turned sections, or nets
//! written down) and asserted, and its volume is known: the flux through each
//! polynomial patch, by a Gauss rule exact for it.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
#![allow(clippy::cast_precision_loss, clippy::cast_possible_truncation)]

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::projection::project_point_to_surface;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::loft::loft_with_connections;
use remus_operations::measure::face_area;
use remus_operations::tessellate::{
    TriangleMesh, boundary_edge_count, non_manifold_edge_count,
    tessellate_solid_grouped_sparse_display, tessellate_solid_grouped_with_tolerance,
    tessellate_with_tolerance,
};
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

const NO_DEFLECTION: f64 = 1e9;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mix(a: Point3, b: Point3, t: f64) -> Point3 {
    a + (b - a) * t
}

// ---------------------------------------------------------------- bodies

/// How a wall that is ruled between two rails is written down.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Net {
    /// One span each way.
    Plain,
    /// More spans, all on the same surface.
    Spans,
    /// Uneven weights that move the parameters along the lines and nothing else.
    Rational,
    /// The same with each weight this many times its neighbour's, along the
    /// rails and across them.
    Weights(f64, f64),
    /// Knots a thousand long.
    LongKnots,
    /// A larger surface, of which the wall's boundary keeps the middle.
    Wide,
}

/// The surface ruled between two rails of the same number of control points.
fn ruled(bottom: &[Point3], top: &[Point3], net: Net) -> NurbsSurface {
    let n = bottom.len();
    let degree = n - 1;
    let clamped = |degree: usize, inner: &[f64], end: f64| {
        let mut knots = vec![0.0; degree + 1];
        knots.extend_from_slice(inner);
        knots.extend(vec![end; degree + 1]);
        knots
    };
    let ones = |points: &[Vec<Point3>]| -> Vec<Vec<f64>> {
        points.iter().map(|row| vec![1.0; row.len()]).collect()
    };
    let plain: Vec<Vec<Point3>> = (0..n).map(|i| vec![bottom[i], top[i]]).collect();
    let (points, weights, knots_u, knots_v) = match net {
        Net::Plain => {
            let weights = ones(&plain);
            (
                plain,
                weights,
                clamped(degree, &[], 1.0),
                clamped(1, &[], 1.0),
            )
        }
        Net::LongKnots => {
            let weights = ones(&plain);
            (
                plain,
                weights,
                clamped(degree, &[], 1000.0),
                clamped(1, &[], 1000.0),
            )
        }
        Net::Spans => {
            assert_eq!(n, 2);
            let at = |u: f64, v: f64| mix(mix(bottom[0], bottom[1], u), mix(top[0], top[1], u), v);
            let points: Vec<Vec<Point3>> = [0.0, 0.3, 0.7, 1.0]
                .iter()
                .map(|&u| [0.0, 0.45, 1.0].iter().map(|&v| at(u, v)).collect())
                .collect();
            let weights = ones(&points);
            (
                points,
                weights,
                clamped(1, &[0.3, 0.7], 1.0),
                clamped(1, &[0.45], 1.0),
            )
        }
        Net::Rational | Net::Weights(..) => {
            assert_eq!(n, 2);
            let weights = if let Net::Weights(along, up) = net {
                vec![vec![1.0, up], vec![along, along * up]]
            } else {
                vec![vec![1.0, 0.4], vec![3.0, 1.2]]
            };
            (plain, weights, clamped(1, &[], 1.0), clamped(1, &[], 1.0))
        }
        Net::Wide => {
            assert_eq!(n, 2);
            let at = |u: f64, v: f64| mix(mix(bottom[0], bottom[1], u), mix(top[0], top[1], u), v);
            let points = vec![
                vec![at(-0.3, -0.2), at(-0.3, 1.4)],
                vec![at(1.5, -0.2), at(1.5, 1.4)],
            ];
            let weights = ones(&points);
            (points, weights, clamped(1, &[], 1.0), clamped(1, &[], 1.0))
        }
    };
    let degree_u = if knots_u.len() == 2 * n { degree } else { 1 };
    NurbsSurface::new(degree_u, 1, knots_u, knots_v, points, weights).unwrap()
}

/// Puts a body together from faces whose corners and edges are shared by place.
#[derive(Default)]
struct Builder {
    topo: Topology,
    vertices: Vec<(Point3, VertexId)>,
    edges: Vec<(Point3, Point3, EdgeId)>,
    faces: Vec<FaceId>,
}

impl Builder {
    fn vertex(&mut self, at: Point3) -> VertexId {
        if let Some(&(_, id)) = self
            .vertices
            .iter()
            .find(|(q, _)| (*q - at).length() < 1e-9)
        {
            return id;
        }
        let id = self.topo.add_vertex(Vertex::new(at, 1e-7));
        self.vertices.push((at, id));
        id
    }

    /// The edge along a rail: straight for two control points, else a Bézier.
    fn edge(&mut self, rail: &[Point3]) -> OrientedEdge {
        let (a, b) = (rail[0], *rail.last().unwrap());
        for &(from, to, id) in &self.edges {
            if (from - a).length() < 1e-9 && (to - b).length() < 1e-9 {
                return OrientedEdge::new(id, true);
            }
            if (from - b).length() < 1e-9 && (to - a).length() < 1e-9 {
                return OrientedEdge::new(id, false);
            }
        }
        let (start, end) = (self.vertex(a), self.vertex(b));
        let edge = if rail.len() == 2 {
            Edge::new(start, end, EdgeCurve::Line)
        } else {
            let mut knots = vec![0.0; rail.len()];
            knots.extend(vec![1.0; rail.len()]);
            let curve =
                NurbsCurve::new(rail.len() - 1, knots, rail.to_vec(), vec![1.0; rail.len()])
                    .unwrap();
            let mut edge = Edge::new(start, end, EdgeCurve::NurbsCurve(curve));
            edge.set_trim(Some((0.0, 1.0)));
            edge
        };
        let id = self.topo.add_edge(edge);
        self.edges.push((a, b, id));
        OrientedEdge::new(id, true)
    }

    fn face(&mut self, surface: FaceSurface, loops: &[Vec<Vec<Point3>>]) {
        let wires: Vec<_> = loops
            .iter()
            .map(|rails| {
                let edges = rails.iter().map(|rail| self.edge(rail)).collect();
                self.topo.add_wire(Wire::new(edges, true).unwrap())
            })
            .collect();
        let face = Face::new(wires[0], wires[1..].to_vec(), surface);
        self.faces.push(self.topo.add_face(face));
    }

    fn finish(mut self) -> (Topology, SolidId) {
        let shell = self.topo.add_shell(Shell::new(self.faces).unwrap());
        let solid = self.topo.add_solid(Solid::new(shell, vec![]));
        (self.topo, solid)
    }
}

fn reversed(rail: &[Point3]) -> Vec<Point3> {
    rail.iter().rev().copied().collect()
}

/// The rails of a square of `side` about the Z axis at height `z`, turned by
/// `turn`, counter-clockwise from above. With a `bulge` its first side bows out
/// by half of that, as a parabola.
fn section(side: f64, z: f64, turn: f64, bulge: f64) -> Vec<Vec<Point3>> {
    let h = side / 2.0;
    let (s, c) = turn.sin_cos();
    let place = |x: f64, y: f64| p(c.mul_add(x, -(s * y)), s.mul_add(x, c * y), z);
    let corners = [place(-h, -h), place(h, -h), place(h, h), place(-h, h)];
    let mut rails: Vec<Vec<Point3>> = (0..4)
        .map(|i| vec![corners[i], corners[(i + 1) % 4]])
        .collect();
    if bulge > 0.0 {
        rails[0].insert(1, place(0.0, -h - bulge));
    }
    rails
}

/// The straight sides of a wall, up from the ends of its lower rail.
fn wall_loop(bottom: &[Point3], top: &[Point3]) -> Vec<Vec<Point3>> {
    let last = bottom.len() - 1;
    vec![
        bottom.to_vec(),
        vec![bottom[last], top[last]],
        reversed(top),
        vec![top[0], bottom[0]],
    ]
}

/// A square prism whose upper section is turned by `turn`, with its volume.
/// With a `tunnel` a square hole runs from its first wall to the third, between
/// lines of the two, so that its own four walls twist as well.
fn prism(side: f64, height: f64, turn: f64, bulge: f64, net: Net, tunnel: bool) -> Prism {
    let (bottom, top) = (
        section(side, 0.0, 0.0, bulge),
        section(side, height, turn, bulge),
    );
    let mut body = Builder::default();
    let mut volume = 0.0;
    for (z, rails, up) in [(0.0, &bottom, false), (height, &top, true)] {
        let rails: Vec<Vec<Point3>> = if up {
            rails.clone()
        } else {
            rails.iter().rev().map(|rail| reversed(rail)).collect()
        };
        let sign = if up { 1.0 } else { -1.0 };
        let normal = Vec3::new(0.0, 0.0, sign);
        body.face(
            FaceSurface::Plane {
                normal,
                d: sign * z,
            },
            &[rails],
        );
    }
    volume += height * section_area(&top) / 3.0;
    let hole = [(0.35, 0.4), (0.35, 0.6), (0.65, 0.6), (0.65, 0.4)];
    let at = |wall: usize, (u, v): (f64, f64)| {
        mix(
            mix(bottom[wall][0], bottom[wall][1], u),
            mix(top[wall][0], top[wall][1], u),
            v,
        )
    };
    // The third wall runs the other way round, and sees the hole from behind.
    let (near, far) = (
        hole.map(|place| at(0, place)),
        hole.map(|(u, v)| at(2, (1.0 - u, v))),
    );
    let mut nets = Vec::new();
    for wall in 0..4 {
        let (lower, upper) = (&bottom[wall], &top[wall]);
        let net = if lower.len() == 2 { net } else { Net::Plain };
        let mut loops = vec![wall_loop(lower, upper)];
        volume += flux(&ruled(lower, upper, Net::Plain));
        if tunnel && wall % 2 == 0 {
            let ring: Vec<Point3> = if wall == 0 {
                near.to_vec()
            } else {
                far.iter().rev().copied().collect()
            };
            loops.push(
                (0..4)
                    .map(|i| vec![ring[i], ring[(i + 1) % 4]])
                    .collect::<Vec<_>>(),
            );
            // The piece of the wall the hole takes, the way the wall faces.
            volume -= flux(&ruled(&[ring[0], ring[3]], &[ring[1], ring[2]], Net::Plain));
        }
        nets.push((lower.clone(), upper.clone()));
        body.face(FaceSurface::Nurbs(ruled(lower, upper, net)), &loops);
    }
    if tunnel {
        for i in 0..4 {
            let j = (i + 1) % 4;
            let (lower, upper) = ([near[j], near[i]], [far[j], far[i]]);
            volume += flux(&ruled(&lower, &upper, Net::Plain));
            body.face(
                FaceSurface::Nurbs(ruled(&lower, &upper, net)),
                &[wall_loop(&lower, &upper)],
            );
            nets.push((lower.to_vec(), upper.to_vec()));
        }
    }
    let (topo, solid) = body.finish();
    Prism {
        topo,
        solid,
        volume,
        nets,
    }
}

struct Prism {
    topo: Topology,
    solid: SolidId,
    volume: f64,
    nets: Vec<(Vec<Point3>, Vec<Point3>)>,
}

/// How far the corners of a wall miss a parallelogram, off its middle plane:
/// four times what two flat triangles across it stand off it.
fn twist(lower: &[Point3], upper: &[Point3]) -> f64 {
    let (a, b) = (lower[0], *lower.last().unwrap());
    let (c, d) = (upper[0], *upper.last().unwrap());
    let normal = (d - a).cross(c - b).normalize().unwrap();
    ((a - b) - (c - d)).dot(normal).abs()
}

const GAUSS: [(f64, f64); 4] = [
    (0.069_431_844_202_973_71, 0.173_927_422_568_726_93),
    (0.330_009_478_207_571_87, 0.326_072_577_431_273_07),
    (0.669_990_521_792_428_1, 0.326_072_577_431_273_07),
    (0.930_568_155_797_026_3, 0.173_927_422_568_726_93),
];

/// A third of the flux of the position through a one-span polynomial patch over
/// `[0, 1]²`: its share of the volume of the body it bounds.
fn flux(surface: &NurbsSurface) -> f64 {
    let mut sum = 0.0;
    for (u, wu) in GAUSS {
        for (v, wv) in GAUSS {
            let d = surface.derivatives(u, v, 1);
            let at = surface.evaluate(u, v) - p(0.0, 0.0, 0.0);
            sum += wu * wv * at.dot(d[1][0].cross(d[0][1])) / 3.0;
        }
    }
    sum
}

/// The area of a one-span patch over `[0, 1]²`, by Gauss rules on 16 by 16 parts.
fn area(surface: &NurbsSurface) -> f64 {
    const PARTS: u32 = 16;
    let places: Vec<(f64, f64)> = (0..PARTS)
        .flat_map(|i| GAUSS.map(|(t, w)| ((f64::from(i) + t) / 16.0, w / 16.0)))
        .collect();
    let mut sum = 0.0;
    for &(u, wu) in &places {
        for &(v, wv) in &places {
            let d = surface.derivatives(u, v, 1);
            sum += wu * wv * d[1][0].cross(d[0][1]).length();
        }
    }
    sum
}

/// The area inside level rails, counter-clockwise.
fn section_area(rails: &[Vec<Point3>]) -> f64 {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let mut sum = 0.0;
    for rail in rails {
        let lifted: Vec<Point3> = rail.iter().map(|&q| q + up).collect();
        let wall = ruled(rail, &lifted, Net::Plain);
        for (u, w) in GAUSS {
            let at = wall.evaluate(u, 0.0);
            let along = wall.derivatives(u, 0.0, 1)[1][0];
            sum += w * at.x().mul_add(along.y(), -(at.y() * along.x())) / 2.0;
        }
    }
    sum
}

// ---------------------------------------------------------------- readings

/// What a mesh is to the exact faces it stands for.
#[derive(Debug, Default, Clone, Copy)]
struct Reading {
    /// Triangles, all told and on the NURBS face with the most.
    triangles: usize,
    most: usize,
    /// Farthest a point of a triangle of a NURBS face lies off its surface.
    distance: f64,
    /// Largest angle between such a triangle and the surface at a place of it.
    tilt: f64,
    open: usize,
    crowded: usize,
    volume: f64,
}

/// Reads the triangles of one NURBS face.
fn read_face(topo: &Topology, face: FaceId, mesh: &TriangleMesh, indices: &[u32], r: &mut Reading) {
    const PARTS: u32 = 4;
    let data = topo.face(face).unwrap();
    let FaceSurface::Nurbs(surface) = data.surface() else {
        return;
    };
    r.most = r.most.max(indices.len() / 3);
    for corners in indices.chunks_exact(3) {
        let [a, b, c] = [corners[0], corners[1], corners[2]].map(|i| mesh.positions[i as usize]);
        let mut facing = (b - a).cross(c - a).normalize().unwrap();
        if data.is_reversed() {
            facing = -facing;
        }
        for i in 0..=PARTS {
            for j in 0..=PARTS - i {
                let part = |k: u32| f64::from(k) / f64::from(PARTS);
                let place = a + (b - a) * part(i) + (c - a) * part(j);
                let foot = project_point_to_surface(surface, place, 1e-7).unwrap();
                let normal = surface.normal(foot.u, foot.v).unwrap();
                r.distance = r.distance.max(foot.distance);
                r.tilt = r.tilt.max(facing.dot(normal).clamp(-1.0, 1.0).acos());
            }
        }
    }
}

fn enclosed(mesh: &TriangleMesh) -> f64 {
    let at = |i: u32| mesh.positions[i as usize] - p(0.0, 0.0, 0.0);
    mesh.indices
        .chunks_exact(3)
        .map(|t| at(t[0]).dot(at(t[1]).cross(at(t[2]))) / 6.0)
        .sum()
}

fn read(topo: &Topology, solid: SolidId, deflection: f64, turn: f64, sparse: bool) -> Reading {
    let (mesh, offsets) = if sparse {
        tessellate_solid_grouped_sparse_display(topo, solid, deflection, turn)
    } else {
        tessellate_solid_grouped_with_tolerance(topo, solid, deflection, turn)
    }
    .unwrap();
    let mut reading = Reading {
        triangles: mesh.indices.len() / 3,
        open: boundary_edge_count(&mesh),
        crowded: non_manifold_edge_count(&mesh),
        volume: enclosed(&mesh),
        ..Reading::default()
    };
    for (i, &face) in solid_faces(topo, solid).unwrap().iter().enumerate() {
        let range = offsets[i] as usize..offsets[i + 1] as usize;
        read_face(topo, face, &mesh, &mesh.indices[range], &mut reading);
    }
    reading
}

/// The mesh is closed and every triangle of it faces as its face does.
fn assert_sound(reading: &Reading, what: &str) {
    assert_eq!(
        (reading.open, reading.crowded),
        (0, 0),
        "{what}: {reading:?}"
    );
    assert!(
        reading.tilt < std::f64::consts::FRAC_PI_2,
        "{what}: a triangle faces the wrong way: {reading:?}"
    );
}

/// Holds a twisted body to a chord limit alone and to a turn limit alone, at
/// sizes relative to `scale`. The turn limit caps the turn of the surface along
/// each side of a cell, so a triangle across one may tilt by it twice. A wall
/// that bends as well may do both by what the `untwisted` body does: the chords
/// of a spline rim are counted for the bending of all of it, and stray by a
/// little more than the deflection where it bends most.
fn assert_follows_its_limits(body: &Prism, untwisted: Option<&Prism>, scale: f64, what: &str) {
    let walls: f64 = body
        .nets
        .iter()
        .map(|(lower, upper)| area(&ruled(lower, upper, Net::Plain)))
        .sum();
    let mut last = f64::INFINITY;
    for deflection in [0.2, 0.05, 0.0125].map(|d| d * scale) {
        for sparse in [false, true] {
            let r = read(&body.topo, body.solid, deflection, 0.0, sparse);
            assert_sound(&r, what);
            let bend = untwisted.map_or(0.0, |body| {
                read(&body.topo, body.solid, deflection, 0.0, sparse).distance
            });
            assert!(
                r.distance <= deflection.max(bend) * 1.001,
                "{what}: {r:?} at {deflection}"
            );
            // No more than a layer that deep over the walls: it shrinks as the
            // deflection does, if not at every step, as its two sides cancel.
            last = (r.volume - body.volume).abs();
            assert!(last <= deflection * walls, "{what}: volume {last} off");
        }
    }
    let part = last / body.volume;
    assert!(part < 2e-4, "{what}: volume still {part} of itself off");
    for turn in [0.35, 0.12] {
        let r = read(&body.topo, body.solid, NO_DEFLECTION, turn, false);
        assert_sound(&r, what);
        let bend = untwisted.map_or(0.0, |body| {
            read(&body.topo, body.solid, NO_DEFLECTION, turn, false).tilt
        });
        assert!(r.tilt <= bend + 2.0 * turn, "{what}: {r:?} at {turn}");
    }
}

// ---------------------------------------------------------------- tests

/// The body of the report's kind, by the loft: two squares, the upper turned by
/// more than a quarter, corner joined to the corner it is asked to.
///
/// Before the fix each wall had four triangles at every deflection, and was
/// 3.33 off at the first of them (scale 1).
#[test]
fn a_loft_between_turned_squares_follows_its_walls() {
    for scale in [1.0, 0.01, 100.0] {
        let (side, height, turn) = (40.0 * scale, 50.0 * scale, 1.9);
        let mut topo = Topology::new();
        let mut profiles = Vec::new();
        let mut starts = Vec::new();
        let mut rails = Vec::new();
        for (z, turn) in [(0.0, 0.0), (height, turn)] {
            let section = section(side, z, turn, 0.0);
            let corners: Vec<Point3> = section.iter().map(|rail| rail[0]).collect();
            let wire = make_polygon_wire(&mut topo, &corners, 1e-7).unwrap();
            let normal = Vec3::new(0.0, 0.0, 1.0);
            let plane = FaceSurface::Plane { normal, d: z };
            profiles.push(topo.add_face(Face::new(wire, vec![], plane)));
            starts.push(corners[0]);
            rails.push(section);
        }
        let solid = loft_with_connections(&mut topo, &profiles, &starts, false).unwrap();
        let nets: Vec<_> = rails[0]
            .iter()
            .cloned()
            .zip(rails[1].iter().cloned())
            .collect();
        for (lower, upper) in &nets {
            assert!(twist(lower, upper) > 0.5 * side, "the walls do not twist");
        }
        let walls = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
            .count();
        assert_eq!(walls, 4);
        // The section between is a square of the mean of the two turns.
        let volume = height * side * side * (2.0 + turn.cos()) / 3.0;
        let body = Prism {
            topo,
            solid,
            volume,
            nets,
        };
        assert_follows_its_limits(&body, None, scale, &format!("loft at {scale}"));
    }
}

/// A square run up to a circle of 32 chords turned by more than a third of a
/// turn: narrow walls, which face well before they lie within the deflection.
/// What keeps triangles from getting flat beside an outline that bends must not
/// hold them beside one that is straight.
#[test]
fn a_loft_from_a_square_to_a_round_keeps_its_narrow_walls_within() {
    const SIDE: u32 = 8;
    let mut topo = Topology::new();
    let (mut profiles, mut starts) = (Vec::new(), Vec::new());
    let mut square = Vec::new();
    for rail in section(40.0, 0.0, 0.0, 0.0) {
        let (from, to) = (rail[0], rail[rail.len() - 1]);
        square.extend((0..SIDE).map(|i| mix(from, to, f64::from(i) / f64::from(SIDE))));
    }
    let first = square[0].y().atan2(square[0].x()) - 0.75 * std::f64::consts::PI;
    let round = (0..4 * SIDE).map(|i| {
        let at = first + f64::from(i) * std::f64::consts::TAU / f64::from(4 * SIDE);
        p(12.0 * at.cos(), 12.0 * at.sin(), 50.0)
    });
    let rails = [square.clone(), round.collect()];
    for (corners, z) in rails.iter().zip([0.0, 50.0]) {
        let wire = make_polygon_wire(&mut topo, corners, 1e-7).unwrap();
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let plane = FaceSurface::Plane { normal, d: z };
        profiles.push(topo.add_face(Face::new(wire, vec![], plane)));
        starts.push(corners[0]);
    }
    let solid = loft_with_connections(&mut topo, &profiles, &starts, false).unwrap();
    for i in 0..square.len() {
        let next = (i + 1) % square.len();
        let [lower, upper] = [&rails[0], &rails[1]].map(|rail| [rail[i], rail[next]]);
        assert!(twist(&lower, &upper) > 0.5, "wall {i} does not twist");
    }
    for deflection in [1.0, 0.2, 0.1, 0.05, 0.02] {
        let r = read(&topo, solid, deflection, 0.35, false);
        assert_sound(&r, "square to round");
        assert!(r.distance <= deflection * 1.001, "{r:?} at {deflection}");
        assert!(r.tilt <= 0.7, "{r:?} at {deflection}");
    }
}

/// The same surface written down in other ways takes no more and no fewer
/// triangles than it needs: not by its knots, spans or weights.
#[test]
fn a_wall_straight_both_ways_follows_however_it_is_written() {
    let mut most = Vec::new();
    for net in [
        Net::Plain,
        Net::Spans,
        Net::Rational,
        Net::LongKnots,
        Net::Wide,
    ] {
        let body = prism(40.0, 50.0, 1.1, 0.0, net, false);
        for (lower, upper) in &body.nets {
            assert!(twist(lower, upper) > 10.0, "{net:?} does not twist");
        }
        assert_follows_its_limits(&body, None, 1.0, &format!("{net:?}"));
        most.push(read(&body.topo, body.solid, 0.05, 0.12, false).most);
    }
    assert_eq!(most[0], most[3], "knot units changed the count: {most:?}");
    assert!(
        most.iter().all(|&n| n <= 3 * most[0] && 3 * n >= most[0]),
        "{most:?}"
    );
}

/// Walls with a hole in them, and the twisted walls of the hole.
#[test]
fn twisted_walls_with_a_hole_through_them_follow() {
    for net in [Net::Plain, Net::Wide] {
        let body = prism(40.0, 50.0, 0.9, 0.0, net, true);
        // Its floor and roof run between level lines of the walls, and are flat.
        let twists = body.nets.iter().map(|(a, b)| twist(a, b));
        assert_eq!(twists.filter(|&twist| twist > 5.0).count(), 6);
        assert_follows_its_limits(&body, None, 1.0, &format!("tunnel, {net:?}"));
    }
}

/// A wall that bends along one parameter and twists along the other.
#[test]
fn a_wall_that_bends_one_way_and_twists_follows() {
    let body = prism(40.0, 50.0, 1.1, 12.0, Net::Plain, false);
    assert!(body.nets.iter().all(|(a, b)| twist(a, b) > 10.0));
    let untwisted = prism(40.0, 50.0, 0.0, 12.0, Net::Plain, false);
    assert_follows_its_limits(&body, Some(&untwisted), 1.0, "bent wall");
}

/// The mesh of a twisted face on its own, and the area that is read from it.
#[test]
fn a_twisted_face_alone_follows_its_surface() {
    let body = prism(40.0, 50.0, 1.1, 0.0, Net::Plain, false);
    let faces = solid_faces(&body.topo, body.solid).unwrap();
    for deflection in [0.2, 0.05, 0.0125] {
        let mesh = tessellate_with_tolerance(&body.topo, faces[2], deflection, 0.0).unwrap();
        let mut r = Reading::default();
        read_face(&body.topo, faces[2], &mesh, &mesh.indices, &mut r);
        assert!(r.distance <= deflection * 1.001, "{r:?} at {deflection}");
        assert!(r.tilt < std::f64::consts::FRAC_PI_2);
    }
    let (lower, upper) = &body.nets[0];
    let exact = area(&ruled(lower, upper, Net::Plain));
    let read = face_area(&body.topo, faces[2], 0.0125).unwrap();
    assert!(
        (read - exact).abs() < 1e-3 * exact,
        "area {read}, not {exact}"
    );
}

/// Triangles grow with what is asked for, by its inverse for a chord: four
/// times finer, four times as many, give or take the halving of intervals.
#[test]
fn triangles_grow_as_the_accuracy_asked_for() {
    let body = prism(40.0, 50.0, 1.1, 0.0, Net::Plain, false);
    let counts: Vec<usize> = [0.4, 0.1, 0.025, 0.00625]
        .iter()
        .map(|&d| read(&body.topo, body.solid, d, 0.0, false).most)
        .collect();
    for pair in counts.windows(2) {
        assert!(
            pair[1] <= 9 * pair[0] && pair[1] >= 2 * pair[0],
            "{counts:?}"
        );
    }
    // A finer mesh cannot do with fewer cells than the warp over 4 deflections.
    let least = body.nets.iter().map(|(a, b)| twist(a, b));
    let least = least.fold(0.0, f64::max) / (4.0 * 0.00625) * 2.0;
    assert!((counts[3] as f64) < 4.0 * least, "{counts:?} for {least}");
}

/// Walls that do not twist, or by less than is asked for, keep the least mesh
/// there is: one point inside each and its four sides.
#[test]
fn walls_within_the_limits_keep_the_least_mesh() {
    for net in [Net::Plain, Net::LongKnots, Net::Rational] {
        let flat = prism(40.0, 50.0, 0.0, 0.0, net, false);
        assert!(flat.nets.iter().all(|(a, b)| twist(a, b) < 1e-9));
        for (deflection, turn) in [(0.01, 0.0), (0.01, 0.12), (NO_DEFLECTION, 0.12)] {
            let r = read(&flat.topo, flat.solid, deflection, turn, false);
            assert_sound(&r, "flat");
            assert_eq!((r.triangles, r.most), (20, 4), "{net:?}");
        }
        // 2e-4 rad over the height: 0.008 off a parallelogram, 0.002 off two
        // triangles.
        let slight = prism(40.0, 50.0, 2e-4, 0.0, net, false);
        assert!(slight.nets.iter().all(|(a, b)| twist(a, b) > 1e-3));
        let r = read(&slight.topo, slight.solid, 0.01, 0.12, false);
        assert_eq!((r.triangles, r.most), (20, 4), "{net:?}");
    }
}

// ------------------------------------------------- folds and uneven weights

/// Reads the triangles of one wall of a prism without a bulge. Both its rails
/// are level, so the line of the wall through any point of it is the one at the
/// point's height. A low wall turned far lies over itself: a triangle is held to
/// the wall where its own corners are, and not to the sheet that is nearest.
fn read_wall(body: &Prism, wall: usize, mesh: &TriangleMesh, indices: &[u32], r: &mut Reading) {
    const PARTS: u32 = 4;
    const LEVELS: u32 = 400;
    let data = body
        .topo
        .face(solid_faces(&body.topo, body.solid).unwrap()[wall + 2]);
    let data = data.unwrap();
    assert!(matches!(data.surface(), FaceSurface::Nurbs(_)));
    let (lower, upper) = &body.nets[wall];
    let height = upper[0].z() - lower[0].z();
    // The nearest place of the line at `v`, and how far off it is.
    let on_line = |q: Point3, v: f64| {
        let (from, to) = (mix(lower[0], upper[0], v), mix(lower[1], upper[1], v));
        let along = to - from;
        let u = ((q - from).dot(along) / along.dot(along)).clamp(0.0, 1.0);
        (u, v, (q - mix(from, to, u)).length())
    };
    let level = |q: Point3| on_line(q, ((q.z() - lower[0].z()) / height).clamp(0.0, 1.0));
    // How far the wall is: the nearest of many lines, and then between its two
    // neighbours.
    let nearest = |q: Point3| {
        let off = |v: f64| on_line(q, v.clamp(0.0, 1.0)).2;
        let step = 1.0 / f64::from(LEVELS);
        let at = (0..=LEVELS)
            .map(|i| f64::from(i) * step)
            .min_by(|&a, &b| off(a).total_cmp(&off(b)))
            .unwrap();
        let (mut lo, mut hi) = (at - step, at + step);
        for _ in 0..60 {
            let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if off(a) < off(b) {
                hi = b;
            } else {
                lo = a;
            }
        }
        off(f64::midpoint(lo, hi)).min(off(at))
    };
    let normal = |u: f64, v: f64| {
        let along = mix(lower[1], upper[1], v) - mix(lower[0], upper[0], v);
        let up = mix(upper[0], upper[1], u) - mix(lower[0], lower[1], u);
        along.cross(up).normalize().unwrap()
    };
    r.most = r.most.max(indices.len() / 3);
    for corners in indices.chunks_exact(3) {
        let [a, b, c] = [corners[0], corners[1], corners[2]].map(|i| mesh.positions[i as usize]);
        let area = (b - a).cross(c - a);
        let longest = (b - a).length().max((c - a).length());
        if area.length() < 1e-5 * longest {
            // Beside boundary samples that uneven weights crowd together.
            continue;
        }
        let facing = area.normalize().unwrap() * if data.is_reversed() { -1.0 } else { 1.0 };
        let feet = [a, b, c].map(level);
        for i in 0..=PARTS {
            for j in 0..=PARTS - i {
                let part = |k: u32| f64::from(k) / f64::from(PARTS);
                let parts = [1.0 - part(i) - part(j), part(i), part(j)];
                let place = a + (b - a) * part(i) + (c - a) * part(j);
                let mut distance = level(place).2;
                if distance > r.distance {
                    distance = distance.min(nearest(place));
                }
                r.distance = r.distance.max(distance);
                let at = |k: fn(&(f64, f64, f64)) -> f64| -> f64 {
                    parts.iter().zip(&feet).map(|(w, foot)| w * k(foot)).sum()
                };
                let n = normal(at(|foot| foot.0), at(|foot| foot.1));
                r.tilt = r.tilt.max(facing.dot(n).clamp(-1.0, 1.0).acos());
            }
        }
    }
}

/// Reads the four walls of a prism, and not those of a tunnel.
fn read_walls(body: &Prism, deflection: f64, turn: f64) -> Reading {
    let (mesh, offsets) =
        tessellate_solid_grouped_with_tolerance(&body.topo, body.solid, deflection, turn).unwrap();
    let mut reading = Reading {
        triangles: mesh.indices.len() / 3,
        open: boundary_edge_count(&mesh),
        crowded: non_manifold_edge_count(&mesh),
        volume: enclosed(&mesh),
        ..Reading::default()
    };
    for wall in 0..4 {
        let range = offsets[wall + 2] as usize..offsets[wall + 3] as usize;
        read_wall(body, wall, &mesh, &mesh.indices[range], &mut reading);
    }
    reading
}

/// How far a triangle may tilt: twice the turn limit, and never more than 1 rad,
/// which also holds where there is no such limit.
fn most_tilt(turn: f64) -> f64 {
    if turn > 0.0 {
        (2.0 * turn).min(1.0)
    } else {
        1.0
    }
}

/// Turned by nearly half a turn, the lines of a wall all but meet halfway up it.
/// The one there is a hundredth of the others, and was taken for the tip of a
/// surface that ends in a point, where the normal says nothing: triangles were
/// left 1.97 rad off.
#[test]
fn a_wall_turned_by_nearly_half_a_turn_follows() {
    for turn in [3.0, 3.1, std::f64::consts::PI - 1.6e-3] {
        let body = prism(40.0, 50.0, turn, 0.0, Net::Plain, false);
        let r = read_walls(&body, NO_DEFLECTION, 0.12);
        assert_sound(&r, "nearly half a turn");
        assert!(r.tilt <= most_tilt(0.12) * 1.001, "{turn}: {r:?}");
        assert!(r.most <= 2_000, "{turn}: {r:?}");
    }
}

/// A wall much lower than it is wide folds over along a curve across all of its
/// lines. A grid as fine as the fold all over took 488,388 triangles at the
/// first of these, with one still 3.02 rad off; read for distance alone a
/// triangle may lie on the wrong sheet and be near enough.
#[test]
fn a_low_wall_that_folds_over_follows_in_proportion() {
    for (height, angle, net, tunnel) in [
        // Edges on which a search for the place of a sample ended elsewhere, and
        // which stayed one chord for it.
        (5.0, 3.1, Net::Plain, false),
        (1.0, 1.1, Net::Plain, true),
        (1.0, 3.1, Net::Plain, true),
        // A triangle on the outline whose longest side was too short to split, and
        // which was left 0.75 rad off for it where its next side would do.
        (2.0, 3.1, Net::Plain, true),
        (1.0, 2.0, Net::Plain, true),
        (2.0, 3.1, Net::Plain, false),
        (2.0, 3.1, Net::Wide, true),
        (2.5, 3.1, Net::Wide, true),
        (1.5, 3.1, Net::Wide, false),
        (3.0, 3.1, Net::Plain, true),
    ] {
        let body = prism(40.0, height, angle, 0.0, net, tunnel);
        for (deflection, turn) in [(0.05, 0.0), (0.05, 0.35)] {
            let r = read_walls(&body, deflection, turn);
            let what = format!("{height} tall, {angle} rad, {net:?} at {deflection}, {turn}");
            assert_sound(&r, &what);
            assert!(r.tilt <= most_tilt(turn) * 1.001, "{what}: {r:?}");
            assert!(r.distance <= deflection * 1.001, "{what}: {r:?}");
            assert!(r.most <= 8_000, "{what}: {r:?}");
        }
    }
    for (height, deflection, turn, most) in [
        (0.5, 0.05, 0.0, 4_000),
        (0.5, 0.0125, 0.0, 4_000),
        (0.5, NO_DEFLECTION, 0.35, 8_000),
        (0.5, NO_DEFLECTION, 0.12, 25_000),
        (5.0, 0.05, 0.35, 4_000),
        (0.1, 0.05, 0.0, 15_000),
    ] {
        let body = prism(40.0, height, 1.1, 0.0, Net::Plain, false);
        let r = read_walls(&body, deflection, turn);
        let what = format!("{height} tall at {deflection}, {turn}");
        assert_sound(&r, &what);
        assert!(r.tilt <= most_tilt(turn) * 1.001, "{what}: {r:?}");
        assert!(r.distance <= deflection * 1.001, "{what}: {r:?}");
        assert!(r.most <= most, "{what}: {r:?}");
    }
}

/// Weights move the parameters along the lines of a wall and leave the wall
/// where it is. Evenly spaced parameters then all lie in one corner of it, where
/// it does not turn: it took four triangles at any tolerance.
#[test]
fn a_wall_with_uneven_weights_follows() {
    for (along, up) in [(100.0, 100.0), (1.0, 100.0), (0.01, 100.0), (10.0, 0.1)] {
        let body = prism(40.0, 50.0, 1.1, 0.0, Net::Weights(along, up), false);
        for (deflection, turn) in [(0.05, 0.0), (NO_DEFLECTION, 0.12), (0.05, 0.12)] {
            let what = format!("weights {along}, {up} at {deflection}, {turn}");
            let r = read_walls(&body, deflection, turn);
            assert_sound(&r, &what);
            assert!(r.tilt <= most_tilt(turn) * 1.001, "{what}: {r:?}");
            assert!(r.distance <= deflection * 1.001, "{what}: {r:?}");
            assert!(r.most <= 2_000, "{what}: {r:?}");
        }
    }
}

/// A hole in such a wall lies in a sliver of its parameters. Three samples in line
/// left a triangle of no height whose middle could be on either side of the
/// hole's edge, and samples were placed on another sheet: both were refused.
#[test]
fn a_hole_through_walls_with_uneven_weights_stays_open() {
    for (height, angle, along, up) in [
        (50.0, 0.1, 1.0, 100.0),
        (500.0, 2.0, 1.0, 100.0),
        (1.0, 1.1, 1.0, 100.0),
        (1.0, 1.1, 100.0, 100.0),
    ] {
        let body = prism(40.0, height, angle, 0.0, Net::Weights(along, up), true);
        for (deflection, turn) in [(0.05, 0.35), (NO_DEFLECTION, 0.12)] {
            let what = format!("{height} tall, {angle} rad, {along}, {up} at {deflection}, {turn}");
            let r = read_walls(&body, deflection, turn);
            assert_sound(&r, &what);
            assert!(r.distance <= deflection * 1.001, "{what}: {r:?}");
            if height > 1.0 {
                assert!(r.tilt <= most_tilt(turn) * 1.001, "{what}: {r:?}");
            }
        }
    }
}

/// Weights thousands of times their neighbours' leave parts of a wall without
/// parameters to tell them by, and it need not reach the limits. At these settings
/// it does, but for weights a hundred million apart, and the work on it ends. Taken
/// for untwisted, the first stood 3.84 off at the first of them.
#[test]
fn a_wall_with_extreme_weights_stays_sound() {
    let asked = [(0.05, 0.0), (0.05, 0.12), (0.2, 0.0)];
    for (along, up, asked, loose) in [
        (1e4, 1e4, &asked[..], 1.001),
        (1.0, 1e3, &asked[1..], 1.001),
        (1.0, 1e4, &asked[1..], 1.001),
        (1e-4, 1e4, &asked[1..], 1.001),
        (1e6, 1e6, &asked[1..], 1.001),
        (1e8, 1.0, &asked[1..], 1.5),
    ] {
        let body = prism(40.0, 50.0, 1.1, 0.0, Net::Weights(along, up), false);
        for &(deflection, turn) in asked {
            let what = format!("weights {along}, {up} at {deflection}, {turn}");
            let r = read_walls(&body, deflection, turn);
            assert_sound(&r, &what);
            assert!(r.distance <= loose * deflection, "{what}: {r:?}");
            assert!(r.most <= 20_000, "{what}: {r:?}");
        }
    }
}

/// The mesh of a face on its own halves its parameters to a fixed depth, which
/// uneven weights and a fold use up.
#[test]
fn a_twisted_face_alone_follows_past_the_depth_of_its_tree() {
    for (height, net, deflection, turn) in [
        (50.0, Net::Weights(1e4, 1e4), NO_DEFLECTION, 0.12),
        (50.0, Net::Weights(1e4, 1e4), NO_DEFLECTION, 0.05),
        (50.0, Net::Weights(100.0, 100.0), NO_DEFLECTION, 0.05),
        (50.0, Net::Weights(1.0, 100.0), 0.05, 0.12),
        (0.5, Net::Plain, NO_DEFLECTION, 0.35),
    ] {
        let body = prism(40.0, height, 1.1, 0.0, net, false);
        let faces = solid_faces(&body.topo, body.solid).unwrap();
        let mesh = tessellate_with_tolerance(&body.topo, faces[2], deflection, turn).unwrap();
        let mut r = Reading::default();
        read_wall(&body, 0, &mesh, &mesh.indices, &mut r);
        let what = format!("{height} tall, {net:?} at {deflection}, {turn}");
        assert!(r.tilt <= most_tilt(turn) * 1.001, "{what}: {r:?}");
        assert!(r.distance <= deflection * 1.001, "{what}: {r:?}");
        assert!(r.most <= 10_000, "{what}: {r:?}");
    }
}

/// Limits far finer than a mesh can meet. The bend of the parameter lines alone
/// asks for 65,536 intervals each way here, whose points took 96 GiB before they
/// were counted. The face gets the mesh it would have without its twist, alone and
/// as the face of a body.
#[test]
fn limits_past_any_mesh_leave_the_work_bounded() {
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    // z = u v + (u² + v²) / 10 over the unit square.
    let net: Vec<Vec<Point3>> = [0.0_f64, 0.5, 1.0]
        .map(|u| {
            [0.0_f64, 0.5, 1.0]
                .map(|v| p(u, v, u * v + 0.1 * (u.floor() + v.floor())))
                .to_vec()
        })
        .to_vec();
    let surface = NurbsSurface::new(
        2,
        2,
        knots.clone(),
        knots.clone(),
        net.clone(),
        vec![vec![1.0; 3]; 3],
    )
    .unwrap();
    let twist = net[2][2] - net[2][0] - (net[0][2] - net[0][0]);
    assert!((twist.length() - 1.0).abs() < 1e-12);
    let rails: [Vec<Point3>; 4] = [
        net.iter().map(|row| row[0]).collect(),
        net[2].clone(),
        net.iter().rev().map(|row| row[2]).collect(),
        net[0].iter().rev().copied().collect(),
    ];
    let mut topo = Topology::new();
    let corners = [0, 1, 2, 3].map(|i: usize| topo.add_vertex(Vertex::new(rails[i][0], 1e-7)));
    let sides = (0..4)
        .map(|i| {
            let curve = NurbsCurve::new(2, knots.clone(), rails[i].clone(), vec![1.0; 3]).unwrap();
            let (from, to) = (corners[i], corners[(i + 1) % 4]);
            let mut edge = Edge::new(from, to, EdgeCurve::NurbsCurve(curve));
            edge.set_trim(Some((0.0, 1.0)));
            OrientedEdge::new(topo.add_edge(edge), true)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(sides, true).unwrap());
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface)));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));

    let alone = tessellate_with_tolerance(&topo, face, 1e-5, 1e-6).unwrap();
    let (body, _) = tessellate_solid_grouped_with_tolerance(&topo, solid, 1e-5, 1e-6).unwrap();
    for (mesh, what) in [(alone, "alone"), (body, "as a body")] {
        let count = mesh.indices.len() / 3;
        // 256 cells each way.
        assert!((2_000..=131_072).contains(&count), "{what}: {count}");
        let farthest = mesh
            .positions
            .iter()
            .map(|q| (q.z() - q.x() * q.y() - 0.1 * (q.x().powi(2) + q.y().powi(2))).abs())
            .fold(0.0, f64::max);
        assert!(farthest < 1e-12, "{what}: {farthest}");
    }
}
