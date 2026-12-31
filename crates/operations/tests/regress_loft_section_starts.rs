//! A loft must not turn only because its sections' outlines are drawn from
//! different places.
//!
//! `loft` and `loft_smooth` joined point `i` of one section to point `i` of the
//! next, counted from wherever each outline began. A 40 × 40 square drawn from
//! its corner at (−20, −20), lofted to a circle drawn from (0, 12), turned by
//! 135° on the way up and enclosed 24,004.96 instead of 48,516.89. A section
//! drawn the other way round was joined backwards, through a line.
//!
//! Volumes are checked against [`ruled_volume`], which is exact for straight
//! rails and knows nothing of the kernel's.
//!
//! `data/loft_section_starts.txt` holds what lofts drawn from matching places
//! were made of before the starts were aligned: every vertex in the order it
//! was made and every face in the shell's order. Applications find the faces
//! of saved projects by these, so they must not move. It was written by
//! [`describe`] at commit `05e5bd2c0`. Set `REMUS_WRITE_LOFT_STARTS` to a path
//! to write the description there instead of comparing it.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use std::fmt::Write as _;

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::loft::{loft, loft_smooth, loft_with_connections};
use remus_operations::measure::solid_volume;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_face;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const SQUARE: [(f64, f64); 4] = [(-20.0, -20.0), (20.0, -20.0), (20.0, 20.0), (-20.0, 20.0)];
const RECTANGLE: [(f64, f64); 4] = [(-20.0, -10.0), (20.0, -10.0), (20.0, 10.0), (-20.0, 10.0)];
const TRIANGLE: [(f64, f64); 3] = [(-20.0, -12.0), (24.0, -12.0), (3.0, 18.0)];

#[derive(Clone)]
enum Outline {
    Polygon(Vec<(f64, f64)>),
    /// Radius and the angle it is drawn from.
    Circle(f64, f64),
    /// Half width, half depth and corner radius: four lines and four arcs,
    /// from the lower line.
    Rounded(f64, f64, f64),
}

/// An outline in its own plane, and where that plane stands.
#[derive(Clone)]
struct Section {
    outline: Outline,
    /// Which corner or edge it is drawn from, and whether clockwise.
    first: usize,
    clockwise: bool,
    place: Mat4,
}

fn at(outline: Outline, z: f64) -> Section {
    Section {
        outline,
        first: 0,
        clockwise: false,
        place: Mat4::translation(0.0, 0.0, z),
    }
}

fn polygon(points: &[(f64, f64)], factor: f64, turn: f64, z: f64) -> Section {
    let (sin, cos) = turn.sin_cos();
    let points = points
        .iter()
        .map(|&(x, y)| (factor * (x * cos - y * sin), factor * (x * sin + y * cos)))
        .collect();
    at(Outline::Polygon(points), z)
}

fn regular(sides: u32, radius: f64, turn: f64, z: f64) -> Section {
    let points = (0..sides)
        .map(|i| {
            let angle = turn + TAU * f64::from(i) / f64::from(sides);
            (radius * angle.cos(), radius * angle.sin())
        })
        .collect();
    at(Outline::Polygon(points), z)
}

impl Section {
    fn from(mut self, first: usize) -> Self {
        self.first = first;
        self
    }

    fn clockwise(mut self) -> Self {
        self.clockwise = true;
        self
    }

    fn then(mut self, place: &Mat4) -> Self {
        self.place = *place * self.place;
        self
    }

    /// The points a polygon loft joins, in the order they are drawn: corners,
    /// or 32 points of a circle.
    fn points(&self) -> Vec<Point3> {
        let mut flat = match &self.outline {
            Outline::Polygon(points) => points.clone(),
            Outline::Circle(radius, start) => (0..32)
                .map(|i| {
                    let angle = start + TAU * f64::from(i) / 32.0;
                    (radius * angle.cos(), radius * angle.sin())
                })
                .collect(),
            Outline::Rounded(..) => panic!("a rounded outline has no corners"),
        };
        if self.clockwise {
            flat[1..].reverse();
        }
        flat.rotate_left(self.first);
        flat.iter()
            .map(|&(x, y)| self.place.mul_point(Point3::new(x, y, 0.0)))
            .collect()
    }

    fn face(&self, topo: &mut Topology) -> FaceId {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let wire = match self.outline {
            Outline::Polygon(_) => {
                let flat = Self {
                    place: Mat4::identity(),
                    ..self.clone()
                };
                make_polygon_wire(topo, &flat.points(), 1e-7).unwrap()
            }
            Outline::Circle(radius, start) => {
                let from = Vec3::new(start.cos(), start.sin(), 0.0);
                let origin = Point3::new(0.0, 0.0, 0.0);
                let circle = Circle3D::new_with_ref(origin, up, radius, from).unwrap();
                let seam = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
                let mut edge = Edge::new(seam, seam, EdgeCurve::Circle(circle));
                edge.set_trim(Some((0.0, TAU)));
                let edge = OrientedEdge::new(topo.add_edge(edge), !self.clockwise);
                topo.add_wire(Wire::new(vec![edge], true).unwrap())
            }
            Outline::Rounded(width, depth, radius) => {
                let edges = rounded_edges(topo, width - radius, depth - radius, radius);
                let mut edges: Vec<_> = edges
                    .into_iter()
                    .map(|edge| OrientedEdge::new(edge, !self.clockwise))
                    .collect();
                if self.clockwise {
                    edges.reverse();
                }
                edges.rotate_left(self.first);
                topo.add_wire(Wire::new(edges, true).unwrap())
            }
        };
        let surface = FaceSurface::Plane { normal: up, d: 0.0 };
        let face = topo.add_face(Face::new(wire, vec![], surface));
        transform_face(topo, face, &self.place).unwrap();
        face
    }
}

fn rounded_edges(topo: &mut Topology, x: f64, y: f64, radius: f64) -> Vec<remus_topology::EdgeId> {
    let centers = [(x, -y), (x, y), (-x, y), (-x, -y)];
    let mut arcs = Vec::new();
    for ((x, y), quarter) in centers.into_iter().zip([-1.0, 0.0, 1.0, 2.0]) {
        let circle = Circle3D::with_axes(
            Point3::new(x, y, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            radius,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let trim = (quarter * FRAC_PI_2, (quarter + 1.0) * FRAC_PI_2);
        let ends = [trim.0, trim.1].map(|t| topo.add_vertex(Vertex::new(circle.evaluate(t), 1e-7)));
        let mut edge = Edge::new(ends[0], ends[1], EdgeCurve::Circle(circle));
        edge.set_trim(Some(trim));
        arcs.push((ends, topo.add_edge(edge)));
    }
    let mut edges = Vec::new();
    for (k, &(ends, arc)) in arcs.iter().enumerate() {
        let before = arcs[(k + 3) % 4].0[1];
        edges.push(topo.add_edge(Edge::new(before, ends[0], EdgeCurve::Line)));
        edges.push(arc);
    }
    edges
}

fn build(sections: &[Section], smooth: bool) -> (Topology, Result<SolidId, OperationsError>) {
    let mut topo = Topology::new();
    let faces: Vec<_> = sections.iter().map(|s| s.face(&mut topo)).collect();
    let solid = if smooth {
        loft_smooth(&mut topo, &faces)
    } else {
        loft(&mut topo, &faces)
    };
    (topo, solid)
}

/// The volume of a valid loft with a closed mesh.
fn sound_volume(topo: &Topology, solid: SolidId, size: f64, what: &str) -> f64 {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{what}: {report:?}");
    let mesh = tessellate_solid(topo, solid, 0.002 * size).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{what}: open mesh");
    assert_eq!(non_manifold_edge_count(&mesh), 0, "{what}: mesh");
    solid_volume(topo, solid, 0.0005 * size).unwrap()
}

/// The volume between rings joined point to point by straight rails, with
/// the rings counter-clockwise about the way up. A straight-ruled quad and its
/// two triangulations differ by equal and opposite volumes, so their mean is
/// exact.
fn ruled_volume(rings: &[Vec<Point3>]) -> f64 {
    let origin = rings[0][0];
    let cone = |a: Point3, b: Point3, c: Point3| (a - origin).dot((b - origin).cross(c - origin));
    let n = rings[0].len();
    let mut six = 0.0;
    for pair in rings.windows(2) {
        for i in 0..n {
            let j = (i + 1) % n;
            let [a, b, c, d] = [pair[0][i], pair[0][j], pair[1][j], pair[1][i]];
            six += 0.5 * (cone(a, b, c) + cone(a, c, d) + cone(a, b, d) + cone(b, c, d));
        }
    }
    let (first, last) = (&rings[0], &rings[rings.len() - 1]);
    for i in 1..n - 1 {
        six += cone(last[0], last[i], last[i + 1]) - cone(first[0], first[i], first[i + 1]);
    }
    six / 6.0
}

/// `count` points spread evenly over a polygon's sides, corners included.
fn spread(corners: &[Point3], count: usize) -> Vec<Point3> {
    let each = count / corners.len();
    let mut out = Vec::new();
    for (i, &a) in corners.iter().enumerate() {
        let b = corners[(i + 1) % corners.len()];
        for k in 0..each {
            #[allow(clippy::cast_precision_loss)]
            out.push(a + (b - a) * (k as f64 / each as f64));
        }
    }
    out
}

/// The far ends of the straight edges that leave `from` for a point of `to`.
fn joined(topo: &Topology, solid: SolidId, from: Point3, to: &[Point3], near: f64) -> Vec<usize> {
    let find = |p: Point3| to.iter().position(|&q| (p - q).length() < near);
    let mut out = Vec::new();
    for edge in solid_edges(topo, solid).unwrap() {
        let edge = topo.edge(edge).unwrap();
        let [a, b] = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
        for (p, q) in [(a, b), (b, a)] {
            if (p - from).length() < near {
                out.extend(find(q));
            }
        }
    }
    out
}

fn kinds(topo: &Topology, solid: SolidId) -> BTreeMap<&'static str, usize> {
    let mut out = BTreeMap::new();
    for face in solid_faces(topo, solid).unwrap() {
        *out.entry(topo.face(face).unwrap().surface().type_tag())
            .or_default() += 1;
    }
    out
}

/// Whole-body placements: as drawn, scaled, and turned and moved.
fn placements() -> Vec<(f64, Mat4)> {
    let turned = Mat4::translation(310.0, -120.0, 75.0) * Mat4::rotation_x(0.7);
    let turned = turned * Mat4::rotation_y(-1.1) * Mat4::rotation_z(0.4);
    vec![
        (1.0, Mat4::identity()),
        (1.0, turned),
        (0.01, Mat4::scale(0.01, 0.01, 0.01)),
        (100.0, Mat4::scale(100.0, 100.0, 100.0) * turned),
    ]
}

/// On `main` this fails on its first case, the square as drawn: the volume is
/// 24004.9646, not 48516.8863.
#[test]
fn a_square_to_a_circle_does_not_turn() {
    let paired = [
        spread(&polygon(&SQUARE, 1.0, 0.0, 0.0).points(), 32),
        at(Outline::Circle(12.0, -1.5 * FRAC_PI_2), 50.0).points(),
    ];
    let expected = ruled_volume(&paired);
    assert!((expected - 48_516.886_3).abs() < 1e-3, "{expected}");
    // No rail turns by more than the circle's points, evenly spread by angle,
    // stand off the square's, evenly spread by length.
    for (p, q) in paired[0].iter().zip(&paired[1]) {
        let turn = (p.x() * q.y() - p.y() * q.x()).atan2(p.x() * q.x() + p.y() * q.y());
        assert!(turn.abs() < 5.0_f64.to_radians(), "{turn}");
    }

    let starts = [FRAC_PI_2, 0.0, -1.5 * FRAC_PI_2, 2.5 * FRAC_PI_4];
    for (k, (size, place)) in placements().into_iter().enumerate() {
        for smooth in [false, true] {
            for first in 0..4 {
                for (s, &start) in starts.iter().enumerate() {
                    // Every pair of starts as drawn, each start once placed.
                    if k > 0 && (smooth || s != first) {
                        continue;
                    }
                    for (square_first, back) in [(true, false), (false, false), (true, true)] {
                        let what = format!("{size} {smooth} {first} {start} {square_first} {back}");
                        let square = polygon(&SQUARE, 1.0, 0.0, 0.0).from(first).then(&place);
                        let mut circle = at(Outline::Circle(12.0, start), 50.0).then(&place);
                        if back {
                            circle = circle.clockwise();
                        }
                        let mut sections = vec![square.clone(), circle.clone()];
                        if !square_first {
                            sections.reverse();
                        }
                        let (topo, solid) = build(&sections, smooth);
                        let solid = solid.unwrap();
                        let volume = sound_volume(&topo, solid, 50.0 * size, &what);
                        let exact = expected * size.powi(3);
                        assert!((volume - exact).abs() < 1e-7 * exact, "{what}: {volume}");
                        // Every corner goes to the nearest point of the circle.
                        let round = circle.points();
                        for corner in square.points() {
                            let near = (0..32)
                                .min_by(|&a: &usize, &b: &usize| {
                                    let far = |i: usize| (round[i] - corner).length();
                                    far(a).total_cmp(&far(b))
                                })
                                .unwrap();
                            let to = joined(&topo, solid, corner, &round, 1e-6 * size);
                            assert_eq!(to, [near], "{what}");
                        }
                    }
                }
            }
        }
    }
}

/// On `main` a start one corner round gives 16666.67 and two corners round, or
/// the other way round, 10000.
#[test]
fn rectangles_drawn_from_different_corners_do_not_turn() {
    for (size, place) in placements() {
        for smooth in [false, true] {
            for first in 0..4 {
                for back in [false, true] {
                    let what = format!("{size} {smooth} {first} {back}");
                    let mut upper = polygon(&RECTANGLE, 0.5, 0.0, 50.0).from(first).then(&place);
                    if back {
                        upper = upper.clockwise();
                    }
                    let lower = polygon(&RECTANGLE, 1.0, 0.0, 0.0).then(&place);
                    let (topo, solid) = build(&[lower, upper], smooth);
                    let solid = solid.unwrap();
                    // h/3 · (800 + √(800 · 200) + 200)
                    let exact = 70_000.0 / 3.0 * size.powi(3);
                    let volume = sound_volume(&topo, solid, 50.0 * size, &what);
                    assert!((volume - exact).abs() < 1e-9 * exact, "{what}: {volume}");
                    assert_eq!(
                        kinds(&topo, solid),
                        BTreeMap::from([("plane", 6)]),
                        "{what}"
                    );
                }
            }
        }
    }
}

#[test]
fn three_sections_drawn_from_different_corners_do_not_turn() {
    let sections = |starts: [usize; 2], back: bool, round: bool| {
        let middle = if round {
            at(Outline::Circle(9.0, 0.3 * FRAC_PI_4), 50.0)
        } else {
            polygon(&TRIANGLE, 0.5, 0.0, 50.0).from(starts[0])
        };
        let middle = if back { middle.clockwise() } else { middle };
        let lower = polygon(if round { &SQUARE } else { &TRIANGLE }, 1.0, 0.0, 0.0);
        let upper = if round {
            polygon(&SQUARE, 0.7, 0.0, 80.0)
        } else {
            polygon(&TRIANGLE, 0.7, 0.0, 80.0)
        };
        [lower, middle, upper.from(starts[1])]
    };
    for smooth in [false, true] {
        for round in [false, true] {
            let mut reference = None;
            for first in 0..3 {
                for last in 0..3 {
                    for back in [false, true] {
                        let what = format!("{smooth} {round} {first} {last} {back}");
                        let drawn = sections([first, last], back, round);
                        let (topo, solid) = build(&drawn, smooth);
                        let volume = sound_volume(&topo, solid.unwrap(), 50.0, &what);
                        let exact = *reference.get_or_insert(volume);
                        assert!((volume - exact).abs() < 1e-7 * exact, "{what}: {volume}");
                    }
                }
            }
            if !smooth && !round {
                let exact = ruled_volume(&sections([0, 0], false, false).map(|s| s.points()));
                let built = reference.unwrap();
                assert!((built - exact).abs() < 1e-9 * exact, "{built} {exact}");
            }
        }
    }
}

/// Rounded rectangles kept their arcs only when both were drawn from the same
/// kind of edge, and turned when they were not drawn from the same one.
#[test]
fn rounded_sections_keep_their_cones_from_every_start() {
    let sections = |first: usize, back: bool| {
        let upper = at(Outline::Rounded(19.0, 9.0, 2.0), 50.0).from(first);
        [
            at(Outline::Rounded(20.0, 10.0, 3.0), 0.0),
            if back { upper.clockwise() } else { upper },
            at(Outline::Rounded(20.0, 10.0, 3.0), 90.0).from((3 * first) % 8),
        ]
    };
    for count in [2, 3] {
        // Area 4wd − (4 − π)r², its three parts each quadratic in height.
        let area = |t: f64| {
            let (w, d, r) = (20.0 - t, 10.0 - t, 3.0 - t);
            4.0 * w * d - (4.0 - PI) * r * r
        };
        let mean = (area(0.0) + 4.0 * area(0.5) + area(1.0)) / 6.0;
        let exact = mean * if count == 2 { 50.0 } else { 90.0 };
        for (size, place) in placements() {
            for first in 0..8 {
                for back in [false, true] {
                    let what = format!("{count} {size} {first} {back}");
                    let drawn = sections(first, back).map(|s| s.then(&place));
                    let (topo, solid) = build(&drawn[..count], false);
                    let solid = solid.unwrap();
                    let bands = 4 * (count - 1);
                    let expected = BTreeMap::from([("cone", bands), ("plane", bands + 2)]);
                    assert_eq!(kinds(&topo, solid), expected, "{what}");
                    let volume = sound_volume(&topo, solid, 50.0 * size, &what);
                    let exact = exact * size.powi(3);
                    assert!((volume - exact).abs() < 1e-6 * exact, "{what}: {volume}");
                }
            }
        }
    }
}

/// Sections on planes at any angle to each other are compared as if laid
/// parallel, and one drawn backwards is told by the side it faces.
#[test]
fn an_elbow_does_not_turn() {
    for bend in [0.6, FRAC_PI_2, 2.2] {
        // Rolled about the y axis at x = 60, away from the first section.
        let roll = Mat4::translation(60.0, 0.0, 0.0) * Mat4::rotation_y(bend);
        let roll = roll * Mat4::translation(-60.0, 0.0, 0.0);
        let ring = |outline: Section| outline.then(&roll);
        let lower = polygon(&RECTANGLE, 1.0, 0.3, 0.0);
        let upper = ring(polygon(&RECTANGLE, 0.6, 0.3, 0.0));
        let exact = ruled_volume(&[lower.points(), upper.points()]);
        for first in 0..4 {
            for back in [false, true] {
                let what = format!("{bend} {first} {back}");
                let upper = upper.clone().from(first);
                let upper = if back { upper.clockwise() } else { upper };
                let (topo, solid) = build(&[lower.clone(), upper], false);
                let volume = sound_volume(&topo, solid.unwrap(), 50.0, &what);
                assert!(
                    (volume - exact).abs() < 1e-7 * exact,
                    "{what}: {volume} {exact}"
                );
            }
        }
    }
}

/// Last-digit differences in the input, as another processor or a round trip
/// would leave, must not change which of two equally good starts is taken.
#[test]
fn ties_are_settled_alike_however_the_last_digits_fall() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut noise = |size: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        #[allow(clippy::cast_precision_loss)]
        let unit = (state >> 11) as f64 / (1_u64 << 53) as f64;
        size * (unit - 0.5)
    };
    let round = |start: f64| at(Outline::Circle(12.0, start), 50.0);
    let cases: Vec<(&str, Section, Section)> = vec![
        // The two best starts lie 45° either side. Drawn 45° ahead, 45°
        // behind, and 135° off, where neither is the caller's.
        (
            "square, 45° ahead",
            polygon(&SQUARE, 1.0, 0.0, 0.0),
            polygon(&SQUARE, 0.6, FRAC_PI_4, 50.0),
        ),
        (
            "square, 45° behind",
            polygon(&SQUARE, 1.0, 0.0, 0.0),
            polygon(&SQUARE, 0.6, -FRAC_PI_4, 50.0),
        ),
        (
            "square, 135° off",
            polygon(&SQUARE, 1.0, 0.0, 0.0),
            polygon(&SQUARE, 0.6, 3.0 * FRAC_PI_4, 50.0),
        ),
        (
            "hexagon, 150° off",
            regular(6, 20.0, 0.0, 0.0),
            regular(6, 12.0, 5.0 * PI / 6.0, 50.0),
        ),
        (
            "square to a circle half a step off",
            polygon(&SQUARE, 1.0, 0.0, 0.0),
            round(PI / 32.0),
        ),
    ];
    for (what, lower, upper) in cases {
        let mut taken = None;
        for trial in 0..60 {
            let jitter = |section: &Section, noise: &mut dyn FnMut(f64) -> f64| {
                let mut section = section.clone();
                match &mut section.outline {
                    Outline::Polygon(points) => {
                        for (x, y) in points {
                            *x += noise(1e-11);
                            *y += noise(1e-11);
                        }
                    }
                    Outline::Circle(radius, start) => {
                        *radius += noise(1e-11);
                        *start += noise(1e-12);
                    }
                    Outline::Rounded(..) => {}
                }
                section
            };
            let mut pair = [lower.clone(), upper.clone()];
            if trial > 0 {
                pair = pair.map(|s| jitter(&s, &mut noise));
            }
            let (topo, solid) = build(&pair, false);
            let corner = pair[0].points()[0];
            let to = joined(&topo, solid.unwrap(), corner, &pair[1].points(), 1e-6);
            assert_eq!(to.len(), 1, "{what}");
            let kept = *taken.get_or_insert(to[0]);
            assert_eq!(to[0], kept, "{what}, trial {trial}");
        }
        if what.contains("ahead") || what.contains("behind") {
            assert_eq!(taken, Some(0), "{what}: the caller's own start is as good");
        }
    }
}

/// The caller's connections stay the caller's: the turn a plain loft no longer
/// takes from the drawing order can still be asked for.
#[test]
fn connections_still_turn_a_loft() {
    let lower = polygon(&RECTANGLE, 1.0, 0.0, 0.0);
    for (first, exact) in [(0, 70_000.0 / 3.0), (1, 50_000.0 / 3.0), (2, 10_000.0)] {
        let upper = polygon(&RECTANGLE, 0.5, 0.0, 50.0);
        let mut topo = Topology::new();
        let faces = [lower.face(&mut topo), upper.face(&mut topo)];
        let starts = [lower.points()[0], upper.points()[first]];
        let solid = loft_with_connections(&mut topo, &faces, &starts, false).unwrap();
        let volume = sound_volume(&topo, solid, 50.0, "connections");
        assert!((volume - exact).abs() < 1e-9 * exact, "{first}: {volume}");
    }
}

/// Lofts whose sections are drawn from matching places, or from one of two
/// equally good ones.
fn matching() -> Vec<(&'static str, bool, Vec<Section>)> {
    let square = |factor, turn, z| polygon(&SQUARE, factor, turn, z);
    let rounded = |w, d, r, z| at(Outline::Rounded(w, d, r), z);
    let tilt = Mat4::rotation_y(FRAC_PI_2) * Mat4::translation(-50.0, 0.0, 50.0);
    let apex = |z| regular(4, 1e-6, 0.0, z);
    let round = |r, start, z| at(Outline::Circle(r, start), z);
    let mut out = vec![
        (
            "frustum",
            vec![square(1.0, 0.0, 0.0), square(0.5, 0.0, 50.0)],
        ),
        (
            "frustum drawn clockwise",
            vec![
                square(1.0, 0.0, 0.0).clockwise(),
                square(0.5, 0.0, 50.0).clockwise(),
            ],
        ),
        (
            "downwards",
            vec![square(1.0, 0.0, 50.0), square(0.5, 0.0, 0.0)],
        ),
        (
            "turned by 0.5",
            vec![square(1.0, 0.0, 0.0), square(1.0, 0.5, 50.0)],
        ),
        (
            "tie, 45° ahead",
            vec![square(1.0, 0.0, 0.0), square(1.0, FRAC_PI_4, 50.0)],
        ),
        (
            "tie, 45° behind",
            vec![square(1.0, 0.0, 0.0), square(1.0, -FRAC_PI_4, 50.0)],
        ),
        (
            "triangle to hexagon",
            vec![regular(3, 20.0, 0.0, 0.0), regular(6, 12.0, 0.0, 50.0)],
        ),
        (
            "square to circle",
            vec![square(1.0, 0.0, 0.0), round(12.0, -1.5 * FRAC_PI_2, 50.0)],
        ),
        (
            "three triangles",
            [(1.0, 0.0), (0.5, 50.0), (0.7, 80.0)]
                .map(|(k, z)| polygon(&TRIANGLE, k, 0.0, z))
                .to_vec(),
        ),
        (
            "elbow",
            vec![square(0.4, 0.2, 0.0), square(0.3, 0.2, 0.0).then(&tilt)],
        ),
        (
            "rounded",
            vec![rounded(20.0, 10.0, 3.0, 0.0), rounded(19.0, 9.0, 2.0, 50.0)],
        ),
        (
            "three rounded, not concentric",
            vec![
                rounded(20.0, 10.0, 3.0, 0.0),
                rounded(14.0, 9.0, 2.0, 50.0),
                rounded(15.0, 9.0, 3.0, 70.0),
            ],
        ),
        (
            "circles",
            vec![round(20.0, 0.0, 0.0), round(12.0, 1.0, 50.0)],
        ),
        (
            "oblique circles",
            vec![
                round(20.0, 0.0, 0.0),
                round(12.0, 1.0, 50.0).then(&Mat4::translation(7.0, 0.0, 0.0)),
            ],
        ),
        ("square to a point", vec![square(1.0, 0.0, 0.0), apex(50.0)]),
        ("point to square", vec![apex(-9.0), square(1.0, 0.0, 0.0)]),
    ]
    .into_iter()
    .map(|(name, sections)| (name, false, sections))
    .collect::<Vec<_>>();
    out.push((
        "smooth triangles",
        true,
        [(1.0, 0.0), (0.5, 50.0), (0.7, 80.0)]
            .map(|(k, z)| polygon(&TRIANGLE, k, 0.0, z))
            .to_vec(),
    ));
    out.push((
        "smooth squares turning",
        true,
        [(1.0, 0.0), (0.8, 40.0), (0.7, 70.0), (0.9, 110.0)]
            .map(|(k, z)| polygon(&SQUARE, k, 0.006 * z, z))
            .to_vec(),
    ));
    out
}

/// A line `loft name`, a line `v x y z` per vertex in the order they were made,
/// and a line `f surface v…` per face in the shell's order, its vertices in the
/// wire's order; a curved edge adds its middle, `~ x y z`.
fn describe() -> String {
    let mut out = String::new();
    for (name, smooth, sections) in matching() {
        writeln!(out, "loft {name}").unwrap();
        let (topo, solid) = build(&sections, smooth);
        let solid = solid.unwrap();
        let mut vertices = solid_vertices(&topo, solid).unwrap();
        vertices.sort_by_key(|v| v.index());
        for &vertex in &vertices {
            let p = topo.vertex(vertex).unwrap().point();
            writeln!(out, "v {:.10} {:.10} {:.10}", p.x(), p.y(), p.z()).unwrap();
        }
        let shell = topo.solid(solid).unwrap().outer_shell();
        for &face in topo.shell(shell).unwrap().faces() {
            let face = topo.face(face).unwrap();
            let reversed = if face.is_reversed() { "-" } else { "" };
            write!(out, "f {reversed}{}", face.surface().type_tag()).unwrap();
            for oriented in topo.wire(face.outer_wire()).unwrap().edges() {
                let edge = topo.edge(oriented.edge()).unwrap();
                let start = oriented.oriented_start(edge);
                let at = vertices.iter().position(|&v| v == start).unwrap();
                write!(out, " {at}").unwrap();
                if !matches!(edge.curve(), EdgeCurve::Line) {
                    let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
                    let (from, to) = edge.strict_domain().unwrap();
                    let middle = f64::midpoint(from, to);
                    let p = edge
                        .curve()
                        .evaluate_with_endpoints(middle, ends[0], ends[1]);
                    write!(out, " ~ {:.10} {:.10} {:.10}", p.x(), p.y(), p.z()).unwrap();
                }
            }
            writeln!(out).unwrap();
        }
    }
    out
}

#[test]
fn lofts_drawn_from_matching_places_are_what_they_were() {
    let built = describe();
    if let Ok(path) = std::env::var("REMUS_WRITE_LOFT_STARTS") {
        std::fs::write(path, built).unwrap();
        return;
    }
    let kept = include_str!("data/loft_section_starts.txt");
    assert_eq!(built.lines().count(), kept.lines().count());
    let mut name = "";
    for (row, (kept, built)) in kept.lines().zip(built.lines()).enumerate() {
        if kept.starts_with("loft") {
            name = kept;
        }
        assert_eq!(
            built.split(' ').count(),
            kept.split(' ').count(),
            "{name}, line {}",
            row + 1
        );
        for (kept, built) in kept.split(' ').zip(built.split(' ')) {
            // Only coordinates have a point; another platform's sines may
            // differ in their last digits.
            let same = match (kept.parse::<f64>(), built.parse::<f64>()) {
                (Ok(k), Ok(b)) if kept.contains('.') => (k - b).abs() < 1e-9,
                _ => kept == built,
            };
            assert!(same, "{name}, line {}: {built}, was {kept}", row + 1);
        }
    }
}
