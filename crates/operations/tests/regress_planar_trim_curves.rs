//! The distance from a point to a flat face bounded by elliptic arcs,
//! parabolas, hyperbolas and splines.
//!
//! The oracle is independent of the kernel: whether a point of the plane is
//! on the face comes from the outline's closed form (or, for a spline, from
//! the winding of a dense polygon, away from its rim), and the distance to
//! the rim from dense samples of the curves' own formulas, refined between
//! neighbours.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::panic)]

use remus_check::CheckError;
use remus_check::distance::{PlanarTrim, point_to_face};
use remus_math::curves::{Circle3D, Ellipse3D, Hyperbola3D, Parabola3D};
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// A plane's own axes in the model.
#[derive(Clone, Copy)]
struct Place {
    o: Point3,
    x: Vec3,
    y: Vec3,
}

impl Place {
    fn new(o: [f64; 3], normal: [f64; 3], toward: [f64; 3]) -> Self {
        let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
        let n = v(normal).normalize().unwrap();
        let x = (v(toward) - n * n.dot(v(toward))).normalize().unwrap();
        Self {
            o: Point3::new(o[0], o[1], o[2]),
            x,
            y: n.cross(x),
        }
    }

    fn normal(&self) -> Vec3 {
        self.x.cross(self.y)
    }

    fn at(&self, u: f64, v: f64) -> Point3 {
        self.o + self.x * u + self.y * v
    }

    fn back(&self, p: Point3) -> (f64, f64) {
        let d = p - self.o;
        (d.dot(self.x), d.dot(self.y))
    }
}

fn places() -> [Place; 4] {
    [
        Place::new([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Place::new([3.0, -7.0, 2.0], [0.4, -0.7, 0.55], [0.2, 0.9, 0.1]),
        Place::new([1e4, 2e4, -1.5e4], [-0.9, 0.3, 0.2], [0.1, 0.1, 1.0]),
        Place::new([-1e6, 4e5, 7e5], [0.1, 1.0, -0.3], [1.0, 0.2, 0.0]),
    ]
}

/// One edge of an outline: its curve and the parameters it runs between.
struct Piece {
    curve: EdgeCurve,
    from: f64,
    to: f64,
}

/// An outline in the plane, each piece from one corner to the next.
type Outline = Vec<Piece>;

fn line() -> Piece {
    Piece {
        curve: EdgeCurve::Line,
        from: 0.0,
        to: 1.0,
    }
}

fn arc(curve: EdgeCurve, from: f64, to: f64) -> Piece {
    Piece { curve, from, to }
}

fn wire(topo: &mut Topology, corners: &[Point3], outline: &Outline) -> WireId {
    assert_eq!(corners.len(), outline.len());
    let ids: Vec<VertexId> = corners
        .iter()
        .map(|&p| topo.add_vertex(Vertex::new(p, 1e-7)))
        .collect();
    let mut uses = Vec::new();
    for (i, piece) in outline.iter().enumerate() {
        let (a, b) = (ids[i], ids[(i + 1) % ids.len()]);
        // Store every edge along its own curve, and use it the other way
        // where the outline runs against it.
        let forward = piece.from < piece.to;
        let (a, b) = if forward { (a, b) } else { (b, a) };
        let mut edge = Edge::new(a, b, piece.curve.clone());
        if !matches!(piece.curve, EdgeCurve::Line) {
            edge.set_trim(Some((piece.from.min(piece.to), piece.from.max(piece.to))));
        }
        uses.push(OrientedEdge::new(topo.add_edge(edge), forward));
    }
    topo.add_wire(Wire::new(uses, true).unwrap())
}

/// A face, its rim as dense samples with the way between two of them, and
/// which points of the plane are on it.
struct Shape {
    name: &'static str,
    face: FaceId,
    rims: Vec<Vec<Rim>>,
    inside: Box<dyn Fn(f64, f64) -> Option<bool>>,
}

struct Rim {
    curve: EdgeCurve,
    ends: [Point3; 2],
    range: (f64, f64),
}

impl Rim {
    fn at(&self, s: f64) -> Point3 {
        let t = self.range.0 + (self.range.1 - self.range.0) * s;
        self.curve
            .evaluate_with_endpoints(t, self.ends[0], self.ends[1])
    }

    /// The nearest point's distance, by samples and a search between the
    /// neighbours of every sample that could hold it.
    fn distance(&self, p: Point3) -> f64 {
        const N: u32 = 2000;
        let d = |s: f64| (self.at(s) - p).length();
        let step = 1.0 / f64::from(N);
        let samples: Vec<f64> = (0..=N).map(|i| d(f64::from(i) * step)).collect();
        let least = samples.iter().copied().fold(f64::INFINITY, f64::min);
        let mut best = least;
        for (i, &here) in samples.iter().enumerate() {
            let (before, after) = (i.saturating_sub(1), (i + 1).min(samples.len() - 1));
            if here > samples[before] || here > samples[after] || here > least + 0.05 {
                continue;
            }
            #[allow(clippy::cast_precision_loss)]
            let (mut lo, mut hi) = (before as f64 * step, after as f64 * step);
            for _ in 0..80 {
                let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if d(a) < d(b) {
                    hi = b;
                } else {
                    lo = a;
                }
            }
            best = best.min(d(lo.midpoint(hi)));
        }
        best
    }
}

fn rim(corners: &[Point3], outline: &Outline) -> Vec<Rim> {
    outline
        .iter()
        .enumerate()
        .map(|(i, piece)| {
            let ends = [corners[i], corners[(i + 1) % corners.len()]];
            Rim {
                curve: piece.curve.clone(),
                ends,
                range: (piece.from, piece.to),
            }
        })
        .collect()
}

/// The winding of a dense polygon, `None` near it.
fn winding(place: Place, rim: &[Rim]) -> impl Fn(f64, f64) -> Option<bool> + use<> {
    let polygon: Vec<(f64, f64)> = rim
        .iter()
        .flat_map(|piece| (0..4000).map(|i| piece.at(f64::from(i) / 4000.0)))
        .map(|p| place.back(p))
        .collect();
    move |u, v| {
        let mut inside = false;
        for (i, &(ax, ay)) in polygon.iter().enumerate() {
            let (bx, by) = polygon[(i + 1) % polygon.len()];
            let (dx, dy) = (bx - ax, by - ay);
            let along = ((u - ax) * dx + (v - ay) * dy) / dx.hypot(dy).powi(2).max(1e-300);
            let along = along.clamp(0.0, 1.0);
            if (ax + along * dx - u).hypot(ay + along * dy - v) < 3e-3 {
                return None;
            }
            if (ay > v) != (by > v) && u < ax + (v - ay) / (by - ay) * (bx - ax) {
                inside = !inside;
            }
        }
        Some(inside)
    }
}

struct Ring {
    corners: Vec<Point3>,
    outline: Outline,
}

fn face(
    topo: &mut Topology,
    place: Place,
    name: &'static str,
    rings: Vec<Ring>,
    inside: impl Fn(f64, f64) -> Option<bool> + 'static,
) -> Shape {
    let mut wires = Vec::new();
    let mut rims = Vec::new();
    for ring in &rings {
        wires.push(wire(topo, &ring.corners, &ring.outline));
        rims.push(rim(&ring.corners, &ring.outline));
    }
    let normal = place.normal();
    let d = normal.dot(place.o - Point3::new(0.0, 0.0, 0.0));
    let holes = wires.split_off(1);
    let face = topo.add_face(Face::new(wires[0], holes, FaceSurface::Plane { normal, d }));
    Shape {
        name,
        face,
        rims,
        inside: Box::new(inside),
    }
}

fn spline(place: Place, degree: usize, flat: &[(f64, f64)], weights: &[f64]) -> NurbsCurve {
    let n = flat.len();
    let spans = n - degree;
    let mut knots = vec![0.0; degree];
    #[allow(clippy::cast_precision_loss)]
    knots.extend((0..=spans).map(|i| i as f64));
    #[allow(clippy::cast_precision_loss)]
    knots.extend(vec![spans as f64; degree]);
    let points = flat.iter().map(|&(u, v)| place.at(u, v)).collect();
    NurbsCurve::new(degree, knots, points, weights.to_vec()).unwrap()
}

fn whole(curve: NurbsCurve) -> Ring {
    let (lo, hi) = curve.domain();
    let start = curve.evaluate(lo);
    // Two edges on one carrier, so that no edge is closed.
    let mid = lo.midpoint(hi) + 0.21;
    Ring {
        corners: vec![start, curve.evaluate(mid)],
        outline: vec![
            arc(EdgeCurve::NurbsCurve(curve.clone()), lo, mid),
            arc(EdgeCurve::NurbsCurve(curve), mid, hi),
        ],
    }
}

fn blob(place: Place, size: f64, weights: impl Fn(usize) -> f64) -> NurbsCurve {
    let shape = [1.0, 1.6, 0.7, 1.3, 0.8, 1.7, 0.9, 1.4, 1.0];
    #[allow(clippy::cast_precision_loss)]
    let points: Vec<(f64, f64)> = (0..shape.len())
        .map(|i| {
            let angle = TAU * i as f64 / (shape.len() - 1) as f64;
            let r = size * shape[i];
            (r * angle.cos(), r * angle.sin())
        })
        .collect();
    let weights: Vec<f64> = (0..shape.len()).map(weights).collect();
    spline(place, 3, &points, &weights)
}

fn square(place: Place, half: f64) -> Ring {
    Ring {
        corners: [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
            .map(|(u, v)| place.at(half * u, half * v))
            .to_vec(),
        outline: (0..4).map(|_| line()).collect(),
    }
}

fn shapes(topo: &mut Topology, place: Place) -> Vec<Shape> {
    let (x, y, n) = (place.x, place.y, place.normal());
    let clear = |f: f64| (f.abs() > 1e-9).then_some(f < 0.0);
    let ellipse = |cu: f64, a: f64, b: f64| {
        EdgeCurve::Ellipse(Ellipse3D::with_axes(place.at(cu, 0.0), n, a, b, x, y).unwrap())
    };
    let mut out = Vec::new();

    // The upper half of an ellipse, closed by its long axis.
    let half = Ring {
        corners: vec![place.at(3.0, 0.0), place.at(-3.0, 0.0)],
        outline: vec![arc(ellipse(0.0, 3.0, 1.2), 0.0, PI), line()],
    };
    out.push(face(
        topo,
        place,
        "half ellipse",
        vec![half],
        move |u, v| clear(((u / 3.0).powi(2) + (v / 1.2).powi(2) - 1.0).max(-v)),
    ));

    // The same half, its arc stored from pi to two pi and run backwards.
    let under = Ring {
        corners: vec![place.at(3.0, 0.0), place.at(-3.0, 0.0)],
        outline: vec![arc(ellipse(0.0, 3.0, 1.2), TAU, PI), line()],
    };
    out.push(face(topo, place, "lower half", vec![under], move |u, v| {
        clear(((u / 3.0).powi(2) + (v / 1.2).powi(2) - 1.0).max(v))
    }));

    // A parabola v = u^2 / 4f - 1 cut off at v = 2.
    let (f, top) = (0.4, 2.0);
    let reach = (4.0_f64 * f * (top + 1.0)).sqrt();
    let parabola = Parabola3D::with_axes(place.at(0.0, -1.0), y, x, f).unwrap();
    let bowl = Ring {
        corners: vec![place.at(-reach, top), place.at(reach, top)],
        outline: vec![arc(EdgeCurve::Parabola(parabola), -reach, reach), line()],
    };
    out.push(face(topo, place, "parabola", vec![bowl], move |u, v| {
        clear((u * u / (4.0 * f) - 1.0 - v).max(v - top))
    }));

    // The right branch of u^2 / 0.5^2 - v^2 / 0.8^2 = 1 cut off at u = 4.
    let hyperbola = Hyperbola3D::with_axes(place.at(0.0, 0.0), n, x, 0.5, 0.8).unwrap();
    let end = (4.0_f64 / 0.5).acosh();
    let tip = 0.8 * end.sinh();
    let branch = Ring {
        corners: vec![place.at(4.0, tip), place.at(4.0, -tip)],
        outline: vec![arc(EdgeCurve::Hyperbola(hyperbola), end, -end), line()],
    };
    out.push(face(topo, place, "hyperbola", vec![branch], move |u, v| {
        clear(
            (1.0 + (v / 0.8).powi(2) - (u / 0.5).powi(2))
                .max(-u)
                .max(u - 4.0),
        )
    }));

    // A quarter ellipse, a quarter circle and two lines.
    let circle = Circle3D::with_axes(place.at(0.0, 0.0), n, 1.5, x, y).unwrap();
    let mixed = Ring {
        corners: vec![
            place.at(3.0, 0.0),
            place.at(0.0, 1.5),
            place.at(-1.5, 0.0),
            place.at(0.0, -1.0),
        ],
        outline: vec![
            arc(ellipse(0.0, 3.0, 1.5), 0.0, FRAC_PI_2),
            arc(EdgeCurve::Circle(circle), FRAC_PI_2, PI),
            line(),
            line(),
        ],
    };
    out.push(face(topo, place, "mixed", vec![mixed], move |u, v| {
        let above = if u > 0.0 {
            (u / 3.0).powi(2) + (v / 1.5).powi(2) - 1.0
        } else {
            u.hypot(v) - 1.5
        };
        let under = (-1.0 - u / 1.5 - v).max(u / 3.0 - 1.0 - v);
        clear(if v > 0.0 { above } else { under })
    }));

    // Closed splines, polynomial and with very uneven weights.
    let ring = whole(blob(place, 1.0, |_| 1.0));
    let inside = winding(place, &rim(&ring.corners, &ring.outline));
    out.push(face(topo, place, "spline", vec![ring], inside));
    let uneven = |i: usize| [1.0, 40.0, 0.02, 3.0, 1e-3, 7.0, 0.5, 90.0, 1.0][i];
    let ring = whole(blob(place, 1.0, uneven));
    let inside = winding(place, &rim(&ring.corners, &ring.outline));
    out.push(face(topo, place, "uneven spline", vec![ring], inside));

    // A square with a spline hole, and in it an elliptic island cut in two.
    let hole = whole(blob(place, 1.6, |_| 1.0));
    let within = winding(place, &rim(&hole.corners, &hole.outline));
    let island = Ring {
        corners: vec![place.at(0.6, 0.0), place.at(-0.6, 0.0)],
        outline: vec![arc(ellipse(0.0, 0.6, 0.3), 0.0, PI), line()],
    };
    let rings = vec![square(place, 4.0), hole, island];
    out.push(face(topo, place, "nested", rings, move |u, v| {
        let outer = clear(u.abs().max(v.abs()) - 4.0)?;
        let island = clear(((u / 0.6).powi(2) + (v / 0.3).powi(2) - 1.0).max(-v))?;
        Some(outer && (!within(u, v)? || island))
    }));
    out
}

struct Rng(u64);

impl Rng {
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        #[allow(clippy::cast_precision_loss)]
        let x = (self.0 >> 11) as f64 / (1_u64 << 53) as f64;
        2.0 * x - 1.0
    }
}

fn expected(shape: &Shape, place: Place, u: f64, v: f64, lift: f64) -> Option<(f64, bool)> {
    let inside = (shape.inside)(u, v)?;
    let p = place.at(u, v);
    let rim = || {
        shape
            .rims
            .iter()
            .flatten()
            .map(|r| r.distance(p))
            .fold(f64::INFINITY, f64::min)
    };
    Some((
        if inside {
            lift.abs()
        } else {
            lift.hypot(rim())
        },
        inside,
    ))
}

fn answer(topo: &Topology, p: Point3, face: FaceId) -> f64 {
    let (distance, foot) = match point_to_face(topo, p, face) {
        Ok(Some(found)) => found,
        other => panic!("{other:?} at {p:?} on {face:?}"),
    };
    assert!(((foot - p).length() - distance).abs() <= 1e-9 + 1e-15 * p.x().abs());
    distance
}

#[test]
fn a_point_is_measured_to_a_face_with_any_rim() {
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    for place in places() {
        let mut topo = Topology::new();
        let shapes = shapes(&mut topo, place);
        // What the coordinates of the place itself can resolve.
        let grain = 4.0 * f64::EPSILON * (place.o - Point3::new(0.0, 0.0, 0.0)).length();
        for shape in &shapes {
            let mut seen = [0, 0];
            for i in 0..60 {
                let wide = [1.2, 4.5][i % 2];
                let (u, v) = (wide * rng.unit(), wide * rng.unit());
                let lift = 2.0 * rng.unit();
                let Some((want, inside)) = expected(shape, place, u, v, lift) else {
                    continue;
                };
                seen[usize::from(inside)] += 1;
                let p = place.at(u, v) + place.normal() * lift;
                let got = answer(&topo, p, shape.face);
                assert!(
                    (got - want).abs() <= 1.5e-7 + grain,
                    "{} at ({u}, {v}) + {lift}: {got} for {want}",
                    shape.name
                );
            }
            assert!(seen[0] > 5 && seen[1] > 0, "{} {seen:?}", shape.name);
        }
    }
}

#[test]
fn the_side_of_a_rim_is_the_curves_and_not_a_chords() {
    for place in places() {
        let mut topo = Topology::new();
        let shapes = shapes(&mut topo, place);
        let normal = place.normal();
        for shape in &shapes {
            let trim = PlanarTrim::build(&topo, shape.face, normal).unwrap();
            for piece in shape.rims.iter().flatten() {
                if matches!(piece.curve, EdgeCurve::Line) {
                    continue;
                }
                for k in 1..20 {
                    let s = f64::from(k) / 20.0 + 0.013;
                    let p = piece.at(s);
                    let along = piece.at(s + 1e-6) - piece.at(s - 1e-6);
                    let across = normal.cross(along).normalize().unwrap();
                    // Every ring here runs counterclockwise about its inside.
                    let step = 1e-6;
                    let sides = [
                        trim.contains(p + across * step).unwrap(),
                        trim.contains(p - across * step).unwrap(),
                    ];
                    assert_ne!(sides[0], sides[1], "{} at {s}", shape.name);
                    if shape.rims.len() == 1
                        && shape.name != "hyperbola"
                        && shape.name != "lower half"
                    {
                        assert!(sides[0], "{} at {s}", shape.name);
                    }
                }
            }
        }
    }
}

#[test]
fn a_point_of_the_rim_is_on_the_face() {
    for place in places() {
        let mut topo = Topology::new();
        let shapes = shapes(&mut topo, place);
        let grain = 8.0 * f64::EPSILON * (place.o - Point3::new(0.0, 0.0, 0.0)).length();
        for shape in &shapes {
            for piece in shape.rims.iter().flatten() {
                for k in 0..=8 {
                    let p = piece.at(f64::from(k) / 8.0);
                    let on = answer(&topo, p, shape.face);
                    assert!(on <= 1e-8 + grain, "{}: {on}", shape.name);
                    let over = answer(&topo, p + place.normal() * 0.25, shape.face);
                    assert!(
                        (over - 0.25).abs() <= 1e-8 + grain,
                        "{}: {over}",
                        shape.name
                    );
                }
            }
        }
    }
}

#[test]
fn a_flat_spline_carrier_reads_the_same_rims() {
    let place = places()[1];
    let mut topo = Topology::new();
    let shapes = shapes(&mut topo, place);
    let corner = |u: f64, v: f64| place.at(8.0 * u, 8.0 * v);
    let flat = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            vec![corner(-1.0, -1.0), corner(-1.0, 1.0)],
            vec![corner(1.0, -1.0), corner(1.0, 1.0)],
        ],
        vec![vec![1.0; 2]; 2],
    )
    .unwrap();
    let mut rng = Rng(77);
    for shape in shapes {
        topo.face_mut(shape.face)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(flat.clone()));
        for _ in 0..30 {
            let (u, v, lift) = (4.5 * rng.unit(), 4.5 * rng.unit(), rng.unit());
            let Some((want, _)) = expected(&shape, place, u, v, lift) else {
                continue;
            };
            let p = place.at(u, v) + place.normal() * lift;
            let got = answer(&topo, p, shape.face);
            assert!(
                (got - want).abs() <= 1.5e-7,
                "{}: {got} for {want}",
                shape.name
            );
        }
    }
}

#[test]
fn a_rim_that_leaves_the_plane_is_refused() {
    let place = places()[1];
    let mut topo = Topology::new();
    let lifted = |h: f64| {
        let mut curve = blob(place, 1.0, |_| 1.0);
        let mut points = curve.control_points().to_vec();
        points[4] = points[4] + place.normal() * h;
        curve = NurbsCurve::new(3, curve.knots().to_vec(), points, vec![1.0; 9]).unwrap();
        whole(curve)
    };
    for (h, read) in [(5e-8, true), (1e-5, false), (0.3, false)] {
        let shape = face(&mut topo, place, "lifted", vec![lifted(h)], |_, _| None);
        let got = point_to_face(&topo, place.at(0.1, 0.1), shape.face);
        if read {
            assert!(got.unwrap().unwrap().0 <= 1e-7);
        } else {
            assert!(matches!(got, Err(CheckError::DistanceFailed(_))), "{got:?}");
        }
    }
}

/// A flat spline carrier over a wide square, in the plane of `place`.
fn sheet(place: Place, half: f64) -> FaceSurface {
    let corner = |u: f64, v: f64| place.at(half * u, half * v);
    let ends = vec![0.0, 0.0, 1.0, 1.0];
    let poles = vec![
        vec![corner(-1.0, -1.0), corner(-1.0, 1.0)],
        vec![corner(1.0, -1.0), corner(1.0, 1.0)],
    ];
    let weights = vec![vec![1.0; 2]; 2];
    FaceSurface::Nurbs(NurbsSurface::new(1, 1, ends.clone(), ends, poles, weights).unwrap())
}

fn whole_ellipse(place: Place, major: f64, minor: f64, lift: f64, lean: f64) -> Ring {
    let normal = (place.normal() + place.y * lean).normalize().unwrap();
    let centre = place.o + place.normal() * lift;
    let ellipse =
        Ellipse3D::with_axes(centre, normal, major, minor, place.x, normal.cross(place.x)).unwrap();
    Ring {
        corners: vec![ellipse.evaluate(0.0)],
        outline: vec![arc(EdgeCurve::Ellipse(ellipse), 0.0, TAU)],
    }
}

/// The foot on the face is nearer than any rim in its plane, so however far
/// the point is above, nothing about the rim is asked.
#[test]
fn a_foot_on_the_face_needs_no_rim() {
    let place = places()[0];
    let mut topo = Topology::new();
    let ring = whole_ellipse(place, 50.0, 20.0, 0.0, 0.0);
    let oval = face(&mut topo, place, "oval", vec![ring], |_, _| None).face;
    let curve = whole(blob(place, 1.0, |_| 1.0));
    let spline = face(&mut topo, place, "spline", vec![curve], |_, _| None).face;
    for wide in [false, true] {
        if wide {
            for id in [oval, spline] {
                topo.face_mut(id).unwrap().set_surface(sheet(place, 100.0));
            }
        }
        for lift in [3.0, 1e3, 1e5, 1e7] {
            for (id, u, v) in [(oval, 1.0, 2.0), (spline, 0.1, 0.2)] {
                let found = point_to_face(&topo, place.at(u, v) + place.normal() * lift, id);
                let (distance, foot) = found.unwrap().unwrap();
                assert_eq!(distance.to_bits(), lift.to_bits());
                assert_eq!(foot, place.at(u, v));
            }
        }
        // Past the rim, five along its normal, the foot is where it began.
        for lift in [3.0, 1e3, 3e3, 1.2e4, 1e5, 1e6] {
            for k in 0..12 {
                let (sin, cos) = (0.3 + TAU * f64::from(k) / 12.0).sin_cos();
                let across = (20.0 * cos).hypot(50.0 * sin);
                let (nu, nv) = (20.0 * cos / across, 50.0 * sin / across);
                let p = place.at(50.0 * cos + 5.0 * nu, 20.0 * sin + 5.0 * nv);
                let p = p + place.normal() * lift;
                let (distance, foot) = point_to_face(&topo, p, oval).unwrap().unwrap();
                assert!(
                    (distance - lift.hypot(5.0)).abs() <= 1e-7,
                    "{lift}: {distance}"
                );
                assert!(((foot - p).length() - distance).abs() <= 1e-9 + 1e-15 * lift);
            }
        }
    }
    // A spline carrier with a whole ellipse was always answered.
    let p = place.at(1.0, 2.0) + place.normal() * 1e9;
    assert_eq!(
        point_to_face(&topo, p, oval).unwrap().unwrap().0.to_bits(),
        1e9_f64.to_bits()
    );
}

#[test]
fn a_whole_ellipse_off_the_plane_is_refused() {
    for place in places() {
        for (lift, lean, read) in [
            (0.0, 0.0, true),
            (3e-8, 0.0, true),
            (0.01, 0.0, false),
            (-2e-6, 0.0, false),
            (0.0, 1e-3, false),
        ] {
            // Coordinates that far do not hold the smallest lift.
            if read && lift > 0.0 && place.o.x().abs() > 1e5 {
                continue;
            }
            let mut topo = Topology::new();
            let ring = || whole_ellipse(place, 3.0, 1.0, lift, lean);
            let disc = face(&mut topo, place, "disc", vec![ring()], |_, _| None).face;
            let rings = vec![square(place, 4.0), ring()];
            let holed = face(&mut topo, place, "holed", rings, |_, _| None).face;
            for (id, u, inside) in [(disc, 0.0, true), (holed, 3.5, true), (holed, 0.0, false)] {
                let got = point_to_face(&topo, place.at(u, 0.0), id);
                if read {
                    let want = if inside { 0.0 } else { 1.0 };
                    assert!((got.unwrap().unwrap().0 - want).abs() <= 1.5e-7);
                } else {
                    assert!(
                        matches!(got, Err(CheckError::DistanceFailed(_))),
                        "{lift} {lean}: {got:?}"
                    );
                }
            }
        }
    }
}

/// Out there one rounding of a coordinate is more than the tolerance.
#[test]
fn rims_too_far_out_for_the_tolerance_are_refused() {
    let v = |a: f64, b: f64, c: f64| Point3::new(a, b, c);
    for (far, read) in [(f64::from(1 << 20), true), (2_f64.powi(31), false)] {
        let mut topo = Topology::new();
        let place = Place::new([far, far, 0.0], [1.0, 1.0, 0.0], [1.0, -1.0, 0.0]);
        let poles = vec![
            v(far, far, -3.0),
            v(far + 4.0, far - 4.0, 0.0),
            v(far, far, 3.0),
        ];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let bow = NurbsCurve::new(2, knots, poles.clone(), vec![1.0; 3]).unwrap();
        let bow = Ring {
            corners: vec![poles[0], poles[2]],
            outline: vec![arc(EdgeCurve::NurbsCurve(bow), 0.0, 1.0), line()],
        };
        let oval = whole_ellipse(place, 3.0, 2.0, 0.0, 0.0);
        for ring in [bow, oval] {
            let id = face(&mut topo, place, "far", vec![ring], |_, _| None).face;
            for p in [v(far + 1.0, far - 1.0, 0.0), v(far + 9.0, far - 9.0, 0.0)] {
                let got = point_to_face(&topo, p, id);
                if read {
                    got.unwrap().unwrap();
                } else {
                    assert!(matches!(got, Err(CheckError::DistanceFailed(_))), "{got:?}");
                }
            }
            let trim = PlanarTrim::build(&topo, id, place.normal()).unwrap();
            if read {
                assert!(trim.contains(v(far + 1.0, far - 1.0, 0.0)).unwrap());
            }
        }
    }
}

/// Places whose sheets are exactly affine, whatever is rounded: only such a
/// carrier is known to be a plane.
fn square_places() -> [Place; 3] {
    [
        places()[0],
        Place::new([3.0, -7.0, 2.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        Place::new([1e4, 2e4, -1.5e4], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]),
    ]
}

/// A lobe far narrower in its parameter than an estimate's samples, on a
/// spline carrier: the foot lies off the carrier's own patch, or on it.
#[test]
fn a_narrow_lobe_is_found_from_off_the_patch() {
    let knots = [
        0.0, 0.0, 0.0, 0.2, 0.4, 0.48, 0.482, 0.484, 0.486, 0.6, 0.8, 1.0, 1.0, 1.0,
    ];
    let poles = [
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.2),
        (2.2, -2.0),
        (0.9, -0.1),
        (5.7, 0.0),
        (0.9, 0.1),
        (2.2, 2.0),
        (0.0, 1.2),
        (-1.0, 1.0),
        (-1.0, 0.0),
    ];
    for place in square_places() {
        let mut topo = Topology::new();
        let poles: Vec<Point3> = poles.iter().map(|&(u, v)| place.at(u, v)).collect();
        let lobe = NurbsCurve::new(2, knots.to_vec(), poles, vec![1.0; 11]).unwrap();
        let ring = || vec![whole(lobe.clone())];
        let shape = face(&mut topo, place, "lobe", ring(), |_, _| None);
        // The search of this test itself needs samples inside the lobe.
        let tip = (0..=6000_u32).map(|i| lobe.evaluate(0.48 + 1e-6 * f64::from(i)));
        let tip: Vec<Point3> = tip.collect();
        for half in [0.0, 4.5, 5.0, 5.875, 7.0] {
            if half > 0.0 {
                let carrier = sheet(place, half);
                topo.face_mut(shape.face).unwrap().set_surface(carrier);
            }
            for (u, v, lift) in [(6.0, -2.0, 0.1), (6.0, 0.0, 0.0), (4.7, 3.0, -2.0)] {
                let p = place.at(u, v) + place.normal() * lift;
                let near = tip.iter().map(|&q| (p - q).length());
                let want = near.fold(f64::INFINITY, f64::min);
                let got = answer(&topo, p, shape.face);
                assert!((got - want).abs() <= 1e-6, "{half}: {got} for {want}");
            }
            // Too far out to prove, and answered all the same off a carrier.
            let far = point_to_face(&topo, place.at(6e7, 1.0), shape.face);
            assert_eq!(far.is_ok(), half > 0.0, "{half}: {far:?}");
        }
    }
}

/// A rim sewn a little off its plane, within its edges' own tolerance: the
/// plane is the carrier's, wherever the rim's vertices are.
#[test]
fn a_rim_sewn_off_the_plane_still_competes() {
    let above = 1e-5;
    for place in square_places() {
        let ellipse = Ellipse3D::with_axes(
            place.o + place.normal() * above,
            place.normal(),
            3.0,
            1.2,
            place.x,
            place.y,
        )
        .unwrap();
        let ends = [ellipse.evaluate(0.0), ellipse.evaluate(PI)];
        for wide in [false, true] {
            let mut topo = Topology::new();
            let half = Ring {
                corners: ends.to_vec(),
                outline: vec![arc(EdgeCurve::Ellipse(ellipse.clone()), 0.0, PI), line()],
            };
            let id = face(&mut topo, place, "half", vec![half], |_, _| None).face;
            let outer = topo.face(id).unwrap().outer_wire();
            let edges: Vec<_> = topo.wire(outer).unwrap().edges().to_vec();
            for oriented in edges {
                let edge = topo.edge_mut(oriented.edge()).unwrap();
                edge.set_tolerance(Some(2e-5)).unwrap();
            }
            if wide {
                topo.face_mut(id).unwrap().set_surface(sheet(place, 8.0));
            }
            for (v, lift) in [(1.1999, 0.01), (1.19999, 0.001), (1.1999, -0.01)] {
                let p = place.at(0.0, v) + place.normal() * lift;
                let plane: f64 = lift.abs();
                let want = plane.min((1.2 - v).hypot(lift - above));
                let got = answer(&topo, p, id);
                assert!((got - want).abs() <= 1.5e-7, "{wide}: {got} for {want}");
            }
        }
    }
}
