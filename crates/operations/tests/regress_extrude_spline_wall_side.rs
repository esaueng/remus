//! The side of an extruded wall when its profile edge turns a long way
//! between its ends.
//!
//! `extrude` chose a ruled wall's side by comparing the wall's normal at the
//! middle of the carrier with the edge's chord. A spline that has turned back
//! on its chord by then (a hook, an S) got its wall inside out, and the
//! volume and every later classification with it, without an error. A closed
//! ellipse used against its own direction and a carrier that runs on past its
//! trim were read the same way. A closed curve used against its direction in a
//! hole had its pieces joined out of order, which left its wires open.
//!
//! The side also rests on which way each wire winds. A hole of two spline
//! edges has no winding in its vertices, and a carrier may leave the profile's
//! plane beyond its trim.
//!
//! The oracles here are independent of the kernel: the profile's area by
//! Green's theorem over its own formulas (Gauss-Legendre on every knot span,
//! exact on polynomials), and a point-in-polygon test on a fine polyline of
//! the profile, which says on which side of each wall the material lies.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::curves::{Ellipse3D, Hyperbola3D, Parabola3D};
use remus_math::nurbs::NurbsCurve;
use remus_math::vec::{Point3, Vec3};
use remus_operations::extrude::extrude;
use remus_operations::measure::solid_volume;
use remus_operations::tessellate::{TriangleMesh, edge_census, tessellate_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

type P2 = [f64; 2];

/// One edge of a profile in its own plane, traced from `t0` to `t1`.
#[derive(Clone)]
enum Shape {
    Line(P2, P2),
    Spline {
        degree: usize,
        knots: Vec<f64>,
        /// `x`, `y` and weight.
        poles: Vec<[f64; 3]>,
        /// How high each pole stands over the profile's plane.
        lift: Vec<f64>,
    },
    /// `c + a cos t (cos r, sin r) + b sin t (-sin r, cos r)`
    Ellipse {
        c: P2,
        a: f64,
        b: f64,
        r: f64,
    },
    /// `(t, t^2 / 4f)`
    Parabola {
        f: f64,
    },
    /// `(a cosh t, b sinh t)`
    Hyperbola {
        a: f64,
        b: f64,
    },
}

#[derive(Clone)]
struct Piece {
    shape: Shape,
    trim: (f64, f64),
}

/// 8-point Gauss-Legendre nodes and weights on `[-1, 1]`, one half.
const GAUSS: [(f64, f64); 4] = [
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
    (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
];

/// The homogeneous point of a spline at `t`, by de Boor's algorithm.
fn de_boor(degree: usize, knots: &[f64], poles: &[[f64; 3]], t: f64) -> [f64; 3] {
    let last = poles.len() - 1;
    let span = (degree..=last)
        .rev()
        .find(|&i| knots[i] <= t && knots[i] < knots[i + 1])
        .unwrap_or(degree);
    let mut d: Vec<[f64; 3]> = (0..=degree).map(|j| poles[j + span - degree]).collect();
    for r in 1..=degree {
        for j in (r..=degree).rev() {
            let low = knots[j + span - degree];
            let high = knots[j + 1 + span - r];
            let s = (t - low) / (high - low);
            for k in 0..3 {
                d[j][k] = (1.0 - s) * d[j - 1][k] + s * d[j][k];
            }
        }
    }
    d[degree]
}

impl Piece {
    fn line(from: P2, to: P2) -> Self {
        Self {
            shape: Shape::Line(from, to),
            trim: (0.0, 1.0),
        }
    }

    /// A clamped spline with uniform weights and interior knots.
    fn spline(poles: &[P2]) -> Self {
        let inner = poles.len() - 4;
        let knots = std::iter::repeat_n(0.0, 4)
            .chain((1..=inner).map(|i| i as f64))
            .chain(std::iter::repeat_n(inner as f64 + 1.0, 4))
            .collect();
        Self::rational(knots, poles, &vec![1.0; poles.len()])
    }

    fn rational(knots: Vec<f64>, poles: &[P2], weights: &[f64]) -> Self {
        let trim = (knots[3], knots[poles.len()]);
        Self {
            shape: Shape::Spline {
                degree: 3,
                knots,
                poles: poles
                    .iter()
                    .zip(weights)
                    .map(|(p, &w)| [p[0], p[1], w])
                    .collect(),
                lift: vec![0.0; poles.len()],
            },
            trim,
        }
    }

    fn lifted(mut self, heights: &[f64]) -> Self {
        if let Shape::Spline { lift, .. } = &mut self.shape {
            *lift = heights.to_vec();
        }
        self
    }

    fn trimmed(mut self, from: f64, to: f64) -> Self {
        self.trim = (from, to);
        self
    }

    /// The point and derivative at `t`, from this file's own formulas.
    fn at(&self, t: f64) -> (P2, P2) {
        match &self.shape {
            Shape::Line(a, b) => {
                let d = [b[0] - a[0], b[1] - a[1]];
                ([a[0] + t * d[0], a[1] + t * d[1]], d)
            }
            Shape::Spline {
                degree,
                knots,
                poles,
                ..
            } => {
                let lifted: Vec<[f64; 3]> = poles
                    .iter()
                    .map(|p| [p[0] * p[2], p[1] * p[2], p[2]])
                    .collect();
                let slopes: Vec<[f64; 3]> = lifted
                    .windows(2)
                    .enumerate()
                    .map(|(i, w)| {
                        let scale = *degree as f64 / (knots[i + degree + 1] - knots[i + 1]);
                        std::array::from_fn(|k| scale * (w[1][k] - w[0][k]))
                    })
                    .collect();
                let q = de_boor(*degree, knots, &lifted, t);
                let dq = de_boor(degree - 1, &knots[1..knots.len() - 1], &slopes, t);
                let p = [q[0] / q[2], q[1] / q[2]];
                (
                    p,
                    [(dq[0] - p[0] * dq[2]) / q[2], (dq[1] - p[1] * dq[2]) / q[2]],
                )
            }
            Shape::Ellipse { c, a, b, r } => {
                let (u, v) = ([r.cos(), r.sin()], [-r.sin(), r.cos()]);
                let (x, y) = (a * t.cos(), b * t.sin());
                let (dx, dy) = (-a * t.sin(), b * t.cos());
                (
                    [c[0] + x * u[0] + y * v[0], c[1] + x * u[1] + y * v[1]],
                    [dx * u[0] + dy * v[0], dx * u[1] + dy * v[1]],
                )
            }
            Shape::Parabola { f } => ([t, t * t / (4.0 * f)], [1.0, t / (2.0 * f)]),
            Shape::Hyperbola { a, b } => {
                ([a * t.cosh(), b * t.sinh()], [a * t.sinh(), b * t.cosh()])
            }
        }
    }

    fn is_polynomial(&self) -> bool {
        match &self.shape {
            Shape::Line(..) => true,
            Shape::Spline { poles, .. } => poles.iter().all(|p| p[2].to_bits() == 1f64.to_bits()),
            Shape::Ellipse { .. } | Shape::Parabola { .. } | Shape::Hyperbola { .. } => false,
        }
    }

    fn start(&self) -> P2 {
        self.at(self.trim.0).0
    }

    /// Parameters that cut the trim into its polynomial spans, each halved
    /// `depth` times for the shapes that are not polynomials.
    fn cuts(&self) -> Vec<f64> {
        let (a, b) = self.trim;
        let (mut ends, pieces) = match &self.shape {
            Shape::Line(..) => (vec![a, b], 1),
            Shape::Spline { knots, .. } => {
                let mut ends = vec![a];
                for &k in knots {
                    if k > a && k < b && k > *ends.last().unwrap() {
                        ends.push(k);
                    }
                }
                ends.push(b);
                (ends, 32)
            }
            Shape::Ellipse { .. } | Shape::Parabola { .. } | Shape::Hyperbola { .. } => {
                (vec![a, b], 64)
            }
        };
        let last = ends.pop().unwrap();
        ends.push(last);
        ends.windows(2)
            .flat_map(|w| {
                let (lo, hi) = (w[0], w[1]);
                (0..pieces).map(move |i| lo + (hi - lo) * f64::from(i) / f64::from(pieces))
            })
            .chain([last])
            .collect()
    }

    /// `1/2 ∮ x dy - y dx` along this piece.
    fn area(&self) -> f64 {
        self.cuts()
            .windows(2)
            .map(|w| {
                let (mid, half) = (f64::midpoint(w[0], w[1]), 0.5 * (w[1] - w[0]));
                GAUSS
                    .iter()
                    .flat_map(|&(x, weight)| [(x, weight), (-x, weight)])
                    .map(|(x, weight)| {
                        let (p, d) = self.at(mid + half * x);
                        0.5 * half * weight * (p[0] * d[1] - p[1] * d[0])
                    })
                    .sum::<f64>()
            })
            .sum()
    }
}

/// How a loop of pieces is stored in its wire.
#[derive(Clone, Copy, Debug)]
struct Stored {
    /// Walk the loop against its listed order.
    backwards: bool,
    /// Store every edge from its far end, so that the wire uses it reversed.
    flipped: bool,
    /// The piece the wire starts with.
    first: usize,
}

const PLAIN: Stored = Stored {
    backwards: false,
    flipped: false,
    first: 0,
};

/// The profile plane: `p -> origin + scale (x u + y v)`.
#[derive(Clone, Copy)]
struct Frame {
    origin: Point3,
    u: Vec3,
    v: Vec3,
    scale: f64,
}

impl Frame {
    fn flat() -> Self {
        Self {
            origin: Point3::new(0.0, 0.0, 0.0),
            u: Vec3::new(1.0, 0.0, 0.0),
            v: Vec3::new(0.0, 1.0, 0.0),
            scale: 1.0,
        }
    }

    /// A frame turned off every axis.
    fn turned(scale: f64, origin: Point3) -> Self {
        let n = Vec3::new(0.3, -0.5, 0.8).normalize().unwrap();
        let u = n.cross(Vec3::new(0.2, 0.9, 0.1)).normalize().unwrap();
        Self {
            origin,
            u,
            v: n.cross(u),
            scale,
        }
    }

    fn normal(&self) -> Vec3 {
        self.u.cross(self.v)
    }

    fn vector(&self, p: P2) -> Vec3 {
        self.u * (p[0] * self.scale) + self.v * (p[1] * self.scale)
    }

    fn point(&self, p: P2) -> Point3 {
        self.origin + self.vector(p)
    }

    /// The plane coordinates of a point, read along `sweep`.
    fn read(&self, p: Point3, sweep: Vec3) -> P2 {
        let n = self.normal();
        let arm = p - self.origin;
        let arm = arm - sweep * (n.dot(arm) / n.dot(sweep));
        [arm.dot(self.u) / self.scale, arm.dot(self.v) / self.scale]
    }

    fn curve(&self, piece: &Piece) -> EdgeCurve {
        let (n, s) = (self.normal(), self.scale);
        match &piece.shape {
            Shape::Line(..) => EdgeCurve::Line,
            Shape::Spline {
                degree,
                knots,
                poles,
                lift,
            } => EdgeCurve::NurbsCurve(
                NurbsCurve::new(
                    *degree,
                    knots.clone(),
                    poles
                        .iter()
                        .zip(lift)
                        .map(|(p, h)| self.point([p[0], p[1]]) + n * (h * s))
                        .collect(),
                    poles.iter().map(|p| p[2]).collect(),
                )
                .unwrap(),
            ),
            Shape::Ellipse { c, a, b, r } => {
                let major = self.u * r.cos() + self.v * r.sin();
                EdgeCurve::Ellipse(
                    Ellipse3D::new_with_ref(self.point(*c), n, a * s, b * s, major).unwrap(),
                )
            }
            Shape::Parabola { f } => EdgeCurve::Parabola(
                Parabola3D::with_axes(self.origin, self.v, self.u, f * s).unwrap(),
            ),
            Shape::Hyperbola { a, b } => EdgeCurve::Hyperbola(
                Hyperbola3D::with_axes(self.origin, n, self.u, a * s, b * s).unwrap(),
            ),
        }
    }
}

/// A profile edge with the piece it traces.
struct Traced {
    edge: EdgeId,
    piece: Piece,
}

fn add_loop(
    topo: &mut Topology,
    frame: &Frame,
    pieces: &[Piece],
    stored: Stored,
    traced: &mut Vec<Traced>,
) -> WireId {
    let n = pieces.len();
    // The carrier of a flipped edge is reversed with it. A conic keeps its own
    // direction, so it is stored forwards.
    let scale = frame.scale;
    let vertices: Vec<_> = pieces
        .iter()
        .map(|piece| topo.add_vertex(Vertex::new(frame.point(piece.start()), 1e-9 * scale)))
        .collect();
    let mut uses: Vec<OrientedEdge> = pieces
        .iter()
        .enumerate()
        .map(|(i, piece)| {
            let (from, to) = (vertices[i], vertices[(i + 1) % n]);
            let turnable = matches!(piece.shape, Shape::Line(..) | Shape::Spline { .. });
            let flip = stored.flipped && turnable;
            let (mut piece, from, to) = if flip {
                (reversed(piece), to, from)
            } else {
                (piece.clone(), from, to)
            };
            let curve = frame.curve(&piece);
            if matches!(curve, EdgeCurve::Parabola(_)) {
                // The kernel measures a parabola's parameter along `u`.
                piece.trim = (piece.trim.0 * scale, piece.trim.1 * scale);
            }
            let line = matches!(curve, EdgeCurve::Line);
            let mut edge = Edge::new(from, to, curve);
            if !line {
                edge.set_trim(Some(piece.trim));
            }
            let edge = topo.add_edge(edge);
            traced.push(Traced { edge, piece });
            OrientedEdge::new(edge, !flip)
        })
        .collect();
    if stored.backwards {
        uses.reverse();
        for oe in &mut uses {
            *oe = OrientedEdge::new(oe.edge(), !oe.is_forward());
        }
    }
    uses.rotate_left(stored.first % n);
    topo.add_wire(Wire::new(uses, true).unwrap())
}

/// The same curve run from its end to its start.
fn reversed(piece: &Piece) -> Piece {
    match &piece.shape {
        Shape::Line(a, b) => Piece::line(*b, *a),
        Shape::Spline {
            degree,
            knots,
            poles,
            lift,
        } => {
            let sum = knots[0] + knots[knots.len() - 1];
            Piece {
                shape: Shape::Spline {
                    degree: *degree,
                    knots: knots.iter().rev().map(|k| sum - k).collect(),
                    poles: poles.iter().rev().copied().collect(),
                    lift: lift.iter().rev().copied().collect(),
                },
                trim: (sum - piece.trim.1, sum - piece.trim.0),
            }
        }
        Shape::Ellipse { .. } | Shape::Parabola { .. } | Shape::Hyperbola { .. } => piece.clone(),
    }
}

/// Whether `p` lies inside the loops, by crossings of a ray with a fine
/// polyline of each.
fn inside(loops: &[Vec<P2>], p: P2) -> bool {
    let mut odd = false;
    for outline in loops {
        for (a, b) in outline
            .iter()
            .zip(outline.iter().cycle().skip(1))
            .take(outline.len())
        {
            if (a[1] > p[1]) != (b[1] > p[1])
                && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
            {
                odd = !odd;
            }
        }
    }
    odd
}

fn mesh_volume(mesh: &TriangleMesh, origin: Point3) -> f64 {
    mesh.indices
        .chunks_exact(3)
        .map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize] - origin);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

/// Extrude loops (the first is the outer one, the rest are holes) and hold the
/// body to the oracles.
fn check(what: &str, frame: &Frame, loops: &[(Vec<Piece>, Stored)], sweep: Vec3) -> SolidId {
    let mut topo = Topology::new();
    let mut traced = Vec::new();
    let wires: Vec<WireId> = loops
        .iter()
        .map(|(pieces, stored)| add_loop(&mut topo, frame, pieces, *stored, &mut traced))
        .collect();
    let normal = frame.normal();
    let d = normal.dot(frame.origin - Point3::new(0.0, 0.0, 0.0));
    let face = topo.add_face(Face::new(
        wires[0],
        wires[1..].to_vec(),
        FaceSurface::Plane { normal, d },
    ));
    let sweep = sweep * frame.scale;
    let solid = extrude(&mut topo, face, sweep, 1.0).unwrap_or_else(|e| panic!("{what}: {e}"));

    let report = validate_solid(&topo, solid).unwrap();
    assert!(report.is_valid(), "{what}: {:?}", report.issues);

    // Every wall's normal leaves the material all along the wall.
    let outlines: Vec<Vec<P2>> = loops
        .iter()
        .map(|(pieces, _)| {
            pieces
                .iter()
                .flat_map(|piece| {
                    let mut cuts = piece.cuts();
                    cuts.pop();
                    let ends: Vec<f64> = cuts.iter().copied().chain([piece.trim.1]).collect();
                    let points: Vec<P2> = ends
                        .windows(2)
                        .flat_map(|w| {
                            let (a, b) = (w[0], w[1]);
                            (0..16).map(move |i| a + (b - a) * f64::from(i) / 16.0)
                        })
                        .map(|t| piece.at(t).0)
                        .collect();
                    points
                })
                .collect()
        })
        .collect();
    let mut walls = 0;
    for id in solid_faces(&topo, solid).unwrap() {
        let face = topo.face(id).unwrap();
        let wire = topo.wire(face.outer_wire()).unwrap();
        // A wall holds one profile edge; the cap at the profile holds all.
        let mut own = traced
            .iter()
            .filter(|t| wire.edges().iter().any(|oe| oe.edge() == t.edge));
        let Some(Traced { piece, .. }) = own.next() else {
            continue;
        };
        if own.next().is_some() || wire.edges().len() < 3 {
            continue;
        }
        walls += 1;
        let sense = if face.is_reversed() { -1.0 } else { 1.0 };
        for i in 1..40 {
            let s = f64::from(i) / 40.0;
            let (native, foot) = match face.surface() {
                FaceSurface::Plane { normal, .. } => (
                    *normal,
                    piece.at(piece.trim.0 + s * (piece.trim.1 - piece.trim.0)).0,
                ),
                FaceSurface::Nurbs(surface) => {
                    // A spline wall keeps the edge's own parameter; a conic
                    // wall covers exactly the edge.
                    let (lo, hi) = if matches!(piece.shape, Shape::Spline { .. }) {
                        piece.trim
                    } else {
                        surface.domain_v()
                    };
                    let v = lo + s * (hi - lo);
                    let at = surface.evaluate(0.5, v);
                    (surface.normal(0.5, v).unwrap(), frame.read(at, sweep))
                }
                other => panic!("{what}: unexpected wall {other:?}"),
            };
            let out = native * sense;
            let step = [out.dot(frame.u) * 1e-3, out.dot(frame.v) * 1e-3];
            assert!(
                !inside(&outlines, [foot[0] + step[0], foot[1] + step[1]])
                    && inside(&outlines, [foot[0] - step[0], foot[1] - step[1]]),
                "{what}: the wall at {foot:?} faces into the material"
            );
        }
    }
    assert!(walls > 0, "{what}: no wall was checked");

    // Volume against Green's theorem.
    let area: f64 = loops
        .iter()
        .enumerate()
        .map(|(i, (pieces, _))| {
            let area = pieces.iter().map(Piece::area).sum::<f64>().abs();
            if i == 0 { area } else { -area }
        })
        .sum();
    let expected = area * frame.scale * frame.scale * normal.dot(sweep).abs();
    // `solid_volume` integrates polynomial caps exactly and reads the others
    // off a mesh, which is good to a few parts in ten thousand here.
    let exact = loops
        .iter()
        .flat_map(|(pieces, _)| pieces)
        .all(Piece::is_polynomial);
    let (deflection, slack) = if exact { (0.01, 1e-7) } else { (1e-3, 1e-3) };
    let volume = solid_volume(&topo, solid, deflection * frame.scale).unwrap();
    assert!(
        (volume - expected).abs() <= slack * expected,
        "{what}: volume {volume}, by Green's theorem {expected}"
    );

    let mesh = tessellate_solid(&topo, solid, 5e-3 * frame.scale).unwrap();
    let census = edge_census(&mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{what}: open mesh"
    );
    let meshed = mesh_volume(&mesh, frame.origin);
    assert!(
        (meshed - expected).abs() <= 0.02 * expected,
        "{what}: the mesh encloses {meshed}, not {expected}"
    );
    solid
}

const HOOK: [P2; 8] = [
    [0.0, 0.0],
    [4.0, -1.0],
    [9.0, 0.0],
    [10.0, 4.0],
    [7.0, 7.0],
    [3.0, 6.5],
    [2.0, 3.5],
    [3.0, 1.0],
];
const ESS: [P2; 6] = [
    [0.0, 0.0],
    [9.0, 0.0],
    [9.0, 2.0],
    [1.0, 2.0],
    [1.0, 4.0],
    [10.0, 4.0],
];

/// A hook: the edge turns by more than half a turn between its ends.
fn hook() -> Vec<Piece> {
    vec![Piece::spline(&HOOK), Piece::line(HOOK[7], HOOK[0])]
}

/// An S whose middle runs back against its chord.
fn ess() -> Vec<Piece> {
    let corners = [ESS[5], [10.0, 7.0], [0.0, 7.0], ESS[0]];
    std::iter::once(Piece::spline(&ESS))
        .chain(corners.windows(2).map(|w| Piece::line(w[0], w[1])))
        .collect()
}

/// The hook with very uneven weights and knots.
fn uneven_hook() -> Vec<Piece> {
    let knots = vec![
        0.0, 0.0, 0.0, 0.0, 0.2, 0.5, 2.0, 5.0, 12.0, 12.0, 12.0, 12.0,
    ];
    let weights = [1.0, 5.0, 0.3, 2.0, 0.5, 4.0, 1.0, 0.7];
    vec![
        Piece::rational(knots, &HOOK, &weights),
        Piece::line(HOOK[7], HOOK[0]),
    ]
}

/// The S on a carrier that runs on past both ends of the edge.
fn trimmed_ess() -> Vec<Piece> {
    let edge = Piece::spline(&ESS).trimmed(0.25, 2.9);
    let (from, to) = (edge.start(), edge.at(edge.trim.1).0);
    let corners = [to, [11.0, 7.0], [-1.0, 7.0], [-1.0, -1.0], from];
    std::iter::once(edge)
        .chain(corners.windows(2).map(|w| Piece::line(w[0], w[1])))
        .collect()
}

/// A closed waisted spline cut in two at the knots `a` and `b`.
fn waist(a: usize, b: usize) -> Vec<Piece> {
    let count = 10;
    let pole = |i: usize| {
        let angle = TAU * i as f64 / count as f64;
        let r = 5.0 + 2.4 * (2.0 * angle).cos() + 0.8 * (3.0 * angle).sin();
        [r * angle.cos(), r * angle.sin()]
    };
    // Each edge takes the spans it needs of the periodic uniform cubic.
    let edge = |from: usize, to: usize| {
        let poles: Vec<P2> = (from..to + 3).map(|i| pole(i % count)).collect();
        let knots = (0..poles.len() + 4).map(|i| i as f64).collect();
        Piece::rational(knots, &poles, &vec![1.0; poles.len()])
    };
    vec![edge(a, b), edge(b, a + count)]
}

fn block(x: f64, y: f64) -> Vec<Piece> {
    let c = [[-x, -y], [x, -y], [x, y], [-x, y]];
    (0..4).map(|i| Piece::line(c[i], c[(i + 1) % 4])).collect()
}

fn families() -> Vec<(&'static str, Vec<Piece>)> {
    vec![
        ("hook", hook()),
        ("S", ess()),
        ("uneven hook", uneven_hook()),
        ("trimmed S", trimmed_ess()),
        ("waist cut 0-3", waist(0, 3)),
        ("waist cut 1-8", waist(1, 8)),
        ("waist cut 4-6", waist(4, 6)),
    ]
}

const UP: Vec3 = Vec3::new(0.0, 0.0, 3.0);

fn each_storage(pieces: usize, mut run: impl FnMut(Stored)) {
    for backwards in [false, true] {
        for flipped in [false, true] {
            for first in 0..pieces {
                run(Stored {
                    backwards,
                    flipped,
                    first,
                });
            }
        }
    }
}

#[test]
fn a_turning_spline_edge_faces_out_however_its_wire_is_stored() {
    for (name, pieces) in families() {
        each_storage(pieces.len(), |stored| {
            for sweep in [UP, -UP] {
                let what = format!("{name} {stored:?} along {sweep:?}");
                check(&what, &Frame::flat(), &[(pieces.clone(), stored)], sweep);
            }
        });
    }
}

#[test]
fn a_turning_spline_hole_faces_out_of_the_material() {
    let outer = block(14.0, 14.0);
    for (name, pieces) in families() {
        each_storage(pieces.len(), |stored| {
            // A hole winds against the outer wire.
            let around = Stored {
                backwards: !stored.backwards,
                ..PLAIN
            };
            for sweep in [UP, -UP] {
                let what = format!("{name} hole {stored:?} in {around:?} along {sweep:?}");
                let loops = [(outer.clone(), around), (pieces.clone(), stored)];
                check(&what, &Frame::flat(), &loops, sweep);
            }
        });
    }
}

#[test]
fn turned_scaled_far_and_slanted_sweeps_face_out() {
    let frames = [
        Frame::turned(1.0, Point3::new(1.0, 2.0, 3.0)),
        Frame::turned(1e-2, Point3::new(0.0, 0.0, 0.0)),
        Frame::turned(300.0, Point3::new(-40.0, 1e3, 7.0)),
        Frame::turned(1.0, Point3::new(1e3, -2e3, 3e3)),
    ];
    for (name, pieces) in families() {
        for (i, frame) in frames.iter().enumerate() {
            let n = frame.normal();
            for sweep in [n * 2.0, n * -2.0, n * 1.5 + frame.u - frame.v * 0.7] {
                for backwards in [false, true] {
                    let stored = Stored { backwards, ..PLAIN };
                    let what = format!("{name} {stored:?}, frame {i}, along {sweep:?}");
                    check(&what, frame, &[(pieces.clone(), stored)], sweep);
                }
            }
        }
    }
}

#[test]
fn conic_edges_face_out_in_both_wire_directions() {
    let conic = |shape: Shape, t0: f64, t1: f64| Piece {
        shape,
        trim: (t0, t1),
    };
    let ellipse = Shape::Ellipse {
        c: [1.0, 2.0],
        a: 5.0,
        b: 2.0,
        r: 0.4,
    };
    let closed_by_a_line = |arc: Piece| {
        let ends = (arc.at(arc.trim.1).0, arc.start());
        vec![arc, Piece::line(ends.0, ends.1)]
    };
    let profiles = [
        ("ellipse", vec![conic(ellipse.clone(), 0.0, TAU)]),
        ("ellipse arc", closed_by_a_line(conic(ellipse, 0.7, 5.9))),
        (
            "parabola",
            closed_by_a_line(conic(Shape::Parabola { f: 0.5 }, -3.0, 2.0)),
        ),
        (
            "hyperbola",
            closed_by_a_line(conic(Shape::Hyperbola { a: 2.0, b: 1.5 }, -1.2, 1.6)),
        ),
    ];
    for (name, pieces) in profiles {
        for backwards in [false, true] {
            for sweep in [UP, -UP] {
                let stored = Stored { backwards, ..PLAIN };
                let what = format!("{name} {stored:?} along {sweep:?}");
                check(&what, &Frame::flat(), &[(pieces.clone(), stored)], sweep);
                // The hyperbola's arc and line close clockwise as listed.
                let clockwise = pieces.iter().map(Piece::area).sum::<f64>() < 0.0;
                let around = Stored {
                    backwards: backwards == clockwise,
                    ..PLAIN
                };
                let loops = [(block(14.0, 14.0), around), (pieces.clone(), stored)];
                check(&format!("{what}, as a hole"), &Frame::flat(), &loops, sweep);
            }
        }
    }
}

/// Two arches, each on a carrier that leaves the profile's plane beyond its
/// trim. The wire's only two vertices lie on one line.
fn arches_on_straying_carriers() -> Vec<Piece> {
    let arch = |turn: f64| {
        let poles = [
            [-5.0, 0.0],
            [-3.0, -4.0],
            [3.0, -4.0],
            [5.0, 0.0],
            [11.0, 12.0],
            [-8.0, 12.0],
            [-10.0, 12.0],
        ]
        .map(|p: P2| [turn * p[0], turn * p[1]]);
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 4.0, 4.0, 4.0, 4.0];
        Piece::rational(knots, &poles, &[1.0; 7])
            .lifted(&[0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 5.0])
            .trimmed(0.0, 1.0)
    };
    vec![arch(1.0), arch(-1.0)]
}

/// The same outline on carriers of its own, whose middle poles stand `lift`
/// over the plane.
fn slightly_bent_arches(lift: f64) -> Vec<Piece> {
    let arch = |turn: f64| {
        let poles = [[-5.0, 0.0], [-3.0, -4.0], [3.0, -4.0], [5.0, 0.0]]
            .map(|p: P2| [turn * p[0], turn * p[1]]);
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        Piece::rational(knots, &poles, &[1.0; 4]).lifted(&[0.0, lift, lift, 0.0])
    };
    vec![arch(1.0), arch(-1.0)]
}

#[test]
fn a_carrier_that_leaves_the_plane_beyond_its_trim_keeps_the_winding() {
    let frames = [
        Frame::flat(),
        Frame::turned(1.0, Point3::new(1.0, 2.0, 3.0)),
        Frame::turned(1.0, Point3::new(1e3, -2e3, 3e3)),
    ];
    let arches = arches_on_straying_carriers();
    for (i, frame) in frames.iter().enumerate() {
        let n = frame.normal();
        for sweep in [n * 3.0, n * -3.0, n * 1.5 + frame.u - frame.v * 0.7] {
            each_storage(2, |stored| {
                let what = format!("{stored:?}, frame {i}, along {sweep:?}");
                check(&what, frame, &[(arches.clone(), stored)], sweep);
                let around = Stored {
                    backwards: !stored.backwards,
                    ..PLAIN
                };
                let loops = [(block(14.0, 14.0), around), (arches.clone(), stored)];
                check(&format!("hole {what} in {around:?}"), frame, &loops, sweep);
            });
        }
    }
}

#[test]
fn a_hole_just_off_its_plane_keeps_its_winding() {
    // Farther off than a wire may be and still have a plane of its own.
    let arches = slightly_bent_arches(4e-7);
    for sweep in [UP, -UP] {
        each_storage(2, |stored| {
            let around = Stored {
                backwards: !stored.backwards,
                ..PLAIN
            };
            let what = format!("{stored:?} in {around:?} along {sweep:?}");
            let loops = [(block(14.0, 14.0), around), (arches.clone(), stored)];
            check(&what, &Frame::flat(), &loops, sweep);
        });
    }
}

/// A crescent of two parabolic arches and a short closing line. The upper
/// arch is trimmed before its carrier leaves the plane. The deeper, lower one
/// runs almost its whole way in the first 0.19 of its parameters, up to a
/// knot of full multiplicity: four points at even parameters miss its depth
/// and wind the loop the wrong way.
fn arches_at_uneven_speed() -> Vec<Piece> {
    let (from, turn, to) = (-5.0, 4.8, 4.9);
    // `y = k (x^2 / 25 - 1)` as a cubic between two abscissas.
    let parabola = |k: f64, a: f64, b: f64| -> [P2; 4] {
        let y = |x: f64| k * (x * x / 25.0 - 1.0);
        let slope = |x: f64| 2.0 * k * x / 25.0;
        let third = (b - a) / 3.0;
        [
            [a, y(a)],
            [a + third, y(a) + slope(a) * third],
            [b - third, y(b) - slope(b) * third],
            [b, y(b)],
        ]
    };
    let lower = [parabola(4.0, from, turn), parabola(4.0, turn, to)].concat();
    let knots = [[0.0; 4], [0.19; 4], [1.0; 4]].concat();
    let lower = Piece::rational(knots, &lower, &[1.0; 8]);
    let upper = parabola(2.0, to, from);
    let poles = [&upper[..], &[[-11.0, 6.0], [8.0, 9.0], [10.0, 12.0]]].concat();
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 4.0, 4.0, 4.0, 4.0];
    let upper = Piece::rational(knots, &poles, &[1.0; 7])
        .lifted(&[0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 5.0])
        .trimmed(0.0, 1.0);
    let close = Piece::line(lower.at(1.0).0, upper.start());
    vec![lower, close, upper]
}

#[test]
fn a_full_knot_and_an_uneven_speed_keep_the_winding() {
    let arches = arches_at_uneven_speed();
    for frame in [
        Frame::flat(),
        Frame::turned(1.0, Point3::new(1e3, -2e3, 3e3)),
    ] {
        let n = frame.normal();
        for sweep in [n * 3.0, n * -3.0, n * 1.5 + frame.u - frame.v * 0.7] {
            each_storage(3, |stored| {
                let around = Stored {
                    backwards: !stored.backwards,
                    ..PLAIN
                };
                let what = format!("{stored:?} along {sweep:?}");
                check(&what, &frame, &[(arches.clone(), stored)], sweep);
                let loops = [(block(14.0, 14.0), around), (arches.clone(), stored)];
                check(&format!("hole {what}"), &frame, &loops, sweep);
            });
        }
    }
}

/// A slot between two waves of rational cubics, one a little over the other.
/// The upper one is trimmed before its carrier leaves the plane.
fn corrugated_slot(waves: usize, gap: f64) -> Vec<Piece> {
    let side = |rise: f64, count: usize| {
        let (mut poles, mut knots, mut weights) = (vec![[0.0, rise]], vec![0.0; 4], vec![1.0]);
        for i in 0..count {
            let x = i as f64;
            poles.extend([
                [x + 0.25, rise - 1.0],
                [x + 0.75, rise + 1.0],
                [x + 1.0, rise],
            ]);
            weights.extend([0.5, 0.75, 1.0]);
            knots.extend([x + 1.0; 3]);
        }
        knots.push(count as f64);
        Piece::rational(knots, &poles, &weights)
    };
    let x = waves as f64;
    let mut lift = vec![0.0; 3 * waves + 1];
    lift.extend([1.0; 3]);
    let upper = side(gap, waves + 1).lifted(&lift).trimmed(0.0, x);
    vec![
        side(0.0, waves),
        Piece::line([x, 0.0], [x, gap]),
        reversed(&upper),
        Piece::line([0.0, gap], [0.0, 0.0]),
    ]
}

/// The two sides nearly cancel, over so many spans that a proof of the
/// winding needs work in step with their number.
#[test]
fn a_thin_corrugated_slot_is_extruded() {
    let around = Stored {
        backwards: true,
        ..PLAIN
    };
    for (waves, stored, sweep) in [(512, PLAIN, UP), (64, around, -UP)] {
        let mut topo = Topology::new();
        let slot = corrugated_slot(waves, 0.01);
        let wire = add_loop(&mut topo, &Frame::flat(), &slot, stored, &mut Vec::new());
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let face = topo.add_face(Face::new(wire, vec![], plane));
        let solid = extrude(&mut topo, face, sweep, 1.0).unwrap();
        let report = validate_solid(&topo, solid).unwrap();
        assert!(report.is_valid(), "{waves} waves: {:?}", report.issues);
        // Every wall's normal leaves the slot, a tenth of its width away.
        let outline: Vec<P2> = slot
            .iter()
            .flat_map(|piece| {
                let mut cuts = piece.cuts();
                cuts.pop();
                cuts.into_iter().map(|t| piece.at(t).0)
            })
            .collect();
        let outline = [outline];
        let mut walls = 0;
        for id in solid_faces(&topo, solid).unwrap() {
            let face = topo.face(id).unwrap();
            let FaceSurface::Nurbs(surface) = face.surface() else {
                continue;
            };
            walls += 1;
            let sense = if face.is_reversed() { -1e-3 } else { 1e-3 };
            // Only the upper carrier runs on past its trim.
            let upper = surface.domain_v().1 > waves as f64;
            let (lo, hi) = slot[if upper { 2 } else { 0 }].trim;
            for i in 1..60 {
                let v = lo + (hi - lo) * f64::from(i) / 60.0;
                let (p, n) = (surface.evaluate(0.5, v), surface.normal(0.5, v).unwrap());
                let beside = |s: f64| [p.x() + n.x() * s, p.y() + n.y() * s];
                assert!(
                    !inside(&outline, beside(sense)) && inside(&outline, beside(-sense)),
                    "{waves} waves: the wall at {p:?} faces into the material"
                );
            }
        }
        assert_eq!(walls, 2);
    }
}
