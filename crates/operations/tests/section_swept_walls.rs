//! Plane sections of solids bounded by spline walls: profiles swept straight
//! along one vector, crossing each other and cut askew.
//!
//! The oracles know nothing of the kernel. Parabolic lenses have a closed
//! form, piecewise a polynomial. Any other profile is read as a dense polygon
//! of its own points, clipped where the plane leaves through an end, or for
//! two crossing prisms summed over lines clipped by both.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use std::f64::consts::{PI, TAU};

use remus_math::mat::Mat4;
use remus_math::nurbs::decompose::curve_to_bezier_segments;
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::extrude::extrude_preserving_curves;
use remus_operations::section::{solid_section_area, solid_section_curves};
use remus_topology::Topology;
use remus_topology::builder::wire_plane;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

/// A profile's plane and the way it is swept.
#[derive(Clone, Copy)]
struct Place {
    o: Point3,
    x: Vec3,
    y: Vec3,
    along: Vec3,
}

impl Place {
    fn at(&self, (a, b): (f64, f64)) -> Point3 {
        self.o + self.x * a + self.y * b
    }

    fn moved(&self, m: &Mat4) -> Self {
        let turned = |w: Vec3| m.mul_point(self.o + w) - m.mul_point(self.o);
        Self {
            o: m.mul_point(self.o),
            x: turned(self.x),
            y: turned(self.y),
            along: turned(self.along),
        }
    }

    /// A point or a direction as profile coordinates and height.
    fn read(&self, w: Vec3) -> [f64; 3] {
        let n = self.x.cross(self.y);
        let h = w.dot(n) / self.along.dot(n);
        let w = w - self.along * h;
        [w.dot(self.x), w.dot(self.y), h]
    }
}

type Flat = (f64, f64);

/// A profile's edges: each a spline in its own plane, and the parameters it
/// is used between.
type Profile = Vec<(NurbsCurve, f64, f64)>;

fn curve(degree: usize, knots: Vec<f64>, poles: &[Flat], weights: Vec<f64>) -> NurbsCurve {
    let poles = poles.iter().map(|&(a, b)| p(a, b, 0.)).collect();
    NurbsCurve::new(degree, knots, poles, weights).unwrap()
}

/// The lens between the parabolas `y = ±high (1 - (x / wide)²)`.
fn lens(wide: f64, high: f64) -> Profile {
    let side = |s: f64| {
        let knots = vec![0., 0., 0., 1., 1., 1.];
        let poles = [(-s * wide, 0.), (0., -2. * s * high), (s * wide, 0.)];
        (curve(2, knots, &poles, vec![1.; 3]), 0., 1.)
    };
    vec![side(1.), side(-1.)]
}

/// A closed cubic with these poles, its last joined to its first.
fn ring(poles: &[Flat], knots: &[f64], weight: impl Fn(usize) -> f64) -> Profile {
    let n = poles.len();
    let poles: Vec<Flat> = (0..=n).map(|i| poles[i % n]).collect();
    let (lo, hi) = (knots[0], knots[knots.len() - 1]);
    let mut all = vec![lo; 3];
    all.extend(knots);
    all.extend([hi; 3]);
    let weights = (0..=n).map(|i| weight(i % n)).collect();
    vec![(curve(3, all, &poles, weights), lo, hi)]
}

/// As `ring`, about the origin at these radii.
fn blob(radii: &[f64], knots: &[f64], weight: impl Fn(usize) -> f64) -> Profile {
    let step = TAU / radii.len() as f64;
    let poles: Vec<Flat> = radii
        .iter()
        .enumerate()
        .map(|(i, r)| (r * (step * i as f64).cos(), r * (step * i as f64).sin()))
        .collect();
    ring(&poles, knots, weight)
}

/// The profile with every edge cut in two, its curves kept whole.
fn halved(profile: &Profile) -> Profile {
    profile
        .iter()
        .flat_map(|(c, lo, hi)| {
            let mid = lo + 0.43 * (hi - lo);
            [(c.clone(), *lo, mid), (c.clone(), mid, *hi)]
        })
        .collect()
}

/// The profile with an edge, on a curve of its own, for every knot span.
fn spans(profile: &Profile) -> Profile {
    profile
        .iter()
        .flat_map(|(c, ..)| curve_to_bezier_segments(c).unwrap())
        .map(|c| {
            let (lo, hi) = c.domain();
            (c, lo, hi)
        })
        .collect()
}

fn prism(topo: &mut Topology, profile: &Profile, place: Place, height: f64) -> SolidId {
    let edges: Profile = profile
        .iter()
        .map(|(c, lo, hi)| {
            let poles = c.control_points();
            let poles = poles.iter().map(|q| place.at((q.x(), q.y()))).collect();
            let c = NurbsCurve::new(c.degree(), c.knots().to_vec(), poles, c.weights().to_vec());
            (c.unwrap(), *lo, *hi)
        })
        .collect();
    let corners: Vec<_> = edges
        .iter()
        .map(|(c, lo, _)| topo.add_vertex(Vertex::new(c.evaluate(*lo), 1e-7)))
        .collect();
    let uses = edges
        .into_iter()
        .enumerate()
        .map(|(i, (c, lo, hi))| {
            let mut edge = Edge::new(
                corners[i],
                corners[(i + 1) % corners.len()],
                EdgeCurve::NurbsCurve(c),
            );
            edge.set_trim(Some((lo, hi)));
            OrientedEdge::new(topo.add_edge(edge), true)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let (normal, d) = wire_plane(topo, wire).unwrap();
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));
    extrude_preserving_curves(topo, face, place.along, height).unwrap()
}

/// A plane over the profile's: its height at the origin, and its slopes.
type Slope = [f64; 3];

fn over(slope: Slope, (x, y): Flat) -> f64 {
    slope[0] + slope[1] * x + slope[2] * y
}

/// A prism as the oracle knows it: its profile's points, and its two ends.
struct Known {
    profile: Profile,
    outline: Vec<Flat>,
    place: Place,
    ends: [Slope; 2],
}

/// Level ends, from nothing up to a height.
fn level(height: f64) -> [Slope; 2] {
    [[0.; 3], [height, 0., 0.]]
}

type Spans = Vec<(f64, f64)>;

impl Known {
    fn new(profile: &Profile, place: Place, ends: [Slope; 2]) -> Self {
        let mut known = Self {
            profile: profile.clone(),
            outline: Vec::new(),
            place,
            ends,
        };
        known.outline = known.finer(|_, _| false);
        known
    }

    /// The profile's points, 64 times as many between two that `near` picks.
    /// Between each two is one a third farther out than the curve there, so
    /// that the polygon holds what a parabola over the chord does.
    fn finer(&self, near: impl Fn(Flat, Flat) -> bool) -> Vec<Flat> {
        let count = 6_000 / u32::try_from(self.profile.len()).unwrap();
        let mut points = Vec::new();
        for (c, lo, hi) in &self.profile {
            let at = |i: f64| {
                let q = c.evaluate(lo + (hi - lo) * i / f64::from(count));
                (q.x(), q.y())
            };
            let out = |chord: f64, curve: f64| chord + (curve - chord) * 4. / 3.;
            for i in 0..count {
                let i = f64::from(i);
                let mut a = at(i);
                let parts = if near(a, at(i + 1.)) { 64 } else { 1 };
                for k in 0..parts {
                    let middle = at(i + (f64::from(k) + 0.5) / f64::from(parts));
                    let b = at(i + f64::from(k + 1) / f64::from(parts));
                    points.push(a);
                    points.push((
                        out(0.5 * (a.0 + b.0), middle.0),
                        out(0.5 * (a.1 + b.1), middle.1),
                    ));
                    a = b;
                }
            }
        }
        points
    }

    /// Where the line `q + t d` is inside.
    fn spans(&self, q: Point3, d: Vec3) -> Spans {
        let [a, b, h] = self.place.read(q - self.place.o);
        let [da, db, dh] = self.place.read(d);
        let side = |(x, y): Flat| (x - a) * db - (y - b) * da;
        let mut hits = Vec::new();
        for (i, &one) in self.outline.iter().enumerate() {
            let two = self.outline[(i + 1) % self.outline.len()];
            let (s, e) = (side(one), side(two));
            if (s > 0.) != (e > 0.) {
                let share = s / (s - e);
                let (x, y) = (
                    one.0 + share * (two.0 - one.0),
                    one.1 + share * (two.1 - one.1),
                );
                hits.push(((x - a) * da + (y - b) * db) / (da * da + db * db));
            }
        }
        hits.sort_by(f64::total_cmp);
        let (mut low, mut high) = (f64::NEG_INFINITY, f64::INFINITY);
        for (end, up) in self.ends.into_iter().zip([1., -1.]) {
            // Inside where this grows from zero.
            let at = up * (h - over(end, (a, b)));
            let rate = up * (dh - end[1] * da - end[2] * db);
            if rate > 0. {
                low = low.max(-at / rate);
            } else if rate < 0. {
                high = high.min(-at / rate);
            } else if at < 0. {
                return Vec::new();
            }
        }
        hits.chunks_exact(2)
            .map(|pair| (pair[0].max(low), pair[1].min(high)))
            .filter(|(s, e)| s < e)
            .collect()
    }
}

/// The section of the bodies' common part by the plane through `at` square to
/// `n`, over lines whose spacing narrows towards the ends of the section.
fn sliced(bodies: &[Known], at: Point3, n: Vec3, reach: f64) -> f64 {
    let e = n.cross(v(0.31, -0.52, 0.79)).normalize().unwrap();
    let f = n.cross(e).normalize().unwrap();
    let length = |s: f64| -> f64 {
        let q = at + e * s;
        let mut spans: Spans = vec![(-reach, reach)];
        for body in bodies {
            let other = body.spans(q, f);
            spans = spans
                .iter()
                .flat_map(|a| other.iter().map(|b| (a.0.max(b.0), a.1.min(b.1))))
                .filter(|(a, b)| a < b)
                .collect();
        }
        spans.iter().map(|(a, b)| b - a).sum()
    };
    let rough: Vec<f64> = (0..=600)
        .map(|i| reach * (f64::from(i) / 300. - 1.))
        .filter(|s| length(*s) > 0.)
        .collect();
    let (Some(first), Some(last)) = (rough.first(), rough.last()) else {
        return 0.;
    };
    let edge = |mut inside: f64, mut outside: f64| {
        for _ in 0..40 {
            let mid = 0.5 * (inside + outside);
            if length(mid) > 0. {
                inside = mid;
            } else {
                outside = mid;
            }
        }
        inside
    };
    let step = reach / 300.;
    let (lo, hi) = (edge(*first, first - step), edge(*last, last + step));
    let count = 1500;
    (0..count)
        .map(|i| {
            let angle = PI * (f64::from(i) + 0.5) / f64::from(count);
            let s = 0.5 * (lo + hi) - 0.5 * (hi - lo) * angle.cos();
            length(s) * 0.5 * (hi - lo) * angle.sin() * PI / f64::from(count)
        })
        .sum()
}

/// The common part of two lens prisms, `|y| <= 1 - x²` along z and
/// `|z| <= 1.5 (1 - (x / 1.2)²)` along y, cut by `z = k y + c`.
fn crossed_lenses(k: f64, c: f64) -> f64 {
    let f = |x: f64| 1. - x * x;
    let g = |x: f64| 1.5 * (1. - x * x / 1.44);
    // The integrand turns only where two of its bounds meet. Both are linear
    // in x², so each meeting is one division.
    let mut stops = vec![0., 1.];
    for (s, c) in [(1., c), (1., -c), (-1., c), (-1., -c)] {
        let gap = |x: f64| k * f(x) - s * (g(x) - c);
        let square = gap(0.) / (gap(0.) - gap(1.));
        if square > 0. && square < 1. {
            stops.push(square.sqrt());
        }
    }
    stops.sort_by(f64::total_cmp);
    let width = |x: f64| {
        let ends = [(-g(x) - c) / k, (g(x) - c) / k];
        (f(x).min(ends[0].max(ends[1])) - (-f(x)).max(ends[0].min(ends[1]))).max(0.)
    };
    let gauss = [
        (-0.6_f64.sqrt(), 5. / 9.),
        (0., 8. / 9.),
        (0.6_f64.sqrt(), 5. / 9.),
    ];
    let half: f64 = stops
        .windows(2)
        .flat_map(|w| {
            gauss.map(|(x, g)| {
                let (mid, half) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
                g * half * width(mid + half * x)
            })
        })
        .sum();
    2. * half * (1. + k * k).sqrt()
}

const UP: Place = Place {
    o: Point3::new(0., 0., -2.),
    x: Vec3::new(1., 0., 0.),
    y: Vec3::new(0., 1., 0.),
    along: Vec3::new(0., 0., 1.),
};

fn moves() -> [Mat4; 4] {
    let turn = Mat4::rotation_z(0.6) * Mat4::rotation_x(1.1) * Mat4::rotation_y(-0.4);
    [
        Mat4::identity(),
        turn,
        Mat4::translation(300., -200., 450.) * turn,
        Mat4::translation(-2e4, 1e4, 3e4) * turn,
    ]
}

fn turned(m: &Mat4, w: Vec3) -> Vec3 {
    m.mul_point(p(0., 0., 0.) + w) - m.mul_point(p(0., 0., 0.))
}

/// How a hand-built body stores what it is made of.
#[derive(Clone, Copy, Debug, Default)]
struct Stored {
    /// Carriers with their normals into the material.
    inward: bool,
    /// Edges along lines and curves from their far ends.
    backwards: bool,
}

/// Collects the faces of a body, each from a loop that runs counterclockwise
/// seen from outside.
struct Maker<'a> {
    topo: &'a mut Topology,
    stored: Stored,
    faces: Vec<FaceId>,
}

impl Maker<'_> {
    fn vertex(&mut self, p: Point3) -> VertexId {
        self.topo.add_vertex(Vertex::new(p, 1e-7))
    }

    /// An edge that is used from `a` to `b`, and how that use is written.
    fn edge(
        &mut self,
        a: VertexId,
        b: VertexId,
        on: Option<(NurbsCurve, f64, f64)>,
    ) -> OrientedEdge {
        let forward = !self.stored.backwards;
        let Some((c, lo, hi)) = on else {
            let (a, b) = if forward { (a, b) } else { (b, a) };
            let edge = Edge::new(a, b, EdgeCurve::Line);
            return OrientedEdge::new(self.topo.add_edge(edge), forward);
        };
        let edge = if forward {
            let mut edge = Edge::new(a, b, EdgeCurve::NurbsCurve(c));
            edge.set_trim(Some((lo, hi)));
            edge
        } else {
            let (from, to) = c.domain();
            let turned = |t: f64| from + to - t;
            let back = |v: &[f64]| -> Vec<f64> { v.iter().rev().copied().collect() };
            let c = NurbsCurve::new(
                c.degree(),
                back(c.knots()).into_iter().map(turned).collect(),
                c.control_points().iter().rev().copied().collect(),
                back(c.weights()),
            );
            let mut edge = Edge::new(b, a, EdgeCurve::NurbsCurve(c.unwrap()));
            edge.set_trim(Some((turned(hi), turned(lo))));
            edge
        };
        OrientedEdge::new(self.topo.add_edge(edge), forward)
    }

    fn face(&mut self, outside: Vec<OrientedEdge>, surface: FaceSurface, reversed: bool) {
        let uses = if reversed {
            turned_round(&outside)
        } else {
            outside
        };
        let wire = self.topo.add_wire(Wire::new(uses, true).unwrap());
        let face = if reversed {
            Face::new_reversed(wire, vec![], surface)
        } else {
            Face::new(wire, vec![], surface)
        };
        self.faces.push(self.topo.add_face(face));
    }

    /// A face on the carrier that sweeps `profile` from `low` to `high`, the
    /// outside to the right of the profile seen against the sweep.
    fn wall(&mut self, outside: Vec<OrientedEdge>, c: &NurbsCurve, [low, high]: [Vec3; 2]) {
        let row = |by: Vec3| {
            c.control_points()
                .iter()
                .map(|p| *p + by)
                .collect::<Vec<_>>()
        };
        let rows = if self.stored.inward {
            vec![row(low), row(high)]
        } else {
            vec![row(high), row(low)]
        };
        let surface = NurbsSurface::new(
            1,
            c.degree(),
            vec![0., 0., 1., 1.],
            c.knots().to_vec(),
            rows,
            vec![c.weights().to_vec(); 2],
        );
        let reversed = self.stored.inward;
        self.face(outside, FaceSurface::Nurbs(surface.unwrap()), reversed);
    }

    fn cap(&mut self, outside: Vec<OrientedEdge>, normal: Vec3, on: Point3) {
        let normal = normal.normalize().unwrap() * if self.stored.inward { -1. } else { 1. };
        let d = normal.dot(on - p(0., 0., 0.));
        self.face(
            outside,
            FaceSurface::Plane { normal, d },
            self.stored.inward,
        );
    }

    fn solid(self) -> SolidId {
        let shell = self.topo.add_shell(Shell::new(self.faces).unwrap());
        self.topo.add_solid(Solid::new(shell, vec![]))
    }
}

/// The same loop the other way round.
fn turned_round(uses: &[OrientedEdge]) -> Vec<OrientedEdge> {
    let uses = uses.iter().rev();
    uses.map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
        .collect()
}

fn styles() -> [Stored; 4] {
    [(false, false), (true, false), (false, true), (true, true)]
        .map(|(inward, backwards)| Stored { inward, backwards })
}

/// The common part of the two lens prisms of `crossed_lenses`, its edges the
/// parabolas `(x, ±(1 - x²), ±1.5 (1 - (x / 1.2)²))` themselves and its walls
/// parts of wider ones.
fn crossed(topo: &mut Topology, m: &Mat4, stored: Stored) -> SolidId {
    let mut make = Maker {
        topo,
        stored,
        faces: Vec::new(),
    };
    let tip = 1.5 * (1. - 1. / 1.44);
    // Vertices by the signs of x and z.
    let corner = [-1., 1.].map(|x| [-1., 1.].map(|z| make.vertex(m.mul_point(p(x, 0., z * tip)))));
    let knots = vec![0., 0., 0., 1., 1., 1.];
    // From x = -1 to 1, by the signs of y and z.
    let rims = [-1., 1.].map(|y| {
        [0, 1].map(|k| {
            let z = [-1., 1.][k];
            let poles = [(-1., 0., tip), (0., 2., 3. - tip), (1., 0., tip)];
            let poles = poles.map(|(a, b, c)| m.mul_point(p(a, y * b, z * c)));
            let c = NurbsCurve::new(2, knots.clone(), poles.to_vec(), vec![1.; 3]).unwrap();
            make.edge(corner[0][k], corner[1][k], Some((c, 0., 1.)))
        })
    });
    let rise = [0, 1].map(|i| make.edge(corner[i][0], corner[i][1], None));
    let back = |oe: OrientedEdge| OrientedEdge::new(oe.edge(), !oe.is_forward());
    // The profile over |x| <= 1.3, or past the wider lens's own tips.
    let wide = |high: f64, wide: f64, y: Vec3, s: f64| {
        let e = 1.3;
        let (end, middle) = (
            high * (1. - e * e / (wide * wide)),
            high * (1. + e * e / (wide * wide)),
        );
        let at = |x: f64, h: f64| m.mul_point(p(x, 0., 0.) + y * (s * h));
        let run = -s;
        let poles = vec![at(-run * e, end), at(0., middle), at(run * e, end)];
        NurbsCurve::new(2, knots.clone(), poles, vec![1.; 3]).unwrap()
    };
    for (i, s) in [-1., 1.].into_iter().enumerate() {
        // The wall y = s (1 - x²), outside towards s y; swept along z.
        let [low, high] = rims[i];
        let outside = vec![low, rise[1], back(high), back(rise[0])];
        let outside = if s < 0. {
            outside
        } else {
            turned_round(&outside)
        };
        let sweep = [-2.5, 2.5].map(|z| turned(m, v(0., 0., z)));
        make.wall(outside, &wide(1., 1., v(0., 1., 0.), s), sweep);
        // The wall z = s g(x), swept along -y.
        let (near, far) = (rims[0][i], rims[1][i]);
        let outside = vec![near, back(far)];
        let outside = if s > 0. {
            outside
        } else {
            turned_round(&outside)
        };
        let sweep = [2.2, -1.9].map(|y| turned(m, v(0., y, 0.)));
        make.wall(outside, &wide(1.5, 1.2, v(0., 0., 1.), s), sweep);
    }
    make.solid()
}

#[test]
fn crossed_lens_prisms_match_their_closed_form() {
    for (i, m) in moves().iter().enumerate() {
        for stored in styles() {
            let mut topo = Topology::new();
            let both = crossed(&mut topo, m, stored);
            for (k, c) in [
                (0.4, 0.1),
                (0.4, 0.37),
                (2.5, 0.2),
                (-1.3, 0.05),
                (0.02, 0.6),
                (30., -0.4),
                (0.9, 0.),
            ] {
                let want = crossed_lenses(k, c);
                let at = m.mul_point(p(0., 0., c));
                for sign in [1., -1.] {
                    let n = turned(m, v(0., -k, 1.)) * sign;
                    let got = solid_section_area(&topo, both, at, n)
                        .unwrap_or_else(|e| panic!("move {i}, {stored:?}, z = {k} y + {c}: {e}"));
                    assert!(
                        (got - want).abs() <= 1e-9 * want + 1e-10,
                        "move {i}, {stored:?}, z = {k} y + {c}: {got} for {want}"
                    );
                }
            }
        }
    }
}

/// A plane along a wall it meets has no crossing with the profile to move.
#[test]
fn a_plane_along_a_wall_is_refused() {
    let mut topo = Topology::new();
    let both = crossed(&mut topo, &Mat4::identity(), Stored::default());
    for n in [v(0., 0., 1.), v(0., 1., 0.), v(0.2, 0., 1.)] {
        let got = solid_section_area(&topo, both, p(0., 0.1, 0.2), n);
        assert!(
            matches!(got, Err(OperationsError::Unsupported { .. })),
            "{got:?}"
        );
    }
}

/// Every point of the outline is on the plane and on the bodies' boundary.
fn outlined(topo: &Topology, id: SolidId, known: &[Known], at: Point3, n: Vec3) {
    let curves = solid_section_curves(topo, id, at, n, 1e-3).unwrap();
    assert!(!curves.is_empty());
    let n = n.normalize().unwrap();
    for q in curves.iter().flatten().step_by(11) {
        assert!((*q - at).dot(n).abs() <= 1e-8, "{q:?} off the plane");
        let clear = known.iter().map(|body| {
            let [a, b, h] = body.place.read(*q - body.place.o);
            let o = &body.outline;
            let near = (0..o.len()).map(|i| {
                let (p, q) = (o[i], o[(i + 1) % o.len()]);
                let (dx, dy) = (q.0 - p.0, q.1 - p.1);
                let share = ((a - p.0) * dx + (b - p.1) * dy) / (dx * dx + dy * dy).max(1e-300);
                let share = share.clamp(0., 1.);
                (p.0 + share * dx - a).hypot(p.1 + share * dy - b)
            });
            let near = near.fold(f64::INFINITY, f64::min);
            let ends = body.ends.map(|end| (h - over(end, (a, b))).abs());
            near.min(ends[0]).min(ends[1])
        });
        let clear = clear.fold(f64::INFINITY, f64::min);
        assert!(clear <= 1e-5, "{q:?} is {clear} off every wall");
    }
}

#[test]
fn uneven_profiles_match_a_sliced_oracle() {
    let one = blob(
        &[1.0, 1.5, 0.8, 1.4, 1.1, 1.6, 0.9],
        &[0., 0.2, 1.7, 1.8, 4., 6.],
        |_| 1.,
    );
    let two = blob(&[1.2, 0.9, 1.3, 1.0, 1.5], &[0., 1., 1.05, 2.], |i| {
        [1., 0.4, 2.5, 0.8, 1.6][i]
    });
    let skew = Place {
        o: p(0.2, 2.1, -0.1),
        x: v(0.96, 0.28, 0.),
        y: v(0., 0., 1.),
        along: v(0.28, -0.96, 0.),
    };
    let mut answered = 0;
    for m in &moves()[..3] {
        let mut topo = Topology::new();
        let (up, skew) = (UP.moved(m), skew.moved(m));
        let a = prism(&mut topo, &spans(&one), up, 4.);
        let b = prism(&mut topo, &spans(&two), skew, 4.4);
        let both = boolean(&mut topo, BooleanOp::Intersect, a, b).unwrap();
        let known = [
            Known::new(&one, up, level(4.)),
            Known::new(&two, skew, level(4.4)),
        ];
        for (at, n) in [
            (p(0.1, 0., 0.2), v(0.3, 0.5, 1.)),
            (p(0., 0.1, -0.3), v(-0.6, 1., 0.4)),
            (p(0.2, -0.2, 0.), v(0.1, 0.2, -1.)),
            (p(0., 0., 0.5), v(1., 0.7, 0.9)),
        ] {
            let (at, n) = (m.mul_point(at), turned(m, n));
            let got = match solid_section_area(&topo, both, at, n) {
                Ok(area) => area,
                Err(OperationsError::Unsupported { .. }) => continue,
                Err(e) => panic!("{e}"),
            };
            let want = sliced(&known, at, n, 4.);
            assert!((got - want).abs() <= 2e-5 * want, "{got} for {want}");
            outlined(&topo, both, &known, at, n);
            answered += 1;
        }
    }
    assert_eq!(answered, 12);
}

/// A prism between two planes at a slope to each other, so that no single
/// recogniser reads it. Its rims are the profile's own curves raised onto the
/// planes, its walls parts of longer ones. A closed edge leaves a seam.
fn wedge(
    topo: &mut Topology,
    profile: &Profile,
    place: Place,
    ends: [Slope; 2],
    stored: Stored,
) -> SolidId {
    let mut make = Maker {
        topo,
        stored,
        faces: Vec::new(),
    };
    let raised = |c: &NurbsCurve, end: Slope| {
        let poles = c.control_points().iter().map(|q| {
            let flat = (q.x(), q.y());
            place.at(flat) + place.along * over(end, flat)
        });
        NurbsCurve::new(
            c.degree(),
            c.knots().to_vec(),
            poles.collect(),
            c.weights().to_vec(),
        )
        .unwrap()
    };
    let n = profile.len();
    let corners = ends.map(|end| {
        let at = |(c, lo, _): &(NurbsCurve, f64, f64)| raised(c, end).evaluate(*lo);
        let points: Vec<Point3> = profile.iter().map(at).collect();
        points
            .into_iter()
            .map(|p| make.vertex(p))
            .collect::<Vec<_>>()
    });
    let rims = [0, 1].map(|k| {
        let rim = |(i, (c, lo, hi)): (usize, &(NurbsCurve, f64, f64))| {
            let (a, b) = (corners[k][i], corners[k][(i + 1) % n]);
            make.edge(a, b, Some((raised(c, ends[k]), *lo, *hi)))
        };
        profile.iter().enumerate().map(rim).collect::<Vec<_>>()
    });
    let rise: Vec<OrientedEdge> = (0..n)
        .map(|i| make.edge(corners[0][i], corners[1][i], None))
        .collect();
    let back = |oe: OrientedEdge| OrientedEdge::new(oe.edge(), !oe.is_forward());
    for (i, (c, ..)) in profile.iter().enumerate() {
        let outside = vec![
            rims[0][i],
            rise[(i + 1) % n],
            back(rims[1][i]),
            back(rise[i]),
        ];
        let sweep = [-5., 6.].map(|h| place.along * h);
        make.wall(outside, &raised(c, [0.; 3]), sweep);
    }
    for (k, end) in ends.into_iter().enumerate() {
        let up = place.along - place.x * end[1] - place.y * end[2];
        let on = place.o + place.along * end[0];
        if k == 1 {
            make.cap(rims[1].clone(), up, on);
        } else {
            make.cap(turned_round(&rims[0]), -up, on);
        }
    }
    make.solid()
}

/// The area inside a polygon.
fn polygon_area(o: &[Flat]) -> f64 {
    let Some(&first) = o.first() else {
        return 0.;
    };
    let from = |q: Flat| (q.0 - first.0, q.1 - first.1);
    let twice: f64 = (0..o.len())
        .map(|i| {
            let (a, b) = (from(o[i]), from(o[(i + 1) % o.len()]));
            a.0 * b.1 - a.1 * b.0
        })
        .sum();
    0.5 * twice.abs()
}

/// The part of a polygon where a height over its plane is not negative. Where
/// it falls apart, the pieces stay joined by runs there and back along the cut.
fn kept(outline: &[Flat], height: impl Fn(Flat) -> f64) -> Vec<Flat> {
    let mut out = Vec::new();
    for (i, &a) in outline.iter().enumerate() {
        let b = outline[(i + 1) % outline.len()];
        let (s, e) = (height(a), height(b));
        if s >= 0. {
            out.push(a);
        }
        if (s >= 0.) != (e >= 0.) {
            let share = s / (s - e);
            out.push((a.0 + share * (b.0 - a.0), a.1 + share * (b.1 - a.1)));
        }
    }
    out
}

/// The section of one prism, from its profile's own points: seen along the
/// sweep it is the part of the profile where the plane is between both ends.
fn clipped(body: &Known, at: Point3, n: Vec3) -> f64 {
    let place = &body.place;
    let lean = n.dot(place.along);
    // The plane's height, times `lean` so that nothing is divided by it.
    let from = n.dot(at - place.o);
    let plane = |q: Flat| from - q.0 * n.dot(place.x) - q.1 * n.dot(place.y);
    let side = lean.signum();
    let above = |q: Flat| side * (plane(q) - lean * over(body.ends[0], q));
    let below = |q: Flat| side * (lean * over(body.ends[1], q) - plane(q));
    // Chords cut a sliver short where the plane only just meets the wall.
    let outline = body.finer(|a, b| {
        let square = (a.0 - b.0).powi(2) + (a.1 - b.1).powi(2);
        [above(a) - above(b), below(a) - below(b)]
            .into_iter()
            .zip([above(a), below(a)])
            .any(|(step, height)| height.abs() <= 10. * step.abs() + 40. * square * n.length())
    });
    let both = kept(&kept(&outline, above), below);
    polygon_area(&both) * n.length() / lean.abs()
}

/// A horseshoe: out along a wide arc, back along a narrower one.
fn shoe() -> Profile {
    let arc = |r: f64, i: i32| {
        let angle = 0.35 + (TAU - 0.7) * f64::from(i) / 8.;
        (r * angle.cos(), r * angle.sin())
    };
    let poles: Vec<Flat> = (0..=8)
        .map(|i| arc(1.5, i))
        .chain((0..=8).rev().map(|i| arc(1.25, i)))
        .collect();
    let knots: Vec<f64> = (0..=16).map(f64::from).collect();
    ring(&poles, &knots, |_| 1.)
}

/// The loop a cubic makes where it crosses itself, and no more of it.
fn drop() -> Profile {
    let knots = vec![0., 0., 0., 0., 1., 1., 1., 1.];
    let poles = [(-1., 0.), (3., 3.), (-3., 3.), (1., 0.)];
    let half = 0.15_f64.sqrt();
    let c = curve(3, knots, &poles, vec![1.; 4]);
    vec![(c, 0.5 - half, 0.5 + half)]
}

fn round() -> Profile {
    blob(&[1.0, 1.5, 0.8, 1.4, 1.1], &[0., 1., 1.1, 2.], |i| {
        [1., 0.4, 2.5, 0.8, 1.6][i]
    })
}

const ENDS: [Slope; 2] = [[0.5, 0.3, -0.2], [3.4, -0.4, 0.15]];

/// Profiles of one closed edge, of several, and of parts of one curve; one
/// folds back beside itself.
#[test]
fn whole_profiles_keep_their_area() {
    for (name, profile) in [
        ("lens", lens(1., 1.)),
        ("round", round()),
        ("round in two", halved(&round())),
        ("round in spans", spans(&round())),
        ("shoe", shoe()),
        ("shoe in two", halved(&shoe())),
        ("shoe in spans", spans(&shoe())),
    ] {
        for (i, m) in moves().iter().enumerate() {
            let place = UP.moved(m);
            let known = Known::new(&profile, place, ENDS);
            for (style, stored) in styles().into_iter().enumerate() {
                let mut topo = Topology::new();
                let body = wedge(&mut topo, &profile, place, ENDS, stored);
                for tip in [v(0., 0., 1.), v(0.2, -0.3, 1.), v(0.1, 0.2, -1.3)] {
                    let at = m.mul_point(p(0., 0., -0.1));
                    let got = solid_section_area(&topo, body, at, turned(m, tip))
                        .unwrap_or_else(|e| panic!("{name}, move {i}, {stored:?}: {e}"));
                    let want = polygon_area(&known.outline) * tip.length() / tip.z().abs();
                    assert!(
                        (got - want).abs() <= 1e-8 * want,
                        "{name}, move {i}, {stored:?}: {got} for {want}"
                    );
                    if style == i && tip.z() < 0. {
                        let known = std::slice::from_ref(&known);
                        outlined(&topo, body, known, at, turned(m, tip));
                    }
                }
            }
        }
    }
}

/// Planes that leave through an end of the prism.
#[test]
fn profiles_cut_by_an_end_keep_what_is_between_both() {
    for (name, profile) in [
        ("lens", lens(1., 1.)),
        ("round", round()),
        ("round in two", halved(&round())),
        ("round in spans", spans(&round())),
        ("shoe", shoe()),
        ("shoe in spans", spans(&shoe())),
    ] {
        for m in &moves()[..3] {
            let mut topo = Topology::new();
            let place = UP.moved(m);
            let body = wedge(&mut topo, &profile, place, ENDS, Stored::default());
            let known = [Known::new(&profile, place, ENDS)];
            for (at, n) in [
                (p(0.1, 0.2, 1.4), v(0.3, 0.1, 1.)),
                (p(0., -0.1, 1.3), v(-0.8, 0.5, 0.6)),
                (p(0.2, 0.1, -1.4), v(1., 0.4, 0.7)),
                (p(0., 0., 0.), v(3., 1., 0.4)),
            ] {
                let (at, n) = (m.mul_point(at), turned(m, n));
                let got = solid_section_area(&topo, body, at, n)
                    .unwrap_or_else(|e| panic!("{name}: {e}"));
                let want = clipped(&known[0], at, n);
                assert!(
                    (got - want).abs() <= 1e-8 * want,
                    "{name}: {got} for {want}"
                );
                outlined(&topo, body, &known, at, n);
            }
        }
    }
}

/// A profile that stops where its curve crosses itself: both ends of its edge
/// are at one point of the wall, and nothing may be read from the wrong one.
#[test]
fn a_curve_crossing_itself_is_right_or_refused() {
    for profile in [drop(), halved(&drop())] {
        for m in moves() {
            let place = UP.moved(&m);
            let known = [Known::new(&profile, place, ENDS)];
            for stored in styles() {
                let mut topo = Topology::new();
                let body = wedge(&mut topo, &profile, place, ENDS, stored);
                for (at, n) in [
                    (p(0., 0., -0.1), v(0.2, -0.3, 1.)),
                    (p(0.1, 0.2, 1.4), v(0.3, 0.1, 1.)),
                    (p(0., 0.9, 0.), v(3., 1., 0.4)),
                ] {
                    let (at, n) = (m.mul_point(at), turned(&m, n));
                    match solid_section_area(&topo, body, at, n) {
                        Ok(got) => {
                            let want = clipped(&known[0], at, n);
                            assert!((got - want).abs() <= 1e-8 * want, "{got} for {want}");
                        }
                        Err(e) => assert!(matches!(e, OperationsError::Unsupported { .. }), "{e}"),
                    }
                }
            }
        }
    }
}

/// Cuts on and up to 1e-3 off a cap, a corner of a wall, a wall itself, and
/// the direction of the sweep: the whole section or a refusal, never a
/// section short of a loop.
#[test]
fn close_cuts_are_right_or_refused() {
    let mut tally = std::collections::BTreeMap::new();
    for (name, profile) in [
        ("lens", lens(1., 1.)),
        ("round in two", halved(&round())),
        ("shoe in spans", spans(&shoe())),
    ] {
        for m in &moves()[..3] {
            let place = UP.moved(m);
            let known = Known::new(&profile, place, ENDS);
            let mut topo = Topology::new();
            let body = wedge(&mut topo, &profile, place, ENDS, Stored::default());
            let (c, lo, _) = &profile[0];
            let corner = c.evaluate(*lo);
            let corner = (corner.x(), corner.y());
            let mut cut = |kind: &'static str, at: Point3, n: Vec3| {
                let want = clipped(&known, at, n);
                let entry: &mut [u32; 2] = tally.entry(kind).or_default();
                match solid_section_area(&topo, body, at, n) {
                    Ok(got) => {
                        entry[0] += 1;
                        assert!(
                            (got - want).abs() <= 1e-8 * want + 1e-12,
                            "{kind}, {name}: {got} for {want}"
                        );
                    }
                    Err(e) => {
                        entry[1] += 1;
                        assert!(matches!(e, OperationsError::Unsupported { .. }), "{e}");
                    }
                }
            };
            for d in [1e-3, 1e-4, 1e-5, 1e-6, 0.] {
                for d in [d, -d] {
                    for end in ENDS {
                        let up = place.along - place.x * end[1] - place.y * end[2];
                        cut("cap", place.o + place.along * (end[0] + d), up);
                        let on = place.at(corner) + place.along * (over(end, corner) + d);
                        cut("corner", on, up + place.x * 0.3 - place.y * 0.2);
                        cut("nearly the cap", on, up + place.x * 1e-3);
                    }
                    for turn in [0.3_f64, 1.9, 4.4] {
                        let out = (turn.cos(), turn.sin());
                        let reach = |q: &Flat| q.0 * out.0 + q.1 * out.1;
                        let far = known.outline.iter().copied();
                        let far = far.max_by(|a, b| reach(a).total_cmp(&reach(b))).unwrap();
                        let n = place.x * out.0 + place.y * out.1;
                        let middle = place.along * 2.;
                        cut(
                            "nearly along",
                            place.at((0.1, 0.05)) + middle,
                            n + place.along * d,
                        );
                        for lean in [1e-3, 0.4] {
                            let at = place.at(far) + middle + n * d;
                            cut("off a wall", at, n + place.along * lean);
                            let at = place.at(corner) + middle + n * d;
                            cut("off a wall's edge", at, n + place.along * lean);
                        }
                    }
                }
            }
        }
    }
    // Most are answered, whichever way they are close.
    assert!(tally.values().all(|[right, not]| right > not), "{tally:?}");
}
