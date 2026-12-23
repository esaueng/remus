//! Plane sections of solids the single recognisers never read: mixed
//! quadrics, fitted trims, whole and capped tori. Every area is compared with
//! an independent slice integral, or a closed form, of the solid's implicit
//! description, and every outline is checked against that description.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::f64::consts::{PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::section::{solid_section_area, solid_section_curves};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}
fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

/// The implicit solid: signed distances up to a factor, and the exact
/// intervals a line spends inside.
#[derive(Clone)]
enum Shape {
    Box(Point3, Point3),
    /// Axis point, unit axis, radius, and the stations of both caps.
    Cylinder(Point3, Vec3, f64, f64, f64),
    /// About z: the radius grows by `slope` per unit from `apex`, between two
    /// stations on one side of it.
    Cone {
        apex: f64,
        slope: f64,
        low: f64,
        high: f64,
    },
    Ball(Point3, f64),
    /// About z at a height: major and minor radius. Lines must be square to z.
    Torus(f64, f64, f64),
    /// The side of a plane its normal points away from.
    Half(Point3, Vec3),
    Fuse(Box<Self>, Box<Self>),
    Cut(Box<Self>, Box<Self>),
    Common(Box<Self>, Box<Self>),
}

type Spans = Vec<(f64, f64)>;

fn complement(a: &[(f64, f64)]) -> Spans {
    let mut out = Vec::new();
    let mut from = f64::NEG_INFINITY;
    for &(lo, hi) in a {
        if lo > from {
            out.push((from, lo));
        }
        from = hi;
    }
    if from < f64::INFINITY {
        out.push((from, f64::INFINITY));
    }
    out
}

fn common(a: &[(f64, f64)], b: &[(f64, f64)]) -> Spans {
    let mut out: Spans = a
        .iter()
        .flat_map(|x| b.iter().map(move |y| (x.0.max(y.0), x.1.min(y.1))))
        .filter(|s| s.0 < s.1)
        .collect();
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

/// Where `a t² + 2 b t + c <= 0`.
fn below(a: f64, b: f64, c: f64) -> Spans {
    let all = vec![(f64::NEG_INFINITY, f64::INFINITY)];
    if a.abs() < 1e-14 {
        if b.abs() < 1e-14 {
            return if c <= 0. { all } else { vec![] };
        }
        let t = -c / (2. * b);
        return if b > 0. {
            vec![(f64::NEG_INFINITY, t)]
        } else {
            vec![(t, f64::INFINITY)]
        };
    }
    let d = b * b - a * c;
    if d <= 0. {
        return if a > 0. { vec![] } else { all };
    }
    let q = -(b + d.sqrt().copysign(b));
    let (s, t) = (q / a, c / q);
    let inner = (s.min(t), s.max(t));
    if a > 0. {
        vec![inner]
    } else {
        complement(&[inner])
    }
}

impl Shape {
    fn fuse(self, b: Self) -> Self {
        Self::Fuse(Box::new(self), Box::new(b))
    }
    fn cut(self, b: Self) -> Self {
        Self::Cut(Box::new(self), Box::new(b))
    }
    fn common(self, b: Self) -> Self {
        Self::Common(Box::new(self), Box::new(b))
    }

    fn spans(&self, o: Point3, d: Vec3) -> Spans {
        let slab = |n: Vec3, at: Point3, lo: f64, hi: f64| {
            let (h, s) = ((o - at).dot(n), d.dot(n));
            common(&below(0., s * 0.5, h - hi), &below(0., -s * 0.5, lo - h))
        };
        match self {
            Self::Box(a, b) => {
                let axes = [v(1., 0., 0.), v(0., 1., 0.), v(0., 0., 1.)];
                axes.iter()
                    .zip((*b - *a).0)
                    .map(|(n, size)| slab(*n, *a, 0., size))
                    .reduce(|x, y| common(&x, &y))
                    .unwrap()
            }
            Self::Cylinder(at, axis, r, lo, hi) => {
                let q = o - *at;
                let (q, e) = (q - *axis * q.dot(*axis), d - *axis * d.dot(*axis));
                common(
                    &below(e.dot(e), q.dot(e), q.dot(q) - r * r),
                    &slab(*axis, *at, *lo, *hi),
                )
            }
            Self::Cone {
                apex,
                slope,
                low,
                high,
            } => {
                let (z, k) = (o.z() - apex, slope * slope);
                common(
                    &below(
                        d.x() * d.x() + d.y() * d.y() - k * d.z() * d.z(),
                        o.x() * d.x() + o.y() * d.y() - k * z * d.z(),
                        o.x() * o.x() + o.y() * o.y() - k * z * z,
                    ),
                    &slab(v(0., 0., 1.), p(0., 0., 0.), *low, *high),
                )
            }
            Self::Ball(c, r) => {
                let q = o - *c;
                below(d.dot(d), q.dot(d), q.dot(q) - r * r)
            }
            Self::Torus(at, big, small) => {
                assert!(d.z().abs() < 1e-12, "torus lines run square to its axis");
                let z = o.z() - at;
                let w = small * small - z * z;
                if w <= 0. {
                    return vec![];
                }
                let disc = |r: f64| {
                    below(
                        d.x() * d.x() + d.y() * d.y(),
                        o.x() * d.x() + o.y() * d.y(),
                        o.x() * o.x() + o.y() * o.y() - r * r,
                    )
                };
                common(&disc(big + w.sqrt()), &complement(&disc(big - w.sqrt())))
            }
            Self::Half(at, n) => below(0., d.dot(*n) * 0.5, (o - *at).dot(*n)),
            Self::Fuse(a, b) => complement(&common(
                &complement(&a.spans(o, d)),
                &complement(&b.spans(o, d)),
            )),
            Self::Cut(a, b) => common(&a.spans(o, d), &complement(&b.spans(o, d))),
            Self::Common(a, b) => common(&a.spans(o, d), &b.spans(o, d)),
        }
    }

    /// Zero on the boundary, negative inside.
    fn level(&self, q: Point3) -> f64 {
        match self {
            Self::Box(a, b) => (0..3)
                .map(|i| (a.0[i] - q.0[i]).max(q.0[i] - b.0[i]))
                .fold(f64::NEG_INFINITY, f64::max),
            Self::Cylinder(at, axis, r, lo, hi) => {
                let d = q - *at;
                let z = d.dot(*axis);
                ((d - *axis * z).length() - r).max(lo - z).max(z - hi)
            }
            Self::Cone {
                apex,
                slope,
                low,
                high,
            } => {
                let wall = q.x().hypot(q.y()) - slope.abs() * (q.z() - apex).abs();
                (wall / slope.hypot(1.)).max(low - q.z()).max(q.z() - high)
            }
            Self::Ball(c, r) => (q - *c).length() - r,
            Self::Torus(at, big, small) => (q.x().hypot(q.y()) - big).hypot(q.z() - at) - small,
            Self::Half(at, n) => (q - *at).dot(*n),
            Self::Fuse(a, b) => a.level(q).min(b.level(q)),
            Self::Cut(a, b) => a.level(q).max(-b.level(q)),
            Self::Common(a, b) => a.level(q).max(b.level(q)),
        }
    }

    fn has_torus(&self) -> bool {
        match self {
            Self::Torus(..) => true,
            Self::Fuse(a, b) | Self::Cut(a, b) | Self::Common(a, b) => {
                a.has_torus() || b.has_torus()
            }
            Self::Box(..)
            | Self::Cylinder(..)
            | Self::Cone { .. }
            | Self::Ball(..)
            | Self::Half(..) => false,
        }
    }

    /// The slice integral: exact chords, integrated across. Lines
    /// along a straight edge of the section would step at it, so they run
    /// askew, but square to z where a torus needs it. A block around a ring
    /// is then the difference of two integrals.
    fn slice(&self, at: Point3, n: Vec3) -> f64 {
        if let Self::Cut(block, ring) = self
            && matches!((&**block, &**ring), (Self::Box(..), Self::Torus(..)))
        {
            return block.slice(at, n) - ring.slice(at, n);
        }
        let n = n.normalize().unwrap();
        let level = v(0., 0., 1.).cross(n);
        let level = if level.length() < 1e-9 {
            v(1., 0., 0.)
        } else {
            level.normalize().unwrap()
        };
        let d = if self.has_torus() {
            level
        } else {
            level * 0.61_f64.cos() + n.cross(level) * 0.61_f64.sin()
        };
        let e = n.cross(d);
        // Every shape lies within REACH of the origin.
        let foot = p(0., 0., 0.) + n * (at - p(0., 0., 0.)).dot(n);
        let chord = |t: f64| {
            let spans = self.spans(foot + e * t, d);
            spans.iter().map(|s| s.1 - s.0).sum::<f64>()
        };
        let step = 2. * REACH / 512.;
        (0..512)
            .map(|i| {
                let a = step * f64::from(i) - REACH;
                let ends = [chord(a), chord(a + 0.5 * step), chord(a + step)];
                simpson(&chord, a, a + step, ends, 0)
            })
            .sum()
    }
}

/// Adaptive Simpson. The chord length has square-root ends and corners, so
/// panels halve toward them until what is left is negligible.
fn simpson(f: &impl Fn(f64) -> f64, a: f64, b: f64, [fa, fm, fb]: [f64; 3], depth: u8) -> f64 {
    let m = 0.5 * (a + b);
    let (fl, fr) = (f(0.5 * (a + m)), f(0.5 * (m + b)));
    let coarse = (b - a) / 6. * (fa + 4. * fm + fb);
    let fine = (b - a) / 12. * (fa + 4. * fl + 2. * fm + 4. * fr + fb);
    if (fine - coarse).abs() < 1e-10 || depth > 30 {
        return fine + (fine - coarse) / 15.;
    }
    simpson(f, a, m, [fa, fl, fm], depth + 1) + simpson(f, m, b, [fm, fr, fb], depth + 1)
}

const REACH: f64 = 12.;

/// What the slice integral itself may be off: its first panels can step over
/// a section smaller than them.
const ORACLE: f64 = 1e-7;

struct Placement {
    scale: f64,
    matrix: Mat4,
}

impl Placement {
    fn new(scale: f64, turned: bool, out: f64) -> Self {
        let turn = if turned {
            Mat4::rotation_z(0.7) * Mat4::rotation_x(1.1) * Mat4::rotation_y(-0.4)
        } else {
            Mat4::identity()
        };
        let matrix =
            Mat4::translation(out, -0.6 * out, 0.3 * out) * turn * Mat4::scale(scale, scale, scale);
        Self { scale, matrix }
    }

    /// How far out it lies, in the body's own units.
    fn far(&self) -> f64 {
        let o = self.matrix.mul_point(p(0., 0., 0.)).0;
        o.iter().map(|x| x.abs()).fold(0., f64::max) / self.scale
    }

    fn plane(&self, at: Point3, n: Vec3) -> (Point3, Vec3) {
        let o = self.matrix.mul_point(p(0., 0., 0.));
        let tip = self.matrix.mul_point(p(n.x(), n.y(), n.z()));
        (self.matrix.mul_point(at), tip - o)
    }
}

fn placements() -> Vec<Placement> {
    vec![
        Placement::new(1., false, 0.),
        Placement::new(1e-3, true, 0.3),
        Placement::new(1e3, true, 1e4),
        Placement::new(1., true, 1e6),
    ]
}

/// The outline: on the plane, on the solid's boundary, closed, and of the
/// measured area. Points are read back in the shape's own coordinates.
fn check_outline(
    shape: &Shape,
    pieces: &[Vec<Point3>],
    place: &Placement,
    (at, n): (Point3, Vec3),
    tolerance: f64,
    area: f64,
) {
    let back = place.matrix.inverse().unwrap();
    let n = n.normalize().unwrap();
    // Far out a stored coordinate is this coarse in local units.
    let blur = 2e-7 + 4e-14 * place.far();
    let local: Vec<Vec<Point3>> = pieces
        .iter()
        .map(|piece| piece.iter().map(|q| back.mul_point(*q)).collect())
        .collect();
    let mut swept = Vec::new();
    for piece in &local {
        let mut twice = 0.;
        assert!(piece.len() >= 2);
        for q in piece {
            assert!((*q - at).dot(n).abs() < blur, "off the plane: {q:?}");
            assert!(shape.level(*q).abs() < blur, "off the boundary: {q:?}");
        }
        for pair in piece.windows(2) {
            let mid = pair[0] + (pair[1] - pair[0]) * 0.5;
            assert!(
                shape.level(mid).abs() < tolerance / place.scale + blur,
                "chord off the boundary: {mid:?} {}",
                shape.level(mid)
            );
            twice += (pair[0] - at).cross(pair[1] - at).dot(n);
        }
        swept.push(0.5 * twice);
    }
    // Chain the pieces end to start, bit for bit, into signed loops.
    let key = |q: Point3| q.0.map(f64::to_bits);
    let mut left: Vec<usize> = (0..pieces.len()).collect();
    let mut loops = Vec::new();
    while let Some(first) = left.pop() {
        let (mut end, mut value) = (*pieces[first].last().unwrap(), swept[first]);
        while key(end) != key(pieces[first][0]) {
            let next = left
                .iter()
                .position(|&i| key(pieces[i][0]) == key(end))
                .expect("the outline is open");
            let next = left.swap_remove(next);
            end = *pieces[next].last().unwrap();
            value += swept[next];
        }
        loops.push(value);
    }
    let length: f64 = local
        .iter()
        .flat_map(|q| q.windows(2))
        .map(|w| (w[1] - w[0]).length())
        .sum();
    // The older recognisers turn a hole either way.
    let off = (0..1_u32 << loops.len())
        .map(|signs| {
            let turn = |i: usize| if signs >> i & 1 == 0 { 1. } else { -1. };
            let sum: f64 = loops.iter().enumerate().map(|(i, x)| turn(i) * x).sum();
            (sum - area).abs()
        })
        .fold(f64::INFINITY, f64::min);
    assert!(
        off <= (tolerance / place.scale + blur) * length,
        "outline of {loops:?} for area {area}"
    );
}

/// Whether every piece starts where another ends, bit for bit, as a traced
/// outline does. Older recognisers only promise that the ends meet.
fn chained(pieces: &[Vec<Point3>]) -> bool {
    let key = |q: Point3| q.0.map(f64::to_bits);
    let mut starts: Vec<_> = pieces.iter().map(|q| key(q[0])).collect();
    let mut ends: Vec<_> = pieces.iter().map(|q| key(*q.last().unwrap())).collect();
    starts.sort_unstable();
    ends.sort_unstable();
    starts == ends
}

/// Compare every plane of a solid, at every placement, with the slice
/// integral of its shape.
fn check(build: impl Fn(&mut Topology) -> SolidId, shape: &Shape, planes: &[(Point3, Vec3)]) {
    let mut outlines = 0;
    let truth: Vec<f64> = planes.iter().map(|(at, n)| shape.slice(*at, *n)).collect();
    for (k, place) in placements().iter().enumerate() {
        let mut topo = Topology::new();
        let solid = build(&mut topo);
        transform_solid(&mut topo, solid, &place.matrix).unwrap();
        for (i, (&(at, n), &truth)) in planes.iter().zip(&truth).enumerate() {
            let (o, m) = place.plane(at, n);
            let context = format!("placement {k}, plane {i}");
            let area = solid_section_area(&topo, solid, o, m)
                .unwrap_or_else(|e| panic!("{context}: {e}"))
                / place.scale.powi(2);
            assert!(
                (area - truth).abs() <= 1e-8 * truth.max(1.) + 1e-13 * place.far(),
                "{context}: {area} against {truth}"
            );
            let tolerance = 1e-3 * place.scale;
            let pieces = solid_section_curves(&topo, solid, o, m, tolerance)
                .unwrap_or_else(|e| panic!("{context}: {e}"));
            assert_eq!(pieces.is_empty(), area == 0., "{context}");
            if chained(&pieces) {
                outlines += 1;
                check_outline(shape, &pieces, place, (at, n), tolerance, area);
            }
        }
    }
    assert!(outlines > 0, "no outline was checked");
}

/// The same body cut `offsets` either side of `at` along `n`: the slice
/// integral's value, or a refusal. Returns how many cuts were answered.
fn right_or_refused(
    build: impl Fn(&mut Topology) -> SolidId,
    shape: &Shape,
    at: Point3,
    n: Vec3,
    places: &[Placement],
) -> usize {
    let n = n.normalize().unwrap();
    let mut answered = 0;
    let mut truths = std::collections::BTreeMap::new();
    let offsets = [1e-15, 1e-13, 1e-11, 1e-9, 1e-8, 1e-7, 1e-6, 1e-4];
    for place in places {
        let mut topo = Topology::new();
        let solid = build(&mut topo);
        transform_solid(&mut topo, solid, &place.matrix).unwrap();
        for offset in offsets
            .iter()
            .flat_map(|h| [-h, *h])
            .chain(std::iter::once(0.))
        {
            let (o, m) = place.plane(at + n * offset, n);
            let refused = |e: &OperationsError| {
                assert!(matches!(e, OperationsError::Unsupported { .. }), "{e}");
            };
            let area = match solid_section_area(&topo, solid, o, m) {
                Ok(area) => area / place.scale.powi(2),
                Err(e) => {
                    refused(&e);
                    continue;
                }
            };
            answered += 1;
            let truth = *truths
                .entry(offset.to_bits())
                .or_insert_with(|| shape.slice(at + n * offset, n));
            if (area - truth).abs() > 1e-7 * truth + ORACLE {
                // Either limit is right within rounding of the special plane.
                let blur = 4e-14 * (1. + place.far());
                let near = [-blur, blur]
                    .map(|h| shape.slice(at + n * (offset + h), n))
                    .into_iter()
                    .map(|truth| (area - truth).abs() - 1e-7 * truth)
                    .fold(f64::INFINITY, f64::min);
                assert!(near <= ORACLE, "offset {offset}: {area} is {near} off");
            }
            match solid_section_curves(&topo, solid, o, m, 1e-3 * place.scale) {
                Ok(pieces) if chained(&pieces) => check_outline(
                    shape,
                    &pieces,
                    place,
                    (at + n * offset, n),
                    1e-3 * place.scale,
                    area,
                ),
                Ok(_) => {}
                Err(e) => refused(&e),
            }
        }
    }
    answered
}

fn moved(topo: &mut Topology, solid: SolidId, m: Mat4) -> SolidId {
    transform_solid(topo, solid, &m).unwrap();
    solid
}

const Z: (f64, f64, f64) = (0., 0., 1.);
fn axis_z() -> Vec3 {
    v(Z.0, Z.1, Z.2)
}

// A rod of radius 2 below a cone of base 3.2 and height 4 at z = 2.
fn headed_rod(topo: &mut Topology) -> SolidId {
    let rod = make_cylinder(topo, 2., 3.).unwrap();
    let rod = moved(topo, rod, Mat4::translation(0., 0., -1.));
    let head = make_cone(topo, 3.2, 0., 4.).unwrap();
    let head = moved(topo, head, Mat4::translation(0., 0., 2.));
    boolean(topo, BooleanOp::Fuse, rod, head).unwrap()
}

fn headed_rod_shape() -> Shape {
    Shape::Cylinder(p(0., 0., 0.), axis_z(), 2., -1., 2.).fuse(Shape::Cone {
        apex: 6.,
        slope: -0.8,
        low: 2.,
        high: 6.,
    })
}

#[test]
fn coaxial_cone_and_cylinder_open_and_closed_conics() {
    check(
        headed_rod,
        &headed_rod_shape(),
        &[
            // Hyperbolas: steep planes off the axis.
            (p(0.7, 0.2, 0.), v(1., 0.3, 0.1)),
            (p(-0.4, 0.5, 1.), v(-0.6, 1., -0.2)),
            // A parabola: the plane runs along a generator.
            (p(0.3, 0., 2.5), v(1., 0., 0.8)),
            // An ellipse clear of both rims, and one clipped by the base.
            (p(0., 0., 4.), v(0.1, 0.2, 1.)),
            (p(0., 0., 2.6), v(0.3, 0.4, 1.)),
            // Through the rod, the shoulder and the head.
            (p(0., 0., 1.2), v(0.7, -0.4, 0.5)),
        ],
    );
}

#[test]
fn frustum_cut_steeper_than_its_wall() {
    let shape = Shape::Cone {
        apex: -2.,
        slope: 0.5,
        low: 0.,
        high: 5.,
    };
    check(
        |t| make_cone(t, 1., 3.5, 5.).unwrap(),
        &shape,
        &[
            (p(0.5, 0.1, 1.), v(1., 0.2, 0.3)),
            (p(1.2, 0.1, 1.), v(1., -0.4, -0.1)),
            (p(0., 0., 2.5), v(1., 0.9, 0.7)),
        ],
    );
}

// A cone of base radius `r` at z = 0 and its apex at height `h`, less what
// lies past the plane through the apex and the chord at x = `c`: one wall
// between two rulings, a triangle and a disc segment.
fn split_cone(topo: &mut Topology, r: f64, h: f64, c: f64) -> SolidId {
    let s = (r * r - c * c).sqrt();
    let (a, b, apex) = (p(c, -s, 0.), p(c, s, 0.), p(0., 0., h));
    let [va, vb, vo] = [a, b, apex].map(|q| topo.add_vertex(Vertex::new(q, 1e-7)));
    let rim =
        Circle3D::with_axes(p(0., 0., 0.), axis_z(), r, v(1., 0., 0.), v(0., 1., 0.)).unwrap();
    let half = s.atan2(c);
    // From b the long way round to a.
    let mut arc = Edge::new(vb, va, EdgeCurve::Circle(rim));
    arc.set_trim(Some((half, TAU - half)));
    let arc = topo.add_edge(arc);
    let chord = topo.add_edge(Edge::new(va, vb, EdgeCurve::Line));
    let left = topo.add_edge(Edge::new(va, vo, EdgeCurve::Line));
    let right = topo.add_edge(Edge::new(vb, vo, EdgeCurve::Line));
    let mut face = |edges: &[(remus_topology::edge::EdgeId, bool)], surface: FaceSurface| {
        let edges = edges
            .iter()
            .map(|&(e, forward)| OrientedEdge::new(e, forward))
            .collect();
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(Face::new(wire, vec![], surface))
    };
    // The cone opens down, its angle from the base plane.
    let cone = ConicalSurface::new(apex, v(0., 0., -1.), h.atan2(r)).unwrap();
    let wall = face(
        &[(arc, true), (left, true), (right, false)],
        FaceSurface::Cone(cone),
    );
    let n = v(h, 0., c).normalize().unwrap();
    let flat = face(
        &[(chord, true), (right, true), (left, false)],
        FaceSurface::Plane {
            normal: n,
            d: (a - p(0., 0., 0.)).dot(n),
        },
    );
    let base = face(
        &[(arc, false), (chord, false)],
        FaceSurface::Plane {
            normal: v(0., 0., -1.),
            d: 0.,
        },
    );
    let shell = topo.add_shell(Shell::new(vec![wall, flat, base]).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

fn split_cone_shape(r: f64, h: f64, c: f64) -> Shape {
    Shape::Cone {
        apex: h,
        slope: -r / h,
        low: 0.,
        high: h,
    }
    .common(Shape::Half(p(0., 0., h), v(h, 0., c)))
}

#[test]
fn cone_wall_between_two_rulings() {
    for c in [0.4, -0.7, 1.7] {
        check(
            |t| split_cone(t, 2., 3., c),
            &split_cone_shape(2., 3., c),
            &[
                (p(0., 0., 1.), v(0., 0., 1.)),
                (p(0., 0., 1.5), v(0.2, 0.3, 1.)),
                (p(0., 0.3, 1.), v(0.1, 1., 0.2)),
                (p(-0.5, 0., 0.), v(1., 0.3, -0.1)),
                (p(-0.9, 0.2, 0.7), v(1., -0.6, 0.9)),
            ],
        );
    }
}

fn cross_drilled(topo: &mut Topology) -> SolidId {
    let mut body = make_cylinder(topo, 2., 9.).unwrap();
    for (z, r, x) in [(2., 0.8, 0.3), (5., 1.1, 0.), (7.6, 0.5, -0.6)] {
        let tool = make_cylinder(topo, r, 8.).unwrap();
        let place = Mat4::translation(x, 4., z) * Mat4::rotation_x(PI / 2.);
        let tool = moved(topo, tool, place);
        body = boolean(topo, BooleanOp::Cut, body, tool).unwrap();
    }
    body
}

fn cross_drilled_shape() -> Shape {
    let y = v(0., 1., 0.);
    [(2., 0.8, 0.3), (5., 1.1, 0.), (7.6, 0.5, -0.6)]
        .into_iter()
        .fold(
            Shape::Cylinder(p(0., 0., 0.), axis_z(), 2., 0., 9.),
            |body, (z, r, x)| body.cut(Shape::Cylinder(p(x, 0., z), y, r, -4., 4.)),
        )
}

#[test]
fn cylinder_drilled_across_three_times() {
    check(
        cross_drilled,
        &cross_drilled_shape(),
        &[
            (p(0., 0., 4.), v(0.8, 0.5, 0.2)),
            (p(0., 0., 4.), v(0.3, 0.6, 0.7)),
            (p(0.4, 0.1, 0.), v(1., 0.1, 0.03)),
            (p(0., 0.9, 5.), v(0.1, 1., 0.05)),
            (p(0., 0., 5.3), v(0.05, 0.1, 1.)),
            // Along the axis, where the wall is cut in rulings.
            (p(0.35, 0., 0.), v(1., 0.4, 0.)),
        ],
    );
}

fn crossing_rods(topo: &mut Topology, op: BooleanOp) -> SolidId {
    let post = make_cylinder(topo, 1.5, 8.).unwrap();
    let post = moved(topo, post, Mat4::translation(0., 0., -4.));
    let bar = make_cylinder(topo, 1., 10.).unwrap();
    let place = Mat4::rotation_y(1.2) * Mat4::translation(0., 0.35, -5.);
    let bar = moved(topo, bar, place);
    boolean(topo, op, post, bar).unwrap()
}

#[test]
fn skew_cylinders_fused_cut_and_common() {
    let post = Shape::Cylinder(p(0., 0., 0.), axis_z(), 1.5, -4., 4.);
    let axis = v(1.2_f64.sin(), 0., 1.2_f64.cos());
    let bar = Shape::Cylinder(p(0., 0.35, 0.), axis, 1., -5., 5.);
    let planes = [
        (p(0.1, 0., 0.2), v(0.3, 0.9, 0.4)),
        (p(0., 0.2, 0.), v(0.02, 1., 0.05)),
        (p(0.2, 0., 0.1), v(1., 0.5, -0.3)),
        (p(0., 0., 0.3), v(0.2, -0.1, 1.)),
    ];
    for (op, shape) in [
        (BooleanOp::Fuse, post.clone().fuse(bar.clone())),
        (BooleanOp::Cut, post.clone().cut(bar.clone())),
        (BooleanOp::Intersect, post.common(bar)),
    ] {
        check(|t| crossing_rods(t, op), &shape, &planes);
    }
}

fn cone_in_box(topo: &mut Topology, op: BooleanOp) -> SolidId {
    let cone = make_cone(topo, 4., 0.5, 6.).unwrap();
    let block = make_box(topo, 5., 4., 5.).unwrap();
    let block = moved(topo, block, Mat4::translation(-2.2, -1.7, 0.6));
    boolean(topo, op, cone, block).unwrap()
}

#[test]
fn cone_clipped_by_a_box_has_hyperbolic_planar_trims() {
    let cone = Shape::Cone {
        apex: 4. * 6. / 3.5,
        slope: -3.5 / 6.,
        low: 0.,
        high: 6.,
    };
    let block = Shape::Box(p(-2.2, -1.7, 0.6), p(2.8, 2.3, 5.6));
    let planes = [
        (p(0., 0., 2.), v(0.3, 0.9, 0.3)),
        (p(0., 0., 2.), v(0.5, 0.4, 0.8)),
        (p(0.5, 0., 2.), v(1., -0.2, 0.1)),
        (p(0., 0., 3.), v(0.1, 0.15, 1.)),
    ];
    for (op, shape) in [
        (BooleanOp::Intersect, cone.clone().common(block.clone())),
        (BooleanOp::Cut, cone.cut(block)),
    ] {
        check(|t| cone_in_box(t, op), &shape, &planes);
    }
}

// A ring cut by one plane, square to its symmetry plane or leaning.
fn capped_ring(topo: &mut Topology, tilt: f64, at: f64) -> SolidId {
    let ring = make_torus(topo, 3., 1., 32).unwrap();
    let tool = make_box(topo, 20., 20., 20.).unwrap();
    let place =
        Mat4::translation(at, 0., 0.) * Mat4::rotation_y(tilt) * Mat4::translation(0., -10., -10.);
    let tool = moved(topo, tool, place);
    boolean(topo, BooleanOp::Cut, ring, tool).unwrap()
}

#[test]
fn ring_capped_by_one_plane() {
    for (tilt, at) in [(0_f64, 0.9), (0., 1.5), (0.2, 0.5)] {
        let shape = Shape::Torus(0., 3., 1.)
            .common(Shape::Half(p(at, 0., 0.), v(tilt.cos(), 0., -tilt.sin())));
        check(
            |t| capped_ring(t, tilt, at),
            &shape,
            &[
                (p(0., 0., 0.), v(0.2, 0.3, 1.)),
                (p(0., 0.4, 0.2), v(0.3, 1., 0.4)),
                (p(0.5, 0., 0.), v(1., 0.6, 0.5)),
                (p(0., 2.7, 0.), v(0.2, 1., -0.1)),
                (p(0., 0., 0.5), v(0.02, -0.05, 1.)),
            ],
        );
    }
}

#[test]
fn whole_ring_through_its_centre_has_a_closed_form() {
    // In polar coordinates about the centre the section lies between the
    // roots of ρ² − 2 R ρ √(1−C²) + R² − r², C the ray's slope to the axis.
    let (big, small) = (3., 0.8);
    let closed = |tilt: f64| {
        let s = tilt.sin();
        // sin φ = k sin θ smooths the ends of the open range.
        let k = (small / (big * s)).min(1.);
        let n = 4096;
        (0..n)
            .map(|i| {
                let t = TAU * (f64::from(i) + 0.5) / f64::from(n);
                let sin = k * t.sin();
                let jacobian = if k < 1. {
                    k * t.cos().abs() / (1. - sin * sin).sqrt()
                } else {
                    1.
                };
                let c = s * sin;
                let root = (small * small - big * big * c * c).max(0.).sqrt();
                2. * big * (1. - c * c).sqrt() * root * jacobian
            })
            .sum::<f64>()
            * TAU
            / f64::from(n)
    };
    for place in placements() {
        let mut topo = Topology::new();
        let ring = make_torus(&mut topo, big, small, 32).unwrap();
        transform_solid(&mut topo, ring, &place.matrix).unwrap();
        for tilt in [0.05, 0.2, 0.4, 0.9, 1.4_f64] {
            let n = v(0.6 * tilt.sin(), 0.8 * tilt.sin(), tilt.cos());
            let (o, m) = place.plane(p(0., 0., 0.), n);
            let area = solid_section_area(&topo, ring, o, m).unwrap() / place.scale.powi(2);
            let expected = closed(tilt);
            let far = o.0[0].abs() / place.scale;
            assert!(
                (area - expected).abs() <= 1e-9 * expected + 1e-14 * far,
                "{tilt}: {area} against {expected}"
            );
        }
    }
}

#[test]
fn whole_ring_and_block_with_a_ring_void() {
    let ring = Shape::Torus(0., 3., 0.8);
    let planes = [
        (p(0., 0., 0.), v(0.3, 0.5, 1.)),
        (p(0., 0., 0.4), v(0.1, 0.2, 1.)),
        (p(0.4, 0., 0.1), v(1., 0.2, 0.3)),
        (p(2.6, 0., 0.1), v(1., 0.1, 0.2)),
        (p(0., 0., 0.), v(0.2, 1., 0.9)),
    ];
    check(|t| make_torus(t, 3., 0.8, 32).unwrap(), &ring, &planes);
    let block = Shape::Box(p(-5., -5., -2.), p(5., 5., 2.));
    check(
        |t| {
            let block = make_box(t, 10., 10., 4.).unwrap();
            let block = moved(t, block, Mat4::translation(-5., -5., -2.));
            let ring = make_torus(t, 3., 0.8, 32).unwrap();
            boolean(t, BooleanOp::Cut, block, ring).unwrap()
        },
        &block.cut(ring),
        &planes,
    );
}

// A ball held inside a frustum, and one that dents its wall.
#[test]
fn frustum_with_a_ball_void_and_a_ball_dent() {
    let planes = [
        (p(0.3, 0.1, 3.), v(1., 0.3, 0.1)),
        (p(0., 0.2, 3.2), v(0.4, 1., 0.6)),
        (p(0.4, 0., 2.9), v(0.3, -0.2, 1.)),
    ];
    let frustum = Shape::Cone {
        apex: 15.,
        slope: -1. / 6.,
        low: 0.,
        high: 6.,
    };
    for (x, r) in [(0.4, 1.), (2.2, 1.1)] {
        check(
            |t| {
                let blank = make_cone(t, 2.5, 1.5, 6.).unwrap();
                let ball = make_sphere(t, r, 32).unwrap();
                let ball = moved(t, ball, Mat4::translation(x, 0.1, 3.));
                boolean(t, BooleanOp::Cut, blank, ball).unwrap()
            },
            &frustum.clone().cut(Shape::Ball(p(x, 0.1, 3.), r)),
            &planes,
        );
    }
}

// Two posts on one plate, with a plane between them that meets neither.
#[test]
fn separate_lumps_and_the_gap_between_them() {
    let build = |t: &mut Topology| {
        let bar = make_cylinder(t, 1., 10.).unwrap();
        let bar = moved(
            t,
            bar,
            Mat4::translation(-5., 0., 0.) * Mat4::rotation_y(PI / 2.),
        );
        let tool = make_cylinder(t, 1.6, 6.).unwrap();
        let tool = moved(t, tool, Mat4::translation(0.4, 0., -3.));
        boolean(t, BooleanOp::Cut, bar, tool).unwrap()
    };
    let shape = Shape::Cylinder(p(0., 0., 0.), v(1., 0., 0.), 1., -5., 5.).cut(Shape::Cylinder(
        p(0.4, 0., 0.),
        axis_z(),
        1.6,
        -3.,
        3.,
    ));
    check(
        build,
        &shape,
        &[
            (p(0.4, 0., 0.), v(1., 0.1, 0.1)),
            (p(0., 0.1, 0.), v(0.1, 1., 0.3)),
            (p(-1.4, 0., 0.), v(1., 0.6, 0.1)),
        ],
    );
}

// Planes through and a hair either side of the places a trace turns on: the
// answer is the slice integral, or a refusal.
fn near(build: impl Fn(&mut Topology) -> SolidId, shape: &Shape, sites: &[(Point3, Vec3)]) {
    let places = [Placement::new(1., false, 0.), Placement::new(1., true, 1e3)];
    let mut topo = Topology::new();
    let solid = build(&mut topo);
    let again = |t: &mut Topology| {
        t.clone_from(&topo);
        solid
    };
    let answered: Vec<_> = sites
        .iter()
        .map(|&(at, n)| right_or_refused(again, shape, at, n, &places))
        .collect();
    assert!(answered.iter().all(|&n| n >= 2), "{answered:?}");
}

#[test]
fn planes_near_a_headed_rods_apex_rims_and_wall() {
    near(
        headed_rod,
        &headed_rod_shape(),
        &[
            // The apex, steeply, flatly and along a ruling.
            (p(0., 0., 6.), v(1., 0.2, 0.1)),
            (p(0., 0., 6.), v(0.1, 0.2, 1.)),
            (p(0., 0., 6.), v(1., 0., 0.8)),
            // The seam's vertices, on both rims.
            (p(3.2, 0., 2.), v(0.4, 1., 0.3)),
            (p(2., 0., 2.), v(0.3, 1., 0.5)),
            // Touching the rod's wall, and the shoulder's rim.
            (p(0., 2., 0.), v(0., 1., 0.)),
            (p(0., 3.2, 2.), v(0., 1., 0.4)),
        ],
    );
}

#[test]
fn planes_near_a_split_cones_corners_and_edges() {
    let corner = (4_f64 - 0.16).sqrt();
    near(
        |t| split_cone(t, 2., 3., 0.4),
        &split_cone_shape(2., 3., 0.4),
        &[
            (p(0.4, corner, 0.), v(0.3, 0.8, 0.7)),
            (p(0., 0., 3.), v(0.2, 1., 0.1)),
            // Along the ruling, and along the chord.
            (p(0., 0., 3.), v(corner, -0.4, 0.)),
            (p(0.4, 0., 0.), v(1., 0., 0.6)),
        ],
    );
}

#[test]
fn planes_near_a_bores_tangencies() {
    near(
        cross_drilled,
        &cross_drilled_shape(),
        &[
            // Touching a bore, and through the wall's flattest saddle.
            (p(0.3, 0., 2.8), v(0., 0., 1.)),
            (p(0., 2., 5.), v(0., 1., 0.)),
            (p(1.1, 0., 5.), v(1., 0., 0.)),
        ],
    );
}

#[test]
fn planes_near_a_capped_rings_tangencies() {
    near(
        |t| capped_ring(t, 0., -0.5),
        &Shape::Torus(0., 3., 1.).common(Shape::Half(p(-0.5, 0., 0.), v(1., 0., 0.))),
        &[
            // The inner tangent plane, the top circle, the axis, and a plane
            // touching the tube on both sides of the axis.
            (p(0., 2., 0.), v(0., 1., 0.)),
            (p(0., 0., 1.), v(0., 0., 1.)),
            (p(0., 0., 0.), v(0.3, 1., 0.)),
            (p(0., 0., 0.), v(0., 1. / 3., (8_f64 / 9.).sqrt())),
        ],
    );
}

// Freeform walls and hole-free rings keep their refusal.
#[test]
fn carriers_without_a_closed_form_stay_refused() {
    let mut topo = Topology::new();
    let solid = split_cone(&mut topo, 2., 3., 0.4);
    let shell = topo.solid(solid).unwrap().outer_shell();
    let wall = topo.shell(shell).unwrap().faces()[0];
    let FaceSurface::Cone(cone) = topo.face(wall).unwrap().surface().clone() else {
        panic!("the wall is a cone");
    };
    let spline = cone.to_nurbs(0.1, 5.).unwrap();
    topo.face_mut(wall)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(spline));
    let e = solid_section_area(&topo, solid, p(0., 0., 1.), v(0.2, 0.3, 1.)).unwrap_err();
    assert!(matches!(e, OperationsError::Unsupported { .. }), "{e}");
}

// A wall wound the wrong way round, and one moved off its edges.
#[test]
fn contradictory_boundaries_stay_refused() {
    let cuts = [
        (p(0., 0., 1.), v(1., 0.2, 0.1)),
        (p(0., 0., 1.), v(0.1, 1., 0.1)),
        (p(0.7, 0., 0.), v(1., 0.2, -0.1)),
    ];
    let mut topo = Topology::new();
    let solid = split_cone(&mut topo, 2., 3., 0.4);
    let shell = topo.solid(solid).unwrap().outer_shell();
    let wall = topo.shell(shell).unwrap().faces()[0];
    let mut flipped = topo.clone();
    flipped.face_mut(wall).unwrap().set_reversed(true);
    let mut moved = topo.clone();
    let cone = ConicalSurface::new(p(0., 0., 3.01), v(0., 0., -1.), 3_f64.atan2(2.)).unwrap();
    moved
        .face_mut(wall)
        .unwrap()
        .set_surface(FaceSurface::Cone(cone));
    for (at, n) in cuts {
        assert!(solid_section_area(&topo, solid, at, n).is_ok());
        for bad in [&flipped, &moved] {
            let e = solid_section_area(bad, solid, at, n).unwrap_err();
            assert!(matches!(e, OperationsError::Unsupported { .. }), "{e}");
        }
    }
}

/// A rod on z and a block beside it, in one shell, with the rod's carrier
/// stored `far` along its own axis.
fn rod_and_block(topo: &mut Topology, far: f64) -> SolidId {
    let rod = make_cylinder(topo, 1., 40.).unwrap();
    let block = make_box(topo, 2., 2., 20.).unwrap();
    transform_solid(topo, block, &Mat4::translation(0., 2., 0.)).unwrap();
    let mut faces = Vec::new();
    for solid in [rod, block] {
        let shell = topo.solid(solid).unwrap().outer_shell();
        faces.extend(topo.shell(shell).unwrap().faces().to_vec());
    }
    for &face in &faces {
        if let FaceSurface::Cylinder(s) = topo.face(face).unwrap().surface().clone() {
            let slid = s.translated(s.axis() * far);
            topo.face_mut(face)
                .unwrap()
                .set_surface(FaceSurface::Cylinder(slid));
        }
    }
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, Vec::new()))
}

fn from_segment(q: Point3, a: Point3, b: Point3) -> f64 {
    let along = b - a;
    let t = ((q - a).dot(along) / along.dot(along)).clamp(0., 1.);
    (q - (a + along * t)).length()
}

/// A plane a hair inside the rod's wall and leaning a hair along it cuts
/// curves, not rulings, wherever the wall's carrier is stored.
#[test]
fn leaning_cuts_beside_a_rods_wall_hold_their_deflection() {
    let mut curves = 0;
    let mut same = std::collections::BTreeMap::new();
    for far in [0., 1e3, -1e6, 1e6, 1e8] {
        let mut topo = Topology::new();
        let solid = rod_and_block(&mut topo, far);
        for depth in [4e-9, 1e-7, 1e-5] {
            for lean in [0., 1e-15, 1e-13, 4e-13, 4e-11, 2e-9] {
                let depth = 1. - (1. - depth);
                let (at, n) = (p(1. - depth, 0., 0.), v(1., 0., -lean));
                for tolerance in [5e-8, 1e-6] {
                    let pieces = match solid_section_curves(&topo, solid, at, n, tolerance) {
                        Ok(pieces) => pieces,
                        Err(e) => {
                            assert!(matches!(e, OperationsError::Unsupported { .. }), "{e}");
                            continue;
                        }
                    };
                    curves += 1;
                    for i in 0..=40 {
                        let z = f64::from(i);
                        let gap = depth - lean * z;
                        if gap <= 0. {
                            continue;
                        }
                        for side in [-1., 1.] {
                            let y = side * (gap * (2. - gap)).sqrt();
                            let q = p(1. - gap, y, z);
                            let off = pieces
                                .iter()
                                .flat_map(|piece| piece.windows(2))
                                .map(|w| from_segment(q, w[0], w[1]))
                                .fold(f64::INFINITY, f64::min);
                            assert!(
                                off <= tolerance,
                                "{far:e} {depth:e} {lean:e}: {off:e} past {tolerance:e} at {z}"
                            );
                        }
                    }
                }
                // Where the carrier is stored changes nothing.
                let area = solid_section_area(&topo, solid, at, n).ok();
                let key = (depth.to_bits(), lean.to_bits());
                let first: Option<f64> = *same.entry(key).or_insert(area);
                match (first, area) {
                    (Some(a), Some(b)) => assert!((a - b).abs() <= 2e-7 * a, "{far:e}"),
                    (None, None) => {}
                    _ => panic!("{far:e} {depth:e} {lean:e}: {first:?} or {area:?}"),
                }
            }
        }
    }
    assert!(curves >= 120, "{curves}");
}

/// A cut 2e-8 inside the outer equator of a ring 1.6e6 wide: its area hangs
/// on digits the offset from the ring's centre has lost.
#[test]
fn cut_barely_inside_a_wide_ring_is_exact_or_refused() {
    let mut topo = Topology::new();
    let ring = make_torus(&mut topo, 600_000., 200_000., 32).unwrap();
    for depth in [2e-8, 1e-6, 1e-4, 1e-2, 1.] {
        let at = 800_000. - depth;
        let depth = 800_000. - at;
        // Near the equator the section is an ellipse, to first order in the
        // depth: semi-axes √(2·800000·d) and √(2·200000·d).
        let ellipse = PI * 2. * depth * (800_000_f64 * 200_000.).sqrt();
        match solid_section_area(&topo, ring, p(at, 0., 0.), v(1., 0., 0.)) {
            Ok(area) => {
                let off = (area / ellipse - 1.).abs();
                assert!(off <= 1e-7 + depth / 200_000., "{depth:e}: {off:e}");
            }
            Err(e) => {
                assert!(matches!(e, OperationsError::Unsupported { .. }), "{e}");
                assert!(depth < 0.1, "{depth}");
            }
        }
    }
}

/// The area a plane `h` from the axis cuts off the outer side of a ring:
/// `∫ 2√(ρ² − h²) dz` with `ρ = R + √(r² − z²)` and `z = z₀ sin t`.
fn outer_cap(big: f64, r: f64, h: f64) -> f64 {
    let past = h - big;
    let top = ((r - past) * (r + past)).sqrt();
    let f = |t: f64| {
        let w = (r * r - (top * t.sin()).powi(2)).sqrt();
        let reach = top * t.cos();
        2. * (reach * reach / (w + past) * (big + w + h)).sqrt() * reach
    };
    let steps = 2000;
    let width = PI / f64::from(steps);
    let sum: f64 = (0..=steps)
        .map(|i| {
            let weight = match i {
                _ if i == 0 || i == steps => 1.,
                _ if i % 2 == 1 => 4.,
                _ => 2.,
            };
            weight * f(-0.5 * PI + width * f64::from(i))
        })
        .sum();
    sum * width / 3.
}

/// A small ring far from the origin, cut 5 % of its width inside its outer
/// equator. How far it lies along the plane does not change the cut's depth.
#[test]
fn a_ring_far_along_the_cutting_plane_reads_like_one_at_the_origin() {
    let (big, r, h) = (0.015_625, 0.003_906_25, 0.017_578_125);
    let truth = outer_cap(big, r, h);
    assert!((truth / 9.355_382_552_983_99e-5 - 1.).abs() < 1e-12);
    let read = |center: Point3, n: Vec3| {
        let mut topo = Topology::new();
        let ring = make_torus(&mut topo, big, r, 32).unwrap();
        let place = Mat4::translation(center.x(), center.y(), center.z());
        transform_solid(&mut topo, ring, &place).unwrap();
        let at = center + n * h;
        let depth = (at - center).dot(n);
        let area = solid_section_area(&topo, ring, at, n)?;
        assert!((area / outer_cap(big, r, depth) - 1.).abs() <= 1e-7);
        let tolerance = 1e-5;
        for q in solid_section_curves(&topo, ring, at, n, tolerance)?
            .iter()
            .flatten()
        {
            let q = *q - center;
            let tube = (q.x().hypot(q.y()) - big).hypot(q.z()) - r;
            assert!(tube.abs() <= tolerance && (q.dot(n) - depth).abs() <= tolerance);
        }
        Ok::<_, OperationsError>(())
    };
    let x = v(1., 0., 0.);
    for far in [0., 500_000., -500_000.] {
        // Along each axis of the plane, and at turns between them.
        for (y, z) in [(1., 0.), (0., 1.), (0.6, 0.8), (-0.28, 0.96), (-0.8, 0.6)] {
            read(p(0., far * y, far * z), x)
                .unwrap_or_else(|e| panic!("{far:e} along {y}, {z}: {e}"));
        }
        // Where the depth itself reads the far coordinates, right or refused.
        for (center, n) in [
            (p(far, 0., 0.), x),
            (p(-0.6 * far, 0.8 * far, 0.), v(0.8, 0.6, 0.)),
            (p(0.6 * far, 0.8 * far, 0.), v(0.6, 0.8, 0.)),
        ] {
            if let Err(e) = read(center, n) {
                assert!(matches!(e, OperationsError::Unsupported { .. }), "{e}");
                assert!(far != 0., "{e}");
            }
        }
    }
}

/// The same body turned and moved, with its wall's carrier stored far along
/// the axis: ordinary cuts are answered as if it lay beside the wall.
#[test]
fn a_carrier_stored_far_away_reads_like_one_beside_its_face() {
    for far in [1e3, -1e5, 1e6, 1e7] {
        for place in placements() {
            let areas = [0., far].map(|far| {
                let mut topo = Topology::new();
                let solid = rod_and_block(&mut topo, far);
                transform_solid(&mut topo, solid, &place.matrix).unwrap();
                [
                    (p(0.3, 0., 20.), v(1., 0.2, 0.1)),
                    (p(0.3, 0.2, 7.), v(0.1, 0.2, 1.)),
                    (p(0.2, 0., 0.), v(1., 0.4, 0.)),
                ]
                .map(|(at, n)| {
                    let (o, m) = place.plane(at, n);
                    let tolerance = 1e-3 * place.scale;
                    solid_section_curves(&topo, solid, o, m, tolerance)
                        .unwrap_or_else(|e| panic!("{far:e} {}: {e}", place.far()));
                    solid_section_area(&topo, solid, o, m).unwrap()
                })
            });
            for (a, b) in areas[0].iter().zip(areas[1]) {
                // Storing the turned origin moves the axis by a rounding of it.
                let blur = 1e-9 + 1e-15 * far.abs();
                assert!((a - b).abs() <= blur * a, "{far:e}: {a} or {b}");
            }
        }
    }
}
