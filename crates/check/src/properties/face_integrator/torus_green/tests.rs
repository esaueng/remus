//! Torus faces with curved trims against an independent rule.
//!
//! Every loop is a closed path in the two angles, given by a few Fourier
//! terms, and stored as spline edges fitted to its image on the torus. The
//! reference never reads those edges, nor any code of the reading under test:
//! it maps a rectangle onto the region (a disc from its middle out to its
//! rim, a band from one rim across to the other) and sums the densities,
//! written out here, times the map's own determinant.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stderr
)]

use std::cell::Cell;
use std::f64::consts::{PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::nurbs::NurbsCurve;
use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use crate::properties::PropertiesOptions;
use crate::properties::face_integrator::{
    FaceContribution, IntegrationRule, MomentRequest, analytic_face_area, check_trim_point_budget,
    integrate_face_about, integrate_face_area, integrate_face_impl,
    integrate_torus_band_face_about, integrate_torus_sampled,
};

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// `base + turns * t + Σ a cos(k t) + b sin(k t)`.
#[derive(Clone, Default)]
struct Wave {
    base: f64,
    turns: f64,
    terms: Vec<(f64, f64, f64)>,
}

impl Wave {
    /// The value and its first two derivatives.
    fn at(&self, t: f64) -> [f64; 3] {
        let mut out = [self.turns.mul_add(t, self.base), self.turns, 0.0];
        for &(k, a, b) in &self.terms {
            let (s, c) = (k * t).sin_cos();
            out[0] += a * c + b * s;
            out[1] += k * (b * c - a * s);
            out[2] -= k * k * (a * c + b * s);
        }
        out
    }

    fn backwards(&self) -> Self {
        Self {
            base: self.base,
            turns: -self.turns,
            terms: self.terms.iter().map(|&(k, a, b)| (k, a, -b)).collect(),
        }
    }
}

/// A closed path in the chart over one turn of its parameter.
#[derive(Clone)]
struct Path {
    u: Wave,
    v: Wave,
}

impl Path {
    fn backwards(&self) -> Self {
        Self {
            u: self.u.backwards(),
            v: self.v.backwards(),
        }
    }

    /// The ellipse `a`, `b` about `(u, v)`, counter-clockwise.
    fn oval((u, v): (f64, f64), (a, b): (f64, f64)) -> Self {
        Self {
            u: Wave {
                base: u,
                turns: 0.0,
                terms: vec![(1.0, a, 0.0)],
            },
            v: Wave {
                base: v,
                turns: 0.0,
                terms: vec![(1.0, 0.0, b)],
            },
        }
    }

    fn at(&self, t: f64) -> (f64, f64) {
        (self.u.at(t)[0], self.v.at(t)[0])
    }

    fn winds(&self) -> bool {
        self.u.turns != 0.0 || self.v.turns != 0.0
    }
}

/// The torus with its frame written out.
struct Ring {
    surface: ToroidalSurface,
}

impl Ring {
    fn new(center: Point3, axis: Vec3, major: f64, minor: f64) -> Self {
        Self {
            surface: ToroidalSurface::with_axis(center, major, minor, axis).unwrap(),
        }
    }

    fn major(&self) -> f64 {
        self.surface.major_radius()
    }

    fn minor(&self) -> f64 {
        self.surface.minor_radius()
    }

    fn size(&self) -> f64 {
        self.major() + self.minor()
    }

    /// Outward normal and offset from the centre.
    fn place(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let s = &self.surface;
        let radial = s.x_axis() * u.cos() + s.y_axis() * u.sin();
        let normal = radial * v.cos() + s.z_axis() * v.sin();
        (normal, radial * self.major() + normal * self.minor())
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        self.surface.center() + self.place(u, v).1
    }

    /// A path's point and first two derivatives in space.
    fn along(&self, path: &Path, t: f64) -> [Vec3; 3] {
        let s = &self.surface;
        let ([u, du, ddu], [v, dv, ddv]) = (path.u.at(t), path.v.at(t));
        let radial = s.x_axis() * u.cos() + s.y_axis() * u.sin();
        let around = s.y_axis() * u.cos() - s.x_axis() * u.sin();
        let r = self.minor();
        let rho = r.mul_add(v.cos(), self.major());
        let drho = -r * v.sin() * dv;
        let ddrho = -r * (v.cos() * dv * dv + v.sin() * ddv);
        [
            radial * rho + s.z_axis() * (r * v.sin()),
            radial * drho + around * (rho * du) + s.z_axis() * (r * v.cos() * dv),
            radial * (ddrho - rho * du * du)
                + around * (2.0 * drho * du + rho * ddu)
                + s.z_axis() * (r * (v.cos() * ddv - v.sin() * dv * dv)),
        ]
    }
}

/// Area, vector area, volume, centroid sums, first and second moments, with
/// their powers of length.
type Terms = [f64; 17];
const POWERS: [i32; 17] = [2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 5, 5, 5, 5, 5, 5];

/// The densities at `(u, v)` about a point `from` the centre, their Jacobian
/// included.
fn densities(ring: &Ring, from: Vec3, u: f64, v: f64) -> Terms {
    let (n, offset) = ring.place(u, v);
    let p = offset - from;
    let (x, y, z) = (p.x(), p.y(), p.z());
    let jacobian = ring.minor() * ring.minor().mul_add(v.cos(), ring.major());
    [
        1.0,
        n.x(),
        n.y(),
        n.z(),
        p.dot(n) / 3.0,
        x,
        y,
        z,
        0.5 * x * x * n.x(),
        0.5 * y * y * n.y(),
        0.5 * z * z * n.z(),
        x * x * x * n.x() / 3.0,
        y * y * y * n.y() / 3.0,
        z * z * z * n.z() / 3.0,
        0.5 * x * x * y * n.x(),
        0.5 * x * x * z * n.x(),
        0.5 * y * y * z * n.y(),
    ]
    .map(|term| term * jacobian)
}

/// `∬ f du dv` over the image of `0 ≤ s ≤ 1` under `(1 - s) inner + s outer`,
/// signed by the map's determinant: material on the left of `outer`.
fn between(ring: &Ring, from: Vec3, inner: &Path, outer: &Path) -> Terms {
    const AROUND: usize = 768;
    const ACROSS: usize = 6;
    let mut sums = [0.0; 17];
    let nodes = gauss_legendre_points(12);
    for i in 0..AROUND {
        let t = TAU * i as f64 / AROUND as f64;
        let [a, b] = [inner, outer].map(|path| (path.u.at(t), path.v.at(t)));
        for piece in 0..ACROSS {
            for node in nodes {
                let s = (piece as f64 + 0.5 * (node.x + 1.0)) / ACROSS as f64;
                let mix = |a: f64, b: f64| (b - a).mul_add(s, a);
                let (u, ut) = (mix(a.0[0], b.0[0]), mix(a.0[1], b.0[1]));
                let (v, vt) = (mix(a.1[0], b.1[0]), mix(a.1[1], b.1[1]));
                let (us, vs) = (b.0[0] - a.0[0], b.1[0] - a.1[0]);
                // Outward and then along the rim is counter-clockwise.
                let det = us * vt - vs * ut;
                let weight = det * 0.5 * node.w / ACROSS as f64 * TAU / AROUND as f64;
                for (sum, term) in sums.iter_mut().zip(densities(ring, from, u, v)) {
                    *sum += weight * term;
                }
            }
        }
    }
    sums
}

fn whole(ring: &Ring, from: Vec3) -> Terms {
    let mut sums = [0.0; 17];
    let step = TAU / 32.0;
    for i in 0..32 {
        for j in 0..32 {
            let at = densities(ring, from, f64::from(i) * step, f64::from(j) * step);
            for (sum, term) in sums.iter_mut().zip(at) {
                *sum += term * step * step;
            }
        }
    }
    sums
}

/// A face as its loops: the material lies on the left of each.
#[derive(Clone)]
struct Region {
    /// Whether the outer wire is a pair of doubled seams, the loops all holes.
    seamed: bool,
    loops: Vec<Path>,
}

impl Region {
    /// The face's terms: each loop that closes about its own middle, the two
    /// that wind against each other, and the whole ring where the rest leaves
    /// less than nothing.
    fn terms(&self, ring: &Ring, from: Vec3) -> Terms {
        let mut sums = [0.0; 17];
        let mut add = |terms: Terms| {
            for (sum, term) in sums.iter_mut().zip(terms) {
                *sum += term;
            }
        };
        let winding: Vec<_> = self.loops.iter().filter(|path| path.winds()).collect();
        for path in self.loops.iter().filter(|path| !path.winds()) {
            let middle = Path {
                u: Wave {
                    base: path.u.base,
                    ..Wave::default()
                },
                v: Wave {
                    base: path.v.base,
                    ..Wave::default()
                },
            };
            add(between(ring, from, &middle, path));
        }
        if let [one, other] = winding[..] {
            add(between(ring, from, &other.backwards(), one));
        }
        if self.seamed {
            add(whole(ring, from));
        }
        sums
    }
}

/// What the fixture's own spline may move a face's terms by, relative to its
/// area: its distance from the path in the middle of a span, and a few
/// roundings of its coordinates, all along the boundary.
fn fixture_error(ring: &Ring, region: &Region, stored: &Storage, area: f64) -> f64 {
    let step = TAU / stored.spans.div_ceil(stored.edges) as f64 / stored.edges as f64;
    let from = (ring.surface.center() - ORIGIN).length() + ring.size();
    let swept: f64 = region
        .loops
        .iter()
        .map(|path| {
            let (mut length, mut off) = (0.0, 0.0_f64);
            for i in 0..256 {
                let t = TAU * f64::from(i) / 256.0;
                let ([p, dp, ddp], [q, dq, ddq]) =
                    (ring.along(path, t), ring.along(path, t + step));
                let middle = if stored.cubic {
                    (p + q) * 0.5 + (dp - dq) * (step / 8.0)
                } else {
                    (p + q) * 0.5
                        + (dp - dq) * (5.0 * step / 32.0)
                        + (ddp + ddq) * (step * step / 64.0)
                };
                off = off.max((middle - ring.along(path, t + 0.5 * step)[0]).length());
                length += dp.length() * TAU / 256.0;
            }
            length * (off + 8.0 * f64::EPSILON * from)
        })
        .sum();
    swept / area
}

/// How a region is stored.
#[allow(clippy::struct_excessive_bools)]
#[derive(Clone)]
struct Storage {
    /// Edges per loop, and where the first starts.
    edges: usize,
    start: f64,
    /// Whether the edges' curves run against their loop.
    against: bool,
    reversed: bool,
    seams: (f64, f64),
    /// Spans per loop, quintic unless `cubic`.
    spans: usize,
    cubic: bool,
    /// Whether the first half of a curve takes a fifth of its knots' range.
    uneven: bool,
    /// Whether every loop is stored the wrong way round.
    turned: bool,
}

impl Default for Storage {
    fn default() -> Self {
        Self {
            edges: 1,
            start: 0.0,
            against: false,
            reversed: false,
            seams: (0.0, 0.0),
            spans: 384,
            cubic: false,
            uneven: false,
            turned: false,
        }
    }
}

/// The spline through `path`'s own points and tangents (and curvatures, where
/// it is quintic), its inner knots as often as its degree.
fn fitted(
    ring: &Ring,
    path: &Path,
    (from, to): (f64, f64),
    spans: usize,
    stored: &Storage,
) -> NurbsCurve {
    let step = (to - from) / spans as f64;
    let center = ring.surface.center();
    let degree = if stored.cubic { 3 } else { 5 };
    let mut points = Vec::with_capacity(degree * spans + 1);
    let at: Vec<_> = (0..=spans)
        .map(|i| ring.along(path, step.mul_add(i as f64, from)))
        .collect();
    points.push(center + at[0][0]);
    for pair in at.windows(2) {
        let [p, dp, ddp] = pair[0];
        let [q, dq, ddq] = pair[1];
        if stored.cubic {
            points.push(center + (p + dp * (step / 3.0)));
            points.push(center + (q - dq * (step / 3.0)));
        } else {
            points.push(center + (p + dp * (step / 5.0)));
            points.push(center + (p + dp * (2.0 * step / 5.0) + ddp * (step * step / 20.0)));
            points.push(center + (q - dq * (2.0 * step / 5.0) + ddq * (step * step / 20.0)));
            points.push(center + (q - dq * (step / 5.0)));
        }
        points.push(center + q);
    }
    // A curve that closes ends where it starts, to the bit.
    if let [first, .., last] = &mut points[..]
        && (*last - *first).length() < 1e-9 * ring.size()
    {
        *last = *first;
    }
    let knot = |i: usize| {
        let share = i as f64 / spans as f64;
        match stored.uneven {
            true if share <= 0.5 => 0.4 * share,
            true => 1.6_f64.mul_add(share - 0.5, 0.2),
            false => share,
        }
    };
    let mut knots = vec![0.0; degree + 1];
    for i in 1..spans {
        knots.resize(knots.len() + degree, knot(i));
    }
    knots.resize(knots.len() + degree + 1, 1.0);
    let count = points.len();
    NurbsCurve::new(degree, knots, points, vec![1.0; count]).unwrap()
}

fn spline_edge(topo: &mut Topology, ends: [VertexId; 2], curve: NurbsCurve) -> EdgeId {
    let domain = curve.domain();
    let mut edge = Edge::new(ends[0], ends[1], EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some(domain));
    topo.add_edge(edge)
}

fn wire(topo: &mut Topology, ring: &Ring, path: &Path, stored: &Storage) -> WireId {
    let count = stored.edges;
    let at: Vec<f64> = (0..=count)
        .map(|i| (TAU * i as f64).mul_add((count as f64).recip(), stored.start))
        .collect();
    let vertices: Vec<_> = at[..count]
        .iter()
        .map(|&t| {
            let point = ring.surface.center() + ring.along(path, t)[0];
            topo.add_vertex(Vertex::new(point, 1e-7))
        })
        .collect();
    let spans = stored.spans.div_ceil(count);
    let uses = (0..count)
        .map(|i| {
            let ends = [vertices[i], vertices[(i + 1) % count]];
            let edge = if stored.against {
                let curve = fitted(ring, path, (at[i + 1], at[i]), spans, stored);
                spline_edge(topo, [ends[1], ends[0]], curve)
            } else {
                let curve = fitted(ring, path, (at[i], at[i + 1]), spans, stored);
                spline_edge(topo, ends, curve)
            };
            OrientedEdge::new(edge, !stored.against)
        })
        .collect();
    topo.add_wire(Wire::new(uses, true).unwrap())
}

/// The outer wire of a whole ring: a parallel and a meridian, each both ways.
fn seams(topo: &mut Topology, ring: &Ring, (u, v): (f64, f64)) -> WireId {
    let s = &ring.surface;
    let (normal, _) = ring.place(u, 0.0);
    let vertex = topo.add_vertex(Vertex::new(ring.point(u, v), 1e-7));
    let parallel = Circle3D::with_axes(
        s.center() + s.z_axis() * (ring.minor() * v.sin()),
        s.z_axis(),
        ring.minor().mul_add(v.cos(), ring.major()),
        s.x_axis(),
        s.y_axis(),
    )
    .unwrap();
    let meridian = Circle3D::with_axes(
        s.center() + normal * ring.major(),
        normal.cross(s.z_axis()),
        ring.minor(),
        normal,
        s.z_axis(),
    )
    .unwrap();
    let [along, round] = [(parallel, u), (meridian, v)].map(|(circle, t)| {
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
        edge.set_trim(Some((t, t + TAU)));
        topo.add_edge(edge)
    });
    let uses = [(along, true), (round, true), (along, false), (round, false)]
        .map(|(edge, forward)| OrientedEdge::new(edge, forward));
    topo.add_wire(Wire::new(uses.to_vec(), true).unwrap())
}

fn build(topo: &mut Topology, ring: &Ring, region: &Region, stored: &Storage) -> FaceId {
    let mut wires: Vec<_> = region
        .loops
        .iter()
        .map(|path| {
            if stored.turned {
                wire(topo, ring, &path.backwards(), stored)
            } else {
                wire(topo, ring, path, stored)
            }
        })
        .collect();
    let outer = if region.seamed {
        seams(topo, ring, stored.seams)
    } else {
        wires.remove(0)
    };
    let mut face = Face::new(outer, wires, FaceSurface::Torus(ring.surface.clone()));
    face.set_reversed(stored.reversed);
    topo.add_face(face)
}

fn terms_of(face: &FaceContribution, flux: Vec3) -> Terms {
    [
        face.area,
        flux.x(),
        flux.y(),
        flux.z(),
        face.volume,
        face.centroid_x,
        face.centroid_y,
        face.centroid_z,
        face.volume_moment_x,
        face.volume_moment_y,
        face.volume_moment_z,
        face.volume_second_x,
        face.volume_second_y,
        face.volume_second_z,
        face.volume_product_xy,
        face.volume_product_xz,
        face.volume_product_yz,
    ]
}

/// A fixed-rule reading with its vector area, and whether it was taken on the
/// boundary. `sampled` keeps to the outline the boundary reading replaces.
fn read(topo: &Topology, face: FaceId, reference: Point3, sampled: bool) -> Option<(Terms, bool)> {
    let flux = Cell::new(None);
    let certificate = Cell::new(None);
    let rule = IntegrationRule {
        order: PropertiesOptions::default().gauss_order,
        adaptive: None,
        knots: None,
        reference,
        moments: MomentRequest::Full,
        ruled_guard: false,
        flux: Some(&flux),
        cone_apex: None,
        boundary: Some(&certificate),
    };
    let stored = topo.face(face).unwrap();
    let contribution = if sampled {
        let FaceSurface::Torus(torus) = stored.surface() else {
            panic!("not a torus face");
        };
        let sign = if stored.is_reversed() { -1.0 } else { 1.0 };
        integrate_torus_sampled(false, topo, face, torus, rule, sign)
    } else {
        integrate_face_impl(false, topo, face, rule)
    }
    .ok()?;
    Some((
        terms_of(
            &contribution,
            flux.get().unwrap_or(Vec3::new(0.0, 0.0, 0.0)),
        ),
        certificate.get().is_some(),
    ))
}

/// The largest error of a reading, each term against the face's area times
/// the lengths it is taken over.
fn error(read: &Terms, exact: &Terms, reach: f64, reversed: bool) -> f64 {
    let area = exact[0].abs();
    (0..17)
        .map(|i| {
            // The face's own sense leaves its area and centroid sums alone.
            let sign = if reversed && !matches!(i, 0 | 5..=7) {
                -1.0
            } else {
                1.0
            };
            (sign * read[i] - exact[i]).abs() / (area * reach.powi(POWERS[i] - 2))
        })
        .fold(0.0, f64::max)
}

/// Read one face both ways about `reference` and compare: the errors of the
/// reading and of the sampled outline (`None` where that refuses), whether the
/// boundary answered, and the error it may have.
fn compare(
    ring: &Ring,
    region: &Region,
    stored: &Storage,
    reference: Point3,
) -> (Option<f64>, Option<f64>, bool, f64) {
    let mut topo = Topology::new();
    let face = build(&mut topo, ring, region, stored);
    let from = reference - ring.surface.center();
    let mut exact = region.terms(ring, from);
    assert!(exact[0] > 0.0, "the fixture has no area");
    if stored.turned && region.loops.iter().any(Path::winds) {
        // A loop that closes is taken for its inside or its outside whichever
        // way it is stored; a band is what lies left of its rims.
        for (term, all) in exact.iter_mut().zip(whole(ring, from)) {
            *term = all - *term;
        }
    }
    let reach = ring.size() + from.length();
    let near = |read: &Terms| error(read, &exact, reach, stored.reversed);
    let new = read(&topo, face, reference, false);
    let old = read(&topo, face, reference, true);
    (
        new.as_ref().map(|(terms, _)| near(terms)),
        old.as_ref().map(|(terms, _)| near(terms)),
        new.is_some_and(|(_, boundary)| boundary),
        1e-9 + fixture_error(ring, region, stored, exact[0]),
    )
}

/// `SplitMix64`.
struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn within(&mut self, low: f64, high: f64) -> f64 {
        (high - low).mul_add(self.next(), low)
    }

    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    fn below(&mut self, count: usize) -> usize {
        ((self.next() * count as f64) as usize).min(count - 1)
    }

    fn sign(&mut self) -> f64 {
        if self.next() < 0.5 { -1.0 } else { 1.0 }
    }

    fn direction(&mut self) -> Vec3 {
        loop {
            let v = Vec3::new(
                self.within(-1.0, 1.0),
                self.within(-1.0, 1.0),
                self.within(-1.0, 1.0),
            );
            if v.length() > 0.1 {
                return v.normalize().unwrap();
            }
        }
    }

    /// An oval with a few higher terms that leave it simple.
    fn blob(&mut self, middle: (f64, f64), size: (f64, f64)) -> Path {
        let mut path = Path::oval(middle, size);
        for k in 2..=3 {
            let share = 0.12 / f64::from(k);
            for (wave, size) in [(&mut path.u, size.0), (&mut path.v, size.1)] {
                let (a, b) = (self.within(-share, share), self.within(-share, share));
                wave.terms.push((f64::from(k), a * size, b * size));
            }
        }
        path
    }

    /// Rims either side of a line that winds `(along, round)`, `half` apart
    /// from it, waving by up to `wave` and folding back over the angle they
    /// wind where `fold` passes one. The material lies between them.
    fn band(&mut self, winding: (f64, f64), half: f64, wave: f64, fold: f64) -> [Path; 2] {
        let base = (self.within(-PI, PI), self.within(-PI, PI));
        let mut rim = |side: f64| {
            let k = 1.0 + self.below(3) as f64;
            let phase = self.within(0.0, TAU);
            let (s, c) = phase.sin_cos();
            let across = Wave {
                base: 0.0,
                turns: 0.0,
                terms: vec![(k, wave * c, wave * s)],
            };
            let (s2, c2) = (2.0 * phase).sin_cos();
            // A meander: its steep middles lean back as `fold` passes one.
            let bend = fold / (2.0 * k);
            let along = Wave {
                base: 0.0,
                turns: 1.0,
                terms: vec![(2.0 * k, -(bend * s2), bend * c2)],
            };
            let place = |base: f64, turns: f64, shift: f64, across_share: f64| {
                let mut terms = Vec::new();
                for &(k, a, b) in &along.terms {
                    terms.push((k, turns * a, turns * b));
                }
                for &(k, a, b) in &across.terms {
                    terms.push((k, across_share * a, across_share * b));
                }
                Wave {
                    base: base + shift,
                    turns,
                    terms,
                }
            };
            // Columns run round the tube unless the band winds that alone.
            let (u, v) = if winding.0 == 0.0 {
                (
                    place(base.0, 0.0, side * half, 1.0),
                    place(base.1, winding.1, 0.0, 0.0),
                )
            } else {
                (
                    place(base.0, winding.0, 0.0, 0.0),
                    place(base.1, winding.1, side * half, 1.0),
                )
            };
            Path { u, v }
        };
        // The left of `+u` is above it; the left of `+v` is before it.
        let lower = if winding.0 == 0.0 {
            winding.1
        } else {
            -winding.0
        };
        let (first, second) = (rim(lower), rim(-lower));
        [first, second.backwards()]
    }
}

struct Case {
    kind: &'static str,
    ring: Ring,
    region: Region,
    stored: Storage,
    reference: Point3,
}

/// Whether two ovals' boxes keep `gap` clear of each other on the torus.
fn apart(a: ((f64, f64), (f64, f64)), b: ((f64, f64), (f64, f64)), gap: f64) -> bool {
    let turn = |x: f64| ((x + PI).rem_euclid(TAU) - PI).abs();
    turn(a.0.0 - b.0.0) > 1.2 * (a.1.0 + b.1.0) + gap
        || turn(a.0.1 - b.0.1) > 1.2 * (a.1.1 + b.1.1) + gap
}

#[allow(clippy::too_many_lines)]
fn random_case(seed: u64) -> Case {
    let mut random = Random(seed);
    let scale = 10_f64.powf(random.within(-2.0, 2.0));
    // The ring's radius from 1.0000005 to 100 times the tube's.
    let ratio = match random.below(3) {
        0 => (1.0 + 10_f64.powf(random.within(-6.3, 0.0))).recip(),
        _ => 10_f64.powf(random.within(-2.0, -0.05)),
    };
    let far = [0.0, 0.0, 1.0, 1e3, 1e5][random.below(5)];
    let axis = random.direction();
    let ring = Ring::new(
        ORIGIN + random.direction() * (far * scale),
        axis,
        scale,
        ratio * scale,
    );
    let round = random.sign();
    let (kind, region) = match random.below(9) {
        8 => {
            // Loops that take about half of the ring, as what they leave does.
            let long = random.within(2.3, 2.7);
            // Half of them about the tube's top or bottom and leaning so far
            // that the second harmonic of the tube's angle drops out as well:
            // what they leave then has their volume about the centre too.
            let twin = random.next() < 0.5;
            let mut middle = (random.within(-PI, PI), random.within(-PI, PI));
            if twin {
                let aside = random.sign() * 10_f64.powf(random.within(-5.0, -1.0));
                middle.1 = random.sign() * (0.5 * PI + aside);
            }
            // Half the second root of the first Bessel function.
            let lean = |round: f64| {
                if twin {
                    (3.507_793_33_f64.powi(2) - round * round).sqrt()
                } else {
                    0.0
                }
            };
            // The share of the ring an oval `round` high takes.
            let share = |round: f64| {
                let step = PI / 64.0;
                let height = round.hypot(lean(round));
                (0..64).fold(0.0, |sum, i| {
                    let (s, c) = (step * (f64::from(i) + 0.5) - 0.5 * PI).sin_cos();
                    let rho = ratio.mul_add(height.mul_add(s, middle.1).cos(), 1.0);
                    sum + step * 2.0 * long * round * c * c * rho / (TAU * TAU)
                })
            };
            let off = random.sign() * 10_f64.powf(random.within(-7.0, -1.3));
            let mut round = TAU / long;
            for _ in 0..30 {
                round *= (0.5 + off) / share(round);
            }
            let mut path = Path::oval(middle, (long, round));
            path.v.terms.push((1.0, lean(round), 0.0));
            let hole = random.next() < 0.5;
            (
                "half the ring",
                Region {
                    seamed: hole,
                    loops: vec![if hole { path.backwards() } else { path }],
                },
            )
        }
        0 => {
            let middle = (random.within(-PI, PI), random.within(-PI, PI));
            let size = [
                10_f64.powf(random.within(-3.0, 0.1)),
                10_f64.powf(random.within(-3.0, 0.1)),
            ];
            let outer = random.blob(middle, (size[0], size[1]));
            let mut loops = vec![outer];
            for side in [-1.0, 1.0] {
                if random.next() < 0.4 {
                    let at = (middle.0 + side * 0.4 * size[0], middle.1);
                    let hole = random.blob(at, (0.2 * size[0], 0.3 * size[1]));
                    loops.push(hole.backwards());
                }
            }
            (
                "disc",
                Region {
                    seamed: false,
                    loops,
                },
            )
        }
        1 => {
            let mut discs: Vec<((f64, f64), (f64, f64))> = Vec::new();
            let count = 1 + random.below(5);
            for _ in 0..40 {
                let disc = (
                    (random.within(-PI, PI), random.within(-PI, PI)),
                    (random.within(0.02, 0.9), random.within(0.02, 0.9)),
                );
                if discs.len() < count && discs.iter().all(|&other| apart(disc, other, 0.02)) {
                    discs.push(disc);
                }
            }
            let loops = discs
                .iter()
                .map(|&(middle, size)| random.blob(middle, size).backwards())
                .collect();
            (
                "ring less discs",
                Region {
                    seamed: true,
                    loops,
                },
            )
        }
        2 => {
            // A long thin patch leaning across both angles.
            let (long, thin) = (
                random.within(0.1, 2.5),
                10_f64.powf(random.within(-6.0, -1.0)),
            );
            let lean = random.within(-1.5, 1.5);
            let mut path = Path::oval(
                (random.within(-PI, PI), random.within(-PI, PI)),
                (long, thin),
            );
            path.v.terms.push((1.0, lean * long, 0.0));
            let hole = random.next() < 0.5;
            (
                "sliver",
                Region {
                    seamed: hole,
                    loops: vec![if hole { path.backwards() } else { path }],
                },
            )
        }
        which => {
            let (kind, winding) = match which {
                3 => ("ring band", (round, 0.0)),
                4 => ("tube band", (0.0, round)),
                5 => (
                    "thin band",
                    [(round, 0.0), (0.0, round), (round, random.sign())][random.below(3)],
                ),
                6 => (
                    "folded band",
                    if random.next() < 0.5 {
                        (round, 0.0)
                    } else {
                        (0.0, round)
                    },
                ),
                _ => ("oblique band", (round, random.sign())),
            };
            let half = if which == 5 {
                10_f64.powf(random.within(-6.0, -1.0))
            } else {
                random.within(0.1, 2.6)
            };
            let wave = random.within(0.0, 0.45) * half.min(PI - half);
            let fold = if which == 6 {
                random.within(1.0, 1.6)
            } else {
                random.within(0.0, 0.8)
            };
            let rims = random.band(winding, half, wave, fold);
            let mut loops = rims.to_vec();
            if random.next() < 0.4 {
                let size = 0.3 * (half - wave);
                let at = if winding.0 == 0.0 {
                    (
                        loops[0].u.base
                            + half
                                * if loops[0].u.base > loops[1].u.base {
                                    -1.0
                                } else {
                                    1.0
                                },
                        random.within(-PI, PI),
                    )
                } else {
                    let u = random.within(-PI, PI);
                    let shear = winding.1 / winding.0;
                    let middle = f64::midpoint(loops[0].v.base, loops[1].v.base);
                    (u, shear.mul_add(u - loops[0].u.base, middle))
                };
                loops.push(random.blob(at, (0.6 * size, 0.6 * size)).backwards());
            }
            (
                kind,
                Region {
                    seamed: false,
                    loops,
                },
            )
        }
    };
    let stored = Storage {
        edges: [1, 1, 2, 3, 4][random.below(5)],
        start: random.within(0.0, TAU),
        against: random.next() < 0.5,
        reversed: random.next() < 0.5,
        seams: (random.within(-PI, PI), random.within(-PI, PI)),
        spans: 384,
        cubic: random.next() < 0.5,
        uneven: random.next() < 0.3,
        turned: random.next() < 0.3,
    };
    let reference = [
        ring.surface.center(),
        ORIGIN,
        ring.point(random.within(-PI, PI), 0.0),
        ring.surface.center() + random.direction() * (30.0 * scale),
        ring.surface.center() + random.direction() * (1e3 * scale),
    ][random.below(5)];
    Case {
        kind,
        ring,
        region,
        stored,
        reference,
    }
}

/// Seeded faces of every kind: whatever the reading says is no farther off
/// than the sampled outline's, and to rounding where the boundary answers.
/// `TORUS_SWEEP` sets how many (the committed count is a compact check) and
/// `TORUS_SWEEP_FROM` the first seed.
#[test]
fn seeded_faces_read_no_worse_than_their_outline() {
    let number = |name: &str| std::env::var(name).ok().and_then(|v| v.parse::<u64>().ok());
    let (count, first) = (
        number("TORUS_SWEEP").unwrap_or(48),
        number("TORUS_SWEEP_FROM").unwrap_or(0),
    );
    let mut tally: std::collections::BTreeMap<&str, [f64; 7]> = std::collections::BTreeMap::new();
    let mut failures = Vec::new();
    for seed in first..first + count {
        let case = random_case(seed);
        let (new, old, boundary, allowed) =
            compare(&case.ring, &case.region, &case.stored, case.reference);
        let row = tally.entry(case.kind).or_default();
        row[0] += 1.0;
        row[1] += f64::from(u8::from(boundary));
        row[2] += f64::from(u8::from(new.is_none()));
        row[3] += f64::from(u8::from(old.is_none()));
        if boundary {
            row[4] = row[4].max(new.unwrap_or(0.0));
        }
        if let Some(old) = old {
            row[5] = row[5].max(old);
        }
        let limit = if boundary { allowed } else { f64::INFINITY };
        let worse = match (new, old) {
            (Some(new), Some(old)) => new > old.max(allowed),
            (None, old) => old.is_some(),
            (Some(new), None) => new > allowed,
        };
        if worse || new.is_some_and(|new| new > limit) {
            failures.push(format!("{seed} {}: {new:?} against {old:?}", case.kind));
        } else if !boundary {
            row[6] += 1.0;
            if number("TORUS_SWEEP").is_some() {
                eprintln!("{seed} {} not on its boundary: {new:?}", case.kind);
            }
        }
    }
    for (kind, row) in &tally {
        eprintln!(
            "{kind:16} faces {:5} boundary {:5} refused {:4} (outline {:4}) worst {:.1e} (outline {:.1e})",
            row[0], row[1], row[2], row[3], row[4], row[5]
        );
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// A ring off the origin, leaning, for the named cases.
fn sample_ring() -> Ring {
    Ring::new(
        Point3::new(3.0, -7.0, 2.0),
        Vec3::new(0.3, -0.5, 0.8),
        4.9925,
        1.1989,
    )
}

fn waved(mut path: Path, k: f64, (a, b): (f64, f64)) -> Path {
    path.u.terms.push((k, 0.0, a));
    path.v.terms.push((k, b, 0.0));
    path
}

/// The boundary reading of a face, held to its region's terms.
fn assert_exact(ring: &Ring, region: &Region, stored: &Storage, what: &str) {
    for reference in [
        ring.surface.center(),
        ORIGIN,
        ring.surface.center() + Vec3::new(20.0, -31.0, 7.0) * ring.size(),
    ] {
        let (new, _, boundary, allowed) = compare(ring, region, stored, reference);
        assert!(boundary, "{what}: not read on its boundary");
        let new = new.unwrap();
        assert!(new <= allowed.min(3e-9), "{what}: {new:e} off");
    }
}

fn seamed(loops: Vec<Path>) -> Region {
    Region {
        seamed: true,
        loops,
    }
}

fn plain(loops: Vec<Path>) -> Region {
    Region {
        seamed: false,
        loops,
    }
}

/// The patch `path` runs round and the ring it leaves, wherever the patch
/// lies on the chart, wherever its loop starts and however many edges it is
/// in.
#[test]
fn a_patch_and_the_ring_it_leaves() {
    let ring = sample_ring();
    let shapes = [
        ((0.4, 0.9), (0.5, 0.7)),
        // Across the ring's seam, the tube's, and both.
        ((PI, 0.9), (0.6, 0.4)),
        ((1.0, PI), (0.3, 1.1)),
        ((-PI, PI), (0.9, 1.3)),
        // More than half way round the tube.
        ((2.0, -0.4), (0.8, 2.2)),
    ];
    for (which, (middle, size)) in shapes.into_iter().enumerate() {
        let patch = waved(Path::oval(middle, size), 2.0, (0.08, -0.06));
        for (edges, start) in [(1, 0.0), (1, 2.1), (3, 0.7), (7, 4.0)] {
            let stored = Storage {
                edges,
                start,
                against: which % 2 == 1,
                reversed: edges == 3,
                seams: (0.2, -1.0),
                ..Storage::default()
            };
            let what = format!("patch {which} in {edges} from {start}");
            assert_exact(&ring, &plain(vec![patch.clone()]), &stored, &what);
            let left = seamed(vec![patch.backwards()]);
            assert_exact(&ring, &left, &stored, &format!("ring less {what}"));
        }
    }
}

#[test]
fn a_ring_less_several_patches() {
    let ring = sample_ring();
    let holes = [
        ((0.0, 0.0), (0.4, 0.5)),
        ((1.5, PI), (0.5, 0.9)),
        ((PI, -0.2), (0.7, 0.6)),
        ((-1.4, 1.5), (0.2, 0.1)),
    ]
    .map(|(middle, size)| waved(Path::oval(middle, size), 3.0, (0.02, 0.03)).backwards());
    for reversed in [false, true] {
        let stored = Storage {
            edges: 2,
            reversed,
            seams: (0.7, 2.4),
            ..Storage::default()
        };
        assert_exact(&ring, &seamed(holes.to_vec()), &stored, "four patches");
    }
}

/// Rims `at -+ half` along the angle across `(along, round)`, waving, the
/// first folding back over the angle it winds.
fn rims((along, round): (f64, f64), at: f64, half: f64, fold: f64) -> [Path; 2] {
    let rim = |side: f64, wave: f64, fold: f64| {
        let line = |turns: f64| Wave {
            base: 0.3,
            turns,
            terms: vec![(4.0, 0.0, turns * fold / 4.0)],
        };
        let across = |turns: f64| Wave {
            base: at + side * half,
            turns,
            terms: vec![(2.0, wave, 0.0), (4.0, 0.0, turns * fold / 4.0)],
        };
        if along == 0.0 {
            Path {
                u: across(0.0),
                v: line(round),
            }
        } else {
            Path {
                u: line(along),
                v: across(round),
            }
        }
    };
    // The left of `+u` is above it, the left of `+v` before it.
    let first = if along == 0.0 { round } else { -along };
    [
        rim(first, 0.3 * half, fold),
        rim(-first, -0.2 * half, 0.4).backwards(),
    ]
}

#[test]
fn bands_round_the_ring_the_tube_and_both() {
    let ring = sample_ring();
    for winding in [
        (1.0, 0.0),
        (-1.0, 0.0),
        (0.0, 1.0),
        (0.0, -1.0),
        (1.0, 1.0),
        (1.0, -1.0),
    ] {
        for (at, half, fold) in [(0.4, 0.8, 0.5), (3.0, 2.2, 0.0), (-2.0, 0.9, 1.4)] {
            let what = format!("band {winding:?} at {at}, fold {fold}");
            let band = rims(winding, at, half, fold);
            let stored = Storage {
                edges: 2,
                start: 1.1,
                reversed: fold > 1.0,
                ..Storage::default()
            };
            assert_exact(&ring, &plain(band.to_vec()), &stored, &what);
            // A window in it, in the middle between its rims.
            let shear = if winding.0 == 0.0 {
                0.0
            } else {
                winding.1 / winding.0
            };
            let middle = if winding.0 == 0.0 {
                (at, 1.9)
            } else {
                (1.9, shear.mul_add(1.9 - 0.3, at))
            };
            let window = Path::oval(middle, (0.2 * half, 0.15 * half)).backwards();
            let mut holed = band.to_vec();
            holed.push(window);
            assert_exact(&ring, &plain(holed), &stored, &format!("holed {what}"));
            // What the band leaves of the ring, bounded by the same rims.
            let rest = |reference| {
                let from = reference - ring.surface.center();
                let (mine, all) = (plain(band.to_vec()).terms(&ring, from), whole(&ring, from));
                let mut topo = Topology::new();
                let turned: Vec<_> = band.iter().map(Path::backwards).collect();
                let face = build(&mut topo, &ring, &plain(turned), &Storage::default());
                let (read, boundary) = read(&topo, face, reference, false).unwrap();
                assert!(boundary, "rest of {what}");
                let exact: Terms = std::array::from_fn(|i| all[i] - mine[i]);
                error(&read, &exact, ring.size() + from.length(), false)
            };
            assert!(rest(ORIGIN) < 1e-9, "rest of {what}");
        }
    }
}

/// Scales, distances from the origin, and references near and far.
#[test]
fn sizes_and_places() {
    for scale in [1e-2, 1.0, 1e2] {
        for away in [0.0, 1e5] {
            let ring = Ring::new(
                ORIGIN + Vec3::new(0.6, -0.64, 0.48) * (away * scale),
                Vec3::new(-0.2, 0.9, 0.4),
                2.0 * scale,
                0.7 * scale,
            );
            let stored = Storage {
                edges: 3,
                ..Storage::default()
            };
            let patch = waved(Path::oval((2.8, 3.0), (0.7, 1.2)), 2.0, (0.05, 0.1));
            assert_exact(&ring, &plain(vec![patch]), &stored, "patch");
            let band = rims((0.0, 1.0), 2.9, 0.5, 0.0);
            assert_exact(&ring, &plain(band.to_vec()), &stored, "band");
        }
    }
}

/// Patches and bands a hundred thousandth of the ring wide keep their digits:
/// the columns start beside them.
#[test]
fn slivers() {
    let ring = sample_ring();
    for thin in [1e-3, 1e-5] {
        let mut patch = Path::oval((0.8, 1.0), (1.4, thin));
        patch.v.terms.push((1.0, 0.9, 0.0));
        let from = ORIGIN - ring.surface.center();
        let regions = [
            plain(vec![patch.clone()]),
            seamed(vec![patch.backwards()]),
            plain(rims((1.0, 0.0), 3.1, thin, 0.0).to_vec()),
            plain(rims((0.0, 1.0), 3.1, thin, 0.0).to_vec()),
        ];
        for (which, region) in regions.iter().enumerate() {
            let mut topo = Topology::new();
            let stored = Storage {
                seams: (-1.0, -2.0),
                spans: 768,
                ..Storage::default()
            };
            let face = build(&mut topo, &ring, region, &stored);
            let (read, boundary) = read(&topo, face, ORIGIN, false).unwrap();
            let off = error(
                &read,
                &region.terms(&ring, from),
                ring.size() + from.length(),
                false,
            );
            assert!(boundary && off < 1e-9, "sliver {which}, {thin}: {off:e}");
        }
    }
}

/// A hundred edges take more outline than the sampled path may hold; it refuses
/// the face.
#[test]
fn a_boundary_past_the_point_budget() {
    let ring = sample_ring();
    let patch = waved(Path::oval((0.3, -2.0), (0.9, 1.0)), 2.0, (0.05, 0.1));
    let stored = Storage {
        edges: 100,
        ..Storage::default()
    };
    let region = plain(vec![patch]);
    let mut topo = Topology::new();
    let face = build(&mut topo, &ring, &region, &stored);
    assert!(check_trim_point_budget(&topo, topo.face(face).unwrap()).is_err());
    assert_exact(&ring, &region, &stored, "a hundred edges");
}

/// Edges that stop short of their vertices by a millionth of the tube: the
/// gaps are bridged straight, which is off by their square.
#[test]
fn edges_short_of_their_vertices() {
    let ring = sample_ring();
    let path = waved(Path::oval((0.3, -2.0), (0.9, 1.0)), 2.0, (0.05, 0.1));
    let mut topo = Topology::new();
    let vertices = [0.0, PI].map(|t| {
        let point = ring.surface.center() + ring.along(&path, t)[0];
        topo.add_vertex(Vertex::new(point, 1e-5))
    });
    let uses = [(0.0, [0, 1]), (PI, [1, 0])].map(|(t, [a, b])| {
        let curve = fitted(
            &ring,
            &path,
            (t + 1e-6, t + PI - 1e-6),
            192,
            &Storage::default(),
        );
        let edge = spline_edge(&mut topo, [vertices[a], vertices[b]], curve);
        OrientedEdge::new(edge, true)
    });
    let outer = topo.add_wire(Wire::new(uses.to_vec(), true).unwrap());
    let face = topo.add_face(Face::new(
        outer,
        vec![],
        FaceSurface::Torus(ring.surface.clone()),
    ));
    let from = ORIGIN - ring.surface.center();
    let (read, boundary) = read(&topo, face, ORIGIN, false).unwrap();
    let exact = plain(vec![path]).terms(&ring, from);
    let off = error(&read, &exact, ring.size() + from.length(), false);
    assert!(boundary && off < 1e-10, "{off:e}");
}

/// A band stored in one wire, its rims joined by a seam run both ways.
#[test]
fn a_band_slit_along_a_seam() {
    let ring = sample_ring();
    let [first, second] = rims((1.0, 0.0), 0.6, 0.9, 0.5);
    let mut topo = Topology::new();
    let ends = [&first, &second].map(|path| {
        let point = ring.surface.center() + ring.along(path, 0.0)[0];
        topo.add_vertex(Vertex::new(point, 1e-7))
    });
    let edges = [(&first, ends[0]), (&second, ends[1])].map(|(path, vertex)| {
        let curve = fitted(&ring, path, (0.0, TAU), 384, &Storage::default());
        spline_edge(&mut topo, [vertex, vertex], curve)
    });
    // Straight across the chart from one rim's start to the other's.
    let (from, to) = (first.at(0.0), second.at(0.0));
    let across = Path {
        u: Wave {
            base: from.0,
            turns: to.0 - from.0,
            terms: vec![],
        },
        v: Wave {
            base: from.1,
            turns: to.1 - from.1,
            terms: vec![],
        },
    };
    let curve = fitted(&ring, &across, (0.0, 1.0), 64, &Storage::default());
    let seam = spline_edge(&mut topo, ends, curve);
    let uses = [
        (edges[0], true),
        (seam, true),
        (edges[1], true),
        (seam, false),
    ]
    .map(|(edge, forward)| OrientedEdge::new(edge, forward));
    let outer = topo.add_wire(Wire::new(uses.to_vec(), true).unwrap());
    let face = topo.add_face(Face::new(
        outer,
        vec![],
        FaceSurface::Torus(ring.surface.clone()),
    ));
    let from = ORIGIN - ring.surface.center();
    let exact = plain(vec![first, second]).terms(&ring, from);
    let (read, boundary) = read(&topo, face, ORIGIN, false).unwrap();
    let off = error(&read, &exact, ring.size() + from.length(), false);
    assert!(boundary && off < 1e-9, "{off:e}");
}

/// A circle a doubly tangent plane cuts, turned `about` the axis, climbing
/// round the tube as it runs up its parameter.
fn villarceau(ring: &Ring, about: f64) -> Circle3D {
    let s = &ring.surface;
    let radial = s.x_axis() * about.cos() + s.y_axis() * about.sin();
    let along = s.y_axis() * about.cos() - s.x_axis() * about.sin();
    // The plane through the centre that leans on the tube.
    let (sin, cos) = (
        ring.minor() / ring.major(),
        (1.0 - (ring.minor() / ring.major()).powi(2)).sqrt(),
    );
    let up = along * cos + s.z_axis() * sin;
    Circle3D::with_axes(
        s.center() + radial * ring.minor(),
        radial.cross(up),
        ring.major(),
        radial,
        up,
    )
    .unwrap()
}

/// Between two Villarceau circles a turn `share` of a whole one apart lies
/// that share of the ring, whose terms about the centre are closed forms.
#[test]
fn a_band_between_villarceau_circles() {
    let ring = sample_ring();
    let share = 0.3;
    let mut topo = Topology::new();
    let mut rim = |about: f64, forward: bool| {
        let circle = villarceau(&ring, about);
        let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.4), 1e-7));
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.4, 0.4 + TAU)));
        let edge = topo.add_edge(edge);
        topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap())
    };
    let (outer, inner) = (rim(0.5 + share * TAU, true), rim(0.5, false));
    let face = topo.add_face(Face::new(
        outer,
        vec![inner],
        FaceSurface::Torus(ring.surface.clone()),
    ));
    let (read, boundary) = read(&topo, face, ring.surface.center(), false).unwrap();
    assert!(boundary);
    let area = 4.0 * PI * PI * ring.major() * ring.minor();
    let volume = 2.0 * PI * PI * ring.major() * ring.minor() * ring.minor();
    let covered = read[0] / area;
    // One side of the pair or the other, by which way the circles run.
    let share = if (covered - share).abs() < 0.1 {
        share
    } else {
        1.0 - share
    };
    assert!((covered - share).abs() < 1e-12, "{covered}");
    assert!((read[4] / volume - share).abs() < 1e-12, "{}", read[4]);
}

/// Every entry point that measures a face says the same, to the bit, except
/// the area reduction, which reads the boundary its own way.
#[test]
fn entry_points_agree() {
    let ring = sample_ring();
    let regions = [
        plain(vec![waved(
            Path::oval((0.4, 2.9), (0.5, 0.7)),
            2.0,
            (0.05, 0.0),
        )]),
        plain(rims((0.0, 1.0), 0.4, 0.8, 0.5).to_vec()),
        plain(rims((1.0, 0.0), 0.4, 0.8, 1.4).to_vec()),
        seamed(vec![Path::oval((0.4, 2.9), (0.5, 0.7)).backwards()]),
    ];
    let options = PropertiesOptions::default();
    let order = options.gauss_order;
    for (which, region) in regions.iter().enumerate() {
        let mut topo = Topology::new();
        let stored = Storage {
            edges: 2,
            ..Storage::default()
        };
        let face = build(&mut topo, &ring, region, &stored);
        let reference = Point3::new(1.0, 2.0, 3.0);
        let (terms, boundary) = read(&topo, face, reference, false).unwrap();
        assert!(boundary, "region {which}");
        let about = integrate_face_about(&topo, face, &options, reference).unwrap();
        assert_eq!(about.volume.to_bits(), terms[4].to_bits());
        assert_eq!(about.volume_product_yz.to_bits(), terms[16].to_bits());
        let area = integrate_face_area(&topo, face, order).unwrap();
        assert_eq!(area.to_bits(), terms[0].to_bits());
        let reduced = analytic_face_area(&topo, face, order).unwrap();
        assert!((reduced - area).abs() < 1e-9 * area, "region {which}");
        if let Some(band) = integrate_torus_band_face_about(&topo, face, order, reference).unwrap()
        {
            assert_eq!(band.volume.to_bits(), terms[4].to_bits());
        }
    }
}

/// Control: loops that cross, a hole outside its outline and a hole in a hole
/// add up to no region, so such a face keeps the reading (or the refusal) the
/// sampled path gives it.
#[test]
fn loops_that_bound_no_region_are_left_alone() {
    let ring = sample_ring();
    let hole = |middle, size| Path::oval(middle, size).backwards();
    let faces = [
        (
            "holes overlapping by a sliver",
            seamed(vec![
                hole((0.0, 0.0), (0.5, 0.5)),
                hole((0.9999, 0.0), (0.5, 0.5)),
            ]),
        ),
        (
            "a hole across the outline",
            plain(vec![
                Path::oval((0.0, 0.0), (1.0, 1.0)),
                hole((0.9995, 0.0), (0.001, 0.01)),
            ]),
        ),
        (
            "a small hole outside the outline",
            plain(vec![
                Path::oval((0.0, 0.0), (1.0, 1.0)),
                hole((2.0, 0.5), (0.01, 0.01)),
            ]),
        ),
        (
            "a small hole in a hole",
            seamed(vec![
                hole((0.0, 0.0), (1.0, 1.0)),
                hole((0.3, 0.2), (0.01, 0.01)),
            ]),
        ),
        (
            "a hole across a band's rim",
            plain({
                let mut loops = rims((0.0, 1.0), 0.0, 0.5, 0.0).to_vec();
                loops.push(hole((0.5, 0.3), (0.2, 0.01)));
                loops
            }),
        ),
    ];
    for (what, region) in faces {
        let mut topo = Topology::new();
        let stored = Storage {
            seams: (-2.0, -2.0),
            ..Storage::default()
        };
        let face = build(&mut topo, &ring, &region, &stored);
        let (new, old) = (
            read(&topo, face, ORIGIN, false),
            read(&topo, face, ORIGIN, true),
        );
        assert_eq!(new.is_some(), old.is_some(), "{what}");
        if let (Some((new, boundary)), Some((old, _))) = (new, old) {
            assert!(!boundary, "{what}");
            assert_eq!(new.map(f64::to_bits), old.map(f64::to_bits), "{what}");
        }
    }
}

/// A rational quadratic along a chart line from `from` to `to`, a parallel or
/// a meridian of the ring, in spans under a quarter turn.
fn chart_line(ring: &Ring, from: (f64, f64), to: (f64, f64)) -> NurbsCurve {
    let (du, dv) = (to.0 - from.0, to.1 - from.1);
    let count = 4;
    let half = 0.5 * (du + dv) / f64::from(count);
    let at = |i: f64| {
        let share = i / f64::from(2 * count);
        (share.mul_add(du, from.0), share.mul_add(dv, from.1))
    };
    let (mut points, mut weights, mut knots) = (Vec::new(), Vec::new(), vec![0.0; 3]);
    for i in 0..=2 * count {
        let (u, v) = at(f64::from(i));
        let on = ring.point(u, v);
        if i % 2 == 0 {
            points.push(on);
            weights.push(1.0);
            if i > 0 {
                knots.extend([f64::from(i); 2]);
            }
            continue;
        }
        // The corner of the tangents, out from the arc's own centre.
        let center = if dv == 0.0 {
            ring.surface.center() + ring.surface.z_axis() * (ring.minor() * v.sin())
        } else {
            ring.surface.center() + ring.place(u, 0.0).0 * ring.major()
        };
        points.push(center + (on - center) * half.cos().recip());
        weights.push(half.cos());
    }
    knots.push(f64::from(2 * count));
    NurbsCurve::new(2, knots, points, weights).unwrap()
}

/// A rectangle of the chart that takes half of the ring: what it leaves has
/// the same area and nearly its volume about the centre, and differs in its
/// vector area and moments. The wire's own way round is wrong in the second
/// face of each pair; both are the rectangle.
#[test]
fn a_rectangle_as_large_as_the_ring_it_leaves() {
    let ring = Ring::new(ORIGIN, Vec3::new(0.0, 0.0, 1.0), 3.0, 1.0);
    let place = |u: f64| {
        // The given corners stand on the world's axes.
        let s = &ring.surface;
        u - s.x_axis().y().atan2(s.x_axis().x())
    };
    let (u0, u1, v0, v1): (f64, f64, f64, f64) = (place(-2.125), place(2.125), -0.66, 4.04);
    let corners = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)];
    let reference = Point3::new(10.0, 0.0, 0.0);
    let mut exact = [0.0; 17];
    let nodes = gauss_legendre_points(20);
    for a in nodes {
        for b in nodes {
            let u = (u1 - u0).mul_add(0.5 * (a.x + 1.0), u0);
            let v = (v1 - v0).mul_add(0.5 * (b.x + 1.0), v0);
            let weight = 0.25 * a.w * b.w * (u1 - u0) * (v1 - v0);
            for (sum, term) in exact
                .iter_mut()
                .zip(densities(&ring, reference - ORIGIN, u, v))
            {
                *sum += weight * term;
            }
        }
    }
    assert!((exact[4] - 16.432_078_31).abs() < 1e-8, "{}", exact[4]);
    assert!((exact[1] - 3.959_366_50).abs() < 1e-8, "{}", exact[1]);
    for reversed in [false, true] {
        for backward in [false, true] {
            let mut topo = Topology::new();
            let vertices =
                corners.map(|(u, v)| topo.add_vertex(Vertex::new(ring.point(u, v), 1e-7)));
            let order: [usize; 4] = if backward { [0, 3, 2, 1] } else { [0, 1, 2, 3] };
            let uses = (0..4)
                .map(|i| {
                    let (a, b) = (order[i], order[(i + 1) % 4]);
                    let curve = chart_line(&ring, corners[a], corners[b]);
                    let edge = spline_edge(&mut topo, [vertices[a], vertices[b]], curve);
                    OrientedEdge::new(edge, true)
                })
                .collect();
            let outer = topo.add_wire(Wire::new(uses, true).unwrap());
            let mut face = Face::new(outer, vec![], FaceSurface::Torus(ring.surface.clone()));
            face.set_reversed(reversed);
            let face = topo.add_face(face);
            let (read, boundary) = read(&topo, face, reference, false).unwrap();
            let off = error(&read, &exact, 14.0, reversed);
            assert!(
                boundary && off < 1e-10,
                "backward {backward}, reversed {reversed}: {off:e}"
            );
        }
    }
}

/// A ring all but closed on its axis: a patch far from the axis, one round
/// the closed waist and what each leaves are read on their boundary. A
/// boundary that runs through the waist itself is left to the sampled path.
#[test]
fn a_ring_nearly_closed_on_its_axis() {
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let ring = Ring::new(ORIGIN, axis, 100.000_05, 100.0);
    let stored = Storage {
        cubic: true,
        uneven: true,
        ..Storage::default()
    };
    for (what, middle, size) in [
        ("away", (0.25, 0.35), (0.75, 0.7)),
        ("round the waist", (0.25, PI), (0.75, 0.7)),
    ] {
        let patch = Path::oval(middle, size);
        assert_exact(&ring, &plain(vec![patch.clone()]), &stored, what);
        assert_exact(&ring, &seamed(vec![patch.backwards()]), &stored, what);
    }
    let mut topo = Topology::new();
    let through = plain(vec![Path::oval((0.25, PI - 0.7), (0.75, 0.7))]);
    let closed = Ring::new(ORIGIN, axis, 100.0 * (1.0 + 1e-9), 100.0);
    let face = build(&mut topo, &closed, &through, &stored);
    let (new, old) = (
        read(&topo, face, ORIGIN, false),
        read(&topo, face, ORIGIN, true),
    );
    assert_eq!(new.is_some(), old.is_some());
    if let (Some((new, boundary)), Some((old, _))) = (new, old) {
        assert!(!boundary);
        assert_eq!(new.map(f64::to_bits), old.map(f64::to_bits));
    }
}

/// A loop through the waist of a ring all but closed on its axis, far out along
/// that axis: the coordinates that round do not turn a point about the axis, so
/// the loop is read on its boundary, on a coordinate axis and on one leaning a
/// little off it. Control: as far out across the axis the points at the waist
/// have no ring angle left, and the face is left to the sampled path.
#[test]
fn a_ring_nearly_closed_far_along_its_axis() {
    let patch = plain(vec![Path::oval((0.25, PI - 0.57), (0.75, 0.8))]);
    let stored = |spans, edges| Storage {
        edges,
        spans,
        ..Storage::default()
    };
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let ring = |away: Vec3, axis| Ring::new(ORIGIN + away, axis, 10.000_06, 10.0);
    for axis in [x, y, z, z + x * 6e-4 - y * 8e-4] {
        for far in [4e7, -8e7, 1.6e8] {
            let ring = ring(axis * far, axis);
            // The coarser loop's own fit is 1.1e-8 off.
            for (stored, limit) in [(stored(96, 1), 1e-9), (stored(40, 40), 2e-8)] {
                for reference in [ring.surface.center(), ORIGIN] {
                    let (new, _, boundary, allowed) = compare(&ring, &patch, &stored, reference);
                    let new = new.unwrap_or(f64::INFINITY);
                    assert!(
                        boundary && new <= allowed.min(limit),
                        "{axis:?}, {far:e} along: {new:e} off"
                    );
                }
            }
        }
    }
    for (axis, away) in [(x, y), (y, z), (z, x), (z, x + y), (x + y + z, x + y + z)] {
        let ring = ring(away * 1.6e8, axis);
        let (new, old, boundary, _) = compare(&ring, &patch, &stored(96, 1), ring.surface.center());
        assert!(!boundary, "{axis:?}, far along {away:?}");
        assert_eq!(new.map(f64::to_bits), old.map(f64::to_bits));
    }
}

/// A patch stored round the wrong way is still taken for the patch, as the
/// sampled path has it, and read on its boundary.
#[test]
fn a_patch_stored_backwards_stays_the_patch() {
    let ring = sample_ring();
    let patch = waved(Path::oval((0.4, 0.9), (0.5, 0.7)), 2.0, (0.08, -0.06));
    let mut topo = Topology::new();
    let turned = plain(vec![patch.backwards()]);
    let stored = Storage {
        edges: 2,
        ..Storage::default()
    };
    let face = build(&mut topo, &ring, &turned, &stored);
    let from = ORIGIN - ring.surface.center();
    let (read, boundary) = read(&topo, face, ORIGIN, false).unwrap();
    let exact = plain(vec![patch]).terms(&ring, from);
    let off = error(&read, &exact, ring.size() + from.length(), false);
    assert!(boundary && off < 1e-9, "{off:e}");
}

/// Control: a band between two parallels and one between two meridians have
/// no trim this path is for, and a face on a spindle torus no ring for it.
/// They keep the sampled reading to the bit, as does an explicit request for
/// refinement.
#[test]
fn other_faces_keep_the_sampled_reading() {
    let ring = sample_ring();
    let s = &ring.surface;
    let mut topo = Topology::new();
    let mut rim = |circle: Circle3D, forward: bool| {
        let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, TAU)));
        let edge = topo.add_edge(edge);
        topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap())
    };
    let parallel = |v: f64| {
        Circle3D::with_axes(
            s.center() + s.z_axis() * (ring.minor() * v.sin()),
            s.z_axis(),
            ring.minor().mul_add(v.cos(), ring.major()),
            s.x_axis(),
            s.y_axis(),
        )
        .unwrap()
    };
    let meridian = |u: f64| {
        let (normal, _) = ring.place(u, 0.0);
        Circle3D::with_axes(
            s.center() + normal * ring.major(),
            normal.cross(s.z_axis()),
            ring.minor(),
            normal,
            s.z_axis(),
        )
        .unwrap()
    };
    let bands = [
        [rim(parallel(0.3), true), rim(parallel(1.7), false)],
        [rim(meridian(1.7), true), rim(meridian(0.3), false)],
    ];
    let same = |topo: &Topology, face: FaceId| {
        let (new, old) = (
            read(topo, face, ORIGIN, false).unwrap(),
            read(topo, face, ORIGIN, true).unwrap(),
        );
        assert!(!new.1);
        assert_eq!(new.0.map(f64::to_bits), old.0.map(f64::to_bits));
    };
    for [outer, inner] in bands {
        let face = topo.add_face(Face::new(
            outer,
            vec![inner],
            FaceSurface::Torus(ring.surface.clone()),
        ));
        same(&topo, face);
    }
    let spindle = Ring::new(ORIGIN, Vec3::new(0.0, 0.0, 1.0), 1.0, 1.5);
    let patch = plain(vec![Path::oval((0.4, 0.2), (0.3, 0.3))]);
    let face = build(&mut topo, &spindle, &patch, &Storage::default());
    same(&topo, face);

    let face = build(&mut topo, &ring, &patch, &Storage::default());
    let options = PropertiesOptions {
        adaptive_eps: 1e-7,
        ..PropertiesOptions::default()
    };
    let refined = integrate_face_about(&topo, face, &options, ORIGIN).unwrap();
    let plain = integrate_face_about(&topo, face, &PropertiesOptions::default(), ORIGIN).unwrap();
    assert_ne!(refined.area.to_bits(), plain.area.to_bits());
}
