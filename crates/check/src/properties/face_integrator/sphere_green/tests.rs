//! Boundary readings of sphere faces against an independent quadrature.
//!
//! Every face here is an intersection of caps `n·k ≥ h` (a hole is the
//! complement of a small cap), so slicing the sphere across any direction
//! cuts it in intervals known in closed form. `Scene::reference` integrates
//! over those slices, never along the boundary. The topology is built from
//! the same caps, with its edges cut, reversed and shifted at will.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::cast_precision_loss)]

use std::f64::consts::FRAC_PI_2;

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::quadrature::gauss_legendre_points;
use remus_topology::edge::Edge;
use remus_topology::face::FaceSurface;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::Wire;

use super::*;
use crate::properties::face_cache::FaceIntegralCache;
use crate::properties::face_integrator::{
    FaceContribution, integrate_face_area, integrate_face_fixed_about,
    integrate_face_fixed_flux_about, integrate_face_fixed_flux_with_boundary_about,
};

fn unit(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z).normalize().unwrap()
}

/// How the topology stores the arcs.
#[derive(Clone, Copy)]
struct Storage {
    /// Pieces each arc is cut into, at uneven places.
    cuts: usize,
    /// Cycle edges through descending trims, reversed uses and shifts of
    /// whole periods.
    mixed: bool,
    /// Turn of each circle's own frame about its axis.
    turn: f64,
    /// Fit each piece with a rational quadratic instead of a circle.
    rational: bool,
    /// Store each circle as an ellipse of equal axes.
    ellipse: bool,
    /// Lift the edges off the sphere by this part of its radius. They
    /// project onto the circles they came from.
    lift: f64,
}

const PLAIN: Storage = Storage {
    cuts: 1,
    mixed: false,
    turn: 0.0,
    rational: false,
    ellipse: false,
    lift: 0.0,
};

struct Scene {
    centre: Point3,
    radius: f64,
    frame: Vec3,
    caps: Vec<(Vec3, f64)>,
}

struct Piece {
    cap: usize,
    from: f64,
    to: f64,
}

impl Scene {
    fn unit(caps: Vec<(Vec3, f64)>) -> Self {
        Self {
            centre: Point3::new(0.0, 0.0, 0.0),
            radius: 1.0,
            frame: Vec3::new(0.0, 0.0, 1.0),
            caps,
        }
    }

    fn axes(k: Vec3) -> (Vec3, Vec3) {
        let other = if k.x().abs() < 0.6 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let u = k.cross(other).normalize().unwrap();
        (u, k.cross(u))
    }

    fn on(&self, cap: usize, angle: f64) -> Vec3 {
        let (k, h) = self.caps[cap];
        let (u, v) = Self::axes(k);
        k * h + (u * angle.cos() + v * angle.sin()) * ((1.0 - h) * (1.0 + h)).sqrt()
    }

    /// The stretches of each circle inside every other cap.
    fn pieces(&self) -> Vec<Piece> {
        let mut out = Vec::new();
        for (i, &(k, h)) in self.caps.iter().enumerate() {
            let (u, v) = Self::axes(k);
            let radial = ((1.0 - h) * (1.0 + h)).sqrt();
            let mut breaks = Vec::new();
            for (j, &(l, m)) in self.caps.iter().enumerate() {
                let (x, y) = (u.dot(l) * radial, v.dot(l) * radial);
                let cos = (m - h * k.dot(l)) / x.hypot(y);
                if i != j && cos.abs() < 1.0 {
                    let at = y.atan2(x);
                    breaks.extend([-1.0, 1.0].map(|s| (at + s * cos.acos()).rem_euclid(TAU)));
                }
            }
            let inside = |angle: f64| {
                let n = self.on(i, angle);
                self.caps
                    .iter()
                    .enumerate()
                    .all(|(j, &(l, m))| i == j || n.dot(l) > m)
            };
            breaks.sort_by(f64::total_cmp);
            if breaks.is_empty() {
                breaks.push(0.3);
            }
            let first = breaks[0];
            breaks.push(first + TAU);
            let mut run: Option<Piece> = None;
            for pair in breaks.windows(2) {
                if inside(0.5 * (pair[0] + pair[1])) {
                    match &mut run {
                        Some(run) => run.to = pair[1],
                        None => {
                            run = Some(Piece {
                                cap: i,
                                from: pair[0],
                                to: pair[1],
                            });
                        }
                    }
                } else {
                    out.extend(run.take());
                }
            }
            out.extend(run);
        }
        out
    }

    fn place(&self, n: Vec3) -> Point3 {
        self.centre + n * self.radius
    }

    fn edge(
        &self,
        topo: &mut Topology,
        ends: [VertexId; 2],
        piece: &Piece,
        storage: Storage,
        index: usize,
    ) -> OrientedEdge {
        let (k, h) = self.caps[piece.cap];
        let (u, v) = Self::axes(k);
        let (s, c) = storage.turn.sin_cos();
        let lifted = self.radius * (1.0 + storage.lift);
        let radial = lifted * ((1.0 - h) * (1.0 + h)).sqrt();
        let centre = self.centre + k * (h * lifted);
        let (from, to) = (piece.from - storage.turn, piece.to - storage.turn);
        if storage.rational {
            // One rational quadratic span, exact on the circle.
            let half = 0.5 * (to - from);
            let middle = self.on(piece.cap, 0.5 * (piece.from + piece.to));
            let pole = k * h + (middle - k * h) * half.cos().recip();
            let curve = NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                [
                    self.on(piece.cap, piece.from),
                    pole,
                    self.on(piece.cap, piece.to),
                ]
                .map(|n| self.centre + n * lifted)
                .to_vec(),
                vec![1.0, half.cos(), 1.0],
            )
            .unwrap();
            let mut edge = Edge::new(ends[0], ends[1], EdgeCurve::NurbsCurve(curve));
            edge.set_trim(Some((0.0, 1.0)));
            return OrientedEdge::new(topo.add_edge(edge), true);
        }
        let (u, v) = (u * c + v * s, v * c - u * s);
        let circle = |k, v| {
            if storage.ellipse {
                let curve = Ellipse3D::with_axes(centre, k, radial, radial, u, v);
                return EdgeCurve::Ellipse(curve.unwrap());
            }
            EdgeCurve::Circle(Circle3D::with_axes(centre, k, radial, u, v).unwrap())
        };
        let mode = if storage.mixed { index % 4 } else { 0 };
        let (ends, curve, trim, forward) = match mode {
            // The circle run backwards by a descending trim.
            1 => (ends, circle(-k, -v), (-from, -to), true),
            // A reversed use of an edge stored the other way.
            2 => ([ends[1], ends[0]], circle(-k, -v), (-to, -from), false),
            // Shifted by whole periods.
            3 => (ends, circle(k, v), (from - 3.0 * TAU, to - 3.0 * TAU), true),
            _ => (ends, circle(k, v), (from, to), true),
        };
        let mut edge = Edge::new(ends[0], ends[1], curve);
        edge.set_trim(Some(trim));
        OrientedEdge::new(topo.add_edge(edge), forward)
    }

    /// The closed wire of `chain`, each piece cut as `storage` asks.
    fn wire(&self, topo: &mut Topology, chain: Vec<Piece>, storage: Storage) -> WireId {
        let cut: Vec<Piece> = chain
            .into_iter()
            .flat_map(|p| {
                let at = move |i: usize| {
                    let t = i as f64 / storage.cuts as f64;
                    p.from + (p.to - p.from) * t * (1.0 + 0.3 * (1.0 - t))
                };
                (0..storage.cuts).map(move |i| Piece {
                    cap: p.cap,
                    from: at(i),
                    to: at(i + 1),
                })
            })
            .collect();
        let vertices: Vec<_> = cut
            .iter()
            .map(|p| topo.add_vertex(Vertex::new(self.place(self.on(p.cap, p.from)), 1e-7)))
            .collect();
        let edges = cut
            .iter()
            .enumerate()
            .map(|(i, p)| {
                let ends = [vertices[i], vertices[(i + 1) % vertices.len()]];
                self.edge(topo, ends, p, storage, i)
            })
            .collect();
        topo.add_wire(Wire::new(edges, true).unwrap())
    }

    /// The face with its material inside every cap, the loop that starts on
    /// cap `outer` as its outer wire.
    fn face(&self, storage: Storage, outer: usize, reversed: bool) -> (Topology, FaceId) {
        let mut topo = Topology::new();
        let mut left = self.pieces();
        let mut wires = Vec::new();
        while !left.is_empty() {
            let first = left
                .iter()
                .position(|p| wires.is_empty() && p.cap == outer)
                .unwrap_or(0);
            let mut chain = vec![left.remove(first)];
            loop {
                let end = self.on(chain[chain.len() - 1].cap, chain[chain.len() - 1].to);
                if (end - self.on(chain[0].cap, chain[0].from)).length() < 1e-9 {
                    break;
                }
                let next = left
                    .iter()
                    .position(|p| (self.on(p.cap, p.from) - end).length() < 1e-9)
                    .unwrap();
                chain.push(left.remove(next));
            }
            wires.push(self.wire(&mut topo, chain, storage));
        }
        let sphere = SphericalSurface::with_axis(self.centre, self.radius, self.frame).unwrap();
        let surface = FaceSurface::Sphere(sphere);
        let outer = wires.remove(0);
        let face = topo.add_face(if reversed {
            Face::new_reversed(outer, wires, surface)
        } else {
            Face::new(outer, wires, surface)
        });
        (topo, face)
    }

    /// Every term over slices across a skew direction: double-exponential
    /// quadrature between the heights where a slice changes its intervals,
    /// Gauss quadrature along each interval.
    fn reference(&self, about: Point3, reversed: bool) -> (FaceContribution, Vec3) {
        let axis = unit(0.31, -0.47, 0.82);
        let (e, f) = Self::axes(axis);
        let mut heights = vec![-1.0, 1.0];
        for (i, &(k, h)) in self.caps.iter().enumerate() {
            let along = k.dot(axis);
            let radial = ((1.0 - h) * (1.0 + h)).sqrt() * ((1.0 - along) * (1.0 + along)).sqrt();
            heights.extend([h * along - radial, h * along + radial]);
            for piece in self.pieces().iter().filter(|p| p.cap == i) {
                heights.push(self.on(i, piece.from).dot(axis));
            }
        }
        heights.sort_by(f64::total_cmp);
        let mut acc = Accumulator::default();
        for pair in heights.windows(2) {
            let half = 0.5 * (pair[1] - pair[0]);
            if half < 1e-13 {
                continue;
            }
            for i in -80..=80_i32 {
                let t = f64::from(i) * 0.05;
                let s = FRAC_PI_2 * t.sinh();
                let weight = 0.05 * FRAC_PI_2 * t.cosh() / s.cosh().powi(2) * half;
                let z = half.mul_add(1.0 + s.tanh(), pair[0]);
                let radial = ((1.0 - z) * (1.0 + z)).max(0.0).sqrt();
                if weight < 1e-22 || radial < 1e-300 {
                    continue;
                }
                let at = |angle: f64| axis * z + (e * angle.cos() + f * angle.sin()) * radial;
                let mut breaks = vec![0.0, TAU];
                for &(k, h) in &self.caps {
                    let (x, y) = (e.dot(k) * radial, f.dot(k) * radial);
                    let cos = (h - z * axis.dot(k)) / x.hypot(y);
                    if cos.abs() < 1.0 {
                        let from = y.atan2(x);
                        breaks.extend([-1.0, 1.0].map(|s| (from + s * cos.acos()).rem_euclid(TAU)));
                    }
                }
                breaks.sort_by(f64::total_cmp);
                for span in breaks.windows(2) {
                    let half = 0.5 * (span[1] - span[0]);
                    let middle = at(span[0] + half);
                    if !self.caps.iter().all(|&(k, h)| middle.dot(k) > h) {
                        continue;
                    }
                    for g in gauss_legendre_points(20) {
                        let n = at(half.mul_add(g.x + 1.0, span[0]));
                        acc.add_normal_sample::<false>(
                            self.place(n),
                            n,
                            1.0,
                            weight * half * g.w * self.radius * self.radius,
                            about,
                        );
                    }
                }
            }
        }
        let sign = if reversed { -1.0 } else { 1.0 };
        let flux = acc.flux(sign);
        (acc.finish(sign), flux)
    }
}

/// The boundary reading, taken directly: `None` when it declines.
fn green(topo: &Topology, face: FaceId, about: Point3) -> Option<FaceContribution> {
    let data = topo.face(face).unwrap();
    let FaceSurface::Sphere(sphere) = data.surface() else {
        unreachable!()
    };
    let sign = if data.is_reversed() { -1.0 } else { 1.0 };
    let framed = super::super::sphere_polar_frame(topo, data, sphere).unwrap();
    let rule = IntegrationRule {
        order: 5,
        adaptive: None,
        knots: None,
        reference: about,
        moments: MomentRequest::Full,
        ruled_guard: false,
        flux: None,
        cone_apex: None,
        boundary: None,
    };
    let frame = framed.as_ref().unwrap_or(sphere);
    integrate(topo, face, sphere, frame, rule, sign, false).map(|reading| reading.contribution)
}

/// Largest error of `got`, each term in units of its own power of the
/// length `scale`.
fn worst(got: &FaceContribution, expected: &FaceContribution, scale: f64) -> f64 {
    let terms = |c: &FaceContribution| {
        [
            (c.area, 2),
            (c.volume, 3),
            (c.centroid_x, 3),
            (c.centroid_y, 3),
            (c.centroid_z, 3),
            (c.volume_moment_x, 4),
            (c.volume_moment_y, 4),
            (c.volume_moment_z, 4),
            (c.volume_second_x, 5),
            (c.volume_second_y, 5),
            (c.volume_second_z, 5),
            (c.volume_product_xy, 5),
            (c.volume_product_xz, 5),
            (c.volume_product_yz, 5),
        ]
    };
    terms(got)
        .iter()
        .zip(terms(expected))
        .map(|(a, b)| (a.0 - b.0).abs() / scale.powi(a.1))
        .fold(0.0, |m, x| if x > m || x.is_nan() { x } else { m })
}

fn check(scene: &Scene, storage: Storage, outer: usize, reversed: bool, about: Point3, tol: f64) {
    let (topo, face) = scene.face(storage, outer, reversed);
    let (expected, flux) = scene.reference(about, reversed);
    let scale = scene.radius + (scene.centre - about).length();
    let got = green(&topo, face, about).expect("read on its boundary");
    let error = worst(&got, &expected, scale);
    assert!(error < tol, "{error:e}: {got:?} against {expected:?}");
    // The public readings, whatever path they take.
    let public = integrate_face_fixed_about(&topo, face, 8, about).unwrap();
    assert!(worst(&public, &expected, scale) < tol, "{public:?}");
    let area = integrate_face_area(&topo, face, 5).unwrap();
    assert!((area - expected.area).abs() < tol * scene.radius.powi(2));
    let (_, vector) = integrate_face_fixed_flux_about(&topo, face, 5, about).unwrap();
    assert!((vector.unwrap() - flux).length() < tol * scene.radius.powi(2));
}

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// A ball cut by a box corner region: six oblique caps round one patch.
fn hexagon() -> Vec<(Vec3, f64)> {
    (0..6)
        .map(|i| {
            let a = f64::from(i) * TAU / 6.0 + 0.2;
            (
                unit(a.cos(), a.sin(), 0.35),
                [-0.2, -0.1, -0.25, -0.15, -0.05, -0.22][i as usize],
            )
        })
        .collect()
}

/// `count` disjoint holes spread over the sphere, of angular radius `rho`.
fn holes(count: usize, rho: f64) -> Vec<(Vec3, f64)> {
    let golden = std::f64::consts::PI * (3.0 - 5.0f64.sqrt());
    (0..count)
        .map(|i| {
            let z = 1.0 - (2 * i + 1) as f64 / count as f64;
            let r = (1.0 - z * z).sqrt();
            let a = golden * i as f64 + 0.1;
            (-unit(r * a.cos(), r * a.sin(), z), -rho.cos())
        })
        .collect()
}

#[test]
fn a_polygon_of_circles_is_read_exactly_however_it_is_stored() {
    let scene = Scene::unit(hexagon());
    let about = Point3::new(0.3, -0.2, 0.7);
    for cuts in [1, 2, 7] {
        for mixed in [false, true] {
            for turn in [0.0, 2.5, -40.0] {
                let storage = Storage {
                    cuts,
                    mixed,
                    turn,
                    ..PLAIN
                };
                check(&scene, storage, 0, mixed, about, 1e-12);
            }
        }
    }
}

#[test]
fn the_stored_frame_of_the_sphere_does_not_matter() {
    for frame in [
        Vec3::new(1.0, 0.0, 0.0),
        unit(0.1, -0.9, 0.2),
        unit(0.35, 0.4, 0.8),
        Vec3::new(0.0, 0.0, -1.0),
    ] {
        let mut scene = Scene::unit(hexagon());
        scene.frame = frame;
        check(&scene, PLAIN, 0, false, ORIGIN, 1e-12);
    }
}

#[test]
fn scales_and_placements() {
    for radius in [1e-3, 1.0, 1e3] {
        for far in [0.0, 1e2, 1e6] {
            let mut scene = Scene::unit(hexagon());
            scene.radius = radius;
            scene.centre = Point3::new(far, -0.7 * far, 0.2 * far);
            let about = scene.centre + Vec3::new(0.2, 0.1, -0.4) * radius;
            let tol = 1e-11 + 64.0 * f64::EPSILON * far / radius;
            check(&scene, PLAIN, 0, false, about, tol);
        }
    }
}

#[test]
fn many_holes_and_nearly_the_whole_sphere() {
    // Some holes hold a pole of the stored frame, and both poles can lie on
    // the face. No hole is special: each serves as the outer wire.
    for (count, rho) in [(2, 0.3), (3, 0.01), (7, 0.4), (40, 0.12), (120, 0.05)] {
        let scene = Scene::unit(holes(count, rho));
        for outer in [0, count - 1] {
            // The slices of many small holes resolve no better.
            check(&scene, PLAIN, outer, false, ORIGIN, 1e-10);
        }
        let area: f64 = TAU * 2.0 - count as f64 * TAU * 2.0 * (0.5 * rho).sin().powi(2);
        let (topo, face) = scene.face(PLAIN, 0, false);
        let got = integrate_face_area(&topo, face, 5).unwrap();
        assert!((got - area).abs() < 1e-12, "{got} against {area}");
    }
}

#[test]
fn a_polygon_with_holes_one_of_them_at_a_pole() {
    let mut caps = hexagon();
    caps.push((Vec3::new(0.0, 0.0, -1.0), -0.99));
    caps.push((-unit(0.4, 0.1, 0.9), -0.995));
    let scene = Scene::unit(caps);
    let mixed = Storage {
        cuts: 6,
        mixed: true,
        ..PLAIN
    };
    check(&scene, PLAIN, 0, false, ORIGIN, 1e-12);
    check(&scene, mixed, 0, true, Point3::new(1.0, 2.0, 3.0), 1e-12);
}

#[test]
fn slivers_and_edges_beside_a_pole() {
    for width in [1e-1, 1e-3, 1e-5] {
        // A lune-like sliver between two great circles, cut at both ends, one
        // side passing `width` from the pole of the stored frame.
        let caps = vec![
            (Vec3::new(1.0, 0.0, 0.0), width),
            (unit(-1.0, 0.0, 0.0), -3.0 * width),
            (unit(0.0, 1.0, 0.1), -0.6),
            (unit(0.0, -1.0, 0.1), -0.7),
            (unit(0.0, 0.1, 1.0), 0.1),
        ];
        check(&Scene::unit(caps), PLAIN, 0, false, ORIGIN, 1e-12);
    }
}

#[test]
fn two_loops_nearly_touching() {
    for gap in [1e-3, 1e-7, 1e-9] {
        let (a, b) = (0.4_f64, 0.3_f64);
        let far = a + b + gap;
        let mut caps = hexagon();
        caps.push((Vec3::new(0.0, 0.0, -1.0), -(0.2f64).cos()));
        caps.push((
            -unit((0.35 + gap).sin(), 0.0, (0.35 + gap).cos()),
            -(0.15f64).cos(),
        ));
        check(&Scene::unit(caps), PLAIN, 0, false, ORIGIN, 1e-11);
        let caps = vec![
            (Vec3::new(0.0, 0.0, -1.0), -a.cos()),
            (-unit(far.sin(), 0.0, far.cos()), -b.cos()),
        ];
        check(&Scene::unit(caps), PLAIN, 0, false, ORIGIN, 1e-11);
    }
}

#[test]
fn arcs_a_tenth_of_a_micron_long() {
    // Shave a corner of the polygon by a circle that leaves it 1e-7 long.
    let base = Scene::unit(hexagon());
    let corner = base
        .pieces()
        .iter()
        .map(|p| base.on(p.cap, p.from))
        .next()
        .unwrap();
    let inward = (Vec3::new(0.0, 0.0, 1.0) - corner).normalize().unwrap();
    let mut caps = hexagon();
    caps.push((inward, inward.dot(corner) + 1e-7));
    check(&Scene::unit(caps), PLAIN, 0, false, ORIGIN, 1e-11);
}

#[test]
fn the_ball_of_a_stack_the_boolean_refuses() {
    // Conformance case stacked-boxes-bba3e7656fea6d34: outside the stack the
    // ball shows below z = 3 beyond x = 3, and above it beyond y = 5. The two
    // parts join across z = 3 where x > 3 and y > 5.
    let centre = Point3::new(
        2.460_009_353_918_383,
        4.818_208_825_822_005,
        1.921_172_194_931_804,
    );
    let radius = 1.576_964_135_583_513_8;
    let (x, y, z) = (
        unit(1.0, 0.0, 0.0),
        unit(0.0, 1.0, 0.0),
        unit(0.0, 0.0, 1.0),
    );
    let [hx, hy, hz] = [3.0 - centre.x(), 5.0 - centre.y(), 3.0 - centre.z()].map(|h| h / radius);
    let part = |caps| Scene {
        centre,
        radius,
        frame: z,
        caps,
    };
    let below = part(vec![(x, hx), (-z, -hz)]);
    let above = part(vec![(y, hy), (z, hz)]);
    let piece = |scene: &Scene, cap| scene.pieces().into_iter().find(|p| p.cap == cap).unwrap();
    let whole = part(vec![(x, hx), (y, hy), (z, hz), (-z, -hz)]);
    let end = |scene: &Scene, cap| {
        let p = piece(scene, cap);
        [scene.on(cap, p.from), scene.on(cap, p.to)]
    };
    // Longitudes on a circle about `k`, ascending from `from`.
    let run = |cap: usize, from: Vec3, to: Vec3| {
        let (u, v) = Scene::axes(whole.caps[cap].0);
        let [from, to] = [from, to].map(|n| n.dot(v).atan2(n.dot(u)));
        let to = if to < from { to + TAU } else { to };
        Piece { cap, from, to }
    };
    let ([x0, x1], [y0, y1]) = (end(&below, 0), end(&above, 0));
    let chain = || {
        vec![
            run(0, x0, x1),
            run(2, x1, y0),
            run(1, y0, y1),
            run(3, y1, x0),
        ]
    };
    for (about, reversed) in [(centre, false), (Point3::new(0.0, 0.0, 0.0), true)] {
        let ((mut expected, _), (other, _)) = (
            below.reference(about, reversed),
            above.reference(about, reversed),
        );
        super::super::add_contribution(&mut expected, &other);
        for cuts in [1, 10] {
            let storage = Storage {
                cuts,
                mixed: true,
                ..PLAIN
            };
            let mut topo = Topology::new();
            let wire = whole.wire(&mut topo, chain(), storage);
            let sphere = SphericalSurface::with_axis(centre, radius, z).unwrap();
            let surface = FaceSurface::Sphere(sphere);
            let face = topo.add_face(if reversed {
                Face::new_reversed(wire, vec![], surface)
            } else {
                Face::new(wire, vec![], surface)
            });
            let got = integrate_face_fixed_about(&topo, face, 5, about).unwrap();
            let error = worst(&got, &expected, radius + (centre - about).length());
            assert!(error < 1e-11, "{cuts} {error:e}: {got:?} {expected:?}");
        }
    }
}

#[test]
fn a_tiny_face_keeps_its_relative_accuracy() {
    // The reading is as accurate as the face is large, not as the sphere: a
    // lens between two nearly touching balls has only such faces.
    for rho in [0.15f64, 1e-2, 1e-3] {
        let scene = Scene::unit(vec![(unit(0.3, 0.5, 0.7), rho.cos())]);
        let expected = TAU * (1.0 - scene.caps[0].1);
        for storage in [Storage { cuts: 3, ..PLAIN }, PLAIN] {
            let (topo, face) = scene.face(storage, 0, false);
            let got = green(&topo, face, ORIGIN).expect("read on its boundary");
            // The stored radius fixes the cap to `eps / rho` of itself.
            let allowed = 8.0 * f64::EPSILON / rho * expected;
            assert!((got.area - expected).abs() < allowed, "{rho}: {got:?}");
            assert!(
                (3.0 * got.volume - expected).abs() < allowed,
                "{rho}: {got:?}"
            );
        }
    }
}

#[test]
fn fitted_edges_are_read_at_their_projection_with_a_certificate() {
    let mut caps = hexagon();
    caps.push((-unit(0.1, 0.05, 0.9), -0.98));
    let mut scene = Scene::unit(caps);
    scene.radius = 7.0;
    let about = Point3::new(0.5, 0.0, 0.0);
    let cut = Storage { cuts: 3, ..PLAIN };
    for (storage, certified) in [
        (cut, false),
        (
            Storage {
                rational: true,
                ..cut
            },
            true,
        ),
        (
            Storage {
                ellipse: true,
                mixed: true,
                ..cut
            },
            true,
        ),
        (
            Storage {
                lift: 1e-6,
                mixed: true,
                ..cut
            },
            true,
        ),
        (
            Storage {
                lift: -3e-6,
                rational: true,
                ..cut
            },
            true,
        ),
    ] {
        check(&scene, storage, 0, false, about, 1e-10);
        let (topo, face) = scene.face(storage, 0, false);
        let mut cache = FaceIntegralCache::new();
        // A certificate holds about the reference it was read about, so a
        // cached reading of one reference never answers for another.
        for about in [about, ORIGIN, about] {
            let read = integrate_face_fixed_flux_with_boundary_about(&topo, face, 5, about, true);
            let certificate = read.unwrap().fitted_boundary;
            assert_eq!(certificate.is_some(), certified);
            let term = cache.integrate_face_volume_about(&topo, face, 5, about);
            let term = term.unwrap();
            assert_eq!(certificate, term.fitted_boundary);
            let Some(certificate) = certificate else {
                continue;
            };
            assert!(certificate.span_disagreement < 1e-9);
            // The stored boundary is the face's, scaled about the centre.
            let flux = term.vector_area.unwrap().length();
            let moved = flux * ((1.0 + storage.lift).powi(2) - 1.0).abs();
            let allowance = certificate.closure_allowance;
            assert!(allowance >= moved, "{allowance:e} {moved:e}");
            assert!(allowance <= 100.0 * moved + 1e-9, "{allowance:e} {moved:e}");
        }
    }
}

#[test]
fn past_the_point_budget_every_order_reads_the_same_bits() {
    let scene = Scene::unit(hexagon());
    let storage = Storage { cuts: 12, ..PLAIN };
    let (topo, face) = scene.face(storage, 0, false);
    let read = |order| {
        integrate_face_fixed_about(&topo, face, order, ORIGIN)
            .unwrap()
            .volume
            .to_bits()
    };
    assert_eq!(read(4), read(16));
}

/// `wire` stored the other way round.
fn backwards(topo: &mut Topology, wire: WireId) -> WireId {
    let edges = topo.wire(wire).unwrap().edges().to_vec();
    let edges = edges
        .iter()
        .rev()
        .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
        .collect();
    topo.add_wire(Wire::new(edges, true).unwrap())
}

#[test]
fn a_lone_loop_whose_direction_alone_tells_its_side_keeps_the_sampled_path() {
    // Run backwards, its left is everything but the patch, both poles
    // included. The sampled path reads the patch.
    let mut scene = Scene::unit(hexagon());
    scene.frame = Vec3::new(1.0, 0.0, 0.0);
    let (mut topo, face) = scene.face(PLAIN, 0, false);
    let data = topo.face(face).unwrap().clone();
    let wire = backwards(&mut topo, data.outer_wire());
    let wrong = topo.add_face(Face::new(wire, vec![], data.surface().clone()));
    assert!(green(&topo, face, ORIGIN).is_some());
    assert!(green(&topo, wrong, ORIGIN).is_none());
}

#[test]
fn a_loop_wound_the_wrong_way_beside_others_is_read_as_the_region_they_bound() {
    // Two loops bound one region only: a stored direction cannot change it.
    // The holes are a circle and a polygon over the pole.
    let mut caps = hexagon();
    caps.push((-unit(-0.3, -0.05, 0.9), -0.99));
    let scene = Scene::unit(caps);
    let (mut topo, face) = scene.face(Storage { cuts: 3, ..PLAIN }, 0, false);
    let small = Scene::unit(vec![
        (unit(0.6, 0.1, 1.0), 0.8),
        (unit(-0.5, 0.4, 1.0), 0.8),
        (unit(-0.2, -0.5, 1.0), 0.8),
    ]);
    let (held, patch) = small.face(PLAIN, 0, false);
    let outer = held.face(patch).unwrap().outer_wire();
    let edges: Vec<_> = held.wire(outer).unwrap().edges().to_vec();
    let mut hole = Vec::new();
    for oe in &edges {
        let edge = held.edge(oe.edge()).unwrap().clone();
        let ends =
            [edge.start(), edge.end()].map(|v| topo.add_vertex(held.vertex(v).unwrap().clone()));
        let mut copy = Edge::new(ends[0], ends[1], edge.curve().clone());
        copy.set_trim(edge.trim());
        hole.push(OrientedEdge::new(topo.add_edge(copy), oe.is_forward()));
    }
    let wrong_hole = topo.add_wire(Wire::new(hole, true).unwrap());
    let right_hole = backwards(&mut topo, wrong_hole);
    let data = topo.face(face).unwrap().clone();
    let (outline, circle) = (data.outer_wire(), data.inner_wires()[0]);
    let wrong_circle = backwards(&mut topo, circle);
    let wrong_outline = backwards(&mut topo, outline);
    let expected = {
        let (all, _) = scene.reference(ORIGIN, false);
        let (less, _) = small.reference(ORIGIN, false);
        all.area - less.area
    };
    let mut read = |outer, holes: [WireId; 2]| {
        let face = topo.add_face(Face::new(outer, holes.to_vec(), data.surface().clone()));
        green(&topo, face, ORIGIN).expect("read on its boundary")
    };
    let right = read(outline, [circle, right_hole]);
    assert!((right.area - expected).abs() < 1e-12, "{right:?}");
    for (outer, holes) in [
        (outline, [circle, wrong_hole]),
        (outline, [wrong_circle, right_hole]),
        (outline, [wrong_circle, wrong_hole]),
        (wrong_outline, [circle, right_hole]),
        (wrong_outline, [wrong_circle, wrong_hole]),
    ] {
        let got = read(outer, holes);
        assert!(worst(&got, &right, 1.0) < 1e-13, "{got:?} {right:?}");
    }
}

#[test]
fn a_hole_across_the_outline_is_declined() {
    // A hole across the outline: its middle point still lies inside, but the
    // sampled region is not the one the integral adds up.
    let (mut topo, face) = Scene::unit(hexagon()).face(PLAIN, 0, false);
    let base = Scene::unit(hexagon());
    let on = base.on(0, {
        let p = &base.pieces()[0];
        0.5 * (p.from + p.to)
    });
    let rim = Scene::unit(vec![(-on, -(0.3f64).cos())]);
    let start = topo.add_vertex(Vertex::new(rim.place(rim.on(0, 0.3)), 1e-7));
    let piece = Piece {
        cap: 0,
        from: 0.3,
        to: 0.3 + TAU,
    };
    let hole = rim.edge(&mut topo, [start, start], &piece, PLAIN, 0);
    let wire = topo.add_wire(Wire::new(vec![hole], true).unwrap());
    let data = topo.face(face).unwrap().clone();
    let crossing = topo.add_face(Face::new(
        data.outer_wire(),
        vec![wire],
        data.surface().clone(),
    ));
    assert!(green(&topo, crossing, ORIGIN).is_none());
}

/// The sampled quadrature of `face` about `axis`, at order 8.
fn sampled_area(topo: &Topology, face: FaceId, axis: Vec3) -> f64 {
    outlined_area(topo, face, axis, None)
}

/// The sampled path's area, on the outline `samples` when given.
fn outlined_area(
    topo: &Topology,
    face: FaceId,
    axis: Vec3,
    samples: Option<&PartitionSamples>,
) -> f64 {
    let chart = SphericalSurface::with_axis(ORIGIN, 1.0, axis).unwrap();
    let rule = IntegrationRule {
        order: 8,
        adaptive: None,
        knots: None,
        reference: ORIGIN,
        moments: MomentRequest::Full,
        ruled_guard: false,
        flux: None,
        cone_apex: None,
        boundary: None,
    };
    super::super::integrate_sphere_trim(false, topo, face, &chart, rule, 1.0, samples)
        .unwrap()
        .area
}

#[test]
fn the_sampled_path_subtracts_a_hole_wherever_its_window_lies() {
    // A hole over the pole, and one beside it, under an outline that winds
    // the axis. Both kept their own longitude window and were not subtracted.
    for hole in [
        unit(0.1, 0.05, 0.9),
        unit(0.4, 0.1, 0.9),
        unit(-0.4, 0.1, 0.9),
    ] {
        let mut caps = hexagon();
        caps.push((-hole, -0.98));
        let scene = Scene::unit(caps);
        let (topo, face) = scene.face(PLAIN, 0, false);
        let expected = scene.reference(ORIGIN, false).0.area;
        for axis in [
            unit(0.0, 0.0, 1.0),
            unit(0.0, 0.0, -1.0),
            hole,
            unit(0.02, 0.03, -1.0),
        ] {
            let got = sampled_area(&topo, face, axis);
            assert!(
                (got - expected).abs() < 1e-4 * expected,
                "{hole:?} {axis:?}: {got}"
            );
        }
    }
}

#[test]
fn the_sampled_path_keeps_the_fold_of_a_rim_round_the_pole() {
    // Two overlapping circles cut out round the pole: seen from it, the rim
    // folds back behind the farther one. Whichever vertex the rim starts at,
    // its cut must not leave a fold outside the longitude window. The rim is
    // the outer wire, then a hole of a hemisphere with a flat outline and of
    // one with a leaning one.
    let axis = unit(0.0, 0.0, 1.0);
    let notch = vec![
        (-axis, -0.2f64.cos()),
        (-unit(0.5f64.sin(), 0.0, 0.5f64.cos()), -0.35f64.cos()),
    ];
    for outline in [None, Some(axis), Some(unit(0.1, 0.2, 1.0))] {
        let mut caps = notch.clone();
        caps.extend(outline.map(|k| (k, 0.0)));
        let outer = if outline.is_some() { 2 } else { 0 };
        let scene = Scene::unit(caps);
        let (mut topo, face) = scene.face(Storage { cuts: 5, ..PLAIN }, outer, false);
        let expected = scene.reference(ORIGIN, false).0.area;
        let data = topo.face(face).unwrap().clone();
        let rim = data
            .inner_wires()
            .first()
            .copied()
            .unwrap_or_else(|| data.outer_wire());
        let edges = topo.wire(rim).unwrap().edges().to_vec();
        for start in 0..edges.len() {
            let mut edges = edges.clone();
            edges.rotate_left(start);
            let rim = topo.add_wire(Wire::new(edges, true).unwrap());
            let (outer, holes) = if outline.is_some() {
                (data.outer_wire(), vec![rim])
            } else {
                (rim, vec![])
            };
            let face = topo.add_face(Face::new(outer, holes, data.surface().clone()));
            for axis in [axis, -axis] {
                let got = sampled_area(&topo, face, axis);
                assert!(
                    (got - expected).abs() < 2e-5 * expected,
                    "{outline:?} {start} {axis:?}: {got} {expected}"
                );
            }
            let got = green(&topo, face, ORIGIN).expect("read on its boundary");
            assert!((got.area - expected).abs() < 1e-11 * expected);
        }
        // On a coarse outline a fold is no deeper than one step. The same
        // polygon has one area, whichever of its points comes first.
        let points = |wire| {
            let edges = topo.wire(wire).unwrap().edges().iter();
            let starts = edges.map(|oe| oe.oriented_start(topo.edge(oe.edge()).unwrap()));
            starts
                .map(|v| topo.vertex(v).unwrap().point())
                .collect::<Vec<_>>()
        };
        let areas: Vec<_> = (0..edges.len())
            .map(|start| {
                let mut coarse = points(rim);
                coarse.rotate_left(start);
                let samples = if outline.is_some() {
                    PartitionSamples {
                        outer: points(data.outer_wire()),
                        outer_junctions: vec![],
                        holes: vec![(coarse, vec![])],
                    }
                } else {
                    PartitionSamples {
                        outer: coarse,
                        outer_junctions: vec![],
                        holes: vec![],
                    }
                };
                outlined_area(&topo, face, axis, Some(&samples))
            })
            .collect();
        for area in &areas {
            assert!((area - areas[0]).abs() < 1e-8, "{outline:?} {areas:?}");
        }
    }
}
