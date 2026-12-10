//! Exact removal of a plane-to-plane blend band that ends on a NURBS face
//! (esaueng/remus#2298, ask 1: the curved-carrier sharp termination).
//!
//! Every body is authored here, face by face, so the end face is a genuine
//! `FaceSurface::Nurbs` carrier and nothing depends on a recognizer or on the
//! fillet engine (which does not build these bands). Two end faces are
//! covered:
//!
//! - **Bulged end**: the prism's end is the parabolic cylinder
//!   `x = L + a (y - c)²`, a biquadratic NURBS patch whose domain reaches past
//!   the face on every side. The sharp line pierces it transversally.
//! - **Rounded end**: the end is an R = 2.5 round on the box's far top edge,
//!   stored as a rational NURBS quarter cylinder (the shape a blend refit
//!   leaves). It is tangent to the top support, so the sharp line only
//!   touches it: the termination still resolves, because the corner is the
//!   crossing of the end face's two traces, which the sharp line meets there.
//!
//! The degenerate controls are the bulged end with a skewed parameterization
//! (the same surface, so the same solid, but its trace on the side support
//! is a diagonal of the parameter square, not an iso-parametric curve) and a
//! patch whose parameterization collapses at the corner. Both refuse with
//! the measured reason and leave the caller's solid untouched.
//!
//! Results are checked with both validators, a watertight mesh, the
//! closed-form sharp volume, and the exact corner and trace geometry.

#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]

use std::collections::HashMap;
use std::f64::consts::FRAC_PI_2;

use remus_math::curves::Circle3D;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::resize_blend::resize_blend;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_entity_counts, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

const VERTEX_TOL: f64 = 1e-7;

// ---------------------------------------------------------------------------
// A tiny face-by-face builder: edges are keyed by their vertex pair, faces are
// given as vertex cycles counter-clockwise about the outward normal.

struct Builder {
    topo: Topology,
    vertices: Vec<VertexId>,
    edges: HashMap<(usize, usize), EdgeId>,
    faces: Vec<FaceId>,
}

impl Builder {
    fn new(points: &[Point3]) -> Self {
        let mut topo = Topology::new();
        let vertices = points
            .iter()
            .map(|point| topo.add_vertex(Vertex::new(*point, VERTEX_TOL)))
            .collect();
        Self {
            topo,
            vertices,
            edges: HashMap::new(),
            faces: Vec::new(),
        }
    }

    fn point(&self, index: usize) -> Point3 {
        self.topo.vertex(self.vertices[index]).unwrap().point()
    }

    fn line(&mut self, a: usize, b: usize) {
        let edge = Edge::new(self.vertices[a], self.vertices[b], EdgeCurve::Line);
        let id = self.topo.add_edge(edge);
        self.edges.insert((a, b), id);
    }

    /// A NURBS edge `a -> b` over the curve's whole domain; the curve must
    /// run from `a` to `b`.
    fn nurbs(&mut self, a: usize, b: usize, curve: NurbsCurve) {
        let (t0, t1) = curve.domain();
        assert!(
            (curve.evaluate(t0) - self.point(a)).length() < 1e-9,
            "curve start"
        );
        assert!(
            (curve.evaluate(t1) - self.point(b)).length() < 1e-9,
            "curve end"
        );
        let mut edge = Edge::new(
            self.vertices[a],
            self.vertices[b],
            EdgeCurve::NurbsCurve(curve),
        );
        edge.set_trim(Some((t0, t1)));
        let id = self.topo.add_edge(edge);
        self.edges.insert((a, b), id);
    }

    /// A circular arc `a -> b` counter-clockwise about `normal`.
    fn arc(&mut self, a: usize, b: usize, center: Point3, normal: Vec3, sweep: f64) {
        let start = self.point(a);
        let radius = (start - center).length();
        let circle = Circle3D::new_with_ref(center, normal, radius, start - center).unwrap();
        assert!((circle.evaluate(0.0) - start).length() < 1e-9, "arc start");
        assert!(
            (circle.evaluate(sweep) - self.point(b)).length() < 1e-9,
            "arc end"
        );
        let mut edge = Edge::new(
            self.vertices[a],
            self.vertices[b],
            EdgeCurve::Circle(circle),
        );
        edge.set_trim(Some((0.0, sweep)));
        let id = self.topo.add_edge(edge);
        self.edges.insert((a, b), id);
    }

    fn face(&mut self, cycle: &[usize], surface: FaceSurface) -> FaceId {
        let mut uses = Vec::new();
        for (i, &a) in cycle.iter().enumerate() {
            let b = cycle[(i + 1) % cycle.len()];
            let oriented = if let Some(edge) = self.edges.get(&(a, b)) {
                OrientedEdge::new(*edge, true)
            } else if let Some(edge) = self.edges.get(&(b, a)) {
                OrientedEdge::new(*edge, false)
            } else {
                panic!("no edge between vertices {a} and {b}");
            };
            uses.push(oriented);
        }
        let wire = self.topo.add_wire(Wire::new(uses, true).unwrap());
        let face = self.topo.add_face(Face::new(wire, Vec::new(), surface));
        self.faces.push(face);
        face
    }

    fn plane(&mut self, cycle: &[usize], normal: Vec3) -> FaceId {
        let d = normal.dot(self.point(cycle[0]) - Point3::new(0.0, 0.0, 0.0));
        self.face(cycle, FaceSurface::Plane { normal, d })
    }

    fn solid(mut self) -> (Topology, SolidId) {
        let shell = self.topo.add_shell(Shell::new(self.faces.clone()).unwrap());
        let solid = self.topo.add_solid(Solid::new(shell, Vec::new()));
        (self.topo, solid)
    }
}

fn bezier(points: Vec<Point3>, weights: Vec<f64>) -> NurbsCurve {
    let degree = points.len() - 1;
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    NurbsCurve::new(degree, knots, points, weights).unwrap()
}

/// The biquadratic Bézier patch of a map whose coordinates are polynomials of
/// degree at most two in each parameter, interpolated on the 3 × 3 grid
/// `u, v ∈ {0, ½, 1}`: exact up to rounding, since the map lies in the space.
fn biquadratic(map: impl Fn(f64, f64) -> Point3) -> NurbsSurface {
    // Inverse of the Bernstein collocation matrix at t = 0, ½, 1.
    let inverse = [[1.0, 0.0, 0.0], [-0.5, 2.0, -0.5], [0.0, 0.0, 1.0]];
    let samples: Vec<Vec<Point3>> = (0..3)
        .map(|i| {
            (0..3)
                .map(|j| map(f64::from(i) / 2.0, f64::from(j) / 2.0))
                .collect()
        })
        .collect();
    let mut net = vec![vec![Point3::new(0.0, 0.0, 0.0); 3]; 3];
    for (a, row) in net.iter_mut().enumerate() {
        for (b, slot) in row.iter_mut().enumerate() {
            let mut sum = Vec3::new(0.0, 0.0, 0.0);
            for (k, sample_row) in samples.iter().enumerate() {
                for (l, sample) in sample_row.iter().enumerate() {
                    let factor = inverse[a][k] * inverse[b][l];
                    sum += (*sample - Point3::new(0.0, 0.0, 0.0)) * factor;
                }
            }
            *slot = Point3::new(sum.x(), sum.y(), sum.z());
        }
    }
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    NurbsSurface::new(2, 2, knots.clone(), knots, net, vec![vec![1.0; 3]; 3]).unwrap()
}

/// Cubic interpolation of a smooth parametric curve through `count` samples
/// (its deviation from the curve is far below the vertex tolerance at the
/// sample counts used here, and it is checked by the validators).
fn sampled(count: usize, curve: impl Fn(f64) -> Point3) -> NurbsCurve {
    let points: Vec<Point3> = (0..count)
        .map(|i| curve(i as f64 / (count - 1) as f64))
        .collect();
    remus_math::nurbs::fitting::interpolate(&points, 3).unwrap()
}

fn cylinder_surface(origin: Point3, axis: Vec3, radius: f64) -> FaceSurface {
    FaceSurface::Cylinder(CylindricalSurface::new(origin, axis, radius).unwrap())
}

// ---------------------------------------------------------------------------
// Bulged end: the prism 0 ≤ x ≤ F(y), 0 ≤ y ≤ W, 0 ≤ z ≤ H with
// F(y) = L + A (y - C)², and an R-band on its top edge along y = 0.

const L: f64 = 10.0;
const W: f64 = 8.0;
const H: f64 = 6.0;
const A: f64 = 0.05;
const C: f64 = -4.0;
const R: f64 = 1.0;

fn bulge(y: f64) -> f64 {
    L + A * (y - C) * (y - C)
}

/// The bulged end's carrier over `y ∈ [-1, W + 1]`, `z ∈ [-1, H + 1]`, so the
/// face is trimmed inside its domain. `skew` shears the parameterization
/// (`y` gains `skew · v`) without changing the surface.
fn bulged_end_surface(skew: f64) -> NurbsSurface {
    biquadratic(|u, v| {
        let z = -1.0 + (H + 2.0) * v;
        let y = -1.0 + (W + 2.0) * u + skew * (v - 0.5);
        Point3::new(bulge(y), y, z)
    })
}

/// The bulged-end body with its R-band, and the band face.
fn bulged_end_body(skew: f64) -> (Topology, SolidId, FaceId) {
    let p = Point3::new;
    let points = [
        p(0.0, 0.0, 0.0),          // 0
        p(bulge(0.0), 0.0, 0.0),   // 1
        p(bulge(W), W, 0.0),       // 2
        p(0.0, W, 0.0),            // 3
        p(0.0, R, H),              // 4  top spring, left
        p(bulge(R), R, H),         // 5  top spring meets the end face (V0)
        p(bulge(W), W, H),         // 6
        p(0.0, W, H),              // 7
        p(0.0, 0.0, H - R),        // 8  side spring, left
        p(bulge(0.0), 0.0, H - R), // 9 side spring meets the end face (V1)
    ];
    let mut b = Builder::new(&points);
    let profile = |y0: f64, y1: f64, z: f64| {
        bezier(
            vec![
                p(bulge(y0), y0, z),
                p(L + A * (y0 - C) * (y1 - C), 0.5 * (y0 + y1), z),
                p(bulge(y1), y1, z),
            ],
            vec![1.0; 3],
        )
    };
    b.line(0, 1);
    b.nurbs(1, 2, profile(0.0, W, 0.0));
    b.line(2, 3);
    b.line(3, 0);
    b.line(1, 9);
    b.line(2, 6);
    b.line(3, 7);
    b.line(0, 8);
    b.line(4, 5);
    b.nurbs(5, 6, profile(R, W, H));
    b.line(6, 7);
    b.line(7, 4);
    b.line(8, 9);
    b.arc(8, 4, p(0.0, R, H - R), Vec3::new(-1.0, 0.0, 0.0), FRAC_PI_2);
    // The band meets the end face along x = F(y) over its quarter section.
    b.nurbs(
        5,
        9,
        sampled(257, |s| {
            let angle = FRAC_PI_2 * (1.0 + s);
            let y = R + R * angle.cos();
            p(bulge(y), y, H - R + R * angle.sin())
        }),
    );
    let z = Vec3::new(0.0, 0.0, 1.0);
    b.plane(&[0, 3, 2, 1], -z);
    b.plane(&[4, 5, 6, 7], z);
    b.plane(&[0, 1, 9, 8], Vec3::new(0.0, -1.0, 0.0));
    b.plane(&[3, 7, 6, 2], Vec3::new(0.0, 1.0, 0.0));
    b.plane(&[0, 8, 4, 7, 3], Vec3::new(-1.0, 0.0, 0.0));
    b.face(
        &[1, 2, 6, 5, 9],
        FaceSurface::Nurbs(bulged_end_surface(skew)),
    );
    let band = b.face(
        &[4, 8, 9, 5],
        cylinder_surface(p(0.0, R, H - R), Vec3::new(1.0, 0.0, 0.0), R),
    );
    let (topo, solid) = b.solid();
    (topo, solid, band)
}

/// Volume of the sharp bulged prism: `∫₀ᵂ F(y) dy · H`.
fn bulged_sharp_volume() -> f64 {
    let integral = L * W + A * ((W - C).powi(3) - (-C).powi(3)) / 3.0;
    integral * H
}

// ---------------------------------------------------------------------------
// Rounded end: the box 0 ≤ x ≤ L, 0 ≤ y ≤ W, 0 ≤ z ≤ H whose far top edge
// (x = L, z = H) carries an R2 round stored as a rational NURBS quarter
// cylinder, and an R-band on its top edge along y = 0 that ends on that
// round. The round is tangent to the top support.

const R2: f64 = 2.5;

/// The round's carrier: `u` runs over the quarter section from the top
/// (`u = 0`, tangent to `z = H`) to the front (`u = 1`, tangent to `x = L`),
/// `v` along `y ∈ [-1, W + 1]`.
fn rounded_end_surface() -> NurbsSurface {
    let section = [
        (L - R2, H, 1.0),
        (L, H, std::f64::consts::FRAC_1_SQRT_2),
        (L, H - R2, 1.0),
    ];
    let net: Vec<Vec<Point3>> = section
        .iter()
        .map(|(x, z, _)| vec![Point3::new(*x, -1.0, *z), Point3::new(*x, W + 1.0, *z)])
        .collect();
    let weights: Vec<Vec<f64>> = section.iter().map(|(_, _, w)| vec![*w, *w]).collect();
    NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        net,
        weights,
    )
    .unwrap()
}

/// `x` of the round's section at height `z`.
fn round_x(z: f64) -> f64 {
    let dz = z - (H - R2);
    L - R2 + (R2 * R2 - dz * dz).max(0.0).sqrt()
}

fn rounded_end_body() -> (Topology, SolidId, FaceId) {
    let p = Point3::new;
    let points = [
        p(0.0, 0.0, 0.0),              // 0
        p(L, 0.0, 0.0),                // 1
        p(L, W, 0.0),                  // 2
        p(0.0, W, 0.0),                // 3
        p(0.0, R, H),                  // 4  top spring, left
        p(L - R2, R, H),               // 5  top spring meets the round (V0)
        p(L - R2, W, H),               // 6
        p(0.0, W, H),                  // 7
        p(0.0, 0.0, H - R),            // 8  side spring, left
        p(round_x(H - R), 0.0, H - R), // 9  side spring meets the round (V1)
        p(L, 0.0, H - R2),             // 10
        p(L, W, H - R2),               // 11
    ];
    let mut b = Builder::new(&points);
    for (a, c) in [(0, 1), (1, 2), (2, 3), (3, 0), (1, 10), (10, 11), (11, 2)] {
        b.line(a, c);
    }
    for (a, c) in [(3, 7), (0, 8), (4, 5), (5, 6), (6, 7), (7, 4), (8, 9)] {
        b.line(a, c);
    }
    let y = Vec3::new(0.0, 1.0, 0.0);
    b.arc(6, 11, p(L - R2, W, H - R2), y, FRAC_PI_2);
    let v1_angle = ((round_x(H - R) - (L - R2)) / R2).asin();
    b.arc(9, 10, p(L - R2, 0.0, H - R2), y, FRAC_PI_2 - v1_angle);
    b.arc(8, 4, p(0.0, R, H - R), Vec3::new(-1.0, 0.0, 0.0), FRAC_PI_2);
    b.nurbs(
        5,
        9,
        sampled(513, |s| {
            let angle = FRAC_PI_2 * (1.0 + s);
            let z = H - R + R * angle.sin();
            p(round_x(z), R + R * angle.cos(), z)
        }),
    );
    let z = Vec3::new(0.0, 0.0, 1.0);
    b.plane(&[0, 3, 2, 1], -z);
    b.plane(&[1, 2, 11, 10], Vec3::new(1.0, 0.0, 0.0));
    b.plane(&[4, 5, 6, 7], z);
    b.plane(&[0, 1, 10, 9, 8], -y);
    b.plane(&[3, 7, 6, 11, 2], y);
    b.plane(&[0, 8, 4, 7, 3], Vec3::new(-1.0, 0.0, 0.0));
    b.face(
        &[10, 11, 6, 5, 9],
        FaceSurface::Nurbs(rounded_end_surface()),
    );
    let band = b.face(
        &[4, 8, 9, 5],
        cylinder_surface(p(0.0, R, H - R), Vec3::new(1.0, 0.0, 0.0), R),
    );
    let (topo, solid) = b.solid();
    (topo, solid, band)
}

/// Volume of the sharp rounded box: the box less the round's corner region.
fn rounded_sharp_volume() -> f64 {
    L * W * H - (1.0 - std::f64::consts::FRAC_PI_4) * R2 * R2 * W
}

// ---------------------------------------------------------------------------
// Checks.

fn assert_valid(topo: &Topology, solid: SolidId, what: &str) {
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "{what} must validate, got {:?}",
        report
            .issues
            .iter()
            .map(|issue| issue.description.clone())
            .collect::<Vec<_>>()
    );
    let check = remus_check::validate::validate_solid(
        topo,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .unwrap();
    assert!(
        check.is_valid(),
        "{what} must pass the check validator, got {:?}",
        check
            .issues
            .iter()
            .map(|issue| issue.description.clone())
            .collect::<Vec<_>>()
    );
}

/// Closed and consistently oriented: both validators, a watertight
/// two-manifold mesh at two deflections, and a positive enclosed volume
/// equal to `expected` within the mesh's integration allowance.
fn assert_sound(topo: &Topology, solid: SolidId, expected: f64, what: &str) {
    assert_valid(topo, solid, what);
    for deflection in [0.05, 0.005] {
        let mesh = tessellate_solid(topo, solid, deflection).unwrap();
        assert_eq!(
            boundary_edge_count(&mesh),
            0,
            "{what}: open mesh at {deflection}"
        );
        assert_eq!(
            non_manifold_edge_count(&mesh),
            0,
            "{what}: non-manifold mesh at {deflection}"
        );
    }
    let volume = remus_operations::measure::solid_volume(topo, solid, 0.002).unwrap();
    assert!(
        (volume - expected).abs() <= 1e-6 * expected,
        "{what}: volume {volume} differs from the closed form {expected}"
    );
}

fn surface_census(topo: &Topology, solid: SolidId) -> Vec<&'static str> {
    let mut census: Vec<&'static str> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .map(|face| topo.face(face).unwrap().surface().type_tag())
        .collect();
    census.sort_unstable();
    census
}

/// The edge of `solid` joining two points, with its curve.
fn edge_between(topo: &Topology, solid: SolidId, a: Point3, b: Point3) -> (EdgeId, EdgeCurve) {
    let found: Vec<EdgeId> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|edge| {
            let data = topo.edge(*edge).unwrap();
            let start = topo.vertex(data.start()).unwrap().point();
            let end = topo.vertex(data.end()).unwrap().point();
            ((start - a).length() < 1e-7 && (end - b).length() < 1e-7)
                || ((start - b).length() < 1e-7 && (end - a).length() < 1e-7)
        })
        .collect();
    let [edge] = found.as_slice() else {
        panic!(
            "expected one edge between {a:?} and {b:?}, found {}",
            found.len()
        );
    };
    (*edge, topo.edge(*edge).unwrap().curve().clone())
}

/// The end face of `solid` (its one NURBS face).
fn nurbs_face(topo: &Topology, solid: SolidId) -> FaceId {
    let faces: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|face| matches!(topo.face(*face).unwrap().surface(), FaceSurface::Nurbs(_)))
        .collect();
    let [face] = faces.as_slice() else {
        panic!("expected one NURBS face, found {}", faces.len());
    };
    *face
}

fn same_net(first: &NurbsSurface, second: &NurbsSurface) -> bool {
    first.control_points() == second.control_points()
        && first.weights() == second.weights()
        && first.knots_u() == second.knots_u()
        && first.knots_v() == second.knots_v()
}

/// A NURBS trace: lies in the plane `n · p = d` by its control net.
fn assert_trace_in_plane(curve: &EdgeCurve, normal: Vec3, d: f64, what: &str) {
    let EdgeCurve::NurbsCurve(curve) = curve else {
        panic!("{what}: expected a NURBS trace, got {}", curve.type_tag());
    };
    for point in curve.control_points() {
        let residual = normal.dot(*point - Point3::new(0.0, 0.0, 0.0)) - d;
        assert!(
            residual.abs() <= 1e-9,
            "{what}: control point {residual:.3e} off its plane"
        );
    }
}

fn assert_unchanged_refusal(
    topo: &Topology,
    solid: SolidId,
    counts: (usize, usize, usize),
    error: &OperationsError,
    needle: &str,
) {
    let OperationsError::Unsupported { operation, reason } = error else {
        panic!("expected a typed unsupported refusal, got {error:?}");
    };
    assert_eq!(*operation, "resize blend");
    assert!(
        reason.contains("is a nurbs surface; the curved-carrier sharp termination")
            && reason.contains(needle),
        "refusal must name the curved-carrier termination and `{needle}`: {reason}"
    );
    assert_eq!(
        solid_entity_counts(topo, solid).unwrap(),
        counts,
        "the input is untouched"
    );
    assert_valid(topo, solid, "refused input");
}

// ---------------------------------------------------------------------------
// Bulged end.

#[test]
fn bulged_end_input_is_valid() {
    let (topo, solid, band) = bulged_end_body(0.0);
    assert_valid(&topo, solid, "bulged-end input");
    assert_eq!(
        surface_census(&topo, solid),
        [
            "cylinder", "nurbs", "plane", "plane", "plane", "plane", "plane"
        ]
    );
    let _ = band;
}

#[test]
fn bulged_end_band_removes_exactly() {
    let (mut topo, solid, band) = bulged_end_body(0.0);
    let end = nurbs_face(&topo, solid);
    let FaceSurface::Nurbs(source) = topo.face(end).unwrap().surface().clone() else {
        unreachable!("end face");
    };
    let result = resize_blend(&mut topo, solid, band, R, 0.0).unwrap();
    let sharp = result.solid;
    assert_sound(&topo, sharp, bulged_sharp_volume(), "bulged-end sharp body");
    assert_eq!(
        surface_census(&topo, sharp),
        ["nurbs", "plane", "plane", "plane", "plane", "plane"]
    );

    // The end face keeps its carrier bit for bit.
    let FaceSurface::Nurbs(kept) = topo
        .face(nurbs_face(&topo, sharp))
        .unwrap()
        .surface()
        .clone()
    else {
        unreachable!("end face");
    };
    assert!(
        same_net(&source, &kept),
        "the end face's carrier is unchanged"
    );

    // The sharp edge runs along y = 0, z = H to the piercing corner (F(0), 0, H).
    let corner = Point3::new(bulge(0.0), 0.0, H);
    let (_, sharp_edge) = edge_between(&topo, sharp, Point3::new(0.0, 0.0, H), corner);
    assert!(
        matches!(sharp_edge, EdgeCurve::Line),
        "the sharp edge is a line"
    );
    // The side trace stays a line, run on up the ruling to the corner.
    let (_, side) = edge_between(&topo, sharp, Point3::new(bulge(0.0), 0.0, 0.0), corner);
    assert!(
        matches!(side, EdgeCurve::Line),
        "the side trace stays a line"
    );
    // The top trace is the carrier's exact iso-curve in z = H, from the back
    // corner to the piercing.
    let (_, top) = edge_between(&topo, sharp, Point3::new(bulge(W), W, H), corner);
    assert_trace_in_plane(&top, Vec3::new(0.0, 0.0, 1.0), H, "top trace");
    let EdgeCurve::NurbsCurve(top) = top else {
        unreachable!("top trace")
    };
    let (t0, t1) = top.domain();
    for i in 0..=32 {
        let point = top.evaluate(t0 + (t1 - t0) * f64::from(i) / 32.0);
        assert!(
            (point.x() - bulge(point.y())).abs() <= 1e-9,
            "the top trace lies on x = F(y): {point:?}"
        );
    }
    // Removal is the per-band path's own: every result face is resolved
    // from construction.
    let faces: Vec<usize> = solid_faces(&topo, sharp)
        .unwrap()
        .iter()
        .map(|face| face.index())
        .collect();
    assert!(
        result.evolution.is_construction_resolved_for_result(faces),
        "exact evolution"
    );
}

#[test]
fn skewed_end_parameterization_refuses_and_leaves_the_body() {
    // The same surface with its parameter lines sheared: the side trace is a
    // diagonal of the parameter square, which has no exact NURBS form at the
    // surface's degree, so the termination refuses rather than fit one.
    let (mut topo, solid, band) = bulged_end_body(1.5);
    assert_valid(&topo, solid, "skewed bulged-end input");
    let counts = solid_entity_counts(&topo, solid).unwrap();
    let error = resize_blend(&mut topo, solid, band, R, 0.0).unwrap_err();
    assert_unchanged_refusal(
        &topo,
        solid,
        counts,
        &error,
        "is not an iso-parametric curve",
    );
}

// ---------------------------------------------------------------------------
// Rounded end.

#[test]
fn rounded_end_input_is_valid() {
    let (topo, solid, _) = rounded_end_body();
    assert_valid(&topo, solid, "rounded-end input");
}

#[test]
fn rounded_end_band_removes_exactly_where_the_sharp_line_only_touches() {
    let (mut topo, solid, band) = rounded_end_body();
    let result = resize_blend(&mut topo, solid, band, R, 0.0).unwrap();
    let sharp = result.solid;
    assert_sound(
        &topo,
        sharp,
        rounded_sharp_volume(),
        "rounded-end sharp body",
    );
    assert_eq!(
        surface_census(&topo, sharp),
        [
            "nurbs", "plane", "plane", "plane", "plane", "plane", "plane"
        ]
    );
    // The corner is where the round leaves the top: the sharp line touches
    // the round there, and both traces run on to it.
    let corner = Point3::new(L - R2, 0.0, H);
    let (_, sharp_edge) = edge_between(&topo, sharp, Point3::new(0.0, 0.0, H), corner);
    assert!(
        matches!(sharp_edge, EdgeCurve::Line),
        "the sharp edge is a line"
    );
    let (_, top) = edge_between(&topo, sharp, Point3::new(L - R2, W, H), corner);
    assert!(
        matches!(top, EdgeCurve::Line),
        "the tangent top trace stays a line"
    );
    let (_, side) = edge_between(&topo, sharp, Point3::new(L, 0.0, H - R2), corner);
    assert_trace_in_plane(&side, Vec3::new(0.0, -1.0, 0.0), 0.0, "side trace");
    let EdgeCurve::NurbsCurve(side) = side else {
        unreachable!("side trace")
    };
    let (t0, t1) = side.domain();
    for i in 0..=32 {
        let point = side.evaluate(t0 + (t1 - t0) * f64::from(i) / 32.0);
        let radius = Vec3::new(point.x() - (L - R2), 0.0, point.z() - (H - R2)).length();
        assert!(
            (radius - R2).abs() <= 1e-9,
            "the side trace is the round's section: {point:?}"
        );
    }
}

#[test]
fn rounded_end_band_resizes_both_ways() {
    // Shrinking and growing rebuild the band on the sharp body the
    // termination restores; each result is closed and valid, and the
    // removed volume grows with the radius.
    let mut removed = Vec::new();
    for radius in [0.5, 1.5] {
        let (mut topo, solid, band) = rounded_end_body();
        let result = resize_blend(&mut topo, solid, band, R, radius).unwrap();
        let volume = remus_operations::measure::solid_volume(&topo, result.solid, 0.002).unwrap();
        assert_valid(&topo, result.solid, "resized rounded-end body");
        let mesh = tessellate_solid(&topo, result.solid, 0.01).unwrap();
        assert_eq!(boundary_edge_count(&mesh), 0, "watertight at R{radius}");
        assert_eq!(non_manifold_edge_count(&mesh), 0, "manifold at R{radius}");
        removed.push(rounded_sharp_volume() - volume);
    }
    assert!(
        removed[0] > 0.0 && removed[1] > removed[0],
        "removed volumes {removed:?}"
    );
}

#[test]
fn bulged_end_rebuild_refuses_without_a_partial_solid() {
    // The band comes off exactly, but rebuilding a fillet that ends on the
    // bulged face is the fillet engine's work, which does not trim a band
    // against this face: the resize refuses and the input is untouched.
    let (mut topo, solid, band) = bulged_end_body(0.0);
    let counts = solid_entity_counts(&topo, solid).unwrap();
    let error = resize_blend(&mut topo, solid, band, R, 0.5).unwrap_err();
    assert!(
        !error.to_string().contains("curved-carrier"),
        "the curved-end termination no longer refuses: {error}"
    );
    assert_eq!(solid_entity_counts(&topo, solid).unwrap(), counts);
    assert_valid(&topo, solid, "refused input");
}

#[test]
fn bulged_end_support_move_gets_past_the_band_removal() {
    // Moving the top support removes the band first (the remove/rebuild
    // route). The curved-end refusal is gone from whatever the move does
    // next; a result, if one is built, is valid.
    let (mut topo, solid, _) = bulged_end_body(0.0);
    let top = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|face| {
            matches!(
                topo.face(*face).unwrap().surface(),
                FaceSurface::Plane { normal, d } if normal.z() > 0.5 && (*d - H).abs() < 1e-9
            )
        })
        .unwrap();
    match remus_operations::push_pull::move_faces(&mut topo, solid, &[top], 0.5) {
        Ok(moved) => assert_valid(&topo, moved, "moved bulged-end body"),
        Err(error) => assert!(
            !error.to_string().contains("curved-carrier"),
            "the band removal no longer refuses: {error}"
        ),
    }
}
