//! Ray casts against solids whose faces or trims have no closed-form reading.
//!
//! The oracle is independent of the kernel: each body has a signed function
//! in its own frame, negative inside, built from the closed forms of its
//! parts. It is read densely along a ray and every change of sign is
//! bisected. A ray that comes near a tangency or an edge without a clear
//! crossing is left out of the comparison.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::panic)]

use remus_check::classify::solid_ray_distances;
use remus_math::compact_sort::CompactSort;
use remus_math::mat::Mat4;
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::extrude::extrude_preserving_curves;
use remus_operations::primitives::{make_box, make_cylinder, make_sphere, make_torus};
use remus_operations::revolve::revolve;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::builder::make_circle_edge;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use std::f64::consts::TAU;

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// Negative inside, in the body's own frame at scale one.
type Signed = fn(Point3) -> f64;
type Build = fn(&mut Topology, f64) -> SolidId;

fn moved(topo: &mut Topology, solid: SolidId, m: Mat4) -> SolidId {
    transform_solid(topo, solid, &m).unwrap();
    solid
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

    fn vector(&mut self) -> Vec3 {
        Vec3::new(self.unit(), self.unit(), self.unit())
    }
}

/// Every change of sign of `f` along the ray up to `reach`, or `None` where
/// it comes near zero without one.
fn crossings(f: Signed, from: Point3, along: Vec3, reach: f64) -> Option<Vec<f64>> {
    const STEPS: u32 = 6000;
    let value = |t: f64| f(from + along * t);
    let at = |i: u32| reach * f64::from(i) / f64::from(STEPS);
    let values: Vec<f64> = (0..=STEPS).map(|i| value(at(i))).collect();
    let mut out: Vec<f64> = Vec::new();
    for i in 0..STEPS {
        let (a, b) = (values[i as usize], values[i as usize + 1]);
        if (a < 0.0) != (b < 0.0) {
            let (mut low, mut high) = (at(i), at(i + 1));
            for _ in 0..70 {
                let mid = low.midpoint(high);
                if (value(mid) < 0.0) == (a < 0.0) {
                    low = mid;
                } else {
                    high = mid;
                }
            }
            if out.last().is_some_and(|t| low - t < 0.02) {
                return None;
            }
            out.push(low);
        } else if a.abs().min(b.abs()) < 0.02 {
            // Near the surface: it must be on the way to a crossing.
            let near = [i.saturating_sub(40), (i + 40).min(STEPS)];
            if near
                .iter()
                .all(|&k| (values[k as usize] < 0.0) == (a < 0.0))
            {
                return None;
            }
        }
    }
    Some(out)
}

fn merged(mut hits: Vec<f64>) -> Vec<f64> {
    hits.compact_sort_by(f64::total_cmp);
    hits.dedup_by(|a, b| *a - *b <= 1e-6);
    hits
}

/// Cast rays at a body at several scales and placements.
fn compare(name: &str, build: Build, f: Signed) {
    let turn = Mat4::rotation_z(0.7) * Mat4::rotation_y(-1.1) * Mat4::rotation_x(0.4);
    for (s, shift) in [
        (1.0, None),
        (0.1, Some(Vec3::new(3.0, -2.0, 1.0))),
        (10.0, Some(Vec3::new(300.0, -200.0, 100.0))),
        (1.0, Some(Vec3::new(-1e4, 3e4, 2e4))),
    ] {
        let mut topo = Topology::new();
        let mut solid = build(&mut topo, s);
        let (place, far) = shift.map_or((Mat4::identity(), 0.0), |d| {
            (Mat4::translation(d.x(), d.y(), d.z()) * turn, d.length())
        });
        solid = moved(&mut topo, solid, place);
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
        let (mut rays, mut expected) = (Vec::new(), Vec::new());
        for _ in 0..40 {
            let along = rng.vector();
            if along.length() < 0.2 {
                continue;
            }
            let along = along * (1.0 / along.length());
            let target = Point3::new(1.2, 0.8, 0.6) + rng.vector() * 1.2;
            let from = target - along * 9.0;
            if let Some(cuts) = crossings(f, from, along, 18.0) {
                let start = place.mul_point(Point3::new(from.x() * s, from.y() * s, from.z() * s));
                let end = from + along;
                let end = place.mul_point(Point3::new(end.x() * s, end.y() * s, end.z() * s));
                rays.push((start, end - start));
                expected.push(cuts);
            }
        }
        assert!(rays.len() > 15, "{name}: {} clear rays", rays.len());
        assert!(expected.iter().filter(|cuts| cuts.len() >= 2).count() > 5);
        // The accuracy, and the rounding of the stored coordinates.
        let tol = 1e-7 + 1e-9 * s + 64.0 * f64::EPSILON * far;
        let what = format!("{name}, scale {s}, {far} out");
        let batch = solid_ray_distances(&topo, solid, &rays)
            .unwrap_or_else(|e| panic!("{what}: refused: {e}"));
        for ((hits, cuts), ray) in batch.into_iter().zip(&expected).zip(&rays) {
            let hits = merged(hits);
            assert_eq!(
                hits.len(),
                cuts.len(),
                "{what}: {hits:?} vs {cuts:?} on {ray:?}"
            );
            for (hit, cut) in hits.iter().zip(cuts) {
                assert!((hit - cut * s).abs() <= tol, "{what}: {hits:?} vs {cuts:?}");
            }
        }
    }
}

fn torus(p: Point3, big: f64, small: f64) -> f64 {
    (p.x().hypot(p.y()) - big).hypot(p.z()) - small
}

/// The face in the plane of `x` and `z` inside a wire, once round `z`.
fn spun(topo: &mut Topology, wire: Wire) -> SolidId {
    let wire = topo.add_wire(wire);
    let normal = Vec3::new(0.0, -1.0, 0.0);
    let plane = FaceSurface::Plane { normal, d: 0.0 };
    let face = topo.add_face(Face::new(wire, Vec::new(), plane));
    revolve(topo, face, Point3::new(0.0, 0.0, 0.0), Z, TAU).unwrap()
}

#[test]
fn a_ball_scaled_unevenly_is_crossed_like_its_quadric() {
    compare(
        "an ellipsoid",
        |t, s| {
            let ball = make_sphere(t, s, 16).unwrap();
            moved(t, ball, Mat4::scale(2.0, 1.6, 1.2))
        },
        // Not a distance, but its sign is the quadric's.
        |p| (p.x() / 2.0).hypot(p.y() / 1.6).hypot(p.z() / 1.2) - 1.0,
    );
}

#[test]
fn a_horn_torus_is_crossed_up_to_four_times() {
    compare(
        "a horn torus",
        |t, s| {
            // About an axis its circle touches.
            let normal = Vec3::new(0.0, -1.0, 0.0);
            let centre = Point3::new(1.5 * s, 0.0, 0.0);
            let circle = make_circle_edge(t, centre, normal, 1.5 * s, 1e-9).unwrap();
            let wire = Wire::new(vec![OrientedEdge::new(circle, true)], true).unwrap();
            spun(t, wire)
        },
        |p| torus(p, 1.5, 1.5),
    );
}

#[test]
fn a_torus_cut_beside_its_axis_keeps_its_caps() {
    compare(
        "a torus cut along its axis",
        |t, s| {
            let ring = make_torus(t, 2.0 * s, 0.7 * s, 16).unwrap();
            let tool = make_box(t, 6.0 * s, 6.0 * s, 6.0 * s).unwrap();
            let tool = moved(t, tool, Mat4::translation(-6.0 * s, -3.0 * s, -3.0 * s));
            let tool = moved(t, tool, Mat4::translation(-0.3 * s, 0.0, 0.0));
            boolean(t, BooleanOp::Cut, ring, tool).unwrap()
        },
        |p| torus(p, 2.0, 0.7).max(-0.3 - p.x()),
    );
}

/// The height of the spline side of the bar at `x`: a cubic with evenly
/// spaced poles is the graph of this polynomial.
fn crest(x: f64) -> f64 {
    let f = 1.0 - x / 3.0;
    let g = 1.0 - f;
    2.0 * g * g * g + 3.0 * 0.6 * g * g * f + 3.0 * 2.6 * g * f * f + 1.2 * f * f * f
}

fn bar(topo: &mut Topology, s: f64) -> SolidId {
    let corners = [[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 1.2]];
    let vertices =
        corners.map(|[x, y]| topo.add_vertex(Vertex::new(Point3::new(x * s, y * s, 0.0), 1e-9)));
    let poles = [[3.0, 2.0], [2.0, 0.6], [1.0, 2.6], [0.0, 1.2]];
    let curve = NurbsCurve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        poles.map(|[x, y]| Point3::new(x * s, y * s, 0.0)).to_vec(),
        vec![1.0; 4],
    )
    .unwrap();
    let edges = (0..4)
        .map(|k| {
            let line = Edge::new(vertices[k], vertices[(k + 1) % 4], EdgeCurve::Line);
            let mut edge = line;
            if k == 2 {
                edge = Edge::new(
                    vertices[2],
                    vertices[3],
                    EdgeCurve::NurbsCurve(curve.clone()),
                );
                edge.set_trim(Some((0.0, 1.0)));
            }
            OrientedEdge::new(topo.add_edge(edge), true)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let plane = FaceSurface::Plane { normal: Z, d: 0.0 };
    let face = topo.add_face(Face::new(wire, Vec::new(), plane));
    extrude_preserving_curves(topo, face, Z, 1.5 * s).unwrap()
}

fn bar_signed(p: Point3) -> f64 {
    (-p.x())
        .max(p.x() - 3.0)
        .max(-p.y())
        .max(p.y() - crest(p.x().clamp(-0.5, 3.5)))
        .max(-p.z())
        .max(p.z() - 1.5)
}

/// The bar less the box of [`a_spline_wall_cut_askew_keeps_its_trim`].
fn cut_bar_signed(p: Point3) -> f64 {
    let (sin, cos) = 0.4_f64.sin_cos();
    let (x, z) = (p.x() - 1.4, p.z() - 0.5);
    // The two sides of the tool that reach the bar.
    let tool = (sin * z - cos * x).max(-(sin * x + cos * z));
    bar_signed(p).max(-tool)
}

#[test]
fn a_spline_wall_cut_askew_keeps_its_trim() {
    // The cut crosses the spline side along a curve of its own.
    compare(
        "a spline bar cut askew",
        |t, s| {
            let body = bar(t, s);
            let tool = make_box(t, 9.0 * s, 9.0 * s, 9.0 * s).unwrap();
            let place = Mat4::translation(1.4 * s, -2.0 * s, 0.5 * s) * Mat4::rotation_y(0.4);
            let tool = moved(t, tool, place);
            boolean(t, BooleanOp::Cut, body, tool).unwrap()
        },
        cut_bar_signed,
    );
}

#[test]
fn a_ring_drilled_askew_keeps_both_holes() {
    compare(
        "a ring drilled askew",
        |t, s| {
            let ring = make_torus(t, 1.5 * s, 0.6 * s, 16).unwrap();
            let drill = make_cylinder(t, 0.3 * s, 6.0 * s).unwrap();
            let place = Mat4::translation(1.5 * s, 0.1 * s, 0.0)
                * Mat4::rotation_x(0.4)
                * Mat4::translation(0.0, 0.0, -3.0 * s);
            let drill = moved(t, drill, place);
            boolean(t, BooleanOp::Cut, ring, drill).unwrap()
        },
        |p| {
            let (sin, cos) = 0.4_f64.sin_cos();
            let across = cos * (p.y() - 0.1) + sin * p.z();
            torus(p, 1.5, 0.6).max(0.3 - (p.x() - 1.5).hypot(across))
        },
    );
}

/// Multiply every weight of the solid's splines by a factor. The boundary
/// stays where it is.
fn reweigh(topo: &mut Topology, solid: SolidId, factor: f64) {
    for face in solid_faces(topo, solid).unwrap() {
        let FaceSurface::Nurbs(s) = topo.face(face).unwrap().surface().clone() else {
            continue;
        };
        let row = |row: &Vec<f64>| row.iter().map(|w| w * factor).collect();
        let same = NurbsSurface::new(
            s.degree_u(),
            s.degree_v(),
            s.knots_u().to_vec(),
            s.knots_v().to_vec(),
            s.control_points().to_vec(),
            s.weights().iter().map(row).collect(),
        );
        let same = FaceSurface::Nurbs(same.unwrap());
        topo.face_mut(face).unwrap().set_surface(same);
    }
    for edge in solid_edges(topo, solid).unwrap() {
        let old = topo.edge(edge).unwrap();
        let (EdgeCurve::NurbsCurve(c), trim) = (old.curve().clone(), old.trim()) else {
            continue;
        };
        let same = NurbsCurve::new(
            c.degree(),
            c.knots().to_vec(),
            c.control_points().to_vec(),
            c.weights().iter().map(|w| w * factor).collect(),
        );
        let edge = topo.edge_mut(edge).unwrap();
        edge.set_curve(EdgeCurve::NurbsCurve(same.unwrap()));
        edge.set_trim(trim);
    }
}

#[test]
fn a_common_factor_of_the_weights_moves_no_hit() {
    let mut rng = Rng(0x2545_f491_4f6c_dd1d);
    let rays: Vec<_> = (0..60)
        .filter_map(|_| {
            let along = rng.vector();
            let target = Point3::new(1.2, 0.8, 0.6) + rng.vector();
            crossings(cut_bar_signed, target - along * 9.0, along, 18.0)
                .map(|_| (target - along * 9.0, along))
        })
        .collect();
    let cast = |factor: f64| {
        let mut topo = Topology::new();
        let body = bar(&mut topo, 1.0);
        // An askew cut leaves the spline side trimmed inside its patch.
        let tool = make_box(&mut topo, 9.0, 9.0, 9.0).unwrap();
        let place = Mat4::translation(1.4, -2.0, 0.5) * Mat4::rotation_y(0.4);
        let tool = moved(&mut topo, tool, place);
        let solid = boolean(&mut topo, BooleanOp::Cut, body, tool).unwrap();
        reweigh(&mut topo, solid, factor);
        solid_ray_distances(&topo, solid, &rays)
    };
    let expected = cast(1.0).unwrap();
    assert!(expected.iter().filter(|hits| hits.len() >= 2).count() > 20);
    for power in [-300, -170, -90, -8, 9, 100, 160, 300] {
        let factor = 2.0_f64.powi(power * 3);
        let hits = cast(factor).unwrap_or_else(|e| panic!("2^{}: {e}", power * 3));
        assert_eq!(hits, expected, "2^{}", power * 3);
    }
}

#[test]
fn what_cannot_be_decided_stays_refused() {
    let mut topo = Topology::new();
    let good = (Point3::new(1.1, 0.7, -4.0), Z);
    let solid = bar(&mut topo, 1.0);
    let hits = solid_ray_distances(&topo, solid, &[good]).unwrap();
    assert_eq!(merged(hits[0].clone()).len(), 2);
    // Along the bottom face, and no direction at all.
    for bad in [(Point3::new(-4.0, 0.5, 0.0), X), (good.0, X * 0.0)] {
        assert!(solid_ray_distances(&topo, solid, &[good, bad]).is_err());
    }
    // One wall turned inside out: no reading of its material is right.
    let wall = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
        .unwrap();
    let turned = !topo.face(wall).unwrap().is_reversed();
    topo.face_mut(wall).unwrap().set_reversed(turned);
    let across = (Point3::new(1.1, -4.0, 0.7), Vec3::new(0.0, 1.0, 0.0));
    if let Ok(hits) = solid_ray_distances(&topo, solid, &[across]) {
        assert_eq!(merged(hits[0].clone()).len(), 2);
    }
}

/// Put the bottom of a box of side 10 on a spline patch whose control points
/// `at` gives, with one weight, facing as the plane did.
fn on_a_patch(topo: &mut Topology, solid: SolidId, at: impl Fn(i32, i32) -> Point3) {
    let bottom = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| {
            let wire = topo.face(f).unwrap().outer_wire();
            topo.wire(wire).unwrap().edges().iter().all(|oe| {
                let v = topo.edge(oe.edge()).unwrap().start();
                topo.vertex(v).unwrap().point().z() == 0.0
            })
        })
        .unwrap();
    let FaceSurface::Plane { normal, .. } = topo.face(bottom).unwrap().surface() else {
        panic!("a box has plane faces");
    };
    let up = normal.z() > 0.0;
    let at = |i: i32, j: i32| if up { at(i, j) } else { at(j, i) };
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let patch = NurbsSurface::new(
        2,
        2,
        knots.clone(),
        knots,
        (0..3).map(|i| (0..3).map(|j| at(i, j)).collect()).collect(),
        vec![vec![1.0; 3]; 3],
    )
    .unwrap();
    let face = topo.face_mut(bottom).unwrap();
    face.set_surface(FaceSurface::Nurbs(patch));
}

/// A box of side 10 whose bottom is a spline patch that stands `h` above the
/// edges round it: all of it, or only between its corners.
fn lifted_cap(topo: &mut Topology, h: f64, corners_too: bool) -> SolidId {
    let solid = make_box(topo, 10.0, 10.0, 10.0).unwrap();
    on_a_patch(topo, solid, |i, j| {
        let corner = i != 1 && j != 1;
        let h = if corner && !corners_too { 0.0 } else { h };
        Point3::new(5.0 * f64::from(i), 5.0 * f64::from(j), h)
    });
    solid
}

#[test]
fn a_spline_face_off_its_edges_leaves_the_boundary_open() {
    let turn = Mat4::translation(30.0, -20.0, 10.0) * Mat4::rotation_y(-1.1);
    for place in [Mat4::identity(), turn] {
        for (h, corners_too, closed) in [
            (0.0, true, true),
            (1e-7, true, true),
            // The limit is 1e-5: lofts fitted to their sections stand off
            // their edges by more than the linear tolerance.
            (5e-6, true, true),
            (2e-5, true, false),
            (1e-3, true, false),
            (0.25, true, false),
            (-0.25, true, false),
            (1e-3, false, false),
            (0.25, false, false),
        ] {
            let mut topo = Topology::new();
            let solid = lifted_cap(&mut topo, h, corners_too);
            let solid = moved(&mut topo, solid, place);
            // Through the cap, through the gap under it, and clear of both.
            for (from, along) in [
                (Point3::new(4.1, 3.7, -1.0), Z),
                (Point3::new(-1.0, 3.7, 0.5 * h), X),
                (Point3::new(-1.0, 3.7, 6.0), X),
            ] {
                if closed && from.z().abs() < 0.5 {
                    // Along the cap itself.
                    continue;
                }
                let ray = (
                    place.mul_point(from),
                    place.mul_point(from + along) - place.mul_point(from),
                );
                let hits = solid_ray_distances(&topo, solid, &[ray]);
                let what = format!("cap {h} off, corners {corners_too}: {hits:?}");
                if closed {
                    let hits = hits.unwrap_or_else(|_| panic!("{what}"));
                    assert_eq!(hits[0].len(), 2, "{what}");
                    // The cap is met where the patch is.
                    let first = 1.0 + if along == Z { h } else { 0.0 };
                    let off = (hits[0][0] - first).abs().max((hits[0][1] - 11.0).abs());
                    assert!(off <= 1e-7, "{what}");
                } else {
                    assert!(hits.is_err(), "{what}");
                }
            }
        }
    }
}

/// The hits of one ray at a body and at its moved copies, against `wanted`.
fn hits_everywhere(build: impl Fn(&mut Topology) -> SolidId, rays: &[(Point3, Vec3, &[f64])]) {
    let turn = Mat4::translation(30.0, -20.0, 10.0) * Mat4::rotation_y(-1.1);
    let far = Mat4::translation(4e3, 7e3, -5e3) * Mat4::rotation_x(0.7);
    for place in [Mat4::identity(), turn, far] {
        let mut topo = Topology::new();
        let solid = build(&mut topo);
        let solid = moved(&mut topo, solid, place);
        for &(from, along, wanted) in rays {
            let start = place.mul_point(from);
            let ray = (start, place.mul_point(from + along) - start);
            let hits = solid_ray_distances(&topo, solid, &[ray]);
            let what = format!("from {from:?} along {along:?}: {hits:?}");
            let hits = hits.unwrap_or_else(|_| panic!("{what}"));
            assert_eq!(hits[0].len(), wanted.len(), "{what}");
            for (hit, want) in hits[0].iter().zip(wanted) {
                assert!((hit - want).abs() <= 1e-7, "{what}");
            }
        }
    }
}

/// A cylinder of radius 2 and height 5 whose wall is a closed rational patch
/// of that radius and a bit, taller than the wall, its seam at `turn`. The
/// two sides that meet there run up at paces that differ by `skew`, and stand
/// `open` apart, one within and one without the radius.
fn closed_wall(turn: f64, [bit, skew, open]: [f64; 3]) -> impl Fn(&mut Topology) -> SolidId {
    move |topo: &mut Topology| {
        let solid = make_cylinder(topo, 2.0, 5.0).unwrap();
        let wall = solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .find(|&f| {
                let surface = topo.face(f).unwrap().surface();
                matches!(surface, FaceSurface::Cylinder(_))
            })
            .unwrap();
        let half = std::f64::consts::FRAC_1_SQRT_2;
        let row = |k: i32| {
            let (sin, cos) = (f64::from(k) * TAU / 8.0 + turn).sin_cos();
            let bit = match k {
                0 => bit - 0.5 * open,
                8 => bit + 0.5 * open,
                _ => bit,
            };
            let r = (2.0 + bit) / if k % 2 == 0 { 1.0 } else { half };
            [-0.5, 2.5 + skew * (f64::from(k) / 8.0 - 0.5), 5.5]
                .map(|z| Point3::new(r * cos, r * sin, z))
                .to_vec()
        };
        let weight = |k: i32| vec![if k % 2 == 0 { 1.0 } else { half }; 3];
        let knots = [
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        let patch = NurbsSurface::new(
            2,
            2,
            knots.to_vec(),
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            (0..9).map(row).collect(),
            (0..9).map(weight).collect(),
        )
        .unwrap();
        let face = topo.face_mut(wall).unwrap();
        face.set_surface(FaceSurface::Nurbs(patch));
        solid
    }
}

/// A rim that crosses the seam of the patch it lies on is on it all the same.
#[test]
fn a_rim_across_the_seam_of_its_patch_is_on_it() {
    let across = |y: f64| (4.0 - y * y).sqrt();
    let chord = [3.0 - across(0.43), 3.0 + across(0.43)];
    let rays: [(Point3, Vec3, &[f64]); 2] = [
        (Point3::new(0.65, 0.43, -1.0), Z, &[1.0, 6.0]),
        (Point3::new(-3.0, 0.43, 2.2), X, &chord),
    ];
    for turn in [0.31_f64, 1e-6, -1e-9, 1.3, 2.9, -0.8] {
        // The sides of the seam may run at paces of their own, but not where
        // the wall's own seam lies along it, as it does at `-1e-9`.
        let skews: &[f64] = if turn.abs() < 1e-8 {
            &[0.0]
        } else {
            &[0.0, 0.1, -2.0]
        };
        for &skew in skews {
            hits_everywhere(closed_wall(turn, [0.0, skew, 0.0]), &rays);
        }
        // Off its rims all round, the wall leaves the boundary open.
        let mut topo = Topology::new();
        let solid = closed_wall(turn, [2e-5, 0.0, 0.0])(&mut topo);
        let ray = (Point3::new(0.65, 0.43, -1.0), Z);
        let hits = solid_ray_distances(&topo, solid, &[ray]);
        assert!(hits.is_err(), "seam at {turn}: {hits:?}");
    }
    // The sides may not quite meet. The wall is bent for it a quarter turn to
    // either side of the seam, clear of both rays.
    for open in [3e-6, 1.2e-5, 1.7e-5] {
        for skew in [0.0, 0.1] {
            hits_everywhere(closed_wall(-1.5, [0.0, skew, open]), &rays);
        }
    }
}

/// Edges on a patch with a side run together to one point, the corner of the
/// face among them.
#[test]
fn edges_on_a_patch_with_a_collapsed_side_are_on_it() {
    let triangle = |bow: f64| {
        move |topo: &mut Topology| {
            let solid = make_box(topo, 10.0, 10.0, 10.0).unwrap();
            on_a_patch(topo, solid, |i, j| {
                // From the corner out, and from one far corner to the other.
                let (out, over) = (0.5 * f64::from(i), 0.5 * f64::from(j));
                let side = out * (1.0 + if j == 1 { bow } else { 0.0 });
                Point3::new(
                    side * (30.0 - 40.0 * over),
                    side * (-10.0 + 40.0 * over),
                    0.0,
                )
            });
            solid
        }
    };
    let rays: [(Point3, Vec3, &[f64]); 2] = [
        (Point3::new(-1.0, 3.7, 6.0), X, &[1.0, 11.0]),
        (Point3::new(4.1, 3.7, -1.0), Z, &[1.0, 11.0]),
    ];
    hits_everywhere(triangle(0.0), &rays[..1]);
    // Its far side bowed, the outline is no polygon.
    hits_everywhere(triangle(0.2), &rays[..1]);
}

/// A flat patch that ends short of the edges is off them, however flat.
#[test]
fn a_flat_patch_short_of_its_edges_leaves_the_boundary_open() {
    for (short, closed) in [(0.0, true), (5e-6, true), (2e-5, false), (0.5, false)] {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        on_a_patch(&mut topo, solid, |i, j| {
            let x = if i == 2 {
                10.0 - short
            } else {
                5.0 * f64::from(i)
            };
            Point3::new(x, 5.0 * f64::from(j), 0.0)
        });
        let ray = (Point3::new(-1.0, 3.7, 6.0), X);
        let hits = solid_ray_distances(&topo, solid, &[ray]);
        assert_eq!(hits.is_ok(), closed, "{short} short: {hits:?}");
    }
}

/// A flat patch with a hole through it, its outline read off its corners.
#[test]
fn a_drilled_box_on_a_flat_patch_is_crossed_like_its_plane() {
    let build = |topo: &mut Topology| {
        let solid = make_box(topo, 10.0, 10.0, 10.0).unwrap();
        let drill = make_cylinder(topo, 1.25, 12.0).unwrap();
        let drill = moved(topo, drill, Mat4::translation(5.0, 5.0, -1.0));
        let solid = boolean(topo, BooleanOp::Cut, solid, drill).unwrap();
        on_a_patch(topo, solid, |i, j| {
            Point3::new(5.0 * f64::from(i), 5.0 * f64::from(j), 0.0)
        });
        solid
    };
    let half = (1.25_f64.powi(2) - 0.36).sqrt();
    hits_everywhere(
        build,
        &[
            (Point3::new(-1.0, 3.7, 6.0), X, &[1.0, 11.0]),
            (
                Point3::new(-1.0, 4.4, 6.0),
                X,
                &[1.0, 6.0 - half, 6.0 + half, 11.0],
            ),
            (Point3::new(1.0, 3.7, -1.0), Z, &[1.0, 11.0]),
        ],
    );
}
