//! Chamfers along whole smooth outlines: rims of elliptic and spline prisms,
//! elliptic holes and bosses, stadiums and slots, against the tube formula.
//!
//! The cut's section is a right triangle, `t` across the cap and `w` down the
//! wall. Swept along an outline of length `L` that turns once, it takes
//! `½ t w (L ∓ 2π t / 3)`: less inside the outline, more outside it (Pappus,
//! with Hopf's whole turn for `∫ κ ds`). `L` comes from this file's own
//! quadrature.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::decompose::curve_to_bezier_segments;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::blend_ops::{chamfer_v2, chamfer_v2_tangent_chain};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::chamfer::{chamfer, chamfer_asymmetric};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::extrude::extrude_preserving_curves;
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::{make_cylinder, make_sphere};
use remus_operations::tessellate::{boundary_edge_count, tessellate_solid};
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

/// A piece of a plane outline.
#[derive(Clone)]
enum Seg {
    Line([f64; 2], [f64; 2]),
    /// Centre, radius, start angle, sweep.
    Arc([f64; 2], f64, f64, f64),
    Curve(NurbsCurve),
}

fn at(p: [f64; 2]) -> Point3 {
    Point3::new(p[0], p[1], 0.0)
}

impl Seg {
    fn ends(&self) -> (Point3, Point3) {
        match self {
            Self::Line(a, b) => (at(*a), at(*b)),
            Self::Arc(c, r, from, sweep) => {
                let on = |t: f64| at([c[0] + r * t.cos(), c[1] + r * t.sin()]);
                (on(*from), on(from + sweep))
            }
            Self::Curve(curve) => {
                let (a, b) = curve.domain();
                (curve.evaluate(a), curve.evaluate(b))
            }
        }
    }
}

/// The ellipse as four quarter conics, counter-clockwise.
fn ellipse(a: f64, b: f64) -> Vec<Seg> {
    let points = [[a, 0.0], [0.0, b], [-a, 0.0], [0.0, -b]];
    let corners = [[a, b], [-a, b], [-a, -b], [a, -b]];
    (0..4)
        .map(|i| {
            Seg::Curve(
                NurbsCurve::new(
                    2,
                    vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                    vec![at(points[i]), at(corners[i]), at(points[(i + 1) % 4])],
                    vec![1.0, FRAC_1_SQRT_2, 1.0],
                )
                .unwrap(),
            )
        })
        .collect()
}

/// A periodic cubic, dented on top; its tightest convex bend is about 1.19.
fn bean() -> Vec<Seg> {
    let mut points: Vec<Point3> = (0..10)
        .map(|k| {
            let t = TAU * f64::from(k) / 10.0;
            at([14.0 * t.cos(), 8.0 * t.sin() + 5.0 * (2.0 * t).cos()])
        })
        .collect();
    points.extend_from_within(..3);
    let knots = (0..17).map(f64::from).collect();
    let curve = NurbsCurve::new(3, knots, points, vec![1.0; 13]).unwrap();
    let pieces = curve_to_bezier_segments(&curve).unwrap();
    pieces.into_iter().map(Seg::Curve).collect()
}

/// Two half circles of radius `r` joined by lines `2 half` long.
fn stadium(half: f64, r: f64) -> Vec<Seg> {
    vec![
        Seg::Line([-half, -r], [half, -r]),
        Seg::Arc([half, 0.0], r, -FRAC_PI_2, PI),
        Seg::Line([half, r], [-half, r]),
        Seg::Arc([-half, 0.0], r, FRAC_PI_2, PI),
    ]
}

/// A point of a curve and its derivative there.
type Motion = Box<dyn Fn(f64) -> (Point3, Vec3)>;

/// The outline's length and the area inside it.
fn measured(outline: &[Seg]) -> (f64, f64) {
    let mut sum = (0.0, 0.0);
    for seg in outline {
        let (from, to, f): (f64, f64, Motion) = match seg.clone() {
            Seg::Line(a, b) => {
                let way = at(b) - at(a);
                (0.0, 1.0, Box::new(move |t| (at(a) + way * t, way)))
            }
            Seg::Arc(c, r, from, sweep) => (
                from,
                from + sweep,
                Box::new(move |t| {
                    (
                        at([c[0] + r * t.cos(), c[1] + r * t.sin()]),
                        Vec3::new(-r * t.sin(), r * t.cos(), 0.0),
                    )
                }),
            ),
            Seg::Curve(curve) => {
                let (from, to) = curve.domain();
                (
                    from,
                    to,
                    Box::new(move |t| (curve.evaluate(t), curve.derivatives(t, 1)[1])),
                )
            }
        };
        let n = 2000;
        let h = (to - from) / f64::from(n);
        for i in 0..=n {
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            } * h
                / 3.0;
            let (p, d) = f(from + h * f64::from(i));
            sum.0 += weight * d.length();
            sum.1 += weight * 0.5 * (p.x() * d.y() - p.y() * d.x());
        }
    }
    sum
}

fn wire(topo: &mut Topology, outline: &[Seg], clockwise: bool) -> WireId {
    let vertices: Vec<_> = outline
        .iter()
        .map(|seg| topo.add_vertex(Vertex::new(seg.ends().0, 1e-7)))
        .collect();
    let mut uses = Vec::new();
    for (i, seg) in outline.iter().enumerate() {
        let (curve, trim) = match seg {
            Seg::Line(..) => (EdgeCurve::Line, None),
            Seg::Arc(c, r, from, sweep) => {
                let up = Vec3::new(0.0, 0.0, 1.0);
                let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
                let circle = Circle3D::with_axes(at(*c), up, *r, x, y).unwrap();
                (EdgeCurve::Circle(circle), Some((*from, from + sweep)))
            }
            Seg::Curve(curve) => (EdgeCurve::NurbsCurve(curve.clone()), Some(curve.domain())),
        };
        let ends = (vertices[i], vertices[(i + 1) % vertices.len()]);
        let mut edge = Edge::new(ends.0, ends.1, curve);
        edge.set_trim(trim);
        uses.push(OrientedEdge::new(topo.add_edge(edge), !clockwise));
    }
    if clockwise {
        uses.reverse();
    }
    topo.add_wire(Wire::new(uses, true).unwrap())
}

/// The outline extruded from `z` up by `height`, with `holes` through it.
fn prism(topo: &mut Topology, outline: &[Seg], holes: &[Vec<Seg>], z: f64, height: f64) -> SolidId {
    let outer = wire(topo, outline, false);
    let inner = holes.iter().map(|hole| wire(topo, hole, true)).collect();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let plane = FaceSurface::Plane { normal: up, d: 0.0 };
    let face = topo.add_face(Face::new(outer, inner, plane));
    let solid = extrude_preserving_curves(topo, face, up, height).unwrap();
    transform_solid(topo, solid, &Mat4::translation(0.0, 0.0, z)).unwrap();
    solid
}

fn square(half: f64) -> Vec<Seg> {
    let c = [[-half, -half], [half, -half], [half, half], [-half, half]];
    (0..4).map(|i| Seg::Line(c[i], c[(i + 1) % 4])).collect()
}

/// The horizontal edges at height `z` whose ends keep within `reach` of the
/// axis.
fn rim(topo: &Topology, solid: SolidId, z: f64, reach: f64) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let edge = topo.edge(id).unwrap();
            [edge.start(), edge.end()].iter().all(|&v| {
                let p = topo.vertex(v).unwrap().point();
                (p.z() - z).abs() < 1e-6 && p.x().hypot(p.y()) < reach
            })
        })
        .collect()
}

/// What the chamfer takes along an outline of length `len`: `inside` where
/// the material is, `t` across the cap and `w` along the wall.
fn taken(len: f64, t: f64, w: f64, inside: bool) -> f64 {
    let bend = TAU * t / 3.0;
    0.5 * t * w * if inside { len - bend } else { len + bend }
}

/// Valid, closed, and of `volume`.
fn check(topo: &Topology, solid: SolidId, volume: f64, case: &str) {
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{case}: {:?}", report.issues);
    let options = remus_check::validate::ValidateOptions::default();
    let report = remus_check::validate::validate_solid(topo, solid, &options).unwrap();
    assert!(report.is_valid(), "{case}: {:?}", report.issues);
    let size = volume.cbrt();
    let mesh = tessellate_solid(topo, solid, 2e-3 * size).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{case}: open mesh");
    let measured = mass_properties(topo, solid).unwrap().mass;
    assert!(
        (measured - volume).abs() < 1e-7 * volume,
        "{case}: volume {measured}, expected {volume}, off by {:e}",
        measured - volume
    );
}

fn surfaces(topo: &Topology, solid: SolidId) -> Vec<&'static str> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .map(|face| topo.face(face).unwrap().surface().type_tag())
        .collect()
}

/// The outline `s` times the size.
fn scaled(outline: &[Seg], s: f64) -> Vec<Seg> {
    let by = |p: [f64; 2]| [p[0] * s, p[1] * s];
    outline
        .iter()
        .map(|seg| match seg {
            Seg::Line(a, b) => Seg::Line(by(*a), by(*b)),
            Seg::Arc(c, r, from, sweep) => Seg::Arc(by(*c), r * s, *from, *sweep),
            Seg::Curve(curve) => Seg::Curve(
                NurbsCurve::new(
                    curve.degree(),
                    curve.knots().to_vec(),
                    curve
                        .control_points()
                        .iter()
                        .map(|p| at([p.x() * s, p.y() * s]))
                        .collect(),
                    curve.weights().to_vec(),
                )
                .unwrap(),
            ),
        })
        .collect()
}

/// Refused with the arena as it was, and the solid still what it was.
fn refused(
    topo: &mut Topology,
    solid: SolidId,
    case: &str,
    run: impl FnOnce(&mut Topology) -> Result<SolidId, OperationsError>,
) {
    let count = |topo: &Topology| (topo.num_faces(), topo.num_edges(), topo.num_vertices());
    let before = (count(topo), solid_volume(topo, solid, 1e-2).unwrap());
    assert!(run(topo).is_err(), "{case}: built");
    let after = (count(topo), solid_volume(topo, solid, 1e-2).unwrap());
    assert_eq!(before, after, "{case}: changed");
}

#[test]
fn an_elliptic_rim_is_chamfered_evenly_and_unevenly() {
    let outline = ellipse(10.0, 6.0);
    let (len, area) = measured(&outline);
    assert!((area - 60.0 * PI).abs() < 1e-9);
    // The ellipse bends tightest at its ends, with a radius of 3.6.
    for (t, w) in [(1.0, 1.0), (3f64.sqrt(), 1.0), (3.5, 6.0)] {
        let mut topo = Topology::new();
        let solid = prism(&mut topo, &outline, &[], 0.0, 8.0);
        let edges = rim(&topo, solid, 8.0, 20.0);
        assert_eq!(edges.len(), 4);
        let made = asymmetric(&mut topo, solid, &edges, t, w).unwrap();
        let volume = area.mul_add(8.0, -taken(len, t, w, true));
        check(&topo, made, volume, &format!("{t} by {w}"));
        assert_eq!(solid_faces(&topo, made).unwrap().len(), 10);
        // Straight across: the middle of the cut over an end of the short
        // axis, a hair in and a hair out.
        for (off, inside) in [(-1e-3, true), (1e-3, false)] {
            let p = Point3::new(0.0, 6.0 - 0.5 * t + off * w, 8.0 - 0.5 * w + off * t);
            let found = classify_point(&topo, made, p, 0.01, 1e-7).unwrap();
            let want = if inside {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            assert_eq!(found, want, "{t} by {w} at {off}");
        }
    }
    for (t, w, case) in [
        (3.7, 1.0, "past the bend"),
        (1.0, 8.0, "all of the wall"),
        (1.0, 9.0, "past the wall"),
    ] {
        let mut topo = Topology::new();
        let solid = prism(&mut topo, &outline, &[], 0.0, 8.0);
        let edges = rim(&topo, solid, 8.0, 20.0);
        refused(&mut topo, solid, case, |topo| {
            asymmetric(topo, solid, &edges, t, w)
        });
    }
}

/// A spline that bends both ways, as a rim and as the mouth of a hole.
#[test]
fn a_spline_outline_that_bends_both_ways_is_chamfered_inside_and_out() {
    let outline = bean();
    let (len, area) = measured(&outline);
    let mut topo = Topology::new();
    let solid = prism(&mut topo, &outline, &[], 0.0, 6.0);
    let edges = rim(&topo, solid, 6.0, 30.0);
    let made = asymmetric(&mut topo, solid, &edges, 1.0, 3f64.sqrt()).unwrap();
    let volume = area.mul_add(6.0, -taken(len, 1.0, 3f64.sqrt(), true));
    check(&topo, made, volume, "bean");

    let mut topo = Topology::new();
    let solid = prism(&mut topo, &square(20.0), &[outline], 0.0, 6.0);
    let edges = rim(&topo, solid, 0.0, 19.0);
    let made = asymmetric(&mut topo, solid, &edges, 1.2, 0.7).unwrap();
    let volume = (1600.0 - area).mul_add(6.0, -taken(len, 1.2, 0.7, false));
    check(&topo, made, volume, "bean hole");
}

/// Lines and arcs make planes and cones, and only those.
#[test]
fn a_stadium_is_cut_by_planes_and_cones() {
    let outline = stadium(5.0, 3.0);
    let (len, area) = measured(&outline);
    let mut topo = Topology::new();
    let solid = prism(
        &mut topo,
        &square(20.0),
        std::slice::from_ref(&outline),
        0.0,
        6.0,
    );
    let slot = rim(&topo, solid, 6.0, 19.0);
    let made = asymmetric(&mut topo, solid, &slot, 2.0, 1.0).unwrap();
    let volume = (1600.0 - area).mul_add(6.0, -taken(len, 2.0, 1.0, false));
    check(&topo, made, volume, "slot");
    let tags = surfaces(&topo, made);
    assert!(!tags.contains(&"nurbs"), "{tags:?}");
    assert_eq!(tags.iter().filter(|tag| **tag == "cone").count() % 2, 0);

    // Both rims of a stadium at once.
    let mut topo = Topology::new();
    let solid = prism(&mut topo, &outline, &[], 0.0, 6.0);
    let mut edges = rim(&topo, solid, 6.0, 19.0);
    edges.extend(rim(&topo, solid, 0.0, 19.0));
    let made = asymmetric(&mut topo, solid, &edges, 1.0, 1.0).unwrap();
    let volume = area.mul_add(6.0, -2.0 * taken(len, 1.0, 1.0, true));
    check(&topo, made, volume, "both rims");
    // The cap is used up at three across.
    let mut topo = Topology::new();
    let solid = prism(&mut topo, &outline, &[], 0.0, 6.0);
    let edges = rim(&topo, solid, 6.0, 19.0);
    refused(&mut topo, solid, "whole cap", |topo| {
        asymmetric(topo, solid, &edges, 3.0, 1.0)
    });
}

/// A boss's foot fills, and may be filled on a plate that ends close by.
#[test]
fn an_elliptic_foot_gains_material() {
    let outline = ellipse(5.0, 3.5);
    let (len, area) = measured(&outline);
    for (t, half, fits) in [(1.0, 9.0, true), (1.0, 6.01, true), (1.0, 5.99, false)] {
        let mut topo = Topology::new();
        let boss = prism(&mut topo, &outline, &[], 0.0, 9.0);
        let plate = prism(&mut topo, &square(half), &[], 0.0, 3.0);
        let solid = boolean(&mut topo, BooleanOp::Fuse, plate, boss).unwrap();
        let edges = rim(&topo, solid, 3.0, 5.5);
        let case = format!("foot on {half}");
        if fits {
            let made = asymmetric(&mut topo, solid, &edges, t, 2.0).unwrap();
            let volume = (4.0 * half * half).mul_add(3.0, area * 6.0);
            check(&topo, made, volume + taken(len, t, 2.0, false), &case);
        } else {
            refused(&mut topo, solid, &case, |topo| {
                asymmetric(topo, solid, &edges, t, 2.0)
            });
        }
    }
}

/// What stands in the cut's way, and what only comes near it.
#[test]
fn a_cut_that_would_reach_something_else_is_refused() {
    let outline = ellipse(10.0, 6.0);
    let (len, area) = measured(&outline);
    let round = |x: f64, r: f64| {
        vec![
            Seg::Arc([x, 0.0], r, 0.3, PI),
            Seg::Arc([x, 0.0], r, 0.3 + PI, PI),
        ]
    };
    // A hole through the cap, its edge at `x = 8 ± hair`.
    for hair in [1e-2, 1e-5, -1e-5, -1e-2] {
        let mut topo = Topology::new();
        let solid = prism(&mut topo, &outline, &[round(7.0 - hair, 1.0)], 0.0, 8.0);
        let edges: Vec<_> = rim(&topo, solid, 8.0, 20.0)
            .into_iter()
            .filter(|&edge| matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::NurbsCurve(_)))
            .collect();
        let case = format!("hole {hair}");
        if hair > 0.0 {
            let made = asymmetric(&mut topo, solid, &edges, 2.0, 1.0).unwrap();
            let volume = (area - PI).mul_add(8.0, -taken(len, 2.0, 1.0, true));
            check(&topo, made, volume, &case);
        } else {
            refused(&mut topo, solid, &case, |topo| {
                asymmetric(topo, solid, &edges, 2.0, 1.0)
            });
        }
    }
    // A blind hole from below, that ends `hair` under the cut's level or
    // over it, in the strip.
    for hair in [1e-2, -1e-2] {
        let mut topo = Topology::new();
        let blank = prism(&mut topo, &outline, &[], 0.0, 8.0);
        let high = 9.0 - hair;
        let drill = make_cylinder(&mut topo, 0.5, high).unwrap();
        transform_solid(&mut topo, drill, &Mat4::translation(8.0, 0.0, -2.0)).unwrap();
        let solid = boolean(&mut topo, BooleanOp::Cut, blank, drill).unwrap();
        let edges = rim(&topo, solid, 8.0, 20.0);
        let case = format!("blind hole {hair}");
        if hair > 0.0 {
            let made = asymmetric(&mut topo, solid, &edges, 2.0, 1.0).unwrap();
            let bored = PI * 0.25 * (high - 2.0);
            let volume = area.mul_add(8.0, -taken(len, 2.0, 1.0, true)) - bored;
            check(&topo, made, volume, &case);
        } else {
            refused(&mut topo, solid, &case, |topo| {
                asymmetric(topo, solid, &edges, 2.0, 1.0)
            });
        }
    }
}

/// A pocket's floor fills inside its walls, and a body with a void under the
/// rim is cut where the void is out of reach.
#[test]
fn a_pocket_floor_fills_and_a_void_keeps_its_distance() {
    let outline = bean();
    let (len, area) = measured(&outline);
    let mut topo = Topology::new();
    let air = prism(&mut topo, &outline, &[], 2.0, 6.0);
    let block = prism(&mut topo, &square(20.0), &[], 0.0, 6.0);
    let solid = boolean(&mut topo, BooleanOp::Cut, block, air).unwrap();
    let edges = rim(&topo, solid, 2.0, 19.0);
    assert_eq!(edges.len(), outline.len());
    let made = asymmetric(&mut topo, solid, &edges, 0.8, 1.4).unwrap();
    let volume = area.mul_add(-4.0, 9600.0) + taken(len, 0.8, 1.4, true);
    check(&topo, made, volume, "pocket floor");

    let outline = ellipse(10.0, 6.0);
    let (len, area) = measured(&outline);
    for hair in [1e-2, -1e-2] {
        let mut topo = Topology::new();
        let blank = prism(&mut topo, &outline, &[], 0.0, 8.0);
        let ball = make_sphere(&mut topo, 1.0, 16).unwrap();
        // Its top `hair` under the cut's level, where its box is in the strip.
        let to = Mat4::translation(7.5, 0.0, 6.0 - hair);
        transform_solid(&mut topo, ball, &to).unwrap();
        let solid = boolean(&mut topo, BooleanOp::Cut, blank, ball).unwrap();
        let edges = rim(&topo, solid, 8.0, 20.0);
        let case = format!("void {hair}");
        if hair > 0.0 {
            let made = asymmetric(&mut topo, solid, &edges, 2.0, 1.0).unwrap();
            let volume = area.mul_add(8.0, -taken(len, 2.0, 1.0, true)) - 4.0 * PI / 3.0;
            check(&topo, made, volume, &case);
        } else {
            refused(&mut topo, solid, &case, |topo| {
                asymmetric(topo, solid, &edges, 2.0, 1.0)
            });
        }
    }
}

/// Outlines drawn at random, cut at random: right wherever they are built,
/// and built wherever the parallel curve is clear of itself by a hundredth.
#[test]
fn random_spline_rims_are_right_or_refused() {
    let mut seed = 11_u64;
    let mut next = move || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        #[allow(clippy::cast_precision_loss)]
        let unit = (seed >> 33) as f64 / (1_u64 << 31) as f64;
        unit
    };
    let count = std::env::var("OUTLINE_RIMS").map_or(12, |n| n.parse().unwrap());
    let (mut built, mut left) = (0, 0);
    for round in 0..count {
        let sides = 7 + (next() * 6.0) as u32;
        let mut points: Vec<Point3> = (0..sides)
            .map(|k| {
                let t = TAU * f64::from(k) / f64::from(sides);
                let r = next().mul_add(7.0, 6.0);
                at([r * t.cos(), r * t.sin()])
            })
            .collect();
        points.extend_from_within(..3);
        let knots = (0..sides + 7).map(f64::from).collect();
        let weights = vec![1.0; points.len()];
        let curve = NurbsCurve::new(3, knots, points, weights).unwrap();
        let pieces = curve_to_bezier_segments(&curve).unwrap();
        let outline: Vec<Seg> = pieces.into_iter().map(Seg::Curve).collect();
        let (t, w) = (next().mul_add(3.0, 0.2), next().mul_add(3.0, 0.2));
        let (len, area) = measured(&outline);
        // How near the parallel curve comes to the outline: less than its own
        // distance where it folds or crosses.
        let mut samples = Vec::new();
        let mut moved = Vec::new();
        for seg in &outline {
            let Seg::Curve(curve) = seg else { panic!() };
            let (a, b) = curve.domain();
            for i in 0..200 {
                let u = (b - a).mul_add(f64::from(i) / 200.0, a);
                let d = curve.derivatives(u, 1)[1];
                let aside = Vec3::new(-d.y(), d.x(), 0.0) * (1.0 / d.length());
                samples.push(curve.evaluate(u));
                moved.push(curve.evaluate(u) + aside * t);
            }
        }
        let near = |p: &Point3| {
            samples
                .iter()
                .map(|q| (*p - *q).length())
                .fold(f64::INFINITY, f64::min)
        };
        let least = moved.iter().map(near).fold(f64::INFINITY, f64::min);
        let mut topo = Topology::new();
        let solid = prism(&mut topo, &outline, &[], 0.0, 4.0);
        let edges = rim(&topo, solid, 4.0, 30.0);
        let case = format!("{round}: {t} by {w}, {least}");
        match asymmetric(&mut topo, solid, &edges, t, w) {
            Ok(made) => {
                assert!(least > t - 1e-3, "{case}: overlaps itself");
                check(
                    &topo,
                    made,
                    area.mul_add(4.0, -taken(len, t, w, true)),
                    &case,
                );
                built += 1;
            }
            Err(e) => {
                assert!(least < t - 1e-9, "{case}: {e}");
                left += 1;
            }
        }
    }
    assert!(built > 2 && left > 0, "{built} {left}");
}

/// Two lobes joined by a waist: each side bends gently, but the cuts from
/// either side meet once they are half the waist wide.
#[test]
fn cuts_that_would_meet_across_a_waist_are_refused() {
    let count = 12;
    let mut points: Vec<Point3> = (0..count)
        .map(|k| {
            let t = TAU * f64::from(k) / f64::from(count);
            at([
                16.0 * t.cos(),
                t.sin() * 9.0_f64.mul_add(t.cos().powi(2), 2.0),
            ])
        })
        .collect();
    points.extend_from_within(..3);
    let knots = (0..count + 7).map(f64::from).collect();
    let curve = NurbsCurve::new(3, knots, points, vec![1.0; 15]).unwrap();
    let pieces = curve_to_bezier_segments(&curve).unwrap();
    let outline: Vec<Seg> = pieces.into_iter().map(Seg::Curve).collect();
    // The waist stands across `x = 0`.
    let waist = outline
        .iter()
        .flat_map(|seg| {
            let Seg::Curve(curve) = seg else {
                unreachable!()
            };
            let (a, b) = curve.domain();
            (0..=2000).map(move |i| curve.evaluate((b - a).mul_add(f64::from(i) / 2000.0, a)))
        })
        .filter(|p| p.x().abs() < 0.5)
        .map(|p| p.y().abs())
        .fold(f64::INFINITY, f64::min);
    let (len, area) = measured(&outline);
    for (t, fits) in [(waist - 1e-2, true), (waist + 1e-2, false)] {
        let mut topo = Topology::new();
        let solid = prism(&mut topo, &outline, &[], 0.0, 8.0);
        let edges = rim(&topo, solid, 8.0, 30.0);
        if fits {
            let made = asymmetric(&mut topo, solid, &edges, t, 1.0).unwrap();
            let volume = area.mul_add(8.0, -taken(len, t, 1.0, true));
            check(&topo, made, volume, "waist");
        } else {
            refused(&mut topo, solid, "waist", |topo| {
                asymmetric(topo, solid, &edges, t, 1.0)
            });
        }
    }
}

/// Walls that lean off the cap's normal are no part of this cell: the cut is
/// no longer one triangle all round.
#[test]
fn leaning_walls_are_refused() {
    let outline = ellipse(10.0, 6.0);
    let (len, area) = measured(&outline);
    for (lean, square) in [(0.2, false), (1e-3, false), (1e-6, false), (1e-10, true)] {
        let mut topo = Topology::new();
        let outer = wire(&mut topo, &outline, false);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let plane = FaceSurface::Plane { normal: up, d: 0.0 };
        let face = topo.add_face(Face::new(outer, Vec::new(), plane));
        let way = Vec3::new(lean, 0.0, 1.0);
        let solid = extrude_preserving_curves(&mut topo, face, way, 8.0).unwrap();
        let edges = rim(&topo, solid, 8.0, 20.0);
        assert_eq!(edges.len(), 4);
        let case = format!("leaning {lean}");
        if square {
            let made = asymmetric(&mut topo, solid, &edges, 1.0, 2.0).unwrap();
            let volume = area.mul_add(8.0, -taken(len, 1.0, 2.0, true));
            check(&topo, made, volume, &case);
        } else {
            refused(&mut topo, solid, &case, |topo| {
                asymmetric(topo, solid, &edges, 1.0, 2.0)
            });
        }
    }
}

/// Sizes from a thousandth to a thousand, turned and up to a million out:
/// right, or refused with nothing changed; right wherever a part usually is.
#[test]
fn size_and_place_change_nothing() {
    let turn = rotation_degrees(Vec3::new(1.0, 2.0, 3.0), 37.0, at([0.0, 0.0])).unwrap();
    for (scale, far, must) in [
        (1e-2, 0.0, true),
        (1e2, 0.0, true),
        (1.0, 1e3, true),
        (1e-3, 0.0, false),
        (1e3, 0.0, false),
        (1.0, 1e6, false),
    ] {
        let outline = scaled(&ellipse(10.0, 6.0), scale);
        let (len, area) = measured(&outline);
        let mut topo = Topology::new();
        let solid = prism(&mut topo, &outline, &[], 0.0, 8.0 * scale);
        let edges = rim(&topo, solid, 8.0 * scale, 20.0 * scale);
        let to = Mat4::translation(far, -0.7 * far, 0.4 * far) * turn;
        transform_solid(&mut topo, solid, &to).unwrap();
        let (t, w) = (1.5 * scale, scale);
        let case = format!("{scale} times, {far} out");
        let adjacency = topo.build_adjacency(solid).unwrap();
        let first = adjacency.faces_for_edge(edges[0])[0];
        let cap = topo.face(first).unwrap().surface().is_planar();
        let (d1, d2) = if cap { (t, w) } else { (w, t) };
        match chamfer_asymmetric(&mut topo, solid, &edges, d1, d2) {
            Ok(made) => {
                let volume = area.mul_add(8.0 * scale, -taken(len, t, w, true));
                check(&topo, made, volume, &case);
            }
            Err(e) => assert!(!must, "{case}: {e}"),
        }
    }
}

/// The rim as one closed edge, whose wall is closed by its own seam.
#[test]
fn an_outline_of_one_edge_is_chamfered() {
    let quarters = ellipse(10.0, 6.0);
    let (len, area) = measured(&quarters);
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for seg in &quarters {
        let Seg::Curve(curve) = seg else { panic!() };
        points.extend_from_slice(&curve.control_points()[..2]);
        weights.extend_from_slice(&curve.weights()[..2]);
    }
    points.push(points[0]);
    weights.push(1.0);
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let up = Vec3::new(0.0, 0.0, 1.0);
    let high: Vec<_> = points.iter().map(|&p| p + up * 8.0).collect();

    let mut topo = Topology::new();
    let curve = |points: &[Point3]| {
        let curve = NurbsCurve::new(2, knots.clone(), points.to_vec(), weights.clone());
        EdgeCurve::NurbsCurve(curve.unwrap())
    };
    let ends = [points[0], high[0]].map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
    let mut rims = [&points, &high].into_iter().zip(ends).map(|(points, v)| {
        let mut edge = Edge::new(v, v, curve(points));
        edge.set_trim(Some((0.0, 4.0)));
        topo.add_edge(edge)
    });
    let (low_rim, high_rim) = (rims.next().unwrap(), rims.next().unwrap());
    drop(rims);
    let seam = topo.add_edge(Edge::new(ends[0], ends[1], EdgeCurve::Line));
    let net = points
        .iter()
        .zip(&high)
        .map(|(&a, &b)| vec![a, b])
        .collect();
    let wall = NurbsSurface::new(
        2,
        1,
        knots.clone(),
        vec![0.0, 0.0, 1.0, 1.0],
        net,
        weights.iter().map(|&w| vec![w, w]).collect(),
    )
    .unwrap();
    let mut face = |uses: &[(EdgeId, bool)], surface: FaceSurface| {
        let uses = uses.iter().map(|&(id, on)| OrientedEdge::new(id, on));
        let wire = topo.add_wire(Wire::new(uses.collect(), true).unwrap());
        topo.add_face(Face::new(wire, Vec::new(), surface))
    };
    let around = [
        (low_rim, true),
        (seam, true),
        (high_rim, false),
        (seam, false),
    ];
    let faces = vec![
        face(&around, FaceSurface::Nurbs(wall)),
        face(
            &[(low_rim, false)],
            FaceSurface::Plane {
                normal: -up,
                d: 0.0,
            },
        ),
        face(
            &[(high_rim, true)],
            FaceSurface::Plane { normal: up, d: 8.0 },
        ),
    ];
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let solid = topo.add_solid(Solid::new(shell, Vec::new()));
    check(&topo, solid, 8.0 * area, "blank of one edge");
    let made = asymmetric(&mut topo, solid, &[high_rim], 1.0, 2.0).unwrap();
    let volume = area.mul_add(8.0, -taken(len, 1.0, 2.0, true));
    check(&topo, made, volume, "one edge");
}

/// Every plane stored about its other normal, its face marked reversed.
#[test]
fn faces_stored_the_other_way_round_change_nothing() {
    let outline = ellipse(10.0, 6.0);
    let (len, area) = measured(&outline);
    let mut topo = Topology::new();
    let solid = prism(&mut topo, &outline, &[], 0.0, 8.0);
    let edges = rim(&topo, solid, 8.0, 20.0);
    for id in solid_faces(&topo, solid).unwrap() {
        let face = topo.face(id).unwrap().clone();
        let FaceSurface::Plane { normal, d } = *face.surface() else {
            continue;
        };
        let uses = topo.wire(face.outer_wire()).unwrap().edges().to_vec();
        let uses = uses
            .into_iter()
            .rev()
            .map(|used| OrientedEdge::new(used.edge(), !used.is_forward()))
            .collect();
        topo.replace_boundary_wire(face.outer_wire(), Wire::new(uses, true).unwrap())
            .unwrap();
        let data = topo.face_mut(id).unwrap();
        data.set_surface(FaceSurface::Plane {
            normal: -normal,
            d: -d,
        });
        data.set_reversed(!face.is_reversed());
    }
    let made = asymmetric(&mut topo, solid, &edges, 1.0, 2.0).unwrap();
    let volume = area.mul_add(8.0, -taken(len, 1.0, 2.0, true));
    check(&topo, made, volume, "turned over");
}

/// No call bevels an edge it was not given: part of an outline is refused with
/// nothing changed, all of it is built, and a closed edge is all of its own.
#[test]
fn part_of_an_outline_is_refused_by_every_call() {
    let outline = ellipse(10.0, 6.0);
    let (len, area) = measured(&outline);
    let volume = area.mul_add(8.0, -taken(len, 1.0, 1.0, true));
    let mut topo = Topology::new();
    let solid = prism(&mut topo, &outline, &[], 0.0, 8.0);
    let edges = rim(&topo, solid, 8.0, 20.0);
    let (image, slots) = (arena(&topo, solid), counts(&topo));
    for part in [&edges[..1], &edges[1..3], &edges[..3]] {
        // The planar calls name what stopped them, as they did before.
        for (call, got) in [
            ("chamfer", chamfer(&mut topo, solid, part, 1.0)),
            ("asymmetric", asymmetric(&mut topo, solid, part, 1.0, 1.0)),
            ("uneven", asymmetric(&mut topo, solid, part, 1.0, 2.0)),
        ] {
            let error = got.expect_err(call);
            assert!(
                matches!(error, OperationsError::Unsupported { .. }),
                "{call} of {}: {error}",
                part.len()
            );
        }
        let error = chamfer_v2(&mut topo, solid, part, 1.0, 1.0).err();
        assert!(
            matches!(&error, Some(OperationsError::ChamferTangentChainRequired { chain, .. })
                if chain.len() == 4),
            "{error:?}"
        );
        assert_eq!(counts(&topo), slots, "a refusal left something behind");
        assert_eq!(arena(&topo, solid), image, "a refusal changed the solid");
    }

    let input = solid_faces(&topo, solid).unwrap();
    let made = chamfer_v2(&mut topo, solid, &edges, 1.0, 1.0).unwrap();
    check(&topo, made.solid, volume, "all named");
    let origins = made.face_origins.unwrap();
    assert_eq!(origins.survived.len(), input.len());
    assert_eq!(origins.created.len(), 4);
    assert!(origins.created.iter().all(|(_, from)| from.len() == 2));
    let chained = chamfer_v2_tangent_chain(&mut topo, solid, &edges[..1], 1.0, 1.0).unwrap();
    check(&topo, chained.solid, volume, "chained");
    let even = chamfer(&mut topo, solid, &edges, 1.0).unwrap();
    check(&topo, even, volume, "chamfer");
}

/// The solid as the arena document writes it.
fn arena(topo: &Topology, solid: SolidId) -> Vec<u8> {
    remus_io::arena_io::serialize_solid(topo, solid).unwrap()
}

fn counts(topo: &Topology) -> [usize; 9] {
    [
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_wires(),
        topo.num_faces(),
        topo.num_shells(),
        topo.num_solids(),
        topo.num_loops(),
        topo.num_coedges(),
        topo.num_pcurves(),
    ]
}

/// `t` across the cap and `w` down the wall, whichever face comes first.
fn asymmetric(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    t: f64,
    w: f64,
) -> Result<SolidId, OperationsError> {
    let adjacency = topo.build_adjacency(solid).unwrap();
    let first = adjacency.faces_for_edge(edges[0])[0];
    let is_cap = cap_like(topo, first);
    let (d1, d2) = if is_cap { (t, w) } else { (w, t) };
    chamfer_asymmetric(topo, solid, edges, d1, d2)
}

fn cap_like(topo: &Topology, face: FaceId) -> bool {
    matches!(topo.face(face).unwrap().surface(), FaceSurface::Plane { normal, .. }
        if normal.z().abs() > 0.99)
}
