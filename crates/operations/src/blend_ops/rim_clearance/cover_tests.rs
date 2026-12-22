//! The covers against the search they spare: what they bound, that no verdict
//! changes with them, and what a touching face costs.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::cell::{Cell, RefCell};

use remus_math::mat::Mat4;
use remus_math::nurbs::surface::NurbsSurface;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{face_edges, solid_edges};
use remus_topology::solid::SolidId;

use super::*;
use crate::blend_ops::{chamfer_v2, fillet_v2};
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use crate::transform::{rotation_degrees, transform_solid};

thread_local! {
    static QUERIES: Cell<usize> = const { Cell::new(0) };
    /// What each check found while [`compared`] ran, with covers and without.
    static CHECKS: RefCell<Option<Vec<Check>>> = const { RefCell::new(None) };
}

struct Check {
    with: String,
    without: String,
    /// Queries taken with covers and without.
    queries: [usize; 2],
}

pub(super) fn count_query() {
    QUERIES.set(QUERIES.get() + 1);
}

/// Inside [`compared`], run the check on `result` with covers and without.
pub(super) fn compare(topo: &Topology, operation: &'static str, result: &BlendResult) {
    if CHECKS.with_borrow(Option::is_none) {
        return;
    }
    let run = |covers: Covers| {
        QUERIES.set(0);
        let verdict = refuse_crossings(topo, operation, result, covers);
        let verdict = verdict.err().map_or_else(String::new, |e| e.to_string());
        (verdict, QUERIES.get())
    };
    let (with, few) = run(Covers::default());
    let (without, many) = run(Covers {
        unread: true,
        ..Covers::default()
    });
    CHECKS.with_borrow_mut(|checks| {
        checks.as_mut().unwrap().push(Check {
            with,
            without,
            queries: [few, many],
        });
    });
}

/// Every check `blend` makes that has a ring to search.
fn compared(blend: impl FnOnce()) -> Vec<Check> {
    CHECKS.set(Some(Vec::new()));
    blend();
    let checks = CHECKS.take().unwrap();
    checks.into_iter().filter(|c| c.queries[1] > 0).collect()
}

fn block(topo: &mut Topology, lo: [f64; 3], hi: [f64; 3]) -> SolidId {
    let solid = make_box(topo, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).unwrap();
    transform_solid(topo, solid, &Mat4::translation(lo[0], lo[1], lo[2])).unwrap();
    solid
}

fn rod(topo: &mut Topology, radius: f64, z0: f64, z1: f64) -> SolidId {
    let solid = make_cylinder(topo, radius, z1 - z0).unwrap();
    transform_solid(topo, solid, &Mat4::translation(0.0, 0.0, z0)).unwrap();
    solid
}

/// The arcs of radius 2 at `z = 0`.
fn rims(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(c)
                if (c.radius() - 2.0).abs() < 1e-9 && c.center().z().abs() < 1e-9)
        })
        .collect()
}

/// A 30 x 18 x 26 block with a boss of radius 6 and height 35 standing on its
/// corner edge, and the five edges where the two meet and the block's top runs
/// into them.
fn boss_on_a_corner(topo: &mut Topology) -> (SolidId, Vec<EdgeId>) {
    let block = make_box(topo, 30.0, 18.0, 26.0).unwrap();
    let boss = make_cylinder(topo, 6.0, 35.0).unwrap();
    let solid = boolean(topo, BooleanOp::Fuse, boss, block).unwrap();
    let zero = |x: f64| x.abs() < 1e-9;
    let edges = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let [p, q] = [data.start(), data.end()].map(|v| topo.vertex(v).unwrap().point());
            let on_top = zero(p.z() - 26.0) && zero(q.z() - 26.0);
            let on_side = (zero(p.x()) && zero(q.x())) || (zero(p.y()) && zero(q.y()));
            let upright = zero(p.x() - q.x()) && zero(p.y() - q.y());
            let on_boss = [p, q]
                .iter()
                .all(|p| zero(p.x().hypot(p.y()) - 6.0) && p.x() > -1e-9 && p.y() > -1e-9);
            match data.curve() {
                EdgeCurve::Circle(_) => on_top && on_boss,
                EdgeCurve::Line => {
                    (on_top && on_side) || (upright && on_boss && p.z().max(q.z()) < 27.0)
                }
                EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => false,
            }
        })
        .collect();
    (solid, edges)
}

/// The part whose rebuild #2925 made thirteen times slower. Its band ends on
/// planes, cylinders and the two smooth corners, all of which only touch the
/// ring, and each of them took the search's whole budget.
#[test]
fn faces_a_band_ends_on_are_settled_without_a_search() {
    let mut topo = Topology::new();
    let (solid, edges) = boss_on_a_corner(&mut topo);
    assert_eq!(edges.len(), 5);
    let checks = compared(|| {
        crate::blend_ops::fillet_cascade(&mut topo, solid, &edges, 5.0).unwrap();
    });
    assert!(!checks.is_empty());
    let mut queries = [0, 0];
    for check in &checks {
        assert_eq!(check.with, check.without);
        queries = [0, 1].map(|k| queries[k] + check.queries[k]);
    }
    let [with, without] = queries;
    assert!(
        without > 6 * QUERIES_PER_FACE,
        "the part no longer has faces that only touch the ring: {without} queries"
    );
    assert!(with < 200, "{with} queries, {without} without covers");
}
const QUERIES_PER_FACE: usize = super::QUERIES;

/// Every neighbour of the bands of a result as a NURBS face: a cylinder as
/// its exact rational carrier, a plane as a biquadratic patch.
fn freeform(topo: &Topology, solid: SolidId, supports: &[FaceId]) -> Topology {
    let mut out = topo.clone();
    for face in solid_faces(topo, solid).unwrap() {
        if supports.contains(&face) {
            continue;
        }
        let mut points = Vec::new();
        for edge in face_edges(topo, face).unwrap() {
            let bound = edge_span_bound(topo, edge).unwrap().aabb();
            points.extend([bound.min, bound.max]);
        }
        let range = |axis: Vec3, origin: Point3| {
            points
                .iter()
                .map(|&p| axis.dot(p - origin))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), x| {
                    (low.min(x), high.max(x))
                })
        };
        let surface = match topo.face(face).unwrap().surface() {
            FaceSurface::Cylinder(c) => {
                let (low, high) = range(c.axis(), c.origin());
                c.to_nurbs(low, high).unwrap()
            }
            &FaceSurface::Plane { normal, d } => {
                let foot = Point3::new(0.0, 0.0, 0.0) + normal * d;
                let across = if normal.x().abs() < 0.6 {
                    Vec3::new(1.0, 0.0, 0.0)
                } else {
                    Vec3::new(0.0, 1.0, 0.0)
                };
                let x = normal.cross(across).normalize().unwrap();
                let y = normal.cross(x);
                let (xs, ys) = (range(x, foot), range(y, foot));
                let at = |(low, high): (f64, f64), k: u32| low + (high - low) * f64::from(k) / 2.0;
                let net = (0..3)
                    .map(|i| {
                        (0..3)
                            .map(|j| foot + x * at(xs, i) + y * at(ys, j))
                            .collect()
                    })
                    .collect();
                let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
                NurbsSurface::new(2, 2, knots.clone(), knots, net, vec![vec![1.0; 3]; 3]).unwrap()
            }
            FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => continue,
        };
        out.face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(surface));
    }
    out
}

/// A drilled plate, and what is taken from it near the drill's mouth.
fn drilled(topo: &mut Topology, away: impl FnOnce(&mut Topology) -> SolidId) -> SolidId {
    let plate = block(topo, [-10.0, -10.0, -9.0], [10.0, 10.0, 0.0]);
    let drill = rod(topo, 2.0, -10.0, 1.0);
    let plate = boolean(topo, BooleanOp::Cut, plate, drill).unwrap();
    let away = away(topo);
    boolean(topo, BooleanOp::Cut, plate, away).unwrap()
}

/// Bodies whose neighbours reach the band, miss it by a thousandth, or end it:
/// each is judged with covers as it is without them.
#[test]
fn covers_change_no_verdict() {
    let lie = rotation_degrees(Vec3::new(1.0, 0.0, 0.0), 90.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
    let mut bodies: Vec<(String, Topology, SolidId, bool)> = Vec::new();
    // A chamfer of 3 is 2 deep at x = 3, and a fillet of 3 is 0.764 deep. A
    // cross hole reaches the chamfer at 2.1213, the fillet at 2.2929.
    for by in [-0.3, -0.001, 0.001, 0.3] {
        for depth in [2.0, 0.763_932] {
            let mut topo = Topology::new();
            let top = depth + by;
            let solid = drilled(&mut topo, |topo| {
                block(topo, [3.0, -2.0, -top - 1.0], [11.0, 2.0, -top])
            });
            bodies.push((format!("pocket {top} down"), topo, solid, true));
        }
        for (radius, x, z) in [(2.1213, 5.0, -3.0), (2.2929, 4.5, -2.5)] {
            let mut topo = Topology::new();
            let radius = radius + by;
            if radius >= -z {
                continue;
            }
            let solid = drilled(&mut topo, |topo| {
                let drill = make_cylinder(topo, radius, 30.0).unwrap();
                let place = Mat4::translation(x, 15.0, z) * lie;
                transform_solid(topo, drill, &place).unwrap();
                drill
            });
            bodies.push((format!("cross hole {radius}"), topo, solid, true));
        }
        // A notch, half a rim, with a pocket behind it.
        let mut topo = Topology::new();
        let solid = drilled(&mut topo, |topo| {
            block(topo, [0.0, -11.0, -10.0], [11.0, 11.0, 1.0])
        });
        let top = 2.0 + by;
        let pocket = block(&mut topo, [-11.0, -2.0, -top - 1.0], [-3.0, 2.0, -top]);
        let solid = boolean(&mut topo, BooleanOp::Cut, solid, pocket).unwrap();
        bodies.push((format!("notch, pocket {top} down"), topo, solid, false));
    }

    let (mut checks, mut refused) = (0, 0);
    for (what, topo, solid, whole) in bodies {
        let edges = rims(&topo, solid);
        assert!(!edges.is_empty(), "{what}");
        let supports: Vec<FaceId> = topo
            .build_adjacency(solid)
            .unwrap()
            .faces_for_edge(edges[0])
            .to_vec();
        // An unproven NURBS neighbour takes the old search a second, so only
        // whole rims, whose bands end on nothing, are read so.
        let curved = whole.then(|| freeform(&topo, solid, &supports));
        for (kind, topo) in [("", Some(topo)), ("freeform ", curved)] {
            let Some(topo) = topo else { continue };
            for fillet in [true, false] {
                let found = compared(|| {
                    let mut topo = topo.clone();
                    // Whether it is built is the integration tests' matter.
                    let _ = if fillet {
                        fillet_v2(&mut topo, solid, &edges, 3.0)
                    } else {
                        chamfer_v2(&mut topo, solid, &edges, 3.0, 3.0)
                    };
                });
                for check in found {
                    assert_eq!(check.with, check.without, "{kind}{what}, fillet {fillet}");
                    // The proofs keep in step with the search, even where they fail.
                    let [with, without] = check.queries;
                    assert!(
                        with <= 3 * without,
                        "{kind}{what}: {with} queries, {without} without covers"
                    );
                    checks += 1;
                    refused += usize::from(!check.with.is_empty());
                }
            }
        }
    }
    assert!(
        checks >= 40 && refused >= 15 && checks - refused >= 15,
        "{checks} checks, {refused} refused"
    );
}

/// A small repeatable source of numbers in `[0, 1)`.
struct Draw(u64);

impl Draw {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        f64::from(u32::try_from(self.0 >> 32).unwrap()) / 4_294_967_296.0
    }

    fn between(&mut self, low: f64, high: f64) -> f64 {
        low + (high - low) * self.next()
    }
}

/// The bound of a net holds every mix of its control points, in wedges of
/// every width, under chamfers and fillets, on either side of the plate.
#[test]
fn no_point_of_a_hull_lies_deeper_than_its_control_points_say() {
    let mut draw = Draw(7);
    let axis = Vec3::new(0.3, -0.7, 0.5).normalize().unwrap();
    let x = axis.cross(Vec3::new(1.0, 0.0, 0.0)).normalize().unwrap();
    let mut inside = 0;
    for round in 0..4000 {
        let size = draw.between(0.2, 5.0);
        let (inner, up) = (
            draw.between(0.0, 4.0),
            if round % 2 == 0 { 1.0 } else { -1.0 },
        );
        let ring = Ring {
            frame: Frame {
                origin: Point3::new(3.0, -4.0, 5.0),
                axis,
                x,
                y: axis.cross(x),
            },
            corners: [[inner, 1.0], [inner + size, 1.0], [inner, 1.0 + up * size]],
            ball: (round % 3 == 0).then_some(([inner + size, 1.0 + up * size], size)),
            sweep: (round % 5 != 0).then(|| (draw.between(-3.0, 3.0), draw.between(0.1, 6.2))),
            wide: false,
        };
        // A net of any extent about a point in or near the ring.
        let about = [
            draw.between(inner, inner + size),
            1.0 + up * draw.between(-0.2, 1.0) * size,
        ];
        let (start, sweep) = ring.sweep.unwrap_or((0.0, TAU));
        let about = ring.point(about, start + sweep * draw.between(-0.1, 1.1));
        let extent = size * 10_f64.powf(draw.between(-4.0, 0.3));
        let net: Vec<Point3> = (0..6)
            .map(|_| {
                let [a, b, c] = [0; 3].map(|_| draw.between(-extent, extent));
                about + Vec3::new(a, b, c)
            })
            .collect();
        let bound = ring.reach_of(&net);
        for _ in 0..40 {
            let weights = [0; 6].map(|_| draw.next().powi(3));
            let total: f64 = weights.iter().sum();
            let point = net
                .iter()
                .zip(weights)
                .fold(about, |p, (&q, w)| p + (q - about) * (w / total));
            let depth = ring.depth(point);
            inside += usize::from(depth > 0.0);
            assert!(
                depth <= bound.max(0.0) + 1e-12,
                "round {round}: {depth} deep, bounded by {bound}"
            );
        }
    }
    assert!(inside > 10_000, "only {inside} points lay in a ring");
}

/// Whatever a query of a face answers with lies in one of its cover's pieces.
#[test]
fn a_cover_holds_every_answer_a_query_gives() {
    let turned = Mat4::translation(400.0, -300.0, 200.0)
        * rotation_degrees(Vec3::new(0.3, -0.7, 0.5), 37.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
    let mut draw = Draw(11);
    let mut kinds = std::collections::BTreeSet::new();
    let mut topo = Topology::new();
    let mut solids = vec![
        make_cylinder(&mut topo, 2.0, 5.0).unwrap(),
        make_cone(&mut topo, 3.0, 1.0, 4.0).unwrap(),
        make_cone(&mut topo, 3.0, 0.0, 4.0).unwrap(),
        make_sphere(&mut topo, 2.5, 16).unwrap(),
        make_torus(&mut topo, 4.0, 1.0, 16).unwrap(),
    ];
    let (post, plate) = (
        rod(&mut topo, 2.0, -1.0, 6.0),
        block(&mut topo, [0.0, -5.0, -3.0], [5.0, 5.0, 3.0]),
    );
    solids.push(boolean(&mut topo, BooleanOp::Fuse, post, plate).unwrap());
    for solid in solids {
        transform_solid(&mut topo, solid, &turned).unwrap();
        for topo in [topo.clone(), freeform(&topo, solid, &[])] {
            for face in solid_faces(&topo, solid).unwrap() {
                kinds.insert(topo.face(face).unwrap().surface().type_tag());
                let cover = Cover::of(&topo, face).unwrap().unwrap();
                for _ in 0..100 {
                    let [a, b, c] = [0; 3].map(|_| draw.between(-6.0, 6.0));
                    let point = turned.mul_point(Point3::new(a, b, c));
                    let Ok(Some((_, nearest))) = point_to_face(&topo, point, face) else {
                        continue;
                    };
                    assert!(
                        cover.holds(nearest),
                        "{:?} of {} is in no piece",
                        nearest,
                        topo.face(face).unwrap().surface().type_tag()
                    );
                }
            }
        }
    }
    assert_eq!(kinds.len(), 6, "{kinds:?}");
}
