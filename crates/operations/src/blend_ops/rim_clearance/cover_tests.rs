//! The covers against the search they spare: what they bound, that no verdict
//! changes with them, and what a touching face costs.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::cell::{Cell, RefCell};
use std::f64::consts::{FRAC_1_SQRT_2, SQRT_2};

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{face_edges, solid_edges};
use remus_topology::face::Face;
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::Wire;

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

/// The cone faces of a solid with no seam: their rim alone bounds them, as it
/// does a cap that a cut or an import leaves, and no edge reaches the apex.
fn without_seams(topo: &mut Topology, solid: SolidId) {
    for face in solid_faces(topo, solid).unwrap() {
        if !matches!(topo.face(face).unwrap().surface(), FaceSurface::Cone(_)) {
            continue;
        }
        let outer = topo.face(face).unwrap().outer_wire();
        let uses = topo.wire(outer).unwrap().edges().to_vec();
        let rim: Vec<_> = uses
            .iter()
            .filter(|used| !matches!(topo.edge(used.edge()).unwrap().curve(), EdgeCurve::Line))
            .copied()
            .collect();
        assert!(rim.len() < uses.len());
        let rim = topo.add_wire(Wire::new(rim, true).unwrap());
        topo.set_face_boundary_wires(face, rim, vec![]).unwrap();
    }
}

/// A cone's tip or a ball on a stem, reaching `by` past the middle of the
/// band of a rim of radius 2, which lies `middle` from the rim's corner:
/// standing out of a wall beside a boss's foot, or (`hollow`) as a pit from
/// the side of a plate towards a drill's mouth.
fn capped(topo: &mut Topology, middle: f64, by: f64, ball: bool, hollow: bool) -> SolidId {
    let side = if hollow { -1.0 } else { 1.0 };
    let along =
        rotation_degrees(Vec3::new(0.0, 1.0, 0.0), 90.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
    let half = middle * FRAC_1_SQRT_2;
    let (tip, at, radius) = if ball {
        let away = 2.2 * half;
        let radius = (away - half).mul_add(SQRT_2, by);
        let tip = make_sphere(topo, radius, 16).unwrap();
        (tip, [2.0 + away, away], radius)
    } else {
        let tip = make_cone(topo, 0.0, 0.7 * half, 1.5).unwrap();
        transform_solid(topo, tip, &along).unwrap();
        (tip, [by.mul_add(-SQRT_2, 2.0 + half), half], 0.7 * half)
    };
    let place = Mat4::translation(at[0], 0.0, side * at[1]);
    transform_solid(topo, tip, &place).unwrap();
    let from = if ball { at[0] } else { at[0] + 1.0 };
    let stem = make_cylinder(topo, radius * 0.4, 11.0 - from).unwrap();
    let place = Mat4::translation(from, 0.0, side * at[1]) * along;
    transform_solid(topo, stem, &place).unwrap();
    let tool = boolean(topo, BooleanOp::Fuse, tip, stem).unwrap();
    if hollow {
        return drilled(topo, |_| tool);
    }
    let plate = block(topo, [-10.0, -10.0, -3.0], [12.0, 10.0, 0.0]);
    let boss = rod(topo, 2.0, -1.0, 9.0);
    let wall = block(topo, [9.0, -10.0, -1.0], [12.0, 10.0, 9.0]);
    let base = boolean(topo, BooleanOp::Fuse, plate, boss).unwrap();
    let base = boolean(topo, BooleanOp::Fuse, base, wall).unwrap();
    boolean(topo, BooleanOp::Fuse, base, tool).unwrap()
}

/// A body and the blends of its rim of radius 2 to judge.
struct Judged {
    what: String,
    topo: Topology,
    solid: SolidId,
    /// Read with its neighbours as NURBS faces too.
    whole: bool,
    size: f64,
    /// Fillets for `true`, chamfers for `false`.
    fillets: &'static [bool],
}

/// Bodies whose neighbours reach the band, miss it by a thousandth, or end it:
/// each is judged with covers as it is without them.
#[test]
fn covers_change_no_verdict() {
    let lie = rotation_degrees(Vec3::new(1.0, 0.0, 0.0), 90.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
    let mut bodies: Vec<Judged> = Vec::new();
    // A chamfer of 3 is 2 deep at x = 3, and a fillet of 3 is 0.764 deep. A
    // cross hole reaches the chamfer at 2.1213, the fillet at 2.2929.
    for by in [-0.3, -0.001, 0.001, 0.3] {
        for depth in [2.0, 0.763_932] {
            let mut topo = Topology::new();
            let top = depth + by;
            let solid = drilled(&mut topo, |topo| {
                block(topo, [3.0, -2.0, -top - 1.0], [11.0, 2.0, -top])
            });
            bodies.push(Judged {
                what: format!("pocket {top} down"),
                topo,
                solid,
                whole: true,
                size: 3.0,
                fillets: &[true, false],
            });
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
            bodies.push(Judged {
                what: format!("cross hole {radius}"),
                topo,
                solid,
                whole: true,
                size: 3.0,
                fillets: &[true, false],
            });
        }
        // A notch, half a rim, with a pocket behind it.
        let mut topo = Topology::new();
        let solid = drilled(&mut topo, |topo| {
            block(topo, [0.0, -11.0, -10.0], [11.0, 11.0, 1.0])
        });
        let top = 2.0 + by;
        let pocket = block(&mut topo, [-11.0, -2.0, -top - 1.0], [-3.0, 2.0, -top]);
        let solid = boolean(&mut topo, BooleanOp::Cut, solid, pocket).unwrap();
        bodies.push(Judged {
            what: format!("notch, pocket {top} down"),
            topo,
            solid,
            whole: false,
            size: 3.0,
            fillets: &[true, false],
        });
    }

    // Caps: faces that hold a point their edges do not reach. The middle of a
    // band is nearer its corner under a fillet than under a chamfer.
    for by in [-0.1, -0.001, 0.001, 0.1] {
        for (ball, hollow) in [(false, false), (false, true), (true, false), (true, true)] {
            // At half the size the ring is not a wide one.
            for size in [1.5, 3.0] {
                for (fillets, middle) in [(&[true], SQRT_2 - 1.0), (&[false], FRAC_1_SQRT_2)] {
                    let mut topo = Topology::new();
                    let solid = capped(&mut topo, middle * size, by, ball, hollow);
                    without_seams(&mut topo, solid);
                    let what = format!("cap, ball {ball} hollow {hollow} size {size} by {by}");
                    bodies.push(Judged {
                        what,
                        topo,
                        solid,
                        whole: false,
                        size,
                        fillets,
                    });
                }
            }
        }
    }

    let (mut checks, mut refused) = (0, 0);
    let mut caps = [0, 0];
    for case in bodies {
        let Judged {
            what,
            topo,
            solid,
            whole,
            size,
            fillets,
        } = case;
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
            for &fillet in fillets {
                let found = compared(|| {
                    let mut topo = topo.clone();
                    // Whether it is built is the integration tests' matter.
                    let _ = if fillet {
                        fillet_v2(&mut topo, solid, &edges, size)
                    } else {
                        chamfer_v2(&mut topo, solid, &edges, size, size)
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
                    if what.starts_with("cap") {
                        caps[usize::from(!check.with.is_empty())] += 1;
                    }
                }
            }
        }
    }
    assert!(
        checks >= 40 && refused >= 15 && checks - refused >= 15,
        "{checks} checks, {refused} refused"
    );
    assert!(
        caps[0] >= 8 && caps[1] >= 8,
        "caps left standing and refused: {caps:?}"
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

/// A closed edge round `axis` through every point at `height` along it.
fn ring_edge(topo: &mut Topology, axis: Vec3, height: f64, radius: f64) -> EdgeId {
    let centre = Point3::new(0.0, 0.0, 0.0) + axis * height;
    let circle = Circle3D::new(centre, axis, radius).unwrap();
    let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
    let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
    edge.set_trim(Some((0.0, TAU)));
    topo.add_edge(edge)
}

/// A face whose rims are bare circles about the z axis, with no seam: the
/// first is its outer wire and any other an inner one.
fn rimmed(
    topo: &mut Topology,
    surface: FaceSurface,
    rims: &[(f64, f64, bool)],
    reversed: bool,
) -> FaceId {
    let mut wires: Vec<_> = rims
        .iter()
        .map(|&(height, radius, forward)| {
            let edge = ring_edge(topo, Vec3::new(0.0, 0.0, 1.0), height, radius);
            topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap())
        })
        .collect();
    let outer = wires.remove(0);
    topo.add_face(if reversed {
        Face::new_reversed(outer, wires, surface)
    } else {
        Face::new(outer, wires, surface)
    })
}

/// Faces that reach past their edges, or whose edges only wind round them:
/// cone caps on either side of the apex, sphere caps smaller and larger than
/// a half, a NURBS dome with a pole, and bands of every carrier.
fn seamless(topo: &mut Topology) -> Vec<(&'static str, FaceId)> {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let cone = ConicalSurface::new(origin, up, 0.4).unwrap();
    let out = |height: f64| height.abs() / 0.4_f64.tan();
    let sphere = SphericalSurface::new(origin, 2.5).unwrap();
    let dome = sphere.to_nurbs().unwrap();
    let tube = ToroidalSurface::new(origin, 4.0, 1.0).unwrap();
    let wall = CylindricalSurface::new(origin, up, 2.0).unwrap();
    let mut faces = Vec::new();
    for reversed in [false, true] {
        // Whichever way a rim runs, and so whichever side of it is meant.
        for forward in [false, true] {
            let mut add = |name, surface, rims: &[(f64, f64)]| {
                let rims: Vec<_> = rims
                    .iter()
                    .enumerate()
                    .map(|(k, &(height, radius))| (height, radius, forward == (k == 0)))
                    .collect();
                faces.push((name, rimmed(topo, surface, &rims, reversed)));
            };
            add(
                "cone cap",
                FaceSurface::Cone(cone.clone()),
                &[(2.0, out(2.0))],
            );
            add(
                "lower cone cap",
                FaceSurface::Cone(cone.clone()),
                &[(-2.0, out(2.0))],
            );
            add(
                "cone band",
                FaceSurface::Cone(cone.clone()),
                &[(2.0, out(2.0)), (0.7, out(0.7))],
            );
            add(
                "sphere cap",
                FaceSurface::Sphere(sphere.clone()),
                &[(1.5, 2.0)],
            );
            add("dome", FaceSurface::Nurbs(dome.clone()), &[(0.0, 2.5)]);
            add(
                "sphere band",
                FaceSurface::Sphere(sphere.clone()),
                &[(1.5, 2.0), (-0.7, 2.4)],
            );
            add(
                "torus band",
                FaceSurface::Torus(tube.clone()),
                &[(0.0, 5.0), (1.0, 4.0)],
            );
            add(
                "cylinder band",
                FaceSurface::Cylinder(wall.clone()),
                &[(1.5, 2.0), (-1.0, 2.0)],
            );
        }
    }
    faces
}

/// A cap holds its apex or pole, which no edge comes near: every answer lies
/// in the cover, and no ring is proven clear that the search finds crossed.
#[test]
fn a_face_is_read_past_its_edges() {
    let mut topo = Topology::new();
    let faces = seamless(&mut topo);
    let mut kept_out = DetHashMap::<&str, usize>::default();
    for &(name, face) in &faces {
        let mut draw = Draw(543);
        let cover = Cover::of(&topo, face).unwrap().unwrap();
        let mut answers = 0;
        for _ in 0..300 {
            let [a, b, c] = [0; 3].map(|_| draw.between(-5.0, 5.0));
            // A trim that cannot be read is the search's matter.
            if let Ok(Some((_, found))) = point_to_face(&topo, Point3::new(a, b, c), face) {
                answers += 1;
                assert!(cover.holds(found), "{name}: {found:?} is in no piece");
            }
        }
        assert!(answers > 0, "{name}");
        // Small rings all about the surface near the axis and out to the rim.
        for case in 0..60 {
            let [x, y] = [0; 2].map(|_| draw.between(-3.0, 3.0));
            let z = draw.between(-2.2, 2.2);
            let near = point_to_face(&topo, Point3::new(x, y, z), face);
            let Ok(Some((_, near))) = near else { continue };
            let (inner, size) = (draw.between(0.0, 1.0), draw.between(0.05, 0.6));
            let up = if case % 2 == 0 { size } else { -size };
            let along = draw.between(-0.2, 1.0) * up;
            let ring = Ring {
                frame: Frame {
                    origin: near
                        - Vec3::new(draw.between(0.0, 1.1).mul_add(size, inner), 0.0, along),
                    axis: Vec3::new(0.0, 0.0, 1.0),
                    x: Vec3::new(1.0, 0.0, 0.0),
                    y: Vec3::new(0.0, 1.0, 0.0),
                },
                corners: [[inner, 0.0], [inner + size, 0.0], [inner, up]],
                ball: None,
                sweep: None,
                wide: false,
            };
            // Where nothing is proven the search runs as it does alone.
            if cover.may_enter(&topo, None, &ring, DEPTH * ring.thinner_side(), 32) {
                continue;
            }
            *kept_out.entry(name).or_default() += 1;
            let mut alone = Covers {
                unread: true,
                ..Covers::default()
            };
            let found = ring.reached_by(&topo, face, false, &mut alone);
            assert!(
                !matches!(found, Reach::Crosses(_)),
                "{name}, case {case}: {found:?} is inside"
            );
        }
    }
    assert_eq!(kept_out.len(), 8, "{kept_out:?}");
}

/// The case the review of the covers found: a ring in a cone cap between its
/// rim and its apex, reached 0.0004 deep.
#[test]
fn a_ring_between_a_cone_caps_rim_and_its_apex_is_entered() {
    let mut topo = Topology::new();
    let cone =
        ConicalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.4).unwrap();
    let rim = [(2.0, 2.0 / 0.4_f64.tan(), true)];
    for reversed in [false, true] {
        let face = rimmed(&mut topo, FaceSurface::Cone(cone.clone()), &rim, reversed);
        // Its corner lies 0.0004 past the cone's generator, square to it.
        let (sin, cos) = 0.4_f64.sin_cos();
        let size = 0.2;
        let deep = 0.0004 / sin.min(cos);
        let at = [1.0 / 0.4_f64.tan(), 1.0];
        let ring = Ring {
            frame: Frame {
                origin: Point3::new(0.0, 0.0, 0.0),
                axis: Vec3::new(0.0, 0.0, 1.0),
                x: Vec3::new(1.0, 0.0, 0.0),
                y: Vec3::new(0.0, 1.0, 0.0),
            },
            corners: [
                [at[0] - deep, at[1]],
                [at[0] - deep + size, at[1]],
                [at[0] - deep, at[1] - size],
            ],
            ball: None,
            sweep: Some((0.2, 1.0)),
            wide: false,
        };
        for unread in [true, false] {
            let mut covers = Covers {
                unread,
                ..Covers::default()
            };
            let found = ring.reached_by(&topo, face, false, &mut covers);
            assert!(matches!(found, Reach::Crosses(_)), "{unread}: {found:?}");
        }
    }
}

/// The case the re-check of the covers found: a cone cap as tall as its
/// tolerance, whose side of the apex the widened heights do not tell.
#[test]
fn a_cone_cap_as_small_as_its_tolerance_is_left_to_the_search() {
    let mut topo = Topology::new();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let cone = ConicalSurface::new(Point3::new(0.0, 0.0, 0.0), up, 0.4).unwrap();
    let (tan, size) = (0.4_f64.tan(), 1e-8);
    let deep = 2e-11 / 0.4_f64.sin();
    let out = 3.5e-8 / tan - deep;
    let mut crossed = 0;
    for reversed in [false, true] {
        for rim in [-1e-7, 1e-7] {
            let face = rimmed(
                &mut topo,
                FaceSurface::Cone(cone.clone()),
                &[(rim, 1e-7 / tan, true)],
                reversed,
            );
            for axis in [up, -up] {
                let x = Vec3::new(1.0, 0.0, 0.0);
                let ring = Ring {
                    frame: Frame {
                        origin: Point3::new(0.0, 0.0, 0.0),
                        axis,
                        x,
                        y: axis.cross(x),
                    },
                    corners: [[out, 3.5e-8], [out + size, 3.5e-8], [out, 3.5e-8 - size]],
                    ball: None,
                    sweep: Some((0.2, 1.0)),
                    wide: false,
                };
                let [alone, covered] = [true, false].map(|unread| {
                    let mut covers = Covers {
                        unread,
                        ..Covers::default()
                    };
                    ring.reached_by(&topo, face, false, &mut covers)
                });
                assert_eq!(
                    format!("{alone:?}"),
                    format!("{covered:?}"),
                    "rim at {rim}, axis {axis:?}"
                );
                crossed += usize::from(matches!(alone, Reach::Crosses(_)));
            }
        }
    }
    assert!(crossed >= 4, "only {crossed} rings were crossed");
}

/// What a tolerance could decide wrongly is held on both sides or not at all.
#[test]
fn no_cover_rests_on_a_tolerance() {
    let mut topo = Topology::new();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let steep = |angle: f64| FaceSurface::Cone(ConicalSurface::new(origin, up, angle).unwrap());
    let on = |angle: f64, height: f64, turn: f64| {
        let (sin, cos) = turn.sin_cos();
        let out = height / angle.tan();
        Point3::new(out * cos, out * sin, height)
    };
    let polygon = |topo: &mut Topology, surface: FaceSurface, corners: &[(Point3, f64)]| {
        let corners: Vec<_> = corners
            .iter()
            .map(|&(p, tolerance)| topo.add_vertex(Vertex::new(p, tolerance)))
            .collect();
        let edges = (0..corners.len())
            .map(|i| {
                let next = corners[(i + 1) % corners.len()];
                let edge = topo.add_edge(Edge::new(corners[i], next, EdgeCurve::Line));
                OrientedEdge::new(edge, true)
            })
            .collect();
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(Face::new(wire, Vec::new(), surface))
    };
    let covered = |topo: &Topology, face| Cover::of(topo, face).unwrap();

    // A wide cone so flat that its whole height is within the tolerance.
    let flat = 5e-9_f64;
    let face = rimmed(
        &mut topo,
        steep(flat),
        &[(10.0 * flat.tan(), 10.0, true)],
        false,
    );
    assert!(covered(&topo, face).is_none(), "a flat cone");

    // A cap that passes the apex by less than its tolerance is held there.
    let low = [(origin + up * -5e-8, 1e-7)];
    let high = [0.0, 2.0, 4.0].map(|turn| (on(0.4, 2.0, turn), 1e-7));
    let face = polygon(&mut topo, steep(0.4), &[&high[..], &low[..]].concat());
    let cover = covered(&topo, face).unwrap();
    assert!(cover.holds(on(0.4, -5e-8, 1.0)) && cover.holds(on(0.4, 1.0, 5.0)));

    // A thin needle's wire passes the axis on a side its tolerance does not
    // tell, and a loose vertex may be the apex though its edges are not.
    for (angle, corners) in [
        (
            1.57,
            [(1.0, 0.0), (1.0, 0.5), (2.0, 0.2)].map(|(h, t)| (on(1.57, h, t), 1e-3)),
        ),
        (
            0.4,
            [
                (on(0.4, 0.05, 0.0), 0.2),
                (on(0.4, 2.0, 0.3), 1e-7),
                (on(0.4, 2.0, 0.0), 1e-7),
            ],
        ),
    ] {
        let face = polygon(&mut topo, steep(angle), &corners);
        let cover = covered(&topo, face).unwrap();
        assert!(cover.holds(on(angle, 0.01, 2.0)), "half-angle {angle}");
    }

    // Nothing says which wire of a face is its rim.
    let rim = ring_edge(&mut topo, up, 2.0, 2.0 / 0.4_f64.tan());
    let rim = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap());
    let hole = [(1.0, 0.0), (1.2, 0.0), (1.2, 0.3)].map(|(h, t)| (on(0.4, h, t), 1e-7));
    let hole = polygon(&mut topo, steep(0.4), &hole);
    let hole = topo.face(hole).unwrap().outer_wire();
    let face = topo.add_face(Face::new(hole, vec![rim], steep(0.4)));
    assert!(covered(&topo, face).unwrap().holds(on(0.4, 0.1, 2.0)));

    // A sliver whose longest edge stands on its plane gives no direction.
    let plane = FaceSurface::Plane { normal: up, d: 0.0 };
    let sliver = [[0.0, 0.0, 0.0], [3e-24, 0.0, 9e-8], [0.0, 2e-8, 9e-8]]
        .map(|[x, y, z]| (Point3::new(x, y, z), 1e-7));
    let face = polygon(&mut topo, plane, &sliver);
    let cover = covered(&topo, face).unwrap();
    for (corner, _) in sliver {
        let foot = Point3::new(corner.x(), corner.y(), 0.0);
        assert!(cover.holds(foot), "{foot:?}");
    }

    // A span between two knots that count as one, though it is 5 long.
    let row = |x: f64| [0.0, 1.0].map(|y| Point3::new(x, y, 0.0)).to_vec();
    let sheet = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 5e-16, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![row(0.0), row(5.0), row(6.0)],
        vec![vec![1.0; 2]; 3],
    )
    .unwrap();
    let square = [[0.0, 0.0], [6.0, 0.0], [6.0, 1.0], [0.0, 1.0]]
        .map(|[x, y]| (Point3::new(x, y, 0.0), 1e-7));
    let face = polygon(&mut topo, FaceSurface::Nurbs(sheet), &square);
    assert!(covered(&topo, face).is_none(), "a span no wider than 5e-16");

    // A ring no thicker than the rounding where it lies is never left out.
    let solid = block(&mut topo, [0.0; 3], [1.0; 3]);
    let face = solid_faces(&topo, solid).unwrap()[0];
    let cover = covered(&topo, face).unwrap();
    for size in [0.0, 1e-9] {
        let ring = Ring {
            frame: Frame {
                origin: Point3::new(1e6, 0.0, 0.0),
                axis: up,
                x: Vec3::new(1.0, 0.0, 0.0),
                y: Vec3::new(0.0, 1.0, 0.0),
            },
            corners: [[1.0, 0.0], [1.0 + size, 0.0], [1.0, size]],
            ball: None,
            sweep: None,
            wide: false,
        };
        assert!(cover.may_enter(&topo, None, &ring, DEPTH * ring.thinner_side(), 32));
    }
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
