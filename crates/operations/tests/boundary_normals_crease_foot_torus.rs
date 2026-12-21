//! Boundary normals and curvatures on the foot of a round run down the
//! crease of two earlier rounds, wider than they are.
//!
//! The two side edges along the top of a 20 × 20 × 10 block (or the floor
//! of a room, its concave twin) are rounded at radius 2 first, then the
//! upright edge between them at `R` past 2. No ball of `R` fits the crease,
//! so the upright round stops at the side balls' height and a radius-2 ball
//! rolls round its end about the upright axis, `R − 2` off it: a spindle
//! torus (ring `R − 2`, tube 2) bounded by two parallels and two meridians.
//! The boundary queries refused that face as having no analytic minimum.
//! They now read it as a rectangle of the carrier's chart and answer from
//! the closed-form nearest point.
//!
//! The expected normals come from the construction alone: the ball centre
//! on its circle about the upright axis and the tube direction from it.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_math::mat::Mat4;
use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::blend_ops::fillet_cascade_mitered;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::distance::{
    nearest_boundary_curvatures, point_to_edge, solid_boundary_normals,
};
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// The side rounds' radius.
const SIDE: f64 = 2.0;

#[derive(Clone, Copy, Debug)]
enum Part {
    /// A 20 × 20 × 10 block rounded along its top: the foot is convex.
    Block,
    /// Two walls standing on a floor: the foot is concave.
    Room,
}

impl Part {
    /// The side balls' centre height.
    const fn ball(self) -> f64 {
        match self {
            Self::Block => 10.0 - SIDE,
            Self::Room => SIDE,
        }
    }

    /// Up the tube from the ball centre towards the face: to the block's
    /// top, or the room's floor.
    const fn up(self) -> f64 {
        match self {
            Self::Block => 1.0,
            Self::Room => -1.0,
        }
    }
}

fn edge_through(topo: &Topology, solid: SolidId, p: Point3) -> EdgeId {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&edge| point_to_edge(topo, p, edge).unwrap().distance < 1e-9)
        .unwrap_or_else(|| panic!("no edge through {p:?}"))
}

/// The side rounds at [`SIDE`], then the upright edge at `upright`.
fn crease(topo: &mut Topology, part: Part, upright: f64) -> SolidId {
    let (base, floor) = match part {
        Part::Block => (make_box(topo, 20.0, 20.0, 10.0).unwrap(), 10.0),
        Part::Room => {
            let block = make_box(topo, 24.0, 24.0, 14.0).unwrap();
            transform_solid(topo, block, &Mat4::translation(-4.0, -4.0, -4.0)).unwrap();
            let space = make_box(topo, 24.0, 24.0, 14.0).unwrap();
            (boolean(topo, BooleanOp::Cut, block, space).unwrap(), 0.0)
        }
    };
    let sides = [
        edge_through(topo, base, Point3::new(8.0, 0.0, floor)),
        edge_through(topo, base, Point3::new(0.0, 8.0, floor)),
    ];
    let rounded = fillet_cascade_mitered(topo, base, &sides, SIDE)
        .unwrap()
        .solid;
    let edge = edge_through(topo, rounded, Point3::new(0.0, 0.0, 5.0));
    fillet_cascade_mitered(topo, rounded, &[edge], upright)
        .unwrap_or_else(|e| panic!("{part:?} at {upright}: {e}"))
        .solid
}

/// Points on the foot, the outward normal there and the principal
/// curvatures, largest first: about the upright axis at the angle `theta`
/// in the corner's quarter, up the tube at `psi`.
fn foot(part: Part, upright: f64) -> Vec<(Point3, Vec3, [f64; 2])> {
    let ring = upright - SIDE;
    let mut out = Vec::new();
    for theta in [PI + 0.05, 1.25 * PI, 1.5 * PI - 0.05] {
        for psi in [0.05, 0.7, FRAC_PI_2 - 0.05] {
            let (sin, cos) = theta.sin_cos();
            let centre = Point3::new(upright + ring * cos, upright + ring * sin, part.ball());
            let tube = Vec3::new(cos * psi.cos(), sin * psi.cos(), part.up() * psi.sin());
            // The ball lies in the block's material and in the room's air.
            let (normal, sense) = match part {
                Part::Block => (tube, 1.0),
                Part::Room => (-tube, -1.0),
            };
            let along = psi.cos() / psi.cos().mul_add(SIDE, ring);
            let k = [sense / SIDE, sense * along];
            let k = [k[0].max(k[1]), k[0].min(k[1])];
            out.push((centre + tube * SIDE, normal, k));
        }
    }
    out
}

fn moved(m: &Mat4, v: Vec3) -> Vec3 {
    let o = Point3::new(0.0, 0.0, 0.0);
    m.mul_point(o + v) - m.mul_point(o)
}

#[test]
fn crease_foot_torus_has_its_tube_normals_and_curvatures() {
    let motions = [
        Mat4::identity(),
        Mat4::translation(1e3, -2e3, 5e2) * Mat4::rotation_z(0.4) * Mat4::rotation_x(-0.3),
    ];
    for part in [Part::Block, Part::Room] {
        for upright in [2.2, 2.5] {
            for motion in &motions {
                let label = format!("{part:?} at {upright}, {motion:?}");
                let mut topo = Topology::new();
                let solid = crease(&mut topo, part, upright);
                transform_solid(&mut topo, solid, motion).unwrap();
                let tori: Vec<_> = solid_faces(&topo, solid)
                    .unwrap()
                    .into_iter()
                    .filter_map(|f| match topo.face(f).unwrap().surface() {
                        FaceSurface::Torus(t) => Some(t.clone()),
                        _ => None,
                    })
                    .collect();
                assert_eq!(tori.len(), 1, "{label}");
                assert!(tori[0].major_radius() < tori[0].minor_radius(), "{label}");

                let samples = foot(part, upright);
                let mut points = Vec::new();
                for &(p, n, _) in &samples {
                    let (p, n) = (motion.mul_point(p), moved(motion, n));
                    // On the face and either side of it, within the band.
                    points.extend([p, p + n * 5e-7, p - n * 5e-7]);
                }
                let normals = solid_boundary_normals(&topo, &points, solid)
                    .unwrap_or_else(|e| panic!("{label}: {e}"));
                let curvatures = nearest_boundary_curvatures(&topo, &points, solid)
                    .unwrap_or_else(|e| panic!("{label}: {e}"));
                for (i, &(p, n, k)) in samples.iter().enumerate() {
                    let n = moved(motion, n);
                    for j in 0..3 {
                        let got = normals[3 * i + j]
                            .unwrap_or_else(|| panic!("{label}: no normal at {p:?}"));
                        assert!(
                            (got - n).length() < 1e-9,
                            "{label}: {got:?} vs {n:?} at {p:?}"
                        );
                        let got = curvatures[3 * i + j].unwrap();
                        for (a, b) in got.into_iter().zip(k) {
                            assert!((a - b).abs() < 1e-8, "{label}: {got:?} vs {k:?} at {p:?}");
                        }
                    }
                }
            }
        }
    }
}

/// The scan the crease's smoothness is judged by: rays down the corner's
/// diagonal onto the foot. Every one that meets the boundary now has a
/// normal, and neighbouring normals turn smoothly.
#[test]
fn rays_down_the_corner_all_meet_a_normal() {
    for part in [Part::Block, Part::Room] {
        for upright in [2.2, 2.5] {
            let mut topo = Topology::new();
            let solid = crease(&mut topo, part, upright);
            let (s2, s3, s6) = (2f64.sqrt(), 3f64.sqrt(), 6f64.sqrt());
            let (from, along) = match part {
                Part::Block => (
                    Point3::new(-1.0, -1.0, 11.0),
                    Vec3::new(1.0, 1.0, -1.0) * s3.recip(),
                ),
                Part::Room => (
                    Point3::new(upright + 2.0, upright + 2.0, upright + 2.0),
                    Vec3::new(-1.0, -1.0, -1.0) * s3.recip(),
                ),
            };
            let across = [
                Vec3::new(1.0, -1.0, 0.0) * s2.recip(),
                Vec3::new(1.0, 1.0, 2.0) * s6.recip(),
            ];
            let n = 24;
            let step = |i: usize| 2.0 * (2.0 * i as f64 / (n - 1) as f64 - 1.0);
            let mut rays = Vec::new();
            for i in 0..n {
                for j in 0..n {
                    rays.push((from + across[0] * step(i) + across[1] * step(j), along));
                }
            }
            let hits = remus_check::classify::solid_ray_distances(&topo, solid, &rays).unwrap();
            let points: Vec<Option<Point3>> = rays
                .iter()
                .zip(hits)
                .map(|(&(o, d), ts)| ts.into_iter().find(|&t| t > 0.0).map(|t| o + d * t))
                .collect();
            let met: Vec<Point3> = points.iter().flatten().copied().collect();
            assert_eq!(met.len(), n * n, "{part:?} at {upright}");
            let normals = solid_boundary_normals(&topo, &met, solid).unwrap();
            let normals: Vec<Vec3> = normals
                .into_iter()
                .map(|n| n.unwrap_or_else(|| panic!("{part:?} at {upright}: no normal")))
                .collect();
            // Neighbours 0.17 apart on a boundary curved at most 1 / 0.2.
            for i in 0..n {
                for j in 0..n {
                    for (a, b) in [(i + 1, j), (i, j + 1)] {
                        if a < n && b < n {
                            let (x, y) = (normals[i * n + j], normals[a * n + b]);
                            assert!(x.dot(y) > 0.0, "{part:?} at {upright}: {x:?} {y:?}");
                        }
                    }
                }
            }
        }
    }
}

/// A carrier its trims do not lie on is not read as their rectangle.
#[test]
fn a_carrier_off_its_trims_is_still_refused() {
    let mut topo = Topology::new();
    let solid = crease(&mut topo, Part::Block, 2.2);
    let face = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Torus(_)))
        .unwrap();
    let FaceSurface::Torus(t) = topo.face(face).unwrap().surface().clone() else {
        unreachable!()
    };
    let off = ToroidalSurface::with_axis_and_ref_dir(
        t.center(),
        t.major_radius() + 1e-3,
        t.minor_radius(),
        t.z_axis(),
        t.x_axis(),
    )
    .unwrap();
    topo.face_mut(face)
        .unwrap()
        .set_surface(FaceSurface::Torus(off));
    let p = [Point3::new(1.0, 1.0, 9.5)];
    assert!(matches!(
        solid_boundary_normals(&topo, &p, solid),
        Err(OperationsError::Unsupported { .. })
    ));
}

/// Which side of a notch cut from a ring torus to build.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Notch {
    /// The notch itself: a torus rectangle and its planar walls.
    Piece,
    /// The torus less the notch: the rest of the torus surface, bounded by
    /// the same four trims, and the same walls facing the other way.
    Rest,
}

/// A notch cut from a ring torus (`R = 5`, `r = 2`, about `+z` at the
/// origin) over `|u| ≤ 0.3`, `|v| ≤ 0.3`, closed by planes: `z = ±c`, which
/// meet the tube in the parallels `v = ±0.3`, the meridian planes
/// `u = ±0.3`, and `x = 5`, which stays inside the tube. Every edge is
/// exact: four torus trims and eight lines.
fn notched_torus(topo: &mut Topology, keep: Notch) -> SolidId {
    use remus_math::curves::Circle3D;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let (big, small, h) = (5.0_f64, 2.0_f64, 0.3_f64);
    let c = small * h.sin();
    let rim = small.mul_add(h.cos(), big);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let s = [-1.0, 1.0];
    // Corners on the torus and the notch's inner corners on `x = 5`.
    let mut corner = [[None; 2]; 2];
    let mut inner = [[None; 2]; 2];
    for (i, su) in s.into_iter().enumerate() {
        for (j, sv) in s.into_iter().enumerate() {
            let (sin, cos) = (su * h).sin_cos();
            let k = Point3::new(rim * cos, rim * sin, sv * c);
            let n = Point3::new(big, su * big * h.tan(), sv * c);
            corner[i][j] = Some((topo.add_vertex(Vertex::new(k, 1e-7)), k));
            inner[i][j] = Some((topo.add_vertex(Vertex::new(n, 1e-7)), n));
        }
    }
    let corner = corner.map(|r| r.map(Option::unwrap));
    let inner = inner.map(|r| r.map(Option::unwrap));
    // Parallels from u = −h to h, meridians from v = −h to h.
    let mut parallel = Vec::new();
    for (j, sv) in s.into_iter().enumerate() {
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, sv * c),
            z,
            rim,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let mut e = Edge::new(corner[0][j].0, corner[1][j].0, EdgeCurve::Circle(circle));
        e.set_trim(Some((-h, h)));
        parallel.push(topo.add_edge(e));
    }
    let mut meridian = Vec::new();
    for (i, su) in s.into_iter().enumerate() {
        let (sin, cos) = (su * h).sin_cos();
        let e = Vec3::new(cos, sin, 0.0);
        let circle = Circle3D::new_with_ref(origin + e * big, e.cross(z), small, e).unwrap();
        let mut edge = Edge::new(corner[i][0].0, corner[i][1].0, EdgeCurve::Circle(circle));
        edge.set_trim(Some((-h, h)));
        meridian.push(topo.add_edge(edge));
    }
    let line = |topo: &mut Topology, a, b| topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
    let mut wedge = [[None; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            wedge[i][j] = Some(line(topo, corner[i][j].0, inner[i][j].0));
        }
    }
    let wedge = wedge.map(|r| r.map(Option::unwrap));
    let across = [0, 1].map(|j| line(topo, inner[0][j].0, inner[1][j].0));
    let upright = [0, 1].map(|i| line(topo, inner[i][0].0, inner[i][1].0));

    // The torus rectangle runs counterclockwise in its chart.
    let rect = [
        OrientedEdge::new(parallel[0], true),
        OrientedEdge::new(meridian[1], true),
        OrientedEdge::new(parallel[1], false),
        OrientedEdge::new(meridian[0], false),
    ];
    let torus = remus_math::surfaces::ToroidalSurface::with_axis_and_ref_dir(
        origin,
        big,
        small,
        z,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mut faces = Vec::new();
    let wire = match keep {
        Notch::Piece => rect.to_vec(),
        Notch::Rest => rect
            .iter()
            .rev()
            .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
            .collect(),
    };
    let wire = topo.add_wire(Wire::new(wire, true).unwrap());
    faces.push(topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(torus))));

    // The walls, each with the notch's outward normal, as a cycle of
    // (edge, forward) and a point inside.
    let at = |v: (remus_topology::vertex::VertexId, Point3)| v.1;
    let e_phi = |u: f64| Vec3::new(-u.sin(), u.cos(), 0.0);
    let mut walls = Vec::new();
    for (j, sv) in s.into_iter().enumerate() {
        walls.push((
            z * sv,
            at(corner[0][j]),
            vec![
                (parallel[j], true),
                (wedge[1][j], true),
                (across[j], false),
                (wedge[0][j], false),
            ],
        ));
    }
    for (i, su) in s.into_iter().enumerate() {
        walls.push((
            e_phi(su * h) * su,
            at(inner[i][0]),
            vec![
                (meridian[i], true),
                (wedge[i][1], true),
                (upright[i], false),
                (wedge[i][0], false),
            ],
        ));
    }
    walls.push((
        Vec3::new(-1.0, 0.0, 0.0),
        at(inner[0][0]),
        vec![
            (across[0], true),
            (upright[1], true),
            (across[1], false),
            (upright[0], false),
        ],
    ));
    for (normal, point, cycle) in walls {
        let normal = if keep == Notch::Piece {
            normal
        } else {
            -normal
        };
        // Wind each wall counterclockwise about its outward normal.
        let ends: Vec<Point3> = cycle
            .iter()
            .map(|&(e, forward)| {
                let edge = topo.edge(e).unwrap();
                let v = if forward { edge.start() } else { edge.end() };
                topo.vertex(v).unwrap().point()
            })
            .collect();
        let mut area = Vec3::new(0.0, 0.0, 0.0);
        for k in 0..ends.len() {
            let (a, b) = (ends[k] - point, ends[(k + 1) % ends.len()] - point);
            area += a.cross(b);
        }
        let mut oriented: Vec<_> = cycle
            .iter()
            .map(|&(e, forward)| OrientedEdge::new(e, forward))
            .collect();
        if area.dot(normal) < 0.0 {
            oriented = oriented
                .iter()
                .rev()
                .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                .collect();
        }
        let wire = topo.add_wire(Wire::new(oriented, true).unwrap());
        let plane = FaceSurface::Plane {
            normal,
            d: normal.dot(point - origin),
        };
        faces.push(topo.add_face(Face::new(wire, vec![], plane)));
    }
    // Every edge is used once each way.
    let mut uses = std::collections::BTreeMap::new();
    for &f in &faces {
        let wire = topo.wire(topo.face(f).unwrap().outer_wire()).unwrap();
        for oe in wire.edges() {
            let entry = uses.entry(oe.edge().index()).or_insert([0, 0]);
            entry[usize::from(oe.is_forward())] += 1;
        }
    }
    assert!(uses.values().all(|&n| n == [1, 1]), "{uses:?}");
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

/// The four trims of a torus rectangle also bound the rest of the torus.
/// Only the wire's winding tells the two faces apart: the rectangle is
/// read as the rectangle, the rest is refused rather than read as it.
#[test]
fn the_rest_of_a_notched_torus_is_not_read_as_the_notch() {
    let on_rest = Point3::new(-7.0, 0.0, 0.0);
    let in_notch = Point3::new(7.0, 0.0, 0.0);

    let mut topo = Topology::new();
    let piece = notched_torus(&mut topo, Notch::Piece);
    let points = [in_notch, in_notch + Vec3::new(5e-7, 0.0, 0.0)];
    let normals = solid_boundary_normals(&topo, &points, piece).unwrap();
    let curvatures = nearest_boundary_curvatures(&topo, &points, piece).unwrap();
    for (n, k) in normals.into_iter().zip(curvatures) {
        assert!((n.unwrap() - Vec3::new(1.0, 0.0, 0.0)).length() < 1e-12);
        let k = k.unwrap();
        assert!(
            (k[0] - 0.5).abs() < 1e-12 && (k[1] - 1.0 / 7.0).abs() < 1e-12,
            "{k:?}"
        );
    }

    let mut topo = Topology::new();
    let rest = notched_torus(&mut topo, Notch::Rest);
    for p in [on_rest, in_notch] {
        assert!(
            matches!(
                solid_boundary_normals(&topo, &[p], rest),
                Err(OperationsError::Unsupported { .. })
            ),
            "{p:?}"
        );
        assert!(
            matches!(
                nearest_boundary_curvatures(&topo, &[p], rest),
                Err(OperationsError::Unsupported { .. })
            ),
            "{p:?}"
        );
    }
}
