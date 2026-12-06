//! Blend groups read the same wherever the part lies (#2164, #2165, #2167).
//!
//! Sharp geometry is computed in a local frame at the band it restores, its
//! tolerances are set by the feature it restores (never the part's size)
//! and the rounding of the actual coordinates, and the placement envelope is where one rounding of a
//! coordinate still fits a sixteenth of the linear tolerance (about 2.8e7).
//! So the same part recognises and removes to the same sharp body at the
//! origin and carried 1e3, 1e6, 1e7 and 2e7 out (non-dyadic offsets on all
//! three axes), and past the envelope it is refused, typed.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_cluster::{
    BlendClusterError, recognize_blend_cluster, remove_blend_cluster,
};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::{OperationsError, RefusalKind};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{
    face_edges, face_vertices, solid_edges, solid_entity_counts, solid_faces, solid_vertices,
};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// Non-dyadic offsets of each size the tests carry parts by.
fn offset(size: f64) -> Vec3 {
    Vec3::new(
        size * 1.012_345_678_9,
        0.7 * size + 0.987_654_321,
        -0.3 * size - 0.314_159_265,
    )
}

const LADDER: [f64; 4] = [1e3, 1e6, 1e7, 2e7];

fn moved(topo: &mut Topology, solid: SolidId, by: Vec3) {
    remus_operations::transform::transform_solid(
        topo,
        solid,
        &Mat4::translation(by.x(), by.y(), by.z()),
    )
    .unwrap();
}

fn outside_envelope(result: Result<impl Sized, OperationsError>) -> bool {
    matches!(result, Err(OperationsError::BlendCluster(BlendClusterError::NoSharpForm {
        kind: RefusalKind::Unsupported,
        reason,
        ..
    })) if reason.contains("placement envelope"))
}

fn valid(topo: &Topology, solid: SolidId, label: &str) {
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let strict = remus_check::validate::validate_solid(
        topo,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .unwrap();
    assert!(strict.is_valid(), "{label}: {:?}", strict.issues);
}

fn points(topo: &Topology, solid: SolidId) -> Vec<Point3> {
    solid_vertices(topo, solid)
        .unwrap()
        .into_iter()
        .map(|vertex| topo.vertex(vertex).unwrap().point())
        .collect()
}

/// The largest distance from a vertex of `moved` (carried back by `by`) to
/// the nearest vertex of `origin`.
fn vertex_offset(origin: &[Point3], moved: &[Point3], by: Vec3) -> f64 {
    moved
        .iter()
        .map(|point| {
            origin
                .iter()
                .map(|other| ((*point - by) - *other).length())
                .fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max)
}

/// The sharp body a part removes to at the origin, and at each rung of the
/// ladder: the same entity counts, a valid solid, the same volume to
/// `1e-9` relative and the same vertices to the rounding of the offset.
/// Past the envelope recognition refuses, typed.
fn same_at_every_placement(
    label: &str,
    make: &dyn Fn() -> (Topology, SolidId),
    seed: &dyn Fn(&Topology, SolidId) -> FaceId,
    counts: (usize, usize, usize),
    volume: f64,
) {
    let (mut topo, solid) = make();
    let cluster = recognize_blend_cluster(&topo, solid, seed(&topo, solid)).unwrap();
    let sharp = remove_blend_cluster(&mut topo, solid, &cluster)
        .unwrap()
        .solid;
    assert_eq!(
        solid_entity_counts(&topo, sharp).unwrap(),
        counts,
        "{label}"
    );
    let at_origin = solid_volume(&topo, sharp, 1e-3).unwrap();
    assert!(
        (at_origin - volume).abs() <= 1e-9 * volume,
        "{label}: {at_origin} vs {volume}"
    );
    let origin = points(&topo, sharp);

    for size in LADDER {
        let by = offset(size);
        let label = format!("{label} at {size:e}");
        let (mut topo, solid) = make();
        moved(&mut topo, solid, by);
        let far = recognize_blend_cluster(&topo, solid, seed(&topo, solid))
            .unwrap_or_else(|error| panic!("{label}: recognition refused {error}"));
        assert_eq!(far.members.len(), cluster.members.len(), "{label}");
        assert_eq!(
            far.sharp_vertices.len(),
            cluster.sharp_vertices.len(),
            "{label}"
        );
        let sharp = remove_blend_cluster(&mut topo, solid, &far)
            .unwrap_or_else(|error| panic!("{label}: removal refused {error}"))
            .solid;
        assert_eq!(
            solid_entity_counts(&topo, sharp).unwrap(),
            counts,
            "{label}"
        );
        valid(&topo, sharp, &label);
        let far_volume = solid_volume(&topo, sharp, 1e-3).unwrap();
        assert!(
            (far_volume - at_origin).abs() <= 1e-9 * at_origin,
            "{label}: {far_volume} vs {at_origin}"
        );
        // A vertex moved out and back is rounded twice at the offset's size.
        let worst = vertex_offset(&origin, &points(&topo, sharp), by);
        assert!(
            worst <= 8.0 * f64::EPSILON * size,
            "{label}: a sharp vertex {worst:.3e} from the origin's"
        );
    }

    // Past the envelope nothing is read.
    let (mut topo, solid) = make();
    moved(&mut topo, solid, offset(1e8));
    assert!(
        outside_envelope(recognize_blend_cluster(&topo, solid, seed(&topo, solid))),
        "{label} at 1e8"
    );
}

fn gecko() -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solid = remus_io::step::reader::read_step(
        include_str!("data/gentle_gecko_filleted.step"),
        &mut topo,
    )
    .unwrap()[0];
    (topo, solid)
}

fn boss_of(topo: &Topology, solid: SolidId) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(c)
                if (c.radius() - 6.0).abs() < 1e-9)
        })
        .unwrap()
}

/// The Gentle-Gecko group (seven members, two sampled corner patches)
/// removes to its sharp parent, `(8, 19, 13)` and 16352.920, at every
/// placement in the envelope. At 1e6 its corner patches were not read
/// (the sampled carrier's section centre, refined from the world origin,
/// did not converge); its sections and weld were refused at 2e7.
#[test]
fn the_gecko_group_removes_the_same_at_every_placement() {
    let (oracle_topo, oracle) = {
        let mut topo = Topology::new();
        let solid = remus_io::step::reader::read_step(
            include_str!("data/gentle_gecko_sharp.step"),
            &mut topo,
        )
        .unwrap()[0];
        (topo, solid)
    };
    let volume = solid_volume(&oracle_topo, oracle, 1e-3).unwrap();
    same_at_every_placement("gecko", &gecko, &boss_of, (8, 19, 13), volume);
}

fn top_at(topo: &Topology, solid: SolidId, height: f64) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            topo.face(face)
                .unwrap()
                .effective_plane_normal()
                .is_some_and(|normal| normal.dot(Vec3::new(0.0, 0.0, 1.0)) > 1.0 - 1e-9)
                && face_vertices(topo, face)
                    .unwrap()
                    .into_iter()
                    .all(|vertex| (topo.vertex(vertex).unwrap().point().z() - height).abs() < 1e-7)
        })
        .unwrap()
}

/// The two boss seams, the shoulder arc and the two top block edges at the
/// boss (as `blend_cluster_remove.rs` picks them).
fn perimeter_edges(topo: &Topology, solid: SolidId, height: f64) -> Vec<EdgeId> {
    let at = |a: f64, b: f64| (a - b).abs() < 1e-7;
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let edge = topo.edge(id).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            let top = at(a.z(), height) && at(b.z(), height);
            let seam = |u: fn(Point3) -> f64, v: fn(Point3) -> f64| {
                at(u(a), 6.0) && at(u(b), 6.0) && at(v(a), 0.0) && at(v(b), 0.0)
            };
            match edge.curve() {
                EdgeCurve::Circle(_) => top,
                EdgeCurve::Line => {
                    (top && ((at(a.x(), 0.0) && at(b.x(), 0.0))
                        || (at(a.y(), 0.0) && at(b.y(), 0.0))))
                        || ((a.z() - b.z()).abs() > height - 0.01
                            && (seam(Point3::x, Point3::y) || seam(Point3::y, Point3::x)))
                }
                _ => false,
            }
        })
        .collect()
}

/// The native boss shoulder: a 30 × 18 × 26 block fused with an R6 boss
/// 35 high on its corner, the cap rim rounded R1.8, then the boss seams,
/// shoulder and two top edges R4. Returns the part and its blank's volume.
fn shoulder() -> (Topology, SolidId, f64) {
    let (height, cap_height) = (26.0, 35.0);
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 30.0, 18.0, height).unwrap();
    let boss = make_cylinder(&mut topo, 6.0, cap_height).unwrap();
    let blank = boolean(&mut topo, BooleanOp::Fuse, boss, block).unwrap();
    let volume = solid_volume(&topo, blank, 1e-3).unwrap();
    let cap = top_at(&topo, blank, cap_height);
    let rim = face_edges(&topo, cap).unwrap();
    let rounded = fillet_cascade(&mut topo, blank, &rim, 1.8).unwrap().solid;
    let perimeter = perimeter_edges(&topo, rounded, height);
    assert_eq!(perimeter.len(), 5);
    let solid = fillet_cascade(&mut topo, rounded, &perimeter, 4.0)
        .unwrap()
        .solid;
    (topo, solid, volume)
}

/// The native boss shoulder's group (eight members) removes to its blank
/// at every placement in the envelope.
#[test]
fn the_shoulder_group_removes_the_same_at_every_placement() {
    let (_, _, volume) = shoulder();
    let make = || {
        let (topo, solid, _) = shoulder();
        (topo, solid)
    };
    let (topo, solid) = make();
    let blank_counts = {
        let mut topo = topo;
        let cluster = recognize_blend_cluster(&topo, solid, boss_of(&topo, solid)).unwrap();
        assert_eq!(cluster.members.len(), 8);
        let sharp = remove_blend_cluster(&mut topo, solid, &cluster)
            .unwrap()
            .solid;
        solid_entity_counts(&topo, sharp).unwrap()
    };
    same_at_every_placement("shoulder", &make, &boss_of, blank_counts, volume);
}

/// A 10 × 10 × 10 box with one vertical edge chamfered 1.
fn chamfered_cube() -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let edge = vertical_edge_at(&topo, block, 10.0);
    let solid = remus_operations::blend_ops::chamfer_v2(&mut topo, block, &[edge], 1.0, 1.0)
        .unwrap()
        .solid;
    (topo, solid)
}

fn vertical_edge_at(topo: &Topology, solid: SolidId, x: f64) -> EdgeId {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&edge| {
            let data = topo.edge(edge).unwrap();
            [data.start(), data.end()].iter().all(|&vertex| {
                let p = topo.vertex(vertex).unwrap().point();
                (p.x() - x).abs() < 1e-9 && p.y().abs() < 1e-9
            })
        })
        .expect("the vertical edge")
}

fn oblique_plane(topo: &Topology, solid: SolidId) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Plane { normal, .. }
                if normal.x().abs() > 0.1 && normal.y().abs() > 0.1)
        })
        .expect("the chamfer")
}

/// #2164: a 1 mm chamfer on a box edge reads and removes the same at the
/// origin and 2e7 out. Its sharp vertices were compared within a weld
/// radius of 1e-6 of their distance from the origin (20 at 2e7), and the
/// part was refused; the weld is now set by the chamfer.
#[test]
fn a_small_chamfer_far_out_removes_to_its_box() {
    same_at_every_placement(
        "chamfered cube",
        &chamfered_cube,
        &oblique_plane,
        (6, 12, 8),
        1000.0,
    );
}

/// A `side × side × height` block whose vertical edge at `x = side, y = 0`
/// is chamfered `setback`, carried `far` down `z`, its bottom plane stored
/// with the non-unit normal `(0, 0, −1.9)`.
fn far_chamfered_block(side: f64, height: f64, setback: f64, far: f64) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, side, side, height).unwrap();
    let edge = vertical_edge_at(&topo, block, side);
    let solid =
        remus_operations::blend_ops::chamfer_v2(&mut topo, block, &[edge], setback, setback)
            .unwrap()
            .solid;
    moved(&mut topo, solid, Vec3::new(0.0, 0.0, -far));
    let bottom = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Plane { normal, d }
                if normal.z() < -0.99 && (d - far).abs() < 1e-9 * far.max(1.0))
        })
        .expect("the bottom plane");
    topo.face_mut(bottom)
        .unwrap()
        .set_surface(FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, -1.9),
            d: 1.9 * far,
        });
    (topo, solid)
}

/// #2165: assembly met the chamfer's sharp edge with the bottom plane
/// through its world-frame carrier, whose normalisation rounds at the
/// stored offset, with no bound: the restored bottom corners sat off the
/// exact plane `z = −far` (2.3e-10 at 2²⁰, 3.7e-9 at 2²⁴ on main, past the
/// tolerance from 2³⁰). The meet now reads the plane in the band's local
/// frame and carries its rounding, so the corners lie on the plane to the
/// rounding of storing `−far`; 2³⁰ out the part is past the envelope and
/// refused.
#[test]
fn far_chamfer_corners_lie_on_a_non_unit_bottom_plane() {
    for (side, height, setback, exponents) in
        [(1e6, 1e3, 128.0, [20, 24]), (1e3, 1e3, 8.0, [20, 22])]
    {
        for exponent in exponents {
            let far = 2f64.powi(exponent);
            let label = format!("side {side} at 2^{exponent}");
            let (mut topo, solid) = far_chamfered_block(side, height, setback, far);
            let chamfer = oblique_plane(&topo, solid);
            let cluster = recognize_blend_cluster(&topo, solid, chamfer)
                .unwrap_or_else(|error| panic!("{label}: {error}"));
            let sharp = remove_blend_cluster(&mut topo, solid, &cluster)
                .unwrap_or_else(|error| panic!("{label}: {error}"))
                .solid;
            assert_eq!(
                solid_entity_counts(&topo, sharp).unwrap(),
                (6, 12, 8),
                "{label}"
            );
            valid(&topo, sharp, &label);
            let corners: Vec<f64> = points(&topo, sharp)
                .into_iter()
                .map(Point3::z)
                .filter(|z| (z + far).abs() < 1.0)
                .collect();
            assert_eq!(corners.len(), 4, "{label}: {corners:?}");
            for z in corners {
                assert!(
                    (z + far).abs() <= 2.0 * f64::EPSILON * far,
                    "{label}: a bottom corner {:.3e} off the plane",
                    z + far
                );
            }
            let volume = solid_volume(&topo, sharp, 1e-3).unwrap();
            let exact = side * side * height;
            assert!(
                (volume - exact).abs() <= 1e-9 * exact,
                "{label}: {volume} vs {exact}"
            );
        }
    }
    let (topo, solid) = far_chamfered_block(1e3, 1e3, 8.0, 2f64.powi(30));
    assert!(outside_envelope(recognize_blend_cluster(
        &topo,
        solid,
        oblique_plane(&topo, solid)
    )));
}

/// The block `[xc − 2, xc + 2] × [0, 2] × [0, 0.5]` fused with a boss of
/// radius `r` and height 1 centred at `(xc, 0)`, its foot ring (the boss's
/// arc on the block top) rounded `round`. Returns the part, its torus band
/// and the fused part's volume.
fn foot_ring(xc: f64, r: f64, round: f64) -> (Topology, SolidId, FaceId, f64) {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 4.0, 2.0, 0.5).unwrap();
    moved(&mut topo, block, Vec3::new(xc - 2.0, 0.0, 0.0));
    let boss = make_cylinder(&mut topo, r, 1.0).unwrap();
    moved(&mut topo, boss, Vec3::new(xc, 0.0, 0.0));
    let body = remus_operations::compound_ops::fuse_solids(&mut topo, &[block, boss]).unwrap();
    remus_operations::heal::unify_faces_checked(&mut topo, body).unwrap();
    let volume = solid_volume(&topo, body, 1e-4).unwrap();
    let ring: Vec<EdgeId> = solid_edges(&topo, body)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(circle)
                if (circle.center().z() - 0.5).abs() < 1e-9
                    && (circle.radius() - r).abs() < 1e-9)
        })
        .collect();
    assert!(!ring.is_empty(), "the foot ring");
    let solid = fillet_cascade(&mut topo, body, &ring, round).unwrap().solid;
    let torus = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Torus(_)))
        .expect("the round");
    (topo, solid, torus, volume)
}

/// #2167, re-check 7 finding 1: a rounded foot ring far along `x`. Its
/// sharp vertices `(xc ± r, 0, 0.5)` are where the ring's circle meets the
/// block's side `y = 0`, a quadratic main solved from the meeting line's
/// point nearest the world origin; removal accepted vertices `1.14e-5` to
/// `3.72e-6` off. Solved from the point nearest the circle's centre, each
/// group removes to its fused part with the vertices exact to the rounding
/// of their coordinates (the issue asks for exact or refused; all five
/// are now read, and none is accepted off).
#[test]
fn far_foot_ring_corners_are_exact_or_refused() {
    for (xc, r, round) in [
        (0.123_456, 0.3, 0.05),
        (200_000.123_456, 0.3, 0.05),
        (200_000.123_456, 0.6, 0.1),
        (200_000.123_456, 0.9, 0.1),
        (400_000.123_456, 0.9, 0.1),
    ] {
        let label = format!("xc {xc} r {r} round {round}");
        let (mut topo, solid, torus, volume) = foot_ring(xc, r, round);
        let cluster = recognize_blend_cluster(&topo, solid, torus)
            .unwrap_or_else(|error| panic!("{label}: {error}"));
        let restoration = remove_blend_cluster(&mut topo, solid, &cluster)
            .unwrap_or_else(|error| panic!("{label}: {error}"));
        let sharp = restoration.solid;
        valid(&topo, sharp, &label);
        let vertices = points(&topo, sharp);
        for side in [-1.0_f64, 1.0] {
            let exact = Point3::new(side.mul_add(r, xc), 0.0, 0.5);
            let miss = vertices
                .iter()
                .map(|point| (*point - exact).length())
                .fold(f64::INFINITY, f64::min);
            assert!(
                miss <= 4.0 * f64::EPSILON * xc.max(1.0),
                "{label}: the sharp vertex at {exact:?} is {miss:.3e} off"
            );
        }
        let restored = solid_volume(&topo, sharp, 1e-4).unwrap();
        assert!(
            (restored - volume).abs() <= 1e-7 * volume,
            "{label}: {restored} vs {volume}"
        );
    }
}

/// The corners of the `size` box at the origin, carried by `by`.
fn box_corners(size: [f64; 3], by: Vec3) -> Vec<Point3> {
    let mut corners = Vec::with_capacity(8);
    for x in [0.0, size[0]] {
        for y in [0.0, size[1]] {
            for z in [0.0, size[2]] {
                corners.push(Point3::new(x, y, z) + by);
            }
        }
    }
    corners
}

/// Every corner of `exact` is a vertex of `solid`, and every vertex of
/// `solid` is a corner, each to the rounding of where it lies.
fn vertices_are(topo: &Topology, solid: SolidId, exact: &[Point3], label: &str) {
    let found = points(topo, solid);
    assert_eq!(found.len(), exact.len(), "{label}: {found:?}");
    for (from, to) in [(exact, found.as_slice()), (found.as_slice(), exact)] {
        for point in from {
            let miss = to
                .iter()
                .map(|other| (*other - *point).length())
                .fold(f64::INFINITY, f64::min);
            let scale = point.x().abs().max(point.y().abs()).max(point.z().abs());
            assert!(
                miss <= 1e-7 + 8.0 * f64::EPSILON * scale,
                "{label}: the vertex at {point:?} is {miss:.3e} off"
            );
        }
    }
}

/// Placements of the thin-feature reproducers: the origin and two rungs out.
const NEAR: [f64; 3] = [0.0, 1e3, 1e6];

/// Review of #2189, finding 1: a `0.01 × 200 000 × 10` box with the
/// vertical edge at `x = 0.01, y = 0` chamfered `0.001`. The removal held
/// points on their carriers within `1e-7` of the part's size (0.02 here),
/// so the two corners standing `0.01` from the restored vertex were read
/// as on it, both short edges were dropped and half the box came back
/// (volume 10 000, a face with two vertices). The tolerance is set by the
/// chamfer removed, so the whole box returns at every placement.
#[test]
fn a_thin_chamfer_on_a_long_part_removes_to_its_whole_box() {
    let size = [0.01, 200_000.0, 10.0];
    for far in NEAR {
        let by = if far == 0.0 {
            Vec3::new(0.0, 0.0, 0.0)
        } else {
            offset(far)
        };
        let label = format!("thin chamfer at {far:e}");
        let mut topo = Topology::new();
        let block = make_box(&mut topo, size[0], size[1], size[2]).unwrap();
        let edge = vertical_edge_at(&topo, block, size[0]);
        let solid =
            remus_operations::blend_ops::chamfer_v2(&mut topo, block, &[edge], 0.001, 0.001)
                .unwrap()
                .solid;
        moved(&mut topo, solid, by);
        let cluster = recognize_blend_cluster(&topo, solid, oblique_plane(&topo, solid))
            .unwrap_or_else(|error| panic!("{label}: recognition refused {error}"));
        let sharp = remove_blend_cluster(&mut topo, solid, &cluster)
            .unwrap_or_else(|error| panic!("{label}: removal refused {error}"))
            .solid;
        valid(&topo, sharp, &label);
        assert_eq!(
            solid_entity_counts(&topo, sharp).unwrap(),
            (6, 12, 8),
            "{label}"
        );
        vertices_are(&topo, sharp, &box_corners(size, by), &label);
        let volume = solid_volume(&topo, sharp, 1e-3).unwrap();
        assert!(
            (volume - 20_000.0).abs() <= 1e-9 * 20_000.0,
            "{label}: {volume}"
        );
    }
}

/// Review of #2189, finding 2: a `1 × 300 000 × 200` box with the two
/// vertical edges bounding `y = 0` rounded `0.1`, read from that face. The
/// weld radius was `1e-6` of the part's size, so four of them (1.2) passed
/// the unit between the face's distinct corners and recognition refused as
/// unproven, set by the unrelated `y` length. The weld is set by the band
/// that predicts a vertex, so the four corners are read and removed at
/// every placement.
#[test]
fn distinct_corners_of_a_thin_face_on_a_long_part_are_read() {
    let size = [1.0, 300_000.0, 200.0];
    for far in NEAR {
        let by = if far == 0.0 {
            Vec3::new(0.0, 0.0, 0.0)
        } else {
            offset(far)
        };
        let label = format!("thin face at {far:e}");
        let mut topo = Topology::new();
        let block = make_box(&mut topo, size[0], size[1], size[2]).unwrap();
        let edges = [
            vertical_edge_at(&topo, block, 0.0),
            vertical_edge_at(&topo, block, size[0]),
        ];
        let solid = fillet_cascade(&mut topo, block, &edges, 0.1).unwrap().solid;
        moved(&mut topo, solid, by);
        let face = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&face| {
                topo.face(face)
                    .unwrap()
                    .effective_plane_normal()
                    .is_some_and(|normal| normal.y() < -0.9)
            })
            .expect("the y = 0 face");
        let cluster = recognize_blend_cluster(&topo, solid, face)
            .unwrap_or_else(|error| panic!("{label}: recognition refused {error}"));
        let exact: Vec<Point3> = box_corners(size, by)
            .into_iter()
            .filter(|corner| (corner.y() - by.y()).abs() < 1.0)
            .collect();
        assert_eq!(cluster.sharp_vertices.len(), 4, "{label}");
        for corner in &exact {
            let miss = cluster
                .sharp_vertices
                .iter()
                .map(|vertex| (vertex.point - *corner).length())
                .fold(f64::INFINITY, f64::min);
            assert!(
                miss <= 8.0 * f64::EPSILON * far.max(200.0) * 2.0,
                "{label}: the corner at {corner:?} is {miss:.3e} off"
            );
        }
        let sharp = remove_blend_cluster(&mut topo, solid, &cluster)
            .unwrap_or_else(|error| panic!("{label}: removal refused {error}"))
            .solid;
        valid(&topo, sharp, &label);
        assert_eq!(
            solid_entity_counts(&topo, sharp).unwrap(),
            (6, 12, 8),
            "{label}"
        );
        vertices_are(&topo, sharp, &box_corners(size, by), &label);
        let volume = solid_volume(&topo, sharp, 1e-3).unwrap();
        let expected = size[0] * size[1] * size[2];
        assert!(
            (volume - expected).abs() <= 1e-9 * expected,
            "{label}: {volume}"
        );
    }
}

/// Review of #2189, finding 3: [`SharpEdge`] keeps its public shape. A
/// downstream crate that destructures or builds it with every field named
/// (as this test does, from outside the crate) stopped compiling when a
/// public `error` field was added (E0027, E0063); the bound a removal
/// reads now stays in private recognition data.
#[test]
fn the_sharp_edge_keeps_its_public_fields() {
    use remus_operations::blend_cluster::{SharpCarrier, SharpEdge};

    let (topo, solid) = chamfered_cube();
    let cluster = recognize_blend_cluster(&topo, solid, oblique_plane(&topo, solid)).unwrap();
    let [edge] = cluster.sharp_edges.as_slice() else {
        panic!("one sharp edge: {:?}", cluster.sharp_edges);
    };
    let SharpEdge {
        member,
        supports,
        carrier,
        ends,
        midpoint,
    } = edge.clone();
    let rebuilt = SharpEdge {
        member,
        supports,
        carrier,
        ends,
        midpoint,
    };
    assert_eq!(&rebuilt, edge);
    assert!(matches!(carrier, SharpCarrier::Line { .. }));
}
