//! Sides of cone faces trimmed by chart rectangles, read against membership
//! of the rectangles themselves.
#![allow(clippy::unwrap_used, clippy::panic)]

use remus_math::vec::Vec3;

use super::fixtures::{Cell, cell_wire, cone, face, lift_first_arc, rim_wire, turn_wire};
use super::*;

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// Whether `(u, v)` lies in `cell`, and how far it is from the cell's border
/// at the least, as a length.
fn in_cell(cone: &ConicalSurface, ((u0, u1), (v0, v1)): Cell, u: f64, v: f64) -> (bool, f64) {
    let radius = cone.radius_at(v).abs();
    // The angle from the cell's middle, on the nearer way round.
    let half = f64::midpoint(-u0, u1);
    let mid = f64::midpoint(u0, u1);
    let du = half - (u - mid - TAU * ((u - mid) / TAU).round()).abs();
    let dv = (v - v0).min(v1 - v);
    let depth = (du * radius).min(dv);
    (depth > 0.0, depth.abs())
}

/// Reads a grid of points of the carrier against `on_face`, which also gives
/// a lower bound on the distance from the boundary. No reading may
/// contradict it, and a point farther than `reach` must be decided.
fn sweep(
    topo: &Topology,
    id: FaceId,
    cone: &ConicalSurface,
    v: (f64, f64),
    reach: f64,
    on_face: impl Fn(f64, f64) -> (bool, f64),
) {
    let trim = ConeTrim::new(id, cone.clone(), Tolerance::new());
    let (mut inside, mut outside) = (0, 0);
    for i in 0..97 {
        for j in 0..61 {
            let u = TAU * (f64::from(i) + 0.31) / 97.0;
            let v = v.0 + (v.1 - v.0) * (f64::from(j) + 0.47) / 61.0;
            let p = cone.evaluate(u, v);
            let (on, distance) = on_face(u, v);
            match (trim.includes(topo, p), trim.excludes(topo, p)) {
                (true, false) => {
                    assert!(on, "({u}, {v}) read on the face");
                    inside += 1;
                }
                (false, true) => {
                    assert!(!on, "({u}, {v}) read off the face");
                    outside += 1;
                }
                (false, false) => assert!(distance <= reach, "({u}, {v}) undecided"),
                (true, true) => panic!("({u}, {v}) read on both sides"),
            }
        }
    }
    assert!(inside > 100 && outside > 100, "{inside} in, {outside} out");
}

/// Every point near `cell`'s border that the trim decides at all, it decides
/// right; on the border it decides nothing.
fn border_is_undecided(topo: &Topology, id: FaceId, cone: &ConicalSurface, cell: Cell) {
    let trim = ConeTrim::new(id, cone.clone(), Tolerance::new());
    let ((u0, u1), (v0, v1)) = cell;
    for k in 0..=40 {
        let f = f64::from(k) / 40.0;
        let (u, v) = (f.mul_add(u1 - u0, u0), f.mul_add(v1 - v0, v0));
        for (u, v) in [(u, v0), (u, v1), (u0, v), (u1, v)] {
            let p = cone.evaluate(u, v);
            assert!(!trim.includes(topo, p) && !trim.excludes(topo, p));
        }
    }
}

const PATCH: Cell = ((0.5, 2.5), (4.0, 9.0));
/// Across the chart's seam.
const HOLE: Cell = ((-0.4, 0.3), (5.0, 8.0));

#[test]
fn a_patch_is_read_on_both_sides_near_and_far_from_the_origin() {
    for apex in [ORIGIN, Point3::new(1e5, -7e4, 3e4)] {
        let mut topo = Topology::new();
        let cone = cone(apex);
        let outer = cell_wire(&mut topo, &cone, PATCH);
        let id = face(&mut topo, &cone, outer, &[]);
        sweep(&topo, id, &cone, (1.0, 12.0), 0.01, |u, v| {
            in_cell(&cone, PATCH, u, v)
        });
        border_is_undecided(&topo, id, &cone, PATCH);
    }
}

#[test]
fn a_patch_on_the_lower_nappe_is_read_there() {
    let mut topo = Topology::new();
    let cone = cone(ORIGIN);
    let patch: Cell = ((0.5, 2.5), (-9.0, -4.0));
    let outer = cell_wire(&mut topo, &cone, patch);
    let id = face(&mut topo, &cone, outer, &[]);
    sweep(&topo, id, &cone, (-12.0, -1.0), 0.01, |u, v| {
        in_cell(&cone, patch, u, v)
    });
}

#[test]
fn a_hole_across_the_seam_is_off_the_face_and_the_rest_of_its_turn_on_it() {
    let on_face = |cone: &ConicalSurface, v0: f64, u: f64, v: f64| {
        let (hole, near) = in_cell(cone, HOLE, u, v);
        let rims = (v - v0).min(10.0 - v);
        // The seam is part of a frustum's outer wire.
        let seam = cone.radius_at(v) * u.min(TAU - u);
        (rims > 0.0 && !hole, near.min(rims.abs()).min(seam))
    };
    // A frustum's lateral, and a pointed cone's.
    for v0 in [2.0, 0.0] {
        let mut topo = Topology::new();
        let cone = cone(ORIGIN);
        let outer = turn_wire(&mut topo, &cone, v0, 10.0);
        let id = face(&mut topo, &cone, outer, &[HOLE]);
        sweep(&topo, id, &cone, (-2.0, 12.0), 0.01, |u, v| {
            on_face(&cone, v0, u, v)
        });
        border_is_undecided(&topo, id, &cone, HOLE);

        let trimmed = topo.face(id).unwrap();
        let outlines =
            ConeOutlines::of_trimmed_face(&topo, trimmed, &cone, Tolerance::new()).unwrap();
        assert_eq!(outlines.hole_count(), 1);
        let largest = outlines.largest_radius(&cone);
        assert!((largest - cone.radius_at(10.0)).abs() < 1e-9);
    }
}

#[test]
fn a_rim_with_no_seam_decides_nothing() {
    let mut topo = Topology::new();
    let cone = cone(ORIGIN);
    let outer = rim_wire(&mut topo, &cone, 6.0);
    let id = face(&mut topo, &cone, outer, &[]);
    let trim = ConeTrim::new(id, cone.clone(), Tolerance::new());
    for v in [-3.0, 0.5, 3.0, 9.0] {
        let p = cone.evaluate(1.0, v);
        assert!(!trim.includes(&topo, p) && !trim.excludes(&topo, p));
    }
    let holed = face(&mut topo, &cone, outer, &[HOLE]);
    let trimmed = topo.face(holed).unwrap();
    assert!(ConeOutlines::of_trimmed_face(&topo, trimmed, &cone, Tolerance::new()).is_none());
}

/// A wire running into the apex has no reach the certificate can use.
#[test]
fn a_patch_reaching_the_apex_decides_nothing() {
    let mut topo = Topology::new();
    let cone = cone(ORIGIN);
    let outer = cell_wire(&mut topo, &cone, ((0.5, 2.5), (1e-6, 9.0)));
    let id = face(&mut topo, &cone, outer, &[]);
    let trim = ConeTrim::new(id, cone.clone(), Tolerance::new());
    for (u, v) in [(1.5, 5.0), (4.5, 5.0), (1.5, 11.0)] {
        let p = cone.evaluate(u, v);
        assert!(!trim.includes(&topo, p) && !trim.excludes(&topo, p));
    }
}

/// A vertex stated loosely may stand anywhere in its ball: points as near
/// the wire as that stay undecided.
#[test]
fn a_loose_vertex_widens_the_undecided_band() {
    let mut topo = Topology::new();
    let cone = cone(ORIGIN);
    let outer = cell_wire(&mut topo, &cone, PATCH);
    let id = face(&mut topo, &cone, outer, &[]);
    let p = cone.evaluate(1.5, 9.05);
    let excludes =
        |topo: &Topology| ConeTrim::new(id, cone.clone(), Tolerance::new()).excludes(topo, p);
    assert!(excludes(&topo));
    let first = topo.wire(outer).unwrap().edges()[0].edge();
    let start = topo.edge(first).unwrap().start();
    topo.vertex_mut(start).unwrap().set_tolerance(0.01).unwrap();
    assert!(!excludes(&topo));
}

/// The band and angular-patch models keep the faces they describe.
#[test]
fn only_a_holed_or_unrectangular_face_is_trimmed() {
    let mut topo = Topology::new();
    let cone = cone(ORIGIN);
    let wires = [
        cell_wire(&mut topo, &cone, PATCH),
        turn_wire(&mut topo, &cone, 2.0, 10.0),
        turn_wire(&mut topo, &cone, 0.0, 10.0),
        rim_wire(&mut topo, &cone, 6.0),
    ];
    for wire in wires {
        let id = face(&mut topo, &cone, wire, &[]);
        let plain = topo.face(id).unwrap();
        assert!(ConeOutlines::of_trimmed_face(&topo, plain, &cone, Tolerance::new()).is_none());
    }
}

/// A nearly flat cone about the z axis, where the height alone places a
/// point along its generator only to a thousand times the height's error.
fn shallow() -> ConicalSurface {
    ConicalSurface::new(ORIGIN, Vec3::new(0.0, 0.0, 1.0), 1e-3).unwrap()
}

const NARROW: Cell = ((1.49, 1.51), (4.0, 9.0));

/// The review of #2910: a rim 5e-8 off its cone, inside its vertices' 1e-7,
/// moved 5e-5 along the generator in the chart, and a point of the face 1e-5
/// in from it read as off the face; moved the other way, a point off the face
/// read as on it.
#[test]
fn a_shallow_cones_rim_standing_off_within_tolerance_misplaces_nothing() {
    let cone = shallow();
    for off in [5e-8, -5e-8] {
        let mut topo = Topology::new();
        let outer = cell_wire(&mut topo, &cone, NARROW);
        lift_first_arc(&mut topo, outer, &cone, off);
        let id = face(&mut topo, &cone, outer, &[]);
        let trim = ConeTrim::new(id, cone.clone(), Tolerance::new());
        for step in [1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 1e-3] {
            let (on, below) = (
                cone.evaluate(1.5, 4.0 + step),
                cone.evaluate(1.5, 4.0 - step),
            );
            assert!(!trim.excludes(&topo, on), "{step} in, rim off by {off}");
            assert!(!trim.includes(&topo, below), "{step} out, rim off by {off}");
        }
        // Well clear of the rim both sides are decided.
        assert!(trim.includes(&topo, cone.evaluate(1.5, 4.1)));
        assert!(trim.excludes(&topo, cone.evaluate(1.5, 3.9)));
    }
}

/// The same with the rim exact and the point 5e-8 off the cone.
#[test]
fn a_point_standing_off_a_shallow_cone_within_tolerance_is_not_misread() {
    let cone = shallow();
    let mut topo = Topology::new();
    let outer = cell_wire(&mut topo, &cone, NARROW);
    let id = face(&mut topo, &cone, outer, &[]);
    let trim = ConeTrim::new(id, cone.clone(), Tolerance::new());
    for off in [5e-8, -5e-8] {
        for step in [3e-6, 1e-5, 3e-5] {
            let by = cone.normal(1.5, 4.0) * off;
            assert!(!trim.excludes(&topo, cone.evaluate(1.5, 4.0 + step) + by));
            assert!(!trim.includes(&topo, cone.evaluate(1.5, 4.0 - step) + by));
        }
    }
}

/// Oblique cones flatter and flatter, at the origin and far from it, with
/// nothing displaced: only the rounding of the projection is left to
/// misplace a point.
#[test]
fn rounding_on_an_oblique_shallow_cone_misplaces_nothing() {
    let mut decided = 0;
    for off in [0.0, 1e3, 1e5] {
        for angle in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14] {
            let apex = Point3::new(off, -off, off);
            let cone = ConicalSurface::new(apex, Vec3::new(1.0, 2.0, 3.0), angle).unwrap();
            let mut topo = Topology::new();
            let outer = cell_wire(&mut topo, &cone, PATCH);
            let id = face(&mut topo, &cone, outer, &[]);
            let trim = ConeTrim::new(id, cone.clone(), Tolerance::new());
            for u in [0.6, 1.0, 1.5, 2.0, 2.4] {
                for step in [1e-5, 1e-3, 1e-2, 0.1, 2.0] {
                    for v in [4.0 + step, 9.0 - step] {
                        let p = cone.evaluate(u, v);
                        assert!(!trim.excludes(&topo, p), "{off} {angle} ({u}, {v})");
                        decided += usize::from(trim.includes(&topo, p));
                    }
                    for v in [4.0 - step, 9.0 + step] {
                        let p = cone.evaluate(u, v);
                        assert!(!trim.includes(&topo, p), "{off} {angle} ({u}, {v})");
                        decided += usize::from(trim.excludes(&topo, p));
                    }
                }
            }
        }
    }
    assert!(decided > 500, "{decided} decided");
}
