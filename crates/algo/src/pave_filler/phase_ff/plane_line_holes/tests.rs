//! Closed-form oracles for cutting a plane × plane line where it crosses
//! a hole of a planar face.
//!
//! The expected windows share no code with the helper: a line `y = c`
//! meets a circle about the origin of radius `r` at `x = ±√(r² − c²)`, and
//! a square hole's sides at their own coordinates; each window is then the
//! fraction of the segment's length outside those crossings.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::curves::Circle3D;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{Face, FaceId};

use super::super::plane_hole_tests::{circle_wire, plane_at, polygon_wire};
use super::windows_outside_holes;

const SCALES: [f64; 3] = [0.1, 1.0, 10.0];
const PLACEMENTS: [(f64, f64); 2] = [(0.0, 0.0), (1e3, -2e3)];

/// A square plate of half-width `10 s` about `at`, at height `z`, with
/// the given holes (each a wire builder run on the topology).
fn plate(
    topo: &mut Topology,
    s: f64,
    at: (f64, f64),
    z: f64,
    holes: &[&dyn Fn(&mut Topology) -> remus_topology::wire::WireId],
) -> FaceId {
    let h = 10.0 * s;
    let outer = polygon_wire(
        topo,
        &[
            (at.0 - h, at.1 - h),
            (at.0 + h, at.1 - h),
            (at.0 + h, at.1 + h),
            (at.0 - h, at.1 + h),
        ],
        z,
    );
    let inner = holes.iter().map(|make| make(topo)).collect();
    topo.add_face(Face::new(outer, inner, plane_at(z)))
}

fn round_hole(
    at: (f64, f64),
    z: f64,
    r: f64,
    forward: bool,
) -> impl Fn(&mut Topology) -> remus_topology::wire::WireId {
    move |topo: &mut Topology| {
        let circle =
            Circle3D::new(Point3::new(at.0, at.1, z), Vec3::new(0.0, 0.0, 1.0), r).unwrap();
        circle_wire(topo, &circle, forward)
    }
}

fn square_hole(
    lo: (f64, f64),
    hi: (f64, f64),
    z: f64,
) -> impl Fn(&mut Topology) -> remus_topology::wire::WireId {
    // A hole runs clockwise seen from the plane's normal.
    move |topo: &mut Topology| {
        polygon_wire(
            topo,
            &[(lo.0, lo.1), (lo.0, hi.1), (hi.0, hi.1), (hi.0, lo.1)],
            z,
        )
    }
}

fn windows(
    topo: &Topology,
    face: FaceId,
    a: (f64, f64),
    b: (f64, f64),
    z: f64,
    ends: &[(f64, f64)],
) -> Option<Vec<(f64, f64)>> {
    let (start, end) = (Point3::new(a.0, a.1, z), Point3::new(b.0, b.1, z));
    // The vertices the earlier phases put on the hole edges: here, the
    // closed-form crossings at the expected windows' ends.
    let anchors: Vec<Point3> = ends
        .iter()
        .flat_map(|&(f0, f1)| [f0, f1])
        .map(|f| start + (end - start) * f)
        .collect();
    windows_outside_holes(topo, face, start, end, &anchors, Tolerance::new()).unwrap()
}

fn assert_windows(got: Option<Vec<(f64, f64)>>, want: &[(f64, f64)]) {
    let got = got.expect("the segment crosses a hole");
    assert_eq!(got.len(), want.len(), "windows {got:?}, want {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!(
            (g.0 - w.0).abs() < 1e-12 && (g.1 - w.1).abs() < 1e-12,
            "windows {got:?}, want {want:?}"
        );
    }
}

#[test]
fn a_line_across_a_round_hole_is_cut_at_its_rim() {
    for s in SCALES {
        for at in PLACEMENTS {
            for forward in [true, false] {
                let mut topo = Topology::new();
                let z = 3.0 * s;
                let r = 2.0 * s;
                let face = plate(&mut topo, s, at, z, &[&round_hole(at, z, r, forward)]);
                // Along `y = 0` and `y = r / 2` across the whole plate.
                for c in [0.0, 0.5 * r] {
                    let half = (r * r - c * c).sqrt();
                    let h = 10.0 * s;
                    let want = [(0.0, (h - half) / (2.0 * h)), ((h + half) / (2.0 * h), 1.0)];
                    let got = windows(
                        &topo,
                        face,
                        (at.0 - h, at.1 + c),
                        (at.0 + h, at.1 + c),
                        z,
                        &want,
                    );
                    assert_windows(got, &want);
                }
            }
        }
    }
}

#[test]
fn a_line_ending_inside_a_hole_keeps_the_part_before_it() {
    let mut topo = Topology::new();
    let face = plate(
        &mut topo,
        1.0,
        (0.0, 0.0),
        0.0,
        &[&round_hole((0.0, 0.0), 0.0, 2.0, false)],
    );
    // From the plate's edge to the hole's centre: material up to x = −2.
    let want = [(0.0, 0.8)];
    let got = windows(&topo, face, (-10.0, 0.0), (0.0, 0.0), 0.0, &want);
    assert_windows(got, &want);
}

#[test]
fn a_line_across_a_square_hole_is_cut_at_its_sides() {
    for s in SCALES {
        let mut topo = Topology::new();
        let face = plate(
            &mut topo,
            s,
            (0.0, 0.0),
            0.0,
            &[&square_hole((2.0 * s, 2.0 * s), (4.0 * s, 4.0 * s), 0.0)],
        );
        let want = [(0.0, 0.6), (0.7, 1.0)];
        let got = windows(
            &topo,
            face,
            (-10.0 * s, 3.0 * s),
            (10.0 * s, 3.0 * s),
            0.0,
            &want,
        );
        assert_windows(got, &want);
    }
}

#[test]
fn two_holes_leave_three_windows() {
    let mut topo = Topology::new();
    let face = plate(
        &mut topo,
        1.0,
        (0.0, 0.0),
        0.0,
        &[
            &round_hole((-5.0, 0.0), 0.0, 1.0, false),
            &square_hole((4.0, -1.0), (6.0, 1.0), 0.0),
        ],
    );
    let want = [(0.0, 0.2), (0.3, 0.7), (0.8, 1.0)];
    let got = windows(&topo, face, (-10.0, 0.0), (10.0, 0.0), 0.0, &want);
    assert_windows(got, &want);
    // A crossing where the earlier phases put no vertex on the hole edge
    // (here the second hole's far side) leaves the line whole.
    let partial = [(0.0, 0.2), (0.3, 0.7)];
    assert!(windows(&topo, face, (-10.0, 0.0), (10.0, 0.0), 0.0, &partial).is_none());
}

/// A square inner wire wound the way an outline is (counter-clockwise
/// seen from the plane's normal): an island standing in a hole.
fn square_island(
    lo: (f64, f64),
    hi: (f64, f64),
    z: f64,
) -> impl Fn(&mut Topology) -> remus_topology::wire::WireId {
    move |topo: &mut Topology| {
        polygon_wire(
            topo,
            &[(lo.0, lo.1), (hi.0, lo.1), (hi.0, hi.1), (lo.0, hi.1)],
            z,
        )
    }
}

#[test]
fn an_island_in_a_hole_is_material() {
    // A plate `[-10, 10]²` with a hole `[-5, 5]²` holding an island
    // `[-2, 2]²`: along `y = 0` the plate is material on `|x| > 5` and
    // `|x| < 2`, so the windows end at `x = ±5` and `x = ±2`. The island
    // is read the same whichever way its wire runs.
    for s in SCALES {
        for island_as_outline in [true, false] {
            let mut topo = Topology::new();
            let island: &dyn Fn(&mut Topology) -> remus_topology::wire::WireId =
                if island_as_outline {
                    &square_island((-2.0 * s, -2.0 * s), (2.0 * s, 2.0 * s), 0.0)
                } else {
                    &square_hole((-2.0 * s, -2.0 * s), (2.0 * s, 2.0 * s), 0.0)
                };
            let face = plate(
                &mut topo,
                s,
                (0.0, 0.0),
                0.0,
                &[
                    &square_hole((-5.0 * s, -5.0 * s), (5.0 * s, 5.0 * s), 0.0),
                    island,
                ],
            );
            let want = [(0.0, 0.25), (0.4, 0.6), (0.75, 1.0)];
            let got = windows(&topo, face, (-10.0 * s, 0.0), (10.0 * s, 0.0), 0.0, &want);
            assert_windows(got, &want);
        }
    }
    // A round island of radius 2 in the same hole.
    let mut topo = Topology::new();
    let face = plate(
        &mut topo,
        1.0,
        (0.0, 0.0),
        0.0,
        &[
            &square_hole((-5.0, -5.0), (5.0, 5.0), 0.0),
            &round_hole((0.0, 0.0), 0.0, 2.0, true),
        ],
    );
    let want = [(0.0, 0.25), (0.4, 0.6), (0.75, 1.0)];
    assert_windows(
        windows(&topo, face, (-10.0, 0.0), (10.0, 0.0), 0.0, &want),
        &want,
    );
}

#[test]
fn nested_inner_wires_alternate_void_and_material() {
    // A hole `[-8, 8]²` holding an island `[-5, 5]²` holding a hole
    // `[-2, 2]²`: void on `5 < |x| < 8` and `|x| < 2`.
    let mut topo = Topology::new();
    let face = plate(
        &mut topo,
        1.0,
        (0.0, 0.0),
        0.0,
        &[
            &square_hole((-8.0, -8.0), (8.0, 8.0), 0.0),
            &square_island((-5.0, -5.0), (5.0, 5.0), 0.0),
            &square_hole((-2.0, -2.0), (2.0, 2.0), 0.0),
        ],
    );
    let want = [(0.0, 0.1), (0.25, 0.4), (0.6, 0.75), (0.9, 1.0)];
    assert_windows(
        windows(&topo, face, (-10.0, 0.0), (10.0, 0.0), 0.0, &want),
        &want,
    );
}

#[test]
fn lines_that_do_not_enter_a_hole_are_left_alone() {
    let mut topo = Topology::new();
    let face = plate(
        &mut topo,
        1.0,
        (0.0, 0.0),
        0.0,
        &[
            &round_hole((0.0, 0.0), 0.0, 2.0, true),
            &square_hole((4.0, 4.0), (6.0, 6.0), 0.0),
        ],
    );
    // Clear of both holes.
    assert!(windows(&topo, face, (-10.0, -5.0), (10.0, -5.0), 0.0, &[]).is_none());
    // Tangent to the round hole: its two crossings merge into one.
    assert!(windows(&topo, face, (-10.0, 2.0), (10.0, 2.0), 0.0, &[]).is_none());
    // Along a side of the square hole: not read.
    assert!(windows(&topo, face, (-10.0, 4.0), (10.0, 4.0), 0.0, &[]).is_none());
    // Off the plate's plane.
    assert!(windows(&topo, face, (-10.0, 0.0), (10.0, 0.0), 1e-3, &[]).is_none());
    // Wholly inside the round hole: not dropped here.
    assert!(windows(&topo, face, (-1.0, 0.0), (1.0, 0.0), 0.0, &[]).is_none());
    // Inside the square hole and running along its side for part of the
    // way (a section retracing a hole edge): not read.
    assert!(windows(&topo, face, (5.0, 6.0), (8.0, 6.0), 0.0, &[(0.0, 1.0)]).is_none());
}

#[test]
fn a_face_without_holes_is_not_read() {
    let mut topo = Topology::new();
    let face = plate(&mut topo, 1.0, (0.0, 0.0), 0.0, &[]);
    assert!(windows(&topo, face, (-10.0, 0.0), (10.0, 0.0), 0.0, &[]).is_none());
}
