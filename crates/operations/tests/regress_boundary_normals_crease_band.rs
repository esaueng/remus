//! Boundary normals read a crease within the linear tolerance of a sharp
//! edge (B31 seed 37 of the conformance suite).
//!
//! The suite asks for the boundary normal at the profile joints of a blended
//! prism. Where two faces meet at an angle the answer is `None`, a crease. It
//! samples the joint from its own copy of the profile, which can land a few
//! units in the last place off the edge Remus built: a unit in the last place
//! off a prism corner after `fillet_faces`, and 8.3e-12 off the bevel line of
//! a knife chamfer (whose plane `x = d cos α` is exact). Before the crease
//! band such points read as the face they fell on, a smooth surface where the
//! suite expects a crease. The query now reads a crease within the edge's
//! stated tolerance (at least the default linear tolerance, 1e-7) of an edge
//! that is not G1. Each case is built natively at the origin, a million units
//! out and turned, with the suite's joint, points half and twice the band from
//! the edge on both faces, and closed-form normals elsewhere on the part.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::unreadable_literal,
    missing_docs
)]

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::chamfer_angle_chain;
use remus_operations::distance::{point_to_edge, point_to_face, solid_boundary_normals};
use remus_operations::extrude::extrude;
use remus_operations::fillet::fillet_faces;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// The default linear tolerance, the band's least width.
const BAND: f64 = 1e-7;

/// A rigid placement: a turn about `z`, then a move.
#[derive(Clone, Copy)]
struct Pose {
    turn: f64,
    by: (f64, f64, f64),
}

impl Pose {
    fn matrix(self) -> Mat4 {
        Mat4::translation(self.by.0, self.by.1, self.by.2) * Mat4::rotation_z(self.turn)
    }
    fn point(self, p: Point3) -> Point3 {
        self.matrix().mul_point(p)
    }
    fn dir(self, v: Vec3) -> Vec3 {
        let q = Mat4::rotation_z(self.turn).mul_point(Point3::new(v.x(), v.y(), v.z()));
        Vec3::new(q.x(), q.y(), q.z())
    }
}

const POSES: [Pose; 3] = [
    Pose {
        turn: 0.0,
        by: (0.0, 0.0, 0.0),
    },
    Pose {
        turn: 0.0,
        by: (1e6, -1e6, 1e6),
    },
    Pose {
        turn: std::f64::consts::FRAC_PI_6,
        by: (1e6, -1e6, 1e6),
    },
];

/// A prism over `profile` in `z = 0`, `h` tall, placed by `pose`: its
/// profile is placed and extruded where it stands, so the prism is built at
/// its placement rather than moved there.
fn prism(topo: &mut Topology, profile: &[(f64, f64)], h: f64, pose: Pose) -> SolidId {
    let pts: Vec<Point3> = profile
        .iter()
        .map(|&(x, y)| pose.point(Point3::new(x, y, 0.0)))
        .collect();
    let wire = make_polygon_wire(topo, &pts, 1e-7).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let f = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal: up,
            d: pose.by.2,
        },
    ));
    extrude(topo, f, up, h).unwrap()
}

fn face_at(topo: &Topology, s: SolidId, p: Point3) -> FaceId {
    solid_faces(topo, s)
        .unwrap()
        .into_iter()
        .min_by(|&a, &b| {
            let da = point_to_face(topo, p, a).unwrap().distance;
            let db = point_to_face(topo, p, b).unwrap().distance;
            da.total_cmp(&db)
        })
        .unwrap()
}

#[track_caller]
fn expect(topo: &Topology, s: SolidId, p: Point3, want: Option<Vec3>, what: &str) {
    let got = solid_boundary_normals(topo, &[p], s).unwrap()[0];
    match (got, want) {
        (None, None) => {}
        (Some(g), Some(w)) => {
            let d = Vec3::new(g.x() - w.x(), g.y() - w.y(), g.z() - w.z());
            // A chamfer built a million units out and turned stands within
            // 4e-8 of its closed-form plane, so normals are compared to 1e-6.
            assert!(d.length() < 1e-6, "{what}: got {g:?}, want {w:?}");
        }
        _ => panic!("{what}: got {got:?}, want {want:?}"),
    }
}

/// The suite's `fillet_faces` case: a round of radius `r` between the prism's
/// floor side `y = 0` and its side `x = x1`, replacing the slanted face
/// between them. The round's axis is `(x1 − r, r)`; it meets both sides
/// tangentially. The corner `(x1, y1)` is a right angle the round leaves
/// alone, and the suite samples it at `y1` less a unit in the last place.
fn fillet_case(x0: f64, slant: f64, x1: f64, y1: f64, h: f64, r: f64, joint_y: f64) {
    for pose in POSES {
        let mut topo = Topology::new();
        let profile = [(0.0, 0.0), (x0, 0.0), (x1, slant), (x1, y1), (0.0, y1)];
        let s = prism(&mut topo, &profile, h, pose);
        let z = h / 2.0;
        let at = |x: f64, y: f64| pose.point(Point3::new(x, y, z));
        let n = |x: f64, y: f64| Some(pose.dir(Vec3::new(x, y, 0.0)));
        let floor = face_at(&topo, s, at(x0 / 2.0, 0.0));
        let side = face_at(&topo, s, at(x1, y1 / 2.0));
        let blended = fillet_faces(&mut topo, s, floor, side, r).unwrap();

        // The suite's joint, and the input prism's, read as the crease.
        expect(&topo, blended, at(x1, joint_y), None, "joint");
        expect(&topo, s, at(x1, joint_y), None, "joint on the input");

        // Either side of the band on both faces of the corner.
        expect(&topo, blended, at(x1, y1 - 0.5 * BAND), None, "side, half");
        expect(
            &topo,
            blended,
            at(x1, y1 - 2.0 * BAND),
            n(1.0, 0.0),
            "side, twice",
        );
        expect(&topo, blended, at(x1 - 0.5 * BAND, y1), None, "top, half");
        expect(
            &topo,
            blended,
            at(x1 - 2.0 * BAND, y1),
            n(0.0, 1.0),
            "top, twice",
        );
        expect(&topo, blended, at(0.0, y1), None, "far corner");

        // The round's tangent joints keep their faces' normals within the
        // band: a G1 edge is no crease. On the joint itself the turned round
        // leaves the planes' normals 2e-12 apart, past the angular tolerance
        // the coincident feet are compared at, and reads as a crease there,
        // as it did before the band; only the unturned placements are read
        // on the joint.
        let (cx, cy) = (x1 - r, r);
        let offsets: &[f64] = if pose.turn == 0.0 {
            &[0.0, 0.5 * BAND]
        } else {
            &[0.5 * BAND]
        };
        for &off in offsets {
            expect(
                &topo,
                blended,
                at(cx - off, 0.0),
                n(0.0, -1.0),
                "floor joint",
            );
            expect(&topo, blended, at(x1, cy + off), n(1.0, 0.0), "side joint");
        }
        // The round's middle, against its closed-form normal.
        let a = -std::f64::consts::FRAC_PI_4;
        expect(
            &topo,
            blended,
            at(cx + r * a.cos(), cy + r * a.sin()),
            n(a.cos(), a.sin()),
            "round",
        );
    }
}

#[test]
fn fillet_faces_corner_a_unit_off_reads_as_a_crease() {
    // conformance case fillet-faces-1a7b919f7024ef2f
    fillet_case(
        7.965383992502218,
        1.310936995468278,
        9.276320987970497,
        7.772731213357562,
        9.429862319607121,
        3.4421943693760424,
        7.772731213357561,
    );
}

#[test]
fn fillet_faces_second_corner_a_unit_off_reads_as_a_crease() {
    // conformance case fillet-faces-8896234809b9dfdd
    fillet_case(
        3.7949059667171388,
        0.4598684607377462,
        4.254774427454885,
        5.876950145060156,
        4.801260274432492,
        1.531461434272061,
        5.876950145060155,
    );
}

/// The suite's knife-edge chamfer: a wedge with its tip on the origin and its
/// sides out to `(l, ±w)`, its tip edge chamfered at setback `d` along both
/// sides. The sides lean `α = atan(w / l)` off `x`, so the bevel is the plane
/// `x = d cos α` and meets the `+y` side along `y = x tan α`.
fn chamfer_case(l: f64, w: f64, h: f64, d: f64, edge_z: f64, joint: (f64, f64, f64)) {
    for pose in POSES {
        let mut topo = Topology::new();
        let s = prism(&mut topo, &[(0.0, 0.0), (l, -w), (l, w)], h, pose);
        let at = |x: f64, y: f64, z: f64| pose.point(Point3::new(x, y, z));
        let tip = solid_edges(&topo, s)
            .unwrap()
            .into_iter()
            .min_by(|&a, &b| {
                let p = at(0.0, 0.0, edge_z);
                let da = point_to_edge(&topo, p, a).unwrap().distance;
                let db = point_to_edge(&topo, p, b).unwrap().distance;
                da.total_cmp(&db)
            })
            .unwrap();
        let r = chamfer_angle_chain(&mut topo, s, &[tip], d, std::f64::consts::PI / 36.0)
            .unwrap()
            .solid;

        let len = l.hypot(w);
        let (cos, sin) = (l / len, w / len);
        let xc = d * cos;
        let yc = d * sin;
        let z = joint.2;
        let bevel = Some(pose.dir(Vec3::new(-1.0, 0.0, 0.0)));
        let upper = Some(pose.dir(Vec3::new(-w / len, l / len, 0.0)));

        // The suite's joint, 8.3e-12 off the exact bevel line.
        expect(&topo, r, at(joint.0, joint.1, z), None, "joint");
        // The exact bevel line, and points half and twice the band from it
        // along the bevel (towards `y = 0`) and along the side.
        expect(&topo, r, at(xc, yc, z), None, "bevel line");
        expect(&topo, r, at(xc, yc - 0.5 * BAND, z), None, "bevel, half");
        expect(&topo, r, at(xc, yc - 2.0 * BAND, z), bevel, "bevel, twice");
        let along = |s: f64| at(xc + s * cos, yc + s * sin, z);
        expect(&topo, r, along(0.5 * BAND), None, "side, half");
        expect(&topo, r, along(2.0 * BAND), upper, "side, twice");
        // The bevel's middle, against its closed-form plane.
        expect(&topo, r, at(xc, 0.0, z), bevel, "bevel middle");
    }
}

#[test]
fn knife_chamfer_joint_off_the_bevel_line_reads_as_a_crease() {
    // conformance case chamfer-knife-edge-at-zero-degrees-e5bd7aba67e9aa75
    chamfer_case(
        69.99898274535855,
        0.48608681958703653,
        12.697264977566967,
        0.11012747143285846,
        3.1700974043843986,
        (
            0.11012481625971304,
            0.0007647285659567737,
            6.348632488783483,
        ),
    );
}

#[test]
fn second_knife_chamfer_joint_off_the_bevel_line_reads_as_a_crease() {
    // conformance case chamfer-knife-edge-at-zero-degrees-520b684074c09e11
    chamfer_case(
        44.71285698764434,
        0.1946757204059599,
        5.749889374495448,
        0.06890768206268054,
        4.51559489809791,
        (0.0689070289471303, 0.0003000149488328052, 2.874944687247724),
    );
}
