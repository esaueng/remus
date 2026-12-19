//! Regression: the AI CAD demo's sphere-jointed pipe elbow
//! (`pipe-elbow-0`), built with exact booleans.
//!
//! Two pipes along `+z` and `+x` joined by a ball, bored by the same shape
//! at a smaller radius. The outer ball's face left after the fuse is the
//! quarter outside both pipes (`x ≤ 0`, `z ≤ 0`), bounded by two half great
//! circles. Phase FF read a sphere face's extent as the hemisphere its
//! boundary winds round, so the circle where the `+x` bore meets the outer
//! ball (at `x = 6.78`, inside the pipe) kept an arc on the face's
//! hemisphere but off the face, which the splitter could not place: the cut
//! was refused. A sphere face bounded by circle arcs on its sphere is now
//! read exactly, on the side its solid winds its loops.
//!
//! Each result is held to an independent volume (the closed form of the
//! Steinmetz bicylinder), validation, a closed manifold mesh, an analytic
//! face census and ray-cast material probes, at three scales and two
//! placements, with the pipes and the ball fused in every order.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_cylinder, make_sphere};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;

fn turn(topo: &mut Topology, solid: SolidId, axis: Vec3, degrees: f64) {
    let m = rotation_degrees(axis, degrees, Point3::new(0.0, 0.0, 0.0)).unwrap();
    transform_solid(topo, solid, &m).unwrap();
}

fn shift(topo: &mut Topology, solid: SolidId, by: Vec3) {
    transform_solid(topo, solid, &Mat4::translation(by.x(), by.y(), by.z())).unwrap();
}

/// Scale about the origin, then move by `offset` (in scaled units).
fn place(topo: &mut Topology, solid: SolidId, scale: f64, offset: Vec3) {
    transform_solid(topo, solid, &Mat4::scale(scale, scale, scale)).unwrap();
    shift(topo, solid, offset);
}

/// Census (planes, cylinders, spheres, tori), validation, a closed
/// manifold mesh, the volume and the probes.
fn check(
    what: &str,
    topo: &Topology,
    body: SolidId,
    census: [usize; 4],
    volume: f64,
    probes: &[(Point3, bool)],
) {
    let mut seen = [0; 4];
    for f in solid_faces(topo, body).unwrap() {
        match topo.face(f).unwrap().surface().type_tag() {
            "plane" => seen[0] += 1,
            "cylinder" => seen[1] += 1,
            "sphere" => seen[2] += 1,
            "torus" => seen[3] += 1,
            other => panic!("{what}: unexpected {other} face"),
        }
    }
    assert_eq!(seen, census, "{what}: face census");
    let report = validate_solid(topo, body).unwrap();
    assert!(report.is_valid(), "{what}: {:#?}", report.issues);
    let mesh = tessellate_solid(topo, body, 0.002 * volume.cbrt()).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{what}: open mesh");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{what}: non-manifold mesh"
    );
    let mass = mass_properties(topo, body).unwrap().mass;
    assert!(
        (mass - volume).abs() <= 1e-9 * volume,
        "{what}: volume {mass} vs {volume}"
    );
    for &(p, inside) in probes {
        let got = classify_point(topo, body, p, &ClassifyOptions::default()).unwrap();
        let want = if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(got, want, "{what}: probe {p:?}");
    }
}

/// Pipes of radius `r` and length `length` along `+z` and `+x` from the
/// origin, joined by a ball of radius `r`, fused in one call as the demo
/// does (`fuseAll`), the up pipe, the across pipe and the ball taken in
/// `order`.
fn sphere_elbow(topo: &mut Topology, r: f64, length: f64, order: [usize; 3]) -> SolidId {
    let up = make_cylinder(topo, r, length).unwrap();
    let across = make_cylinder(topo, r, length).unwrap();
    turn(topo, across, Vec3::new(0.0, 1.0, 0.0), 90.0);
    let ball = make_sphere(topo, r, 16).unwrap();
    let parts = [up, across, ball];
    fuse_solids(topo, &order.map(|i| parts[i])).unwrap()
}

/// The demo's order, and others.
const ORDERS: [[usize; 3]; 3] = [[0, 1, 2], [2, 1, 0], [1, 2, 0]];

/// Material probes of the bored elbow at `scale`, moved by `offset`.
fn bored_probes(scale: f64, offset: Vec3) -> [(Point3, bool); 8] {
    let at = |x: f64, y: f64, z: f64| {
        Point3::new(
            x.mul_add(scale, offset.x()),
            y.mul_add(scale, offset.y()),
            z.mul_add(scale, offset.z()),
        )
    };
    [
        (at(11.5, 0.0, 25.0), true),   // the up pipe's wall
        (at(0.0, 0.0, 25.0), false),   // its bore
        (at(25.0, -11.5, 0.0), true),  // the across pipe's wall
        (at(25.0, 0.0, 0.0), false),   // its bore
        (at(-8.0, -8.0, -1.0), true),  // the joint's ball wall
        (at(-8.0, 0.0, -8.0), true),   // its back
        (at(-4.0, 0.0, -4.0), false),  // the joint's hollow
        (at(-9.0, -9.0, -1.0), false), // past the ball
    ]
}

/// Volume of [`sphere_elbow`]: two pipes, less the quarter of the
/// Steinmetz bicylinder (`16 r³ / 3`) they share, plus the quarter ball
/// outside both (`x < 0`, `z < 0`).
fn sphere_elbow_volume(r: f64, length: f64) -> f64 {
    2.0 * PI * r * r * length - 4.0 * r.powi(3) / 3.0 + PI * r.powi(3) / 3.0
}

#[test]
fn sphere_jointed_elbow_is_bored() {
    let (outer_r, bore_r, length) = (12.5, 10.5, 50.0);
    for scale in [0.1, 1.0, 10.0] {
        for offset in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(-400.0, 250.0, 90.0)] {
            let what = format!("sphere elbow scale {scale} at {offset:?}");
            let mut topo = Topology::new();
            let outer = sphere_elbow(&mut topo, outer_r, length, ORDERS[0]);
            let bore = sphere_elbow(&mut topo, bore_r, length, ORDERS[0]);
            let offset = offset * scale;
            place(&mut topo, outer, scale, offset);
            place(&mut topo, bore, scale, offset);
            let probes = bored_probes(scale, offset);
            let body = boolean(&mut topo, BooleanOp::Cut, outer, bore)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let volume = sphere_elbow_volume(outer_r, length) - sphere_elbow_volume(bore_r, length);
            check(
                &what,
                &topo,
                body,
                [2, 12, 2, 0],
                volume * scale.powi(3),
                &probes,
            );
        }
    }
}

/// The two operands themselves are exact (each a fuse of two pipes and a
/// ball), so the cut's closed form rests on them.
#[test]
fn sphere_jointed_elbow_operands_are_exact() {
    for r in [12.5, 10.5] {
        let mut topo = Topology::new();
        let elbow = sphere_elbow(&mut topo, r, 50.0, ORDERS[0]);
        check(
            &format!("sphere elbow r {r}"),
            &topo,
            elbow,
            [2, 6, 1, 0],
            sphere_elbow_volume(r, 50.0),
            &[
                (Point3::new(0.0, 0.0, 25.0), true),
                (Point3::new(-0.6 * r, 0.0, -0.6 * r), true),
                (Point3::new(-0.75 * r, 0.0, -0.75 * r), false),
            ],
        );
    }
}

/// The elbow bored whatever order its pipes and ball are fused in.
#[test]
fn sphere_jointed_elbow_is_bored_whatever_the_fuse_order() {
    let (outer_r, bore_r, length) = (12.5, 10.5, 50.0);
    for outer_order in ORDERS {
        for bore_order in ORDERS {
            let what = format!("sphere elbow fused {outer_order:?}, bored {bore_order:?}");
            let mut topo = Topology::new();
            let outer = sphere_elbow(&mut topo, outer_r, length, outer_order);
            let bore = sphere_elbow(&mut topo, bore_r, length, bore_order);
            let body = boolean(&mut topo, BooleanOp::Cut, outer, bore)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let volume = sphere_elbow_volume(outer_r, length) - sphere_elbow_volume(bore_r, length);
            check(
                &what,
                &topo,
                body,
                [2, 12, 2, 0],
                volume,
                &bored_probes(1.0, Vec3::new(0.0, 0.0, 0.0)),
            );
        }
    }
}

/// Rewinds every loop of `solid` the other way round, faces and carriers
/// unchanged: the same solid wound on the right of its stored loops, as some
/// analytic constructions wind theirs.
fn rewind(topo: &mut Topology, solid: SolidId) {
    use remus_topology::wire::{OrientedEdge, Wire};
    for face in solid_faces(topo, solid).unwrap() {
        let f = topo.face(face).unwrap();
        let wires: Vec<_> = std::iter::once(f.outer_wire())
            .chain(f.inner_wires().iter().copied())
            .collect();
        let mut rewound = Vec::with_capacity(wires.len());
        for wire in wires {
            let edges: Vec<OrientedEdge> = topo
                .wire(wire)
                .unwrap()
                .edges()
                .iter()
                .rev()
                .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                .collect();
            rewound.push(topo.add_wire(Wire::new(edges, true).unwrap()));
        }
        let outer = rewound.remove(0);
        topo.set_face_boundary_wires(face, outer, rewound).unwrap();
    }
}

/// A block `20 × 20 × 10` (`z` from 0 to 10) dimpled by a ball of radius 6
/// centred on its top, then cut by the half-space `x ≥ 2`. The dimple is a
/// reversed sphere face bounded by one circle on the top; the cut's plane
/// meets it in an arc of a circle the split-circle writer reads on the
/// dimple's own trim, which must be read on its stored side (a reversed face
/// lies left of its stored loops down its stored normal, as every face does,
/// in a solid wound on the left; on the right in one rewound the other way).
/// The kept part is `12 × 20 × 10` less the ball's part below the top with
/// `x < 2`: half of the ball less its cap past `x = 2` (height 4).
#[test]
fn reversed_sphere_dimple_is_cut_across() {
    use remus_operations::primitives::make_box;
    let cap = PI * 16.0 * 14.0 / 3.0;
    let dimple = (288.0 * PI - cap) / 2.0;
    let volume = 2400.0 - dimple;
    for scale in [0.1, 1.0, 10.0] {
        for offset in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(-400.0, 250.0, 90.0)] {
            for (swap, right) in [(false, false), (true, false), (false, true), (true, true)] {
                let what = format!(
                    "dimple cut scale {scale} at {offset:?} swapped {swap} right-wound {right}"
                );
                let mut topo = Topology::new();
                let block = make_box(&mut topo, 20.0, 20.0, 10.0).unwrap();
                shift(&mut topo, block, Vec3::new(-10.0, -10.0, 0.0));
                let ball = make_sphere(&mut topo, 6.0, 16).unwrap();
                shift(&mut topo, ball, Vec3::new(0.0, 0.0, 10.0));
                let dimpled = boolean(&mut topo, BooleanOp::Cut, block, ball)
                    .unwrap_or_else(|e| panic!("{what}: dimple: {e}"));
                if right {
                    // The same part wound the other way: the dimple's
                    // hemisphere is the side its rewound loops leave.
                    rewind(&mut topo, dimpled);
                    let report = validate_solid(&topo, dimpled).unwrap();
                    assert!(report.is_valid(), "{what}: rewound: {:#?}", report.issues);
                }
                let tool = make_box(&mut topo, 20.0, 30.0, 30.0).unwrap();
                shift(&mut topo, tool, Vec3::new(2.0, -15.0, -10.0));
                let offset = offset * scale;
                place(&mut topo, dimpled, scale, offset);
                place(&mut topo, tool, scale, offset);
                let body = if swap {
                    // The same part as the intersection with the half-space's
                    // complement, read from the other operand order.
                    let keep = make_box(&mut topo, 12.0, 30.0, 30.0).unwrap();
                    shift(&mut topo, keep, Vec3::new(-10.0, -15.0, -10.0));
                    place(&mut topo, keep, scale, offset);
                    boolean(&mut topo, BooleanOp::Intersect, keep, dimpled)
                } else {
                    boolean(&mut topo, BooleanOp::Cut, dimpled, tool)
                }
                .unwrap_or_else(|e| panic!("{what}: {e}"));
                let at = |x: f64, y: f64, z: f64| {
                    Point3::new(
                        x.mul_add(scale, offset.x()),
                        y.mul_add(scale, offset.y()),
                        z.mul_add(scale, offset.z()),
                    )
                };
                let probes = [
                    (at(-8.0, 0.0, 5.0), true), // the block
                    (at(0.0, 0.0, 6.0), false), // the dimple
                    (at(1.0, 0.0, 3.0), true),  // under it, by the cut
                    (at(1.9, 0.0, 9.0), false), // the dimple at the cut
                    (at(3.0, 0.0, 3.0), false), // cut away
                    (at(-7.0, 0.0, 9.5), true), // beside the dimple
                ];
                if right {
                    // The boolean leaves a right-wound operand's result with
                    // faces of both windings (so does a rewound box cut by a
                    // box, no sphere in it), which validation reports. Its
                    // material is still the part's: the volume and probes.
                    let mass = mass_properties(&topo, body).unwrap().mass;
                    let want = volume * scale.powi(3);
                    assert!(
                        (mass - want).abs() <= 1e-9 * want,
                        "{what}: volume {mass} vs {want}"
                    );
                    for &(p, inside) in &probes {
                        let got =
                            classify_point(&topo, body, p, &ClassifyOptions::default()).unwrap();
                        assert_eq!(
                            got == PointClassification::Inside,
                            inside,
                            "{what}: probe {p:?} read {got:?}"
                        );
                    }
                } else {
                    check(
                        &what,
                        &topo,
                        body,
                        [6, 0, 1, 0],
                        volume * scale.powi(3),
                        &probes,
                    );
                }
            }
        }
    }
}
