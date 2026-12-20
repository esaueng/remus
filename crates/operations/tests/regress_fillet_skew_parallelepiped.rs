//! Every edge of a skew parallelepiped rounded at one radius (kernel bench
//! `fillet-every-edge-of-a-convex-polyhedron`, seed 1).
//!
//! At some corners of these bodies a face's angle is obtuse enough that the
//! corner ball's centre projects onto an edge behind the vertex. The rolling
//! ball engine recorded only exact stations ahead of the vertex, so those
//! stripes kept an angle estimate, their end contacts missed the corner
//! ball, and the corner was closed by a flat facet: the volume came back
//! 0.17 short and the area 0.58 to 0.66 short.
//!
//! A convex polyhedron rounded at radius `r` everywhere is its core (each
//! plane moved in by `r`) grown by a ball of radius `r`. Everything here is
//! read from that core alone, independently of the kernel: Steiner's
//! formula for volume and area, one plane per core face (the core face
//! moved out by `r`), one cylinder per core edge (length times dihedral
//! turn times `r`), one sphere per core vertex (the normal cone's solid
//! angle times `r²`), and every B-rep vertex a core vertex moved out along
//! one of its planes' normals.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::unreadable_literal,
    clippy::approx_constant,
    missing_docs
)]

use std::f64::consts::PI;

use remus_math::compact_sort::CompactSort;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::blend_ops::fillet_cascade_mitered;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::{
    face_area, mass_properties, solid_area_with_ruled_walls, solid_volume,
};
use remus_operations::primitives::make_box;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

type V3 = [f64; 3];
/// A placed box: origin and its x, y and z axes. The box spans
/// `[0, SIZE]` along x from its origin, so its face through the origin is
/// the half-space `-x · p <= -x · origin`.
type Frame = (V3, V3, V3, V3);

const SIZE: f64 = 10_000.0;

struct Case {
    name: &'static str,
    radius: f64,
    frames: &'static [Frame],
}

const SKEW_34B89F7F: Case = Case {
    name: "skew 34b89f7f91a1b634",
    radius: 0.379_898_248_879_664_3,
    frames: &[
        (
            [-5000.0, 5000.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, -1.0, 0.0],
            [1.0, 0.0, -0.0],
        ),
        (
            [-5000.0, -5000.0, 2.91399510083866],
            [-0.0, -0.0, -1.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
        ),
        (
            [-4581.565678955081, -5054.685814517138, -1859.948183670742],
            [
                0.40046252905463564,
                -0.02594298449033755,
                -0.9159458086474873,
            ],
            [0.0, 0.9995991248742584, -0.028312356853797602],
            [
                0.9163131357910163,
                0.011338038029169134,
                0.40030199358794605,
            ],
        ),
        (
            [-4580.404701409336, 4941.2302231375725, -2145.7271629895217],
            [
                -0.40046252905463564,
                0.02594298449033755,
                0.9159458086474873,
            ],
            [0.0, -0.9995991248742584, 0.028312356853797602],
            [
                0.9163131357910163,
                0.011338038029169134,
                0.40030199358794605,
            ],
        ),
        (
            [-5000.0, -4479.5238620458185, -2221.2307330311523],
            [0.0, 0.44424614660623046, -0.8959047724091638],
            [-0.0, 0.8959047724091638, 0.44424614660623046],
            [1.0, 0.0, 0.0],
        ),
        (
            [-5000.0, 4480.401787537416, 2219.460233402174],
            [-0.0, -0.44424614660623046, 0.8959047724091638],
            [0.0, -0.8959047724091638, -0.44424614660623046],
            [1.0, 0.0, 0.0],
        ),
    ],
};

const SKEW_7F950544: Case = Case {
    name: "skew 7f9505448e7a8d64",
    radius: 0.304_357_736_365_718_33,
    frames: &[
        (
            [-5000.0, 5000.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, -1.0, 0.0],
            [1.0, 0.0, -0.0],
        ),
        (
            [-5000.0, -5000.0, 2.6260547981667393],
            [-0.0, -0.0, -1.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
        ),
        (
            [-4619.65668388859, -5154.881874445369, -1444.2870156302265],
            [0.3825583418514603, -0.085071744809084, -0.9200064746049341],
            [0.0, 0.9957519979931926, -0.09207583012150912],
            [0.9239313367777181, 0.035224376895881274, 0.3809332332475544],
        ),
        (
            [-4618.41376858442, 4802.361711112135, -2368.034377603183],
            [-0.3825583418514603, 0.085071744809084, 0.9200064746049341],
            [0.0, -0.9957519979931926, 0.09207583012150912],
            [0.9239313367777181, 0.035224376895881274, 0.3809332332475544],
        ),
        (
            [-5000.000000000001, -4507.8619339441275, -2163.1414157418167],
            [0.0, 0.4326282831483634, -0.9015723867888256],
            [-0.0, 0.9015723867888256, 0.4326282831483634],
            [1.0000000000000002, 0.0, 0.0],
        ),
        (
            [-5000.000000000001, 4508.612505187441, 2161.577268565945],
            [-0.0, -0.4326282831483634, 0.9015723867888256],
            [0.0, -0.9015723867888256, -0.4326282831483634],
            [1.0000000000000002, 0.0, 0.0],
        ),
    ],
};

/// A skew parallelepiped of the same family whose corner balls all stand
/// ahead of their vertices: rounded right before the change too.
const SKEW_9BF84A3C: Case = Case {
    name: "skew 9bf84a3c40fd89cd",
    radius: 0.450_383_551_986_444_86,
    frames: &[
        (
            [-5000.0, 5000.0, 0.0],
            [0.0, -0.0, 1.0],
            [0.0, -1.0, -0.0],
            [1.0, 0.0, 0.0],
        ),
        (
            [-5000.0, -5000.0, 2.837955642175461],
            [-0.0, 0.0, -1.0],
            [-0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
        ),
        (
            [-4747.358787513357, -4947.567507063803, -1727.4722300709143],
            [0.313852483986965, 0.0301938657984543, -0.9489915430410097],
            [-0.0, 0.999494229862166, 0.03180069924130349],
            [
                0.9494717575026714,
                -0.009980728449405495,
                0.31369374677287937,
            ],
        ),
        (
            [-4746.5948660762, 5047.448283859276, -1411.7750966534213],
            [-0.313852483986965, -0.0301938657984543, 0.9489915430410097],
            [0.0, -0.999494229862166, -0.03180069924130349],
            [
                0.9494717575026714,
                -0.009980728449405495,
                0.31369374677287937,
            ],
        ),
        (
            [-5000.0, -4153.644078098372, -2783.386583368959],
            [0.0, 0.5566773166737917, -0.8307288156196744],
            [-0.0, 0.8307288156196744, 0.5566773166737917],
            [1.0, 0.0, 0.0],
        ),
        (
            [-5000.0, 4154.892763219171, 2781.5231722321782],
            [-0.0, -0.5566773166737917, 0.8307288156196744],
            [0.0, -0.8307288156196744, -0.5566773166737917],
            [1.0, 0.0, 0.0],
        ),
    ],
};

/// A regular octahedron of the same family: every vertex fully rounded
/// with four faces, each corner ball ahead of its vertex.
const OCTAHEDRON_245D6D93: Case = Case {
    name: "octahedron 245d6d9345a8608c",
    radius: 1.353_737_498_710_763_8,
    frames: &[
        (
            [-4078.9239338812313, -1490.733482856023, 5580.334329009453],
            [
                -0.5773502691896258,
                -0.5773502691896258,
                -0.5773502691896258,
            ],
            [0.0, 0.7071067811865476, -0.7071067811865476],
            [0.8164965809277261, -0.4082482904638631, -0.4082482904638631],
        ),
        (
            [-4086.0418753960303, -5573.216387494654, 1497.851424370822],
            [0.5773502691896258, -0.5773502691896258, -0.5773502691896258],
            [0.0, 0.7071067811865476, -0.7071067811865476],
            [0.8164965809277261, 0.4082482904638631, 0.4082482904638631],
        ),
        (
            [-4078.9239338812313, -5580.334329009453, -1490.733482856023],
            [-0.5773502691896258, 0.5773502691896258, -0.5773502691896258],
            [-0.0, 0.7071067811865476, 0.7071067811865476],
            [0.8164965809277261, 0.4082482904638631, -0.4082482904638631],
        ),
        (
            [-4086.0418753960303, -1497.851424370822, -5573.216387494654],
            [0.5773502691896258, 0.5773502691896258, -0.5773502691896258],
            [-0.0, 0.7071067811865476, 0.7071067811865476],
            [0.8164965809277261, -0.4082482904638631, 0.4082482904638631],
        ),
        (
            [-4078.9239338812313, 5580.334329009453, 1490.733482856023],
            [-0.5773502691896258, -0.5773502691896258, 0.5773502691896258],
            [0.0, -0.7071067811865476, -0.7071067811865476],
            [0.8164965809277261, -0.4082482904638631, 0.4082482904638631],
        ),
        (
            [-4086.0418753960303, 1497.851424370822, 5573.216387494654],
            [0.5773502691896258, -0.5773502691896258, 0.5773502691896258],
            [0.0, -0.7071067811865476, -0.7071067811865476],
            [0.8164965809277261, 0.4082482904638631, -0.4082482904638631],
        ),
        (
            [-4078.9239338812313, 1490.733482856023, -5580.334329009453],
            [-0.5773502691896258, 0.5773502691896258, 0.5773502691896258],
            [0.0, -0.7071067811865476, 0.7071067811865476],
            [0.8164965809277261, 0.4082482904638631, 0.4082482904638631],
        ),
        (
            [-4086.0418753960303, 5573.216387494654, -1497.851424370822],
            [0.5773502691896258, 0.5773502691896258, 0.5773502691896258],
            [0.0, -0.7071067811865476, 0.7071067811865476],
            [0.8164965809277261, -0.4082482904638631, -0.4082482904638631],
        ),
    ],
};

// ---- independent vector arithmetic on plain arrays ----

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

fn unit(a: V3) -> V3 {
    scale(a, 1.0 / norm(a))
}

fn p3(p: Point3) -> V3 {
    [p.x(), p.y(), p.z()]
}

/// The point on three planes `n · p = c`, by Cramer's rule.
fn meet(planes: [(V3, f64); 3]) -> Option<V3> {
    let [(n1, c1), (n2, c2), (n3, c3)] = planes;
    let bc = cross(n2, n3);
    let det = dot(n1, bc);
    if det.abs() < 1e-12 {
        return None;
    }
    let ca = cross(n3, n1);
    let ab = cross(n1, n2);
    Some(scale(
        add(add(scale(bc, c1), scale(ca, c2)), scale(ab, c3)),
        1.0 / det,
    ))
}

/// The core of the rounded body: its planes, vertices with the planes
/// through each, and edges with their length and turn.
struct Core {
    planes: Vec<(V3, f64)>,
    vertices: Vec<(V3, Vec<usize>)>,
    /// (plane a, plane b, start, end, angle between the normals).
    edges: Vec<(usize, usize, V3, V3, f64)>,
}

fn core(case: &Case) -> Core {
    let r = case.radius;
    let planes: Vec<(V3, f64)> = case
        .frames
        .iter()
        .map(|&(origin, x, _, _)| {
            let n = unit(scale(x, -1.0));
            (n, dot(n, origin) - r)
        })
        .collect();
    let on = |p: V3, i: usize| (dot(planes[i].0, p) - planes[i].1).abs() < 1e-7;
    let mut vertices: Vec<(V3, Vec<usize>)> = Vec::new();
    for i in 0..planes.len() {
        for j in i + 1..planes.len() {
            for k in j + 1..planes.len() {
                let Some(p) = meet([planes[i], planes[j], planes[k]]) else {
                    continue;
                };
                if planes.iter().any(|&(n, c)| dot(n, p) > c + 1e-7) {
                    continue;
                }
                if vertices.iter().any(|(q, _)| norm(sub(*q, p)) < 1e-7) {
                    continue;
                }
                let through = (0..planes.len()).filter(|&m| on(p, m)).collect();
                vertices.push((p, through));
            }
        }
    }
    let mut edges = Vec::new();
    for a in 0..planes.len() {
        for b in a + 1..planes.len() {
            let ends: Vec<V3> = vertices
                .iter()
                .filter(|(_, through)| through.contains(&a) && through.contains(&b))
                .map(|(p, _)| *p)
                .collect();
            if ends.len() == 2 {
                let turn = dot(planes[a].0, planes[b].0).clamp(-1.0, 1.0).acos();
                edges.push((a, b, ends[0], ends[1], turn));
            }
        }
    }
    Core {
        planes,
        vertices,
        edges,
    }
}

/// The area of the core's face on plane `i`.
fn core_face_area(core: &Core, i: usize) -> f64 {
    let n = core.planes[i].0;
    let mut ring: Vec<V3> = core
        .vertices
        .iter()
        .filter(|(_, through)| through.contains(&i))
        .map(|(p, _)| *p)
        .collect();
    let mid = scale(
        ring.iter().fold([0.0; 3], |s, p| add(s, *p)),
        1.0 / ring.len() as f64,
    );
    let ex = unit(sub(ring[0], mid));
    let ey = cross(n, ex);
    let angle = |p: &V3| dot(sub(*p, mid), ey).atan2(dot(sub(*p, mid), ex));
    ring.compact_sort_by(|a, b| angle(a).total_cmp(&angle(b)));
    (1..ring.len() - 1)
        .map(|k| dot(cross(sub(ring[k], ring[0]), sub(ring[k + 1], ring[0])), n) / 2.0)
        .sum()
}

/// The solid angle of the normal cone at a core vertex: the spherical
/// polygon on its planes' normals, fanned into triangles (Van Oosterom and
/// Strackee).
fn normal_cone_solid_angle(core: &Core, through: &[usize]) -> f64 {
    let normals: Vec<V3> = through.iter().map(|&i| core.planes[i].0).collect();
    let axis = unit(normals.iter().fold([0.0; 3], |s, n| add(s, *n)));
    let ex = unit(sub(normals[0], scale(axis, dot(normals[0], axis))));
    let ey = cross(axis, ex);
    let mut ring = normals;
    let angle = |n: &V3| dot(*n, ey).atan2(dot(*n, ex));
    ring.compact_sort_by(|a, b| angle(a).total_cmp(&angle(b)));
    let a = ring[0];
    (1..ring.len() - 1)
        .map(|k| {
            let (b, c) = (ring[k], ring[k + 1]);
            let num = dot(a, cross(b, c)).abs();
            let den = 1.0 + dot(a, b) + dot(b, c) + dot(c, a);
            2.0 * num.atan2(den)
        })
        .sum()
}

struct Expected {
    volume: f64,
    area: f64,
    plane_areas: Vec<f64>,
    cylinder_areas: Vec<f64>,
    /// (core vertex, sphere face area).
    spheres: Vec<(V3, f64)>,
}

fn expected(case: &Case, core: &Core) -> Expected {
    let r = case.radius;
    let plane_areas: Vec<f64> = (0..core.planes.len())
        .map(|i| core_face_area(core, i))
        .collect();
    let core_area: f64 = plane_areas.iter().sum();
    let core_volume: f64 = plane_areas
        .iter()
        .zip(&core.planes)
        .map(|(a, (_, c))| a * c / 3.0)
        .sum();
    let cylinder_areas: Vec<f64> = core
        .edges
        .iter()
        .map(|&(_, _, p, q, turn)| norm(sub(p, q)) * turn * r)
        .collect();
    let mean_width: f64 = core
        .edges
        .iter()
        .map(|&(_, _, p, q, turn)| norm(sub(p, q)) * turn / 2.0)
        .sum();
    let spheres: Vec<(V3, f64)> = core
        .vertices
        .iter()
        .map(|(p, through)| (*p, normal_cone_solid_angle(core, through) * r * r))
        .collect();
    Expected {
        volume: core_volume + core_area * r + mean_width * r * r + 4.0 * PI * r * r * r / 3.0,
        area: core_area + 2.0 * mean_width * r + 4.0 * PI * r * r,
        plane_areas,
        cylinder_areas,
        spheres,
    }
}

fn build(topo: &mut Topology, case: &Case) -> SolidId {
    let mut ctx = OperationContext::new();
    ctx.fallback = FallbackPolicy::ExactOnly;
    let mut body = None;
    for &(o, x, y, z) in case.frames {
        let placed = make_box(topo, SIZE, SIZE, SIZE).unwrap();
        let m = Mat4([
            [x[0], y[0], z[0], o[0]],
            [x[1], y[1], z[1], o[1]],
            [x[2], y[2], z[2], o[2]],
            [0.0, 0.0, 0.0, 1.0],
        ]);
        transform_solid(topo, placed, &m).unwrap();
        body = Some(match body {
            None => placed,
            Some(acc) => {
                boolean_with_context(topo, BooleanOp::Intersect, acc, placed, &ctx)
                    .unwrap()
                    .solid
            }
        });
    }
    body.unwrap()
}

fn assert_same_sorted(name: &str, what: &str, mut got: Vec<f64>, mut want: Vec<f64>, tol: f64) {
    assert_eq!(got.len(), want.len(), "{name}: {what} count");
    got.compact_sort_by(f64::total_cmp);
    want.compact_sort_by(f64::total_cmp);
    for (g, w) in got.iter().zip(&want) {
        assert!((g - w).abs() <= tol, "{name}: {what} {g} against {w}");
    }
}

fn check(case: &Case) {
    let name = case.name;
    let r = case.radius;
    let core = core(case);
    let want = expected(case, &core);
    assert_eq!(
        core.planes.len(),
        case.frames.len(),
        "{name}: oracle planes"
    );

    let mut topo = Topology::new();
    let sharp = build(&mut topo, case);
    let edges = solid_edges(&topo, sharp).unwrap();
    assert_eq!(edges.len(), core.edges.len(), "{name}: sharp edges");
    let solid = fillet_cascade_mitered(&mut topo, sharp, &edges, r)
        .unwrap()
        .solid;

    let report = validate_solid(&topo, solid).unwrap();
    let errors: Vec<_> = report
        .issues
        .iter()
        .filter(|issue| issue.severity == Severity::Error)
        .collect();
    assert!(errors.is_empty(), "{name}: validation errors {errors:?}");

    // One face per core face, edge and vertex, each on its own carrier.
    let mut plane_areas = Vec::new();
    let mut cylinder_areas = Vec::new();
    let mut sphere_faces = Vec::new();
    for face_id in solid_faces(&topo, solid).unwrap() {
        let area = face_area(&topo, face_id, 1e-4).unwrap();
        match topo.face(face_id).unwrap().surface() {
            FaceSurface::Plane { normal, d } => {
                let n = [normal.x(), normal.y(), normal.z()];
                // The rounded face lies on a core face's plane moved out by r.
                let on_core = core.planes.iter().any(|&(m, c)| {
                    let along = dot(m, n);
                    along.abs() > 1.0 - 1e-12 && (along * d - (c + r)).abs() < 1e-7
                });
                assert!(on_core, "{name}: plane {n:?} at {d} on no core face");
                plane_areas.push(area);
            }
            FaceSurface::Cylinder(cylinder) => {
                assert!(
                    (cylinder.radius() - r).abs() < 1e-9,
                    "{name}: cylinder radius"
                );
                let axis = p3(cylinder.origin());
                let direction = [
                    cylinder.axis().x(),
                    cylinder.axis().y(),
                    cylinder.axis().z(),
                ];
                assert!(
                    core.edges.iter().any(|&(_, _, p, q, _)| {
                        let along = unit(sub(q, p));
                        let off = sub(axis, p);
                        dot(along, direction).abs() > 1.0 - 1e-12
                            && norm(sub(off, scale(along, dot(off, along)))) < 1e-7
                    }),
                    "{name}: cylinder axis on no core edge"
                );
                cylinder_areas.push(area);
            }
            FaceSurface::Sphere(sphere) => {
                assert!((sphere.radius() - r).abs() < 1e-9, "{name}: sphere radius");
                let centre = p3(sphere.center());
                let k = want
                    .spheres
                    .iter()
                    .position(|(p, _)| norm(sub(*p, centre)) < 1e-7)
                    .expect("sphere on no core vertex");
                sphere_faces.push((k, area));
            }
            other => unreachable!("{name}: unexpected surface {}", other.type_tag()),
        }
    }
    assert_same_sorted(
        name,
        "plane area",
        plane_areas,
        want.plane_areas.clone(),
        1e-8,
    );
    assert_same_sorted(
        name,
        "cylinder area",
        cylinder_areas,
        want.cylinder_areas.clone(),
        1e-8,
    );
    let mut corners: Vec<usize> = sphere_faces.iter().map(|(k, _)| *k).collect();
    corners.compact_sort_unstable();
    corners.dedup();
    assert_eq!(
        corners.len(),
        want.spheres.len(),
        "{name}: one sphere per corner"
    );
    assert_eq!(
        sphere_faces.len(),
        want.spheres.len(),
        "{name}: sphere faces"
    );
    for (k, area) in &sphere_faces {
        let expected = want.spheres[*k].1;
        assert!(
            (area - expected).abs() < 1e-8,
            "{name}: corner {k} sphere area {area} against {expected}"
        );
    }

    // Every B-rep vertex is a core vertex moved out along one of its planes'
    // normals, and each such point is a vertex.
    let vertices = solid_vertices(&topo, solid).unwrap();
    let expected_vertices: usize = core.vertices.iter().map(|(_, t)| t.len()).sum();
    assert_eq!(vertices.len(), expected_vertices, "{name}: vertex count");
    for vertex in vertices {
        let p = p3(topo.vertex(vertex).unwrap().point());
        let near = core.vertices.iter().any(|(c, through)| {
            through
                .iter()
                .any(|&i| norm(sub(add(*c, scale(core.planes[i].0, r)), p)) < 1e-7)
        });
        assert!(near, "{name}: vertex {p:?} on no rounded corner");
    }

    // Measurements against Steiner's formula.
    let volume = mass_properties(&topo, solid).unwrap().mass;
    assert!(
        (volume - want.volume).abs() < 1e-6 * want.volume,
        "{name}: volume {volume} against {}",
        want.volume
    );
    let volume_again = solid_volume(&topo, solid, 1e-4).unwrap();
    assert!(
        (volume_again - want.volume).abs() < 1e-6 * want.volume,
        "{name}: solid_volume {volume_again} against {}",
        want.volume
    );
    let area = solid_area_with_ruled_walls(&topo, solid, 1e-4).unwrap();
    assert!(
        (area - want.area).abs() < 1e-9 * want.area,
        "{name}: area {area} against {}",
        want.area
    );

    // A closed, manifold display mesh.
    let mesh = tessellate_solid(&topo, solid, 0.01).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{name}: open mesh");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{name}: non-manifold mesh"
    );

    // At every corner: material inside the corner ball, air just past it
    // where the sharp corner stood.
    for (c, through) in &core.vertices {
        let u = unit(
            through
                .iter()
                .fold([0.0; 3], |s, &i| add(s, core.planes[i].0)),
        );
        let inside = add(*c, scale(u, 0.98 * r));
        let outside = add(*c, scale(u, 1.02 * r));
        let at = |p: V3| Point3::new(p[0], p[1], p[2]);
        assert_eq!(
            classify_point(&topo, solid, at(inside), 0.01, 1e-7).unwrap(),
            PointClassification::Inside,
            "{name}: inside the corner ball at {c:?}"
        );
        assert_eq!(
            classify_point(&topo, solid, at(outside), 0.01, 1e-7).unwrap(),
            PointClassification::Outside,
            "{name}: past the corner ball at {c:?}"
        );
    }
}

/// Six corners whose balls stand behind an edge's vertex, by as much as
/// 0.028: the volume came back 0.1695 short and the area 0.6554 short.
#[test]
fn skew_parallelepiped_34b89f7f_rounds_every_corner_with_its_ball() {
    check(&SKEW_34B89F7F);
}

/// Six corners whose balls stand behind an edge's vertex, by as much as
/// 0.26: the volume came back 0.1876 short and the area 0.5787 short.
#[test]
fn skew_parallelepiped_7f950544_rounds_every_corner_with_its_ball() {
    check(&SKEW_7F950544);
}

#[test]
fn skew_parallelepiped_with_every_ball_ahead_still_rounds() {
    check(&SKEW_9BF84A3C);
}

#[test]
fn regular_octahedron_still_rounds() {
    check(&OCTAHEDRON_245D6D93);
}

/// At this radius the end stations on a short edge are about -0.079 and
/// 0.517 of its length. Clipping either one breaks the corner contact.
#[test]
fn skew_stripe_can_cross_the_midpoint_before_reaching_its_ball() {
    let case = Case {
        name: "long setback opposite a negative setback",
        radius: 0.38,
        ..SKEW_7F950544
    };
    let original = core(&Case {
        radius: 0.0,
        ..case
    });
    let inset = core(&case);
    assert!(original.edges.iter().any(|&(a, b, x, y, _)| {
        let &(_, _, p, q, _) = inset.edges.iter().find(|e| (e.0, e.1) == (a, b)).unwrap();
        let edge = sub(y, x);
        let along = |d| dot(edge, d) / dot(edge, edge);
        let (left, right) = (along(sub(p, x)), along(sub(y, q)));
        left.min(right) < -0.07 && left.max(right) > 0.51
    }));
    check(&case);
}

/// The first pair of opposite inset planes coincide at r ≈ 0.86746.
/// Beyond that radius, the signed stations overlap on the short edges.
#[test]
fn skew_stripe_refuses_when_the_inset_core_disappears() {
    let case = Case {
        radius: 0.87,
        ..SKEW_7F950544
    };
    assert!(core(&case).vertices.is_empty());
    let mut topo = Topology::new();
    let sharp = build(&mut topo, &case);
    let edges = solid_edges(&topo, sharp).unwrap();
    // Check the rolling-ball overlap guard before the cascade can retry another engine.
    #[expect(deprecated, reason = "target the rolling-ball engine directly")]
    let result =
        remus_operations::fillet::fillet_rolling_ball(&mut topo, sharp, &edges, case.radius);
    assert!(
        matches!(&result, Err(remus_operations::OperationsError::InvalidInput { reason }) if reason.contains("overlap")),
        "{result:?}"
    );
}
