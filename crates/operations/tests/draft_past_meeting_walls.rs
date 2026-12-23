//! Drafts whose walls meet before they reach the face they carry.
//!
//! Walls that lean together meet along a ridge or at an apex below the top of
//! the body, or against a wall that is not drafted, and the top is gone. Every
//! such draft was refused, as the top's corners slide past each other.
//!
//! Oracles: closed forms of the sections of a drafted box, which shrink
//! linearly with height, and for other prisms the body its tapered planes
//! enclose, by cutting a wide square on each plane by all the others.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};

use remus_math::compact_sort::CompactSort;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::draft::{draft, draft_inward, draft_with_evolution};
use remus_operations::extrude::extrude;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_box;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_planar_face;
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn at(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// A face's outward normal and a corner of it.
fn plane(topo: &Topology, face: FaceId) -> (Vec3, Point3) {
    let face = topo.face(face).unwrap();
    let edge = topo.wire(face.outer_wire()).unwrap().edges()[0].edge();
    let corner = topo.vertex(topo.edge(edge).unwrap().start()).unwrap();
    let normal = face.effective_plane_normal().unwrap();
    (normal.normalize().unwrap(), corner.point())
}

/// The face looking along `normal`.
fn facing(topo: &Topology, body: SolidId, normal: Vec3) -> FaceId {
    let faces = solid_faces(topo, body).unwrap();
    let looks = |f: &FaceId| (plane(topo, *f).0 - normal).length() < 1e-9;
    let found: Vec<FaceId> = faces.into_iter().filter(looks).collect();
    assert_eq!(found.len(), 1);
    found[0]
}

/// Faces, edges and vertices.
fn census(topo: &Topology, body: SolidId) -> [usize; 3] {
    [
        solid_faces(topo, body).unwrap().len(),
        solid_edges(topo, body).unwrap().len(),
        solid_vertices(topo, body).unwrap().len(),
    ]
}

/// The area of a body of flat faces, from its corners.
fn area_of(topo: &Topology, body: SolidId) -> f64 {
    let faces = solid_faces(topo, body).unwrap().into_iter();
    faces
        .map(|face| {
            let wire = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
            let corners: Vec<Point3> = wire
                .edges()
                .iter()
                .map(|use_| {
                    let edge = topo.edge(use_.edge()).unwrap();
                    let first = if use_.is_forward() {
                        edge.start()
                    } else {
                        edge.end()
                    };
                    topo.vertex(first).unwrap().point()
                })
                .collect();
            let fan = corners.windows(2).skip(1);
            fan.fold(Vec3::new(0.0, 0.0, 0.0), |sum, two| {
                sum + (two[0] - corners[0]).cross(two[1] - corners[0])
            })
            .length()
                / 2.0
        })
        .sum()
}

/// Holds a body to its volume, both ways round every edge of its mesh, and
/// every corner of a face to the plane of that face.
fn holds(label: &str, topo: &Topology, body: SolidId, volume: f64) {
    let report = validate_solid(topo, body).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let got = solid_volume(topo, body, 0.1).unwrap();
    assert!(
        (got / volume - 1.0).abs() < 1e-9,
        "{label}: volume {got}, not {volume}"
    );
    let mesh = tessellate_solid(topo, body, 0.1).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{label}");
    assert_eq!(non_manifold_edge_count(&mesh), 0, "{label}");
    for face in solid_faces(topo, body).unwrap() {
        let (normal, on) = plane(topo, face);
        let wire = topo.face(face).unwrap().outer_wire();
        for use_ in topo.wire(wire).unwrap().edges() {
            let edge = topo.edge(use_.edge()).unwrap();
            let corner = topo.vertex(edge.start()).unwrap().point();
            let off = (corner - on).dot(normal).abs();
            // Far from the origin its coordinates round to more than that.
            let far = (corner - at(0.0, 0.0, 0.0)).length();
            let slack = 1e-7 + 4.0 * f64::EPSILON * far;
            assert!(off < slack, "{label}: a corner {off:e} off its face");
        }
    }
}

/// The volume and area of a `w` by `d` by `h` box whose walls lean in by
/// `tan` about its base: `nx` of the two across x and `ny` across y.
fn drafted_box([w, d, h]: [f64; 3], [nx, ny]: [f64; 2], tan: f64) -> (f64, f64) {
    let room = |n: f64, wide: f64| if n > 0.0 { wide / (n * tan) } else { h };
    let z = h.min(room(nx, w)).min(room(ny, d));
    // The section at height t is (w - nx tan t) by (d - ny tan t).
    let volume =
        w * d * z - (w * ny + d * nx) * tan * z * z / 2.0 + nx * ny * tan * tan * z.powi(3) / 3.0;
    let slant = 1.0_f64.hypot(tan);
    let across = d * z - ny * tan * z * z / 2.0;
    let along = w * z - nx * tan * z * z / 2.0;
    let area = w * d
        + (w - nx * tan * z) * (d - ny * tan * z)
        + across * (nx * slant + 2.0 - nx)
        + along * (ny * slant + 2.0 - ny);
    (volume, area)
}

/// Each set of walls of a box, leaning in until they meet below the top.
#[test]
fn a_box_whose_walls_meet_closes_there() {
    let size = [6.4, 8.6, 5.7];
    let sides = [
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    ];
    let tilt = Mat4::rotation_x(0.7) * Mat4::rotation_y(-0.4);
    let placements = [
        Mat4::identity(),
        tilt,
        Mat4::translation(3e4, -2e4, 1e4) * tilt,
    ];
    for set in 1..16_usize {
        let chosen: Vec<Vec3> = (0..4)
            .filter(|i| set >> i & 1 == 1)
            .map(|i| sides[i])
            .collect();
        let count = |pair: usize| f64::from((set >> pair & 3).count_ones());
        let (nx, ny) = (count(0), count(2));
        for scale in [1e-2, 1.0, 1e2] {
            let [w, d, h] = size.map(|side| side * scale);
            // They meet at this share of the height; at 1 on the top itself.
            for share in [0.3, 0.8, 1.0] {
                let run = |n: f64, wide: f64| if n > 0.0 { wide / n } else { f64::INFINITY };
                let tan = run(nx, w).min(run(ny, d)) / (share * h);
                let (volume, area) = drafted_box([w, d, h], [nx, ny], tan);
                for (i, placement) in placements.iter().enumerate() {
                    let label = format!("walls {set:04b}, scale {scale}, {share}, placed {i}");
                    let mut topo = Topology::new();
                    let body = make_box(&mut topo, w, d, h).unwrap();
                    let turned = |v: Vec3| {
                        placement.mul_point(at(v.x(), v.y(), v.z()))
                            - placement.mul_point(at(0.0, 0.0, 0.0))
                    };
                    let base = placement.mul_point(at(0.0, 0.0, 0.0));
                    transform_solid(&mut topo, body, placement).unwrap();
                    let faces: Vec<_> = chosen
                        .iter()
                        .map(|&side| facing(&topo, body, turned(side)))
                        .collect();
                    let top = facing(&topo, body, turned(UP));
                    let (closed, evolution) = draft_with_evolution(
                        &mut topo,
                        body,
                        &faces,
                        turned(UP),
                        base,
                        -tan.atan(),
                    )
                    .unwrap_or_else(|e| panic!("{label}: {e}"));
                    holds(&label, &topo, closed, volume);
                    let got = area_of(&topo, closed);
                    assert!(
                        (got / area - 1.0).abs() < 1e-9,
                        "{label}: area {got}, {area}"
                    );
                    // One wall leaves a wedge on a wall that is not drafted,
                    // and so on: the top is the only face that goes.
                    assert_eq!(census(&topo, closed)[0], 5, "{label}");
                    assert_eq!(
                        evolution.deleted.iter().copied().collect::<Vec<_>>(),
                        [top.index()],
                        "{label}"
                    );
                    assert_eq!(evolution.modified.len(), 5, "{label}");
                }
            }
        }
    }
}

/// One wall leaning in almost to the base, as steep as a draft goes.
#[test]
fn a_wall_drafted_almost_flat_leaves_a_low_wedge() {
    for short in [0.1, 1e-2, 1e-3] {
        let angle = FRAC_PI_2 * (1.0 - short);
        let mut topo = Topology::new();
        let body = make_box(&mut topo, 8.0, 6.7, 6.6).unwrap();
        let wall = facing(&topo, body, Vec3::new(-1.0, 0.0, 0.0));
        let wedge = draft_inward(&mut topo, body, &[wall], UP, at(0.0, 0.0, 0.0), angle).unwrap();
        let volume = 6.7 * 8.0 * 8.0 / angle.tan() / 2.0;
        holds(&format!("{short}"), &topo, wedge, volume);
        assert_eq!(census(&topo, wedge), [5, 9, 6]);
    }
}

fn regular(sides: u32) -> Vec<Point3> {
    (0..sides)
        .map(|i| {
            let (sin, cos) = (TAU * f64::from(i) / f64::from(sides)).sin_cos();
            at(3.0 * cos, 3.0 * sin, 0.0)
        })
        .collect()
}

fn prism(topo: &mut Topology, outline: &[Point3], along: Vec3) -> SolidId {
    let face = make_planar_face(topo, outline, 1e-7).unwrap();
    extrude(topo, face, along.normalize().unwrap(), along.length()).unwrap()
}

fn walls(topo: &Topology, body: SolidId) -> Vec<FaceId> {
    let faces = solid_faces(topo, body).unwrap().into_iter();
    faces
        .filter(|&f| plane(topo, f).0.z().abs() < 0.9)
        .collect()
}

/// All the walls of a regular prism meet at one point.
#[test]
fn a_regular_prism_closes_at_an_apex() {
    for sides in 3..=8_u32 {
        let mut topo = Topology::new();
        let body = prism(&mut topo, &regular(sides), UP * 5.0);
        let wedge = std::f64::consts::PI / f64::from(sides);
        let tan = 3.0 * wedge.cos() / 4.0;
        let faces = walls(&topo, body);
        let cone =
            draft_inward(&mut topo, body, &faces, UP, at(0.0, 0.0, 0.0), tan.atan()).unwrap();
        let base = f64::from(sides) * 4.5 * (2.0 * wedge).sin();
        holds(&format!("{sides} sides"), &topo, cone, base * 4.0 / 3.0);
        let n = sides as usize;
        assert_eq!(census(&topo, cone), [n + 1, 2 * n, n + 1]);
    }
}

/// A closed cavity stays where the drafted walls are clear of it.
#[test]
fn a_cavity_under_the_ridge_is_carried() {
    let mut topo = Topology::new();
    let body = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let void = make_box(&mut topo, 2.0, 2.0, 1.0).unwrap();
    transform_solid(&mut topo, void, &Mat4::translation(4.0, 4.0, 1.0)).unwrap();
    let hollow = boolean(&mut topo, BooleanOp::Cut, body, void).unwrap();
    let faces = [-1.0, 1.0].map(|x| facing_at(&topo, hollow, Vec3::new(x, 0.0, 0.0)));
    // The ridge is at 5: a gable of half the block under it, less the cavity.
    let gable = draft_inward(
        &mut topo,
        hollow,
        &faces,
        UP,
        at(0.0, 0.0, 0.0),
        1.0_f64.atan(),
    )
    .unwrap();
    holds("gable", &topo, gable, 250.0 - 4.0);
    assert_eq!(topo.solid(gable).unwrap().inner_shells().len(), 1);
}

/// The outermost face looking along `normal`.
fn facing_at(topo: &Topology, body: SolidId, normal: Vec3) -> FaceId {
    let faces = solid_faces(topo, body).unwrap().into_iter();
    let far = |f: &FaceId| (plane(topo, *f).1 - at(0.0, 0.0, 0.0)).dot(normal);
    faces
        .filter(|&f| (plane(topo, f).0 - normal).length() < 1e-9)
        .max_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap()
}

/// A leg of an L closes too, but what its walls then meet is not read from
/// their planes; and a drafted face that would itself go is no draft of it.
#[test]
fn other_vanishing_faces_stay_refused() {
    let l = [
        at(0.0, 0.0, 0.0),
        at(9.0, 0.0, 0.0),
        at(9.0, 2.0, 0.0),
        at(2.0, 2.0, 0.0),
        at(2.0, 9.0, 0.0),
        at(0.0, 9.0, 0.0),
    ];
    let mut topo = Topology::new();
    let body = prism(&mut topo, &l, UP * 6.0);
    let faces = walls(&topo, body);
    let before = (topo.num_faces(), topo.num_loops(), topo.num_coedges());
    let refused = draft_inward(&mut topo, body, &faces, UP, at(0.0, 0.0, 0.0), 0.3);
    assert!(
        matches!(refused, Err(OperationsError::Unsupported { .. })),
        "{refused:?}"
    );
    let after = (topo.num_faces(), topo.num_loops(), topo.num_coedges());
    assert_eq!(before, after);

    // The end of a wedge moved past its edge.
    let wedge = [at(0.0, 0.0, 0.0), at(6.0, -0.2, 0.0), at(6.0, 0.2, 0.0)];
    let body = prism(&mut topo, &wedge, UP * 6.0);
    let end = facing(&topo, body, Vec3::new(1.0, 0.0, 0.0));
    let refused = draft(&mut topo, body, &[end], UP, at(0.0, 0.0, 20.0), 0.5);
    assert!(
        matches!(refused, Err(OperationsError::Unsupported { .. })),
        "{refused:?}"
    );
}

/// `SplitMix64`.
struct Draws(u64);

impl Draws {
    #[allow(clippy::cast_precision_loss)]
    fn between(&mut self, low: f64, high: f64) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        let unit = ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64;
        (high - low).mul_add(unit, low)
    }
}

/// What the planes enclose: the area on each and the volume, from a wide
/// square on each plane cut by all the others.
fn enclosed(planes: &[(Vec3, Point3)]) -> (Vec<f64>, f64) {
    let middle = at(0.0, 0.0, 0.0);
    let areas: Vec<f64> = planes
        .iter()
        .enumerate()
        .map(|(i, &(normal, on))| {
            let u = if normal.x().abs() < 0.7 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            let u = normal.cross(u).normalize().unwrap() * 1e4;
            let v = normal.cross(u);
            let mut outline = vec![on - u - v, on + u - v, on + u + v, on - u + v];
            for (j, &(other, point)) in planes.iter().enumerate() {
                if i == j {
                    continue;
                }
                let over = |p: Point3| (p - point).dot(other);
                let mut cut = Vec::new();
                for (k, &p) in outline.iter().enumerate() {
                    let q = outline[(k + 1) % outline.len()];
                    let (a, b) = (over(p), over(q));
                    if a <= 0.0 {
                        cut.push(p);
                    }
                    if (a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0) {
                        cut.push(p + (q - p) * (a / (a - b)));
                    }
                }
                outline = cut;
                if outline.is_empty() {
                    return 0.0;
                }
            }
            let first = outline[0];
            let sum = outline
                .windows(2)
                .fold(Vec3::new(0.0, 0.0, 0.0), |sum, side| {
                    sum + (side[0] - first).cross(side[1] - first)
                });
            sum.dot(normal) / 2.0
        })
        .collect();
    let volume = planes
        .iter()
        .zip(&areas)
        .map(|(&(normal, on), area)| (on - middle).dot(normal) * area / 3.0)
        .sum();
    (areas, volume)
}

/// The plane of a drafted wall: a point goes along the wall's normal by the
/// tangent of the angle times its height above the parting plane, and three of
/// them give the new plane.
fn tapered((normal, on): (Vec3, Point3), height: f64, angle: f64) -> (Vec3, Point3) {
    let u = normal.cross(UP).normalize().unwrap();
    let v = normal.cross(u);
    let moved = |p: Point3| p + normal * (angle.tan() * (p.z() - height));
    let (a, b, c) = (moved(on), moved(on + u), moved(on + v));
    ((b - a).cross(c - a).normalize().unwrap(), a)
}

/// Four walls meet at the apex of a pyramid. Drafting one of them parts them:
/// its plane no longer goes through the point the other three share.
#[test]
fn one_wall_of_a_pyramid_parts_the_apex() {
    for angle in [-0.2, -0.02, 0.02, 0.2] {
        let mut topo = Topology::new();
        let body = prism(&mut topo, &regular(4), UP * 5.0);
        let faces = walls(&topo, body);
        let origin = at(0.0, 0.0, 0.0);
        let pyramid = draft_inward(&mut topo, body, &faces, UP, origin, 0.5).unwrap();
        let wall = walls(&topo, pyramid)[0];
        let all = solid_faces(&topo, pyramid).unwrap();
        let planes: Vec<_> = all
            .iter()
            .map(|&face| match plane(&topo, face) {
                whole if face == wall => tapered(whole, 0.0, angle),
                whole => whole,
            })
            .collect();
        let (_, volume) = enclosed(&planes);
        let parted = draft(&mut topo, pyramid, &[wall], UP, origin, angle).unwrap();
        holds(&format!("{angle}"), &topo, parted, volume);
        assert_eq!(census(&topo, parted), [5, 9, 6], "{angle}");
    }
}

/// A wall that leans already comes level at some angle, and past it the draft
/// turns it over: what is above the parting plane goes below. No body is that.
#[test]
fn a_wall_turned_past_level_is_refused() {
    let mut topo = Topology::new();
    let body = prism(&mut topo, &regular(4), UP * 5.0);
    let faces = walls(&topo, body);
    let origin = at(0.0, 0.0, 0.0);
    let pyramid = draft_inward(&mut topo, body, &faces, UP, origin, 0.5).unwrap();
    let wall = walls(&topo, pyramid)[0];
    // Level where the tangent is one over the sine of the lean: at 1.1239.
    let level = (1.0 / 0.5_f64.sin()).atan();
    for height in [-1.0, 0.0, 1.0, 5.0] {
        for (angle, up) in [
            (-level - 0.05, UP),
            (-1.3, UP),
            (level + 0.05, -UP),
            (1.5, -UP),
        ] {
            let hinge = at(0.0, 0.0, height);
            let refused = draft(&mut topo, pyramid, &[wall], up, hinge, angle);
            assert!(
                matches!(refused, Err(OperationsError::Unsupported { .. })),
                "{height}, {angle}, {up:?}: {:?}",
                refused.map(|body| solid_volume(&topo, body, 0.1))
            );
        }
    }
}

/// Convex prisms, upright and leaning, with any of their walls drafted in or
/// out about a plane at any height.
#[test]
fn any_convex_prism_is_what_its_tapered_planes_enclose() {
    let mut draws = Draws(32);
    let (mut closed, mut refused) = (0, 0);
    for case in 0..400 {
        let sides = 3 + case % 5;
        let mut turns: Vec<f64> = (0..sides)
            .map(|i| (f64::from(i) + draws.between(0.1, 0.9)) * TAU / f64::from(sides))
            .collect();
        turns.compact_sort_by(f64::total_cmp);
        let (wide, deep) = (draws.between(1.0, 6.0), draws.between(1.0, 6.0));
        let outline: Vec<Point3> = turns
            .iter()
            .map(|t| at(wide * t.cos(), deep * t.sin(), 0.0))
            .collect();
        let lean = |draws: &mut Draws| draws.between(-0.8, 0.8) * f64::from(case % 2);
        let along = Vec3::new(lean(&mut draws), lean(&mut draws), draws.between(2.0, 8.0));
        let mut topo = Topology::new();
        let body = prism(&mut topo, &outline, along);
        let all = solid_faces(&topo, body).unwrap();
        let side_walls = walls(&topo, body);
        let mut chosen: Vec<FaceId> = side_walls
            .iter()
            .copied()
            .filter(|_| draws.between(0.0, 1.0) < 0.6)
            .collect();
        if chosen.is_empty() {
            chosen.push(side_walls[0]);
        }
        let angle = -draws.between(-0.3, 1.2);
        let height = draws.between(-0.5, 1.0) * along.z();
        let planes: Vec<(Vec3, Point3)> = all
            .iter()
            .map(|face| {
                let (normal, on) = plane(&topo, *face);
                if !chosen.contains(face) {
                    return (normal, on);
                }
                tapered((normal, on), height, angle)
            })
            .collect();
        let (areas, volume) = enclosed(&planes);
        let bodily = all
            .iter()
            .zip(&areas)
            .all(|(face, &area)| !chosen.contains(face) || area > 1e-3);
        let label = format!("case {case}, {sides} sides, {angle}");
        match draft(&mut topo, body, &chosen, UP, at(0.0, 0.0, height), angle) {
            Ok(result) => {
                holds(&label, &topo, result, volume);
                let left = areas.iter().filter(|&&area| area > 1e-6).count();
                assert_eq!(census(&topo, result)[0], left, "{label}");
                closed += usize::from(left < all.len());
            }
            Err(OperationsError::Unsupported { .. }) => {
                assert!(!bodily, "{label}: refused, {areas:?}");
                refused += 1;
            }
            Err(e) => panic!("{label}: {e}"),
        }
    }
    assert!(closed > 80 && refused < 200, "{closed} {refused}");
}

/// Drafts the wall facing nearly along -y that starts at the origin by -45
/// degrees about `z = -0.2`, and holds a refusal to leave nothing behind.
fn leaned(label: &str, topo: &mut Topology, body: SolidId, wall: FaceId) -> Option<SolidId> {
    let before = (topo.num_faces(), topo.num_loops(), topo.num_coedges());
    let hinge = at(0.0, 0.0, -0.2);
    match draft(topo, body, &[wall], UP, hinge, -FRAC_PI_4) {
        Ok(result) => Some(result),
        Err(OperationsError::Unsupported { .. }) => {
            let after = (topo.num_faces(), topo.num_loops(), topo.num_coedges());
            assert_eq!(before, after, "{label}");
            None
        }
        Err(e) => panic!("{label}: {e}"),
    }
}

/// Turns the plane of a face about one of its corners, its normal by `lean`.
fn lean_plane(topo: &mut Topology, face: FaceId, lean: Vec3) {
    let (outward, on) = plane(topo, face);
    let outward = (outward + lean).normalize().unwrap();
    let inward = topo.face(face).unwrap().is_reversed();
    let normal = if inward { -outward } else { outward };
    let d = normal.dot(on - at(0.0, 0.0, 0.0));
    let face = topo.face_mut(face).unwrap();
    face.set_surface(FaceSurface::Plane { normal, d });
}

/// The two walls of a dent or a bulge along a block, first the one that looks
/// more towards -x: the one at the origin where they bulge.
fn front_walls(topo: &Topology, body: SolidId) -> [FaceId; 2] {
    let mut front: Vec<(f64, FaceId)> = walls(topo, body)
        .into_iter()
        .filter(|&face| plane(topo, face).0.y() < -0.9)
        .map(|face| (plane(topo, face).0.x(), face))
        .collect();
    front.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    assert_eq!(front.len(), 2);
    [front[0].1, front[1].1]
}

/// Two walls all but in one plane, and one of them leans in. Where they bulge,
/// the body is what is inside both, and the other wall goes. Where they dent,
/// however little, the material behind the other wall has to stay: no height
/// of the body makes the dent small enough to be read as a bulge, and planes
/// up to 1e-10 off square, so 1e-5 off their corners 1e5 up, make no dent one.
#[test]
fn a_dent_of_any_depth_is_not_read_as_a_bulge() {
    for (tall, lean) in [20.0, 1e3, 1e5]
        .into_iter()
        .flat_map(|tall| [(tall, 0.0), (tall, 1e-10), (tall, -1e-10)])
    {
        for bulge in [
            1e-2, 1e-3, 1e-5, 4e-6, 1e-6, 3e-7, 1e-7, 1e-8, -1e-8, -1e-7, -3e-7, -1e-6, -4e-6,
            -1e-5, -1e-3, -1e-2,
        ] {
            let label = format!("{tall} tall, leaning {lean:e}, bulge {bulge}");
            let mut topo = Topology::new();
            let outline = [
                at(0.0, 0.0, 0.0),
                at(0.5, -bulge, 0.0),
                at(1.0, 0.0, 0.0),
                at(1.0, 10.0, 0.0),
                at(0.0, 10.0, 0.0),
            ];
            let body = prism(&mut topo, &outline, UP * tall);
            let front = front_walls(&topo, body);
            for wall in front {
                lean_plane(&mut topo, wall, UP * lean);
            }
            let first = front[usize::from(bulge < 0.0)];
            let built = leaned(&label, &mut topo, body, first);
            // The end of each wall is twice the bulge inside the other, and that
            // has to be more than the planes are off their own corners.
            let least = 4e-7_f64.max(7.0 * lean.abs() * tall);
            assert_eq!(built.is_some(), 2.0 * bulge > least, "{label}");
            let Some(result) = built else { continue };
            // At x the wall is at `slant (z + 0.2) - 2 bulge x`, up to y = 10.
            let slant = 1.0_f64.hypot(2.0 * bulge);
            let deep = 10.0 - 0.2 * slant;
            let volume =
                (deep * deep + 2.0 * bulge * deep + 4.0 * bulge * bulge / 3.0) / (2.0 * slant);
            holds(&label, &topo, result, volume);
            assert_eq!(census(&topo, result), [5, 9, 6], "{label}");
        }
    }
}

/// Narrow walls whose planes lean from their corners by less than the
/// tolerance: the planes bulge where the corners dent.
#[test]
fn planes_and_corners_have_to_agree_on_a_bulge() {
    let wide = 1e-3;
    let mut topo = Topology::new();
    let outline = [
        at(0.0, 0.0, 0.0),
        at(wide, 0.0, 0.0),
        at(2.0 * wide, -1e-8, 0.0),
        at(2.0 * wide, 1.0, 0.0),
        at(0.0, 1.0, 0.0),
    ];
    let body = prism(&mut topo, &outline, UP * 2.0);
    // The dent turns the wall at the origin towards the other.
    let [other, first] = front_walls(&topo, body);
    for (face, lean) in [(first, -0.9e-4), (other, 0.9e-4)] {
        lean_plane(&mut topo, face, Vec3::new(lean, 0.0, 0.0));
    }
    let built = leaned("leaning planes", &mut topo, body, first);
    assert!(
        built.is_none(),
        "{:?}",
        built.map(|b| solid_volume(&topo, b, 0.1))
    );
}

/// A box 20,000 wide whose planes are off square by what ten digits of their
/// normals leave: 2e-6 off its corners. Its walls are nowhere near one plane,
/// so it is as surely convex as an exact one.
#[test]
fn planes_a_little_off_their_corners_still_close() {
    let [w, d, h] = [20_000.0, 15_000.0, 25_000.0];
    for (side, lean) in [
        (UP, Vec3::new(1e-10, 0.0, 0.0)),
        (UP, Vec3::new(-1e-10, 0.0, 0.0)),
        (UP, Vec3::new(0.7e-10, -0.7e-10, 0.0)),
        (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1e-10, 0.0)),
        (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1e-10, 0.0, 0.0)),
        (Vec3::new(-1.0, 0.0, 0.0), Vec3::new(0.0, 1e-10, 0.0)),
    ] {
        let label = format!("{side:?} by {lean:?}");
        let mut topo = Topology::new();
        let body = make_box(&mut topo, w, d, h).unwrap();
        let wall = facing(&topo, body, Vec3::new(-1.0, 0.0, 0.0));
        let top = facing(&topo, body, UP);
        let leaning = facing(&topo, body, side);
        lean_plane(&mut topo, leaning, lean);
        assert!(validate_solid(&topo, body).unwrap().is_valid(), "{label}");
        let hinge = at(0.0, 0.0, 0.0);
        let angle = -2.0_f64.atan();
        let (wedge, evolution) = draft_with_evolution(&mut topo, body, &[wall], UP, hinge, angle)
            .unwrap_or_else(|e| panic!("{label}: {e}"));
        holds(&label, &topo, wedge, d * w * (w / 2.0) / 2.0);
        assert_eq!(census(&topo, wedge), [5, 9, 6], "{label}");
        let deleted: Vec<_> = evolution.deleted.iter().copied().collect();
        assert_eq!(deleted, [top.index()], "{label}");
        assert_eq!(evolution.modified.len(), 5, "{label}");
    }
}

/// A turned box as far out as its coordinates round to the tolerance: its
/// corners are solved about one of them, so they are as good as at the origin.
#[test]
fn a_box_closes_as_well_far_from_the_origin() {
    let [w, d, h] = [6_400.0, 8_600.0, 5_700.0];
    for out in [0.0, 1e-3, 1.0 / 70.0, 0.04, 0.1, 1.0] {
        for step in 0..40 {
            let turn = f64::from(step);
            let tilt = Mat4::rotation_x(turn.mul_add(0.023, 0.25))
                * Mat4::rotation_y(turn.mul_add(-0.017, -0.3));
            let place = Mat4::translation(7e8 * out, -5.04e8 * out, 3.57e8 * out) * tilt;
            let label = format!("{out} of 7e8 out, turn {step}");
            let origin = place.mul_point(at(0.0, 0.0, 0.0));
            let turned = |v: Vec3| tilt.mul_point(at(v.x(), v.y(), v.z())) - at(0.0, 0.0, 0.0);
            let mut topo = Topology::new();
            let body = make_box(&mut topo, w, d, h).unwrap();
            transform_solid(&mut topo, body, &place).unwrap();
            let wall = facing(&topo, body, turned(Vec3::new(-1.0, 0.0, 0.0)));
            let angle = -2.0_f64.atan();
            let wedge = draft(&mut topo, body, &[wall], turned(UP), origin, angle)
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            holds(&label, &topo, wedge, d * w * (w / 2.0) / 2.0);
            assert_eq!(census(&topo, wedge), [5, 9, 6], "{label}");
        }
    }
}

/// A pull that leans off the wall it drafts, about a point far from the origin:
/// the wall turns about the line where it crosses the neutral plane, and where
/// that is does not depend on where the body is.
#[test]
fn a_hinge_far_from_the_origin_is_where_it_is_near_it() {
    let [w, d, h] = [6_400.0, 8_600.0, 5_700.0];
    let pull = Vec3::new(1.0, 0.1, 0.0);
    // `x + y / 10` is 46.7 at the neutral point, and the wall is on `y = 0`.
    let over = 2.0 / 1.0_f64.hypot(0.1);
    let end = -46.7 * over;
    // It meets the wall across from it at `x = reach`, short of the end.
    let reach = (d - end) / over;
    for out in [0.0, 1e6, 3_333_333.3, 1e7, 1e11] {
        for along in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(-1.0, 0.0, 0.7)] {
            let label = format!("{out:e} out along {along:?}");
            let mut topo = Topology::new();
            let body = make_box(&mut topo, w, d, h).unwrap();
            let place = along * out;
            let moved = Mat4::translation(place.x(), place.y(), place.z());
            transform_solid(&mut topo, body, &moved).unwrap();
            let wall = facing(&topo, body, Vec3::new(0.0, -1.0, 0.0));
            let neutral = at(place.x(), 467.0, 0.0);
            let angle = -2.0_f64.atan();
            let wedge = draft(&mut topo, body, &[wall], pull, neutral, angle)
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            assert_eq!(census(&topo, wedge), [5, 9, 6], "{label}");
            let mut ends = 0;
            for v in solid_vertices(&topo, wedge).unwrap() {
                let y = topo.vertex(v).unwrap().point().y();
                if y < 1.0 {
                    // A few units in the last place of a body this size.
                    let slack = 8.0 * f64::EPSILON * d;
                    assert!((y - end).abs() < slack, "{label}: {y}, not {end}");
                    ends += 1;
                }
            }
            assert_eq!(ends, 2, "{label}");
            if out < 2e7 {
                holds(&label, &topo, wedge, h * reach * (d - end) / 2.0);
            }
        }
    }
}

/// A cube turned about its height so that the ends of edges at one corner of
/// its base come out more than the tolerance apart: they are one corner, as no
/// edge is that short, and its walls close to a pyramid.
#[test]
fn ends_of_edges_at_one_corner_are_joined() {
    for (side, turn) in [
        (3e8, 0.047_13),
        (3e8, 0.0),
        (1e7, 0.047_13),
        (10.0, 0.047_13),
    ] {
        let label = format!("{side:e} wide, turned {turn}");
        let mut topo = Topology::new();
        let body = make_box(&mut topo, side, side, side).unwrap();
        transform_solid(&mut topo, body, &Mat4::rotation_z(turn)).unwrap();
        let walls = walls(&topo, body);
        let pyramid = draft_inward(&mut topo, body, &walls, UP, at(0.0, 0.0, 0.0), FRAC_PI_4)
            .unwrap_or_else(|e| panic!("{label}: {e}"));
        assert_eq!(census(&topo, pyramid), [5, 8, 5], "{label}");
        let volume = solid_volume(&topo, pyramid, side / 100.0).unwrap();
        let want = side.powi(3) / 6.0;
        assert!((volume / want - 1.0).abs() < 1e-9, "{label}: {volume}");
        assert!(
            validate_solid(&topo, pyramid).unwrap().is_valid(),
            "{label}"
        );
    }
}

/// A rhombus 2 long and 2e-6 across, drafted until its top is down to a part of
/// that: the blunt corners of the top come as near to each other as the ends of
/// edges that are joined, with no edge between them. It is what its planes
/// enclose or is refused.
#[test]
fn near_corners_with_no_edge_between_them_are_not_taken_for_one() {
    let half = 1e-6;
    let outline = [(-1.0, 0.0), (0.0, -half), (1.0, 0.0), (0.0, half)];
    let outline = outline.map(|(x, y)| at(x, y, 0.0));
    // From its middle to a side.
    let inner = half / 1.0_f64.hypot(half);
    let mut built = Vec::new();
    for part in [0.5, 0.25, 0.15, 0.105, 0.095, 0.07, 0.05, 0.01, 0.0, -0.5] {
        let label = format!("{part} left");
        let mut topo = Topology::new();
        let body = prism(&mut topo, &outline, UP);
        let walls = walls(&topo, body);
        let angle = (inner * (1.0 - part)).atan();
        let hinge = at(0.0, 0.0, 0.0);
        let Ok(tapered) = draft_inward(&mut topo, body, &walls, UP, hinge, angle) else {
            continue;
        };
        // The section shrinks in proportion, to nothing at `height`.
        let height = 1.0 / (1.0 - part);
        let whole = 2.0 * half * height / 3.0;
        let volume = if part > 0.0 {
            whole * part.mul_add(-part * part, 1.0)
        } else {
            whole
        };
        let got = solid_volume(&topo, tapered, 0.1).unwrap();
        assert!(
            (got / volume - 1.0).abs() < 1e-6,
            "{label}: {got}, not {volume}"
        );
        let faces = if part > 0.0 { [6, 12, 8] } else { [5, 8, 5] };
        assert_eq!(census(&topo, tapered), faces, "{label}");
        built.push(part);
    }
    assert!(built.contains(&0.15), "{built:?}");
}
