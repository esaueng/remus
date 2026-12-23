//! A round down the crease between two radius-2 rounds, at a radius a hair
//! over theirs.
//!
//! The two side edges along the floor (or along the top of a block) are
//! rounded at radius 2 first, then the upright edge between them at
//! `R ≥ 2`. Where the upright round meets the floor, the radius-2 ball rolls
//! round its foot about the upright axis `R − 2` off it: an exact torus of
//! ring radius `R − 2` and tube radius 2. Rings within the walker's contact
//! allowance (`2e-6` here) were taken as the sphere triangle of a zero ring,
//! which put two plane contacts `√2 (R − 2)` apart on one pole and failed;
//! the body fell back to a walked band that left the upright round by
//! `3e-4` (an open display mesh beside the room's crease, a refusal on the
//! block). A ring within the modelling tolerance is still the sphere.
//!
//! The material the rounds add to the room (and take from the block) has a
//! closed form, with `q = R − 2` and `k = 1 − π / 4`:
//! `M = 8 k R² + 152 − 36 π − 16 / 3 + k (2 q² + 2 π q + 16 / 3)`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::collections::BTreeMap;

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade_mitered;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::distance::point_to_edge;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_box;
use remus_operations::tessellate::tessellate_solid;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// The side rounds' radius.
const SIDE: f64 = 2.0;

#[derive(Clone, Copy, Debug)]
enum Part {
    /// Two walls standing on a floor, 4 thick (a 24 × 24 × 14 block less a
    /// 20 × 20 × 10 corner of it): the crease is concave.
    Room,
    /// A 20 × 20 × 10 block rounded along its top: the crease is convex.
    Block,
}

impl Part {
    /// The plane the side rounds run along.
    const fn floor(self) -> f64 {
        match self {
            Self::Room => 0.0,
            Self::Block => 10.0,
        }
    }

    /// The side balls' centre height.
    const fn ball(self) -> f64 {
        match self {
            Self::Room => SIDE,
            Self::Block => 10.0 - SIDE,
        }
    }

    fn volume(self, upright: f64) -> f64 {
        let pi = std::f64::consts::PI;
        let k = 1.0 - pi / 4.0;
        let q = upright - SIDE;
        let material = 8.0f64.mul_add(k * upright * upright, 152.0 - 36.0 * pi - 16.0 / 3.0)
            + k * (2.0 * q).mul_add(q, 2.0 * pi * q + 16.0 / 3.0);
        match self {
            Self::Room => 4064.0 + material,
            Self::Block => 4000.0 - material,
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
    let base = match part {
        Part::Room => {
            let block = make_box(topo, 24.0, 24.0, 14.0).unwrap();
            transform_solid(topo, block, &Mat4::translation(-4.0, -4.0, -4.0)).unwrap();
            let space = make_box(topo, 24.0, 24.0, 14.0).unwrap();
            boolean(topo, BooleanOp::Cut, block, space).unwrap()
        }
        Part::Block => make_box(topo, 20.0, 20.0, 10.0).unwrap(),
    };
    let z = part.floor();
    let sides = [
        edge_through(topo, base, Point3::new(8.0, 0.0, z)),
        edge_through(topo, base, Point3::new(0.0, 8.0, z)),
    ];
    let rounded = fillet_cascade_mitered(topo, base, &sides, SIDE)
        .unwrap()
        .solid;
    let edge = edge_through(topo, rounded, Point3::new(0.0, 0.0, 5.0));
    fillet_cascade_mitered(topo, rounded, &[edge], upright)
        .unwrap_or_else(|e| panic!("{part:?} at {upright}: {e}"))
        .solid
}

fn faces_where(
    topo: &Topology,
    solid: SolidId,
    keep: impl Fn(&FaceSurface) -> bool,
) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| keep(topo.face(face).unwrap().surface()))
        .collect()
}

/// Valid, no freeform face or edge, a closed and consistently wound display
/// mesh.
fn assert_sound(topo: &Topology, solid: SolidId, label: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    assert!(
        faces_where(topo, solid, |s| matches!(s, FaceSurface::Nurbs(_))).is_empty(),
        "{label}: a freeform face",
    );
    let freeform_edges = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&e| matches!(topo.edge(e).unwrap().curve(), EdgeCurve::NurbsCurve(_)))
        .count();
    assert_eq!(freeform_edges, 0, "{label}: freeform edges");
    let mesh = tessellate_solid(topo, solid, 1e-2).unwrap();
    let mut uses: BTreeMap<(u32, u32), (u32, i32)> = BTreeMap::new();
    for triangle in mesh.indices.chunks(3) {
        for i in 0..3 {
            let (a, b) = (triangle[i], triangle[(i + 1) % 3]);
            let entry = uses.entry((a.min(b), a.max(b))).or_default();
            entry.0 += 1;
            entry.1 += if a < b { 1 } else { -1 };
        }
    }
    let open = uses
        .values()
        .filter(|&&(n, turn)| n != 2 || turn != 0)
        .count();
    assert_eq!(
        open, 0,
        "{label}: mesh edges not shared by two triangles each way"
    );
}

#[test]
fn crease_rounds_a_hair_wider_than_the_side_rounds_sweep_an_exact_torus() {
    for part in [Part::Room, Part::Block] {
        for upright in [2.000_001, 2.000_002, 2.000_004, 2.2] {
            let label = format!("{part:?} at {upright}");
            let mut topo = Topology::new();
            let solid = crease(&mut topo, part, upright);
            assert_sound(&topo, solid, &label);
            assert!(
                faces_where(&topo, solid, |s| matches!(s, FaceSurface::Sphere(_))).is_empty(),
                "{label}: a sphere",
            );
            let tori = faces_where(&topo, solid, |s| matches!(s, FaceSurface::Torus(_)));
            assert_eq!(tori.len(), 1, "{label}: torus faces");
            let face = topo.face(tori[0]).unwrap();
            let FaceSurface::Torus(torus) = face.surface() else {
                unreachable!()
            };

            // The ball's path: tube radius 2, ring radius R − 2 about the
            // upright axis, one side radius off the floor.
            let ring = upright - SIDE;
            assert!((torus.minor_radius() - SIDE).abs() <= 1e-12, "{label}");
            assert!((torus.major_radius() - ring).abs() <= 1e-12, "{label}");
            assert!(torus.z_axis().cross(Vec3::new(0.0, 0.0, 1.0)).length() <= 1e-12);
            let centre = Point3::new(upright, upright, part.ball());
            assert!(
                (torus.center() - centre).length() <= 1e-9,
                "{label}: centre"
            );

            // Four circular seams between four distinct corners, each corner
            // on its seams and on the torus.
            let on_torus = |p: Point3| {
                let offset = p - centre;
                let rho = offset.x().hypot(offset.y());
                ((rho - ring).hypot(offset.z()) - SIDE).abs()
            };
            let wire = topo.wire(face.outer_wire()).unwrap();
            assert_eq!(wire.edges().len(), 4, "{label}: torus seams");
            let mut corners: Vec<Point3> = Vec::new();
            for oriented in wire.edges() {
                let edge = topo.edge(oriented.edge()).unwrap();
                let EdgeCurve::Circle(circle) = edge.curve() else {
                    panic!("{label}: a seam that is no circle");
                };
                for vertex in [edge.start(), edge.end()] {
                    let vertex = topo.vertex(vertex).unwrap();
                    let p = vertex.point();
                    let off = (circle.evaluate(circle.project(p)) - p).length();
                    assert!(
                        off <= vertex.tolerance(),
                        "{label}: corner {off:e} off its seam"
                    );
                    assert!(on_torus(p) <= 1e-9, "{label}: corner off the torus");
                    if corners.iter().all(|q| (*q - p).length() > 1e-12) {
                        corners.push(p);
                    }
                }
            }
            assert_eq!(corners.len(), 4, "{label}: distinct corners");
            // Two corners on the floor, R − 2 off the upright axis and √2
            // (R − 2) apart; two on the side rounds, R off it.
            let axis_distance = |p: Point3| (p.x() - upright).hypot(p.y() - upright);
            let floor: Vec<Point3> = corners
                .iter()
                .copied()
                .filter(|p| (p.z() - part.floor()).abs() <= 1e-12)
                .collect();
            assert_eq!(floor.len(), 2, "{label}: floor contacts");
            for p in &floor {
                assert!(
                    (axis_distance(*p) - ring).abs() <= 1e-12,
                    "{label}: floor contact"
                );
            }
            let apart = (floor[0] - floor[1]).length();
            assert!(
                (apart - std::f64::consts::SQRT_2 * ring).abs() <= 1e-12,
                "{label}"
            );
            for p in corners
                .iter()
                .filter(|p| (p.z() - part.floor()).abs() > 1e-12)
            {
                assert!(
                    (p.z() - part.ball()).abs() <= 1e-12,
                    "{label}: band contact"
                );
                assert!(
                    (axis_distance(*p) - upright).abs() <= 1e-12,
                    "{label}: band contact"
                );
            }

            let volume = solid_volume(&topo, solid, 1e-3).unwrap();
            let expected = part.volume(upright);
            assert!(
                (volume - expected).abs() <= 1e-8,
                "{label}: volume {volume} against {expected}",
            );
        }
    }
}

#[test]
fn crease_round_within_the_tolerance_of_the_side_rounds_is_a_sphere_corner() {
    // A ring of 5e-8 is inside the modelling tolerance: the ball's centre
    // stays put and the corner is the sphere triangle.
    let upright = 2.000_000_05;
    for part in [Part::Room, Part::Block] {
        let label = format!("{part:?} at {upright}");
        let mut topo = Topology::new();
        let solid = crease(&mut topo, part, upright);
        assert_sound(&topo, solid, &label);
        assert!(
            faces_where(&topo, solid, |s| matches!(s, FaceSurface::Torus(_))).is_empty(),
            "{label}: a torus",
        );
        let spheres = faces_where(&topo, solid, |s| matches!(s, FaceSurface::Sphere(_)));
        assert_eq!(spheres.len(), 1, "{label}: sphere faces");
        let FaceSurface::Sphere(sphere) = topo.face(spheres[0]).unwrap().surface() else {
            unreachable!()
        };
        let centre = Point3::new(upright, upright, part.ball());
        assert!(
            (sphere.center() - centre).length() <= 1e-9,
            "{label}: centre"
        );
        assert!((sphere.radius() - SIDE).abs() <= 1e-7, "{label}: radius");

        // The sphere cap is read on the sampled path, which runs 4e-4 to
        // 6e-4 off the closed form on these parts whatever the ring; the
        // display meshes converge on the closed form. Held here only to
        // the cap's reading, not the construction.
        let volume = solid_volume(&topo, solid, 1e-3).unwrap();
        let expected = part.volume(upright);
        assert!(
            (volume - expected).abs() <= 1e-3,
            "{label}: volume {volume} against {expected}",
        );
    }
}
