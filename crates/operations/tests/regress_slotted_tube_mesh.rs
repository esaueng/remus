//! A tube or rod with a slot from one end down to the axis of a round hole
//! across its wall. What is left of the wall past the slot's floor runs all
//! the way round, between the body's end and a rim made of the floor's circle
//! and half the hole's rim.
//!
//! The hole is widest at its axis, so there its rim climbs the wall almost
//! along a ruling: at a fine deflection the last step beside the floor rises
//! a thousand times further than it goes round. The band mesher joined the
//! wall's two rims in the order of their samples' angles, and the sample of
//! the far rim next in angle could stand on the wrong side of that step. The
//! triangle between them lay folded over its neighbours, was turned over to
//! face out of the wall, and so ran its three sides the same way as the
//! triangles beside it: a mesh open round one triangle, on a valid solid.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, PI};

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Vec3;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{
    TriangleMesh, edge_census, tessellate_solid, tessellate_solid_grouped_with_tolerance,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// Outer radius and height of the body, the hole's radius and its height.
const R: f64 = 10.0;
const H: f64 = 40.0;
const HOLE: f64 = 3.0;
const LEVEL: f64 = 20.0;

#[derive(Clone, Copy, Debug)]
struct Slotted {
    bore: Option<f64>,
    /// Half the slot's width.
    half: f64,
    /// The slot runs up from the hole's axis, or down.
    up: bool,
    /// The angle of the hole and the slot about the body's axis.
    turn: f64,
    scale: f64,
}

impl Slotted {
    /// The slot first, then the hole.
    fn build(&self, topo: &mut Topology) -> SolidId {
        let s = self.scale;
        let context = OperationContext::default().with_fallback(FallbackPolicy::ExactOnly);
        let cut = |topo: &mut Topology, from, tool| {
            boolean_with_context(topo, BooleanOp::Cut, from, tool, &context)
                .unwrap_or_else(|e| panic!("{self:?}: {e}"))
                .solid
        };
        let mut body = make_cylinder(topo, R * s, H * s).unwrap();
        if let Some(bore) = self.bore {
            let bore = make_cylinder(topo, bore * s, H * s).unwrap();
            body = cut(topo, body, bore);
        }
        let turn = Mat4::rotation_z(self.turn);
        let slot = make_box(topo, 20.0 * s, 2.0 * self.half * s, 25.0 * s).unwrap();
        let foot = if self.up { LEVEL } else { LEVEL - 25.0 };
        let lie = Mat4::translation(0.0, -self.half * s, foot * s);
        transform_solid(topo, slot, &(turn * lie)).unwrap();
        let hole = make_cylinder(topo, HOLE * s, 20.0 * s).unwrap();
        let lie = Mat4::translation(0.0, 0.0, LEVEL * s) * Mat4::rotation_y(FRAC_PI_2);
        transform_solid(topo, hole, &(turn * lie)).unwrap();
        let slotted = cut(topo, body, slot);
        cut(topo, slotted, hole)
    }

    /// The volume left at unit scale: whole cross sections less, on the
    /// hole's side, a strip as wide as the slot or the hole.
    fn volume(&self) -> f64 {
        // The strip of a disc of radius `r` within `c` of its middle, to one
        // side.
        let strip = |r: f64, c: f64| c * (r * r - c * c).sqrt() + r * r * (c / r).asin();
        let removed = |c: f64| strip(R, c) - self.bore.map_or(0.0, |bore| strip(bore, c));
        // The hole from its axis to `HOLE sin(end)` off it, by Simpson's rule
        // over that angle, which is smooth to the hole's edge.
        let hole = |end: f64| {
            let steps = 2000;
            let at = |k: i32| {
                let c = HOLE * (end * f64::from(k) / f64::from(steps)).cos();
                removed(c) * c
            };
            let inner: f64 = (1..steps)
                .map(|k| at(k) * if k % 2 == 1 { 4.0 } else { 2.0 })
                .sum();
            (at(0) + at(steps) + inner) * end / (3.0 * f64::from(steps))
        };
        // The slot is the wider past `reach` from the hole's axis.
        let reach = (HOLE * HOLE - self.half * self.half).max(0.0).sqrt();
        let whole = PI * (R * R - self.bore.map_or(0.0, |bore| bore * bore)) * H;
        whole
            - hole(FRAC_PI_2)
            - hole((reach / HOLE).asin())
            - removed(self.half) * (H - LEVEL - reach)
    }

    fn check(&self, deflections: &[f64]) {
        let mut topo = Topology::new();
        let body = self.build(&mut topo);
        let report = validate_solid(&topo, body).unwrap();
        assert!(report.is_valid(), "{self:?}: {:?}", report.issues);
        let s = self.scale;
        let want = self.volume() * s.powi(3);
        let got = solid_volume(&topo, body, 0.01 * s).unwrap();
        // The rims are fitted within 1e-7, on a body as small as 0.1 across.
        assert!((got - want).abs() < 1e-6 * want, "{self:?}: {got} {want}");
        for &deflection in deflections {
            let plain = tessellate_solid(&topo, body, deflection * s).unwrap();
            let (grouped, _) =
                tessellate_solid_grouped_with_tolerance(&topo, body, deflection * s, 0.3).unwrap();
            for mesh in [&plain, &grouped] {
                let census = edge_census(mesh);
                assert_eq!(
                    (census.boundary_edges, census.non_manifold_edges),
                    (0, 0),
                    "{self:?} at {deflection}"
                );
                // Chords lie within the deflection of the surface.
                let (volume, area) = volume_and_area(mesh);
                assert!(
                    (volume - want).abs() <= deflection * s * area,
                    "{self:?} at {deflection}: {volume} for {want}"
                );
            }
        }
    }
}

fn volume_and_area(mesh: &TriangleMesh) -> (f64, f64) {
    let origin = mesh.positions[0];
    mesh.indices
        .chunks_exact(3)
        .fold((0.0, 0.0), |(volume, area), tri| {
            let [a, b, c]: [Vec3; 3] = [0, 1, 2].map(|k| mesh.positions[tri[k] as usize] - origin);
            let normal = (b - a).cross(c - a);
            (volume + a.dot(normal) / 6.0, area + 0.5 * normal.length())
        })
}

fn sweep(bore: Option<f64>, up: bool, halves: &[f64]) {
    for &half in halves {
        for turn in [0.0, 0.05, 0.31, 2.2, 4.0] {
            let part = Slotted {
                bore,
                half,
                up,
                turn,
                scale: 0.01,
            };
            part.check(&[0.1, 0.05, 0.02, 0.01, 0.005]);
        }
    }
}

#[test]
fn a_tube_slotted_down_to_a_hole() {
    sweep(Some(8.0), true, &[1.0, 2.5, 3.5]);
}

#[test]
fn a_rod_slotted_down_to_a_hole() {
    sweep(None, true, &[1.0, 2.5, 3.5]);
}

/// The body's far end is then the upper rim of the wall.
#[test]
fn a_tube_slotted_up_to_a_hole() {
    sweep(Some(8.0), false, &[2.5, 3.5]);
}

#[test]
fn a_rod_slotted_up_to_a_hole() {
    sweep(None, false, &[1.0, 2.5, 3.5]);
}

/// A block with a thin rod lying half sunk in its top, trimmed round: the
/// wall's rim carries half the rod's end, a tab narrower than one step of the
/// far rim. Up one side of the tab the far rim's next sample must be joined
/// first, down the other it must not. The wall is still joined rim to rim,
/// with a triangle a sample, not meshed over its height.
#[test]
fn a_wall_with_a_narrow_round_tab_stays_a_band() {
    let context = OperationContext::default().with_fallback(FallbackPolicy::ExactOnly);
    for (rod, turn, quarter) in [
        (0.125, 0.17, FRAC_PI_2),
        (0.125, 0.17, -FRAC_PI_2),
        (0.125, 0.05, FRAC_PI_2),
        (0.05, 0.05, -FRAC_PI_2),
        (0.3, 0.17, FRAC_PI_2),
    ] {
        let what = format!("rod {rod} turned {turn} and {quarter}");
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 24.0, 24.0, 20.0).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(-12.0, -12.0, 0.001)).unwrap();
        let tab = make_cylinder(&mut topo, rod, 12.0).unwrap();
        let lie = Mat4::rotation_z(turn) * Mat4::rotation_y(quarter);
        transform_solid(&mut topo, tab, &(Mat4::translation(0.0, 0.0, 20.001) * lie)).unwrap();
        let round = make_cylinder(&mut topo, R, 21.0).unwrap();
        let mut run = |op, a, b| {
            boolean_with_context(&mut topo, op, a, b, &context)
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .solid
        };
        let joined = run(BooleanOp::Fuse, block, tab);
        let body = run(BooleanOp::Intersect, joined, round);
        let report = validate_solid(&topo, body).unwrap();
        assert!(report.is_valid(), "{what}: {:?}", report.issues);
        // The block's part, and the rod's upper half out to the wall, by
        // Simpson's rule over the angle round the rod.
        let slice = |k: i32| {
            let a = PI * f64::from(k) / 200.0 - FRAC_PI_2;
            (rod * a.cos()).powi(2) * (R * R - (rod * a.sin()).powi(2)).sqrt()
        };
        let inner: f64 = (1..200)
            .map(|k| slice(k) * if k % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        let want = PI * R * R * 20.0 + (slice(0) + slice(200) + inner) * PI / 600.0;

        for deflection in [0.1, 0.05, 0.02, 0.01, 0.002] {
            let what = format!("{what} at {deflection}");
            let (mesh, offsets) =
                tessellate_solid_grouped_with_tolerance(&topo, body, deflection, 0.3).unwrap();
            let census = edge_census(&mesh);
            assert_eq!(
                (census.boundary_edges, census.non_manifold_edges),
                (0, 0),
                "{what}"
            );
            let (volume, area) = volume_and_area(&mesh);
            assert!(
                (volume - want).abs() <= deflection * area,
                "{what}: {volume} for {want}"
            );

            let faces = solid_faces(&topo, body).unwrap();
            let is_wall = |face: &FaceId| {
                matches!(topo.face(*face).unwrap().surface(),
                    FaceSurface::Cylinder(c) if (c.radius() - R).abs() < 1e-9)
            };
            let wall = faces.iter().position(is_wall).unwrap();
            let wall = &mesh.indices[offsets[wall] as usize..offsets[wall + 1] as usize];
            let rims: BTreeSet<u32> = wall.iter().copied().collect();
            // Both rims' samples and no more, and a triangle for each.
            for &sample in &rims {
                let p = mesh.positions[sample as usize];
                assert!(
                    (p.z() - 0.001).abs() < 1e-9 || p.z() > 20.001 - 1e-6,
                    "{what}: a sample inside the wall, {p:?}"
                );
            }
            assert_eq!(wall.len(), 3 * rims.len(), "{what}");
            for tri in wall.chunks_exact(3) {
                let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[tri[k] as usize]);
                let middle = a + ((b - a) + (c - a)) * (1.0 / 3.0);
                let out = Vec3::new(middle.x(), middle.y(), 0.0);
                assert!((b - a).cross(c - a).dot(out) > 0.0, "{what}: folded");
                for (p, q) in [(a, b), (b, c), (c, a)] {
                    let half = p + (q - p) * 0.5;
                    let sag = R - half.x().hypot(half.y());
                    assert!(sag <= deflection + 1e-7, "{what}: a chord {sag} deep");
                }
            }
        }
    }
}
