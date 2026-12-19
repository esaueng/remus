//! A box ear fused flush onto the bottom of a bored ring (an AI-built pipe
//! clamp: a ring `R19.5/R12.5` with 25 × 20 × 6 mounting ears whose bottoms
//! lie on the ring's bottom).
//!
//! Every such fuse was refused as `ExactOnlyUnattainable`. The ear's bottom
//! face is coplanar with the ring's annular bottom face, so its two long
//! bottom edges reach that face as coplanar sections running from the ear's
//! far corner out across the ring's outer rim once. The face splitter
//! clipped such a section to the face only when the face had no hole: on the
//! annulus (holed by the bore) a single crossing of the outline dropped the
//! section, the annulus stayed whole and the shell came out open. A single
//! crossing of the outline is now clipped on a holed plane face too, its
//! window read against the outline alone, so the section reaches the hole
//! weave whole relative to the holes, as a section that never crosses the
//! outline does.
//!
//! Each result is read against the closed form (ring plus ears less the
//! ears' footprint inside the ring's outer disc) at three scales, at the
//! origin and moved far from it, in both operand orders: strict validation,
//! `solid_volume`, a closed edge-manifold display mesh, an analytic face
//! census and ray-cast material probes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;

const R_OUT: f64 = 19.5;
const R_IN: f64 = 12.5;
const RING_H: f64 = 20.0;
/// The ear: 25 long (x), 20 wide (y), 6 tall (z), from x = 14 outward.
const EAR: [f64; 3] = [25.0, 20.0, 6.0];
const EAR_X: f64 = 14.0;
const SCALES: [f64; 3] = [0.01, 1.0, 100.0];
/// A placement far from the origin, in unit-scale lengths.
const FAR: [f64; 3] = [1000.0, -700.0, 250.0];

/// Area of the outer disc over the ear's footprint `x ∈ [14, 39]`,
/// `|y| ≤ 10`: the strip up to where the rim meets `|y| = 10`, then the
/// disc's cap.
fn ear_footprint_in_disc() -> f64 {
    let half = EAR[1] / 2.0;
    let x0 = (R_OUT * R_OUT - half * half).sqrt();
    let f =
        |x: f64| x * (R_OUT * R_OUT - x * x).max(0.0).sqrt() + R_OUT * R_OUT * (x / R_OUT).asin();
    2.0 * half * (x0 - EAR_X) + (f(R_OUT) - f(x0))
}

fn ring_volume() -> f64 {
    PI * (R_OUT * R_OUT - R_IN * R_IN) * RING_H
}

fn ear_volume() -> f64 {
    EAR[0] * EAR[1] * EAR[2]
}

/// One ear's share of a ring-and-ears fuse.
fn ear_added() -> f64 {
    ear_volume() - EAR[2] * ear_footprint_in_disc()
}

struct Scene {
    s: f64,
    off: [f64; 3],
}

impl Scene {
    fn world(&self, p: [f64; 3]) -> Point3 {
        Point3::new(
            (p[0] + self.off[0]) * self.s,
            (p[1] + self.off[1]) * self.s,
            (p[2] + self.off[2]) * self.s,
        )
    }

    fn place(&self, topo: &mut Topology, solid: SolidId, at: [f64; 3]) {
        let p = self.world(at);
        transform_solid(topo, solid, &Mat4::translation(p.x(), p.y(), p.z())).unwrap();
    }

    fn cylinder(&self, topo: &mut Topology, r: f64, h: f64, at: [f64; 3]) -> SolidId {
        let c = make_cylinder(topo, r * self.s, h * self.s).unwrap();
        self.place(topo, c, at);
        c
    }

    fn cuboid(&self, topo: &mut Topology, size: [f64; 3], at: [f64; 3]) -> SolidId {
        let b = make_box(topo, size[0] * self.s, size[1] * self.s, size[2] * self.s).unwrap();
        self.place(topo, b, at);
        b
    }

    /// The bored ring, built as the plans build it: a cylinder less a
    /// longer bore.
    fn ring(&self, topo: &mut Topology) -> SolidId {
        let outer = self.cylinder(topo, R_OUT, RING_H, [0.0, 0.0, 0.0]);
        let bore = self.cylinder(topo, R_IN, RING_H + 10.0, [0.0, 0.0, -5.0]);
        boolean(topo, BooleanOp::Cut, outer, bore).unwrap()
    }

    /// The ear on the +x side (`east`) or its mirror on the −x side.
    fn ear(&self, topo: &mut Topology, east: bool) -> SolidId {
        let x = if east { EAR_X } else { -EAR_X - EAR[0] };
        self.cuboid(topo, EAR, [x, -EAR[1] / 2.0, 0.0])
    }
}

/// Signed gaps in the unit frame, negative inside.
fn gap_ring(p: [f64; 3]) -> f64 {
    let r = p[0].hypot(p[1]);
    (r - R_OUT).max(R_IN - r).max(-p[2]).max(p[2] - RING_H)
}

fn gap_box(p: [f64; 3], min: [f64; 3], size: [f64; 3]) -> f64 {
    (0..3)
        .map(|i| (min[i] - p[i]).max(p[i] - min[i] - size[i]))
        .fold(f64::NEG_INFINITY, f64::max)
}

fn gap_ear(p: [f64; 3], east: bool) -> f64 {
    let x = if east { EAR_X } else { -EAR_X - EAR[0] };
    gap_box(p, [x, -EAR[1] / 2.0, 0.0], EAR)
}

fn gap_hole(p: [f64; 3], x: f64, r: f64) -> f64 {
    (p[0] - x).hypot(p[1]) - r
}

fn assert_close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-8 * want.abs(),
        "{what}: volume {got} against {want} (rel {:.2e})",
        (got - want).abs() / want.abs()
    );
}

/// Strictly valid, closed edge-manifold display mesh, exact curved faces.
fn check_body(topo: &Topology, body: SolidId, s: f64, what: &str) {
    let report = validate_solid(topo, body).unwrap();
    assert!(
        report.is_valid(),
        "{what}: invalid B-rep: {:?}",
        report.issues
    );
    let (mesh, _) =
        tessellate_solid_grouped_with_tolerance(topo, body, 0.05 * s, DEFAULT_ANGULAR_TOL).unwrap();
    let census = edge_census(&mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{what}: open or non-manifold display mesh"
    );
    let cylinders = solid_faces(topo, body)
        .unwrap()
        .into_iter()
        .filter(|&f| topo.face(f).unwrap().surface().type_tag() == "cylinder")
        .count();
    assert!(cylinders >= 2, "{what}: only {cylinders} cylinder faces");
}

/// Ray-cast probes on a grid over the ring and ears, each clear of every
/// primitive's boundary by a margin.
fn check_probes(
    topo: &Topology,
    body: SolidId,
    scene: &Scene,
    gaps: &dyn Fn([f64; 3]) -> Vec<f64>,
    inside: &dyn Fn(&[f64]) -> bool,
    what: &str,
) {
    let margin = 0.25;
    let mut read = 0;
    for i in 0..=12 {
        for j in 0..=8 {
            for k in 0..=6 {
                let p = [
                    -42.0 + 84.0 * f64::from(i) / 12.0,
                    -21.0 + 42.0 * f64::from(j) / 8.0,
                    -1.0 + 22.0 * f64::from(k) / 6.0,
                ];
                let g = gaps(p);
                if g.iter().any(|v| v.abs() < margin) {
                    continue;
                }
                let want = if inside(&g) {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                let got = classify_point(topo, body, scene.world(p), &ClassifyOptions::default())
                    .unwrap();
                assert_eq!(got, want, "{what}: probe {p:?}");
                read += 1;
            }
        }
    }
    assert!(read > 300, "{what}: only {read} probes read");
}

fn scenes() -> Vec<Scene> {
    SCALES
        .iter()
        .flat_map(|&s| [Scene { s, off: [0.0; 3] }, Scene { s, off: FAR }])
        .collect()
}

/// The ring and one ear, fused in both operand orders, on either side.
#[test]
fn ear_fused_flush_onto_bored_ring() {
    for scene in scenes() {
        for east in [true, false] {
            for ear_first in [false, true] {
                let what = format!(
                    "ear (east {east}, first {ear_first}) at scale {} off {:?}",
                    scene.s, scene.off
                );
                let mut topo = Topology::new();
                let ring = scene.ring(&mut topo);
                let ear = scene.ear(&mut topo, east);
                let (a, b) = if ear_first { (ear, ring) } else { (ring, ear) };
                let body = boolean(&mut topo, BooleanOp::Fuse, a, b)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                check_body(&topo, body, scene.s, &what);
                let s3 = scene.s.powi(3);
                assert_close(
                    solid_volume(&topo, body, 0.01 * scene.s).unwrap(),
                    (ring_volume() + ear_added()) * s3,
                    &what,
                );
                check_probes(
                    &topo,
                    body,
                    &scene,
                    &|p| vec![gap_ring(p), gap_ear(p, east)],
                    &|g| g[0] < 0.0 || g[1] < 0.0,
                    &what,
                );
            }
        }
    }
}

/// Both ears in one call, as the pipe-clamp plan fuses them, then the two
/// bolt holes cut through the ears.
#[test]
fn clamp_with_both_ears_and_bolt_holes() {
    for scene in scenes() {
        let what = format!("clamp at scale {} off {:?}", scene.s, scene.off);
        let mut topo = Topology::new();
        let ring = scene.ring(&mut topo);
        let east = scene.ear(&mut topo, true);
        let west = scene.ear(&mut topo, false);
        let body =
            fuse_solids(&mut topo, &[ring, east, west]).unwrap_or_else(|e| panic!("{what}: {e}"));
        check_body(&topo, body, scene.s, &what);
        let s3 = scene.s.powi(3);
        let fused = ring_volume() + 2.0 * ear_added();
        assert_close(
            solid_volume(&topo, body, 0.01 * scene.s).unwrap(),
            fused * s3,
            &what,
        );

        let h1 = scene.cylinder(&mut topo, 3.0, 14.0, [-29.0, 0.0, -4.0]);
        let h2 = scene.cylinder(&mut topo, 3.0, 14.0, [29.0, 0.0, -4.0]);
        let holes = fuse_solids(&mut topo, &[h1, h2]).unwrap();
        let part = boolean(&mut topo, BooleanOp::Cut, body, holes)
            .unwrap_or_else(|e| panic!("{what} holes: {e}"));
        check_body(&topo, part, scene.s, &what);
        assert_close(
            solid_volume(&topo, part, 0.01 * scene.s).unwrap(),
            2.0f64.mul_add(-PI * 9.0 * EAR[2], fused) * s3,
            &format!("{what} holes"),
        );
        check_probes(
            &topo,
            part,
            &scene,
            &|p| {
                vec![
                    gap_ring(p),
                    gap_ear(p, true),
                    gap_ear(p, false),
                    gap_hole(p, -29.0, 3.0),
                    gap_hole(p, 29.0, 3.0),
                ]
            },
            &|g| (g[0] < 0.0 || g[1] < 0.0 || g[2] < 0.0) && g[3] > 0.0 && g[4] > 0.0,
            &format!("{what} holes"),
        );
    }
}
