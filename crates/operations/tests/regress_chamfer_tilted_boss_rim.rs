//! B364: a box edge chamfered together with a tilted boss's rim.
//!
//! The `modifier_ops` fuzz target (Fuzz Smoke run 47648369998, 2026-12-06)
//! fused a 1 × 1.5 × 1.5 box with an r1.5 h3.5 cylinder turned 45° about Y,
//! then chamfered one vertical box edge and the cylinder's free base rim at
//! 0.05. The box edge alone is refused (its caps carry the fuse's ellipse
//! edges, which the planar bevel does not re-trim); with the rim in the
//! selection the walking chamfer builder built both, and the box edge's band
//! came out wrong twice over:
//!
//! - its two end edges were half circles of radius `0.05 / √2` in the caps,
//!   bulging 0.035 off the band's plane. The analytic chamfer records each end
//!   section centred on the chord's midpoint, and the arc reader took a
//!   circle normal from the rounding noise of three collinear points;
//! - its plane's normal pointed into the solid while its loop wound about the
//!   outward one, so the mesher and the volume integrals read the band inside
//!   out (the body read 0.071 short).
//!
//! Strict validation passed both, and the display mesh was open (23 boundary
//! half-edges at the harness's deflection 1.2e-3, 47 at 1e-4) while it
//! happened to close at 0.01. The body must now be valid, mesh closed at
//! every deflection, carry a straight, outward band, and lose exactly the
//! closed-form prism and Pappus ring.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_4, PI};

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::chamfer_v2;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{solid_bounding_box, solid_volume};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{edge_to_face_map, solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// Chamfer distance on both faces of both edges, at unit scale.
const D: f64 = 0.05;
/// Boss radius, at unit scale.
const R: f64 = 1.5;
/// Box height (the chamfered vertical edge's length), at unit scale.
const H: f64 = 1.5;

/// A placement of the reproducer: a uniform scale, then a translation.
#[derive(Clone, Copy, Debug)]
struct Place {
    scale: f64,
    offset: [f64; 3],
}

impl Place {
    fn point(self, x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(
            x.mul_add(self.scale, self.offset[0]),
            y.mul_add(self.scale, self.offset[1]),
            z.mul_add(self.scale, self.offset[2]),
        )
    }
}

const PLACES: [Place; 3] = [
    Place {
        scale: 1.0,
        offset: [0.0, 0.0, 0.0],
    },
    Place {
        scale: 1.0,
        offset: [1000.0, -2000.0, 500.0],
    },
    Place {
        scale: 1000.0,
        offset: [0.0, 0.0, 0.0],
    },
];

/// The fuzz case's base body (`BaseBody` decoded from the crash input:
/// `Cuboid { 1, 1.5, 1.5 }` fused with `Cylinder { r 1.5, h 3.5 }` turned 45°
/// about Y and moved to (−1.5, 2.5, −0.5)), placed by `place`.
fn body(place: Place) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let s = place.scale;
    let stock = remus_operations::primitives::make_box(&mut topo, s, H * s, H * s).unwrap();
    let tool = remus_operations::primitives::make_cylinder(&mut topo, R * s, 3.5 * s).unwrap();
    let [ox, oy, oz] = place.offset;
    transform_solid(&mut topo, stock, &Mat4::translation(ox, oy, oz)).unwrap();
    let boss = Mat4::translation(
        1.5f64.mul_add(-s, ox),
        2.5f64.mul_add(s, oy),
        0.5f64.mul_add(-s, oz),
    ) * Mat4::rotation_y(FRAC_PI_4);
    transform_solid(&mut topo, tool, &boss).unwrap();
    let fused = boolean(&mut topo, BooleanOp::Fuse, stock, tool).unwrap();
    (topo, fused)
}

fn near(a: Point3, b: Point3, tol: f64) -> bool {
    (a - b).length() <= tol
}

/// The box's vertical edge at `x = 1, y = 0` and the boss's free base rim:
/// the fuzz case's two picks (`pick_subset(edges, 95, 89, 4)`).
fn selection(topo: &Topology, solid: SolidId, place: Place) -> Vec<EdgeId> {
    let tol = 1e-9 * place.scale.max(1e3);
    let (bottom, top) = (place.point(1.0, 0.0, 0.0), place.point(1.0, 0.0, H));
    let mut box_edge = Vec::new();
    let mut rim = Vec::new();
    for e in solid_edges(topo, solid).unwrap() {
        let edge = topo.edge(e).unwrap();
        let a = topo.vertex(edge.start()).unwrap().point();
        let b = topo.vertex(edge.end()).unwrap().point();
        match edge.curve() {
            EdgeCurve::Line
                if (near(a, bottom, tol) && near(b, top, tol))
                    || (near(a, top, tol) && near(b, bottom, tol)) =>
            {
                box_edge.push(e);
            }
            // The base rim: centred on the cylinder's origin carried by the
            // boss placement.
            EdgeCurve::Circle(c) if near(c.center(), place.point(-1.5, 2.5, -0.5), tol) => {
                rim.push(e);
            }
            _ => {}
        }
    }
    assert_eq!(
        (box_edge.len(), rim.len()),
        (1, 1),
        "selection at {place:?}"
    );
    vec![box_edge[0], rim[0]]
}

/// Volume the two chamfers remove: a right-triangle prism of legs `D` along
/// the `H`-long box edge, and the ring the rim's 45° cone band cuts from the
/// boss, a triangle of legs `D` swept about the axis with its centroid `D/3`
/// inside the rim (Pappus). Neither reaches the other or the fuse's section.
fn removed(place: Place) -> f64 {
    let s = place.scale;
    let triangle = 0.5 * (D * s) * (D * s);
    triangle * (H * s) + triangle * 2.0 * PI * (R - D / 3.0) * s
}

/// The planar band the box edge's chamfer made: the one plane face whose
/// normal is neither axis-aligned nor along the boss axis (which has no `y`).
fn box_band(topo: &Topology, solid: SolidId) -> FaceId {
    let bands: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| match topo.face(f).unwrap().surface() {
            FaceSurface::Plane { normal, .. } => normal.x().abs() > 0.5 && normal.y().abs() > 0.5,
            _ => false,
        })
        .collect();
    assert_eq!(bands.len(), 1, "one oblique plane band");
    bands[0]
}

#[test]
fn box_edge_chamfered_with_a_tilted_boss_rim_is_exact_and_meshes_closed() {
    for place in PLACES {
        let (mut topo, solid) = body(place);
        let sel = selection(&topo, solid, place);
        let before = solid_volume(&topo, solid, 1e-4 * place.scale).unwrap();
        let result = chamfer_v2(&mut topo, solid, &sel, D * place.scale, D * place.scale)
            .unwrap_or_else(|e| panic!("chamfer at {place:?}: {e}"));
        assert!(!result.is_partial && result.failed.is_empty(), "{place:?}");
        let out = result.solid;

        // B-rep: every edge used twice, strictly valid.
        let uses = edge_to_face_map(&topo, out).unwrap();
        assert!(
            uses.values().all(|f| f.len() == 2),
            "free edge at {place:?}"
        );
        let report = validate_solid(&topo, out).unwrap();
        assert!(report.is_valid(), "{place:?}: {:?}", report.issues);

        // The box edge's band: every edge on its plane (the end edges were
        // half circles off it), and a normal pointing out of the solid,
        // between the box's −y and +x sides it replaces.
        let band = box_band(&topo, out);
        let face = topo.face(band).unwrap();
        let FaceSurface::Plane { normal, d } = *face.surface() else {
            unreachable!()
        };
        let outward = if face.is_reversed() { -normal } else { normal };
        let expected = Vec3::new(1.0, -1.0, 0.0).normalize().unwrap();
        assert!(
            outward.dot(expected) > 1.0 - 1e-12,
            "{place:?}: band normal {outward:?} does not face out of the solid"
        );
        let origin = Point3::new(0.0, 0.0, 0.0);
        let on_plane = 1e-9 * place.scale.max(1e3);
        for used in topo.wire(face.outer_wire()).unwrap().edges() {
            let edge = topo.edge(used.edge()).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            let (t0, t1) = edge.domain_with_endpoints(a, b);
            for i in 0..=16 {
                let t = t0 + (t1 - t0) * f64::from(i) / 16.0;
                let p = edge.curve().evaluate_with_endpoints(t, a, b);
                let off = (normal.dot(p - origin) - d).abs();
                assert!(
                    off <= on_plane,
                    "{place:?}: band edge {:?} ({}) leaves the band's plane by {off:e}",
                    used.edge(),
                    edge.curve().type_tag(),
                );
            }
        }

        // Closed-form volume change.
        let after = solid_volume(&topo, out, 1e-4 * place.scale).unwrap();
        let lost = before - after;
        let want = removed(place);
        assert!(
            (lost - want).abs() <= 1e-7 * want,
            "{place:?}: removed {lost}, closed form {want}"
        );

        // Watertight at the fuzz harness's deflection (its scale-derived
        // `volume_deflection(diag) * 4`), at the one the fuzz report printed
        // (larger, from a box the half circles widened), and finer and
        // coarser than both.
        let aabb = solid_bounding_box(&topo, out).unwrap();
        let diag = (aabb.max - aabb.min).length();
        let harness = (diag * 4e-5).max(1e-7) * 4.0;
        for deflection in [
            harness,
            0.001_215_215_009_208_393 * place.scale,
            1e-4 * place.scale,
            1e-2 * place.scale,
            0.1 * place.scale,
        ] {
            let mesh = tessellate_solid(&topo, out, deflection).unwrap();
            assert_eq!(
                (boundary_edge_count(&mesh), non_manifold_edge_count(&mesh)),
                (0, 0),
                "{place:?}: open mesh at deflection {deflection}"
            );
        }
    }
}
