//! A knife edge: two planes a tenth of a degree apart, rounded along their
//! sharp edge (conformance case `fillet-knife-edge-at-zero-degrees`).
//!
//! The concavity probe's quadrant points landed within the classifier's
//! tolerance of the edge and read the edge as unknown; the rolling-ball
//! engine then took the fallback that lays each contact one radius out along
//! its face, which is the ball's contact only where the planes are square,
//! and rounded a different, smaller corner. Held to the closed-form spandrel
//! `r² (cot(θ/2) − (π − θ)/2)` times the height.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade_mitered;
use remus_operations::distance::point_to_edge;
use remus_operations::extrude::extrude;
use remus_operations::measure::solid_volume;
use remus_operations::query::{EdgeConcavity, edge_concavity};
use remus_operations::tessellate::tessellate_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::solid_edges;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;

/// The edge nearest `p`.
fn edge_at(topo: &Topology, solid: SolidId, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for edge in solid_edges(topo, solid).unwrap() {
        let distance = point_to_edge(topo, p, edge).unwrap().distance;
        if distance < best.0 {
            best = (distance, Some(edge));
        }
    }
    best.1.unwrap()
}

/// Valid, with a closed and consistently wound display mesh.
fn assert_sound(topo: &Topology, solid: SolidId, label: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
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

/// The material a round of radius `r` takes off a straight convex edge whose
/// faces meet at the interior angle `theta`, per unit length.
fn spandrel(r: f64, theta: f64) -> f64 {
    r * r * (1.0 / (theta / 2.0).tan() - (PI - theta) / 2.0)
}

#[test]
fn knife_edge_rounds_to_the_closed_form_spandrel() {
    let (length, half_width, height) = (
        51.926_168_748_778_71,
        0.047_105_975_261_703_785,
        8.665_697_843_182_699,
    );
    let radius = 0.023_246_351_174_692_013;
    let mut topo = Topology::new();
    let profile = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(length, -half_width, 0.0),
        Point3::new(length, half_width, 0.0),
    ];
    let wire = make_polygon_wire(&mut topo, &profile, 1e-7).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let face = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: up, d: 0.0 },
    ));
    let prism = extrude(&mut topo, face, up, height).unwrap();
    let edge = edge_at(&topo, prism, Point3::new(0.0, 0.0, height / 2.0));

    // The apex is a tenth of a degree wide: quadrant probes a millimetre out
    // land within a micron of the edge. Still convex.
    assert_eq!(
        edge_concavity(&topo, prism, edge, 1e-3).unwrap(),
        EdgeConcavity::Convex
    );

    let before = solid_volume(&topo, prism, 1e-3).unwrap();
    let rounded = fillet_cascade_mitered(&mut topo, prism, &[edge], radius)
        .unwrap()
        .solid;
    assert_sound(&topo, rounded, "knife edge");
    let theta = 2.0 * (half_width / length).atan();
    let want = spandrel(radius, theta) * height;
    let removed = before - solid_volume(&topo, rounded, 1e-3).unwrap();
    assert!(
        (removed - want).abs() <= 1e-7,
        "removed {removed}, closed form {want}"
    );
}
