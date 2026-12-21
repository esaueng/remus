//! A box rounded along its top front edge, then along the top right edge at
//! a larger radius (conformance case
//! `fillet-second-round-wider-than-the-first`).
//!
//! The second selection's tangent chain runs on over the first round's end
//! arc and down the box's front-right upright. The reorder that rebuilds
//! earlier, smaller rounds after a fillet removed them and rebuilt the first
//! round after the second, so the upright, reached over the first round's
//! end, came back at the first radius.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::collections::BTreeMap;

use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade_mitered;
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::distance::point_to_edge;
use remus_operations::primitives::make_box;
use remus_operations::tessellate::tessellate_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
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

/// A box rounded along its top front edge at `r1`, then along the top right
/// edge at `r2 > r1`. The second selection runs on over the first round's
/// end arc and down the box's front-right upright, all at `r2`.
#[test]
fn second_round_wider_than_the_first_rounds_the_upright_at_its_radius() {
    let (lx, ly, lz) = (
        13.425_479_615_439_098,
        14.974_605_202_127_453,
        15.279_303_360_647_306,
    );
    let (r1, r2) = (1.151_504_070_995_891, 2.803_608_738_094_865_8);
    let mut topo = Topology::new();
    let block = make_box(&mut topo, lx, ly, lz).unwrap();
    let front = edge_at(&topo, block, Point3::new(0.4 * lx, 0.0, lz));
    let first = fillet_cascade_mitered(&mut topo, block, &[front], r1)
        .unwrap()
        .solid;
    let right = edge_at(&topo, first, Point3::new(lx, 0.54 * ly, lz));
    let rounded = fillet_cascade_mitered(&mut topo, first, &[right], r2)
        .unwrap()
        .solid;
    assert_sound(&topo, rounded, "second round");

    // The upright is a cylinder of radius r2 about the vertical line
    // (lx − r2, r2); nothing upright is left at r1.
    let mut uprights = Vec::new();
    for face in solid_faces(&topo, rounded).unwrap() {
        if let FaceSurface::Cylinder(c) = topo.face(face).unwrap().surface()
            && c.axis().cross(Vec3::new(0.0, 0.0, 1.0)).length() <= 1e-12
        {
            uprights.push((c.radius(), c.origin()));
        }
    }
    assert_eq!(uprights.len(), 1, "uprights {uprights:?}");
    let (radius, origin) = uprights[0];
    assert!((radius - r2).abs() <= 1e-12, "upright radius {radius}");
    assert!((origin.x() - (lx - r2)).abs() <= 1e-9 && (origin.y() - r2).abs() <= 1e-9);

    // Halfway up the upright, between the r1 and r2 arcs on the corner's
    // diagonal: material a round of r1 keeps and one of r2 takes off.
    let inset = 0.8 / 2f64.sqrt();
    let probe = Point3::new(lx - inset, inset, lz / 2.0);
    assert_eq!(
        classify_point(&topo, rounded, probe, 1e-3, 1e-7).unwrap(),
        PointClassification::Outside
    );
}
