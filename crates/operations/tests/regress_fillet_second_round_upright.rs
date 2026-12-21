//! A box rounded along its top front edge, then along the top right edge at
//! a larger radius (conformance case
//! `fillet-second-round-wider-than-the-first`).
//!
//! The second selection's tangent chain runs on over the first round's end
//! arc and down the box's front-right upright. The reorder that rebuilds
//! earlier, smaller rounds after a fillet removed them and rebuilt the first
//! round after the second, so the upright, reached over the first round's
//! end, came back at the first radius.
//!
//! The same contract holds whatever history the earlier round has: an edge
//! the new selection's chain reaches over an earlier round's end takes the
//! new radius, so a box whose upright was rounded by a fillet call and the
//! same body extruded from a rounded outline round alike.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::collections::BTreeMap;

use remus_math::curves::Circle3D;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade_mitered;
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::distance::point_to_edge;
use remus_operations::extrude::extrude_preserving_curves;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_box;
use remus_operations::tessellate::tessellate_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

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

/// The cylinder faces of `solid` whose axis is parallel to `axis`, as
/// (radius, a point of the axis).
fn rounds_along(topo: &Topology, solid: SolidId, axis: Vec3) -> Vec<(f64, Point3)> {
    let mut rounds = Vec::new();
    for face in solid_faces(topo, solid).unwrap() {
        if let FaceSurface::Cylinder(c) = topo.face(face).unwrap().surface()
            && c.axis().cross(axis).length() <= 1e-12
        {
            rounds.push((c.radius(), c.origin()));
        }
    }
    rounds
}

/// One round along `axis` of radius `radius` whose axis passes through `on`.
fn assert_one_round(
    topo: &Topology,
    solid: SolidId,
    axis: Vec3,
    on: Point3,
    radius: f64,
    label: &str,
) {
    let found = rounds_along(topo, solid, axis);
    let matching = found
        .iter()
        .filter(|(r, origin)| {
            (r - radius).abs() <= 1e-9 && (*origin - on).cross(axis).length() <= 1e-9
        })
        .count();
    assert_eq!(matching, 1, "{label}: rounds along {axis:?}: {found:?}");
}

/// A 12 × 11 × 9 box whose front-right upright is rounded at 1, built two
/// ways: rounded by a fillet call, and extruded from an outline with that
/// corner a quarter circle (no fillet history). Its top front edge is then
/// rounded at 2; that chain runs on over the upright round's top arc onto
/// the top right edge. Both bodies round the right top edge at 2, keep the
/// upright at 1 and come out the same solid.
#[test]
fn upright_rounded_or_extruded_rounds_the_reached_edge_alike() {
    let (a, b, h, rho, r) = (12.0, 11.0, 9.0, 1.0, 2.0);

    let mut called = Topology::new();
    let block = make_box(&mut called, a, b, h).unwrap();
    let upright = edge_at(&called, block, Point3::new(a, 0.0, h / 2.0));
    let rounded_upright = fillet_cascade_mitered(&mut called, block, &[upright], rho)
        .unwrap()
        .solid;
    let front = edge_at(&called, rounded_upright, Point3::new(0.4 * a, 0.0, h));
    let from_call = fillet_cascade_mitered(&mut called, rounded_upright, &[front], r)
        .unwrap()
        .solid;

    let mut extruded = Topology::new();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let corners = [
        at(0.0, 0.0),
        at(a - rho, 0.0),
        at(a, rho),
        at(a, b),
        at(0.0, b),
    ];
    let vertices: Vec<_> = corners
        .iter()
        .map(|&p| extruded.add_vertex(Vertex::new(p, 1e-7)))
        .collect();
    let arc = Circle3D::with_axes(
        at(a - rho, rho),
        z,
        rho,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let edges: Vec<_> = (0..corners.len())
        .map(|i| {
            let curve = if i == 1 {
                EdgeCurve::Circle(arc.clone())
            } else {
                EdgeCurve::Line
            };
            let end = vertices[(i + 1) % vertices.len()];
            extruded.add_edge(Edge::new(vertices[i], end, curve))
        })
        .collect();
    let outline = Wire::new(
        edges.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
        true,
    )
    .unwrap();
    let outline = extruded.add_wire(outline);
    let base = extruded.add_face(Face::new(
        outline,
        vec![],
        FaceSurface::Plane { normal: z, d: 0.0 },
    ));
    let prism = extrude_preserving_curves(&mut extruded, base, z, h).unwrap();
    let front = edge_at(&extruded, prism, Point3::new(0.4 * a, 0.0, h));
    let from_outline = fillet_cascade_mitered(&mut extruded, prism, &[front], r)
        .unwrap()
        .solid;

    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let depth = |radius: f64| radius * (1.0 - std::f64::consts::FRAC_1_SQRT_2);
    let mut volumes = Vec::new();
    for (topo, solid, label) in [
        (&called, from_call, "upright rounded by a fillet call"),
        (&extruded, from_outline, "upright extruded"),
    ] {
        assert_sound(topo, solid, label);
        assert_one_round(topo, solid, x, Point3::new(0.0, r, h - r), r, label);
        assert_one_round(topo, solid, y, Point3::new(a - r, 0.0, h - r), r, label);
        assert_one_round(topo, solid, z, Point3::new(a - rho, rho, 0.0), rho, label);
        // On the right top edge's diagonal, either side of the r arc: air
        // between the arc and the sharp corner (0.9 of the arc's depth),
        // material past the arc (1.1 of it).
        for (inset, expected) in [
            (0.9 * depth(r), PointClassification::Outside),
            (1.1 * depth(r), PointClassification::Inside),
        ] {
            let probe = Point3::new(a - inset, b / 2.0, h - inset);
            assert_eq!(
                classify_point(topo, solid, probe, 1e-3, 1e-7).unwrap(),
                expected,
                "{label}: probe {probe:?}"
            );
        }
        volumes.push(solid_volume(topo, solid, 1e-3).unwrap());
    }
    assert!(
        (volumes[0] - volumes[1]).abs() <= 1e-9 * volumes[0],
        "volumes {volumes:?}"
    );
}
