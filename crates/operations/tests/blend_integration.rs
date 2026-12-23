// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! End-to-end integration tests for the validated fillet and chamfer APIs.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_operations::blend_ops::{chamfer_distance_angle, chamfer_v2, fillet_v2};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone, make_cylinder};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};

const BOX_VOLUME: f64 = 1000.0; // 10 x 10 x 10

/// Create a 10x10x10 box and fillet a single edge.
#[test]
fn fillet_box_single_edge() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();

    let edges = solid_edges(&topo, solid).unwrap();
    assert!(!edges.is_empty(), "box must have edges");

    let result = fillet_v2(&mut topo, solid, &edges[..1], 1.0).unwrap();

    let faces = solid_faces(&topo, result.solid).unwrap();
    assert!(
        faces.len() > 6,
        "filleted box should have more than 6 faces"
    );
    assert!(
        !result.succeeded.is_empty(),
        "at least one edge should succeed"
    );

    let vol = solid_volume(&topo, result.solid, 0.01).unwrap();
    assert!(
        (vol - BOX_VOLUME).abs() > 0.01,
        "filleted volume {vol} should differ from original {BOX_VOLUME}"
    );
}

/// Fillet 4 edges of a box (e.g. the first 4 found).
#[test]
fn fillet_box_multiple_edges() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();

    let edges = solid_edges(&topo, solid).unwrap();
    let n = edges.len().min(4);
    let target = &edges[..n];

    let result = fillet_v2(&mut topo, solid, target, 0.5).unwrap();
    assert!(
        !result.succeeded.is_empty(),
        "at least some edges should succeed"
    );

    let vol = solid_volume(&topo, result.solid, 0.01).unwrap();
    assert!(
        (vol - BOX_VOLUME).abs() > 0.01,
        "filleted volume {vol} should differ from original {BOX_VOLUME}"
    );
}

/// Symmetric chamfer on a single edge.
#[test]
fn chamfer_box_symmetric() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();

    let edges = solid_edges(&topo, solid).unwrap();
    let result = chamfer_v2(&mut topo, solid, &edges[..1], 1.0, 1.0).unwrap();

    let faces = solid_faces(&topo, result.solid).unwrap();
    assert!(
        faces.len() > 6,
        "chamfered box should have more than 6 faces"
    );

    let vol = solid_volume(&topo, result.solid, 0.01).unwrap();
    assert!(
        (vol - BOX_VOLUME).abs() > 0.01,
        "chamfered volume {vol} should differ from original {BOX_VOLUME}"
    );
}

/// Distance-angle chamfer on a single edge.
#[test]
fn chamfer_box_distance_angle() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();

    let edges = solid_edges(&topo, solid).unwrap();
    let result = chamfer_distance_angle(
        &mut topo,
        solid,
        &edges[..1],
        1.0,
        std::f64::consts::FRAC_PI_4,
    )
    .unwrap();

    assert!(
        !result.succeeded.is_empty(),
        "distance-angle chamfer should succeed on at least one edge"
    );
}

#[test]
fn fillet_zero_radius_error() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let edges = solid_edges(&topo, solid).unwrap();
    assert!(fillet_v2(&mut topo, solid, &edges[..1], 0.0).is_err());
}

#[test]
fn chamfer_zero_distance_error() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let edges = solid_edges(&topo, solid).unwrap();
    assert!(chamfer_v2(&mut topo, solid, &edges[..1], 0.0, 1.0).is_err());
}

#[test]
fn fillet_empty_edges_error() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    assert!(fillet_v2(&mut topo, solid, &[], 1.0).is_err());
}

fn bottom_circle_edge(topo: &Topology, solid: remus_topology::solid::SolidId) -> EdgeId {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&edge_id| {
            let edge = topo.edge(edge_id).unwrap();
            matches!(edge.curve(), EdgeCurve::Circle(_))
                && topo.vertex(edge.start()).unwrap().point().z().abs() < 1e-9
        })
        .expect("primitive must have a bottom circle edge")
}

/// Strict validation for a closed-rim chamfer.
///
/// `expected_cones` counts every conical face in the result, not just the band:
/// a chamfered cylinder has one (the band), a chamfered cone has two (its own
/// wall plus the band).
fn assert_valid_closed_chamfer(
    topo: &Topology,
    result: &remus_blend::BlendResult,
    expected_cones: usize,
) {
    assert!(!result.is_partial);
    assert_eq!(result.succeeded.len(), 1);
    assert!(result.failed.is_empty());

    let report = remus_check::validate::validate_solid(
        topo,
        result.solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .unwrap();
    assert!(report.is_valid(), "{:#?}", report.issues);

    let cone_count = solid_faces(topo, result.solid)
        .unwrap()
        .into_iter()
        .filter(|&face_id| {
            matches!(
                topo.face(face_id).unwrap().surface(),
                remus_topology::face::FaceSurface::Cone(_)
            )
        })
        .count();
    assert_eq!(
        cone_count, expected_cones,
        "closed-rim chamfer must add one exact conical band (not a NURBS approximation)"
    );
}

fn assert_valid_closed_fillet(topo: &Topology, result: &remus_blend::BlendResult) {
    assert!(!result.is_partial);
    assert_eq!(result.succeeded.len(), 1);
    assert!(result.failed.is_empty());

    let report = remus_check::validate::validate_solid(
        topo,
        result.solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .unwrap();
    assert!(report.is_valid(), "{:#?}", report.issues);

    let torus_count = solid_faces(topo, result.solid)
        .unwrap()
        .into_iter()
        .filter(|&face_id| {
            matches!(
                topo.face(face_id).unwrap().surface(),
                remus_topology::face::FaceSurface::Torus(_)
            )
        })
        .count();
    assert_eq!(torus_count, 1, "closed-rim fillet must add one torus band");
}

/// Closed circular fillets use the exact analytic rim assembler and must pass
/// the same strict solid validation as planar production fillets.
#[test]
fn fillet_cylinder_closed_rim_is_valid() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 2.0, 4.0).unwrap();
    let rim = bottom_circle_edge(&topo, solid);
    let result = fillet_v2(&mut topo, solid, &[rim], 0.3).unwrap();
    assert_valid_closed_fillet(&topo, &result);
}

#[test]
fn fillet_cone_closed_rim_is_valid() {
    let mut topo = Topology::new();
    let solid = make_cone(&mut topo, 3.0, 1.0, 4.0).unwrap();
    let rim = bottom_circle_edge(&topo, solid);
    let result = fillet_v2(&mut topo, solid, &[rim], 0.3).unwrap();
    assert_valid_closed_fillet(&topo, &result);
}

/// Closed circular chamfers use the rim assembler ported from the fillet
/// builder and must pass the same strict validation as the fillet pair above.
///
/// These two previously asserted the opposite — that a closed-edge chamfer
/// must fail closed with "closed-edge ... invalid solid" — which pinned the
/// `reject_closed_edges` guard that stood in for the missing assembly. The
/// guard is gone now that `chamfer_builder` can build the annular case, so the
/// tests assert the real postcondition instead of the placeholder refusal.
#[test]
fn chamfer_cylinder_closed_rim_is_valid() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 2.0, 4.0).unwrap();
    let rim = bottom_circle_edge(&topo, solid);
    let result = chamfer_v2(&mut topo, solid, &[rim], 0.4, 0.4).unwrap();
    assert_valid_closed_chamfer(&topo, &result, 1);
}

#[test]
fn chamfer_cone_closed_rim_is_valid() {
    let mut topo = Topology::new();
    let solid = make_cone(&mut topo, 3.0, 1.0, 4.0).unwrap();
    let rim = bottom_circle_edge(&topo, solid);
    let result = chamfer_v2(&mut topo, solid, &[rim], 0.4, 0.4).unwrap();
    assert_valid_closed_chamfer(&topo, &result, 2);
}

// ── Seed-selection handling ────────────────────────────────────
//
// Selections reaching `filletV2`/`chamferV2` from JS are commonly built from
// face adjacency (every shared edge named once per face) and commonly cover
// the whole part ("fillet all edges" on a baseplate or heat sink). Neither
// shape of input may be refused: repeats are collapsed, and the only ceiling
// on a selection is the solid's own edge count.

/// Boxes on a grid, fused into one body: a cheap stand-in for the many-edged
/// parts that "fillet all edges" is used on.
fn box_grid(topo: &mut Topology, nx: usize, ny: usize) -> remus_topology::solid::SolidId {
    let mut solids = Vec::with_capacity(nx * ny);
    for i in 0..nx {
        for j in 0..ny {
            let s = make_box(topo, 4.0, 4.0, 4.0).unwrap();
            #[allow(clippy::cast_precision_loss)]
            let step = (i as f64 * 10.0, j as f64 * 10.0);
            remus_operations::transform::transform_solid(
                topo,
                s,
                &remus_math::mat::Mat4::translation(step.0, step.1, 0.0),
            )
            .unwrap();
            solids.push(s);
        }
    }
    let compound = topo.add_compound(remus_topology::compound::Compound::new(solids));
    remus_operations::compound_ops::fuse_all(topo, compound).unwrap()
}

/// A duplicated seed says nothing new about the geometry, so it must be
/// collapsed rather than refused — and must produce exactly the result the
/// de-duplicated selection produces.
#[test]
fn fillet_duplicate_seed_edges_match_deduplicated_selection() {
    let measure = |selection: fn(&[EdgeId]) -> Vec<EdgeId>| {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let edges = solid_edges(&topo, solid).unwrap();
        let result = fillet_v2(&mut topo, solid, &selection(&edges), 1.0).unwrap();
        let faces = solid_faces(&topo, result.solid).unwrap().len();
        let volume = solid_volume(&topo, result.solid, 0.01).unwrap();
        (faces, volume, result.succeeded.len())
    };

    let (unique_faces, unique_volume, unique_seeds) = measure(|e| vec![e[0], e[1]]);
    let (dup_faces, dup_volume, dup_seeds) = measure(|e| vec![e[0], e[1], e[0], e[1], e[1]]);

    // The fillet must actually have happened, not silently no-opped.
    assert!(
        unique_faces > 6,
        "fillet must add faces, got {unique_faces}"
    );
    assert!(
        unique_volume < BOX_VOLUME,
        "convex fillet must remove material: {unique_volume} vs {BOX_VOLUME}"
    );

    assert_eq!(dup_faces, unique_faces);
    assert!(
        (dup_volume - unique_volume).abs() < 1e-9,
        "duplicated selection changed the result: {dup_volume} vs {unique_volume}"
    );
    assert_eq!(
        dup_seeds, unique_seeds,
        "duplicates must not be reported twice"
    );
}

/// Duplicated chamfer seeds used to bevel the same edge twice and land a
/// non-manifold shell; they are collapsed for the same reason fillet's are.
#[test]
fn chamfer_duplicate_seed_edges_match_deduplicated_selection() {
    let measure = |selection: fn(&[EdgeId]) -> Vec<EdgeId>| {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let edges = solid_edges(&topo, solid).unwrap();
        let result = chamfer_v2(&mut topo, solid, &selection(&edges), 1.0, 1.0).unwrap();
        let volume = solid_volume(&topo, result.solid, 0.01).unwrap();
        (solid_faces(&topo, result.solid).unwrap().len(), volume)
    };

    let (unique_faces, unique_volume) = measure(|e| vec![e[0], e[1]]);
    let (dup_faces, dup_volume) = measure(|e| vec![e[0], e[1], e[0], e[1]]);

    assert!(unique_faces > 6, "chamfer must add faces");
    assert!(
        unique_volume < BOX_VOLUME,
        "chamfer must remove material: {unique_volume} vs {BOX_VOLUME}"
    );
    assert_eq!(dup_faces, unique_faces);
    assert!(
        (dup_volume - unique_volume).abs() < 1e-9,
        "duplicated selection changed the result: {dup_volume} vs {unique_volume}"
    );
}

/// "Fillet every edge" of a many-edged part. The selection here is 300 edges,
/// well past the 256-seed ceiling this path used to impose, and the ceiling is
/// what the assertions below are about: the blend itself must still land a
/// body with more faces and less material than it started with.
#[test]
fn fillet_all_edges_of_a_many_edged_part() {
    let mut topo = Topology::new();
    let solid = box_grid(&mut topo, 5, 5);

    let edges = solid_edges(&topo, solid).unwrap();
    assert!(
        edges.len() > 256,
        "fixture must exceed the old cap, got {} edges",
        edges.len()
    );
    let faces_before = solid_faces(&topo, solid).unwrap().len();
    let volume_before = solid_volume(&topo, solid, 0.05).unwrap();

    let result = fillet_v2(&mut topo, solid, &edges, 0.4).unwrap();

    assert_eq!(result.succeeded.len(), edges.len());
    let faces_after = solid_faces(&topo, result.solid).unwrap().len();
    let volume_after = solid_volume(&topo, result.solid, 0.05).unwrap();
    assert!(
        faces_after > faces_before,
        "fillet must add faces: {faces_before} -> {faces_after}"
    );
    assert!(
        volume_after < volume_before,
        "convex fillet must remove material: {volume_before} -> {volume_after}"
    );
}

/// A bicubic graph reproducing z = 5 + x/10 + y/20. The exact boolean
/// exposes that plane as the mouth of a pocket or the foot of a boss.
fn sloped_corner(pocket: bool, x: f64, y: f64, radius: f64, round: bool) {
    check_sloped_corner(pocket, x, y, radius, round, false);
}

fn check_sloped_corner(pocket: bool, x: f64, y: f64, radius: f64, round: bool, split: bool) {
    use remus_math::context::{FallbackPolicy, OperationContext};
    use remus_math::mat::Mat4;
    use remus_math::vec::Point3;
    use remus_operations::blend_ops::fillet_cascade;
    use remus_operations::boolean::{BooleanOp, boolean_with_context};
    use remus_operations::measure::{mass_properties, solid_area_with_ruled_walls};
    use remus_operations::primitives::make_height_field;
    use remus_operations::transform::transform_solid;
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, SQRT_2};

    fn edge_joins(topo: &Topology, id: EdgeId, a: Point3, b: Point3) -> bool {
        let edge = topo.edge(id).unwrap();
        let p = topo.vertex(edge.start()).unwrap().point();
        let q = topo.vertex(edge.end()).unwrap().point();
        (p - a).length() + (q - b).length() < 1e-8 || (p - b).length() + (q - a).length() < 1e-8
    }
    let mut topo = Topology::new();
    let knots = [0., 0., 0., 0., 1., 1., 1., 1.];
    let heights: Vec<Vec<_>> = (0..4)
        .map(|i| {
            (0..4)
                .map(|j| 5. + 2. * f64::from(i) / 3. + f64::from(j) / 3.)
                .collect()
        })
        .collect();
    let base = make_height_field(&mut topo, [20., 20.], &knots, &knots, &heights).unwrap();
    let y0 = if y <= 4. { 0. } else { 8. };
    let (op, z, height, sign) = if pocket {
        (BooleanOp::Cut, 2., 18., -1.)
    } else {
        (BooleanOp::Fuse, 1., 14., 1.)
    };
    let tool = make_box(&mut topo, 4., 4., height).unwrap();
    transform_solid(&mut topo, tool, &Mat4::translation(8., y0, z)).unwrap();
    let solid = boolean_with_context(
        &mut topo,
        op,
        base,
        tool,
        &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
    )
    .unwrap()
    .solid;
    let roof = |u: f64, v: f64| 5. + u / 10. + v / 20.;
    let cap = if pocket { z } else { z + height };
    let corner = Point3::new(x, y, cap);
    let foot = Point3::new(x, y, roof(x, y));
    let id = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&e| edge_joins(&topo, e, corner, foot))
        .unwrap();
    if split {
        let other = Point3::new(x - 4., y, roof(x - 4., y));
        let edge = solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&edge| edge_joins(&topo, edge, foot, other))
            .unwrap();
        split_foot(&mut topo, solid, edge, foot + (other - foot) * 0.125);
    }
    let result = if round {
        fillet_cascade(&mut topo, solid, &[id], radius)
    } else {
        chamfer_v2(&mut topo, solid, &[id], radius, radius)
    }
    .unwrap();
    assert_eq!(result.succeeded, [id]);
    let out = result.solid;
    let sx = (10. - x).signum();
    let sy = (y0 + 2. - y).signum();
    let u = x + sx * radius;
    let v = y + sy * radius;
    let a = Point3::new(u, y, roof(u, y));
    let b = Point3::new(x, v, roof(x, v));
    let section = solid_edges(&topo, out)
        .unwrap()
        .into_iter()
        .find(|&e| edge_joins(&topo, e, a, b))
        .unwrap();
    let section = topo.edge(section).unwrap();
    if round {
        let EdgeCurve::Ellipse(ellipse) = section.curve() else {
            panic!("expected elliptic end")
        };
        let (lo, hi) = section.trim().unwrap();
        let mid = ellipse.evaluate(f64::midpoint(lo, hi));
        assert!((mid.z() - roof(mid.x(), mid.y())).abs() < 1e-9);
        assert!(((mid.x() - u).hypot(mid.y() - v) - radius).abs() < 1e-9);
    } else {
        assert!(matches!(section.curve(), EdgeCurve::Line));
    }

    // Integrate the linear wall height over the removed footprint: a
    // right triangle or a square minus a quarter disk. The first moments
    // about the two sides are equal. Integrate along the new band as well.
    let h = sign * (cap - roof(x, y));
    let slope = -sign * (sx / 10. + sy / 20.);
    let r = radius;
    let (area, moment, band) = if round {
        (
            r * r * (1. - FRAC_PI_4),
            r.powi(3) * (5. / 6. - FRAC_PI_4),
            r * (FRAC_PI_2 * h + slope * r * (FRAC_PI_2 - 1.)),
        )
    } else {
        (
            r * r / 2.,
            r.powi(3) / 6.,
            SQRT_2 * r * (h + slope * r / 2.),
        )
    };
    let mean = sign * (cap - roof(10., y0 + 2.));
    let volume = 2600. + sign * (16. * mean - h * area - slope * moment);
    let walls = 16. * mean - 2. * r * h - slope * r * r / 2. + band;
    // Base, four slab walls, exposed roof, horizontal cap and the blended walls.
    let surface = 400. + 520. + (400. - 16. + area) * 1.0125_f64.sqrt() + 16. - area + walls;
    let actual = mass_properties(&topo, out).unwrap().mass;
    assert!(
        (actual - volume).abs() < 1e-8,
        "volume {actual} vs {volume}"
    );
    let actual = solid_area_with_ruled_walls(&topo, out, 1e-4).unwrap();
    assert!(
        (actual - surface).abs() < 1e-8,
        "area {actual} vs {surface}"
    );
}

#[test]
fn chamfer_follows_inclined_boss_foot_and_pocket_mouth() {
    sloped_corner(false, 12., 8., 1.25, false);
    sloped_corner(false, 12., 12., 1., false);
    sloped_corner(false, 12., 0., 1., false);
    sloped_corner(true, 12., 12., 1., false);
}

#[test]
fn fillet_follows_inclined_boss_foot_and_pocket_mouth() {
    sloped_corner(false, 12., 12., 1., true);
    sloped_corner(false, 8., 4., 0.8, true);
    sloped_corner(false, 8., 8., 1., true);
    sloped_corner(true, 12., 12., 1., true);
}

fn split_foot(
    topo: &mut Topology,
    solid: remus_topology::solid::SolidId,
    edge: EdgeId,
    point: remus_math::vec::Point3,
) {
    use remus_topology::{
        edge::Edge,
        vertex::Vertex,
        wire::{OrientedEdge, Wire},
    };
    let data = topo.edge(edge).unwrap();
    let (start, end) = (data.start(), data.end());
    let middle = topo.add_vertex(Vertex::new(point, 1e-7));
    let left = topo.add_edge(Edge::new(start, middle, EdgeCurve::Line));
    let right = topo.add_edge(Edge::new(middle, end, EdgeCurve::Line));
    let mut uses = 0;
    for face in solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        let mut ids = vec![data.outer_wire()];
        ids.extend_from_slice(data.inner_wires());
        let mut changed = false;
        for id in &mut ids {
            let mut edges = topo.wire(*id).unwrap().edges().to_vec();
            if let Some(i) = edges.iter().position(|oe| oe.edge() == edge) {
                let forward = edges[i].is_forward();
                let pair = if forward {
                    [left, right]
                } else {
                    [right, left]
                };
                edges.splice(i..=i, pair.map(|e| OrientedEdge::new(e, forward)));
                *id = topo.add_wire(Wire::new(edges, true).unwrap());
                changed = true;
                uses += 1;
            }
        }
        if changed {
            topo.set_face_boundary_wires(face, ids[0], ids[1..].to_vec())
                .unwrap();
        }
    }
    assert_eq!(uses, 2);
}

#[test]
fn inclined_contact_beyond_a_collinear_split() {
    check_sloped_corner(false, 12., 12., 1., false, true);
}

/// Concave eave chamfers between a house wall and a roof's underside. The
/// expected bodies are read from exact plane intersections and the
/// divergence theorem, independent of the kernel.
mod eave {
    use remus_math::context::{FallbackPolicy, OperationContext};
    use remus_math::mat::Mat4;
    use remus_math::vec::Point3;
    use remus_operations::blend_ops::chamfer_v2;
    use remus_operations::boolean::{BooleanOp, boolean_with_context};
    use remus_operations::classify::{PointClassification, classify_point};
    use remus_operations::measure::{mass_properties, solid_area_with_ruled_walls};
    use remus_operations::primitives::make_box;
    use remus_operations::transform::transform_solid;
    use remus_topology::Topology;
    use remus_topology::edge::EdgeId;
    use remus_topology::explorer::{solid_edges, solid_faces};
    use remus_topology::solid::SolidId;

    type V = [f64; 3];

    fn add(a: V, b: V) -> V {
        [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
    }
    fn sub(a: V, b: V) -> V {
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    }
    fn mul(a: V, k: f64) -> V {
        [a[0] * k, a[1] * k, a[2] * k]
    }
    fn dot(a: V, b: V) -> f64 {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }
    fn cross(a: V, b: V) -> V {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    }
    fn unit(a: V) -> V {
        mul(a, 1.0 / dot(a, a).sqrt())
    }
    /// The point on three planes `(n, n·x)`, by Cramer's rule.
    fn meet(p: [(V, f64); 3]) -> V {
        let det = dot(p[0].0, cross(p[1].0, p[2].0));
        let sum = add(
            add(
                mul(cross(p[1].0, p[2].0), p[0].1),
                mul(cross(p[2].0, p[0].0), p[1].1),
            ),
            mul(cross(p[0].0, p[1].0), p[2].1),
        );
        mul(sum, 1.0 / det)
    }
    /// A planar polygon's vector area.
    fn vector_area(f: &[V]) -> V {
        (1..f.len() - 1).fold([0.0; 3], |a, k| {
            add(a, mul(cross(sub(f[k], f[0]), sub(f[k + 1], f[0])), 0.5))
        })
    }
    fn area(f: &[V]) -> f64 {
        dot(vector_area(f), vector_area(f)).sqrt()
    }
    /// A closed polyhedron's volume from its faces, all wound one way.
    fn volume(faces: &[Vec<V>]) -> f64 {
        faces
            .iter()
            .map(|f| dot(f[0], vector_area(f)) / 3.0)
            .sum::<f64>()
            .abs()
    }
    fn point(a: V) -> Point3 {
        Point3::new(a[0], a[1], a[2])
    }

    /// How the chamfer's chip is expected to end.
    #[derive(Clone, Copy, Debug)]
    pub enum Ends {
        /// On the planes of the two walls either side of the eave, as an
        /// end face continued bounds a chamfer that ends at its vertex.
        Walls,
        /// Square to the eave at its vertices: the fallback for ends the
        /// walls do not qualify.
        Square,
    }

    /// A slab roof, turned `tilt` about the x axis through (0, 0, 3), its
    /// underside meeting a house whose four walls cross z = 3 at `corners`
    /// (clockwise from above) and lean out by `lean`. The eave `eave` is
    /// the concave edge between wall `eave` and the underside.
    pub struct House {
        pub tilt: f64,
        pub corners: [[f64; 2]; 4],
        pub lean: [f64; 4],
        pub eave: usize,
        /// A blind box pocket `[min, max]` cut into the house before the
        /// roof is fused, with the volume it removes and the area it adds.
        pub pocket: Option<([f64; 3], [f64; 3], f64, f64)>,
    }

    struct Body {
        topo: Topology,
        solid: SolidId,
        eave: EdgeId,
        walls: Vec<(V, f64)>,
        /// The ends of the eave.
        span: [V; 2],
        /// The underside's normal, out of the roof.
        az: V,
        volume: f64,
        area: f64,
    }

    fn build(house: &House) -> Body {
        let (s, c) = house.tilt.sin_cos();
        let (ax, ay, az) = ([1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]);
        let pivot = [0.0, 0.0, 3.0];
        let walls: Vec<(V, f64)> = (0..4)
            .map(|i| {
                let (p, q) = (house.corners[i], house.corners[(i + 1) % 4]);
                let e = unit([q[0] - p[0], q[1] - p[1], 0.0]);
                let (sl, cl) = house.lean[i].sin_cos();
                let n = [-e[1] * cl, e[0] * cl, sl];
                (n, dot(n, [p[0], p[1], 3.0]))
            })
            .collect();
        let floor = ([0.0, 0.0, -1.0], 0.0);
        let under = (az, dot(az, pivot));

        let mut topo = Topology::new();
        let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
        let place = |o: V, x: V, y: V, z: V| {
            Mat4([
                [x[0], y[0], z[0], o[0]],
                [x[1], y[1], z[1], o[1]],
                [x[2], y[2], z[2], o[2]],
                [0.0, 0.0, 0.0, 1.0],
            ])
        };
        // The roof: x', y' ∈ [−8, 8], z' ∈ [3, 6] in its own axes.
        let roof = make_box(&mut topo, 16.0, 16.0, 3.0).unwrap();
        let origin = add(pivot, add(mul(ax, -8.0), mul(ay, -8.0)));
        transform_solid(&mut topo, roof, &place(origin, ax, ay, az)).unwrap();
        let mut body = make_box(&mut topo, 60.0, 60.0, 4.5).unwrap();
        transform_solid(&mut topo, body, &Mat4::translation(-30.0, -30.0, 0.0)).unwrap();
        for &(n, k) in &walls {
            let z = mul(n, -1.0);
            let x = unit(cross(z, [0.0, 0.0, 1.0]));
            let y = cross(z, x);
            let o = add(mul(n, k), mul(add(x, y), -30.0));
            let half = make_box(&mut topo, 60.0, 60.0, 60.0).unwrap();
            transform_solid(&mut topo, half, &place(o, x, y, z)).unwrap();
            body = boolean_with_context(&mut topo, BooleanOp::Intersect, body, half, &context)
                .unwrap()
                .solid;
        }
        if let Some((min, max, _, _)) = house.pocket {
            let size = sub(max, min);
            let pocket = make_box(&mut topo, size[0], size[1], size[2]).unwrap();
            transform_solid(
                &mut topo,
                pocket,
                &Mat4::translation(min[0], min[1], min[2]),
            )
            .unwrap();
            body = boolean_with_context(&mut topo, BooleanOp::Cut, body, pocket, &context)
                .unwrap()
                .solid;
        }
        let solid = boolean_with_context(&mut topo, BooleanOp::Fuse, roof, body, &context)
            .unwrap()
            .solid;

        // The house below the underside, and the joined body.
        let bottom: Vec<V> = (0..4)
            .map(|i| meet([walls[(i + 3) % 4], walls[i], floor]))
            .collect();
        let top: Vec<V> = (0..4)
            .map(|i| meet([walls[(i + 3) % 4], walls[i], under]))
            .collect();
        let mut hexahedron = vec![
            vec![bottom[3], bottom[2], bottom[1], bottom[0]],
            vec![top[0], top[1], top[2], top[3]],
        ];
        for i in 0..4 {
            let j = (i + 1) % 4;
            hexahedron.push(vec![bottom[i], bottom[j], top[j], top[i]]);
        }
        let (pocket_volume, pocket_area) = house.pocket.map_or((0.0, 0.0), |p| (p.2, p.3));
        let volume = 768.0 + volume(&hexahedron) - pocket_volume;
        let area = 704.0 - area(&hexahedron[1])
            + area(&hexahedron[0])
            + hexahedron[2..].iter().map(|f| area(f)).sum::<f64>()
            + pocket_area;

        let span = [top[house.eave], top[(house.eave + 1) % 4]];
        let eave = solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&id| joins(&topo, id, span[0], span[1]))
            .expect("the eave");
        Body {
            topo,
            solid,
            eave,
            walls,
            span,
            az,
            volume,
            area,
        }
    }

    fn joins(topo: &Topology, id: EdgeId, a: V, b: V) -> bool {
        let edge = topo.edge(id).unwrap();
        let p = topo.vertex(edge.start()).unwrap().point();
        let q = topo.vertex(edge.end()).unwrap().point();
        let gap = |p: Point3, a: V| (p - point(a)).length();
        gap(p, a) + gap(q, b) < 1e-8 || gap(p, b) + gap(q, a) < 1e-8
    }

    fn has_vertex(topo: &Topology, solid: SolidId, a: V) -> bool {
        solid_edges(topo, solid).unwrap().into_iter().any(|id| {
            let edge = topo.edge(id).unwrap();
            [edge.start(), edge.end()]
                .into_iter()
                .any(|v| (topo.vertex(v).unwrap().point() - point(a)).length() < 1e-8)
        })
    }

    /// The chip the chamfer adds: the eave and the lines `wall` down the
    /// wall and `out` along the underside, square to it, each cut at both
    /// ends by the planes `ends` reads. Its faces, the eave's at the ends
    /// first.
    fn chip(body: &Body, house: &House, wall: f64, out: f64, ends: Ends) -> [Vec<V>; 5] {
        let [start, end] = body.span;
        let u = unit(sub(end, start));
        let n0 = body.walls[house.eave].0;
        let mut down = unit(cross(u, n0));
        if dot(down, body.az) > 0.0 {
            down = mul(down, -1.0);
        }
        let mut along = unit(cross(u, body.az));
        if dot(along, n0) < 0.0 {
            along = mul(along, -1.0);
        }
        let planes = match ends {
            Ends::Walls => [
                body.walls[(house.eave + 3) % 4],
                body.walls[(house.eave + 1) % 4],
            ],
            Ends::Square => [(u, dot(u, start)), (u, dot(u, end))],
        };
        let line = |p: V| planes.map(|(n, k)| add(p, mul(u, (k - dot(n, p)) / dot(n, u))));
        let e = line(start);
        let w = line(add(start, mul(down, wall)));
        let o = line(add(start, mul(along, out)));
        [
            vec![e[0], o[0], w[0]],
            vec![e[1], w[1], o[1]],
            vec![e[0], e[1], o[1], o[0]],
            vec![e[0], w[0], w[1], e[1]],
            vec![w[0], o[0], o[1], w[1]],
        ]
    }

    /// Chamfer the eave by `d` and check the result is the body with the
    /// chip `ends` reads added, whichever support `chamfer_v2` sets each
    /// distance on, with any pocket left open.
    pub fn check(house: &House, d: [f64; 2], ends: Ends) {
        let mut body = build(house);
        let (solid, eave) = (body.solid, body.eave);
        let result = chamfer_v2(&mut body.topo, solid, &[eave], d[0], d[1]).unwrap();
        assert_eq!(result.succeeded, [eave]);
        let out = result.solid;
        let topo = &body.topo;
        assert!(
            remus_operations::validate::validate_solid(topo, out)
                .unwrap()
                .is_valid()
        );
        // The chip whose bevel the result carries.
        let chips: Vec<_> = [(d[0], d[1]), (d[1], d[0])]
            .into_iter()
            .map(|(wall, out)| chip(&body, house, wall, out, ends))
            .filter(|chip| {
                // The bevel's corners: the eave's own ends may be gone,
                // where an end of the chip lies flush with a next wall.
                chip[4].iter().all(|&p| has_vertex(topo, out, p))
            })
            .collect();
        let Some(chip) = chips.first() else {
            panic!("no {ends:?} chip of {d:?} on the result")
        };
        let want_volume = body.volume + volume(chip);
        let want_area = body.area + area(&chip[4]) + area(&chip[0]) + area(&chip[1])
            - area(&chip[2])
            - area(&chip[3]);
        let volume = mass_properties(topo, out).unwrap().mass;
        assert!(
            (volume - want_volume).abs() < 1e-8,
            "volume {volume} vs {want_volume}"
        );
        let area = solid_area_with_ruled_walls(topo, out, 1e-4).unwrap();
        assert!(
            (area - want_area).abs() < 1e-8,
            "area {area} vs {want_area}"
        );
        // A pocket stays open: no cavity, and its middle is air.
        assert!(topo.solid(out).unwrap().inner_shells().is_empty());
        if let Some((min, max, _, _)) = house.pocket {
            let middle = point(mul(add(min, max), 0.5));
            assert_eq!(
                classify_point(topo, out, middle, 0.01, 1e-7).unwrap(),
                PointClassification::Outside
            );
        }
    }

    /// Chamfer the eave by `d` and check it is refused with the body as it
    /// was: same faces, valid, same volume.
    pub fn check_refused(house: &House, d: [f64; 2]) {
        let mut body = build(house);
        let (solid, eave) = (body.solid, body.eave);
        let faces = solid_faces(&body.topo, solid).unwrap();
        let before = mass_properties(&body.topo, solid).unwrap().mass;
        assert!(chamfer_v2(&mut body.topo, solid, &[eave], d[0], d[1]).is_err());
        assert_eq!(solid_faces(&body.topo, solid).unwrap(), faces);
        assert!(
            remus_operations::validate::validate_solid(&body.topo, solid)
                .unwrap()
                .is_valid()
        );
        let after = mass_properties(&body.topo, solid).unwrap().mass;
        assert!((after - before).abs() < 1e-12, "{after} vs {before}");
        assert!(
            (after - body.volume).abs() < 1e-8,
            "{after} vs {}",
            body.volume
        );
    }
}

const RECT: [[f64; 2]; 4] = [[-4.4, -3.0], [-4.4, 3.0], [1.6, 3.0], [1.6, -3.0]];

fn house(tilt: f64, corners: [[f64; 2]; 4], lean: [f64; 4], eave: usize) -> eave::House {
    eave::House {
        tilt: tilt.to_radians(),
        corners,
        lean: lean.map(f64::to_radians),
        eave,
        pocket: None,
    }
}

/// A concave eave between a house wall and a roof's underside, ending on
/// walls that are not square to it (leaning, under a tilted roof, or on a
/// skewed footprint), is chamfered up to those walls' planes on both sides
/// of the house, with equal or unequal setbacks; a square-ended eave keeps
/// its planar bevel.
#[test]
fn chamfer_of_a_concave_eave_ends_on_the_next_walls() {
    use eave::{Ends, check};
    let skew = [[-4.0, -3.0], [-4.6, 3.0], [2.0, 3.4], [1.5, -2.8]];
    for eave in [0, 2] {
        check(&house(0.0, RECT, [0.0; 4], eave), [0.8, 0.8], Ends::Square);
        let leaning = house(5.5, RECT, [4.0, -4.0, 4.0, -4.0], eave);
        check(&leaning, [0.8, 0.8], Ends::Walls);
        check(&leaning, [0.8, 0.5], Ends::Walls);
        let leaning = house(-3.0, RECT, [-4.0, 4.0, -4.0, 4.0], eave);
        check(&leaning, [0.8, 0.8], Ends::Walls);
        check(&leaning, [0.4, 0.9], Ends::Walls);
        check(
            &house(-3.0, skew, [-5.0, 6.0, -3.0, 2.0], eave),
            [0.6, 0.6],
            Ends::Walls,
        );
    }
}

/// An eave 1 long whose walls either side turn away from it at 135°: run
/// on to those walls' planes, a 0.8 chamfer's rail along the underside
/// would cross itself. The chamfer keeps its square ends there, as it
/// did before it ran on to the next walls, and runs on to them where the
/// rails do not cross.
#[test]
fn chamfer_of_a_short_concave_eave_whose_rails_would_cross_ends_square() {
    use eave::{Ends, check};
    let trapezoid = [[-3.5, -1.0], [-0.5, 2.0], [0.5, 2.0], [3.5, -1.0]];
    let flat = house(0.0, trapezoid, [0.0; 4], 1);
    check(&flat, [0.8, 0.8], Ends::Square);
    check(&flat, [0.6, 0.8], Ends::Square);
    check(&flat, [0.4, 0.4], Ends::Walls);
    let tilted = house(2.0, trapezoid, [0.0; 4], 1);
    check(&tilted, [0.8, 0.8], Ends::Square);
}

/// A blind pocket in the eave wall past the eave's end, under a wall that
/// leans out: the chip run on to that wall would cover the pocket's mouth
/// and seal it. The chamfer keeps its square end there, clear of the
/// pocket, which stays open; with the pocket on the far side of the house
/// the eave still runs on to the leaning wall.
#[test]
fn chamfer_of_a_concave_eave_keeps_clear_of_a_pocket_past_its_end() {
    use eave::{Ends, check};
    // Wall 1 (y = 3) leans out 20°, so the eave wall x = −4.4 runs on past
    // y = 3 below the eave: to y = 3 + tan 20° (3 − z).
    let mut leaning = house(0.0, RECT, [0.0, 20.0, 0.0, 0.0], 0);
    let (min, max) = ([-5.4, 3.05, 1.7], [-4.1, 3.25, 2.1]);
    let (wide, high, deep) = (max[1] - min[1], max[2] - min[2], 0.3);
    let pocket = (min, max, wide * high * deep, 2.0 * deep * (wide + high));
    leaning.pocket = Some(pocket);
    check(&leaning, [1.5, 1.5], Ends::Square);
    check(&leaning, [1.2, 1.5], Ends::Square);
    // A chip short of the pocket still runs on to the leaning wall.
    check(&leaning, [0.5, 0.5], Ends::Walls);
    // The same pocket by the far eave of the house is out of the chip's way.
    let mut far = house(0.0, RECT, [0.0, 20.0, 0.0, 0.0], 0);
    far.pocket = Some(([1.3, 3.05, 1.7], [2.6, 3.25, 2.1], pocket.2, pocket.3));
    check(&far, [1.5, 1.5], Ends::Walls);
}

/// A setback longer than the eave's wall is refused with the body as it
/// was, on a house whose next walls lean.
#[test]
fn oversized_concave_eave_chamfer_is_refused_atomically() {
    let leaning = house(0.0, RECT, [0.0, 20.0, 0.0, -10.0], 0);
    eave::check_refused(&leaning, [3.5, 4.0]);
    eave::check_refused(&leaning, [0.8, 9.0]);
}
