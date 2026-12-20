//! Exact perpendicular cylinder intersections.
//!
//! For equal radii and intersecting axes the quadrics factor into planar ellipse branches. The
//! boolean must retain those analytic section curves instead of returning the
//! faceted mesh fallback.

#![allow(clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::make_cylinder;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{edge_to_face_map, solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const HEIGHT: f64 = 20.0;

fn perpendicular_pair(topo: &mut Topology, radius: f64) -> (SolidId, SolidId) {
    let height = HEIGHT;
    let first = make_cylinder(topo, radius, height).expect("first cylinder");
    transform_solid(topo, first, &Mat4::translation(0.0, 0.0, -height / 2.0))
        .expect("centre first cylinder");

    let second = make_cylinder(topo, radius, height).expect("second cylinder");
    transform_solid(topo, second, &Mat4::rotation_y(std::f64::consts::FRAC_PI_2))
        .expect("rotate second cylinder");
    transform_solid(topo, second, &Mat4::translation(-height / 2.0, 0.0, 0.0))
        .expect("centre second cylinder");
    (first, second)
}

fn assert_exact_steinmetz(topo: &Topology, solid: SolidId, radius: f64) {
    let report = validate_solid(topo, solid).expect("validate exact result");
    assert!(
        report.is_valid(),
        "invalid exact result: {:?}",
        report.issues
    );

    let faces = solid_faces(topo, solid).expect("result faces");
    assert_eq!(
        faces.len(),
        6,
        "the exact result is six cylinder patches, got {faces:?}"
    );

    for &face_id in &faces {
        let face = topo.face(face_id).expect("result face");
        assert!(
            matches!(face.surface(), FaceSurface::Cylinder(_)),
            "Steinmetz intersection retained a non-cylinder face: {}",
            face.surface().type_tag()
        );
        let wire = topo.wire(face.outer_wire()).expect("outer wire");
        for oriented in wire.edges() {
            let edge = topo.edge(oriented.edge()).expect("wire edge");
            match edge.curve() {
                EdgeCurve::Ellipse(_) => {}
                EdgeCurve::Line => {}
                other => panic!("unexpected section carrier: {}", other.type_tag()),
            }
        }
    }

    let edges = solid_edges(topo, solid).expect("result edges");
    assert_eq!(
        edges.len(),
        10,
        "eight ellipse arcs plus two cylinder seams"
    );
    let adjacency = edge_to_face_map(topo, solid).expect("edge adjacency");
    assert!(
        adjacency.values().all(|uses| uses.len() == 2),
        "every result edge must have exactly two face uses: {adjacency:?}"
    );

    let mut ellipse_edges = 0_usize;
    for edge_id in edges {
        let edge = topo.edge(edge_id).expect("result edge");
        let EdgeCurve::Ellipse(ellipse) = edge.curve() else {
            continue;
        };
        ellipse_edges += 1;
        let (t0, t1) = edge.strict_domain().expect("ellipse authority");
        assert!(t0.is_finite() && t1.is_finite() && t1 > t0);

        let start = topo.vertex(edge.start()).expect("ellipse start").point();
        let end = topo.vertex(edge.end()).expect("ellipse end").point();
        let scale = radius.max(1.0);
        assert!((ellipse.evaluate(t0) - start).length() <= 1.0e-8 * scale);
        assert!((ellipse.evaluate(t1) - end).length() <= 1.0e-8 * scale);

        let midpoint = ellipse.evaluate(0.5 * (t0 + t1));
        for face_id in adjacency[&edge_id.index()].iter().copied() {
            let surface = topo.face(face_id).expect("adjacent face").surface();
            let (u, v) = surface
                .project_point(midpoint)
                .expect("cylinder projection");
            let on_surface = surface.evaluate(u, v).expect("cylinder evaluation");
            assert!(
                (on_surface - midpoint).length() <= 1.0e-8 * scale,
                "ellipse arc left adjacent cylinder face {face_id:?}"
            );
        }
    }
    assert_eq!(ellipse_edges, 8, "two ellipses split into quarter arcs");

    let exact_volume = 16.0 / 3.0 * radius.powi(3);
    let measured = solid_volume(topo, solid, 0.001).expect("volume");
    let relative_error = (measured - exact_volume).abs() / exact_volume;
    assert!(
        relative_error < 1.0e-4,
        "volume {measured} vs {exact_volume}, relative error {relative_error:.3e}"
    );

    for deflection in [0.05, 0.01, 0.001] {
        let mesh = tessellate_solid(topo, solid, deflection).expect("tessellate");
        assert_eq!(
            boundary_edge_count(&mesh),
            0,
            "open mesh at deflection {deflection}"
        );
        assert_eq!(
            non_manifold_edge_count(&mesh),
            0,
            "non-manifold mesh at deflection {deflection}"
        );
    }
}

#[test]
fn perpendicular_equal_radius_intersect_is_exact_analytic() {
    for radius in [2.0_f64, 3.0, 5.0] {
        let mut topo = Topology::new();
        let (first, second) = perpendicular_pair(&mut topo, radius);
        let result =
            boolean(&mut topo, BooleanOp::Intersect, first, second).expect("Steinmetz intersect");
        assert_exact_steinmetz(&topo, result, radius);
    }
}

#[test]
fn rigidly_transformed_steinmetz_intersect_is_exact_analytic() {
    let radius = 3.0;
    let mut topo = Topology::new();
    let (first, second) = perpendicular_pair(&mut topo, radius);
    let motion =
        Mat4::translation(7.0, -4.0, 11.0) * Mat4::rotation_z(0.61) * Mat4::rotation_x(-0.37);
    transform_solid(&mut topo, first, &motion).expect("move first cylinder");
    transform_solid(&mut topo, second, &motion).expect("move second cylinder");
    let result = boolean(&mut topo, BooleanOp::Intersect, first, second)
        .expect("transformed Steinmetz intersect");
    assert_exact_steinmetz(&topo, result, radius);
}

/// Offsetting the X axis along Y replaces the two crossing ellipses by
/// one tight-turning loop. At each y in [offset - s, r] the common section
/// is a rectangle. Integrate its area with y = r − h + h cos(t) to
/// remove the square-root end singularities.
fn offset_overlap(r: f64, s: f64, offset: f64) -> f64 {
    let h = 0.5 * (r + s - offset);
    let n = 1024;
    let step = std::f64::consts::PI / f64::from(n);
    (0..n)
        .map(|i| {
            let (sin, cos) = ((f64::from(i) + 0.5) * step).sin_cos();
            // Measure each chord by depth from its own rim.
            let chord = |radius: f64, depth: f64| 2.0 * (depth * (2.0 * radius - depth)).sqrt();
            chord(r, h * (1.0 - cos)) * chord(s, h * (1.0 + cos)) * h * sin
        })
        .sum::<f64>()
        * step
}

#[test]
fn offset_equal_cylinders_keep_both_sides_of_the_section() {
    use remus_operations::classify::{PointClassification, classify_points};

    let r = 3.0;
    let offset = 0.001 * r;
    let overlap = offset_overlap(r, r, offset);
    let cylinder = std::f64::consts::PI * r * r * HEIGHT;
    // The grid straddles both walls, well clear of the caps. Exclude
    // boundary points so the two implicit equations decide every side.
    let mut points = Vec::new();
    let mut membership = Vec::new();
    for i in -11..=11 {
        for j in -11..=11 {
            for k in -11..=11 {
                let [x, y, z] = [i, j, k].map(|v| r * f64::from(v) / 10.0);
                let da = x.hypot(y) - r;
                let db = z.hypot(y - offset) - r;
                if da.abs().min(db.abs()) > 1e-6 {
                    points.push(Point3::new(x, y, z));
                    membership.push((da < 0.0, db < 0.0));
                }
            }
        }
    }
    for (op, volume) in [
        (BooleanOp::Intersect, overlap),
        (BooleanOp::Cut, cylinder - overlap),
        (BooleanOp::Fuse, 2.0 * cylinder - overlap),
    ] {
        let mut topo = Topology::new();
        let (a, b) = perpendicular_pair(&mut topo, r);
        transform_solid(&mut topo, b, &Mat4::translation(0.0, offset, 0.0)).expect("offset");
        let solid = boolean(&mut topo, op, a, b).expect("offset crossing");
        let report = validate_solid(&topo, solid).expect("validate");
        assert!(report.is_valid(), "{op:?}: {:?}", report.issues);

        let sides = classify_points(&topo, solid, &points, 1e-4, 1e-7).expect("classify");
        assert_eq!(sides.len(), points.len());
        for ((point, side), &(in_a, in_b)) in points.iter().zip(sides).zip(&membership) {
            let inside = match op {
                BooleanOp::Intersect => in_a && in_b,
                BooleanOp::Cut => in_a && !in_b,
                BooleanOp::Fuse => in_a || in_b,
            };
            let want = if inside {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            assert_eq!(side, want, "{op:?} at {point:?}");
        }
        let props = mass_properties(&topo, solid).expect("properties");
        if op == BooleanOp::Intersect {
            assert!((props.center - Point3::new(0.0, 0.5 * offset, 0.0)).length() < 1e-7 * r);
            // One fitted loop bounds both patches. Check its interior
            // against both walls, independently of the trim polygons.
            let edges = solid_edges(&topo, solid).expect("section edges");
            assert_eq!(edges.len(), 1);
            let edge = topo.edge(edges[0]).expect("section");
            assert!(edge.is_closed());
            let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
                panic!("expected a fitted section");
            };
            let (a, b) = curve.domain();
            for i in 0..=257 {
                let p = curve.evaluate(a + (b - a) * f64::from(i) / 257.0);
                assert!((p.x().hypot(p.y()) - r).abs() < 1e-6);
                assert!((p.z().hypot(p.y() - offset) - r).abs() < 1e-6);
            }
        }
        assert!(
            (props.mass - volume).abs() < 1e-7 * overlap,
            "{op:?}: {} vs {volume}",
            props.mass,
        );
    }
}

/// An oval smaller than a grid step used to leave two disconnected
/// walls in the union and both cuts unchanged. Measure the error against
/// the lens volume, so even the smaller cut must remove material.
#[test]
fn shallow_crossing_keeps_the_lens_in_both_orders() {
    use remus_math::context::{FallbackPolicy, OperationContext};
    use remus_operations::boolean::{BooleanQuality, boolean_with_context};

    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for (r, s, gap, height) in [
        (
            4.235_754_344_029_41,
            4.669_156_996_294_847,
            8.904_615_238_024_729,
            22.676_627_985_179_387,
        ),
        (3.0, 2.0, 5.0 - 2e-5, HEIGHT),
    ] {
        let mut topo = Topology::new();
        let a = make_cylinder(&mut topo, r, height).expect("first cylinder");
        let b = make_cylinder(&mut topo, s, height).expect("second cylinder");
        let start = -height / 2.0;
        transform_solid(
            &mut topo,
            a,
            &Mat4([
                [0.0, 0.0, 1.0, start],
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ]),
        )
        .expect("along X");
        transform_solid(
            &mut topo,
            b,
            &Mat4([
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, start],
                [0.0, -1.0, 0.0, gap],
                [0.0, 0.0, 0.0, 1.0],
            ]),
        )
        .expect("along Y");
        let lens = offset_overlap(r, s, gap);
        let volume = |radius: f64| std::f64::consts::PI * radius * radius * height;
        for (first, second, radius) in [(a, b, r), (b, a, s)] {
            for (op, want) in [
                (BooleanOp::Fuse, volume(r) + volume(s) - lens),
                (BooleanOp::Intersect, lens),
                (BooleanOp::Cut, volume(radius) - lens),
            ] {
                let result = boolean_with_context(&mut topo, op, first, second, &context)
                    .expect("resolved crossing");
                assert_eq!(result.quality, BooleanQuality::Exact);
                let solid = result.solid;
                let report = validate_solid(&topo, solid).expect("validate");
                assert!(report.is_valid(), "{op:?}: {:?}", report.issues);
                let measured = solid_volume(&topo, solid, 1e-8).expect("volume");
                assert!(
                    (measured - want).abs() < 1e-3 * lens,
                    "{op:?}: {measured} vs {want}, lens {lens}"
                );
                let adjacency = edge_to_face_map(&topo, solid).expect("adjacency");
                let mut sections = 0;
                for id in solid_edges(&topo, solid).expect("edges") {
                    let faces = &adjacency[&id.index()];
                    let edge = topo.edge(id).expect("edge");
                    if matches!(edge.curve(), EdgeCurve::NurbsCurve(_)) {
                        assert!(edge.is_closed());
                        assert_eq!(faces.len(), 2);
                        assert_ne!(faces[0], faces[1]);
                        sections += 1;
                    }
                }
                assert_eq!(sections, 1);
            }
        }
    }
}
