//! A round post sharing all or part of a pocket wall. Only its buried
//! length intersects the stock. The rest survives the reverse cut.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::extrude::extrude_preserving_curves;
use remus_operations::measure::{mass_properties, solid_area_with_ruled_walls};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

fn run(t: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId, touching: bool) -> SolidId {
    let ctx = OperationContext::new()
        .with_fallback(FallbackPolicy::ExactOnly)
        .with_touching_results(touching);
    let out = boolean_with_context(t, op, a, b, &ctx).unwrap();
    assert!(matches!(out.quality, BooleanQuality::Exact));
    if !t.is_empty_solid(out.solid) {
        assert!(validate_solid(t, out.solid).unwrap().is_valid());
    }
    out.solid
}

// A flat bottom at 2, rim at 10 and either a complete cylindrical
// wall or four quarter cylinders joined by tangent flats.
fn stock(t: &mut Topology, k: f64, full: bool) -> SolidId {
    let block = make_box(t, 24. * k, 18. * k, 10. * k).unwrap();
    let z = Vec3::new(0., 0., 1.);
    let tool = if full {
        let c = make_cylinder(t, 3. * k, 12. * k).unwrap();
        transform_solid(t, c, &Mat4::translation(5. * k, 5. * k, 2. * k)).unwrap();
        c
    } else {
        let arcs = [
            (5., 5., PI),
            (19., 5., -FRAC_PI_2),
            (19., 13., 0.),
            (5., 13., FRAC_PI_2),
        ]
        .map(|(x, y, start)| {
            let c = Circle3D::new_with_ref(
                Point3::new(x * k, y * k, 2. * k),
                z,
                3. * k,
                Vec3::new(1., 0., 0.),
            )
            .unwrap();
            let ends = [start, start + FRAC_PI_2];
            let [a, b] = ends.map(|u| t.add_vertex(Vertex::new(c.evaluate(u), 1e-7)));
            let mut e = Edge::new(a, b, EdgeCurve::Circle(c));
            e.set_trim(Some((ends[0], ends[1])));
            (a, t.add_edge(e), b)
        });
        let mut edges = Vec::new();
        for (i, &(_, arc, end)) in arcs.iter().enumerate() {
            edges.push(OrientedEdge::new(arc, true));
            let line = t.add_edge(Edge::new(end, arcs[(i + 1) % 4].0, EdgeCurve::Line));
            edges.push(OrientedEdge::new(line, true));
        }
        let w = t.add_wire(Wire::new(edges, true).unwrap());
        let f = t.add_face(Face::new(
            w,
            vec![],
            FaceSurface::Plane {
                normal: z,
                d: 2. * k,
            },
        ));
        extrude_preserving_curves(t, f, z, 12. * k).unwrap()
    };
    run(t, BooleanOp::Cut, block, tool, false)
}

fn check(t: &Topology, result: SolidId, r: f64, h: f64, center: Point3) {
    if h == 0. {
        assert!(t.is_empty_solid(result));
        return;
    }
    let p = mass_properties(t, result).unwrap();
    let area = solid_area_with_ruled_walls(t, result, 0.01).unwrap();
    assert!((p.mass / (PI * r * r * h) - 1.).abs() < 1e-8, "{p:?}");
    assert!((area / (TAU * r * (r + h)) - 1.).abs() < 1e-8, "{area}");
    assert!((p.center - center).length() < 1e-7 * r, "{p:?}");
}

fn exercise(k: f64, full: bool, deep: f64, top: f64, angle: f64, place: Mat4) {
    let mut t = Topology::new();
    let a = stock(&mut t, k, full);
    let b = make_cylinder(&mut t, 3. * k, (top - 2. + deep) * k).unwrap();
    transform_solid(
        &mut t,
        b,
        &(Mat4::translation(5. * k, 5. * k, (2. - deep) * k) * Mat4::rotation_z(angle)),
    )
    .unwrap();
    for id in [a, b] {
        transform_solid(&mut t, id, &place).unwrap();
    }
    let at = |z| place.mul_point(Point3::new(5. * k, 5. * k, z * k));
    for touching in [true, false] {
        let left = run(&mut t, BooleanOp::Cut, b, a, touching);
        check(&t, left, 3. * k, (top - 2.) * k, at(top.midpoint(2.)));
        for (x, y) in [(a, b), (b, a)] {
            let common = run(&mut t, BooleanOp::Intersect, x, y, touching);
            check(&t, common, 3. * k, deep * k, at(2. - deep / 2.));
        }
        if deep == 0. {
            let unchanged = run(&mut t, BooleanOp::Cut, a, b, touching);
            let v = |s| mass_properties(&t, s).unwrap().mass;
            assert!((v(unchanged) / v(a) - 1.).abs() < 1e-9);
        }
    }
}

#[test]
fn flush_post() {
    exercise(1., false, 0., 10., 0., Mat4::identity());
}
#[test]
fn buried_post() {
    exercise(1., false, 1., 10., 0., Mat4::identity());
}
#[test]
fn placed_posts() {
    for full in [false, true] {
        for (k, top) in [(0.1, 7.), (10., 12.)] {
            exercise(
                k,
                full,
                0.75,
                top,
                0.71,
                Mat4::translation(27., -30., 9.) * Mat4::rotation_y(0.53),
            );
        }
    }
}

// Below the corner centre the extra overlap is half the difference
// between two equal discs. Above it the straight wall takes half a
// circular segment. A full bore instead takes the entire disc difference.
fn extra_overlap(shift: f64, full: bool) -> f64 {
    let d = shift.abs();
    let crescent = 18. * (d / 6.).asin() + d * (36. - d * d).sqrt() / 2.;
    if full {
        crescent
    } else if shift < 0. {
        let segment = 9. * (1. - d / 3.).acos() - (3. - d) * (d * (6. - d)).sqrt();
        crescent.midpoint(segment)
    } else {
        0.
    }
}

#[test]
fn shifts_across_the_wall_keep_resolved_answers() {
    use BooleanOp::{Cut, Fuse, Intersect};
    let mut t = Topology::new();
    for (full, dx, dy) in [
        (false, 1e-6, 1e-6), // clear, just inside both tangent planes
        (false, 0.1, 0.),    // tangent to one flat
        (false, -0.1, 0.),   // cuts the arc and one flat
        (true, 0., 0.),      // circular plug
        (true, -0.1, 0.),    // penetrates the circular wall
    ] {
        let a = stock(&mut t, 1., full);
        let b = make_cylinder(&mut t, 3., 9.).unwrap();
        transform_solid(&mut t, b, &Mat4::translation(5. + dx, 5. + dy, 1.)).unwrap();
        let stock_volume = mass_properties(&t, a).unwrap().mass;
        let common = 9. * PI + 8. * extra_overlap(dx, full);
        for (x, y) in [(a, b), (b, a)] {
            let v = if x == a { stock_volume } else { 81. * PI };
            for (op, want) in [
                (Intersect, common),
                (Cut, v - common),
                (Fuse, stock_volume + 81. * PI - common),
            ] {
                let result = run(&mut t, op, x, y, true);
                let got = mass_properties(&t, result).unwrap().mass;
                assert!(
                    (got - want).abs() < 1e-7,
                    "{full} {dx} {op:?}: {got} vs {want}"
                );
            }
            if !full && dx > 0. && dy == 0. {
                // The union touches itself along the tangent line.
                let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
                assert!(matches!(
                    boolean_with_context(&mut t, Fuse, x, y, &ctx),
                    Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. })
                ));
            }
        }
    }
}

#[test]
fn barely_penetrating_post_is_never_snapped_to_a_plug() {
    let mut t = Topology::new();
    for full in [false, true] {
        let a = stock(&mut t, 1., full);
        let dx = -1e-6;
        let b = make_cylinder(&mut t, 3., 9.).unwrap();
        transform_solid(&mut t, b, &Mat4::translation(5. + dx, 5., 1.)).unwrap();
        let common = 9. * PI + 8. * extra_overlap(dx, full);
        for touching in [false, true] {
            let ctx = OperationContext::new()
                .with_fallback(FallbackPolicy::ExactOnly)
                .with_touching_results(touching);
            for (op, x, y, want) in [
                (BooleanOp::Intersect, a, b, common),
                (BooleanOp::Intersect, b, a, common),
                (BooleanOp::Cut, b, a, 81. * PI - common),
            ] {
                match boolean_with_context(&mut t, op, x, y, &ctx) {
                    Ok(out) => {
                        assert!(matches!(out.quality, BooleanQuality::Exact));
                        assert!(validate_solid(&t, out.solid).unwrap().is_valid());
                        assert!((mass_properties(&t, out.solid).unwrap().mass - want).abs() < 1e-7);
                    }
                    Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. }) => {}
                    Err(other) => panic!("{other}"),
                }
            }
        }
    }
}

#[test]
fn cylinder_ending_in_the_floor_is_completely_removed() {
    let mut t = Topology::new();
    let a = stock(&mut t, 1., false);
    let b = make_cylinder(&mut t, 3., 1.).unwrap();
    transform_solid(&mut t, b, &Mat4::translation(5., 5., 1.)).unwrap();
    assert!(matches!(
        remus_operations::boolean::boolean(&mut t, BooleanOp::Cut, b, a),
        Err(remus_operations::OperationsError::EmptyResult { .. })
    ));
    for (x, y) in [(a, b), (b, a)] {
        let whole = run(&mut t, BooleanOp::Intersect, x, y, false);
        check(&t, whole, 3., 1., Point3::new(5., 5., 1.5));
        let union = run(&mut t, BooleanOp::Fuse, x, y, false);
        let v = |s| mass_properties(&t, s).unwrap().mass;
        assert!((v(union) - v(a)).abs() < 1e-7);
    }
}
