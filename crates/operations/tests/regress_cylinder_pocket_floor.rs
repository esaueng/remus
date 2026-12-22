//! A round post sharing all or part of a pocket wall. Only its buried
//! length intersects the stock. The rest survives the reverse cut.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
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
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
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
    pocket(t, k, full, 2.)
}

fn pocket(t: &mut Topology, k: f64, full: bool, floor: f64) -> SolidId {
    let block = make_box(t, 24. * k, 18. * k, 10. * k).unwrap();
    let z = Vec3::new(0., 0., 1.);
    let tool = if full {
        let c = make_cylinder(t, 3. * k, 12. * k).unwrap();
        transform_solid(t, c, &Mat4::translation(5. * k, 5. * k, floor * k)).unwrap();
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
                Point3::new(x * k, y * k, floor * k),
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
                d: floor * k,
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

fn coaxial(t: &mut Topology, r: f64, lo: f64, hi: f64) -> SolidId {
    let c = make_cylinder(t, r, hi - lo).unwrap();
    transform_solid(t, c, &Mat4::translation(15., 15., lo)).unwrap();
    c
}

// The two regions on top can be separate faces, or one face with
// material restored at depth two. Both encode the same closed solid.
fn island(t: &mut Topology) -> (SolidId, SolidId) {
    let block = make_box(t, 30., 30., 10.).unwrap();
    let outer = coaxial(t, 10., 7., 12.);
    let core = coaxial(t, 5., 6., 13.);
    let annulus = run(t, BooleanOp::Cut, outer, core, false);
    let grooved = run(t, BooleanOp::Cut, block, annulus, false);
    let bore = coaxial(t, 2., -1., 5.);
    let separate = run(t, BooleanOp::Cut, grooved, bore, false);
    let faces = solid_faces(t, separate).unwrap();
    let (top, mut rest): (Vec<_>, Vec<_>) = faces.into_iter().partition(|&id| {
        matches!(t.face(id).unwrap().surface(),
            FaceSurface::Plane { normal, d } if normal.z() > 0.99 && (d - 10.).abs() < 1e-9)
    });
    assert_eq!(top.len(), 2);
    let (base, disc) = if t.face(top[0]).unwrap().inner_wires().is_empty() {
        (top[1], top[0])
    } else {
        (top[0], top[1])
    };
    let face = t.face(base).unwrap();
    let mut loops = face.inner_wires().to_vec();
    loops.push(t.face(disc).unwrap().outer_wire());
    let combined = Face::new(face.outer_wire(), loops, face.surface().clone());
    rest.push(t.add_face(combined));
    let sh = t.add_shell(Shell::new(rest).unwrap());
    let nested = t.add_solid(Solid::new(sh, vec![]));
    assert!(validate_solid(t, nested).unwrap().is_valid());
    for id in [separate, nested] {
        let volume = mass_properties(t, id).unwrap().mass;
        assert!((volume - (9000. - 245. * PI)).abs() < 1e-7);
    }
    (separate, nested)
}

fn island_intervals(t: &mut Topology, stock: SolidId, post: SolidId) {
    use PointClassification::{Inside, Outside};
    let at = |t: &Topology, s, z| {
        classify_point(
            t,
            s,
            Point3::new(15.3, 15.2, z),
            &ClassifyOptions::default(),
        )
        .unwrap()
    };
    for (a, b) in [(stock, post), (post, stock)] {
        let common = run(t, BooleanOp::Intersect, a, b, false);
        check(t, common, 2., 5., Point3::new(15., 15., 7.5));
        assert_eq!(
            [at(t, common, 3.), at(t, common, 7.), at(t, common, 12.)],
            [Outside, Inside, Outside]
        );
    }
    let left = run(t, BooleanOp::Cut, post, stock, false);
    let p = mass_properties(t, left).unwrap();
    assert!((p.mass - 28. * PI).abs() < 1e-7);
    assert!((p.center.z() - (3. * 3.5 + 4. * 12.) / 7.).abs() < 1e-7);
    assert!((solid_area_with_ruled_walls(t, left, 0.01).unwrap() - 44. * PI).abs() < 1e-7);
    assert_eq!(
        [at(t, left, 3.), at(t, left, 7.), at(t, left, 12.)],
        [Inside, Outside, Inside]
    );
}

#[test]
fn nested_island_and_separate_top_bound_the_same_web() {
    let mut t = Topology::new();
    let (separate, nested) = island(&mut t);
    let post = coaxial(&mut t, 2., 2., 14.);
    let stock_volume = 9000. - 245. * PI;
    for (op, x, y, expected) in [
        (BooleanOp::Cut, separate, post, stock_volume - 20. * PI),
        (BooleanOp::Fuse, separate, post, stock_volume + 28. * PI),
        (BooleanOp::Fuse, post, separate, stock_volume + 28. * PI),
    ] {
        let result = run(&mut t, op, x, y, false);
        assert!((mass_properties(&t, result).unwrap().mass - expected).abs() < 1e-7);
    }
    for stock in [separate, nested] {
        island_intervals(&mut t, stock, post);
        let short = coaxial(&mut t, 2., 2., 8.);
        let common = run(&mut t, BooleanOp::Intersect, short, stock, false);
        check(&t, common, 2., 3., Point3::new(15., 15., 6.5));
        let text = remus_io::step::writer::write_step(&t, &[stock]).unwrap();
        let mut imported = Topology::new();
        let restored = remus_io::step::reader::read_step(&text, &mut imported).unwrap()[0];
        let tool_text = remus_io::step::writer::write_step(&t, &[post]).unwrap();
        let tool = remus_io::step::reader::read_step(&tool_text, &mut imported).unwrap()[0];
        island_intervals(&mut imported, restored, tool);
    }
}

#[test]
fn kept_caps_retain_their_seam_vertex_and_rim() {
    let mut t = Topology::new();
    let turn = 0.71;
    let place = Mat4::translation(16., -7., 21.) * Mat4::rotation_y(0.35);
    for full in [false, true] {
        let a = stock(&mut t, 1., full);
        let b = make_cylinder(&mut t, 3., 11.).unwrap();
        transform_solid(
            &mut t,
            b,
            &(Mat4::translation(5., 5., 1.) * Mat4::rotation_z(turn)),
        )
        .unwrap();
        for s in [a, b] {
            transform_solid(&mut t, s, &place).unwrap();
        }
        let original = solid_vertices(&t, b).unwrap();
        for &v in &original {
            t.vertex_mut(v).unwrap().set_tolerance(1e-5).unwrap();
        }
        for edge in solid_edges(&t, b).unwrap() {
            t.edge_mut(edge).unwrap().set_tolerance(Some(2e-5)).unwrap();
        }
        let point = |z| place.mul_point(Point3::new(5. + 3. * turn.cos(), 5. + 3. * turn.sin(), z));
        for (op, other) in [(BooleanOp::Cut, 12.), (BooleanOp::Intersect, 1.)] {
            let result = run(&mut t, op, b, a, false);
            let vertices = solid_vertices(&t, result).unwrap();
            assert_eq!(vertices.len(), 2);
            let kept = original
                .iter()
                .find(|&&v| (t.vertex(v).unwrap().point() - point(other)).length() < 1e-9)
                .unwrap();
            let source = t.vertex(*kept).unwrap();
            assert!(vertices.iter().any(|&v| {
                let actual = t.vertex(v).unwrap();
                actual.point() == source.point()
                    && actual.tolerance().to_bits() == source.tolerance().to_bits()
            }));
            assert!(
                vertices
                    .iter()
                    .any(|&v| (t.vertex(v).unwrap().point() - point(2.)).length() < 1e-9)
            );
            let rim = |s| {
                solid_edges(&t, s)
                    .unwrap()
                    .into_iter()
                    .find(|&e| {
                        let edge = t.edge(e).unwrap();
                        edge.is_closed()
                            && t.vertex(edge.start()).unwrap().point() == source.point()
                    })
                    .unwrap()
            };
            let old = t.edge(rim(b)).unwrap();
            let kept_rim = rim(result);
            let new = t.edge(kept_rim).unwrap();
            // The wall and retained cap must use one edge in the copy.
            let owners = solid_faces(&t, result)
                .unwrap()
                .into_iter()
                .filter(|&f| {
                    t.wire(t.face(f).unwrap().outer_wire())
                        .unwrap()
                        .edges()
                        .iter()
                        .any(|oe| oe.edge() == kept_rim)
                })
                .count();
            assert_eq!(owners, 2);
            for u in [0., FRAC_PI_2, PI] {
                let circle_point = |e: &Edge| match e.curve() {
                    EdgeCurve::Circle(c) => c.evaluate(u),
                    _ => panic!("expected circular rim"),
                };
                assert_eq!(circle_point(old), circle_point(new));
            }
            assert_eq!(old.trim(), new.trim());
            assert_eq!(old.tolerance(), new.tolerance());
        }
    }
}

#[test]
fn through_bores_leave_the_whole_post_and_no_common_material() {
    let mut t = Topology::new();
    for full in [false, true] {
        let a = pocket(&mut t, 1., full, -1.);
        let b = make_cylinder(&mut t, 3., 15.).unwrap();
        transform_solid(&mut t, b, &Mat4::translation(5., 5., -3.)).unwrap();
        for (x, y) in [(a, b), (b, a)] {
            let common = run(&mut t, BooleanOp::Intersect, x, y, false);
            assert!(t.is_empty_solid(common));
        }
        let kept = run(&mut t, BooleanOp::Cut, b, a, false);
        check(&t, kept, 3., 15., Point3::new(5., 5., 4.5));
    }
}

#[test]
fn shifted_post_in_a_through_bore_retains_the_lens() {
    use PointClassification::{Inside, Outside};
    let mut t = Topology::new();
    for full in [false, true] {
        let a = pocket(&mut t, 1., full, -1.);
        let b = make_cylinder(&mut t, 3., 8.).unwrap();
        transform_solid(&mut t, b, &Mat4::translation(4.9, 5., 1.)).unwrap();
        let crescent = 8. * extra_overlap(-0.1, full);
        for (op, x, y, volume) in [
            (BooleanOp::Intersect, a, b, crescent),
            (BooleanOp::Intersect, b, a, crescent),
            (BooleanOp::Cut, b, a, 72. * PI - crescent),
        ] {
            let result = run(&mut t, op, x, y, false);
            let got = mass_properties(&t, result).unwrap().mass;
            assert!(
                (got - volume).abs() < 1e-7,
                "{full} {op:?} {got} vs {volume}"
            );
            let at = |x| {
                classify_point(
                    &t,
                    result,
                    Point3::new(x, 5.2, 5.),
                    &ClassifyOptions::default(),
                )
                .unwrap()
            };
            let want = if op == BooleanOp::Cut {
                [Outside, Inside]
            } else {
                [Inside, Outside]
            };
            assert_eq!([at(1.95), at(4.9)], want);
        }
    }
}

#[test]
fn wall_wire_starting_at_the_upper_rim_keeps_both_pieces() {
    let mut t = Topology::new();
    let (_, nested) = island(&mut t);
    let post = coaxial(&mut t, 2., 2., 14.);
    let mut faces = solid_faces(&t, post).unwrap();
    for id in &mut faces {
        let face = t.face(*id).unwrap();
        if matches!(face.surface(), FaceSurface::Cylinder(_)) {
            let surface = face.surface().clone();
            let mut uses = t.wire(face.outer_wire()).unwrap().edges().to_vec();
            uses.rotate_left(2);
            let wire = t.add_wire(Wire::new(uses, true).unwrap());
            *id = t.add_face(Face::new(wire, vec![], surface));
        }
    }
    let shell = t.add_shell(Shell::new(faces).unwrap());
    let post = t.add_solid(Solid::new(shell, vec![]));
    assert!(validate_solid(&t, post).unwrap().is_valid());
    island_intervals(&mut t, nested, post);
}
