//! Closed-form witnesses independent of the section assembly.
#![allow(clippy::unwrap_used)]

use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_topology::solid::Solid;

use super::*;
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use crate::transform::transform_solid;

const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const O: Point3 = Point3::new(0.0, 0.0, 0.0);

fn check(topo: &Topology, solid: SolidId, p: Point3, n: Vec3, expected: f64) {
    check_scaled(topo, solid, p, n, expected, 7.);
}

fn check_scaled(topo: &Topology, solid: SolidId, p: Point3, n: Vec3, expected: f64, scale: f64) {
    for direction in [n, -n * scale] {
        let area = solid_section_area(topo, solid, p, direction).unwrap();
        assert!(
            (area - expected).abs() < 1e-10 * expected.max(1.0),
            "{area} against {expected}, {p:?} {direction:?}"
        );
        let pieces = solid_section_curves(topo, solid, p, direction, 0.001).unwrap();
        assert_eq!(pieces.is_empty(), expected == 0.0);
        let mut ends = Vec::new();
        for piece in &pieces {
            assert!(piece.len() >= 2);
            for &q in piece {
                assert!((q - p).dot(n).abs() < 1e-9);
            }
            ends.extend([piece[0], *piece.last().unwrap()]);
        }
        for &end in &ends {
            assert_eq!(
                ends.iter()
                    .filter(|&&other| (end - other).length() < 1e-9)
                    .count(),
                2
            );
        }
    }
}

#[test]
fn box_caps_diagonal_edge_contact_and_miss() {
    let mut topo = Topology::new();
    let body = make_box(&mut topo, 4.0, 4.0, 6.0).unwrap();
    for z in [0.0, 1.0, 6.0] {
        check(&topo, body, O + Z * z, Z, 16.0);
    }
    check(
        &topo,
        body,
        O,
        Vec3::new(1.0, -1.0, 0.0),
        24.0 * 2.0_f64.sqrt(),
    );
    check(&topo, body, O, Vec3::new(1.0, 1.0, 0.0), 0.0);
    check(&topo, body, O + Z * 7.0, Z, 0.0);
}

#[test]
fn ledge_uses_wider_footprint_without_an_interior_seam() {
    let mut topo = Topology::new();
    let base = make_box(&mut topo, 12.0, 10.0, 4.0).unwrap();
    let boss = make_box(&mut topo, 5.0, 6.0, 5.0).unwrap();
    transform_solid(&mut topo, boss, &Mat4::translation(2.0, 1.0, 3.0)).unwrap();
    let body = boolean(&mut topo, BooleanOp::Fuse, base, boss).unwrap();
    check(&topo, body, O + Z * 4.0, Z, 120.0);
    check(&topo, body, O + Z * 5.0, Z, 30.0);
    check(&topo, body, O + Z * (4.0 + 1e-8), Z, 30.0);
    let pieces = solid_section_curves(&topo, body, O + Z * 4.0, Z, 0.01).unwrap();
    assert_eq!(pieces.len(), 4);
}

#[test]
fn cavity_wall_is_material_even_with_an_outward_wound_inner_shell() {
    let mut topo = Topology::new();
    let big = make_box(&mut topo, 12.0, 10.0, 8.0).unwrap();
    let small = make_box(&mut topo, 5.0, 6.0, 3.0).unwrap();
    transform_solid(&mut topo, small, &Mat4::translation(2.0, 1.0, 2.0)).unwrap();
    let body = topo.add_solid(Solid::new(
        topo.solid(big).unwrap().outer_shell(),
        vec![topo.solid(small).unwrap().outer_shell()],
    ));
    for z in [2.0, 5.0] {
        check(&topo, body, O + Z * z, Z, 120.0);
    }
    check(&topo, body, O + Z * 4.0, Z, 90.0);
}

#[test]
fn through_hole_cuts_the_caps_and_splits_a_longitudinal_cut() {
    let mut topo = Topology::new();
    let box_id = make_box(&mut topo, 12.0, 10.0, 4.0).unwrap();
    let tool = make_cylinder(&mut topo, 2.0, 6.0).unwrap();
    transform_solid(&mut topo, tool, &Mat4::translation(6.0, 5.0, -1.0)).unwrap();
    let body = boolean(&mut topo, BooleanOp::Cut, box_id, tool).unwrap();
    for z in [0.0, 2.0, 4.0] {
        check(&topo, body, O + Z * z, Z, 120.0 - 4.0 * PI);
    }
    check(&topo, body, O + X * 6.0, X, 24.0);
}

#[test]
fn cylinder_full_and_half_ellipses_and_parallel_rulings() {
    let mut topo = Topology::new();
    let body = make_cylinder(&mut topo, 3.0, 10.0).unwrap();
    check(&topo, body, O, Z, 9.0 * PI);
    check(&topo, body, O + X, X, 20.0 * 8.0_f64.sqrt());
    check(&topo, body, O + X * 3.0, X, 0.0);
    let expected = 9.0 * PI * 2.0_f64.sqrt();
    check(&topo, body, O + Z * 5.0, X + Z, expected);
    check(&topo, body, O, X + Z, expected * 0.5);
    let pieces = solid_section_curves(&topo, body, O + Z * 5.0, X + Z, 1e-4).unwrap();
    assert_eq!(pieces.len(), 1);
    let points = &pieces[0];
    assert_eq!(points.first(), points.last());
    for pair in points.windows(2) {
        let mid = pair[0] + (pair[1] - pair[0]) * 0.5;
        let r = mid.x().hypot(mid.y());
        assert!((pair[0].x().hypot(pair[0].y()) - 3.0).abs() < 1e-12);
        // Radially lifting the midpoint back onto the ellipse scales
        // its displacement from the ellipse centre by 3/r.
        assert!((mid - (O + Z * 5.0)).length() * (3.0 / r - 1.0) <= 1e-4);
    }
}

#[test]
fn cone_and_frustum_use_their_finite_generators() {
    let mut topo = Topology::new();
    for small in [0.0, 2.0] {
        let body = make_cone(&mut topo, 4.0, small, 8.0).unwrap();
        check(
            &topo,
            body,
            O + Z * 4.0,
            Z,
            PI * (2.0 + 0.5 * small).powi(2),
        );
        check(&topo, body, O, X, 8.0 * (4.0 + small));
        check(&topo, body, O, Z, 16.0 * PI);
    }
}

#[test]
fn spherical_and_toroidal_shells() {
    let mut topo = Topology::new();
    let sphere = make_sphere(&mut topo, 5.0, 16).unwrap();
    check(&topo, sphere, O + X * 3.0, X, 16.0 * PI);
    check(&topo, sphere, O, X + Z, 25.0 * PI);
    check(&topo, sphere, O + Z * 5.0, Z, 0.0);
    let ring = make_torus(&mut topo, 6.0, 2.0, 8).unwrap();
    check(&topo, ring, O, Z, 48.0 * PI);
    check(&topo, ring, O, X, 8.0 * PI);
    assert!(matches!(
        solid_section_area(&topo, ring, O, X + Z),
        Err(OperationsError::Unsupported { .. })
    ));
    assert!(solid_section_curves(&topo, ring, O, X + Z, 0.1).is_err());
}

#[test]
fn invalid_planes_and_unattainable_tolerances_are_errors() {
    let mut topo = Topology::new();
    let sphere = make_sphere(&mut topo, 3.0, 8).unwrap();
    for t in [-1.0, 0.0, f64::NAN, f64::INFINITY, 1e-20] {
        assert!(solid_section_curves(&topo, sphere, O, Z, t).is_err());
    }
    assert!(solid_section_area(&topo, sphere, O, Z * 0.0).is_err());
    assert!(solid_section_area(&topo, sphere, O, Z * f64::INFINITY).is_err());
    assert!(solid_section_area(&topo, sphere, Point3::new(f64::NAN, 0.0, 0.0), Z).is_err());
}

#[test]
fn turned_wall_and_offset_plane_origin() {
    let mut topo = Topology::new();
    let body = make_box(&mut topo, 4.0, 3.0, 5.0).unwrap();
    let turn = Mat4::rotation_z(0.7);
    transform_solid(&mut topo, body, &turn).unwrap();
    let normal = turn.mul_point(O + X) - O;
    let origin = turn.mul_point(Point3::new(4.0, 18.0, -2.0));
    check(&topo, body, origin, normal, 15.0);
    check(&topo, body, origin + normal * 1e-11, normal, 0.0);
    check(&topo, body, origin - normal * 1e-11, normal, 15.0);

    // Moving the plane's reference point far along the wall must not
    // expand the wall's coincidence band to the displacement of the cut.
    let inside = 4.0 - 4e-10;
    let cut = turn.mul_point(Point3::new(inside, 1e6, -2.0));
    let outside = turn.mul_point(Point3::new(4.0 + 4e-10, 1e6, -2.0));
    for dir in [normal, -normal] {
        let curves = solid_section_curves(&topo, body, cut, dir, 1e-10).unwrap();
        assert_eq!(curves.len(), 4);
        for p in curves.iter().flatten() {
            assert!(((*p - O).dot(normal) - inside).abs() < 2e-10, "{p:?}");
        }
        assert!(
            solid_section_curves(&topo, body, outside, dir, 1e-10)
                .unwrap()
                .is_empty()
        );
        assert_eq!(
            solid_section_area(&topo, body, outside, dir)
                .unwrap()
                .to_bits(),
            0.0_f64.to_bits()
        );
    }
}

#[test]
fn moved_wall_and_distant_cut_have_independent_placements() {
    let mut topo = Topology::new();
    let body = make_box(&mut topo, 4.0, 3.0, 5.0).unwrap();
    let turn = Mat4::rotation_z(0.7);
    transform_solid(&mut topo, body, &Mat4::translation(1e6, 0., 0.)).unwrap();
    transform_solid(&mut topo, body, &turn).unwrap();
    let normal = turn.mul_point(O + X) - O;
    let wall = turn.mul_point(Point3::new(1e6 + 4., 0., 0.));
    let same = turn.mul_point(Point3::new(1e6 + 4., 1e6, -2.));
    for dir in [normal, -normal] {
        let outline = solid_section_curves(&topo, body, same, dir, 1e-9).unwrap();
        assert_eq!(outline.len(), 4);
        assert!(outline.iter().flatten().any(|p| (*p - wall).length() == 0.));
        assert!((solid_section_area(&topo, body, same, dir).unwrap() - 15.).abs() < 1e-8);
    }
    let cut = turn.mul_point(Point3::new(1e6 + 4. - 4e-10, 1e6, -2.));
    let outside = turn.mul_point(Point3::new(1e6 + 4. + 4e-10, 1e6, -2.));
    for dir in [normal, -normal] {
        let curves = solid_section_curves(&topo, body, cut, dir, 1e-9).unwrap();
        assert_eq!(curves.len(), 4);
        for p in curves.iter().flatten() {
            let displacement = (*p - wall).dot(normal);
            assert!(
                (displacement + 4e-10).abs() < 1.5e-10,
                "{p:?} {displacement}"
            );
        }
        assert!(
            solid_section_curves(&topo, body, outside, dir, 1e-9)
                .unwrap()
                .is_empty()
        );
        assert_eq!(
            solid_section_area(&topo, body, outside, dir)
                .unwrap()
                .to_bits(),
            0.0_f64.to_bits()
        );
    }
}

#[test]
fn two_trimmed_ellipse_arcs_between_both_caps() {
    let mut topo = Topology::new();
    let body = make_cylinder(&mut topo, 2.0, 2.0).unwrap();
    // The cut projects to the strip |x| <= 1 of a radius-2 disc.
    let strip = 2.0 * 3.0_f64.sqrt() + 4.0 * PI / 3.0;
    check(&topo, body, O + Z, X + Z, strip * 2.0_f64.sqrt());
    let pieces = solid_section_curves(&topo, body, O + Z, X + Z, 0.0001).unwrap();
    assert_eq!(pieces.len(), 4);
    for piece in pieces.iter().filter(|p| p.len() > 2) {
        for q in piece {
            assert!((q.x().hypot(q.y()) - 2.0).abs() < 1e-12);
            assert!((-1e-12..=2.0 + 1e-12).contains(&q.z()));
        }
    }
}

#[test]
fn a_missing_rim_domain_cannot_fall_back_to_chords() {
    let mut topo = Topology::new();
    let body = make_cylinder(&mut topo, 3.0, 10.0).unwrap();
    let shell = topo.solid(body).unwrap().outer_shell();
    let wall = topo.shell(shell).unwrap().faces()[0];
    let wire = topo.face(wall).unwrap().outer_wire();
    let rim = topo.wire(wire).unwrap().edges()[0].edge();
    topo.edge_mut(rim).unwrap().set_trim(None);
    assert!(solid_section_area(&topo, body, O + Z, Z).is_err());
    assert!(solid_section_curves(&topo, body, O + Z, Z, 0.1).is_err());
}

#[test]
fn cavity_rim_only_fills_the_exact_cap() {
    let mut topo = Topology::new();
    let outer = make_box(&mut topo, 4.0, 4.0, 3.0).unwrap();
    transform_solid(&mut topo, outer, &Mat4::translation(-2.0, -2.0, -1.0)).unwrap();
    let bore = make_cylinder(&mut topo, 1.0, 1.0).unwrap();
    let body = topo.add_solid(Solid::new(
        topo.solid(outer).unwrap().outer_shell(),
        vec![topo.solid(bore).unwrap().outer_shell()],
    ));
    for z in [
        1.0 - f64::EPSILON,
        f64::EPSILON,
        0.0,
        1.0,
        -f64::EPSILON,
        1.0 + f64::EPSILON,
    ] {
        let inside = 0.0 < z && z < 1.0;
        check(
            &topo,
            body,
            O + Z * z,
            Z,
            if inside { 16.0 - PI } else { 16.0 },
        );
        let pieces = solid_section_curves(&topo, body, O + Z * z, Z, 0.001).unwrap();
        assert_eq!(pieces.len(), if inside { 5 } else { 4 });
        check(
            &topo,
            bore,
            O + Z * z,
            Z,
            if (0.0..=1.0).contains(&z) { PI } else { 0.0 },
        );
    }
}

#[test]
fn tiny_corner_cannot_be_a_certified_miss() {
    let mut topo = Topology::new();
    let body = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let n = Vec3::new(1.0, 1.0, 1.0);
    for direction in [n, -n] {
        // Both displaced origins define the same tiny cut. In the
        // second ordering the dot product can round all the way to zero.
        for p in [
            O + X * 1e-8,
            Point3::new(1., -1., 1e-16),
            Point3::new(1., 1e-16, -1.),
        ] {
            assert!(matches!(
                solid_section_area(&topo, body, p, direction),
                Err(OperationsError::Unsupported { .. })
            ));
            assert!(matches!(
                solid_section_curves(&topo, body, p, direction, 0.001),
                Err(OperationsError::Unsupported { .. })
            ));
        }
    }
    check(&topo, body, O, n, 0.0);
    check(&topo, body, Point3::new(1., -1., 0.), n, 0.0);
}

#[test]
fn oblique_cap_joins_are_shared() {
    let mut topo = Topology::new();
    let body = make_cylinder(&mut topo, 2.0, 2.0).unwrap();
    let pieces = solid_section_curves(&topo, body, O + Z, X + Z, 1e-7).unwrap();
    let ends: Vec<_> = pieces
        .iter()
        .flat_map(|p| [p[0], *p.last().unwrap()])
        .collect();
    for &end in &ends {
        assert_eq!(ends.iter().filter(|&&p| p == end).count(), 2, "{ends:?}");
    }
}

#[test]
fn near_tangent_cap_join_spends_the_chord_budget() {
    let mut topo = Topology::new();
    let body = make_cylinder(&mut topo, 1.0, 1.0).unwrap();
    // A shallow slice near the end of the bottom diameter. The two
    // inversions amplify rounding near acos(1), even on a unit cylinder.
    let p = O + X * (1.0 - 1e-10);
    let n = X - Z * 0.1;
    let boundary = Cut::new(p, n).unwrap().boundary(&topo, body).unwrap();
    assert_eq!(boundary.spans.len(), 2);
    let arc = boundary.spans.iter().find(|s| s.arc.is_some()).unwrap();
    let line = boundary.spans.iter().find(|s| s.arc.is_none()).unwrap();
    let gap = (arc.a - line.a).length().min((arc.a - line.b).length());
    assert!(gap > 1e-12, "{gap}");
    // The arc alone easily meets this tolerance. Its join cannot.
    assert!(arc.sample(arc.a, arc.b, 1e-12).is_ok());
    assert!(matches!(
        solid_section_curves(&topo, body, p, n, 1e-12),
        Err(OperationsError::Unsupported { .. })
    ));
    let tol = gap * 1.1;
    let pieces = solid_section_curves(&topo, body, p, n, tol).unwrap();
    let samples = pieces.iter().find(|s| s.len() > 2).unwrap();
    let ellipse = arc.arc.as_ref().unwrap();
    let step = (ellipse.to - ellipse.from) / (samples.len() - 1) as f64;
    assert!(gap + ellipse.major.length() * step * step / 8.0 <= tol);
}

#[test]
fn almost_parallel_plane_can_still_split_a_rim() {
    let mut topo = Topology::new();
    let body = make_cylinder(&mut topo, 1.0, 1.0).unwrap();
    let n = Z + X * f64::EPSILON;
    check(&topo, body, O + Z * 0.5, n, PI);
    for z in [0.0, 1.0] {
        assert!(matches!(
            solid_section_area(&topo, body, O + Z * z, n),
            Err(OperationsError::Unsupported { .. })
        ));
    }
}

fn circular_loft(topo: &mut Topology, p: Point3, n: Vec3, x: Vec3, hole: bool) -> SolidId {
    use remus_topology::edge::Edge;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let profiles =
        [(0.0, 0.25, 3.0), (4.0, 0.75, 5.0), (10.0, 0.0, 4.0)].map(|(h, offset, radius)| {
            let center = p + n * h + x * offset;
            let mut ring = |c, r, forward| {
                let circle = Circle3D::new(c, n, r).unwrap();
                let v = topo.add_vertex(Vertex::new(circle.evaluate(0.0), Tolerance::new().linear));
                let mut edge = Edge::new(v, v, EdgeCurve::Circle(circle));
                edge.set_trim(Some((0.0, TAU)));
                let id = topo.add_edge(edge);
                topo.add_wire(Wire::new(vec![OrientedEdge::new(id, forward)], true).unwrap())
            };
            let outer = ring(center, radius, true);
            let holes = if hole {
                vec![ring(center - x, radius * 0.25, false)]
            } else {
                vec![]
            };
            let plane = FaceSurface::Plane {
                normal: n,
                d: dot_normal_point(n, center),
            };
            topo.add_face(Face::new(outer, holes, plane))
        });
    crate::loft::loft_through(topo, &profiles).unwrap()
}

#[test]
fn loft_stations_and_interior_in_the_profile_frame() {
    let p = Point3::new(-7.1, 4.8, 12.3);
    let tilted = Vec3::new(2.0, -5.0, 4.0).normalize().unwrap();
    for (n, x, hole) in [
        (-Z, X, false),
        (X, Z, true),
        (tilted, tilted.cross(Z).normalize().unwrap(), true),
    ] {
        let mut topo = Topology::new();
        let body = circular_loft(&mut topo, p, n, x, hole);
        // A quarter of the height advances 5/32 of the transverse blend.
        for (h, offset, radius) in [
            (0.0, 0.25, 3.0),
            (1.0, 0.25 + 0.5 * 5.0 / 32.0, 3.0 + 2.0 * 5.0 / 32.0),
            (4.0, 0.75, 5.0),
            (8.5, 0.75 * 5.0 / 32.0, 4.0 + 5.0 / 32.0),
            (10.0, 0.0, 4.0),
        ] {
            let origin = p + n * h;
            let center = origin + x * offset;
            let area = PI * radius * radius * if hole { 15.0 / 16.0 } else { 1.0 };
            if n == tilted {
                // Multiplying this direction by seven rounds the components
                // differently. That plane is oblique to the stored cap.
                let oblique = -n * 7.;
                let a = oblique.x() * n.y();
                let b = oblique.y() * n.x();
                assert!(
                    a.to_bits() != b.to_bits()
                        || oblique.x().mul_add(n.y(), -a).to_bits()
                            != oblique.y().mul_add(n.x(), -b).to_bits()
                );
                assert!(matches!(
                    solid_section_area(&topo, body, origin, oblique),
                    Err(OperationsError::Unsupported { .. })
                ));
                assert!(matches!(
                    solid_section_curves(&topo, body, origin, oblique, 0.001),
                    Err(OperationsError::Unsupported { .. })
                ));
                // A power-of-two factor preserves every significand.
                check_scaled(&topo, body, origin, n, area, 8.);
            } else {
                check(&topo, body, origin, n, area);
            }
            let curves = solid_section_curves(&topo, body, origin, -n, 0.01).unwrap();
            assert_eq!(curves.len(), 1 + usize::from(hole));
            for curve in curves {
                assert_eq!(curve.first(), curve.last());
                let (c, r) = if (curve[0] - center).length() < radius * 0.9 {
                    (center - x, radius * 0.25)
                } else {
                    (center, radius)
                };
                assert!(curve.iter().all(|&q| ((q - c).length() - r).abs() < 1e-10));
            }
        }
        if n == -Z {
            check(
                &topo,
                body,
                Point3::new(p.x(), p.y(), p.z().next_up()),
                n,
                0.0,
            );
        }
        for h in [-1e-9, 10.0 + 1e-9] {
            let scale = if n == tilted { 8. } else { 7. };
            check_scaled(&topo, body, p + n * h, n, 0.0, scale);
        }
    }
}

#[test]
fn loft_transverse_offset_does_not_hide_an_exterior_cut() {
    let mut topo = Topology::new();
    let p = Point3::new(16.0, 16.0, 0.0);
    let n = Vec3::new(1.0, 1.0, 0.0).normalize().unwrap();
    let x = Vec3::new(1.0, -1.0, 0.0);
    let body = circular_loft(&mut topo, p, n, x, false);
    let step = 2.0_f64.powi(-48);
    let outside = p - Vec3::new(step, step, 0.0);
    // The second origin loses its entire gap if the displacement is
    // rounded to a single vector before taking the dot product.
    for origin in [outside, Point3::new(-16.0 - step, 48.0, 0.0)] {
        let results = [n, -n].map(|direction| {
            let area = solid_section_area(&topo, body, origin, direction).unwrap();
            let curves = solid_section_curves(&topo, body, origin, direction, 0.01).unwrap();
            (area, curves.len())
        });
        assert_eq!(results, [(0.0, 0); 2]);
    }
    check(&topo, body, p, n, 9.0 * PI);
}

#[test]
fn loft_nearly_parallel_cut_splits_the_first_rim() {
    let mut topo = Topology::new();
    let p = Point3::new(16.0, 16.0, 0.0);
    let n = Vec3::new(1.0, 1.0, 0.0).normalize().unwrap();
    let x = Vec3::new(1.0, -1.0, 0.0);
    let body = circular_loft(&mut topo, p, n, x, false);
    let center = p + x * 0.25;
    let tilted = Vec3::new(1.0, 1.0 + f64::EPSILON, 0.0);
    let results = [tilted, -tilted].map(|direction| {
        let area = solid_section_area(&topo, body, center, direction);
        let curves = solid_section_curves(&topo, body, center, direction, 0.01);
        (area.ok(), curves.ok().map(|pieces| pieces.len()))
    });
    assert_eq!(results, [(None, None); 2]);
}

#[test]
fn loft_cap_rejects_a_round_trip_that_changes_the_axis() {
    let mut topo = Topology::new();
    let p = Point3::new(16.0, 16.0, 0.0);
    let n = Vec3::new(1., 3., 0.).normalize().unwrap();
    let body = circular_loft(&mut topo, p, n, Z, false);
    let center = p + Z * 0.25;
    // Rounded multiplication and division both recover the supplied
    // vectors, but the stored directions have nonzero determinant.
    let oblique = Vec3::new(0.018_601_633_295_108_114, 0.055_804_899_885_324_34, 0.);
    for dir in [oblique, -oblique] {
        assert!(matches!(
            solid_section_area(&topo, body, center, dir),
            Err(OperationsError::Unsupported { .. })
        ));
        assert!(matches!(
            solid_section_curves(&topo, body, center, dir, 0.01),
            Err(OperationsError::Unsupported { .. })
        ));
    }
}

#[test]
fn loft_rejects_incomplete_nets_and_trims() {
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_math::nurbs::surface::NurbsSurface;
    use remus_topology::explorer::solid_faces;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let body = circular_loft(&mut topo, O, Z, X, false);
    let reject = |t: &Topology, n| {
        for h in [1.0, 4.0] {
            assert!(solid_section_area(t, body, O + Z * h, n).is_err());
            assert!(solid_section_curves(t, body, O + Z * h, n, 0.01).is_err());
        }
    };
    reject(&topo, X);
    reject(&topo, Z + X * f64::EPSILON);
    let (id, surface) = solid_faces(&topo, body)
        .unwrap()
        .into_iter()
        .find_map(|id| match topo.face(id).unwrap().surface() {
            FaceSurface::Nurbs(s) => Some((id, s)),
            _ => None,
        })
        .unwrap();
    for (row, col) in [(0, 4), (1, 3), (2, 8), (3, 1)] {
        let mut net = surface.control_points().to_vec();
        net[row][col] = net[row][col] + X * 1e-10;
        let mut t = topo.clone();
        let bad = surface.with_control_points(net).unwrap();
        t.face_mut(id).unwrap().set_surface(FaceSurface::Nurbs(bad));
        reject(&t, Z);
    }
    for change_knots in [true, false] {
        let mut knots = surface.knots_v().to_vec();
        let mut weights = surface.weights().to_vec();
        if change_knots {
            knots[3..5].fill(0.24);
        } else {
            weights[1][5] += 1e-10;
        }
        let bad = NurbsSurface::new(
            3,
            2,
            surface.knots_u().to_vec(),
            knots,
            surface.control_points().to_vec(),
            weights,
        )
        .unwrap();
        let mut t = topo.clone();
        t.face_mut(id).unwrap().set_surface(FaceSurface::Nurbs(bad));
        reject(&t, Z);
    }

    let wire = topo.wire(topo.face(id).unwrap().outer_wire()).unwrap();
    let mut edges = wire.edges().to_vec();
    let rim = edges[0].edge();
    let seam = edges[1].edge();
    let mut t = topo.clone();
    let vertex = t.edge(rim).unwrap().start();
    t.vertex_mut(vertex).unwrap().set_point(O);
    reject(&t, Z);
    for (edge, trim) in [
        (rim, (0.0, PI)),
        (rim, (0.5, 0.5 + TAU)),
        (seam, (0.0, 0.9)),
    ] {
        let mut t = topo.clone();
        t.edge_mut(edge).unwrap().set_trim(Some(trim));
        reject(&t, Z);
    }
    let mut t = topo.clone();
    edges[1] = OrientedEdge::new(seam, true);
    let bad = t.add_wire(Wire::new(edges, true).unwrap());
    t.set_face_boundary_wires(id, bad, vec![]).unwrap();
    reject(&t, Z);

    let mut t = topo.clone();
    let mut net: Vec<_> = surface.control_points().iter().map(|row| row[0]).collect();
    net[2] = net[2] + X * 0.1;
    let bad = NurbsCurve::new(3, surface.knots_u().to_vec(), net, vec![1.0; 4]).unwrap();
    let edge = t.edge_mut(seam).unwrap();
    edge.set_curve(EdgeCurve::NurbsCurve(bad));
    edge.set_trim(Some((0.0, 1.0)));
    reject(&t, Z);
}

fn clip_ball(topo: &mut Topology, op: BooleanOp, flip: bool, axis: Vec3, height: f64) -> SolidId {
    let ball = make_sphere(topo, 5., 16).unwrap();
    let block = make_box(topo, 20., 20., 20.).unwrap();
    let p = Point3::new(-10., -10., -10.) + axis * (height + 10.);
    transform_solid(topo, block, &Mat4::translation(p.x(), p.y(), p.z())).unwrap();
    let (a, b) = if flip { (block, ball) } else { (ball, block) };
    boolean(topo, op, a, b).unwrap()
}

#[test]
fn spherical_cap_and_its_complement_keep_their_own_side() {
    let segment = 25. * 0.6_f64.acos() - 12.;
    for (op, upper) in [(BooleanOp::Intersect, true), (BooleanOp::Cut, false)] {
        let mut topo = Topology::new();
        let body = clip_ball(&mut topo, op, false, Z, 3.);
        for z in [0., 3_f64.next_down(), 3., 3_f64.next_up(), 4., 5.] {
            let expected = if (z >= 3. && upper) || (z <= 3. && !upper) {
                PI * (25. - z * z)
            } else {
                0.
            };
            check(&topo, body, O + Z * z, Z, expected);
        }
        check(
            &topo,
            body,
            O,
            X,
            if upper { segment } else { 25. * PI - segment },
        );
        // In this plane z reaches 4 on the radius-5 great circle.
        let sector = 25. * (0.75_f64.acos() - 0.75 * (1. - 0.75_f64.powi(2)).sqrt());
        check(
            &topo,
            body,
            O,
            X * 4. + Z * 3.,
            if upper { sector } else { 25. * PI - sector },
        );
        for n in [X, -X] {
            let pieces = solid_section_curves(&topo, body, O, n, 1e-5).unwrap();
            assert_eq!(pieces.len(), 2);
            let arc = pieces.iter().find(|p| p.len() > 2).unwrap();
            for pair in arc.windows(2) {
                let mid = pair[0] + (pair[1] - pair[0]) * 0.5;
                assert!((5. - (mid - O).length()).abs() <= 1e-5);
                assert_eq!(mid.z() > 3., upper);
            }
        }
    }
}

#[test]
fn spherical_recess_and_bulge_at_the_planar_hole() {
    let segment = 25. * 0.6_f64.acos() - 12.;
    for (op, cut) in [(BooleanOp::Cut, true), (BooleanOp::Fuse, false)] {
        let mut topo = Topology::new();
        let body = clip_ball(&mut topo, op, true, Z, 3.);
        let opening = 400. - 16. * PI;
        check(&topo, body, O + Z * 3., Z, if cut { opening } else { 400. });
        check(
            &topo,
            body,
            O + Z * 3_f64.next_up(),
            Z,
            if cut { opening } else { 400. },
        );
        check(
            &topo,
            body,
            O + Z * 3_f64.next_down(),
            Z,
            if cut { 0. } else { 16. * PI },
        );
        check(
            &topo,
            body,
            O,
            X,
            if cut {
                400. - segment
            } else {
                400. + 25. * PI - segment
            },
        );
    }
}

#[test]
fn split_sphere_rim_and_rotated_cap() {
    let mut topo = Topology::new();
    let body = clip_ball(&mut topo, BooleanOp::Intersect, false, X, 3.);
    check(&topo, body, O, Z, 25. * 0.6_f64.acos() - 12.);
    check(&topo, body, O + X * 3., X, 16. * PI);
    let turn = Mat4::translation(7., -9., 12.) * Mat4::rotation_y(0.72);
    transform_solid(&mut topo, body, &turn).unwrap();
    let normal = turn.mul_point(O + X) - turn.mul_point(O);
    for z in [3. - 1e-10, 3., 3. + 1e-10] {
        check(
            &topo,
            body,
            turn.mul_point(O + X * z),
            normal,
            if z < 3. { 0. } else { PI * (25. - z * z) },
        );
    }
}

#[test]
fn spherical_cap_cavity_and_malformed_rim() {
    let mut topo = Topology::new();
    let cap = clip_ball(&mut topo, BooleanOp::Intersect, false, Z, 3.);
    let big = make_sphere(&mut topo, 8., 16).unwrap();
    let shell = topo.solid(cap).unwrap().outer_shell();
    let body = topo.add_solid(Solid::new(
        topo.solid(big).unwrap().outer_shell(),
        vec![shell],
    ));
    check(&topo, body, O + Z * 3., Z, 55. * PI);
    check(&topo, body, O + Z * 3_f64.next_up(), Z, 39. * PI);
    let id = topo.shell(shell).unwrap().faces()[0];
    let rim = topo
        .wire(topo.face(id).unwrap().outer_wire())
        .unwrap()
        .edges()[0]
        .edge();
    topo.edge_mut(rim).unwrap().set_trim(Some((0., 2. * TAU)));
    assert!(solid_section_area(&topo, cap, O + Z * 4., Z).is_err());
    assert!(solid_section_curves(&topo, cap, O + Z * 4., Z, 0.01).is_err());
}

#[test]
fn sphere_clipped_by_four_planes_and_a_hole_in_the_upper_patch() {
    let within = 2. * 21_f64.sqrt() + 25. * 0.4_f64.asin() - 4.;
    for (op, expected) in [
        (BooleanOp::Intersect, within),
        (BooleanOp::Cut, 25. * PI - within),
        (BooleanOp::Fuse, 25. * PI + 32. - within),
    ] {
        let mut topo = Topology::new();
        let ball = make_sphere(&mut topo, 5., 16).unwrap();
        let post = make_box(&mut topo, 4., 4., 8.).unwrap();
        transform_solid(&mut topo, post, &Mat4::translation(-2., -2., 1.)).unwrap();
        let body = boolean(&mut topo, op, ball, post).unwrap();
        check(&topo, body, O, X, expected);
        check(
            &topo,
            body,
            O,
            Z,
            if op == BooleanOp::Intersect {
                0.
            } else {
                25. * PI
            },
        );
    }
}

#[test]
fn sphere_octant_follows_the_plane_loops_winding() {
    let mut topo = Topology::new();
    let ball = make_sphere(&mut topo, 5., 16).unwrap();
    let block = make_box(&mut topo, 10., 10., 10.).unwrap();
    let body = boolean(&mut topo, BooleanOp::Intersect, block, ball).unwrap();
    check(&topo, body, O + Z * 3., Z, 4. * PI);
    // The coplanar quarter arc and the two radii all belong to the
    // same one-sided limit. Check the actual quadrant and joins too.
    for axis in [X, Vec3::new(0., 1., 0.), Z] {
        check(&topo, body, O, axis, 25. * PI / 4.);
        for n in [axis, -axis] {
            let pieces = solid_section_curves(&topo, body, O, n, 1e-3).unwrap();
            assert_eq!(pieces.len(), 3);
            assert_eq!(pieces.iter().filter(|p| p.len() == 2).count(), 2);
            let arc = pieces.iter().find(|p| p.len() > 2).unwrap();
            for p in arc {
                assert!(((*p - O).length() - 5.).abs() < 1e-9);
                assert!(p.0.iter().all(|&x| x >= -1e-9));
            }
        }
    }
    for n in [Z + X * 1e-16, -Z - X * 1e-16] {
        assert!(solid_section_area(&topo, body, O, n).is_err());
        assert!(solid_section_curves(&topo, body, O, n, 1e-3).is_err());
    }
}

#[test]
fn hemisphere_partition_and_nearly_parallel_rim() {
    let mut topo = Topology::new();
    let body = clip_ball(&mut topo, BooleanOp::Intersect, false, Z, 0.);
    check(&topo, body, O, X, 12.5 * PI);
    check(&topo, body, O, Vec3::new(0., 1., 0.), 12.5 * PI);
    check(&topo, body, O, Z, 25. * PI);
    let tilted = Z + X * 1e-13;
    check(&topo, body, O + Z * 2., tilted, 21. * PI);
    check(&topo, body, O - Z * 2., tilted, 0.);
    for n in [tilted, -tilted] {
        let pieces = solid_section_curves(&topo, body, O + Z * 2., n, 1e-3).unwrap();
        assert_eq!(pieces.len(), 1);
        let circle = &pieces[0];
        assert_eq!(circle.first(), circle.last());
        for p in circle {
            assert!(((*p - O).length() - 5.).abs() < 1e-9);
            assert!((*p - (O + Z * 2.)).dot(n).abs() < 1e-14);
        }
    }
    // A tilt through the centre of the rim divides the disk in half,
    // however small the angle. Neither tilt can certify a miss here.
    for n in [tilted, -tilted, Z + X * 1e-16, -Z - X * 1e-16] {
        assert!(solid_section_area(&topo, body, O, n).is_err());
        assert!(solid_section_curves(&topo, body, O, n, 1e-3).is_err());
    }
}

#[test]
fn octant_quarter_turns_keep_single_vertex_events() {
    use remus_topology::explorer::solid_edges;
    let mut topo = Topology::new();
    let ball = make_sphere(&mut topo, 5., 16).unwrap();
    let block = make_box(&mut topo, 10., 10., 10.).unwrap();
    let body = boolean(&mut topo, BooleanOp::Intersect, block, ball).unwrap();
    let arcs: Vec<_> = solid_edges(&topo, body)
        .unwrap()
        .into_iter()
        .filter_map(|id| {
            let edge = topo.edge(id).unwrap();
            matches!(edge.curve(), EdgeCurve::Circle(_))
                .then(|| (id, edge.strict_domain().unwrap()))
        })
        .collect();
    assert_eq!(arcs.len(), 3);
    for shift in [TAU, -TAU, 2. * TAU] {
        for &(id, (a, b)) in &arcs {
            topo.edge_mut(id)
                .unwrap()
                .set_trim(Some((a + shift, b + shift)));
        }
        for n in [X, Vec3::new(0., 1., 0.), Z] {
            check(&topo, body, O, n, 25. * PI / 4.);
        }
    }
}

fn crossed_rods(t: &mut Topology, radius: f64, offset: f64) -> SolidId {
    let a = make_cylinder(t, 2., 10.).unwrap();
    let b = make_cylinder(t, radius, 10.).unwrap();
    transform_solid(t, a, &Mat4::translation(0., 0., -5.)).unwrap();
    transform_solid(t, b, &Mat4::rotation_y(PI / 2.)).unwrap();
    transform_solid(t, b, &Mat4::translation(-5., offset, 0.)).unwrap();
    boolean(t, BooleanOp::Intersect, a, b).unwrap()
}

#[test]
fn trimmed_cylinder_ellipse_edges_across_seams() {
    let mut t = Topology::new();
    let s = crossed_rods(&mut t, 2., 0.);
    // Project onto x,z. In the wedge |x|>=|z| put z=t*x, y=-(a+b*t)*x.
    // Integrating |x| up to the cylinder gives 4/(1+(a+b*t)^2).
    // The other wedge exchanges x and z.
    let n = Vec3::new(0.31, 0.57, 0.76);
    let (a, b) = (n.x() / n.y(), n.z() / n.y());
    let wedge = |a: f64, b: f64| 4. * ((a + b).atan() - (a - b).atan()) / b;
    let area = (wedge(a, b) + wedge(b, a)) * n.length() / n.y();
    check(&t, s, O, n, area);
    let turn = Mat4::rotation_y(0.41) * Mat4::rotation_z(-0.73);
    transform_solid(&mut t, s, &turn).unwrap();
    let shift = Vec3::new(31., -55., 7.);
    transform_solid(
        &mut t,
        s,
        &Mat4::translation(shift.x(), shift.y(), shift.z()),
    )
    .unwrap();
    check(&t, s, O + shift, turn.mul_point(O + n) - O, area);
}

#[test]
fn trimmed_cylinder_crossed_rulings() {
    let y = Vec3::new(0., 1., 0.);
    for (r, d, h) in [(2., 0., 0.6), (1.5, 0., 0.55), (2., 3.999, 1.9995)] {
        let mut t = Topology::new();
        let s = crossed_rods(&mut t, r, d);
        let area = 4. * ((4. - h * h) * (r * r - (d - h) * (d - h))).sqrt();
        check(&t, s, O + y * h, y, area);
    }
}

fn parallel_lens(t: &mut Topology, d: f64) -> SolidId {
    let a = make_cylinder(t, 2., 6.).unwrap();
    let b = make_cylinder(t, 2., 6.).unwrap();
    transform_solid(t, b, &Mat4::translation(d, 0., 0.)).unwrap();
    boolean(t, BooleanOp::Intersect, a, b).unwrap()
}

#[test]
fn trimmed_cylinder_lens_and_chord_budget() {
    for d in [2., 3.9999] {
        let mut t = Topology::new();
        let s = parallel_lens(&mut t, d);
        let theta = (d / 4.).acos();
        let area = 8. * (theta - theta.sin() * theta.cos());
        let mid = O + Z * 3. + X * (d / 2.);
        check(&t, s, mid, Z, area);
        check(&t, s, mid, Z + X * 0.5, area * 1.25_f64.sqrt());
        for n in [Z, -Z] {
            let budget = 1e-5;
            let pieces = solid_section_curves(&t, s, mid, n, budget).unwrap();
            for pair in pieces.iter().flat_map(|p| p.windows(2)) {
                let p = pair[0] + (pair[1] - pair[0]) * 0.5;
                let r = p.x().hypot(p.y()).max((p.x() - d).hypot(p.y()));
                assert!((r - 2.).abs() <= budget);
            }
            assert!(solid_section_curves(&t, s, mid, n, 1e-20).is_err());
        }
    }
}

#[test]
fn trimmed_cylinder_refuses_off_carrier_and_unresolved_contact() {
    let mut t = Topology::new();
    let s = parallel_lens(&mut t, 2.);
    let contact = O + X * 2.;
    // A cut just inside the tangent that cannot separate the two
    // generators must fail closed, never certify a miss.
    for n in [X, -X] {
        let p = contact - X * f64::EPSILON;
        assert!(solid_section_area(&t, s, p, n).is_err());
        assert!(solid_section_curves(&t, s, p, n, 0.01).is_err());
    }

    let shell = t.shell(t.solid(s).unwrap().outer_shell()).unwrap();
    let wall = shell
        .faces()
        .iter()
        .map(|&id| t.face(id).unwrap())
        .find(|f| matches!(f.surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    let id = t
        .wire(wall.outer_wire())
        .unwrap()
        .edges()
        .iter()
        .find(|oe| matches!(t.edge(oe.edge()).unwrap().curve(), EdgeCurve::Circle(_)))
        .unwrap()
        .edge();
    let edge = t.edge_mut(id).unwrap();
    let original = edge.trim();
    let EdgeCurve::Circle(c) = edge.curve() else {
        unreachable!()
    };
    let bad = Circle3D::new(c.center(), c.normal(), c.radius() + 0.1).unwrap();
    edge.set_curve(EdgeCurve::Circle(bad));
    edge.set_trim(original);
    assert!(solid_section_area(&t, s, O + Z, Z).is_err());
    assert!(solid_section_curves(&t, s, O + Z, Z, 0.01).is_err());
}

#[test]
fn trimmed_cylinder_oblique_fitted_boundary_and_hidden_bulge() {
    let mut t = Topology::new();
    let s = crossed_rods(&mut t, 1.5, 0.);
    // At z=-k*x the two upper bounds for y cross at x=u.
    // Integrate the smaller one on each side of u in the first quadrant.
    let k = 0.45_f64;
    let u = ((4. - 2.25) / (1. - k * k)).sqrt();
    let integral = |r: f64, x: f64| 0.5 * (x * (r * r - x * x).sqrt() + r * r * (x / r).asin());
    let area = 4. * (integral(1.5, k * u) / k + PI - integral(2., u)) * (1. + k * k).sqrt();
    check(&t, s, O, Z + X * k, area);

    let shell = t.shell(t.solid(s).unwrap().outer_shell()).unwrap();
    let id = shell
        .faces()
        .iter()
        .flat_map(|&id| t.face_oriented_edges(id).unwrap())
        .find(|oe| matches!(t.edge(oe.edge()).unwrap().curve(), EdgeCurve::NurbsCurve(_)))
        .unwrap()
        .edge();
    let edge = t.edge_mut(id).unwrap();
    let original = edge.trim();
    let EdgeCurve::NurbsCurve(c) = edge.curve() else {
        unreachable!()
    };
    // Endpoints and domain still agree. A span away from the ends
    // leaves one or both carriers and must invalidate the trim.
    let mut poles = c.control_points().to_vec();
    let i = poles.len() / 2;
    poles[i] = poles[i] + Vec3::new(0.1, 0.1, 0.1);
    let bad = remus_math::nurbs::NurbsCurve::new(
        c.degree(),
        c.knots().to_vec(),
        poles,
        c.weights().to_vec(),
    )
    .unwrap();
    edge.set_curve(EdgeCurve::NurbsCurve(bad));
    edge.set_trim(original);
    for n in [Z + X * k, -Z - X * k] {
        assert!(solid_section_area(&t, s, O, n).is_err());
        assert!(solid_section_curves(&t, s, O, n, 0.01).is_err());
    }
}

#[test]
fn trimmed_cylinder_lens_caps() {
    let mut t = Topology::new();
    let s = parallel_lens(&mut t, 2.);
    for p in [O, O + Z * 6.] {
        check(&t, s, p, Z, 8. * PI / 3. - 2. * 3_f64.sqrt());
        for n in [Z, -Z] {
            assert_eq!(solid_section_curves(&t, s, p, n, 0.001).unwrap().len(), 2);
        }
    }
}

#[test]
fn trimmed_cylinder_lens_interior_arc_split() {
    let mut t = Topology::new();
    let s = parallel_lens(&mut t, 2.);
    // The 120-degree left rim of the translated cylinder crosses at
    // its midpoint O. The other rim cuts this radial line at radius 2.
    check(&t, s, O, Vec3::new(0.25, 1., 0.), 12.);
    // This chord goes through the same split and the midpoint of the
    // next 60-degree piece, introduced by recursive root isolation.
    let a = PI / 12.;
    check(&t, s, O, Vec3::new(1., a.tan(), 0.), 24. * a.sin());
    // At O the plane x=0 merely touches the arc. The two slopes
    // disagree and must not be counted as a transverse crossing.
    for n in [X, -X] {
        assert!(solid_section_area(&t, s, O, n).is_err());
        assert!(solid_section_curves(&t, s, O, n, 0.001).is_err());
    }
}

#[test]
fn trimmed_cylinder_fitted_near_tangent() {
    let mut t = Topology::new();
    let s = crossed_rods(&mut t, 1.5, 0.);
    // The smaller cylinder cuts a strip |y| <= sqrt(1.5² - z²)
    // out of the radius-2 disk. The fit falls about 8e-8 short at
    // the extrema. Its hull alone would certify an empty section.
    for z in [1.5 - 5e-8, -1.5 + 5e-8] {
        for n in [Z, -Z] {
            let p = O + Z * z;
            assert!(solid_section_area(&t, s, p, n).is_err());
            assert!(solid_section_curves(&t, s, p, n, 0.001).is_err());
        }
    }
}

#[test]
fn trimmed_cylinder_transverse_fitted_knots() {
    let mut t = Topology::new();
    let s = crossed_rods(&mut t, 1.5, 0.);
    let y = Vec3::new(0., 1., 0.);
    let mut cuts = Vec::new();
    for id in remus_topology::explorer::solid_edges(&t, s).unwrap() {
        let edge = t.edge(id).unwrap();
        let EdgeCurve::NurbsCurve(c) = edge.curve() else {
            continue;
        };
        let (a, b) = edge.strict_domain().unwrap();
        for &k in c.knots() {
            if a.min(b) < k && k < a.max(b) {
                let h = c.evaluate(k).y();
                if (0.02..1.4).contains(&h.abs()) && !cuts.contains(&h) {
                    cuts.push(h);
                }
            }
        }
    }
    assert!(!cuts.is_empty());
    for h in cuts {
        let area = 4. * ((4. - h * h) * (2.25 - h * h)).sqrt();
        let result = solid_section_area(&t, s, O + y * h, y);
        assert!(result.is_ok(), "knot plane h={h:?} {result:?}");
        check(&t, s, O + y * h, y, area);
    }
}

fn cone_and_inclined_slab(op: BooleanOp, low: f64, high: f64) -> (Topology, SolidId) {
    // r = z for 1 <= z <= 5. The slab bounds low <= z + x/4 <= high.
    let mut topo = Topology::new();
    let cone = make_cone(&mut topo, 1., 5., 4.).unwrap();
    transform_solid(&mut topo, cone, &Mat4::translation(0., 0., 1.)).unwrap();
    let depth = (high - low) / (Z + X * 0.25).length();
    let block = make_box(&mut topo, 20., 20., depth).unwrap();
    let placement = Mat4::translation(0., 0., low)
        * Mat4::rotation_y(0.25_f64.atan())
        * Mat4::translation(-10., -10., 0.);
    transform_solid(&mut topo, block, &placement).unwrap();
    let body = boolean(&mut topo, op, cone, block).unwrap();
    (topo, body)
}

#[test]
fn section_across_a_bevelled_cone() {
    let (topo, body) = cone_and_inclined_slab(BooleanOp::Cut, 3., 12.);
    check(&topo, body, O + Z * 2., Z, 4. * PI);
    check(&topo, body, O + Z * 3., Z, 4.5 * PI);
    check(&topo, body, O + Z * 4.5, Z, 0.);
}

#[test]
fn two_oblique_trims_keep_both_circular_arcs() {
    let (topo, body) = cone_and_inclined_slab(BooleanOp::Intersect, 2.8, 3.2);
    // At z=3 the retained strip is |x| <= 0.8 inside a radius-three disk.
    let x = 0.8_f64;
    let expected = 2. * (x * (9. - x * x).sqrt() + 9. * (x / 3.).asin());
    check(&topo, body, O + Z * 3., Z, expected);
    let pieces = solid_section_curves(&topo, body, O + Z * 3., Z, 1e-4).unwrap();
    assert_eq!(pieces.iter().filter(|p| p.len() > 2).count(), 2);
}

#[test]
fn oblique_half_ellipse_and_deflection_on_a_bevel() {
    let (topo, body) = cone_and_inclined_slab(BooleanOp::Cut, 3., 12.);
    // Completing the square in x²+y²=(h-bx)² gives the ellipse
    // centre at x=-hb/(1-b²). Choose h to put it on the bevel.
    let b = -0.125;
    let k: f64 = 1. - b * b;
    let h = 3. * k / (1. - b / 4.);
    let normal = X * b + Z;
    let origin = O + Z * h;
    let major = h * normal.length() / k;
    let minor = h / k.sqrt();
    check(&topo, body, origin, normal, 0.5 * PI * major * minor);
    let tolerance = 1e-5;
    let pieces = solid_section_curves(&topo, body, origin, normal, tolerance).unwrap();
    let center = origin - (X - Z * b) * (h * b / k);
    let along = (X - Z * b).normalize().unwrap();
    let mut arcs = 0;
    for piece in pieces.iter().filter(|p| p.len() > 2) {
        arcs += 1;
        for &p in piece {
            assert!((p.x().hypot(p.y()) - p.z()).abs() < 1e-10);
            assert!(p.z() + p.x() / 4. <= 3. + 1e-10);
        }
        for pair in piece.windows(2) {
            // In the unit disk the midpoint lifts radially to the
            // arc's parameter midpoint.
            let d = (pair[0] - center) * 0.5 + (pair[1] - center) * 0.5;
            let r = (d.dot(along) / major).hypot(d.y() / minor);
            assert!(d.length() * (1. / r - 1.).abs() <= tolerance);
        }
    }
    assert!(arcs > 0);
    assert!(solid_section_curves(&topo, body, origin, normal, 1e-12).is_err());
}

#[test]
fn bevel_rejects_ambiguous_traces_and_off_cone_trims() {
    let (mut topo, body) = cone_and_inclined_slab(BooleanOp::Cut, 3., 12.);
    let reject = |t: &Topology, p, n| {
        assert!(solid_section_area(t, body, p, n).is_err());
        assert!(solid_section_curves(t, body, p, n, 0.001).is_err());
    };
    reject(&topo, O + Z * 3., Z + X * 0.25); // coincident bevel
    reject(&topo, O + Z * 2.4, Z); // tangent to the bevel
    reject(&topo, O + X, X); // open conic
    let shell = topo.solid(body).unwrap().outer_shell();
    let wall = *topo
        .shell(shell)
        .unwrap()
        .faces()
        .iter()
        .find(|&&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Cone(_)))
        .unwrap();
    let wrong = remus_math::surfaces::ConicalSurface::new(O, Z, 0.7).unwrap();
    topo.face_mut(wall)
        .unwrap()
        .set_surface(FaceSurface::Cone(wrong));
    reject(&topo, O + Z * 2., Z);
}

#[test]
fn open_conic_clear_of_a_coaxial_shoulder() {
    let mut topo = Topology::new();
    let cone = make_cone(&mut topo, 2., 1., 4.).unwrap();
    let base = make_cylinder(&mut topo, 3., 3.).unwrap();
    transform_solid(&mut topo, base, &Mat4::translation(0., 0., -2.)).unwrap();
    let body = boolean(&mut topo, BooleanOp::Fuse, cone, base).unwrap();
    // Above the shoulder the largest radius is 1.75. Only the
    // cylinder contributes to this rectangle of height three.
    check(&topo, body, O + X * 2., X, 6. * 5_f64.sqrt());
    for x in [1., 1.75, 1.75 + 1e-9] {
        assert!(solid_section_area(&topo, body, O + X * x, X).is_err());
        assert!(solid_section_curves(&topo, body, O + X * x, X, 0.001).is_err());
    }
}

// A remote piece of the same shell can intersect the plane, so the
// shell-wide range test alone must not be needed to skip this face.
fn check_cone_miss(topo: &Topology, body: SolidId, p: Point3, n: Vec3) {
    let shell = topo.shell(topo.solid(body).unwrap().outer_shell()).unwrap();
    let cut = Cut::new(p, n).unwrap();
    let mut limits = Limits::default();
    let mut checked = false;
    for &id in shell.faces() {
        let face = topo.face(id).unwrap();
        if let FaceSurface::Cone(cone) = face.surface() {
            cut.cone(topo, face, cone, &mut limits).unwrap();
            checked = true;
        }
    }
    assert!(checked && limits.spans.is_empty());
}

#[test]
fn trimmed_cone_excludes_the_opposite_nappe() {
    let (topo, body) = cone_and_inclined_slab(BooleanOp::Cut, 3., 12.);
    for n in [Z, -Z, Z + X * 0.25, -Z - X * 0.25] {
        let p = O - Z;
        check_cone_miss(&topo, body, p, n);
        assert_eq!(
            solid_section_area(&topo, body, p, n).unwrap().to_bits(),
            0_f64.to_bits()
        );
        assert!(
            solid_section_curves(&topo, body, p, n, 0.001)
                .unwrap()
                .is_empty()
        );
    }
}

#[test]
fn oblique_open_conic_misses_both_projected_rims() {
    let mut t = Topology::new();
    let s = make_cone(&mut t, 1., 5., 4.).unwrap();
    transform_solid(&mut t, s, &Mat4::translation(0., 0., 1.)).unwrap();
    // x + z/2 <= 7.5 throughout the frustum. The larger rim's
    // circumscribed ball extends beyond that plane.
    for n in [X + Z * 0.5, -X - Z * 0.5] {
        let p = O + X * 7.75;
        check_cone_miss(&t, s, p, n);
        assert_eq!(
            solid_section_area(&t, s, p, n).unwrap().to_bits(),
            0_f64.to_bits()
        );
        assert!(solid_section_curves(&t, s, p, n, 0.001).unwrap().is_empty());
        // Immediately inside the support the open branch cannot be discarded.
        let p = O + X * 7.49;
        assert!(solid_section_area(&t, s, p, n).is_err());
        assert!(solid_section_curves(&t, s, p, n, 0.001).is_err());
    }
}

fn capped_ring(topo: &mut Topology, axis: usize, op: BooleanOp) -> SolidId {
    capped_ring_at(topo, axis, op, 0.)
}

fn capped_ring_at(topo: &mut Topology, axis: usize, op: BooleanOp, offset: f64) -> SolidId {
    let ring = make_torus(topo, 6., 2., 8).unwrap();
    let mut size = [24.; 3];
    let mut base = [-12.; 3];
    size[axis] = 12.;
    base[axis] = offset;
    let tool = make_box(topo, size[0], size[1], size[2]).unwrap();
    transform_solid(topo, tool, &Mat4::translation(base[0], base[1], base[2])).unwrap();
    boolean(topo, op, ring, tool).unwrap()
}

#[test]
fn half_ring_discs_annuli_and_seam_sides() {
    let y = Z.cross(X);
    for op in [BooleanOp::Intersect, BooleanOp::Cut] {
        let keep = if matches!(op, BooleanOp::Intersect) {
            1.
        } else {
            -1.
        };
        for (axis, normal) in [(0, X), (1, y), (2, Z)] {
            let mut topo = Topology::new();
            let body = capped_ring(&mut topo, axis, op);
            if axis == 2 {
                check(&topo, body, O, Z, 48. * PI);
                check(&topo, body, O + Z * keep, Z, 24. * PI * 3_f64.sqrt());
                check(&topo, body, O - Z * keep, Z, 0.);
                check(&topo, body, O, X, 4. * PI);
            } else {
                check(&topo, body, O, normal, 8. * PI);
                check(&topo, body, O, Z.cross(normal), 4. * PI);
                check(&topo, body, O + Z, Z, 12. * PI * 3_f64.sqrt());
                let arcs = solid_section_curves(&topo, body, O, Z, 1e-4).unwrap();
                for piece in arcs {
                    for pair in piece.windows(2) {
                        let mid = pair[0] + (pair[1] - pair[0]) * 0.5;
                        assert!((mid - O).dot(normal) * keep >= -1e-12);
                        if piece.len() > 2 {
                            assert!(((pair[0] - O).length() - (mid - O).length()).abs() <= 1e-4);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn oblique_half_ring_area_and_deflection() {
    // In a central cut tilted by asin(s), a radial ray at angle a
    // has roots R sqrt(1-k²) ± sqrt(r²-R²k²), k=s cos(a).
    // Integrate the polar annulus independently. Central inversion
    // bisects its area for every cap orientation.
    let s = 0.2;
    let n = (X * 0.6 + Z.cross(X) * 0.8) * s + Z * (1. - s * s).sqrt();
    let count = 1024;
    let expected = (0..count)
        .map(|i| {
            let k = s * (PI * f64::from(i) / f64::from(count)).cos();
            12. * (1. - k * k).sqrt() * (4. - 36. * k * k).sqrt()
        })
        .sum::<f64>()
        * PI
        / f64::from(count);
    for axis in 0..3 {
        let mut topo = Topology::new();
        let body = capped_ring(&mut topo, axis, BooleanOp::Intersect);
        check(&topo, body, O, n, expected);
        // With the in-plane y axis normal to the cap, each branch
        // endpoint is also a cap crossing.
        if axis == 1 {
            check(&topo, body, O, X * s + Z * (1. - s * s).sqrt(), expected);
        }
        let budget = 2e-5;
        let curves = solid_section_curves(&topo, body, O, n, budget).unwrap();
        for piece in curves {
            if piece.len() == 2 {
                assert!(piece.iter().all(|p| p.0[axis].abs() < 1e-12));
                continue;
            }
            for pair in piece.windows(2) {
                let mid = pair[0] + (pair[1] - pair[0]) * 0.5;
                // Intersect the ray through each chord midpoint with
                // the two exact polar roots in this tilted plane.
                let len = (mid - O).length();
                let k = mid.z() / len;
                let root = 6. * (1. - k * k).sqrt();
                let half = (4. - 36. * k * k).sqrt();
                assert!(((len - root).abs() - half).abs() <= budget);
                assert!(mid.0[axis] >= -1e-12);
            }
        }
        let movement = Mat4::translation(12., -5., 0.25) * Mat4::rotation_y(0.61);
        transform_solid(&mut topo, body, &movement).unwrap();
        let center = movement.mul_point(O);
        check(
            &topo,
            body,
            center,
            movement.mul_point(O + n) - center,
            expected,
        );
    }
}

#[test]
fn half_ring_rejects_nodes_and_false_caps() {
    let mut topo = Topology::new();
    let body = capped_ring(&mut topo, 0, BooleanOp::Intersect);
    let reject = |t: &Topology, p, n| {
        assert!(solid_section_area(t, body, p, n).is_err());
        assert!(solid_section_curves(t, body, p, n, 0.01).is_err());
    };
    reject(&topo, O + X * 4., X);
    reject(&topo, O, X + Z * 2e-15);
    assert!(solid_section_curves(&topo, body, O, X + Z, 1e-20).is_err());
    let faces = topo
        .shell(topo.solid(body).unwrap().outer_shell())
        .unwrap()
        .faces();
    let cap = faces
        .iter()
        .copied()
        .find(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Plane { .. }))
        .unwrap();
    topo.face_mut(cap).unwrap().set_reversed(true);
    reject(&topo, O, Z);
    topo.face_mut(cap).unwrap().set_reversed(false);
    let rim = topo
        .wire(topo.face(cap).unwrap().outer_wire())
        .unwrap()
        .edges()[0]
        .edge();
    topo.edge_mut(rim).unwrap().set_trim(None);
    reject(&topo, O, X + Z);
}

#[test]
fn parallel_cut_distinguishes_the_two_sides_of_the_disc_caps() {
    // x=1. Integrate the heights of the two lobes by radial shells,
    // y=sqrt(rho²-1), rho=6+2 cos(t).
    let mut topo = Topology::new();
    let body = capped_ring(&mut topo, 0, BooleanOp::Intersect);
    let area = (0..512)
        .map(|i| {
            let t = f64::from(i) * PI / 512.;
            let rho = 6. + 2. * t.cos();
            16. * t.sin().powi(2) * rho / (rho * rho - 1.).sqrt()
        })
        .sum::<f64>()
        * PI
        / 512.;
    check(&topo, body, O + X, X, area);
    check(&topo, body, O - X, X, 0.);
}

#[test]
fn equatorial_cap_requires_its_actual_meridian_seam() {
    let mut topo = Topology::new();
    let body = capped_ring(&mut topo, 2, BooleanOp::Intersect);
    let faces = topo
        .shell(topo.solid(body).unwrap().outer_shell())
        .unwrap()
        .faces();
    let wall = faces
        .iter()
        .map(|&id| topo.face(id).unwrap())
        .find(|face| matches!(face.surface(), FaceSurface::Torus(_)))
        .unwrap();
    let seam = topo
        .wire(wall.outer_wire())
        .unwrap()
        .edges()
        .iter()
        .find(|oe| !topo.edge(oe.edge()).unwrap().is_closed())
        .unwrap()
        .edge();
    let edge = topo.edge_mut(seam).unwrap();
    let (a, b) = edge.trim().unwrap();
    // Same endpoints but the complementary arc through the wrong half.
    edge.set_trim(Some((a, b - TAU)));
    assert!(solid_section_area(&topo, body, O, Z).is_err());
    assert!(solid_section_curves(&topo, body, O, X + Z, 0.01).is_err());
}

#[test]
fn half_ring_offset_cap_does_not_fill_the_equator() {
    let mut topo = Topology::new();
    let body = capped_ring_at(&mut topo, 2, BooleanOp::Intersect, 1e-14);
    // The boolean retains z >= 1e-14. The support plane misses the
    // material even though the offset is inside the rim fitting error.
    for n in [Z, -Z] {
        assert!(matches!(
            solid_section_area(&topo, body, O, n),
            Err(OperationsError::Unsupported { .. })
        ));
        assert!(matches!(
            solid_section_curves(&topo, body, O, n, 0.01),
            Err(OperationsError::Unsupported { .. })
        ));
    }
    check(&topo, body, O + Z, Z, 24. * PI * 3_f64.sqrt());
    check(&topo, body, O - Z, Z, 0.);
}

#[test]
fn half_ring_regular_folds_meet_tight_deflection() {
    let mut topo = Topology::new();
    let body = capped_ring(&mut topo, 1, BooleanOp::Intersect);
    let n = X * 0.2 + Z * 0.96_f64.sqrt();
    let budget = 1e-7;
    for normal in [n, -n] {
        let curves = solid_section_curves(&topo, body, O, normal, budget).unwrap();
        assert_eq!(curves.len(), 4);
        assert_eq!(curves.iter().filter(|p| p.len() == 2).count(), 2);
        for piece in curves.iter().filter(|p| p.len() > 2) {
            assert!(piece.len() <= MAX_CHORD_SEGMENTS + 1);
            assert!(piece[0].y().abs() < 1e-12);
            assert!(piece.last().unwrap().y().abs() < 1e-12);
            for pair in piece.windows(2) {
                for t in [0., 0.25, 0.5, 0.75, 1.] {
                    let p = pair[0] + (pair[1] - pair[0]) * t;
                    assert!(p.y() >= -1e-12 && (p - O).dot(n).abs() < 1e-12);
                    // Independent polar roots along the ray through this point.
                    let len = (p - O).length();
                    let k = p.z() / len;
                    let center = 6. * (1. - k * k).sqrt();
                    let half = (4. - 36. * k * k).sqrt();
                    assert!(((len - center).abs() - half).abs() <= budget);
                }
            }
        }
    }
}

fn sphere_pair(t: &mut Topology, r: f64, q: f64, d: Vec3, op: BooleanOp) -> SolidId {
    let a = make_sphere(t, r, 16).unwrap();
    let b = make_sphere(t, q, 16).unwrap();
    transform_solid(t, b, &Mat4::translation(d.x(), d.y(), d.z())).unwrap();
    boolean(t, op, a, b).unwrap()
}

#[test]
fn sphere_pair_shared_rim_and_parallel_disks() {
    // A transverse pair splits the shared circle at hemisphere seams.
    // Along the pole axis it is a single edge, also used as a hole.
    for axis in [X, Z] {
        for (op, left, rim, right) in [
            (BooleanOp::Intersect, 9., 16., 9.),
            (BooleanOp::Fuse, 21., 16., 21.),
            (BooleanOp::Cut, 12., 0., 0.),
        ] {
            let mut t = Topology::new();
            let s = sphere_pair(&mut t, 5., 5., axis * 6., op);
            for (x, disk) in [(2., left), (3., rim), (4., right)] {
                check(&t, s, O + axis * x, axis, PI * disk);
            }
        }
    }
}

#[test]
fn sphere_pair_oblique_and_offset_sections() {
    let mid = O + X * 3.;
    let oblique = X * 3. + Z * 4.;
    // Each disk loses the squared plane offset from its squared radius.
    // Two equal disks with half separation x cut off two equal segments.
    for (p, n, r2, x) in [
        (mid, oblique, 25. - 1.8 * 1.8, 2.4_f64),
        (O + Z * 3., Z, 16., 3.),
        (O + Z * 4.5, Z, 4.75, 3.),
    ] {
        let y = (r2 - x * x).max(0.).sqrt();
        let lens = 2. * (r2 * y.atan2(x) - x * y);
        for (op, expected) in [
            (BooleanOp::Intersect, lens),
            (BooleanOp::Fuse, 2. * PI * r2 - lens),
            (BooleanOp::Cut, PI * r2 - lens),
        ] {
            let mut t = Topology::new();
            let s = sphere_pair(&mut t, 5., 5., X * 6., op);
            check(&t, s, p, n, expected);
        }
    }
}

#[test]
fn sphere_pair_shallow_lens_and_chords() {
    // Half the common chord is h. Expanding asin(h/r) - h/r * cos(asin(h/r))
    // avoids subtracting two nearly equal terms in the reference area.
    let d = 10. - 2e-6;
    let h = ((10. - d) * (10. + d) * 0.25_f64).sqrt();
    let expected = 4. * h.powi(3) / 15. * (1. + 0.3 * (h / 5.).powi(2));
    let mut t = Topology::new();
    let s = sphere_pair(&mut t, 5., 5., X * d, BooleanOp::Intersect);
    for n in [Z, -Z] {
        let area = solid_section_area(&t, s, O, n).unwrap();
        assert!((area / expected - 1.).abs() < 1e-7);
        let tolerance = 1e-9;
        let arcs = solid_section_curves(&t, s, O, n, tolerance).unwrap();
        assert_eq!(arcs.len(), 2);
        for arc in arcs {
            let center = if arc[arc.len() / 2].x() > d / 2. {
                O
            } else {
                O + X * d
            };
            for pair in arc.windows(2) {
                let m = pair[0] + (pair[1] - pair[0]) * 0.5;
                assert!(((pair[0] - center).length() - 5.).abs() < 1e-12);
                assert!(((m - center).length() - 5.).abs() <= tolerance);
            }
        }
        assert!(solid_section_curves(&t, s, O, n, 1e-18).is_err());
    }
}

#[test]
fn sphere_pair_unequal_radii_and_displaced_plane() {
    // In the meridian the common half-chord is 4, with offsets 3 and 0.
    // The lens consists of a small segment and a semicircle.
    let mut t = Topology::new();
    let s = sphere_pair(&mut t, 5., 4., X * 3., BooleanOp::Intersect);
    let displacement = Mat4::translation(123., -234., 345.);
    transform_solid(&mut t, s, &displacement).unwrap();
    let center = Point3::new(123., -234., 345.);
    check(
        &t,
        s,
        center + X * 500.,
        Z,
        25. * 0.6_f64.acos() - 12. + 8. * PI,
    );
    check(&t, s, center + X * 3., X, 16. * PI);
    check(&t, s, center + X * 4., X, 9. * PI);
}

#[test]
fn sphere_pair_charges_trim_disagreement_to_the_chord_budget() {
    let mut t = Topology::new();
    let s = sphere_pair(&mut t, 5., 5., X * 6., BooleanOp::Intersect);
    let mut count = 0;
    for id in remus_topology::explorer::solid_edges(&t, s).unwrap() {
        let edge = t.edge_mut(id).unwrap();
        if let EdgeCurve::Circle(c) = edge.curve()
            && (c.radius() - 4.).abs() < 1e-12
        {
            let moved =
                Circle3D::new_with_ref(c.center(), c.normal(), c.radius() + 5e-8, c.u_axis())
                    .unwrap();
            let trim = edge.strict_domain().unwrap();
            edge.set_curve(EdgeCurve::Circle(moved));
            edge.set_trim(Some(trim));
            count += 1;
        }
    }
    assert!(count > 0);
    for normal in [Z, -Z] {
        let pieces = solid_section_curves(&t, s, O, normal, 1e-3).unwrap();
        assert_eq!(pieces.len(), 2);
        // Emitted pieces share the same pair of endpoints, in either order.
        for p in [pieces[0].first().unwrap(), pieces[0].last().unwrap()] {
            assert!(pieces[1].first() == Some(p) || pieces[1].last() == Some(p));
        }
        assert!(matches!(
            solid_section_curves(&t, s, O, normal, 1e-9),
            Err(OperationsError::Unsupported { reason, .. })
                if reason == "section join exceeds deflection budget"
        ));
    }
}

#[test]
fn sphere_pair_refuses_ambiguous_trim() {
    let mut t = Topology::new();
    let s = sphere_pair(&mut t, 5., 5., X * 6., BooleanOp::Fuse);
    let reject = |t: &Topology, p, n| {
        assert!(solid_section_area(t, s, p, n).is_err());
        assert!(solid_section_curves(t, s, p, n, 0.01).is_err());
    };
    // Two disks touch at a branch point. A tiny tilt through the rim
    // centre must not be read as a coincident plane either.
    reject(&t, O + Z * 4., Z);
    reject(&t, O + X * 3., X + Z * 1e-16);
    let face = t.shell(t.solid(s).unwrap().outer_shell()).unwrap().faces()[0];
    t.face_mut(face).unwrap().set_reversed(true);
    reject(&t, O, Z);
}

// An affine image of the unit sphere, assembled from four closed
// longitude intervals. Nonuniform knots change the parameter speed.
fn ellipsoid(topo: &mut Topology, radii: [f64; 3]) -> SolidId {
    use remus_math::nurbs::{curve::NurbsCurve, surface::NurbsSurface};
    use remus_topology::{
        edge::Edge,
        shell::Shell,
        vertex::Vertex,
        wire::{OrientedEdge, Wire},
    };
    let x = X * radii[0];
    let y = Vec3::new(0., radii[1], 0.);
    let z = Z * radii[2];
    let points = |v: Vec3| vec![O - z, O - z + v, O + v, O + z + v, O + z];
    let vectors = [x, y, -x, -y];
    let k = vec![0., 0., 0., 0.35, 0.35, 1., 1., 1.];
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let a = vec![1., w, 1., w, 1.];
    let low = topo.add_vertex(Vertex::new(O - z, 1e-7));
    let high = topo.add_vertex(Vertex::new(O + z, 1e-7));
    let rails = vectors.map(|v| {
        let c = NurbsCurve::new(2, k.clone(), points(v), a.clone()).unwrap();
        let mut edge = Edge::new(low, high, EdgeCurve::NurbsCurve(c));
        edge.set_trim(Some((0., 1.)));
        topo.add_edge(edge)
    });
    let mut faces = Vec::new();
    for i in 0..4 {
        let j = (i + 1) % 4;
        let s = NurbsSurface::new(
            2,
            2,
            vec![0., 0., 0., 1., 1., 1.],
            k.clone(),
            vec![
                points(vectors[i]),
                points(vectors[i] + vectors[j]),
                points(vectors[j]),
            ],
            vec![a.clone(), a.iter().map(|p| p * w).collect(), a.clone()],
        )
        .unwrap();
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(rails[j], true),
                    OrientedEdge::new(rails[i], false),
                ],
                true,
            )
            .unwrap(),
        );
        faces.push(topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(s))));
    }
    faces.rotate_left(1);
    faces.swap(0, 2);
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

#[test]
fn ellipsoid_cuts_follow_the_full_affine_image() {
    let mut topo = Topology::new();
    let body = ellipsoid(&mut topo, [6., 4., 3.]);
    check(&topo, body, O, Z, 24. * PI);
    check(&topo, body, O + X * 3., X, 9. * PI);
    check(&topo, body, O + Z * 4., Z, 0.);
    let n = X + Z * 2.;
    let p = O + X * 3.;
    let expected = PI * 72. * 5.0_f64.sqrt() / 72.0_f64.sqrt() * (1. - 9. / 72.);
    check(&topo, body, p, n, expected);
    let pieces = solid_section_curves(&topo, body, p, n, 0.0001).unwrap();
    assert_eq!(pieces.len(), 1);
    let equation = |p: Point3| (p.x() / 6.).powi(2) + (p.y() / 4.).powi(2) + (p.z() / 3.).powi(2);
    for segment in pieces[0].windows(2) {
        let a = segment[0];
        let b = segment[1];
        assert!((equation(a) - 1.).abs() < 1e-12);
        let mid = a + (b - a) * 0.5;
        let q = equation(mid);
        // A radial line in the cut plane through the ellipse centre.
        let center = Point3::new(1.5, 0., 0.75);
        let lambda = ((1. - 0.125) / (q - 0.125)).sqrt();
        assert!((mid - center).length() * (lambda - 1.) < 0.0001);
    }
}

#[test]
fn ellipsoid_sections_require_complete_rims_and_unchanged_middle_controls() {
    let mut topo = Topology::new();
    let body = ellipsoid(&mut topo, [3., 3., 6.]);
    check(&topo, body, O + Z * 3., Z, 6.75 * PI);
    let face = topo
        .shell(topo.solid(body).unwrap().outer_shell())
        .unwrap()
        .faces()[0];
    let f = topo.face(face).unwrap();
    let FaceSurface::Nurbs(s) = f.surface() else {
        unreachable!()
    };
    let mut rows = s.control_points().to_vec();
    rows[1][2] = rows[1][2] + X * 1e-4;
    let altered = s.with_control_points(rows).unwrap();
    let rail = topo.wire(f.outer_wire()).unwrap().edges()[0].edge();
    let mut short = topo.clone();
    short.edge_mut(rail).unwrap().set_trim(Some((0., 0.99)));
    topo.face_mut(face)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(altered));
    for bad in [&topo, &short] {
        assert!(matches!(
            solid_section_area(bad, body, O, Z),
            Err(OperationsError::Unsupported { .. })
        ));
        assert!(matches!(
            solid_section_curves(bad, body, O, Z, 0.001),
            Err(OperationsError::Unsupported { .. })
        ));
    }
}

#[test]
fn placed_ellipsoid_preserves_sections_and_refuses_unresolved_limits() {
    let mut topo = Topology::new();
    let body = ellipsoid(&mut topo, [6., 6., 3.]);
    let turn = Mat4::rotation_y(0.47);
    let shift = Mat4::translation(35., -123., 25.);
    transform_solid(&mut topo, body, &turn).unwrap();
    transform_solid(&mut topo, body, &shift).unwrap();
    let n = turn.mul_point(O + Z) - O;
    let origin = shift.mul_point(O);
    check(&topo, body, origin + n * 1.5, n, 27. * PI);
    check(&topo, body, origin + n * 3.1, n, 0.);
    assert!(matches!(
        solid_section_area(&topo, body, origin + n * 3., n),
        Err(OperationsError::Unsupported { .. })
    ));
    assert!(matches!(
        solid_section_curves(&topo, body, origin, n, 1e-16),
        Err(OperationsError::Unsupported { .. })
    ));
}

#[test]
fn ellipsoid_cannot_ignore_a_bowed_face_trim() {
    use remus_math::{
        curves2d::{Curve2D, Line2D, NurbsCurve2D},
        vec::{Point2, Vec2},
    };
    use remus_topology::pcurve::PCurve;

    let mut topo = Topology::new();
    let body = ellipsoid(&mut topo, [3., 3., 6.]);
    let id = topo
        .shell(topo.solid(body).unwrap().outer_shell())
        .unwrap()
        .faces()[0];
    let wire = topo.face(id).unwrap().outer_wire();
    let edge = topo.wire(wire).unwrap().edges()[0].edge();
    let start = Point2::new(1., 0.);
    let line = Line2D::new(start, Vec2::new(0., 1.)).unwrap();
    topo.set_pcurve_oriented(edge, id, true, PCurve::new(Curve2D::Line(line), 0., 1.))
        .unwrap();
    check(&topo, body, O, Z, 9. * PI);
    for weight in [1., 1.5 * f64::EPSILON] {
        let straight = NurbsCurve2D::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            vec![start, Point2::new(1., 0.5), Point2::new(1., 1.)],
            vec![weight; 3],
        )
        .unwrap();
        topo.set_pcurve_oriented(
            edge,
            id,
            true,
            PCurve::new(Curve2D::Nurbs(straight), 0., 1.),
        )
        .unwrap();
        check(&topo, body, O, Z, 9. * PI);
    }
    let collapsed = NurbsCurve2D::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![start, Point2::new(1., 0.5), Point2::new(1., 1.)],
        vec![1e-20; 3],
    )
    .unwrap();
    assert_eq!(collapsed.evaluate(1.), start);
    topo.set_pcurve_oriented(
        edge,
        id,
        true,
        PCurve::new(Curve2D::Nurbs(collapsed), 0., 1.),
    )
    .unwrap();
    assert!(matches!(
        solid_section_area(&topo, body, O, Z),
        Err(OperationsError::Unsupported { .. })
    ));
    assert!(matches!(
        solid_section_curves(&topo, body, O, Z, 0.01),
        Err(OperationsError::Unsupported { .. })
    ));
    let bow = NurbsCurve2D::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![start, Point2::new(0.5, 0.5), Point2::new(1., 1.)],
        vec![1.; 3],
    )
    .unwrap();
    topo.set_pcurve_oriented(edge, id, true, PCurve::new(Curve2D::Nurbs(bow), 0., 1.))
        .unwrap();
    assert!(matches!(
        solid_section_area(&topo, body, O, Z),
        Err(OperationsError::Unsupported { .. })
    ));
    assert!(matches!(
        solid_section_curves(&topo, body, O, Z, 0.01),
        Err(OperationsError::Unsupported { .. })
    ));
}

#[test]
fn ellipsoid_requires_evaluable_knot_spans() {
    use remus_math::nurbs::surface::NurbsSurface;
    let mut topo = Topology::new();
    let body = ellipsoid(&mut topo, [3., 3., 6.]);
    let id = topo
        .shell(topo.solid(body).unwrap().outer_shell())
        .unwrap()
        .faces()[0];
    let FaceSurface::Nurbs(s) = topo.face(id).unwrap().surface() else {
        unreachable!()
    };
    let end = 1e-310;
    let collapsed = NurbsSurface::new(
        2,
        2,
        vec![0., 0., 0., end, end, end],
        s.knots_v().to_vec(),
        s.control_points().to_vec(),
        s.weights().to_vec(),
    )
    .unwrap();
    // Evaluating this carrier directly would overflow the first basis
    // division and trip the evaluator's debug assertion.
    assert!(end.recip().is_infinite());
    topo.face_mut(id)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(collapsed));
    assert!(matches!(
        solid_section_area(&topo, body, O, Z),
        Err(OperationsError::Unsupported { .. })
    ));
    assert!(matches!(
        solid_section_curves(&topo, body, O, Z, 0.01),
        Err(OperationsError::Unsupported { .. })
    ));
}
