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
