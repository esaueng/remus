#![allow(clippy::unwrap_used)]
use super::super::validate;
use super::*;
use crate::primitives::make_box;
use remus_topology::explorer::{edge_to_face_map, solid_edges, solid_faces};

const O: Point3 = Point3::new(0., 0., 0.);
fn incident(topo: &Topology, solid: SolidId, p: Point3) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let e = topo.edge(id).unwrap();
            [e.start(), e.end()]
                .iter()
                .any(|&v| (topo.vertex(v).unwrap().point() - p).length() < 1e-10)
        })
        .collect()
}

fn single() -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10., 20., 30.).unwrap();
    let edges = incident(&topo, solid, O);
    let result = fillet_setback_g2(&mut topo, solid, &edges, 1., 2.).unwrap();
    validate(&topo, solid).unwrap();
    validate(&topo, result).unwrap();
    (topo, result)
}

#[test]
fn diagonal_and_each_stripe_classify_on_both_sides() {
    use remus_check::classify::{
        ClassifyOptions,
        PointClassification::{Inside, Outside},
        classify_point,
    };
    let (topo, result) = single();
    assert_eq!(solid_faces(&topo, result).unwrap().len(), 15);
    let u = 1.525_212_404_587_56_f64;
    let section = 0.5 * u / (1. + u);
    let cut = 1. - (1. - section).powi(2) + 1. / 27.;
    for (delta, want) in [(-0.015, Outside), (0.015, Inside)] {
        let a = cut + delta;
        let b = section + delta;
        for p in [
            Point3::new(a, a, a),
            Point3::new(5., b, b),
            Point3::new(b, 6., b),
            Point3::new(b, b, 7.),
        ] {
            assert_eq!(
                classify_point(&topo, result, p, &ClassifyOptions::default()).unwrap(),
                want,
                "{p:?}"
            );
        }
    }
}

use remus_math::nurbs::projection::project_point_to_surface;
use remus_topology::face::FaceId;

// Compare the second fundamental forms in world coordinates. Project the
// three unit vectors into the tangent plane using its reciprocal basis.
fn jet(topo: &Topology, id: FaceId, p: Point3) -> (Vec3, [f64; 9]) {
    let face = topo.face(id).unwrap();
    let FaceSurface::Nurbs(s) = face.surface() else {
        let FaceSurface::Plane { normal, d } = face.surface() else {
            unreachable!()
        };
        assert!((crate::dot_normal_point(*normal, p) - d).abs() < 1e-10);
        return (face.effective_plane_normal().unwrap(), [0.; 9]);
    };
    let hit = project_point_to_surface(s, p, 1e-12).unwrap();
    assert!(hit.distance < 1e-10, "{p:?} -> {hit:?}");
    let d = s.derivatives(hit.u, hit.v, 2);
    let (x, y) = (d[1][0], d[0][1]);
    let n = x.cross(y).normalize().unwrap() * if face.is_reversed() { -1. } else { 1. };
    let scale = x.cross(y).dot(n).recip();
    let u = y.cross(n) * scale;
    let v = n.cross(x) * scale;
    let form = std::array::from_fn(|k| {
        let (i, j) = (k / 3, k % 3);
        (d[2][0] * (u.0[i] * u.0[j])
            + d[1][1] * (u.0[i] * v.0[j] + u.0[j] * v.0[i])
            + d[0][2] * (v.0[i] * v.0[j]))
            .dot(n)
    });
    (n, form)
}

#[test]
fn every_seam_has_the_same_tangent_plane_and_curvature_tensor() {
    let (topo, solid) = single();
    let map = edge_to_face_map(&topo, solid).unwrap();
    let kind = |id| match topo.face(id).unwrap().surface() {
        FaceSurface::Plane { .. } => 0,
        FaceSurface::Nurbs(s) if s.degree_v() == 1 => 1,
        FaceSurface::Nurbs(_) => 2,
        _ => unreachable!(),
    };
    let mut counts = [0; 4];
    for edge in solid_edges(&topo, solid).unwrap() {
        let faces = &map[&edge.index()];
        assert_eq!(faces.len(), 2);
        let mut pair = [kind(faces[0]), kind(faces[1])];
        pair.compact_sort_unstable();
        let edge = topo.edge(edge).unwrap();
        let a = topo.vertex(edge.start()).unwrap().point();
        let b = topo.vertex(edge.end()).unwrap().point();
        match pair {
            [0, 0] => continue,
            [0, 1] if matches!(edge.curve(), EdgeCurve::Line) => counts[0] += 1,
            [0, 1] => continue, // A sharp end cap at the far end of a stripe.
            [0, 2] => counts[1] += 1,
            [1, 2] => counts[2] += 1,
            [2, 2] => counts[3] += 1,
            _ => unreachable!(),
        }
        let (lo, hi) = edge.strict_domain().unwrap();
        for f in [0., 0.07, 0.23, 0.5, 0.87, 1.] {
            let p = edge
                .curve()
                .evaluate_with_endpoints(lo + f * (hi - lo), a, b);
            let (n, h) = jet(&topo, faces[0], p);
            let (m, k) = jet(&topo, faces[1], p);
            assert!((n - m).length() < 1e-8, "{p:?} {pair:?}: {n:?}, {m:?}");
            assert!(
                h.iter().zip(k).all(|(x, y)| (x - y).abs() < 1e-8),
                "{p:?} {pair:?}: {h:?}, {k:?}"
            );
            if pair == [1, 2] {
                let mut coords = p.0;
                coords.compact_sort_by(f64::total_cmp);
                assert!((coords[2] - 2.).abs() < 1e-10);
                if (coords[1] - coords[0]).abs() < 1e-10 {
                    assert!((h[0] + h[4] + h[8] + CENTER.recip()).abs() < 1e-9);
                }
            }
            if pair == [0, 2] {
                let mut coords = p.0;
                coords.compact_sort_by(f64::total_cmp);
                assert!(coords[0].abs() < 1e-10 && coords[2] >= 1.125 - 1e-10);
            }
        }
    }
    assert_eq!(counts, [6, 6, 6, 6]);
}

#[test]
fn parallel_stripes_remove_the_exact_ball_area() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 7., 8., 9.).unwrap();
    let edges: Vec<_> = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&e| {
            let edge = topo.edge(e).unwrap();
            let p = topo.vertex(edge.start()).unwrap().point();
            let q = topo.vertex(edge.end()).unwrap().point();
            (p.z() - q.z()).abs() > 8.
        })
        .collect();
    let result = fillet_setback_g2(&mut topo, solid, &edges, 1.5, 15.).unwrap();
    validate(&topo, result).unwrap();
    let mut arcs = 0;
    for id in solid_edges(&topo, result).unwrap() {
        if let EdgeCurve::NurbsCurve(c) = topo.edge(id).unwrap().curve() {
            arcs += 1;
            assert!((c.curvature(0.5).unwrap().recip() - 1.5 * 1.388_601_109_572_55).abs() < 1e-11);
            for t in [0., 1.] {
                assert!(c.curvature(t).unwrap() < 1e-10);
            }
            // Simpson integration of the actual cut area in contact coordinates.
            let a = c.evaluate(0.);
            let b = c.evaluate(1.);
            let p = Point3::new(
                if a.x() + b.x() > 7. { 7. } else { 0. },
                if a.y() + b.y() > 8. { 8. } else { 0. },
                a.z(),
            );
            let x = (a - p).normalize().unwrap();
            let y = (b - p).normalize().unwrap();
            let n = 1024;
            let sum: f64 = (0..=n)
                .map(|i| {
                    let t = f64::from(i) / f64::from(n);
                    let weight = if i == 0 || i == n {
                        1.
                    } else if i % 2 == 0 {
                        2.
                    } else {
                        4.
                    };
                    weight * (c.evaluate(t) - p).dot(x) * c.derivatives(t, 1)[1].dot(y)
                })
                .sum();
            assert!(
                (sum / (3. * f64::from(n)) - 2.25 * (1. - std::f64::consts::FRAC_PI_4)).abs()
                    < 1e-10
            );
        }
    }
    assert_eq!(arcs, 8);
}

#[test]
fn full_symmetry_and_bounds_throughout_the_patch() {
    let (topo, solid) = single();
    let charts: Vec<_> = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|id| {
            let face = topo.face(id).unwrap();
            let FaceSurface::Nurbs(s) = face.surface() else {
                return None;
            };
            (s.degree_v() > 1).then_some((s, face.is_reversed()))
        })
        .collect();
    assert_eq!(charts.len(), 6);
    for i in 0..=8 {
        for j in 0..=8 {
            let t = f64::from(i) / 8.;
            let v = f64::from(j) / 8.;
            let mut points = Vec::new();
            for &(s, reversed) in &charts {
                let p = s.evaluate(t, v);
                let n = s.normal(t, v).unwrap() * if reversed { -1. } else { 1. };
                assert!(n.0.iter().all(|&x| x < 1e-9));
                assert!(p.0.iter().all(|&x| (-1e-10..=2. + 1e-10).contains(&x)));
                points.push(p);
            }
            let p = points[0];
            for [a, b, c] in [
                [0, 1, 2],
                [1, 0, 2],
                [2, 1, 0],
                [1, 2, 0],
                [2, 0, 1],
                [0, 2, 1],
            ] {
                let target = Point3::new(p.0[a], p.0[b], p.0[c]);
                assert!(points.iter().any(|&q| (target - q).length() < 1e-10));
            }
        }
    }
}

#[test]
fn rotated_all_edges_and_rollback() {
    use remus_math::mat::Mat4;
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 7., 8., 9.).unwrap();
    let m = Mat4::translation(41., -53., 17.) * Mat4::rotation_y(0.45) * Mat4::rotation_z(0.39);
    crate::transform::transform_solid(&mut topo, solid, &m).unwrap();
    let edges = solid_edges(&topo, solid).unwrap();
    let faces = topo.num_faces();
    let discarded = remus_topology::transaction::run_transacted(&mut topo, |live| {
        let result = fillet_setback_g2(live, solid, &edges, 0.6, 1.8).unwrap();
        validate(live, result).unwrap();
        remus_topology::validation::validate_boundary_authority(live).unwrap();
        assert_eq!(solid_faces(live, result).unwrap().len(), 6 + 12 + 8 * 6);
        Err::<(), _>(result)
    })
    .unwrap_err();
    assert!(topo.solid(discarded).is_err());
    assert_eq!(topo.num_faces(), faces);
    validate(&topo, solid).unwrap();
}

#[test]
fn bad_dimensions_interference_mitres_and_foreign_edges_are_atomic() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10., 20., 30.).unwrap();
    let other = make_box(&mut topo, 7., 8., 9.).unwrap();
    let edges = incident(&topo, solid, O);
    let foreign = incident(&topo, other, O);
    let all = solid_edges(&topo, solid).unwrap();
    let mut mixed = edges.clone();
    mixed.push(
        *incident(&topo, solid, Point3::new(10., 0., 0.))
            .iter()
            .find(|e| !edges.contains(e))
            .unwrap(),
    );
    let before = topo.allocated_slot_count();
    for (ids, r, s) in [
        (&edges, 0., 2.),
        (&edges, 1., 1.),
        (&edges, 1., 1. + 1e-9),
        (&edges, 1., f64::NAN),
        (&edges, 1., 10.),
        (&all, 1., 5.),
        (&foreign, 1., 2.),
        (&mixed, 1., 2.),
    ] {
        assert!(fillet_setback_g2(&mut topo, solid, ids, r, s).is_err());
        assert_eq!(topo.allocated_slot_count(), before);
        validate(&topo, solid).unwrap();
    }
}

#[test]
fn watertight_mesh_and_volume_between_the_limits() {
    let (topo, result) = single();
    let mesh = crate::tessellate::tessellate_solid(&topo, result, 0.01).unwrap();
    assert!(crate::tessellate::is_watertight(&mesh));
    let volume = crate::measure::solid_volume(&topo, result, 0.005).unwrap();
    let sharp = 6000. - 54. * (1. - std::f64::consts::FRAC_PI_4);
    assert!((sharp - 8. ..sharp).contains(&volume), "{volume}");
}

#[test]
fn parallel_edges_with_different_angles_have_individual_equal_area_sections() {
    use remus_topology::{builder::make_polygon_wire, face::Face};
    let mut topo = Topology::new();
    let points = [O, Point3::new(8., 0., 0.), Point3::new(6., 8., 0.)];
    let z = Vec3::new(0., 0., 1.);
    let wire = make_polygon_wire(&mut topo, &points, 1e-7).unwrap();
    let face = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: z, d: 0. },
    ));
    let solid = crate::extrude::extrude(&mut topo, face, z, 4.).unwrap();
    let edges: Vec<_> = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let e = topo.edge(id).unwrap();
            let delta =
                topo.vertex(e.end()).unwrap().point() - topo.vertex(e.start()).unwrap().point();
            delta.cross(z).length() < 1e-10
        })
        .collect();
    let result = fillet_setback_g2(&mut topo, solid, &edges, 1., 2.).unwrap();
    validate(&topo, result).unwrap();
    // Each circular chip is one pair of tangent triangles less a sector.
    // The half exterior angles of the three corners add to pi.
    let loss = (0..3)
        .map(|i| {
            let a = (points[(i + 1) % 3] - points[i]).normalize().unwrap();
            let b = (points[(i + 2) % 3] - points[i]).normalize().unwrap();
            (a + b).length() / (a - b).length()
        })
        .sum::<f64>()
        - std::f64::consts::PI;
    let actual = crate::measure::mass_properties(&topo, result).unwrap().mass;
    assert!(
        (actual - 4. * (32. - loss)).abs() < 1e-7,
        "{actual}, {loss}"
    );
}

#[test]
fn unresolved_translated_quintic_refuses_atomically() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10., 20., 30.).unwrap();
    let d = f64::from(2).powi(40);
    let m = remus_math::mat::Mat4::translation(d, d, d);
    crate::transform::transform_solid(&mut topo, solid, &m).unwrap();
    let edges = incident(&topo, solid, Point3::new(d, d, d));
    assert_eq!(edges.len(), 3);
    let counts = (topo.num_faces(), topo.num_vertices());
    let err = fillet_setback_g2(&mut topo, solid, &edges, 1., 2.).unwrap_err();
    assert!(
        matches!(err, OperationsError::Unsupported { .. }),
        "{err:?}"
    );
    assert_eq!(counts, (topo.num_faces(), topo.num_vertices()));
    validate(&topo, solid).unwrap();
}

#[test]
fn distant_end_of_oblique_stripe_must_retain_curvature() {
    // Advance on a 3-4-5 direction. Both rails and both apices are
    // exact at either end, but only the near arm poles retain enough
    // significant digits to meet the prescribed curvature.
    let a = Vec3::new(3., 4., 0.);
    let b = Vec3::new(0., 0., 5.);
    let end = |apex: Point3| End {
        apex,
        chord: b - a,
        points: vec![apex + a, apex + b],
    };
    let mut near = Model::default();
    let advance = Vec3::new(4., -3., 0.);
    near.g2_stripe(end(O), end(O + advance), 5.).unwrap();
    let mut far = Model::default();
    let err = far
        .g2_stripe(end(O), end(O + advance * 2.0_f64.powi(38)), 5.)
        .unwrap_err();
    assert!(
        matches!(err, OperationsError::Unsupported { .. }),
        "{err:?}"
    );
}

#[test]
fn internal_rims_share_the_stored_rational_curve_in_both_senses() {
    use remus_math::mat::Mat4;

    // At this upper corner the two orders of the section factors rounded
    // an interior pole differently. Rotation also changes vector summation.
    let corner = Point3::new(
        13.943_538_504_655_073,
        14.609_261_870_423_804,
        15.338_791_809_615_696,
    );
    for placement in [
        Mat4::identity(),
        Mat4::rotation_y(0.45) * Mat4::rotation_z(0.39),
    ] {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, corner.x(), corner.y(), corner.z()).unwrap();
        let edges = incident(&topo, block, corner);
        crate::transform::transform_solid(&mut topo, block, &placement).unwrap();
        let radius = 1.347_381_286_136_876_4;
        let setback = 3.896_056_351_087_249;
        let solid = fillet_setback_g2(&mut topo, block, &edges, radius, setback).unwrap();
        let map = edge_to_face_map(&topo, solid).unwrap();
        let mut seams = 0;
        for id in solid_edges(&topo, solid).unwrap() {
            let faces = &map[&id.index()];
            if !faces.iter().all(|&f| {
                matches!(
                    topo.face(f).unwrap().surface(), FaceSurface::Nurbs(s) if s.degree_v() > 1
                )
            }) {
                continue;
            }
            seams += 1;
            assert_eq!(faces.len(), 2);
            let edge = topo.edge(id).unwrap();
            let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
                unreachable!()
            };
            let mut senses = Vec::new();
            for &f in faces {
                let face = topo.face(f).unwrap();
                let FaceSurface::Nurbs(s) = face.surface() else {
                    unreachable!()
                };
                let wire = topo.wire(face.outer_wire()).unwrap();
                let (side, usage) = wire
                    .edges()
                    .iter()
                    .enumerate()
                    .find(|(_, e)| e.edge() == id)
                    .unwrap();
                // Wire visits (00,10,11,01). The two internal sides run
                // up the last row and back down the last column.
                let (degree, knots) = match side {
                    1 => (s.degree_v(), s.knots_v()),
                    2 => (s.degree_u(), s.knots_u()),
                    _ => unreachable!(),
                };
                assert_eq!(degree, curve.degree());
                let bits = |x: &f64| x.to_bits();
                assert!(knots.iter().map(bits).eq(curve.knots().iter().map(bits)));
                let forward = usage.is_forward() != face.is_reversed();
                senses.push(forward);
                let increasing = (side == 1) != face.is_reversed();
                for i in 0..=degree {
                    let k = if forward { i } else { degree - i };
                    let t = if increasing { i } else { degree - i };
                    let (u, v) = if side == 1 {
                        (s.degree_u(), t)
                    } else {
                        (t, s.degree_v())
                    };
                    assert_eq!(
                        s.control_points()[u][v].0.map(f64::to_bits),
                        curve.control_points()[k].0.map(f64::to_bits)
                    );
                    assert_eq!(s.weights()[u][v].to_bits(), curve.weights()[k].to_bits());
                }
            }
            assert_ne!(senses[0], senses[1]);
            for t in [0., 0.23, 0.5, 0.87, 1.] {
                let p = curve.evaluate(t);
                let (n, h) = jet(&topo, faces[0], p);
                let (m, k) = jet(&topo, faces[1], p);
                assert!((n - m).length() < 1e-8);
                assert!(h.iter().zip(k).all(|(x, y)| (x - y).abs() < 1e-8));
            }
        }
        assert_eq!(seams, 6);
    }
}
