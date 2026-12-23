#![allow(clippy::unwrap_used, clippy::expect_used)]

use super::*;
use crate::primitives::make_box;
use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::nurbs::projection::project_point_to_surface;
use remus_topology::explorer::edge_to_face_map;

const O: Point3 = Point3::new(0., 0., 0.);

fn at(topo: &Topology, solid: SolidId, point: Point3) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let e = topo.edge(id).unwrap();
            [e.start(), e.end()]
                .iter()
                .any(|&v| (topo.vertex(v).unwrap().point() - point).length() < 1e-10)
        })
        .collect()
}

fn single() -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10., 20., 30.).unwrap();
    let mut ids = at(&topo, solid, O);
    ids.reverse();
    let result = fillet_setback(&mut topo, solid, &ids, 1., 2.).unwrap();
    validate(&topo, solid).unwrap();
    validate(&topo, result).unwrap();
    (topo, result)
}

#[test]
fn inside_and_outside_at_the_diagonal_and_along_the_stripes() {
    use PointClassification::{Inside, Outside};
    let (topo, result) = single();
    // By symmetry the active supporting direction is (1,1,1).
    // m(1,1,1)=1/3, so each coordinate advances by 1/9.
    let cut = 1. - 1. / 3_f64.sqrt() + 1. / 9.;
    let section = 1. - std::f64::consts::FRAC_1_SQRT_2;
    for (delta, want) in [(-0.015, Outside), (0.015, Inside)] {
        let a = cut + delta;
        let b = section + delta;
        for p in [
            Point3::new(a, a, a),
            Point3::new(b, b, 5.),
            Point3::new(b, 6., b),
            Point3::new(7., b, b),
        ] {
            assert_eq!(
                classify_point(&topo, result, p, &ClassifyOptions::default()).unwrap(),
                want,
                "{p:?}"
            );
        }
    }
}

fn normal_at(topo: &Topology, id: FaceId, p: Point3) -> Vec3 {
    let f = topo.face(id).unwrap();
    let surface = f.surface();
    if let FaceSurface::Plane { normal, d } = surface {
        assert!((crate::dot_normal_point(*normal, p) - d).abs() < 1e-9);
        return f.effective_plane_normal().unwrap();
    }
    // The generic projection stops at 1e-7. Solve more tightly than
    // the independent seam residual checked below.
    let (u, v) = if let FaceSurface::Nurbs(s) = surface {
        let hit = project_point_to_surface(s, p, 1e-12).unwrap();
        (hit.u, hit.v)
    } else {
        surface.project_point(p).unwrap()
    };
    assert!(
        (surface.evaluate(u, v).unwrap() - p).length() < 1e-8,
        "{p:?} -> ({u},{v})"
    );
    let n = surface.normal(u, v);
    if f.is_reversed() { -n } else { n }
}

#[test]
fn every_published_patch_seam_is_shared_and_tangent() {
    let (topo, result) = single();
    let map = edge_to_face_map(&topo, result).unwrap();
    let mut seams = [0; 3];
    for id in solid_edges(&topo, result).unwrap() {
        let faces = &map[&id.index()];
        assert_eq!(faces.len(), 2);
        let kind = |f| match topo.face(f).unwrap().surface() {
            FaceSurface::Plane { .. } => 0,
            FaceSurface::Cylinder(_) => 1,
            _ => 2,
        };
        let pair = [kind(faces[0]), kind(faces[1])];
        if !pair.contains(&2) {
            continue;
        }
        let k = pair[0].min(pair[1]);
        seams[k] += 1;
        let edge = topo.edge(id).unwrap();
        let a = topo.vertex(edge.start()).unwrap().point();
        let b = topo.vertex(edge.end()).unwrap().point();
        let (lo, hi) = edge.strict_domain().unwrap();
        for fraction in [0., 0.17, 0.5, 0.85, 1.] {
            let p = edge
                .curve()
                .evaluate_with_endpoints(lo + fraction * (hi - lo), a, b);
            let n = normal_at(&topo, faces[0], p);
            let m = normal_at(&topo, faces[1], p);
            assert!((n - m).length() < 1e-7, "{p:?}: {n:?} vs {m:?}");
            if k == 0 {
                // Face trim is a parabola, strictly clear of the crossing.
                let mut coords = p.0;
                coords.sort_by(f64::total_cmp);
                assert!(coords[0].abs() < 1e-9);
                assert!(
                    ((coords[1] - 1.).max(0.).sqrt() + (coords[2] - 1.).max(0.).sqrt() - 1.).abs()
                        < 1e-7
                );
                assert!(coords[2] >= 1.25 - 1e-9);
            } else if k == 1 {
                assert!(matches!(edge.curve(), EdgeCurve::Circle(_)));
                assert!((p.x().max(p.y()).max(p.z()) - 2.).abs() < 1e-9);
            }
        }
    }
    assert_eq!(seams, [3, 7, 3]);
}

#[test]
fn asymmetric_support_directions_and_all_permutations() {
    let (topo, result) = single();
    let patches: Vec<_> = solid_faces(&topo, result)
        .unwrap()
        .into_iter()
        .filter_map(|id| {
            let face = topo.face(id).unwrap();
            if let FaceSurface::Nurbs(s) = face.surface() {
                Some((s, face.is_reversed()))
            } else {
                None
            }
        })
        .collect();
    assert_eq!(patches.len(), 4);
    for &(s, _) in &patches {
        for i in 0..=8 {
            for j in 0..=8 {
                let p = s.evaluate(f64::from(i) / 8., f64::from(j) / 8.);
                assert!(p.0.iter().all(|&x| (-1e-10..=2. + 1e-10).contains(&x)));
                let dist_sq = p.0.iter().map(|x| (1. - x).max(0.).powi(2)).sum::<f64>();
                assert!(dist_sq <= 1. + 1e-10);
            }
        }
    }
    for [a, b, c] in [
        [1., 2., 3.],
        [1., 3., 2.],
        [2., 1., 3.],
        [2., 3., 1.],
        [3., 1., 2.],
        [3., 2., 1.],
    ] {
        let n = Vec3::new(a, b, c).normalize().unwrap();
        let sum = n.0.iter().map(|x| 1. / x).sum::<f64>();
        let p = O + Vec3::new(1., 1., 1.) - n;
        let target = Point3::new(
            p.x() + (n.x() * sum).recip().powi(2),
            p.y() + (n.y() * sum).recip().powi(2),
            p.z() + (n.z() * sum).recip().powi(2),
        );
        assert!(
            patches.iter().any(|&(s, rev)| {
                let Ok(hit) = project_point_to_surface(s, target, 1e-11) else {
                    return false;
                };
                let normal = s.normal(hit.u, hit.v).unwrap();
                hit.distance < 1e-9 && (normal * (if rev { -1. } else { 1. }) + n).length() < 1e-8
            }),
            "{target:?}"
        );
    }
}

#[test]
fn placed_prism_with_eight_junctions_and_mixed_ends() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 7., 8., 9.).unwrap();
    let m = Mat4::translation(41., -53., 17.) * Mat4::rotation_y(0.45) * Mat4::rotation_z(0.39);
    crate::transform::transform_solid(&mut topo, solid, &m).unwrap();
    let edges = solid_edges(&topo, solid).unwrap();
    let result = fillet_setback(&mut topo, solid, &edges, 0.6, 1.8).unwrap();
    validate(&topo, result).unwrap();
    assert_eq!(solid_faces(&topo, result).unwrap().len(), 6 + 12 + 8 * 4);
    let mut mixed = at(&topo, solid, m.mul_point(O));
    let other = at(&topo, solid, m.mul_point(Point3::new(7., 0., 0.)));
    mixed.push(*other.iter().find(|e| !mixed.contains(e)).unwrap());
    let result = fillet_setback(&mut topo, solid, &mixed, 0.6, 1.8).unwrap();
    validate(&topo, result).unwrap();
    // Six walls, four stripes, four charts, and the ordinary ball and ledge.
    assert_eq!(solid_faces(&topo, result).unwrap().len(), 6 + 4 + 4 + 2);
}

#[test]
fn rejected_selections_are_atomic_and_single_stripes_are_ordinary() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10., 10., 10.).unwrap();
    let other = make_box(&mut topo, 2., 3., 4.).unwrap();
    let edges = at(&topo, solid, O);
    let foreign = at(&topo, other, O);
    let all = solid_edges(&topo, solid).unwrap();
    let before = topo.allocated_slot_count();
    for (ids, r, s) in [
        (&edges, 1., 1.),
        (&edges, 1., f64::NAN),
        (&edges, 1., 12.),
        (&all, 1., 5.),
        (&foreign, 1., 2.),
        (&edges, 1., 1. + 1e-9),
    ] {
        assert!(fillet_setback(&mut topo, solid, ids, r, s).is_err());
        assert_eq!(topo.allocated_slot_count(), before);
        validate(&topo, solid).unwrap();
    }
    let result = fillet_setback(&mut topo, solid, &edges[..1], 1., 12.).unwrap();
    validate(&topo, result).unwrap();
    assert_eq!(solid_faces(&topo, result).unwrap().len(), 7);
}

#[test]
fn closed_mesh_and_volume_between_the_two_limits() {
    let (topo, result) = single();
    let mesh = crate::tessellate::tessellate_solid(&topo, result, 0.01).unwrap();
    assert!(crate::tessellate::is_watertight(&mesh));
    let volume = crate::measure::solid_volume(&topo, result, 0.005).unwrap();
    let stripe_loss = 1. - std::f64::consts::FRAC_PI_4;
    let ordinary = 6000. - 57. * stripe_loss - (1. - std::f64::consts::PI / 6.);
    let cube_removed = 6000. - 54. * stripe_loss - 8.;
    assert!((cube_removed..ordinary).contains(&volume), "{volume}");
}

#[test]
fn oblique_triple_refuses_and_assembled_results_roll_back_with_the_caller() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 6., 7., 8.).unwrap();
    let ids = at(&topo, solid, O);
    let faces = topo.num_faces();
    // Deliberately veto after the entire nested assembly has committed.
    let rejected = remus_topology::transaction::run_transacted(&mut topo, |live| {
        let result = fillet_setback(live, solid, &ids, 0.75, 0.9).unwrap();
        assert!(live.num_faces() > faces);
        Err::<(), _>(result)
    })
    .unwrap_err();
    assert!(topo.solid(rejected).is_err());
    assert_eq!(topo.num_faces(), faces);
    validate(&topo, solid).unwrap();

    let mut shear = Mat4::identity();
    shear.0[0][1] = 0.2;
    crate::transform::transform_solid(&mut topo, solid, &shear).unwrap();
    let ids = at(&topo, solid, O);
    assert!(matches!(
        fillet_setback(&mut topo, solid, &ids, 0.75, 1.5),
        Err(OperationsError::Unsupported { .. })
    ));
    validate(&topo, solid).unwrap();
    assert_eq!(topo.num_faces(), faces);
}

#[test]
fn long_prism_keeps_every_local_patch_vertex() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 100_000_000., 20., 30.).unwrap();
    let edges = at(&topo, solid, O);
    let result = fillet_setback(&mut topo, solid, &edges, 1., 2.).unwrap();
    validate(&topo, result).unwrap();
    let points = solid_vertices(&topo, result).unwrap();
    // Ten patch vertices, two at each free stripe end, four untouched.
    assert_eq!(points.len(), 10 + 3 * 2 + 4);
    assert_eq!(
        points
            .iter()
            .filter(|&&id| {
                let p = topo.vertex(id).unwrap().point();
                p.0.iter().all(|&x| (-1e-9..=2. + 1e-9).contains(&x))
            })
            .count(),
        10
    );
    assert_eq!(solid_faces(&topo, result).unwrap().len(), 6 + 3 + 4);
}

#[test]
fn distant_two_edge_end_matches_the_ordinary_ball_and_ledge() {
    use PointClassification::{Inside, Outside};
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10., 20., 30.).unwrap();
    let mut edges = at(&topo, solid, O);
    let far = at(&topo, solid, Point3::new(10., 20., 0.));
    edges.push(
        at(&topo, solid, Point3::new(10., 0., 0.))
            .into_iter()
            .find(|e| far.contains(e))
            .unwrap(),
    );
    let ordinary = crate::blend_ops::fillet_v2(&mut topo, solid, &edges, 1.)
        .unwrap()
        .solid;
    let mixed = fillet_setback(&mut topo, solid, &edges, 1., 2.).unwrap();
    for result in [ordinary, mixed] {
        validate(&topo, result).unwrap();
        let center = Point3::new(9., 1., 1.);
        let ball = solid_faces(&topo, result)
            .unwrap()
            .into_iter()
            .find(|&id| {
                matches!(topo.face(id).unwrap().surface(), FaceSurface::Sphere(s)
                if (s.center() - center).length() < 1e-9 && (s.radius() - 1.).abs() < 1e-9)
            })
            .expect("ordinary corner ball at the two-edge end");
        let map = edge_to_face_map(&topo, result).unwrap();
        let mut neighbors = [0; 2];
        for id in face_edges(&topo, ball).unwrap() {
            let edge = topo.edge(id).unwrap();
            assert!(matches!(edge.curve(), EdgeCurve::Circle(_)));
            let faces = &map[&id.index()];
            let other = *faces.iter().find(|&&f| f != ball).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            let (lo, hi) = edge.strict_domain().unwrap();
            let mid = edge.curve().evaluate_with_endpoints(lo.midpoint(hi), a, b);
            let neighbor = topo.face(other).unwrap().surface();
            if matches!(neighbor, FaceSurface::Cylinder(_)) {
                assert!(
                    (normal_at(&topo, other, mid) - normal_at(&topo, ball, mid)).length() < 1e-8
                );
                neighbors[0] += 1;
            } else {
                assert!(matches!(neighbor, FaceSurface::Plane { .. }));
                assert!((mid.z() - 1.).abs() < 1e-9);
                assert!((normal_at(&topo, other, mid) + Vec3::new(0., 0., 1.)).length() < 1e-9);
                neighbors[1] += 1;
            }
        }
        assert_eq!(neighbors, [2, 1]);
        // A cylinder mitre would keep the first point, just below the ledge.
        for (z, expected) in [(0.9, Outside), (1.1, Inside)] {
            let p = Point3::new(9.9, 0.1, z);
            assert_eq!(
                classify_point(&topo, result, p, &ClassifyOptions::default()).unwrap(),
                expected
            );
        }
    }
}

#[test]
fn large_absolute_coordinates_do_not_saturate_weld_keys() {
    // At the far corner all three coordinates of every patch vertex
    // overflow a fixed i64 grid even for a unit round.
    for c in [Point3::new(1e12, 1e12, 1e12), O] {
        let r = 1.;
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 1e12, 1e12, 1e12).unwrap();
        let edges = at(&topo, solid, c);
        assert_eq!(edges.len(), 3);
        let result = fillet_setback(&mut topo, solid, &edges, r, 2. * r).unwrap();
        validate(&topo, result).unwrap();
        assert_eq!(solid_vertices(&topo, result).unwrap().len(), 20);
    }
}

#[test]
fn unresolvable_large_arc_is_not_welded_into_a_different_round() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1e12, 1e12, 1e12).unwrap();
    let edges = at(&topo, solid, O);
    let counts = (topo.num_faces(), topo.num_vertices());
    // The chart junction on a 10^10-radius circle is already rounded
    // by more than the linear budget. A weld cannot certify its trim.
    let err = fillet_setback(&mut topo, solid, &edges, 1e10, 2e10).unwrap_err();
    assert!(
        matches!(err, OperationsError::Unsupported { reason, .. } if reason.contains("open circle arc endpoints"))
    );
    assert_eq!(counts, (topo.num_faces(), topo.num_vertices()));
    validate(&topo, solid).unwrap();
}
