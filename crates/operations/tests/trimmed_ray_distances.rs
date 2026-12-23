//! Closed-form all-hit checks against native solid constructors.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used)]

use remus_check::classify::solid_ray_distances;
use remus_math::compact_sort::CompactSort;
use remus_math::curves::{Ellipse3D, Hyperbola3D, Parabola3D};
use remus_math::mat::Mat4;
use remus_math::nurbs::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::extrude::extrude_preserving_curves;
use remus_operations::fillet::{FilletRadiusLaw, FilletStationBlend, fillet_variable};
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn check(actual: &[f64], expected: &[f64]) {
    assert_eq!(actual.len(), expected.len(), "{actual:?} vs {expected:?}");
    for (a, b) in actual.iter().zip(expected) {
        assert!((a - b).abs() < 1e-10, "{actual:?} vs {expected:?}");
    }
}

/// The hits of a ray, each point once.
fn distinct(hits: &[f64]) -> Vec<f64> {
    let mut hits = hits.to_vec();
    hits.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    hits
}

#[test]
fn batch_keeps_order_and_lengths_including_extreme_scales() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 3.0, 4.0, 5.0).unwrap();
    let p = Point3::new(-2.0, 2.0, 1.0);
    let rays = [
        (p, X * 7.0),
        (p, -X),
        (Point3::new(1.0, 1.0, 1.0), -Z),
        (p, X * f64::MAX),
        (p, X * f64::from_bits(1)),
        (Point3::new(0.0, 1.0, 1.0), X),
    ];
    let hits = solid_ray_distances(&topo, solid, &rays).unwrap();
    assert_eq!(hits.len(), rays.len());
    for i in [0, 3, 4] {
        check(&hits[i], &[2.0, 5.0]);
    }
    check(&hits[1], &[]);
    check(&hits[2], &[1.0]);
    check(&hits[5], &[3.0]);
    assert!(solid_ray_distances(&topo, solid, &[]).unwrap().is_empty());
}

#[test]
fn closed_rims_and_vertices_are_kept_per_incident_face() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 2.0, 4.0).unwrap();
    let rays = [
        (Point3::new(-3.0, 0.0, -1.0), X + Z),
        (Point3::new(-3.0, 0.0, 5.0), X),
        (Point3::new(-3.0, 0.0, 2.0), X),
        (
            Point3::new(1.999 * 0.1_f64.cos(), 1.999 * 0.1_f64.sin(), -1.0),
            Z,
        ),
    ];
    let hits = solid_ray_distances(&topo, solid, &rays).unwrap();
    let d = 2.0_f64.sqrt();
    check(&hits[0], &[d, d, 5.0 * d, 5.0 * d]);
    check(&hits[1], &[]);
    check(&hits[2], &[1.0, 5.0]);
    check(&hits[3], &[1.0, 5.0]);
    let cube = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let hits = solid_ray_distances(
        &topo,
        cube,
        &[(Point3::new(-1.0, -1.0, -1.0), Vec3::new(2.0, 2.0, 2.0))],
    )
    .unwrap();
    let r = 3.0_f64.sqrt();
    check(&hits[0], &[r, r, r, 2.0 * r, 2.0 * r, 2.0 * r]);
}

#[test]
fn spherical_cavity_includes_both_shells_and_excludes_rear_hits() {
    let mut topo = Topology::new();
    let outer = make_sphere(&mut topo, 5.0, 8).unwrap();
    let inner = make_sphere(&mut topo, 3.0, 8).unwrap();
    let shell = |id| topo.solid(id).unwrap().outer_shell();
    let hollow = topo.add_solid(Solid::new(shell(outer), vec![shell(inner)]));
    let hits = solid_ray_distances(
        &topo,
        hollow,
        &[
            (Point3::new(0.0, 0.0, -7.0), Z),
            (Point3::new(0.0, 0.0, 0.0), Z),
            (Point3::new(-7.0, 0.0, 0.0), X),
        ],
    )
    .unwrap();
    check(&hits[0], &[2.0, 4.0, 10.0, 12.0]);
    check(&hits[1], &[3.0, 5.0]);
    check(&hits[2], &[2.0, 2.0, 4.0, 4.0, 10.0, 10.0, 12.0, 12.0]);
}

#[test]
fn drilled_plate_rejects_hits_inside_cap_holes() {
    let mut topo = Topology::new();
    let plate = make_box(&mut topo, 6.0, 6.0, 2.0).unwrap();
    let tool = make_cylinder(&mut topo, 1.0, 4.0).unwrap();
    transform_solid(&mut topo, tool, &Mat4::translation(3.0, 3.0, -1.0)).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, plate, tool).unwrap();
    let hits = solid_ray_distances(
        &topo,
        solid,
        &[
            (Point3::new(3.0, 3.0, -1.0), Z),
            (Point3::new(1.0, 3.0, -1.0), Z),
            (Point3::new(-1.0, 3.0, 1.0), X),
        ],
    )
    .unwrap();
    check(&hits[0], &[]);
    check(&hits[1], &[1.0, 3.0]);
    check(&hits[2], &[1.0, 3.0, 5.0, 7.0]);
}

#[test]
fn cone_and_frustum_clip_the_double_cone() {
    let mut topo = Topology::new();
    for top in [0.0, 1.0] {
        let solid = make_cone(&mut topo, 3.0, top, 4.0).unwrap();
        let hits = solid_ray_distances(
            &topo,
            solid,
            &[
                (Point3::new(-5.0, 0.0, 2.0), X),
                (Point3::new(-5.0, 0.0, 9.0), X),
                (Point3::new(1.5, 0.0, -1.0), Z),
                (Point3::new(0.0, 0.0, -1.0), Z),
            ],
        )
        .unwrap();
        let r = f64::midpoint(3.0, top);
        check(&hits[0], &[5.0 - r, 5.0 + r]);
        check(&hits[1], &[]);
        check(&hits[2], &[1.0, 1.0 + 6.0 / (3.0 - top)]);
        check(&hits[3], &[1.0, 5.0]);
    }
}

#[test]
fn torus_returns_all_four_crossings_and_preserves_the_bore() {
    let mut topo = Topology::new();
    let torus = make_torus(&mut topo, 3.0, 1.0, 8).unwrap();
    let hits = solid_ray_distances(
        &topo,
        torus,
        &[
            (Point3::new(-5.0, 0.0, 0.0), X * 8.0),
            (Point3::new(0.0, 0.0, -2.0), Z),
            (Point3::new(0.0, 0.0, 0.0), X),
        ],
    )
    .unwrap();
    check(&hits[0], &[1.0, 3.0, 7.0, 9.0]);
    check(&hits[1], &[]);
    check(&hits[2], &[2.0, 4.0]);
    assert!(solid_ray_distances(&topo, torus, &[(Point3::new(-5.0, 4.0, 0.0), X)]).is_err());
}

#[test]
fn graze_shallow_chord_and_unresolved_pair_are_distinct() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 1.0, 2.0).unwrap();
    let ray = |y| (Point3::new(-2.0, y, 1.0), X);
    let y = 1.0 - 1e-8;
    let hits = solid_ray_distances(&topo, solid, &[ray(1.0), ray(y)]).unwrap();
    check(&hits[0], &[]);
    let half = ((1.0 - y) * (1.0 + y)).sqrt();
    check(&hits[1], &[2.0 - half, 2.0 + half]);
    assert!(solid_ray_distances(&topo, solid, &[ray(1.0_f64.next_down())]).is_err());
    assert!(solid_ray_distances(&topo, solid, &[(Point3::new(1.0, 0.0, -1.0), Z)]).is_err());
}

#[test]
fn an_invalid_ray_refuses_the_batch_and_a_flat_patch_is_crossed() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let p = Point3::new(0.5, 0.5, 0.5);
    for bad in [
        (p, X * 0.0),
        (p, Vec3::new(f64::NAN, 0.0, 0.0)),
        (Point3::new(f64::INFINITY, 0.0, 0.0), X),
        (Point3::new(-1e200, 0.5, 0.5), X),
    ] {
        assert!(solid_ray_distances(&topo, solid, &[(p, X), bad]).is_err());
    }
    let knots = vec![0.0, 0.0, 1.0, 1.0];
    let patch = NurbsSurface::new(
        1,
        1,
        knots.clone(),
        knots,
        vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
            vec![Point3::new(0.0, 1.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
        vec![vec![1.0; 2]; 2],
    )
    .unwrap();
    let face = solid_faces(&topo, solid).unwrap()[0];
    topo.face_mut(face)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(patch));
    // The patch is the bottom face itself.
    let hits = solid_ray_distances(&topo, solid, &[(p, X), (p, -Z)]).unwrap();
    check(&hits[0], &[0.5]);
    check(&hits[1], &[0.5]);
    assert!(solid_ray_distances(&topo, solid, &[]).unwrap().is_empty());
}

// A hemisphere is closed only up to its rim. A ray just above or
// below the equator must not acquire extra hits from the other half.
#[test]
fn near_equator_is_not_a_shared_edge() {
    let mut topo = Topology::new();
    let sphere = make_sphere(&mut topo, 5.0, 8).unwrap();
    for z in [
        5e-11,
        -5e-11,
        1e-14,
        -1e-14,
        f64::MIN_POSITIVE,
        -f64::MIN_POSITIVE,
    ] {
        let hits = solid_ray_distances(&topo, sphere, &[(Point3::new(-7.0, 0.0, z), X)]).unwrap();
        check(&hits[0], &[2.0, 12.0]);
    }
}

#[test]
fn coplanar_ray_outside_disk_is_a_miss() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 1.0, 2.0).unwrap();
    let p = Point3::new(0.9, 0.9, 0.0);
    let hits =
        solid_ray_distances(&topo, solid, &[(p, X), (p, Vec3::new(1.0, -1.0, 0.0))]).unwrap();
    for list in hits {
        check(&list, &[]);
    }
    assert!(solid_ray_distances(&topo, solid, &[(p, -X)]).is_err());
}

#[test]
fn oblique_ray_through_virtual_apex_crosses_two_caps() {
    let mut topo = Topology::new();
    let solid = make_cone(&mut topo, 3.0, 1.0, 4.0).unwrap();
    let direction = Vec3::new(-1.0, 0.0, 7.0);
    let hits =
        solid_ray_distances(&topo, solid, &[(Point3::new(1.0, 0.0, -1.0), direction)]).unwrap();
    let step = direction.length() / 7.0;
    check(&hits[0], &[step, 5.0 * step]);
}

#[test]
fn distant_oblique_ray_through_equator_keeps_the_rim() {
    let mut topo = Topology::new();
    let sphere = make_sphere(&mut topo, 5.0, 8).unwrap();
    // Travel exactly 5k to (5, 0, 0), then six more units to
    // the second hit. The root and the reconstruction both round.
    for k in [1_001., 10_003., 30_017., 50_000., 100_001.] {
        let p = Point3::new(5.0 + 3.0 * k, 0.0, 4.0 * k);
        let hits = solid_ray_distances(&topo, sphere, &[(p, Vec3::new(-3., 0., -4.))]).unwrap();
        let d = 5.0 * k;
        assert_eq!(hits[0].len(), 3, "{k}: {hits:?}");
        for (hit, expected) in hits[0].iter().zip([d, d, d + 6.]) {
            assert!((hit - expected).abs() <= 8.0 * f64::EPSILON * d);
        }
    }
}

#[test]
fn shifted_distant_oblique_ray_does_not_double_count() {
    let mut topo = Topology::new();
    let sphere = make_sphere(&mut topo, 5.0, 8).unwrap();
    let k = 100_001.;
    for dz in [1.0e-9, -1.0e-9] {
        let p = Point3::new(5.0 + 3.0 * k, 0.0, 4.0 * k + dz);
        let hits = solid_ray_distances(&topo, sphere, &[(p, Vec3::new(-3., 0., -4.))]).unwrap();
        assert_eq!(hits[0].len(), 2, "{dz}: {hits:?}");
    }
}

// Isolate native planar faces without rebuilding their trims. The curved
// walls and blend bands have separate intersection and trim contracts.
fn planar_faces(topo: &mut Topology, solid: SolidId) -> SolidId {
    let faces = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&id| topo.face(id).unwrap().surface().is_planar())
        .collect();
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

#[test]
fn tilted_cone_cuts_are_trimmed_on_every_box_plane() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 6., 5., 4.).unwrap();
    transform_solid(&mut topo, block, &Mat4::translation(-3., -2.5, -2.)).unwrap();
    let cone = make_cone(&mut topo, 4., 0., 12.).unwrap();
    let base = Point3::new(3., 2., -5.);
    let tilt = -0.3_f64;
    let axis = Vec3::new(tilt.sin(), 0., tilt.cos());
    transform_solid(
        &mut topo,
        cone,
        &(Mat4::translation(3., 2., -5.) * Mat4::rotation_y(tilt)),
    )
    .unwrap();
    for op in [BooleanOp::Cut, BooleanOp::Intersect] {
        let result = boolean(&mut topo, op, block, cone).unwrap();
        let planes = planar_faces(&mut topo, result);
        // The base and apex lie beyond the block. Each line can only
        // meet its two opposing planar faces. Test their points against
        // the cone's height-dependent radius independently of the SSI.
        for (direction, half, cross) in [
            (Z, 2., Vec3::new(1.7, 0.9, 0.)),
            (X, 3., Vec3::new(0., 1.7, 0.5)),
            (Vec3::new(0., 1., 0.), 2.5, Vec3::new(1.4, 0., 1.2)),
        ] {
            let rays: Vec<_> = (-10..=10)
                .map(|i| {
                    let point = xy(0., 0.) + cross * (f64::from(i) / 10.0);
                    (point - direction * 5., direction)
                })
                .collect();
            let hits = solid_ray_distances(&topo, planes, &rays).unwrap();
            for (&(origin, dir), actual) in rays.iter().zip(&hits) {
                let expected: Vec<_> = [5. - half, 5. + half]
                    .into_iter()
                    .filter(|&t| {
                        let delta = origin + dir * t - base;
                        let h = delta.dot(axis);
                        let inside = (delta - axis * h).length() < (12. - h) / 3.;
                        inside == matches!(op, BooleanOp::Intersect)
                    })
                    .collect();
                check(actual, &expected);
            }
        }
    }
}

#[test]
fn transverse_ray_crosses_each_incident_face_at_a_blend_corner() {
    let mut topo = Topology::new();
    let solid = linear_round(&mut topo);
    // Enter through the common corner of the X wall, lower cap and
    // fillet at (8,6,0). Exit through the opposite wall at (0,6,4).
    let d = Vec3::new(-2., 0., 1.);
    let t = d.length();
    let hits = solid_ray_distances(
        &topo,
        solid,
        &[
            (Point3::new(10., 6., -1.), d),
            (Point3::new(-2., 6., 5.), -d),
        ],
    )
    .unwrap();
    check(&hits[0], &[t, t, t, 5. * t]);
    check(&hits[1], &[t, 5. * t, 5. * t, 5. * t]);
}

#[test]
fn variable_blend_rails_and_end_arcs_follow_the_radius_law() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 10., 10., 10.).unwrap();
    let edge = solid_edges(&topo, block)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let edge = topo.edge(id).unwrap();
            [edge.start(), edge.end()].into_iter().all(|id| {
                let p = topo.vertex(id).unwrap().point();
                p.y() == 0. && p.z() == 0.
            })
        })
        .unwrap();
    let law = FilletRadiusLaw::Stations {
        blend: FilletStationBlend::SCurve,
        stations: vec![(0., 1.), (0.5, 3.), (1., 1.)],
    };
    let rounded = fillet_variable(&mut topo, block, &[(edge, law)]).unwrap();
    // Along the spine the radius reaches 2 at both half-segments.
    // Both contacts are on the same face, with surviving caps beyond.
    let a = 2. - 2_f64.sqrt();
    let hits = solid_ray_distances(
        &topo,
        rounded,
        &[
            (Point3::new(-1., a, a), X),
            (Point3::new(13., a, a), -X),
            (Point3::new(5., a, a), X),
            // The maximum radius is exactly at an interior triple knot.
            (Point3::new(5., 1.2, -1.), Z),
        ],
    )
    .unwrap();
    check(&hits[0], &[1., 3.5, 8.5, 11.]);
    check(&hits[1], &[3., 5.5, 10.5, 13.]);
    check(&hits[2], &[2.5, 5.]);
    check(&hits[3], &[1.6, 11.]);

    let planes = planar_faces(&mut topo, rounded);
    // At x=1.25 the cubic easing fraction is 3/16 - 2/64.
    let r = 1.3125;
    let corner = 1. - std::f64::consts::FRAC_1_SQRT_2;
    let rays = [
        (Point3::new(1.25, r - 1e-9, -2.), Z),
        (Point3::new(1.25, r + 1e-9, -2.), Z),
        (Point3::new(5., 3., -2.), Z),
        (Point3::new(-2., corner - 1e-9, corner), X),
        (Point3::new(-2., corner + 1e-9, corner), X),
    ];
    let hits = solid_ray_distances(&topo, planes, &rays).unwrap();
    check(&hits[0], &[12.]);
    check(&hits[1], &[2., 12.]);
    check(&hits[2], &[2., 12.]);
    check(&hits[3], &[]);
    check(&hits[4], &[2., 12.]);
}

fn linear_round(topo: &mut Topology) -> SolidId {
    let block = make_box(topo, 8., 7., 10.).unwrap();
    let edge = solid_edges(topo, block)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let edge = topo.edge(id).unwrap();
            [edge.start(), edge.end()].into_iter().all(|id| {
                let p = topo.vertex(id).unwrap().point();
                p.x() > 0. && p.y() > 0.
            })
        })
        .unwrap();
    let start = topo
        .vertex(topo.edge(edge).unwrap().start())
        .unwrap()
        .point()
        .z();
    let (start, end) = if start == 0. { (1., 3.) } else { (3., 1.) };
    fillet_variable(
        topo,
        block,
        &[(edge, FilletRadiusLaw::Linear { start, end })],
    )
    .unwrap()
}

#[test]
fn linear_round_hits_the_quarter_arc_only_inside_the_band() {
    let mut topo = Topology::new();
    let solid = linear_round(&mut topo);
    for z in [1e-8, 1.5, 5., 8.5, 10. - 1e-8] {
        let r = 1. + z / 5.;
        // The 3-4-5 triangle gives an interior point on the arc.
        let x = 8. - r * 0.2;
        let y = 7. - r * 0.4;
        let hits = solid_ray_distances(
            &topo,
            solid,
            &[
                (Point3::new(-1., y, z), X * 3.),
                (Point3::new(10., y, z), -X),
                (Point3::new(x - 1e-8, y, z), X),
                (Point3::new(x + 1e-8, y, z), X),
                (
                    Point3::new(8. - 0.1 * r, 7. - 0.1 * r, z),
                    Vec3::new(-1., 1., 0.),
                ),
            ],
        )
        .unwrap();
        check(&hits[0], &[1., 1. + x]);
        check(&hits[1], &[10. - x, 10.]);
        check(&hits[2], &[1e-8]);
        check(&hits[3], &[]);
        check(&hits[4], &[]);
    }
    for z in [-1e-8, 10. + 1e-8] {
        check(
            &solid_ray_distances(&topo, solid, &[(Point3::new(9., 6.8, z), -X)]).unwrap()[0],
            &[],
        );
    }
}

#[test]
fn fillet_crossings_on_subdivision_lines_are_counted_once() {
    let mut topo = Topology::new();
    let solid = linear_round(&mut topo);
    let patch = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find_map(|id| match topo.face(id).unwrap().surface() {
            FaceSurface::Nurbs(s) => Some(s),
            _ => None,
        })
        .unwrap();
    for u in [0.25, 0.4375, 0.5, 0.75] {
        let p = patch.evaluate(u, 0.5);
        let hits = solid_ray_distances(&topo, solid, &[(p + X, -X)]).unwrap();
        check(&hits[0], &[1., 1. + p.x()]);
    }
}

#[test]
fn oblique_chord_crosses_one_fillet_patch_twice() {
    let mut topo = Topology::new();
    let solid = linear_round(&mut topo);
    // Swapping the legs of a 3-4-5 section triangle at two different
    // radii gives a chord across the band with no intervening face.
    let a = Point3::new(8. - 0.2 * 1.5, 7. - 0.4 * 1.5, 2.5);
    let b = Point3::new(8. - 0.4 * 2.5, 7. - 0.2 * 2.5, 7.5);
    let d = b - a;
    let length = d.length();
    let hits = solid_ray_distances(
        &topo,
        solid,
        &[(a - d, d), (b + d * 2., -d), (a + d * 0.5, d), (b + d, d)],
    )
    .unwrap();
    check(&hits[0], &[length, length * 2.]);
    check(&hits[1], &[length * 2., length * 3.]);
    check(&hits[2], &[length * 0.5]);
    check(&hits[3], &[]);
}

#[test]
fn fillet_refuses_tangents_and_closes_boundaries_short_by_rounding() {
    let mut topo = Topology::new();
    let solid = linear_round(&mut topo);
    let good = (Point3::new(-1., 6., 5.), X);
    // A tangent to the middle of the arc is indistinguishable from
    // two nearby crossings at the precision of the stored poles.
    let offset = 2. - 2_f64.sqrt();
    let tangent = (
        Point3::new(9. - offset, 6. - offset, 5.),
        Vec3::new(-1., 1., 0.),
    );
    assert!(solid_ray_distances(&topo, solid, &[good, tangent]).is_err());
    let face = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Nurbs(_)))
        .unwrap();
    let wire = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
    let side = wire.edges()[0];
    let id = side.edge();
    let pc = topo
        .remove_pcurve_oriented(id, face, side.is_forward())
        .unwrap()
        .unwrap();
    // This ray misses the patch box. The edge itself still trims the patch.
    let miss = (Point3::new(-1., 1., 5.), X);
    check(
        &solid_ray_distances(&topo, solid, &[miss]).unwrap()[0],
        &[1., 9.],
    );
    topo.set_pcurve_oriented(id, face, side.is_forward(), pc)
        .unwrap();
    check(
        &solid_ray_distances(&topo, solid, &[miss]).unwrap()[0],
        &[1., 9.],
    );
    topo.edge_mut(id)
        .unwrap()
        .set_trim(Some((0., 1_f64.next_down())));
    // An edge short of its vertex by rounding leaves no gap.
    check(
        &solid_ray_distances(&topo, solid, &[miss]).unwrap()[0],
        &[1., 9.],
    );
}

fn xy(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.)
}

// A curved segment closed by its chord. Reverse both uses as a pair
// independently of the stored parameter order.
fn segment_wire(topo: &mut Topology, curve: EdgeCurve, trim: (f64, f64), reverse: bool) -> WireId {
    let at = |t| curve.evaluate_with_endpoints(t, xy(0., 0.), xy(0., 0.));
    let a = topo.add_vertex(Vertex::new(at(trim.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(at(trim.1), 1e-7));
    let mut edge = Edge::new(a, b, curve);
    edge.set_trim(Some(trim));
    let arc = topo.add_edge(edge);
    let chord = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
    topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(arc, !reverse),
                OrientedEdge::new(chord, !reverse),
            ],
            true,
        )
        .unwrap(),
    )
}

fn flat_patch(topo: &mut Topology, outer: WireId) -> SolidId {
    let face = topo.add_face(Face::new(
        outer,
        vec![],
        FaceSurface::Plane { normal: Z, d: 0. },
    ));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

#[test]
fn partial_ellipse_does_not_admit_the_missing_quadrant() {
    use std::f64::consts::{FRAC_PI_2, TAU};
    for trim in [(FRAC_PI_2, TAU), (TAU, FRAC_PI_2)] {
        for reverse in [false, true] {
            let mut topo = Topology::new();
            let e = Ellipse3D::new_with_ref(xy(0., 0.), Z, 2., 1., X).unwrap();
            let wire = segment_wire(&mut topo, EdgeCurve::Ellipse(e), trim, reverse);
            let patch = flat_patch(&mut topo, wire);
            let rays = [1.2, -1.2, -1.2 + 1e-9, -1.2 - 1e-9].map(|x| (xy(x, 0.8) - Z, Z));
            let hits = solid_ray_distances(&topo, patch, &rays).unwrap();
            check(&hits[0], &[]);
            check(&hits[1], &[1.]);
            check(&hits[2], &[1.]);
            check(&hits[3], &[]);
            for (x, count) in [(-1.2 - 1e-9, 0), (-1.2, 1), (-1.2 + 1e-9, 1)] {
                let distant =
                    solid_ray_distances(&topo, patch, &[(xy(x, 0.8) - Z * 1e8, Z)]).unwrap();
                assert_eq!(distant[0].len(), count, "x = {x}: {distant:?}");
            }
            let id = topo.wire(wire).unwrap().edges()[0].edge();
            topo.edge_mut(id).unwrap().set_trim(None);
            assert!(solid_ray_distances(&topo, patch, &rays).is_err());
        }
    }
}

#[test]
fn open_conic_segments_resolve_both_sides_of_the_vertex() {
    for (curve, x) in [
        (
            EdgeCurve::Parabola(
                Parabola3D::with_axes(xy(0., 0.), X, Vec3::new(0., 1., 0.), 0.25).unwrap(),
            ),
            0.25,
        ),
        (
            EdgeCurve::Hyperbola(Hyperbola3D::with_axes(xy(0., 0.), Z, X, 1., 1.).unwrap()),
            1.25_f64.sqrt(),
        ),
    ] {
        let mut topo = Topology::new();
        let wire = segment_wire(&mut topo, curve, (1., -1.), true);
        let patch = flat_patch(&mut topo, wire);
        for y in [-0.5, 0.5] {
            let rays = [x - 1e-9, x, x + 1e-9].map(|x| (xy(x, y) - Z, Z));
            let hits = solid_ray_distances(&topo, patch, &rays).unwrap();
            check(&hits[0], &[]);
            check(&hits[1], &[1.]);
            check(&hits[2], &[1.]);
        }
    }
}

#[test]
fn extrusion_caps_keep_a_trimmed_rational_hole() {
    let mut topo = Topology::new();
    let outer = make_polygon_wire(
        &mut topo,
        &[xy(-2., -2.), xy(2., -2.), xy(2., 2.), xy(-2., 2.)],
        1e-7,
    )
    .unwrap();
    // Trim both ends off a rational unit quarter circle. Its chord
    // meets the diagonal strictly above (0.5,0.5).
    let quarter = NurbsCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![xy(1., 0.), xy(1., 1.), xy(0., 1.)],
        vec![1., std::f64::consts::FRAC_1_SQRT_2, 1.],
    )
    .unwrap();
    let hole = segment_wire(&mut topo, EdgeCurve::NurbsCurve(quarter), (0.8, 0.2), false);
    let face = topo.add_face(Face::new(
        outer,
        vec![hole],
        FaceSurface::Plane { normal: Z, d: 0. },
    ));
    let solid = extrude_preserving_curves(&mut topo, face, Z, 3.).unwrap();
    let caps = planar_faces(&mut topo, solid);
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let rays = [0.55, h - 1e-9, h, h + 1e-9].map(|x| (xy(x, x) - Z, Z));
    let hits = solid_ray_distances(&topo, caps, &rays).unwrap();
    check(&hits[0], &[1., 4.]);
    check(&hits[1], &[]);
    check(&hits[2], &[1., 4.]);
    check(&hits[3], &[1., 4.]);
}

#[test]
fn a_narrow_knot_span_is_never_replaced_by_an_unqualified_chord() {
    let mut topo = Topology::new();
    let knot = 0.4_f64;
    let points = vec![
        xy(-1., 0.),
        xy(-0.1, 0.1),
        xy(0., 1.),
        xy(0.1, 0.1),
        xy(1., 0.),
    ];
    let knots = vec![0., 0., knot.next_down(), knot, knot.next_up(), 1., 1.];
    let curve = NurbsCurve::new(1, knots.clone(), points.clone(), vec![1.; 5]).unwrap();
    let wire = segment_wire(&mut topo, EdgeCurve::NurbsCurve(curve), (1., 0.), false);
    let patch = flat_patch(&mut topo, wire);
    // No representable parameter between these knots. The continuous
    // curve still crosses x=0.05 at y=0.55 on the descending segment.
    let rays = [0.55 - 1e-9, 0.55 + 1e-9].map(|y| (xy(0.05, y) - Z, Z));
    let hits = solid_ray_distances(&topo, patch, &rays).unwrap();
    check(&hits[0], &[1.]);
    check(&hits[1], &[]);
    // Even with both endpoints on the plane, an off-plane pole cannot
    // certify a planar trim by projection.
    let mut lifted = points;
    lifted[2] = lifted[2] + Z;
    let curve = NurbsCurve::new(1, knots, lifted, vec![1.; 5]).unwrap();
    let id = topo.wire(wire).unwrap().edges()[0].edge();
    let edge = topo.edge_mut(id).unwrap();
    edge.set_curve(EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some((1., 0.)));
    assert!(solid_ray_distances(&topo, patch, &rays).is_err());
}

#[test]
fn a_planar_trim_reads_only_the_poles_its_span_uses() {
    // A carrier leaving the plane by 5 at both ends, cut to its planar
    // middle: the linear trim uses poles 1..=3, the quadratic 1..=4. One
    // ulp further either way reaches an off-plane pole and is refused.
    let lift = |p: Point3| p + Z * 5.;
    let linear = (
        1,
        vec![0., 0., 0.25, 0.5, 0.75, 1., 1.],
        vec![
            lift(xy(-1., -1.)),
            xy(-1., 0.),
            xy(0., 1.),
            xy(1., 0.),
            lift(xy(1., -1.)),
        ],
        // Inside the triangle, beside its slanted sides, below its chord.
        [
            ((0., 0.5), true),
            ((0.5, 0.5 - 1e-9), true),
            ((0.5, 0.5 + 1e-9), false),
            ((0., -1e-9), false),
        ],
    );
    // The arch runs from (-1, 1/2) up to (0, 1) and down to (1, 1/2).
    let quadratic = (
        2,
        vec![0., 0., 0., 0.25, 0.5, 0.75, 1., 1., 1.],
        vec![
            lift(xy(-2., 0.)),
            xy(-1., 0.),
            xy(-1., 1.),
            xy(1., 1.),
            xy(1., 0.),
            lift(xy(2., 0.)),
        ],
        [
            ((0., 0.75), true),
            ((0., 1. - 1e-9), true),
            ((0., 1. + 1e-9), false),
            ((0., 0.5 - 1e-9), false),
        ],
    );
    // Unequal positive weights reparameterize each straight leg
    // without changing the triangular region.
    for ((degree, knots, poles, probes), weighted) in [linear.clone(), quadratic, linear]
        .into_iter()
        .zip([false, false, true])
    {
        let mut weights = vec![1.; poles.len()];
        if weighted {
            weights[2] = 2.;
        }
        let curve = NurbsCurve::new(degree, knots, poles, weights).unwrap();
        let rays = probes.map(|((x, y), _)| (xy(x, y) - Z, Z));
        for (trim, reverse) in [((0.25, 0.75), false), ((0.75, 0.25), true)] {
            let mut topo = Topology::new();
            let carrier = EdgeCurve::NurbsCurve(curve.clone());
            let wire = segment_wire(&mut topo, carrier, trim, reverse);
            let patch = flat_patch(&mut topo, wire);
            let hits = solid_ray_distances(&topo, patch, &rays).unwrap();
            for (hit, (_, inside)) in hits.iter().zip(probes) {
                check(hit, if inside { &[1.] } else { &[] });
            }
            let id = topo.wire(wire).unwrap().edges()[0].edge();
            for wider in [(0.25_f64.next_down(), 0.75), (0.25, 0.75_f64.next_up())] {
                // Preserve the stored sense so a mismatched endpoint
                // cannot mask a missing off-plane pole.
                let wider = if reverse { (wider.1, wider.0) } else { wider };
                for (u, v) in [(trim.0, wider.0), (trim.1, wider.1)] {
                    assert!((curve.evaluate(u) - curve.evaluate(v)).length() < 1e-10);
                }
                topo.edge_mut(id).unwrap().set_trim(Some(wider));
                let refusal = solid_ray_distances(&topo, patch, &rays).unwrap_err();
                assert!(
                    refusal
                        .to_string()
                        .contains("unresolved planar trim placement"),
                    "degree {degree} trim {wider:?}: {refusal}"
                );
            }
        }
    }
}

#[test]
fn intersecting_balls_clip_both_sides_of_the_lens() {
    let mut topo = Topology::new();
    let a = make_sphere(&mut topo, 5., 8).unwrap();
    let b = make_sphere(&mut topo, 5., 8).unwrap();
    transform_solid(&mut topo, b, &Mat4::translation(6., 0., 0.)).unwrap();
    let lens = boolean(&mut topo, BooleanOp::Intersect, a, b).unwrap();
    let rays = [
        (Point3::new(-8., 0., 1.), X),
        (Point3::new(-8., 3., 1.), X),
        (Point3::new(-8., 4.5, 1.), X),
        (Point3::new(2., 0., -8.), Z),
        (Point3::new(4., 0., -8.), Z),
    ];
    let hits = solid_ray_distances(&topo, lens, &rays).unwrap();
    for (i, h) in [24_f64.sqrt(), 15_f64.sqrt()].into_iter().enumerate() {
        check(&hits[i], &[14. - h, 8. + h]);
    }
    check(&hits[2], &[]);
    check(&hits[3], &[5., 11.]);
    // The two roots round to the same distance near the radical
    // plane. Each sphere contributes one root, not both.
    for (y, expected) in [(4_f64.next_down(), 2), (4_f64.next_up(), 0)] {
        let hits = solid_ray_distances(&topo, lens, &[(Point3::new(-8., y, 1e-16), X)]).unwrap();
        assert_eq!(hits[0].len(), expected, "{y:?}: {hits:?}");
    }
    check(&hits[4], &[5., 11.]);
}

#[test]
fn sphere_cut_by_three_walls_includes_only_the_surviving_octant() {
    let mut topo = Topology::new();
    let ball = make_sphere(&mut topo, 5., 8).unwrap();
    let cutter = make_box(&mut topo, 6., 6., 6.).unwrap();
    let piece = boolean(&mut topo, BooleanOp::Intersect, ball, cutter).unwrap();
    let rays = [
        (Point3::new(-7., 1., 2.), X),
        (Point3::new(-7., -1., 2.), X),
        (Point3::new(-7., 1., -2.), X),
        (Point3::new(2., 1., 7.), -Z),
    ];
    let hits = solid_ray_distances(&topo, piece, &rays).unwrap();
    let h = 20_f64.sqrt();
    check(&hits[0], &[7., 7. + h]);
    check(&hits[1], &[]);
    check(&hits[2], &[]);
    check(&hits[3], &[7. - h, 7.]);
    let outside = solid_ray_distances(&topo, piece, &[(Point3::new(-7., -1e-15, 2.), X)]).unwrap();
    // At the sector vertex both coordinate-aligned containment rays
    // run through arc endpoints. Test all four adjacent quadrants.
    for (y, z) in [
        (-1e-15, -1e-15),
        (-1e-15, 1e-15),
        (1e-15, -1e-15),
        (1e-15, 1e-15),
    ] {
        let hits = solid_ray_distances(&topo, piece, &[(Point3::new(-7., y, z), X)]).unwrap();
        if y > 0. && z > 0. {
            check(&hits[0], &[7., 12.]);
        } else {
            check(&hits[0], &[]);
        }
    }
    check(&outside[0], &[]);
}

#[test]
fn ellipse_with_out_of_plane_interior_is_not_a_planar_trim() {
    for (minor, valid) in [(1e7, false), (1e4, true)] {
        let mut topo = Topology::new();
        let tilted = Vec3::new(0., 5e-13, 1.);
        let ellipse = Ellipse3D::new_with_ref(xy(0., 0.), tilted, 2e7, minor, X).unwrap();
        let wire = segment_wire(
            &mut topo,
            EdgeCurve::Ellipse(ellipse),
            (0., std::f64::consts::PI),
            false,
        );
        let patch = flat_patch(&mut topo, wire);
        let result = solid_ray_distances(&topo, patch, &[(xy(0., 1.) - Z, Z)]);
        if valid {
            check(&result.unwrap()[0], &[1.]);
        } else {
            assert!(result.is_err());
        }
    }
}

fn cross_drill(
    topo: &mut Topology,
    op: BooleanOp,
    radius: f64,
    offset: f64,
) -> remus_topology::solid::SolidId {
    let body = make_cylinder(topo, 3.0, 12.0).unwrap();
    let tool = make_cylinder(topo, radius, 12.0).unwrap();
    // The tool runs from (-6, offset, 6) to (6, offset, 6).
    let frame = Mat4([
        [0., 0., 1., -6.],
        [1., 0., 0., offset],
        [0., 1., 0., 6.],
        [0., 0., 0., 1.],
    ]);
    transform_solid(topo, tool, &frame).unwrap();
    boolean(topo, op, body, tool).unwrap()
}

#[test]
fn partial_ellipses_clip_crossed_cylinders_at_the_ruling() {
    let mut topo = Topology::new();
    let solid = cross_drill(&mut topo, BooleanOp::Intersect, 3., 0.);
    // At y = 1.8 the intersection is the square |x|, |z-6| <= 2.4.
    let hits = solid_ray_distances(
        &topo,
        solid,
        &[
            (Point3::new(-6., 1.8, 8.4 - 1e-8), X),
            (Point3::new(-6., 1.8, 8.4 + 1e-8), X),
            (Point3::new(-2.4 + 1e-8, 1.8, 1.), Z),
            (Point3::new(-2.4 - 1e-8, 1.8, 1.), Z),
            (Point3::new(-6., 0., 6.), X),
        ],
    )
    .unwrap();
    check(&hits[0], &[3.6, 8.4]);
    check(&hits[1], &[]);
    check(&hits[2], &[2.6, 7.4]);
    check(&hits[3], &[]);
    // One generator is shared by two patches.
    check(&hits[4], &[3., 9., 9.]);
}

#[test]
fn fitted_bore_holes_exclude_both_sides_and_keep_the_inner_wall() {
    let mut topo = Topology::new();
    let solid = cross_drill(&mut topo, BooleanOp::Cut, 1., 0.);
    let y = Vec3::new(0., 1., 0.);
    let hits = solid_ray_distances(
        &topo,
        solid,
        &[
            (Point3::new(0., -6., 6.), y),
            (Point3::new(-6., 0., 6.), X),
            (Point3::new(-6., 0.6, 6.8 - 1e-5), X),
            (Point3::new(-6., 0.6, 6.8 + 1e-5), X),
            (Point3::new(0., 0., -1.), Z),
        ],
    )
    .unwrap();
    check(&hits[0], &[3., 5., 7., 9.]);
    check(&hits[1], &[]);
    check(&hits[2], &[]);
    let dx = (9.0_f64 - 0.36).sqrt();
    check(&hits[3], &[6. - dx, 6. + dx]);
    check(&hits[4], &[1., 6., 8., 13.]);
    // A transversal root within the fitted edge's tolerance is on the side
    // the hole's own cylinder puts it, not the edge's nearest chord.
    let contact = (Point3::new(-6., 0.6, 6.8 + 1e-9), X);
    let hits = solid_ray_distances(&topo, solid, &[contact]).unwrap();
    check(&hits[0], &[6. - dx, 6. + dx]);
}

#[test]
fn offset_equal_cylinders_keep_a_closed_fitted_section() {
    let mut topo = Topology::new();
    let solid = cross_drill(&mut topo, BooleanOp::Intersect, 3., 0.1);
    let y = Vec3::new(0., 1., 0.);
    let hits = solid_ray_distances(
        &topo,
        solid,
        &[
            (Point3::new(1.8, -6., 6.), y),
            (Point3::new(0., -6., 7.8), y),
            (Point3::new(0., -6., 6.), y),
        ],
    )
    .unwrap();
    check(&hits[0], &[3.6, 8.4]);
    check(&hits[1], &[3.7, 8.5]);
    check(&hits[2], &[3.1, 9.]);
}

#[test]
fn oblique_cone_section_uses_both_halves_of_the_ellipse() {
    let mut topo = Topology::new();
    let cone = make_cone(&mut topo, 3., 1., 6.).unwrap();
    let block = make_box(&mut topo, 10., 20., 20.).unwrap();
    // Keep z <= 3 + 3x/4.
    let frame = Mat4([
        [0.6, 0., 0.8, -8.],
        [0., 1., 0., -10.],
        [-0.8, 0., 0.6, -3.],
        [0., 0., 0., 1.],
    ]);
    transform_solid(&mut topo, block, &frame).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Intersect, cone, block).unwrap();
    let hits = solid_ray_distances(
        &topo,
        solid,
        &[
            (Point3::new(-5., 0., 3.), X),
            (Point3::new(-5., 0., 4.5), X),
            (Point3::new(-5., 0., 0.5), X),
            (Point3::new(1.5, 0., -1.), Z),
        ],
    )
    .unwrap();
    check(&hits[0], &[5., 7.]);
    check(&hits[1], &[]);
    check(&hits[2], &[5. - 17. / 6., 5. + 17. / 6.]);
    check(&hits[3], &[1., 5.125]);
}

#[test]
fn meridian_loops_choose_complementary_torus_bands_across_the_seam() {
    for op in [BooleanOp::Intersect, BooleanOp::Cut] {
        let mut topo = Topology::new();
        let torus = make_torus(&mut topo, 4., 1., 8).unwrap();
        let block = make_box(&mut topo, 10., 20., 20.).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(0., -10., -10.)).unwrap();
        let solid = boolean(&mut topo, op, torus, block).unwrap();
        let side = if op == BooleanOp::Intersect { 1. } else { -1. };
        let hits = solid_ray_distances(
            &topo,
            solid,
            &[
                (Point3::new(-6. * side, 0., 0.), X * side),
                (Point3::new(-6. * side, 4., 0.), X * side),
                (Point3::new(1e-8 * side, -4., -2.), Z),
                (Point3::new(-1e-8 * side, -4., -2.), Z),
                (Point3::new(4. * side, 0., -2.), Z),
            ],
        )
        .unwrap();
        check(&hits[0], &[9., 11.]);
        check(&hits[1], &[6., 9.]);
        check(&hits[2], &[1., 3.]);
        check(&hits[3], &[]);
        check(&hits[4], &[1., 3.]);
        let rim = solid_ray_distances(
            &topo,
            solid,
            &[(
                Point3::new(-4. * side, 2., 0.),
                Vec3::new(4. * side, 3., 0.),
            )],
        )
        .unwrap();
        check(&rim[0], &[5., 5.]);
        assert!(solid_ray_distances(&topo, solid, &[(Point3::new(-6., 5., 0.), X)]).is_err());
    }
}

#[test]
fn parallel_rims_bound_a_torus_half_and_must_wind_oppositely() {
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let torus = make_torus(&mut topo, 4., 1., 8).unwrap();
    let block = make_box(&mut topo, 20., 20., 10.).unwrap();
    transform_solid(&mut topo, block, &Mat4::translation(-10., -10., -10.)).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Intersect, torus, block).unwrap();
    let id = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|id| matches!(topo.face(*id).unwrap().surface(), FaceSurface::Torus(_)))
        .unwrap();
    // Express the lower half as two complete parallels without the
    // doubled meridian joining them in the constructor's chart.
    let wire = topo.wire(topo.face(id).unwrap().outer_wire()).unwrap();
    let rims: Vec<_> = wire
        .edges()
        .iter()
        .copied()
        .filter(|oe| topo.edge(oe.edge()).unwrap().is_closed())
        .collect();
    assert_eq!(rims.len(), 2);
    let a = topo.add_wire(Wire::new(vec![rims[0]], true).unwrap());
    let b = topo.add_wire(Wire::new(vec![rims[1]], true).unwrap());
    topo.set_face_boundary_wires(id, a, vec![b]).unwrap();
    let rays = [
        (Point3::new(4., 0., -2.), Z),
        (Point3::new(-6., 0., 0.6), X),
        (Point3::new(-6., 0., -0.6), X),
    ];
    let hits = solid_ray_distances(&topo, solid, &rays).unwrap();
    check(&hits[0], &[1., 2.]);
    check(&hits[1], &[]);
    check(&hits[2], &[1.2, 2.8, 9.2, 10.8]);

    let reversed = OrientedEdge::new(rims[1].edge(), !rims[1].is_forward());
    let invalid = topo.add_wire(Wire::new(vec![reversed], true).unwrap());
    topo.set_face_boundary_wires(id, a, vec![invalid]).unwrap();
    let err = solid_ray_distances(&topo, solid, &rays).unwrap_err();
    assert!(err.to_string().contains("torus band orientation"), "{err}");
}

#[test]
fn drilled_cone_keeps_the_tip_beyond_the_holes_but_not_the_other_nappe() {
    let mut topo = Topology::new();
    let cone = make_cone(&mut topo, 4., 0., 8.).unwrap();
    let bore = make_cylinder(&mut topo, 0.5, 12.).unwrap();
    let frame = Mat4([
        [0., 0., 1., -6.],
        [1., 0., 0., 0.],
        [0., 1., 0., 4.],
        [0., 0., 0., 1.],
    ]);
    transform_solid(&mut topo, bore, &frame).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, cone, bore).unwrap();
    let hits = solid_ray_distances(
        &topo,
        solid,
        &[
            (Point3::new(-6., 0., 7.), X),
            (Point3::new(-6., 0., 9.), X),
            (Point3::new(0., 0., -1.), Z),
        ],
    )
    .unwrap();
    check(&hits[0], &[5.5, 6.5]);
    check(&hits[1], &[]);
    check(&hits[2], &[1., 4.5, 5.5, 9.]);
}

#[test]
fn distant_cylinder_rims_still_bound_the_transformed_wall() {
    use remus_topology::edge::EdgeCurve;

    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 3., 10.).unwrap();
    let frame = Mat4::translation(200_000., -300_000., 400_000.)
        * Mat4::rotation_y(0.67)
        * Mat4::rotation_x(0.3);
    transform_solid(&mut topo, solid, &frame).unwrap();
    let direction = Vec3::new(frame.0[0][0], frame.0[1][0], frame.0[2][0]);
    let ray = |h| (frame.mul_point(Point3::new(-6., 0., h)), direction);
    let hits = solid_ray_distances(&topo, solid, &[ray(5.), ray(10.001), ray(-0.001)]).unwrap();
    assert_eq!(hits[0].len(), 2);
    assert!((hits[0][0] - 3.).abs() < 1e-9 && (hits[0][1] - 9.).abs() < 1e-9);
    check(&hits[1], &[]);
    check(&hits[2], &[]);

    // A genuine tilt is outside the positional allowance. Keep the
    // stored span so the refusal is about the rim, not missing authority.
    let face = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .map(|id| topo.face(id).unwrap())
        .find(|f| matches!(f.surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    let (edge_id, circle) = topo
        .wire(face.outer_wire())
        .unwrap()
        .edges()
        .iter()
        .find_map(|oe| {
            let EdgeCurve::Circle(circle) = topo.edge(oe.edge()).unwrap().curve() else {
                return None;
            };
            Some((oe.edge(), circle))
        })
        .unwrap();
    let tilted = remus_math::curves::Circle3D::new(
        circle.center(),
        circle.normal() + direction * 0.01,
        circle.radius(),
    )
    .unwrap();
    let edge = topo.edge_mut(edge_id).unwrap();
    let trim = edge.trim();
    edge.set_curve(EdgeCurve::Circle(tilted));
    edge.set_trim(trim);
    let error = solid_ray_distances(&topo, solid, &[ray(5.)]).unwrap_err();
    assert!(
        error.to_string().contains("unresolved cylinder rim"),
        "{error}"
    );
}

fn conic_solid(topo: &mut Topology, weight: f64) -> (SolidId, remus_topology::edge::EdgeId) {
    let p = Point3::new(-2., 2., 0.);
    let q = Point3::new(2., 2., 0.);
    let a = topo.add_vertex(Vertex::new(p, 1e-9));
    let b = topo.add_vertex(Vertex::new(q, 1e-9));
    let c = NurbsCurve::new(
        2,
        vec![2., 2., 2., 5., 5., 5.],
        vec![p, Point3::new(0., -2., 0.), q],
        vec![1., weight, 1.],
    )
    .unwrap();
    let mut edge = Edge::new(a, b, EdgeCurve::NurbsCurve(c));
    edge.set_trim(Some((2., 5.)));
    let rim = topo.add_edge(edge);
    let line = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
    let wire = topo.add_wire(
        Wire::new(
            vec![OrientedEdge::new(rim, true), OrientedEdge::new(line, true)],
            true,
        )
        .unwrap(),
    );
    let profile = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: Z, d: 0. },
    ));
    let solid = extrude_preserving_curves(topo, profile, Z, 4.).unwrap();
    (solid, rim)
}

// Isolate the native swept wall so these checks do not depend on the
// planar cap's ability to classify a rational trim.
fn conic_wall(topo: &mut Topology, weight: f64) -> (SolidId, remus_topology::edge::EdgeId) {
    let (solid, rim) = conic_solid(topo, weight);
    (only_conic_wall(topo, solid), rim)
}

fn only_conic_wall(topo: &mut Topology, solid: SolidId) -> SolidId {
    let wall = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Nurbs(_)))
        .unwrap();
    let shell = topo.add_shell(Shell::new(vec![wall]).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

fn split_conic(topo: &mut Topology, w: f64, m: Mat4, op: BooleanOp) -> SolidId {
    let (s, _) = conic_solid(topo, w);
    let block = make_box(topo, 10., 10., 2.75).unwrap();
    transform_solid(topo, block, &Mat4::translation(-5., -5., -1.)).unwrap();
    transform_solid(topo, s, &m).unwrap();
    transform_solid(topo, block, &m).unwrap();
    boolean(topo, op, s, block).unwrap()
}

#[test]
fn transverse_split_clips_each_quadratic_wall_crossing() {
    let placed =
        Mat4::translation(1.2, -3.4, 5.6) * Mat4::rotation_x(0.123) * Mat4::rotation_y(0.456);
    for w in [1., 2.] {
        let r = (9_f64 * w * w - 1.).sqrt() / (2. * w);
        for m in [Mat4::identity(), placed] {
            let mut topo = Topology::new();
            let fused = split_conic(&mut topo, w, m, BooleanOp::Fuse);
            let ray = |z, rise| {
                let p = m.mul_point(Point3::new(-8., 1., z));
                (p, m.mul_point(Point3::new(0., 1., z + rise)) - p)
            };
            // The box covers the wall below z=1.75. The rising ray crosses
            // the split inside the profile, so only its far root survives.
            let hits =
                solid_ray_distances(&topo, fused, &[ray(3., 0.), ray(1., 0.), ray(0.75, 1.)])
                    .unwrap();
            check(&hits[0], &[8. - r, 8. + r]);
            check(&hits[1], &[3., 13.]);
            let scale = 65_f64.sqrt() / 8.;
            check(&hits[2], &[3. * scale, (8. + r) * scale]);

            let lower = split_conic(&mut topo, w, m, BooleanOp::Intersect);
            let hits = solid_ray_distances(&topo, lower, &[ray(1., 0.), ray(3., 0.)]).unwrap();
            check(&hits[0], &[8. - r, 8. + r]);
            check(&hits[1], &[]);
        }
    }
}

#[test]
fn split_section_cannot_move_a_straight_ruling_sideways() {
    let mut topo = Topology::new();
    let fused = split_conic(&mut topo, 1., Mat4::identity(), BooleanOp::Fuse);
    let wall = only_conic_wall(&mut topo, fused);
    let p = Point3::new(-2., 2., 1.75);
    let id = solid_edges(&topo, wall)
        .unwrap()
        .into_iter()
        .flat_map(|id| {
            let edge = topo.edge(id).unwrap();
            [edge.start(), edge.end()]
        })
        .find(|&id| topo.vertex(id).unwrap().point() == p)
        .unwrap();
    topo.vertex_mut(id)
        .unwrap()
        .set_point(p + X * 2_f64.powi(-46));
    let rays = [(Point3::new(-2., 0., 3.), Vec3::new(0., 1., 0.))];
    let error = solid_ray_distances(&topo, wall, &rays).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("unresolved displaced ray ruling"),
        "{error}"
    );
    // The displaced left ruling is entirely behind this forward ray.
    let forward = [(Point3::new(0., 2., 3.), X)];
    let hits = solid_ray_distances(&topo, wall, &forward).unwrap();
    check(&hits[0], &[2.]);
}

#[test]
fn transverse_split_requires_the_whole_section_and_resolved_side() {
    let mut topo = Topology::new();
    let fused = split_conic(&mut topo, 2., Mat4::identity(), BooleanOp::Fuse);
    let wall = only_conic_wall(&mut topo, fused);
    let ray = |z| (Point3::new(-8., 1., z), X);
    let hits = solid_ray_distances(&topo, wall, &[ray(1.75 - 1e-10), ray(1.75 + 1e-10)]).unwrap();
    check(&hits[0], &[]);
    let r = 35_f64.sqrt() / 4.;
    check(&hits[1], &[8. - r, 8. + r]);
    assert!(solid_ray_distances(&topo, wall, &[ray(1.75)]).is_err());

    let (rim, curve) = solid_edges(&topo, wall)
        .unwrap()
        .into_iter()
        .find_map(|id| {
            let EdgeCurve::NurbsCurve(c) = topo.edge(id).unwrap().curve() else {
                return None;
            };
            (c.control_points()[0].z().to_bits() == 1.75_f64.to_bits()).then(|| (id, c.clone()))
        })
        .unwrap();
    let domain = topo.edge(rim).unwrap().strict_domain().unwrap();
    topo.edge_mut(rim)
        .unwrap()
        .set_trim(Some((2., 5_f64.next_down())));
    assert!(solid_ray_distances(&topo, wall, &[ray(3.)]).is_err());
    topo.edge_mut(rim).unwrap().set_trim(Some(domain));

    // Keep both endpoints, knots, weights and the full edge domain.
    // The middle pole alone no longer belongs to this section.
    let mut points = curve.control_points().to_vec();
    points[1].0[2] = 1.75_f64.next_up();
    let altered =
        NurbsCurve::new(2, curve.knots().to_vec(), points, curve.weights().to_vec()).unwrap();
    topo.edge_mut(rim)
        .unwrap()
        .set_curve(EdgeCurve::NurbsCurve(altered));
    assert!(solid_ray_distances(&topo, wall, &[ray(3.)]).is_err());
}

#[test]
fn preserved_quadratic_wall_keeps_both_roots_and_clips_the_ruling() {
    for w in [1., 2.] {
        let mut topo = Topology::new();
        let (wall, _) = conic_wall(&mut topo, w);
        // At y=1, (2v-1)^2 = (3w-1)/(3w+1) on the normalized span.
        let r = (9. * w * w - 1.).sqrt() / (2. * w);
        let p = Point3::new(-3., 1., 2.);
        let hits = solid_ray_distances(
            &topo,
            wall,
            &[
                (p, X * 13.),
                (Point3::new(0., 1., 2.), -X),
                (p, -X),
                (Point3::new(-3., 1., -1.), X + Z),
                (Point3::new(-3., 1., -1e-12), X),
                (Point3::new(-3., 1., 4. + 1e-12), X),
                (Point3::new(-3., -1., 1.), X),
                (Point3::new(0., 1., -1.), Z),
            ],
        )
        .unwrap();
        check(&hits[0], &[3. - r, 3. + r]);
        check(&hits[1], &[r]);
        check(&hits[2], &[]);
        let d = 2_f64.sqrt();
        check(&hits[3], &[(3. - r) * d, (3. + r) * d]);
        for misses in &hits[4..] {
            check(misses, &[]);
        }
    }
}

#[test]
fn ruled_wall_refuses_tangency_overlap_and_shortened_rim() {
    let mut topo = Topology::new();
    let (wall, rim) = conic_wall(&mut topo, 1.);
    let chord = (Point3::new(-3., 1., 2.), X);
    for ambiguous in [
        (Point3::new(-3., 0., 2.), X),
        (Point3::new(0., 0., -1.), Z),
        (Point3::new(-3., 1., 0.), X),
    ] {
        assert!(solid_ray_distances(&topo, wall, &[chord, ambiguous]).is_err());
    }
    topo.edge_mut(rim)
        .unwrap()
        .set_trim(Some((2., 5_f64.next_down())));
    assert!(solid_ray_distances(&topo, wall, &[chord]).is_err());
}

#[test]
fn twisted_loft_intersects_its_bilinear_sides() {
    use remus_topology::builder::make_planar_face;
    let mut topo = Topology::new();
    let mut profile = |z, points: [(f64, f64); 4]| {
        make_planar_face(&mut topo, &points.map(|(x, y)| Point3::new(x, y, z)), 1e-9).unwrap()
    };
    let a = profile(0., [(-1., -1.), (1., -1.), (1., 1.), (-1., 1.)]);
    let b = profile(4., [(-1., -2.), (2., 0.), (1., 2.), (-2., 0.)]);
    let solid = remus_operations::loft::loft(&mut topo, &[a, b]).unwrap();
    assert!(
        solid_faces(&topo, solid)
            .unwrap()
            .iter()
            .any(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Nurbs(_)))
    );
    // The halfway section's right edge joins (1.5,-0.5) to (1,1.5).
    let hits = solid_ray_distances(
        &topo,
        solid,
        &[(Point3::new(-3., 0., 2.), X), (Point3::new(0., 0., -1.), Z)],
    )
    .unwrap();
    check(&hits[0], &[3. - 1.375, 3. + 1.375]);
    check(&hits[1], &[1., 5.]);
}

#[test]
fn offset_circle_loft_keeps_crossings_in_different_spans() {
    use remus_topology::builder::{make_circle_edge, make_planar_face_from_wire};
    use remus_topology::wire::{OrientedEdge, Wire};
    let mut topo = Topology::new();
    let profiles =
        [(Point3::new(0., 0., 0.), 3.), (Point3::new(2., 0., 4.), 1.)].map(|(center, r)| {
            let rim = make_circle_edge(&mut topo, center, Z, r, 1e-9).unwrap();
            let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap());
            make_planar_face_from_wire(&mut topo, wire).unwrap()
        });
    let solid = remus_operations::loft::loft(&mut topo, &profiles).unwrap();
    assert!(
        solid_faces(&topo, solid)
            .unwrap()
            .iter()
            .any(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Nurbs(_)))
    );
    // At half height the centre is (1,0,2) and the radius is 2.
    let hits = solid_ray_distances(
        &topo,
        solid,
        &[
            (Point3::new(-4., 1., 2.), X),
            (Point3::new(1., 0., 2.), Vec3::new(3., -4., 0.)),
            (Point3::new(-4., 2.001, 2.), X),
        ],
    )
    .unwrap();
    let dx = 3_f64.sqrt();
    check(&hits[0], &[5. - dx, 5. + dx]);
    check(&hits[1], &[2.]);
    check(&hits[2], &[]);
}

fn smooth_loft(topo: &mut Topology, axis: Vec3, stations: &[(Point3, f64)]) -> SolidId {
    use remus_topology::builder::make_circle_edge;
    let profiles: Vec<_> = stations
        .iter()
        .map(|&(center, radius)| {
            let rim = make_circle_edge(topo, center, axis, radius, 1e-9).unwrap();
            let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap());
            let d = (center - Point3::new(0., 0., 0.)).dot(axis);
            topo.add_face(Face::new(
                wire,
                vec![],
                FaceSurface::Plane { normal: axis, d },
            ))
        })
        .collect();
    remus_operations::loft::loft_through(topo, &profiles).unwrap()
}

#[test]
fn smooth_loft_crosses_quarter_turn_knots_and_both_sides_of_a_station() {
    let mut topo = Topology::new();
    let solid = smooth_loft(
        &mut topo,
        Z,
        &[
            (Point3::new(0., 0., 0.), 3.),
            (Point3::new(0., 0., 4.), 1.),
            (Point3::new(0., 0., 8.), 3.),
        ],
    );
    let chord = |z| (Point3::new(-5., 0., z), X * 7.);
    let hits = solid_ray_distances(
        &topo,
        solid,
        &[
            chord(1.),
            chord(4. - 1e-8),
            chord(4. + 1e-8),
            (Point3::new(2., 0., -1.), Z),
            (Point3::new(2., 0., 4.), Z),
            (Point3::new(-5., 2.7, 1.), X),
        ],
    )
    .unwrap();
    // At quarter height 3t² - 2t³ = 5/32. Both crossings are
    // angular knots. Neither the knots nor nearby rims add hits.
    let r = 3. - 2. * 5. / 32.;
    check(&hits[0], &[5. - r, 5. + r]);
    check(&hits[1], &[4., 6.]);
    check(&hits[2], &[4., 6.]);
    check(&hits[3], &[1., 3., 7., 9.]);
    check(&hits[4], &[2., 4.]);
    check(&hits[5], &[]);
    // Through the rim between two bands, along a knot line, and with only
    // the last quarter of the rim in front of the ray.
    let y = Vec3::new(0., 1., 0.);
    for (ray, expected) in [
        (chord(4.), vec![4., 6.]),
        (chord(4_f64.next_up()), vec![4., 6.]),
        ((Point3::new(0., 0.5, 4. + 1e-11), X), vec![0.75_f64.sqrt()]),
        ((Point3::new(0., -4., 2.), y), vec![2., 6.]),
    ] {
        let hits = solid_ray_distances(&topo, solid, &[chord(1.), ray]).unwrap();
        check(&hits[0], &[5. - r, 5. + r]);
        check(&distinct(&hits[1]), &expected);
    }
    // Tangent to the waist's side at one point.
    let tangent = (Point3::new(2., -4., 2.), y);
    assert!(solid_ray_distances(&topo, solid, &[chord(1.), tangent]).is_err());
}

#[test]
fn smooth_loft_tilted_displaced_sections_follow_the_cubic() {
    let mut topo = Topology::new();
    let axis = Vec3::new(0.36, -0.48, 0.8);
    let x = Vec3::new(0.8, 0.6, 0.);
    let y = axis.cross(x);
    let a = Point3::new(-8., 11., 7.);
    let b = a + x * 2. - y + axis * 8.;
    let solid = smooth_loft(&mut topo, axis, &[(a, 2.), (b, 4.)]);
    let center = a + (x * 2. - y) * (27. / 32.) + axis * 6.;
    let radius = 2. + 2. * 27. / 32.;
    let hits = solid_ray_distances(
        &topo,
        solid,
        &[
            (center - x * 6. + y * (0.6 * radius), x),
            (center, -x),
            (center + y * (radius + 0.01), x),
        ],
    )
    .unwrap();
    check(&hits[0], &[6. - 0.8 * radius, 6. + 0.8 * radius]);
    check(&hits[1], &[radius]);
    check(&hits[2], &[]);
}

#[test]
fn smooth_loft_oblique_ray_crosses_one_band_three_times() {
    let mut topo = Topology::new();
    let solid = smooth_loft(
        &mut topo,
        Z,
        &[(Point3::new(0., 0., 0.), 2.), (Point3::new(0., 0., 4.), 4.)],
    );
    // At height 4t the radius minus x is -4(t-1/4)(t-1/2)(t-3/4).
    // The ray enters through the bottom disk, then crosses the same
    // angular knot three times before missing the top disk.
    let p = Point3::new(1.625, 0., 0.);
    let d = Vec3::new(2.75, 0., 4.);
    let hits = solid_ray_distances(&topo, solid, &[(p - d, d)]).unwrap();
    check(&hits[0], &[1., 1.25, 1.5, 1.75].map(|t| t * d.length()));
}

#[test]
fn smooth_loft_requires_complete_rims_seam_and_cubic_rails() {
    let mut topo = Topology::new();
    let solid = smooth_loft(
        &mut topo,
        Z,
        &[(Point3::new(0., 0., 0.), 2.), (Point3::new(1., 0., 4.), 4.)],
    );
    let face = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Nurbs(_)))
        .unwrap();
    let wall = topo.face(face).unwrap();
    let FaceSurface::Nurbs(surface) = wall.surface().clone() else {
        unreachable!()
    };
    let wire = topo.wire(wall.outer_wire()).unwrap();
    let rim = wire.edges()[0].edge();
    let seam = wire.edges()[1].edge();
    // Qualification must precede even a decisive box miss.
    let miss = [(Point3::new(20., 0., 0.), X)];
    check(&solid_ray_distances(&topo, solid, &miss).unwrap()[0], &[]);
    for edge in [rim, seam] {
        let (a, b) = topo.edge(edge).unwrap().strict_domain().unwrap();
        topo.edge_mut(edge)
            .unwrap()
            .set_trim(Some((a, b.next_down())));
        assert!(solid_ray_distances(&topo, solid, &miss).is_err());
        topo.edge_mut(edge).unwrap().set_trim(Some((a, b)));
    }
    let EdgeCurve::NurbsCurve(rail) = topo.edge(seam).unwrap().curve().clone() else {
        unreachable!()
    };
    let mut points = rail.control_points().to_vec();
    points[1] = points[1] + X * 0.01;
    let bent = NurbsCurve::new(3, rail.knots().to_vec(), points, rail.weights().to_vec()).unwrap();
    topo.edge_mut(seam)
        .unwrap()
        .set_curve(EdgeCurve::NurbsCurve(bent));
    topo.edge_mut(seam).unwrap().set_trim(Some((0., 1.)));
    assert!(solid_ray_distances(&topo, solid, &miss).is_err());
    topo.edge_mut(seam)
        .unwrap()
        .set_curve(EdgeCurve::NurbsCurve(rail));
    topo.edge_mut(seam).unwrap().set_trim(Some((0., 1.)));
    check(&solid_ray_distances(&topo, solid, &miss).unwrap()[0], &[]);
    let mut net = surface.control_points().to_vec();
    net[2][5] = net[2][5] + X * 0.01;
    let bulge = surface.with_control_points(net).unwrap();
    let mut knots = surface.knots_v().to_vec();
    knots[7] = 0.7;
    let broken_join = NurbsSurface::new(
        3,
        2,
        surface.knots_u().to_vec(),
        knots,
        surface.control_points().to_vec(),
        surface.weights().to_vec(),
    )
    .unwrap();
    let mut weights = surface.weights().to_vec();
    weights[1][5] *= 1.01;
    let reweighted = NurbsSurface::new(
        3,
        2,
        surface.knots_u().to_vec(),
        surface.knots_v().to_vec(),
        surface.control_points().to_vec(),
        weights,
    )
    .unwrap();
    for malformed in [bulge, broken_join, reweighted] {
        topo.face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(malformed));
        assert!(solid_ray_distances(&topo, solid, &miss).is_err());
    }
}

#[test]
fn oblique_rays_recover_known_quadratic_wall_points() {
    for w in [1., 2.] {
        let mut topo = Topology::new();
        let (wall, _) = conic_wall(&mut topo, w);
        // Aim at points derived directly from the rational Bernstein
        // formula. A second crossing may precede or follow the target.
        let rays: Vec<_> = (1..=400)
            .map(|i| {
                let t = f64::from(i) / 401.;
                let den = (1. - t).powi(2) + 2. * w * t * (1. - t) + t * t;
                let p = Point3::new(
                    2. * (2. * t - 1.) / den,
                    2. - 8. * w * t * (1. - t) / den,
                    2.,
                );
                let d = Vec3::new((t * 392.).sin(), (t * 757.).cos(), (t * 318.).sin())
                    .normalize()
                    .unwrap();
                (p - d * 23., d)
            })
            .collect();
        let hits = solid_ray_distances(&topo, wall, &rays).unwrap();
        assert_eq!(hits.len(), rays.len());
        for (i, distances) in hits.iter().enumerate() {
            assert!(distances.len() <= 2);
            assert!(
                distances.iter().any(|t| (t - 23.).abs() < 1e-7),
                "{w} {i} {distances:?}"
            );
        }
    }
}

#[test]
fn distant_conical_rims_bound_both_senses_of_a_frustum() {
    for (base, top) in [(7., 5.), (5., 7.)] {
        let mut topo = Topology::new();
        let solid = make_cone(&mut topo, base, top, 5.).unwrap();
        let frame = Mat4::translation(200_000., -300_000., 400_000.)
            * Mat4::rotation_y(0.67)
            * Mat4::rotation_x(0.3);
        transform_solid(&mut topo, solid, &frame).unwrap();
        let direction = Vec3::new(frame.0[0][0], frame.0[1][0], frame.0[2][0]);
        let ray = |h| (frame.mul_point(Point3::new(-10., 0., h)), direction);
        let hits = solid_ray_distances(&topo, solid, &[ray(2.5), ray(-0.001), ray(5.001)]).unwrap();
        assert_eq!(hits[0].len(), 2);
        assert!((hits[0][0] - 4.).abs() < 1e-9 && (hits[0][1] - 16.).abs() < 1e-9);
        check(&hits[1], &[]);
        check(&hits[2], &[]);

        // Tilt the rim about its seam radius. Its endpoints still agree
        // with the wall, but the interior departs from the cone.
        let id = solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&id| matches!(topo.edge(id).unwrap().curve(), EdgeCurve::Circle(_)))
            .unwrap();
        let edge = topo.edge(id).unwrap();
        let trim = edge.trim();
        let EdgeCurve::Circle(c) = edge.curve() else {
            unreachable!()
        };
        let radial = (topo.vertex(edge.start()).unwrap().point() - c.center())
            .normalize()
            .unwrap();
        let tilted = remus_math::curves::Circle3D::new_with_ref(
            c.center(),
            c.normal() + c.normal().cross(radial) * 0.01,
            c.radius(),
            radial,
        )
        .unwrap();
        let edge = topo.edge_mut(id).unwrap();
        edge.set_curve(EdgeCurve::Circle(tilted));
        edge.set_trim(trim);
        let err = solid_ray_distances(&topo, solid, &[ray(2.5)]).unwrap_err();
        assert!(err.to_string().contains("unresolved cone rim"), "{err}");
    }
}

#[test]
fn fitted_torus_sections_select_the_material_across_both_seams() {
    // The half-space y >= z/2 cuts two noncircular sections. Its boundary
    // crosses the outer equator at the torus seam. At x = 4 the heights
    // on the tube are ±h and on the plane 2y.
    for op in [BooleanOp::Intersect, BooleanOp::Cut] {
        let mut topo = Topology::new();
        let torus = make_torus(&mut topo, 4., 1., 8).unwrap();
        let block = make_box(&mut topo, 20., 10., 20.).unwrap();
        let placement = Mat4::rotation_x(-0.5_f64.atan()) * Mat4::translation(-10., 0., -10.);
        transform_solid(&mut topo, block, &placement).unwrap();
        let solid = boolean(&mut topo, op, torus, block).unwrap();
        let side = if op == BooleanOp::Intersect { 1. } else { -1. };
        let vertical = |y| (Point3::new(4., side * y, -2. * side), Z * side);
        let equator = |y| (Point3::new(-6., side * y, 0.), X);
        let hits = solid_ray_distances(
            &topo,
            solid,
            &[
                vertical(1.),
                vertical(-1.),
                vertical(0.25),
                vertical(-0.25),
                equator(0.01),
                equator(-0.01),
            ],
        )
        .unwrap();
        let height = |y: f64| (1. - (4_f64.hypot(y) - 4.).powi(2)).sqrt();
        check(&hits[0], &[2. - height(1.), 2. + height(1.)]);
        check(&hits[1], &[]);
        check(&hits[2], &[2. - height(0.25), 2.5]);
        check(&hits[3], &[2. - height(0.25), 1.5]);
        let inner = (9_f64 - 0.0001).sqrt();
        let outer = (25_f64 - 0.0001).sqrt();
        check(&hits[4], &[6. - outer, 6. - inner, 6. + inner, 6. + outer]);
        check(&hits[5], &[]);
        // Within the sections' tolerance of the plane, on its material side.
        let hits = solid_ray_distances(&topo, solid, &[equator(1e-10)]).unwrap();
        check(&hits[0], &[1., 3., 9., 11.]);

        // Reversing only one loop destroys the band, even far from its rims.
        let id = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|id| matches!(topo.face(*id).unwrap().surface(), FaceSurface::Torus(_)))
            .unwrap();
        let face = topo.face(id).unwrap();
        let outer = face.outer_wire();
        let oe = topo.wire(face.inner_wires()[0]).unwrap().edges()[0];
        let wrong = OrientedEdge::new(oe.edge(), !oe.is_forward());
        let inner = topo.add_wire(Wire::new(vec![wrong], true).unwrap());
        topo.set_face_boundary_wires(id, outer, vec![inner])
            .unwrap();
        let err = solid_ray_distances(&topo, solid, &[vertical(1.)]).unwrap_err();
        assert!(err.to_string().contains("torus section winding"), "{err}");
    }
}

#[test]
fn oblique_drill_trims_torus_pockets_and_their_complement() {
    // The drill axis is (k,0,1). On x=3, y=0 its lower wall is at
    // z=(3-r*sqrt(k²+1))/k, between the tube's two horizontal tangents.
    for op in [BooleanOp::Intersect, BooleanOp::Cut] {
        let mut topo = Topology::new();
        let torus = make_torus(&mut topo, 3., 0.6, 8).unwrap();
        let drill = make_cylinder(&mut topo, 0.9, 12.).unwrap();
        let k = 3.25_f64;
        let placement = Mat4::rotation_y(k.atan()) * Mat4::translation(0., 0., -6.);
        transform_solid(&mut topo, drill, &placement).unwrap();
        let solid = boolean(&mut topo, op, torus, drill).unwrap();
        let hits = solid_ray_distances(
            &topo,
            solid,
            &[
                (Point3::new(3., 0., -2.), Z),
                (Point3::new(-3., 0., 2.), -Z),
                (Point3::new(0., 3., -2.), Z),
            ],
        )
        .unwrap();
        let wall = 2. + (3. - 0.9 * k.hypot(1.)) / k;
        if op == BooleanOp::Intersect {
            check(&hits[0], &[wall, 2.6]);
            check(&hits[1], &[wall, 2.6]);
            check(&hits[2], &[]);
        } else {
            check(&hits[0], &[1.4, wall]);
            check(&hits[1], &[1.4, wall]);
            check(&hits[2], &[1.4, 2.6]);
        }
    }
}

// Isolate the torus face so that a malformed rim cannot be rejected by
// another face sharing its edge. The first rim of a band runs toward -v.
fn torus_patch(rim: NurbsCurve, other: Option<NurbsCurve>) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let mut wire = |curve: NurbsCurve, forward| {
        let vertex = topo.add_vertex(Vertex::new(curve.control_points()[0], 1e-7));
        let domain = curve.domain();
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some(domain));
        let id = topo.add_edge(edge);
        topo.add_wire(Wire::new(vec![OrientedEdge::new(id, forward)], true).unwrap())
    };
    let outer = wire(rim, other.is_none());
    let inner = other.into_iter().map(|c| wire(c, true)).collect();
    let t = remus_math::surfaces::ToroidalSurface::new(xy(0., 0.), 4., 1.).unwrap();
    let face = topo.add_face(Face::new(outer, inner, FaceSurface::Torus(t)));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    (topo, solid)
}

#[test]
fn coarse_and_refined_rational_torus_sections_agree() {
    use std::f64::consts::FRAC_1_SQRT_2 as W;
    // Four exact rational quarters. A small shear also exercises a fitted
    // near-meridian whose departure from the tube is below vertex tolerance.
    for shear in [0., 0.0005] {
        for refine in [false, true] {
            let section = |side| {
                let points = [
                    (5., 0.),
                    (5., 1.),
                    (4., 1.),
                    (3., 1.),
                    (3., 0.),
                    (3., -1.),
                    (4., -1.),
                    (5., -1.),
                    (5., 0.),
                ]
                .map(|(x, z)| Point3::new(side * x, shear * z, z));
                let c = NurbsCurve::new(
                    2,
                    vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.],
                    points.to_vec(),
                    vec![1., W, 1., W, 1., W, 1., W, 1.],
                )
                .unwrap();
                if refine {
                    let knots: Vec<_> = (1..64)
                        .filter(|i| i % 16 != 0)
                        .map(|i| f64::from(i) / 16.)
                        .collect();
                    remus_math::nurbs::curve_knot_refine(&c, &knots).unwrap()
                } else {
                    c
                }
            };
            let (topo, solid) = torus_patch(section(1.), Some(section(-1.)));
            let rays = [1., -1., 0.01, -0.01].map(|y| (Point3::new(-6., y, 0.), X));
            let hits = solid_ray_distances(&topo, solid, &rays).unwrap();
            for (i, y) in [(0, 1_f64), (2, 0.01)] {
                let a = (25. - y * y).sqrt();
                let b = (9. - y * y).sqrt();
                check(&hits[i], &[6. - a, 6. - b, 6. + b, 6. + a]);
                check(&hits[i + 1], &[]);
            }
            if shear > 0. {
                // At y=0 the sheared rim places only the lower hit inside.
                let hits =
                    solid_ray_distances(&topo, solid, &[(Point3::new(4., 0., -2.), Z)]).unwrap();
                check(&hits[0], &[1.]);
            }
        }
    }
}

#[test]
fn torus_section_winding_does_not_hide_a_lobe_or_retrace() {
    use std::f64::consts::{PI, TAU};
    let t = remus_math::surfaces::ToroidalSurface::new(xy(0., 0.), 4., 1.).unwrap();
    let polygon = |mut points: Vec<Point3>| {
        points.push(points[0]);
        let n = points.len();
        let mut knots = vec![0.];
        knots.extend((0..n).map(|i| i as f64));
        knots.push((n - 1) as f64);
        NurbsCurve::new(1, knots, points, vec![1.; n]).unwrap()
    };
    let angles = (0..128).map(|i| TAU * f64::from(i) / 128.);
    for band in [true, false] {
        let other = band.then(|| polygon(angles.clone().map(|v| t.evaluate(PI, v)).collect()));
        // In the valid band v + 1.1 sin(v) turns back near π. Equal
        // azimuths imply equal sines, so the two arms stay distinct.
        let points: Vec<_> = angles
            .clone()
            .map(|v| {
                if band {
                    t.evaluate(0.06 * v.sin(), v + 1.1 * v.sin())
                } else {
                    t.evaluate(0.1 * v.cos(), 0.5 * v.sin())
                }
            })
            .collect();
        let ray = if band {
            (Point3::new(0., 4., -2.), Z)
        } else {
            (xy(4., 0.), X)
        };
        let (topo, solid) = torus_patch(polygon(points.clone()), other.clone());
        let hits = solid_ray_distances(&topo, solid, &[ray]).unwrap();
        check(&hits[0], if band { &[1., 3.] } else { &[1.] });

        // Backtrack across the closure. The net turn and the winding at
        // the centre of the pocket both survive this doubled segment.
        let mut retraced = points.clone();
        retraced.extend([points[0], points[127]]);
        let (topo, solid) = torus_patch(polygon(retraced), other.clone());
        let err = solid_ray_distances(&topo, solid, &[ray]).unwrap_err();
        assert!(
            err.to_string().contains("torus section simplicity"),
            "{err}"
        );

        // The arms now have the same azimuth at v and 2π-v. In the
        // band they cross at tube angle π, in the pocket at zero.
        // Both crossings are interior to non-adjacent knot spans.
        let crossed = angles
            .clone()
            .map(|v| {
                if band {
                    t.evaluate(0.06 * v.cos(), v + 1.1 * v.sin())
                } else {
                    t.evaluate(0.1 * v.cos(), 0.5 * v.sin() * (1. + 1.2 * v.cos()))
                }
            })
            .collect();
        let (topo, solid) = torus_patch(polygon(crossed), other);
        let err = solid_ray_distances(&topo, solid, &[ray]).unwrap_err();
        assert!(
            err.to_string().contains("torus section simplicity"),
            "{err}"
        );
    }
}

#[test]
fn torus_section_cannot_hide_a_short_retrace_at_the_closing_vertex() {
    // A final rational arc extends the meridian past one full turn.
    // Its endpoint still fits in the vertex's tolerance ball. Replacing
    // that endpoint by the vertex would hide the repeated interval.
    let section = |side: f64, extra: f64| {
        use std::f64::consts::{FRAC_1_SQRT_2 as W, FRAC_PI_2};
        let (s, c) = extra.sin_cos();
        let half = (FRAC_PI_2 + extra) * 0.5;
        let points = [
            (5., 0.),
            (5., 1.),
            (4., 1.),
            (3., 1.),
            (3., 0.),
            (3., -1.),
            (4., -1.),
            (4. + half.tan(), -1.),
            (4. + c, s),
        ]
        .map(|(x, z)| Point3::new(side * x, 0., z));
        NurbsCurve::new(
            2,
            vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.],
            points.to_vec(),
            vec![1., W, 1., W, 1., W, 1., half.cos(), 1.],
        )
        .unwrap()
    };
    let ray = (Point3::new(0., 4., -2.), Z);
    let (topo, id) = torus_patch(section(1., 0.), Some(section(-1., 0.)));
    check(
        &solid_ray_distances(&topo, id, &[ray]).unwrap()[0],
        &[1., 3.],
    );
    for (first, second) in [(5e-8, 0.), (0., 5e-8)] {
        let (topo, id) = torus_patch(section(1., first), Some(section(-1., second)));
        let err = solid_ray_distances(&topo, id, &[ray]).unwrap_err();
        assert!(err.to_string().contains("torus section closure"), "{err}");
    }
}

fn setback_solid(topo: &mut Topology, g2: bool) -> SolidId {
    use remus_operations::fillet::{fillet_setback, fillet_setback_g2};
    let block = make_box(topo, 10., 20., 30.).unwrap();
    let edges: Vec<_> = solid_edges(topo, block)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let edge = topo.edge(id).unwrap();
            [edge.start(), edge.end()]
                .iter()
                .any(|&v| topo.vertex(v).unwrap().point() == Point3::new(0., 0., 0.))
        })
        .collect();
    let round = if g2 {
        fillet_setback_g2
    } else {
        fillet_setback
    };
    round(topo, block, &edges, 1., 2.).unwrap()
}

#[test]
fn setback_charts_and_bands_cross_before_and_after_placement() {
    for g2 in [false, true] {
        let mut topo = Topology::new();
        let solid = setback_solid(&mut topo, g2);
        // Fire diagonally inward through a known interior point of each
        // chart. The opposite x wall is reached before either other wall.
        let mut points = Vec::new();
        for id in solid_faces(&topo, solid).unwrap() {
            if let FaceSurface::Nurbs(s) = topo.face(id).unwrap().surface()
                && s.degree_v() > 1
            {
                points.push(s.evaluate(0.41, 0.56));
            }
        }
        assert_eq!(points.len(), if g2 { 6 } else { 4 });
        // Symmetry puts the midsection of the round at (q,q,z).
        let q = if g2 {
            let u = 1.525_212_404_587_44;
            0.5 * u / (1. + u)
        } else {
            1. - std::f64::consts::FRAC_1_SQRT_2
        };
        points.push(Point3::new(q, q, 5.));
        let frame = Mat4::translation(7., -3., 4.) * Mat4::rotation_y(0.67) * Mat4::rotation_x(0.3);
        for m in [None, Some(frame)] {
            if let Some(placement) = m {
                transform_solid(&mut topo, solid, &placement).unwrap();
            }
            let m = m.unwrap_or_else(Mat4::identity);
            let dir = Vec3::new(1., 1., 1.);
            let direction =
                m.mul_point(Point3::new(1., 1., 1.)) - m.mul_point(Point3::new(0., 0., 0.));
            let rays: Vec<_> = points
                .iter()
                .map(|&p| (m.mul_point(p - dir * 2.), direction))
                .collect();
            let hits = solid_ray_distances(&topo, solid, &rays).unwrap();
            for (p, distances) in points.iter().zip(hits) {
                check(
                    &distances,
                    &[2. * dir.length(), (12. - p.x()) * dir.length()],
                );
            }
        }
    }
}

#[test]
fn setback_split_section_must_cover_the_whole_band() {
    let mut topo = Topology::new();
    let solid = setback_solid(&mut topo, true);
    let ray = (Point3::new(-2., 10., 15.), X);
    check(
        &solid_ray_distances(&topo, solid, &[ray]).unwrap()[0],
        &[2., 12.],
    );
    let split = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&id| matches!(topo.edge(id).unwrap().strict_domain(), Ok((0., 0.5))))
        .unwrap();
    topo.edge_mut(split)
        .unwrap()
        .set_trim(Some((0., 0.5_f64.next_down())));
    // Short by rounding: the edges still close the band.
    check(
        &solid_ray_distances(&topo, solid, &[ray]).unwrap()[0],
        &[2., 12.],
    );
    topo.edge_mut(split)
        .unwrap()
        .set_trim(Some((0., 0.5 - 1e-3)));
    assert!(solid_ray_distances(&topo, solid, &[ray]).is_err());
}

#[test]
fn rational_quartic_patch_keeps_four_crossings_and_checks_the_entire_rim() {
    // z = 3(8u-1)(8u-3)(8u-5)(8u-7)/1024. Rational weights
    // reparameterize y only, so at y=1/2 all four roots have v=1/2.
    let mut topo = Topology::new();
    let ku = vec![0., 0., 0., 0., 0., 1., 1., 1., 1., 1.];
    let kv = vec![0., 0., 0., 1., 1., 1.];
    let points: Vec<Vec<_>> = [315., -741., 955., -741., 315.]
        .into_iter()
        .enumerate()
        .map(|(i, z)| {
            [0., 0.5, 1.]
                .map(|y| Point3::new(i as f64 / 4., y, z / 1024.))
                .to_vec()
        })
        .collect();
    let weights = vec![vec![1., 0.5, 1.]; 5];
    let (solid, rim) = bezier_face(&mut topo, ku, kv, points, weights);
    let ray = (Point3::new(-1., 0.5, 0.), X);
    let middle = (Point3::new(0.5, 0.5, 0.), X);
    let hits = solid_ray_distances(&topo, solid, &[ray, middle]).unwrap();
    check(&hits[0], &[1.125, 1.375, 1.625, 1.875]);
    check(&hits[1], &[0.125, 0.375]);
    // The middle stationary point is an exact double root at z=27/1024.
    let tangent = (Point3::new(-1., 0.5, 27. / 1024.), X);
    let seam = (Point3::new(-1., 0., 0.), X);
    for ambiguous in [tangent, seam] {
        assert!(solid_ray_distances(&topo, solid, &[ray, ambiguous]).is_err());
    }
    let EdgeCurve::NurbsCurve(c) = topo.edge(rim).unwrap().curve() else {
        unreachable!()
    };
    let mut poles = c.control_points().to_vec();
    poles[2] = poles[2] + Z * 0.01;
    let moved =
        NurbsCurve::new(c.degree(), c.knots().to_vec(), poles, c.weights().to_vec()).unwrap();
    topo.edge_mut(rim)
        .unwrap()
        .set_curve(EdgeCurve::NurbsCurve(moved));
    assert!(solid_ray_distances(&topo, solid, &[ray]).is_err());
}

fn bezier_face(
    topo: &mut Topology,
    ku: Vec<f64>,
    kv: Vec<f64>,
    points: Vec<Vec<Point3>>,
    weights: Vec<Vec<f64>>,
) -> (SolidId, remus_topology::edge::EdgeId) {
    let u = points.len() - 1;
    let v = points[0].len() - 1;
    let corners = [(0, 0), (u, 0), (u, v), (0, v)];
    let vertices = corners.map(|(i, j)| topo.add_vertex(Vertex::new(points[i][j], 1e-9)));
    let mut edges = Vec::new();
    for (i, &(row, col)) in corners.iter().enumerate() {
        let along = i.is_multiple_of(2);
        let (degree, knots) = if along {
            (u, ku.clone())
        } else {
            (v, kv.clone())
        };
        let (p, w) = (0..=degree)
            .map(|k| {
                let (r, c) = if along { (k, col) } else { (row, k) };
                (points[r][c], weights[r][c])
            })
            .unzip();
        let curve = NurbsCurve::new(degree, knots, p, w).unwrap();
        let (a, b) = if i < 2 { (i, i + 1) } else { ((i + 1) % 4, i) };
        let mut edge = Edge::new(vertices[a], vertices[b], EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((0., 1.)));
        edges.push(OrientedEdge::new(topo.add_edge(edge), i < 2));
    }
    let rim = edges[0].edge();
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let surface = NurbsSurface::new(u, v, ku, kv, points, weights).unwrap();
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface)));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    (solid, rim)
}

// S = (u, v, u(u-1/2)). Degree elevation along v does not change the crossings.
fn parabolic_sheet(v: usize) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let points = [0., -0.25, 0.5]
        .into_iter()
        .enumerate()
        .map(|(i, z)| {
            (0..=v)
                .map(|j| Point3::new(i as f64 / 2., j as f64 / v as f64, z))
                .collect()
        })
        .collect();
    let knots = |n: usize| [vec![0.; n + 1], vec![1.; n + 1]].concat();
    let (solid, _) = bezier_face(
        &mut topo,
        knots(2),
        knots(v),
        points,
        vec![vec![1.; v + 1]; 3],
    );
    (topo, solid)
}

#[test]
fn tensor_rim_behind_the_origin_preserves_forward_crossing() {
    let (topo, solid) = parabolic_sheet(2);
    let pt = Point3::new(0.25, 0.5, 0.);
    let hits = solid_ray_distances(&topo, solid, &[(pt, X)]).unwrap();
    check(&hits[0], &[0.25]);
    assert!(solid_ray_distances(&topo, solid, &[(pt, -X)]).is_err());
}

#[test]
fn tensor_rim_certificate_handles_degree_elevated_quadratic() {
    let (topo, solid) = parabolic_sheet(3);
    let pt = Point3::new(0.75, 0.5, -1.);
    let hits = solid_ray_distances(&topo, solid, &[(pt, Z)]).unwrap();
    check(&hits[0], &[1.1875]);
}

#[test]
fn diagonal_rays_distinguish_a_g2_setback_gap_from_a_shared_edge() {
    let mut topo = Topology::new();
    let corner = Point3::new(
        13.943_538_504_655_073,
        14.609_261_870_423_804,
        15.338_791_809_615_696,
    );
    let block = make_box(&mut topo, corner.x(), corner.y(), corner.z()).unwrap();
    let edges: Vec<_> = solid_edges(&topo, block)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let edge = topo.edge(id).unwrap();
            [edge.start(), edge.end()]
                .iter()
                .any(|&v| topo.vertex(v).unwrap().point() == corner)
        })
        .collect();
    let setback = 3.896_056_351_087_249;
    let solid = remus_operations::fillet::fillet_setback_g2(
        &mut topo,
        block,
        &edges,
        1.347_381_286_136_876_4,
        setback,
    )
    .unwrap();

    // The sewn curve starts at the middle of the z stripe and ends on
    // the diagonal. The two charts must store the very same rim.
    let seam = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .find_map(|id| {
            let EdgeCurve::NurbsCurve(c) = topo.edge(id).unwrap().curve() else {
                return None;
            };
            let start = corner - c.evaluate(0.);
            let end = corner - c.evaluate(1.);
            ((start.z() - setback).abs() < 1e-12
                && (start.x() - start.y()).abs() < 1e-12
                && (end.z() - end.x()).abs() < 1e-12
                && (end.z() - end.y()).abs() < 1e-12)
                .then_some(c)
        })
        .unwrap();
    // Midpoints of neighbouring diagonal rays across the corner. The
    // last two origins differ from exact symmetry by a few ulps.
    let dir = Vec3::new(-1., -1., -1.) * (1. / 3f64.sqrt());
    let across = Vec3::new(1., -1., 0.) * 0.5_f64.sqrt();
    let along = Vec3::new(1., 1., -2.) * (1. / 6_f64.sqrt());
    let step = |i: f64| 0.9 * setback * (2. * i / 23. - 1.);
    let rays = [14., 15., 16., 17., 18., 19., 20.].map(|j| {
        let at = |i| corner - dir * 2. + (across * step(i) + along * step(j));
        let a = at(11.);
        let b = at(12.);
        (
            Point3::new(
                a.x().midpoint(b.x()),
                a.y().midpoint(b.y()),
                a.z().midpoint(b.z()),
            ),
            dir,
        )
    });
    // Differences x-y here are exact by Sterbenz. The first five
    // lines are in a plane separating the deliberately gapped nets. Each rim
    // has a pole strictly on its own side, hence by positivity of the
    // Bernstein basis neither open rim meets those lines.
    let plane = |p: Point3| p.x() - p.y();
    let offset = plane(corner);
    let mut sides = Vec::new();
    let mut gap_topo = topo.clone();
    for id in solid_faces(&topo, solid).unwrap() {
        let FaceSurface::Nurbs(s) = topo.face(id).unwrap().surface() else {
            continue;
        };
        let mut net = s.control_points().to_vec();
        let rim = &net[s.degree_u()];
        if rim[0] != seam.control_points()[0] || rim.last() != seam.control_points().last() {
            continue;
        }
        assert_eq!(rim, seam.control_points());
        let sign = (plane(net[0][0]) - offset).signum();
        // Reproduce the old independent rounding by reflecting the
        // displaced pole across the diagonal in the opposite chart.
        // Endpoints and the stored edge stay unchanged.
        let last = rim.len() - 1;
        for p in &mut net[s.degree_u()][1..last] {
            if sign * (plane(*p) - offset) < 0. {
                *p = Point3::new(p.y() + offset, p.x() - offset, p.z());
            }
        }
        let rim = &net[s.degree_u()];
        assert!(
            net.iter()
                .flatten()
                .all(|&p| sign * (plane(p) - offset) >= 0.)
        );
        assert!(rim.iter().any(|&p| sign * (plane(p) - offset) > 0.));
        sides.push(sign);
        gap_topo
            .face_mut(id)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(s.with_control_points(net).unwrap()));
    }
    assert_eq!(sides.len(), 2);
    assert!(sides[0] * sides[1] < 0.);
    // The gap is a few ulps wide: the rim is crossed once, wherever the
    // rounded charts lie beside it.
    let mut gapped = Vec::new();
    for ray in &rays[..5] {
        assert_eq!(plane(ray.0).to_bits(), offset.to_bits());
        let hits = solid_ray_distances(&gap_topo, solid, &[*ray]).unwrap();
        gapped.push(distinct(&hits[0]));
    }
    let hits = solid_ray_distances(&topo, solid, &rays).unwrap();
    assert_eq!(hits.len(), rays.len());
    let clear = solid_ray_distances(&gap_topo, solid, &rays[5..]).unwrap();
    assert_eq!(clear.len(), 2);
    for ((o, _), ts) in rays
        .into_iter()
        .zip(hits)
        .chain(rays[5..].iter().copied().zip(clear))
        .chain(rays[..5].iter().copied().zip(gapped))
    {
        // Independently bisect the edge in the ray plane z-x=constant.
        let (mut lo, mut hi) = (0., 1.);
        for _ in 0..55 {
            let mid = (lo + hi) * 0.5;
            let d = seam.evaluate(mid) - o;
            if d.z() < d.x() {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let entry = (seam.evaluate(lo) - o).length();
        assert!((o + dir * entry - seam.evaluate(lo)).length() < 1e-12);
        check(&ts, &[entry, o.x().min(o.z()) * 3f64.sqrt()]);
    }
}

// Two charts of z=(x-offset)², split at x=offset. Share the edge
// and both of its vertices, with one use in each direction.
fn joined_parabola(offset: f64) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let knots = vec![0., 0., 0., 1., 1., 1.];
    let [a, b] = [
        [(-1., 1.), (-0.5, 0.), (0., 0.)],
        [(0., 0.), (0.5, 0.), (1., 1.)],
    ]
    .map(|row| {
        let points = row
            .map(|(x, z)| {
                [0., 0.5, 1.]
                    .map(|y| Point3::new(offset + x, y, z))
                    .to_vec()
            })
            .to_vec();
        let (s, _) = bezier_face(
            &mut topo,
            knots.clone(),
            knots.clone(),
            points,
            vec![vec![1.; 3]; 3],
        );
        solid_faces(&topo, s).unwrap()[0]
    });
    let left = topo.face(a).unwrap().outer_wire();
    let right = topo.face(b).unwrap().outer_wire();
    let seam = topo.wire(left).unwrap().edges()[1].edge();
    let edge = topo.edge(seam).unwrap();
    let (start, end) = (edge.start(), edge.end());
    let mut edges = topo.wire(right).unwrap().edges().to_vec();
    let (bottom, top) = (edges[0].edge(), edges[2].edge());
    topo.edge_mut(bottom).unwrap().set_start(start);
    topo.edge_mut(top).unwrap().set_start(end);
    edges[3] = OrientedEdge::new(seam, false);
    let joined = topo.add_wire(Wire::new(edges, true).unwrap());
    topo.set_face_boundary_wires(b, joined, vec![]).unwrap();
    let shell = topo.add_shell(Shell::new(vec![a, b]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    (topo, solid)
}

#[test]
fn sewn_parabola_keeps_transverse_roots_and_refuses_tangency() {
    let (topo, solid) = joined_parabola(0.);
    for x in [-1e-5, -1e-11, 0., 1e-11, 1e-5] {
        let down = (Point3::new(x, 0.5, 1.), -Z);
        let miss = (Point3::new(x, -1e-6, 1.), -Z);
        let hits = solid_ray_distances(&topo, solid, &[down, miss]).unwrap();
        check(&hits[0], &[1. - x * x]);
        check(&hits[1], &[]);
    }
    // z=x/2 crosses the seam and then the right chart at x=1/2.
    let d = X + Z * 0.5;
    let ray = (Point3::new(-1., 0.5, -0.5), d);
    let hits = solid_ray_distances(&topo, solid, &[ray]).unwrap();
    check(&hits[0], &[d.length(), 1.5 * d.length()]);
    for ambiguous in [
        (Point3::new(-1., 0.5, 0.), X),
        (Point3::new(0., 0., 1.), -Z),
    ] {
        assert!(solid_ray_distances(&topo, solid, &[ambiguous]).is_err());
    }
}

#[test]
fn nearby_or_unpaired_parabola_rims_do_not_certify_a_crossing() {
    let (mut topo, solid) = joined_parabola(0.);
    let faces = solid_faces(&topo, solid).unwrap();
    let ray = (Point3::new(0., 0.5, 1.), -Z);
    let single = topo.add_shell(Shell::new(vec![faces[0]]).unwrap());
    let sheet = topo.add_solid(Solid::new(single, vec![]));
    assert!(solid_ray_distances(&topo, sheet, &[ray]).is_err());

    // Still inside the chart's tight side certificate, but the second
    // surface now has a real gap to the edge at its middle pole.
    let FaceSurface::Nurbs(s) = topo.face(faces[1]).unwrap().surface() else {
        unreachable!()
    };
    let mut net = s.control_points().to_vec();
    net[0][1] = net[0][1] + X * 1e-11;
    let displaced = s.with_control_points(net).unwrap();
    topo.face_mut(faces[1])
        .unwrap()
        .set_surface(FaceSurface::Nurbs(displaced));
    assert!(solid_ray_distances(&topo, solid, &[ray]).is_err());
    let away = (Point3::new(-0.5, 0.5, 1.), -Z);
    check(
        &solid_ray_distances(&topo, solid, &[away]).unwrap()[0],
        &[0.75],
    );
}

#[test]
fn one_ulp_seam_displacement_does_not_weld_two_charts() {
    let ray = (Point3::new(1., 0.5, 1.), -Z);
    for x in [1., 1.0_f64.next_down(), 1.0_f64.next_up()] {
        let (mut topo, solid) = joined_parabola(1.);
        let right = solid_faces(&topo, solid).unwrap()[1];
        let FaceSurface::Nurbs(s) = topo.face(right).unwrap().surface() else {
            unreachable!()
        };
        let mut net = s.control_points().to_vec();
        net[0][1] = Point3::new(x, 0.5, 0.);
        let displaced = s.with_control_points(net).unwrap();
        topo.face_mut(right)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(displaced));
        let result = solid_ray_distances(&topo, solid, &[ray]);
        // At y=1/2 the right rim is halfway from 1 to x. Moving
        // left gives a second root in the right interior, moving right
        // opens a gap. Neither admits a continuous joined proof.
        if x.to_bits() == 1_f64.to_bits() {
            check(&result.unwrap()[0], &[1.]);
        } else {
            assert!(result.is_err(), "x={x:?}, {result:?}");
        }
    }
}

// A round wider than the two earlier rounds whose crease it runs down
// leaves a spindle torus corner: axis on the upright round's axis, minor
// radius the earlier rounds' 2, major radius rr - 2. Room (concave): the
// floor meets walls x = 0 and y = 0; block (convex): the top edges.
fn crease_round(topo: &mut Topology, concave: bool, rr: f64) -> SolidId {
    use remus_operations::blend_ops::fillet_cascade_mitered;
    let nearest = |topo: &Topology, solid, p: Point3| {
        solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .find(|&e| {
                remus_operations::distance::point_to_edge(topo, p, e)
                    .unwrap()
                    .distance
                    < 1e-9
            })
            .unwrap()
    };
    let base = if concave {
        let block = make_box(topo, 24., 24., 14.).unwrap();
        transform_solid(topo, block, &Mat4::translation(-4., -4., -4.)).unwrap();
        let space = make_box(topo, 24., 24., 14.).unwrap();
        boolean(topo, BooleanOp::Cut, block, space).unwrap()
    } else {
        make_box(topo, 20., 20., 10.).unwrap()
    };
    let z = if concave { 0. } else { 10. };
    let sides = [
        nearest(topo, base, Point3::new(8., 0., z)),
        nearest(topo, base, Point3::new(0., 8., z)),
    ];
    let first = fillet_cascade_mitered(topo, base, &sides, 2.)
        .unwrap()
        .solid;
    let upright = nearest(topo, first, Point3::new(0., 0., 5.));
    fillet_cascade_mitered(topo, first, &[upright], rr)
        .unwrap()
        .solid
}

#[test]
fn wider_crease_round_meets_only_its_own_spindle_sheet() {
    // The three measured radii, then 1.1 and 1.25 times the earlier rounds.
    let radii = [
        2.311_728_635_720_634,
        2.231_552_307_069_056_6,
        2.301_559_005_522_689,
        2.2,
        2.5,
    ];
    for concave in [true, false] {
        for rr in radii {
            let mut topo = Topology::new();
            let solid = crease_round(&mut topo, concave, rr);
            let spindles = solid_faces(&topo, solid)
                .unwrap()
                .into_iter()
                .filter(|&f| {
                    matches!(topo.face(f).unwrap().surface(),
                        FaceSurface::Torus(t) if t.minor_radius() > t.major_radius())
                })
                .count();
            assert_eq!(spindles, 1, "concave {concave} rr {rr}");
            // Columns over the corner, inside the quadrant the patch covers.
            // The tube's other sheet crosses each column above the patch on
            // the room's floor and below it on the block's top.
            let (centre, floor) = if concave { (2., -4.) } else { (8., 0.) };
            for (x, y) in [
                (1., 1.),
                (1.5, 1.5),
                (2., 2.),
                (0.8, 0.8),
                (1.2, 1.9),
                (1.9, 1.2),
            ] {
                let rho = (rr - x).hypot(rr - y);
                let h = (4. - (rho - (rr - 2.)).powi(2)).sqrt();
                let z = if concave { centre - h } else { centre + h };
                let rays = [
                    (Point3::new(x, y, 50.), -Z),
                    (Point3::new(x, y, -10.), Z * 3.),
                ];
                let hits = solid_ray_distances(&topo, solid, &rays)
                    .map_err(|e| format!("concave {concave} rr {rr} ({x}, {y}): {e}"))
                    .unwrap();
                check(&hits[0], &[50. - z, 50. - floor]);
                check(&hits[1], &[floor + 10., z + 10.]);
            }
        }
    }
}

/// The room's wall `f` (normal `normal`), read alone, against the probes of
/// its rectangle `rr <= a <= 20`, `2 <= z <= 10` beside the crease round:
/// hits exactly over it and beside the round, misses below its rail, above
/// its top, past its end and under the round.
fn crease_wall_keeps_its_rectangle(topo: &mut Topology, f: FaceId, normal: Vec3, rr: f64) {
    // The wall's in-plane coordinate along the room: y on x = 0,
    // x on y = 0.
    let place = |a: f64, z: f64| {
        if normal.x().abs() > 0.5 {
            Point3::new(0., a, z)
        } else {
            assert!(normal.y().abs() > 0.5, "{normal:?}");
            Point3::new(a, 0., z)
        }
    };
    let shell = topo.add_shell(Shell::new(vec![f]).unwrap());
    let wall = topo.add_solid(Solid::new(shell, vec![]));
    let probes = [
        ((10., 6.), true),
        ((19.9, 9.9), true),
        ((10., 2. + 1e-7), true),
        ((rr + 1e-5, 6.), true),
        ((10., 2. - 1e-7), false),
        ((10., 1.), false),
        ((10., 10. + 1e-7), false),
        ((20. + 1e-5, 6.), false),
        ((rr - 1e-5, 6.), false),
        ((1., 2.5), false),
    ];
    let rays = probes.map(|((a, z), _)| (place(a, z) + normal, -normal));
    let hits = solid_ray_distances(topo, wall, &rays).unwrap();
    for (hit, ((a, z), inside)) in hits.iter().zip(probes) {
        assert_eq!(hit.len(), usize::from(inside), "{rr} ({a}, {z}): {hit:?}");
        check(hit, if inside { &[1.] } else { &[] });
    }
}

#[test]
fn near_equal_crease_round_walls_keep_their_shared_rail_trims() {
    // A second round only 1.0000002 times the earlier rounds' 2 rebuilds
    // them as one band walked round the crease (its ring, under a micron,
    // is still read neither as the sphere nor as the torus). Its contact on
    // each wall is a trim of one rail that leaves that wall beyond the
    // trim. Each wall, read alone, hits exactly over its rectangle
    // 2 <= z <= 10 and beside the round, and misses below its trimmed rail
    // and past it.
    for rr in [2.000_000_3, 2.000_000_5] {
        let mut topo = Topology::new();
        let solid = crease_round(&mut topo, true, rr);
        let mut walls = Vec::new();
        for f in solid_faces(&topo, solid).unwrap() {
            let face = topo.face(f).unwrap();
            let FaceSurface::Plane { normal, d } = *face.surface() else {
                continue;
            };
            let rail = topo
                .wire(face.outer_wire())
                .unwrap()
                .edges()
                .iter()
                .any(|oe| {
                    let edge = topo.edge(oe.edge()).unwrap();
                    let EdgeCurve::NurbsCurve(n) = edge.curve() else {
                        return false;
                    };
                    edge.strict_domain().unwrap() != n.domain()
                        && n.control_points()
                            .iter()
                            .any(|p| (Vec3::new(p.x(), p.y(), p.z()).dot(normal) - d).abs() > 1e-3)
                });
            if rail {
                walls.push((f, normal));
            }
        }
        assert_eq!(walls.len(), 2, "{rr}: {walls:?}");
        for (f, normal) in walls {
            crease_wall_keeps_its_rectangle(&mut topo, f, normal, rr);
        }
    }
}

#[test]
fn near_equal_crease_round_walls_beside_the_torus_keep_their_rectangles() {
    // From a ring of a micron the earlier rounds roll round the crease
    // round's foot on an exact torus, so the walls are bounded by the
    // rounds' straight contacts alone. The same probes hold.
    for rr in [2.000_001, 2.000_002] {
        let mut topo = Topology::new();
        let solid = crease_round(&mut topo, true, rr);
        let faces = solid_faces(&topo, solid).unwrap();
        let tori = faces
            .iter()
            .filter(|&&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Torus(_)))
            .count();
        assert_eq!(tori, 1, "{rr}");
        let mut walls = Vec::new();
        for f in faces {
            let face = topo.face(f).unwrap();
            let FaceSurface::Plane { normal, d } = *face.surface() else {
                continue;
            };
            // The inner walls x = 0 and y = 0.
            if d.abs() > 1e-12 || normal.z().abs() > 1e-12 {
                continue;
            }
            let edges = topo.wire(face.outer_wire()).unwrap().edges().to_vec();
            assert!(face.inner_wires().is_empty(), "{rr}");
            for oe in edges {
                let curve = topo.edge(oe.edge()).unwrap().curve();
                assert!(matches!(curve, EdgeCurve::Line), "{rr}: {curve:?}");
            }
            walls.push((f, normal));
        }
        assert_eq!(walls.len(), 2, "{rr}: {walls:?}");
        for (f, normal) in walls {
            crease_wall_keeps_its_rectangle(&mut topo, f, normal, rr);
        }
    }
}

#[test]
fn near_equal_crease_round_rays_meet_only_its_own_torus_sheet() {
    // The torus the earlier rounds roll on round the crease round's foot
    // has a ring of only a micron or two under its tube of 2: a spindle
    // whose two sheets meet at its axis on the floor (or the block's top),
    // where the patch's boundary lies closer to the other sheet than its
    // edge tolerance can tell by the residual. The patch's boundary keeps
    // a micron or two, ten tolerances and more, from that point, the only
    // place it could change sheet, so every column crosses the patch's
    // sheet where the ball's path puts it, `(ρ − (rr − 2))² + h² = 4` (and
    // the other sheet, `(ρ + rr − 2)² + h² = 4`, nowhere), beside the
    // singular point too, and through it.
    for concave in [true, false] {
        for rr in [2.000_001, 2.000_002] {
            let mut topo = Topology::new();
            let solid = crease_round(&mut topo, concave, rr);
            let spindles = solid_faces(&topo, solid)
                .unwrap()
                .into_iter()
                .filter(|&f| {
                    matches!(topo.face(f).unwrap().surface(),
                        FaceSurface::Torus(t) if t.minor_radius() > t.major_radius())
                })
                .count();
            assert_eq!(spindles, 1, "concave {concave} rr {rr}");
            let (centre, floor) = if concave { (2., -4.) } else { (8., 0.) };
            for (x, y) in [
                (1., 1.),
                (1.5, 1.5),
                (1.6, 1.6),
                (0.8, 0.8),
                (1.2, 1.9),
                (1.9, 1.2),
                (0.5, 1.5),
                (2., 2.),
                (1.999, 1.9995),
            ] {
                let rho = (rr - x).hypot(rr - y);
                let h = (4. - (rho - (rr - 2.)).powi(2)).sqrt();
                let z = if concave { centre - h } else { centre + h };
                let rays = [
                    (Point3::new(x, y, 50.), -Z),
                    (Point3::new(x, y, -10.), Z * 3.),
                ];
                let hits = solid_ray_distances(&topo, solid, &rays)
                    .map_err(|e| format!("concave {concave} rr {rr} ({x}, {y}): {e}"))
                    .unwrap();
                check(&hits[0], &[50. - z, 50. - floor]);
                check(&hits[1], &[floor + 10., z + 10.]);
            }
            // Beside the singular point but outside the patch's quadrant,
            // where the other sheet's chart would place it, a column meets
            // the block's top or the room's floor.
            let (top, bottom) = if concave { (0., -4.) } else { (10., 0.) };
            for (x, y) in [(rr + 7e-4, rr + 7e-4), (rr + 1e-5, rr + 2e-5)] {
                let ray = [(Point3::new(x, y, 50.), -Z)];
                let hits = solid_ray_distances(&topo, solid, &ray)
                    .map_err(|e| format!("concave {concave} rr {rr} ({x}, {y}): {e}"))
                    .unwrap();
                check(&hits[0], &[50. - top, 50. - bottom]);
            }
            // On the axis the crossings of the two sheets do not separate,
            // and both are where the ball's path puts them.
            let h = (4. - (rr - 2.).powi(2)).sqrt();
            let z = if concave { centre - h } else { centre + h };
            let ray = [(Point3::new(rr, rr, 50.), -Z)];
            let hits = solid_ray_distances(&topo, solid, &ray).unwrap();
            check(&hits[0], &[50. - z, 50. - floor]);
        }
    }
}

/// A torus face bounded by two parallels and two meridians of its own
/// parametrization, with opposite corners `(u0, v0)` and `(u1, v1)`. Where
/// `R + r cos v < 0` it lies on the sheet across the axis.
fn iso_patch(
    t: &remus_math::surfaces::ToroidalSurface,
    [u0, u1]: [f64; 2],
    [v0, v1]: [f64; 2],
) -> (Topology, SolidId) {
    use remus_math::curves::Circle3D;
    let mut topo = Topology::new();
    let corners = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)];
    let vertices = corners.map(|(u, v)| topo.add_vertex(Vertex::new(t.evaluate(u, v), 1e-7)));
    let (big, small, z) = (t.major_radius(), t.minor_radius(), t.z_axis());
    let mut edges = Vec::new();
    for (i, &(u, v)) in corners.iter().enumerate() {
        let j = (i + 1) % 4;
        let (circle, domain) = if i % 2 == 0 {
            let s = small.mul_add(v.cos(), big);
            let centre = t.center() + z * (small * v.sin());
            let circle = Circle3D::new_with_ref(centre, z, s.abs(), t.x_axis() * s.signum());
            (circle.unwrap(), (u, corners[j].0))
        } else {
            let radial = t.x_axis() * u.cos() + t.y_axis() * u.sin();
            let circle =
                Circle3D::new_with_ref(t.center() + radial * big, radial.cross(z), small, radial);
            (circle.unwrap(), (v, corners[j].1))
        };
        let mut edge = Edge::new(vertices[i], vertices[j], EdgeCurve::Circle(circle));
        edge.set_trim(Some(domain));
        edges.push(OrientedEdge::new(topo.add_edge(edge), true));
    }
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(t.clone())));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    (topo, solid)
}

/// Independent all-hit reference for [`iso_patch`]: each sheet's own
/// implicit `(σρ − R)² + z² − r²` bracketed along the ray and bisected, and
/// a root kept only on the patch's sheet `σ` and inside its rectangle, read
/// in that sheet's chart. `None` near a tangency or the rectangle's edge.
fn iso_patch_reference(
    t: &remus_math::surfaces::ToroidalSurface,
    sheet: f64,
    [u0, u1]: [f64; 2],
    [v0, v1]: [f64; 2],
    origin: Point3,
    unit: Vec3,
    length: f64,
) -> Option<Vec<f64>> {
    use std::f64::consts::TAU;
    let local = |l: f64| {
        let q = origin + unit * l - t.center();
        (q.dot(t.x_axis()), q.dot(t.y_axis()), q.dot(t.z_axis()))
    };
    let g = |l: f64| {
        let (a, b, c) = local(l);
        (sheet * a.hypot(b) - t.major_radius()).powi(2) + c * c - t.minor_radius().powi(2)
    };
    let steps = 100_000;
    let at = |i: usize| length * i as f64 / steps as f64;
    let mut hits = Vec::new();
    for i in 0..steps {
        let (a, b) = (at(i), at(i + 1));
        let (ga, gb) = (g(a), g(b));
        if i > 0 && ga.abs() < 1e-5 && (g(at(i - 1)).abs() > ga.abs()) == (gb.abs() > ga.abs()) {
            return None;
        }
        if (ga > 0.) == (gb > 0.) {
            continue;
        }
        let (mut lo, mut hi) = (a, b);
        for _ in 0..200 {
            let mid = lo.midpoint(hi);
            if (g(mid) > 0.) == (ga > 0.) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let l = lo.midpoint(hi);
        let (x, y, z) = local(l);
        let u = (sheet * y).atan2(sheet * x);
        let v = z.atan2(sheet * x.hypot(y) - t.major_radius());
        let du = (u - u0).rem_euclid(TAU);
        let dv = (v - v0).rem_euclid(TAU);
        let margin = 1e-7;
        let near = |d: f64, w: f64| d < margin || (d - w).abs() < margin || TAU - d < margin;
        if near(du, u1 - u0) || near(dv, v1 - v0) {
            return None;
        }
        if du < u1 - u0 && dv < v1 - v0 {
            hits.push(l);
        }
    }
    Some(hits)
}

#[test]
fn spindle_patches_keep_hits_on_their_own_sheet_only() {
    use remus_math::surfaces::ToroidalSurface;
    use std::f64::consts::PI;
    let plain = ToroidalSurface::new(Point3::new(0., 0., 0.), 0.3, 2.).unwrap();
    let placed =
        ToroidalSurface::with_axis(Point3::new(4., -6., 7.), 1., 3., Vec3::new(2., -1., 3.))
            .unwrap();
    let ring = ToroidalSurface::new(Point3::new(1., 2., -3.), 4., 1.).unwrap();
    // (torus, sheet, u range, v range): positive sheets straddling the outer
    // equator and running into the dimple, negative sheets about v = π
    // (one across the u seam), and a ring control.
    let cases = [
        (&plain, 1., [0.4, 1.9], [-1.2, 0.3]),
        (&plain, 1., [2.0, 3.5], [0.5, 1.6]),
        (&plain, -1., [-0.3, 0.3], [PI - 0.5, PI + 0.5]),
        (&placed, 1., [4.0, 5.5], [-0.8, 1.5]),
        (&placed, -1., [1.0, 2.2], [PI - 0.6, PI + 0.2]),
        (&ring, 1., [0.4, 1.9], [-1.2, 0.3]),
    ];
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64 * 2. - 1.
    };
    for (t, sheet, u, v) in cases {
        let (topo, solid) = iso_patch(t, u, v);
        let reach = t.major_radius() + t.minor_radius();
        let (mut answered, mut compared) = (0, 0);
        for _ in 0..100 {
            let origin = t.center() + Vec3::new(next(), next(), next()) * (2. * reach);
            let toward = t.center() + Vec3::new(next(), next(), next()) * reach;
            let unit = (toward - origin).normalize().unwrap();
            let Some(expected) = iso_patch_reference(t, sheet, u, v, origin, unit, 5. * reach)
            else {
                continue;
            };
            compared += 1;
            if let Ok(hits) = solid_ray_distances(&topo, solid, &[(origin, unit)]) {
                answered += 1;
                assert_eq!(
                    hits[0].len(),
                    expected.len(),
                    "{origin:?} {unit:?}: {hits:?} vs {expected:?}"
                );
                for (a, b) in hits[0].iter().zip(&expected) {
                    assert!(
                        (a - b).abs() < 1e-9 * reach,
                        "{origin:?} {unit:?}: {hits:?} vs {expected:?}"
                    );
                }
            }
        }
        assert!(
            compared >= 70 && answered == compared,
            "{answered} of {compared}"
        );
    }
}

#[test]
fn spindle_patch_across_the_axis_or_a_horn_torus_is_refused() {
    use remus_math::surfaces::ToroidalSurface;
    use std::f64::consts::PI;
    let spindle = ToroidalSurface::new(Point3::new(0., 0., 0.), 0.3, 2.).unwrap();
    let ray = [(Point3::new(-5., 0.3, 0.7), X)];
    // cos v = -0.15 at v ≈ 1.72: this patch crosses where the sheets meet.
    let (topo, solid) = iso_patch(&spindle, [0.4, 1.9], [1.2, 2.2]);
    let err = solid_ray_distances(&topo, solid, &ray).unwrap_err();
    assert!(err.to_string().contains("spindle torus sheet"), "{err}");
    let horn = ToroidalSurface::new(Point3::new(0., 0., 0.), 2., 2.).unwrap();
    let (topo, solid) = iso_patch(&horn, [0.4, 1.9], [-1.2, 0.3]);
    let err = solid_ray_distances(&topo, solid, &ray).unwrap_err();
    assert!(err.to_string().contains("horn tori"), "{err}");
    // The axis passes through both singular points: never a resolved pair.
    let (topo, solid) = iso_patch(&spindle, [0.4, 1.9], [PI - 0.5, PI + 0.5]);
    let axial = [(Point3::new(0., 0., -5.), Z)];
    assert!(solid_ray_distances(&topo, solid, &axial).is_err());
}

// Trimmed polynomial spline prisms: the kernel-bench `spline-prisms`
// family extrudes closed uniform cubic profiles along z and combines two
// of them. Every wall is a degree (1, 3) patch on its own profile span;
// booleans trim the walls by rows at the other prism's caps and by the
// rulings where the walls cross.

fn periodic_profile(ctrl: &[[f64; 2]], z: f64) -> NurbsCurve {
    let n = ctrl.len();
    NurbsCurve::new(
        3,
        (0..n + 4).map(|i| i as f64).collect(),
        ctrl.iter().map(|p| Point3::new(p[0], p[1], z)).collect(),
        vec![1.; n],
    )
    .unwrap()
}

/// One Bézier edge per profile span, as the benchmark adapter writes the
/// profile, extruded along z.
fn spline_prism(topo: &mut Topology, ctrl: &[[f64; 2]], z0: f64, h: f64) -> SolidId {
    use remus_math::nurbs::decompose::curve_to_bezier_segments;
    let pieces = curve_to_bezier_segments(&periodic_profile(ctrl, z0)).unwrap();
    let vertices: Vec<_> = pieces
        .iter()
        .map(|c| topo.add_vertex(Vertex::new(c.evaluate(c.domain().0), 1e-7)))
        .collect();
    let count = pieces.len();
    let mut edges = Vec::new();
    for (i, c) in pieces.into_iter().enumerate() {
        let domain = c.domain();
        let next = vertices[(i + 1) % count];
        let mut edge =
            Edge::with_tolerance(vertices[i], next, EdgeCurve::NurbsCurve(c), Some(1e-7));
        edge.set_trim(Some(domain));
        edges.push(OrientedEdge::new(topo.add_edge(edge), true));
    }
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let (normal, d) = remus_topology::builder::wire_plane(topo, wire).unwrap();
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));
    extrude_preserving_curves(topo, face, Z, h).unwrap()
}

/// Material of the prism along the whole line `o + t d` (`d` unit), from
/// the profile polynomial alone: sign changes of its cross product with
/// the projected direction, refined by bisection, clipped to the slab.
fn prism_intervals(ctrl: &[[f64; 2]], z0: f64, h: f64, o: Point3, d: Vec3) -> Vec<(f64, f64)> {
    let curve = periodic_profile(ctrl, 0.);
    let (lo, hi) = curve.domain();
    let side = |s: f64| {
        let p = curve.evaluate(s);
        (p.x() - o.x()) * d.y() - (p.y() - o.y()) * d.x()
    };
    let mut crossings = Vec::new();
    let steps = 4096;
    for i in 0..steps {
        let mut a = (hi - lo).mul_add(i as f64 / steps as f64, lo);
        let mut b = (hi - lo).mul_add((i + 1) as f64 / steps as f64, lo);
        let fa = side(a);
        if fa * side(b) >= 0. {
            assert!(fa != 0., "probe ray through a sample");
            continue;
        }
        for _ in 0..80 {
            let m = a.midpoint(b);
            if (side(m) < 0.) == (fa < 0.) {
                a = m;
            } else {
                b = m;
            }
        }
        let p = curve.evaluate(a.midpoint(b));
        let planar = d.x().hypot(d.y());
        crossings.push(((p.x() - o.x()) * d.x() + (p.y() - o.y()) * d.y()) / (planar * planar));
    }
    crossings.compact_sort_by(f64::total_cmp);
    assert!(crossings.len() % 2 == 0);
    let slab = if d.z() == 0. {
        if !(z0..=z0 + h).contains(&o.z()) {
            return Vec::new();
        }
        (f64::NEG_INFINITY, f64::INFINITY)
    } else {
        let [a, b] = [z0, z0 + h].map(|z| (z - o.z()) / d.z());
        (a.min(b), a.max(b))
    };
    crossings
        .chunks(2)
        .filter_map(|c| {
            let (a, b) = (c[0].max(slab.0), c[1].min(slab.1));
            (a < b).then_some((a, b))
        })
        .collect()
}

/// Forward boundary crossings of the set where `keep` holds.
fn boundary(a: &[(f64, f64)], b: &[(f64, f64)], keep: impl Fn(bool, bool) -> bool) -> Vec<f64> {
    let mut cuts: Vec<f64> = a.iter().chain(b).flat_map(|&(x, y)| [x, y]).collect();
    cuts.compact_sort_by(f64::total_cmp);
    let within = |set: &[(f64, f64)], t: f64| set.iter().any(|&(x, y)| x < t && t < y);
    let inside = |t: f64| keep(within(a, t), within(b, t));
    let mut hits = Vec::new();
    for (i, &c) in cuts.iter().enumerate() {
        let before = if i == 0 {
            c - 1.
        } else {
            cuts[i - 1].midpoint(c)
        };
        let after = cuts.get(i + 1).map_or(c + 1., |&next| c.midpoint(next));
        if c > 0. && inside(before) != inside(after) {
            hits.push(c);
        }
    }
    hits
}

/// Deterministic rays aimed near `center` from well outside the parts.
fn probe_rays(count: usize, center: Point3, mut state: u64) -> Vec<(Point3, Vec3)> {
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let mut rays = Vec::new();
    for _ in 0..count {
        let theta = std::f64::consts::TAU * next();
        let z = 1.6f64.mul_add(next(), -0.8);
        let r = z.mul_add(-z, 1.).sqrt();
        let d = Vec3::new(r * theta.cos(), r * theta.sin(), z);
        let aim = center
            + Vec3::new(
                3f64.mul_add(next(), -1.5),
                3f64.mul_add(next(), -1.5),
                2f64.mul_add(next(), -1.),
            );
        rays.push((aim - d * 20., d));
    }
    rays
}

struct PrismPair {
    a: &'static [[f64; 2]],
    b: &'static [[f64; 2]],
    b_z0: f64,
    h: f64,
}

// The three refused cases of focused runs 1 and 37, as the adapter read
// them: both frames are the world frame, `a` stands on z = 0.
#[allow(clippy::unreadable_literal)] // Verbatim replay values.
const SEED_7B2C: PrismPair = PrismPair {
    a: &[
        [3.1400945445178894, 0.0],
        [2.389860079401794, 1.535869813923942],
        [1.3763528769849425, 3.0137924114891335],
        [-0.4545393949609349, 3.161390932742787],
        [-2.3389325949389566, 2.69927210693947],
        [-3.0122917155283857, 0.884488652137896],
        [-3.6998837590899947, -1.0863838924612148],
        [-2.7780441672349623, -3.2060338757470377],
        [-0.6175023034761249, -4.294822857598472],
        [1.581694135861133, -3.463427049607789],
        [2.662651351150616, -1.7111821191890315],
        [3.1400945445178894, 0.0],
        [2.389860079401794, 1.535869813923942],
        [1.3763528769849425, 3.0137924114891335],
    ],
    b: &[
        [3.139937541099032, 0.03140042209870488],
        [2.3743821452313787, 1.5596912235591855],
        [1.346146638095904, 3.0274050225031517],
        [-0.4861300506121512, 3.156687546319969],
        [-2.3658079204767213, 2.6757482083295763],
        [-3.020985841305067, 0.8543220129646499],
        [-3.6888351085821176, -1.1233277946659401],
        [-2.745845461762952, -3.2336535540563967],
        [-0.5745239158424887, -4.3007830383633205],
        [1.6162487450744993, -3.447437201954158],
        [2.6796297556887896, -1.6844704910575623],
        [3.139937541099032, 0.03140042209870488],
        [2.3743821452313787, 1.5596912235591855],
        [1.346146638095904, 3.0274050225031517],
    ],
    b_z0: -1.7850132614131873,
    h: 5.223149433776643,
};

#[allow(clippy::unreadable_literal)] // Verbatim replay values.
const SEED_37E2: PrismPair = PrismPair {
    a: &[
        [3.4931768826066425, 0.0],
        [2.7089575526032963, 1.740941307863565],
        [1.6000326027779588, 3.503582690909124],
        [-0.48198235393277455, 3.3522609049014434],
        [-2.353426553690813, 2.7159990270151804],
        [-2.7843140431521807, 0.8175483677298191],
        [-2.7991223092331654, -0.8218964669656758],
        [-2.7645868904855746, -3.190503350479406],
        [-0.4424345582687363, -3.0771999442711713],
        [1.7167463168705208, -3.759150076083944],
        [3.191001318599363, -2.050732025556499],
        [3.4931768826066425, 0.0],
        [2.7089575526032963, 1.740941307863565],
        [1.6000326027779588, 3.503582690909124],
    ],
    b: &[
        [3.531513271326004, -0.004890441110340463],
        [2.7472939413226576, 1.7360508667532244],
        [1.6383689914973203, 3.4986922497987836],
        [-0.4436459652134131, 3.347370463791103],
        [-2.3150901649714517, 2.71110858590484],
        [-2.7459776544328194, 0.8126579266194787],
        [-2.760785920513804, -0.8267869080760162],
        [-2.7262505017662133, -3.1953937915897463],
        [-0.40409816954937483, -3.0820903853815116],
        [1.7550827055898823, -3.7640405171942843],
        [3.229337707318724, -2.0556224666668395],
        [3.531513271326004, -0.004890441110340463],
        [2.7472939413226576, 1.7360508667532244],
        [1.6383689914973203, 3.4986922497987836],
    ],
    b_z0: -0.9160806715221326,
    h: 7.413927316269237,
};

#[allow(clippy::unreadable_literal)] // Verbatim replay values.
const SEED_26D1: PrismPair = PrismPair {
    a: &[
        [5.048357980901969, 0.0],
        [2.754893339071577, 2.7548933390715766],
        [3.4653650590392775e-16, 5.659370622537044],
        [-2.947003906638618, 2.9470039066386184],
        [-4.610368474918611, 5.646072995698942e-16],
        [-3.1697229702255667, -3.169722970225566],
        [-7.367314050974753e-16, -4.010578971887603],
        [3.555571217106116, -3.555571217106117],
        [5.048357980901969, 0.0],
        [2.754893339071577, 2.7548933390715766],
        [3.4653650590392775e-16, 5.659370622537044],
    ],
    b: &[
        [5.048105565106399, 0.05048273842022982],
        [2.7272071213083704, 2.7823040697966133],
        [-0.056592763001649136, 5.6590876563639805],
        [-2.9763261055727246, 2.9173870097696764],
        [-4.610137958415846, -0.0461029163582817],
        [-3.1378677839800337, -3.201261186815503],
        [0.04010512129238879, -4.010378444610078],
        [3.5909485596055646, -3.5198383204479238],
        [5.048105565106399, 0.05048273842022982],
        [2.7272071213083704, 2.7823040697966133],
        [-0.056592763001649136, 5.6590876563639805],
    ],
    b_z0: 0.5148841497066732,
    h: 4.994210590289658,
};

/// Whether a point in each operand is in a boolean result.
type Keep = fn(bool, bool) -> bool;

#[test]
fn spline_prism_booleans_keep_every_trimmed_wall_crossing() {
    use remus_math::context::{FallbackPolicy, OperationContext};
    use remus_operations::boolean::boolean_with_context;
    let exact = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let ops: [(BooleanOp, Keep); 3] = [
        (BooleanOp::Fuse, |a, b| a || b),
        (BooleanOp::Intersect, |a, b| a && b),
        (BooleanOp::Cut, |a, b| a && !b),
    ];
    for (seed, pair) in [SEED_7B2C, SEED_37E2, SEED_26D1].iter().enumerate() {
        let center = Point3::new(0., 0., 0.5 * pair.h);
        let rays = probe_rays(48, center, 0x5eed + seed as u64);
        let mut topo = Topology::new();
        let a = spline_prism(&mut topo, pair.a, 0., pair.h);
        // A whole wall on a span whose knots are not the unit interval
        // is no longer an unsupported patch either.
        let alone = solid_ray_distances(&topo, a, &rays).unwrap();
        for (hits, &(o, d)) in alone.iter().zip(&rays) {
            check(
                hits,
                &boundary(&prism_intervals(pair.a, 0., pair.h, o, d), &[], |a, _| a),
            );
        }
        let mut crossings = 0;
        for (op, keep) in ops {
            let mut topo = Topology::new();
            let a = spline_prism(&mut topo, pair.a, 0., pair.h);
            let b = spline_prism(&mut topo, pair.b, pair.b_z0, pair.h);
            let solid = boolean_with_context(&mut topo, op, a, b, &exact)
                .unwrap()
                .solid;
            let hits = solid_ray_distances(&topo, solid, &rays).unwrap();
            for (hits, &(o, d)) in hits.iter().zip(&rays) {
                let a = prism_intervals(pair.a, 0., pair.h, o, d);
                let b = prism_intervals(pair.b, pair.b_z0, pair.h, o, d);
                check(hits, &boundary(&a, &b, keep));
                crossings += hits.len();
            }
        }
        assert!(crossings > 3 * rays.len(), "seed {seed}: {crossings}");
    }
}

/// A lens of two parabolic cubic spans `y = ±(1 - x²)`, written with the
/// adapter's span knots, extruded over z ∈ [0, 2], and a box poking
/// through its lower wall over |x| ≤ 1/4, y ∈ [-1.5, -0.5], z ∈ [-1, 1].
fn notched_lens(topo: &mut Topology, op: BooleanOp) -> SolidId {
    let third = 1. / 3.;
    let spans = [
        [
            xy(-1., 0.),
            xy(-third, -4. * third),
            xy(third, -4. * third),
            xy(1., 0.),
        ],
        [
            xy(1., 0.),
            xy(third, 4. * third),
            xy(-third, 4. * third),
            xy(-1., 0.),
        ],
    ];
    let corners = [
        topo.add_vertex(Vertex::new(xy(-1., 0.), 1e-7)),
        topo.add_vertex(Vertex::new(xy(1., 0.), 1e-7)),
    ];
    let mut edges = Vec::new();
    for (i, poles) in spans.into_iter().enumerate() {
        let k = 3. + i as f64;
        let curve = NurbsCurve::new(
            3,
            vec![k, k, k, k, k + 1., k + 1., k + 1., k + 1.],
            poles.to_vec(),
            vec![1.; 4],
        )
        .unwrap();
        let mut edge = Edge::new(corners[i], corners[1 - i], EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((k, k + 1.)));
        edges.push(OrientedEdge::new(topo.add_edge(edge), true));
    }
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let (normal, d) = remus_topology::builder::wire_plane(topo, wire).unwrap();
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));
    let lens = extrude_preserving_curves(topo, face, Z, 2.).unwrap();
    let block = make_box(topo, 0.5, 1., 2.).unwrap();
    transform_solid(topo, block, &Mat4::translation(-0.25, -1.5, -1.)).unwrap();
    boolean(topo, op, lens, block).unwrap()
}

/// Rays across the notched lens with their closed-form distances.
fn notch_rays() -> Vec<((Point3, Vec3), Vec<f64>)> {
    // y = -0.95 meets the lower wall at x = ±w, inside the box's
    // footprint: below z = 1 the box replaces the wall, above it not.
    let w = 0.05_f64.sqrt();
    let y = Vec3::new(0., 1., 0.);
    let up = Vec3::new(1., 0., 1.);
    let shallow = Vec3::new(1., 0., 0.4);
    vec![
        ((Point3::new(-2., -0.95, 0.5), X), vec![1.75, 2.25]),
        ((Point3::new(-2., -0.95, 1.5), X), vec![2. - w, 2. + w]),
        // Beside the box side x = 1/4: both walls, at y = ∓(1 - x²).
        ((Point3::new(0.3, -3., 0.5), y), vec![2.09, 3.91]),
        // Over the notch: the box bottom y = -1.5, then the upper wall.
        ((Point3::new(0.2, -3., 0.5), y), vec![1.5, 3.96]),
        ((Point3::new(0.2, -3., 1.5), y), vec![2.04, 3.96]),
        // From inside the box up through its top row, which the lens
        // hides, to the lower wall above the notch at z = 0.9 + w + 0.21.
        (
            (Point3::new(-0.21, -0.95, 0.9), up),
            vec![(w + 0.21) * up.length()],
        ),
        // The same wall point lower down is in the notch: the box side.
        (
            (Point3::new(-0.21, -0.95, 0.5), shallow),
            vec![0.46 * shallow.length()],
        ),
    ]
}

#[test]
fn notched_spline_wall_keeps_material_outside_the_notch_only() {
    let mut topo = Topology::new();
    let solid = notched_lens(&mut topo, BooleanOp::Fuse);
    let (rays, expected): (Vec<_>, Vec<_>) = notch_rays().into_iter().unzip();
    let hits = solid_ray_distances(&topo, solid, &rays).unwrap();
    for (hits, expected) in hits.iter().zip(&expected) {
        check(hits, expected);
    }
    // A rigid placement leaves no coordinate of the frame exact.
    let rotation = Mat4::rotation_x(0.4) * Mat4::rotation_z(0.9);
    let placement = Mat4::translation(3., -2., 5.) * rotation;
    transform_solid(&mut topo, solid, &placement).unwrap();
    let moved: Vec<_> = rays
        .iter()
        .map(|&(o, d)| {
            let d = rotation.mul_point(Point3::new(d.x(), d.y(), d.z()));
            (placement.mul_point(o), Vec3::new(d.x(), d.y(), d.z()))
        })
        .collect();
    let hits = solid_ray_distances(&topo, solid, &moved).unwrap();
    for (hits, expected) in hits.iter().zip(&expected) {
        check(hits, expected);
    }
}

/// The lens's lower wall, which the box splits into three faces about the
/// notch, alone as a shell of those faces.
fn lower_lens_wall(
    topo: &mut Topology,
    solid: SolidId,
) -> (SolidId, Vec<remus_topology::face::FaceId>) {
    let faces: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| match topo.face(f).unwrap().surface() {
            FaceSurface::Nurbs(s) => s.control_points().iter().flatten().any(|p| p.y() < -1.),
            _ => false,
        })
        .collect();
    assert_eq!(faces.len(), 3);
    let shell = topo.add_shell(Shell::new(faces.clone()).unwrap());
    (topo.add_solid(Solid::new(shell, vec![])), faces)
}

#[test]
fn trimmed_spline_wall_sides_hits_within_its_band_and_refuses_off_patch_trims() {
    let mut topo = Topology::new();
    let solid = notched_lens(&mut topo, BooleanOp::Fuse);
    let y = Vec3::new(0., 1., 0.);
    // The notch's side is the wall's ruling x = 1/4 for z in [0, 1].
    let near = |dx: f64| (Point3::new(0.25 + dx, -3., 0.5), y);
    let hits = solid_ray_distances(&topo, solid, &[near(1e-6), near(-1e-6)]).unwrap();
    let x: f64 = 0.25 + 1e-6;
    check(&hits[0], &[2. + x * x, 4. - x * x]);
    let x: f64 = 0.25 - 1e-6;
    check(&hits[1], &[1.5, 4. - x * x]);
    // Within the ruling's tolerance, on the side of it each ray is.
    for dx in [1e-9, -1e-9] {
        let hits = solid_ray_distances(&topo, solid, &[near(dx)]).unwrap();
        let x = 0.25 + dx;
        let first = if dx > 0. { 2. + x * x } else { 1.5 };
        check(&hits[0], &[first, 4. - x * x]);
    }

    // The lone wall: hits beside and above the notch only.
    let (wall, faces) = lower_lens_wall(&mut topo, solid);
    let lone = |topo: &Topology| {
        solid_ray_distances(
            topo,
            wall,
            &[
                (Point3::new(0.3, -3., 0.5), y),
                (Point3::new(0.2, -3., 0.5), y),
                (Point3::new(0.2, -3., 1.5), y),
            ],
        )
    };
    let hits = lone(&topo).unwrap();
    check(&hits[0], &[2.09]);
    check(&hits[1], &[]);
    check(&hits[2], &[2.04]);

    // A row 1e-5 above its iso-curve, a corner pushed off the wall and
    // unequal weights each leave the wall without a certified chart.
    let refused = |topo: &Topology| {
        let err = lone(topo).unwrap_err();
        assert!(
            err.to_string()
                .contains("unsupported ruled ray patch or trim"),
            "{err}"
        );
    };
    // The row z = 1 bounds the wall piece above the notch.
    let is_row = |topo: &Topology, e| match topo.edge(e).unwrap().curve() {
        EdgeCurve::NurbsCurve(c) => c
            .control_points()
            .iter()
            .all(|p| (p.z() - 1.).abs() < 1e-12),
        _ => false,
    };
    let (face, row) = faces
        .iter()
        .find_map(|&f| {
            let outer = topo.face(f).unwrap().outer_wire();
            topo.wire(outer)
                .unwrap()
                .edges()
                .iter()
                .map(OrientedEdge::edge)
                .find(|&e| is_row(&topo, e))
                .map(|e| (f, e))
        })
        .unwrap();
    // Setting a curve clears the trim, so keep it.
    let replace = |topo: &mut Topology, e, c: NurbsCurve| {
        let edge = topo.edge_mut(e).unwrap();
        let trim = edge.trim();
        edge.set_curve(EdgeCurve::NurbsCurve(c));
        edge.set_trim(trim);
    };
    let EdgeCurve::NurbsCurve(original) = topo.edge(row).unwrap().curve().clone() else {
        unreachable!();
    };
    let lifted = NurbsCurve::new(
        original.degree(),
        original.knots().to_vec(),
        original
            .control_points()
            .iter()
            .map(|&p| p + Z * 1e-5)
            .collect(),
        original.weights().to_vec(),
    )
    .unwrap();
    replace(&mut topo, row, lifted);
    refused(&topo);
    replace(&mut topo, row, original);
    lone(&topo).unwrap();

    let corner = topo.edge(row).unwrap().start();
    let at = topo.vertex(corner).unwrap().point();
    topo.vertex_mut(corner)
        .unwrap()
        .set_point(at + Vec3::new(0., -1e-5, 0.));
    refused(&topo);
    topo.vertex_mut(corner).unwrap().set_point(at);
    lone(&topo).unwrap();

    // The notch's side is a ruling the boolean wrote as a cubic spline;
    // pushed 1e-5 off the wall between its ends, it leaves the chart.
    let side = faces
        .iter()
        .flat_map(|&f| {
            let outer = topo.face(f).unwrap().outer_wire();
            topo.wire(outer).unwrap().edges().to_vec()
        })
        .map(|oe| oe.edge())
        .find(|&e| match topo.edge(e).unwrap().curve() {
            EdgeCurve::NurbsCurve(c) => c
                .control_points()
                .iter()
                .all(|p| (p.x() - 0.25).abs() < 1e-9),
            _ => false,
        })
        .unwrap();
    let EdgeCurve::NurbsCurve(ruling) = topo.edge(side).unwrap().curve().clone() else {
        unreachable!();
    };
    let mut poles = ruling.control_points().to_vec();
    let middle = poles.len() / 2 - 1;
    poles[middle] = poles[middle] + Vec3::new(0., -1e-5, 0.);
    let bowed = NurbsCurve::new(
        ruling.degree(),
        ruling.knots().to_vec(),
        poles,
        ruling.weights().to_vec(),
    )
    .unwrap();
    replace(&mut topo, side, bowed);
    refused(&topo);
    replace(&mut topo, side, ruling);
    lone(&topo).unwrap();

    let FaceSurface::Nurbs(s) = topo.face(face).unwrap().surface().clone() else {
        unreachable!();
    };
    let mut weights = s.weights().to_vec();
    weights[0][1] *= 1.5;
    weights[1][1] *= 1.5;
    let rational = NurbsSurface::new(
        s.degree_u(),
        s.degree_v(),
        s.knots_u().to_vec(),
        s.knots_v().to_vec(),
        s.control_points().to_vec(),
        weights,
    )
    .unwrap();
    topo.face_mut(face)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(rational));
    refused(&topo);
}

/// A cubic ruled wall `S(u, v) = (3v, 3v - 3v² + 2v³, u)`, its poles
/// dyadic so every point named here is exact, trimmed to `v ∈ [1/4, 1/2]`
/// (no reading of the whole patch applies) by the rows `u = 0` and
/// `u = 1` and two straight rulings. The ruling at `v = 1/4`, where the
/// wall passes `(3/4, 19/32, u)`, is moved by `-η` in y, within tolerance.
fn straight_trim_wall(eta: f64) -> (Topology, SolidId) {
    let row = |z: f64| -> Vec<Point3> {
        [(0., 0.), (1., 1.), (2., 1.), (3., 2.)]
            .map(|(x, y)| Point3::new(x, y, z))
            .to_vec()
    };
    let knots = vec![0., 0., 0., 0., 1., 1., 1., 1.];
    let s = NurbsSurface::new(
        1,
        3,
        vec![0., 0., 1., 1.],
        knots.clone(),
        vec![row(0.), row(1.)],
        vec![vec![1.; 4]; 2],
    )
    .unwrap();
    let mut topo = Topology::new();
    let side = 19. / 32. - eta;
    let [v00, v01, v11, v10] = [
        Point3::new(0.75, side, 0.),
        Point3::new(0.75, side, 1.),
        Point3::new(1.5, 1., 1.),
        Point3::new(1.5, 1., 0.),
    ]
    .map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
    let mut spline = |from, to, z| {
        let curve = NurbsCurve::new(3, knots.clone(), row(z), vec![1.; 4]).unwrap();
        let mut edge = Edge::new(from, to, EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((0.25, 0.5)));
        topo.add_edge(edge)
    };
    let upper = spline(v01, v11, 1.);
    let lower = spline(v00, v10, 0.);
    let start = topo.add_edge(Edge::new(v00, v01, EdgeCurve::Line));
    let end = topo.add_edge(Edge::new(v11, v10, EdgeCurve::Line));
    let wire = Wire::new(
        vec![
            OrientedEdge::new(start, true),
            OrientedEdge::new(upper, true),
            OrientedEdge::new(end, true),
            OrientedEdge::new(lower, false),
        ],
        true,
    )
    .unwrap();
    let wire = topo.add_wire(wire);
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(s)));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    (topo, solid)
}

#[test]
fn a_hit_beside_a_straight_trim_edge_is_never_counted_from_its_rounded_point() {
    let ulp = 19. / 32. - (19_f64 / 32.).next_down();
    for k in [0., 1., 2., 3., 4.] {
        let eta = k * ulp;
        let (topo, solid) = straight_trim_wall(eta);
        // Well inside the face: S(u, 3/8) = (9/8, 207/256, u).
        let inside = [(Point3::new(-1., 207. / 256., 0.5), X)];
        let inside = solid_ray_distances(&topo, solid, &inside).unwrap();
        check(&inside[0], &[2.125]);
        // A ray through the moved ruling meets the wall about 0.53 η
        // before v = 1/4 in v, outside the trim, whose side the ruling
        // projects to only 0.15 η before it. Its computed point rounds
        // onto the ruling (it did for η of one ulp), which proves nothing
        // either way. For η = 0 the hit is on the ruling itself.
        let ray = [(Point3::new(-1., 19. / 32. - eta, 0.5), X)];
        match solid_ray_distances(&topo, solid, &ray) {
            Ok(hits) if k == 0. => check(&hits[0], &[1.75]),
            Ok(hits) => assert!(hits[0].is_empty(), "η = {eta:e}: counted {:?}", hits[0]),
            Err(err) => assert!(err.to_string().contains("extrusion ray trim"), "{err}"),
        }
    }
}

#[test]
fn an_invalid_deserialized_spline_wall_is_refused_without_a_panic() {
    let (mut topo, solid) = straight_trim_wall(0.);
    let face = solid_faces(&topo, solid).unwrap()[0];
    let FaceSurface::Nurbs(s) = topo.face(face).unwrap().surface().clone() else {
        unreachable!();
    };
    let ray = [(Point3::new(-1., 207. / 256., 0.5), X)];
    check(
        &solid_ray_distances(&topo, solid, &ray).unwrap()[0],
        &[2.125],
    );
    // Constructors reject these nets; the derived serialization does not.
    let rows = || serde_json::json!([[1., 1., 1., 1.], [1., 1., 1., 1.]]);
    let nets = [
        serde_json::json!([]),
        serde_json::json!([[], []]),
        serde_json::json!([[1., 1., 1., 1.]]),
        {
            let mut w = rows();
            w[0][0] = serde_json::json!(0.);
            w
        },
    ];
    for weights in nets {
        let mut net = serde_json::to_value(&s).unwrap();
        net["weights"] = weights.clone();
        let invalid: NurbsSurface = serde_json::from_value(net).unwrap();
        assert!(invalid.validate().is_err());
        topo.face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(invalid));
        assert!(
            solid_ray_distances(&topo, solid, &ray).is_err(),
            "weights {weights}"
        );
    }
}

#[test]
fn spindle_patch_beside_a_singular_point_is_read_clear_of_it() {
    use remus_math::surfaces::ToroidalSurface;
    use std::f64::consts::FRAC_PI_2;
    // A ring of 2e-6 under a tube of 2: the patch's lowest parallel, of
    // radius 2e-6, lies nearer the other sheet than its tolerance of 1e-7
    // can tell by the residual, but twenty tolerances from the singular
    // point below it, the only place a boundary can change sheet. Rays
    // cross the patch's own sheet only, at `z = −√(4 − (ρ − R)²)`, beside
    // the singular point too.
    let ring = 2e-6;
    let t = ToroidalSurface::new(Point3::new(0., 0., 0.), ring, 2.).unwrap();
    let (topo, solid) = iso_patch(&t, [0.4, 1.9], [-FRAC_PI_2, 0.]);
    for (rho, u) in [
        (1.5, 1.),
        (0.9, 0.5),
        (1.9, 1.8),
        (0.6, 1.2),
        (1e-3, 0.93),
        (1e-4, 1.5),
    ] {
        let (x, y) = (rho * f64::cos(u), rho * f64::sin(u));
        let rays = [
            (Point3::new(x, y, 5.), -Z),
            (Point3::new(x, y, -5.), Z * 2.),
        ];
        let hits = solid_ray_distances(&topo, solid, &rays).unwrap();
        let h = (4. - (rho - ring).powi(2)).sqrt();
        check(&hits[0], &[5. + h]);
        check(&hits[1], &[5. - h]);
    }
    // Columns outside the patch's angle meet neither sheet of it.
    let rays = [
        (Point3::new(-1.5, 0.2, 5.), -Z),
        (Point3::new(1.5, -0.2, 5.), -Z),
        (Point3::new(-6e-4, -8e-4, 5.), -Z),
    ];
    for hit in solid_ray_distances(&topo, solid, &rays).unwrap() {
        check(&hit, &[]);
    }
    // A patch whose lowest parallel passes within its tolerance of the
    // singular point may cross to the other sheet there: near it no root
    // is decided, away from it the same crossings hold.
    let tight = -((5e-8 - ring) / 2.).acos();
    let (topo, solid) = iso_patch(&t, [0.4, 1.9], [tight, 0.]);
    for rho in [1e-3, 1e-6] {
        let ray = [(Point3::new(rho * 0.6, rho * 0.8, 5.), -Z)];
        let err = solid_ray_distances(&topo, solid, &ray).unwrap_err();
        assert!(
            err.to_string().contains("spindle torus sheet"),
            "{rho}: {err}"
        );
    }
    let ray = [(Point3::new(0.9, 1.2, 5.), -Z)];
    let h = (4. - (1.5 - ring).powi(2)).sqrt();
    check(
        &solid_ray_distances(&topo, solid, &ray).unwrap()[0],
        &[5. + h],
    );
    // A patch reaching both singular points within its tolerance is not
    // read at all; one clear of both by twenty tolerances is.
    let (topo, solid) = iso_patch(&t, [0.4, 1.9], [tight, -tight]);
    let ray = [(Point3::new(0., 1.5, 5.), -Z)];
    let err = solid_ray_distances(&topo, solid, &ray).unwrap_err();
    assert!(err.to_string().contains("spindle torus sheet"), "{err}");
    let (topo, solid) = iso_patch(&t, [0.4, 1.9], [-FRAC_PI_2, FRAC_PI_2]);
    let h = (4. - (1.5 - ring).powi(2)).sqrt();
    check(
        &solid_ray_distances(&topo, solid, &ray).unwrap()[0],
        &[5. - h, 5. + h],
    );
}

#[test]
fn inner_spindle_sheet_stays_distinct_beside_the_upper_pole() {
    use remus_math::surfaces::ToroidalSurface;
    use std::f64::consts::{FRAC_PI_2, PI};
    let ring = 2e-6;
    let t = ToroidalSurface::new(Point3::new(0., 0., 0.), ring, 2.).unwrap();
    // Start just beyond the singular parallel. Negative signed radius
    // places this sheet at the opposite azimuth from its u parameter.
    // Its first parallel stays twenty tolerances from the singular point.
    let (topo, solid) = iso_patch(&t, [0.4, 1.9], [FRAC_PI_2 + ring, PI]);
    for rho in [0.6_f64, 1.2, 1.9, 1e-3, 1e-4] {
        let (x, y) = (-0.6 * rho, -0.8 * rho);
        let rays = [
            (Point3::new(x, y, 5.), -Z),
            (Point3::new(x, y, -5.), Z),
            (Point3::new(-x, -y, 5.), -Z),
        ];
        let hits = solid_ray_distances(&topo, solid, &rays).unwrap();
        let h = (4. - (rho + ring).powi(2)).sqrt();
        check(&hits[0], &[5. - h]);
        check(&hits[1], &[5. + h]);
        check(&hits[2], &[]);
    }
    // Starting within its tolerance of the singular point, the sheet is
    // not named beside it.
    let tight = ((-5e-8 - ring) / 2.).acos();
    let (topo, solid) = iso_patch(&t, [0.4, 1.9], [tight, PI]);
    let ray = [(Point3::new(-0.0006, -0.0008, 5.), -Z)];
    let err = solid_ray_distances(&topo, solid, &ray).unwrap_err();
    assert!(err.to_string().contains("spindle torus sheet"), "{err}");
    let ray = [(Point3::new(-0.72, -0.96, 5.), -Z)];
    let h = (4. - (1.2 + ring).powi(2)).sqrt();
    check(
        &solid_ray_distances(&topo, solid, &ray).unwrap()[0],
        &[5. - h],
    );
}

#[test]
fn near_equal_crease_round_oblique_rays_beside_the_pole_stop_on_its_sheet() {
    // Rays off every meridian plane, aimed at points of the patch's own
    // sheet from 0.3 down to 1e-5 from the singular point it reaches (the
    // block's top, the room's floor), stop there first.
    for concave in [false, true] {
        for rr in [2.000_001, 2.000_002] {
            let mut topo = Topology::new();
            let solid = crease_round(&mut topo, concave, rr);
            let ring = rr - 2.;
            let (centre, side): (f64, f64) = if concave { (2., -1.) } else { (8., 1.) };
            for rho in [0.3, 0.05, 1e-3, 1e-4, 1e-5] {
                for (turn, along) in [
                    (1.1, Vec3::new(0.3, -0.2, -1.)),
                    (1.25, Vec3::new(-0.25, 0.35, -1.)),
                    (1.4, Vec3::new(0.05, 0.12, -1.)),
                ] {
                    let phi = turn * std::f64::consts::PI;
                    let h = (4. - (rho - ring).powi(2)).sqrt();
                    let p = Point3::new(
                        rr + rho * phi.cos(),
                        rr + rho * phi.sin(),
                        side.mul_add(h, centre),
                    );
                    let unit = along.normalize().unwrap();
                    let hits = solid_ray_distances(&topo, solid, &[(p - unit * 5., unit)])
                        .map_err(|e| format!("concave {concave} rr {rr} {rho} {turn}: {e}"))
                        .unwrap();
                    let first = hits[0].first().copied();
                    assert!(
                        first.is_some_and(|l| (l - 5.).abs() < 1e-9),
                        "concave {concave} rr {rr} {rho} {turn}: {hits:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn near_equal_crease_round_corner_scan_reads_every_ray() {
    // The scan of fillet-down-the-crease-wider's no-crease clause: rays
    // along the corner's diagonal, a round grid 24 across (and a finer one
    // of 35) of radius 2 about it. Every ray is read, and moved, turned
    // and scaled ten times up with the part it crosses the same faces at
    // the same distances. Scaled ten times down, where the torus's ring
    // comes within the edges' tolerance of its singular point, a ray is
    // read to those crossings or refused, never answered otherwise.
    let (s2, s3, s6) = (2f64.sqrt(), 3f64.sqrt(), 6f64.sqrt());
    let placements = [
        (Mat4::translation(1e3, -2e3, 5e2), 1., true),
        (Mat4::rotation_z(0.3) * Mat4::rotation_x(-0.7), 1., true),
        (
            Mat4::translation(-40., 7., 3.) * Mat4::scale(10., 10., 10.),
            10.,
            true,
        ),
        (Mat4::scale(0.1, 0.1, 0.1), 0.1, false),
    ];
    for concave in [false, true] {
        for rr in [2.000_001, 2.000_002] {
            let (from, along) = if concave {
                (
                    Point3::new(rr + 2., rr + 2., rr + 2.),
                    Vec3::new(-1., -1., -1.) * (1. / s3),
                )
            } else {
                (
                    Point3::new(-1., -1., 11.),
                    Vec3::new(1., 1., -1.) * (1. / s3),
                )
            };
            let across = [
                Vec3::new(1., -1., 0.) * (1. / s2),
                Vec3::new(1., 1., 2.) * (1. / s6),
            ];
            let mut rays = Vec::new();
            for grid in [24_usize, 35] {
                let step = |i: usize| 2. * (2. * i as f64 / (grid - 1) as f64 - 1.);
                for i in 0..grid {
                    for j in 0..grid {
                        if step(i).hypot(step(j)) <= 2. {
                            rays.push((from + across[0] * step(i) + across[1] * step(j), along));
                        }
                    }
                }
            }
            let mut topo = Topology::new();
            let solid = crease_round(&mut topo, concave, rr);
            let read = solid_ray_distances(&topo, solid, &rays)
                .map_err(|e| format!("concave {concave} rr {rr}: {e}"))
                .unwrap();
            assert!(read.iter().all(|hits| !hits.is_empty()), "{concave} {rr}");
            for (m, k, every) in placements {
                let mut topo = Topology::new();
                let solid = crease_round(&mut topo, concave, rr);
                transform_solid(&mut topo, solid, &m).unwrap();
                let moved: Vec<_> = rays
                    .iter()
                    .map(|&(o, d)| {
                        let p = m.mul_point(o);
                        (p, m.mul_point(o + d) - p)
                    })
                    .collect();
                // At the smallest scale a refusal must cover only its own ray.
                let batch = if every { 64 } else { 1 };
                let mut answered = 0_usize;
                for (chunk, want) in moved.chunks(batch).zip(read.chunks(batch)) {
                    let got = match solid_ray_distances(&topo, solid, chunk) {
                        Ok(got) => got,
                        Err(e) => {
                            let e = e.to_string();
                            assert!(
                                !every && (e.contains("spindle") || e.contains("line-torus")),
                                "concave {concave} rr {rr} scale {k}: {e}"
                            );
                            continue;
                        }
                    };
                    assert_eq!(got.len(), chunk.len(), "{concave} {rr} {k}");
                    answered += got.len();
                    for (got, want) in got.iter().zip(want) {
                        // A corner may be listed once per face or once.
                        let (got, want) = (distinct(got), distinct(want));
                        assert_eq!(
                            got.len(),
                            want.len(),
                            "{concave} {rr} {k}: {got:?} {want:?}"
                        );
                        for (g, w) in got.iter().zip(&want) {
                            assert!(
                                (g - k * w).abs() < 1e-9 * (1. + k * w),
                                "{concave} {rr} {k}: {got:?} {want:?}"
                            );
                        }
                    }
                }
                if every {
                    assert_eq!(answered, moved.len(), "{concave} {rr} {k}");
                }
            }
        }
    }
}

#[test]
fn spindle_patches_beside_a_singular_point_match_the_reference() {
    use remus_math::surfaces::ToroidalSurface;
    use std::f64::consts::{FRAC_PI_2, PI};
    // Rings of a few microns under their tubes, as built, placed with a
    // turned axis and moved far out ten times larger: patches of either
    // sheet whose boundary keeps ten tolerances and more from the singular
    // point it reaches toward, read along rays off every meridian aimed
    // within 0.3, 0.01 and 0.001 tubes of that point, against an
    // independent bisection of each sheet's own implicit.
    let tori = [
        ToroidalSurface::new(Point3::new(0., 0., 0.), 2e-6, 2.).unwrap(),
        ToroidalSurface::with_axis(Point3::new(4., -6., 7.), 3e-6, 3., Vec3::new(2., -1., 3.))
            .unwrap(),
        ToroidalSurface::new(Point3::new(1e3, -2e3, 5e2), 2e-5, 20.).unwrap(),
    ];
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64 * 2. - 1.
    };
    for t in &tori {
        let (big, small) = (t.major_radius(), t.minor_radius());
        let height = ((small - big) * (small + big)).sqrt();
        // (sheet, u range, v range, the singular point it reaches toward).
        let cases = [
            (1., [0.4, 1.9], [-FRAC_PI_2, 0.], -1.),
            (1., [2.0, 3.5], [0.2, FRAC_PI_2], 1.),
            (-1., [0.4, 1.9], [FRAC_PI_2 + 2. * big / small, PI], 1.),
        ];
        for (sheet, u, v, pole) in cases {
            let (topo, solid) = iso_patch(t, u, v);
            let at = t.center() + t.z_axis() * (pole * height);
            let reach = big + small;
            let (mut answered, mut compared) = (0, 0);
            for aim in [0.3, 1e-2, 1e-3] {
                for _ in 0..30 {
                    let origin = at + Vec3::new(next(), next(), next()) * (2. * reach);
                    let toward = at + Vec3::new(next(), next(), next()) * (aim * small);
                    let unit = (toward - origin).normalize().unwrap();
                    let Some(expected) =
                        iso_patch_reference(t, sheet, u, v, origin, unit, 5. * reach)
                    else {
                        continue;
                    };
                    compared += 1;
                    let hits = solid_ray_distances(&topo, solid, &[(origin, unit)])
                        .map_err(|e| format!("{origin:?} {unit:?}: {e}"))
                        .unwrap();
                    answered += 1;
                    assert_eq!(
                        hits[0].len(),
                        expected.len(),
                        "{origin:?} {unit:?}: {hits:?} vs {expected:?}"
                    );
                    for (a, b) in hits[0].iter().zip(&expected) {
                        assert!(
                            (a - b).abs() < 1e-9 * reach,
                            "{origin:?} {unit:?}: {hits:?} vs {expected:?}"
                        );
                    }
                }
            }
            assert!(
                compared >= 60 && answered == compared,
                "{answered} of {compared}"
            );
        }
    }
}

#[test]
fn spindle_patch_reaching_its_singular_point_is_never_misread() {
    use remus_math::surfaces::ToroidalSurface;
    // A ring of 0.01 under a tube of 2, whose patch's lowest parallel comes
    // within the edges' tolerance of the singular point below it (or a hair
    // across, on the other sheet), as built and moved far out. That
    // parallel's samples have no certain `u`: across the axis the chart
    // turns it a half turn, and beside it the rounding of a sample's
    // position, over its distance from the axis, leaves `u` loose. A ray
    // far from the singular point but near a side of the patch is read to
    // the patch's own crossing or refused, never answered otherwise. Moved
    // 1e3 out with the parallel 1e-10 off the axis, a ray 5e-6 outside a
    // side once hit the patch; 1e6 out with it 2e-7 off (clear of the
    // singular point by twice the tolerance), one 5e-6 inside once missed.
    let ring = 0.01;
    let (u0, u1) = (0.4, 1.9);
    let cases = [
        // (centre, the lowest parallel's signed radius, whose reads hold
        // the samples' `u` certain).
        (
            Point3::new(0., 0., 0.),
            [5e-8, 1e-12, 0., -1e-12, -5e-8],
            5e-8,
        ),
        (
            Point3::new(1e3, -2e3, 5e2),
            [1e-5, 2e-7, 1e-8, 1e-10, -1e-10],
            1e-5,
        ),
        (
            Point3::new(1e6, -2e6, 5e5),
            [1e-3, 1e-5, 2e-7, 1e-10, -2e-7],
            1e-3,
        ),
    ];
    for (c, offsets, certain) in cases {
        let t = ToroidalSurface::new(c, ring, 2.).unwrap();
        for s in offsets {
            let low = -((s - ring) / 2.).acos();
            let (topo, solid) = iso_patch(&t, [u0, u1], [low, 0.]);
            let mut answered = 0;
            for rho in [1e-3, 0.01, 0.05, 0.3, 1.5] {
                for u in [
                    0.5, 1.2, 1.8, 0.2, 2.5, 3.5, 4.5, 5.5, 0.4001, 0.4003, 0.401, 0.3999, 0.399,
                    1.8999, 1.8997, 1.899, 1.9001, 1.901,
                ] {
                    let inside = u > u0 && u < u1;
                    // Hits within ten tolerances of a side are left out.
                    if rho * f64::sin((u - u0).abs().min((u - u1).abs())) < 1e-6 {
                        continue;
                    }
                    let ray = [(c + Vec3::new(rho * u.cos(), rho * u.sin(), 5.), -Z)];
                    let Ok(hits) = solid_ray_distances(&topo, solid, &ray) else {
                        continue;
                    };
                    answered += 1;
                    let h = (4. - (rho - ring).powi(2)).sqrt();
                    let expected: &[f64] = if inside { &[5. + h] } else { &[] };
                    assert_eq!(
                        hits[0].len(),
                        expected.len(),
                        "{c:?} s {s} rho {rho} u {u}: {hits:?} vs {expected:?}"
                    );
                    for (a, b) in hits[0].iter().zip(expected) {
                        assert!(
                            (a - b).abs() < 1e-9,
                            "{c:?} s {s} rho {rho} u {u}: {hits:?}"
                        );
                    }
                }
            }
            // A boundary on its own sheet whose samples keep `u` certain is read;
            // one crossing to the other sheet is refused.
            if s >= certain {
                assert!(answered > 0, "{c:?} s {s}");
            }
            if s <= 0. {
                assert_eq!(answered, 0, "{c:?} s {s}");
            }
        }
    }
}

#[test]
fn spindle_patch_with_a_meridian_shifted_beside_its_singular_point_is_never_misread() {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::ToroidalSurface;
    // A ring of 0.01 under a tube of 2 whose patch's lowest parallel comes
    // within `s` of the singular point below it, and whose meridian at
    // `u1` is moved `d` off its plane, across it (within the edges'
    // tolerance of 1e-7). Near the axis that meridian's `u` swings by
    // `atan(d / s)`, a quarter turn at the origin, so the chart chord from
    // its lowest sample to the next, 0.1 up, strays far across the true
    // side: a ray outside the side once hit the patch, one inside missed
    // it. Each is read to the patch's own crossing or refused.
    let ring = 0.01;
    let (u0, u1) = (0.4, 1.9_f64);
    let cases = [
        (Point3::new(0., 0., 0.), 5e-8, 5e-8),
        (Point3::new(1e3, -2e3, 5e2), 1e-5, 5e-8),
    ];
    for (c, s, d) in cases {
        let t = ToroidalSurface::new(c, ring, 2.).unwrap();
        let low = -((s - ring) / 2.).acos();
        let radial = t.x_axis() * u1.cos() + t.y_axis() * u1.sin();
        let normal = radial.cross(t.z_axis());
        for side in [-1., 1.] {
            let (mut topo, solid) = iso_patch(&t, [u0, u1], [low, 0.]);
            let face = solid_faces(&topo, solid).unwrap()[0];
            let wire = topo.face(face).unwrap().outer_wire();
            let meridian = topo.wire(wire).unwrap().edges()[1].edge();
            let moved =
                Circle3D::new_with_ref(c + radial * ring + normal * (side * d), normal, 2., radial)
                    .unwrap();
            let edge = topo.edge_mut(meridian).unwrap();
            edge.set_curve(EdgeCurve::Circle(moved));
            edge.set_trim(Some((low, 0.)));
            for rho in [0.02, 0.035, 0.05, 0.065, 0.08] {
                for du in [-0.2, -0.05, -2e-3, 2e-3, 0.05, 0.2] {
                    let u = u1 + du;
                    // Hits within ten tolerances of the side are left out.
                    if rho * f64::sin(du.abs()) < 1e-6 + d {
                        continue;
                    }
                    let ray = [(c + Vec3::new(rho * u.cos(), rho * u.sin(), 5.), -Z)];
                    let Ok(hits) = solid_ray_distances(&topo, solid, &ray) else {
                        continue;
                    };
                    let h = (4. - (rho - ring).powi(2)).sqrt();
                    let expected: &[f64] = if du < 0. { &[5. + h] } else { &[] };
                    assert_eq!(
                        hits[0].len(),
                        expected.len(),
                        "{c:?} s {s} d {} rho {rho} du {du}: {hits:?} vs {expected:?}",
                        side * d
                    );
                    for (a, b) in hits[0].iter().zip(expected) {
                        assert!((a - b).abs() < 1e-9, "{c:?} rho {rho} du {du}: {hits:?}");
                    }
                }
            }
        }
    }
}
