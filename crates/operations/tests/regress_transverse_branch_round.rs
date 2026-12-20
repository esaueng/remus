//! Closed rolling-ball fillet on two exterior cylinders. A section normal
//! to the sharp edge can pass both contact checks yet add too much stock.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::{FRAC_PI_4, PI, TAU};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::quadrature::gauss_legendre_points;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::{BlendError, fillet_v2};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{solid_surface_area, solid_volume};
use remus_operations::primitives::make_cylinder;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const STOCK: f64 = 6.0;
const LENGTH: f64 = 30.0;
const HEIGHT: f64 = 14.0;

fn junction(t: &mut Topology, b: f64, height: f64, turn: f64) -> (SolidId, EdgeId) {
    let run = make_cylinder(t, STOCK, LENGTH).unwrap();
    transform_solid(
        t,
        run,
        &Mat4([
            [0., 0., 1., -LENGTH / 2.],
            [0., -1., 0., 0.],
            [1., 0., 0., 0.],
            [0., 0., 0., 1.],
        ]),
    )
    .unwrap();
    let stem = make_cylinder(t, b, height).unwrap();
    transform_solid(t, stem, &Mat4::rotation_z(turn)).unwrap();
    let solid = boolean(t, BooleanOp::Fuse, run, stem).unwrap();
    let adj = t.build_adjacency(solid).unwrap();
    let edge = solid_edges(t, solid)
        .unwrap()
        .into_iter()
        .find(|&e| {
            let faces = adj.faces_for_edge(e);
            faces.len() == 2
                && faces[0] != faces[1]
                && faces
                    .iter()
                    .all(|&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
        })
        .unwrap();
    (solid, edge)
}

// Integrate the analytic skin, independently of the fit, topology and
// mesher. Flux of (x,0,0) gives volume. The shaft ends contribute the
// full shaft volume, the stem cap and remaining shaft wall contribute zero.
fn reference(b: f64, r: f64) -> (f64, f64) {
    let mut volume = PI * STOCK * STOCK * LENGTH;
    let mut area = TAU * STOCK * (LENGTH + STOCK) + PI * b * b;
    let (a, h) = (b + r, STOCK + r);
    // Four symmetric quadrants. C=(a cos phi,a sin phi,z) is the ball centre.
    for p in gauss_legendre_points(20) {
        let (s, c) = ((p.x + 1.) * FRAC_PI_4).sin_cos();
        let weight = PI * p.w;
        let z = (h * h - a * a * s * s).sqrt();
        let dz = -a * a * s * c / z;
        let ddz = (a * a * (s * s - c * c) - dz * dz) / z;
        let speed = a.hypot(dz);
        let acceleration = Vec3::new(-a * c, -a * s, ddz);
        // Remove the opening in the developed shaft by Green's theorem:
        // integral x STOCK d(alpha), alpha=asin(a sin(phi)/h).
        area += weight * (b * (HEIGHT - z) - STOCK * a * a * c * c / z);
        volume += weight * b * b * c * c * (HEIGHT - z);
        let stem = Vec3::new(c, s, 0.);
        let shaft = Vec3::new(0., a * s / h, z / h);
        let cosine = stem.dot(shaft);
        let across = (shaft - stem * cosine).normalize().unwrap();
        let half_angle = 0.5 * cosine.acos();
        // The round is C-r*n with outward unit normal n. Differentiating
        // n dot C' = 0 gives the longitudinal factor of the area element.
        for q in gauss_legendre_points(12) {
            let (sin, cos) = ((q.x + 1.) * half_angle).sin_cos();
            let n = stem * cos + across * sin;
            let da = weight * half_angle * q.w * r * (speed + r * n.dot(acceleration) / speed);
            area += da;
            volume += da * (a * c - r * n.x()) * n.x();
        }
    }
    (volume, area)
}

#[test]
fn exterior_round_follows_the_offset_intersection() {
    for (b, r, turn) in [(3., 1., 0.81), (4.8, 1., 2.2), (2.25, 0.75, -0.32)] {
        let t = &mut Topology::new();
        let (base, edge) = junction(t, b, HEIGHT, turn);
        let result = fillet_v2(t, base, &[edge], r).unwrap();
        assert!(!result.is_partial);
        let solid = result.solid;
        let report = validate_solid(t, solid).unwrap();
        assert!(report.is_valid(), "{report:?}");
        let (volume, area) = reference(b, r);
        let dv = solid_volume(t, solid, 1e-4).unwrap() - volume;
        let da = solid_surface_area(t, solid, 1e-4).unwrap() - area;
        assert!(dv.abs() < 1e-5, "b={b} dv={dv}");
        // The NURBS face's public area is chordal at this deflection.
        assert!(da.abs() < 1e-6 * area, "b={b} da={da}");
        let mut bands = 0;
        for f in solid_faces(t, solid).unwrap() {
            let face = t.face(f).unwrap();
            let FaceSurface::Nurbs(surface) = face.surface() else {
                continue;
            };
            bands += 1;
            for i in 0..97 {
                for u in [0., 0.25, 0.5, 0.75, 1.] {
                    let (p, n) = surface.point_and_normal(u, f64::from(i) / 97.);
                    let center = p + n.unwrap() * if face.is_reversed() { -r } else { r };
                    assert!((center.x().hypot(center.y()) - b - r).abs() < 1e-6);
                    assert!((center.y().hypot(center.z()) - STOCK - r).abs() < 1e-6);
                }
            }
        }
        assert_eq!(bands, 1);
        // Halfway round a quadrant the sharp edge and centreline have
        // different tangents. Straddle the analytic arc's midpoint here,
        // well inside the old walk's error but outside boundary tolerance.
        let (s, c) = FRAC_PI_4.sin_cos();
        let y = (b + r) * s;
        let z = ((STOCK + r).powi(2) - y * y).sqrt();
        let center = Point3::new((b + r) * c, y, z);
        let normal = (Vec3::new(c, s, 0.) + Vec3::new(0., y, z) * (STOCK + r).recip())
            .normalize()
            .unwrap();
        for (distance, expected) in [
            (r + 0.00005, PointClassification::Inside),
            (r - 0.00005, PointClassification::Outside),
        ] {
            let p = center - normal * distance;
            assert_eq!(
                classify_point(t, solid, p, &ClassifyOptions::default()).unwrap(),
                expected,
                "b={b} p={p:?}"
            );
        }
        // At y=0 the round fills the gap up to the quarter circle.
        for sign in [-1., 1.] {
            for (d, expected) in [
                (0.29, PointClassification::Inside),
                (0.30, PointClassification::Outside),
            ] {
                let p = Point3::new(sign * (b + d * r), 0., STOCK + d * r);
                assert_eq!(
                    classify_point(t, solid, p, &ClassifyOptions::default()).unwrap(),
                    expected
                );
            }
        }
    }
}

#[test]
fn branch_end_limits_the_round_even_when_the_seam_clears() {
    let t = &mut Topology::new();
    // At the seam (y near its maximum) the ball clears the branch end,
    // but at y=0 its contact would be at z=7, past that end.
    let (base, edge) = junction(t, 3., 6.75, 1.45);
    let before = remus_io::arena_io::serialize_solid(t, base).unwrap();
    let error = fillet_v2(t, base, &[edge], 1.)
        .err()
        .expect("round must stop at cap");
    assert!(
        matches!(
            error,
            remus_operations::OperationsError::Blend(BlendError::CliffEncountered { .. })
        ),
        "{error:?}"
    );
    assert_eq!(
        before,
        remus_io::arena_io::serialize_solid(t, base).unwrap()
    );
}

#[test]
fn rounding_the_cap_shortens_the_branch_in_either_order() {
    use remus_topology::edge::EdgeCurve;
    let t = &mut Topology::new();
    let (base, edge) = junction(t, 3., 7.75, 0.63);
    let cap = solid_edges(t, base).unwrap().into_iter().find(|&id| {
        matches!(t.edge(id).unwrap().curve(), EdgeCurve::Circle(c) if c.center().z() > STOCK)
    }).unwrap();
    // Each radius fits alone. Together the cap contact descends to
    // z=6.75 while the saddle contact reaches z=7.
    for edges in [[edge, cap], [cap, edge]] {
        let error = fillet_v2(t, base, &edges, 1.)
            .err()
            .expect("setbacks overlap");
        assert!(
            matches!(
                error,
                remus_operations::OperationsError::Blend(BlendError::CliffEncountered { .. })
            ),
            "{error:?}"
        );
        let separated = fillet_v2(t, base, &edges, 0.75).unwrap();
        assert!(!separated.is_partial);
        assert!(validate_solid(t, separated.solid).unwrap().is_valid());
    }
}

#[test]
fn fitted_stem_rim_keeps_material_on_both_sides_of_the_saddle() {
    use remus_check::classify::PreparedFaceTrim;
    use remus_math::tolerance::Tolerance;
    use remus_operations::blend_ops::fillet_cascade;
    use remus_operations::classify::{
        PointClassification::{Inside, Outside},
        classify_points,
    };

    let t = &mut Topology::new();
    let (b, r) = (0.8 * STOCK, 1.);
    let (base, edge) = junction(t, b, HEIGHT, -0.056_250_060_237_158_09);
    let solid = fillet_cascade(t, base, &[edge], r).unwrap().solid;

    // Both witnesses are inside the original stock. Rays from them exit
    // near the stem contact, where coarse chords lost or doubled a crossing.
    let points = [
        Point3::new(
            0.099_713_146_329_662_55,
            4.244_287_683_329_693,
            3.238_743_504_995_379,
        ),
        Point3::new(
            4.476_300_060_392_161,
            0.980_475_655_278_161_9,
            6.726_871_504_995_379,
        ),
        Point3::new(0., b - 0.01, HEIGHT - 1.),
        Point3::new(0., b + 0.01, HEIGHT - 1.),
        Point3::new(LENGTH / 3., 0., STOCK - 0.01),
        Point3::new(LENGTH / 3., 0., STOCK + 0.01),
    ];
    assert!(points[0].y().hypot(points[0].z()) < STOCK);
    assert!(points[1].x().hypot(points[1].y()) < b);
    assert_eq!(
        classify_points(t, solid, &points, 1e-4, Tolerance::new().linear).unwrap(),
        [Inside, Inside, Inside, Outside, Inside, Outside]
    );

    // On the stem the contact has the ball centre's height. The wall
    // above it remains, while the round replaces the wall below. Check
    // both signs of curvature around the entire fitted rim, independently
    // of the classifier's choice of rays.
    let stem = solid_faces(t, solid)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Cylinder(c) if c.radius() < STOCK))
        .unwrap();
    let trim = PreparedFaceTrim::new(t, stem).unwrap();
    for i in 0..2048 {
        let (s, c) = (TAU * (f64::from(i) + 0.5) / 2048.).sin_cos();
        let z = ((STOCK + r).powi(2) - ((b + r) * s).powi(2)).sqrt();
        for d in [-0.001, 0.001] {
            let p = Point3::new(b * c, b * s, z + d);
            assert_eq!(trim.contains(p).unwrap(), d > 0., "p={p:?}");
        }
    }
}
