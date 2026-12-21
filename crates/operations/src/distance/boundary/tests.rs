#![allow(clippy::unwrap_used, clippy::float_cmp)]
use super::*;
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use crate::transform::transform_solid;
use remus_math::mat::Mat4;
use remus_topology::explorer::{solid_edges, solid_faces};

#[track_caller]
fn normal(actual: Option<Vec3>, expected: Vec3) {
    assert!(
        (actual.unwrap() - expected).length() < 1e-11,
        "{actual:?} vs {expected:?}"
    );
}
#[track_caller]
fn pair(actual: Option<[f64; 2]>, expected: [f64; 2]) {
    for (a, b) in actual.unwrap().into_iter().zip(expected) {
        assert!((a - b).abs() < 1e-11, "{actual:?} vs {expected:?}");
    }
}

/// A box's normals: one tolerance band below the bottom face (and beyond),
/// at its edges and corners, at its centre, and either side of the crease
/// band of its `x = 0`/`y = 0` edge. A point within the band (`5e-8`, half
/// the default linear tolerance) of an edge whose faces meet at an angle is
/// on the crease and has no normal; one at twice the band has its face's.
#[test]
fn plane_cutoff_creases_and_separate_minima() {
    let mut t = Topology::new();
    let s = make_box(&mut t, 4.0, 4.0, 4.0).unwrap();
    let limit = 10.0 * Tolerance::new().linear;
    let band = Tolerance::new().linear;
    let p = [
        Point3::new(1.0, 1.0, -limit),
        Point3::new(1.0, 1.0, -limit.next_up()),
        Point3::new(4.0, 4.0, 2.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(5.0, 5.0, 2.0),
        Point3::new(2.0, 2.0, 2.0),
        Point3::new(0.0, 0.5 * band, 2.0),
        Point3::new(0.0, 2.0 * band, 2.0),
    ];
    let n = solid_boundary_normals(&t, &p, s).unwrap();
    normal(n[0], Vec3::new(0.0, 0.0, -1.0));
    assert_eq!(&n[1..7], &[None; 6]);
    normal(n[7], Vec3::new(-1.0, 0.0, 0.0));
    let flat = Some([0.0; 2]);
    assert_eq!(
        nearest_boundary_curvatures(&t, &p, s).unwrap(),
        [flat, flat, None, None, None, flat, None, flat]
    );
}

#[test]
fn cone_uses_the_projected_radius_and_the_angle_from_the_axis() {
    let mut t = Topology::new();
    let s = make_cone(&mut t, 6.0, 0.0, 8.0).unwrap();
    let motion = Mat4::translation(-2.0, 7.0, 11.0) * Mat4::rotation_y(0.65);
    transform_solid(&mut t, s, &motion).unwrap();
    let p = [
        Point3::new(3.0, 0.0, 4.0),
        Point3::new(3.8, 0.0, 4.6),
        Point3::new(2.2, 0.0, 3.4),
        Point3::new(0.0, 0.0, 8.0),
        Point3::new(0.0, 0.0, 10.0),
        Point3::new(7.0, 0.0, -1.0),
    ]
    .map(|q| motion.mul_point(q));
    let n = solid_boundary_normals(&t, &p, s).unwrap();
    normal(n[0], p[1] - p[0]);
    assert_eq!(&n[1..], &[None; 5]);
    let k = nearest_boundary_curvatures(&t, &p, s).unwrap();
    for &v in &k[..3] {
        pair(v, [0.8 / 3.0, 0.0]);
    }
    assert_eq!(&k[3..], &[None; 3]);
}

#[test]
fn truncated_cone_and_cylinder_end_at_their_rims() {
    let mut t = Topology::new();
    let s = make_cone(&mut t, 2.0, 5.0, 4.0).unwrap();
    let p = [
        Point3::new(0.5, 0.0, -2.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(3.5, 0.0, 2.0),
    ];
    let k = nearest_boundary_curvatures(&t, &p, s).unwrap();
    assert_eq!(k[0], Some([0.0; 2]));
    assert_eq!(k[1], None);
    pair(k[2], [0.8 / 3.5, 0.0]);
    let cyl = make_cylinder(&mut t, 2.0, 6.0).unwrap();
    let p = [
        Point3::new(2.0, 0.0, 3.0),
        Point3::new(1.9, 0.0, 7.0),
        Point3::new(3.0, 0.0, 7.0),
        Point3::new(0.0, 0.0, 3.0),
    ];
    normal(
        solid_boundary_normals(&t, &p, cyl).unwrap()[0],
        Vec3::new(1.0, 0.0, 0.0),
    );
    assert_eq!(
        nearest_boundary_curvatures(&t, &p, cyl).unwrap(),
        [Some([0.5, 0.0]), Some([0.0; 2]), None, Some([0.5, 0.0])]
    );
    // Equal minima at the cap and wall, with different curvatures.
    assert!(nearest_boundary_curvatures(&t, &[p[0], Point3::new(1.0, 0.0, 1.0)], cyl).is_err());
}

#[test]
fn sphere_equator_poles_and_reversed_cavity() {
    let mut t = Topology::new();
    let outer = make_sphere(&mut t, 6.0, 8).unwrap();
    let void = make_sphere(&mut t, 2.0, 8).unwrap();
    let hollow = boolean(&mut t, BooleanOp::Cut, outer, void).unwrap();
    assert_eq!(t.solid(hollow).unwrap().inner_shells().len(), 1);
    let p = [
        Point3::new(6.0, 0.0, 0.0),
        Point3::new(0.0, 0.0, -6.0),
        Point3::new(0.0, 0.0, 2.0),
        Point3::new(2.1, 0.0, 0.0),
    ];
    let n = solid_boundary_normals(&t, &p, hollow).unwrap();
    normal(n[0], Vec3::new(1.0, 0.0, 0.0));
    normal(n[1], Vec3::new(0.0, 0.0, -1.0));
    normal(n[2], Vec3::new(0.0, 0.0, -1.0));
    assert_eq!(n[3], None);
    let k = nearest_boundary_curvatures(&t, &p, hollow).unwrap();
    assert_eq!(
        k,
        [
            Some([1.0 / 6.0; 2]),
            Some([1.0 / 6.0; 2]),
            Some([-0.5; 2]),
            Some([-0.5; 2])
        ]
    );
}

#[test]
fn through_bore_excludes_the_cap_hole_and_inverts_the_wall() {
    let mut t = Topology::new();
    let blank = make_box(&mut t, 10.0, 10.0, 6.0).unwrap();
    let tool = make_cylinder(&mut t, 2.0, 8.0).unwrap();
    transform_solid(&mut t, tool, &Mat4::translation(5.0, 5.0, -1.0)).unwrap();
    let s = boolean(&mut t, BooleanOp::Cut, blank, tool).unwrap();
    let p = [
        Point3::new(7.0, 5.0, 3.0),
        Point3::new(6.0, 5.0, 5.9),
        Point3::new(7.0, 5.0, 6.0),
        Point3::new(6.0, 5.0, 6.0),
        Point3::new(5.0, 5.0, 7.0),
    ];
    let n = solid_boundary_normals(&t, &p, s).unwrap();
    normal(n[0], Vec3::new(-1.0, 0.0, 0.0));
    assert_eq!(&n[1..], &[None; 4]);
    let bore = Some([0.0, -0.5]);
    assert_eq!(
        nearest_boundary_curvatures(&t, &p, s).unwrap(),
        [bore, bore, None, None, None]
    );
}

#[test]
fn tangent_join_shares_a_normal_but_has_two_curvatures() {
    let mut t = Topology::new();
    let blank = make_box(&mut t, 8.0, 8.0, 8.0).unwrap();
    let edge = solid_edges(&t, blank)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let e = t.edge(id).unwrap();
            [e.start(), e.end()].iter().all(|&v| {
                let p = t.vertex(v).unwrap().point();
                p.x() == 0.0 && p.y() == 0.0
            })
        })
        .unwrap();
    let s = crate::blend_ops::fillet_v2(&mut t, blank, &[edge], 1.0)
        .unwrap()
        .solid;
    let p = [
        Point3::new(0.0, 1.0, 4.0),
        Point3::new(1.0, 0.0, 4.0),
        Point3::new(2.0, 1.0, 4.0),
    ];
    let n = solid_boundary_normals(&t, &p, s).unwrap();
    normal(n[0], Vec3::new(-1.0, 0.0, 0.0));
    normal(n[1], Vec3::new(0.0, -1.0, 0.0));
    assert_eq!(n[2], None);
    assert!(nearest_boundary_curvatures(&t, &p[..1], s).is_err());
    pair(
        nearest_boundary_curvatures(&t, &[Point3::new(-1.0, -1.0, 4.0)], s).unwrap()[0],
        [1.0, 0.0],
    );
}

#[test]
fn torus_inner_outer_oblique_and_pinch() {
    let mut t = Topology::new();
    let s = make_torus(&mut t, 5.0, 2.0, 8).unwrap();
    let p = [
        Point3::new(3.0, 0.0, 0.0),
        Point3::new(7.0, 0.0, 0.0),
        Point3::new(8.0, 0.0, 4.0),
    ];
    let n = solid_boundary_normals(&t, &p, s).unwrap();
    normal(n[0], Vec3::new(-1.0, 0.0, 0.0));
    normal(n[1], Vec3::new(1.0, 0.0, 0.0));
    let k = nearest_boundary_curvatures(&t, &p, s).unwrap();
    pair(k[0], [0.5, -1.0 / 3.0]);
    pair(k[1], [0.5, 1.0 / 7.0]);
    pair(k[2], [0.5, 0.6 / 6.2]);
    let spine = [Point3::new(5.0, 0.0, 0.0)];
    assert_eq!(solid_boundary_normals(&t, &spine, s).unwrap(), [None]);
    assert!(nearest_boundary_curvatures(&t, &spine, s).is_err());
    // Preserve the seam vertex on the outer equator at x=7.
    let id = solid_faces(&t, s).unwrap()[0];
    let origin = Point3::new(0.0, 0.0, 0.0);
    let horn = remus_math::surfaces::ToroidalSurface::new(origin, 3.5, 3.5).unwrap();
    t.face_mut(id)
        .unwrap()
        .set_surface(FaceSurface::Torus(horn));
    assert_eq!(solid_boundary_normals(&t, &[origin], s).unwrap(), [None]);
    assert_eq!(
        nearest_boundary_curvatures(&t, &[origin], s).unwrap(),
        [None]
    );
}

#[test]
fn empty_and_nonfinite_batches() {
    let mut t = Topology::new();
    let s = make_box(&mut t, 1.0, 1.0, 1.0).unwrap();
    let p = [Point3::new(1.0, 0.5, 0.5), Point3::new(0.0, f64::NAN, 0.0)];
    assert!(solid_boundary_normals(&t, &[], s).unwrap().is_empty());
    assert!(nearest_boundary_curvatures(&t, &[], s).unwrap().is_empty());
    assert!(solid_boundary_normals(&t, &p, s).is_err());
    assert!(nearest_boundary_curvatures(&t, &p, s).is_err());
}

#[test]
fn nonunique_normals_inside_the_cutoff_and_freeform_refusals() {
    let mut t = Topology::new();
    let radius = 5.0 * Tolerance::new().linear;
    let tiny = make_sphere(&mut t, radius, 8).unwrap();
    let center = [Point3::new(0.0, 0.0, 0.0)];
    assert!(solid_boundary_normals(&t, &center, tiny).is_err());
    pair(
        nearest_boundary_curvatures(&t, &center, tiny).unwrap()[0],
        [radius.recip(); 2],
    );

    let ball = make_sphere(&mut t, 2.0, 8).unwrap();
    transform_solid(&mut t, ball, &Mat4::scale(2.0, 1.0, 1.0)).unwrap();
    let p = [Point3::new(4.0, 0.0, 0.0)];
    assert!(matches!(
        solid_boundary_normals(&t, &p, ball),
        Err(OperationsError::Unsupported { .. })
    ));
    assert!(matches!(
        nearest_boundary_curvatures(&t, &p, ball),
        Err(OperationsError::Unsupported { .. })
    ));
}

#[test]
fn cancelling_carrier_and_placement_refuse_instead_of_missing_the_boundary() {
    let mut t = Topology::new();
    let radius = 2.0_f64.powi(40);
    let s = make_sphere(&mut t, radius, 8).unwrap();
    transform_solid(&mut t, s, &Mat4::translation(radius, 0.0, 0.0)).unwrap();
    // The origin is exactly on the sphere, but radius * sin(pi) alone
    // exceeds the normal cutoff if the foot is reconstructed in world space.
    let p = [Point3::new(0.0, 0.0, 0.0)];
    assert!(solid_boundary_normals(&t, &p, s).is_err());
    assert!(nearest_boundary_curvatures(&t, &p, s).is_err());
}

#[test]
fn projection_selects_a_horn_pinch_even_away_from_the_origin() {
    let mut t = Topology::new();
    let s = make_torus(&mut t, 5.0, 2.0, 8).unwrap();
    let id = solid_faces(&t, s).unwrap()[0];
    let origin = Point3::new(0.0, 0.0, 0.0);
    let horn = remus_math::surfaces::ToroidalSurface::new(origin, 3.5, 3.5).unwrap();
    t.face_mut(id)
        .unwrap()
        .set_surface(FaceSurface::Torus(horn));
    let points = [Point3::new(1e-8, 0.0, 0.0), Point3::new(-1e-8, 0.0, 0.0)];
    assert_eq!(solid_boundary_normals(&t, &points, s).unwrap(), [None; 2]);
    assert_eq!(
        nearest_boundary_curvatures(&t, &points, s).unwrap(),
        [None; 2]
    );
}

/// The crease band is a length, read the same wherever the part lies: a
/// point on a box's top face half the default linear tolerance from its
/// edge with a side is on the crease (no normal, no curvature), one twice
/// the tolerance from it has the top's normal, at the origin, a million out
/// and turned.
#[test]
fn projection_does_not_turn_a_nearby_side_into_a_crease() {
    let band = Tolerance::new().linear;
    for (base, angle) in [
        (0.0, 0.0),
        (999_999.0, 0.0),
        (999_999.0, std::f64::consts::FRAC_PI_6),
    ] {
        let mut t = Topology::new();
        let s = make_box(&mut t, 1.0, 1.0, 1.0).unwrap();
        let pose = Mat4::translation(0.0, 0.0, base) * Mat4::rotation_z(angle);
        transform_solid(&mut t, s, &pose).unwrap();
        let points = [
            pose.mul_point(Point3::new(0.5 * band, 0.5, 1.0)),
            pose.mul_point(Point3::new(2.0 * band, 0.5, 1.0)),
            pose.mul_point(Point3::new(0.0, 0.5, 1.0)),
        ];
        let n = solid_boundary_normals(&t, &points, s).unwrap();
        assert!(n[0].is_none(), "{base} {angle}: {:?}", n[0]);
        normal(n[1], Vec3::new(0.0, 0.0, 1.0));
        assert!(n[2].is_none());
        assert_eq!(
            nearest_boundary_curvatures(&t, &points, s).unwrap(),
            [None, Some([0.0; 2]), None]
        );
    }
}

#[test]
fn projection_keeps_other_normals_for_large_finite_queries() {
    let mut t = Topology::new();
    let s = make_sphere(&mut t, 1.0, 8).unwrap();
    let points = [Point3::new(1e200, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)];
    let n = solid_boundary_normals(&t, &points, s).unwrap();
    assert!(n[0].is_none());
    normal(n[1], Vec3::new(1.0, 0.0, 0.0));
}

#[test]
fn shallow_cone_keeps_the_shared_rim_after_a_rigid_motion() {
    let mut t = Topology::new();
    let s = make_cone(&mut t, 2.3, 2.314, 4.5).unwrap();
    let motion = Mat4::translation(2.5, 3.5, 6.5) * Mat4::rotation_y(0.27) * Mat4::rotation_x(0.52);
    transform_solid(&mut t, s, &motion).unwrap();
    let rim = (0..24)
        .map(|i| {
            let (sin, cos) = (f64::from(i) * std::f64::consts::TAU / 24.0).sin_cos();
            motion.mul_point(Point3::new(2.3 * cos, 2.3 * sin, 0.0))
        })
        .collect::<Vec<_>>();
    assert_eq!(solid_boundary_normals(&t, &rim, s).unwrap(), [None; 24]);
    assert_eq!(
        nearest_boundary_curvatures(&t, &rim, s).unwrap(),
        [None; 24]
    );
}

#[test]
fn trimmed_spherical_boundary_excludes_the_unexposed_patch() {
    for (op, sign) in [(BooleanOp::Fuse, 1.0), (BooleanOp::Cut, -1.0)] {
        let mut t = Topology::new();
        let blank = make_box(&mut t, 6.0, 6.0, 6.0).unwrap();
        let ball = make_sphere(&mut t, 2.0, 8).unwrap();
        transform_solid(&mut t, ball, &Mat4::translation(6.0, 6.0, 6.0)).unwrap();
        let s = boolean(&mut t, op, blank, ball).unwrap();
        let c = Point3::new(6.0, 6.0, 6.0);
        let n = Vec3::new(1.0, 1.0, 1.0).normalize().unwrap();
        let p = [c + n * (2.0 * sign), c - n * (2.0 * sign)];
        let result = solid_boundary_normals(&t, &p, s).unwrap();
        normal(result[0], n);
        assert!(result[1].is_none());
        pair(
            nearest_boundary_curvatures(&t, &p[..1], s).unwrap()[0],
            [sign / 2.0; 2],
        );
    }
}

#[test]
fn finite_outlier_does_not_poison_planar_batch() {
    let mut t = Topology::new();
    let s = make_box(&mut t, 1., 1., 1.).unwrap();
    let points = [Point3::new(1e200, 0.5, 0.5), Point3::new(1., 0.5, 0.5)];
    let n = solid_boundary_normals(&t, &points, s).unwrap();
    assert!(n[0].is_none());
    normal(n[1], Vec3::new(1., 0., 0.));
}

#[test]
fn shallow_frustum_rim_uses_stored_edge_precision() {
    let mut t = Topology::new();
    let s = make_cone(&mut t, 2.3, 2.300_000_2, 4.5).unwrap();
    let points = [Point3::new(2.3, 0., 0.), Point3::new(0., 2.300_000_2, 4.5)];
    assert_eq!(solid_boundary_normals(&t, &points, s).unwrap(), [None; 2]);
    assert_eq!(
        nearest_boundary_curvatures(&t, &points, s).unwrap(),
        [None; 2]
    );
}

/// A million out, a gap from the side wall is read as a length, not as
/// whatever the coordinates can represent: `1e-15` and half the default
/// linear tolerance from the side are on the crease, twice the tolerance
/// is on the top face.
#[test]
fn axis_plane_keeps_a_representable_gap_by_the_upper_wall() {
    let band = Tolerance::new().linear;
    let mut t = Topology::new();
    let s = make_box(&mut t, 1., 1., 1.).unwrap();
    transform_solid(&mut t, s, &Mat4::translation(0., 0., 999_999.)).unwrap();
    let points = [
        Point3::new(1.0 - 1e-15, 0.5, 1e6),
        Point3::new(1., 0.5, 1e6),
        Point3::new(1.0 - 0.5 * band, 0.5, 1e6),
        Point3::new(1.0 - 2.0 * band, 0.5, 1e6),
    ];
    let n = solid_boundary_normals(&t, &points, s).unwrap();
    assert_eq!(&n[..3], &[None; 3]);
    normal(n[3], Vec3::new(0., 0., 1.));
    assert_eq!(
        nearest_boundary_curvatures(&t, &points, s).unwrap(),
        [None, None, None, Some([0.; 2])]
    );
}

/// The crease band on curved edges: a cylinder's top rim (plane against
/// cylinder) and the circle where a coaxial bore cuts a rounded rim's torus
/// band (cylinder against torus) each read as a crease within half the default
/// linear tolerance and give the face's normal at twice it. The torus band
/// meets the cylinder's wall smoothly, so points that close to that seam
/// keep the wall's normal.
#[test]
fn crease_band_on_curved_edges() {
    let band = Tolerance::new().linear;
    let up = Vec3::new(0.0, 0.0, 1.0);
    let out = Vec3::new(1.0, 0.0, 0.0);

    // Plane against cylinder: the top rim at z = 2, radius 1.
    let mut t = Topology::new();
    let cyl = make_cylinder(&mut t, 1.0, 2.0).unwrap();
    let points = [
        Point3::new(1.0 - 0.5 * band, 0.0, 2.0),
        Point3::new(1.0 - 2.0 * band, 0.0, 2.0),
        Point3::new(1.0, 0.0, 2.0 - 0.5 * band),
        Point3::new(1.0, 0.0, 2.0 - 2.0 * band),
    ];
    let n = solid_boundary_normals(&t, &points, cyl).unwrap();
    assert!(n[0].is_none() && n[2].is_none(), "{n:?}");
    normal(n[1], up);
    normal(n[3], out);

    // Smooth: the top rim rounded R0.25 meets the wall tangentially along
    // z = 1.75; the band reads no crease there.
    let mut t = Topology::new();
    let cyl = make_cylinder(&mut t, 1.0, 2.0).unwrap();
    let rim = solid_edges(&t, cyl)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let e = t.edge(id).unwrap();
            t.vertex(e.start()).unwrap().point().z() == 2.0
                && matches!(e.curve(), EdgeCurve::Circle(_))
        })
        .unwrap();
    let rounded = crate::blend_ops::fillet_v2(&mut t, cyl, &[rim], 0.25)
        .unwrap()
        .solid;
    let points = [
        Point3::new(1.0, 0.0, 1.75 - 0.5 * band),
        Point3::new(1.0, 0.0, 1.75),
    ];
    let n = solid_boundary_normals(&t, &points, rounded).unwrap();
    normal(n[0], out);
    normal(n[1], out);

    // Cylinder against torus: the rounded cylinder bored through by a
    // coaxial cylinder of radius 0.9, which cuts the torus band (ring 0.75
    // at z = 1.75, tube 0.25) along the circle r = 0.9, z = 1.95. The tube
    // normal there is (0.6, 0.8) in (r, z) and the bore's points at the
    // axis.
    let bore = make_cylinder(&mut t, 0.9, 4.0).unwrap();
    transform_solid(&mut t, bore, &Mat4::translation(0.0, 0.0, -1.0)).unwrap();
    let bored = boolean(&mut t, BooleanOp::Cut, rounded, bore).unwrap();
    // A point on the tube `s` along it from the crease, away from the bore.
    let phi = 0.8f64.atan2(0.6);
    let on_tube = |s: f64| {
        let a = phi - s / 0.25;
        (
            Point3::new(0.75 + 0.25 * a.cos(), 0.0, 1.75 + 0.25 * a.sin()),
            Vec3::new(a.cos(), 0.0, a.sin()),
        )
    };
    let (near, _) = on_tube(0.5 * band);
    let (far, far_normal) = on_tube(2.0 * band);
    let points = [
        Point3::new(0.9, 0.0, 1.95 - 0.5 * band),
        Point3::new(0.9, 0.0, 1.95 - 2.0 * band),
        near,
        far,
    ];
    let n = solid_boundary_normals(&t, &points, bored).unwrap();
    assert!(n[0].is_none() && n[2].is_none(), "{n:?}");
    normal(n[1], Vec3::new(-1.0, 0.0, 0.0));
    normal(n[3], far_normal);
}

// The top round is larger than the four upright rounds. At z = 8 - 2.1
// the straight walls meet their bands tangentially, and four small planar
// ledges close the corners in that very same plane.
#[test]
fn remote_corner_ledges_do_not_mask_wall_contacts() {
    use crate::blend_ops::fillet_cascade;

    let mut t = Topology::new();
    let blank = make_box(&mut t, 12., 10., 8.).unwrap();
    // Build the larger top round first, then trim its support with
    // the four upright rounds. This order retains real planar ledges.
    // Rounding the top last now smooths those ledges away.
    let top: Vec<_> = solid_edges(&t, blank)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let e = t.edge(id).unwrap();
            matches!(e.curve(), EdgeCurve::Line)
                && [e.start(), e.end()]
                    .iter()
                    .all(|&v| t.vertex(v).unwrap().point().z() == 8.)
        })
        .collect();
    let r = 2.1;
    let z = 8. - r;
    let base = fillet_cascade(&mut t, blank, &top, r).unwrap().solid;
    let upright: Vec<_> = solid_edges(&t, base)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let e = t.edge(id).unwrap();
            matches!(e.curve(), EdgeCurve::Line)
                && t.vertex(e.start()).unwrap().point().z()
                    != t.vertex(e.end()).unwrap().point().z()
        })
        .collect();
    assert_eq!(upright.len(), 4);
    let s = fillet_cascade(&mut t, base, &upright, 0.7).unwrap().solid;

    // At x = 12 the in-plane ray grazes the ends of the remote ledge
    // arcs. That unresolved reading used to abort the entire batch.
    let walls = [
        Point3::new(0., 5., z),
        Point3::new(12., 5., z),
        Point3::new(6., 0., z),
        Point3::new(6., 10., z),
    ];
    let n = solid_boundary_normals(&t, &walls, s).unwrap();
    normal(n[0], Vec3::new(-1., 0., 0.));
    normal(n[1], Vec3::new(1., 0., 0.));
    normal(n[2], Vec3::new(0., -1., 0.));
    normal(n[3], Vec3::new(0., 1., 0.));

    // The ledge itself must still participate. On x = y the sphere's
    // equator meets the ledge at x = r - r / sqrt(2), a genuine crease.
    let a = r - r / std::f64::consts::SQRT_2;
    let corner = [Point3::new(0.45, 0.45, z), Point3::new(a, a, z)];
    let n = solid_boundary_normals(&t, &corner, s).unwrap();
    normal(n[0], Vec3::new(0., 0., 1.));
    assert_eq!(n[1], None);
    assert_eq!(
        nearest_boundary_curvatures(&t, &corner, s).unwrap(),
        [Some([0.; 2]), None]
    );
}

#[test]
fn reordered_round_has_no_planar_ledge_under_its_smooth_turn() {
    use crate::blend_ops::fillet_cascade;

    let mut t = Topology::new();
    let blank = make_box(&mut t, 12., 10., 8.).unwrap();
    let upright: Vec<_> = solid_edges(&t, blank)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let e = t.edge(id).unwrap();
            t.vertex(e.start()).unwrap().point().z() != t.vertex(e.end()).unwrap().point().z()
        })
        .collect();
    let base = fillet_cascade(&mut t, blank, &upright, 0.7).unwrap().solid;
    let top: Vec<_> = solid_edges(&t, base)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let e = t.edge(id).unwrap();
            matches!(e.curve(), EdgeCurve::Line)
                && [e.start(), e.end()]
                    .iter()
                    .all(|&v| t.vertex(v).unwrap().point().z() == 8.)
        })
        .collect();
    let r = 2.1;
    let z = 8. - r;
    let s = fillet_cascade(&mut t, base, &top, r).unwrap().solid;

    let walls = [
        Point3::new(0., 5., z),
        Point3::new(12., 5., z),
        Point3::new(6., 0., z),
        Point3::new(6., 10., z),
    ];
    let n = solid_boundary_normals(&t, &walls, s).unwrap();
    normal(n[0], Vec3::new(-1., 0., 0.));
    normal(n[1], Vec3::new(1., 0., 0.));
    normal(n[2], Vec3::new(0., -1., 0.));
    normal(n[3], Vec3::new(0., 1., 0.));

    // At this station the new turn reaches the 0.7-radius upright,
    // with no shelf or crease inside the material.
    let a = r - r / std::f64::consts::SQRT_2;
    let corner = [Point3::new(0.45, 0.45, z), Point3::new(a, a, z)];
    assert_eq!(
        solid_boundary_normals(&t, &corner, s).unwrap(),
        [None, None]
    );
}

#[test]
fn remote_arc_before_the_nearest_plane() {
    use remus_math::curves::Circle3D;
    use remus_topology::edge::Edge;
    use remus_topology::face::Face;
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    // Split the bottom of a box into a half disk and its complement.
    // The top point projects onto the extension of the disk's diameter.
    let mut t = Topology::new();
    let s = make_box(&mut t, 32., 32., 19.5).unwrap();
    let mut faces = solid_faces(&t, s).unwrap();
    let z = Vec3::new(0., 0., 1.);
    let bottom = faces.remove(
        faces
            .iter()
            .position(|&id| t.face(id).unwrap().effective_plane_normal() == Some(-z))
            .unwrap(),
    );
    let top = faces.remove(
        faces
            .iter()
            .position(|&id| t.face(id).unwrap().effective_plane_normal() == Some(z))
            .unwrap(),
    );
    let floor = t.face(bottom).unwrap().clone();
    let center = Point3::new(16., 16., 0.);
    let c = Circle3D::new(center, -z, 1.).unwrap();
    let p = center + c.u_axis() * 3. + z * 19.5;
    let a = t.add_vertex(Vertex::new(center + c.u_axis(), 1e-7));
    let b = t.add_vertex(Vertex::new(center - c.u_axis(), 1e-7));
    let mut arc = Edge::new(a, b, EdgeCurve::Circle(c));
    arc.set_trim(Some((0., std::f64::consts::PI)));
    let rim = t.add_edge(arc);
    let chord = t.add_edge(Edge::new(b, a, EdgeCurve::Line));
    let wire = |forward| {
        Wire::new(
            vec![
                OrientedEdge::new(rim, forward),
                OrientedEdge::new(chord, forward),
            ],
            true,
        )
        .unwrap()
    };
    let inside = t.add_wire(wire(true));
    let outside = t.add_wire(wire(false));
    let disk = t.add_face(Face::new(inside, vec![], floor.surface().clone()));
    let mut surround = Face::new(floor.outer_wire(), vec![outside], floor.surface().clone());
    surround.set_reversed(floor.is_reversed());
    faces.push(t.add_face(surround));
    faces.insert(0, top);
    faces.insert(0, disk);
    let shell = t.add_shell(Shell::new(faces).unwrap());
    let split = t.add_solid(Solid::new(shell, vec![]));
    let patches = prepare(&t, split).unwrap();
    assert_eq!(patches[0].id, disk);
    assert!(matches!(
        patches[0].project(&t, p),
        Err(OperationsError::Check(
            remus_check::CheckError::DistanceFailed(_)
        ))
    ));
    for _ in 0..2 {
        assert_eq!(
            nearest_boundary_curvatures(&t, &[p], split).unwrap(),
            [Some([0.; 2])]
        );
        t.shell_mut(shell).unwrap().faces_mut().swap(0, 1);
    }

    // After rotation, the disk's box overlaps the search range but
    // its supporting plane is ten units away. The top wins at 9.5.
    let turn = Mat4::rotation_x(std::f64::consts::FRAC_PI_4);
    transform_solid(&mut t, split, &turn).unwrap();
    let q = turn.mul_point(p - z * 9.5);
    let patches = prepare(&t, split).unwrap();
    assert!(
        patches[0]
            .plane_bounds
            .unwrap()
            .expanded(9.5)
            .contains_point(q)
    );
    assert!(matches!(
        patches[0].project(&t, q),
        Err(OperationsError::Check(
            remus_check::CheckError::DistanceFailed(_)
        ))
    ));
    for _ in 0..2 {
        assert_eq!(
            nearest_boundary_curvatures(&t, &[q], split).unwrap(),
            [Some([0.; 2])]
        );
        t.shell_mut(shell).unwrap().faces_mut().swap(0, 1);
    }
}
