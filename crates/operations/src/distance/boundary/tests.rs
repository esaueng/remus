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

        // The re-projection itself: on the axis of a bore, level with the
        // top, the top and the wall are both a radius away, each foot on the
        // rim at a longitude of its own. Projecting the point's nearest foot
        // onto the other face finds it there too, so the two feet are one
        // point of the rim and read as its crease. The rim is a radius away,
        // far outside its band, so only the re-projection reads it; without
        // it the two feet are separate minima and the batch is refused.
        // (Curvatures have no distance cutoff, so they reach the rim.)
        let mut t = Topology::new();
        let blank = make_box(&mut t, 10.0, 10.0, 6.0).unwrap();
        let tool = make_cylinder(&mut t, 2.0, 8.0).unwrap();
        transform_solid(&mut t, tool, &Mat4::translation(5.0, 5.0, -1.0)).unwrap();
        let s = boolean(&mut t, BooleanOp::Cut, blank, tool).unwrap();
        transform_solid(&mut t, s, &pose).unwrap();
        let axis = [pose.mul_point(Point3::new(5.0, 5.0, 6.0))];
        assert_eq!(
            nearest_boundary_curvatures(&t, &axis, s).unwrap(),
            [None],
            "{base} {angle}"
        );
    }
}

/// Tied feet on the two faces of a sharp edge, the point inside the band:
/// on the bisector inside a box's convex edge and corner, and outside an
/// L-prism's concave edge. Each reads as the crease, beside a clean point in
/// the same batch. The same ties outside the band, and the middle of a wall
/// thinner than two bands (whose faces no edge near the point joins), are
/// still refused.
#[test]
fn crease_band_reads_tied_feet_at_sharp_edges() {
    let band = Tolerance::new().linear;
    let mut t = Topology::new();
    let cube = make_box(&mut t, 1.0, 1.0, 1.0).unwrap();
    for d in [5e-8, 2e-8] {
        let p = [
            Point3::new(1.0 - d, 0.5, 1.0 - d),
            Point3::new(0.5, 0.5, 1.0),
            Point3::new(1.0 - d, 1.0 - d, 1.0 - d),
        ];
        let n = solid_boundary_normals(&t, &p, cube).unwrap();
        assert!(n[0].is_none() && n[2].is_none(), "{d}: {n:?}");
        normal(n[1], Vec3::new(0.0, 0.0, 1.0));
        assert_eq!(
            nearest_boundary_curvatures(&t, &p, cube).unwrap(),
            [None, Some([0.0; 2]), None]
        );
    }
    // Twice the band in from the edge: the tie is no crease.
    let off = [Point3::new(1.0 - 2.0 * band, 0.5, 1.0 - 2.0 * band)];
    assert!(solid_boundary_normals(&t, &off, cube).is_err());

    // The concave edge of an L-prism, seen from outside.
    let profile = [
        (0.0, 0.0),
        (2.0, 0.0),
        (2.0, 1.0),
        (1.0, 1.0),
        (1.0, 2.0),
        (0.0, 2.0),
    ];
    let l = prism(&mut t, &profile, 1.0);
    let p = [
        Point3::new(1.0 + 5e-8, 1.0 + 5e-8, 0.5),
        Point3::new(1.5, 1.0, 0.5),
    ];
    let n = solid_boundary_normals(&t, &p, l).unwrap();
    assert!(n[0].is_none(), "{n:?}");
    normal(n[1], Vec3::new(0.0, 1.0, 0.0));
    let off = [Point3::new(1.0 + 2.0 * band, 1.0 + 2.0 * band, 0.5)];
    assert!(solid_boundary_normals(&t, &off, l).is_err());

    // The middle of a wall 1.5e-7 thick, far from its edges.
    let wall = make_box(&mut t, 1.0, 1.0, 1.5e-7).unwrap();
    let p = [Point3::new(0.5, 0.5, 0.75e-7)];
    assert!(solid_boundary_normals(&t, &p, wall).is_err());
}

/// The band along an edge is its effective tolerance (RFC 0004): an edge
/// storing no tolerance is the tube of its larger vertex tolerance, and an
/// edge storing its own keeps it, however loose its vertices.
#[test]
fn crease_band_follows_each_edge_s_effective_tolerance() {
    let mut t = Topology::new();
    let s = make_box(&mut t, 4.0, 4.0, 4.0).unwrap();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let corner = solid_edges(&t, s)
        .unwrap()
        .into_iter()
        .flat_map(|e| {
            let e = t.edge(e).unwrap();
            [e.start(), e.end()]
        })
        .find(|&v| t.vertex(v).unwrap().point() == origin)
        .unwrap();
    t.vertex_mut(corner).unwrap().set_tolerance(1e-3).unwrap();
    let x_edge = solid_edges(&t, s)
        .unwrap()
        .into_iter()
        .find(|&e| {
            let e = t.edge(e).unwrap();
            let (a, b) = (
                t.vertex(e.start()).unwrap().point(),
                t.vertex(e.end()).unwrap().point(),
            );
            a.y() == 0.0 && a.z() == 0.0 && b.y() == 0.0 && b.z() == 0.0
        })
        .unwrap();
    assert!(t.edge(x_edge).unwrap().tolerance().is_none());
    // On the y = 0 face above the x-axis edge at its middle, 2 from the
    // loose corner: the edge stores no tolerance, so its band is the
    // corner's 1e-3 along the whole of it.
    let p = [
        Point3::new(2.0, 0.0, 5e-4),
        Point3::new(2.0, 0.0, 2e-3),
        Point3::new(5e-4, 0.0, 5e-4),
    ];
    let n = solid_boundary_normals(&t, &p, s).unwrap();
    assert!(n[0].is_none() && n[2].is_none(), "{n:?}");
    normal(n[1], Vec3::new(0.0, -1.0, 0.0));

    // The same edge storing its own 1e-7 keeps it beside the same corner;
    // the corner's own ball still reads as the crease.
    t.edge_mut(x_edge)
        .unwrap()
        .set_tolerance(Some(1e-7))
        .unwrap();
    let n = solid_boundary_normals(&t, &p, s).unwrap();
    normal(n[0], Vec3::new(0.0, -1.0, 0.0));
    normal(n[1], Vec3::new(0.0, -1.0, 0.0));
    assert!(n[2].is_none(), "{n:?}");
}

/// A body sewn from six loose quads, its top 3e-6 above the sides' tops:
/// sewing closes the gap and records it in the merged vertices' tolerance,
/// leaving the edges with none of their own, so each top edge's band is
/// that tube. Points inside it read as the crease, a tie on its bisector
/// included; points well past it read their faces' normals.
#[test]
fn crease_band_holds_a_sewn_gap() {
    type Quad = ([(f64, f64, f64); 4], Vec3, f64);
    let mut t = Topology::new();
    let lift = 3e-6;
    let top = 1.0 + lift;
    let corners: [Quad; 6] = [
        (
            [(0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.)],
            Vec3::new(0., 0., -1.),
            0.,
        ),
        (
            [(0., 0., top), (1., 0., top), (1., 1., top), (0., 1., top)],
            Vec3::new(0., 0., 1.),
            top,
        ),
        (
            [(0., 0., 0.), (1., 0., 0.), (1., 0., 1.), (0., 0., 1.)],
            Vec3::new(0., -1., 0.),
            0.,
        ),
        (
            [(0., 1., 0.), (1., 1., 0.), (1., 1., 1.), (0., 1., 1.)],
            Vec3::new(0., 1., 0.),
            1.,
        ),
        (
            [(0., 0., 0.), (0., 1., 0.), (0., 1., 1.), (0., 0., 1.)],
            Vec3::new(-1., 0., 0.),
            0.,
        ),
        (
            [(1., 0., 0.), (1., 1., 0.), (1., 1., 1.), (1., 0., 1.)],
            Vec3::new(1., 0., 0.),
            1.,
        ),
    ];
    let faces: Vec<FaceId> = corners
        .iter()
        .map(|(quad, normal, d)| {
            use remus_topology::edge::Edge;
            use remus_topology::vertex::Vertex;
            use remus_topology::wire::{OrientedEdge, Wire};
            let v: Vec<_> = quad
                .iter()
                .map(|&(x, y, z)| t.add_vertex(Vertex::new(Point3::new(x, y, z), 1e-7)))
                .collect();
            let e: Vec<_> = (0..4)
                .map(|i| t.add_edge(Edge::new(v[i], v[(i + 1) % 4], EdgeCurve::Line)))
                .collect();
            let wire = Wire::new(
                e.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
                true,
            )
            .unwrap();
            let wire = t.add_wire(wire);
            t.add_face(remus_topology::face::Face::new(
                wire,
                vec![],
                FaceSurface::Plane {
                    normal: *normal,
                    d: *d,
                },
            ))
        })
        .collect();
    let s = crate::sew::sew_faces(&mut t, &faces, 1e-5).unwrap();
    let p = [
        // The re-check's point: 5e-7 in from the front face and 3.5e-6
        // under the top, inside the sewn tube.
        Point3::new(0.5, 5e-7, 1.0 - 5e-7),
        // A tie: 1e-6 from both the front face and the top.
        Point3::new(0.5, 1e-6, top - 1e-6),
        // Well past the tube on either face.
        Point3::new(0.5, 1e-4, top),
        Point3::new(0.5, 0.0, 1.0 - 1e-4),
    ];
    let n = solid_boundary_normals(&t, &p, s).unwrap();
    assert!(n[0].is_none() && n[1].is_none(), "{n:?}");
    normal(n[2], Vec3::new(0.0, 0.0, 1.0));
    normal(n[3], Vec3::new(0.0, -1.0, 0.0));
}

/// The crease band projects only onto edges whose boxes, grown by twice the
/// band, hold the point: on a plate with 25 holes, points clear of every
/// edge project onto none, a point beside one rim onto at most that rim and
/// its neighbours' boxes, and the answers match an unfiltered reading.
#[test]
fn crease_band_projects_only_onto_edges_within_reach() {
    let band = Tolerance::new().linear;
    let mut t = Topology::new();
    let mut plate = make_box(&mut t, 10.0, 10.0, 1.0).unwrap();
    for i in 0..5 {
        for j in 0..5 {
            let hole = make_cylinder(&mut t, 0.5, 3.0).unwrap();
            let (x, y) = (1.0 + 2.0 * f64::from(i), 1.0 + 2.0 * f64::from(j));
            transform_solid(&mut t, hole, &Mat4::translation(x, y, -1.0)).unwrap();
            plate = boolean(&mut t, BooleanOp::Cut, plate, hole).unwrap();
        }
    }
    // Clear of every edge: between the holes on the top face.
    let clear: Vec<Point3> = (0..4)
        .flat_map(|i| (0..4).map(move |j| (i, j)))
        .map(|(i, j)| Point3::new(2.0 + 2.0 * f64::from(i), 2.0 + 2.0 * f64::from(j), 1.0))
        .collect();
    let before = band_projections();
    let n = solid_boundary_normals(&t, &clear, plate).unwrap();
    assert_eq!(band_projections() - before, 0);
    for n in n {
        normal(n, Vec3::new(0.0, 0.0, 1.0));
    }
    // Beside the rim of the hole at (1, 1): half and twice the band out.
    let rim = [
        Point3::new(1.5 + 0.5 * band, 1.0, 1.0),
        Point3::new(1.5 + 2.0 * band, 1.0, 1.0),
    ];
    let before = band_projections();
    let n = solid_boundary_normals(&t, &rim, plate).unwrap();
    let used = band_projections() - before;
    assert!(used <= 4, "{used}");
    assert!(n[0].is_none(), "{n:?}");
    normal(n[1], Vec3::new(0.0, 0.0, 1.0));

    // The filter never drops an edge that counts: points about every rim,
    // the plate's outline and corners, half and twice the band off, read
    // alike with the filter off, which projects onto every edge.
    let mut probes = Vec::new();
    for i in 0..5 {
        for j in 0..5 {
            let (x, y) = (1.0 + 2.0 * f64::from(i), 1.0 + 2.0 * f64::from(j));
            for k in 0..8 {
                let a = f64::from(k) * std::f64::consts::FRAC_PI_4 + 0.1;
                for r in [0.5 + 0.5 * band, 0.5 + 2.0 * band] {
                    probes.push(Point3::new(x + r * a.cos(), y + r * a.sin(), 1.0));
                }
            }
        }
    }
    for d in [0.5 * band, 2.0 * band] {
        probes.push(Point3::new(d, 5.0, 1.0));
        probes.push(Point3::new(10.0 - d, 0.3, 1.0));
        probes.push(Point3::new(d, 0.5 * d, 1.0));
    }
    let filtered = solid_boundary_normals(&t, &probes, plate).unwrap();
    BAND_PREFILTER.with(|on| on.set(false));
    let before = band_projections();
    let unfiltered = solid_boundary_normals(&t, &probes, plate);
    let all = band_projections() - before;
    BAND_PREFILTER.with(|on| on.set(true));
    assert_eq!(filtered, unfiltered.unwrap());
    assert!(filtered.iter().any(Option::is_none) && filtered.iter().any(Option::is_some));
    // Unfiltered, a top-face point projects onto all 29 of its edges.
    assert!(all >= 29 * 200, "{all}");
}

/// A prism over `profile` in `z = 0`, `h` tall.
fn prism(t: &mut Topology, profile: &[(f64, f64)], h: f64) -> SolidId {
    let pts: Vec<Point3> = profile
        .iter()
        .map(|&(x, y)| Point3::new(x, y, 0.0))
        .collect();
    let wire = remus_topology::builder::make_polygon_wire(t, &pts, 1e-7).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let face = t.add_face(remus_topology::face::Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: up, d: 0.0 },
    ));
    crate::extrude::extrude(t, face, up, h).unwrap()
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
    let body = BodyShells::of_solid(split);
    assert_eq!(patches[0].id, disk);
    assert!(matches!(
        patches[0].project(&t, &body, p),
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
        patches[0].project(&t, &body, q),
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

/// The crease band's edge boxes come from the stored trim alone. An edge
/// with no stored trim has no box (it is always projected); a trim stored
/// descending, past a period or across the seam is boxed over every point
/// the edge covers.
#[test]
fn crease_band_boxes_edges_by_their_stored_trim() {
    use remus_math::curves::Circle3D;
    use remus_topology::edge::Edge;
    use remus_topology::vertex::Vertex;
    use std::f64::consts::TAU;
    let mut t = Topology::new();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let c = Circle3D::new(Point3::new(1.0, 2.0, 3.0), z, 2.0).unwrap();
    let edge = |t: &mut Topology, trim: Option<(f64, f64)>| {
        let (t0, t1) = trim.unwrap_or((0.0, TAU));
        let a = t.add_vertex(Vertex::new(c.evaluate(t0), 1e-7));
        let b = t.add_vertex(Vertex::new(c.evaluate(t1), 1e-7));
        let mut e = Edge::new(a, b, EdgeCurve::Circle(c.clone()));
        e.set_trim(trim);
        t.add_edge(e)
    };
    // No stored trim: no box, however the end points would read.
    let bare = edge(&mut t, None);
    assert!(edge_box(&t, bare).unwrap().is_none());
    // A primitive's untrimmed rim is no box either.
    let cyl = make_cylinder(&mut t, 1.0, 2.0).unwrap();
    let rim = solid_edges(&t, cyl)
        .unwrap()
        .into_iter()
        .find(|&e| matches!(t.edge(e).unwrap().curve(), EdgeCurve::Circle(_)))
        .unwrap();
    if t.edge(rim).unwrap().trim().is_none() {
        assert!(edge_box(&t, rim).unwrap().is_none());
    }
    for trim in [
        (1.0, 2.5),
        (2.5, 1.0),
        (5.0, 5.0 + TAU),
        (5.0 + TAU, 5.0),
        (5.0, 8.0),
        (8.0, 5.0),
        (-0.5, 0.5),
    ] {
        let id = edge(&mut t, Some(trim));
        let aabb = edge_box(&t, id).unwrap().unwrap();
        let (lo, hi) = (trim.0.min(trim.1), trim.0.max(trim.1));
        for k in 0..=256 {
            let q = c.evaluate(lo + (hi - lo) * f64::from(k) / 256.0);
            assert!(aabb.expanded(1e-12).contains_point(q), "{trim:?}: {q:?}");
        }
    }
}

/// The crease band's one refusal is narrow: a sharp edge whose grown box
/// holds the point, whose nearest point cannot be bounded and whose band
/// the direct test cannot settle. A point clear of the edge still answers,
/// and an edge that is G1 is never measured at all.
#[test]
fn crease_band_refuses_only_beside_a_sharp_edge_it_cannot_bound() {
    let band = Tolerance::new().linear;
    let up = Vec3::new(0.0, 0.0, 1.0);
    let mut t = Topology::new();
    let solid = make_box(&mut t, 2.0, 2.0, 2.0).unwrap();
    // The top front edge, along x at y = 0, z = 2.
    let edge = solid_edges(&t, solid)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let e = t.edge(id).unwrap();
            [e.start(), e.end()].iter().all(|&v| {
                let q = t.vertex(v).unwrap().point();
                q.y() == 0.0 && q.z() == 2.0
            })
        })
        .unwrap();
    let near = Point3::new(1.0, 0.5 * band, 2.0);
    // Three bands off, the edge's box grown by two bands misses it.
    let beside = Point3::new(1.0, 3.0 * band, 2.0);
    let clear = Point3::new(1.0, 1.0, 2.0);
    let set = |forced| BAND_UNBOUNDED.with(|f| f.set(forced));
    set((Some(edge), true));
    let refused = solid_boundary_normals(&t, &[near], solid);
    let refused_curvature = nearest_boundary_curvatures(&t, &[near], solid);
    let answered = solid_boundary_normals(&t, &[beside, clear], solid);
    // A line's band is not read directly: the nearest point stands alone.
    set((Some(edge), false));
    let line = solid_boundary_normals(&t, &[near], solid);
    set((None, false));
    for err in [
        refused.unwrap_err(),
        refused_curvature.unwrap_err(),
        line.unwrap_err(),
    ] {
        assert!(err.to_string().contains("crease band"), "{err}");
    }
    let answered = answered.unwrap();
    normal(answered[0], up);
    normal(answered[1], up);
    assert_eq!(solid_boundary_normals(&t, &[near], solid).unwrap(), [None]);

    // Within the band of the top's two edges at the corner (0, 0, 2) but
    // outside the corner's ball: either edge unsettled, the other still
    // reads the crease, whichever comes first.
    let corner = Point3::new(0.8 * band, 0.8 * band, 2.0);
    let side = solid_edges(&t, solid)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let e = t.edge(id).unwrap();
            [e.start(), e.end()].iter().all(|&v| {
                let q = t.vertex(v).unwrap().point();
                q.x() == 0.0 && q.z() == 2.0
            })
        })
        .unwrap();
    for forced in [edge, side] {
        set((Some(forced), true));
        let read = solid_boundary_normals(&t, &[corner], solid);
        set((None, false));
        assert_eq!(read.unwrap(), [None], "{forced:?}");
    }
    // Feet tied on the top and front, inside the edge: only the forced edge
    // could join them, so the tie refuses.
    let a = 0.3 * band;
    let tied = Point3::new(1.0, a, 2.0 - a);
    assert_eq!(solid_boundary_normals(&t, &[tied], solid).unwrap(), [None]);
    set((Some(edge), true));
    let read = solid_boundary_normals(&t, &[tied], solid);
    set((None, false));
    let err = read.unwrap_err().to_string();
    assert!(err.contains("crease band"), "{err}");

    // At a three-way tie the other two edges still join all three faces.
    // Adding the opposite face cannot yield a connected set, even if the
    // unsettled edge holds. Neither decision depends on that edge.
    let mut faces: Vec<_> = solid_faces(&t, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| {
            let ids = face_edges(&t, f).unwrap();
            ids.contains(&edge) || ids.contains(&side)
        })
        .collect();
    assert_eq!(faces.len(), 3);
    let triple = Point3::new(0.6 * band, 0.6 * band, 2.0 - 0.6 * band);
    let mut edges = CreaseEdges::default();
    set((Some(edge), true));
    let connected = edges.joined_by_creases(&t, solid, &faces, triple, 0.0);
    faces.push(
        solid_faces(&t, solid)
            .unwrap()
            .into_iter()
            .find(|f| !faces.contains(f))
            .unwrap(),
    );
    let separate = edges.joined_by_creases(&t, solid, &faces, triple, 0.0);
    set((None, false));
    assert!(connected.unwrap());
    assert!(!separate.unwrap());

    // A smooth edge: the box's top front edge rounded R0.25, whose band meets
    // the top tangentially along y = 0.25. Forced unbounded, it is never
    // measured, so points beside it keep the top's normal.
    let mut t = Topology::new();
    let solid = make_box(&mut t, 2.0, 2.0, 2.0).unwrap();
    let sharp = solid_edges(&t, solid)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let e = t.edge(id).unwrap();
            [e.start(), e.end()].iter().all(|&v| {
                let q = t.vertex(v).unwrap().point();
                q.y() == 0.0 && q.z() == 2.0
            })
        })
        .unwrap();
    let rounded = crate::blend_ops::fillet_v2(&mut t, solid, &[sharp], 0.25)
        .unwrap()
        .solid;
    let joins: Vec<EdgeId> = solid_edges(&t, rounded)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let e = t.edge(id).unwrap();
            [e.start(), e.end()].iter().all(|&v| {
                let q = t.vertex(v).unwrap().point();
                (q.y() - 0.25).abs() < 1e-9 && (q.z() - 2.0).abs() < 1e-9
            })
        })
        .collect();
    assert_eq!(joins.len(), 1, "{joins:?}");
    let points = [
        Point3::new(1.0, 0.25 + 0.5 * band, 2.0),
        Point3::new(1.0, 0.25 - 0.5 * band, 2.0),
    ];
    set((Some(joins[0]), true));
    let smooth = solid_boundary_normals(&t, &points, rounded);
    set((None, false));
    // Beside the band's side the foot is on the band, 2e-7 rad round.
    for n in smooth.unwrap() {
        let n = n.unwrap();
        assert!((n - up).length() < 1e-6, "{n:?}");
    }
}
