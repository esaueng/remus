// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Regression: a solid's bounding box must bound the faces, not the surfaces
//! those faces are cut from.
//!
//! `solid_bounding_box` expanded spherical and toroidal faces to their whole
//! analytic surface. That is right for a primitive sphere or a whole torus —
//! their boundary is a seam that bounds nothing, so the surface *is* the face —
//! but wrong for the trimmed blends an imported part is full of. A 1.2 MB CATIA
//! import (72 toroidal faces) reported a box roughly twice the part's true
//! extent in two axes, both hitting the same value: the untrimmed radius of one
//! big ring. Anything that frames a camera or culls by bounds then works from a
//! box the model rattles around inside — OpenZCAD's Fit View shrank the part
//! into a corner of the viewport.
//!
//! The same held for NURBS faces, whose grid spanned the surface's whole knot
//! domain (the part carries 65 B-spline surfaces alongside its tori).
//!
//! The reproductions are synthetic on purpose (the reporting part is
//! proprietary): a 14° revolve of a small circle 200 mm off the axis, and a
//! patch cut from the corner of a tall domed sheet. Each is a sliver of a much
//! larger surface, so an untrimmed expansion overshoots by more than an order
//! of magnitude — the same failure as the customer part, in shapes small enough
//! to state exactly.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::aabb::Aabb3;
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::{CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::heal::unify_faces;
use remus_operations::measure;
use remus_operations::primitives;
use remus_operations::revolve::revolve;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::builder::{make_circle_edge, make_face_from_wire, make_polygon_wire};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const TOL: f64 = 1e-7;
/// The box is analytically exact for these shapes; this only absorbs the
/// arithmetic.
const EPS: f64 = 1e-6;

/// Revolve a circle of radius `minor`, centred `major` from the axis, through
/// `sweep` about Z. A partial sweep yields one trimmed toroidal band closed by
/// two planar disc caps; a full sweep yields one doubly-periodic torus face.
fn revolved_ring(topo: &mut Topology, major: f64, minor: f64, sweep: f64) -> SolidId {
    let profile = make_circle_edge(
        topo,
        Point3::new(major, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        minor,
        TOL,
    )
    .unwrap();
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(profile, true)], true).unwrap());
    let face = make_face_from_wire(topo, wire).unwrap();
    revolve(
        topo,
        face,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        sweep,
    )
    .unwrap()
}

#[track_caller]
fn assert_box(topo: &Topology, solid: SolidId, expect_min: [f64; 3], expect_max: [f64; 3]) {
    let bb = measure::solid_bounding_box(topo, solid).unwrap();
    let got_min = [bb.min.x(), bb.min.y(), bb.min.z()];
    let got_max = [bb.max.x(), bb.max.y(), bb.max.z()];
    for axis in 0..3 {
        assert!(
            (got_min[axis] - expect_min[axis]).abs() < EPS
                && (got_max[axis] - expect_max[axis]).abs() < EPS,
            "axis {axis}: got [{}, {}], want [{}, {}]",
            got_min[axis],
            got_max[axis],
            expect_min[axis],
            expect_max[axis]
        );
    }
}

/// The band swept by the profile circle, computed by hand.
///
/// Points are `(R + r·cos v)·(cos u, sin u, 0) + (0, 0, r·sin v)`, so the
/// distance from the axis runs over `[R − r, R + r]` and `z` over `[−r, r]`.
/// Over `u ∈ [0, sweep]` with `sweep < π/2`, `x` is largest at `u = 0` on the
/// outer wall and smallest at `u = sweep` on the inner one, while `y` runs from
/// 0 up to the outer wall at `u = sweep`.
fn swept_band_extent(major: f64, minor: f64, sweep: f64) -> ([f64; 3], [f64; 3]) {
    let (r_in, r_out) = (major - minor, major + minor);
    (
        [r_in * sweep.cos(), 0.0, -minor],
        [r_out, r_out * sweep.sin(), minor],
    )
}

#[test]
fn a_trimmed_torus_band_is_bounded_by_the_band_not_the_ring() {
    let (major, minor, sweep) = (200.0, 5.0, 0.25);
    let mut topo = Topology::new();
    let solid = revolved_ring(&mut topo, major, minor, sweep);

    let (want_min, want_max) = swept_band_extent(major, minor, sweep);
    assert_box(&topo, solid, want_min, want_max);

    // Guard the specific regression: the untrimmed ring reaches ±(R + r) in
    // both X and Y, which is what the old expansion reported. The band's own
    // Y extent is under a tenth of that and it never crosses y = 0 at all.
    let bb = measure::solid_bounding_box(&topo, solid).unwrap();
    assert!(
        bb.min.y() > -EPS,
        "band lies at y >= 0; got y_min {} (untrimmed ring would give {})",
        bb.min.y(),
        -(major + minor)
    );
    assert!(
        bb.max.y() < (major + minor) * 0.3,
        "band spans {sweep} rad of the ring; got y_max {}",
        bb.max.y()
    );
}

#[test]
fn a_torus_face_that_wraps_its_surface_still_gets_the_whole_ring() {
    // The complement of the case above: with no trim to find, the expansion
    // must still reach the full analytic extent. A whole torus's boundary is
    // a degenerate seam, so nothing about the face's own edges reveals how far
    // the surface runs.
    let (major, minor) = (200.0, 5.0);
    let rr = major + minor;

    let mut topo = Topology::new();
    let revolved = revolved_ring(&mut topo, major, minor, TAU);
    assert_box(&topo, revolved, [-rr, -rr, -minor], [rr, rr, minor]);

    let mut topo = Topology::new();
    let primitive = primitives::make_torus(&mut topo, 30.0, 7.0, 32).unwrap();
    assert_box(&topo, primitive, [-37.0, -37.0, -7.0], [37.0, 37.0, 7.0]);
}

#[test]
fn an_inner_trim_loop_cannot_shrink_a_wrapping_torus_face() {
    let (major, minor) = (10.0, 3.0);
    let mut topo = Topology::new();

    // Model the primitive torus's degenerate outer seam, then add a small
    // hole near u,v in [0.1, 0.3]. The occupied face is the complement of the
    // hole and therefore still reaches the opposite side at x = -(R + r).
    let seam_point = Point3::new(major + minor, 0.0, 0.0);
    let seam_vertex = topo.add_vertex(Vertex::new(seam_point, TOL));
    let seam_a = topo.add_edge(Edge::new(seam_vertex, seam_vertex, EdgeCurve::Line));
    let seam_b = topo.add_edge(Edge::new(seam_vertex, seam_vertex, EdgeCurve::Line));
    let outer = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(seam_a, true),
                OrientedEdge::new(seam_b, true),
                OrientedEdge::new(seam_a, false),
                OrientedEdge::new(seam_b, false),
            ],
            true,
        )
        .unwrap(),
    );

    let torus_point = |u: f64, v: f64| {
        let radial = major + minor * v.cos();
        Point3::new(radial * u.cos(), radial * u.sin(), minor * v.sin())
    };
    let hole_points = [
        torus_point(0.1, 0.1),
        torus_point(0.3, 0.1),
        torus_point(0.3, 0.3),
        torus_point(0.1, 0.3),
    ];
    let hole_vertices: Vec<_> = hole_points
        .iter()
        .map(|point| topo.add_vertex(Vertex::new(*point, TOL)))
        .collect();
    let hole_edges: Vec<_> = (0..hole_vertices.len())
        .map(|i| {
            topo.add_edge(Edge::new(
                hole_vertices[i],
                hole_vertices[(i + 1) % hole_vertices.len()],
                EdgeCurve::Line,
            ))
        })
        .collect();
    let hole = topo.add_wire(
        Wire::new(
            hole_edges
                .iter()
                .map(|&edge| OrientedEdge::new(edge, true))
                .collect(),
            true,
        )
        .unwrap(),
    );

    let surface = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), major, minor).unwrap();
    let face = topo.add_face(Face::new(outer, vec![hole], FaceSurface::Torus(surface)));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));

    assert_box(
        &topo,
        solid,
        [-(major + minor), -(major + minor), -minor],
        [major + minor, major + minor, minor],
    );
}

#[test]
fn a_whole_sphere_still_gets_its_whole_radius() {
    // A sphere's seam bounds nothing either, and a polar cap's only boundary
    // is one latitude circle — the pole beyond it has to come from the
    // surface. Trimming latitude is only safe once longitude is bounded.
    let mut topo = Topology::new();
    let solid = primitives::make_sphere(&mut topo, 11.0, 32).unwrap();
    assert_box(&topo, solid, [-11.0, -11.0, -11.0], [11.0, 11.0, 11.0]);
}

#[test]
fn a_quarter_ring_is_bounded_on_the_axis_it_does_not_reach() {
    // A quarter turn is wide enough to hold the outer wall's X maximum at
    // u = 0 and its Y maximum at u = π/2, but must still report nothing below
    // zero on either — the half of the ring it never sweeps.
    let (major, minor) = (120.0, 8.0);
    let sweep = std::f64::consts::FRAC_PI_2;
    let mut topo = Topology::new();
    let solid = revolved_ring(&mut topo, major, minor, sweep);

    let bb = measure::solid_bounding_box(&topo, solid).unwrap();
    assert!(
        bb.min.x() > -EPS && bb.min.y() > -EPS,
        "quarter ring stays in the +X+Y quadrant; got min ({}, {})",
        bb.min.x(),
        bb.min.y()
    );
    assert!(
        (bb.max.x() - (major + minor)).abs() < EPS && (bb.max.y() - (major + minor)).abs() < EPS,
        "quarter ring reaches the outer wall on both axes; got max ({}, {})",
        bb.max.x(),
        bb.max.y()
    );
}

// ---------------------------------------------------------------------------
// NURBS faces
// ---------------------------------------------------------------------------

/// A bi-quadratic sheet over x,y in [0,100] with its middle control point
/// lifted to z = 300. Both maps are exact and hand-checkable:
/// `x = 100u`, `y = 100v`, `z = 1200·u(1−u)·v(1−v)` — so the sheet peaks at
/// z = 75 dead centre and falls to zero along every edge of the domain.
fn domed_sheet() -> NurbsSurface {
    let row = |x: f64, mid_z: f64| {
        vec![
            Point3::new(x, 0.0, 0.0),
            Point3::new(x, 50.0, mid_z),
            Point3::new(x, 100.0, 0.0),
        ]
    };
    NurbsSurface::new(
        2,
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![row(0.0, 0.0), row(50.0, 300.0), row(100.0, 0.0)],
        vec![vec![1.0; 3]; 3],
    )
    .unwrap()
}

/// Height of [`domed_sheet`] at `(u, v)`.
fn sheet_z(u: f64, v: f64) -> f64 {
    1200.0 * u * (1.0 - u) * v * (1.0 - v)
}

/// One face on `surf`, trimmed to `[u0,u1] x [v0,v1]`, whose boundary is walked
/// *on the surface* as a fine polyline. Chords straight across the patch would
/// not lie on it, and a face whose edges are off its own surface is not a
/// B-rep face — the projection that recovers the trimmed region would be
/// reading points that are not there.
fn trimmed_patch(
    topo: &mut Topology,
    surf: NurbsSurface,
    (u0, u1): (f64, f64),
    (v0, v1): (f64, f64),
) -> SolidId {
    const PER_SIDE: usize = 12;
    #[allow(clippy::cast_precision_loss)]
    let lerp = |a: f64, b: f64, i: usize| a + (b - a) * (i as f64 / PER_SIDE as f64);
    let mut ring = Vec::with_capacity(PER_SIDE * 4);
    for i in 0..PER_SIDE {
        ring.push(surf.evaluate(lerp(u0, u1, i), v0));
    }
    for i in 0..PER_SIDE {
        ring.push(surf.evaluate(u1, lerp(v0, v1, i)));
    }
    for i in 0..PER_SIDE {
        ring.push(surf.evaluate(lerp(u1, u0, i), v1));
    }
    for i in 0..PER_SIDE {
        ring.push(surf.evaluate(u0, lerp(v1, v0, i)));
    }

    let verts: Vec<_> = ring
        .iter()
        .map(|p| topo.add_vertex(Vertex::new(*p, TOL)))
        .collect();
    let n = verts.len();
    let edges: Vec<_> = (0..n)
        .map(|i| topo.add_edge(Edge::new(verts[i], verts[(i + 1) % n], EdgeCurve::Line)))
        .collect();
    let wire = topo.add_wire(
        Wire::new(
            edges.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
            true,
        )
        .unwrap(),
    );
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surf)));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

#[track_caller]
fn assert_contains(topo: &Topology, solid: SolidId, lo: [f64; 3], hi: [f64; 3]) {
    let bb = measure::solid_bounding_box(topo, solid).unwrap();
    let got_lo = [bb.min.x(), bb.min.y(), bb.min.z()];
    let got_hi = [bb.max.x(), bb.max.y(), bb.max.z()];
    for axis in 0..3 {
        assert!(
            got_lo[axis] <= lo[axis] + EPS && got_hi[axis] >= hi[axis] - EPS,
            "axis {axis}: box [{}, {}] must contain the face's true [{}, {}]",
            got_lo[axis],
            got_hi[axis],
            lo[axis],
            hi[axis]
        );
    }
}

#[test]
fn a_trimmed_nurbs_patch_is_bounded_by_the_patch_not_the_sheet() {
    // A patch in the far corner of the domain, nowhere near the peak.
    let (u, v) = ((0.80, 0.98), (0.80, 0.98));
    let mut topo = Topology::new();
    let solid = trimmed_patch(&mut topo, domed_sheet(), u, v);

    // Exact extent: x and y are linear in the parameters, and z falls away
    // from the domain's interior, so the patch's own peak is at its inner
    // corner and its floor at the outer one.
    assert_contains(
        &topo,
        solid,
        [100.0 * u.0, 100.0 * v.0, sheet_z(u.1, v.1)],
        [100.0 * u.1, 100.0 * v.1, sheet_z(u.0, v.0)],
    );

    // The regression itself: sampling the whole knot domain put grid points at
    // u = v = 0.5 and reported the sheet's 75 mm peak, plus a box reaching back
    // to x = y = 25 — for a face that lives beyond 80 and never rises past 31.
    let bb = measure::solid_bounding_box(&topo, solid).unwrap();
    assert!(
        bb.max.z() < 45.0,
        "patch tops out at {:.2}; got z_max {} (the sheet's peak is 75)",
        sheet_z(u.0, v.0),
        bb.max.z()
    );
    assert!(
        bb.min.x() > 70.0 && bb.min.y() > 70.0,
        "patch starts at 80; got min ({}, {})",
        bb.min.x(),
        bb.min.y()
    );
}

#[test]
fn an_untrimmed_nurbs_face_still_gets_its_whole_sheet() {
    // The complement: a face spanning its full domain must keep the peak.
    let mut topo = Topology::new();
    let solid = trimmed_patch(&mut topo, domed_sheet(), (0.0, 1.0), (0.0, 1.0));
    assert_contains(&topo, solid, [0.0, 0.0, 0.0], [100.0, 100.0, 75.0]);
}

#[test]
fn a_nurbs_surface_that_closes_on_itself_keeps_its_full_extent_there() {
    // A cylinder as a NURBS surface: periodic in u (around), plain in v (along).
    // A small patch on it must still report the whole ring — the seam bounds
    // nothing, and the two ends of the u domain are the same points in space,
    // so no projection can tell which one a boundary sample came from. The v
    // direction has no such excuse and must trim.
    let cyl = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 10.0)
        .unwrap();
    let surf = cyl.to_nurbs(0.0, 20.0).unwrap();
    assert!(surf.is_periodic_u() && !surf.is_periodic_v());

    let mut topo = Topology::new();
    let solid = trimmed_patch(&mut topo, surf, (0.0, 0.1), (0.0, 0.25));
    let bb = measure::solid_bounding_box(&topo, solid).unwrap();

    assert!(
        bb.min.x() < -9.9 && bb.max.x() > 9.9 && bb.min.y() < -9.9 && bb.max.y() > 9.9,
        "periodic direction keeps the full ring; got x [{}, {}] y [{}, {}]",
        bb.min.x(),
        bb.max.x(),
        bb.min.y(),
        bb.max.y()
    );
    assert!(
        bb.max.z() < 12.0,
        "the non-periodic direction still trims: patch reaches z = 5 of 20, got {}",
        bb.max.z()
    );
}

/// OpenZCAD production QA CAD-02: a Ø30 × 12 cylinder intersected with a
/// 20 mm cube at (10, 5, −4). The result's curved face is a sliver of the
/// cylinder; a full circle at each of its vertex slices reported the whole
/// cylinder, 30 × 30 × 12, for a 4.14 × 6.18 × 12 result.
#[test]
fn a_partial_cylinder_face_is_bounded_by_its_arc_not_the_cylinder() {
    let mut topo = Topology::new();
    let cylinder = primitives::make_cylinder(&mut topo, 15.0, 12.0).unwrap();
    let cube = primitives::make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    transform_solid(&mut topo, cube, &Mat4::translation(10.0, 5.0, -4.0)).unwrap();
    let result = boolean(&mut topo, BooleanOp::Intersect, cylinder, cube).unwrap();
    // The circle crosses y = 5 at x = √(15² − 5²) and x = 10 at y = √(15² − 10²).
    assert_box(
        &topo,
        result,
        [10.0, 5.0, 0.0],
        [200.0_f64.sqrt(), 125.0_f64.sqrt(), 12.0],
    );
}

/// The same for a cone: a quarter of a frustum, revolved through 90°, keeps a
/// quarter's box. Its outer face is a conical patch and its inner one a
/// cylindrical patch, both trimmed by the two radial caps.
#[test]
fn a_partial_cone_face_is_bounded_by_its_arc_not_the_cone() {
    let mut topo = Topology::new();
    // In the XZ plane: base radius 10 on z = 0, top radius 5 at z = 10, and a
    // radius-2 bore.
    let profile = make_polygon_wire(
        &mut topo,
        &[
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(5.0, 0.0, 10.0),
            Point3::new(2.0, 0.0, 10.0),
        ],
        TOL,
    )
    .unwrap();
    let face = make_face_from_wire(&mut topo, profile).unwrap();
    let quarter = revolve(
        &mut topo,
        face,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        std::f64::consts::FRAC_PI_2,
    )
    .unwrap();
    assert_box(&topo, quarter, [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
}

/// A whole cylinder's and a whole cone's sides wrap their surfaces; their
/// boxes are the full rings, as before.
#[test]
fn whole_cylinders_and_cones_still_get_their_whole_rings() {
    let mut topo = Topology::new();
    let cylinder = primitives::make_cylinder(&mut topo, 15.0, 12.0).unwrap();
    assert_box(&topo, cylinder, [-15.0, -15.0, 0.0], [15.0, 15.0, 12.0]);
    let cone = primitives::make_cone(&mut topo, 10.0, 5.0, 10.0).unwrap();
    assert_box(&topo, cone, [-10.0, -10.0, 0.0], [10.0, 10.0, 10.0]);
}

/// Something out of the side of a ball crosses its equator, so each half of
/// the ball is bounded by the rest of the equator and a rim that is no circle.
/// The longitudes of that boundary leave a gap where the rim runs, and the
/// ball's box once lost that side of it, poles and all. Merging the halves
/// leaves one face with the rim alone for a boundary, all of the ball but the
/// inside of it, whose box was once the rim's.
#[test]
fn a_ball_with_something_out_of_its_side_keeps_its_box() {
    for turn in 0..6 {
        let turn =
            Mat4::rotation_z(f64::from(turn) * 1.1) * Mat4::rotation_x(f64::from(turn) * 0.7);
        for kind in ["rod", "cone"] {
            let mut topo = Topology::new();
            let ball = primitives::make_sphere(&mut topo, 2.0, 32).unwrap();
            let out = if kind == "rod" {
                primitives::make_cylinder(&mut topo, 0.7, 3.0)
            } else {
                primitives::make_cone(&mut topo, 0.9, 0.4, 3.0)
            }
            .unwrap();
            let place = turn * Mat4::translation(1.3, 0.3, 0.2) * Mat4::rotation_y(1.2);
            transform_solid(&mut topo, out, &place).unwrap();
            let [a, b] =
                [ball, out].map(|solid| measure::solid_bounding_box(&topo, solid).unwrap());
            let both = a.union(b);
            let joined = boolean(&mut topo, BooleanOp::Fuse, ball, out).unwrap();
            assert_reaches(&topo, joined, both, &format!("{kind}, {turn:?}"));
            remus_operations::heal::unify_faces(&mut topo, joined).unwrap();
            assert_reaches(&topo, joined, both, &format!("{kind}, merged, {turn:?}"));
        }
    }
}

/// Four arcs round the side of a ball bound a small patch, or, run the other
/// way, all the rest of the ball: one face of an imported ball with a block
/// out of its side. The rest holds both poles, and had the box of the patch
/// where a walk from the poles meets it.
#[test]
fn four_arcs_on_a_ball_bound_the_patch_or_the_rest_of_it() {
    let (r, y, z) = (2.0_f64, 0.5_f64, 0.4_f64);
    let x = y.mul_add(-y, r.mul_add(r, -z * z)).sqrt();
    for (turn, outward) in (0..12).flat_map(|turn| [(turn, true), (turn, false)]) {
        let turn = Mat4::rotation_z(f64::from(turn) * TAU / 12.0);
        let mut topo = Topology::new();
        let at =
            [(-y, -z), (y, -z), (y, z), (-y, z)].map(|(y, z)| turn.mul_point(Point3::new(x, y, z)));
        let corners = at.map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
        // Each side's plane, by the normal its arc turns about.
        let mut edges: Vec<_> = [
            (Vec3::new(0.0, 0.0, 1.0), -z),
            (Vec3::new(0.0, -1.0, 0.0), -y),
            (Vec3::new(0.0, 0.0, -1.0), -z),
            (Vec3::new(0.0, 1.0, 0.0), -y),
        ]
        .into_iter()
        .enumerate()
        .map(|(k, (normal, d))| {
            let next = (k + 1) % 4;
            let normal =
                turn.mul_point(Point3::new(0.0, 0.0, 0.0) + normal) - Point3::new(0.0, 0.0, 0.0);
            let center = Point3::new(0.0, 0.0, 0.0) + normal * d;
            let circle = Circle3D::new(center, normal, d.mul_add(-d, r * r).sqrt()).unwrap();
            let from = circle.project(at[k]);
            let to = from + (circle.project(at[next]) - from).rem_euclid(TAU);
            assert!(to - from < 1.0, "the short way round");
            let mut edge = Edge::new(corners[k], corners[next], EdgeCurve::Circle(circle));
            edge.set_trim(Some((from, to)));
            OrientedEdge::new(topo.add_edge(edge), outward)
        })
        .collect();
        if !outward {
            edges.reverse();
        }
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        let ball = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), r).unwrap();
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Sphere(ball)));
        let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        let got = measure::solid_bounding_box(&topo, solid).unwrap();
        let what = format!("{turn:?}, outward {outward}: {got:?}");
        if outward {
            let middle = turn.mul_point(Point3::new(r, 0.0, 0.0));
            let held = got.expanded(1e-9);
            assert!(at.iter().all(|&p| held.contains_point(p)), "{what}");
            assert!(held.contains_point(middle), "{what}");
            assert!((got.max - got.min).length() < 1.5, "{what}");
        } else {
            let all = Vec3::new(r, r, r);
            let off = (got.min - Point3::new(-r, -r, -r)).length();
            assert!(
                off.max((got.max - (got.min + all * 2.0)).length()) < 1e-9,
                "{what}"
            );
        }
    }
}

/// A groove round nearly all of a ball leaves both its caps and the bridge
/// between them as one face, bounded by the one loop round the groove. Its box
/// is the ball's whichever way the loop is stored: a shell may wind all its
/// loops the other way.
#[test]
fn a_grooved_ball_keeps_the_box_of_its_caps_whichever_way_its_loop_runs() {
    let (r, h, sweep) = (10.0_f64, 2.0_f64, 0.95 * TAU);
    let rim = h.mul_add(-h, r * r).sqrt();
    let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    for (turn, forward) in (0..8).flat_map(|turn| [(turn, true), (turn, false)]) {
        let from = f64::from(turn) * TAU / 8.0;
        let mut topo = Topology::new();
        let at = |u: f64, z: f64| Point3::new(rim * u.cos(), rim * u.sin(), z);
        let corners = [(from, -h), (from + sweep, -h), (from + sweep, h), (from, h)]
            .map(|(u, z)| topo.add_vertex(Vertex::new(at(u, z), 1e-7)));
        let lift = (h / r).asin();
        // Below, up the far side, above and down the near side of the groove.
        let across = |u: f64| Vec3::new(u.sin(), -u.cos(), 0.0);
        let arcs = [
            (origin - up * h, up, rim, 0, 1, true),
            (origin, across(from + sweep), r, 1, 2, true),
            (origin + up * h, up, rim, 3, 2, false),
            (origin, across(from), r, 0, 3, false),
        ];
        let mut uses: Vec<_> = arcs
            .into_iter()
            .map(|(center, normal, radius, start, end, along)| {
                let circle = Circle3D::new(center, normal, radius).unwrap();
                let [a, b] = [start, end]
                    .map(|k: usize| circle.project(topo.vertex(corners[k]).unwrap().point()));
                let by = (b - a).rem_euclid(TAU);
                let long = if radius < r { sweep } else { 2.0 * lift };
                assert!((by - long).abs() < 1e-9, "{by} for {long}");
                let curve = EdgeCurve::Circle(circle);
                let mut edge = Edge::new(corners[start], corners[end], curve);
                edge.set_trim(Some((a, a + by)));
                OrientedEdge::new(topo.add_edge(edge), along == forward)
            })
            .collect();
        if !forward {
            uses.reverse();
        }
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        let ball = SphericalSurface::new(origin, r).unwrap();
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Sphere(ball)));
        let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        assert_box(&topo, solid, [-r; 3], [r; 3]);
    }
}

/// A thin slice a kilometre from its axis stays a slice: its walls span less
/// than a millionth of a turn, which is an arc and no seam. With the box of
/// the whole ring, nothing inside the ring could be told apart from it.
#[test]
fn a_thin_slice_far_from_its_axis_keeps_its_own_box() {
    let (near, size, angle) = (1e6_f64, 10.0_f64, 8e-7_f64);
    for op in [BooleanOp::Cut, BooleanOp::Fuse] {
        let mut topo = Topology::new();
        let corners = [
            (near, 0.0),
            (near + size, 0.0),
            (near + size, size),
            (near, size),
        ]
        .map(|(x, z)| Point3::new(x, 0.0, z));
        let wire = make_polygon_wire(&mut topo, &corners, TOL).unwrap();
        let profile = make_face_from_wire(&mut topo, wire).unwrap();
        let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let slice = revolve(&mut topo, profile, origin, up, angle).unwrap();
        let across = (near + size) * angle.sin();
        assert_box(&topo, slice, [near, 0.0, 0.0], [near + size, across, size]);
        let cube = primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        boolean(&mut topo, op, slice, cube).unwrap();
    }
}

#[track_caller]
fn assert_reaches(topo: &Topology, solid: SolidId, all: Aabb3, what: &str) {
    let got = measure::solid_bounding_box(topo, solid).unwrap();
    let off = [got.min - all.min, got.max - all.max]
        .map(|d| d.x().abs().max(d.y().abs()).max(d.z().abs()));
    assert!(off[0].max(off[1]) < EPS, "{what}: {got:?} for {all:?}");
}

/// A rod cut off at a slant is highest on one ruling of its wall. The box
/// reaches it wherever the cut faces, not the nearest of the samples taken
/// round the rim: halfway between two of them it once stopped 0.058 short.
#[test]
fn a_slanted_end_is_bounded_by_its_highest_point() {
    let (r, rise) = (1.0_f64, 3.0_f64);
    for turn in 0..8 {
        let toward = f64::from(turn) * TAU / 128.0;
        let mut topo = Topology::new();
        let rod = primitives::make_cylinder(&mut topo, r, 10.0).unwrap();
        let above = primitives::make_box(&mut topo, 40.0, 40.0, 40.0).unwrap();
        let place = Mat4::translation(0.0, 0.0, 5.0)
            * Mat4::rotation_z(toward)
            * Mat4::rotation_y(-rise.atan())
            * Mat4::translation(-20.0, -20.0, 0.0);
        transform_solid(&mut topo, above, &place).unwrap();
        let cut = boolean(&mut topo, BooleanOp::Cut, rod, above).unwrap();
        assert_box(&topo, cut, [-r, -r, 0.0], [r, r, r.mul_add(rise, 5.0)]);
    }
}

/// Where a rod runs down into a ring through the ring's inner side, one closed
/// rim bounds what they share. It reaches furthest round the ring halfway up,
/// where the rod's circle meets the ring's inner one. The rim begins anywhere
/// on it, also just short of that point, and no sample on either side of its
/// beginning then shows the turn: the box once stopped 2.1e-4 short of it.
///
/// The rim is a curve fitted to a millionth of either side. They meet at 26
/// degrees there, so it may end a few millionths short itself.
#[test]
fn a_bitten_ring_is_bounded_by_its_rim_wherever_the_rim_begins() {
    let (major, minor, rod, off) = (2.44_f64, 0.61_f64, 1.13_f64, 0.95_f64);
    let inner = major - minor;
    let along = rod.mul_add(-rod, off.mul_add(off, inner * inner)) / (2.0 * off);
    let across = along.mul_add(-along, inner * inner).sqrt();
    let mut built = 0;
    for turn in 0..48 {
        let mut topo = Topology::new();
        let ring = primitives::make_torus(&mut topo, major, minor, 32).unwrap();
        let post = primitives::make_cylinder(&mut topo, rod, 4.0).unwrap();
        let place =
            Mat4::rotation_z(f64::from(turn) * TAU / 48.0) * Mat4::translation(off, 0.0, -2.0);
        transform_solid(&mut topo, post, &place).unwrap();
        let Ok(bite) = boolean(&mut topo, BooleanOp::Intersect, ring, post) else {
            continue;
        };
        built += 1;
        for side in [across, -across] {
            let met = place.mul_point(Point3::new(along - off, side, 2.0));
            let bb = measure::solid_bounding_box(&topo, bite).unwrap();
            let short = [bb.min - met, met - bb.max]
                .map(|d| d.x().max(d.y()).max(d.z()))
                .into_iter()
                .fold(0.0, f64::max);
            assert!(short < 1e-5, "turn {turn}: {short} short of {met:?}");
        }
    }
    assert!(built > 40, "{built} of 48 bites built");
}

/// A small notch in a rod's end crowds the samples of the wall's boundary on
/// one side of it. The other rim still goes all the way round: a sixteenth of
/// a turn between two of its samples was once read as a gap in the wall, and
/// the box stopped short of the wall there.
#[test]
fn a_notched_rod_is_bounded_by_its_whole_rim() {
    for turn in 0..32 {
        let mut topo = Topology::new();
        let rod = primitives::make_cylinder(&mut topo, 1.0, 4.0).unwrap();
        let tool = primitives::make_box(&mut topo, 1.0, 0.35, 1.0).unwrap();
        let place = Mat4::rotation_z(0.3) * Mat4::translation(0.7, -0.175, 3.5);
        transform_solid(&mut topo, tool, &place).unwrap();
        let cut = boolean(&mut topo, BooleanOp::Cut, rod, tool).unwrap();
        let place = Mat4::rotation_z(f64::from(turn) * TAU / 32.0);
        transform_solid(&mut topo, cut, &place).unwrap();
        assert_box(&topo, cut, [-1.0, -1.0, 0.0], [1.0, 1.0, 4.0]);
    }
}

/// Two meridians bound a slice of a ball and the rest of the ball alike, and
/// each has the box of the side it is.
#[test]
fn a_slice_of_a_ball_and_the_rest_of_it_have_their_own_boxes() {
    let r = 2.0;
    // The exact engine refuses the slice at step 10, a gap of its own.
    for (step, op) in (0..12)
        .filter(|&step| step != 10)
        .flat_map(|step| [BooleanOp::Intersect, BooleanOp::Cut].map(|op| (step, op)))
    {
        let from = f64::from(step) * TAU / 12.0 + 0.1;
        let mut topo = Topology::new();
        let ball = primitives::make_sphere(&mut topo, r, 32).unwrap();
        let tool = primitives::make_box(&mut topo, 3.0, 3.0, 6.0).unwrap();
        let place = Mat4::rotation_z(from) * Mat4::translation(0.0, 0.0, -3.0);
        transform_solid(&mut topo, tool, &place).unwrap();
        let part = boolean(&mut topo, op, ball, tool).unwrap();
        // The arc the part has of the ball's equator, a quarter or the rest.
        let (from, sweep) = match op {
            BooleanOp::Intersect => (from, TAU / 4.0),
            _ => (from + TAU / 4.0, TAU * 0.75),
        };
        let reach = |toward: f64| {
            let past = (toward - from).rem_euclid(TAU);
            if past <= sweep {
                r
            } else {
                r * past.cos().max((past - sweep).cos()).max(0.0)
            }
        };
        let quarter = TAU / 4.0;
        let turned = wound_the_other_way(&mut topo, part);
        for part in [part, turned] {
            assert_box(
                &topo,
                part,
                [-reach(2.0 * quarter), -reach(3.0 * quarter), -r],
                [reach(0.0), reach(quarter), r],
            );
        }
    }
}

/// A groove part of the way round a ball leaves the caps above and below it,
/// joined where it stops, and with them the ball's whole box: as cut, with the
/// halves of the ball merged into one face with one loop, and with every loop
/// of either run the other way, which only its flat walls tell.
#[test]
fn a_ball_grooved_part_of_the_way_round_keeps_its_box() {
    let (r, floor, low, high) = (10.0_f64, 8.0_f64, 1.0_f64, 4.0_f64);
    // The exact engine refuses the long groove at the other turns, and one
    // across the ball's equator, gaps of its own.
    let short = (0..6).map(|turn| (200.0_f64, turn));
    for (sweep, turn) in short.chain([(342.0, 0), (342.0, 3)]) {
        let mut topo = Topology::new();
        let ball = primitives::make_sphere(&mut topo, r, 32).unwrap();
        let corners = [(floor, low), (r + 1.0, low), (r + 1.0, high), (floor, high)]
            .map(|(x, z)| Point3::new(x, 0.0, z));
        let wire = make_polygon_wire(&mut topo, &corners, TOL).unwrap();
        let profile = make_face_from_wire(&mut topo, wire).unwrap();
        let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let tool = revolve(&mut topo, profile, origin, up, sweep.to_radians()).unwrap();
        let place = Mat4::rotation_z(f64::from(turn) * TAU / 6.0 + 0.1);
        transform_solid(&mut topo, tool, &place).unwrap();
        let part = boolean(&mut topo, BooleanOp::Cut, ball, tool).unwrap();
        let turned = wound_the_other_way(&mut topo, part);
        assert_box(&topo, part, [-r; 3], [r; 3]);
        assert_box(&topo, turned, [-r; 3], [r; 3]);
        unify_faces(&mut topo, part).unwrap();
        let turned = wound_the_other_way(&mut topo, part);
        assert_box(&topo, part, [-r; 3], [r; 3]);
        assert_box(&topo, turned, [-r; 3], [r; 3]);
    }
}

/// Two balls joined at a common rim, with a block they do not touch in their
/// shell. Nothing on the balls tells how their loops run, and the block tells
/// how its own do. Where that is the other way round, the box holds the balls
/// however theirs run.
#[test]
fn a_block_beside_two_joined_balls_does_not_shrink_their_box() {
    let (r, other, apart, at) = (5.0_f64, 3.75_f64, 6.25_f64, 4.0_f64);
    let (origin, along) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    for (balls_turned, block_turned) in [(false, false), (false, true), (true, true)] {
        let mut topo = Topology::new();
        let rim = make_circle_edge(&mut topo, origin + along * at, along, 3.0, TOL).unwrap();
        // Looking along the axis the rim runs clockwise about the first ball's
        // part, which lies behind it, and counter-clockwise about the other's.
        let faces = [(0.0, r, false), (apart, other, true)].map(|(x, r, forward)| {
            let ball = SphericalSurface::new(origin + along * x, r).unwrap();
            let used = OrientedEdge::new(rim, forward);
            let wire = topo.add_wire(Wire::new(vec![used], true).unwrap());
            topo.add_face(Face::new(wire, vec![], FaceSurface::Sphere(ball)))
        });
        let shell = topo.add_shell(Shell::new(faces.to_vec()).unwrap());
        let mut balls = topo.add_solid(Solid::new(shell, vec![]));
        if balls_turned {
            balls = wound_the_other_way(&mut topo, balls);
        }
        let mut block = primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(0.0, 8.0, 0.0)).unwrap();
        if block_turned {
            block = wound_the_other_way(&mut topo, block);
        }
        for block_first in [false, true] {
            let mut order = [balls, block];
            if block_first {
                order.reverse();
            }
            let faces = order.map(|solid| solid_faces(&topo, solid).unwrap());
            let shell = topo.add_shell(Shell::new(faces.concat()).unwrap());
            let both = topo.add_solid(Solid::new(shell, vec![]));
            assert_box(&topo, both, [-r, -r, -r], [apart + other, 9.0, r]);
        }
    }
}

/// The same body with every loop of its faces run the other way, as a solid
/// extruded against its profile's normal stores them.
fn wound_the_other_way(topo: &mut Topology, solid: SolidId) -> SolidId {
    let shell = topo.solid(solid).unwrap().outer_shell();
    let faces = topo.shell(shell).unwrap().faces().to_vec();
    let mut turned = Vec::new();
    for face in faces {
        let face = topo.face(face).unwrap().clone();
        let mut wires = Vec::new();
        for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            let mut uses = topo.wire(wire).unwrap().edges().to_vec();
            uses.reverse();
            for used in &mut uses {
                *used = OrientedEdge::new(used.edge(), !used.is_forward());
            }
            wires.push(topo.add_wire(Wire::new(uses, true).unwrap()));
        }
        let inner = wires.split_off(1);
        let mut copy = Face::new(wires[0], inner, face.surface().clone());
        copy.set_reversed(face.is_reversed());
        turned.push(topo.add_face(copy));
    }
    let shell = topo.add_shell(Shell::new(turned).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

/// A slanted rim stored as a spline may run at another pace in each of its
/// spans, and turn just past its own beginning where nothing the samples show
/// says so: read off the first three of them, the turn seemed fifteen steps
/// away, and the box once stopped 0.015 short of the rim.
#[test]
fn a_slanted_spline_rim_is_bounded_by_its_highest_point() {
    let r = 10.0_f64;
    // A compressed first span can put the peak before both endpoint probes.
    for (start, first_knot, rise, center, floor) in [
        (-0.1, 0.06, 0.3_f64, 5.0, 0.0),
        (-0.002, 0.06, 0.3, 5.0, 0.0),
        (-0.0002, 0.06, 0.3, 5.0, 0.0),
        (-0.0005, 0.00005, 10.0, 10.0, -100.0),
    ] {
        let breaks = [0.0, first_knot, 0.13, 0.4, 0.7, 1.0];
        let angles = [start, 0.34, 0.5, 2.2, 4.2, TAU + start];
        for (turn, along) in (0..8).flat_map(|turn| [(turn, true), (turn, false)]) {
            let place = Mat4::rotation_z(f64::from(turn) * 0.7);
            // The rim, one rational quadratic arc to a span, either way round.
            let on = |angle: f64, reach: f64| {
                let (x, y) = (reach * angle.cos(), reach * angle.sin());
                place.mul_point(Point3::new(x, y, rise.mul_add(x, center)))
            };
            let (mut poles, mut weights) = (vec![on(angles[0], r)], vec![1.0]);
            for pair in angles.windows(2) {
                let half = 0.5 * (pair[1] - pair[0]);
                poles.extend([on(pair[0] + half, r / half.cos()), on(pair[1], r)]);
                weights.extend([half.cos(), 1.0]);
            }
            let mut knots = vec![0.0];
            knots.extend(breaks.iter().flat_map(|&at| [at, at]));
            knots.push(1.0);
            if !along {
                poles.reverse();
                weights.reverse();
                knots.reverse();
                for knot in &mut knots {
                    *knot = 1.0 - *knot;
                }
            }
            let rim = NurbsCurve::new(2, knots, poles.clone(), weights).unwrap();
            let mut topo = Topology::new();
            let low = |p: Point3| Point3::new(p.x(), p.y(), floor);
            let top = topo.add_vertex(Vertex::new(poles[0], TOL));
            let foot = topo.add_vertex(Vertex::new(low(poles[0]), TOL));
            let (origin, up) = (Point3::new(0.0, 0.0, floor), Vec3::new(0.0, 0.0, 1.0));
            let ring = Circle3D::new(origin, up, r).unwrap();
            let begin = ring.project(low(poles[0]));
            let mut base = Edge::new(foot, foot, EdgeCurve::Circle(ring));
            base.set_trim(Some((begin, begin + TAU)));
            let mut rim = Edge::new(top, top, EdgeCurve::NurbsCurve(rim));
            rim.set_trim(Some((0.0, 1.0)));
            let [base, rim, seam] =
                [base, rim, Edge::new(foot, top, EdgeCurve::Line)].map(|edge| topo.add_edge(edge));
            let world = Point3::new(0.0, 0.0, 0.0);
            let slant = place.mul_point(Point3::new(-rise, 0.0, 1.0)) - world;
            let slant = slant.normalize().unwrap();
            let wall = CylindricalSurface::new(origin, up, r).unwrap();
            let level = |normal: Vec3, at: Point3| FaceSurface::Plane {
                normal,
                d: normal.dot(at - world),
            };
            let faces = [
                (vec![(base, false)], level(-up, origin)),
                (vec![(rim, along)], level(slant, poles[0])),
                (
                    vec![(base, true), (seam, true), (rim, !along), (seam, false)],
                    FaceSurface::Cylinder(wall),
                ),
            ]
            .map(|(uses, surface)| {
                let uses = uses.into_iter().map(|(e, f)| OrientedEdge::new(e, f));
                let wire = topo.add_wire(Wire::new(uses.collect(), true).unwrap());
                topo.add_face(Face::new(wire, vec![], surface))
            });
            let shell = topo.add_shell(Shell::new(faces.to_vec()).unwrap());
            let solid = topo.add_solid(Solid::new(shell, vec![]));
            let highest = r.mul_add(rise, center);
            assert_box(&topo, solid, [-r, -r, floor], [r, r, highest]);
            let other = wound_the_other_way(&mut topo, solid);
            assert_box(&topo, other, [-r, -r, floor], [r, r, highest]);
        }
    }
}

/// The box of what lies between `inner` and `outer` from the axis and within
/// `height` of the middle, over `sweep` from the angle `from`.
fn band_box([inner, outer]: [f64; 2], height: f64, from: f64, sweep: f64) -> ([f64; 3], [f64; 3]) {
    let reach = |toward: f64| {
        let past = (toward - from).rem_euclid(TAU);
        if past <= sweep {
            return outer;
        }
        let nearest = past.cos().max((past - sweep).cos());
        nearest * if nearest > 0.0 { outer } else { inner }
    };
    let [e, n, w, s] = [0.0, 1.0, 2.0, 3.0].map(|quarter| reach(quarter * TAU / 4.0));
    ([-w, -s, -height], [e, n, height])
}

/// A band most of the way round a ring stops where it stops. Its opening may
/// be narrower than a few of the steps its boundary is read by, and then once
/// counted for none: the box was the whole ring's, 19 too wide.
#[test]
fn a_band_most_of_the_way_round_a_ring_keeps_its_own_box() {
    let (major, minor) = (200.0, 5.0);
    for (sweep, turn) in [200.0, 250.0, 290.0, 310.0, 340.0, 356.0]
        .into_iter()
        .flat_map(|sweep| (0..5).map(move |turn| (sweep, turn)))
    {
        let sweep = f64::to_radians(sweep);
        // The middle of the opening, on +X first.
        let from = 0.5 * (TAU - sweep) + f64::from(turn) * 0.9;
        let mut topo = Topology::new();
        let band = revolved_ring(&mut topo, major, minor, sweep);
        transform_solid(&mut topo, band, &Mat4::rotation_z(from)).unwrap();
        let (low, high) = band_box([major - minor, major + minor], minor, from, sweep);
        assert_box(&topo, band, low, high);
        let other = wound_the_other_way(&mut topo, band);
        assert_box(&topo, other, low, high);
    }
}

/// Half a disc swept round, its round side out or in, has a wall on the ring
/// without a seam. The flat ends beside it tell which side of its loop it is.
#[test]
fn half_a_band_of_a_ring_keeps_its_own_box() {
    let (major, minor) = (200.0_f64, 5.0_f64);
    for (degrees, side) in [200.0, 290.0, 310.0, 340.0]
        .into_iter()
        .flat_map(|degrees| [(degrees, 1.0), (degrees, -1.0)])
    {
        let sweep = f64::to_radians(degrees);
        let from = 0.5 * (TAU - sweep) + 0.3;
        let mut topo = Topology::new();
        let ends = [-side, side]
            .map(|z| topo.add_vertex(Vertex::new(Point3::new(major, 0.0, z * minor), TOL)));
        let around = Vec3::new(0.0, -1.0, 0.0);
        let circle = Circle3D::new(Point3::new(major, 0.0, 0.0), around, minor).unwrap();
        let begin = circle.project(topo.vertex(ends[0]).unwrap().point());
        let mut arc = Edge::new(ends[0], ends[1], EdgeCurve::Circle(circle));
        arc.set_trim(Some((begin, begin + 0.5 * TAU)));
        let arc = topo.add_edge(arc);
        let chord = topo.add_edge(Edge::new(ends[1], ends[0], EdgeCurve::Line));
        let uses = [arc, chord].map(|edge| OrientedEdge::new(edge, true));
        let wire = topo.add_wire(Wire::new(uses.to_vec(), true).unwrap());
        let face = make_face_from_wire(&mut topo, wire).unwrap();
        let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let half = revolve(&mut topo, face, origin, up, sweep).unwrap();
        transform_solid(&mut topo, half, &Mat4::rotation_z(from)).unwrap();
        let radii = if side > 0.0 {
            [major, major + minor]
        } else {
            [major - minor, major]
        };
        let (low, high) = band_box(radii, minor, from, sweep);
        for solid in [half, wound_the_other_way(&mut topo, half)] {
            assert_box(&topo, solid, low, high);
        }
    }
}

/// One loop on a ring bounds a patch of it, or the rest of it, as where a
/// groove is milled into it most of the way round. A flat wall on one of the
/// loop's edges tells the two apart, whichever way the loops are stored.
#[test]
fn a_loop_on_a_ring_bounds_a_patch_or_the_rest_of_it() {
    let (major, minor, half) = (20.0_f64, 5.0_f64, 0.2_f64);
    let up = Vec3::new(0.0, 0.0, 1.0);
    for (degrees, patch) in [20.0, 120.0, 200.0, 270.0, 310.0, 345.0]
        .into_iter()
        .flat_map(|degrees| [(degrees, true), (degrees, false)])
    {
        let (from, sweep) = (0.4_f64, f64::to_radians(degrees));
        let ring = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), major, minor).unwrap();
        let mut topo = Topology::new();
        // Round the inside of the ring, on the patch's left.
        let middle = 0.5 * TAU;
        let at = [
            (from, middle - half),
            (from + sweep, middle - half),
            (from + sweep, middle + half),
            (from, middle + half),
        ];
        let corners = at.map(|(u, v)| topo.add_vertex(Vertex::new(ring.evaluate(u, v), TOL)));
        let edges = [0, 1, 2, 3].map(|k| {
            let ((u, v), next) = (at[k], (k + 1) % 4);
            let (out, across) = (
                Vec3::new(u.cos(), u.sin(), 0.0),
                Vec3::new(u.sin(), -u.cos(), 0.0),
            );
            let origin = Point3::new(0.0, 0.0, 0.0);
            // Along the axis' turn below, up the far end, and back.
            let (center, normal, radius, by) = match k {
                0 => (
                    origin + up * (minor * v.sin()),
                    up,
                    minor.mul_add(v.cos(), major),
                    sweep,
                ),
                1 => (origin + out * major, across, minor, 2.0 * half),
                2 => (
                    origin + up * (minor * v.sin()),
                    -up,
                    minor.mul_add(v.cos(), major),
                    sweep,
                ),
                _ => (origin + out * major, -across, minor, 2.0 * half),
            };
            let circle = Circle3D::new(center, normal, radius).unwrap();
            let begin = circle.project(ring.evaluate(u, v));
            let mut edge = Edge::new(corners[k], corners[next], EdgeCurve::Circle(circle));
            edge.set_trim(Some((begin, begin + by)));
            topo.add_edge(edge)
        });
        let mut uses = edges.map(|edge| OrientedEdge::new(edge, patch)).to_vec();
        if !patch {
            uses.reverse();
        }
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        let wall = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(ring)));
        // The flat end where the loop begins, facing out of the material.
        let chord = topo.add_edge(Edge::new(corners[0], corners[3], EdgeCurve::Line));
        let uses = [edges[3], chord].map(|edge| OrientedEdge::new(edge, !patch));
        let wire = topo.add_wire(Wire::new(uses.to_vec(), true).unwrap());
        let along = Vec3::new(-from.sin(), from.cos(), 0.0);
        let end = FaceSurface::Plane {
            normal: if patch { -along } else { along },
            d: 0.0,
        };
        let end = topo.add_face(Face::new(wire, vec![], end));
        let shell = topo.add_shell(Shell::new(vec![wall, end]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        let (low, high) = if patch {
            let radii = [major - minor, minor.mul_add(-half.cos(), major)];
            band_box(radii, minor * half.sin(), from, sweep)
        } else {
            band_box([major - minor, major + minor], minor, 0.0, TAU)
        };
        for solid in [solid, wound_the_other_way(&mut topo, solid)] {
            assert_box(&topo, solid, low, high);
        }
    }
}

/// The wall of a ring over `[u0, u1]` round the axis and `[v0, v1]` round the
/// tube, for `patch`, or the rest of the ring, and the thin flat ends that
/// `depth` of material, or a recess as deep, has there. The inner arc of each
/// end is cut into `pieces`.
fn skin_of_a_ring(
    topo: &mut Topology,
    [major, minor, depth]: [f64; 3],
    [[u0, u1], [v0, v1]]: [[f64; 2]; 2],
    pieces: u32,
    patch: bool,
) -> SolidId {
    let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let ring = ToroidalSurface::new(origin, major, minor).unwrap();
    let out = |u: f64| Vec3::new(u.cos(), u.sin(), 0.0);
    let arc = |topo: &mut Topology, ends: [_; 2], center, normal, radius: f64, by: f64| {
        let circle = Circle3D::new(center, normal, radius).unwrap();
        let begin = circle.project(topo.vertex(ends[0]).unwrap().point());
        let mut edge = Edge::new(ends[0], ends[1], EdgeCurve::Circle(circle));
        edge.set_trim(Some((begin, begin + by)));
        topo.add_edge(edge)
    };
    let at = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    let corners = at.map(|[u, v]| topo.add_vertex(Vertex::new(ring.evaluate(u, v), TOL)));
    let round = |topo: &mut Topology, from: usize, to: usize, v: f64| {
        let (center, radius) = (
            origin + up * (minor * v.sin()),
            minor.mul_add(v.cos(), major),
        );
        arc(
            topo,
            [corners[from], corners[to]],
            center,
            up,
            radius,
            u1 - u0,
        )
    };
    let (below, above) = (round(topo, 0, 1, v0), round(topo, 3, 2, v1));
    // Up the tube at each end, on the ring and `depth` within it.
    let mut ends = Vec::new();
    for (u, low, high) in [(u0, corners[0], corners[3]), (u1, corners[1], corners[2])] {
        let (center, normal) = (origin + out(u) * major, out(u).cross(up));
        let outer = arc(topo, [low, high], center, normal, minor, v1 - v0);
        let step = (v1 - v0) / f64::from(pieces);
        let floor: Vec<_> = (0..=pieces)
            .map(|k| {
                let v = step.mul_add(f64::from(k), v0);
                let p = center + (out(u) * v.cos() + up * v.sin()) * (minor - depth);
                topo.add_vertex(Vertex::new(p, TOL))
            })
            .collect();
        let inner: Vec<_> = floor
            .windows(2)
            .map(|w| arc(topo, [w[0], w[1]], center, normal, minor - depth, step))
            .collect();
        let down = topo.add_edge(Edge::new(high, floor[floor.len() - 1], EdgeCurve::Line));
        let back = topo.add_edge(Edge::new(floor[0], low, EdgeCurve::Line));
        // Counter-clockwise about `normal`: up the ring and down the floor.
        let mut uses = vec![
            OrientedEdge::new(outer, true),
            OrientedEdge::new(down, true),
        ];
        uses.extend(
            inner
                .iter()
                .rev()
                .map(|&edge| OrientedEdge::new(edge, false)),
        );
        uses.push(OrientedEdge::new(back, true));
        ends.push((outer, uses, normal, center));
    }
    let turned = |mut uses: Vec<OrientedEdge>| {
        uses.reverse();
        let flip = |used: OrientedEdge| OrientedEdge::new(used.edge(), !used.is_forward());
        uses.into_iter().map(flip).collect::<Vec<_>>()
    };
    let uses = [
        (below, true),
        (ends[1].0, true),
        (above, false),
        (ends[0].0, false),
    ];
    let mut uses = uses
        .map(|(edge, way)| OrientedEdge::new(edge, way))
        .to_vec();
    if !patch {
        uses = turned(uses);
    }
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let mut faces = vec![topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(ring)))];
    for (k, (_, uses, normal, center)) in ends.into_iter().enumerate() {
        // Out of the material: back at the patch's beginning, on at its end.
        let outward = (k == 0) == patch;
        let uses = if outward { uses } else { turned(uses) };
        let normal = if outward { normal } else { -normal };
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        let d = normal.dot(center - origin);
        let end = Face::new(wire, vec![], FaceSurface::Plane { normal, d });
        faces.push(topo.add_face(end));
    }
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

/// The thin end of a recess or a pipe is all arc: sixteen chords an arc cut off
/// more than the whole end, so one side of it in two pieces turned its area
/// over. The recess then lost the ring its side, and the pipe got all of it.
#[test]
fn a_thin_end_tells_a_rings_side_however_its_arcs_are_cut() {
    let turn = |from: f64, to: f64| [from.to_radians(), to.to_radians()];
    for (pieces, scale) in [1, 2, 3, 8]
        .into_iter()
        .flat_map(|pieces| [(pieces, 1.0), (pieces, 0.05)])
    {
        let mut topo = Topology::new();
        let around = [turn(10.0, 350.0), turn(10.0, 350.0)];
        let [major, minor] = [200.0 * scale, 100.0 * scale];
        let recess = [major, minor, 0.12 * scale];
        let recess = skin_of_a_ring(&mut topo, recess, around, pieces, false);
        let (low, high) = band_box([major - minor, major + minor], minor, 0.0, TAU);
        for solid in [recess, wound_the_other_way(&mut topo, recess)] {
            assert_box(&topo, solid, low, high);
        }
        let [major, minor] = [2000.0 * scale, 1000.0 * scale];
        let around = [turn(0.0, 60.0), turn(-170.0, 170.0)];
        let pipe = [major, minor, 0.4 * scale];
        let pipe = skin_of_a_ring(&mut topo, pipe, around, pieces, true);
        let inner = minor.mul_add(-around[1][1].cos().abs(), major);
        let (low, high) = band_box([inner, major + minor], minor, 0.0, around[0][1]);
        for solid in [pipe, wound_the_other_way(&mut topo, pipe)] {
            assert_box(&topo, solid, low, high);
        }
    }
}
