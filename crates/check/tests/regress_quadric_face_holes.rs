// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! A curved face must measure its outer wire MINUS its holes, and a curved
//! face bounded by closed edges must measure something at all.
//!
//! `integrate_face` measures a quadric face by Gauss quadrature over its UV
//! domain. Two things went wrong on that path, and both are visible on a bare
//! cylinder with no boolean in the loop:
//!
//! 1. The domain came from the outer wire alone, and the containment test that
//!    trimmed the abscissae tested that same outer boundary. A face's inner
//!    wires were never consulted, so a hole in a curved face was integrated as
//!    material — a bored wall measured as though it were unbored.
//! 2. `face_uv_bounds` reads the boundary VERTICES. A face whose whole
//!    boundary is one closed edge has exactly one, so the bounds collapsed and
//!    the full analytic domain was substituted — and a cylinder's and a cone's
//!    is unbounded in `v`. The infinite patch made every abscissa non-finite,
//!    the containment test rejected all of them, and the face contributed
//!    exactly zero area and zero volume.
//!
//! Every expected value below is a closed form in the dimension constants. A
//! cylinder of radius `R` has the metric `|∂u × ∂v| = R`, so a region of the
//! `(u, v)` domain of area `A` is a patch of area `R·A` — every area here is
//! that product, and every volume is `(1/3)·R·area`, because `P · n̂ = R` at
//! every point of the wall.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_check::properties::face_integrator::{
    integrate_face, integrate_face_area, integrate_face_with_options,
};
use remus_math::curves::Circle3D;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const TOL: f64 = 1e-7;
/// Wall radius. `P · n̂ = R` on it, so volume is `(1/3)·R·area`.
const R: f64 = 5.0;
/// The trimming outlines are chord polylines, so a curved boundary is the
/// accuracy limit. A boundary made only of constant-`u` and constant-`v` edges
/// — every loop below except the closed rings, which are exact circles the
/// quadrature integrates in closed form — is a polyline already, and is exact.
const EXACT: f64 = 1e-9;

fn cylinder() -> CylindricalSurface {
    CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), R).unwrap()
}

fn circle_edge(
    topo: &mut Topology,
    start: remus_topology::vertex::VertexId,
    end: remus_topology::vertex::VertexId,
    circle: Circle3D,
) -> remus_topology::edge::EdgeId {
    let start_parameter = circle.project(topo.vertex(start).unwrap().point());
    let canonical_end = circle.project(topo.vertex(end).unwrap().point());
    let end_parameter = if start == end {
        start_parameter + TAU
    } else if canonical_end <= start_parameter {
        canonical_end + TAU
    } else {
        canonical_end
    };
    let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle));
    edge.set_trim(Some((start_parameter, end_parameter)));
    topo.add_edge(edge)
}

/// A UV-axis-aligned loop on the cylinder: two constant-`v` arcs joined by two
/// constant-`u` lines. `ccw` builds it in the `+u` sense, otherwise in `−u` —
/// a hole is wound opposite the boundary it sits inside.
fn uv_rect_wire(
    topo: &mut Topology,
    s: &CylindricalSurface,
    u: (f64, f64),
    v: (f64, f64),
    ccw: bool,
) -> remus_topology::wire::WireId {
    let p = |uu: f64, vv: f64| s.evaluate(uu, vv);
    let (u0, u1) = u;
    let (v0, v1) = v;
    let a = topo.add_vertex(Vertex::new(p(u0, v0), TOL));
    let b = topo.add_vertex(Vertex::new(p(u1, v0), TOL));
    let c = topo.add_vertex(Vertex::new(p(u1, v1), TOL));
    let d = topo.add_vertex(Vertex::new(p(u0, v1), TOL));
    // `EdgeCurve::Circle` spans start to end the CCW way about the circle's
    // own normal, so which arc an edge denotes is the normal's choice, not the
    // endpoints'. `a → b` climbs in `u`, so its ring is about `+z`; `c → d`
    // descends, so its ring must be about `−z` or the edge names the MAJOR arc
    // — the complement of the patch this loop is meant to bound.
    let ring = |vv: f64, up: bool| {
        let axis = if up { s.axis() } else { -s.axis() };
        Circle3D::new(s.origin() + s.axis() * vv, axis, s.radius()).unwrap()
    };
    let e0 = circle_edge(topo, a, b, ring(v0, true));
    let e1 = topo.add_edge(Edge::new(b, c, EdgeCurve::Line));
    let e2 = circle_edge(topo, c, d, ring(v1, false));
    let e3 = topo.add_edge(Edge::new(d, a, EdgeCurve::Line));
    let oriented = if ccw {
        vec![
            OrientedEdge::new(e0, true),
            OrientedEdge::new(e1, true),
            OrientedEdge::new(e2, true),
            OrientedEdge::new(e3, true),
        ]
    } else {
        vec![
            OrientedEdge::new(e3, false),
            OrientedEdge::new(e2, false),
            OrientedEdge::new(e1, false),
            OrientedEdge::new(e0, false),
        ]
    };
    topo.add_wire(Wire::new(oriented, true).unwrap())
}

/// A wire of ONE closed edge: the full circle of the wall at height `v`.
/// `forward` picks the sense it is traversed in.
fn ring_wire(topo: &mut Topology, v: f64, forward: bool) -> remus_topology::wire::WireId {
    let c = Circle3D::new(Point3::new(0.0, 0.0, v), Vec3::new(0.0, 0.0, 1.0), R).unwrap();
    let seam = topo.add_vertex(Vertex::new(c.evaluate(0.0), TOL));
    let e = circle_edge(topo, seam, seam, c);
    topo.add_wire(Wire::new(vec![OrientedEdge::new(e, forward)], true).unwrap())
}

fn assert_close(actual: f64, expected: f64, scale: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= EXACT * scale.abs(),
        "{what}: expected the closed form {expected:.9}, got {actual:.9} \
         ({:+.3e}, {:+.6} % of {scale:.6})",
        actual - expected,
        100.0 * (actual - expected) / scale
    );
}

/// Defect 1, on a patch the outer boundary really does trim.
///
/// The face is the `u ∈ [0, 2]`, `v ∈ [0, 10]` patch of the wall with the
/// `u ∈ [0.5, 1.5]`, `v ∈ [3, 7]` patch removed. Pre-fix the hole was never
/// consulted and the face measured the whole 100 mm² patch.
#[test]
fn a_hole_in_a_trimmed_curved_patch_is_not_material() {
    let s = cylinder();
    let mut topo = Topology::new();
    let outer = uv_rect_wire(&mut topo, &s, (0.0, 2.0), (0.0, 10.0), true);
    let hole = uv_rect_wire(&mut topo, &s, (0.5, 1.5), (3.0, 7.0), false);
    let face = topo.add_face(Face::new(outer, vec![hole], FaceSurface::Cylinder(s)));

    let c = integrate_face(&topo, face, 8).unwrap();
    assert_eq!(
        integrate_face_area(&topo, face, 8).unwrap().to_bits(),
        c.area.to_bits()
    );

    let untrimmed = R * 2.0 * 10.0;
    let removed = R * 1.0 * 4.0;
    let area = untrimmed - removed;
    assert_close(c.area, area, untrimmed, "trimmed patch area");
    assert_close(c.volume, R / 3.0 * area, untrimmed, "trimmed patch volume");
    assert!(
        (c.area - untrimmed).abs() > removed * 0.5,
        "the hole must be clearly absent, not merely close: {} vs the \
         hole-filled {untrimmed}",
        c.area
    );
}

/// Defect 1, on a wall the outer boundary does NOT trim.
///
/// A full-revolution band is integrated over its whole analytic `u` period —
/// its boundary wraps the seam and cannot bound a sub-region — so the hole is
/// the only thing that can remove anything, and nothing removed it.
#[test]
fn a_hole_in_a_full_revolution_wall_is_not_material() {
    let s = cylinder();
    let mut topo = Topology::new();

    // The wall as `make_cylinder` builds it: bottom ring, up the seam, top
    // ring, back down the seam.
    let vb = topo.add_vertex(Vertex::new(s.evaluate(0.0, 0.0), TOL));
    let vt = topo.add_vertex(Vertex::new(s.evaluate(0.0, 10.0), TOL));
    let bottom = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), R).unwrap();
    let top = Circle3D::new(Point3::new(0.0, 0.0, 10.0), Vec3::new(0.0, 0.0, 1.0), R).unwrap();
    let eb = circle_edge(&mut topo, vb, vb, bottom);
    let et = circle_edge(&mut topo, vt, vt, top);
    let seam = topo.add_edge(Edge::new(vb, vt, EdgeCurve::Line));
    let outer = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(eb, true),
                OrientedEdge::new(seam, true),
                OrientedEdge::new(et, false),
                OrientedEdge::new(seam, false),
            ],
            true,
        )
        .unwrap(),
    );
    let hole = uv_rect_wire(&mut topo, &s, (1.0, 2.0), (3.0, 7.0), false);
    let face = topo.add_face(Face::new(outer, vec![hole], FaceSurface::Cylinder(s)));

    let c = integrate_face(&topo, face, 8).unwrap();
    assert_eq!(
        integrate_face_area(&topo, face, 8).unwrap().to_bits(),
        c.area.to_bits()
    );

    let untrimmed = R * TAU * 10.0;
    let removed = R * 1.0 * 4.0;
    let area = untrimmed - removed;
    assert_close(c.area, area, untrimmed, "bored wall area");
    assert_close(c.volume, R / 3.0 * area, untrimmed, "bored wall volume");
}

/// Split semicircular rims put opposite vertices exactly half a period apart.
/// Vertex-only UV unwrapping chooses the wrong branch at each such jump and
/// previously widened the integration interval to 3π rather than 2π.
#[test]
fn split_semicircle_rims_integrate_one_cylinder_revolution() {
    let s = cylinder();
    let mut topo = Topology::new();
    let height = 17.0;
    let bottom0 = topo.add_vertex(Vertex::new(s.evaluate(0.0, 0.0), TOL));
    let bottom_half = topo.add_vertex(Vertex::new(s.evaluate(std::f64::consts::PI, 0.0), TOL));
    let top0 = topo.add_vertex(Vertex::new(s.evaluate(0.0, height), TOL));
    let top_half = topo.add_vertex(Vertex::new(s.evaluate(std::f64::consts::PI, height), TOL));
    let seam = topo.add_edge(Edge::new(top0, bottom0, EdgeCurve::Line));
    let make_arc = |topo: &mut Topology, start, end, circle: &Circle3D, trim| {
        let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle.clone()));
        edge.set_trim(Some(trim));
        topo.add_edge(edge)
    };
    let bottom_circle = Circle3D::new_with_ref(
        s.evaluate(0.0, 0.0) - s.x_axis() * R,
        s.axis(),
        R,
        s.x_axis(),
    )
    .unwrap();
    let top_circle = Circle3D::new_with_ref(
        s.evaluate(0.0, height) - s.x_axis() * R,
        -s.axis(),
        R,
        s.x_axis(),
    )
    .unwrap();
    let bottom_a = make_arc(
        &mut topo,
        bottom0,
        bottom_half,
        &bottom_circle,
        (0.0, std::f64::consts::PI),
    );
    let bottom_b = make_arc(
        &mut topo,
        bottom_half,
        bottom0,
        &bottom_circle,
        (std::f64::consts::PI, TAU),
    );
    let top_a = make_arc(
        &mut topo,
        top0,
        top_half,
        &top_circle,
        (0.0, std::f64::consts::PI),
    );
    let top_b = make_arc(
        &mut topo,
        top_half,
        top0,
        &top_circle,
        (std::f64::consts::PI, TAU),
    );
    let outer = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(seam, true),
                OrientedEdge::new(bottom_a, true),
                OrientedEdge::new(bottom_b, true),
                OrientedEdge::new(seam, false),
                OrientedEdge::new(top_a, true),
                OrientedEdge::new(top_b, true),
            ],
            true,
        )
        .unwrap(),
    );
    let face = topo.add_face(Face::new(outer, vec![], FaceSurface::Cylinder(s)));

    let c = integrate_face(&topo, face, 8).unwrap();
    let area = R * TAU * height;
    assert_close(c.area, area, area, "split-rim wall area");
    assert_close(
        c.volume.abs(),
        R / 3.0 * area,
        area,
        "split-rim wall volume",
    );
}

/// Defect 2: a wall whose whole boundary is closed edges.
///
/// The outer wire is one closed ring at `v = 0` and the inner wire one closed
/// ring at `v = ±H`; the face is the band between them. There is one boundary
/// VERTEX on the outer wire, so the UV bounds collapsed and the cylinder's
/// unbounded analytic `v` was substituted — every abscissa came out non-finite
/// and the wall measured exactly zero. Both windings are checked: which side
/// of the ring is material is the boundary's own orientation, not a
/// convention, so a wall running down must measure the same as one running up.
#[test]
fn a_wall_bounded_by_closed_edges_is_not_zero() {
    const H: f64 = 10.0;
    for (h, forward) in [(H, true), (-H, false)] {
        let s = cylinder();
        let mut topo = Topology::new();
        let outer = ring_wire(&mut topo, 0.0, forward);
        let far = ring_wire(&mut topo, h, !forward);
        let face = topo.add_face(Face::new(outer, vec![far], FaceSurface::Cylinder(s)));

        let c = integrate_face(&topo, face, 8).unwrap();
        assert_eq!(
            integrate_face_area(&topo, face, 8).unwrap().to_bits(),
            c.area.to_bits()
        );

        let area = R * TAU * H;
        assert!(
            c.area.is_finite() && c.volume.is_finite(),
            "the wall running to v = {h} measured non-finite: area {} volume {}",
            c.area,
            c.volume
        );
        assert_close(c.area, area, area, "closed-edge wall area");
        assert_close(
            c.volume.abs(),
            R / 3.0 * area,
            area,
            "closed-edge wall volume",
        );
    }
}

/// Trim sampling and quadrature both multiply the work represented by inner
/// wires. Reject a face before sampling once its trim-point budget is exceeded
/// so untrusted topology cannot drive unbounded property-measurement work.
#[test]
fn excessive_curved_trim_complexity_is_rejected() {
    let s = cylinder();
    let mut topo = Topology::new();
    let outer = ring_wire(&mut topo, 0.0, true);
    let holes = (1..=32)
        .map(|v| ring_wire(&mut topo, f64::from(v), false))
        .collect();
    let face = topo.add_face(Face::new(outer, holes, FaceSurface::Cylinder(s)));

    let error = integrate_face(&topo, face, 8).expect_err("trim budget must be enforced");
    let area_error =
        integrate_face_area(&topo, face, 8).expect_err("area trim budget must be enforced");
    assert_eq!(area_error.to_string(), error.to_string());
    assert!(
        error.to_string().contains("trim exceeds the 4096-point"),
        "unexpected error: {error}"
    );
}

#[test]
fn oversized_curved_outer_wire_is_rejected_before_sampling() {
    let s = cylinder();
    let mut topo = Topology::new();
    let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), R).unwrap();
    let start = topo.add_vertex(Vertex::new(circle.evaluate(0.0), TOL));
    let end = topo.add_vertex(Vertex::new(circle.evaluate(std::f64::consts::PI), TOL));
    let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle));
    // The invalid trim distinguishes an early budget refusal from curve walking.
    edge.set_trim(Some((1.0, 0.0)));
    let curved_edge = OrientedEdge::new(topo.add_edge(edge), true);
    let outer = topo.add_wire(Wire::new(vec![curved_edge; 33], true).unwrap());
    let face = topo.add_face(Face::new(outer, vec![], FaceSurface::Cylinder(s)));

    for error in [
        integrate_face(&topo, face, 8).unwrap_err(),
        integrate_face_area(&topo, face, 8).unwrap_err(),
    ] {
        assert!(
            error.to_string().contains("trim exceeds the 4096-point"),
            "unexpected error: {error}"
        );
    }
}

fn perforated_wall(topo: &mut Topology, s: &CylindricalSurface, count: i32) -> FaceId {
    let outer = uv_rect_wire(topo, s, (0.0, 2.0), (0.0, 10.0), true);
    let holes = (0..count)
        .map(|i| {
            let v = 0.1 + f64::from(i) * 0.3;
            uv_rect_wire(topo, s, (0.5, 1.5), (v, v + 0.25), false)
        })
        .collect();
    topo.add_face(Face::new(outer, holes, FaceSurface::Cylinder(s.clone())))
}

/// Sixteen pockets and the rim need 34 short arcs. The boundary integral
/// sees their original domains even when the uniform trim grid cannot fit.
#[test]
fn many_short_arcs_keep_the_cylinder_boundary_reading() {
    let s = cylinder();
    let mut topo = Topology::new();
    let face = perforated_wall(&mut topo, &s, 16);
    let expected = R * (2.0 * 10.0 - 16.0 * 0.25);
    let reading = integrate_face(&topo, face, 8).unwrap();
    assert_close(reading.area, expected, expected, "perforated area");
    assert_close(
        reading.volume,
        R * expected / 3.0,
        expected,
        "perforated volume",
    );
    assert_eq!(
        integrate_face_area(&topo, face, 8).unwrap().to_bits(),
        reading.area.to_bits()
    );

    let refine = remus_check::properties::PropertiesOptions {
        max_depth: 1,
        ..Default::default()
    };
    assert!(integrate_face_with_options(&topo, face, &refine).is_err());

    // Even the half-turn grid would cost 64 * 64 + 64 points.
    let over = perforated_wall(&mut topo, &s, 31);
    assert!(
        integrate_face(&topo, over, 8)
            .unwrap_err()
            .to_string()
            .contains("trim exceeds the 4096-point")
    );

    // An extra copy of a pocket cancels twice in the boundary sum, only
    // once in the sampled domain. Neither reading may be returned.
    let outer = topo.face(face).unwrap().outer_wire();
    let mut doubled = topo.face(face).unwrap().inner_wires().to_vec();
    doubled.push(doubled[0]);
    let bad = topo.add_face(Face::new(outer, doubled, FaceSurface::Cylinder(s.clone())));
    assert!(integrate_face(&topo, bad, 8).is_err());
    assert!(integrate_face_area(&topo, bad, 8).is_err());
}

#[test]
fn fragmented_wall_requires_conics_and_splines_on_the_cylinder() {
    let s = cylinder();
    let mut topo = Topology::new();
    let face = perforated_wall(&mut topo, &s, 16);
    let outer = topo.face(face).unwrap().outer_wire();
    let expected = R * (2.0 * 10.0 - 16.0 * 0.25);

    // Replace the top arc with an oblique section. It runs from u=2
    // down to 0 at z=10+cos(u-1)-cos(1), with the same endpoints.
    let top = topo.wire(outer).unwrap().edges()[2].edge();
    let z = Vec3::new(0., 0., 1.);
    let mid = s.normal(1., 0.);
    let ellipse = remus_math::curves::Ellipse3D::new_with_ref(
        Point3::new(0., 0., 10. - 1_f64.cos()),
        z * R - mid,
        R.hypot(1.),
        R,
        mid * R + z,
    )
    .unwrap();
    let edge = topo.edge_mut(top).unwrap();
    edge.set_curve(EdgeCurve::Ellipse(ellipse));
    edge.set_trim(Some((1., -1.)));
    let expected = expected + 2. * R * (1_f64.sin() - 1_f64.cos());

    // A fitted axial side still carries the same area and volume. Bow
    // it off the wall and the fitted-edge check must veto the reading.
    let side = topo.wire(outer).unwrap().edges()[1].edge();
    let a = s.evaluate(2.0, 0.0);
    let b = s.evaluate(2.0, 10.0);
    for offset in [0.0, 1.0] {
        let middle = s.evaluate(2.0, 5.0) + s.normal(2.0, 5.0) * offset;
        let curve = remus_math::nurbs::curve::NurbsCurve::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            vec![a, middle, b],
            vec![1.; 3],
        )
        .unwrap();
        let edge = topo.edge_mut(side).unwrap();
        edge.set_curve(EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((0., 1.)));
        let fitted = integrate_face(&topo, face, 8);
        if offset == 0.0 {
            let fitted = fitted.unwrap();
            assert_close(fitted.volume, R * expected / 3.0, expected, "fitted volume");
            assert_close(
                integrate_face_area(&topo, face, 8).unwrap(),
                expected,
                expected,
                "fitted area",
            );
        } else {
            assert!(fitted.is_err());
            assert!(integrate_face_area(&topo, face, 8).is_err());
        }
    }

    // A semicircle on the chord has the same endpoints but leaves the
    // wall. The angular step argument cannot be used on it.
    topo.edge_mut(side).unwrap().set_curve(EdgeCurve::Line);
    let center = Point3::new(0., 0., 10.) + mid * (R * 1_f64.cos());
    let circle = Circle3D::new_with_ref(center, -z, R * 1_f64.sin(), z.cross(mid)).unwrap();
    let edge = topo.edge_mut(top).unwrap();
    edge.set_curve(EdgeCurve::Circle(circle));
    edge.set_trim(Some((0., std::f64::consts::PI)));
    assert!(
        integrate_face(&topo, face, 8)
            .unwrap_err()
            .to_string()
            .contains("conic trim")
    );
}

#[test]
fn fragmented_wall_refuses_chords_with_both_ends_on_the_wall() {
    let s = cylinder();
    let mut topo = Topology::new();
    let face = perforated_wall(&mut topo, &s, 24);
    let outer = topo.face(face).unwrap().outer_wire();
    let mut holes = topo.face(face).unwrap().inner_wires().to_vec();
    let pocket = uv_rect_wire(&mut topo, &s, (0.05, 0.25), (1., 9.), false);
    for index in [1, 3] {
        let id = topo.wire(pocket).unwrap().edges()[index].edge();
        let edge = topo.edge_mut(id).unwrap();
        edge.set_curve(EdgeCurve::Line);
        edge.set_trim(None);
    }
    holes.push(pocket);
    let bad = topo.add_face(Face::new(outer, holes, FaceSurface::Cylinder(s)));
    assert!(integrate_face(&topo, bad, 8).is_err());
    assert!(integrate_face_area(&topo, bad, 8).is_err());
}

#[test]
fn fragmented_wall_qualifies_small_pockets_independently_of_area() {
    let s = cylinder();
    let mut topo = Topology::new();
    let face = perforated_wall(&mut topo, &s, 16);
    let outer = topo.face(face).unwrap().outer_wire();
    let mut holes = topo.face(face).unwrap().inner_wires().to_vec();
    holes.push(uv_rect_wire(&mut topo, &s, (0.1, 0.4), (5., 5.02), false));
    let valid = topo.add_face(Face::new(
        outer,
        holes.clone(),
        FaceSurface::Cylinder(s.clone()),
    ));
    assert_close(
        integrate_face(&topo, valid, 8).unwrap().area,
        79.97,
        80.,
        "small pocket",
    );
    // Each extra subtraction is smaller than the whole-face area check.
    // Use distinct edges even for the coincident outlines.
    for (u, v) in [
        ((2.5, 2.8), (5., 5.02)),     // outside
        ((1.9, 2.2), (5., 5.02)),     // crosses the rim
        ((0.1, 0.4), (5., 5.02)),     // duplicate
        ((0.2, 0.3), (5.005, 5.015)), // nested
        ((0.3, 0.45), (5.01, 5.03)),  // partial overlap
    ] {
        let mut invalid = holes.clone();
        invalid.push(uv_rect_wire(&mut topo, &s, u, v, false));
        let bad = topo.add_face(Face::new(outer, invalid, FaceSurface::Cylinder(s.clone())));
        assert!(integrate_face(&topo, bad, 8).is_err(), "{u:?} {v:?}");
        assert!(integrate_face_area(&topo, bad, 8).is_err());
    }
}

#[test]
fn fragmented_wall_charges_the_prepared_fitted_rim_once() {
    let s = cylinder();
    let mut topo = Topology::new();
    // Interpolate a UV ellipse on the wall with more than 128 cubic spans.
    let points: Vec<_> = (0..=140)
        .map(|i| {
            let angle = TAU * f64::from(i) / 140.;
            s.evaluate(1. + 0.95 * angle.cos(), 5. + 4.95 * angle.sin())
        })
        .collect();
    let curve = remus_math::nurbs::fitting::interpolate(&points, 3).unwrap();
    let trim = curve.domain();
    let start = topo.add_vertex(Vertex::new(points[0], TOL));
    let mut edge = Edge::new(start, start, EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some(trim));
    let rim = topo.add_edge(edge);
    let outer = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap());
    let holes = (0..16)
        .map(|i| {
            let v = 1.5 + f64::from(i) * 0.4;
            uv_rect_wire(&mut topo, &s, (0.7, 1.3), (v, v + 0.2), false)
        })
        .collect();
    let face = topo.add_face(Face::new(outer, holes, FaceSurface::Cylinder(s)));
    let area = R * (std::f64::consts::PI * 0.95 * 4.95 - 16. * 0.6 * 0.2);
    let reading = integrate_face(&topo, face, 8).unwrap();
    // The spline approximates the ellipse.
    assert!((reading.area - area).abs() < 1e-6 * area);
    assert!((reading.volume - R * area / 3.).abs() < 1e-6 * area);
    assert_eq!(
        integrate_face_area(&topo, face, 8).unwrap().to_bits(),
        reading.area.to_bits()
    );
}

#[test]
fn fragmented_wall_rejects_additive_pockets_and_rings_crossing_the_patch() {
    let s = cylinder();
    let mut topo = Topology::new();
    let face = perforated_wall(&mut topo, &s, 16);
    let outer = topo.face(face).unwrap().outer_wire();
    let holes = topo.face(face).unwrap().inner_wires().to_vec();
    let mut additive = holes.clone();
    additive.push(uv_rect_wire(&mut topo, &s, (0.1, 0.4), (5., 5.02), true));
    let mut crossing = holes;
    crossing.push(ring_wire(&mut topo, 6., false));
    crossing.push(ring_wire(&mut topo, 6.001, true));
    for wires in [additive, crossing] {
        let bad = topo.add_face(Face::new(outer, wires, FaceSurface::Cylinder(s.clone())));
        assert!(integrate_face(&topo, bad, 8).is_err());
        assert!(integrate_face_area(&topo, bad, 8).is_err());
    }
}

#[test]
fn fragmented_wall_distinguishes_a_doubled_ruling_from_a_collapsed_hole() {
    let s = cylinder();
    let mut topo = Topology::new();
    let face = perforated_wall(&mut topo, &s, 16);
    let outer = ring_wire(&mut topo, 0., true);
    let far = ring_wire(&mut topo, 10., false);
    let seam = |wire| {
        topo.edge(topo.wire(wire).unwrap().edges()[0].edge())
            .unwrap()
            .start()
    };
    let (a, b) = (seam(outer), seam(far));
    let line = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
    let other = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
    let middle = || Vertex::new(s.evaluate(0., 4.), TOL);
    let m = topo.add_vertex(middle());
    let duplicate = topo.add_vertex(middle());
    let p = topo.add_edge(Edge::new(a, m, EdgeCurve::Line));
    let q = topo.add_edge(Edge::new(m, b, EdgeCurve::Line));
    let gap = topo.add_edge(Edge::new(duplicate, b, EdgeCurve::Line));
    // A radial jog below each segment's drift limit is not one straight seam.
    let jog = topo.add_vertex(Vertex::new(s.evaluate(0., 4.) + s.x_axis() * 1e-10, TOL));
    let r = topo.add_edge(Edge::new(a, jog, EdgeCurve::Line));
    let t = topo.add_edge(Edge::new(jog, b, EdgeCurve::Line));
    let out = |e| OrientedEdge::new(e, true);
    let back = |e| OrientedEdge::new(e, false);
    for (uses, valid) in [
        (vec![out(line), back(line)], true),
        (vec![out(line), back(other)], false),
        (vec![out(p), out(q), back(q), back(p)], true),
        (vec![out(q), back(q), back(p), out(p)], true),
        (vec![out(p), out(gap), back(gap), back(p)], false),
        (vec![out(p), out(q), back(line)], false),
        (vec![out(line), back(q), out(q), back(line)], false),
        (vec![out(r), out(t), back(t), back(r)], false),
    ] {
        let slit = topo.add_wire(Wire::new(uses, true).unwrap());
        let mut holes = topo.face(face).unwrap().inner_wires().to_vec();
        holes.extend([far, slit]);
        let wall = topo.add_face(Face::new(outer, holes, FaceSurface::Cylinder(s.clone())));
        let result = integrate_face(&topo, wall, 8);
        if valid {
            let area = R * (TAU * 10. - 4.);
            let reading = result.unwrap();
            assert_close(reading.area, area, area, "slit");
            assert_close(reading.volume, area * R / 3., area, "slit flux");
            assert_close(
                integrate_face_area(&topo, wall, 8).unwrap(),
                area,
                area,
                "slit area",
            );
        } else {
            assert!(result.is_err());
            assert!(integrate_face_area(&topo, wall, 8).is_err());
        }
    }
}

#[test]
fn fragmented_wall_separates_tangent_rims_from_crossing_rims() {
    let s = cylinder();
    let (x, z) = (s.x_axis(), s.axis());
    // The upper rim has height h - 4 cos(u). Move its seam so a
    // small crossing can lie wholly between guard samples.
    for (h, base, start, shared) in [
        (4., 0., 0., true),
        (4., 0., 0., false),
        (4_f64.next_up(), 0., 0.01, false),
        (4_f64.next_down(), 0., 0.01, false),
        (4. - 1e-9, 0., 0.01, false),
        (3.9, 0., 0., false),
        // The center difference rounds to exactly four despite a crossing.
        (4., 1e-16, 0.01, false),
    ] {
        let mut topo = Topology::new();
        let outer = ring_wire(&mut topo, base, true);
        let ellipse = remus_math::curves::Ellipse3D::new_with_ref(
            Point3::new(0., 0., h),
            x * (4. / R) + z,
            R.hypot(4.),
            R,
            x * R - z * 4.,
        )
        .unwrap();
        let seam = if shared {
            topo.edge(topo.wire(outer).unwrap().edges()[0].edge())
                .unwrap()
                .start()
        } else {
            topo.add_vertex(Vertex::new(ellipse.evaluate(start), TOL))
        };
        let mut edge = Edge::new(seam, seam, EdgeCurve::Ellipse(ellipse));
        edge.set_trim(Some((start, start + TAU)));
        let top = topo.add_edge(edge);
        let rim = topo.add_wire(Wire::new(vec![OrientedEdge::new(top, false)], true).unwrap());
        let mut holes = vec![rim];
        for i in 0..16 {
            let v = 0.5 + f64::from(i) * 0.3;
            holes.push(uv_rect_wire(
                &mut topo,
                &s,
                (2.6, 3.6),
                (v, v + 0.25),
                false,
            ));
        }
        let wall = topo.add_face(Face::new(outer, holes, FaceSurface::Cylinder(s.clone())));
        let result = integrate_face(&topo, wall, 8);
        let area = integrate_face_area(&topo, wall, 8);
        if h < 4. || base > 0. {
            assert!(result.is_err() && area.is_err(), "crossing at {h}");
        } else {
            let expected = R * (TAU * h - 4.);
            let reading = result.unwrap();
            assert_close(reading.area, expected, expected, "tangent rims");
            assert_close(reading.volume, expected * R / 3., expected, "rim flux");
            assert_close(area.unwrap(), expected, expected, "rim area");
        }
    }
}

#[test]
fn fragmented_wall_uses_the_generator_tolerance_for_radial_offset() {
    let s = cylinder();
    let mut topo = Topology::new();
    let face = perforated_wall(&mut topo, &s, 24);
    let wire = topo.face(face).unwrap().inner_wires()[0];
    let side = topo.wire(wire).unwrap().edges()[0].edge();
    let edge = topo.edge(side).unwrap();
    for v in [edge.start(), edge.end()] {
        let p = topo.vertex(v).unwrap().point();
        topo.vertex_mut(v)
            .unwrap()
            .set_point(p + s.normal(0.5, 0.) * (TOL / 2.));
    }
    assert_close(
        integrate_face(&topo, face, 8).unwrap().area,
        70.,
        70.,
        "offset ruling",
    );
    topo.edge_mut(side)
        .unwrap()
        .set_tolerance(Some(TOL / 4.))
        .unwrap();
    assert!(integrate_face(&topo, face, 8).is_err());
}

#[test]
fn fragmented_wall_flux_tracks_tilt_placement_and_face_sense() {
    for (axis, r, x) in [
        (Vec3::new(0., 0., 1.), 0.5, 1e7),
        (Vec3::new(1., 2., 3.), 0.25, 1e7),
        (Vec3::new(1., 2., 3.), 0.5, 1e7),
        (Vec3::new(1., 2., 3.), 5., 1e6),
    ] {
        let origin = Point3::new(x + 0.1, 0.3, 0.);
        let s = CylindricalSurface::new(origin, axis, r).unwrap();
        let mut topo = Topology::new();
        let face = perforated_wall(&mut topo, &s, 16);
        // Both angular intervals are symmetric about 1. The integral
        // of the unit normal on [1-h,1+h] is 2 sin(h) times its midpoint.
        let area = r * 16.;
        let radial = (origin - Point3::new(0., 0., 0.)).dot(s.normal(1., 0.));
        let flux = r * (area + radial * 2. * (10. * 1_f64.sin() - 4. * 0.5_f64.sin())) / 3.;
        for reversed in [false, true] {
            topo.face_mut(face).unwrap().set_reversed(reversed);
            let reading = integrate_face(&topo, face, 8).unwrap();
            let expected = if reversed { -flux } else { flux };
            assert!((reading.area - area).abs() < 1e-8 * area, "{reading:?}");
            assert!(
                (reading.volume - expected).abs() < 1e-8 * flux.abs(),
                "{reading:?} vs {expected}"
            );
        }
    }
}

/// One full section of height h - a cos(u - phi), optionally split in two.
fn section_wire(
    topo: &mut Topology,
    s: &CylindricalSurface,
    (h, a): (f64, f64),
    phi: f64,
    split: bool,
    forward: bool,
) -> remus_topology::wire::WireId {
    let x = s.normal(phi, 0.);
    let z = s.axis();
    let center = s.origin() + z * h;
    let curve = if a == 0. {
        EdgeCurve::Circle(Circle3D::new_with_ref(center, z, R, x).unwrap())
    } else {
        let major = x * R - z * a;
        EdgeCurve::Ellipse(
            remus_math::curves::Ellipse3D::new_with_ref(
                center,
                x * (a / R) + z,
                major.length(),
                R,
                major,
            )
            .unwrap(),
        )
    };
    let seam = 0.01;
    let mut vertex =
        |u: f64| topo.add_vertex(Vertex::new(s.evaluate(u + phi, h - a * u.cos()), TOL));
    let start = vertex(seam);
    let mid = split.then(|| vertex(seam + TAU / 2.));
    let arc = |topo: &mut Topology, from, to, lo, hi| {
        let mut e = Edge::new(from, to, curve.clone());
        e.set_trim(Some((lo, hi)));
        OrientedEdge::new(topo.add_edge(e), forward)
    };
    let mut edges = if let Some(mid) = mid {
        vec![
            arc(topo, start, mid, seam, seam + TAU / 2.),
            arc(topo, mid, start, seam + TAU / 2., seam + TAU),
        ]
    } else {
        vec![arc(topo, start, start, seam, seam + TAU)]
    };
    if !forward {
        edges.reverse();
        // The parameter wrap can also be inside the wire.
        edges.rotate_left(1);
    }
    topo.add_wire(Wire::new(edges, true).unwrap())
}

#[test]
fn fragmented_sections_keep_their_order_after_rotation_and_splitting() {
    let tilted =
        CylindricalSurface::new(Point3::new(1., 2., 3.), Vec3::new(1., 2., 3.), R).unwrap();
    let moved =
        CylindricalSurface::new(Point3::new(3.3, -7.1, 12.7), cylinder().axis(), R).unwrap();
    for (s, phi, bottom, top, split, lift, n, phase) in [
        (cylinder(), 0.7, 0., 1., false, 0., 16, 0_f64),
        (cylinder(), 3.2, 0., 1., true, 0., 16, 0_f64),
        (moved, 0., 0., 0.8, true, 0., 16, 0_f64),
        (tilted.clone(), 3.2, 0., 0.2, true, 0., 16, 0_f64),
        (tilted.clone(), 0.7, 0., 4., true, 0., 3, 0_f64),
        (tilted.clone(), 0.7, 0., 4., true, 0., 16, 0_f64),
        (tilted.clone(), 0., 0., 4., false, -1e-4, 16, 0_f64),
        (tilted, 0., 0., 4., true, 1e-9, 16, 0_f64),
        (cylinder(), 0., 0., 4., true, -1e-4, 16, 0_f64),
        (cylinder(), 0., 1., 4., false, 0., 16, 0_f64),
        (cylinder(), 0., 1., 4., false, -1e-4, 16, 0_f64),
        (cylinder(), 0., 1., 4., true, -1e-6, 16, 0.7),
        (cylinder(), 0., 1., 4., true, 1e-6, 16, 0.7),
    ] {
        // The difference of the two cosine terms has amplitude
        // |top - bottom exp(i phase)|, even at different seam angles.
        let amplitude = (top - bottom * phase.cos()).hypot(bottom * phase.sin());
        let height = bottom + amplitude + lift;
        let mut t = Topology::new();
        let outer = section_wire(&mut t, &s, (bottom, bottom), phi + phase, split, true);
        let mut holes = vec![section_wire(&mut t, &s, (height, top), phi, split, false)];
        let step = top / f64::from(n);
        for i in 0..n {
            let v = 2.1 * bottom + (f64::from(i) + 0.1) * step;
            holes.push(uv_rect_wire(
                &mut t,
                &s,
                (phi + 2.6, phi + 3.6),
                (v, v + step * 0.5),
                false,
            ));
        }
        let f = t.add_face(Face::new(outer, holes, FaceSurface::Cylinder(s.clone())));
        let result = integrate_face(&t, f, 8);
        let area = integrate_face_area(&t, f, 8);
        if lift < 0. {
            assert!(result.is_err() && area.is_err());
            continue;
        }
        let expected = R * (TAU * (height - bottom) - top * 0.5);
        // The first cosine moment of the whole band is -pi times
        // the amplitude difference. Each pocket spans one radian.
        let flux = (s.normal(phi + phase, 0.) * bottom - s.normal(phi, 0.) * top) * (TAU * 0.5)
            - s.normal(phi + 3.1, 0.) * (top * 0.5_f64.sin());
        let origin = s.origin() - Point3::new(0., 0., 0.);
        let c = result.unwrap();
        assert_close(c.area, expected, expected, "section area");
        assert_close(area.unwrap(), expected, expected, "area only");
        assert_close(
            c.volume,
            R * (expected + origin.dot(flux)) / 3.,
            expected,
            "section volume",
        );
    }
}

#[test]
fn split_ruling_on_a_tilted_wall_cancels() {
    let s = CylindricalSurface::new(Point3::new(0., 0., 0.), Vec3::new(1., 2., 3.), R).unwrap();
    for shift in [0., 4e-10] {
        let mut t = Topology::new();
        let f = perforated_wall(&mut t, &s, 16);
        let mut holes = t.face(f).unwrap().inner_wires().to_vec();
        let outer = section_wire(&mut t, &s, (0., 0.), 0., false, true);
        holes.push(section_wire(&mut t, &s, (10., 0.), 0., false, false));
        let [a, m, b] = [0., 4., 10.]
            .map(|v| t.add_vertex(Vertex::new(s.evaluate(0.3 + shift * v / (10. * R), v), TOL)));
        let p = t.add_edge(Edge::new(a, m, EdgeCurve::Line));
        let q = t.add_edge(Edge::new(m, b, EdgeCurve::Line));
        let uses =
            [(p, true), (q, true), (q, false), (p, false)].map(|(e, f)| OrientedEdge::new(e, f));
        holes.push(t.add_wire(Wire::new(uses.to_vec(), true).unwrap()));
        let wall = t.add_face(Face::new(outer, holes, FaceSurface::Cylinder(s.clone())));
        let c = integrate_face(&t, wall, 8).unwrap();
        let area = R * (TAU * 10. - 4.);
        assert_close(c.area, area, area, "tilted seam area");
        assert_close(c.volume, R * area / 3., area, "tilted seam volume");
    }
}

#[test]
fn fragmented_rim_order_is_independent_of_arc_parameters() {
    use remus_math::curves::Ellipse3D;
    use std::f64::consts::PI;

    let s = cylinder();
    let (x, z) = (s.x_axis(), s.axis());
    let q = 0.01_f64;
    for gap in [-1e-5, -1e-9, 0., 1e-6] {
        let h = 4. + gap;
        let major = x * R - z * 4.;
        let ellipse = |d| {
            Ellipse3D::new_with_ref(s.origin() + z * h, z + x * (4. / R), major.length(), R, d)
                .unwrap()
        };
        let e = ellipse(major);
        // The same upper section, cut away from its minimum. The second
        // half can have a different parameter origin or run backwards.
        for (other, lo, hi, forward, whole) in [
            (e.clone(), q, (q + TAU).next_up(), false, true),
            (e.clone(), q, (q + TAU).next_down(), false, true),
            (e.clone(), (q + PI).next_up(), q + TAU, false, false),
            (e.clone(), q + PI + 1e-9, q + TAU, false, false),
            (ellipse(-major), q, q + PI, false, false),
            (e.reversed(), -q, PI - q, true, false),
        ] {
            let mut t = Topology::new();
            let outer = ring_wire(&mut t, 0., true);
            let a = t.add_vertex(Vertex::new(e.evaluate(q), TOL));
            let mut uses = Vec::new();
            let b = if whole {
                a
            } else {
                let b = t.add_vertex(Vertex::new(e.evaluate(q + PI), TOL));
                let mut first = Edge::new(a, b, EdgeCurve::Ellipse(e.clone()));
                first.set_trim(Some((q, q + PI)));
                uses.push(OrientedEdge::new(t.add_edge(first), false));
                b
            };
            let (from, to) = if forward { (a, b) } else { (b, a) };
            // Integrate the stored arcs, including a sub-tolerance
            // junction gap. Snapping this gap would change the area.
            let integral = |e: &Ellipse3D, a: f64, b: f64| {
                h * (b - a) + e.semi_major() * e.u_axis().dot(z) * (b.sin() - a.sin())
            };
            let mut band = integral(&other, lo, hi);
            if !whole {
                band += integral(&e, q, q + PI);
            }
            let mut arc = Edge::new(from, to, EdgeCurve::Ellipse(other));
            arc.set_trim(Some((lo, hi)));
            uses.push(OrientedEdge::new(t.add_edge(arc), forward));
            let mut holes = vec![t.add_wire(Wire::new(uses, true).unwrap())];
            for i in 0..16 {
                let v = 0.5 + f64::from(i) * 0.3;
                holes.push(uv_rect_wire(&mut t, &s, (2.6, 3.6), (v, v + 0.25), false));
            }
            let wall = t.add_face(Face::new(outer, holes, FaceSurface::Cylinder(s.clone())));
            let c = integrate_face(&t, wall, 8);
            let area = integrate_face_area(&t, wall, 8);
            if gap < 0. {
                assert!(c.is_err() && area.is_err(), "crossing {gap} on {lo}..{hi}");
            } else {
                let expected = R * (band - 4.);
                assert_close(area.unwrap(), expected, 1., "rim area");
                assert_close(c.unwrap().volume, R * expected / 3., 1., "rim flux");
            }
        }
    }
}

#[test]
fn fragmented_wall_checks_each_band_for_crossings() {
    let s = cylinder();
    for gap in [-1e-5, 1e-5] {
        let mut t = Topology::new();
        let outer = ring_wire(&mut t, 0., true);
        let mut holes = vec![
            section_wire(&mut t, &s, (4. + gap, 4.), 0., true, false),
            ring_wire(&mut t, 10., true),
            ring_wire(&mut t, 12., false),
        ];
        for i in 0..16 {
            let v = 0.5 + f64::from(i) * 0.3;
            holes.push(uv_rect_wire(&mut t, &s, (2.6, 3.6), (v, v + 0.25), false));
        }
        let wall = t.add_face(Face::new(outer, holes, FaceSurface::Cylinder(s.clone())));
        let c = integrate_face(&t, wall, 8);
        let area = integrate_face_area(&t, wall, 8);
        if gap < 0. {
            assert!(c.is_err() && area.is_err());
        } else {
            let expected = R * (TAU * (6. + gap) - 4.);
            assert_close(area.unwrap(), expected, expected, "two bands");
            assert_close(c.unwrap().volume, R * expected / 3., expected, "two bands");
        }
    }
}

#[test]
fn tilted_plane_section_can_touch_a_ring_away_from_the_origin() {
    use remus_math::analytic_intersection::{
        AnalyticSurface, ExactIntersectionCurve, exact_plane_analytic,
    };
    let s = CylindricalSurface::new(Point3::new(0., 0., 0.), Vec3::new(1., 2., 3.), R).unwrap();
    let phi = 0.7;
    let normal = (s.axis() + s.normal(phi, 0.) * (4. / R))
        .normalize()
        .unwrap();
    for gap in [0., -1e-6] {
        let mut t = Topology::new();
        let outer = section_wire(&mut t, &s, (2., 0.), phi, true, true);
        // The plane has height 6 + gap - 4 cos(u-phi).
        let d = normal.dot(s.axis() * (6. + gap));
        let curves = exact_plane_analytic(AnalyticSurface::Cylinder(&s), normal, d).unwrap();
        let ExactIntersectionCurve::Ellipse(e) = &curves[0] else {
            panic!("expected ellipse")
        };
        let v = t.add_vertex(Vertex::new(e.evaluate(0.01), TOL));
        let mut edge = Edge::new(v, v, EdgeCurve::Ellipse(e.clone()));
        edge.set_trim(Some((0.01, 0.01 + TAU)));
        let rim = OrientedEdge::new(t.add_edge(edge), false);
        let mut holes = vec![t.add_wire(Wire::new(vec![rim], true).unwrap())];
        for i in 0..16 {
            let v = 2.5 + f64::from(i) * 0.3;
            holes.push(uv_rect_wire(
                &mut t,
                &s,
                (phi + 2.6, phi + 3.6),
                (v, v + 0.25),
                false,
            ));
        }
        let wall = t.add_face(Face::new(outer, holes, FaceSurface::Cylinder(s.clone())));
        let c = integrate_face(&t, wall, 8);
        let area = integrate_face_area(&t, wall, 8);
        if gap < 0. {
            assert!(c.is_err() && area.is_err());
        } else {
            let expected = R * (4. * TAU - 4.);
            assert_close(area.unwrap(), expected, expected, "plane section area");
            assert_close(
                c.unwrap().volume,
                R * expected / 3.,
                expected,
                "plane section flux",
            );
        }
    }
}

fn dipping_section(s: &CylindricalSurface, h: f64) -> remus_math::curves::Ellipse3D {
    let (x, z) = (s.x_axis(), s.axis());
    let major = x * R - z * 4.;
    remus_math::curves::Ellipse3D::new_with_ref(
        s.origin() + z * h,
        z + x * (4. / R),
        major.length(),
        R,
        major,
    )
    .unwrap()
}

fn check_fragmented_band(
    t: &mut Topology,
    s: &CylindricalSurface,
    lower: remus_topology::wire::WireId,
    mut holes: Vec<remus_topology::wire::WireId>,
    reverse: bool,
    expected: Option<f64>,
) {
    for i in 0..16 {
        let v = 0.5 + f64::from(i) * 0.25;
        holes.push(uv_rect_wire(t, s, (3.2, 4.2), (v, v + 0.125), false));
    }
    let f = t.add_face(Face::new(lower, holes, FaceSurface::Cylinder(s.clone())));
    t.face_mut(f).unwrap().set_reversed(reverse);
    let area = integrate_face_area(t, f, 8);
    let reading = integrate_face(t, f, 8);
    if let Some(want) = expected {
        assert_close(area.unwrap(), want, want, "band area");
        let c = reading.unwrap();
        assert_close(c.area, want, want, "band moments");
        // Both axes pass through the world origin.
        let flux = if reverse { -R } else { R } * want / 3.;
        assert_close(c.volume, flux, want, "band flux");
    } else {
        assert!(area.is_err() && reading.is_err());
    }
}

#[test]
fn stepped_rim_checks_the_entire_oblique_arc() {
    for reverse in [false, true] {
        let s = if reverse {
            CylindricalSurface::new(Point3::new(1., 2., 3.), Vec3::new(1., 2., 3.), R).unwrap()
        } else {
            cylinder()
        };
        for gap in [-1e-5, -1e-9, 1e-6] {
            let mut t = Topology::new();
            let lower = section_wire(&mut t, &s, (0., 0.), 0., false, true);
            let h = 4. + gap;
            // Replace [2,3] of h - 4 cos(u) with a step up to 9.
            let e = dipping_section(&s, h);
            let [a, b, c, d] = [
                e.evaluate(2.),
                s.evaluate(2., 9.),
                s.evaluate(3., 9.),
                e.evaluate(3.),
            ]
            .map(|p| t.add_vertex(Vertex::new(p, TOL)));
            let mut arc = Edge::new(d, a, EdgeCurve::Ellipse(e));
            arc.set_trim(Some(if reverse {
                (3. - TAU, 2.)
            } else {
                (3., 2. + TAU)
            }));
            let ring = Circle3D::new_with_ref(s.origin() + s.axis() * 9., s.axis(), R, s.x_axis())
                .unwrap();
            let mut edges = [
                t.add_edge(arc),
                t.add_edge(Edge::new(c, d, EdgeCurve::Line)),
                circle_edge(&mut t, b, c, ring),
                t.add_edge(Edge::new(a, b, EdgeCurve::Line)),
            ]
            .map(|id| OrientedEdge::new(id, false));
            if reverse {
                edges.rotate_left(1);
            }
            let upper = t.add_wire(Wire::new(edges.to_vec(), true).unwrap());
            let area = R * (h * (TAU - 1.) + 4. * (3_f64.sin() - 2_f64.sin()) + 9. - 2.);
            check_fragmented_band(
                &mut t,
                &s,
                lower,
                vec![upper],
                reverse,
                (gap > 0.).then_some(area),
            );
        }
    }
}

#[test]
fn a_pocket_must_clear_the_rim_between_samples() {
    let s = cylinder();
    for start in [0., 0.02, 0.0245 - TAU] {
        for gap in [-1e-3, -1e-5, 1e-5] {
            let mut t = Topology::new();
            let lower = ring_wire(&mut t, -3., true);
            let e = dipping_section(&s, 4.);
            let v = t.add_vertex(Vertex::new(e.evaluate(start), TOL));
            let mut arc = Edge::new(v, v, EdgeCurve::Ellipse(e));
            arc.set_trim(Some((start, start + TAU)));
            let edge = OrientedEdge::new(t.add_edge(arc), false);
            let upper = t.add_wire(Wire::new(vec![edge], true).unwrap());
            let pocket = uv_rect_wire(&mut t, &s, (-0.002, 0.002), (-1., -gap), false);
            let area = R * (TAU * 7. - 2. - 0.004 * (1. - gap));
            check_fragmented_band(
                &mut t,
                &s,
                lower,
                vec![upper, pocket],
                start < 0.,
                (gap > 0.).then_some(area),
            );
        }
    }
}

#[test]
fn a_pocket_must_clear_the_fitted_patch_between_samples() {
    // The upper trim dips below its sampled chord near u=0. Even a
    // pocket wholly above the trim can lie inside the guard polygon.
    for reverse in [false, true] {
        let s = if reverse {
            CylindricalSurface::new(Point3::new(1., 2., 3.), Vec3::new(1., 2., 3.), R).unwrap()
        } else {
            cylinder()
        };
        let (lo, hi) = (-1.013, 1.9);
        let curve = remus_math::nurbs::hermite_fit::fit_cubic_hermite(
            |t| {
                let u = hi - t;
                let tangent = s.x_axis() * u.sin() - s.y_axis() * u.cos();
                (
                    s.evaluate(u, 4. - 4. * u.cos()),
                    tangent * R - s.axis() * (4. * u.sin()),
                )
            },
            0.,
            hi - lo,
            R + 4.,
            1e-9,
            4000,
        )
        .unwrap()
        .curve;
        for (bottom, top) in [(-1., -1e-5), (-1., 1e-5), (1e-5, 2e-5)] {
            let mut t = Topology::new();
            let (a, b) = curve.domain();
            let [p, q, r, w] = [
                s.evaluate(lo, -3.),
                s.evaluate(hi, -3.),
                curve.evaluate(a),
                curve.evaluate(b),
            ]
            .map(|p| t.add_vertex(Vertex::new(p, TOL)));
            let ring = Circle3D::new(s.origin() - s.axis() * 3., s.axis(), R).unwrap();
            let lower = circle_edge(&mut t, p, q, ring);
            let mut upper = if reverse {
                Edge::new(w, r, EdgeCurve::NurbsCurve(curve.reversed()))
            } else {
                Edge::new(r, w, EdgeCurve::NurbsCurve(curve.clone()))
            };
            upper.set_trim(Some((a, b)));
            let edges = vec![
                OrientedEdge::new(lower, true),
                OrientedEdge::new(t.add_edge(Edge::new(q, r, EdgeCurve::Line)), true),
                OrientedEdge::new(t.add_edge(upper), !reverse),
                OrientedEdge::new(t.add_edge(Edge::new(w, p, EdgeCurve::Line)), true),
            ];
            let outer = t.add_wire(Wire::new(edges, true).unwrap());
            let mut holes: Vec<_> = (0..16)
                .map(|i| {
                    let v = -2.5 + f64::from(i) * 0.25;
                    uv_rect_wire(&mut t, &s, (1.2, 1.8), (v, v + 0.125), false)
                })
                .collect();
            let pocket = uv_rect_wire(&mut t, &s, (-0.001, 0.001), (bottom, top), false);
            if reverse {
                // Also compare two splines. The pocket's top is the same
                // circular arc expressed as a rational quadratic.
                let weight = 0.001_f64.cos();
                let mid = s.origin() + s.axis() * top + s.x_axis() * (R / weight);
                let arc = remus_math::nurbs::curve::NurbsCurve::new(
                    2,
                    vec![0., 0., 0., 1., 1., 1.],
                    vec![s.evaluate(0.001, top), mid, s.evaluate(-0.001, top)],
                    vec![1., weight, 1.],
                )
                .unwrap();
                let id = t.wire(pocket).unwrap().edges()[1].edge();
                let edge = t.edge_mut(id).unwrap();
                edge.set_curve(EdgeCurve::NurbsCurve(arc));
                edge.set_trim(Some((0., 1.)));
            }
            holes.push(pocket);
            let face = t.add_face(Face::new(outer, holes, FaceSurface::Cylinder(s.clone())));
            t.face_mut(face).unwrap().set_reversed(reverse);
            let area = integrate_face_area(&t, face, 8);
            let reading = integrate_face(&t, face, 8);
            if top > 0. {
                assert!(
                    area.is_err() && reading.is_err(),
                    "bottom={bottom}, reversed={reverse}"
                );
            } else {
                let want = R
                    * (7. * (hi - lo) - 4. * (hi.sin() - lo.sin()) - 1.2 - 0.002 * (top - bottom));
                let sign = if reverse { -1. } else { 1. };
                let reading = reading.unwrap();
                assert!((area.unwrap() - want).abs() < 1e-8);
                assert!((reading.area - want).abs() < 1e-8);
                assert!((reading.volume - sign * R * want / 3.).abs() < 1e-8);
            }
        }
    }
}

/// Edges in the developed wall are straight. Fit just the helices,
/// optionally storing them with decreasing parameters.
fn fitted_quad(
    t: &mut Topology,
    s: &CylindricalSurface,
    corners: [(f64, f64); 4],
    tolerance: f64,
    reverse: bool,
) -> remus_topology::wire::WireId {
    let ids = corners.map(|(u, v)| t.add_vertex(Vertex::new(s.evaluate(u, v), TOL)));
    let mut edges = Vec::new();
    for i in 0..4 {
        let j = (i + 1) % 4;
        let (a, b) = (ids[i], ids[j]);
        let (u, v) = corners[i];
        let du = corners[j].0 - u;
        let dv = corners[j].1 - v;
        let mut edge = Edge::new(a, b, EdgeCurve::Line);
        if du != 0. && dv == 0. {
            let ring =
                Circle3D::new_with_ref(s.origin() + s.axis() * v, s.axis(), s.radius(), s.x_axis())
                    .unwrap();
            edge.set_curve(EdgeCurve::Circle(ring));
            edge.set_trim(Some((u, u + du)));
        } else if du != 0. {
            let curve = remus_math::nurbs::hermite_fit::fit_cubic_hermite(
                |x| {
                    let angle = u + x * du.signum();
                    let tangent = s.y_axis() * angle.cos() - s.x_axis() * angle.sin();
                    (
                        s.evaluate(angle, v + x * dv / du.abs()),
                        tangent * (s.radius() * du.signum()) + s.axis() * (dv / du.abs()),
                    )
                },
                0.,
                du.abs(),
                s.radius(),
                tolerance,
                4000,
            )
            .unwrap()
            .curve;
            edge.set_curve(EdgeCurve::NurbsCurve(if reverse {
                curve.reversed()
            } else {
                curve
            }));
            edge.set_trim(Some(if reverse {
                (du.abs(), 0.)
            } else {
                (0., du.abs())
            }));
        }
        edges.push(OrientedEdge::new(t.add_edge(edge), true));
    }
    t.add_wire(Wire::new(edges, true).unwrap())
}

#[test]
fn separated_helical_slots_keep_their_containment_witness() {
    for (start, reverse) in [(0.05, false), (0.0537, true)] {
        let s = if reverse {
            CylindricalSurface::new(Point3::new(1., 2., 3.), Vec3::new(1., 2., 3.), R).unwrap()
        } else {
            cylinder()
        };
        let mut t = Topology::new();
        let outer = uv_rect_wire(&mut t, &s, (-0.2, 3.2), (0., 20.), true);
        let mut slots: Vec<_> = (0..4)
            .map(|i| {
                let u = start + 0.4 * f64::from(i);
                fitted_quad(
                    &mut t,
                    &s,
                    [(u, 2.), (u + 1., 12.), (u + 1.2, 12.), (u + 0.2, 2.)],
                    1e-4,
                    reverse,
                )
            })
            .collect();
        for i in 0..12 {
            let v = 12.5 + 7. * f64::from(i) / 12.;
            slots.push(uv_rect_wire(
                &mut t,
                &s,
                (1., 2.),
                (v, v + 3.5 / 12.),
                false,
            ));
        }
        let f = t.add_face(Face::new(outer, slots, FaceSurface::Cylinder(s)));
        t.face_mut(f).unwrap().set_reversed(reverse);
        let area = R * (3.4 * 20. - 4. * 0.2 * 10. - 3.5);
        let reading = integrate_face(&t, f, 8).unwrap();
        assert_close(
            integrate_face_area(&t, f, 8).unwrap(),
            area,
            area,
            "slotted wall",
        );
        assert_close(reading.area, area, area, "slotted wall moments");
        let sign = if reverse { -1. } else { 1. };
        assert_close(
            reading.volume,
            sign * area * R / 3.,
            area,
            "slotted wall flux",
        );
    }
}

#[test]
fn parallel_fitted_trims_must_clear_each_other() {
    let s = cylinder();
    for gap in [0.001, -0.001] {
        let mut t = Topology::new();
        // Both upper edges have slope 20. The pocket is inside only
        // for a positive gap along the entire common angular interval.
        let outer = fitted_quad(
            &mut t,
            &s,
            [(-1.5, 0.), (1.5, 0.), (1.5, 70.), (-1.5, 10.)],
            1e-6,
            false,
        );
        let hole = fitted_quad(
            &mut t,
            &s,
            [(-1., 9.), (-1., 20. - gap), (1., 60. - gap), (1., 9.)],
            1e-6,
            true,
        );
        let mut holes = vec![hole];
        for i in 0..17 {
            let v = 0.2 + 0.5 * f64::from(i);
            holes.push(uv_rect_wire(&mut t, &s, (-0.5, 0.5), (v, v + 0.25), false));
        }
        let f = t.add_face(Face::new(outer, holes, FaceSurface::Cylinder(s.clone())));
        let area = integrate_face_area(&t, f, 8);
        let reading = integrate_face(&t, f, 8);
        if gap > 0. {
            let want = R * (3. * 40. - 2. * (31. - gap) - 17. * 0.25);
            assert_close(area.unwrap(), want, want, "parallel trims");
            assert_close(reading.unwrap().area, want, want, "parallel trim moments");
        } else {
            assert!(area.is_err() && reading.is_err());
        }
    }
}

#[test]
fn fitted_subdivisions_do_not_change_pocket_containment() {
    use remus_math::nurbs::curve::NurbsCurve;
    use std::f64::consts::FRAC_PI_2;

    let s = cylinder();
    let mut t = Topology::new();
    let width = 0.075;
    let step = width / 32.;
    let outer = fitted_quad(
        &mut t,
        &s,
        [(0., 0.), (width, 0.), (width, 44.), (0., 40.)],
        1e-6,
        false,
    );
    // One Bézier span on the upper helix. Convert the degree-eight
    // Taylor polynomial of the radial part to Bernstein coefficients.
    let degree = 8;
    let poles = (0..=degree)
        .map(|k| {
            let mut q = s.evaluate(width, 44.);
            let mut c = 1.;
            for j in 1..=k {
                c *= -width * (k - j + 1) as f64 / ((degree - j + 1) * j) as f64;
                q = q + s.normal(width + j as f64 * FRAC_PI_2, 0.) * (R * c);
            }
            q - s.axis() * (4. * k as f64 / degree as f64)
        })
        .collect();
    let top = t.wire(outer).unwrap().edges()[2].edge();
    let knots = [vec![0.; degree + 1], vec![width; degree + 1]].concat();
    let curve = NurbsCurve::new(degree, knots, poles, vec![1.; degree + 1]).unwrap();
    t.edge_mut(top)
        .unwrap()
        .set_curve(EdgeCurve::NurbsCurve(curve));
    t.edge_mut(top).unwrap().set_trim(Some((0., width)));

    // The upper pockets split the span at the midpoint, quarters and
    // thirds of the lower pocket. None of those rays is conclusive.
    let mut holes = Vec::new();
    let mut area = R * (width * 42. - 12. * step * 2. - 15. * 0.8 * width * 0.15);
    for node in [13., 14., 16., 18., 19.] {
        let lo = node * step + 9e-10;
        let hi = (node + 0.01) * step;
        let height = 40. + 4. * lo / width - 2.5e-7;
        holes.push(uv_rect_wire(&mut t, &s, (lo, hi), (39., height), false));
        area -= R * (hi - lo) * (height - 39.);
    }
    for i in 0..15 {
        let v = 0.2 + 0.5 * f64::from(i);
        holes.push(uv_rect_wire(
            &mut t,
            &s,
            (0.1 * width, 0.9 * width),
            (v, v + 0.15),
            false,
        ));
    }
    for (index, shift) in [(5, 0.), (0, 0.), (10, 0.), (20, 0.), (20, 0.01 * step)] {
        let mut wires = holes.clone();
        let lower = uv_rect_wire(
            &mut t,
            &s,
            (10. * step + shift, 22. * step + shift),
            (18., 20.),
            false,
        );
        wires.insert(index, lower);
        let id = t.add_face(Face::new(outer, wires, FaceSurface::Cylinder(s.clone())));
        assert_close(
            integrate_face_area(&t, id, 8).unwrap(),
            area,
            1.,
            "pocket area",
        );
        assert_close(
            integrate_face(&t, id, 8).unwrap().area,
            area,
            1.,
            "pocket moments",
        );
    }
    // Another hole either crosses the lower boundary or is nested
    // inside the removed material with the same winding.
    holes.push(uv_rect_wire(
        &mut t,
        &s,
        (10. * step, 22. * step),
        (18., 20.),
        false,
    ));
    for heights in [(19., 21.), (18.5, 19.5)] {
        let mut wires = holes.clone();
        wires.push(uv_rect_wire(
            &mut t,
            &s,
            (13. * step, 15. * step),
            heights,
            false,
        ));
        let id = t.add_face(Face::new(outer, wires, FaceSurface::Cylinder(s.clone())));
        assert!(integrate_face_area(&t, id, 8).is_err());
        assert!(integrate_face(&t, id, 8).is_err());
    }
}
