//! Independent-oracle tests for fill-images section helpers: cap-disc and
//! equal-radius recognition, closed-section containment and coincidence, the
//! curved-face segment classifier, and the winding-loop ordering helpers.
//!
//! Expected answers come from the fixtures' own construction (which circle
//! bounds which face, which axial band a generator segment occupies), not
//! from the helpers under test. The winding-loop helpers are also checked bit
//! for bit against the `rem_euclid` / `min_by` code they replace, and the
//! presplit's reach-box gate against the ungated presplit.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use proptest::prelude::*;

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::CylindricalSurface;

use remus_topology::wire::WireId;

use super::*;

const Z: remus_math::vec::Vec3 = remus_math::vec::Vec3::new(0.0, 0.0, 1.0);

#[test]
fn closed_common_block_replacement_preserves_wire_traversal() {
    // Independently choose the physical rim direction about +Z, then vary
    // the carrier normal, signed trim, wire use and face orientation.
    for ellipse in [false, true] {
        for opposite_carrier in [false, true] {
            for descending in [false, true] {
                for forward in [false, true] {
                    for reversed in [false, true] {
                        let mut topo = Topology::new();
                        let center = Point3::new(3.0, -2.0, 5.0);
                        let curve = |normal| {
                            if ellipse {
                                EdgeCurve::Ellipse(
                                    Ellipse3D::new(center, normal, 2.0, 1.0).unwrap(),
                                )
                            } else {
                                EdgeCurve::Circle(Circle3D::new(center, normal, 2.0).unwrap())
                            }
                        };
                        let original = curve(Z);
                        let seam = original.evaluate_with_endpoints(0.0, center, center);
                        let v = topo.add_vertex(Vertex::new(seam, 1e-7));
                        let mut old = Edge::new(v, v, original);
                        old.set_trim(Some((0.0, TAU)));
                        let old = topo.add_edge(old);
                        let replacement = curve(if opposite_carrier { -Z } else { Z });
                        // The opposite normal may choose a different frame:
                        // project the shared seam instead of assuming t = 0.
                        let t = match &replacement {
                            EdgeCurve::Circle(c) => c.project(seam),
                            EdgeCurve::Ellipse(e) => e.project(seam),
                            EdgeCurve::Line
                            | EdgeCurve::NurbsCurve(_)
                            | EdgeCurve::Hyperbola(_)
                            | EdgeCurve::Parabola(_) => unreachable!(),
                        };
                        let mut cb = Edge::new(v, v, replacement);
                        cb.set_trim(Some((t, t + if descending { -TAU } else { TAU })));
                        let cb = topo.add_edge(cb);
                        let wire = topo.add_wire(
                            Wire::new(vec![OrientedEdge::new(old, forward)], true).unwrap(),
                        );
                        let mut face = Face::new(wire, vec![], z_plane(5.0));
                        face.set_reversed(reversed);
                        let face = topo.add_face(face);
                        let q = |x: f64| (x * VERTEX_DEDUP_SCALE).round() as i64;
                        let key = (q(seam.x()), q(seam.y()), q(seam.z()));
                        let replacements: DetHashMap<_, _> =
                            std::iter::once(((key, key), cb)).collect();
                        let rebuilt = rebuild_face_with_cb_edges(
                            &mut topo,
                            face,
                            &replacements,
                            &BTreeMap::new(),
                            Tolerance::default(),
                        )
                        .expect("closed rim must be replaced");
                        let result = topo.face(rebuilt).unwrap();
                        assert_eq!(result.is_reversed(), reversed);
                        let use_ = topo.wire(result.outer_wire()).unwrap().edges()[0];
                        assert_eq!(use_.edge(), cb);
                        assert_eq!(
                            use_.is_forward(),
                            forward ^ opposite_carrier ^ descending,
                            "ellipse={ellipse}, opposite={opposite_carrier}, descending={descending}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn closed_common_block_nurbs_direction_follows_carrier_and_signed_trim() {
    let mut topo = Topology::new();
    let ring = nurbs_circle(2.0, 5.0, 0.0);
    let seam = ring.evaluate(0.0);
    let v = topo.add_vertex(Vertex::new(seam, 1e-7));
    let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(ring.clone()));
    edge.set_trim(Some((0.0, 1.0)));
    let original = topo.add_edge(edge);
    for reversed_carrier in [false, true] {
        for descending in [false, true] {
            let curve = if reversed_carrier {
                ring.reversed()
            } else {
                ring.clone()
            };
            let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(curve));
            edge.set_trim(Some(if descending { (1.0, 0.0) } else { (0.0, 1.0) }));
            let replacement = topo.add_edge(edge);
            assert_eq!(
                closed_cb_edges_same_direction(&topo, original, replacement),
                Some(reversed_carrier == descending)
            );
        }
    }
    let missing_trim = topo.add_edge(Edge::new(v, v, EdgeCurve::NurbsCurve(ring)));
    assert_eq!(
        closed_cb_edges_same_direction(&topo, original, missing_trim),
        None
    );
    let degenerate_line = topo.add_edge(Edge::new(v, v, EdgeCurve::Line));
    assert_eq!(
        closed_cb_edges_same_direction(&topo, original, degenerate_line),
        None
    );
}

fn closed_wire(topo: &mut Topology, curve: EdgeCurve, seam: Point3, domain: (f64, f64)) -> WireId {
    let v = topo.add_vertex(Vertex::new(seam, 1e-7));
    let mut edge = Edge::with_tolerance(v, v, curve, Some(1e-7));
    edge.set_trim(Some(domain));
    let e = topo.add_edge(edge);
    topo.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap())
}

fn circle_wire(topo: &mut Topology, circle: &Circle3D) -> WireId {
    closed_wire(
        topo,
        EdgeCurve::Circle(circle.clone()),
        circle.evaluate(0.0),
        (0.0, TAU),
    )
}

fn z_plane(z: f64) -> FaceSurface {
    FaceSurface::Plane { normal: Z, d: z }
}

/// A disc cap of `radius` about `center` in its z plane, optionally holed.
fn disc(topo: &mut Topology, center: Point3, radius: f64, hole: Option<f64>) -> FaceId {
    let rim = Circle3D::new(center, Z, radius).unwrap();
    let outer = circle_wire(topo, &rim);
    let inner = hole
        .map(|r| {
            let c = Circle3D::new(center, Z, r).unwrap();
            vec![circle_wire(topo, &c)]
        })
        .unwrap_or_default();
    topo.add_face(Face::new(outer, inner, z_plane(center.z())))
}

fn square(topo: &mut Topology, half: f64) -> FaceId {
    let corners = [(-half, -half), (half, -half), (half, half), (-half, half)]
        .map(|(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7)));
    let edges = (0..4)
        .map(|i| {
            let e = topo.add_edge(Edge::new(corners[i], corners[(i + 1) % 4], EdgeCurve::Line));
            OrientedEdge::new(e, true)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    topo.add_face(Face::new(wire, vec![], z_plane(0.0)))
}

fn cylinder_face(
    topo: &mut Topology,
    origin: Point3,
    axis: remus_math::vec::Vec3,
    r: f64,
) -> FaceId {
    let surface = FaceSurface::Cylinder(CylindricalSurface::new(origin, axis, r).unwrap());
    let rim = Circle3D::new(origin, axis, r).unwrap();
    let wire = circle_wire(topo, &rim);
    topo.add_face(Face::new(wire, vec![], surface))
}

#[test]
fn equal_radius_cylinder_pairs_are_recognised_by_radius_alone() {
    let mut topo = Topology::new();
    let a = cylinder_face(&mut topo, Point3::new(0.0, 0.0, 0.0), Z, 1.5);
    let b = cylinder_face(
        &mut topo,
        Point3::new(4.0, -1.0, 2.0),
        remus_math::vec::Vec3::new(1.0, 0.0, 0.0),
        1.5,
    );
    let c = cylinder_face(&mut topo, Point3::new(0.0, 0.0, 0.0), Z, 1.8);
    let plane = square(&mut topo, 1.0);
    assert!(equal_radius_cylinder_pair(&topo, a, b));
    assert!(equal_radius_cylinder_pair(&topo, b, a));
    assert!(!equal_radius_cylinder_pair(&topo, a, c));
    assert!(!equal_radius_cylinder_pair(&topo, a, plane));
    assert!(!equal_radius_cylinder_pair(&topo, plane, a));
}

#[test]
fn a_cap_disc_is_a_plane_bounded_by_one_closed_circle() {
    let mut topo = Topology::new();
    let center = Point3::new(1.0, -2.0, 0.5);
    let cap = disc(&mut topo, center, 2.5, None);
    let circle = cap_disc_circle(&topo, cap).expect("a disc cap");
    assert!((circle.center() - center).length() < 1e-12);
    assert!((circle.radius() - 2.5).abs() < 1e-12);
    let holed = disc(&mut topo, center, 2.5, Some(1.0));
    assert!(
        cap_disc_circle(&topo, holed).is_some(),
        "the outer wire decides"
    );
    let sq = square(&mut topo, 1.0);
    assert!(cap_disc_circle(&topo, sq).is_none());
    let wall = cylinder_face(&mut topo, center, Z, 2.5);
    assert!(cap_disc_circle(&topo, wall).is_none());
}

#[test]
fn a_closed_section_is_inside_a_face_only_when_it_stays_within_its_extent() {
    let mut topo = Topology::new();
    let center = Point3::new(1.0, 1.0, 0.0);
    let cap = disc(&mut topo, center, 2.0, None);
    let tol = 1e-7;
    let circle = |c: Point3, n: remus_math::vec::Vec3, r: f64| {
        EdgeCurve::Circle(Circle3D::new(c, n, r).unwrap())
    };
    let inside = [
        circle(center, Z, 1.0),
        circle(center, Z, 2.0),
        circle(center, -Z, 1.99),
        circle(center + remus_math::vec::Vec3::new(0.5, -0.5, 0.0), Z, 1.0),
        EdgeCurve::Ellipse(Ellipse3D::new(center, Z, 1.8, 0.7).unwrap()),
    ];
    for curve in &inside {
        assert!(
            circle_inside_face(&topo, cap, curve, tol).unwrap(),
            "{curve:?} fits the cap"
        );
    }
    let outside = [
        circle(center, Z, 2.5),
        circle(center + remus_math::vec::Vec3::new(1.8, 0.0, 0.0), Z, 0.5),
        circle(center, remus_math::vec::Vec3::new(1.0, 0.0, 0.0), 1.0),
        circle(center + remus_math::vec::Vec3::new(0.0, 0.0, 0.3), Z, 1.0),
        EdgeCurve::Ellipse(Ellipse3D::new(center, Z, 2.6, 0.7).unwrap()),
        EdgeCurve::Line,
    ];
    for curve in &outside {
        assert!(
            !circle_inside_face(&topo, cap, curve, tol).unwrap(),
            "{curve:?} overhangs"
        );
    }
}

#[test]
fn a_closed_section_coincides_with_a_boundary_only_when_it_is_that_ring() {
    let mut topo = Topology::new();
    let center = Point3::new(-0.4, 0.3, 2.0);
    let cap = disc(&mut topo, center, 2.0, Some(0.75));
    let tol = 1e-7;
    let circle = |c: Point3, n: remus_math::vec::Vec3, r: f64| {
        EdgeCurve::Circle(Circle3D::new(c, n, r).unwrap())
    };
    for curve in [
        circle(center, Z, 2.0),
        circle(center, -Z, 2.0),
        // The hole's rim is a boundary too.
        circle(center, Z, 0.75),
    ] {
        assert!(
            closed_curve_coincides_with_boundary(&topo, cap, &curve, tol),
            "{curve:?}"
        );
    }
    for curve in [
        circle(center, Z, 1.2),
        circle(center + remus_math::vec::Vec3::new(1e-3, 0.0, 0.0), Z, 2.0),
        circle(center, remus_math::vec::Vec3::new(0.0, 0.1, 1.0), 2.0),
        EdgeCurve::Line,
    ] {
        assert!(
            !closed_curve_coincides_with_boundary(&topo, cap, &curve, tol),
            "{curve:?}"
        );
    }

    // An elliptical cap matches its own ellipse in either direction.
    let mut topo = Topology::new();
    let ellipse = Ellipse3D::new(center, Z, 3.0, 1.0).unwrap();
    let wire = closed_wire(
        &mut topo,
        EdgeCurve::Ellipse(ellipse.clone()),
        ellipse.evaluate(0.0),
        (0.0, TAU),
    );
    let cap = topo.add_face(Face::new(wire, vec![], z_plane(center.z())));
    assert!(closed_curve_coincides_with_boundary(
        &topo,
        cap,
        &EdgeCurve::Ellipse(Ellipse3D::new(center, -Z, 3.0, 1.0).unwrap()),
        tol
    ));
    assert!(!closed_curve_coincides_with_boundary(
        &topo,
        cap,
        &EdgeCurve::Ellipse(Ellipse3D::new(center, Z, 3.0, 1.1).unwrap()),
        tol
    ));
}

/// The two rims of a cylinder wall `z ∈ [z0, z1]` of radius `r` about the z
/// axis through `origin`, as the classifier's boundary arcs.
fn wall_rims(origin: Point3, r: f64, z0: f64, z1: f64) -> Vec<Option<BoundaryArc>> {
    [z0, z1]
        .into_iter()
        .map(|z| {
            let rim =
                Circle3D::new(origin + remus_math::vec::Vec3::new(0.0, 0.0, z), Z, r).unwrap();
            let seam = rim.evaluate(0.3);
            Some((
                EdgeCurve::Circle(rim),
                seam,
                seam,
                true,
                Some((0.3, 0.3 + TAU)),
                true,
            ))
        })
        .collect()
}

#[test]
fn a_generator_segment_is_in_a_wall_exactly_when_it_lies_between_the_rims() {
    let tol = 1e-7;
    // Radii on both sides of 1: the classifier's reach past each rim must
    // not depend on the radius being large or small.
    for r in [0.1, 5.0] {
        let origin = Point3::new(0.2, -0.6, 1.0);
        let (z0, z1) = (0.0, 2.0);
        let arcs = wall_rims(origin, r, z0, z1);
        let theta: f64 = 0.9;
        let on = |z: f64| origin + remus_math::vec::Vec3::new(r * theta.cos(), r * theta.sin(), z);
        // (from z, to z, lies in the wall band)
        for (a, b, inside) in [
            (0.9, 1.1, true),
            (1.1, 0.9, true),
            (0.2, 1.8, true),
            (z0, 1.0, true),
            (1.0, z1, true),
            (z0, z1, true),
            (2.5, 3.5, false),
            (-1.5, -0.5, false),
            (1.5, 2.5, false),
            (-0.5, 0.5, false),
            (-0.5, 2.5, false),
        ] {
            assert_eq!(
                segment_between_boundary_arcs(&arcs, on(a), on(b), tol, None),
                inside,
                "r = {r}: generator z {a} -> {b} against the band [{z0}, {z1}]"
            );
        }
        // A degenerate segment classifies as nothing.
        assert!(!segment_between_boundary_arcs(
            &arcs,
            on(1.0),
            on(1.0),
            tol,
            None
        ));
    }
}

/// A generator ending on a vertex a sub-tolerance step off the ruling still
/// reads as in the wall when its extension follows the wall's ruling. The
/// chord's own extension multiplies that step by the reach (the coaxial B7
/// cut's bore-wall ruling, 1.05 long from the bottom rim to a hole vertex
/// 3e-8 off it, passed 1.2e-7 beside the top rim 4 high), so it reads as
/// outside and the wall loses the section bounding the cut.
#[test]
fn a_generator_extends_along_the_ruling_not_its_noisy_chord() {
    let tol = 1e-7;
    let origin = Point3::new(5.0, 5.0, 0.0);
    let (r, z0, z1) = (2.0, 0.0, 4.0);
    let arcs = wall_rims(origin, r, z0, z1);
    let theta: f64 = std::f64::consts::FRAC_PI_3;
    let radial = remus_math::vec::Vec3::new(theta.cos(), theta.sin(), 0.0);
    let tangent = remus_math::vec::Vec3::new(-theta.sin(), theta.cos(), 0.0);
    let on = |z: f64| origin + radial * r + remus_math::vec::Vec3::new(0.0, 0.0, z);
    let axis = Some(Z);
    // From the bottom rim to a vertex 3e-8 off the ruling, radially (a
    // tangential step keeps the extension on the rim circle to first order).
    let (a, b) = (on(z0), on(1.05) + radial * 3e-8);
    assert!(
        !segment_between_boundary_arcs(&arcs, a, b, tol, None),
        "the chord's own extension misses the top rim"
    );
    assert!(segment_between_boundary_arcs(&arcs, a, b, tol, axis));
    assert!(segment_between_boundary_arcs(&arcs, b, a, tol, axis));
    // Controls: the ruling extension changes no in/out reading of an exact
    // generator, and a chord leaving the ruling by more than its endpoints'
    // tolerance keeps its own extension.
    for (za, zb, inside) in [
        (0.9, 1.1, true),
        (z0, z1, true),
        (2.5, 3.5, true),
        (4.5, 5.5, false),
        (-1.5, -0.5, false),
        (3.5, 4.5, false),
    ] {
        assert_eq!(
            segment_between_boundary_arcs(&arcs, on(za), on(zb), tol, axis),
            inside,
            "generator z {za} -> {zb}"
        );
    }
    let slanted = on(1.05) + tangent * 1e-3;
    assert_eq!(
        segment_between_boundary_arcs(&arcs, a, slanted, tol, axis),
        segment_between_boundary_arcs(&arcs, a, slanted, tol, None)
    );
}

// ── Winding-loop ordering: fmod-free wrap and nearest-sample fold ─────────

/// The wrap `loops_strictly_ordered` and `compute_winding_loop_cuts` used
/// before the fmod-free path, kept verbatim as the bit-identity oracle.
fn wrap_reference(d: f64) -> f64 {
    (d + PI).rem_euclid(TAU) - PI
}

/// The nearest-sample lookup as it was: `min_by`, both keys per comparison.
fn nearest_v_reference(s: &[(f64, f64)], u: f64) -> Option<f64> {
    s.iter()
        .min_by(|a, b| {
            wrap_reference(a.0 - u)
                .abs()
                .partial_cmp(&wrap_reference(b.0 - u).abs())
                .unwrap_or(std::cmp::Ordering::Equal)
        })
        .map(|&(_, v)| v)
}

fn loops_strictly_ordered_reference(lo: &[(f64, f64)], hi: &[(f64, f64)], gap: f64) -> bool {
    lo.iter()
        .all(|&(u, v)| nearest_v_reference(hi, u).is_some_and(|h| h - v > gap))
        && hi
            .iter()
            .all(|&(u, v)| nearest_v_reference(lo, u).is_some_and(|l| v - l > gap))
}

fn bits(v: Option<f64>) -> Option<u64> {
    v.map(f64::to_bits)
}

#[test]
fn rem_tau_fast_takes_exactly_its_three_ranges_and_matches_rem_euclid() {
    let two_tau = 2.0 * TAU;
    // (x, whether the fmod-free path may answer it)
    let table = [
        (-two_tau.next_up(), false),
        (-two_tau, false),
        (-TAU.next_up(), false),
        (-TAU, false),
        (-TAU.next_down(), true),
        (-PI, true),
        (-5e-324, true),
        (0.0_f64.next_down(), true),
        (-0.0, true),
        (0.0, true),
        (5e-324, true),
        (PI, true),
        (TAU.next_down(), true),
        (TAU, true),
        (TAU.next_up(), true),
        (3.0 * PI, true),
        (10.0, true),
        (two_tau.next_down(), true),
        (two_tau, false),
        (two_tau.next_up(), false),
        (3.0 * TAU, false),
        (1e300, false),
        (-1e300, false),
        (f64::INFINITY, false),
        (f64::NEG_INFINITY, false),
        (f64::NAN, false),
    ];
    for (x, fast) in table {
        let got = rem_tau_fast(x);
        assert_eq!(got.is_some(), fast, "x = {x:e}: fast path taken");
        if let Some(r) = got {
            let want = x.rem_euclid(TAU);
            assert_eq!(r.to_bits(), want.to_bits(), "x = {x:e}: {r:e} vs {want:e}");
        }
    }
    // Why -TAU stays out: the exact answer there is a NEGATIVE zero.
    assert_eq!((-TAU).rem_euclid(TAU).to_bits(), (-0.0_f64).to_bits());
    assert_eq!(two_tau.rem_euclid(TAU).to_bits(), 0.0_f64.to_bits());
}

#[test]
fn wrap_pi_exact_matches_the_rem_euclid_wrap_at_every_branch_point() {
    // `PI + PI == TAU` and `3·PI + PI == 2·TAU` exactly, so these reach the
    // branch points through `d` itself.
    let mut ds = vec![-0.0, 0.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY];
    for base in [
        -3.0 * PI,
        -TAU - PI,
        -TAU,
        -PI,
        0.0,
        PI,
        TAU,
        3.0 * PI,
        2.0 * TAU,
        3.0 * TAU,
        -3.0 * TAU,
    ] {
        ds.extend([base.next_down(), base, base.next_up()]);
    }
    for d in ds {
        assert_eq!(
            wrap_pi_exact(d).to_bits(),
            wrap_reference(d).to_bits(),
            "d = {d:e}"
        );
    }
}

#[test]
fn nearest_v_keeps_the_first_of_equally_near_samples() {
    type Case<'a> = (&'a [(f64, f64)], f64, Option<f64>);
    let cases: [Case; 9] = [
        (&[], 1.0, None),
        // Repeated u: the first one.
        (&[(1.0, 10.0), (1.0, 20.0)], 1.0, Some(10.0)),
        // 0.5 either side of u = 1 (both wraps exact): the first one.
        (&[(0.5, 1.0), (1.5, 2.0)], 1.0, Some(1.0)),
        (&[(1.5, 2.0), (0.5, 1.0)], 1.0, Some(2.0)),
        // A strictly nearer later sample wins.
        (&[(0.5, 1.0), (1.25, 2.0), (0.75, 3.0)], 1.0, Some(2.0)),
        // Exactly half a turn either way: a tie.
        (&[(PI, 1.0), (-PI, 2.0)], 0.0, Some(1.0)),
        // A NaN key first never gives way; a later NaN is passed over.
        (&[(f64::NAN, 1.0), (0.0, 2.0)], 0.0, Some(1.0)),
        (&[(1.0, 1.0), (f64::NAN, 2.0), (0.125, 3.0)], 0.0, Some(3.0)),
        // Round the seam: 6.25 is 0.033 short of a turn from 0.
        (&[(1.0, 1.0), (6.25, 2.0)], 0.0, Some(2.0)),
    ];
    for (samples, u, want) in cases {
        assert_eq!(
            bits(nearest_v(samples, u)),
            bits(want),
            "{samples:?} at {u}"
        );
        assert_eq!(
            bits(nearest_v(samples, u)),
            bits(nearest_v_reference(samples, u)),
            "{samples:?} at {u}"
        );
    }
    // The seam pair u = 0 / u = TAU in both orders.
    for u in [0.0, TAU, 1e-9, TAU - 1e-9] {
        for s in [[(0.0, 1.0), (TAU, 2.0)], [(TAU, 2.0), (0.0, 1.0)]] {
            assert_eq!(bits(nearest_v(&s, u)), bits(nearest_v_reference(&s, u)));
        }
    }
}

#[test]
fn loops_strictly_ordered_needs_more_than_gap_in_both_directions() {
    let flat = |v: f64| [(0.0, v), (2.0, v), (4.0, v)];
    assert!(loops_strictly_ordered(&flat(0.0), &flat(1.0), 0.5));
    assert!(!loops_strictly_ordered(&flat(1.0), &flat(0.0), 0.5));
    assert!(!loops_strictly_ordered(&flat(0.0), &flat(1.0), 1.0));
    assert!(!loops_strictly_ordered(&flat(0.0), &[], 0.5));

    // Only `hi`'s third sample sits exactly `gap` above its nearest `lo`
    // sample: the lo -> hi scan passes and the hi -> lo scan decides.
    let lo = [(0.0, 0.0), (1.0, 0.5)];
    let hi = [(0.0, 2.0), (1.0, 2.0), (2.0, 1.5)];
    assert!(!loops_strictly_ordered(&lo, &hi, 1.0));
    assert!(loops_strictly_ordered(&lo, &hi, 0.75));
    // And the mirror image: only lo -> hi meets exactly `gap`.
    let lo = [(0.0, 0.0), (1.0, 0.0), (2.0, 0.5)];
    let hi = [(0.0, 2.0), (1.0, 1.5)];
    assert!(!loops_strictly_ordered(&lo, &hi, 1.0));
    assert!(loops_strictly_ordered(&lo, &hi, 0.75));
}

/// Angles from a pool that forces ties (the seam from both sides, half turns,
/// repeats, dyadic steps whose wraps are exact) mixed with arbitrary ones.
fn tie_angle() -> impl Strategy<Value = f64> {
    prop_oneof![
        prop::sample::select(vec![0.0, -0.0, TAU, PI, -PI, 0.5, 1.0, 1.5, 3.0, 6.0]),
        -TAU..2.0 * TAU,
    ]
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(512))]
    #[test]
    fn wrap_pi_exact_is_the_rem_euclid_wrap(d in -3.0 * TAU..3.0 * TAU) {
        prop_assert_eq!(wrap_pi_exact(d).to_bits(), wrap_reference(d).to_bits());
    }

    #[test]
    fn nearest_v_is_the_min_by_choice(
        samples in prop::collection::vec((tie_angle(), -4.0f64..4.0), 0..24),
        u in tie_angle(),
    ) {
        prop_assert_eq!(bits(nearest_v(&samples, u)), bits(nearest_v_reference(&samples, u)));
    }

    #[test]
    fn loops_strictly_ordered_is_the_min_by_verdict(
        lo in prop::collection::vec((tie_angle(), -1.0f64..1.0), 0..16),
        hi in prop::collection::vec((tie_angle(), -1.0f64..3.0), 0..16),
        gap in prop::sample::select(vec![0.0, 1e-5, 0.5, 1.0]),
    ) {
        prop_assert_eq!(
            loops_strictly_ordered(&lo, &hi, gap),
            loops_strictly_ordered_reference(&lo, &hi, gap)
        );
    }
}

// ── Winding-loop cuts ─────────────────────────────────────────────────────

/// The exact rational quadratic circle of radius `r` about the z axis at
/// height `z`: nine control points from world angle `phi`, corner weights
/// `√2/2`, and the last point the first one bit for bit.
fn nurbs_circle(r: f64, z: f64, phi: f64) -> NurbsCurve {
    use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4, SQRT_2};
    let mut points: Vec<Point3> = (0..9)
        .map(|k| {
            let theta = phi + f64::from(k) * FRAC_PI_4;
            let s = if k % 2 == 0 { r } else { r * SQRT_2 };
            Point3::new(s * theta.cos(), s * theta.sin(), z)
        })
        .collect();
    points[8] = points[0];
    let weights = (0..9)
        .map(|k| if k % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 })
        .collect();
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsCurve::new(2, knots, points, weights).unwrap()
}

/// A z-axis cylinder wall of radius `r` and height 4 whose seam generator
/// stands at world angle `seam_phi`, each loop of `loops` (height, start
/// angle) sectioning it against a plane face, and the wall's surface.
fn winding_fixture(
    r: f64,
    seam_phi: f64,
    loops: &[(f64, f64)],
) -> (Topology, GfaArena, CylindricalSurface) {
    let mut topo = Topology::new();
    let cyl = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Z, r).unwrap();
    let foot = Point3::new(r * seam_phi.cos(), r * seam_phi.sin(), 0.0);
    let head = foot + remus_math::vec::Vec3::new(0.0, 0.0, 4.0);
    let (v0, v1) = (
        topo.add_vertex(Vertex::new(foot, 1e-7)),
        topo.add_vertex(Vertex::new(head, 1e-7)),
    );
    let rim = |topo: &mut Topology, v, z: f64| {
        let c = Circle3D::new(Point3::new(0.0, 0.0, z), Z, r).unwrap();
        topo.add_edge(Edge::with_tolerance(v, v, EdgeCurve::Circle(c), Some(1e-7)))
    };
    let bottom = rim(&mut topo, v0, 0.0);
    let top = rim(&mut topo, v1, 4.0);
    let seam = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
    let wire = Wire::new(
        vec![
            OrientedEdge::new(bottom, true),
            OrientedEdge::new(seam, true),
            OrientedEdge::new(top, false),
            OrientedEdge::new(seam, false),
        ],
        true,
    )
    .unwrap();
    let wire = topo.add_wire(wire);
    let wall = topo.add_face(Face::new(wire, vec![], FaceSurface::Cylinder(cyl.clone())));
    let plane = square(&mut topo, 1.0);

    let mut arena = GfaArena::new();
    for &(z, phi) in loops {
        let curve = nurbs_circle(r, z, phi);
        arena.curves.push(crate::ds::IntersectionCurveDS {
            bbox: curve.aabb(),
            curve: EdgeCurve::NurbsCurve(curve),
            face_a: wall,
            face_b: plane,
            pave_blocks: vec![],
            t_range: (0.0, 1.0),
            paved: false,
        });
    }
    (topo, arena, cyl)
}

#[test]
fn winding_loops_are_cut_on_the_seam_and_two_more_meridians() {
    let (r, seam_phi) = (2.0, 0.4);
    // The lower loop starts ON the seam generator (its first and last samples
    // project exactly onto the seam meridian, so that meridian has no strict
    // bracket and takes the on-sample fallback); the upper one starts a
    // radian past it and brackets all three meridians.
    let (topo, arena, cyl) =
        winding_fixture(r, seam_phi, &[(3.0, seam_phi + 1.0), (1.0, seam_phi)]);
    let cuts = compute_winding_loop_cuts(&topo, &arena, Tolerance::new());

    let seam_u = cyl
        .project_point(Point3::new(r * seam_phi.cos(), r * seam_phi.sin(), 0.0))
        .0;
    let mut want = Vec::new();
    // Lower loop first: the loops are taken in ascending v.
    for z in [1.0, 3.0] {
        for k in 0..3 {
            want.push(cyl.evaluate(seam_u + f64::from(k) * TAU / 3.0, z));
        }
    }
    assert_eq!(cuts.len(), want.len(), "{cuts:?}");
    for (got, want) in cuts.iter().zip(&want) {
        assert!((*got - *want).length() < 1e-9, "{got:?} vs {want:?}");
    }
}

#[test]
fn winding_loops_closer_than_the_gap_are_not_cut() {
    let tol = Tolerance::new();
    let gap = 100.0 * tol.linear;
    // Parallel but only half the gap apart: no band between them.
    let (topo, arena, _) = winding_fixture(2.0, 0.4, &[(1.0, 0.4), (1.0 + 0.5 * gap, 1.4)]);
    assert!(compute_winding_loop_cuts(&topo, &arena, tol).is_empty());
    // A lone separator is left to the chain-band path.
    let (topo, arena, _) = winding_fixture(2.0, 0.4, &[(1.0, 0.4)]);
    assert!(compute_winding_loop_cuts(&topo, &arena, tol).is_empty());
    // Twice the gap apart, they are cut.
    let (topo, arena, _) = winding_fixture(2.0, 0.4, &[(1.0, 0.4), (1.0 + 2.0 * gap, 1.4)]);
    assert_eq!(compute_winding_loop_cuts(&topo, &arena, tol).len(), 6);
}

// ── Winding-loop presplit: the reach-box gate ─────────────────────────────

/// `presplit_closed_winding_loops` as it was before the reach-box gate,
/// kept verbatim (every cut projected) as the bit-identity oracle.
fn presplit_closed_winding_loops_reference(
    sections: &[SectionEdge],
    cuts: &[Point3],
    surface: &FaceSurface,
    rank: Rank,
    wire_pts: &[Point3],
    tol: f64,
) -> Result<Vec<SectionEdge>, AlgoError> {
    use remus_math::traits::ParametricCurve;

    let weld = tol * 100.0;
    let mut out = Vec::with_capacity(sections.len() + cuts.len());
    for s in sections {
        let EdgeCurve::NurbsCurve(nurbs) = &s.curve_3d else {
            out.push(s.clone());
            continue;
        };
        if (s.start - s.end).length() > weld {
            out.push(s.clone());
            continue;
        }
        let (d0, d1) = ParametricCurve::domain(nurbs);
        let margin = (d1 - d0) * 1e-6;
        let mut ts: Vec<f64> = cuts
            .iter()
            .filter_map(|p| {
                let hit =
                    remus_math::nurbs::projection::project_point_to_curve(nurbs, *p, 1e-9).ok()?;
                (hit.distance <= weld && hit.parameter > d0 + margin && hit.parameter < d1 - margin)
                    .then_some(hit.parameter)
            })
            .collect();
        ts.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        ts.dedup_by(|a, b| (*a - *b).abs() < margin);
        if ts.len() < 2 {
            out.push(s.clone());
            continue;
        }
        let bounds: Vec<f64> = std::iter::once(d0).chain(ts).chain([d1]).collect();
        let Some(pieces) = split_nurbs_at(nurbs, &bounds) else {
            out.push(s.clone());
            continue;
        };
        for sub in pieces {
            let (a0, a1) = ParametricCurve::domain(&sub);
            let (start, end) = (
                ParametricCurve::evaluate(&sub, a0),
                ParametricCurve::evaluate(&sub, a1),
            );
            let curve_3d = EdgeCurve::NurbsCurve(sub);
            let pcurve = crate::builder::pcurve_compute::compute_pcurve_on_surface_in_domain(
                &curve_3d,
                start,
                end,
                (a0, a1),
                surface,
                wire_pts,
                None,
            )?;
            let mut piece = s.clone();
            piece.curve_3d = curve_3d;
            piece.trim = Some((a0, a1));
            piece.start = start;
            piece.end = end;
            match rank {
                Rank::A => piece.pcurve_a = pcurve,
                Rank::B => piece.pcurve_b = pcurve,
            }
            piece.start_uv_a = None;
            piece.end_uv_a = None;
            piece.start_uv_b = None;
            piece.end_uv_b = None;
            piece.pave_block_id = None;
            out.push(piece);
        }
    }
    Ok(out)
}

/// A closed clamped NURBS loop of `degree` round `center`: one control
/// point per weight, spread over a wobbly, warped ring of `radius`, the
/// last one the first again so the curve closes exactly.
fn closed_loop(
    degree: usize,
    center: Point3,
    radius: f64,
    weights: &[f64],
    wobble: &[f64],
) -> NurbsCurve {
    let n = weights.len();
    let ring = n - 1;
    #[allow(clippy::cast_precision_loss)]
    let mut points: Vec<Point3> = (0..n)
        .map(|i| {
            let theta = TAU * i as f64 / ring as f64;
            let s = radius * (1.0 + wobble[i % wobble.len()]);
            center
                + remus_math::vec::Vec3::new(
                    s * theta.cos(),
                    s * theta.sin(),
                    0.3 * radius * (2.0 * theta).sin(),
                )
        })
        .collect();
    points[ring] = points[0];
    let inner = n - degree - 1;
    #[allow(clippy::cast_precision_loss)]
    let knots = std::iter::repeat_n(0.0, degree + 1)
        .chain((1..=inner).map(|k| k as f64 / (inner + 1) as f64))
        .chain(std::iter::repeat_n(1.0, degree + 1))
        .collect();
    NurbsCurve::new(degree, knots, points, weights.to_vec()).unwrap()
}

fn closed_section(curve: NurbsCurve) -> SectionEdge {
    use remus_math::curves2d::{Curve2D, Line2D};
    let line = || {
        Curve2D::Line(
            Line2D::new(
                remus_math::vec::Point2::new(0.0, 0.0),
                remus_math::vec::Vec2::new(1.0, 0.0),
            )
            .unwrap(),
        )
    };
    let (start, end) = (curve.evaluate(0.0), curve.evaluate(1.0));
    SectionEdge {
        curve_3d: EdgeCurve::NurbsCurve(curve),
        trim: Some((0.0, 1.0)),
        pcurve_a: line(),
        pcurve_b: line(),
        start,
        end,
        start_uv_a: None,
        end_uv_a: None,
        start_uv_b: None,
        end_uv_b: None,
        target_face: None,
        pave_block_id: Some(7),
    }
}

/// Run the gated presplit and the ungated reference on the same input and
/// require the same sections, every float compared through its `Debug`
/// form (shortest round-trip, so equal text is equal bits).
fn assert_presplit_matches_reference(sections: &[SectionEdge], cuts: &[Point3], tol: f64) {
    let surface = FaceSurface::Plane { normal: Z, d: 0.0 };
    let wire_pts = [
        Point3::new(-1.0, -1.0, 0.0),
        Point3::new(1.0, -1.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
    ];
    for rank in [Rank::A, Rank::B] {
        let got = presplit_closed_winding_loops(sections, cuts, &surface, rank, &wire_pts, tol);
        let want =
            presplit_closed_winding_loops_reference(sections, cuts, &surface, rank, &wire_pts, tol);
        assert_eq!(format!("{got:?}"), format!("{want:?}"));
    }
}

#[test]
fn weld_reach_box_is_the_control_box_grown_by_two_welds_and_rounding_slack() {
    let weld = 1e-5;
    for (degree, center) in [
        (2, Point3::new(0.0, 0.0, 0.0)),
        (3, Point3::new(-1e6, 2.5, 3e5)),
        (5, Point3::new(4.0, -7.0, 1e-3)),
    ] {
        let curve = closed_loop(
            degree,
            center,
            2.0,
            &[1.0, 0.2, 5.0, 0.7, 1.3, 2.0, 0.4, 1.0],
            &[0.0, 0.1, -0.15],
        );
        let pts = curve.control_points();
        let lo = |f: fn(&Point3) -> f64| pts.iter().map(f).fold(f64::INFINITY, f64::min);
        let hi = |f: fn(&Point3) -> f64| pts.iter().map(f).fold(f64::NEG_INFINITY, f64::max);
        let (min, max) = (
            [lo(|p| p.x()), lo(|p| p.y()), lo(|p| p.z())],
            [hi(|p| p.x()), hi(|p| p.y()), hi(|p| p.z())],
        );
        let scale = min.iter().chain(&max).fold(0.0_f64, |m, c| m.max(c.abs()));
        #[allow(clippy::cast_precision_loss)]
        let grow = 2.0 * weld + 1e-9 * (1.0 + scale) * (degree + 1) as f64;
        // Never tighter than two welds plus 1e-9 per unit of coordinate.
        assert!(grow >= 2.0 * weld + 1e-9 * (1.0 + scale));
        let b = weld_reach_box(&curve, weld).expect("a validated curve is certified");
        let got = [
            b.min.x(),
            b.min.y(),
            b.min.z(),
            b.max.x(),
            b.max.y(),
            b.max.z(),
        ];
        let want = [
            min[0] - grow,
            min[1] - grow,
            min[2] - grow,
            max[0] + grow,
            max[1] + grow,
            max[2] + grow,
        ];
        for (g, w) in got.iter().zip(&want) {
            assert_eq!(
                g.to_bits(),
                w.to_bits(),
                "degree {degree}: {got:?} vs {want:?}"
            );
        }
    }
}

#[test]
fn weld_reach_box_refuses_weight_ratios_past_1e100() {
    let at = |w: f64| {
        closed_loop(
            2,
            Point3::new(0.0, 0.0, 0.0),
            1.0,
            &[1.0, w, 1.0, 1.0, 1.0],
            &[0.0],
        )
    };
    assert!(weld_reach_box(&at(1e-100), 1e-5).is_some());
    assert!(weld_reach_box(&at(1e-100_f64.next_down()), 1e-5).is_none());
    assert!(weld_reach_box(&at(1e-300), 1e-5).is_none());
}

#[test]
fn far_cuts_are_skipped_and_the_split_is_unchanged() {
    let tol = 1e-7;
    let weld = 100.0 * tol;
    let weights = [1.0, 0.6, 1.4, 1.0, 0.8, 1.2, 1.0];
    let a = closed_loop(3, Point3::new(-3.0, 0.0, 0.0), 1.0, &weights, &[0.0, 0.05]);
    let b = closed_loop(3, Point3::new(3.0, 0.0, 0.0), 1.0, &weights, &[0.0, 0.05]);
    let mut cuts: Vec<Point3> = [0.2, 0.5, 0.8].iter().map(|&t| a.evaluate(t)).collect();
    cuts.extend([0.3, 0.6, 0.9].iter().map(|&t| b.evaluate(t)));
    // Exactly one weld out from `a` along x at its outermost control point:
    // inside the reach box, so projected (and kept or not as before).
    let reach = weld_reach_box(&a, weld).unwrap();
    let rim = a
        .control_points()
        .iter()
        .copied()
        .fold(
            a.control_points()[0],
            |m, p| if p.x() < m.x() { p } else { m },
        );
    cuts.push(rim - remus_math::vec::Vec3::new(weld, 0.0, 0.0));
    // Just inside and just outside a reach-box corner the curve never nears.
    let step = remus_math::vec::Vec3::new(1e-12, 1e-12, 1e-12);
    cuts.extend([reach.min + step, reach.min - step, reach.max + step]);

    let sections = [closed_section(a), closed_section(b)];
    let out = presplit_closed_winding_loops(
        &sections,
        &cuts,
        &FaceSurface::Plane { normal: Z, d: 0.0 },
        Rank::A,
        &[],
        tol,
    )
    .unwrap();
    // Each loop opens at its own three cuts into four arcs.
    assert_eq!(out.len(), 8, "{out:?}");
    assert_presplit_matches_reference(&sections, &cuts, tol);
}

/// Strategy: 2..=4 closed loops (degree 2..=5, weights 0.2..5) laid out
/// apart, overlapping, or near 1e6, and cuts on them, within a weld of
/// them, and hugging their reach boxes from both sides.
fn presplit_case() -> impl Strategy<Value = (Vec<SectionEdge>, Vec<Point3>)> {
    let one_loop = (
        2usize..=5,
        prop::collection::vec(0.2f64..5.0, 9),
        prop::collection::vec(-0.2f64..0.2, 3),
        0.5f64..3.0,
        prop::collection::vec(0.02f64..0.98, 1..5),
        prop::collection::vec((-1.0f64..1.0, -1.0f64..1.0, -1.0f64..1.0), 3),
    );
    (
        prop::collection::vec(one_loop, 2..=4),
        prop::sample::select(vec![0.0, 2.0, 40.0]),
        prop::sample::select(vec![0.0, 1e6]),
    )
        .prop_map(|(loops, spacing, offset)| {
            let weld = 1e-5;
            let mut sections = Vec::new();
            let mut cuts = Vec::new();
            for (i, (degree, weights, wobble, radius, ts, dirs)) in loops.into_iter().enumerate() {
                #[allow(clippy::cast_precision_loss)]
                let center = Point3::new(offset + spacing * i as f64, 0.5 * i as f64, -offset);
                let n = (degree + 3).min(weights.len());
                let curve = closed_loop(degree, center, radius, &weights[..n], &wobble);
                for &t in &ts {
                    cuts.push(curve.evaluate(t));
                }
                for (k, &(x, y, z)) in dirs.iter().enumerate() {
                    let d = remus_math::vec::Vec3::new(x, y, z);
                    let Ok(d) = d.normalize() else { continue };
                    let p = curve.evaluate(ts[k % ts.len()]);
                    cuts.push(p + d * (0.9 * weld));
                    cuts.push(p + d * (3.0 * weld));
                }
                if let Some(b) = weld_reach_box(&curve, weld) {
                    let s = remus_math::vec::Vec3::new(1e-11, 1e-11, 1e-11) * (1.0 + offset);
                    cuts.extend([b.min + s, b.min - s, b.max - s, b.max + s]);
                }
                sections.push(closed_section(curve));
            }
            (sections, cuts)
        })
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(48))]
    #[test]
    fn the_reach_box_gate_never_changes_a_presplit((sections, cuts) in presplit_case()) {
        assert_presplit_matches_reference(&sections, &cuts, 1e-7);
    }
}

/// Every face carries every loop's cuts. With the gate, L disjoint loops
/// project 3 cuts each — 3L — instead of all 3L cuts each — 3L².
#[test]
fn scaling_winding_cut_projections_stay_linear_in_the_loop_count() {
    let weights = [1.0, 0.6, 1.4, 1.0, 0.8, 1.2, 1.0];
    for loops in [1usize, 2, 4, 8] {
        let mut sections = Vec::new();
        let mut cuts = Vec::new();
        for i in 0..loops {
            #[allow(clippy::cast_precision_loss)]
            let center = Point3::new(5.0 * i as f64, 0.0, 0.0);
            let curve = closed_loop(3, center, 1.0, &weights, &[0.0, 0.05]);
            cuts.extend([0.2, 0.5, 0.8].iter().map(|&t| curve.evaluate(t)));
            sections.push(closed_section(curve));
        }
        let _ = crate::perf::take_winding_cut_projections();
        let out = presplit_closed_winding_loops(
            &sections,
            &cuts,
            &FaceSurface::Plane { normal: Z, d: 0.0 },
            Rank::A,
            &[],
            1e-7,
        )
        .unwrap();
        assert_eq!(out.len(), 4 * loops);
        assert_eq!(
            crate::perf::take_winding_cut_projections(),
            3 * loops as u64
        );
    }
}

fn dedup_section(
    curve: EdgeCurve,
    trim: Option<(f64, f64)>,
    ends: (Point3, Point3),
) -> SectionEdge {
    use remus_math::curves2d::{Curve2D, Line2D};
    let line = || {
        Curve2D::Line(
            Line2D::new(
                remus_math::vec::Point2::new(0.0, 0.0),
                remus_math::vec::Vec2::new(1.0, 0.0),
            )
            .unwrap(),
        )
    };
    SectionEdge {
        curve_3d: curve,
        trim,
        pcurve_a: line(),
        pcurve_b: line(),
        start: ends.0,
        end: ends.1,
        start_uv_a: None,
        end_uv_a: None,
        start_uv_b: None,
        end_uv_b: None,
        target_face: None,
        pave_block_id: None,
    }
}

/// The arc of the circle about `center` (normal +Z, radius `r`) over `trim`.
fn dedup_arc(center: Point3, r: f64, trim: (f64, f64)) -> SectionEdge {
    let circle = Circle3D::new(center, Z, r).unwrap();
    let ends = (circle.evaluate(trim.0), circle.evaluate(trim.1));
    dedup_section(EdgeCurve::Circle(circle), Some(trim), ends)
}

/// Concentric semicircles (a notched hollow tube's two trimmed walls meeting
/// a planar cutter) share their chord line, and the inner chord lies inside
/// the outer one. They are different curves: neither may be deleted, in
/// either order.
#[test]
fn concentric_semicircles_sharing_a_chord_line_both_survive_dedup() {
    let center = Point3::new(0.0, 0.0, 0.0);
    let inner = dedup_arc(center, 1.0, (0.0, PI));
    let outer = dedup_arc(center, 2.0, (0.0, PI));
    // The oracle's premise: the chords are collinear and nested.
    let (di, dout) = (inner.end - inner.start, outer.end - outer.start);
    assert!(di.cross(dout).length() < 1e-12);
    assert!((inner.start - center).cross(dout).length() < 1e-12);
    for order in [[inner.clone(), outer.clone()], [outer, inner]] {
        let mut sections = order.to_vec();
        dedup_collinear_sections(&mut sections, 1e-7);
        assert_eq!(sections.len(), 2, "a distinct curved section was deleted");
    }
}

/// Controls: a segment nested in a longer collinear segment, and a straight
/// NURBS nested in a longer one, are redundant subsets and go; disjoint arcs
/// of one circle both stay.
#[test]
fn nested_sections_on_one_carrier_still_dedup() {
    let o = Point3::new(0.0, 0.0, 0.0);
    let segment = |a: f64, b: f64| {
        dedup_section(
            EdgeCurve::Line,
            None,
            (Point3::new(a, 0.0, 0.0), Point3::new(b, 0.0, 0.0)),
        )
    };
    let mut lines = vec![segment(1.0, 2.0), segment(0.0, 4.0)];
    dedup_collinear_sections(&mut lines, 1e-7);
    assert_eq!(lines.len(), 1);
    assert!((lines[0].end.x() - 4.0).abs() < 1e-12);

    // A straight degree-1 NURBS nested in a longer one on the same line: a
    // curved representation of a real subset, still removed.
    let straight = |a: f64, b: f64| {
        let n = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(a, 1.0, 0.0), Point3::new(b, 1.0, 0.0)],
            vec![1.0, 1.0],
        )
        .unwrap();
        dedup_section(
            EdgeCurve::NurbsCurve(n),
            Some((0.0, 1.0)),
            (Point3::new(a, 1.0, 0.0), Point3::new(b, 1.0, 0.0)),
        )
    };
    let mut nested = vec![straight(0.0, 4.0), straight(1.0, 2.0)];
    dedup_collinear_sections(&mut nested, 1e-7);
    assert_eq!(nested.len(), 1);
    assert!((nested[0].end.x() - 4.0).abs() < 1e-12);

    let mut disjoint = vec![dedup_arc(o, 2.0, (0.0, 1.0)), dedup_arc(o, 2.0, (PI, 4.0))];
    dedup_collinear_sections(&mut disjoint, 1e-7);
    assert_eq!(disjoint.len(), 2);
}

/// A degree-1 NURBS section with unit weights in the XY plane.
fn polyline_section(knots: Vec<f64>, points: Vec<Point3>, trim: (f64, f64)) -> SectionEdge {
    let weights = vec![1.0; points.len()];
    let n = NurbsCurve::new(1, knots, points, weights).unwrap();
    let ends = (n.evaluate(trim.0), n.evaluate(trim.1));
    dedup_section(EdgeCurve::NurbsCurve(n), Some(trim), ends)
}

/// Review counterexample: a section with a 0.125 bump only 1/32 wide in
/// parameter, whose chord and every sample at k/16 lie on the longer
/// straight section. It is a different curve; no sampling density decides
/// that, so it must survive.
#[test]
fn a_narrow_nurbs_bump_on_a_nested_chord_survives_dedup() {
    let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let outer = polyline_section(
        vec![0.0, 0.0, 1.0, 1.0],
        vec![p(0.0, 0.0), p(4.0, 0.0)],
        (0.0, 1.0),
    );
    let inner = polyline_section(
        vec![0.0, 0.0, 1.0 / 64.0, 1.0 / 32.0, 3.0 / 64.0, 1.0, 1.0],
        vec![
            p(1.0, 0.0),
            p(65.0 / 64.0, 0.0),
            p(33.0 / 32.0, 1.0 / 8.0),
            p(67.0 / 64.0, 0.0),
            p(2.0, 0.0),
        ],
        (0.0, 1.0),
    );
    // The oracle's premise: the bump peaks 0.125 off the outer line.
    let EdgeCurve::NurbsCurve(n) = &inner.curve_3d else {
        unreachable!()
    };
    assert!((n.evaluate(1.0 / 32.0).y() - 0.125).abs() < 1e-12);
    for order in [[inner.clone(), outer.clone()], [outer, inner]] {
        let mut sections = order.to_vec();
        dedup_collinear_sections(&mut sections, 1e-7);
        assert_eq!(sections.len(), 2, "a distinct NURBS section was deleted");
    }
}

/// Review counterexample: a straight section lying on the TRIMMED span of a
/// longer NURBS section (the span runs 4 -> 0 along x; the excluded part of
/// the carrier runs 1 -> 4) is a genuine subset and is removed, although
/// the carrier's global foot of its start lies in the excluded part.
#[test]
fn a_straight_subset_of_a_trimmed_nurbs_span_is_deduped() {
    let p = |x: f64| Point3::new(x, 0.0, 0.0);
    let outer = polyline_section(
        vec![0.0, 0.0, 1.0, 2.0, 2.0],
        vec![p(1.0), p(4.0), p(0.0)],
        (1.0, 2.0),
    );
    assert!((outer.start - p(4.0)).length() < 1e-12 && (outer.end - p(0.0)).length() < 1e-12);
    let inner = polyline_section(vec![0.0, 0.0, 1.0, 1.0], vec![p(1.0), p(2.0)], (0.0, 1.0));
    let mut sections = vec![outer, inner];
    dedup_collinear_sections(&mut sections, 1e-7);
    assert_eq!(sections.len(), 1, "the straight subset survived");
    assert!((sections[0].start - p(4.0)).length() < 1e-12);
}

/// Review counterexample (#1733): an UNCLAMPED degree-2 outer section,
/// knots [0..6] and control x 0, 2, 4, 6, traces only x in [1, 5] over its
/// domain [2, 4]; its first and last control points are not its ends. A
/// shorter section from x = 2 to x = 4 that reaches x = 6 inside is not a
/// subset of it, in either order.
#[test]
fn an_unclamped_outer_section_is_not_its_control_chord() {
    let p = |x: f64| Point3::new(x, 0.0, 0.0);
    let n = NurbsCurve::new(
        2,
        vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
        vec![p(0.0), p(2.0), p(4.0), p(6.0)],
        vec![1.0; 4],
    )
    .unwrap();
    let ends = (n.evaluate(2.0), n.evaluate(4.0));
    assert!(
        (ends.0.x() - 1.0).abs() < 1e-12 && (ends.1.x() - 5.0).abs() < 1e-12,
        "{ends:?}"
    );
    let outer = dedup_section(EdgeCurve::NurbsCurve(n), Some((2.0, 4.0)), ends);
    let inner = polyline_section(
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        vec![p(2.0), p(6.0), p(4.0)],
        (0.0, 1.0),
    );
    for order in [[inner.clone(), outer.clone()], [outer, inner]] {
        let mut sections = order.to_vec();
        dedup_collinear_sections(&mut sections, 1e-7);
        assert_eq!(
            sections.len(),
            2,
            "deleted a section reaching x = 6, past the outer span's x = 5"
        );
    }
}

/// Review counterexample (#1733): a degree-1 outer section with a full
/// multiplicity interior knot jumps from x = 1 to x = 3, so it does not
/// cover its end chord; a section inside that gap is no subset of it.
#[test]
fn a_discontinuous_outer_section_does_not_cover_its_chord() {
    let p = |x: f64| Point3::new(x, 0.0, 0.0);
    let outer = polyline_section(
        vec![0.0, 0.0, 1.0, 1.0, 2.0, 2.0],
        vec![p(0.0), p(1.0), p(3.0), p(4.0)],
        (0.0, 2.0),
    );
    let inner = polyline_section(vec![0.0, 0.0, 1.0, 1.0], vec![p(1.5), p(2.5)], (0.0, 1.0));
    for order in [[inner.clone(), outer.clone()], [outer, inner]] {
        let mut sections = order.to_vec();
        dedup_collinear_sections(&mut sections, 1e-7);
        assert_eq!(
            sections.len(),
            2,
            "deleted a section inside the outer curve's gap (1, 3)"
        );
    }
}

/// Review counterexample (#1733): the same gap written with a signed-zero
/// knot pair, `-0.0` then `+0.0`. Evaluation treats them as one knot of full
/// multiplicity, so the continuity check must count them together.
#[test]
fn signed_zero_knots_do_not_hide_a_gap() {
    let p = |x: f64| Point3::new(x, 0.0, 0.0);
    let outer = polyline_section(
        vec![-1.0, -1.0, -0.0, 0.0, 1.0, 1.0],
        vec![p(0.0), p(1.0), p(3.0), p(4.0)],
        (-1.0, 1.0),
    );
    let inner = polyline_section(vec![0.0, 0.0, 1.0, 1.0], vec![p(1.5), p(2.5)], (0.0, 1.0));
    for order in [[inner.clone(), outer.clone()], [outer, inner]] {
        let mut sections = order.to_vec();
        dedup_collinear_sections(&mut sections, 1e-7);
        assert_eq!(
            sections.len(),
            2,
            "deleted a section inside the outer curve's gap (1, 3)"
        );
    }
}

// ── Plane material on the arcs themselves (B288) ────────────────────────

/// The point at `radius` and geometric angle `angle` about `(cx, cy)` in the
/// plane `z`.
fn polar(center: (f64, f64), z: f64, radius: f64, angle: f64) -> Point3 {
    let (sin, cos) = angle.sin_cos();
    Point3::new(center.0 + radius * cos, center.1 + radius * sin, z)
}

/// B288: the lens arc a parallel cylinder's wall cuts in a disc cap of
/// radius 5 lies inside the cap's rim by at most the walls' overlap. The
/// rim's 96-chord polygon is inscribed, 2.7e-3 inside the rim between its
/// vertices, so away from a vertex a lens thinner than that had every sample
/// between a chord and the rim and read as missing the cap's material. Read
/// on the rim itself, every sample is in the material (each is, by closed
/// form, inside the rim by more than the arc band) at any direction.
#[test]
fn a_lens_arc_thinner_than_the_rim_polygons_sagitta_is_in_the_caps_material() {
    const R: f64 = 5.0;
    const TOL: f64 = 1e-7;
    for (overlap, degrees) in [
        (1.01e-5, 37.0),
        (2e-5, 0.0),
        (1e-4, 1.875),
        (1.5e-3, 181.0),
        (0.2, 37.0),
    ] {
        let what = format!("overlap {overlap:e} at {degrees} degrees");
        let mut topo = Topology::new();
        let cap = disc(&mut topo, Point3::new(0.0, 0.0, 3.0), R, None);
        let material = PlaneMaterial::new(&topo, topo.face(cap).unwrap(), TOL).unwrap();
        // The section circle of radius R about a point `2R - overlap` away;
        // its lens arc faces back to the cap's centre and spans the angle
        // `2 acos(d / 2R)` about that direction.
        let d = 2.0 * R - overlap;
        let direction = f64::to_radians(degrees);
        let (sin, cos) = direction.sin_cos();
        let section = (d * cos, d * sin);
        let half = (d / (2.0 * R)).acos();
        let samples: Vec<Point3> = (1..9)
            .map(|k| {
                let f = 2.0 * f64::from(k) / 9.0 - 1.0;
                polar(section, 3.0, R, direction + PI + half * f)
            })
            .collect();
        for &p in &samples {
            let inside_by = R - p.x().hypot(p.y());
            assert!(
                inside_by > 10.0 * TOL,
                "{what}: fixture sample {inside_by:e} inside the rim"
            );
            assert!(material.strictly_in_material(p), "{what}: {p:?}");
            assert!(!material.strictly_out_of_material(p), "{what}: {p:?}");
        }
        assert!(
            !curved_section_misses_material(&material, &samples),
            "{what}"
        );

        // The same arc of a circle 1e-3 short of touching lies outside the
        // rim by more than 1e-3 and still misses the material.
        let apart = 2.0 * R + 1e-3;
        let outside = (apart * cos, apart * sin);
        let missing: Vec<Point3> = (1..9)
            .map(|k| {
                let f = 2.0 * f64::from(k) / 9.0 - 1.0;
                polar(outside, 3.0, R, direction + PI + 0.01 * f)
            })
            .collect();
        assert!(
            curved_section_misses_material(&material, &missing),
            "{what}: a circle clear of the rim"
        );
    }
}

/// A chord nearer a round cap's rim than the rim's polygon is cut whole into
/// the cap, for any depth down to a hundred tolerances and wherever the rim's
/// own vertex lies. Its line carried on past the rim is clipped there, and a
/// line that passes the rim outside holds nothing.
#[test]
fn a_straight_section_between_a_rim_and_its_polygon_is_in_the_cap() {
    let radius = 6.0_f64;
    let tol = 1e-7;
    for center in [Point3::new(0.0, 0.0, 2.0), Point3::new(400.0, -700.0, 2.0)] {
        for depth in [1e-1, 1e-2, 3e-3, 1e-3, 1e-4, 1e-5] {
            for turn in [0.0_f64, 0.01, 0.02, 0.05, 0.7, 3.0] {
                let mut topo = Topology::new();
                let cap = disc(&mut topo, center, radius, None);
                let (out, along) = (
                    remus_math::vec::Vec3::new(turn.cos(), turn.sin(), 0.0),
                    remus_math::vec::Vec3::new(-turn.sin(), turn.cos(), 0.0),
                );
                let half = (depth * (2.0 * radius - depth)).sqrt();
                let foot = center + out * (radius - depth);
                let clip = |reach: f64, foot: Point3| {
                    let (a, b) = (foot - along * reach, foot + along * reach);
                    clip_line_to_face_extent(&topo, cap, a, b, tol, false)
                };
                for reach in [half, 1.5 * half] {
                    let windows = clip(reach, foot).expect("a chord of the cap");
                    let [(start, end)] = windows[..] else {
                        panic!("{depth:e} at {turn}: {windows:?}");
                    };
                    for (got, want) in [(start, -half), (end, half)] {
                        let off = (got - (foot + along * want)).length();
                        assert!(off < 1e-6, "{depth:e} at {turn}: {off:e} off");
                    }
                }
                let outside = clip(half, center + out * (radius + depth));
                assert!(outside.is_none(), "{depth:e} past the rim: {outside:?}");
            }
        }
    }
}

/// A section whose window holds a crossing the search left out is not taken
/// for one that ends at the rim (review of #2924): three quarters of a
/// radius-1e6 disc and its chord, crossed 2e-10 of a turn past the arc's
/// start, by a line carried 22 units past the rim. It is clipped to the rim
/// or left out, and the same line further round is clipped at both ends. In
/// the plane `z = 2^35`, where coordinates round by more than the tolerance,
/// a line that starts 2.5e-6 past the rim is not kept from there either.
#[test]
fn a_window_that_runs_past_an_unseen_rim_crossing_is_not_kept() {
    use std::f64::consts::FRAC_PI_2;
    let radius = 1e6_f64;
    let tol = 1e-7;
    for height in [0.0, 2.0_f64.powi(20), 2.0_f64.powi(35)] {
        let center = Point3::new(0.0, 0.0, height);
        let circle = Circle3D::new(center, Z, radius).unwrap();
        let at = |t: f64| circle.evaluate(t);
        let mut topo = Topology::new();
        let domain = (0.0, 3.0 * FRAC_PI_2);
        let ends = [domain.0, domain.1].map(|t| topo.add_vertex(Vertex::new(at(t), tol)));
        let mut arc = Edge::with_tolerance(
            ends[0],
            ends[1],
            EdgeCurve::Circle(circle.clone()),
            Some(tol),
        );
        arc.set_trim(Some(domain));
        let edges = [arc, Edge::new(ends[1], ends[0], EdgeCurve::Line)]
            .map(|edge| OrientedEdge::new(topo.add_edge(edge), true));
        let wire = topo.add_wire(Wire::new(edges.to_vec(), true).unwrap());
        let face = topo.add_face(Face::new(wire, vec![], z_plane(height)));
        // Two parameters on the arc, and how far the section runs before
        // the first, in units (a tenth of its length where none is given).
        for (t0, t1, before) in [
            (2e-10, 0.020_000_000_2, None),
            (4e-10, 0.020_000_000_4, Some(2.5e-4)),
            (1e-9, 0.02, None),
            (0.1, 0.12, None),
            (3.0 * FRAC_PI_2 - 0.02, 3.0 * FRAC_PI_2 - 2e-10, None),
        ] {
            let (first, last) = (at(t0), at(t1));
            let past = (last - first) * 0.1;
            let ahead = before.map_or(past, |units| past * (units / past.length()));
            let windows =
                clip_line_to_face_extent(&topo, face, first - ahead, last + past, tol, false);
            let read = (0.1..1.0).contains(&t0) && height < 2.0_f64.powi(30);
            assert!(windows.is_some() || !read, "{t0:e} at {height:e}: lost");
            for (start, end) in windows.into_iter().flatten() {
                for p in [start, end] {
                    let out = (p - center).length() - radius;
                    assert!(out < 1e-6, "{t0:e} to {t1:e} at {height:e}: {out:e} out");
                }
            }
        }
    }
}

/// Where a section grazes the rim, the end of its window is on the rim to the
/// rounding of its coordinates, though not to the tolerance along the section
/// (re-check of #2924): this one meets a radius-1e6 rim at 3.2e-6 of a
/// radian, so one spacing of a coordinate moves the crossing 3.7e-5 along it,
/// and an end 2e-11 past the rim lies 6.8e-6 before the crossing.
#[test]
fn a_grazing_window_ends_on_the_rim_to_its_coordinates_rounding() {
    let radius = 1e6_f64;
    let tol = 1e-7;
    for height in [0.0, 5_030_000.0] {
        let center = Point3::new(0.0, 0.0, height);
        let mut topo = Topology::new();
        let cap = disc(&mut topo, center, radius, None);
        let start = Point3::new(999_998.507_288_843_2, 1_727.836_822_618_883, height);
        let end = Point3::new(999_998.495_793_584_2, 1_734.477_635_756_079, height);
        // The exact chord, from the foot of the centre on the section's line.
        let along = (end - start).normalize().unwrap();
        let foot = start + along * (center - start).dot(along);
        let depth = radius - (foot - center).length();
        let half = (depth * (2.0 * radius - depth)).sqrt();
        assert!((half - 3.162).abs() < 1e-3, "{half}");
        let windows = clip_line_to_face_extent(&topo, cap, start, end, tol, false);
        let windows = windows.expect("the section cuts the disc");
        let [(from, to)] = windows[..] else {
            panic!("at {height:e}: {windows:?}");
        };
        for p in [from, to] {
            let out = (p - center).length() - radius;
            assert!(out < 1e-9, "at {height:e}: {out:e} past the rim");
        }
        assert!(((to - from).length() - 2.0 * half).abs() < 1e-3);
    }
}

/// A chord far enough inside a rim to be told from a touch keeps its window
/// wherever the rim lies: rounding moves the place it crosses the rim along
/// the chord by more than the tolerance (re-check of #2924: a chord 1e-4
/// inside a radius-600 rim 1e6 out was dropped, its end 1.0000001e-7 from
/// the crossing), and across the rim by no more than that rounding.
#[test]
fn a_shallow_chord_far_from_the_origin_keeps_its_window() {
    let tol = 1e-7;
    let clip = |center: Point3, radius: f64, start: Point3, end: Point3| {
        let mut topo = Topology::new();
        let cap = disc(&mut topo, center, radius, None);
        clip_line_to_face_extent(&topo, cap, start, end, tol, false)
    };
    let check = |center: Point3, radius: f64, start: Point3, end: Point3, what: &str| {
        let along = (end - start).normalize().unwrap();
        let foot = start + along * (center - start).dot(along);
        let depth = radius - (foot - center).length();
        let half = (depth * (2.0 * radius - depth)).sqrt();
        let windows = clip(center, radius, start, end);
        let windows = windows.unwrap_or_else(|| panic!("{what}: the chord is lost"));
        // A corner of the rim's polygon may part the window in two.
        for pair in windows.windows(2) {
            assert!(
                (pair[1].0 - pair[0].1).length() <= tol,
                "{what}: {windows:?}"
            );
        }
        let (from, to) = (windows[0].0, windows[windows.len() - 1].1);
        for p in [from, to] {
            let out = ((p - center).length() - radius).abs();
            assert!(out <= tol, "{what}: {out:e} off the rim");
        }
        let length = (to - from).length();
        // The rounding of the coordinates over the angle the chord meets
        // the rim at, at both ends.
        let slack = 64.0 * f64::EPSILON * (center.x().abs() + center.y().abs() + 8.0 * radius);
        let room = 2.0 * slack * radius / half + tol;
        assert!((length - 2.0 * half).abs() < room, "{what}: {length} long");
    };
    check(
        Point3::new(1e6, 0.0, 0.0),
        600.0,
        Point3::new(1_000_599.995_155_597_6, 2.441_978_589_643_549, 0.0),
        Point3::new(1_000_599.990_025_976_9, 3.481_196_370_954_189_8, 0.0),
        "the reviewed chord",
    );
    let mut state = 0x2924_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        #[allow(clippy::cast_precision_loss)]
        let unit = (state >> 11) as f64 / (1_u64 << 53) as f64;
        unit
    };
    for i in 0..4000 {
        // The rim's own polygon stands 5.4e-4 of its radius inside it.
        let radius = 10.0_f64.powf(5.0 * next());
        // Past about 5e6 the coordinates round by more than the reading's
        // bands allow, and no window is held.
        let out = 10.0_f64.powf(6.4 * next());
        let place = TAU * next();
        let center = Point3::new(out * place.cos(), out * place.sin(), 0.0);
        // Nearer the rim than about 3e-6 of its radius the polygon's own band
        // decides: a stretch that far outside counts as on the rim.
        let shallow = (6e-6 * radius).max(2e-6).ln();
        let depth = ((5e-4 * radius).max(3e-6).ln() - shallow)
            .mul_add(next(), shallow)
            .exp();
        let turn = TAU * next();
        let radial = remus_math::vec::Vec3::new(turn.cos(), turn.sin(), 0.0);
        let along = remus_math::vec::Vec3::new(-turn.sin(), turn.cos(), 0.0);
        let half = (depth * (2.0 * radius - depth)).sqrt();
        let foot = center + radial * (radius - depth);
        // The section runs in from well outside the rim, and out again.
        let (before, after) = (0.7 * next() + 1.5, 0.7 * next() + 1.5);
        let (start, end) = (
            foot - along * (half * before),
            foot + along * (half * after),
        );
        let what = format!("{i}: {depth:e} inside a radius-{radius:e} rim {out:e} out");
        check(center, radius, start, end, &what);
    }
}

/// A section that crosses an edge 1e-5 long at a grazing angle, near its
/// corner, has no window from its start past that corner (re-check of #2924):
/// the start is within the tolerance of the edge's line, not of the edge. The
/// short edge is a line, or an arc of a radius-1000 circle. Nor does a window
/// start on the far side of a notch that ends at the corner, on an edge in
/// line with the short one.
#[test]
fn a_window_does_not_start_past_the_corner_of_the_edge_it_grazes() {
    const LONG: f64 = 1e-5;
    let tol = 1e-7;
    let height = 1e6;
    let at = |x: f64, y: f64| Point3::new(x, y, height);
    let center = at(LONG + 0.002, -(1.0 - 0.002_f64 * 0.002).sqrt());
    let circle = Circle3D::new(center, Z, 1.0).unwrap();
    let from = circle.project(at(LONG, 0.0));
    let notch = [at(-1e-3, 0.0), at(-2e-6, 0.0), at(-1e-6, -0.01)];
    for (bend, before, past) in [
        (None, &[][..], 4e-7),
        (Some(1000.0_f64), &[][..], 4e-7),
        (Some(-1000.0), &[][..], 4e-7),
        (None, &notch[..], 2.05e-6),
        (Some(1000.0), &notch[..], 2.05e-6),
    ] {
        let mut topo = Topology::new();
        let mut points = before.to_vec();
        points.extend([at(0.0, 0.0), at(LONG, 0.0), circle.evaluate(from - 4.3)]);
        let n = points.len();
        let v: Vec<_> = points
            .iter()
            .map(|&p| topo.add_vertex(Vertex::new(p, tol)))
            .collect();
        let mut wire = Vec::new();
        for i in 0..n {
            let ends = (v[i], v[(i + 1) % n]);
            let arc = |circle: &Circle3D, trim| {
                let curve = EdgeCurve::Circle(circle.clone());
                let mut edge = Edge::with_tolerance(ends.0, ends.1, curve, None);
                edge.set_trim(Some(trim));
                edge
            };
            let edge = match bend {
                _ if i == n - 2 => arc(&circle, (from, from - 4.3)),
                Some(radius) if i == n - 3 => {
                    let below = -radius.signum() * (radius * radius - 0.25 * LONG * LONG).sqrt();
                    let bend = Circle3D::new(at(0.5 * LONG, below), Z, radius.abs()).unwrap();
                    // The short way round, across the circle's own start too.
                    let (t0, t1) = (bend.project(points[i]), bend.project(points[i + 1]));
                    arc(&bend, (t0, t0 + (t1 - t0 + PI).rem_euclid(TAU) - PI))
                }
                _ => Edge::new(ends.0, ends.1, EdgeCurve::Line),
            };
            wire.push(OrientedEdge::new(topo.add_edge(edge), true));
        }
        let wire = topo.add_wire(Wire::new(wire, true).unwrap());
        let face = topo.add_face(Face::new(wire, vec![], z_plane(height)));
        let on = |x: f64| at(x, -5e-8 * (x - 0.5 * LONG));
        for (start, end) in [(on(-past), on(600.0)), (on(600.0), on(-past))] {
            let windows = clip_line_to_face_extent(&topo, face, start, end, tol, false);
            // The outline's polygon counts what lies within 3e-6 of it as on
            // it, a stretch of 5.5e-5 beside the corner here. The section
            // leaves the face at 4e-3.
            for (from, to) in windows.iter().flatten() {
                let (low, high) = (from.x().min(to.x()), from.x().max(to.x()));
                assert!(
                    low > -tol || high < 1e-4,
                    "{bend:?} from {past:e}: {low:e} to {high:e}"
                );
            }
        }
    }
}

/// Two arcs' outline, or an arc's and its chord's, with a section that meets it
/// beside a corner or beside the circle a far arc is cut from (re-check of
/// #2924): nothing there moves the window's ends, so it is kept.
#[test]
fn a_window_beside_a_corner_or_a_far_arcs_circle_is_kept() {
    let tol = 1e-7;
    let clip = |arcs: &[(Circle3D, f64, f64)], start: Point3, end: Point3| {
        let mut topo = Topology::new();
        let n = if arcs.len() == 1 { 2 } else { arcs.len() };
        let v: Vec<_> = (0..n)
            .map(|i| {
                let p = arcs
                    .get(i)
                    .map_or_else(|| arcs[0].0.evaluate(arcs[0].2), |a| a.0.evaluate(a.1));
                topo.add_vertex(Vertex::new(p, tol))
            })
            .collect();
        let uses: Vec<_> = (0..n)
            .map(|i| {
                let ends = (v[i], v[(i + 1) % n]);
                let edge = arcs.get(i).map_or_else(
                    || Edge::new(ends.0, ends.1, EdgeCurve::Line),
                    |(circle, from, to)| {
                        let curve = EdgeCurve::Circle(circle.clone());
                        let mut edge = Edge::with_tolerance(ends.0, ends.1, curve, None);
                        edge.set_trim(Some((*from, *to)));
                        edge
                    },
                );
                OrientedEdge::new(topo.add_edge(edge), true)
            })
            .collect();
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        let face = topo.add_face(Face::new(wire, vec![], z_plane(0.0)));
        clip_line_to_face_extent(&topo, face, start, end, tol, false)
    };
    let held = |windows: Option<Vec<(Point3, Point3)>>, from: Point3, to: Point3| {
        let windows = windows.expect("the window is lost");
        let (first, last) = (windows[0].0, windows[windows.len() - 1].1);
        for (got, want) in [(first, from), (last, to)] {
            assert!((got - want).length() < 2e-7, "{got:?}, not {want:?}");
        }
    };
    let circle = |x: f64, y: f64, r: f64| {
        let x_axis = remus_math::vec::Vec3::new(1.0, 0.0, 0.0);
        Circle3D::new_with_ref(Point3::new(x, y, 0.0), Z, r, x_axis).unwrap()
    };
    // The section crosses the chord 4.2e-7 from its corner.
    let rim = [(circle(1e6, -2e5, 600.0), -3.0, 3.0)];
    let (start, end) = (
        Point3::new(999_405.987_440_395_6, -200_084.553_163_348_67, 0.0),
        Point3::new(999_406.192_078_518, -200_085.978_548_401_1, 0.0),
    );
    let (from, to) = (
        Point3::new(999_406.004_502_039_8, -200_084.672_004_414_14, 0.0),
        Point3::new(999_406.175_025_34, -200_085.859_766_305_77, 0.0),
    );
    held(clip(&rim, start, end), from, to);
    held(clip(&rim, end, start), to, from);
    // The section starts inside the face, on the circle the far arc is cut
    // from.
    let corner = Point3::new(1.0_f64.cos(), 1.0_f64.sin(), 0.0);
    let wide = circle(-1e-4, 0.0, (corner.x() + 1e-4).hypot(corner.y()));
    let turn = corner.y().atan2(corner.x() + 1e-4);
    let two = [(circle(0.0, 0.0, 1.0), -1.0, 1.0), (wide, turn, TAU - turn)];
    let (start, end) = (
        Point3::new(0.999_904_035_222_445_3, 0.01, 0.0),
        Point3::new(1.000_949_998_749_937_5, 0.01, 0.0),
    );
    let to = Point3::new(0.999_949_998_749_937_5, 0.01, 0.0);
    held(clip(&two, start, end), start, to);
    held(clip(&two, end, start), to, start);
    // A side nearly straight, on a circle of radius 2e7 whose numbers round by
    // more than a quarter of the tolerance, 0.02 from the section.
    let flat = circle(-19_999_999.999_999_974, 0.0, 2e7);
    let half = std::f64::consts::FRAC_PI_2;
    let two = [(circle(0.0, 0.0, 1.0), -half, half), (flat, 5e-8, -5e-8)];
    let (start, end) = (
        Point3::new(0.02, 0.9997, 0.0),
        Point3::new(0.03, 0.9997, 0.0),
    );
    let to = Point3::new(0.024_493_060_241_626_3, 0.9997, 0.0);
    held(clip(&two, start, end), start, to);
    held(clip(&two, end, start), to, start);
}

/// How far a window's end lies past an arc is known no better than the arc's
/// own numbers place it: one 1.01e-7 past the rim of a circle of radius 6.4e6
/// read as 9.97e-8 past it, within the tolerance (re-check of #2924).
#[test]
fn a_windows_end_past_a_wide_rim_is_read_with_the_rims_rounding() {
    use crate::builder::classify_2d::PlanarLoopEdge;
    use remus_math::vec::Point2;
    let rim = MaterialLoop {
        poly: Vec::new(),
        straight: Vec::new(),
        line_band: 1e-7,
        exact: Some(vec![PlanarLoopEdge::Circle {
            center: Point2::new(6_030_310.936_010_791, 2_096_072.653_392_782_4),
            radius: 6_384_212.602_449_295,
            sense: 1.0,
        }]),
    };
    let out = Point2::new(-9.541_200_190_589_808e-8, -3.316_420_830_079_318_4e-8);
    let on = Point2::new(0.0, 0.0);
    let inside = Point2::new(0.016_489_801_004_535_78, 0.005_731_681_386_293_682);
    for (a, b) in [(out, inside), (inside, out)] {
        assert!(!rim.holds_window(a, b, 1e-15));
    }
    for (a, b) in [(on, inside), (inside, on)] {
        assert!(rim.holds_window(a, b, 1e-15));
    }
    // One 9.9e-8 past a rim of radius 1e6 is within it.
    let rim = MaterialLoop {
        exact: Some(vec![PlanarLoopEdge::Circle {
            center: Point2::new(-1e6, 0.0),
            radius: 1e6,
            sense: 1.0,
        }]),
        ..rim
    };
    let (past, inside) = (Point2::new(9.9e-8, 0.0), Point2::new(-200.0, 0.0));
    for (a, b) in [(past, inside), (inside, past)] {
        assert!(rim.holds_window(a, b, 2.4e-10));
    }
}

/// A side cut from a circle of radius 1e10 bulges 1e-7 over its 91 units, less
/// than its numbers round, and its middle reads on the wrong side of its
/// chord: taken for the rest of the circle, it made the outside of the face
/// its material (re-check of #2924).
#[test]
fn a_side_flatter_than_its_rounding_does_not_turn_its_face_inside_out() {
    let (tol, radius) = (1e-7, 1e10);
    let out = remus_math::vec::Vec3::new(0.6, 0.8, 0.0);
    let center = Point3::new(-6e9, -8e9, 0.0);
    let circle = Circle3D::new_with_ref(center, Z, radius, out).unwrap();
    let trim = (1.3e-9, -7.8e-9);
    let ends = [trim.0, trim.1].map(|t| circle.evaluate(t));
    let corners = [ends[0], ends[1], ends[1] - out * 10.0, ends[0] - out * 10.0];
    let mut topo = Topology::new();
    let v = corners.map(|p| topo.add_vertex(Vertex::new(p, tol)));
    let mut side = Edge::with_tolerance(v[0], v[1], EdgeCurve::Circle(circle), None);
    side.set_trim(Some(trim));
    let mut uses = vec![OrientedEdge::new(topo.add_edge(side), true)];
    for (from, to) in [(1, 2), (2, 3), (3, 0)] {
        let edge = Edge::new(v[from], v[to], EdgeCurve::Line);
        uses.push(OrientedEdge::new(topo.add_edge(edge), true));
    }
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let face = topo.add_face(Face::new(wire, vec![], z_plane(0.0)));
    let middle = ends[0] + (ends[1] - ends[0]) * 0.5;
    let (near, far) = (middle - out * 5.0, middle - out * 20.0);
    for (start, end) in [(near, far), (far, near)] {
        let windows = clip_line_to_face_extent(&topo, face, start, end, tol, false);
        for (from, to) in windows.into_iter().flatten() {
            for p in [from, to] {
                let deep = (middle - p).dot(out);
                assert!((4.9..10.1).contains(&deep), "{deep} deep");
            }
        }
    }
}

/// A side that bulges 1.8e-7 into the face is no chord: a window started
/// 1.4e-7 outside it, and was held to its chord (re-check of #2924).
#[test]
fn a_shallow_arc_into_the_face_is_not_read_as_its_chord() {
    use crate::builder::classify_2d::PlanarLoopEdge;
    use remus_math::vec::Point2;
    let radius = 14e6;
    let foot = -2.25 * 2.25 / (2.0 * radius);
    let corners = [(-2.25, foot), (2.25, foot), (2.25, 5.0), (-2.25, 5.0)];
    let corners = corners.map(|(x, y)| Point2::new(x, y));
    let mut edges = vec![PlanarLoopEdge::Arc {
        center: Point2::new(0.0, -radius),
        radius,
        start: corners[0],
        mid: Point2::new(0.0, 0.0),
        end: corners[1],
    }];
    for i in 1..4 {
        edges.push(PlanarLoopEdge::Segment(corners[i], corners[(i + 1) % 4]));
    }
    let face = MaterialLoop {
        poly: corners.to_vec(),
        straight: vec![false, true, true, true],
        line_band: 1e-7,
        exact: Some(edges),
    };
    let inside = Point2::new(0.0, 1.0);
    for (y, held) in [(-1.4e-7, false), (-0.9e-7, true), (0.0, true)] {
        let end = Point2::new(0.0, y);
        for (a, b) in [(end, inside), (inside, end)] {
            assert_eq!(face.holds_window(a, b, 1e-15), held, "from {y}");
        }
    }
}

/// The circle of a shallow side 10 away passes through the middle of a thin
/// slice, which is not on that side: the slice was left undecided and lost
/// (re-check of #2924).
#[test]
fn the_rest_of_a_far_sides_circle_does_not_bound_a_window() {
    // From 4e7 on, that circle is placed no better than a quarter of the
    // tolerance, which matters only to a window beside the side itself.
    for far in [14e6, 25e6, 4e7, 6e7, 1e9] {
        windows_beside_the_rest_of_a_circle(far);
    }
}

fn windows_beside_the_rest_of_a_circle(far: f64) {
    use crate::builder::classify_2d::PlanarLoopEdge;
    use remus_math::vec::Point2;
    let x = -4.9998_f64;
    let round = |turn: f64| Point2::new(5.0 * turn.cos(), 5.0 * turn.sin());
    let side = |at: f64| Point2::new(at, (far * far - (at - x) * (at - x)).sqrt() - far);
    let start = std::f64::consts::FRAC_PI_2 + std::f64::consts::PI / 192.0;
    let ends = [start, start + std::f64::consts::PI].map(round);
    let corners = [
        ends[0],
        ends[1],
        Point2::new(9.0, -5.0),
        side(9.0),
        side(5.0),
        Point2::new(5.0, 5.0),
    ];
    let edges: Vec<PlanarLoopEdge> = (0..6)
        .map(|i| {
            let (from, to) = (corners[i], corners[(i + 1) % 6]);
            match i {
                0 => PlanarLoopEdge::Arc {
                    center: Point2::new(0.0, 0.0),
                    radius: 5.0,
                    start: from,
                    mid: round(start + std::f64::consts::FRAC_PI_2),
                    end: to,
                },
                3 => PlanarLoopEdge::Arc {
                    center: Point2::new(x, -far),
                    radius: far,
                    start: from,
                    mid: side(7.0),
                    end: to,
                },
                _ => PlanarLoopEdge::Segment(from, to),
            }
        })
        .collect();
    let face = MaterialLoop {
        poly: corners.to_vec(),
        straight: vec![false, true, true, false, true, true],
        line_band: 1e-7,
        exact: Some(edges),
    };
    let half = (25.0 - x * x).sqrt();
    let [low, high] = [-half, half].map(|y| Point2::new(x, y));
    assert!(face.holds_window(low, high, 1e-15) && face.holds_window(high, low, 1e-15));
    // Past the rim the slice is still refused, and so is a window across the
    // shallow side itself.
    let past = Point2::new(x, half + 1e-5);
    assert!(!face.holds_window(low, past, 1e-15) && !face.holds_window(past, low, 1e-15));
    let [below, above] = [-1.0, 1.0].map(|y| Point2::new(7.0, y));
    assert!(!face.holds_window(below, above, 1e-15) && !face.holds_window(above, below, 1e-15));
    // One that ends on it is held only where the side is placed well enough.
    let on_it = side(7.0);
    let held = [(below, on_it), (on_it, below)].map(|(a, b)| face.holds_window(a, b, 1e-15));
    assert_eq!(held, [far < 2e7; 2], "{far}");
}

/// The section's line, followed 13 past a thin slice, meets the chord of a
/// shallow side but not the side: read as its chord there too, the side cost
/// the slice (re-check of #2924).
#[test]
fn a_far_sides_chord_does_not_cross_a_window() {
    use crate::builder::classify_2d::PlanarLoopEdge;
    use remus_math::vec::Point2;
    use std::f64::consts::{FRAC_PI_2, PI};
    let center = Point2::new(15.0, -5.0);
    let round = |turn: f64| {
        Point2::new(
            5.0f64.mul_add(turn.cos(), 15.0),
            5.0f64.mul_add(turn.sin(), -5.0),
        )
    };
    let start = PI / 192.0;
    let dip = -0.000_200_078;
    let corners = [
        round(start),
        round(start + PI),
        Point2::new(5.0, -5.0),
        Point2::new(4.0, dip),
        Point2::new(0.0, dip),
        Point2::new(0.0, -10.0),
        Point2::new(20.0, -10.0),
    ];
    let count = corners.len();
    let edges: Vec<PlanarLoopEdge> = (0..count)
        .map(|i| {
            let (from, to) = (corners[i], corners[(i + 1) % count]);
            match i {
                0 => PlanarLoopEdge::Arc {
                    center,
                    radius: 5.0,
                    start: from,
                    mid: round(start + FRAC_PI_2),
                    end: to,
                },
                3 => PlanarLoopEdge::Arc {
                    center: Point2::new(2.0, dip - 0.2 + 10.1),
                    radius: 10.1,
                    start: from,
                    mid: Point2::new(2.0, dip - 0.2),
                    end: to,
                },
                _ => PlanarLoopEdge::Segment(from, to),
            }
        })
        .collect();
    let face = MaterialLoop {
        poly: corners.to_vec(),
        straight: vec![false, true, true, false, true, true, true],
        line_band: 1e-7,
        exact: Some(edges),
    };
    // Where the line `y = -0.0002 + 6e-9 (x - 15)` meets the round rim.
    let level = |x: f64| 6e-9f64.mul_add(x - 15.0, -0.0002);
    let half = (25.0 - 4.9998f64 * 4.9998).sqrt();
    let [low, high] = [-half, half].map(|x| Point2::new(15.0 + x, level(15.0 + x)));
    // At the slack of a face 3.5e6 out.
    for slack in [1e-15, 4e-8, 8e-8] {
        assert!(face.holds_window(low, high, slack) && face.holds_window(high, low, slack));
        let past = Point2::new(high.x() + 1e-5, level(high.x() + 1e-5));
        assert!(!face.holds_window(low, past, slack) && !face.holds_window(past, low, slack));
    }
}

/// A side cut from a circle of radius 1e10 is placed by numbers that round by
/// 2e-6, so no window is held to it: one that started 7.9e-7 outside the face
/// was (re-check of #2924).
#[test]
fn a_window_ending_on_an_arc_its_numbers_do_not_place_is_not_held() {
    let (tol, z) = (1e-7, 1e6);
    let x_axis = remus_math::vec::Vec3::new(1.0, 0.0, 0.0);
    let round = |x: f64, y: f64, r: f64| {
        Circle3D::new_with_ref(Point3::new(x, y, z), Z, r, x_axis).unwrap()
    };
    let right = (
        round(0.0, 0.0, 1.0),
        1.578_608_906_269_939,
        -1.556_654_173_327_385_5,
    );
    let far = 9_999_999_999.992_188;
    let left = (
        round(far, -7.391_862_811_845_229e-7, 1e10),
        3.141_592_653_694_793,
        3.141_592_653_489_796,
    );
    let mut topo = Topology::new();
    let corners = [
        right.0.evaluate(right.1),
        right.0.evaluate(right.2),
        left.0.evaluate(left.1),
    ];
    let v = corners.map(|p| topo.add_vertex(Vertex::new(p, tol)));
    let mut arc = |ends: (
        remus_topology::vertex::VertexId,
        remus_topology::vertex::VertexId,
    ),
                   (circle, from, to): (Circle3D, f64, f64)| {
        let mut edge = Edge::with_tolerance(ends.0, ends.1, EdgeCurve::Circle(circle), None);
        edge.set_trim(Some((from, to)));
        topo.add_edge(edge)
    };
    let (right, left) = (arc((v[0], v[1]), right), arc((v[2], v[0]), left));
    let foot = topo.add_edge(Edge::new(v[1], v[2], EdgeCurve::Line));
    let uses = [right, foot, left].map(|edge| OrientedEdge::new(edge, true));
    let wire = topo.add_wire(Wire::new(uses.to_vec(), true).unwrap());
    let face = topo.add_face(Face::new(wire, vec![], z_plane(z)));
    let ends = [-0.007_912_5, 0.044_241_782_065_920_054].map(|x| Point3::new(x, 0.9999, z));
    for (start, end) in [(ends[0], ends[1]), (ends[1], ends[0])] {
        for (from, to) in
            clip_line_to_face_extent(&topo, face, start, end, tol, false).unwrap_or_default()
        {
            for p in [from, to] {
                assert!(p.x() > -0.007_812_6, "{p:?} lies outside the face");
            }
        }
    }
}

/// A corner across the face from the section, whose foot on it lies 1e-6 past
/// a crossing, says nothing of that crossing (re-check of #2924): neither for
/// an arc met at a small angle nor for a side met square.
#[test]
fn a_far_corner_level_with_a_crossing_is_not_beside_it() {
    let tol = 1e-7;
    let outline = |points: &[Point3], arc: Option<(Circle3D, f64, f64)>| {
        let mut topo = Topology::new();
        let v: Vec<_> = points
            .iter()
            .map(|&p| topo.add_vertex(Vertex::new(p, tol)))
            .collect();
        let uses: Vec<_> = (0..v.len())
            .map(|i| {
                let ends = (v[i], v[(i + 1) % v.len()]);
                let mut edge = Edge::new(ends.0, ends.1, EdgeCurve::Line);
                if let Some((circle, from, to)) = arc.as_ref().filter(|_| i == 0) {
                    let curve = EdgeCurve::Circle(circle.clone());
                    edge = Edge::with_tolerance(ends.0, ends.1, curve, None);
                    edge.set_trim(Some((*from, *to)));
                }
                OrientedEdge::new(topo.add_edge(edge), true)
            })
            .collect();
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        let face = topo.add_face(Face::new(wire, vec![], z_plane(points[0].z())));
        (topo, face)
    };
    let held =
        |(topo, face): &(Topology, FaceId), y: f64, z: f64, from: f64, to: f64, past: f64| {
            let at = |x: f64| Point3::new(x, y, z);
            for (start, end) in [(from - past, to + past), (to + past, from - past)] {
                let windows = clip_line_to_face_extent(topo, *face, at(start), at(end), tol, false)
                    .expect("the window is lost");
                let (first, last) = (windows[0].0, windows[windows.len() - 1].1);
                let (want, till) = if start < end { (from, to) } else { (to, from) };
                for (got, want) in [(first, want), (last, till)] {
                    assert!((got - at(want)).length() < 2e-7, "{got:?}, not {want}");
                }
            }
        };
    // A chord 1e-4 inside a rim 1e6 out, whose far corner stands 12 below it.
    let x_axis = remus_math::vec::Vec3::new(1.0, 0.0, 0.0);
    let z = 1e6;
    let rim = Circle3D::new_with_ref(Point3::new(0.0, 0.0, z), Z, 6.0, x_axis).unwrap();
    let (from, to) = (-1.576_569_670_836_125_6, 4.483_185_307_179_586);
    let ends = [rim.evaluate(from), rim.evaluate(to)];
    let half = (0.0001_f64 * (12.0 - 0.0001)).sqrt();
    let disc = outline(&ends, Some((rim, from, to)));
    held(&disc, 5.9999, z, -half, half, 0.034_640_871_813_468);
    // A bay's ends stand level with the corners of the sides, a chord's
    // sagitta from the section that runs beneath the bay.
    for lean in [0.0, 1e-9, -1e-9, 5e-8, -5e-8] {
        let bay = Circle3D::new_with_ref(Point3::new(0.0, 0.0, 0.0), Z, 1.0, x_axis).unwrap();
        let points = [
            bay.evaluate(PI),
            bay.evaluate(TAU),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0 + lean, -3.0, 0.0),
            Point3::new(-2.0 - lean, -3.0, 0.0),
            Point3::new(-2.0, 0.0, 0.0),
        ];
        let plate = outline(&points, Some((bay, PI, TAU)));
        held(&plate, -1.5, 0.0, -2.0 - 0.5 * lean, 2.0 + 0.5 * lean, 0.3);
    }
}

/// A section that starts 1.5e-7 past a rim, nearer than the window search
/// tells from its start, is not kept from there (re-check of #2924): the
/// crossing it stands past is more than the tolerance away. A start on the
/// rim keeps the same section whole.
#[test]
fn a_window_that_starts_past_the_rim_by_more_than_the_tolerance_is_not_kept() {
    let radius = 1e6_f64;
    let tol = 1e-7;
    for (height, past, kept) in [
        (0.0, 1.5e-13, false),
        (5_030_000.0, 1.5e-13, false),
        (0.0, 0.0, true),
    ] {
        let center = Point3::new(0.0, 0.0, height);
        let mut topo = Topology::new();
        let cap = disc(&mut topo, center, radius, None);
        let start = Point3::new(600_000.0 * (1.0 + past), 800_000.0 * (1.0 + past), height);
        let end = Point3::new(599_880.0, 799_840.0, height);
        let windows = clip_line_to_face_extent(&topo, cap, start, end, tol, false);
        for p in windows.iter().flatten().flat_map(|&(from, to)| [from, to]) {
            let out = (p - center).length() - radius;
            assert!(out <= tol, "at {height:e}: {out:e} past the rim");
        }
        assert!(!kept || windows.is_some_and(|w| w.len() == 1));
    }
}

/// A point between a chord of a wire's polygon and its arc is read on the
/// arc: inside a convex outline (a D of a semicircle and its diameter,
/// traversed either way), and inside a round hole, where the polygon alone
/// said the opposite. Points the same distance beyond the arcs, and beyond
/// the diameter, read as before.
#[test]
fn a_point_between_a_chord_and_its_arc_is_read_on_the_arc() {
    const R: f64 = 5.0;
    const TOL: f64 = 1e-7;
    // Midway between two polygon vertices of the semicircle's 96 chords, the
    // chord lies 6.7e-4 inside the arc.
    let between = PI * 40.5 / 96.0;
    for forward in [true, false] {
        let mut topo = Topology::new();
        let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Z, R).unwrap();
        let a = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(circle.evaluate(PI), 1e-7));
        let mut arc = Edge::with_tolerance(a, b, EdgeCurve::Circle(circle.clone()), Some(1e-7));
        arc.set_trim(Some((0.0, PI)));
        let arc = topo.add_edge(arc);
        let diameter = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
        let edges = if forward {
            vec![
                OrientedEdge::new(arc, true),
                OrientedEdge::new(diameter, true),
            ]
        } else {
            vec![
                OrientedEdge::new(diameter, false),
                OrientedEdge::new(arc, false),
            ]
        };
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        let face = topo.add_face(Face::new(wire, vec![], z_plane(0.0)));
        let material = PlaneMaterial::new(&topo, topo.face(face).unwrap(), TOL).unwrap();
        assert!(material.outer.exact.is_some(), "forward = {forward}");
        // The circle's own parameter is not assumed to be the geometric
        // angle: the sample is placed from the arc's evaluated points.
        let on_arc = circle.evaluate(between);
        let radial = (on_arc - Point3::new(0.0, 0.0, 0.0)) * (1.0 / R);
        let inside = on_arc - radial * 1e-4;
        let outside = on_arc + radial * 1e-4;
        assert!(material.strictly_in_material(inside), "forward = {forward}");
        assert!(
            !material.strictly_out_of_material(inside),
            "forward = {forward}"
        );
        assert!(
            material.strictly_out_of_material(outside),
            "forward = {forward}"
        );
        assert!(
            !material.strictly_in_material(outside),
            "forward = {forward}"
        );
        // Beyond the diameter, on the side away from the arc.
        let mid = circle.evaluate(0.5 * PI);
        let beyond = Point3::new(-1e-4 * mid.x() / R, -1e-4 * mid.y() / R, 0.0);
        assert!(
            material.strictly_out_of_material(beyond),
            "forward = {forward}"
        );
        // Within the linear tolerance of the diameter nothing is decided.
        let on_line = Point3::new(0.5e-7 * mid.x() / R, 0.5e-7 * mid.y() / R, 0.0);
        assert!(
            !material.strictly_in_material(on_line),
            "forward = {forward}"
        );
        assert!(
            !material.strictly_out_of_material(on_line),
            "forward = {forward}"
        );
    }

    // A round hole of radius 1: a point 1e-5 inside its circle, between a
    // chord and the arc, is in the hole and so out of the material.
    let mut topo = Topology::new();
    let holed = disc(&mut topo, Point3::new(0.0, 0.0, 0.0), R, Some(1.0));
    let material = PlaneMaterial::new(&topo, topo.face(holed).unwrap(), TOL).unwrap();
    let hole = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Z, 1.0).unwrap();
    let on_hole = hole.evaluate(TAU * 40.5 / 96.0);
    let radial = on_hole - Point3::new(0.0, 0.0, 0.0);
    let in_hole = on_hole - radial * 1e-5;
    let in_material = on_hole + radial * 1e-5;
    assert!(material.strictly_out_of_material(in_hole));
    assert!(!material.strictly_in_material(in_hole));
    assert!(material.strictly_in_material(in_material));
    assert!(!material.strictly_out_of_material(in_material));
}

/// The exact reading is offered only for wires of lines and circular arcs
/// whose arcs run between their own vertices: an ellipse edge, an open arc
/// storing no trim, and an arc whose trim ends off its vertices leave the
/// wire to its polygon.
#[test]
fn only_wires_of_lines_and_trimmed_circular_arcs_are_read_exactly() {
    const R: f64 = 5.0;
    let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Z, R).unwrap();
    let exact_of = |trim: Option<(f64, f64)>, end_at: f64| {
        let mut topo = Topology::new();
        let a = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(circle.evaluate(end_at), 1e-7));
        let mut arc = Edge::with_tolerance(a, b, EdgeCurve::Circle(circle.clone()), Some(1e-7));
        arc.set_trim(trim);
        let arc = topo.add_edge(arc);
        let chord = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
        let wire = topo.add_wire(
            Wire::new(
                vec![OrientedEdge::new(arc, true), OrientedEdge::new(chord, true)],
                true,
            )
            .unwrap(),
        );
        let face = topo.add_face(Face::new(wire, vec![], z_plane(0.0)));
        PlaneMaterial::new(&topo, topo.face(face).unwrap(), 1e-7)
            .unwrap()
            .outer
            .exact
            .is_some()
    };
    assert!(exact_of(Some((0.0, PI)), PI), "a trimmed semicircle");
    assert!(!exact_of(None, PI), "an arc storing no trim");
    assert!(
        !exact_of(Some((0.0, PI)), PI - 1e-5),
        "a trim ending 5e-5 off its vertex"
    );
    assert!(
        exact_of(Some((0.0, PI)), PI - 1e-8),
        "a trim ending within the arc band of its vertex"
    );

    let mut topo = Topology::new();
    let ellipse = Ellipse3D::new(Point3::new(0.0, 0.0, 0.0), Z, 4.0, 2.0).unwrap();
    let seam = ellipse.evaluate(0.0);
    let wire = closed_wire(&mut topo, EdgeCurve::Ellipse(ellipse), seam, (0.0, TAU));
    let face = topo.add_face(Face::new(wire, vec![], z_plane(0.0)));
    let material = PlaneMaterial::new(&topo, topo.face(face).unwrap(), 1e-7).unwrap();
    assert!(material.outer.exact.is_none(), "an elliptical rim");
}

/// Review of #2288: a round hole written into the outline (a drilled hole's
/// rim touching a side at one vertex, see `outline_touch`) is one closed
/// circle the outer wire runs against the outline's own turn. Read as a turn
/// in its circle's sense whichever way the wire took it, the hole's inside
/// wound twice and read as material, so a section lying wholly in the hole
/// was kept. The square `[0, 10]²` with a radius-1 hole about `(1, 5)`
/// joined at `(0, 5)`: the hole is void and the rest is material, for the
/// hole's edge stored either way round and the outline traversed either way,
/// with its trim ascending, descending or absent. Without a trim the circle
/// runs in its own sense as the wire takes the edge (the re-check of #2288:
/// left to its polygon, a section inside the hole but past one of the
/// polygon's chords was kept as material). A stored trim that is not a whole
/// turn names no direction, and leaves the wire to its polygon.
#[test]
fn a_round_hole_spliced_into_the_outline_is_void() {
    const TOL: f64 = 1e-7;
    // (the circle's normal is +z, the wire takes the edge forward, the
    // stored trim's sweep from the touching vertex, negative for a
    // descending one); each takes the hole clockwise seen from +z.
    let layouts: [(bool, bool, Option<f64>); 7] = [
        (true, false, Some(TAU)),
        (false, true, Some(TAU)),
        (true, true, Some(-TAU)),
        (false, false, Some(-TAU)),
        // No stored trim.
        (true, false, None),
        (false, true, None),
        // A stored trim that is not a whole turn.
        (false, true, Some(PI)),
    ];
    for (layout, &(plus_z, forward, sweep)) in layouts.iter().enumerate() {
        for outline_reversed in [false, true] {
            let what = format!("layout {layout}, outline reversed = {outline_reversed}");
            let mut topo = Topology::new();
            let normal = if plus_z { Z } else { Z * -1.0 };
            let hole = Circle3D::new(Point3::new(1.0, 5.0, 0.0), normal, 1.0).unwrap();
            let touch = Point3::new(0.0, 5.0, 0.0);
            // The circle's own parameter at the touching vertex.
            let seam = hole.project(touch);
            assert!(
                (hole.evaluate(seam) - touch).length() < 1e-12,
                "{what}: fixture seam"
            );
            let trim = sweep.map(|sweep| {
                if sweep > 0.0 {
                    (seam, seam + sweep)
                } else {
                    (seam - sweep, seam)
                }
            });
            let whole_turn = sweep.is_none_or(|sweep| sweep.abs().to_bits() == TAU.to_bits());
            let corners = [
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
                Point3::new(10.0, 10.0, 0.0),
                Point3::new(0.0, 10.0, 0.0),
            ];
            let v: Vec<_> = corners
                .iter()
                .map(|&p| topo.add_vertex(Vertex::new(p, TOL)))
                .collect();
            let t = topo.add_vertex(Vertex::new(touch, TOL));
            let mut line = |a, b| topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
            let sides = [
                line(v[0], v[1]),
                line(v[1], v[2]),
                line(v[2], v[3]),
                line(v[3], t),
                line(t, v[0]),
            ];
            let mut rim = Edge::with_tolerance(t, t, EdgeCurve::Circle(hole), Some(TOL));
            rim.set_trim(trim);
            let rim = topo.add_edge(rim);
            // Counter-clockwise outline, the hole taken clockwise between
            // the two halves of the left side.
            let mut edges = vec![
                OrientedEdge::new(sides[0], true),
                OrientedEdge::new(sides[1], true),
                OrientedEdge::new(sides[2], true),
                OrientedEdge::new(sides[3], true),
                OrientedEdge::new(rim, forward),
                OrientedEdge::new(sides[4], true),
            ];
            if outline_reversed {
                edges = edges
                    .iter()
                    .rev()
                    .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                    .collect();
            }
            let wire = topo.add_wire(Wire::new(edges, true).unwrap());
            let face = topo.add_face(Face::new(wire, vec![], z_plane(0.0)));
            let material = PlaneMaterial::new(&topo, topo.face(face).unwrap(), TOL).unwrap();
            assert_eq!(
                material.outer.exact.is_some(),
                whole_turn,
                "{what}: read on its curves"
            );
            for (x, y) in [(1.0, 5.0), (1.5, 5.3), (0.3, 5.0), (1.0, 5.9)] {
                let p = Point3::new(x, y, 0.0);
                assert!(
                    material.strictly_out_of_material(p),
                    "{what}: {p:?} is in the hole"
                );
                assert!(
                    !material.strictly_in_material(p),
                    "{what}: {p:?} is in the hole"
                );
            }
            for (x, y) in [(5.0, 5.0), (2.5, 5.0), (1.0, 6.5), (0.2, 2.0), (9.0, 9.0)] {
                let p = Point3::new(x, y, 0.0);
                assert!(
                    material.strictly_in_material(p),
                    "{what}: {p:?} is material"
                );
                assert!(
                    !material.strictly_out_of_material(p),
                    "{what}: {p:?} is material"
                );
            }
            // A circular section wholly inside the hole misses the material.
            let section: Vec<Point3> = (0..8)
                .map(|k| polar((1.0, 5.0), 0.0, 0.5, TAU * f64::from(k) / 8.0))
                .collect();
            assert!(
                curved_section_misses_material(&material, &section),
                "{what}: a section in the hole"
            );
            // Review of #2288: so does one between the rim and a chord of its
            // 96-gon. The polygon starts at the touching vertex (angle π
            // about the hole's centre), so a chord's middle stands 1.875°
            // from +x, 5.35e-4 inside the rim; the section, of radius 5e-5,
            // is centred 2e-4 inside it. Left to the polygon it lay in the
            // material.
            let middle = (TAU / 192.0).sin_cos();
            let centre = (
                (1.0 - 2e-4_f64).mul_add(middle.1, 1.0),
                (1.0 - 2e-4_f64).mul_add(middle.0, 5.0),
            );
            let chord = {
                let (a, b) = (
                    Point3::new(2.0, 5.0, 0.0),
                    Point3::new(1.0 + (TAU / 96.0).cos(), 5.0 + (TAU / 96.0).sin(), 0.0),
                );
                Point3::new(0.5 * (a.x() + b.x()), 0.5 * (a.y() + b.y()), 0.0)
            };
            let past_the_chord = ((centre.0 - 1.0).hypot(centre.1 - 5.0)
                - (chord.x() - 1.0).hypot(chord.y() - 5.0))
            .min(1.0 - (centre.0 - 1.0).hypot(centre.1 - 5.0));
            assert!(
                past_the_chord > 1.5e-4,
                "{what}: fixture, the section stands between the chord and the rim"
            );
            let near_the_rim: Vec<Point3> = (0..8)
                .map(|k| polar(centre, 0.0, 5e-5, TAU * f64::from(k) / 8.0))
                .collect();
            assert!(
                !whole_turn || curved_section_misses_material(&material, &near_the_rim),
                "{what}: a section between the rim and a chord"
            );
        }
    }
}
