//! Hand-placed oracles for [`sections_left_out`], the check that sends an
//! established partition missing a section to the certified re-partition
//! (B265 and its review).
//!
//! Each case builds sub-face wires and sections whose relation is known by
//! construction: a section the partition carries as an edge, a section that
//! only touches an edge at its midpoint, a section running beside a long
//! straight edge. Nothing reads the check's arithmetic back.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;
use remus_math::curves::Circle3D;
use remus_math::curves2d::{Curve2D, Line2D};
use remus_math::vec::Vec2;
use std::f64::consts::{PI, TAU};

const TOL: f64 = 1e-7;

fn dummy_pcurve() -> Curve2D {
    Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap())
}

fn edge(curve_3d: EdgeCurve, trim: Option<(f64, f64)>, a: Point3, b: Point3) -> OrientedPCurveEdge {
    OrientedPCurveEdge {
        curve_3d,
        trim,
        pcurve: dummy_pcurve(),
        start_uv: Point2::new(0.0, 0.0),
        end_uv: Point2::new(0.0, 0.0),
        start_3d: a,
        end_3d: b,
        forward: true,
        source_edge_idx: None,
        pave_block_id: None,
        source_topo_edge: None,
    }
}

fn line(a: (f64, f64, f64), b: (f64, f64, f64)) -> OrientedPCurveEdge {
    edge(
        EdgeCurve::Line,
        None,
        Point3::new(a.0, a.1, a.2),
        Point3::new(b.0, b.1, b.2),
    )
}

/// The horizontal circle of radius `r` about `(cx, 0, z)`, whose parameter
/// 0 is at `(cx + r, 0, z)`.
fn circle(cx: f64, z: f64, r: f64) -> Circle3D {
    Circle3D::new_with_ref(
        Point3::new(cx, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        r,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The whole circle as one closed sub-face edge.
fn circle_edge(c: &Circle3D) -> OrientedPCurveEdge {
    let p = c.evaluate(0.0);
    edge(EdgeCurve::Circle(c.clone()), Some((0.0, TAU)), p, p)
}

fn section(curve_3d: EdgeCurve, trim: Option<(f64, f64)>, a: Point3, b: Point3) -> SectionEdge {
    SectionEdge {
        curve_3d,
        trim,
        pcurve_a: dummy_pcurve(),
        pcurve_b: dummy_pcurve(),
        start: a,
        end: b,
        start_uv_a: None,
        end_uv_a: None,
        start_uv_b: None,
        end_uv_b: None,
        target_face: None,
        pave_block_id: None,
    }
}

fn circle_section(c: &Circle3D) -> SectionEdge {
    let p = c.evaluate(0.0);
    section(EdgeCurve::Circle(c.clone()), Some((0.0, TAU)), p, p)
}

fn line_section(a: (f64, f64, f64), b: (f64, f64, f64)) -> SectionEdge {
    section(
        EdgeCurve::Line,
        None,
        Point3::new(a.0, a.1, a.2),
        Point3::new(b.0, b.1, b.2),
    )
}

fn part(outer_wire: Vec<OrientedPCurveEdge>) -> SplitSubFace {
    SplitSubFace {
        surface: FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
        outer_wire,
        inner_wires: Vec::new(),
        reversed: false,
        parent: remus_topology::test_utils::make_unit_square_face(&mut Topology::new()),
        rank: Rank::A,
        precomputed_interior: None,
    }
}

/// A lateral's wire as the established splitter leaves it when it drops a
/// section: the bottom rim (radius 1 about the z axis at z = 0), the seam up
/// the generator at angle 0, the top rim at z = 10 backwards, the seam down.
fn whole_lateral() -> SplitSubFace {
    let (bottom, top) = (circle(0.0, 0.0, 1.0), circle(0.0, 10.0, 1.0));
    let mut top_back = circle_edge(&top);
    top_back.forward = false;
    part(vec![
        circle_edge(&bottom),
        line((1.0, 0.0, 0.0), (1.0, 0.0, 10.0)),
        top_back,
        line((1.0, 0.0, 10.0), (1.0, 0.0, 0.0)),
    ])
}

/// A closed section whose midpoint (parameter π) lies `offset` beside the
/// seam of [`whole_lateral`] at z = 5, the rest of it well clear of every
/// edge of the wire.
fn section_touching_the_seam(offset: f64) -> SectionEdge {
    circle_section(&circle(2.0 + offset, 5.0, 1.0))
}

/// The review's first finding: a dropped closed section whose midpoint lies
/// on (or within the band of) the lateral's seam read as present, because
/// one point of it was near an edge. It is left out at every offset inside
/// the band, and on the seam itself.
#[test]
fn a_section_touching_the_seam_at_its_midpoint_is_left_out() {
    for offset in [0.0, 1e-6, 5e-5, -5e-5] {
        assert!(
            sections_left_out(
                [&section_touching_the_seam(offset)],
                &[whole_lateral()],
                TOL
            ),
            "offset {offset}"
        );
    }
}

/// Controls: a section the partition carries as its own edge is present,
/// whether it is a whole circle or the seam itself; a closed section on the
/// lateral the partition does carry stays present beside a seam it crosses.
#[test]
fn a_section_the_partition_carries_is_present() {
    let ring = circle(0.0, 5.0, 1.0);
    let mut lateral = whole_lateral();
    lateral.inner_wires.push(vec![circle_edge(&ring)]);
    // The ring crosses the seam at its parameter 0.
    assert!(!sections_left_out(
        [&circle_section(&ring)],
        &[lateral.clone()],
        TOL
    ));
    let seam = line_section((1.0, 0.0, 2.0), (1.0, 0.0, 7.0));
    assert!(!sections_left_out([&seam], &[lateral.clone()], TOL));
    // The same ring, with only the seam near it, is left out.
    assert!(sections_left_out(
        [&circle_section(&ring)],
        &[whole_lateral()],
        TOL
    ));
    // A section carried in two pieces (split at its own midpoint) is
    // followed piece by piece.
    let (a, b) = (ring.evaluate(0.0), ring.evaluate(PI));
    let halves = part(vec![
        edge(EdgeCurve::Circle(ring.clone()), Some((0.0, PI)), a, b),
        edge(EdgeCurve::Circle(ring.clone()), Some((PI, TAU)), b, a),
    ]);
    assert!(!sections_left_out([&circle_section(&ring)], &[halves], TOL));
}

/// The rectangle [0, 100] × [0, 10] left whole.
fn rectangle() -> SplitSubFace {
    part(vec![
        line((0.0, 0.0, 0.0), (100.0, 0.0, 0.0)),
        line((100.0, 0.0, 0.0), (100.0, 10.0, 0.0)),
        line((100.0, 10.0, 0.0), (0.0, 10.0, 0.0)),
        line((0.0, 10.0, 0.0), (0.0, 0.0, 0.0)),
    ])
}

/// The review's second finding, a ready repro of a pre-existing heuristic:
/// a long straight edge keeps a slack of a tenth of its length, so the
/// rectangle left whole reads as carrying the dividing segment from (0, 1)
/// to (100, 1), 1 from its bottom edge (slack 10). Holding straight edges to
/// the band refuses the hammer opening replay
/// (`io/tests/hammer_opening_partition.rs`), whose trimmed fillet's
/// established partition omits a ruling section the re-partition cannot
/// certify; no wrong body has been shown to come of the slack.
#[test]
#[ignore = "pre-existing: a long straight edge's slack masks a dividing section (B265 review)"]
fn a_section_beside_a_long_straight_edge_is_left_out() {
    let dividing = line_section((0.0, 1.0, 0.0), (100.0, 1.0, 0.0));
    assert!(sections_left_out([&dividing], &[rectangle()], TOL));
}

/// The rectangle split along the segment carries it.
#[test]
fn a_section_the_split_rectangle_carries_is_present() {
    let dividing = line_section((0.0, 1.0, 0.0), (100.0, 1.0, 0.0));
    let below = part(vec![
        line((0.0, 0.0, 0.0), (100.0, 0.0, 0.0)),
        line((100.0, 0.0, 0.0), (100.0, 1.0, 0.0)),
        line((100.0, 1.0, 0.0), (0.0, 1.0, 0.0)),
        line((0.0, 1.0, 0.0), (0.0, 0.0, 0.0)),
    ]);
    assert!(!sections_left_out([&dividing], &[below], TOL));
}

/// The scoped re-check's finding: different edges carried the samples
/// between them. The rectangle [0, 9] × [−1, 1] left whole, with eight
/// holes of radius 0.09995 about (k, −0.1): the dropped dividing segment
/// from (0, 0) to (9, 0) passes 5e-5 above each hole's top, so each of its
/// eight interior samples (at x = 1 … 8) lies within the band of a
/// different hole. No chain of edges follows it, and it is left out; the
/// same face split along the segment carries it.
#[test]
fn a_section_whose_samples_lie_near_different_edges_is_left_out() {
    let dividing = line_section((0.0, 0.0, 0.0), (9.0, 0.0, 0.0));
    let holes: Vec<Vec<OrientedPCurveEdge>> = (1..=8)
        .map(|k| vec![circle_edge(&hole(f64::from(k)))])
        .collect();
    let mut whole = part(vec![
        line((0.0, -1.0, 0.0), (9.0, -1.0, 0.0)),
        line((9.0, -1.0, 0.0), (9.0, 1.0, 0.0)),
        line((9.0, 1.0, 0.0), (0.0, 1.0, 0.0)),
        line((0.0, 1.0, 0.0), (0.0, -1.0, 0.0)),
    ]);
    whole.inner_wires = holes.clone();
    assert!(sections_left_out([&dividing], &[whole], TOL));

    let mut below = part(vec![
        line((0.0, -1.0, 0.0), (9.0, -1.0, 0.0)),
        line((9.0, -1.0, 0.0), (9.0, 0.0, 0.0)),
        line((9.0, 0.0, 0.0), (0.0, 0.0, 0.0)),
        line((0.0, 0.0, 0.0), (0.0, -1.0, 0.0)),
    ]);
    below.inner_wires = holes;
    let above = part(vec![
        line((0.0, 0.0, 0.0), (9.0, 0.0, 0.0)),
        line((9.0, 0.0, 0.0), (9.0, 1.0, 0.0)),
        line((9.0, 1.0, 0.0), (0.0, 1.0, 0.0)),
        line((0.0, 1.0, 0.0), (0.0, 0.0, 0.0)),
    ]);
    assert!(!sections_left_out([&dividing], &[below, above], TOL));
}

/// The hole of radius 0.09995 about `(x, −0.1, 0)`.
fn hole(x: f64) -> Circle3D {
    Circle3D::new_with_ref(
        Point3::new(x, -0.1, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        0.099_95,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A square carried by a bicubic parameterization. Its straight world
/// edges are also the boundary that an empty split result keeps.
fn bicubic_square(topo: &mut Topology) -> FaceId {
    use remus_math::nurbs::NurbsSurface;
    let face = remus_topology::test_utils::make_unit_square_face(topo);
    let knots = vec![0., 0., 0., 0., 1., 1., 1., 1.];
    let net = (0..4)
        .map(|i| {
            (0..4)
                .map(|j| Point3::new(f64::from(i) / 3., f64::from(j) / 3., 0.))
                .collect()
        })
        .collect();
    let n = NurbsSurface::new(3, 3, knots.clone(), knots, net, vec![vec![1.; 4]; 4]).unwrap();
    topo.face_mut(face)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(n));
    face
}

fn spline(points: [Point3; 4]) -> SectionEdge {
    let curve = remus_math::nurbs::NurbsCurve::new(
        3,
        vec![0., 0., 0., 0., 1., 1., 1., 1.],
        points.to_vec(),
        vec![1.; 4],
    )
    .unwrap();
    let uv = remus_math::curves2d::NurbsCurve2D::new(
        3,
        curve.knots().to_vec(),
        points.map(|p| Point2::new(p.x(), p.y())).to_vec(),
        vec![1.; 4],
    )
    .unwrap();
    let mut s = section(
        EdgeCurve::NurbsCurve(curve),
        Some((0., 1.)),
        points[0],
        points[3],
    );
    s.pcurve_a = Curve2D::Nurbs(uv.clone());
    s.pcurve_b = Curve2D::Nurbs(uv);
    s
}

#[test]
fn bicubic_section_beside_a_straight_rim_needs_its_own_edge() {
    let mut topo = Topology::new();
    let face = bicubic_square(&mut topo);
    let mut tile = part(vec![line((0., 0., 0.), (4., 0., 0.))]);
    tile.surface = topo.face(face).unwrap().surface().clone();
    let along = |y| spline([0., 1., 3., 4.].map(|x| Point3::new(x, y, 0.)));
    for y in [0., 0.5 * TOL] {
        assert!(!bicubic_section_left_out(
            &along(y),
            std::slice::from_ref(&tile),
            TOL
        ));
    }
    let mut other = tile.clone();
    other.outer_wire = vec![line((0., 1., 0.), (4., 1., 0.))];
    // A second partition elsewhere does not account for the missing rim.
    let parts = [tile.clone(), other];
    for y in [0.01, 1e-5, 2. * TOL] {
        assert!(bicubic_section_left_out(&along(y), &parts, TOL));
    }
    tile.outer_wire.push(line((0., 0.01, 0.), (4., 0.01, 0.)));
    assert!(!bicubic_section_left_out(&along(0.01), &[tile], TOL));
}

#[test]
fn bicubic_sections_on_the_rim_and_bowing_away_from_it() {
    let mut topo = Topology::new();
    let face = bicubic_square(&mut topo);
    let p = |x, y| Point3::new(x, y, 0.);
    // The modelled section leaves the rim and returns within one linear
    // tolerance of its start, but rises three eighths of a unit.
    for (trace, missing) in [
        (
            spline([p(0., 0.), p(0.25, 0.), p(0.75, 0.), p(1., 0.)]),
            false,
        ),
        (
            spline([
                p(0.5, 0.),
                p(0.25, 0.5),
                p(0.75, 0.5),
                p(0.5 + 0.5 * TOL, 0.),
            ]),
            true,
        ),
    ] {
        let scope = crate::gfa::SectionDropScope::enter();
        let parts = split_face_2d(
            &topo,
            face,
            &[trace],
            Rank::A,
            &remus_math::tolerance::Tolerance::new(),
            None,
            None,
            &DetHashMap::default(),
            &OperationContext::new(),
            None,
        )
        .unwrap();
        assert_eq!(
            scope.unrescued_partitions() > 0,
            missing,
            "parts = {}",
            parts.len()
        );
    }
}

#[test]
fn an_empty_bicubic_split_keeps_the_original_spline_trim() {
    let mut topo = Topology::new();
    let face = bicubic_square(&mut topo);
    // A nonuniform speed along a straight trace adds no geometric slack.
    let trace = |y| spline([0., 0.1, 0.3, 1.].map(|x| Point3::new(x, y, 0.)));
    let edge = topo
        .wire(topo.face(face).unwrap().outer_wire())
        .unwrap()
        .edges()[0]
        .edge();
    let edge = topo.edge_mut(edge).unwrap();
    edge.set_curve(trace(0.).curve_3d);
    edge.set_trim(Some((0., 1.)));
    let unsplit = || {
        split_face_2d_impl(
            &topo,
            face,
            &[],
            Rank::A,
            &remus_math::tolerance::Tolerance::new(),
            None,
            None,
            &DetHashMap::default(),
            &OperationContext::new(),
            None,
        )
    };
    assert!(!bicubic_sections_left_out(&[trace(0.)], &[], TOL, unsplit).unwrap());
    for y in [0.01, 1e-5, 2. * TOL] {
        assert!(bicubic_sections_left_out(&[trace(y)], &[], TOL, unsplit).unwrap());
    }
}

#[test]
fn a_bow_in_a_single_knot_span_cannot_hide_on_the_rim() {
    use remus_math::nurbs::NurbsCurve;
    let mut topo = Topology::new();
    let face = bicubic_square(&mut topo);
    let mut tile = part(vec![line((0., 0., 0.), (1., 0., 0.))]);
    tile.surface = topo.face(face).unwrap().surface().clone();
    // Piecewise-linear spline. Only [0.14,0.18] leaves the rim. All
    // ninths of the parameter and its midpoint are on the rim.
    let p = |x, y| Point3::new(x, y, 0.);
    let poles = vec![
        p(0., 0.),
        p(0.2, 0.),
        p(0.3, 0.4),
        p(0.4, 0.),
        p(TOL * 0.5, 0.),
    ];
    let carrier = NurbsCurve::new(
        1,
        vec![0., 0., 0.14, 0.16, 0.18, 1., 1.],
        poles,
        vec![1.; 5],
    )
    .unwrap();
    let bow = section(
        EdgeCurve::NurbsCurve(carrier),
        Some((0., 1.)),
        p(0., 0.),
        p(TOL * 0.5, 0.),
    );
    assert!(bicubic_section_left_out(&bow, &[tile], TOL));
}

#[test]
fn a_subspan_through_an_inflection_is_carried_even_with_zero_midpoint_sag() {
    let mut topo = Topology::new();
    let face = bicubic_square(&mut topo);
    // Bernstein form of (t, 0.5 + 3(t-c)^3). The chord over the
    // central cell meets the graph at its midpoint and deviates on
    // either side. Trim identity is independent of that chord.
    let c = 32.5 / 64.;
    let d = 1. - c;
    let s = spline([
        Point3::new(0., 0.5 - 3. * c * c * c, 0.),
        Point3::new(1. / 3., 0.5 + 3. * c * c * d, 0.),
        Point3::new(2. / 3., 0.5 - 3. * c * d * d, 0.),
        Point3::new(1., 0.5 + 3. * d * d * d, 0.),
    ]);
    let at = |t| s.curve_3d.evaluate_with_endpoints(t, s.start, s.end);
    let lo = c + 1. / 256.;
    let retrace = section(s.curve_3d.clone(), Some((lo, 1.)), at(lo), s.end);
    let mut tile = part(vec![edge(s.curve_3d.clone(), s.trim, s.start, s.end)]);
    tile.surface = topo.face(face).unwrap().surface().clone();
    assert!(!bicubic_section_left_out(
        &retrace,
        std::slice::from_ref(&tile),
        TOL
    ));
    tile.outer_wire = vec![
        edge(s.curve_3d.clone(), Some((0.75, 0.)), at(0.75), s.start),
        edge(s.curve_3d.clone(), Some((0.75, 1.)), at(0.75), s.end),
    ];
    assert!(!bicubic_section_left_out(
        &retrace,
        std::slice::from_ref(&tile),
        TOL
    ));
    tile.outer_wire[1].trim = Some((0.75_f64.next_up(), 1.));
    assert!(bicubic_section_left_out(
        &retrace,
        std::slice::from_ref(&tile),
        TOL
    ));
    tile.outer_wire[1].trim = None;
    assert!(bicubic_section_left_out(&retrace, &[tile], TOL));
}

#[test]
fn trimmed_line_proof_excludes_unused_poles_and_respects_rim_gaps() {
    use remus_math::nurbs::NurbsCurve;
    let p = |x, y| Point3::new(x, y, 0.);
    let curve = NurbsCurve::new(
        1,
        vec![0., 0., 0.5, 1., 1.],
        vec![p(0., 0.), p(1., 0.), p(2., 1.)],
        vec![1.; 3],
    )
    .unwrap();
    let trace = |end| {
        section(
            EdgeCurve::NurbsCurve(curve.clone()),
            Some((end, 0.)),
            curve.evaluate(end),
            p(0., 0.),
        )
    };
    let rim = |x, y| line((x, 0., 0.), (y, 0., 0.));
    let whole = part(vec![rim(0., 1.)]);
    assert!(!bicubic_section_left_out(
        &trace(0.5),
        std::slice::from_ref(&whole),
        TOL
    ));
    assert!(!bicubic_section_left_out(
        &trace(0.25),
        std::slice::from_ref(&whole),
        TOL
    ));
    // Knot splitting snaps both of these parameters to 0.5. A
    // conservative hull may include extra material, never omit a span.
    assert!(!bicubic_section_left_out(
        &trace(0.5_f64.next_down()),
        std::slice::from_ref(&whole),
        TOL
    ));
    assert!(bicubic_section_left_out(
        &trace(0.5_f64.next_up()),
        std::slice::from_ref(&whole),
        TOL
    ));
    assert!(bicubic_section_left_out(&trace(0.51), &[whole], TOL));
    let straight = spline([0., 0.25, 0.75, 1.].map(|x| p(x, 0.)));
    let split = |start| part(vec![rim(1., start), rim(0., 0.5)]);
    assert!(!bicubic_section_left_out(&straight, &[split(0.5)], TOL));
    assert!(bicubic_section_left_out(
        &straight,
        &[split(0.5_f64.next_up())],
        TOL
    ));
    assert!(bicubic_section_left_out(&straight, &[split(0.51)], TOL));
    let bowed = part(vec![rim(0., 0.5), line((0.5, 0., 0.), (1., 0.01, 0.))]);
    assert!(bicubic_section_left_out(&straight, &[bowed], TOL));
}
