//! Round corners: a corner between straight runs replaced by the tangent arc
//! of the given radius. The profile's centroid rides the centre line, so by
//! Pappus every volume is the profile's area times the rounded centre line's
//! length.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_math::curves::Circle3D;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::builder::{make_circle_edge, make_line_edge, make_polygon_wire};
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::*;

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn round(radius: f64) -> ExactSweepOptions {
    ExactSweepOptions {
        corner: ExactSweepCorner::Round { radius },
        ..ExactSweepOptions::default()
    }
}

/// A disc of radius `r` about the origin in `x = 0`.
fn disc(topo: &mut Topology, r: f64) -> FaceId {
    let edge = make_circle_edge(topo, p(0.0, 0.0, 0.0), X, r, 1e-7).unwrap();
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: X, d: 0.0 },
    ))
}

/// A 2 × 2 square about the origin in `x = 0`.
fn square(topo: &mut Topology) -> FaceId {
    let wire = make_polygon_wire(
        topo,
        &[
            p(0.0, -1.0, -1.0),
            p(0.0, 1.0, -1.0),
            p(0.0, 1.0, 1.0),
            p(0.0, -1.0, 1.0),
        ],
        1e-7,
    )
    .unwrap();
    topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: X, d: 0.0 },
    ))
}

fn line(topo: &mut Topology, a: Point3, b: Point3) -> EdgeId {
    make_line_edge(topo, a, b, 1e-7).unwrap()
}

/// 20 along +X, then 20 along +Y.
fn ell(topo: &mut Topology) -> Vec<EdgeId> {
    vec![
        line(topo, p(0.0, 0.0, 0.0), p(20.0, 0.0, 0.0)),
        line(topo, p(20.0, 0.0, 0.0), p(20.0, 20.0, 0.0)),
    ]
}

fn rel(measured: f64, exact: f64) -> f64 {
    (measured - exact).abs() / exact.abs()
}

/// `(open, non-manifold)`: mesh edges used by one triangle, and by more than
/// two (a band stitched to rims it does not bound shows either, or only the
/// second: review of #2423).
fn mesh_defects(mesh: &crate::tessellate::TriangleMesh) -> (usize, usize) {
    use std::collections::BTreeMap;
    let mut uses: BTreeMap<(u32, u32), i32> = BTreeMap::new();
    for t in mesh.indices.chunks(3) {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    (
        uses.values().filter(|&&c| c == 1).count(),
        uses.values().filter(|&&c| c > 2).count(),
    )
}

/// Valid, and meshed closed and manifold at deflections 0.05 and 0.01.
fn assert_closed(topo: &Topology, solid: SolidId, label: &str) {
    let report = crate::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {report:?}");
    for deflection in [0.05, 0.01] {
        let mesh = crate::tessellate::tessellate_solid(topo, solid, deflection).unwrap();
        assert_eq!(
            mesh_defects(&mesh),
            (0, 0),
            "{label}: closed and manifold at {deflection}"
        );
    }
}

fn assert_solid(topo: &Topology, solid: SolidId, exact: f64, label: &str) {
    assert_closed(topo, solid, label);
    let measured = crate::measure::solid_volume(topo, solid, 0.05).unwrap();
    assert!(
        rel(measured, exact) < 1e-9,
        "{label}: solid_volume {measured} vs {exact}"
    );
}

/// `(planes, cylinders, tori, nurbs)`.
fn census(topo: &Topology, solid: SolidId) -> (usize, usize, usize, usize) {
    let mut c = (0, 0, 0, 0);
    for face in solid_faces(topo, solid).unwrap() {
        match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { .. } => c.0 += 1,
            FaceSurface::Cylinder(_) => c.1 += 1,
            FaceSurface::Torus(_) => c.2 += 1,
            FaceSurface::Nurbs(_) => c.3 += 1,
            other => panic!("unexpected {}", other.type_tag()),
        }
    }
    c
}

#[test]
fn a_round_corner_bends_a_tube_through_one_torus_band() {
    let mut topo = Topology::new();
    let profile = disc(&mut topo, 1.0);
    let path = ell(&mut topo);
    let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(5.0)).unwrap();
    assert_eq!(census(&topo, solid), (2, 2, 1, 0));
    let centre_line = 2.0 * 15.0 + 5.0 * FRAC_PI_2;
    assert_solid(&topo, solid, PI * centre_line, "tube");
}

#[test]
fn a_round_corner_keeps_a_square_flat_and_round() {
    let mut topo = Topology::new();
    let profile = square(&mut topo);
    let path = ell(&mut topo);
    let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(3.0)).unwrap();
    let centre_line = 2.0 * 17.0 + 3.0 * FRAC_PI_2;
    assert_solid(&topo, solid, 4.0 * centre_line, "square");
}

#[test]
fn every_corner_of_a_closed_square_path_is_rounded_into_a_ring() {
    let mut topo = Topology::new();
    let corners = [
        p(0.0, -10.0, 0.0),
        p(0.0, 10.0, 0.0),
        p(-20.0, 10.0, 0.0),
        p(-20.0, -10.0, 0.0),
    ];
    // Closed: the profile in x = 0 crosses the first run, at its middle.
    let path: Vec<EdgeId> = (0..4)
        .map(|k| line(&mut topo, corners[k], corners[(k + 1) % 4]))
        .collect();
    let profile = {
        // A disc square to +Y, on the first run.
        let edge = make_circle_edge(&mut topo, p(0.0, 0.0, 0.0), Y, 1.0, 1e-7).unwrap();
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
        topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane { normal: Y, d: 0.0 },
        ))
    };
    let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(4.0)).unwrap();
    let centre_line = 2.0 * (20.0 - 8.0) + 2.0 * (20.0 - 8.0) + 2.0 * PI * 4.0;
    assert_solid(&topo, solid, PI * centre_line, "ring");
}

/// A quarter arc of radius 10 about `centre` in `z = 0`, counter-clockwise
/// about +Z from angle `a` to `a + π/2`.
fn quarter(topo: &mut Topology, centre: Point3, a: f64) -> EdgeId {
    let circle = Circle3D::with_axes(centre, Z, 10.0, X, Y).unwrap();
    let start = topo.add_vertex(Vertex::new(circle.evaluate(a), 1e-7));
    let end = topo.add_vertex(Vertex::new(circle.evaluate(a + FRAC_PI_2), 1e-7));
    let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle));
    edge.set_trim(Some((a, a + FRAC_PI_2)));
    topo.add_edge(edge)
}

/// A disc of radius 1 at `at`, square to `normal`.
fn disc_at(topo: &mut Topology, at: Point3, normal: Vec3) -> FaceId {
    let edge = make_circle_edge(topo, at, normal, 1.0, 1e-7).unwrap();
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal,
            d: crate::dot_normal_point(normal, at),
        },
    ))
}

/// A line arriving along +Y at (10, 0) meets, square, a radius-10 arc about
/// (10, 10) leaving along +X. Rounded with radius 2: the line offset to x = 2
/// meets the arc's circle offset outward to 12 at (2, 10 − √140) from the
/// corner, so the line keeps 20 − (√140 − 10), the fillet turns π/2 − θ and
/// the arc keeps π/2 − θ, with sin θ = 2/12.
#[test]
fn a_round_corner_next_to_an_arc_is_exact() {
    let mut topo = Topology::new();
    let profile = disc_at(&mut topo, p(10.0, -20.0, 0.0), Y);
    let path = [
        line(&mut topo, p(10.0, -20.0, 0.0), p(10.0, 0.0, 0.0)),
        quarter(&mut topo, p(10.0, 10.0, 0.0), -FRAC_PI_2),
    ];
    let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(2.0)).unwrap();
    let theta = (2.0_f64 / 12.0).asin();
    let centre_line =
        (20.0 - (140.0_f64.sqrt() - 10.0)) + 2.0 * (FRAC_PI_2 - theta) + 10.0 * (FRAC_PI_2 - theta);
    assert_eq!(census(&topo, solid), (2, 1, 2, 0));
    assert_solid(&topo, solid, PI * centre_line, "line then arc");
}

/// Two radius-10 quarter arcs meeting square at (10, 0): one about the
/// origin arriving along +Y, one about (10, 10) leaving along +X. Their
/// circles offset outward to 12 meet at the fillet's centre q on the line
/// x + y = 10; each arc keeps the turn from its start to its foot.
#[test]
fn a_round_corner_between_two_arcs_is_exact() {
    let mut topo = Topology::new();
    let profile = disc_at(&mut topo, p(0.0, -10.0, 0.0), X);
    let path = [
        quarter(&mut topo, p(0.0, 0.0, 0.0), -FRAC_PI_2),
        quarter(&mut topo, p(10.0, 10.0, 0.0), -FRAC_PI_2),
    ];
    let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(2.0)).unwrap();
    // q = (5, 5) + h (1, −1)/√2 with h = √(144 − 50).
    let h = (144.0_f64 - 50.0).sqrt();
    let q = (5.0 + h / 2.0_f64.sqrt(), 5.0 - h / 2.0_f64.sqrt());
    // Each foot's turn from its arc's start, by symmetry the same.
    let kept = FRAC_PI_2 + q.1.atan2(q.0);
    let foot_a = (q.0 * 10.0 / 12.0, q.1 * 10.0 / 12.0);
    let foot_b = (
        10.0 + (q.0 - 10.0) * 10.0 / 12.0,
        10.0 + (q.1 - 10.0) * 10.0 / 12.0,
    );
    let (u, v) = (
        (foot_a.0 - q.0, foot_a.1 - q.1),
        (foot_b.0 - q.0, foot_b.1 - q.1),
    );
    let fillet = (u.0 * v.1 - u.1 * v.0).abs().atan2(u.0 * v.0 + u.1 * v.1);
    let centre_line = 2.0 * 10.0 * kept + 2.0 * fillet;
    assert_solid(&topo, solid, PI * centre_line, "arc then arc");
}

/// Review regression: a fillet that turns a half circle. A line along +X to
/// the origin meets a radius-10 arc about (−8, −6) that starts there,
/// counter-clockwise; the radius-2 fillet about (−8, 2) touches the line at
/// (−8, 0) and the arc at (−8, 4), half a turn apart.
#[test]
fn a_half_turn_fillet_is_built() {
    let mut topo = Topology::new();
    let profile = disc_at(&mut topo, p(-20.0, 0.0, 0.0), X);
    let start = 0.6_f64.atan2(0.8); // the origin's angle about (−8, −6)
    let end = 120.0_f64.to_radians();
    let circle = Circle3D::with_axes(p(-8.0, -6.0, 0.0), Z, 10.0, X, Y).unwrap();
    let a = topo.add_vertex(Vertex::new(p(0.0, 0.0, 0.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(circle.evaluate(end), 1e-7));
    let mut arc = Edge::new(a, b, EdgeCurve::Circle(circle));
    arc.set_trim(Some((start, end)));
    let arc = topo.add_edge(arc);
    let path = [line(&mut topo, p(-20.0, 0.0, 0.0), p(0.0, 0.0, 0.0)), arc];
    let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(2.0)).unwrap();
    // The line keeps 12, the fillet turns π, the arc keeps from (−8, 4)
    // (straight up from its centre, π/2) to 120°.
    let centre_line = 12.0 + 2.0 * PI + 10.0 * (end - FRAC_PI_2);
    assert_solid(&topo, solid, PI * centre_line, "half-turn fillet");
}

/// Review regression: a 179.9° turn, far too sharp to mitre, takes a round
/// corner when its runs are long enough.
#[test]
fn a_hairpin_takes_a_round_corner() {
    let mut topo = Topology::new();
    let profile = disc_at(&mut topo, p(0.0, 0.0, 0.0), X);
    let turn = 179.9_f64.to_radians();
    let corner = p(3000.0, 0.0, 0.0);
    let back = p(3000.0 + 3000.0 * turn.cos(), 3000.0 * turn.sin(), 0.0);
    let path = [
        line(&mut topo, p(0.0, 0.0, 0.0), corner),
        line(&mut topo, corner, back),
    ];
    let options = round(2.0);
    match sweep_exact_with_options(&mut topo, profile, &path, &options) {
        Ok(solid) => {
            let report = crate::validate::validate_solid(&topo, solid).unwrap();
            assert!(report.is_valid(), "{report:?}");
        }
        // A radius-1 disc does not fit inside a radius-2 hairpin's runs, which
        // pass 4 apart near the bend: the clearance check may refuse it, but
        // by type, never as a mitre.
        Err(OperationsError::InvalidInput { reason }) => {
            assert!(!reason.contains("mitre"), "{reason}");
        }
        Err(other) => panic!("{other:?}"),
    }
}

#[test]
fn round_corner_refusals_are_typed_and_leave_the_topology_unchanged() {
    type Build = fn(&mut Topology) -> Result<SolidId, OperationsError>;
    let cases: [(&str, Build, bool, &str); 6] = [
        (
            "a radius too large for its run",
            |topo| {
                let profile = disc(topo, 1.0);
                let path = ell(topo);
                sweep_exact_with_options(topo, profile, &path, &round(25.0))
            },
            false,
            "no round corner of radius 25 fits",
        ),
        (
            "a radius smaller than the profile",
            |topo| {
                let profile = disc(topo, 2.0);
                let path = ell(topo);
                sweep_exact_with_options(topo, profile, &path, &round(1.0))
            },
            false,
            "",
        ),
        (
            "a corner out of the plane of the arc beside it",
            |topo| {
                // The line arrives along +Y; the arc leaves along +X but
                // curves up in the plane y = 0 (about −Y), so the corner's
                // plane (z = 0) is not the arc's.
                let profile = disc_at(topo, p(10.0, -20.0, 0.0), Y);
                let circle = Circle3D::with_axes(p(10.0, 0.0, 10.0), -Y, 10.0, -Z, X).unwrap();
                let a = topo.add_vertex(Vertex::new(p(10.0, 0.0, 0.0), 1e-7));
                let b = topo.add_vertex(Vertex::new(circle.evaluate(FRAC_PI_2), 1e-7));
                let mut arc = Edge::new(a, b, EdgeCurve::Circle(circle));
                arc.set_trim(Some((0.0, FRAC_PI_2)));
                let arc = topo.add_edge(arc);
                let path = [line(topo, p(10.0, -20.0, 0.0), p(10.0, 0.0, 0.0)), arc];
                sweep_exact_with_options(topo, profile, &path, &round(2.0))
            },
            true,
            "out of the plane",
        ),
        (
            "a round corner on a sweep that keeps its orientation",
            |topo| {
                let profile = disc(topo, 1.0);
                let path = ell(topo);
                let options = ExactSweepOptions {
                    orientation: ExactSweepOrientation::KeepProfile,
                    ..round(3.0)
                };
                sweep_exact_with_options(topo, profile, &path, &options)
            },
            true,
            "turns with its path",
        ),
        (
            "a non-positive radius",
            |topo| {
                let profile = disc(topo, 1.0);
                let path = ell(topo);
                sweep_exact_with_options(topo, profile, &path, &round(0.0))
            },
            false,
            "finite positive radius",
        ),
        (
            "a round corner with a scale",
            |topo| {
                let profile = disc(topo, 1.0);
                let path = ell(topo);
                let options = ExactSweepOptions {
                    end_scale: 2.0,
                    ..round(3.0)
                };
                sweep_exact_with_options(topo, profile, &path, &options)
            },
            true,
            "turns with its path",
        ),
    ];
    for (label, build, is_unsupported, phrase) in cases {
        let mut topo = Topology::new();
        let error = build(&mut topo).expect_err(label);
        let reason = match &error {
            OperationsError::Unsupported { reason, .. } if is_unsupported => reason.clone(),
            OperationsError::InvalidInput { reason } if !is_unsupported => reason.clone(),
            other => panic!("{label}: wrong refusal {other:?}"),
        };
        assert!(reason.contains(phrase), "{label}: {reason}");
        assert_eq!(topo.num_faces(), 1, "{label}: faces left behind");
    }
}

/// Two tangent rounds that use up the straight between them exactly
/// (#2033): an S-bend whose 10-long middle run is taken 5 by each radius-5
/// round. The rounds meet tangentially where the run was, and the run is
/// left out. It was refused for keeping no positive length; the same at
/// 1e5 out.
#[test]
fn rounds_that_use_up_the_run_between_them_meet_tangentially() {
    for offset in [0.0, 1e5] {
        let label = format!("S-bend at {offset}");
        let mut topo = Topology::new();
        let o = |x: f64, y: f64| p(offset + x, offset + y, 0.0);
        let profile = disc_at(&mut topo, o(0.0, 0.0), X);
        let path = [
            line(&mut topo, o(0.0, 0.0), o(20.0, 0.0)),
            line(&mut topo, o(20.0, 0.0), o(20.0, 10.0)),
            line(&mut topo, o(20.0, 10.0), o(40.0, 10.0)),
        ];
        let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(5.0)).unwrap();
        assert_eq!(census(&topo, solid), (2, 2, 2, 0), "{label}");
        assert_solid(&topo, solid, PI * (30.0 + 5.0 * PI), &label);
    }
}

/// A run used up between a round on a straight corner and a round beside
/// an arc: up +Y from (20, 0) to (20, h), then a radius-20 arc about
/// (20, h + 20) leaving along +X. The radius-5 round against the arc
/// touches the run 5 above its start (its centre (25, 5) is 25 from the
/// arc's, so h = √600 − 15), where the first round leaves it.
#[test]
fn a_run_used_up_beside_an_arc_is_left_out() {
    let h = 600.0_f64.sqrt() - 15.0;
    let mut topo = Topology::new();
    let profile = disc_at(&mut topo, p(0.0, 0.0, 0.0), X);
    let circle = Circle3D::with_axes(p(20.0, h + 20.0, 0.0), Z, 20.0, X, Y).unwrap();
    let a = topo.add_vertex(Vertex::new(p(20.0, h, 0.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
    let mut arc = Edge::new(a, b, EdgeCurve::Circle(circle));
    arc.set_trim(Some((-FRAC_PI_2, 0.0)));
    let arc = topo.add_edge(arc);
    let path = [
        line(&mut topo, p(0.0, 0.0, 0.0), p(20.0, 0.0, 0.0)),
        line(&mut topo, p(20.0, 0.0, 0.0), p(20.0, h, 0.0)),
        arc,
    ];
    let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(5.0)).unwrap();
    // The second round touches the arc at the angle of (25, 5) about its
    // centre, and turns as far as the arc then keeps to its end.
    let touch = (-600.0_f64.sqrt()).atan2(5.0);
    let centre_line = 15.0 + 5.0 * FRAC_PI_2 + 5.0 * -touch + 20.0 * -touch;
    assert_eq!(census(&topo, solid), (2, 1, 3, 0));
    assert_solid(&topo, solid, PI * centre_line, "run used up beside an arc");
}

/// A closed 10 × 10 square path rounded at radius 5: every run is used up,
/// and the ring is four quarter turns of one circle.
#[test]
fn a_square_rounded_at_half_its_side_is_a_whole_ring() {
    let mut topo = Topology::new();
    let corners = [
        p(0.0, -5.0, 0.0),
        p(0.0, 5.0, 0.0),
        p(-10.0, 5.0, 0.0),
        p(-10.0, -5.0, 0.0),
    ];
    let path: Vec<EdgeId> = (0..4)
        .map(|k| line(&mut topo, corners[k], corners[(k + 1) % 4]))
        .collect();
    let profile = disc_at(&mut topo, p(0.0, 0.0, 0.0), Y);
    let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(5.0)).unwrap();
    assert_eq!(census(&topo, solid), (0, 0, 4, 0));
    assert_solid(&topo, solid, PI * 2.0 * PI * 5.0, "square ring");
}

/// Rounds that would overlap on the run between them (a 9.99 run between two
/// radius-5 rounds) are still refused, by type, with the topology unchanged;
/// a run they leave 0.01 of keeps it.
#[test]
fn rounds_that_overlap_are_refused_and_a_short_kept_run_is_built() {
    let mut topo = Topology::new();
    let profile = disc_at(&mut topo, p(0.0, 0.0, 0.0), X);
    let path = [
        line(&mut topo, p(0.0, 0.0, 0.0), p(20.0, 0.0, 0.0)),
        line(&mut topo, p(20.0, 0.0, 0.0), p(20.0, 9.99, 0.0)),
        line(&mut topo, p(20.0, 9.99, 0.0), p(40.0, 9.99, 0.0)),
    ];
    let faces = topo.num_faces();
    let refused = sweep_exact_with_options(&mut topo, profile, &path, &round(5.0));
    assert!(
        matches!(refused, Err(OperationsError::InvalidInput { .. })),
        "{refused:?}"
    );
    assert_eq!(topo.num_faces(), faces);

    let mut topo = Topology::new();
    let profile = disc_at(&mut topo, p(0.0, 0.0, 0.0), X);
    let path = [
        line(&mut topo, p(0.0, 0.0, 0.0), p(20.0, 0.0, 0.0)),
        line(&mut topo, p(20.0, 0.0, 0.0), p(20.0, 10.01, 0.0)),
        line(&mut topo, p(20.0, 10.01, 0.0), p(40.0, 10.01, 0.0)),
    ];
    let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(5.0)).unwrap();
    assert_eq!(census(&topo, solid), (2, 3, 2, 0));
    assert_solid(&topo, solid, PI * (30.01 + 5.0 * PI), "short kept run");
}

/// An arc, a run up +Y of half-length `h`, then an arc, each corner square
/// and rounded at radius 5 on opposite sides (an S): radius-20 arcs about
/// (20, −h − 20), clockwise from (0, −h − 20) to (20, −h) arriving along +X,
/// and about (20, h + 20), counter-clockwise from (20, h) leaving along +X;
/// the whole path moved by `offset` along x and y.
fn arc_run_arc(topo: &mut Topology, h: f64, offset: f64) -> (FaceId, Vec<EdgeId>) {
    arc_run_arc_at(topo, h, offset, offset)
}

/// [`arc_run_arc`] moved by `dx` along x and `dy` along y.
fn arc_run_arc_at(topo: &mut Topology, h: f64, dx: f64, dy: f64) -> (FaceId, Vec<EdgeId>) {
    let o = |x: f64, y: f64| p(dx + x, dy + y, 0.0);
    let below = Circle3D::with_axes(o(20.0, -h - 20.0), -Z, 20.0, X, -Y).unwrap();
    let start = topo.add_vertex(Vertex::new(below.evaluate(PI), 1e-7));
    let foot = topo.add_vertex(Vertex::new(o(20.0, -h), 1e-7));
    let mut first = Edge::new(start, foot, EdgeCurve::Circle(below));
    first.set_trim(Some((PI, 1.5 * PI)));
    let first = topo.add_edge(first);
    let above = Circle3D::with_axes(o(20.0, h + 20.0), Z, 20.0, X, Y).unwrap();
    let head = topo.add_vertex(Vertex::new(o(20.0, h), 1e-7));
    let end = topo.add_vertex(Vertex::new(above.evaluate(0.0), 1e-7));
    let mut last = Edge::new(head, end, EdgeCurve::Circle(above));
    last.set_trim(Some((-FRAC_PI_2, 0.0)));
    let last = topo.add_edge(last);
    let run = line(topo, o(20.0, -h), o(20.0, h));
    let profile = disc_at(topo, o(0.0, -h - 20.0), Y);
    (profile, vec![first, run, last])
}

/// Two rounds beside arcs that use up the run between them exactly
/// (#2033): with `h = √600 − 20` each radius-5 round, 25 from its arc's
/// centre, touches the run at its middle (the rounds' centres (15, 0) and
/// (25, 0)), so the run is left out and the rounds meet tangentially there.
/// Each round and the arc it meets turn `acos(1/5)` (the angle between the
/// round's touch points about its centre, and the arc's), so the centre line
/// is `2 (20 + 5) acos(1/5)`. The same at 1e5 out.
#[test]
fn rounds_beside_two_arcs_use_up_the_run_between_them() {
    let h = 600.0_f64.sqrt() - 20.0;
    let centre_line = 50.0 * 0.2_f64.acos();
    for offset in [0.0, 1e5] {
        let label = format!("arc, run, arc at {offset}");
        let mut topo = Topology::new();
        let (profile, path) = arc_run_arc(&mut topo, h, offset);
        let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(5.0)).unwrap();
        assert_eq!(census(&topo, solid), (2, 0, 4, 0), "{label}");
        assert_solid(&topo, solid, PI * centre_line, &label);
    }
}

/// Its neighbours: a run 0.02 short of what the two rounds need makes them
/// overlap, refused by type with the topology unchanged; a run 0.02 longer
/// keeps the 0.02 between them as a cylinder.
#[test]
fn rounds_beside_two_arcs_overlap_or_keep_the_rest_of_the_run() {
    let exhausted = 600.0_f64.sqrt() - 20.0;
    let mut topo = Topology::new();
    let (profile, path) = arc_run_arc(&mut topo, exhausted - 0.01, 0.0);
    let (faces, slots) = (topo.num_faces(), topo.allocated_slot_count());
    let refused = sweep_exact_with_options(&mut topo, profile, &path, &round(5.0));
    assert!(
        matches!(&refused, Err(OperationsError::InvalidInput { reason })
            if reason.starts_with("no round corner of radius 5 fits at joint 2")),
        "{refused:?}"
    );
    assert_eq!(topo.num_faces(), faces);
    assert_eq!(topo.allocated_slot_count(), slots);

    let mut topo = Topology::new();
    let (profile, path) = arc_run_arc(&mut topo, exhausted + 0.01, 0.0);
    let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(5.0)).unwrap();
    assert_eq!(census(&topo, solid), (2, 1, 4, 0));
    let centre_line = 50.0f64.mul_add(0.2_f64.acos(), 0.02);
    assert_solid(&topo, solid, PI * centre_line, "kept 0.02 of the run");
}

/// Review of #2423: rounds that overlap by 2e-7 (a 9.9999998 run between two
/// radius-5 rounds) are refused wherever the path lies: moving it 1e8 along
/// x, square to the run, once let the overlap pass as rounding of x. The
/// exact 10 run still builds there, and so does the two-arc run.
#[test]
fn an_overlap_square_to_a_far_offset_is_still_refused() {
    for offset in [0.0, 1e8, -1e8] {
        let label = format!("at x = {offset}");
        let o = |x: f64, y: f64| p(offset + x, y, 0.0);
        for (rise, builds) in [(9.999_999_8, false), (10.0, true)] {
            let mut topo = Topology::new();
            let profile = disc_at(&mut topo, o(0.0, 0.0), X);
            let path = [
                line(&mut topo, o(0.0, 0.0), o(20.0, 0.0)),
                line(&mut topo, o(20.0, 0.0), o(20.0, rise)),
                line(&mut topo, o(20.0, rise), o(40.0, rise)),
            ];
            let slots = topo.allocated_slot_count();
            let swept = sweep_exact_with_options(&mut topo, profile, &path, &round(5.0));
            if builds {
                let solid = swept.unwrap();
                assert_eq!(census(&topo, solid), (2, 2, 2, 0), "{label}");
                assert_solid(&topo, solid, PI * (30.0 + 5.0 * PI), &label);
            } else {
                assert!(
                    matches!(&swept, Err(OperationsError::InvalidInput { reason })
                        if reason.starts_with("no round corner of radius 5 fits at joint 2")),
                    "{label}: {swept:?}"
                );
                assert_eq!(topo.allocated_slot_count(), slots, "{label}");
            }
        }
        let h = 600.0_f64.sqrt() - 20.0;
        let mut topo = Topology::new();
        let (profile, path) = arc_run_arc_at(&mut topo, h, offset, 0.0);
        let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(5.0)).unwrap();
        assert_eq!(census(&topo, solid), (2, 0, 4, 0), "{label}");
        assert_solid(&topo, solid, PI * 50.0 * 0.2_f64.acos(), &label);
    }
}

/// Review of #2423 (scoped recheck): rounds that leave a run of 2e-7 between
/// them (a 10.0000002 rise between two radius-5 rounds) keep it wherever the
/// path lies, with the path's edges given either way round: 1e8 along x
/// (100 km in millimetres) the run's 2e-7 advance across the profile's plane
/// was held to a margin of 1e-9 of the coordinates (0.1 there) and refused
/// as not crossing it. Its volume, `π (30 + 5π + 2e-7)`, tells it from the
/// exact 10 rise, where the rounds use the run up.
#[test]
fn a_run_of_2e_7_between_rounds_is_kept_far_out() {
    let rise = 10.000_000_2;
    for offset in [0.0, 1e8, -1e8] {
        for reversed in [false, true] {
            let label = format!("at x = {offset}, reversed {reversed}");
            let o = |x: f64, y: f64| p(offset + x, y, 0.0);
            let mut topo = Topology::new();
            let profile = disc_at(&mut topo, o(0.0, 0.0), X);
            let mut path = vec![
                line(&mut topo, o(0.0, 0.0), o(20.0, 0.0)),
                line(&mut topo, o(20.0, 0.0), o(20.0, rise)),
                line(&mut topo, o(20.0, rise), o(40.0, rise)),
            ];
            if reversed {
                path.reverse();
            }
            let solid = sweep_exact_with_options(&mut topo, profile, &path, &round(5.0)).unwrap();
            assert_eq!(census(&topo, solid), (2, 3, 2, 0), "{label}");
            let exact = PI * (30.0 + 5.0 * PI + 2e-7);
            assert!((exact - 143.595_802_241_459_13).abs() < 1e-12, "{exact}");
            assert_solid(&topo, solid, exact, &label);
            let mass = crate::measure::mass_properties(&topo, solid).unwrap().mass;
            assert!(rel(mass, exact) < 1e-9, "{label}: mass {mass} vs {exact}");
        }
    }
}

/// The planes either side of a short run separate only the rounds it joins:
/// the same 2e-7 run between two rounds, with the path then running on to
/// come back down through its first run, is still refused as meeting itself
/// (at the origin and ±1e8 out), with the topology unchanged.
#[test]
fn a_short_run_between_rounds_hides_no_other_contact() {
    let rise = 10.000_000_2;
    for offset in [0.0, 1e8, -1e8] {
        let label = format!("at x = {offset}");
        let o = |x: f64, y: f64| p(offset + x, y, 0.0);
        let mut topo = Topology::new();
        let profile = disc_at(&mut topo, o(0.0, 0.0), X);
        let path = [
            line(&mut topo, o(0.0, 0.0), o(20.0, 0.0)),
            line(&mut topo, o(20.0, 0.0), o(20.0, rise)),
            line(&mut topo, o(20.0, rise), o(5.0, rise)),
            line(&mut topo, o(5.0, rise), o(5.0, -10.0)),
        ];
        let slots = topo.allocated_slot_count();
        let swept = sweep_exact_with_options(&mut topo, profile, &path, &round(5.0));
        assert!(
            matches!(&swept, Err(OperationsError::InvalidInput { reason })
                if reason.contains("could meet itself")),
            "{label}: {swept:?}"
        );
        assert_eq!(topo.allocated_slot_count(), slots, "{label}");
    }
}

/// A closed 20 × 10.0000002 rectangle rounded at radius 5 keeps a 2e-7 run
/// (along y, square to the offset) between the two rounds at each end, the
/// chain started from each side so a pair of rounds across a run also
/// straddles the closure, at the origin and ±1e8 out, with its edges in
/// either order and the profile where the chain starts: no caps, four runs,
/// four tori, and Pappus on the centre line `20 + 4e-7 + 10π`.
#[test]
fn a_closed_path_keeps_short_runs_between_its_rounds() {
    let half = 5.000_000_1;
    for offset in [0.0, 1e8, -1e8] {
        for reversed in [false, true] {
            for start in 0..4 {
                let label = format!("at x = {offset}, reversed {reversed}, from side {start}");
                let o = |x: f64, y: f64| p(offset + x, y, 0.0);
                let corners = [o(0.0, -half), o(0.0, half), o(-20.0, half), o(-20.0, -half)];
                let mut topo = Topology::new();
                let mut sides: Vec<(Point3, Point3)> = (0..4)
                    .map(|k| {
                        let k = (k + start) % 4;
                        (corners[k], corners[(k + 1) % 4])
                    })
                    .collect();
                if reversed {
                    sides.reverse();
                }
                let path: Vec<EdgeId> = sides.iter().map(|&(a, b)| line(&mut topo, a, b)).collect();
                // The chain starts on its first edge where that edge's
                // starting round ends, 5 along it: the profile stands there.
                let (a, b) = sides[0];
                let along = (b - a).normalize().unwrap();
                let profile = disc_at(&mut topo, a + along * 5.0, along);
                let solid =
                    sweep_exact_with_options(&mut topo, profile, &path, &round(5.0)).unwrap();
                assert_eq!(census(&topo, solid), (0, 4, 4, 0), "{label}");
                assert_solid(&topo, solid, PI * (20.0 + 4e-7 + 10.0 * PI), &label);
            }
        }
    }
}

/// A profile tilted to the path keeps the short runs between its rounds as a
/// square one does (third recheck of #2423). Its run's band is a fitted face
/// whose rims are two equal circles in parallel planes a run apart, and the
/// tessellator's circle contact refinement took each rim's samples for
/// contacts of the other, zigzagging both across the band: an R1 disc on the
/// normal `normalize(1, 5e-7, 0)` along a 2e-7 run between R5 rounds meshed
/// with 18 open edges at deflection 0.05 and 12 at 0.01, and the square disc
/// along it with 102 non-manifold edges at 0.01 and none open. The tilted
/// run was then refused, also where it was built before far out (the R1
/// disc on `normalize(1, 0.25, 0)` along a 1e-3 run at ±1e8).
///
/// Each tilt (0.25, and ±5e-7 and 1e-6 off square), with no run and runs of
/// 2e-7 to 1e-3, at the origin and ±1e8 out, either edge order, is valid,
/// closed and manifold at deflections 0.05 and 0.01, and its mass is
/// `π cos θ · L` (the section's area square to the path along the centre
/// line's length `L`) to 1e-9 at the origin and 2e-9 far out. `solid_volume`
/// reads it to 1e-9 at the origin; 1e8 out it reads these fitted faces about
/// 3.5e-4 low, as it reads the same body built at the origin and moved there
/// by `transform_solid` (a limit of the measurement, not of the sweep), so it
/// is held there only to 1e-3.
#[test]
fn a_tilted_profile_keeps_short_runs_between_rounds() {
    for (tilt, runs) in [
        (0.25, &[0.0, 2e-7, 4e-7, 1e-6, 1e-5, 1e-3][..]),
        (5e-7, &[0.0, 2e-7, 1e-5][..]),
        (-5e-7, &[2e-7][..]),
        (1e-6, &[2e-7][..]),
    ] {
        let normal = Vec3::new(1.0, tilt, 0.0).normalize().unwrap();
        for offset in [0.0, 1e8, -1e8] {
            for &run in runs {
                for reversed in [false, true] {
                    let label =
                        format!("tilt {tilt}, run {run} at x = {offset}, reversed {reversed}");
                    let rise = 10.0 + run;
                    let o = |x: f64, y: f64| p(offset + x, y, 0.0);
                    let mut topo = Topology::new();
                    let profile = disc_at(&mut topo, o(0.0, 0.0), normal);
                    let mut path = vec![
                        line(&mut topo, o(0.0, 0.0), o(20.0, 0.0)),
                        line(&mut topo, o(20.0, 0.0), o(20.0, rise)),
                        line(&mut topo, o(20.0, rise), o(40.0, rise)),
                    ];
                    if reversed {
                        path.reverse();
                    }
                    let solid =
                        sweep_exact_with_options(&mut topo, profile, &path, &round(5.0)).unwrap();
                    let exact = PI * normal.x() * (30.0 + 5.0 * PI + run);
                    let mass = crate::measure::mass_properties(&topo, solid).unwrap().mass;
                    if offset == 0.0 {
                        assert_solid(&topo, solid, exact, &label);
                        assert!(rel(mass, exact) < 1e-9, "{label}: mass {mass} vs {exact}");
                        continue;
                    }
                    assert_closed(&topo, solid, &label);
                    assert!(rel(mass, exact) < 2e-9, "{label}: mass {mass} vs {exact}");
                    let measured = crate::measure::solid_volume(&topo, solid, 0.05).unwrap();
                    assert!(
                        rel(measured, exact) < 1e-3,
                        "{label}: solid_volume {measured} vs {exact}"
                    );
                }
            }
        }
    }
}

/// The square disc along the same short runs, read with the strengthened
/// mesh check: at 2e-7 its rims (coaxial circles 2e-7 apart) took each
/// other's samples and the mesh at 0.01 had 102 non-manifold edges and none
/// open (third recheck of #2423). Runs from 1.5e-7, just past the linear
/// tolerance, to 1e-5, at the origin and ±1e8 out, either order, are closed
/// and manifold at both deflections with the exact census and Pappus volume.
#[test]
fn a_square_profile_keeps_short_runs_manifold() {
    for run in [1.5e-7, 2e-7, 4e-7, 1e-6, 1e-5] {
        for offset in [0.0, 1e8, -1e8] {
            for reversed in [false, true] {
                let label = format!("run {run} at x = {offset}, reversed {reversed}");
                let rise = 10.0 + run;
                let o = |x: f64, y: f64| p(offset + x, y, 0.0);
                let mut topo = Topology::new();
                let profile = disc_at(&mut topo, o(0.0, 0.0), X);
                let mut path = vec![
                    line(&mut topo, o(0.0, 0.0), o(20.0, 0.0)),
                    line(&mut topo, o(20.0, 0.0), o(20.0, rise)),
                    line(&mut topo, o(20.0, rise), o(40.0, rise)),
                ];
                if reversed {
                    path.reverse();
                }
                let solid =
                    sweep_exact_with_options(&mut topo, profile, &path, &round(5.0)).unwrap();
                assert_eq!(census(&topo, solid), (2, 3, 2, 0), "{label}");
                assert_solid(&topo, solid, PI * (30.0 + 5.0 * PI + run), &label);
            }
        }
    }
}

/// Mesh half-edges whose triangle use is not matched by exactly one use the
/// other way round (a band wound against its neighbours shows here).
fn unpaired_half_edges(mesh: &crate::tessellate::TriangleMesh) -> usize {
    use std::collections::BTreeMap;
    let mut uses: BTreeMap<(u32, u32), i32> = BTreeMap::new();
    for t in mesh.indices.chunks(3) {
        for k in 0..3 {
            *uses.entry((t[k], t[(k + 1) % 3])).or_insert(0) += 1;
        }
    }
    uses.iter()
        .filter(|(key, count)| **count != 1 || uses.get(&(key.1, key.0)) != Some(&1))
        .count()
}

/// Fourth recheck of #2423: an ellipse (semiaxes 1 and 0.7) on the normal
/// `normalize(1, 0.25, 0)`, its major axis along `normalize(−0.25, 1, 0)`,
/// along the R5-rounded path with a 2e-7 run between the rounds, was valid
/// but meshed with 48 open edges at deflection 0.05 and 64 at 0.01, and
/// moved to `(1e8, 2e7, −5e7)` with 66 and 138 non-manifold ones: the run's
/// band is a NURBS face, ruled across a run narrower than the 1e-6 at which
/// the chart's CDT joins boundary samples, so it stitched each rim to the
/// other. Such a band is now meshed as a ladder between its rims' samples,
/// and it is the one face of each body that is, for every profile from a
/// 2e-7 to a 1e-5 run (the ladder's gate holds on the sweep's bands, and no
/// other face passes it). The ellipse, a D of a cubic spline and its chord, and the circle (the
/// control), with no run and runs of 2e-7 to 1e-3, at the origin and at
/// `(1e8, 2e7, −5e7)`: valid, every half-edge paired with one the other
/// way at deflections 0.05 and 0.01, and the ellipse and circle at their
/// mass `A cos θ · L` (the section's area square to the path along the
/// centre line), measured by `mass_properties`: the circle to 1e-9 at the
/// origin and 3e-9 far out, the ellipse to 1e-8 (its body with a 1e-6 run
/// reads 6.7e-9 of its volume low at the origin, a third of that run's
/// band: a limit of the narrow band's face integral, not of the mesh).
#[test]
fn non_circular_profiles_keep_short_runs_manifold() {
    let normal = Vec3::new(1.0, 0.25, 0.0).normalize().unwrap();
    let major = Vec3::new(-0.25, 1.0, 0.0).normalize().unwrap();
    for shape in ["ellipse", "spline", "circle"] {
        for at in [p(0.0, 0.0, 0.0), p(1e8, 2e7, -5e7)] {
            for run in [0.0, 2e-7, 1e-6, 1e-5, 1e-3] {
                let label = format!("{shape} at {at:?}, run {run}");
                let rise = 10.0 + run;
                let o = |x: f64, y: f64| at + Vec3::new(x, y, 0.0);
                let mut topo = Topology::new();
                let wire = profile_wire(&mut topo, shape, o(0.0, 0.0), normal, major);
                let profile = topo.add_face(Face::new(
                    wire,
                    vec![],
                    FaceSurface::Plane {
                        normal,
                        d: crate::dot_normal_point(normal, o(0.0, 0.0)),
                    },
                ));
                let path = [
                    line(&mut topo, o(0.0, 0.0), o(20.0, 0.0)),
                    line(&mut topo, o(20.0, 0.0), o(20.0, rise)),
                    line(&mut topo, o(20.0, rise), o(40.0, rise)),
                ];
                let solid =
                    sweep_exact_with_options(&mut topo, profile, &path, &round(5.0)).unwrap();
                let report = crate::validate::validate_solid(&topo, solid).unwrap();
                assert!(report.is_valid(), "{label}: {report:?}");
                for deflection in [0.05, 0.01] {
                    crate::tessellate::NARROW_BAND_LADDERS.with(|count| count.set(0));
                    let mesh =
                        crate::tessellate::tessellate_solid(&topo, solid, deflection).unwrap();
                    let ladders = crate::tessellate::NARROW_BAND_LADDERS.with(std::cell::Cell::get);
                    assert_eq!(mesh_defects(&mesh), (0, 0), "{label} at {deflection}");
                    assert_eq!(unpaired_half_edges(&mesh), 0, "{label} at {deflection}");
                    // The run's band, its rims each other's translates
                    // sample for sample, is the one face meshed as a ladder
                    // (the tilted circle's 2e-7 band is not, and is held
                    // manifold by the checks above like every other face).
                    let narrow = run > 0.0 && run <= 1e-5 && !(shape == "circle" && run < 1e-6);
                    assert_eq!(ladders, usize::from(narrow), "{label} at {deflection}");
                }
                let area = match shape {
                    "ellipse" => PI * 0.7,
                    "circle" => PI,
                    _ => continue,
                };
                let exact = area * normal.x() * (30.0 + 5.0 * PI + run);
                let mass = crate::measure::mass_properties(&topo, solid).unwrap().mass;
                let bound = match (shape, at.x() == 0.0) {
                    ("ellipse", _) => 1e-8,
                    (_, true) => 1e-9,
                    _ => 3e-9,
                };
                assert!(rel(mass, exact) < bound, "{label}: mass {mass} vs {exact}");
            }
        }
    }
}

fn profile_wire(
    topo: &mut Topology,
    shape: &str,
    c: Point3,
    normal: Vec3,
    major: Vec3,
) -> remus_topology::wire::WireId {
    if shape == "spline" {
        let a = c - major;
        let b = c + major;
        let va = topo.add_vertex(Vertex::new(a, 1e-7));
        let vb = topo.add_vertex(Vertex::new(b, 1e-7));
        let curve = remus_math::nurbs::NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![a, a + Z * 1.5 + major * 0.3, b + Z * 0.8, b],
            vec![1.0; 4],
        )
        .unwrap();
        let mut arc = Edge::new(va, vb, EdgeCurve::NurbsCurve(curve));
        arc.set_trim(Some((0.0, 1.0)));
        let arc = topo.add_edge(arc);
        let chord = topo.add_edge(Edge::new(vb, va, EdgeCurve::Line));
        return topo.add_wire(
            Wire::new(
                vec![OrientedEdge::new(arc, true), OrientedEdge::new(chord, true)],
                true,
            )
            .unwrap(),
        );
    }
    let edge = if shape == "ellipse" {
        remus_topology::builder::make_ellipse_edge_with_ref(topo, c, normal, 1.0, 0.7, major, 1e-7)
            .unwrap()
    } else {
        make_circle_edge(topo, c, normal, 1.0, 1e-7).unwrap()
    };
    topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap())
}
