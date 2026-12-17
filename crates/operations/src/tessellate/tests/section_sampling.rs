//! Adaptive sampling of exact unequal perpendicular cylinder sections
//! (`EdgeCurve::PerpendicularCylinderSection`).
//!
//! A whole-loop speed and curvature bound sized one uniform step for the
//! entire trim: a full turn of the `r = 12`, `R = 12.01` section at
//! deflection 0.005 and angular tolerance 0.5 asked for 18 826 points and
//! was refused past the 16 384-point edge budget. The sections only turn
//! sharply near their quarter turns (`cos t = 0`, where the loop is closest
//! to the small cylinder's centre plane); these tests pin that every path
//! samples one adaptive, bounded sequence instead, that it honours the
//! deflection and the angular tolerance on the exact curve, and that a real
//! solid bounded by such edges meshes closed.

#![allow(
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::print_stderr
)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::analytic_intersection::{
    PerpendicularCylinderSectionCurve, PerpendicularCylinderSectionData, PerpendicularSectionSide,
    exact_perpendicular_cylinder_sections,
};
use remus_math::curves::Circle3D;
use remus_math::surfaces::CylindricalSurface;
use remus_math::traits::ParametricCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use crate::tessellate::edge_sampling::{
    edge_sample_count, sample_edge, sample_edge_with_params, sample_wire_positions,
};
use crate::tessellate::{
    TriangleMesh, boundary_edge_count, non_manifold_edge_count,
    tessellate_solid_grouped_with_tolerance,
};

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const BUDGET: usize = 16_384;

/// The section of the small cylinder (axis `z`, radius `r`) with the large
/// one (axis `x`, radius `big`) through the origin: `(r cos t, r sin t,
/// ±hypot(g, r cos t))`.
fn carrier(r: f64, big: f64, side: PerpendicularSectionSide) -> PerpendicularCylinderSectionCurve {
    PerpendicularCylinderSectionCurve::new(PerpendicularCylinderSectionData {
        center: ORIGIN,
        small_axis: Z,
        large_axis: X,
        small_radius: r,
        large_radius: big,
        side,
    })
    .unwrap()
}

/// An edge on `curve` over `trim`, closed (one vertex) for a whole period.
fn section_edge(
    topo: &mut Topology,
    curve: &PerpendicularCylinderSectionCurve,
    trim: (f64, f64),
) -> EdgeId {
    let start = topo.add_vertex(Vertex::new(curve.evaluate(trim.0), 1e-7));
    let end = if (trim.1 - trim.0).abs() == TAU {
        start
    } else {
        topo.add_vertex(Vertex::new(curve.evaluate(trim.1), 1e-7))
    };
    let mut edge = Edge::new(
        start,
        end,
        EdgeCurve::PerpendicularCylinderSection(Box::new(curve.clone())),
    );
    edge.set_trim(Some(trim));
    topo.add_edge(edge)
}

/// The edge's shared sample sequence: points and their parameters.
fn samples(
    topo: &Topology,
    edge: EdgeId,
    deflection: f64,
    angular_tol: f64,
) -> (Vec<Point3>, Vec<f64>) {
    let (points, params) = sample_edge_with_params(
        topo,
        topo.edge(edge).unwrap(),
        deflection,
        angular_tol,
        false,
    )
    .unwrap();
    let params = params
        .into_iter()
        .map(|p| p.expect("every section sample keeps its parameter"))
        .collect();
    (points, params)
}

fn segment_distance(p: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let len2 = ab.dot(ab);
    let s = if len2 > 0.0 {
        ((p - a).dot(ab) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p - (a + ab * s)).length()
}

fn angle(a: Vec3, b: Vec3) -> f64 {
    let (a, b) = (a.normalize().unwrap(), b.normalize().unwrap());
    a.cross(b).length().atan2(a.dot(b))
}

/// The largest chord sag and the largest tangent turn inside any segment,
/// read densely on the exact curve between consecutive sample parameters.
fn chord_and_turn(curve: &PerpendicularCylinderSectionCurve, params: &[f64]) -> (f64, f64) {
    const DENSE: u32 = 64;
    let mut sag: f64 = 0.0;
    let mut turn: f64 = 0.0;
    for pair in params.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let (pa, pb) = (curve.evaluate(a), curve.evaluate(b));
        let ta = curve.tangent(a);
        for k in 1..=DENSE {
            let t = (b - a).mul_add(f64::from(k) / f64::from(DENSE), a);
            sag = sag.max(segment_distance(curve.evaluate(t), pa, pb));
            turn = turn.max(angle(ta, curve.tangent(t)));
        }
    }
    (sag, turn)
}

/// Sampling a trim of the section: the count every caller sees, the shared
/// sequence's parameters (endpoints exact, monotone, strictly inside the
/// trim otherwise), its points on the curve and its chord and turn bounds.
fn check_trim(
    curve: &PerpendicularCylinderSectionCurve,
    trim: (f64, f64),
    deflection: f64,
    angular_tol: f64,
) -> usize {
    let mut topo = Topology::new();
    let edge = section_edge(&mut topo, curve, trim);
    let count = edge_sample_count(topo.edge(edge).unwrap(), deflection, angular_tol, false);
    let (points, params) = samples(&topo, edge, deflection, angular_tol);
    assert_eq!(count.unwrap(), points.len(), "{trim:?}: one count for all");
    assert!(points.len() <= BUDGET);
    assert!(points.len() >= 5, "at least four segments");
    assert_eq!(params[0].to_bits(), trim.0.to_bits());
    assert_eq!(params[params.len() - 1].to_bits(), trim.1.to_bits());
    let rising = trim.1 > trim.0;
    for pair in params.windows(2) {
        assert!(
            (pair[1] > pair[0]) == rising,
            "{trim:?}: monotone parameters"
        );
    }
    let start = topo
        .vertex(topo.edge(edge).unwrap().start())
        .unwrap()
        .point();
    let end = topo.vertex(topo.edge(edge).unwrap().end()).unwrap().point();
    assert_eq!(points[0], start, "first sample is the start vertex");
    assert_eq!(
        points[points.len() - 1],
        end,
        "last sample is the end vertex"
    );
    for (point, &t) in points.iter().zip(&params).skip(1).take(points.len() - 2) {
        assert_eq!(
            *point,
            curve.evaluate(t),
            "points are the curve at the params"
        );
    }
    let (sag, turn) = chord_and_turn(curve, &params);
    assert!(
        sag <= deflection * (1.0 + 1e-9),
        "{trim:?}: sag {sag} over {deflection}"
    );
    assert!(
        angular_tol <= 0.0 || turn <= angular_tol * (1.0 + 1e-9),
        "{trim:?}: turn {turn} over {angular_tol}"
    );
    points.len()
}

/// The reported case: a full turn of `r = 12`, `R = 12.01` at 0.005 / 0.5
/// was sized at 18 826 points (over the budget) and refused.
#[test]
fn full_turn_close_radii_section_fits_the_budget() {
    let curve = carrier(12.0, 12.01, PerpendicularSectionSide::Positive);
    let mut topo = Topology::new();
    let edge = section_edge(&mut topo, &curve, (0.0, TAU));
    let count = edge_sample_count(topo.edge(edge).unwrap(), 0.005, 0.5, false);
    eprintln!("r 12, R 12.01, full turn, 0.005 / 0.5: {count:?} points");
    let sampled = sample_edge(&topo, topo.edge(edge).unwrap(), 0.005, 0.5, false);
    assert!(sampled.is_ok(), "{sampled:?}");
    let n = check_trim(&curve, (0.0, TAU), 0.005, 0.5);
    eprintln!("adaptive: {n} points");
    assert!(n <= 1024, "{n} points");
}

/// `R = 12.001` was over the budget even for a quarter trim.
#[test]
fn quarter_trims_of_nearer_radii_fit_the_budget() {
    for big in [12.001, 12.0001] {
        for side in [
            PerpendicularSectionSide::Positive,
            PerpendicularSectionSide::Negative,
        ] {
            let curve = carrier(12.0, big, side);
            for trim in [
                (0.0, FRAC_PI_2),
                (FRAC_PI_2 - 0.7, PI - 0.7),
                (1.0, 1.0 + FRAC_PI_2),
            ] {
                let mut topo = Topology::new();
                let edge = section_edge(&mut topo, &curve, trim);
                let count = edge_sample_count(topo.edge(edge).unwrap(), 0.005, 0.5, false);
                eprintln!("R {big}, {side:?}, {trim:?}: {count:?} points");
                let n = check_trim(&curve, trim, 0.005, 0.5);
                assert!(n <= 512, "R {big}, {trim:?}: {n} points");
            }
        }
    }
}

/// Whole and partial trims from seams on and off the quarter turns, rising
/// and falling, of close and regular radius pairs, on both loops.
#[test]
fn trims_from_any_start_honour_the_tolerances() {
    for (r, big) in [(12.0, 12.01), (12.0, 13.0), (5.0, 10.0), (0.5, 40.0)] {
        for side in [
            PerpendicularSectionSide::Positive,
            PerpendicularSectionSide::Negative,
        ] {
            let curve = carrier(r, big, side);
            for start in [0.0, FRAC_PI_2, 0.3, -2.0, 5.0, 3.0 * FRAC_PI_2] {
                for (deflection, angular_tol) in [(0.005, 0.5), (0.05, 0.0), (0.001, 0.1)] {
                    check_trim(&curve, (start, start + TAU), deflection, angular_tol);
                    check_trim(&curve, (start, start + 1.3), deflection, angular_tol);
                    check_trim(&curve, (start + 1.3, start), deflection, angular_tol);
                }
            }
        }
    }
}

/// Regular radii keep a count of the same order as the uniform sizing.
#[test]
fn regular_radii_counts_stay_modest() {
    let curve = carrier(5.0, 10.0, PerpendicularSectionSide::Positive);
    let n = check_trim(&curve, (0.0, TAU), 0.005, 0.5);
    eprintln!("r 5, R 10, full turn, 0.005 / 0.5: {n} points");
    assert!(n <= 260, "{n} points");
}

/// Radii one unit in the last place apart: the gap is 2e-7, the loop turns
/// a right angle within a few 1e-8 radians of each quarter turn, and the
/// count grows only with the logarithm of how close the radii are.
#[test]
fn nearly_equal_radii_refine_only_at_the_quarter_turns() {
    for big in [12.0 * (1.0 + 1e-9), 12.0f64.next_up()] {
        let curve = carrier(12.0, big, PerpendicularSectionSide::Negative);
        for trim in [(0.0, TAU), (0.4, 0.4 + TAU), (1.0, 2.0)] {
            let n = check_trim(&curve, trim, 0.005, 0.5);
            eprintln!("R {big:e}, {trim:?}: {n} points");
            assert!(n <= 2048, "R {big}, {trim:?}: {n} points");
        }
    }
}

/// The real #2459 sections, from both operand orders (small cylinder as the
/// run or as the branch), on both loops.
#[test]
fn constructed_sections_from_both_operand_orders() {
    let small = CylindricalSurface::new(ORIGIN, Z, 12.0).unwrap();
    let large = CylindricalSurface::new(ORIGIN, X, 12.01).unwrap();
    for (run, branch) in [(&small, &large), (&large, &small)] {
        let sections = exact_perpendicular_cylinder_sections(run, branch)
            .unwrap()
            .unwrap();
        for section in &sections {
            let curve = PerpendicularCylinderSectionCurve::from_section(run, branch, section)
                .unwrap()
                .unwrap();
            let n = check_trim(&curve, (0.0, TAU), 0.005, 0.5);
            assert!(n <= 1024, "{n} points");
        }
    }
}

/// The carrier traced the other way over the negated trim samples the same
/// points in reverse; a reversed use in a wire walks the same samples back.
#[test]
fn reversal_keeps_the_sequence() {
    let curve = carrier(12.0, 12.01, PerpendicularSectionSide::Positive);
    let reversed = curve.reversed().unwrap();
    for trim in [(0.0, TAU), (0.3, 2.9), (-1.0, 3.5)] {
        let mut topo = Topology::new();
        let forward = section_edge(&mut topo, &curve, trim);
        let backward = section_edge(&mut topo, &reversed, (-trim.1, -trim.0));
        let (points, params) = samples(&topo, forward, 0.005, 0.5);
        let (back_points, back_params) = samples(&topo, backward, 0.005, 0.5);
        assert_eq!(points.len(), back_points.len(), "{trim:?}");
        for (i, (p, t)) in points.iter().zip(&params).enumerate() {
            let j = points.len() - 1 - i;
            assert_eq!(t.to_bits(), (-back_params[j]).to_bits(), "{trim:?} {i}");
            assert!((*p - back_points[j]).length() <= 1e-12, "{trim:?} {i}");
        }

        // A reversed use walks the forward use's samples backward, each
        // half-open in traversal order.
        let wire_of =
            |forward_use| Wire::new(vec![OrientedEdge::new(forward, forward_use)], false).unwrap();
        let (there, back) = (wire_of(true), wire_of(false));
        let there = sample_wire_positions(&topo, &there, 1e-10, 0.005, 0.5).unwrap();
        let back = sample_wire_positions(&topo, &back, 1e-10, 0.005, 0.5).unwrap();
        let n = points.len();
        let interior =
            |a: &[Point3], b: &[Point3]| a.iter().zip(b).all(|(p, q)| (*p - *q).length() <= 1e-12);
        assert!(interior(&there[1..], &points[1..n - 1]), "{trim:?} forward");
        let mut walked_back: Vec<Point3> = back[1..].to_vec();
        walked_back.reverse();
        assert!(
            interior(&walked_back, &points[1..n - 1]),
            "{trim:?} reversed"
        );
    }
}

/// A deflection no budget can honour is refused, with the edge budget named.
#[test]
fn exhausted_budget_is_refused() {
    let curve = carrier(12.0, 12.01, PerpendicularSectionSide::Positive);
    let mut topo = Topology::new();
    let edge = section_edge(&mut topo, &curve, (0.0, TAU));
    let refused = sample_edge(&topo, topo.edge(edge).unwrap(), 1e-9, 0.5, false).unwrap_err();
    assert!(refused.to_string().contains("16384"), "{refused}");
    let refused = edge_sample_count(topo.edge(edge).unwrap(), 1e-9, 0.5, false).unwrap_err();
    assert!(refused.to_string().contains("16384"), "{refused}");
    let wire = Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap();
    assert!(sample_wire_positions(&topo, &wire, 1e-10, 1e-9, 0.5).is_err());
}

/// The solid inside both cylinders: the small cylinder's wall between the
/// two section loops (seamed at `seam`) and the two patches of the large
/// cylinder the loops bound.
fn inside_both(r: f64, big: f64, seam: f64) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let upper = carrier(r, big, PerpendicularSectionSide::Positive);
    let lower = carrier(r, big, PerpendicularSectionSide::Negative);
    let trim = (seam, seam + TAU);
    let top = section_edge(&mut topo, &upper, trim);
    let bottom = section_edge(&mut topo, &lower, trim);
    let (top_v, bottom_v) = (
        topo.edge(top).unwrap().start(),
        topo.edge(bottom).unwrap().start(),
    );
    let mut seam_edge = Edge::new(bottom_v, top_v, EdgeCurve::Line);
    seam_edge.set_trim(Some((0.0, 1.0)));
    let seam_edge = topo.add_edge(seam_edge);

    let wall = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(bottom, true),
                OrientedEdge::new(seam_edge, true),
                OrientedEdge::new(top, false),
                OrientedEdge::new(seam_edge, false),
            ],
            true,
        )
        .unwrap(),
    );
    let ref_dir = Vec3::new(seam.cos(), seam.sin(), 0.0);
    let wall = topo.add_face(Face::new(
        wall,
        vec![],
        FaceSurface::Cylinder(CylindricalSurface::with_ref_dir(ORIGIN, Z, r, ref_dir).unwrap()),
    ));
    let cap = |topo: &mut Topology, edge: EdgeId, forward: bool, ref_dir: Vec3| {
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap());
        topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Cylinder(
                CylindricalSurface::with_ref_dir(ORIGIN, X, big, ref_dir).unwrap(),
            ),
        ))
    };
    // Each patch's chart seam faces away from it.
    let roof = cap(&mut topo, top, true, -Z);
    let floor = cap(&mut topo, bottom, false, Z);
    let shell = topo.add_shell(Shell::new(vec![wall, roof, floor]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    (topo, solid)
}

/// Composite Simpson over `[a, b]`.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 100_000u32;
    let h = (b - a) / f64::from(n);
    let mut sum = f(a) + f(b);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * f(f64::from(i).mul_add(h, a));
    }
    sum * h / 3.0
}

/// Exact volume of the solid inside both cylinders, the area of its wall
/// on the small cylinder and of each patch of the large one, with
/// `y = r sin θ` across the small disc.
fn inside_both_measures(r: f64, big: f64) -> (f64, f64, f64) {
    let g = (big - r).sqrt() * (big + r).sqrt();
    let volume = simpson(
        |theta| {
            let (s, c) = theta.sin_cos();
            4.0 * r * r * c * c * (big * big - r * r * s * s).sqrt()
        },
        -FRAC_PI_2,
        FRAC_PI_2,
    );
    let wall = simpson(|t| 2.0 * r * g.hypot(r * t.cos()), 0.0, TAU);
    let patch = simpson(
        |theta| {
            let (s, c) = theta.sin_cos();
            2.0 * r * r * c * c * big / (big * big - r * r * s * s).sqrt()
        },
        -FRAC_PI_2,
        FRAC_PI_2,
    );
    (volume, wall, patch)
}

/// Per-face `(area, signed volume)` of a grouped solid mesh, in face order.
fn face_measures(mesh: &TriangleMesh, offsets: &[u32]) -> Vec<(f64, f64)> {
    offsets
        .windows(2)
        .map(|range| {
            let (mut area, mut volume) = (0.0, 0.0);
            let indices = &mesh.indices[range[0] as usize..range[1] as usize];
            for tri in indices.chunks_exact(3) {
                let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[tri[k] as usize] - ORIGIN);
                volume += a.dot(b.cross(c)) / 6.0;
                area += (b - a).cross(c - a).length() / 2.0;
            }
            (area, volume)
        })
        .collect()
}

const SOLID_CASES: [(f64, f64, f64, f64); 3] = [
    (12.0, 12.01, 0.005, 0.5),
    (12.0, 13.0, 0.01, 0.5),
    (5.0, 10.0, 0.01, 0.3),
];

/// The solid bounded by the reported section meshes closed and manifold
/// from seams on and off the quarter turns (before, the 12 / 12.01 pair was
/// refused at its sections), and both patches the sections bound alone
/// mesh to their exact area within the chord slab.
#[test]
fn solid_bounded_by_sections_meshes_watertight() {
    for (r, big, deflection, angular_tol) in SOLID_CASES {
        let (_, _, patch) = inside_both_measures(r, big);
        for seam in [0.0, 0.3, FRAC_PI_2, 2.0] {
            let case = format!("r {r}, R {big}, seam {seam}");
            let (topo, solid) = inside_both(r, big, seam);
            let (mesh, offsets) =
                tessellate_solid_grouped_with_tolerance(&topo, solid, deflection, angular_tol)
                    .unwrap_or_else(|e| panic!("{case}: {e}"));
            assert_eq!(boundary_edge_count(&mesh), 0, "{case}: open");
            assert_eq!(non_manifold_edge_count(&mesh), 0, "{case}: non-manifold");
            let faces = face_measures(&mesh, &offsets);
            assert_eq!(faces.len(), 3, "{case}");
            for &(area, _) in &faces[1..] {
                assert!(
                    (area - patch).abs() <= deflection * patch,
                    "{case}: patch area {area} of {patch}"
                );
            }
        }
    }
}

/// The solid's wall on the small cylinder, between the two section rims,
/// meshed through the chart CDT about 10 % (R = 13) to 15 % (R = 12.01) over
/// its exact area and the solid's volume about 17 % low: the section edges
/// climb the wall's whole height, but the chart did not read them as trims
/// across the rulings, so the wall kept the two-row grid of a band between
/// two rims and bridged the rims with chords spanning up to 120 degrees of
/// the wall, 5 mm off it.
#[test]
fn solid_bounded_by_sections_meshes_its_volume() {
    for (r, big, deflection, angular_tol) in SOLID_CASES {
        let (volume, wall, _) = inside_both_measures(r, big);
        for seam in [0.0, 0.3] {
            let (topo, solid) = inside_both(r, big, seam);
            let (mesh, offsets) =
                tessellate_solid_grouped_with_tolerance(&topo, solid, deflection, angular_tol)
                    .unwrap();
            let faces = face_measures(&mesh, &offsets);
            let area: f64 = faces.iter().map(|f| f.0).sum();
            let meshed: f64 = faces.iter().map(|f| f.1).sum();
            assert!(
                (faces[0].0 - wall).abs() <= deflection * wall,
                "r {r}, R {big}, seam {seam}: wall area {} of {wall}",
                faces[0].0
            );
            assert!(
                (meshed - volume).abs() <= deflection * area,
                "r {r}, R {big}, seam {seam}: volume {meshed} of {volume}"
            );
        }
    }
}

/// The same solid from four seams (on and off a quarter turn, where the wall
/// is narrowest), for the nearly equal and ordinary radius pairs, at each
/// case's resolution and ten times coarser: closed and manifold, no repeated
/// or degenerate triangle, every triangle facing out of the solid with its
/// centroid within the deflection of its carrier (before, the wall's chords
/// passed 5 mm inside it), the wall and both patches at their exact areas and
/// the signed volume at the exact volume, each within the chord slab.
#[test]
fn solid_bounded_by_sections_meshes_exactly_from_any_seam() {
    for (r, big, deflection, angular_tol) in SOLID_CASES {
        let (volume, wall, patch) = inside_both_measures(r, big);
        for deflection in [deflection, 10.0 * deflection] {
            for seam in [0.0, 0.3, FRAC_PI_2, 2.0] {
                let case = format!("r {r}, R {big}, deflection {deflection}, seam {seam}");
                let (topo, solid) = inside_both(r, big, seam);
                let (mesh, offsets) =
                    tessellate_solid_grouped_with_tolerance(&topo, solid, deflection, angular_tol)
                        .unwrap_or_else(|e| panic!("{case}: {e}"));
                assert_eq!(boundary_edge_count(&mesh), 0, "{case}: open");
                assert_eq!(non_manifold_edge_count(&mesh), 0, "{case}: non-manifold");

                let mut seen = std::collections::HashSet::new();
                for (face, range) in offsets.windows(2).enumerate() {
                    let indices = &mesh.indices[range[0] as usize..range[1] as usize];
                    for tri in indices.chunks_exact(3) {
                        let mut key = [tri[0], tri[1], tri[2]];
                        key.sort_unstable();
                        assert!(seen.insert(key), "{case}: face {face} repeats {key:?}");
                        let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[tri[k] as usize]);
                        let normal = (b - a).cross(c - a);
                        assert!(normal.length() > 0.0, "{case}: face {face} degenerate");
                        let centroid = (a - ORIGIN + (b - ORIGIN) + (c - ORIGIN)) * (1.0 / 3.0);
                        // Outward from the wall's axis (z) or the patches' (x).
                        let (out, radius) = if face == 0 {
                            (Vec3::new(centroid.x(), centroid.y(), 0.0), r)
                        } else {
                            (Vec3::new(0.0, centroid.y(), centroid.z()), big)
                        };
                        assert!(normal.dot(out) > 0.0, "{case}: face {face} turned inward");
                        let sag = radius - out.length();
                        assert!(
                            (-1e-9..=deflection).contains(&sag),
                            "{case}: face {face} centroid {sag} off its carrier"
                        );
                    }
                }

                let faces = face_measures(&mesh, &offsets);
                assert_eq!(faces.len(), 3, "{case}");
                assert!(
                    (faces[0].0 - wall).abs() <= deflection * wall,
                    "{case}: wall area {} of {wall}",
                    faces[0].0
                );
                for &(area, _) in &faces[1..] {
                    assert!(
                        (area - patch).abs() <= deflection * patch,
                        "{case}: patch area {area} of {patch}"
                    );
                }
                let area: f64 = faces.iter().map(|f| f.0).sum();
                let meshed: f64 = faces.iter().map(|f| f.1).sum();
                assert!(
                    (meshed - volume).abs() <= deflection * area,
                    "{case}: volume {meshed} of {volume}"
                );
            }
        }
    }
}

/// The section's tangent divided by `r`, read in closed form from the
/// ratio `g / r` alone: `(−sin t, cos t, σ (−sin t cos t) / hypot(g/r, cos t))`
/// in the frame `(x, y, z)` of [`carrier`]. Independent of the carrier's own
/// derivatives and of its length scale.
fn unit_free_tangent(gap_ratio: f64, side: PerpendicularSectionSide, t: f64) -> Vec3 {
    let (s, c) = t.sin_cos();
    let sigma = match side {
        PerpendicularSectionSide::Positive => 1.0,
        PerpendicularSectionSide::Negative => -1.0,
    };
    Vec3::new(-s, c, sigma * (-s * c) / gap_ratio.hypot(c))
}

/// One carrier of the pair `12 · scale`, `12.01 · scale` sampled at
/// deflection `0.005 · scale` and angular tolerance 0.5: its parameters and
/// the largest chord sag (in units of `scale`) and tangent turn read densely
/// between them, the turn on [`unit_free_tangent`].
fn scaled_trim(
    scale: f64,
    side: PerpendicularSectionSide,
    reversed: bool,
    trim: (f64, f64),
) -> (Vec<f64>, f64, f64) {
    const DENSE: u32 = 64;
    let curve = carrier(12.0 * scale, 12.01 * scale, side);
    let (curve, trim) = if reversed {
        (curve.reversed().unwrap(), (-trim.0, -trim.1))
    } else {
        (curve, trim)
    };
    let mut topo = Topology::new();
    let edge = section_edge(&mut topo, &curve, trim);
    // A closed trim's ends meet within the rounding of the carrier's size.
    topo.edge_mut(edge)
        .unwrap()
        .set_tolerance(Some(1e-7 * scale.max(1.0)))
        .unwrap();
    let (points, params) = samples(&topo, edge, 0.005 * scale, 0.5);
    let gap_ratio = (12.01f64 - 12.0).sqrt() * (12.01f64 + 12.0).sqrt() / 12.0;
    // The reversed carrier at `t` is the forward one at `−t`, its tangent
    // turned round, which leaves every turn between tangents as it was.
    let unit_t = |t: f64| if reversed { -t } else { t };
    let back = 1.0 / scale;
    let mut sag: f64 = 0.0;
    let mut turn: f64 = 0.0;
    for (pair, ends) in params.windows(2).zip(points.windows(2)) {
        let (a, b) = (pair[0], pair[1]);
        let (pa, pb) = (
            ORIGIN + (ends[0] - ORIGIN) * back,
            ORIGIN + (ends[1] - ORIGIN) * back,
        );
        let ta = unit_free_tangent(gap_ratio, side, unit_t(a));
        for k in 1..=DENSE {
            let t = (b - a).mul_add(f64::from(k) / f64::from(DENSE), a);
            let p = ORIGIN + (curve.evaluate(t) - ORIGIN) * back;
            sag = sag.max(segment_distance(p, pa, pb));
            turn = turn.max(angle(ta, unit_free_tangent(gap_ratio, side, unit_t(t))));
        }
    }
    (params, sag, turn)
}

/// The section bounds squared the small radius: at a common length scale of
/// `2⁻⁶⁰⁰` it underflowed, the curvature dropped out and a full turn of
/// `r = 12`, `R = 12.01` at 0.005 / 0.5 took 157 samples turning up to 0.656
/// rad (185 at most 0.196 unscaled), and at `2⁶⁰⁰` the bound overflowed and
/// the edge was refused. Every scale from `2⁻¹⁰⁰⁰` to `2¹⁰⁰⁰` now samples the
/// unscaled parameters bit for bit, rising and falling, either loop, and the
/// reversed carrier their negation, all within both tolerances on the curve.
/// Whole turns stop at `2⁵⁰⁰`: past it an edge cannot state that its ends
/// meet (their distance squared overflows), and the sampler's own test reads
/// them on to `2¹⁰²⁰`.
#[test]
fn common_length_scale_samples_the_same_parameters() {
    let trims = [
        (0.0, TAU),
        (TAU, 0.0),
        (0.3, 0.3 + TAU),
        (2.0, 1.0),
        (-1.0, 2.9),
    ];
    for side in [
        PerpendicularSectionSide::Positive,
        PerpendicularSectionSide::Negative,
    ] {
        for trim in trims {
            let (unscaled, _, _) = scaled_trim(1.0, side, false, trim);
            let whole = (trim.1 - trim.0).abs() == TAU;
            for exponent in [-1000, -600, -300, 0, 300, 500, 600, 1000] {
                if whole && exponent > 500 {
                    continue;
                }
                let scale = 2.0f64.powi(exponent);
                for reversed in [false, true] {
                    let case = format!("2^{exponent}, {side:?}, {trim:?}, reversed {reversed}");
                    let (params, sag, turn) = scaled_trim(scale, side, reversed, trim);
                    assert_eq!(params.len(), unscaled.len(), "{case}");
                    let sign = if reversed { -1.0 } else { 1.0 };
                    for (t, u) in params.iter().zip(&unscaled) {
                        assert_eq!(t.to_bits(), (sign * u).to_bits(), "{case}");
                    }
                    assert!(sag <= 0.005 * (1.0 + 1e-9), "{case}: sag {sag}");
                    assert!(turn <= 0.5 * (1.0 + 1e-9), "{case}: turn {turn}");
                }
            }
        }
    }
}

/// The adjacent radii `12` and `12.next_up()`: near each quarter turn the
/// certified samples stand closer than the wire tolerance (1e-7) and the
/// boundary plan's merge grid. The wire walk kept 244 of the 248 samples of
/// a whole turn and the plan gave them 244 global vertices, bridging a
/// quarter turn and its neighbour with a chord turning 0.512 rad past the
/// 0.5 asked. Both walks, from seams on and off a quarter turn, keep every
/// sample, and the plan gives each its own vertex, its closing vertex the
/// first one's.
#[test]
fn adjacent_radii_keep_every_sample_through_wires_and_the_plan() {
    use crate::tessellate::boundary_plan::BoundaryPlan;
    let curve = carrier(12.0, 12.0f64.next_up(), PerpendicularSectionSide::Positive);
    for seam in [0.0, FRAC_PI_2, 0.3] {
        let trim = (seam, seam + TAU);
        let mut topo = Topology::new();
        let edge = section_edge(&mut topo, &curve, trim);
        let (points, params) = samples(&topo, edge, 0.005, 0.5);
        let n = points.len();
        let (_, turn) = chord_and_turn(&curve, &params);
        assert!(turn <= 0.5 * (1.0 + 1e-9), "seam {seam}: turn {turn}");

        for forward in [true, false] {
            let case = format!("seam {seam}, forward {forward}");
            let wire = Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap();
            let walked = sample_wire_positions(&topo, &wire, 1e-7, 0.005, 0.5).unwrap();
            // The walk evaluates every parameter, the trim's ends included.
            let mut expected: Vec<Point3> = params.iter().map(|&t| curve.evaluate(t)).collect();
            if forward {
                expected.pop();
            } else {
                expected.remove(0);
                expected.reverse();
            }
            assert_eq!(walked.len(), n - 1, "{case}: wire keeps every sample");
            assert_eq!(walked, expected, "{case}");
        }

        let mut chains = remus_math::det_hash::DetHashMap::default();
        let mut chain_params = remus_math::det_hash::DetHashMap::default();
        chains.insert(edge.index(), points.clone());
        chain_params.insert(edge.index(), params.iter().map(|&t| Some(t)).collect());
        let plan = BoundaryPlan::from_samples(&topo, chains, chain_params, 0.005, 0.5, false);
        let chain = &plan.edge_chains[&edge.index()];
        assert_eq!(chain.len(), n, "seam {seam}");
        assert_eq!(chain[0], chain[n - 1], "seam {seam}: closing vertex");
        let distinct: std::collections::HashSet<u32> = chain.iter().copied().collect();
        assert_eq!(distinct.len(), n - 1, "seam {seam}: one vertex per sample");
        for (gid, point) in chain.iter().zip(&points) {
            assert_eq!(plan.merged.positions[*gid as usize], *point, "seam {seam}");
        }
        for forward in [true, false] {
            let wire = Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap();
            let (positions, gids) = plan.collect_wire_vertices(&wire, 1e-7);
            assert_eq!(gids.len(), n, "seam {seam}, forward {forward}");
            let mut expected = chain.clone();
            if !forward {
                expected.reverse();
            }
            let gids: Vec<u32> = gids.into_iter().map(Option::unwrap).collect();
            assert_eq!(gids, expected, "seam {seam}, forward {forward}");
            for (gid, point) in gids.iter().zip(&positions) {
                assert_eq!(plan.merged.positions[*gid as usize], *point);
            }
        }
    }
}

/// Section samples closer than the merge grid through a whole solid: each
/// is one mesh vertex, shared by the wall and the patch the section bounds,
/// and the solid closes. Where the wall's chart cannot keep samples apart
/// (adjacent radii at 12, whose quarter-turn samples stand 7e-8 apart, a
/// few 1e-9 radians in the wall's chart) the solid is refused by name
/// rather than meshed with them merged.
#[test]
fn close_section_samples_stay_shared_vertices_of_the_solid() {
    for (r, big, deflection) in [(1.0, 1.0 + 1e-14, 0.0005), (1.0, 1.0 + 4e-15, 0.0005)] {
        for seam in [0.0, 0.3, FRAC_PI_2] {
            let case = format!("r {r}, R {big:e}, seam {seam}");
            let (topo, solid) = inside_both(r, big, seam);
            let (mesh, offsets) =
                tessellate_solid_grouped_with_tolerance(&topo, solid, deflection, 0.5)
                    .unwrap_or_else(|e| panic!("{case}: {e}"));
            assert_eq!(boundary_edge_count(&mesh), 0, "{case}: open");
            assert_eq!(non_manifold_edge_count(&mesh), 0, "{case}: non-manifold");
            let used = |face: usize| -> std::collections::HashSet<u32> {
                mesh.indices[offsets[face] as usize..offsets[face + 1] as usize]
                    .iter()
                    .copied()
                    .collect()
            };
            let (wall, roof, floor) = (used(0), used(1), used(2));
            for (side, patch) in [
                (PerpendicularSectionSide::Positive, &roof),
                (PerpendicularSectionSide::Negative, &floor),
            ] {
                let curve = carrier(r, big, side);
                let mut sampled = Topology::new();
                let edge = section_edge(&mut sampled, &curve, (seam, seam + TAU));
                let (points, _) = samples(&sampled, edge, deflection, 0.5);
                let mut cells = std::collections::HashSet::new();
                for point in &points[..points.len() - 1] {
                    cells.insert(crate::tessellate::point_merge_key(*point, 1e-7));
                    let at: Vec<u32> = (0..mesh.positions.len())
                        .filter(|&i| mesh.positions[i] == *point)
                        .map(|i| u32::try_from(i).unwrap())
                        .collect();
                    assert_eq!(at.len(), 1, "{case}, {side:?}: {point:?} is one vertex");
                    assert!(
                        wall.contains(&at[0]) && patch.contains(&at[0]),
                        "{case}, {side:?}: {point:?} bounds the wall and its patch"
                    );
                }
                assert!(
                    cells.len() < points.len() - 1,
                    "{case}: samples share merge cells"
                );
            }
        }
    }
    for seam in [0.0, 0.3, FRAC_PI_2] {
        let (topo, solid) = inside_both(12.0, 12.0f64.next_up(), seam);
        let refused =
            tessellate_solid_grouped_with_tolerance(&topo, solid, 0.005, 0.5).unwrap_err();
        let ungrouped =
            crate::tessellate::tessellate_solid_with_tolerance(&topo, solid, 0.005, 0.5)
                .unwrap_err();
        assert!(
            ungrouped.to_string().contains("cannot keep sample"),
            "{ungrouped}"
        );
        assert!(
            refused.to_string().contains("cannot keep sample"),
            "seam {seam}: {refused}"
        );
    }
}
/// Bisection halves its pieces, so where the bounds are nearly even it
/// doubles past what they certify: a full turn of `r = 5`, `R = 10` at
/// deflection 2.7e-7 bisected to 16 385 points and was refused at the
/// 16 384-point budget, where 13 066 even pieces certify. The budget retry
/// splits each piece into the fewest its own bound certifies, honours both
/// tolerances on the curve, samples the reversed carrier's negated trim at
/// the negated parameters, and still refuses a deflection no sequence
/// within the budget meets.
#[test]
fn even_bounds_past_the_bisection_budget_still_sample() {
    let deflection = 2.7e-7;
    for side in [
        PerpendicularSectionSide::Positive,
        PerpendicularSectionSide::Negative,
    ] {
        let curve = carrier(5.0, 10.0, side);
        let reversed = curve.reversed().unwrap();
        for trim in [(0.0, TAU), (TAU, 0.0), (0.3, 0.3 + TAU)] {
            let n = check_trim(&curve, trim, deflection, 0.5);
            eprintln!("r 5, R 10, {side:?}, {trim:?}, {deflection}: {n} points");
            let mut topo = Topology::new();
            let forward = section_edge(&mut topo, &curve, trim);
            let backward = section_edge(&mut topo, &reversed, (-trim.0, -trim.1));
            let (_, params) = samples(&topo, forward, deflection, 0.5);
            let (_, back) = samples(&topo, backward, deflection, 0.5);
            assert_eq!(params.len(), back.len(), "{trim:?}");
            for (t, u) in params.iter().zip(&back) {
                assert_eq!(t.to_bits(), (-u).to_bits(), "{trim:?}");
            }
        }
        // Past what any sequence within the budget certifies.
        let mut topo = Topology::new();
        let edge = section_edge(&mut topo, &curve, (0.0, TAU));
        let refused = sample_edge(&topo, topo.edge(edge).unwrap(), 1.0e-7, 0.5, false).unwrap_err();
        assert!(refused.to_string().contains("16384"), "{refused}");
    }
}

/// The solid inside the small cylinder (`r`, axis `z`), above the large one
/// (`big`, axis `x`) and below the plane `z = top`: a wall on the small
/// cylinder from the positive section up to the circle at `top` (seamed at
/// `seam`), the disc on that plane and the patch of the large cylinder the
/// section bounds, facing down into it.
fn capped_band(r: f64, big: f64, top: f64, seam: f64) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let section = carrier(r, big, PerpendicularSectionSide::Positive);
    let bottom = section_edge(&mut topo, &section, (seam, seam + TAU));
    let ref_dir = Vec3::new(seam.cos(), seam.sin(), 0.0);
    let circle = Circle3D::new_with_ref(Point3::new(0.0, 0.0, top), Z, r, ref_dir).unwrap();
    let top_v = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
    let mut rim = Edge::new(top_v, top_v, EdgeCurve::Circle(circle));
    rim.set_trim(Some((0.0, TAU)));
    let rim = topo.add_edge(rim);
    let bottom_v = topo.edge(bottom).unwrap().start();
    let mut seam_edge = Edge::new(bottom_v, top_v, EdgeCurve::Line);
    seam_edge.set_trim(Some((0.0, 1.0)));
    let seam_edge = topo.add_edge(seam_edge);

    let wall = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(bottom, true),
                OrientedEdge::new(seam_edge, true),
                OrientedEdge::new(rim, false),
                OrientedEdge::new(seam_edge, false),
            ],
            true,
        )
        .unwrap(),
    );
    let wall = topo.add_face(Face::new(
        wall,
        vec![],
        FaceSurface::Cylinder(CylindricalSurface::with_ref_dir(ORIGIN, Z, r, ref_dir).unwrap()),
    ));
    let disc = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap());
    let disc = topo.add_face(Face::new(
        disc,
        vec![],
        FaceSurface::Plane { normal: Z, d: top },
    ));
    let patch = topo.add_wire(Wire::new(vec![OrientedEdge::new(bottom, false)], true).unwrap());
    let patch = topo.add_face(Face::new_reversed(
        patch,
        vec![],
        FaceSurface::Cylinder(CylindricalSurface::with_ref_dir(ORIGIN, X, big, -Z).unwrap()),
    ));
    let shell = topo.add_shell(Shell::new(vec![wall, disc, patch]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    (topo, solid)
}

/// The exact volume of [`capped_band`] and the areas of its wall, disc and
/// patch, with `y = r sin θ` across the small disc.
fn capped_band_measures(r: f64, big: f64, top: f64) -> (f64, f64, f64, f64) {
    let g = (big - r).sqrt() * (big + r).sqrt();
    let volume = simpson(
        |theta| {
            let (s, c) = theta.sin_cos();
            2.0 * r * r * c * c * (top - (big * big - r * r * s * s).sqrt())
        },
        -FRAC_PI_2,
        FRAC_PI_2,
    );
    let wall = simpson(|t| r * (top - g.hypot(r * t.cos())), 0.0, TAU);
    let patch = simpson(
        |theta| {
            let (s, c) = theta.sin_cos();
            2.0 * r * r * c * c * big / (big * big - r * r * s * s).sqrt()
        },
        -FRAC_PI_2,
        FRAC_PI_2,
    );
    (volume, wall, PI * r * r, patch)
}

/// A band of the small cylinder from a section to a level rim is the case
/// the unrolled chart (a cylinder band at least 8 times wider than tall,
/// trimmed by a curve that climbs its rulings) exists for, which the solid
/// inside both cylinders never reaches (its wall is as tall as it is
/// around). `r = 5`, `R = 10` capped at `z = 11` is 2π·5 = 31.4 around and
/// at most 11 − √75 = 2.34 tall: from seams on and off the quarter turns
/// its wall is triangulated in the unrolled chart, and the solid meshes
/// closed and manifold, every triangle facing out with its centroid within
/// the deflection of its carrier, each face's area and the signed volume
/// within the chord slab of their exact values.
#[test]
fn section_band_to_a_level_rim_meshes_in_the_unrolled_chart() {
    let (r, big, top) = (5.0, 10.0, 11.0);
    let (volume, wall, disc, patch) = capped_band_measures(r, big, top);
    for (deflection, angular_tol) in [(0.01, 0.3), (0.05, 0.5)] {
        for seam in [0.0, 0.3, FRAC_PI_2, 2.0] {
            let case = format!("deflection {deflection}, seam {seam}");
            let (topo, solid) = capped_band(r, big, top, seam);
            let before = super::super::nonplanar::UNROLLED_CHARTS.with(std::cell::Cell::get);
            let (mesh, offsets) =
                tessellate_solid_grouped_with_tolerance(&topo, solid, deflection, angular_tol)
                    .unwrap_or_else(|e| panic!("{case}: {e}"));
            let unrolled =
                super::super::nonplanar::UNROLLED_CHARTS.with(std::cell::Cell::get) - before;
            assert_eq!(unrolled, 1, "{case}: the wall takes the unrolled chart");
            assert_eq!(boundary_edge_count(&mesh), 0, "{case}: open");
            assert_eq!(non_manifold_edge_count(&mesh), 0, "{case}: non-manifold");
            for (face, range) in offsets.windows(2).enumerate() {
                let indices = &mesh.indices[range[0] as usize..range[1] as usize];
                for tri in indices.chunks_exact(3) {
                    let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[tri[k] as usize]);
                    let normal = (b - a).cross(c - a);
                    assert!(normal.length() > 0.0, "{case}: face {face} degenerate");
                    let centroid = (a - ORIGIN + (b - ORIGIN) + (c - ORIGIN)) * (1.0 / 3.0);
                    let (out, sag) = match face {
                        0 => {
                            let out = Vec3::new(centroid.x(), centroid.y(), 0.0);
                            (out, r - out.length())
                        }
                        1 => (Z, top - centroid.z()),
                        _ => {
                            let radial = Vec3::new(0.0, centroid.y(), centroid.z());
                            (-radial, radial.length() - big)
                        }
                    };
                    assert!(normal.dot(out) > 0.0, "{case}: face {face} turned inward");
                    let sag = if face == 2 { -sag } else { sag };
                    assert!(
                        (-1e-9..=deflection).contains(&sag),
                        "{case}: face {face} centroid {sag} off its carrier"
                    );
                }
            }
            let faces = face_measures(&mesh, &offsets);
            assert_eq!(faces.len(), 3, "{case}");
            for (face, exact) in [wall, disc, patch].into_iter().enumerate() {
                assert!(
                    (faces[face].0 - exact).abs() <= deflection * exact,
                    "{case}: face {face} area {} of {exact}",
                    faces[face].0
                );
            }
            let area: f64 = faces.iter().map(|f| f.0).sum();
            let meshed: f64 = faces.iter().map(|f| f.1).sum();
            assert!(
                (meshed - volume).abs() <= deflection * area,
                "{case}: volume {meshed} of {volume}"
            );
        }
    }
}

fn split_loop(r: f64) -> (Topology, [EdgeId; 2], PerpendicularCylinderSectionCurve) {
    let curve = carrier(r, r.next_up(), PerpendicularSectionSide::Positive);
    let mut topo = Topology::new();
    let first = section_edge(&mut topo, &curve, (0.0, FRAC_PI_2));
    let data = topo.edge(first).unwrap();
    let mut next = Edge::new(data.end(), data.start(), data.curve().clone());
    next.set_trim(Some((FRAC_PI_2, TAU)));
    let second = topo.add_edge(next);
    (topo, [first, second], curve)
}

#[test]
fn split_section_walk_keeps_the_shared_quarter_turn() {
    let (topo, edges, curve) = split_loop(12.0);
    for forward in [true, false] {
        let mut uses = edges.map(|edge| OrientedEdge::new(edge, forward));
        if !forward {
            uses.reverse();
        }
        let wire = Wire::new(uses.to_vec(), true).unwrap();
        let mut expected = Vec::new();
        for oe in wire.edges() {
            let (_, mut params) = samples(&topo, oe.edge(), 0.005, 0.5);
            if !forward {
                params.reverse();
            }
            params.pop();
            expected.extend(params.into_iter().map(|t| curve.evaluate(t)));
        }
        let actual = sample_wire_positions(&topo, &wire, 1e-7, 0.005, 0.5).unwrap();
        assert!(
            actual.contains(&curve.evaluate(FRAC_PI_2)),
            "forward={forward}"
        );
        assert_eq!(actual, expected);
    }
}

#[test]
fn split_section_pool_shares_only_the_true_junctions() {
    use crate::tessellate::boundary_plan::BoundaryPlan;
    // At radius 1 the incoming edge's penultimate sample shares a grid
    // cell with the junction and the next edge's first interior sample.
    let (topo, [a, b], _) = split_loop(1.0);
    let mut points = remus_math::det_hash::DetHashMap::default();
    let mut params = remus_math::det_hash::DetHashMap::default();
    for edge in [a, b] {
        let (pts, ts) = samples(&topo, edge, 0.005, 0.5);
        points.insert(edge.index(), pts);
        params.insert(edge.index(), ts.into_iter().map(Some).collect());
    }
    let plan = BoundaryPlan::from_samples(&topo, points, params, 0.005, 0.5, false);
    let left = &plan.edge_chains[&a.index()];
    let right = &plan.edge_chains[&b.index()];
    assert_eq!(left.last(), right.first());
    assert_eq!(right.last(), left.first());
    for edge in [a, b] {
        for (&id, &pt) in plan.edge_chains[&edge.index()]
            .iter()
            .zip(&plan.edge_points[&edge.index()])
        {
            assert_eq!(plan.merged.positions[id as usize], pt);
        }
    }
}

/// Both faces mention all three sample IDs, but the second crosses the
/// first segment. With unmatched edges the closing weld coalesces 0 and 1.
#[test]
fn split_section_mesh_requires_segments_after_welding() {
    use crate::tessellate::{mesh_ops::weld_boundary_vertices, solid::keeps_section_samples};
    let (topo, solid) = inside_both(5.0, 10.0, 0.0);
    let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
    let owners = remus_topology::explorer::edge_to_face_map_for_faces(&topo, &faces).unwrap();
    let (&edge, pair) = owners
        .iter()
        .find(|(_, pair)| pair.len() == 2 && pair[0] != pair[1])
        .unwrap();
    let mut chains = remus_math::det_hash::DetHashMap::default();
    chains.insert(edge, vec![0, 1, 2]);
    let mut mesh = TriangleMesh {
        positions: vec![
            ORIGIN,
            Point3::new(0.005, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, -1.0, 0.0),
        ],
        normals: vec![Z; 5],
        indices: vec![0, 1, 3, 1, 2, 3, 1, 0, 4, 2, 1, 4],
    };
    let mut labels = vec![0, 0, 1, 1];
    let validate = |mesh: &TriangleMesh, labels: &[u32]| {
        keeps_section_samples(&[(edge, pair.as_slice())], &chains, mesh, pair, labels)
    };
    validate(&mesh, &labels).unwrap();

    // Even with both segments initially intact, an unrelated opening
    // touching sample 1 can put it and endpoint 0 into the weld set.
    let mut opened = mesh.clone();
    opened
        .positions
        .extend([Point3::new(0.5, 0.0, 1.0), Point3::new(1.0, 0.0, 1.0)]);
    opened.normals.extend([Z, Z]);
    opened.indices.extend([1, 5, 6]);
    let mut opened_labels = vec![0, 0, 1, 1, 0];
    validate(&opened, &opened_labels).unwrap();
    assert!(weld_boundary_vertices(
        &mut opened,
        0.005,
        Some(&mut opened_labels)
    ));
    assert!(!opened.indices.contains(&1));
    assert!(validate(&opened, &opened_labels).is_err());

    mesh.indices[6..].copy_from_slice(&[2, 0, 4, 1, 2, 4]);
    let missing = validate(&mesh, &labels);
    assert!(weld_boundary_vertices(&mut mesh, 0.005, Some(&mut labels)));
    assert!(!mesh.indices.contains(&1));
    assert!(
        missing.is_err(),
        "a shared sample without the segment was accepted"
    );
    assert!(
        validate(&mesh, &labels).is_err(),
        "a welded-away junction was accepted"
    );
}
