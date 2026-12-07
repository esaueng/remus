//! #2027: a planar face whose hole is tagged `FACE_OUTER_BOUND` and whose
//! perimeter is tagged `FACE_BOUND` (NIST STC 06 does so on 23 faces) takes
//! the bound certified to contain every other as its outer bound, and
//! discloses the retag; a face whose nesting cannot be certified keeps its
//! tags, as before.
//!
//! The NIST file is not committed. The fixtures are the kernel's own parts
//! and sheets, written by the STEP writer, with the tags of a face's bounds
//! swapped.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use remus_io::step::StepImportDiagnostic;
use remus_io::step::reader::read_step_with_report;
use remus_io::step::writer::write_step;
use remus_math::diagnostic::ToDiagnostic;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// A 20 x 20 x 10 block with a radius 3 hole through it along z.
const VOLUME: f64 = 4000.0 - PI * 9.0 * 10.0;

fn bored_block_step() -> String {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 20.0, 20.0, 10.0).unwrap();
    let bore = make_cylinder(&mut topo, 3.0, 12.0).unwrap();
    transform_solid(&mut topo, bore, &Mat4::translation(10.0, 10.0, -1.0)).unwrap();
    let part = boolean(&mut topo, BooleanOp::Cut, block, bore).unwrap();
    write_step(&topo, &[part]).unwrap()
}

fn entities(step: &str) -> BTreeMap<u64, String> {
    step.lines()
        .filter_map(|line| {
            let (id, body) = line.strip_prefix('#')?.split_once(" = ")?;
            Some((id.parse().ok()?, body.trim_end_matches(';').to_string()))
        })
        .collect()
}

fn refs(body: &str) -> Vec<u64> {
    body.split('#')
        .skip(1)
        .map(|rest| {
            rest.chars()
                .take_while(char::is_ascii_digit)
                .collect::<String>()
                .parse()
                .unwrap()
        })
        .collect()
}

fn replace_entity(step: &str, id: u64, body: &str) -> String {
    let prefix = format!("#{id} = ");
    let mut found = false;
    let lines: Vec<String> = step
        .lines()
        .map(|line| {
            if line.starts_with(&prefix) {
                found = true;
                format!("{prefix}{body};")
            } else {
                line.to_string()
            }
        })
        .collect();
    assert!(found, "no entity #{id}");
    lines.join("\n") + "\n"
}

/// The written block's top face (the first planar face with two bounds):
/// its id, its outer bound and its hole.
fn holed_face(step: &str) -> (u64, u64, u64) {
    let map = entities(step);
    let (face, outer, hole) = map
        .iter()
        .find_map(|(&id, body)| {
            if !body.starts_with("ADVANCED_FACE(") {
                return None;
            }
            let face_refs = refs(body);
            if !map[face_refs.last()?].starts_with("PLANE(") {
                return None;
            }
            let [first, second, _] = face_refs[..] else {
                return None;
            };
            if map[&first].starts_with("FACE_OUTER_BOUND(") {
                Some((id, first, second))
            } else {
                Some((id, second, first))
            }
        })
        .expect("a holed planar face");
    assert!(map[&hole].starts_with("FACE_BOUND("));
    (face, outer, hole)
}

/// The block with its top face's hole tagged outer and its perimeter not.
fn swapped_tags() -> (String, u64, u64, u64) {
    let step = bored_block_step();
    let (face, outer, hole) = holed_face(&step);
    let map = entities(&step);
    let swap = |body: &str, from: &str, to: &str| body.replacen(from, to, 1);
    let mut text = replace_entity(
        &step,
        outer,
        &swap(&map[&outer], "FACE_OUTER_BOUND(", "FACE_BOUND("),
    );
    text = replace_entity(
        &text,
        hole,
        &swap(&map[&hole], "FACE_BOUND(", "FACE_OUTER_BOUND("),
    );
    (text, face, outer, hole)
}

fn assert_bored_block(topo: &Topology, solid: SolidId) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let volume = solid_volume(topo, solid, 0.001).unwrap();
    assert!((volume - VOLUME).abs() <= 1e-9 * VOLUME, "{volume}");
    let mesh = tessellate_solid(topo, solid, 0.01).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);
    for (point, expected) in [
        ([10.0, 10.0, 5.0], PointClassification::Outside),
        ([14.0, 10.0, 5.0], PointClassification::Inside),
        ([10.0, 10.0, 11.0], PointClassification::Outside),
    ] {
        assert_eq!(
            classify_point(
                topo,
                solid,
                Point3::new(point[0], point[1], point[2]),
                0.01,
                1e-7
            )
            .unwrap(),
            expected,
            "{point:?}"
        );
    }
}

#[test]
fn a_hole_tagged_as_the_outer_bound_is_retagged_and_disclosed() {
    let clean = bored_block_step();
    let mut topo = Topology::new();
    let result = read_step_with_report(&clean, &mut topo).unwrap();
    assert!(
        result.diagnostics().is_empty(),
        "{:?}",
        result.diagnostics()
    );
    assert_bored_block(&topo, result.solids()[0]);
    let clean_counts = (topo.num_faces(), topo.num_wires(), topo.num_edges());

    let (swapped, face, outer, hole) = swapped_tags();
    let mut topo = Topology::new();
    let result = read_step_with_report(&swapped, &mut topo).unwrap();
    assert_eq!(result.solids().len(), 1);
    assert_bored_block(&topo, result.solids()[0]);
    assert_eq!(
        (topo.num_faces(), topo.num_wires(), topo.num_edges()),
        clean_counts
    );
    let [diagnostic] = result.diagnostics() else {
        panic!("{:?}", result.diagnostics());
    };
    let StepImportDiagnostic::OuterBoundRetagged {
        face_entity,
        tagged_outer_bound_entity,
        outer_bound_entity,
        ..
    } = diagnostic
    else {
        panic!("{diagnostic:?}");
    };
    assert_eq!(
        (
            *face_entity,
            *tagged_outer_bound_entity,
            *outer_bound_entity
        ),
        (face, hole, outer)
    );
    assert_eq!(diagnostic.diagnostic().code(), "step_outer_bound_retagged");
    assert!(diagnostic.edge_curve_entity() > 0);
}

/// The tagged outer bound repeated: two bounds coincide, so the reader
/// cannot certify a nesting and the tags stand, with no diagnostic, as on
/// a file read before the retag existed.
#[test]
fn a_face_whose_nesting_cannot_be_certified_keeps_its_tags() {
    let (swapped, face, outer, _) = swapped_tags();
    let map = entities(&swapped);
    let twice = replace_entity(
        &swapped,
        face,
        &map[&face].replacen(&format!("#{outer}"), &format!("#{outer}, #{outer}"), 1),
    );
    let mut topo = Topology::new();
    let result = read_step_with_report(&twice, &mut topo).unwrap();
    assert_eq!(result.solids().len(), 1);
    assert!(
        result.diagnostics().is_empty(),
        "{:?}",
        result.diagnostics()
    );
}

/// A 20 x 20 x 10 block with a 6 x 6 square hole through it, moved by
/// `offset`.
fn square_bored_block_step(offset: [f64; 3]) -> String {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 20.0, 20.0, 10.0).unwrap();
    let bore = make_box(&mut topo, 6.0, 6.0, 12.0).unwrap();
    transform_solid(&mut topo, bore, &Mat4::translation(7.0, 7.0, -1.0)).unwrap();
    let part = boolean(&mut topo, BooleanOp::Cut, block, bore).unwrap();
    transform_solid(
        &mut topo,
        part,
        &Mat4::translation(offset[0], offset[1], offset[2]),
    )
    .unwrap();
    write_step(&topo, &[part]).unwrap()
}

/// Review of #2232: a correctly tagged face 1e10 from the origin keeps its
/// tags. Sampled areas there carry roundoff far past their chord error; the
/// certified reader reads every loop relative to the face's own origin.
#[test]
fn a_correct_face_far_from_the_origin_keeps_its_tags() {
    let step = square_bored_block_step([1e10, 1e10 + 7.0, 0.0]);
    let mut topo = Topology::new();
    let result = read_step_with_report(&step, &mut topo).unwrap();
    assert_eq!(result.solids().len(), 1);
    assert!(
        result.diagnostics().is_empty(),
        "{:?}",
        result.diagnostics()
    );
}

/// A planar sheet in z = 0 bounded by an outer wire of the edges `build`
/// returns, with one polygonal hole through the points it returns.
fn sheet_step(build: impl FnOnce(&mut Topology) -> (Vec<Edge>, Vec<Point3>)) -> String {
    sheet_step_with_hole_edges(|topo| {
        let (outer, points) = build(topo);
        let v: Vec<_> = points
            .iter()
            .map(|&point| topo.add_vertex(Vertex::new(point, 1e-7)))
            .collect();
        let hole = (0..v.len())
            .map(|index| Edge::new(v[index], v[(index + 1) % v.len()], EdgeCurve::Line))
            .collect();
        (outer, hole)
    })
}

/// A planar sheet in z = 0 bounded by the outer edges and the hole edges
/// `build` returns, each chained head to tail.
fn sheet_step_with_hole_edges(
    build: impl FnOnce(&mut Topology) -> (Vec<Edge>, Vec<Edge>),
) -> String {
    let mut topo = Topology::new();
    let (outer_edges, hole_edges) = build(&mut topo);
    let mut wire = |edges: Vec<Edge>| {
        let uses: Vec<OrientedEdge> = edges
            .into_iter()
            .map(|edge| OrientedEdge::new(topo.add_edge(edge), true))
            .collect();
        topo.add_wire(Wire::new(uses, true).unwrap())
    };
    let outer = wire(outer_edges);
    let hole = wire(hole_edges);
    let face = topo.add_face(Face::new(
        outer,
        vec![hole],
        FaceSurface::Plane {
            normal: remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    ));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    topo.set_shell_body_class(shell, remus_topology::BodyClass::Sheet)
        .unwrap();
    remus_io::step::write_step_sheets(&topo, &[shell]).unwrap()
}

/// A 4 x 5 rectangle whose bottom edge is a degree-one B-spline running out
/// and back down a funnel 19 deep over `t` in [0.001, 0.004] of [0, 1], and
/// a 6 x 6 hole inside the funnel. The rectangle alone encloses 20 mm², the
/// whole boundary 238.5 mm².
fn funnel_sheet_step() -> String {
    sheet_step(|topo| {
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(4.0, 5.0, 0.0),
            Point3::new(0.0, 5.0, 0.0),
        ];
        let v: Vec<_> = corners
            .iter()
            .map(|&point| topo.add_vertex(Vertex::new(point, 1e-7)))
            .collect();
        let funnel = remus_math::nurbs::NurbsCurve::new(
            1,
            vec![0.0, 0.0, 0.001, 0.002, 0.003, 0.004, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(-8.0, -19.0, 0.0),
                Point3::new(13.0, -19.0, 0.0),
                Point3::new(3.0, 0.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
            ],
            vec![1.0; 6],
        )
        .unwrap();
        let mut bottom = Edge::new(v[0], v[1], EdgeCurve::NurbsCurve(funnel));
        bottom.set_trim(Some((0.0, 1.0)));
        (
            vec![
                bottom,
                Edge::new(v[1], v[2], EdgeCurve::Line),
                Edge::new(v[2], v[3], EdgeCurve::Line),
                Edge::new(v[3], v[0], EdgeCurve::Line),
            ],
            vec![
                Point3::new(-0.5, -11.0, 0.0),
                Point3::new(5.5, -11.0, 0.0),
                Point3::new(5.5, -17.0, 0.0),
                Point3::new(-0.5, -17.0, 0.0),
            ],
        )
    })
}

/// The sheet's one face: its id, its outer bound and its hole.
fn swap_face_tags(step: &str) -> (String, u64, u64, u64) {
    let (face, outer, hole) = holed_face(step);
    let map = entities(step);
    let swap = |body: &str, from: &str, to: &str| body.replacen(from, to, 1);
    let mut text = replace_entity(
        step,
        outer,
        &swap(&map[&outer], "FACE_OUTER_BOUND(", "FACE_BOUND("),
    );
    text = replace_entity(
        &text,
        hole,
        &swap(&map[&hole], "FACE_BOUND(", "FACE_OUTER_BOUND("),
    );
    (text, face, outer, hole)
}

/// Review of #2232: a spline excursion between sampled points decides
/// nothing. Correctly tagged, the funnel sheet keeps its tags. Swapped, the
/// perimeter is certified to hold the hole, but it is a spline the
/// simplicity certificate does not read, so the tags stand too.
#[test]
fn a_spline_excursion_between_samples_decides_nothing() {
    let step = funnel_sheet_step();
    assert_tags_kept(&step);
    let (swapped, ..) = swap_face_tags(&step);
    assert_tags_kept(&swapped);
}

/// Review of #2232: a square tube whose walls are 5e-5 thick. The two caps'
/// bounds enclose areas within their chord error of each other, but the
/// outer square is certified to contain the inner one, so swapped tags on
/// both caps are retagged and the tube validates.
#[test]
fn thin_walls_are_retagged_by_containment() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 20.0, 20.0, 10.0).unwrap();
    let bore = make_box(&mut topo, 19.9999, 19.9999, 12.0).unwrap();
    transform_solid(&mut topo, bore, &Mat4::translation(5e-5, 5e-5, -1.0)).unwrap();
    let tube = boolean(&mut topo, BooleanOp::Cut, block, bore).unwrap();
    let volume = 4000.0 - 19.9999 * 19.9999 * 10.0;
    let step = write_step(&topo, &[tube]).unwrap();

    let mut swapped = step;
    let mut faces = Vec::new();
    for _ in 0..2 {
        let (face, outer, hole) = holed_face_after(&swapped, &faces);
        faces.push(face);
        let map = entities(&swapped);
        swapped = replace_entity(
            &swapped,
            outer,
            &map[&outer].replacen("FACE_OUTER_BOUND(", "FACE_BOUND(", 1),
        );
        swapped = replace_entity(
            &swapped,
            hole,
            &map[&hole].replacen("FACE_BOUND(", "FACE_OUTER_BOUND(", 1),
        );
    }

    let mut topo = Topology::new();
    let result = read_step_with_report(&swapped, &mut topo).unwrap();
    assert_eq!(result.solids().len(), 1);
    assert_eq!(
        result
            .diagnostics()
            .iter()
            .filter(|diagnostic| matches!(
                diagnostic,
                StepImportDiagnostic::OuterBoundRetagged { .. }
            ))
            .count(),
        2,
        "{:?}",
        result.diagnostics()
    );
    let solid = result.solids()[0];
    let report = validate_solid(&topo, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let measured = solid_volume(&topo, solid, 0.001).unwrap();
    assert!(
        (measured - volume).abs() <= 1e-6 * volume,
        "{measured} vs {volume}"
    );
}

/// The first holed planar face not in `skip`: its id, outer bound and hole.
fn holed_face_after(step: &str, skip: &[u64]) -> (u64, u64, u64) {
    let map = entities(step);
    map.iter()
        .find_map(|(&id, body)| {
            if skip.contains(&id) || !body.starts_with("ADVANCED_FACE(") {
                return None;
            }
            let face_refs = refs(body);
            if !map[face_refs.last()?].starts_with("PLANE(") {
                return None;
            }
            let [first, second, _] = face_refs[..] else {
                return None;
            };
            if map[&first].starts_with("FACE_OUTER_BOUND(") {
                Some((id, first, second))
            } else {
                Some((id, second, first))
            }
        })
        .expect("a holed planar face")
}

/// Review of #2232: a bound that crosses the perimeter. The sheet's hole
/// runs past its outer square's edge and is tagged outer: the loops cross,
/// so no bound contains the others, and nothing is retagged.
#[test]
fn crossing_bounds_are_never_retagged() {
    let step = sheet_step(|topo| {
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(20.0, 0.0, 0.0),
            Point3::new(20.0, 20.0, 0.0),
            Point3::new(0.0, 20.0, 0.0),
        ];
        let v: Vec<_> = corners
            .iter()
            .map(|&point| topo.add_vertex(Vertex::new(point, 1e-7)))
            .collect();
        (
            (0..4)
                .map(|index| Edge::new(v[index], v[(index + 1) % 4], EdgeCurve::Line))
                .collect(),
            vec![
                Point3::new(17.0, 7.0, 0.0),
                Point3::new(17.0, 13.0, 0.0),
                Point3::new(23.0, 13.0, 0.0),
                Point3::new(23.0, 7.0, 0.0),
            ],
        )
    });
    let (swapped, ..) = swap_face_tags(&step);
    assert_tags_kept(&swapped);
}

/// `step` reads as one sheet, with no diagnostic: its tags stand.
fn assert_tags_kept(step: &str) {
    let mut topo = Topology::new();
    let result = remus_io::step::read_step_bodies(step, &mut topo).unwrap();
    assert_eq!(result.sheets().len(), 1);
    assert!(
        result.diagnostics().is_empty(),
        "{:?}",
        result.diagnostics()
    );
}

/// A 20 x 20 sheet with a 6 x 6 hole in its middle, whose bottom side is
/// `bottom` from (0, 0, 0) to (20, 0, 0).
fn square_sheet_step(bottom: remus_math::nurbs::NurbsCurve) -> String {
    sheet_step(|topo| {
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(20.0, 0.0, 0.0),
            Point3::new(20.0, 20.0, 0.0),
            Point3::new(0.0, 20.0, 0.0),
        ];
        let v: Vec<_> = corners
            .iter()
            .map(|&point| topo.add_vertex(Vertex::new(point, 1e-7)))
            .collect();
        let (low, high) = remus_math::traits::ParametricCurve::domain(&bottom);
        let mut first = Edge::new(v[0], v[1], EdgeCurve::NurbsCurve(bottom));
        first.set_trim(Some((low, high)));
        (
            vec![
                first,
                Edge::new(v[1], v[2], EdgeCurve::Line),
                Edge::new(v[2], v[3], EdgeCurve::Line),
                Edge::new(v[3], v[0], EdgeCurve::Line),
            ],
            vec![
                Point3::new(7.0, 13.0, 0.0),
                Point3::new(13.0, 13.0, 0.0),
                Point3::new(13.0, 7.0, 0.0),
                Point3::new(7.0, 7.0, 0.0),
            ],
        )
    })
}

/// Review of #2232: a straight side written as one degree-256 Bézier. The
/// nesting reader extracts every span before its work limit applies, at a
/// cost cubic in the degree, so a face whose extraction would cost more
/// than the budget is not read: correctly tagged it imports as before, and
/// swapped its tags stand.
#[test]
fn a_bound_too_costly_to_read_keeps_its_tags() {
    let degree = 256;
    #[allow(clippy::cast_precision_loss)]
    let points: Vec<Point3> = (0..=degree)
        .map(|index| Point3::new(20.0 * index as f64 / degree as f64, 0.0, 0.0))
        .collect();
    let knots: Vec<f64> = std::iter::repeat_n(0.0, degree + 1)
        .chain(std::iter::repeat_n(1.0, degree + 1))
        .collect();
    let bottom =
        remus_math::nurbs::NurbsCurve::new(degree, knots, points, vec![1.0; degree + 1]).unwrap();
    let step = square_sheet_step(bottom);
    assert_tags_kept(&step);
    let (swapped, ..) = swap_face_tags(&step);
    assert_tags_kept(&swapped);
}

/// Review of #2232: a bound that leaves the face's plane. The hole's
/// bottom side is a degree-one spline with a 3 mm spike out of the plane
/// over `t` in [0.001, 0.003] of [0, 1], between the points the reader's
/// own plane check samples, which projection onto the plane would hide.
/// The bounds are not certified in the plane, so swapped tags stand.
#[test]
fn a_bound_off_the_plane_keeps_its_tags() {
    let step = sheet_step_with_hole_edges(|topo| {
        let mut ring = |points: [Point3; 4]| -> Vec<_> {
            points
                .iter()
                .map(|&point| topo.add_vertex(Vertex::new(point, 1e-7)))
                .collect()
        };
        let o = ring([
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(20.0, 0.0, 0.0),
            Point3::new(20.0, 20.0, 0.0),
            Point3::new(0.0, 20.0, 0.0),
        ]);
        let h = ring([
            Point3::new(7.0, 7.0, 0.0),
            Point3::new(7.0, 13.0, 0.0),
            Point3::new(13.0, 13.0, 0.0),
            Point3::new(13.0, 7.0, 0.0),
        ]);
        let spike = remus_math::nurbs::NurbsCurve::new(
            1,
            vec![0.0, 0.0, 0.001, 0.002, 0.003, 1.0, 1.0],
            vec![
                Point3::new(13.0, 7.0, 0.0),
                Point3::new(12.9, 7.0, 0.0),
                Point3::new(12.85, 7.0, 3.0),
                Point3::new(12.8, 7.0, 0.0),
                Point3::new(7.0, 7.0, 0.0),
            ],
            vec![1.0; 5],
        )
        .unwrap();
        let mut bottom = Edge::new(h[3], h[0], EdgeCurve::NurbsCurve(spike));
        bottom.set_trim(Some((0.0, 1.0)));
        let line = |a, b| Edge::new(a, b, EdgeCurve::Line);
        (
            (0..4)
                .map(|index| line(o[index], o[(index + 1) % 4]))
                .collect(),
            vec![line(h[0], h[1]), line(h[1], h[2]), line(h[2], h[3]), bottom],
        )
    });
    let (swapped, ..) = swap_face_tags(&step);
    assert_tags_kept(&swapped);
}

/// Review of #2232: a self-crossing bound is never taken as outer. A bow
/// tie with a square inside one lobe, the square tagged outer: the bow tie
/// holds the square, but it crosses itself, so the tags stand.
#[test]
fn a_self_crossing_bound_is_never_taken_as_outer() {
    let step = sheet_step(|topo| {
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(20.0, 20.0, 0.0),
            Point3::new(20.0, 0.0, 0.0),
            Point3::new(0.0, 20.0, 0.0),
        ];
        let v: Vec<_> = corners
            .iter()
            .map(|&point| topo.add_vertex(Vertex::new(point, 1e-7)))
            .collect();
        (
            (0..4)
                .map(|index| Edge::new(v[index], v[(index + 1) % 4], EdgeCurve::Line))
                .collect(),
            vec![
                Point3::new(1.0, 8.0, 0.0),
                Point3::new(1.0, 12.0, 0.0),
                Point3::new(3.0, 12.0, 0.0),
                Point3::new(3.0, 8.0, 0.0),
            ],
        )
    });
    let (swapped, ..) = swap_face_tags(&step);
    assert_tags_kept(&swapped);
}

/// A slot (two lines joined by tangent half circles) with a square hole,
/// the hole tagged outer: the slot is certified simple, its tangent
/// junctions meeting only at their shared ends, and is taken as outer.
#[test]
fn a_slot_with_tangent_arcs_is_taken_as_outer() {
    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;
    use std::f64::consts::FRAC_PI_2;
    let step = sheet_step(|topo| {
        let corners = [
            Point3::new(5.0, 5.0, 0.0),
            Point3::new(15.0, 5.0, 0.0),
            Point3::new(15.0, 15.0, 0.0),
            Point3::new(5.0, 15.0, 0.0),
        ];
        let v: Vec<_> = corners
            .iter()
            .map(|&point| topo.add_vertex(Vertex::new(point, 1e-7)))
            .collect();
        let arc = |centre: Point3, start, end, from: f64| {
            let circle = Circle3D::new_with_ref(
                centre,
                Vec3::new(0.0, 0.0, 1.0),
                5.0,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle));
            edge.set_trim(Some((from, from + PI)));
            edge
        };
        (
            vec![
                Edge::new(v[0], v[1], EdgeCurve::Line),
                arc(Point3::new(15.0, 10.0, 0.0), v[1], v[2], -FRAC_PI_2),
                Edge::new(v[2], v[3], EdgeCurve::Line),
                arc(Point3::new(5.0, 10.0, 0.0), v[3], v[0], FRAC_PI_2),
            ],
            vec![
                Point3::new(8.0, 12.0, 0.0),
                Point3::new(12.0, 12.0, 0.0),
                Point3::new(12.0, 8.0, 0.0),
                Point3::new(8.0, 8.0, 0.0),
            ],
        )
    });
    assert_tags_kept(&step);
    let (swapped, face, outer, hole) = swap_face_tags(&step);
    let mut topo = Topology::new();
    let result = remus_io::step::read_step_bodies(&swapped, &mut topo).unwrap();
    assert_eq!(result.sheets().len(), 1);
    let [
        StepImportDiagnostic::OuterBoundRetagged {
            face_entity,
            tagged_outer_bound_entity,
            outer_bound_entity,
            ..
        },
    ] = result.diagnostics()
    else {
        panic!("{:?}", result.diagnostics());
    };
    assert_eq!(
        (
            *face_entity,
            *tagged_outer_bound_entity,
            *outer_bound_entity
        ),
        (face, hole, outer)
    );
}

/// A planar sheet in z = 0 bounded by the polygon `outer` with the polygons
/// `holes` as its inner bounds, written in that order.
fn polygon_sheet_step(outer: &[[f64; 2]], holes: &[&[[f64; 2]]]) -> String {
    let mut topo = Topology::new();
    let mut wire = |points: &[[f64; 2]]| {
        let v: Vec<_> = points
            .iter()
            .map(|&[x, y]| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7)))
            .collect();
        let uses: Vec<OrientedEdge> = (0..v.len())
            .map(|index| {
                let edge = Edge::new(v[index], v[(index + 1) % v.len()], EdgeCurve::Line);
                OrientedEdge::new(topo.add_edge(edge), true)
            })
            .collect();
        topo.add_wire(Wire::new(uses, true).unwrap())
    };
    let outer = wire(outer);
    let inner = holes.iter().map(|hole| wire(hole)).collect();
    let face = topo.add_face(Face::new(
        outer,
        inner,
        FaceSurface::Plane {
            normal: remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    ));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    topo.set_shell_body_class(shell, remus_topology::BodyClass::Sheet)
        .unwrap();
    remus_io::step::write_step_sheets(&topo, &[shell]).unwrap()
}

/// Review of #2232: one `EDGE_LOOP` holding two rectangles 0.0005 apart,
/// each starting where the other's walk jumps to it, with the tagged hole
/// inside the first. Every vertex is met by two edges,
/// but the bound is two cycles, not one simple loop: it is never taken as
/// the outer bound.
#[test]
fn a_bound_of_two_cycles_is_never_taken_as_outer() {
    let step = polygon_sheet_step(
        &[[10.0, 0.0], [10.0, 20.0], [0.0, 20.0], [0.0, 0.0]],
        &[
            &[[4.0, 12.0], [6.0, 12.0], [6.0, 8.0], [4.0, 8.0]],
            &[[10.0005, 0.0], [20.0, 0.0], [20.0, 20.0], [10.0005, 20.0]],
        ],
    );
    let map = entities(&step);
    let (face, body) = map
        .iter()
        .find(|(_, body)| body.starts_with("ADVANCED_FACE("))
        .unwrap();
    let [first, hole, second, _] = refs(body)[..] else {
        panic!("{body}");
    };
    assert!(map[&first].starts_with("FACE_OUTER_BOUND("));
    // Merge the second rectangle's edges into the first's loop and drop its
    // bound from the face.
    let first_loop = refs(&map[&first])[0];
    let second_loop = refs(&map[&second])[0];
    let extra: Vec<String> = refs(&map[&second_loop])
        .iter()
        .map(|id| format!("#{id}"))
        .collect();
    let loop_body = &map[&first_loop];
    let merged = format!(
        "{}, {}))",
        &loop_body[..loop_body.len() - 2],
        extra.join(", ")
    );
    let mut text = replace_entity(&step, first_loop, &merged);
    text = replace_entity(
        &text,
        *face,
        &body.replacen(&format!(", #{second})"), ")", 1),
    );
    let (swapped, ..) = swap_face_tags(&text);
    let (_, outer, tagged) = holed_face(&swapped);
    assert_eq!((outer, tagged), (hole, first));
    assert_tags_kept(&swapped);
}

/// A sheet whose outer bound has a cusp: a line from the origin to
/// `(10, 0)` and an arc of the circle of radius 5 about `(10, 5 − dip)`
/// leaving its end along it, back to `(5, 5 − dip)`; its hole lies inside.
/// Everything is moved `shift` along x.
fn cusp_sheet_step(dip: f64, shift: f64) -> String {
    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;
    let at = |x: f64, y: f64| Point3::new(x + shift, y, 0.0);
    let centre = at(10.0, 5.0 - dip);
    sheet_step(|topo| {
        let corners = [at(5.0, centre.y()), at(0.0, 0.0), at(10.0, 0.0)];
        let v: Vec<_> = corners
            .iter()
            .map(|&point| topo.add_vertex(Vertex::new(point, 1e-7)))
            .collect();
        // Seen from +z this circle turns clockwise: from its lowest point
        // at t = π/2 it runs left, above the line (or `dip` below it, then
        // up across it), then up to (5, 5).
        let circle = Circle3D::new_with_ref(
            centre,
            Vec3::new(0.0, 0.0, -1.0),
            5.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let mut arc = Edge::new(v[2], v[0], EdgeCurve::Circle(circle));
        arc.set_trim(Some((std::f64::consts::FRAC_PI_2, PI)));
        (
            vec![
                Edge::new(v[0], v[1], EdgeCurve::Line),
                Edge::new(v[1], v[2], EdgeCurve::Line),
                arc,
            ],
            vec![at(3.0, 1.5), at(5.0, 1.5), at(5.0, 0.5), at(3.0, 0.5)],
        )
    })
}

/// Review of #2232: an arc leaving a line's end along it, its circle
/// reaching `5e-8` across the line (its end that far off the shared
/// vertex), crosses the line `7e-4` from that vertex. The two edges leave
/// the vertex together (a cusp) and their carriers cross, so nothing
/// certifies that they meet only there, and the bound is never taken as
/// outer.
#[test]
fn a_cusp_between_adjacent_edges_is_never_taken_as_outer() {
    let (swapped, ..) = swap_face_tags(&cusp_sheet_step(5e-8, 0.0));
    assert_tags_kept(&swapped);
}

/// Review of #2232: the same crossing cusp `1e6` from the origin. Its
/// rounding is read relative to the loop, not to the world origin, so the
/// crossing depth still exceeds it and the tags are kept.
#[test]
fn a_crossing_cusp_far_from_the_origin_is_never_taken_as_outer() {
    let (swapped, ..) = swap_face_tags(&cusp_sheet_step(5e-8, 1e6));
    assert_tags_kept(&swapped);
}

/// Review of #2232: a line and an arc of radius `5e-5` leaving their shared
/// vertex at a sine of `0.064` (above the cusp threshold), the vertex on
/// both carriers. The arc dips below the line and crosses it again
/// `6.4e-6` from the vertex, inside the disk the departure angle sizes:
/// that second meeting of the carriers is on both edges, so the bound is
/// never taken as outer. The same holds when the line is the bottom arc of
/// a circle of radius 1000 through the vertex, whose two meetings with the
/// small circle lie too close for rounding to tell apart.
#[test]
fn a_crossing_inside_a_corner_disk_is_never_taken_as_outer() {
    for bent in [false, true] {
        let (swapped, ..) = swap_face_tags(&corner_disk_step(bent));
        assert_tags_kept(&swapped);
    }
}

/// The corner-disk loop: from the origin along `y = 0` (or the bottom arc
/// of the circle of radius 1000 through its end, when `bent`) to
/// `(1.5e-4, 0)`, an arc of radius `5e-5` leaving it at a sine of `0.064`,
/// and a line back; a small hole inside.
fn corner_disk_step(bent: bool) -> String {
    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;
    let r = 5e-5;
    let sine: f64 = 0.064;
    let rise = (1.0 - sine * sine).sqrt();
    let corner = 1.5e-4;
    let centre = Point3::new(corner - sine * r, r * rise, 0.0);
    sheet_step(|topo| {
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(corner, 0.0, 0.0),
            Point3::new(centre.x() - r, centre.y(), 0.0),
        ];
        let v: Vec<_> = corners
            .iter()
            .map(|&point| topo.add_vertex(Vertex::new(point, 1e-7)))
            .collect();
        // Seen from +z the circle turns clockwise: `c + r (cos t, −sin t)`,
        // the corner at `cos t = sine`, its leftmost point at `t = π`.
        let circle = Circle3D::new_with_ref(
            centre,
            Vec3::new(0.0, 0.0, -1.0),
            r,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let mut arc = Edge::new(v[1], v[2], EdgeCurve::Circle(circle));
        arc.set_trim(Some((rise.atan2(sine), PI)));
        let incoming = if bent {
            // Counterclockwise along the bottom of the large circle.
            let big = 1000.0;
            let circle = Circle3D::new_with_ref(
                Point3::new(corner, big, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                big,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let mut edge = Edge::new(v[0], v[1], EdgeCurve::Circle(circle));
            edge.set_trim(Some(((-big).atan2(-corner), -std::f64::consts::FRAC_PI_2)));
            edge
        } else {
            Edge::new(v[0], v[1], EdgeCurve::Line)
        };
        (
            vec![incoming, arc, Edge::new(v[2], v[0], EdgeCurve::Line)],
            vec![
                Point3::new(4e-5, 1.5e-5, 0.0),
                Point3::new(6e-5, 1.5e-5, 0.0),
                Point3::new(6e-5, 0.5e-5, 0.0),
                Point3::new(4e-5, 0.5e-5, 0.0),
            ],
        )
    })
}

/// Review of #2232: a major arc of a circle of radius 50 closed by a chord
/// `0.002` long, the two edges sharing both ends at a transversal angle.
/// Each end's disk holds one meeting of the carriers, which meet at most
/// twice, so the loop is simple and is taken as outer.
#[test]
fn a_major_arc_closed_by_a_short_chord_is_taken_as_outer() {
    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;
    let r = 50.0;
    let half = (0.001_f64 / r).asin();
    let at = |angle: f64| Point3::new(r * angle.cos(), r * angle.sin(), 0.0);
    let start = -std::f64::consts::FRAC_PI_2 + half;
    let end = 3.0 * std::f64::consts::FRAC_PI_2 - half;
    let step = sheet_step(|topo| {
        let v = [
            topo.add_vertex(Vertex::new(at(start), 1e-7)),
            topo.add_vertex(Vertex::new(at(end), 1e-7)),
        ];
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            r,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let mut arc = Edge::new(v[0], v[1], EdgeCurve::Circle(circle));
        arc.set_trim(Some((start, end)));
        (
            vec![arc, Edge::new(v[1], v[0], EdgeCurve::Line)],
            vec![
                Point3::new(-10.0, 10.0, 0.0),
                Point3::new(10.0, 10.0, 0.0),
                Point3::new(10.0, -10.0, 0.0),
                Point3::new(-10.0, -10.0, 0.0),
            ],
        )
    });
    assert_tags_kept(&step);
    let (swapped, face, outer, hole) = swap_face_tags(&step);
    let mut topo = Topology::new();
    let result = remus_io::step::read_step_bodies(&swapped, &mut topo).unwrap();
    let [
        StepImportDiagnostic::OuterBoundRetagged {
            face_entity,
            tagged_outer_bound_entity,
            outer_bound_entity,
            ..
        },
    ] = result.diagnostics()
    else {
        panic!("{:?}", result.diagnostics());
    };
    assert_eq!(
        (
            *face_entity,
            *tagged_outer_bound_entity,
            *outer_bound_entity
        ),
        (face, hole, outer)
    );
}

/// A cusp whose carriers are tangent (the circle touches the line at the
/// shared vertex and stays on one side of it) is certified: the edges meet
/// only there, and the bound is taken as outer, at the origin and `1e6`
/// from it. NIST STC 06 has such cusps where a fillet meets a larger arc.
#[test]
fn a_tangent_cusp_is_taken_as_outer() {
    for shift in [0.0, 1e6] {
        tangent_cusp_is_retagged(shift);
    }
}

fn tangent_cusp_is_retagged(shift: f64) {
    let step = cusp_sheet_step(0.0, shift);
    assert_tags_kept(&step);
    let (swapped, face, outer, hole) = swap_face_tags(&step);
    let mut topo = Topology::new();
    let result = remus_io::step::read_step_bodies(&swapped, &mut topo).unwrap();
    let [
        StepImportDiagnostic::OuterBoundRetagged {
            face_entity,
            tagged_outer_bound_entity,
            outer_bound_entity,
            ..
        },
    ] = result.diagnostics()
    else {
        panic!("{:?}", result.diagnostics());
    };
    assert_eq!(
        (
            *face_entity,
            *tagged_outer_bound_entity,
            *outer_bound_entity
        ),
        (face, hole, outer)
    );
}
