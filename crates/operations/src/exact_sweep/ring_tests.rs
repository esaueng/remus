//! Swept rings and hollow arcs (#2033): a disc or a tube swept round a whole
//! circle, or round an arc short of one, measured against Pappus through
//! every reading the kernel offers (`solid_volume`, which the WASM `volume()`
//! reads, and `mass_properties`), with a hole's walls filed as a cavity; and
//! path ends joined by one distance wherever the path lies.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::curves::Circle3D;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::builder::{make_circle_edge, make_line_edge};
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

/// The issue's ring: path radius 20, tube radius 3, bore 1.8.
const PATH: f64 = 20.0;
const TUBE: f64 = 3.0;
const BORE: f64 = 1.8;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// A disc of radius `outer` about `at`, square to `normal`, holed by a
/// concentric `inner` circle when given.
fn section(
    topo: &mut Topology,
    at: Point3,
    normal: Vec3,
    outer: f64,
    inner: Option<f64>,
) -> FaceId {
    let edge = make_circle_edge(topo, at, normal, outer, 1e-7).unwrap();
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    let holes = inner.map_or_else(Vec::new, |r| {
        let edge = make_circle_edge(topo, at, normal, r, 1e-7).unwrap();
        vec![topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, false)], true).unwrap())]
    });
    topo.add_face(Face::new(
        wire,
        holes,
        FaceSurface::Plane {
            normal,
            d: crate::dot_normal_point(normal, at),
        },
    ))
}

/// An arc of radius `radius` about `centre` in its `z` plane, counter-
/// clockwise about +Z from angle `a` to `b`; a whole turn is one closed edge.
fn arc(topo: &mut Topology, centre: Point3, radius: f64, a: f64, b: f64) -> EdgeId {
    let circle = Circle3D::with_axes(centre, Z, radius, X, Y).unwrap();
    let start = topo.add_vertex(Vertex::new(circle.evaluate(a), 1e-7));
    #[allow(clippy::float_cmp)]
    let end = if b - a == 2.0 * PI {
        start
    } else {
        topo.add_vertex(Vertex::new(circle.evaluate(b), 1e-7))
    };
    let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle));
    edge.set_trim(Some((a, b)));
    topo.add_edge(edge)
}

fn rel(measured: f64, exact: f64) -> f64 {
    (measured - exact).abs() / exact.abs()
}

/// `(planes, tori)`; anything else fails.
fn census(topo: &Topology, solid: SolidId) -> (usize, usize) {
    let mut c = (0, 0);
    for face in solid_faces(topo, solid).unwrap() {
        match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { .. } => c.0 += 1,
            FaceSurface::Torus(_) => c.1 += 1,
            other => panic!("unexpected {}", other.type_tag()),
        }
    }
    c
}

fn open_mesh_edges(mesh: &crate::tessellate::TriangleMesh) -> usize {
    use std::collections::BTreeMap;
    let mut uses: BTreeMap<(u32, u32), i32> = BTreeMap::new();
    for t in mesh.indices.chunks(3) {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    uses.values().filter(|&&c| c == 1).count()
}

/// The divergence-theorem volume of a closed mesh, about its first vertex.
fn mesh_volume(mesh: &crate::tessellate::TriangleMesh) -> f64 {
    let o = mesh.positions[0];
    let mut six = 0.0;
    for t in mesh.indices.chunks(3) {
        let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
        six += (a - o).dot((b - o).cross(c - o));
    }
    six / 6.0
}

fn assert_probe(topo: &Topology, solid: SolidId, at: Point3, inside: bool, label: &str) {
    let found = crate::classify::classify_point(topo, solid, at, 0.01, 1e-9).unwrap();
    let expected = if inside {
        crate::classify::PointClassification::Inside
    } else {
        crate::classify::PointClassification::Outside
    };
    assert_eq!(found, expected, "{label}: probe {at:?}");
}

/// Every reading of a swept body's volume: `solid_volume` at coarse to fine
/// deflections, `mass_properties`, and a closed mesh within its chords.
fn assert_measures(topo: &Topology, solid: SolidId, exact: f64, label: &str) {
    let report = crate::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {report:?}");
    for deflection in [1.0, 0.1, 0.01] {
        let read = crate::measure::solid_volume(topo, solid, deflection).unwrap();
        assert!(
            rel(read, exact) < 1e-9,
            "{label}: solid_volume at {deflection} reads {read}, Pappus {exact}"
        );
    }
    let mass = crate::measure::mass_properties(topo, solid).unwrap().mass;
    assert!(rel(mass, exact) < 1e-9, "{label}: mass {mass} vs {exact}");
    let mesh = crate::tessellate::tessellate_solid(topo, solid, 0.05).unwrap();
    assert_eq!(open_mesh_edges(&mesh), 0, "{label}: watertight");
    let enclosed = mesh_volume(&mesh);
    assert!(
        rel(enclosed, exact) < 1e-2,
        "{label}: mesh {enclosed} vs {exact}"
    );
}

/// The issue's two rings, at the origin and 1e5 out (100 m in the issue's
/// millimetres): a disc ring is one
/// shell of two torus half turns; a tube ring keeps its bore as a cavity, an
/// inner shell of the bore's two half turns. Both read Pappus everywhere:
/// `solid_volume` read 0 for both.
#[test]
fn whole_rings_measure_pappus_and_keep_the_bore_as_a_cavity() {
    let disc = PI * TUBE * TUBE * 2.0 * PI * PATH;
    let tube = PI * BORE.mul_add(-BORE, TUBE * TUBE) * 2.0 * PI * PATH;
    assert!((disc - 3_553.057_584).abs() < 1e-6, "{disc}");
    assert!((tube - 2_273.956_854).abs() < 1e-6, "{tube}");
    for offset in [0.0, 1e5] {
        for (label, bore, exact) in [("disc ring", None, disc), ("tube ring", Some(BORE), tube)] {
            let label = format!("{label} at {offset}");
            let mut topo = Topology::new();
            let centre = p(offset, 0.0, 0.0);
            let face = section(&mut topo, p(offset + PATH, 0.0, 0.0), Y, TUBE, bore);
            let path = make_circle_edge(&mut topo, centre, Z, PATH, 1e-7).unwrap();
            let solid = sweep_exact(&mut topo, face, &[path]).unwrap();
            let body = topo.solid(solid).unwrap();
            let cavities = body.inner_shells().to_vec();
            assert_eq!(
                topo.shell(body.outer_shell()).unwrap().faces().len(),
                2,
                "{label}"
            );
            assert_eq!(cavities.len(), usize::from(bore.is_some()), "{label}");
            for cavity in cavities {
                let faces = topo.shell(cavity).unwrap().faces().to_vec();
                assert_eq!(faces.len(), 2, "{label}");
                for face in faces {
                    let face = topo.face(face).unwrap();
                    assert!(matches!(face.surface(), FaceSurface::Torus(_)), "{label}");
                    // A cavity face faces into the void, away from the material.
                    assert!(face.is_reversed(), "{label}");
                }
            }
            assert_eq!(
                census(&topo, solid),
                (0, if bore.is_some() { 4 } else { 2 })
            );
            assert_measures(&topo, solid, exact, &label);

            let wall = f64::midpoint(TUBE, BORE);
            for turn in [0.0, 1.0, 2.5, 4.0] {
                let (s, c) = f64::sin_cos(turn);
                let at = |r: f64, z: f64| p(offset + r * c, r * s, z);
                assert_probe(&topo, solid, at(PATH + wall, 0.0), true, &label);
                assert_probe(&topo, solid, at(PATH, wall), true, &label);
                assert_probe(&topo, solid, at(PATH, 0.0), bore.is_none(), &label);
                assert_probe(&topo, solid, at(PATH + TUBE + 0.5, 0.0), false, &label);
                assert_probe(&topo, solid, at(PATH - TUBE - 0.5, 0.0), false, &label);
            }
            assert_probe(&topo, solid, centre, false, &label);
        }
    }
}

/// A closed path of two half-turn arcs, as a drawing gives it, builds the
/// same ring as one whole circle.
#[test]
fn a_ring_of_two_arcs_measures_pappus() {
    let tube = PI * BORE.mul_add(-BORE, TUBE * TUBE) * 2.0 * PI * PATH;
    let mut topo = Topology::new();
    let face = section(&mut topo, p(PATH, 0.0, 0.0), Y, TUBE, Some(BORE));
    let circle = Circle3D::with_axes(p(0.0, 0.0, 0.0), Z, PATH, X, Y).unwrap();
    let a = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(circle.evaluate(PI), 1e-7));
    let mut first = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
    first.set_trim(Some((0.0, PI)));
    let mut second = Edge::new(b, a, EdgeCurve::Circle(circle));
    second.set_trim(Some((PI, 2.0 * PI)));
    let path = [topo.add_edge(first), topo.add_edge(second)];
    let solid = sweep_exact(&mut topo, face, &path).unwrap();
    assert_eq!(topo.solid(solid).unwrap().inner_shells().len(), 1);
    assert_measures(&topo, solid, tube, "two-arc tube ring");
}

/// Hollow and solid sections swept round arcs short of a whole turn, from
/// near-full to narrow: each has two annular (or disc) caps, one shell, and
/// reads Pappus. A tube swept 359° read 2.1 instead of 2267.6, and 180° read
/// zero.
#[test]
fn partial_and_near_full_arcs_measure_pappus() {
    for degrees in [359.9, 359.0, 300.0, 270.0, 180.0, 90.0, 30.0] {
        for bore in [None, Some(BORE)] {
            let label = format!("{degrees}° bore {bore:?}");
            let turn = f64::to_radians(degrees);
            let area = PI * bore.map_or(TUBE * TUBE, |b| b.mul_add(-b, TUBE * TUBE));
            let mut topo = Topology::new();
            let face = section(&mut topo, p(PATH, 0.0, 0.0), Y, TUBE, bore);
            let path = arc(&mut topo, p(0.0, 0.0, 0.0), PATH, 0.0, turn);
            let solid = sweep_exact(&mut topo, face, &[path]).unwrap();
            assert!(
                topo.solid(solid).unwrap().inner_shells().is_empty(),
                "{label}"
            );
            let (planes, _) = census(&topo, solid);
            assert_eq!(planes, 2, "{label}");
            assert_measures(&topo, solid, area * PATH * turn, &label);
            if bore.is_some() {
                let mid = 0.5 * turn;
                let (s, c) = mid.sin_cos();
                assert_probe(&topo, solid, p(PATH * c, PATH * s, 0.0), false, &label);
                let r = PATH + f64::midpoint(TUBE, BORE);
                assert_probe(&topo, solid, p(r * c, r * s, 0.0), true, &label);
            }
        }
    }
}

/// The issue comment's arc: R20 from 180° to 539.99985676°, a 0.00005 gap
/// between its ends. It is an open path wherever it lies: two caps, its
/// drawn gap kept. 1e5 out (100 m in the issue's millimetres) the old join
/// (1e-4 there) closed it into a ring, which was then refused.
#[test]
fn a_drawn_gap_stays_open_wherever_the_path_lies() {
    let (a, b) = (PI, f64::to_radians(539.999_856_76));
    for offset in [0.0, 1e5, -1e5] {
        let label = format!("gap at {offset}");
        let mut topo = Topology::new();
        let centre = p(offset, 0.0, 0.0);
        let start = p(offset - PATH, 0.0, 0.0);
        let face = section(&mut topo, start, Y, TUBE, None);
        let path = arc(&mut topo, centre, PATH, a, b);
        let gap = (topo.vertex(topo.edge(path).unwrap().end()).unwrap().point() - start).length();
        assert!((gap - 5e-5).abs() < 1e-6, "{label}: gap {gap}");
        let solid = sweep_exact(&mut topo, face, &[path]).unwrap();
        assert_eq!(census(&topo, solid), (2, 1), "{label}");
        let report = crate::validate::validate_solid(&topo, solid).unwrap();
        assert!(report.is_valid(), "{label}: {report:?}");
        let exact = PI * TUBE * TUBE * PATH * (b - a);
        let read = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();
        assert!(rel(read, exact) < 1e-9, "{label}: {read} vs {exact}");
    }
}

/// The issue comment's large arc: a radius-50 disc along a radius-100 000
/// arc from 180° to 539.9999713521103°, so its ends are 0.05 apart. The
/// comment places its centre 100 km out (1e8 in the issue's millimetres),
/// where the old join (`1e-9` of the distance, 0.1 there) silently closed it
/// into a capless ring of two tori: the slit read as material and
/// `solid_volume` as 0. The control 1e5 out (100 m), where that join was
/// 1e-4, kept it open already. It builds open at both: two caps 0.05 apart, one shell, sound
/// and exactly measured, the slit between the caps empty.
#[test]
fn a_large_arc_short_of_a_turn_stays_open_far_out() {
    let (radius, disc) = (1e5, 50.0);
    let (a, b) = (PI, f64::to_radians(539.999_971_352_110_3));
    let exact = PI * disc * disc * radius * (b - a);
    for offset in [1e5, 1e8] {
        let label = format!("large arc about x = {offset}");
        let mut topo = Topology::new();
        let centre = p(offset, 0.0, 0.0);
        let start = p(offset - radius, 0.0, 0.0);
        let face = section(&mut topo, start, Y, disc, None);
        let path = arc(&mut topo, centre, radius, a, b);
        let end = topo.vertex(topo.edge(path).unwrap().end()).unwrap().point();
        let gap = (end - start).length();
        assert!((gap - 0.05).abs() < 1e-6, "{label}: gap {gap}");
        let solid = sweep_exact(&mut topo, face, &[path]).unwrap();
        assert!(
            topo.solid(solid).unwrap().inner_shells().is_empty(),
            "{label}"
        );
        assert_eq!(census(&topo, solid), (2, 1), "{label}");
        let report = crate::validate::validate_solid(&topo, solid).unwrap();
        assert!(report.is_valid(), "{label}: {report:?}");
        for deflection in [100.0, 10.0, 1.0] {
            let read = crate::measure::solid_volume(&topo, solid, deflection).unwrap();
            assert!(rel(read, exact) < 1e-9, "{label}: {read} vs {exact}");
        }
        let mass = crate::measure::mass_properties(&topo, solid).unwrap().mass;
        assert!(rel(mass, exact) < 1e-9, "{label}: mass {mass} vs {exact}");
        let mesh = crate::tessellate::tessellate_solid(&topo, solid, 5.0).unwrap();
        assert_eq!(open_mesh_edges(&mesh), 0, "{label}: watertight");
        let enclosed = mesh_volume(&mesh);
        assert!(rel(enclosed, exact) < 1e-4, "{label}: mesh {enclosed}");

        // The path leaves the start cap (y = 0) towards -y and comes back to
        // the end cap 0.05 above it: material either side, none between.
        let slit = |y: f64, z: f64| p(start.x(), y, z);
        for z in [0.0, 30.0, -45.0] {
            assert_probe(&topo, solid, slit(0.025, z), false, &label);
            assert_probe(&topo, solid, slit(-1.0, z), true, &label);
            assert_probe(&topo, solid, slit(1.0, z), true, &label);
        }
        assert_probe(&topo, solid, slit(0.025, 60.0), false, &label);
        assert_probe(&topo, solid, centre, false, &label);
    }
}

/// Lines 0.009 apart never join, at the origin or 1e7 out (10 km in the
/// issue's millimetres, where the join once reached 0.01): the path is not one chain, refused with the arena
/// unchanged. Ends a rounding apart still join there.
#[test]
fn line_ends_join_by_one_distance_wherever_they_lie() {
    for offset in [0.0, 1e7] {
        let mut topo = Topology::new();
        let o = p(offset, 0.0, 0.0);
        let face = section(&mut topo, o, X, 1.0, None);
        let path = [
            make_line_edge(&mut topo, o, p(offset + 10.0, 0.0, 0.0), 1e-7).unwrap(),
            make_line_edge(
                &mut topo,
                p(offset + 10.009, 0.0, 0.0),
                p(offset + 20.0, 0.0, 0.0),
                1e-7,
            )
            .unwrap(),
        ];
        let slots = topo.allocated_slot_count();
        let refused = sweep_exact(&mut topo, face, &path);
        assert!(
            matches!(&refused, Err(OperationsError::InvalidInput { reason })
                if reason.contains("connected chain")),
            "{offset}: {refused:?}"
        );
        assert_eq!(topo.allocated_slot_count(), slots, "{offset}");

        // Ends one rounding apart are one joint.
        let mut topo = Topology::new();
        let face = section(&mut topo, o, X, 1.0, None);
        let joint = p(offset + 10.0, 0.0, 0.0);
        let nudged = p(f64::from_bits((offset + 10.0).to_bits() + 1), 0.0, 0.0);
        let path = [
            make_line_edge(&mut topo, o, joint, 1e-7).unwrap(),
            make_line_edge(&mut topo, nudged, p(offset + 20.0, 0.0, 0.0), 1e-7).unwrap(),
        ];
        let solid = sweep_exact(&mut topo, face, &path).unwrap();
        let read = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();
        assert!(rel(read, PI * 20.0) < 1e-6, "{offset}: {read}");
    }
}

/// A ring of two half turns whose second ends `gap` short of the first's
/// start, about `(offset, 0, 0)`, its edges given second first when
/// `reversed` (the gap then falls between them, not where the chain closes).
fn two_half_turns(
    topo: &mut Topology,
    offset: f64,
    gap: f64,
    reversed: bool,
) -> (FaceId, Vec<EdgeId>) {
    let shy = gap / PATH;
    let first = arc(topo, p(offset, 0.0, 0.0), PATH, 0.0, PI);
    let second = arc(topo, p(offset, 0.0, 0.0), PATH, PI, 2.0 * PI - shy);
    let path = if reversed {
        vec![second, first]
    } else {
        vec![first, second]
    };
    let face = section(topo, p(offset + PATH, 0.0, 0.0), Y, TUBE, Some(BORE));
    (face, path)
}

/// Review of #2423: a ring of two half turns whose second stops 5e-7 short
/// of the first's start (within the join) is closed exactly where it was
/// joined. Its second half's walls ended 2.5e-8 of a turn short of their
/// closing meridians, so `solid_volume` read only the first half (1136.98
/// for the 3/1.8 tube); now Pappus at the origin and 1e8 out (100 km in
/// millimetres), the path given either way round, with the bore a cavity.
#[test]
fn a_ring_closed_a_hair_short_is_closed_exactly() {
    let tube = PI * BORE.mul_add(-BORE, TUBE * TUBE) * 2.0 * PI * PATH;
    for offset in [0.0, 1e8] {
        for reversed in [false, true] {
            let label = format!("ring 5e-7 short at {offset}, reversed {reversed}");
            let mut topo = Topology::new();
            let (face, path) = two_half_turns(&mut topo, offset, 5e-7, reversed);
            let solid = sweep_exact(&mut topo, face, &path).unwrap();
            assert_eq!(
                topo.solid(solid).unwrap().inner_shells().len(),
                1,
                "{label}"
            );
            assert_eq!(census(&topo, solid), (0, 4), "{label}");
            assert_measures(&topo, solid, tube, &label);
            let wall = PATH + f64::midpoint(TUBE, BORE);
            for turn in [0.5, 2.0, 4.0, 6.2] {
                let (s, c) = f64::sin_cos(turn);
                let at = |r: f64| p(offset + r * c, r * s, 0.0);
                assert_probe(&topo, solid, at(wall), true, &label);
                assert_probe(&topo, solid, at(PATH), false, &label);
            }
        }
    }
}

/// Review of #2423: its open neighbour, the second half 1.75e-6 short (past
/// the join, in y alone), stays open with both caps at the origin and 1e8
/// out, where the join once allowed for the rounding of x (2.4e-6 there).
#[test]
fn a_ring_left_open_past_the_join_keeps_its_caps_far_out() {
    let gap = 1.75e-6;
    let area = PI * BORE.mul_add(-BORE, TUBE * TUBE);
    for offset in [0.0, 1e8] {
        for reversed in [false, true] {
            let label = format!("ring 1.75e-6 short at {offset}, reversed {reversed}");
            let mut topo = Topology::new();
            let (face, path) = two_half_turns(&mut topo, offset, gap, reversed);
            let built = sweep_exact(&mut topo, face, &path);
            let solid = built.unwrap();
            assert!(
                topo.solid(solid).unwrap().inner_shells().is_empty(),
                "{label}"
            );
            assert_eq!(census(&topo, solid), (2, 4), "{label}");
            let exact = area * PATH * (2.0 * PI - gap / PATH);
            let report = crate::validate::validate_solid(&topo, solid).unwrap();
            assert!(report.is_valid(), "{label}: {report:?}");
            let read = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();
            assert!(rel(read, exact) < 1e-9, "{label}: {read} vs {exact}");
            let mass = crate::measure::mass_properties(&topo, solid).unwrap().mass;
            assert!(rel(mass, exact) < 1e-9, "{label}: mass {mass} vs {exact}");
        }
    }
}

/// Review of #2423: a short band of a long torus, a 1/0.5 annulus (and a
/// disc of radius 1) swept 9e-10 of a turn round a radius-1e7 arc, 0.009
/// long. Its walls were read as no band below a 1e-9 turn, so the annulus
/// read 0.00707 instead of 0.0212; 1.1e-9 read right. Both, with the arc's
/// centre at the origin, 1e8 out, and 1e7 behind the profile (the profile at
/// the origin).
#[test]
fn a_short_band_of_a_long_torus_measures_pappus() {
    let radius = 1e7;
    for turn in [9e-10, 1.1e-9] {
        for bore in [Some(0.5), None] {
            for offset in [0.0, 1e8, -radius] {
                let label = format!("{turn} of a turn, bore {bore:?}, at {offset}");
                let area = PI * bore.map_or(1.0, |b: f64| b.mul_add(-b, 1.0));
                let mut topo = Topology::new();
                let face = section(&mut topo, p(offset + radius, 0.0, 0.0), Y, 1.0, bore);
                let path = arc(&mut topo, p(offset, 0.0, 0.0), radius, 0.0, turn);
                let solid = sweep_exact(&mut topo, face, &[path]).unwrap();
                let exact = area * radius * turn;
                let read = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
                assert!(rel(read, exact) < 1e-6, "{label}: {read} vs {exact}");
                let mass = crate::measure::mass_properties(&topo, solid).unwrap().mass;
                assert!(rel(mass, exact) < 1e-6, "{label}: mass {mass} vs {exact}");
            }
        }
    }
}

/// How a ring is travelled: counter-clockwise about +Z; clockwise on a
/// circle about −Z (its angle measured from +X towards −Y); or clockwise on
/// the circle about +Z, its trims descending.
#[derive(Debug, Clone, Copy)]
enum Travel {
    Counter,
    Clockwise,
    Descending,
}

const TRAVELS: [Travel; 3] = [Travel::Counter, Travel::Clockwise, Travel::Descending];

/// An arc of radius `PATH` about `centre` from angle `a` to `b` (`a < b`,
/// along the ring the way `travel` goes round it), its start vertex moved
/// `shift[0]` back along the way it is travelled and its end vertex
/// `shift[1]` on along it, with vertex tolerance `tolerance`.
fn arc_with_ends(
    topo: &mut Topology,
    centre: Point3,
    [a, b]: [f64; 2],
    travel: Travel,
    shift: [f64; 2],
    tolerance: f64,
) -> EdgeId {
    let (normal, side, a, b) = match travel {
        Travel::Counter => (Z, Y, a, b),
        Travel::Clockwise => (-Z, -Y, a, b),
        Travel::Descending => (Z, Y, -a, -b),
    };
    let circle = Circle3D::with_axes(centre, normal, PATH, X, side).unwrap();
    let way = (b - a).signum();
    let start = circle.evaluate(a) - circle.tangent(a) * (way * shift[0]);
    let end = circle.evaluate(b) + circle.tangent(b) * (way * shift[1]);
    let start = topo.add_vertex(Vertex::new(start, tolerance));
    let end = topo.add_vertex(Vertex::new(end, tolerance));
    let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle));
    edge.set_trim(Some((a, b)));
    topo.add_edge(edge)
}

/// The tube swept along two arcs of the ring about `centre`, `[0, first_end]`
/// and `[second_start, second_end]` (angles the way `travel` goes round),
/// given in either order, with the vertices at the arcs' ends moved by
/// `shifts` as [`arc_with_ends`] moves them (tolerance 2e-7 when any is).
fn two_arcs_about(
    topo: &mut Topology,
    centre: Point3,
    angles: [f64; 3],
    reversed: bool,
    travel: Travel,
    shifts: [[f64; 2]; 2],
) -> (FaceId, Vec<EdgeId>) {
    let [first_end, second_start, second_end] = angles;
    let tolerance = if shifts == [[0.0; 2]; 2] { 1e-7 } else { 2e-7 };
    let first = arc_with_ends(topo, centre, [0.0, first_end], travel, shifts[0], tolerance);
    let second = arc_with_ends(
        topo,
        centre,
        [second_start, second_end],
        travel,
        shifts[1],
        tolerance,
    );
    let path = if reversed {
        vec![second, first]
    } else {
        vec![first, second]
    };
    let face = section(
        topo,
        centre + Vec3::new(PATH, 0.0, 0.0),
        Y,
        TUBE,
        Some(BORE),
    );
    (face, path)
}

/// The ring's two halves about `(offset, 0, 0)` with their vertices on
/// their carriers.
fn two_arcs(
    topo: &mut Topology,
    offset: f64,
    angles: [f64; 3],
    reversed: bool,
    travel: Travel,
) -> (FaceId, Vec<EdgeId>) {
    two_arcs_about(
        topo,
        p(offset, 0.0, 0.0),
        angles,
        reversed,
        travel,
        [[0.0; 2]; 2],
    )
}

/// Review of #2423 (scoped recheck): two half turns that run 5e-7 past each
/// other, within the join, are refused with the topology unchanged, never
/// shortened into a whole ring: once the closure moved the overlapping arc
/// back to the joint, the turn check saw exactly one turn and the ring was
/// built capless. The overlap at the closure (`[π, 2π + 2.5e-8]`) and at
/// the joint between the halves (`[0, π + 2.5e-8]`), each with the path
/// given either way round and travelled either way (clockwise both on a
/// circle about −Z and on one about +Z with descending trims), about the
/// origin, 1e8 out along x and 2e8 out along y (100 and 200 km in
/// millimetres). The overlap is read on the carriers, anchor and offset
/// apart: 2e8 out along y it was hidden in sixteen roundings of the
/// coordinate (7.1e-7) and the ring was built whole (the second recheck).
#[test]
fn halves_that_run_past_each_other_are_refused() {
    let past = 5e-7 / PATH;
    for centre in [p(0.0, 0.0, 0.0), p(1e8, 0.0, 0.0), p(0.0, 2e8, 0.0)] {
        for (where_, angles) in [
            ("closure", [PI, PI, 2.0 * PI + past]),
            ("joint", [PI + past, PI, 2.0 * PI]),
        ] {
            for reversed in [false, true] {
                for travel in TRAVELS {
                    let label = format!(
                        "overlap at the {where_} about {centre:?}, reversed {reversed}, \
                         {travel:?}"
                    );
                    let mut topo = Topology::new();
                    let (face, path) =
                        two_arcs_about(&mut topo, centre, angles, reversed, travel, [[0.0; 2]; 2]);
                    let slots = topo.allocated_slot_count();
                    let swept = sweep_exact(&mut topo, face, &path);
                    assert!(
                        matches!(&swept, Err(OperationsError::InvalidInput { reason })
                            if reason.contains("runs back over itself")),
                        "{label}: {swept:?}"
                    );
                    assert_eq!(topo.allocated_slot_count(), slots, "{label}");
                }
            }
        }
    }
}

/// The overlap's neighbours, every order and direction (both clockwise
/// spellings) at the origin and 1e8 out: an exact turn and halves 5e-7 and 9.9e-7 short of meeting (within
/// the join) close into the ring at Pappus with the bore a cavity, the short
/// joint at the closure or between the halves; 1.01e-6 and 1.75e-6 short
/// (past the join) stay open with both caps.
#[test]
fn halves_that_meet_or_fall_short_are_ringed_or_left_open() {
    let area = PI * BORE.mul_add(-BORE, TUBE * TUBE);
    for offset in [0.0, 1e8] {
        for gap in [0.0, 5e-7, 9.9e-7, 1.01e-6, 1.75e-6] {
            let shy = gap / PATH;
            for (where_, angles) in [
                ("closure", [PI, PI, 2.0 * PI - shy]),
                ("joint", [PI - shy, PI, 2.0 * PI]),
            ] {
                for reversed in [false, true] {
                    for travel in TRAVELS {
                        let label = format!(
                            "{gap} short at the {where_} at {offset}, reversed {reversed}, \
                             {travel:?}"
                        );
                        let mut topo = Topology::new();
                        let (face, path) = two_arcs(&mut topo, offset, angles, reversed, travel);
                        let solid = sweep_exact(&mut topo, face, &path).unwrap();
                        let report = crate::validate::validate_solid(&topo, solid).unwrap();
                        assert!(report.is_valid(), "{label}: {report:?}");
                        let closes = gap < 1e-6;
                        let cavities = topo.solid(solid).unwrap().inner_shells().len();
                        assert_eq!(cavities, usize::from(closes), "{label}");
                        let caps = if closes { 0 } else { 2 };
                        assert_eq!(census(&topo, solid), (caps, 4), "{label}");
                        let exact = if closes {
                            area * PATH * 2.0 * PI
                        } else {
                            area * PATH * (2.0 * PI - shy)
                        };
                        let read = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();
                        assert!(rel(read, exact) < 1e-9, "{label}: {read} vs {exact}");
                        let mass = crate::measure::mass_properties(&topo, solid).unwrap().mass;
                        assert!(rel(mass, exact) < 1e-9, "{label}: mass {mass} vs {exact}");
                    }
                }
            }
        }
    }
}

/// The ring of [`halves_that_run_past_each_other_are_refused`] 2e8 out along
/// y, where its closure and joint lie along y, every order and direction:
/// halves meeting in an exact turn, or 5e-7 and 9.9e-7 short at the closure
/// or between them (within the join), close into the ring at Pappus with the
/// bore a cavity; 1.75e-6 and 1e-5 short (past it) stay open with both caps,
/// measured at their own turn.
///
/// Third recheck of #2423: the halves 5e-7 short were refused in half the
/// orders as turning more than once (the joined arc's turn, read from points
/// rounded 2e8 out, is 1.5e-9 rad off, past the angular tolerance; the turn
/// count now allows that rounding, and overlaps are judged on the carriers),
/// and the open ones were valid but read by `solid_volume` at half their
/// volume in the orders whose second half's end meridian, centred on points
/// rounded 2e8 out, leaned 1.07e-9 rad off the axis's plane, past a fixed
/// angular test (its lean is now read as a length on the tube).
#[test]
fn halves_2e8_out_along_their_joints_are_ringed_or_left_open() {
    let area = PI * BORE.mul_add(-BORE, TUBE * TUBE);
    for gap in [0.0, 5e-7, 9.9e-7, 1.75e-6, 1e-5] {
        let shy = gap / PATH;
        for (where_, angles) in [
            ("closure", [PI, PI, 2.0 * PI - shy]),
            ("joint", [PI - shy, PI, 2.0 * PI]),
        ] {
            for reversed in [false, true] {
                for travel in TRAVELS {
                    let label =
                        format!("{gap} short at the {where_}, reversed {reversed}, {travel:?}");
                    let mut topo = Topology::new();
                    let (face, path) = two_arcs_about(
                        &mut topo,
                        p(0.0, 2e8, 0.0),
                        angles,
                        reversed,
                        travel,
                        [[0.0; 2]; 2],
                    );
                    let solid = sweep_exact(&mut topo, face, &path).unwrap();
                    if gap < 1e-6 {
                        assert_ring(&topo, solid, area * PATH * 2.0 * PI, &label);
                        continue;
                    }
                    let report = crate::validate::validate_solid(&topo, solid).unwrap();
                    assert!(report.is_valid(), "{label}: {report:?}");
                    assert!(
                        topo.solid(solid).unwrap().inner_shells().is_empty(),
                        "{label}"
                    );
                    assert_eq!(census(&topo, solid), (2, 4), "{label}");
                    let exact = area * PATH * (2.0 * PI - shy);
                    let read = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();
                    assert!(rel(read, exact) < 1e-9, "{label}: {read} vs {exact}");
                    let mass = crate::measure::mass_properties(&topo, solid).unwrap().mass;
                    assert!(rel(mass, exact) < 1e-9, "{label}: mass {mass} vs {exact}");
                }
            }
        }
    }
}

/// A closed ring at Pappus: valid, the bore its one cavity, four tori and no
/// caps, `solid_volume` and `mass_properties` within 1e-9 of `exact`.
fn assert_ring(topo: &Topology, solid: SolidId, exact: f64, label: &str) {
    let report = crate::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {report:?}");
    assert_eq!(
        topo.solid(solid).unwrap().inner_shells().len(),
        1,
        "{label}"
    );
    assert_eq!(census(topo, solid), (0, 4), "{label}");
    let read = crate::measure::solid_volume(topo, solid, 0.1).unwrap();
    assert!(rel(read, exact) < 1e-9, "{label}: {read} vs {exact}");
    let mass = crate::measure::mass_properties(topo, solid).unwrap().mass;
    assert!(rel(mass, exact) < 1e-9, "{label}: mass {mass} vs {exact}");
}

/// Second scoped recheck of #2423: a vertex standing off its arc within its
/// tolerance is no overlap. Each of the four vertices at the ring's two
/// joints (the halves' ends at the closure and between them), stored 1.5e-7
/// past where its arc ends, along the way the ring runs (an end on beyond
/// the joint, a start back before it), with tolerance 2e-7: the carriers
/// meet exactly, and the ring is built at Pappus, every order and direction
/// at the origin and 1e8 out. It was refused as running back over itself,
/// and before that built valid at half its volume in half the orders, the
/// arc read from its vertices but turned by its trims. The other way round, halves whose carriers run
/// 5e-7 past each other with the overlapping arc's vertex stored at the
/// joint, so the vertices meet, are refused with the topology unchanged: a
/// vertex never hides an overlap of its carrier.
#[test]
fn a_vertex_off_its_arc_neither_makes_nor_hides_an_overlap() {
    let area = PI * BORE.mul_add(-BORE, TUBE * TUBE);
    let exact = area * PATH * 2.0 * PI;
    let off = 1.5e-7;
    let past = 5e-7 / PATH;
    for centre in [p(0.0, 0.0, 0.0), p(1e8, 0.0, 0.0)] {
        // `[arc][start or end]`: the end of the first half and the start of
        // the second meet between the halves, the end of the second and the
        // start of the first at the closure.
        for (arc, end) in [(0, 1), (1, 0), (1, 1), (0, 0)] {
            for reversed in [false, true] {
                for travel in TRAVELS {
                    let label = format!(
                        "vertex {end} of arc {arc} off its carrier about {centre:?}, \
                         reversed {reversed}, {travel:?}"
                    );
                    let mut shifts = [[0.0; 2]; 2];
                    shifts[arc][end] = off;
                    let mut topo = Topology::new();
                    let (face, path) = two_arcs_about(
                        &mut topo,
                        centre,
                        [PI, PI, 2.0 * PI],
                        reversed,
                        travel,
                        shifts,
                    );
                    let solid = sweep_exact(&mut topo, face, &path).unwrap();
                    assert_ring(&topo, solid, exact, &label);
                }
            }
        }
        for (where_, angles, shifts) in [
            (
                "closure",
                [PI, PI, 2.0 * PI + past],
                [[0.0, 0.0], [0.0, -5e-7]],
            ),
            (
                "joint",
                [PI + past, PI, 2.0 * PI],
                [[0.0, -5e-7], [0.0, 0.0]],
            ),
        ] {
            for reversed in [false, true] {
                for travel in TRAVELS {
                    let label = format!(
                        "overlap at the {where_} hidden by its vertex about {centre:?}, \
                         reversed {reversed}, {travel:?}"
                    );
                    let mut topo = Topology::new();
                    let (face, path) =
                        two_arcs_about(&mut topo, centre, angles, reversed, travel, shifts);
                    let slots = topo.allocated_slot_count();
                    let swept = sweep_exact(&mut topo, face, &path);
                    assert!(
                        matches!(&swept, Err(OperationsError::InvalidInput { reason })
                            if reason.contains("runs back over itself")),
                        "{label}: {swept:?}"
                    );
                    assert_eq!(topo.allocated_slot_count(), slots, "{label}");
                }
            }
        }
    }
}

/// The ring's first half `[0, π]` and its second half `[π, 2π + δ]` cut into
/// `pieces` equal arcs, about `centre`, the path given either way round and
/// travelled as `travel` goes.
fn split_halves(
    topo: &mut Topology,
    centre: Point3,
    delta: f64,
    pieces: usize,
    reversed: bool,
    travel: Travel,
) -> (FaceId, Vec<EdgeId>) {
    let mut path = vec![arc_with_ends(
        topo,
        centre,
        [0.0, PI],
        travel,
        [0.0; 2],
        1e-7,
    )];
    let end = 2.0f64.mul_add(PI, delta);
    for k in 0..pieces {
        #[allow(clippy::cast_precision_loss)]
        let (a, b) = (
            PI + (end - PI) * k as f64 / pieces as f64,
            PI + (end - PI) * (k + 1) as f64 / pieces as f64,
        );
        path.push(arc_with_ends(topo, centre, [a, b], travel, [0.0; 2], 1e-7));
    }
    if reversed {
        path.reverse();
    }
    let face = section(
        topo,
        centre + Vec3::new(PATH, 0.0, 0.0),
        Y,
        TUBE,
        Some(BORE),
    );
    (face, path)
}

/// Fourth recheck of #2423: an open path's turns are its carriers' own and
/// take no rounding slack. Halves about `(0, 2e8, 0)` whose second runs
/// 1.75e-6 past the first's start (just past the 1.71e-6 join there, so the
/// path stays open) turn `8.75e-8` past a whole turn; cut into two or three
/// arcs, the slack the turn count allowed each arc for re-read closures
/// (1.07e-7 over three) covered that and the tube was built through itself
/// with both caps. Refused with the topology unchanged with the second half
/// whole or cut into two or three arcs, either way round, every direction,
/// also about the origin and 1e8 out along x. Halves 1.75e-6 short stay
/// open, valid and at their own turn, and 5e-7 short close into the ring,
/// in the same cuts, orders and directions 2e8 out.
#[test]
fn open_halves_that_run_past_their_start_are_refused_however_cut() {
    let area = PI * BORE.mul_add(-BORE, TUBE * TUBE);
    let past = 1.75e-6 / PATH;
    for centre in [p(0.0, 2e8, 0.0), p(0.0, 0.0, 0.0), p(1e8, 0.0, 0.0)] {
        for pieces in [1, 2, 3] {
            for reversed in [false, true] {
                for travel in TRAVELS {
                    let label = format!(
                        "{pieces} pieces about {centre:?}, reversed {reversed}, {travel:?}"
                    );
                    let mut topo = Topology::new();
                    let (face, path) =
                        split_halves(&mut topo, centre, past, pieces, reversed, travel);
                    let slots = topo.allocated_slot_count();
                    let swept = sweep_exact(&mut topo, face, &path);
                    assert!(
                        matches!(&swept, Err(OperationsError::InvalidInput { reason })
                            if reason.contains("turns more than once")
                                || reason.contains("runs back over itself")),
                        "{label}: {swept:?}"
                    );
                    assert_eq!(topo.allocated_slot_count(), slots, "{label}");
                }
            }
        }
    }
    for gap in [1.75e-6, 5e-7] {
        let shy = gap / PATH;
        for pieces in [2, 3] {
            for reversed in [false, true] {
                for travel in TRAVELS {
                    let label =
                        format!("{gap} short in {pieces} pieces, reversed {reversed}, {travel:?}");
                    let mut topo = Topology::new();
                    let (face, path) =
                        split_halves(&mut topo, p(0.0, 2e8, 0.0), -shy, pieces, reversed, travel);
                    let solid = sweep_exact(&mut topo, face, &path).unwrap();
                    let report = crate::validate::validate_solid(&topo, solid).unwrap();
                    assert!(report.is_valid(), "{label}: {report:?}");
                    let closes = gap < 1e-6;
                    let cavities = topo.solid(solid).unwrap().inner_shells().len();
                    assert_eq!(cavities, usize::from(closes), "{label}");
                    let caps = census(&topo, solid).0;
                    assert_eq!(caps, if closes { 0 } else { 2 }, "{label}");
                    let exact = area * PATH * if closes { 2.0 * PI } else { 2.0 * PI - shy };
                    let mass = crate::measure::mass_properties(&topo, solid).unwrap().mass;
                    assert!(rel(mass, exact) < 1e-9, "{label}: mass {mass} vs {exact}");
                    let read = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();
                    assert!(rel(read, exact) < 1e-9, "{label}: {read} vs {exact}");
                }
            }
        }
    }
}
