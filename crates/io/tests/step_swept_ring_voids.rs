//! A tube swept round a whole circle keeps its bore as a cavity, so STEP
//! writes it as `BREP_WITH_VOIDS` and reads back the same hollow ring
//! (#2033). Its bore walls were filed in the outer shell, which STEP wrote
//! as a `MANIFOLD_SOLID_BREP` with no void.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::f64::consts::PI;

use remus_io::step::reader::read_step;
use remus_io::step::writer::write_step;
use remus_math::curves::Circle3D;
use remus_math::vec::{Point3, Vec3};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::exact_sweep::sweep_exact;
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_circle_edge;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// A radius-3 disc bored 1.8 at (20, 0, 0) square to +Y, swept round the
/// radius-20 circle about +Z, or round `degrees` of it.
fn tube(topo: &mut Topology, degrees: Option<f64>) -> SolidId {
    let at = Point3::new(20.0, 0.0, 0.0);
    let outer = make_circle_edge(topo, at, Y, 3.0, 1e-7).unwrap();
    let inner = make_circle_edge(topo, at, Y, 1.8, 1e-7).unwrap();
    let outer = topo.add_wire(Wire::new(vec![OrientedEdge::new(outer, true)], true).unwrap());
    let inner = topo.add_wire(Wire::new(vec![OrientedEdge::new(inner, false)], true).unwrap());
    let face = topo.add_face(Face::new(
        outer,
        vec![inner],
        FaceSurface::Plane { normal: Y, d: 0.0 },
    ));
    let path = match degrees {
        None => make_circle_edge(topo, Point3::new(0.0, 0.0, 0.0), Z, 20.0, 1e-7).unwrap(),
        Some(degrees) => {
            let circle = Circle3D::with_axes(
                Point3::new(0.0, 0.0, 0.0),
                Z,
                20.0,
                Vec3::new(1.0, 0.0, 0.0),
                Y,
            )
            .unwrap();
            let turn = degrees.to_radians();
            let a = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
            let b = topo.add_vertex(Vertex::new(circle.evaluate(turn), 1e-7));
            let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle));
            edge.set_trim(Some((0.0, turn)));
            topo.add_edge(edge)
        }
    };
    sweep_exact(topo, face, &[path]).unwrap()
}

fn assert_hollow_ring(topo: &Topology, solid: SolidId, exact: f64, voids: usize, label: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {report:?}");
    assert_eq!(
        topo.solid(solid).unwrap().inner_shells().len(),
        voids,
        "{label}"
    );
    let read = solid_volume(topo, solid, 0.1).unwrap();
    assert!(
        (read - exact).abs() / exact < 1e-9,
        "{label}: {read} vs {exact}"
    );
    let mass = mass_properties(topo, solid).unwrap().mass;
    assert!(
        (mass - exact).abs() / exact < 1e-9,
        "{label}: {mass} vs {exact}"
    );
    // Material in the wall, a void in the bore, nothing in the ring's hole,
    // half way round the 270° arc and the ring alike.
    let (s, c) = 135.0_f64.to_radians().sin_cos();
    let at = |r: f64| Point3::new(r * c, r * s, 0.0);
    for (at, expected) in [
        (at(22.4), PointClassification::Inside),
        (at(17.6), PointClassification::Inside),
        (at(20.0), PointClassification::Outside),
        (at(24.0), PointClassification::Outside),
        (Point3::new(0.0, 0.0, 0.0), PointClassification::Outside),
    ] {
        assert_eq!(
            classify_point(topo, solid, at, 0.01, 1e-9).unwrap(),
            expected,
            "{label}: {at:?}"
        );
    }
}

#[test]
fn a_swept_tube_ring_round_trips_as_brep_with_voids() {
    let exact = PI * 1.8f64.mul_add(-1.8, 9.0) * 2.0 * PI * 20.0;
    assert!((exact - 2_273.956_854).abs() < 1e-6);
    let mut source = Topology::new();
    let ring = tube(&mut source, None);
    assert_hollow_ring(&source, ring, exact, 1, "source");

    let written = write_step(&source, &[ring]).unwrap();
    assert_eq!(written.matches("BREP_WITH_VOIDS").count(), 1, "{written}");
    assert!(!written.contains("MANIFOLD_SOLID_BREP"), "{written}");
    assert_eq!(written.matches("ORIENTED_CLOSED_SHELL").count(), 1);

    let mut read = Topology::new();
    let solids = read_step(&written, &mut read).unwrap();
    assert_eq!(solids.len(), 1);
    assert_hollow_ring(&read, solids[0], exact, 1, "read back");
}

/// A tube swept round 270° has caps joining its walls: one shell, no void,
/// written as a plain `MANIFOLD_SOLID_BREP` and read back at its volume.
#[test]
fn a_swept_tube_arc_round_trips_as_one_shell() {
    let exact = PI * 1.8f64.mul_add(-1.8, 9.0) * 20.0 * 270.0_f64.to_radians();
    let mut source = Topology::new();
    let arc = tube(&mut source, Some(270.0));
    assert_hollow_ring(&source, arc, exact, 0, "source");
    let written = write_step(&source, &[arc]).unwrap();
    assert!(!written.contains("BREP_WITH_VOIDS"));
    let mut read = Topology::new();
    let solids = read_step(&written, &mut read).unwrap();
    assert_eq!(solids.len(), 1);
    assert_hollow_ring(&read, solids[0], exact, 0, "read back");
}
