//! Every edge of a regular polyhedron rounded, the polyhedron cut from boxes
//! 10 000 mm wide (conformance `fillet-every-edge-of-a-convex-polyhedron`).
//! The boxes' rounding leaves each corner's arcs up to 4e-13 mm off its ball.
//! The corners were then read from sampled chords, 2e-5 of each, and the
//! octahedron's volume was off by 1.07e-3 mm^3, past the 1e-7 it is held to.
#![allow(clippy::unwrap_used)]

use std::f64::consts::PI;

use remus_math::frame::Frame3;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_edges;
use remus_topology::solid::SolidId;

const BOX: f64 = 10_000.0;

/// A regular polyhedron: its faces' outward normals, its edge length at an
/// inradius of one, its edge count, and the angle its surface turns by at
/// each edge.
struct Regular {
    normals: Vec<Vec3>,
    edge: f64,
    edges: f64,
    turn: f64,
}

impl Regular {
    fn octahedron() -> Self {
        let signs = [-1.0, 1.0];
        let normals = signs
            .iter()
            .flat_map(|&x| signs.iter().map(move |&y| (x, y)))
            .flat_map(|(x, y)| signs.iter().map(move |&z| Vec3::new(x, y, z)))
            .collect();
        Self {
            normals,
            edge: 6.0_f64.sqrt(),
            edges: 12.0,
            turn: (1.0_f64 / 3.0).acos(),
        }
    }

    fn tetrahedron() -> Self {
        Self {
            normals: vec![
                Vec3::new(1.0, 1.0, 1.0),
                Vec3::new(1.0, -1.0, -1.0),
                Vec3::new(-1.0, 1.0, -1.0),
                Vec3::new(-1.0, -1.0, 1.0),
            ],
            edge: 24.0_f64.sqrt(),
            edges: 6.0,
            turn: (-1.0_f64 / 3.0).acos(),
        }
    }

    fn build(&self, topo: &mut Topology, inradius: f64, placement: &Mat4) -> SolidId {
        self.normals
            .iter()
            .map(|normal| {
                let normal = normal.normalize().unwrap();
                let frame = Frame3::from_normal(Point3::new(0.0, 0.0, 0.0), -normal).unwrap();
                let corner = normal * inradius - (frame.x + frame.y) * (0.5 * BOX);
                let row = |axis: usize| {
                    [
                        frame.x.0[axis],
                        frame.y.0[axis],
                        frame.z.0[axis],
                        corner.0[axis],
                    ]
                };
                let place = Mat4([row(0), row(1), row(2), [0.0, 0.0, 0.0, 1.0]]);
                let half_space = make_box(topo, BOX, BOX, BOX).unwrap();
                transform_solid(topo, half_space, &(*placement * place)).unwrap();
                half_space
            })
            .collect::<Vec<_>>()
            .into_iter()
            .reduce(|body, half_space| {
                boolean(topo, BooleanOp::Intersect, body, half_space).unwrap()
            })
            .unwrap()
    }

    /// The Steiner formula for the ball of `radius` rolled round the
    /// polyhedron shrunk by `radius`.
    fn rounded_volume(&self, inradius: f64, radius: f64) -> f64 {
        let core = inradius - radius;
        let faces = self.normals.len() as f64;
        let corners = 3.0_f64.sqrt() / 4.0 * self.edge.powi(2) * faces;
        let area = corners * core * core;
        area * core / 3.0
            + area * radius
            + self.edges * self.edge * core * self.turn * radius * radius / 2.0
            + 4.0 / 3.0 * PI * radius.powi(3)
    }
}

#[test]
fn a_rounded_polyhedron_cut_from_large_boxes_has_its_closed_form_volume() {
    for shape in [Regular::octahedron(), Regular::tetrahedron()] {
        for (inradius, radius) in [(6.449_319_7, 2.590_976_786_691_686_4), (4.0, 0.5)] {
            for placement in [
                Mat4::identity(),
                Mat4::rotation_x(0.37) * Mat4::rotation_z(0.23),
                Mat4::translation(40.0, -25.0, 60.0) * Mat4::rotation_y(1.1),
            ] {
                let mut topo = Topology::new();
                let body = shape.build(&mut topo, inradius, &placement);
                let edges = solid_edges(&topo, body).unwrap();
                let solid = fillet_cascade(&mut topo, body, &edges, radius)
                    .unwrap()
                    .solid;
                assert!(validate_solid(&topo, solid).unwrap().is_valid());
                let want = shape.rounded_volume(inradius, radius);
                let label = format!("{} faces, radius {radius}", shape.normals.len());
                for got in [
                    mass_properties(&topo, solid).unwrap().mass,
                    solid_volume(&topo, solid, 0.01).unwrap(),
                ] {
                    assert!(
                        (got - want).abs() < 1e-10 * want,
                        "{label}: {got}, expected {want}, off {:e}",
                        (got - want) / want
                    );
                }
            }
        }
    }
}
