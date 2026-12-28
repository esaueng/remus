//! A torus patch stored clockwise keeps its own mesh through STEP.
#![allow(clippy::unwrap_used)]

use remus_math::curves::Circle3D;
use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::sew::make_sheet_body;
use remus_operations::tessellate::tessellate_sheet;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::ShellId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// The patch `u` in `0.4..1.4`, `v` in `0.3..1.2` of a torus of radii 3 and 1
/// between four exact arcs.
fn patch(clockwise: bool, reversed: bool) -> (Topology, ShellId) {
    let torus = ToroidalSurface::with_axis(ORIGIN, 3.0, 1.0, Z).unwrap();
    let mut topo = Topology::new();
    let ((u0, u1), (v0, v1)) = ((0.4, 1.4), (0.3, 1.2));
    let corners = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]
        .map(|(u, v)| topo.add_vertex(Vertex::new(torus.evaluate(u, v), 1e-7)));
    let out = |u: f64| torus.x_axis() * u.cos() + torus.y_axis() * u.sin();
    let parallel = |v: f64| {
        let center = ORIGIN + Z * v.sin();
        Circle3D::with_axes(center, Z, 3.0 + v.cos(), torus.x_axis(), torus.y_axis()).unwrap()
    };
    let meridian = |u: f64| {
        let d = out(u);
        Circle3D::with_axes(ORIGIN + d * 3.0, d.cross(Z), 1.0, d, Z).unwrap()
    };
    let mut uses: Vec<OrientedEdge> = [
        (0, 1, parallel(v0), (u0, u1), true),
        (1, 2, meridian(u1), (v0, v1), true),
        (3, 2, parallel(v1), (u0, u1), false),
        (0, 3, meridian(u0), (v0, v1), false),
    ]
    .into_iter()
    .map(|(a, b, circle, trim, forward)| {
        let mut edge = Edge::new(corners[a], corners[b], EdgeCurve::Circle(circle));
        edge.set_trim(Some(trim));
        OrientedEdge::new(topo.add_edge(edge), forward)
    })
    .collect();
    if clockwise {
        uses.reverse();
        uses = uses
            .iter()
            .map(|u| OrientedEdge::new(u.edge(), !u.is_forward()))
            .collect();
    }
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let mut face = Face::new(wire, vec![], FaceSurface::Torus(torus));
    face.set_reversed(reversed);
    let face = topo.add_face(face);
    let sheet = make_sheet_body(&mut topo, &[face]).unwrap();
    (topo, sheet)
}

/// Review of #3004: stored clockwise, the patch became the rest of the torus,
/// 114.96 for 3.34, before and after the file.
#[test]
fn a_torus_patch_meshes_as_itself_either_way_round_after_step() {
    let area = 3.0_f64.mul_add(0.9, 1.2_f64.sin() - 0.3_f64.sin());
    for (clockwise, reversed) in [(false, false), (false, true), (true, false), (true, true)] {
        let (topo, sheet) = patch(clockwise, reversed);
        let step = remus_io::step::write_step_sheets(&topo, &[sheet]).unwrap();
        let mut read = Topology::new();
        let back = remus_io::step::read_step_bodies(&step, &mut read).unwrap();
        for (topo, sheet) in [(&topo, sheet), (&read, back.sheets()[0])] {
            for deflection in [0.1, 0.03, 0.005] {
                let mesh = tessellate_sheet(topo, sheet, deflection).unwrap();
                let covered: f64 = mesh
                    .indices
                    .chunks_exact(3)
                    .map(|t| {
                        let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize]);
                        0.5 * (b - a).cross(c - a).length()
                    })
                    .sum();
                assert!(
                    (covered - area).abs() < 3.0 * deflection,
                    "{covered} for {area}: {clockwise}, {reversed}, {deflection}"
                );
            }
        }
    }
}
