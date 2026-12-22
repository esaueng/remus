//! A cone swept through less than a turn: its wall comes to the apex along one
//! ruling and leaves it along another. The apex has no angle of its own, and
//! the one its projection answers once counted among the angles the wall
//! covers, so the wall seemed to reach round to the cone's own first ruling.
//!
//! Oracle: whether a point lies in the sector is read from its height, its
//! distance from the axis and its longitude.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_4, TAU};

use remus_math::curves::Circle3D;
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// The cone of radius 1 and height 1 about `z`, its base at `z = 0`, over
/// `sweep` from longitude `from`, its rim cut into `arcs`. The cone's own
/// first angle lies at longitude `frame`. Its wall comes with it.
pub fn pointed_sector(from: f64, sweep: f64, arcs: u32, frame: f64) -> (Topology, SolidId, FaceId) {
    let mut topo = Topology::new();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let circle = Circle3D::new(origin, up, 1.0).unwrap();
    let at = |longitude: f64| Point3::new(longitude.cos(), longitude.sin(), 0.0);
    let apex = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 1.0), 1e-7));
    let foot = topo.add_vertex(Vertex::new(origin, 1e-7));
    let step = sweep / f64::from(arcs);
    let rim: Vec<_> = (0..=arcs)
        .map(|i| topo.add_vertex(Vertex::new(at(f64::from(i).mul_add(step, from)), 1e-7)))
        .collect();
    let mut wall = Vec::new();
    for (i, ends) in (0..arcs).zip(rim.windows(2)) {
        let mut arc = Edge::new(ends[0], ends[1], EdgeCurve::Circle(circle.clone()));
        let start = circle.project(at(f64::from(i).mul_add(step, from)));
        arc.set_trim(Some((start, start + step)));
        wall.push(topo.add_edge(arc));
    }
    let base = wall.clone();
    let mut line = |a, b| topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
    let (first, last) = (rim[0], rim[rim.len() - 1]);
    let (rising, falling) = (line(last, apex), line(apex, first));
    let (outward, inward, height) = (line(foot, first), line(last, foot), line(foot, apex));
    wall.extend([rising, falling]);
    let reference = at(frame) - origin;
    let cone = ConicalSurface::with_ref_dir(Point3::new(0.0, 0.0, 1.0), -up, FRAC_PI_4, reference);
    let side = |longitude: f64, outward: f64| FaceSurface::Plane {
        normal: Vec3::new(-longitude.sin(), longitude.cos(), 0.0) * outward,
        d: 0.0,
    };
    let base_uses = std::iter::once((inward, false))
        .chain(base.iter().rev().map(|&arc| (arc, false)))
        .chain([(outward, false)]);
    let faces = [
        (
            FaceSurface::Cone(cone.unwrap()),
            wall.iter().map(|&edge| (edge, true)).collect::<Vec<_>>(),
        ),
        (
            FaceSurface::Plane {
                normal: -up,
                d: 0.0,
            },
            base_uses.collect(),
        ),
        (
            side(from, -1.0),
            vec![(outward, true), (falling, false), (height, false)],
        ),
        (
            side(from + sweep, 1.0),
            vec![(height, true), (rising, false), (inward, true)],
        ),
    ]
    .map(|(surface, uses)| {
        let uses = uses
            .into_iter()
            .map(|(edge, on)| OrientedEdge::new(edge, on));
        let wire = topo.add_wire(Wire::new(uses.collect(), true).unwrap());
        topo.add_face(Face::new(wire, Vec::new(), surface))
    });
    let shell = topo.add_shell(Shell::new(faces.to_vec()).unwrap());
    let solid = topo.add_solid(Solid::new(shell, Vec::new()));
    (topo, solid, faces[0])
}

/// The sweeps, first rulings and frames the tests of this layout run over.
pub fn layouts() -> impl Iterator<Item = (f64, f64, u32, f64)> {
    let sweeps = [(0.4, 1), (1.2, 1), (1.5, 2), (2.6, 2), (4.4, 3), (5.9, 4)];
    sweeps.into_iter().flat_map(|(sweep, arcs)| {
        (0..5).flat_map(move |turn| {
            (0..7).map(move |frame| {
                let from = f64::from(turn).mul_add(TAU / 5.0, 0.3);
                (from, sweep, arcs, f64::from(frame) * TAU / 7.0)
            })
        })
    })
}

#[test]
fn a_pointed_sector_holds_what_its_closed_form_does() {
    for (from, sweep, arcs, frame) in layouts() {
        let (topo, solid, _) = pointed_sector(from, sweep, arcs, frame);
        for i in 0..48 {
            for (radius, height) in [(0.3, 0.55), (0.62, 0.21), (0.8, 0.35), (0.12, 0.79)] {
                let along = TAU * (f64::from(i) + 0.37) / 48.0;
                // Clear of the two sides.
                if [0.0, sweep, TAU]
                    .iter()
                    .any(|side| (along - side).abs() < 0.05)
                {
                    continue;
                }
                let longitude = from + along;
                let p = Point3::new(radius * longitude.cos(), radius * longitude.sin(), height);
                let votes = super::ray_cast_inside_votes(&topo, solid, p).unwrap();
                let inside = along < sweep && radius < 1.0 - height;
                assert_eq!(
                    votes >= 2,
                    inside,
                    "{sweep} from {from} in {arcs}, frame {frame}: {votes} votes at {along}, \
                     {radius} out and {height} up"
                );
            }
        }
    }
}
