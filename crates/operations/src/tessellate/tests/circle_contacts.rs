//! The boundary plan's circle contact refinement against circles that run
//! alongside each other (#2423 recheck).
//!
//! A sample of a circle in a parallel plane more than the linear tolerance
//! away is left out of another circle's chain only when it lies off that
//! circle past every tolerance stated there; a vertex pinned onto the other
//! circle within its own tolerance is a contact and joins it. The decision
//! is read per candidate from the few circles it was sampled on, so its work
//! is linear in the samples however many arcs a circle is split into (the
//! pair search it replaced compared every arc of one circle with every
//! other: 8M, 32M and 128M comparisons for 4000, 8000 and 16000 arcs).

#![allow(clippy::unwrap_used, clippy::print_stdout)]

use std::f64::consts::TAU;

use remus_math::curves::Circle3D;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use remus_topology::{BodyClass, Topology};

use crate::tessellate::{TriangleMesh, tessellate_sheet};

/// A placement: an origin and an orthonormal frame.
#[derive(Clone, Copy)]
struct Place {
    origin: Point3,
    axes: [Vec3; 3],
}

impl Place {
    fn at(&self, x: f64, y: f64, z: f64) -> Point3 {
        self.origin + self.axes[0] * x + self.axes[1] * y + self.axes[2] * z
    }
    fn dir(&self, x: f64, y: f64, z: f64) -> Vec3 {
        self.axes[0] * x + self.axes[1] * y + self.axes[2] * z
    }
}

fn places() -> Vec<(&'static str, Place)> {
    let n = Vec3::new(1.0, 2.0, 3.0).normalize().unwrap();
    let u = Vec3::new(0.0, 3.0, -2.0).normalize().unwrap();
    let rotated = [u, n.cross(u), n];
    let plain = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    vec![
        (
            "plain",
            Place {
                origin: Point3::new(0.0, 0.0, 0.0),
                axes: plain,
            },
        ),
        (
            "rotated",
            Place {
                origin: Point3::new(0.0, 0.0, 0.0),
                axes: rotated,
            },
        ),
        (
            "translated",
            Place {
                origin: Point3::new(1e3, -2e3, 5e2),
                axes: plain,
            },
        ),
        (
            "rotated and translated",
            Place {
                origin: Point3::new(1e3, -2e3, 5e2),
                axes: rotated,
            },
        ),
    ]
}

/// A planar disc bounded by `pieces` equal arcs of one circle, whose first
/// vertex is `seam` (at `tolerance`; on the circle unless given off it).
fn disc(
    topo: &mut Topology,
    circle: &Circle3D,
    seam: Option<(Point3, f64)>,
    pieces: usize,
) -> FaceId {
    let (seam_point, seam_tolerance) = seam.unwrap_or_else(|| (circle.evaluate(0.0), 1e-7));
    let mut vertices = vec![topo.add_vertex(Vertex::new(seam_point, seam_tolerance))];
    for k in 1..pieces {
        #[allow(clippy::cast_precision_loss)]
        let t = TAU * k as f64 / pieces as f64;
        vertices.push(topo.add_vertex(Vertex::new(circle.evaluate(t), 1e-7)));
    }
    let mut uses = Vec::with_capacity(pieces);
    for k in 0..pieces {
        #[allow(clippy::cast_precision_loss)]
        let (a, b) = (
            TAU * k as f64 / pieces as f64,
            TAU * (k + 1) as f64 / pieces as f64,
        );
        let mut edge = Edge::new(
            vertices[k],
            vertices[(k + 1) % pieces],
            EdgeCurve::Circle(circle.clone()),
        );
        edge.set_trim(Some((a, b)));
        uses.push(OrientedEdge::new(topo.add_edge(edge), true));
    }
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let normal = circle.normal();
    topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal,
            d: crate::dot_normal_point(normal, circle.center()),
        },
    ))
}

fn sheet(topo: &mut Topology, faces: Vec<FaceId>, deflection: f64) -> TriangleMesh {
    let shell = topo.add_shell(remus_topology::shell::Shell::new(faces).unwrap());
    topo.set_shell_body_class(shell, BodyClass::Sheet).unwrap();
    tessellate_sheet(topo, shell, deflection).unwrap()
}

/// The mesh vertex at exactly `point`.
fn vertex_at(mesh: &TriangleMesh, point: Point3) -> u32 {
    let found = mesh
        .positions
        .iter()
        .position(|p| (*p - point).length() == 0.0)
        .unwrap();
    u32::try_from(found).unwrap()
}

/// Triangles using `gid`, by the disc (nearer centre) their centroid lies in.
fn uses_by_disc(mesh: &TriangleMesh, gid: u32, centres: [Point3; 2]) -> [usize; 2] {
    let mut count = [0; 2];
    for t in mesh.indices.chunks(3) {
        if !t.contains(&gid) {
            continue;
        }
        let c = t
            .iter()
            .map(|&i| mesh.positions[i as usize])
            .fold(Vec3::new(0.0, 0.0, 0.0), |s, p| {
                s + (p - Point3::new(0.0, 0.0, 0.0)) * (1.0 / 3.0)
            });
        let c = Point3::new(0.0, 0.0, 0.0) + c;
        let near = usize::from((c - centres[1]).length() < (c - centres[0]).length());
        count[near] += 1;
    }
    count
}

/// Two unit discs side by side, the second's plane 3e-7 above the first's
/// (or level with it), touching at `p = (cos 0.373, sin 0.373, 0)`: the
/// second's seam vertex is pinned to `p` on the first circle, with
/// tolerance 1e-6 (it lies 3e-7 off its own circle). The first circle's
/// chain takes that vertex as a contact, so both discs' meshes use it
/// (main did; #2423 before this recheck left it in the second's only,
/// having dropped every sample of an equal circle in a parallel plane).
/// Plain, rotated and translated; the level pair is the control.
#[test]
fn a_vertex_pinned_onto_a_parallel_circle_is_a_contact() {
    for (name, place) in places() {
        for lift in [3e-7, 0.0] {
            let label = format!("{name}, lift {lift}");
            let mut topo = Topology::new();
            let normal = place.dir(0.0, 0.0, 1.0);
            let p = place.at(0.373_f64.cos(), 0.373_f64.sin(), 0.0);
            let first = Circle3D::new(place.at(0.0, 0.0, 0.0), normal, 1.0).unwrap();
            let centre = place.at(2.0 * 0.373_f64.cos(), 2.0 * 0.373_f64.sin(), lift);
            let second = Circle3D::new_with_ref(centre, normal, 1.0, p - centre).unwrap();
            let a = disc(&mut topo, &first, None, 1);
            let b = disc(&mut topo, &second, Some((p, 1e-6)), 1);
            let mesh = sheet(&mut topo, vec![a, b], 0.05);
            let uses = uses_by_disc(
                &mesh,
                vertex_at(&mesh, p),
                [first.center(), second.center()],
            );
            assert!(uses[0] > 0 && uses[1] > 0, "{label}: {uses:?}");
        }
    }
}

/// Every triangle of a sheet of discs lies in one disc's plane: no sample
/// of one rim was stitched into the other's chain.
fn levels_kept(mesh: &TriangleMesh, place: &Place, lift: f64) -> bool {
    let normal = place.dir(0.0, 0.0, 1.0);
    mesh.indices.chunks(3).all(|t| {
        let heights: Vec<f64> = t
            .iter()
            .map(|&i| (mesh.positions[i as usize] - place.origin).dot(normal))
            .collect();
        heights.iter().all(|h| h.abs() < lift / 4.0)
            || heights.iter().all(|h| (h - lift).abs() < lift / 4.0)
    })
}

/// Two radius-100 discs, one 2e-7 above the other on the same axis, their
/// rims each split into 2000, 4000 and 8000 equal arcs: no triangle mixes
/// the two levels, and the candidates read against their owner circles stay
/// linear in the mesh's vertices (one circle split into 4000 to 16000 arcs
/// alone is read with the same bound).
#[test]
fn split_rims_are_read_in_linear_work() {
    let place = places()[3].1;
    let normal = place.dir(0.0, 0.0, 1.0);
    for pieces in [2000, 4000, 8000] {
        let mut topo = Topology::new();
        let low = Circle3D::new(place.at(0.0, 0.0, 0.0), normal, 100.0).unwrap();
        let high = Circle3D::new(place.at(0.0, 0.0, 2e-7), normal, 100.0).unwrap();
        let a = disc(&mut topo, &low, None, pieces);
        let b = disc(&mut topo, &high, None, pieces);
        crate::tessellate::solid::OWNER_READS.with(|reads| reads.set(0));
        let mesh = sheet(&mut topo, vec![a, b], 0.05);
        let reads = crate::tessellate::solid::OWNER_READS.with(std::cell::Cell::get);
        println!(
            "{pieces} arcs a rim: {reads} owner reads, {} vertices",
            mesh.positions.len()
        );
        assert!(
            levels_kept(&mesh, &place, 2e-7),
            "{pieces} arcs: levels mixed"
        );
        assert!(
            reads <= 4 * mesh.positions.len(),
            "{pieces} arcs: {reads} reads"
        );
    }
    for pieces in [4000, 16000] {
        let mut topo = Topology::new();
        let circle = Circle3D::new(place.at(0.0, 0.0, 0.0), normal, 100.0).unwrap();
        let face = disc(&mut topo, &circle, None, pieces);
        crate::tessellate::solid::OWNER_READS.with(|reads| reads.set(0));
        let mesh = sheet(&mut topo, vec![face], 0.05);
        let reads = crate::tessellate::solid::OWNER_READS.with(std::cell::Cell::get);
        println!(
            "{pieces} arcs alone: {reads} owner reads, {} vertices",
            mesh.positions.len()
        );
        assert!(
            reads <= 4 * mesh.positions.len(),
            "{pieces} arcs alone: {reads} reads"
        );
    }
}
