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

/// Triangles using `gid`, by the disc plane (nearest of `heights` along the
/// place's third axis) their centroid lies nearest.
fn uses_by_level<const N: usize>(
    mesh: &TriangleMesh,
    gid: u32,
    place: &Place,
    heights: [f64; N],
) -> [usize; N] {
    let normal = place.dir(0.0, 0.0, 1.0);
    let mut count = [0; N];
    for t in mesh.indices.chunks(3) {
        if !t.contains(&gid) {
            continue;
        }
        let height = t
            .iter()
            .map(|&i| (mesh.positions[i as usize] - place.origin).dot(normal) / 3.0)
            .sum::<f64>();
        let level = (0..N)
            .min_by(|&i, &j| {
                (height - heights[i])
                    .abs()
                    .total_cmp(&(height - heights[j]).abs())
            })
            .unwrap();
        count[level] += 1;
    }
    count
}

/// A unit disc at the origin and two discs in parallel planes whose seams
/// share the point `q`, 2e-7 above `p = (cos 0.373, sin 0.373, 0)` on the
/// first circle: a radius-2 disc 3e-7 up, its seam vertex pinned to `q`
/// within 1e-6, and a radius-3 disc 2e-7 up through `q`, its seam vertex
/// there stated to 1e-7. The first owner's tolerance reaches the unit circle,
/// so `q` is a contact and the unit disc's mesh uses it, in either order of
/// the faces (the stricter owner dropped it from all three of its triangles).
/// With the radius-2 seam stated to 1e-7 too, no owner reaches the unit
/// circle and `q` stays off its chain: the rims are distinct. Plain, rotated
/// and translated.
#[test]
fn one_owner_reaching_the_circle_keeps_a_contact() {
    for (name, place) in places() {
        for (reach, contact) in [(1e-6, true), (1e-7, false)] {
            for order in ["target first", "target last"] {
                let label = format!("{name}, seam {reach}, {order}");
                let mut topo = Topology::new();
                let normal = place.dir(0.0, 0.0, 1.0);
                let (c, s) = (0.373_f64.cos(), 0.373_f64.sin());
                let q = place.at(c, s, 2e-7);
                let target = Circle3D::new(place.at(0.0, 0.0, 0.0), normal, 1.0).unwrap();
                let two_centre = place.at(3.0 * c, 3.0 * s, 3e-7);
                let two = Circle3D::new_with_ref(two_centre, normal, 2.0, place.dir(-c, -s, 0.0))
                    .unwrap();
                let three_centre = place.at(4.0 * c, 4.0 * s, 2e-7);
                let three =
                    Circle3D::new_with_ref(three_centre, normal, 3.0, place.dir(-c, -s, 0.0))
                        .unwrap();
                let a = disc(&mut topo, &target, None, 1);
                let b = disc(&mut topo, &two, Some((q, reach)), 1);
                let d = disc(&mut topo, &three, Some((q, 1e-7)), 1);
                let faces = if order == "target first" {
                    vec![a, b, d]
                } else {
                    vec![d, b, a]
                };
                let mesh = sheet(&mut topo, faces, 0.05);
                let uses = uses_by_level(&mesh, vertex_at(&mesh, q), &place, [0.0, 3e-7, 2e-7]);
                assert!(uses[1] > 0 && uses[2] > 0, "{label}: {uses:?}");
                assert_eq!(uses[0] > 0, contact, "{label}: {uses:?}");
            }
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
/// alone is read with the same bound), as do the reads of the tolerances
/// stated at each sample.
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
        crate::tessellate::solid::SCAN_VISITS.with(|visits| visits.set(0));
        crate::tessellate::solid::STATED_READS.with(|reads| reads.set(0));
        let mesh = sheet(&mut topo, vec![a, b], 0.05);
        let reads = crate::tessellate::solid::OWNER_READS.with(std::cell::Cell::get);
        let visits = crate::tessellate::solid::SCAN_VISITS.with(std::cell::Cell::get);
        let stated = crate::tessellate::solid::STATED_READS.with(std::cell::Cell::get);
        println!(
            "{pieces} arcs a rim: {reads} owner reads, {stated} stated reads, {visits} scanned candidates, {} vertices",
            mesh.positions.len()
        );
        assert!(
            levels_kept(&mesh, &place, 2e-7),
            "{pieces} arcs: levels mixed"
        );
        assert!(
            reads <= 4 * mesh.positions.len() && stated <= 4 * mesh.positions.len(),
            "{pieces} arcs: {reads} reads, {stated} stated"
        );
    }
    for pieces in [4000, 16000] {
        let mut topo = Topology::new();
        let circle = Circle3D::new(place.at(0.0, 0.0, 0.0), normal, 100.0).unwrap();
        let face = disc(&mut topo, &circle, None, pieces);
        crate::tessellate::solid::OWNER_READS.with(|reads| reads.set(0));
        crate::tessellate::solid::SCAN_VISITS.with(|visits| visits.set(0));
        crate::tessellate::solid::STATED_READS.with(|reads| reads.set(0));
        let mesh = sheet(&mut topo, vec![face], 0.05);
        let reads = crate::tessellate::solid::OWNER_READS.with(std::cell::Cell::get);
        let visits = crate::tessellate::solid::SCAN_VISITS.with(std::cell::Cell::get);
        let stated = crate::tessellate::solid::STATED_READS.with(std::cell::Cell::get);
        println!(
            "{pieces} arcs alone: {reads} owner reads, {stated} stated reads, {visits} scanned candidates, {} vertices",
            mesh.positions.len()
        );
        assert!(
            reads <= 4 * mesh.positions.len() && stated <= 4 * mesh.positions.len(),
            "{pieces} arcs alone: {reads} reads, {stated} stated"
        );
    }
}

/// `n` discs in the plane 2e-7 above `p = (cos 0.373, sin 0.373, 0)`, radii
/// 2 to 2 + n/100 and tangent there outward, all with their seam vertex at
/// `q`, 2e-7 above `p`; and `n` discs in the plane of `p`, radii 1 to
/// 1 + n/100 and tangent there inward, whose circles each pass 2e-7 from
/// `q`. With one owner's seam stated to 1e-6 (the first, middle or last
/// disc) `q` is a contact of every inner circle, in either order of the
/// faces; with every seam at 1e-7 it is apart from all of them. The owner
/// circles are read once for the tolerances stated at each sample, and a
/// query reads them only past those tolerances, until one runs alongside:
/// the queries read at most `n` owners all told (they read all `n` each,
/// `n²`, before), and the stated reads stay linear in the samples.
#[test]
fn a_seam_shared_by_many_circles_is_read_once_per_query() {
    for (name, place) in places() {
        for n in [16_usize, 64] {
            #[allow(clippy::cast_precision_loss)]
            let count = n as f64;
            for reach in [None, Some(0), Some(n / 2), Some(n - 1)] {
                for order in ["targets first", "targets last"] {
                    let label = format!("{name}, {n} circles, reach {reach:?}, {order}");
                    let mut topo = Topology::new();
                    let normal = place.dir(0.0, 0.0, 1.0);
                    let (c, s) = (0.373_f64.cos(), 0.373_f64.sin());
                    let p = place.at(c, s, 0.0);
                    let q = place.at(c, s, 2e-7);
                    let mut targets = Vec::new();
                    let mut owners = Vec::new();
                    for k in 0..n {
                        #[allow(clippy::cast_precision_loss)]
                        let step = k as f64 / 100.0;
                        let radius = 1.0 + step;
                        let inner =
                            Circle3D::new(p - place.dir(c, s, 0.0) * radius, normal, radius)
                                .unwrap();
                        targets.push(disc(&mut topo, &inner, None, 1));
                        let radius = 2.0 + step;
                        let outer = Circle3D::new_with_ref(
                            q + place.dir(c, s, 0.0) * radius,
                            normal,
                            radius,
                            place.dir(-c, -s, 0.0),
                        )
                        .unwrap();
                        let tolerance = if reach == Some(k) { 1e-6 } else { 1e-7 };
                        owners.push(disc(&mut topo, &outer, Some((q, tolerance)), 1));
                    }
                    let faces = if order == "targets first" {
                        [targets, owners].concat()
                    } else {
                        [owners, targets].concat()
                    };
                    crate::tessellate::solid::OWNER_READS.with(|reads| reads.set(0));
                    crate::tessellate::solid::STATED_READS.with(|reads| reads.set(0));
                    let mesh = sheet(&mut topo, faces, 0.05);
                    let reads = crate::tessellate::solid::OWNER_READS.with(std::cell::Cell::get);
                    let stated = crate::tessellate::solid::STATED_READS.with(std::cell::Cell::get);
                    let uses = uses_by_level(&mesh, vertex_at(&mesh, q), &place, [0.0, 2e-7]);
                    if name == "plain" && order == "targets first" {
                        println!(
                            "{label}: {reads} query reads, {stated} stated reads, {} vertices, uses {uses:?}",
                            mesh.positions.len()
                        );
                    }
                    assert!(uses[1] > 0, "{label}: {uses:?}");
                    assert_eq!(uses[0] > 0, reach.is_some(), "{label}: {uses:?}");
                    assert!(reads <= n, "{label}: {reads} query reads ({count} circles)");
                    assert!(
                        stated <= 4 * mesh.positions.len(),
                        "{label}: {stated} stated reads"
                    );
                }
            }
        }
    }
}
