//! What a partial revolve of a profile that meets its axis is made of, unless
//! the caller asks for another layout.
//!
//! An application finds the faces of saved projects by their surface, their
//! perimeter and the mean of their boundary vertices. A corner on the axis
//! swept into one vertex instead of one per ring moves that mean, so its
//! references no longer resolve. `revolve` therefore keeps the layout it had:
//! every ring has its own copy of a corner on the axis.
//!
//! `data/revolve_corner_layout.txt` holds the counts and every face of twelve
//! bodies, written by [`describe`] at commit `3c40c21ce`, which builds partial
//! turns as releases 2026.3.41 to 2026.3.46 do. This file calls nothing newer
//! than that commit, so it runs there too. Set `REMUS_WRITE_REVOLVE_LAYOUT` to
//! a path to write the description there instead of comparing it.
//!
//! The mean is a floating-point sum in the order the face lists its vertices,
//! rounded to a grid, so another order can move it across a step.
//! `data/revolve_vertex_order.txt` therefore holds, for each of 378 bodies, a
//! digest of every face's vertex positions in that order, bit for bit. It was
//! written the same way at the same commit (`REMUS_WRITE_REVOLVE_ORDER`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::fmt::Write as _;

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::measure::{face_area, face_perimeter};
use remus_operations::revolve::revolve;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::explorer::{face_vertices, solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;

type Profile = &'static [(f64, f64)];

/// Closed profiles `(r, z)`, counter-clockwise, about the `z` axis.
const PROFILES: [(&str, Profile); 4] = [
    ("corner", &[(2.0, 0.0), (6.0, 0.0), (0.0, 8.0)]),
    ("edge", &[(0.0, 0.0), (6.0, 0.0), (0.0, 8.0)]),
    ("within-tolerance", &[(4e-8, 0.0), (6.0, 0.0), (0.0, 8.0)]),
    (
        "stepped",
        &[
            (0.0, 0.0),
            (6.0, 0.0),
            (6.0, 3.0),
            (3.0, 3.0),
            (3.0, 8.0),
            (0.0, 8.0),
        ],
    ),
];

/// A line `body name sweep faces edges vertices` per body, followed by a line
/// `type perimeter area x y z` per face in the solid's order, where `x y z` is
/// the mean of the face's boundary vertices.
fn describe() -> String {
    let mut out = String::new();
    for (name, profile) in PROFILES {
        for sweep in [60.0_f64, 180.0, 350.0] {
            let mut topo = Topology::new();
            let points: Vec<_> = profile
                .iter()
                .map(|&(r, z)| Point3::new(r, 0.0, z))
                .collect();
            let wire = make_polygon_wire(&mut topo, &points, 1e-7).unwrap();
            let normal = Vec3::new(0.0, -1.0, 0.0);
            let plane = FaceSurface::Plane { normal, d: 0.0 };
            let face = topo.add_face(Face::new(wire, vec![], plane));
            let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
            let solid = revolve(&mut topo, face, origin, up, sweep.to_radians()).unwrap();
            let faces = solid_faces(&topo, solid).unwrap();
            writeln!(
                out,
                "body {name} {sweep} {} {} {}",
                faces.len(),
                solid_edges(&topo, solid).unwrap().len(),
                solid_vertices(&topo, solid).unwrap().len()
            )
            .unwrap();
            for face in faces {
                let vertices = face_vertices(&topo, face).unwrap();
                let mut mean = [0.0; 3];
                for &vertex in &vertices {
                    let p = topo.vertex(vertex).unwrap().point();
                    for (sum, x) in mean.iter_mut().zip([p.x(), p.y(), p.z()]) {
                        *sum += x / f64::from(u32::try_from(vertices.len()).unwrap());
                    }
                }
                writeln!(
                    out,
                    "{} {:?} {:?} {:?} {:?} {:?}",
                    topo.face(face).unwrap().surface().type_tag(),
                    face_perimeter(&topo, face).unwrap(),
                    face_area(&topo, face, 0.01).unwrap(),
                    mean[0],
                    mean[1],
                    mean[2]
                )
                .unwrap();
            }
        }
    }
    out
}

#[test]
fn a_partial_revolve_is_made_of_what_it_always_was() {
    let built = describe();
    if let Ok(path) = std::env::var("REMUS_WRITE_REVOLVE_LAYOUT") {
        std::fs::write(path, built).unwrap();
        return;
    }
    let kept = include_str!("data/revolve_corner_layout.txt");
    let mut body = "";
    for (row, (kept, built)) in kept.lines().zip(built.lines()).enumerate() {
        if kept.starts_with("body") {
            body = kept;
            assert_eq!(built, kept, "faces, edges and vertices");
            continue;
        }
        let (kept, built): (Vec<_>, Vec<_>) = (
            kept.split_whitespace().collect(),
            built.split_whitespace().collect(),
        );
        assert_eq!(built[0], kept[0], "{body}, row {row}: surface");
        for (at, what) in ["perimeter", "area", "mean x", "mean y", "mean z"]
            .into_iter()
            .enumerate()
        {
            let [kept, built] = [kept[at + 1], built[at + 1]].map(|n| n.parse::<f64>().unwrap());
            assert!(
                (built - kept).abs() < 1e-10,
                "{body}, row {row}: {what} {built}, not {kept}"
            );
        }
    }
    assert_eq!(built.lines().count(), kept.lines().count());
}

/// Profiles beside [`PROFILES`]: walls that start on the axis, end on it, run
/// along it or clear it, corners within the tolerance of it and just past half
/// of it, and a triangle whose vertex means fall on a step of a 1e-6 grid.
const MORE: [(&str, Profile); 10] = [
    ("pie", &[(0.0, 0.0), (6.0, 0.0), (6.0, 4.0), (0.0, 4.0)]),
    ("post", &[(0.0, 0.0), (6.0, 0.0), (6.0, 4.0), (0.0, 8.0)]),
    ("double-cone", &[(0.0, 0.0), (3.0, 2.0), (0.0, 5.0)]),
    (
        "countersunk",
        &[(0.0, 2.0), (3.0, 0.0), (6.0, 0.0), (6.0, 8.0), (0.0, 8.0)],
    ),
    (
        "drum",
        &[
            (0.0, 0.0),
            (6.0, 0.0),
            (6.0, 8.0),
            (0.0, 8.0),
            (0.0, 6.0),
            (2.0, 5.0),
            (2.0, 3.0),
            (0.0, 2.0),
        ],
    ),
    ("cup", &[(0.0, 0.0), (6.0, 8.0), (2.0, 8.0)]),
    ("ring", &[(2.0, 0.0), (6.0, 0.0), (6.0, 4.0), (2.0, 4.0)]),
    ("frustum", &[(2.0, 0.0), (6.0, 0.0), (3.0, 8.0), (1.0, 8.0)]),
    (
        "past-half-tolerance",
        &[(8e-8, 0.0), (6.0, 0.0), (0.0, 8.0)],
    ),
    (
        "tie",
        &[(0.0, 0.000_000_5), (6.0, 4.000_000_5), (2.0, 4.000_000_5)],
    ),
];

/// The profile scaled, placed and revolved about its axis.
fn placed(topo: &mut Topology, profile: Profile, scale: f64, place: &Mat4, sweep: f64) -> SolidId {
    let points: Vec<_> = profile
        .iter()
        .map(|&(r, z)| place.mul_point(Point3::new(r * scale, 0.0, z * scale)))
        .collect();
    let wire = make_polygon_wire(topo, &points, 1e-7).unwrap();
    let origin = place.mul_point(Point3::new(0.0, 0.0, 0.0));
    let normal = place.mul_point(Point3::new(0.0, -1.0, 0.0)) - origin;
    let d = normal.dot(points[0] - Point3::new(0.0, 0.0, 0.0));
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));
    let axis = place.mul_point(Point3::new(0.0, 0.0, 1.0)) - origin;
    revolve(topo, face, origin, axis, sweep.to_radians()).unwrap()
}

/// The bits of the vertex positions of every face, in the order
/// `face_vertices` lists them.
fn vertex_bits(topo: &Topology, solid: SolidId) -> Vec<Vec<[u64; 3]>> {
    let bits = |vertex| {
        let p = topo.vertex(vertex).unwrap().point();
        [p.x(), p.y(), p.z()].map(f64::to_bits)
    };
    let faces = solid_faces(topo, solid).unwrap();
    let listed = faces.iter().map(|&face| face_vertices(topo, face).unwrap());
    listed
        .map(|vertices| vertices.into_iter().map(bits).collect())
        .collect()
}

/// FNV-1a over the faces' vertices, each face closed by a separator.
fn digest(faces: &[Vec<[u64; 3]>]) -> u64 {
    let words = faces
        .iter()
        .flat_map(|face| face.iter().flatten().copied().chain([u64::MAX]));
    words
        .flat_map(u64::to_le_bytes)
        .fold(0xcbf2_9ce4_8422_2325, |hash, byte| {
            (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3)
        })
}

/// Every face of a partial or whole turn lists the vertices it always listed,
/// in the same order, to the last bit. The last bits of a turned corner are
/// those of the platform's sine, so the constants hold where they were made.
#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_arch = "x86_64")),
    ignore = "constants made with the sine of x86-64 Linux"
)]
fn every_face_lists_its_vertices_as_it_always_did() {
    let turned = Mat4::translation(40.0, -70.0, 25.0)
        * Mat4::rotation_x(0.7)
        * Mat4::rotation_z(1.1)
        * Mat4::rotation_y(-0.4);
    let mut built = String::new();
    for (name, profile) in PROFILES.into_iter().chain(MORE) {
        for sweep in [20.0, 60.0, 90.0, 137.0, 180.0, 240.0, 300.0, 350.0, 360.0] {
            for (at, place, scale) in [
                ("origin", Mat4::identity(), 1.0),
                ("turned", turned, 1.0),
                ("small", turned, 0.01),
            ] {
                let mut topo = Topology::new();
                let solid = placed(&mut topo, profile, scale, &place, sweep);
                let digest = digest(&vertex_bits(&topo, solid));
                writeln!(built, "{name} {sweep} {at} {digest:016x}").unwrap();
            }
        }
    }
    if let Ok(path) = std::env::var("REMUS_WRITE_REVOLVE_ORDER") {
        std::fs::write(path, built).unwrap();
        return;
    }
    let kept = include_str!("data/revolve_vertex_order.txt");
    let moved: Vec<_> = kept
        .lines()
        .zip(built.lines())
        .filter(|(kept, built)| kept != built)
        .collect();
    assert!(moved.is_empty(), "{} bodies: {moved:#?}", moved.len());
    assert_eq!(built.lines().count(), kept.lines().count());
}
