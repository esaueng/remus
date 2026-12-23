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

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::fmt::Write as _;

use remus_math::vec::{Point3, Vec3};
use remus_operations::measure::{face_area, face_perimeter};
use remus_operations::revolve::revolve;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::explorer::{face_vertices, solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{Face, FaceSurface};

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
