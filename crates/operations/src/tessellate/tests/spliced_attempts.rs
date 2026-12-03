//! The touching-cycle splice only adds meshes (review of #2114, rounds 4
//! and 5).
//!
//! A cylinder wall whose touching inner cycles join its outer wire is first
//! meshed over the joined walk. If that attempt fails or emits nothing, it
//! is rolled back and the wall takes the stored-wire path, the code path
//! without the splice. These tests pin that rule on both display paths (the
//! standalone face mesher and the shared-edge pipeline), over every fixture
//! the splice reads:
//!
//! - an attempt that fails, before it starts or after it has inserted its
//!   vertices and emitted its triangles, leaves no trace: the result is the
//!   result with no attempt at all, bit for bit (positions, normals and
//!   indices, or the error), on every fixture, the capped sheet included;
//! - where no splice is proven, the result is that result, bit for bit;
//! - where the result differs from it, the splice has meshed the wall: the
//!   wall has triangles and every face meshed before it is unchanged. The
//!   splice never refuses, and never leaves out a mesh.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::super::nonplanar::{SplicedAttempts, with_spliced_attempts};
use super::super::{TriangleMesh, tessellate, tessellate_sheet};
use crate::OperationsError;
use remus_math::vec::{Point3, Vec3};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::test_utils::{
    OffSeamSlitSpec, RingedCylinderSpec, SeamCylinderSpec, SeamHole, make_off_seam_slit_face,
    make_ringed_cylinder_face, make_seam_cylinder_face,
};
use remus_topology::wire::{OrientedEdge, Wire};
use remus_topology::{BodyClass, Topology};

/// A mesh read bit for bit, or the error's text.
type Reading = Result<Bits, String>;

/// A mesh's position and normal bits and its indices.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Bits {
    positions: Vec<u64>,
    normals: Vec<u64>,
    indices: Vec<u32>,
}

/// One fixture's builder: the wall, and the faces meshed before it in its
/// sheet.
type Build = Box<dyn Fn(&mut Topology) -> (FaceId, Vec<FaceId>)>;

/// One fixture: a name and its builder.
type Fixture = (String, Build);

fn ringed(name: &str, spec: RingedCylinderSpec) -> Fixture {
    (
        name.to_owned(),
        Box::new(move |topo| (make_ringed_cylinder_face(topo, &spec).face, Vec::new())),
    )
}

/// The #2123 wall (a NURBS bottom rim with short knot spans) in a sheet
/// with the planar disc capping its bottom rim, meshed before the wall.
fn capped_nurbs_rim(tail: bool) -> Fixture {
    let spec = RingedCylinderSpec {
        outer_nurbs: true,
        ring_arcs: 4,
        tail,
        ..base()
    };
    (
        format!("nurbs rim capped, tail {tail}"),
        Box::new(move |topo| {
            let wall = make_ringed_cylinder_face(topo, &spec).face;
            let rim = topo
                .wire(topo.face(wall).unwrap().outer_wire())
                .unwrap()
                .edges()[0];
            let outline = topo.add_wire(
                Wire::new(vec![OrientedEdge::new(rim.edge(), !rim.is_forward())], true).unwrap(),
            );
            let cap = topo.add_face(Face::new(
                outline,
                Vec::new(),
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, -1.0),
                    d: 0.0,
                },
            ));
            (wall, vec![cap])
        }),
    )
}

const fn base() -> RingedCylinderSpec {
    RingedCylinderSpec {
        outer_arcs: 1,
        outer_start: 0,
        ring_arcs: 3,
        ring_start: 0,
        tail: true,
        descending_rims: false,
        ring_winds_with_outer: false,
        ring_first: false,
        outer_nurbs: false,
        ring_lift: 0.0,
        outer_nurbs_descending: false,
        second_slit: None,
    }
}

fn fixtures() -> Vec<Fixture> {
    let base = base();
    let mut all: Vec<Fixture> = Vec::new();
    for tail in [false, true] {
        for ring_start in 0..5 {
            for (tag, spec) in [
                ("arcs", base),
                (
                    "nurbs rim",
                    RingedCylinderSpec {
                        outer_nurbs: true,
                        ring_arcs: 4,
                        ..base
                    },
                ),
                (
                    "descending nurbs rim",
                    RingedCylinderSpec {
                        outer_nurbs: true,
                        outer_nurbs_descending: true,
                        ring_arcs: 4,
                        ..base
                    },
                ),
                (
                    "drifting ring",
                    RingedCylinderSpec {
                        ring_lift: 7.5e-8,
                        ..base
                    },
                ),
                (
                    "winding ring",
                    RingedCylinderSpec {
                        ring_winds_with_outer: true,
                        ..base
                    },
                ),
            ] {
                all.push(ringed(
                    &format!("{tag}, tail {tail}, ring start {ring_start}"),
                    RingedCylinderSpec {
                        tail,
                        ring_start,
                        ..spec
                    },
                ));
            }
        }
        for position in 0..3 {
            all.push(ringed(
                &format!("two slits, tail {tail}, second at {position}"),
                RingedCylinderSpec {
                    outer_arcs: 4,
                    ring_arcs: 4,
                    tail,
                    second_slit: Some(position),
                    ..base
                },
            ));
        }
        all.push(capped_nurbs_rim(tail));
    }
    for outer_start in 0..5 {
        let spec = OffSeamSlitSpec {
            outer_start,
            slit_start: outer_start % 2,
            pocket_start: outer_start % 4,
            pocket_first: outer_start % 2 == 1,
        };
        all.push((
            format!("off-seam slit, outer start {outer_start}"),
            Box::new(move |topo| (make_off_seam_slit_face(topo, &spec), Vec::new())),
        ));
    }
    all.push((
        "pinched hole".to_owned(),
        Box::new(|topo| {
            let corners = [(0.0, 1.0), (0.5, 1.8), (0.5, 0.2)];
            let face = make_seam_cylinder_face(
                topo,
                &SeamCylinderSpec {
                    seam_splits: &[1.0],
                    holes: &[SeamHole {
                        corners: &corners,
                        seam_tangent: false,
                    }],
                    outer_start: 0,
                    descending_rims: false,
                },
            )
            .face;
            (face, Vec::new())
        }),
    ));
    all
}

fn bits(points: &[Point3]) -> Vec<u64> {
    points
        .iter()
        .flat_map(|p| [p.x(), p.y(), p.z()].map(f64::to_bits))
        .collect()
}

fn reading(result: Result<TriangleMesh, OperationsError>) -> Reading {
    result
        .map(|mesh| Bits {
            positions: bits(&mesh.positions),
            normals: mesh
                .normals
                .iter()
                .flat_map(|n| [n.x(), n.y(), n.z()].map(f64::to_bits))
                .collect(),
            indices: mesh.indices,
        })
        .map_err(|error| format!("{error:?}"))
}

/// The face and sheet readings of `build`'s wall under `mode`, and how many
/// triangles the faces before the wall emit in the sheet.
fn readings(build: &Build, mode: SplicedAttempts, deflection: f64) -> ([Reading; 2], usize) {
    let mut topo = Topology::new();
    let (wall, before) = build(&mut topo);
    let mut faces = before.clone();
    faces.push(wall);
    let shell = topo.add_shell(remus_topology::shell::Shell::new(faces).unwrap());
    topo.set_shell_body_class(shell, BodyClass::Sheet).unwrap();
    let before_triangles = if before.is_empty() {
        0
    } else {
        let mut alone = Topology::new();
        let (_, before) = build(&mut alone);
        let shell = alone.add_shell(remus_topology::shell::Shell::new(before).unwrap());
        alone.set_shell_body_class(shell, BodyClass::Sheet).unwrap();
        tessellate_sheet(&alone, shell, deflection)
            .unwrap()
            .indices
            .len()
            / 3
    };
    let read = with_spliced_attempts(mode, || {
        [
            reading(tessellate(&topo, wall, deflection)),
            reading(tessellate_sheet(&topo, shell, deflection)),
        ]
    });
    (read, before_triangles)
}

fn triangles(reading: &Reading) -> usize {
    reading.as_ref().map_or(0, |mesh| mesh.indices.len() / 3)
}

#[test]
fn the_splice_only_adds_meshes() {
    let mut checked = 0;
    let mut added = 0;
    for (name, build) in fixtures() {
        let spliced = {
            let mut topo = Topology::new();
            let (wall, _) = build(&mut topo);
            remus_topology::touching_cycles::chart_walks(&topo, topo.face(wall).unwrap(), true)
                .unwrap()
                .spliced
        };
        for deflection in [1e-2, 1e-3] {
            let (without, before) = readings(&build, SplicedAttempts::Skip, deflection);
            let (failed, _) = readings(&build, SplicedAttempts::Fail, deflection);
            let (failed_late, _) = readings(&build, SplicedAttempts::FailLate, deflection);
            let (production, _) = readings(&build, SplicedAttempts::Normal, deflection);
            for (path, index) in [("face", 0), ("sheet", 1)] {
                let what = format!("{name}, {path} at {deflection}");
                let (without, production) = (&without[index], &production[index]);
                assert_eq!(
                    &failed[index], without,
                    "{what}: a failed attempt left a trace"
                );
                assert_eq!(
                    &failed_late[index], without,
                    "{what}: an attempt failed after meshing left a trace"
                );
                if !spliced {
                    assert_eq!(production, without, "{what}: no splice, yet another mesh");
                } else if production != without {
                    // The splice meshed the wall: it has triangles, and the
                    // faces before it are unchanged.
                    let Ok(mesh) = production else {
                        panic!("{what}: refused with {production:?}, without {without:?}");
                    };
                    let wall = if index == 0 {
                        triangles(production)
                    } else {
                        triangles(production).saturating_sub(before)
                    };
                    assert!(wall > 0, "{what}: no wall triangle");
                    if let Ok(plain) = without {
                        let kept = if index == 0 { 0 } else { 3 * before };
                        assert_eq!(
                            mesh.indices[..kept],
                            plain.indices[..kept],
                            "{what}: the faces before the wall changed"
                        );
                        let referenced = plain.indices[..kept]
                            .iter()
                            .map(|&i| 3 * (i as usize + 1))
                            .max()
                            .unwrap_or(0);
                        assert_eq!(
                            mesh.positions.get(..referenced),
                            plain.positions.get(..referenced),
                            "{what}: the faces before the wall moved"
                        );
                        assert_eq!(
                            mesh.normals.get(..referenced),
                            plain.normals.get(..referenced),
                            "{what}: the faces before the wall turned"
                        );
                    }
                    added += 1;
                }
                checked += 1;
            }
        }
    }
    assert!(
        checked > 100 && added > 20,
        "{checked} readings, {added} added"
    );
}

/// Round 5, finding 3: the #2123 wall at `1e-2` in a sheet with the disc
/// capping its rim. The spliced attempt fails and the stored wires leave
/// the wall empty, so the sheet is the cap's mesh alone, exactly as without
/// the splice, never a refusal of the whole sheet.
#[test]
fn a_capped_wall_the_splice_cannot_mesh_keeps_its_cap() {
    for tail in [false, true] {
        let (_, build) = capped_nurbs_rim(tail);
        let (without, before) = readings(&build, SplicedAttempts::Skip, 1e-2);
        let (production, _) = readings(&build, SplicedAttempts::Normal, 1e-2);
        assert!(before > 0, "tail {tail}: the cap meshes alone");
        assert_eq!(
            triangles(&without[1]),
            before,
            "tail {tail}: the wall meshes without the splice"
        );
        assert_eq!(production[1], without[1], "tail {tail}: sheet");
        assert_eq!(production[0], without[0], "tail {tail}: face");
        assert!(production[1].is_ok(), "tail {tail}: {:?}", production[1]);
    }
}
