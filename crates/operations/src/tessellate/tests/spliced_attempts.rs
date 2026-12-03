//! The touching-cycle splice only adds meshes (review of #2114, round 4).
//!
//! A cylinder wall whose touching inner cycles join its outer wire is first
//! meshed over the joined walk. If that attempt fails or emits nothing, the
//! wall takes the stored-wire path, the code path without the splice. These
//! tests pin that rule on both display paths (the standalone face mesher
//! and the shared-edge pipeline), over every fixture the splice reads:
//!
//! - a failed attempt leaves no trace: its result is the result with no
//!   attempt at all, bit for bit (positions and indices, or the error);
//! - wherever the path without the splice meshes, the production path
//!   meshes too, and where no splice is proven it is that mesh, bit for bit;
//! - a typed refusal comes only where the path without the splice emits no
//!   triangle for the holed wall.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::super::nonplanar::{SplicedAttempts, with_spliced_attempts};
use super::super::{TriangleMesh, tessellate, tessellate_sheet};
use crate::OperationsError;
use remus_topology::face::FaceId;
use remus_topology::test_utils::{
    OffSeamSlitSpec, RingedCylinderSpec, SeamCylinderSpec, SeamHole, make_off_seam_slit_face,
    make_ringed_cylinder_face, make_seam_cylinder_face,
};
use remus_topology::{BodyClass, Topology};

/// A mesh read bit for bit (position bits and indices), or the error's text.
type Reading = Result<(Vec<u64>, Vec<u32>), String>;

/// One fixture: a name and its builder.
type Fixture = (String, Box<dyn Fn(&mut Topology) -> FaceId>);

fn ringed(name: &str, spec: RingedCylinderSpec) -> Fixture {
    (
        name.to_owned(),
        Box::new(move |topo| make_ringed_cylinder_face(topo, &spec).face),
    )
}

fn fixtures() -> Vec<Fixture> {
    let base = RingedCylinderSpec {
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
    };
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
            Box::new(move |topo| make_off_seam_slit_face(topo, &spec)),
        ));
    }
    all.push((
        "pinched hole".to_owned(),
        Box::new(|topo| {
            let corners = [(0.0, 1.0), (0.5, 1.8), (0.5, 0.2)];
            make_seam_cylinder_face(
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
            .face
        }),
    ));
    all
}

fn reading(result: Result<TriangleMesh, OperationsError>) -> Reading {
    result
        .map(|mesh| {
            (
                mesh.positions
                    .iter()
                    .flat_map(|p| [p.x(), p.y(), p.z()].map(f64::to_bits))
                    .collect(),
                mesh.indices,
            )
        })
        .map_err(|error| format!("{error:?}"))
}

/// The face and sheet readings of `build`'s face under `mode`.
fn readings(
    build: &dyn Fn(&mut Topology) -> FaceId,
    mode: SplicedAttempts,
    deflection: f64,
) -> [Reading; 2] {
    let mut topo = Topology::new();
    let face = build(&mut topo);
    let shell = topo.add_shell(remus_topology::shell::Shell::new(vec![face]).unwrap());
    topo.set_shell_body_class(shell, BodyClass::Sheet).unwrap();
    with_spliced_attempts(mode, || {
        [
            reading(tessellate(&topo, face, deflection)),
            reading(tessellate_sheet(&topo, shell, deflection)),
        ]
    })
}

fn meshes(reading: &Reading) -> bool {
    reading
        .as_ref()
        .is_ok_and(|(_, indices)| !indices.is_empty())
}

#[test]
fn the_splice_only_adds_meshes() {
    let mut checked = 0;
    for (name, build) in fixtures() {
        let spliced = {
            let mut topo = Topology::new();
            let face = build(&mut topo);
            remus_topology::touching_cycles::chart_walks(&topo, topo.face(face).unwrap(), true)
                .unwrap()
                .spliced
        };
        for deflection in [1e-2, 1e-3] {
            let without = readings(&*build, SplicedAttempts::Skip, deflection);
            let failed = readings(&*build, SplicedAttempts::Fail, deflection);
            let production = readings(&*build, SplicedAttempts::Normal, deflection);
            for (path, ((without, failed), production)) in ["face", "sheet"]
                .into_iter()
                .zip(without.iter().zip(&failed).zip(&production))
            {
                let what = format!("{name}, {path} at {deflection}");
                assert_eq!(failed, without, "{what}: a failed attempt left a trace");
                if meshes(without) {
                    assert!(meshes(production), "{what}: the splice removed a mesh");
                }
                if !spliced {
                    assert_eq!(production, without, "{what}: no splice, yet another mesh");
                }
                if let Err(error) = production {
                    assert!(
                        !meshes(without) && error.starts_with("InvalidInput"),
                        "{what}: refused with {error}, without the splice {:?}",
                        without.as_ref().map(|(_, indices)| indices.len() / 3)
                    );
                }
                checked += 1;
            }
        }
    }
    assert!(checked > 100, "{checked} readings");
}
