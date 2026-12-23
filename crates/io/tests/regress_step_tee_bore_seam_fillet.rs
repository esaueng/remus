//! A bore-seam fillet on a pipe tee read back from STEP.
//!
//! The tee is an Ø43 run along x with an Ø25 branch along z, bored Ø38 and
//! Ø20 (blend-qualify `pipe-tee-step` seed 33). The bores meet in a closed
//! seam that the boolean splits into two edges, at the branch bore's seam
//! ruling `(10, 0, 19)` and at `(0, 10, 16.2)`. The STEP writer stores those
//! NURBS edges with descending trims; the reader reverses their curves, so
//! the fillet's closed spine starts at `(0, 10, 16.2)` instead of at the
//! ruling's foot. The walk started there, the closed contact's one vertex
//! sat a quarter turn round the branch bore from the ruling's top, and the
//! rebuilt seam line cut across the bore as a chord 2.9 deep. The body
//! validated, but its mesh stood 2.9 into the bore and its volume read 43.6
//! high.
//!
//! The fillet is held to the native tee's fillet: every straight edge of a
//! cylinder face lies on that cylinder, the volume matches, and the mesh is
//! closed.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use remus_io::step::reader::read_step;
use remus_io::step::writer::write_step;
use remus_math::mat::Mat4;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_cylinder;
use remus_operations::query::filter_filletable_edges;
use remus_operations::tessellate::{boundary_edge_count, tessellate_solid};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const RUN: f64 = 21.5;
const RUN_BORE: f64 = 19.0;
const BRANCH: f64 = 12.5;
const BRANCH_BORE: f64 = 10.0;
const HALF_LENGTH: f64 = 66.0;
const HEIGHT: f64 = 61.0;
const FILLET: f64 = 5.0;

/// A cylinder along x from `x0` to `x0 + length`.
fn run_cylinder(topo: &mut Topology, radius: f64, x0: f64, length: f64) -> SolidId {
    let solid = make_cylinder(topo, radius, length).unwrap();
    transform_solid(topo, solid, &Mat4::rotation_y(std::f64::consts::FRAC_PI_2)).unwrap();
    transform_solid(topo, solid, &Mat4::translation(x0, 0.0, 0.0)).unwrap();
    solid
}

fn tee(topo: &mut Topology) -> SolidId {
    let run = run_cylinder(topo, RUN, -HALF_LENGTH, 2.0 * HALF_LENGTH);
    let branch = make_cylinder(topo, BRANCH, HEIGHT).unwrap();
    let solid = fuse_solids(topo, &[run, branch]).unwrap();
    let bore = run_cylinder(
        topo,
        RUN_BORE,
        -HALF_LENGTH - RUN,
        2.0 * (HALF_LENGTH + RUN),
    );
    let solid = boolean(topo, BooleanOp::Cut, solid, bore).unwrap();
    let bore = make_cylinder(topo, BRANCH_BORE, HEIGHT + RUN).unwrap();
    boolean(topo, BooleanOp::Cut, solid, bore).unwrap()
}

fn cylinder_radius(topo: &Topology, face: remus_topology::face::FaceId) -> Option<f64> {
    match topo.face(face).unwrap().surface() {
        FaceSurface::Cylinder(cylinder) => Some(cylinder.radius()),
        _ => None,
    }
}

/// The bores' seam: edges between the run bore and the branch bore.
fn bore_seam(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    let adjacency = AdjacencyIndex::build(topo, solid).unwrap();
    let seam: Vec<EdgeId> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let mut radii: Vec<f64> = adjacency
                .faces_for_edge(edge)
                .iter()
                .filter_map(|&face| cylinder_radius(topo, face))
                .collect();
            radii.sort_by(f64::total_cmp);
            radii.len() == 2
                && (radii[0] - BRANCH_BORE).abs() < 1e-9
                && (radii[1] - RUN_BORE).abs() < 1e-9
        })
        .collect();
    assert_eq!(seam.len(), 2, "the boolean splits the bores' seam in two");
    seam
}

fn fillet(topo: &mut Topology, solid: SolidId) -> SolidId {
    let seam = bore_seam(topo, solid);
    let edges = filter_filletable_edges(topo, solid, &seam).unwrap();
    assert_eq!(edges.len(), 2);
    fillet_cascade(topo, solid, &edges, FILLET).unwrap().solid
}

/// How far the middle of each straight edge of a cylinder face lies from
/// that cylinder: a seam ruling lies on it, a chord across it does not.
fn worst_ruling_offset(topo: &Topology, solid: SolidId) -> f64 {
    let mut worst: f64 = 0.0;
    for face in solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        let FaceSurface::Cylinder(cylinder) = data.surface() else {
            continue;
        };
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for used in topo.wire(wire).unwrap().edges() {
                let edge = topo.edge(used.edge()).unwrap();
                if !matches!(edge.curve(), EdgeCurve::Line) {
                    continue;
                }
                let start = topo.vertex(edge.start()).unwrap().point();
                let end = topo.vertex(edge.end()).unwrap().point();
                let middle = start + (end - start) * 0.5;
                let offset = middle - cylinder.origin();
                let axial = cylinder.axis() * offset.dot(cylinder.axis());
                let radial = (offset - axial).length();
                worst = worst.max((radial - cylinder.radius()).abs());
            }
        }
    }
    worst
}

#[test]
fn bore_seam_fillet_after_step_matches_the_native_fillet() {
    let mut native = Topology::new();
    let solid = tee(&mut native);
    let text = write_step(&native, &[solid]).unwrap();
    let native_result = fillet(&mut native, solid);

    let mut imported = Topology::new();
    let solids = read_step(&text, &mut imported).unwrap();
    assert_eq!(solids.len(), 1);
    let imported_result = fillet(&mut imported, solids[0]);

    for (label, topo, result) in [
        ("native", &native, native_result),
        ("imported", &imported, imported_result),
    ] {
        let offset = worst_ruling_offset(topo, result);
        assert!(
            offset < 1e-6,
            "{label}: a straight edge of a cylinder face stands {offset} off it"
        );
        let mesh = tessellate_solid(topo, result, 0.05).unwrap();
        assert_eq!(boundary_edge_count(&mesh), 0, "{label}: open mesh");
    }

    let native_volume = solid_volume(&native, native_result, 0.01).unwrap();
    let imported_volume = solid_volume(&imported, imported_result, 0.01).unwrap();
    assert!(
        (native_volume - imported_volume).abs() <= 1e-9 * native_volume,
        "volume {imported_volume} after STEP, {native_volume} native"
    );
}
