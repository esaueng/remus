//! Byte-level digest of the Hammer Holder display mesh (PERF-D07).
//!
//! The whole-mesh passes of the solid tessellator (circle contact
//! refinement, weld, coincident-triangle dedupe, gap fill) were rewritten
//! for speed without changing their output. This pins the complete mesh
//! (indices, face offsets, position and normal bits) of the source body and
//! of the OpenZCAD offset edit at two deflections. The geometry checks
//! run independently of the reference bytes.
//!
//! The digests depend on the platform's `libm` (`sin`, `cos`, `atan2` are
//! not correctly rounded and differ in the last bit between C libraries), so
//! they are asserted only on the platform they were recorded on
//! (aarch64 macOS). Everywhere else the test still meshes both bodies and
//! checks them watertight and deterministic. The pass rewrites are pinned
//! on every platform by the reference-implementation comparisons in
//! `remus-operations` (`tessellate::tests::mesh_passes`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_io::step::reader::read_step;
use remus_math::nurbs::projection::{SurfaceSeedGrid, project_point_to_surface_with_grid};
use remus_operations::measure::{face_area, solid_volume};
use remus_operations::push_pull::move_faces;
use remus_operations::tessellate::{
    TriangleMesh, boundary_edge_count, disable_face_mesh_cache, non_manifold_edge_count,
    tessellate_solid_grouped_with_tolerance,
};
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const HAMMER_HOLDER: &str = include_str!("data/shapr3d_hammer_holder.step");
const ANGULAR: f64 = 0.06;
const COLLAPSED_BLEND: usize = 76;

/// The two source/moved pairs in DEFLECTIONS order. PERF-D01 changed
/// the samples, #1534 redistributed collapsed NURBS boundaries (four
/// fewer triangles on face 76 at 0.0148), and #1619 changed diagonals
/// by scaling the triangulation chart in surface lengths. #3040 added
/// samples on eight blends whose normal turned by more than ANGULAR along
/// a side of a grid cell. The last bits of positions and normals differ
/// between test and ci-test even with identical connectivity. Require a
/// complete matching profile.
const DEFLECTIONS: [f64; 2] = [0.0148, 0.1];
const TEST: [(u64, u64); 2] = [
    (0x3029_e755_4a1f_0eb4, 0x82e1_1ca2_57c5_f991),
    (0x6613_3afa_d7b5_1b80, 0xe909_8218_ed2a_324a),
];
const CI_TEST: [(u64, u64); 2] = [
    (0xc669_7ed7_4d21_48c0, 0x32f7_8f64_8d12_03c5),
    (0x2856_33a1_029f_8312, 0x6dd1_3f1c_a528_2a60),
];

/// FNV-1a over the mesh bytes: deterministic on every platform.
fn digest(mesh: &TriangleMesh, offsets: &[u32]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |bytes: &[u8]| {
        for &b in bytes {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    };
    eat(&(mesh.indices.len() as u64).to_le_bytes());
    for &i in &mesh.indices {
        eat(&i.to_le_bytes());
    }
    eat(&(offsets.len() as u64).to_le_bytes());
    for &o in offsets {
        eat(&o.to_le_bytes());
    }
    eat(&(mesh.positions.len() as u64).to_le_bytes());
    for p in &mesh.positions {
        for c in [p.x(), p.y(), p.z()] {
            eat(&c.to_bits().to_le_bytes());
        }
    }
    eat(&(mesh.normals.len() as u64).to_le_bytes());
    for n in &mesh.normals {
        for c in [n.x(), n.y(), n.z()] {
            eat(&c.to_bits().to_le_bytes());
        }
    }
    h
}

/// The +X planar face OpenZCAD's offset harness edits (area 1045.93).
fn edited_face(topo: &Topology, solid: SolidId) -> FaceId {
    let mut best = None;
    for face in solid_faces(topo, solid).unwrap() {
        if let FaceSurface::Plane { normal, .. } = topo.face(face).unwrap().surface()
            && normal.x() > 0.99
        {
            let error = (face_area(topo, face, 0.05).unwrap() - 1045.93).abs();
            if best.is_none_or(|(_, e)| error < e) {
                best = Some((face, error));
            }
        }
    }
    best.expect("a +X planar face").0
}

/// Check the geometry independently of the byte pins. Sample triangle
/// interiors on each NURBS patch, including every triangle of the blend
/// where redistributing collapsed boundary samples changed the count.
fn check_geometry(
    topo: &Topology,
    solid: SolidId,
    mesh: &TriangleMesh,
    offsets: &[u32],
    deflection: f64,
) {
    let faces = solid_faces(topo, solid).unwrap();
    assert_eq!(faces.len() + 1, offsets.len());
    assert!(matches!(
        topo.face(faces[COLLAPSED_BLEND]).unwrap().surface(),
        FaceSurface::Nurbs(_)
    ));
    assert!(offsets[COLLAPSED_BLEND + 1] > offsets[COLLAPSED_BLEND]);
    let origin = mesh.positions[0];
    let mut volume = 0.0;
    for (i, &fid) in faces.iter().enumerate() {
        let triangles = mesh.indices[offsets[i] as usize..offsets[i + 1] as usize].chunks_exact(3);
        let carrier = if let FaceSurface::Nurbs(surface) = topo.face(fid).unwrap().surface() {
            Some((surface, SurfaceSeedGrid::for_surface_spans(surface)))
        } else {
            None
        };
        let stride = if i == COLLAPSED_BLEND {
            1
        } else {
            (triangles.len() / 16).max(1)
        };
        for (j, t) in triangles.enumerate() {
            let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
            volume += (a - origin).dot((b - origin).cross(c - origin)) / 6.0;
            if let Some((surface, grid)) = &carrier
                && j % stride == 0
            {
                let centre = a + ((b - a) + (c - a)) * (1.0 / 3.0);
                let sample = project_point_to_surface_with_grid(surface, centre, 1e-9, grid)
                    .unwrap_or_else(|err| panic!("face {i} triangle {j}: {err}"));
                assert!(
                    sample.distance <= deflection,
                    "face {i} triangle {j}: {} > {deflection}",
                    sample.distance
                );
            }
        }
    }
    // The B-Rep integral itself uses sampled trim outlines on this STEP
    // model. Use the fixture's existing volume budget (see
    // regress_shapr3d_reversed_nurbs_faces), including its sign.
    let expected = solid_volume(topo, solid, deflection).unwrap();
    assert!(
        (volume - expected).abs() < expected * 0.001,
        "mesh {volume}, solid {expected}"
    );
}

fn mesh_digest(topo: &Topology, solid: SolidId, deflection: f64) -> u64 {
    let (mesh, offsets) =
        tessellate_solid_grouped_with_tolerance(topo, solid, deflection, ANGULAR).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "open mesh at {deflection}");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "branching mesh at {deflection}"
    );
    check_geometry(topo, solid, &mesh, &offsets, deflection);
    let again = tessellate_solid_grouped_with_tolerance(topo, solid, deflection, ANGULAR).unwrap();
    let d = digest(&mesh, &offsets);
    assert_eq!(d, digest(&again.0, &again.1), "nondeterministic mesh");
    d
}

#[test]
fn hammer_holder_display_mesh_digest_is_pinned() {
    disable_face_mesh_cache();
    let mut topo = Topology::new();
    let solid = read_step(HAMMER_HOLDER, &mut topo).unwrap()[0];
    let face = edited_face(&topo, solid);
    let moved = move_faces(&mut topo, solid, &[face], -6.0).unwrap();

    let actual = DEFLECTIONS.map(|deflection| {
        (
            mesh_digest(&topo, solid, deflection),
            mesh_digest(&topo, moved, deflection),
        )
    });
    if cfg!(all(target_os = "macos", target_arch = "aarch64")) {
        assert!(
            actual == TEST || actual == CI_TEST,
            "Hammer Holder mesh digest changed: {actual:#x?}"
        );
    }
}
