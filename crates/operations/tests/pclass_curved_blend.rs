//! P-Class 5.2 regressions for blends between curved analytic supports.

#![allow(
    clippy::expect_used,
    clippy::panic,
    clippy::unwrap_used,
    clippy::disallowed_methods
)]

use remus_math::mat::Mat4;
use remus_operations::blend_ops::fillet_v2;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_cone, make_cylinder, make_sphere};
use remus_operations::resize_blend::resize_blend;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::solid_edges;
use remus_topology::face::FaceSurface;

fn signed_mesh_volume(mesh: &remus_operations::tessellate::TriangleMesh) -> f64 {
    mesh.indices
        .chunks_exact(3)
        .map(|triangle| {
            let a = mesh.positions[triangle[0] as usize];
            let b = mesh.positions[triangle[1] as usize];
            let c = mesh.positions[triangle[2] as usize];
            (a.x() * (b.y() * c.z() - b.z() * c.y())
                + a.y() * (b.z() * c.x() - b.x() * c.z())
                + a.z() * (b.x() * c.y() - b.y() * c.x()))
                / 6.0
        })
        .sum()
}

fn assert_watertight_with_mesh_oracle(topo: &Topology, solid: remus_topology::solid::SolidId) {
    let validation = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(validation.is_valid(), "{validation:?}");
    let adjacency = topo.build_adjacency(solid).unwrap();
    assert_eq!(adjacency.boundary_edges().len(), 0, "free edges");
    assert_eq!(
        adjacency.non_manifold_edges().len(),
        0,
        "non-manifold edges"
    );

    let mesh = remus_operations::tessellate::tessellate_solid(topo, solid, 0.01).unwrap();
    let quality = remus_operations::tessellate::welded_mesh_quality(&mesh);
    assert!(quality.is_watertight(), "{quality:?}");
    let brep_volume = remus_operations::measure::solid_volume(topo, solid, 0.01).unwrap();
    let mesh_volume = signed_mesh_volume(&mesh).abs();
    assert!(
        (mesh_volume - brep_volume).abs() / brep_volume.abs().max(1.0) < 0.02,
        "mesh volume {mesh_volume} vs B-rep {brep_volume}"
    );
}

fn cylinder_cone_shoulder(topo: &mut Topology) -> (remus_topology::solid::SolidId, EdgeId) {
    let cylinder = make_cylinder(topo, 3.0, 5.0).unwrap();
    let cone = make_cone(topo, 3.0, 1.0, 4.0).unwrap();
    transform_solid(topo, cone, &Mat4::translation(0.0, 0.0, 5.0)).unwrap();
    let solid = boolean(topo, BooleanOp::Fuse, cylinder, cone).unwrap();
    let adjacency = topo.build_adjacency(solid).unwrap();
    let shoulder = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|edge| {
            let adjacent = adjacency.faces_for_edge(*edge);
            adjacent.len() == 2
                && matches!(
                    (
                        topo.face(adjacent[0]).unwrap().surface(),
                        topo.face(adjacent[1]).unwrap().surface(),
                    ),
                    (FaceSurface::Cylinder(_), FaceSurface::Cone(_))
                        | (FaceSurface::Cone(_), FaceSurface::Cylinder(_))
                )
        })
        .expect("fused body must retain its cylinder-cone shoulder");
    (solid, shoulder)
}

#[test]
fn cylinder_cone_shoulder_fillet_is_watertight() {
    let mut topo = Topology::new();
    let (solid, shoulder) = cylinder_cone_shoulder(&mut topo);
    let input_volume = remus_operations::measure::solid_volume(&topo, solid, 0.01).unwrap();
    let result = fillet_v2(&mut topo, solid, &[shoulder], 0.25).unwrap();
    assert!(!result.is_partial);
    assert!(
        remus_operations::measure::solid_volume(&topo, result.solid, 0.01).unwrap() < input_volume
    );
    assert_watertight_with_mesh_oracle(&topo, result.solid);
}

fn cross_drilled_shaft(topo: &mut Topology) -> (remus_topology::solid::SolidId, EdgeId) {
    let shaft = make_cylinder(topo, 3.0, 12.0).unwrap();
    let tool = make_cylinder(topo, 1.0, 10.0).unwrap();
    transform_solid(topo, tool, &Mat4::rotation_y(std::f64::consts::FRAC_PI_2)).unwrap();
    transform_solid(topo, tool, &Mat4::translation(-5.0, 0.0, 6.0)).unwrap();
    let solid = boolean(topo, BooleanOp::Cut, shaft, tool).unwrap();
    let adjacency = topo.build_adjacency(solid).unwrap();
    let rim = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|edge| {
            let adjacent = adjacency.faces_for_edge(*edge);
            adjacent.len() == 2
                && adjacent[0] != adjacent[1]
                && adjacent.iter().all(|face| {
                    matches!(
                        topo.face(*face).unwrap().surface(),
                        FaceSurface::Cylinder(_)
                    )
                })
        })
        .expect("cross-drilled body must have a cylinder-cylinder hole rim");
    (solid, rim)
}

#[test]
fn cross_drilled_hole_rim_fillet_only_removes_selected_material() {
    use remus_check::classify::{
        ClassifyOptions,
        PointClassification::{Inside, Outside},
        classify_point,
    };

    let mut topo = Topology::new();
    let (solid, rim) = cross_drilled_shaft(&mut topo);
    assert_eq!(
        remus_operations::query::edge_concavity(&topo, solid, rim, 0.01).unwrap(),
        remus_operations::query::EdgeConcavity::Convex,
    );
    // At (3, 0, 5), material is inside the shaft and outside the bore:
    // only the x<3, z<5 quadrant is solid, independently proving convexity.
    for dx in [-0.02, 0.02] {
        for dz in [-0.02, 0.02] {
            let expected = if dx < 0.0 && dz < 0.0 {
                remus_check::classify::PointClassification::Inside
            } else {
                remus_check::classify::PointClassification::Outside
            };
            assert_eq!(
                remus_check::classify::classify_point(
                    &topo,
                    solid,
                    remus_math::vec::Point3::new(3.0 + dx, 0.0, 5.0 + dz),
                    &remus_check::classify::ClassifyOptions::default(),
                )
                .unwrap(),
                expected
            );
        }
    }
    let before = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    // A through bore has two disjoint mouths. Exercise either selection,
    // starting with the original B71 edge. In the central plane each
    // section is a quarter circle. At equal depth d from both supports
    // material starts at d = r (1 - 1/√2).
    let adjacency = topo.build_adjacency(solid).unwrap();
    let side = |topo: &Topology, edge| {
        topo.vertex(topo.edge(edge).unwrap().start())
            .unwrap()
            .point()
            .x()
            .is_sign_positive()
    };
    let other = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&e| {
            let faces = adjacency.faces_for_edge(e);
            faces.len() == 2
                && faces[0] != faces[1]
                && faces
                    .iter()
                    .all(|f| matches!(topo.face(*f).unwrap().surface(), FaceSurface::Cylinder(_)))
                && side(&topo, e) != side(&topo, rim)
        })
        .unwrap();
    for edge in [rim, other] {
        let rounded = fillet_v2(&mut topo, solid, &[edge], 0.15).unwrap();
        assert!(!rounded.is_partial);
        assert_eq!(rounded.succeeded, [edge]);
        assert_ne!(rounded.solid, solid);
        assert_watertight_with_mesh_oracle(&topo, rounded.solid);
        assert!(
            remus_operations::measure::solid_volume(&topo, rounded.solid, 0.01).unwrap()
                < remus_operations::measure::solid_volume(&topo, solid, 0.01).unwrap()
        );
        for sign in [-1.0_f64, 1.0] {
            for dz in [-1.0, 1.0] {
                for (dx, dr) in [
                    (0.02_f64, 0.02),
                    (0.07, 0.07),
                    (-0.02, 0.02),
                    (0.02, -0.02),
                    (-0.02, -0.02),
                ] {
                    let p =
                        remus_math::vec::Point3::new(sign * (3.0 - dx), 0.0, 6.0 + dz * (1.0 + dr));
                    let material = dx > 0.0 && dr > 0.0;
                    let removed = sign.is_sign_positive() == side(&topo, edge)
                        && (0.15 - dx).hypot(0.15 - dr) > 0.15;
                    for (body, inside) in [(solid, material), (rounded.solid, material && !removed)]
                    {
                        assert_eq!(
                            classify_point(&topo, body, p, &ClassifyOptions::default()).unwrap(),
                            if inside { Inside } else { Outside },
                            "edge {edge:?}, point {p:?}, body {body:?}"
                        );
                    }
                }
            }
        }
        assert_eq!(
            remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
            before
        );
    }
    assert_watertight_with_mesh_oracle(&topo, solid);
}

#[test]
fn cross_drilled_fillet_rejects_touching_or_missing_offset_branches_atomically() {
    use remus_operations::blend_ops::BlendError;
    let mut topo = Topology::new();
    let (solid, rim) = cross_drilled_shaft(&mut topo);
    let before = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    let live = |t: &Topology| {
        (
            t.num_vertices(),
            t.num_edges(),
            t.num_wires(),
            t.num_faces(),
            t.num_solids(),
        )
    };
    let counts = live(&topo);
    // At r = 1 the two offset radii are equal. At larger r there are
    // entire angular intervals with no rolling-ball centre.
    for radius in [1.0, 1.05, 3.0] {
        let error = fillet_v2(&mut topo, solid, &[rim], radius)
            .err()
            .expect("an impossible ball must refuse");
        let remus_operations::OperationsError::Blend(BlendError::RadiusTooLarge {
            max_radius, ..
        }) = error
        else {
            panic!("unexpected refusal: {error}");
        };
        assert!((max_radius - 1.0).abs() < 1e-12);
        assert_eq!(live(&topo), counts);
        assert_eq!(
            remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
            before
        );
    }
}

#[test]
fn cylinder_cone_band_resizes_through_exact_reconstruction() {
    let mut topo = Topology::new();
    let (sharp, shoulder) = cylinder_cone_shoulder(&mut topo);
    let sharp_volume = remus_operations::measure::solid_volume(&topo, sharp, 0.01).unwrap();
    let old = fillet_v2(&mut topo, sharp, &[shoulder], 0.25).unwrap();
    let old_volume = remus_operations::measure::solid_volume(&topo, old.solid, 0.01).unwrap();
    let band = remus_topology::explorer::solid_faces(&topo, old.solid)
        .unwrap()
        .into_iter()
        .find(|face| {
            matches!(
                topo.face(*face).unwrap().surface(),
                FaceSurface::Torus(torus)
                    if (torus.minor_radius() - 0.25).abs() < 1e-7
            )
        })
        .expect("the cylinder-cone shoulder must produce an exact torus band");

    let removed = resize_blend(&mut topo, old.solid, band, 0.25, 0.0).unwrap();
    let removed_volume =
        remus_operations::measure::solid_volume(&topo, removed.solid, 0.01).unwrap();
    assert!(
        (removed_volume - sharp_volume).abs() / sharp_volume < 1e-7,
        "removal must recover the original sharp shoulder: {removed_volume} vs {sharp_volume}"
    );
    let resized = resize_blend(&mut topo, old.solid, band, 0.25, 0.15).unwrap();
    let resized_volume =
        remus_operations::measure::solid_volume(&topo, resized.solid, 0.01).unwrap();

    assert!(
        resized_volume > old_volume,
        "shrinking a convex shoulder fillet must restore material"
    );
    assert!(
        resized_volume < sharp_volume,
        "the smaller fillet must still remove material from the sharp shoulder"
    );
    assert_watertight_with_mesh_oracle(&topo, resized.solid);
}

/// B24: the cylinder/cone healer's exhaustive support-pair arms preserve the
/// exact-reconstruction behavior after conversion.
///
/// Rebuilds the resized shoulder's band region and pins its two-support
/// cylinder/cone classification, so a future surface variant that reaches
/// the converted drift-guard arms fails to compile (or fails this pin)
/// instead of silently rebuilding against the wrong carriers.
#[test]
fn b24_cylinder_cone_healer_keeps_exact_support_classification() {
    use remus_operations::resize_blend::blend_region;

    let mut topo = Topology::new();
    let (sharp, shoulder) = cylinder_cone_shoulder(&mut topo);
    let old = fillet_v2(&mut topo, sharp, &[shoulder], 0.25).unwrap();
    let band = remus_topology::explorer::solid_faces(&topo, old.solid)
        .unwrap()
        .into_iter()
        .find(|face| {
            matches!(
                topo.face(*face).unwrap().surface(),
                FaceSurface::Torus(torus)
                    if (torus.minor_radius() - 0.25).abs() < 1e-7
            )
        })
        .expect("the cylinder-cone shoulder must produce an exact torus band");
    let resized = resize_blend(&mut topo, old.solid, band, 0.25, 0.15).unwrap();
    assert_watertight_with_mesh_oracle(&topo, resized.solid);
    let rebuilt = remus_topology::explorer::solid_faces(&topo, resized.solid)
        .unwrap()
        .into_iter()
        .find(|face| {
            matches!(
                topo.face(*face).unwrap().surface(),
                FaceSurface::Torus(torus)
                    if (torus.minor_radius() - 0.15).abs() < 1e-7
            )
        })
        .expect("the resized shoulder must rebuild an exact torus band");
    let region = blend_region(&topo, resized.solid, rebuilt).unwrap();
    assert_eq!(region.faces.len(), 1);
    // The rebuilt band's tangent supports are the cylinder/cone pair;
    // classify them through the public adjacency rather than the private
    // band description.
    let adjacency = topo.build_adjacency(resized.solid).unwrap();
    let mut kinds: Vec<&'static str> = topo
        .wire(topo.face(rebuilt).unwrap().outer_wire())
        .unwrap()
        .edges()
        .iter()
        .map(remus_topology::wire::OrientedEdge::edge)
        .flat_map(|edge| adjacency.faces_for_edge(edge))
        .filter(|support| **support != rebuilt)
        .map(|support| topo.face(*support).unwrap().surface().type_tag())
        .collect();
    kinds.sort_unstable();
    kinds.dedup();
    assert_eq!(kinds, vec!["cone", "cylinder"]);
}

#[test]
fn cylinder_sphere_shoulder_fillet_is_watertight() {
    let mut topo = Topology::new();
    let cylinder = make_cylinder(&mut topo, 2.0, 4.0).unwrap();
    let sphere = make_sphere(&mut topo, 3.0, 16).unwrap();
    transform_solid(&mut topo, sphere, &Mat4::translation(0.0, 0.0, 4.0)).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Fuse, cylinder, sphere).unwrap();
    let adjacency = topo.build_adjacency(solid).unwrap();
    let shoulder = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|edge| {
            let faces = adjacency.faces_for_edge(*edge);
            faces.len() == 2
                && matches!(
                    (
                        topo.face(faces[0]).unwrap().surface(),
                        topo.face(faces[1]).unwrap().surface(),
                    ),
                    (FaceSurface::Cylinder(_), FaceSurface::Sphere(_))
                        | (FaceSurface::Sphere(_), FaceSurface::Cylinder(_))
                )
        })
        .expect("the fused body must retain its cylinder-sphere shoulder");

    let result = fillet_v2(&mut topo, solid, &[shoulder], 0.15).unwrap();

    assert!(!result.is_partial);
    assert_watertight_with_mesh_oracle(&topo, result.solid);
}

#[test]
fn cone_cone_shoulder_fillet_is_watertight() {
    let mut topo = Topology::new();
    let lower = make_cone(&mut topo, 3.0, 2.0, 3.0).unwrap();
    let upper = make_cone(&mut topo, 2.0, 0.5, 3.0).unwrap();
    transform_solid(&mut topo, upper, &Mat4::translation(0.0, 0.0, 3.0)).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Fuse, lower, upper).unwrap();
    let adjacency = topo.build_adjacency(solid).unwrap();
    let shoulder = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|edge| {
            let faces = adjacency.faces_for_edge(*edge);
            faces.len() == 2
                && faces[0] != faces[1]
                && faces
                    .iter()
                    .all(|face| matches!(topo.face(*face).unwrap().surface(), FaceSurface::Cone(_)))
        })
        .expect("the fused body must retain its cone-cone shoulder");

    let result = fillet_v2(&mut topo, solid, &[shoulder], 0.15).unwrap();

    assert!(!result.is_partial);
    assert_watertight_with_mesh_oracle(&topo, result.solid);
}

#[test]
fn cross_drilled_shaft_inner_wires_oppose_outer_wire() {
    for scale in [0.1, 1.0, 10.0] {
        for angle in [0.0, 0.37, std::f64::consts::FRAC_PI_2] {
            for raw in [false, true] {
                let mut topo = Topology::new();
                let shaft = make_cylinder(&mut topo, 3.0 * scale, 12.0 * scale).unwrap();
                let tool = make_cylinder(&mut topo, scale, 10.0 * scale).unwrap();
                transform_solid(
                    &mut topo,
                    tool,
                    &Mat4::rotation_y(std::f64::consts::FRAC_PI_2),
                )
                .unwrap();
                transform_solid(
                    &mut topo,
                    tool,
                    &Mat4::translation(-5.0 * scale, 0.0, 6.0 * scale),
                )
                .unwrap();
                transform_solid(&mut topo, tool, &Mat4::rotation_z(angle)).unwrap();
                let solid = if raw {
                    remus_algo::gfa::boolean(
                        &mut topo,
                        remus_algo::bop::BooleanOp::Cut,
                        shaft,
                        tool,
                    )
                    .unwrap()
                } else {
                    boolean(&mut topo, BooleanOp::Cut, shaft, tool).unwrap()
                };
                let mut checked_holes = 0;
                for face_id in remus_topology::explorer::solid_faces(&topo, solid).unwrap() {
                    let face = topo.face(face_id).unwrap();
                    if matches!(face.surface(), FaceSurface::Cylinder(_)) {
                        checked_holes += face.inner_wires().len();
                        let issues = remus_check::validate::check_face_inner_wire_orientation(
                            &topo, face_id,
                        )
                        .unwrap();
                        assert!(
                            issues.is_empty(),
                            "scale={scale}, angle={angle}, raw={raw}: {issues:?}"
                        );
                    }
                }
                assert_eq!(checked_holes, 2, "scale={scale}, angle={angle}, raw={raw}");
                assert!(
                    remus_operations::validate::validate_solid(&topo, solid)
                        .unwrap()
                        .is_valid()
                );
            }
        }
    }
}

#[test]
fn cross_drilled_winding_survives_step_round_trip() {
    let mut topo = Topology::new();
    let (solid, _) = cross_drilled_shaft(&mut topo);
    let step = remus_io::step::writer::write_step(&topo, &[solid]).unwrap();
    let mut imported = Topology::new();
    let solids = remus_io::step::reader::read_step(&step, &mut imported).unwrap();
    assert_eq!(solids.len(), 1);
    let mut holes = 0;
    for face in remus_topology::explorer::solid_faces(&imported, solids[0]).unwrap() {
        holes += imported.face(face).unwrap().inner_wires().len();
        let issues =
            remus_check::validate::check_face_inner_wire_orientation(&imported, face).unwrap();
        assert!(issues.is_empty(), "{issues:?}");
    }
    assert_eq!(holes, 2);
    assert_watertight_with_mesh_oracle(&imported, solids[0]);
}
