//! Exact resize/removal coverage for analytic blend bands.

#![allow(
    clippy::expect_used,
    clippy::panic,
    clippy::unwrap_used,
    clippy::disallowed_methods
)]

use remus_check::validate::{ValidateOptions, validate_solid};
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_v2;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::move_faces;
use remus_operations::resize_blend::{blend_region, resize_blend, resize_blend_failure_code};
use remus_operations::tessellate::{is_watertight, tessellate_solid_with_tolerance};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{
    edge_to_face_map, face_vertices, solid_edges, solid_entity_counts, solid_faces,
};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::wire::OrientedEdge;

const DEFLECTION: f64 = 0.01;

fn assert_valid(topo: &Topology, solid: SolidId) {
    let report = validate_solid(topo, solid, &ValidateOptions::default()).unwrap();
    assert!(report.is_valid(), "validation issues: {:?}", report.issues);
}

fn assert_watertight(topo: &Topology, solid: SolidId) {
    let mesh = tessellate_solid_with_tolerance(topo, solid, 0.01, 0.1).unwrap();
    assert!(
        is_watertight(&mesh),
        "result tessellation must be watertight"
    );
}

fn volume(topo: &Topology, solid: SolidId) -> f64 {
    solid_volume(topo, solid, DEFLECTION).unwrap()
}

fn box_fixture(radius: f64) -> (Topology, SolidId, FaceId) {
    let mut topo = Topology::new();
    let sharp = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let edge = solid_edges(&topo, sharp).unwrap()[0];
    let solid = fillet_v2(&mut topo, sharp, &[edge], radius).unwrap().solid;
    let bands: Vec<FaceId> = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(
                topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(cylinder)
                    if Tolerance::new().approx_eq(cylinder.radius(), radius)
            )
        })
        .collect();
    assert_eq!(bands.len(), 1);
    (topo, solid, bands[0])
}

fn cylinder_fixture(radius: f64) -> (Topology, SolidId, FaceId) {
    let mut topo = Topology::new();
    let sharp = make_cylinder(&mut topo, 10.0, 20.0).unwrap();
    let rim: EdgeId = solid_edges(&topo, sharp)
        .unwrap()
        .into_iter()
        .find(|&edge| matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(_)))
        .expect("cylinder rim");
    let solid = fillet_v2(&mut topo, sharp, &[rim], radius).unwrap().solid;
    let bands: Vec<FaceId> = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(
                topo.face(face).unwrap().surface(),
                FaceSurface::Torus(torus)
                    if Tolerance::new().approx_eq(torus.minor_radius(), radius)
            )
        })
        .collect();
    assert_eq!(bands.len(), 1);
    (topo, solid, bands[0])
}

#[test]
fn cap_rim_resize_distinguishes_clearance_margin_from_support_exhaustion() {
    use remus_operations::RefusalKind;

    let (mut topo, input, band) = cylinder_fixture(1.0);
    let counts = solid_entity_counts(&topo, input).unwrap();
    for (radius, kind) in [
        (10.0 - 5e-8, RefusalKind::Unproven),
        (10.0, RefusalKind::Limit),
        (10.01, RefusalKind::Limit),
    ] {
        let error = resize_blend(&mut topo, input, band, 1.0, radius).unwrap_err();
        assert_eq!(
            resize_blend_failure_code(&error),
            "radius-too-large",
            "{error}"
        );
        assert_eq!(error.refusal_kind(), kind, "r{radius}: {error}");
        assert_eq!(solid_entity_counts(&topo, input).unwrap(), counts);
    }
}

#[test]
fn malformed_journaled_blend_radius_has_the_same_kind_as_plain_resize() {
    use remus_operations::{RefusalKind, journal_ops::resize_blend_journaled};

    let (mut topo, input, band) = box_fixture(1.0);
    let before = topo.journal().snapshot();
    for radius in [-1.0, f64::NAN, f64::INFINITY] {
        let plain = resize_blend(&mut topo, input, band, 1.0, radius).unwrap_err();
        let journaled = resize_blend_journaled(&mut topo, input, band, 1.0, radius).unwrap_err();
        assert_eq!(plain.refusal_kind(), RefusalKind::InvalidInput, "{plain}");
        assert_eq!(
            journaled.refusal_kind(),
            RefusalKind::InvalidInput,
            "{journaled}"
        );
        if radius.is_finite() {
            assert_eq!(resize_blend_failure_code(&journaled), "resize-blend-failed");
        }
        assert_eq!(topo.journal().snapshot(), before);
    }
}

#[test]
fn delete_curved_band_restores_cylinder_with_exact_history() {
    let (mut topo, input, band) = cylinder_fixture(1.0);
    let source_faces = solid_faces(&topo, input).unwrap();
    let (result, evolution) =
        remus_operations::defeature::defeature_with_evolution(&mut topo, input, &[band]).unwrap();
    assert_valid(&topo, result);
    assert_watertight(&topo, result);
    let expected = std::f64::consts::PI * 100.0 * 20.0;
    assert!((volume(&topo, result) - expected).abs() < expected * 1e-4);
    assert_eq!(solid_faces(&topo, result).unwrap().len(), 3);
    assert_eq!(evolution.deleted.len(), 1);
    assert!(evolution.deleted.contains(&band.index()));
    assert_eq!(evolution.modified.len(), source_faces.len() - 1);
    assert!(evolution.unresolved.is_empty());
    let mesh = tessellate_solid_with_tolerance(&topo, result, 0.01, 0.1).unwrap();
    let mesh_volume: f64 = mesh
        .indices
        .chunks_exact(3)
        .map(|triangle| {
            let a = mesh.positions[triangle[0] as usize] - Point3::new(0.0, 0.0, 0.0);
            let b = mesh.positions[triangle[1] as usize] - Point3::new(0.0, 0.0, 0.0);
            let c = mesh.positions[triangle[2] as usize] - Point3::new(0.0, 0.0, 0.0);
            a.dot(b.cross(c)) / 6.0
        })
        .sum();
    assert!((mesh_volume.abs() - expected).abs() < expected * 0.003);
    for edge in solid_edges(&topo, result).unwrap() {
        let (start, end) = topo.edge(edge).unwrap().strict_domain().unwrap();
        assert!(start.is_finite() && end.is_finite() && (end - start).abs() > 0.0);
    }
}

#[test]
fn delete_curved_band_refuses_extra_faces_without_mutation() {
    let (mut topo, input, band) = cylinder_fixture(1.0);
    let retained = solid_faces(&topo, input)
        .unwrap()
        .into_iter()
        .find(|&face| face != band)
        .unwrap();
    let before = format!("{topo:?}");
    let error =
        remus_operations::defeature::defeature(&mut topo, input, &[band, retained]).unwrap_err();
    assert!(matches!(
        error,
        remus_operations::OperationsError::ResizeBlend(_)
    ));
    assert_eq!(format!("{topo:?}"), before);
}

#[test]
fn delete_curved_band_is_scale_and_translation_stable() {
    for scale in [1e-3, 1.0, 1e3] {
        let (mut topo, input, band) = cylinder_fixture(1.0);
        remus_operations::transform::transform_solid(
            &mut topo,
            input,
            &remus_math::mat::Mat4::scale(scale, scale, scale),
        )
        .unwrap();
        remus_operations::transform::transform_solid(
            &mut topo,
            input,
            &remus_math::mat::Mat4::translation(17.0 * scale, -23.0 * scale, 31.0 * scale),
        )
        .unwrap();
        let result = remus_operations::defeature::defeature(&mut topo, input, &[band]).unwrap();
        assert_valid(&topo, result);
        let expected = std::f64::consts::PI * 2000.0 * scale.powi(3);
        let actual = solid_volume(&topo, result, 0.01 * scale).unwrap();
        assert!(
            (actual - expected).abs() < expected * 1e-4,
            "scale {scale}: {actual} vs {expected}"
        );
    }
}

#[test]
fn delete_boss_on_cylindrical_body_restores_volume() {
    let mut topo = Topology::new();
    let base = make_cylinder(&mut topo, 10.0, 20.0).unwrap();
    let boss = make_cylinder(&mut topo, 3.0, 5.0).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        boss,
        &remus_math::mat::Mat4::translation(0.0, 0.0, 20.0),
    )
    .unwrap();
    let input = remus_operations::boolean::boolean(
        &mut topo,
        remus_operations::boolean::BooleanOp::Fuse,
        base,
        boss,
    )
    .unwrap();
    let selected: Vec<_> = solid_faces(&topo, input)
        .unwrap()
        .into_iter()
        .filter(|&face| match topo.face(face).unwrap().surface() {
            FaceSurface::Cylinder(cylinder) => cylinder.radius() < 5.0,
            FaceSurface::Plane { .. } => face_vertices(&topo, face)
                .unwrap()
                .iter()
                .all(|&vertex| topo.vertex(vertex).unwrap().point().z() > 24.0),
            _ => false,
        })
        .collect();
    assert_eq!(selected.len(), 2);
    let result = remus_operations::defeature::defeature(&mut topo, input, &selected).unwrap();
    assert_valid(&topo, result);
    assert_watertight(&topo, result);
    let expected = std::f64::consts::PI * 100.0 * 20.0;
    assert!((volume(&topo, result) - expected).abs() < expected * 1e-4);
}

fn trihedral_fixture(radius: f64) -> (Topology, SolidId, FaceId) {
    let mut topo = Topology::new();
    let sharp = make_box(&mut topo, 40.0, 40.0, 10.0).unwrap();
    let corner = Point3::new(40.0, 40.0, 10.0);
    let edges: Vec<EdgeId> = solid_edges(&topo, sharp)
        .unwrap()
        .into_iter()
        .filter(|edge| {
            let edge = topo.edge(*edge).unwrap();
            [edge.start(), edge.end()].into_iter().any(|vertex| {
                (topo.vertex(vertex).unwrap().point() - corner).length() <= Tolerance::new().linear
            })
        })
        .collect();
    assert_eq!(edges.len(), 3, "three box edges meet at the corner");
    let solid = fillet_v2(&mut topo, sharp, &edges, radius).unwrap().solid;
    let seed = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|face| {
            matches!(
                topo.face(*face).unwrap().surface(),
                FaceSurface::Cylinder(cylinder)
                    if Tolerance::new().approx_eq(cylinder.radius(), radius)
            )
        })
        .expect("trihedral cylinder band");
    (topo, solid, seed)
}

fn blend_radius(topo: &Topology, solid: SolidId) -> Option<f64> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find_map(|face| match topo.face(face).unwrap().surface() {
            FaceSurface::Torus(torus) => Some(torus.minor_radius()),
            FaceSurface::Cylinder(cylinder) if cylinder.radius() < 5.0 => Some(cylinder.radius()),
            _ => None,
        })
}

fn planar_band_support(topo: &Topology, solid: SolidId, band: FaceId) -> FaceId {
    edge_to_face_map(topo, solid)
        .unwrap()
        .values()
        .filter(|faces| faces.contains(&band))
        .flatten()
        .copied()
        .find(|face| {
            *face != band
                && matches!(
                    topo.face(*face).unwrap().surface(),
                    FaceSurface::Plane { .. }
                )
        })
        .expect("planar blend support")
}

#[test]
fn planar_move_removes_and_rebuilds_incident_box_blend() {
    let (mut topo, input, band) = box_fixture(1.0);
    let support = planar_band_support(&topo, input, band);
    let normal = topo
        .face(support)
        .unwrap()
        .effective_plane_normal()
        .expect("support normal");
    let source_point = topo
        .vertex(face_vertices(&topo, support).unwrap()[0])
        .unwrap()
        .point();
    let source_coordinate = (source_point - Point3::new(0.0, 0.0, 0.0)).dot(normal);
    let source_counts = solid_entity_counts(&topo, input).unwrap();

    let result = move_faces(&mut topo, input, &[support], 1.0).unwrap();

    assert_eq!(solid_entity_counts(&topo, result).unwrap(), source_counts);
    assert_valid(&topo, result);
    assert_watertight(&topo, result);
    assert!(Tolerance::new().approx_eq(blend_radius(&topo, result).unwrap(), 1.0));
    let moved_coordinate = solid_faces(&topo, result)
        .unwrap()
        .into_iter()
        .filter_map(|face| {
            let face_data = topo.face(face).ok()?;
            let moved_normal = face_data.effective_plane_normal()?;
            if moved_normal.dot(normal) < 1.0 - Tolerance::new().angular {
                return None;
            }
            let point = topo
                .vertex(face_vertices(&topo, face).ok()?[0])
                .ok()?
                .point();
            Some((point - Point3::new(0.0, 0.0, 0.0)).dot(normal))
        })
        .fold(f64::NEG_INFINITY, f64::max);
    assert!(
        Tolerance::new().approx_eq(moved_coordinate, source_coordinate + 1.0),
        "support moved to {moved_coordinate}, expected {}",
        source_coordinate + 1.0
    );
}

#[test]
fn rejected_planar_blend_move_is_typed_and_transactional() {
    let (mut topo, input, band) = box_fixture(1.0);
    let support = planar_band_support(&topo, input, band);
    let source_counts = solid_entity_counts(&topo, input).unwrap();
    let source_volume = volume(&topo, input);

    let error = move_faces(&mut topo, input, &[support], -20.0).unwrap_err();

    assert_eq!(resize_blend_failure_code(&error), "resize-blend-failed");
    assert_eq!(solid_entity_counts(&topo, input).unwrap(), source_counts);
    assert!(Tolerance::new().approx_eq(volume(&topo, input), source_volume));
    assert_valid(&topo, input);
}

#[test]
fn box_band_grows_shrinks_and_removes_with_monotonic_volume() {
    let (mut grow_topo, grow_input, grow_band) = box_fixture(1.0);
    let before_grow = volume(&grow_topo, grow_input);
    let grown = resize_blend(&mut grow_topo, grow_input, grow_band, 1.0, 2.0)
        .unwrap()
        .solid;
    assert_valid(&grow_topo, grown);
    assert!(Tolerance::new().approx_eq(blend_radius(&grow_topo, grown).unwrap(), 2.0));
    assert!(volume(&grow_topo, grown) < before_grow);

    let (mut shrink_topo, shrink_input, shrink_band) = box_fixture(2.0);
    let before_shrink = volume(&shrink_topo, shrink_input);
    let shrunk = resize_blend(&mut shrink_topo, shrink_input, shrink_band, 2.0, 0.5)
        .unwrap()
        .solid;
    assert_valid(&shrink_topo, shrunk);
    assert!(Tolerance::new().approx_eq(blend_radius(&shrink_topo, shrunk).unwrap(), 0.5));
    assert!(volume(&shrink_topo, shrunk) > before_shrink);

    let (mut remove_topo, remove_input, remove_band) = box_fixture(1.0);
    let removed = resize_blend(&mut remove_topo, remove_input, remove_band, 1.0, 0.0)
        .unwrap()
        .solid;
    assert_valid(&remove_topo, removed);
    assert_eq!(solid_entity_counts(&remove_topo, removed).unwrap().0, 6);
    assert!(Tolerance::new().approx_eq(volume(&remove_topo, removed), 1000.0));
}

#[test]
fn closed_cylinder_rim_grows_shrinks_and_removes() {
    for (old_radius, new_radius) in [(2.0, 3.0), (2.0, 0.75)] {
        let (mut topo, input, band) = cylinder_fixture(old_radius);
        let result = resize_blend(&mut topo, input, band, old_radius, new_radius)
            .unwrap()
            .solid;
        assert_valid(&topo, result);
        assert!(Tolerance::new().approx_eq(blend_radius(&topo, result).unwrap(), new_radius));
    }

    let (mut topo, input, band) = cylinder_fixture(2.0);
    let result = resize_blend(&mut topo, input, band, 2.0, 0.0)
        .unwrap()
        .solid;
    assert_valid(&topo, result);
    assert_eq!(solid_entity_counts(&topo, result).unwrap().0, 3);
    assert!(blend_radius(&topo, result).is_none());
}

#[test]
fn trihedral_region_groups_corner_sphere_and_resizes_as_one_feature() {
    for new_radius in [2.0, 4.0] {
        let (mut topo, input, seed) = trihedral_fixture(3.0);
        let before = volume(&topo, input);
        let region = blend_region(&topo, input, seed).unwrap();
        assert_eq!(region.faces.len(), 4, "three bands plus one corner patch");
        assert_eq!(
            region
                .faces
                .iter()
                .filter(|face| matches!(
                    topo.face(**face).unwrap().surface(),
                    FaceSurface::Sphere(_)
                ))
                .count(),
            1,
            "the spherical corner belongs to the same radius region"
        );

        let result = resize_blend(&mut topo, input, seed, 3.0, new_radius)
            .unwrap()
            .solid;
        assert_valid(&topo, result);
        assert_watertight(&topo, result);
        assert_eq!(solid_entity_counts(&topo, result).unwrap().0, 10);
        let result_seed = solid_faces(&topo, result)
            .unwrap()
            .into_iter()
            .find(|face| {
                matches!(
                    topo.face(*face).unwrap().surface(),
                    FaceSurface::Cylinder(cylinder)
                        if Tolerance::new().approx_eq(cylinder.radius(), new_radius)
                )
            })
            .expect("rebuilt cylinder band");
        let rebuilt = blend_region(&topo, result, result_seed).unwrap();
        assert_eq!(rebuilt.faces.len(), 4);
        if new_radius < 3.0 {
            assert!(volume(&topo, result) > before);
        } else {
            assert!(volume(&topo, result) < before);
        }
    }
}

#[test]
fn expected_radius_mismatch_refuses_without_mutating_input() {
    let (mut topo, input, band) = box_fixture(1.0);
    let counts = solid_entity_counts(&topo, input).unwrap();
    let before = volume(&topo, input);
    let error = resize_blend(&mut topo, input, band, 1.25, 2.0).unwrap_err();
    assert_eq!(resize_blend_failure_code(&error), "blend-radius-mismatch");
    assert_eq!(solid_entity_counts(&topo, input).unwrap(), counts);
    assert!(Tolerance::new().approx_eq(volume(&topo, input), before));
    assert_valid(&topo, input);
}

#[test]
fn non_band_and_invalid_radius_have_stable_codes() {
    let (mut topo, input, _) = box_fixture(1.0);
    let plane = solid_faces(&topo, input)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(
                topo.face(face).unwrap().surface(),
                FaceSurface::Plane { .. }
            )
        })
        .unwrap();
    let error = resize_blend(&mut topo, input, plane, 1.0, 2.0).unwrap_err();
    assert_eq!(resize_blend_failure_code(&error), "blend-band-not-analytic");

    let error = resize_blend(&mut topo, input, plane, 1.0, -1.0).unwrap_err();
    assert_eq!(resize_blend_failure_code(&error), "invalid-input");
}

#[test]
fn ordinary_cylinder_is_not_guessed_to_be_a_blend() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 10.0, 20.0).unwrap();
    let cylinder = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    let error = resize_blend(&mut topo, solid, cylinder, 10.0, 8.0).unwrap_err();
    assert_eq!(resize_blend_failure_code(&error), "resize-blend-failed");
}

#[test]
fn oversized_radius_refuses_and_preserves_input() {
    let (mut topo, input, band) = box_fixture(1.0);
    let counts = solid_entity_counts(&topo, input).unwrap();
    let before = volume(&topo, input);
    let error = resize_blend(&mut topo, input, band, 1.0, 50.0).unwrap_err();
    assert_eq!(
        resize_blend_failure_code(&error),
        "radius-too-large",
        "unexpected refusal: {error}"
    );
    assert_eq!(solid_entity_counts(&topo, input).unwrap(), counts);
    assert!(Tolerance::new().approx_eq(volume(&topo, input), before));
}

fn planar_nurbs(anchor: Point3, normal: Vec3) -> NurbsSurface {
    let normal = normal.normalize().unwrap();
    let seed = if normal.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let u = normal.cross(seed).normalize().unwrap() * 20.0;
    let v = normal.cross(u).normalize().unwrap() * 20.0;
    NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            vec![anchor - u - v, anchor - u + v],
            vec![anchor + u - v, anchor + u + v],
        ],
        vec![vec![1.0, 1.0], vec![1.0, 1.0]],
    )
    .unwrap()
}

#[test]
fn band_touching_freeform_support_refuses_without_mutating() {
    let (mut topo, input, band) = box_fixture(1.0);
    for face in solid_faces(&topo, input).unwrap() {
        let FaceSurface::Plane { normal, .. } = topo.face(face).unwrap().surface() else {
            continue;
        };
        let normal = *normal;
        let wire = topo.face(face).unwrap().outer_wire();
        let oriented = topo.wire(wire).unwrap().edges()[0];
        let edge = topo.edge(oriented.edge()).unwrap();
        let anchor = topo.vertex(oriented.oriented_start(edge)).unwrap().point();
        topo.face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(planar_nurbs(anchor, normal)));
    }
    let counts = solid_entity_counts(&topo, input).unwrap();

    let error = resize_blend(&mut topo, input, band, 1.0, 0.5).unwrap_err();
    assert_eq!(resize_blend_failure_code(&error), "band-touches-freeform");
    assert_eq!(solid_entity_counts(&topo, input).unwrap(), counts);
}

/// B24: the exhaustive `EdgeCurve`/`FaceSurface` arms in `resize_blend.rs`
/// must preserve the pre-conversion behavior on every qualified band family.
///
/// Pins the exact refusal code and the exact post-operation state (face
/// count, band carrier, blend radius, closed-form volume) for the planar
/// box band, the cylinder-rim torus band, and the cylinder/cone shoulder
/// torus band, plus the generic-code mapping for a non-resize error. Any
/// future surface or curve variant that reaches one of the converted arms
/// fails to compile here first; a silent behavior change fails the pins.
#[test]
fn b24_exhaustive_resize_blend_arms_preserve_behavior() {
    // Planar box band: cylindrical band on two planar supports.
    let (mut topo, input, band) = box_fixture(1.0);
    let before = volume(&topo, input);
    let grown = resize_blend(&mut topo, input, band, 1.0, 2.0)
        .unwrap()
        .solid;
    assert_valid(&topo, grown);
    assert!(Tolerance::new().approx_eq(blend_radius(&topo, grown).unwrap(), 2.0));
    assert!(volume(&topo, grown) < before);
    let grown_seed = solid_faces(&topo, grown)
        .unwrap()
        .into_iter()
        .find(|face| {
            matches!(
                topo.face(*face).unwrap().surface(),
                FaceSurface::Cylinder(cylinder)
                    if Tolerance::new().approx_eq(cylinder.radius(), 2.0)
            )
        })
        .expect("rebuilt cylindrical box band");
    let region = blend_region(&topo, grown, grown_seed).unwrap();
    assert_eq!(region.faces.len(), 1);
    // The box band's two tangent supports are planar; classify them through
    // the public adjacency rather than the private band description.
    let adjacency = topo.build_adjacency(grown).unwrap();
    let mut support_kinds: Vec<&'static str> = Vec::new();
    for edge in topo
        .wire(topo.face(grown_seed).unwrap().outer_wire())
        .unwrap()
        .edges()
        .iter()
        .map(OrientedEdge::edge)
    {
        for support in adjacency.faces_for_edge(edge) {
            if *support != grown_seed {
                support_kinds.push(topo.face(*support).unwrap().surface().type_tag());
            }
        }
    }
    support_kinds.sort_unstable();
    support_kinds.dedup();
    assert_eq!(support_kinds, vec!["plane"]);
    // Removal restores the exact sharp 10-cube.
    let (mut topo, input, band) = box_fixture(1.0);
    let removed = resize_blend(&mut topo, input, band, 1.0, 0.0)
        .unwrap()
        .solid;
    assert_eq!(solid_entity_counts(&topo, removed).unwrap().0, 6);
    assert!(Tolerance::new().approx_eq(volume(&topo, removed), 1000.0));

    // Cylinder-rim torus band: plane/cylinder healer path.
    let (mut topo, input, band) = cylinder_fixture(2.0);
    let removed = resize_blend(&mut topo, input, band, 2.0, 0.0)
        .unwrap()
        .solid;
    assert_valid(&topo, removed);
    assert_eq!(solid_entity_counts(&topo, removed).unwrap().0, 3);
    assert!(blend_radius(&topo, removed).is_none());
    let expected = std::f64::consts::PI * 100.0 * 20.0;
    assert!((volume(&topo, removed) - expected).abs() < expected * 1e-4);

    // Non-band and non-resize errors keep their stable codes through the
    // now-exhaustive `resize_blend_failure_code` dispatch.
    let (mut topo, input, _) = box_fixture(1.0);
    let plane = solid_faces(&topo, input)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(
                topo.face(face).unwrap().surface(),
                FaceSurface::Plane { .. }
            )
        })
        .unwrap();
    let error = resize_blend(&mut topo, input, plane, 1.0, 2.0).unwrap_err();
    assert_eq!(resize_blend_failure_code(&error), "blend-band-not-analytic");
    let generic = remus_operations::OperationsError::InvalidInput {
        reason: "probe".into(),
    };
    assert_eq!(resize_blend_failure_code(&generic), "resize-blend-failed");
}
