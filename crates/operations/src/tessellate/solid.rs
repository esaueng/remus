// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Solid-level tessellation orchestration.

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::nurbs::projection::SurfaceSeedGrid as SeedGrid;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::ShellId;
use remus_topology::solid::SolidId;
use remus_topology::{BodyClass, BodyId};

use super::PointMergeMap;
use super::TriangleMesh;
use super::boundary_plan::{BoundaryPlan, BoundaryRefinementRequest, SampleChains, SampleParams};
use super::cone_chart::chart_face;
use super::edge_sampling::{
    circle_param_range, sample_edge, sample_edge_with_params, segments_for_chord_deviation_a,
};
use super::face_cache::{self, RetentionClass};
use super::mesh_ops::fill_sub_deflection_triangular_gaps;
use super::nonplanar::torus_region::{FaceLoops, covers_left_of, mesh_torus_region};
use super::nonplanar::{
    BandOutcome, StalledRims, revolution_band_shared, tessellate_cone_apex_fan_shared,
    tessellate_converted_wall_band_shared, tessellate_latitude_band_shared,
    tessellate_narrow_ruled_band_shared, tessellate_nonplanar_cdt_filled,
    tessellate_nonplanar_snap, tessellate_nurbs_blend_band_shared,
    tessellate_nurbs_pole_cap_shared, tessellate_sphere_cap_shared, tessellate_torus_notch_band,
    tessellate_torus_two_rim_band,
};
use super::nurbs::{compute_angular_range, compute_v_param_range};
use super::planar::{
    cdt_triangulate_simple, project_by_normal, remove_closing_duplicate_global,
    remove_closing_duplicate_ids, run_planar_cdt, tessellate_planar_shared_with_holes,
    unproject_point,
};
use super::reuse;
use super::shared_chord::{FaceTriangles, split_shared_interior_chords};
use super::{BodyShells, MERGE_GRID, point_merge_key};

#[cfg(test)]
mod open_circle_tests;

const MAX_PLANAR_CONTACT_CANDIDATE_PAIRS: usize = 4_000_000;

/// Synchronize a qualified cylinder-rim arc to the face's angular step.
/// Giving every piece of a partition the full-turn count multiplies rim
/// density by the number of pieces and can exhaust a neighbour's grid budget.
/// The edge's own chord/angle sampler remains the lower bound at the caller.
fn coaxial_rim_grid_sample_count(
    surface: &FaceSurface,
    circle: &remus_math::curves::Circle3D,
    face_span: f64,
    face_segments: usize,
    native: (f64, f64),
) -> Option<usize> {
    let FaceSurface::Cylinder(cylinder) = surface else {
        return None;
    };
    let tolerance = remus_math::tolerance::Tolerance::new();
    let offset = circle.center() - cylinder.origin();
    let radial = offset - cylinder.axis() * offset.dot(cylinder.axis());
    let span = (native.1 - native.0).abs();
    if ![span, face_span, radial.length()]
        .into_iter()
        .all(f64::is_finite)
        || face_span <= 0.0
        || span <= 0.0
        || span > face_span + tolerance.angular
        || face_span > std::f64::consts::TAU + tolerance.angular
        || circle.normal().cross(cylinder.axis()).length() > tolerance.angular
        || radial.length() > tolerance.linear
        || (circle.radius() - cylinder.radius()).abs() > tolerance.linear
    {
        return None;
    }
    #[allow(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss
    )]
    let segments = (face_segments as f64 * (span / face_span).min(1.0)).ceil() as usize;
    Some(segments.max(1) + 1)
}

/// Fractional synchronization is safe only for the structured complete-band
/// path. CDT and stepped boundaries retain their established denser samples.
/// This predicate declines unresolved domains without changing error timing.
fn has_complete_circular_cylinder_rims(topo: &Topology, face: &remus_topology::face::Face) -> bool {
    let FaceSurface::Cylinder(cylinder) = face.surface() else {
        return false;
    };
    if !face.inner_wires().is_empty() {
        return false;
    }
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    if !wire.is_closed() {
        return false;
    }
    let tolerance = remus_math::tolerance::Tolerance::new();
    let mut curved = Vec::new();
    let mut levels = Vec::<f64>::new();
    let mut seen = remus_math::det_hash::DetHashSet::default();
    let mut seam = None;
    let mut seam_directions = Vec::new();
    for oriented in wire.edges() {
        let Ok(edge) = topo.edge(oriented.edge()) else {
            return false;
        };
        match edge.curve() {
            EdgeCurve::Circle(circle) => {
                let Some(native) = edge.trim() else {
                    return false;
                };
                if coaxial_rim_grid_sample_count(
                    face.surface(),
                    circle,
                    std::f64::consts::TAU,
                    1,
                    native,
                )
                .is_none()
                    || (edge.start() == edge.end()
                        && ((native.1 - native.0).abs() - std::f64::consts::TAU).abs()
                            > tolerance.angular)
                {
                    return false;
                }
                let level = (circle.center() - cylinder.origin()).dot(cylinder.axis());
                if !level.is_finite() {
                    return false;
                }
                if !levels
                    .iter()
                    .any(|&existing| (existing - level).abs() <= tolerance.linear)
                {
                    levels.push(level);
                    if levels.len() > 2 {
                        return false;
                    }
                }
                if seen.insert(oriented.edge().index()) {
                    curved.push((oriented.edge().index(), edge.start(), edge.end()));
                }
            }
            EdgeCurve::Line => {
                if seam.is_some_and(|existing| existing != oriented.edge()) {
                    return false;
                }
                seam = Some(oriented.edge());
                seam_directions.push(oriented.is_forward());
                if seam_directions.len() > 2 {
                    return false;
                }
                let (Ok(start), Ok(end)) = (topo.vertex(edge.start()), topo.vertex(edge.end()))
                else {
                    return false;
                };
                let deviation = (end.point() - start.point())
                    .cross(cylinder.axis())
                    .length();
                if !deviation.is_finite() || deviation > tolerance.linear {
                    return false;
                }
            }
            EdgeCurve::Ellipse(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return false,
        }
    }
    if levels.len() != 2 || seam_directions.len() != 2 || seam_directions[0] == seam_directions[1] {
        return false;
    }
    matches!(
        super::rim_chain::collect_full_turn_rim_cycles(
            topo,
            &curved,
            &|point| cylinder.project_point(point).0,
            2
        ),
        Ok(Some(_))
    )
}

fn add_planar_contact_work(
    total: &mut usize,
    line_count: usize,
    sample_count: usize,
) -> Result<(), crate::OperationsError> {
    *total = total.saturating_add(line_count.saturating_mul(sample_count));
    if *total > MAX_PLANAR_CONTACT_CANDIDATE_PAIRS {
        return Err(crate::OperationsError::InvalidInput {
            reason: "planar edge-contact refinement exceeds its work budget".into(),
        });
    }
    Ok(())
}

#[cfg(test)]
mod contact_budget_tests {
    use super::{MAX_PLANAR_CONTACT_CANDIDATE_PAIRS, add_planar_contact_work};
    use crate::OperationsError;

    #[test]
    fn planar_contact_budget_rejects_excess_and_overflow() {
        let mut work = 0;
        assert!(
            add_planar_contact_work(&mut work, 4_000, 1_000).is_ok(),
            "the documented candidate budget should remain available"
        );
        assert_eq!(work, MAX_PLANAR_CONTACT_CANDIDATE_PAIRS);
        assert!(matches!(
            add_planar_contact_work(&mut work, 1, 1),
            Err(OperationsError::InvalidInput { .. })
        ));

        let mut overflow_work = 0;
        assert!(matches!(
            add_planar_contact_work(&mut overflow_work, usize::MAX, 2),
            Err(OperationsError::InvalidInput { .. })
        ));
    }
}

#[cfg(test)]
mod rim_density_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::cast_precision_loss)]
    use super::*;
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::CylindricalSurface;
    use std::f64::consts::TAU;

    #[test]
    fn split_cylinder_rims_keep_chord_accuracy_without_full_turn_density_per_piece() {
        for scale in [0.001_f64, 1.0, 1000.0] {
            let center = Point3::new(7.0 * scale, -3.0 * scale, 2.0 * scale);
            let axis = Vec3::new(1.0, 2.0, 3.0).normalize().unwrap();
            let surface =
                FaceSurface::Cylinder(CylindricalSurface::new(center, axis, scale).unwrap());
            let circle = Circle3D::new(center + axis * scale, axis, scale).unwrap();
            let deflection = 0.00001 * scale;
            let full = segments_for_chord_deviation_a(scale, TAU, deflection, 0.35, false);
            assert_eq!(
                coaxial_rim_grid_sample_count(&surface, &circle, TAU, full, (0.0, TAU)),
                Some(full + 1)
            );
            for parts in [4, 8, 16, 32] {
                for direction in [-1.0, 1.0] {
                    let span = direction * TAU / f64::from(parts);
                    let count =
                        coaxial_rim_grid_sample_count(&surface, &circle, TAU, full, (0.0, span))
                            .unwrap();
                    assert!((count - 1) * parts as usize <= full + parts as usize);
                    let step = span / (count - 1) as f64;
                    let start = circle.evaluate(0.0);
                    let end = circle.evaluate(step);
                    let chord_middle = start + (end - start) * 0.5;
                    assert!((circle.evaluate(step * 0.5) - chord_middle).length() <= deflection);
                }
            }
        }
    }

    #[test]
    fn complete_band_admission_declines_unresolved_native_domains() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_cylinder(&mut topo, 2.0, 3.0).unwrap();
        let face_id = remus_topology::explorer::solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Cylinder(_)))
            .unwrap();
        let face = topo.face(face_id).unwrap().clone();
        assert!(has_complete_circular_cylinder_rims(&topo, &face));
        let edge_id = topo
            .wire(face.outer_wire())
            .unwrap()
            .edges()
            .iter()
            .map(remus_topology::wire::OrientedEdge::edge)
            .find(|&edge| matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(_)))
            .unwrap();
        for trim in [None, Some((0.0, f64::NAN)), Some((0.0, 1.0))] {
            let mut changed = topo.clone();
            changed.edge_mut(edge_id).unwrap().set_trim(trim);
            assert!(!has_complete_circular_cylinder_rims(&changed, &face));
        }
    }

    #[test]
    fn unqualified_rim_density_keeps_existing_dispatch() {
        let center = Point3::new(0.0, 0.0, 0.0);
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let surface = FaceSurface::Cylinder(CylindricalSurface::new(center, axis, 1.0).unwrap());
        let circle = Circle3D::new(center, axis, 1.0).unwrap();
        for changed in [
            Circle3D::new(Point3::new(0.1, 0.0, 0.0), axis, 1.0).unwrap(),
            Circle3D::new(center, Vec3::new(1.0, 0.0, 0.0), 1.0).unwrap(),
            Circle3D::new(center, axis, 1.1).unwrap(),
        ] {
            assert!(
                coaxial_rim_grid_sample_count(&surface, &changed, TAU, 100, (0.0, 1.0)).is_none()
            );
        }
        for (face_span, native) in [
            (0.0, (0.0, 1.0)),
            (TAU, (0.0, 0.0)),
            (TAU, (0.0, f64::NAN)),
            (TAU, (0.0, 2.0 * TAU)),
            (f64::NAN, (0.0, 1.0)),
        ] {
            assert!(
                coaxial_rim_grid_sample_count(&surface, &circle, face_span, 100, native).is_none()
            );
        }
        let plane = FaceSurface::Plane {
            normal: axis,
            d: 0.0,
        };
        assert!(coaxial_rim_grid_sample_count(&plane, &circle, TAU, 100, (0.0, 1.0)).is_none());
    }
}

fn has_trimmed_same_sphere_neighbor<V>(
    topo: &Topology,
    face_id: FaceId,
    edge_face_map: &std::collections::BTreeMap<usize, V>,
) -> Result<bool, crate::OperationsError>
where
    V: std::ops::Deref<Target = [FaceId]>,
{
    let face = topo.face(face_id)?;
    let FaceSurface::Sphere(sphere) = face.surface() else {
        return Ok(false);
    };
    if !face.inner_wires().is_empty() {
        return Ok(false);
    }

    let tol = remus_math::tolerance::Tolerance::new().linear;
    let wire = topo.wire(face.outer_wire())?;
    for oriented_edge in wire.edges() {
        let Some(neighbors) = edge_face_map.get(&oriented_edge.edge().index()) else {
            continue;
        };
        for &neighbor_id in &**neighbors {
            if neighbor_id == face_id {
                continue;
            }
            let neighbor = topo.face(neighbor_id)?;
            let FaceSurface::Sphere(other) = neighbor.surface() else {
                continue;
            };
            let centers_match = (other.center() - sphere.center()).length_squared() < tol * tol;
            if neighbor.inner_wires().len() == 1
                && (other.radius() - sphere.radius()).abs() < tol
                && centers_match
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

fn is_analytic_sphere(
    topo: &Topology,
    faces: &[FaceId],
    deflection: f64,
    angular_tol: f64,
) -> Result<bool, crate::OperationsError> {
    if faces.len() != 2 {
        return Ok(false);
    }
    let a = topo.face(faces[0])?;
    let b = topo.face(faces[1])?;
    let (FaceSurface::Sphere(sa), FaceSurface::Sphere(sb)) = (a.surface(), b.surface()) else {
        return Ok(false);
    };
    for face in [a, b] {
        if super::nonplanar::analytic_sphere_equator_direction(topo, face)?.is_none()
            && !(super::face::sphere_display_grid_stays_apart(sa.radius(), deflection, angular_tol)
                && super::nonplanar::has_straight_sphere_equator(topo, face)?)
        {
            return Ok(false);
        }
    }
    if !super::face::sphere_display_grid_is_fine(sa.radius(), deflection, angular_tol) {
        return Ok(false);
    }
    // The independent hemisphere grids must agree exactly. Even an in-tolerance
    // radius change can cross a chord-count rounding boundary.
    if sa.center() != sb.center()
        || sa.radius().to_bits() != sb.radius().to_bits()
        || sa.x_axis() != sb.x_axis()
        || sa.y_axis() != sb.y_axis()
        || sa.z_axis() != sb.z_axis()
    {
        return Ok(false);
    }
    let wa = topo.wire(a.outer_wire())?.edges();
    let wb = topo.wire(b.outer_wire())?.edges();
    if wa.len() != wb.len() {
        return Ok(false);
    }
    let uses: DetHashMap<_, _> = wa.iter().map(|e| (e.edge(), e.is_forward())).collect();
    Ok(uses.len() == wa.len()
        && wb
            .iter()
            .all(|e| uses.get(&e.edge()) == Some(&!e.is_forward())))
}

/// Tessellate all faces of a solid into a single watertight triangle mesh.
///
/// Unlike per-face `tessellate()`, this function coordinates tessellation across
/// all faces of the solid by pre-computing shared edge tessellations. When two
/// faces share an edge, the edge is tessellated once and both faces receive
/// identical vertices along that boundary -- eliminating cracks between adjacent
/// faces and producing a guaranteed 2-manifold mesh.
///
/// # Algorithm
///
/// Based on Stoger & Kurka (2003), "Watertight Tessellation of B-rep NURBS
/// CAD-Models Using Connectivity Information":
///
/// 1. Build edge-to-face adjacency map from the solid's topology.
/// 2. Tessellate each unique edge once, producing a shared polyline.
/// 3. For each face, tessellate using cached edge points as boundary vertices.
/// 4. Merge all per-face meshes into a single mesh with shared boundary vertices.
///
/// # Errors
///
/// Returns an error if any topology lookup or face tessellation fails.
pub fn tessellate_solid(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    tessellate_solid_with_tolerance(
        topo,
        solid,
        deflection,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
    )
}

/// Tessellate a solid at a density safe for mesh-boolean co-refinement.
///
/// Identical to [`tessellate_solid_with_tolerance`] except circular edges keep
/// the curvature floor: the mesh boolean's robustness depends on the denser
/// floored circle sampling, independent of the display deflection cap.
///
/// # Errors
///
/// Returns an error if any topology lookup or face tessellation fails.
pub fn tessellate_solid_for_boolean(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    angular_tol: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    tessellate_solid_core(
        topo,
        solid,
        deflection,
        angular_tol,
        false,
        true,
        RetentionClass::Quantity,
    )
    .map(|(mesh, _, _)| mesh)
}

/// [`tessellate_solid_for_boolean`] with each triangle's face: the index,
/// into [`remus_topology::explorer::solid_faces`] of `solid`, of the face
/// that made it. The mesh is the untracked one bit for bit (attribution is
/// a side list the pipeline carries along, never read to build the mesh).
///
/// # Errors
///
/// Exactly the errors of [`tessellate_solid_for_boolean`].
pub fn tessellate_solid_for_boolean_with_faces(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    angular_tol: f64,
) -> Result<(TriangleMesh, Vec<u32>), crate::OperationsError> {
    tessellate_solid_core(
        topo,
        solid,
        deflection,
        angular_tol,
        true,
        true,
        RetentionClass::Quantity,
    )
    .map(|(mesh, faces, _)| (mesh, faces.unwrap_or_default()))
}

/// Tessellate a solid with explicit linear and angular tolerances.
///
/// `angular_tol` (radians) caps the per-segment tangent turn; pass `0.0` to
/// disable the angular criterion (linear-only, backward-compatible) path.
///
/// # Errors
///
/// Returns an error if any topology lookup or face tessellation fails.
pub fn tessellate_solid_with_tolerance(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    angular_tol: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    tessellate_solid_core(
        topo,
        solid,
        deflection,
        angular_tol,
        false,
        false,
        RetentionClass::Display,
    )
    .map(|(mesh, _, _)| mesh)
}

/// Tessellate for analysis or export without displacing cached display meshes.
///
/// Produces the same positions, indices, and normals as
/// [`tessellate_solid_with_tolerance`] at the same tolerances. Only cache
/// retention differs: these captures share the quantity class with internal
/// measurement and boolean meshes.
///
/// # Errors
/// Returns an error if any topology lookup or face tessellation fails.
pub fn tessellate_solid_for_analysis(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    angular_tol: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    tessellate_solid_core(
        topo,
        solid,
        deflection,
        angular_tol,
        false,
        false,
        RetentionClass::Quantity,
    )
    .map(|(mesh, _, _)| mesh)
}

/// The quantity path reads positions and indices, never shading normals.
/// Skip only boundary normal reconstruction: welding, dedupe and gap fill
/// depend exclusively on positions/indices and retain their usual policy.
/// Face meshes remain compatible with the display cache; uncached normals
/// stay Unknown and a later display replay computes them normally.
pub fn tessellate_solid_for_measurement(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    tessellate_faces_core(
        topo,
        &faces,
        Some(&BodyShells::of_solid(solid)),
        deflection,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
        MeshBoundaryMode::ClosedMeasurement,
        false,
        false,
        RetentionClass::Quantity,
    )
    .map(|(mesh, _, _)| mesh)
}

/// Trimmed tessellation of one face for measurement.
///
/// Runs the shared-edge-pool pipeline over just `face`, so the mesh honours
/// the face's outer and inner wires. The standalone per-face mesher
/// ([`super::tessellate`]) skins a NURBS face's whole carrier instead and
/// refuses inner wires. The face's own boundary stays open (no weld or gap
/// fill), and, as in [`tessellate_solid_for_measurement`], no shading
/// normals are reconstructed.
///
/// # Errors
///
/// Returns an error if a topology lookup or the face tessellation fails.
pub fn tessellate_face_for_measurement(
    topo: &Topology,
    face: FaceId,
    deflection: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    tessellate_faces_core(
        topo,
        &[face],
        None,
        deflection,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
        MeshBoundaryMode::OpenMeasurement,
        false,
        false,
        RetentionClass::Quantity,
    )
    .map(|(mesh, _, _)| mesh)
}

/// A torus face that is a periodic band, a piece of the tube between two
/// cuts across it, meshed alone by the band mesher the solid path takes for
/// it ([`tessellate_torus_notch_band`]), on the face's own boundary plan.
///
/// The band's two boundary loops each wind the tube once and the ring not at
/// all, so in the chart one of them is a hole that winds a period: the chart
/// triangulation cannot bound it and refuses it, though the face is sound.
/// The face qualifies only when it has exactly one inner wire, and the shared
/// samples of each wire, read in the order the wire runs them, step strictly
/// one way round the tube (so the mesher's tube-sorted rings are the wires'
/// own chains) through one whole turn, the two loops opposite ways (they bound
/// one band), with no net turn round the ring. `None` for any other face, and
/// when the mesher declines: the caller keeps its chart path and its refusals.
pub(super) fn tessellate_torus_band_face(
    topo: &Topology,
    face_id: FaceId,
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
) -> Result<Option<TriangleMesh>, crate::OperationsError> {
    use std::f64::consts::{PI, TAU};
    let face = topo.face(face_id)?;
    let FaceSurface::Torus(torus) = face.surface() else {
        return Ok(None);
    };
    let [inner] = face.inner_wires() else {
        return Ok(None);
    };
    if torus.major_radius() <= torus.minor_radius() {
        return Ok(None);
    }
    for id in [face.outer_wire(), *inner] {
        let wire = topo.wire(id)?;
        if !wire.is_closed() {
            return Ok(None);
        }
        let edges = wire.edges();
        for (oe, next) in edges.iter().zip(edges.iter().cycle().skip(1)) {
            if oe.oriented_end(topo.edge(oe.edge())?)
                != next.oriented_start(topo.edge(next.edge())?)
            {
                return Ok(None);
            }
        }
    }
    // A non-band face may still admit the existing chart triangulation
    // even when it cannot use the shared boundary plan.
    let Ok(mut plan) = single_face_plan(topo, face_id, deflection, angular_tol, circle_floor)
    else {
        return Ok(None);
    };

    // Net turns (round the ring, round the tube) of one wire's samples, or
    // `None` when a step does not go the same way round the tube as the
    // others (a step within rounding of zero included).
    let turns = |wire_id| -> Result<Option<(f64, f64)>, crate::OperationsError> {
        let wrap = |d: f64| d - TAU * ((d + PI) / TAU).floor();
        let mut gids: Vec<u32> = Vec::new();
        for oe in topo.wire(wire_id)?.edges() {
            let Some(chain) = plan.edge_chains.get(&oe.edge().index()) else {
                return Ok(None);
            };
            if oe.is_forward() {
                gids.extend(chain.iter().copied());
            } else {
                gids.extend(chain.iter().rev().copied());
            }
        }
        gids.dedup();
        if gids.len() > 1 && gids.first() == gids.last() {
            gids.pop();
        }
        if gids.len() < 3 {
            return Ok(None);
        }
        let uv: Vec<(f64, f64)> = gids
            .iter()
            .map(|&g| torus.project_point(plan.merged.positions[g as usize]))
            .collect();
        let (mut ring, mut tube, mut sign) = (0.0, 0.0, 0.0_f64);
        for (i, &(u, v)) in uv.iter().enumerate() {
            let (nu, nv) = uv[(i + 1) % uv.len()];
            let dv = wrap(nv - v);
            if dv == 0.0 || dv * sign < 0.0 {
                return Ok(None);
            }
            sign = dv.signum();
            tube += dv;
            ring += wrap(nu - u);
        }
        Ok(Some((ring, tube)))
    };
    let (Some(outer), Some(inner)) = (turns(face.outer_wire())?, turns(*inner)?) else {
        return Ok(None);
    };
    let whole_turn = |t: f64| (t.abs() - TAU).abs() <= 1e-6;
    if !(whole_turn(outer.1)
        && whole_turn(inner.1)
        && outer.1 * inner.1 < 0.0
        && outer.0.abs() <= 1e-6
        && inner.0.abs() <= 1e-6)
    {
        return Ok(None);
    }
    if !tessellate_torus_notch_band(
        topo,
        face,
        deflection,
        angular_tol,
        &plan.edge_chains,
        &mut plan.merged,
        &mut plan.point_to_global,
    )? {
        return Ok(None);
    }
    Ok(Some(plan.merged))
}

/// A torus face of `body` meshed alone from its loops, where `mesh` is not that
/// of the face.
///
/// On its own boundary plan and wound along the carrier's outward normal, by
/// [`mesh_torus_region`]. `None` when `mesh` is the face's, or the loops mesh
/// nothing that closes on them.
pub(super) fn mend_lone_torus_mesh(
    topo: &Topology,
    body: &BodyShells,
    face_id: FaceId,
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
    mesh: Option<&TriangleMesh>,
) -> Result<Option<TriangleMesh>, crate::OperationsError> {
    let face = topo.face(face_id)?;
    let FaceSurface::Torus(torus) = face.surface() else {
        return Ok(None);
    };
    let Ok(mut plan) = single_face_plan(topo, face_id, deflection, angular_tol, circle_floor)
    else {
        return Ok(None);
    };
    let Some(loops) = FaceLoops::read(topo, face, &plan.edge_chains)? else {
        return Ok(None);
    };
    let merged = &mut plan.merged;
    let covers = |left: bool| {
        mesh.is_some_and(|mesh| {
            covers_left_of(
                torus,
                &loops.wound(left),
                &merged.positions,
                mesh,
                deflection,
            )
        })
    };
    let told = match body.told_left(topo, face_id)? {
        None => loops.told_side(torus, &merged.positions),
        told => told,
    };
    // As in `mend_torus_mesh`: the side is never assumed over a mesh of it.
    let kept = if let Some(left) = told {
        covers(left)
    } else {
        let untold = !body.is_solid() && mesh.is_some_and(|mesh| !mesh.indices.is_empty());
        untold || covers(true) || covers(false)
    };
    if kept {
        return Ok(None);
    }
    let left = match told {
        Some(left) => left,
        None => body.winds_left(topo, face_id)?,
    };
    let sound = mesh_torus_region(torus, &loops.wound(left), deflection, angular_tol, merged)
        && loops.covered_side(torus, &merged.positions, 0, &merged.indices, 0.0) == Some(left);
    Ok(sound.then_some(plan.merged))
}

/// The boundary plan of one face on its own.
fn single_face_plan(
    topo: &Topology,
    face_id: FaceId,
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
) -> Result<BoundaryPlan, crate::OperationsError> {
    let faces = [face_id];
    let edge_face_map = remus_topology::explorer::edge_to_face_map_for_faces(topo, &faces)?;
    let edge_indices: Vec<usize> = edge_face_map.keys().copied().collect();
    build_boundary_plan(
        topo,
        &edge_face_map,
        &faces,
        &edge_indices,
        None,
        deflection,
        angular_tol,
        circle_floor,
        None,
    )
}

/// Tessellate a first-class sheet body into a merged, boundary-preserving
/// triangle mesh using the default angular tolerance.
///
/// Unlike solid tessellation, an open mesh boundary is expected and is not
/// filled or reported as a failure.
///
/// # Errors
///
/// Returns an error if the shell is not tagged as a sheet body or any face
/// tessellation fails.
pub fn tessellate_sheet(
    topo: &Topology,
    sheet: ShellId,
    deflection: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    tessellate_sheet_with_tolerance(
        topo,
        sheet,
        deflection,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
    )
}

/// Tessellate a first-class sheet body with explicit linear and angular
/// tolerances.
///
/// # Errors
///
/// Returns an error if the shell is not tagged as a sheet body or any face
/// tessellation fails.
pub fn tessellate_sheet_with_tolerance(
    topo: &Topology,
    sheet: ShellId,
    deflection: f64,
    angular_tol: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    let actual = topo.body_class_of(BodyId::Shell(sheet))?;
    if actual != BodyClass::Sheet {
        return Err(crate::OperationsError::BodyClassOperationUnsupported {
            operation: "sheet tessellation",
            actual: actual.as_str(),
        });
    }
    let faces = topo.shell(sheet)?.faces().to_vec();
    tessellate_faces_core(
        topo,
        &faces,
        Some(&BodyShells::of_faces(&faces)),
        deflection,
        angular_tol,
        MeshBoundaryMode::OpenSheet,
        false,
        false,
        RetentionClass::Display,
    )
    .map(|(mesh, _, _)| mesh)
}

/// Watertight tessellation of a closed face set that is not itself a solid:
/// one edge-connected component of a solid's shell.
///
/// Runs the same shared-edge-pool pipeline as [`tessellate_solid_with_tolerance`]
/// over just `faces`, so every face mesh honours its trim. The standalone
/// per-face mesher (`tessellate_with_uvs`) skins a trimmed cone wall's whole
/// parametric rectangle instead, which is no surface to ray-cast or clash
/// against (B53).
pub fn tessellate_closed_face_set(
    topo: &Topology,
    faces: &[FaceId],
    deflection: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    tessellate_faces_core(
        topo,
        faces,
        Some(&BodyShells::of_faces(faces)),
        deflection,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
        MeshBoundaryMode::ClosedSolid,
        false,
        false,
        RetentionClass::Quantity,
    )
    .map(|(mesh, _, _)| mesh)
}

/// Tessellate any currently supported body class.
///
/// Solid and sheet bodies are supported. Wire bodies refuse typed rather than
/// producing an empty surface mesh.
///
/// # Errors
///
/// Returns a typed unsupported-body error for wire bodies, or propagates
/// topology and tessellation failures.
pub fn tessellate_body_with_tolerance(
    topo: &Topology,
    body: BodyId,
    deflection: f64,
    angular_tol: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    match body {
        BodyId::Solid(solid) => {
            tessellate_solid_with_tolerance(topo, solid, deflection, angular_tol)
        }
        BodyId::Shell(sheet) => {
            tessellate_sheet_with_tolerance(topo, sheet, deflection, angular_tol)
        }
        BodyId::Wire(wire) => {
            let actual = topo.body_class_of(BodyId::Wire(wire))?;
            Err(crate::OperationsError::BodyClassOperationUnsupported {
                operation: "body tessellation",
                actual: actual.as_str(),
            })
        }
    }
}

/// Watertight solid tessellation with per-face triangle grouping.
///
/// Runs the same shared-edge-pool pipeline as [`tessellate_solid_with_tolerance`],
/// then reorders triangles so each face's triangles are contiguous. Returns the
/// mesh plus `face_offsets`: one entry per face of
/// `explorer::solid_faces(topo, solid)` (in that order, including empty groups)
/// where `face_offsets[i]` is the start offset into `mesh.indices` for face `i`,
/// plus a final sentinel equal to `mesh.indices.len()`.
///
/// # Errors
///
/// Returns an error if any topology lookup or face tessellation fails.
pub fn tessellate_solid_grouped_with_tolerance(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    angular_tol: f64,
) -> Result<(TriangleMesh, Vec<u32>), crate::OperationsError> {
    grouped_mesh(
        topo,
        solid,
        deflection,
        angular_tol,
        MeshBoundaryMode::ClosedSolid,
    )
}

/// Face-grouped mesh with fewer triangles, **for display only**.
///
/// As [`tessellate_solid_grouped_with_tolerance`], but a cylinder wall whose
/// trim crosses its rulings (cut by another cylinder or a slant plane, or with
/// a stepped rim) is laid out along them, and a spline wall straight between
/// two level rims takes only the rows its twist and its rims' samples need.
/// That takes a tenth to a hundredth of the triangles the default gives such a
/// wall. Every other face is meshed as by default.
///
/// The mesh is closed and each face keeps its orientation. These cylinder walls
/// stay within `deflection`, and the spline walls as near to it as by default.
/// They pay for the smaller count, though:
///
/// * their triangles are long and thin, most with an angle of a degree or two;
/// * they use the whole deflection where the default stays far inside it, so
///   areas and volumes summed over the mesh are several times farther off, and
///   flat triangle normals too (vertex normals are the surface's own).
///
/// Do not measure, classify, simulate or export with it. Those take
/// [`tessellate_solid_for_analysis`] or
/// [`tessellate_solid_grouped_with_tolerance`].
///
/// # Errors
///
/// Returns an error if topology lookup or face tessellation fails.
pub fn tessellate_solid_grouped_sparse_display(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    angular_tol: f64,
) -> Result<(TriangleMesh, Vec<u32>), crate::OperationsError> {
    grouped_mesh(
        topo,
        solid,
        deflection,
        angular_tol,
        MeshBoundaryMode::ClosedSparseDisplay,
    )
}

/// Face-grouped viewport mesh for a consumer that generates its own normals.
///
/// The same tolerances, shared boundary vertices and face ordering apply.
/// Eligible cylindrical strips use a certified boundary triangulation.
/// The returned normals array is empty.
///
/// # Errors
///
/// Returns an error if topology lookup or face tessellation fails.
pub fn tessellate_solid_grouped_positions(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    angular_tol: f64,
) -> Result<(TriangleMesh, Vec<u32>), crate::OperationsError> {
    let (mut mesh, offsets) = grouped_mesh(
        topo,
        solid,
        deflection,
        angular_tol,
        MeshBoundaryMode::ClosedDisplayPositions,
    )?;
    mesh.normals.clear();
    Ok((mesh, offsets))
}

fn grouped_mesh(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    angular_tol: f64,
    boundary: MeshBoundaryMode,
) -> Result<(TriangleMesh, Vec<u32>), crate::OperationsError> {
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    let (mut mesh, tri_faces, n_faces) = tessellate_faces_core(
        topo,
        &faces,
        Some(&BodyShells::of_solid(solid)),
        deflection,
        angular_tol,
        boundary,
        true,
        false,
        RetentionClass::Display,
    )?;
    let tri_faces = tri_faces.unwrap_or_default();
    debug_assert_eq!(tri_faces.len() * 3, mesh.indices.len());

    let mut counts = vec![0_u32; n_faces];
    for &f in &tri_faces {
        if let Some(c) = counts.get_mut(f as usize) {
            *c += 1;
        }
    }

    let mut face_offsets = Vec::with_capacity(n_faces + 1);
    let mut acc = 0_u32;
    face_offsets.push(0_u32);
    for &c in &counts {
        acc += c * 3;
        face_offsets.push(acc);
    }

    // Stable counting-sort scatter: per-face triangle order is preserved.
    let mut cursors: Vec<usize> = face_offsets[..n_faces]
        .iter()
        .map(|&o| o as usize)
        .collect();
    let mut new_indices = vec![0_u32; mesh.indices.len()];
    for (t, &f) in tri_faces.iter().enumerate() {
        let Some(cursor) = cursors.get_mut(f as usize) else {
            continue;
        };
        let dst = *cursor;
        new_indices[dst..dst + 3].copy_from_slice(&mesh.indices[t * 3..t * 3 + 3]);
        *cursor += 3;
    }
    mesh.indices = new_indices;

    Ok((mesh, face_offsets))
}

/// Boundary-sharing tessellation pipeline for a face set.
///
/// When `track_faces` is set, also returns a parallel `tri -> face` array (one
/// entry per triangle, holding the index of the owning face within
/// `explorer::solid_faces` order); otherwise the attribution bookkeeping is
/// skipped and `None` is returned. The face count is always returned.
///
/// `circle_floor` selects whether circular edges keep the curvature floor.
/// Display callers pass `false` (constant-curvature circles are exact without
/// it); the boolean mesh-fallback passes `true` for co-refinement robustness.
/// Because the shared edge pool drives the cylinder/cone band density, this one
/// flag governs every circular feature in the solid consistently.
/// `retention` independently gives display requests priority over internal
/// measurement and mesh-boolean captures; it never changes the mesh inputs.
#[allow(clippy::too_many_lines, clippy::fn_params_excessive_bools)]
fn tessellate_solid_core(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    angular_tol: f64,
    track_faces: bool,
    circle_floor: bool,
    retention: RetentionClass,
) -> Result<(TriangleMesh, Option<Vec<u32>>, usize), crate::OperationsError> {
    use remus_topology::explorer;

    let all_faces = explorer::solid_faces(topo, solid)?;
    tessellate_faces_core(
        topo,
        &all_faces,
        Some(&BodyShells::of_solid(solid)),
        deflection,
        angular_tol,
        MeshBoundaryMode::ClosedSolid,
        track_faces,
        circle_floor,
        retention,
    )
}

/// Check the emitted chords in the carrier's frame, including the pinned
/// seam. Radius is largest at an endpoint and smallest at the foot of the
/// axis on the segment. Bound the height separately by its endpoint maximum.
fn loft_chords_fit(
    points: &[Point3],
    carrier: &remus_math::curves::Circle3D,
    deflection: f64,
) -> bool {
    let project = |p: Point3| {
        let v = p - carrier.center();
        let h = v.dot(carrier.normal());
        (v - carrier.normal() * h, h.abs())
    };
    points.windows(2).all(|pair| {
        let (a, ha) = project(pair[0]);
        let (b, hb) = project(pair[1]);
        let ab = b - a;
        let t = (-a.dot(ab) / ab.length_squared()).clamp(0., 1.);
        let inner = carrier.radius() - (a + ab * t).length();
        let outer = a.length().max(b.length()) - carrier.radius();
        t.is_finite() && inner.max(outer).hypot(ha.max(hb)) <= deflection
    })
}

/// Chord-qualified options in preference order. Defer an expensive
/// refinement when the original already meets a nearly spent budget.
enum LoftChain {
    Original,
    Refined(Vec<Point3>),
    Deferred,
    Unavailable,
}

struct LoftCirclePlan {
    row: usize,
    choices: [LoftChain; 2],
}

#[allow(clippy::too_many_arguments)]
fn plan_loft_circle(
    topo: &Topology,
    surface: &remus_math::nurbs::NurbsSurface,
    edge: &Edge,
    neighbor: &Face,
    points: &[Point3],
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
    defer_dense: bool,
) -> Result<Option<LoftCirclePlan>, crate::OperationsError> {
    let EdgeCurve::Circle(trim) = edge.curve() else {
        return Ok(None);
    };
    if !edge.is_closed() {
        return Ok(None);
    }
    let vertex = topo.vertex(edge.start())?;
    let tolerance = edge.effective_tolerance(vertex.tolerance());
    let (start, end) = circle_param_range(edge)?;
    if ((end - start).abs() - std::f64::consts::TAU).abs()
        > remus_math::tolerance::Tolerance::new().angular
    {
        return Ok(None);
    }
    for row in 0..2 {
        let radius = (surface.control_points()[row][0] - trim.center()).length();
        let offset = (radius - trim.radius()).abs();
        if !radius.is_finite()
            || radius <= 0.
            || offset <= 0.
            || offset > tolerance
            || offset > vertex.tolerance()
        {
            continue;
        }
        let carrier = remus_math::curves::Circle3D::with_axes(
            trim.center(),
            trim.normal(),
            radius,
            trim.u_axis(),
            trim.v_axis(),
        )?;
        if !super::nonplanar::is_loft_circle_row(surface, row, &carrier) {
            continue;
        }
        let seam_gap = (carrier.evaluate(start) - vertex.point())
            .length()
            .max((carrier.evaluate(end) - vertex.point()).length());
        if !seam_gap.is_finite() || seam_gap > vertex.tolerance().min(deflection) {
            continue;
        }
        // The outer radial bound is attained at an endpoint. For the
        // inner bound, project onto the angular bisector. Each endpoint
        // reaches at least R cos(step/2) minus its inward displacement,
        // including the pinned seam. An outward trim consumes no sag.
        let remaining = deflection - (radius - trim.radius()).max(seam_gap);
        // The wall re-evaluates each projected station in model space.
        // An outward rim at the limit can round outside the slab even
        // when the radii alone fit. Reserve that roundoff before either
        // face reads the chain, without relaxing the wall's gap test.
        let trim_fits = remaining > 0. && offset <= deflection;
        let prefer_carrier = !trim_fits
            || (trim.radius() > radius
                && deflection.min(tolerance) - offset
                    <= super::nonplanar::loft_circle_roundoff(trim));
        // The common circle is only available for an exact disk and
        // seam. A displaced pin can still require a denser trim chain.
        let use_carrier = prefer_carrier
            && matches!(neighbor.surface(), FaceSurface::Plane { normal, d }
                if normal.cross(trim.normal()).length() == 0.
                    && (normal.dot(trim.center() - Point3::new(0., 0., 0.)) - d).abs() == 0.)
            && neighbor.inner_wires().is_empty()
            && topo.wire(neighbor.outer_wire())?.edges().len() == 1
            && seam_gap <= 32. * f64::EPSILON * radius;
        let (circle, budget) = if use_carrier {
            (&carrier, deflection - seam_gap)
        } else if trim_fits {
            (trim, remaining)
        } else {
            continue;
        };
        let original_fits = loft_chords_fit(points, &carrier, deflection);
        // A nearly spent budget can predict thousands of points even
        // when the existing chain fits. Try it before allocating a retry.
        if defer_dense && budget <= super::nonplanar::loft_circle_roundoff(trim) && original_fits {
            return Ok(Some(LoftCirclePlan {
                row,
                choices: [LoftChain::Original, LoftChain::Deferred],
            }));
        }
        let refine = || -> Result<_, crate::OperationsError> {
            let sample_count = |sag| {
                segments_for_chord_deviation_a(
                    radius.max(trim.radius()),
                    (end - start).abs(),
                    sag,
                    angular_tol,
                    circle_floor,
                ) + 1
            };
            let mut count = sample_count(budget).max(points.len());
            super::edge_sampling::enforce_edge_sample_limit(count)?;
            // At a segment threshold the inverse cosine can round the count
            // down. Check the forward sag and allow one bounded correction.
            let sag = |n: usize| {
                #[allow(clippy::cast_precision_loss)]
                let half = (end - start).abs() / (4. * (n - 1) as f64);
                2. * radius.max(trim.radius()) * half.sin().powi(2)
            };
            if sag(count) > budget {
                count += 1;
                super::edge_sampling::enforce_edge_sample_limit(count)?;
                if sag(count) > budget {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: "loft rim chord exceeds the remaining deflection budget".into(),
                    });
                }
            }
            let sample = |n| {
                let mut chain = super::edge_sampling::sample_circle_uniform(circle, start, end, n);
                chain[0] = vertex.point();
                chain[n - 1] = vertex.point();
                chain
            };
            let mut candidate = (use_carrier || count > points.len()).then(|| sample(count));
            if !loft_chords_fit(candidate.as_deref().unwrap_or(points), &carrier, deflection) {
                // Rounding a translated point can use up the last fraction of
                // the sag budget. Retry once with room for rounding all three
                // coordinates, then require the new chain itself to pass.
                let scale = circle
                    .center()
                    .0
                    .into_iter()
                    .map(f64::abs)
                    .fold(0., f64::max);
                let reserved = 2. * f64::EPSILON * (scale + circle.radius());
                count = (count + 1).max(sample_count(budget - reserved));
                super::edge_sampling::enforce_edge_sample_limit(count)?;
                let chain = sample(count);
                if !loft_chords_fit(&chain, &carrier, deflection) {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: "rounded loft rim chord exceeds deflection".into(),
                    });
                }
                candidate = Some(chain);
            }
            Ok(candidate)
        };
        let choices = match refine() {
            Ok(None) => return Ok(None),
            Ok(Some(chain)) => [
                LoftChain::Refined(chain),
                if original_fits {
                    LoftChain::Original
                } else {
                    LoftChain::Unavailable
                },
            ],
            Err(_) if original_fits => [LoftChain::Original, LoftChain::Unavailable],
            Err(error) => return Err(error),
        };
        return Ok(Some(LoftCirclePlan { row, choices }));
    }
    Ok(None)
}

struct LoftRim<'a> {
    id: EdgeId,
    edge: &'a Edge,
    neighbor: Option<FaceId>,
    original: &'a [Point3],
    row: Option<usize>,
    choices: [LoftChain; 2],
}

/// Qualify a band as a unit. Neither cap can see a replacement until
/// both rim choices and the resulting station source are known.
fn plan_loft_band(
    topo: &Topology,
    surface: &remus_math::nurbs::NurbsSurface,
    contacts: &[(EdgeId, Option<FaceId>)],
    pools: &SampleChains,
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
) -> Result<Vec<(EdgeId, Vec<Point3>)>, crate::OperationsError> {
    let prepare = |id: EdgeId, neighbor: Option<FaceId>, defer| {
        let Some(neighbor) = neighbor else {
            return Ok(None);
        };
        plan_loft_circle(
            topo,
            surface,
            topo.edge(id)?,
            topo.face(neighbor)?,
            &pools[&id.index()],
            deflection,
            angular_tol,
            circle_floor,
            defer,
        )
    };
    let mut rims = Vec::with_capacity(contacts.len());
    for &(id, neighbor) in contacts {
        let (row, choices) = match prepare(id, neighbor, true)? {
            Some(plan) => (Some(plan.row), plan.choices),
            None => (None, [LoftChain::Original, LoftChain::Unavailable]),
        };
        rims.push(LoftRim {
            id,
            edge: topo.edge(id)?,
            neighbor,
            original: &pools[&id.index()],
            row,
            choices,
        });
    }
    // A recognized carrier row anchors both pools. Resolve equal
    // preferences by surface order, independent of wire start.
    rims.compact_sort_by_key(|rim| rim.row.unwrap_or(2));
    let Some(row) = rims[0].row else {
        return Ok(Vec::new());
    };
    // Try both preferred chains, then each single fallback, then both.
    // At most four pairs and one refinement per rim, without resampling
    // a chain when only the opposite choice changes.
    'pair: for choices in [[0, 0], [0, 1], [1, 0], [1, 1]] {
        if rims.len() == 1 && choices[1] == 1 {
            continue;
        }
        if rims
            .iter()
            .zip(choices)
            .any(|(rim, i)| matches!(rim.choices[i], LoftChain::Unavailable))
        {
            continue;
        }
        let mut selected = Vec::with_capacity(rims.len());
        for (rim, i) in rims.iter_mut().zip(choices) {
            if matches!(rim.choices[i], LoftChain::Deferred) {
                rim.choices[i] = match prepare(rim.id, rim.neighbor, false)? {
                    Some(LoftCirclePlan {
                        choices: [LoftChain::Refined(chain), _],
                        ..
                    }) => LoftChain::Refined(chain),
                    _ => LoftChain::Unavailable,
                };
            }
            let points = match &rim.choices[i] {
                LoftChain::Original => rim.original,
                LoftChain::Refined(chain) => chain.as_slice(),
                LoftChain::Unavailable | LoftChain::Deferred => continue 'pair,
            };
            selected.push((rim.edge, points));
        }
        if super::nonplanar::loft_stations_fit(
            topo,
            surface,
            row,
            selected[0],
            selected.get(1).copied(),
            deflection,
            angular_tol,
        ) {
            let mut replacements = Vec::new();
            for (rim, i) in rims.into_iter().zip(choices) {
                if let Some(LoftChain::Refined(chain)) = rim.choices.into_iter().nth(i) {
                    replacements.push((rim.id, chain));
                }
            }
            return Ok(replacements);
        }
    }
    Err(crate::OperationsError::InvalidInput {
        reason: "refined loft rim does not project onto its wall".into(),
    })
}

#[allow(clippy::too_many_arguments)]
fn build_boundary_plan(
    topo: &Topology,
    edge_faces: &std::collections::BTreeMap<usize, impl std::ops::Deref<Target = [FaceId]>>,
    all_faces: &[FaceId],
    edge_indices: &[usize],
    edge_keys: Option<&[Vec<u64>]>,
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
    mut reuse: Option<&mut reuse::Session>,
) -> Result<BoundaryPlan, crate::OperationsError> {
    // Reuse unchanged edges, then sample only misses. Parallel jobs never
    // mutate the cache or choose shared identities; collection stays in sorted
    // edge order, exactly as on the uncached path.
    let mut edge_points = SampleChains::default();
    let mut edge_params = SampleParams::default();
    let mut pending = Vec::new();
    for (ordinal, &index) in edge_indices.iter().enumerate() {
        let key = edge_keys.map(|keys| &keys[ordinal]);
        if let Some((points, params)) = reuse
            .as_mut()
            .and_then(|session| key.and_then(|key| session.edge(key)))
        {
            edge_points.insert(index, points);
            edge_params.insert(index, params);
        } else {
            pending.push((index, key));
        }
    }
    let sample = |&(index, _): &(usize, Option<&Vec<u64>>)| {
        let edge_id =
            topo.edge_id_from_index(index)
                .ok_or_else(|| crate::OperationsError::InvalidInput {
                    reason: "shared boundary edge no longer exists".into(),
                })?;
        sample_edge_with_params(
            topo,
            topo.edge(edge_id)?,
            deflection,
            angular_tol,
            circle_floor,
        )
    };
    #[cfg(not(target_arch = "wasm32"))]
    let results: Vec<_> = if pending.len() >= 32 {
        use rayon::prelude::*;
        pending.par_iter().map(sample).collect()
    } else {
        pending.iter().map(sample).collect()
    };
    #[cfg(target_arch = "wasm32")]
    let results: Vec<_> = pending.iter().map(sample).collect();
    for ((index, key), result) in pending.into_iter().zip(results) {
        let (points, params) = result?;
        if let (Some(session), Some(key)) = (reuse.as_mut(), key) {
            session.store_edge(key.clone(), &points, &params);
        }
        edge_points.insert(index, points);
        edge_params.insert(index, params);
    }

    // Stage A2 (PERF-D03): synchronize circle edge samples with face grid
    // density so a face's rim points line up with its own analytic grid
    // columns. Resampled chains keep authoritative uniform parameters, so
    // the plan still knows each sample's curve identity.
    //
    // Only faces that will be gridded take part. A cylinder wall with an
    // inner wire is tessellated by `tessellate_cylinder_with_holes`, which
    // walks its wires with `sample_edge` and never sees these resampled
    // points, so densifying its circle edges here only pulls the neighbouring
    // faces off the wall's own polyline: a boss's section arcs went from 7 to
    // 64 points on the caps while the wall kept 7, and the fused shell
    // tessellated open along the whole hole rim.
    // Pre-plan stage counters: booked into the plan metrics at stage A5.
    let mut circle_sync_upsampled: usize = 0;
    let mut torus_densified: usize = 0;
    let mut seam_splits: usize = 0;
    {
        use super::edge_sampling::uniform_edge_params;
        for &face_id in all_faces {
            let charted = chart_face(topo, face_id)?;
            let face_data: &Face = &charted;
            if matches!(
                face_data.surface(),
                FaceSurface::Cylinder(_) | FaceSurface::Cone(_)
            ) && !face_data.inner_wires().is_empty()
            {
                continue;
            }
            if let FaceSurface::Nurbs(surface) = face_data.surface()
                && surface.degree_u() == 1
                && surface.degree_v() == 2
                && surface.control_points().len() == 2
                && surface.control_points()[0].len() == 9
                && face_data.inner_wires().is_empty()
                && surface.is_periodic_v()
            {
                let wire = topo.wire(face_data.outer_wire())?;
                if wire.edges().len() != 4 {
                    continue;
                }
                let neighbor = |id: EdgeId| {
                    let [a, b] = &**edge_faces.get(&id.index())? else {
                        return None;
                    };
                    (a != b).then_some(if *a == face_id { *b } else { *a })
                };
                for (slot, oe) in wire.edges().iter().enumerate() {
                    let id = oe.edge();
                    if !topo.edge(id)?.is_closed() || !edge_points.contains_key(&id.index()) {
                        continue;
                    }
                    let mut rims = vec![(id, neighbor(id))];
                    let opposite = wire.edges()[(slot + 2) % 4].edge();
                    let seam = wire.edges()[(slot + 1) % 4].edge();
                    if seam == wire.edges()[(slot + 3) % 4].edge()
                        && opposite != id
                        && !topo.edge(seam)?.is_closed()
                        && topo.edge(opposite)?.is_closed()
                        && edge_points.contains_key(&opposite.index())
                    {
                        if slot >= 2 {
                            continue;
                        }
                        rims.push((opposite, neighbor(opposite)));
                    }
                    let replacements = plan_loft_band(
                        topo,
                        surface,
                        &rims,
                        &edge_points,
                        deflection,
                        angular_tol,
                        circle_floor,
                    )?;
                    for (edge, chain) in replacements {
                        let index = edge.index();
                        let (start, end) = circle_param_range(topo.edge(edge)?)?;
                        circle_sync_upsampled +=
                            usize::from(chain.len() > edge_points[&index].len());
                        edge_params.insert(index, uniform_edge_params(start, end, chain.len()));
                        edge_points.insert(index, chain);
                    }
                }
                continue;
            }
            let (face_nu, face_span) = match face_data.surface() {
                FaceSurface::Cone(cone) => {
                    let v_range =
                        compute_v_param_range(topo, face_data, |p| cone.project_point(p).1);
                    let u_range =
                        compute_angular_range(topo, face_data, |p| cone.project_point(p))?;
                    let max_radius = cone.radius_at(v_range.1.abs().max(v_range.0.abs()));
                    (
                        segments_for_chord_deviation_a(
                            max_radius.max(0.01),
                            u_range.1 - u_range.0,
                            deflection,
                            angular_tol,
                            circle_floor,
                        ),
                        u_range.1 - u_range.0,
                    )
                }
                FaceSurface::Cylinder(cyl) => {
                    let u_range = compute_angular_range(topo, face_data, |p| cyl.project_point(p))?;
                    (
                        segments_for_chord_deviation_a(
                            cyl.radius(),
                            u_range.1 - u_range.0,
                            deflection,
                            angular_tol,
                            circle_floor,
                        ),
                        u_range.1 - u_range.0,
                    )
                }
                _ => continue,
            };
            let mut fractional_rims = None;
            let mut wire_ids = vec![face_data.outer_wire()];
            wire_ids.extend_from_slice(face_data.inner_wires());
            for &wire_id in &wire_ids {
                let wire = topo.wire(wire_id)?;
                for oe in wire.edges() {
                    let edge_idx = oe.edge().index();
                    let Some(edge_id) = topo.edge_id_from_index(edge_idx) else {
                        continue;
                    };
                    let Ok(edge_data) = topo.edge(edge_id) else {
                        continue;
                    };
                    let EdgeCurve::Circle(circle) = edge_data.curve() else {
                        continue;
                    };

                    if let Some(pts) = edge_points.get(&edge_idx)
                        && pts.len() < face_nu + 1
                    {
                        // Preserve the old parameter-authority error timing:
                        // only an existing chain needing synchronization reads
                        // this domain. The qualified arc count can only lower
                        // the old full-face synchronization target.
                        let (t_start, t_end) = circle_param_range(edge_data)?;
                        let complete_band = *fractional_rims.get_or_insert_with(|| {
                            has_complete_circular_cylinder_rims(topo, face_data)
                        });
                        let expected_count = if complete_band {
                            coaxial_rim_grid_sample_count(
                                face_data.surface(),
                                circle,
                                face_span,
                                face_nu,
                                (t_start, t_end),
                            )
                            .unwrap_or(face_nu + 1)
                        } else {
                            face_nu + 1
                        };
                        if pts.len() >= expected_count {
                            continue;
                        }
                        let mut new_pts = super::edge_sampling::sample_circle_uniform(
                            circle,
                            t_start,
                            t_end,
                            expected_count,
                        );
                        if let Some(first) = new_pts.first_mut() {
                            *first = topo.vertex(edge_data.start())?.point();
                        }
                        if let Some(last) = new_pts.last_mut() {
                            *last = topo.vertex(edge_data.end())?.point();
                        }
                        edge_points.insert(edge_idx, new_pts);
                        edge_params.insert(
                            edge_idx,
                            uniform_edge_params(t_start, t_end, expected_count),
                        );
                        circle_sync_upsampled += 1;
                    }
                }
            }
        }
    }

    // Stage A3 (PERF-D03): densify torus two-rim band rims to the band
    // mesher's own wrap density so the shared pool and the interior rows
    // agree by construction.
    //
    // `tessellate_torus_two_rim_band` sizes its interior rows with the
    // curvature floor (`R + r` over a full turn) while the shared pool
    // samples circles floor-free. At coarse deflection the sparse pool rims
    // stitch against far denser interior rows and the band cracks (B46: a
    // 0.05 fillet band open at 0.1 and 0.01). Densifying only (never
    // coarsening) the band's once-used rim circles to the mesher's density
    // keeps every neighbour on the same vertices. Split rims share the full
    // turn proportionally by arc so independently split rims stay matched.
    {
        for &face_id in all_faces {
            let face_data = topo.face(face_id)?;
            let FaceSurface::Torus(torus) = face_data.surface() else {
                continue;
            };
            if !face_data.inner_wires().is_empty() {
                continue;
            }
            let wire = topo.wire(face_data.outer_wire())?;
            let mut uses: DetHashMap<usize, usize> = DetHashMap::default();
            for oe in wire.edges() {
                *uses.entry(oe.edge().index()).or_default() += 1;
            }
            let mut seam_found = false;
            let mut rim_edges = Vec::new();
            let mut seen: DetHashSet<usize> = DetHashSet::default();
            let mut is_band = true;
            for oe in wire.edges() {
                if !seen.insert(oe.edge().index()) {
                    continue;
                }
                let edge = topo.edge(oe.edge())?;
                let count = uses.get(&oe.edge().index()).copied().unwrap_or(0);
                if count == 2 {
                    if edge.start() == edge.end() || seam_found {
                        is_band = false;
                        break;
                    }
                    seam_found = true;
                } else if count == 1 {
                    if matches!(edge.curve(), EdgeCurve::Circle(_)) {
                        rim_edges.push(oe.edge());
                    } else {
                        is_band = false;
                        break;
                    }
                } else {
                    is_band = false;
                    break;
                }
            }
            if !is_band || !seam_found || rim_edges.is_empty() {
                continue;
            }
            let wrap_radius = torus.major_radius() + torus.minor_radius();
            let full_cols = segments_for_chord_deviation_a(
                wrap_radius,
                std::f64::consts::TAU,
                deflection,
                angular_tol,
                true,
            );
            for rim in rim_edges {
                let edge_idx = rim.index();
                let Some(edge_id) = topo.edge_id_from_index(edge_idx) else {
                    continue;
                };
                let Ok(edge_data) = topo.edge(edge_id) else {
                    continue;
                };
                let EdgeCurve::Circle(circle) = edge_data.curve() else {
                    continue;
                };
                let (t_start, t_end) = match circle_param_range(edge_data) {
                    Ok(range) => range,
                    Err(_) => continue,
                };
                let arc = (t_end - t_start).abs();
                if arc <= 0.0 {
                    continue;
                }
                #[allow(
                    clippy::cast_precision_loss,
                    clippy::cast_possible_truncation,
                    clippy::cast_sign_loss
                )]
                let expected =
                    ((full_cols as f64 * arc / std::f64::consts::TAU).ceil() as usize + 1).max(2);
                let needs_densify = edge_points
                    .get(&edge_idx)
                    .is_some_and(|pts| pts.len() < expected);
                if needs_densify {
                    let mut new_pts = super::edge_sampling::sample_circle_uniform(
                        circle, t_start, t_end, expected,
                    );
                    if let Some(first) = new_pts.first_mut() {
                        first.clone_from(&topo.vertex(edge_data.start())?.point());
                    }
                    if let Some(last) = new_pts.last_mut() {
                        last.clone_from(&topo.vertex(edge_data.end())?.point());
                    }
                    edge_points.insert(edge_idx, new_pts);
                    edge_params.insert(
                        edge_idx,
                        super::edge_sampling::uniform_edge_params(t_start, t_end, expected),
                    );
                    torus_densified += 1;
                }
            }
        }
    }

    // Stage A4 (PERF-D03): pre-split holed periodic wall inner-wire
    // polylines at their seam-meridian crossings. A hole loop crossing the
    // chart's seam meridian gets cut there by the developed-chart mesher,
    // which fabricates a boundary vertex ON the seam that no shared edge
    // sample carries. The face sharing that hole edge (e.g. the bore
    // wall) stitches the shared polyline directly and skips the fabricated
    // point, leaving a micro-triangle hole at the seam. Pre-splitting every
    // inner-wire polyline of such a wall at its crossings gives both
    // consumers the same vertex (the chart mesher's own crossing then welds
    // to it via the 1e-6 boundary snap). Inserted crossings are geometric
    // (chart interpolation), so their retained curve parameters are unknown.
    {
        let refine_tol = remus_math::tolerance::Tolerance::new().linear * 10.0;
        // Keep the pool immutable while discovering crossings.  A malformed
        // non-manifold model may reuse one edge from many faces with different
        // seam meridians; growing that edge after every face would make each
        // later face rescan and clone all earlier insertions (quadratic work).
        let mut refinements: DetHashMap<usize, Vec<(usize, f64, Point3)>> = DetHashMap::default();
        for &face_id in all_faces {
            let charted = chart_face(topo, face_id)?;
            let face_data: &Face = &charted;
            // Cylinder and cone walls share the developed-chart mesher
            // (`tessellate_revolved_with_holes`), so both fabricate the same
            // seam vertex and both need the pre-split (B51: a torus tube
            // piercing a cone wall across its seam left a 3-edge T-junction
            // per crossing once the deflection fell below the gap filler).
            let cyl: &dyn remus_math::traits::ParametricSurface = match face_data.surface() {
                FaceSurface::Cylinder(cylinder) => cylinder,
                FaceSurface::Cone(cone) => cone,
                FaceSurface::Plane { .. }
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Nurbs(_) => continue,
            };
            if face_data.inner_wires().is_empty() {
                continue;
            }
            // The seam meridian: an open outer-wire edge used twice (the
            // full-turn chart's cut line). A partial band has none — skip.
            let outer = topo.wire(face_data.outer_wire())?;
            let mut edge_uses: DetHashMap<usize, usize> = DetHashMap::default();
            for oe in outer.edges() {
                *edge_uses.entry(oe.edge().index()).or_default() += 1;
            }
            let mut seam_u = None;
            for oe in outer.edges() {
                if edge_uses.get(&oe.edge().index()).copied().unwrap_or(0) < 2 {
                    continue;
                }
                let e = topo.edge(oe.edge())?;
                if e.start() == e.end() {
                    continue;
                }
                let sp = topo.vertex(e.start())?.point();
                let ep = topo.vertex(e.end())?.point();
                let mid = sp + (ep - sp) * 0.5;
                seam_u = Some(cyl.project_point(mid).0);
                break;
            }
            let Some(seam_u) = seam_u else {
                continue;
            };
            let tau = std::f64::consts::TAU;
            // Signed angular offset from the seam meridian, in (-pi, pi].
            let meridian_offset = |p: Point3| {
                let d = (cyl.project_point(p).0 - seam_u).rem_euclid(tau);
                if d > std::f64::consts::PI { d - tau } else { d }
            };
            for &wire_id in face_data.inner_wires() {
                let wire = topo.wire(wire_id)?;
                for oe in wire.edges() {
                    let edge_idx = oe.edge().index();
                    let Some(pts) = edge_points.get(&edge_idx) else {
                        continue;
                    };
                    let offsets: Vec<f64> = pts.iter().map(|&p| meridian_offset(p)).collect();
                    for i in 0..pts.len().saturating_sub(1) {
                        let (a, b) = (offsets[i], offsets[i + 1]);
                        // A genuine meridian crossing changes sign over a
                        // short angular step; a sign change spanning >= pi is
                        // the far side of the period, not the seam.
                        if a == 0.0 || b == 0.0 || a.signum() == b.signum() {
                            continue;
                        }
                        if (a - b).abs() >= std::f64::consts::PI {
                            continue;
                        }
                        let t = a / (a - b);
                        let va = cyl.project_point(pts[i]).1;
                        let vb = cyl.project_point(pts[i + 1]).1;
                        let crossing =
                            if let EdgeCurve::NurbsCurve(curve) = topo.edge(oe.edge())?.curve() {
                                let project = |point| {
                                    remus_math::nurbs::projection::project_point_to_curve(
                                        curve, point, 1e-10,
                                    )
                                };
                                let mut lo = project(pts[i])?.parameter;
                                let mut hi = project(pts[i + 1])?.parameter;
                                let (start, end) = curve.domain();
                                let period = end - start;
                                let closed = topo.edge(oe.edge())?.is_closed();
                                if closed && (hi - lo).abs() > period * 0.5 {
                                    hi -= period * (hi - lo).signum();
                                }
                                let evaluate = |parameter: f64| {
                                    curve.evaluate(if closed {
                                        start + (parameter - start).rem_euclid(period)
                                    } else {
                                        parameter
                                    })
                                };
                                // Interpolating height in the cylinder chart moves
                                // this shared vertex off the other support surface.
                                // Solve on the intersection curve, including across
                                // the parameter origin of a closed edge.
                                for _ in 0..60 {
                                    let mid = f64::midpoint(lo, hi);
                                    let offset = meridian_offset(evaluate(mid));
                                    if offset.signum() == a.signum() {
                                        lo = mid;
                                    } else {
                                        hi = mid;
                                    }
                                }
                                evaluate(f64::midpoint(lo, hi))
                            } else {
                                cyl.evaluate(seam_u, (vb - va).mul_add(t, va))
                            };
                        if (crossing - pts[i]).length() < refine_tol
                            || (crossing - pts[i + 1]).length() < refine_tol
                        {
                            continue;
                        }
                        refinements
                            .entry(edge_idx)
                            .or_default()
                            .push((i + 1, t, crossing));
                    }
                }
            }
        }

        // Apply each shared edge's requested splits once. Sorting by original
        // segment and interpolation parameter both preserves polyline order
        // and puts coincident requests next to one another for linear dedup.
        for (edge_idx, mut insertions) in refinements {
            insertions.compact_sort_by(|(at_a, t_a, _), (at_b, t_b, _)| {
                at_a.cmp(at_b).then_with(|| t_a.total_cmp(t_b))
            });
            insertions.dedup_by(|(at_b, _, point_b), (at_a, _, point_a)| {
                at_a == at_b && (*point_a - *point_b).length() < refine_tol
            });
            let Some(pts) = edge_points.get_mut(&edge_idx) else {
                continue;
            };
            pts.reserve(insertions.len());
            for &(at, _, point) in insertions.iter().rev() {
                pts.insert(at, point);
            }
            // Geometrically inserted crossings carry no curve parameter; the
            // params chain mirrors the points chain one-for-one so sample
            // identities stay aligned.
            let params = edge_params.entry(edge_idx).or_default();
            while params.len() < pts.len().saturating_sub(insertions.len()) {
                params.push(None);
            }
            params.reserve(insertions.len());
            seam_splits += insertions.len();
            for &(at, _, _) in insertions.iter().rev() {
                params.insert(at.min(params.len()), None);
            }
            debug_assert_eq!(pts.len(), params.len());
        }
    }

    // Stage A4b: a planar face triangulates its sampled outline, which must
    // be simple. Where two of its boundary curves leave a vertex at a small
    // angle, a coarse chord of one can cross the other's samples; bisect such
    // chords on their curves, in the shared chains (B276, B277).
    super::planar_crossings::refine_planar_crossings(
        topo,
        all_faces,
        &mut edge_points,
        &mut edge_params,
    )?;

    // Stage A5 (PERF-D03): freeze the sampled chains into the explicit
    // boundary plan. From here on every stage reads sample geometry,
    // authority, and identities from `plan` — never from ad-hoc locals — so
    // the display-vs-boolean policy (`circle_floor`), authoritative domains,
    // and per-sample parameters travel with the data they govern.
    // Pre-plan stage work (A2–A4 ran before the plan existed) is booked
    // into the metrics here so the accounting covers the whole pipeline.
    let mut plan = BoundaryPlan::from_samples(
        topo,
        edge_points,
        edge_params,
        deflection,
        angular_tol,
        circle_floor,
    );
    plan.metrics.circle_sync_upsampled = circle_sync_upsampled;
    plan.metrics.torus_densified = torus_densified;
    plan.metrics.seam_splits = seam_splits;

    // Stage A6 (PERF-D03): planar contact refinement. A straight boundary
    // edge that a neighbouring curved trim touches tangentially must share
    // that subdivision with every incident face, or the planar CDT spans
    // the contact in one constraint while the neighbour stops on it (a
    // T-junction crack). Circle refinements likewise merge pool positions
    // lying on the circle into the shared chain. Operates on the plan's
    // chains and merged pool; counts feed the plan metrics.
    {
        let tol_linear = remus_math::tolerance::Tolerance::new().linear;
        let refine_tol = tol_linear * 10.0;
        // Keep each face's circular samples once, rather than materializing the
        // Cartesian product of every line and sample in `line_contacts`.
        let mut contact_groups = Vec::new();
        let mut contact_work = 0;
        for &face_id in all_faces {
            let face = topo.face(face_id)?;
            if !matches!(face.surface(), FaceSurface::Plane { .. }) {
                continue;
            }
            let mut lines = Vec::new();
            let mut curved_samples = Vec::new();
            for wire_id in
                std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oriented in topo.wire(wire_id)?.edges() {
                    let edge = topo.edge(oriented.edge())?;
                    let index = oriented.edge().index();
                    if matches!(edge.curve(), EdgeCurve::Line) {
                        lines.push(index);
                    } else if matches!(edge.curve(), EdgeCurve::Circle(_)) {
                        curved_samples
                            .extend(plan.edge_chains.get(&index).into_iter().flatten().copied());
                    }
                }
            }
            lines.compact_sort_unstable();
            lines.dedup();
            // hot: ~66,000 n*log2(n) work, n up to 1,216 in one criterion --test + native perf pass.
            #[allow(clippy::disallowed_methods)]
            curved_samples.sort_unstable();
            curved_samples.dedup();
            if !lines.is_empty() && !curved_samples.is_empty() {
                add_planar_contact_work(&mut contact_work, lines.len(), curved_samples.len())?;
                contact_groups.push((lines, curved_samples));
            }
        }

        // Retain only genuine contacts. Memory is now proportional to the
        // input groups plus the subdivisions that can reach the output.
        let mut line_contacts: DetHashMap<usize, DetHashSet<u32>> = DetHashMap::default();
        for (lines, curved_samples) in contact_groups {
            for index in lines {
                let Some(edge_id) = topo.edge_id_from_index(index) else {
                    continue;
                };
                let edge = topo.edge(edge_id)?;
                let start = topo.vertex(edge.start())?.point();
                let end = topo.vertex(edge.end())?.point();
                let direction = end - start;
                let length_squared = direction.length_squared();
                let boundary_tol = 1e-10;
                if length_squared <= boundary_tol * boundary_tol {
                    continue;
                }
                for &gid in &curved_samples {
                    let point = plan.merged.positions[gid as usize];
                    let t = (point - start).dot(direction) / length_squared;
                    if t > 0.0
                        && t < 1.0
                        && (point - (start + direction * t)).length() < boundary_tol
                    {
                        line_contacts.entry(index).or_default().insert(gid);
                    }
                }
            }
        }

        let circle_owners = CircleOwners::new(topo, edge_indices, &plan)?;
        // Built on first use: a body without circle edges never pays for it.
        let mut pool_index: Option<Option<super::pool_index::PoolIndex>> = None;
        for &edge_idx in edge_indices {
            let Some(edge_id) = topo.edge_id_from_index(edge_idx) else {
                continue;
            };
            let Ok(edge_data) = topo.edge(edge_id) else {
                continue;
            };
            if matches!(edge_data.curve(), EdgeCurve::Line) {
                let Some(candidates) = line_contacts.get(&edge_idx) else {
                    continue;
                };
                // CDT subdivides a straight constraint at an existing tangent
                // boundary sample. Share that subdivision with every edge user.
                let start = topo.vertex(edge_data.start())?.point();
                let end = topo.vertex(edge_data.end())?.point();
                let direction = end - start;
                let length_squared = direction.length_squared();
                let boundary_tol = 1e-10;
                if length_squared > boundary_tol * boundary_tol {
                    let mut samples: Vec<(f64, u32)> = plan
                        .edge_chains
                        .get(&edge_idx)
                        .into_iter()
                        .flatten()
                        .map(|&gid| {
                            (
                                (plan.merged.positions[gid as usize] - start).dot(direction)
                                    / length_squared,
                                gid,
                            )
                        })
                        .collect();
                    for &gid in candidates {
                        let point = plan.merged.positions[gid as usize];
                        let t = (point - start).dot(direction) / length_squared;
                        if t > 0.0
                            && t < 1.0
                            && (point - (start + direction * t)).length() < boundary_tol
                        {
                            samples.push((t, gid));
                        }
                    }
                    samples.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
                    samples.dedup_by_key(|sample| sample.1);
                    plan.edge_chains
                        .insert(edge_idx, samples.into_iter().map(|(_, gid)| gid).collect());
                    plan.metrics.contact_lines_refined += 1;
                }
                continue;
            }
            let EdgeCurve::Circle(circle) = edge_data.curve() else {
                continue;
            };

            let Ok(start_vtx) = topo.vertex(edge_data.start()) else {
                continue;
            };
            let Ok(end_vtx) = topo.vertex(edge_data.end()) else {
                continue;
            };
            let start_pos = start_vtx.point();
            let end_pos = end_vtx.point();

            // Authoritative domain and closed flag come from the plan, which
            // retained them at sample time — the refinement never re-derives
            // trim authority from endpoints. Edges the plan never sampled
            // (no authority) fall back to a direct query; lines never reach
            // this arm, so a missing domain there skips the edge.
            let (start, end, is_closed) = if let Some(authority) = plan.authorities.get(&edge_idx) {
                let Some(domain) = authority.domain else {
                    continue;
                };
                (domain.0, domain.1, authority.is_closed)
            } else {
                let (domain_min, domain_max) =
                    crate::authoritative_edge_domain(edge_data, "body edge refinement")?;
                (domain_min, domain_max, edge_data.start() == edge_data.end())
            };

            let existing_gids_vec: Vec<u32> =
                plan.edge_chains.get(&edge_idx).cloned().unwrap_or_default();
            let existing_gids: DetHashSet<u32> = existing_gids_vec.iter().copied().collect();

            // PERF-D07: scan only the pool vertices along the arc (in
            // ascending id order, like the full scan) when the index can
            // bound them; the acceptance test below is unchanged.
            let index = pool_index.get_or_insert_with(|| {
                super::pool_index::PoolIndex::new(&plan.merged.positions, refine_tol)
            });
            // project returns a principal angle. An open trim is a directed
            // interval of at most one turn, even when it descends or crosses
            // the atan2 cut. Measure progress from its stored start. Reduce
            // a lifted start as the sampler does (sin/cos), so even a large
            // phase cannot swallow a small angular offset in subtraction.
            let span = end - start;
            let phase = if is_closed || start.abs() <= std::f64::consts::PI {
                start
            } else {
                start.sin().atan2(start.cos())
            };
            let progress =
                |angle: f64| ((angle - phase) * span.signum()).rem_euclid(std::f64::consts::TAU);
            let ends = OpenArcEnds {
                start: (start_pos, circle.tangent(start) * span.signum()),
                end: (end_pos, circle.tangent(end) * span.signum()),
                span: span.abs(),
            };
            let range = (!is_closed).then_some((
                phase.min(phase + span) - 1e-8,
                phase.max(phase + span) + 1e-8,
            ));
            let candidates = index
                .as_ref()
                .and_then(|index| index.circle_candidates(circle, range));
            #[cfg(test)]
            let candidates =
                candidates.filter(|_| !super::tests::mesh_passes::use_reference_passes());
            #[allow(clippy::cast_possible_truncation)]
            let candidates: Vec<u32> =
                candidates.unwrap_or_else(|| (0..plan.merged.positions.len() as u32).collect());
            let mut insertions: Vec<(ArcPlace, u32)> = Vec::new();
            #[cfg(test)]
            SCAN_VISITS.with(|visits| visits.set(visits.get() + candidates.len()));
            for gid32 in candidates {
                let pos = &plan.merged.positions[gid32 as usize];
                if existing_gids.contains(&gid32) {
                    continue;
                }
                if (*pos - start_pos).length() < refine_tol {
                    continue;
                }
                if !is_closed && (*pos - end_pos).length() < refine_tol {
                    continue;
                }
                let t = circle.project(*pos);
                let on_circle = circle.evaluate(t);
                let dist = (*pos - on_circle).length();
                if dist >= refine_tol {
                    continue;
                }
                let key = if is_closed {
                    (t, 0.0)
                } else if let Some(place) = ends.place(progress(t), *pos) {
                    // Only split the interior. The angular padding on the
                    // index walk can reach past a vertex by more than the
                    // linear weld tolerance on a large circle.
                    place
                } else {
                    continue;
                };
                if !circle_owners.apart(edge_idx, gid32, dist, tol_linear) {
                    insertions.push((key, gid32));
                }
            }

            if insertions.is_empty() {
                continue;
            }

            insertions.compact_sort_by(|a, b| compare_places(a.0, b.0));
            insertions.dedup_by(|a, b| (a.0.0 - b.0.0).abs() < 1e-8);

            plan.metrics.contact_circle_insertions += insertions.len();
            if !is_closed {
                // The sampled chain already runs start to end, including
                // pinned vertices. Merge in that order. Only a geometric
                // seam split can lack a retained sample parameter.
                let params = &plan.edge_params[&edge_idx];
                let mut refined = Vec::with_capacity(existing_gids_vec.len() + insertions.len());
                let mut contacts = insertions.into_iter().peekable();
                for (i, &gid) in existing_gids_vec.iter().enumerate() {
                    let pos = plan.merged.positions[gid as usize];
                    let angle = params[i].unwrap_or_else(|| circle.project(pos));
                    let offset = if params[i].is_some() {
                        (angle - start).abs()
                    } else {
                        let offset = progress(angle);
                        ends.place(offset, pos).map_or(offset, |place| place.0)
                    };
                    // Within the rounding of their angles, only the
                    // difference of the two points tells which comes first.
                    // On a short arc of a huge circle that is every sample.
                    let precedes = |at: f64, id: u32| {
                        if (at - offset).abs() > 2.0 * ANGLE_ROUNDING {
                            return at < offset;
                        }
                        let ahead = plan.merged.positions[id as usize] - pos;
                        ahead.dot(circle.tangent(angle)) * span.signum() < 0.0
                    };
                    // Nothing comes before the start vertex or after the
                    // end vertex, though either may be pinned a little
                    // inside the trim.
                    let at_end = i + 1 == existing_gids_vec.len();
                    while let Some((_, id)) =
                        contacts.next_if(|&((at, _), id)| i > 0 && (at_end || precedes(at, id)))
                    {
                        refined.push(id);
                    }
                    refined.push(gid);
                }
                plan.edge_chains.insert(edge_idx, refined);
                continue;
            }

            // Keep the established cyclic ordering for closed circles.
            let mut all_with_t: Vec<(f64, u32)> = existing_gids_vec
                .iter()
                .map(|&gid| {
                    let pos = plan.merged.positions[gid as usize];
                    (circle.project(pos), gid)
                })
                .collect();
            all_with_t.extend(insertions.into_iter().map(|((t, _), gid)| (t, gid)));
            all_with_t.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut seen_gids = DetHashSet::default();
            all_with_t.retain(|(_, gid)| seen_gids.insert(*gid));

            let refined: Vec<u32> = all_with_t.into_iter().map(|(_, gid)| gid).collect();
            plan.edge_chains.insert(edge_idx, refined);
        }
    }

    Ok(plan)
}

/// How far the rounding of two projected angles can move their difference.
const ANGLE_ROUNDING: f64 = 4.0 * f64::EPSILON * std::f64::consts::TAU;

/// Where a point lies along an open arc: its angular progress from the
/// start, then, where that rounds onto an end, its signed length from the
/// end's vertex along the arc.
type ArcPlace = (f64, f64);

fn compare_places(a: ArcPlace, b: ArcPlace) -> std::cmp::Ordering {
    a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1))
}

/// The vertices of a directed open arc, each with the unit tangent there
/// in the direction of travel, and the angle between them.
struct OpenArcEnds {
    start: (Point3, Vec3),
    end: (Point3, Vec3),
    span: f64,
}

impl OpenArcEnds {
    /// Place a point on the arc's circle at angular progress `offset`, or
    /// `None` when it lies outside the arc.
    ///
    /// An angle rounds by a few units in the last place, 1e-4 on a radius of
    /// 5e10, so within that of a vertex it cannot say on which side of it the
    /// point lies. The difference of two nearby points can.
    fn place(&self, offset: f64, pos: Point3) -> Option<ArcPlace> {
        use std::f64::consts::{PI, TAU};
        let at_start = offset <= ANGLE_ROUNDING || offset >= TAU - ANGLE_ROUNDING;
        let at_end = (offset - self.span).abs() <= ANGLE_ROUNDING;
        let past_start = (pos - self.start.0).dot(self.start.1);
        let past_end = (pos - self.end.0).dot(self.end.1);
        let (after, before) = (past_start > 0.0, past_end < 0.0);
        let inside = match (at_start, at_end) {
            (false, false) => return (offset < self.span).then_some((offset, 0.0)),
            (true, false) => after,
            (false, true) => before,
            // The ends meet across the gap of an almost full turn, or
            // across the arc itself when it is shorter than the rounding.
            (true, true) if self.span > PI => after || before,
            (true, true) => after && before,
        };
        inside.then_some(if at_end && before {
            (self.span, past_end)
        } else {
            (0.0, past_start)
        })
    }
}

/// The circle edges each pool sample was sampled on, so the contact
/// refinement can tell a sample of a circle running alongside the one it
/// refines from a contact.
///
/// Two circles in parallel planes more than the linear tolerance apart share
/// no point. Where one bounds a band with the other (the rims of a run 2e-7
/// long swept between two rounds, #2423), every sample of one lies within
/// the refinement's reach of the other; merged into its chain they zigzag
/// both rims across the band, and the faces either side are stitched to rims
/// they do not bound (open and non-manifold meshes). So a candidate sampled
/// on such a circle is left out, but only when it lies off the circle being
/// refined by more than every tolerance stated at it (the linear tolerance,
/// the refined edge's, and each owner circle's edge and, where the sample
/// ends that edge, vertex tolerance): a vertex pinned onto the other circle
/// within its tolerance is a contact and stays, whatever any other circle
/// through it states (#2423 rechecks: a seam vertex on a circle 3e-7 above
/// the other's plane, stated to 1e-6, beside a third circle through it
/// stated to 1e-7). Circles in one plane can cross and are left to the
/// refinement.
///
/// Each candidate is read against the few circles it was sampled on, never
/// circle against circle, so the work is linear in the samples however many
/// arcs a circle is split into. The tolerances stated at a sample are read
/// once for all its owners; a candidate within them is a contact without
/// reading an owner, and one past them reads its owners only until one runs
/// alongside (#2423 sixth recheck: a seam sample owned by 64 parallel
/// circles and queried by 64 tangent ones read every owner per query).
struct CircleOwners {
    /// Pool sample to the circle edges whose chains hold it.
    owners: DetHashMap<u32, Vec<usize>>,
    /// Pool sample to the largest tolerance its owner circles state there
    /// (each edge's, and its vertex's where the sample ends it), read once.
    stated: DetHashMap<u32, f64>,
    /// Circle edge to its carrier, stated tolerance and chain ends.
    circles: DetHashMap<usize, OwnerCircle>,
}

/// One circle edge as [`CircleOwners`] reads it.
struct OwnerCircle {
    centre: Point3,
    normal: Vec3,
    radius: f64,
    /// The edge's stated tolerance (zero when it inherits its vertices').
    tolerance: f64,
    /// The chain's first and last samples with their vertices' tolerances.
    ends: [(u32, f64); 2],
}

#[cfg(test)]
thread_local! {
    /// Owner circles read by [`CircleOwners::apart`] on this thread (a work
    /// count for the tests).
    pub(super) static OWNER_READS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Owner circles read once per sample by [`CircleOwners::new`] for the
    /// tolerances stated there (a work count for the tests, apart from the
    /// reads per query).
    pub(super) static STATED_READS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Pool candidates the circle contact refinement visited on this thread,
    /// from the spatial index or its full-scan fallback (a work count for the
    /// tests, apart from the owner reads).
    pub(super) static SCAN_VISITS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

impl CircleOwners {
    fn new(
        topo: &Topology,
        edge_indices: &[usize],
        plan: &BoundaryPlan,
    ) -> Result<Self, crate::OperationsError> {
        let mut owners: DetHashMap<u32, Vec<usize>> = DetHashMap::default();
        let mut circles = DetHashMap::default();
        for &edge_idx in edge_indices {
            let Some(edge_id) = topo.edge_id_from_index(edge_idx) else {
                continue;
            };
            let edge = topo.edge(edge_id)?;
            let EdgeCurve::Circle(circle) = edge.curve() else {
                continue;
            };
            let Some(chain) = plan.edge_chains.get(&edge_idx) else {
                continue;
            };
            let (Some(&first), Some(&last)) = (chain.first(), chain.last()) else {
                continue;
            };
            let ends = [
                (first, topo.vertex(edge.start())?.tolerance()),
                (last, topo.vertex(edge.end())?.tolerance()),
            ];
            circles.insert(
                edge_idx,
                OwnerCircle {
                    centre: circle.center(),
                    normal: circle.normal(),
                    radius: circle.radius(),
                    tolerance: edge.tolerance().unwrap_or(0.0),
                    ends,
                },
            );
            for &gid in chain {
                let list = owners.entry(gid).or_default();
                if list.last() != Some(&edge_idx) {
                    list.push(edge_idx);
                }
            }
        }
        let stated = owners
            .iter()
            .map(|(&gid, list)| {
                let most = list.iter().fold(0.0_f64, |most, other| {
                    #[cfg(test)]
                    STATED_READS.with(|reads| reads.set(reads.get() + 1));
                    circles.get(other).map_or(most, |circle: &OwnerCircle| {
                        circle
                            .ends
                            .iter()
                            .filter(|end| end.0 == gid)
                            .fold(most.max(circle.tolerance), |m, end| m.max(end.1))
                    })
                });
                (gid, most)
            })
            .collect();
        Ok(Self {
            owners,
            stated,
            circles,
        })
    }

    /// Whether `gid`, `distance` off the circle of edge `edge_idx`, was
    /// sampled on a circle in a parallel plane more than `linear` from its
    /// own and lies off it past every tolerance stated there: the linear
    /// tolerance, the refined edge's, and those of every circle the sample
    /// was taken on (each edge's, and its vertex's where the sample ends
    /// it). One owner stating a tolerance that reaches the circle makes the
    /// sample a contact whatever the others state (#2423 fifth recheck: a
    /// seam vertex pinned within 1e-6 was dropped once a second circle
    /// through it stated 1e-7).
    fn apart(&self, edge_idx: usize, gid: u32, distance: f64, linear: f64) -> bool {
        let (Some(owners), Some(own)) = (self.owners.get(&gid), self.circles.get(&edge_idx)) else {
            return false;
        };
        let stated = linear
            .max(own.tolerance)
            .max(self.stated.get(&gid).copied().unwrap_or(0.0));
        // Within a stated tolerance, or not a number.
        if distance.partial_cmp(&stated) != Some(std::cmp::Ordering::Greater) {
            return false;
        }
        owners.iter().any(|&other| {
            #[cfg(test)]
            OWNER_READS.with(|reads| reads.set(reads.get() + 1));
            if other == edge_idx {
                return false;
            }
            self.circles.get(&other).is_some_and(|circle| {
                let tilt = own.normal.cross(circle.normal).length() * own.radius.max(circle.radius);
                let gap = (circle.centre - own.centre).dot(own.normal).abs();
                tilt <= linear && gap > linear
            })
        })
    }
}

/// The boundary-only mesher takes one cylindrical wire with two circular rims
/// and two spline edges. Include that choice in the per-face cache key.
fn cylinder_strip_eligible(topo: &Topology, id: FaceId) -> bool {
    let Ok(face) = topo.face(id) else {
        return false;
    };
    if !matches!(face.surface(), FaceSurface::Cylinder(_)) || !face.inner_wires().is_empty() {
        return false;
    }
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    if wire.edges().len() != 4 {
        return false;
    }
    let mut circles = 0;
    for edge in wire.edges() {
        match topo
            .edge(edge.edge())
            .map(remus_topology::edge::Edge::curve)
        {
            Ok(EdgeCurve::Circle(_)) => circles += 1,
            Ok(EdgeCurve::NurbsCurve(_)) => (),
            Ok(
                EdgeCurve::Line
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::Hyperbola(_),
            )
            | Err(_) => return false,
        }
    }
    circles == 2
}

#[derive(Clone, Copy)]
enum MeshBoundaryMode {
    ClosedSolid,
    ClosedDisplayPositions,
    ClosedSparseDisplay,
    OpenSheet,
    ClosedMeasurement,
    OpenMeasurement,
}

#[allow(
    clippy::too_many_arguments,
    clippy::too_many_lines,
    clippy::fn_params_excessive_bools
)]
fn tessellate_faces_core(
    topo: &Topology,
    all_faces: &[FaceId],
    body: Option<&BodyShells>,
    deflection: f64,
    angular_tol: f64,
    boundary_mode: MeshBoundaryMode,
    track_faces: bool,
    circle_floor: bool,
    retention: RetentionClass,
) -> Result<(TriangleMesh, Option<Vec<u32>>, usize), crate::OperationsError> {
    let _total = crate::performance::span("mesh.total");
    let sampling = crate::performance::span("mesh.boundary-sampling");
    let edge_face_map = remus_topology::explorer::edge_to_face_map_for_faces(topo, all_faces)?;

    // The map is a std `HashMap`, so sort its keys into ID order before use —
    // keeping all downstream iteration deterministic regardless of
    // insertion-order hashing.
    let mut edge_indices: Vec<usize> = edge_face_map.keys().copied().collect();
    edge_indices.compact_sort_unstable();
    let mut reuse_session = reuse::Session::begin(retention);
    let edge_keys = if reuse_session.is_some() {
        Some(
            edge_indices
                .iter()
                .map(|&index| {
                    let edge = topo.edge_id_from_index(index).ok_or_else(|| {
                        crate::OperationsError::InvalidInput {
                            reason: "shared boundary edge no longer exists".into(),
                        }
                    })?;
                    reuse::edge_key(topo, edge, deflection, angular_tol, circle_floor)
                })
                .collect::<Result<Vec<_>, crate::OperationsError>>()?,
        )
    } else {
        None
    };
    let boundary_key = edge_keys
        .as_ref()
        .map(|keys| {
            reuse::boundary_key(
                topo,
                all_faces,
                &edge_indices,
                keys,
                deflection,
                angular_tol,
                circle_floor,
            )
        })
        .transpose()?;
    let retained = reuse_session.as_mut().and_then(|session| {
        boundary_key
            .as_ref()
            .and_then(|key| session.boundary(key, &edge_indices))
    });
    let mut plan = if let Some(plan) = retained {
        plan
    } else {
        let plan = build_boundary_plan(
            topo,
            &edge_face_map,
            all_faces,
            &edge_indices,
            edge_keys.as_deref(),
            deflection,
            angular_tol,
            circle_floor,
            reuse_session.as_mut(),
        )?;
        if let (Some(session), Some(key)) = (reuse_session.as_mut(), boundary_key) {
            session.store_boundary(key, &plan);
        }
        plan
    };

    // When tracking, `tri_faces` runs parallel to the mesh triangles:
    // tri_faces[t] is the index (into `all_faces`) of the face that produced
    // triangle t. The ungrouped caller skips this bookkeeping entirely.
    let mut tri_faces: Option<Vec<u32>> = track_faces.then(Vec::new);
    #[allow(clippy::items_after_statements)]
    struct CdtJob {
        face_index: u32,
        pts2d: Vec<remus_math::vec::Point2>,
        outer_count: usize,
        inner_wire_ranges: Vec<(usize, usize)>,
        all_global_ids: Vec<Option<u32>>,
        all_positions: Vec<Point3>,
        normal: Vec3,
        is_reversed: bool,
    }
    #[allow(clippy::items_after_statements)]
    type CdtResult = Result<super::planar::PlanarCdtOutput, crate::OperationsError>;
    /// A staged holed-planar triangulation: triangles plus the 3D/global
    /// data to emit them after the reconcile (stage C, part 3).
    #[allow(clippy::items_after_statements)]
    struct StagedCdt {
        face_index: u32,
        tris: Vec<(usize, usize, usize)>,
        n_input: usize,
        all_positions: Vec<Point3>,
        all_global_ids: Vec<Option<u32>>,
        steiner_positions: Vec<Point3>,
        steiner_gids: Vec<u32>,
        normal: Vec3,
        is_reversed: bool,
    }

    let mut cdt_jobs: Vec<CdtJob> = Vec::new();
    let mut other_face_indices: Vec<usize> = Vec::new();

    drop(sampling);
    let planar = crate::performance::span("mesh.planar-cdt");
    // Stage B (PERF-D03): local triangulation. Holed-planar faces snapshot
    // the plan's chains into independent CDT jobs; every other face waits
    // for stage C. Job construction only reads the plan — collecting a job
    // never mutates shared state, which is what makes the jobs safe to run
    // in parallel (native) or sequentially (WASM) with identical results.
    for (fi, &face_id) in all_faces.iter().enumerate() {
        let face_data = topo.face(face_id)?;
        let has_inner = !face_data.inner_wires().is_empty();
        if let FaceSurface::Plane { normal, .. } = face_data.surface()
            && has_inner
        {
            let normal = *normal;
            let is_reversed = face_data.is_reversed();
            let wire = topo.wire(face_data.outer_wire())?;
            let tol = 1e-10;

            let (mut all_positions, mut all_global_ids) = plan.collect_wire_vertices(wire, tol);

            remove_closing_duplicate_global(
                &mut all_positions,
                &mut all_global_ids,
                &plan.merged.positions,
                tol,
            );
            let outer_count = all_positions.len();

            let mut inner_wire_ranges: Vec<(usize, usize)> = Vec::new();
            for &iw_id in face_data.inner_wires() {
                let iw = topo.wire(iw_id)?;
                let start = all_positions.len();
                let (inner_pos, inner_gids) = plan.collect_wire_vertices(iw, tol);
                let mut inner_flat_ids: Vec<u32> = Vec::with_capacity(inner_gids.len());
                let mut next_sentinel = u32::MAX;
                for (pos, gid_opt) in inner_pos.into_iter().zip(inner_gids) {
                    let gid = gid_opt.unwrap_or_else(|| {
                        debug_assert!(false, "inner wire vertex had no global ID");
                        let s = next_sentinel;
                        next_sentinel = next_sentinel.wrapping_sub(1);
                        s
                    });
                    inner_flat_ids.push(gid);
                    all_positions.push(pos);
                    all_global_ids.push(Some(gid));
                }
                if inner_flat_ids.len() > 2 {
                    remove_closing_duplicate_ids(&mut inner_flat_ids, &plan.merged.positions, tol);
                    let expected_end = start + inner_flat_ids.len();
                    all_positions.truncate(expected_end);
                    all_global_ids.truncate(expected_end);
                }
                let end = all_positions.len();
                inner_wire_ranges.push((start, end));
            }

            let pts2d: Vec<remus_math::vec::Point2> = all_positions
                .iter()
                .map(|&p| project_by_normal(p, normal))
                .collect();

            #[allow(clippy::cast_possible_truncation)]
            cdt_jobs.push(CdtJob {
                face_index: fi as u32,
                pts2d,
                outer_count,
                inner_wire_ranges,
                all_global_ids,
                all_positions,
                normal,
                is_reversed,
            });
            continue;
        }
        other_face_indices.push(fi);
    }

    let cdt_keys: Vec<_> = cdt_jobs
        .iter()
        .map(|job| {
            reuse_session
                .as_ref()
                .map(|_| reuse::planar_key(&job.pts2d, job.outer_count, &job.inner_wire_ranges))
        })
        .collect();
    let retained: Vec<_> = cdt_keys
        .iter()
        .map(|key| {
            reuse_session
                .as_mut()
                .and_then(|session| key.as_ref().and_then(|key| session.planar(key)))
        })
        .collect();
    let run = |(job, retained): (&CdtJob, &Option<super::planar::PlanarCdtOutput>)| {
        retained.as_ref().map_or_else(
            || run_planar_cdt(&job.pts2d, job.outer_count, &job.inner_wire_ranges),
            |output| Ok(output.clone()),
        )
    };
    #[cfg(not(target_arch = "wasm32"))]
    let cdt_results: Vec<CdtResult> = if cdt_jobs.len() >= 2 {
        use rayon::prelude::*;
        cdt_jobs.par_iter().zip(&retained).map(run).collect()
    } else {
        cdt_jobs.iter().zip(&retained).map(run).collect()
    };
    #[cfg(target_arch = "wasm32")]
    let cdt_results: Vec<CdtResult> = cdt_jobs.iter().zip(&retained).map(run).collect();
    if let Some(session) = reuse_session.as_mut() {
        for ((key, retained), result) in cdt_keys.into_iter().zip(&retained).zip(&cdt_results) {
            if retained.is_none()
                && let (Some(key), Ok(output)) = (key, result)
            {
                session.store_planar(key, output);
            }
        }
    }

    // Where the planar CDT jobs' triangles start, so a job whose boundary
    // segment another job Steiner-split can be repaired after all of them
    // have emitted (see `split_triangles_spanning_boundary_splits`).
    let cdt_index_start = plan.merged.indices.len();
    let cdt_face_start = tri_faces.as_ref().map_or(0, Vec::len);

    // Stage C, part 1 (PERF-D03): stage local triangulation. Each job's
    // triangles wait while its boundary-refinement requests are collected
    // as data. Nothing here mutates the shared chains, so staging is
    // independent of job completion order; Steiner lifting keeps face order
    // (first writer of a merge-grid cell wins, as in the pool build).
    let mut staged: Vec<StagedCdt> = Vec::with_capacity(cdt_jobs.len());
    let mut refinement_requests: Vec<BoundaryRefinementRequest> = Vec::new();

    for (job, result) in cdt_jobs.into_iter().zip(cdt_results) {
        let (tris, steiner) = result?;

        // Lift constraint-recovery Steiner points to 3D global vertices. A
        // Steiner point that lies ON a shared boundary edge becomes a
        // refinement REQUEST on that edge's shared sample chain (reconciled
        // below) so the NEIGHBOUR faces pick it up — without this the
        // neighbour spans the original segment in one piece and the mesh
        // cracks at a T-junction. Requests are data: the chains are
        // untouched until every job has been staged.
        let n_input = job.all_positions.len();
        let mut steiner_positions: Vec<Point3> = Vec::with_capacity(steiner.len());
        for p2d in &steiner {
            steiner_positions.push(unproject_point(*p2d, job.normal, &job.all_positions[0]));
        }
        let steiner_gids = plan.lift_steiner_points(steiner_positions.clone(), job.normal);
        if !steiner.is_empty() {
            let ring_segments: Vec<(usize, usize)> = (0..job.outer_count)
                .map(|i| (i, (i + 1) % job.outer_count))
                .chain(job.inner_wire_ranges.iter().flat_map(|&(st, en)| {
                    (st..en).map(move |i| (i, if i + 1 == en { st } else { i + 1 }))
                }))
                .collect();
            let mut per_segment: DetHashMap<(usize, usize), Vec<(f64, u32)>> =
                DetHashMap::default();
            for (si, p2d) in steiner.iter().enumerate() {
                for &(i, j) in &ring_segments {
                    let a = job.pts2d[i];
                    let b = job.pts2d[j];
                    let ab = (b.x() - a.x(), b.y() - a.y());
                    let len2 = ab.0 * ab.0 + ab.1 * ab.1;
                    if len2 < 1e-24 {
                        continue;
                    }
                    let ap = (p2d.x() - a.x(), p2d.y() - a.y());
                    let t = (ap.0 * ab.0 + ap.1 * ab.1) / len2;
                    if !(1e-9..=1.0 - 1e-9).contains(&t) {
                        continue;
                    }
                    let cross = ap.0 * ab.1 - ap.1 * ab.0;
                    if cross * cross / len2 < 1e-18 {
                        per_segment
                            .entry((i, j))
                            .or_default()
                            .push((t, steiner_gids[si]));
                        break;
                    }
                }
            }
            for ((i, j), mut run) in per_segment {
                run.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
                let (Some(gi), Some(gj)) = (job.all_global_ids[i], job.all_global_ids[j]) else {
                    continue;
                };
                if gi == gj {
                    continue;
                }
                refinement_requests.push(BoundaryRefinementRequest::new(
                    job.face_index,
                    gi,
                    gj,
                    &run,
                    false,
                ));
            }
        }

        staged.push(StagedCdt {
            face_index: job.face_index,
            tris,
            n_input,
            all_positions: job.all_positions,
            all_global_ids: job.all_global_ids,
            steiner_positions,
            steiner_gids,
            normal: job.normal,
            is_reversed: job.is_reversed,
        });
    }

    // Stage C, part 2 (PERF-D03): reconcile. Merged runs splice each shared
    // segment exactly once, in sorted segment order, so every incident face
    // observes the same final subdivision regardless of job order. Bounded:
    // excess fails closed with no partial mesh.
    let boundary_splits = plan.reconcile(refinement_requests)?;
    // Structural self-check: tolerances, policy, points/params/chains, and
    // per-edge authorities agree with the topology. Debug-only; zero
    // release cost.
    debug_assert!(plan.validate_structure(topo).is_ok());

    // Stage C, part 3 (PERF-D03): deterministic assembly of the staged
    // holed-planar triangulations, in face-set order. Staged jobs keep the
    // order they were collected in (face-set order), so emission — and the
    // parallel `tri_faces` attribution — is identical on every run, thread
    // count, and platform.
    for staged_job in &staged {
        let pos_of = |i: usize| -> Point3 {
            if i < staged_job.n_input {
                staged_job.all_positions[i]
            } else {
                staged_job.steiner_positions[i - staged_job.n_input]
            }
        };
        let gid_of = |i: usize| -> u32 {
            if i < staged_job.n_input {
                staged_job.all_global_ids[i].unwrap_or(0)
            } else {
                staged_job.steiner_gids[i - staged_job.n_input]
            }
        };

        // Decided on the whole triangulation, not its first triangle
        // (see `winding_opposes_normal`).
        let needs_flip = !staged_job.tris.is_empty()
            && super::planar::winding_opposes_normal(
                staged_job
                    .tris
                    .iter()
                    .map(|&(i0, i1, i2)| (pos_of(i0), pos_of(i1), pos_of(i2))),
                staged_job.normal,
            ) != staged_job.is_reversed;

        for &(i0, i1, i2) in &staged_job.tris {
            let g0 = gid_of(i0);
            let g1 = gid_of(i1);
            let g2 = gid_of(i2);
            if let Some(tf) = tri_faces.as_mut() {
                tf.push(staged_job.face_index);
            }
            if needs_flip {
                plan.merged.indices.push(g0);
                plan.merged.indices.push(g2);
                plan.merged.indices.push(g1);
            } else {
                plan.merged.indices.push(g0);
                plan.merged.indices.push(g1);
                plan.merged.indices.push(g2);
            }
        }
    }

    // The reconcile above reaches only the faces tessellated AFTER the
    // CDT jobs. Every staged job was triangulated up front, so a neighbour
    // that is itself a holed plane still spans the split segment in one
    // triangle: a T-junction crack along the shared edge (a countersunk
    // bracket's floor cap Steiner-split its edge with the arm face that
    // carries an emboss hole, leaving three open mesh edges). Split those
    // triangles at the recorded Steiner points so both sides share every
    // vertex. This is the proven repair route: bounded by the chain lengths
    // (see the budget inside), never an open-ended fixed-point loop.
    if !boundary_splits.is_empty() {
        split_triangles_spanning_boundary_splits(
            &mut plan.merged.indices,
            cdt_index_start,
            tri_faces.as_mut().map(|tf| (tf, cdt_face_start)),
            boundary_splits,
        );
    }

    drop(planar);
    let curved = crate::performance::span("mesh.curved-faces");
    // Stage D (PERF-D03): every remaining face triangulates directly
    // against the final reconciled chains, so neighbours of a Steiner-split
    // segment pick up the same vertices the repair above gave the staged
    // jobs. Tolerances and the display-vs-boolean policy are read from the
    // plan (single source of truth — they match the locals by
    // construction). Curved families keep their established
    // structured/CDT/snap dispatch and fallback behaviour; only the plan
    // they read from is now explicit.
    //
    // PERF-D01: with this thread's face mesh cache enabled, a face whose
    // content key (surface, wires, final boundary chains, tolerances) matches
    // a retained capture up to a rigid translation is replayed instead of
    // re-meshed; every other face is meshed as before and captured.
    // Exact equators changed primitive spheres from the analytic grid to the
    // denser trimmed-cap path. Restore the display grid only when the entire
    // solid is two complementary hemispheres with the same equator. A planar
    // cap or a trimmed neighbour still needs every shared rim sample.
    let allow_analytic_hemisphere =
        !circle_floor && is_analytic_sphere(topo, all_faces, deflection, angular_tol)?;
    let wall_fill = match boundary_mode {
        MeshBoundaryMode::ClosedSparseDisplay => face_cache::WallFill::SparseDisplay,
        MeshBoundaryMode::ClosedSolid
        | MeshBoundaryMode::ClosedDisplayPositions
        | MeshBoundaryMode::OpenSheet
        | MeshBoundaryMode::ClosedMeasurement
        | MeshBoundaryMode::OpenMeasurement => face_cache::WallFill::Even,
    };
    let mut cache_session = face_cache::Session::begin(retention);
    // Vertices below `pool_len` are the shared boundary pool (and planar
    // Steiner points); each curved face's own vertices follow.
    let pool_len = plan.merged.positions.len();
    let mut curved_ranges: Vec<FaceTriangles> = Vec::with_capacity(other_face_indices.len());
    for &fi in &other_face_indices {
        let face_id = all_faces[fi];
        let face_start = plan.merged.indices.len() / 3;
        #[allow(clippy::cast_possible_truncation)]
        let mut record = |merged: &TriangleMesh| {
            curved_ranges.push(FaceTriangles {
                face: face_id,
                face_index: fi as u32,
                start: face_start,
                end: merged.indices.len() / 3,
            });
        };
        let cylinder_strip = if matches!(boundary_mode, MeshBoundaryMode::ClosedDisplayPositions)
            && !plan.policy.circle_floor
            && angular_tol > 0.0
            && cylinder_strip_eligible(topo, face_id)
        {
            face_cache::CylinderStripPolicy::CertifyInWorldSpace
        } else {
            face_cache::CylinderStripPolicy::Ineligible
        };
        let allow_latitude_cap = !plan.policy.circle_floor
            && has_trimmed_same_sphere_neighbor(topo, face_id, &edge_face_map)?;
        let mut capture = None;
        if let Some(session) = cache_session.as_mut()
            && let Ok((key, boundary)) = face_cache::face_key(
                topo,
                face_id,
                face_cache::MeshRequest {
                    deflection: plan.deflection,
                    angular_tol: plan.angular_tol,
                    circle_floor: plan.policy.circle_floor,
                    allow_latitude_cap,
                    allow_analytic_hemisphere,
                    cylinder_strip,
                    wall_fill,
                },
                &plan.edge_chains,
                &plan.merged.positions,
                body,
            )
        {
            match session.try_replay(
                face_id,
                &key,
                boundary,
                &mut plan.merged,
                &mut plan.point_to_global,
            ) {
                Ok(()) => {
                    if let Some(tf) = tri_faces.as_mut() {
                        #[allow(clippy::cast_possible_truncation)]
                        tf.resize(plan.merged.indices.len() / 3, fi as u32);
                    }
                    record(&plan.merged);
                    continue;
                }
                Err(boundary) => {
                    let start = face_cache::Session::capture_start(
                        &boundary,
                        &plan.merged,
                        &plan.point_to_global,
                    );
                    capture = Some((key, boundary, start));
                }
            }
        }
        let nurbs_frame_chart = tessellate_face_with_shared_edges(
            topo,
            face_id,
            plan.deflection,
            plan.angular_tol,
            plan.policy.circle_floor,
            allow_latitude_cap,
            allow_analytic_hemisphere,
            cylinder_strip,
            wall_fill,
            body,
            &plan.edge_chains,
            &mut plan.merged,
            &mut plan.point_to_global,
        )?;
        if let (Some(session), Some((key, boundary, start))) = (cache_session.as_mut(), capture) {
            session.capture_finish(
                face_id,
                key,
                boundary,
                &start,
                nurbs_frame_chart,
                &plan.merged,
                &plan.point_to_global,
            );
        }
        // Attribute every triangle appended by this face so `tri_faces` stays
        // parallel to the triangle list.
        if let Some(tf) = tri_faces.as_mut() {
            #[allow(clippy::cast_possible_truncation)]
            tf.resize(plan.merged.indices.len() / 3, fi as u32);
        }
        record(&plan.merged);
    }
    // Faces bounding a sliver thinner than the deflection may both draw the
    // same chord between two shared boundary vertices (#2375): split it in
    // all but one of them, on their own carriers. A no-op on every mesh
    // whose pool edges are each used at most twice.
    split_shared_interior_chords(
        topo,
        &mut plan.merged,
        pool_len,
        &curved_ranges,
        tri_faces.as_mut(),
    )?;

    drop(curved);
    if !matches!(
        boundary_mode,
        MeshBoundaryMode::ClosedMeasurement
            | MeshBoundaryMode::OpenMeasurement
            | MeshBoundaryMode::ClosedDisplayPositions
    ) {
        let normals = crate::performance::span("mesh.boundary-normals");
        let n_verts = plan.merged.positions.len();
        let tri_count = plan.merged.indices.len() / 3;

        let mut needs_normal = vec![false; n_verts];
        for i in 0..n_verts {
            let n = &plan.merged.normals[i];
            if n.x().abs() < 1e-30 && n.y().abs() < 1e-30 && n.z().abs() < 1e-30 {
                needs_normal[i] = true;
            }
        }

        {
            let mut vertex_faces: DetHashMap<usize, DetHashSet<FaceId>> = DetHashMap::default();
            for (&edge_idx, global_ids) in &plan.edge_chains {
                if let Some(face_ids) = edge_face_map.get(&edge_idx) {
                    for &gid in global_ids {
                        let gi = gid as usize;
                        if gi < n_verts && needs_normal[gi] {
                            let entry = vertex_faces.entry(gi).or_default();
                            for &fid in face_ids {
                                entry.insert(fid);
                            }
                        }
                    }
                }
            }

            let mut fallback_needed = vec![false; n_verts];
            // One coarse projection grid per NURBS face, built on its first
            // fresh contribution, instead of one per projected vertex.
            let mut seed_grids: DetHashMap<FaceId, Option<SeedGrid>> = DetHashMap::default();
            // The carrier each face was meshed on (see `cone_chart`), read
            // once per face: only lower-nappe cone walls differ from the
            // stored one, and their boundary normals are that chart's.
            let mut charted_surfaces: DetHashMap<FaceId, FaceSurface> = DetHashMap::default();
            for &fid in all_faces {
                if let std::borrow::Cow::Owned(charted) = chart_face(topo, fid)? {
                    charted_surfaces.insert(fid, charted.surface().clone());
                }
            }
            for i in 0..n_verts {
                if !needs_normal[i] {
                    continue;
                }
                let pos = plan.merged.positions[i];
                let mut normal_sum = Vec3::new(0.0, 0.0, 0.0);
                let mut count = 0_u32;
                if let Some(faces) = vertex_faces.get(&i) {
                    for &fid in faces {
                        if let Ok(face_data) = topo.face(fid) {
                            #[allow(clippy::cast_possible_truncation)]
                            let gid = i as u32;
                            // A replayed face supplies its cached oriented
                            // contribution; the summation order is unchanged.
                            let cached = cache_session
                                .as_ref()
                                .map_or(face_cache::NormalSlot::Unknown, |session| {
                                    session.cached_normal(fid, gid)
                                });
                            let contribution = match cached {
                                face_cache::NormalSlot::Known(normal) => normal,
                                face_cache::NormalSlot::Unknown => {
                                    let surf = charted_surfaces
                                        .get(&fid)
                                        .unwrap_or_else(|| face_data.surface());
                                    let grid = seed_grids.entry(fid).or_default();
                                    let fresh = super::surface_normal::face_chart_normal_with_grid(
                                        surf, pos, grid,
                                    )
                                    .map(|n| {
                                        if face_data.is_reversed() {
                                            Vec3::new(-n.x(), -n.y(), -n.z())
                                        } else {
                                            n
                                        }
                                    });
                                    if let Some(session) = cache_session.as_mut() {
                                        session.record_normal(fid, gid, fresh);
                                    }
                                    fresh
                                }
                            };
                            if let Some(oriented) = contribution {
                                normal_sum += oriented;
                                count += 1;
                            }
                        }
                    }
                }
                if count > 0 {
                    plan.merged.normals[i] =
                        normal_sum.normalize().unwrap_or(Vec3::new(0.0, 0.0, 1.0));
                } else {
                    fallback_needed[i] = true;
                }
            }

            if fallback_needed.iter().any(|&f| f) {
                let mut accum: Vec<Vec3> = vec![Vec3::new(0.0, 0.0, 0.0); n_verts];
                for t in 0..tri_count {
                    let i0 = plan.merged.indices[t * 3] as usize;
                    let i1 = plan.merged.indices[t * 3 + 1] as usize;
                    let i2 = plan.merged.indices[t * 3 + 2] as usize;
                    let a = plan.merged.positions[i1] - plan.merged.positions[i0];
                    let b = plan.merged.positions[i2] - plan.merged.positions[i0];
                    let face_normal = a.cross(b);
                    if fallback_needed.get(i0).copied().unwrap_or(false) {
                        accum[i0] += face_normal;
                    }
                    if fallback_needed.get(i1).copied().unwrap_or(false) {
                        accum[i1] += face_normal;
                    }
                    if fallback_needed.get(i2).copied().unwrap_or(false) {
                        accum[i2] += face_normal;
                    }
                }
                for i in 0..n_verts {
                    if fallback_needed[i] {
                        plan.merged.normals[i] =
                            accum[i].normalize().unwrap_or(Vec3::new(0.0, 0.0, 1.0));
                    }
                }
            }
        }

        drop(normals);
    }
    let _post = crate::performance::span("mesh.weld-dedupe-gap-fill");
    if let Some(session) = cache_session {
        session.commit();
    }

    let closed = matches!(
        boundary_mode,
        MeshBoundaryMode::ClosedSolid
            | MeshBoundaryMode::ClosedSparseDisplay
            | MeshBoundaryMode::ClosedMeasurement
            | MeshBoundaryMode::ClosedDisplayPositions
    );
    let had_boundary = closed
        && super::mesh_ops::weld_boundary_vertices_cached(
            &mut plan.merged,
            plan.deflection,
            tri_faces.as_mut(),
            reuse_session.as_mut(),
        );
    // Deduplication always sees the post-weld indices and fresh position
    // equivalence classes. Reuse cannot mask a new weld or coincident face.
    let deduped = super::mesh_ops::dedupe_coincident_triangles_cached(
        &mut plan.merged,
        tri_faces.as_mut(),
        reuse_session.as_mut(),
    );
    if closed && (had_boundary || deduped) {
        fill_sub_deflection_triangular_gaps(&mut plan.merged, plan.deflection, tri_faces.as_mut());
    }

    if allow_analytic_hemisphere {
        // The smooth equator's topology partitions need not coincide with the
        // analytic grid. Discard unused pool samples before transferring the
        // display mesh; keep face groups and all used vertex values verbatim.
        let mesh = &mut plan.merged;
        let mut remap = vec![u32::MAX; mesh.positions.len()];
        for &index in &mesh.indices {
            remap[index as usize] = 0;
        }
        let mut next = 0;
        for old in 0..mesh.positions.len() {
            if remap[old] != u32::MAX {
                remap[old] = next as u32;
                mesh.positions[next] = mesh.positions[old];
                mesh.normals[next] = mesh.normals[old];
                next += 1;
            }
        }
        mesh.positions.truncate(next);
        mesh.normals.truncate(next);
        for index in &mut mesh.indices {
            *index = remap[*index as usize];
        }
    }

    Ok((plan.merged, tri_faces, all_faces.len()))
}

/// Split every triangle in `indices[start..]` whose edge spans a boundary
/// segment that a planar CDT job's constraint recovery Steiner-split.
///
/// `splits` maps a segment's undirected global pair `(lo, hi)` to the Steiner
/// vertices recovery placed on it, each with its parameter from `lo` towards
/// `hi`. Several jobs may split the same segment (at the same or different
/// points), so the points are merged into one ordered chain per segment, and
/// ANY triangle edge joining two chain members that are not adjacent in it —
/// the unsplit segment itself, or one half of a differently split one — is
/// replaced by a fan from the opposite vertex through the members between
/// them. The fan keeps the triangle's winding (each piece reuses the edge's
/// direction) and adds no vertex that is not already shared, and a point
/// strictly inside a segment is never collinear with the opposite vertex of
/// a non-degenerate triangle, so every piece has positive area.
///
/// `tri_faces`, when tracked, is the parallel per-triangle face list and the
/// offset of the same range in it; each piece inherits its triangle's face.
pub(super) fn split_triangles_spanning_boundary_splits(
    indices: &mut Vec<u32>,
    start: usize,
    tri_faces: Option<(&mut Vec<u32>, usize)>,
    splits: DetHashMap<(u32, u32), Vec<(f64, u32)>>,
) {
    // One ordered vertex chain per split segment, and each member's place in
    // the chains it belongs to.
    let mut chains: Vec<Vec<u32>> = Vec::with_capacity(splits.len());
    let mut member: DetHashMap<u32, Vec<(usize, usize)>> = DetHashMap::default();
    let mut keys: Vec<_> = splits.into_iter().collect();
    keys.compact_sort_by_key(|&(key, _)| key);
    for ((lo, hi), mut points) in keys {
        points.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut chain = vec![lo];
        for (_, gid) in points {
            if !chain.contains(&gid) && gid != hi {
                chain.push(gid);
            }
        }
        chain.push(hi);
        let ci = chains.len();
        for (pos, &gid) in chain.iter().enumerate() {
            member.entry(gid).or_default().push((ci, pos));
        }
        chains.push(chain);
    }
    // The chain members strictly between `a` and `b`, ordered from `a`, when
    // `a`–`b` skips over at least one of them.
    let between = |a: u32, b: u32| -> Option<Vec<u32>> {
        let (ma, mb) = (member.get(&a)?, member.get(&b)?);
        for &(ca, pa) in ma {
            for &(cb, pb) in mb {
                if ca != cb || pa.abs_diff(pb) < 2 {
                    continue;
                }
                let chain = &chains[ca];
                return Some(if pa < pb {
                    chain[pa + 1..pb].to_vec()
                } else {
                    chain[pb + 1..pa].iter().rev().copied().collect()
                });
            }
        }
        None
    };

    let tri_start = start / 3;
    let tri_count = indices.len() / 3;
    let (mut faces_out, face_offset) = match &tri_faces {
        Some((_, offset)) => (Some(Vec::with_capacity(tri_count - tri_start)), *offset),
        None => (None, 0),
    };
    let mut indices_out: Vec<u32> = Vec::with_capacity(indices.len() - start);
    let mut stack: Vec<[u32; 3]> = Vec::new();
    for t in tri_start..tri_count {
        let face = tri_faces
            .as_ref()
            .and_then(|(tf, offset)| tf.get(offset + (t - tri_start)).copied());
        stack.push([indices[t * 3], indices[t * 3 + 1], indices[t * 3 + 2]]);
        // Each split strictly shortens the spanning edge's chain gap, so the
        // pieces of one triangle are bounded by the chain lengths; the cap is
        // a backstop against malformed input, not a tuning knob.
        let mut budget = 4 * chains.iter().map(Vec::len).sum::<usize>() + 8;
        while let Some(tri) = stack.pop() {
            let split = if budget == 0 {
                None
            } else {
                (0..3).find_map(|e| {
                    let (a, b, c) = (tri[e], tri[(e + 1) % 3], tri[(e + 2) % 3]);
                    between(a, b).map(|mids| (a, b, c, mids))
                })
            };
            if let Some((a, b, c, mids)) = split {
                budget -= 1;
                let mut prev = a;
                for &m in mids.iter().chain(std::iter::once(&b)) {
                    stack.push([prev, m, c]);
                    prev = m;
                }
            } else {
                indices_out.extend_from_slice(&tri);
                if let Some(out) = faces_out.as_mut() {
                    // Tracked lists are parallel by construction, so the face
                    // is always present; the default only keeps the two
                    // lists the same length if that ever breaks.
                    out.push(face.unwrap_or_default());
                }
            }
        }
    }
    indices.truncate(start);
    indices.extend(indices_out);
    if let (Some((tf, _)), Some(out)) = (tri_faces, faces_out) {
        tf.truncate(face_offset);
        tf.extend(out);
    }
}

/// Display mesh of a cylinder or cone wall into the shared pool, for
/// [`tessellate_face_with_shared_edges`].
///
/// A cylinder wall whose touching inner cycles join its outer wire into one
/// walk (`remus_topology::touching_cycles`: a unified boss wall's seam slit
/// and upper ring) is first meshed by the chart CDT over that walk, the only
/// mesher that reads it. The attempt only adds a mesh: if it fails or emits
/// nothing, the pool (positions, normals, indices and merge map) is restored
/// exactly and the wall takes the structured band, apex fan, CDT and snap
/// paths over its stored wires ([`tessellate_revolved_wall_stored`]), so the
/// result is exactly theirs, as for every other wall.
#[allow(clippy::too_many_arguments)]
fn tessellate_revolved_wall_shared(
    topo: &Topology,
    face_id: FaceId,
    face_data: &Face,
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
    allow_cylinder_strip: bool,
    wall_fill: face_cache::WallFill,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<(), crate::OperationsError> {
    if super::nonplanar::has_spliced_cylinder_walks(topo, face_data).unwrap_or(false) {
        let pos_save = merged.positions.len();
        let nrm_save = merged.normals.len();
        let idx_save = merged.indices.len();
        let map_save = point_to_global.clone();
        let attempt = super::nonplanar::with_spliced_cylinder_walks(|| {
            tessellate_nonplanar_cdt_filled(
                topo,
                face_id,
                face_data,
                deflection,
                angular_tol,
                circle_floor,
                allow_cylinder_strip,
                wall_fill,
                edge_global_indices,
                merged,
                point_to_global,
            )
        });
        if attempt.is_ok() && merged.indices.len() > idx_save {
            return Ok(());
        }
        merged.positions.truncate(pos_save);
        merged.normals.truncate(nrm_save);
        merged.indices.truncate(idx_save);
        *point_to_global = map_save;
    }
    tessellate_revolved_wall_stored(
        topo,
        face_id,
        face_data,
        deflection,
        angular_tol,
        circle_floor,
        allow_cylinder_strip,
        wall_fill,
        edge_global_indices,
        merged,
        point_to_global,
    )
}

/// The stored-wire display mesh of a cylinder or cone wall into the shared
/// pool: the structured band, apex fan, CDT and snap paths, for
/// [`tessellate_revolved_wall_shared`].
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn tessellate_revolved_wall_stored(
    topo: &Topology,
    face_id: FaceId,
    face_data: &Face,
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
    allow_cylinder_strip: bool,
    wall_fill: face_cache::WallFill,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<(), crate::OperationsError> {
    let (all_line_circle, band_eligible) = {
        let wire = topo.wire(face_data.outer_wire())?;
        let lc = wire.edges().iter().all(|oe| {
            topo.edge(oe.edge())
                .is_ok_and(|e| matches!(e.curve(), EdgeCurve::Line | EdgeCurve::Circle(_)))
        });
        // The structured band also handles wavy mixed rims (winding-chain
        // separators carry marched-NURBS pieces); it verifies the cycle
        // structure itself and declines anything else.
        let be = lc
            || wire.edges().iter().all(|oe| {
                topo.edge(oe.edge()).is_ok_and(|e| {
                    matches!(
                        e.curve(),
                        EdgeCurve::Line | EdgeCurve::Circle(_) | EdgeCurve::NurbsCurve(_)
                    ) || matches!(e.curve(),EdgeCurve::Ellipse(ellipse) if (ellipse.semi_major()-ellipse.semi_minor()).abs() <= ellipse.semi_major()*1e-10)
                })
            });
        (lc, be)
    };
    let is_standard_rect = all_line_circle && topo.wire(face_data.outer_wire())?.edges().len() <= 4;

    // Prefer a structured band built from the shared rim vertices — it
    // is watertight by construction and avoids the snap path's proximity
    // reconciliation, which cracks drilled holes at certain radius/
    // deflection combos (issue #696). Tried for ANY Line/Circle wire, not
    // just the 4-edge canonical shape: a boolean can deliver a full band
    // whose rims are split into arc chains (cone∪box inscribed-rim), which
    // the band mesher now handles; it still returns false for anything
    // that is not a two-full-rim band.
    let band = if band_eligible {
        revolution_band_shared(
            topo,
            face_data,
            edge_global_indices,
            merged,
            StalledRims::Decline,
        )?
    } else {
        BandOutcome::Declined
    };
    let band_handled = band == BandOutcome::Meshed;
    // A point-tipped cone has only one rim, so the two-rim band path
    // declines it. The apex fan also qualifies a connected full-turn
    // mixed rim, preserving its shared side-wall section vertices, and an
    // oblique section's conics winding once round the apex.
    let apex_handled = !band_handled
        && tessellate_cone_apex_fan_shared(
            topo,
            face_data,
            edge_global_indices,
            merged,
            deflection,
        )?;

    if band_handled || apex_handled {
        // done — watertight structured band or apex fan emitted
        return Ok(());
    }
    if band != BandOutcome::Stalled {
        return revolved_wall_fallback(
            topo,
            face_id,
            face_data,
            deflection,
            angular_tol,
            circle_floor,
            allow_cylinder_strip,
            wall_fill,
            is_standard_rect,
            edge_global_indices,
            merged,
            point_to_global,
        );
    }
    // A wavy rim that stands still in angle (a boss-seam fillet's contact
    // climbing the wall, esaueng/remus#2115) folds the angle-ordered sweep.
    // The fallback meshes the wall in its chart; it is kept only when the
    // wall's own patch closes on its boundary, and otherwise the band sweeps
    // the rim as it always did, so declining never leaves a wall worse.
    let pos_save = merged.positions.len();
    let nrm_save = merged.normals.len();
    let idx_save = merged.indices.len();
    let map_save = point_to_global.clone();
    let fallback = revolved_wall_fallback(
        topo,
        face_id,
        face_data,
        deflection,
        angular_tol,
        circle_floor,
        allow_cylinder_strip,
        wall_fill,
        is_standard_rect,
        edge_global_indices,
        merged,
        point_to_global,
    );
    if fallback.is_ok()
        && wall_patch_closed(
            topo,
            face_data,
            edge_global_indices,
            &merged.positions,
            &merged.indices[idx_save..],
        )?
    {
        return Ok(());
    }
    merged.positions.truncate(pos_save);
    merged.normals.truncate(nrm_save);
    merged.indices.truncate(idx_save);
    *point_to_global = map_save;
    if revolution_band_shared(
        topo,
        face_data,
        edge_global_indices,
        merged,
        StalledRims::Sweep,
    )? == BandOutcome::Meshed
    {
        return Ok(());
    }
    revolved_wall_fallback(
        topo,
        face_id,
        face_data,
        deflection,
        angular_tol,
        circle_floor,
        allow_cylinder_strip,
        wall_fill,
        is_standard_rect,
        edge_global_indices,
        merged,
        point_to_global,
    )
}

/// The chart meshes of a cylinder or cone wall the structured band and apex
/// fan did not take: the CDT over the shared pool, then the snap path, for
/// [`tessellate_revolved_wall_stored`].
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn revolved_wall_fallback(
    topo: &Topology,
    face_id: FaceId,
    face_data: &Face,
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
    allow_cylinder_strip: bool,
    wall_fill: face_cache::WallFill,
    is_standard_rect: bool,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<(), crate::OperationsError> {
    if is_standard_rect {
        // Partial (non-full-revolution) hole-free bands have a genuine
        // simple polygon UV boundary, so CDT over the shared pool ids
        // is watertight by construction. The snap path re-samples the
        // rim independently and cracks at fine deflections when its
        // segment count diverges from the pool's (the #696 class, seen
        // on gridfinity socket cone/cylinder corner rings). Faces with
        // inner wires keep the snap path, whose face mesh uses the
        // dedicated hole-aware cylindrical CDT before snapping every
        // outer and inner boundary vertex into this shared pool.
        let mut cdt_handled = false;
        if face_data.inner_wires().is_empty() {
            let pos_save = merged.positions.len();
            let nrm_save = merged.normals.len();
            let idx_save = merged.indices.len();
            let cdt_ok = tessellate_nonplanar_cdt_filled(
                topo,
                face_id,
                face_data,
                deflection,
                angular_tol,
                circle_floor,
                allow_cylinder_strip,
                wall_fill,
                edge_global_indices,
                merged,
                point_to_global,
            );
            if cdt_ok.is_err() || merged.indices.len() == idx_save {
                merged.positions.truncate(pos_save);
                merged.normals.truncate(nrm_save);
                merged.indices.truncate(idx_save);
                // The CDT attempt may have registered merge-map entries
                // for the now-truncated vertices; a later lookup would
                // return a global id past `positions.len()`.
                point_to_global.retain(|_, gid| (*gid as usize) < pos_save);
            } else {
                cdt_handled = true;
            }
        }
        if !cdt_handled {
            tessellate_nonplanar_snap(
                topo,
                face_id,
                face_data,
                deflection,
                angular_tol,
                circle_floor,
                edge_global_indices,
                merged,
                point_to_global,
            )?;
        }
    } else {
        let pos_save = merged.positions.len();
        let nrm_save = merged.normals.len();
        let idx_save = merged.indices.len();
        let cdt_ok = tessellate_nonplanar_cdt_filled(
            topo,
            face_id,
            face_data,
            deflection,
            angular_tol,
            circle_floor,
            allow_cylinder_strip,
            wall_fill,
            edge_global_indices,
            merged,
            point_to_global,
        );
        if cdt_ok.is_err() || merged.indices.len() == idx_save {
            merged.positions.truncate(pos_save);
            merged.normals.truncate(nrm_save);
            merged.indices.truncate(idx_save);
            // Same stale-merge-map hazard as the partial-band rollback
            // above: drop entries referencing the truncated vertices.
            point_to_global.retain(|_, gid| (*gid as usize) < pos_save);
            tessellate_nonplanar_snap(
                topo,
                face_id,
                face_data,
                deflection,
                angular_tol,
                circle_floor,
                edge_global_indices,
                merged,
                point_to_global,
            )?;
        }
    }
    Ok(())
}

/// Whether a wall's own triangles close on its boundary, the way its
/// neighbours will meet them, and face out of the wall.
///
/// The triangles are read before the caller's `is_reversed` flip, so each
/// faces along the carrier's outward normal, and each boundary segment of
/// the wire (consecutive shared-pool ids along a coedge) is used once in the
/// coedge's direction (against it on a reversed face): the neighbour across
/// it uses it the other way. A seam the wire runs both ways is then used once
/// each way; every other edge exactly once in each direction. A patch that
/// leaves a boundary segment uncovered or covers it twice, runs it the wrong
/// way (a reversed patch opens the assembled mesh), folds over itself, or
/// has a triangle wound into the wall fails.
fn wall_patch_closed(
    topo: &Topology,
    face_data: &Face,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    positions: &[Point3],
    indices: &[u32],
) -> Result<bool, crate::OperationsError> {
    if indices.is_empty() {
        return Ok(false);
    }
    let reversed = face_data.is_reversed();
    let mut boundary: DetHashMap<(u32, u32), u32> = DetHashMap::default();
    for &wire_id in std::iter::once(&face_data.outer_wire()).chain(face_data.inner_wires()) {
        for oe in topo.wire(wire_id)?.edges() {
            let Some(gids) = edge_global_indices.get(&oe.edge().index()) else {
                return Ok(false);
            };
            for pair in gids.windows(2) {
                if pair[0] == pair[1] {
                    continue;
                }
                // Pool ids run along the edge; the coedge runs it forward or
                // back, and the patch runs it against a reversed face.
                let along = if oe.is_forward() == reversed {
                    (pair[1], pair[0])
                } else {
                    (pair[0], pair[1])
                };
                *boundary.entry(along).or_insert(0) += 1;
            }
        }
    }
    let mut directed: DetHashMap<(u32, u32), u32> = DetHashMap::default();
    for t in indices.chunks_exact(3) {
        if t[0] == t[1] || t[1] == t[2] || t[2] == t[0] {
            return Ok(false);
        }
        let (Some(&a), Some(&b), Some(&c)) = (
            positions.get(t[0] as usize),
            positions.get(t[1] as usize),
            positions.get(t[2] as usize),
        ) else {
            return Ok(false);
        };
        // Into the wall: the triangle's normal against the carrier's.
        let centroid = Point3::new(
            (a.x() + b.x() + c.x()) / 3.0,
            (a.y() + b.y() + c.y()) / 3.0,
            (a.z() + b.z() + c.z()) / 3.0,
        );
        // A plane has no chart (its normal reads no parameters); every
        // other carrier projects.
        let (u, v) = face_data
            .surface()
            .project_point(centroid)
            .unwrap_or_default();
        if (b - a).cross(c - a).dot(face_data.surface().normal(u, v)) < 0.0 {
            return Ok(false);
        }
        for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            *directed.entry((a, b)).or_insert(0) += 1;
        }
    }
    let count =
        |map: &DetHashMap<(u32, u32), u32>, a: u32, b: u32| map.get(&(a, b)).copied().unwrap_or(0);
    for &(a, b) in boundary.keys() {
        if count(&directed, a, b) != count(&boundary, a, b)
            || count(&directed, b, a) != count(&boundary, b, a)
        {
            return Ok(false);
        }
    }
    Ok(directed.iter().all(|(&(a, b), &forward)| {
        boundary.contains_key(&(a, b))
            || boundary.contains_key(&(b, a))
            || (forward == 1 && count(&directed, b, a) == 1)
    }))
}

/// Mesh a ring torus face again from its loops when the triangles it has, from
/// the given starts on, do not close on its boundary or face into it, and tell
/// whether it is left with triangles that do.
///
/// The band and chart meshers each take some layouts of loops, and the
/// fallback below them reads only the outer wire. What they mesh soundly is
/// left as it is, and so is a face the loops alone do not mesh either. A fold
/// narrower than the deflection is no reason to mesh a face again: the two
/// meshes stand off the torus differently, and a body's volume would jump
/// between two deflections.
///
/// Which side of its loops the face lies on is read off its shell, else off the
/// loops together. Where neither tells, triangles that close on them either way
/// round are the face, and a sheet keeps the triangles it has; only a solid's
/// face, or one left without any, is then read as [`BodyShells::winds_left`]
/// has it, as every other reading takes it.
#[allow(clippy::too_many_arguments)]
fn mend_torus_mesh(
    topo: &Topology,
    face_id: FaceId,
    face_data: &Face,
    torus: &remus_math::surfaces::ToroidalSurface,
    (pos_start, idx_start): (usize, usize),
    deflection: f64,
    angular_tol: f64,
    body: &BodyShells,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    let Some(loops) = FaceLoops::read(topo, face_data, edge_global_indices)? else {
        return Ok(false);
    };
    if loops.loops.is_empty() {
        // Nothing trims the whole torus, so nothing here can mend it.
        return Ok(merged.indices.len() > idx_start);
    }
    let covered = |merged: &TriangleMesh, fold: f64| {
        loops.covered_side(
            torus,
            &merged.positions,
            pos_start,
            &merged.indices[idx_start..],
            fold,
        )
    };
    let told = match body.told_left(topo, face_id)? {
        None => loops.told_side(torus, &merged.positions),
        told => told,
    };
    let left = match (told, covered(merged, deflection)) {
        (Some(left), covered) if covered == Some(left) => return Ok(true),
        (Some(left), _) => left,
        (None, Some(_)) => return Ok(true),
        (None, None) if body.is_solid() || merged.indices.len() == idx_start => {
            body.winds_left(topo, face_id)?
        }
        (None, None) => return Ok(false),
    };
    let old = (
        merged.positions.split_off(pos_start),
        merged.normals.split_off(pos_start),
        merged.indices.split_off(idx_start),
    );
    if mesh_torus_region(torus, &loops.wound(left), deflection, angular_tol, merged)
        && covered(merged, 0.0) == Some(left)
    {
        #[allow(clippy::cast_possible_truncation)]
        point_to_global.retain(|_, id| *id < pos_start as u32);
        return Ok(true);
    }
    merged.positions.truncate(pos_start);
    merged.normals.truncate(pos_start);
    merged.indices.truncate(idx_start);
    merged.positions.extend(old.0);
    merged.normals.extend(old.1);
    merged.indices.extend(old.2);
    Ok(false)
}

/// Tessellate a single face, of `body` where one is named, reusing shared edge
/// vertices from the global mesh.
///
/// Returns whether the face was a NURBS face meshed by the CDT in its own
/// frame (`NurbsFrame`): the face mesh cache replays a translated copy of
/// such a face only when its capture took that path.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
pub(super) fn tessellate_face_with_shared_edges(
    topo: &Topology,
    face_id: FaceId,
    deflection: f64,
    angular_tol: f64,
    circle_floor: bool,
    allow_latitude_cap: bool,
    allow_analytic_hemisphere: bool,
    cylinder_strip: face_cache::CylinderStripPolicy,
    wall_fill: face_cache::WallFill,
    body: Option<&BodyShells>,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<bool, crate::OperationsError> {
    let mut nurbs_frame_chart = false;
    // A cone wall below its carrier's apex is charted on the reversed-axis
    // carrier (see `cone_chart`); every other face is borrowed unchanged.
    let charted = chart_face(topo, face_id)?;
    let face_data: &Face = &charted;
    let is_reversed = face_data.is_reversed();

    let idx_start = merged.indices.len();
    let pos_start = merged.positions.len();

    let allow_cylinder_strip =
        cylinder_strip == face_cache::CylinderStripPolicy::CertifyInWorldSpace;
    if allow_analytic_hemisphere {
        tessellate_nonplanar_snap(
            topo,
            face_id,
            face_data,
            deflection,
            angular_tol,
            circle_floor,
            edge_global_indices,
            merged,
            point_to_global,
        )?;
    } else if let FaceSurface::Plane { normal, .. } = face_data.surface() {
        let normal = *normal;
        let wire = topo.wire(face_data.outer_wire())?;

        let mut boundary_global_ids: Vec<u32> = Vec::new();
        let tol = 1e-10;

        for oe in wire.edges() {
            let edge_idx = oe.edge().index();
            if let Some(global_ids) = edge_global_indices.get(&edge_idx) {
                let is_fwd = oe.is_forward();
                let len = global_ids.len();
                for j in 0..len {
                    let gid = if is_fwd {
                        global_ids[j]
                    } else {
                        global_ids[len - 1 - j]
                    };
                    if j == 0 && !boundary_global_ids.is_empty() {
                        let last_gid = *boundary_global_ids.last().unwrap_or(&u32::MAX);
                        if last_gid == gid {
                            continue;
                        }
                        if (last_gid as usize) < merged.positions.len()
                            && (gid as usize) < merged.positions.len()
                        {
                            let last_pos = merged.positions[last_gid as usize];
                            let this_pos = merged.positions[gid as usize];
                            if (last_pos - this_pos).length() < tol {
                                continue;
                            }
                        }
                    }
                    boundary_global_ids.push(gid);
                }
            } else {
                let edge_data = topo.edge(oe.edge())?;
                let points = sample_edge(topo, edge_data, deflection, angular_tol, circle_floor)?;
                let ordered: Vec<Point3> = if oe.is_forward() {
                    points
                } else {
                    points.into_iter().rev().collect()
                };
                for (j, pt) in ordered.iter().enumerate() {
                    if j == 0 && !boundary_global_ids.is_empty() {
                        let last_gid = *boundary_global_ids.last().unwrap_or(&u32::MAX);
                        if (last_gid as usize) < merged.positions.len() {
                            let last_pos = merged.positions[last_gid as usize];
                            if (last_pos - *pt).length() < tol {
                                continue;
                            }
                        }
                    }
                    let key = point_merge_key(*pt, MERGE_GRID);
                    let gid = point_to_global.entry(key).or_insert_with(|| {
                        #[allow(clippy::cast_possible_truncation)]
                        let idx = merged.positions.len() as u32;
                        merged.positions.push(*pt);
                        merged.normals.push(Vec3::new(0.0, 0.0, 0.0));
                        idx
                    });
                    boundary_global_ids.push(*gid);
                }
            }
        }

        remove_closing_duplicate_ids(&mut boundary_global_ids, &merged.positions, tol);

        let n = boundary_global_ids.len();
        if n < 3 {
            return Ok(false);
        }

        let mut local_positions: Vec<Point3> = boundary_global_ids
            .iter()
            .map(|&gid| merged.positions[gid as usize])
            .collect();

        if face_data.inner_wires().is_empty() {
            // A disk with a pinned seam off its trim can be concave near
            // the seam. Chart it about the circle center so cancellation
            // in the polygon area cannot reject a valid triangulation and
            // fall back to an overlapping fan. Keep the shared ids intact.
            if let [rim] = wire.edges()
                && let EdgeCurve::Circle(circle) = topo.edge(rim.edge())?.curve()
            {
                let center = circle.center();
                let scale = center
                    .0
                    .into_iter()
                    .map(f64::abs)
                    .fold(circle.radius(), f64::max);
                if ((local_positions[0] - center).length() - circle.radius()).abs()
                    > 32. * f64::EPSILON * scale
                {
                    for p in &mut local_positions {
                        *p = Point3::new(0., 0., 0.) + (*p - center);
                    }
                }
            }
            let mut local_indices = cdt_triangulate_simple(&local_positions, normal);

            let triangles = local_indices.chunks_exact(3).map(|t| {
                (
                    local_positions[t[0] as usize],
                    local_positions[t[1] as usize],
                    local_positions[t[2] as usize],
                )
            });
            if super::planar::winding_opposes_normal(triangles, normal) {
                for t in 0..local_indices.len() / 3 {
                    local_indices.swap(t * 3 + 1, t * 3 + 2);
                }
            }

            for &li in &local_indices {
                merged.indices.push(boundary_global_ids[li as usize]);
            }
        } else {
            tessellate_planar_shared_with_holes(
                topo,
                face_data,
                &boundary_global_ids,
                &local_positions,
                normal,
                edge_global_indices,
                merged,
                point_to_global,
            )?;
        }
    } else if matches!(face_data.surface(), FaceSurface::Nurbs(_)) {
        let handled =
            tessellate_converted_wall_band_shared(topo, face_data, edge_global_indices, merged)?
                || tessellate_narrow_ruled_band_shared(
                    topo,
                    face_data,
                    deflection,
                    edge_global_indices,
                    merged,
                )?
                || tessellate_nurbs_pole_cap_shared(
                    topo,
                    face_data,
                    deflection,
                    angular_tol,
                    edge_global_indices,
                    merged,
                    point_to_global,
                )?
                || tessellate_nurbs_blend_band_shared(
                    topo,
                    face_data,
                    deflection,
                    angular_tol,
                    edge_global_indices,
                    merged,
                    point_to_global,
                )?;
        if !handled {
            let pos_save = merged.positions.len();
            let nrm_save = merged.normals.len();
            let idx_save = merged.indices.len();
            let cdt_ok = tessellate_nonplanar_cdt_filled(
                topo,
                face_id,
                face_data,
                deflection,
                angular_tol,
                circle_floor,
                allow_cylinder_strip,
                wall_fill,
                edge_global_indices,
                merged,
                point_to_global,
            );
            nurbs_frame_chart = cdt_ok.is_ok() && merged.indices.len() > idx_save;
            if cdt_ok.is_err() || merged.indices.len() == idx_save {
                merged.positions.truncate(pos_save);
                merged.normals.truncate(nrm_save);
                merged.indices.truncate(idx_save);
                point_to_global.retain(|_, gid| (*gid as usize) < pos_save);
                if face_data.inner_wires().is_empty() {
                    tessellate_nonplanar_snap(
                        topo,
                        face_id,
                        face_data,
                        deflection,
                        angular_tol,
                        circle_floor,
                        edge_global_indices,
                        merged,
                        point_to_global,
                    )?;
                } else {
                    // A trimmed non-planar cap must never fall back to the
                    // rectangular surface mesh: that path ignores inner wires
                    // and would silently fill the opening.
                    cdt_ok?;
                }
            }
        }
    } else if matches!(
        face_data.surface(),
        FaceSurface::Cylinder(_) | FaceSurface::Cone(_)
    ) {
        tessellate_revolved_wall_shared(
            topo,
            face_id,
            face_data,
            deflection,
            angular_tol,
            circle_floor,
            allow_cylinder_strip,
            wall_fill,
            edge_global_indices,
            merged,
            point_to_global,
        )?;
    } else {
        // A sphere/torus latitude band (the annular region between two
        // constant-v full-revolution boundaries, e.g. a cylinder bored through a
        // sphere) degenerates in UV: each latitude projects to a zero-area
        // back-and-forth segment, so the CDT below cannot bound the band and
        // fills the removed polar cap. Tessellate such bands structurally from
        // the shared boundary vertices instead. Returns false for any other
        // sphere/torus face, which then takes the CDT/snap path unchanged.
        // A torus notch band (torus − box: a kept patch wrapping the tube fully,
        // bounded by two v-wrapping seam-arc loops at the ends of a ring-angle
        // span) is swept along u, not v, so it is not a latitude band. Try it
        // first; it returns false for any other torus face.
        let handled_notch = matches!(face_data.surface(), FaceSurface::Torus(_))
            && tessellate_torus_notch_band(
                topo,
                face_data,
                deflection,
                angular_tol,
                edge_global_indices,
                merged,
                point_to_global,
            )?;

        // A full-revolution torus band between two closed rims (an analytic
        // revolve's arc-profile wall, seamed by its doubled profile arc) is
        // structured from the shared rim vertices, like the cylinder/cone
        // standard band — CDT degenerates on its fully-u-wrapping UV image and
        // the snap path re-samples the rims into cracks.
        let between_rims = !handled_notch
            && matches!(face_data.surface(), FaceSurface::Torus(_))
            && tessellate_torus_two_rim_band(
                topo,
                face_data,
                deflection,
                angular_tol,
                edge_global_indices,
                merged,
                point_to_global,
            )?;
        let handled_band = handled_notch
            || between_rims
            || (matches!(
                face_data.surface(),
                FaceSurface::Sphere(_) | FaceSurface::Torus(_)
            ) && tessellate_latitude_band_shared(
                topo,
                face_data,
                deflection,
                angular_tol,
                edge_global_indices,
                merged,
                point_to_global,
            )?)
            // A spherical vertex-blend cap (fillet corner ball) is filled as a
            // structured web from the shared rim samples: its boundary arcs
            // project to (near-)collinear UV polylines that break the CDT
            // below (zero-UV-area flap triangles, deflection-dependent
            // cracks). Returns false for any other sphere face.
            || (matches!(face_data.surface(), FaceSurface::Sphere(_))
                && tessellate_sphere_cap_shared(
                    topo,
                    body.map(|body| (face_id, body)),
                    face_data,
                    deflection,
                    angular_tol,
                    allow_latitude_cap,
                    allow_analytic_hemisphere,
                    edge_global_indices,
                    merged,
                    point_to_global,
                )?);

        let mut refusal = None;
        if !handled_band {
            let pos_save = merged.positions.len();
            let nrm_save = merged.normals.len();
            let idx_save = merged.indices.len();
            let ptg_count_save = point_to_global.len();

            let cdt_ok = tessellate_nonplanar_cdt_filled(
                topo,
                face_id,
                face_data,
                deflection,
                angular_tol,
                circle_floor,
                allow_cylinder_strip,
                wall_fill,
                edge_global_indices,
                merged,
                point_to_global,
            );
            let cdt_produced_tris = cdt_ok.is_ok() && merged.indices.len() > idx_save;
            if !cdt_produced_tris {
                merged.positions.truncate(pos_save);
                merged.normals.truncate(nrm_save);
                merged.indices.truncate(idx_save);
                if point_to_global.len() > ptg_count_save {
                    point_to_global.retain(|_, v| (*v as usize) < pos_save);
                }

                let snapped = tessellate_nonplanar_snap(
                    topo,
                    face_id,
                    face_data,
                    deflection,
                    angular_tol,
                    circle_floor,
                    edge_global_indices,
                    merged,
                    point_to_global,
                );
                // A torus face of a body may still mesh from its loops.
                if let Err(error) = snapped {
                    if body.is_none() || !matches!(face_data.surface(), FaceSurface::Torus(_)) {
                        return Err(error);
                    }
                    merged.positions.truncate(pos_save);
                    merged.normals.truncate(nrm_save);
                    merged.indices.truncate(idx_save);
                    refusal = Some(error);
                }
            }
        }
        // The band between two circular rims needs no mending: its rows run from
        // one to the other over the arc its seam lies on, each triangle turned
        // outward, so it closes on them on the side the face is.
        if let (FaceSurface::Torus(torus), Some(body), false) =
            (face_data.surface(), body, between_rims)
        {
            let sound = mend_torus_mesh(
                topo,
                face_id,
                face_data,
                torus,
                (pos_start, idx_start),
                deflection,
                angular_tol,
                body,
                edge_global_indices,
                merged,
                point_to_global,
            )?;
            if !sound && let Some(error) = refusal {
                return Err(error);
            }
        }
    }

    if is_reversed {
        let idx_end = merged.indices.len();
        let tri_count = (idx_end - idx_start) / 3;
        for t in 0..tri_count {
            let base = idx_start + t * 3;
            merged.indices.swap(base + 1, base + 2);
        }
        for n in &mut merged.normals[pos_start..] {
            *n = -*n;
        }
    }

    Ok(nurbs_frame_chart)
}

#[cfg(test)]
mod boundary_plan_pipeline_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::super::edge_sampling::{circle_param_range, sample_edge, sample_edge_with_params};
    use super::*;
    use remus_topology::Topology;

    /// Drilled-box fixture: top and bottom holed planes (two CDT jobs) plus
    /// a cylindrical wall, exercising the stage B/C path at pipeline level.
    fn drilled_box() -> (Topology, remus_topology::solid::SolidId) {
        use remus_math::mat::Mat4;

        let mut topo = Topology::new();
        let box_s = crate::primitives::make_box(&mut topo, 20.0, 20.0, 10.0).unwrap();
        let cyl = crate::primitives::make_cylinder(&mut topo, 3.0, 20.0).unwrap();
        crate::transform::transform_solid(&mut topo, cyl, &Mat4::translation(10.0, 10.0, -5.0))
            .unwrap();
        let result =
            crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, box_s, cyl).unwrap();
        (topo, result)
    }

    /// Canonical triangle multiset for cross-order comparison: sorted vertex
    /// positions per triangle, then sorted triangles under a TOTAL
    /// lexicographic order over all nine coordinates. Positions are computed
    /// per job independently of face order, so equality is exact. (A partial
    /// comparator leaves ties in emission order and falsely reports
    /// differences.)
    fn canonical_triangles(mesh: &TriangleMesh) -> Vec<[[f64; 3]; 3]> {
        fn cmp_verts(a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]) -> std::cmp::Ordering {
            for (ra, rb) in a.iter().zip(b.iter()) {
                for (x, y) in ra.iter().zip(rb.iter()) {
                    let ord = x.total_cmp(y);
                    if ord != std::cmp::Ordering::Equal {
                        return ord;
                    }
                }
            }
            std::cmp::Ordering::Equal
        }
        let mut tris: Vec<[[f64; 3]; 3]> = mesh
            .indices
            .chunks_exact(3)
            .map(|t| {
                let mut verts = [t[0], t[1], t[2]].map(|i| {
                    let p = mesh.positions[i as usize];
                    [p.x(), p.y(), p.z()]
                });
                verts.sort_by(|a, b| {
                    a[0].total_cmp(&b[0])
                        .then_with(|| a[1].total_cmp(&b[1]))
                        .then_with(|| a[2].total_cmp(&b[2]))
                });
                verts
            })
            .collect();
        tris.sort_by(cmp_verts);
        tris
    }

    #[test]
    fn faces_core_is_stable_under_face_order_permutation() {
        use remus_topology::face::FaceId;

        let (topo, solid) = drilled_box();
        let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        assert!(
            faces.len() >= 3,
            "fixture needs several faces, got {}",
            faces.len()
        );
        let deflection = 0.1;
        let angular = remus_math::chord::DEFAULT_ANGULAR_TOL;

        let mut orders: Vec<Vec<FaceId>> = vec![faces.clone()];
        let mut reversed = faces.clone();
        reversed.reverse();
        orders.push(reversed);
        let mut rotated = faces.clone();
        rotated.rotate_left(faces.len() / 2 + 1);
        orders.push(rotated);
        let mut by_index_desc = faces;
        by_index_desc.sort_by_key(|f| std::cmp::Reverse(f.index()));
        orders.push(by_index_desc);

        let mut references: Vec<Vec<[[f64; 3]; 3]>> = Vec::new();
        for order in &orders {
            let (mesh, _, _) = tessellate_faces_core(
                &topo,
                order,
                Some(&BodyShells::of_faces(order)),
                deflection,
                angular,
                MeshBoundaryMode::ClosedSolid,
                false,
                false,
                RetentionClass::Display,
            )
            .unwrap();
            let bd = super::super::mesh_ops::boundary_edge_count(&mesh);
            let nm = super::super::mesh_ops::non_manifold_edge_count(&mesh);
            assert_eq!(
                (bd, nm),
                (0, 0),
                "permuted face order must stay watertight, got bd={bd} nm={nm}"
            );
            references.push(canonical_triangles(&mesh));
        }
        for (i, candidate) in references.iter().enumerate().skip(1) {
            assert_eq!(
                candidate, &references[0],
                "face order permutation {i} changed the triangle multiset"
            );
        }
    }

    #[test]
    fn faces_core_repeated_runs_are_byte_identical() {
        let (topo, solid) = drilled_box();
        let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        let deflection = 0.1;
        let angular = remus_math::chord::DEFAULT_ANGULAR_TOL;

        let (first, _, _) = tessellate_faces_core(
            &topo,
            &faces,
            Some(&BodyShells::of_faces(&faces)),
            deflection,
            angular,
            MeshBoundaryMode::ClosedSolid,
            false,
            false,
            RetentionClass::Display,
        )
        .unwrap();
        let (second, _, _) = tessellate_faces_core(
            &topo,
            &faces,
            Some(&BodyShells::of_faces(&faces)),
            deflection,
            angular,
            MeshBoundaryMode::ClosedSolid,
            false,
            false,
            RetentionClass::Display,
        )
        .unwrap();

        assert_eq!(
            first.indices, second.indices,
            "triangle emission order drifted"
        );
        assert_eq!(
            first.positions.len(),
            second.positions.len(),
            "vertex pool size drifted"
        );
        for (a, b) in first.positions.iter().zip(second.positions.iter()) {
            assert_eq!((a.x(), a.y(), a.z()), (b.x(), b.y(), b.z()));
        }
    }

    #[test]
    fn edge_sampling_with_params_preserves_points() {
        use remus_topology::edge::EdgeCurve;

        let mut topo = Topology::new();
        let box_s = crate::primitives::make_box(&mut topo, 4.0, 5.0, 6.0).unwrap();
        let cyl = crate::primitives::make_cylinder(&mut topo, 2.0, 8.0).unwrap();
        let sphere = crate::primitives::make_sphere(&mut topo, 3.0, 24).unwrap();
        let torus = crate::primitives::make_torus(&mut topo, 5.0, 1.0, 48).unwrap();
        let (drilled_topo, drilled) = drilled_box();

        let jobs: Vec<(&Topology, remus_topology::solid::SolidId)> = vec![
            (&topo, box_s),
            (&topo, cyl),
            (&topo, sphere),
            (&topo, torus),
            (&drilled_topo, drilled),
        ];

        for (topo, solid) in jobs {
            let edges = remus_topology::explorer::solid_edges(topo, solid).unwrap();
            assert!(!edges.is_empty());
            for &edge_id in &edges {
                let edge = topo.edge(edge_id).unwrap();
                let plain = sample_edge(topo, edge, 0.1, 0.5, false).unwrap();
                let (with_points, params) =
                    sample_edge_with_params(topo, edge, 0.1, 0.5, false).unwrap();
                assert_eq!(plain.len(), with_points.len());
                for (a, b) in plain.iter().zip(with_points.iter()) {
                    assert_eq!((a.x(), a.y(), a.z()), (b.x(), b.y(), b.z()));
                }
                assert_eq!(params.len(), with_points.len());
                // Endpoint parameters stay pinned to the authoritative
                // domain ends on curved edges.
                if let EdgeCurve::Circle(_) = edge.curve() {
                    let (t0, t1) = circle_param_range(edge).unwrap();
                    assert_eq!(params.first().copied().flatten(), Some(t0));
                    assert_eq!(params.last().copied().flatten(), Some(t1));
                }
            }
        }
    }
}

#[cfg(test)]
mod inner_tangent_runout_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use crate::tessellate::{boundary_edge_count, non_manifold_edge_count};
    use std::collections::BTreeMap;

    // Integrate added horizontal/radial material, without using the kernel's
    // surface/volume integration or constructor coefficients. The theta change
    // of variable removes the radial endpoint square root.
    fn independent_quantities(radius: f64, panels: usize) -> (f64, f64) {
        use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};
        let a = 2.0;
        let major = a + radius;
        let step = FRAC_PI_2 / panels as f64;
        let integral = |area: bool| {
            (0..=panels)
                .map(|i| {
                    let theta = i as f64 * step;
                    let rho = major - radius * theta.cos();
                    let value = if area {
                        radius * rho * (a / rho).asin()
                    } else {
                        rho * radius.powi(2) * (1.0 - theta.sin()) * theta.sin() * (a / rho).asin()
                    };
                    value
                        * if i == 0 || i == panels {
                            1.0
                        } else if i % 2 == 0 {
                            2.0
                        } else {
                            4.0
                        }
                })
                .sum::<f64>()
                * step
                / 3.0
        };
        let section = radius.powi(2) * (1.0 - FRAC_PI_4);
        let moment = radius.powi(3) * (5.0 / 6.0 - FRAC_PI_4);
        let source = 29_760.0 - 4.0 * 36.0 * a * a * (1.0 - FRAC_PI_4);
        (
            source + 2.0 * (22.0 * section + FRAC_PI_2 * (a * section + moment) + integral(false)),
            integral(true),
        )
    }

    /// Independent fixed B-Rep and actual qualified constructors over the
    /// admitted radius range. Public-cascade coverage lives in the Model
    /// tests. These maintained boundary plans and face emitters run before
    /// welding, coincident-triangle deletion or gap filling.
    #[test]
    fn inner_tangent_body_has_raw_shared_boundaries_and_independent_quantities() {
        let mut topo = Topology::new();
        let solid = remus_io::arena_io::deserialize_solid(
            include_bytes!("../../tests/data/rollover_inner_tangent.arena.json"),
            &mut topo,
        )
        .unwrap();
        let mut witnesses = vec![(solid, 3.0)];
        for radius in [0.5, 1.0, 3.0, 3.9] {
            witnesses.push((
                crate::fillet::arc_torus::constructed_tab_runout_for_test(&mut topo, radius)
                    .unwrap(),
                radius,
            ));
        }
        for (solid, radius) in witnesses {
            let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
            assert_eq!(faces.len(), 28);
            let mut tori = 0;
            let mut cylinders = 0;
            for &face in &faces {
                let surface = topo.face(face).unwrap().surface();
                assert!(matches!(
                    surface,
                    FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) | FaceSurface::Torus(_)
                ));
                cylinders += usize::from(matches!(surface, FaceSurface::Cylinder(_)));
                tori += usize::from(matches!(surface, FaceSurface::Torus(_)));
            }
            assert_eq!((cylinders, tori), (8, 4));
            let map = remus_topology::explorer::edge_to_face_map_for_faces(&topo, &faces).unwrap();
            let mut edges: Vec<_> = map.keys().copied().collect();
            edges.sort_unstable();
            let (expected_volume, expected_front_area) = independent_quantities(radius, 1024);
            let previous = independent_quantities(radius, 512);
            assert!((expected_volume - previous.0).abs() < 1e-7);
            assert!((expected_front_area - previous.1).abs() < 1e-7);
            if (radius - 3.0_f64).abs() < 1e-14 {
                assert!((expected_volume - 29_746.712_312_911_633).abs() < 1e-8);
                assert!((expected_front_area - 10.978_688_504_955_37).abs() < 1e-8);
            }
            for (deflection, angular) in [(0.002, 0.01), (0.0005, 0.005)] {
                let mut plan = build_boundary_plan(
                    &topo, &map, &faces, &edges, None, deflection, angular, false, None,
                )
                .unwrap();
                let mut front_areas = Vec::new();
                for &face in &faces {
                    let start = plan.merged.indices.len();
                    tessellate_face_with_shared_edges(
                        &topo,
                        face,
                        plan.deflection,
                        plan.angular_tol,
                        plan.policy.circle_floor,
                        true,
                        false,
                        face_cache::CylinderStripPolicy::Ineligible,
                        face_cache::WallFill::Even,
                        Some(&BodyShells::of_faces(&faces)),
                        &plan.edge_chains,
                        &mut plan.merged,
                        &mut plan.point_to_global,
                    )
                    .unwrap();
                    assert!(plan.merged.indices.len() > start, "empty face {face:?}");
                    let is_front = matches!(
                        topo.face(face).unwrap().surface(),
                        FaceSurface::Torus(torus) if (torus.center().y() - 2.0).abs() < 1e-10
                    );
                    let mut area = 0.0;
                    for tri in plan.merged.indices[start..].chunks_exact(3) {
                        let [a, b, c] = [tri[0], tri[1], tri[2]]
                            .map(|index| plan.merged.positions[index as usize]);
                        let normal = (b - a).cross(c - a);
                        assert!(normal.length() > 1e-15, "degenerate triangle {face:?}");
                        let centre = a + ((b - a) + (c - a)) * (1.0 / 3.0);
                        let outward =
                            crate::query::effective_face_normal(&topo, face, centre).unwrap();
                        assert!(normal.dot(outward) > 0.0, "inward triangle {face:?}");
                        area += normal.length() * 0.5;
                    }
                    if is_front {
                        front_areas.push(area);
                    }
                }
                let mesh = &plan.merged;
                assert_eq!(boundary_edge_count(mesh), 0, "raw boundary d={deflection}");
                assert_eq!(
                    non_manifold_edge_count(mesh),
                    0,
                    "raw incidence d={deflection}"
                );
                let mut indexed = BTreeMap::<(u32, u32), Vec<bool>>::new();
                let mut positioned = BTreeMap::new();
                let position_key = |id: u32| {
                    mesh.positions[id as usize]
                        .0
                        .map(|v| (v * 1e8).round() as i64)
                };
                let reference = Point3::new(37.0, 30.0, 4.0);
                let mut volume = 0.0;
                for tri in mesh.indices.chunks_exact(3) {
                    let [a, b, c] = [tri[0], tri[1], tri[2]]
                        .map(|index| mesh.positions[index as usize] - reference);
                    volume += a.dot(b.cross(c)) / 6.0;
                    for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
                        indexed.entry((a.min(b), a.max(b))).or_default().push(a < b);
                        let (pa, pb) = (position_key(a), position_key(b));
                        assert_ne!(pa, pb, "collapsed position edge");
                        positioned
                            .entry((pa.min(pb), pa.max(pb)))
                            .or_insert_with(Vec::new)
                            .push(pa < pb);
                    }
                }
                for uses in indexed.values().chain(positioned.values()) {
                    assert_eq!(uses.len(), 2, "raw multiplicity d={deflection}");
                    assert_ne!(uses[0], uses[1], "raw orientation d={deflection}");
                }
                assert_eq!(front_areas.len(), 2);
                if deflection < 0.001 {
                    assert!(
                        (volume - expected_volume).abs() < 0.01,
                        "raw quantity {volume} != {expected_volume}"
                    );
                    for area in front_areas {
                        assert!(
                            (area - expected_front_area).abs() < 0.005,
                            "clipped torus area {area} != {expected_front_area}"
                        );
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod wall_patch_closed_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use crate::tessellate::boundary_edge_count;
    use remus_topology::edge::{Edge, EdgeId};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    /// A wall's pool and a face over it: positions by pool id, and each
    /// coedge with the pool ids along its edge.
    struct Wall {
        topo: Topology,
        face: FaceId,
        positions: Vec<Point3>,
        pool: DetHashMap<usize, Vec<u32>>,
    }

    impl Wall {
        /// A face on the plane `z = 0` (normal `+z`, reversed if asked)
        /// whose wire runs the given edges between pool points; an edge's
        /// pool runs from its first point to its last.
        fn new(
            points: &[(f64, f64)],
            edges: &[&[u32]],
            wire: &[(usize, bool)],
            reversed: bool,
        ) -> Self {
            let mut topo = Topology::new();
            let positions: Vec<Point3> = points
                .iter()
                .map(|&(x, y)| Point3::new(x, y, 0.0))
                .collect();
            let vertices: Vec<_> = positions
                .iter()
                .map(|&p| topo.add_vertex(Vertex::new(p, 1e-7)))
                .collect();
            let ids: Vec<EdgeId> = edges
                .iter()
                .map(|pool| {
                    let (a, b) = (pool[0] as usize, pool[pool.len() - 1] as usize);
                    topo.add_edge(Edge::new(vertices[a], vertices[b], EdgeCurve::Line))
                })
                .collect();
            let wire = topo.add_wire(
                Wire::new(
                    wire.iter()
                        .map(|&(e, forward)| OrientedEdge::new(ids[e], forward))
                        .collect(),
                    true,
                )
                .unwrap(),
            );
            let surface = FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            };
            let face = topo.add_face(if reversed {
                Face::new_reversed(wire, vec![], surface)
            } else {
                Face::new(wire, vec![], surface)
            });
            let pool = ids
                .iter()
                .zip(edges)
                .map(|(id, pool)| (id.index(), pool.to_vec()))
                .collect();
            Self {
                topo,
                face,
                positions,
                pool,
            }
        }

        fn closed(&self, indices: &[u32]) -> bool {
            wall_patch_closed(
                &self.topo,
                self.topo.face(self.face).unwrap(),
                &self.pool,
                &self.positions,
                indices,
            )
            .unwrap()
        }
    }

    /// The unit square, corners 0..4 anticlockwise about `+z`, with the
    /// midpoint 4 in the pool of its first edge.
    fn square(reversed: bool) -> Wall {
        let points = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.5, 0.0)];
        let edges: [&[u32]; 4] = [&[0, 4, 1], &[1, 2], &[2, 3], &[3, 0]];
        let wire = [(0, true), (1, true), (2, true), (3, true)];
        Wall::new(&points, &edges, &wire, reversed)
    }

    const SQUARE: [u32; 9] = [0, 4, 2, 4, 1, 2, 0, 2, 3];
    /// The same patch with every triangle turned over.
    const SQUARE_REVERSED: [u32; 9] = [0, 2, 4, 4, 2, 1, 0, 3, 2];

    #[test]
    fn a_patch_covering_its_boundary_once_is_closed() {
        assert!(square(false).closed(&SQUARE));
    }

    #[test]
    fn a_patch_short_of_its_boundary_is_open() {
        let wall = square(false);
        assert!(!wall.closed(&[]));
        assert!(!wall.closed(&[0, 4, 2, 4, 1, 2]));
        // The corner 0-1 meshed without the pool's midpoint.
        assert!(!wall.closed(&[0, 1, 2, 0, 2, 3]));
    }

    #[test]
    fn a_folded_or_doubled_patch_is_open() {
        let wall = square(false);
        // The last triangle wound against its neighbour.
        assert!(!wall.closed(&[0, 4, 2, 4, 1, 2, 0, 3, 2]));
        // The last triangle laid twice.
        assert!(!wall.closed(&[0, 4, 2, 4, 1, 2, 0, 2, 3, 0, 2, 3]));
        // A degenerate triangle.
        assert!(!wall.closed(&[0, 4, 2, 4, 1, 2, 0, 2, 3, 2, 2, 3]));
    }

    /// Review of #2188, round 2: a closed patch turned over uses every
    /// boundary segment once, but the way the neighbours run it, so the
    /// assembled mesh opens.
    #[test]
    fn a_reversed_closed_patch_is_rejected() {
        let wall = square(false);
        // The neighbour across the boundary: the square's other side, which
        // runs every boundary segment against the wire.
        let joined = |patch: &[u32]| {
            let mut indices = patch.to_vec();
            indices.extend_from_slice(&SQUARE_REVERSED);
            boundary_edge_count(&TriangleMesh {
                positions: wall.positions.clone(),
                normals: Vec::new(),
                indices,
            })
        };
        assert_eq!(joined(&SQUARE), 0);
        assert!(joined(&SQUARE_REVERSED) > 0);
        assert!(!wall.closed(&SQUARE_REVERSED));
    }

    /// On a reversed face the wire runs against the carrier's normal, so a
    /// patch facing along it must run each boundary segment against the
    /// wire: the outward patch of an unreversed wire is rejected by direction
    /// alone (its triangles all face out).
    #[test]
    fn boundary_segments_are_read_against_a_reversed_wire() {
        assert!(!square(true).closed(&SQUARE));
        assert!(!square(true).closed(&SQUARE_REVERSED));
    }

    /// The square slit from the middle of its bottom edge to its centre: the
    /// slit is a seam the wire runs up and back down, so the patch must use
    /// it once each way.
    fn slit() -> Wall {
        // 0..4 the corners, 4 the slit's foot on the bottom edge, 5 its top.
        let points = [
            (0.0, 0.0),
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (0.5, 0.0),
            (0.5, 0.5),
        ];
        let edges: [&[u32]; 6] = [&[0, 4], &[4, 5], &[4, 1], &[1, 2], &[2, 3], &[3, 0]];
        let wire = [
            (0, true),
            (1, true),
            (1, false),
            (2, true),
            (3, true),
            (4, true),
            (5, true),
        ];
        Wall::new(&points, &edges, &wire, false)
    }

    #[test]
    fn a_seam_is_used_once_each_way() {
        let wall = slit();
        // Left of the slit, then right of it.
        let patch = [0, 4, 5, 0, 5, 3, 4, 1, 5, 5, 1, 2, 5, 2, 3];
        assert!(wall.closed(&patch));
        // The right side's foot triangle runs the seam the left side's way.
        let same_way = [0, 4, 5, 0, 5, 3, 4, 5, 1, 5, 1, 2, 5, 2, 3];
        assert!(!wall.closed(&same_way));
        // The seam left out on the right: the left foot triangle twice.
        let twice = [0, 4, 5, 0, 5, 3, 0, 4, 5, 5, 1, 2, 5, 2, 3];
        assert!(!wall.closed(&twice));
    }
}
