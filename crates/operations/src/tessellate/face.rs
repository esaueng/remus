// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Face tessellation dispatcher with UV computation.

use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};

use super::AnalyticKind;
use super::BodyShells;
use super::TriangleMeshUV;
use super::edge_sampling::{plane_axes, segments_for_chord_deviation_a};
use super::nonplanar::tessellate_trimmed_sphere_uvs;
use super::nurbs::{
    compute_angular_range, compute_axial_range, compute_sphere_v_range, compute_torus_v_range,
    compute_v_param_range, sphere_analytic_kind, tessellate_nurbs,
};
use super::planar::{
    tessellate_analytic, tessellate_analytic_with_boundary, tessellate_planar,
    tessellate_revolved_with_holes,
};

/// Diagonal shrink factors for spheres: both u and v are curved
/// simultaneously, so the worst-case chord spans a grid cell's diagonal,
/// whose angular step is `sqrt(2)` times the per-direction step. Sag grows
/// with the square of the step, so the deflection budget must be halved;
/// the angular cap is linear in the step, so it shrinks by `1/sqrt(2)`.
const SPHERE_DIAG_DEFL: f64 = 0.5;
const SPHERE_DIAG_ANG: f64 = std::f64::consts::FRAC_1_SQRT_2;

/// Legacy single shrink factor, kept verbatim for the curvature-floored
/// (mesh-boolean) path so its calibrated tessellations stay bit-identical.
const SPHERE_DIAG_LEGACY: f64 = 0.7;

/// Keep the established two-percent signed-volume accuracy at coarse sphere
/// resolutions. For a uniform latitude/longitude grid the volume ratio is
/// sinc(du) * cos(dv/2)^2, so du^2/6 + dv^2/4 bounds its relative deficit.
/// Fine display requests use the analytic grid; coarse requests retain the
/// existing cap mesher rather than relaxing its geometric oracle.
pub(super) fn sphere_display_grid_is_fine(radius: f64, deflection: f64, angular_tol: f64) -> bool {
    let (du, dv) = sphere_display_grid_steps(radius, deflection, angular_tol);
    du * du / 6.0 + dv * dv / 4.0 < 0.02
}

/// Whether the analytic grid's closest vertices, on its first ring about a
/// pole, stay apart when the mesh merges vertices by position.
pub(super) fn sphere_display_grid_stays_apart(
    radius: f64,
    deflection: f64,
    angular_tol: f64,
) -> bool {
    let (du, dv) = sphere_display_grid_steps(radius, deflection, angular_tol);
    2.0 * radius * dv.sin() * (0.5 * du).sin() > 2.0 * super::MERGE_GRID
}

/// Longitude and latitude steps of a hemisphere's analytic display grid.
fn sphere_display_grid_steps(radius: f64, deflection: f64, angular_tol: f64) -> (f64, f64) {
    let count = |span| {
        segments_for_chord_deviation_a(
            radius,
            span,
            deflection * SPHERE_DIAG_DEFL,
            angular_tol * SPHERE_DIAG_ANG,
            false,
        )
    };
    (
        std::f64::consts::TAU / count(std::f64::consts::TAU) as f64,
        std::f64::consts::FRAC_PI_2 / count(std::f64::consts::FRAC_PI_2) as f64,
    )
}

/// Does this cylindrical face's outer boundary need the CDT tessellator rather
/// than the analytic grid?
///
/// True for a boolean sub-face bounded by intersection curves — a NURBS edge,
/// or more than four line edges — rather than the usual circles and seams.
///
/// # Errors
///
/// Returns an error if the face's outer wire cannot be read.
pub(super) fn cylinder_has_non_standard_boundary(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
) -> Result<bool, crate::OperationsError> {
    let wire = topo.wire(face_data.outer_wire())?;
    let mut has_nurbs = false;
    let mut has_ellipse = false;
    let mut all_line = true;
    for oe in wire.edges() {
        if let Ok(e) = topo.edge(oe.edge()) {
            match e.curve() {
                EdgeCurve::NurbsCurve(_) => has_nurbs = true,
                EdgeCurve::Ellipse(_) => {
                    has_ellipse = true;
                    all_line = false;
                }
                EdgeCurve::Line => {}
                EdgeCurve::Circle(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                    all_line = false;
                }
            }
        }
    }
    Ok(has_nurbs || has_ellipse || (all_line && wire.edges().len() > 4))
}

/// A torus face's mesh with the parameters and outward normal of every vertex
/// read from the carrier.
fn with_torus_uvs(
    torus: &remus_math::surfaces::ToroidalSurface,
    mut mesh: super::TriangleMesh,
) -> TriangleMeshUV {
    let uvs = mesh
        .positions
        .iter()
        .zip(&mut mesh.normals)
        .map(|(&point, normal)| {
            let (u, v) = torus.project_point(point);
            *normal = torus.normal(u, v);
            [u, v]
        })
        .collect();
    TriangleMeshUV { mesh, uvs }
}

/// Is this torus face bounded by anything other than its own iso-circles?
///
/// Every curved edge of a parametric-rectangle torus face is a parallel (a
/// circle coaxial with the torus) or a meridian (a circle of the tube's
/// radius in a plane through the axis). Any other curve — a blend's marched
/// rail, a boolean section curve — trims the face to less than its UV box.
fn torus_has_trimmed_boundary(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
) -> Result<bool, crate::OperationsError> {
    let FaceSurface::Torus(torus) = face_data.surface() else {
        return Ok(false);
    };
    let tolerance = remus_math::tolerance::Tolerance::default();
    let axis = torus.z_axis();
    for oriented in topo.wire(face_data.outer_wire())?.edges() {
        let circle = match topo.edge(oriented.edge())?.curve() {
            EdgeCurve::Circle(circle) => circle,
            // A primitive torus closes its seams with zero-length line edges;
            // no straight segment of positive length lies on a torus.
            EdgeCurve::Line => continue,
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(true),
        };
        let offset = circle.center() - torus.center();
        let normal = circle.normal();
        let height = offset.dot(axis);
        let radial = offset - axis * height;
        let parallel = normal.cross(axis).length() <= tolerance.angular.max(1e-9)
            && radial.length() <= tolerance.linear.max(1e-9 * torus.major_radius());
        let meridian = normal.dot(axis).abs() <= 1e-9
            && height.abs() <= tolerance.linear.max(1e-9 * torus.major_radius())
            && (radial.length() - torus.major_radius()).abs()
                <= tolerance.linear.max(1e-9 * torus.major_radius())
            && (circle.radius() - torus.minor_radius()).abs()
                <= tolerance.linear.max(1e-9 * torus.minor_radius())
            && normal.dot(radial).abs() <= 1e-9 * torus.major_radius();
        if !parallel && !meridian {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A cone face triangulated inside its actual outer wire by the chart CDT,
/// against a local pool, with uvs and normals read from the carrier.
///
/// `None` when the chart CDT emits no triangles, so the caller keeps its
/// established path.
fn cone_chart_cdt(
    topo: &Topology,
    face: FaceId,
    face_data: &remus_topology::face::Face,
    cone: &remus_math::surfaces::ConicalSurface,
    deflection: f64,
    angular_tol: f64,
    curvature_floor: bool,
) -> Result<Option<TriangleMeshUV>, crate::OperationsError> {
    let mut mesh = super::TriangleMesh::default();
    super::nonplanar::tessellate_nonplanar_cdt(
        topo,
        face,
        face_data,
        deflection,
        angular_tol,
        curvature_floor,
        false,
        &remus_math::det_hash::DetHashMap::default(),
        &mut mesh,
        &mut super::PointMergeMap::default(),
    )?;
    if mesh.indices.is_empty() {
        return Ok(None);
    }
    let uvs = mesh
        .positions
        .iter()
        .map(|&p| {
            let (u, v) = cone.project_point(p);
            [u, v]
        })
        .collect();
    for (normal, &point) in mesh.normals.iter_mut().zip(&mesh.positions) {
        let (u, v) = cone.project_point(point);
        *normal = cone.normal(u, v);
    }
    Ok(Some(TriangleMeshUV { mesh, uvs }))
}

/// Whether a cone face's outer wire winds round the carrier's axis with no
/// edge the wire uses twice: no seam ruling opens the loop in the `(u, v)`
/// chart, so the chart CDT would close it across the period and mesh the
/// band on the far side of it. Read from the wire's own samples.
fn cone_wire_winds_without_seam(
    topo: &Topology,
    wire: &remus_topology::wire::Wire,
    cone: &remus_math::surfaces::ConicalSurface,
    deflection: f64,
    angular_tol: f64,
) -> Result<bool, crate::OperationsError> {
    use std::f64::consts::{PI, TAU};
    let mut uses = remus_math::det_hash::DetHashMap::<usize, usize>::default();
    for oe in wire.edges() {
        let count = uses.entry(oe.edge().index()).or_default();
        *count += 1;
        if *count > 1 {
            return Ok(false);
        }
    }
    let mut winding = 0.0_f64;
    let mut previous: Option<f64> = None;
    for oe in wire.edges() {
        let mut points = super::edge_sampling::sample_edge(
            topo,
            topo.edge(oe.edge())?,
            deflection,
            angular_tol,
            false,
        )?;
        if !oe.is_forward() {
            points.reverse();
        }
        for point in points {
            let u = cone.project_point(point).0;
            if let Some(last) = previous {
                winding += (u - last + PI).rem_euclid(TAU) - PI;
            }
            previous = Some(u);
        }
    }
    Ok(winding.abs() > PI)
}

fn cylinder_has_stepped_rims(
    topo: &Topology,
    face: &remus_topology::face::Face,
    cylinder: &remus_math::surfaces::CylindricalSurface,
) -> Result<bool, crate::OperationsError> {
    let tolerance = remus_math::tolerance::Tolerance::default().linear;
    let mut levels = Vec::<f64>::new();
    for oriented in topo.wire(face.outer_wire())?.edges() {
        if let EdgeCurve::Circle(circle) = topo.edge(oriented.edge())?.curve() {
            let level = (circle.center() - cylinder.origin()).dot(cylinder.axis());
            if !levels
                .iter()
                .any(|&existing| (existing - level).abs() <= tolerance)
            {
                levels.push(level);
            }
        }
    }
    // A rectangular parameter band has two rim levels; extra levels bound a
    // step that its angular/axial bounding rectangle would silently fill.
    Ok(levels.len() > 2)
}

/// Tessellate a face and return mesh with per-vertex UV coordinates.
///
/// UV coordinates are the parametric (u, v) values of the surface at each
/// vertex. For planar faces, UVs are computed by projecting onto the face
/// plane axes.
///
/// # Errors
///
/// Returns an error if the face geometry cannot be tessellated.
pub fn tessellate_with_uvs(
    topo: &Topology,
    face: FaceId,
    deflection: f64,
) -> Result<TriangleMeshUV, crate::OperationsError> {
    tessellate_with_uvs_a(
        topo,
        face,
        deflection,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
    )
}

/// Tessellate a face (with UVs) using explicit linear and angular tolerances.
///
/// # Errors
///
/// Returns an error if the face geometry cannot be tessellated.
pub fn tessellate_with_uvs_a(
    topo: &Topology,
    face: FaceId,
    deflection: f64,
    angular_tol: f64,
) -> Result<TriangleMeshUV, crate::OperationsError> {
    tessellate_with_uvs_floor(topo, face, deflection, angular_tol, false, None)
}

/// The mesh of one face of `body`.
///
/// It is [`tessellate`]'s, but a sphere face may have any number of loops, and
/// lies on the side of them that the body's own shells tell, whatever other
/// bodies in the topology use the face or its edges.
///
/// [`tessellate`]: super::tessellate
///
/// # Errors
///
/// Returns an error if the face geometry cannot be tessellated.
pub fn tessellate_face_of(
    topo: &Topology,
    body: &BodyShells,
    face: FaceId,
    deflection: f64,
) -> Result<super::TriangleMesh, crate::OperationsError> {
    in_body(topo, Some(body), face, deflection)
}

/// A face's mesh for reading where its material's boundary lies (strict
/// validation's overlap veto), never for display.
///
/// It is [`tessellate_with_uvs`]'s mesh, except for a NURBS face with no
/// inner wires. [`tessellate_with_uvs`] meshes such a face over its whole
/// carrier, which can reach far past the face: a boolean cuts a ruled wall
/// short, and its carrier runs on through the other components of the
/// result. Here the face is triangulated inside its own boundary, as the
/// solid path triangulates it. When that triangulation fails or holds no
/// triangle, the carrier's mesh is returned as before.
///
/// A face certified to be its carrier's whole parameter rectangle (a band
/// closed in one direction between two whole rims and one seam, such as an
/// in-place helical sweep's wall: `nurbs_face_is_full_turn_band`, read on
/// the edges' exact curves) has no unused carrier, so it is meshed on its
/// carrier, on a grid whose every cell is certified within `deflection` of
/// its triangles ([`super::certified_grid`]), the chord bound the overlap
/// veto reads its meshes by. Triangulated inside its boundary instead, a
/// many-turn coil's wall took one side of the veto past its triangle budget,
/// which fails closed, and a coil 0.037 clear of a cylinder read as
/// overlapping it; meshed by the adaptive quadtree, whose depth is capped, its
/// chords sagged 0.11 off a 16-turn coil's crest, and a rod reaching 0.1 into
/// it read as clear. A grid past the caller's triangle allowance is declined
/// (an error, the allowance marked declined); one that cannot be read, or
/// outside an allowance is past its cap, leaves the face to the triangulation
/// inside its boundary here, a mesh no bound holds to the deflection, which
/// the overlap veto never takes ([`tessellate_within_trim_held`]).
///
/// The face is one of `body` where one is named, as in [`tessellate_face_of`].
///
/// # Errors
///
/// Returns an error if the face geometry cannot be tessellated.
pub fn tessellate_within_trim(
    topo: &Topology,
    body: Option<&BodyShells>,
    face: FaceId,
    deflection: f64,
) -> Result<super::TriangleMesh, crate::OperationsError> {
    match within_trim(topo, body, face, deflection, false)? {
        Some(mesh) => Ok(mesh),
        None => in_body(topo, body, face, deflection),
    }
}

/// [`tessellate_within_trim`] for the overlap veto, which reads each mesh as
/// standing within `deflection` of its face: `None` for a full-turn band whose
/// certified grid is not read, never a mesh another way.
///
/// # Errors
///
/// As [`tessellate_within_trim`].
pub fn tessellate_within_trim_held(
    topo: &Topology,
    body: Option<&BodyShells>,
    face: FaceId,
    deflection: f64,
) -> Result<Option<super::TriangleMesh>, crate::OperationsError> {
    within_trim(topo, body, face, deflection, true)
}

/// [`tessellate_within_trim`], with `held` a band whose grid is not read
/// returning `None`.
fn within_trim(
    topo: &Topology,
    body: Option<&BodyShells>,
    face: FaceId,
    deflection: f64,
    held: bool,
) -> Result<Option<super::TriangleMesh>, crate::OperationsError> {
    let face_data = topo.face(face)?;
    let oriented = |mut mesh: super::TriangleMesh| {
        if face_data.is_reversed() {
            for n in &mut mesh.normals {
                *n = -*n;
            }
            for tri in mesh.indices.chunks_exact_mut(3) {
                tri.swap(1, 2);
            }
        }
        mesh
    };
    if let FaceSurface::Nurbs(surface) = face_data.surface()
        && remus_check::properties::face_integrator::nurbs_face_is_full_turn_band(topo, face)
            .unwrap_or(false)
    {
        match super::certified_grid::certified_grid(surface, deflection)? {
            Some(mesh) => return Ok(Some(oriented(mesh))),
            None if held => return Ok(None),
            None => {}
        }
    }
    if matches!(face_data.surface(), FaceSurface::Nurbs(_)) && face_data.inner_wires().is_empty() {
        let mut mesh = super::TriangleMesh::default();
        let trimmed = super::nonplanar::tessellate_nonplanar_cdt(
            topo,
            face,
            face_data,
            deflection,
            remus_math::chord::DEFAULT_ANGULAR_TOL,
            false,
            false,
            &remus_math::det_hash::DetHashMap::default(),
            &mut mesh,
            &mut super::PointMergeMap::default(),
        );
        if trimmed.is_ok() && !mesh.indices.is_empty() {
            return Ok(Some(oriented(mesh)));
        }
    }
    in_body(topo, body, face, deflection).map(Some)
}

/// [`tessellate_face_of`] where a body is named, else the mesh of the face
/// alone.
fn in_body(
    topo: &Topology,
    body: Option<&BodyShells>,
    face: FaceId,
    deflection: f64,
) -> Result<super::TriangleMesh, crate::OperationsError> {
    let angular_tol = remus_math::chord::DEFAULT_ANGULAR_TOL;
    tessellate_with_uvs_floor(topo, face, deflection, angular_tol, false, body).map(|uv| uv.mesh)
}

/// Like [`tessellate_with_uvs_a`] with an explicit curvature-floor selector.
///
/// `curvature_floor` keeps the legacy dense sampling on doubly-curved
/// surfaces; the mesh-boolean path passes `true` (its co-refinement
/// robustness and fallback volume accuracy depend on the density), display
/// and export callers pass `false` (the chord formula already bounds sag).
///
/// With a `body`, a trimmed sphere or torus face of it that no other mesher
/// takes is meshed from its loops, sampled here.
pub(super) fn tessellate_with_uvs_floor(
    topo: &Topology,
    face: FaceId,
    deflection: f64,
    angular_tol: f64,
    curvature_floor: bool,
    body: Option<&BodyShells>,
) -> Result<TriangleMeshUV, crate::OperationsError> {
    // A cone wall below its carrier's apex is charted on the reversed-axis
    // carrier (see `cone_chart`); every other face is borrowed unchanged.
    let charted = super::cone_chart::chart_face(topo, face)?;
    let face_data: &remus_topology::face::Face = &charted;
    let is_reversed = face_data.is_reversed();

    let mut result = match face_data.surface() {
        FaceSurface::Plane { normal, .. } => {
            let mesh = tessellate_planar(topo, face_data, *normal, deflection, angular_tol)?;
            let (u_axis, v_axis) = plane_axes(*normal);
            let origin = if mesh.positions.is_empty() {
                remus_math::vec::Point3::new(0.0, 0.0, 0.0)
            } else {
                mesh.positions[0]
            };
            let uvs = mesh
                .positions
                .iter()
                .map(|p| {
                    let d: remus_math::vec::Vec3 = *p - origin;
                    [d.dot(u_axis), d.dot(v_axis)]
                })
                .collect();
            Ok::<_, crate::OperationsError>(TriangleMeshUV { mesh, uvs })
        }
        FaceSurface::Nurbs(surface) => {
            if !face_data.inner_wires().is_empty() {
                return Err(crate::OperationsError::InvalidInput {
                    reason: "standalone tessellation of a holed NURBS face is unsupported; \
                             tessellate its owning solid so shared hole constraints are preserved"
                        .into(),
                });
            }
            Ok(tessellate_nurbs(surface, deflection, angular_tol))
        }
        FaceSurface::Cylinder(cyl) => {
            let chart_cdt = || -> Result<TriangleMeshUV, crate::OperationsError> {
                let mut mesh = super::TriangleMesh::default();
                super::nonplanar::tessellate_nonplanar_cdt(
                    topo,
                    face,
                    face_data,
                    deflection,
                    angular_tol,
                    false,
                    false,
                    &remus_math::det_hash::DetHashMap::default(),
                    &mut mesh,
                    &mut super::PointMergeMap::default(),
                )?;
                let uvs = mesh
                    .positions
                    .iter()
                    .map(|&p| {
                        let (u, v) = cyl.project_point(p);
                        [u, v]
                    })
                    .collect();
                for (normal, &point) in mesh.normals.iter_mut().zip(&mesh.positions) {
                    let (u, v) = cyl.project_point(point);
                    *normal = cyl.normal(u, v);
                }
                Ok(TriangleMeshUV { mesh, uvs })
            };
            let stored_wires = || -> Result<TriangleMeshUV, crate::OperationsError> {
                if !face_data.inner_wires().is_empty() {
                    tessellate_revolved_with_holes(
                        topo,
                        face_data,
                        cyl,
                        cyl.radius(),
                        deflection,
                        angular_tol,
                        None,
                        None,
                    )
                } else if cylinder_has_stepped_rims(topo, face_data, cyl)? {
                    chart_cdt()
                } else if cylinder_has_non_standard_boundary(topo, face_data)? {
                    tessellate_analytic_with_boundary(topo, face_data, cyl, deflection, angular_tol)
                } else {
                    let v_range = compute_axial_range(topo, face_data, cyl.origin(), cyl.axis());
                    let u_range = compute_angular_range(topo, face_data, |p| cyl.project_point(p))?;
                    let nu = segments_for_chord_deviation_a(
                        cyl.radius(),
                        u_range.1 - u_range.0,
                        deflection,
                        angular_tol,
                        false,
                    );
                    let nv = 1;
                    tessellate_analytic(cyl, u_range, v_range, nu, nv, AnalyticKind::General)
                }
            };
            // A wall whose touching inner cycles join its outer wire into one
            // walk (a unified boss wall's seam slit and upper ring, see
            // `remus_topology::touching_cycles`) is first read by the chart
            // CDT over that walk: the hole mesher would subtract the ring and
            // slit from a loop they do not lie in. The attempt only adds a
            // mesh: if it fails or emits nothing, the wall takes the
            // stored-wire path, and the result is exactly that path's.
            let spliced =
                if super::nonplanar::has_spliced_cylinder_walks(topo, face_data).unwrap_or(false) {
                    super::nonplanar::with_spliced_cylinder_walks(chart_cdt)
                        .ok()
                        .filter(|result| !result.mesh.indices.is_empty())
                } else {
                    None
                };
            spliced.map_or_else(stored_wires, Ok)
        }
        FaceSurface::Cone(cone) => {
            if face_data.inner_wires().is_empty() {
                // Boolean results can bound a cone by a winding chain of marched
                // NURBS pieces; the plain analytic sweep below ignores the
                // boundary and skins the full parametric band, so classify
                // meshes lose the wall lobes. Try the locally sampled band first.
                // A sector also needs the sampled rim: the apex's arbitrary
                // longitude must not extend the sweep past either ruling.
                let wire = topo.wire(face_data.outer_wire())?;
                // A wall cut by planes oblique to its axis is bounded by
                // ellipse, parabola or hyperbola sections. The band sweep
                // below skins their whole parametric rectangle, and the band
                // mesher declines them, so triangulate inside the actual
                // wire, as the solid path does, against a local pool.
                let plane_section = wire.edges().iter().any(|oe| {
                    topo.edge(oe.edge()).is_ok_and(|e| {
                        matches!(
                            e.curve(),
                            EdgeCurve::Ellipse(_)
                                | EdgeCurve::Hyperbola(_)
                                | EdgeCurve::Parabola(_)
                        )
                    })
                });
                // A section cutting off the cone's tip leaves a cap that
                // runs its seam out to the apex: the chart CDT closes its
                // polygon across the seam's far end, so fan the rim to the
                // apex instead, as the solid path does.
                let reaches_apex = wire.edges().iter().any(|oe| {
                    topo.edge(oe.edge()).is_ok_and(|e| {
                        [e.start(), e.end()].iter().any(|&vid| {
                            topo.vertex(vid).is_ok_and(|vertex| {
                                (vertex.point() - cone.apex()).length() <= vertex.tolerance()
                            })
                        })
                    })
                });
                // A cap cut off the tip by an oblique plane whose section is
                // the face's only boundary winds round the axis with no seam,
                // so the chart CDT cannot bound it either: only the apex fan
                // meshes it, and when the fan declines the face keeps the
                // established path below.
                let seamless_cap = plane_section
                    && !reaches_apex
                    && cone_wire_winds_without_seam(topo, wire, cone, deflection, angular_tol)?;
                let chart = || {
                    cone_chart_cdt(
                        topo,
                        face,
                        face_data,
                        cone,
                        deflection,
                        angular_tol,
                        curvature_floor,
                    )
                };
                let fan = || {
                    super::nonplanar::tessellate_band_face_local(
                        topo,
                        face_data,
                        deflection,
                        angular_tol,
                    )
                };
                // A sector fans too, unless its rim steps along a ruling.
                let sector = remus_check::util::cone_sector_walk(topo, face_data)?.is_some();
                let section_mesh = if sector {
                    match fan()? {
                        Some(mesh) => Some(mesh),
                        None => chart()?,
                    }
                } else if plane_section && (reaches_apex || seamless_cap) {
                    fan()?
                } else if plane_section {
                    chart()?
                } else {
                    None
                };
                let try_local = wire.edges().iter().any(|oe| {
                    topo.edge(oe.edge())
                        .is_ok_and(|e| matches!(e.curve(), EdgeCurve::NurbsCurve(_)))
                });
                if let Some(mesh) = section_mesh {
                    Ok(mesh)
                } else if try_local
                    && let Some(band) = super::nonplanar::tessellate_band_face_local(
                        topo,
                        face_data,
                        deflection,
                        angular_tol,
                    )?
                {
                    Ok(band)
                } else {
                    let v_range =
                        compute_v_param_range(topo, face_data, |p| cone.project_point(p).1);
                    let u_range =
                        compute_angular_range(topo, face_data, |p| cone.project_point(p))?;
                    let max_radius = cone.radius_at(v_range.1.abs().max(v_range.0.abs()));
                    let nu = segments_for_chord_deviation_a(
                        max_radius.max(0.01),
                        u_range.1 - u_range.0,
                        deflection,
                        angular_tol,
                        false,
                    );
                    let nv = 1;
                    let kind = if v_range.0.abs() < 1e-10 {
                        AnalyticKind::ConeApex
                    } else {
                        AnalyticKind::General
                    };
                    tessellate_analytic(cone, u_range, v_range, nu, nv, kind)
                }
            } else {
                let radius = super::nurbs::cone_chart_radius(topo, face_data, cone);
                tessellate_revolved_with_holes(
                    topo,
                    face_data,
                    cone,
                    radius,
                    deflection,
                    angular_tol,
                    None,
                    Some((0.0, cone.apex())),
                )
            }
        }
        FaceSurface::Sphere(sphere) => {
            let mut u_range = compute_angular_range(topo, face_data, |p| sphere.project_point(p))?;
            let mut v_range = compute_sphere_v_range(topo, face_data, sphere);
            let equator_direction = if !curvature_floor
                && sphere_display_grid_is_fine(sphere.radius(), deflection, angular_tol)
            {
                super::nonplanar::analytic_sphere_equator_direction(topo, face_data)?
            } else {
                None
            };
            if let Some(direction) = equator_direction {
                // Native spans prove a complete equator and its bounded side.
                // Endpoint polygons can select the wrong hemisphere after mixed
                // stored-edge reversal, or miss a full turn with unequal arcs.
                u_range.1 = u_range.0 + std::f64::consts::TAU;
                v_range = if direction > 0.0 {
                    (0.0, std::f64::consts::FRAC_PI_2)
                } else {
                    (-std::f64::consts::FRAC_PI_2, 0.0)
                };
            }
            let (defl_shrink, ang_shrink) = if curvature_floor {
                (SPHERE_DIAG_LEGACY, SPHERE_DIAG_LEGACY)
            } else {
                (SPHERE_DIAG_DEFL, SPHERE_DIAG_ANG)
            };
            // Trimmed sphere faces (a fillet's corner cap, a boolean
            // fragment) are generally not iso-parametric rectangles; the
            // sweep below would cover their UV bounding box and overhang the
            // boundary. Triangulate inside the actual wire instead: the
            // structured cap web is tried first (it self-validates and
            // declines full spheres, bands, and over-spread patches), then
            // the boundary-constrained CDT unless the boundary really spans a
            // full revolution (whole spheres, polar caps, latitude bands stay
            // on the sweep, which handles their seam/pole topology).
            let full_turn = u_range.1 - u_range.0 >= std::f64::consts::TAU - 1e-9;
            let trimmed = tessellate_trimmed_sphere_uvs(
                topo,
                face,
                face_data,
                sphere,
                deflection * defl_shrink,
                angular_tol * ang_shrink,
                !full_turn,
                equator_direction.is_some(),
                body,
            );
            if let Some(result) = trimmed {
                Ok(result)
            } else {
                // Both directions are curved at once; the worst-case sag is
                // along the diagonal, so shrink the step (~0.7) to keep it
                // within tol.
                let nu = segments_for_chord_deviation_a(
                    sphere.radius(),
                    u_range.1 - u_range.0,
                    deflection * defl_shrink,
                    angular_tol * ang_shrink,
                    curvature_floor,
                );
                let nv = segments_for_chord_deviation_a(
                    sphere.radius(),
                    v_range.1 - v_range.0,
                    deflection * defl_shrink,
                    angular_tol * ang_shrink,
                    curvature_floor,
                );
                let kind = sphere_analytic_kind(v_range);
                tessellate_analytic(sphere, u_range, v_range, nu, nv, kind)
            }
        }
        FaceSurface::Torus(torus)
            if torus_has_trimmed_boundary(topo, face_data)?
                || super::horn_torus_pole(torus).is_some() =>
        {
            // The analytic sweep below covers the boundary's whole UV box. A
            // torus trimmed by curves that are not its iso-circles (a corner
            // blend cut by a neighbouring round) is not that box, so the
            // sweep skins far more than the face; triangulate inside the
            // actual wire, as the solid path does, against a local pool. A
            // periodic band (a tube piece between two cuts across it) bounds
            // no chart polygon; it is meshed by the solid path's band mesher.
            let band = super::solid::tessellate_torus_band_face(
                topo,
                face,
                deflection,
                angular_tol,
                curvature_floor,
            )?;
            let meshed = band.map_or_else(
                || {
                    let mut mesh = super::TriangleMesh::default();
                    super::nonplanar::tessellate_nonplanar_cdt(
                        topo,
                        face,
                        face_data,
                        deflection,
                        angular_tol,
                        curvature_floor,
                        false,
                        &remus_math::det_hash::DetHashMap::default(),
                        &mut mesh,
                        &mut super::PointMergeMap::default(),
                    )
                    .map(|()| mesh)
                },
                Ok,
            );
            // What these leave open or lay on the wrong side of the loops.
            let mended = if let Some(body) = body {
                super::solid::mend_lone_torus_mesh(
                    topo,
                    body,
                    face,
                    deflection,
                    angular_tol,
                    curvature_floor,
                    meshed.as_ref().ok(),
                )?
            } else {
                None
            };
            Ok(with_torus_uvs(torus, mended.map_or(meshed, Ok)?))
        }
        FaceSurface::Torus(torus) => {
            // The sweep reads the outer wire alone.
            let holed = if let Some(body) = body
                && !face_data.inner_wires().is_empty()
            {
                super::solid::mend_lone_torus_mesh(
                    topo,
                    body,
                    face,
                    deflection,
                    angular_tol,
                    curvature_floor,
                    None,
                )?
            } else {
                None
            };
            if let Some(mesh) = holed {
                Ok(with_torus_uvs(torus, mesh))
            } else {
                let u_range = compute_angular_range(topo, face_data, |p| torus.project_point(p))?;
                let v_range = compute_torus_v_range(topo, face_data, torus)?;
                let nu = segments_for_chord_deviation_a(
                    torus.major_radius(),
                    u_range.1 - u_range.0,
                    deflection,
                    angular_tol,
                    true,
                );
                let nv = segments_for_chord_deviation_a(
                    torus.minor_radius(),
                    v_range.1 - v_range.0,
                    deflection,
                    angular_tol,
                    true,
                );
                tessellate_analytic(torus, u_range, v_range, nu, nv, AnalyticKind::General)
            }
        }
    }?;

    if is_reversed {
        for n in &mut result.mesh.normals {
            *n = -*n;
        }
        let tri_count = result.mesh.indices.len() / 3;
        for t in 0..tri_count {
            result.mesh.indices.swap(t * 3 + 1, t * 3 + 2);
        }
    }

    // The uvs of a face meshed on its reversed-axis chart are carried back
    // to its stored carrier, where callers evaluate them.
    if matches!(charted, std::borrow::Cow::Owned(_)) {
        for uv in &mut result.uvs {
            let (u, v) = super::cone_chart::stored_cone_uv(uv[0], uv[1]);
            *uv = [u, v];
        }
    }

    Ok(result)
}
