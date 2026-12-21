//! Solid-scoped surface selection and joins for face thickening.

use remus_math::compact_sort::CollectBTreeSet;
use std::collections::BTreeSet;

use remus_math::mat::Mat4;
use remus_math::surfaces::SphericalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Vec3;
use remus_topology::Topology;
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::transaction::run_validated;

use super::{planar_nurbs_normal, thicken, unsupported};
use crate::OperationsError;
use crate::copy::{copy_solid_between, copy_solid_between_with_entity_map};
use crate::primitives::make_sphere;
use crate::transform::{TransformPolicy, transform_solid_detailed};

/// Sweep selected surfaces of `source` along their outward normals, inward
/// for negative `thickness`.
///
/// Returns only the swept material. Repeated picks count once. The result
/// is independent of the source, even on planar caps.
///
/// Either hemisphere of a certified complete sphere selects the whole sphere.
/// Other single faces follow [`thicken`]. A neighbouring NURBS carrier must
/// be provably planar, since a curved patch can continue the picked surface.
/// Two perpendicular rectangular faces sharing a full convex or concave
/// edge join by extending or trimming their offset planes.
///
/// # Errors
///
/// Empty or foreign selections and non-finite or tolerance-zero distances
/// are invalid. Sources that fail solid validation, unsupported joins, unproved
/// surface partitions, folds and collapsed offsets are refused. Any failure
/// rolls back the whole operation.
pub fn thicken_faces(
    topo: &mut Topology,
    source: SolidId,
    faces: &[FaceId],
    thickness: f64,
) -> Result<SolidId, OperationsError> {
    let tol = Tolerance::new();
    if faces.is_empty() || !thickness.is_finite() || tol.approx_eq(thickness, 0.0) {
        return Err(OperationsError::InvalidInput {
            reason: "thickening requires faces and a finite non-zero thickness".into(),
        });
    }
    let boundary = solid_faces(topo, source)?;
    let selected: BTreeSet<_> = faces.iter().copied().collect_btree_set();
    if !selected.is_subset(&boundary.iter().copied().collect_btree_set()) {
        return Err(OperationsError::InvalidInput {
            reason: "selected face does not belong to the source solid".into(),
        });
    }
    // Two uses per edge alone do not certify the outward normal field:
    // flipping one face preserves the edge counts of the whole shell.
    if !crate::validate::validate_solid(topo, source)?.is_valid() {
        return Err(unsupported("expected a valid source solid".into()));
    }
    let picks: Vec<_> = selected.into_iter().collect();
    run_validated(
        topo,
        |topo| sweep(topo, source, &boundary, &picks, thickness),
        |topo, &result| {
            let report = crate::validate::validate_solid(topo, result)?;
            if report.is_valid() {
                Ok(())
            } else {
                Err(OperationsError::BodyValidationFailed {
                    body_class: "solid",
                    error_count: report.error_count(),
                })
            }
        },
    )
}

fn sweep(
    topo: &mut Topology,
    source: SolidId,
    boundary: &[FaceId],
    picks: &[FaceId],
    thickness: f64,
) -> Result<SolidId, OperationsError> {
    if let Some(sphere) = remus_check::distance::complete_sphere(topo, source)? {
        for &face in boundary {
            if topo.face(face)?.is_reversed() {
                return Err(unsupported("expected outward spherical faces".into()));
            }
        }
        let segments = topo
            .wire(topo.face(boundary[0])?.outer_wire())?
            .edges()
            .len();
        return spherical_layer(topo, &sphere, segments, thickness);
    }

    // A periodic seam can have the same face on both sides. A distinct
    // neighbour on the same carrier needs a joint sweep, never a seam wall.
    let adjacency = topo.build_adjacency(source)?;
    for &face in picks {
        let surface = topo.face(face)?.surface();
        for &other in adjacency.neighbors_of_face(face) {
            if other != face && same_surface(surface, topo.face(other)?.surface())? {
                return Err(unsupported("uncertified split surface".into()));
            }
        }
    }
    match *picks {
        [face] => single_face(topo, source, face, thickness),
        [a, b] => joined_rectangles(topo, a, b, thickness),
        _ => Err(unsupported("unsupported selection of joined faces".into())),
    }
}

fn same_surface(a: &FaceSurface, b: &FaceSurface) -> Result<bool, OperationsError> {
    let tol = Tolerance::new();
    // A rational patch may describe an analytic carrier exactly. Refuse
    // unqualified nets on either side instead of treating a change of
    // representation as a physical boundary.
    let plane_normal = |s: &FaceSurface| match s {
        FaceSurface::Plane { normal, .. } => Ok(Some(*normal)),
        FaceSurface::Nurbs(n) => planar_nurbs_normal(n, tol).map(Some),
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => Ok(None),
    };
    Ok(match (plane_normal(a)?, plane_normal(b)?) {
        // The shared edge supplies a common point for two parallel planes.
        (Some(p), Some(q)) => p.cross(q).length() <= tol.angular,
        (None, None) => crate::projection::same_carrier(a, b),
        _ => false,
    })
}

fn single_face(
    topo: &mut Topology,
    source: SolidId,
    face: FaceId,
    thickness: f64,
) -> Result<SolidId, OperationsError> {
    let data = topo.face(face)?;
    let delta = if data.is_reversed() {
        -thickness
    } else {
        thickness
    };
    match data.surface() {
        FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => {
            // Extrusion normalizes profile curves in place and can reuse
            // their edges. Keep both effects away from the input solid.
            let mut work = Topology::new();
            let copy = copy_solid_between_with_entity_map(topo, &mut work, source)?;
            let profile = copy
                .face_map
                .get(&face.index())
                .ok_or_else(|| unsupported("missing copied profile".into()))?;
            let result = thicken(&mut work, *profile, thickness)?;
            return copy_solid_between(&work, topo, result);
        }
        FaceSurface::Cone(cone) if delta < 0.0 => {
            // For rulings and parallels the least radius occurs at a
            // vertex. Test the signed radius before projection can swap
            // the meridian by half a turn at the apex.
            for edge in face_edges(topo, face)? {
                let e = topo.edge(edge)?;
                for vertex in [e.start(), e.end()] {
                    let v = cone.project_point(topo.vertex(vertex)?.point()).1;
                    if cone.radius_at(v) + delta * cone.half_angle().sin()
                        <= Tolerance::new().linear
                    {
                        return Err(unsupported("cone offset reaches its axis".into()));
                    }
                }
            }
        }
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => {}
    }
    thicken(topo, face, thickness)
}

fn spherical_layer(
    topo: &mut Topology,
    sphere: &SphericalSurface,
    segments: usize,
    thickness: f64,
) -> Result<SolidId, OperationsError> {
    let r = sphere.radius();
    let moved = r + thickness;
    let tol = Tolerance::new();
    if !moved.is_finite()
        || moved <= tol.linear
        || (moved - r - thickness).abs() > tol.linear
        || tol.approx_eq_abs(moved, r)
    {
        return Err(unsupported(
            "sphere offset collapses or loses the requested distance".into(),
        ));
    }
    // Each equator is internal to a closed shell. Construct both in a
    // scratch arena so only the annulus is published, with no auxiliary
    // solids and no references to the original boundary.
    let c = sphere.center();
    let translation = Mat4::translation(c.x(), c.y(), c.z());
    let mut work = Topology::new();
    let mut ball = |radius| -> Result<SolidId, OperationsError> {
        let id = make_sphere(&mut work, radius, segments)?;
        transform_solid_detailed(&mut work, id, &translation, TransformPolicy::ExactOnly)?;
        if remus_check::distance::complete_sphere(&work, id)?.is_none() {
            return Err(unsupported("cannot preserve the spherical equator".into()));
        }
        Ok(id)
    };
    let outer = ball(r.max(moved))?;
    let inner = ball(r.min(moved))?;
    for face in solid_faces(&work, inner)? {
        work.face_mut(face)?.set_reversed(true);
    }
    let cavity = work.solid(inner)?.outer_shell();
    work.solid_mut(outer)?.add_inner_shell(cavity);
    copy_solid_between(&work, topo, outer)
}

fn unsupported_join() -> OperationsError {
    unsupported("join requires perpendicular rectangles sharing one full edge".into())
}

/// Measure from the shared edge along the negative normal of the other
/// plane. The width is positive at a convex edge, negative at a concave one.
fn signed_extent(
    topo: &Topology,
    face: FaceId,
    common: remus_topology::EdgeId,
    across: Vec3,
    thickness: f64,
) -> Result<f64, OperationsError> {
    use remus_topology::edge::EdgeCurve;

    let tol = Tolerance::new();
    let data = topo.face(face)?;
    let wire = topo.wire(data.outer_wire())?;
    let edges = wire.edges();
    if !data.inner_wires().is_empty() || !wire.is_closed() || edges.len() != 4 {
        return Err(unsupported_join());
    }
    let first = edges
        .iter()
        .position(|e| e.edge() == common)
        .ok_or_else(unsupported_join)?;
    let mut corners = Vec::with_capacity(4);
    for i in 0..4 {
        let oe = edges[(first + i) % 4];
        let e = topo.edge(oe.edge())?;
        let next = edges[(first + i + 1) % 4];
        if !matches!(e.curve(), EdgeCurve::Line)
            || oe.oriented_end(e) != next.oriented_start(topo.edge(next.edge())?)
        {
            return Err(unsupported_join());
        }
        crate::authoritative_edge_domain(e, "thicken join")?;
        corners.push(topo.vertex(oe.oriented_start(e))?.point());
    }
    let width = (corners[0] - corners[3]).dot(across);
    let step = across * width;
    // The offset corner moves by +thickness along the other normal.
    // The remaining leg must keep its direction and clear tolerance.
    let remaining = (width + thickness) * width.signum();
    if !(width.is_finite()
        && width.abs() > tol.linear
        && remaining.is_finite()
        && remaining > tol.linear
        && (corners[0] - corners[3] - step).length() <= tol.linear
        && (corners[1] - corners[2] - step).length() <= tol.linear)
    {
        return Err(unsupported_join());
    }
    Ok(width)
}

fn joined_rectangles(
    topo: &mut Topology,
    a: FaceId,
    b: FaceId,
    thickness: f64,
) -> Result<SolidId, OperationsError> {
    let shared = remus_topology::explorer::shared_edges(topo, a, b)?;
    let &[common] = shared.as_slice() else {
        return Err(unsupported_join());
    };
    let normal = |face| {
        topo.face(face)?
            .effective_plane_normal()
            .ok_or_else(unsupported_join)
    };
    let (na, nb) = (normal(a)?, normal(b)?);
    let edge = topo.edge(common)?;
    let p = topo.vertex(edge.start())?.point();
    let span = topo.vertex(edge.end())?.point() - p;
    let tol = Tolerance::new();
    if !(span.length() > tol.linear
        && span.dot(na).abs() <= tol.linear
        && span.dot(nb).abs() <= tol.linear
        && (na.length() - 1.0).abs() <= tol.angular
        && (nb.length() - 1.0).abs() <= tol.angular
        && na.dot(nb).abs() <= tol.angular
        && (na.dot(nb) * thickness).abs() <= tol.linear)
    {
        return Err(unsupported_join());
    }
    let width_a = signed_extent(topo, a, common, nb, thickness)?;
    let width_b = signed_extent(topo, b, common, na, thickness)?;
    if width_a.is_sign_positive() != width_b.is_sign_positive() {
        return Err(unsupported_join());
    }
    let end_a = p - nb * width_a;
    let end_b = p - na * width_b;
    // In the plane normal to the shared edge the moved lines intersect
    // at p + t(na + nb), for either sign. A single six-sided section
    // includes the outside corner or removes the inside overlap exactly once.
    let section = [
        end_a,
        p,
        end_b,
        end_b + nb * thickness,
        p + (na + nb) * thickness,
        end_a + na * thickness,
    ];
    let mut work = Topology::new();
    let profile = remus_topology::builder::make_planar_face(&mut work, &section, tol.linear)?;
    let result = crate::extrude::extrude(&mut work, profile, span.normalize()?, span.length())?;
    copy_solid_between(&work, topo, result)
}
