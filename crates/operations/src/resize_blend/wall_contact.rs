//! The travel limit of a planar face whose blend rolls on a cylindrical wall
//! standing across the move.
//!
//! A block side rounded into a boss wall keeps that round only while its
//! plane cuts the wall's cylinder: the sharp edge the round replaces is the
//! line where the two meet. Moving the side along its normal slides that
//! line round the wall until the plane is tangent to the cylinder, at a
//! signed axis-to-plane distance of plus or minus the wall's radius. From
//! there on plane and wall share no edge and the round has nothing to roll
//! on, whichever route rebuilds the move: the contact chain of the blend
//! has changed. That is a limit of the edit, at a distance read in closed
//! form from the source.
//!
//! Only that statement is made. A move short of the tangent position that
//! no route builds keeps its own refusal: the round may stop fitting, or
//! reach another face, before the plane leaves the wall, and this module
//! does not measure those.

use remus_math::compact_sort::CompactSort;
use remus_math::tolerance::Tolerance;
use remus_topology::Topology;
use remus_topology::explorer::face_edges;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::{
    ResizeBlendError, blend_surface, describe_band, distinct_faces, solid_adjacency, tangent_across,
};
use crate::OperationsError;

/// Where a moved planar face leaves a cylindrical wall its blend rolls on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct WallContactLimit {
    /// The moved planar face.
    pub(super) moved: FaceId,
    /// A face of the blend between [`Self::moved`] and [`Self::wall`].
    pub(super) band: FaceId,
    /// The cylindrical support the blend rolls on.
    pub(super) wall: FaceId,
    /// The wall's radius.
    pub(super) radius: f64,
    /// The signed move, along the face's outward normal, at which the face's
    /// plane is tangent to the wall.
    pub(super) limit: f64,
}

impl WallContactLimit {
    /// The typed refusal of a move of `distance` that reaches the limit.
    pub(super) fn refusal(&self, distance: f64) -> OperationsError {
        ResizeBlendError::ReconstructionFailed {
            kind: crate::RefusalKind::Limit,
            reason: format!(
                "blend face {} rolls on cylindrical wall face {} (radius {}) only while moved face {} cuts that wall: the face leaves the wall at a move of {}, and {distance} was asked",
                self.band.index(),
                self.wall.index(),
                self.radius,
                self.moved.index(),
                self.limit,
            ),
        }
        .into()
    }
}

/// The nearest wall-contact limit a move of the planar `faces` by
/// `distance` reaches, or `None` when it reaches none.
///
/// Read for every blend band tangent to a moved face whose other support is
/// a cylinder with its axis along the face's plane: with `s` the signed
/// distance from the axis to the plane along the face's outward normal and
/// `R` the cylinder's radius, the plane cuts the cylinder exactly while
/// `|s| < R`, so the move reaches the limit at `R - s` outward and `-R - s`
/// inward. A support the plane does not cut in the source (tangent to it
/// already, as a round riding on the face is) states no limit.
pub(super) fn wall_contact_limit(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Result<Option<WallContactLimit>, OperationsError> {
    let tolerance = Tolerance::new();
    let adjacency = solid_adjacency(topo, solid)?;
    let mut ordered = faces.to_vec();
    ordered.compact_sort_unstable_by_key(|face| face.index());
    let mut nearest: Option<WallContactLimit> = None;
    for &moved in &ordered {
        let face = topo.face(moved)?;
        let FaceSurface::Plane { normal, d } = face.surface() else {
            continue;
        };
        // The outward equation `n · x = offset`.
        let (normal, offset) = if face.is_reversed() {
            (-*normal, -*d)
        } else {
            (*normal, *d)
        };
        let mut seen: Vec<FaceId> = Vec::new();
        for edge in face_edges(topo, moved)? {
            let mut neighbours = distinct_faces(adjacency.faces_for_edge(edge));
            neighbours.compact_sort_unstable_by_key(|face| face.index());
            for band in neighbours {
                if band == moved
                    || ordered.contains(&band)
                    || seen.contains(&band)
                    || blend_surface(topo.face(band)?.surface()).is_none()
                    || !tangent_across(topo, edge, moved, band)?
                {
                    continue;
                }
                seen.push(band);
                let Ok(description) = describe_band(topo, solid, band) else {
                    continue;
                };
                if !description.supports.contains(&moved) {
                    continue;
                }
                for &wall in &description.supports {
                    if wall == moved {
                        continue;
                    }
                    let FaceSurface::Cylinder(cylinder) = topo.face(wall)?.surface() else {
                        continue;
                    };
                    // The axis must lie along the plane: only then does the
                    // move change the plane's distance from it.
                    if normal.dot(cylinder.axis()).abs() > tolerance.angular {
                        continue;
                    }
                    let radius = cylinder.radius();
                    let origin = cylinder.origin();
                    let on_axis =
                        normal.x() * origin.x() + normal.y() * origin.y() + normal.z() * origin.z();
                    let reach = offset - on_axis;
                    if reach.abs() >= radius - tolerance.linear {
                        continue;
                    }
                    let limit = if reach + distance >= radius - tolerance.linear {
                        radius - reach
                    } else if reach + distance <= -radius + tolerance.linear {
                        -radius - reach
                    } else {
                        continue;
                    };
                    if nearest.is_none_or(|found| limit.abs() < found.limit.abs()) {
                        nearest = Some(WallContactLimit {
                            moved,
                            band,
                            wall,
                            radius,
                            limit,
                        });
                    }
                }
            }
        }
    }
    Ok(nearest)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use remus_math::mat::Mat4;
    use remus_topology::edge::EdgeId;

    use super::*;
    use crate::primitives::{make_box, make_cylinder};

    fn near(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-6
    }

    /// A block `[2, 32] x [-3, 15] x [0, 24]` with an r6 boss, 28 tall, on
    /// the z axis: the boss stands in the block's corner, cut by its front
    /// (`y = -3`) and left (`x = 2`) sides, and both seams are rounded at r1.
    /// The front plane is 3 short of the wall's axis along its own normal,
    /// so it leaves the wall 3 further out and 9 further in.
    fn corner_boss(topo: &mut Topology) -> SolidId {
        let boss = make_cylinder(topo, 6.0, 28.0).unwrap();
        let block = make_box(topo, 30.0, 18.0, 24.0).unwrap();
        crate::transform::transform_solid(topo, block, &Mat4::translation(2.0, -3.0, 0.0)).unwrap();
        let fused = crate::compound_ops::fuse_solids(topo, &[boss, block]).unwrap();
        crate::heal::unify_faces_checked(topo, fused).unwrap();
        let seams: Vec<EdgeId> = remus_topology::explorer::solid_edges(topo, fused)
            .unwrap()
            .into_iter()
            .filter(|&edge| {
                let data = topo.edge(edge).unwrap();
                let a = topo.vertex(data.start()).unwrap().point();
                let b = topo.vertex(data.end()).unwrap().point();
                let on_wall = near(a.x().hypot(a.y()), 6.0) && near(b.x().hypot(b.y()), 6.0);
                let vertical = near(a.x(), b.x()) && near(a.y(), b.y()) && !near(a.z(), b.z());
                let on_side = near(a.y(), -3.0) || near(a.x(), 2.0);
                on_wall && vertical && on_side && a.z().max(b.z()) <= 24.0 + 1e-6
            })
            .collect();
        assert_eq!(seams.len(), 2);
        crate::blend_ops::fillet_cascade(topo, fused, &seams, 1.0)
            .unwrap()
            .solid
    }

    fn planar(topo: &Topology, solid: SolidId, normal: [f64; 3]) -> FaceId {
        let faces: Vec<FaceId> = remus_topology::explorer::solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&face| {
                topo.face(face)
                    .unwrap()
                    .effective_plane_normal()
                    .is_some_and(|n| {
                        near(n.x(), normal[0]) && near(n.y(), normal[1]) && near(n.z(), normal[2])
                    })
                    && remus_topology::explorer::face_edges(topo, face)
                        .unwrap()
                        .len()
                        > 3
            })
            .collect();
        assert_eq!(faces.len(), 1, "one block face with normal {normal:?}");
        faces[0]
    }

    fn limit_of(error: &OperationsError) -> &str {
        match error {
            OperationsError::ResizeBlend(ResizeBlendError::ReconstructionFailed {
                kind: crate::RefusalKind::Limit,
                reason,
            }) => reason,
            other => panic!("expected a typed limit, got {other}"),
        }
    }

    #[test]
    fn a_side_pushed_off_the_wall_refuses_at_the_tangent_distance() {
        let mut topo = Topology::new();
        let solid = corner_boss(&mut topo);
        let front = planar(&topo, solid, [0.0, -1.0, 0.0]);

        let found = wall_contact_limit(&topo, solid, &[front], 4.0)
            .unwrap()
            .expect("the front leaves the wall");
        assert!(near(found.limit, 3.0), "limit {}", found.limit);
        assert!(near(found.radius, 6.0));
        // At the tangent position itself the plane no longer cuts the wall.
        assert!(
            wall_contact_limit(&topo, solid, &[front], 3.0)
                .unwrap()
                .is_some()
        );

        let error = crate::push_pull::move_faces(&mut topo, solid, &[front], 4.0)
            .expect_err("a move past the wall has no round to carry");
        let reason = limit_of(&error);
        assert!(
            reason.contains("leaves the wall at a move of 3, and 4 was asked"),
            "{reason}"
        );
        assert!(
            crate::validate::validate_solid(&topo, solid)
                .unwrap()
                .is_valid()
        );
    }

    #[test]
    fn a_side_pulled_through_the_wall_refuses_at_the_far_tangent_distance() {
        let mut topo = Topology::new();
        let solid = corner_boss(&mut topo);
        let front = planar(&topo, solid, [0.0, -1.0, 0.0]);

        let found = wall_contact_limit(&topo, solid, &[front], -10.0)
            .unwrap()
            .expect("the front leaves the wall on its far side");
        assert!(near(found.limit, -9.0), "limit {}", found.limit);

        let error = crate::push_pull::move_faces(&mut topo, solid, &[front], -10.0)
            .expect_err("a move through the wall detaches the boss");
        let reason = limit_of(&error);
        assert!(
            reason.contains("leaves the wall at a move of -9, and -10 was asked"),
            "{reason}"
        );
    }

    #[test]
    fn a_move_that_keeps_the_wall_contact_states_no_limit_and_builds() {
        let mut topo = Topology::new();
        let solid = corner_boss(&mut topo);
        let front = planar(&topo, solid, [0.0, -1.0, 0.0]);
        for distance in [-8.5, -2.0, 1.5, 2.5] {
            assert_eq!(
                wall_contact_limit(&topo, solid, &[front], distance).unwrap(),
                None,
                "{distance}"
            );
        }

        let before = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        let moved = crate::push_pull::move_faces(&mut topo, solid, &[front], 1.5).unwrap();
        assert!(
            crate::validate::validate_solid(&topo, moved)
                .unwrap()
                .is_valid()
        );
        let after = crate::measure::solid_volume(&topo, moved, 0.01).unwrap();
        assert!(after > before, "{before} -> {after}");
        // The seam round is still there, rolled on along the wall.
        let rounds = remus_topology::explorer::solid_faces(&topo, moved)
            .unwrap()
            .into_iter()
            .filter(|&face| {
                matches!(topo.face(face).unwrap().surface(),
                    FaceSurface::Cylinder(cylinder) if near(cylinder.radius(), 1.0))
            })
            .count();
        assert_eq!(rounds, 2);
    }

    #[test]
    fn a_face_moved_along_the_wall_axis_states_no_limit() {
        let mut topo = Topology::new();
        let solid = corner_boss(&mut topo);
        let bottom = planar(&topo, solid, [0.0, 0.0, -1.0]);
        for distance in [-100.0, 100.0] {
            assert_eq!(
                wall_contact_limit(&topo, solid, &[bottom], distance).unwrap(),
                None
            );
        }
    }
}
