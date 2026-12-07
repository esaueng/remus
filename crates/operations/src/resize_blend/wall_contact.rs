//! The travel limit of a planar face whose blend rolls on a cylindrical wall
//! standing across the move.
//!
//! A block side rounded into a boss wall carries a seam round: a ball of the
//! round's radius `r` rolled along both, its centre at `r` from the side's
//! plane and at a fixed distance `D` from the wall's axis (`R + r` rolling
//! on the outside of a wall of radius `R`, `R - r` on its inside). Seen
//! along the axis, the centre's coordinate along the side's outward normal
//! is `t`, and the ball has a place only while `|t| <= D`. Moving the side
//! by `m` takes `t` to `t + m`, so the round has no position tangent to
//! both supports past `D - t` outward and past `-D - t` inward, whichever
//! route rebuilds the move. That is a limit of the edit, at a distance read
//! in closed form from the source.
//!
//! The numbers are the supports' own: the side's plane, the wall's axis and
//! radius, and the round's radius. The round's measured place only says
//! which side of the plane and of the wall it rolls on; a rebuilt round
//! sits where the supports put it, not where the source's carrier was
//! within tolerance. The plane's distance from the wall's axis is taken
//! over the stretch of axis the faces span, wherever the wall's carrier
//! keeps its origin. At the limit itself a round may still exist (a half
//! turn between a side and a wall `2r` apart), so the limit is stated only
//! for a move past it by more than the kernel resolves.
//!
//! The limit is the round's, not the sharp edge's. Pulled into the body, a
//! side leaves the wall's cylinder `2r` before the round does: in between,
//! plane and wall share no line, yet the round still bridges them (two such
//! rounds leave a neck between a boss and the block it has left), and a body
//! built there keeps every face. Routes that go through the sharp body
//! cannot build it and refuse `unproven`; this module states nothing there.
//!
//! Only that statement is made. A move short of the limit that no route
//! builds keeps its own refusal: the round may reach another face first, and
//! this module does not measure that.

use remus_math::compact_sort::CompactSort;
use remus_math::tolerance::Tolerance;
use remus_topology::Topology;
use remus_topology::explorer::{face_edges, face_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::{
    ResizeBlendError, blend_surface, describe_band, distinct_faces, solid_adjacency, tangent_across,
};
use crate::OperationsError;

/// Where the blend between a moved planar face and a cylindrical wall runs
/// out of positions tangent to both.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct WallContactLimit {
    /// The moved planar face.
    pub(super) moved: FaceId,
    /// The cylindrical blend face between [`Self::moved`] and [`Self::wall`].
    pub(super) band: FaceId,
    /// The cylindrical support the blend rolls on.
    pub(super) wall: FaceId,
    /// The wall's radius.
    pub(super) radius: f64,
    /// The blend's radius.
    pub(super) blend_radius: f64,
    /// The signed move, along the face's outward normal, past which the
    /// blend has no position.
    pub(super) limit: f64,
}

impl WallContactLimit {
    /// The typed refusal of a move of `distance` that reaches the limit.
    pub(super) fn refusal(&self, distance: f64) -> OperationsError {
        ResizeBlendError::ReconstructionFailed {
            kind: crate::RefusalKind::Limit,
            reason: format!(
                "blend face {} (radius {}) has no position tangent to both moved face {} and cylindrical wall face {} (radius {}) past it: the blend leaves the wall at a move of {}, and {distance} was asked",
                self.band.index(),
                self.blend_radius,
                self.moved.index(),
                self.wall.index(),
                self.radius,
                self.limit,
            ),
        }
        .into()
    }
}

/// Rounding of a coordinate of size one, with room for the handful of
/// operations between stored coordinates and a distance.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// Whether coordinates of size `scale` still resolve inside the linear
/// tolerance. A carrier may keep its origin anywhere along its axis, and a
/// part may sit anywhere in the world; where either puts the numbers a
/// limit is computed from beyond that resolution, nothing is stated.
fn resolves(scale: f64) -> bool {
    scale.is_finite() && ROUNDING * scale <= Tolerance::new().linear
}

/// The largest world coordinate of `point`, in magnitude.
fn coordinate(point: remus_math::vec::Point3) -> f64 {
    point.x().abs().max(point.y().abs()).max(point.z().abs())
}

/// `vector` at unit length, or `None` when it has no direction.
fn unit_vector(vector: remus_math::vec::Vec3) -> Option<remus_math::vec::Vec3> {
    let length = vector.length();
    (length.is_finite() && length > 0.0).then(|| vector * (1.0 / length))
}

/// The stretch of the line through `origin` along the unit `axis` that the
/// vertices of `faces` span, as signed distances from `origin`.
fn stations(
    topo: &Topology,
    faces: &[FaceId],
    origin: remus_math::vec::Point3,
    axis: remus_math::vec::Vec3,
) -> Result<Option<(f64, f64)>, OperationsError> {
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    for &face in faces {
        for vertex in face_vertices(topo, face)? {
            let station = (topo.vertex(vertex)?.point() - origin).dot(axis);
            low = low.min(station);
            high = high.max(station);
        }
    }
    Ok((low.is_finite() && high.is_finite()).then_some((low, high)))
}

/// The outward equation `n · x = offset` of a planar face.
fn outward_plane(
    topo: &Topology,
    face: FaceId,
) -> Result<Option<(remus_math::vec::Vec3, f64)>, OperationsError> {
    let data = topo.face(face)?;
    let FaceSurface::Plane { normal, d } = data.surface() else {
        return Ok(None);
    };
    Ok(Some(if data.is_reversed() {
        (-*normal, -*d)
    } else {
        (*normal, *d)
    }))
}

/// The nearest wall-contact limit a move of the planar `faces` by
/// `distance` passes, or `None` when it passes none.
///
/// Read for every cylindrical blend face tangent to a moved face whose
/// other support is a cylinder with a parallel axis lying along the face's
/// plane. The blend's carrier gives the ball's radius `r` and says where it
/// rolls: outside the wall (`D = R + r`) or inside it (`D = |R - r|`), and
/// on which side of the face's plane. The centre's coordinate `t` along the
/// face's outward normal, from the wall's axis, is then the plane's own
/// plus or minus `r`. The ball has a position while `|t| <= D`, so the
/// limits are `D - t` outward and `-D - t` inward, and a move passes one
/// when it is beyond it by more than the linear tolerance: a move short of
/// the reported limit, at it, or within tolerance of it states none. `t`
/// is read at both ends of the stretch of the wall's axis the three faces
/// span and the farther limit kept, so an axis that drifts from the plane
/// within the angular tolerance, or a wall origin far along it, moves no
/// limit nearer. The ball's centre is likewise read on the blend's axis
/// where the band is, and a carrier whose origin is too far from its faces
/// to resolve them states nothing. So does a plane whose stored normal is
/// not a unit vector to rounding: the routes read a request along such a
/// normal as different travels.
///
/// A blend the reading does not describe states no limit: one that is not a
/// cylinder along the wall, whose centre is not at its radius from the
/// face's plane, or does not roll on the wall (`D` neither `R + r` nor
/// `R - r`). Nor does a request the move refuses as given: a distance that
/// is not finite, or faces that do not share one outward plane.
pub(super) fn wall_contact_limit(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Result<Option<WallContactLimit>, OperationsError> {
    if !distance.is_finite() {
        return Ok(None);
    }
    let tolerance = Tolerance::new();
    let mut ordered = faces.to_vec();
    ordered.compact_sort_unstable_by_key(|face| face.index());
    let Some(&first) = ordered.first() else {
        return Ok(None);
    };
    let Some((normal, offset)) = outward_plane(topo, first)? else {
        return Ok(None);
    };
    // The selection moves as one, by a vector a route takes from whichever
    // selected face it reads first. A request means one travel to every
    // route only when every selected normal is a unit vector to rounding;
    // one that is not leaves the whole selection without a stated limit.
    if (normal.length() - 1.0).abs() > ROUNDING {
        return Ok(None);
    }
    for &other in &ordered[1..] {
        let Some((other_normal, other_offset)) = outward_plane(topo, other)? else {
            return Ok(None);
        };
        if (other_normal.length() - 1.0).abs() > ROUNDING
            || (other_normal - normal).length() > tolerance.angular
            || !tolerance.approx_eq(other_offset, offset)
        {
            return Ok(None);
        }
    }
    let adjacency = solid_adjacency(topo, solid)?;
    let mut nearest: Option<WallContactLimit> = None;
    let mut seen: Vec<FaceId> = Vec::new();
    for &moved in &ordered {
        // Each face by its own carrier: selected faces agree on their plane
        // only within tolerance.
        let Some((normal, offset)) = outward_plane(topo, moved)? else {
            continue;
        };
        // A request is a distance along the stored normal, and the routes
        // do not agree on what a normal of another length makes of it: one
        // carries the face by that vector, another adds the request to the
        // stored offset. Only a normal that is a unit vector to rounding
        // means one travel to all of them; any other states nothing.
        let unit = normal.length();
        if (unit - 1.0).abs() > ROUNDING {
            continue;
        }
        for edge in face_edges(topo, moved)? {
            let mut neighbours = distinct_faces(adjacency.faces_for_edge(edge));
            neighbours.compact_sort_unstable_by_key(|face| face.index());
            for band in neighbours {
                if ordered.contains(&band)
                    || seen.contains(&band)
                    || blend_surface(topo.face(band)?.surface()).is_none()
                    || !tangent_across(topo, edge, moved, band)?
                {
                    continue;
                }
                seen.push(band);
                let FaceSurface::Cylinder(ball) = topo.face(band)?.surface() else {
                    continue;
                };
                let blend_radius = ball.radius();
                let Some(ball_axis) = unit_vector(ball.axis()) else {
                    continue;
                };
                // The ball's centre where the band is: its axis at the
                // middle of the band's own stretch, not at the carrier's
                // stored origin, which may sit anywhere along that axis.
                let Some((band_low, band_high)) =
                    stations(topo, &[band], ball.origin(), ball_axis)?
                else {
                    continue;
                };
                if !resolves(band_low.abs().max(band_high.abs())) {
                    continue;
                }
                let centre = ball.origin() + ball_axis * (0.5 * (band_low + band_high));
                let from_plane =
                    normal.x() * centre.x() + normal.y() * centre.y() + normal.z() * centre.z()
                        - offset;
                if normal.dot(ball_axis).abs() > tolerance.angular
                    || !tolerance.approx_eq(from_plane.abs(), blend_radius)
                {
                    continue;
                }
                let Ok(description) = describe_band(topo, solid, band) else {
                    continue;
                };
                if !description.supports.contains(&moved) {
                    continue;
                }
                for &wall in &description.supports {
                    if ordered.contains(&wall) {
                        continue;
                    }
                    let FaceSurface::Cylinder(cylinder) = topo.face(wall)?.surface() else {
                        continue;
                    };
                    let Some(axis) = unit_vector(cylinder.axis()) else {
                        continue;
                    };
                    // The axes must be parallel and lie along the plane:
                    // only then is the ball's path a line across the wall.
                    if axis.cross(ball_axis).length() > tolerance.angular
                        || normal.dot(axis).abs() > tolerance.angular
                    {
                        continue;
                    }
                    let radius = cylinder.radius();
                    let wall_origin = cylinder.origin();
                    let across = centre - wall_origin;
                    let across = across - axis * across.dot(axis);
                    // Where the ball rolls is read from the band; how far
                    // from the axis that puts its centre is the supports'.
                    let measured = across.length();
                    let outside = tolerance.approx_eq(measured, radius + blend_radius);
                    let inside = tolerance.approx_eq(measured, (radius - blend_radius).abs());
                    // A radius too small to tell the two apart states none.
                    let reach = match (outside, inside) {
                        (true, false) => radius + blend_radius,
                        (false, true) => (radius - blend_radius).abs(),
                        _ => continue,
                    };
                    if reach <= tolerance.linear {
                        continue;
                    }
                    // The plane's coordinate from the axis is taken where
                    // the faces are, not at the wall's stored origin: an
                    // axis within the angular tolerance of the plane drifts
                    // from it along its length, and the origin may sit
                    // anywhere on it. Over the stretch of axis the three
                    // faces span, the ball must have no position at either
                    // end for the move to have none.
                    let Some((low, high)) =
                        stations(topo, &[band, wall, moved], wall_origin, axis)?
                    else {
                        continue;
                    };
                    // Every number below is built from world coordinates:
                    // the plane's offset, the axis points at both ends of
                    // the stretch, the ball's centre and the radii. Where
                    // the largest of them no longer resolves the linear
                    // tolerance (a part far from the world origin, or from
                    // the wall's own), the difference of two of them does
                    // not either, and nothing is stated.
                    let far = low.abs().max(high.abs());
                    let scale = [
                        far,
                        offset.abs(),
                        reach,
                        coordinate(wall_origin + axis * low),
                        coordinate(wall_origin + axis * high),
                        coordinate(wall_origin),
                        coordinate(centre),
                    ]
                    .into_iter()
                    .fold(0.0_f64, f64::max);
                    if !resolves(scale) {
                        continue;
                    }
                    let plane_from_axis = |station: f64| {
                        let foot = wall_origin + axis * station;
                        (offset
                            - (normal.x() * foot.x()
                                + normal.y() * foot.y()
                                + normal.z() * foot.z()))
                            / unit
                    };
                    let side = blend_radius.copysign(from_plane);
                    let (first, second) =
                        (plane_from_axis(low) + side, plane_from_axis(high) + side);
                    let (nearest_in, nearest_out) = (first.min(second), first.max(second));
                    if nearest_in.abs() >= reach || nearest_out.abs() >= reach {
                        continue;
                    }
                    let outward = reach - nearest_in;
                    let inward = -reach - nearest_out;
                    // Past the limit by more than the kernel resolves: the
                    // linear tolerance, what the angular tolerance lets the
                    // carriers turn over that stretch, and the rounding of
                    // coordinates of that size.
                    let margin = tolerance.linear
                        + 2.0 * tolerance.angular * (high - low)
                        + 2.0 * ROUNDING * scale.max(distance.abs());
                    let limit = if distance > outward + margin {
                        outward
                    } else if distance < inward - margin {
                        inward
                    } else {
                        continue;
                    };
                    if nearest.is_none_or(|found| limit.abs() < found.limit.abs()) {
                        nearest = Some(WallContactLimit {
                            moved,
                            band,
                            wall,
                            radius,
                            blend_radius,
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
    /// The front plane is 3 past the wall's axis along its own normal, and
    /// the front round's centre one further out, 7 from the axis: the round
    /// runs out of wall 3 further out and 11 further in.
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

    /// The limit a refusal quotes: the number after `at a move of`.
    fn quoted_limit(reason: &str) -> f64 {
        let (_, rest) = reason
            .split_once("the blend leaves the wall at a move of ")
            .unwrap_or_else(|| panic!("no quoted limit in: {reason}"));
        rest.split(',').next().unwrap().parse().unwrap()
    }

    #[test]
    fn a_side_pushed_off_the_wall_refuses_where_the_round_runs_out() {
        let mut topo = Topology::new();
        let solid = corner_boss(&mut topo);
        let front = planar(&topo, solid, [0.0, -1.0, 0.0]);

        // The ball's centre is 7 from the axis and 4 out along the normal.
        let found = wall_contact_limit(&topo, solid, &[front], 4.0)
            .unwrap()
            .expect("the round runs out of wall");
        assert!(near(found.limit, 3.0), "limit {}", found.limit);
        assert!(near(found.radius, 6.0));
        assert!(near(found.blend_radius, 1.0));
        // Review of #2249: a move short of the quoted limit, at it, or
        // within the linear tolerance of it states none.
        for distance in [found.limit - 5e-8, found.limit, found.limit + 5e-8] {
            assert_eq!(
                wall_contact_limit(&topo, solid, &[front], distance).unwrap(),
                None,
                "{distance}"
            );
        }
        assert!(
            wall_contact_limit(&topo, solid, &[front], found.limit + 1e-6)
                .unwrap()
                .is_some()
        );

        let error = crate::push_pull::move_faces(&mut topo, solid, &[front], 4.0)
            .expect_err("a move past the wall has no round to carry");
        let reason = limit_of(&error);
        assert!(near(quoted_limit(reason), 3.0), "{reason}");
        assert!(reason.ends_with(", and 4 was asked"), "{reason}");
        assert!(
            crate::validate::validate_solid(&topo, solid)
                .unwrap()
                .is_valid()
        );
    }

    /// Review of #2249: pulled into the body, the side leaves the wall's
    /// cylinder at -9, but the R1 round still bridges the two until -11
    /// (its centre 7 from the axis on the far side). Only that is a limit;
    /// in between the sharp routes refuse, and must not claim one.
    #[test]
    fn a_side_pulled_through_the_wall_refuses_only_where_the_round_runs_out() {
        let mut topo = Topology::new();
        let solid = corner_boss(&mut topo);
        let front = planar(&topo, solid, [0.0, -1.0, 0.0]);

        for distance in [-9.0, -9.5, -10.0, -10.9] {
            assert_eq!(
                wall_contact_limit(&topo, solid, &[front], distance).unwrap(),
                None,
                "{distance}"
            );
            let mut trial = topo.clone();
            if let Err(error) = crate::push_pull::move_faces(&mut trial, solid, &[front], distance)
            {
                assert_ne!(
                    error.refusal_kind(),
                    crate::RefusalKind::Limit,
                    "{distance}: {error}"
                );
            }
        }

        // Review of #2249: at -11 itself the round is a half turn between
        // the side at y = 8 and the wall at y = 6, tangent to each at its
        // own point. A body exists there, so the limit is only past it.
        for distance in [-11.0, -11.0 - 5e-8] {
            assert_eq!(
                wall_contact_limit(&topo, solid, &[front], distance).unwrap(),
                None,
                "{distance}"
            );
        }
        let mut trial = topo.clone();
        if let Err(error) = crate::push_pull::move_faces(&mut trial, solid, &[front], -11.0) {
            assert_ne!(error.refusal_kind(), crate::RefusalKind::Limit, "{error}");
        }

        let found = wall_contact_limit(&topo, solid, &[front], -12.0)
            .unwrap()
            .expect("the round runs out of wall on the far side");
        assert!(near(found.limit, -11.0), "limit {}", found.limit);
        let error = crate::push_pull::move_faces(&mut topo, solid, &[front], -12.0)
            .expect_err("a move through the wall leaves the round no position");
        let reason = limit_of(&error);
        assert!(near(quoted_limit(reason), -11.0), "{reason}");
        assert!(reason.ends_with(", and -12 was asked"), "{reason}");
    }

    /// Review of #2249: the limit is the supports' own, not the source
    /// round's measured place. A round whose carrier sits a few 1e-8 nearer
    /// the wall's axis (inside every recognition tolerance) still quotes
    /// -11, and a move just short of that states none, although it is past
    /// where the measured carrier alone would put the limit.
    #[test]
    fn a_round_placed_within_tolerance_quotes_the_supports_limit() {
        let mut topo = Topology::new();
        let solid = corner_boss(&mut topo);
        let front = planar(&topo, solid, [0.0, -1.0, 0.0]);
        let band = wall_contact_limit(&topo, solid, &[front], -12.0)
            .unwrap()
            .expect("the front round")
            .band;
        let FaceSurface::Cylinder(carrier) = topo.face(band).unwrap().surface().clone() else {
            panic!("the front round is a cylinder");
        };
        // Along the front's plane and towards the axis: the centre keeps its
        // radius from the plane and comes 5e-8 nearer the wall.
        let origin = carrier.origin();
        let step = -6e-8 * origin.x().signum();
        let nearer = remus_math::surfaces::CylindricalSurface::new(
            remus_math::vec::Point3::new(origin.x() + step, origin.y(), origin.z()),
            carrier.axis(),
            carrier.radius(),
        )
        .unwrap();
        let measured = (origin.x() + step).hypot(origin.y());
        assert!(measured < 7.0 - 4e-8 && measured > 7.0 - 6e-8, "{measured}");
        topo.face_mut(band)
            .unwrap()
            .set_surface(FaceSurface::Cylinder(nearer));

        let found = wall_contact_limit(&topo, solid, &[front], -12.0)
            .unwrap()
            .expect("the shifted round is still read");
        assert!((found.limit + 11.0).abs() < 1e-12, "limit {}", found.limit);
        // Past -(measured + 4), short of -11.
        assert_eq!(
            wall_contact_limit(&topo, solid, &[front], -10.999_999_97).unwrap(),
            None
        );
    }

    /// Review of #2249: the limit does not depend on where along its axis a
    /// wall's carrier keeps its origin. With the axis turned 5e-13 towards
    /// the front's normal (inside the angular tolerance), an origin a
    /// million units down the axis is the same wall, and quotes the same
    /// limit as one at the foot of the boss: a move just short of -11
    /// states none for either.
    #[test]
    fn a_wall_origin_far_along_a_drifting_axis_moves_no_limit() {
        let mut quoted = Vec::new();
        for far in [false, true] {
            let mut topo = Topology::new();
            let solid = corner_boss(&mut topo);
            let front = planar(&topo, solid, [0.0, -1.0, 0.0]);
            let wall = wall_contact_limit(&topo, solid, &[front], -12.0)
                .unwrap()
                .expect("the front round")
                .wall;
            let tilt = 5e-13;
            let origin = if far {
                remus_math::vec::Point3::new(0.0, -1e6 * tilt, -1e6)
            } else {
                remus_math::vec::Point3::new(0.0, 0.0, 0.0)
            };
            let turned = remus_math::surfaces::CylindricalSurface::new(
                origin,
                remus_math::vec::Vec3::new(0.0, tilt, 1.0),
                6.0,
            )
            .unwrap();
            topo.face_mut(wall)
                .unwrap()
                .set_surface(FaceSurface::Cylinder(turned));

            assert_eq!(
                wall_contact_limit(&topo, solid, &[front], -10.999_999_8).unwrap(),
                None,
                "far origin: {far}"
            );
            let mut trial = topo.clone();
            if let Err(error) =
                crate::push_pull::move_faces(&mut trial, solid, &[front], -10.999_999_8)
            {
                assert_ne!(error.refusal_kind(), crate::RefusalKind::Limit, "{error}");
            }
            quoted.push(
                wall_contact_limit(&topo, solid, &[front], -12.0)
                    .unwrap()
                    .expect("the round still runs out past -11")
                    .limit,
            );
        }
        assert!((quoted[0] - quoted[1]).abs() < 1e-9, "{quoted:?}");
        assert!((quoted[0] + 11.0).abs() < 1e-9, "{quoted:?}");
    }

    /// Review of #2249: a request is a distance along the stored normal,
    /// and the routes read it differently when that normal is not a unit
    /// vector: carried by the stored vector, 3.00000018 along a normal of
    /// length 0.99999991 travels 2.99999991; added to the stored offset,
    /// the same request along a normal of length 1.00000009 travels as
    /// little. Either is short of the limit at 3, and both planes are the
    /// front's own within tolerance. Such a plane states no limit at all;
    /// a normal that is a unit vector to rounding still does.
    #[test]
    fn a_normal_that_is_not_a_unit_vector_states_no_limit() {
        for scale in [0.999_999_91, 1.000_000_09] {
            let mut topo = Topology::new();
            let solid = corner_boss(&mut topo);
            let front = planar(&topo, solid, [0.0, -1.0, 0.0]);
            let FaceSurface::Plane { normal, d } = topo.face(front).unwrap().surface().clone()
            else {
                panic!("the front is a plane");
            };
            topo.face_mut(front)
                .unwrap()
                .set_surface(FaceSurface::Plane {
                    normal: normal * scale,
                    d: d * scale,
                });

            for distance in [3.000_000_18, 4.0, -12.0] {
                assert_eq!(
                    wall_contact_limit(&topo, solid, &[front], distance).unwrap(),
                    None,
                    "scale {scale}, distance {distance}"
                );
            }
            let mut trial = topo.clone();
            if let Err(error) =
                crate::push_pull::move_faces(&mut trial, solid, &[front], 3.000_000_18)
            {
                assert_ne!(
                    error.refusal_kind(),
                    crate::RefusalKind::Limit,
                    "scale {scale}: {error}"
                );
            }
        }

        let mut topo = Topology::new();
        let solid = corner_boss(&mut topo);
        let front = planar(&topo, solid, [0.0, -1.0, 0.0]);
        let FaceSurface::Plane { normal, .. } = topo.face(front).unwrap().surface().clone() else {
            panic!("the front is a plane");
        };
        assert!((normal.length() - 1.0).abs() <= ROUNDING);
        assert!(
            wall_contact_limit(&topo, solid, &[front], 4.0)
                .unwrap()
                .is_some()
        );
    }

    /// A block `[-15, 15] x [-3, 15] x [0, 24]` with an r6 boss, 28 tall,
    /// on the z axis: the boss stands through the block's front, which it
    /// splits into two coplanar patches, and both seams are rounded at r1.
    fn through_boss(topo: &mut Topology) -> (SolidId, Vec<FaceId>) {
        let boss = make_cylinder(topo, 6.0, 28.0).unwrap();
        let block = make_box(topo, 30.0, 18.0, 24.0).unwrap();
        crate::transform::transform_solid(topo, block, &Mat4::translation(-15.0, -3.0, 0.0))
            .unwrap();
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
                on_wall && vertical && near(a.y(), -3.0) && a.z().max(b.z()) <= 24.0 + 1e-6
            })
            .collect();
        assert_eq!(seams.len(), 2);
        let solid = crate::blend_ops::fillet_cascade(topo, fused, &seams, 1.0)
            .unwrap()
            .solid;
        let fronts: Vec<FaceId> = remus_topology::explorer::solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&face| {
                topo.face(face)
                    .unwrap()
                    .effective_plane_normal()
                    .is_some_and(|n| near(n.x(), 0.0) && near(n.y(), -1.0) && near(n.z(), 0.0))
            })
            .collect();
        assert_eq!(fronts.len(), 2, "the boss splits the front in two");
        (solid, fronts)
    }

    /// Review of #2249: a selection moves as one, by a vector a route takes
    /// from the selected face it reads first. With one of two coplanar
    /// front patches kept at a normal 9e-13 short of unit length, the other
    /// patch's round still stated a limit, for a travel the selection may
    /// not make. One such normal leaves the whole selection without a
    /// stated limit, whichever patch is named first.
    #[test]
    fn one_selected_normal_that_is_not_a_unit_vector_states_no_limit_for_the_selection() {
        let mut topo = Topology::new();
        let (solid, fronts) = through_boss(&mut topo);
        let found = wall_contact_limit(&topo, solid, &fronts, 4.0)
            .unwrap()
            .expect("both patches' rounds run out of wall");
        assert!(near(found.limit, 3.0), "limit {}", found.limit);

        let FaceSurface::Plane { normal, d } = topo.face(fronts[1]).unwrap().surface().clone()
        else {
            panic!("a front patch is a plane");
        };
        let scale = 1.0 - 9e-13;
        topo.face_mut(fronts[1])
            .unwrap()
            .set_surface(FaceSurface::Plane {
                normal: normal * scale,
                d: d * scale,
            });
        for selection in [[fronts[0], fronts[1]], [fronts[1], fronts[0]]] {
            for distance in [4.0, -12.0] {
                assert_eq!(
                    wall_contact_limit(&topo, solid, &selection, distance).unwrap(),
                    None,
                    "{distance}"
                );
            }
            let mut trial = topo.clone();
            if let Err(error) = crate::push_pull::move_faces(&mut trial, solid, &selection, 4.0) {
                assert_ne!(error.refusal_kind(), crate::RefusalKind::Limit, "{error}");
            }
        }
    }

    /// Review of #2249: a blend carrier may keep its origin anywhere along
    /// its axis. Beside a wall whose axis is turned 5e-13 from the blend's,
    /// an origin 5.5e12 up that axis read the ball two units nearer the
    /// wall's axis (inside rolling, 5, for outside, 7) and a move of -10
    /// was refused as a limit at -9. The centre is read where the band is,
    /// and an origin too far to resolve states nothing; one a thousand
    /// units up still quotes -11.
    #[test]
    fn a_blend_origin_far_along_its_axis_does_not_turn_the_ball_inside() {
        for (shift, quotes) in [(5.489_125_293_052e12, false), (1.0e3, true)] {
            let mut topo = Topology::new();
            let solid = corner_boss(&mut topo);
            let front = planar(&topo, solid, [0.0, -1.0, 0.0]);
            let found = wall_contact_limit(&topo, solid, &[front], -12.0)
                .unwrap()
                .expect("the front round");
            let turned = remus_math::surfaces::CylindricalSurface::new(
                remus_math::vec::Point3::new(0.0, 0.0, 0.0),
                remus_math::vec::Vec3::new(5e-13, 0.0, 1.0),
                6.0,
            )
            .unwrap();
            topo.face_mut(found.wall)
                .unwrap()
                .set_surface(FaceSurface::Cylinder(turned));
            let FaceSurface::Cylinder(carrier) = topo.face(found.band).unwrap().surface().clone()
            else {
                panic!("the front round is a cylinder");
            };
            let origin = carrier.origin();
            let lifted = remus_math::surfaces::CylindricalSurface::new(
                remus_math::vec::Point3::new(origin.x(), origin.y(), origin.z() + shift),
                remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
                carrier.radius(),
            )
            .unwrap();
            topo.face_mut(found.band)
                .unwrap()
                .set_surface(FaceSurface::Cylinder(lifted));

            assert_eq!(
                wall_contact_limit(&topo, solid, &[front], -10.0).unwrap(),
                None,
                "shift {shift}"
            );
            let mut trial = topo.clone();
            if let Err(error) = crate::push_pull::move_faces(&mut trial, solid, &[front], -10.0) {
                assert_ne!(error.refusal_kind(), crate::RefusalKind::Limit, "{error}");
            }
            let past = wall_contact_limit(&topo, solid, &[front], -12.0).unwrap();
            if quotes {
                let past = past.expect("an origin near the band still reads the round");
                assert!((past.limit + 11.0).abs() < 1e-6, "limit {}", past.limit);
            } else {
                assert_eq!(past, None);
            }
        }
    }

    /// Review of #2249: far from the world origin, coordinates stop
    /// resolving the linear tolerance (near 4.3e9 a coordinate steps by
    /// about 1e-6), so a limit computed from them is not known to it. With
    /// the corner boss carried that far along y and the wall's axis turned
    /// 5e-13, a request of 3.00000012 was refused as a limit at 3 although
    /// the round still fits up the boss. Nothing is stated there.
    #[test]
    fn a_part_too_far_from_the_world_origin_states_no_limit() {
        let mut topo = Topology::new();
        let solid = corner_boss(&mut topo);
        let lift = 4_294_967_312.0;
        crate::transform::transform_solid(&mut topo, solid, &Mat4::translation(0.0, lift, 0.0))
            .unwrap();
        let front = planar(&topo, solid, [0.0, -1.0, 0.0]);
        let turned = remus_math::surfaces::CylindricalSurface::new(
            remus_math::vec::Point3::new(0.0, lift, 320_000.0),
            remus_math::vec::Vec3::new(0.0, 5e-13, 1.0),
            6.0,
        )
        .unwrap();
        let walls: Vec<FaceId> = remus_topology::explorer::solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&face| {
                matches!(topo.face(face).unwrap().surface(),
                    FaceSurface::Cylinder(cylinder) if near(cylinder.radius(), 6.0))
            })
            .collect();
        assert!(!walls.is_empty());
        for wall in walls {
            topo.face_mut(wall)
                .unwrap()
                .set_surface(FaceSurface::Cylinder(turned.clone()));
        }

        for distance in [3.000_000_12, 4.0, -12.0] {
            assert_eq!(
                wall_contact_limit(&topo, solid, &[front], distance).unwrap(),
                None,
                "{distance}"
            );
        }
        let mut trial = topo.clone();
        if let Err(error) = crate::push_pull::move_faces(&mut trial, solid, &[front], 3.000_000_12)
        {
            assert_ne!(error.refusal_kind(), crate::RefusalKind::Limit, "{error}");
        }
    }

    /// Review of #2249: the wall limit stands in for one translation
    /// refusal only, a carried blend reaching a cylindrical wall the move
    /// does not carry. A selection the translation refuses as mismatched
    /// keeps every route's own words, even at a distance past the limit.
    #[test]
    fn only_the_walls_own_translation_refusal_yields_the_limit() {
        use super::super::{TranslationVerdict, blend_move_refusal, reconstruction};

        let mut topo = Topology::new();
        let solid = corner_boss(&mut topo);
        let front = planar(&topo, solid, [0.0, -1.0, 0.0]);
        assert!(
            wall_contact_limit(&topo, solid, &[front], 4.0)
                .unwrap()
                .is_some()
        );

        let wall = reconstruction(
            "blend face 1 reaches non-invariant cylinder support face 2 across edge 3",
        );
        let verdict = TranslationVerdict::of(&wall);
        let refusal = blend_move_refusal(
            &topo,
            solid,
            &[front],
            4.0,
            &"first",
            (&wall, verdict),
            None,
        );
        assert!(near(quoted_limit(limit_of(&refusal)), 3.0), "{refusal}");

        let others: [OperationsError; 3] = [
            remus_offset::OffsetError::MoveGroupMismatch {
                reference: front,
                face: front,
                reason: "selected faces are not coplanar with the same outward normal".into(),
            }
            .into(),
            reconstruction("blend face 1 reaches non-invariant plane support face 2 across edge 3"),
            reconstruction("boundary edge 3 reaches non-invariant unmoved face 2"),
        ];
        for other in others {
            let verdict = TranslationVerdict::of(&other);
            let refusal = blend_move_refusal(
                &topo,
                solid,
                &[front],
                4.0,
                &"first",
                (&other, verdict),
                None,
            );
            assert_eq!(
                refusal.refusal_kind(),
                crate::RefusalKind::Unproven,
                "{refusal}"
            );
            let text = refusal.to_string();
            assert!(text.contains(&other.to_string()), "{text}");
            assert!(!text.contains("leaves the wall"), "{text}");
        }
    }

    #[test]
    fn a_move_that_keeps_the_round_states_no_limit_and_builds() {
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

    /// Review of #2249: a request the move refuses as given keeps that
    /// refusal. Two faces that share no plane, or a distance that is not
    /// finite, state no wall limit although the front alone would.
    #[test]
    fn a_request_refused_as_given_states_no_wall_limit() {
        let mut topo = Topology::new();
        let solid = corner_boss(&mut topo);
        let front = planar(&topo, solid, [0.0, -1.0, 0.0]);
        let left = planar(&topo, solid, [-1.0, 0.0, 0.0]);

        assert_eq!(
            wall_contact_limit(&topo, solid, &[front, left], 4.0).unwrap(),
            None
        );
        let error = crate::push_pull::move_faces(&mut topo, solid, &[front, left], 4.0)
            .expect_err("perpendicular faces do not move together");
        assert_ne!(error.refusal_kind(), crate::RefusalKind::Limit, "{error}");
        assert!(!error.to_string().contains("leaves the wall"), "{error}");

        for distance in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            assert_eq!(
                wall_contact_limit(&topo, solid, &[front], distance).unwrap(),
                None
            );
            let error = crate::push_pull::move_faces(&mut topo, solid, &[front], distance)
                .expect_err("a distance that is not finite is refused");
            assert_ne!(error.refusal_kind(), crate::RefusalKind::Limit, "{error}");
            assert!(!error.to_string().contains("leaves the wall"), "{error}");
        }
    }
}
