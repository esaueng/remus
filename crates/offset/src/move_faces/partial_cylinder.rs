//! Clearance for coaxially resizing a general partial-turn boss wall.
//!
//! [`super::quarter_cylinder`] certifies the single quarter-sector prism. This
//! module certifies any outward cylinder wall bounded by axial lines and
//! coaxial circles, such as a boss fused into one corner of a block whose wall
//! is a partial turn below the block top and a full turn above it. Each axial
//! side must lie on a plane parallel to the axis and each rim on a plane
//! perpendicular to it, so a rim re-trims as a coaxial circle. A side on a
//! plane through the axis slides radially along it. A side on a plane off the
//! axis (the block's face moved off the boss axis) slides along that plane,
//! perpendicular to the axis, to where the plane cuts the new wall; the plane
//! must cut the wall at both radii, so the contact keeps its branch.
//!
//! The swept region is over-approximated by the full annular slab between the
//! old and new radii over the wall's axial span. Every source edge outside the
//! wall boundary must clear that slab, except a straight edge that leaves a
//! wall vertex along the line that vertex slides on (radial, or along its
//! side's plane), away from the axis, and ends beyond the slab: the moving
//! vertex slides along it. Every face not adjacent to the wall must clear the slab as
//! a whole, which also covers a face pierced by the slab with no boundary edge
//! inside it. A violation is a typed [`OffsetError::TopologyChange`]; the
//! over-approximation can only refuse a valid edit, never accept a contact.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::{surfaces::CylindricalSurface, tolerance::Tolerance, vec::Vec3};
use remus_topology::{
    Topology,
    edge::{EdgeCurve, EdgeId},
    face::{FaceId, FaceSurface},
};

use crate::{OffsetError, UnsupportedMoveCause};

fn unsupported(face: FaceId, cause: UnsupportedMoveCause, reason: &str) -> OffsetError {
    OffsetError::UnsupportedMoveFace {
        face,
        surface_type: "cylinder",
        cause,
        reason: reason.into(),
    }
}

fn contact(
    kind: crate::RefusalKind,
    face: Option<FaceId>,
    edge: Option<EdgeId>,
    reason: &str,
) -> OffsetError {
    OffsetError::TopologyChange {
        kind,
        face,
        edge,
        reason: reason.into(),
    }
}

/// Cylinder-frame coordinates `(u, v, w)`, with `w` along the axis.
struct Frame {
    origin: remus_math::vec::Point3,
    u: Vec3,
    v: Vec3,
    w: Vec3,
}

impl Frame {
    fn coordinates(&self, point: remus_math::vec::Point3) -> [f64; 3] {
        let delta = point - self.origin;
        [delta.dot(self.u), delta.dot(self.v), delta.dot(self.w)]
    }

    fn radius(&self, point: remus_math::vec::Point3) -> f64 {
        let [u, v, _] = self.coordinates(point);
        u.hypot(v)
    }
}

/// An axis-aligned box in cylinder-frame coordinates, with bounds on the
/// distance from the axis.
///
/// The box depends on how the frame is turned about the axis: a straight edge
/// far from a boss whose seam (and so its frame) is turned 120° has a box
/// reaching nearly to the axis. The distance bounds do not, so a point set
/// may meet the sweep only where both say it may.
#[derive(Clone, Copy)]
struct FrameBox {
    lo: [f64; 3],
    hi: [f64; 3],
    /// Least and greatest distance from the axis.
    radius: [f64; 2],
}

impl FrameBox {
    const EMPTY: Self = Self {
        lo: [f64::INFINITY; 3],
        hi: [f64::NEG_INFINITY; 3],
        radius: [f64::INFINITY, f64::NEG_INFINITY],
    };

    /// No bound at all.
    const UNBOUNDED: Self = Self {
        lo: [f64::NEG_INFINITY; 3],
        hi: [f64::INFINITY; 3],
        radius: [0.0, f64::INFINITY],
    };

    fn include_radii(&mut self, lo: f64, hi: f64) {
        self.radius[0] = self.radius[0].min(lo);
        self.radius[1] = self.radius[1].max(hi);
    }

    /// Widen boundary bounds to cover a planar face with unit `normal`.
    ///
    /// A planar face's distance from the axis is convex over it, so its
    /// greatest value lies on its boundary; its least need not. Across the
    /// axis, the face's slice at each height is a line of one direction,
    /// offset from the others by `|n·w| / |n × w|` per unit height, so the
    /// whole face projects within `drift`, that offset over the face's
    /// height, of any one of them. The face lies in its outer boundary's
    /// convex hull, and the boundary's projection along that line is
    /// connected, so every point of the face is within `2 · drift` of the
    /// axis distance of some boundary point. A plane parallel to the axis
    /// has no drift and keeps its boundary's bound; one across it has no
    /// least-distance bound at all.
    fn cover_planar_face(&mut self, normal: Vec3, axis: Vec3) {
        let across = normal.cross(axis).length();
        let drift = normal.dot(axis).abs() * (self.hi[2] - self.lo[2]) / across;
        self.radius[0] = if across > 0.0 && drift.is_finite() {
            (self.radius[0] - 2.0 * drift).max(0.0)
        } else {
            0.0
        };
    }

    fn include(&mut self, coordinates: [f64; 3], margin: [f64; 3]) {
        for axis in 0..3 {
            self.lo[axis] = self.lo[axis].min(coordinates[axis] - margin[axis]);
            self.hi[axis] = self.hi[axis].max(coordinates[axis] + margin[axis]);
        }
    }

    fn merge(&mut self, other: Self) {
        for axis in 0..3 {
            self.lo[axis] = self.lo[axis].min(other.lo[axis]);
            self.hi[axis] = self.hi[axis].max(other.hi[axis]);
        }
        self.include_radii(other.radius[0], other.radius[1]);
    }

    fn is_finite(&self) -> bool {
        self.lo
            .iter()
            .chain(self.hi.iter())
            .chain(self.radius.iter())
            .all(|value| value.is_finite())
    }

    /// Whether the box may meet `radius ∈ [radius_lo, radius_hi]`,
    /// `w ∈ [w_lo, w_hi]`, all widened by `linear`.
    fn may_meet_slab(
        &self,
        radius_lo: f64,
        radius_hi: f64,
        w_lo: f64,
        w_hi: f64,
        linear: f64,
    ) -> bool {
        if self.hi[2] < w_lo - linear || self.lo[2] > w_hi + linear {
            return false;
        }
        let gap = |lo: f64, hi: f64| {
            if lo > 0.0 {
                lo
            } else if hi < 0.0 {
                -hi
            } else {
                0.0
            }
        };
        let nearest = gap(self.lo[0], self.hi[0]).hypot(gap(self.lo[1], self.hi[1]));
        let farthest = self.lo[0]
            .abs()
            .max(self.hi[0].abs())
            .hypot(self.lo[1].abs().max(self.hi[1].abs()));
        nearest <= radius_hi + linear
            && farthest >= radius_lo - linear
            && self.radius[0] <= radius_hi + linear
            && self.radius[1] >= radius_lo - linear
    }
}

fn edge_box(
    topo: &Topology,
    frame: &Frame,
    edge_id: EdgeId,
) -> Result<Option<FrameBox>, OffsetError> {
    let edge = topo.edge(edge_id)?;
    let mut bounds = FrameBox::EMPTY;
    match edge.curve() {
        EdgeCurve::Line => {
            let start = frame.coordinates(topo.vertex(edge.start())?.point());
            let end = frame.coordinates(topo.vertex(edge.end())?.point());
            bounds.include(start, [0.0; 3]);
            bounds.include(end, [0.0; 3]);
            // Across the axis the segment projects to a segment: its least
            // distance is the axis's distance from that segment, its greatest
            // an end's.
            let (du, dv) = (end[0] - start[0], end[1] - start[1]);
            let length_squared = du.mul_add(du, dv * dv);
            let nearest = if length_squared > 0.0 {
                let t = (-start[0].mul_add(du, start[1] * dv) / length_squared).clamp(0.0, 1.0);
                t.mul_add(du, start[0]).hypot(t.mul_add(dv, start[1]))
            } else {
                start[0].hypot(start[1])
            };
            bounds.include_radii(nearest, start[0].hypot(start[1]).max(end[0].hypot(end[1])));
        }
        EdgeCurve::Circle(circle) => {
            // The whole circle bounds any arc of it.
            let normal = circle.normal();
            let extent = |direction: Vec3| {
                let along = normal.dot(direction);
                circle.radius() * (1.0 - along * along).max(0.0).sqrt()
            };
            let center = frame.coordinates(circle.center());
            bounds.include(center, [extent(frame.u), extent(frame.v), extent(frame.w)]);
            // Every point of the circle lies within its radius of the centre,
            // and so does its projection across the axis.
            let offset = center[0].hypot(center[1]);
            bounds.include_radii(
                (offset - circle.radius()).max(0.0),
                offset + circle.radius(),
            );
        }
        EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return Ok(None),
    }
    Ok(bounds.is_finite().then_some(bounds))
}

/// Distance between the plane segments `a0 a1` and `b0 b1`.
fn segment_distance(a0: [f64; 2], a1: [f64; 2], b0: [f64; 2], b1: [f64; 2]) -> f64 {
    let turn = |o: [f64; 2], p: [f64; 2], q: [f64; 2]| {
        (p[0] - o[0]).mul_add(q[1] - o[1], -((p[1] - o[1]) * (q[0] - o[0])))
    };
    if turn(a0, a1, b0) * turn(a0, a1, b1) < 0.0 && turn(b0, b1, a0) * turn(b0, b1, a1) < 0.0 {
        return 0.0;
    }
    let to_segment = |point: [f64; 2], from: [f64; 2], to: [f64; 2]| {
        let (du, dv) = (to[0] - from[0], to[1] - from[1]);
        let length_squared = du.mul_add(du, dv * dv);
        let t = if length_squared > 0.0 {
            ((point[0] - from[0]).mul_add(du, (point[1] - from[1]) * dv) / length_squared)
                .clamp(0.0, 1.0)
        } else {
            0.0
        };
        (point[0] - t.mul_add(du, from[0])).hypot(point[1] - t.mul_add(dv, from[1]))
    };
    to_segment(b0, a0, a1)
        .min(to_segment(b1, a0, a1))
        .min(to_segment(a0, b0, b1))
        .min(to_segment(a1, b0, b1))
}

/// Certify that coaxially resizing the outward partial wall `selected` to
/// `replacement` keeps the source adjacency graph and meets no other face.
#[allow(clippy::too_many_lines)]
pub(super) fn validate_clearance<V: std::ops::Deref<Target = [FaceId]>>(
    topo: &Topology,
    selected: FaceId,
    replacement: &CylindricalSurface,
    edge_faces: &BTreeMap<usize, V>,
    tolerance: Tolerance,
) -> Result<(), OffsetError> {
    let face = topo.face(selected)?;
    let FaceSurface::Cylinder(source) = face.surface() else {
        return Err(unsupported(
            selected,
            UnsupportedMoveCause::WallSourceSurface,
            "partial-wall source is not cylindrical",
        ));
    };
    let axis = source.axis().normalize()?;
    let u = source.x_axis().normalize()?;
    let frame = Frame {
        origin: source.origin(),
        u,
        v: axis.cross(u),
        w: axis,
    };
    let radius_lo = source.radius().min(replacement.radius());
    let radius_hi = source.radius().max(replacement.radius());

    // Wall boundary: axial lines and coaxial source-radius circles.
    let mut wall_edges = BTreeSet::new();
    let mut wall_vertices = BTreeSet::new();
    let mut w_lo = f64::INFINITY;
    let mut w_hi = f64::NEG_INFINITY;
    let mut neighbors: BTreeMap<usize, (FaceId, bool, bool)> = BTreeMap::new();
    // The wall vertices on each side support, by the support's face index.
    let mut side_vertices: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    // Each side edge's ends in frame coordinates, with its support.
    let mut sides: Vec<([f64; 3], [f64; 3], FaceId)> = Vec::new();
    for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire_id)?.edges() {
            let edge_id = oriented.edge();
            let edge = topo.edge(edge_id)?;
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            let axial = match edge.curve() {
                EdgeCurve::Line => {
                    if (end - start).cross(axis).length() > tolerance.linear {
                        return Err(unsupported(
                            selected,
                            UnsupportedMoveCause::WallSideCurve,
                            "partial-wall side edges must be axial lines",
                        ));
                    }
                    true
                }
                EdgeCurve::Circle(circle) => {
                    let offset = circle.center() - source.origin();
                    let level = offset.dot(axis);
                    if circle.normal().cross(axis).length() > tolerance.angular
                        || (circle.radius() - source.radius()).abs() > tolerance.linear
                        || (offset - axis * level).length() > tolerance.linear
                    {
                        return Err(unsupported(
                            selected,
                            UnsupportedMoveCause::PartialWallRimAlignment,
                            "partial-wall rims must be coaxial circles on the wall",
                        ));
                    }
                    false
                }
                EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => {
                    return Err(unsupported(
                        selected,
                        UnsupportedMoveCause::WallBoundaryCurve,
                        "partial-wall boundaries must be lines and circles",
                    ));
                }
            };
            for point in [start, end] {
                let w = frame.coordinates(point)[2];
                w_lo = w_lo.min(w);
                w_hi = w_hi.max(w);
            }
            wall_edges.insert(edge_id.index());
            wall_vertices.insert(edge.start().index());
            wall_vertices.insert(edge.end().index());
            let adjacent = edge_faces.get(&edge_id.index()).ok_or_else(|| {
                unsupported(
                    selected,
                    UnsupportedMoveCause::WallEdgeAdjacency,
                    "partial-wall edge has no adjacency",
                )
            })?;
            for &neighbor in adjacent.iter() {
                if neighbor != selected {
                    let entry = neighbors
                        .entry(neighbor.index())
                        .or_insert((neighbor, false, false));
                    if axial {
                        entry.1 = true;
                        sides.push((frame.coordinates(start), frame.coordinates(end), neighbor));
                        side_vertices
                            .entry(neighbor.index())
                            .or_default()
                            .extend([edge.start().index(), edge.end().index()]);
                    } else {
                        entry.2 = true;
                    }
                }
            }
        }
    }
    if !w_lo.is_finite() || !w_hi.is_finite() || w_hi - w_lo <= tolerance.linear {
        return Err(unsupported(
            selected,
            UnsupportedMoveCause::WallAxialSpan,
            "partial-wall has no axial span",
        ));
    }
    if neighbors.is_empty() {
        return Err(unsupported(
            selected,
            UnsupportedMoveCause::WallSupportCount,
            "partial-wall has no supporting faces",
        ));
    }

    // Supports: planes parallel to the axis along the sides, perpendicular
    // planes along the rims. A plane meeting the wall in both ways cannot
    // exist. A side plane off the axis must cut the wall well inside both
    // radii: within the linear tolerance of either the rebuilt seam would be
    // read as tangent and lose its branch.
    let mut slide_normals: BTreeMap<usize, Vec<Vec3>> = BTreeMap::new();
    let mut off_axis_sides: BTreeMap<usize, Vec3> = BTreeMap::new();
    for &(neighbor, along_side, along_rim) in neighbors.values() {
        let FaceSurface::Plane { normal, d } = topo.face(neighbor)?.surface() else {
            return Err(unsupported(
                selected,
                UnsupportedMoveCause::WallSupportSurface,
                "partial-wall supports must be planar",
            ));
        };
        let normal = normal.normalize()?;
        let alignment = normal.dot(axis);
        let axis_offset =
            (normal.dot(source.origin() - remus_math::vec::Point3::new(0.0, 0.0, 0.0)) - d).abs();
        let parallel = alignment.abs() <= tolerance.angular;
        let through_axis = parallel && axis_offset <= tolerance.linear;
        let perpendicular = alignment.abs() >= 1.0 - tolerance.angular;
        if (along_side && !parallel) || (along_rim && !perpendicular) {
            return Err(unsupported(
                selected,
                UnsupportedMoveCause::WallSupportAlignment,
                "partial-wall sides must lie on planes parallel to its axis and rims on planes perpendicular to it",
            ));
        }
        if along_side && !through_axis {
            let margin = 4.0 * tolerance.linear;
            if axis_offset + margin >= source.radius() {
                return Err(unsupported(
                    selected,
                    UnsupportedMoveCause::PartialWallSideTangency,
                    "partial-wall side plane does not cut the wall clear of tangency",
                ));
            }
            if axis_offset + margin >= replacement.radius() {
                return Err(contact(
                    if axis_offset >= replacement.radius() {
                        crate::RefusalKind::Limit
                    } else {
                        crate::RefusalKind::Unproven
                    },
                    Some(neighbor),
                    None,
                    "resized partial wall no longer cuts its side plane",
                ));
            }
            for &vertex in side_vertices.get(&neighbor.index()).into_iter().flatten() {
                slide_normals.entry(vertex).or_default().push(normal);
            }
            off_axis_sides.insert(neighbor.index(), normal);
        }
    }

    // Each side's contact crosses the sweep from the old radius to the new
    // one: radially, or along its plane. Radial strips at different angles
    // never meet, but strips along planes off the axis can cross inside the
    // old wall as it shrinks (two thin attachments at right angles), where
    // no source face or edge stands for the checks below to find. Strips
    // whose heights only touch meet there too (one attachment's top on the
    // other's bottom); only the pieces of one support's own side, stacked
    // along it, may share their ends.
    let mut strips = Vec::with_capacity(sides.len());
    for &(start, end, support) in &sides {
        let from = [start[0], start[1]];
        let to = if let Some(normal) = off_axis_sides.get(&support.index()) {
            let normal = [normal.dot(frame.u), normal.dot(frame.v)];
            let offset = from[0].mul_add(normal[0], from[1] * normal[1]);
            let along = [
                offset.mul_add(-normal[0], from[0]),
                offset.mul_add(-normal[1], from[1]),
            ];
            let slide = along[0].hypot(along[1]);
            let slid = replacement
                .radius()
                .mul_add(replacement.radius(), -(offset * offset))
                .max(0.0)
                .sqrt();
            if slide <= tolerance.linear {
                return Err(unsupported(
                    selected,
                    UnsupportedMoveCause::PartialWallSideTangency,
                    "partial-wall side plane does not cut the wall clear of tangency",
                ));
            }
            [
                offset.mul_add(normal[0], along[0] * slid / slide),
                offset.mul_add(normal[1], along[1] * slid / slide),
            ]
        } else {
            let scale = replacement.radius() / from[0].hypot(from[1]);
            [from[0] * scale, from[1] * scale]
        };
        let off_axis = off_axis_sides.contains_key(&support.index());
        strips.push((
            from,
            to,
            start[2].min(end[2]),
            start[2].max(end[2]),
            off_axis,
            support,
        ));
    }
    for (index, first) in strips.iter().enumerate() {
        for second in &strips[index + 1..] {
            let shared_height = first.3.min(second.3) - first.2.max(second.2);
            if (first.4 || second.4)
                && first.5 != second.5
                && shared_height >= -tolerance.linear
                && segment_distance(first.0, first.1, second.0, second.1) <= tolerance.linear
            {
                return Err(contact(
                    crate::RefusalKind::Unproven,
                    Some(first.5),
                    None,
                    "partial-wall sides off the axis would cross as they slide",
                ));
            }
        }
    }

    let linear = tolerance.linear;
    let slab = |bounds: &FrameBox| bounds.may_meet_slab(radius_lo, radius_hi, w_lo, w_hi, linear);

    // Edges: the wall's own are rebuilt; a radial edge leaving a wall vertex
    // outward guides that vertex; every other edge must clear the slab.
    let mut face_boxes: BTreeMap<usize, (FaceId, FrameBox)> = BTreeMap::new();
    for (&edge_index, faces) in edge_faces {
        if wall_edges.contains(&edge_index) {
            continue;
        }
        let edge_id = topo.edge_id_from_index(edge_index).ok_or_else(|| {
            contact(
                crate::RefusalKind::InvalidInput,
                Some(selected),
                None,
                "source edge is unavailable",
            )
        })?;
        let edge = topo.edge(edge_id)?;
        let start_on_wall = wall_vertices.contains(&edge.start().index());
        let end_on_wall = wall_vertices.contains(&edge.end().index());
        let bounds = edge_box(topo, &frame, edge_id)?;
        for &owner in faces.iter() {
            let entry = face_boxes
                .entry(owner.index())
                .or_insert((owner, FrameBox::EMPTY));
            match bounds {
                Some(bounds) => entry.1.merge(bounds),
                None => entry.1 = FrameBox::UNBOUNDED,
            }
        }
        if start_on_wall || end_on_wall {
            let (anchor_id, far) = if start_on_wall {
                (edge.start(), edge.end())
            } else {
                (edge.end(), edge.start())
            };
            let anchor = topo.vertex(anchor_id)?.point();
            let far = topo.vertex(far)?.point();
            let direction = far - anchor;
            let radial = frame.coordinates(anchor);
            let radial = frame.u * radial[0] + frame.v * radial[1];
            // A vertex on a side off the axis slides along that side's plane;
            // every other wall vertex slides radially.
            let on_slide_line = match slide_normals.get(&anchor_id.index()) {
                Some(normals) => normals.iter().all(|normal| {
                    direction.dot(*normal).abs() <= tolerance.angular * direction.length()
                }),
                None => {
                    direction.cross(radial).length()
                        <= tolerance.angular * direction.length() * radial.length()
                }
            };
            let guides = matches!(edge.curve(), EdgeCurve::Line)
                && !(start_on_wall && end_on_wall)
                && direction.dot(axis).abs() <= linear
                && direction.length() > linear
                && radial.length() > linear
                && on_slide_line
                && direction.dot(radial) > 0.0
                && frame.radius(far) > radius_hi + linear;
            if !guides {
                return Err(contact(
                    crate::RefusalKind::Unproven,
                    faces.first().copied(),
                    Some(edge_id),
                    "partial-wall vertex does not slide along an outward edge that clears the sweep",
                ));
            }
            continue;
        }
        let Some(bounds) = bounds else {
            return Err(contact(
                crate::RefusalKind::Unsupported,
                faces.first().copied(),
                Some(edge_id),
                "partial-wall clearance requires line and circle edges",
            ));
        };
        if slab(&bounds) {
            return Err(contact(
                crate::RefusalKind::Unproven,
                faces.first().copied(),
                Some(edge_id),
                "partial-wall sweep may contact a source edge",
            ));
        }
    }

    // Nonadjacent faces must clear the slab as a whole. A planar face lies in
    // the box of its boundary, so the box also covers its interior; a curved
    // face can bulge past its boundary box and is refused.
    for (&index, &(other, mut bounds)) in &face_boxes {
        if index == selected.index() || neighbors.contains_key(&index) {
            continue;
        }
        let FaceSurface::Plane { normal, .. } = topo.face(other)?.surface() else {
            return Err(contact(
                crate::RefusalKind::Unsupported,
                Some(other),
                None,
                "partial-wall clearance currently requires planar nonadjacent faces",
            ));
        };
        bounds.cover_planar_face(normal.normalize()?, axis);
        if !bounds.is_finite() || slab(&bounds) {
            return Err(contact(
                crate::RefusalKind::Unproven,
                Some(other),
                None,
                "partial-wall sweep may contact a nonadjacent source face",
            ));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
    use super::*;
    use remus_math::{curves::Circle3D, vec::Point3};
    use remus_topology::{edge::Edge, vertex::Vertex};

    fn line(topo: &mut Topology, start: [f64; 3], end: [f64; 3]) -> EdgeId {
        let start = topo.add_vertex(Vertex::new(Point3::new(start[0], start[1], start[2]), 1e-7));
        let end = topo.add_vertex(Vertex::new(Point3::new(end[0], end[1], end[2]), 1e-7));
        topo.add_edge(Edge::new(start, end, EdgeCurve::Line))
    }

    fn circle(topo: &mut Topology, center: [f64; 3], radius: f64) -> EdgeId {
        let center = Point3::new(center[0], center[1], center[2]);
        let circle = Circle3D::new(center, Vec3::new(0.0, 0.0, 1.0), radius).unwrap();
        let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        topo.add_edge(edge)
    }

    /// The frame of an `r` wall about the `z` axis, its seam turned by `turn`.
    fn frame(turn: f64) -> Frame {
        let w = Vec3::new(0.0, 0.0, 1.0);
        let u = Vec3::new(turn.cos(), turn.sin(), 0.0);
        Frame {
            origin: Point3::new(0.0, 0.0, 0.0),
            u,
            v: w.cross(u),
            w,
        }
    }

    fn may_meet(topo: &Topology, edge: EdgeId, turn: f64) -> bool {
        edge_box(topo, &frame(turn), edge)
            .unwrap()
            .unwrap()
            .may_meet_slab(27.0, 31.0, -12.0, 44.0, 1e-7)
    }

    /// A block's back edge 46 from the axis clears an r31 -> r27 sweep
    /// however far the wall's frame is turned. Its box in a frame turned a
    /// third of a turn reaches within 25 of the axis, which alone refused
    /// the resize of the reported boss.
    #[test]
    fn a_far_edge_clears_the_sweep_in_any_turned_frame() {
        let mut topo = Topology::new();
        let back = line(&mut topo, [0.0, 46.0, 22.5], [62.0, 46.0, 22.5]);
        let ring = circle(&mut topo, [0.0, 0.0, 22.5], 20.0);
        let far_ring = circle(&mut topo, [40.0, 30.0, 22.5], 2.0);
        for step in 0..12 {
            let turn = f64::from(step) * std::f64::consts::TAU / 12.0;
            for edge in [back, ring, far_ring] {
                assert!(!may_meet(&topo, edge, turn), "edge {edge:?}, turn {turn}");
            }
        }
        let turned = frame(2.0 * std::f64::consts::PI / 3.0);
        let box_alone = FrameBox {
            radius: FrameBox::UNBOUNDED.radius,
            ..edge_box(&topo, &turned, back).unwrap().unwrap()
        };
        assert!(
            box_alone.may_meet_slab(27.0, 31.0, -12.0, 44.0, 1e-7),
            "the turned box alone reaches the sweep"
        );
    }

    /// Bounds of a planar face, the boxes of its rectangle's four edges
    /// covered for its plane.
    fn rectangle_bounds(corners: [[f64; 3]; 4], normal: Vec3, turn: f64) -> FrameBox {
        let mut topo = Topology::new();
        let mut bounds = FrameBox::EMPTY;
        for index in 0..4 {
            let edge = line(&mut topo, corners[index], corners[(index + 1) % 4]);
            bounds.merge(edge_box(&topo, &frame(turn), edge).unwrap().unwrap());
        }
        bounds.cover_planar_face(normal.normalize().unwrap(), Vec3::new(0.0, 0.0, 1.0));
        bounds
    }

    /// A face tilted off the axis within the angular tolerance but tall
    /// enough to drift across the sweep: its boundary stays 70 from the axis
    /// while its interior passes through `(30, 0, 0)` inside the r27..r31
    /// sweep. Review reproducer; an exactly parallel face 46 out clears.
    #[test]
    fn a_tall_face_tilted_within_tolerance_reaches_the_sweep() {
        let tilt: f64 = 5e-13;
        let height: f64 = 2e14;
        let x = |z: f64| tilt.mul_add(z, 30.0);
        let tilted = [
            [x(-height), -100.0, -height],
            [x(-height), 100.0, -height],
            [x(height), 100.0, height],
            [x(height), -100.0, height],
        ];
        let parallel = [
            [46.0, -100.0, -50.0],
            [46.0, 100.0, -50.0],
            [46.0, 100.0, 50.0],
            [46.0, -100.0, 50.0],
        ];
        for step in 0..12 {
            let turn = f64::from(step) * std::f64::consts::TAU / 12.0;
            let tilted = rectangle_bounds(tilted, Vec3::new(1.0, 0.0, -tilt), turn);
            assert!(
                tilted.may_meet_slab(27.0, 31.0, -12.0, 44.0, 1e-7),
                "turn {turn}"
            );
            let parallel = rectangle_bounds(parallel, Vec3::new(1.0, 0.0, 0.0), turn);
            assert!(
                !parallel.may_meet_slab(27.0, 31.0, -12.0, 44.0, 1e-7),
                "turn {turn}"
            );
        }
    }

    #[test]
    fn segment_distance_reads_crossings_touches_and_gaps() {
        assert!(segment_distance([0.0, 0.0], [2.0, 2.0], [0.0, 2.0], [2.0, 0.0]).abs() < 1e-15);
        assert!(segment_distance([0.0, 0.0], [2.0, 0.0], [1.0, 0.0], [1.0, 3.0]).abs() < 1e-15);
        assert!(
            (segment_distance([0.0, 0.0], [2.0, 0.0], [3.0, 1.0], [3.0, 4.0]) - 2.0_f64.sqrt())
                .abs()
                < 1e-15
        );
        assert!(
            (segment_distance([0.0, 0.0], [2.0, 0.0], [0.5, 1.0], [1.5, 1.0]) - 1.0).abs() < 1e-15
        );
        assert!(segment_distance([0.0, 0.0], [2.0, 0.0], [1.0, 0.0], [3.0, 0.0]).abs() < 1e-15);
    }

    /// Edges that do reach the sweep are still caught in every frame: a
    /// chord whose ends lie outside the outer radius, one ending inside the
    /// inner radius, a coaxial circle inside the band and an off-axis one
    /// crossing it.
    #[test]
    fn an_edge_reaching_the_sweep_is_caught_in_any_frame() {
        let mut topo = Topology::new();
        let chord = line(&mut topo, [-40.0, 29.0, 0.0], [40.0, 29.0, 0.0]);
        let spoke = line(&mut topo, [0.0, 0.0, 0.0], [0.0, -28.0, 0.0]);
        let ring = circle(&mut topo, [0.0, 0.0, 0.0], 29.0);
        let crossing = circle(&mut topo, [30.0, 0.0, 0.0], 3.0);
        for step in 0..12 {
            let turn = f64::from(step) * std::f64::consts::TAU / 12.0;
            for edge in [chord, spoke, ring, crossing] {
                assert!(may_meet(&topo, edge, turn), "edge {edge:?}, turn {turn}");
            }
        }
    }
}
