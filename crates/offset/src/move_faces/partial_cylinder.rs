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
//! side's plane): the moving vertex slides along it. Such an edge is accepted
//! when it runs away from the axis and ends beyond the slab, or when its far
//! end stays put or slides along the same line (a chord of the wall between
//! two vertices on one side plane) and the slid ends keep their order along
//! it, so the edge is only shortened or lengthened.
//!
//! Edges are bounded by conservative frame boxes: lines and whole circles in
//! closed form, ellipses as the whole ellipse, rational edges by their control
//! hull (positive weights only; any other weight refuses as unsupported).
//! Every face not adjacent to the wall must clear the slab as a whole, which
//! also covers a face pierced by the slab with no boundary edge inside it. A
//! planar face is bounded by its boundary. A curved face is bounded by its
//! carrier: a cylinder by its axis segment over its boundary's axial range
//! widened by its radius, a cone by the segment from its apex over that range
//! widened by its largest radius on it, a sphere or torus by the whole
//! carrier, a rational patch by its control hull. Every bound is widened by
//! the face's edge and vertex tolerances. A violation is a typed
//! [`OffsetError::TopologyChange`]; the over-approximation can only refuse a
//! valid edit, never accept a contact.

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

    /// Widen the axis-distance bounds; a NaN bound reads as none (`min` and
    /// `max` would skip it).
    fn include_radii(&mut self, lo: f64, hi: f64) {
        self.radius[0] = if lo.is_nan() {
            0.0
        } else {
            self.radius[0].min(lo)
        };
        self.radius[1] = if hi.is_nan() {
            f64::INFINITY
        } else {
            self.radius[1].max(hi)
        };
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

    /// The bounds of every point within `by` of a point of this box's set.
    fn dilated(mut self, by: f64) -> Self {
        for axis in 0..3 {
            self.lo[axis] -= by;
            self.hi[axis] += by;
        }
        self.radius = [(self.radius[0] - by).max(0.0), self.radius[1] + by];
        self
    }

    /// Widen the box on `axis` to `[lo, hi]`; a NaN end reads as unbounded
    /// (`min` and `max` would skip it), so the box is no longer finite.
    fn widen(&mut self, axis: usize, lo: f64, hi: f64) {
        self.lo[axis] = if lo.is_nan() {
            f64::NEG_INFINITY
        } else {
            self.lo[axis].min(lo)
        };
        self.hi[axis] = if hi.is_nan() {
            f64::INFINITY
        } else {
            self.hi[axis].max(hi)
        };
    }

    fn include(&mut self, coordinates: [f64; 3], margin: [f64; 3]) {
        for axis in 0..3 {
            self.widen(
                axis,
                coordinates[axis] - margin[axis],
                coordinates[axis] + margin[axis],
            );
        }
    }

    fn merge(&mut self, other: Self) {
        for axis in 0..3 {
            self.widen(axis, other.lo[axis], other.hi[axis]);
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

/// Bounds of the segment `start end`.
fn segment_box(
    frame: &Frame,
    start: remus_math::vec::Point3,
    end: remus_math::vec::Point3,
) -> FrameBox {
    let start = frame.coordinates(start);
    let end = frame.coordinates(end);
    let mut bounds = FrameBox::EMPTY;
    bounds.include(start, [0.0; 3]);
    bounds.include(end, [0.0; 3]);
    // Across the axis the segment projects to a segment: its least distance
    // is the axis's distance from that segment, its greatest an end's.
    let (du, dv) = (end[0] - start[0], end[1] - start[1]);
    let length_squared = du.mul_add(du, dv * dv);
    let nearest = if length_squared > 0.0 {
        let t = (-start[0].mul_add(du, start[1] * dv) / length_squared).clamp(0.0, 1.0);
        t.mul_add(du, start[0]).hypot(t.mul_add(dv, start[1]))
    } else {
        start[0].hypot(start[1])
    };
    bounds.include_radii(nearest, start[0].hypot(start[1]).max(end[0].hypot(end[1])));
    bounds
}

/// Bounds of the whole circle about `center` with unit `axes` `[normal, u,
/// v]` and `radius`, which bound any arc of it.
///
/// The circle reaches `radius · |normal × e|` along a unit direction `e`.
/// The cross product is read without the cancellation of
/// `sqrt(1 − (normal · e)²)`, which loses a reach of order `radius · 1e-8`
/// when the normal lies within that of `e`. A rounding term scaled by the
/// radius and the centre's magnitude covers the evaluation. That reach holds
/// only for a circle whose stored normal and parametric axes are unit (a
/// normal normalised from a subnormal vector is not): `None`, no bound,
/// unless each is unit to a few ulps.
fn circle_box(
    frame: &Frame,
    center: remus_math::vec::Point3,
    axes: [Vec3; 3],
    radius: f64,
) -> Option<FrameBox> {
    if !axes
        .iter()
        .all(|axis| (axis.length() - 1.0).abs() <= 8.0 * f64::EPSILON)
        || !radius.is_finite()
    {
        return None;
    }
    let normal = axes[0];
    let length = normal.length();
    let rounding = 16.0
        * f64::EPSILON
        * (radius.abs() + center.x().abs().max(center.y().abs()).max(center.z().abs()));
    let extent = |direction: Vec3| {
        let reach = radius.abs() * normal.cross(direction).length() / length;
        if reach.is_finite() {
            reach.min(radius.abs()) + rounding
        } else {
            radius.abs() + rounding
        }
    };
    let center = frame.coordinates(center);
    let mut bounds = FrameBox::EMPTY;
    bounds.include(center, [extent(frame.u), extent(frame.v), extent(frame.w)]);
    // Every point of the circle lies within its radius of the centre, and so
    // does its projection across the axis.
    let offset = center[0].hypot(center[1]);
    bounds.include_radii((offset - radius).max(0.0), offset + radius);
    Some(bounds)
}

/// The larger of a margin and a stated tolerance, a NaN tolerance reading
/// as unbounded (`max` would skip it), so the box it grows is not finite.
fn widest(margin: f64, tolerance: f64) -> f64 {
    if tolerance.is_nan() {
        f64::INFINITY
    } else {
        margin.max(tolerance)
    }
}

/// Bounds of the control points of a rational curve or surface with
/// positive finite weights, which contain it (the convex hull property).
/// `None` when a weight is not positive and finite.
fn control_hull_box<'a>(
    frame: &Frame,
    points: impl IntoIterator<Item = &'a remus_math::vec::Point3>,
    weights: impl IntoIterator<Item = &'a f64>,
) -> Option<FrameBox> {
    if !weights
        .into_iter()
        .all(|weight| weight.is_finite() && *weight > 0.0)
    {
        return None;
    }
    let mut bounds = FrameBox::EMPTY;
    let mut farthest = f64::NEG_INFINITY;
    let mut across = Vec::new();
    for &point in points {
        let coordinates = frame.coordinates(point);
        if !coordinates.iter().all(|c| c.is_finite()) {
            return None;
        }
        bounds.include(coordinates, [0.0; 3]);
        farthest = farthest.max(coordinates[0].hypot(coordinates[1]));
        across.push([coordinates[0], coordinates[1]]);
    }
    // The distance from the axis is convex, so its greatest value over the
    // hull is a control point's. Across the axis the hull lies in the disc
    // about its points' centroid through the farthest of them, so its least
    // is at least the centroid's distance less that disc's radius.
    let count = across.len() as f64;
    let centroid = across.iter().fold([0.0, 0.0], |sum, point| {
        [sum[0] + point[0] / count, sum[1] + point[1] / count]
    });
    let spread = across.iter().fold(0.0_f64, |most, point| {
        most.max((point[0] - centroid[0]).hypot(point[1] - centroid[1]))
    });
    bounds.include_radii((centroid[0].hypot(centroid[1]) - spread).max(0.0), farthest);
    Some(bounds)
}

fn edge_box(
    topo: &Topology,
    frame: &Frame,
    edge_id: EdgeId,
) -> Result<Option<FrameBox>, OffsetError> {
    let edge = topo.edge(edge_id)?;
    let bounds = match edge.curve() {
        EdgeCurve::Line => segment_box(
            frame,
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
        ),
        EdgeCurve::Circle(circle) => {
            let axes = [circle.normal(), circle.u_axis(), circle.v_axis()];
            let Some(bounds) = circle_box(frame, circle.center(), axes, circle.radius()) else {
                return Ok(None);
            };
            bounds
        }
        EdgeCurve::Ellipse(ellipse) => {
            // The whole ellipse `c + a cos t û + b sin t v̂` bounds any arc of
            // it: along a direction `e` it spans `±hypot(a û·e, b v̂·e)`.
            let (u, v) = (ellipse.u_axis(), ellipse.v_axis());
            let (a, b) = (ellipse.semi_major(), ellipse.semi_minor());
            let extent = |direction: Vec3| (a * u.dot(direction)).hypot(b * v.dot(direction));
            let center = frame.coordinates(ellipse.center());
            let mut bounds = FrameBox::EMPTY;
            bounds.include(center, [extent(frame.u), extent(frame.v), extent(frame.w)]);
            let reach = a.mul_add(u.length(), b * v.length());
            let offset = center[0].hypot(center[1]);
            bounds.include_radii((offset - reach).max(0.0), offset + reach);
            bounds
        }
        EdgeCurve::NurbsCurve(curve) => {
            let Some(bounds) = control_hull_box(frame, curve.control_points(), curve.weights())
            else {
                return Ok(None);
            };
            bounds
        }
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return Ok(None),
    };
    Ok(bounds.is_finite().then_some(bounds))
}

/// A conservative enclosure of the curved face `face_id`, or `None` when
/// none can be read.
///
/// A face lies on its carrier, between the extremes its boundary and the
/// carrier's own critical points give it:
///
/// - A cylinder's axial coordinate has no critical point on the cylinder,
///   so over the face it stays within its boundary's axial range: the face
///   lies within the carrier's radius of the axis segment over that range.
/// - A cone's axial coordinate has none either, except at the apex, so the
///   face lies within that range widened to the apex, and within the
///   greatest radius the cone reaches over it of the axis segment.
/// - A sphere lies within its radius of its centre, a torus within its
///   minor radius of its centre circle, and a rational patch with positive
///   weights in its control hull.
///
/// The boundary is read with the same edge bounds as the edges themselves,
/// in the carrier's frame, and every bound is widened by the loosest
/// tolerance of the face's edges and vertices: a boundary edge lies within
/// its tolerance of the carrier, not on it.
fn curved_face_box(
    topo: &Topology,
    frame: &Frame,
    face_id: FaceId,
    linear: f64,
) -> Result<Option<FrameBox>, OffsetError> {
    let face = topo.face(face_id)?;
    let mut edges = Vec::new();
    let mut margin = linear;
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            margin = widest(
                widest(
                    widest(margin, edge.tolerance().unwrap_or(0.0)),
                    topo.vertex(edge.start())?.tolerance(),
                ),
                topo.vertex(edge.end())?.tolerance(),
            );
            edges.push(oriented.edge());
        }
    }
    // The axial range of the boundary in the frame of a carrier's axis.
    let axial_range = |origin: remus_math::vec::Point3,
                       axis: Vec3,
                       reference: Vec3|
     -> Result<Option<[f64; 2]>, OffsetError> {
        let w = axis.normalize()?;
        let u = (reference - w * reference.dot(w)).normalize()?;
        let carrier = Frame {
            origin,
            u,
            v: w.cross(u),
            w,
        };
        let mut range = [f64::INFINITY, f64::NEG_INFINITY];
        for &edge in &edges {
            let Some(bounds) = edge_box(topo, &carrier, edge)? else {
                return Ok(None);
            };
            range = [range[0].min(bounds.lo[2]), range[1].max(bounds.hi[2])];
        }
        Ok((range[0].is_finite() && range[1].is_finite()).then_some(range))
    };
    let (bounds, reach) = match face.surface() {
        FaceSurface::Plane { .. } => return Ok(None),
        FaceSurface::Cylinder(cylinder) => {
            let axis = cylinder.axis().normalize()?;
            let Some([lo, hi]) = axial_range(cylinder.origin(), axis, cylinder.x_axis())? else {
                return Ok(None);
            };
            (
                segment_box(
                    frame,
                    cylinder.origin() + axis * lo,
                    cylinder.origin() + axis * hi,
                ),
                cylinder.radius(),
            )
        }
        FaceSurface::Cone(cone) => {
            let axis = cone.axis().normalize()?;
            let Some([lo, hi]) = axial_range(cone.apex(), axis, cone.x_axis())? else {
                return Ok(None);
            };
            let (lo, hi) = (lo.min(0.0), hi.max(0.0));
            // A point at axial height `h` from the apex lies `|h| / tan a`
            // from the axis.
            let spread = lo.abs().max(hi.abs()) / cone.half_angle().tan();
            (
                segment_box(frame, cone.apex() + axis * lo, cone.apex() + axis * hi),
                spread,
            )
        }
        FaceSurface::Sphere(sphere) => (
            segment_box(frame, sphere.center(), sphere.center()),
            sphere.radius(),
        ),
        FaceSurface::Torus(torus) => {
            let axes = [torus.z_axis(), torus.x_axis(), torus.y_axis()];
            let Some(bounds) = circle_box(frame, torus.center(), axes, torus.major_radius()) else {
                return Ok(None);
            };
            (bounds, torus.minor_radius())
        }
        FaceSurface::Nurbs(surface) => {
            let Some(bounds) = control_hull_box(
                frame,
                surface.control_points().iter().flatten(),
                surface.weights().iter().flatten(),
            ) else {
                return Ok(None);
            };
            (bounds, 0.0)
        }
    };
    // Rounding: the coordinates read here are within a few ulps of their
    // magnitude, which the relative term covers many times over.
    let magnitude = bounds
        .lo
        .iter()
        .chain(bounds.hi.iter())
        .fold(reach, |most, value| most.max(value.abs()));
    let bounds = bounds.dilated(reach + margin + magnitude * 1e-12);
    Ok(bounds.is_finite().then_some(bounds))
}

/// A conservative world-axis box enclosing face `face_id`, or `None` when
/// no bound can be read.
///
/// A curved face is bounded by its carrier as `curved_face_box` reads it,
/// a planar face by its boundary edges (it lies in its outer boundary's
/// convex hull), each edge bounded in closed form or by its control hull.
/// Every bound is widened by the face's edge and vertex tolerances, by
/// `linear`, and by a relative rounding term. No bound is read for a
/// hyperbola or parabola edge, a weight that is not positive and finite, or
/// a non-finite value.
///
/// # Errors
///
/// Returns [`OffsetError`] when a topology lookup fails.
pub fn conservative_face_box(
    topo: &Topology,
    face_id: FaceId,
    linear: f64,
) -> Result<Option<remus_math::aabb::Aabb3>, OffsetError> {
    let world = Frame {
        origin: remus_math::vec::Point3::new(0.0, 0.0, 0.0),
        u: Vec3::new(1.0, 0.0, 0.0),
        v: Vec3::new(0.0, 1.0, 0.0),
        w: Vec3::new(0.0, 0.0, 1.0),
    };
    let face = topo.face(face_id)?;
    let bounds = if matches!(face.surface(), FaceSurface::Plane { .. }) {
        let mut bounds = FrameBox::EMPTY;
        let mut margin = linear;
        for oriented in topo.wire(face.outer_wire())?.edges() {
            let edge = topo.edge(oriented.edge())?;
            margin = widest(
                widest(
                    widest(margin, edge.tolerance().unwrap_or(0.0)),
                    topo.vertex(edge.start())?.tolerance(),
                ),
                topo.vertex(edge.end())?.tolerance(),
            );
            let Some(edge_bounds) = edge_box(topo, &world, oriented.edge())? else {
                return Ok(None);
            };
            bounds.merge(edge_bounds);
        }
        let magnitude = bounds
            .lo
            .iter()
            .chain(bounds.hi.iter())
            .fold(0.0_f64, |most, value| most.max(value.abs()));
        bounds.dilated(margin + magnitude * 1e-12)
    } else {
        let Some(bounds) = curved_face_box(topo, &world, face_id, linear)? else {
            return Ok(None);
        };
        bounds
    };
    let corner = |c: [f64; 3]| remus_math::vec::Point3::new(c[0], c[1], c[2]);
    Ok(bounds.is_finite().then(|| remus_math::aabb::Aabb3 {
        min: corner(bounds.lo),
        max: corner(bounds.hi),
    }))
}

/// Where a wall vertex at `from` (across the axis) on a side plane off the
/// axis with unit `normal` slides to on a wall of `radius`: along the plane,
/// perpendicular to the axis, on the same side of the plane's nearest point
/// to the axis. `None` when the vertex stands within `linear` of that point.
fn off_axis_slide(
    frame: &Frame,
    from: [f64; 2],
    normal: Vec3,
    radius: f64,
    linear: f64,
) -> Option<[f64; 2]> {
    let normal = [normal.dot(frame.u), normal.dot(frame.v)];
    let offset = from[0].mul_add(normal[0], from[1] * normal[1]);
    let along = [
        offset.mul_add(-normal[0], from[0]),
        offset.mul_add(-normal[1], from[1]),
    ];
    let slide = along[0].hypot(along[1]);
    let slid = radius.mul_add(radius, -(offset * offset)).max(0.0).sqrt();
    if slide <= linear {
        return None;
    }
    Some([
        offset.mul_add(normal[0], along[0] * slid / slide),
        offset.mul_add(normal[1], along[1] * slid / slide),
    ])
}

/// Where a wall vertex at `from` (across the axis) slides on a wall of
/// `radius`: along its side plane off the axis when `normals` names one
/// (every plane it names must be that one), radially otherwise. `None` when
/// it cannot slide (it stands on the axis, on two different side planes, or
/// at a side plane's nearest point to the axis).
fn slid_vertex(
    from: [f64; 2],
    normals: Option<&[Vec3]>,
    frame: &Frame,
    radius: f64,
    linear: f64,
) -> Option<[f64; 2]> {
    if let Some([normal, others @ ..]) = normals {
        if others
            .iter()
            .any(|other| other.cross(*normal).length() > linear)
        {
            return None;
        }
        return off_axis_slide(frame, from, *normal, radius, linear);
    }
    let reach = from[0].hypot(from[1]);
    (reach > linear).then(|| [from[0] * radius / reach, from[1] * radius / reach])
}

/// Whether a straight edge from `anchor` to `far` (across the axis), whose
/// ends move to `anchor_to` and `far_to` along the edge's own line, keeps
/// its direction and more than four times `linear` of its length: its
/// moving end neither reaches nor passes the other. The motion of each end
/// is monotone along the line, so its ends meet only if their order flips.
fn keeps_its_run(
    anchor: [f64; 2],
    far: [f64; 2],
    anchor_to: [f64; 2],
    far_to: [f64; 2],
    linear: f64,
) -> bool {
    let run = [far[0] - anchor[0], far[1] - anchor[1]];
    let length = run[0].hypot(run[1]);
    if length <= linear {
        return false;
    }
    let along = (far_to[0] - anchor_to[0]).mul_add(run[0], (far_to[1] - anchor_to[1]) * run[1]);
    along / length > 4.0 * linear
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
                    crate::error::SIDE_PLANE_LOST_REASON,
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
            off_axis_slide(
                &frame,
                from,
                *normal,
                replacement.radius(),
                tolerance.linear,
            )
            .ok_or_else(|| {
                unsupported(
                    selected,
                    UnsupportedMoveCause::PartialWallSideTangency,
                    "partial-wall side plane does not cut the wall clear of tangency",
                )
            })?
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
            let (anchor_id, far_id) = if start_on_wall {
                (edge.start(), edge.end())
            } else {
                (edge.end(), edge.start())
            };
            let anchor = topo.vertex(anchor_id)?.point();
            let far = topo.vertex(far_id)?.point();
            let direction = far - anchor;
            let radial_of = |point: remus_math::vec::Point3| {
                let coordinates = frame.coordinates(point);
                frame.u * coordinates[0] + frame.v * coordinates[1]
            };
            let radial = radial_of(anchor);
            // A vertex on a side off the axis slides along that side's plane;
            // every other wall vertex slides radially.
            let on_slide_line = |vertex: usize, radial: Vec3| match slide_normals.get(&vertex) {
                Some(normals) => normals.iter().all(|normal| {
                    direction.dot(*normal).abs() <= tolerance.angular * direction.length()
                }),
                None => {
                    direction.cross(radial).length()
                        <= tolerance.angular * direction.length() * radial.length()
                }
            };
            let straight = matches!(edge.curve(), EdgeCurve::Line)
                && direction.dot(axis).abs() <= linear
                && direction.length() > linear
                && radial.length() > linear
                && on_slide_line(anchor_id.index(), radial);
            let guides = straight
                && !(start_on_wall && end_on_wall)
                && direction.dot(radial) > 0.0
                && frame.radius(far) > radius_hi + linear;
            // Otherwise the edge may still run along the line its wall
            // vertices slide on, so that the resize only shortens or
            // lengthens it there: a chord of the wall between two vertices on
            // one side plane (a boss cap's edge against a block side), or an
            // edge from a wall vertex to a vertex that stays.
            let both = start_on_wall && end_on_wall;
            let across = |point: remus_math::vec::Point3| {
                let [u, v, _] = frame.coordinates(point);
                [u, v]
            };
            let slid = |vertex: remus_topology::vertex::VertexId, point| {
                slid_vertex(
                    across(point),
                    slide_normals.get(&vertex.index()).map(Vec::as_slice),
                    &frame,
                    replacement.radius(),
                    linear,
                )
            };
            let slides_along = !guides
                && straight
                && (!both || {
                    let radial = radial_of(far);
                    radial.length() > linear && on_slide_line(far_id.index(), radial)
                })
                && match (
                    slid(anchor_id, anchor),
                    if both {
                        slid(far_id, far)
                    } else {
                        Some(across(far))
                    },
                ) {
                    (Some(anchor_to), Some(far_to)) => {
                        keeps_its_run(across(anchor), across(far), anchor_to, far_to, linear)
                    }
                    _ => false,
                };
            if !(guides || slides_along) {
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
    // face can bulge past its boundary box, so it is bounded by its carrier
    // (`curved_face_box`), or refused when its carrier cannot be read.
    for (&index, &(other, mut bounds)) in &face_boxes {
        if index == selected.index() || neighbors.contains_key(&index) {
            continue;
        }
        if let FaceSurface::Plane { normal, .. } = topo.face(other)?.surface() {
            bounds.cover_planar_face(normal.normalize()?, axis);
        } else {
            // A curved face can bulge past its boundary's box: it is bounded
            // by its carrier instead.
            let Some(enclosure) = curved_face_box(topo, &frame, other, linear)? else {
                return Err(contact(
                    crate::RefusalKind::Unsupported,
                    Some(other),
                    None,
                    "partial-wall clearance currently requires planar nonadjacent faces",
                ));
            };
            bounds = enclosure;
        }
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
    use remus_math::{
        curves::Circle3D,
        nurbs::curve::NurbsCurve,
        surfaces::{ConicalSurface, CylindricalSurface},
        vec::Point3,
    };
    use remus_topology::{
        edge::Edge,
        face::Face,
        vertex::Vertex,
        wire::{OrientedEdge, Wire},
    };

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

    /// The sweep every test below reads: radii 27 to 31 about the `z` axis,
    /// heights -12 to 44.
    fn meets_sweep(bounds: &FrameBox) -> bool {
        bounds.may_meet_slab(27.0, 31.0, -12.0, 44.0, 1e-7)
    }

    /// A rounded edge's band: the quarter of the tube of `radius` about the
    /// line `y = offset`, `z = 0` over `x ∈ [-5, 5]` that faces away from
    /// the `z` axis, bounded by two rulings and two quarter arcs.
    fn rounded_band(topo: &mut Topology, offset: f64, radius: f64) -> FaceId {
        let axis = Vec3::new(1.0, 0.0, 0.0);
        let carrier = CylindricalSurface::with_ref_dir(
            Point3::new(-5.0, offset, 0.0),
            axis,
            radius,
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let at = |x: f64, angle: f64| {
            Point3::new(x, angle.cos().mul_add(radius, offset), angle.sin() * radius)
        };
        let quarter = std::f64::consts::FRAC_PI_4;
        let corners = [
            at(-5.0, -quarter),
            at(5.0, -quarter),
            at(5.0, quarter),
            at(-5.0, quarter),
        ];
        let vertices: Vec<_> = corners
            .iter()
            .map(|&point| topo.add_vertex(Vertex::new(point, 1e-7)))
            .collect();
        let arc = |topo: &mut Topology, x: f64, from: usize, to: usize| {
            let circle = Circle3D::new(Point3::new(x, offset, 0.0), axis, radius).unwrap();
            topo.add_edge(Edge::new(
                vertices[from],
                vertices[to],
                EdgeCurve::Circle(circle),
            ))
        };
        let edges = vec![
            OrientedEdge::new(
                topo.add_edge(Edge::new(vertices[0], vertices[1], EdgeCurve::Line)),
                true,
            ),
            OrientedEdge::new(arc(topo, 5.0, 1, 2), true),
            OrientedEdge::new(
                topo.add_edge(Edge::new(vertices[2], vertices[3], EdgeCurve::Line)),
                true,
            ),
            OrientedEdge::new(arc(topo, -5.0, 3, 0), true),
        ];
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(Face::new(wire, vec![], FaceSurface::Cylinder(carrier)))
    }

    /// A rounded edge's band is bounded by its whole carrier tube over its
    /// rulings' run: a band whose tube stands 1e-3 clear of the sweep is
    /// cleared in every turned frame, and one whose tube comes within the
    /// tolerance of it is not, though in both its band faces away.
    #[test]
    fn a_rounded_band_is_cleared_only_with_its_tube_clear_of_the_sweep() {
        for (gap, meets) in [(1e-3, false), (5e-8, true), (-1e-3, true)] {
            let mut topo = Topology::new();
            let band = rounded_band(&mut topo, 31.0 + 2.0 + gap, 2.0);
            for step in 0..12 {
                let turn = f64::from(step) * std::f64::consts::TAU / 12.0;
                let bounds = curved_face_box(&topo, &frame(turn), band, 1e-7)
                    .unwrap()
                    .unwrap();
                assert_eq!(meets_sweep(&bounds), meets, "gap {gap}, turn {turn}");
            }
        }
    }

    /// The enclosure holds every point of the band (a check beside the
    /// proof, never the proof).
    #[test]
    fn a_rounded_band_lies_in_its_enclosure() {
        let mut topo = Topology::new();
        let (offset, radius) = (40.0, 2.0);
        let band = rounded_band(&mut topo, offset, radius);
        for step in 0..12 {
            let turned = frame(f64::from(step) * std::f64::consts::TAU / 12.0);
            let bounds = curved_face_box(&topo, &turned, band, 1e-7)
                .unwrap()
                .unwrap();
            for i in 0..=20 {
                for j in 0..=20 {
                    let x = f64::from(i).mul_add(0.5, -5.0);
                    let angle = f64::from(j).mul_add(
                        std::f64::consts::FRAC_PI_2 / 20.0,
                        -std::f64::consts::FRAC_PI_4,
                    );
                    let point =
                        Point3::new(x, angle.cos().mul_add(radius, offset), angle.sin() * radius);
                    let c = turned.coordinates(point);
                    let reach = c[0].hypot(c[1]);
                    assert!((0..3).all(|k| bounds.lo[k] <= c[k] && c[k] <= bounds.hi[k]));
                    assert!(bounds.radius[0] <= reach && reach <= bounds.radius[1]);
                }
            }
        }
    }

    /// A pointed cone face bounded by one rim far above the sweep holds its
    /// apex, which stands inside it: the enclosure reaches down to the apex,
    /// where the rim's box alone would clear the sweep.
    #[test]
    fn a_pointed_cone_face_is_bounded_down_to_its_apex() {
        let mut topo = Topology::new();
        let apex = Point3::new(29.0, 0.0, 40.0);
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let half_angle: f64 = 0.3;
        let cone = ConicalSurface::new(apex, axis, half_angle).unwrap();
        let rim = circle(&mut topo, [29.0, 0.0, 50.0], 10.0 * half_angle.tan());
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap());
        let cap = topo.add_face(Face::new(wire, vec![], FaceSurface::Cone(cone)));
        assert!(!may_meet(&topo, rim, 0.0), "the rim alone clears the sweep");
        let bounds = curved_face_box(&topo, &frame(0.0), cap, 1e-7)
            .unwrap()
            .unwrap();
        assert!(meets_sweep(&bounds));
        assert!(bounds.lo[2] <= 40.0 && bounds.radius[0] <= 29.0);
    }

    /// A planar disk of radius 1024 whose normal leans 2⁻²⁷ off the `x`
    /// axis reaches `1024 · 2⁻²⁷ ≈ 7.63e-6` along it. Read as
    /// `sqrt(1 − (n · x)²)` the reach cancels to zero and the face's box
    /// spans only its margin; the cross product keeps it.
    #[test]
    fn a_disk_nearly_normal_to_an_axis_still_reaches_along_it() {
        let lean = 2.0_f64.powi(-27);
        let normal = Vec3::new(1.0, lean, 0.0).normalize().unwrap();
        let mut topo = Topology::new();
        let rim = Circle3D::new(Point3::new(0.0, 0.0, 0.0), normal, 1024.0).unwrap();
        let vertex = topo.add_vertex(Vertex::new(rim.evaluate(0.0), 1e-7));
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(rim));
        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let edge = topo.add_edge(edge);
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
        let disk = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane { normal, d: 0.0 },
        ));
        let bounds = conservative_face_box(&topo, disk, 1e-7).unwrap().unwrap();
        let reach = 1024.0 * lean;
        assert!(reach > 7.6e-6);
        assert!(
            bounds.max.x() >= reach && bounds.min.x() <= -reach,
            "x span [{}, {}] misses the disk's reach {reach}",
            bounds.min.x(),
            bounds.max.x()
        );
        assert!(bounds.max.y() >= 1023.9 && bounds.max.z() >= 1023.9);
    }

    /// Review of #2173 round 3, finding 2: a unit circle made with the
    /// subnormal-scaled normal `(0, 0, 2.6e-162)` keeps a normal and axes
    /// about 1.17 long, so its rim reaches 1.17 from the centre where a
    /// unit-axis reading boxes it to 1. The box declines (or, if read,
    /// holds every rim point).
    #[test]
    fn a_circle_with_non_unit_axes_is_not_boxed_as_unit() {
        let rim = Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 2.6e-162),
            1.0,
        )
        .unwrap();
        let farthest = (0..64)
            .map(|k| {
                let p = rim.evaluate(f64::from(k) * std::f64::consts::TAU / 64.0);
                p.x().abs().max(p.y().abs())
            })
            .fold(0.0_f64, f64::max);
        assert!(farthest > 1.1, "the fixture's rim reaches {farthest}");
        let mut topo = Topology::new();
        let vertex = topo.add_vertex(Vertex::new(rim.evaluate(0.0), 1e-7));
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(rim.clone()));
        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let edge = topo.add_edge(edge);
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
        let disk = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        if let Some(bounds) = conservative_face_box(&topo, disk, 1e-7).unwrap() {
            for k in 0..64 {
                let p = rim.evaluate(f64::from(k) * std::f64::consts::TAU / 64.0);
                assert!(
                    (0..3).all(|i| {
                        let (c, lo, hi) = (
                            [p.x(), p.y(), p.z()][i],
                            [bounds.min.x(), bounds.min.y(), bounds.min.z()][i],
                            [bounds.max.x(), bounds.max.y(), bounds.max.z()][i],
                        );
                        lo <= c && c <= hi
                    }),
                    "rim point {p:?} lies outside the box {bounds:?}"
                );
            }
        }
    }

    /// A rational edge is bounded by its control hull: a span whose ends
    /// stand outside the sweep but whose hull dips to its outer radius meets
    /// it in every turned frame; the same span lifted 1e-3 clear of it does
    /// not, and one lifted by less than the tolerance still does.
    #[test]
    fn a_rational_edge_is_bounded_by_its_control_hull() {
        for (lift, meets) in [(0.0, true), (5e-8, true), (1e-3, false)] {
            let mut topo = Topology::new();
            let (left, right) = (Point3::new(-3.0, 40.0, 0.0), Point3::new(3.0, 40.0, 0.0));
            let curve = NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![left, Point3::new(0.0, 31.0 + lift, 0.0), right],
                vec![1.0, 0.5, 1.0],
            )
            .unwrap();
            let start = topo.add_vertex(Vertex::new(left, 1e-7));
            let end = topo.add_vertex(Vertex::new(right, 1e-7));
            let edge = topo.add_edge(Edge::new(start, end, EdgeCurve::NurbsCurve(curve)));
            for step in 0..12 {
                let turn = f64::from(step) * std::f64::consts::TAU / 12.0;
                assert_eq!(
                    may_meet(&topo, edge, turn),
                    meets,
                    "lift {lift}, turn {turn}"
                );
            }
        }
    }

    /// An edge along the line its wall vertices slide on keeps its run
    /// while its ends keep their order more than four tolerances apart.
    #[test]
    fn an_edge_keeps_its_run_only_while_its_ends_keep_their_order() {
        let linear = 1e-7;
        // A chord shortened from both ends, and lengthened.
        assert!(keeps_its_run(
            [-5.0, 1.0],
            [5.0, 1.0],
            [-3.0, 1.0],
            [3.0, 1.0],
            linear
        ));
        assert!(keeps_its_run(
            [-5.0, 1.0],
            [5.0, 1.0],
            [-7.0, 1.0],
            [7.0, 1.0],
            linear
        ));
        // A moving end that stops short of a fixed end, reaches it, passes it.
        assert!(keeps_its_run(
            [5.0, 0.0],
            [9.0, 0.0],
            [8.0, 0.0],
            [9.0, 0.0],
            linear
        ));
        assert!(!keeps_its_run(
            [5.0, 0.0],
            [9.0, 0.0],
            [9.0, 0.0],
            [9.0, 0.0],
            linear
        ));
        assert!(!keeps_its_run(
            [5.0, 0.0],
            [9.0, 0.0],
            [9.5, 0.0],
            [9.0, 0.0],
            linear
        ));
        // Within four tolerances of meeting.
        assert!(!keeps_its_run(
            [5.0, 0.0],
            [9.0, 0.0],
            [9.0 - 3e-7, 0.0],
            [9.0, 0.0],
            linear
        ));
        // Two sliding ends that cross.
        assert!(!keeps_its_run(
            [-5.0, 1.0],
            [5.0, 1.0],
            [1.0, 1.0],
            [-1.0, 1.0],
            linear
        ));
    }

    /// A wall vertex on a side off the axis slides along that side, one on
    /// two different sides cannot slide, and one on the axis cannot either.
    #[test]
    fn a_wall_vertex_slides_along_its_one_side() {
        let turned = frame(0.0);
        let side = Vec3::new(0.0, 1.0, 0.0);
        // The side `y = 3` cut by the r5 wall at (4, 3), slid to r10.
        let to = slid_vertex([4.0, 3.0], Some(&[side]), &turned, 10.0, 1e-7).unwrap();
        assert!((to[0] - 91.0_f64.sqrt()).abs() < 1e-12 && (to[1] - 3.0).abs() < 1e-12);
        let radial = slid_vertex([3.0, 4.0], None, &turned, 10.0, 1e-7).unwrap();
        assert!((radial[0] - 6.0).abs() < 1e-12 && (radial[1] - 8.0).abs() < 1e-12);
        let other = Vec3::new(1.0, 0.0, 0.0);
        assert!(slid_vertex([4.0, 3.0], Some(&[side, other]), &turned, 10.0, 1e-7).is_none());
        assert!(slid_vertex([0.0, 0.0], None, &turned, 10.0, 1e-7).is_none());
    }
}
