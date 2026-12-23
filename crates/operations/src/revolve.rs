// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Revolution of a planar profile around an axis to create solids of revolution.
//!
//! Revolve rotates a planar face around an arbitrary axis to produce cylinders,
//! cones, torus-like shapes, and other bodies of revolution. The swept side
//! surfaces are represented as rational NURBS (degree-2 in the circular
//! direction), which exactly represent circular arcs. A curved profile edge
//! sweeps its own curve, never the chord between its ends.

use std::f64::consts::{FRAC_PI_2, PI};

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use crate::dot_normal_point;

mod meridian;
mod polar;

/// Minimum radial distance threshold for non-degenerate arcs.
const MIN_RADIAL_LEN: f64 = 1e-12;

/// A partial-revolve profile boundary is treated as planar when its deviation
/// from the best-fit plane is below this fraction of the boundary's size.
const PLANARITY_REL_TOL: f64 = 1e-6;
/// Linear classification threshold for analytic revolution bands, in mm.
const ANALYTIC_BAND_TOL_MM: f64 = 1e-9;
/// Dimensionless dot-product threshold for axis-in-plane checks.
const AXIS_IN_PLANE_DOT_TOL: f64 = 1e-9;
/// Scale-relative threshold for rejecting zero-area profile polygons.
const DEGENERATE_PROFILE_AREA_REL_TOL: f64 = 1e-9;

/// Reject cap wires whose trimmed curve geometry leaves the proposed plane.
///
/// Checking vertices alone is insufficient: a spline or conic can have both
/// endpoints on a plane while bowing away from it. Sampling every trimmed edge
/// also covers inner wires, which become holes in both partial-revolve caps.
fn validate_cap_wires_planar(
    topo: &Topology,
    wire_ids: impl IntoIterator<Item = remus_topology::wire::WireId>,
    plane_point: Point3,
    normal: Vec3,
    tolerance: f64,
) -> Result<(), crate::OperationsError> {
    const CURVE_INTERVALS: usize = 32;

    for wire_id in wire_ids {
        for oriented in topo.wire(wire_id)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            let (t0, t1) =
                crate::authoritative_edge_domain(edge, "revolve cap-planarity validation")?;
            for index in 0..=CURVE_INTERVALS {
                #[allow(clippy::cast_precision_loss)]
                let fraction = index as f64 / CURVE_INTERVALS as f64;
                let point =
                    edge.curve()
                        .evaluate_with_endpoints(t0 + (t1 - t0) * fraction, start, end);
                if (point - plane_point).dot(normal).abs() > tolerance {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: "partial revolve cap boundary is not planar".into(),
                    });
                }
            }
        }
    }
    Ok(())
}

/// Rotate a point around an axis (origin + unit direction) by angle θ.
///
/// Uses Rodrigues' rotation formula:
///   P' = P·cos θ + (k × P)·sin θ + k·(k · P)·(1 − cos θ)
/// where P is the vector from origin to point, k is the unit axis.
fn rotate_point(point: Point3, origin: Point3, axis: Vec3, angle: f64) -> Point3 {
    let v = point - origin;
    let cos_a = angle.cos();
    let sin_a = angle.sin();
    let k_dot_v = axis.dot(v);
    let k_cross_v = axis.cross(v);
    let rotated = v * cos_a + k_cross_v * sin_a + axis * (k_dot_v * (1.0 - cos_a));
    origin + rotated
}

/// Rotate a direction vector around an axis by angle θ (no translation).
fn rotate_vec(dir: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let cos_a = angle.cos();
    let sin_a = angle.sin();
    let k_dot_v = axis.dot(dir);
    let k_cross_v = axis.cross(dir);
    dir * cos_a + k_cross_v * sin_a + axis * (k_dot_v * (1.0 - cos_a))
}

/// Add a generated circular edge only when its stored branch agrees with its
/// two vertices and an independently constructed interior point.
fn add_certified_circle_edge(
    topo: &mut Topology,
    start: VertexId,
    end: VertexId,
    circle: remus_math::curves::Circle3D,
    range: (f64, f64),
    midpoint_oracle: Point3,
    label: &str,
) -> Result<remus_topology::edge::EdgeId, crate::OperationsError> {
    let start_vertex = topo.vertex(start)?;
    let end_vertex = topo.vertex(end)?;
    let start_point = start_vertex.point();
    let end_point = end_vertex.point();
    let start_tolerance = start_vertex.tolerance();
    let end_tolerance = end_vertex.tolerance();
    for (vertex_label, tolerance) in [
        ("start vertex", start_tolerance),
        ("end vertex", end_tolerance),
    ] {
        if !tolerance.is_finite() || tolerance.is_sign_negative() {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!("{label} has invalid {vertex_label} tolerance {tolerance}"),
            });
        }
    }
    let tolerance = start_tolerance
        .max(end_tolerance)
        .max(Tolerance::new().linear);
    if !range.0.is_finite()
        || !range.1.is_finite()
        || range.0.partial_cmp(&range.1) == Some(std::cmp::Ordering::Equal)
    {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "{label} has invalid parameter span [{}, {}]",
                range.0, range.1
            ),
        });
    }
    for (oracle_label, parameter, expected) in [
        ("start", range.0, start_point),
        ("interior", f64::midpoint(range.0, range.1), midpoint_oracle),
        ("end", range.1, end_point),
    ] {
        let residual = (circle.evaluate(parameter) - expected).length();
        if !residual.is_finite() || residual > tolerance {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!(
                    "{label} {oracle_label} misses its exact oracle by {residual} mm \
                     (tolerance {tolerance} mm)"
                ),
            });
        }
    }

    let mut edge = Edge::with_tolerance(start, end, EdgeCurve::Circle(circle), Some(tolerance));
    edge.set_trim(Some(range));
    edge.strict_domain()
        .map_err(|error| crate::OperationsError::InvalidInput {
            reason: format!("{label} has no authoritative parameter domain: {error}"),
        })?;
    Ok(topo.add_edge(edge))
}

fn add_certified_full_circle_edge(
    topo: &mut Topology,
    seam: VertexId,
    circle: remus_math::curves::Circle3D,
    label: &str,
) -> Result<remus_topology::edge::EdgeId, crate::OperationsError> {
    let seam_point = topo.vertex(seam)?.point();
    let start = circle.project(seam_point);
    let antipode = circle.center() - (seam_point - circle.center());
    add_certified_circle_edge(
        topo,
        seam,
        seam,
        circle,
        (start, start + std::f64::consts::TAU),
        antipode,
        label,
    )
}

fn add_certified_sweep_arc_edge(
    topo: &mut Topology,
    start: VertexId,
    end: VertexId,
    curve: NurbsCurve,
    midpoint_oracle: Point3,
) -> Result<remus_topology::edge::EdgeId, crate::OperationsError> {
    let start_vertex = topo.vertex(start)?;
    let end_vertex = topo.vertex(end)?;
    let start_point = start_vertex.point();
    let end_point = end_vertex.point();
    for (label, tolerance) in [
        ("start vertex", start_vertex.tolerance()),
        ("end vertex", end_vertex.tolerance()),
    ] {
        if !tolerance.is_finite() || tolerance.is_sign_negative() {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!(
                    "segmented revolve sweep arc has invalid {label} tolerance {tolerance}"
                ),
            });
        }
    }
    let tolerance = start_vertex
        .tolerance()
        .max(end_vertex.tolerance())
        .max(Tolerance::new().linear);
    let range = curve.domain();
    if !range.0.is_finite()
        || !range.1.is_finite()
        || range.0.partial_cmp(&range.1) != Some(std::cmp::Ordering::Less)
    {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "segmented revolve sweep arc has invalid NURBS domain [{}, {}]",
                range.0, range.1
            ),
        });
    }
    for (label, parameter, expected) in [
        ("start", range.0, start_point),
        ("interior", f64::midpoint(range.0, range.1), midpoint_oracle),
        ("end", range.1, end_point),
    ] {
        let residual = (curve.evaluate(parameter) - expected).length();
        if !residual.is_finite() || residual > tolerance {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!(
                    "segmented revolve sweep arc {label} misses its exact oracle by {residual} mm \
                     (tolerance {tolerance} mm)"
                ),
            });
        }
    }

    let mut edge = Edge::with_tolerance(start, end, EdgeCurve::NurbsCurve(curve), Some(tolerance));
    edge.set_trim(Some(range));
    edge.strict_domain()
        .map_err(|error| crate::OperationsError::InvalidInput {
            reason: format!(
                "segmented revolve sweep arc has no authoritative parameter domain: {error}"
            ),
        })?;
    Ok(topo.add_edge(edge))
}

/// Compute the number of arc segments needed and the angle per segment.
///
/// Each segment spans at most π/2 (90°). Returns `(num_segments, segment_angle)`.
fn arc_segmentation(total_angle: f64) -> (usize, f64) {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let num_segs = ((total_angle / FRAC_PI_2).ceil() as usize).max(1);
    #[allow(clippy::cast_precision_loss)]
    let seg_angle = total_angle / (num_segs as f64);
    (num_segs, seg_angle)
}

/// Compute the middle NURBS control point for a circular arc segment.
///
/// For a degree-2 rational Bézier arc with half-angle `half` and weight
/// `cos(half)`, the middle control point sits at distance `r / cos(half)`
/// from the axis, along the half-angle radial direction. If the point lies
/// on the axis (zero radius), the degenerate midpoint is returned as-is.
fn arc_mid_control_point(
    start: Point3,
    origin: Point3,
    axis: Vec3,
    half: f64,
    w_mid: f64,
) -> Point3 {
    let mid_on_arc = rotate_point(start, origin, axis, half);
    let r_vec = mid_on_arc - origin;
    let proj = axis * axis.dot(r_vec);
    let radial = r_vec - proj;
    if radial.length() > MIN_RADIAL_LEN {
        origin + proj + radial * (1.0 / w_mid)
    } else {
        mid_on_arc
    }
}

/// Create a degree-2 rational NURBS curve representing a circular arc.
///
/// Control points: `[start, mid, end]` with weights `[1, cos(θ/2), 1]`.
fn make_arc_curve(
    start: Point3,
    end: Point3,
    origin: Point3,
    axis: Vec3,
    angle: f64,
) -> Result<NurbsCurve, remus_math::MathError> {
    let half = angle / 2.0;
    let w_mid = half.cos();
    let mid_ctrl = arc_mid_control_point(start, origin, axis, half, w_mid);

    NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![start, mid_ctrl, end],
        vec![1.0, w_mid, 1.0],
    )
}

/// Build a NURBS surface of revolution for one profile edge and one arc segment.
///
/// - u-direction: profile edge (degree 1, 2 control points)
/// - v-direction: circular arc (degree 2, 3 control points)
///
/// The result is a 2×3 tensor-product surface.
fn make_revolution_surface(
    p0_start: Point3,
    p0_end: Point3,
    p1_start: Point3,
    p1_end: Point3,
    origin: Point3,
    axis: Vec3,
    seg_angle: f64,
) -> Result<NurbsSurface, remus_math::MathError> {
    let half = seg_angle / 2.0;
    let w_mid = half.cos();

    let mid0 = arc_mid_control_point(p0_start, origin, axis, half, w_mid);
    let mid1 = arc_mid_control_point(p1_start, origin, axis, half, w_mid);

    NurbsSurface::new(
        1,                                  // degree_u (profile — linear)
        2,                                  // degree_v (arc — quadratic rational)
        vec![0.0, 0.0, 1.0, 1.0],           // knots_u
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], // knots_v
        vec![vec![p0_start, mid0, p0_end], vec![p1_start, mid1, p1_end]],
        vec![vec![1.0, w_mid, 1.0], vec![1.0, w_mid, 1.0]],
    )
}

/// The largest coordinate magnitude of `points`: the scale of their
/// rounding when placed.
fn largest_coordinate(points: &[Point3]) -> f64 {
    points
        .iter()
        .flat_map(|p| p.0)
        .fold(0.0_f64, |m, x| m.max(x.abs()))
}

/// How a meridian from a pole reads as a spherical cap about an axis.
/// Ordered from best to worst, so a cap reads as its worst residual.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum CapReading {
    /// Every residual within the rounding of placing its points, and
    /// within the band tolerance: the cap sweeps its sphere.
    Certified,
    /// Every residual within that rounding, but some past the band
    /// tolerance: the coordinates are too large to tell a cap rounded
    /// off its axis from an arc beside it.
    Unresolved,
    /// A residual past the rounding, or an arc out of the axis's plane:
    /// no cap.
    Off,
}

/// Read one residual against `rounding`, capped at the band tolerance.
fn placed_residual(residual: f64, rounding: f64) -> CapReading {
    if residual <= rounding.min(ANALYTIC_BAND_TOL_MM) {
        CapReading::Certified
    } else if residual <= rounding {
        CapReading::Unresolved
    } else {
        CapReading::Off
    }
}

/// Read a circular meridian with exactly one end (`sp` or `ep`) on the
/// axis as a spherical cap, or `None` for any other arc.
///
/// A sketch placed in a rotated or translated frame rounds the centre
/// and pole off the axis by a few units in the last place of their
/// coordinates. The centre's distance from the line is measured without
/// cancellation against `16ε` of its and the axis origin's coordinates;
/// the pole, the centre's radial offset and the pole's height against
/// `64ε` of the largest coordinate involved (or of the radius). Each is
/// certified only within the band tolerance as well, so the sphere built
/// departs from the swept arc by at most that, whatever the placement. A
/// centre offset the coordinates resolve but within its allowance (up to
/// sixteen units in their last place) still reads as rounding. Past the
/// band tolerance and within the rounding the arc is unresolved.
fn polar_cap_reading(
    c: &remus_math::curves::Circle3D,
    sp: Point3,
    ep: Point3,
    axis_origin: Point3,
    axis: Vec3,
    direction: Vec3,
    lin: f64,
) -> Option<CapReading> {
    let (r0, z0) = radial_axial(sp, axis_origin, axis);
    let (r1, z1) = radial_axial(ep, axis_origin, axis);
    let (pole, rp, zp) = match (r0 < lin, r1 < lin) {
        (true, false) => (sp, r0, z0),
        (false, true) => (ep, r1, z1),
        _ => return None,
    };
    let center = c.center();
    let radius = c.radius();
    let bound = (64.0 * f64::EPSILON * radius).min(ANALYTIC_BAND_TOL_MM);
    let frame = frame_reading(c, axis);
    if frame == CapReading::Off {
        return Some(CapReading::Off);
    }
    let (major, z) = radial_axial(center, axis_origin, axis);
    let rounding =
        bound.max(64.0 * f64::EPSILON * largest_coordinate(&[center, pole, axis_origin]));
    let centred =
        if remus_math::analytic_intersection::certified_on_axis(center, axis_origin, direction) {
            CapReading::Certified
        } else {
            placed_residual(
                polar::axis_distance(center, axis_origin, direction),
                16.0 * f64::EPSILON * largest_coordinate(&[center, axis_origin]),
            )
        };
    Some(
        [major, rp, ((zp - z).abs() - radius).abs()]
            .into_iter()
            .map(|residual| placed_residual(residual, rounding))
            .fold(centred.max(frame), CapReading::max),
    )
}

/// Check the length, orthogonality and tilt of a meridian's frame.
/// A cap can have a pole exactly on the axis even if the other frame
/// direction is stretched. Charge each residual at the circle radius.
fn frame_reading(circle: &remus_math::curves::Circle3D, axis: Vec3) -> CapReading {
    let radius = circle.radius();
    let (u, v) = (circle.u_axis(), circle.v_axis());
    let normal = u.cross(v);
    [
        u.length_squared() - 1.0,
        v.length_squared() - 1.0,
        u.dot(v),
        normal.dot(axis),
    ]
    .into_iter()
    .map(|w| placed_residual(w.abs() * radius, 64.0 * f64::EPSILON * radius))
    .fold(CapReading::Certified, CapReading::max)
}

/// Whether a wire of `face` holds a meridian the segmented fallback would
/// sweep as its chord: an arc that reads as a spherical cap, certified or
/// unresolved, or a spherical band or half turn, certified
/// ([`sphere_meridian`]) or unresolved ([`sphere_meridian_reading`]).
fn holds_sphere_meridian(
    topo: &Topology,
    face: FaceId,
    axis_origin: Point3,
    direction: Vec3,
) -> Result<bool, crate::OperationsError> {
    let axis = direction.normalize()?;
    let lin = Tolerance::new().linear;
    let face_data = topo.face(face)?;
    for wire in
        std::iter::once(face_data.outer_wire()).chain(face_data.inner_wires().iter().copied())
    {
        for oe in topo.wire(wire)?.edges() {
            let edge = topo.edge(oe.edge())?;
            if let EdgeCurve::Circle(c) = edge.curve() {
                let sp = topo.vertex(edge.start())?.point();
                let ep = topo.vertex(edge.end())?.point();
                if matches!(
                    polar_cap_reading(c, sp, ep, axis_origin, axis, direction, lin),
                    Some(CapReading::Certified | CapReading::Unresolved)
                ) || torus_meridian(topo, edge, true, axis_origin, axis, direction)
                    .is_some_and(|arc| arc.sphere.is_some())
                    || sphere_meridian_reading(edge, c, axis_origin, axis, direction)
                        == Some(CapReading::Unresolved)
                {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Whether the outline of a planar profile has a corner on the axis while the
/// profile lies on one side of it, so a partial sweep has material on one
/// side of that corner only. A corner stays put through the sweep only where
/// its copies would lie within the tolerance of it, so one farther out than
/// half the tolerance that still counts as on the axis answers no, as does a
/// hole that reaches the axis.
fn meets_axis_on_one_side(
    topo: &Topology,
    face: FaceId,
    outline: &[Point3],
    normal: Vec3,
    axis_origin: Point3,
    axis: Vec3,
) -> Result<bool, crate::OperationsError> {
    let lin = Tolerance::new().linear;
    let across = axis.cross(normal);
    let sides = outline.iter().map(|p| across.dot(*p - axis_origin));
    let (low, high) = sides.fold((0.0_f64, 0.0_f64), |(low, high), side| {
        (low.min(side), high.max(side))
    });
    if normal.dot(axis).abs() > AXIS_IN_PLANE_DOT_TOL || (low < -lin && high > lin) {
        return Ok(false);
    }
    let data = topo.face(face)?;
    let mut meets = false;
    for (index, wire) in std::iter::once(data.outer_wire())
        .chain(data.inner_wires().iter().copied())
        .enumerate()
    {
        let uses = topo.wire(wire)?.edges();
        let corners = uses.iter().map(|oe| -> Result<_, crate::OperationsError> {
            Ok(topo
                .vertex(oe.oriented_start(topo.edge(oe.edge())?))?
                .point())
        });
        for corner in corners {
            let (radius, _) = radial_axial(corner?, axis_origin, axis);
            if radius < lin {
                if index > 0 || radius > lin / 2.0 {
                    return Ok(false);
                }
                meets = true;
            }
        }
    }
    Ok(meets)
}

/// The point of the axis everything about it is read from: `origin` itself
/// near the profile, and otherwise a point beside the profile, as a remote
/// one sets the rounding of every distance from the axis and the threshold of
/// the profile's area.
///
/// The centre of a profile arc on the axis is such a point: exactly on it, or
/// of a sphere's meridian certified against `origin` as given, whose rounding
/// that certificate allows for ([`sphere_meridian_reading`]). Any other is
/// `origin` stepped along the given direction, rounded once in each
/// coordinate; a sphere's meridian unresolved against `origin` and not
/// certified there keeps `origin`, and so its refusal.
fn axis_origin_at_profile(
    topo: &Topology,
    face: FaceId,
    origin: Point3,
    direction: Vec3,
) -> Result<Point3, crate::OperationsError> {
    let axis = direction.normalize()?;
    let data = topo.face(face)?;
    let mut points = Vec::new();
    let mut arcs = Vec::new();
    for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
        for oe in topo.wire(wire)?.edges() {
            let edge = topo.edge(oe.edge())?;
            points.push(topo.vertex(edge.start())?.point());
            if let EdgeCurve::Circle(circle) = edge.curve() {
                points.push(circle.center());
                arcs.push((edge, circle));
            }
        }
    }
    let Some(&at) = points.first() else {
        return Ok(origin);
    };
    let run = (at - origin).dot(direction) / direction.length_squared();
    let stepped = Point3::new(
        direction.x().mul_add(run, origin.x()),
        direction.y().mul_add(run, origin.y()),
        direction.z().mul_add(run, origin.z()),
    );
    let reach = points
        .iter()
        .map(|&p| (p - stepped).length())
        .fold(0.0, f64::max);
    if (stepped - origin).length() <= 16.0 * reach {
        return Ok(origin);
    }
    let mut center = None;
    for (edge, circle) in arcs {
        let c = circle.center();
        let reading = |at| sphere_meridian_reading(edge, circle, at, axis, direction);
        let given = reading(origin);
        if given == Some(CapReading::Unresolved) && reading(stepped) != Some(CapReading::Certified)
        {
            return Ok(origin);
        }
        if center.is_none()
            && (given == Some(CapReading::Certified)
                || remus_math::analytic_intersection::certified_on_axis(c, origin, direction))
        {
            center = Some(c);
        }
    }
    Ok(center.unwrap_or(stepped))
}

/// The refusal to sweep a spherical meridian's chord.
fn sphere_meridian_refusal() -> crate::OperationsError {
    crate::OperationsError::Unsupported {
        operation: "revolve",
        reason: "cannot preserve the spherical cap meridian".into(),
    }
}

/// Decompose a point into `(radial_distance, axial_coordinate)` relative to the
/// revolution axis (a line through `axis_origin` with unit direction `axis`).
fn radial_axial(p: Point3, axis_origin: Point3, axis: Vec3) -> (f64, f64) {
    let v = p - axis_origin;
    let z = v.dot(axis);
    ((v - axis * z).length(), z)
}

/// A trimmed circle in a plane containing the sweep axis, clear of that
/// axis. Its rotated copies are the exact meridians of a ring torus, or of a
/// spindle torus when the circle reaches the axis but the arc stays on its
/// centre's side, or, with `sphere` set to the sphere's centre, of that
/// sphere ([`sphere_meridian`]). An arc that ends beside its vertex on the axis
/// is none of these: a torus round it would not close there.
struct TorusMeridian<'a> {
    circle: &'a remus_math::curves::Circle3D,
    range: (f64, f64),
    reverse_band: bool,
    sphere: Option<Point3>,
}

fn torus_meridian<'a>(
    topo: &Topology,
    edge: &'a Edge,
    forward: bool,
    origin: Point3,
    axis: Vec3,
    direction: Vec3,
) -> Option<TorusMeridian<'a>> {
    let EdgeCurve::Circle(circle) = edge.curve() else {
        return None;
    };
    let offset = circle.center() - origin;
    let radial = offset - axis * offset.dot(axis);
    let normal = circle.u_axis().cross(circle.v_axis());
    if radial.length() <= circle.radius() + ANALYTIC_BAND_TOL_MM {
        let sphere = sphere_meridian_reading(edge, circle, origin, axis, direction);
        if !matches!(sphere, None | Some(CapReading::Off)) {
            return sphere_meridian(edge, circle, forward, origin, axis, direction);
        }
        if !meridian::on_centre_side(circle, edge.strict_domain().ok()?, radial) {
            return None;
        }
    }
    if normal.dot(axis).abs() > AXIS_IN_PLANE_DOT_TOL
        || normal.dot(radial).abs() > ANALYTIC_BAND_TOL_MM
        || meridian::leaves_its_pole(topo, edge, circle, origin, axis)?
    {
        return None;
    }
    let (a, b) = edge.strict_domain().ok()?;
    let (start, end) = if forward { (a, b) } else { (b, a) };
    // The band walks profile then sweep, opposite the torus's (sweep,
    // tube) order when the profile runs in increasing tube angle. Read the
    // arc sense directly: for a semicircle its chord midpoint is on the
    // tube's centreline, and for a longer arc it selects the wrong side.
    let increasing = normal.dot(radial.cross(axis)) > 0.0;
    Some(TorusMeridian {
        circle,
        range: (start, end),
        reverse_band: increasing == (end > start),
        sphere: None,
    })
}

/// A trimmed circle centred on the sweep axis, in a plane holding it, whose
/// arc stays on one side of the axis: from a pole to a latitude (a cap,
/// read as [`polar_cap_reading`] certifies it), between two latitudes on
/// one side (a band), or a half turn from pole to pole. Bands and half
/// turns demand exact centre incidence, as the full-turn band does. Its
/// rotated copies are meridians of the sphere centred at the centre's foot
/// on the axis.
fn sphere_meridian<'a>(
    edge: &Edge,
    circle: &'a remus_math::curves::Circle3D,
    forward: bool,
    origin: Point3,
    axis: Vec3,
    direction: Vec3,
) -> Option<TorusMeridian<'a>> {
    if sphere_meridian_reading(edge, circle, origin, axis, direction) != Some(CapReading::Certified)
    {
        return None;
    }
    let lin = Tolerance::new().linear;
    let (a, b) = edge.strict_domain().ok()?;
    let normal = circle.u_axis().cross(circle.v_axis());
    let foot = |x: Point3| origin + axis * (x - origin).dot(axis);
    // The radial direction of the arc's half-plane, read at its middle,
    // stands for the torus's centre offset in the band's orientation.
    let middle = circle.evaluate(f64::midpoint(a, b));
    let radial = middle - foot(middle);
    if radial.length() < lin {
        return None;
    }
    let (start, end) = if forward { (a, b) } else { (b, a) };
    let increasing = normal.dot(radial.cross(axis)) > 0.0;
    Some(TorusMeridian {
        circle,
        range: (start, end),
        reverse_band: increasing == (end > start),
        sphere: Some(foot(circle.center())),
    })
}

/// How an arc of `circle` reads as a [`sphere_meridian`], or `None` when
/// it is no cap, band or half turn, or its frame is not orthonormal with
/// the axis in its plane to within the rounding of a unit frame.
///
/// A cap reads as [`polar_cap_reading`]. A band or half turn is certified
/// only by exact centre incidence. Without it, a centre within the
/// rounding of placing it (`16ε` of its and the axis origin's coordinates,
/// as a cap's centre is read) is unresolved: no sphere is swept, and the
/// segmented fallback must not sweep the arc's chord either. So is an arc
/// whose frame departs from orthonormal, or from holding the axis, by
/// more than the band tolerance but within `64 ε` of the radius: a large
/// sphere placed in a rotated frame.
fn sphere_meridian_reading(
    edge: &Edge,
    circle: &remus_math::curves::Circle3D,
    origin: Point3,
    axis: Vec3,
    direction: Vec3,
) -> Option<CapReading> {
    let lin = Tolerance::new().linear;
    let radius = circle.radius();
    let bound = (64.0 * f64::EPSILON * radius).min(ANALYTIC_BAND_TOL_MM);
    let frame = frame_reading(circle, axis);
    if frame == CapReading::Off {
        return None;
    }
    let (a, b) = edge.strict_domain().ok()?;
    let span = (b - a).abs();
    let (p, q) = (circle.evaluate(a), circle.evaluate(b));
    let (rp, zp) = radial_axial(p, origin, axis);
    let (rq, zq) = radial_axial(q, origin, axis);
    let foot = |x: Point3| origin + axis * (x - origin).dot(axis);
    let center = circle.center();
    let centred = || {
        if radial_axial(center, origin, axis).0 <= bound
            && remus_math::analytic_intersection::certified_on_axis(center, origin, direction)
        {
            return CapReading::Certified;
        }
        match placed_residual(
            polar::axis_distance(center, origin, direction),
            16.0 * f64::EPSILON * largest_coordinate(&[center, origin]),
        ) {
            CapReading::Off => CapReading::Off,
            CapReading::Certified | CapReading::Unresolved => CapReading::Unresolved,
        }
    };
    let reading = match (rp < lin, rq < lin) {
        (true, true) => ((span - PI).abs() * radius <= 2.0 * lin).then(centred),
        (false, false) => {
            (span < PI && (p - foot(p)).dot(q - foot(q)) > 0.0 && (zq - zp).abs() > lin)
                .then(centred)
        }
        _ if span < PI => polar_cap_reading(circle, p, q, origin, axis, direction, lin),
        _ => None,
    };
    reading.map(|r| r.max(frame))
}

/// Build the surface for one revolution band.
///
/// Returns the **exact** analytic surface of revolution so the band integrates
/// exactly instead of inscribing the swept arc as a NURBS band (~2% / ~0.04%
/// deficit, gh #968):
/// - axis-parallel line edge → `Cylinder`
/// - oblique line edge → `Cone` (the line, extended, meets the axis at the apex)
/// - perpendicular line edge → `Plane` (a flat annular disk normal to the axis)
/// - circular-arc edge clearing the axis → `Torus` band
///
/// The returned `reversed` flag orients the analytic surface to agree with the
/// correctly-wound NURBS band normal, but for a cone whose edge starts on the
/// axis: with [`AxisCorners::PerRing`] its side is read off the axis itself, as
/// it always was, and can be the wrong one. The right side reverses the wire,
/// and no reversed wire lists the wall's corners in the order saved references
/// were made with.
///
/// Every other curved edge sweeps its own patch ([`meridian::Piece`]) and is
/// not read here; degenerate on-axis bands keep the NURBS band. The analytic
/// full-turn path handles spherical meridians before this segmented fallback.
#[allow(clippy::too_many_arguments)]
fn revolution_band_surface(
    profile_curve: &EdgeCurve,
    meridian: Option<TorusMeridian<'_>>,
    p0_start: Point3,
    p0_end: Point3,
    p1_start: Point3,
    p1_end: Point3,
    axis_origin: Point3,
    axis: Vec3,
    seg_angle: f64,
    axis_corners: AxisCorners,
) -> Result<(FaceSurface, bool), remus_math::MathError> {
    let nurbs = make_revolution_surface(
        p0_start,
        p0_end,
        p1_start,
        p1_end,
        axis_origin,
        axis,
        seg_angle,
    )?;

    // A circular-arc profile edge sweeps an exact torus band. (`p0_start` and
    // `p1_start` are the arc's endpoints on this segment's ring.)
    if let Some((center, radius)) = profile_arc_center_radius(profile_curve, p0_start, p1_start) {
        if let Some(result) =
            revolution_torus_band(center, radius, axis_origin, axis, &nurbs, meridian)?
        {
            return Ok(result);
        }
        return Ok((FaceSurface::Nurbs(nurbs), false));
    }

    if !matches!(profile_curve, EdgeCurve::Line) {
        return Ok((FaceSurface::Nurbs(nurbs), false));
    }

    let tol = ANALYTIC_BAND_TOL_MM;
    // The profile edge runs `p0_start → p1_start` (vertex i to vertex i+1 on the
    // SAME segment ring); `p0_start → p0_end` is the swept-arc direction. Decompose
    // both edge endpoints into (radial, axial) coordinates about the axis.
    let (r0, z0) = radial_axial(p0_start, axis_origin, axis);
    let (r1, z1) = radial_axial(p1_start, axis_origin, axis);
    let dr = r1 - r0;
    let dz = z1 - z0;
    let edge_dir = p1_start - p0_start;
    let transverse = edge_dir - axis * edge_dir.dot(axis);
    let radial0 = p0_start - (axis_origin + axis * z0);
    let radial1 = p1_start - (axis_origin + axis * z1);
    let same_meridian = radial0.length() < tol
        || radial1.length() < tol
        || radial0.cross(radial1).length() <= tol * radial0.length().max(radial1.length());

    // A profile edge on the axis (both endpoints at r ≈ 0) sweeps a degenerate
    // zero-area band; keep the NURBS form (and avoid evaluating its degenerate
    // normal below).
    if r0 < tol && r1 < tol {
        return Ok((FaceSurface::Nurbs(nurbs), false));
    }

    // Orientation reference: match the analytic surface's winding to the NURBS
    // band normal (its du×dv, pointing into the swept material), so every face
    // of the result winds consistently. The volume integrator takes the absolute
    // value of the total, so consistency — not outward-vs-inward per se — matters.
    let band_normal = nurbs.normal(0.5, 0.5)?;

    // The radial-outward direction at the band's mid-arc. Both the cylinder and
    // cone faces have a natural radially-outward normal, so they are reversed
    // exactly when this outward direction opposes the consistent band normal.
    // An edge that starts on the axis has no outward direction there: its other
    // end gives it, where the caller lets the wall change.
    let rim = if r0 < tol && axis_corners == AxisCorners::Shared {
        p1_start
    } else {
        p0_start
    };
    let mid = rotate_point(rim, axis_origin, axis, seg_angle / 2.0);
    let mid_radial = mid - (axis_origin + axis * (mid - axis_origin).dot(axis));
    let natural_outward = mid_radial.normalize().unwrap_or(axis);
    let outward_reversed = natural_outward.dot(band_normal) < 0.0;

    // Axis-parallel edge (Δr ≈ 0, radius > 0) → cylinder wall.
    if dr.abs() < tol {
        if transverse.length() > tol {
            return Ok((FaceSurface::Nurbs(nurbs), false));
        }
        let surface = remus_math::surfaces::CylindricalSurface::new(axis_origin, axis, r0)?;
        return Ok((FaceSurface::Cylinder(surface), outward_reversed));
    }

    // Perpendicular edge (Δz ≈ 0) → flat annular disk normal to the axis. The
    // analytic volume path integrates a circular-arc-bounded planar cap exactly
    // (`planar_cap_signed_volume`), so the disc no longer suffers the chorded-
    // boundary under-count that previously kept these caps NURBS.
    if dz.abs() < tol {
        if !same_meridian {
            return Ok((FaceSurface::Nurbs(nurbs), false));
        }
        let plane_d = dot_normal_point(axis, p0_start);
        // Stored normal is `+axis`; reverse when the consistent band normal
        // points along `−axis`.
        return Ok((
            FaceSurface::Plane {
                normal: axis,
                d: plane_d,
            },
            band_normal.dot(axis) < 0.0,
        ));
    }

    // Oblique edge (both Δr and Δz non-negligible) → cone. The line, extended to
    // r = 0, meets the axis at the apex; the half-angle is the angle from the
    // radial plane to the generator (matching `make_cone`).
    let half_angle = dz.abs().atan2(dr.abs());
    if !same_meridian || half_angle <= tol || half_angle >= FRAC_PI_2 - tol {
        // Numerically parallel/perpendicular despite the guards above — keep the
        // exact NURBS band rather than build an invalid cone.
        return Ok((FaceSurface::Nurbs(nurbs), false));
    }
    let apex = revolution_cone_apex(axis_origin, axis, r0, z0, dr, dz);
    // The cone axis points apex → widening end (radius grows from the apex). Pick
    // the axial direction from the apex toward the larger-radius endpoint.
    let wide_z = if r1 >= r0 { z1 } else { z0 };
    let apex_z = axis.dot(apex - axis_origin);
    let cone_axis = if wide_z >= apex_z { axis } else { -axis };
    let surface = remus_math::surfaces::ConicalSurface::new(apex, cone_axis, half_angle)?;
    Ok((FaceSurface::Cone(surface), outward_reversed))
}

/// Axial position (along the revolution axis) where the profile line, extended,
/// crosses the axis (r = 0) — the cone apex. Built from one endpoint and the
/// (Δr, Δz) slope so it is exact for the infinite line through the edge.
fn revolution_cone_apex(
    axis_origin: Point3,
    axis: Vec3,
    r_ref: f64,
    z_ref: f64,
    dr: f64,
    dz: f64,
) -> Point3 {
    // Parametrize the line in (r, z): at r = 0, the axial coordinate is
    // z_apex = z_ref - r_ref * (dz / dr). Place the apex on the axis at z_apex.
    let z_apex = z_ref - r_ref * (dz / dr);
    axis_origin + axis * z_apex
}

/// Recognise a profile edge as a circular arc, returning its `(center, radius)`.
///
/// A `Circle` edge reports them directly; a rational-quadratic `NurbsCurve`
/// (how circles are often constructed) is run through curve recognition. Returns
/// `None` for lines, ellipses, and unrecognised splines. `p_start`/`p_end` are
/// the arc endpoints, used only as the recognition tolerance scale.
fn profile_arc_center_radius(
    curve: &EdgeCurve,
    p_start: Point3,
    p_end: Point3,
) -> Option<(Point3, f64)> {
    match curve {
        EdgeCurve::Circle(c) => Some((c.center(), c.radius())),
        EdgeCurve::NurbsCurve(nc) => {
            let scale = (p_end - p_start).length().max(1.0);
            let tol = Tolerance::new().linear * 100.0 * scale;
            match remus_geometry::convert::recognize_curve(nc, tol) {
                remus_geometry::convert::RecognizedCurve::Circle { center, radius, .. } => {
                    Some((center, radius))
                }
                _ => None,
            }
        }
        // Not circular arcs: a revolved hyperbola or parabola sweeps a
        // surface of revolution, not a torus band, so the caller keeps its
        // NURBS band rather than being handed a wrong analytic surface.
        EdgeCurve::Line
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => None,
    }
}

/// Build the `Torus` band swept by a circular-arc profile edge with the given
/// `(center, radius)` about the revolution axis.
///
/// The torus center is the arc centre projected onto the axis; the major radius
/// is the arc centre's perpendicular distance to the axis; the minor radius is
/// the arc radius. Returns `Ok(None)` (caller keeps the NURBS band) when the arc
/// does not clear the axis (`major ≤ minor`, a spindle/degenerate torus that
/// would self-intersect) or the arc centre lies on the axis (a sphere band).
fn revolution_torus_band(
    arc_center: Point3,
    arc_radius: f64,
    axis_origin: Point3,
    axis: Vec3,
    nurbs: &NurbsSurface,
    meridian: Option<TorusMeridian<'_>>,
) -> Result<Option<(FaceSurface, bool)>, remus_math::MathError> {
    if let Some(arc) = &meridian
        && let Some(center) = arc.sphere
    {
        // A meridian of a sphere centred on the axis sweeps that sphere.
        let surface = remus_math::surfaces::SphericalSurface::with_axis(center, arc_radius, axis)?;
        return Ok(Some((FaceSurface::Sphere(surface), arc.reverse_band)));
    }
    let tol = ANALYTIC_BAND_TOL_MM;
    // Decompose the arc centre into its axial position and radial offset.
    let to_center = arc_center - axis_origin;
    let axial = axis * to_center.dot(axis);
    let radial = to_center - axial;
    let major = radial.length();
    // Centre on the axis → sphere band (a different surface type); a spindle /
    // horn torus (major ≤ minor) self-intersects. Only an arc read as a
    // meridian is known to stay clear of where it does.
    if major <= arc_radius + tol && meridian.is_none() {
        return Ok(None);
    }
    let torus_center = axis_origin + axial;
    let surface =
        remus_math::surfaces::ToroidalSurface::with_axis(torus_center, major, arc_radius, axis)?;
    if let Some(arc) = meridian {
        return Ok(Some((FaceSurface::Torus(surface), arc.reverse_band)));
    }
    // Match the band's winding to the NURBS band normal (consistent winding
    // across all faces; the volume integrator uses the absolute total). Compare
    // the toroidal surface's natural normal to the NURBS one at the SAME 3D
    // point — the band centre, projected onto the torus for its (u, v).
    let band_center = remus_math::traits::ParametricSurface::evaluate(nurbs, 0.5, 0.5);
    let band_normal = nurbs.normal(0.5, 0.5)?;
    let (tu, tv) = surface.project_point(band_center);
    let outward = surface.normal(tu, tv);
    Ok(Some((
        FaceSurface::Torus(surface),
        outward.dot(band_normal) < 0.0,
    )))
}

/// Index of the next ring for a given segment, wrapping to 0 for the last
/// segment of a full revolution.
const fn next_ring_index(seg: usize, num_segs: usize, is_full: bool) -> usize {
    if is_full && seg == num_segs - 1 {
        0
    } else {
        seg + 1
    }
}

/// Data produced by revolving a single wire (outer or inner).
struct WireRevolveData {
    ring_verts: Vec<Vec<VertexId>>,
    /// The arc each vertex sweeps per segment; none where a point on the
    /// axis stays one vertex.
    arc_edges: Vec<Vec<Option<remus_topology::edge::EdgeId>>>,
    ring_edges: Vec<Vec<remus_topology::edge::EdgeId>>,
    /// Whether profile edge `i` lies on the axis and stays one edge on
    /// every ring, used as stored.
    on_axis: Vec<bool>,
    input_oriented: Vec<OrientedEdge>,
    /// The meridian piece edge `i` was cut to, where it sweeps patches.
    pieces: Vec<Option<meridian::Piece>>,
    n: usize,
}

impl WireRevolveData {
    /// Whether edge `i` of ring `ring` is stored the way its wire runs. The
    /// profile's own edges, one along the axis among them, and the pieces of
    /// curved meridians keep their stored direction.
    fn runs_forward(&self, ring: usize, i: usize) -> bool {
        let kept = ring == 0 || self.on_axis[i] || self.pieces[i].is_some();
        !kept || self.input_oriented[i].is_forward()
    }

    /// The edges of ring `ring`, in the wire's order and direction.
    fn ring(&self, ring: usize) -> Vec<OrientedEdge> {
        self.ring_edges[ring]
            .iter()
            .enumerate()
            .map(|(i, &edge)| OrientedEdge::new(edge, self.runs_forward(ring, i)))
            .collect()
    }
}

/// Fast exact path for revolving a single circular profile a full turn: the
/// result is a torus, built as one analytic [`FaceSurface::Torus`] face.
///
/// The general revolve splits the circle into line chords and revolves each
/// into a NURBS band, which inscribes the circle and undershoots the analytic
/// volume by ~2% (gh #968). A `Torus` face is integrated exactly.
///
/// One profile edge classified for the analytic full-revolution fast path.
enum RevEdge {
    /// Axis-parallel line at radius `r`, axial span `[z0, z1]` → cylinder wall.
    Cylinder { r: f64 },
    /// Oblique line → cone wall. `apex` on the axis, `half_angle` from `make_cone`.
    Cone { apex: Point3, half_angle: f64 },
    /// Perpendicular line → flat disc/annulus cap (normal ±axis).
    Plane,
    /// Meridian from a pole to a latitude. The only boundary is the rim.
    PolarCap { center: Point3, radius: f64 },
    /// Meridian between two non-polar latitudes, entirely on one side of the axis.
    SphereBand { center: Point3, radius: f64 },
    /// Circular arc clearing the axis → torus band.
    Torus {
        center: Point3,
        major: f64,
        minor: f64,
    },
    /// Degenerate edge on the axis (both endpoints at r≈0) → no face.
    OnAxis,
}

/// One profile edge of the analytic full-revolution fast path, in wire
/// traversal order (`sp → ep`).
struct ProfileEdge {
    sp: Point3,
    ep: Point3,
    /// The traversal-start vertex — reused as the rim-circle seam vertex so
    /// walls can reuse the original profile edge as their seam.
    sv: VertexId,
    edge: remus_topology::edge::EdgeId,
    forward: bool,
    class: RevEdge,
    /// Traversal-ordered interior samples (quarter/mid/three-quarter) for arc
    /// edges, used for the winding shoelace and torus-wall orientation.
    interior: Vec<Point3>,
}

struct AnalyticFullRevolutionPlan {
    origin: Point3,
    radial: Vec3,
    ccw: bool,
    profile: Vec<ProfileEdge>,
}

#[derive(Default)]
struct RevolveConstruction {
    rims: Vec<remus_topology::edge::EdgeId>,
    seams: Vec<remus_topology::edge::EdgeId>,
    vertices: std::collections::BTreeSet<VertexId>,
    faces: Vec<FaceId>,
}

/// Classify one profile edge for the analytic full-revolution path, or `None`
/// when the edge has no unambiguous closed-form revolution face (spline,
/// spindle arc, degenerate cone angle).
#[cfg(test)]
fn classify_profile_edge(
    curve: &EdgeCurve,
    sp: Point3,
    ep: Point3,
    axis_origin: Point3,
    axis: Vec3,
    direction: Vec3,
    lin: f64,
) -> Option<RevEdge> {
    classify_profile_edge_in_frame(
        curve,
        sp,
        ep,
        (axis_origin, axis_origin),
        axis,
        direction,
        lin,
    )
}

/// [`classify_profile_edge`] charted from `origins.0`, with a spherical cap
/// read against `origins.1` (see [`analytic_wire_revolution_plan`]).
fn classify_profile_edge_in_frame(
    curve: &EdgeCurve,
    sp: Point3,
    ep: Point3,
    origins: (Point3, Point3),
    axis: Vec3,
    direction: Vec3,
    lin: f64,
) -> Option<RevEdge> {
    let (axis_origin, cap_origin) = origins;
    let (r0, z0) = radial_axial(sp, axis_origin, axis);
    let (r1, z1) = radial_axial(ep, axis_origin, axis);
    let s_on_axis = r0 < lin;
    let e_on_axis = r1 < lin;
    // A meridian sweeps a cap or a band. A band demands exact centre
    // incidence. A cap is read against the rounding of placing its
    // points (`polar_cap_reading`), never past the band tolerance.
    if let EdgeCurve::Circle(c) = curve
        && !(s_on_axis && e_on_axis)
    {
        let radius = c.radius();
        let bound = (64.0 * f64::EPSILON * radius).min(ANALYTIC_BAND_TOL_MM);
        if s_on_axis == e_on_axis {
            // Both ends clear the axis: a band.
            let (major, _) = radial_axial(c.center(), axis_origin, axis);
            // The latitude rims replace the arc entirely, so check
            // the evaluated frame as well as the stored radius.
            let a = sp - (axis_origin + axis * z0);
            let b = ep - (axis_origin + axis * z1);
            let (u, v) = (c.u_axis(), c.v_axis());
            if major <= bound
                && remus_math::analytic_intersection::certified_on_axis(
                    c.center(),
                    axis_origin,
                    direction,
                )
                && u.cross(v).dot(axis).abs() * radius <= bound
                && a.dot(b) > 0.0
                && (z1 - z0).abs() > lin
                && (u.length_squared() - 1.0).abs() * radius <= bound
                && (v.length_squared() - 1.0).abs() * radius <= bound
                && u.dot(v).abs() * radius <= bound
            {
                return Some(RevEdge::SphereBand {
                    center: c.center(),
                    radius,
                });
            }
        } else if polar_cap_reading(c, sp, ep, cap_origin, axis, direction, lin)
            == Some(CapReading::Certified)
        {
            return Some(RevEdge::PolarCap {
                center: c.center(),
                radius,
            });
        }
    }
    // Arc edge → torus band (both ends must clear the axis; a closed circle
    // inside a multi-edge wire has no seam-able span).
    if let Some((center, radius)) = profile_arc_center_radius(curve, sp, ep) {
        if s_on_axis || e_on_axis || (sp - ep).length() < lin {
            return None;
        }
        let to_c = center - axis_origin;
        let major = (to_c - axis * to_c.dot(axis)).length();
        if major <= radius + lin {
            return None; // sphere/spindle — defer
        }
        return Some(RevEdge::Torus {
            center,
            major,
            minor: radius,
        });
    }
    if !matches!(curve, EdgeCurve::Line) {
        return None; // spline — defer
    }
    let dr = r1 - r0;
    let dz = z1 - z0;
    let edge_dir = ep - sp;
    let transverse = edge_dir - axis * edge_dir.dot(axis);
    let radial0 = sp - (axis_origin + axis * z0);
    let radial1 = ep - (axis_origin + axis * z1);
    let same_meridian = radial0.length() < lin
        || radial1.length() < lin
        || radial0.cross(radial1).length() <= lin * radial0.length().max(radial1.length());
    if s_on_axis && e_on_axis {
        Some(RevEdge::OnAxis)
    } else if dr.abs() < lin && transverse.length() <= lin {
        // Axis-parallel wall: both ends share radius r0 (> lin here).
        Some(RevEdge::Cylinder { r: r0 })
    } else if dz.abs() < lin && same_meridian {
        // Perpendicular cap: a disc (one end on the axis) or an annulus.
        Some(RevEdge::Plane)
    } else if same_meridian {
        // Oblique wall → cone. One endpoint may sit ON the axis (a pointed
        // apex); the wall then gets `make_cone`'s degenerate seam wire.
        let apex = revolution_cone_apex(axis_origin, axis, r0, z0, dr, dz);
        let half_angle = dz.abs().atan2(dr.abs());
        if half_angle <= lin || half_angle >= FRAC_PI_2 - lin {
            return None;
        }
        Some(RevEdge::Cone { apex, half_angle })
    } else {
        None
    }
}

/// The torus band of an arc whose circle reaches the axis while the arc stays
/// on its centre's side of it.
fn spindle_band(
    topo: &Topology,
    edge: &Edge,
    origin: Point3,
    axis: Vec3,
    direction: Vec3,
) -> Option<RevEdge> {
    let arc = torus_meridian(topo, edge, true, origin, axis, direction)?;
    if arc.sphere.is_some() || edge.is_closed() {
        return None;
    }
    let center = arc.circle.center();
    Some(RevEdge::Torus {
        center,
        major: radial_axial(center, origin, axis).0,
        minor: arc.circle.radius(),
    })
}

/// Fast exact path: a FULL revolution of a fully-analytic planar profile (every
/// edge a line or circular arc) built as ONE periodic face per profile edge —
/// matching `make_cylinder`/`make_cone`/`make_torus` — instead of the segmented
/// NURBS path's 4×90° bands.
///
/// Each profile vertex off the axis becomes a shared rim `Circle3D` edge (on
/// the ORIGINAL wire vertex); each non-degenerate profile edge becomes one
/// periodic wall (cylinder/cone/torus, closed by reusing the profile edge
/// itself as the seam), a spherical cap or band bounded by latitudes,
/// or a planar disc/annulus bounded by its rim circle(s). Adjacent faces
/// reuse the same rim circle, so the shell is watertight with no segment seams.
///
/// Face orientation comes from the profile's traversal winding in the
/// (radial, axial) chart, so inward-facing walls (a washer's bore) and cap
/// normals are exact for both CCW- and CW-wound profiles.
///
/// Returns `Ok(None)` (fall back to the segmented revolve) unless the
/// revolution is full, the profile is planar with the axis in its plane, has no
/// inner wires, and every edge classifies analytically. The closed-circle
/// torus and degenerate cases defer too.
fn try_analytic_full_revolution(
    topo: &mut Topology,
    face: FaceId,
    axis_origin: Point3,
    axis: Vec3,
    direction: Vec3,
    is_full: bool,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let Some(plan) =
        analytic_full_revolution_plan(topo, face, axis_origin, axis, direction, is_full)?
    else {
        return Ok(None);
    };
    Ok(Some(build_analytic_revolution(
        topo,
        plan.origin,
        axis,
        plan.radial,
        plan.ccw,
        &plan.profile,
    )?))
}

/// Read-only eligibility shared by the native fast path and exact-only WASM binding.
///
/// # Errors
///
/// Returns an error for invalid topology or edge parameter authority.
pub fn supports_analytic_full_revolution(
    topo: &Topology,
    face: FaceId,
    axis_origin: Point3,
    axis_direction: Vec3,
) -> Result<bool, crate::OperationsError> {
    let axis = axis_direction.normalize()?;
    // Match the constructor's minimum direction check before reporting
    // eligibility, including when a tiny direction can be normalized.
    if Tolerance::new().approx_eq(axis_direction.length_squared(), 0.) {
        return Ok(false);
    }
    let axis_origin = axis_origin_at_profile(topo, face, axis_origin, axis_direction)?;
    Ok(
        analytic_full_revolution_plan(topo, face, axis_origin, axis, axis_direction, true)?
            .is_some()
            || polar::plan(topo, face, axis_origin, axis_direction)?.is_some(),
    )
}

fn analytic_full_revolution_plan(
    topo: &Topology,
    face: FaceId,
    axis_origin: Point3,
    axis: Vec3,
    direction: Vec3,
    is_full: bool,
) -> Result<Option<AnalyticFullRevolutionPlan>, crate::OperationsError> {
    if !is_full {
        return Ok(None);
    }
    let face_data = topo.face(face)?;
    if !face_data.inner_wires().is_empty() {
        return Ok(None);
    }
    analytic_wire_revolution_plan(
        topo,
        face,
        face_data.outer_wire(),
        axis_origin,
        axis,
        direction,
    )
}

/// The full-turn plan of one wire of `face`, read as a profile on its own.
///
/// When the plan declines and the wire holds a certified spherical cap, it
/// is read again in a frame at the foot of the cap's centre on the axis: an
/// axis origin far along the axis otherwise dominates the chart of the
/// profile (an on-axis pole read `1e5` along it lands across the axis by
/// more than the linear tolerance). The cap itself is still read against
/// the given origin, whose rounding it carries. Plans the given origin
/// already accepts are unchanged.
fn analytic_wire_revolution_plan(
    topo: &Topology,
    face: FaceId,
    wire: remus_topology::wire::WireId,
    axis_origin: Point3,
    axis: Vec3,
    direction: Vec3,
) -> Result<Option<AnalyticFullRevolutionPlan>, crate::OperationsError> {
    let plan = analytic_plan_in_frame(topo, face, wire, axis_origin, axis_origin, axis, direction)?;
    if plan.is_some() {
        return Ok(plan);
    }
    let lin = Tolerance::new().linear;
    for oe in topo.wire(wire)?.edges() {
        let edge = topo.edge(oe.edge())?;
        if let EdgeCurve::Circle(c) = edge.curve() {
            let sp = topo.vertex(edge.start())?.point();
            let ep = topo.vertex(edge.end())?.point();
            if polar_cap_reading(c, sp, ep, axis_origin, axis, direction, lin)
                == Some(CapReading::Certified)
            {
                let foot = axis_origin + axis * (c.center() - axis_origin).dot(axis);
                #[allow(clippy::float_cmp)] // The same frame was just read.
                if foot == axis_origin {
                    return Ok(None);
                }
                return analytic_plan_in_frame(
                    topo,
                    face,
                    wire,
                    foot,
                    axis_origin,
                    axis,
                    direction,
                );
            }
        }
    }
    Ok(None)
}

/// [`analytic_wire_revolution_plan`] with the profile charted from
/// `axis_origin` and its caps read against `cap_origin`, both on the axis.
fn analytic_plan_in_frame(
    topo: &Topology,
    face: FaceId,
    wire: remus_topology::wire::WireId,
    axis_origin: Point3,
    cap_origin: Point3,
    axis: Vec3,
    direction: Vec3,
) -> Result<Option<AnalyticFullRevolutionPlan>, crate::OperationsError> {
    let face_data = topo.face(face)?;
    // Planar profile with the axis lying in its plane (else not a clean
    // surface of revolution about this axis).
    let (normal, plane_d) = match face_data.surface() {
        FaceSurface::Plane { normal, d } => (*normal, *d),
        _ => return Ok(None),
    };
    if normal.dot(axis).abs() > AXIS_IN_PLANE_DOT_TOL {
        return Ok(None);
    }

    let tol = Tolerance::new();
    let lin = tol.linear;

    let wire = topo.wire(wire)?;
    let oriented: Vec<OrientedEdge> = wire.edges().to_vec();
    if oriented.len() < 2 {
        // A single closed circle is the torus fast path's job; a single open
        // edge cannot bound a face. Defer.
        return Ok(None);
    }

    // A spherical band supplies an exact local origin on the same line.
    // Check incidence with the input direction: rounding to a unit vector
    // need not preserve collinearity. Use this frame for the whole profile
    // and its rims, so a remote axis origin cannot dominate the area test.
    let mut axis_origin = axis_origin;
    let mut cap_origin = cap_origin;
    for oe in &oriented {
        let edge = topo.edge(oe.edge())?;
        if let EdgeCurve::Circle(c) = edge.curve()
            && remus_math::analytic_intersection::certified_on_axis(
                c.center(),
                axis_origin,
                direction,
            )
            && radial_axial(topo.vertex(edge.start())?.point(), c.center(), axis).0 >= lin
            && radial_axial(topo.vertex(edge.end())?.point(), c.center(), axis).0 >= lin
        {
            axis_origin = c.center();
            cap_origin = axis_origin;
            break;
        }
    }
    // Test the plane offset in this same frame. At a remote origin the
    // cancelling products can exceed the offset bound even on the axis.
    if (dot_normal_point(normal, axis_origin) - plane_d).abs() > lin * 100.0 {
        return Ok(None);
    }
    let mut profile: Vec<ProfileEdge> = Vec::with_capacity(oriented.len());
    for oe in &oriented {
        let edge = topo.edge(oe.edge())?;
        let (svid, evid) = if oe.is_forward() {
            (edge.start(), edge.end())
        } else {
            (edge.end(), edge.start())
        };
        let sp = topo.vertex(svid)?.point();
        let ep = topo.vertex(evid)?.point();
        let curve = edge.curve().clone();
        let ns = topo.vertex(edge.start())?.point();
        let ne = topo.vertex(edge.end())?.point();
        let Some(class) = classify_profile_edge_in_frame(
            &curve,
            sp,
            ep,
            (axis_origin, cap_origin),
            axis,
            direction,
            lin,
        )
        .or_else(|| spindle_band(topo, edge, axis_origin, axis, direction)) else {
            return Ok(None);
        };
        // Interior samples for arcs, taken in the curve's NATURAL start→end
        // direction (the stored arc span) and then reversed to traversal order
        // — sampling with traversal endpoints directly would pick the CCW
        // complement of a reversed arc.
        let interior = if matches!(
            class,
            RevEdge::Torus { .. } | RevEdge::PolarCap { .. } | RevEdge::SphereBand { .. }
        ) {
            let (t0, t1) =
                crate::authoritative_edge_domain(edge, "analytic revolve profile sampling")?;
            // Same-side endpoints select a unique meridian only on the
            // short arc. Its complement passes through both poles.
            if let RevEdge::SphereBand { radius, .. } = class {
                let bound = (64. * f64::EPSILON * radius).min(ANALYTIC_BAND_TOL_MM);
                if !((t1 - t0).abs() < PI
                    && (curve.evaluate_with_endpoints(t0, ns, ne) - ns).length() <= bound
                    && (curve.evaluate_with_endpoints(t1, ns, ne) - ne).length() <= bound)
                {
                    return Ok(None);
                }
            }
            if matches!(class, RevEdge::PolarCap { .. }) && (t1 - t0).abs() >= PI {
                return Err(crate::OperationsError::InvalidInput {
                    reason: "a meridian starting at a pole may not cross the opposite pole".into(),
                });
            }
            let mut pts: Vec<Point3> = [0.25, 0.5, 0.75]
                .iter()
                .map(|f| curve.evaluate_with_endpoints((t1 - t0).mul_add(*f, t0), ns, ne))
                .collect();
            if !oe.is_forward() {
                pts.reverse();
            }
            pts
        } else {
            Vec::new()
        };
        profile.push(ProfileEdge {
            sp,
            ep,
            sv: svid,
            edge: oe.edge(),
            forward: oe.is_forward(),
            class,
            interior,
        });
    }

    // The (radial, axial) chart: an isometric 2D coordinate system of the
    // profile plane, with the radial basis taken from the farthest-off-axis
    // profile point. The shoelace sign over the chart polygon (vertices plus
    // arc interior samples, so arc-dominated profiles don't degenerate) gives
    // the traversal winding, which fixes every face's material-outward side.
    let mut e_r: Option<Vec3> = None;
    let mut best_r = 0.0_f64;
    for pe in &profile {
        for &p in std::iter::once(&pe.sp).chain(pe.interior.iter()) {
            let v = p - axis_origin;
            let radial = v - axis * v.dot(axis);
            let r = radial.length();
            if r > best_r {
                best_r = r;
                e_r = radial.normalize().ok();
            }
        }
    }
    let Some(e_r) = e_r else {
        return Ok(None); // whole profile on the axis — degenerate
    };
    let chart = |p: Point3| {
        let v = p - axis_origin;
        (v.dot(e_r), v.dot(axis))
    };
    let mut pts2: Vec<(f64, f64)> = Vec::new();
    for pe in &profile {
        pts2.push(chart(pe.sp));
        for &q in &pe.interior {
            pts2.push(chart(q));
        }
    }
    // One-sided invariant: `e_r` comes from the profile's own farthest point,
    // so a valid (non-self-overlapping) profile has x = radial distance ≥ 0
    // everywhere. A negative x means the wire reaches across the axis; the
    // winding/orientation logic and outer/inner rim selection below assume
    // one-sidedness, so defer such profiles to the segmented path.
    if pts2.iter().any(|&(x, _)| x < -lin) {
        return Ok(None);
    }
    let scale = pts2
        .iter()
        .fold(0.0_f64, |scale, (x, y)| scale.max(x.abs()).max(y.abs()));
    let area2 = 2.0 * meridian::signed_area(topo, &oriented, e_r.cross(axis))?.value;
    if area2.abs() <= scale * scale * DEGENERATE_PROFILE_AREA_REL_TOL {
        return Ok(None); // degenerate (zero-area) profile — defer
    }
    Ok(Some(AnalyticFullRevolutionPlan {
        origin: axis_origin,
        radial: e_r,
        ccw: area2 > 0.0,
        profile,
    }))
}

/// A full turn of a holed profile whose wires hold a spherical meridian:
/// the outer wire revolved exactly as a profile on its own (the analytic
/// plan or a polar segment), each hole as a cavity shell. A hole must clear
/// the axis and revolve exactly itself: lines and arcs, or one whole circle
/// (a ring torus). Every plan is read before anything is built, so a
/// decline adds nothing to `topo`.
fn try_holed_sphere_revolution(
    topo: &mut Topology,
    face: FaceId,
    axis_origin: Point3,
    axis: Vec3,
    direction: Vec3,
) -> Result<Option<SolidId>, crate::OperationsError> {
    enum Outer {
        Analytic(AnalyticFullRevolutionPlan),
        Segment(polar::Segment),
    }
    enum Cavity {
        Analytic(AnalyticFullRevolutionPlan),
        Ring(remus_math::surfaces::ToroidalSurface),
    }
    let face_data = topo.face(face)?;
    let outer_wire = face_data.outer_wire();
    let holes = face_data.inner_wires().to_vec();
    let outer = if let Some(plan) =
        analytic_wire_revolution_plan(topo, face, outer_wire, axis_origin, axis, direction)?
    {
        Outer::Analytic(plan)
    } else if let Some(segment) = polar::wire_plan(topo, face, outer_wire, axis_origin, direction)?
    {
        Outer::Segment(segment)
    } else {
        return Ok(None);
    };
    let lin = Tolerance::new().linear;
    let mut cavities = Vec::with_capacity(holes.len());
    for hole in holes {
        if let [oe] = topo.wire(hole)?.edges() {
            let edge = topo.edge(oe.edge())?;
            let Some(arc) = torus_meridian(topo, edge, true, axis_origin, axis, direction)
                .filter(|arc| edge.start() == edge.end() && arc.sphere.is_none())
            else {
                return Ok(None);
            };
            let offset = arc.circle.center() - axis_origin;
            let along = offset.dot(axis);
            cavities.push(Cavity::Ring(
                remus_math::surfaces::ToroidalSurface::with_axis(
                    axis_origin + axis * along,
                    (offset - axis * along).length(),
                    arc.circle.radius(),
                    axis,
                )
                .map_err(crate::OperationsError::Math)?,
            ));
            continue;
        }
        let Some(plan) =
            analytic_wire_revolution_plan(topo, face, hole, axis_origin, axis, direction)?
        else {
            return Ok(None);
        };
        if plan.profile.iter().any(|pe| {
            matches!(pe.class, RevEdge::OnAxis | RevEdge::PolarCap { .. })
                || radial_axial(pe.sp, plan.origin, axis).0 < lin
        }) {
            return Ok(None);
        }
        cavities.push(Cavity::Analytic(plan));
    }

    let body = match outer {
        Outer::Analytic(plan) => build_analytic_revolution(
            topo,
            plan.origin,
            axis,
            plan.radial,
            plan.ccw,
            &plan.profile,
        )?,
        Outer::Segment(segment) => {
            let shell = Shell::new(polar::segment_faces(topo, segment)?)?;
            let shell = topo.add_shell(shell);
            topo.add_solid(Solid::new(shell, vec![]))
        }
    };
    let mut inner_shells = topo.solid(body)?.inner_shells().to_vec();
    for cavity in cavities {
        let faces = match cavity {
            // The other winding puts the material outside the hole.
            Cavity::Analytic(plan) => build_analytic_revolution_faces(
                topo,
                plan.origin,
                axis,
                plan.radial,
                !plan.ccw,
                &plan.profile,
                None,
            )?
            .into_iter()
            .map(|(_, face)| face)
            .collect(),
            Cavity::Ring(surface) => {
                // The torus fast path's face, its fundamental polygon
                // a → b → a⁻¹ → b⁻¹ run the other way and the face reversed.
                let seam = surface.evaluate(0.0, 0.0);
                let v0 = topo.add_vertex(Vertex::new(seam, lin));
                let ea = topo.add_edge(Edge::new(v0, v0, EdgeCurve::Line));
                let eb = topo.add_edge(Edge::new(v0, v0, EdgeCurve::Line));
                let wire = topo.add_wire(
                    Wire::new(
                        vec![
                            OrientedEdge::new(eb, true),
                            OrientedEdge::new(ea, true),
                            OrientedEdge::new(eb, false),
                            OrientedEdge::new(ea, false),
                        ],
                        true,
                    )
                    .map_err(crate::OperationsError::Topology)?,
                );
                vec![topo.add_face(Face::new_reversed(
                    wire,
                    vec![],
                    FaceSurface::Torus(surface),
                ))]
            }
        };
        inner_shells
            .push(topo.add_shell(Shell::new(faces).map_err(crate::OperationsError::Topology)?));
    }
    *topo.solid_mut(body)? = Solid::new(topo.solid(body)?.outer_shell(), inner_shells);
    Ok(Some(body))
}

/// Build the periodic faces for a classified analytic full revolution (see
/// [`try_analytic_full_revolution`]). Returns the assembled solid.
#[allow(clippy::too_many_lines)]
fn build_analytic_revolution(
    topo: &mut Topology,
    axis_origin: Point3,
    axis: Vec3,
    e_r: Vec3,
    ccw: bool,
    profile: &[ProfileEdge],
) -> Result<SolidId, crate::OperationsError> {
    build_analytic_revolution_recorded(topo, axis_origin, axis, e_r, ccw, profile, None)
}

#[allow(clippy::too_many_arguments)]
fn build_analytic_revolution_recorded(
    topo: &mut Topology,
    axis_origin: Point3,
    axis: Vec3,
    e_r: Vec3,
    ccw: bool,
    profile: &[ProfileEdge],
    construction: Option<&mut RevolveConstruction>,
) -> Result<SolidId, crate::OperationsError> {
    let faces =
        build_analytic_revolution_faces(topo, axis_origin, axis, e_r, ccw, profile, construction)?;
    let on_axis: Vec<bool> = profile
        .iter()
        .map(|pe| matches!(pe.class, RevEdge::OnAxis))
        .collect();
    let heights: Vec<f64> = profile
        .iter()
        .map(|pe| (pe.sp - axis_origin).dot(axis))
        .collect();
    let lin = Tolerance::new().linear;
    let corners: Vec<bool> = profile
        .iter()
        .map(|pe| radial_axial(pe.sp, axis_origin, axis).0 < lin)
        .collect();
    let chains = axis_chains(&on_axis, &corners, &heights, ccw)?;
    solid_of_chains(topo, faces, &chains)
}

/// The shell each profile edge's faces bound in a full turn: 0 for the outer
/// one, then the cavities.
///
/// The profile runs along the axis wherever its material reaches it, so each
/// stretch between two such runs, or two corners on the axis, closes on its
/// own. The outer one runs along the axis the way the profile turns, up it for
/// one that turns counterclockwise (`ccw`) in the radial and axial chart. Any
/// other runs back and encloses a void on the axis, which may touch the skin
/// or the next void at such a corner. `on_axis` says which edges run along
/// the axis, `corners` which start on it, and `heights` where along it.
fn axis_chains(
    on_axis: &[bool],
    corners: &[bool],
    heights: &[f64],
    ccw: bool,
) -> Result<Vec<usize>, crate::OperationsError> {
    let n = on_axis.len();
    let mut shells = vec![0; n];
    let leaves = |i: usize| corners[i] && !on_axis[i];
    let Some(first) = (0..n).find(|&i| leaves(i)) else {
        return Ok(shells);
    };
    // Each stretch with how far up the axis it leads.
    let mut chains: Vec<(Vec<usize>, f64)> = Vec::new();
    for i in (0..n).map(|k| (first + k) % n) {
        if on_axis[i] {
            continue;
        }
        if leaves(i) {
            chains.push((Vec::new(), -heights[i]));
        }
        if let Some((edges, up)) = chains.last_mut() {
            edges.push(i);
            if corners[(i + 1) % n] {
                *up += heights[(i + 1) % n];
            }
        }
    }
    if chains.len() == 1 {
        return Ok(shells);
    }
    let lin = Tolerance::new().linear;
    let along = |up: f64| if ccw { up } else { -up };
    let outer = chains.iter().filter(|(_, up)| along(*up) > lin).count();
    let voids = chains.iter().filter(|(_, up)| along(*up) < -lin).count();
    if outer != 1 || voids + 1 != chains.len() {
        return Err(meridian::refusal(
            "a full turn whose parts touch at a point of the axis",
        ));
    }
    let mut next = 0;
    for (edges, up) in &chains {
        if along(*up) < 0.0 {
            next += 1;
            for &i in edges {
                shells[i] = next;
            }
        }
    }
    Ok(shells)
}

/// The solid of `faces`, each given with the profile edge it was swept from,
/// in the shells `chains` names ([`axis_chains`]).
fn solid_of_chains(
    topo: &mut Topology,
    faces: Vec<(usize, FaceId)>,
    chains: &[usize],
) -> Result<SolidId, crate::OperationsError> {
    let count = chains.iter().max().map_or(1, |last| last + 1);
    let mut shells = vec![Vec::new(); count];
    for (edge, face) in faces {
        shells[chains[edge]].push(face);
    }
    let mut ids = shells
        .into_iter()
        .map(|faces| Ok(topo.add_shell(Shell::new(faces)?)))
        .collect::<Result<Vec<_>, crate::OperationsError>>()?;
    let outer = ids.remove(0);
    Ok(topo.add_solid(Solid::new(outer, ids)))
}

/// The faces of [`build_analytic_revolution_recorded`], each with the profile
/// edge it was swept from. With `ccw` the
/// other way round from the profile's winding they bound the material
/// outside the swept profile: a cavity.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn build_analytic_revolution_faces(
    topo: &mut Topology,
    axis_origin: Point3,
    axis: Vec3,
    e_r: Vec3,
    ccw: bool,
    profile: &[ProfileEdge],
    mut construction: Option<&mut RevolveConstruction>,
) -> Result<Vec<(usize, FaceId)>, crate::OperationsError> {
    use remus_topology::edge::EdgeId;
    let lin = Tolerance::new().linear;
    let n = profile.len();
    let s = if ccw { 1.0 } else { -1.0 };
    let chart = |p: Point3| {
        let v = p - axis_origin;
        (v.dot(e_r), v.dot(axis))
    };

    // One shared rim per off-axis profile vertex: the ORIGINAL wire vertex plus
    // a full `Circle3D` edge (v→v). Reusing the input vertices lets every wall
    // reuse its original profile edge as the seam — the only orientation-safe
    // way to seam a torus band with the exact profile arc. On-axis vertices
    // have no rim (radius 0); an apex-touching cone wall uses `make_cone`'s
    // degenerate seam wire instead.
    let mut rim_circle: Vec<Option<EdgeId>> = vec![None; n];
    for (i, pe) in profile.iter().enumerate() {
        let (r, z) = radial_axial(pe.sp, axis_origin, axis);
        if r < lin {
            continue;
        }
        let center = axis_origin + axis * z;
        let circle = remus_math::curves::Circle3D::new(center, axis, r)
            .map_err(crate::OperationsError::Math)?;
        rim_circle[i] = Some(add_certified_full_circle_edge(
            topo,
            pe.sv,
            circle,
            "analytic revolution rim",
        )?);
        if let Some(record) = construction.as_deref_mut() {
            record.rims.extend(rim_circle[i]);
            record.vertices.insert(pe.sv);
        }
    }

    let mut faces: Vec<(usize, FaceId)> = Vec::with_capacity(n);

    for (idx, pe) in profile.iter().enumerate() {
        let next = (idx + 1) % n;
        let (x0, y0) = chart(pe.sp);
        let (x1, y1) = chart(pe.ep);
        // Material-outward direction of this edge's revolved face, from the
        // profile winding: the interior lies left of travel for a CCW chart
        // traversal, so outward is the right-hand perpendicular of the chord
        // (sign-flipped for CW).
        let (dx, dy) = (x1 - x0, y1 - y0);
        let out2 = (s * dy, -(s * dx));

        match pe.class {
            RevEdge::OnAxis => {} // no face
            RevEdge::PolarCap { center, radius } => {
                use remus_math::surfaces::SphericalSurface;
                let (rim, pole, effective_forward) = match (rim_circle[idx], rim_circle[next]) {
                    (None, Some(rim)) => (rim, pe.sp, !ccw),
                    (Some(rim), None) => (rim, pe.ep, ccw),
                    _ => {
                        return Err(crate::OperationsError::InvalidInput {
                            reason: "a spherical cap must have one latitude rim".into(),
                        });
                    }
                };
                // In the natural chart a positive latitude bounds the north
                // cap. Reversal changes the material side, never the cap.
                let north = (pole - center).dot(axis) > 0.0;
                let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, north)], true)?);
                let surface =
                    FaceSurface::Sphere(SphericalSurface::with_axis(center, radius, axis)?);
                let face = topo.add_face(if north == effective_forward {
                    Face::new(wire, vec![], surface)
                } else {
                    Face::new_reversed(wire, vec![], surface)
                });
                faces.push((idx, face));
            }
            RevEdge::SphereBand { center, radius } => {
                use remus_math::surfaces::SphericalSurface;
                let (Some(start), Some(end)) = (rim_circle[idx], rim_circle[next]) else {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: "a spherical band must have two latitude rims".into(),
                    });
                };
                // In the sphere's natural chart the lower latitude bounds
                // a north cap. Remove the smaller north cap at the upper rim.
                // A rising meridian has material on its radial inside
                // for a counterclockwise profile, outside for clockwise.
                let rising = y1 > y0;
                let (lo, hi) = if rising { (start, end) } else { (end, start) };
                let outer = topo.add_wire(Wire::new(vec![OrientedEdge::new(lo, true)], true)?);
                let inner = topo.add_wire(Wire::new(vec![OrientedEdge::new(hi, false)], true)?);
                let surface =
                    FaceSurface::Sphere(SphericalSurface::with_axis(center, radius, axis)?);
                let face = topo.add_face(if rising == ccw {
                    Face::new(outer, vec![inner], surface)
                } else {
                    Face::new_reversed(outer, vec![inner], surface)
                });
                faces.push((idx, face));
            }
            RevEdge::Plane => {
                // A disc (one end on the axis) or an annulus (both ends off the
                // axis, the smaller rim kept as a hole wound opposite the outer).
                let (outer_i, inner_i) = if x0 >= x1 { (idx, next) } else { (next, idx) };
                let Some(outer_e) = rim_circle[outer_i] else {
                    continue; // no rim (degenerate) — skip
                };
                let cap_normal = if out2.1 >= 0.0 { axis } else { -axis };
                let d = dot_normal_point(cap_normal, pe.sp);
                // The rim circles are CCW about +axis, bounding a disc whose
                // outward normal is +axis when wound forward.
                let outer_fwd = cap_normal.dot(axis) > 0.0;
                let cap_wire = Wire::new(vec![OrientedEdge::new(outer_e, outer_fwd)], true)
                    .map_err(crate::OperationsError::Topology)?;
                let cap_wid = topo.add_wire(cap_wire);
                let mut inner_wids = Vec::new();
                if let Some(inner_e) = rim_circle[inner_i] {
                    let hole_wire = Wire::new(vec![OrientedEdge::new(inner_e, !outer_fwd)], true)
                        .map_err(crate::OperationsError::Topology)?;
                    inner_wids.push(topo.add_wire(hole_wire));
                }
                let face = topo.add_face(Face::new(
                    cap_wid,
                    inner_wids,
                    FaceSurface::Plane {
                        normal: cap_normal,
                        d,
                    },
                ));
                faces.push((idx, face));
            }
            RevEdge::Cylinder { .. } | RevEdge::Cone { .. } | RevEdge::Torus { .. } => {
                if let Some(record) = construction.as_deref_mut() {
                    record.seams.push(pe.edge);
                    let edge = topo.edge(pe.edge)?;
                    record.vertices.extend([edge.start(), edge.end()]);
                }
                // A periodic wall seamed by the ORIGINAL profile edge. The
                // orientation probe is a point ON the wall surface mid-edge plus
                // the material-outward direction there (for an arc, the local
                // tangent from the interior samples replaces the chord).
                let (probe, outm) = if let RevEdge::Torus { .. } = pe.class {
                    let m = pe.interior[1];
                    let a = chart(pe.interior[0]);
                    let b = chart(pe.interior[2]);
                    let (tx, ty) = (b.0 - a.0, b.1 - a.1);
                    (m, (s * ty, -(s * tx)))
                } else {
                    let m = Point3::new(
                        f64::midpoint(pe.sp.x(), pe.ep.x()),
                        f64::midpoint(pe.sp.y(), pe.ep.y()),
                        f64::midpoint(pe.sp.z(), pe.ep.z()),
                    );
                    (m, out2)
                };
                let outward = e_r * outm.0 + axis * outm.1;
                let (surface, reversed) =
                    revolution_wall_surface(&pe.class, axis_origin, axis, probe, outward)?;
                // Rim senses account for the face reversal below: a reversed
                // face flips every edge's EFFECTIVE traversal (is_forward XOR
                // is_reversed), so a reversed wall built with the unreversed
                // rim senses traverses its rims in the SAME effective sense as
                // the neighbouring caps (the washer's inner wall measured
                // exactly this). Rim circles are closed edges (start == end),
                // so flipping their stored sense preserves wire connectivity
                // and the rim+seam+rim+seam pattern. The seam pair needs no
                // flip: reversal flips both of its uses together, keeping them
                // opposed.
                //
                // The start rim's effective sense must equal the chart winding:
                // rims are CCW about `axis`, and a wall bounded CCW-as-seen-
                // from-outside runs its start rim in +θ exactly when the
                // profile traversal is chart-CCW. The caps already adapt to the
                // winding through `out2`/`cap_normal`; a chart-CW profile
                // (e.g. a world-CCW profile revolved about the negated axis)
                // needs every wall rim flipped to stay opposed to its
                // neighbours.
                let rim_fwd = if ccw { !reversed } else { reversed };
                let wall_wire = match (rim_circle[idx], rim_circle[next]) {
                    (Some(bot_e), Some(top_e)) => Wire::new(
                        vec![
                            OrientedEdge::new(bot_e, rim_fwd),
                            OrientedEdge::new(pe.edge, pe.forward),
                            OrientedEdge::new(top_e, !rim_fwd),
                            OrientedEdge::new(pe.edge, !pe.forward),
                        ],
                        true,
                    ),
                    // Pointed-cone apex: the on-axis end has no rim; the wire
                    // follows `make_cone`'s degenerate pattern (rim + seam +
                    // seam⁻¹), the seam running rim → apex.
                    (Some(rim_e), None) => Wire::new(
                        vec![
                            OrientedEdge::new(rim_e, rim_fwd),
                            OrientedEdge::new(pe.edge, pe.forward),
                            OrientedEdge::new(pe.edge, !pe.forward),
                        ],
                        true,
                    ),
                    (None, Some(rim_e)) => Wire::new(
                        vec![
                            // The apex removes the start rim. The surviving
                            // end rim keeps the same sense as on a frustum.
                            OrientedEdge::new(rim_e, !rim_fwd),
                            OrientedEdge::new(pe.edge, !pe.forward),
                            OrientedEdge::new(pe.edge, pe.forward),
                        ],
                        true,
                    ),
                    (None, None) => {
                        return Err(crate::OperationsError::InvalidInput {
                            reason: "analytic revolution wall has no rim circle".into(),
                        });
                    }
                }
                .map_err(crate::OperationsError::Topology)?;
                let wall_wid = topo.add_wire(wall_wire);
                let face = topo.add_face(if reversed {
                    Face::new_reversed(wall_wid, vec![], surface)
                } else {
                    Face::new(wall_wid, vec![], surface)
                });
                faces.push((idx, face));
            }
        }
    }

    if faces.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "analytic revolution produced no faces".into(),
        });
    }
    if let Some(record) = construction {
        record.faces = faces.iter().map(|&(_, face)| face).collect();
    }
    Ok(faces)
}

/// Build the analytic wall surface (cylinder/cone/torus) for one classified
/// profile edge, plus the `reversed` flag that aligns its natural normal with
/// `outward` (the material-outward direction) at `probe`, a point ON the wall.
fn revolution_wall_surface(
    class: &RevEdge,
    axis_origin: Point3,
    axis: Vec3,
    probe: Point3,
    outward: Vec3,
) -> Result<(FaceSurface, bool), crate::OperationsError> {
    match class {
        RevEdge::Cylinder { r } => {
            let sfc = remus_math::surfaces::CylindricalSurface::new(axis_origin, axis, *r)
                .map_err(crate::OperationsError::Math)?;
            let (u, v) = sfc.project_point(probe);
            let nat = sfc.normal(u, v);
            Ok((FaceSurface::Cylinder(sfc), nat.dot(outward) < 0.0))
        }
        RevEdge::Cone { apex, half_angle } => {
            // The cone axis points apex → widening end; the probe sits on the
            // widening side, so its axial offset from the apex gives the sign.
            let apex_z = axis.dot(*apex - axis_origin);
            let probe_z = axis.dot(probe - axis_origin);
            let cone_axis = if probe_z >= apex_z { axis } else { -axis };
            let sfc = remus_math::surfaces::ConicalSurface::new(*apex, cone_axis, *half_angle)
                .map_err(crate::OperationsError::Math)?;
            let (u, v) = sfc.project_point(probe);
            let nat = sfc.normal(u, v);
            Ok((FaceSurface::Cone(sfc), nat.dot(outward) < 0.0))
        }
        RevEdge::Torus {
            center,
            major,
            minor,
        } => {
            let to_c = *center - axis_origin;
            let torus_center = axis_origin + axis * to_c.dot(axis);
            let sfc = remus_math::surfaces::ToroidalSurface::with_axis(
                torus_center,
                *major,
                *minor,
                axis,
            )
            .map_err(crate::OperationsError::Math)?;
            let (u, v) = sfc.project_point(probe);
            let nat = sfc.normal(u, v);
            Ok((FaceSurface::Torus(sfc), nat.dot(outward) < 0.0))
        }
        RevEdge::Plane
        | RevEdge::PolarCap { .. }
        | RevEdge::SphereBand { .. }
        | RevEdge::OnAxis => Err(crate::OperationsError::InvalidInput {
            reason: "revolution_wall_surface called on a non-wall edge".into(),
        }),
    }
}

/// Returns `Ok(None)` — fall back to the general revolve — unless the profile
/// is a single closed circle, the axis lies in the profile plane, and the
/// circle clears the axis or has a certified point of tangency on a full
/// turn. The sphere and spindle cases fall back.
///
/// A full revolution builds one doubly-periodic `Torus` face like
/// `primitives::make_torus`. A partial revolution builds one `Torus` band
/// trimmed to the swept angle — bounded by the profile circle and its rotated
/// copy, seamed by the arc the profile vertex sweeps — plus two planar disc
/// caps, instead of chord-splitting the circle into segmented bands.
#[allow(clippy::too_many_lines)]
fn try_circle_revolution_torus(
    topo: &mut Topology,
    face: FaceId,
    axis_origin: Point3,
    axis: Vec3,
    angle: f64,
    is_full: bool,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let face_data = topo.face(face)?;
    if !face_data.inner_wires().is_empty() {
        return Ok(None);
    }
    let (normal, plane_d) = match face_data.surface() {
        FaceSurface::Plane { normal, d } => (*normal, *d),
        _ => return Ok(None),
    };

    let wire = topo.wire(face_data.outer_wire())?;
    let oriented = wire.edges();
    if oriented.len() != 1 {
        return Ok(None);
    }
    let profile_eid = oriented[0].edge();
    let edge = topo.edge(profile_eid)?;
    if edge.start() != edge.end() {
        return Ok(None);
    }
    let profile_vid = edge.start();
    let (center, radius, circ_normal) = match edge.curve() {
        EdgeCurve::Circle(c) => (c.center(), c.radius(), c.normal()),
        _ => return Ok(None),
    };

    let tol = Tolerance::new();
    // The axis must lie in the profile plane (perpendicular to its normal),
    // else the swept surface is not a torus of revolution.
    let plane_band = tol.linear * 100.0;
    if normal.dot(axis).abs() > AXIS_IN_PLANE_DOT_TOL
        || (dot_normal_point(normal, axis_origin) - plane_d).abs() > plane_band
    {
        return Ok(None);
    }

    // Major radius = perpendicular distance from the circle center to the axis.
    let to_center = center - axis_origin;
    let along = to_center.dot(axis);
    let major_radius = (to_center - axis * along).length();
    // A rounded projection cannot establish a ring or a crossing when
    // its error reaches the radial gap. For partial turns, include the
    // roundoff of subtraction, projection and norm in the refusal band.
    // This never establishes tangency: that still requires exact power.
    let radial_band = if is_full {
        tol.linear
    } else {
        tol.linear
            .max(16. * f64::EPSILON * (to_center.length() + radius))
    };
    let (torus_center, major_radius, horn) = if major_radius <= radius + radial_band {
        // A full circle tangent to the axis closes at a single pole. A
        // near ring has a real inner equator, even within linear tolerance.
        // For a coordinate axis the orthogonal foot can be read exactly
        // from stored coordinates. Test the power before rounding a norm.
        let coordinate_axis = |v: Vec3| {
            (0..3).find(|&k| {
                v.0[k].abs().to_bits() == 1_f64.to_bits() && (0..3).all(|i| i == k || v.0[i] == 0.)
            })
        };
        // A tangent distance alone cannot distinguish a meridian from
        // a parallel circle whose plane misses the axis.
        let qualified = coordinate_axis(axis)
            .zip(coordinate_axis(circ_normal))
            .and_then(|(k, j)| {
                let mut pole = axis_origin;
                pole.0[k] = center.0[k];
                (j != k
                    && coordinate_axis(normal) == Some(j)
                    && center.0[j] - pole.0[j] == 0.
                    && dot_normal_point(normal, center) - plane_d == 0.
                    && edge.strict_domain().is_ok()
                    && remus_math::analytic_intersection::sphere_power_at(
                        center,
                        pole,
                        Vec3::new(0., 0., 0.),
                        radius,
                    ) == Some(0.))
                .then_some(pole)
            });
        let Some(pole) = qualified else {
            // Within the tolerance band a partial turn reads as neither a
            // ring nor a crossing, and the chorded fallback would inscribe
            // the circle, losing ~2% of the material while validating.
            if !is_full
                && (major_radius - radius).abs() <= radial_band
                && circ_normal.dot(axis).abs() <= AXIS_IN_PLANE_DOT_TOL
                && circ_normal.dot(to_center).abs() <= radial_band.max(plane_band)
            {
                return Err(partial_horn_refusal("tangency is not exactly qualified"));
            }
            return Ok(None);
        };
        if is_full && angle < 2. * PI {
            // A partial horn needs two disc caps meeting at the pole.
            // A snapped full-turn face cannot represent that boundary.
            return Err(crate::OperationsError::Unsupported {
                operation: "revolve",
                reason: "partial horn revolution within angular snap".into(),
            });
        }
        (pole, radius, true)
    } else {
        // A partial turn retains the original rim. The loose face-plane
        // test above cannot certify a meridian: near the inner equator
        // even a small lateral displacement can move the rim off the torus.
        // Rotate the circle about its centre into an axis-parallel plane.
        // This moves its points by at most twice r times the sine of the
        // tilt. Let d be the offset of that plane, X the in-plane centre
        // distance, R = hypot(X,d), and |q| <= r the signed radial step.
        // The squared radii hypot(X+q,d)^2 and (R+q)^2 differ by at most
        // 2r d²/(R+X). Both radii are >= R-r, so the discrepancy in
        // radius is at most d²/(R-r), small on an ordinary ring.
        if !is_full {
            let tilt = circ_normal.dot(axis).abs();
            let offset =
                circ_normal.dot(to_center - axis * along) / circ_normal.cross(axis).length();
            let bound = offset * offset / (major_radius - radius) + 2. * radius * tilt;
            if !bound.is_finite() || bound > tol.linear {
                return Err(crate::OperationsError::Unsupported {
                    operation: "revolve",
                    reason: "partial ring revolution needs a meridian circle".into(),
                });
            }
        }
        (axis_origin + axis * along, major_radius, false)
    };
    let surface =
        remus_math::surfaces::ToroidalSurface::with_axis(torus_center, major_radius, radius, axis)
            .map_err(crate::OperationsError::Math)?;

    if is_full {
        // One doubly-periodic torus face, like `primitives::make_torus`: a
        // single seam vertex with two degenerate seam edges forming the
        // fundamental polygon a → b → a⁻¹ → b⁻¹.
        let seam = surface.evaluate(0.0, 0.0);
        let v0 = topo.add_vertex(Vertex::new(seam, tol.linear));
        let ea = topo.add_edge(Edge::new(v0, v0, EdgeCurve::Line));
        let eb = topo.add_edge(Edge::new(v0, v0, EdgeCurve::Line));
        let wid = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(ea, true),
                    OrientedEdge::new(eb, true),
                    OrientedEdge::new(ea, false),
                    OrientedEdge::new(eb, false),
                ],
                true,
            )
            .map_err(crate::OperationsError::Topology)?,
        );
        let face_id = topo.add_face(Face::new(wid, vec![], FaceSurface::Torus(surface)));
        let shell_id =
            topo.add_shell(Shell::new(vec![face_id]).map_err(crate::OperationsError::Topology)?);
        return Ok(Some(topo.add_solid(Solid::new(shell_id, vec![]))));
    }

    // Partial turn: the input circle bounds the start; its rotated copy bounds
    // the end; the seam is the arc the profile vertex sweeps (an axis-centred
    // `Circle3D` arc whose CCW start→end span is exactly `angle`).
    let (t0, t1) = crate::authoritative_edge_domain(edge, "partial torus start rim")?;
    let p0 = topo.vertex(profile_vid)?.point();
    let (seam_r, seam_z) = radial_axial(p0, axis_origin, axis);
    if seam_r < tol.linear || (horn && seam_r <= topo.vertex(profile_vid)?.tolerance()) {
        // A horn seam must resolve the axis outside the vertex's
        // tolerance ball. Chording it would lose material.
        return if horn {
            Err(partial_horn_refusal("the profile vertex lies on the pole"))
        } else {
            Ok(None)
        };
    }
    let p1 = rotate_point(p0, axis_origin, axis, angle);
    let vertex_tol = topo.vertex(profile_vid)?.tolerance();
    if horn && (p1 - p0).length() <= 2. * vertex_tol {
        return Err(partial_horn_refusal("unresolved seam endpoints"));
    }
    let v1 = topo.add_vertex(Vertex::new(p1, vertex_tol));
    let end_center = rotate_point(center, axis_origin, axis, angle);
    let end_normal = rotate_vec(circ_normal, axis, angle);
    let end_circle = remus_math::curves::Circle3D::new(end_center, end_normal, radius)
        .map_err(crate::OperationsError::Math)?;
    let end_eid = add_certified_full_circle_edge(topo, v1, end_circle, "partial torus end rim")?;
    let seam_circle = remus_math::curves::Circle3D::new(axis_origin + axis * seam_z, axis, seam_r)
        .map_err(crate::OperationsError::Math)?;
    let seam_start = seam_circle.project(p0);
    let seam_eid = add_certified_circle_edge(
        topo,
        profile_vid,
        v1,
        seam_circle,
        (seam_start, seam_start + angle),
        rotate_point(p0, axis_origin, axis, angle / 2.0),
        "partial torus sweep seam",
    )?;

    // Wind each disc CCW about its outward normal. The input edge can
    // traverse its circle with decreasing parameters, while the generated
    // end rim always has an increasing trim.
    let sweep0 = axis
        .cross(center - torus_center)
        .normalize()
        .map_err(crate::OperationsError::Math)?;
    let start_normal = -sweep0;
    let final_normal = rotate_vec(sweep0, axis, angle);
    let start_fwd = (circ_normal.dot(start_normal) > 0.0) == (t1 > t0);
    let end_fwd = end_normal.dot(final_normal) > 0.0;

    // The ring torus has an outward natural normal. Its boundary must
    // traverse each shared rim opposite the disc, for either profile winding.
    let wall_wire = Wire::new(
        vec![
            OrientedEdge::new(profile_eid, !start_fwd),
            OrientedEdge::new(seam_eid, true),
            OrientedEdge::new(end_eid, !end_fwd),
            OrientedEdge::new(seam_eid, false),
        ],
        true,
    )
    .map_err(crate::OperationsError::Topology)?;
    let wall_wid = topo.add_wire(wall_wire);
    let mut faces = Vec::with_capacity(3);
    faces.push(topo.add_face(Face::new(wall_wid, vec![], FaceSurface::Torus(surface))));

    let start_wire = Wire::new(vec![OrientedEdge::new(profile_eid, start_fwd)], true)
        .map_err(crate::OperationsError::Topology)?;
    let start_wid = topo.add_wire(start_wire);
    faces.push(topo.add_face(Face::new(
        start_wid,
        vec![],
        FaceSurface::Plane {
            normal: start_normal,
            d: dot_normal_point(start_normal, p0),
        },
    )));
    let end_wire = Wire::new(vec![OrientedEdge::new(end_eid, end_fwd)], true)
        .map_err(crate::OperationsError::Topology)?;
    let end_wid = topo.add_wire(end_wire);
    faces.push(topo.add_face(Face::new(
        end_wid,
        vec![],
        FaceSurface::Plane {
            normal: final_normal,
            d: dot_normal_point(final_normal, p1),
        },
    )));

    let shell_id = topo.add_shell(Shell::new(faces).map_err(crate::OperationsError::Topology)?);
    Ok(Some(topo.add_solid(Solid::new(shell_id, vec![]))))
}

/// A partial turn of a circle tangent to its axis that cannot be built as
/// an exact horn wedge. Its chorded revolution would silently lose material.
fn partial_horn_refusal(why: &str) -> crate::OperationsError {
    crate::OperationsError::Unsupported {
        operation: "revolve",
        reason: format!("partial revolution of a circle tangent to the axis: {why}"),
    }
}

/// Use the same traversal samples for the cap normal and the radial chart.
/// The polygon of vertices alone can have the opposite winding when an arc
/// spans more than half a circle, or no winding for a two-edge profile.
fn profile_winding_samples(
    topo: &Topology,
    oriented: &[OrientedEdge],
) -> Result<Vec<Point3>, crate::OperationsError> {
    let mut pts: Vec<Point3> = Vec::with_capacity(oriented.len() * 4);
    for oe in oriented {
        let edge = topo.edge(oe.edge())?;
        let ns = topo.vertex(edge.start())?.point();
        let ne = topo.vertex(edge.end())?.point();
        pts.push(if oe.is_forward() { ns } else { ne });
        if !matches!(edge.curve(), EdgeCurve::Line) {
            let curve = edge.curve();
            let (t0, t1) =
                crate::authoritative_edge_domain(edge, "revolve profile winding sampling")?;
            // Sample in the curve's NATURAL direction, then reverse to traversal
            // order — sampling from traversal endpoints picks the CCW complement
            // of a reversed arc.
            let mut interior: Vec<Point3> = [0.25, 0.5, 0.75]
                .iter()
                .map(|f| curve.evaluate_with_endpoints((t1 - t0).mul_add(*f, t0), ns, ne))
                .collect();
            if !oe.is_forward() {
                interior.reverse();
            }
            pts.extend(interior);
        }
    }

    Ok(pts)
}

/// Traversal winding in the (radial, axial) chart about `axis`, or `None`
/// for a degenerate loop ([`meridian::signed_area`]).
/// Use the farthest-off-axis sample for the radial basis, matching
/// [`try_analytic_full_revolution`].
fn profile_chart_is_ccw(
    topo: &Topology,
    oriented: &[OrientedEdge],
    pts: &[Point3],
    axis_origin: Point3,
    axis: Vec3,
) -> Result<Option<bool>, crate::OperationsError> {
    let mut e_r: Option<Vec3> = None;
    let mut best_r = 0.0_f64;
    for &p in pts {
        let v = p - axis_origin;
        let radial = v - axis * v.dot(axis);
        let r = radial.length();
        if r > best_r {
            best_r = r;
            e_r = radial.normalize().ok();
        }
    }
    let Some(e_r) = e_r else {
        return Ok(None); // the whole profile is on the axis
    };
    Ok(meridian::signed_area(topo, oriented, e_r.cross(axis))?.turns_ccw())
}

/// Revolve a face around an axis to produce a solid of revolution.
///
/// The profile surface may be planar or curved — only its boundary is used. A
/// full revolution (2π) has no caps, so it accepts any boundary; a partial
/// revolution closes its ends with planar caps and therefore requires a planar
/// profile boundary.
///
/// # Parameters
///
/// - `face` — a face whose outer wire defines the profile
/// - `axis_origin` — a point on the rotation axis
/// - `axis_direction` — direction of the rotation axis (will be normalized)
/// - `angle_radians` — rotation angle in radians, must be in (0, 2π]
///
/// When the input face has inner wires (holes), they are propagated:
/// inner wire edges generate inward-facing revolution surfaces, and
/// start/end cap faces include the inner wires as holes.
///
/// # Errors
///
/// Returns an error if the axis is zero-length, the angle is out of range, or a
/// partial revolution is requested for a non-planar profile boundary. A full
/// turn of a spline meridian closed by a chord is refused if the kernel
/// cannot preserve the meridian. A planar profile whose line and arc
/// boundaries are proven to cross or retrace each other, or with a hole
/// reaching outside its outline, is invalid input. A planar profile not
/// proven on one side of the axis (of the line nearest the axis, where its
/// plane does not hold it) would sweep through itself and is refused, as is
/// one that rises along the axis by no more than the linear tolerance.
pub fn revolve(
    topo: &mut Topology,
    face: FaceId,
    axis_origin: Point3,
    axis_direction: Vec3,
    angle_radians: f64,
) -> Result<SolidId, crate::OperationsError> {
    revolve_with_options(
        topo,
        face,
        axis_origin,
        axis_direction,
        angle_radians,
        RevolveOptions::new(),
    )
}

/// What a partial turn makes of a profile's corners on the axis
/// ([`RevolveOptions::axis_corners`]).
///
/// Both layouts bound the same solid with different faces, edges and
/// vertices. A caller that finds faces again by what they measure keeps one
/// layout for the life of a feature.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum AxisCorners {
    /// Every ring of the sweep has its own copy of a corner on the axis. The
    /// copies are joined by arcs of no length, and an edge along the axis
    /// sweeps NURBS bands of no area. A sphere wedge keeps one vertex at its
    /// pole all the same.
    ///
    /// A conical wall whose profile edge starts on the axis can come out
    /// turned inside out, and the solid then measures wrong. This layout keeps
    /// it so: turned the right way, the wall lists its vertices in another
    /// order, and references to it may no longer resolve.
    #[default]
    PerRing,
    /// A corner on the axis stays one vertex, and an edge along the axis one
    /// edge that the two caps share. This applies where the profile lies on
    /// one side of the axis, its holes stay clear of it, and each corner is
    /// within half the linear tolerance of it. Any other profile, and a full
    /// turn, is swept as with [`PerRing`](Self::PerRing), but every conical
    /// wall that starts on the axis faces out.
    Shared,
}

impl AxisCorners {
    /// Stable code: `"perRing"` or `"shared"`.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::PerRing => "perRing",
            Self::Shared => "shared",
        }
    }

    /// The layout with this [`code`](Self::code), if any.
    #[must_use]
    pub fn from_code(code: &str) -> Option<Self> {
        [Self::PerRing, Self::Shared]
            .into_iter()
            .find(|corners| corners.code() == code)
    }
}

/// Caller options of a revolve ([`revolve_with_options`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub struct RevolveOptions {
    /// The layout of a profile's corners on the axis of a partial turn.
    /// Defaults to one copy per ring.
    pub axis_corners: AxisCorners,
}

impl RevolveOptions {
    /// The default options: the contract of [`revolve`].
    #[must_use]
    pub const fn new() -> Self {
        Self {
            axis_corners: AxisCorners::PerRing,
        }
    }

    /// These options with `corners` as the layout of corners on the axis.
    #[must_use]
    pub const fn with_axis_corners(mut self, corners: AxisCorners) -> Self {
        self.axis_corners = corners;
        self
    }
}

/// [`revolve`] with caller options.
///
/// # Errors
///
/// As [`revolve`].
pub fn revolve_with_options(
    topo: &mut Topology,
    face: FaceId,
    axis_origin: Point3,
    axis_direction: Vec3,
    angle_radians: f64,
    options: RevolveOptions,
) -> Result<SolidId, crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        revolve_impl(
            topo,
            face,
            axis_origin,
            axis_direction,
            angle_radians,
            options.axis_corners,
        )
    })
}

/// A full-turn analytic revolution with construction-derived result history.
#[derive(Debug, Clone)]
pub struct RevolveEntityEvolution {
    /// The constructed solid.
    pub solid: SolidId,
    /// Every revolved face is generated from the profile face.
    pub faces: crate::evolution::EvolutionMap,
    /// Reused profile seams/vertices and newly generated circular rims.
    pub boundary: crate::boundary_evolution::BoundaryEvolution,
    /// Claims checked against the actual result face, edge and vertex sets.
    pub completeness: crate::boundary_evolution::EntityCompletenessReport,
}

/// Revolve a planar, hole-free straight-edge radial profile through a full turn
/// and retain its exact construction identities.
///
/// This additive history path shares the analytic builder and allocation order
/// with [`revolve`]. Existing profile seam edges and vertices are modified into
/// themselves; the new circular rims and faces are generated from the profile
/// face. No geometric matching or output ordering supplies an identity. Partial
/// turns, curved or holed profiles, and profiles outside the analytic radial
/// construction refuse transactionally. The legacy operation keeps its broader
/// geometry domain.
///
/// # Errors
///
/// Returns an input error for invalid axis/angle or a profile proven to
/// cross itself, a typed unsupported error outside the declared history
/// domain, or the construction/validation error.
pub fn revolve_with_entity_evolution(
    topo: &mut Topology,
    face: FaceId,
    axis_origin: Point3,
    axis_direction: Vec3,
    angle_radians: f64,
) -> Result<RevolveEntityEvolution, crate::OperationsError> {
    use crate::boundary_evolution::{
        BoundaryEvent, BoundaryEvolution, completeness_for_result_solids, require_accounted,
    };
    use crate::evolution::EvolutionMap;

    remus_topology::transaction::run_transacted(topo, |topo| {
        let tolerance = Tolerance::new();
        if !angle_radians.is_finite()
            || angle_radians <= 0.0
            || angle_radians > 2.0f64.mul_add(PI, tolerance.angular)
            || !axis_direction.length_squared().is_finite()
            || tolerance.approx_eq(axis_direction.length_squared(), 0.0)
            || ![axis_origin.x(), axis_origin.y(), axis_origin.z()]
                .iter()
                .all(|value| value.is_finite())
        {
            return Err(crate::OperationsError::InvalidInput {
                reason: "journaled revolve requires a finite axis and an angle in (0, 2π]".into(),
            });
        }
        let axis = axis_direction.normalize()?;
        let unsupported = || crate::OperationsError::Unsupported {
            operation: "revolve_with_entity_evolution",
            reason: "history requires a full-turn planar hole-free straight-edge radial profile"
                .into(),
        };
        let full = angle_radians >= 2.0f64.mul_add(PI, -tolerance.angular);
        // A full-turn planar hole-free straight-edge profile is in the
        // declared domain whatever the planner reads from it: one proven to
        // cross itself (a bowtie whose lobes cancel to zero area included)
        // is invalid input, as on the legacy entry. Lines are read from
        // their vertices, so no domain needs normalizing first.
        if full && straight_planar_hole_free(topo, face)? {
            refuse_crossing_profile(topo, face, tolerance.linear)?;
        }
        let Some(plan) =
            analytic_full_revolution_plan(topo, face, axis_origin, axis, axis_direction, full)?
        else {
            return Err(unsupported());
        };
        if plan.profile.iter().any(|edge| {
            topo.edge(edge.edge)
                .is_ok_and(|data| !matches!(data.curve(), EdgeCurve::Line))
        }) {
            return Err(unsupported());
        }
        for edge in &plan.profile {
            crate::normalize_legacy_edge_domain(topo, edge.edge, "revolve raw profile edge")?;
        }
        let mut record = RevolveConstruction::default();
        let solid = build_analytic_revolution_recorded(
            topo,
            plan.origin,
            axis,
            plan.radial,
            plan.ccw,
            &plan.profile,
            Some(&mut record),
        )?;
        let report = crate::validate::validate_solid(topo, solid)?;
        if !report.is_valid() {
            return Err(crate::OperationsError::BodyValidationFailed {
                body_class: "solid",
                error_count: report.error_count(),
            });
        }
        let mut faces = EvolutionMap::exact();
        for result in record.faces {
            faces.add_generated(face.index(), result.index());
        }
        let mut boundary = BoundaryEvolution::default();
        for edge in record.rims {
            boundary.edges.insert(
                edge.index(),
                BoundaryEvent::Generated {
                    faces: vec![face.index()],
                },
            );
        }
        for edge in record.seams {
            boundary
                .edges
                .insert(edge.index(), BoundaryEvent::Modified { from: edge.index() });
        }
        for vertex in record.vertices {
            boundary.vertices.insert(
                vertex.index(),
                BoundaryEvent::Modified {
                    from: vertex.index(),
                },
            );
        }
        let completeness = completeness_for_result_solids(topo, &faces, &boundary, &[solid])?;
        require_accounted("revolve", &completeness)?;
        Ok(RevolveEntityEvolution {
            solid,
            faces,
            boundary,
            completeness,
        })
    })
}

/// Holes that cross, or lie outside the outline, leave the nesting
/// uncertified; a nested profile is refused as unsupported. Either refusal
/// yields to a proof that the boundary bounds no region, read on the trims
/// the construction would normalize (the caller's transaction rolls them
/// back). Without that proof, or with domains that cannot be normalized,
/// the refusal stands.
fn invalid_or_refusal(
    topo: &mut Topology,
    face: FaceId,
    refusal: crate::OperationsError,
) -> crate::OperationsError {
    if !matches!(refusal, crate::OperationsError::Unsupported { .. }) {
        return refusal;
    }
    let Ok(data) = topo.face(face) else {
        return refusal;
    };
    let wires: Vec<_> = std::iter::once(data.outer_wire())
        .chain(data.inner_wires().iter().copied())
        .collect();
    let mut edges = Vec::new();
    for wire in wires {
        let Ok(wire) = topo.wire(wire) else {
            return refusal;
        };
        edges.extend(wire.edges().iter().map(OrientedEdge::edge));
    }
    for edge in edges {
        if crate::normalize_legacy_edge_domain(topo, edge, "revolve raw profile edge").is_err() {
            return refusal;
        }
    }
    match refuse_crossing_profile(topo, face, Tolerance::new().linear) {
        Err(invalid @ crate::OperationsError::InvalidInput { .. }) => invalid,
        Ok(()) | Err(_) => refusal,
    }
}

/// A planar face with no holes whose outline is lines alone: the history
/// entry's declared profile domain, before any planner reading.
fn straight_planar_hole_free(
    topo: &Topology,
    face: FaceId,
) -> Result<bool, crate::OperationsError> {
    let data = topo.face(face)?;
    if !matches!(data.surface(), FaceSurface::Plane { .. }) || !data.inner_wires().is_empty() {
        return Ok(false);
    }
    for oe in topo.wire(data.outer_wire())?.edges() {
        if !matches!(topo.edge(oe.edge())?.curve(), EdgeCurve::Line) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// A planar boundary proven to cross or retrace itself, or a hole reaching
/// outside the outline, bounds no region to sweep. Read on the
/// authoritative trims, before any path builds from them; contacts and
/// curves the check cannot resolve are left to the construction.
fn refuse_crossing_profile(
    topo: &Topology,
    face: FaceId,
    linear: f64,
) -> Result<(), crate::OperationsError> {
    match topo.face(face)?.surface() {
        FaceSurface::Plane { normal, .. } => crate::extrude::nesting::check_profile_boundaries(
            topo,
            face,
            *normal,
            linear,
            "revolve profile",
        ),
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => Ok(()),
    }
}

#[allow(clippy::too_many_lines)]
fn revolve_impl(
    topo: &mut Topology,
    face: FaceId,
    axis_origin: Point3,
    axis_direction: Vec3,
    angle_radians: f64,
    axis_corners: AxisCorners,
) -> Result<SolidId, crate::OperationsError> {
    if let Err(refusal) = crate::extrude::nesting::refuse_nested_profile(topo, face, "revolution") {
        return Err(invalid_or_refusal(topo, face, refusal));
    }
    let tol = Tolerance::new();

    if tol.approx_eq(axis_direction.length_squared(), 0.0) {
        return Err(crate::OperationsError::InvalidInput {
            reason: "revolve axis direction is zero-length".into(),
        });
    }
    let axis = axis_direction.normalize()?;

    if !angle_radians.is_finite()
        || angle_radians <= 0.0
        || angle_radians > 2.0f64.mul_add(PI, tol.angular)
    {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("revolve angle must be in (0, 2π], got {angle_radians}"),
        });
    }

    let is_full = angle_radians >= 2.0f64.mul_add(PI, -tol.angular);
    let angle = if is_full { 2.0 * PI } else { angle_radians };

    let face_data = topo.face(face)?;
    // A planar profile keeps its stored plane normal; a non-planar surface has
    // its profile normal derived from the boundary below. The gate that rejected
    // every non-planar face is gone.
    let stored_plane_normal = match face_data.surface() {
        FaceSurface::Plane { normal, .. } => Some(*normal),
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => None,
    };
    let input_wire_id = face_data.outer_wire();
    let inner_wire_ids: Vec<remus_topology::wire::WireId> = face_data.inner_wires().to_vec();

    let mut profile_edges = Vec::new();
    for wire_id in std::iter::once(input_wire_id).chain(inner_wire_ids.iter().copied()) {
        profile_edges.extend(topo.wire(wire_id)?.edges().iter().map(OrientedEdge::edge));
    }
    for &edge in &profile_edges {
        crate::normalize_legacy_edge_domain(topo, edge, "revolve raw profile edge")?;
    }
    let axis_origin = axis_origin_at_profile(topo, face, axis_origin, axis_direction)?;

    // A boundary in one plane is a plane profile, whatever surface carries it:
    // every check of one is asked of it here, once, on that plane.
    let wire_ids: Vec<_> = std::iter::once(input_wire_id)
        .chain(inner_wire_ids.iter().copied())
        .collect();
    let read_plane = if stored_plane_normal.is_some() {
        None
    } else {
        meridian::boundary_plane(topo, &wire_ids, axis_origin, axis)?
    };
    let plane_normal = stored_plane_normal.or_else(|| read_plane.map(|(normal, _)| normal));
    if let Some((normal, point)) = read_plane {
        let d = dot_normal_point(normal, point);
        let carrier = topo.face(face)?.surface().clone();
        topo.face_mut(face)?
            .set_surface(FaceSurface::Plane { normal, d });
        let checked = crate::extrude::nesting::refuse_nested_profile(topo, face, "revolution")
            .and_then(|()| refuse_crossing_profile(topo, face, tol.linear));
        topo.face_mut(face)?.set_surface(carrier);
        checked?;
    }

    // A curved edge on any loop needs its rotated copies on every ring of
    // the sweep, including the shared end-cap boundary: the meridians of a
    // torus or a sphere, or the edges of its own exact patches. Never sweep
    // the chord between its ends, unless the edge is a spline whose path that
    // is: it is a line then, here and below.
    let mut has_curve = false;
    let mut has_patch = false;
    let mut has_pole = false;
    // Faces of a profile of lines and of arcs clear of the axis keep the
    // layout the caller names, as saved references read them. Beside any other
    // side, none was ever swept as drawn, and each wall faces out.
    let mut walls = axis_corners;
    for edge_id in profile_edges {
        let edge = topo.edge(edge_id)?;
        if matches!(edge.curve(), EdgeCurve::Line) {
            continue;
        }
        if meridian::straight(topo, edge, axis_origin, axis)? {
            walls = AxisCorners::Shared;
            continue;
        }
        has_curve = true;
        let arc = torus_meridian(topo, edge, true, axis_origin, axis, axis_direction);
        if arc.as_ref().is_none_or(|arc| {
            let reach = radial_axial(arc.circle.center(), axis_origin, axis).0;
            arc.sphere.is_none() && reach <= arc.circle.radius()
        }) {
            walls = AxisCorners::Shared;
        }
        if arc.is_none() {
            has_patch = true;
            for end in [edge.start(), edge.end()] {
                let (radius, _) = radial_axial(topo.vertex(end)?.point(), axis_origin, axis);
                has_pole |= radius < tol.linear;
            }
        }
    }
    refuse_crossing_profile(topo, face, tol.linear)?;
    if let Some(normal) = plane_normal {
        meridian::refuse_crossing_curves(topo, &wire_ids, normal, axis_origin, axis)?;
    } else if has_patch {
        // Only a plane profile is known not to sweep through itself.
        return Err(meridian::refusal(
            "a curved profile boundary that lies in no plane",
        ));
    }
    if !is_full && has_patch && holds_sphere_meridian(topo, face, axis_origin, axis_direction)? {
        // A spherical meridian that is no certified one is not carried.
        return Err(sphere_meridian_refusal());
    }

    // Fast exact path: a revolution of a single circular profile that clears
    // the axis (or touches it on a qualified full turn) is a torus
    // (full turn: one doubly-periodic face; partial turn:
    // one trimmed band + two disc caps). Build it analytically instead of
    // faceting the circle into chords, which undershoots the analytic volume
    // by ~2% (gh #968).
    if let Some(solid) =
        try_circle_revolution_torus(topo, face, axis_origin, axis, angle_radians, is_full)?
    {
        return Ok(solid);
    }

    // Fast exact path: a full revolution of a fully-analytic profile builds one
    // periodic face per profile edge (cylinder/cone/torus walls + planar disc
    // caps), matching the primitives — instead of the segmented NURBS bands.
    if let Some(solid) =
        try_analytic_full_revolution(topo, face, axis_origin, axis, axis_direction, is_full)?
    {
        return Ok(solid);
    }

    // Preserve complete polar meridians before the segmented fallback
    // replaces their arcs with endpoint chords.
    if is_full && let Some(solid) = polar::try_segment(topo, face, axis_origin, axis_direction)? {
        return Ok(solid);
    }
    if is_full && holds_sphere_meridian(topo, face, axis_origin, axis_direction)? {
        if !inner_wire_ids.is_empty()
            && let Some(solid) =
                try_holed_sphere_revolution(topo, face, axis_origin, axis, axis_direction)?
        {
            return Ok(solid);
        }
        // The exact paths declined a spherical meridian: a cap's centre
        // unresolved at this placement, a hole or another part of the
        // profile they cannot build. The segmented fallback would sweep
        // the arc's chord into a cone and silently lose the dome's
        // material.
        return Err(sphere_meridian_refusal());
    }
    if is_full
        && inner_wire_ids.is_empty()
        && polar::spline_meridian(topo, topo.wire(input_wire_id)?.edges())?
    {
        // The segmented fallback would revolve chords instead of the
        // supplied spline and could silently turn a dome into a cone.
        return Err(crate::OperationsError::Unsupported {
            operation: "revolve",
            reason: "cannot preserve the full spline meridian".into(),
        });
    }

    // Profile-plane normal for cap orientation and side-face winding. A planar
    // profile keeps its stored normal, corrected to the CCW convention (the
    // outer wire may be CW-wound, e.g. from brepjs). A non-planar surface
    // derives the normal from the boundary's Newell normal. Partial revolutions
    // close the ends with planar caps, so a non-planar boundary is only allowed
    // for a full revolution.
    let wire_positions: Vec<Point3> = {
        let wire = topo.wire(input_wire_id)?;
        let oes: Vec<_> = wire.edges().to_vec();
        oes.iter()
            .map(|oe| -> Result<Point3, crate::OperationsError> {
                let edge = topo.edge(oe.edge())?;
                let vid = if oe.is_forward() {
                    edge.start()
                } else {
                    edge.end()
                };
                Ok(topo.vertex(vid)?.point())
            })
            .collect::<Result<_, _>>()?
    };
    let oriented = topo.wire(input_wire_id)?.edges();
    let samples = profile_winding_samples(topo, oriented)?;
    // A full turn of material on both sides of an in-plane axis sweeps
    // overlapping interiors. Two opposite witnesses suffice for rejection.
    // In particular an arc can bow across the axis between two poles even
    // when its chord lies on the axis. Absence of a witness proves nothing.
    if is_full
        && let FaceSurface::Plane { normal, d } = topo.face(face)?.surface()
        && normal.dot(axis).abs() <= 8. * f64::EPSILON
        && (dot_normal_point(*normal, axis_origin) - *d).abs() <= tol.linear
    {
        let radial = axis.cross(*normal);
        let (mut negative, mut positive) = (false, false);
        let mut consider = |p: Point3| {
            let delta = p - axis_origin;
            let signed = radial.dot(delta);
            let uncertainty = 32. * f64::EPSILON * delta.length();
            if normal.dot(delta).abs() <= tol.linear + uncertainty {
                negative |= signed < -tol.linear - uncertainty;
                positive |= signed > tol.linear + uncertainty;
            }
        };
        for &p in &samples {
            consider(p);
        }
        // The extremal signed radii of a circular arc can lie between
        // winding samples. Lift each stationary phase into the actual
        // trim, independent of traversal and of its whole-turn offset.
        for oe in oriented {
            let edge = topo.edge(oe.edge())?;
            if let EdgeCurve::Circle(c) = edge.curve() {
                let (a, b) = crate::authoritative_edge_domain(edge, "revolve profile extrema")?;
                let phase = radial.dot(c.v_axis()).atan2(radial.dot(c.u_axis()));
                for t in [phase, phase + PI] {
                    if (t - a.min(b)).rem_euclid(2. * PI) <= (b - a).abs() {
                        consider(c.evaluate(t));
                    }
                }
            }
        }
        if negative && positive {
            return Err(crate::OperationsError::InvalidInput {
                reason: "the profile crosses the axis of a full revolution".into(),
            });
        }
    }
    let input_normal = if let Some(normal) = plane_normal {
        let area = meridian::signed_area(topo, oriented, normal)?;
        if has_curve && area.turns_ccw().is_none() {
            return Err(meridian::refusal(
                "a curved profile whose winding is unresolved",
            ));
        }
        if area.value < 0.0 { -normal } else { normal }
    } else if !is_full && wire_positions.len() < 3 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "partial revolve of a non-planar profile requires a polygonal boundary".into(),
        });
    } else {
        // A full revolution has no caps, so the profile normal is unused;
        // accept any boundary, falling back to the axis when degenerate. A
        // partial one closes its ends with bilinear/Coons caps, whose
        // boundary iso-curves are exactly the ring chords.
        let about = samples[0];
        let area = (0..samples.len()).fold(Vec3::new(0.0, 0.0, 0.0), |area, i| {
            let next = samples[(i + 1) % samples.len()];
            area + (samples[i] - about).cross(next - about)
        });
        if is_full {
            area.normalize().unwrap_or(axis)
        } else {
            area.normalize()?
        }
    };

    // Whether the end caps can be exact planes. Decided from the boundary
    // itself: the stored surface may be non-planar while the boundary ring is
    // planar (a sphere patch on a planar ring).
    // They then lie half way between the farthest corners and edges on either
    // side of the profile's plane, so that no corner decides where.
    let scale = wire_positions
        .iter()
        .map(|p| (*p - wire_positions[0]).length())
        .fold(0.0, f64::max);
    let (caps_planar, cap_point) = if is_full {
        (true, wire_positions[0])
    } else {
        let middle = meridian::middle(topo, &wire_ids, input_normal, axis_origin, axis)?;
        // Of the corners from one another: a wire of one edge has one.
        let (low, high) = wire_positions
            .iter()
            .map(|p| (*p - wire_positions[0]).dot(input_normal))
            .fold((0.0_f64, 0.0_f64), |(a, b), d| (a.min(d), b.max(d)));
        ((high - low) / 2.0 <= PLANARITY_REL_TOL * scale, middle)
    };

    if !is_full {
        if caps_planar {
            let cap_tolerance = (PLANARITY_REL_TOL * scale).max(tol.linear);
            validate_cap_wires_planar(
                topo,
                std::iter::once(input_wire_id).chain(inner_wire_ids.iter().copied()),
                cap_point,
                input_normal,
                cap_tolerance,
            )?;
        } else {
            if !inner_wire_ids.is_empty() {
                return Err(crate::OperationsError::InvalidInput {
                    reason: "partial revolve of a non-planar profile boundary with holes \
                             is not supported"
                        .into(),
                });
            }
            for oe in topo.wire(input_wire_id)?.edges() {
                if !matches!(
                    topo.edge(oe.edge())?.curve(),
                    remus_topology::edge::EdgeCurve::Line
                ) {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: "partial revolve of a non-planar profile boundary with \
                                 curved edges is not supported"
                            .into(),
                    });
                }
            }
        }
    }

    // The sweep runs in +θ = axis × e_r, so a profile whose traversal is CCW in
    // the (radial, axial) chart faces AGAINST it and revolves into an inward
    // solid — consistently wound, but with every normal inverted, which every
    // downstream orientation test then rejects (the shell classifies as a hole).
    // `try_analytic_full_revolution` derives each face's material-outward side
    // from this same shoelace sign; the segmented path builds faces straight
    // from traversal order, so normalize the traversal itself instead. A plane
    // profile moves along its CCW normal or against it as a whole; the chart
    // answers for any other, and a degenerate one leaves the traversal alone.
    let planar = plane_normal.is_some();
    let flip_traversal = if planar {
        !meridian::side(topo, &wire_ids, input_normal, axis_origin, axis)?
    } else {
        profile_chart_is_ccw(topo, oriented, &samples, axis_origin, axis)?.unwrap_or(false)
    };
    let input_normal = if flip_traversal {
        -input_normal
    } else {
        input_normal
    };

    // A sweep that meets its axis can keep each point on the axis one vertex,
    // and each edge along the axis one edge, on every ring: a sphere wedge, a
    // cone sector or a patch that ends there then meets its pole at a vertex
    // between two meridians, with no zero-length sweep arc there, and the caps
    // meet along the axis with no zero-area band between them. A sphere wedge
    // and a patch can have no other layout; elsewhere the caller asks for it.
    let shares = if is_full {
        has_patch
    } else {
        has_pole || axis_corners == AxisCorners::Shared
    };
    let collapse_axis = (has_curve
        && holds_sphere_meridian(topo, face, axis_origin, axis_direction)?)
        || (shares
            && caps_planar
            && meets_axis_on_one_side(topo, face, &samples, input_normal, axis_origin, axis)?);
    let (num_segs, seg_angle) = arc_segmentation(angle);
    let num_boundaries = if is_full { num_segs } else { num_segs + 1 };

    let revolve_wire = |topo: &mut Topology,
                        wire_id: remus_topology::wire::WireId|
     -> Result<WireRevolveData, crate::OperationsError> {
        let wire = topo.wire(wire_id)?;
        let original_oriented: Vec<_> = wire.edges().to_vec();

        // A hole must run opposite the normalized outer loop, regardless of
        // its supplied winding. Its wall then uses the same traversal rule.
        let flip_traversal = if (has_curve || planar) && wire_id != input_wire_id {
            if planar {
                meridian::signed_area(topo, &original_oriented, input_normal)?
                    .turns_ccw()
                    .ok_or_else(|| meridian::refusal("a hole whose winding is unresolved"))?
            } else {
                let points = profile_winding_samples(topo, &original_oriented)?;
                // The outer loop was normalized to clockwise in the radial
                // chart. A full turn has no cap normal, and a complete circle
                // on a spline plane may have only one stored vertex.
                !profile_chart_is_ccw(topo, &original_oriented, &points, axis_origin, axis)?
                    .ok_or_else(|| meridian::refusal("unresolved meridian hole winding"))?
            }
        } else {
            flip_traversal
        };

        // A whole meridian has a single sweep seam used in both directions.
        // Sweep the point on the meridian, not the nearby vertex that
        // bounds its trim. The vertex ball only qualifies the two ends
        // of each seam segment, not its interior on the torus.
        let seam_point = if has_curve && original_oriented.len() == 1 {
            let edge = topo.edge(original_oriented[0].edge())?;
            if edge.is_closed() {
                torus_meridian(topo, edge, true, axis_origin, axis, axis_direction)
                    .map(|arc| arc.circle.evaluate(arc.range.0))
            } else {
                None
            }
        } else {
            None
        };
        let ordered: Vec<OrientedEdge> = if flip_traversal {
            original_oriented
                .iter()
                .rev()
                .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                .collect()
        } else {
            original_oriented
        };
        let mut input_oriented = Vec::with_capacity(ordered.len());
        let mut pieces = Vec::with_capacity(ordered.len());
        for oe in ordered {
            let edge = topo.edge(oe.edge())?;
            if matches!(edge.curve(), EdgeCurve::Line)
                || torus_meridian(topo, edge, true, axis_origin, axis, axis_direction).is_some()
            {
                input_oriented.push(oe);
                pieces.push(None);
                continue;
            }
            if let Some(oe) = meridian::evened(topo, oe, axis_origin, axis)? {
                input_oriented.push(oe);
                pieces.push(None);
                continue;
            }
            for (use_, piece) in meridian::pieces(topo, oe, axis_origin, axis)? {
                let closes = |on: bool| !on || collapse_axis;
                if !piece.poles().into_iter().all(closes) {
                    return Err(meridian::refusal(
                        "a curved meridian ends on the axis of a profile on both sides of it",
                    ));
                }
                input_oriented.push(use_);
                pieces.push(Some(piece));
            }
        }
        let n = input_oriented.len();

        let mut input_verts: Vec<VertexId> = Vec::with_capacity(n);
        for oe in &input_oriented {
            let edge = topo.edge(oe.edge())?;
            let vid = if oe.is_forward() {
                edge.start()
            } else {
                edge.end()
            };
            input_verts.push(vid);
        }

        let mut ring_verts: Vec<Vec<VertexId>> = Vec::with_capacity(num_boundaries);
        ring_verts.push(input_verts);

        for k in 1..num_boundaries {
            #[allow(clippy::cast_precision_loss)]
            let theta = seg_angle * (k as f64);
            let mut ring = Vec::with_capacity(n);
            for &vid in &ring_verts[0] {
                // Rigid rotation preserves the source vertex's tolerance ball.
                let vertex = topo.vertex(vid)?;
                if collapse_axis && radial_axial(vertex.point(), axis_origin, axis).0 < tol.linear {
                    ring.push(vid);
                    continue;
                }
                let rotated = rotate_point(vertex.point(), axis_origin, axis, theta);
                ring.push(topo.add_vertex(Vertex::new(rotated, vertex.tolerance())));
            }
            ring_verts.push(ring);
        }

        let mut arc_edges: Vec<Vec<Option<remus_topology::edge::EdgeId>>> =
            Vec::with_capacity(num_segs);

        // A latitude bounding a spherical meridian's band sweeps an exact
        // circle, so the sphere's trim is read on circles alone. So does every
        // rim beside patches, for the flat faces that end there.
        let mut circle_rim = vec![has_patch; n];
        if has_curve && !has_patch {
            for (i, oe) in input_oriented.iter().enumerate() {
                if torus_meridian(
                    topo,
                    topo.edge(oe.edge())?,
                    oe.is_forward(),
                    axis_origin,
                    axis,
                    axis_direction,
                )
                .is_some_and(|arc| arc.sphere.is_some())
                {
                    circle_rim[i] = true;
                    circle_rim[(i + 1) % n] = true;
                }
            }
        }

        // Beside a patch, a rim is where the sides that meet there end, half
        // way where two curves end apart: a corner holds each, not both to one
        // another. An edge states no more than its corner does, so where that is
        // farther from either side than stated the rim is the corner's own,
        // which no side ends farther from.
        let mut rims: Vec<Option<Point3>> = Vec::with_capacity(n);
        for i in 0..n {
            let before = (i + n - 1) % n;
            if pieces[i].is_none() && pieces[before].is_none() {
                rims.push(None);
                continue;
            }
            let side = |i: usize| meridian::Side::read(topo, input_oriented[i], pieces[i].as_ref());
            let sides = [side(before)?, side(i)?];
            let corner = topo.vertex(ring_verts[0][i])?;
            let stated = corner.tolerance().max(tol.linear);
            let corner = corner.point();
            let ends = [
                sides[0].ends().map(|ends| ends[1]),
                sides[1].ends().map(|ends| ends[0]),
            ];
            if radial_axial(corner, axis_origin, axis).0 < tol.linear {
                rims.push(None);
                continue;
            }
            let far = |end: &Point3| (*end - corner).length() > stated;
            if ends.iter().flatten().any(far) {
                return Err(meridian::refusal(
                    "a side that ends farther from a corner than it states",
                ));
            }
            let between = match ends {
                [Some(a), Some(b)] => Some(a + (b - a) * 0.5),
                [end, None] | [None, end] => end,
            };
            let near = |at: &Point3| {
                sides
                    .iter()
                    .all(|side| side.distance(*at, corner) <= stated)
            };
            rims.push(between.filter(near).or(Some(corner)));
        }
        for seg in 0..num_segs {
            let next = next_ring_index(seg, num_segs, is_full);
            #[allow(clippy::cast_precision_loss)]
            let turned = seg_angle * seg as f64;
            let mut seg_edges = Vec::with_capacity(n);
            for (i, (&start_vid, &end_vid)) in
                ring_verts[seg].iter().zip(&ring_verts[next]).enumerate()
            {
                if start_vid == end_vid {
                    seg_edges.push(None);
                    continue;
                }
                let start_pos = topo.vertex(start_vid)?.point();
                let end_pos = topo.vertex(end_vid)?.point();
                let (radius, _) = radial_axial(start_pos, axis_origin, axis);
                if circle_rim[i] && radius >= tol.linear {
                    let start_pos = rims[i].map_or(start_pos, |end| {
                        rotate_point(end, axis_origin, axis, turned)
                    });
                    let (radius, z) = radial_axial(start_pos, axis_origin, axis);
                    let rim =
                        remus_math::curves::Circle3D::new(axis_origin + axis * z, axis, radius)?;
                    let start = rim.project(start_pos);
                    seg_edges.push(Some(add_certified_circle_edge(
                        topo,
                        start_vid,
                        end_vid,
                        rim,
                        (start, start + seg_angle),
                        rotate_point(start_pos, axis_origin, axis, seg_angle / 2.0),
                        "revolve latitude",
                    )?));
                    continue;
                }
                if let Some(point) = seam_point {
                    let start_pos = rotate_point(point, axis_origin, axis, turned);
                    let (radius, z) = radial_axial(start_pos, axis_origin, axis);
                    let seam =
                        remus_math::curves::Circle3D::new(axis_origin + axis * z, axis, radius)?;
                    let start = seam.project(start_pos);
                    seg_edges.push(Some(add_certified_circle_edge(
                        topo,
                        start_vid,
                        end_vid,
                        seam,
                        (start, start + seg_angle),
                        rotate_point(start_pos, axis_origin, axis, seg_angle / 2.0),
                        "partial torus sweep seam",
                    )?));
                    continue;
                }
                let curve = make_arc_curve(start_pos, end_pos, axis_origin, axis, seg_angle)?;
                seg_edges.push(Some(add_certified_sweep_arc_edge(
                    topo,
                    start_vid,
                    end_vid,
                    curve,
                    rotate_point(start_pos, axis_origin, axis, seg_angle / 2.0),
                )?));
            }
            arc_edges.push(seg_edges);
        }

        let input_edge_ids: Vec<_> = input_oriented
            .iter()
            .map(remus_topology::wire::OrientedEdge::edge)
            .collect();

        let mut ring_edges: Vec<Vec<remus_topology::edge::EdgeId>> =
            Vec::with_capacity(num_boundaries);
        let mut on_axis = vec![false; n];
        for (i, oe) in input_oriented.iter().enumerate() {
            let edge = topo.edge(oe.edge())?;
            on_axis[i] = collapse_axis
                && matches!(edge.curve(), EdgeCurve::Line)
                && ring_verts[1..].iter().all(|ring| {
                    ring[i] == ring_verts[0][i] && ring[(i + 1) % n] == ring_verts[0][(i + 1) % n]
                });
        }
        ring_edges.push(input_edge_ids);

        for (k, ring) in ring_verts.iter().enumerate().skip(1) {
            #[allow(clippy::cast_precision_loss)]
            let theta = seg_angle * (k as f64);
            let mut edges = Vec::with_capacity(n);
            for (i, oe) in input_oriented.iter().enumerate() {
                let start = ring[i];
                let end = ring[(i + 1) % n];
                if on_axis[i] {
                    edges.push(oe.edge());
                    continue;
                }
                if let Some(piece) = &pieces[i] {
                    let turn = (axis_origin, axis);
                    edges.push(piece.turned_edge(topo, *oe, (start, end), turn, theta)?);
                } else if let Some(arc) = torus_meridian(
                    topo,
                    topo.edge(oe.edge())?,
                    oe.is_forward(),
                    axis_origin,
                    axis,
                    axis_direction,
                ) {
                    let c = arc.circle;
                    let rotated = remus_math::curves::Circle3D::with_axes(
                        rotate_point(c.center(), axis_origin, axis, theta),
                        rotate_vec(c.normal(), axis, theta),
                        c.radius(),
                        rotate_vec(c.u_axis(), axis, theta),
                        rotate_vec(c.v_axis(), axis, theta),
                    )?;
                    let mid = c.evaluate(f64::midpoint(arc.range.0, arc.range.1));
                    // A sphere meridian runs up its stored trim on the
                    // reversed circle: a half turn puts the last meridian on
                    // the first's circle, and the mesher reads a descending
                    // trim there as the rest of that circle.
                    let (rotated, range) = if arc.sphere.is_some() && arc.range.0 > arc.range.1 {
                        (rotated.reversed(), (-arc.range.0, -arc.range.1))
                    } else {
                        (rotated, arc.range)
                    };
                    edges.push(add_certified_circle_edge(
                        topo,
                        start,
                        end,
                        rotated,
                        range,
                        rotate_point(mid, axis_origin, axis, theta),
                        "revolve torus meridian",
                    )?);
                } else {
                    edges.push(topo.add_edge(Edge::new(start, end, EdgeCurve::Line)));
                }
            }
            ring_edges.push(edges);
        }

        Ok(WireRevolveData {
            ring_verts,
            arc_edges,
            ring_edges,
            on_axis,
            input_oriented,
            pieces,
            n,
        })
    };

    let outer = revolve_wire(topo, input_wire_id)?;

    let mut inner_data: Vec<WireRevolveData> = Vec::new();
    for &iw_id in &inner_wire_ids {
        inner_data.push(revolve_wire(topo, iw_id)?);
    }

    // Collect input positions for outer wire (needed for cap face normals).
    let input_positions: Vec<Point3> = outer.ring_verts[0]
        .iter()
        .map(|&vid| topo.vertex(vid).map(remus_topology::vertex::Vertex::point))
        .collect::<Result<_, _>>()?;

    let mut all_faces = Vec::new();

    // Start cap (bottom): reversed copy of the normalized input face.
    if !is_full {
        let reversed_edges: Vec<OrientedEdge> = outer
            .input_oriented
            .iter()
            .rev()
            .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
            .collect();

        // Create inner wire holes for the bottom cap.
        let mut bottom_inner_wires = Vec::new();
        for iwd in &inner_data {
            let inner_reversed: Vec<OrientedEdge> = iwd
                .input_oriented
                .iter()
                .rev()
                .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                .collect();
            let iw = Wire::new(inner_reversed, true).map_err(crate::OperationsError::Topology)?;
            bottom_inner_wires.push(topo.add_wire(iw));
        }

        let bottom_normal = -input_normal;
        let fid = if caps_planar {
            let wire = Wire::new(reversed_edges, true).map_err(crate::OperationsError::Topology)?;
            let wid = topo.add_wire(wire);
            let bottom_d = dot_normal_point(bottom_normal, cap_point);
            topo.add_face(Face::new(
                wid,
                bottom_inner_wires,
                FaceSurface::Plane {
                    normal: bottom_normal,
                    d: bottom_d,
                },
            ))
        } else {
            // Non-planar polygonal boundary: bilinear/Coons patch, exact on
            // the ring chords. Stored winding tracks the stored normal, so
            // when the patch normal opposes the cap's outward side the face
            // carries the forward wire with the reversal flag instead.
            let surf = crate::cap::nonplanar_ring_surface(&input_positions)?;
            let aligned = surf
                .normal(0.5, 0.5)
                .map(|nrm| nrm.dot(bottom_normal) > 0.0)
                .unwrap_or(true);
            let edges = if aligned {
                reversed_edges
            } else {
                outer.input_oriented.clone()
            };
            let wire = Wire::new(edges, true).map_err(crate::OperationsError::Topology)?;
            let wid = topo.add_wire(wire);
            let mut face = Face::new(wid, bottom_inner_wires, FaceSurface::Nurbs(surf));
            if !aligned {
                face.set_reversed(true);
            }
            topo.add_face(face)
        };
        all_faces.push((usize::MAX, fid));
    }

    // The effective boundary runs along the profile, then along the sweep.
    // Use the same analytic bands for meridians and straight hole walls.
    // The holes of a full turn of straight edges alone keep their ruled
    // carriers and the wire order that goes with them.
    for (index, data) in std::iter::once(&outer).chain(&inner_data).enumerate() {
        let inner = index != 0;
        let ruled = inner && !has_curve && is_full;
        for seg in 0..num_segs {
            let next = next_ring_index(seg, num_segs, is_full);

            for i in 0..data.n {
                let next_i = (i + 1) % data.n;
                if data.on_axis[i] {
                    // An edge along the axis sweeps no area.
                    continue;
                }

                let fwd_seg = data.runs_forward(seg, i);
                let fwd_next = data.runs_forward(next, i);

                // A corner that stays one vertex may lie off the axis by less
                // than the tolerance, to any side of it. The band is read as
                // closing on the axis there, whichever ring it is read on.
                let swept = |ring: usize, index: usize| -> Result<Point3, crate::OperationsError> {
                    let point = topo.vertex(data.ring_verts[ring][index])?.point();
                    let (radius, along) = radial_axial(point, axis_origin, axis);
                    let stays = walls == AxisCorners::Shared
                        && data.arc_edges[seg][index].is_none()
                        && radius > ANALYTIC_BAND_TOL_MM;
                    Ok(if stays {
                        axis_origin + axis * along
                    } else {
                        point
                    })
                };
                let (p0_start, p0_end) = (swept(seg, i)?, swept(next, i)?);
                let (p1_start, p1_end) = (swept(seg, next_i)?, swept(next, next_i)?);

                let oe = &data.input_oriented[i];
                let edge = topo.edge(oe.edge())?;
                let meridian = torus_meridian(
                    topo,
                    edge,
                    oe.is_forward(),
                    axis_origin,
                    axis,
                    axis_direction,
                );
                let (surface, reversed) = if let Some(piece) = &data.pieces[i] {
                    #[allow(clippy::cast_precision_loss)]
                    let angle = seg_angle * seg as f64;
                    piece.patch((axis_origin, axis), angle, seg_angle)?
                } else if ruled {
                    (
                        FaceSurface::Nurbs(make_revolution_surface(
                            p0_start,
                            p0_end,
                            p1_start,
                            p1_end,
                            axis_origin,
                            axis,
                            seg_angle,
                        )?),
                        false,
                    )
                } else {
                    revolution_band_surface(
                        edge.curve(),
                        meridian,
                        p0_start,
                        p0_end,
                        p1_start,
                        p1_end,
                        axis_origin,
                        axis,
                        seg_angle,
                        walls,
                    )?
                };

                // A reversed face flips every edge's effective traversal, so the
                // wire must be built reversed too, and so must a ruled hole's.
                // A point on the axis that stays one vertex sweeps no arc.
                let arc = |index: usize, forward: bool| {
                    data.arc_edges[seg][index].map(|edge| OrientedEdge::new(edge, forward))
                };
                let side_wire = if reversed || ruled {
                    Wire::new(
                        [
                            arc(i, true),
                            Some(OrientedEdge::new(data.ring_edges[next][i], fwd_next)),
                            arc(next_i, false),
                            Some(OrientedEdge::new(data.ring_edges[seg][i], !fwd_seg)),
                        ]
                        .into_iter()
                        .flatten()
                        .collect(),
                        true,
                    )
                } else {
                    Wire::new(
                        [
                            Some(OrientedEdge::new(data.ring_edges[seg][i], fwd_seg)),
                            arc(next_i, true),
                            Some(OrientedEdge::new(data.ring_edges[next][i], !fwd_next)),
                            arc(i, false),
                        ]
                        .into_iter()
                        .flatten()
                        .collect(),
                        true,
                    )
                }
                .map_err(crate::OperationsError::Topology)?;

                let side_wire_id = topo.add_wire(side_wire);

                let fid = if reversed {
                    topo.add_face(Face::new_reversed(side_wire_id, vec![], surface))
                } else {
                    topo.add_face(Face::new(side_wire_id, vec![], surface))
                };
                all_faces.push((if inner { usize::MAX } else { i }, fid));
            }
        }
    }

    // End cap (top): rotated copy of the normalized profile.
    if !is_full {
        let last_ring = num_boundaries - 1;
        let top_wire =
            Wire::new(outer.ring(last_ring), true).map_err(crate::OperationsError::Topology)?;
        let top_wire_id = topo.add_wire(top_wire);

        // Create inner wire holes for the top cap.
        let mut top_inner_wires = Vec::new();
        for iwd in &inner_data {
            let iw =
                Wire::new(iwd.ring(last_ring), true).map_err(crate::OperationsError::Topology)?;
            top_inner_wires.push(topo.add_wire(iw));
        }

        let rotated_normal = rotate_vec(input_normal, axis, angle);
        let top_pos = rotate_point(cap_point, axis_origin, axis, angle);

        let fid = if caps_planar {
            let top_d = dot_normal_point(rotated_normal, top_pos);
            topo.add_face(Face::new(
                top_wire_id,
                top_inner_wires,
                FaceSurface::Plane {
                    normal: rotated_normal,
                    d: top_d,
                },
            ))
        } else {
            let top_positions: Vec<Point3> = outer.ring_verts[last_ring]
                .iter()
                .map(|&vid| topo.vertex(vid).map(remus_topology::vertex::Vertex::point))
                .collect::<Result<_, _>>()?;
            let surf = crate::cap::nonplanar_ring_surface(&top_positions)?;
            let aligned = surf
                .normal(0.5, 0.5)
                .map(|nrm| nrm.dot(rotated_normal) > 0.0)
                .unwrap_or(true);
            let wire_id = if aligned {
                top_wire_id
            } else {
                let reversed: Vec<OrientedEdge> = outer
                    .ring(last_ring)
                    .iter()
                    .rev()
                    .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                    .collect();
                topo.add_wire(Wire::new(reversed, true).map_err(crate::OperationsError::Topology)?)
            };
            let mut face = Face::new(wire_id, top_inner_wires, FaceSurface::Nurbs(surf));
            if !aligned {
                face.set_reversed(true);
            }
            topo.add_face(face)
        };
        all_faces.push((usize::MAX, fid));
    }

    let mut chains = if is_full && collapse_axis {
        let heights: Vec<f64> = input_positions
            .iter()
            .map(|&p| (p - axis_origin).dot(axis))
            .collect();
        let rings = outer.ring_verts[0].iter().zip(&outer.ring_verts[1]);
        let corners: Vec<bool> = rings.map(|(a, b)| a == b).collect();
        axis_chains(&outer.on_axis, &corners, &heights, false)?
    } else {
        vec![0; outer.n]
    };
    // Caps and holes, swept from no edge of the outline, bound the outer shell.
    chains.push(0);
    for (edge, _) in &mut all_faces {
        *edge = (*edge).min(outer.n);
    }
    solid_of_chains(topo, all_faces, &chains)
}

#[cfg(test)]
mod meridian_tests {
    //! Sweep a unit circular sector in the radial/axial plane. The arc is a
    //! meridian on every ring, including the end cap. Chording just the last
    //! ring already changes the volume, centroid and inertia of a one-band sweep.

    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::measure::{mass_properties, solid_area_with_ruled_walls, solid_volume};
    use remus_math::curves::Circle3D;

    const R: f64 = 3.0;

    fn sector(topo: &mut Topology, origin: Point3, span: f64, reversed: bool) -> FaceId {
        sector_with_radius(topo, origin, span, reversed, 1.)
    }

    fn sector_with_radius(
        topo: &mut Topology,
        origin: Point3,
        span: f64,
        reversed: bool,
        radius: f64,
    ) -> FaceId {
        let x = Vec3::new(1., 0., 0.);
        let z = Vec3::new(0., 0., 1.);
        let center = origin + x * R;
        let normal = x.cross(z);
        let circle = Circle3D::with_axes(center, normal, radius, x, z).unwrap();
        let a = topo.add_vertex(Vertex::new(center, 1e-7));
        let b = topo.add_vertex(Vertex::new(circle.evaluate(0.), 1e-7));
        let c = topo.add_vertex(Vertex::new(circle.evaluate(span), 1e-7));
        let mut arc = if reversed {
            Edge::new(c, b, EdgeCurve::Circle(circle.reversed()))
        } else {
            Edge::new(b, c, EdgeCurve::Circle(circle))
        };
        arc.set_trim(Some(if reversed { (-span, 0.) } else { (0., span) }));
        let edges = vec![
            OrientedEdge::new(topo.add_edge(Edge::new(a, b, EdgeCurve::Line)), true),
            OrientedEdge::new(topo.add_edge(arc), !reversed),
            OrientedEdge::new(topo.add_edge(Edge::new(c, a, EdgeCurve::Line)), true),
        ];
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal,
                d: dot_normal_point(normal, center),
            },
        ))
    }

    fn close(got: f64, expected: f64) {
        assert!(
            (got - expected).abs() < 1e-9 * expected.abs().max(1.),
            "got {got}, expected {expected}"
        );
    }

    #[test]
    fn partial_revolve_sector_moments() {
        let origin = Point3::new(8., -3., 5.);
        for (span, turn, reversed) in [
            (FRAC_PI_2, 1.2, false),
            (2.3, 4.1, true),
            (PI, 1.8, true),
            (1.25 * PI, 2.7, false),
        ] {
            let mut topo = Topology::new();
            let profile = sector(&mut topo, origin, span, reversed);
            let solid = revolve(&mut topo, profile, origin, Vec3::new(0., 0., 1.), turn).unwrap();

            // Integrate over the sector in local polar coordinates:
            // r = R + ρ cos φ, z = ρ sin φ, ρ in [0,1], φ in [0,span].
            // The sweep Jacobian contributes one extra power of r.
            let (s, c) = span.sin_cos();
            let area = span / 2.;
            let u = s / 3.;
            let uu = (span + s * c) / 8.;
            let r = R * area + u;
            let rr = R * R * area + 2. * R * u + uu;
            let rrr = R.powi(3) * area + 3. * R * R * u + 3. * R * uu + (s - s.powi(3) / 3.) / 5.;
            let rz = R * (1. - c) / 3. + s * s / 8.;
            let rrz = R * R * (1. - c) / 3. + R * s * s / 4. + (1. - c.powi(3)) / 15.;
            let rzz = R * (span - s * c) / 8. + s.powi(3) / 15.;
            let (sin, cos) = turn.sin_cos();
            let mass = turn * r;
            let (x, y, z) = (sin * rr / mass, (1. - cos) * rr / mass, turn * rz / mass);
            let xx = (turn + sin * cos) * rrr / 2. - mass * x * x;
            let yy = (turn - sin * cos) * rrr / 2. - mass * y * y;
            let zz = turn * rzz - mass * z * z;
            let inertia = [
                yy + zz,
                xx + zz,
                xx + yy,
                sin * sin * rrr / 2. - mass * x * y,
                sin * rrz - mass * x * z,
                (1. - cos) * rrz - mass * y * z,
            ];
            let props = mass_properties(&topo, solid).unwrap();
            close(props.mass, mass);
            let offset = props.center - origin;
            close(offset.x(), x);
            close(offset.y(), y);
            close(offset.z(), z);
            for (got, want) in props.inertia.into_iter().zip(inertia) {
                close(got, want);
            }
            let wall = R * span + s + 2. * R + f64::midpoint(1., c);
            close(
                solid_area_with_ruled_walls(&topo, solid, 1e-4).unwrap(),
                2. * area + turn * wall,
            );
            close(solid_volume(&topo, solid, 1e-3).unwrap(), mass);
        }
    }

    #[test]
    fn rotated_meridian_retains_each_endpoint_ball() {
        let mut topo = Topology::new();
        let origin = Point3::new(0., 0., 0.);
        let profile = sector(&mut topo, origin, FRAC_PI_2, false);
        let wire = topo.wire(topo.face(profile).unwrap().outer_wire()).unwrap();
        let arc = topo.edge(wire.edges()[1].edge()).unwrap();
        let (b, c) = (arc.start(), arc.end());
        let displaced = topo.vertex_mut(b).unwrap();
        displaced.set_point(Point3::new(R + 1. + 5e-7, 0., 0.));
        displaced.set_tolerance(1e-6).unwrap();
        topo.vertex_mut(c).unwrap().set_tolerance(1e-9).unwrap();
        remus_topology::validation::validate_vertex_ball(&topo, b).unwrap();

        let solid = revolve(&mut topo, profile, origin, Vec3::new(0., 0., 1.), 2.4).unwrap();
        let shell = topo
            .shell(topo.solid(solid).unwrap().outer_shell())
            .unwrap();
        let mut rings = std::collections::HashSet::new();
        for &fid in shell.faces() {
            let face = topo.face(fid).unwrap();
            for oe in topo.wire(face.outer_wire()).unwrap().edges() {
                let edge = topo.edge(oe.edge()).unwrap();
                if matches!(edge.curve(), EdgeCurve::Circle(_)) && rings.insert(oe.edge()) {
                    for v in [edge.start(), edge.end()] {
                        let vertex = topo.vertex(v).unwrap();
                        let expected: f64 = if vertex.point().z() < 0.5 { 1e-6 } else { 1e-9 };
                        assert_eq!(vertex.tolerance().to_bits(), expected.to_bits());
                        remus_topology::validation::validate_vertex_ball(&topo, v).unwrap();
                    }
                }
            }
        }
        assert_eq!(rings.len(), 3);
    }

    fn check_holed_sweep(topo: &Topology, solid: SolidId, torus_count: usize, mass: f64) {
        let shell = topo
            .shell(topo.solid(solid).unwrap().outer_shell())
            .unwrap();
        let mut senses = std::collections::HashMap::new();
        let mut caps = 0;
        let mut tori = 0;
        for &fid in shell.faces() {
            let face = topo.face(fid).unwrap();
            let cap = !face.inner_wires().is_empty();
            let torus = matches!(face.surface(), FaceSurface::Torus(_));
            assert!(!matches!(face.surface(), FaceSurface::Nurbs(_)));
            if cap {
                caps += 1;
                assert_eq!(face.inner_wires().len(), 1);
            }
            if torus {
                tori += 1;
            }
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let wire = topo.wire(wid).unwrap();
                remus_topology::validation::validate_wire_closed(wire, topo).unwrap();
                if cap {
                    let normal = face.effective_plane_normal().unwrap();
                    let pts = profile_winding_samples(topo, wire.edges()).unwrap();
                    assert_eq!(
                        crate::winding::is_cw_winding(&pts, &normal),
                        wid != face.outer_wire()
                    );
                }
                for oe in wire.edges() {
                    let edge = topo.edge(oe.edge()).unwrap();
                    if torus {
                        assert!(!matches!(edge.curve(), EdgeCurve::Line), "chord on torus");
                    }
                    for point in crate::tessellate::sample_edge_fixed(topo, oe.edge(), 5).unwrap() {
                        let residual = match face.surface() {
                            FaceSurface::Plane { normal, d } => {
                                (dot_normal_point(*normal, point) - d).abs()
                            }
                            surface => {
                                let (u, v) = surface.project_point(point).unwrap();
                                (surface.evaluate(u, v).unwrap() - point).length()
                            }
                        };
                        assert!(residual < 1e-9, "edge off its carrier by {residual}");
                    }
                    let forward = oe.is_forward() != face.is_reversed();
                    senses.entry(oe.edge()).or_insert([0, 0])[usize::from(forward)] += 1;
                }
            }
        }
        assert_eq!((caps, tori), (2, torus_count));
        assert!(senses.values().all(|&pair| pair == [1, 1]));
        close(mass_properties(topo, solid).unwrap().mass, mass);
        close(solid_volume(topo, solid, 1e-3).unwrap(), mass);
        let mesh = crate::tessellate::tessellate_solid(topo, solid, 0.01).unwrap();
        assert!(crate::tessellate::is_watertight(&mesh));
    }

    #[test]
    fn partial_revolve_sector_with_holes() {
        use remus_topology::builder::{make_circle_edge, make_polygon_wire};
        let origin = Point3::new(8., -3., 5.);
        let center = origin + Vec3::new(R + 0.2, 0., 0.2);
        let normal = Vec3::new(0., -1., 0.);
        let axis = Vec3::new(0., 0., 1.);
        let outer_moment = R * PI / 4. + 1. / 3.;
        let r: f64 = 0.2;
        for turn in [1.2, 2.4] {
            let mut topo = Topology::new();
            let profile = sector(&mut topo, origin, FRAC_PI_2, false);
            let outer = topo.face(profile).unwrap().outer_wire();
            let triangle = make_polygon_wire(
                &mut topo,
                &[center, center + axis * r, center + Vec3::new(r, 0., 0.)],
                1e-7,
            )
            .unwrap();
            // Same winding as the outer wire, with the arc stored backwards.
            let small =
                sector_with_radius(&mut topo, center - Vec3::new(R, 0., 0.), FRAC_PI_2, true, r);
            let inner = topo.face(small).unwrap().outer_wire();
            let circle = make_circle_edge(&mut topo, center, normal, r / 2., 1e-7).unwrap();
            let disc =
                topo.add_wire(Wire::new(vec![OrientedEdge::new(circle, true)], true).unwrap());
            // With a polygon outside, only the hole supplies a meridian.
            let corner = origin + Vec3::new(R, 0., 0.);
            let x = Vec3::new(1., 0., 0.);
            let square = make_polygon_wire(
                &mut topo,
                &[corner, corner + x, corner + x + axis, corner + axis],
                1e-7,
            )
            .unwrap();
            let radial = R + 0.2;
            // Pappus: multiply the difference of the radial first moments by the turn.
            let disc_moment = radial * PI * (r / 2.).powi(2);
            for (boundary, hole, moment, bands) in [
                (
                    outer,
                    triangle,
                    outer_moment - r * r / 2. * (radial + r / 3.),
                    1,
                ),
                (
                    outer,
                    inner,
                    outer_moment - (radial * PI * r * r / 4. + r.powi(3) / 3.),
                    2,
                ),
                (outer, disc, outer_moment - disc_moment, 2),
                (square, disc, R + 0.5 - disc_moment, 1),
            ] {
                let face = topo.add_face(Face::new(
                    boundary,
                    vec![hole],
                    FaceSurface::Plane {
                        normal,
                        d: dot_normal_point(normal, origin),
                    },
                ));
                let solid = revolve(&mut topo, face, origin, axis, turn).unwrap();
                check_holed_sweep(
                    &topo,
                    solid,
                    bands * arc_segmentation(turn).0,
                    turn * moment,
                );
            }
        }
    }

    #[test]
    fn whole_meridian_seam_tracks_the_circle_not_its_vertex_ball() {
        use remus_topology::builder::make_circle_edge;
        let origin = Point3::new(8., -3., 5.);
        let normal = Vec3::new(0., -1., 0.);
        let center = origin + Vec3::new(R + 0.2, 0., 0.2);
        let axis = Vec3::new(0., 0., 1.);
        for forward in [false, true] {
            let mut topo = Topology::new();
            let profile = sector(&mut topo, origin, FRAC_PI_2, false);
            let outer = topo.face(profile).unwrap().outer_wire();
            let circle = make_circle_edge(&mut topo, center, normal, 0.1, 1e-7).unwrap();
            let id = topo.edge(circle).unwrap().start();
            let seam = topo.vertex_mut(id).unwrap();
            let p = seam.point();
            seam.set_point(p + (p - center) * 5e-6);
            seam.set_tolerance(1e-6).unwrap();
            remus_topology::validation::validate_vertex_ball(&topo, id).unwrap();
            let disc =
                topo.add_wire(Wire::new(vec![OrientedEdge::new(circle, forward)], true).unwrap());
            let face = topo.add_face(Face::new(
                outer,
                vec![disc],
                FaceSurface::Plane {
                    normal,
                    d: dot_normal_point(normal, origin),
                },
            ));
            let turn = 2.4;
            let solid = revolve(&mut topo, face, origin, axis, turn).unwrap();
            let shell = topo
                .shell(topo.solid(solid).unwrap().outer_shell())
                .unwrap();
            let mut checked = 0;
            for &fid in shell.faces() {
                let face = topo.face(fid).unwrap();
                if !matches!(face.surface(), FaceSurface::Torus(_)) {
                    continue;
                }
                let edges = topo.wire(face.outer_wire()).unwrap().edges();
                for oe in edges {
                    if edges
                        .iter()
                        .filter(|other| other.edge() == oe.edge())
                        .count()
                        != 2
                    {
                        continue;
                    }
                    let e = topo.edge(oe.edge()).unwrap();
                    assert!(matches!(e.curve(), EdgeCurve::Circle(_)));
                    let a = topo.vertex(e.start()).unwrap().point();
                    let b = topo.vertex(e.end()).unwrap().point();
                    let (lo, hi) = e.strict_domain().unwrap();
                    for t in [0.25, 0.5, 0.75] {
                        let q = e.curve().evaluate_with_endpoints(lo + (hi - lo) * t, a, b);
                        let (u, v) = face.surface().project_point(q).unwrap();
                        let delta = (face.surface().evaluate(u, v).unwrap() - q).length();
                        assert!(delta < 1e-12, "seam left the torus by {delta}");
                    }
                    checked += 1;
                }
            }
            assert_eq!(checked, 2 * arc_segmentation(turn).0);
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::f64::consts::PI;

    use remus_math::tolerance::Tolerance;
    use remus_topology::Topology;
    use remus_topology::face::FaceSurface;
    use remus_topology::test_utils::make_unit_square_face;

    use crate::test_utils::{assert_euler_genus0, euler_characteristic};

    use super::*;

    /// A corner on the axis stays put only for a profile on one side of the
    /// axis whose holes stay clear of it, and only where the corner lies
    /// within half the tolerance of the axis. Which way the profile's edges
    /// are stored has no say in it.
    #[test]
    fn a_profile_on_one_side_of_its_axis_keeps_its_corners_there() {
        let stored = |outline: &[(f64, f64)], hole: &[(f64, f64)], lean: f64, reversed: u32| {
            let mut topo = Topology::new();
            let place = |&(r, z): &(f64, f64)| Point3::new(r, lean * z, z);
            let mut wire = |corners: &[(f64, f64)]| {
                let ends = corners
                    .iter()
                    .map(|corner| Vertex::new(place(corner), 1e-7));
                let ends: Vec<_> = ends.map(|end| topo.add_vertex(end)).collect();
                let uses = (0..ends.len()).map(|i| {
                    let (from, to) = (ends[i], ends[(i + 1) % ends.len()]);
                    let forward = reversed >> i & 1 == 0;
                    let (start, end) = if forward { (from, to) } else { (to, from) };
                    let edge = topo.add_edge(Edge::new(start, end, EdgeCurve::Line));
                    OrientedEdge::new(edge, forward)
                });
                let wire = Wire::new(uses.collect(), true).unwrap();
                topo.add_wire(wire)
            };
            let outer = wire(outline);
            let holes: Vec<_> = (!hole.is_empty()).then(|| wire(hole)).into_iter().collect();
            let normal = Vec3::new(0.0, -1.0, lean).normalize().unwrap();
            let plane = FaceSurface::Plane { normal, d: 0.0 };
            let face = topo.add_face(Face::new(outer, holes, plane));
            let samples: Vec<_> = outline.iter().map(place).collect();
            let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
            meets_axis_on_one_side(&topo, face, &samples, normal, origin, up).unwrap()
        };
        let meets = |outline: &[(f64, f64)], hole: &[(f64, f64)], lean: f64| {
            let answer = stored(outline, hole, lean, 0);
            for reversed in 1..8 {
                assert_eq!(stored(outline, hole, lean, reversed), answer, "{outline:?}");
            }
            answer
        };
        let cone = |foot: f64| [(foot, 0.0), (6.0, 0.0), (0.0, 8.0)];
        for (foot, kept) in [
            (0.0, true),
            (2.0, true),
            (-2.0, false),
            (4e-8, true),
            (8e-8, false),
        ] {
            assert_eq!(
                meets(&cone(foot), &[], 0.0),
                kept,
                "foot {foot} from the axis"
            );
        }
        assert!(meets(&[(-6.0, 0.0), (0.0, 0.0), (0.0, 8.0)], &[], 0.0));
        assert!(!meets(&[(1.0, 0.0), (6.0, 0.0), (1.0, 8.0)], &[], 0.0));
        assert!(!meets(&cone(0.0), &[], 0.1), "the axis leaves the plane");
        for (hole, kept) in [(0.5, true), (0.0, false)] {
            let hole = [(hole, 1.0), (1.0, 2.0), (1.5, 1.0)];
            assert_eq!(meets(&cone(0.0), &hole, 0.0), kept, "hole {hole:?}");
        }
    }

    #[test]
    fn resolved_meridian_offset_is_not_a_spherical_cap() {
        let axis = Vec3::new(0., 0., 1.);
        let delta = 2.0_f64.powi(-46);
        let circle = remus_math::curves::Circle3D::with_axes(
            Point3::new(delta, 0., 0.),
            Vec3::new(0., 1., 0.),
            5.,
            axis,
            Vec3::new(1., 0., 0.),
        )
        .unwrap();
        let rim = circle.evaluate(FRAC_PI_2);
        assert!(
            classify_profile_edge(
                &EdgeCurve::Circle(circle),
                Point3::new(0., 0., 5.),
                rim,
                Point3::new(0., 0., 0.),
                axis,
                axis,
                1e-7
            )
            .is_none()
        );
    }

    fn bored_ball_profile(t: &mut Topology, reversed: bool, complement: bool) -> FaceId {
        bored_ball_at(
            t,
            reversed,
            complement,
            Point3::new(0., 0., 0.),
            Vec3::new(1., 0., 0.),
            Vec3::new(0., 0., 1.),
        )
    }

    fn bored_ball_at(
        t: &mut Topology,
        reversed: bool,
        complement: bool,
        center: Point3,
        x: Vec3,
        z: Vec3,
    ) -> FaceId {
        use remus_math::curves::Circle3D;
        let c = Circle3D::with_axes(center, x.cross(z), 5., x, z).unwrap();
        let angle = (2.0_f64 / 5.).acos();
        let h = 21.0_f64.sqrt();
        let [lo, hi] = [-h, h].map(|v| t.add_vertex(Vertex::new(center + x * 2. + z * v, 1e-7)));
        let mut arc = Edge::new(lo, hi, EdgeCurve::Circle(c));
        arc.set_trim(Some((
            -angle,
            if complement { angle - 2. * PI } else { angle },
        )));
        let mut edges = [
            t.add_edge(arc),
            t.add_edge(Edge::new(hi, lo, EdgeCurve::Line)),
        ];
        if reversed {
            edges.reverse();
        }
        let wire = t.add_wire(
            Wire::new(
                edges
                    .into_iter()
                    .map(|e| OrientedEdge::new(e, !reversed))
                    .collect(),
                true,
            )
            .unwrap(),
        );
        let (normal, d) = remus_topology::builder::wire_plane(t, wire).unwrap();
        t.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }))
    }

    fn assert_bored_ball_axis(center: Point3, origin: Point3, direction: Vec3) {
        let mut t = Topology::new();
        let face = bored_ball_at(
            &mut t,
            false,
            false,
            center,
            Vec3::new(0., 1., 0.),
            direction.normalize().unwrap(),
        );
        for axis in [direction, -direction] {
            assert!(supports_analytic_full_revolution(&t, face, origin, axis).unwrap());
            let solid = revolve(&mut t, face, origin, axis, 2. * PI).unwrap();
            let faces = remus_topology::explorer::solid_faces(&t, solid).unwrap();
            assert_eq!(faces.len(), 2);
            assert!(matches!(
                t.face(faces[0]).unwrap().surface(),
                FaceSurface::Sphere(_)
            ));
            assert!(matches!(
                t.face(faces[1]).unwrap().surface(),
                FaceSurface::Cylinder(_)
            ));
            let report = crate::validate::validate_solid(&t, solid).unwrap();
            assert!(report.is_valid(), "{:?}", report.issues);
            let volume = crate::measure::mass_properties(&t, solid).unwrap().mass;
            let expected = 4. * PI * 21.0_f64.sqrt().powi(3) / 3.;
            assert!((volume - expected).abs() < 1e-8, "{volume} vs {expected}");
        }
    }

    #[test]
    fn bored_ball_axis_before_normalization() {
        assert_bored_ball_axis(
            Point3::new(1., 0., 3.),
            Point3::new(0., 0., 0.),
            Vec3::new(1., 0., 3.),
        );
    }

    #[test]
    fn bored_ball_axis_with_remote_origin() {
        assert_bored_ball_axis(
            Point3::new(0., 0., 0.),
            Point3::new(0., 0., 1e8),
            Vec3::new(0., 0., 1.),
        );
    }

    #[test]
    fn bored_ball_axis_in_remote_oblique_plane() {
        assert_bored_ball_axis(
            Point3::new(0., 0., 0.),
            Point3::new(1e12, 0., 1e12),
            Vec3::new(1., 0., 1.),
        );
    }

    #[test]
    fn bored_ball_retains_the_spherical_band() {
        let origin = Point3::new(0., 0., 0.);
        for reversed in [false, true] {
            for sense in [-1., 1.] {
                let mut t = Topology::new();
                let face = bored_ball_profile(&mut t, reversed, false);
                let axis = Vec3::new(0., 0., sense);
                assert!(supports_analytic_full_revolution(&t, face, origin, axis).unwrap());
                let solid = revolve(&mut t, face, origin, axis, 2. * PI).unwrap();
                let faces = remus_topology::explorer::solid_faces(&t, solid).unwrap();
                // Integrate the annular area pi * (5² - z² - 2²) between the two rims.
                let expected = 4. * PI * 21.0_f64.sqrt().powi(3) / 3.;
                let volume = crate::measure::mass_properties(&t, solid).unwrap().mass;
                assert!((volume - expected).abs() < 1e-8, "{volume} vs {expected}");
                let report = crate::validate::validate_solid(&t, solid).unwrap();
                assert!(report.is_valid(), "{:?}", report.issues);
                assert_eq!(
                    crate::validate::solid_betti_numbers(&t, solid).unwrap(),
                    [1, 1, 0]
                );
                assert_eq!(faces.len(), 2);
                let [sphere, bore] = if reversed {
                    [faces[1], faces[0]]
                } else {
                    [faces[0], faces[1]]
                };
                assert!(matches!(
                    t.face(sphere).unwrap().surface(),
                    FaceSurface::Sphere(_)
                ));
                assert!(matches!(
                    t.face(bore).unwrap().surface(),
                    FaceSurface::Cylinder(_)
                ));
                // A mid-bore pick must not also land on the outer face.
                for p in [
                    Point3::new(0.155_552_890_651_6, -1.993_941_648_647_204_4, 0.),
                    Point3::new(1.905_386_170_647_461_5, -0.607_868_029_020_611_2, 0.),
                ] {
                    let distance =
                        |fid| crate::distance::point_to_face(&t, p, fid).unwrap().distance;
                    assert!(distance(bore) < 1e-9);
                    assert!((distance(sphere) - 3.).abs() < 1e-9);
                }
                let mesh = crate::tessellate::tessellate_solid(&t, solid, 0.05).unwrap();
                assert_eq!(mesh_boundary_edges(&mesh), 0);
            }
        }
    }

    #[test]
    fn bored_ball_band_requires_an_on_axis_center() {
        let mut t = Topology::new();
        let face = bored_ball_profile(&mut t, false, false);
        let offset = Point3::new(2.0_f64.powi(-46), 0., 0.);
        assert!(
            !supports_analytic_full_revolution(&t, face, offset, Vec3::new(0., 0., 1.)).unwrap()
        );
    }

    #[test]
    fn bored_ball_complement_crosses_the_axis() {
        let mut t = Topology::new();
        let face = bored_ball_profile(&mut t, false, true);
        let origin = Point3::new(0., 0., 0.);
        let axis = Vec3::new(0., 0., 1.);
        assert!(!supports_analytic_full_revolution(&t, face, origin, axis).unwrap());
        assert!(matches!(
            revolve(&mut t, face, origin, axis, 2. * PI),
            Err(crate::OperationsError::InvalidInput { .. })
        ));
        assert_eq!((t.num_solids(), t.num_faces(), t.num_edges()), (0, 1, 2));
    }

    #[test]
    fn revolved_meridian_keeps_the_spherical_cap() {
        use crate::classify::{PointClassification, classify_points};
        use remus_math::curves::Circle3D;
        let center = Point3::new(7.0, -3.0, 2.0);
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let radius = 5.0;
        for sign in [-1.0, 1.0] {
            for height in [1.0_f64, 5.0, 9.5] {
                for reversed in [false, true] {
                    let mut t = Topology::new();
                    let pole = axis * sign;
                    let normal = pole.cross(x);
                    let circle = Circle3D::with_axes(center, normal, radius, pole, x).unwrap();
                    let end = (1.0 - height / radius).acos();
                    let p0 = circle.evaluate(0.0);
                    let p1 = circle.evaluate(end);
                    let p2 = center + pole * (radius - height);
                    let [a, b, c] = [p0, p1, p2].map(|p| t.add_vertex(Vertex::new(p, 1e-7)));
                    let mut arc = Edge::new(a, b, EdgeCurve::Circle(circle));
                    arc.set_trim(Some((0.0, end)));
                    let mut edges = [
                        t.add_edge(arc),
                        t.add_edge(Edge::new(b, c, EdgeCurve::Line)),
                        t.add_edge(Edge::new(c, a, EdgeCurve::Line)),
                    ];
                    if reversed {
                        edges.reverse();
                    }
                    let wire = Wire::new(
                        edges
                            .into_iter()
                            .map(|e| OrientedEdge::new(e, !reversed))
                            .collect(),
                        true,
                    )
                    .unwrap();
                    let wid = t.add_wire(wire);
                    let face = t.add_face(Face::new(
                        wid,
                        vec![],
                        FaceSurface::Plane {
                            normal,
                            d: dot_normal_point(normal, center),
                        },
                    ));
                    let solid = revolve(&mut t, face, center, axis, 2.0 * PI).unwrap();
                    let report = crate::validate::validate_solid(&t, solid).unwrap();
                    assert!(
                        report
                            .issues
                            .iter()
                            .all(|i| i.severity != crate::validate::Severity::Error),
                        "{:?}",
                        report.issues
                    );
                    let v = crate::measure::mass_properties(&t, solid).unwrap().mass;
                    let expected = PI * height * height * (radius - height / 3.0);
                    assert!(
                        (v - expected).abs() < 1e-8,
                        "{v} vs {expected} at height {height}, sign {sign}, reversed {reversed}"
                    );
                    let z = radius - 0.5 * height;
                    let r = (radius * radius - z * z).sqrt();
                    let probes = [
                        center + pole * z + x * (0.9 * r),
                        center + pole * z + x * (1.1 * r),
                        p2 - pole * 0.1,
                    ];
                    assert_eq!(
                        classify_points(&t, solid, &probes, 1e-4, 1e-7).unwrap(),
                        [
                            PointClassification::Inside,
                            PointClassification::Outside,
                            PointClassification::Outside
                        ]
                    );
                }
            }
        }
    }

    /// Count mesh edges used by exactly one triangle (open boundary edges); 0 ⇒
    /// watertight.
    fn mesh_boundary_edges(mesh: &crate::tessellate::TriangleMesh) -> usize {
        use std::collections::HashMap;
        let mut ec: HashMap<(u32, u32), i32> = HashMap::new();
        for t in mesh.indices.chunks(3) {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                let key = if a < b { (a, b) } else { (b, a) };
                *ec.entry(key).or_insert(0) += 1;
            }
        }
        ec.values().filter(|&&c| c == 1).count()
    }

    #[test]
    fn revolve_square_full_circle() {
        let mut topo = Topology::new();
        let face = make_unit_square_face(&mut topo);

        // Unit square at (0,0,0)→(1,1,0), revolved 360° around the Y axis.
        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            2.0 * PI,
        )
        .unwrap();

        let solid_data = topo.solid(solid).unwrap();
        let shell = topo.shell(solid_data.outer_shell()).unwrap();

        // The unit square revolved about its x=0 edge is a unit cylinder. The
        // periodic merge yields 3 faces (1 `Cylinder` wall + 2 `Plane` disc caps)
        // like `make_cylinder`; the on-axis edge contributes no face.
        assert_eq!(
            shell.faces().len(),
            3,
            "merges to 3 faces like make_cylinder"
        );
        let cyl_count = shell
            .faces()
            .iter()
            .filter(|&&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Cylinder(_)))
            .count();
        assert_eq!(cyl_count, 1, "one periodic cylinder wall");
        let plane_count = shell
            .faces()
            .iter()
            .filter(|&&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Plane { .. }))
            .count();
        assert_eq!(plane_count, 2, "two planar disc caps");

        // The periodic cylinder seam must tessellate watertight (gh #696).
        for defl in [0.1_f64, 0.05, 0.02] {
            let mesh = crate::tessellate::tessellate_solid(&topo, solid, defl).unwrap();
            assert_eq!(
                mesh_boundary_edges(&mesh),
                0,
                "watertight at deflection {defl}"
            );
        }

        // Exact unit-cylinder volume V = π (analytic walls + analytic disc caps).
        let vol = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        assert!(
            (vol - PI).abs() / PI < 1e-9,
            "expected exact unit cylinder volume π, got {vol}"
        );

        // A solid cylinder (the profile touches the axis) is genus-0 (χ=2). The
        // segmented path's degenerate on-axis bands previously faked a genus-1
        // χ=0; the periodic merge drops them, giving the correct genus-0.
        let chi = euler_characteristic(&topo, solid);
        assert_eq!(chi, 2, "solid cylinder is genus-0 (χ=2), got {chi}");
    }

    #[test]
    fn full_turn_of_a_tangent_circle_keeps_the_horn_pole() {
        use remus_topology::builder::make_circle_edge;
        let origin = Point3::new(3., -1., 9.);
        let z = Vec3::new(0., 0., 1.);
        let normal = Vec3::new(0., 1., 0.);
        for axis in [z, -z] {
            for radius in [2., 2.25] {
                let mut t = Topology::new();
                let center = origin + Vec3::new(radius, 0., 7.);
                let circle = make_circle_edge(&mut t, center, normal, radius, 1e-7).unwrap();
                let w = t.add_wire(Wire::new(vec![OrientedEdge::new(circle, true)], true).unwrap());
                let f = t.add_face(Face::new(w, vec![], FaceSurface::Plane { normal, d: -1. }));
                let count = t.num_faces();
                for angle in [2. * PI - 5e-13, (2. * PI).next_down()] {
                    assert!(matches!(
                        revolve(&mut t, f, origin, axis, angle),
                        Err(crate::OperationsError::Unsupported {
                            operation: "revolve",
                            ..
                        })
                    ));
                    assert_eq!(t.num_faces(), count);
                    assert_eq!(t.num_solids(), 0);
                }
                let solid = revolve(&mut t, f, origin, axis, 2. * PI).unwrap();
                let faces = t
                    .shell(t.solid(solid).unwrap().outer_shell())
                    .unwrap()
                    .faces();
                assert_eq!(faces.len(), 1);
                assert!(
                    matches!(t.face(faces[0]).unwrap().surface(), FaceSurface::Torus(tor)
                    if crate::tessellate::horn_torus_pole(tor) == Some(origin + z * 7.))
                );
                assert!(
                    crate::validate::validate_solid(&t, solid)
                        .unwrap()
                        .is_valid()
                );
                let v = crate::measure::solid_volume(&t, solid, 0.01).unwrap();
                let area = crate::measure::solid_surface_area(&t, solid, 0.01).unwrap();
                assert!((v - 2. * PI * PI * radius.powi(3)).abs() < 1e-10, "{v}");
                assert!(
                    (area - 4. * PI * PI * radius.powi(2)).abs() < 1e-10,
                    "{area}"
                );
            }
        }
    }

    #[test]
    fn no_horn_shortcut_for_an_offset_hidden_in_a_rounded_radius() {
        use remus_topology::builder::make_circle_edge;
        let mut t = Topology::new();
        let normal = Vec3::new(0., 1., 0.);
        let axis = Vec3::new(0., 0., 1.);
        let c = make_circle_edge(&mut t, Point3::new(2., 0., 0.), normal, 2., 1e-7).unwrap();
        let wire = t.add_wire(Wire::new(vec![OrientedEdge::new(c, true)], true).unwrap());
        let f = t.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane { normal, d: 0. },
        ));
        for delta in [-f64::EPSILON / 4., f64::EPSILON / 4.] {
            let origin = Point3::new(delta, 0., 0.);
            assert_eq!((2. - delta).to_bits(), 2_f64.to_bits());
            assert!(
                try_circle_revolution_torus(&mut t, f, origin, axis, 2. * PI, true)
                    .unwrap()
                    .is_none()
            );
            // A partial turn has no exact reading of that near tangency.
            assert!(matches!(
                try_circle_revolution_torus(&mut t, f, origin, axis, PI, false),
                Err(crate::OperationsError::Unsupported { .. })
            ));
        }
        assert_eq!(t.num_solids(), 0);
        // A mismatched face plane can contain the axis even though the
        // circle plane misses it. The centre distance is still exactly 2.
        let offset = Point3::new(2., 2., 0.);
        let tilted = t.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(1., 0., 0.),
                d: 2.,
            },
        ));
        for (angle, full) in [(2. * PI, true), (PI, false)] {
            assert!(
                try_circle_revolution_torus(&mut t, tilted, offset, axis, angle, full)
                    .unwrap()
                    .is_none()
            );
        }
        assert_eq!(t.num_solids(), 0);
    }

    #[test]
    fn revolve_circle_full_turn_is_exact_torus() {
        // gh #968: revolving a circle (r=2, center x=10) a full turn around the
        // Y axis is a torus (R=10, r=2). It must be one analytic Torus face with
        // the exact analytic volume 2π²Rr², not a faceted ~2%-low approximation.
        use remus_topology::builder::make_circle_edge;

        let mut topo = Topology::new();
        let circle = make_circle_edge(
            &mut topo,
            Point3::new(10.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            1e-7,
        )
        .unwrap();
        let wid = topo.add_wire(Wire::new(vec![OrientedEdge::new(circle, true)], true).unwrap());
        let profile = topo.add_face(Face::new(
            wid,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));

        let solid = revolve(
            &mut topo,
            profile,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            2.0 * PI,
        )
        .unwrap();

        let shell = topo
            .shell(topo.solid(solid).unwrap().outer_shell())
            .unwrap();
        assert_eq!(
            shell.faces().len(),
            1,
            "torus is a single doubly-periodic face"
        );
        assert!(matches!(
            topo.face(shell.faces()[0]).unwrap().surface(),
            FaceSurface::Torus(_)
        ));

        let vol = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        let expected = 2.0 * PI * PI * 10.0 * 4.0;
        assert!(
            (vol - expected).abs() / expected < 1e-6,
            "expected exact torus volume {expected}, got {vol}"
        );
        assert!(
            crate::validate::validate_solid(&topo, solid)
                .unwrap()
                .is_valid()
        );
    }

    #[test]
    fn circle_torus_shortcut_refuses_axis_outside_profile_plane() {
        use remus_topology::builder::make_circle_edge;

        let mut topo = Topology::new();
        let circle = make_circle_edge(
            &mut topo,
            Point3::new(10.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            1e-7,
        )
        .unwrap();
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(circle, true)], true).unwrap());
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));

        let result = try_circle_revolution_torus(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 10.0),
            Vec3::new(0.0, 1.0, 0.0),
            2.0 * PI,
            true,
        )
        .unwrap();
        assert!(result.is_none());
        assert_eq!(topo.num_solids(), 0);
    }

    #[test]
    fn revolve_washer_walls_are_exact_cylinders() {
        // gh #968: a rectangular cross-section revolved a full turn (a washer)
        // has axis-parallel inner/outer walls that become exact analytic
        // cylinders (the inner wall reversed, facing the hole) and perpendicular
        // top/bottom edges that become annular `Plane` discs. With the analytic
        // disc-area volume the whole washer is exact (no disc-cap chording).
        use remus_topology::builder::make_polygon_wire;

        let mut topo = Topology::new();
        let wire = make_polygon_wire(
            &mut topo,
            &[
                Point3::new(5.0, 0.0, 0.0),
                Point3::new(7.0, 0.0, 0.0),
                Point3::new(7.0, 0.0, 5.0),
                Point3::new(5.0, 0.0, 5.0),
            ],
            1e-7,
        )
        .unwrap();
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.0,
            },
        ));
        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0 * PI,
        )
        .unwrap();

        let shell = topo
            .shell(topo.solid(solid).unwrap().outer_shell())
            .unwrap();
        assert_eq!(
            shell.faces().len(),
            4,
            "washer merges to 2 periodic cylinder walls + 2 annulus caps"
        );
        let cyl_count = shell
            .faces()
            .iter()
            .filter(|&&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Cylinder(_)))
            .count();
        assert_eq!(cyl_count, 2, "inner+outer walls are periodic cylinders");
        let plane_count = shell
            .faces()
            .iter()
            .filter(|&&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Plane { .. }))
            .count();
        assert_eq!(plane_count, 2, "top+bottom annulus caps are planar");
        // Each annulus cap keeps its smaller rim as a hole wire.
        let holed_caps = shell
            .faces()
            .iter()
            .filter(|&&fid| {
                let f = topo.face(fid).unwrap();
                matches!(f.surface(), FaceSurface::Plane { .. }) && f.inner_wires().len() == 1
            })
            .count();
        assert_eq!(holed_caps, 2, "both annulus caps carry an inner rim hole");

        // The merged shell must tessellate watertight.
        for defl in [0.1_f64, 0.02] {
            let mesh = crate::tessellate::tessellate_solid(&topo, solid, defl).unwrap();
            assert_eq!(
                mesh_boundary_edges(&mesh),
                0,
                "washer mesh must be watertight at deflection {defl}"
            );
        }

        // Cylinder walls + analytic annular-sector disc caps ⇒ EXACT volume,
        // independent of deflection (the annular sectors must SUBTRACT their inner
        // arc segment — a reversed-inner-rim orientation bug would inflate it).
        let expected = PI * (49.0 - 25.0) * 5.0;
        let vol = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        let vol_fine = crate::measure::solid_volume(&topo, solid, 0.0001).unwrap();
        assert!(
            (vol - expected).abs() / expected < 1e-6,
            "washer volume {expected}, got {vol}"
        );
        assert!(
            (vol - vol_fine).abs() < 1e-9,
            "washer volume must be analytic (deflection-independent): {vol} vs {vol_fine}"
        );
        assert!(
            crate::validate::validate_solid(&topo, solid)
                .unwrap()
                .is_valid()
        );
    }

    #[test]
    fn revolve_frustum_walls_are_exact_cones() {
        // A full revolution of a fully-analytic frustum profile builds ONE
        // periodic cone wall + two planar disc caps — exactly matching
        // `make_cone` — instead of the segmented NURBS bands. Volume is exact.
        use remus_topology::builder::make_polygon_wire;
        use remus_topology::explorer::solid_faces;

        let mut topo = Topology::new();
        let (r_bot, r_top, h) = (6.0_f64, 2.0_f64, 12.0_f64);
        let wire = make_polygon_wire(
            &mut topo,
            &[
                Point3::new(r_bot, 0.0, 0.0),
                Point3::new(r_top, 0.0, h),
                Point3::new(0.0, 0.0, h),
                Point3::new(0.0, 0.0, 0.0),
            ],
            1e-7,
        )
        .unwrap();
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.0,
            },
        ));
        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0 * PI,
        )
        .unwrap();

        // Periodic merge → 3 faces (1 Cone + 2 Plane), matching make_cone(6,2,12).
        let faces = solid_faces(&topo, solid).unwrap();
        let count = |pred: fn(&FaceSurface) -> bool| {
            faces
                .iter()
                .filter(|&&fid| pred(topo.face(fid).unwrap().surface()))
                .count()
        };
        assert_eq!(faces.len(), 3, "frustum merges to 3 faces like make_cone");
        assert_eq!(
            count(|s| matches!(s, FaceSurface::Cone(_))),
            1,
            "one cone wall"
        );
        assert_eq!(
            count(|s| matches!(s, FaceSurface::Plane { .. })),
            2,
            "two planar disc caps"
        );
        assert_eq!(
            count(|s| matches!(s, FaceSurface::Nurbs(_))),
            0,
            "no NURBS bands"
        );

        // The periodic cone face's seam must tessellate watertight (gh #696).
        for defl in [0.1_f64, 0.05, 0.02] {
            let mesh = crate::tessellate::tessellate_solid(&topo, solid, defl).unwrap();
            assert_eq!(
                mesh_boundary_edges(&mesh),
                0,
                "frustum mesh must be watertight at deflection {defl}"
            );
        }

        // One periodic cone wall + analytic planar disc caps ⇒ exact volume.
        let vol = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        let expected = PI * h / 3.0 * r_bot.mul_add(r_bot, r_bot.mul_add(r_top, r_top * r_top));
        assert!(
            (vol - expected).abs() / expected < 1e-9,
            "frustum volume {expected}, got {vol}"
        );
    }

    #[test]
    fn revolve_arc_profile_edge_is_torus_band() {
        // A circular-ARC profile edge revolved a full turn sweeps an exact torus
        // band. A half-disc profile (semicircle arc bulging away from the axis,
        // closed by its diameter on an axis-parallel line) makes the arc bands
        // `Torus`; Pappus gives the exact revolved volume.
        use remus_math::curves::Circle3D;
        use std::f64::consts::PI;

        let mut topo = Topology::new();
        // Semicircle centre at radius D on the axis-parallel line x = D, radius ρ,
        // in the XZ plane (axis = Z). Arc from (D,0,−ρ) up through (D+ρ,0,0) to
        // (D,0,ρ); diameter line closes it along x = D.
        let (d, rho) = (10.0_f64, 3.0_f64);
        let circ = Circle3D::new(Point3::new(d, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), rho).unwrap();
        // Circle3D in XZ plane (normal +Y): param 0 → +x, so endpoints at the
        // bottom/top of the bulge are at angles −π/2 and +π/2.
        let p_bot = circ.evaluate(-std::f64::consts::FRAC_PI_2); // (D,0,−ρ)
        let p_top = circ.evaluate(std::f64::consts::FRAC_PI_2); // (D,0,+ρ)
        let v_bot = topo.add_vertex(Vertex::new(p_bot, 1e-7));
        let v_top = topo.add_vertex(Vertex::new(p_top, 1e-7));
        // Arc edge (bulging, the +x half) and the closing diameter line.
        let e_arc = topo.add_edge(Edge::new(v_bot, v_top, EdgeCurve::Circle(circ)));
        let e_dia = topo.add_edge(Edge::new(v_top, v_bot, EdgeCurve::Line));
        let wire = Wire::new(
            vec![
                OrientedEdge::new(e_arc, true),
                OrientedEdge::new(e_dia, true),
            ],
            true,
        )
        .unwrap();
        let wid = topo.add_wire(wire);
        let face = topo.add_face(Face::new(
            wid,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.0,
            },
        ));
        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0 * PI,
        )
        .unwrap();

        let shell = topo
            .shell(topo.solid(solid).unwrap().outer_shell())
            .unwrap();
        assert_eq!(
            shell.faces().len(),
            2,
            "half-disc merges to 1 periodic torus band + 1 annulus cap"
        );
        let torus_count = shell
            .faces()
            .iter()
            .filter(|&&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Torus(_)))
            .count();
        assert_eq!(torus_count, 1, "the arc edge is ONE periodic torus band");
        assert_eq!(
            shell
                .faces()
                .iter()
                .filter(|&&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Cone(_)))
                .count(),
            0,
            "an arc edge must not be chorded into cone bands"
        );

        // The torus band's seam is the profile arc itself; the whole shell must
        // tessellate watertight.
        for defl in [0.1_f64, 0.02] {
            let mesh = crate::tessellate::tessellate_solid(&topo, solid, defl).unwrap();
            assert_eq!(
                mesh_boundary_edges(&mesh),
                0,
                "half-disc mesh must be watertight at deflection {defl}"
            );
        }

        // The revolved solid is the +z half of the torus tube, with the exact
        // closed-form volume `π²·R·ρ²` (R = D, the arc centroid's radial
        // distance). Because the solid is fully analytic (torus walls + planar
        // disc caps, no NURBS), the volume is integrated analytically — exact and
        // deflection-independent, not the inscribed-mesh approximation.
        let vol = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        let expected = PI * PI * d * rho * rho;
        assert!(
            (vol - expected).abs() / expected < 1e-9,
            "half-torus tube volume {expected}, got {vol}"
        );
    }

    #[test]
    fn revolve_axis_straddling_profile_defers_analytic_path() {
        // A rectangle profile crossing the revolution axis (x ∈ [−1, 3]): its
        // sweep self-overlaps, so the analytic path's one-sided chart invariant
        // (x = radial distance ≥ 0) does not hold — the cap edges' endpoints
        // land on opposite chart sides and outer/inner rim selection would be
        // meaningless. The analytic path must DEFER, not build wrong topology.
        let mut topo = Topology::new();
        let corners = [
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 2.0),
            Point3::new(-1.0, 0.0, 2.0),
        ];
        let vids: Vec<_> = corners
            .iter()
            .map(|&p| topo.add_vertex(Vertex::new(p, 1e-7)))
            .collect();
        let eids: Vec<_> = (0..4)
            .map(|i| topo.add_edge(Edge::new(vids[i], vids[(i + 1) % 4], EdgeCurve::Line)))
            .collect();
        let wire = Wire::new(
            eids.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
            true,
        )
        .unwrap();
        let wid = topo.add_wire(wire);
        let face = topo.add_face(Face::new(
            wid,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.0,
            },
        ));
        let result = try_analytic_full_revolution(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
            true,
        )
        .unwrap();
        assert!(
            result.is_none(),
            "axis-straddling profile must defer to the segmented path"
        );
        let counts = |t: &Topology| {
            (
                t.num_solids(),
                t.num_faces(),
                t.num_edges(),
                t.num_vertices(),
            )
        };
        let before = counts(&topo);
        for z in [-1., 1.] {
            assert!(matches!(
                revolve(
                    &mut topo,
                    face,
                    Point3::new(0., 0., 0.),
                    Vec3::new(0., 0., z),
                    2. * PI
                ),
                Err(crate::OperationsError::InvalidInput { .. })
            ));
            assert_eq!(counts(&topo), before);
        }
    }

    #[test]
    fn full_revolution_checks_a_circular_extremum_between_winding_samples() {
        use remus_math::curves::Circle3D;
        let origin = Point3::new(0., 0., 0.);
        let x = Vec3::new(1., 0., 0.);
        let z = Vec3::new(0., 0., 1.);
        let (s, c) = (PI / 8.).sin_cos();
        let u = -x * c - z * s;
        let v = -x * s + z * c;
        // The last two trims exclude the negative extremum, even
        // when the rest of the underlying circle crosses the axis.
        for (a, b, contains_minimum) in [
            (0., PI, true),
            (3. * PI, 2. * PI, true),
            (FRAC_PI_2, PI, false),
            (3. * PI, 2. * PI + FRAC_PI_2, false),
        ] {
            for offset in [0.99, 1.01] {
                let circle =
                    Circle3D::with_axes(origin + x * offset, u.cross(v), 1., u, v).unwrap();
                let mut t = Topology::new();
                let start = circle.evaluate(a);
                let end = circle.evaluate(b);
                let mut points = vec![start, end];
                // The arcs without the minimum rise above their upper end:
                // close the profile over them, not back across them at
                // that end's height.
                if contains_minimum {
                    points.push(Point3::new(3., 0., end.z()));
                    points.push(Point3::new(3., 0., start.z()));
                } else if end.z() < start.z() {
                    points.push(Point3::new(3., 0., end.z()));
                    points.push(Point3::new(3., 0., 1.5));
                    points.push(Point3::new(start.x(), 0., 1.5));
                } else {
                    points.push(Point3::new(end.x(), 0., 1.5));
                    points.push(Point3::new(3., 0., 1.5));
                    points.push(Point3::new(3., 0., start.z()));
                }
                let vertices: Vec<_> = points
                    .into_iter()
                    .map(|p| t.add_vertex(Vertex::new(p, 1e-7)))
                    .collect();
                let n = vertices.len();
                let mut arc = Edge::new(vertices[0], vertices[1], EdgeCurve::Circle(circle));
                arc.set_trim(Some((a, b)));
                let mut edges = vec![OrientedEdge::new(t.add_edge(arc), true)];
                for i in 1..n {
                    let edge = t.add_edge(Edge::new(
                        vertices[i],
                        vertices[(i + 1) % n],
                        EdgeCurve::Line,
                    ));
                    edges.push(OrientedEdge::new(edge, true));
                }
                let wire = t.add_wire(Wire::new(edges, true).unwrap());
                let f = t.add_face(Face::new(
                    wire,
                    vec![],
                    FaceSurface::Plane {
                        normal: x.cross(z),
                        d: 0.,
                    },
                ));
                let result = revolve(&mut t, f, origin, z, 2. * PI);
                if contains_minimum && offset < 1. {
                    assert!(
                        matches!(result, Err(crate::OperationsError::InvalidInput { .. })),
                        "{result:?}"
                    );
                    assert_eq!(t.num_solids(), 0);
                    assert_eq!(t.num_faces(), 1);
                } else {
                    assert!(result.is_ok(), "{result:?}");
                }
            }
        }
    }

    #[test]
    fn full_revolution_rejects_an_arc_across_the_axis_between_poles() {
        use remus_math::curves::Circle3D;
        let origin = Point3::new(0., 0., 0.);
        let x = Vec3::new(1., 0., 0.);
        let z = Vec3::new(0., 0., 1.);
        for side in [-1., 1.] {
            let mut t = Topology::new();
            let vertices = [
                origin - z * 2.,
                origin + x * 4. - z * 2.,
                origin + x * 4. + z * 2.,
                origin + z * 2.,
            ]
            .map(|p| t.add_vertex(Vertex::new(p, 1e-7)));
            let mut edges = Vec::new();
            for i in 0..3 {
                let edge = t.add_edge(Edge::new(vertices[i], vertices[i + 1], EdgeCurve::Line));
                edges.push(OrientedEdge::new(edge, true));
            }
            let u = x * side;
            let c = Circle3D::with_axes(origin - u * 1.5, u.cross(z), 2.5, u, z).unwrap();
            let mut arc = Edge::new(vertices[3], vertices[0], EdgeCurve::Circle(c));
            let angle = 0.6_f64.acos();
            arc.set_trim(Some((angle, -angle)));
            edges.push(OrientedEdge::new(t.add_edge(arc), true));
            let wire = t.add_wire(Wire::new(edges, true).unwrap());
            let f = t.add_face(Face::new(
                wire,
                vec![],
                FaceSurface::Plane {
                    normal: x.cross(z),
                    d: 0.,
                },
            ));
            let result = revolve(&mut t, f, origin, z, 2. * PI);
            if side < 0. {
                assert!(
                    matches!(result, Err(crate::OperationsError::InvalidInput { .. })),
                    "{result:?}"
                );
                assert_eq!(t.num_solids(), 0);
                assert_eq!(t.num_faces(), 1);
                assert_eq!(t.num_edges(), 4);
            } else {
                assert!(result.is_ok(), "{result:?}");
            }
        }
    }

    #[test]
    fn revolve_nurbs_circle_arc_profile_torus_band_watertight() {
        // Same half-disc profile as `revolve_arc_profile_edge_is_torus_band`,
        // but the arc edge is a rational-quadratic NURBS circle (how imported
        // profiles usually carry arcs). `profile_arc_center_radius` recognises
        // it, so the torus band's doubled SEAM edge is a `NurbsCurve` — the
        // two-rim band tessellator must accept that seam instead of falling
        // back to the crack-prone CDT/snap path.
        use remus_math::curves::Circle3D;
        use std::f64::consts::FRAC_PI_2;

        let mut topo = Topology::new();
        let (d, rho) = (10.0_f64, 3.0_f64);
        let circ = Circle3D::new(Point3::new(d, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), rho).unwrap();
        let nurbs = remus_geometry::convert::circle_to_nurbs(&circ, -FRAC_PI_2, FRAC_PI_2).unwrap();
        let p_bot = circ.evaluate(-FRAC_PI_2);
        let p_top = circ.evaluate(FRAC_PI_2);
        let v_bot = topo.add_vertex(Vertex::new(p_bot, 1e-7));
        let v_top = topo.add_vertex(Vertex::new(p_top, 1e-7));
        let e_arc = topo.add_edge(Edge::new(v_bot, v_top, EdgeCurve::NurbsCurve(nurbs)));
        let e_dia = topo.add_edge(Edge::new(v_top, v_bot, EdgeCurve::Line));
        let wire = Wire::new(
            vec![
                OrientedEdge::new(e_arc, true),
                OrientedEdge::new(e_dia, true),
            ],
            true,
        )
        .unwrap();
        let wid = topo.add_wire(wire);
        let face = topo.add_face(Face::new(
            wid,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.0,
            },
        ));
        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0 * PI,
        )
        .unwrap();

        let shell = topo
            .shell(topo.solid(solid).unwrap().outer_shell())
            .unwrap();
        assert_eq!(
            shell.faces().len(),
            2,
            "NURBS-arc half-disc takes the analytic path"
        );
        assert_eq!(
            shell
                .faces()
                .iter()
                .filter(|&&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Torus(_)))
                .count(),
            1,
            "the recognised NURBS arc is ONE periodic torus band"
        );

        for defl in [0.1_f64, 0.02] {
            let mesh = crate::tessellate::tessellate_solid(&topo, solid, defl).unwrap();
            assert_eq!(
                mesh_boundary_edges(&mesh),
                0,
                "NURBS-arc half-disc mesh must be watertight at deflection {defl}"
            );
        }

        let vol = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        let expected = PI * PI * d * rho * rho;
        assert!(
            (vol - expected).abs() / expected < 1e-9,
            "half-torus tube volume {expected}, got {vol}"
        );
    }

    #[test]
    fn revolve_arc_profile_reversed_edge_torus_band() {
        // Same half-disc class as `revolve_arc_profile_edge_is_torus_band`, but
        // the arc edge is stored top→bottom and traversed REVERSED in the wire:
        // the analytic path's arc interior samples come from the curve's
        // natural direction and are flipped to traversal order — sampling with
        // traversal endpoints directly would pick the complementary arc and
        // invert the winding.
        use remus_math::curves::Circle3D;
        use std::f64::consts::PI;

        let mut topo = Topology::new();
        let (d, rho) = (10.0_f64, 3.0_f64);
        let circ = Circle3D::new(Point3::new(d, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), rho).unwrap();
        let p_bot = circ.evaluate(-std::f64::consts::FRAC_PI_2); // (13,0,0)
        let p_top = circ.evaluate(std::f64::consts::FRAC_PI_2); // (7,0,0)
        let v_bot = topo.add_vertex(Vertex::new(p_bot, 1e-7));
        let v_top = topo.add_vertex(Vertex::new(p_top, 1e-7));
        // Stored top→bottom (the natural arc bulging through z > 0); the wire
        // walks it bottom→top via a reversed OrientedEdge, then closes with the
        // radial diameter at z = 0. The profile is the UPPER half-disc.
        let e_arc = topo.add_edge(Edge::new(v_top, v_bot, EdgeCurve::Circle(circ)));
        let e_dia = topo.add_edge(Edge::new(v_top, v_bot, EdgeCurve::Line));
        let wire = Wire::new(
            vec![
                OrientedEdge::new(e_arc, false),
                OrientedEdge::new(e_dia, true),
            ],
            true,
        )
        .unwrap();
        let wid = topo.add_wire(wire);
        let face = topo.add_face(Face::new(
            wid,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.0,
            },
        ));
        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0 * PI,
        )
        .unwrap();

        let shell = topo
            .shell(topo.solid(solid).unwrap().outer_shell())
            .unwrap();
        assert_eq!(
            shell.faces().len(),
            2,
            "reversed-arc half-disc merges to 1 torus band + 1 annulus cap"
        );
        for defl in [0.1_f64, 0.02] {
            let mesh = crate::tessellate::tessellate_solid(&topo, solid, defl).unwrap();
            assert_eq!(
                mesh_boundary_edges(&mesh),
                0,
                "reversed-arc mesh must be watertight at deflection {defl}"
            );
        }
        let vol = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        let expected = PI * PI * d * rho * rho;
        assert!(
            (vol - expected).abs() / expected < 1e-9,
            "reversed-arc half-torus volume {expected}, got {vol}"
        );
    }

    #[test]
    fn revolve_pointed_cone_apex_band_volume_is_exact() {
        // A pointed cone (apex on the axis) exercises the apex-singularity guard
        // in `analytic_cone_signed_volume`: the apex vertex has no defined angular
        // parameter, so a per-segment band touching it must not corrupt the
        // band's angular range (which would 2× the lateral integral, +50% volume).
        use remus_topology::builder::make_polygon_wire;

        let mut topo = Topology::new();
        let (r, h) = (5.0_f64, 12.0_f64);
        // Triangle profile: base (r,0) → apex (0,h) → axis (0,0).
        let wire = make_polygon_wire(
            &mut topo,
            &[
                Point3::new(r, 0.0, 0.0),
                Point3::new(0.0, 0.0, h),
                Point3::new(0.0, 0.0, 0.0),
            ],
            1e-7,
        )
        .unwrap();
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.0,
            },
        ));
        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0 * PI,
        )
        .unwrap();

        // The apex-touching wall merges to ONE periodic cone (with `make_cone`'s
        // degenerate seam wire) + one disc cap — no 4×90° segmentation.
        let shell = topo
            .shell(topo.solid(solid).unwrap().outer_shell())
            .unwrap();
        assert_eq!(
            shell.faces().len(),
            2,
            "pointed cone merges to 1 periodic cone wall + 1 disc cap"
        );
        assert_eq!(
            shell
                .faces()
                .iter()
                .filter(|&&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Cone(_)))
                .count(),
            1,
            "the apex wall is ONE periodic cone"
        );
        for defl in [0.1_f64, 0.02] {
            let mesh = crate::tessellate::tessellate_solid(&topo, solid, defl).unwrap();
            assert_eq!(
                mesh_boundary_edges(&mesh),
                0,
                "pointed cone mesh must be watertight at deflection {defl}"
            );
        }

        let vol = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        let expected = PI * r * r * h / 3.0;
        assert!(
            (vol - expected).abs() / expected < 1e-9,
            "pointed cone volume {expected}, got {vol}"
        );
    }

    #[test]
    fn revolve_circle_partial_turn_is_trimmed_torus() {
        // A circle profile clearing the axis, revolved a PARTIAL turn, is one
        // trimmed `Torus` band + two planar disc caps — not segmented patches.
        // Exact sector volume: `V = π·R·ρ²·Δu`.
        use remus_math::curves::Circle3D;

        let (big_r, rho, angle) = (6.0_f64, 2.0_f64, 2.0 * PI / 3.0);
        let mut topo = Topology::new();
        let circ =
            Circle3D::new(Point3::new(big_r, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), rho).unwrap();
        let p0 = circ.evaluate(0.0);
        let v0 = topo.add_vertex(Vertex::new(p0, 1e-7));
        let eid = topo.add_edge(Edge::new(v0, v0, EdgeCurve::Circle(circ)));
        let wire = Wire::new(vec![OrientedEdge::new(eid, true)], true).unwrap();
        let wid = topo.add_wire(wire);
        let face = topo.add_face(Face::new(
            wid,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.0,
            },
        ));
        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            angle,
        )
        .unwrap();

        let shell = topo
            .shell(topo.solid(solid).unwrap().outer_shell())
            .unwrap();
        assert_eq!(
            shell.faces().len(),
            3,
            "partial-turn circle revolve is 1 torus band + 2 disc caps"
        );
        assert_eq!(
            shell
                .faces()
                .iter()
                .filter(|&&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Torus(_)))
                .count(),
            1,
            "the swept band is ONE trimmed torus face"
        );
        assert_eq!(
            shell
                .faces()
                .iter()
                .filter(|&&fid| matches!(
                    topo.face(fid).unwrap().surface(),
                    FaceSurface::Plane { .. }
                ))
                .count(),
            2,
            "the sweep ends are planar disc caps"
        );

        let report = crate::validate::validate_solid(&topo, solid).unwrap();
        assert!(report.is_valid(), "partial torus invalid: {report:?}");

        // Material check: ray-cast classification at intent-encoding probes.
        let mid = angle / 2.0;
        for (p, expect) in [
            (
                Point3::new(big_r * mid.cos(), big_r * mid.sin(), 0.0),
                crate::classify::PointClassification::Inside,
            ),
            (
                Point3::new(big_r * mid.cos(), big_r * mid.sin(), 2.5),
                crate::classify::PointClassification::Outside,
            ),
            (
                Point3::new(-big_r, 0.0, 0.0),
                crate::classify::PointClassification::Outside,
            ),
        ] {
            let got = crate::classify::classify_point(&topo, solid, p, 0.05, 1e-6).unwrap();
            assert_eq!(got, expect, "probe {p:?}");
        }

        // The watertight mesh's SIGNED volume (positive ⇒ outward-wound) must
        // approach the closed form from below — a band swept on the wrong
        // side of the tube, or an inside-out shell, lands nowhere near it.
        let expected = PI * big_r * rho * rho * angle;
        for defl in [0.1_f64, 0.02] {
            let mesh = crate::tessellate::tessellate_solid(&topo, solid, defl).unwrap();
            assert_eq!(
                mesh_boundary_edges(&mesh),
                0,
                "partial torus mesh must be watertight at deflection {defl}"
            );
            let mut vol6 = 0.0_f64;
            for t in mesh.indices.chunks(3) {
                let a = mesh.positions[t[0] as usize];
                let b = mesh.positions[t[1] as usize];
                let c = mesh.positions[t[2] as usize];
                let av = Vec3::new(a.x(), a.y(), a.z());
                let bv = Vec3::new(b.x(), b.y(), b.z());
                let cv = Vec3::new(c.x(), c.y(), c.z());
                vol6 += av.dot(bv.cross(cv));
            }
            let mesh_vol = vol6 / 6.0;
            assert!(
                mesh_vol > 0.0 && (expected - mesh_vol) / expected < 0.02 && mesh_vol < expected,
                "inscribed mesh volume {mesh_vol} must approach {expected} from below \
                 at deflection {defl}"
            );
        }

        let vol = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        assert!(
            (vol - expected).abs() / expected < 1e-9,
            "torus sector volume {expected}, got {vol}"
        );
    }

    #[test]
    fn partial_circle_rims_and_mass_are_independent_of_winding() {
        use remus_math::curves::Circle3D;
        use std::f64::consts::TAU;

        let (major, minor) = (5.0, 1.0);
        for (origin, radial, axis, angle, phase) in [
            (
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                2.8_f64,
                0.0,
            ),
            (
                Point3::new(-13.0, 9.0, 17.0),
                Vec3::new(0.6, 0.64, -0.48),
                Vec3::new(0.8, -0.48, 0.36),
                1.5 * PI,
                0.7,
            ),
        ] {
            let sweep = axis.cross(radial);
            let base = origin + axis * 2.0;
            let center = base + radial * major;
            let end_sweep = sweep * angle.cos() - radial * angle.sin();
            let end_center = base + (radial * angle.cos() + sweep * angle.sin()) * major;
            for (up, span, forward) in [
                (axis, TAU, true),
                (-axis, TAU, true),
                (axis, -TAU, true),
                (axis, TAU, false),
            ] {
                let mut topo = Topology::new();
                let circle =
                    Circle3D::with_axes(center, radial.cross(up), minor, radial, up).unwrap();
                let vertex =
                    topo.add_vertex(Vertex::new(circle.evaluate(phase), Tolerance::new().linear));
                let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
                edge.set_trim(Some((phase, phase + span)));
                let rim = topo.add_edge(edge);
                let wire =
                    topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, forward)], true).unwrap());
                let (normal, d) = remus_topology::builder::wire_plane(&topo, wire).unwrap();
                let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));
                let solid = revolve(&mut topo, face, origin, axis, angle).unwrap();
                let report = crate::validate::validate_solid(&topo, solid).unwrap();
                assert!(
                    report.is_valid(),
                    "{angle}, {up:?}, {span}, {forward}: {report:?}"
                );

                let shell = topo
                    .shell(topo.solid(solid).unwrap().outer_shell())
                    .unwrap();
                assert_eq!(shell.faces().len(), 3);
                let mut caps = 0;
                for &fid in shell.faces() {
                    let cap = topo.face(fid).unwrap();
                    let FaceSurface::Plane { normal, d } = cap.surface() else {
                        assert!(matches!(cap.surface(), FaceSurface::Torus(_)));
                        assert!(!cap.is_reversed());
                        continue;
                    };
                    caps += 1;
                    let edges = topo.wire(cap.outer_wire()).unwrap().edges();
                    assert_eq!(edges.len(), 1);
                    let usage = edges[0];
                    let (point, outward) = if usage.edge() == rim {
                        (center, -sweep)
                    } else {
                        (end_center, end_sweep)
                    };
                    assert!((cap.effective_plane_normal().unwrap() - outward).length() < 1e-12);
                    assert!((dot_normal_point(*normal, point) - d).abs() < 1e-12);
                    let edge = topo.edge(usage.edge()).unwrap();
                    let EdgeCurve::Circle(c) = edge.curve() else {
                        unreachable!()
                    };
                    let (a, b) = edge.strict_domain().unwrap();
                    let turn = (c.evaluate(a) - point).cross(c.evaluate(a + (b - a) / 4.0) - point);
                    assert_eq!(turn.dot(*normal) > 0.0, usage.is_forward());
                }
                assert_eq!(caps, 2);

                // dV = (R + x) dA du. The disc's second moment is A r²/4,
                // so its volume-weighted radius is R + r²/(4R).
                let volume = PI * minor * minor * major * angle;
                let centroid = base
                    + (radial * angle.sin() + sweep * (1.0 - angle.cos()))
                        * ((major + minor * minor / (4.0 * major)) / angle);
                let props = crate::measure::mass_properties(&topo, solid).unwrap();
                let measured = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
                let area = TAU * minor * (major * angle + minor);
                let surface = crate::measure::solid_surface_area(&topo, solid, 0.01).unwrap();
                assert!((surface - area).abs() < area * 1e-9, "{surface} vs {area}");
                assert!((props.mass - volume).abs() < volume * 1e-9, "{props:?}");
                assert!(
                    (measured - volume).abs() < volume * 1e-9,
                    "{measured} vs {volume}"
                );
                assert!(
                    (props.center - centroid).length() < 1e-9,
                    "{props:?} vs {centroid:?}"
                );
            }
        }
    }

    #[test]
    fn revolve_square_half_circle() {
        let mut topo = Topology::new();
        let face = make_unit_square_face(&mut topo);

        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            PI,
        )
        .unwrap();

        let solid_data = topo.solid(solid).unwrap();
        let shell = topo.shell(solid_data.outer_shell()).unwrap();

        // 180° = 2 segments × 4 profile edges + 2 planar end caps = 10 faces.
        // The unit square revolved about the Y axis has: an axis-parallel edge
        // (x=1 wall → Cylinder), two perpendicular edges (the z-faces → annular
        // Plane discs), and an on-axis edge (x=0 → degenerate NURBS).
        assert_eq!(shell.faces().len(), 10);

        let mut plane_count = 0;
        let mut cyl_count = 0;
        let mut nurbs_count = 0;
        for &fid in shell.faces() {
            match topo.face(fid).unwrap().surface() {
                FaceSurface::Plane { .. } => plane_count += 1,
                FaceSurface::Cylinder(_) => cyl_count += 1,
                FaceSurface::Nurbs(_) => nurbs_count += 1,
                _ => {}
            }
        }
        // 4 perpendicular-edge disc bands + 2 end caps.
        assert_eq!(plane_count, 6, "perpendicular bands + end caps are planar");
        assert_eq!(
            cyl_count, 2,
            "the axis-parallel wall's 2 bands are cylinders"
        );
        assert_eq!(
            nurbs_count, 2,
            "only the degenerate on-axis bands stay NURBS"
        );

        // Half revolution of a rectangle → genus-0 solid (χ=2).
        assert_euler_genus0(&topo, solid);
    }

    #[test]
    fn revolve_square_half_circle_with_shared_axis_corners() {
        let mut topo = Topology::new();
        let face = make_unit_square_face(&mut topo);

        let solid = revolve_with_options(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            PI,
            RevolveOptions::new().with_axis_corners(AxisCorners::Shared),
        )
        .unwrap();

        let solid_data = topo.solid(solid).unwrap();
        let shell = topo.shell(solid_data.outer_shell()).unwrap();

        // 180° = 2 segments × 3 swept profile edges + 2 planar end caps.
        // The unit square revolved about the Y axis has an axis-parallel edge
        // (x=1 wall → Cylinder), two perpendicular edges (disc sectors →
        // Plane) and an edge on the axis, which sweeps nothing: the two caps
        // share it.
        assert_eq!(shell.faces().len(), 8);

        let mut plane_count = 0;
        let mut cyl_count = 0;
        for &fid in shell.faces() {
            match topo.face(fid).unwrap().surface() {
                FaceSurface::Plane { .. } => plane_count += 1,
                FaceSurface::Cylinder(_) => cyl_count += 1,
                FaceSurface::Nurbs(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => {}
            }
        }
        // 4 perpendicular-edge disc bands + 2 end caps.
        assert_eq!(plane_count, 6, "perpendicular bands + end caps are planar");
        assert_eq!(
            cyl_count, 2,
            "the axis-parallel wall's 2 bands are cylinders"
        );

        // Half revolution of a rectangle → genus-0 solid (χ=2).
        assert_euler_genus0(&topo, solid);
    }

    #[test]
    fn revolve_zero_angle_error() {
        let mut topo = Topology::new();
        let face = make_unit_square_face(&mut topo);

        let result = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            0.0,
        );
        assert!(result.is_err());
    }

    #[test]
    fn revolve_zero_axis_error() {
        let mut topo = Topology::new();
        let face = make_unit_square_face(&mut topo);

        let result = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 0.0),
            PI,
        );
        assert!(result.is_err());
    }

    /// Verify that revolving a square and then tessellating produces valid meshes.
    #[test]
    fn revolve_and_tessellate_roundtrip() {
        use crate::tessellate::tessellate;

        let mut topo = Topology::new();
        let face = make_unit_square_face(&mut topo);

        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            PI,
        )
        .unwrap();

        let solid_data = topo.solid(solid).unwrap();
        let shell = topo.shell(solid_data.outer_shell()).unwrap();
        let tol = Tolerance::new();

        for &fid in shell.faces() {
            let mesh = tessellate(&topo, fid, 0.25).unwrap();
            assert!(!mesh.positions.is_empty());
            assert!(!mesh.indices.is_empty());
            assert_eq!(mesh.positions.len(), mesh.normals.len());

            for normal in &mesh.normals {
                let len = normal.length();
                assert!(
                    tol.approx_eq(len, 1.0) || tol.approx_eq(len, 0.0),
                    "normal length should be ~1.0, got {len}"
                );
            }
        }
    }

    /// Helper: create a square face with a smaller square hole.
    fn make_face_with_hole(topo: &mut Topology) -> FaceId {
        // Outer: 2×1 rectangle at x=1..3, y=0..1 (offset from Y axis).
        let outer_pts = vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
            Point3::new(3.0, 1.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
        ];
        let outer_wire =
            remus_topology::builder::make_polygon_wire(topo, &outer_pts, 1e-7).unwrap();

        // Inner: small 0.5×0.5 hole (CW winding).
        let inner_pts = vec![
            Point3::new(1.5, 0.25, 0.0),
            Point3::new(1.5, 0.75, 0.0),
            Point3::new(2.5, 0.75, 0.0),
            Point3::new(2.5, 0.25, 0.0),
        ];
        let inner_wire =
            remus_topology::builder::make_polygon_wire(topo, &inner_pts, 1e-7).unwrap();

        let normal = Vec3::new(0.0, 0.0, 1.0);
        let d = 0.0;
        let face = Face::new(
            outer_wire,
            vec![inner_wire],
            FaceSurface::Plane { normal, d },
        );
        topo.add_face(face)
    }

    #[test]
    fn revolve_face_with_hole_full_circle() {
        let mut topo = Topology::new();
        let face = make_face_with_hole(&mut topo);

        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            2.0 * PI,
        )
        .unwrap();

        let solid_data = topo.solid(solid).unwrap();
        let shell = topo.shell(solid_data.outer_shell()).unwrap();

        // Outer: 4 edges × 4 segments = 16 faces.
        // Inner: 4 edges × 4 segments = 16 faces.
        // No caps for full revolution. Total = 32.
        assert_eq!(
            shell.faces().len(),
            32,
            "full revolve with hole: 16 outer + 16 inner = 32 faces"
        );

        // Full revolution of a face with a hole creates a genus-1 solid
        // (torus-like, outer + inner passage). χ = 0.
        let chi = euler_characteristic(&topo, solid);
        assert_eq!(chi, 0, "genus-1 revolve should have χ=0, got {chi}");
    }

    #[test]
    fn revolve_face_with_hole_partial() {
        let mut topo = Topology::new();
        let face = make_face_with_hole(&mut topo);

        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            PI, // half revolution
        )
        .unwrap();

        let solid_data = topo.solid(solid).unwrap();
        let shell = topo.shell(solid_data.outer_shell()).unwrap();

        // Outer: 4 edges × 2 segments = 8 NURBS side faces.
        // Inner: 4 edges × 2 segments = 8 NURBS side faces.
        // 2 planar caps (start + end) = 2.
        // Total = 18.
        assert_eq!(
            shell.faces().len(),
            18,
            "half revolve with hole: 8 outer + 8 inner + 2 caps = 18 faces"
        );

        // Caps should have inner wires (holes).
        let faces_with_holes = shell
            .faces()
            .iter()
            .filter(|&&fid| !topo.face(fid).unwrap().inner_wires().is_empty())
            .count();
        assert_eq!(
            faces_with_holes, 2,
            "start and end caps should both have inner wire holes"
        );
    }

    #[test]
    fn revolve_face_with_hole_positive_volume() {
        let mut topo = Topology::new();
        let face = make_face_with_hole(&mut topo);

        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            2.0 * PI,
        )
        .unwrap();

        // By Pappus' centroid theorem: V = 2π × centroid_distance × area.
        // Outer: 2×1 rect at x=1..3, y=0..1. Centroid_x = 2.0, area = 2.0.
        // Inner: 1×0.5 rect at x=1.5..2.5, y=0.25..0.75. Centroid_x = 2.0, area = 0.5.
        // Net: V = 2π × (2.0×2.0 - 2.0×0.5) = 2π × 3.0 = 6π ≈ 18.85.
        let vol = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();
        let expected = 6.0 * PI;
        let rel_err = (vol - expected).abs() / expected;
        assert!(
            rel_err < 0.05,
            "revolved hollow annular volume should be ~{expected:.2}, got {vol:.2} (rel_err={rel_err:.2e})"
        );
    }

    /// Revolve a unit square 360° around Y-axis → annular solid.
    ///
    /// By Pappus' centroid theorem:
    ///   V = 2π × centroid_distance_from_axis × area
    ///
    /// Unit square at (0,0)-(1,1) on XY plane, revolved around Y-axis.
    /// Centroid distance from Y-axis (x-axis distance) = 0.5.
    /// Area = 1.0.
    /// V = 2π × 0.5 × 1.0 = π ≈ 3.1416.
    #[test]
    fn revolve_square_full_volume() {
        let mut topo = Topology::new();
        let face = make_unit_square_face(&mut topo);

        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            2.0 * PI,
        )
        .unwrap();

        let vol = crate::measure::solid_volume(&topo, solid, 0.05).unwrap();
        // V = 2π × 0.5 × 1.0 = π ≈ 3.1416
        let expected = PI;
        let rel_err = (vol - expected).abs() / expected;
        assert!(
            rel_err < 0.05,
            "full revolution of unit square should have volume π ≈ {expected:.4}, \
             got {vol:.4} (rel_err={rel_err:.2e})"
        );
    }

    /// Revolve a unit square 180° → half-annular solid.
    /// V = π × centroid_distance × area = π × 0.5 × 1.0 = π/2 ≈ 1.5708.
    #[test]
    fn revolve_square_half_volume() {
        let mut topo = Topology::new();
        let face = make_unit_square_face(&mut topo);

        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            PI,
        )
        .unwrap();

        let vol = crate::measure::solid_volume(&topo, solid, 0.05).unwrap();
        // Half revolution: V = (angle/2π) × 2π × centroid × area
        //                    = π × 0.5 × 1.0 = π/2 ≈ 1.5708
        let expected = PI / 2.0;
        let rel_err = (vol - expected).abs() / expected;
        assert!(
            rel_err < 0.05,
            "half revolution of unit square should have volume π/2 ≈ {expected:.4}, \
             got {vol:.4} (rel_err={rel_err:.2e})"
        );
    }

    /// Revolve a rectangle with offset from axis → larger annulus.
    ///
    /// Rectangle at x=2..4, y=0..3 (offset 2 units from Y-axis).
    /// Centroid_x = 3.0, area = 6.0.
    /// V = 2π × 3.0 × 6.0 = 36π ≈ 113.097.
    #[test]
    fn revolve_offset_rectangle_volume() {
        let mut topo = Topology::new();
        // Build manually: 2×3 rectangle at x=2..4, y=0..3.
        let pts = vec![
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(4.0, 3.0, 0.0),
            Point3::new(2.0, 3.0, 0.0),
        ];
        let wire = remus_topology::builder::make_polygon_wire(&mut topo, &pts, 1e-7).unwrap();
        let face = topo.add_face(remus_topology::face::Face::new(
            wire,
            vec![],
            remus_topology::face::FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));

        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            2.0 * PI,
        )
        .unwrap();

        let vol = crate::measure::solid_volume(&topo, solid, 0.05).unwrap();
        // V = 2π × centroid_x × area = 2π × 3.0 × 6.0 = 36π ≈ 113.097
        let expected = 36.0 * PI;
        let rel_err = (vol - expected).abs() / expected;
        assert!(
            rel_err < 0.05,
            "revolved offset rectangle volume should be 36π ≈ {expected:.2}, \
             got {vol:.2} (rel_err={rel_err:.2e})"
        );
    }

    /// Revolve a CW-wound profile and verify the result has correct volume.
    #[test]
    fn revolve_cw_profile_produces_correct_solid() {
        use remus_math::vec::Vec3;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::Face;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        let mut topo = Topology::new();
        let tol_val = 1e-7;

        // CW-wound rectangle at x=2..3, y=0..1, z=0 (offset from Y axis).
        // CW order when viewed from +Z: (2,0)→(2,1)→(3,1)→(3,0)
        let v0 = topo.add_vertex(Vertex::new(Point3::new(2.0, 0.0, 0.0), tol_val));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(2.0, 1.0, 0.0), tol_val));
        let v2 = topo.add_vertex(Vertex::new(Point3::new(3.0, 1.0, 0.0), tol_val));
        let v3 = topo.add_vertex(Vertex::new(Point3::new(3.0, 0.0, 0.0), tol_val));

        let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let e1 = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line));
        let e2 = topo.add_edge(Edge::new(v2, v3, EdgeCurve::Line));
        let e3 = topo.add_edge(Edge::new(v3, v0, EdgeCurve::Line));

        let wire = Wire::new(
            vec![
                OrientedEdge::new(e0, true),
                OrientedEdge::new(e1, true),
                OrientedEdge::new(e2, true),
                OrientedEdge::new(e3, true),
            ],
            true,
        )
        .unwrap();
        let wid = topo.add_wire(wire);

        // CW winding → Newell normal is -Z
        let face = topo.add_face(Face::new(
            wid,
            vec![],
            remus_topology::face::FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, -1.0),
                d: 0.0,
            },
        ));

        // Revolve 360° around Y axis
        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            2.0 * PI,
        )
        .unwrap();

        let vol = crate::measure::solid_volume(&topo, solid, 0.05).unwrap();
        // Pappus: V = 2π × centroid_x × area = 2π × 2.5 × 1.0 = 5π ≈ 15.708
        let expected = 5.0 * PI;
        let rel_err = (vol - expected).abs() / expected;
        assert!(
            rel_err < 0.05,
            "CW profile revolve volume should be 5π ≈ {expected:.2}, \
             got {vol:.2} (rel_err={rel_err:.2e})"
        );
    }

    /// A 2×3 rectangle at x=2..4, y=0..3 (planar boundary) whose *surface* is a
    /// cylinder — previously rejected by the planar-only gate. The revolve uses
    /// only the boundary, so the result matches the planar-profile case.
    fn cylinder_surface_rect(topo: &mut Topology) -> FaceId {
        let pts = vec![
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(4.0, 3.0, 0.0),
            Point3::new(2.0, 3.0, 0.0),
        ];
        let wire = remus_topology::builder::make_polygon_wire(topo, &pts, 1e-7).unwrap();
        let cyl = remus_math::surfaces::CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        topo.add_face(remus_topology::face::Face::new(
            wire,
            vec![],
            FaceSurface::Cylinder(cyl),
        ))
    }

    #[test]
    fn revolve_nonplanar_surface_full_turn_volume() {
        let mut topo = Topology::new();
        let face = cylinder_surface_rect(&mut topo);
        assert!(
            !topo.face(face).unwrap().surface().is_planar(),
            "profile surface is non-planar (a cylinder)"
        );
        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            2.0 * PI,
        )
        .unwrap();
        // Pappus: V = 2π × centroid_x × area = 2π × 3 × 6 = 36π.
        let vol = crate::measure::solid_volume(&topo, solid, 0.05).unwrap();
        let expected = 36.0 * PI;
        assert!(
            (vol - expected).abs() / expected < 0.05,
            "non-planar-surface revolve volume should be 36π, got {vol}"
        );
    }

    #[test]
    fn revolve_nonplanar_surface_partial_volume() {
        // Partial revolve closes the ends with planar caps; the planar boundary
        // makes that exact.
        let mut topo = Topology::new();
        let face = cylinder_surface_rect(&mut topo);
        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            PI,
        )
        .unwrap();
        // Half revolution: V = π × centroid_x × area = π × 3 × 6 = 18π.
        let vol = crate::measure::solid_volume(&topo, solid, 0.05).unwrap();
        let expected = 18.0 * PI;
        assert!(
            (vol - expected).abs() / expected < 0.05,
            "non-planar-surface partial revolve volume should be 18π, got {vol}"
        );
    }

    #[test]
    fn revolve_partial_nonplanar_boundary_gets_patch_caps() {
        // A genuinely non-planar polygonal boundary (corners lifted off z=0)
        // is closed by bilinear/Coons caps that are exact on the ring chords.
        // Oracle: a 180-degree sweep encloses exactly half the volume of the
        // full revolution of the same profile.
        let build = |angle: f64| -> f64 {
            let mut topo = Topology::new();
            let pts = vec![
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(4.0, 0.0, 0.6),
                Point3::new(4.0, 3.0, 0.0),
                Point3::new(2.0, 3.0, 0.6),
            ];
            let wire = remus_topology::builder::make_polygon_wire(&mut topo, &pts, 1e-7).unwrap();
            let cyl = remus_math::surfaces::CylindricalSurface::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                1.0,
            )
            .unwrap();
            let face = topo.add_face(remus_topology::face::Face::new(
                wire,
                vec![],
                FaceSurface::Cylinder(cyl),
            ));
            let solid = revolve(
                &mut topo,
                face,
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                angle,
            )
            .unwrap();
            assert!(
                crate::validate::validate_solid(&topo, solid)
                    .unwrap()
                    .is_valid(),
                "partial non-planar revolve must be a valid solid"
            );
            crate::measure::solid_volume(&topo, solid, 0.05).unwrap()
        };
        let half = build(PI);
        let full = build(2.0 * PI);
        assert!(
            (half - full / 2.0).abs() / full < 0.01,
            "half sweep should be half the full revolution: {half} vs {full}"
        );
    }

    #[test]
    fn revolve_partial_curved_boundary_leaving_cap_plane_is_rejected() {
        let mut topo = Topology::new();
        let points = [
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(4.0, 3.0, 0.0),
            Point3::new(2.0, 3.0, 0.0),
        ];
        let vertices: Vec<_> = points
            .iter()
            .map(|&point| topo.add_vertex(Vertex::new(point, 1e-7)))
            .collect();
        let curve = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![points[0], Point3::new(3.0, 0.0, 1.0), points[1]],
            vec![1.0; 3],
        )
        .unwrap();
        let mut edges = vec![OrientedEdge::new(
            topo.add_edge(Edge::new(
                vertices[0],
                vertices[1],
                EdgeCurve::NurbsCurve(curve),
            )),
            true,
        )];
        for index in 1..4 {
            edges.push(OrientedEdge::new(
                topo.add_edge(Edge::new(
                    vertices[index],
                    vertices[(index + 1) % 4],
                    EdgeCurve::Line,
                )),
                true,
            ));
        }
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        let surface = remus_math::surfaces::CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Cylinder(surface)));

        let result = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            PI,
        );
        assert!(
            result.is_err(),
            "an off-plane curve cannot bound a planar cap"
        );
    }

    #[test]
    fn revolve_partial_nonplanar_inner_wire_is_rejected() {
        let mut topo = Topology::new();
        let outer = remus_topology::builder::make_polygon_wire(
            &mut topo,
            &[
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(5.0, 0.0, 0.0),
                Point3::new(5.0, 4.0, 0.0),
                Point3::new(2.0, 4.0, 0.0),
            ],
            1e-7,
        )
        .unwrap();
        let inner = remus_topology::builder::make_polygon_wire(
            &mut topo,
            &[
                Point3::new(3.0, 1.0, 0.0),
                Point3::new(4.0, 1.0, 0.8),
                Point3::new(4.0, 2.0, 0.0),
                Point3::new(3.0, 2.0, 0.0),
            ],
            1e-7,
        )
        .unwrap();
        let face = topo.add_face(Face::new(
            outer,
            vec![inner],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));

        let result = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            PI,
        );
        assert!(
            result.is_err(),
            "an off-plane hole cannot bound a planar cap"
        );
    }

    #[test]
    fn revolve_full_nonplanar_boundary_is_accepted() {
        // A full revolution has no caps, so a genuinely non-planar boundary is
        // accepted (each boundary point traces a circle); the profile normal is
        // unused, so the boundary-vertex-count guard must not reject it.
        let mut topo = Topology::new();
        let pts = vec![
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.6),
            Point3::new(4.0, 3.0, 0.0),
            Point3::new(2.0, 3.0, 0.6),
        ];
        let wire = remus_topology::builder::make_polygon_wire(&mut topo, &pts, 1e-7).unwrap();
        let cyl = remus_math::surfaces::CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let face = topo.add_face(remus_topology::face::Face::new(
            wire,
            vec![],
            FaceSurface::Cylinder(cyl),
        ));
        let solid = revolve(
            &mut topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            2.0 * PI,
        )
        .unwrap();
        let vol = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();
        assert!(
            vol > 0.0,
            "full revolve of a non-planar boundary should have positive volume, got {vol}"
        );
    }

    /// The segmented revolve must emit an OUTWARD solid for either profile
    /// winding AND either stored plane normal, like the analytic
    /// full-revolution path already does.
    ///
    /// Wound the inward way it used to emit a consistently-wound but globally
    /// inverted shell: every downstream orientation test classified it as a
    /// hole, so GFA found no outer shell and every boolean against it dropped
    /// to the mesh fallback. `solid_volume` reports a magnitude, so only
    /// `solid_is_inverted` can see it.
    ///
    /// Ported from upstream andymai/remus#1237, which fixed this by
    /// normalizing the traversal; this fork fixes it by mirroring the
    /// construction on the sweep handedness (#59). The guarantee is the same,
    /// so the upstream case is kept as coverage.
    #[test]
    fn revolve_segmented_is_outward_for_either_winding() {
        // The kumiko corner wedge: radius 1.55..4.75, height 2.7..20.8, in the
        // XZ plane (which contains the Z axis), revolved 45°.
        let (r0, r1, z0, z1) = (1.55, 4.75, 2.7, 20.8);
        let angle = PI / 4.0;

        for ccw in [true, false] {
            for normal_y in [-1.0, 1.0] {
                let mut topo = Topology::new();
                let mut pts = vec![
                    Point3::new(r0, 0.0, z0),
                    Point3::new(r1, 0.0, z0),
                    Point3::new(r1, 0.0, z1),
                    Point3::new(r0, 0.0, z1),
                ];
                if !ccw {
                    pts.reverse();
                }
                let wire =
                    remus_topology::builder::make_polygon_wire(&mut topo, &pts, 1e-7).unwrap();
                let face = topo.add_face(remus_topology::face::Face::new(
                    wire,
                    vec![],
                    FaceSurface::Plane {
                        normal: Vec3::new(0.0, normal_y, 0.0),
                        d: 0.0,
                    },
                ));
                let solid = revolve(
                    &mut topo,
                    face,
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    angle,
                )
                .unwrap();

                assert!(
                    !crate::measure::solid_is_inverted(&topo, solid).unwrap(),
                    "wedge (ccw={ccw} normal_y={normal_y}) must be outward-oriented"
                );

                // Pappus: V = Δθ × centroid_radius × area.
                let expected = angle * (0.5 * (r0 + r1)) * ((r1 - r0) * (z1 - z0));
                let vol = crate::measure::oriented_solid_volume(&topo, solid, 0.02).unwrap();
                assert!(
                    vol > 0.0,
                    "wedge (ccw={ccw} normal_y={normal_y}) must be outward-oriented, \
                     got signed volume {vol:.3}"
                );
                let rel_err = (vol - expected).abs() / expected;
                assert!(
                    rel_err < 0.05,
                    "wedge (ccw={ccw} normal_y={normal_y}) volume should be ~{expected:.2}, \
                     got {vol:.2} (rel_err={rel_err:.2e})"
                );
            }
        }
    }

    /// The segmented path also owns FULL revolutions whose profile surface is
    /// non-planar (the analytic path takes planar profiles only), so the
    /// outward guarantee must cover them too.
    ///
    /// Ported from upstream andymai/remus#1237.
    #[test]
    fn revolve_segmented_full_turn_is_outward_for_either_winding() {
        for ccw in [true, false] {
            let mut topo = Topology::new();
            let mut pts = vec![
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
                Point3::new(4.0, 3.0, 0.0),
                Point3::new(2.0, 3.0, 0.0),
            ];
            if !ccw {
                pts.reverse();
            }
            let wire = remus_topology::builder::make_polygon_wire(&mut topo, &pts, 1e-7).unwrap();
            let cyl = remus_math::surfaces::CylindricalSurface::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                1.0,
            )
            .unwrap();
            let face = topo.add_face(remus_topology::face::Face::new(
                wire,
                vec![],
                FaceSurface::Cylinder(cyl),
            ));
            let solid = revolve(
                &mut topo,
                face,
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                2.0 * PI,
            )
            .unwrap();

            assert!(
                !crate::measure::solid_is_inverted(&topo, solid).unwrap(),
                "full segmented revolve (ccw={ccw}) must be outward-oriented"
            );

            let expected = 2.0 * PI * 3.0 * 6.0;
            let vol = crate::measure::oriented_solid_volume(&topo, solid, 0.02).unwrap();
            assert!(
                vol > 0.0,
                "full segmented revolve (ccw={ccw}) must be outward-oriented, \
                 got signed volume {vol:.3}"
            );
            let rel_err = (vol - expected).abs() / expected;
            assert!(
                rel_err < 0.05,
                "full segmented revolve (ccw={ccw}) volume should be ~{expected:.2}, \
                 got {vol:.2} (rel_err={rel_err:.2e})"
            );
        }
    }
}

#[cfg(test)]
mod crossing_tests;
#[cfg(test)]
mod holed_turn_tests;
#[cfg(test)]
mod polar_tests;
