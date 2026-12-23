// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Convert NURBS geometry to analytic (elementary) surfaces and curves
//! where possible.

use remus_math::curves::{Circle3D, Ellipse3D, Hyperbola3D, Parabola3D};
use remus_math::tolerance::Tolerance;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use remus_geometry::convert::{
    RecognizedCurve, RecognizedSurface, recognize_curve, recognize_surface,
};

use super::curve_bounds::{refined_peak, trim_parameters, trimmed_piece_poles};
use crate::HealError;

pub(crate) type EdgeConversion = (EdgeId, EdgeCurve, Option<(f64, f64)>);

/// Try to recognize and replace NURBS surfaces with analytic equivalents.
///
/// Returns the number of surfaces converted.
///
/// # Errors
///
/// Returns [`HealError`] if entity lookups fail.
pub fn convert_to_elementary(
    topo: &mut Topology,
    solid_id: SolidId,
    tolerance: &Tolerance,
) -> Result<usize, HealError> {
    // Walk outer shell *and* inner (cavity) shells via the topology
    // explorer helper. Hollow solids (cavities from `shell_op` or
    // boolean cuts) hold faces in `Solid::inner_shells()`, and
    // visiting only the outer shell would silently leave those faces
    // unconverted.
    let face_ids: Vec<FaceId> = solid_faces(topo, solid_id)?;

    let mut converted = 0;

    let surfaces: Vec<(FaceId, FaceSurface)> = face_ids
        .iter()
        .map(|&fid| topo.face(fid).map(|f| (fid, f.surface().clone())))
        .collect::<Result<Vec<_>, _>>()?;

    for (fid, surface) in &surfaces {
        if let FaceSurface::Nurbs(nurbs) = surface {
            match recognize_surface(nurbs, tolerance.linear) {
                RecognizedSurface::Plane { normal, d } => {
                    let face = topo.face_mut(*fid)?;
                    face.set_surface(FaceSurface::Plane { normal, d });
                    converted += 1;
                }
                RecognizedSurface::Cylinder {
                    origin,
                    axis,
                    radius,
                } => {
                    if let Ok(cyl) =
                        remus_math::surfaces::CylindricalSurface::new(origin, axis, radius)
                    {
                        let face = topo.face_mut(*fid)?;
                        face.set_surface(FaceSurface::Cylinder(cyl));
                        converted += 1;
                    }
                }
                RecognizedSurface::Sphere { center, radius } => {
                    if let Ok(sph) = remus_math::surfaces::SphericalSurface::new(center, radius) {
                        let face = topo.face_mut(*fid)?;
                        face.set_surface(FaceSurface::Sphere(sph));
                        converted += 1;
                    }
                }
                RecognizedSurface::Cone {
                    apex,
                    axis,
                    half_angle,
                } => {
                    if let Ok(cone) =
                        remus_math::surfaces::ConicalSurface::new(apex, axis, half_angle)
                    {
                        let face = topo.face_mut(*fid)?;
                        face.set_surface(FaceSurface::Cone(cone));
                        converted += 1;
                    }
                }
                RecognizedSurface::Torus {
                    center,
                    axis,
                    major_radius,
                    minor_radius,
                } => {
                    if let Ok(torus) = remus_math::surfaces::ToroidalSurface::with_axis(
                        center,
                        major_radius,
                        minor_radius,
                        axis,
                    ) {
                        let face = topo.face_mut(*fid)?;
                        face.set_surface(FaceSurface::Torus(torus));
                        converted += 1;
                    }
                }
                RecognizedSurface::NotRecognized => {}
            }
        }
    }

    Ok(converted)
}

/// Try to recognize and replace NURBS edges with analytic curves.
///
/// Iterates every edge in the solid; if the edge has an
/// [`EdgeCurve::NurbsCurve`] that
/// `recognize_curve` identifies as a line, circle, or ellipse, replaces the edge's
/// curve with the analytic form. Returns the number of curves
/// converted.
///
/// Hyperbolic and parabolic arcs convert to
/// [`EdgeCurve::Hyperbola`] / [`EdgeCurve::Parabola`]. Both carry the
/// recognized in-plane axis explicitly (via `with_axes`), because
/// `Hyperbola3D::new` / `Parabola3D::new` derive that axis from an
/// arbitrary perpendicular and would silently rotate the curve within
/// its plane. Ellipses carry it for the same reason: `Ellipse3D::new`
/// would put `semi_major` along a frame of its own choosing, which is a
/// rotation for every ellipse that is not a circle.
///
/// # Errors
///
/// Returns [`HealError`] if entity lookups fail.
pub fn convert_edges_to_elementary(
    topo: &mut Topology,
    solid_id: SolidId,
    tolerance: &Tolerance,
) -> Result<usize, HealError> {
    for (label, value) in [
        ("linear", tolerance.linear),
        ("angular", tolerance.angular),
        ("relative", tolerance.relative),
    ] {
        if !value.is_finite() || value.is_sign_negative() {
            return Err(HealError::InvalidConfig(format!(
                "invalid {label} conversion tolerance {value}"
            )));
        }
    }
    let edge_ids = solid_edge_ids(topo, solid_id)?;

    let mut conversions: Vec<EdgeConversion> = Vec::new();
    for eid in edge_ids {
        if let Some(conversion) = plan_edge_conversion(topo, eid, tolerance.linear)? {
            conversions.push(conversion);
        }
    }

    for (eid, curve, trim) in &conversions {
        let edge = topo.edge_mut(*eid)?;
        edge.set_curve(curve.clone());
        edge.set_trim(*trim);
    }

    Ok(conversions.len())
}

/// Every edge bounding a face of `solid_id` (outer and inner shells), once
/// each, in the order the faces' wires first reach it.
pub(crate) fn solid_edge_ids(topo: &Topology, solid_id: SolidId) -> Result<Vec<EdgeId>, HealError> {
    let mut edge_ids: Vec<EdgeId> = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for fid in solid_faces(topo, solid_id)? {
        let face = topo.face(fid)?;
        for &wid in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            for oe in topo.wire(wid)?.edges() {
                let eid = oe.edge();
                if seen.insert(eid.index()) {
                    edge_ids.push(eid);
                }
            }
        }
    }
    Ok(edge_ids)
}

/// The analytic curve and trim that replace one NURBS edge, read at
/// `tolerance`: `None` for an edge that is already analytic or is not
/// recognized.
///
/// # Errors
///
/// Returns [`HealError`] for invalid vertex or edge tolerances, an edge
/// whose curve misses its vertices, or a recognized curve whose parameter
/// map fails.
pub(crate) fn plan_edge_conversion(
    topo: &Topology,
    eid: EdgeId,
    tolerance: f64,
) -> Result<Option<EdgeConversion>, HealError> {
    let edge = topo.edge(eid)?;
    let nurbs = match edge.curve() {
        EdgeCurve::NurbsCurve(n) => n.clone(),
        // Already analytic — nothing to convert.
        EdgeCurve::Line
        | EdgeCurve::Circle(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return Ok(None),
    };
    let start_vertex = topo.vertex(edge.start())?;
    let end_vertex = topo.vertex(edge.end())?;
    for (label, value) in [
        ("start vertex", start_vertex.tolerance()),
        ("end vertex", end_vertex.tolerance()),
    ] {
        if !value.is_finite() || value.is_sign_negative() {
            return Err(HealError::UpgradeFailed(format!(
                "edge {eid:?} has invalid {label} tolerance {value}"
            )));
        }
    }
    if let Some(value) = edge.tolerance()
        && (!value.is_finite() || value.is_sign_negative())
    {
        return Err(HealError::UpgradeFailed(format!(
            "edge {eid:?} has invalid explicit tolerance {value}"
        )));
    }
    let source_domain = edge.strict_domain().map_err(|error| {
        HealError::UpgradeFailed(format!("edge {eid:?} cannot be converted: {error}"))
    })?;
    let endpoint_tolerance =
        edge.effective_tolerance(start_vertex.tolerance().max(end_vertex.tolerance()));
    validate_source_endpoints(
        eid,
        &nurbs,
        source_domain,
        start_vertex.point(),
        end_vertex.point(),
        endpoint_tolerance,
    )?;

    let planned = match recognize_curve(&nurbs, tolerance) {
        RecognizedCurve::Circle {
            center,
            normal,
            radius,
        } => {
            if let Ok(c) = Circle3D::new(center, normal, radius) {
                let curve = EdgeCurve::Circle(c);
                let trim = mapped_trim(eid, &nurbs, source_domain, &curve, endpoint_tolerance)?;
                Some((curve, Some(trim)))
            } else {
                None
            }
        }
        RecognizedCurve::Ellipse {
            center,
            normal,
            u_axis,
            semi_major,
            semi_minor,
        } => {
            // `with_axes`, not `new`: `Ellipse3D::new` derives its own
            // in-plane frame from the normal alone (`Frame3::from_normal`)
            // and puts `semi_major` along it, so the recognized major-axis
            // direction is replaced by an arbitrary one. That rotates the
            // ellipse inside its plane by the angle between the two
            // frames — a different point set, published as an exact
            // analytic conversion. Only a circle is exempt, because
            // rotation about its own normal is the identity on it.
            //
            // The recognizer's `u_axis` is an eigenvector, so its sign is
            // arbitrary, but unlike the hyperbola that costs nothing
            // here: taking `v = normal × u` flips `v` with `u`, and a
            // 180° rotation maps an ellipse onto itself. Only the
            // parameter origin moves, and `domain_with_endpoints`
            // re-projects the edge's vertices onto whatever frame it is
            // given, so the trimmed arc is unaffected.
            let v_axis = normal.cross(u_axis);
            if let Ok(e) =
                Ellipse3D::with_axes(center, normal, semi_major, semi_minor, u_axis, v_axis)
            {
                let curve = EdgeCurve::Ellipse(e);
                let trim = mapped_trim(eid, &nurbs, source_domain, &curve, endpoint_tolerance)?;
                Some((curve, Some(trim)))
            } else {
                None
            }
        }
        RecognizedCurve::Line { .. } => {
            // EdgeCurve::Line stores no geometry — vertex
            // positions imply the line. Replace the NURBS with
            // the implicit Line variant.
            validate_line_conversion(
                eid,
                &nurbs,
                source_domain,
                start_vertex.point(),
                end_vertex.point(),
                endpoint_tolerance,
            )?;
            Some((EdgeCurve::Line, None))
        }
        RecognizedCurve::Hyperbola {
            center,
            normal,
            u_axis,
            semi_major,
            semi_minor,
        } => {
            // `with_axes`, not `new`: `Hyperbola3D::new` picks an
            // arbitrary in-plane u-axis, which would rotate the branch
            // inside its plane and yield a different point set.
            //
            // The recognizer's u_axis is an eigenvector, so its SIGN is
            // arbitrary (`0.5·atan2(B, A−C)` always lands in the
            // half-plane `cos θ ≥ 0`). `Hyperbola3D` represents only
            // the `+u` branch, so an unflipped axis would mirror the
            // edge onto the opposite branch — the classic silent
            // wrong-geometry conversion. Pick the sign from the curve
            // itself.
            let u_axis = orient_hyperbola_axis(&nurbs, center, u_axis);
            if let Ok(h) = Hyperbola3D::with_axes(center, normal, u_axis, semi_major, semi_minor) {
                let curve = EdgeCurve::Hyperbola(h);
                let trim = mapped_trim(eid, &nurbs, source_domain, &curve, endpoint_tolerance)?;
                Some((curve, Some(trim)))
            } else {
                None
            }
        }
        RecognizedCurve::Parabola {
            vertex,
            normal,
            axis_dir,
            focal_length,
        } => {
            // The recognized `normal` fixes the parabola's plane, which
            // `Parabola3D::new` cannot represent (it takes only the
            // symmetry axis). `u_axis = normal × axis_dir` recovers the
            // in-plane direction, so the plane survives the conversion.
            let u_axis = normal.cross(axis_dir);
            if let Ok(p) = Parabola3D::with_axes(vertex, axis_dir, u_axis, focal_length) {
                let curve = EdgeCurve::Parabola(p);
                let trim = mapped_trim(eid, &nurbs, source_domain, &curve, endpoint_tolerance)?;
                Some((curve, Some(trim)))
            } else {
                None
            }
        }
        RecognizedCurve::NotRecognized => None,
    };
    Ok(planned.map(|(curve, trim)| (eid, curve, trim)))
}

fn validate_source_endpoints(
    edge_id: EdgeId,
    source: &remus_math::nurbs::curve::NurbsCurve,
    (t0, t1): (f64, f64),
    start: remus_math::vec::Point3,
    end: remus_math::vec::Point3,
    tolerance: f64,
) -> Result<(), HealError> {
    for (label, parameter, expected) in [("start", t0, start), ("end", t1, end)] {
        let residual = (source.evaluate(parameter) - expected).length();
        if !residual.is_finite() || residual > tolerance {
            return Err(HealError::UpgradeFailed(format!(
                "edge {edge_id:?} source {label} residual {residual} exceeds tolerance {tolerance}"
            )));
        }
    }
    Ok(())
}

fn mapped_trim(
    edge_id: EdgeId,
    source: &remus_math::nurbs::curve::NurbsCurve,
    (source_t0, source_t1): (f64, f64),
    target: &EdgeCurve,
    tolerance: f64,
) -> Result<(f64, f64), HealError> {
    let project = |point| -> Result<f64, HealError> {
        match target {
            EdgeCurve::Circle(curve) => Ok(curve.project(point)),
            EdgeCurve::Ellipse(curve) => Ok(curve.project(point)),
            EdgeCurve::Hyperbola(curve) => Ok(curve.project(point)),
            EdgeCurve::Parabola(curve) => Ok(curve.project(point)),
            EdgeCurve::Line | EdgeCurve::NurbsCurve(_) => Err(HealError::UpgradeFailed(format!(
                "edge {edge_id:?} has no analytic parameter map"
            ))),
        }
    };
    // How far the source point at `t` lies from its foot on the target.
    let residual_at = |t: f64| -> f64 {
        let source_point = source.evaluate(t);
        project(source_point).map_or(f64::INFINITY, |parameter| {
            (target.evaluate_with_endpoints(parameter, source_point, source_point) - source_point)
                .length()
        })
    };

    // The source read at every knot inside its trim and between them, so a
    // span the target misses cannot hide between samples.
    let parameters = trim_parameters(
        &EdgeCurve::NurbsCurve(source.clone()),
        (source_t0, source_t1),
    );
    let periodic = matches!(target, EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_));
    let mut mapped: Vec<f64> = Vec::with_capacity(parameters.len());
    for &source_parameter in &parameters {
        let source_point = source.evaluate(source_parameter);
        let raw_parameter = project(source_point)?;
        let parameter = if periodic {
            if let Some(previous) = mapped.last().copied() {
                previous
                    + (raw_parameter - previous + std::f64::consts::PI)
                        .rem_euclid(std::f64::consts::TAU)
                    - std::f64::consts::PI
            } else {
                raw_parameter
            }
        } else {
            raw_parameter
        };
        let residual = (target.evaluate_with_endpoints(parameter, source_point, source_point)
            - source_point)
            .length();
        if !parameter.is_finite() || !residual.is_finite() || residual > tolerance {
            return Err(HealError::UpgradeFailed(format!(
                "edge {edge_id:?} analytic conversion residual {residual} at parameter {source_parameter} exceeds tolerance {tolerance}"
            )));
        }
        mapped.push(parameter);
    }
    // Between samples: each sampled peak of the residual refined.
    let peak = refined_peak(&parameters, residual_at);
    if !peak.is_finite() || peak > tolerance {
        return Err(HealError::UpgradeFailed(format!(
            "edge {edge_id:?} analytic conversion residual {peak} between samples exceeds tolerance {tolerance}"
        )));
    }

    let last = mapped.len() - 1;
    let direction = (mapped[last] - mapped[0]).signum();
    if direction == 0.0
        || mapped
            .windows(2)
            .any(|pair| (pair[1] - pair[0]) * direction < -64.0 * f64::EPSILON)
    {
        return Err(HealError::UpgradeFailed(format!(
            "edge {edge_id:?} analytic parameter map is ambiguous or non-monotone"
        )));
    }
    let trim = (mapped[0], mapped[last]);
    let span = (trim.1 - trim.0).abs();
    if !trim.0.is_finite()
        || !trim.1.is_finite()
        || span == 0.0
        || (periodic && span > std::f64::consts::TAU + 4.0 * f64::EPSILON)
    {
        return Err(HealError::UpgradeFailed(format!(
            "edge {edge_id:?} mapped trim [{}, {}] is invalid",
            trim.0, trim.1
        )));
    }
    Ok(trim)
}

/// Whether the trimmed source is the segment from `start` to `end`: every
/// pole of the trimmed piece itself (cut out by exact knot insertion)
/// within `tolerance` of the line (so the whole trimmed curve is, by the
/// convex hull) and between its ends (so the curve never overshoots one),
/// and the curve running along it from one end to the other without
/// turning back, read at every knot and between.
fn validate_line_conversion(
    edge_id: EdgeId,
    source: &remus_math::nurbs::curve::NurbsCurve,
    (t0, t1): (f64, f64),
    start: remus_math::vec::Point3,
    end: remus_math::vec::Point3,
    tolerance: f64,
) -> Result<(), HealError> {
    let chord = end - start;
    let length_squared = chord.dot(chord);
    if !length_squared.is_normal() {
        return Err(HealError::UpgradeFailed(format!(
            "edge {edge_id:?} cannot convert a degenerate NURBS to Line"
        )));
    }
    let off_line = |point: remus_math::vec::Point3| {
        let fraction = (point - start).dot(chord) / length_squared;
        ((point - (start + chord * fraction)).length(), fraction)
    };
    // Only the plain case is read: every number in the normal range and
    // each trim end on a knot or clear of every one. Anything else (a cut
    // a hair from a knot, a subnormal trim) stays a NURBS.
    if let Err(reason) = plain_line_trim(source, (t0, t1), tolerance) {
        return Err(HealError::UpgradeFailed(format!(
            "edge {edge_id:?} is not read as a line: {reason}"
        )));
    }
    // Only the piece the trim keeps: the poles of whole spans also stand
    // for curve past the trim, which says nothing about its ends and, far
    // from it, rounds by more than the tolerance.
    let Some((piece, rounding)) = trimmed_piece_poles(source, (t0, t1)) else {
        return Err(HealError::UpgradeFailed(format!(
            "edge {edge_id:?} trimmed piece cannot be cut from its NURBS (or has a weight that is not positive)"
        )));
    };
    // The insertion's convex combinations, and the residual and fraction
    // themselves, round each coordinate by a few units in the last place
    // of the largest one.
    let magnitude = piece
        .iter()
        .chain([&start, &end])
        .map(|point| point.x().abs().max(point.y().abs()).max(point.z().abs()))
        .fold(0.0_f64, f64::max);
    // Where the cut itself may round past a sixteenth of the tolerance,
    // the reading is not the plain case: refuse, and the edge stays a NURBS.
    if rounding > tolerance / 16.0 {
        return Err(HealError::UpgradeFailed(format!(
            "edge {edge_id:?} cannot be read as a line within tolerance {tolerance}: its cut rounds by {rounding}"
        )));
    }
    // A pole is read on the line only when it stays there however far its
    // cut and this reading rounded it: the rounding narrows the band, it
    // never widens it, so a curve off the line by more than the tolerance
    // is never taken for one.
    let reach = tolerance - rounding - 64.0 * f64::EPSILON * magnitude - NORM_UNDERFLOW;
    if reach.is_nan() || reach <= 0.0 {
        return Err(HealError::UpgradeFailed(format!(
            "edge {edge_id:?} cannot be read as a line within tolerance {tolerance}: its poles round by {rounding} at magnitude {magnitude}"
        )));
    }
    let length = length_squared.sqrt();
    // Each pole within `reach` of the segment itself (its nearest end past
    // either end, never the line alone): the piece's weights are positive,
    // so the curve lies in its poles' hull, and the band round a segment is
    // convex, so the whole piece lies within the tolerance of the segment.
    for pole in piece {
        let (residual, fraction) = off_line(pole);
        let distance = if fraction < 0.0 {
            (pole - start).length()
        } else if fraction > 1.0 {
            (pole - end).length()
        } else {
            residual
        };
        if !distance.is_finite() || !fraction.is_finite() || distance > reach {
            let what = if (0.0..=1.0).contains(&fraction) {
                "pole residual"
            } else {
                "pole lies past an end of the segment:"
            };
            return Err(HealError::UpgradeFailed(format!(
                "edge {edge_id:?} line conversion {what} {distance} exceeds tolerance {tolerance}"
            )));
        }
    }
    let slack = tolerance / length;
    // Along the line: never back by more than the tolerance.
    let mut previous = f64::NEG_INFINITY;
    for t in trim_parameters(&EdgeCurve::NurbsCurve(source.clone()), (t0, t1)) {
        let (_, fraction) = off_line(source.evaluate(t));
        if !fraction.is_finite()
            || fraction < -slack
            || fraction > 1.0 + slack
            || fraction < previous - slack
        {
            return Err(HealError::UpgradeFailed(format!(
                "edge {edge_id:?} turns back along its line at parameter {t}"
            )));
        }
        previous = previous.max(fraction);
    }
    Ok(())
}

/// The least tolerance the line check reads: squares of distances below
/// about `1e-154` underflow, so a tolerance this far above them leaves a
/// fixed margin (`NORM_UNDERFLOW`) room to cover what a norm loses there.
const PLAIN_LEAST_TOLERANCE: f64 = 1e-100;

/// A bound on what a norm of three components loses when their squares
/// underflow: each square below the normal range is off by at most the
/// least normal, so the norm by at most `√(3 · MIN_POSITIVE)` < `1e-150`.
const NORM_UNDERFLOW: f64 = 1e-150;

/// Whether a trimmed NURBS is the plain case the line check reads: the
/// tolerance far above the underflow range, every
/// knot, weight, coordinate and trim end zero or in the normal range, and
/// each trim end on a knot or at least a millionth of the domain from
/// every one.
fn plain_line_trim(
    source: &remus_math::nurbs::curve::NurbsCurve,
    (t0, t1): (f64, f64),
    tolerance: f64,
) -> Result<(), &'static str> {
    // Distances are read through their squares; a tolerance far above the
    // range where those underflow keeps every loss there negligible.
    if tolerance.is_nan() || tolerance < PLAIN_LEAST_TOLERANCE {
        return Err("its tolerance lies too near the underflow range");
    }
    let plain = |value: f64| value == 0.0 || value.is_normal();
    let numbers_plain = source.knots().iter().all(|&k| plain(k))
        && source.weights().iter().all(|&w| plain(w))
        && source
            .control_points()
            .iter()
            .all(|p| plain(p.x()) && plain(p.y()) && plain(p.z()))
        && plain(t0)
        && plain(t1);
    if !numbers_plain {
        return Err("a number of it lies outside the normal range");
    }
    let (low, high) = source.domain();
    let clearance = 1e-6 * (high - low);
    if !clearance.is_normal() {
        return Err("its domain is too narrow");
    }
    #[allow(clippy::float_cmp)]
    let clear = |t: f64| {
        source
            .knots()
            .iter()
            .all(|&knot| knot == t || (knot - t).abs() >= clearance)
    };
    if clear(t0) && clear(t1) {
        Ok(())
    } else {
        Err("a trim end lies off a knot but within a millionth of its domain of one")
    }
}

/// Choose the sign of a recognized hyperbola's real axis so it points at
/// the branch the curve actually lies on.
///
/// `try_recognize_hyperbola` returns an eigenvector, which is defined only
/// up to sign, while [`Hyperbola3D`] represents just the `+u_axis` branch.
/// Sampling the source curve and taking the sign of `(P − center)·u_axis`
/// resolves it exactly: every point of one branch has the same sign of that
/// projection, and `|(P − center)·u| ≥ semi_major > 0` there, so the test
/// never sits near zero and needs no tolerance.
fn orient_hyperbola_axis(
    nurbs: &remus_math::nurbs::curve::NurbsCurve,
    center: remus_math::vec::Point3,
    u_axis: remus_math::vec::Vec3,
) -> remus_math::vec::Vec3 {
    let (t0, t1) = nurbs.domain();
    let sample = nurbs.evaluate(f64::midpoint(t0, t1));
    if (sample - center).dot(u_axis) < 0.0 {
        -u_axis
    } else {
        u_axis
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use super::*;
    use remus_geometry::convert::curve_to_nurbs::circle_to_nurbs;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::edge::Edge;
    use remus_topology::face::Face;
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    #[test]
    fn convert_edges_to_elementary_recovers_circle() {
        // Build a minimal solid with one face whose boundary contains
        // a NURBS edge that's actually a full circle. After running
        // `convert_edges_to_elementary`, the edge should be a Circle3D
        // EdgeCurve.
        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.5).unwrap();
        let nurbs = circle_to_nurbs(&circle, 0.0, std::f64::consts::TAU).unwrap();

        // Closed circle: start_vertex == end_vertex. Use the NURBS carrier's
        // own seam; its parameter frame need not share Circle3D's u-axis.
        let domain = nurbs.domain();
        let v = topo.add_vertex(Vertex::new(nurbs.evaluate(domain.0), 1e-7));
        let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(nurbs));
        edge.set_trim(Some(domain));
        let edge_id = topo.add_edge(edge);

        // Wrap in a wire / face / shell / solid scaffold so the iterator
        // in `convert_edges_to_elementary` can find the edge.
        let wire = Wire::new(vec![OrientedEdge::new(edge_id, true)], true).unwrap();
        let wid = topo.add_wire(wire);
        let face_id = topo.add_face(Face::new(
            wid,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let shell_id = topo.add_shell(Shell::new(vec![face_id]).unwrap());
        let solid_id = topo.add_solid(Solid::new(shell_id, vec![]));

        let tol = Tolerance::new();
        let n = convert_edges_to_elementary(&mut topo, solid_id, &tol).unwrap();
        assert_eq!(n, 1, "expected 1 conversion, got {n}");

        // Verify the edge is now Circle3D, not NurbsCurve.
        let edge = topo.edge(edge_id).unwrap();
        let (mapped_start, mapped_end) = edge.strict_domain().unwrap();
        assert!(((mapped_end - mapped_start).abs() - std::f64::consts::TAU).abs() < 1e-12);
        match edge.curve() {
            EdgeCurve::Circle(c) => {
                assert!(
                    (c.radius() - 2.5).abs() < 1e-6,
                    "radius {} vs 2.5",
                    c.radius()
                );
            }
            other => panic!("expected Circle, got {other:?}"),
        }
    }

    #[test]
    fn convert_edges_skips_already_analytic() {
        // An edge that's already EdgeCurve::Line should not be touched.
        let mut topo = Topology::new();
        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let edge_id = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));

        // Build the minimum scaffold (degenerate face/shell/solid).
        let wire = Wire::new(vec![OrientedEdge::new(edge_id, true)], false).unwrap();
        let wid = topo.add_wire(wire);
        let face_id = topo.add_face(Face::new(
            wid,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let shell_id = topo.add_shell(Shell::new(vec![face_id]).unwrap());
        let solid_id = topo.add_solid(Solid::new(shell_id, vec![]));

        let tol = Tolerance::new();
        let n = convert_edges_to_elementary(&mut topo, solid_id, &tol).unwrap();
        assert_eq!(n, 0, "Line edges shouldn't be converted, got {n}");
    }

    #[test]
    fn convert_walks_inner_shells() {
        // A solid with both an outer shell and an inner (cavity) shell
        // should have faces recognized on BOTH shells. Regression for
        // the prior outer-shell-only behavior, which silently left
        // cavity faces unconverted in hollow solids.
        use crate::construct::convert_surface::sphere_to_nurbs;
        use remus_math::surfaces::SphericalSurface;

        let mut topo = Topology::new();

        // Build two scaffolds — an outer "face" (planar) and an inner
        // "face" carrying a NURBS sphere surface that should be
        // recognized back as Sphere.
        let outer_face = {
            let v = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
            let edge_id = topo.add_edge(Edge::new(v, v, EdgeCurve::Line));
            let wire = Wire::new(vec![OrientedEdge::new(edge_id, true)], true).unwrap();
            let wid = topo.add_wire(wire);
            topo.add_face(Face::new(
                wid,
                vec![],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    d: 0.0,
                },
            ))
        };

        let sphere = SphericalSurface::new(Point3::new(5.0, 0.0, 0.0), 1.0).unwrap();
        let nurbs_sphere = sphere_to_nurbs(&sphere).unwrap();
        let inner_face = {
            let v = topo.add_vertex(Vertex::new(Point3::new(6.0, 0.0, 0.0), 1e-7));
            let edge_id = topo.add_edge(Edge::new(v, v, EdgeCurve::Line));
            let wire = Wire::new(vec![OrientedEdge::new(edge_id, true)], true).unwrap();
            let wid = topo.add_wire(wire);
            topo.add_face(Face::new(wid, vec![], FaceSurface::Nurbs(nurbs_sphere)))
        };

        let outer_shell = topo.add_shell(Shell::new(vec![outer_face]).unwrap());
        let inner_shell = topo.add_shell(Shell::new(vec![inner_face]).unwrap());
        let solid_id = topo.add_solid(Solid::new(outer_shell, vec![inner_shell]));

        let tol = Tolerance::new();
        let converted = convert_to_elementary(&mut topo, solid_id, &tol).unwrap();
        assert_eq!(
            converted, 1,
            "should have converted the cavity-shell sphere face, got {converted}"
        );

        // The outer face was already analytic; the inner-shell face
        // should now be Sphere, not NURBS.
        assert!(matches!(
            topo.face(outer_face).unwrap().surface(),
            FaceSurface::Plane { .. }
        ));
        match topo.face(inner_face).unwrap().surface() {
            FaceSurface::Sphere(s) => {
                assert!(
                    (s.radius() - 1.0).abs() < 1e-6,
                    "recovered sphere radius {} should be ~1.0",
                    s.radius()
                );
            }
            other => panic!("expected inner-shell face to be Sphere, got {other:?}"),
        }
    }

    #[test]
    fn converts_a_rotated_ellipse_without_rotating_it() {
        // The recognizer returns the major-axis direction it measured.
        // `Ellipse3D::new` ignores it and derives its own in-plane frame
        // from the normal alone, which rotates the ellipse inside its
        // plane by whatever angle separates the two frames. The result is
        // published as an exact analytic conversion with no refusal.
        //
        // This case is built deliberately OFF the axes (major axis at 37°
        // in its plane) and deliberately non-circular (a/b = 2.5). Both
        // matter: an axis-aligned ellipse passes whether or not the u_axis
        // survives, and rotation is the identity on a circle.
        //
        // Swept at 1x/1000x/0.001x because the recognizer's conic residual
        // is compared against a LINEAR tolerance.
        use remus_geometry::convert::curve_to_nurbs::ellipse_to_nurbs;

        for k in [1.0_f64, 1000.0, 0.001] {
            // Closed form, written out here rather than taken from the
            // kernel: the source frame is stated, not derived.
            let theta = 37.0_f64.to_radians();
            let normal = Vec3::new(0.0, 0.0, 1.0);
            let u_src = Vec3::new(theta.cos(), theta.sin(), 0.0);
            let v_src = Vec3::new(-theta.sin(), theta.cos(), 0.0);
            let center = Point3::new(0.4 * k, -0.7 * k, 1.1 * k);
            let (a, b) = (3.0 * k, 1.2 * k);

            let src = Ellipse3D::with_axes(center, normal, a, b, u_src, v_src).unwrap();
            let (t0, t1) = (0.3, 2.4);
            let nurbs = ellipse_to_nurbs(&src, t0, t1).unwrap();

            let mut topo = Topology::new();
            let v0 = topo.add_vertex(Vertex::new(src.evaluate(t0), 1e-7 * k));
            let v1 = topo.add_vertex(Vertex::new(src.evaluate(t1), 1e-7 * k));
            let domain = nurbs.domain();
            let mut edge = Edge::new(v0, v1, EdgeCurve::NurbsCurve(nurbs));
            edge.set_trim(Some(domain));
            let eid = topo.add_edge(edge);
            let solid_id = scaffold(&mut topo, eid);

            let mut tol = Tolerance::new();
            tol.linear *= k;
            let n = convert_edges_to_elementary(&mut topo, solid_id, &tol).unwrap();
            assert_eq!(n, 1, "expected one conversion at {k}x, got {n}");

            let EdgeCurve::Ellipse(got) = topo.edge(eid).unwrap().curve() else {
                panic!(
                    "expected Ellipse at {k}x, got {:?}",
                    topo.edge(eid).unwrap().curve()
                );
            };
            assert!(topo.edge(eid).unwrap().strict_domain().is_ok());

            assert!(
                (got.semi_major() - a).abs() < 1e-6 * a && (got.semi_minor() - b).abs() < 1e-6 * b,
                "semi-axes {}/{} vs {a}/{b} at {k}x",
                got.semi_major(),
                got.semi_minor()
            );

            // The major axis must point along the source's, up to sign —
            // a 180° flip maps an ellipse onto itself, a 37° one does not.
            let align = got.u_axis().dot(u_src).abs();
            assert!(
                align > 1.0 - 1e-9,
                "recovered major axis {:?} is rotated off the source {u_src:?} by {:.3}° at {k}x",
                got.u_axis(),
                align.clamp(-1.0, 1.0).acos().to_degrees()
            );

            // Point-set check against a hand-derived closed form: every
            // point of the SOURCE ellipse must satisfy the recovered
            // ellipse's implicit equation (x/a)² + (y/b)² = 1 and lie in
            // its plane. This is what "the same ellipse set" would mean.
            for i in 0..24 {
                let t = f64::from(i) * std::f64::consts::TAU / 24.0;
                let p = center + u_src * (a * t.cos()) + v_src * (b * t.sin());
                let d = p - got.center();
                let x = d.dot(got.u_axis());
                let y = d.dot(got.v_axis());
                let z = d.dot(got.normal());
                assert!(
                    z.abs() < 1e-9 * k,
                    "source point is {z} out of the recovered plane at {k}x"
                );
                let resid = (x / got.semi_major()).hypot(y / got.semi_minor()) - 1.0;
                assert!(
                    resid.abs() < 1e-9,
                    "source point at t={t:.3} misses the recovered ellipse by \
                     implicit residual {resid:.3e} at {k}x — the converted curve \
                     is a different point set",
                );
            }
        }
    }

    // ── Unbounded conics ──────────────────────────────────────────────
    //
    // The reference values below are the parameters the source curve was
    // BUILT from, so the assertions compare a recovered curve against a
    // known-exact input rather than against another kernel routine.

    use crate::construct::convert_curve::{hyperbola_to_nurbs, parabola_to_nurbs};
    use remus_math::curves::{Hyperbola3D, Parabola3D};

    /// Wrap a single edge in the minimum face/shell/solid scaffold the
    /// converter's iterator needs.
    fn scaffold(topo: &mut Topology, edge_id: EdgeId) -> SolidId {
        let wire = Wire::new(vec![OrientedEdge::new(edge_id, true)], false).unwrap();
        let wid = topo.add_wire(wire);
        let face_id = topo.add_face(Face::new(
            wid,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let shell_id = topo.add_shell(Shell::new(vec![face_id]).unwrap());
        topo.add_solid(Solid::new(shell_id, vec![]))
    }

    #[test]
    fn converts_a_nurbs_parabola_back_to_an_analytic_parabola() {
        // Round trip: exact conic Bezier -> recognizer -> EdgeCurve::Parabola.
        // Checked at 1x, 1000x and 0.001x because the recognizer compares an
        // algebraic conic residual against a LINEAR tolerance, which is not
        // dimensionally consistent (see the PR notes).
        for k in [1.0_f64, 1000.0, 0.001] {
            let focal = 0.6 * k;
            let par = Parabola3D::with_axes(
                Point3::new(1.0 * k, -2.0 * k, 0.5 * k),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
                focal,
            )
            .unwrap();
            let (t0, t1) = (-1.5 * k, 2.0 * k);
            let nurbs = parabola_to_nurbs(&par, t0, t1).unwrap();

            let mut topo = Topology::new();
            let v0 = topo.add_vertex(Vertex::new(par.evaluate(t0), 1e-7 * k));
            let v1 = topo.add_vertex(Vertex::new(par.evaluate(t1), 1e-7 * k));
            let domain = nurbs.domain();
            let mut edge = Edge::new(v0, v1, EdgeCurve::NurbsCurve(nurbs));
            edge.set_trim(Some(domain));
            let eid = topo.add_edge(edge);
            let solid_id = scaffold(&mut topo, eid);

            // Recognition tolerance is expressed relative to the model, so
            // the same test is meaningful at every scale.
            let mut tol = Tolerance::new();
            tol.linear *= k;
            let n = convert_edges_to_elementary(&mut topo, solid_id, &tol).unwrap();
            assert_eq!(n, 1, "expected one conversion at {k}x, got {n}");

            match topo.edge(eid).unwrap().curve() {
                EdgeCurve::Parabola(got) => {
                    assert!(topo.edge(eid).unwrap().strict_domain().is_ok());
                    assert!(
                        (got.focal_length() - focal).abs() < 1e-6 * focal,
                        "focal length {} vs {focal} at {k}x",
                        got.focal_length()
                    );
                    // The PLANE must survive. `Parabola3D::new` would have
                    // discarded it; only `with_axes` keeps it.
                    assert!(
                        got.normal().cross(par.normal()).length() < 1e-6,
                        "plane normal {:?} vs {:?} at {k}x",
                        got.normal(),
                        par.normal()
                    );
                    // Strongest check: the recovered curve must pass through
                    // the edge's own vertices.
                    let s = topo.vertex(v0).unwrap().point();
                    let e = topo.vertex(v1).unwrap().point();
                    for p in [s, e] {
                        let d = (got.evaluate(got.project(p)) - p).length();
                        assert!(d < 1e-6 * k, "vertex off recovered parabola by {d} at {k}x");
                    }
                }
                other => panic!("expected Parabola at {k}x, got {other:?}"),
            }
        }
    }

    #[test]
    fn converts_a_nurbs_hyperbola_back_onto_the_correct_branch() {
        // The recognizer returns the real axis as an EIGENVECTOR, whose sign
        // is arbitrary (`0.5*atan2(B, A-C)` always lands in the half-plane
        // cos(theta) >= 0). `Hyperbola3D` models only the +u branch, so an
        // unflipped axis puts the edge on the MIRROR branch — geometry that
        // still looks like a hyperbola but no longer touches the vertices.
        //
        // This case is built with its real axis pointing at -x, so a missing
        // sign fix reflects it and the vertex check below fails.
        let (a, b) = (2.0, 1.5);
        let hyp = Hyperbola3D::with_axes(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(-1.0, 0.0, 0.0),
            a,
            b,
        )
        .unwrap();
        let (t0, t1) = (-0.9, 1.1);
        let nurbs = hyperbola_to_nurbs(&hyp, t0, t1).unwrap();

        let mut topo = Topology::new();
        let v0 = topo.add_vertex(Vertex::new(hyp.evaluate(t0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(hyp.evaluate(t1), 1e-7));
        let domain = nurbs.domain();
        let mut edge = Edge::new(v0, v1, EdgeCurve::NurbsCurve(nurbs));
        edge.set_trim(Some(domain));
        let eid = topo.add_edge(edge);
        let solid_id = scaffold(&mut topo, eid);

        let tol = Tolerance::new();
        let n = convert_edges_to_elementary(&mut topo, solid_id, &tol).unwrap();
        assert_eq!(n, 1, "expected one conversion, got {n}");

        match topo.edge(eid).unwrap().curve() {
            EdgeCurve::Hyperbola(got) => {
                assert!(topo.edge(eid).unwrap().strict_domain().is_ok());
                assert!(
                    (got.semi_major() - a).abs() < 1e-6 * a,
                    "semi_major {} vs {a}",
                    got.semi_major()
                );
                assert!(
                    (got.semi_minor() - b).abs() < 1e-6 * b,
                    "semi_minor {} vs {b}",
                    got.semi_minor()
                );
                // The branch test: the recovered real axis must point the
                // same way the source's did.
                assert!(
                    got.u_axis().dot(hyp.u_axis()) > 0.99,
                    "recovered real axis {:?} is on the mirror branch (source {:?})",
                    got.u_axis(),
                    hyp.u_axis()
                );
                // And the edge's vertices must lie on it.
                for vid in [v0, v1] {
                    let p = topo.vertex(vid).unwrap().point();
                    let d = (got.evaluate(got.project(p)) - p).length();
                    assert!(d < 1e-6, "vertex off recovered hyperbola by {d}");
                }
            }
            other => panic!("expected Hyperbola, got {other:?}"),
        }
    }

    #[test]
    fn already_analytic_conics_are_left_alone() {
        // A second pass must be a no-op: re-converting would churn the arena
        // and could drift the geometry.
        let par = Parabola3D::with_axes(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            1.0,
        )
        .unwrap();
        let mut topo = Topology::new();
        let v0 = topo.add_vertex(Vertex::new(par.evaluate(-1.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(par.evaluate(1.0), 1e-7));
        let eid = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Parabola(par)));
        let solid_id = scaffold(&mut topo, eid);

        let tol = Tolerance::new();
        assert_eq!(
            convert_edges_to_elementary(&mut topo, solid_id, &tol).unwrap(),
            0
        );
        assert!(matches!(
            topo.edge(eid).unwrap().curve(),
            EdgeCurve::Parabola(_)
        ));
    }

    /// A degree-one edge from (0, 0, 0) to (1, 0, 0) with a tent 0.1 high
    /// over [0.10, 0.12], narrower than the recognizer's samples.
    fn tent_edge(topo: &mut Topology) -> EdgeId {
        use remus_math::nurbs::curve::NurbsCurve;
        let points = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.10, 0.0, 0.0),
            Point3::new(0.11, 0.1, 0.0),
            Point3::new(0.12, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        ];
        let knots = vec![0.0, 0.0, 0.10, 0.11, 0.12, 1.0, 1.0];
        let nurbs = NurbsCurve::new(1, knots, points, vec![1.0; 5]).unwrap();
        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        topo.add_edge(Edge::new(v0, v1, EdgeCurve::NurbsCurve(nurbs)))
    }

    #[test]
    fn a_narrow_tent_is_not_converted_to_its_chord() {
        let mut topo = Topology::new();
        let edge = tent_edge(&mut topo);
        for tolerance in [1e-5, 1e-3] {
            let plan = plan_edge_conversion(&topo, edge, tolerance);
            assert!(
                !matches!(plan, Ok(Some((_, EdgeCurve::Line, _)))),
                "{tolerance}: {plan:?}"
            );
        }
        let EdgeCurve::NurbsCurve(nurbs) = topo.edge(edge).unwrap().curve().clone() else {
            unreachable!()
        };
        let error = validate_line_conversion(
            edge,
            &nurbs,
            (0.0, 1.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            1e-3,
        )
        .unwrap_err();
        assert!(error.to_string().contains("pole residual"), "{error}");
    }

    #[test]
    fn a_line_that_overshoots_its_end_between_samples_is_not_converted() {
        use remus_math::nurbs::curve::NurbsCurve;
        // A quadratic Bézier along x with poles at 0, 1.001 and 1: it runs
        // past x = 1 by about 1e-6 near its end and comes back, between the
        // samples.
        let nurbs = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.001, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ],
            vec![1.0; 3],
        )
        .unwrap();
        let mut topo = Topology::new();
        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let edge = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let error = validate_line_conversion(
            edge,
            &nurbs,
            (0.0, 1.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            1e-7,
        )
        .unwrap_err();
        assert!(error.to_string().contains("past an end"), "{error}");
    }

    fn line_check(
        nurbs: &remus_math::nurbs::curve::NurbsCurve,
        trim: (f64, f64),
        from: f64,
        to: f64,
    ) -> Result<(), HealError> {
        line_check_at(nurbs, trim, from, to, 1e-7)
    }

    fn line_check_at(
        nurbs: &remus_math::nurbs::curve::NurbsCurve,
        trim: (f64, f64),
        from: f64,
        to: f64,
        tolerance: f64,
    ) -> Result<(), HealError> {
        let mut topo = Topology::new();
        let v0 = topo.add_vertex(Vertex::new(Point3::new(from, 0.0, 0.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(to, 0.0, 0.0), 1e-7));
        let edge = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        validate_line_conversion(
            edge,
            nurbs,
            trim,
            Point3::new(from, 0.0, 0.0),
            Point3::new(to, 0.0, 0.0),
            tolerance,
        )
    }

    #[test]
    fn a_trimmed_piece_of_an_exact_line_is_converted() {
        use remus_math::nurbs::curve::NurbsCurve;
        // The re-check's witness: a degree-one segment from x = 0 to 1
        // trimmed to [0.25, 0.75]. Its span's poles lie past both ends of
        // the trimmed segment; the trimmed piece's own do not.
        let segment = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
            vec![1.0; 2],
        )
        .unwrap();
        line_check(&segment, (0.25, 0.75), 0.25, 0.75).unwrap();
        line_check(&segment, (0.75, 0.25), 0.75, 0.25).unwrap();
        // The second re-check's witness: a segment 1e10 long whose trim
        // starts 5e-16 from its first knot, 5e-6 along it.
        let fast = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1e10, 0.0, 0.0)],
            vec![1.0; 2],
        )
        .unwrap();
        // A trim end a hair from a knot is not the plain case: it stays a
        // NURBS at any tolerance.
        let from = fast.evaluate(5e-16).x();
        let to = fast.evaluate(0.001).x();
        for tolerance in [1e-7, 1e-6, 1e-3] {
            let error = line_check_at(&fast, (5e-16, 0.001), from, to, tolerance).unwrap_err();
            assert!(
                error.to_string().contains("is not read as a line"),
                "{error}"
            );
        }
        // Clear of the knots it is read: at 1e-5 a line; at 1e-7, a
        // hundred-trillionth of its 1e7 length, the cut's rounding and the
        // reading's leave no band a pole is sure to lie in, so it is
        // refused for that, never read past the tolerance.
        let from = fast.evaluate(0.001).x();
        let to = fast.evaluate(0.002).x();
        line_check_at(&fast, (0.001, 0.002), from, to, 1e-5).unwrap();
        let error = line_check(&fast, (0.001, 0.002), from, to).unwrap_err();
        assert!(
            error.to_string().contains("cannot be read as a line"),
            "{error}"
        );
        // The third re-check's witness: knots unclamped at the right, its
        // domain [0, 1] running from x = 0 to x = 1.5.
        let unclamped = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            vec![1.0; 3],
        )
        .unwrap();
        line_check(&unclamped, (0.0, 1.0), 0.0, 1.5).unwrap();
        // A quadratic running along x unevenly, trimmed inside one span,
        // and placed far out.
        let quadratic = |offset: f64| {
            NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![
                    Point3::new(offset, 0.0, 0.0),
                    Point3::new(offset + 0.3, 0.0, 0.0),
                    Point3::new(offset + 1.0, 0.0, 0.0),
                ],
                vec![1.0; 3],
            )
            .unwrap()
        };
        for offset in [0.0, 1e6] {
            let curve = quadratic(offset);
            let from = curve.evaluate(0.2).x();
            let to = curve.evaluate(0.9).x();
            line_check(&curve, (0.2, 0.9), from, to).unwrap();
        }
    }

    #[test]
    fn a_pole_past_the_tolerance_is_refused_whatever_its_rounding() {
        use remus_math::nurbs::curve::NurbsCurve;
        // The sixth re-check's witness: a degree-one tent whose middle pole
        // stands just past the tolerance off the chord. The rounding of the
        // cut and the reading narrows the band a pole must lie in; it never
        // lets a pole past the tolerance through.
        let tolerance = 2.0_f64.powi(-20);
        let tent = |height: f64| {
            NurbsCurve::new(
                1,
                vec![0.0, 0.0, 0.5, 1.0, 1.0],
                vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(0.5, height, 0.0),
                    Point3::new(1.0, 0.0, 0.0),
                ],
                vec![1.0; 3],
            )
            .unwrap()
        };
        let check = |height: f64| {
            let mut topo = Topology::new();
            let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
            let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
            let edge = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
            validate_line_conversion(
                edge,
                &tent(height),
                (0.0, 1.0),
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                tolerance,
            )
        };
        for over in [
            2.0_f64.powi(-52),
            2.0_f64.powi(-46) + 2.0_f64.powi(-52),
            2.0_f64.powi(-40),
        ] {
            let error = check(tolerance + over).unwrap_err();
            assert!(
                error.to_string().contains("pole residual"),
                "{over}: {error}"
            );
        }
        // Well inside the tolerance, the tent is still a line.
        check(tolerance / 4.0).unwrap();
    }

    #[test]
    fn a_cut_near_a_knot_of_a_far_pole_stays_a_nurbs() {
        use remus_math::nurbs::curve::NurbsCurve;
        // The fourth re-check's witness: a segment 1e20 long trimmed to
        // [0, 1e-17], the piece from x = 0 to x = 1000. A trim end that
        // close to a knot is not the plain case, so it is not read.
        let far = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1e20, 0.0, 0.0)],
            vec![1.0; 2],
        )
        .unwrap();
        let to = far.evaluate(1e-17).x();
        let error = line_check(&far, (0.0, 1e-17), 0.0, to).unwrap_err();
        assert!(
            error.to_string().contains("is not read as a line"),
            "{error}"
        );
        // Nor is a curve whose piece leaves the line there.
        let bumped = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(5e19, 2e16, 0.0),
                Point3::new(1e20, 0.0, 0.0),
            ],
            vec![1.0; 3],
        )
        .unwrap();
        let mid = bumped.evaluate(5e-18);
        assert!(mid.y() > 1e-6, "{mid:?}");
        let to = bumped.evaluate(1e-17);
        line_check(&bumped, (0.0, 1e-17), 0.0, to.x()).unwrap_err();
        // A subnormal trim end is not the plain case either (the sixth
        // re-check's 1e308 witness).
        let huge = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 2.0, 2.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1e308, 0.0, 0.0)],
            vec![1.0; 2],
        )
        .unwrap();
        let error = line_check(&huge, (0.0, f64::from_bits(1)), 0.0, 2.5e-16).unwrap_err();
        assert!(
            error.to_string().contains("is not read as a line"),
            "{error}"
        );
    }

    #[test]
    fn a_distance_whose_square_underflows_is_not_read() {
        use remus_math::nurbs::curve::NurbsCurve;
        // The eighth re-check's witness: the curve passes 1.06e-162 from
        // the segment's start, past a 1e-162 tolerance, but the squares of
        // that distance's components round to zero. A tolerance that near
        // the underflow range is not the plain case.
        let curve = |end: f64| {
            NurbsCurve::new(
                1,
                vec![0.0, 0.0, 0.5, 1.0, 1.0],
                vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(-7.5e-163, 7.5e-163, 0.0),
                    Point3::new(end, 0.0, 0.0),
                ],
                vec![1.0; 3],
            )
            .unwrap()
        };
        // As found (its chord's square subnormal too), and with a chord
        // whose square is normal, so the tolerance alone refuses it.
        line_check_at(&curve(1e-155), (0.0, 1.0), 0.0, 1e-155, 1e-162).unwrap_err();
        let error = line_check_at(&curve(1e-150), (0.0, 1.0), 0.0, 1e-150, 1e-162).unwrap_err();
        assert!(error.to_string().contains("underflow range"), "{error}");
        // A segment whose squared length is subnormal is refused at any
        // tolerance.
        let short = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1e-155, 0.0, 0.0)],
            vec![1.0; 2],
        )
        .unwrap();
        let error = line_check_at(&short, (0.0, 1.0), 0.0, 1e-155, 1e-100).unwrap_err();
        assert!(error.to_string().contains("degenerate"), "{error}");
    }

    #[test]
    fn a_pole_beside_an_end_is_measured_from_that_end() {
        use remus_math::nurbs::curve::NurbsCurve;
        // The seventh re-check's witness: a degree-one curve through
        // (-a, a), a = 0.75 tolerance, before the start of the segment from
        // (0, 0) to (1, 0). Its distance off the line and its overshoot past
        // the start are each under the tolerance, but it lies √2 a, past
        // the tolerance, from the segment.
        let tolerance = 2.0_f64.powi(-20);
        let a = 0.75 * tolerance;
        let beside = |at: Point3| {
            NurbsCurve::new(
                1,
                vec![0.0, 0.0, 0.5, 1.0, 1.0],
                vec![Point3::new(0.0, 0.0, 0.0), at, Point3::new(1.0, 0.0, 0.0)],
                vec![1.0; 3],
            )
            .unwrap()
        };
        for at in [Point3::new(-a, a, 0.0), Point3::new(1.0 + a, -a, 0.0)] {
            let error = line_check_at(&beside(at), (0.0, 1.0), 0.0, 1.0, tolerance).unwrap_err();
            assert!(error.to_string().contains("past an end"), "{at:?}: {error}");
        }
        // Within the tolerance of the end, it is a line.
        let near = 0.25 * tolerance;
        line_check_at(
            &beside(Point3::new(-near, near, 0.0)),
            (0.0, 1.0),
            0.0,
            1.0,
            tolerance,
        )
        .unwrap();
    }

    #[test]
    fn an_overshoot_inside_a_trim_is_not_converted() {
        use remus_math::nurbs::curve::NurbsCurve;
        // The overshooting quadratic's own span, trimmed short of the
        // start: the overshoot near its end lies inside the trim.
        let nurbs = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.001, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ],
            vec![1.0; 3],
        )
        .unwrap();
        let from = nurbs.evaluate(0.1).x();
        let error = line_check(&nurbs, (0.1, 1.0), from, 1.0).unwrap_err();
        assert!(error.to_string().contains("past an end"), "{error}");
    }
}
