//! All-or-nothing normalization of a solid's NURBS faces and edges to the
//! elementary carriers they are (imported feature editing, Layer 1).
//!
//! A NURBS face that is a plane, cylinder, cone, sphere or torus within the
//! normalization tolerance becomes that carrier, and a NURBS edge that is a
//! line or conic becomes that curve. Recognition alone decides nothing: a
//! face is taken only when its whole boundary lies on the new carrier and its
//! orientation can be carried over, and the conversion as a whole is kept
//! only when every pcurve it touches is rebuilt on its new carrier (or
//! dropped where the 3D edge is authoritative) and passes the strict
//! SameParameter check. Any failure rolls every change back.
//!
//! The deviation of each converted face from its source is measured and
//! reported: bounded by the control net for planes (a positive-weight
//! surface lies in the hull of its poles), sampled over every knot span for
//! the curved carriers.

use remus_geometry::convert::{RecognizedSurface, recognize_surface};
use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::transaction::run_transacted;

use super::convert_to_elementary::{EdgeConversion, plan_edge_conversion, solid_edge_ids};
use super::curve_bounds::{plane_offset_bound, refined_peak, trim_parameters};
use crate::HealError;

/// Samples per knot span and direction when a curved carrier's deviation
/// from its source surface is measured.
const SPAN_SAMPLES: usize = 4;
/// Most surface samples one face's deviation reading takes.
const MAX_FACE_SAMPLES: usize = 4096;
/// Samples the strict SameParameter check is asked for.
const SAME_PARAMETER_SAMPLES: usize = 32;

/// The normalization tolerance for a part of the given size:
/// `max(1e-6, 1e-5 · size)`, the bound the exactness policy allows a
/// recognized carrier to move a face (model units).
#[must_use]
pub fn normalization_tolerance(size: f64) -> f64 {
    1e-6_f64.max(1e-5 * size)
}

/// Options for [`normalize_to_elementary`].
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct NormalizeOptions {
    /// The tolerance a face or edge may move by. `None` takes
    /// [`normalization_tolerance`] of the solid's size.
    pub tolerance: Option<f64>,
}

/// How a converted face's deviation from its source was obtained.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DeviationBound {
    /// A bound over the whole face: the largest distance of a control point
    /// from the plane (a positive-weight surface lies in its poles' hull).
    ControlNet,
    /// The largest distance among this many surface samples, taken on every
    /// knot span; a measurement, not a bound between the samples.
    Sampled(usize),
}

/// One face the normalization rewrote.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NormalizedFace {
    /// The face, kept under its handle.
    pub face: FaceId,
    /// The new carrier's kind (`FaceSurface::type_tag`).
    pub carrier: &'static str,
    /// The face's deviation from its source surface.
    pub max_deviation: f64,
    /// How [`Self::max_deviation`] was obtained.
    pub bound: DeviationBound,
    /// Whether the face's `reversed` flag was toggled so its outward side
    /// stays where it was against the new carrier's natural normal.
    pub flipped: bool,
}

/// What [`normalize_to_elementary`] changed.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct NormalizationReport {
    /// The tolerance the conversion ran at.
    pub tolerance: f64,
    /// The size the default tolerance was read from: the diagonal of the
    /// solid's vertex and control-point box, or twice its largest radius.
    pub size: f64,
    /// Every face rewritten, with its measured deviation.
    pub faces: Vec<NormalizedFace>,
    /// Every edge rewritten as an analytic curve.
    pub edges: Vec<EdgeId>,
    /// NURBS faces recognized as a carrier but left as they were, because a
    /// boundary edge does not lie on the carrier, the sampled deviation is
    /// past the tolerance or the orientation could not be read.
    pub declined_faces: Vec<FaceId>,
    /// Pcurves rebuilt in closed form on their new carrier.
    pub pcurves_rebuilt: usize,
    /// Pcurves dropped because their 3D edge is authoritative.
    pub pcurves_dropped: usize,
    /// Edges whose tolerance was raised to the gap measured between them and
    /// a face they bound after the conversion (their end vertices raised to
    /// the gap at their ends), so the solid states how far its boundary sits
    /// off the moved carriers.
    pub tolerances_raised: usize,
}

impl NormalizationReport {
    /// Faces plus edges rewritten.
    #[must_use]
    pub fn converted(&self) -> usize {
        self.faces.len() + self.edges.len()
    }

    /// The largest deviation of any converted face (0 when none was).
    #[must_use]
    pub fn max_deviation(&self) -> f64 {
        self.faces
            .iter()
            .map(|face| face.max_deviation)
            .fold(0.0, f64::max)
    }
}

/// One planned face conversion.
struct FacePlan {
    face: FaceId,
    surface: FaceSurface,
    record: NormalizedFace,
}

/// Rewrites the NURBS faces and edges of `solid` that are elementary
/// carriers and curves as those carriers and curves, all or nothing.
///
/// A face converts when its surface is recognized at the tolerance, its
/// measured deviation is within it, every edge of its wires lies on the new
/// carrier within the larger of the tolerance and the edge's own tolerance,
/// and its normal can be read; otherwise it is left as it was and listed in
/// [`NormalizationReport::declined_faces`]. An edge converts as
/// [`convert_edges_to_elementary`](super::convert_to_elementary::convert_edges_to_elementary)
/// converts it; one that cannot be mapped stays NURBS.
///
/// Every pcurve of a converted face, and every pcurve of a converted edge on
/// any face, is rebuilt: lines and circles on planes in the plane's chart,
/// every other one dropped (its 3D edge is authoritative). Every remaining
/// pcurve of those faces and edges then passes the strict SameParameter
/// check at the tolerance, or the whole conversion is rolled back.
///
/// # Errors
///
/// Returns [`HealError::InvalidConfig`] for a tolerance that is negative or
/// not finite, [`HealError::UpgradeFailed`] when a rebuilt pcurve fails its
/// check (nothing changed), and lookup errors for stale handles.
pub fn normalize_to_elementary(
    topo: &mut Topology,
    solid: SolidId,
    options: NormalizeOptions,
) -> Result<NormalizationReport, HealError> {
    let size = solid_size(topo, solid)?;
    let tolerance = match options.tolerance {
        // Zero reads only exact carriers, as `convert_to_elementary` always
        // allowed.
        Some(value) if value.is_finite() && value >= 0.0 => value,
        Some(value) => {
            return Err(HealError::InvalidConfig(format!(
                "invalid normalization tolerance {value}"
            )));
        }
        None => normalization_tolerance(size),
    };

    let mut report = NormalizationReport {
        tolerance,
        size,
        ..NormalizationReport::default()
    };
    let mut plans: Vec<FacePlan> = Vec::new();
    for face_id in solid_faces(topo, solid)? {
        let FaceSurface::Nurbs(nurbs) = topo.face(face_id)?.surface() else {
            continue;
        };
        let nurbs = nurbs.clone();
        match plan_face(topo, face_id, &nurbs, tolerance)? {
            PlanOutcome::Convert(plan) => plans.push(plan),
            PlanOutcome::Declined => report.declined_faces.push(face_id),
            PlanOutcome::NotRecognized => {}
        }
    }
    let shared = edges_used_elsewhere(topo, solid)?;
    let mut edges: Vec<EdgeConversion> = Vec::new();
    for edge in solid_edge_ids(topo, solid)? {
        // An edge another body's face also uses stays as it is: its gap on
        // that face is not this solid's to answer for.
        if shared
            .binary_search_by_key(&edge.index(), |edge| edge.index())
            .is_ok()
        {
            continue;
        }
        // An edge the converter cannot map (its curve misses a vertex, a
        // recognized conic whose parameter map fails) stays as it is.
        if let Ok(Some(conversion)) = plan_edge_conversion(topo, edge, tolerance) {
            edges.push(conversion);
        }
    }
    if plans.is_empty() && edges.is_empty() {
        return Ok(report);
    }

    let converted_faces: Vec<FaceId> = plans.iter().map(|plan| plan.face).collect();
    let converted_edges: Vec<EdgeId> = edges.iter().map(|(edge, _, _)| *edge).collect();
    let flipped: Vec<FaceId> = plans
        .iter()
        .filter(|plan| plan.record.flipped)
        .map(|plan| plan.face)
        .collect();
    let mut uses = pcurve_uses(topo, &converted_faces, &converted_edges);
    // A flipped face's wires are reversed below, so each of its uses
    // changes sense.
    for (_, face, forward) in &mut uses {
        if flipped.contains(face) {
            *forward = !*forward;
        }
    }
    let incidence = edge_faces(topo, solid, &converted_faces, &converted_edges)?;

    run_transacted(topo, |topo| {
        for plan in &plans {
            let face = topo.face_mut(plan.face)?;
            face.set_surface(plan.surface.clone());
            face.compose_orientation(plan.record.flipped);
        }
        // Wires run relative to their carrier's natural side, composed with
        // the face's `reversed` flag: a face whose new carrier faces the
        // other way keeps its outward side only with both flipped.
        topo.reverse_face_boundaries(&flipped)?;
        for (edge, curve, trim) in &edges {
            let edge = topo.edge_mut(*edge)?;
            edge.set_curve(curve.clone());
            edge.set_trim(*trim);
        }
        let (rebuilt, dropped) = rebuild_pcurves(topo, &uses, tolerance)?;
        report.pcurves_rebuilt = rebuilt;
        report.pcurves_dropped = dropped;
        report.tolerances_raised = raise_boundary_tolerances(topo, &incidence, tolerance)?;
        #[cfg(test)]
        if tests::FAIL_AFTER_APPLY.with(std::cell::Cell::get) {
            return Err(HealError::UpgradeFailed("injected failure".into()));
        }
        Ok::<(), HealError>(())
    })?;

    report.faces = plans.into_iter().map(|plan| plan.record).collect();
    report.edges = edges.into_iter().map(|(edge, _, _)| edge).collect();
    Ok(report)
}

enum PlanOutcome {
    Convert(FacePlan),
    Declined,
    NotRecognized,
}

fn plan_face(
    topo: &Topology,
    face_id: FaceId,
    nurbs: &NurbsSurface,
    tolerance: f64,
) -> Result<PlanOutcome, HealError> {
    let recognized = recognize_surface(nurbs, tolerance);
    let Some(surface) = carrier(nurbs, &recognized) else {
        return Ok(PlanOutcome::NotRecognized);
    };
    let (max_deviation, bound) = if let FaceSurface::Plane { normal, d } = &surface {
        (
            control_net_offset(nurbs, *normal, *d),
            DeviationBound::ControlNet,
        )
    } else {
        let (deviation, samples) = sampled_deviation(nurbs, &surface);
        (deviation, DeviationBound::Sampled(samples))
    };
    if !max_deviation.is_finite() || max_deviation > tolerance {
        return Ok(PlanOutcome::Declined);
    }
    if !boundary_on_carrier(topo, face_id, &surface, tolerance)? {
        return Ok(PlanOutcome::Declined);
    }
    let Some(flipped) = orientation_flip(nurbs, &surface) else {
        return Ok(PlanOutcome::Declined);
    };
    Ok(PlanOutcome::Convert(FacePlan {
        face: face_id,
        record: NormalizedFace {
            face: face_id,
            carrier: surface.type_tag(),
            max_deviation,
            bound,
            flipped,
        },
        surface,
    }))
}

/// The analytic carrier a recognition names, with its parameter frame
/// placed so its periodic seam falls on the source surface's own boundary
/// (the radial direction at the source's first parameter corner) rather
/// than through the face. A cone's axis points from its apex toward the
/// face, so the face lies on the nappe the carrier parameterizes.
fn carrier(nurbs: &NurbsSurface, recognized: &RecognizedSurface) -> Option<FaceSurface> {
    let (u0, u1) = nurbs.domain_u();
    let (v0, v1) = nurbs.domain_v();
    let corner = nurbs.evaluate(u0, v0);
    let middle = nurbs.evaluate(0.5 * (u0 + u1), 0.5 * (v0 + v1));
    let radial = |base: Point3, axis: Vec3, point: Point3| {
        let offset = point - base;
        offset - axis * axis.dot(offset)
    };
    match *recognized {
        RecognizedSurface::Plane { normal, d } => Some(FaceSurface::Plane { normal, d }),
        RecognizedSurface::Cylinder {
            origin,
            axis,
            radius,
        } => CylindricalSurface::with_ref_dir(origin, axis, radius, radial(origin, axis, corner))
            .ok()
            .map(FaceSurface::Cylinder),
        RecognizedSurface::Cone {
            apex,
            axis,
            half_angle,
        } => {
            let axis = if axis.dot(middle - apex) < 0.0 {
                -axis
            } else {
                axis
            };
            ConicalSurface::with_ref_dir(apex, axis, half_angle, radial(apex, axis, corner))
                .ok()
                .map(FaceSurface::Cone)
        }
        RecognizedSurface::Sphere { center, radius } => {
            // Keep the face away from the poles and the seam: the pole axis
            // square to the face's middle, the seam on its antipode.
            let towards = (middle - center).normalize().ok()?;
            let trial = if towards.z().abs() < 0.9 {
                Vec3::new(0.0, 0.0, 1.0)
            } else {
                Vec3::new(1.0, 0.0, 0.0)
            };
            let pole = (trial - towards * towards.dot(trial)).normalize().ok()?;
            SphericalSurface::with_frame(center, radius, pole, -towards)
                .ok()
                .map(FaceSurface::Sphere)
        }
        RecognizedSurface::Torus {
            center,
            axis,
            major_radius,
            minor_radius,
        } => ToroidalSurface::with_axis_and_ref_dir(
            center,
            major_radius,
            minor_radius,
            axis,
            radial(center, axis, corner),
        )
        .ok()
        .map(FaceSurface::Torus),
        RecognizedSurface::NotRecognized => None,
    }
}

/// The distance of `point` from an analytic carrier.
fn distance_to(surface: &FaceSurface, point: Point3) -> f64 {
    match surface {
        FaceSurface::Plane { normal, d } => {
            let length = normal.length();
            ((normal.dot(Vec3::new(point.x(), point.y(), point.z())) - d) / length).abs()
        }
        FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => surface
            .project_point(point)
            .and_then(|(u, v)| surface.evaluate(u, v))
            .map_or(f64::INFINITY, |foot| (foot - point).length()),
    }
}

/// How far a trimmed edge lies from a carrier: bounded in closed form on a
/// plane (the edge's poles, or its conic's extremes), elsewhere sampled at
/// every knot and between, each sampled peak refined.
fn edge_offset(
    curve: &EdgeCurve,
    domain: (f64, f64),
    start: Point3,
    end: Point3,
    surface: &FaceSurface,
) -> f64 {
    if let FaceSurface::Plane { normal, d } = surface
        && let Some(bound) = plane_offset_bound(curve, domain, start, end, *normal, *d)
    {
        return bound;
    }
    refined_peak(&trim_parameters(curve, domain), |t| {
        distance_to(surface, curve.evaluate_with_endpoints(t, start, end))
    })
}

fn control_net_offset(nurbs: &NurbsSurface, normal: Vec3, d: f64) -> f64 {
    let plane = FaceSurface::Plane { normal, d };
    let positive = nurbs.weights().iter().flatten().all(|w| *w > 0.0);
    if !positive {
        return f64::INFINITY;
    }
    nurbs
        .control_points()
        .iter()
        .flatten()
        .map(|pole| distance_to(&plane, *pole))
        .fold(0.0, f64::max)
}

/// Distinct knot values of a clamped knot vector inside its domain.
fn span_breaks(knots: &[f64], degree: usize) -> Vec<f64> {
    let interior = &knots[degree..knots.len() - degree];
    let mut breaks: Vec<f64> = Vec::with_capacity(interior.len());
    for &knot in interior {
        if breaks.last().is_none_or(|last| knot > *last) {
            breaks.push(knot);
        }
    }
    breaks
}

/// Parameters sampling every span `per_span` times, ends included, thinned
/// evenly to at most `limit` values.
fn span_samples(breaks: &[f64], per_span: usize, limit: usize) -> Vec<f64> {
    let mut values: Vec<f64> = Vec::new();
    for pair in breaks.windows(2) {
        for step in 0..per_span {
            #[allow(clippy::cast_precision_loss)]
            let fraction = step as f64 / per_span as f64;
            values.push(pair[0] + (pair[1] - pair[0]) * fraction);
        }
    }
    if let Some(&last) = breaks.last() {
        values.push(last);
    }
    if values.len() <= limit || limit < 2 {
        return values;
    }
    let count = values.len();
    (0..limit)
        .map(|index| values[index * (count - 1) / (limit - 1)])
        .collect()
}

fn sampled_deviation(nurbs: &NurbsSurface, surface: &FaceSurface) -> (f64, usize) {
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )]
    let per_axis = (MAX_FACE_SAMPLES as f64).sqrt() as usize;
    let us = span_samples(
        &span_breaks(nurbs.knots_u(), nurbs.degree_u()),
        SPAN_SAMPLES,
        per_axis,
    );
    let vs = span_samples(
        &span_breaks(nurbs.knots_v(), nurbs.degree_v()),
        SPAN_SAMPLES,
        per_axis,
    );
    let mut deviation = 0.0_f64;
    for &u in &us {
        for &v in &vs {
            let offset = distance_to(surface, nurbs.evaluate(u, v));
            if !offset.is_finite() {
                return (f64::INFINITY, us.len() * vs.len());
            }
            deviation = deviation.max(offset);
        }
    }
    (deviation, us.len() * vs.len())
}

/// Whether every edge of the face's wires lies on `surface` within the
/// larger of `tolerance` and the edge's own tolerance ([`edge_offset`]).
fn boundary_on_carrier(
    topo: &Topology,
    face_id: FaceId,
    surface: &FaceSurface,
    tolerance: f64,
) -> Result<bool, HealError> {
    let face = topo.face(face_id)?;
    for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            let start = topo.vertex(edge.start())?;
            let end = topo.vertex(edge.end())?;
            let reach =
                tolerance.max(edge.effective_tolerance(start.tolerance().max(end.tolerance())));
            let Ok(domain) = edge.strict_domain() else {
                return Ok(false);
            };
            let offset = edge_offset(edge.curve(), domain, start.point(), end.point(), surface);
            if !offset.is_finite() || offset > reach {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether the source surface's `du × dv` opposes the new carrier's natural
/// normal: read at the middle of the domain and, where the source normal is
/// degenerate there, at the quarter points. `None` when no reading agrees
/// well enough to decide.
fn orientation_flip(nurbs: &NurbsSurface, surface: &FaceSurface) -> Option<bool> {
    let (u0, u1) = nurbs.domain_u();
    let (v0, v1) = nurbs.domain_v();
    for (fu, fv) in [
        (0.5, 0.5),
        (0.25, 0.25),
        (0.75, 0.75),
        (0.25, 0.75),
        (0.75, 0.25),
    ] {
        let (u, v) = (u0 + (u1 - u0) * fu, v0 + (v1 - v0) * fv);
        let Ok(source) = nurbs.normal(u, v) else {
            continue;
        };
        let point = nurbs.evaluate(u, v);
        let natural = if let FaceSurface::Plane { normal, .. } = surface {
            *normal
        } else {
            let (cu, cv) = surface.project_point(point)?;
            surface.normal(cu, cv)
        };
        let Ok(natural) = natural.normalize() else {
            continue;
        };
        let agreement = source.dot(natural);
        // Normals of a recognized carrier agree with the source's to the
        // tolerance; a reading near square says the point is degenerate.
        if agreement.abs() > 0.5 {
            return Some(agreement < 0.0);
        }
    }
    None
}

/// Every use carrying a pcurve on a converted face, or of a converted edge
/// on any face: the pcurves the conversion invalidates.
fn pcurve_uses(topo: &Topology, faces: &[FaceId], edges: &[EdgeId]) -> Vec<(EdgeId, FaceId, bool)> {
    let mut uses: Vec<(EdgeId, FaceId, bool)> = Vec::new();
    for &face in faces {
        for (edge, forward, _) in topo.pcurves_for_face(face) {
            uses.push((edge, face, forward));
        }
    }
    for &edge in edges {
        for (face, forward, _) in topo.pcurves_for_edge(edge) {
            uses.push((edge, face, forward));
        }
    }
    // Ties only between identical uses, which `dedup` then removes.
    uses.compact_sort_unstable_by_key(|(edge, face, forward)| {
        (edge.index(), face.index(), *forward)
    });
    uses.dedup();
    uses
}

/// Rebuilds or drops the pcurves of `uses` (keyed by the senses they have
/// after the conversion), holding every rebuilt one to the strict
/// SameParameter check.
fn rebuild_pcurves(
    topo: &mut Topology,
    uses: &[(EdgeId, FaceId, bool)],
    tolerance: f64,
) -> Result<(usize, usize), HealError> {
    let (mut rebuilt, mut dropped) = (0, 0);
    for &(edge, face, forward) in uses {
        topo.remove_pcurve_oriented(edge, face, forward)?;
        // Only a line or circle on a plane has an exact chart; every other
        // use keeps its 3D edge as the authority.
        let plane = match topo.face(face)?.surface() {
            FaceSurface::Plane { normal, d } => Some((*normal, *d)),
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => None,
        };
        let charted = matches!(
            topo.edge(edge)?.curve(),
            EdgeCurve::Line | EdgeCurve::Circle(_)
        );
        let exact = match plane {
            Some((normal, d)) if charted => {
                crate::fix::edge::exact_plane_pcurve(topo, edge, forward, normal, d, tolerance)?
            }
            Some(_) | None => None,
        };
        if let Some(pcurve) = exact {
            topo.set_pcurve_oriented(edge, face, forward, pcurve)?;
            remus_topology::validation::validate_same_parameter_strict(
                topo,
                edge,
                face,
                forward,
                tolerance,
                SAME_PARAMETER_SAMPLES,
            )
            .map_err(|error| {
                HealError::UpgradeFailed(format!(
                    "rebuilt pcurve of edge {edge:?} on face {face:?} fails SameParameter: {error}"
                ))
            })?;
            rebuilt += 1;
        } else {
            dropped += 1;
        }
    }
    Ok((rebuilt, dropped))
}

/// Every edge a live face outside `solid` uses, sorted by handle.
fn edges_used_elsewhere(topo: &Topology, solid: SolidId) -> Result<Vec<EdgeId>, HealError> {
    let mut own = solid_faces(topo, solid)?;
    // Ties only between identical handles.
    own.compact_sort_unstable_by_key(|face| face.index());
    let mut shared: Vec<EdgeId> = Vec::new();
    for (face_id, face) in topo.faces().iter() {
        if own
            .binary_search_by_key(&face_id.index(), |face| face.index())
            .is_ok()
        {
            continue;
        }
        for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            // A face whose wire is gone holds no edge.
            let Ok(wire) = topo.wire(wire) else { continue };
            shared.extend(wire.edges().iter().map(remus_topology::OrientedEdge::edge));
        }
    }
    // Ties only between identical handles, which `dedup` then removes.
    shared.compact_sort_unstable_by_key(|edge| edge.index());
    shared.dedup();
    Ok(shared)
}

/// The faces of `solid` each touched edge bounds, and how far it lay from
/// each before the conversion.
type Incidence = Vec<(EdgeId, Vec<(FaceId, Gaps)>)>;

/// How far an edge lies from a face: along its trim ([`edge_offset`]) and
/// at each end vertex.
#[derive(Clone, Copy, Debug)]
struct Gaps {
    along: f64,
    start: f64,
    end: f64,
}

fn gaps(topo: &Topology, edge_id: EdgeId, face: FaceId) -> Result<Gaps, HealError> {
    let edge = topo.edge(edge_id)?;
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    let surface = topo.face(face)?.surface();
    let along = edge.strict_domain().map_or(f64::INFINITY, |domain| {
        edge_offset(edge.curve(), domain, start, end, surface)
    });
    Ok(Gaps {
        along,
        start: distance_to(surface, start),
        end: distance_to(surface, end),
    })
}

/// Every edge the conversion may have moved off a face (the converted edges
/// and the edges of converted faces), with the faces of `solid` it bounds
/// and how far it lay from each before the conversion.
fn edge_faces(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    edges: &[EdgeId],
) -> Result<Incidence, HealError> {
    let mut touched: Vec<EdgeId> = edges.to_vec();
    for &face in faces {
        let data = topo.face(face)?;
        for &wire in std::iter::once(&data.outer_wire()).chain(data.inner_wires()) {
            touched.extend(
                topo.wire(wire)?
                    .edges()
                    .iter()
                    .map(remus_topology::OrientedEdge::edge),
            );
        }
    }
    // Ties only between identical handles, which `dedup` then removes.
    touched.compact_sort_unstable_by_key(|edge| edge.index());
    touched.dedup();
    let mut incidence: Incidence = touched.iter().map(|&edge| (edge, Vec::new())).collect();
    for face in solid_faces(topo, solid)? {
        let data = topo.face(face)?;
        for &wire in std::iter::once(&data.outer_wire()).chain(data.inner_wires()) {
            for oriented in topo.wire(wire)?.edges() {
                if let Ok(slot) =
                    touched.binary_search_by_key(&oriented.edge().index(), |edge| edge.index())
                    && !incidence[slot].1.iter().any(|(seen, _)| *seen == face)
                {
                    let before = gaps(topo, oriented.edge(), face)?;
                    incidence[slot].1.push((face, before));
                }
            }
        }
    }
    Ok(incidence)
}

/// Measures, after the conversion, how far each touched edge lies from
/// every face it bounds, and raises the edge's tolerance (and an end
/// vertex's) to the gap where the conversion widened it past both the
/// entity's tolerance and the gap that was there before. Returns the number
/// of edges raised.
///
/// A gap the conversion widened past the normalization tolerance, or one
/// that cannot be measured, fails the conversion. A gap the source already
/// had (an exact rim on a faceted wall) is neither blamed on the conversion
/// nor hidden by a raised tolerance.
fn raise_boundary_tolerances(
    topo: &mut Topology,
    incidence: &Incidence,
    tolerance: f64,
) -> Result<usize, HealError> {
    // A gap that could not be measured before counts as none.
    let prior = |value: f64| if value.is_finite() { value } else { 0.0 };
    let mut raised = 0;
    for (edge_id, contacts) in incidence {
        let edge = topo.edge(*edge_id)?;
        let (start_id, end_id) = (edge.start(), edge.end());
        let start_tolerance = topo.vertex(start_id)?.tolerance();
        let end_tolerance = topo.vertex(end_id)?.tolerance();
        let own = edge.effective_tolerance(start_tolerance.max(end_tolerance));
        let (mut gap, mut start_gap, mut end_gap) = (0.0_f64, 0.0_f64, 0.0_f64);
        for &(face, before) in contacts {
            let after = gaps(topo, *edge_id, face)?;
            let was = prior(before.along);
            if !after.along.is_finite() || after.along > own.max(was) + tolerance {
                return Err(HealError::UpgradeFailed(format!(
                    "edge {edge_id:?} lies {:e} from face {face:?} after the conversion, \
                     {was:e} before (tolerance {tolerance:e}, edge {own:e})",
                    after.along
                )));
            }
            if widened(after.along, was, own) {
                gap = gap.max(after.along);
            }
            for (now, then, slot, vertex_tolerance) in [
                (after.start, before.start, &mut start_gap, start_tolerance),
                (after.end, before.end, &mut end_gap, end_tolerance),
            ] {
                if now.is_finite() && widened(now, prior(then), vertex_tolerance) {
                    *slot = slot.max(now);
                }
            }
        }
        if gap > own {
            topo.edge_mut(*edge_id)?.set_tolerance(Some(gap))?;
            raised += 1;
        }
        if start_gap > start_tolerance {
            topo.vertex_mut(start_id)?.set_tolerance(start_gap)?;
        }
        if end_gap > end_tolerance {
            topo.vertex_mut(end_id)?.set_tolerance(end_gap)?;
        }
    }
    Ok(raised)
}

/// Whether a gap `now` must be recorded in a tolerance `own`: past it, and
/// either the entity met its tolerance before (`then <= own`) or the
/// conversion widened a gap the source already had by more than the edge
/// conversion's own movement (`own`). A gap the source had, unwidened, is
/// left for validation to report, not hidden.
fn widened(now: f64, then: f64, own: f64) -> bool {
    now > own && (then <= own || now > then + own)
}

/// The size the default tolerance is read from: the diagonal of the box of
/// every vertex and every NURBS control point of the solid, or twice the
/// largest analytic radius, whichever is larger.
fn solid_size(topo: &Topology, solid: SolidId) -> Result<f64, HealError> {
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    let mut grow = |point: Point3| {
        for (axis, value) in [point.x(), point.y(), point.z()].into_iter().enumerate() {
            if value.is_finite() {
                low[axis] = low[axis].min(value);
                high[axis] = high[axis].max(value);
            }
        }
    };
    let mut radius = 0.0_f64;
    for face_id in solid_faces(topo, solid)? {
        let face = topo.face(face_id)?;
        match face.surface() {
            FaceSurface::Nurbs(nurbs) => nurbs
                .control_points()
                .iter()
                .flatten()
                .for_each(|p| grow(*p)),
            FaceSurface::Plane { .. } => {}
            other => radius = radius.max(other.estimate_radius()),
        }
        for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            for oriented in topo.wire(wire)?.edges() {
                let edge = topo.edge(oriented.edge())?;
                grow(topo.vertex(edge.start())?.point());
                grow(topo.vertex(edge.end())?.point());
                if let EdgeCurve::NurbsCurve(curve) = edge.curve() {
                    curve.control_points().iter().for_each(|p| grow(*p));
                }
            }
        }
    }
    let diagonal = if low[0].is_finite() {
        Vec3::new(high[0] - low[0], high[1] - low[1], high[2] - low[2]).length()
    } else {
        0.0
    };
    let size = diagonal.max(2.0 * radius);
    Ok(if size.is_finite() { size } else { 0.0 })
}

#[cfg(test)]
mod tests;
