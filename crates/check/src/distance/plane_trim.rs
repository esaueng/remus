//! Exact planar trim membership.
//!
//! A [`PlanarTrim`] reads a planar face's wires once; [`PlanarTrim::contains`]
//! then decides a point by casting an in-plane ray and counting its algebraic
//! events on each line and circular arc, so a circular rim is tested as the
//! circle itself rather than as its chords. The ray's frame depends only on
//! the plane normal, so each circle's phase is computed once at build.
//! A complete ellipse uses its normalized coordinates in the ray plane.
//! Natively a loop with any other curve (an elliptic arc, a parabola, a
//! hyperbola or a spline) is read whole by [`planar_spans`](super::planar_spans);
//! in the browser it is refused.
//! Point-to-face distance builds one per query; the point classifier caches
//! one per prepared face.

use std::borrow::Cow;

#[cfg(not(target_arch = "wasm32"))]
use remus_geometry::convert::certified_plane::certify_affine_nurbs_plane;
use remus_math::curves::{Circle3D, Ellipse3D};
#[cfg(not(target_arch = "wasm32"))]
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceId;
#[cfg(not(target_arch = "wasm32"))]
use remus_topology::face::FaceSurface;
use remus_topology::wire::{OrientedEdge, WireId};

use super::edge;
#[cfg(not(target_arch = "wasm32"))]
use super::planar_spans::{self, Side, SpanLoop};
use crate::CheckError;

/// An error a loop raises only once a query reaches it, so a point decided by
/// an earlier loop keeps the answer it had when wires were read per query.
#[derive(Debug, Clone)]
enum Deferred {
    Validation(String),
    Distance(Cow<'static, str>),
}

impl Deferred {
    fn error(&self) -> CheckError {
        match self {
            Self::Validation(message) => CheckError::ValidationFailed(message.clone()),
            Self::Distance(message) => CheckError::DistanceFailed(message.to_string()),
        }
    }
}

/// A circle with the ray-independent part of its ray events: the circle is
/// `c + cos_y·cos t + sin_y·sin t` along the frame's `y`.
#[derive(Debug, Clone)]
struct TrimCircle {
    circle: Circle3D,
    cos_y: f64,
    sin_y: f64,
    amplitude: f64,
    phase: f64,
}

impl TrimCircle {
    fn new(circle: &Circle3D, y: Vec3) -> Self {
        let cos_y = circle.radius() * circle.u_axis().dot(y);
        let sin_y = circle.radius() * circle.v_axis().dot(y);
        Self {
            circle: circle.clone(),
            cos_y,
            sin_y,
            amplitude: cos_y.hypot(sin_y),
            phase: sin_y.atan2(cos_y),
        }
    }
}

#[derive(Debug, Clone)]
enum TrimEdge {
    /// A straight edge's endpoints at its domain ends.
    Segment(Point3, Point3),
    /// A circular arc over its native domain `(a, b)`.
    Arc(TrimCircle, f64, f64),
    /// The first edge that cannot be decided; later edges never matter.
    Refused(Deferred),
}

#[derive(Debug, Clone)]
enum TrimLoop {
    /// One complete circular traversal (`complete_circle_wire`).
    Circle(TrimCircle),
    Ellipse(Ellipse3D),
    Edges(Vec<TrimEdge>),
    /// A loop of any curves, one of them neither straight nor circular.
    #[cfg(not(target_arch = "wasm32"))]
    Spans(SpanLoop),
    Refused(Deferred),
}

impl TrimLoop {
    /// Whether only a native build reads the loop.
    const fn is_spans(&self) -> bool {
        match self {
            #[cfg(not(target_arch = "wasm32"))]
            Self::Spans(_) => true,
            Self::Circle(_) | Self::Ellipse(_) | Self::Edges(_) | Self::Refused(_) => false,
        }
    }
}

/// The outer loop and holes of one planar face, seen from one plane normal.
#[derive(Debug, Clone)]
pub struct PlanarTrim {
    normal: Vec3,
    /// The in-plane ray direction and its normal, `None` for a degenerate
    /// plane normal (every query then refuses).
    axes: Option<(Vec3, Vec3)>,
    outer: TrimLoop,
    holes: Vec<TrimLoop>,
}

impl PlanarTrim {
    /// Whether some loop is read exactly on a curve that the wall beside it
    /// may only have sampled.
    pub(crate) fn has_exact_conic_or_spline(&self) -> bool {
        std::iter::once(&self.outer)
            .chain(&self.holes)
            .any(|boundary| match boundary {
                TrimLoop::Ellipse(_) => true,
                #[cfg(not(target_arch = "wasm32"))]
                TrimLoop::Spans(_) => true,
                TrimLoop::Circle(_) | TrimLoop::Edges(_) | TrimLoop::Refused(_) => false,
            })
    }

    #[cfg(test)]
    pub(crate) fn has_complete_ellipse(&self) -> bool {
        std::iter::once(&self.outer)
            .chain(&self.holes)
            .any(|boundary| matches!(boundary, TrimLoop::Ellipse(_)))
    }

    /// All loops have an algebraic containment predicate. A ray through an
    /// unresolved circular-arc event must still abstain.
    pub(crate) fn supports_cylinder_cap(&self) -> bool {
        self.axes.is_some()
            && std::iter::once(&self.outer)
                .chain(&self.holes)
                .all(|boundary| match boundary {
                    TrimLoop::Circle(_) | TrimLoop::Ellipse(_) => true,
                    TrimLoop::Edges(edges) => {
                        (edges.len() >= 3
                            || (edges.len() == 2
                                && edges.iter().any(|edge| matches!(edge, TrimEdge::Arc(..)))))
                            && edges.iter().all(|edge| match edge {
                                TrimEdge::Segment(..) => true,
                                TrimEdge::Arc(circle, ..) => {
                                    circle.amplitude.is_finite() && circle.amplitude > 0.0
                                }
                                TrimEdge::Refused(_) => false,
                            })
                    }
                    #[cfg(not(target_arch = "wasm32"))]
                    TrimLoop::Spans(_) => false,
                    TrimLoop::Refused(_) => false,
                })
    }

    /// Owned vector storage of a fully supported trim. A deferred error stays
    /// on the normal query path, including its original evaluation order.
    pub(crate) fn cache_heap_bytes(&self) -> Option<usize> {
        let mut bytes = self.holes.capacity().saturating_mul(size_of::<TrimLoop>());
        for boundary in std::iter::once(&self.outer).chain(&self.holes) {
            match boundary {
                TrimLoop::Circle(_) | TrimLoop::Ellipse(_) => {}
                TrimLoop::Edges(edges)
                    if !edges
                        .iter()
                        .any(|edge| matches!(edge, TrimEdge::Refused(_))) =>
                {
                    bytes = bytes
                        .saturating_add(edges.capacity().saturating_mul(size_of::<TrimEdge>()));
                }
                _ => return None,
            }
        }
        Some(bytes)
    }

    /// Read the face's wires.
    ///
    /// # Errors
    ///
    /// Returns an error if a referenced topology entity is missing. Edge
    /// kinds and domains that cannot be decided are refused by
    /// [`PlanarTrim::contains`] when a query reaches them.
    pub fn build(topo: &Topology, face_id: FaceId, normal: Vec3) -> Result<Self, CheckError> {
        let face = topo.face(face_id)?;
        // The frame's axes do not depend on its origin.
        let axes = remus_math::frame::Frame3::from_normal(Point3::new(0.0, 0.0, 0.0), normal)
            .ok()
            .map(|frame| (frame.x, frame.y));
        let y = axes.map_or(Vec3::new(0.0, 0.0, 0.0), |(_, y)| y);
        Ok(Self {
            normal,
            axes,
            outer: build_loop(topo, face_id, face.outer_wire(), normal, y)?,
            holes: face
                .inner_wires()
                .iter()
                .map(|&hole| build_loop(topo, face_id, hole, normal, y))
                .collect::<Result<_, _>>()?,
        })
    }

    /// A containment ray can graze an arc endpoint far from the query.
    /// At the center of a sector *both* coordinate axes can do so.
    /// Rebuild arc phases in perpendicular and oblique bases, keeping
    /// the same algebraic tests and refusing any unresolved reading.
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn retry_cap_contains(
        &self,
        topo: &Topology,
        face_id: FaceId,
        point: Point3,
    ) -> Result<bool, CheckError> {
        let Some((x, y)) = self.axes else {
            return self.contains_cylinder_cap(point);
        };
        let face = topo.face(face_id)?;
        let retry = |u: Vec3, v: Vec3| {
            let other = Self {
                normal: self.normal,
                axes: Some((u, v)),
                outer: build_loop(topo, face_id, face.outer_wire(), self.normal, v)?,
                holes: face
                    .inner_wires()
                    .iter()
                    .map(|&hole| build_loop(topo, face_id, hole, self.normal, v))
                    .collect::<Result<_, _>>()?,
            };
            other.contains_cylinder_cap(point)
        };
        match retry(-y, x) {
            Err(CheckError::DistanceFailed(_)) => retry(x * 0.6 + y * 0.8, y * 0.6 - x * 0.8),
            result => result,
        }
    }

    /// Whether `point`, on the face's plane, lies in the face. The parity
    /// test visits the outer loop and every hole independently. Nested holes
    /// alternate void and material, so the point is in the face when an even
    /// number of holes contain it.
    ///
    /// # Errors
    ///
    /// Refuses degenerate normals, unsupported trims, invalid edge
    /// domains, and ray events it cannot resolve exactly.
    pub fn contains(&self, point: Point3) -> Result<bool, CheckError> {
        self.contains_with_arc_qualification(point, false, &mut false)
    }

    pub(crate) fn contains_cylinder_cap(&self, point: Point3) -> Result<bool, CheckError> {
        self.contains_with_arc_qualification(point, true, &mut false)
    }

    /// [`Self::contains`], and whether it had to ask a loop that only a native
    /// build reads.
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn contains_by(&self, point: Point3) -> Result<(bool, bool), CheckError> {
        let mut spans = false;
        let inside = self.contains_with_arc_qualification(point, false, &mut spans)?;
        Ok((inside, spans))
    }

    /// Whether some loop it reads has an elliptic, parabolic or hyperbolic edge.
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn has_conic(&self) -> bool {
        std::iter::once(&self.outer)
            .chain(&self.holes)
            .any(|boundary| match boundary {
                TrimLoop::Ellipse(_) => true,
                TrimLoop::Spans(spans) => spans.has_conic(),
                TrimLoop::Circle(_) | TrimLoop::Edges(_) | TrimLoop::Refused(_) => false,
            })
    }

    /// Whether every loop with a curve other than a line or a circle keeps to
    /// the plane within the linear tolerance. A foot inside such a trim is
    /// nearer than those curves.
    ///
    /// # Errors
    ///
    /// Refuses a loop that leaves the plane by more than its edges' tolerance.
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn keeps_to_plane(
        &self,
        topo: &Topology,
        face_id: FaceId,
    ) -> Result<bool, CheckError> {
        let face = topo.face(face_id)?;
        let wires = std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied());
        let mut flat = true;
        for (boundary, wire) in std::iter::once(&self.outer).chain(&self.holes).zip(wires) {
            flat &= match boundary {
                TrimLoop::Circle(_) | TrimLoop::Edges(_) => true,
                TrimLoop::Spans(spans) => spans.is_flat(),
                // Membership reads a whole ellipse in the plane's coordinates
                // only, wherever it is.
                TrimLoop::Ellipse(_) => match span_loop(topo, face_id, wire, self.normal)? {
                    TrimLoop::Spans(spans) => spans.is_flat(),
                    TrimLoop::Refused(refusal) => return Err(refusal.error()),
                    TrimLoop::Circle(_) | TrimLoop::Ellipse(_) | TrimLoop::Edges(_) => false,
                },
                TrimLoop::Refused(refusal) => return Err(refusal.error()),
            };
        }
        Ok(flat)
    }

    fn contains_with_arc_qualification(
        &self,
        point: Point3,
        qualify_arcs: bool,
        spans: &mut bool,
    ) -> Result<bool, CheckError> {
        let Some((x, y)) = self.axes else {
            remus_math::frame::Frame3::from_normal(point, self.normal)?;
            return Err(CheckError::DistanceFailed("degenerate plane normal".into()));
        };
        // A point on a loop's own curve is on the face, whichever side of it
        // the material is.
        let mut judge = |boundary: &TrimLoop| {
            *spans |= boundary.is_spans();
            self.loop_contains(boundary, point, x, y, qualify_arcs)
        };
        let Some(inside) = judge(&self.outer)? else {
            return Ok(true);
        };
        if !inside {
            return Ok(false);
        }
        let mut in_holes = 0usize;
        for hole in &self.holes {
            let Some(inside) = judge(hole)? else {
                return Ok(true);
            };
            in_holes += usize::from(inside);
        }
        Ok(in_holes.is_multiple_of(2))
    }

    /// Whether `point` is within one loop; `None` on the curve of a loop that
    /// knows its own boundary.
    #[cfg_attr(target_arch = "wasm32", allow(clippy::unused_self))]
    fn loop_contains(
        &self,
        boundary: &TrimLoop,
        point: Point3,
        x: Vec3,
        y: Vec3,
        qualify_arcs: bool,
    ) -> Result<Option<bool>, CheckError> {
        #[cfg(not(target_arch = "wasm32"))]
        if let TrimLoop::Spans(spans) = boundary {
            planar_spans::placed(point)?;
            let axes = planar_spans::kept_axes(self.normal);
            let scale = axes.map(|i| point.0[i].abs());
            let rounding = planar_spans::rounding(scale[0].max(scale[1]));
            return match spans.side(point, axes, rounding) {
                Ok(Side::Boundary) => Ok(None),
                Ok(Side::Inside(inside)) => Ok(Some(inside)),
                Err(error) => Err(as_distance(error)),
            };
        }
        loop_contains(boundary, point, x, y, qualify_arcs).map(Some)
    }
}

/// Exact planar trim membership, as [`PlanarTrim`] reads the face.
///
/// # Errors
///
/// As [`PlanarTrim::build`] and [`PlanarTrim::contains`].
pub fn plane_point_in_face(
    topo: &Topology,
    face_id: FaceId,
    point: Point3,
    normal: Vec3,
) -> Result<bool, CheckError> {
    PlanarTrim::build(topo, face_id, normal)?.contains(point)
}

/// The plane of a face as a unit normal and an offset, both the carrier's own:
/// a rim may be sewn off its plane, so no vertex tells where that is.
#[cfg(not(target_arch = "wasm32"))]
fn plane_of(topo: &Topology, face_id: FaceId, normal: Vec3) -> Result<(Vec3, f64), CheckError> {
    let unit = normal.normalize()?;
    let face = topo.face(face_id)?;
    let (own, offset) = match face.surface() {
        FaceSurface::Plane { normal: own, d } => {
            if own.0.map(f64::to_bits) == normal.0.map(f64::to_bits) {
                return Ok((unit, d / normal.length()));
            }
            (own.normalize()?, d / own.length())
        }
        FaceSurface::Nurbs(surface) => {
            let plane = certify_affine_nurbs_plane(surface, Tolerance::new().linear)
                .ok_or_else(no_plane)?;
            (plane.normal(), plane.offset())
        }
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => return Err(no_plane()),
    };
    // The caller's normal may be the carrier's turned over or rescaled: its
    // offset is that of a point of the carrier, the one nearest the rim.
    let first = topo.wire(face.outer_wire())?.edges().first().copied();
    let Some(first) = first else {
        return Err(CheckError::DistanceFailed("empty planar trim".into()));
    };
    let p = topo.vertex(topo.edge(first.edge())?.start())?.point() - Point3::new(0.0, 0.0, 0.0);
    Ok((unit, unit.dot(p - own * (own.dot(p) - offset))))
}

#[cfg(not(target_arch = "wasm32"))]
fn no_plane() -> CheckError {
    CheckError::DistanceFailed("planar trim of a carrier that is no plane".into())
}

/// The span reader's refusals, as this module's.
#[cfg(not(target_arch = "wasm32"))]
fn as_distance(error: CheckError) -> CheckError {
    match error {
        CheckError::ClassificationFailed(message) => CheckError::DistanceFailed(message),
        other => other,
    }
}

/// A loop holding a curve the ray events cannot read, or its refusal.
#[cfg(not(target_arch = "wasm32"))]
fn span_loop(
    topo: &Topology,
    face_id: FaceId,
    wire_id: WireId,
    normal: Vec3,
) -> Result<TrimLoop, CheckError> {
    let read = plane_of(topo, face_id, normal)
        .and_then(|(unit, offset)| SpanLoop::read(topo, wire_id, unit, offset));
    match read.map_err(as_distance) {
        Ok(spans) => Ok(TrimLoop::Spans(spans)),
        Err(CheckError::ValidationFailed(message)) => {
            Ok(TrimLoop::Refused(Deferred::Validation(message)))
        }
        Err(CheckError::DistanceFailed(message)) => {
            Ok(TrimLoop::Refused(Deferred::Distance(message.into())))
        }
        Err(error) => Err(error),
    }
}

#[cfg_attr(target_arch = "wasm32", allow(unused_variables))]
fn build_loop(
    topo: &Topology,
    face_id: FaceId,
    wire_id: WireId,
    normal: Vec3,
    y: Vec3,
) -> Result<TrimLoop, CheckError> {
    let wire = topo.wire(wire_id)?;
    if wire.is_closed() {
        match complete_conic_cycle(topo, wire.edges().iter().copied(), false) {
            Ok(Some(CompleteConic::Circle(circle))) => {
                return Ok(TrimLoop::Circle(TrimCircle::new(circle, y)));
            }
            Ok(Some(CompleteConic::Ellipse(ellipse))) => {
                return Ok(TrimLoop::Ellipse(ellipse.clone()));
            }
            Ok(None) => {}
            Err(CheckError::ValidationFailed(message)) => {
                return Ok(TrimLoop::Refused(Deferred::Validation(message)));
            }
            Err(error) => return Err(error),
        }
    }
    let mut edges = Vec::new();
    for oriented in wire.edges() {
        let edge = topo.edge(oriented.edge())?;
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let (a, b) = match edge.strict_domain() {
            Ok(domain) => domain,
            Err(error) => {
                // As `crate::error::edge_domain_validation`.
                edges.push(TrimEdge::Refused(Deferred::Validation(error.to_string())));
                break;
            }
        };
        match edge.curve() {
            curve if edge::is_linear_curve(curve) => edges.push(TrimEdge::Segment(
                curve.evaluate_with_endpoints(a, start, end),
                curve.evaluate_with_endpoints(b, start, end),
            )),
            EdgeCurve::Circle(circle) => {
                edges.push(TrimEdge::Arc(TrimCircle::new(circle, y), a, b));
            }
            EdgeCurve::Line
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::NurbsCurve(_) => {
                #[cfg(not(target_arch = "wasm32"))]
                return span_loop(topo, face_id, wire_id, normal);
                #[cfg(target_arch = "wasm32")]
                {
                    edges.push(TrimEdge::Refused(Deferred::Distance(
                        "certified planar trim membership requires lines, circles or a complete ellipse"
                            .into(),
                    )));
                    break;
                }
            }
        }
    }
    Ok(TrimLoop::Edges(edges))
}

/// The exact carrier shared by all arcs in a complete traversal.
#[derive(Clone, Copy)]
pub enum CompleteConic<'a> {
    Circle(&'a Circle3D),
    Ellipse(&'a Ellipse3D),
}

impl<'a> CompleteConic<'a> {
    const fn of(curve: &'a EdgeCurve) -> Option<Self> {
        match curve {
            EdgeCurve::Circle(circle) => Some(Self::Circle(circle)),
            EdgeCurve::Ellipse(ellipse) => Some(Self::Ellipse(ellipse)),
            EdgeCurve::Line
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::NurbsCurve(_) => None,
        }
    }

    #[allow(clippy::float_cmp)] // Identical stored carriers, not a tolerance weld.
    fn same_carrier(self, other: Self) -> bool {
        match (self, other) {
            (Self::Circle(a), Self::Circle(b)) => {
                a.center() == b.center()
                    && a.radius() == b.radius()
                    && a.u_axis() == b.u_axis()
                    && a.v_axis() == b.v_axis()
            }
            (Self::Ellipse(a), Self::Ellipse(b)) => {
                a.center() == b.center()
                    && a.semi_major() == b.semi_major()
                    && a.semi_minor() == b.semi_minor()
                    && a.u_axis() == b.u_axis()
                    && a.v_axis() == b.v_axis()
            }
            _ => false,
        }
    }
}

#[cfg(test)]
pub(super) fn complete_circle_wire(
    topo: &Topology,
    wire_id: WireId,
) -> Result<Option<&Circle3D>, CheckError> {
    let wire = topo.wire(wire_id)?;
    if !wire.is_closed() {
        return Ok(None);
    }
    match complete_conic_cycle(topo, wire.edges().iter().copied(), false)? {
        Some(CompleteConic::Circle(circle)) => Ok(Some(circle)),
        _ => Ok(None),
    }
}

/// Recognize one complete conic traversal without summing interval
/// lengths. The carrier and all topological junctions must agree. The
/// only parameter discontinuity is one full turn, checked by the existing
/// closed-edge domain rule. An ellipse or wall rim can cross that
/// discontinuity between two arcs. Planar circles keep the existing
/// closing-seam rule.
#[allow(clippy::float_cmp)]
pub fn complete_conic_cycle(
    topo: &Topology,
    edges: impl IntoIterator<Item = OrientedEdge>,
    allow_internal_wrap: bool,
) -> Result<Option<CompleteConic<'_>>, CheckError> {
    let mut edges = edges.into_iter().peekable();
    let Some(&first) = edges.peek() else {
        return Ok(None);
    };
    let first_edge = topo.edge(first.edge())?;
    let Some(carrier) = CompleteConic::of(first_edge.curve()) else {
        return Ok(None);
    };
    let (a, b) = first_edge
        .strict_domain()
        .map_err(crate::error::edge_domain_validation)?;
    let (start, end) = if first.is_forward() { (a, b) } else { (b, a) };
    let increasing = end > start;
    let first_vertex = first.oriented_start(first_edge);
    let mut parameter = start;
    let mut vertex = first_vertex;
    let mut wrap = None;
    for oriented in edges {
        let edge = topo.edge(oriented.edge())?;
        if !CompleteConic::of(edge.curve()).is_some_and(|conic| carrier.same_carrier(conic)) {
            return Ok(None);
        }
        let (a, b) = edge
            .strict_domain()
            .map_err(crate::error::edge_domain_validation)?;
        let (a, b) = if oriented.is_forward() {
            (a, b)
        } else {
            (b, a)
        };
        if (b > a) != increasing || oriented.oriented_start(edge) != vertex {
            return Ok(None);
        }
        if a != parameter {
            if (!allow_internal_wrap && !matches!(carrier, CompleteConic::Ellipse(_)))
                || wrap.is_some()
            {
                return Ok(None);
            }
            wrap = Some((a, parameter));
        }
        parameter = b;
        vertex = oriented.oriented_end(edge);
    }
    if vertex != first_vertex {
        return Ok(None);
    }
    let turn = match wrap {
        Some(turn) if parameter == start => turn,
        Some(_) => return Ok(None),
        None => (start, parameter),
    };
    let mut full_turn = first_edge.clone();
    full_turn.set_end(full_turn.start());
    full_turn.set_trim(Some(turn));
    Ok(full_turn.strict_domain().is_ok().then_some(carrier))
}

/// Ray-parity membership in one loop, casting along `x` from `point` with
/// `y` the in-plane normal of the ray.
#[allow(clippy::too_many_lines, clippy::float_cmp)] // Exact half-open interval endpoints.
fn loop_contains(
    trim: &TrimLoop,
    point: Point3,
    x: Vec3,
    y: Vec3,
    qualify_arcs: bool,
) -> Result<bool, CheckError> {
    let edges = match trim {
        TrimLoop::Refused(deferred) => return Err(deferred.error()),
        TrimLoop::Circle(TrimCircle {
            circle,
            amplitude,
            phase,
            ..
        }) => {
            let amplitude = *amplitude;
            let center = circle.center() - point;
            let center_y = center.dot(y);
            if !amplitude.is_finite() || amplitude <= 0.0 || !center_y.is_finite() {
                return Err(CheckError::DistanceFailed(
                    "complete circular trim has no finite ray events".into(),
                ));
            }
            let ordinate = -center_y / amplitude;
            if ordinate.abs() >= 1.0 {
                return Ok(false);
            }
            let angle = ordinate.acos();
            // A complete traversal has each algebraic ray event exactly once.
            // Its arbitrary seam cannot remove or duplicate an event.
            let mut crossings = 0;
            for parameter in [phase - angle, *phase + angle] {
                let abscissa = (circle.evaluate(parameter) - point).dot(x);
                if !abscissa.is_finite() {
                    return Err(CheckError::DistanceFailed(
                        "complete circular trim has no finite ray events".into(),
                    ));
                }
                if abscissa > 0.0 {
                    crossings += 1;
                }
            }
            return Ok(crossings % 2 != 0);
        }
        TrimLoop::Ellipse(ellipse) => return ellipse_contains(ellipse, point, x, y),
        // Its own reader answers before this one is asked.
        #[cfg(not(target_arch = "wasm32"))]
        TrimLoop::Spans(_) => {
            return Err(CheckError::DistanceFailed(
                "a curved planar trim has no ray events".into(),
            ));
        }
        TrimLoop::Edges(edges) => edges,
    };
    let mut crossings = 0;
    for trim_edge in edges {
        match trim_edge {
            TrimEdge::Refused(deferred) => return Err(deferred.error()),
            TrimEdge::Segment(start, end) => {
                let p = *start - point;
                let q = *end - point;
                let (py, qy) = (p.dot(y), q.dot(y));
                if (py > 0.0) != (qy > 0.0) {
                    let t = -py / (qy - py);
                    if (q.dot(x) - p.dot(x)).mul_add(t, p.dot(x)) > 0.0 {
                        crossings += 1;
                    }
                }
            }
            TrimEdge::Arc(
                TrimCircle {
                    circle,
                    cos_y,
                    sin_y,
                    amplitude,
                    phase,
                },
                a,
                b,
            ) => {
                let (a, b) = (*a, *b);
                let (cos_y, sin_y, amplitude, phase) = (*cos_y, *sin_y, *amplitude, *phase);
                let center = circle.center() - point;
                let ordinate = -center.dot(y) / amplitude;
                let ordinate_scale = || {
                    center.x().abs() * y.x().abs()
                        + center.y().abs() * y.y().abs()
                        + center.z().abs() * y.z().abs()
                        + cos_y.abs()
                        + sin_y.abs()
                };
                if qualify_arcs {
                    let error = 64.0 * f64::EPSILON * (ordinate_scale() / amplitude);
                    if !error.is_finite()
                        || !ordinate.is_finite()
                        || (ordinate.abs() - 1.0).abs() <= error
                    {
                        return Err(CheckError::DistanceFailed(
                            "circular trim ray tangency is unresolved".into(),
                        ));
                    }
                }
                // A tangent contributes no parity change.
                if ordinate.abs() >= 1.0 {
                    continue;
                }
                let angle = ordinate.acos();
                let (lo, hi) = (a.min(b), a.max(b));
                let period = std::f64::consts::TAU;
                // Refuse arithmetic-ambiguous partial-arc admission. This is
                // an error enclosure, not a geometric endpoint snap: no
                // uncertain ray event is promoted into a crossing.
                let angle_roundoff = 64.0
                    * f64::EPSILON
                    * (lo.abs().max(hi.abs()).max(period)
                        + (ordinate_scale() / amplitude) / (1.0 - ordinate * ordinate).sqrt());
                if !angle_roundoff.is_finite() || angle_roundoff >= period / 4.0 {
                    return Err(CheckError::DistanceFailed(
                        "circular trim ray-event admission is unresolved".into(),
                    ));
                }
                for raw in [phase - angle, phase + angle] {
                    let t = raw + period * ((lo - raw) / period).ceil();
                    if !t.is_finite()
                        || [t - period, t, t + period].into_iter().any(|candidate| {
                            (candidate - lo).abs() <= angle_roundoff
                                || (candidate - hi).abs() <= angle_roundoff
                        })
                    {
                        return Err(CheckError::DistanceFailed(
                            "circular trim ray-event endpoint is unresolved".into(),
                        ));
                    }
                    if t > hi {
                        continue;
                    }
                    let derivative = (-cos_y).mul_add(t.sin(), sin_y * t.cos());
                    let interior = t > lo && t < hi;
                    let lower_crossing = t == lo && derivative > 0.0;
                    let upper_crossing = t == hi && derivative < 0.0;
                    if (interior || lower_crossing || upper_crossing)
                        && (circle.evaluate(t) - point).dot(x) > 0.0
                    {
                        crossings += 1;
                    }
                }
            }
        }
    }
    Ok(crossings % 2 != 0)
}

/// Solve the ellipse's unit-circle coordinates in the face frame. Using
/// the projected axes keeps the test in the same plane as the polygon and
/// circular-arc paths even when a sewn carrier has a slightly different
/// normal from the face.
fn ellipse_contains(
    ellipse: &Ellipse3D,
    point: Point3,
    x: Vec3,
    y: Vec3,
) -> Result<bool, CheckError> {
    let u = ellipse.u_axis();
    let v = ellipse.v_axis();
    let (ux, uy, vx, vy) = (u.dot(x), u.dot(y), v.dot(x), v.dot(y));
    let determinant = ux.mul_add(vy, -uy * vx);
    let roundoff = 64.0 * f64::EPSILON * ((ux * vy).abs() + (uy * vx).abs());
    if !determinant.is_finite() || determinant.abs() <= roundoff {
        return Err(CheckError::DistanceFailed(
            "complete ellipse trim has an unresolved plane projection".into(),
        ));
    }

    let delta = point - ellipse.center();
    let (px, py) = (delta.dot(x), delta.dot(y));
    let along_u = px.mul_add(vy, -py * vx) / determinant / ellipse.semi_major();
    let along_v = py.mul_add(ux, -px * uy) / determinant / ellipse.semi_minor();
    let radius = along_u.hypot(along_v);
    if !radius.is_finite() {
        return Err(CheckError::DistanceFailed(
            "complete ellipse trim membership is non-finite".into(),
        ));
    }
    Ok(radius < 1.0)
}
