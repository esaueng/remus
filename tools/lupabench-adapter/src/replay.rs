//! Replay a `lupabench.history/1`, `/2` or `/3` history in Remus.
//!
//! Each extrude feature places its profiles on their sketch planes at the
//! start offset, extrudes each along the plane normal, fuses them, and
//! combines the result with the body so far: `new` and `join` fuse, `cut`
//! subtracts, `intersect` intersects. A revolve feature does the same with
//! its profiles turned to the start angle and revolved from there. A history's separate new bodies are
//! fused into one body (DeepCAD's own reconstruction does the same); a body
//! that falls apart is measured lump by lump (see [`crate::lumps`]). Every
//! boolean is exact-only: a result Remus cannot build exactly is a refusal,
//! not a mesh.
//!
//! A loop is built only as written: each segment must start within
//! [`SKETCH_TOLERANCE`] of where the previous one ends, an arc's ends must
//! lie on one circle within it, and only segments no longer than it (an
//! arc measured along itself) are dropped. Anything else is refused at the
//! `profile` stage rather than built as another profile.
//!
//! A fillet or chamfer changes the body so far on the edges its selectors
//! name (see [`crate::select`]), all in one step. A blend Remus would leave
//! part of undone, or run on past where the history ends it, is refused.
//!
//! Patterns and mirrors carry the features they name out again (see
//! [`crate::copies`]), and a shell or an edit changes the body so far by its
//! faces (see [`crate::edit`]).

use remus_blend::g1_chain::expand_g1_chain;
use remus_math::context::{CancellationToken, FallbackPolicy, OperationContext};
use remus_math::curves::Circle3D;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
#[cfg(not(target_arch = "wasm32"))]
use remus_operations::blend_ops::fillet_mitered;
use remus_operations::blend_ops::{
    BlendResult, blend_failure_code, chamfer_v2, fillet_cascade_with_context,
};
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::extrude::extrude;
use remus_operations::revolve::revolve;
use remus_topology::Topology;
use remus_topology::builder::make_circle_edge_with_ref;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use crate::copies::{Action, Blend, Features};
use crate::edit;
use crate::protocol::{
    Axis, By, EdgeSelector, Feature, Frame, History, Loop, Operation, P2, P3, Response, Segment,
    SketchProfile,
};
use crate::select::{Selection, select, select_faces};

/// Vertex and edge tolerance of the sketch, millimetres.
pub const SKETCH_TOLERANCE: f64 = 1e-7;

/// How far past a full turn a revolve's angles may span and still mean one,
/// radians: rounding of a full turn written as two angles.
const TURN_TOLERANCE: f64 = 1e-9;

/// The reason given when a body ends with no material.
pub const EMPTY_RESULT: &str =
    "the result is empty: no material is left, and lupabench/1 has no empty body";

/// Why a replay stopped.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Refusal {
    /// An operation was refused.
    Refused {
        /// Where: `profile`, `extrude`, `revolve`, `boolean:fuse-profiles`
        /// (the profiles of one feature), `boolean:fuse-new` (a new body
        /// with the body so far), `boolean:fuse-pieces` (the solids of a
        /// file), `boolean:fuse`, `boolean:cut`, `boolean:intersect`,
        /// `select` (the edges of a blend, or the faces of a shell or an
        /// edit), or the type of the feature.
        stage: String,
        /// The message.
        reason: String,
        /// Who refused.
        by: By,
    },
    /// The history needs something this adapter does not replay.
    Unsupported(String),
    /// The work was given up when asked to.
    Cancelled,
}

impl Refusal {
    /// What Remus answered when it was asked.
    ///
    /// An exact boolean that gives up says the same whatever stopped it, and
    /// keeps the cause beside its message; the reason names both.
    pub(crate) fn kernel(stage: &str, error: impl std::fmt::Display + 'static) -> Self {
        let any: &dyn std::any::Any = &error;
        let reason = match any.downcast_ref::<OperationsError>() {
            Some(OperationsError::ExactOnlyUnattainable { cause: Some(cause) }) => {
                format!("{error} ({cause})")
            }
            _ => error.to_string(),
        };
        Self::Refused {
            stage: stage.to_owned(),
            reason,
            by: By::Kernel,
        }
    }

    /// What the adapter does not ask Remus for.
    pub(crate) fn adapter(stage: &str, reason: impl std::fmt::Display) -> Self {
        Self::Refused {
            stage: stage.to_owned(),
            reason: reason.to_string(),
            by: By::Adapter,
        }
    }

    /// As a protocol response.
    #[must_use]
    pub fn into_response(self) -> Response {
        match self {
            Self::Refused { stage, reason, by } => Response::Refused { stage, reason, by },
            Self::Unsupported(feature) => Response::Unsupported {
                feature,
                reason: String::new(),
            },
            Self::Cancelled => Response::Cancelled,
        }
    }
}

fn point(frame: &Frame, p: P2, h: f64) -> Point3 {
    Point3::new(
        frame.origin[0] + frame.x[0] * p[0] + frame.y[0] * p[1] + frame.z[0] * h,
        frame.origin[1] + frame.x[1] * p[0] + frame.y[1] * p[1] + frame.z[1] * h,
        frame.origin[2] + frame.x[2] * p[0] + frame.y[2] * p[1] + frame.z[2] * h,
    )
}

pub(crate) const fn vec(v: [f64; 3]) -> Vec3 {
    Vec3::new(v[0], v[1], v[2])
}

fn start(segment: &Segment) -> P2 {
    match *segment {
        Segment::Line { start, .. } | Segment::Arc { start, .. } => start,
        Segment::Circle { center, radius, .. } => [center[0] + radius, center[1]],
    }
}

fn segment_end(segment: &Segment) -> P2 {
    match *segment {
        Segment::Line { end, .. } | Segment::Arc { end, .. } => end,
        Segment::Circle { center, radius, .. } => [center[0] + radius, center[1]],
    }
}

fn distance(a: P2, b: P2) -> f64 {
    (b[0] - a[0]).hypot(b[1] - a[1])
}

/// The counter-clockwise sweep from `from` to `to` about `center`, in
/// `[0, 2π)`.
fn arc_sweep(from: P2, to: P2, center: P2) -> f64 {
    let a0 = (from[1] - center[1]).atan2(from[0] - center[0]);
    let a1 = (to[1] - center[1]).atan2(to[0] - center[0]);
    (a1 - a0).rem_euclid(std::f64::consts::TAU)
}

/// A segment's length along itself: an arc's is its radius times its
/// sweep, never its chord (an arc of nearly a full turn has a short chord).
fn segment_length(segment: &Segment) -> Result<f64, Refusal> {
    let length = match *segment {
        Segment::Line { start, end } => distance(start, end),
        Segment::Arc {
            start,
            end,
            center,
            ccw,
            ..
        } => {
            let (from, to) = if ccw { (start, end) } else { (end, start) };
            distance(from, center) * arc_sweep(from, to, center)
        }
        Segment::Circle { radius, .. } => std::f64::consts::TAU * radius,
    };
    if length.is_finite() {
        Ok(length)
    } else {
        Err(Refusal::adapter("profile", "a segment of no finite length"))
    }
}

/// One closed wire for a loop on `frame` at offset `h`.
fn wire(topo: &mut Topology, frame: &Frame, l: &Loop, h: f64) -> Result<WireId, Refusal> {
    if let [
        Segment::Circle {
            center,
            radius,
            ccw,
        },
    ] = l.segments.as_slice()
    {
        let edge = make_circle_edge_with_ref(
            topo,
            point(frame, *center, h),
            vec(frame.z),
            *radius,
            vec(frame.x),
            SKETCH_TOLERANCE,
        )
        .map_err(|e| Refusal::kernel("profile", e))?;
        return Ok(topo.add_wire(
            Wire::new(vec![OrientedEdge::new(edge, *ccw)], true)
                .map_err(|e| Refusal::kernel("profile", e))?,
        ));
    }
    if l.segments
        .iter()
        .any(|s| matches!(s, Segment::Circle { .. }))
    {
        return Err(Refusal::Unsupported("circle sharing a loop".to_owned()));
    }
    // Each segment starts where the previous one ends.
    let n = l.segments.len();
    for i in 0..n {
        let (end, next) = (segment_end(&l.segments[i]), start(&l.segments[(i + 1) % n]));
        if distance(end, next) > SKETCH_TOLERANCE {
            return Err(Refusal::adapter(
                "profile",
                format!("open loop: segment {i} ends at {end:?}, the next starts at {next:?}"),
            ));
        }
    }
    // Drop segments no longer than the tolerance; their neighbours share
    // the vertex.
    let mut segments: Vec<&Segment> = Vec::with_capacity(n);
    for segment in &l.segments {
        if segment_length(segment)? > SKETCH_TOLERANCE {
            segments.push(segment);
        }
    }
    if segments.len() < 2 {
        return Err(Refusal::adapter(
            "profile",
            "loop has fewer than two segments",
        ));
    }
    // What is left still closes: each kept segment ends where the next
    // kept one starts, and no kept segment ends where it starts.
    let n = segments.len();
    for i in 0..n {
        let (end, next) = (segment_end(segments[i]), start(segments[(i + 1) % n]));
        if distance(end, next) > SKETCH_TOLERANCE {
            return Err(Refusal::adapter(
                "profile",
                format!(
                    "segments dropped as degenerate leave a gap of {} between {end:?} and {next:?}",
                    distance(end, next)
                ),
            ));
        }
        if distance(start(segments[i]), end) <= SKETCH_TOLERANCE {
            return Err(Refusal::adapter(
                "profile",
                format!("segment {i} ends within the sketch tolerance of its start"),
            ));
        }
    }
    let vertices: Vec<_> = segments
        .iter()
        .map(|s| topo.add_vertex(Vertex::new(point(frame, start(s), h), SKETCH_TOLERANCE)))
        .collect();
    let mut oriented = Vec::with_capacity(n);
    for (i, segment) in segments.iter().enumerate() {
        let (v0, v1) = (vertices[i], vertices[(i + 1) % n]);
        match **segment {
            Segment::Line { .. } => {
                let edge = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
                oriented.push(OrientedEdge::new(edge, true));
            }
            Segment::Arc {
                start,
                end,
                center,
                radius: declared,
                ccw,
            } => {
                // The edge runs counter-clockwise from its start vertex, so
                // a clockwise arc is the reversed use of the arc from its end.
                let (from, to, first, last) = if ccw {
                    (start, end, v0, v1)
                } else {
                    (end, start, v1, v0)
                };
                let a0 = (from[1] - center[1]).atan2(from[0] - center[0]);
                let sweep = arc_sweep(from, to, center);
                if sweep <= 0.0 {
                    return Err(Refusal::adapter("profile", "arc of no sweep"));
                }
                // The circle through the edge's first vertex: the history
                // keeps its arcs' ends on their circles to rounding, and the
                // other end must lie on it within the sketch tolerance.
                let radius = distance(from, center);
                if radius.is_nan() || radius <= 0.0 || (radius / declared - 1.0).abs() > 1e-6 {
                    return Err(Refusal::adapter(
                        "profile",
                        "arc radius does not match its ends",
                    ));
                }
                let off = (distance(to, center) - radius).abs();
                if off.is_nan() || off > SKETCH_TOLERANCE {
                    return Err(Refusal::adapter(
                        "profile",
                        format!("arc ends {off} off the circle through its start"),
                    ));
                }
                let (s, c) = a0.sin_cos();
                let u = vec(frame.x) * c + vec(frame.y) * s;
                let v = vec(frame.z).cross(u);
                let circle =
                    Circle3D::with_axes(point(frame, center, h), vec(frame.z), radius, u, v)
                        .map_err(|e| Refusal::kernel("profile", e))?;
                let mut edge = Edge::with_tolerance(
                    first,
                    last,
                    EdgeCurve::Circle(circle),
                    Some(SKETCH_TOLERANCE),
                );
                edge.set_trim(Some((0.0, sweep)));
                let edge = topo.add_edge(edge);
                oriented.push(OrientedEdge::new(edge, ccw));
            }
            Segment::Circle { .. } => {
                return Err(Refusal::Unsupported("circle sharing a loop".to_owned()));
            }
        }
    }
    Ok(topo.add_wire(Wire::new(oriented, true).map_err(|e| Refusal::kernel("profile", e))?))
}

/// The planar face of one placed profile, on `frame` at offset `h`.
fn sketch(
    topo: &mut Topology,
    placed: &SketchProfile,
    frame: &Frame,
    h: f64,
) -> Result<FaceId, Refusal> {
    let outer = wire(topo, frame, &placed.profile.outer, h)?;
    let holes = placed
        .profile
        .holes
        .iter()
        .map(|l| wire(topo, frame, l, h))
        .collect::<Result<Vec<_>, _>>()?;
    let normal = vec(frame.z);
    let d = normal.dot(point(frame, [0.0, 0.0], h) - Point3::new(0.0, 0.0, 0.0));
    Ok(topo.add_face(Face::new(outer, holes, FaceSurface::Plane { normal, d })))
}

/// The prism of one placed profile.
fn prism(
    topo: &mut Topology,
    placed: &SketchProfile,
    from: f64,
    to: f64,
) -> Result<SolidId, Refusal> {
    let face = sketch(topo, placed, &placed.frame, from)?;
    extrude(topo, face, vec(placed.frame.z), to - from).map_err(|e| Refusal::kernel("extrude", e))
}

/// `frame` turned by `angle` about `axis`.
fn turned(frame: &Frame, axis: &Axis, angle: f64) -> Result<Frame, Refusal> {
    let (sin, cos) = angle.sin_cos();
    // The direction is a unit vector only to rounding, which would shift the
    // frame along the axis by that much of its distance from the origin.
    let k = vec(axis.direction)
        .normalize()
        .map_err(|e| Refusal::kernel("revolve", e))?;
    let turn = |v: Vec3| v * cos + k.cross(v) * sin + k * (k.dot(v) * (1.0 - cos));
    let coordinates = |v: Vec3| [v.x(), v.y(), v.z()];
    let centre = vec(axis.origin);
    Ok(Frame {
        origin: coordinates(centre + turn(vec(frame.origin) - centre)),
        x: coordinates(turn(vec(frame.x))),
        y: coordinates(turn(vec(frame.y))),
        z: coordinates(turn(vec(frame.z))),
    })
}

/// The turn of one placed profile about `axis`.
fn turning(
    topo: &mut Topology,
    placed: &SketchProfile,
    axis: &Axis,
    from: f64,
    to: f64,
) -> Result<SolidId, Refusal> {
    let frame = if from == 0.0 {
        placed.frame
    } else {
        turned(&placed.frame, axis, from)?
    };
    let face = sketch(topo, placed, &frame, 0.0)?;
    let [x, y, z]: P3 = axis.origin;
    revolve(
        topo,
        face,
        Point3::new(x, y, z),
        vec(axis.direction),
        (to - from).min(std::f64::consts::TAU),
    )
    .map_err(|e| Refusal::kernel("revolve", e))
}

/// The tool body of an extrude or revolve feature: its swept profiles,
/// united.
fn tool(
    topo: &mut Topology,
    context: &OperationContext,
    profiles: &[SketchProfile],
    stage: &str,
    (from, to): (f64, f64),
    mut sweep: impl FnMut(&mut Topology, &SketchProfile) -> Result<SolidId, Refusal>,
) -> Result<SolidId, Refusal> {
    if from.is_nan() || to.is_nan() || to <= from {
        return Err(Refusal::adapter(
            stage,
            format!("empty extent {from}..{to}"),
        ));
    }
    let mut tool: Option<SolidId> = None;
    for placed in profiles {
        check(context)?;
        let next = sweep(topo, placed)?;
        tool = Some(match tool {
            None => next,
            Some(so_far) => combine(
                topo,
                context,
                BooleanOp::Fuse,
                so_far,
                next,
                "boolean:fuse-profiles",
            )?,
        });
    }
    tool.ok_or_else(|| Refusal::Unsupported(format!("{stage} with no profile")))
}

/// The body a blend made, when it did all it was asked.
fn blended(result: Result<BlendResult, OperationsError>, stage: &str) -> Result<SolidId, Refusal> {
    let result =
        result.map_err(|e| Refusal::kernel(stage, format!("{}: {e}", blend_failure_code(&e))))?;
    let undone = result.failed.len() + result.skipped.len();
    if result.is_partial || undone > 0 {
        return Err(Refusal::kernel(
            stage,
            format!("{undone} of the selected edges were left as they were"),
        ));
    }
    Ok(result.solid)
}

/// Round the selected edges of `body`.
fn fillet(
    topo: &mut Topology,
    context: &OperationContext,
    body: SolidId,
    radius: f64,
    selectors: &[EdgeSelector],
) -> Result<SolidId, Refusal> {
    let Selection { edges, mitred } = select(topo, body, selectors)?;
    // Remus carries a fillet on past turns the history calls corners.
    let run = expand_g1_chain(topo, body, &edges, Tolerance::new())
        .map_err(|e| Refusal::kernel("fillet", e))?;
    if run.len() > edges.len() {
        return Err(Refusal::adapter(
            "fillet",
            format!(
                "the fillet would run on over {} edges past a turn that ends it",
                run.len() - edges.len()
            ),
        ));
    }
    // Remus's usual fillet rounds a corner between two runs like a ball even
    // beside an edge that stays sharp, where the history has them run on
    // until they meet. That is another fillet, which Remus builds for some
    // corners only.
    let result = if mitred {
        fillet_mitered(topo, body, &edges, radius)
    } else {
        fillet_cascade_with_context(topo, body, &edges, radius, context)
            .map(|governed| governed.result)
    };
    blended(result, "fillet")
}

/// Remus leaves this out of its build for browsers.
#[cfg(target_arch = "wasm32")]
fn fillet_mitered(
    _: &mut Topology,
    _: SolidId,
    _: &[remus_topology::edge::EdgeId],
    _: f64,
) -> Result<BlendResult, OperationsError> {
    Err(OperationsError::Unsupported {
        operation: "fillet",
        reason: "mitred corners are not in the WebAssembly build".into(),
    })
}

/// Bevel the selected edges of `body`.
fn chamfer(
    topo: &mut Topology,
    body: SolidId,
    distance: f64,
    selectors: &[EdgeSelector],
) -> Result<SolidId, Refusal> {
    let Selection { edges, .. } = select(topo, body, selectors)?;
    blended(
        chamfer_v2(topo, body, &edges, distance, distance),
        "chamfer",
    )
}

/// What every operation runs under: exact results only, and `cancel`, by
/// which another thread can stop it.
fn exactly(cancel: Option<&CancellationToken>) -> OperationContext {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    match cancel {
        Some(token) => context.with_cancellation(token.clone()),
        None => context,
    }
}

/// Stop here when the work was given up.
pub(crate) fn check(context: &OperationContext) -> Result<(), Refusal> {
    context.check_cancelled().map_err(|_| Refusal::Cancelled)
}

/// The exact boolean of two bodies.
pub(crate) fn combine(
    topo: &mut Topology,
    context: &OperationContext,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    stage: &str,
) -> Result<SolidId, Refusal> {
    check(context)?;
    // Remus looks for proof that two bodies do not meet only when nothing
    // can stop it, and without that proof it may refuse.
    let result = if op == BooleanOp::Intersect {
        boolean_with_context(topo, op, a, b, &exactly(None))
    } else {
        boolean_with_context(topo, op, a, b, context)
    };
    result
        .map(|outcome| outcome.solid)
        .map_err(|e| Refusal::kernel(stage, e))
}

/// The body so far.
#[derive(Clone, Copy)]
pub(crate) enum State {
    /// No feature has made material yet.
    Nothing,
    /// The material is gone; `stage` emptied it.
    Empty(&'static str),
    /// A body.
    Body(SolidId),
}

/// Combine `body` with `tool` at `stage`, noting an empty result.
fn step(
    topo: &mut Topology,
    context: &OperationContext,
    op: BooleanOp,
    body: SolidId,
    tool: SolidId,
    stage: &'static str,
) -> Result<State, Refusal> {
    let result = combine(topo, context, op, body, tool, stage)?;
    Ok(emptied(topo, result, stage))
}

/// `body` as the body so far, noting when `stage` emptied it.
pub(crate) fn emptied(topo: &Topology, body: SolidId, stage: &'static str) -> State {
    if topo.is_empty_solid(body) {
        State::Empty(stage)
    } else {
        State::Body(body)
    }
}

/// Combine the body so far with a feature's `tool`.
fn combined(
    topo: &mut Topology,
    context: &OperationContext,
    state: State,
    operation: Operation,
    tool: SolidId,
) -> Result<State, Refusal> {
    match (state, operation) {
        (State::Nothing, Operation::Cut | Operation::Intersect) => Err(Refusal::Unsupported(
            "cut or intersect before any body".to_owned(),
        )),
        (State::Nothing | State::Empty(_), Operation::New | Operation::Join) => {
            Ok(State::Body(tool))
        }
        (State::Empty(stage), Operation::Cut | Operation::Intersect) => Ok(State::Empty(stage)),
        (State::Body(b), Operation::New) => {
            step(topo, context, BooleanOp::Fuse, b, tool, "boolean:fuse-new")
        }
        (State::Body(b), Operation::Join) => {
            step(topo, context, BooleanOp::Fuse, b, tool, "boolean:fuse")
        }
        (State::Body(b), Operation::Cut) => {
            step(topo, context, BooleanOp::Cut, b, tool, "boolean:cut")
        }
        (State::Body(b), Operation::Intersect) => step(
            topo,
            context,
            BooleanOp::Intersect,
            b,
            tool,
            "boolean:intersect",
        ),
    }
}

/// Carry out one action of a feature on the body so far.
pub(crate) fn carry_out(
    topo: &mut Topology,
    context: &OperationContext,
    state: State,
    action: &Action,
) -> Result<State, Refusal> {
    check(context)?;
    match action {
        Action::Combine { operation, tool } => combined(topo, context, state, *operation, *tool),
        Action::Blend { blend, edges } => {
            let body = body_to_change(&state, blend.kind())?;
            Ok(State::Body(match *blend {
                Blend::Fillet(radius) => fillet(topo, context, body, radius, edges)?,
                Blend::Chamfer(distance) => chamfer(topo, body, distance, edges)?,
            }))
        }
    }
}

/// The action of a feature that makes a shape of its own or blends edges;
/// `None` for one that copies others or works on faces.
fn action(
    topo: &mut Topology,
    context: &OperationContext,
    feature: &Feature,
) -> Result<Option<Action>, Refusal> {
    Ok(Some(match feature {
        Feature::Extrude {
            profiles,
            operation,
            from,
            to,
            ..
        } => Action::Combine {
            operation: *operation,
            tool: tool(
                topo,
                context,
                profiles,
                feature.kind(),
                (*from, *to),
                |topo, placed| prism(topo, placed, *from, *to),
            )?,
        },
        Feature::Revolve {
            profiles,
            operation,
            axis,
            from,
            to,
            ..
        } => {
            if to - from > std::f64::consts::TAU + TURN_TOLERANCE {
                return Err(Refusal::adapter(
                    "revolve",
                    format!("angles {from}..{to} span more than a full turn"),
                ));
            }
            Action::Combine {
                operation: *operation,
                tool: tool(
                    topo,
                    context,
                    profiles,
                    feature.kind(),
                    (*from, *to),
                    |topo, placed| turning(topo, placed, axis, *from, *to),
                )?,
            }
        }
        Feature::Fillet { radius, edges, .. } => Action::Blend {
            blend: Blend::Fillet(*radius),
            edges: edges.clone(),
        },
        Feature::Chamfer {
            distance, edges, ..
        } => Action::Blend {
            blend: Blend::Chamfer(*distance),
            edges: edges.clone(),
        },
        Feature::LinearPattern { .. }
        | Feature::CircularPattern { .. }
        | Feature::Mirror { .. }
        | Feature::Shell { .. }
        | Feature::MoveFaces { .. }
        | Feature::DeleteFaces { .. }
        | Feature::ResizeHole { .. }
        | Feature::ResizeFillet { .. }
        | Feature::ResizeChamfer { .. } => return Ok(None),
    }))
}

/// Change the body so far by the faces that a shell or an edit names; `None`
/// for any other feature.
fn changed(
    topo: &mut Topology,
    context: &OperationContext,
    state: State,
    feature: &Feature,
) -> Result<Option<State>, Refusal> {
    let (Feature::Shell { open: faces, .. }
    | Feature::MoveFaces { faces, .. }
    | Feature::DeleteFaces { faces, .. }
    | Feature::ResizeHole { faces, .. }
    | Feature::ResizeFillet { faces, .. }
    | Feature::ResizeChamfer { faces, .. }) = feature
    else {
        return Ok(None);
    };
    let body = body_to_change(&state, feature.kind())?;
    let named = select_faces(topo, body, faces)?;
    let result = match feature {
        Feature::Shell { thickness, .. } => edit::shell(topo, body, *thickness, &named)?,
        _ if named.is_empty() => return Err(Refusal::adapter("select", "no faces are selected")),
        Feature::MoveFaces { by, .. } => edit::move_faces(topo, context, body, &named, *by)?,
        Feature::DeleteFaces { .. } => edit::delete_faces(topo, body, &named)?,
        Feature::ResizeHole { radius, .. } => {
            edit::resize_holes(topo, context, body, &named, *radius)?
        }
        Feature::ResizeFillet { radius, .. } => {
            edit::resize_blends(topo, context, body, &named, Blend::Fillet(*radius))?
        }
        Feature::ResizeChamfer { distance, .. } => {
            edit::resize_blends(topo, context, body, &named, Blend::Chamfer(*distance))?
        }
        _ => return Ok(None),
    };
    Ok(Some(emptied(topo, result, feature.kind())))
}

/// The body that a feature changes.
fn body_to_change(state: &State, kind: &str) -> Result<SolidId, Refusal> {
    match state {
        State::Body(body) => Ok(*body),
        State::Nothing => Err(Refusal::Unsupported(format!("{kind} before any body"))),
        State::Empty(_) => Err(Refusal::adapter(
            "select",
            "the body is empty: it has no edges or faces",
        )),
    }
}

/// Carry out `features` on the body so far, which is `None` before the first
/// one. `cancel` stops the work from another thread.
///
/// # Errors
///
/// A [`Refusal`] naming the stage that stopped.
pub(crate) fn carry_on(
    topo: &mut Topology,
    body: Option<SolidId>,
    features: &[Feature],
    cancel: Option<&CancellationToken>,
) -> Result<SolidId, Refusal> {
    let context = exactly(cancel);
    let mut state = body.map_or(State::Nothing, State::Body);
    let mut done = Features::default();
    for feature in features {
        check(&context)?;
        if let Some(next) = changed(topo, &context, state, feature)? {
            state = next;
            done.add_uncopyable(feature);
        } else if let Some(action) = action(topo, &context, feature)? {
            state = carry_out(topo, &context, state, &action)?;
            done.add(feature, vec![action]);
        } else {
            state = done.copy(topo, &context, state, feature)?;
        }
    }
    check(&context)?;
    match state {
        State::Body(body) => Ok(body),
        State::Empty(stage) => Err(Refusal::kernel(stage, EMPTY_RESULT)),
        State::Nothing => Err(Refusal::Unsupported("history with no features".to_owned())),
    }
}

/// The `solids` of a part as one body.
pub(crate) fn unite(
    topo: &mut Topology,
    solids: &[SolidId],
    cancel: &CancellationToken,
) -> Result<SolidId, Refusal> {
    let context = exactly(Some(cancel));
    let mut whole: Option<SolidId> = None;
    for &solid in solids {
        whole = Some(match whole {
            None => solid,
            Some(so_far) => combine(
                topo,
                &context,
                BooleanOp::Fuse,
                so_far,
                solid,
                "boolean:fuse-pieces",
            )?,
        });
    }
    whole.ok_or_else(|| Refusal::adapter("select", "the part has no solids"))
}

/// Replay `history` into `topo`, returning the final body.
///
/// A boolean that leaves no material (an intersection of disjoint bodies,
/// a cut of everything) empties the body; a later `new` or `join` starts it
/// again from its tool. A history that ends empty is refused at the stage
/// that emptied it: `lupabench/1` has no empty body.
///
/// # Errors
///
/// A [`Refusal`] naming the stage that stopped.
pub fn replay(topo: &mut Topology, history: &History) -> Result<SolidId, Refusal> {
    carry_on(topo, None, &history.features, None)
}
