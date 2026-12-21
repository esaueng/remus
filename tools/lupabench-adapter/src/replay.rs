//! Replay a `lupabench.history/1` history in Remus.
//!
//! Each extrude feature places its profiles on their sketch planes at the
//! start offset, extrudes each along the plane normal, fuses them, and
//! combines the result with the body so far: `new` and `join` fuse, `cut`
//! subtracts, `intersect` intersects. A history's separate new bodies are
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

use remus_math::curves::Circle3D;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::extrude::extrude;
use remus_topology::Topology;
use remus_topology::builder::make_circle_edge_with_ref;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use crate::protocol::{
    Feature, Frame, History, Loop, Operation, P2, Response, Segment, SketchProfile,
};

/// Vertex and edge tolerance of the sketch, millimetres.
pub const SKETCH_TOLERANCE: f64 = 1e-7;

/// The reason given when a body ends with no material.
pub const EMPTY_RESULT: &str =
    "the result is empty: no material is left, and lupabench/1 has no empty body";

/// Why a replay stopped.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Refusal {
    /// Remus refused an operation.
    Refused {
        /// Where: `profile`, `extrude`, `boolean:fuse-profiles` (the
        /// profiles of one feature), `boolean:fuse-new` (a new body with
        /// the body so far), `boolean:fuse`, `boolean:cut`,
        /// `boolean:intersect`.
        stage: String,
        /// The kernel's message.
        reason: String,
    },
    /// The history needs something this adapter does not replay.
    Unsupported(String),
}

impl Refusal {
    fn at(stage: &str, error: impl std::fmt::Display) -> Self {
        Self::Refused {
            stage: stage.to_owned(),
            reason: error.to_string(),
        }
    }

    /// As a protocol response.
    #[must_use]
    pub fn into_response(self) -> Response {
        match self {
            Self::Refused { stage, reason } => Response::Refused { stage, reason },
            Self::Unsupported(feature) => Response::Unsupported {
                feature,
                reason: String::new(),
            },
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

const fn vec(v: [f64; 3]) -> Vec3 {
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
        Err(Refusal::at("profile", "a segment of no finite length"))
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
        .map_err(|e| Refusal::at("profile", e))?;
        return Ok(topo.add_wire(
            Wire::new(vec![OrientedEdge::new(edge, *ccw)], true)
                .map_err(|e| Refusal::at("profile", e))?,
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
            return Err(Refusal::at(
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
        return Err(Refusal::at("profile", "loop has fewer than two segments"));
    }
    // What is left still closes: each kept segment ends where the next
    // kept one starts, and no kept segment ends where it starts.
    let n = segments.len();
    for i in 0..n {
        let (end, next) = (segment_end(segments[i]), start(segments[(i + 1) % n]));
        if distance(end, next) > SKETCH_TOLERANCE {
            return Err(Refusal::at(
                "profile",
                format!(
                    "segments dropped as degenerate leave a gap of {} between {end:?} and {next:?}",
                    distance(end, next)
                ),
            ));
        }
        if distance(start(segments[i]), end) <= SKETCH_TOLERANCE {
            return Err(Refusal::at(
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
                    return Err(Refusal::at("profile", "arc of no sweep"));
                }
                // The circle through the edge's first vertex: the history
                // keeps its arcs' ends on their circles to rounding, and the
                // other end must lie on it within the sketch tolerance.
                let radius = distance(from, center);
                if radius.is_nan() || radius <= 0.0 || (radius / declared - 1.0).abs() > 1e-6 {
                    return Err(Refusal::at("profile", "arc radius does not match its ends"));
                }
                let off = (distance(to, center) - radius).abs();
                if off.is_nan() || off > SKETCH_TOLERANCE {
                    return Err(Refusal::at(
                        "profile",
                        format!("arc ends {off} off the circle through its start"),
                    ));
                }
                let (s, c) = a0.sin_cos();
                let u = vec(frame.x) * c + vec(frame.y) * s;
                let v = vec(frame.z).cross(u);
                let circle =
                    Circle3D::with_axes(point(frame, center, h), vec(frame.z), radius, u, v)
                        .map_err(|e| Refusal::at("profile", e))?;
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
    Ok(topo.add_wire(Wire::new(oriented, true).map_err(|e| Refusal::at("profile", e))?))
}

/// The prism of one placed profile.
fn prism(
    topo: &mut Topology,
    placed: &SketchProfile,
    from: f64,
    to: f64,
) -> Result<SolidId, Refusal> {
    let frame = &placed.frame;
    let outer = wire(topo, frame, &placed.profile.outer, from)?;
    let holes = placed
        .profile
        .holes
        .iter()
        .map(|l| wire(topo, frame, l, from))
        .collect::<Result<Vec<_>, _>>()?;
    let normal = vec(frame.z);
    let d = normal.dot(point(frame, [0.0, 0.0], from) - Point3::new(0.0, 0.0, 0.0));
    let face = topo.add_face(Face::new(outer, holes, FaceSurface::Plane { normal, d }));
    extrude(topo, face, normal, to - from).map_err(|e| Refusal::at("extrude", e))
}

fn combine(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    stage: &str,
) -> Result<SolidId, Refusal> {
    boolean(topo, op, a, b).map_err(|e| Refusal::at(stage, e))
}

/// The body so far.
enum State {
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
    op: BooleanOp,
    body: SolidId,
    tool: SolidId,
    stage: &'static str,
) -> Result<State, Refusal> {
    let result = combine(topo, op, body, tool, stage)?;
    Ok(if topo.is_empty_solid(result) {
        State::Empty(stage)
    } else {
        State::Body(result)
    })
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
    let mut state = State::Nothing;
    for feature in &history.features {
        let Feature::Extrude {
            profiles,
            operation,
            from,
            to,
            ..
        } = feature;
        if from.is_nan() || to.is_nan() || to <= from {
            return Err(Refusal::at("extrude", format!("empty extent {from}..{to}")));
        }
        let mut tool: Option<SolidId> = None;
        for placed in profiles {
            let next = prism(topo, placed, *from, *to)?;
            tool = Some(match tool {
                None => next,
                Some(so_far) => {
                    combine(topo, BooleanOp::Fuse, so_far, next, "boolean:fuse-profiles")?
                }
            });
        }
        let Some(tool) = tool else {
            return Err(Refusal::Unsupported("extrude with no profile".to_owned()));
        };
        state = match (state, operation) {
            (State::Nothing, Operation::Cut | Operation::Intersect) => {
                return Err(Refusal::Unsupported(
                    "cut or intersect before any body".to_owned(),
                ));
            }
            (State::Nothing | State::Empty(_), Operation::New | Operation::Join) => {
                State::Body(tool)
            }
            (State::Empty(stage), Operation::Cut | Operation::Intersect) => State::Empty(stage),
            (State::Body(b), Operation::New) => {
                step(topo, BooleanOp::Fuse, b, tool, "boolean:fuse-new")?
            }
            (State::Body(b), Operation::Join) => {
                step(topo, BooleanOp::Fuse, b, tool, "boolean:fuse")?
            }
            (State::Body(b), Operation::Cut) => step(topo, BooleanOp::Cut, b, tool, "boolean:cut")?,
            (State::Body(b), Operation::Intersect) => {
                step(topo, BooleanOp::Intersect, b, tool, "boolean:intersect")?
            }
        };
    }
    match state {
        State::Body(body) => Ok(body),
        State::Empty(stage) => Err(Refusal::at(stage, EMPTY_RESULT)),
        State::Nothing => Err(Refusal::Unsupported("history with no features".to_owned())),
    }
}
