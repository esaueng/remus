//! Replay a `lupabench.history/1` history in Remus.
//!
//! Each extrude feature places its profiles on their sketch planes at the
//! start offset, extrudes each along the plane normal, fuses them, and
//! combines the result with the body so far: `new` and `join` fuse, `cut`
//! subtracts, `intersect` intersects. A history's separate new bodies are
//! fused into one body (DeepCAD's own reconstruction does the same); the
//! reference box is the same either way. Every boolean is exact-only: a
//! result Remus cannot build exactly is a refusal, not a mesh.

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
    // Drop segments shorter than the tolerance; their neighbours share the
    // vertex.
    let segments: Vec<&Segment> = l
        .segments
        .iter()
        .filter(|s| match **s {
            Segment::Line { start, end } | Segment::Arc { start, end, .. } => {
                (end[0] - start[0]).hypot(end[1] - start[1]) > SKETCH_TOLERANCE
            }
            Segment::Circle { .. } => true,
        })
        .collect();
    if segments.iter().any(|s| matches!(s, Segment::Circle { .. })) {
        return Err(Refusal::Unsupported("circle sharing a loop".to_owned()));
    }
    if segments.len() < 2 {
        return Err(Refusal::at("profile", "loop has fewer than two segments"));
    }
    let vertices: Vec<_> = segments
        .iter()
        .map(|s| topo.add_vertex(Vertex::new(point(frame, start(s), h), SKETCH_TOLERANCE)))
        .collect();
    let n = segments.len();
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
                let a1 = (to[1] - center[1]).atan2(to[0] - center[0]);
                let sweep = (a1 - a0).rem_euclid(std::f64::consts::TAU);
                if sweep <= 0.0 {
                    return Err(Refusal::at("profile", "arc of no sweep"));
                }
                // The circle through the edge's first vertex: the history
                // keeps its arcs' ends on their circles to rounding.
                let radius = (from[0] - center[0]).hypot(from[1] - center[1]);
                if radius.is_nan() || radius <= 0.0 || (radius / declared - 1.0).abs() > 1e-6 {
                    return Err(Refusal::at("profile", "arc radius does not match its ends"));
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

/// Replay `history` into `topo`, returning the final body.
///
/// # Errors
///
/// A [`Refusal`] naming the stage that stopped.
pub fn replay(topo: &mut Topology, history: &History) -> Result<SolidId, Refusal> {
    let mut body: Option<SolidId> = None;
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
        body = Some(match (body, operation) {
            (None, Operation::New | Operation::Join) => tool,
            (None, Operation::Cut | Operation::Intersect) => {
                return Err(Refusal::Unsupported(
                    "cut or intersect before any body".to_owned(),
                ));
            }
            (Some(b), Operation::New) => {
                combine(topo, BooleanOp::Fuse, b, tool, "boolean:fuse-new")?
            }
            (Some(b), Operation::Join) => combine(topo, BooleanOp::Fuse, b, tool, "boolean:fuse")?,
            (Some(b), Operation::Cut) => combine(topo, BooleanOp::Cut, b, tool, "boolean:cut")?,
            (Some(b), Operation::Intersect) => {
                combine(topo, BooleanOp::Intersect, b, tool, "boolean:intersect")?
            }
        });
    }
    body.ok_or_else(|| Refusal::Unsupported("history with no features".to_owned()))
}
