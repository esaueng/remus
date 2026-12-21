//! The `lupabench/1` wire format.
//!
//! Written from its specification (`docs/protocol.md` in the lupabench
//! repository). Remus cannot depend on
//! lupabench (a separate, private repository), so the adapter keeps its own
//! copy of the types it reads and writes; unknown fields are ignored, so a
//! newer harness that only adds fields still works.

use std::collections::BTreeMap;
use std::path::PathBuf;

use serde::{Deserialize, Serialize};

/// The protocol tag on every request and response.
pub const PROTOCOL: &str = "lupabench/1";
/// The history format this adapter replays.
pub const HISTORY_FORMAT: &str = "lupabench.history/1";

/// A 2D point in a sketch frame, millimetres.
pub type P2 = [f64; 2];
/// A 3D point or direction, millimetres.
pub type P3 = [f64; 3];

/// A request envelope.
#[derive(Debug, Clone, Deserialize)]
pub struct Envelope {
    /// [`PROTOCOL`].
    pub protocol: String,
    /// The request.
    #[serde(flatten)]
    pub request: Request,
}

/// Measurement options.
#[derive(Debug, Clone, Copy, Deserialize)]
pub struct Options {
    /// Mesh chordal deflection, millimetres.
    pub deflection: f64,
    /// Whether to return a mesh.
    pub mesh: bool,
}

/// A request.
#[derive(Debug, Clone, Deserialize)]
#[serde(tag = "op", rename_all = "snake_case")]
pub enum Request {
    /// Identify the adapter.
    Hello,
    /// Replay a history and measure the result.
    Replay {
        /// Case id.
        id: String,
        /// The history.
        history: History,
        /// Options.
        options: Options,
    },
    /// Read STEP files as one body and measure it.
    Reference {
        /// Case id.
        id: String,
        /// The files.
        files: Vec<PathBuf>,
        /// Options.
        options: Options,
    },
}

/// A sketch frame: model point = origin + x·u + y·v + z·h.
#[derive(Debug, Clone, Copy, Deserialize)]
pub struct Frame {
    /// Origin.
    pub origin: P3,
    /// Sketch `x`.
    pub x: P3,
    /// Sketch `y`.
    pub y: P3,
    /// Normal (`x × y`).
    pub z: P3,
}

/// One loop segment.
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum Segment {
    /// A line.
    Line {
        /// Start.
        start: P2,
        /// End.
        end: P2,
    },
    /// An arc of less than a full turn.
    Arc {
        /// Start.
        start: P2,
        /// End.
        end: P2,
        /// Centre.
        center: P2,
        /// Radius.
        radius: f64,
        /// Counter-clockwise about the frame normal.
        ccw: bool,
    },
    /// A full circle, alone in its loop.
    Circle {
        /// Centre.
        center: P2,
        /// Radius.
        radius: f64,
        /// Counter-clockwise about the frame normal.
        ccw: bool,
    },
}

/// A closed loop; each segment starts where the previous one ends.
#[derive(Debug, Clone, Deserialize)]
pub struct Loop {
    /// The segments in travel order.
    pub segments: Vec<Segment>,
}

/// A region: the outer loop counter-clockwise, holes clockwise.
#[derive(Debug, Clone, Deserialize)]
pub struct Profile {
    /// Outer loop.
    pub outer: Loop,
    /// Holes.
    #[serde(default)]
    pub holes: Vec<Loop>,
}

/// A profile placed on its sketch plane.
#[derive(Debug, Clone, Deserialize)]
pub struct SketchProfile {
    /// The frame.
    pub frame: Frame,
    /// The region.
    pub profile: Profile,
}

/// How a feature combines with the body so far.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Operation {
    /// New body (unioned with the body so far).
    New,
    /// Union.
    Join,
    /// Subtraction.
    Cut,
    /// Intersection.
    Intersect,
}

/// A history feature.
#[derive(Debug, Clone, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum Feature {
    /// Profiles swept along their frame normal from `from` to `to`.
    Extrude {
        /// Source name.
        #[serde(default)]
        name: String,
        /// The profiles.
        profiles: Vec<SketchProfile>,
        /// The combination.
        operation: Operation,
        /// Start offset.
        from: f64,
        /// End offset.
        to: f64,
    },
}

/// A replay history.
#[derive(Debug, Clone, Deserialize)]
pub struct History {
    /// [`HISTORY_FORMAT`].
    pub format: String,
    /// The features.
    pub features: Vec<Feature>,
}

/// An axis-aligned box.
#[derive(Debug, Clone, Copy, Serialize)]
pub struct Aabb {
    /// Low corner.
    pub min: P3,
    /// High corner.
    pub max: P3,
}

/// A triangle mesh.
#[derive(Debug, Clone, Default, Serialize)]
pub struct Mesh {
    /// `x, y, z` per vertex.
    pub positions: Vec<f64>,
    /// Three indices per triangle, wound outward.
    pub indices: Vec<u32>,
}

/// A measured body.
#[derive(Debug, Clone, Serialize)]
pub struct Body {
    /// Volume, mm³.
    pub volume: f64,
    /// Area, mm².
    pub area: f64,
    /// Box.
    pub bbox: Aabb,
    /// Faces.
    pub faces: usize,
    /// Edges.
    pub edges: usize,
    /// Vertices.
    pub vertices: usize,
    /// Faces by surface kind.
    pub face_kinds: BTreeMap<String, usize>,
    /// The kernel's validity verdict.
    pub valid: bool,
    /// The first validity failure.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub invalid_reason: Option<String>,
    /// Boundary mesh.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mesh: Option<Mesh>,
    /// Kernel time, ms.
    pub ms: f64,
}

/// A response.
#[derive(Debug, Clone, Serialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum Response {
    /// Identification.
    Hello {
        /// Kernel name.
        kernel: String,
        /// Kernel version.
        version: String,
        /// Feature kinds replayed.
        capabilities: Vec<String>,
    },
    /// Success.
    Ok {
        /// The body.
        body: Box<Body>,
    },
    /// A typed kernel refusal.
    Refused {
        /// Where.
        stage: String,
        /// The kernel's message.
        reason: String,
    },
    /// Something this adapter does not replay.
    Unsupported {
        /// What.
        feature: String,
        /// Detail.
        reason: String,
    },
    /// A malformed request.
    Error {
        /// Detail.
        reason: String,
    },
}

impl Response {
    /// The response line, tagged with [`PROTOCOL`].
    ///
    /// # Errors
    ///
    /// When serialization fails (a non-finite number in a body).
    pub fn to_line(&self) -> Result<String, serde_json::Error> {
        let mut value = serde_json::to_value(self)?;
        if let Some(map) = value.as_object_mut() {
            map.insert("protocol".to_owned(), serde_json::Value::from(PROTOCOL));
        }
        serde_json::to_string(&value)
    }
}
