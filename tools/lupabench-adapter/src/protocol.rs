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
/// The history format of extrusions alone.
pub const HISTORY_FORMAT: &str = "lupabench.history/1";
/// The history format that adds revolve, fillet and chamfer.
pub const HISTORY_FORMAT_2: &str = "lupabench.history/2";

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

/// An axis in model space.
#[derive(Debug, Clone, Copy, Deserialize)]
pub struct Axis {
    /// A point on it.
    pub origin: P3,
    /// Its direction (unit); positive angles are right-handed about it.
    pub direction: P3,
}

/// How a blend names sharp edges of the body before it (see
/// [`crate::select`]).
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum EdgeSelector {
    /// Every sharp edge.
    All,
    /// The one edge that passes through a point.
    Through {
        /// The point.
        point: P3,
    },
    /// The one edge whose centre is nearest to a point.
    Nearest {
        /// The point.
        point: P3,
    },
    /// The straight edges parallel to a direction, either way.
    Parallel {
        /// The direction (unit).
        direction: P3,
    },
    /// The edges whose centre lies farthest along a direction.
    Extreme {
        /// The direction (unit).
        direction: P3,
    },
    /// The edges of the faces whose centre lies farthest along a direction.
    Face {
        /// The direction (unit).
        direction: P3,
    },
}

/// A history feature. All but [`Feature::Extrude`] need
/// [`HISTORY_FORMAT_2`].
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
    /// Profiles turned about an axis in their plane from angle `from` to
    /// angle `to`, radians; angle 0 is the sketch plane.
    Revolve {
        /// Source name.
        #[serde(default)]
        name: String,
        /// The profiles.
        profiles: Vec<SketchProfile>,
        /// The combination.
        operation: Operation,
        /// The axis.
        axis: Axis,
        /// Start angle.
        from: f64,
        /// End angle.
        to: f64,
    },
    /// A ball of `radius` rolled along edges of the body so far.
    Fillet {
        /// Source name.
        #[serde(default)]
        name: String,
        /// The radius.
        radius: f64,
        /// The edges.
        edges: Vec<EdgeSelector>,
    },
    /// Edges of the body so far cut back by `distance` on both faces.
    Chamfer {
        /// Source name.
        #[serde(default)]
        name: String,
        /// The distance on each face, measured across the edge.
        distance: f64,
        /// The edges.
        edges: Vec<EdgeSelector>,
    },
}

impl Feature {
    /// The feature's `type`.
    #[must_use]
    pub const fn kind(&self) -> &'static str {
        match self {
            Self::Extrude { .. } => "extrude",
            Self::Revolve { .. } => "revolve",
            Self::Fillet { .. } => "fillet",
            Self::Chamfer { .. } => "chamfer",
        }
    }
}

/// The feature types a history of `format` may hold, or `None` for a format
/// this adapter does not replay.
#[must_use]
pub fn feature_types(format: &str) -> Option<&'static [&'static str]> {
    match format {
        HISTORY_FORMAT => Some(&["extrude"]),
        HISTORY_FORMAT_2 => Some(&["extrude", "revolve", "fillet", "chamfer"]),
        _ => None,
    }
}

/// A replay history.
#[derive(Debug, Clone, Deserialize)]
pub struct History {
    /// [`HISTORY_FORMAT`] or [`HISTORY_FORMAT_2`].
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

impl Body {
    /// The first number in the body that is not finite, by field name.
    /// `lupabench/1` requires every number to be finite; JSON has no
    /// infinity or NaN, and `serde_json` would write them as `null`.
    #[must_use]
    pub fn first_non_finite(&self) -> Option<&'static str> {
        let finite = |values: &[f64]| values.iter().all(|v| v.is_finite());
        if !self.volume.is_finite() {
            Some("volume")
        } else if !self.area.is_finite() {
            Some("area")
        } else if !finite(&self.bbox.min) || !finite(&self.bbox.max) {
            Some("bbox")
        } else if !self.mesh.as_ref().is_none_or(|m| finite(&m.positions)) {
            Some("mesh")
        } else if !self.ms.is_finite() {
            Some("ms")
        } else {
            None
        }
    }
}

impl Response {
    /// The response line, tagged with [`PROTOCOL`].
    ///
    /// # Errors
    ///
    /// When a body holds a number that is not finite (never written, since
    /// it would read as `null`), or serialization fails.
    pub fn to_line(&self) -> Result<String, String> {
        if let Self::Ok { body } = self
            && let Some(field) = body.first_non_finite()
        {
            return Err(format!("the body's {field} is not finite"));
        }
        let mut value = serde_json::to_value(self).map_err(|e| e.to_string())?;
        if let Some(map) = value.as_object_mut() {
            map.insert("protocol".to_owned(), serde_json::Value::from(PROTOCOL));
        }
        serde_json::to_string(&value).map_err(|e| e.to_string())
    }
}
