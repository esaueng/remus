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
/// The history format that adds copies, shells and edits by faces.
pub const HISTORY_FORMAT_3: &str = "lupabench.history/3";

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
    /// Begin a job (see [`crate::job`]) with this part.
    Open {
        /// Case id.
        id: String,
        /// Where the part comes from.
        #[serde(flatten)]
        source: Source,
    },
    /// Carry out features on the part of the job.
    Edit {
        /// The features.
        history: History,
    },
    /// Measure the part of the job.
    Measure {
        /// Options.
        options: Options,
    },
    /// Write the part of the job to a STEP file.
    Export {
        /// The file.
        file: PathBuf,
    },
    /// Give up the request that is being worked on. It has no answer.
    Cancel,
}

/// Every `op` of a request.
pub const OPERATIONS: [&str; 8] = [
    "hello",
    "replay",
    "reference",
    "open",
    "edit",
    "measure",
    "export",
    "cancel",
];

/// Where the part of a job comes from: a history or files, never both.
#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Source {
    /// It is built.
    History(History),
    /// It is read, as for [`Request::Reference`].
    Files(Vec<PathBuf>),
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

/// How a shell or an edit names faces of the body before it (see
/// [`crate::select`]).
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum FaceSelector {
    /// The one face that passes through a point.
    Through {
        /// The point.
        point: P3,
    },
    /// The faces whose centre lies farthest along a direction.
    Extreme {
        /// The direction (unit).
        direction: P3,
    },
}

/// What a pattern or a mirror copies.
#[derive(Debug, Clone, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum Copied {
    /// Earlier features, carried out again.
    Features {
        /// Their names.
        names: Vec<String>,
    },
    /// The body so far.
    Body,
}

/// One direction of a linear pattern.
#[derive(Debug, Clone, Copy, Deserialize)]
pub struct Along {
    /// From one copy to the next.
    pub step: P3,
    /// How many there are, the original included.
    pub count: u32,
}

/// A plane in model space.
#[derive(Debug, Clone, Copy, Deserialize)]
pub struct Plane {
    /// A point on it.
    pub origin: P3,
    /// Its normal (unit).
    pub normal: P3,
}

/// A history feature. [`Feature::Revolve`], [`Feature::Fillet`] and
/// [`Feature::Chamfer`] need [`HISTORY_FORMAT_2`], and all after them
/// [`HISTORY_FORMAT_3`].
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
    /// Copies in one or two rows.
    LinearPattern {
        /// Source name.
        #[serde(default)]
        name: String,
        /// What is copied.
        of: Copied,
        /// The rows; the first runs fastest.
        along: Vec<Along>,
    },
    /// Copies around an axis.
    CircularPattern {
        /// Source name.
        #[serde(default)]
        name: String,
        /// What is copied.
        of: Copied,
        /// The axis.
        axis: Axis,
        /// From one copy to the next, radians.
        angle: f64,
        /// How many there are, the original included.
        count: u32,
    },
    /// One copy, reflected.
    Mirror {
        /// Source name.
        #[serde(default)]
        name: String,
        /// What is copied.
        of: Copied,
        /// The plane of the reflection.
        plane: Plane,
    },
    /// The body so far hollowed to a wall inside its faces.
    Shell {
        /// Source name.
        #[serde(default)]
        name: String,
        /// The thickness of the wall.
        thickness: f64,
        /// The faces that get no wall.
        open: Vec<FaceSelector>,
    },
    /// Faces of the body so far moved with their surfaces.
    MoveFaces {
        /// Source name.
        #[serde(default)]
        name: String,
        /// The faces.
        faces: Vec<FaceSelector>,
        /// How far they go.
        by: P3,
    },
    /// Faces of the body so far taken away, the gap closed by those around
    /// it.
    DeleteFaces {
        /// Source name.
        #[serde(default)]
        name: String,
        /// The faces.
        faces: Vec<FaceSelector>,
    },
    /// Holes or bosses of the body so far made wider or narrower.
    ResizeHole {
        /// Source name.
        #[serde(default)]
        name: String,
        /// Their walls.
        faces: Vec<FaceSelector>,
        /// The new radius.
        radius: f64,
    },
    /// Rounds of the body so far with another radius.
    ResizeFillet {
        /// Source name.
        #[serde(default)]
        name: String,
        /// The rounds.
        faces: Vec<FaceSelector>,
        /// The new radius.
        radius: f64,
    },
    /// Chamfers of the body so far with another distance.
    ResizeChamfer {
        /// Source name.
        #[serde(default)]
        name: String,
        /// The chamfers.
        faces: Vec<FaceSelector>,
        /// The new distance.
        distance: f64,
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
            Self::LinearPattern { .. } => "linear_pattern",
            Self::CircularPattern { .. } => "circular_pattern",
            Self::Mirror { .. } => "mirror",
            Self::Shell { .. } => "shell",
            Self::MoveFaces { .. } => "move_faces",
            Self::DeleteFaces { .. } => "delete_faces",
            Self::ResizeHole { .. } => "resize_hole",
            Self::ResizeFillet { .. } => "resize_fillet",
            Self::ResizeChamfer { .. } => "resize_chamfer",
        }
    }

    /// The feature's name, by which a later pattern or mirror finds it.
    #[must_use]
    pub fn name(&self) -> &str {
        match self {
            Self::Extrude { name, .. }
            | Self::Revolve { name, .. }
            | Self::Fillet { name, .. }
            | Self::Chamfer { name, .. }
            | Self::LinearPattern { name, .. }
            | Self::CircularPattern { name, .. }
            | Self::Mirror { name, .. }
            | Self::Shell { name, .. }
            | Self::MoveFaces { name, .. }
            | Self::DeleteFaces { name, .. }
            | Self::ResizeHole { name, .. }
            | Self::ResizeFillet { name, .. }
            | Self::ResizeChamfer { name, .. } => name,
        }
    }
}

/// Every feature type this adapter replays, oldest first.
pub const FEATURE_TYPES: [&str; 13] = [
    "extrude",
    "revolve",
    "fillet",
    "chamfer",
    "linear_pattern",
    "circular_pattern",
    "mirror",
    "shell",
    "move_faces",
    "delete_faces",
    "resize_hole",
    "resize_fillet",
    "resize_chamfer",
];

/// The feature types a history of `format` may hold, or `None` for a format
/// this adapter does not replay.
#[must_use]
pub fn feature_types(format: &str) -> Option<&'static [&'static str]> {
    match format {
        HISTORY_FORMAT => FEATURE_TYPES.get(..1),
        HISTORY_FORMAT_2 => FEATURE_TYPES.get(..4),
        HISTORY_FORMAT_3 => Some(&FEATURE_TYPES),
        _ => None,
    }
}

/// A replay history.
#[derive(Debug, Clone, Deserialize)]
pub struct History {
    /// [`HISTORY_FORMAT`], [`HISTORY_FORMAT_2`] or [`HISTORY_FORMAT_3`].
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

/// Who refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum By {
    /// Remus was asked, and gave an error or nothing.
    Kernel,
    /// The adapter stopped before it asked.
    Adapter,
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
        /// The requests of a job that are answered.
        jobs: Vec<String>,
    },
    /// Success.
    Ok {
        /// The body.
        body: Box<Body>,
    },
    /// A step of a job is done.
    Done {
        /// Kernel time, ms.
        ms: f64,
    },
    /// A step of a job was given up, and the part is as it was before.
    Cancelled,
    /// A typed refusal.
    Refused {
        /// Where.
        stage: String,
        /// The kernel's or the adapter's message.
        reason: String,
        /// Who refused.
        by: By,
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
