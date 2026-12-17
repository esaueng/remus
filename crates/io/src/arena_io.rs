// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Exact serialization of solid, sheet, wire, and compound topology sub-arenas.
//!
//! Captures every entity reachable from selected solid, sheet, wire, and compound roots —
//! vertices (with exact `Point3` and tolerance), edges (curve + analytic
//! params), authoritative loops/coedges (including per-use pcurves), wires as
//! their compatibility view, faces (surface + analytic params + reversed
//! flag), shells, solids, and compounds — and replays them into a [`Topology`]
//! with byte-identical f64 values.
//!
//! Unlike the geometry-exchange formats (STEP, IGES), this preserves the
//! kernel's in-memory representation verbatim: no curve/surface re-derivation,
//! no tolerance normalization, no vertex welding. Encoding refuses entity
//! tolerances outside the decoder's budget. It exists so an in-memory
//! operand captured from a live session (e.g. a WASM kernel) can be replayed
//! in a native Rust harness with the *exact* floating-point state that drives
//! sub-ULP-sensitive boolean behavior.
//!
//! Entity ids are remapped to dense local indices in deterministic discovery
//! order, so the dump is compact and self-contained (independent of the
//! source arena's global id layout). Deserialization always allocates fresh
//! ids; session state, retired slots, assemblies, GCS sketches, and checkpoints
//! are deliberately outside this format.
//!
//! A document carries only the history of its own entities (the journal's
//! lineage closure over them), never the whole session journal, so loading a
//! document back into the session that wrote it appends that body's lineage
//! once instead of duplicating the session's history.
//!
//! Loading into an existing session appends document history instead of replacing
//! it. Imported operation ids and entity ordinals are offset by the destination's
//! respective high-water counters after recording any preceding history gap;
//! references saved alongside the source document are not automatically rebased.
//! Loading into a fresh session preserves their ids.

use std::collections::HashMap;

use remus_math::det_hash::DetLookupHashMap;

use remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE;
use remus_math::curves::{Circle3D, Ellipse3D, Hyperbola3D, Parabola3D};
use remus_math::curves2d::Curve2D;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::BodyClass;
use remus_topology::compound::{Compound, CompoundId};
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::pcurve::PCurve;
use remus_topology::shell::{Shell, ShellId};
use remus_topology::solid::{Solid, SolidId};
use remus_topology::topology::Topology;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};
#[cfg(test)]
use serde::{Deserialize, Serialize};

use crate::IoError;
#[cfg(test)]
use crate::limits::ensure_input_size;
use crate::limits::{ImportLimits, ensure_limit};
use crate::perpendicular_section::PerpendicularSectionRecord;

pub(crate) mod codec;
#[cfg(test)]
mod codec_oracle_tests;
mod section_codec;
#[cfg(test)]
mod section_tests;

/// Serialized form of an [`EdgeCurve`].
#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
enum SerEdgeCurve {
    Line,
    NurbsCurve(NurbsCurve),
    Circle(Circle3D),
    Ellipse(Ellipse3D),
    Hyperbola(Hyperbola3D),
    Parabola(Parabola3D),
    /// An unequal-radius perpendicular cylinder section (arena format 6
    /// only; see [`crate::perpendicular_section`]). Read by replay only
    /// once the live edge variant lands.
    #[cfg_attr(not(test), allow(dead_code))]
    PerpendicularCylinderSection(PerpendicularSectionRecord),
}

impl SerEdgeCurve {
    /// The live carrier, or `None` for a carrier this build's topology has
    /// no variant for (a perpendicular cylinder section, until the live
    /// `EdgeCurve` variant lands). Never a substitute carrier.
    fn into_curve(self) -> Option<EdgeCurve> {
        Some(match self {
            Self::Line => EdgeCurve::Line,
            Self::NurbsCurve(c) => EdgeCurve::NurbsCurve(c),
            Self::Circle(c) => EdgeCurve::Circle(c),
            Self::Ellipse(e) => EdgeCurve::Ellipse(e),
            Self::Hyperbola(h) => EdgeCurve::Hyperbola(h),
            Self::Parabola(pb) => EdgeCurve::Parabola(pb),
            Self::PerpendicularCylinderSection(_) => return None,
        })
    }
}

/// Serialized form of a [`FaceSurface`].
#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
enum SerFaceSurface {
    Plane { normal: Vec3, d: f64 },
    Nurbs(NurbsSurface),
    Cylinder(CylindricalSurface),
    Cone(ConicalSurface),
    Sphere(SphericalSurface),
    Torus(ToroidalSurface),
}

impl SerFaceSurface {
    fn into_surface(self) -> FaceSurface {
        match self {
            Self::Plane { normal, d } => FaceSurface::Plane { normal, d },
            Self::Nurbs(s) => FaceSurface::Nurbs(s),
            Self::Cylinder(s) => FaceSurface::Cylinder(s),
            Self::Cone(s) => FaceSurface::Cone(s),
            Self::Sphere(s) => FaceSurface::Sphere(s),
            Self::Torus(s) => FaceSurface::Torus(s),
        }
    }
}

/// Borrowed serialization view of an [`EdgeCurve`].
///
/// Serializes byte-identically to [`SerEdgeCurve`] but borrows the immutable
/// geometry payloads instead of cloning them. Deserialization keeps the owned
/// representation.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(test, derive(Serialize))]
enum SerEdgeCurveView<'a> {
    Line,
    NurbsCurve(&'a NurbsCurve),
    Circle(&'a Circle3D),
    Ellipse(&'a Ellipse3D),
    Hyperbola(&'a Hyperbola3D),
    Parabola(&'a Parabola3D),
    /// Copied, not borrowed: the record is a few numbers. No live curve
    /// produces it yet, so only the staged arena v6 tests build it.
    #[cfg_attr(not(test), allow(dead_code))]
    PerpendicularCylinderSection(PerpendicularSectionRecord),
}

impl<'a> SerEdgeCurveView<'a> {
    /// The view of `curve`, or a typed refusal for a carrier this arena
    /// format version has no encoding for.
    fn from_curve(curve: &'a EdgeCurve, edge: usize) -> Result<Self, IoError> {
        Ok(match curve {
            EdgeCurve::PerpendicularCylinderSection(_) => {
                return Err(crate::exact_edges::perpendicular_section_refusal(
                    "arena", edge,
                ));
            }
            EdgeCurve::Line => Self::Line,
            EdgeCurve::NurbsCurve(c) => Self::NurbsCurve(c),
            EdgeCurve::Circle(c) => Self::Circle(c),
            EdgeCurve::Ellipse(e) => Self::Ellipse(e),
            EdgeCurve::Hyperbola(h) => Self::Hyperbola(h),
            EdgeCurve::Parabola(pb) => Self::Parabola(pb),
        })
    }
}

/// Borrowed serialization view of a [`FaceSurface`].
///
/// Serializes byte-identically to [`SerFaceSurface`] but borrows large
/// payloads (notably NURBS control nets) instead of cloning them.
/// Deserialization keeps the owned representation.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(test, derive(Serialize))]
enum SerFaceSurfaceView<'a> {
    Plane { normal: Vec3, d: f64 },
    Nurbs(&'a NurbsSurface),
    Cylinder(&'a CylindricalSurface),
    Cone(&'a ConicalSurface),
    Sphere(&'a SphericalSurface),
    Torus(&'a ToroidalSurface),
}

impl<'a> SerFaceSurfaceView<'a> {
    fn from_surface(surface: &'a FaceSurface) -> Self {
        match surface {
            FaceSurface::Plane { normal, d } => Self::Plane {
                normal: *normal,
                d: *d,
            },
            FaceSurface::Nurbs(s) => Self::Nurbs(s),
            FaceSurface::Cylinder(s) => Self::Cylinder(s),
            FaceSurface::Cone(s) => Self::Cone(s),
            FaceSurface::Sphere(s) => Self::Sphere(s),
            FaceSurface::Torus(s) => Self::Torus(s),
        }
    }
}

/// Borrowed serialization view of a per-use pcurve.
///
/// Serializes byte-identically to [`SerUsePCurve`] but borrows the 2D curve
/// instead of cloning it.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(test, derive(Serialize))]
struct SerUsePCurveView<'a> {
    curve: &'a Curve2D,
    t_start: f64,
    t_end: f64,
}

/// Borrowed serialization view of [`SerEdge`].
///
/// Structural indices are built during traversal (small); only the curve
/// payload is borrowed.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(test, derive(Serialize))]
struct SerEdgeView<'a> {
    start: usize,
    end: usize,
    curve: SerEdgeCurveView<'a>,
    tolerance: Option<f64>,
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    trim: Option<(f64, f64)>,
}

/// Borrowed serialization view of [`SerFace`].
#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize))]
struct SerFaceView<'a> {
    outer_wire: usize,
    inner_wires: Vec<usize>,
    surface: SerFaceSurfaceView<'a>,
    reversed: bool,
}

/// Borrowed serialization view of [`SerCoedgeAuthority`].
#[derive(Debug, Clone, Copy)]
#[cfg_attr(test, derive(Serialize))]
struct SerCoedgeAuthorityView<'a> {
    edge: usize,
    forward: bool,
    periodic_winding: [i32; 2],
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    pcurve: Option<SerUsePCurveView<'a>>,
}

/// Borrowed serialization view of [`SerBoundaryAuthority`].
#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize))]
struct SerBoundaryAuthorityView<'a> {
    loops: Vec<SerLoopAuthority>,
    coedges: Vec<SerCoedgeAuthorityView<'a>>,
    /// Parallel to the document's dense face table.
    faces: Vec<SerFaceLoopAuthority>,
}

/// Borrowed version 3 document view.
///
/// Field order and serde attributes mirror [`SerializedDocumentV3`] so the
/// emitted bytes are identical where deterministic.
#[derive(Debug)]
#[cfg_attr(test, derive(Serialize))]
struct SerializedDocumentV3View<'a> {
    version: u32,
    vertices: Vec<SerVertex>,
    edges: Vec<SerEdgeView<'a>>,
    wires: Vec<SerWire>,
    faces: Vec<SerFaceView<'a>>,
    shells: Vec<SerShell>,
    solids: Vec<SerSolid>,
    solid_roots: Vec<usize>,
    compounds: Vec<SerCompound>,
    boundary_authority: SerBoundaryAuthorityView<'a>,
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    journal: Option<SerJournal>,
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    attributes: Option<SerAttributes>,
}

/// Borrowed version 4 document view (mirrors [`SerializedDocumentV4`]).
#[derive(Debug)]
#[cfg_attr(test, derive(Serialize))]
struct SerializedDocumentV4View<'a> {
    version: u32,
    vertices: Vec<SerVertex>,
    edges: Vec<SerEdgeView<'a>>,
    wires: Vec<SerWire>,
    faces: Vec<SerFaceView<'a>>,
    shells: Vec<SerShell>,
    solids: Vec<SerSolid>,
    solid_roots: Vec<usize>,
    sheet_roots: Vec<usize>,
    compounds: Vec<SerCompound>,
    boundary_authority: SerBoundaryAuthorityView<'a>,
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    journal: Option<SerJournal>,
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    attributes: Option<SerAttributes>,
}

/// Borrowed version 5 document view (mirrors [`SerializedDocumentV5`]).
#[derive(Debug)]
#[cfg_attr(test, derive(Serialize))]
struct SerializedDocumentV5View<'a> {
    version: u32,
    vertices: Vec<SerVertex>,
    edges: Vec<SerEdgeView<'a>>,
    wires: Vec<SerWire>,
    faces: Vec<SerFaceView<'a>>,
    shells: Vec<SerShell>,
    solids: Vec<SerSolid>,
    solid_roots: Vec<usize>,
    sheet_roots: Vec<usize>,
    wire_roots: Vec<usize>,
    compounds: Vec<SerCompound>,
    boundary_authority: SerBoundaryAuthorityView<'a>,
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    journal: Option<SerJournal>,
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    attributes: Option<SerAttributes>,
}

/// Borrows the fields of a document view, in field order, for
/// [`codec::encode_document`].
macro_rules! document_parts {
    ($view:expr, $sheet_roots:expr, $wire_roots:expr) => {
        codec::DocumentParts {
            version: $view.version,
            vertices: &$view.vertices,
            edges: &$view.edges,
            wires: &$view.wires,
            faces: &$view.faces,
            shells: &$view.shells,
            solids: &$view.solids,
            solid_roots: &$view.solid_roots,
            sheet_roots: $sheet_roots,
            wire_roots: $wire_roots,
            compounds: &$view.compounds,
            boundary_authority: &$view.boundary_authority,
            journal: $view.journal.as_ref(),
            attributes: $view.attributes.as_ref(),
        }
    };
}

impl<'a> SerializedDocumentV3View<'a> {
    fn parts(&self) -> codec::DocumentParts<'_, 'a> {
        document_parts!(self, None, None)
    }
}

impl<'a> SerializedDocumentV4View<'a> {
    fn parts(&self) -> codec::DocumentParts<'_, 'a> {
        document_parts!(self, Some(&self.sheet_roots), None)
    }
}

impl<'a> SerializedDocumentV5View<'a> {
    fn parts(&self) -> codec::DocumentParts<'_, 'a> {
        document_parts!(self, Some(&self.sheet_roots), Some(&self.wire_roots))
    }
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerVertex {
    point: Point3,
    tolerance: f64,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerEdge {
    start: usize,
    end: usize,
    curve: SerEdgeCurve,
    tolerance: Option<f64>,
    /// Explicit trim interval on the curve (RFC 0002, Stage 3). Absent in
    /// documents written before trims were recorded.
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    trim: Option<(f64, f64)>,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerOrientedEdge {
    edge: usize,
    forward: bool,
}

#[derive(Debug, Clone, Copy)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
#[cfg_attr(test, serde(rename_all = "snake_case"))]
enum SerBodyClass {
    Solid,
    Sheet,
    Wire,
    General,
}

impl From<BodyClass> for SerBodyClass {
    fn from(value: BodyClass) -> Self {
        match value {
            BodyClass::Solid => Self::Solid,
            BodyClass::Sheet => Self::Sheet,
            BodyClass::Wire => Self::Wire,
            BodyClass::General => Self::General,
        }
    }
}

impl From<SerBodyClass> for BodyClass {
    fn from(value: SerBodyClass) -> Self {
        match value {
            SerBodyClass::Solid => Self::Solid,
            SerBodyClass::Sheet => Self::Sheet,
            SerBodyClass::Wire => Self::Wire,
            SerBodyClass::General => Self::General,
        }
    }
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerWire {
    edges: Vec<SerOrientedEdge>,
    closed: bool,
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    body_class: Option<SerBodyClass>,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerFace {
    outer_wire: usize,
    inner_wires: Vec<usize>,
    surface: SerFaceSurface,
    reversed: bool,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerShell {
    faces: Vec<usize>,
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    body_class: Option<SerBodyClass>,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerSolid {
    outer_shell: usize,
    inner_shells: Vec<usize>,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerCompound {
    solids: Vec<usize>,
}

/// A pcurve attached to a captured (edge, face) pair, keyed by local indices.
#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerPCurve {
    edge: usize,
    face: usize,
    curve: Curve2D,
    t_start: f64,
    t_end: f64,
    /// Traversal orientation of this use (per-use pcurves, RFC 0002).
    /// Absent in documents written before orientation was recorded; the
    /// reader then resolves the use from the face's wires.
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    forward: Option<bool>,
}

/// Pcurve geometry embedded in its authoritative coedge use (arena v3).
#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerUsePCurve {
    curve: Curve2D,
    t_start: f64,
    t_end: f64,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerCoedgeAuthority {
    edge: usize,
    forward: bool,
    periodic_winding: [i32; 2],
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    pcurve: Option<SerUsePCurve>,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerLoopAuthority {
    coedges: Vec<usize>,
    closed: bool,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerFaceLoopAuthority {
    outer_loop: usize,
    inner_loops: Vec<usize>,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerBoundaryAuthority {
    loops: Vec<SerLoopAuthority>,
    coedges: Vec<SerCoedgeAuthority>,
    /// Parallel to the document's dense face table.
    faces: Vec<SerFaceLoopAuthority>,
}

/// Frozen version 1 single-solid schema, retained for read compatibility.
///
/// The production reader is [`codec`]; this derived mirror is the test
/// oracle it is checked against, as are the other `SerializedDocument*` types.
#[cfg(test)]
#[derive(Debug, Deserialize)]
struct SerializedSolidV1 {
    /// Format version, so a future change can be detected on load.
    version: u32,
    vertices: Vec<SerVertex>,
    edges: Vec<SerEdge>,
    wires: Vec<SerWire>,
    faces: Vec<SerFace>,
    shells: Vec<SerShell>,
    /// Local index of the solid's outer shell.
    outer_shell: usize,
    /// Local indices of the solid's inner (cavity) shells.
    inner_shells: Vec<usize>,
    pcurves: Vec<SerPCurve>,
}

/// One live-index entry of a serialized journal: the ordinal, the entity
/// kind, and the entity's dense local index in this document (`None` when
/// the entity is not part of the document — retired, or outside the
/// selected roots; the kind is kept so anchor output ordering stays
/// replay-stable).
#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerJournalIndexEntry {
    ordinal: u64,
    kind: String,
    local: Option<usize>,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
#[cfg_attr(test, serde(tag = "event"))]
enum SerJournalEvent {
    Preserved { from: u64 },
    Modified { from: u64 },
    Generated { sources: Vec<u64> },
    Merged { from: Vec<u64> },
    Deleted,
    Unresolved { candidates: Vec<u64> },
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
#[cfg_attr(test, serde(tag = "payload"))]
enum SerJournalPayload {
    Evolution {
        construction: bool,
        scope: Vec<u64>,
        events: Vec<(u64, SerJournalEvent)>,
    },
    Barrier {
        affected: Vec<u64>,
    },
    GlobalBarrier,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerJournalEntry {
    op: u64,
    kind: String,
    #[cfg_attr(test, serde(flatten))]
    payload: SerJournalPayload,
}

/// The evolution journal (RFC 0003, Stage 5). Additive: absent in
/// journal-less documents and in documents written before this field
/// existed.
#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerJournal {
    next_op: u64,
    next_ordinal: u64,
    index: Vec<SerJournalIndexEntry>,
    entries: Vec<SerJournalEntry>,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerEntityAttributes {
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    name: Option<String>,
    /// sRGB channels, each in `[0, 1]`.
    #[cfg_attr(test, serde(default, skip_serializing_if = "Option::is_none"))]
    color: Option<(f64, f64, f64)>,
}

/// Attributes of exported entities, by dense local index. Additive:
/// absent when nothing in the document is attributed.
#[derive(Debug, Clone, Default)]
#[cfg_attr(test, derive(Serialize, Deserialize))]
struct SerAttributes {
    #[cfg_attr(test, serde(default, skip_serializing_if = "Vec::is_empty"))]
    solids: Vec<(usize, SerEntityAttributes)>,
    #[cfg_attr(test, serde(default, skip_serializing_if = "Vec::is_empty"))]
    faces: Vec<(usize, SerEntityAttributes)>,
}

/// Keep only borrowed attribute rows while discovering the topology. A
/// later root can exhaust the entity budget before a document is emitted.
#[derive(Default)]
struct PendingAttributes<'a> {
    faces: Vec<(usize, &'a remus_topology::attributes::EntityAttributes)>,
    solids: Vec<(usize, &'a remus_topology::attributes::EntityAttributes)>,
}

impl PendingAttributes<'_> {
    fn encode(self) -> SerAttributes {
        let row = |(index, attr)| (index, encode_attributes(attr));
        SerAttributes {
            solids: self.solids.into_iter().map(row).collect(),
            faces: self.faces.into_iter().map(row).collect(),
        }
    }
}

/// Version 3 moves boundary authority into Loop/Coedge records. Version 4
/// adds standalone sheet roots; version 5 adds standalone wire roots.
/// Released versions are read forever;
/// incompatible additions require a new version and dedicated parser.
const FORMAT_VERSION: u32 = 3;
const SHEET_ROOT_FORMAT_VERSION: u32 = 4;
const WIRE_ROOT_FORMAT_VERSION: u32 = 5;
const LEGACY_MULTI_ROOT_VERSION: u32 = 2;
const LEGACY_SINGLE_SOLID_VERSION: u32 = 1;

#[cfg(test)]
#[derive(Debug, Clone, Serialize, Deserialize)]
struct SerializedDocumentV2 {
    version: u32,
    vertices: Vec<SerVertex>,
    edges: Vec<SerEdge>,
    wires: Vec<SerWire>,
    faces: Vec<SerFace>,
    shells: Vec<SerShell>,
    /// Dense table of every solid directly selected or referenced by a compound.
    solids: Vec<SerSolid>,
    /// Entries in `solids` that were explicitly selected as solid roots.
    solid_roots: Vec<usize>,
    /// Explicitly selected compound roots, referencing the dense solid table.
    compounds: Vec<SerCompound>,
    pcurves: Vec<SerPCurve>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    journal: Option<SerJournal>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    attributes: Option<SerAttributes>,
}

/// Version 3 moves face-boundary and pcurve authority into serialized
/// Loop/Coedge records while retaining wire tables as the compatibility view.
#[cfg(test)]
#[derive(Debug, Clone, Serialize, Deserialize)]
struct SerializedDocumentV3 {
    version: u32,
    vertices: Vec<SerVertex>,
    edges: Vec<SerEdge>,
    wires: Vec<SerWire>,
    faces: Vec<SerFace>,
    shells: Vec<SerShell>,
    solids: Vec<SerSolid>,
    solid_roots: Vec<usize>,
    compounds: Vec<SerCompound>,
    boundary_authority: SerBoundaryAuthority,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    journal: Option<SerJournal>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    attributes: Option<SerAttributes>,
}

/// Version 4 adds standalone sheet roots that reference the dense shell table.
#[cfg(test)]
#[derive(Debug, Clone, Serialize, Deserialize)]
struct SerializedDocumentV4 {
    version: u32,
    vertices: Vec<SerVertex>,
    edges: Vec<SerEdge>,
    wires: Vec<SerWire>,
    faces: Vec<SerFace>,
    shells: Vec<SerShell>,
    solids: Vec<SerSolid>,
    solid_roots: Vec<usize>,
    sheet_roots: Vec<usize>,
    compounds: Vec<SerCompound>,
    boundary_authority: SerBoundaryAuthority,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    journal: Option<SerJournal>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    attributes: Option<SerAttributes>,
}

/// Version 5 adds standalone wire roots that reference the dense wire table.
#[cfg(test)]
#[derive(Debug, Clone, Serialize, Deserialize)]
struct SerializedDocumentV5 {
    version: u32,
    vertices: Vec<SerVertex>,
    edges: Vec<SerEdge>,
    wires: Vec<SerWire>,
    faces: Vec<SerFace>,
    shells: Vec<SerShell>,
    solids: Vec<SerSolid>,
    solid_roots: Vec<usize>,
    sheet_roots: Vec<usize>,
    wire_roots: Vec<usize>,
    compounds: Vec<SerCompound>,
    boundary_authority: SerBoundaryAuthority,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    journal: Option<SerJournal>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    attributes: Option<SerAttributes>,
}

#[cfg(test)]
#[derive(Debug, Deserialize)]
struct VersionHeader {
    version: u32,
}

#[cfg_attr(test, derive(Debug))]
struct ParsedDocument {
    vertices: Vec<SerVertex>,
    edges: Vec<SerEdge>,
    wires: Vec<SerWire>,
    faces: Vec<SerFace>,
    shells: Vec<SerShell>,
    solids: Vec<SerSolid>,
    solid_roots: Vec<usize>,
    sheet_roots: Vec<usize>,
    wire_roots: Vec<usize>,
    compounds: Vec<SerCompound>,
    pcurves: Vec<SerPCurve>,
    boundary_authority: Option<SerBoundaryAuthority>,
    journal: Option<SerJournal>,
    attributes: Option<SerAttributes>,
}

/// Fresh topology roots reconstructed from an arena document.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DeserializedDocument {
    /// Explicit solid roots, preserving document order and duplicates.
    pub solids: Vec<SolidId>,
    /// Explicit sheet roots, preserving document order and duplicates.
    pub sheets: Vec<ShellId>,
    /// Explicit wire roots, preserving document order and duplicates.
    pub wires: Vec<WireId>,
    /// Explicit compound roots, preserving document order.
    pub compounds: Vec<CompoundId>,
}

/// Discovers and remaps a solid's reachable entities into dense local indices.
///
/// Geometry payloads are borrowed from the source topology through
/// serialization views, so gathering entities never clones NURBS control
/// nets or analytic carriers. Traversal order and aliasing match the
/// previous owned builder exactly.
struct Builder<'a> {
    topo: &'a Topology,
    vertices: Vec<SerVertex>,
    edges: Vec<SerEdgeView<'a>>,
    wires: Vec<SerWire>,
    faces: Vec<SerFaceView<'a>>,
    loops: Vec<SerLoopAuthority>,
    coedges: Vec<SerCoedgeAuthorityView<'a>>,
    face_loop_authority: Vec<SerFaceLoopAuthority>,
    shells: Vec<SerShell>,
    vertex_map: DetLookupHashMap<usize, usize>,
    edge_map: DetLookupHashMap<usize, usize>,
    wire_map: DetLookupHashMap<usize, usize>,
    face_map: DetLookupHashMap<usize, usize>,
    loop_map: DetLookupHashMap<usize, usize>,
    coedge_map: DetLookupHashMap<usize, usize>,
    shell_map: DetLookupHashMap<usize, usize>,
    solids: Vec<SerSolid>,
    solid_map: DetLookupHashMap<usize, usize>,
    attributes: Option<PendingAttributes<'a>>,
    limits: Option<ImportLimits>,
    total_entities: usize,
    reference_counts: HashMap<&'static str, usize>,
}

impl<'a> Builder<'a> {
    fn new(topo: &'a Topology) -> Self {
        Self {
            topo,
            vertices: Vec::new(),
            edges: Vec::new(),
            wires: Vec::new(),
            faces: Vec::new(),
            loops: Vec::new(),
            coedges: Vec::new(),
            face_loop_authority: Vec::new(),
            shells: Vec::new(),
            vertex_map: DetLookupHashMap::default(),
            edge_map: DetLookupHashMap::default(),
            wire_map: DetLookupHashMap::default(),
            face_map: DetLookupHashMap::default(),
            loop_map: DetLookupHashMap::default(),
            coedge_map: DetLookupHashMap::default(),
            shell_map: DetLookupHashMap::default(),
            solids: Vec::new(),
            solid_map: DetLookupHashMap::default(),
            attributes: None,
            limits: None,
            total_entities: 0,
            reference_counts: HashMap::new(),
        }
    }

    fn reserve_entity(&mut self) -> Result<(), IoError> {
        if let Some(limits) = self.limits {
            self.total_entities =
                self.total_entities
                    .checked_add(1)
                    .ok_or(IoError::LimitExceeded {
                        resource: "arena total entities",
                        limit: limits.max_model_entities,
                        actual: usize::MAX,
                    })?;
            ensure_limit(
                "arena total entities",
                self.total_entities,
                limits.max_model_entities,
            )?;
        }
        Ok(())
    }

    fn reserve_references(&mut self, resource: &'static str, count: usize) -> Result<(), IoError> {
        if let Some(limits) = self.limits {
            let total = self.reference_counts.entry(resource).or_default();
            *total = total.checked_add(count).ok_or(IoError::LimitExceeded {
                resource,
                limit: limits.max_model_entities,
                actual: usize::MAX,
            })?;
            ensure_limit(resource, *total, limits.max_model_entities)?;
        }
        Ok(())
    }

    fn intern_vertex(&mut self, id: remus_topology::vertex::VertexId) -> Result<usize, IoError> {
        if let Some(&local) = self.vertex_map.get(&id.index()) {
            return Ok(local);
        }
        self.reserve_entity()?;
        let topo = self.topo;
        let v = topo.vertex(id)?;
        let local = self.vertices.len();
        validate_arena_tolerance(v.tolerance(), "vertex", local)?;
        self.vertices.push(SerVertex {
            point: v.point(),
            tolerance: v.tolerance(),
        });
        self.vertex_map.insert(id.index(), local);
        Ok(local)
    }

    fn intern_edge(&mut self, id: EdgeId) -> Result<usize, IoError> {
        if let Some(&local) = self.edge_map.get(&id.index()) {
            return Ok(local);
        }
        self.reserve_entity()?;
        let topo = self.topo;
        let e = topo.edge(id)?;
        let start_id = e.start();
        let end_id = e.end();
        let curve = e.curve();
        if let Some(defect) = curve_carrier_defect(curve) {
            return Err(IoError::InvalidTopology {
                reason: analytic_carrier_error(
                    format_args!("edge {id:?}"),
                    curve.type_tag(),
                    defect,
                ),
            });
        }
        let tolerance = e.tolerance();
        let trim = e.trim();
        let start = self.intern_vertex(start_id)?;
        let end = self.intern_vertex(end_id)?;
        let curve = SerEdgeCurveView::from_curve(curve, id.index())?;
        let local = self.edges.len();
        if let Some(value) = tolerance {
            validate_arena_tolerance(value, "edge", local)?;
        }
        self.edges.push(SerEdgeView {
            start,
            end,
            curve,
            tolerance,
            trim,
        });
        self.edge_map.insert(id.index(), local);
        Ok(local)
    }

    fn intern_wire(&mut self, id: remus_topology::wire::WireId) -> Result<usize, IoError> {
        if let Some(&local) = self.wire_map.get(&id.index()) {
            return Ok(local);
        }
        self.reserve_entity()?;
        let topo = self.topo;
        let w = topo.wire(id)?;
        self.reserve_references("arena wire edge references", w.edges().len())?;
        let edge_uses = w.edges().to_vec();
        let closed = w.is_closed();
        let body_class = w.body_class();
        let mut edges = Vec::with_capacity(edge_uses.len());
        for oe in edge_uses {
            let edge = self.intern_edge(oe.edge())?;
            edges.push(SerOrientedEdge {
                edge,
                forward: oe.is_forward(),
            });
        }
        let local = self.wires.len();
        let body_class = (body_class != BodyClass::Wire).then(|| SerBodyClass::from(body_class));
        self.wires.push(SerWire {
            edges,
            closed,
            body_class,
        });
        self.wire_map.insert(id.index(), local);
        Ok(local)
    }

    fn intern_face(&mut self, id: remus_topology::face::FaceId) -> Result<usize, IoError> {
        if let Some(&local) = self.face_map.get(&id.index()) {
            return Ok(local);
        }
        self.reserve_entity()?;
        let topo = self.topo;
        let f = topo.face(id)?;
        self.reserve_references("arena face inner wire references", f.inner_wires().len())?;
        if let Some(limits) = self.limits {
            for wire in std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied()) {
                ensure_limit(
                    "arena wire edge references",
                    topo.wire(wire)?.edges().len(),
                    limits.max_model_entities,
                )?;
            }
        }
        remus_topology::validation::validate_face_loops(topo, id).map_err(|error| {
            IoError::InvalidTopology {
                reason: format!("face {id:?} has inconsistent boundary authority: {error}"),
            }
        })?;
        let outer_wire_id = f.outer_wire();
        let inner_wire_ids = f.inner_wires().to_vec();
        let surface = f.surface();
        if let Some(defect) = surface_carrier_defect(surface) {
            return Err(IoError::InvalidTopology {
                reason: analytic_carrier_error(
                    format_args!("face {id:?}"),
                    surface.type_tag(),
                    defect,
                ),
            });
        }
        let reversed = f.is_reversed();
        let outer_wire = self.intern_wire(outer_wire_id)?;
        let mut inner_wires = Vec::with_capacity(inner_wire_ids.len());
        for iw in inner_wire_ids {
            inner_wires.push(self.intern_wire(iw)?);
        }
        let surface = SerFaceSurfaceView::from_surface(surface);
        let local = self.faces.len();
        self.faces.push(SerFaceView {
            outer_wire,
            inner_wires,
            surface,
            reversed,
        });
        self.face_map.insert(id.index(), local);
        if let Some(attr) = topo.attributes().face(id) {
            self.attributes
                .get_or_insert_default()
                .faces
                .push((local, attr));
        }

        let loop_ids = topo
            .loops_of_face(id)
            .ok_or_else(|| IoError::InvalidTopology {
                reason: format!("face {id:?} has no authoritative boundary loops"),
            })?;
        let expected = 1 + topo.face(id)?.inner_wires().len();
        if loop_ids.len() != expected {
            return Err(IoError::InvalidTopology {
                reason: format!(
                    "face {id:?} has {} authoritative loops but {expected} wire boundaries",
                    loop_ids.len()
                ),
            });
        }
        let mut serialized_loops = Vec::with_capacity(loop_ids.len());
        for &loop_id in loop_ids {
            serialized_loops.push(self.intern_loop(loop_id)?);
        }
        self.face_loop_authority.push(SerFaceLoopAuthority {
            outer_loop: serialized_loops[0],
            inner_loops: serialized_loops[1..].to_vec(),
        });
        Ok(local)
    }

    fn intern_loop(&mut self, id: remus_topology::face_loop::LoopId) -> Result<usize, IoError> {
        if let Some(&local) = self.loop_map.get(&id.index()) {
            return Ok(local);
        }
        self.reserve_entity()?;
        let topo = self.topo;
        let boundary_loop = topo.face_loop(id)?;
        self.reserve_references(
            "arena loop coedge references",
            boundary_loop.coedges().len(),
        )?;
        let coedge_ids = boundary_loop.coedges().to_vec();
        let closed = boundary_loop.is_closed();
        let mut coedges = Vec::with_capacity(coedge_ids.len());
        for coedge in coedge_ids {
            coedges.push(self.intern_coedge(coedge)?);
        }
        let local = self.loops.len();
        self.loops.push(SerLoopAuthority { coedges, closed });
        self.loop_map.insert(id.index(), local);
        Ok(local)
    }

    fn intern_coedge(&mut self, id: remus_topology::coedge::CoedgeId) -> Result<usize, IoError> {
        if let Some(&local) = self.coedge_map.get(&id.index()) {
            return Ok(local);
        }
        self.reserve_entity()?;
        let topo = self.topo;
        let coedge = topo.coedge(id)?;
        let edge_id = coedge.edge();
        let forward = coedge.is_forward();
        let winding = coedge.periodic_winding();
        let pcurve = coedge.pcurve();
        let edge = self.intern_edge(edge_id)?;
        let pcurve = pcurve
            .map(|pcurve| {
                validate_arena_pcurve(
                    pcurve.curve(),
                    pcurve.t_start(),
                    pcurve.t_end(),
                    &format!("coedge {id:?} pcurve"),
                )?;
                Ok::<SerUsePCurveView<'_>, IoError>(SerUsePCurveView {
                    curve: pcurve.curve(),
                    t_start: pcurve.t_start(),
                    t_end: pcurve.t_end(),
                })
            })
            .transpose()?;
        let local = self.coedges.len();
        self.coedges.push(SerCoedgeAuthorityView {
            edge,
            forward,
            periodic_winding: [winding.u(), winding.v()],
            pcurve,
        });
        self.coedge_map.insert(id.index(), local);
        Ok(local)
    }

    fn intern_shell(&mut self, id: ShellId) -> Result<usize, IoError> {
        if let Some(&local) = self.shell_map.get(&id.index()) {
            return Ok(local);
        }
        self.reserve_entity()?;
        let topo = self.topo;
        let s = topo.shell(id)?;
        self.reserve_references("arena shell face references", s.faces().len())?;
        let face_ids = s.faces().to_vec();
        let body_class = s.body_class();
        let mut faces = Vec::with_capacity(face_ids.len());
        for fid in face_ids {
            faces.push(self.intern_face(fid)?);
        }
        let local = self.shells.len();
        let body_class = (body_class != BodyClass::Solid).then(|| SerBodyClass::from(body_class));
        self.shells.push(SerShell { faces, body_class });
        self.shell_map.insert(id.index(), local);
        Ok(local)
    }

    fn intern_solid(&mut self, id: SolidId) -> Result<usize, IoError> {
        if let Some(&local) = self.solid_map.get(&id.index()) {
            return Ok(local);
        }
        self.reserve_entity()?;
        let topo = self.topo;
        let solid = topo.solid(id)?;
        self.reserve_references("arena inner shell references", solid.inner_shells().len())?;
        let outer_shell_id = solid.outer_shell();
        let inner_shell_ids = solid.inner_shells().to_vec();
        let outer_shell = self.intern_shell(outer_shell_id)?;
        let mut inner_shells = Vec::with_capacity(inner_shell_ids.len());
        for shell in inner_shell_ids {
            inner_shells.push(self.intern_shell(shell)?);
        }
        let local = self.solids.len();
        self.solids.push(SerSolid {
            outer_shell,
            inner_shells,
        });
        self.solid_map.insert(id.index(), local);
        if let Some(attr) = topo.attributes().solid(id) {
            self.attributes
                .get_or_insert_default()
                .solids
                .push((local, attr));
        }
        Ok(local)
    }
}

/// Serializes a solid's complete topology sub-arena to a byte buffer.
///
/// The result captures every vertex, edge, wire, face, shell reachable from
/// `solid_id`, plus the pcurves on the captured (edge, face) pairs, with
/// byte-identical f64 values. Load it with [`deserialize_solid`].
///
/// # Errors
///
/// Returns [`IoError`] if any referenced entity is missing or serialization
/// fails.
pub fn serialize_solid(topo: &Topology, solid_id: SolidId) -> Result<Vec<u8>, IoError> {
    serialize_solids(topo, &[solid_id])
}

/// Serializes a solid while enforcing the same entity and byte budgets used
/// when arena documents are deserialized.
///
/// # Errors
///
/// Returns [`IoError::LimitExceeded`] before JSON output can grow beyond the
/// configured budget, or when the selected topology exceeds the entity budget.
pub fn serialize_solid_with_limits(
    topo: &Topology,
    solid_id: SolidId,
    limits: ImportLimits,
) -> Result<Vec<u8>, IoError> {
    serialize_document_impl(topo, &[solid_id], &[], Some(limits))
}

/// Serializes explicit solid roots into a version 3 arena document.
///
/// Shared topology is emitted once using dense local indices. Root order and
/// duplicate roots are preserved. Use [`serialize_document`] when compound
/// roots must be included as well.
///
/// # Errors
///
/// Returns [`IoError`] if any root or referenced entity is missing, or JSON
/// serialization fails.
pub fn serialize_solids(topo: &Topology, solid_ids: &[SolidId]) -> Result<Vec<u8>, IoError> {
    serialize_document(topo, solid_ids, &[])
}

/// Serializes solid roots while enforcing arena-document resource limits.
///
/// # Errors
///
/// Returns [`IoError::LimitExceeded`] when the selected topology or encoded
/// document exceeds the configured budget.
pub fn serialize_solids_with_limits(
    topo: &Topology,
    solid_ids: &[SolidId],
    limits: ImportLimits,
) -> Result<Vec<u8>, IoError> {
    serialize_document_impl(topo, solid_ids, &[], Some(limits))
}

/// Serializes solid and compound roots into one version 3 arena document.
///
/// Every solid referenced by a selected compound is included in the dense
/// solid table. Only `solid_ids` are returned as explicit solid roots after
/// deserialization; compound members remain accessible through their restored
/// [`Compound`] roots. Global arena indices and unrelated session state are
/// not serialized.
///
/// # Errors
///
/// Returns [`IoError`] if any root or referenced entity is missing, or JSON
/// serialization fails.
pub fn serialize_document(
    topo: &Topology,
    solid_ids: &[SolidId],
    compound_ids: &[CompoundId],
) -> Result<Vec<u8>, IoError> {
    serialize_document_impl(topo, solid_ids, compound_ids, None)
}

fn serialize_document_impl(
    topo: &Topology,
    solid_ids: &[SolidId],
    compound_ids: &[CompoundId],
    limits: Option<ImportLimits>,
) -> Result<Vec<u8>, IoError> {
    let document = document_v3_view(topo, solid_ids, compound_ids, limits)?;
    codec::encode_document(
        &document.parts(),
        limits.map(|limits| limits.max_input_bytes),
    )
}

/// Gathers the version 3 view of solid and compound roots, refusing as soon
/// as `limits` caps the entity count.
fn document_v3_view<'a>(
    topo: &'a Topology,
    solid_ids: &[SolidId],
    compound_ids: &[CompoundId],
    limits: Option<ImportLimits>,
) -> Result<SerializedDocumentV3View<'a>, IoError> {
    let mut builder = Builder::new(topo);
    builder.limits = limits;
    if let Some(limits) = limits {
        ensure_limit(
            "arena solid roots",
            solid_ids.len(),
            limits.max_model_entities,
        )?;
    }
    let mut solid_roots = Vec::with_capacity(solid_ids.len());
    for &solid in solid_ids {
        solid_roots.push(builder.intern_solid(solid)?);
    }

    let mut compounds = Vec::with_capacity(compound_ids.len());
    for &compound_id in compound_ids {
        let member_ids = builder.topo.compound(compound_id)?.solids().to_vec();
        let mut members = Vec::with_capacity(member_ids.len());
        for solid in member_ids {
            members.push(builder.intern_solid(solid)?);
        }
        compounds.push(SerCompound { solids: members });
    }

    let journal = serialize_journal(topo, &builder)?;
    let attributes = builder.attributes.map(PendingAttributes::encode);
    let dump = SerializedDocumentV3View {
        version: FORMAT_VERSION,
        vertices: builder.vertices,
        edges: builder.edges,
        wires: builder.wires,
        faces: builder.faces,
        shells: builder.shells,
        solids: builder.solids,
        solid_roots,
        compounds,
        boundary_authority: SerBoundaryAuthorityView {
            loops: builder.loops,
            coedges: builder.coedges,
            faces: builder.face_loop_authority,
        },
        journal,
        attributes,
    };

    if let Some(limits) = limits {
        let total_entities = checked_reference_count(
            "arena total entities",
            [
                dump.vertices.len(),
                dump.edges.len(),
                dump.wires.len(),
                dump.faces.len(),
                dump.shells.len(),
                dump.solids.len(),
                dump.compounds.len(),
                dump.boundary_authority.loops.len(),
                dump.boundary_authority.coedges.len(),
            ],
            limits.max_model_entities,
        )?;
        ensure_limit(
            "arena total entities",
            total_entities,
            limits.max_model_entities,
        )?;
    }
    Ok(dump)
}

struct LimitedJsonWriter {
    bytes: Vec<u8>,
    limit: usize,
    exceeded: bool,
}

impl std::io::Write for LimitedJsonWriter {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        if bytes.len() > self.limit.saturating_sub(self.bytes.len()) {
            self.exceeded = true;
            return Err(std::io::Error::other("arena document byte limit exceeded"));
        }
        self.bytes.extend_from_slice(bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// Encodes JSON while refusing before the output buffer exceeds its byte budget.
///
/// # Errors
/// Returns [`IoError::LimitExceeded`] for oversized output or a serialization error.
pub fn serialize_json_with_limit<T: serde::Serialize>(
    value: &T,
    limit: usize,
) -> Result<Vec<u8>, IoError> {
    let mut writer = LimitedJsonWriter {
        bytes: Vec::with_capacity(limit.min(64 * 1024)),
        limit,
        exceeded: false,
    };
    match serde_json::to_writer(&mut writer, value) {
        Ok(()) => Ok(writer.bytes),
        Err(_) if writer.exceeded => Err(IoError::LimitExceeded {
            resource: "arena document bytes",
            limit,
            actual: limit.saturating_add(1),
        }),
        Err(error) => Err(IoError::ParseError {
            reason: format!("arena serialization failed: {error}"),
        }),
    }
}

/// Serializes one standalone sheet root into a version 4 arena document.
///
/// # Errors
///
/// Returns [`IoError`] if the shell is missing, is not tagged as a sheet, any
/// referenced entity is missing, or JSON serialization fails.
pub fn serialize_sheet(topo: &Topology, sheet_id: ShellId) -> Result<Vec<u8>, IoError> {
    serialize_sheets(topo, &[sheet_id])
}

/// Serializes standalone sheet roots into a version 4 arena document.
///
/// Shared topology is emitted once using dense local indices. Root order and
/// duplicate roots are preserved.
///
/// # Errors
///
/// Returns [`IoError`] if a shell is missing, is not tagged as a sheet, any
/// referenced entity is missing, or JSON serialization fails.
pub fn serialize_sheets(topo: &Topology, sheet_ids: &[ShellId]) -> Result<Vec<u8>, IoError> {
    serialize_body_document(topo, &[], sheet_ids, &[])
}

/// Serializes sheet roots with pre-traversal entity and streamed byte budgets.
///
/// # Errors
/// Returns the usual sheet codec errors or [`IoError::LimitExceeded`].
pub fn serialize_sheets_with_limits(
    topo: &Topology,
    sheet_ids: &[ShellId],
    limits: ImportLimits,
) -> Result<Vec<u8>, IoError> {
    serialize_body_document_impl(topo, &[], sheet_ids, &[], Some(limits))
}

/// Serializes one standalone wire root into a version 5 arena document.
///
/// # Errors
///
/// Returns [`IoError`] if the wire is missing, has an invalid body class, any
/// referenced entity is missing, or JSON serialization fails.
pub fn serialize_wire(topo: &Topology, wire_id: WireId) -> Result<Vec<u8>, IoError> {
    serialize_wires(topo, &[wire_id])
}

/// Serializes standalone wire roots into a version 5 arena document.
///
/// Shared topology is emitted once with dense local indices. Input order and
/// duplicate roots are preserved.
///
/// # Errors
///
/// Returns [`IoError`] if a wire is missing, has an invalid body class, any
/// referenced entity is missing, or JSON serialization fails.
pub fn serialize_wires(topo: &Topology, wire_ids: &[WireId]) -> Result<Vec<u8>, IoError> {
    serialize_body_document_with_wires(topo, &[], &[], wire_ids, &[])
}

/// Serializes solid, sheet, and compound roots into a version 4 arena document.
///
/// Sheet roots reference the document's dense shell table directly. Existing
/// solid-only writers intentionally remain on the frozen version 3 schema so
/// their output stays byte-for-byte stable.
///
/// # Errors
///
/// Returns [`IoError`] if any root or referenced entity is missing, a sheet
/// root is not tagged as a sheet, or JSON serialization fails.
pub fn serialize_body_document(
    topo: &Topology,
    solid_ids: &[SolidId],
    sheet_ids: &[ShellId],
    compound_ids: &[CompoundId],
) -> Result<Vec<u8>, IoError> {
    serialize_body_document_impl(topo, solid_ids, sheet_ids, compound_ids, None)
}

fn serialize_body_document_impl(
    topo: &Topology,
    solid_ids: &[SolidId],
    sheet_ids: &[ShellId],
    compound_ids: &[CompoundId],
    limits: Option<ImportLimits>,
) -> Result<Vec<u8>, IoError> {
    let document = document_v4_view(topo, solid_ids, sheet_ids, compound_ids, limits)?;
    codec::encode_document(
        &document.parts(),
        limits.map(|limits| limits.max_input_bytes),
    )
}

/// Gathers the version 4 view of solid, sheet and compound roots.
fn document_v4_view<'a>(
    topo: &'a Topology,
    solid_ids: &[SolidId],
    sheet_ids: &[ShellId],
    compound_ids: &[CompoundId],
    limits: Option<ImportLimits>,
) -> Result<SerializedDocumentV4View<'a>, IoError> {
    let mut builder = Builder::new(topo);
    builder.limits = limits;
    if let Some(limits) = limits {
        ensure_limit(
            "arena solid roots",
            solid_ids.len(),
            limits.max_model_entities,
        )?;
    }
    let mut solid_roots = Vec::with_capacity(solid_ids.len());
    for &solid in solid_ids {
        solid_roots.push(builder.intern_solid(solid)?);
    }

    if let Some(limits) = limits {
        ensure_limit(
            "arena sheet roots",
            sheet_ids.len(),
            limits.max_model_entities,
        )?;
    }
    let mut sheet_roots = Vec::with_capacity(sheet_ids.len());
    for &sheet in sheet_ids {
        let actual = builder.topo.shell(sheet)?.body_class();
        if actual != BodyClass::Sheet {
            return Err(remus_topology::TopologyError::BodyClassMismatch {
                entity: "sheet root",
                expected: BodyClass::Sheet.as_str(),
                actual: actual.as_str(),
            }
            .into());
        }
        sheet_roots.push(builder.intern_shell(sheet)?);
    }

    let mut compounds = Vec::with_capacity(compound_ids.len());
    for &compound_id in compound_ids {
        let member_ids = builder.topo.compound(compound_id)?.solids().to_vec();
        let mut members = Vec::with_capacity(member_ids.len());
        for solid in member_ids {
            members.push(builder.intern_solid(solid)?);
        }
        compounds.push(SerCompound { solids: members });
    }

    let journal = serialize_journal(topo, &builder)?;
    let attributes = builder.attributes.map(PendingAttributes::encode);
    let dump = SerializedDocumentV4View {
        version: SHEET_ROOT_FORMAT_VERSION,
        vertices: builder.vertices,
        edges: builder.edges,
        wires: builder.wires,
        faces: builder.faces,
        shells: builder.shells,
        solids: builder.solids,
        solid_roots,
        sheet_roots,
        compounds,
        boundary_authority: SerBoundaryAuthorityView {
            loops: builder.loops,
            coedges: builder.coedges,
            faces: builder.face_loop_authority,
        },
        journal,
        attributes,
    };
    Ok(dump)
}

/// Serializes solid, sheet, wire, and compound roots into a version 5 arena
/// document.
///
/// Wire roots reference the dense wire table directly. The version 3 and 4
/// writers remain separate so their released byte representation stays frozen.
///
/// # Errors
///
/// Returns [`IoError`] if a root is missing, a sheet or wire root has the
/// wrong body class, a referenced entity is missing, or JSON serialization
/// fails.
pub fn serialize_body_document_with_wires(
    topo: &Topology,
    solid_ids: &[SolidId],
    sheet_ids: &[ShellId],
    wire_ids: &[WireId],
    compound_ids: &[CompoundId],
) -> Result<Vec<u8>, IoError> {
    let document = document_v5_view(topo, solid_ids, sheet_ids, wire_ids, compound_ids)?;
    codec::encode_document(&document.parts(), None)
}

/// Gathers the version 5 view of solid, sheet, wire and compound roots.
fn document_v5_view<'a>(
    topo: &'a Topology,
    solid_ids: &[SolidId],
    sheet_ids: &[ShellId],
    wire_ids: &[WireId],
    compound_ids: &[CompoundId],
) -> Result<SerializedDocumentV5View<'a>, IoError> {
    let mut builder = Builder::new(topo);
    let mut solid_roots = Vec::with_capacity(solid_ids.len());
    for &solid in solid_ids {
        solid_roots.push(builder.intern_solid(solid)?);
    }

    let mut sheet_roots = Vec::with_capacity(sheet_ids.len());
    for &sheet in sheet_ids {
        let actual = builder.topo.shell(sheet)?.body_class();
        if actual != BodyClass::Sheet {
            return Err(remus_topology::TopologyError::BodyClassMismatch {
                entity: "sheet root",
                expected: BodyClass::Sheet.as_str(),
                actual: actual.as_str(),
            }
            .into());
        }
        sheet_roots.push(builder.intern_shell(sheet)?);
    }

    let mut wire_roots = Vec::with_capacity(wire_ids.len());
    for &wire in wire_ids {
        let actual = builder.topo.wire(wire)?.body_class();
        if actual != BodyClass::Wire {
            return Err(remus_topology::TopologyError::BodyClassMismatch {
                entity: "wire root",
                expected: BodyClass::Wire.as_str(),
                actual: actual.as_str(),
            }
            .into());
        }
        wire_roots.push(builder.intern_wire(wire)?);
    }

    let mut compounds = Vec::with_capacity(compound_ids.len());
    for &compound_id in compound_ids {
        let member_ids = builder.topo.compound(compound_id)?.solids().to_vec();
        let mut members = Vec::with_capacity(member_ids.len());
        for solid in member_ids {
            members.push(builder.intern_solid(solid)?);
        }
        compounds.push(SerCompound { solids: members });
    }

    let journal = serialize_journal(topo, &builder)?;
    let attributes = builder.attributes.map(PendingAttributes::encode);
    let dump = SerializedDocumentV5View {
        version: WIRE_ROOT_FORMAT_VERSION,
        vertices: builder.vertices,
        edges: builder.edges,
        wires: builder.wires,
        faces: builder.faces,
        shells: builder.shells,
        solids: builder.solids,
        solid_roots,
        sheet_roots,
        wire_roots,
        compounds,
        boundary_authority: SerBoundaryAuthorityView {
            loops: builder.loops,
            coedges: builder.coedges,
            faces: builder.face_loop_authority,
        },
        journal,
        attributes,
    };
    Ok(dump)
}

/// Reconstructs one solid from a version 1, 2, 3, 4, or 5 single-root document.
///
/// All entities are appended to `topo` as fresh ids. Floating-point values are
/// restored byte-for-byte; analytic curves and surfaces are rebuilt by direct
/// field population (no constructor re-derivation), so the parametric frame is
/// preserved exactly. Version 1 documents remain supported permanently.
///
/// # Errors
///
/// Returns [`IoError`] if the buffer is malformed, references an out-of-range
/// local index, or any entity construction fails.
pub fn deserialize_solid(bytes: &[u8], topo: &mut Topology) -> Result<SolidId, IoError> {
    deserialize_solid_with_limits(bytes, topo, ImportLimits::default())
}

/// Reconstruct a solid with explicit hostile-input resource limits.
///
/// Limits are checked before any topology mutation. The encoded byte limit
/// bounds allocations performed by JSON parsing; model-entity limits bound
/// the topology allocations that follow.
///
/// # Errors
///
/// Returns [`IoError::LimitExceeded`] when the encoded dump or any entity
/// collection exceeds the configured budget.
pub fn deserialize_solid_with_limits(
    bytes: &[u8],
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<SolidId, IoError> {
    let document = parse_document(bytes, limits)?;
    if document.solids.len() != 1
        || document.solid_roots.as_slice() != [0]
        || !document.sheet_roots.is_empty()
        || !document.wire_roots.is_empty()
        || !document.compounds.is_empty()
    {
        return Err(IoError::ParseError {
            reason:
                "single-solid deserialization requires exactly one solid root and no sheet, wire, or compound roots"
                    .to_owned(),
        });
    }
    let restored = replay_document(document, topo, limits)?;
    restored
        .solids
        .into_iter()
        .next()
        .ok_or_else(|| index_err("solid", 0))
}

/// Reconstructs explicit solid roots from a version 1, 2, 3, 4, or 5 document.
///
/// Version 1 input produces a one-element vector. Input must not contain
/// sheet, wire, or compound roots; use [`deserialize_document`] for mixed
/// roots.
/// Every entity receives a fresh topology id.
///
/// # Errors
///
/// Returns [`IoError`] if the document is malformed, contains sheet, wire, or
/// compound roots, or reconstruction fails.
pub fn deserialize_solids(bytes: &[u8], topo: &mut Topology) -> Result<Vec<SolidId>, IoError> {
    deserialize_solids_with_limits(bytes, topo, ImportLimits::default())
}

/// Reconstructs solid roots with explicit hostile-input resource limits.
///
/// # Errors
///
/// Returns [`IoError::LimitExceeded`] when the document exceeds a configured
/// budget, or [`IoError::ParseError`] when it contains a non-solid root.
pub fn deserialize_solids_with_limits(
    bytes: &[u8],
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<Vec<SolidId>, IoError> {
    let document = parse_document(bytes, limits)?;
    if !document.sheet_roots.is_empty()
        || !document.wire_roots.is_empty()
        || !document.compounds.is_empty()
    {
        return Err(IoError::ParseError {
            reason: "solid-only deserialization does not accept sheet, wire, or compound roots"
                .to_owned(),
        });
    }
    Ok(replay_document(document, topo, limits)?.solids)
}

/// Reconstructs one standalone sheet root from a version 4 or 5 arena document.
///
/// # Errors
///
/// Returns [`IoError`] if the document is malformed, does not contain exactly
/// one sheet root, contains another root class, or reconstruction fails.
pub fn deserialize_sheet(bytes: &[u8], topo: &mut Topology) -> Result<ShellId, IoError> {
    deserialize_sheet_with_limits(bytes, topo, ImportLimits::default())
}

/// Reconstructs one standalone sheet root with hostile-input resource limits.
///
/// # Errors
///
/// Returns [`IoError::LimitExceeded`] when the document exceeds a configured
/// budget, or another [`IoError`] when the root contract or reconstruction
/// fails.
pub fn deserialize_sheet_with_limits(
    bytes: &[u8],
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<ShellId, IoError> {
    let document = parse_document(bytes, limits)?;
    if document.sheet_roots.len() != 1
        || !document.solid_roots.is_empty()
        || !document.wire_roots.is_empty()
        || !document.compounds.is_empty()
    {
        return Err(IoError::ParseError {
            reason:
                "single-sheet deserialization requires exactly one sheet root and no solid, wire, or compound roots"
                    .to_owned(),
        });
    }
    let restored = replay_document(document, topo, limits)?;
    restored
        .sheets
        .into_iter()
        .next()
        .ok_or_else(|| index_err("shell", 0))
}

/// Reconstructs standalone sheet roots from a version 4 or 5 arena document.
///
/// Root order and duplicates are preserved. Documents with another root class
/// must be loaded through [`deserialize_document`].
///
/// # Errors
///
/// Returns [`IoError`] if the document is malformed, contains another root
/// class, or reconstruction fails.
pub fn deserialize_sheets(bytes: &[u8], topo: &mut Topology) -> Result<Vec<ShellId>, IoError> {
    deserialize_sheets_with_limits(bytes, topo, ImportLimits::default())
}

/// Reconstructs standalone sheet roots with hostile-input resource limits.
///
/// # Errors
///
/// Returns [`IoError::LimitExceeded`] when the document exceeds a configured
/// budget, or [`IoError::ParseError`] when it contains another root class.
pub fn deserialize_sheets_with_limits(
    bytes: &[u8],
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<Vec<ShellId>, IoError> {
    let document = parse_document(bytes, limits)?;
    if !document.solid_roots.is_empty()
        || !document.wire_roots.is_empty()
        || !document.compounds.is_empty()
    {
        return Err(IoError::ParseError {
            reason: "sheet-only deserialization does not accept solid, wire, or compound roots"
                .to_owned(),
        });
    }
    Ok(replay_document(document, topo, limits)?.sheets)
}

/// Reconstructs one standalone wire root from a version 5 arena document.
///
/// # Errors
///
/// Returns [`IoError`] if the document is malformed, does not contain exactly
/// one wire root, contains another root class, or reconstruction fails.
pub fn deserialize_wire(bytes: &[u8], topo: &mut Topology) -> Result<WireId, IoError> {
    deserialize_wire_with_limits(bytes, topo, ImportLimits::default())
}

/// Reconstructs one standalone wire root with hostile-input resource limits.
///
/// # Errors
///
/// Returns [`IoError::LimitExceeded`] when the document exceeds a configured
/// budget, or another [`IoError`] when the root contract or reconstruction
/// fails.
pub fn deserialize_wire_with_limits(
    bytes: &[u8],
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<WireId, IoError> {
    let document = parse_document(bytes, limits)?;
    if document.wire_roots.len() != 1
        || !document.solid_roots.is_empty()
        || !document.sheet_roots.is_empty()
        || !document.compounds.is_empty()
    {
        return Err(IoError::ParseError {
            reason:
                "single-wire deserialization requires exactly one wire root and no solid, sheet, or compound roots"
                    .to_owned(),
        });
    }
    let restored = replay_document(document, topo, limits)?;
    restored
        .wires
        .into_iter()
        .next()
        .ok_or_else(|| index_err("wire", 0))
}

/// Reconstructs standalone wire roots from a version 5 arena document.
///
/// Root order and duplicates are preserved. Documents with another root class
/// must be loaded through [`deserialize_document`].
///
/// # Errors
///
/// Returns [`IoError`] if the document is malformed, contains another root
/// class, or reconstruction fails.
pub fn deserialize_wires(bytes: &[u8], topo: &mut Topology) -> Result<Vec<WireId>, IoError> {
    deserialize_wires_with_limits(bytes, topo, ImportLimits::default())
}

/// Reconstructs standalone wire roots with hostile-input resource limits.
///
/// # Errors
///
/// Returns [`IoError::LimitExceeded`] when the document exceeds a configured
/// budget, or [`IoError::ParseError`] when it contains another root class.
pub fn deserialize_wires_with_limits(
    bytes: &[u8],
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<Vec<WireId>, IoError> {
    let document = parse_document(bytes, limits)?;
    if !document.solid_roots.is_empty()
        || !document.sheet_roots.is_empty()
        || !document.compounds.is_empty()
    {
        return Err(IoError::ParseError {
            reason: "wire-only deserialization does not accept solid, sheet, or compound roots"
                .to_owned(),
        });
    }
    Ok(replay_document(document, topo, limits)?.wires)
}

/// Reconstructs solid, sheet, wire, and compound roots from a version 1, 2, 3,
/// 4, or 5 arena document.
///
/// Version 1 input is represented as one solid root and no other root classes.
/// All restored topology entities receive fresh ids.
/// Imported history is appended with operation ids offset by the destination
/// journal's `next_op` counter after preserving any preceding history gap.
/// Source-document persistent references are not automatically rebased; existing
/// destination references retain their ids.
///
/// # Errors
///
/// Returns [`IoError`] if the document is malformed, exceeds default resource
/// limits, references an out-of-range local index, or reconstruction fails.
pub fn deserialize_document(
    bytes: &[u8],
    topo: &mut Topology,
) -> Result<DeserializedDocument, IoError> {
    deserialize_document_with_limits(bytes, topo, ImportLimits::default())
}

/// Reconstructs solid, sheet, wire, and compound roots with explicit
/// hostile-input limits.
///
/// Limits are checked before any topology mutation. The encoded byte limit
/// bounds allocations performed by JSON parsing; model-entity limits bound
/// the topology allocations that follow.
///
/// # Errors
///
/// Returns [`IoError::LimitExceeded`] when the document exceeds a configured
/// budget, or another [`IoError`] when parsing or reconstruction fails.
pub fn deserialize_document_with_limits(
    bytes: &[u8],
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<DeserializedDocument, IoError> {
    let document = parse_document(bytes, limits)?;
    replay_document(document, topo, limits)
}

/// Parses an arena document with the hand-written [`codec`], which matches
/// the former `serde_json` reader exactly (see its module docs).
fn parse_document(bytes: &[u8], limits: ImportLimits) -> Result<ParsedDocument, IoError> {
    codec::parse_document(bytes, limits)
}

fn check_document_limits(document: &ParsedDocument, limits: ImportLimits) -> Result<(), IoError> {
    let wire_edge_refs = checked_reference_count(
        "arena wire edge references",
        document.wires.iter().map(|wire| wire.edges.len()),
        limits.max_model_entities,
    )?;
    let shell_face_refs = checked_reference_count(
        "arena shell face references",
        document.shells.iter().map(|shell| shell.faces.len()),
        limits.max_model_entities,
    )?;
    let face_inner_wire_refs = checked_reference_count(
        "arena face inner wire references",
        document.faces.iter().map(|face| face.inner_wires.len()),
        limits.max_model_entities,
    )?;
    for (resource, count) in [
        ("arena wire edge references", wire_edge_refs),
        ("arena shell face references", shell_face_refs),
        ("arena face inner wire references", face_inner_wire_refs),
    ] {
        ensure_limit(resource, count, limits.max_model_entities)?;
    }
    let (loop_count, coedge_count, face_authority_count) = document
        .boundary_authority
        .as_ref()
        .map_or((0, 0, 0), |authority| {
            (
                authority.loops.len(),
                authority.coedges.len(),
                authority.faces.len(),
            )
        });
    let loop_coedge_refs = checked_reference_count(
        "arena loop coedge references",
        document.boundary_authority.iter().flat_map(|authority| {
            authority
                .loops
                .iter()
                .map(|boundary_loop| boundary_loop.coedges.len())
        }),
        limits.max_model_entities,
    )?;
    let face_loop_refs = checked_reference_count(
        "arena face loop references",
        document.boundary_authority.iter().flat_map(|authority| {
            authority
                .faces
                .iter()
                .map(|face| face.inner_loops.len().saturating_add(1))
        }),
        limits.max_model_entities,
    )?;
    let inner_shell_refs = checked_reference_count(
        "arena inner shell references",
        document.solids.iter().map(|solid| solid.inner_shells.len()),
        limits.max_model_entities,
    )?;
    let compound_refs = checked_reference_count(
        "arena compound solid references",
        document
            .compounds
            .iter()
            .map(|compound| compound.solids.len()),
        limits.max_model_entities,
    )?;
    for (resource, actual) in [
        ("arena vertices", document.vertices.len()),
        ("arena edges", document.edges.len()),
        ("arena wires", document.wires.len()),
        ("arena faces", document.faces.len()),
        ("arena shells", document.shells.len()),
        ("arena solids", document.solids.len()),
        ("arena solid roots", document.solid_roots.len()),
        ("arena sheet roots", document.sheet_roots.len()),
        ("arena wire roots", document.wire_roots.len()),
        ("arena compounds", document.compounds.len()),
        ("arena inner shell references", inner_shell_refs),
        ("arena compound solid references", compound_refs),
        ("arena pcurves", document.pcurves.len()),
        ("arena loops", loop_count),
        ("arena coedges", coedge_count),
        ("arena face loop authority", face_authority_count),
        ("arena loop coedge references", loop_coedge_refs),
        ("arena face loop references", face_loop_refs),
    ] {
        ensure_limit(resource, actual, limits.max_model_entities)?;
    }
    let total_entities = checked_reference_count(
        "arena total entities",
        [
            document.vertices.len(),
            document.edges.len(),
            document.wires.len(),
            document.faces.len(),
            document.shells.len(),
            document.solids.len(),
            document.compounds.len(),
            document.pcurves.len(),
            loop_count,
            coedge_count,
        ],
        limits.max_model_entities,
    )?;
    ensure_limit(
        "arena total entities",
        total_entities,
        limits.max_model_entities,
    )?;

    for &index in &document.solid_roots {
        if index >= document.solids.len() {
            return Err(index_err("solid", index));
        }
    }
    for &index in &document.sheet_roots {
        if index >= document.shells.len() {
            return Err(index_err("shell", index));
        }
    }
    for &index in &document.wire_roots {
        if index >= document.wires.len() {
            return Err(index_err("wire", index));
        }
    }
    for compound in &document.compounds {
        for &index in &compound.solids {
            if index >= document.solids.len() {
                return Err(index_err("solid", index));
            }
        }
    }
    Ok(())
}

fn checked_reference_count(
    resource: &'static str,
    counts: impl IntoIterator<Item = usize>,
    limit: usize,
) -> Result<usize, IoError> {
    counts.into_iter().try_fold(0_usize, |total, count| {
        total.checked_add(count).ok_or(IoError::LimitExceeded {
            resource,
            limit,
            actual: usize::MAX,
        })
    })
}

/// Serializes the history of the document's entities (RFC 0003, Stage 5):
/// the journal's lineage closure over them, never the whole session's
/// journal, so re-importing a document cannot duplicate unrelated history.
/// Live-index arena keys are remapped to this document's dense local
/// indices. Entities outside the document keep their kind with no local
/// index, so anchor output ordering stays replay-stable. Documents whose
/// entities no entry mentions carry no journal.
fn serialize_journal(
    topo: &Topology,
    builder: &Builder<'_>,
) -> Result<Option<SerJournal>, IoError> {
    use remus_topology::journal::{EntityKey, EntityKind, EventSnapshot, PayloadSnapshot};

    let local = |key: EntityKey| match key.kind {
        EntityKind::Vertex => builder.vertex_map.get(&key.index).copied(),
        EntityKind::Edge => builder.edge_map.get(&key.index).copied(),
        EntityKind::Face => builder.face_map.get(&key.index).copied(),
    };
    let mut snapshot = topo.journal().lineage_snapshot(|key| local(key).is_some());
    if snapshot.entries.is_empty() {
        return Ok(None);
    }
    encode_pending_journal_gap(topo, &mut snapshot)?;
    let index = snapshot
        .index
        .into_iter()
        .map(|(ordinal, key)| SerJournalIndexEntry {
            ordinal,
            kind: key.kind.as_str().to_owned(),
            local: local(key),
        })
        .collect();
    let entries = snapshot
        .entries
        .into_iter()
        .map(|entry| SerJournalEntry {
            op: entry.op,
            kind: entry.kind,
            payload: match entry.payload {
                PayloadSnapshot::Evolution {
                    construction,
                    scope,
                    events,
                } => SerJournalPayload::Evolution {
                    construction,
                    scope,
                    events: events
                        .into_iter()
                        .map(|(subject, event)| {
                            let event = match event {
                                EventSnapshot::Preserved { from } => {
                                    SerJournalEvent::Preserved { from }
                                }
                                EventSnapshot::Modified { from } => {
                                    SerJournalEvent::Modified { from }
                                }
                                EventSnapshot::Generated { sources } => {
                                    SerJournalEvent::Generated { sources }
                                }
                                EventSnapshot::Merged { from } => SerJournalEvent::Merged { from },
                                EventSnapshot::Deleted => SerJournalEvent::Deleted,
                                EventSnapshot::Unresolved { candidates } => {
                                    SerJournalEvent::Unresolved { candidates }
                                }
                            };
                            (subject, event)
                        })
                        .collect(),
                },
                PayloadSnapshot::Barrier { affected } => SerJournalPayload::Barrier { affected },
                PayloadSnapshot::GlobalBarrier => SerJournalPayload::GlobalBarrier,
            },
        })
        .collect();
    Ok(Some(SerJournal {
        next_op: snapshot.next_op,
        next_ordinal: snapshot.next_ordinal,
        index,
        entries,
    }))
}

/// Preserve an unjournaled source tail as a barrier in the document only.
/// Session-local ticks are intentionally omitted from the wire format, so a
/// clean replay would otherwise turn a stale source reference into a binding.
/// The next operation ID is reserved in this snapshot without mutating the
/// source. Appending the document scopes its global barrier to imported
/// ordinals, preserving unrelated destination references.
fn encode_pending_journal_gap(
    topo: &Topology,
    snapshot: &mut remus_topology::journal::JournalSnapshot,
) -> Result<(), IoError> {
    use remus_topology::journal::{EntrySnapshot, PayloadSnapshot, UNJOURNALED_MUTATIONS};

    if topo
        .journal()
        .entries()
        .last()
        .is_some_and(|entry| entry.ticks_after() != topo.mutation_ticks())
    {
        let op = snapshot.next_op;
        snapshot.next_op = op.checked_add(1).ok_or_else(|| IoError::InvalidTopology {
            reason:
                "arena journal operation counter cannot reserve an unjournaled-mutation barrier"
                    .into(),
        })?;
        snapshot.entries.push(EntrySnapshot {
            op,
            kind: UNJOURNALED_MUTATIONS.into(),
            payload: PayloadSnapshot::GlobalBarrier,
        });
    }
    Ok(())
}

#[cfg(test)]
std::thread_local! {
    static ENCODED_ATTRIBUTES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Own the attribute after all roots and their journal have been checked.
fn encode_attributes(
    attributes: &remus_topology::attributes::EntityAttributes,
) -> SerEntityAttributes {
    #[cfg(test)]
    ENCODED_ATTRIBUTES.with(|count| count.set(count.get() + 1));
    SerEntityAttributes {
        name: attributes.name.clone(),
        color: attributes.color.map(|c| (c.r(), c.g(), c.b())),
    }
}

fn replay_document(
    document: ParsedDocument,
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<DeserializedDocument, IoError> {
    // Replay against a snapshot so every parse/validation/construction error
    // leaves the caller's live topology untouched.  Committing with one move
    // also preserves the fresh ids allocated relative to the existing arenas.
    let mut staged = topo.clone();
    let restored = replay_document_into(document, &mut staged, limits)?;
    *topo = staged;
    Ok(restored)
}

fn replay_document_into(
    document: ParsedDocument,
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<DeserializedDocument, IoError> {
    let ParsedDocument {
        vertices,
        edges,
        wires,
        faces,
        shells,
        solids,
        solid_roots,
        sheet_roots,
        wire_roots,
        compounds,
        pcurves,
        boundary_authority,
        journal,
        attributes,
    } = document;

    // Import is an append of independent topology. Preserve genuine gaps that
    // preceded it, but do not let its own allocations masquerade as an
    // unjournaled edit of existing entities when history is installed below.
    let _ = topo.journal_begin("arena_import");
    let destination_journal = topo.journal().snapshot();
    check_arena_journal_append_budget(&destination_journal, journal.as_ref(), limits)?;

    for (index, pcurve) in pcurves.iter().enumerate() {
        validate_arena_pcurve(
            &pcurve.curve,
            pcurve.t_start,
            pcurve.t_end,
            &format!("legacy pcurve {index}"),
        )?;
    }

    for (index, vertex) in vertices.iter().enumerate() {
        validate_arena_point(vertex.point, &format!("vertex {index}"))?;
        validate_arena_tolerance(vertex.tolerance, "vertex", index)?;
    }

    let mut vertex_ids = Vec::with_capacity(vertices.len());
    for v in &vertices {
        vertex_ids.push(topo.add_vertex(Vertex::new(v.point, v.tolerance)));
    }

    let mut edge_ids = Vec::with_capacity(edges.len());
    for (index, e) in edges.into_iter().enumerate() {
        let start = *vertex_ids
            .get(e.start)
            .ok_or_else(|| index_err("vertex", e.start))?;
        let end = *vertex_ids
            .get(e.end)
            .ok_or_else(|| index_err("vertex", e.end))?;
        let start_vertex = vertices
            .get(e.start)
            .ok_or_else(|| index_err("vertex", e.start))?;
        let end_vertex = vertices
            .get(e.end)
            .ok_or_else(|| index_err("vertex", e.end))?;
        if let Some(tolerance) = e.tolerance {
            validate_arena_tolerance(tolerance, "edge", index)?;
        }
        if let SerEdgeCurve::NurbsCurve(curve) = &e.curve {
            curve.validate().map_err(|err| IoError::ParseError {
                reason: format!("invalid arena NURBS curve: {err}"),
            })?;
        }
        let curve = e.curve.into_curve().ok_or_else(|| {
            arena_edge_error(
                index,
                "perpendicular cylinder section carriers have no topology variant in this build",
            )
        })?;
        if let Some(defect) = curve_carrier_defect(&curve) {
            return Err(IoError::ParseError {
                reason: analytic_carrier_error(
                    format_args!("arena edge {index}"),
                    curve.type_tag(),
                    defect,
                ),
            });
        }
        let trim = legacy_arena_edge_trim_adapter(
            index,
            &curve,
            e.trim,
            start == end,
            start_vertex.point,
            end_vertex.point,
            start_vertex.tolerance,
            end_vertex.tolerance,
            e.tolerance,
        )?;
        edge_ids.push(topo.add_edge({
            let mut restored = Edge::with_tolerance(start, end, curve, e.tolerance);
            restored.set_trim(trim);
            restored
        }));
    }

    let mut wire_ids = Vec::with_capacity(wires.len());
    for w in wires {
        let mut oriented = Vec::with_capacity(w.edges.len());
        for oe in w.edges {
            let edge = *edge_ids
                .get(oe.edge)
                .ok_or_else(|| index_err("edge", oe.edge))?;
            oriented.push(OrientedEdge::new(edge, oe.forward));
        }
        let body_class = w.body_class.map_or(BodyClass::Wire, BodyClass::from);
        let wire = topo.add_wire(Wire::new(oriented, w.closed)?);
        topo.set_wire_body_class(wire, body_class)?;
        wire_ids.push(wire);
    }

    let restored_wires = wire_roots
        .into_iter()
        .map(|index| {
            let wire = wire_ids
                .get(index)
                .copied()
                .ok_or_else(|| index_err("wire", index))?;
            let actual = topo.wire(wire)?.body_class();
            if actual != BodyClass::Wire {
                return Err(IoError::from(
                    remus_topology::TopologyError::BodyClassMismatch {
                        entity: "wire root",
                        expected: BodyClass::Wire.as_str(),
                        actual: actual.as_str(),
                    },
                ));
            }
            Ok(wire)
        })
        .collect::<Result<Vec<_>, IoError>>()?;

    let mut face_ids = Vec::with_capacity(faces.len());
    for (index, f) in faces.into_iter().enumerate() {
        let outer = *wire_ids
            .get(f.outer_wire)
            .ok_or_else(|| index_err("wire", f.outer_wire))?;
        let mut inner = Vec::with_capacity(f.inner_wires.len());
        for iw in f.inner_wires {
            inner.push(*wire_ids.get(iw).ok_or_else(|| index_err("wire", iw))?);
        }
        if let SerFaceSurface::Nurbs(surface) = &f.surface {
            surface.validate().map_err(|err| IoError::ParseError {
                reason: format!("invalid arena NURBS surface: {err}"),
            })?;
        }
        let surface = f.surface.into_surface();
        if let Some(defect) = surface_carrier_defect(&surface) {
            return Err(IoError::ParseError {
                reason: analytic_carrier_error(
                    format_args!("arena face {index}"),
                    surface.type_tag(),
                    defect,
                ),
            });
        }
        let mut face = Face::new(outer, inner, surface);
        face.set_reversed(f.reversed);
        face_ids.push(topo.add_face(face));
    }

    if let Some(authority) = boundary_authority {
        replay_boundary_authority(authority, topo, &edge_ids, &face_ids)?;
    }

    let mut shell_ids = Vec::with_capacity(shells.len());
    for s in shells {
        let mut faces = Vec::with_capacity(s.faces.len());
        for fid in s.faces {
            faces.push(*face_ids.get(fid).ok_or_else(|| index_err("face", fid))?);
        }
        let body_class = s.body_class.map_or(BodyClass::Solid, BodyClass::from);
        let shell = if faces.is_empty() {
            Shell::empty()
        } else {
            Shell::new(faces)?
        };
        let shell = topo.add_shell(shell);
        topo.set_shell_body_class(shell, body_class)?;
        shell_ids.push(shell);
    }

    let restored_sheets = sheet_roots
        .into_iter()
        .map(|index| {
            let sheet = shell_ids
                .get(index)
                .copied()
                .ok_or_else(|| index_err("shell", index))?;
            let actual = topo.shell(sheet)?.body_class();
            if actual != BodyClass::Sheet {
                return Err(IoError::from(
                    remus_topology::TopologyError::BodyClassMismatch {
                        entity: "sheet root",
                        expected: BodyClass::Sheet.as_str(),
                        actual: actual.as_str(),
                    },
                ));
            }
            Ok(sheet)
        })
        .collect::<Result<Vec<_>, IoError>>()?;

    for pc in pcurves {
        let edge = *edge_ids
            .get(pc.edge)
            .ok_or_else(|| index_err("edge", pc.edge))?;
        let face = *face_ids
            .get(pc.face)
            .ok_or_else(|| index_err("face", pc.face))?;
        let pcurve = PCurve::new(pc.curve, pc.t_start, pc.t_end);
        match pc.forward {
            Some(forward) => topo.set_pcurve_oriented(edge, face, forward, pcurve)?,
            // Pre-orientation document: resolve the use from the wires.
            // Such files cannot hold two branches for one (edge, face), so
            // the resolved set cannot be ambiguous unless the file also has
            // a seam wire; attach to the forward branch in that case.
            None => {
                if topo.set_pcurve(edge, face, pcurve.clone()).is_err() {
                    topo.set_pcurve_oriented(edge, face, true, pcurve)?;
                }
            }
        }
    }

    let mut solid_ids = Vec::with_capacity(solids.len());
    for solid in solids {
        let outer = *shell_ids
            .get(solid.outer_shell)
            .ok_or_else(|| index_err("shell", solid.outer_shell))?;
        let inner = solid
            .inner_shells
            .iter()
            .map(|&index| {
                shell_ids
                    .get(index)
                    .copied()
                    .ok_or_else(|| index_err("shell", index))
            })
            .collect::<Result<Vec<_>, _>>()?;
        for shell in std::iter::once(outer).chain(inner.iter().copied()) {
            let actual = topo.shell(shell)?.body_class();
            if actual != BodyClass::Solid {
                return Err(remus_topology::TopologyError::BodyClassMismatch {
                    entity: "solid shell",
                    expected: BodyClass::Solid.as_str(),
                    actual: actual.as_str(),
                }
                .into());
            }
        }
        solid_ids.push(topo.add_solid(Solid::new(outer, inner)));
    }

    let restored_solids = solid_roots
        .into_iter()
        .map(|index| {
            solid_ids
                .get(index)
                .copied()
                .ok_or_else(|| index_err("solid", index))
        })
        .collect::<Result<Vec<_>, _>>()?;

    let mut restored_compounds = Vec::with_capacity(compounds.len());
    for compound in compounds {
        let members = compound
            .solids
            .into_iter()
            .map(|index| {
                solid_ids
                    .get(index)
                    .copied()
                    .ok_or_else(|| index_err("solid", index))
            })
            .collect::<Result<Vec<_>, _>>()?;
        restored_compounds.push(topo.add_compound(Compound::new(members)));
    }

    if let Some(attributes) = attributes {
        for (local, encoded) in attributes.faces {
            let face = *face_ids
                .get(local)
                .ok_or_else(|| index_err("face", local))?;
            topo.set_face_attributes(face, decode_attributes(encoded)?)
                .map_err(IoError::from)?;
        }
        for (local, encoded) in attributes.solids {
            let solid = *solid_ids
                .get(local)
                .ok_or_else(|| index_err("solid", local))?;
            topo.set_solid_attributes(solid, decode_attributes(encoded)?)
                .map_err(IoError::from)?;
        }
    }

    if let Some(journal) = journal {
        let restored = restore_journal(journal, &vertex_ids, &edge_ids, &face_ids)?;
        topo.load_journal(append_arena_journal(destination_journal, restored)?);
    } else if destination_journal.next_op != 0 || destination_journal.next_ordinal != 0 {
        // Translator documents commonly have no history. Their new geometry
        // still must not sever references to unrelated destination entities.
        topo.load_journal(journal_from_snapshot(destination_journal)?);
    }

    Ok(DeserializedDocument {
        solids: restored_solids,
        sheets: restored_sheets,
        wires: restored_wires,
        compounds: restored_compounds,
    })
}

fn replay_boundary_authority(
    authority: SerBoundaryAuthority,
    topo: &mut Topology,
    edge_ids: &[EdgeId],
    face_ids: &[remus_topology::face::FaceId],
) -> Result<(), IoError> {
    if authority.faces.len() != face_ids.len() {
        return Err(IoError::ParseError {
            reason: format!(
                "arena v3 has {} face boundary records for {} faces",
                authority.faces.len(),
                face_ids.len()
            ),
        });
    }

    let mut restored_loops = vec![None; authority.loops.len()];
    let mut restored_coedges = vec![None; authority.coedges.len()];
    for (face_index, face_authority) in authority.faces.iter().enumerate() {
        let face_id = face_ids[face_index];
        let actual_loops = topo
            .loops_of_face(face_id)
            .ok_or_else(|| IoError::ParseError {
                reason: format!("arena v3 face {face_index} has no restored boundary loops"),
            })?
            .to_vec();
        let mut serialized_loops = Vec::with_capacity(1 + face_authority.inner_loops.len());
        serialized_loops.push(face_authority.outer_loop);
        serialized_loops.extend(face_authority.inner_loops.iter().copied());
        if actual_loops.len() != serialized_loops.len() {
            return Err(IoError::ParseError {
                reason: format!(
                    "arena v3 face {face_index} declares {} loops but its wire facade restores {}",
                    serialized_loops.len(),
                    actual_loops.len()
                ),
            });
        }

        for (serialized_loop_index, actual_loop_id) in
            serialized_loops.into_iter().zip(actual_loops)
        {
            let serialized_loop = authority
                .loops
                .get(serialized_loop_index)
                .ok_or_else(|| index_err("loop", serialized_loop_index))?;
            if restored_loops[serialized_loop_index]
                .replace(actual_loop_id)
                .is_some()
            {
                return Err(IoError::ParseError {
                    reason: format!(
                        "arena v3 loop index {serialized_loop_index} is used by more than one face boundary"
                    ),
                });
            }
            let actual_loop = topo.face_loop(actual_loop_id)?;
            if actual_loop.face() != face_id || actual_loop.is_closed() != serialized_loop.closed {
                return Err(IoError::ParseError {
                    reason: format!(
                        "arena v3 loop index {serialized_loop_index} disagrees with its restored face or closure"
                    ),
                });
            }
            let actual_coedges = actual_loop.coedges().to_vec();
            if actual_coedges.len() != serialized_loop.coedges.len() {
                return Err(IoError::ParseError {
                    reason: format!(
                        "arena v3 loop index {serialized_loop_index} declares {} coedges but its wire facade restores {}",
                        serialized_loop.coedges.len(),
                        actual_coedges.len()
                    ),
                });
            }

            for (&serialized_coedge_index, actual_coedge_id) in
                serialized_loop.coedges.iter().zip(actual_coedges)
            {
                let serialized_coedge = authority
                    .coedges
                    .get(serialized_coedge_index)
                    .ok_or_else(|| index_err("coedge", serialized_coedge_index))?;
                if restored_coedges[serialized_coedge_index]
                    .replace(actual_coedge_id)
                    .is_some()
                {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "arena v3 coedge index {serialized_coedge_index} is used by more than one loop"
                        ),
                    });
                }
                let expected_edge = *edge_ids
                    .get(serialized_coedge.edge)
                    .ok_or_else(|| index_err("edge", serialized_coedge.edge))?;
                let actual_coedge = topo.coedge(actual_coedge_id)?;
                if actual_coedge.edge() != expected_edge
                    || actual_coedge.is_forward() != serialized_coedge.forward
                    || actual_coedge.parent_loop() != actual_loop_id
                {
                    return Err(IoError::ParseError {
                        reason: format!(
                            "arena v3 coedge index {serialized_coedge_index} disagrees with its restored wire use"
                        ),
                    });
                }
                topo.set_coedge_periodic_winding(
                    actual_coedge_id,
                    remus_topology::PeriodicWinding::new(
                        serialized_coedge.periodic_winding[0],
                        serialized_coedge.periodic_winding[1],
                    ),
                )?;
                if let Some(pcurve) = &serialized_coedge.pcurve {
                    validate_arena_pcurve(
                        &pcurve.curve,
                        pcurve.t_start,
                        pcurve.t_end,
                        &format!("arena v3 coedge index {serialized_coedge_index} pcurve"),
                    )?;
                    topo.set_coedge_pcurve(
                        actual_coedge_id,
                        PCurve::new(pcurve.curve.clone(), pcurve.t_start, pcurve.t_end),
                    )?;
                }
            }
        }
    }

    if let Some(index) = restored_loops.iter().position(Option::is_none) {
        return Err(IoError::ParseError {
            reason: format!("arena v3 loop index {index} is not owned by any face"),
        });
    }
    if let Some(index) = restored_coedges.iter().position(Option::is_none) {
        return Err(IoError::ParseError {
            reason: format!("arena v3 coedge index {index} is not owned by any loop"),
        });
    }
    Ok(())
}

fn validate_arena_pcurve(
    curve: &Curve2D,
    t_start: f64,
    t_end: f64,
    context: &str,
) -> Result<(), IoError> {
    let finite_point =
        |point: remus_math::vec::Point2| point.0.iter().all(|value| value.is_finite());
    let finite_vec = |vector: remus_math::vec::Vec2| vector.0.iter().all(|value| value.is_finite());
    let valid_definition = match curve {
        Curve2D::Line(line) => {
            finite_point(line.origin())
                && finite_vec(line.direction())
                && line.direction().length_squared().is_finite()
                && line.direction().length_squared() > 0.0
        }
        Curve2D::Circle(circle) => {
            finite_point(circle.center()) && circle.radius().is_finite() && circle.radius() > 0.0
        }
        Curve2D::Ellipse(ellipse) => {
            finite_point(ellipse.center())
                && ellipse.semi_major().is_finite()
                && ellipse.semi_major() > 0.0
                && ellipse.semi_minor().is_finite()
                && ellipse.semi_minor() > 0.0
                && ellipse.semi_minor() <= ellipse.semi_major()
                && ellipse.rotation().is_finite()
        }
        Curve2D::Nurbs(nurbs) => {
            let control_points = nurbs.control_points();
            let knots = nurbs.knots();
            let weights = nurbs.weights();
            !control_points.is_empty()
                && nurbs.degree() < control_points.len()
                && knots.len()
                    == control_points
                        .len()
                        .saturating_add(nurbs.degree())
                        .saturating_add(1)
                && weights.len() == control_points.len()
                && control_points.iter().copied().all(finite_point)
                && knots.iter().all(|value| value.is_finite())
                && knots.windows(2).all(|pair| pair[0] <= pair[1])
                && weights
                    .iter()
                    .all(|value| value.is_finite() && *value > 0.0)
                && {
                    let domain = nurbs.domain();
                    let lower = t_start.min(t_end);
                    let upper = t_start.max(t_end);
                    domain.0.is_finite()
                        && domain.1.is_finite()
                        && domain.0 < domain.1
                        && lower >= domain.0
                        && upper <= domain.1
                }
        }
    };
    if !t_start.is_finite() || !t_end.is_finite() || !valid_definition {
        return Err(IoError::ParseError {
            reason: format!("{context} has an invalid definition or parameter range"),
        });
    }
    let midpoint = 0.5f64.mul_add(t_end - t_start, t_start);
    if [t_start, midpoint, t_end].into_iter().any(|parameter| {
        !finite_point(curve.evaluate(parameter)) || !finite_vec(curve.tangent(parameter))
    }) {
        return Err(IoError::ParseError {
            reason: format!("{context} evaluates to non-finite geometry"),
        });
    }
    Ok(())
}

/// Import-only compatibility boundary for arena documents written before
/// non-linear edges carried explicit parameter authority.
#[allow(clippy::too_many_arguments)]
fn legacy_arena_edge_trim_adapter(
    edge_index: usize,
    curve: &EdgeCurve,
    stored_trim: Option<(f64, f64)>,
    closed: bool,
    start: Point3,
    end: Point3,
    start_tolerance: f64,
    end_tolerance: f64,
    edge_tolerance: Option<f64>,
) -> Result<Option<(f64, f64)>, IoError> {
    if matches!(curve, EdgeCurve::Line) {
        if let Some((trim_start, trim_end)) = stored_trim
            && (!trim_start.is_finite() || !trim_end.is_finite())
        {
            return Err(arena_edge_error(
                edge_index,
                "a line carried a non-finite legacy trim",
            ));
        }
        return Ok(None);
    }

    let tolerance = edge_tolerance.unwrap_or_else(|| start_tolerance.max(end_tolerance));
    let trim = match stored_trim {
        Some(trim) => trim,
        None => reconstruct_legacy_arena_trim(edge_index, curve, closed, start, end, tolerance)?,
    };

    let mut scratch = Topology::new();
    let scratch_start = scratch.add_vertex(Vertex::new(start, start_tolerance));
    let scratch_end = if closed {
        scratch_start
    } else {
        scratch.add_vertex(Vertex::new(end, end_tolerance))
    };
    let mut candidate =
        Edge::with_tolerance(scratch_start, scratch_end, curve.clone(), edge_tolerance);
    candidate.set_trim(Some(trim));
    let authority = candidate.strict_domain().map_err(|error| {
        arena_edge_error(
            edge_index,
            &format!("invalid parameter authority {trim:?}: {error}"),
        )
    })?;
    certify_arena_edge_authority(edge_index, curve, authority, start, end, tolerance)?;
    Ok(Some(authority))
}

fn reconstruct_legacy_arena_trim(
    edge_index: usize,
    curve: &EdgeCurve,
    closed: bool,
    start: Point3,
    end: Point3,
    tolerance: f64,
) -> Result<(f64, f64), IoError> {
    let trim = match curve {
        EdgeCurve::Line => return Ok((0.0, 1.0)),
        EdgeCurve::Circle(circle) => {
            legacy_periodic_trim(circle.project(start), circle.project(end), closed)
        }
        EdgeCurve::Ellipse(ellipse) => {
            legacy_periodic_trim(ellipse.project(start), ellipse.project(end), closed)
        }
        EdgeCurve::Hyperbola(hyperbola) => (hyperbola.project(start), hyperbola.project(end)),
        EdgeCurve::Parabola(parabola) => (parabola.project(start), parabola.project(end)),
        // No legacy document can hold one.
        EdgeCurve::PerpendicularCylinderSection(_) => {
            return Err(arena_edge_error(
                edge_index,
                "a perpendicular cylinder section edge has no legacy trim",
            ));
        }
        EdgeCurve::NurbsCurve(nurbs) => {
            legacy_nurbs_trim(edge_index, nurbs, closed, start, end, tolerance)?
        }
    };
    if !trim.0.is_finite() || !trim.1.is_finite() {
        return Err(arena_edge_error(
            edge_index,
            "legacy endpoint reconstruction produced a non-finite range",
        ));
    }
    Ok(trim)
}

fn legacy_periodic_trim(start: f64, end: f64, closed: bool) -> (f64, f64) {
    let span = if closed {
        std::f64::consts::TAU
    } else {
        let projected = (end - start).rem_euclid(std::f64::consts::TAU);
        if projected <= 4.0 * f64::EPSILON * std::f64::consts::TAU {
            std::f64::consts::TAU
        } else {
            projected
        }
    };
    (start, start + span)
}

fn legacy_nurbs_trim(
    edge_index: usize,
    curve: &NurbsCurve,
    closed: bool,
    start: Point3,
    end: Point3,
    tolerance: f64,
) -> Result<(f64, f64), IoError> {
    let domain = curve.domain();
    let natural_start = curve.evaluate(domain.0);
    let natural_end = curve.evaluate(domain.1);
    let forward = [
        (natural_start - start).length(),
        (natural_end - end).length(),
    ];
    let reverse = [
        (natural_end - start).length(),
        (natural_start - end).length(),
    ];
    let forward_matches = residuals_within(forward, tolerance);
    let reverse_matches = residuals_within(reverse, tolerance);
    if forward_matches && !reverse_matches {
        return Ok(domain);
    }
    if reverse_matches && !forward_matches {
        return Ok((domain.1, domain.0));
    }
    if closed && forward_matches && reverse_matches {
        return Ok(domain);
    }
    if let (Some(trim_start), Some(trim_end)) = (
        monotone_nurbs_parameter(curve, start, tolerance),
        monotone_nurbs_parameter(curve, end, tolerance),
    ) && trim_start.partial_cmp(&trim_end) != Some(std::cmp::Ordering::Equal)
    {
        return Ok((trim_start, trim_end));
    }
    Err(arena_edge_error(
        edge_index,
        "legacy NURBS endpoints do not uniquely establish a parameter range",
    ))
}

fn monotone_nurbs_parameter(curve: &NurbsCurve, point: Point3, tolerance: f64) -> Option<f64> {
    let first_weight = *curve.weights().first()?;
    if !first_weight.is_finite()
        || first_weight <= 0.0
        || curve
            .weights()
            .iter()
            .any(|weight| weight.to_bits() != first_weight.to_bits())
    {
        return None;
    }
    let coordinates = [
        (|point: Point3| point.x()) as fn(Point3) -> f64,
        (|point: Point3| point.y()) as fn(Point3) -> f64,
        (|point: Point3| point.z()) as fn(Point3) -> f64,
    ];
    let coordinate = coordinates.into_iter().find(|coordinate| {
        let control_points = curve.control_points();
        control_points
            .windows(2)
            .all(|pair| coordinate(pair[1]) > coordinate(pair[0]))
            || control_points
                .windows(2)
                .all(|pair| coordinate(pair[1]) < coordinate(pair[0]))
    })?;
    let (mut low, mut high) = curve.domain();
    let mut low_value = coordinate(curve.evaluate(low));
    let high_value = coordinate(curve.evaluate(high));
    let target = coordinate(point);
    if !low_value.is_finite() || !high_value.is_finite() || !target.is_finite() {
        return None;
    }
    let increasing = high_value > low_value;
    if increasing {
        if target < low_value {
            return (low_value - target <= tolerance).then_some(low);
        }
        if target > high_value {
            return (target - high_value <= tolerance).then_some(high);
        }
    } else {
        if target > low_value {
            return (target - low_value <= tolerance).then_some(low);
        }
        if target < high_value {
            return (high_value - target <= tolerance).then_some(high);
        }
    }
    for _ in 0..96 {
        let middle = f64::midpoint(low, high);
        if middle.to_bits() == low.to_bits() || middle.to_bits() == high.to_bits() {
            break;
        }
        let middle_value = coordinate(curve.evaluate(middle));
        if !middle_value.is_finite() {
            return None;
        }
        if (middle_value < target) == increasing {
            low = middle;
            low_value = middle_value;
        } else {
            high = middle;
        }
    }
    let low_error = (low_value - target).abs();
    let high_error = (coordinate(curve.evaluate(high)) - target).abs();
    Some(if low_error <= high_error { low } else { high })
}

fn residuals_within(residuals: [f64; 2], tolerance: f64) -> bool {
    residuals
        .into_iter()
        .all(|residual| residual.is_finite() && residual <= tolerance)
}

fn certify_arena_edge_authority(
    edge_index: usize,
    curve: &EdgeCurve,
    trim: (f64, f64),
    start: Point3,
    end: Point3,
    tolerance: f64,
) -> Result<(), IoError> {
    for (label, parameter, expected) in [("start", trim.0, start), ("end", trim.1, end)] {
        let actual = curve.evaluate_with_endpoints(parameter, start, end);
        validate_arena_point(actual, &format!("edge {edge_index} {label} evaluation"))?;
        let residual = (actual - expected).length();
        if !residual.is_finite() || residual > tolerance {
            return Err(arena_edge_error(
                edge_index,
                &format!("{label} residual {residual} exceeds effective tolerance {tolerance}"),
            ));
        }
    }
    let midpoint = f64::midpoint(trim.0, trim.1);
    validate_arena_point(
        curve.evaluate_with_endpoints(midpoint, start, end),
        &format!("edge {edge_index} midpoint evaluation"),
    )?;
    let tangent = curve.tangent_with_endpoints(midpoint, start, end);
    if tangent.0.iter().any(|coordinate| !coordinate.is_finite()) {
        return Err(arena_edge_error(
            edge_index,
            "the authoritative range has a non-finite interior tangent",
        ));
    }
    Ok(())
}

fn validate_arena_tolerance(tolerance: f64, kind: &str, index: usize) -> Result<(), IoError> {
    if !tolerance.is_finite()
        || tolerance.is_sign_negative()
        || tolerance > DEFAULT_MAX_ENTITY_TOLERANCE
    {
        return Err(IoError::ParseError {
            reason: format!(
                "arena {kind} {index} has invalid tolerance {tolerance}; maximum is \
                 {DEFAULT_MAX_ENTITY_TOLERANCE}"
            ),
        });
    }
    Ok(())
}

fn validate_arena_point(point: Point3, subject: &str) -> Result<(), IoError> {
    if point.0.iter().any(|coordinate| !coordinate.is_finite()) {
        return Err(IoError::ParseError {
            reason: format!("arena {subject} is non-finite"),
        });
    }
    Ok(())
}

/// Dimensionless bound on how far an analytic carrier's axes may stray from
/// unit length and mutual perpendicularity. Kernel constructors build frames
/// orthonormal to roundoff (~1e-16), so this refuses frames that are wrong,
/// not frames that are imprecise.
const ARENA_FRAME_TOLERANCE: f64 = 1e-9;

/// Bound frame error by its displacement on a finite carrier. Unbounded
/// carriers cannot bound that displacement without a trim, so permit only
/// constructor roundoff. Even a large carrier must admit a kernel-built
/// frame; the relative roundoff floor is not an absolute geometry certificate.
fn arena_frame_bound(scale: f64) -> f64 {
    let roundoff = 64.0 * f64::EPSILON;
    if scale.is_infinite() {
        roundoff
    } else if scale > 0.0 {
        ARENA_FRAME_TOLERANCE.min((Tolerance::new().linear / scale).max(roundoff))
    } else {
        ARENA_FRAME_TOLERANCE
    }
}

/// What makes an analytic edge carrier one its constructors could not have
/// built, if anything. The derived `Deserialize` fills the private fields
/// directly, so the arena re-establishes the constructors' invariants on both
/// sides: the writer refuses what the reader would. NURBS carriers are
/// checked separately, by `NurbsCurve::validate`.
fn curve_carrier_defect(curve: &EdgeCurve) -> Option<&'static str> {
    match curve {
        // Validated whenever one is built.
        EdgeCurve::Line | EdgeCurve::NurbsCurve(_) | EdgeCurve::PerpendicularCylinderSection(_) => {
            None
        }
        EdgeCurve::Circle(circle) => frame_defect(
            circle.center(),
            &[circle.normal(), circle.u_axis(), circle.v_axis()],
            circle.radius(),
        )
        .or_else(|| positive_defect(circle.radius(), "radius is not positive and finite")),
        EdgeCurve::Ellipse(ellipse) => frame_defect(
            ellipse.center(),
            &[ellipse.normal(), ellipse.u_axis(), ellipse.v_axis()],
            ellipse.semi_major().max(ellipse.semi_minor()),
        )
        .or_else(|| {
            positive_defect(
                ellipse.semi_major(),
                "semi-major axis is not positive and finite",
            )
        })
        .or_else(|| {
            positive_defect(
                ellipse.semi_minor(),
                "semi-minor axis is not positive and finite",
            )
        })
        .or_else(|| {
            (ellipse.semi_minor() > ellipse.semi_major())
                .then_some("semi-minor axis exceeds semi-major axis")
        }),
        EdgeCurve::Hyperbola(hyperbola) => frame_defect(
            hyperbola.center(),
            &[hyperbola.normal(), hyperbola.u_axis(), hyperbola.v_axis()],
            f64::INFINITY,
        )
        .or_else(|| {
            positive_defect(
                hyperbola.semi_major(),
                "semi-major axis is not positive and finite",
            )
        })
        .or_else(|| {
            positive_defect(
                hyperbola.semi_minor(),
                "semi-minor axis is not positive and finite",
            )
        }),
        EdgeCurve::Parabola(parabola) => frame_defect(
            parabola.vertex(),
            &[parabola.axis_dir(), parabola.u_axis()],
            f64::INFINITY,
        )
        .or_else(|| {
            positive_defect(
                parabola.focal_length(),
                "focal length is not positive and finite",
            )
        }),
    }
}

/// [`curve_carrier_defect`] for face surfaces.
fn surface_carrier_defect(surface: &FaceSurface) -> Option<&'static str> {
    match surface {
        FaceSurface::Nurbs(_) => None,
        FaceSurface::Plane { normal, d } => (!d.is_finite())
            .then_some("offset is not finite")
            .or_else(|| (!is_unit(*normal)).then_some("normal is not unit length")),
        FaceSurface::Cylinder(cylinder) => frame_defect(
            cylinder.origin(),
            &[cylinder.axis(), cylinder.x_axis(), cylinder.y_axis()],
            f64::INFINITY,
        )
        .or_else(|| positive_defect(cylinder.radius(), "radius is not positive and finite")),
        FaceSurface::Cone(cone) => {
            let half_angle = cone.half_angle();
            frame_defect(
                cone.apex(),
                &[cone.axis(), cone.x_axis(), cone.y_axis()],
                f64::INFINITY,
            )
            .or_else(|| {
                (!(half_angle > 0.0 && half_angle < std::f64::consts::FRAC_PI_2))
                    .then_some("half-angle is outside (0, π/2)")
            })
        }
        FaceSurface::Sphere(sphere) => frame_defect(
            sphere.center(),
            &[sphere.x_axis(), sphere.y_axis(), sphere.z_axis()],
            sphere.radius(),
        )
        .or_else(|| positive_defect(sphere.radius(), "radius is not positive and finite")),
        FaceSurface::Torus(torus) => frame_defect(
            torus.center(),
            &[torus.x_axis(), torus.y_axis(), torus.z_axis()],
            torus.major_radius() + torus.minor_radius(),
        )
        .or_else(|| {
            positive_defect(
                torus.major_radius(),
                "major radius is not positive and finite",
            )
        })
        .or_else(|| {
            positive_defect(
                torus.minor_radius(),
                "minor radius is not positive and finite",
            )
        }),
    }
}

fn analytic_carrier_error(entity: std::fmt::Arguments<'_>, kind: &str, defect: &str) -> String {
    format!("{entity} has an invalid analytic {kind} carrier: {defect}")
}

/// A finite placement with unit, mutually perpendicular axes, or what is
/// wrong with it.
fn frame_defect(origin: Point3, axes: &[Vec3], scale: f64) -> Option<&'static str> {
    if origin.0.iter().any(|coordinate| !coordinate.is_finite()) {
        return Some("placement is not finite");
    }
    let bound = arena_frame_bound(scale);
    if !axes.iter().all(|axis| (axis.length() - 1.0).abs() <= bound) {
        return Some("an axis is not unit length");
    }
    let perpendicular = axes.iter().enumerate().all(|(index, &axis)| {
        axes.iter()
            .skip(index + 1)
            .all(|&other| axis.dot(other).abs() <= bound)
    });
    (!perpendicular).then_some("axes are not mutually perpendicular")
}

fn is_unit(vector: Vec3) -> bool {
    (vector.length() - 1.0).abs() <= ARENA_FRAME_TOLERANCE
}

/// `defect` unless `value` is positive and finite.
fn positive_defect(value: f64, defect: &'static str) -> Option<&'static str> {
    (!(value.is_finite() && value > 0.0)).then_some(defect)
}

fn arena_edge_error(edge_index: usize, reason: &str) -> IoError {
    IoError::ParseError {
        reason: format!("arena edge {edge_index}: {reason}"),
    }
}

fn decode_attributes(
    encoded: SerEntityAttributes,
) -> Result<remus_topology::attributes::EntityAttributes, IoError> {
    let color = encoded
        .color
        .map(|(r, g, b)| remus_topology::attributes::ColorRgb::new(r, g, b))
        .transpose()
        .map_err(IoError::from)?;
    Ok(remus_topology::attributes::EntityAttributes {
        name: encoded.name,
        color,
    })
}

/// Rebuilds the journal from its serialized form, remapping document-local
/// entity indices to the freshly allocated arena ids. Entities the
/// document does not contain keep their kind with the
/// [`EntityKey::UNMAPPED`](remus_topology::journal::EntityKey::UNMAPPED)
/// placeholder, so references to them report not-present instead of
/// binding a stale index.
fn restore_journal(
    encoded: SerJournal,
    vertex_ids: &[remus_topology::VertexId],
    edge_ids: &[EdgeId],
    face_ids: &[remus_topology::FaceId],
) -> Result<remus_topology::journal::Journal, IoError> {
    use remus_topology::journal::{
        EntityKey, EntrySnapshot, EventSnapshot, JournalSnapshot, PayloadSnapshot,
    };

    let mut index = Vec::with_capacity(encoded.index.len());
    for entry in encoded.index {
        let key = match (entry.kind.as_str(), entry.local) {
            ("vertex", Some(local)) => EntityKey::vertex(
                vertex_ids
                    .get(local)
                    .ok_or_else(|| index_err("vertex", local))?
                    .index(),
            ),
            ("edge", Some(local)) => EntityKey::edge(
                edge_ids
                    .get(local)
                    .ok_or_else(|| index_err("edge", local))?
                    .index(),
            ),
            ("face", Some(local)) => EntityKey::face(
                face_ids
                    .get(local)
                    .ok_or_else(|| index_err("face", local))?
                    .index(),
            ),
            ("vertex", None) => EntityKey::vertex(EntityKey::UNMAPPED),
            ("edge", None) => EntityKey::edge(EntityKey::UNMAPPED),
            ("face", None) => EntityKey::face(EntityKey::UNMAPPED),
            (kind, _) => {
                return Err(IoError::ParseError {
                    reason: format!("journal index entry has unknown entity kind {kind:?}"),
                });
            }
        };
        index.push((entry.ordinal, key));
    }
    let entries = encoded
        .entries
        .into_iter()
        .map(|entry| EntrySnapshot {
            op: entry.op,
            kind: entry.kind,
            payload: match entry.payload {
                SerJournalPayload::Evolution {
                    construction,
                    scope,
                    events,
                } => PayloadSnapshot::Evolution {
                    construction,
                    scope,
                    events: events
                        .into_iter()
                        .map(|(subject, event)| {
                            let event = match event {
                                SerJournalEvent::Preserved { from } => {
                                    EventSnapshot::Preserved { from }
                                }
                                SerJournalEvent::Modified { from } => {
                                    EventSnapshot::Modified { from }
                                }
                                SerJournalEvent::Generated { sources } => {
                                    EventSnapshot::Generated { sources }
                                }
                                SerJournalEvent::Merged { from } => EventSnapshot::Merged { from },
                                SerJournalEvent::Deleted => EventSnapshot::Deleted,
                                SerJournalEvent::Unresolved { candidates } => {
                                    EventSnapshot::Unresolved { candidates }
                                }
                            };
                            (subject, event)
                        })
                        .collect(),
                },
                SerJournalPayload::Barrier { affected } => PayloadSnapshot::Barrier { affected },
                SerJournalPayload::GlobalBarrier => PayloadSnapshot::GlobalBarrier,
            },
        })
        .collect();
    journal_from_snapshot(JournalSnapshot {
        next_op: encoded.next_op,
        next_ordinal: encoded.next_ordinal,
        index,
        entries,
    })
}

struct JournalAppendBudget {
    items: usize,
    limit: usize,
}

impl JournalAppendBudget {
    fn add(&mut self, count: usize) -> Result<(), IoError> {
        self.items = self
            .items
            .checked_add(count)
            .ok_or(IoError::LimitExceeded {
                resource: "arena journal append items",
                limit: self.limit,
                actual: usize::MAX,
            })?;
        Ok(())
    }

    fn finish(self) -> Result<(), IoError> {
        ensure_limit("arena journal append items", self.items, self.limit)
    }
}

/// Count borrowed imported history before restoring its vectors or replaying
/// geometry. Appending scopes a source global barrier to every source ordinal,
/// so encoded item counts alone do not bound the resulting allocation/work.
fn check_arena_journal_append_budget(
    destination: &remus_topology::journal::JournalSnapshot,
    imported: Option<&SerJournal>,
    limits: ImportLimits,
) -> Result<(), IoError> {
    // Fresh-session replay keeps global barriers compact and retains the
    // existing encoded-journal budget and roundtrip contract.
    if destination.next_op == 0 && destination.next_ordinal == 0 {
        return Ok(());
    }
    let Some(imported) = imported else {
        return Ok(());
    };
    let mut budget = JournalAppendBudget {
        items: 0,
        limit: limits.max_model_entities,
    };
    budget.add(imported.index.len())?;
    budget.add(imported.entries.len())?;
    for entry in &imported.entries {
        match &entry.payload {
            SerJournalPayload::Evolution { scope, events, .. } => {
                budget.add(scope.len())?;
                budget.add(events.len())?;
                // Journal::from_snapshot adds every subject and reference to
                // the scope before sorting/deduplicating; count that temporary
                // expansion even when the encoded scope already includes them.
                budget.add(events.len())?;
                for (_, event) in events {
                    let references = match event {
                        SerJournalEvent::Preserved { .. } | SerJournalEvent::Modified { .. } => 1,
                        SerJournalEvent::Generated { sources } => sources.len(),
                        SerJournalEvent::Merged { from } => from.len(),
                        SerJournalEvent::Unresolved { candidates } => candidates.len(),
                        SerJournalEvent::Deleted => 0,
                    };
                    budget.add(references)?;
                    budget.add(references)?;
                }
            }
            SerJournalPayload::Barrier { affected } => budget.add(affected.len())?,
            SerJournalPayload::GlobalBarrier => budget.add(imported.index.len())?,
        }
    }
    budget.finish()
}

/// Append an independent, already validated document journal without reissuing
/// any destination identity, including identities retired by checkpoint restore.
fn append_arena_journal(
    mut destination: remus_topology::journal::JournalSnapshot,
    imported: remus_topology::journal::Journal,
) -> Result<remus_topology::journal::Journal, IoError> {
    use remus_topology::journal::{EventSnapshot, PayloadSnapshot};

    let mut imported = imported.snapshot();
    let operation_offset = destination.next_op;
    let ordinal_offset = destination.next_ordinal;
    let has_destination_history = operation_offset != 0 || ordinal_offset != 0;
    destination.next_op = operation_offset
        .checked_add(imported.next_op)
        .ok_or_else(|| IoError::ParseError {
            reason: "arena journal operation counter overflows during append".into(),
        })?;
    destination.next_ordinal = ordinal_offset
        .checked_add(imported.next_ordinal)
        .ok_or_else(|| IoError::ParseError {
            reason: "arena journal ordinal counter overflows during append".into(),
        })?;

    // Validation guarantees every imported id is below its corresponding
    // counter, so the checked counter sums also bound every offset below.
    for (ordinal, _) in &mut imported.index {
        *ordinal += ordinal_offset;
    }
    let imported_ordinals: Vec<u64> = imported.index.iter().map(|(id, _)| *id).collect();
    for entry in &mut imported.entries {
        entry.op += operation_offset;
        match &mut entry.payload {
            PayloadSnapshot::Evolution { scope, events, .. } => {
                for ordinal in scope {
                    *ordinal += ordinal_offset;
                }
                for (subject, event) in events {
                    *subject += ordinal_offset;
                    match event {
                        EventSnapshot::Preserved { from } | EventSnapshot::Modified { from } => {
                            *from += ordinal_offset;
                        }
                        EventSnapshot::Generated { sources: from }
                        | EventSnapshot::Merged { from }
                        | EventSnapshot::Unresolved { candidates: from } => {
                            for ordinal in from {
                                *ordinal += ordinal_offset;
                            }
                        }
                        EventSnapshot::Deleted => {}
                    }
                }
            }
            PayloadSnapshot::Barrier { affected } => {
                for ordinal in affected {
                    *ordinal += ordinal_offset;
                }
            }
            PayloadSnapshot::GlobalBarrier => {
                // Unknown changes in the source can sever only source history;
                // they never touched pre-existing destination topology.
                // A fresh-session replay keeps the original global payload.
                if has_destination_history {
                    entry.payload = PayloadSnapshot::Barrier {
                        affected: imported_ordinals.clone(),
                    };
                }
            }
        }
    }
    destination.index.extend(imported.index);
    destination.entries.extend(imported.entries);
    journal_from_snapshot(destination)
}

fn journal_from_snapshot(
    snapshot: remus_topology::journal::JournalSnapshot,
) -> Result<remus_topology::journal::Journal, IoError> {
    remus_topology::journal::Journal::from_snapshot(snapshot).map_err(|error| IoError::ParseError {
        reason: format!("journal restore failed: {error}"),
    })
}

fn index_err(kind: &str, index: usize) -> IoError {
    IoError::ParseError {
        reason: format!("arena dump references out-of-range {kind} index {index}"),
    }
}

/// Explicit roots retained by [`compact_document`].
///
/// Reachable entities are copied once, preserving shared subtrees. Unselected
/// live entities and retirement tombstones are omitted. Assemblies, comp-solids,
/// checkpoints, sketches and other kernel session state are outside this API.
#[derive(Debug, Clone, Copy, Default)]
pub struct CompactionRoots<'a> {
    /// Ordered solid roots. Duplicate roots remain aliases.
    pub solids: &'a [SolidId],
    /// Ordered first-class sheet roots. Duplicate roots remain aliases.
    pub sheets: &'a [ShellId],
    /// Ordered first-class wire roots. Duplicate roots remain aliases.
    pub wires: &'a [WireId],
    /// Ordered compound roots. Duplicate roots remain aliases.
    pub compounds: &'a [CompoundId],
}

/// A fresh topology containing only the selected document's reachable state.
///
/// `roots` corresponds element-for-element to the supplied root lists. All
/// handles are scoped to their owning topology: use the returned roots with
/// `topology`, and keep source handles with the original topology. There is no
/// automatic rebinding of externally retained entity handles or references.
pub struct CompactedDocument {
    /// Independent dense topology; the source topology is never modified.
    pub topology: Topology,
    /// Roots remapped into `topology`, preserving input order and aliases.
    pub roots: DeserializedDocument,
}

/// Copies selected roots into a fresh dense topology without JSON transport.
///
/// This is an explicit native memory-reclamation boundary. The source remains
/// intact, including retired handles and any snapshots held by its caller. The
/// caller can drop that source and its snapshots after migrating to the returned
/// roots. Holding both topologies temporarily increases peak memory.
///
/// Geometry, trims, tolerances, per-use pcurves, supported face/solid attributes
/// and the selected entities' journal lineage use the existing arena document
/// contract. Carrier data is cloned directly, without float formatting/parsing,
/// recognition, healing or tolerance changes. The same checked replay validates
/// reconstruction; successful compaction does not certify geometric validity.
///
/// Uses the default import entity budget. No encoded-byte budget applies because
/// this operation neither encodes nor parses a file. It does not expose a WASM
/// session-compaction API or change allocation, retirement or restore semantics.
///
/// # Errors
///
/// Returns [`IoError`] on a missing root, inconsistent reachable topology,
/// unsupported sheet/wire body class, invalid carrier or exceeded entity budget.
pub fn compact_document(
    source: &Topology,
    roots: CompactionRoots<'_>,
) -> Result<CompactedDocument, IoError> {
    compact_document_with_limit(source, roots, ImportLimits::default().max_model_entities)
}

/// Copies selected document roots with an explicit maximum entity/reference count.
///
/// The budget is enforced during discovery and again over the document's
/// topology and boundary-authority tables and reference lists, as for arena
/// replay. It is not a total byte or retained-history memory cap. The source is
/// unchanged on success and on every refusal.
///
/// # Errors
///
/// Returns the same errors as [`compact_document`], using `max_entities` instead
/// of the default entity budget. Zero admits only an empty document.
pub fn compact_document_with_limit(
    source: &Topology,
    roots: CompactionRoots<'_>,
    max_entities: usize,
) -> Result<CompactedDocument, IoError> {
    let limits = ImportLimits {
        max_model_entities: max_entities,
        ..ImportLimits::default()
    };
    for (name, count) in [
        ("compaction solid roots", roots.solids.len()),
        ("compaction sheet roots", roots.sheets.len()),
        ("compaction wire roots", roots.wires.len()),
        ("compaction compound roots", roots.compounds.len()),
    ] {
        ensure_limit(name, count, max_entities)?;
    }
    let mut builder = Builder::new(source);
    builder.limits = Some(limits);
    let solid_roots = roots
        .solids
        .iter()
        .map(|&id| builder.intern_solid(id))
        .collect::<Result<Vec<_>, _>>()?;
    let mut sheet_roots = Vec::with_capacity(roots.sheets.len());
    for &id in roots.sheets {
        let actual = source.shell(id)?.body_class();
        if actual != BodyClass::Sheet {
            return Err(remus_topology::TopologyError::BodyClassMismatch {
                entity: "sheet root",
                expected: BodyClass::Sheet.as_str(),
                actual: actual.as_str(),
            }
            .into());
        }
        sheet_roots.push(builder.intern_shell(id)?);
    }
    let mut wire_roots = Vec::with_capacity(roots.wires.len());
    for &id in roots.wires {
        let actual = source.wire(id)?.body_class();
        if actual != BodyClass::Wire {
            return Err(remus_topology::TopologyError::BodyClassMismatch {
                entity: "wire root",
                expected: BodyClass::Wire.as_str(),
                actual: actual.as_str(),
            }
            .into());
        }
        wire_roots.push(builder.intern_wire(id)?);
    }

    // Arena documents have one record per compound root. Intern roots here so
    // repeating a compound preserves its identity as well as its members.
    let mut compound_map = HashMap::new();
    let mut compound_roots = Vec::with_capacity(roots.compounds.len());
    let mut compounds = Vec::new();
    for &id in roots.compounds {
        if let Some(&index) = compound_map.get(&id) {
            compound_roots.push(index);
            continue;
        }
        builder.reserve_entity()?;
        builder.reserve_references(
            "arena compound solid references",
            source.compound(id)?.solids().len(),
        )?;
        let members = source
            .compound(id)?
            .solids()
            .iter()
            .map(|&solid| builder.intern_solid(solid))
            .collect::<Result<Vec<_>, _>>()?;
        let index = compounds.len();
        compounds.push(SerCompound { solids: members });
        compound_map.insert(id, index);
        compound_roots.push(index);
    }
    let journal = serialize_journal(source, &builder)?;
    let attributes = builder.attributes.map(PendingAttributes::encode);
    let document = ParsedDocument {
        vertices: builder.vertices,
        edges: builder
            .edges
            .into_iter()
            .map(|edge| SerEdge {
                start: edge.start,
                end: edge.end,
                curve: owned_curve(edge.curve),
                tolerance: edge.tolerance,
                trim: edge.trim,
            })
            .collect(),
        wires: builder.wires,
        faces: builder
            .faces
            .into_iter()
            .map(|face| SerFace {
                outer_wire: face.outer_wire,
                inner_wires: face.inner_wires,
                surface: owned_surface(face.surface),
                reversed: face.reversed,
            })
            .collect(),
        shells: builder.shells,
        solids: builder.solids,
        solid_roots,
        sheet_roots,
        wire_roots,
        compounds,
        pcurves: Vec::new(),
        boundary_authority: Some(SerBoundaryAuthority {
            loops: builder.loops,
            coedges: builder
                .coedges
                .into_iter()
                .map(|coedge| SerCoedgeAuthority {
                    edge: coedge.edge,
                    forward: coedge.forward,
                    periodic_winding: coedge.periodic_winding,
                    pcurve: coedge.pcurve.map(|pcurve| SerUsePCurve {
                        curve: pcurve.curve.clone(),
                        t_start: pcurve.t_start,
                        t_end: pcurve.t_end,
                    }),
                })
                .collect(),
            faces: builder.face_loop_authority,
        }),
        journal,
        attributes,
    };
    check_document_limits(&document, limits)?;
    // The destination is local and empty, so failure discards it without a
    // whole-source snapshot or a second copy of its retirement tombstones.
    let mut topology = Topology::new();
    let mut roots = replay_document_into(document, &mut topology, limits)?;
    roots.compounds = compound_roots
        .into_iter()
        .map(|index| roots.compounds[index])
        .collect();
    Ok(CompactedDocument { topology, roots })
}

fn owned_curve(curve: SerEdgeCurveView<'_>) -> SerEdgeCurve {
    match curve {
        SerEdgeCurveView::Line => SerEdgeCurve::Line,
        SerEdgeCurveView::NurbsCurve(curve) => SerEdgeCurve::NurbsCurve(curve.clone()),
        SerEdgeCurveView::Circle(curve) => SerEdgeCurve::Circle(curve.clone()),
        SerEdgeCurveView::Ellipse(curve) => SerEdgeCurve::Ellipse(curve.clone()),
        SerEdgeCurveView::Hyperbola(curve) => SerEdgeCurve::Hyperbola(curve.clone()),
        SerEdgeCurveView::Parabola(curve) => SerEdgeCurve::Parabola(curve.clone()),
        SerEdgeCurveView::PerpendicularCylinderSection(record) => {
            SerEdgeCurve::PerpendicularCylinderSection(record)
        }
    }
}

fn owned_surface(surface: SerFaceSurfaceView<'_>) -> SerFaceSurface {
    match surface {
        SerFaceSurfaceView::Plane { normal, d } => SerFaceSurface::Plane { normal, d },
        SerFaceSurfaceView::Nurbs(surface) => SerFaceSurface::Nurbs(surface.clone()),
        SerFaceSurfaceView::Cylinder(surface) => SerFaceSurface::Cylinder(surface.clone()),
        SerFaceSurfaceView::Cone(surface) => SerFaceSurface::Cone(surface.clone()),
        SerFaceSurfaceView::Sphere(surface) => SerFaceSurface::Sphere(surface.clone()),
        SerFaceSurfaceView::Torus(surface) => SerFaceSurface::Torus(surface.clone()),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_math::curves2d::{Circle2D, Line2D};
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_math::vec::{Point2, Vec2};
    use remus_operations::primitives::{make_box, make_cylinder};
    use remus_operations::sew::make_sheet_body;
    use remus_topology::explorer::solid_faces;

    #[test]
    fn journal_append_budget_checked_addition_rejects_overflow_without_allocating() {
        JournalAppendBudget { items: 0, limit: 0 }.finish().unwrap();
        let mut budget = JournalAppendBudget {
            items: 0,
            limit: usize::MAX,
        };
        budget.add(usize::MAX).unwrap();
        let error = budget.add(1).unwrap_err();
        assert!(matches!(
            error,
            IoError::LimitExceeded {
                resource: "arena journal append items",
                limit: usize::MAX,
                actual: usize::MAX
            }
        ));
        budget.finish().unwrap();
    }

    #[test]
    fn arena_journal_nested_arrays_obey_cumulative_budget_before_replay() {
        for event in [
            serde_json::json!({"event":"Generated","sources":vec![0;64]}),
            serde_json::json!({"event":"Merged","from":vec![0;64]}),
            serde_json::json!({"event":"Unresolved","candidates":vec![0;64]}),
        ] {
            let document = serde_json::json!({"version":2,"vertices":[],"edges":[],"wires":[],"faces":[],"shells":[],"solids":[],"solid_roots":[],"compounds":[],"pcurves":[],
                "journal":{"next_op":2,"next_ordinal":1,"index":[{"ordinal":0,"kind":"face","local":null}],"entries":[{"op":1,"kind":"test","payload":"Evolution","construction":false,"scope":[],"events":[[0,event]]}]}});
            let bytes = serde_json::to_vec(&document).unwrap();
            let mut destination = Topology::new();
            let limits = ImportLimits {
                max_model_entities: 16,
                ..ImportLimits::default()
            };
            let error =
                deserialize_document_with_limits(&bytes, &mut destination, limits).unwrap_err();
            assert!(
                matches!(
                    error,
                    IoError::LimitExceeded {
                        resource: "arena journal items",
                        ..
                    }
                ),
                "{error}"
            );
            assert!(destination.journal().is_empty());
            deserialize_document_with_limits(
                &bytes,
                &mut destination,
                ImportLimits {
                    max_model_entities: 128,
                    ..limits
                },
            )
            .unwrap();
            assert_eq!(destination.journal().snapshot().entries.len(), 1);
        }
    }

    fn single_edge_document(
        curve: SerEdgeCurve,
        start: Point3,
        end: Point3,
        closed: bool,
        tolerance: Option<f64>,
        trim: Option<(f64, f64)>,
    ) -> Vec<u8> {
        let mut vertices = vec![SerVertex {
            point: start,
            tolerance: 1e-9,
        }];
        let end_index = if closed {
            0
        } else {
            vertices.push(SerVertex {
                point: end,
                tolerance: 1e-9,
            });
            1
        };
        serde_json::to_vec(&SerializedDocumentV2 {
            version: LEGACY_MULTI_ROOT_VERSION,
            vertices,
            edges: vec![SerEdge {
                start: 0,
                end: end_index,
                curve,
                tolerance,
                trim,
            }],
            wires: Vec::new(),
            faces: Vec::new(),
            shells: vec![SerShell {
                faces: Vec::new(),
                body_class: None,
            }],
            solids: vec![SerSolid {
                outer_shell: 0,
                inner_shells: Vec::new(),
            }],
            solid_roots: vec![0],
            compounds: Vec::new(),
            pcurves: Vec::new(),
            journal: None,
            attributes: None,
        })
        .unwrap()
    }

    fn restored_edge(bytes: &[u8]) -> (Topology, EdgeId) {
        let mut topology = Topology::new();
        deserialize_solid(bytes, &mut topology).unwrap();
        let edge = topology.edge_id_from_index(0).unwrap();
        (topology, edge)
    }

    fn assert_trim_near(actual: (f64, f64), expected: (f64, f64)) {
        assert!((actual.0 - expected.0).abs() < 1e-12, "{actual:?}");
        assert!((actual.1 - expected.1).abs() < 1e-12, "{actual:?}");
    }

    fn face_type_histogram(
        topo: &Topology,
        solid: SolidId,
    ) -> std::collections::BTreeMap<&'static str, usize> {
        let mut hist = std::collections::BTreeMap::new();
        for fid in solid_faces(topo, solid).unwrap() {
            let tag = topo.face(fid).unwrap().surface().type_tag();
            *hist.entry(tag).or_insert(0) += 1;
        }
        hist
    }

    fn cylinder_seam(topo: &Topology, solid: SolidId) -> (remus_topology::face::FaceId, EdgeId) {
        let face = solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
            .unwrap();
        let wire = topo.face(face).unwrap().outer_wire();
        let mut counts = std::collections::HashMap::new();
        for oriented in topo.wire(wire).unwrap().edges() {
            *counts.entry(oriented.edge()).or_insert(0_usize) += 1;
        }
        let seam = counts
            .into_iter()
            .find_map(|(edge, count)| (count == 2).then_some(edge))
            .unwrap();
        (face, seam)
    }

    fn seam_branch(u: f64, reverse: bool) -> PCurve {
        let direction = if reverse { -1.0 } else { 1.0 };
        PCurve::new(
            Curve2D::Line(Line2D::new(Point2::new(u, 0.0), Vec2::new(0.0, direction)).unwrap()),
            0.25,
            1.75,
        )
    }

    fn trimmed_nurbs_sheet(topo: &mut Topology) -> ShellId {
        let surface = NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![
                    Point3::new(-0.75, -0.25, 0.0),
                    Point3::new(0.75, -0.25, 0.0),
                ],
                vec![Point3::new(-0.75, 0.25, 0.0), Point3::new(0.75, 0.25, 0.0)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .unwrap();
        let face = remus_topology::builder::make_nurbs_face(topo, surface, 3.25e-8).unwrap();
        let sheet = make_sheet_body(topo, &[face]).unwrap();
        let boundary_loop = topo.face(face).unwrap().outer_loop().unwrap();
        let coedges = topo.face_loop(boundary_loop).unwrap().coedges().to_vec();

        let first_edge = topo.coedge(coedges[0]).unwrap().edge();
        let first_start = topo.edge(first_edge).unwrap().start();
        let first_end = topo.edge(first_edge).unwrap().end();
        let first_start_point = topo.vertex(first_start).unwrap().point();
        let first_end_point = topo.vertex(first_end).unwrap().point();
        let curve = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 2.0, 2.0],
            vec![first_start_point, first_end_point],
            vec![1.0, 1.0],
        )
        .unwrap();
        let edge = topo.edge_mut(first_edge).unwrap();
        edge.set_curve(EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((0.0, 2.0)));

        let pcurves = [
            (Point2::new(0.0, 0.0), Vec2::new(0.5, 0.0), 0.0, 2.0),
            (Point2::new(1.0, 0.0), Vec2::new(0.0, 1.0), 0.0, 1.0),
            (Point2::new(1.0, 1.0), Vec2::new(-1.0, 0.0), 0.0, 1.0),
            (Point2::new(0.0, 1.0), Vec2::new(0.0, -1.0), 0.0, 1.0),
        ];
        for (coedge, (origin, direction, t_start, t_end)) in coedges.into_iter().zip(pcurves) {
            topo.set_coedge_pcurve(
                coedge,
                PCurve::new(
                    Curve2D::Line(Line2D::new(origin, direction).unwrap()),
                    t_start,
                    t_end,
                ),
            )
            .unwrap();
        }
        sheet
    }

    #[test]
    fn roundtrip_box_preserves_counts_and_exact_bits() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 10.0, 20.0, 30.0).unwrap();

        let bytes = serialize_solid(&topo, solid).unwrap();
        assert!(
            !std::str::from_utf8(&bytes).unwrap().contains("body_class"),
            "default class tags must remain absent for byte-stable legacy output"
        );
        assert_eq!(
            serde_json::from_slice::<VersionHeader>(&bytes)
                .unwrap()
                .version,
            FORMAT_VERSION
        );
        let mut topo2 = Topology::new();
        let solid2 = deserialize_solid(&bytes, &mut topo2).unwrap();

        // Entity counts identical for the sub-arena.
        assert_eq!(topo2.num_vertices(), topo.num_vertices());
        assert_eq!(topo2.num_edges(), topo.num_edges());
        assert_eq!(topo2.num_wires(), topo.num_wires());
        assert_eq!(topo2.num_faces(), topo.num_faces());
        assert_eq!(topo2.num_shells(), topo.num_shells());
        assert_eq!(topo2.num_solids(), 1);

        // Face-type breakdown identical.
        assert_eq!(
            face_type_histogram(&topo2, solid2),
            face_type_histogram(&topo, solid)
        );

        // Sampled vertex position must match bit-for-bit.
        let orig: Vec<Point3> = solid_faces(&topo, solid)
            .unwrap()
            .iter()
            .flat_map(|&fid| {
                let w = topo.face(fid).unwrap().outer_wire();
                topo.wire(w)
                    .unwrap()
                    .edges()
                    .iter()
                    .map(|oe| topo.edge(oe.edge()).unwrap().start())
                    .map(|vid| topo.vertex(vid).unwrap().point())
                    .collect::<Vec<_>>()
            })
            .collect();
        let restored: Vec<Point3> = solid_faces(&topo2, solid2)
            .unwrap()
            .iter()
            .flat_map(|&fid| {
                let w = topo2.face(fid).unwrap().outer_wire();
                topo2
                    .wire(w)
                    .unwrap()
                    .edges()
                    .iter()
                    .map(|oe| topo2.edge(oe.edge()).unwrap().start())
                    .map(|vid| topo2.vertex(vid).unwrap().point())
                    .collect::<Vec<_>>()
            })
            .collect();
        assert_eq!(orig.len(), restored.len());
        for (a, b) in orig.iter().zip(&restored) {
            assert_eq!(a.x().to_bits(), b.x().to_bits(), "x bits differ");
            assert_eq!(a.y().to_bits(), b.y().to_bits(), "y bits differ");
            assert_eq!(a.z().to_bits(), b.z().to_bits(), "z bits differ");
        }
    }

    #[test]
    fn v3_empty_solid_bytes_remain_frozen() {
        let mut topo = Topology::new();
        let solid = topo.add_empty_solid();

        let bytes = serialize_solid(&topo, solid).unwrap();

        assert_eq!(
            bytes,
            br#"{"version":3,"vertices":[],"edges":[],"wires":[],"faces":[],"shells":[{"faces":[]}],"solids":[{"outer_shell":0,"inner_shells":[]}],"solid_roots":[0],"compounds":[],"boundary_authority":{"loops":[],"coedges":[],"faces":[]}}"#
        );
    }

    #[test]
    fn v4_trimmed_nurbs_sheet_roundtrip_is_exact_and_preserves_duplicate_roots() {
        let mut source = Topology::new();
        let sheet = trimmed_nurbs_sheet(&mut source);

        let bytes = serialize_sheets(&source, &[sheet, sheet]).unwrap();
        let encoded: SerializedDocumentV4 = serde_json::from_slice(&bytes).unwrap();
        assert_eq!(encoded.version, SHEET_ROOT_FORMAT_VERSION);
        assert_eq!(encoded.sheet_roots, vec![0, 0]);
        assert!(matches!(
            encoded.shells[0].body_class,
            Some(SerBodyClass::Sheet)
        ));
        assert_eq!(
            encoded
                .boundary_authority
                .coedges
                .iter()
                .filter(|coedge| coedge.pcurve.is_some())
                .count(),
            4
        );
        assert_eq!(encoded.edges[0].trim, Some((0.0, 2.0)));

        let mut destination = Topology::new();
        let restored = deserialize_sheets(&bytes, &mut destination).unwrap();
        assert_eq!(restored.len(), 2);
        assert_eq!(restored[0], restored[1]);
        assert_eq!(
            destination.shell(restored[0]).unwrap().body_class(),
            BodyClass::Sheet
        );
        let face = destination.shell(restored[0]).unwrap().faces()[0];
        assert!(matches!(
            destination.face(face).unwrap().surface(),
            FaceSurface::Nurbs(_)
        ));
        let boundary_loop = destination.face(face).unwrap().outer_loop().unwrap();
        let coedges = destination.face_loop(boundary_loop).unwrap().coedges();
        assert_eq!(coedges.len(), 4);
        assert!(
            coedges
                .iter()
                .all(|&coedge| destination.coedge_pcurve(coedge).unwrap().is_some())
        );

        let rewritten = serialize_sheets(&destination, &restored).unwrap();
        assert_eq!(rewritten, bytes);
    }

    #[test]
    fn additive_sheet_tag_loads_when_the_shell_is_not_a_solid_boundary() {
        let mut source = Topology::new();
        let solid = make_box(&mut source, 1.0, 1.0, 1.0).unwrap();
        let bytes = serialize_solid(&source, solid).unwrap();
        let mut document: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
        document["shells"][0]["body_class"] = serde_json::Value::String("sheet".into());
        document["solids"] = serde_json::Value::Array(Vec::new());
        document["solid_roots"] = serde_json::Value::Array(Vec::new());
        let tagged = serde_json::to_vec(&document).unwrap();

        let mut destination = Topology::new();
        let roots = deserialize_document(&tagged, &mut destination).unwrap();

        assert!(roots.solids.is_empty());
        assert!(roots.sheets.is_empty());
        assert_eq!(
            destination
                .shell(destination.shell_id_from_index(0).unwrap())
                .unwrap()
                .body_class(),
            BodyClass::Sheet
        );
    }

    #[test]
    fn v4_mixed_body_document_restores_each_explicit_root_class() {
        let mut source = Topology::new();
        let solid = make_box(&mut source, 1.0, 2.0, 3.0).unwrap();
        let sheet = trimmed_nurbs_sheet(&mut source);
        let compound = source.add_compound(Compound::new(vec![solid]));
        let bytes = serialize_body_document(&source, &[solid], &[sheet], &[compound]).unwrap();

        let mut destination = Topology::new();
        let roots = deserialize_document(&bytes, &mut destination).unwrap();

        assert_eq!(roots.solids.len(), 1);
        assert_eq!(roots.sheets.len(), 1);
        assert!(roots.wires.is_empty());
        assert_eq!(roots.compounds.len(), 1);
        assert_eq!(
            destination.shell(roots.sheets[0]).unwrap().body_class(),
            BodyClass::Sheet
        );
        assert_eq!(
            destination.compound(roots.compounds[0]).unwrap().solids(),
            roots.solids.as_slice()
        );
    }

    #[test]
    fn v5_wire_roundtrip_is_exact_and_preserves_duplicate_roots() {
        let mut source = Topology::new();
        let wire = remus_topology::builder::make_polygon_wire(
            &mut source,
            &[
                Point3::new(-1.25, -0.75, 0.0),
                Point3::new(1.25, -0.75, 0.0),
                Point3::new(1.25, 0.75, 0.0),
                Point3::new(-1.25, 0.75, 0.0),
            ],
            3.25e-8,
        )
        .unwrap();

        let bytes = serialize_wires(&source, &[wire, wire]).unwrap();
        let encoded: SerializedDocumentV5 = serde_json::from_slice(&bytes).unwrap();
        assert_eq!(encoded.version, WIRE_ROOT_FORMAT_VERSION);
        assert_eq!(encoded.wire_roots, vec![0, 0]);
        assert_eq!(encoded.wires.len(), 1);
        assert!(encoded.wires[0].body_class.is_none());

        let mut destination = Topology::new();
        let sentinel =
            remus_topology::builder::make_regular_polygon_wire(&mut destination, 0.25, 3, 1e-7)
                .unwrap();
        let restored = deserialize_wires(&bytes, &mut destination).unwrap();
        assert_eq!(restored.len(), 2);
        assert_eq!(restored[0], restored[1]);
        assert!(restored[0].index() > sentinel.index());
        assert_eq!(
            destination.wire(restored[0]).unwrap().body_class(),
            BodyClass::Wire
        );
        let length = remus_operations::measure::wire_length(&destination, restored[0]).unwrap();
        assert!((length - 8.0).abs() < 1e-12);

        let rewritten = serialize_wires(&destination, &restored).unwrap();
        assert_eq!(rewritten, bytes);
    }

    #[test]
    fn v5_mixed_body_document_restores_wire_root_alongside_existing_classes() {
        let mut source = Topology::new();
        let solid = make_box(&mut source, 1.0, 2.0, 3.0).unwrap();
        let sheet = trimmed_nurbs_sheet(&mut source);
        let wire =
            remus_topology::builder::make_regular_polygon_wire(&mut source, 2.0, 5, 1e-7).unwrap();
        let compound = source.add_compound(Compound::new(vec![solid]));
        let bytes =
            serialize_body_document_with_wires(&source, &[solid], &[sheet], &[wire], &[compound])
                .unwrap();

        let mut destination = Topology::new();
        let roots = deserialize_document(&bytes, &mut destination).unwrap();

        assert_eq!(roots.solids.len(), 1);
        assert_eq!(roots.sheets.len(), 1);
        assert_eq!(roots.wires.len(), 1);
        assert_eq!(roots.compounds.len(), 1);
        assert_eq!(
            destination.wire(roots.wires[0]).unwrap().body_class(),
            BodyClass::Wire
        );
    }

    #[test]
    fn v5_invalid_wire_root_refuses_before_topology_mutation() {
        let mut source = Topology::new();
        let wire =
            remus_topology::builder::make_regular_polygon_wire(&mut source, 1.0, 4, 1e-7).unwrap();
        let bytes = serialize_wire(&source, wire).unwrap();
        let mut document: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
        document["wire_roots"][0] = serde_json::json!(usize::MAX);
        let malformed = serde_json::to_vec(&document).unwrap();
        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();

        let error = deserialize_wire(&malformed, &mut destination).unwrap_err();

        assert!(error.to_string().contains("out-of-range wire index"));
        assert_eq!(destination.num_wires(), 0);
        assert_eq!(destination.num_solids(), 1);
        assert!(destination.is_empty_solid(sentinel));
    }

    #[test]
    fn solid_only_loader_refuses_v5_wire_roots_without_mutation() {
        let mut source = Topology::new();
        let wire =
            remus_topology::builder::make_regular_polygon_wire(&mut source, 1.0, 4, 1e-7).unwrap();
        let bytes = serialize_wire(&source, wire).unwrap();
        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();

        let error = deserialize_solids(&bytes, &mut destination).unwrap_err();

        assert!(
            error
                .to_string()
                .contains("does not accept sheet, wire, or compound roots")
        );
        assert_eq!(destination.num_wires(), 0);
        assert_eq!(destination.num_solids(), 1);
        assert!(destination.is_empty_solid(sentinel));
    }

    #[test]
    fn v5_wire_root_count_obeys_import_limits_before_mutation() {
        let mut source = Topology::new();
        let edge = remus_topology::builder::make_circle_edge(
            &mut source,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            1e-7,
        )
        .unwrap();
        let wire = source.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
        let bytes = serialize_wires(&source, &[wire, wire]).unwrap();
        let limits = ImportLimits {
            max_input_bytes: bytes.len(),
            max_model_entities: 1,
            ..ImportLimits::default()
        };
        let mut destination = Topology::new();

        let error = deserialize_wires_with_limits(&bytes, &mut destination, limits).unwrap_err();

        assert!(matches!(
            error,
            IoError::LimitExceeded {
                resource: "arena wire roots",
                actual: 2,
                limit: 1,
            }
        ));
        assert_eq!(destination.num_wires(), 0);
    }

    #[test]
    fn serialize_sheet_refuses_a_solid_class_shell() {
        let mut topo = Topology::new();
        let shell = topo.add_shell(Shell::empty());

        let error = serialize_sheet(&topo, shell).unwrap_err();

        assert!(matches!(
            error,
            IoError::Topology(remus_topology::TopologyError::BodyClassMismatch {
                entity: "sheet root",
                expected: "sheet",
                actual: "solid"
            })
        ));
    }

    #[test]
    fn v4_wrong_sheet_class_refuses_transactionally() {
        let mut source = Topology::new();
        let sheet = trimmed_nurbs_sheet(&mut source);
        let bytes = serialize_sheet(&source, sheet).unwrap();
        let mut document: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
        document["shells"][0]["body_class"] = serde_json::json!("solid");
        let malformed = serde_json::to_vec(&document).unwrap();
        let mut destination = Topology::new();
        destination.add_empty_solid();
        let counts_before = (
            destination.num_vertices(),
            destination.num_edges(),
            destination.num_wires(),
            destination.num_faces(),
            destination.num_shells(),
            destination.num_solids(),
        );

        let error = deserialize_sheet(&malformed, &mut destination).unwrap_err();

        assert!(matches!(
            error,
            IoError::Topology(remus_topology::TopologyError::BodyClassMismatch {
                entity: "sheet root",
                expected: "sheet",
                actual: "solid"
            })
        ));
        assert_eq!(
            (
                destination.num_vertices(),
                destination.num_edges(),
                destination.num_wires(),
                destination.num_faces(),
                destination.num_shells(),
                destination.num_solids(),
            ),
            counts_before
        );
    }

    #[test]
    fn v4_invalid_sheet_root_refuses_before_topology_mutation() {
        let mut source = Topology::new();
        let sheet = trimmed_nurbs_sheet(&mut source);
        let bytes = serialize_sheet(&source, sheet).unwrap();
        let mut document: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
        document["sheet_roots"][0] = serde_json::json!(usize::MAX);
        let malformed = serde_json::to_vec(&document).unwrap();
        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();

        let error = deserialize_sheet(&malformed, &mut destination).unwrap_err();

        assert!(error.to_string().contains("out-of-range shell index"));
        assert_eq!(destination.num_shells(), 1);
        assert_eq!(destination.num_solids(), 1);
        assert!(destination.is_empty_solid(sentinel));
    }

    #[test]
    fn solid_only_loader_refuses_v4_sheet_roots_without_mutation() {
        let mut source = Topology::new();
        let sheet = trimmed_nurbs_sheet(&mut source);
        let bytes = serialize_sheet(&source, sheet).unwrap();
        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();

        let error = deserialize_solids(&bytes, &mut destination).unwrap_err();

        assert!(
            error
                .to_string()
                .contains("does not accept sheet, wire, or compound roots")
        );
        assert_eq!(destination.num_shells(), 1);
        assert_eq!(destination.num_solids(), 1);
        assert!(destination.is_empty_solid(sentinel));
    }

    #[test]
    fn v4_sheet_root_count_obeys_import_limits_before_mutation() {
        let mut source = Topology::new();
        let sheet = source.add_shell(Shell::empty());
        source
            .set_shell_body_class(sheet, BodyClass::Sheet)
            .unwrap();
        let bytes = serialize_sheets(&source, &[sheet, sheet]).unwrap();
        let limits = ImportLimits {
            max_input_bytes: bytes.len(),
            max_model_entities: 1,
            ..ImportLimits::default()
        };
        let mut destination = Topology::new();

        let error = deserialize_sheets_with_limits(&bytes, &mut destination, limits).unwrap_err();

        assert!(matches!(
            error,
            IoError::LimitExceeded {
                resource: "arena sheet roots",
                actual: 2,
                limit: 1,
            }
        ));
        assert_eq!(destination.num_shells(), 0);
    }

    #[test]
    fn sheet_tagged_solid_boundary_refuses_transactionally() {
        let mut source = Topology::new();
        let solid = make_box(&mut source, 1.0, 1.0, 1.0).unwrap();
        let bytes = serialize_solid(&source, solid).unwrap();
        let mut document: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
        document["shells"][0]["body_class"] = serde_json::Value::String("sheet".into());
        let tagged = serde_json::to_vec(&document).unwrap();
        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();

        let error = deserialize_solid(&tagged, &mut destination).unwrap_err();

        assert!(matches!(
            error,
            IoError::Topology(remus_topology::TopologyError::BodyClassMismatch {
                entity: "solid shell",
                expected: "solid",
                actual: "sheet"
            })
        ));
        assert_eq!(destination.num_solids(), 1);
        assert!(destination.is_empty_solid(sentinel));
    }

    #[test]
    fn v3_roundtrip_preserves_loop_identity_and_two_seam_pcurve_branches() {
        let mut source = Topology::new();
        let solid = make_cylinder(&mut source, 1.0, 2.0).unwrap();
        let (face, seam) = cylinder_seam(&source, solid);
        source
            .set_pcurve_oriented(seam, face, true, seam_branch(0.0, false))
            .unwrap();
        source
            .set_pcurve_oriented(seam, face, false, seam_branch(std::f64::consts::TAU, true))
            .unwrap();
        let lifted_use = source
            .coedges_of_edge(seam)
            .into_iter()
            .find(|&coedge| !source.coedge(coedge).unwrap().is_forward())
            .unwrap();
        source
            .set_coedge_periodic_winding(lifted_use, remus_topology::PeriodicWinding::new(1, 0))
            .unwrap();

        let bytes = serialize_solid(&source, solid).unwrap();
        let encoded: SerializedDocumentV3 = serde_json::from_slice(&bytes).unwrap();
        assert_eq!(encoded.version, FORMAT_VERSION);
        assert_eq!(
            encoded
                .boundary_authority
                .coedges
                .iter()
                .filter(|coedge| coedge.pcurve.is_some())
                .count(),
            2
        );

        let mut restored_topology = Topology::new();
        let restored = deserialize_solid(&bytes, &mut restored_topology).unwrap();
        let (restored_face, restored_seam) = cylinder_seam(&restored_topology, restored);
        let loops = restored_topology.loops_of_face(restored_face).unwrap();
        assert_eq!(loops.len(), 1);
        assert_eq!(
            restored_topology.face(restored_face).unwrap().outer_loop(),
            Some(loops[0])
        );
        let uses: Vec<_> = restored_topology
            .face_loop(loops[0])
            .unwrap()
            .coedges()
            .iter()
            .filter_map(|&coedge_id| {
                let coedge = restored_topology.coedge(coedge_id).unwrap();
                (coedge.edge() == restored_seam).then_some((coedge_id, coedge.is_forward()))
            })
            .collect();
        assert_eq!(uses.len(), 2);
        for (coedge_id, forward) in uses {
            let branch = restored_topology.coedge_pcurve(coedge_id).unwrap().unwrap();
            assert_eq!(branch.t_start().to_bits(), 0.25_f64.to_bits());
            assert_eq!(branch.t_end().to_bits(), 1.75_f64.to_bits());
            let uv = branch.evaluate(1.0);
            let expected_u = if forward { 0.0 } else { std::f64::consts::TAU };
            assert_eq!(uv.x().to_bits(), expected_u.to_bits());
            assert_eq!(
                uv.y().to_bits(),
                if forward { 1.0 } else { -1.0_f64 }.to_bits()
            );
            assert_eq!(
                restored_topology
                    .coedge(coedge_id)
                    .unwrap()
                    .periodic_winding(),
                if forward {
                    remus_topology::PeriodicWinding::ZERO
                } else {
                    remus_topology::PeriodicWinding::new(1, 0)
                }
            );
        }
        assert!(matches!(
            restored_topology.pcurve(restored_seam, restored_face),
            Err(remus_topology::TopologyError::SeamPcurveAmbiguous { .. })
        ));
        let boundary =
            remus_topology::validation::validate_boundary_authority(&restored_topology).unwrap();
        assert_eq!(boundary.faces, restored_topology.num_faces());
        assert_eq!(boundary.loops, restored_topology.num_loops());
        assert_eq!(boundary.coedges, restored_topology.num_coedges());
        assert_eq!(boundary.seam_edges, 1);
        assert_eq!(boundary.stored_seam_branches, 2);
    }

    #[test]
    fn v3_boundary_tamper_is_rejected_before_live_topology_mutation() {
        let mut source = Topology::new();
        let solid = make_cylinder(&mut source, 1.0, 2.0).unwrap();
        let bytes = serialize_solid(&source, solid).unwrap();
        let mut encoded: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
        let forward = encoded["boundary_authority"]["coedges"][0]["forward"]
            .as_bool()
            .unwrap();
        encoded["boundary_authority"]["coedges"][0]["forward"] = (!forward).into();
        let tampered = serde_json::to_vec(&encoded).unwrap();

        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();
        let counts = (
            destination.num_vertices(),
            destination.num_edges(),
            destination.num_faces(),
            destination.num_loops(),
            destination.num_coedges(),
            destination.num_solids(),
        );
        let error = deserialize_solid(&tampered, &mut destination).unwrap_err();

        assert!(
            error
                .to_string()
                .contains("disagrees with its restored wire use")
        );
        assert!(destination.solid(sentinel).is_ok());
        assert_eq!(
            (
                destination.num_vertices(),
                destination.num_edges(),
                destination.num_faces(),
                destination.num_loops(),
                destination.num_coedges(),
                destination.num_solids(),
            ),
            counts
        );
    }

    #[test]
    fn v3_invalid_embedded_pcurve_is_rejected_before_live_topology_mutation() {
        let mut source = Topology::new();
        let solid = make_cylinder(&mut source, 1.0, 2.0).unwrap();
        let (face, seam) = cylinder_seam(&source, solid);
        source
            .set_pcurve_oriented(seam, face, true, seam_branch(0.0, false))
            .unwrap();
        let bytes = serialize_solid(&source, solid).unwrap();
        let mut encoded: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
        let pcurve = encoded["boundary_authority"]["coedges"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find_map(|coedge| coedge.get_mut("pcurve"))
            .unwrap();
        pcurve["curve"] = serde_json::json!({
            "Circle": { "center": [0.0, 0.0], "radius": -1.0 }
        });
        let tampered = serde_json::to_vec(&encoded).unwrap();

        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();
        let counts = (
            destination.num_vertices(),
            destination.num_edges(),
            destination.num_faces(),
            destination.num_loops(),
            destination.num_coedges(),
            destination.num_solids(),
        );
        let error = deserialize_solid(&tampered, &mut destination).unwrap_err();

        assert!(error.to_string().contains("invalid definition"));
        assert!(destination.solid(sentinel).is_ok());
        assert_eq!(
            (
                destination.num_vertices(),
                destination.num_edges(),
                destination.num_faces(),
                destination.num_loops(),
                destination.num_coedges(),
                destination.num_solids(),
            ),
            counts
        );
    }

    #[test]
    fn v3_export_refuses_an_invalid_embedded_pcurve() {
        let mut source = Topology::new();
        let solid = make_cylinder(&mut source, 1.0, 2.0).unwrap();
        let (face, seam) = cylinder_seam(&source, solid);
        let poisoned = Circle2D::new(Point2::new(0.0, 0.0), f64::NAN).unwrap();
        source
            .set_pcurve_oriented(
                seam,
                face,
                true,
                PCurve::new(Curve2D::Circle(poisoned), 0.0, 1.0),
            )
            .unwrap();

        let error = serialize_solid(&source, solid).unwrap_err();

        assert!(error.to_string().contains("invalid definition"));
    }

    #[test]
    fn deserialize_limits_fail_before_topology_mutation() {
        let mut source = Topology::new();
        let solid = make_box(&mut source, 10.0, 20.0, 30.0).unwrap();
        let bytes = serialize_solid(&source, solid).unwrap();
        let limits = ImportLimits {
            max_input_bytes: bytes.len(),
            max_model_entities: 1,
            ..ImportLimits::default()
        };
        let mut destination = Topology::new();
        let error = deserialize_solid_with_limits(&bytes, &mut destination, limits).unwrap_err();
        assert!(matches!(error, IoError::LimitExceeded { .. }));
        assert_eq!(destination.num_vertices(), 0);
        assert_eq!(destination.num_edges(), 0);
        assert_eq!(destination.num_faces(), 0);
        assert_eq!(destination.num_solids(), 0);
    }

    #[test]
    fn deserialize_rejects_oversized_input_before_json_parse() {
        let limits = ImportLimits {
            max_input_bytes: 2,
            ..ImportLimits::default()
        };
        let mut topo = Topology::new();
        let error = deserialize_solid_with_limits(b"{}\n", &mut topo, limits).unwrap_err();
        assert!(matches!(
            error,
            IoError::LimitExceeded {
                resource: "input bytes",
                ..
            }
        ));
        assert_eq!(topo.num_solids(), 0);
    }

    #[test]
    fn malformed_document_is_atomic() {
        let mut source = Topology::new();
        let solid = make_box(&mut source, 10.0, 20.0, 30.0).unwrap();
        let bytes = serialize_solid(&source, solid).unwrap();
        let mut document: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
        document["wires"][0]["edges"][0]["edge"] = serde_json::json!(usize::MAX);
        let malformed = serde_json::to_vec(&document).unwrap();

        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();
        let before = destination.clone();
        let error = deserialize_solid(&malformed, &mut destination).unwrap_err();

        assert!(matches!(error, IoError::ParseError { .. }));
        assert_eq!(destination.num_vertices(), before.num_vertices());
        assert_eq!(destination.num_edges(), before.num_edges());
        assert_eq!(destination.num_wires(), before.num_wires());
        assert_eq!(destination.num_faces(), before.num_faces());
        assert_eq!(destination.num_shells(), before.num_shells());
        assert_eq!(destination.num_solids(), before.num_solids());
        assert!(destination.is_empty_solid(sentinel));
    }

    #[test]
    fn structurally_invalid_nurbs_is_rejected_atomically() {
        let mut source = Topology::new();
        let solid = make_box(&mut source, 10.0, 20.0, 30.0).unwrap();
        let bytes = serialize_solid(&source, solid).unwrap();
        let mut document: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
        document["edges"][0]["curve"] = serde_json::json!({
            "NurbsCurve": {
                "degree": 2,
                "knots": [],
                "control_points": [],
                "weights": []
            }
        });
        let malformed = serde_json::to_vec(&document).unwrap();

        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();
        let error = deserialize_solid(&malformed, &mut destination).unwrap_err();

        assert!(matches!(error, IoError::ParseError { .. }));
        assert_eq!(destination.num_vertices(), 0);
        assert_eq!(destination.num_edges(), 0);
        assert_eq!(destination.num_solids(), 1);
        assert!(destination.is_empty_solid(sentinel));
    }

    #[test]
    fn legacy_arena_reconstructs_every_non_line_curve_class() {
        let circle =
            Circle3D::new(Point3::new(2.0, -1.0, 3.0), Vec3::new(0.0, 0.0, 1.0), 4.0).unwrap();
        let circle_range = (1.1, 0.35 + std::f64::consts::TAU);
        let bytes = single_edge_document(
            SerEdgeCurve::Circle(circle.clone()),
            circle.evaluate(circle_range.0),
            circle.evaluate(circle_range.1),
            false,
            None,
            None,
        );
        let (topology, edge) = restored_edge(&bytes);
        assert_trim_near(
            topology.edge(edge).unwrap().strict_domain().unwrap(),
            circle_range,
        );

        let ellipse = Ellipse3D::new(
            Point3::new(-3.0, 2.0, 1.0),
            Vec3::new(0.0, 1.0, 0.0),
            5.0,
            2.0,
        )
        .unwrap();
        let seam = 1.35;
        let seam_point = ellipse.evaluate(seam);
        let bytes = single_edge_document(
            SerEdgeCurve::Ellipse(ellipse),
            seam_point,
            seam_point,
            true,
            Some(1e-9),
            None,
        );
        let (topology, edge) = restored_edge(&bytes);
        assert_trim_near(
            topology.edge(edge).unwrap().strict_domain().unwrap(),
            (seam, seam + std::f64::consts::TAU),
        );

        let hyperbola = Hyperbola3D::new(
            Point3::new(1.0, 2.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            1.5,
        )
        .unwrap();
        let hyperbola_range = (-0.8, 1.2);
        let bytes = single_edge_document(
            SerEdgeCurve::Hyperbola(hyperbola.clone()),
            hyperbola.evaluate(hyperbola_range.0),
            hyperbola.evaluate(hyperbola_range.1),
            false,
            None,
            None,
        );
        let (topology, edge) = restored_edge(&bytes);
        assert_trim_near(
            topology.edge(edge).unwrap().strict_domain().unwrap(),
            hyperbola_range,
        );

        let parabola =
            Parabola3D::new(Point3::new(-2.0, 1.0, 4.0), Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
        let parabola_range = (3.0, -2.0);
        let bytes = single_edge_document(
            SerEdgeCurve::Parabola(parabola.clone()),
            parabola.evaluate(parabola_range.0),
            parabola.evaluate(parabola_range.1),
            false,
            None,
            None,
        );
        let (topology, edge) = restored_edge(&bytes);
        assert_trim_near(
            topology.edge(edge).unwrap().strict_domain().unwrap(),
            parabola_range,
        );

        let nurbs = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 1.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
            ],
            vec![1.0; 3],
        )
        .unwrap();
        let nurbs_range = (0.2, 0.8);
        let bytes = single_edge_document(
            SerEdgeCurve::NurbsCurve(nurbs.clone()),
            nurbs.evaluate(nurbs_range.0),
            nurbs.evaluate(nurbs_range.1),
            false,
            Some(1e-9),
            None,
        );
        let (topology, edge) = restored_edge(&bytes);
        assert_trim_near(
            topology.edge(edge).unwrap().strict_domain().unwrap(),
            nurbs_range,
        );

        // Legacy exporters rounded a natural endpoint independently from the
        // NURBS control point. A monotone carrier still gives one unique
        // branch; clamp only within the declared model tolerance and let the
        // full 3D residual certificate below enforce that bound.
        let rounded_start_range = (nurbs.domain().0, 0.8);
        let rounded_start =
            nurbs.evaluate(rounded_start_range.0) + remus_math::vec::Vec3::new(-5.0e-10, 0.0, 0.0);
        let bytes = single_edge_document(
            SerEdgeCurve::NurbsCurve(nurbs.clone()),
            rounded_start,
            nurbs.evaluate(rounded_start_range.1),
            false,
            Some(1e-7),
            None,
        );
        let (topology, edge) = restored_edge(&bytes);
        assert_trim_near(
            topology.edge(edge).unwrap().strict_domain().unwrap(),
            rounded_start_range,
        );

        let natural_reverse = (nurbs.domain().1, nurbs.domain().0);
        let bytes = single_edge_document(
            SerEdgeCurve::NurbsCurve(nurbs.clone()),
            nurbs.evaluate(natural_reverse.0),
            nurbs.evaluate(natural_reverse.1),
            false,
            Some(1e-9),
            None,
        );
        let (topology, edge) = restored_edge(&bytes);
        assert_eq!(
            topology.edge(edge).unwrap().strict_domain().unwrap(),
            natural_reverse
        );

        let line = single_edge_document(
            SerEdgeCurve::Line,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 3.0),
            false,
            None,
            Some((42.0, -17.0)),
        );
        let (topology, edge) = restored_edge(&line);
        assert_eq!(topology.edge(edge).unwrap().trim(), None);
        assert_eq!(
            topology.edge(edge).unwrap().strict_domain().unwrap(),
            (0.0, 1.0)
        );
    }

    #[test]
    fn explicit_arena_trim_is_certified_before_replay() {
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 3.0).unwrap();
        let trim = (-0.4, 0.7);
        let bytes = single_edge_document(
            SerEdgeCurve::Circle(circle.clone()),
            circle.evaluate(trim.0),
            circle.evaluate(trim.1),
            false,
            Some(1e-9),
            Some(trim),
        );
        let (topology, edge) = restored_edge(&bytes);
        assert_eq!(topology.edge(edge).unwrap().strict_domain().unwrap(), trim);

        let invalid = single_edge_document(
            SerEdgeCurve::Circle(circle.clone()),
            circle.evaluate(trim.0),
            circle.evaluate(trim.1),
            false,
            Some(1e-9),
            Some((0.1, 0.1)),
        );
        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();
        assert!(deserialize_solid(&invalid, &mut destination).is_err());
        assert_eq!(destination.num_edges(), 0);
        assert_eq!(destination.num_solids(), 1);
        assert!(destination.is_empty_solid(sentinel));
    }

    #[test]
    fn ambiguous_legacy_nurbs_and_corrupt_tolerance_rollback() {
        let folded = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 1.0, 0.0),
                Point3::new(0.0, 0.0, 0.0),
            ],
            vec![1.0; 3],
        )
        .unwrap();
        let ambiguous = single_edge_document(
            SerEdgeCurve::NurbsCurve(folded.clone()),
            folded.evaluate(0.2),
            folded.evaluate(0.4),
            false,
            Some(1e-9),
            None,
        );
        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();
        let error = deserialize_solid(&ambiguous, &mut destination).unwrap_err();
        assert!(error.to_string().contains("do not uniquely establish"));
        assert_eq!(destination.num_edges(), 0);
        assert!(destination.is_empty_solid(sentinel));

        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let mut corrupt: serde_json::Value = serde_json::from_slice(&single_edge_document(
            SerEdgeCurve::Circle(circle.clone()),
            circle.evaluate(0.0),
            circle.evaluate(1.0),
            false,
            None,
            None,
        ))
        .unwrap();
        corrupt["vertices"][1]["tolerance"] = serde_json::json!(-1.0);
        let corrupt = serde_json::to_vec(&corrupt).unwrap();
        let error = deserialize_solid(&corrupt, &mut destination).unwrap_err();
        assert!(error.to_string().contains("invalid tolerance"));
        assert_eq!(destination.num_edges(), 0);
        assert_eq!(destination.num_solids(), 1);
        assert!(destination.is_empty_solid(sentinel));
    }

    #[test]
    fn arena_writer_checks_vertex_tolerance_at_the_inclusive_limit() {
        for tolerance in [
            DEFAULT_MAX_ENTITY_TOLERANCE,
            DEFAULT_MAX_ENTITY_TOLERANCE.next_up(),
        ] {
            let mut source = Topology::new();
            let wire = remus_topology::builder::make_polygon_wire(
                &mut source,
                &[
                    Point3::new(0., 0., 0.),
                    Point3::new(1., 0., 0.),
                    Point3::new(0., 1., 0.),
                ],
                tolerance,
            )
            .unwrap();
            let result = serialize_wire(&source, wire);
            if tolerance == DEFAULT_MAX_ENTITY_TOLERANCE {
                deserialize_wire(&result.unwrap(), &mut Topology::new()).unwrap();
            } else {
                assert!(
                    result
                        .unwrap_err()
                        .to_string()
                        .contains("arena vertex 0 has invalid tolerance")
                );
            }
        }
    }

    #[test]
    fn oversized_arena_tolerances_are_rejected_atomically() {
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let bytes = single_edge_document(
            SerEdgeCurve::Circle(circle.clone()),
            circle.evaluate(0.0),
            circle.evaluate(1.0),
            false,
            Some(1e6),
            None,
        );
        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();

        let error = deserialize_solid(&bytes, &mut destination).unwrap_err();

        assert!(error.to_string().contains("maximum is"));
        assert_eq!(destination.num_vertices(), 0);
        assert_eq!(destination.num_edges(), 0);
        assert_eq!(destination.num_solids(), 1);
        assert!(destination.is_empty_solid(sentinel));
    }

    #[test]
    fn nonfinite_legacy_line_trim_is_rejected_atomically() {
        let bytes = single_edge_document(
            SerEdgeCurve::Line,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            false,
            None,
            None,
        );
        let mut document = parse_document(&bytes, ImportLimits::default()).unwrap();
        document.edges[0].trim = Some((f64::NAN, 1.0));

        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();
        let before = destination.clone();
        let error =
            replay_document(document, &mut destination, ImportLimits::default()).unwrap_err();

        assert!(error.to_string().contains("non-finite legacy trim"));
        assert_eq!(destination.num_vertices(), before.num_vertices());
        assert_eq!(destination.num_edges(), before.num_edges());
        assert_eq!(destination.num_solids(), before.num_solids());
        assert!(destination.is_empty_solid(sentinel));
    }

    #[test]
    fn roundtrip_cylinder_preserves_analytic_surface_exact() {
        let mut topo = Topology::new();
        let solid = make_cylinder(&mut topo, 7.5, 12.5).unwrap();

        let bytes = serialize_solid(&topo, solid).unwrap();
        let mut topo2 = Topology::new();
        let solid2 = deserialize_solid(&bytes, &mut topo2).unwrap();

        // The cylindrical surface must round-trip with the exact same frame.
        let mut cyl_orig = None;
        for fid in solid_faces(&topo, solid).unwrap() {
            if let FaceSurface::Cylinder(c) = topo.face(fid).unwrap().surface() {
                cyl_orig = Some(c.clone());
            }
        }
        let mut cyl_restored = None;
        for fid in solid_faces(&topo2, solid2).unwrap() {
            if let FaceSurface::Cylinder(c) = topo2.face(fid).unwrap().surface() {
                cyl_restored = Some(c.clone());
            }
        }
        let a = cyl_orig.expect("orig has cylinder");
        let b = cyl_restored.expect("restored has cylinder");
        assert_eq!(a.radius().to_bits(), b.radius().to_bits());
        for i in 0..3 {
            assert_eq!(a.origin().0[i].to_bits(), b.origin().0[i].to_bits());
            assert_eq!(a.axis().0[i].to_bits(), b.axis().0[i].to_bits());
            assert_eq!(a.x_axis().0[i].to_bits(), b.x_axis().0[i].to_bits());
            assert_eq!(a.y_axis().0[i].to_bits(), b.y_axis().0[i].to_bits());
        }
    }

    #[test]
    fn v1_minimal_document_remains_readable() {
        let bytes = br#"{"version":1,"vertices":[],"edges":[],"wires":[],"faces":[],"shells":[{"faces":[]}],"outer_shell":0,"inner_shells":[],"pcurves":[]}"#;
        let mut topo = Topology::new();

        let solid = deserialize_solid(bytes, &mut topo).unwrap();

        assert!(topo.is_empty_solid(solid));
        assert_eq!(topo.num_solids(), 1);
        assert_eq!(topo.num_shells(), 1);
    }

    #[test]
    fn deserialize_solid_accepts_single_root_v3_document() {
        let mut source = Topology::new();
        let solid = source.add_empty_solid();
        let bytes = serialize_solids(&source, &[solid]).unwrap();
        let mut destination = Topology::new();

        let restored = deserialize_solid(&bytes, &mut destination).unwrap();

        assert!(destination.is_empty_solid(restored));
    }

    #[test]
    fn v3_multi_solid_roundtrip_preserves_root_order_and_duplicates() {
        let mut source = Topology::new();
        let first = make_box(&mut source, 1.0, 2.0, 3.0).unwrap();
        let second = make_cylinder(&mut source, 2.0, 4.0).unwrap();
        let bytes = serialize_solids(&source, &[second, first, second]).unwrap();
        assert_eq!(
            serde_json::from_slice::<VersionHeader>(&bytes)
                .unwrap()
                .version,
            FORMAT_VERSION
        );

        let mut destination = Topology::new();
        let sentinel = destination.add_empty_solid();
        let roots = deserialize_solids(&bytes, &mut destination).unwrap();

        assert_eq!(roots.len(), 3);
        assert_eq!(roots[0], roots[2]);
        assert_ne!(roots[0], roots[1]);
        assert!(roots[0].index() > sentinel.index());
        assert_eq!(
            face_type_histogram(&destination, roots[0]),
            face_type_histogram(&source, second)
        );
        assert_eq!(
            face_type_histogram(&destination, roots[1]),
            face_type_histogram(&source, first)
        );
    }

    #[test]
    fn v3_roundtrip_preserves_topology_shared_by_distinct_solids() {
        let mut source = Topology::new();
        let first = make_box(&mut source, 1.0, 2.0, 3.0).unwrap();
        let shared_shell = source.solid(first).unwrap().outer_shell();
        let second = source.add_solid(Solid::new(shared_shell, Vec::new()));
        let bytes = serialize_solids(&source, &[first, second]).unwrap();
        let mut destination = Topology::new();

        let restored = deserialize_solids(&bytes, &mut destination).unwrap();

        assert_eq!(restored.len(), 2);
        assert_ne!(restored[0], restored[1]);
        assert_eq!(destination.num_shells(), 1);
        assert_eq!(
            destination.solid(restored[0]).unwrap().outer_shell(),
            destination.solid(restored[1]).unwrap().outer_shell()
        );
    }

    #[test]
    fn v2_mixed_roots_golden_remains_readable_and_rewrites_stably_as_v3() {
        let golden = include_str!("../tests/data/arena_v2_multi_compound.json").trim_end();
        let mut destination = Topology::new();
        let restored = deserialize_document(golden.as_bytes(), &mut destination).unwrap();
        assert_eq!(restored.solids.len(), 1);
        assert_eq!(restored.compounds.len(), 1);
        assert!(destination.is_empty_solid(restored.solids[0]));
        let restored_compound = destination.compound(restored.compounds[0]).unwrap();
        assert_eq!(restored_compound.solids().len(), 1);
        assert!(destination.is_empty_solid(restored_compound.solids()[0]));
        assert_ne!(restored.solids[0], restored_compound.solids()[0]);

        let v3 = serialize_document(&destination, &restored.solids, &restored.compounds).unwrap();
        assert_eq!(
            serde_json::from_slice::<VersionHeader>(&v3)
                .unwrap()
                .version,
            FORMAT_VERSION
        );
        let mut second_destination = Topology::new();
        let second = deserialize_document(&v3, &mut second_destination).unwrap();
        let roundtrip =
            serialize_document(&second_destination, &second.solids, &second.compounds).unwrap();
        assert_eq!(roundtrip, v3);
    }

    #[test]
    fn invalid_v2_solid_root_does_not_mutate_topology() {
        let bytes = br#"{"version":2,"vertices":[],"edges":[],"wires":[],"faces":[],"shells":[{"faces":[]}],"solids":[{"outer_shell":0,"inner_shells":[]}],"solid_roots":[1],"compounds":[],"pcurves":[]}"#;
        let mut destination = Topology::new();
        destination.add_empty_solid();
        let counts_before = (destination.num_shells(), destination.num_solids());

        let error = deserialize_solids(bytes, &mut destination).unwrap_err();

        assert!(error.to_string().contains("out-of-range solid index 1"));
        assert_eq!(
            (destination.num_shells(), destination.num_solids()),
            counts_before
        );
    }

    #[test]
    fn invalid_v2_compound_member_does_not_mutate_topology() {
        let bytes = br#"{"version":2,"vertices":[],"edges":[],"wires":[],"faces":[],"shells":[{"faces":[]}],"solids":[{"outer_shell":0,"inner_shells":[]}],"solid_roots":[],"compounds":[{"solids":[1]}],"pcurves":[]}"#;
        let mut destination = Topology::new();
        destination.add_empty_solid();
        let counts_before = (
            destination.num_shells(),
            destination.num_solids(),
            destination.num_compounds(),
        );

        let error = deserialize_document(bytes, &mut destination).unwrap_err();

        assert!(error.to_string().contains("out-of-range solid index 1"));
        assert_eq!(
            (
                destination.num_shells(),
                destination.num_solids(),
                destination.num_compounds(),
            ),
            counts_before
        );
    }

    #[test]
    fn admissible_vertex_tolerances_round_trip_bit_exactly() {
        // serde_json's default float path can round the last bit on parse;
        // the `float_roundtrip` feature is load-bearing for the arena
        // format's exact-replay contract. The first six values are measured
        // to lose a bit without it (serde_json 1.0.151); the sweep keeps the
        // test honest if the printer/parser changes.
        let known_bad = [
            2.321_710_310_996_591_2e-7,
            1.360_502_408_555_352_7e-8,
            1.621_364_684_473_496_4e-9,
            1.021_981_500_474_656_4e-7,
            9.454_133_714_726_404e-8,
            1.037_389_917_956_039_5e-6,
        ];
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut splitmix = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let sweep = (0..64).map(|_| {
            let mantissa = (splitmix() >> 11) as f64 / (1u64 << 53) as f64;
            10f64.powf(-9.0 + mantissa * 5.0)
        });
        for tolerance in known_bad.into_iter().chain(sweep) {
            let mut topo = Topology::new();
            let solid = make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
            let vertex = topo.vertex_id_from_index(0).expect("box has a vertex 0");
            topo.vertex_mut(vertex)
                .unwrap()
                .set_tolerance(tolerance)
                .unwrap();

            let bytes = serialize_solid(&topo, solid).unwrap();
            let mut restored = Topology::new();
            let restored_solid = deserialize_solid(&bytes, &mut restored).unwrap();
            let restored_vertex = restored
                .vertex_id_from_index(0)
                .expect("restored box has a vertex 0");
            let restored_tolerance = restored.vertex(restored_vertex).unwrap().tolerance();
            assert_eq!(
                restored_tolerance.to_bits(),
                tolerance.to_bits(),
                "vertex tolerance {tolerance:e} lost precision through the arena round-trip",
            );
            // And the re-serialization of the restored document is
            // byte-identical, so chained replays cannot drift.
            let restored_bytes = serialize_solid(&restored, restored_solid).unwrap();
            assert_eq!(
                restored_bytes, bytes,
                "round-tripped document with tolerance {tolerance:e} is not byte-identical",
            );
        }
    }

    fn topology_counts(topo: &Topology) -> (usize, usize, usize, usize, usize, usize) {
        (
            topo.num_vertices(),
            topo.num_edges(),
            topo.num_wires(),
            topo.num_faces(),
            topo.num_shells(),
            topo.num_solids(),
        )
    }

    fn document_total_entities(bytes: &[u8]) -> usize {
        let value: serde_json::Value = serde_json::from_slice(bytes).unwrap();
        let array_len = |key: &str| {
            value
                .get(key)
                .and_then(|v| v.as_array())
                .map_or(0, std::vec::Vec::len)
        };
        let authority = value.get("boundary_authority");
        let loops = authority
            .and_then(|a| a.get("loops"))
            .and_then(|v| v.as_array())
            .map_or(0, std::vec::Vec::len);
        let coedges = authority
            .and_then(|a| a.get("coedges"))
            .and_then(|v| v.as_array())
            .map_or(0, std::vec::Vec::len);
        array_len("vertices")
            + array_len("edges")
            + array_len("wires")
            + array_len("faces")
            + array_len("shells")
            + array_len("solids")
            + array_len("compounds")
            + loops
            + coedges
    }

    #[test]
    fn perf_i03_borrowed_serialization_is_byte_stable_across_repeated_calls() {
        // Small analytic solid, duplicate roots, and shared topology.
        let mut topo = Topology::new();
        let first = make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
        let second = make_cylinder(&mut topo, 2.0, 4.0).unwrap();
        let counts_before = topology_counts(&topo);

        let once = serialize_solids(&topo, &[second, first, second]).unwrap();
        let twice = serialize_solids(&topo, &[second, first, second]).unwrap();
        assert_eq!(once, twice, "repeated serialization must be byte-identical");
        assert_eq!(
            topology_counts(&topo),
            counts_before,
            "serialization must not mutate the source"
        );
        assert_eq!(
            serde_json::from_slice::<VersionHeader>(&once)
                .unwrap()
                .version,
            FORMAT_VERSION
        );

        // Independent validation: entity relationships and geometry.
        let mut restored = Topology::new();
        let roots = deserialize_solids(&once, &mut restored).unwrap();
        assert_eq!(roots.len(), 3);
        assert_eq!(roots[0], roots[2]);
        assert_ne!(roots[0], roots[1]);
        assert_eq!(
            face_type_histogram(&restored, roots[0]),
            face_type_histogram(&topo, second)
        );
        assert_eq!(
            face_type_histogram(&restored, roots[1]),
            face_type_histogram(&topo, first)
        );
        let volume = remus_operations::measure::solid_volume(&restored, roots[1], 0.01).unwrap();
        assert!((volume - 6.0).abs() < 1e-9, "box volume {volume}");
        let report = remus_operations::validate::validate_solid(&restored, roots[1]).unwrap();
        assert!(
            report.issues.is_empty(),
            "restored box must validate: {:?}",
            report.issues
        );
        // Re-serialization of the restored document is stable.
        let rewritten = serialize_solids(&restored, &roots).unwrap();
        assert_eq!(rewritten, once);

        // Sheet and wire roots preserve class, order, and duplicates.
        let mut sheet_topo = Topology::new();
        let sheet = trimmed_nurbs_sheet(&mut sheet_topo);
        let sheet_bytes = serialize_sheets(&sheet_topo, &[sheet, sheet]).unwrap();
        assert_eq!(
            sheet_bytes,
            serialize_sheets(&sheet_topo, &[sheet, sheet]).unwrap()
        );
        let mut sheet_restored = Topology::new();
        let sheets = deserialize_sheets(&sheet_bytes, &mut sheet_restored).unwrap();
        assert_eq!(sheets.len(), 2);
        assert_eq!(sheets[0], sheets[1]);

        let mut wire_topo = Topology::new();
        let wire = remus_topology::builder::make_regular_polygon_wire(&mut wire_topo, 2.0, 5, 1e-7)
            .unwrap();
        let wire_bytes = serialize_wires(&wire_topo, &[wire, wire]).unwrap();
        assert_eq!(
            wire_bytes,
            serialize_wires(&wire_topo, &[wire, wire]).unwrap()
        );
        let mut wire_restored = Topology::new();
        let wires = deserialize_wires(&wire_bytes, &mut wire_restored).unwrap();
        assert_eq!(wires.len(), 2);
        assert_eq!(wires[0], wires[1]);
    }

    #[test]
    fn entity_limit_precedes_copying_names() {
        let mut topo = Topology::new();
        let first = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let second = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        let attr = remus_topology::attributes::EntityAttributes {
            name: Some("x".repeat(8192)),
            color: None,
        };
        let face = solid_faces(&topo, first).unwrap()[0];
        topo.set_face_attributes(face, attr.clone()).unwrap();
        topo.set_solid_attributes(first, attr).unwrap();
        let limits = ImportLimits {
            max_model_entities: 100,
            max_input_bytes: 4096,
            ..ImportLimits::default()
        };
        ENCODED_ATTRIBUTES.with(|count| count.set(0));
        let err = serialize_solids_with_limits(&topo, &[first, second], limits).unwrap_err();
        assert!(
            matches!(
                err,
                IoError::LimitExceeded {
                    resource: "arena total entities",
                    actual: 101,
                    ..
                }
            ),
            "{err}"
        );
        assert_eq!(ENCODED_ATTRIBUTES.with(std::cell::Cell::get), 0);
        serialize_solids(&topo, &[first, second]).unwrap();
        assert_eq!(ENCODED_ATTRIBUTES.with(std::cell::Cell::get), 2);
    }

    #[test]
    fn sparse_attributes_follow_local_order_even_with_repeated_roots() {
        use remus_topology::attributes::EntityAttributes;

        let mut topo = Topology::new();
        let a = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let b = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        for (id, label) in [(a, "first"), (b, "second")] {
            let attr = EntityAttributes {
                name: Some(label.into()),
                color: None,
            };
            topo.set_solid_attributes(id, attr.clone()).unwrap();
            for i in [4, 1] {
                let face = solid_faces(&topo, id).unwrap()[i];
                topo.set_face_attributes(face, attr.clone()).unwrap();
            }
        }
        let mut builder = Builder::new(&topo);
        for id in [b, b, a, b] {
            builder.intern_solid(id).unwrap();
        }
        let attrs = builder.attributes.unwrap().encode();
        let names = |rows: Vec<(usize, SerEntityAttributes)>| {
            rows.into_iter()
                .map(|(i, attr)| (i, attr.name.unwrap()))
                .collect::<Vec<_>>()
        };
        assert_eq!(
            names(attrs.solids),
            [(0, "second".into()), (1, "first".into())]
        );
        assert_eq!(
            names(attrs.faces),
            [
                (1, "second".into()),
                (4, "second".into()),
                (7, "first".into()),
                (10, "first".into())
            ]
        );
    }

    #[test]
    fn perf_i03_cavity_attributes_journal_and_shared_topology_roundtrip() {
        // Cavity: a solid with an explicit inner (cavity) shell. The inner
        // shell reuses an existing shell so the document exercises shared
        // topology across the outer/inner boundary.
        let mut topo = Topology::new();
        let outer_solid = make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
        let outer_shell = topo.solid(outer_solid).unwrap().outer_shell();
        let cavity_solid = topo.add_solid(Solid::new(outer_shell, vec![outer_shell]));
        // Attributes on a solid and on one of its faces.
        let face = solid_faces(&topo, outer_solid).unwrap()[0];
        topo.set_solid_attributes(
            cavity_solid,
            remus_topology::attributes::EntityAttributes {
                name: Some("cavity".to_owned()),
                color: None,
            },
        )
        .unwrap();
        topo.set_face_attributes(
            face,
            remus_topology::attributes::EntityAttributes {
                name: Some("wall".to_owned()),
                color: Some(remus_topology::attributes::ColorRgb::new(0.2, 0.4, 0.6).unwrap()),
            },
        )
        .unwrap();

        let bytes = serialize_solids(&topo, &[cavity_solid, outer_solid]).unwrap();
        assert_eq!(
            bytes,
            serialize_solids(&topo, &[cavity_solid, outer_solid]).unwrap()
        );
        let mut restored = Topology::new();
        let roots = deserialize_solids(&bytes, &mut restored).unwrap();
        assert_eq!(roots.len(), 2);
        let cavity = restored.solid(roots[0]).unwrap();
        assert_eq!(cavity.inner_shells().len(), 1);
        assert_eq!(cavity.outer_shell(), cavity.inner_shells()[0]);
        let name = restored
            .attributes()
            .solid(roots[0])
            .and_then(|a| a.name.clone())
            .unwrap();
        assert_eq!(name, "cavity");
        // Journal and persistent references survive alongside the arena
        // document (naming codec is unchanged; this pins the pairing).
        let reference = remus_topology::naming::PersistentRef::operation_output(
            remus_topology::journal::OpId::from_value(7),
            remus_topology::journal::EntityKind::Face,
            3,
        );
        let encoded = crate::naming_io::serialize_persistent_ref(&reference).unwrap();
        assert_eq!(
            crate::naming_io::deserialize_persistent_ref(&encoded).unwrap(),
            reference
        );
    }

    #[test]
    fn perf_i03_serialize_limits_hit_boundaries_without_mutation() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 10.0, 20.0, 30.0).unwrap();
        let baseline = serialize_solid(&topo, solid).unwrap();
        let total = document_total_entities(&baseline);
        assert!(total > 2, "fixture must have headroom for below/at/above");
        let counts_before = topology_counts(&topo);

        // Entity budget: below refuses, at and above succeed with identical bytes.
        let below_entities = ImportLimits {
            max_input_bytes: baseline.len(),
            max_model_entities: total - 1,
            ..ImportLimits::default()
        };
        let error = serialize_solid_with_limits(&topo, solid, below_entities).unwrap_err();
        assert!(
            matches!(error, IoError::LimitExceeded { .. }),
            "entity budget below must refuse: {error}"
        );
        assert_eq!(topology_counts(&topo), counts_before);

        for limit in [total, total + 1] {
            let limits = ImportLimits {
                max_input_bytes: baseline.len(),
                max_model_entities: limit,
                ..ImportLimits::default()
            };
            let bytes = serialize_solid_with_limits(&topo, solid, limits).unwrap();
            assert_eq!(bytes, baseline, "limit {limit} must preserve bytes");
        }

        // Byte budget: below refuses, at and above succeed with identical bytes.
        let below_bytes = ImportLimits {
            max_input_bytes: baseline.len() - 1,
            ..ImportLimits::default()
        };
        let error = serialize_solid_with_limits(&topo, solid, below_bytes).unwrap_err();
        assert!(
            matches!(
                error,
                IoError::LimitExceeded {
                    resource: "arena document bytes",
                    ..
                }
            ),
            "byte budget below must refuse: {error}"
        );
        assert_eq!(topology_counts(&topo), counts_before);

        for limit in [baseline.len(), baseline.len() + 1] {
            let limits = ImportLimits {
                max_input_bytes: limit,
                ..ImportLimits::default()
            };
            let bytes = serialize_solid_with_limits(&topo, solid, limits).unwrap();
            assert_eq!(bytes, baseline, "byte limit {limit} must preserve bytes");
        }
    }

    #[test]
    fn perf_i03_serialize_refusals_leave_source_untouched() {
        // Out-of-range root: the foreign topology owns fewer solids than the
        // requested index, so lookup fails before any gathering.
        let mut source = Topology::new();
        let _first = make_box(&mut source, 1.0, 1.0, 1.0).unwrap();
        let second = make_box(&mut source, 2.0, 2.0, 2.0).unwrap();
        let counts_before = topology_counts(&source);
        let mut foreign = Topology::new();
        foreign.add_empty_solid();
        let foreign_counts = topology_counts(&foreign);

        let error = serialize_solid(&foreign, second).unwrap_err();
        assert_eq!(topology_counts(&source), counts_before);
        assert_eq!(topology_counts(&foreign), foreign_counts);
        // Repeated refusal is stable and still leaks no partial success.
        let again = serialize_solid(&foreign, second).unwrap_err();
        assert_eq!(error.to_string(), again.to_string());

        // Body-class mismatch refuses without mutation.
        let mut topo = Topology::new();
        let boxed = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let solid_shell = topo.solid(boxed).unwrap().outer_shell();
        let counts = topology_counts(&topo);
        let error = serialize_sheet(&topo, solid_shell).unwrap_err();
        assert!(error.to_string().contains("sheet root"));
        assert_eq!(topology_counts(&topo), counts);

        // Invalid embedded pcurve refuses without mutation.
        let mut poisoned = Topology::new();
        let cylinder = make_cylinder(&mut poisoned, 1.0, 2.0).unwrap();
        let (face, seam) = cylinder_seam(&poisoned, cylinder);
        let bad = Circle2D::new(Point2::new(0.0, 0.0), f64::NAN).unwrap();
        poisoned
            .set_pcurve_oriented(
                seam,
                face,
                true,
                PCurve::new(Curve2D::Circle(bad), 0.0, 1.0),
            )
            .unwrap();
        let counts = topology_counts(&poisoned);
        let error = serialize_solid(&poisoned, cylinder).unwrap_err();
        assert!(error.to_string().contains("invalid definition"));
        assert_eq!(topology_counts(&poisoned), counts);
    }
}
