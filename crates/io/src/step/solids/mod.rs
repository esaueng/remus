//! Whether a STEP file holds closed solids.
//!
//! [`check_step_solids`] reads everything a file states about shape, meshes
//! and measures it, and says in one word what it is. Nothing is repaired.
//! [`repair_step_solids`] closes the gaps of a file that holds none, or says
//! why it cannot.
//!
//! Tier: native, and compiled for wasm32 too: no package of this repository
//! exports it, programs that build these crates themselves may. Document in,
//! report out: no session is involved.

mod measure;
mod repair;
mod sides;

use remus_operations::measure::solid_volume;
use remus_operations::tessellate::TriangleMesh;
use remus_topology::Topology;

pub use self::repair::{
    StepRepair, StepRepairDoubt, StepRepairError, StepRepairMethod, StepRepairOptions,
    StepRepairRefusal, StepRepairReport, StepShapeCounts, repair_step_solids,
};

use self::measure::{ExactVolume, MeshRequest, Survey, survey};
use super::reader::StepImportDiagnostic;
use super::reader::loose_surfaces::LooseSurface;
use super::reader::shape::{Shape, ShapeRefusal, read_shape};
use super::reader::unread_faces::UnreadFace;
use crate::ImportLimits;

/// What [`check_step_solids`] may cost and gives back.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub struct StepCheckOptions {
    /// What reading the file may cost.
    pub limits: ImportLimits,
    /// How far a triangle may lie from its face, in millimetres. `None`
    /// takes a five-hundredth of the part's diagonal.
    pub deflection: Option<f64>,
    /// Whether to hand out the triangles every face was checked with
    /// ([`StepSolidCheck::triangles`]).
    pub keep_triangles: bool,
    exact_volume: Option<ExactVolume>,
}

impl Default for StepCheckOptions {
    fn default() -> Self {
        Self {
            limits: ImportLimits::default(),
            deflection: None,
            keep_triangles: true,
            exact_volume: None,
        }
    }
}

impl StepCheckOptions {
    /// These options under other import limits.
    #[must_use]
    pub const fn with_limits(mut self, limits: ImportLimits) -> Self {
        self.limits = limits;
        self
    }

    /// These options with triangles within `deflection` millimetres.
    #[must_use]
    pub const fn with_deflection(mut self, deflection: f64) -> Self {
        self.deflection = Some(deflection);
        self
    }

    /// These options with or without the triangles in the result.
    #[must_use]
    pub const fn with_triangles(mut self, keep: bool) -> Self {
        self.keep_triangles = keep;
        self
    }

    /// These options with volumes integrated over the faces themselves, not
    /// read from their triangles.
    ///
    /// A program that never calls this is linked without the integration,
    /// which would be a good part of what the check adds to one for the
    /// browser. The outcome does not need it.
    #[must_use]
    pub fn with_exact_volumes(mut self) -> Self {
        self.exact_volume = Some(solid_volume);
        self
    }
}

/// Why a file says nothing about solids.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum StepUnreadable {
    /// The file is damaged: it is no STEP file, ends too early, or refers to
    /// entities it does not hold and has no face that can do without them.
    Damaged {
        /// What is wrong.
        reason: String,
    },
    /// The file is whole, but its statements contradict each other, so that
    /// no shape fits them: an edge that misses its own ends, for example, or
    /// a loop whose edges do not follow each other.
    Contradictory {
        /// What does not fit.
        reason: String,
    },
    /// Nothing is known to be wrong with the file: it holds something this
    /// reader does not build.
    Unsupported {
        /// What it holds.
        reason: String,
    },
    /// Nothing is known to be wrong with the file: reading it takes more than
    /// [`StepCheckOptions::limits`] allow.
    LimitExceeded {
        /// The limit.
        reason: String,
    },
    /// The file states no face.
    NoFaces,
}

impl From<ShapeRefusal> for StepUnreadable {
    fn from(refusal: ShapeRefusal) -> Self {
        match refusal {
            ShapeRefusal::Damaged(reason) => Self::Damaged { reason },
            ShapeRefusal::Contradictory(reason) => Self::Contradictory { reason },
            ShapeRefusal::Unsupported(reason) => Self::Unsupported { reason },
            ShapeRefusal::LimitExceeded(reason) => Self::LimitExceeded { reason },
            ShapeRefusal::NoFaces => Self::NoFaces,
        }
    }
}

/// What a STEP file is, by the first of these that holds.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum StepSolidOutcome {
    /// It cannot be read, or states no face.
    Unreadable(StepUnreadable),
    /// Some of its faces have no triangles.
    FacesNotTriangulated,
    /// It holds faces, but no closed solid.
    NoSolid,
    /// Its solids close, and of one of them it cannot be told which side of
    /// its faces the material lies on: the normals of some point into it and
    /// those of others out of it, or nothing tells where some point
    /// ([`StepSolidSummary::sides_known`]). Either some faces are stated
    /// inside out or they bound something else than they seem to, and what the
    /// solid encloses is not known. A solid all of whose faces point into it
    /// is no such case: see [`StepSolidCheck::turned_solids`].
    FaceSidesUndecided,
    /// One of its solids encloses nothing.
    SolidWithoutVolume,
    /// Whether one of its solids encloses anything cannot be told: its
    /// coordinates are too coarse for its size so far from the origin, or its
    /// round walls lie too near each other.
    SolidVolumeUndecided,
    /// Its solids close edge by edge, and some of those edges do not lie on
    /// the surface of a face they bound: [`StepSolidCheck::edges_off_faces`]
    /// of them, by up to [`StepSolidCheck::widest_gap_mm`]. The edges of its
    /// faces meet, their surfaces do not: one of the two is wrong, and the
    /// file does not say which.
    EdgesOffFaces,
    /// It holds closed solids, and faces or surfaces that belong to none of
    /// them: loose faces, faces that could not be read
    /// ([`StepSolidCheck::unread_faces`]), or surfaces that are no faces
    /// ([`StepSolidCheck::unread_surfaces`]).
    LooseFaces,
    /// It holds closed solids and nothing else. Some of their loops may have
    /// been put in order first ([`StepSolidCheck::reordered_loops`]), and some
    /// of the solids turned round ([`StepSolidCheck::turned_solids`]).
    ClosedSolids,
}

/// One closed solid of a file.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct StepSolidSummary {
    /// The entity that states it.
    pub entity: u64,
    /// What it encloses, less its cavities, in cubic millimetres. Zero, with
    /// its box as the error, where [`Self::sides_known`] is not set.
    pub volume_mm3: f64,
    /// How far [`Self::volume_mm3`] may be off, in cubic millimetres: what
    /// fits between its curved faces and their triangles, and rounding. Next
    /// to nothing for flat faces, and where the volume was integrated
    /// ([`StepCheckOptions::with_exact_volumes`]), unless the solid is small
    /// for its distance from the origin.
    pub volume_error_mm3: f64,
    /// Its bounding box from corner to corner, in millimetres.
    pub diagonal_mm: f64,
    /// Whether it encloses anything: more than its diagonal cubed times
    /// `1e-12`, and more than `1e-12` cubic millimetres. A thin solid of
    /// curved faces is never called empty because of its triangles alone.
    /// `None` where it cannot be told
    /// ([`StepSolidOutcome::SolidVolumeUndecided`],
    /// [`StepSolidOutcome::FaceSidesUndecided`]).
    pub has_volume: Option<bool>,
    /// Whether it is known of all its faces which side the material lies on,
    /// and the same one for all ([`StepSolidOutcome::FaceSidesUndecided`]).
    pub sides_known: bool,
    /// Parts its outer shell falls into that share no vertex. More than one
    /// is a file that states several separate bodies as one solid. Where
    /// [`StepSolidCheck::open_edges`] are counted, parts that merely lie on
    /// each other count apart.
    pub pieces: usize,
}

/// A face the file names and does not state in full, by its entities.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct StepUnreadFace {
    /// The entity that states the face.
    pub face: u64,
    /// The entity that is not in the file: the plane of the face, say, the
    /// line of one of its edges, or the face itself.
    pub missing: u64,
    /// The entity that refers to it.
    pub referring: u64,
}

impl From<&UnreadFace> for StepUnreadFace {
    fn from(unread: &UnreadFace) -> Self {
        Self {
            face: unread.face,
            missing: unread.missing,
            referring: unread.referring,
        }
    }
}

/// A surface the file lists as part of a shape without making a face of it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct StepUnreadSurface {
    /// The entity that states it.
    pub entity: u64,
    /// What it is, as STEP calls it: `RECTANGULAR_TRIMMED_SURFACE`, say.
    pub kind: &'static str,
}

impl From<&LooseSurface> for StepUnreadSurface {
    fn from(surface: &LooseSurface) -> Self {
        Self {
            entity: surface.entity,
            kind: surface.kind,
        }
    }
}

/// The triangles of one face of a file.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct StepFaceTriangles {
    /// The entity that states the face; the same for every placement of it.
    pub face_entity: u64,
    /// The body it belongs to, counted in file order over solids and surface
    /// models alike.
    pub body: usize,
    /// Whether that body is a closed solid.
    pub in_solid: bool,
    /// Its triangles in millimetres, counterclockwise seen from outside a
    /// solid, or as the file states the face where
    /// [`StepSolidSummary::sides_known`] is not set. Neighbouring faces of a
    /// body meet in equal positions.
    pub mesh: TriangleMesh,
}

/// What a STEP file holds.
///
/// Where [`Self::outcome`] is [`StepSolidOutcome::Unreadable`] every count is
/// zero.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct StepSolidCheck {
    /// What the file is.
    pub outcome: StepSolidOutcome,
    /// Its closed solids, in file order, each placed occurrence once.
    pub solids: Vec<StepSolidSummary>,
    /// Its faces, without [`Self::unread_faces`].
    pub faces: usize,
    /// Those that belong to no closed solid.
    pub loose_faces: usize,
    /// Faces that could not be read, as the file refers to something of
    /// theirs that it does not hold. The file is damaged; everything else
    /// here is said of the rest of it. No body that lost a face counts as a
    /// closed solid.
    pub unread_faces: Vec<StepUnreadFace>,
    /// Surfaces that a shape of the file lists, by themselves or in a
    /// geometric set, and that bound no face: none of them is read, and
    /// nothing else here counts them. In file order.
    pub unread_surfaces: Vec<StepUnreadSurface>,
    /// Bodies that stand where they are defined, once, as the file does not
    /// say where they belong though it places bodies: part of what says so is
    /// missing or contradicts itself. They may be in the wrong place, and
    /// more of them may be meant.
    pub unplaced_bodies: usize,
    /// Edges that bound one face, once. A closed solid may have some: files
    /// often give each face edges of its own, on those of its neighbour.
    pub open_edges: usize,
    /// Closed solids whose faces the file states inside out: the normals of
    /// some point into the material and none points out of it. The file does
    /// not say that it means them so. They are turned round as a whole, and
    /// the volumes and triangles here are those of the result.
    pub turned_solids: usize,
    /// The faces of [`Self::turned_solids`].
    pub inverted_faces: usize,
    /// Loops of faces whose edges the file lists in an order in which they do
    /// not follow each other, and which the way each edge runs puts in one
    /// order only. The faces here are those of that order.
    pub reordered_loops: usize,
    /// Edges of what it states as solids that leave a face they bound by
    /// more than 0.001 mm and more than the uncertainty that the
    /// representation of the solid itself declares, each counted once for
    /// every face it leaves.
    /// Loose faces are not looked at, nor is a body of a great many faces.
    pub edges_off_faces: usize,
    /// How far the farthest of them leaves its face, in millimetres.
    pub widest_gap_mm: f64,
    /// Entities of the faces that have no triangles.
    pub untriangulated_faces: Vec<u64>,
    /// What all solids enclose, in cubic millimetres.
    pub volume_mm3: f64,
    /// How far [`Self::volume_mm3`] may be off, in cubic millimetres.
    pub volume_error_mm3: f64,
    /// The box round every face from corner to corner, in millimetres.
    pub diagonal_mm: f64,
    /// The coarsest uncertainty the file declares for a body, in millimetres,
    /// and no less than the kernel tolerance.
    pub uncertainty_mm: f64,
    /// The triangles of every face in file order, if asked for.
    pub triangles: Vec<StepFaceTriangles>,
    /// What the reader noticed on the way.
    pub diagnostics: Vec<StepImportDiagnostic>,
}

impl StepSolidCheck {
    fn unreadable(reason: StepUnreadable) -> Self {
        Self {
            outcome: StepSolidOutcome::Unreadable(reason),
            solids: Vec::new(),
            faces: 0,
            loose_faces: 0,
            unread_faces: Vec::new(),
            unread_surfaces: Vec::new(),
            unplaced_bodies: 0,
            open_edges: 0,
            turned_solids: 0,
            inverted_faces: 0,
            reordered_loops: 0,
            edges_off_faces: 0,
            widest_gap_mm: 0.0,
            untriangulated_faces: Vec::new(),
            volume_mm3: 0.0,
            volume_error_mm3: 0.0,
            diagonal_mm: 0.0,
            uncertainty_mm: 0.0,
            triangles: Vec::new(),
            diagnostics: Vec::new(),
        }
    }

    fn of(survey: Survey, shape: Shape) -> Self {
        let outcome = if !survey.untriangulated.is_empty() {
            StepSolidOutcome::FacesNotTriangulated
        } else if survey.solids.is_empty() {
            StepSolidOutcome::NoSolid
        } else if survey.solids.iter().any(|s| !s.sides_known) {
            StepSolidOutcome::FaceSidesUndecided
        } else if survey.solids.iter().any(|s| s.has_volume == Some(false)) {
            StepSolidOutcome::SolidWithoutVolume
        } else if survey.solids.iter().any(|s| s.has_volume.is_none()) {
            StepSolidOutcome::SolidVolumeUndecided
        } else if survey.off_faces.edges > 0 {
            StepSolidOutcome::EdgesOffFaces
        } else if survey.loose_faces > 0
            || !shape.unread.faces.is_empty()
            || !shape.surfaces.is_empty()
        {
            StepSolidOutcome::LooseFaces
        } else {
            StepSolidOutcome::ClosedSolids
        };
        let volume = survey.volume();
        Self {
            outcome,
            volume_mm3: volume.volume(),
            volume_error_mm3: volume.error(),
            diagonal_mm: survey.diagonal_mm(),
            uncertainty_mm: shape.uncertainty,
            solids: survey.solids,
            faces: survey.faces,
            loose_faces: survey.loose_faces,
            unread_faces: shape
                .unread
                .faces
                .iter()
                .map(StepUnreadFace::from)
                .collect(),
            unread_surfaces: shape.surfaces.iter().map(StepUnreadSurface::from).collect(),
            unplaced_bodies: shape.unplaced,
            open_edges: survey.open_edges,
            turned_solids: survey.turned_solids,
            inverted_faces: survey.turned_faces,
            reordered_loops: reordered_loops(&shape.diagnostics),
            edges_off_faces: survey.off_faces.edges,
            widest_gap_mm: survey.off_faces.gap,
            untriangulated_faces: survey.untriangulated,
            triangles: survey.triangles,
            diagnostics: [shape.diagnostics, survey.sides].concat(),
        }
    }
}

/// How many loops the reader put in order.
fn reordered_loops(diagnostics: &[StepImportDiagnostic]) -> usize {
    diagnostics
        .iter()
        .filter(|diagnostic| matches!(diagnostic, StepImportDiagnostic::LoopReordered { .. }))
        .count()
}

/// Say what a STEP file holds: closed solids, loose faces, or nothing this
/// reader can judge.
///
/// `bytes` is the file as it is. Text that is not UTF-8 is read as Latin-1,
/// which only names can tell apart.
///
/// A solid is one the file states as such and whose shells close: every edge
/// bounds two faces, or lies along edges of other faces within the
/// uncertainty the representation of that solid declares. The faces of any
/// other solid are loose, as those of a surface model are, even one that
/// happens to close.
///
/// Assemblies are placed: a part used twice counts twice. A file that lacks
/// an entity its bodies, their places or its units rest on is damaged, as
/// nobody can tell what was lost. One that states all it refers to and still
/// does not place every body has [`StepSolidCheck::unplaced_bodies`].
///
/// Where a file is whole and only lacks entities some of its faces rest on,
/// the outcome is that of the other faces, and
/// [`StepSolidCheck::unread_faces`] names those.
///
/// A loop whose edges do not follow each other bounds nothing. Where the way
/// its edges run leaves one order in which they do, if need be across gaps
/// that are small against all of them, that order is taken and
/// counted ([`StepSolidCheck::reordered_loops`]); every other such loop makes
/// the file [`StepUnreadable::Contradictory`].
#[must_use]
pub fn check_step_solids(bytes: &[u8], options: &StepCheckOptions) -> StepSolidCheck {
    check(bytes, options, f64::INFINITY)
}

/// [`check_step_solids`], with edges that leave a face by more than
/// `most_gap` millimetres counted even where the file declares an
/// uncertainty that allows for them.
fn check(bytes: &[u8], options: &StepCheckOptions, most_gap: f64) -> StepSolidCheck {
    let text = match step_text(bytes) {
        Ok(text) => text,
        Err(reason) => return StepSolidCheck::unreadable(reason),
    };
    let mut topo = Topology::new();
    let shape = match read_shape(&text, &mut topo, options.limits, most_gap) {
        Ok(shape) => shape,
        Err(refusal) => return StepSolidCheck::unreadable(refusal.into()),
    };
    let request = MeshRequest {
        deflection: options.deflection,
        keep: options.keep_triangles,
        exact_volume: options.exact_volume,
    };
    match survey(&mut topo, &shape.bodies, request) {
        Ok(survey) => StepSolidCheck::of(survey, shape),
        Err(error) => StepSolidCheck::unreadable(StepUnreadable::Contradictory {
            reason: error.to_string(),
        }),
    }
}

/// The text of a STEP file, or what the bytes are instead.
fn step_text(bytes: &[u8]) -> Result<std::borrow::Cow<'_, str>, StepUnreadable> {
    let bytes = bytes.strip_prefix(b"\xEF\xBB\xBF").unwrap_or(bytes);
    let unsupported = |what: &str| {
        Err(StepUnreadable::Unsupported {
            reason: format!("the file is {what}, not plain STEP text"),
        })
    };
    if bytes.starts_with(b"PK\x03\x04") || bytes.starts_with(b"\x1F\x8B") {
        return unsupported("compressed");
    }
    if bytes.starts_with(b"\xFF\xFE") || bytes.starts_with(b"\xFE\xFF") {
        return unsupported("UTF-16");
    }
    if bytes.iter().all(u8::is_ascii_whitespace) {
        return Err(StepUnreadable::Damaged {
            reason: "the file is empty".to_string(),
        });
    }
    Ok(match std::str::from_utf8(bytes) {
        Ok(text) => text.into(),
        Err(_) => bytes
            .iter()
            .map(|&byte| char::from(byte))
            .collect::<String>()
            .into(),
    })
}
