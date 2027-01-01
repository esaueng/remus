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

use remus_operations::measure::solid_volume;
use remus_operations::tessellate::TriangleMesh;
use remus_topology::Topology;

pub use self::repair::{
    StepRepair, StepRepairDoubt, StepRepairError, StepRepairMethod, StepRepairOptions,
    StepRepairRefusal, StepRepairReport, StepShapeCounts, repair_step_solids,
};

use self::measure::{ExactVolume, MeshRequest, Survey, survey};
use super::reader::StepImportDiagnostic;
use super::reader::shape::{ShapeRefusal, read_shape};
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
    /// no shape fits them: an edge that misses its own ends, for example.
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
    /// One of its solids encloses nothing.
    SolidWithoutVolume,
    /// Whether one of its solids encloses anything cannot be told: its
    /// coordinates are too coarse for its size so far from the origin, or its
    /// round walls lie too near each other.
    SolidVolumeUndecided,
    /// It holds closed solids, and faces that belong to none of them: loose
    /// ones, or ones that could not be read ([`StepSolidCheck::unread_faces`]).
    LooseFaces,
    /// It holds closed solids and nothing else.
    ClosedSolids,
}

/// One closed solid of a file.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct StepSolidSummary {
    /// The entity that states it.
    pub entity: u64,
    /// What it encloses, less its cavities, in cubic millimetres.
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
    /// ([`StepSolidOutcome::SolidVolumeUndecided`]).
    pub has_volume: Option<bool>,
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
    /// solid. Neighbouring faces of a body meet in equal positions.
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
    /// Bodies that stand where they are defined, once, as the file does not
    /// say where they belong though it places bodies: part of what says so is
    /// missing or contradicts itself. They may be in the wrong place, and
    /// more of them may be meant.
    pub unplaced_bodies: usize,
    /// Edges that bound one face, once. A closed solid may have some: files
    /// often give each face edges of its own, on those of its neighbour.
    pub open_edges: usize,
    /// Faces of closed solids whose normals the file states inside out. The
    /// volumes and triangles here are those of the faces turned round.
    pub inverted_faces: usize,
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
            unplaced_bodies: 0,
            open_edges: 0,
            inverted_faces: 0,
            untriangulated_faces: Vec::new(),
            volume_mm3: 0.0,
            volume_error_mm3: 0.0,
            diagonal_mm: 0.0,
            uncertainty_mm: 0.0,
            triangles: Vec::new(),
            diagnostics: Vec::new(),
        }
    }

    fn of(
        survey: Survey,
        unread: &[UnreadFace],
        unplaced_bodies: usize,
        uncertainty_mm: f64,
        diagnostics: Vec<StepImportDiagnostic>,
    ) -> Self {
        let outcome = if !survey.untriangulated.is_empty() {
            StepSolidOutcome::FacesNotTriangulated
        } else if survey.solids.is_empty() {
            StepSolidOutcome::NoSolid
        } else if survey.solids.iter().any(|s| s.has_volume == Some(false)) {
            StepSolidOutcome::SolidWithoutVolume
        } else if survey.solids.iter().any(|s| s.has_volume.is_none()) {
            StepSolidOutcome::SolidVolumeUndecided
        } else if survey.loose_faces > 0 || !unread.is_empty() {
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
            uncertainty_mm,
            solids: survey.solids,
            faces: survey.faces,
            loose_faces: survey.loose_faces,
            unread_faces: unread.iter().map(StepUnreadFace::from).collect(),
            unplaced_bodies,
            open_edges: survey.open_edges,
            inverted_faces: survey.turned_faces,
            untriangulated_faces: survey.untriangulated,
            triangles: survey.triangles,
            diagnostics,
        }
    }
}

/// Say what a STEP file holds: closed solids, loose faces, or nothing this
/// reader can judge.
///
/// `bytes` is the file as it is. Text that is not UTF-8 is read as Latin-1,
/// which only names can tell apart.
///
/// A solid is one the file states as such and whose shells close: every edge
/// bounds two faces, or lies along edges of other faces within the
/// uncertainty the file declares. The faces of any other solid are loose, as
/// those of a surface model are, even one that happens to close.
///
/// Assemblies are placed: a part used twice counts twice. A file that lacks
/// an entity its bodies, their places or its units rest on is damaged, as
/// nobody can tell what was lost. One that states all it refers to and still
/// does not place every body has [`StepSolidCheck::unplaced_bodies`].
///
/// Where a file is whole and only lacks entities some of its faces rest on,
/// the outcome is that of the other faces, and
/// [`StepSolidCheck::unread_faces`] names those.
#[must_use]
pub fn check_step_solids(bytes: &[u8], options: &StepCheckOptions) -> StepSolidCheck {
    let text = match step_text(bytes) {
        Ok(text) => text,
        Err(reason) => return StepSolidCheck::unreadable(reason),
    };
    let mut topo = Topology::new();
    let shape = match read_shape(&text, &mut topo, options.limits) {
        Ok(shape) => shape,
        Err(refusal) => return StepSolidCheck::unreadable(refusal.into()),
    };
    let request = MeshRequest {
        deflection: options.deflection,
        keep: options.keep_triangles,
        exact_volume: options.exact_volume,
    };
    match survey(&topo, &shape.bodies, request) {
        Ok(survey) => StepSolidCheck::of(
            survey,
            &shape.unread.faces,
            shape.unplaced,
            shape.uncertainty,
            shape.diagnostics,
        ),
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
