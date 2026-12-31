//! Whether a STEP file holds closed solids.
//!
//! [`check_step_solids`] reads everything a file states about shape, meshes
//! and measures it, and says in one word what it is. Nothing is repaired.
//! [`repair_step_solids`] closes the gaps of a file that holds none, or says
//! why it cannot.
//!
//! Tier: native. Document in, report out: no session is involved.

mod measure;
mod repair;

use remus_operations::tessellate::TriangleMesh;
use remus_topology::Topology;

pub use self::repair::{
    StepRepair, StepRepairError, StepRepairMethod, StepRepairOptions, StepRepairRefusal,
    StepRepairReport, StepShapeCounts, repair_step_solids,
};

use self::measure::{MeshRequest, Survey, survey};
use super::reader::StepImportDiagnostic;
use super::reader::shape::{ShapeRefusal, read_shape};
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
}

impl Default for StepCheckOptions {
    fn default() -> Self {
        Self {
            limits: ImportLimits::default(),
            deflection: None,
            keep_triangles: true,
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
}

/// Why a file says nothing about solids.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum StepUnreadable {
    /// The file is damaged: it is no STEP file, ends too early, or refers to
    /// entities it does not hold.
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
    /// It holds closed solids, and faces that belong to none of them.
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
    /// Its bounding box from corner to corner, in millimetres.
    pub diagonal_mm: f64,
    /// Whether it encloses anything: more than its diagonal cubed times
    /// `1e-12`, and more than `1e-12` cubic millimetres.
    pub has_volume: bool,
    /// Parts its outer shell falls into that share no vertex. More than one
    /// is a file that states several separate bodies as one solid. Where
    /// [`StepSolidCheck::open_edges`] are counted, parts that merely lie on
    /// each other count apart.
    pub pieces: usize,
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
    /// Its faces.
    pub faces: usize,
    /// Those that belong to no closed solid.
    pub loose_faces: usize,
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
            open_edges: 0,
            inverted_faces: 0,
            untriangulated_faces: Vec::new(),
            volume_mm3: 0.0,
            diagonal_mm: 0.0,
            uncertainty_mm: 0.0,
            triangles: Vec::new(),
            diagnostics: Vec::new(),
        }
    }

    fn of(survey: Survey, uncertainty_mm: f64, diagnostics: Vec<StepImportDiagnostic>) -> Self {
        let outcome = if !survey.untriangulated.is_empty() {
            StepSolidOutcome::FacesNotTriangulated
        } else if survey.solids.is_empty() {
            StepSolidOutcome::NoSolid
        } else if survey.solids.iter().any(|solid| !solid.has_volume) {
            StepSolidOutcome::SolidWithoutVolume
        } else if survey.loose_faces > 0 {
            StepSolidOutcome::LooseFaces
        } else {
            StepSolidOutcome::ClosedSolids
        };
        Self {
            outcome,
            volume_mm3: survey.volume_mm3(),
            diagonal_mm: survey.diagonal_mm(),
            uncertainty_mm,
            solids: survey.solids,
            faces: survey.faces,
            loose_faces: survey.loose_faces,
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
/// Assemblies are placed: a part used twice counts twice.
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
    };
    match survey(&topo, &shape.bodies, request) {
        Ok(survey) => StepSolidCheck::of(survey, shape.uncertainty, shape.diagnostics),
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
