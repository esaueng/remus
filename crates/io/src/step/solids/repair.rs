//! Closing the gaps of a STEP file that holds no closed solid, or loose
//! faces beside one.
//!
//! The faces that belong to no closed solid are handed to
//! [`close_faces`]; solids that are closed already stay as they are. What
//! comes of it counts only once it is written, read back and checked again.

use std::collections::HashMap;

use remus_operations::measure::VolumeTotal;
use remus_operations::solidify::{CloseOptions, CloseRefusal, ClosedFaces, close_faces};
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

use super::super::reader::StepImportDiagnostic;
use super::super::reader::shape::{Shape, read_shape};
use super::super::reader::solid_audit::{OffFaces, edges_off_faces};
use super::super::writer::write_step_within;
use super::measure::{ExactVolume, MeshRequest, SolidVolume, Survey, solid_volume, survey};
use super::{
    StepCheckOptions, StepSolidCheck, StepSolidOutcome, StepUnreadable, check, reordered_loops,
    step_text,
};
use crate::{ImportLimits, IoError};

/// How far [`repair_step_solids`] may go.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub struct StepRepairOptions {
    /// What reading the file may cost.
    pub limits: ImportLimits,
    /// The widest gap to close, in millimetres. `None` takes a thousandth of
    /// the part's diagonal, but no more than 0.05 and no less than 1e-7.
    pub tolerance: Option<f64>,
    /// Openings that may be covered with new faces where closing the gaps
    /// alone gives no solid. More refuse; zero never adds a face.
    pub max_openings: usize,
    /// The largest change of the part's diagonal, as a share of it.
    pub max_size_change: f64,
    /// The largest change of the volume, as a share of it, for a file that
    /// held a closed solid before.
    pub max_volume_change: f64,
    /// See [`StepCheckOptions::deflection`]; for [`StepRepair::check`].
    pub deflection: Option<f64>,
    /// See [`StepCheckOptions::keep_triangles`]; for [`StepRepair::check`].
    pub keep_triangles: bool,
    exact_volume: Option<ExactVolume>,
}

/// Exact volumes, but not in a browser, where they weigh too much to come
/// unasked.
#[cfg(not(target_arch = "wasm32"))]
const VOLUMES: Option<ExactVolume> = Some(remus_operations::measure::solid_volume);
#[cfg(target_arch = "wasm32")]
const VOLUMES: Option<ExactVolume> = None;

impl Default for StepRepairOptions {
    fn default() -> Self {
        Self {
            limits: ImportLimits::default(),
            tolerance: None,
            max_openings: 16,
            max_size_change: 0.02,
            max_volume_change: 0.05,
            deflection: None,
            keep_triangles: true,
            exact_volume: VOLUMES,
        }
    }
}

impl StepRepairOptions {
    /// These options under other import limits.
    #[must_use]
    pub const fn with_limits(mut self, limits: ImportLimits) -> Self {
        self.limits = limits;
        self
    }

    /// These options with gaps up to `tolerance` millimetres closed.
    #[must_use]
    pub const fn with_tolerance(mut self, tolerance: f64) -> Self {
        self.tolerance = Some(tolerance);
        self
    }

    /// These options with up to `count` openings covered.
    #[must_use]
    pub const fn with_max_openings(mut self, count: usize) -> Self {
        self.max_openings = count;
        self
    }

    /// These options with other limits on how much size and volume may
    /// change, as shares of what they were.
    #[must_use]
    pub const fn with_max_changes(mut self, size: f64, volume: f64) -> Self {
        self.max_size_change = size;
        self.max_volume_change = volume;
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

    /// These options with volumes integrated over the faces themselves: the
    /// default, except on wasm32. See
    /// [`StepCheckOptions::with_exact_volumes`].
    #[must_use]
    pub fn with_exact_volumes(mut self) -> Self {
        self.exact_volume = Some(remus_operations::measure::solid_volume);
        self
    }

    /// These options with volumes read from triangles: the default on
    /// wasm32. The written file is then compared with the solids no closer
    /// than the triangles are to round faces.
    #[must_use]
    pub const fn with_triangle_volumes(mut self) -> Self {
        self.exact_volume = None;
        self
    }
}

/// What it took to close a file's solids.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StepRepairMethod {
    /// Edges were joined. No face is new.
    Healed,
    /// Edges were joined, and openings covered with new faces.
    HealedAndCapped,
}

/// The shape of a file in numbers, as [`StepSolidCheck`] counts them.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub struct StepShapeCounts {
    /// Closed solids.
    pub solids: usize,
    /// Faces.
    pub faces: usize,
    /// Faces that belong to no closed solid.
    pub loose_faces: usize,
    /// Faces that could not be read, see [`StepSolidCheck::unread_faces`].
    pub unread_faces: usize,
    /// Bodies the file does not say the place of, see
    /// [`StepSolidCheck::unplaced_bodies`].
    pub unplaced_bodies: usize,
    /// Edges that bound one face, once.
    pub open_edges: usize,
    /// What the solids enclose, in cubic millimetres.
    pub volume_mm3: f64,
    /// The box round every face from corner to corner, in millimetres.
    pub diagonal_mm: f64,
}

impl StepShapeCounts {
    fn of(survey: &Survey, shape: &Shape) -> Self {
        Self {
            solids: survey.solids.len(),
            faces: survey.faces,
            loose_faces: survey.loose_faces,
            unread_faces: shape.unread.faces.len(),
            unplaced_bodies: shape.unplaced,
            open_edges: survey.open_edges,
            volume_mm3: survey.volume().volume(),
            diagonal_mm: survey.diagonal_mm(),
        }
    }
}

impl From<&StepSolidCheck> for StepShapeCounts {
    fn from(check: &StepSolidCheck) -> Self {
        Self {
            solids: check.solids.len(),
            faces: check.faces,
            loose_faces: check.loose_faces,
            unread_faces: check.unread_faces.len(),
            unplaced_bodies: check.unplaced_bodies,
            open_edges: check.open_edges,
            volume_mm3: check.volume_mm3,
            diagonal_mm: check.diagonal_mm,
        }
    }
}

/// What [`repair_step_solids`] did.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct StepRepairReport {
    /// Whether faces are new.
    pub method: StepRepairMethod,
    /// The widest gap that was to be closed, in millimetres.
    pub tolerance_mm: f64,
    /// Openings that were covered.
    pub capped_openings: usize,
    /// Faces made to cover them: fewer than openings where one lies inside
    /// another, as at the end of a pipe.
    pub new_faces: usize,
    /// Those of them that lie in no plane.
    pub curved_faces: usize,
    /// Pieces the faces made up, sharing no edge with each other, that had
    /// the openings. Zero where none was covered.
    pub open_pieces: usize,
    /// Loops of the file as it came that were put in order, see
    /// [`StepSolidCheck::reordered_loops`]. They are written in order.
    pub reordered_loops: usize,
    /// Edges of the file as it came that left a face they bound, see
    /// [`StepSolidCheck::edges_off_faces`]. None of the result does.
    pub edges_off_faces: usize,
    /// Solids of the file as it came that were turned round, see
    /// [`StepSolidCheck::turned_solids`]. They are written the right way
    /// round.
    pub turned_solids: usize,
    /// Faces of other bodies the file states as solids that were turned round
    /// when they were joined, as their neighbours lie the other way. In a
    /// surface model the way a face lies says nothing, and is not counted.
    pub turned_faces: usize,
    /// The file as it came.
    pub before: StepShapeCounts,
    /// The file that was written, read back.
    pub after: StepShapeCounts,
    /// Change of the volume as a share of what it was, never negative.
    /// `None` where no closed solid was there before.
    pub volume_change: Option<f64>,
    /// Change of the diagonal as a share of what it was, never negative.
    pub size_change: f64,
}

/// Why the solids of a repaired file may not be the part that was meant.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StepRepairDoubt {
    /// More than one face is new. Where neighbours are missing, or a wall
    /// between two parts, covers of the same openings can enclose very
    /// different solids.
    SeveralNewFaces,
    /// A new face lies in no plane: other surfaces have the same edges.
    CurvedFace,
    /// The openings were in pieces that shared no edge.
    SeparatePieces,
    /// Faces were added and more than one solid came of it.
    SeveralSolids,
    /// The file names faces it does not state in full. What was put in their
    /// place is not theirs.
    UnreadFaces,
    /// The file places bodies, and does not say where some belong. They may
    /// be in the wrong place, and more of them may be meant.
    UnplacedBodies,
    /// The file lists the edges of loops in an order in which they do not
    /// follow each other. The one in which they do was taken.
    ReorderedLoops,
    /// Edges of the file left the surface of a face they bound. They no
    /// longer do, and which of the two was right is not known.
    EdgesOffFaces,
    /// The file states solids inside out. They were turned round as a whole,
    /// which is most likely what was meant.
    TurnedSolids,
    /// Faces of what the file states as solids lay the other way round than
    /// their neighbours, and were turned round when they were joined.
    TurnedFaces,
}

impl StepRepairReport {
    /// Every reason to look at the result before it is used.
    ///
    /// There is none where edges were only joined, or where one flat face
    /// closed one piece into one solid: every other cover would have to
    /// leave the plane its whole edge lies in. Either way the file has to
    /// state all its faces, the right way out, their loops in order and their
    /// edges on them, and where its bodies belong.
    #[must_use]
    pub fn doubts(&self) -> Vec<StepRepairDoubt> {
        [
            (self.new_faces > 1, StepRepairDoubt::SeveralNewFaces),
            (self.curved_faces > 0, StepRepairDoubt::CurvedFace),
            (self.open_pieces > 1, StepRepairDoubt::SeparatePieces),
            (
                self.new_faces > 0 && self.after.solids > 1,
                StepRepairDoubt::SeveralSolids,
            ),
            (self.before.unread_faces > 0, StepRepairDoubt::UnreadFaces),
            (
                self.before.unplaced_bodies > 0,
                StepRepairDoubt::UnplacedBodies,
            ),
            (self.reordered_loops > 0, StepRepairDoubt::ReorderedLoops),
            (self.edges_off_faces > 0, StepRepairDoubt::EdgesOffFaces),
            (self.turned_solids > 0, StepRepairDoubt::TurnedSolids),
            (self.turned_faces > 0, StepRepairDoubt::TurnedFaces),
        ]
        .into_iter()
        .filter_map(|(holds, doubt)| holds.then_some(doubt))
        .collect()
    }

    /// Whether there is any of [`Self::doubts`].
    #[must_use]
    pub fn is_guess(&self) -> bool {
        !self.doubts().is_empty()
    }
}

/// A file whose faces all belong to closed solids.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct StepRepair {
    /// The solids as an exact STEP file.
    pub step: String,
    /// What was done.
    pub report: StepRepairReport,
    /// What the reader noticed of the file as it came.
    pub diagnostics: Vec<StepImportDiagnostic>,
    /// [`super::check_step_solids`] of [`Self::step`]: always
    /// [`StepSolidOutcome::ClosedSolids`].
    pub check: StepSolidCheck,
    /// The arena that holds [`Self::solids`].
    pub topology: Topology,
    /// The solids: those the file held, then those that were closed.
    pub solids: Vec<SolidId>,
}

/// Why a file's gaps were not closed.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum StepRepairRefusal {
    /// The file cannot be read, or states no face.
    #[error("the file cannot be read")]
    Unreadable(StepUnreadable),
    /// An option is no number it could be used with.
    #[error("invalid option: {reason}")]
    InvalidOption {
        /// Which, and why.
        reason: String,
    },
    /// No solid came of it: gaps are wider than the tolerance.
    #[error("no closed solid: {open_edges} edges stay open")]
    NoSolid {
        /// Edges that still bound one face only.
        open_edges: usize,
    },
    /// Solids came of it, or were there, and faces are left over.
    #[error("{faces} faces belong to no closed solid")]
    LooseFaces {
        /// How many.
        faces: usize,
        /// Edges that still bound one face only.
        open_edges: usize,
    },
    /// The file lacks parts of faces, and holds nothing of the shells they
    /// are of that could be closed instead.
    #[error("{faces} faces are not in the file, and nothing round them is")]
    FacesNotRead {
        /// How many.
        faces: usize,
    },
    /// The file lists surfaces that are no faces
    /// ([`StepSolidCheck::unread_surfaces`]). Nothing is made of them, and
    /// they are not dropped.
    #[error("{surfaces} surfaces are no faces")]
    SurfacesNotRead {
        /// How many.
        surfaces: usize,
    },
    /// The faces close, but edges leave the surface of a face they bound
    /// ([`StepSolidOutcome::EdgesOffFaces`]).
    #[error("{edges} edges leave a face they bound, by up to {gap_mm} mm")]
    EdgesOffFaces {
        /// How many.
        edges: usize,
        /// How far the farthest leaves its face, in millimetres.
        gap_mm: f64,
    },
    /// Of solids that close it cannot be told which side of their faces the
    /// material lies on ([`StepSolidOutcome::FaceSidesUndecided`]). Nothing is
    /// turned on a guess.
    #[error("which side of the faces of {solids} solids the material lies on cannot be told")]
    FaceSidesUndecided {
        /// How many.
        solids: usize,
    },
    /// A solid encloses nothing.
    #[error("a solid encloses no volume")]
    NoVolume,
    /// Whether a solid encloses anything cannot be told, see
    /// [`StepSolidOutcome::SolidVolumeUndecided`].
    #[error("whether a solid encloses any volume cannot be told")]
    VolumeUndecided,
    /// There are more openings than may be covered. None was covered.
    #[error("{found} openings, where at most {limit} are covered")]
    TooManyOpenings {
        /// Openings left once the gaps were closed.
        found: usize,
        /// [`StepRepairOptions::max_openings`].
        limit: usize,
    },
    /// No face covers one of the openings.
    #[error("an opening cannot be covered: {reason}")]
    OpeningNotCovered {
        /// What is in the way.
        reason: String,
    },
    /// The part would change its size too much.
    #[error("the size would change by {change}, more than {limit}")]
    SizeChanged {
        /// Change of the diagonal as a share of what it was.
        change: f64,
        /// [`StepRepairOptions::max_size_change`].
        limit: f64,
    },
    /// The solids would change their volume too much.
    #[error("the volume would change by {change}, more than {limit}")]
    VolumeChanged {
        /// Change of the volume as a share of what it was.
        change: f64,
        /// [`StepRepairOptions::max_volume_change`].
        limit: f64,
    },
    /// Faces of the result have no triangles.
    #[error("{faces} faces cannot be triangulated")]
    FacesNotTriangulated {
        /// How many.
        faces: usize,
    },
    /// So many edges or faces lie on each other, or nearly so, that telling
    /// which belong together takes too much work.
    #[error("more than {limit} {resource}")]
    LimitExceeded {
        /// What there is too much of.
        resource: &'static str,
        /// How much may be looked at.
        limit: usize,
    },
    /// The faces close, but into no sound solid, or into one that does not
    /// survive being written.
    #[error("no sound solid: {reason}")]
    Unsound {
        /// What is wrong with it.
        reason: String,
    },
}

/// A refusal, with what was known of the file by then.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[non_exhaustive]
#[error("{refusal}")]
pub struct StepRepairError {
    /// Why nothing was repaired.
    pub refusal: StepRepairRefusal,
    /// The file as it came, unless it could not be read.
    pub before: Option<StepShapeCounts>,
    /// The widest gap that was to be closed, in millimetres, unless it did
    /// not come to that.
    pub tolerance_mm: Option<f64>,
}

impl From<StepRepairRefusal> for StepRepairError {
    fn from(refusal: StepRepairRefusal) -> Self {
        Self {
            refusal,
            before: None,
            tolerance_mm: None,
        }
    }
}

/// The widest gap to close in a part of this diagonal.
fn default_tolerance(diagonal: f64) -> f64 {
    (diagonal * 1e-3).clamp(1e-7, 0.05)
}

/// Make closed solids of everything a STEP file holds, or say why not.
///
/// Faces that belong to no closed solid are joined along the edges they
/// share, within [`StepRepairOptions::tolerance`]. Only if the file then
/// still holds no solid at all is each opening that is left covered with a
/// new face: its plane where it is flat, else a surface through its edges.
/// New faces are counted in the report. Solids that are closed already are
/// not touched.
///
/// Faces the file does not state in full are openings like others. The
/// report counts them, and calls the result a guess
/// ([`StepRepairReport::is_guess`]).
///
/// The result is written as STEP that declares the uncertainty of the file it
/// came from, or more where gaps were wider, read back and checked before it is handed
/// out, and refused where any face is left over, any solid empty, any edge
/// off a face it bounds, or size or volume changed by more than the options
/// allow. A file that lists surfaces which are no faces is refused as well.
///
/// # Errors
///
/// Returns the reason, with the counts of the file as it came.
pub fn repair_step_solids(
    bytes: &[u8],
    options: &StepRepairOptions,
) -> Result<StepRepair, StepRepairError> {
    for (name, value) in [
        ("tolerance", options.tolerance.unwrap_or(1.0)),
        ("max_size_change", options.max_size_change),
        ("max_volume_change", options.max_volume_change),
    ] {
        if !value.is_finite() || value < 0.0 || (name == "tolerance" && value == 0.0) {
            return Err(StepRepairRefusal::InvalidOption {
                reason: format!("{name} is {value}"),
            }
            .into());
        }
    }
    let text = step_text(bytes).map_err(StepRepairRefusal::Unreadable)?;
    let mut topo = Topology::new();
    let shape = read_shape(&text, &mut topo, options.limits, f64::INFINITY)
        .map_err(|refusal| StepRepairRefusal::Unreadable(refusal.into()))?;
    let request = MeshRequest {
        deflection: options.deflection,
        keep: false,
        exact_volume: options.exact_volume,
    };
    let surveyed = survey(&mut topo, &shape.bodies, request).map_err(|error| {
        StepRepairRefusal::Unreadable(StepUnreadable::Contradictory {
            reason: error.to_string(),
        })
    })?;
    let before = StepShapeCounts::of(&surveyed, &shape);
    let tolerance_mm = options
        .tolerance
        .unwrap_or_else(|| default_tolerance(before.diagonal_mm));
    let refuse = |refusal| StepRepairError {
        refusal,
        before: Some(before),
        tolerance_mm: Some(tolerance_mm),
    };

    let unsure = surveyed.solids.iter().filter(|s| !s.sides_known).count();
    if unsure > 0 {
        return Err(refuse(StepRepairRefusal::FaceSidesUndecided {
            solids: unsure,
        }));
    }
    for solid in &surveyed.solids {
        match solid.has_volume {
            Some(true) => {}
            Some(false) => return Err(refuse(StepRepairRefusal::NoVolume)),
            None => return Err(refuse(StepRepairRefusal::VolumeUndecided)),
        }
    }
    if shape.unread.with_nothing_left > 0 {
        return Err(refuse(StepRepairRefusal::FacesNotRead {
            faces: shape.unread.with_nothing_left,
        }));
    }
    if !shape.surfaces.is_empty() {
        return Err(refuse(StepRepairRefusal::SurfacesNotRead {
            surfaces: shape.surfaces.len(),
        }));
    }

    // Solids that close are not touched, so neither are their gaps.
    let mut kept = OffFaces::default();
    for body in shape.bodies.iter().filter(|body| body.is_solid) {
        kept.add(body.off_faces);
    }
    if kept.edges > 0 {
        return Err(refuse(StepRepairRefusal::EdgesOffFaces {
            edges: kept.edges,
            gap_mm: kept.gap,
        }));
    }

    let mut solids = Vec::new();
    let mut loose = Vec::new();
    // How far the edges of each may leave it.
    let mut allowed = HashMap::new();
    // Those of bodies stated as solids, and whether their normals are turned.
    let mut stated = HashMap::new();
    for body in &shape.bodies {
        if body.is_solid {
            solids.push(body.solid);
        } else {
            let faces = solid_faces(&topo, body.solid).map_err(|error| refuse(unsound(&error)))?;
            allowed.extend(
                faces
                    .iter()
                    .map(|&face| (face, body.uncertainty.max(tolerance_mm))),
            );
            if body.is_stated_solid {
                for &face in &faces {
                    let face_of = topo.face(face).map_err(|error| refuse(unsound(&error)))?;
                    stated.insert(face, face_of.is_reversed());
                }
            }
            loose.extend(faces);
        }
    }
    let diagnostics = [shape.diagnostics, surveyed.sides.clone()].concat();
    let mut closed = ClosedFaces::default();
    if !loose.is_empty() {
        let openings = if solids.is_empty() {
            options.max_openings
        } else {
            0
        };
        let closing = CloseOptions::new(tolerance_mm).with_max_openings(openings);
        closed = close_faces(&mut topo, &loose, closing).map_err(|error| refuse(error.into()))?;
        solids.extend(&closed.solids);
        if solids.is_empty() {
            return Err(refuse(StepRepairRefusal::NoSolid {
                open_edges: closed.open_edges,
            }));
        }
        if !closed.loose.is_empty() {
            return Err(refuse(StepRepairRefusal::LooseFaces {
                faces: closed.loose.len(),
                open_edges: closed.open_edges,
            }));
        }
    }

    let left = joined_off_faces(&topo, &closed, &allowed, tolerance_mm)
        .map_err(|error| refuse(unsound(&error)))?;
    if left.edges > 0 {
        return Err(refuse(StepRepairRefusal::EdgesOffFaces {
            edges: left.edges,
            gap_mm: left.gap,
        }));
    }

    let mut turned_faces = 0;
    for (face, source) in &closed.sources {
        let now = topo.face(*face).map_err(|error| refuse(unsound(&error)))?;
        let turned = stated
            .get(source)
            .is_some_and(|&before| before != now.is_reversed());
        turned_faces += usize::from(turned);
    }

    let deflection = before.diagonal_mm / 500.0;
    let mut expected = surveyed.volume();
    for &solid in &closed.solids {
        let SolidVolume { volume, error, .. } =
            solid_volume(&mut topo, solid, deflection, options.exact_volume)
                .map_err(|error| refuse(unsound(&error)))?;
        expected.add(volume, error);
    }
    // The part is known no better than before: gaps the file allowed for are
    // still there.
    let step = write_step_within(&topo, &solids, shape.uncertainty)
        .map_err(|error| refuse(unsound(&error)))?;
    // The writer declares whatever makes the file true, a plane that misses its
    // corners by half the part as well. One uncertainty holds for the whole
    // file, so this is no more than the widest gap any of it may have.
    let most_gap = if closed.solids.is_empty() {
        shape.uncertainty
    } else {
        shape.uncertainty.max(tolerance_mm)
    };
    let check = read_back(&step, solids.len(), expected, most_gap, options).map_err(refuse)?;
    let after = StepShapeCounts::from(&check);
    let size_change = (after.diagonal_mm - before.diagonal_mm).abs() / before.diagonal_mm;
    let volume_change = (before.volume_mm3 > 0.0)
        .then(|| (after.volume_mm3 - before.volume_mm3).abs() / before.volume_mm3);
    if size_change > options.max_size_change {
        return Err(refuse(StepRepairRefusal::SizeChanged {
            change: size_change,
            limit: options.max_size_change,
        }));
    }
    if let Some(change) = volume_change.filter(|&change| change > options.max_volume_change) {
        return Err(refuse(StepRepairRefusal::VolumeChanged {
            change,
            limit: options.max_volume_change,
        }));
    }
    Ok(StepRepair {
        step,
        report: StepRepairReport {
            method: if closed.new_faces == 0 {
                StepRepairMethod::Healed
            } else {
                StepRepairMethod::HealedAndCapped
            },
            tolerance_mm,
            capped_openings: closed.openings,
            new_faces: closed.new_faces,
            curved_faces: closed.curved_faces,
            open_pieces: closed.open_pieces,
            reordered_loops: reordered_loops(&diagnostics),
            edges_off_faces: surveyed.off_faces.edges,
            turned_solids: surveyed.turned_solids,
            turned_faces,
            before,
            after,
            volume_change,
            size_change,
        },
        diagnostics,
        check,
        topology: topo,
        solids,
    })
}

/// The edges of the solids that were `closed` which leave a face they bound.
///
/// Each is held to what is `allowed` of the face it came from: what its own
/// representation declares, or the tolerance of the joining. What another
/// body of the file is known to is no excuse. A new face is as good as those
/// of its solid, whose edges it was made from.
fn joined_off_faces(
    topo: &Topology,
    closed: &ClosedFaces,
    allowed: &HashMap<FaceId, f64>,
    tolerance_mm: f64,
) -> Result<OffFaces, IoError> {
    let of_source: HashMap<FaceId, f64> = closed
        .sources
        .iter()
        .filter_map(|(face, source)| Some((*face, *allowed.get(source)?)))
        .collect();
    let mut found = OffFaces::default();
    for &solid in &closed.solids {
        let faces = solid_faces(topo, solid)?;
        let most = faces
            .iter()
            .filter_map(|face| of_source.get(face))
            .fold(tolerance_mm, |most, &one| most.max(one));
        found.add(edges_off_faces(topo, &faces, |face| {
            of_source.get(&face).copied().unwrap_or(most)
        })?);
    }
    Ok(found)
}

fn unsound(error: &dyn std::error::Error) -> StepRepairRefusal {
    StepRepairRefusal::Unsound {
        reason: error.to_string(),
    }
}

impl From<CloseRefusal> for StepRepairRefusal {
    fn from(refusal: CloseRefusal) -> Self {
        match refusal {
            CloseRefusal::TooManyOpenings { found, limit } => {
                Self::TooManyOpenings { found, limit }
            }
            CloseRefusal::OpeningNotCovered { reason } => Self::OpeningNotCovered { reason },
            CloseRefusal::OpeningsNotLoops => Self::OpeningNotCovered {
                reason: refusal.to_string(),
            },
            CloseRefusal::NoVolume => Self::NoVolume,
            CloseRefusal::LimitExceeded { resource, limit } => {
                Self::LimitExceeded { resource, limit }
            }
            other => Self::Unsound {
                reason: other.to_string(),
            },
        }
    }
}

/// What the written file is to a reader, if that is `count` solids of
/// the `expected` volume together whose edges lie within `most_gap`
/// millimetres of their faces.
fn read_back(
    step: &str,
    count: usize,
    expected: VolumeTotal,
    most_gap: f64,
    options: &StepRepairOptions,
) -> Result<StepSolidCheck, StepRepairRefusal> {
    // The file is our own: it may be longer than the one it came from.
    let mut limits = options.limits;
    limits.max_input_bytes = limits.max_input_bytes.max(step.len());
    limits.max_model_entities = limits.max_model_entities.max(step.len());
    let check = check(
        step.as_bytes(),
        &StepCheckOptions {
            limits,
            deflection: options.deflection,
            keep_triangles: options.keep_triangles,
            exact_volume: options.exact_volume,
        },
        most_gap,
    );
    match &check.outcome {
        StepSolidOutcome::ClosedSolids => {}
        StepSolidOutcome::FacesNotTriangulated => {
            return Err(StepRepairRefusal::FacesNotTriangulated {
                faces: check.untriangulated_faces.len(),
            });
        }
        StepSolidOutcome::EdgesOffFaces => {
            return Err(StepRepairRefusal::EdgesOffFaces {
                edges: check.edges_off_faces,
                gap_mm: check.widest_gap_mm,
            });
        }
        StepSolidOutcome::FaceSidesUndecided => {
            return Err(StepRepairRefusal::FaceSidesUndecided {
                solids: check.solids.iter().filter(|s| !s.sides_known).count(),
            });
        }
        StepSolidOutcome::SolidWithoutVolume => return Err(StepRepairRefusal::NoVolume),
        StepSolidOutcome::SolidVolumeUndecided => return Err(StepRepairRefusal::VolumeUndecided),
        outcome => {
            return Err(StepRepairRefusal::Unsound {
                reason: format!("written and read back it is {outcome:?}"),
            });
        }
    }
    if check.inverted_faces > 0 {
        return Err(StepRepairRefusal::Unsound {
            reason: format!(
                "written and read back, {} faces look into it",
                check.inverted_faces
            ),
        });
    }
    let volume = expected.volume();
    let within = volume * SAME_VOLUME + expected.error() + check.volume_error_mm3;
    let changed = (check.volume_mm3 - volume).abs() > within;
    if check.solids.len() != count || changed {
        return Err(StepRepairRefusal::Unsound {
            reason: format!(
                "{count} solids of {volume} mm3, written and read back, are {} of {}",
                check.solids.len(),
                check.volume_mm3
            ),
        });
    }
    Ok(check)
}

/// How near the volumes of a part and of its file must be, as a share, beyond
/// what they are known to.
const SAME_VOLUME: f64 = 1e-6;
