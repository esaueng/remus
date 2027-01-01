//! Closed solids from faces that almost bound one.
//!
//! [`close_faces`] joins faces along the edges they share within a
//! tolerance, however the faces were split into bodies before, and makes a
//! solid of every closed shell that comes of it. Only where none does, and
//! only if asked, it covers the openings that are left.
//!
//! What it does not do: bridge a gap wider than the tolerance, drop a face,
//! or leave out an opening it cannot cover. It then refuses, or reports the
//! faces it could not use.
//!
//! Tier: native, and compiled for wasm32 too: no package of this repository
//! exports it, programs that build these crates themselves may. Faces in,
//! solids out; the faces are only read.

mod assemble;
mod fill;
mod openings;
mod settle;
mod soup;
mod stitch;
mod work;

use remus_topology::Topology;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;
use remus_topology::transaction::run_transacted;

use self::soup::Soup;
use self::work::Work;
use crate::OperationsError;

/// How far [`close_faces`] may go.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub struct CloseOptions {
    /// Edges no farther apart than this are one, in millimetres.
    pub tolerance: f64,
    /// Openings that may be covered where joining alone gives no solid. More
    /// than this refuse; zero covers none and leaves them open.
    pub max_openings: usize,
}

impl CloseOptions {
    /// Join within `tolerance` and cover nothing.
    #[must_use]
    pub const fn new(tolerance: f64) -> Self {
        Self {
            tolerance,
            max_openings: 0,
        }
    }

    /// These options with up to `count` openings covered.
    #[must_use]
    pub const fn with_max_openings(mut self, count: usize) -> Self {
        self.max_openings = count;
        self
    }
}

/// What came of [`close_faces`].
#[derive(Debug, Clone, Default)]
#[non_exhaustive]
pub struct ClosedFaces {
    /// The solids, valid and turned outward.
    pub solids: Vec<SolidId>,
    /// Each face of the solids that was made from one handed in, and that
    /// one. Those made to cover openings are not here.
    pub sources: Vec<(FaceId, FaceId)>,
    /// Faces handed in that bound none of them.
    pub loose: Vec<FaceId>,
    /// Edges of the loose faces that bound one of them only, once joined.
    pub open_edges: usize,
    /// Openings that were covered.
    pub openings: usize,
    /// Faces made to cover them.
    pub new_faces: usize,
    /// Those of them that lie in no plane.
    pub curved_faces: usize,
    /// Pieces the joined faces made up, sharing no edge with each other, that
    /// had the openings. Zero where none was covered.
    pub open_pieces: usize,
}

/// Why [`close_faces`] made nothing.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum CloseRefusal {
    /// The tolerance is no positive length.
    #[error("{tolerance} is no tolerance to join faces with")]
    InvalidTolerance {
        /// What was asked for.
        tolerance: f64,
    },
    /// Edges join in pairs, but no corner is within the tolerance of all the
    /// corners that would become one.
    #[error("corners that would have to become one lie farther apart than the tolerance")]
    CornersTooFarApart,
    /// More openings than may be covered. None was.
    #[error("{found} openings, where at most {limit} may be covered")]
    TooManyOpenings {
        /// Openings that are left.
        found: usize,
        /// [`CloseOptions::max_openings`].
        limit: usize,
    },
    /// The open edges form no loops that could be covered one by one.
    #[error("the open edges form no closed loops")]
    OpeningsNotLoops,
    /// No face covers one of the openings.
    #[error("an opening cannot be covered: {reason}")]
    OpeningNotCovered {
        /// What is in the way.
        reason: String,
    },
    /// Faces close, but enclose nothing.
    #[error("the joined faces enclose no volume")]
    NoVolume,
    /// Faces close, but not into a sound solid.
    #[error("the joined faces make no sound solid: {reason}")]
    Unsound {
        /// What is wrong with it.
        reason: String,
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
    /// The faces cannot be read or built.
    #[error(transparent)]
    Operation(#[from] OperationsError),
}

impl From<remus_topology::TopologyError> for CloseRefusal {
    fn from(error: remus_topology::TopologyError) -> Self {
        Self::Operation(error.into())
    }
}

/// Join `faces` into closed solids.
///
/// Edges that lie on each other within [`CloseOptions::tolerance`] become
/// one, also where one runs along several others. Corners move onto the
/// surfaces that meet there, by no more than the tolerance; what then still
/// stands off a surface is stated in the tolerance of the edge or corner.
/// Surfaces are never changed. Closed shells inside one another bound
/// material and cavities by turns.
///
/// Where no closed shell comes of that and [`CloseOptions::max_openings`]
/// allows it, each opening gets a face: its plane where it has one, else a
/// rational patch that has its edges as sides. Openings that lie in one plane
/// within each other share a face, and one with more than four corners is
/// parted along straight lines into flat ones. A new face that would run
/// through another refuses.
///
/// `faces` are not changed and may go on being used.
///
/// Memory is in proportion to the faces and their edges, and so is time but
/// for pairs that are near each other. Of those a number is looked at that no
/// part comes near; more refuse ([`CloseRefusal::LimitExceeded`]). Covers
/// that lie in one plane are compared with each other, as many pairs as the
/// square of [`CloseOptions::max_openings`].
///
/// # Errors
///
/// Refuses as [`CloseRefusal`] says, with `topo` as it was, also where an edge
/// that is no straight line stores no trim, as its ends do not say which part
/// of the curve it is. Faces that merely stay open are no error: they are
/// [`ClosedFaces::loose`].
pub fn close_faces(
    topo: &mut Topology,
    faces: &[FaceId],
    options: CloseOptions,
) -> Result<ClosedFaces, CloseRefusal> {
    let tolerance = options.tolerance;
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return Err(CloseRefusal::InvalidTolerance { tolerance });
    }
    run_transacted(topo, |topo| close(topo, faces, options))
}

fn close(
    topo: &mut Topology,
    faces: &[FaceId],
    options: CloseOptions,
) -> Result<ClosedFaces, CloseRefusal> {
    let mut soup = Soup::read(topo, faces)?;
    let mut work = Work::new(soup.strands.iter().map(|strand| &strand.curve));
    let (joints, bundles) = stitch::stitch(&mut soup, options.tolerance, &mut work)?;
    settle::settle(&mut soup, &joints, &bundles, options.tolerance)
        .ok_or(CloseRefusal::CornersTooFarApart)?;
    let mut components = soup.components();
    let mut closed = assemble::orient(&mut soup, &components);
    let mut result = ClosedFaces::default();
    if options.max_openings > 0 && !faces.is_empty() && !closed.contains(&true) {
        let openings =
            openings::openings(&soup, &components).ok_or(CloseRefusal::OpeningsNotLoops)?;
        result.openings = openings.len();
        if openings.len() > options.max_openings {
            return Err(CloseRefusal::TooManyOpenings {
                found: openings.len(),
                limit: options.max_openings,
            });
        }
        result.open_pieces = openings::open_pieces(&soup, &components);
        (result.new_faces, result.curved_faces) = openings::cover(&mut soup, openings)?;
        components = soup.components();
        closed = assemble::orient(&mut soup, &components);
    }
    let counts = soup.counts();
    let mut whole = Vec::new();
    for (members, closed) in components.iter().zip(closed) {
        if closed {
            whole.push(members);
            continue;
        }
        for &patch in members {
            result.loose.extend(soup.patches[patch].source);
            result.open_edges += soup.patches[patch]
                .loops
                .iter()
                .flatten()
                .filter(|used| counts[used.strand] == 1)
                .count();
        }
    }
    result.solids = assemble::solids(topo, &soup, &whole, &mut work, &mut result.sources)?;
    Ok(result)
}
