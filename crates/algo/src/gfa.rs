// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Top-level GFA orchestrator.
//!
//! Runs the complete General Fuse Algorithm pipeline:
//! PaveFiller -> Builder -> BOP -> assemble.

use remus_math::compact_sort::CompactSort;
use remus_math::context::OperationContext;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::BodyClass;
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::shell::ShellId;
use remus_topology::solid::Solid;
use remus_topology::solid::SolidId;

use crate::bop::BooleanOp;
use crate::builder::Builder;
use crate::ds::shape_store::EvolutionStore;
use crate::ds::{GfaArena, GfaShapeStoreN};
use crate::error::AlgoError;
use crate::pave_filler;

/// Result-face provenance in caller-topology face indices:
/// `(result face index, Some(input face index) | None)`.
pub type FaceOriginIndices = Vec<(usize, Option<usize>)>;

thread_local! {
    /// One record per open [`SectionDropScope`] on this thread, innermost
    /// last.
    static SECTION_DROP_SCOPES: std::cell::RefCell<Vec<ScopeState>> =
        const { std::cell::RefCell::new(Vec::new()) };
    /// Open [`ThinCapLensKeep`] guards on this thread.
    static THIN_CAP_LENS_KEEPS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Open [`TouchingResults`] guards on this thread.
    static TOUCHING_RESULTS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Times a [`TouchingResults`] guard let a touching result through on
    /// this thread (see [`TouchingResults::note_relaxed`]).
    static TOUCHING_RELAXED: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

/// Lets the GFA runs on this thread build results whose material touches
/// itself with zero thickness (see
/// [`OperationContext::allow_touching_results`]) while it is held.
///
/// Only shell assembly reads it: a cavity shell that touches the growth
/// shell holding it, at points or along lines, can put the one point
/// assembly probes it at on that shell, where the point classifier cannot
/// say which region holds it. With the guard held, a cavity assembly cannot
/// place that way is read again at pairs of points either side of its faces
/// (see `touching_hole_region` in the solid builder). Without it, assembly
/// is exactly what it was before the guard existed.
#[derive(Debug)]
pub struct TouchingResults {
    _not_send: std::marker::PhantomData<*const ()>,
}

impl TouchingResults {
    /// Hold the guard on this thread until it drops.
    #[must_use]
    pub fn enter() -> Self {
        TOUCHING_RESULTS.with(|held| held.set(held.get() + 1));
        Self {
            _not_send: std::marker::PhantomData,
        }
    }

    /// The guard, entered only when `context` allows touching results.
    #[must_use]
    pub fn enter_if(context: &OperationContext) -> Option<Self> {
        context.allow_touching_results.then(Self::enter)
    }

    /// Whether a guard is held on this thread.
    #[must_use]
    pub fn active() -> bool {
        TOUCHING_RESULTS.with(|held| held.get() > 0)
    }

    /// Record that a step built a result only because the guard was held
    /// (a cavity placed by points beside it, an edge split between material
    /// sectors, a
    /// tangent contact let through), so the caller holds the result to full
    /// validation.
    pub fn note_relaxed() {
        TOUCHING_RELAXED.with(|count| count.set(count.get().wrapping_add(1)));
    }

    /// How many times [`Self::note_relaxed`] has run on this thread; compare
    /// two readings to learn whether a call between them relaxed anything.
    #[must_use]
    pub fn relaxed_count() -> u64 {
        TOUCHING_RELAXED.with(std::cell::Cell::get)
    }
}

impl Drop for TouchingResults {
    fn drop(&mut self) {
        TOUCHING_RESULTS.with(|held| held.set(held.get().saturating_sub(1)));
    }
}

/// Turns on phase FF's thin cap-lens keep (#1742) for the GFA runs on this
/// thread while it is held.
///
/// Phase FF drops a closed section circle as a tangency graze when too few
/// of its samples fall inside both faces. A circle that crosses a plane
/// face's outline into a lens deeper than the strict crossing depth is a
/// real section all the same (two parallel r20 cylinders 39 apart meet each
/// other's cap in a 26° lens), and with this guard held phase FF keeps it.
///
/// Without the guard phase FF only counts such circles
/// ([`SectionDropScope::thin_cap_lenses`]) and drops them as before, so a
/// GFA run is exactly what it was before the keep existed. Keeping the
/// circle can also cost a boolean the previous handling assembled exactly
/// (r5 walls overlapping by 1e-5 cut exactly without it, and are refused
/// with it), so the keep is a retry: the caller runs it only after the
/// unguarded run was refused and counted a candidate.
#[derive(Debug)]
pub struct ThinCapLensKeep {
    _not_send: std::marker::PhantomData<*const ()>,
}

impl ThinCapLensKeep {
    /// Hold the keep on this thread until the guard drops.
    #[must_use]
    pub fn enter() -> Self {
        THIN_CAP_LENS_KEEPS.with(|keeps| keeps.set(keeps.get() + 1));
        Self {
            _not_send: std::marker::PhantomData,
        }
    }

    /// Whether a guard is held on this thread.
    #[must_use]
    pub fn active() -> bool {
        THIN_CAP_LENS_KEEPS.with(|keeps| keeps.get() > 0)
    }
}

impl Drop for ThinCapLensKeep {
    fn drop(&mut self) {
        THIN_CAP_LENS_KEEPS.with(|keeps| keeps.set(keeps.get().saturating_sub(1)));
    }
}

/// A point beside a crossing phase FF certified, at which the operation's
/// result must hold material exactly when the operation says.
///
/// A probe is only a point worth classifying. Nothing is assumed of it: the
/// reader classifies it in each operand and in the result, and refuses on a
/// decided disagreement.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MaterialProbe {
    /// The point to classify.
    pub point: Point3,
    /// How far the point was taken from the crossing, along each face: the
    /// distance at which it is expected to clear both of them.
    pub reach: f64,
    /// The distance from a boundary within which the reader leaves the
    /// point undecided: a quarter of `reach`, and never under the
    /// crossing's [`band`](CrossingProbes::band).
    pub band: f64,
}

/// The points beside one crossing phase FF certified, at which a result is
/// held to its operands.
///
/// Phase FF proves, in closed form, that a closed section circle crosses
/// into a planar face (see [`SectionDropScope::thin_cap_lenses`]). The two
/// faces cross there, so the four points a short way off the crossing, on
/// either side of each face, lie in different combinations of the two
/// operands, and the result separates them. A result built without that
/// section keeps them together: two parallel cylinders whose walls overlap
/// by 0.2, the tool raised 3, came back from an exact cut as the blank
/// untouched, and every structural gate passed it.
///
/// That holds only as far from the crossing as nothing else bounds either
/// operand, and phase FF proves the first step clear of the planar face's
/// own loops alone. With the same tool raised 9.999, the material both hold
/// is 0.001 high, and a step of 0.005 along the normal leaves it: no point
/// of the four lies in both operands, and the blank passes at all of them.
/// The points are therefore read on a ladder ([`CrossingProbes::level`]),
/// the steps halved toward the crossing until the four lie in four
/// different combinations of the operands or the step reaches
/// [`least_reach`](Self::least_reach), which is read last.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CrossingProbes {
    /// The certified crossing: a point of both faces.
    pub crossing: Point3,
    /// The first step across the partner's surface: along its normal at the
    /// crossing, or the section circle's radius in the planar face where
    /// that normal is unread or nearly the plane's.
    pub across: Vec3,
    /// The first step off the planar face, along its normal, as long as
    /// `across`.
    pub off: Vec3,
    /// The shortest step read, and the last: a tolerance and a quarter. A
    /// point that far from a face is clear of it by more than the
    /// [`band`](Self::band), so material more than two and a quarter
    /// tolerances thick in every direction beside the crossing holds a point
    /// of the last level the reader decides. Thinner than two tolerances no
    /// point is a band clear of both its faces, and nothing can be read of
    /// it. (The first ladder stopped at two fifths of the strict crossing
    /// depth, `4e-6`, and the second at four tolerances: a tool sunk `3e-6`,
    /// then `3e-7`, into the blank's top came back from an exact cut as the
    /// blank.)
    pub least_reach: f64,
    /// The least on-boundary band a point is read with: the linear
    /// tolerance. Nearer a face than that a point is not told from lying on
    /// it, and a result whose faces lie within a tolerance of its operands'
    /// is not contradicted for it.
    pub band: f64,
}

impl CrossingProbes {
    /// The most levels a ladder has: steps down to `2⁻⁶³` of the first.
    pub const MAX_LEVELS: u32 = 64;

    /// The four probes of `level`: the crossing stepped by `across` and by
    /// `off`, either way each, both steps halved `level` times. Where a
    /// halved step would be shorter than [`least_reach`](Self::least_reach)
    /// and the step before it was longer, the level steps the least reach
    /// itself, and is the last: a ladder that only halved stopped anywhere
    /// between the least reach and twice it. So does the last level the cap
    /// allows, where the halving has not come down to the least reach by
    /// then (a first step over `2⁶²` times it). `None` past the last level
    /// and for steps that are not finite. Level 0 always exists for a
    /// finite, positive first step.
    #[must_use]
    pub fn level(&self, level: u32) -> Option<[MaterialProbe; 4]> {
        if level >= Self::MAX_LEVELS {
            return None;
        }
        let halved = |level: u32| Some(0.5_f64.powi(i32::try_from(level).ok()?));
        let (along, normal) = (self.across.length(), self.off.length());
        if !along.is_finite() || !normal.is_finite() {
            return None;
        }
        let first = along.min(normal);
        let scale = halved(level)?;
        let past = first * scale < self.least_reach;
        let capped = level + 1 == Self::MAX_LEVELS
            && self.least_reach > 0.0
            && first * scale > self.least_reach;
        let (reach, across, off) = if level > 0 && (past || capped) {
            if past && first * halved(level - 1)? <= self.least_reach {
                return None;
            }
            // The least reach itself, along the first steps' directions: the
            // steps are divided by their length before they are scaled, since
            // the ratio of the two lengths can underflow where neither does.
            let unit = 1.0 / first;
            (
                self.least_reach,
                self.across * unit * self.least_reach,
                self.off * unit * self.least_reach,
            )
        } else {
            (first * scale, self.across * scale, self.off * scale)
        };
        if reach.is_nan() || reach <= 0.0 {
            return None;
        }
        let band = (0.25 * reach).max(self.band);
        let probe = |point: Point3| MaterialProbe { point, reach, band };
        Some([
            probe(self.crossing + across + off),
            probe(self.crossing + across - off),
            probe(self.crossing - across + off),
            probe(self.crossing - across - off),
        ])
    }
}

/// The most crossings one scope keeps the points of. A crossing past that
/// goes unrecorded there and is reported as unprobed, never dropped silently
/// (see [`SectionDropScope::certified_crossing_unprobed`]).
const MAX_SCOPE_CROSSINGS: usize = 1024;

/// What one open [`SectionDropScope`] has recorded.
#[derive(Debug, Default)]
struct ScopeState {
    counts: ScopeCounts,
    // Pending only until assembly of this face partition. A missed spline
    // may be tangent, so it does not by itself count as a lost region.
    plane_spline_omitted: bool,
    crossings: Vec<CrossingProbes>,
    /// A certified crossing left no points here: it yielded none, or the
    /// scope was full.
    unprobed: bool,
}

/// Counts of one open [`SectionDropScope`].
#[derive(Clone, Copy, Debug, Default)]
struct ScopeCounts {
    dropped: u64,
    uncertified_charts: u64,
    uncertified_rescues: u64,
    unrescued_partitions: u64,
    thin_cap_lenses: u64,
    certified_crossings: u64,
    #[cfg(any(test, feature = "perf-counters"))]
    splitter_shadow: [SplitterShadowCounts; SplitterShadowEntry::ALL.len()],
}

/// A legacy face-splitter entry point whose result the UV-arrangement shadow
/// differential re-derives (O2.3d step 0; see
/// `builder/face_splitter/shadow.rs`). Test and `perf-counters` builds only.
#[cfg(any(test, feature = "perf-counters"))]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitterShadowEntry {
    /// `special_cases::try_split_crossing_plane_face`, together with its
    /// only-caller helper `chain_boundary_edges`.
    CrossingPlane,
    /// `special_cases::try_split_disk_by_chords`.
    DiskByChords,
    /// `special_cases::split_periodic_face_into_sectors`.
    PeriodicSectors,
    /// The cylinder arm of `special_cases::split_periodic_face_into_bands`.
    CylinderBands,
}

#[cfg(any(test, feature = "perf-counters"))]
impl SplitterShadowEntry {
    /// Every shadowed entry point, in counter order.
    pub const ALL: [Self; 4] = [
        Self::CrossingPlane,
        Self::DiskByChords,
        Self::PeriodicSectors,
        Self::CylinderBands,
    ];

    /// The legacy function this entry stands for.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::CrossingPlane => "try_split_crossing_plane_face",
            Self::DiskByChords => "try_split_disk_by_chords",
            Self::PeriodicSectors => "split_periodic_face_into_sectors",
            Self::CylinderBands => "split_periodic_face_into_bands[cylinder]",
        }
    }
}

/// How one shadow run of the arrangement path compared with the legacy
/// result that was returned.
#[cfg(any(test, feature = "perf-counters"))]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitterShadowOutcome {
    /// Same regions, wires, vertices, carriers and sub-spans.
    Agreed,
    /// The arrangement produced a different partition.
    Disagreed,
    /// The arrangement declined the face as out of its domain.
    Declined,
    /// The arrangement ran out of its work budget.
    DeclinedOnBudget,
    /// The arrangement claimed the face and then refused it with an error,
    /// which an early dispatch would propagate.
    Refused,
}

/// Shadow-differential counts of one legacy entry point.
#[cfg(any(test, feature = "perf-counters"))]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SplitterShadowCounts {
    /// Legacy results adopted while the shadow differential was enabled.
    pub fired: u64,
    /// Of those, arrangement results equal to the legacy result.
    pub agreed: u64,
    /// Arrangement results that differ from the legacy result.
    pub disagreed: u64,
    /// Faces the arrangement declined for a reason other than its budget.
    pub declined: u64,
    /// Faces the arrangement gave up on for lack of work budget.
    pub declined_on_budget: u64,
    /// Faces the arrangement claimed and then refused with an error.
    pub refused: u64,
}

/// Records the open section chains the face splitter drops while it is open.
///
/// The internal-loops splitter keeps only closed section chains. A chain
/// whose loose ends lie inside the face means the face's section set is
/// incomplete there, and the face is kept or discarded whole. That is often
/// harmless (the hammer holder's replays drop dozens and match their
/// references), but it is also how an exact boolean returned a swept tube
/// untouched by its cutter (OpenZCAD issue 1242). Nothing samples a dropped
/// chain into correctness: the count is a diagnostic its operation consults.
///
/// A scope belongs to one operation: open it before the operation's first
/// GFA call and read it where the operation accepts a result. Scopes nest,
/// and a drop counts in every open scope, so an outer operation sees the
/// drops of the inner booleans it runs (a compound fold, a region split),
/// and no reader can consume or clear another operation's count. The GFA
/// runs on the calling thread, which is where the scope must be opened.
#[derive(Debug)]
pub struct SectionDropScope {
    depth: usize,
}

impl SectionDropScope {
    /// Open a scope on this thread.
    #[must_use]
    pub fn enter() -> Self {
        SECTION_DROP_SCOPES.with(|scopes| {
            let mut scopes = scopes.borrow_mut();
            scopes.push(ScopeState::default());
            Self {
                depth: scopes.len(),
            }
        })
    }

    /// Open section chains dropped since this scope opened.
    #[must_use]
    pub fn dropped(&self) -> u64 {
        self.counts().dropped
    }

    /// Faces admitted to the exact chart partition (a torus face whose
    /// boundary lifts to a chart rectangle and whose sections are all
    /// supported exact curves) whose certificate failed since this scope
    /// opened. Such a face was handed to the established torus emitters,
    /// whose result nothing certifies: an operation that reports an exact
    /// result must refuse when this is non-zero. Faces outside the family
    /// are not counted.
    #[must_use]
    pub fn uncertified_charts(&self) -> u64 {
        self.counts().uncertified_charts
    }

    /// Planar faces and cylinder laterals whose established partition
    /// failed its consistency checks, whose certified re-partition admitted
    /// them, and whose certificate then failed, since this scope opened. The
    /// established result was kept. The consistency checks are estimates
    /// (see `partition_tiles_face`), so the established result may still be
    /// right; nothing certifies it. Faces outside the chart family are not
    /// counted.
    #[must_use]
    pub fn uncertified_rescues(&self) -> u64 {
        self.counts().uncertified_rescues
    }

    /// Failed partitions no certified re-partition admits since this scope
    /// opened: cylinder laterals whose split discarded an incomplete wire
    /// loop, bicubic faces missing a spline section, and planes missing a
    /// spline section when assembly discarded an open shell fragment. The
    /// established result was kept with a region of the face missing from
    /// it. Assembly can still close such a shell by dropping the open
    /// fragment the lost region leaves, and return a valid solid with
    /// material restored or removed (remus#2035: a groove across a turned
    /// blind bore refilled the bore). An operation that reports an exact
    /// result must refuse when this is non-zero.
    #[must_use]
    pub fn unrescued_partitions(&self) -> u64 {
        self.counts().unrescued_partitions
    }

    /// Closed section circles phase FF found crossing into a planar face by
    /// more than the strict crossing depth and dropped anyway, because no
    /// [`ThinCapLensKeep`] was held, since this scope opened. Non-zero means
    /// a retry under the keep may assemble what this run could not.
    #[must_use]
    pub fn thin_cap_lenses(&self) -> u64 {
        self.counts().thin_cap_lenses
    }

    /// The points beside every crossing phase FF certified since this scope
    /// opened, whether its section was then kept or dropped (see
    /// [`CrossingProbes`]). An operation that reports an exact result must
    /// refuse one that contradicts its operands' material at any of them,
    /// and one built while
    /// [`certified_crossing_unprobed`](Self::certified_crossing_unprobed)
    /// holds.
    #[must_use]
    pub fn crossing_probes(&self) -> Vec<CrossingProbes> {
        SECTION_DROP_SCOPES.with(|scopes| {
            scopes
                .borrow()
                .get(self.depth - 1)
                .map(|scope| scope.crossings.clone())
                .unwrap_or_default()
        })
    }

    /// How many crossings phase FF certified since this scope opened (see
    /// [`crossing_probes`](Self::crossing_probes)).
    #[must_use]
    pub fn certified_crossings(&self) -> u64 {
        self.counts().certified_crossings
    }

    /// Whether a crossing phase FF certified since this scope opened left
    /// no points in it: they could not be placed, or the scope already held
    /// as many crossings as it keeps. The result cannot then be held to that
    /// crossing, and an operation that reports an exact result must refuse.
    #[must_use]
    pub fn certified_crossing_unprobed(&self) -> bool {
        SECTION_DROP_SCOPES.with(|scopes| {
            scopes
                .borrow()
                .get(self.depth - 1)
                .is_some_and(|scope| scope.unprobed)
        })
    }

    /// Shadow-differential counts of one legacy splitter entry point since
    /// this scope opened. All zero unless the differential was enabled (see
    /// `builder/face_splitter/shadow.rs`).
    #[cfg(any(test, feature = "perf-counters"))]
    #[must_use]
    pub fn splitter_shadow(&self, entry: SplitterShadowEntry) -> SplitterShadowCounts {
        self.counts().splitter_shadow[entry as usize]
    }

    fn counts(&self) -> ScopeCounts {
        SECTION_DROP_SCOPES.with(|scopes| {
            scopes
                .borrow()
                .get(self.depth - 1)
                .map(|scope| scope.counts)
                .unwrap_or_default()
        })
    }
}

impl Drop for SectionDropScope {
    fn drop(&mut self) {
        SECTION_DROP_SCOPES.with(|scopes| scopes.borrow_mut().truncate(self.depth - 1));
    }
}

/// Count one open section chain the face splitter dropped, in every open
/// [`SectionDropScope`] on this thread.
pub(crate) fn note_dropped_open_section_chain() {
    note(|c| c.dropped = c.dropped.saturating_add(1));
}

/// Count one admitted chart face whose certificate failed (see
/// [`SectionDropScope::uncertified_charts`]).
pub(crate) fn note_uncertified_chart() {
    note(|c| c.uncertified_charts = c.uncertified_charts.saturating_add(1));
}

/// Count one failed established partition whose admitted certified
/// re-partition failed its certificate (see
/// [`SectionDropScope::uncertified_rescues`]).
pub(crate) fn note_uncertified_rescue() {
    note(|c| c.uncertified_rescues = c.uncertified_rescues.saturating_add(1));
}

/// Count one failed partition missing a loop or section which no
/// certified re-partition admits (see
/// [`SectionDropScope::unrescued_partitions`]).
pub(crate) fn note_unrescued_partition() {
    note(|c| c.unrescued_partitions = c.unrescued_partitions.saturating_add(1));
}

/// A partition belongs to a single build. Only the innermost operation
/// pairs its split and assembly observations, even during a compound fold.
pub(crate) fn begin_partition() {
    SECTION_DROP_SCOPES.with(|scopes| {
        if let Some(scope) = scopes.borrow_mut().last_mut() {
            scope.plane_spline_omitted = false;
        }
    });
}

pub(crate) fn note_omitted_plane_spline() {
    SECTION_DROP_SCOPES.with(|scopes| {
        if let Some(scope) = scopes.borrow_mut().last_mut() {
            scope.plane_spline_omitted = true;
        }
    });
}

/// A small open shell may be a harmless duplicate. With a lost spline
/// section it could be the only trace of the region on the other side.
/// Report the failed partition once to every caller of this operation.
pub(crate) fn note_discarded_fragment() {
    let omitted = SECTION_DROP_SCOPES.with(|scopes| {
        scopes
            .borrow_mut()
            .last_mut()
            .is_some_and(|s| std::mem::take(&mut s.plane_spline_omitted))
    });
    if omitted {
        note_unrescued_partition();
    }
}

/// Count one thin cap-lens circle dropped without a [`ThinCapLensKeep`]
/// (see [`SectionDropScope::thin_cap_lenses`]).
pub(crate) fn note_thin_cap_lens() {
    note(|c| c.thin_cap_lenses = c.thin_cap_lenses.saturating_add(1));
}

/// Record one closed section phase FF certified as crossing into a planar
/// face, and the points beside each place it enters, in every open
/// [`SectionDropScope`] on this thread (see
/// [`SectionDropScope::crossing_probes`]). A section without points, and one
/// a scope has no room for (it keeps [`MAX_SCOPE_CROSSINGS`], and never part
/// of a section's set), marks that scope
/// [unprobed](SectionDropScope::certified_crossing_unprobed).
pub(crate) fn note_certified_crossing(crossings: &[CrossingProbes]) {
    SECTION_DROP_SCOPES.with(|scopes| {
        for scope in scopes.borrow_mut().iter_mut() {
            scope.counts.certified_crossings = scope.counts.certified_crossings.saturating_add(1);
            if !crossings.is_empty()
                && scope.crossings.len() + crossings.len() <= MAX_SCOPE_CROSSINGS
            {
                scope.crossings.extend_from_slice(crossings);
            } else {
                scope.unprobed = true;
            }
        }
    });
}

/// Count one shadow-differential run of a legacy splitter entry point (see
/// [`SectionDropScope::splitter_shadow`]).
#[cfg(any(test, feature = "perf-counters"))]
pub(crate) fn note_splitter_shadow(entry: SplitterShadowEntry, outcome: SplitterShadowOutcome) {
    note(|c| {
        let counts = &mut c.splitter_shadow[entry as usize];
        counts.fired = counts.fired.saturating_add(1);
        let slot = match outcome {
            SplitterShadowOutcome::Agreed => &mut counts.agreed,
            SplitterShadowOutcome::Disagreed => &mut counts.disagreed,
            SplitterShadowOutcome::Declined => &mut counts.declined,
            SplitterShadowOutcome::DeclinedOnBudget => &mut counts.declined_on_budget,
            SplitterShadowOutcome::Refused => &mut counts.refused,
        };
        *slot = slot.saturating_add(1);
    });
}

fn note(f: impl Fn(&mut ScopeCounts)) {
    SECTION_DROP_SCOPES.with(|scopes| {
        for scope in scopes.borrow_mut().iter_mut() {
            f(&mut scope.counts);
        }
    });
}

/// Run the complete GFA boolean operation with default tolerance.
///
/// This is the single entry point for boolean operations via the GFA.
///
/// # Errors
///
/// Returns [`AlgoError`] if any stage fails.
pub fn boolean(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
) -> Result<SolidId, AlgoError> {
    // Identical-solid fast path: avoid the full GFA pipeline when both
    // operands are the same topology entity.
    if solid_a == solid_b {
        return match op {
            BooleanOp::Fuse | BooleanOp::Intersect => {
                // A ∪ A = A, A ∩ A = A — return the original solid.
                // The caller (operations crate) copies if needed.
                Ok(solid_a)
            }
            BooleanOp::Cut => {
                // A \ A = empty
                Err(AlgoError::AssemblyFailed(
                    "Cut of identical solids produces empty result".into(),
                ))
            }
        };
    }
    boolean_with_context(topo, op, solid_a, solid_b, &OperationContext::new())
}

/// Run the complete GFA boolean operation under an explicit
/// [`OperationContext`].
///
/// This is the context-carrying entry point the pipeline converges on. The
/// context's tolerance drives every GFA stage, and its work budgets bound
/// NURBS surface-surface marching in the pave filler. The default context
/// reproduces [`boolean_with_tolerance`] with the default tolerance exactly;
/// like that function, this runs the full pipeline even
/// for identical operands ([`boolean`] carries the identical-solid fast
/// path).
///
/// # Errors
///
/// Returns [`AlgoError`] if any stage fails.
pub fn boolean_with_context(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
    context: &OperationContext,
) -> Result<SolidId, AlgoError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        boolean_with_context_impl(topo, op, solid_a, solid_b, context, None)
    })
}

/// Run the complete GFA boolean operation with custom tolerance.
///
/// Stages:
/// 1. **PaveFiller** — intersect shapes, build pave blocks
/// 2. **Builder** — split faces, classify sub-faces
/// 3. **BOP + assemble** — select faces, build result solid
///
/// # Errors
///
/// Returns [`AlgoError`] if any stage fails.
pub fn boolean_with_tolerance(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
    tol: Tolerance,
) -> Result<SolidId, AlgoError> {
    let context = OperationContext::new().with_tolerance(tol);
    boolean_with_context(topo, op, solid_a, solid_b, &context)
}

/// Final assembly check for a candidate undergoing same-domain healing.
///
/// The raw intersection can still have overlapping sphere faces sharing
/// a rim three ways. Check the chord and orientations on the healed shell.
#[must_use]
pub struct AssemblyCheck {
    selection: Option<(SolidId, SolidId, BooleanOp)>,
    chord: Option<crate::builder::sphere_cap::Chord>,
    tol: Tolerance,
}

impl AssemblyCheck {
    /// # Errors
    /// Refuses crossing caps whose final shell lost the chord or its orientation.
    pub fn verify(&self, topo: &Topology, solid: SolidId) -> Result<(), AlgoError> {
        if let Some((a, b, op)) = self.selection {
            crate::builder::sphere_cap::verify_selection(topo, a, b, &[solid], op, self.tol)?;
        }
        crate::builder::sphere_cap::verify(topo, &[solid], self.chord, self.tol)
    }
}

/// Return the GFA candidate together with its required post-healing check.
///
/// # Errors
/// Propagates failures of the intersection, splitting and assembly stages.
pub fn boolean_for_healing(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
    context: &OperationContext,
) -> Result<(SolidId, AssemblyCheck), AlgoError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let tol = context.tolerance;
        let chord = crate::builder::sphere_cap::chord(topo, solid_a, solid_b, tol);
        // With both discs on the minor side, the union leaves a
        // single spherical region. Its raw loop can be reversed before
        // healing. A larger cap can also leave a complementary patch,
        // so retain the pre-healing check there.
        let defer = op == BooleanOp::Intersect
            || (op == BooleanOp::Fuse && chord.is_some_and(|c| c.minor_caps));
        let selection = crate::builder::sphere_cap::disconnected(topo, solid_a, solid_b, tol)
            .then_some((solid_a, solid_b, op));
        let result = boolean_with_context_impl(
            topo,
            op,
            solid_a,
            solid_b,
            context,
            Some((defer, selection.is_some())),
        )?;
        Ok((
            result,
            AssemblyCheck {
                selection,
                chord,
                tol,
            },
        ))
    })
}

fn boolean_with_context_impl(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
    context: &OperationContext,
    healing: Option<(bool, bool)>,
) -> Result<SolidId, AlgoError> {
    context.check_cancelled()?;
    let _touching = TouchingResults::enter_if(context);
    // Refuse unsupported curve types up front, by name. The pave filler,
    // face splitter and classifier all lack hyperbola/parabola support;
    // letting such an input through would make them fall back to a chord
    // or a straight line and return a plausible but geometrically wrong
    // solid. Failing closed here is the only honest option until the
    // intersection phases learn these conics.
    reject_unsupported_curves(topo, solid_a)?;
    reject_unsupported_curves(topo, solid_b)?;

    // Create an isolated shape store with deep-copied input solids.
    // The GFA pipeline operates entirely within the store, avoiding
    // vertex/edge identity conflicts with the caller's topology.
    let mut store = crate::ds::GfaShapeStore::new(topo, solid_a, solid_b)?;

    // Stage 1: PaveFiller — intersection + pave block construction
    context.check_cancelled()?;
    let mut arena = GfaArena::new();
    pave_filler::run_pave_filler_with_context(
        &mut store.topo,
        store.solid_a,
        store.solid_b,
        context,
        &mut arena,
    )?;

    // Stage 2: Builder — face splitting + classification
    context.check_cancelled()?;
    let mut builder = Builder::with_context(
        std::mem::take(&mut store.topo),
        arena,
        store.solid_a,
        store.solid_b,
        context,
    );
    builder.perform()?;

    // Stage 3: BOP selection + assembly
    context.check_cancelled()?;
    let (store_topo, store_result) = if let Some((defer_chord, defer_selection)) = healing {
        builder.defer_cap_selection = defer_selection;
        builder.build_candidate(op, defer_chord)?
    } else {
        builder.build_result(op)?
    };
    store.topo = store_topo;

    // Export result solid back to the caller's topology
    context.check_cancelled()?;
    let result = store.export_solid(topo, store_result)?;

    context.check_cancelled()?;

    Ok(result)
}

/// The result of [`boolean_patch`]: the faces a boolean leaves where the
/// tool touches the blank, in the store topology they were built in.
pub struct CutPatch {
    /// The store topology holding the patch.
    pub topo: Topology,
    /// The patch faces after assembly's cleanup passes: the touched blank
    /// faces' pieces and the tool pieces the operation keeps (for a cut, the
    /// blank's pieces outside the tool and the tool's inside the blank,
    /// reversed). For a cut or fuse they do not close on their own; the
    /// blank's untouched faces close them. For an intersect they are the
    /// whole result.
    pub faces: Vec<FaceId>,
    /// Store input edge index → caller edge index, for the edges copied in.
    /// A patch edge listed here is the caller edge unchanged.
    pub edge_to_caller: DetHashMap<usize, usize>,
    /// Store input vertex index → caller vertex index.
    pub vertex_to_caller: DetHashMap<usize, usize>,
}

/// [`boolean_patch`] for a cut.
///
/// # Errors
///
/// Returns [`AlgoError`] for unsupported curves or any GFA stage failure.
pub fn cut_patch(
    topo: &Topology,
    a: SolidId,
    faces_a: &[FaceId],
    b: SolidId,
    context: &OperationContext,
) -> Result<CutPatch, AlgoError> {
    boolean_patch(topo, BooleanOp::Cut, a, faces_a, b, context)
}

/// Run `op` on the faces `faces_a` of the blank `a` and the whole tool `b`.
///
/// This is the store-local GFA behind the operations crate's opt-in
/// store-local booleans (stage 4 of `docs/performance/perf-local-boolean.md`).
///
/// The store holds `faces_a` as an open patch and the whole tool. The pave
/// filler and face splitting run on them as on whole operands; tool pieces
/// are classified against the whole blank in `topo`; selection for `op` and
/// assembly's cleanup passes run on the patch, which is returned without
/// being closed into a shell. The caller proves that no other face of `a`
/// meets `b` (so each lies outside it: a cut or fuse keeps it, an intersect
/// drops it) and splices the patch back.
///
/// # Errors
///
/// Returns [`AlgoError`] for unsupported curves or any GFA stage failure.
pub fn boolean_patch(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    faces_a: &[FaceId],
    b: SolidId,
    context: &OperationContext,
) -> Result<CutPatch, AlgoError> {
    context.check_cancelled()?;
    reject_unsupported_curves(topo, a)?;
    reject_unsupported_curves(topo, b)?;
    let mut store = crate::ds::GfaShapeStore::with_face_subset(topo, faces_a, b)?;

    context.check_cancelled()?;
    let mut arena = GfaArena::new();
    pave_filler::run_pave_filler_with_context(
        &mut store.topo,
        store.solid_a,
        store.solid_b,
        context,
        &mut arena,
    )?;

    context.check_cancelled()?;
    let mut builder = Builder::with_context(
        std::mem::take(&mut store.topo),
        arena,
        store.solid_a,
        store.solid_b,
        context,
    );
    builder.perform_against_full_a((topo, a))?;

    context.check_cancelled()?;
    let (patch_topo, faces, _sources) = builder.build_patch(op)?;
    Ok(CutPatch {
        topo: patch_topo,
        faces,
        edge_to_caller: store.input_edge_to_caller,
        vertex_to_caller: store.input_vertex_to_caller,
    })
}

/// Split a solid with a first-class sheet-body face set.
///
/// The sheet is installed in the isolated GFA topology behind a traversal-only
/// solid adapter. That adapter is never classified as a volume and its faces
/// are never passed through boolean selection: they participate only in pave
/// filling, face partitioning, and the two oppositely oriented cell closures.
/// The currently qualified exact subset is one cylindrical sheet face.
///
/// # Errors
///
/// Returns [`AlgoError::UnsupportedSheetSplit`] when the root is not a sheet,
/// the sheet is not the qualified single cylindrical face, or it does not
/// separate the solid into two cells. Other GFA and topology errors propagate.
pub fn split_by_sheet(
    topo: &mut Topology,
    solid: SolidId,
    sheet: ShellId,
) -> Result<Vec<SolidId>, AlgoError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        split_by_sheet_impl(topo, solid, sheet)
    })
}

fn split_by_sheet_impl(
    topo: &mut Topology,
    solid: SolidId,
    sheet: ShellId,
) -> Result<Vec<SolidId>, AlgoError> {
    topo.solid(solid)?;
    let sheet_data = topo.shell(sheet)?;
    if sheet_data.body_class() != BodyClass::Sheet {
        return Err(AlgoError::UnsupportedSheetSplit {
            reason: format!(
                "tool shell is tagged `{}` instead of `sheet`",
                sheet_data.body_class().as_str()
            ),
        });
    }
    let [sheet_face] = sheet_data.faces() else {
        return Err(AlgoError::UnsupportedSheetSplit {
            reason: format!(
                "qualified sheet split requires exactly one face, got {}",
                sheet_data.faces().len()
            ),
        });
    };
    let FaceSurface::Cylinder(cylinder) = topo.face(*sheet_face)?.surface() else {
        return Err(AlgoError::UnsupportedSheetSplit {
            reason: format!(
                "qualified sheet split requires a cylindrical face, got `{}`",
                topo.face(*sheet_face)?.surface().type_tag()
            ),
        });
    };
    let cylinder = cylinder.clone();

    reject_unsupported_curves(topo, solid)?;

    // A full clone is the isolation boundary. Existing handles remain valid in
    // it, so the sheet shell can be put behind a traversal-only adapter without
    // mutating or reclassifying the caller's first-class sheet body.
    let mut store_topo = topo.clone();
    let sheet_adapter = store_topo.add_solid(Solid::new(sheet, Vec::new()));
    reject_unsupported_curves(&store_topo, sheet_adapter)?;

    let tol = Tolerance::default();
    let mut arena = GfaArena::new();
    pave_filler::run_pave_filler(&mut store_topo, solid, sheet_adapter, tol, &mut arena)?;
    let mut builder = Builder::with_tolerance(store_topo, arena, solid, sheet_adapter, tol);
    builder.perform_sheet_arrangement()?;
    let (store_topo, store_regions) = builder.build_cylindrical_sheet_regions(&cylinder)?;

    let mut regions = Vec::with_capacity(store_regions.len());
    for region in store_regions {
        regions.push(crate::ds::shape_store::deep_copy_solid(&store_topo, topo, region)?.0);
    }
    Ok(regions)
}

/// Trim a first-class sheet body against a solid, retaining either its inside
/// or outside face patches.
///
/// The sheet is a face-set operand: a traversal-only adapter feeds its faces
/// through pave filling and splitting, but it is classified only against the
/// real solid and is never interpreted as bounding material.
///
/// # Errors
///
/// Returns [`AlgoError::UnsupportedSheetTrim`] for an incorrectly tagged,
/// empty, coincident, or empty-result sheet configuration. Other exact GFA and
/// topology failures propagate.
pub fn trim_sheet_by_solid(
    topo: &mut Topology,
    sheet: ShellId,
    solid: SolidId,
    keep_inside: bool,
) -> Result<ShellId, AlgoError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        trim_sheet_by_solid_impl(topo, sheet, solid, keep_inside)
    })
}

fn trim_sheet_by_solid_impl(
    topo: &mut Topology,
    sheet: ShellId,
    solid: SolidId,
    keep_inside: bool,
) -> Result<ShellId, AlgoError> {
    topo.solid(solid)?;
    let sheet_data = topo.shell(sheet)?;
    if sheet_data.body_class() != BodyClass::Sheet {
        return Err(AlgoError::UnsupportedSheetTrim {
            reason: format!(
                "tool shell is tagged `{}` instead of `sheet`",
                sheet_data.body_class().as_str()
            ),
        });
    }
    if sheet_data.faces().is_empty() {
        return Err(AlgoError::UnsupportedSheetTrim {
            reason: "sheet contains no faces".into(),
        });
    }
    let sheet_faces = sheet_data.faces().to_vec();
    let solid_faces = remus_topology::explorer::solid_faces(topo, solid)?;
    if sheet_faces.iter().any(|face| solid_faces.contains(face)) {
        return Err(AlgoError::UnsupportedSheetTrim {
            reason: "sheet and solid share a face identity; keep-side classification is ambiguous"
                .into(),
        });
    }

    reject_unsupported_curves(topo, solid)?;
    let mut store_topo = topo.clone();
    let sheet_adapter = store_topo.add_solid(Solid::new(sheet, Vec::new()));
    reject_unsupported_curves(&store_topo, sheet_adapter)?;

    let tol = Tolerance::default();
    let mut arena = GfaArena::new();
    pave_filler::run_pave_filler(&mut store_topo, solid, sheet_adapter, tol, &mut arena)?;
    let mut builder = Builder::with_tolerance(store_topo, arena, solid, sheet_adapter, tol);
    builder.perform_sheet_arrangement()?;
    let (store_topo, store_sheet) = builder.build_sheet_trim(keep_inside)?;
    crate::ds::shape_store::deep_copy_sheet(&store_topo, topo, store_sheet)
}

/// Mutually trim two first-class planar sheets by their oriented sides.
///
/// Positive is the side each sheet's effective face normal points toward;
/// negative is the opposite side. Both input sheets participate only as face
/// sets, and both returned handles are new first-class sheets.
///
/// # Errors
///
/// Returns [`AlgoError::UnsupportedSheetTrim`] unless both operands are
/// distinct, single-face planar sheets that split each other transversally.
pub fn mutual_trim_sheets(
    topo: &mut Topology,
    sheet_a: ShellId,
    sheet_b: ShellId,
    keep_a_positive: bool,
    keep_b_positive: bool,
) -> Result<(ShellId, ShellId), AlgoError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        mutual_trim_sheets_impl(topo, sheet_a, sheet_b, keep_a_positive, keep_b_positive)
    })
}

/// Trim one first-class planar sheet by one oriented side of another.
///
/// The tool sheet is used only to split and classify the target. It need not
/// itself be divided by the finite target intersection.
///
/// # Errors
///
/// Returns [`AlgoError::UnsupportedSheetTrim`] unless both operands are
/// distinct, single-face planar sheets and the tool splits the target.
pub fn trim_sheet_by_sheet(
    topo: &mut Topology,
    target: ShellId,
    tool: ShellId,
    keep_positive: bool,
) -> Result<ShellId, AlgoError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        trim_sheet_by_sheet_impl(topo, target, tool, keep_positive)
    })
}

fn planar_sheet(
    topo: &Topology,
    sheet: ShellId,
    label: &str,
) -> Result<(remus_math::vec::Vec3, f64), AlgoError> {
    let shell = topo.shell(sheet)?;
    if shell.body_class() != BodyClass::Sheet {
        return Err(AlgoError::UnsupportedSheetTrim {
            reason: format!(
                "{label} shell is tagged `{}` instead of `sheet`",
                shell.body_class().as_str()
            ),
        });
    }
    let [face_id] = shell.faces() else {
        return Err(AlgoError::UnsupportedSheetTrim {
            reason: format!(
                "qualified mutual trim requires one face per sheet; {label} has {}",
                shell.faces().len()
            ),
        });
    };
    let face = topo.face(*face_id)?;
    let FaceSurface::Plane { normal, d } = *face.surface() else {
        return Err(AlgoError::UnsupportedSheetTrim {
            reason: format!(
                "qualified mutual trim requires planar sheets; {label} is `{}`",
                face.surface().type_tag()
            ),
        });
    };
    let magnitude = normal.length();
    if !magnitude.is_finite() || magnitude <= f64::EPSILON || !d.is_finite() {
        return Err(AlgoError::UnsupportedSheetTrim {
            reason: format!("{label} has an invalid supporting plane"),
        });
    }
    let normal = normal * magnitude.recip();
    let d = d / magnitude;
    if face.is_reversed() {
        Ok((-normal, -d))
    } else {
        Ok((normal, d))
    }
}

fn mutual_trim_sheets_impl(
    topo: &mut Topology,
    sheet_a: ShellId,
    sheet_b: ShellId,
    keep_a_positive: bool,
    keep_b_positive: bool,
) -> Result<(ShellId, ShellId), AlgoError> {
    if sheet_a == sheet_b {
        return Err(AlgoError::UnsupportedSheetTrim {
            reason: "mutual trim requires two distinct sheet handles".into(),
        });
    }
    let (normal_a, d_a) = planar_sheet(topo, sheet_a, "sheet A")?;
    let (normal_b, d_b) = planar_sheet(topo, sheet_b, "sheet B")?;

    let mut store_topo = topo.clone();
    let adapter_a = store_topo.add_solid(Solid::new(sheet_a, Vec::new()));
    let adapter_b = store_topo.add_solid(Solid::new(sheet_b, Vec::new()));
    reject_unsupported_curves(&store_topo, adapter_a)?;
    reject_unsupported_curves(&store_topo, adapter_b)?;

    let tol = Tolerance::default();
    let mut arena = GfaArena::new();
    pave_filler::run_pave_filler(&mut store_topo, adapter_a, adapter_b, tol, &mut arena)?;
    let mut builder = Builder::with_tolerance(store_topo, arena, adapter_a, adapter_b, tol);
    builder.perform_sheet_sheet_arrangement()?;
    let (store_topo, store_a, store_b) = builder.build_planar_sheet_sheet_trim(
        normal_a,
        d_a,
        normal_b,
        d_b,
        keep_a_positive,
        keep_b_positive,
    )?;
    let result_a = crate::ds::shape_store::deep_copy_sheet(&store_topo, topo, store_a)?;
    let result_b = crate::ds::shape_store::deep_copy_sheet(&store_topo, topo, store_b)?;
    Ok((result_a, result_b))
}

fn trim_sheet_by_sheet_impl(
    topo: &mut Topology,
    target: ShellId,
    tool: ShellId,
    keep_positive: bool,
) -> Result<ShellId, AlgoError> {
    if target == tool {
        return Err(AlgoError::UnsupportedSheetTrim {
            reason: "sheet-by-sheet trim requires distinct target and tool handles".into(),
        });
    }
    let _ = planar_sheet(topo, target, "target sheet")?;
    let (normal_tool, d_tool) = planar_sheet(topo, tool, "tool sheet")?;

    let mut store_topo = topo.clone();
    let adapter_a = store_topo.add_solid(Solid::new(target, Vec::new()));
    let adapter_b = store_topo.add_solid(Solid::new(tool, Vec::new()));
    reject_unsupported_curves(&store_topo, adapter_a)?;
    reject_unsupported_curves(&store_topo, adapter_b)?;

    let tol = Tolerance::default();
    let mut arena = GfaArena::new();
    pave_filler::run_pave_filler(&mut store_topo, adapter_a, adapter_b, tol, &mut arena)?;
    let mut builder = Builder::with_tolerance(store_topo, arena, adapter_a, adapter_b, tol);
    builder.perform_sheet_sheet_arrangement()?;
    let (store_topo, store_result) =
        builder.build_planar_sheet_by_sheet_trim(normal_tool, d_tool, keep_positive)?;
    crate::ds::shape_store::deep_copy_sheet(&store_topo, topo, store_result)
}

/// Fuse **N** solids into one via a single GFA arrangement.
///
/// One pass over all operands instead of the sequential pairwise fuse's
/// re-processing of a growing accumulator (O(n²)). Runs the N-way pave filler
/// (pairwise intersection into one arena, spatially pruned) then the N-way
/// builder (split once, classify each sub-face against all other sources, keep
/// the union boundary, resolve coincident faces).
///
/// Fuse-only, and currently limited to the planar-coincidence cases the N-way
/// builder handles — it returns an error (for the caller to fall back to the
/// sequential fuse) on a non-planar coincident contact or an unresolved
/// coincidence. `sources` must be non-empty; a single source returns a copy.
///
/// # Errors
///
/// Returns [`AlgoError`] if `sources` is empty or any GFA stage fails.
pub fn fuse_n(topo: &mut Topology, sources: &[SolidId]) -> Result<SolidId, AlgoError> {
    fuse_n_with_context(topo, sources, &OperationContext::new())
}

/// Fuse **N** solids under an explicit [`OperationContext`].
///
/// # Errors
///
/// Returns [`AlgoError`] if `sources` is empty or any GFA stage fails.
pub fn fuse_n_with_context(
    topo: &mut Topology,
    sources: &[SolidId],
    context: &OperationContext,
) -> Result<SolidId, AlgoError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        fuse_n_with_context_impl(topo, sources, None, context)
    })
}

/// Most source pairs one N-way fuse intersects. [`fuse_n_with_context`]
/// refuses a source list with more pairs than this, and
/// [`fuse_n_with_candidate_pairs`] a longer candidate list, so a caller
/// building candidates can stop as soon as it would exceed it.
pub use crate::pave_filler::MAX_SOURCE_PAIRS as MAX_NWAY_SOURCE_PAIRS;

/// [`fuse_n_with_context`] intersecting only the given candidate source pairs.
///
/// `candidate_pairs` indexes `sources`. It must be strictly increasing with
/// `i < j`, and every omitted pair must be proven separated by more than the
/// operation tolerance using conservative bounds (bounds enclosing the whole
/// trimmed geometry, not only its vertices), widened by the solids' own
/// vertex/edge tolerances. A pair that cannot be proven separated must be
/// listed. The source-pair budget then counts only
/// the listed pairs, so a large sparse lattice is fused in one arrangement.
///
/// # Errors
///
/// Returns [`AlgoError`] if `sources` is empty, the pair list is malformed or
/// over budget, or any GFA stage fails.
pub fn fuse_n_with_candidate_pairs(
    topo: &mut Topology,
    sources: &[SolidId],
    candidate_pairs: &[(usize, usize)],
    context: &OperationContext,
) -> Result<SolidId, AlgoError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        fuse_n_with_context_impl(topo, sources, Some(candidate_pairs), context)
    })
}

fn fuse_n_with_context_impl(
    topo: &mut Topology,
    sources: &[SolidId],
    candidate_pairs: Option<&[(usize, usize)]>,
    context: &OperationContext,
) -> Result<SolidId, AlgoError> {
    // A caller-built candidate list is checked before the single-source fast
    // path, which never reaches the pave filler's own check.
    if let Some(pairs) = candidate_pairs {
        pave_filler::validate_candidate_pairs(pairs, sources.len())?;
    }
    // Same up-front refusal as `boolean_with_tolerance`; see that function.
    for &sid in sources {
        reject_unsupported_curves(topo, sid)?;
    }
    match sources {
        [] => Err(AlgoError::AssemblyFailed(
            "fuse_n needs at least one source solid".into(),
        )),
        [only] => {
            // A copy so the caller owns a distinct result, mirroring the
            // store round-trip the multi-source path performs.
            let store = GfaShapeStoreN::new(topo, &[*only])?;
            store.export_solid(topo, store.sources[0])
        }
        _ => {
            let tol = context.tolerance;
            let mut store = GfaShapeStoreN::new(topo, sources)?;

            let mut arena = GfaArena::new();
            pave_filler::run_pave_filler_n_with_pairs(
                &mut store.topo,
                &store.sources,
                candidate_pairs,
                context,
                &mut arena,
            )?;

            let (store_topo, store_result) = crate::builder::build_fuse_n(
                std::mem::take(&mut store.topo),
                arena,
                &store.sources,
                &store.face_source,
                candidate_pairs,
                tol,
                context,
            )?;
            store.topo = store_topo;

            store.export_solid(topo, store_result)
        }
    }
}

/// Run a GFA boolean, also returning each result face's provenance.
///
/// Provenance is `(result face index, Some(input face index) | None)` in the
/// **caller's** topology — the basis for faithful shape-evolution tracking.
/// Indices are `FaceId::index()` values (matching the convention the evolution
/// map uses). `None` marks a synthesised face with no input origin. Unlike
/// [`boolean`], there is no identical-operand fast path; callers handle `A == B`.
///
/// # Errors
///
/// Returns [`AlgoError`] if any GFA stage fails.
pub fn boolean_with_face_origins(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
) -> Result<(SolidId, FaceOriginIndices), AlgoError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        boolean_with_face_origins_impl(topo, op, solid_a, solid_b, false)
    })
}

/// [`boolean_with_face_origins`] without the transaction wrapper.
///
/// The export phase appends result entities to the caller's arena before the
/// provenance-desync check runs, so only the wrapped entry point is safe to
/// call on live topology.
fn boolean_with_face_origins_impl(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
    defer_selection: bool,
) -> Result<(SolidId, FaceOriginIndices), AlgoError> {
    // Same up-front refusal as `boolean_with_tolerance`; see that function.
    reject_unsupported_curves(topo, solid_a)?;
    reject_unsupported_curves(topo, solid_b)?;

    let tol = Tolerance::default();
    let mut store = crate::ds::GfaShapeStore::new(topo, solid_a, solid_b)?;

    let mut arena = GfaArena::new();
    pave_filler::run_pave_filler(
        &mut store.topo,
        store.solid_a,
        store.solid_b,
        tol,
        &mut arena,
    )?;

    let mut builder = Builder::with_tolerance(
        std::mem::take(&mut store.topo),
        arena,
        store.solid_a,
        store.solid_b,
        tol,
    );
    builder.defer_cap_selection = defer_selection;
    builder.perform()?;

    let (store_topo, store_result, store_origins, _lineage) =
        builder.build_result_with_origins(op)?;
    store.topo = store_topo;

    let (result, export_map) = store.export_solid_with_face_map(topo, store_result)?;

    // Translate store-space provenance to caller-space face indices. The export
    // map is total over result faces, so a miss is a real provenance desync and
    // is surfaced as an error rather than silently dropped (which would mark a
    // real input as `deleted`). A missing input source is `None` by design — a
    // synthesised face with no input origin.
    let mut origins = Vec::with_capacity(store_origins.len());
    for (store_out, store_src) in store_origins {
        let caller_out = export_map
            .get(&store_out.index())
            .ok_or_else(|| {
                AlgoError::AssemblyFailed(
                    "result face missing from export map (provenance desync)".into(),
                )
            })?
            .index();
        let caller_src =
            store_src.and_then(|s| store.input_face_to_caller.get(&s.index()).copied());
        origins.push((caller_out, caller_src));
    }

    Ok((result, origins))
}

/// Refuse a solid whose edges carry a curve type the GFA pipeline cannot
/// handle, naming the variant.
///
/// The pave filler's EE/EF/FF phases, the face splitter's split searches
/// and the analytic classifier all enumerate `EdgeCurve` explicitly and
/// have no hyperbola or parabola support. Without this gate those sites
/// would take their line/chord fallbacks and produce a result that looks
/// like a solid but has the wrong geometry — the failure mode that is
/// hardest to notice downstream. Refusing here fails closed instead.
fn reject_unsupported_curves(topo: &Topology, solid_id: SolidId) -> Result<(), AlgoError> {
    use remus_topology::edge::EdgeCurve;
    use remus_topology::explorer::solid_faces;

    for fid in solid_faces(topo, solid_id)? {
        let face = topo.face(fid)?;
        for &wid in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let curve = topo.edge(oe.edge())?.curve();
                match curve {
                    EdgeCurve::Line
                    | EdgeCurve::Circle(_)
                    | EdgeCurve::Ellipse(_)
                    | EdgeCurve::NurbsCurve(_) => {}
                    EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                        return Err(AlgoError::UnsupportedCurve {
                            variant: curve.type_tag(),
                        });
                    }
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod context_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use remus_topology::test_utils::make_unit_cube_manifold_at;

    use super::*;

    #[test]
    fn boolean_with_default_context_matches_boolean() {
        // Two overlapping unit cubes, fused twice: once through the legacy
        // entry point, once through the context entry point with the default
        // context. Both results must have identical face counts (the
        // pipelines must be the same code path, not merely similar).
        let mut topo_a = Topology::new();
        let a1 = make_unit_cube_manifold_at(&mut topo_a, 0.0, 0.0, 0.0);
        let a2 = make_unit_cube_manifold_at(&mut topo_a, 0.5, 0.5, 0.5);
        let legacy = boolean(&mut topo_a, BooleanOp::Fuse, a1, a2).unwrap();

        let mut topo_b = Topology::new();
        let b1 = make_unit_cube_manifold_at(&mut topo_b, 0.0, 0.0, 0.0);
        let b2 = make_unit_cube_manifold_at(&mut topo_b, 0.5, 0.5, 0.5);
        let ctx = boolean_with_context(
            &mut topo_b,
            BooleanOp::Fuse,
            b1,
            b2,
            &OperationContext::new(),
        )
        .unwrap();

        let faces_legacy = remus_topology::explorer::solid_faces(&topo_a, legacy)
            .unwrap()
            .len();
        let faces_ctx = remus_topology::explorer::solid_faces(&topo_b, ctx)
            .unwrap()
            .len();
        assert_eq!(faces_legacy, faces_ctx);
    }

    #[test]
    fn boolean_with_context_carries_tolerance() {
        // Cubes separated by 5e-5 are distinct under the 1e-7 default but
        // coincident at the loose context's 1e-4 linear tolerance. This runs
        // GFA directly (no operations-layer disjoint shortcut): the default
        // keeps two closed regions, while the loose run treats the gap as a
        // coincident interface and refuses the resulting open growth shell.
        // That outcome change proves the caller tolerance reached the pave
        // filler and builder rather than being replaced with a default.
        let gap = 5e-5;

        let mut topo_a = Topology::new();
        let a1 = make_unit_cube_manifold_at(&mut topo_a, 0.0, 0.0, 0.0);
        let a2 = make_unit_cube_manifold_at(&mut topo_a, 1.0 + gap, 0.0, 0.0);
        let default = boolean_with_context(
            &mut topo_a,
            BooleanOp::Fuse,
            a1,
            a2,
            &OperationContext::new(),
        )
        .unwrap();

        let mut topo_b = Topology::new();
        let b1 = make_unit_cube_manifold_at(&mut topo_b, 0.0, 0.0, 0.0);
        let b2 = make_unit_cube_manifold_at(&mut topo_b, 1.0 + gap, 0.0, 0.0);
        let loose =
            OperationContext::new().with_tolerance(remus_math::tolerance::Tolerance::loose());
        let context_result = boolean_with_context(&mut topo_b, BooleanOp::Fuse, b1, b2, &loose);

        let default_faces = remus_topology::explorer::solid_faces(&topo_a, default)
            .unwrap()
            .len();
        assert_eq!(
            default_faces, 12,
            "default tolerance keeps both cube boundaries"
        );
        assert!(
            context_result.is_err(),
            "loose tolerance must materially change the sub-tolerance gap classification"
        );
    }
}

/// One result edge's construction-derived history event (Issue 12).
///
/// Claims follow the evolution discipline: `Preserved`/`Modified` bind a
/// result edge to a caller input edge and are made only from construction
/// records (copy maps and pave blocks); `Generated` names the caller faces
/// whose intersection created the edge; `Unresolved` is the honest bucket
/// for edges the builder rebuilt without construction records — never
/// guessed from geometry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum EdgeEvent {
    /// The result edge IS a caller input edge, carried through unchanged
    /// (caller edge index).
    Preserved(usize),
    /// The result edge is a piece of a caller input edge, split by the pave
    /// filler (caller edge index of the parent).
    Modified(usize),
    /// The result edge was generated by a face–face intersection; the
    /// caller face indices of the generating pair (an entry is `None` when
    /// that face was itself synthesised in the store).
    Generated {
        /// Caller face index of the first generating face, when it maps.
        face_a: Option<usize>,
        /// Caller face index of the second generating face, when it maps.
        face_b: Option<usize>,
    },
    /// No construction record reaches this edge (builder rebuild paths are
    /// not yet recorded).
    Unresolved,
}

/// One result vertex's construction-derived history event (Issue 12).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VertexEvent {
    /// The result vertex IS a caller input vertex (caller vertex index).
    Preserved(usize),
    /// The vertex did not exist in either input: the pipeline created it.
    /// (Existence is construction-derived from the copy maps; the specific
    /// generating interference is not yet recorded.)
    Created,
}

/// Construction-derived vertex/edge/face history of one GFA boolean, in
/// caller-space indices.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EntityEvolution {
    /// Result-face provenance, as in [`boolean_with_face_origins`].
    pub faces: FaceOriginIndices,
    /// Result edge index → its event. Total over the result's edges.
    pub edges: Vec<(usize, EdgeEvent)>,
    /// Result vertex index → its event. Total over the result's vertices.
    pub vertices: Vec<(usize, VertexEvent)>,
}

/// One disconnected boolean result region and its construction-derived
/// entity evolution.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BooleanRegion {
    /// The independently valid result solid.
    pub solid: SolidId,
    /// Provenance total over this region's faces, edges, and vertices.
    pub evolution: EntityEvolution,
}

/// Store-local construction records that must be captured before the builder
/// consumes the pave-filler arena.
struct EntityLineage {
    split_parent: DetHashMap<usize, usize>,
    pave_block_original: DetHashMap<usize, usize>,
    section_origins: std::collections::BTreeMap<usize, (usize, usize)>,
}

impl EntityLineage {
    fn capture(arena: &GfaArena) -> Self {
        let mut split_parent = DetHashMap::default();
        let mut pave_block_original = DetHashMap::default();
        for (pave_block_id, pave_block) in arena.pave_blocks.iter() {
            pave_block_original.insert(pave_block_id.index(), pave_block.original_edge.index());
            if let Some(split) = pave_block.split_edge {
                split_parent.insert(split.index(), pave_block.original_edge.index());
            }
        }
        for (_, common_block) in arena.common_blocks.iter() {
            if let (Some(split), Some(&first_pave_block)) =
                (common_block.split_edge, common_block.pave_blocks.first())
                && let Some(pave_block) = arena.pave_blocks.get(first_pave_block)
            {
                split_parent.insert(split.index(), pave_block.original_edge.index());
            }
        }
        Self {
            split_parent,
            pave_block_original,
            section_origins: arena.section_edge_origins.clone(),
        }
    }
}

/// Result edges whose two faces descend from an intersected face pair.
///
/// The face splitter builds a curved section (a cylinder meeting a plane, two
/// cylinders meeting) from the whole intersection curve rather than from its
/// pave blocks, so the edges it materialises carry no construction tag and
/// the chase in [`export_entity_evolution`] cannot reach the section record.
/// Straight sections go through their pave blocks and never needed this.
///
/// The record still exists one level up. A result edge bounds exactly two
/// result faces; the builder recorded each face's input source; and the FF
/// phase recorded every input face pair it intersected. When the two sources
/// are such a pair, the edge lies on both and is that pair's section. Both
/// facts are construction records, not geometry, so this binds nothing by
/// guessing. An edge with one face (a seam), a face with no recorded source,
/// or a pair the FF phase never intersected stays unresolved.
///
/// Returned as store edge index → the pair in the order the FF phase recorded
/// it.
fn section_pairs_by_incidence(
    incident_sources: &std::collections::BTreeMap<usize, (usize, usize)>,
    lineage: &EntityLineage,
) -> std::collections::BTreeMap<usize, (usize, usize)> {
    // Built by insertion, not `collect`: `BTreeMap::from_iter` sorts first,
    // and that sort compiled a copy of the standard sort for each element
    // type. A repeated key keeps its last value either way.
    let mut intersected: std::collections::BTreeMap<(usize, usize), (usize, usize)> =
        std::collections::BTreeMap::new();
    for &(a, b) in lineage.section_origins.values() {
        intersected.insert((a.min(b), a.max(b)), (a, b));
    }
    let mut pairs = std::collections::BTreeMap::new();
    for (&edge, &(a, b)) in incident_sources {
        if let Some(&pair) = intersected.get(&(a.min(b), a.max(b))) {
            pairs.insert(edge, pair);
        }
    }
    pairs
}

/// The input source faces of the two result faces each result edge bounds.
///
/// Store edge index → `(source of one face, source of the other)`, for every
/// edge of `store_result` used by exactly two result faces that both have a
/// recorded source. An edge with one face (a seam), more than two, or a face
/// with no source is absent.
fn incident_source_faces(
    store_topo: &Topology,
    store_result: SolidId,
    store_origins: &crate::builder::FaceProvenance,
) -> Result<std::collections::BTreeMap<usize, (usize, usize)>, AlgoError> {
    let source: DetHashMap<usize, usize> = store_origins
        .iter()
        .filter_map(|(out, src)| src.map(|src| (out.index(), src.index())))
        .collect();

    let mut incident: std::collections::BTreeMap<usize, Vec<usize>> =
        std::collections::BTreeMap::new();
    for face_id in remus_topology::explorer::solid_faces(store_topo, store_result)? {
        let face = store_topo.face(face_id)?;
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            for oriented in store_topo.wire(wire_id)?.edges() {
                let faces = incident.entry(oriented.edge().index()).or_default();
                if !faces.contains(&face_id.index()) {
                    faces.push(face_id.index());
                }
            }
        }
    }

    let mut sources = std::collections::BTreeMap::new();
    for (edge, faces) in incident {
        let [first, second] = faces.as_slice() else {
            continue;
        };
        if let (Some(&a), Some(&b)) = (source.get(first), source.get(second)) {
            sources.insert(edge, (a, b));
        }
    }
    Ok(sources)
}

/// Result edges whose two faces descend from two input faces that share
/// exactly one input edge.
///
/// The N-way face splitter rebuilds a boundary edge that two other sources
/// cut (three pieces of one input edge) without a pave-block or source-edge
/// tag, so the chase in [`export_entity_evolution`] stops at the rebuilt
/// piece. The parent is still determined by records alone: the piece bounds
/// one result face from input face `a` and one from input face `b`, so it
/// lies on both, and two faces of a valid solid meet only along the edges
/// they share. When `a` and `b` share exactly one input edge, the piece is a
/// piece of that edge.
///
/// Uniqueness is the whole argument, so it is required: two faces sharing no
/// edge, or more than one (a slot's walls, a face and the rim of its own
/// hole), bind nothing and the edge stays unresolved.
///
/// Returned as store result edge index → store input edge index.
fn boundary_parents_by_incidence(
    store_topo: &Topology,
    incident_sources: &std::collections::BTreeMap<usize, (usize, usize)>,
) -> Result<std::collections::BTreeMap<usize, usize>, AlgoError> {
    let mut face_edges: std::collections::BTreeMap<usize, std::collections::BTreeSet<usize>> =
        std::collections::BTreeMap::new();
    let mut edges_of = |face: usize| -> Result<std::collections::BTreeSet<usize>, AlgoError> {
        if let Some(edges) = face_edges.get(&face) {
            return Ok(edges.clone());
        }
        let face_id = store_topo.face_id_from_index(face).ok_or_else(|| {
            AlgoError::AssemblyFailed(format!("source face {face} is not in the store"))
        })?;
        let stored = store_topo.face(face_id)?;
        let mut edges = std::collections::BTreeSet::new();
        for wire_id in
            std::iter::once(stored.outer_wire()).chain(stored.inner_wires().iter().copied())
        {
            for oriented in store_topo.wire(wire_id)?.edges() {
                edges.insert(oriented.edge().index());
            }
        }
        face_edges.insert(face, edges.clone());
        Ok(edges)
    };

    let mut parents = std::collections::BTreeMap::new();
    for (&edge, &(a, b)) in incident_sources {
        if a == b {
            continue;
        }
        let (edges_a, edges_b) = (edges_of(a)?, edges_of(b)?);
        let mut shared = edges_a.intersection(&edges_b);
        if let (Some(&only), None) = (shared.next(), shared.next()) {
            parents.insert(edge, only);
        }
    }
    Ok(parents)
}

/// Which incidence arguments [`export_entity_evolution`] may use for an edge
/// its construction chase does not reach.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum IncidenceLineage {
    /// Section edges only: the two-operand contract, unchanged.
    Sections,
    /// Section edges, and boundary pieces whose two source faces share
    /// exactly one input edge (the N-way splitter's untagged rebuilds).
    SectionsAndBoundaries,
}

/// The construction-derived event of every edge of one store result solid,
/// keyed by store edge index. The events themselves name caller entities.
///
/// Reads the store only, so a caller can refuse a result on its lineage
/// before any of it is exported.
fn resolve_edge_events(
    store: &dyn EvolutionStore,
    store_result: SolidId,
    store_origins: &crate::builder::FaceProvenance,
    builder_lineage: &crate::builder::split_types::EdgeLineageLog,
    lineage: &EntityLineage,
    incidence: IncidenceLineage,
) -> Result<std::collections::BTreeMap<usize, EdgeEvent>, AlgoError> {
    let store_topo = store.store_topo();
    let incident_sources = incident_source_faces(store_topo, store_result, store_origins)?;
    let section_by_incidence = section_pairs_by_incidence(&incident_sources, lineage);
    let boundary_by_incidence = match incidence {
        IncidenceLineage::Sections => std::collections::BTreeMap::new(),
        IncidenceLineage::SectionsAndBoundaries => {
            boundary_parents_by_incidence(store_topo, &incident_sources)?
        }
    };

    let resolve_edge = |store_index: usize| -> EdgeEvent {
        let mut current = store_index;
        let mut transformed = false;
        for _ in 0..64 {
            if let Some(caller) = store.caller_edge(current) {
                return if transformed {
                    EdgeEvent::Modified(caller)
                } else {
                    EdgeEvent::Preserved(caller)
                };
            }
            if let Some(&(face_a, face_b)) = lineage.section_origins.get(&current) {
                return EdgeEvent::Generated {
                    face_a: store.caller_face(face_a),
                    face_b: store.caller_face(face_b),
                };
            }
            if let Some(&old) = builder_lineage.rewrites.get(&current) {
                current = old;
                transformed = true;
                continue;
            }
            if let Some(&pave_block) = builder_lineage.to_pave_block.get(&current) {
                if let Some(&original) = lineage.pave_block_original.get(&pave_block) {
                    current = original;
                    transformed = true;
                    continue;
                }
                break;
            }
            if let Some(&parent) = lineage.split_parent.get(&current) {
                current = parent;
                transformed = true;
                continue;
            }
            break;
        }
        match section_by_incidence.get(&store_index) {
            Some(&(face_a, face_b)) => EdgeEvent::Generated {
                face_a: store.caller_face(face_a),
                face_b: store.caller_face(face_b),
            },
            None => boundary_by_incidence
                .get(&store_index)
                .and_then(|&parent| store.caller_edge(parent))
                .map_or(EdgeEvent::Unresolved, EdgeEvent::Modified),
        }
    };

    let mut events = std::collections::BTreeMap::new();
    for face_id in remus_topology::explorer::solid_faces(store_topo, store_result)? {
        let face = store_topo.face(face_id)?;
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            for oriented in store_topo.wire(wire_id)?.edges() {
                let index = oriented.edge().index();
                events.entry(index).or_insert_with(|| resolve_edge(index));
            }
        }
    }
    Ok(events)
}

/// Export one store result solid to the caller's topology with its
/// construction-derived entity evolution.
///
/// `store` is read only through [`EvolutionStore`], so the two-operand and
/// N-way stores share this one chase: input identity comes from the store's
/// copy maps, and every other record (`lineage`, `builder_lineage`) is
/// store-local and operand-count agnostic.
fn export_entity_evolution(
    topo: &mut Topology,
    store: &dyn EvolutionStore,
    store_result: SolidId,
    store_origins: crate::builder::FaceProvenance,
    builder_lineage: &crate::builder::split_types::EdgeLineageLog,
    lineage: &EntityLineage,
    incidence: IncidenceLineage,
) -> Result<(SolidId, EntityEvolution), AlgoError> {
    let edge_events = resolve_edge_events(
        store,
        store_result,
        &store_origins,
        builder_lineage,
        lineage,
        incidence,
    )?;
    export_with_edge_events(topo, store, store_result, store_origins, &edge_events)
}

/// The export half of [`export_entity_evolution`]: copy the solid out and
/// translate face provenance, the resolved edge events and vertex identity
/// into caller indices.
fn export_with_edge_events(
    topo: &mut Topology,
    store: &dyn EvolutionStore,
    store_result: SolidId,
    store_origins: crate::builder::FaceProvenance,
    edge_events: &std::collections::BTreeMap<usize, EdgeEvent>,
) -> Result<(SolidId, EntityEvolution), AlgoError> {
    let (result, export) = {
        let _phase = crate::perf::phase(crate::perf::PhaseKind::StoreExport);
        crate::ds::shape_store::deep_copy_solid_with_maps(store.store_topo(), topo, store_result)?
    };

    let mut faces = Vec::with_capacity(store_origins.len());
    for (store_out, store_src) in store_origins {
        let caller_out = export
            .faces
            .get(&store_out.index())
            .ok_or_else(|| {
                AlgoError::AssemblyFailed(
                    "result face missing from export map (provenance desync)".into(),
                )
            })?
            .index();
        let caller_src = store_src.and_then(|source| store.caller_face(source.index()));
        faces.push((caller_out, caller_src));
    }

    let mut edges: Vec<(usize, EdgeEvent)> = export
        .edges
        .iter()
        .map(|(store_index, caller_edge)| {
            let event = edge_events
                .get(store_index)
                .cloned()
                .unwrap_or(EdgeEvent::Unresolved);
            (caller_edge.index(), event)
        })
        .collect();
    edges.compact_sort_by_key(|(index, _)| *index);

    let mut vertices: Vec<(usize, VertexEvent)> = export
        .vertices
        .iter()
        .map(|(&store_index, caller_vertex)| {
            let event = store
                .caller_vertex(store_index)
                .map_or(VertexEvent::Created, VertexEvent::Preserved);
            (caller_vertex.index(), event)
        })
        .collect();
    vertices.compact_sort_by_key(|(index, _)| *index);

    #[cfg(test)]
    if let Some(error) = export_failpoint::fire(topo, result) {
        return Err(error);
    }

    Ok((
        result,
        EntityEvolution {
            faces,
            edges,
            vertices,
        },
    ))
}

/// Test-only failpoint at the last step of [`export_with_edge_events`]: the
/// result is already copied into the caller's arena when it fires, so a
/// rollback test reaches the latest allocation its transaction must undo.
/// Inert unless a test holds an [`export_failpoint::Armed`] guard on its own
/// thread.
#[cfg(test)]
mod export_failpoint {
    use std::cell::RefCell;

    use remus_topology::Topology;
    use remus_topology::solid::SolidId;

    use crate::error::AlgoError;

    /// One record per firing: the exported solid and the caller arena's live
    /// solid count when the refusal was raised.
    pub(super) type Firing = (SolidId, usize);

    thread_local! {
        static ARMED: RefCell<Option<Vec<Firing>>> = const { RefCell::new(None) };
    }

    /// Arms the failpoint on this thread until dropped.
    pub(super) struct Armed {
        _not_send: std::marker::PhantomData<*const ()>,
    }

    impl Armed {
        pub(super) fn arm() -> Self {
            ARMED.with(|armed| *armed.borrow_mut() = Some(Vec::new()));
            Self {
                _not_send: std::marker::PhantomData,
            }
        }

        pub(super) fn firings(self) -> Vec<Firing> {
            let recorded = ARMED.take().unwrap_or_default();
            drop(self);
            recorded
        }
    }

    impl Drop for Armed {
        fn drop(&mut self) {
            ARMED.with(|armed| *armed.borrow_mut() = None);
        }
    }

    pub(super) fn fire(topo: &Topology, result: SolidId) -> Option<AlgoError> {
        ARMED.with(|armed| {
            let mut armed = armed.borrow_mut();
            let firings = armed.as_mut()?;
            firings.push((result, topo.num_solids()));
            Some(AlgoError::AssemblyFailed(
                "test failpoint: refused after the export".into(),
            ))
        })
    }
}

/// Run a GFA boolean, returning construction-derived vertex, edge, and face
/// history alongside the result (Issue 12).
///
/// Lineage sources, all construction records: the store copy maps
/// (input identity across the isolation copy), the pave filler's pave
/// blocks (`original edge → split edge`), the FF phase's section-edge
/// origin table (`section edge → generating face pair`), and the export
/// maps. Result entities no record reaches are reported
/// [`EdgeEvent::Unresolved`] — never bound by geometric guessing.
///
/// Like [`boolean_with_face_origins`], there is no identical-operand fast
/// path; callers handle `A == B`.
///
/// # Errors
///
/// Returns [`AlgoError`] if any GFA stage fails.
pub fn boolean_with_entity_evolution(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
) -> Result<(SolidId, EntityEvolution), AlgoError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        boolean_with_entity_evolution_impl(topo, op, solid_a, solid_b, false)
    })
}

/// A boolean whose caller checks the selected material after export.
///
/// The oriented rim inventory alone cannot detect a hole in the wrong
/// spherical patch. Keep raw builder checks for callers without this
/// additional check. A refusal rolls back the export and its history.
pub struct CheckedSelection<F> {
    /// Boolean to perform.
    pub op: BooleanOp,
    /// First operand.
    pub a: SolidId,
    /// Second operand.
    pub b: SolidId,
    /// Verify all output regions together against both operands.
    pub check: F,
}

impl<F: FnOnce(&Topology, &[SolidId]) -> Result<(), AlgoError>> CheckedSelection<F> {
    fn run<T>(
        self,
        topo: &mut Topology,
        build: impl FnOnce(&mut Topology, bool) -> Result<(T, Vec<SolidId>), AlgoError>,
    ) -> Result<T, AlgoError> {
        remus_topology::transaction::run_transacted(topo, |topo| {
            let tol = Tolerance::default();
            let defer = crate::builder::sphere_cap::disconnected(topo, self.a, self.b, tol);
            let (value, solids) = build(topo, defer)?;
            if defer {
                crate::builder::sphere_cap::verify_selection(
                    topo, self.a, self.b, &solids, self.op, tol,
                )?;
            }
            (self.check)(topo, &solids)?;
            Ok(value)
        })
    }

    /// As [`boolean_with_face_origins`], with the caller's material check.
    ///
    /// # Errors
    /// Returns an error on GFA, provenance or material check failure.
    pub fn faces(self, topo: &mut Topology) -> Result<(SolidId, FaceOriginIndices), AlgoError> {
        let (op, a, b) = (self.op, self.a, self.b);
        self.run(topo, |topo, defer| {
            let (solid, origins) = boolean_with_face_origins_impl(topo, op, a, b, defer)?;
            Ok(((solid, origins), vec![solid]))
        })
    }

    /// As [`boolean_with_entity_evolution`], with the caller's material check.
    ///
    /// # Errors
    /// Returns an error on GFA, provenance or material check failure.
    pub fn entities(self, topo: &mut Topology) -> Result<(SolidId, EntityEvolution), AlgoError> {
        let (op, a, b) = (self.op, self.a, self.b);
        self.run(topo, |topo, defer| {
            let (solid, evolution) = boolean_with_entity_evolution_impl(topo, op, a, b, defer)?;
            Ok(((solid, evolution), vec![solid]))
        })
    }

    /// As [`boolean_regions_with_entity_evolution`], checking all regions together.
    ///
    /// # Errors
    /// Returns an error on GFA, provenance or material check failure.
    pub fn regions(self, topo: &mut Topology) -> Result<Vec<BooleanRegion>, AlgoError> {
        let (op, a, b) = (self.op, self.a, self.b);
        self.run(topo, |topo, defer| {
            let regions = boolean_regions_with_entity_evolution_impl(topo, op, a, b, defer)?;
            let solids = regions.iter().map(|r| r.solid).collect();
            Ok((regions, solids))
        })
    }
}

/// [`boolean_with_entity_evolution`] without the transaction wrapper.
///
/// The export phase appends result entities to the caller's arena, so only
/// the wrapped entry point is safe to call on live topology.
fn boolean_with_entity_evolution_impl(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
    defer_selection: bool,
) -> Result<(SolidId, EntityEvolution), AlgoError> {
    reject_unsupported_curves(topo, solid_a)?;
    reject_unsupported_curves(topo, solid_b)?;

    let tol = Tolerance::default();
    let mut store = crate::ds::GfaShapeStore::new(topo, solid_a, solid_b)?;

    let mut arena = GfaArena::new();
    pave_filler::run_pave_filler(
        &mut store.topo,
        store.solid_a,
        store.solid_b,
        tol,
        &mut arena,
    )?;

    let lineage = EntityLineage::capture(&arena);

    let mut builder = Builder::with_tolerance(
        std::mem::take(&mut store.topo),
        arena,
        store.solid_a,
        store.solid_b,
        tol,
    );
    builder.defer_cap_selection = defer_selection;
    builder.perform()?;

    // The returned log includes both the perform-phase records and the
    // assembly-rebuild records (weld and collinear splits), so result
    // edges rebuilt during assembly chase back to their parents.
    let (store_topo, store_result, store_origins, builder_lineage) =
        builder.build_result_with_origins(op)?;
    store.topo = store_topo;

    export_entity_evolution(
        topo,
        &store,
        store_result,
        store_origins,
        &builder_lineage,
        &lineage,
        IncidenceLineage::Sections,
    )
}

/// Run a GFA boolean and return each disconnected result region separately.
///
/// This is the cellular counterpart to [`boolean_with_entity_evolution`].
/// The builder never folds disconnected growth shells into one `Solid`, and
/// each returned region carries its own total construction history.
///
/// # Errors
///
/// Returns [`AlgoError`] if any GFA stage, region assembly, or export fails.
pub fn boolean_regions_with_entity_evolution(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
) -> Result<Vec<BooleanRegion>, AlgoError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        boolean_regions_with_entity_evolution_impl(topo, op, solid_a, solid_b, false)
    })
}

/// [`boolean_regions_with_entity_evolution`] without the transaction wrapper.
///
/// Each region export appends result entities to the caller's arena, so only
/// the wrapped entry point is safe to call on live topology.
fn boolean_regions_with_entity_evolution_impl(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
    defer_selection: bool,
) -> Result<Vec<BooleanRegion>, AlgoError> {
    reject_unsupported_curves(topo, solid_a)?;
    reject_unsupported_curves(topo, solid_b)?;

    let tolerance = Tolerance::default();
    let mut store = crate::ds::GfaShapeStore::new(topo, solid_a, solid_b)?;
    let mut arena = GfaArena::new();
    pave_filler::run_pave_filler(
        &mut store.topo,
        store.solid_a,
        store.solid_b,
        tolerance,
        &mut arena,
    )?;
    let lineage = EntityLineage::capture(&arena);
    let mut builder = Builder::with_tolerance(
        std::mem::take(&mut store.topo),
        arena,
        store.solid_a,
        store.solid_b,
        tolerance,
    );
    builder.defer_cap_selection = defer_selection;
    builder.perform()?;
    let (store_topo, store_regions, store_origins, builder_lineage) =
        builder.build_result_regions_with_origins(op)?;
    store.topo = store_topo;

    let origins_by_face: DetHashMap<FaceId, Option<FaceId>> = store_origins.into_iter().collect();
    let mut regions = Vec::with_capacity(store_regions.len());
    for store_region in store_regions {
        let region_origins = remus_topology::explorer::solid_faces(&store.topo, store_region)?
            .into_iter()
            .map(|face| (face, origins_by_face.get(&face).copied().flatten()))
            .collect();
        let (solid, evolution) = export_entity_evolution(
            topo,
            &store,
            store_region,
            region_origins,
            &builder_lineage,
            &lineage,
            IncidenceLineage::Sections,
        )?;
        regions.push(BooleanRegion { solid, evolution });
    }
    Ok(regions)
}

/// An N-way planar fuse kept as separate regions, each with total
/// construction-derived entity evolution. See
/// [`fuse_n_regions_with_entity_evolution`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NaryFuseRegions {
    /// One independently assembled solid per disconnected region of the
    /// union, in the assembler's order, each with provenance total over its
    /// faces, edges and vertices.
    pub regions: Vec<BooleanRegion>,
    /// Per source, in input order: how many of its sub-faces the builder
    /// kept, dropped as strictly inside another source, or dropped by
    /// coincident-face resolution.
    pub sources: Vec<crate::builder::SourceFaceTally>,
}

/// Qualified N-way regions retained in their isolated arrangement store.
///
/// Inspect the face sources and source tallies before [`Self::export`] so a
/// caller combining several arrangements can accept them all before any
/// result allocation reaches its topology. Dropping this value allocates
/// nothing in the caller. Source indices refer to the topology passed to
/// [`prepare_fuse_n_regions_with_entity_evolution`]; export back to that
/// topology while those source entities remain unchanged.
pub struct PreparedNaryFuseRegions {
    store: GfaShapeStoreN,
    regions: Vec<PreparedNaryFuseRegion>,
    face_sources: Vec<Vec<usize>>,
    /// Per-source face tallies, in input order, as in [`NaryFuseRegions`].
    pub sources: Vec<crate::builder::SourceFaceTally>,
}

struct PreparedNaryFuseRegion {
    solid: SolidId,
    origins: crate::builder::FaceProvenance,
    edge_events: std::collections::BTreeMap<usize, EdgeEvent>,
}

impl PreparedNaryFuseRegions {
    /// Caller source face indices, one per result face, grouped in region
    /// order and parallel to each exported region's `evolution.faces`.
    /// Every result face is claimed exactly once, and every source resolves
    /// to an input face. Result edges also have resolved construction records.
    #[must_use]
    pub fn face_sources(&self) -> &[Vec<usize>] {
        &self.face_sources
    }

    /// Export the accepted regions and their lineage to the caller topology.
    ///
    /// # Errors
    ///
    /// Returns a topology or assembly error if copying fails. The transaction
    /// restores live entities on error; qualification and typed refusals have
    /// already completed without allocating caller slots.
    pub fn export(self, topo: &mut Topology) -> Result<NaryFuseRegions, AlgoError> {
        remus_topology::transaction::run_transacted(topo, |topo| {
            let mut regions = Vec::with_capacity(self.regions.len());
            for region in self.regions {
                let (solid, evolution) = export_with_edge_events(
                    topo,
                    &self.store,
                    region.solid,
                    region.origins,
                    &region.edge_events,
                )?;
                regions.push(BooleanRegion { solid, evolution });
            }
            Ok(NaryFuseRegions {
                regions,
                sources: self.sources,
            })
        })
    }
}

/// Fuse **N** planar solids in one arrangement, keeping every disconnected
/// region of the union as its own solid and returning construction-derived
/// face, edge and vertex history in caller indices.
///
/// The lineage-carrying counterpart of [`fuse_n_with_candidate_pairs`]; the
/// two differ in what they refuse. This entry point is fail-closed:
///
/// - every source face must be planar and every source edge a line (the
///   N-way builder resolves coincident faces for planes only);
/// - a sub-face whose interior sample the classifier cannot place, or that
///   lies on another source outside a resolved coincident group, is refused
///   (`ClassificationUnresolved`) — never counted as outside.
///
/// `candidate_pairs` follows [`fuse_n_with_candidate_pairs`]: `None`
/// intersects every pair, `Some` only the listed ones, and the source-pair
/// budget counts the pairs intersected. At least two sources are required.
///
/// A source with no kept face (`SourceFaceTally::kept` zero) had every
/// sub-face decided as inside or coincident with other sources; whether its
/// material is in the result is for the caller to check independently.
///
/// **The gate.** Everything this function can refuse, it refuses before the
/// result reaches `topo`: the regions are assembled in an isolated store, a
/// result edge with no construction record is refused there
/// (`LineageUnresolved`), and then `gate` is handed the store topology, the
/// store copies of the sources (in `sources` order) and the store regions.
/// An error from it is returned as is. Only a result that passes is
/// exported, so a refusal allocates nothing in the caller's arena. A caller
/// with nothing to add passes a gate that returns `Ok(())`.
///
/// # Errors
///
/// Returns [`AlgoError::UnsupportedNaryFuse`] for fewer than two sources,
/// curved geometry, a pair list over the budget, an unresolved
/// classification or an unresolved result edge; whatever `gate` returns;
/// and any other [`AlgoError`] from the pave filler, the splitter or
/// assembly. Every failure leaves the caller's topology as it was.
pub fn fuse_n_regions_with_entity_evolution(
    topo: &mut Topology,
    sources: &[SolidId],
    candidate_pairs: Option<&[(usize, usize)]>,
    context: &OperationContext,
    gate: &mut NaryRegionGate<'_>,
) -> Result<NaryFuseRegions, AlgoError> {
    prepare_fuse_n_regions_with_entity_evolution(topo, sources, candidate_pairs, context, gate)?
        .export(topo)
}

/// A caller's pre-export qualification of an N-way region fuse: given the
/// store topology, the store copies of the sources and the store regions,
/// accept the result or refuse it.
pub type NaryRegionGate<'a> =
    dyn FnMut(&Topology, &[SolidId], &[SolidId]) -> Result<(), AlgoError> + 'a;

/// The first non-planar face or non-line edge of `solid`, as its type tag.
fn first_curved_entity(topo: &Topology, solid: SolidId) -> Result<Option<&'static str>, AlgoError> {
    for face_id in remus_topology::explorer::solid_faces(topo, solid)? {
        let face = topo.face(face_id)?;
        if !face.surface().is_planar() {
            return Ok(Some(face.surface().type_tag()));
        }
        for &wire_id in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            for oriented in topo.wire(wire_id)?.edges() {
                let curve = topo.edge(oriented.edge())?.curve();
                if !matches!(curve, remus_topology::edge::EdgeCurve::Line) {
                    return Ok(Some(curve.type_tag()));
                }
            }
        }
    }
    Ok(None)
}

/// Prepare [`fuse_n_regions_with_entity_evolution`] without exporting.
///
/// The sources, candidate pairs, context and gate follow that entry point's
/// contract. All geometry and lineage qualification runs in the isolated
/// store; the caller topology is read-only. This lets callers accept several
/// groups, including their lineage and dispositions, before exporting any.
///
/// # Errors
///
/// Returns the preparation and gate errors of
/// [`fuse_n_regions_with_entity_evolution`], without changing caller slots.
pub fn prepare_fuse_n_regions_with_entity_evolution(
    topo: &Topology,
    sources: &[SolidId],
    candidate_pairs: Option<&[(usize, usize)]>,
    context: &OperationContext,
    gate: &mut NaryRegionGate<'_>,
) -> Result<PreparedNaryFuseRegions, AlgoError> {
    use crate::error::NaryFuseRefusal;

    if sources.len() < 2 {
        return Err(AlgoError::UnsupportedNaryFuse {
            cause: NaryFuseRefusal::TooFewOperands,
            reason: format!("needs at least two sources, got {}", sources.len()),
        });
    }
    let pair_count = match candidate_pairs {
        Some(pairs) => Some(pairs.len()),
        None => sources
            .len()
            .checked_mul(sources.len() - 1)
            .map(|twice| twice / 2),
    };
    if pair_count.is_none_or(|count| count > MAX_NWAY_SOURCE_PAIRS) {
        return Err(AlgoError::UnsupportedNaryFuse {
            cause: NaryFuseRefusal::PairBudgetExceeded,
            reason: format!(
                "{} sources need more than the {MAX_NWAY_SOURCE_PAIRS} source pairs one \
                 arrangement accepts",
                sources.len()
            ),
        });
    }
    if let Some(pairs) = candidate_pairs {
        pave_filler::validate_candidate_pairs(pairs, sources.len())?;
    }
    for (index, &source) in sources.iter().enumerate() {
        if let Some(tag) = first_curved_entity(topo, source)? {
            return Err(AlgoError::UnsupportedNaryFuse {
                cause: NaryFuseRefusal::CurvedCluster,
                reason: format!("source {index} carries unqualified `{tag}` geometry"),
            });
        }
    }

    let tol = context.tolerance;
    let mut store = GfaShapeStoreN::with_caller_maps(topo, sources)?;
    let mut arena = GfaArena::new();
    pave_filler::run_pave_filler_n_with_pairs(
        &mut store.topo,
        &store.sources,
        candidate_pairs,
        context,
        &mut arena,
    )?;
    let lineage = EntityLineage::capture(&arena);

    let built = crate::builder::build_fuse_n_regions(
        std::mem::take(&mut store.topo),
        arena,
        &store.sources,
        &store.face_source,
        candidate_pairs,
        tol,
        context,
    )?;
    store.topo = built.topo;

    // Qualify in the store, before anything reaches the caller's arena:
    // first the lineage of every region, then the caller's gate.
    let origins_by_face: DetHashMap<FaceId, Option<FaceId>> = built.origins.into_iter().collect();
    let mut pending = Vec::with_capacity(built.regions.len());
    let mut face_sources = Vec::with_capacity(built.regions.len());
    for (position, &store_region) in built.regions.iter().enumerate() {
        let region_origins: crate::builder::FaceProvenance =
            remus_topology::explorer::solid_faces(&store.topo, store_region)?
                .into_iter()
                .map(|face| (face, origins_by_face.get(&face).copied().flatten()))
                .collect();
        // The provenance above walks every result face. Resolve each claim
        // now, in the exact order export uses, before any caller allocation.
        let mut claimed = DetHashSet::default();
        let caller_sources = region_origins
            .iter()
            .map(|&(face, source)| {
                if !claimed.insert(face) {
                    return Err(AlgoError::UnsupportedNaryFuse {
                        cause: NaryFuseRefusal::LineageUnresolved,
                        reason: format!("region {position}: a result face is claimed twice"),
                    });
                }
                source
                    .and_then(|source| store.caller_face(source.index()))
                    .ok_or_else(|| AlgoError::UnsupportedNaryFuse {
                        cause: NaryFuseRefusal::LineageUnresolved,
                        reason: format!(
                            "region {position}: result face {} names no input face",
                            face.index()
                        ),
                    })
            })
            .collect::<Result<Vec<_>, _>>()?;
        let edge_events = resolve_edge_events(
            &store,
            store_region,
            &region_origins,
            &built.lineage,
            &lineage,
            IncidenceLineage::SectionsAndBoundaries,
        )?;
        let unresolved = edge_events
            .values()
            .filter(|event| matches!(event, EdgeEvent::Unresolved))
            .count();
        if unresolved > 0 {
            return Err(AlgoError::UnsupportedNaryFuse {
                cause: NaryFuseRefusal::LineageUnresolved,
                reason: format!(
                    "region {position}: {unresolved} result edge(s) have no construction record"
                ),
            });
        }
        face_sources.push(caller_sources);
        pending.push(PreparedNaryFuseRegion {
            solid: store_region,
            origins: region_origins,
            edge_events,
        });
    }
    gate(&store.topo, &store.sources, &built.regions)?;

    Ok(PreparedNaryFuseRegions {
        store,
        regions: pending,
        face_sources,
        sources: built.tallies,
    })
}

/// Split the target solid's faces wherever they intersect the tool while
/// preserving every target patch and returning total construction lineage.
///
/// The tool participates only in the pave-filler arrangement. Its faces are
/// never selected into the result and no target patch is classified or
/// discarded. The currently qualified subset requires a real transversal
/// split, no same-domain face overlap, and complete edge lineage.
///
/// # Errors
///
/// Returns [`AlgoError::UnsupportedImprint`] when the operands are identical,
/// no target face is divided, a same-domain overlap is present, or any result
/// edge lacks construction lineage. Other GFA errors are propagated.
pub fn imprint_with_entity_evolution(
    topo: &mut Topology,
    target: SolidId,
    tool: SolidId,
) -> Result<(SolidId, EntityEvolution), AlgoError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        if target == tool {
            return Err(AlgoError::UnsupportedImprint {
                reason: "target and tool must be distinct solid handles".into(),
            });
        }
        for (label, solid) in [("target", target), ("tool", tool)] {
            for face_id in remus_topology::explorer::solid_faces(topo, solid)? {
                let surface = topo.face(face_id)?.surface();
                if !surface.is_planar() {
                    return Err(AlgoError::UnsupportedImprint {
                        reason: format!(
                            "{label} face {} has unqualified `{}` surface geometry",
                            face_id.index(),
                            surface.type_tag()
                        ),
                    });
                }
            }
        }
        reject_unsupported_curves(topo, target)?;
        reject_unsupported_curves(topo, tool)?;

        let tolerance = Tolerance::default();
        let mut store = crate::ds::GfaShapeStore::new(topo, target, tool)?;
        let mut arena = GfaArena::new();
        pave_filler::run_pave_filler(
            &mut store.topo,
            store.solid_a,
            store.solid_b,
            tolerance,
            &mut arena,
        )?;
        let lineage = EntityLineage::capture(&arena);

        let mut builder = Builder::with_tolerance(
            std::mem::take(&mut store.topo),
            arena,
            store.solid_a,
            store.solid_b,
            tolerance,
        );
        builder.perform_imprint_arrangement()?;
        let (store_topo, store_result, store_origins, builder_lineage) =
            builder.build_imprint_result_with_origins()?;
        store.topo = store_topo;

        let (result, evolution) = export_entity_evolution(
            topo,
            &store,
            store_result,
            store_origins,
            &builder_lineage,
            &lineage,
            IncidenceLineage::Sections,
        )?;
        if evolution.faces.iter().any(|(_, source)| source.is_none())
            || evolution
                .edges
                .iter()
                .any(|(_, event)| matches!(event, EdgeEvent::Unresolved))
        {
            return Err(AlgoError::UnsupportedImprint {
                reason: "result construction lineage is incomplete".into(),
            });
        }
        Ok((result, evolution))
    })
}

#[cfg(test)]
mod entity_evolution_tests {
    #![allow(clippy::unwrap_used)]

    use remus_topology::test_utils::make_unit_cube_manifold_at;

    use super::*;

    fn count_events(evolution: &EntityEvolution) -> (usize, usize, usize, usize) {
        let mut preserved = 0;
        let mut modified = 0;
        let mut generated = 0;
        let mut unresolved = 0;
        for (_, event) in &evolution.edges {
            match event {
                EdgeEvent::Preserved(_) => preserved += 1,
                EdgeEvent::Modified(_) => modified += 1,
                EdgeEvent::Generated { .. } => generated += 1,
                EdgeEvent::Unresolved => unresolved += 1,
            }
        }
        (preserved, modified, generated, unresolved)
    }

    #[test]
    fn cube_fuse_history_is_total_and_construction_derived() {
        let mut topo = Topology::new();
        let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
        let b = make_unit_cube_manifold_at(&mut topo, 0.5, 0.5, 0.5);
        let (result, evolution) =
            boolean_with_entity_evolution(&mut topo, BooleanOp::Fuse, a, b).unwrap();

        // Totality: exactly the result's edge and vertex sets, each entity
        // once, every entity in some bucket.
        let faces = remus_topology::explorer::solid_faces(&topo, result).unwrap();
        let mut result_edges = std::collections::BTreeSet::new();
        let mut result_vertices = std::collections::BTreeSet::new();
        for &fid in &faces {
            let face = topo.face(fid).unwrap();
            for &wid in std::iter::once(&face.outer_wire()).chain(face.inner_wires().iter()) {
                for oe in topo.wire(wid).unwrap().edges() {
                    result_edges.insert(oe.edge().index());
                    let edge = topo.edge(oe.edge()).unwrap();
                    result_vertices.insert(edge.start().index());
                    result_vertices.insert(edge.end().index());
                }
            }
        }
        let mapped_edges: std::collections::BTreeSet<usize> =
            evolution.edges.iter().map(|(idx, _)| *idx).collect();
        let mapped_vertices: std::collections::BTreeSet<usize> =
            evolution.vertices.iter().map(|(idx, _)| *idx).collect();
        assert_eq!(mapped_edges, result_edges, "edge history must be total");
        assert_eq!(
            mapped_vertices, result_vertices,
            "vertex history must be total"
        );
        assert_eq!(evolution.edges.len(), mapped_edges.len(), "no duplicates");

        // The fuse of two offset cubes preserves far edges, splits crossing
        // edges, and generates section edges from crossing face pairs.
        let (preserved, modified, generated, unresolved) = count_events(&evolution);
        assert!(preserved > 0, "far cube edges must be preserved");
        assert!(modified > 0, "crossing cube edges must be split");
        assert!(
            generated > 0,
            "the intersection must generate section edges"
        );
        // Every Generated edge must name at least one caller face.
        for (_, event) in &evolution.edges {
            if let EdgeEvent::Generated { face_a, face_b } = event {
                assert!(
                    face_a.is_some() || face_b.is_some(),
                    "a section edge must name a generating input face"
                );
            }
        }
        // Every assembly-rebuild path records lineage (perform-phase wire
        // images, vertex-merge rebuilds, welds, collinear splits), so a cube
        // fuse's edge history is total construction fact: any regression
        // that reintroduces an unrecorded rebuild fails here.
        assert_eq!(
            unresolved, 0,
            "every result edge must chase to a construction record \
             (preserved={preserved} modified={modified} generated={generated})"
        );

        // Vertices: both preserved corners and created intersections exist.
        let created = evolution
            .vertices
            .iter()
            .filter(|(_, e)| matches!(e, VertexEvent::Created))
            .count();
        let kept = evolution.vertices.len() - created;
        assert!(kept > 0 && created > 0);

        // Determinism: an identical run reports identical history.
        let mut topo2 = Topology::new();
        let a2 = make_unit_cube_manifold_at(&mut topo2, 0.0, 0.0, 0.0);
        let b2 = make_unit_cube_manifold_at(&mut topo2, 0.5, 0.5, 0.5);
        let (_, evolution2) =
            boolean_with_entity_evolution(&mut topo2, BooleanOp::Fuse, a2, b2).unwrap();
        assert_eq!(evolution.edges, evolution2.edges);
        assert_eq!(evolution.vertices, evolution2.vertices);
    }

    /// A refused evolution boolean must leave the caller's topology exactly
    /// as it was: the export phase appends result entities before the
    /// provenance-desync check runs, so without the transaction wrapper a
    /// late failure would leave a partial solid copy behind (B-2).
    #[test]
    fn refused_evolution_boolean_leaves_topology_unchanged() {
        use remus_topology::explorer::solid_entity_counts;
        let mut topo = Topology::new();
        let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
        let before = solid_entity_counts(&topo, a).unwrap();

        // A successful call allocates exactly the result; a refused one must
        // allocate nothing. Drive a pre-export refusal with a deleted
        // handle: the lookup error fires before any allocation, and the
        // transaction must leave the arena exactly as the refusal found it.
        let scratch = make_unit_cube_manifold_at(&mut topo, 9.0, 0.0, 0.0);
        topo.delete_solid(scratch).unwrap();
        let after_delete = (
            topo.num_faces(),
            topo.num_edges(),
            topo.num_vertices(),
            topo.num_solids(),
        );
        assert!(boolean_with_entity_evolution(&mut topo, BooleanOp::Fuse, a, scratch).is_err());
        assert_eq!(
            solid_entity_counts(&topo, a).unwrap(),
            before,
            "evolution boolean must not mutate its operand on refusal"
        );
        assert_eq!(
            (
                topo.num_faces(),
                topo.num_edges(),
                topo.num_vertices(),
                topo.num_solids()
            ),
            after_delete,
            "refused evolution boolean must not allocate"
        );
    }

    use remus_topology::topology::live_state;

    /// A refusal raised after the export has copied the result into the
    /// caller's arena (the latest mutation the boolean makes) must roll back
    /// everything: every live entity, the journal, the undo scopes, and the
    /// handles the attempt allocated, while every handle issued before it
    /// keeps resolving. The deleted-operand test above stops before any
    /// allocation, so it cannot see a leak from this phase.
    #[test]
    fn evolution_boolean_refused_after_export_rolls_back_the_arena() {
        use remus_topology::journal::EntityKey;

        let mut topo = Topology::new();
        let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
        let b = make_unit_cube_manifold_at(&mut topo, 0.5, 0.5, 0.5);
        // A non-empty journal, so a refusal that appended to it or dropped
        // an entry would show.
        let faces_a: Vec<FaceId> = remus_topology::explorer::solid_faces(&topo, a).unwrap();
        let pending = topo.journal_begin("seed");
        topo.journal_record_barrier(
            pending,
            faces_a.iter().map(|f| EntityKey::face(f.index())).collect(),
        );
        assert!(!topo.journal().is_empty());

        let state_before = live_state(&topo);
        let journal_before = topo.journal().snapshot();
        let solids_before = topo.num_solids();
        assert_eq!(topo.undo_record_count(), 0, "no scope open before the call");

        let firings = {
            let armed = export_failpoint::Armed::arm();
            let err = boolean_with_entity_evolution(&mut topo, BooleanOp::Fuse, a, b).unwrap_err();
            assert!(
                matches!(&err, AlgoError::AssemblyFailed(reason) if reason.contains("test failpoint")),
                "expected the failpoint's refusal, got {err:?}"
            );
            armed.firings()
        };

        // The refusal really came after allocation: the exported result
        // was live in the caller's arena when it was raised.
        assert_eq!(firings.len(), 1, "the export runs once: {firings:?}");
        let (exported, live_solids_at_failure) = firings[0];
        assert!(
            live_solids_at_failure > solids_before,
            "the failpoint must fire after the export allocated the result \
             ({live_solids_at_failure} live solids, {solids_before} before)"
        );

        assert_eq!(
            live_state(&topo),
            state_before,
            "a refusal after the export must leave every live entity as it was"
        );
        assert_eq!(
            topo.journal().snapshot(),
            journal_before,
            "a refusal after the export must not touch the journal"
        );
        assert_eq!(topo.num_solids(), solids_before);
        assert_eq!(
            topo.undo_record_count(),
            0,
            "the boolean's transaction scope must be closed"
        );
        // Handles: the attempt's result is stale for good; the operands and
        // their faces still resolve.
        assert!(
            topo.solid(exported).is_err(),
            "the rolled-back result handle must not resolve"
        );
        assert!(topo.solid(a).is_ok() && topo.solid(b).is_ok());
        for face in &faces_a {
            assert!(topo.face(*face).is_ok());
        }

        // The arena is still usable, and the failpoint is disarmed: the same
        // boolean now succeeds, on slots past the rolled-back ones.
        let (result, _) = boolean_with_entity_evolution(&mut topo, BooleanOp::Fuse, a, b).unwrap();
        assert_ne!(
            result, exported,
            "a later result never aliases a rolled-back handle"
        );
        assert!(result.index() > exported.index());
    }

    /// The same late refusal inside a caller's open transaction leaves that
    /// outer scope open and intact: restoring it afterwards lands on the
    /// state before both.
    #[test]
    fn evolution_boolean_refused_after_export_keeps_an_outer_scope_open() {
        use remus_topology::transaction::RollbackSnapshot;

        let mut topo = Topology::new();
        let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
        let b = make_unit_cube_manifold_at(&mut topo, 0.5, 0.5, 0.5);
        let state_before = live_state(&topo);

        let outer = RollbackSnapshot::capture(&mut topo);
        let inside = make_unit_cube_manifold_at(&mut topo, 5.0, 0.0, 0.0);
        let state_inside = live_state(&topo);
        {
            let armed = export_failpoint::Armed::arm();
            assert!(boolean_with_entity_evolution(&mut topo, BooleanOp::Fuse, a, b).is_err());
            assert_eq!(armed.firings().len(), 1);
        }
        assert!(
            outer.is_open_in(&topo),
            "the refused boolean must not close the caller's scope"
        );
        assert_eq!(live_state(&topo), state_inside);
        assert!(topo.solid(inside).is_ok());

        outer.restore(&mut topo);
        assert_eq!(live_state(&topo), state_before);
        assert!(topo.solid(inside).is_err());
        assert_eq!(topo.undo_record_count(), 0);
    }
}

#[cfg(test)]
#[path = "gfa/nary_oracle_tests.rs"]
mod nary_oracle_tests;

#[cfg(test)]
mod drop_scope_tests {
    use super::*;

    #[test]
    fn a_lost_plane_spline_and_discarded_fragment_must_share_a_partition() {
        let outer = SectionDropScope::enter();
        note_omitted_plane_spline();
        {
            let inner = SectionDropScope::enter();
            note_discarded_fragment();
            assert_eq!(inner.unrescued_partitions(), 0);
            note_omitted_plane_spline();
            begin_partition();
            note_discarded_fragment();
            assert_eq!(inner.unrescued_partitions(), 0);
            note_omitted_plane_spline();
            note_discarded_fragment();
            note_discarded_fragment();
            assert_eq!(inner.unrescued_partitions(), 1);
        }
        assert_eq!(outer.unrescued_partitions(), 1);
        note_discarded_fragment();
        assert_eq!(outer.unrescued_partitions(), 2);
        {
            let _inner = SectionDropScope::enter();
            note_omitted_plane_spline();
        }
        note_discarded_fragment();
        assert_eq!(outer.unrescued_partitions(), 2);
    }

    #[test]
    fn chart_diagnostics_count_in_every_open_scope_separately_from_drops() {
        let outer = SectionDropScope::enter();
        note_uncertified_chart();
        {
            let inner = SectionDropScope::enter();
            note_uncertified_chart();
            note_uncertified_rescue();
            note_unrescued_partition();
            assert_eq!(inner.uncertified_charts(), 1);
            assert_eq!(inner.uncertified_rescues(), 1);
            assert_eq!(inner.unrescued_partitions(), 1);
            assert_eq!(inner.dropped(), 0);
        }
        assert_eq!(outer.uncertified_charts(), 2);
        assert_eq!(outer.uncertified_rescues(), 1);
        assert_eq!(outer.unrescued_partitions(), 1);
        assert_eq!(outer.dropped(), 0);
        note_dropped_open_section_chain();
        assert_eq!(outer.dropped(), 1);
        assert_eq!(outer.uncertified_charts(), 2);
    }

    /// Crossings are recorded in every open scope, in order, apart from the
    /// other counts. A full scope keeps what it has without taking part of
    /// a section's set, and says a crossing went unprobed; so does a
    /// section that brings no points.
    #[test]
    fn crossing_probes_record_in_every_open_scope_up_to_the_cap() {
        let crossing = |x: f64| CrossingProbes {
            crossing: Point3::new(x, 0.0, 0.0),
            across: Vec3::new(0.5, 0.0, 0.0),
            off: Vec3::new(0.0, 0.0, 0.5),
            least_reach: 1.25e-7,
            band: 1e-7,
        };
        let outer = SectionDropScope::enter();
        note_certified_crossing(&[crossing(1.0), crossing(2.0)]);
        {
            let inner = SectionDropScope::enter();
            note_certified_crossing(&[crossing(3.0)]);
            assert_eq!(inner.crossing_probes(), vec![crossing(3.0)]);
            assert_eq!(inner.certified_crossings(), 1);
            assert_eq!(inner.thin_cap_lenses(), 0);
        }
        assert_eq!(
            outer.crossing_probes(),
            vec![crossing(1.0), crossing(2.0), crossing(3.0)]
        );
        assert_eq!(outer.certified_crossings(), 2);
        assert!(!outer.certified_crossing_unprobed());
        assert_eq!(outer.thin_cap_lenses(), 0);
        assert_eq!(outer.dropped(), 0);

        let full = SectionDropScope::enter();
        let two = [crossing(0.0); 2];
        for _ in 0..MAX_SCOPE_CROSSINGS / 2 - 1 {
            note_certified_crossing(&two);
        }
        // Room for one more set of two, not for a set of three.
        note_certified_crossing(&[crossing(9.0); 3]);
        assert_eq!(full.crossing_probes().len(), MAX_SCOPE_CROSSINGS - 2);
        assert!(full.certified_crossing_unprobed());
        note_certified_crossing(&two);
        assert_eq!(full.crossing_probes().len(), MAX_SCOPE_CROSSINGS);
        note_certified_crossing(&two);
        assert_eq!(full.crossing_probes().len(), MAX_SCOPE_CROSSINGS);
        assert_eq!(
            full.certified_crossings(),
            (MAX_SCOPE_CROSSINGS / 2 + 2) as u64
        );
        // The scope opened first saw all of it and overflowed too.
        assert!(outer.certified_crossing_unprobed());
        drop(full);

        let fresh = SectionDropScope::enter();
        assert!(fresh.crossing_probes().is_empty());
        assert_eq!(fresh.certified_crossings(), 0);
        assert!(!fresh.certified_crossing_unprobed());
        // A certified crossing whose points could not be placed.
        note_certified_crossing(&[]);
        assert!(fresh.crossing_probes().is_empty());
        assert_eq!(fresh.certified_crossings(), 1);
        assert!(fresh.certified_crossing_unprobed());
    }

    /// The ladder of one crossing, by hand: level `k` steps `2⁻ᵏ` of the
    /// first step either way along each direction while that is no shorter
    /// than the least reach, and the last level steps the least reach
    /// itself.
    #[test]
    fn a_crossings_ladder_halves_its_steps_down_to_the_least_reach() {
        let crossing = CrossingProbes {
            crossing: Point3::new(4.0, 0.0, 10.0),
            across: Vec3::new(-0.5, 0.0, 0.0),
            off: Vec3::new(0.0, 0.0, 0.5),
            least_reach: 0.1,
            band: 0.05,
        };
        let points = |level: u32| crossing.level(level).map(|probes| probes.map(|p| p.point));
        assert_eq!(
            points(0),
            Some([
                Point3::new(3.5, 0.0, 10.5),
                Point3::new(3.5, 0.0, 9.5),
                Point3::new(4.5, 0.0, 10.5),
                Point3::new(4.5, 0.0, 9.5),
            ])
        );
        assert_eq!(
            points(2),
            Some([
                Point3::new(3.875, 0.0, 10.125),
                Point3::new(3.875, 0.0, 9.875),
                Point3::new(4.125, 0.0, 10.125),
                Point3::new(4.125, 0.0, 9.875),
            ])
        );
        for (level, reach) in [(0, 0.5_f64), (1, 0.25), (2, 0.125)] {
            let reaches = crossing
                .level(level)
                .map(|probes| probes.map(|p| p.reach.to_bits()));
            assert_eq!(reaches, Some([reach.to_bits(); 4]), "level {level}");
        }
        // 0.0625 is under the least reach, which is stepped instead, last.
        assert_eq!(
            points(3),
            Some([
                Point3::new(3.9, 0.0, 10.1),
                Point3::new(3.9, 0.0, 9.9),
                Point3::new(4.1, 0.0, 10.1),
                Point3::new(4.1, 0.0, 9.9),
            ])
        );
        let last = crossing
            .level(3)
            .map(|probes| probes.map(|p| p.reach.to_bits()));
        assert_eq!(last, Some([0.1_f64.to_bits(); 4]));
        assert_eq!(crossing.level(4), None);
        assert_eq!(crossing.level(5), None);
        // Each point's band is a quarter of its step, and never under the
        // crossing's.
        for (level, band) in [(0, 0.125_f64), (1, 0.0625), (2, 0.05), (3, 0.05)] {
            let bands = crossing
                .level(level)
                .map(|probes| probes.map(|p| p.band.to_bits()));
            assert_eq!(bands, Some([band.to_bits(); 4]), "level {level}");
        }

        // A halved step that is the least reach is the last: nothing is
        // read twice.
        let exact = CrossingProbes {
            least_reach: 0.125,
            ..crossing
        };
        assert!(exact.level(2).is_some());
        assert_eq!(exact.level(3), None);

        // A first step already at or under the least reach is still read
        // once, and only once.
        for least_reach in [0.5, 1.0] {
            let short = CrossingProbes {
                least_reach,
                ..crossing
            };
            assert!(short.level(0).is_some(), "{least_reach}");
            assert_eq!(short.level(1), None, "{least_reach}");
        }

        // No level for steps that are not finite or have no length, and
        // none past the level cap however small the least reach.
        for (across, off) in [
            (Vec3::new(f64::NAN, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.5)),
            (Vec3::new(0.5, 0.0, 0.0), Vec3::new(0.0, 0.0, f64::INFINITY)),
            (Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.5)),
        ] {
            let broken = CrossingProbes {
                across,
                off,
                ..crossing
            };
            assert_eq!(broken.level(0), None, "{across:?} {off:?}");
        }
        let endless = CrossingProbes {
            least_reach: 0.0,
            ..crossing
        };
        assert!(endless.level(CrossingProbes::MAX_LEVELS - 1).is_some());
        assert_eq!(endless.level(CrossingProbes::MAX_LEVELS), None);

        // The re-check of #2288: a first step the cap's halvings do not
        // bring down to the least reach (5e12 over 2⁶³ is 5.4e-7) still ends
        // on it, at the last level the cap allows.
        let far = CrossingProbes {
            across: Vec3::new(5e12, 0.0, 0.0),
            off: Vec3::new(0.0, 0.0, 5e12),
            least_reach: 4e-7,
            ..crossing
        };
        let before = far
            .level(CrossingProbes::MAX_LEVELS - 2)
            .map(|p| p[0].reach);
        assert!(before.is_some_and(|reach| reach > 1e-6), "{before:?}");
        let last = far
            .level(CrossingProbes::MAX_LEVELS - 1)
            .map(|p| p[0].reach);
        assert!(
            last.is_some_and(|reach| (reach - 4e-7).abs() < 1e-20),
            "{last:?}"
        );
        assert_eq!(far.level(CrossingProbes::MAX_LEVELS), None);

        // The second re-check: the same rung where the least reach over the
        // first step underflows (1e-200 over 1e150), though the step itself
        // is representable.
        let huge = CrossingProbes {
            crossing: Point3::new(0.0, 0.0, 0.0),
            across: Vec3::new(1e150, 0.0, 0.0),
            off: Vec3::new(0.0, 0.0, 1e150),
            least_reach: 1e-200,
            band: 0.0,
        };
        let last = huge
            .level(CrossingProbes::MAX_LEVELS - 1)
            .map(|p| (p[0].reach, p[0].point.x(), p[0].point.z()));
        assert_eq!(last, Some((1e-200, 1e-200, 1e-200)));
    }
}
