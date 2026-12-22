//! Per-face rolling-ball recognition with whole-face certificates (imported
//! feature editing, layer 3).
//!
//! [`recognize_blend_face`] reads one NURBS face as a constant-radius
//! rolling-ball blend between two analytic supports, or refuses it with a
//! typed reason. Read-only: nothing is written to the topology, and a
//! reading authorizes nothing. It is analysis for a later step to check
//! against its own conditions.
//!
//! # What is certified
//!
//! The form is the canal surface of radius `R` about the ball's centre curve
//! `C = {x : s₁(x) = R, s₂(x) = R}`, where `sᵢ` is the signed distance from
//! support `i`, positive on the ball's side. At a centre `c ∈ C` the ball
//! touches support `i` at `qᵢ = c − R gᵢ(c)` (`gᵢ` the unit gradient), and
//! the blend's arc `A(c)` runs from `q₁` to `q₂` the short way round `c`, in
//! the plane square to `C`. Over the face's whole surface domain a reading
//! proves:
//!
//! - **Form** (`deviation_bound`): every point lies within it of the full
//!   characteristic circle `K(c)` (the ball's section) at some centre `c`.
//! - **Arc membership** (`arc_bound`): every point lies within it of the
//!   blend's arc `A(c)` at some centre `c`, not merely of the full circle.
//!   A face on the far arc reads the circle's size here and is refused; one
//!   running on past a contact reads how far, and is refused past
//!   `t₂ + R sin 0.03` (the tangency allowance along the circle: imported
//!   bands run past their contacts by up to about 0.01 rad of section
//!   angle at R10).
//! - **Rails** (`rails`): every point of the domain side next to each
//!   support lies within `offset` of that support's carrier and within
//!   `reach` of the ball's contact rail `qᵢ(c)` there, and the face's normal
//!   lies within `angle` of the support's along the whole side. A side that
//!   stops short of its contact (imported bands do, by up to about 0.014 rad
//!   of section angle at R10) shows in `reach`; an offset past `t₂` or an
//!   angle past 0.03 rad is refused.
//! - **Convexity** (`convex`): the ball's centre lies on one side of the
//!   face everywhere (`(P − c)·N` keeps the sign the rails give it); a face
//!   that folds is refused.
//!
//! Two exceptions are stated, not hidden: a run-out tip (a piece at an end
//! of the spine's domain no wider than `t₁`, where the section collapses and
//! the face has no normal) and a piece whose rows stand still along the
//! spine (its image one section, held by its neighbours' edges) are left out
//! of the rail and side certificates; the arc bound covers them. A rail
//! piece whose rows move along the spine by less than the linear tolerance
//! keeps its offset and reach but not its angle: the parametric normal
//! vanishes there and the face's turn is held by its neighbours.
//!
//! Not certified: that the face covers the canal surface between the
//! contacts (the bound is one-way), that the supports' trimmed faces meet
//! the face beyond their carriers, or anything about the face's trim: the
//! certificates hold over the untrimmed surface domain, conservatively.
//!
//! Samples choose the candidate (the supports, the parameter layout and the
//! radius) and never qualify it. The bounds are proven patch by patch:
//!
//! 1. The face's NURBS is cut into rational Bézier patches, each row of a
//!    patch a section across the band.
//! 2. A centre segment is certified within `δ_C` of `C` at every point by
//!    the Kantorovich theorem for the Gauss–Newton map of
//!    `(s₁ − R, s₂ − R)`, with closed-form bounds on the supports'
//!    derivatives. The unit tangent of `C`, the gradients and the arc's
//!    side vectors along the segment are read as interpolations of their
//!    end values, within closed-form bounds on their second derivatives.
//! 3. A polynomial `σ(u, s)` places on that segment the centre each point
//!    of the patch is compared with. The Bernstein coefficients of
//!    `|P − W c(σ)|² − R² W²` and `(P − W c(σ)) · T(σ)` (`P/W` the patch in
//!    homogeneous form) bound how far the patch lies from radius `R` and
//!    from the plane square to `C` at that centre, so from the full
//!    characteristic circle there; those of `(P − W c(σ)) · mᵢ(σ)`,
//!    `mᵢ = (g₁·g₂) gᵢ − g₍₃₋ᵢ₎`, how far it lies outside the wedge of the
//!    arc's directions. Every choice of segment and `σ` gives a sound bound,
//!    so the least is kept. The candidates are the segment between the
//!    centres solved at the patch's two end rows (`σ` the row parameter);
//!    one centre for the whole patch, at either end (a run-out tip, where
//!    the supports turn tangent and no centre can be certified, is bounded
//!    against the other end, and against its contacts directly, so a bulge
//!    at the tip shows in the bound); and, for a band whose sections lean
//!    off `C`'s normal planes (a fitted band), the segment between the
//!    centres whose planes hold the patch's corner and middle points, with
//!    `σ` interpolating their places, quadratic across the band.
//! 4. The patch with the largest bound is split first (de Casteljau), along
//!    the band, or across it when splits along stop helping, until every
//!    bound is within the recognized tier or splitting stops improving the
//!    largest (its bound is then the face's), within a work budget. A
//!    child keeps its parent's bound when its own is larger.
//! 5. On the final patches, the side rows and the homogeneous partials
//!    `W² P_a`, `W² P_s` give Bernstein bounds on each rail's offset, reach
//!    and normal angle (first-order Taylor at the contact, the remainder
//!    bounded by the support's curvature) and on the sign of
//!    `(P − c)·(P_a × P_s)`; a piece not decided is split further.
//!
//! Before any of this, each side is sampled (densely toward the spine's
//! ends, only where the face's normal is well conditioned) for a witness of
//! a turn off its support: a side seen turning past 0.03 rad cannot be
//! certified, so it is refused at once (`NotTangent` with the witnessed
//! angle). A witness only refuses; it never qualifies.
//!
//! Rounding is charged: Bernstein coefficients carry a companion bound of
//! their arithmetic, centres a residual charge, and the patch geometry a
//! charge for every split and the move into a frame at the patch's centre.
//!
//! # Tiers
//!
//! The exactness policy's tiers: recognized up to `t₁ = max(0.01, 1e-3 R)`,
//! approximate up to `t₂ = max(t₁, 1e-2 R)` (both in the model's length
//! unit), read on the larger of the form bound and the rails' offsets. A face
//! past `t₂` is refused: either it is no blend, or these bounds could not
//! show it is one. Both fail closed. A tier certifies no edit.
//!
//! A reading is kept per thread while the topology's cache identity (a
//! lineage and a generation every mutation bumps) is unchanged, so reading
//! a face again, as blend-group recognition does once per seed, costs
//! nothing; the reading is the one a fresh read returns.
//!
//! Tier: core for explicit feature queries and journaled edits. The general
//! blend group scan still uses bounded reads only on native targets.

// `!(x > 0.0)` is meant: a NaN fails the test and the face is refused.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

mod bernstein;
mod rails;
mod support;
#[cfg(test)]
mod tests;

use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};
use std::fmt;

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::decompose::surface_to_bezier_patches;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use self::bernstein::Poly;
use self::rails::{RailPiece, Turn};
use self::support::{Carrier, Support};
use crate::OperationsError;

/// The two tolerance tiers for a blend of radius `R`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BlendFaceLimits {
    /// `t₁ = max(0.01, 1e-3 R)`: within it the face is recognized.
    pub recognized: f64,
    /// `t₂ = max(t₁, 1e-2 R)`: within it the face is approximate.
    pub approximate: f64,
}

impl BlendFaceLimits {
    /// The policy's limits for radius `radius`.
    #[must_use]
    pub fn for_radius(radius: f64) -> Self {
        let recognized = 0.01_f64.max(1e-3 * radius);
        Self {
            recognized,
            approximate: recognized.max(1e-2 * radius),
        }
    }
}

/// The tier a bounded face falls in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlendFaceTier {
    /// The one-way bound is within `t₁`.
    Recognized,
    /// The one-way bound is within `t₂` but past `t₁`.
    Approximate,
}

/// What the rail certificate proves along the domain side next to one
/// support.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BlendFaceRail {
    /// Every point of the side lies within this of the support's carrier.
    pub offset: f64,
    /// The face's normal lies within this angle (radians) of the support's
    /// along the whole side.
    pub angle: f64,
    /// Every point of the side lies within this of the ball's contact rail
    /// on the support: a side stopping short of its contacts, or running
    /// past them, shows here. Reported, not gated.
    pub reach: f64,
}

/// A face read as a rolling-ball blend, with its certificates.
///
/// See the [module documentation](crate::blend_face) for exactly what is
/// proven and what is left out.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendFaceReading {
    /// The face.
    pub face: FaceId,
    /// The two supports the ball rolls on: every neighbour of the face on
    /// the carrier sampled along its first section side, then every
    /// neighbour on the carrier sampled along its last (one carrier may be
    /// split into several faces). `rails` holds the certificate of each
    /// side against its carrier.
    pub supports: [Vec<FaceId>; 2],
    /// The radius (measured from section samples; every bound is proven for
    /// exactly this radius).
    pub radius: f64,
    /// Whether the ball lies in the material (a round) rather than outside
    /// it (a fillet): certified across the face, its side of the centre
    /// read from the rails and held everywhere.
    pub convex: bool,
    /// Upper bound, over the whole surface domain: every point of the face
    /// lies within it of the characteristic circle (the ball's full
    /// section) at some centre. The form's deviation, which the tier reads.
    /// One-way: not that the face covers the canal surface.
    pub deviation_bound: f64,
    /// Upper bound, over the whole surface domain: every point of the face
    /// lies within it of the blend's arc between the contacts at some
    /// centre. It exceeds `deviation_bound` by what runs past a contact;
    /// within `t₂ + R sin 0.03` (the tangency allowance along the circle),
    /// else the face is refused (a far arc, a section running on past its
    /// support).
    pub arc_bound: f64,
    /// The rails along the sides next to `supports[0]` and `supports[1]`.
    pub rails: [BlendFaceRail; 2],
    /// The tier the larger of `deviation_bound` and the rails' offsets
    /// falls in.
    pub tier: BlendFaceTier,
    /// The tier limits for `radius`.
    pub limits: BlendFaceLimits,
    /// Patches the bound was proven on, after splitting.
    pub patches: usize,
}

impl BlendFaceReading {
    /// The bound the tier reads: the larger of `deviation_bound` and the
    /// rails' offsets from their supports.
    #[must_use]
    pub fn bound(&self) -> f64 {
        self.deviation_bound
            .max(self.rails[0].offset)
            .max(self.rails[1].offset)
    }
}

/// Why a face is not read as a blend.
#[derive(Debug, Clone, PartialEq)]
pub enum BlendFaceRefusalReason {
    /// The face is analytic: this recognizer reads NURBS faces only.
    NotFreeform,
    /// No two opposite sides of the face's domain lie tangent along two
    /// different analytic neighbours. `freeform` lists the face's NURBS
    /// neighbours, which this recognizer does not read as supports.
    NoSupports {
        /// NURBS neighbours that might be supports.
        freeform: Vec<FaceId>,
    },
    /// The section rows give no radius (they are straight, or centres on the
    /// supports cannot be solved).
    NoRadius,
    /// The proven bound to the full characteristic circles is past the
    /// approximate tier: the face lies farther than `t₂` from them
    /// somewhere, or the bound could not be brought within `t₂` by
    /// splitting (it is an upper bound).
    NotWithinBound {
        /// The measured radius.
        radius: f64,
        /// The bound reached (after splitting within the budget).
        bound: f64,
        /// The approximate tier's limit `t₂`.
        limit: f64,
    },
    /// The proven bound to the blend's arcs between the contacts is past
    /// `t₂ + R sin 0.03`: the face lies on the far side of the ball's
    /// circle, or runs on past a contact, or the bound could not show
    /// otherwise.
    OffArc {
        /// The measured radius.
        radius: f64,
        /// The bound reached.
        bound: f64,
        /// The limit.
        limit: f64,
    },
    /// A side's proven offset from its support's carrier is past `t₂`: the
    /// face does not reach the support there, or the bound could not show
    /// it does.
    OffSupport {
        /// The measured radius.
        radius: f64,
        /// The support (0 or 1).
        support: usize,
        /// The offset bound.
        offset: f64,
        /// The approximate tier's limit `t₂`.
        limit: f64,
    },
    /// A side turns off its support past the tangency limit: seen at a
    /// sample of the side (a witness, so the side turns at least `angle`),
    /// or, with no witness, the proven angle bound is past it.
    NotTangent {
        /// The measured radius.
        radius: f64,
        /// The support (0 or 1).
        support: usize,
        /// The witnessed angle, or the angle bound, radians.
        angle: f64,
        /// The limit, radians.
        limit: f64,
    },
    /// The face is proven not to be a blend of this radius on these
    /// supports: it meets them from opposite sides, its normal turns over
    /// along a rail, or it folds.
    NotABlend {
        /// The measured radius.
        radius: f64,
        /// What was proven.
        reason: &'static str,
    },
    /// Part of the face could not be certified: no centre certified at
    /// either end of a patch, the work budget spent, or a rail or the
    /// ball's side not decided after splitting.
    Undecided {
        /// The measured radius.
        radius: f64,
        /// What stopped the certificate.
        reason: &'static str,
    },
}

/// A face refused, with the reason.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendFaceRefusal {
    /// The face.
    pub face: FaceId,
    /// Why.
    pub reason: BlendFaceRefusalReason,
}

impl fmt::Display for BlendFaceRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let face = self.face.index();
        match &self.reason {
            BlendFaceRefusalReason::NotFreeform => {
                write!(f, "face {face} is analytic, not a freeform blend candidate")
            }
            BlendFaceRefusalReason::NoSupports { freeform } => {
                write!(
                    f,
                    "face {face} has no two opposite sides tangent along analytic supports"
                )?;
                if !freeform.is_empty() {
                    let names: Vec<String> =
                        freeform.iter().map(|g| g.index().to_string()).collect();
                    write!(
                        f,
                        " (freeform neighbours {} are not read)",
                        names.join(", ")
                    )?;
                }
                Ok(())
            }
            BlendFaceRefusalReason::NoRadius => {
                write!(f, "face {face}: its sections give no rolling-ball radius")
            }
            BlendFaceRefusalReason::NotWithinBound {
                radius,
                bound,
                limit,
            } => write!(
                f,
                "face {face}: bound {bound:.3e} from a rolling ball of radius {radius:.6} \
                 is past the approximate limit {limit:.3e}"
            ),
            BlendFaceRefusalReason::OffArc {
                radius,
                bound,
                limit,
            } => write!(
                f,
                "face {face}: bound {bound:.3e} from the arc of a rolling ball of radius \
                 {radius:.6} between its contacts is past the limit {limit:.3e}"
            ),
            BlendFaceRefusalReason::OffSupport {
                radius,
                support,
                offset,
                limit,
            } => write!(
                f,
                "face {face}: rolling ball of radius {radius:.6}: the side on support \
                 {support} lies up to {offset:.3e} off it, past the approximate limit \
                 {limit:.3e}"
            ),
            BlendFaceRefusalReason::NotTangent {
                radius,
                support,
                angle,
                limit,
            } => write!(
                f,
                "face {face}: rolling ball of radius {radius:.6}: the side on support \
                 {support} meets it at up to {angle:.3e} rad, past the tangency limit \
                 {limit:.3e}"
            ),
            BlendFaceRefusalReason::NotABlend { radius, reason } => write!(
                f,
                "face {face}: not a rolling ball of radius {radius:.6}: {reason}"
            ),
            BlendFaceRefusalReason::Undecided { radius, reason } => write!(
                f,
                "face {face}: rolling ball of radius {radius:.6} unproven: {reason}"
            ),
        }
    }
}

/// The result for one face.
pub type BlendFaceResult = Result<BlendFaceReading, BlendFaceRefusal>;

/// Read every NURBS face of `solid` (outer and inner shells).
///
/// # Errors
///
/// A topology lookup failing.
pub fn recognize_blend_faces(
    topo: &Topology,
    solid: SolidId,
) -> Result<Vec<BlendFaceResult>, OperationsError> {
    let adjacency = AdjacencyIndex::build(topo, solid)?;
    let mut results = Vec::new();
    for face in solid_faces(topo, solid)? {
        if matches!(topo.face(face)?.surface(), FaceSurface::Nurbs(_)) {
            results.push(read_face_memo(topo, solid, &adjacency, face)?);
        }
    }
    Ok(results)
}

/// Read one face of `solid` as a rolling-ball blend.
///
/// # Errors
///
/// [`OperationsError::InvalidInput`] when `face` is not a face of `solid`
/// (its outer or inner shells); a topology lookup failing.
pub fn recognize_blend_face(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
) -> Result<BlendFaceResult, OperationsError> {
    if !solid_faces(topo, solid)?.contains(&face) {
        return Err(OperationsError::InvalidInput {
            reason: format!(
                "blend face recognition: face {} is not a face of solid {}",
                face.index(),
                solid.index()
            ),
        });
    }
    let adjacency = AdjacencyIndex::build(topo, solid)?;
    read_face_memo(topo, solid, &adjacency, face)
}

/// Uniform samples per side when looking for a witness of a turn off the
/// support.
const TURN_SAMPLES: u32 = 64;
/// Samples per domain side when looking for supports.
const SIDE_SAMPLES: usize = 17;
/// Farthest a side may lie from a support's carrier (in the model's length
/// unit, or `1e-5` of the face's coordinates when larger). Only chooses the
/// candidate: imported rails stray a few tenths of a micron (the R10 tee
/// fixture's by 3.9e-4).
const SIDE_NEAR: f64 = 1e-3;
/// Largest angle between the face's normal and a support's along a side.
const TANGENT_ANGLE: f64 = 0.03;
/// Largest angle (radians) between a read face's normal and a support's
/// along its whole contact rail; a face whose proven angle is past it is
/// refused as not tangent.
pub const BLEND_FACE_TANGENT_ANGLE: f64 = TANGENT_ANGLE;
/// Rows sampled for the radius estimate.
const RADIUS_ROWS: usize = 15;
/// Points per row for the radius estimate.
const ROW_POINTS: usize = 9;
/// Deepest split along the spine (run-out tips need many).
const MAX_SPINE_DEPTH: u32 = 28;
/// Deepest split across the band.
const MAX_SECTION_DEPTH: u32 = 6;
/// Newton moves of a station toward the centre whose plane holds a point.
const MATCH_STEPS: usize = 4;
/// Patches examined per face, at most.
const WORK_BUDGET: usize = 200_000;
/// A split that keeps this fraction of its parent's bound has stalled.
const STALLED: f64 = 0.8;
/// Stalled splits in a row after which a patch's bound is final.
const STALL_LIMIT: u32 = 3;
/// Splits of a final patch whose bound to the blend's arcs is past its limit.
const ARC_DEPTH: u32 = 8;
/// Spine splits of a rail piece whose certificate is not decided.
const RAIL_DEPTH: u32 = 12;
/// Splits of a patch whose side of the centre is not decided.
const SIDE_DEPTH: u32 = 12;

fn refusal(face: FaceId, reason: BlendFaceRefusalReason) -> BlendFaceResult {
    Err(BlendFaceRefusal { face, reason })
}

/// Readings kept per thread for [`read_face_memo`].
const MEMO_ENTRIES: usize = 32;

/// A reading's key: the topology's cache identity (a lineage and a
/// generation every mutation bumps), the solid and the face.
type MemoKey = (u64, u64, usize, usize);

thread_local! {
    static MEMO: std::cell::RefCell<std::collections::VecDeque<(MemoKey, BlendFaceResult)>> =
        const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
}

/// [`read_face`] of `face` in `solid` (whose faces `adjacency` indexes),
/// remembered per thread while the topology is unchanged: the same cache
/// identity is the same topology state, so a remembered reading is the one
/// a fresh read returns. Group recognition reads a face once per seed that
/// reaches it; this reads it once. Errors are not remembered.
pub(crate) fn read_face_memo(
    topo: &Topology,
    solid: SolidId,
    adjacency: &AdjacencyIndex,
    face: FaceId,
) -> Result<BlendFaceResult, OperationsError> {
    let key = (!topo.is_cache_poisoned()).then(|| {
        let identity = topo.cache_identity();
        (
            identity.lineage,
            identity.generation,
            solid.index(),
            face.index(),
        )
    });
    if let Some(key) = key
        && let Some(found) = MEMO.with_borrow(|memo| {
            memo.iter()
                .find(|(seen, _)| *seen == key)
                .map(|(_, result)| result.clone())
        })
    {
        return Ok(found);
    }
    let result = read_face(topo, adjacency, face)?;
    if let Some(key) = key {
        MEMO.with_borrow_mut(|memo| {
            if memo.len() >= MEMO_ENTRIES {
                memo.pop_front();
            }
            memo.push_back((key, result.clone()));
        });
    }
    Ok(result)
}

/// Read one NURBS face of the solid `adjacency` indexes.
fn read_face(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    face: FaceId,
) -> Result<BlendFaceResult, OperationsError> {
    let data = topo.face(face)?;
    let FaceSurface::Nurbs(surface) = data.surface() else {
        return Ok(refusal(face, BlendFaceRefusalReason::NotFreeform));
    };
    let mut analytic = Vec::new();
    let mut freeform = Vec::new();
    for &neighbour in adjacency.neighbors_of_face(face) {
        if neighbour == face {
            continue;
        }
        match Carrier::of(topo.face(neighbour)?.surface()) {
            Some(carrier) => analytic.push((neighbour, carrier)),
            None => freeform.push(neighbour),
        }
    }
    let Some(layout) = find_layout(surface, &analytic) else {
        return Ok(refusal(
            face,
            BlendFaceRefusalReason::NoSupports { freeform },
        ));
    };
    let band = Band {
        surface,
        layout: layout.clone(),
    };
    let Some(radius) = band.radius() else {
        return Ok(refusal(face, BlendFaceRefusalReason::NoRadius));
    };
    let proof_key = cylinder_proof::key(&band, data.is_reversed(), radius);
    if let Some(key) = &proof_key
        && let Some(reading) = cylinder_proof::find(key, face, &layout.faces)
    {
        return Ok(Ok(reading));
    }
    let limits = BlendFaceLimits::for_radius(radius);
    // A side seen turning off its support outside any exempt run-out tip is
    // refused before anything is proven: no bound can then certify it.
    for i in 0..2 {
        let angle = band.witnessed_turn(i, limits);
        if angle > TANGENT_ANGLE {
            return Ok(refusal(
                face,
                BlendFaceRefusalReason::NotTangent {
                    radius,
                    support: i,
                    angle,
                    limit: TANGENT_ANGLE,
                },
            ));
        }
    }
    let undecided = |reason| refusal(face, BlendFaceRefusalReason::Undecided { radius, reason });
    let mut stations = Stations::new();
    let bound = match band.bound(radius, limits, &mut stations) {
        Ok(bound) => bound,
        Err(Unproven::Exceeded(bound)) => {
            return Ok(refusal(
                face,
                BlendFaceRefusalReason::NotWithinBound {
                    radius,
                    bound,
                    limit: limits.approximate,
                },
            ));
        }
        Err(Unproven::Undecided(reason)) => return Ok(undecided(reason)),
    };
    // Past its contacts by no more than the tangency allowance.
    let arc_limit = TANGENT_ANGLE.sin().mul_add(radius, limits.approximate);
    let arc_bound = band.arc_bound(&bound.nets, radius, arc_limit, &mut stations);
    if !(arc_bound <= arc_limit) {
        return Ok(refusal(
            face,
            BlendFaceRefusalReason::OffArc {
                radius,
                bound: arc_bound,
                limit: arc_limit,
            },
        ));
    }
    // The rails, on the patches the bound was proven on.
    let mut tallies = [RailTally::default(), RailTally::default()];
    for (i, tally) in tallies.iter_mut().enumerate() {
        match band.rail(&bound.nets, i, radius, limits, &mut stations) {
            Ok(found) => *tally = found,
            Err(reason) => return Ok(undecided(reason)),
        }
    }
    let rails = tallies.map(|tally| BlendFaceRail {
        offset: tally.offset,
        angle: tally.sin.min(1.0).asin(),
        reach: tally.reach,
    });
    for (support, rail) in rails.iter().enumerate() {
        if rail.offset > limits.approximate {
            return Ok(refusal(
                face,
                BlendFaceRefusalReason::OffSupport {
                    radius,
                    support,
                    offset: rail.offset,
                    limit: limits.approximate,
                },
            ));
        }
        if rail.angle > TANGENT_ANGLE {
            return Ok(refusal(
                face,
                BlendFaceRefusalReason::NotTangent {
                    radius,
                    support,
                    angle: rail.angle,
                    limit: TANGENT_ANGLE,
                },
            ));
        }
    }
    let not_a_blend = |reason| refusal(face, BlendFaceRefusalReason::NotABlend { radius, reason });
    let mut sign = 0.0;
    for tally in &tallies {
        match (tally.positive, tally.negative) {
            (false, false) => return Ok(undecided("no part of a rail is decided")),
            (true, true) => {
                return Ok(not_a_blend("the face's normal turns over along a rail"));
            }
            (positive, _) => {
                let side = if positive { 1.0 } else { -1.0 };
                if side * sign < 0.0 {
                    return Ok(not_a_blend(
                        "the face meets its two supports from opposite sides",
                    ));
                }
                sign = side;
            }
        }
    }
    // On a blend `P − c = −R gᵢ` at rail `i`: `(P − c)·N` has the sign
    // opposite to `N · gᵢ`, and keeps it across the band.
    match band.sides(&bound.nets, -sign, radius, limits, &mut stations) {
        Ok(true) => {}
        Ok(false) => return Ok(undecided("no part of the face decides the ball's side")),
        Err(Turn::Wrong) => {
            return Ok(not_a_blend(
                "the face folds over: the ball's centre lies on its other side somewhere",
            ));
        }
        Err(_) => {
            return Ok(undecided(
                "which side of the face the ball lies on is not decided everywhere",
            ));
        }
    }
    // `N = P_a × P_s` is the surface's `P_u × P_v` when `u` runs across the
    // band; the face's outward normal is that, turned for a reversed face.
    let outward = if band.layout.section_is_u { 1.0 } else { -1.0 }
        * if data.is_reversed() { -1.0 } else { 1.0 };
    // Convex (the ball in the material): the outward normal is `−gᵢ` at the
    // rails.
    let convex = outward * sign < 0.0;
    let deviation = rails
        .iter()
        .map(|rail| rail.offset)
        .fold(bound.value, f64::max);
    let tier = if deviation <= limits.recognized {
        BlendFaceTier::Recognized
    } else {
        BlendFaceTier::Approximate
    };
    let reading = BlendFaceReading {
        face,
        supports: layout.faces,
        radius,
        convex,
        deviation_bound: bound.value,
        arc_bound,
        rails,
        tier,
        limits,
        patches: bound.nets.len(),
    };
    if let Some(key) = proof_key {
        cylinder_proof::remember(key, &reading);
    }
    Ok(Ok(reading))
}

/// Where a rail piece's splitting stands.
#[derive(Debug, Clone, Copy)]
struct RailStep {
    depth: u32,
    /// The parent's bounds over their limits (the larger ratio).
    score: f64,
    /// Splits in a row that kept most of their parent's score.
    stalls: u32,
}

/// The rail pieces of one side, combined.
#[derive(Debug, Clone, Copy, Default)]
struct RailTally {
    offset: f64,
    sin: f64,
    reach: f64,
    positive: bool,
    negative: bool,
    /// Total spine length of sub-pieces whose undecided normal was exempted
    /// as stationary, capped at a tiny multiple of the linear tolerance.
    exempt_length: f64,
}

impl RailTally {
    fn add(&mut self, piece: RailPiece) {
        self.offset = self.offset.max(piece.offset);
        self.sin = self.sin.max(piece.sin);
        self.reach = self.reach.max(piece.reach);
        if piece.sign > 0.0 {
            self.positive = true;
        } else if piece.sign < 0.0 {
            self.negative = true;
        }
    }
}

/// Which parameter runs across the band, and the supports at its ends.
#[derive(Debug, Clone)]
struct Layout {
    /// `true` when `u` runs across the band (rows are `v = const`).
    section_is_u: bool,
    faces: [Vec<FaceId>; 2],
    supports: [Support; 2],
}

/// The face read through its layout: `at(a, t)` is the point at section
/// parameter `a` on the row at spine parameter `t`.
struct Band<'a> {
    surface: &'a NurbsSurface,
    layout: Layout,
}

/// Find two opposite sides of the domain lying tangent along two different
/// analytic neighbours (samples: this only chooses the candidate).
fn find_layout(surface: &NurbsSurface, analytic: &[(FaceId, Carrier)]) -> Option<Layout> {
    let (u0, u1) = surface.domain_u();
    let (v0, v1) = surface.domain_v();
    let scale = net_scale(surface);
    // Neighbours on one carrier are one support.
    let mut groups: Vec<(Vec<FaceId>, Carrier)> = Vec::new();
    for &(face, carrier) in analytic {
        match groups.iter_mut().find(|(_, seen)| seen.same(&carrier)) {
            Some((faces, _)) => faces.push(face),
            None => groups.push((vec![face], carrier)),
        }
    }
    let side_on = |section_is_u: bool, at_start: bool| -> Vec<usize> {
        (0..groups.len())
            .filter(|&k| {
                side_lies_on(
                    surface,
                    section_is_u,
                    at_start,
                    groups[k].1,
                    scale,
                    (u0, u1, v0, v1),
                )
            })
            .collect()
    };
    for section_is_u in [true, false] {
        let first = side_on(section_is_u, true);
        let last = side_on(section_is_u, false);
        for &a in &first {
            for &b in &last {
                if a == b {
                    continue;
                }
                let (a_mid, t_mid) = if section_is_u {
                    (u0.midpoint(u1), v0.midpoint(v1))
                } else {
                    (v0.midpoint(v1), u0.midpoint(u1))
                };
                let mid = if section_is_u {
                    surface.evaluate(a_mid, t_mid)
                } else {
                    surface.evaluate(t_mid, a_mid)
                };
                let orient = |carrier: Carrier| -> Option<Support> {
                    let probe = Support { carrier, sign: 1.0 };
                    let (raw, _) = probe.eval(mid)?;
                    (raw.abs() > 1e-9 * scale).then_some(Support {
                        carrier,
                        sign: raw.signum(),
                    })
                };
                if let (Some(sa), Some(sb)) = (orient(groups[a].1), orient(groups[b].1)) {
                    return Some(Layout {
                        section_is_u,
                        faces: [groups[a].0.clone(), groups[b].0.clone()],
                        supports: [sa, sb],
                    });
                }
            }
        }
    }
    None
}

/// The largest coordinate of a surface's control net.
fn net_scale(surface: &NurbsSurface) -> f64 {
    surface
        .control_points()
        .iter()
        .flatten()
        .map(|p| p.x().abs().max(p.y().abs()).max(p.z().abs()))
        .fold(1.0, f64::max)
}

/// Whether the side `section = start/end` lies on `carrier` with the
/// surface tangent to it (sampled; normals undefined at a collapsed point
/// are skipped).
fn side_lies_on(
    surface: &NurbsSurface,
    section_is_u: bool,
    at_start: bool,
    carrier: Carrier,
    scale: f64,
    (u0, u1, v0, v1): (f64, f64, f64, f64),
) -> bool {
    let probe = Support { carrier, sign: 1.0 };
    let near = SIDE_NEAR.max(1e-5 * scale);
    let (mut normals, mut kinked) = (0, 0);
    for k in 0..SIDE_SAMPLES {
        // Off the grid's middles, clear of the side's ends (a run-out tip);
        // a sample on a knot where a walked band repeats a column has no
        // normal there (a kink), so a few may disagree.
        #[allow(clippy::cast_precision_loss)]
        let f = (k as f64 + 0.437) / SIDE_SAMPLES as f64;
        let (u, v) = if section_is_u {
            (if at_start { u0 } else { u1 }, f.mul_add(v1 - v0, v0))
        } else {
            (f.mul_add(u1 - u0, u0), if at_start { v0 } else { v1 })
        };
        let (point, normal) = surface.point_and_normal(u, v);
        let Some((raw, gradient)) = probe.eval(point) else {
            return false;
        };
        // Where the section collapses to a point (a run-out tip) the
        // surface normal is not defined: only the distance is read there.
        let across = if section_is_u {
            surface.evaluate(if at_start { u1 } else { u0 }, v)
        } else {
            surface.evaluate(u, if at_start { v1 } else { v0 })
        };
        let normal = normal
            .ok()
            .filter(|_| (across - point).length() > 1e-6 * scale);
        if raw.abs() > near {
            return false;
        }
        if let Some(normal) = normal {
            if normal.cross(gradient).length() > TANGENT_ANGLE.sin() {
                kinked += 1;
            }
            normals += 1;
        }
    }
    normals >= 3 && kinked * 8 <= normals
}

/// A solved point of the centre curve.
#[derive(Debug, Clone, Copy)]
struct Station {
    centre: Point3,
    /// Unit tangent of the centre curve, `ĝ₁ × ĝ₂` normalized.
    tangent: Vec3,
}

/// A net with its proven bound (`∞` when unproven), ordered by the bound.
struct Scored {
    value: f64,
    /// The bound to the blend's arcs (see [`arc_bound`]).
    arc: f64,
    net: Net,
}

impl PartialEq for Scored {
    fn eq(&self, other: &Self) -> bool {
        self.value.total_cmp(&other.value) == Ordering::Equal
    }
}

impl Eq for Scored {}

impl PartialOrd for Scored {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Scored {
    fn cmp(&self, other: &Self) -> Ordering {
        self.value.total_cmp(&other.value)
    }
}

/// The proven bound and the patches it was proven on, each with its bound
/// to the blend's arcs.
struct Bound {
    value: f64,
    nets: Vec<(Net, f64)>,
}

/// Solved centres by spine parameter.
type Stations = BTreeMap<u64, Option<Station>>;

enum Unproven {
    Exceeded(f64),
    Undecided(&'static str),
}

/// A rational Bézier patch: homogeneous `(w x, w y, w z, w)` control
/// points, rows `[section][spine]`, and its spine range.
#[derive(Debug, Clone)]
struct Net {
    points: Vec<Vec<[f64; 4]>>,
    spine: (f64, f64),
    /// The section range: a patch reaching a domain side holds a rail.
    section: (f64, f64),
    depth_section: u32,
    depth_spine: u32,
    /// The parent's bound, to see a split stop improving.
    parent: f64,
    /// The parent's bound to the blend's arcs, which holds on each half.
    parent_arc: f64,
    /// Splits in a row that kept most of their parent's bound.
    stalls: u32,
}

impl Band<'_> {
    fn domains(&self) -> ((f64, f64), (f64, f64)) {
        if self.layout.section_is_u {
            (self.surface.domain_u(), self.surface.domain_v())
        } else {
            (self.surface.domain_v(), self.surface.domain_u())
        }
    }

    /// The largest angle between the face's normal and support `i`'s seen
    /// at samples of the side next to it, dense toward the spine's ends
    /// (where a run-out band turns off), leaving out samples where the
    /// section collapses or the normal is not defined, and counting only
    /// angles clear of rounding. A witness, never a bound: `0` when none.
    fn witnessed_turn(&self, i: usize, limits: BlendFaceLimits) -> f64 {
        let ((a0, a1), (t0, t1)) = self.domains();
        let side = if i == 0 { a0 } else { a1 };
        let across = if i == 0 { a1 } else { a0 };
        let scale = net_scale(self.surface);
        let tip_width = limits.recognized.max(1e-6 * scale);
        let support = self.layout.supports[i];
        let ends = [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2];
        let fractions = (1..TURN_SAMPLES)
            .map(|k| f64::from(k) / f64::from(TURN_SAMPLES))
            .chain(ends)
            .chain(ends.map(|f| 1.0 - f));
        let mut largest = 0.0_f64;
        for f in fractions {
            let t = f.mul_add(t1 - t0, t0);
            let (u, v) = if self.layout.section_is_u {
                (side, t)
            } else {
                (t, side)
            };
            let point = self.surface.evaluate(u, v);
            if (self.at(across, t) - point).length() <= tip_width {
                continue;
            }
            // Only a well-conditioned normal witnesses anything: not where a
            // partial vanishes (a repeated column of a walked band, a
            // stationary spine) or the two run nearly parallel.
            let partials = self.surface.derivatives(u, v, 1);
            let (su, sv) = (partials[1][0], partials[0][1]);
            let normal = su.cross(sv);
            let size = su.length().max(sv.length());
            if !(normal.length() > 1e-6 * size * size) {
                continue;
            }
            let Some((_, gradient)) = support.eval(point) else {
                continue;
            };
            let (Ok(normal), Ok(gradient)) = (normal.normalize(), gradient.normalize()) else {
                continue;
            };
            let sin = normal.cross(gradient).length();
            if sin > TANGENT_ANGLE.sin() + 1e-9 {
                largest = largest.max(sin.min(1.0).asin());
            }
        }
        largest
    }

    fn at(&self, a: f64, t: f64) -> Point3 {
        if self.layout.section_is_u {
            self.surface.evaluate(a, t)
        } else {
            self.surface.evaluate(t, a)
        }
    }

    /// The centre on `C` for the row at spine parameter `t`, solved from the
    /// row's point on the first support.
    fn station(&self, t: f64, radius: f64) -> Option<Station> {
        let ((a0, _), _) = self.domains();
        let foot = self.at(a0, t);
        let (_, gradient) = self.layout.supports[0].eval(foot)?;
        solve_centre(&self.layout.supports, foot + gradient * radius, radius)
    }

    /// The radius from section samples: circumradius first, then each row's
    /// mean distance from its solved centre, twice (median over rows).
    fn radius(&self) -> Option<f64> {
        let ((a0, a1), (t0, t1)) = self.domains();
        // Rows at the spine's interior knots where it has them (a walked
        // band's stations, where its sections are exact), else evenly.
        let knots = if self.layout.section_is_u {
            self.surface.knots_v()
        } else {
            self.surface.knots_u()
        };
        let mut interior: Vec<f64> = knots
            .iter()
            .copied()
            .filter(|&k| k > t0 && k < t1)
            .collect();
        interior.dedup();
        let rows: Vec<f64> = if interior.len() >= RADIUS_ROWS {
            (0..RADIUS_ROWS)
                .map(|k| interior[(2 * k + 1) * interior.len() / (2 * RADIUS_ROWS)])
                .collect()
        } else {
            (1..=RADIUS_ROWS)
                .map(|k| {
                    #[allow(clippy::cast_precision_loss)]
                    let f = k as f64 / (RADIUS_ROWS + 1) as f64;
                    f.mul_add(t1 - t0, t0)
                })
                .collect()
        };
        let row_point = |t: f64, k: usize| {
            #[allow(clippy::cast_precision_loss)]
            let f = k as f64 / (ROW_POINTS - 1) as f64;
            self.at(f.mul_add(a1 - a0, a0), t)
        };
        let mut estimates: Vec<f64> = rows
            .iter()
            .filter_map(|&t| {
                circumradius(
                    row_point(t, 0),
                    row_point(t, ROW_POINTS / 2),
                    row_point(t, ROW_POINTS - 1),
                )
            })
            .collect();
        let mut radius = median(&mut estimates)?;
        for _ in 0..2 {
            let mut measured: Vec<f64> = rows
                .iter()
                .filter_map(|&t| {
                    let station = self.station(t, radius)?;
                    #[allow(clippy::cast_precision_loss)]
                    let mean = (0..ROW_POINTS)
                        .map(|k| (row_point(t, k) - station.centre).length())
                        .sum::<f64>()
                        / ROW_POINTS as f64;
                    Some(mean)
                })
                .collect();
            if measured.len() * 2 < rows.len() {
                return None;
            }
            radius = median(&mut measured)?;
        }
        (radius.is_finite() && radius > 0.0).then_some(radius)
    }

    /// The whole-face bound: the largest of the patch bounds, refining the
    /// patch with the largest bound first until it settles (within `t₁`,
    /// or its splits stop improving) or the budget is spent. Every patch
    /// bound is proven, so the largest is the face's bound at any point.
    fn bound(
        &self,
        radius: f64,
        limits: BlendFaceLimits,
        stations: &mut Stations,
    ) -> Result<Bound, Unproven> {
        let patches = surface_to_bezier_patches(self.surface)
            .map_err(|_| Unproven::Undecided("the surface does not split into Bézier patches"))?;
        let nets: Vec<Net> = patches
            .iter()
            .map(|patch| self.net(patch))
            .collect::<Option<_>>()
            .ok_or(Unproven::Undecided(
                "a Bézier patch has a weight that is not positive",
            ))?;
        let mut evaluate = |net: Net| -> Scored {
            // A parent's bounds hold on each half too.
            let (value, arc) = self.patch_bounds(&net, radius, stations);
            Scored {
                value: value.min(net.parent),
                arc: arc.min(net.parent_arc),
                net,
            }
        };
        let mut heap: BinaryHeap<Scored> = nets.into_iter().map(&mut evaluate).collect();
        let mut examined = heap.len();
        while let Some(worst) = heap.pop() {
            let value = worst.value;
            let net = &worst.net;
            // Splits in a row that kept most of their parent's bound: after
            // two, try across the band; after three, the bound there is
            // the face's own deviation.
            let stalls = if value.is_finite() && value > STALLED * net.parent {
                net.stalls + 1
            } else {
                0
            };
            let at_floor =
                net.depth_spine >= MAX_SPINE_DEPTH && net.depth_section >= MAX_SECTION_DEPTH;
            let spent = examined >= WORK_BUDGET;
            if value <= limits.recognized
                || (value.is_finite() && (stalls >= STALL_LIMIT || at_floor || spent))
            {
                if value > limits.approximate {
                    return Err(Unproven::Exceeded(value));
                }
                let mut nets: Vec<(Net, f64)> = heap
                    .into_iter()
                    .map(|scored| (scored.net, scored.arc))
                    .collect();
                nets.push((worst.net, worst.arc));
                return Ok(Bound { value, nets });
            }
            if spent || at_floor {
                return Err(Unproven::Undecided(if spent {
                    "the work budget was spent before every patch had a certified centre"
                } else {
                    "no centre on the supports could be certified at either end of a patch"
                }));
            }
            let split_section = net.depth_section < MAX_SECTION_DEPTH
                && (net.depth_spine >= MAX_SPINE_DEPTH || stalls + 1 == STALL_LIMIT);
            for mut child in split(net, split_section, value, stalls) {
                child.parent_arc = worst.arc;
                heap.push(evaluate(child));
                examined += 1;
            }
        }
        Ok(Bound {
            value: 0.0,
            nets: Vec::new(),
        })
    }

    /// The least bounds over the candidates: to the full circles, and to the
    /// blend's arcs (`∞` when none is certified).
    fn patch_bounds(&self, net: &Net, radius: f64, stations: &mut Stations) -> (f64, f64) {
        self.candidates(net, radius, stations)
            .iter()
            .filter_map(|(certified, sigma)| patch_bound(net, certified, sigma, radius))
            .fold((f64::INFINITY, f64::INFINITY), |(full, arc), (f, a)| {
                (full.min(f), arc.min(a))
            })
    }

    /// The bound to the blend's arcs over the final nets, splitting a net
    /// whose bound is past `limit` while its splits keep improving it,
    /// within a depth and a work budget. A piece that stays past `limit`
    /// ends the search: its bound is returned, and the face is refused.
    fn arc_bound(
        &self,
        nets: &[(Net, f64)],
        radius: f64,
        limit: f64,
        stations: &mut Stations,
    ) -> f64 {
        let mut worst = 0.0_f64;
        let mut work = 0;
        let mut pending: Vec<(Net, f64, u32, u32)> = nets
            .iter()
            .map(|(net, arc)| (net.clone(), *arc, 0, 0))
            .collect();
        while let Some((net, arc, depth, stalls)) = pending.pop() {
            if arc <= limit {
                worst = worst.max(arc);
                continue;
            }
            if depth >= ARC_DEPTH || stalls >= STALL_LIMIT || work >= WORK_BUDGET / 4 {
                return arc;
            }
            let across = depth % 2 == 1 && net.depth_section < MAX_SECTION_DEPTH + 4;
            for child in split(&net, across, net.parent, net.stalls) {
                work += 1;
                let (_, child_arc) = self.patch_bounds(&child, radius, stations);
                let child_arc = child_arc.min(arc);
                let stalls = if child_arc > STALLED * arc {
                    stalls + 1
                } else {
                    0
                };
                pending.push((child, child_arc, depth + 1, stalls));
            }
        }
        worst
    }

    /// The certified centre segments a net may be compared with (see
    /// [`candidates`]), its end stations solved once per spine parameter.
    fn candidates(
        &self,
        net: &Net,
        radius: f64,
        stations: &mut Stations,
    ) -> Vec<(Certified, Poly)> {
        let mut station = |t: f64| {
            *stations
                .entry(t.to_bits())
                .or_insert_with(|| self.station(t, radius))
        };
        let ends = (station(net.spine.0), station(net.spine.1));
        candidates(net, ends, &self.layout.supports, radius)
    }

    /// Whether a net is left out of the rail and side certificates: a piece
    /// whose rows stand still along the spine (its image is one section,
    /// held by its neighbours' edges), or a piece of a run-out tip (at an
    /// end of the spine's domain) no wider than `t₁`, where the section
    /// collapses and the face has no normal.
    fn exempt(&self, net: &Net, limits: BlendFaceLimits) -> bool {
        let (along, wide, mag) = extent(net);
        let (_, (t0, t1)) = self.domains();
        let tip = net.spine.0 <= t0 || net.spine.1 >= t1;
        along <= 64.0 * f64::EPSILON * mag || (tip && 2.0 * wide <= limits.recognized)
    }

    /// Certify the rail of support `i` along every final net reaching its
    /// side of the domain, splitting along the spine where a piece is not
    /// decided.
    fn rail(
        &self,
        nets: &[(Net, f64)],
        i: usize,
        radius: f64,
        limits: BlendFaceLimits,
        stations: &mut Stations,
    ) -> Result<RailTally, &'static str> {
        let ((a0, a1), _) = self.domains();
        let mut tally = RailTally::default();
        for (net, _) in nets {
            let on_side = if i == 0 {
                net.section.0 <= a0
            } else {
                net.section.1 >= a1
            };
            if on_side {
                let start = RailStep {
                    depth: 0,
                    score: f64::INFINITY,
                    stalls: 0,
                };
                self.rail_piece(net.clone(), i, start, radius, limits, stations, &mut tally)?;
            }
        }
        Ok(tally)
    }

    #[allow(clippy::too_many_arguments)]
    fn rail_piece(
        &self,
        net: Net,
        i: usize,
        step: RailStep,
        radius: f64,
        limits: BlendFaceLimits,
        stations: &mut Stations,
        tally: &mut RailTally,
    ) -> Result<(), &'static str> {
        if self.exempt(&net, limits) {
            return Ok(());
        }
        let found = self
            .candidates(&net, radius, stations)
            .iter()
            .filter_map(|(certified, sigma)| {
                let f = frame(&net, certified, sigma)?;
                let support = &self.layout.supports[i];
                rails::rail(&f, certified, sigma, support, i, i == 1, radius)
            })
            .reduce(|a, b| RailPiece {
                offset: a.offset.min(b.offset),
                sin: a.sin.min(b.sin),
                reach: a.reach.min(b.reach),
                sign: if a.sign == 0.0 { b.sign } else { a.sign },
            });
        // A bound past its limit may be loose: split it while depth is left
        // and its splits keep improving it (one not decided always splits).
        let score = found.map_or(f64::INFINITY, |piece| {
            (piece.sin / TANGENT_ANGLE.sin()).max(piece.offset / limits.recognized)
        });
        // A piece at an end of the spine's domain splits on toward the
        // run-out tip's exemption whatever its score does.
        let (_, (t0, t1)) = self.domains();
        let tip = net.spine.0 <= t0 || net.spine.1 >= t1;
        let stalls = if !tip && score.is_finite() && score > STALLED * step.score {
            step.stalls + 1
        } else {
            0
        };
        // Pieces whose rows run along the spine by less than the linear
        // tolerance and whose normal is undecided (e.g. a repeated column
        // where `P_s` vanishes) have their angle left out, up to a small
        // total exempt length per rail (`10 * linear`). A decided bad angle
        // (`piece.sin.is_finite()`) is never exempted by splitting.
        let span_len = 2.0 * extent(&net).0;
        let linear = Tolerance::new().linear;
        let still = span_len <= linear && tally.exempt_length + span_len <= 10.0 * linear;
        let unturned = |piece: RailPiece| RailPiece {
            sin: 0.0,
            sign: 0.0,
            ..piece
        };
        match found {
            Some(piece) if score <= 1.0 => tally.add(piece),
            Some(piece) if still && !piece.sin.is_finite() => {
                tally.exempt_length += span_len;
                tally.add(unturned(piece));
            }
            // A stalled piece stands only on a decided angle; one whose
            // bound says nothing (past a right angle) splits on toward
            // where the normal is read, or stands still.
            Some(piece) if stalls >= STALL_LIMIT && piece.sin < 1.0 => tally.add(piece),
            _ if step.depth < RAIL_DEPTH => {
                let next = RailStep {
                    depth: step.depth + 1,
                    score,
                    stalls,
                };
                for child in split(&net, false, net.parent, net.stalls) {
                    self.rail_piece(child, i, next, radius, limits, stations, tally)?;
                }
            }
            Some(piece) if piece.sin.is_finite() => tally.add(piece),
            _ => {
                return Err(
                    "the rail is not certified: its offset, reach or tangency is not decided",
                );
            }
        }
        Ok(())
    }

    /// Which side of every final net the centre lies on, against
    /// `expected`; `Ok(true)` when some piece decides it strictly.
    fn sides(
        &self,
        nets: &[(Net, f64)],
        expected: f64,
        radius: f64,
        limits: BlendFaceLimits,
        stations: &mut Stations,
    ) -> Result<bool, Turn> {
        let mut strict = false;
        for (net, _) in nets {
            self.side_piece(
                net.clone(),
                expected,
                0,
                radius,
                limits,
                stations,
                &mut strict,
            )?;
        }
        Ok(strict)
    }

    #[allow(clippy::too_many_arguments)]
    fn side_piece(
        &self,
        net: Net,
        expected: f64,
        depth: u32,
        radius: f64,
        limits: BlendFaceLimits,
        stations: &mut Stations,
        strict: &mut bool,
    ) -> Result<(), Turn> {
        if self.exempt(&net, limits) {
            return Ok(());
        }
        let mut best = Turn::Undecided;
        let mut certified_count = 0usize;
        let mut wrong_count = 0usize;
        for (certified, sigma) in self.candidates(&net, radius, stations) {
            // Only candidates whose own distance bound certifies this net
            // (and keeps the centre well inside the ball's radius) may
            // decide which side of the face the centre lies on.
            let Some((full, _)) = patch_bound(&net, &certified, &sigma, radius) else {
                continue;
            };
            if !(full <= limits.approximate && full < 0.5 * radius) {
                continue;
            }
            let Some(f) = frame(&net, &certified, &sigma) else {
                continue;
            };
            certified_count += 1;
            match rails::turn(&f, &certified, expected) {
                Turn::Wrong => wrong_count += 1,
                Turn::Strict => {
                    best = Turn::Strict;
                    break;
                }
                Turn::Weak => best = Turn::Weak,
                Turn::Undecided => {}
            }
        }
        if best == Turn::Undecided && certified_count > 0 && wrong_count == certified_count {
            return Err(Turn::Wrong);
        }
        match best {
            Turn::Strict => *strict = true,
            Turn::Weak => {}
            _ if depth < SIDE_DEPTH => {
                let across = depth % 2 == 1 && net.depth_section < MAX_SECTION_DEPTH + 4;
                for child in split(&net, across, net.parent, net.stalls) {
                    self.side_piece(child, expected, depth + 1, radius, limits, stations, strict)?;
                }
            }
            _ => return Err(Turn::Undecided),
        }
        Ok(())
    }

    /// A Bézier patch as a homogeneous net in the band's layout.
    fn net(&self, patch: &remus_math::nurbs::decompose::BezierPatch) -> Option<Net> {
        let points = patch.surface.control_points();
        let weights = patch.surface.weights();
        let (rows, cols) = (points.len(), points[0].len());
        let homogeneous = |i: usize, j: usize| -> Option<[f64; 4]> {
            let (p, w) = (points[i][j], weights[i][j]);
            (w.is_finite() && w > 0.0).then_some([w * p.x(), w * p.y(), w * p.z(), w])
        };
        let net: Option<Vec<Vec<[f64; 4]>>> = if self.layout.section_is_u {
            (0..rows)
                .map(|i| (0..cols).map(|j| homogeneous(i, j)).collect())
                .collect()
        } else {
            (0..cols)
                .map(|j| (0..rows).map(|i| homogeneous(i, j)).collect())
                .collect()
        };
        Some(Net {
            points: net?,
            spine: if self.layout.section_is_u {
                patch.v_range
            } else {
                patch.u_range
            },
            section: if self.layout.section_is_u {
                patch.u_range
            } else {
                patch.v_range
            },
            depth_section: 0,
            depth_spine: 0,
            parent: f64::INFINITY,
            parent_arc: f64::INFINITY,
            stalls: 0,
        })
    }
}

/// The circumradius of three points, or `None` when they are collinear.
fn circumradius(a: Point3, b: Point3, c: Point3) -> Option<f64> {
    let (ab, ac, bc) = (b - a, c - a, c - b);
    let area2 = ab.cross(ac).length();
    if !(area2 > 1e-12 * ab.length() * ac.length()) {
        return None;
    }
    Some(ab.length() * ac.length() * bc.length() / (2.0 * area2))
}

fn median(values: &mut [f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.compact_sort_by(f64::total_cmp);
    Some(values[values.len() / 2])
}

/// Solve `s₁ = s₂ = R` from `guess`, staying in the plane through `guess`
/// square to the curve there (Newton on three equations).
fn solve_centre(supports: &[Support; 2], guess: Point3, radius: f64) -> Option<Station> {
    let (_, g1) = supports[0].eval(guess)?;
    let (_, g2) = supports[1].eval(guess)?;
    let plane = g1.cross(g2).normalize().ok()?;
    let mut x = guess;
    let scale = radius + magnitude(guess);
    // Near a run-out tip the system is ill-conditioned and the steps stop
    // shrinking at rounding level: keep the iterate with the least
    // residual. The certificate reads the residual of what is returned.
    let mut best: Option<(f64, Point3)> = None;
    for _ in 0..40 {
        let (s1, g1) = supports[0].eval(x)?;
        let (s2, g2) = supports[1].eval(x)?;
        let f = [s1 - radius, s2 - radius, (x - guess).dot(plane)];
        let residual = f[0].abs().max(f[1].abs());
        if best.is_none_or(|(least, _)| residual < least) {
            best = Some((residual, x));
        }
        let Some(step) = solve3([g1, g2, plane], f) else {
            break;
        };
        x = x - step;
        if step.length() <= 4.0 * f64::EPSILON * scale {
            break;
        }
    }
    let (residual, x) = best?;
    if residual > 1e-9 * scale {
        return None;
    }
    let (_, g1) = supports[0].eval(x)?;
    let (_, g2) = supports[1].eval(x)?;
    let tangent = g1.cross(g2).normalize().ok()?;
    Some(Station { centre: x, tangent })
}

/// Solve `M d = f` for the rows of `M` (Cramer's rule).
fn solve3(rows: [Vec3; 3], f: [f64; 3]) -> Option<Vec3> {
    let [a, b, c] = rows;
    let det = a.dot(b.cross(c));
    if !(det.abs() > 1e-14) {
        return None;
    }
    // Columns of the inverse are the cross products of the rows.
    let inverse = [b.cross(c), c.cross(a), a.cross(b)];
    let d = inverse[0] * f[0] + inverse[1] * f[1] + inverse[2] * f[2];
    Some(d * (1.0 / det))
}

fn magnitude(p: Point3) -> f64 {
    p.x().abs().max(p.y().abs()).max(p.z().abs())
}

/// The certified link between a patch's rows and the centre curve: affine
/// (or constant) centre and tangent with their errors.
struct Certified {
    c0: Point3,
    c1: Point3,
    t0: Vec3,
    t1: Vec3,
    /// Every point of the segment lies within this of a centre on `C`.
    delta_c: f64,
    /// The tangent read there lies within this of that centre's.
    delta_t: f64,
    /// Unit gradients of the supports at the segment's ends, `[support][end]`.
    g: [[Vec3; 2]; 2],
    /// Lower bound on `sin φ = |g₁ × g₂|` at every centre the segment is
    /// within `delta_c` of.
    sin_lo: f64,
    /// The interpolated `mᵢ = (g₁·g₂) gᵢ − g₍₃₋ᵢ₎` lies within this of the
    /// true one at that centre.
    delta_m: f64,
    /// The interpolated `gᵢ` lies within this of the true one there.
    delta_g: [f64; 2],
    /// Bounds on the supports' gradient derivatives about the segment.
    first: [f64; 2],
}

/// Certify the segment `[c0, c1]` against `C` (Kantorovich), with the
/// tangent interpolation's error. `None` when the theorem's conditions are
/// not met.
fn certify(
    supports: &[Support; 2],
    c0: Point3,
    c1: Point3,
    t0: Vec3,
    t1: Vec3,
    radius: f64,
) -> Option<Certified> {
    let length = (c1 - c0).length();
    let mag = magnitude(c0).max(magnitude(c1));
    let mut ball = 0.0_f64;
    for _ in 0..3 {
        let mut residual = [0.0_f64; 2];
        let mut first = [0.0_f64; 2];
        let mut second = [0.0_f64; 2];
        let mut cosines = [0.0_f64; 2];
        let mut g = [[Vec3::new(0.0, 0.0, 0.0); 2]; 2];
        for (end, x) in [c0, c1].into_iter().enumerate() {
            let (s1, g1) = supports[0].eval(x)?;
            let (s2, g2) = supports[1].eval(x)?;
            cosines[end] = g1.dot(g2).abs();
            g[0][end] = g1;
            g[1][end] = g2;
            for (i, s) in [s1, s2].into_iter().enumerate() {
                let charge = 16.0 * f64::EPSILON * (mag + radius + supports[i].magnitude());
                residual[i] = residual[i].max((s - radius).abs() + charge);
            }
        }
        for i in 0..2 {
            let reach = supports[i].reach(c0)?.min(supports[i].reach(c1)?) - 0.5 * length - ball;
            if !(reach > 0.0) {
                return None;
            }
            let d = supports[i].derivatives(reach);
            first[i] = d.first;
            second[i] = d.second;
            residual[i] += d.first * length * length / 8.0;
        }
        let lipschitz = first[0].hypot(first[1]);
        let sigma = (1.0 - cosines[0])
            .max(0.0)
            .sqrt()
            .min((1.0 - cosines[1]).max(0.0).sqrt())
            - lipschitz * (0.5 * length + ball);
        if !(sigma > 0.0) {
            return None;
        }
        let beta = 1.0 / sigma;
        let eta = beta * residual[0].hypot(residual[1]);
        if beta * lipschitz * eta > 0.25 {
            return None;
        }
        let delta_c = 2.0 * eta;
        if delta_c > ball {
            ball = 1.25 * delta_c + f64::MIN_POSITIVE;
            continue;
        }
        let dn = first[0] + first[1];
        let d2n = second[0] + second[1] + 2.0 * first[0] * first[1];
        let m1 = 2.0 * dn / sigma;
        let m2 = 2.0 * d2n / sigma + 6.0 * dn * dn / (sigma * sigma);
        let rounding = 16.0 * f64::EPSILON;
        let quarter = length * length / 8.0;
        // `m = (g₁·g₂) g₁ − g₂`: `|Dm| ≤ 2 (F₁ + F₂)`,
        // `|D²m| ≤ 2 (S₁ + S₂) + 2 (F₁ + F₂)²`.
        let spread = first[0] + first[1];
        let bend = 2.0f64.mul_add(second[0] + second[1], 2.0 * spread * spread);
        return Some(Certified {
            c0,
            c1,
            t0,
            t1,
            delta_c,
            delta_t: length * length * m2 / 8.0 + m1 * delta_c + rounding,
            g,
            sin_lo: sigma,
            delta_m: quarter.mul_add(bend, 2.0 * spread * delta_c) + rounding,
            delta_g: [0, 1].map(|i| quarter.mul_add(second[i], first[i] * delta_c) + rounding),
            first,
        });
    }
    None
}

/// The certified centre segments a net may be compared with, each with
/// the polynomial `σ(u, s)` placing on it the centre each point is compared
/// with:
///
/// - the segment between the two end stations, the centre moving with the
///   row (`σ = s`);
/// - the same with each point matched to the centre whose plane it lies in
///   (`σ` fitted across the band, quadratic in the section parameter: a
///   section tilted off the plane square to the centre curve lies on the
///   characteristic circles of neighbouring centres, not its own row's), the
///   segment extended to hold every centre the fit reaches;
/// - either end's centre held constant (near a run-out tip, where the centre
///   curve's tangent turns fast, the tightest).
///
/// Each gives valid bounds; the fit only chooses which centre each point is
/// compared with. Empty when no centre is certified for the net.
fn candidates(
    net: &Net,
    ends: (Option<Station>, Option<Station>),
    supports: &[Support; 2],
    radius: f64,
) -> Vec<(Certified, Poly)> {
    let mut candidates: Vec<(Certified, Poly)> = Vec::with_capacity(4);
    if let (Some(a), Some(b)) = ends {
        if let Some(certified) = certify(supports, a.centre, b.centre, a.tangent, b.tangent, radius)
        {
            candidates.push((certified, Poly::linear_v(0.0, 1.0)));
        }
        if let Some(matched) = matched_centres(net, a, b, supports, radius) {
            candidates.push(matched);
        }
    }
    for station in [ends.0, ends.1].into_iter().flatten() {
        if let Some(certified) = constant(supports, station, radius) {
            candidates.push((certified, Poly::constant(0.0)));
        }
    }
    candidates
}

/// The point of the net at `(u, s)` (de Casteljau on the homogeneous net).
fn net_point(net: &Net, u: f64, s: f64) -> Option<Point3> {
    let along = |line: &[[f64; 4]], t: f64| -> [f64; 4] {
        let mut work = line.to_vec();
        for level in 1..work.len() {
            for k in 0..work.len() - level {
                for c in 0..4 {
                    work[k][c] = (1.0 - t).mul_add(work[k][c], t * work[k + 1][c]);
                }
            }
        }
        work[0]
    };
    let column: Vec<[f64; 4]> = net.points.iter().map(|row| along(row, s)).collect();
    let h = along(&column, u);
    (h[3] > 0.0).then(|| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
}

/// The centre matched to each point by the plane it lies in, as a segment
/// certificate and the polynomial `σ(u, s)` placing each point's centre on
/// that segment.
///
/// A band whose sections lean off the centre curve's normal planes (a fitted
/// band) holds each point in the plane of a centre some way along the curve
/// from its own row's station. That centre is solved on the curve for the
/// ends and middle of both end rows (the plane turns along the curve, so it
/// is found by moving the station, not read from the station's plane), the
/// segment runs between the extreme solved centres, and `σ` interpolates
/// their places on it, quadratic across the band and linear along it. Only
/// the choice of segment and `σ` comes from these samples: the bound
/// `patch_bound` proves for them holds at every point of the patch.
fn matched_centres(
    net: &Net,
    a: Station,
    b: Station,
    supports: &[Support; 2],
    radius: f64,
) -> Option<(Certified, Poly)> {
    // The centre on the curve whose normal plane holds `q`, from `station`.
    let matched = |q: Point3, station: Station| -> Option<Station> {
        let mut current = station;
        for _ in 0..MATCH_STEPS {
            let along = (q - current.centre).dot(current.tangent);
            if along.abs() <= f64::EPSILON * (radius + magnitude(q)) {
                break;
            }
            current = solve_centre(supports, current.centre + current.tangent * along, radius)?;
        }
        Some(current)
    };
    let mut centres = [[a; 2]; 3];
    for (row, u) in [0.0, 0.5, 1.0].into_iter().enumerate() {
        centres[row][0] = matched(net_point(net, u, 0.0)?, a)?;
        centres[row][1] = matched(net_point(net, u, 1.0)?, b)?;
    }
    // The extreme centres along the curve, read along its chord `[a, b]`.
    let direction = (b.centre - a.centre).normalize().ok()?;
    let place = |c: Point3| (c - a.centre).dot(direction);
    let all = centres.iter().flatten();
    let first = all
        .clone()
        .min_by(|p, q| place(p.centre).total_cmp(&place(q.centre)))?;
    let last = all.max_by(|p, q| place(p.centre).total_cmp(&place(q.centre)))?;
    let chord = last.centre - first.centre;
    let length2 = chord.dot(chord);
    if !(length2 > 0.0) || length2.sqrt() > 0.25 * radius {
        return None;
    }
    let tau = |c: Point3| (c - first.centre).dot(chord) / length2;
    // Quadratic interpolation through u = 0, ½, 1 in Bernstein form.
    let value = |row: usize, j: usize| tau(centres[row][j].centre);
    let middle = |j: usize| 2.0f64.mul_add(value(1, j), -0.5 * (value(0, j) + value(2, j)));
    let coef = [
        vec![value(0, 0), value(0, 1)],
        vec![middle(0), middle(1)],
        vec![value(2, 0), value(2, 1)],
    ];
    // The segment covers every coefficient, so `σ` stays on it.
    let low = coef.iter().flatten().copied().fold(0.0, f64::min);
    let high = coef.iter().flatten().copied().fold(1.0, f64::max);
    let span = high - low;
    if !(span > 0.0 && span <= 2.0) {
        return None;
    }
    let tangent = |x: Point3| -> Option<Vec3> {
        let (_, g1) = supports[0].eval(x)?;
        let (_, g2) = supports[1].eval(x)?;
        let t = g1.cross(g2).normalize().ok()?;
        Some(if t.dot(a.tangent) < 0.0 { -t } else { t })
    };
    let (x0, x1) = (first.centre + chord * low, first.centre + chord * high);
    let certified = certify(supports, x0, x1, tangent(x0)?, tangent(x1)?, radius)?;
    let sigma = Poly::from_rows(
        &coef
            .iter()
            .map(|row| row.iter().map(|t| (t - low) / span).collect())
            .collect::<Vec<Vec<f64>>>(),
    );
    Some((certified, sigma))
}

fn constant(supports: &[Support; 2], station: Station, radius: f64) -> Option<Certified> {
    certify(
        supports,
        station.centre,
        station.centre,
        station.tangent,
        station.tangent,
        radius,
    )
}

/// A net moved into the frame at a certified segment's first centre.
pub(super) struct Frame {
    w: Poly,
    /// `H − W o`: the homogeneous coordinates in the frame at `o = c₀`.
    x: [Poly; 3],
    /// `x − W σ (c₁ − c₀)`, that is `W (P − c(σ))`.
    d: [Poly; 3],
    w_min: f64,
    w_max: f64,
    /// The coordinates' error from the move and the splits.
    placement: f64,
}

fn frame(net: &Net, certified: &Certified, sigma: &Poly) -> Option<Frame> {
    let o = coords(certified.c0 - Point3::new(0.0, 0.0, 0.0));
    let rows: usize = net.points.len();
    let mut mag = magnitude(certified.c0);
    let (mut w_min, mut w_max) = (f64::INFINITY, 0.0_f64);
    let mut columns: [Vec<Vec<f64>>; 4] = Default::default();
    for (k, column) in columns.iter_mut().enumerate() {
        *column = (0..rows)
            .map(|i| {
                net.points[i]
                    .iter()
                    .map(|h| {
                        if k == 3 {
                            h[3]
                        } else {
                            h[3].mul_add(-o[k], h[k])
                        }
                    })
                    .collect()
            })
            .collect();
    }
    for h in net.points.iter().flatten() {
        w_min = w_min.min(h[3]);
        w_max = w_max.max(h[3]);
        for k in 0..3 {
            mag = mag.max((h[k] / h[3]).abs());
        }
    }
    if !(w_min > 0.0) {
        return None;
    }
    let w = Poly::from_rows(&columns[3]);
    let dc = coords(certified.c1 - certified.c0);
    let x = [0, 1, 2].map(|k| Poly::from_rows(&columns[k]));
    let d = [0, 1, 2].map(|k| x[k].add_scaled(&w.mul(sigma), -dc[k]));
    // The geometry moved into the frame and split `depth` times: each
    // coordinate within a few roundings per step of the net.
    let depth = f64::from(net.depth_section + net.depth_spine);
    Some(Frame {
        w,
        x,
        d,
        w_min,
        w_max,
        placement: 8.0 * (depth + 4.0) * f64::EPSILON * mag * (w_max / w_min),
    })
}

fn coords(v: Vec3) -> [f64; 3] {
    [v.x(), v.y(), v.z()]
}

/// The distance bound from the net to the blend's arcs at the certified
/// centres: to the full characteristic circles first, then to the arc
/// between the contacts.
fn patch_bound(net: &Net, certified: &Certified, sigma: &Poly, radius: f64) -> Option<(f64, f64)> {
    let f = frame(net, certified, sigma)?;
    let (t0, t1) = (coords(certified.t0), coords(certified.t1));
    let mut g = Poly::constant(0.0).add_scaled(&f.w.mul(&f.w), -(radius * radius));
    let mut h = Poly::constant(0.0);
    for k in 0..3 {
        g = g.add_scaled(&f.d[k].mul(&f.d[k]), 1.0);
        let tangent = Poly::constant(t0[k]).add_scaled(sigma, t1[k] - t0[k]);
        h = h.add_scaled(&f.d[k].mul(&tangent), 1.0);
    }
    let g_max = g.max_abs();
    let mut e = g_max / (f.w_min * f.w_min * radius);
    if e < radius {
        e = g_max / (f.w_min * f.w_min * (2.0 * radius - e));
    }
    let h_aff = h.max_abs() / f.w_min;
    let e_star = e + certified.delta_c + f.placement;
    if !(e_star < 0.5 * radius) {
        return None;
    }
    let h_star = h_aff + certified.delta_c + f.placement + (radius + e_star) * certified.delta_t;
    let full = h_star + e_star + h_star * h_star / (radius - e_star);
    full.is_finite()
        .then(|| (full, arc_bound(&f, certified, sigma, radius, full)))
}

/// The distance bound to the blend's arc `A(c)` (from contact `c − R g₁` to
/// contact `c − R g₂` the short way, `φ = ∠(g₁, g₂) < π`) given `full`, the
/// bound to the full circle `K(c)` at the same certified centre `c`.
///
/// The arc's directions from `c` are the wedge `{d : d·m₁ ≥ 0, d·m₂ ≥ 0}`,
/// `mᵢ = (g₁·g₂) gᵢ − g₍₃₋ᵢ₎` (length `sin φ`). The least of
/// `(P − c(σ))·m̃ᵢ(σ)` over the patch (Bernstein, `m̃` interpolated along the
/// segment) with the centre's, the interpolation's and the placement's
/// errors bounds how far `P` lies outside each side of the wedge, `aᵢ`
/// (a length, divided by `sin φ`'s lower bound). Where the two excesses
/// cannot meet behind the centre (`asin(a₁/ρ) + asin(a₂/ρ) < φ`, `ρ = R −
/// full` the least radius in the circle's plane), a point outside the
/// wedge lies within `a` of a side, near its contact, and so within
/// `√((full + a²/ρ)² + a²)` of it. A centre held constant (a short patch at
/// a run-out tip, where the wedge closes) also bounds the distance to the
/// contacts directly. Anything else is bounded by the circle's diameter.
fn arc_bound(f: &Frame, certified: &Certified, sigma: &Poly, radius: f64, full: f64) -> f64 {
    let mut best = full + 2.0 * radius;
    let rho = radius - full;
    if rho > 0.0 && certified.sin_lo > 0.0 {
        let mut slack = [0.0_f64; 2];
        for (i, slack) in slack.iter_mut().enumerate() {
            let m = |end: usize| {
                let (own, other) = (certified.g[i][end], certified.g[1 - i][end]);
                coords(own * own.dot(other) - other)
            };
            let (m0, m1) = (m(0), m(1));
            let mut dot = Poly::constant(0.0);
            for k in 0..3 {
                let mk = Poly::constant(m0[k]).add_scaled(sigma, m1[k] - m0[k]);
                dot = dot.add_scaled(&f.d[k].mul(&mk), 1.0);
            }
            let excess = (-dot.min_value()).max(0.0) / f.w_min;
            *slack = (radius + full)
                .mul_add(certified.delta_m, excess + certified.delta_c + f.placement)
                / certified.sin_lo;
        }
        let angle = |a: f64| (a / rho).min(1.0).asin();
        if angle(slack[0]) + angle(slack[1]) < certified.sin_lo.min(1.0).asin() {
            let a = slack[0].max(slack[1]);
            best = best.min((a * a).mul_add(1.0 / rho, full).hypot(a));
        }
    }
    if certified.c0 == certified.c1 {
        for i in 0..2 {
            let q = coords(certified.g[i][0] * (-radius));
            let mut square = Poly::constant(0.0);
            for k in 0..3 {
                let offset = f.x[k].add_scaled(&f.w, -q[k]);
                square = square.add_scaled(&offset.mul(&offset), 1.0);
            }
            let contact = square.max_value().max(0.0).sqrt() / f.w_min
                + certified.delta_c * radius.mul_add(certified.first[i], 1.0)
                + f.placement;
            best = best.min(contact);
        }
    }
    best
}

/// How far a net's poles move along the spine (within each row), how far
/// they lie from its first pole, and their largest coordinate.
fn extent(net: &Net) -> (f64, f64, f64) {
    let point = |h: [f64; 4]| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
    let (mut along, mut wide, mut mag) = (0.0_f64, 0.0_f64, 0.0_f64);
    let origin = point(net.points[0][0]);
    for row in &net.points {
        let first = point(row[0]);
        for &h in row {
            let p = point(h);
            mag = mag.max(magnitude(p));
            along = along.max((p - first).length());
            wide = wide.max((p - origin).length());
        }
    }
    (along, wide, mag)
}

/// Split a net in half along the section (`true`) or the spine.
fn split(net: &Net, section: bool, parent: f64, stalls: u32) -> [Net; 2] {
    let rows = net.points.len();
    let cols = net.points[0].len();
    let half = |a: [f64; 4], b: [f64; 4]| -> [f64; 4] {
        [
            0.5 * (a[0] + b[0]),
            0.5 * (a[1] + b[1]),
            0.5 * (a[2] + b[2]),
            0.5 * (a[3] + b[3]),
        ]
    };
    // de Casteljau at one half on a line of control points.
    let casteljau = |line: Vec<[f64; 4]>| -> (Vec<[f64; 4]>, Vec<[f64; 4]>) {
        let n = line.len();
        let mut left = Vec::with_capacity(n);
        let mut right = vec![[0.0; 4]; n];
        let mut work = line;
        for level in 0..n {
            left.push(work[0]);
            right[n - 1 - level] = work[n - 1 - level];
            for k in 0..n - 1 - level {
                work[k] = half(work[k], work[k + 1]);
            }
        }
        (left, right)
    };
    let mut first = net.clone();
    let mut second = net.clone();
    first.parent = parent;
    second.parent = parent;
    first.stalls = stalls;
    second.stalls = stalls;
    if section {
        first.depth_section += 1;
        second.depth_section += 1;
        let mid = net.section.0.midpoint(net.section.1);
        first.section = (net.section.0, mid);
        second.section = (mid, net.section.1);
        for j in 0..cols {
            let line: Vec<[f64; 4]> = (0..rows).map(|i| net.points[i][j]).collect();
            let (left, right) = casteljau(line);
            for i in 0..rows {
                first.points[i][j] = left[i];
                second.points[i][j] = right[i];
            }
        }
    } else {
        first.depth_spine += 1;
        second.depth_spine += 1;
        let mid = net.spine.0.midpoint(net.spine.1);
        first.spine = (net.spine.0, mid);
        second.spine = (mid, net.spine.1);
        for i in 0..rows {
            let (left, right) = casteljau(net.points[i].clone());
            first.points[i] = left;
            second.points[i] = right;
        }
    }
    [first, second]
}

mod cylinder_proof {
    //! The edit validates on private copies and the browser reconstructs the
    //! same STEP solid for history replay. Each copy has a new cache identity.
    //! Reuse only the geometric proof, after finding the current supports again.
    //! No face handle, group membership or edit authorization comes from here.

    use std::cell::RefCell;
    use std::collections::VecDeque;

    use super::{Band, BlendFaceReading, Carrier, FaceId};

    thread_local! {
        static PROOFS: RefCell<VecDeque<(Vec<u64>, BlendFaceReading)>> = const { RefCell::new(VecDeque::new()) };
    }

    /// Key all inputs to the whole-domain proof bit for bit, including the
    /// orientation and order of the two cylinders. Only small regular nets are
    /// eligible. Four 4096-pole nets plus their knots occupy under 1 MiB.
    pub(super) fn key(band: &Band<'_>, reversed: bool, radius: f64) -> Option<Vec<u64>> {
        let s = band.surface;
        let rows = s.control_points().len();
        let cols = s.control_points().first()?.len();
        if cols == 0
            || rows > 4096 / cols
            || s.weights().len() != rows
            || s.knots_u().len() > 4096
            || s.knots_v().len() > 4096
        {
            return None;
        }
        let mut bits = vec![
            u64::from(reversed),
            u64::from(band.layout.section_is_u),
            radius.to_bits(),
            s.degree_u() as u64,
            s.degree_v() as u64,
            rows as u64,
            cols as u64,
            s.knots_u().len() as u64,
            s.knots_v().len() as u64,
        ];
        for support in band.layout.supports {
            let Carrier::Cylinder {
                origin,
                axis,
                radius,
            } = support.carrier
            else {
                return None;
            };
            bits.extend(
                [
                    origin.x(),
                    origin.y(),
                    origin.z(),
                    axis.x(),
                    axis.y(),
                    axis.z(),
                    radius,
                    support.sign,
                ]
                .map(f64::to_bits),
            );
        }
        bits.extend(s.knots_u().iter().chain(s.knots_v()).map(|v| v.to_bits()));
        for (points, weights) in s.control_points().iter().zip(s.weights()) {
            if points.len() != cols || weights.len() != cols {
                return None;
            }
            for (p, w) in points.iter().zip(weights) {
                bits.extend([p.x(), p.y(), p.z(), *w].map(f64::to_bits));
            }
        }
        Some(bits)
    }

    pub(super) fn find(
        key: &[u64],
        face: FaceId,
        supports: &[Vec<FaceId>; 2],
    ) -> Option<BlendFaceReading> {
        PROOFS.with_borrow(|entries| {
            let (_, reading) = entries.iter().find(|(k, _)| k == key)?;
            Some(BlendFaceReading {
                face,
                supports: supports.clone(),
                ..reading.clone()
            })
        })
    }

    pub(super) fn remember(key: Vec<u64>, reading: &BlendFaceReading) {
        PROOFS.with_borrow_mut(|entries| {
            if entries.len() == 4 {
                entries.pop_front();
            }
            entries.push_back((
                key,
                BlendFaceReading {
                    supports: [vec![], vec![]],
                    ..reading.clone()
                },
            ));
        });
    }
}
