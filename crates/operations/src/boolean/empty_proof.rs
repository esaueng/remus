//! Confirming the empty result of a boolean whose face classification kept
//! no face.
//!
//! When the GFA classifies every split face of an intersection outside the
//! other operand, or every face of a cut's blank inside its tool, it selects
//! no face and shell assembly fails with
//! [`remus_algo::error::NO_FACES_SELECTED`]. For operands that only touch
//! (spheres at a point, cylinders end to end, a rod lying on a block) or lie
//! apart after a move, and for a blank inside its tool, that reading is the
//! answer: the result is empty. A selection that kept nothing proves
//! nothing on its own, though: a ball sunk `1e-6` into a box face is read
//! as tangent and selects no face too. It is returned as empty only when the
//! operation is an intersection or a cut (a fuse always keeps faces), and
//! one of two proofs, read from the operands alone, agrees.
//!
//! **A contact, or a plane between the operands.** The section handling left
//! nothing out ([`SectionDropScope`] records no dropped chain, uncertified
//! chart, unrescued partition, thin cap lens or certified crossing), so the
//! classification ran on the complete section set, and a certificate leaves
//! the operands no more shared material than the rounding of the reading:
//!
//! - for an intersection, a plane (or a torus's hole, or a spherical cavity)
//!   lies between them (see `separation`), or one fills a gap of the other
//!   without entering it, like a key its own pocket (see
//!   `separation::contact`);
//! - for a cut, the blank lies inside a convex polyhedral tool, or inside a
//!   convex tool of planar, cylindrical, conical and spherical faces, which
//!   it may touch.
//!
//! **Boundaries apart.** The operands' boundaries are proven apart by more
//! than the linear tolerance, every tolerance they state and the rounding,
//! and points of each are decided against the other (see [`clear`]). This
//! proof needs no complete section set: it reads nothing of the sections, or
//! of anything else the boolean computed. Two solids whose boundaries are
//! apart share nothing or are nested, whatever the sections said, and the
//! decided points tell which. It runs last, for it takes the most work; that
//! work is bounded, and ends when the caller cancels.
//!
//! Shared material past the rounding, however thin, is never read as a
//! contact. Each proof charges how far the stored boundary was measured to
//! lie off its carriers, and how far that lets the carriers' own corners lie
//! from the stored ones. A distance says nothing of the second without the
//! angle the carriers meet at: `1e-10`, less than coordinates `1e4` from the
//! origin round to in a reading, moves the rim of a cone `1e-4` high by
//! `2e-6`. No proof passes over such a distance as rounding:
//!
//! - planes' corners are charged the distances over the volume the planes'
//!   normals span, both read exactly (`separation::plane_junctions`), in
//!   every certificate. The supports `generator` reads of polyhedra do so
//!   too, or read heights that the level plane of a cap alone fixes;
//! - corners of cylinder, cone, sphere and torus faces are charged the
//!   distances over the least sine, or volume, certified along the whole edge
//!   (`separation::junction`): by the two certificates of `separation` that
//!   confirm a contact, by both of `separation::contact`, and by [`clear`].
//!   Of a sphere or torus, the hulls of the first hold the whole carrier, on
//!   which any corner it makes lies;
//! - smooth joints have no corner. They are charged the distances and the
//!   whole turn between the carriers over the size of the part, so nothing
//!   small is left out there;
//! - where no angle is certified nothing is charged, and nothing proven.
//!
//! The shortcuts to an empty result the plain boolean takes before the
//! engine runs read the stored boundary alone. They are held to the same
//! corners (`separation::corners_stay_within`), but for solids with spline
//! faces, which nothing certifies and which they take at their boundary.
//!
//! Anything else keeps its refusal, and the certificates are native only, so
//! the browser kernel refuses these as before.
#[cfg(not(target_arch = "wasm32"))]
mod clear;
#[cfg(not(target_arch = "wasm32"))]
pub(super) mod generator;

use remus_algo::error::AlgoError;
use remus_algo::gfa::SectionDropScope;
use remus_math::tolerance::Tolerance;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

use super::BooleanOp;

/// The largest rounding a certificate may allow as a contact, as a fraction
/// of the linear tolerance: past it the configuration lies so far from the
/// origin that its coordinates' spacing could hide material the tolerance
/// must see, and nothing is certified.
#[cfg_attr(target_arch = "wasm32", allow(dead_code))]
const ENVELOPE: f64 = 1.0 / 16.0;

/// Whether `error`, from the GFA run of `op` on `a` and `b` whose section
/// handling `drops` recorded, reads as a confirmed empty result (see the
/// module documentation). `stop` ends the longer proofs early.
#[allow(clippy::too_many_arguments)]
pub(super) fn confirms_empty(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    error: &AlgoError,
    drops: &SectionDropScope,
    tol: Tolerance,
    stop: &dyn Fn() -> bool,
) -> bool {
    error.is_empty_selection()
        && ((section_set_complete(drops)
            && (certified_empty(topo, op, a, b, tol)
                || touching_and_empty(topo, op, a, b, tol, stop)))
            || clear_and_empty(topo, op, a, b, tol, stop))
}

/// The error a history-returning route reports for `error`: the empty
/// result when [`confirms_empty`] holds, `error` itself otherwise.
pub fn empty_or_error(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    error: AlgoError,
    drops: &SectionDropScope,
) -> crate::OperationsError {
    if confirms_empty(topo, op, a, b, &error, drops, Tolerance::new(), &|| false) {
        crate::OperationsError::EmptyResult {
            reason: empty_reason(op),
        }
    } else {
        crate::OperationsError::Algo(error)
    }
}

/// The reason an [`crate::OperationsError::EmptyResult`] states for a
/// confirmed empty `op`.
pub(super) fn empty_reason(op: BooleanOp) -> String {
    match op {
        BooleanOp::Cut => "Cut is empty: the blank lies inside the tool".into(),
        _ => format!("{op:?} is empty: the operands share no material"),
    }
}

/// Whether the section handling of one GFA run left nothing out.
fn section_set_complete(drops: &SectionDropScope) -> bool {
    drops.dropped() == 0
        && drops.uncertified_charts() == 0
        && drops.uncertified_rescues() == 0
        && drops.unrescued_partitions() == 0
        && drops.thin_cap_lenses() == 0
        && drops.certified_crossings() == 0
        && !drops.certified_crossing_unprobed()
}

/// Whether the operands' carriers certify `op` of them empty.
#[cfg(not(target_arch = "wasm32"))]
fn certified_empty(topo: &Topology, op: BooleanOp, a: SolidId, b: SolidId, tol: Tolerance) -> bool {
    let envelope = ENVELOPE * tol.linear;
    match op {
        BooleanOp::Intersect => {
            super::separation::interiors_meet_within_rounding(topo, a, b, envelope)
                && !generator::crosses_coordinate_face(topo, a, b, tol)
        }
        BooleanOp::Cut => super::separation::inside_within_rounding(topo, a, b, envelope),
        BooleanOp::Fuse => false,
    }
}

#[cfg(target_arch = "wasm32")]
const fn certified_empty(
    _topo: &Topology,
    _op: BooleanOp,
    _a: SolidId,
    _b: SolidId,
    _tol: Tolerance,
) -> bool {
    false
}

/// Whether the operands are certified to touch and share no more than the
/// rounding that placed them (see `separation::contact`).
#[cfg(not(target_arch = "wasm32"))]
fn touching_and_empty(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    tol: Tolerance,
    stop: &dyn Fn() -> bool,
) -> bool {
    use super::separation::{fills_a_gap, inside_convex_tool};
    let outside = |topo: &Topology, solid: SolidId, p| {
        clear::holds(topo, solid, p, tol.linear, stop) == Some(false)
    };
    match op {
        BooleanOp::Intersect => {
            [(a, b), (b, a)]
                .into_iter()
                .any(|(plug, body)| fills_a_gap(topo, plug, body, tol.linear, &outside))
                && !generator::crosses_coordinate_face(topo, a, b, tol)
        }
        BooleanOp::Cut => inside_convex_tool(topo, a, b, tol.linear),
        BooleanOp::Fuse => false,
    }
}

#[cfg(target_arch = "wasm32")]
fn touching_and_empty(
    _topo: &Topology,
    _op: BooleanOp,
    _a: SolidId,
    _b: SolidId,
    _tol: Tolerance,
    _stop: &dyn Fn() -> bool,
) -> bool {
    false
}

/// Whether the operands' boundaries are proven apart, in a way that leaves
/// `op` empty (see [`clear`]).
#[cfg(not(target_arch = "wasm32"))]
fn clear_and_empty(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    tol: Tolerance,
    stop: &dyn Fn() -> bool,
) -> bool {
    let empty = match op {
        BooleanOp::Intersect => clear::Relation::Apart,
        BooleanOp::Cut => clear::Relation::Inside,
        BooleanOp::Fuse => return false,
    };
    a != b && clear::relation(topo, a, b, tol.linear, stop) == Some(empty)
}

#[cfg(target_arch = "wasm32")]
fn clear_and_empty(
    _topo: &Topology,
    _op: BooleanOp,
    _a: SolidId,
    _b: SolidId,
    _tol: Tolerance,
    _stop: &dyn Fn() -> bool,
) -> bool {
    false
}
