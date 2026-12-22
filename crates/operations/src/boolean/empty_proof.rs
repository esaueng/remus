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
//! as tangent and selects no face too. It is returned as empty only when
//!
//! - the operation is an intersection or a cut (a fuse always keeps faces);
//! - the section handling left nothing out ([`SectionDropScope`] records no
//!   dropped chain, uncertified chart, unrescued partition, thin cap lens or
//!   certified crossing), so the classification ran on the complete section
//!   set; and
//! - a certificate read from the operands' carriers and edges alone agrees
//!   (see `separation`): for an intersection, a plane (or a torus's hole, or
//!   a spherical cavity) leaves the operands' interiors meeting by no more
//!   than the rounding of the reading; for a cut, the blank lies inside a
//!   convex polyhedral tool but for that rounding. Each charges the stored
//!   boundary's measured deviation from its carriers. Shared material past
//!   the rounding, however thin, is never read as a contact.
//!
//! Anything else keeps its refusal, and the certificates are native only, so
//! the browser kernel refuses these as before.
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
/// module documentation).
pub(super) fn confirms_empty(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    error: &AlgoError,
    drops: &SectionDropScope,
    tol: Tolerance,
) -> bool {
    error.is_empty_selection()
        && section_set_complete(drops)
        && certified_empty(topo, op, a, b, tol)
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
    if confirms_empty(topo, op, a, b, &error, drops, Tolerance::new()) {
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
