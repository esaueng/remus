//! Delete a set of faces from a solid and close the gap from the faces
//! around it.
//!
//! [`delete_faces`] removes any set of faces of a solid's outer shell (a
//! slot, a pocket, a hole, a boss, a blend group) and grows the kept faces
//! around them until they close the solid again. It needs no history: the
//! faces may come from an import.
//!
//! The closure is tried first, then the specialised routes, each in its own
//! transaction. When the selection consumes an inner NURBS wire or opens
//! a notch on a spline/plane seam, only the closure can certify the
//! exposed patch and its refusal is final.
//!
//! 1. [`DeleteRoute::Closure`]: the general closure of analytic kept faces
//!    (planes, cylinders, cones, spheres and tori; see the `closure`
//!    module): wound vertices slide along their kept edges' carriers to the
//!    next kept carrier, new edges are arcs of the exact curves where two
//!    kept carriers meet, kept faces of one carrier on either side of the
//!    gap merge across it, and every ambiguity is refused rather than
//!    resolved by choice. A NURBS graph can recover a whole inner trim
//!    or a notch on a straight or smooth spline boundary. Other NURBS extensions
//!    and intersections without a closed form here are refused.
//! 2. [`DeleteRoute::BlendCluster`]: the selection is exactly a recognized
//!    blend group, or a dependency-closed part of one, removed to its sharp
//!    parent (curved supports included).
//! 3. [`DeleteRoute::RemoveBlends`]: the selection is exactly one connected
//!    group of analytic blend bands.
//! 4. [`DeleteRoute::Defeature`]: the corner-extension and capping heal of
//!    [`crate::defeature`].
//!
//! Every route's result passes the same checks (see the `checks` module):
//! both validators, a closed manifold mesh, the volume change the wound
//! edges call for, and no edge through the interior of a kept face whose
//! carrier it crosses. When every
//! route declines, the closure's typed refusal is returned (with the other
//! routes' reasons in its detail where it names an unsupported neighbour),
//! and the arena is as it was.
//!
//! The selection may hold several edge-connected components: each leaves
//! its own wound loops and the closure reads them together. Faces of inner
//! (cavity) shells cannot be selected.
//!
//! Tier: core (it edits the live session's solids and records their
//! evolution).

mod carrier;
mod checks;
mod closure;
#[cfg(test)]
mod tests;
mod witness;

use remus_math::compact_sort::CollectBTreeSet;
use std::collections::BTreeSet;

use remus_topology::Topology;
use remus_topology::face::FaceId;
use remus_topology::journal::EntityKey;
use remus_topology::solid::SolidId;
use remus_topology::transaction::run_transacted;

use crate::OperationsError;
pub use crate::error_payloads::DeleteFacesError;
use crate::evolution::EvolutionMap;
pub use witness::WitnessVerdict;

/// The route that built a face-set delete's result.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DeleteRoute {
    /// Closure on analytic carriers or certified NURBS patches.
    Closure,
    /// Removal of a recognized blend group (or a dependency-closed part of
    /// one) to its sharp parent.
    BlendCluster,
    /// Removal of one connected group of analytic blend bands.
    RemoveBlends,
    /// The corner-extension and capping heal.
    Defeature,
}

impl DeleteRoute {
    /// Stable lowercase name.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Closure => "closure",
            Self::BlendCluster => "blend_cluster",
            Self::RemoveBlends => "remove_blends",
            Self::Defeature => "defeature",
        }
    }
}

/// The result of [`delete_faces`].
#[derive(Debug, Clone)]
pub struct DeleteFacesResult {
    /// The new solid. The source solid is left in the arena unchanged.
    pub solid: SolidId,
    /// Face history: kept faces `modified` into the result face they became
    /// (faces merged across the gap all name the one merged face), deleted
    /// faces `deleted`.
    pub evolution: EvolutionMap,
    /// Edge and vertex history over the source solid: each source edge or
    /// vertex and the result entity it became, or `None` when the delete
    /// consumed it. Sorted by source.
    pub boundary_history: Vec<(EntityKey, Option<EntityKey>)>,
    /// The route that built the result.
    pub route: DeleteRoute,
    /// What the independent witness made of a closure result
    /// ([`WitnessVerdict::NotRun`] on the other routes).
    pub witness: WitnessVerdict,
}

/// What the closure hands back before its checks.
pub(crate) struct Closed {
    pub(crate) solid: SolidId,
    pub(crate) evolution: EvolutionMap,
    pub(crate) boundary_history: Vec<(EntityKey, Option<EntityKey>)>,
}

/// Delete `faces` from `solid` and close the gap from the kept faces around
/// them.
///
/// # Errors
///
/// [`DeleteFacesError::InvalidSelection`] for an empty selection, a face
/// that is not on the solid's outer shell (a cavity face included), or a
/// selection of every face; otherwise the closure's refusal when no route
/// builds a result that passes the checks
/// ([`DeleteFacesError::AmbiguousClosure`],
/// [`DeleteFacesError::UnsupportedNeighbour`],
/// [`DeleteFacesError::BlendConsumedFace`] or
/// [`DeleteFacesError::CheckFailed`]). The arena is unchanged on error.
pub fn delete_faces(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
) -> Result<DeleteFacesResult, OperationsError> {
    let _span = crate::performance::span("delete_faces");
    let selected = validate_selection(topo, solid, faces)?;
    // Edge classification can intersect a ray with any source face,
    // including a hidden span, before the closure checks the graph.
    for face in remus_topology::explorer::solid_faces(topo, solid)? {
        if let remus_topology::face::FaceSurface::Nurbs(s) = topo.face(face)?.surface() {
            let scale = s.max_weight();
            if s.weights()
                .iter()
                .flatten()
                .any(|w| !(w / scale).is_normal())
            {
                let detail = "NURBS weights underflow during first-order evaluation";
                if selected.contains(&face) {
                    return Err(invalid(format!("face {}: {detail}", face.index())));
                }
                return Err(DeleteFacesError::UnsupportedNeighbour {
                    face: face.index(),
                    surface: "NURBS",
                    detail: detail.into(),
                }
                .into());
            }
        }
    }
    let expected = checks::expected_change(topo, solid, &selected);

    let closure = run_transacted(topo, |topo| {
        let closed = close(topo, solid, &selected)?;
        checks::check(topo, solid, closed.solid, expected, "closure")?;
        let verdict = witness::judge(
            topo,
            solid,
            &selected,
            closed.solid,
            &closed.boundary_history,
            expected,
        )?;
        Ok::<_, OperationsError>((closed, verdict))
    });
    let closure_error = match closure {
        Ok((closed, witness)) => {
            return Ok(DeleteFacesResult {
                solid: closed.solid,
                evolution: closed.evolution,
                boundary_history: closed.boundary_history,
                route: DeleteRoute::Closure,
                witness,
            });
        }
        Err(error) => error,
    };

    // A fallback can also close a rim, but it cannot prove
    // the previously hidden spline patch is clear of the rest of the body.
    if closure::requires_certified_trim(topo, solid, &selected)? {
        return Err(closure_error);
    }
    let mut declined: Vec<String> = Vec::new();
    for route in [
        DeleteRoute::BlendCluster,
        DeleteRoute::RemoveBlends,
        DeleteRoute::Defeature,
    ] {
        let attempt = run_transacted(topo, |topo| {
            let result = run_route(topo, solid, &selected, route)?;
            checks::check(topo, solid, result.solid, expected, route.as_str())?;
            Ok::<_, OperationsError>(result)
        });
        match attempt {
            Ok(result) => return Ok(result),
            Err(error) => declined.push(format!("{}: {error}", route.as_str())),
        }
    }
    Err(with_fallbacks(closure_error, &declined))
}

/// A test's stand-in for the closure: builds a body from the source.
#[cfg(test)]
type Substitute = Box<dyn Fn(&mut Topology, SolidId) -> Result<SolidId, OperationsError>>;

#[cfg(test)]
thread_local! {
    /// Test seam: a body standing in for the closure's result, built from
    /// the source, as a closure that took a wrong branch would build it.
    static SUBSTITUTE: std::cell::RefCell<Option<Substitute>> = std::cell::RefCell::new(None);
}

/// The closure, or under the test seam its stand-in.
fn close(
    topo: &mut Topology,
    solid: SolidId,
    selected: &BTreeSet<FaceId>,
) -> Result<Closed, OperationsError> {
    let closed = closure::close(topo, solid, selected)?;
    #[cfg(test)]
    {
        let substitute = SUBSTITUTE.with(|s| s.borrow_mut().take());
        if let Some(build) = substitute {
            let solid = build(topo, solid)?;
            return Ok(Closed { solid, ..closed });
        }
    }
    Ok(closed)
}

/// Add the other routes' reasons to a refusal that names an unsupported
/// neighbour, which is where they explain the most.
fn with_fallbacks(error: OperationsError, declined: &[String]) -> OperationsError {
    match error {
        OperationsError::DeleteFaces(DeleteFacesError::UnsupportedNeighbour {
            face,
            surface,
            detail,
        }) => {
            let mut detail = detail;
            if !declined.is_empty() {
                if !detail.is_empty() {
                    detail.push_str("; ");
                }
                detail.push_str("other routes declined (");
                detail.push_str(&declined.join("; "));
                detail.push(')');
            }
            DeleteFacesError::UnsupportedNeighbour {
                face,
                surface,
                detail,
            }
            .into()
        }
        other => other,
    }
}

fn invalid(reason: impl Into<String>) -> OperationsError {
    DeleteFacesError::InvalidSelection {
        reason: reason.into(),
    }
    .into()
}

fn validate_selection(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
) -> Result<BTreeSet<FaceId>, OperationsError> {
    if faces.is_empty() {
        return Err(invalid("no faces selected"));
    }
    let data = topo.solid(solid)?;
    let outer: BTreeSet<FaceId> = topo
        .shell(data.outer_shell())?
        .faces()
        .iter()
        .copied()
        .collect_btree_set();
    let mut cavity: BTreeSet<FaceId> = BTreeSet::new();
    for &shell in data.inner_shells() {
        cavity.extend(topo.shell(shell)?.faces().iter().copied());
    }
    let selected: BTreeSet<FaceId> = faces.iter().copied().collect_btree_set();
    for face in &selected {
        if cavity.contains(face) {
            return Err(invalid(format!(
                "face {} bounds a cavity of the solid; only outer faces can be deleted",
                face.index()
            )));
        }
        if !outer.contains(face) {
            return Err(invalid(format!(
                "face {} is not a face of solid {}",
                face.index(),
                solid.index()
            )));
        }
    }
    if selected.len() == outer.len() {
        return Err(invalid("the selection holds every face of the solid"));
    }
    Ok(selected)
}

fn decline(route: DeleteRoute, reason: impl Into<String>) -> OperationsError {
    DeleteFacesError::CheckFailed {
        route: route.as_str(),
        reason: reason.into(),
    }
    .into()
}

/// Run one of the specialised routes, declining when it would delete other
/// faces than the selection.
fn run_route(
    topo: &mut Topology,
    solid: SolidId,
    selected: &BTreeSet<FaceId>,
    route: DeleteRoute,
) -> Result<DeleteFacesResult, OperationsError> {
    let faces: Vec<FaceId> = selected.iter().copied().collect();
    let wanted: BTreeSet<usize> = selected.iter().map(|f| f.index()).collect_btree_set();
    match route {
        DeleteRoute::Closure => Err(decline(route, "not a fallback route")),
        DeleteRoute::BlendCluster => {
            let seed = faces[0];
            let cluster = crate::blend_cluster::recognize_blend_cluster(topo, solid, seed)?;
            let mut members = Vec::new();
            let mut covered: BTreeSet<FaceId> = BTreeSet::new();
            for (index, member) in cluster.members.iter().enumerate() {
                let inside = member.faces.iter().filter(|f| selected.contains(f)).count();
                if inside == member.faces.len() {
                    members.push(index);
                    covered.extend(member.faces.iter().copied());
                } else if inside != 0 {
                    return Err(decline(
                        route,
                        "the selection splits a blend member's faces",
                    ));
                }
            }
            if covered != *selected {
                return Err(decline(
                    route,
                    "the selection is not made of blend members of one group",
                ));
            }
            let restoration = if members.len() == cluster.members.len() {
                crate::blend_cluster::remove_blend_cluster(topo, solid, &cluster)?
            } else {
                crate::blend_cluster::remove_blend_members(topo, solid, &cluster, &members)?
            };
            Ok(DeleteFacesResult {
                solid: restoration.solid,
                evolution: restoration.evolution,
                boundary_history: restoration.boundary_history,
                route,
                witness: WitnessVerdict::NotRun,
            })
        }
        DeleteRoute::RemoveBlends => {
            let removed = crate::remove_blends::remove_blends(topo, solid, &faces)?;
            let deleted: BTreeSet<usize> = removed
                .evolution
                .deleted
                .iter()
                .copied()
                .collect_btree_set();
            if deleted != wanted {
                return Err(decline(
                    route,
                    "the blend group is larger than the selection",
                ));
            }
            Ok(DeleteFacesResult {
                solid: removed.solid,
                evolution: removed.evolution,
                boundary_history: removed.boundary_history,
                route,
                witness: WitnessVerdict::NotRun,
            })
        }
        DeleteRoute::Defeature => {
            let (outcome, evolution) =
                crate::defeature::defeature_with_history(topo, solid, &faces)?;
            let deleted: BTreeSet<usize> = evolution.deleted.iter().copied().collect_btree_set();
            if deleted != wanted {
                return Err(decline(
                    route,
                    "the heal deleted other faces than the selection",
                ));
            }
            Ok(DeleteFacesResult {
                solid: outcome.solid,
                evolution,
                boundary_history: outcome.boundary_history.unwrap_or_default(),
                route,
                witness: WitnessVerdict::NotRun,
            })
        }
    }
}
