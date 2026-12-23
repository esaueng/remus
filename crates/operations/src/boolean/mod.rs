// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Boolean operations on solids: fuse, cut, and intersect.
//!
//! Uses the GFA pipeline (`remus_algo::gfa`) as the primary boolean engine,
//! with mesh boolean (co-refinement) as a fallback when GFA fails or produces
//! invalid results.

pub mod assembly;
#[cfg(not(target_arch = "wasm32"))]
mod box_fuse;
mod cap_regions;
mod component_pairs;
#[cfg(not(target_arch = "wasm32"))]
mod crossing;
mod edge_carriers;
pub(crate) mod empty_proof;
mod fallback_rulings;
#[cfg(not(target_arch = "wasm32"))]
pub(crate) mod interference;
mod local_cut;
mod material_witness;
mod nary;
mod operand_extent;
#[cfg(not(target_arch = "wasm32"))]
mod polar;
mod separation;
mod store_local;
mod tangent_contact;
mod touching;
mod types;
pub(crate) use assembly::{
    BoundaryCurveOverride, RewiredOuters, WireSpan, assemble_solid_mixed,
    assemble_solid_mixed_rewired, assemble_solid_mixed_with_history,
    assemble_solid_mixed_with_history_and_curves,
};
use assembly::{
    validate_boolean_result, validate_boolean_result_with_tolerance, validate_disjoint_lumps_result,
};
pub use nary::{
    NaryFuseRegion, NaryFuseResult, OperandDisposition, fuse_body_regions, fuse_regions,
};
pub use remus_algo::error::NaryFuseRefusal;
pub use remus_algo::gfa::{EdgeEvent, EntityEvolution, VertexEvent};
use remus_math::compact_sort::CompactSort;
pub(crate) use remus_topology::sphere_trim::circular_sphere_equator_partition;
pub use store_local::{set_thread_store_local_cuts, thread_store_local_cuts_enabled};
pub use types::{BooleanOp, BooleanOptions, FaceSpec};

/// Exact cellular boolean output: a Compound plus per-region construction
/// history in the same stable order as the Compound's solid list.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BooleanRegionsResult {
    /// Compound containing one independently valid solid per result region.
    pub compound: remus_topology::compound::CompoundId,
    /// Per-region provenance, ordered like `compound.solids()`.
    pub regions: Vec<remus_algo::gfa::BooleanRegion>,
}

/// Which side of a solid a sheet trim retains.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SheetTrimMode {
    /// Retain sheet patches classified inside the solid.
    KeepInside,
    /// Retain sheet patches classified outside the solid.
    KeepOutside,
}

/// Oriented side of a sheet retained by a sheet-by-sheet trim.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SheetSide {
    /// The side the tool sheet's effective face normal points toward.
    Positive,
    /// The side opposite the tool sheet's effective face normal.
    Negative,
}

/// The two new sheets returned by a mutual trim.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MutualSheetTrim {
    /// Sheet A trimmed by the selected side of sheet B.
    pub sheet_a: remus_topology::shell::ShellId,
    /// Sheet B trimmed by the selected side of sheet A.
    pub sheet_b: remus_topology::shell::ShellId,
}

/// Trim a first-class sheet body against a solid.
///
/// The sheet participates as a GFA face set, not as a volume. Its split face
/// patches are classified against `solid`, selected according to `mode`, and
/// returned as a new validated sheet body. Coincident patches currently fail
/// closed because their keep-side semantics are not yet qualified.
///
/// # Errors
///
/// Returns a typed unsupported error for non-sheet, coincident, or empty-result
/// configurations. A result that fails the sheet validation profile is rolled
/// back with [`crate::OperationsError::BodyValidationFailed`].
pub fn trim_sheet_by_solid(
    topo: &mut Topology,
    sheet: remus_topology::shell::ShellId,
    solid: SolidId,
    mode: SheetTrimMode,
) -> Result<remus_topology::shell::ShellId, crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let result = remus_algo::gfa::trim_sheet_by_solid(
            topo,
            sheet,
            solid,
            mode == SheetTrimMode::KeepInside,
        )?;
        let report = remus_check::validate::validate_sheet_body(
            topo,
            result,
            &remus_check::validate::ValidateOptions::default(),
        )?;
        if !report.is_valid() {
            return Err(crate::OperationsError::BodyValidationFailed {
                body_class: remus_topology::BodyClass::Sheet.as_str(),
                error_count: report.error_count(),
            });
        }
        Ok(result)
    })
}

/// Mutually trim two first-class sheets by their oriented material sides.
///
/// The currently qualified exact subset is a transversal pair of single-face
/// planar sheets. Each input is split by the other, and both selected face
/// sets are returned as new validation-gated Sheet bodies.
///
/// # Errors
///
/// Returns a typed unsupported error outside the qualified subset. Either
/// invalid output rolls the whole two-result operation back.
pub fn mutual_trim_sheets(
    topo: &mut Topology,
    sheet_a: remus_topology::shell::ShellId,
    sheet_b: remus_topology::shell::ShellId,
    keep_a: SheetSide,
    keep_b: SheetSide,
) -> Result<MutualSheetTrim, crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let (result_a, result_b) = remus_algo::gfa::mutual_trim_sheets(
            topo,
            sheet_a,
            sheet_b,
            keep_a == SheetSide::Positive,
            keep_b == SheetSide::Positive,
        )?;
        for result in [result_a, result_b] {
            let report = remus_check::validate::validate_sheet_body(
                topo,
                result,
                &remus_check::validate::ValidateOptions::default(),
            )?;
            if !report.is_valid() {
                return Err(crate::OperationsError::BodyValidationFailed {
                    body_class: remus_topology::BodyClass::Sheet.as_str(),
                    error_count: report.error_count(),
                });
            }
        }
        Ok(MutualSheetTrim {
            sheet_a: result_a,
            sheet_b: result_b,
        })
    })
}

/// Trim one first-class sheet by an oriented side of another sheet.
///
/// Unlike [`mutual_trim_sheets`], only `target` must be divided by the finite
/// intersection. This composes for boundary-by-boundary surface modeling.
///
/// # Errors
///
/// Returns a typed unsupported error outside the qualified single-planar-face
/// subset. An invalid output is rolled back.
pub fn trim_sheet_by_sheet(
    topo: &mut Topology,
    target: remus_topology::shell::ShellId,
    tool: remus_topology::shell::ShellId,
    keep: SheetSide,
) -> Result<remus_topology::shell::ShellId, crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let result =
            remus_algo::gfa::trim_sheet_by_sheet(topo, target, tool, keep == SheetSide::Positive)?;
        let report = remus_check::validate::validate_sheet_body(
            topo,
            result,
            &remus_check::validate::ValidateOptions::default(),
        )?;
        if !report.is_valid() {
            return Err(crate::OperationsError::BodyValidationFailed {
                body_class: remus_topology::BodyClass::Sheet.as_str(),
                error_count: report.error_count(),
            });
        }
        Ok(result)
    })
}

/// The semantic gate an exact GFA result must pass when there is no fallback
/// to hand it to: closed manifolds, no free edges in an intersection, no
/// retained tool interior in a cut, every operand represented, every vertex
/// inside the operands' bounds, and a structurally valid solid. Disconnected
/// outer components additionally pass the standard disjointness and
/// intersection-set checks.
///
/// Structural validation alone cannot see a closed Cut result that keeps
/// the tool interior, and the raw GFA does not special-case identical or
/// contained operands, which can come back as an open shell.
fn exact_result_is_acceptable(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    result: SolidId,
    tol: remus_math::tolerance::Tolerance,
    material: &material_witness::MaterialChecks,
) -> bool {
    let components = crate::boolean::assembly::face_components(topo, result);
    // As in `boolean`'s gate, the tool-interior probe applies to a result the
    // GFA split into several pieces. A single outer component's box centre
    // can legitimately sit inside the tool: a tool wholly inside the blank
    // leaves the outer shell intact around a cavity.
    let cut_safe = op != BooleanOp::Cut
        || components.len() < 2
        || remus_algo::classifier::try_build_analytic_classifier_with_tolerance(topo, b, tol)
            .as_ref()
            .is_none_or(|cls_b| {
                all_component_centers_outside(topo, result, &components, cls_b, tol)
            });
    is_closed_manifold(topo, result).is_ok_and(|closed| closed)
        && (op != BooleanOp::Intersect || has_free_edges(topo, result).is_ok_and(|free| !free))
        && cut_safe
        && operands_are_represented(topo, op, result, a, b, tol)
        && result_within_operand_bounds(topo, op, result, a, b, tol)
        && validate_boolean_result(topo, result).is_ok()
        && edge_carriers::OperandEdges::new(&[a, b], tol).admit(topo, result)
        && (components.len() < 2
            || (components_are_disjoint_pieces(topo, &components)
                && (op != BooleanOp::Intersect
                    || intersect_multi_region_semantically_safe(topo, result, a, b, tol))))
        && material.agree(topo, op, a, b, &[result], tol)
        && corners_stand(topo, [a, b], &[result], tol)
        && split_rims_are_trimmed(topo, [a, b], result)
        && free_of_tangent_line_contact(topo, op, a, b, result, tol)
}

/// A weld can leave the right circle with no authority for which arc
/// bounds the wall. Check the finished split after healing, so temporary
/// edges repaired or discarded during assembly do not veto a valid result.
fn split_rims_are_trimmed(topo: &Topology, inputs: [SolidId; 2], result: SolidId) -> bool {
    let Ok(solid) = topo.solid(result) else {
        return false;
    };
    let shells = std::iter::once(solid.outer_shell()).chain(solid.inner_shells().iter().copied());
    for shell in shells {
        let Ok(shell) = topo.shell(shell) else {
            return false;
        };
        for &fid in shell.faces() {
            let Ok(face) = topo.face(fid) else {
                return false;
            };
            if !matches!(face.surface(), FaceSurface::Cylinder(_)) {
                continue;
            }
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let Ok(wire) = topo.wire(wid) else {
                    return false;
                };
                for oe in wire.edges() {
                    let id = oe.edge();
                    let Ok(edge) = topo.edge(id) else {
                        return false;
                    };
                    if !edge.is_closed()
                        && edge.trim().is_none()
                        && matches!(edge.curve(), EdgeCurve::Circle(_))
                        && !inputs.iter().any(|&input| {
                            remus_topology::explorer::solid_edges(topo, input)
                                .is_ok_and(|edges| edges.contains(&id))
                        })
                    {
                        return false;
                    }
                }
            }
        }
    }
    true
}

/// Whether `result` keeps no line along which a face of `a` is tangent to a
/// face of `b` inside two faces of one piece, and is one piece touching
/// itself at no point where a cylinder wall of `a` is tangent to one of `b`
/// (see [`tangent_contact`]): such a boundary touches itself and is not a
/// solid. A failed lookup accepts; the structural gates beside this one own
/// malformed topology.
fn free_of_tangent_line_contact(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    result: SolidId,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    !tangent_contact::result_touches_itself_along_a_line(topo, a, b, result, tol).unwrap_or(false)
        && !remus_topology::explorer::solid_faces(topo, result).is_ok_and(|faces| {
            tangent_contact::result_touches_itself_at_a_point(topo, op, a, b, &faces, tol)
                .unwrap_or(false)
        })
}

/// Refuse the regions of one exact region boolean when one of them touches
/// itself along a tangent line, or a piece among them touches itself at a
/// tangent point (see [`tangent_contact`]). The regions are read together at
/// a point, so two regions meeting there stay separate pieces.
fn require_regions_free_of_tangent_contact(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    regions: &[remus_algo::gfa::BooleanRegion],
) -> Result<(), crate::OperationsError> {
    let tol = remus_math::tolerance::Tolerance::new();
    let mut faces = Vec::new();
    for region in regions {
        if tangent_contact::result_touches_itself_along_a_line(topo, a, b, region.solid, tol)
            .unwrap_or(false)
        {
            log::warn!("exact boolean region refused: it touches itself along a tangent line");
            return Err(exact_only_refusal(
                "a result region touches itself along a tangent line",
            ));
        }
        faces.extend(remus_topology::explorer::solid_faces(topo, region.solid)?);
    }
    if tangent_contact::result_touches_itself_at_a_point(topo, op, a, b, &faces, tol)
        .unwrap_or(false)
    {
        log::warn!("exact boolean regions refused: a region touches itself at a tangent point");
        return Err(exact_only_refusal(
            "a result region touches itself at a tangent point",
        ));
    }
    Ok(())
}

/// Refuse an otherwise accepted exact result that fails
/// [`free_of_tangent_line_contact`].
///
/// The refusal is final under every policy. The mesh fallback has no better
/// answer for a boundary that touches itself: it either welds the contact
/// into non-manifold edges and errors, or leaves a sliver wall whose
/// thickness is the tessellation's chord error, and which of the two
/// depended on where the tool's seam happened to sit (#1739). An exact-only
/// caller gets the policy's typed refusal, as for any pair the exact
/// pipeline cannot build; a permissive caller gets the error the fallback
/// reports for a welded contact.
fn refuse_tangent_line_contact(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    result: SolidId,
    context: &remus_math::context::OperationContext,
) -> Result<(), crate::OperationsError> {
    if free_of_tangent_line_contact(topo, op, a, b, result, context.tolerance) {
        return Ok(());
    }
    // A caller that allows touching results asked for exactly this result:
    // material meeting itself along the tangent line or at the tangent point.
    // It is held to full validation before it is returned.
    if context.allow_touching_results {
        remus_algo::gfa::TouchingResults::note_relaxed();
        return Ok(());
    }
    log::warn!("exact boolean result refused: its boundary touches itself at a tangent contact");
    Err(tangent_contact_error(context))
}

fn tangent_contact_error(
    context: &remus_math::context::OperationContext,
) -> crate::OperationsError {
    match context.fallback {
        remus_math::context::FallbackPolicy::ExactOnly => {
            exact_only_refusal("the result touches itself at a tangent contact")
        }
        remus_math::context::FallbackPolicy::AllowApproximate { .. }
        | remus_math::context::FallbackPolicy::ApproximateOnly { .. } => {
            crate::OperationsError::NonManifoldResult
        }
    }
}

/// A failed certificate on an admitted chart cannot be repaired by material
/// samples or structural validation. Refuse both primary charts and rescue
/// charts, including when their established emitters produced an empty result,
/// and a cylinder lateral kept on a failed established partition that no
/// chart admits (remus#2035).
fn require_chart_certificates(
    scope: &remus_algo::gfa::SectionDropScope,
) -> Result<(), crate::OperationsError> {
    require_chart_certificate_counts(
        scope.uncertified_charts(),
        scope.uncertified_rescues(),
        scope.unrescued_partitions(),
    )
}

fn require_chart_certificate_counts(
    charts: u64,
    rescues: u64,
    unrescued: u64,
) -> Result<(), crate::OperationsError> {
    if charts == 0 && rescues == 0 && unrescued == 0 {
        Ok(())
    } else {
        log::debug!("exact boolean refused: incomplete chart partition");
        Err(exact_only_refusal(
            "the face splitter left a chart partition uncertified",
        ))
    }
}

/// Refuse an exact-only GFA result that fails [`exact_result_is_acceptable`].
///
/// `drops` is the operation's [`remus_algo::gfa::SectionDropScope`], opened
/// before its GFA call: a result built after a dropped section chain, or
/// beside a crossing phase FF certified, must also show no material
/// contradiction (see [`material_witness`]). A failed certificate on an
/// admitted chart always refuses.
pub(crate) fn require_exact_boolean_result(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    result: SolidId,
    drops: &remus_algo::gfa::SectionDropScope,
) -> Result<(), crate::OperationsError> {
    require_chart_certificates(drops)?;
    check_cavity_section(topo, result, &[a, b])?;
    // The history routes assemble rather than copy the caps. Two
    // complete discs alone do not certify the joined shell's validity.
    if op == BooleanOp::Fuse
        && a != b
        && remus_algo::cap_relation(topo, a, b, remus_math::tolerance::Tolerance::new())
            == Some(remus_algo::CapRelation::Separate)
        && !crate::validate::validate_solid(topo, result)?.is_valid()
    {
        return Err(exact_only_refusal("invalid assembled spherical cap union"));
    }
    if exact_result_is_acceptable(
        topo,
        op,
        a,
        b,
        result,
        remus_math::tolerance::Tolerance::new(),
        &material_witness::MaterialChecks::of(drops),
    ) {
        Ok(())
    } else {
        Err(exact_only_refusal(
            "the result contradicts its operands' material beside a section left out",
        ))
    }
}

/// Whether `error` is the caller's own limit or cancellation: a stop that no
/// other computation may answer for.
pub(crate) const fn stops_the_operation(error: &crate::OperationsError) -> bool {
    use remus_algo::error::AlgoError;
    use remus_math::MathError;
    matches!(
        error,
        crate::OperationsError::Algo(
            AlgoError::ResourceLimitExceeded { .. }
                | AlgoError::Math(MathError::Cancelled | MathError::ResourceLimitExceeded { .. })
        ) | crate::OperationsError::Math(
            MathError::Cancelled | MathError::ResourceLimitExceeded { .. }
        )
    )
}

/// `error`, or [`crate::OperationsError::ExactOnlyUnattainable`] where it is
/// the cylinder sampler's refusal of an unresolved section counted by
/// `unresolved`.
fn refused_section_as_quality_refusal(
    error: crate::OperationsError,
    unresolved: &remus_math::analytic_intersection::UnresolvedSectionScope,
) -> crate::OperationsError {
    use remus_algo::error::AlgoError;
    match &error {
        crate::OperationsError::Algo(AlgoError::Math(math))
        | crate::OperationsError::Math(math)
            if unresolved.refused_with(math) =>
        {
            log::debug!("exact boolean refused: an unresolved cylinder section");
            exact_only_refusal("a cylinder section could not be resolved")
        }
        _ => error,
    }
}

/// Run the exact-only boolean `attempt`, and once more with phase FF's thin
/// cap-lens keep held (see [`remus_algo::gfa::ThinCapLensKeep`]) when it
/// refuses after dropping a closed circle that crosses into a planar face.
///
/// This is [`boolean`]'s own retry for the entry points that return
/// construction history and so cannot go through it. `attempt` must leave
/// the topology as it found it when it fails (each caller runs it in a
/// transaction). The second run's result is held to the same gate; when it
/// refuses too, the first run's error is returned, so a refusal reads as it
/// did before the retry. Cancellation and resource limits are never retried,
/// and one the second run meets is returned as it is: the caller stopped the
/// operation, which the first run's geometry refusal would not say.
///
/// A cylinder section the sampler refuses as unresolved (see
/// [`remus_math::analytic_intersection::UnresolvedSectionScope`]) arrives
/// from the GFA as a zero-iteration convergence failure. It is a quality
/// refusal, which [`boolean`] reports as
/// [`crate::OperationsError::ExactOnlyUnattainable`]; these entry points
/// report it so too, and every other error as it arrives.
pub(crate) fn with_thin_cap_lens_retry<T>(
    topo: &mut Topology,
    mut attempt: impl FnMut(&mut Topology) -> Result<T, crate::OperationsError>,
) -> Result<T, crate::OperationsError> {
    let lenses = remus_algo::gfa::SectionDropScope::enter();
    let unresolved = remus_math::analytic_intersection::UnresolvedSectionScope::enter();
    let error = match attempt(topo) {
        Ok(result) => return Ok(result),
        Err(error) => refused_section_as_quality_refusal(error, &unresolved),
    };
    let retryable = match &error {
        crate::OperationsError::ExactOnlyUnattainable { .. } => true,
        crate::OperationsError::Algo(_) => !stops_the_operation(&error),
        _ => false,
    };
    if !retryable || lenses.thin_cap_lenses() == 0 || remus_algo::gfa::ThinCapLensKeep::active() {
        return Err(error);
    }
    let _keep = remus_algo::gfa::ThinCapLensKeep::enter();
    match attempt(topo) {
        Ok(result) => {
            log::info!("exact boolean: built after keeping thin cap-lens sections");
            Ok(result)
        }
        Err(retry) if stops_the_operation(&retry) => Err(retry),
        Err(retry) => {
            log::debug!("exact boolean: thin cap-lens retry refused too: {retry}");
            Err(error)
        }
    }
}

/// Runs an exact GFA boolean, returning construction-derived vertex,
/// edge, and face history (Issue 12) alongside the result — the L3
/// surface of [`remus_algo::gfa::boolean_with_entity_evolution`].
///
/// Exact path only: there is no approximate fallback, because a mesh
/// fallback has no construction records. For the same solid ID, a copy
/// gives the exact entity correspondence without splitting coincident
/// faces. Distinct solids still go through the exact material gate.
/// For journaled history use [`crate::journal_ops::boolean_journaled`],
/// which records the same events into the evolution journal.
///
/// # Errors
///
/// Returns [`crate::OperationsError`] if any GFA stage fails, and
/// [`crate::OperationsError::ExactOnlyUnattainable`] if its result fails the
/// exact-result gate. Every refusal rolls the topology back.
pub fn boolean_with_entity_evolution(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
) -> Result<(SolidId, EntityEvolution), crate::OperationsError> {
    with_thin_cap_lens_retry(topo, |topo| {
        remus_topology::transaction::run_transacted(topo, |topo| {
            check_history_operands(topo, op, solid_a, solid_b)?;
            if solid_a == solid_b && (op == BooleanOp::Cut || is_sound_whole(topo, solid_a)?) {
                let copy = identity_copy(topo, op, solid_a)?;
                validate_boolean_result(topo, copy.solid)?;
                return Ok((copy.solid, copy.evolution));
            }
            let algo_op = match op {
                BooleanOp::Fuse => remus_algo::bop::BooleanOp::Fuse,
                BooleanOp::Cut => remus_algo::bop::BooleanOp::Cut,
                BooleanOp::Intersect => remus_algo::bop::BooleanOp::Intersect,
            };
            let drops = remus_algo::gfa::SectionDropScope::enter();
            let tol = remus_math::tolerance::Tolerance::new();
            let plan = cap_regions::partition(topo, op, solid_a, solid_b, tol)?;
            if let Some(plan) = &plan
                && let Some(regions) = plan.build(topo, tol, Some(&exact_only_context()))?
            {
                if regions.is_empty() {
                    return Err(crate::OperationsError::EmptyResult {
                        reason: "no cap regions".into(),
                    });
                }
                if let Ok((solid, evo)) = cap_regions::join(topo, regions)
                    && require_exact_boolean_result(topo, op, solid_a, solid_b, solid, &drops)
                        .is_ok()
                {
                    return Ok((solid, evo));
                }
            }
            let proposal = if let Some(plan) = plan {
                plan.selection(algo_op, solid_a, solid_b).entities(topo)
            } else {
                remus_algo::gfa::boolean_with_entity_evolution(topo, algo_op, solid_a, solid_b)
            };
            let (result, evolution) = proposal.map_err(|error| {
                empty_proof::empty_or_error(topo, op, solid_a, solid_b, error, &drops)
            })?;
            require_exact_boolean_result(topo, op, solid_a, solid_b, result, &drops)?;
            Ok((result, evolution))
        })
    })
}

/// Run an exact boolean and preserve disconnected result regions as a
/// Compound instead of folding them into one compatibility `Solid`.
///
/// Each member is independently validation-gated and carries total
/// construction-derived face, edge, and vertex evolution. Incomplete edge
/// lineage fails closed; this API never routes to the mesh fallback.
///
/// # Errors
///
/// Returns [`crate::OperationsError`] if GFA, region validation, or lineage
/// qualification fails. All mutations roll back on failure.
pub fn boolean_regions(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
) -> Result<BooleanRegionsResult, crate::OperationsError> {
    with_thin_cap_lens_retry(topo, |topo| {
        remus_topology::transaction::run_transacted(topo, |topo| {
            check_history_operands(topo, op, solid_a, solid_b)?;
            if solid_a == solid_b && (op == BooleanOp::Cut || is_sound_whole(topo, solid_a)?) {
                let pieces = assembly::face_components(topo, solid_a);
                if op == BooleanOp::Cut || pieces.len() == 1 {
                    let whole = identity_copy(topo, op, solid_a)?;
                    return finish_boolean_regions(topo, op, vec![whole], &[solid_a]);
                }
                let mut regions = Vec::new();
                for faces in pieces {
                    let component = cap_regions::shell_solid(topo, faces)?;
                    regions.push(identity_copy(topo, op, component)?);
                }
                return finish_boolean_regions(topo, op, regions, &[solid_a]);
            }
            let drops = remus_algo::gfa::SectionDropScope::enter();
            let tol = remus_math::tolerance::Tolerance::new();
            let plan = cap_regions::partition(topo, op, solid_a, solid_b, tol)?;
            let regions = if let Some(p) = &plan
                && let Some(regions) = p.build(topo, tol, None)?
            {
                require_region_material(topo, op, solid_a, solid_b, &regions, &drops)?;
                require_regions_free_of_tangent_contact(topo, op, solid_a, solid_b, &regions)?;
                regions
            } else {
                let regions = gfa_regions(topo, op, solid_a, solid_b, &drops, plan.as_ref())?;
                if regions.is_empty()
                    && let Some(p) = plan
                {
                    p.verify(topo, &[], tol)?;
                }
                regions
            };
            finish_boolean_regions(topo, op, regions, &[solid_a, solid_b])
        })
    })
}

/// The exact-only refusal of a boolean, naming what stopped it.
fn exact_only_refusal(cause: &str) -> crate::OperationsError {
    crate::OperationsError::ExactOnlyUnattainable {
        cause: Some(cause.to_owned()),
    }
}

/// The regions of one exact region boolean of `a` and `b`, held to the
/// material and tangent-contact gates: none when its face classification
/// kept no face and the empty result is confirmed (see [`empty_proof`], whose
/// proofs answer for whatever the section handling left out), the GFA's
/// error when it failed otherwise.
fn gfa_regions(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    drops: &remus_algo::gfa::SectionDropScope,
    plan: Option<&cap_regions::Plan>,
) -> Result<Vec<remus_algo::gfa::BooleanRegion>, crate::OperationsError> {
    let algo_op = match op {
        BooleanOp::Fuse => remus_algo::bop::BooleanOp::Fuse,
        BooleanOp::Cut => remus_algo::bop::BooleanOp::Cut,
        BooleanOp::Intersect => remus_algo::bop::BooleanOp::Intersect,
    };
    let attempt = remus_topology::transaction::RollbackSnapshot::capture(topo);
    let selection = if let Some(plan) = plan {
        plan.selection(algo_op, a, b).regions(topo)
    } else {
        remus_algo::gfa::boolean_regions_with_entity_evolution(topo, algo_op, a, b)
    };
    match selection {
        Ok(regions) => {
            attempt.commit(topo);
            require_region_material(topo, op, a, b, &regions, drops)?;
            require_regions_free_of_tangent_contact(topo, op, a, b, &regions)?;
            Ok(regions)
        }
        Err(error) => {
            let tol = remus_math::tolerance::Tolerance::new();
            if empty_proof::confirms_empty(topo, op, a, b, &error, drops, tol, &|| false) {
                attempt.restore(topo);
                Ok(Vec::new())
            } else {
                attempt.commit(topo);
                Err(error.into())
            }
        }
    }
}

/// Refuse the regions of one exact region boolean when a section chain was
/// dropped, or a certified crossing's section left out, building them and
/// they contradict their operands' material (see [`material_witness`]). An
/// empty region list is checked too: no regions where both operands hold
/// material is a contradiction like any other.
fn require_region_material(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    regions: &[remus_algo::gfa::BooleanRegion],
    drops: &remus_algo::gfa::SectionDropScope,
) -> Result<(), crate::OperationsError> {
    require_chart_certificates(drops)?;
    let solids: Vec<SolidId> = regions.iter().map(|region| region.solid).collect();
    let tol = remus_math::tolerance::Tolerance::new();
    if !corners_stand(topo, [a, b], &solids, tol) {
        return Err(exact_only_refusal(
            "the regions leave out a corner their operands make",
        ));
    }
    let material = material_witness::MaterialChecks::of(drops);
    if material.is_empty() {
        return Ok(());
    }
    if material.agree(
        topo,
        op,
        a,
        b,
        &solids,
        remus_math::tolerance::Tolerance::new(),
    ) {
        Ok(())
    } else {
        Err(exact_only_refusal(
            "the regions contradict their operands' material beside a section left out",
        ))
    }
}

fn finish_boolean_regions(
    topo: &mut Topology,
    op: BooleanOp,
    regions: Vec<remus_algo::gfa::BooleanRegion>,
    operands: &[SolidId],
) -> Result<BooleanRegionsResult, crate::OperationsError> {
    if regions.is_empty() {
        return Err(crate::OperationsError::EmptyResult {
            reason: format!("{op:?} produced no regions"),
        });
    }
    let operand_edges =
        edge_carriers::OperandEdges::new(operands, remus_math::tolerance::Tolerance::new());
    for region in &regions {
        // As at the single-solid result boundary: the builder can wind a
        // plane face's hole like its outer wire (#2376: the annulus a
        // cutter leaves round a countersink's mouth). The rewind keeps every
        // face, edge and wire id, so the region's lineage stands.
        normalize_hole_windings(topo, region.solid, operands)?;
        validate_boolean_result(topo, region.solid)?;
        if !operand_edges.admit(topo, region.solid) {
            return Err(crate::OperationsError::InvalidInput {
                reason: "a boolean region is bounded by an edge off its face".into(),
            });
        }
        if region
            .evolution
            .edges
            .iter()
            .any(|(_, event)| matches!(event, remus_algo::gfa::EdgeEvent::Unresolved))
        {
            return Err(crate::OperationsError::InvalidInput {
                reason: "cellular boolean result has incomplete edge lineage".into(),
            });
        }
    }
    let solids = regions.iter().map(|region| region.solid).collect();
    let compound = topo.add_compound(remus_topology::compound::Compound::new(solids));
    Ok(BooleanRegionsResult { compound, regions })
}

/// Whether a copy of `solid` may stand for its union or intersection with
/// itself on a route that publishes entity lineage: it has no cavity and
/// validates strictly. Validation does not say whether a stored cavity lies in
/// the material, so a solid with one goes through the engine like any other,
/// whose own gates accept or refuse it.
fn is_sound_whole(topo: &Topology, solid: SolidId) -> Result<bool, crate::OperationsError> {
    Ok(topo.solid(solid)?.inner_shells().is_empty()
        && crate::validate::validate_solid(topo, solid)?.is_valid())
}

/// The copy that is `solid` combined with itself, with its lineage.
fn identity_copy(
    topo: &mut Topology,
    op: BooleanOp,
    solid: SolidId,
) -> Result<remus_algo::gfa::BooleanRegion, crate::OperationsError> {
    // Read first, so a retired handle is not called an empty result.
    topo.solid(solid)?;
    if op == BooleanOp::Cut {
        return Err(crate::OperationsError::EmptyResult {
            reason: "Cut of identical solids".into(),
        });
    }
    Ok(cap_regions::copied(
        crate::copy::copy_solid_with_entity_map(topo, solid)?,
    ))
}

fn identity_boolean_region(
    topo: &Topology,
    solid: SolidId,
) -> Result<remus_algo::gfa::BooleanRegion, crate::OperationsError> {
    let mut faces = remus_topology::explorer::solid_faces(topo, solid)?;
    let mut edges = remus_topology::explorer::solid_edges(topo, solid)?;
    let mut vertices = remus_topology::explorer::solid_vertices(topo, solid)?;
    faces.compact_sort_by_key(|id| id.index());
    edges.compact_sort_by_key(|id| id.index());
    vertices.compact_sort_by_key(|id| id.index());
    Ok(remus_algo::gfa::BooleanRegion {
        solid,
        evolution: EntityEvolution {
            faces: faces
                .into_iter()
                .map(|id| (id.index(), Some(id.index())))
                .collect(),
            edges: edges
                .into_iter()
                .map(|id| (id.index(), EdgeEvent::Preserved(id.index())))
                .collect(),
            vertices: vertices
                .into_iter()
                .map(|id| (id.index(), VertexEvent::Preserved(id.index())))
                .collect(),
        },
    })
}

fn compound_member_solids(
    topo: &Topology,
    compound: remus_topology::compound::CompoundId,
) -> Result<Vec<SolidId>, crate::OperationsError> {
    let members = topo.compound(compound)?.solids().to_vec();
    if members.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "cellular boolean operand compound is empty".into(),
        });
    }
    let components = members
        .iter()
        .map(|&solid| remus_topology::explorer::solid_faces(topo, solid))
        .collect::<Result<Vec<_>, _>>()?;
    if members.len() >= 2 && !components_are_disjoint_pieces(topo, &components) {
        return Err(crate::OperationsError::Unsupported {
            operation: "boolean_compound_regions",
            reason: "compound members must be pairwise disjoint".into(),
        });
    }
    Ok(members)
}

/// Boolean two cellular operands without collapsing their member solids.
///
/// Qualified semantics are deliberately bounded:
/// - `Fuse` accepts pairwise-disjoint members and preserves them as regions;
/// - `Intersect` distributes exact GFA intersections over every member pair;
/// - `Cut` distributes a single tool member over every target member.
///
/// No path uses a mesh fallback. Unsupported overlap or multi-tool lineage
/// composition fails closed.
///
/// # Errors
///
/// Returns [`crate::OperationsError`] for invalid/overlapping compounds, an
/// unqualified Cut, an empty result, or any failed exact region operation.
pub fn boolean_compound_regions(
    topo: &mut Topology,
    op: BooleanOp,
    compound_a: remus_topology::compound::CompoundId,
    compound_b: remus_topology::compound::CompoundId,
) -> Result<BooleanRegionsResult, crate::OperationsError> {
    with_thin_cap_lens_retry(topo, |topo| {
        boolean_compound_regions_once(topo, op, compound_a, compound_b)
    })
}

/// One transacted run of [`boolean_compound_regions`].
fn boolean_compound_regions_once(
    topo: &mut Topology,
    op: BooleanOp,
    compound_a: remus_topology::compound::CompoundId,
    compound_b: remus_topology::compound::CompoundId,
) -> Result<BooleanRegionsResult, crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let members_a = compound_member_solids(topo, compound_a)?;
        let members_b = compound_member_solids(topo, compound_b)?;
        let operands: Vec<SolidId> = members_a.iter().chain(&members_b).copied().collect();
        match op {
            BooleanOp::Fuse => {
                let all_members: Vec<SolidId> =
                    members_a.iter().chain(&members_b).copied().collect();
                let components = all_members
                    .iter()
                    .map(|&solid| remus_topology::explorer::solid_faces(topo, solid))
                    .collect::<Result<Vec<_>, _>>()?;
                if !components_are_disjoint_pieces(topo, &components) {
                    return Err(crate::OperationsError::Unsupported {
                        operation: "boolean_compound_regions",
                        reason: "fusing intersecting Compound members requires recursive lineage composition"
                            .into(),
                    });
                }
                let regions = all_members
                    .into_iter()
                    .map(|solid| identity_boolean_region(topo, solid))
                    .collect::<Result<Vec<_>, _>>()?;
                finish_boolean_regions(topo, op, regions, &operands)
            }
            BooleanOp::Intersect => {
                let tolerance = remus_math::tolerance::Tolerance::new().linear;
                let bounds_a = members_a
                    .iter()
                    .map(|&solid| crate::measure::conservative_solid_bounding_box(topo, solid))
                    .collect::<Result<Vec<_>, _>>()?;
                let bounds_b = members_b
                    .iter()
                    .map(|&solid| crate::measure::conservative_solid_bounding_box(topo, solid))
                    .collect::<Result<Vec<_>, _>>()?;
                let mut regions = Vec::new();
                for (index_a, &solid_a) in members_a.iter().enumerate() {
                    for (index_b, &solid_b) in members_b.iter().enumerate() {
                        if !bounds_a[index_a]
                            .expanded(tolerance)
                            .intersects(bounds_b[index_b].expanded(tolerance))
                        {
                            continue;
                        }
                        match check_history_operands(topo, op, solid_a, solid_b) {
                            Err(crate::OperationsError::EmptyResult { .. }) => continue,
                            other => other?,
                        }
                        let drops = remus_algo::gfa::SectionDropScope::enter();
                        let pair = gfa_regions(topo, op, solid_a, solid_b, &drops, None)?;
                        regions.extend(pair);
                    }
                }
                finish_boolean_regions(topo, op, regions, &operands)
            }
            BooleanOp::Cut if members_b.len() == 1 => {
                let mut regions = Vec::new();
                for solid_a in members_a {
                    check_history_operands(topo, op, solid_a, members_b[0])?;
                    let drops = remus_algo::gfa::SectionDropScope::enter();
                    let pair = gfa_regions(topo, op, solid_a, members_b[0], &drops, None)?;
                    regions.extend(pair);
                }
                finish_boolean_regions(topo, op, regions, &operands)
            }
            BooleanOp::Cut => Err(crate::OperationsError::Unsupported {
                operation: "boolean_compound_regions",
                reason: "multi-tool Compound Cut requires recursive lineage composition".into(),
            }),
        }
    })
}

/// Minimum distance used when healing coincident result boundaries, in mm.
const COINCIDENT_BOUNDARY_FLOOR_MM: f64 = 1e-6;
/// Deterministic work limits for the disjoint-component narrow phase.
const MAX_COMPONENT_NARROW_PHASE_PAIRS: usize = 32;

#[cfg(not(target_arch = "wasm32"))]
use crossing::corners_stand;

/// The browser kernel carries no reader for the corners two bodies make.
#[cfg(target_arch = "wasm32")]
const fn corners_stand(
    _: &Topology,
    _: [SolidId; 2],
    _: &[SolidId],
    _: remus_math::tolerance::Tolerance,
) -> bool {
    true
}

// WASM-compatible timer: `std::time::Instant` panics on wasm32 targets.
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn timer_now() -> std::time::Instant {
    std::time::Instant::now()
}
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn timer_elapsed_ms(t: std::time::Instant) -> f64 {
    t.elapsed().as_secs_f64() * 1000.0
}
#[cfg(target_arch = "wasm32")]
pub(super) fn timer_now() -> f64 {
    0.0
}
#[cfg(target_arch = "wasm32")]
pub(super) fn timer_elapsed_ms(_t: f64) -> f64 {
    0.0
}

pub(crate) use crate::polygon::sample_edge_curve;
pub use crate::polygon::{face_polygon, wire_polygon, wire_polygon_closed_subloops};
use crate::validate::COMPONENT_OVERLAP_MARGIN_MM;
use crate::validate::island::{component_triangles, stands_in_air, triangles_enclose_points};
use remus_math::det_hash::{DetHashMap as HashMap, DetHashSet as HashSet};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

thread_local! {
    /// How often the flatten pre-pass's recursion guard has had to abandon the
    /// analytic-recognition pass because the pass left its own gate satisfied.
    /// Zero on every input the pass handles as designed, so tests assert on it
    /// to catch a silent loss of the optimisation.
    #[cfg(test)]
    static THREAD_FLATTEN_GUARD_TRIPS: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

#[cfg(test)]
fn thread_flatten_guard_trips() -> u64 {
    THREAD_FLATTEN_GUARD_TRIPS.with(std::cell::Cell::get)
}

fn note_flatten_guard_trip() {
    #[cfg(test)]
    THREAD_FLATTEN_GUARD_TRIPS.with(|count| count.set(count.get() + 1));
}
/// Perform a boolean operation through the kernel's transactional
/// contract: *stage → validate → commit / roll back*
/// (`remus_topology::transaction`; see
/// `docs/kernel-maturity/operation-contract.md`).
///
/// Runs [`boolean`] under a topology transaction and L3-validates the
/// result before committing. On any failure — the operation itself, or a
/// result that fails validation — the topology is restored exactly to its
/// pre-operation state: pre-existing handles stay valid, and handles
/// allocated by the failed attempt can never alias later entities.
///
/// Unlike [`boolean`], this also runs the operations-layer validation report
/// before committing. Both entry points roll back operation failures.
///
/// # Errors
///
/// Returns [`boolean`]'s error, or an invalid-result error naming the
/// validation failure count, after rolling back.
pub fn boolean_transacted(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
) -> Result<SolidId, crate::OperationsError> {
    let context = exact_only_context();
    let opts = BooleanOptions::default();
    remus_topology::transaction::run_validated(
        topo,
        |topo| {
            let mut used_fallback = false;
            boolean_with_operation_context(topo, op, a, b, &context, &opts, &mut used_fallback)
        },
        |topo, &result| {
            let report = crate::validate::validate_solid(topo, result)?;
            if report.is_valid() {
                Ok(())
            } else {
                Err(crate::OperationsError::InvalidInput {
                    reason: format!(
                        "boolean result failed validation with {} error(s); \
                         the operation was rolled back",
                        report.error_count()
                    ),
                })
            }
        },
    )
}

/// The context every plain (handle-returning) boolean entry point runs under.
///
/// A result that cannot be produced exactly is refused with
/// [`OperationsError::ExactOnlyUnattainable`](crate::OperationsError::ExactOnlyUnattainable)
/// rather than degraded to a mesh: a bare `SolidId` has nowhere to carry
/// the disclosure, so the only honest answers are "exact" or "no".
fn exact_only_context() -> remus_math::context::OperationContext {
    remus_math::context::OperationContext::new()
        .with_fallback(remus_math::context::FallbackPolicy::ExactOnly)
}

/// Perform an exact boolean operation on two solids.
///
/// Runs the GFA pipeline (and its exact fast paths) only. When the exact
/// pipeline cannot produce the result, this returns
/// [`OperationsError::ExactOnlyUnattainable`](crate::OperationsError::ExactOnlyUnattainable)
/// instead of falling over to the mesh (co-refinement) boolean: a bare
/// handle cannot disclose an approximation, so this entry point never
/// produces one. Callers that accept an approximate result use
/// [`boolean_with_context`] with a permissive
/// [`FallbackPolicy`](remus_math::context::FallbackPolicy) and read the
/// disclosed [`BooleanQuality`] from the outcome.
///
/// # Errors
///
/// Returns an error if either solid is invalid, the operation produces an
/// empty or non-manifold result, or the exact pipeline cannot handle the
/// pair. Every error restores the topology's live entities to their
/// pre-operation state.
pub fn boolean(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
) -> Result<SolidId, crate::OperationsError> {
    let context = exact_only_context();
    let opts = BooleanOptions::default();
    remus_topology::transaction::run_transacted(topo, |topo| {
        let mut used_fallback = false;
        boolean_with_operation_context(topo, op, a, b, &context, &opts, &mut used_fallback)
    })
}

/// The result quality a context-carrying boolean discloses.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BooleanQuality {
    /// The exact pipeline (or an exact fast path) produced the result;
    /// analytic surfaces are preserved.
    Exact,
    /// The mesh (co-refinement) fallback produced the result at the given
    /// deflection; analytic surface types were lost.
    Approximate {
        /// Tessellation deflection the fallback ran at, in model units.
        deflection: f64,
    },
}

/// A boolean result with its disclosed quality.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BooleanOutcome {
    /// The result solid.
    pub solid: SolidId,
    /// How the result was produced. Never silently approximate: a
    /// fallback is visible here, and an `ExactOnly` policy makes it a
    /// typed refusal instead.
    pub quality: BooleanQuality,
}

/// Perform a boolean under an explicit operation context.
///
/// Enforces the context's
/// [`FallbackPolicy`](remus_math::context::FallbackPolicy) and discloses
/// the result quality — the kernel operation contract's rule that
/// exact-to-mesh fallback is never silent.
///
/// - [`FallbackPolicy::ExactOnly`](remus_math::context::FallbackPolicy::ExactOnly): a configuration the exact pipeline
///   cannot produce fails with
///   [`OperationsError::ExactOnlyUnattainable`](crate::OperationsError::ExactOnlyUnattainable)
///   instead of degrading.
/// - [`FallbackPolicy::AllowApproximate`](remus_math::context::FallbackPolicy::AllowApproximate): legacy behavior — the mesh
///   fallback may run, at the policy's budget as its deflection — but the
///   outcome reports it.
/// - [`FallbackPolicy::ApproximateOnly`](remus_math::context::FallbackPolicy::ApproximateOnly): skips the exact pipeline
///   entirely and runs the mesh path directly.
///
/// # Errors
///
/// Returns [`boolean`]'s errors, an invalid-context error, or the typed
/// exact-only refusal. Every error rolls back the operation.
pub fn boolean_with_context(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    context: &remus_math::context::OperationContext,
) -> Result<BooleanOutcome, crate::OperationsError> {
    validate_operation_context(context)?;
    let opts = boolean_options_from_context(context);
    remus_topology::transaction::run_transacted(topo, |topo| {
        let mut used_fallback = false;
        let solid =
            boolean_with_operation_context(topo, op, a, b, context, &opts, &mut used_fallback)?;
        let quality = if used_fallback {
            BooleanQuality::Approximate {
                deflection: context
                    .fallback
                    .budget()
                    .unwrap_or(remus_math::context::DEFAULT_APPROXIMATION_BUDGET),
            }
        } else {
            BooleanQuality::Exact
        };
        Ok(BooleanOutcome { solid, quality })
    })
}

#[cfg(test)]
fn boolean_with_policy(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    policy: remus_math::context::FallbackPolicy,
    used_fallback: &mut bool,
) -> Result<SolidId, crate::OperationsError> {
    let context = remus_math::context::OperationContext::new().with_fallback(policy);
    let opts = boolean_options_from_context(&context);
    boolean_with_operation_context(topo, op, a, b, &context, &opts, used_fallback)
}

fn boolean_with_operation_context(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    context: &remus_math::context::OperationContext,
    opts: &BooleanOptions,
    used_fallback: &mut bool,
) -> Result<SolidId, crate::OperationsError> {
    context.check_cancelled()?;
    let relaxed_before = remus_algo::gfa::TouchingResults::relaxed_count();
    let result = boolean_with_context_impl(topo, op, a, b, context, opts, used_fallback)?;
    context.check_cancelled()?;
    normalize_hole_windings(topo, result, &[a, b])?;
    context.check_cancelled()?;
    // A result only a touching relaxation let through (a cavity placed by
    // points beside it, an edge split between material sectors, a tangent
    // contact let through) must pass full validation.
    if remus_algo::gfa::TouchingResults::relaxed_count() != relaxed_before && !*used_fallback {
        touching::require_valid(topo, result)?;
    }
    // The exact gate can now send a narrow ring cut to the mesh path.
    // A coarse mesh may miss the tube or stitch a planar hole with the
    // wrong nesting. Check the final body, after winding normalization.
    if *used_fallback
        && op == BooleanOp::Cut
        && topo
            .solid(b)
            .and_then(|solid| topo.shell(solid.outer_shell()))?
            .faces()
            .iter()
            .any(|&id| ring_carrier(topo, id).is_some())
    {
        if !crate::validate::validate_solid(topo, result)?.is_valid() {
            return Err(crate::OperationsError::Unsupported {
                operation: "boolean",
                reason: "the approximate ring cut failed solid validation".into(),
            });
        }
        let faces = remus_topology::explorer::solid_faces(topo, result)?;
        let blank = remus_topology::explorer::solid_faces(topo, a)?;
        if kept_ring_material(topo, result, [a, b], &faces, &blank, context.tolerance) {
            return Err(crate::OperationsError::Unsupported {
                operation: "boolean",
                reason: "the approximate cut kept material inside the ring tool".into(),
            });
        }
        context.check_cancelled()?;
    }
    Ok(result)
}

fn validate_operation_context(
    context: &remus_math::context::OperationContext,
) -> Result<(), crate::OperationsError> {
    let tol = context.tolerance;
    if !tol.linear.is_finite() || tol.linear <= 0.0 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "boolean linear tolerance must be finite and positive".into(),
        });
    }
    if !tol.angular.is_finite() || tol.angular <= 0.0 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "boolean angular tolerance must be finite and positive".into(),
        });
    }
    if !tol.relative.is_finite() || tol.relative < 0.0 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "boolean relative tolerance must be finite and non-negative".into(),
        });
    }
    if let Some(budget) = context.fallback.budget()
        && (!budget.is_finite() || budget <= 0.0)
    {
        return Err(crate::OperationsError::InvalidInput {
            reason: "boolean approximation budget must be finite and positive".into(),
        });
    }
    Ok(())
}

fn boolean_options_from_context(context: &remus_math::context::OperationContext) -> BooleanOptions {
    BooleanOptions {
        deflection: context
            .fallback
            .budget()
            .unwrap_or(remus_math::context::DEFAULT_APPROXIMATION_BUDGET),
        tolerance: context.tolerance,
        ..BooleanOptions::default()
    }
}

type WireSense = (remus_topology::wire::WireId, bool);

/// Only an edge with exactly two uses can decide a hole's winding.
/// Keep that pair inline, including both senses of a seam.
#[derive(Clone, Copy)]
enum WindingUses {
    One(WireSense),
    Pair(WireSense, WireSense),
    Many,
}

impl WindingUses {
    fn push(&mut self, usage: WireSense) {
        *self = match *self {
            Self::One(first) => Self::Pair(first, usage),
            Self::Pair(..) | Self::Many => Self::Many,
        };
    }
}

/// Edge incidence alone misses a section wound the wrong way on a
/// reversed sphere, or assigned to both patches. Check the final shell
/// after the planar holes have their final sense, including history and
/// region results. Ordinary ball/box primitives have no reversed sphere.
fn check_cavity_section(
    topo: &Topology,
    solid: SolidId,
    operands: &[SolidId],
) -> Result<(), crate::OperationsError> {
    let [a, b] = operands else {
        return Ok(());
    };
    let profile = |id| {
        let solid = topo.solid(id).ok()?;
        let mut cavity = false;
        for &fid in topo.shell(solid.outer_shell()).ok()?.faces() {
            let f = topo.face(fid).ok()?;
            match f.surface() {
                FaceSurface::Plane { .. } => {}
                FaceSurface::Sphere(_) if f.is_reversed() => cavity = true,
                FaceSurface::Sphere(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Cylinder(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Nurbs(_) => return None,
            }
        }
        Some(cavity)
    };
    if !topo.is_empty_solid(solid)
        && let Some(left) = profile(*a)
        && let Some(right) = profile(*b)
        && left != right
        && !crate::validate::validate_solid(topo, solid)?.is_valid()
    {
        return Err(exact_only_refusal("invalid spherical cavity section"));
    }
    Ok(())
}

/// Rewind plane-face hole wires that the shell itself shows are the wrong
/// way round.
///
/// The GFA builder attaches hole wires by geometric containment and can emit
/// a hole wound like its outer: tessellation and classification are
/// winding-agnostic, so the result's material is correct either way. The
/// stored convention, though (and what `check_shell_orientation`'s
/// shared-edge sense test verifies), is that a hole winds opposite its outer
/// around the stored normal, so the result boundary canonicalizes it.
///
/// The hole's winding used to be read from samples (arc-true, sixteen per
/// curved edge), and a thin hole reads the wrong way: a crescent whose
/// straight return hugs its arc loses more area to the arc's chords than it
/// holds. That turned correctly wound crescents round and left wrongly
/// wound ones (#2377 review). The shell decides instead: a hole is rewound
/// when each of its edges is used exactly twice in the solid and its other
/// use runs it in the same sense about its face's outward normal, the
/// contradiction a hole wound like its outer leaves with the wall below it,
/// and the rewind removes. Only plane faces are touched.
///
/// An edge the hole itself runs out and back along (a seam, or a slit from
/// its rim), used exactly twice and both times by this wire in opposite
/// senses, says nothing either way: it is passed over, and the hole is
/// judged by its other edges. A hole with no other edge is left alone.
///
/// A solid that is one of `operands` (a disjoint member handed back as a
/// region) and any wire an operand's face uses are left alone, so the
/// operands stay exactly as they were.
fn normalize_hole_windings(
    topo: &mut Topology,
    solid: SolidId,
    operands: &[SolidId],
) -> Result<(), crate::OperationsError> {
    if operands.contains(&solid) {
        return Ok(());
    }
    let mut protected = remus_math::det_hash::DetLookupHashSet::default();
    let mut has_cavity = false;
    // An operand the operation consumed has no wires left to protect.
    for &operand in operands {
        let Ok(operand_faces) = remus_topology::explorer::solid_faces(topo, operand) else {
            continue;
        };
        for fid in operand_faces {
            let Ok(face) = topo.face(fid) else { continue };
            has_cavity |= face.is_reversed() && matches!(face.surface(), FaceSurface::Sphere(_));
            protected.insert(face.outer_wire());
            protected.extend(face.inner_wires().iter().copied());
        }
    }
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    // Each edge's uses: the wire using it and its sense about that face's
    // outward normal (wire direction, turned over on a reversed face).
    let mut uses = remus_math::det_hash::DetLookupHashMap::<usize, WindingUses>::default();
    // Capacity hint only: six uses per face, two per edge in a closed shell.
    uses.reserve(faces.len().saturating_mul(3));
    for &fid in &faces {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid)?.edges() {
                let usage = (wid, oe.is_forward() != face.is_reversed());
                uses.entry(oe.edge().index())
                    .and_modify(|entry| entry.push(usage))
                    .or_insert(WindingUses::One(usage));
            }
        }
    }
    let mut flips: Vec<remus_topology::wire::WireId> = Vec::new();
    for &fid in &faces {
        let face = topo.face(fid)?;
        if face.inner_wires().is_empty() {
            continue;
        }
        if !matches!(face.surface(), FaceSurface::Plane { .. }) {
            continue;
        }
        let reversed = face.is_reversed();
        for &wid in face.inner_wires() {
            if protected.contains(&wid) {
                continue;
            }
            // Some(true) once an edge contradicts the winding, None at an
            // edge that doesn't, Some(false) while only balanced seams have
            // been seen.
            let mut contradicted = Some(false);
            for oe in topo.wire(wid)?.edges() {
                let sense = oe.is_forward() != reversed;
                match uses.get(&oe.edge().index()) {
                    Some(WindingUses::Pair(first, second))
                        if first.0 == wid && second.0 == wid && first.1 != second.1 => {}
                    Some(WindingUses::Pair(first, second))
                        if (first.0 == wid) != (second.0 == wid)
                            && first.1 == sense
                            && second.1 == sense =>
                    {
                        contradicted = Some(true);
                    }
                    _ => {
                        contradicted = None;
                        break;
                    }
                }
            }
            if contradicted == Some(true) {
                flips.push(wid);
            }
        }
    }
    for wid in flips {
        rewind_wire(topo, wid)?;
    }
    if has_cavity {
        check_cavity_section(topo, solid, operands)?;
    }
    Ok(())
}

/// Reverse a boundary wire in place: its edges in reverse order, each used
/// the other way.
fn rewind_wire(
    topo: &mut Topology,
    wid: remus_topology::wire::WireId,
) -> Result<(), crate::OperationsError> {
    let wire = topo.wire(wid)?;
    let mut edges = wire.edges().to_vec();
    edges.reverse();
    for oe in &mut edges {
        *oe = remus_topology::wire::OrientedEdge::new(oe.edge(), !oe.is_forward());
    }
    let replacement = remus_topology::wire::Wire::new(edges, wire.is_closed())?;
    topo.replace_boundary_wire(wid, replacement)?;
    Ok(())
}

fn opposing_cap_planes(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    let disc = |s| {
        let mut plane = None;
        for id in remus_topology::explorer::solid_faces(topo, s).ok()? {
            let face = topo.face(id).ok()?;
            if let FaceSurface::Plane { normal, d } = face.surface() {
                if plane.is_some() {
                    return None;
                }
                let offset = if face.is_reversed() { -*d } else { *d };
                plane = Some((face.effective_plane_normal()?, offset / normal.length()));
            }
        }
        plane
    };
    matches!((disc(a), disc(b)), (Some((n, h)), Some((m, k)))
        if (n + m).length() <= tol.angular && (h + k).abs() < tol.linear)
}

#[allow(clippy::too_many_lines)]
fn boolean_with_context_impl(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    context: &remus_math::context::OperationContext,
    opts: &BooleanOptions,
    used_fallback: &mut bool,
) -> Result<SolidId, crate::OperationsError> {
    use remus_algo::CapRelation;
    let tol = context.tolerance;
    if let remus_math::context::FallbackPolicy::ApproximateOnly { budget } = context.fallback {
        *used_fallback = true;
        return run_mesh_fallback(topo, op, a, b, budget, tol, opts);
    }

    // Custom work budgets and cancellation retain the pipeline's resource
    // gates. The extra separation search has its own fixed work bound.
    #[cfg(not(target_arch = "wasm32"))]
    let probe_separation = op == BooleanOp::Intersect
        && context.budgets == remus_math::context::WorkBudgets::default()
        && context.cancellation.is_none();

    // An operand with a cone cap no edge reaches takes no exact route (see
    // `holds_unreached_cone_apex`): the relation below refuses it or
    // discloses the fallback, so none of the routes before it may run.
    let unreached_apex = holds_unreached_cone_apex(topo, a) || holds_unreached_cone_apex(topo, b);

    // A straight drilled hole — through two parallel planar faces, or blind
    // into one — clear of the rest of the blank, is built by local surgery
    // instead of re-running the GFA over every face (see `local_cut`). It
    // proves its own cell and declines — changing nothing — for every other
    // pair.
    if op == BooleanOp::Cut
        && !unreached_apex
        && let Some(result) = local_cut::try_local_hole(topo, a, b, tol)?
    {
        crate::performance::bump_boolean_route(crate::performance::BooleanRoute::LocalCutSuccess);
        return Ok(result);
    }

    // Opt-in: a boolean whose tool reaches only part of the blank runs the
    // GFA on that part and splices it back onto the rest (see `store_local`).
    if !unreached_apex
        && let Some(result) = store_local::try_store_local_boolean(topo, op, a, b, context)?
    {
        return Ok(result);
    }

    #[cfg(not(target_arch = "wasm32"))]
    let mut fuse_boxes = None;

    #[cfg(not(target_arch = "wasm32"))]
    let mut box_margin = tol.linear;
    #[cfg(target_arch = "wasm32")]
    let box_margin = tol.linear;

    // Detect A⊂B or B⊂A (including A=B) and handle directly. A positive
    // containment result requires an analytic classifier for the containing
    // operand; AABB enclosure alone is only a necessary condition.
    {
        use remus_algo::classifier::try_build_analytic_classifier_with_tolerance;
        let ca = try_build_analytic_classifier_with_tolerance(topo, a, tol);
        let cb = try_build_analytic_classifier_with_tolerance(topo, b, tol);
        #[cfg(not(target_arch = "wasm32"))]
        if !unreached_apex
            && let Some(result) =
                polar::try_boolean(topo, op, [a, b], [ca.as_ref(), cb.as_ref()], tol)
        {
            return result;
        }
        let TrivialRelation {
            identical,
            a_in_b,
            b_in_a,
            uncertified_carrier_relation,
        } = detect_trivial_relation(topo, a, b, ca.as_ref(), cb.as_ref(), tol);

        // Identity requires mutual geometric containment certificates, the
        // same operand, or equal full-torus carrier parameters.
        if identical {
            return match op {
                BooleanOp::Fuse | BooleanOp::Intersect => Ok(crate::copy::copy_solid(topo, a)?),
                BooleanOp::Cut => Err(crate::OperationsError::EmptyResult {
                    reason: "Cut of identical solids".into(),
                }),
            };
        }
        // GFA also misbuilds some enclosed torus/tool pairs, while primitive
        // merge shortcuts can replace cropped regions with complete carriers.
        // Neither vertex acceptance nor a closed result proves the material.
        // Keep these unqualified pairs on the disclosed fallback/refusal path.
        if uncertified_carrier_relation {
            // A complete outer bound can still prove that the actual trimmed
            // operands are separated. Preserve their geometry before any
            // classifier-based primitive rebuild or approximate fallback.
            if certified_solids_clear_gap(topo, a, b, tol.linear)
                && (op != BooleanOp::Intersect || corners_stay_within(topo, [a, b], tol.linear))
            {
                return match op {
                    BooleanOp::Cut => Ok(crate::copy::copy_solid(topo, a)?),
                    BooleanOp::Fuse => {
                        let copied_a = crate::copy::copy_solid(topo, a)?;
                        let copied_b = crate::copy::copy_solid(topo, b)?;
                        crate::compound_ops::merge_disjoint_solids(topo, &[copied_a, copied_b])
                    }
                    BooleanOp::Intersect => Ok(topo.add_empty_solid()),
                };
            }
            // Separated along a plane, or by a torus's hole or a spherical
            // cavity, by a clear gap the world boxes cannot show (see
            // `separation`): the common material is empty.
            #[cfg(not(target_arch = "wasm32"))]
            if probe_separation && separation::interiors_disjoint(topo, a, b, tol.linear) {
                return Ok(topo.add_empty_solid());
            }
            let remus_math::context::FallbackPolicy::AllowApproximate { budget } = context.fallback
            else {
                return Err(exact_only_refusal(
                    "the operands' carriers stand in a relation the engine does not certify",
                ));
            };
            *used_fallback = true;
            return run_mesh_fallback(topo, op, a, b, budget, tol, opts);
        }
        // Containment shortcuts:
        // - Fuse/Intersect with either containment direction: copy the
        //   appropriate solid.
        // - Cut with A ⊆ B: result is empty (A is fully removed). Return
        //   EmptyResult explicitly — without this short-circuit, GFA falls
        //   back to producing a degenerate vol=0 solid that callers
        //   mistake for a real result, breaking volume invariants like
        //   `vol((A-B) ∪ (A∩B)) = vol(A)`.
        // - Cut with B ⊂ A: defer to GFA (produces hollow solid).
        // The containment reads the stored boundary: where the blank's
        // carriers meet farther out than that, the pipeline decides.
        if op == BooleanOp::Cut && a_in_b && !b_in_a && corners_stay_within(topo, [a], tol.linear) {
            return Err(crate::OperationsError::EmptyResult {
                reason: "Cut with target fully contained in tool".into(),
            });
        }
        // Cut with the tool strictly inside the blank: build the hollow result
        // (blank + a reversed copy of the tool as a cavity shell) directly.
        // GFA's no-intersection assembly drops fully-contained cone/torus
        // tools; the cavity is exactly the tool's reversed shell, so construct
        // it here only when complete tool geometry is certified strictly inside.
        if op == BooleanOp::Cut
            && b_in_a
            && !a_in_b
            && let Some(classifier) = ca.as_ref()
        {
            let tool_simple = topo.solid(b)?.inner_shells().is_empty();
            if tool_simple
                && solid_strictly_inside(topo, b, a, classifier, tol)
                && let Ok(result) = build_contained_cut_hollow(topo, a, b)
                && validate_boolean_result_with_tolerance(topo, result, tol).is_ok()
            {
                return Ok(result);
            }
        }
        if (b_in_a || a_in_b) && op != BooleanOp::Cut {
            return match (op, b_in_a, a_in_b) {
                (BooleanOp::Fuse, true, _) => Ok(crate::copy::copy_solid(topo, a)?),
                (BooleanOp::Fuse, _, true) => Ok(crate::copy::copy_solid(topo, b)?),
                (BooleanOp::Intersect, true, _) => Ok(crate::copy::copy_solid(topo, b)?),
                (BooleanOp::Intersect, _, true) => Ok(crate::copy::copy_solid(topo, a)?),
                _ => Err(crate::OperationsError::InvalidInput {
                    reason: "containment shortcut: unexpected state".into(),
                }),
            };
        }

        if let Some(result) =
            local_cut::try_section(topo, op, [a, b], [ca.as_ref(), cb.as_ref()], tol)?
        {
            return Ok(result);
        }

        // Coaxial-cylinder merge shortcut: when both A and B are simple
        // cylinder solids (cylinder + 2 planar caps) with the same axis,
        // origin and radius, fuse/intersect collapse to a single cylinder
        // spanning the combined / overlapping axial range. Bypasses GFA's
        // cap-on-cap and lateral-SD coplanar handling, which currently
        // falls through to a non-manifold mesh fallback.
        if let (
            Some(remus_algo::classifier::AnalyticClassifier::Cylinder {
                origin: oa,
                axis: aa,
                radius: ra,
                z_min: za_min,
                z_max: za_max,
            }),
            Some(remus_algo::classifier::AnalyticClassifier::Cylinder {
                origin: ob,
                axis: ab,
                radius: rb,
                z_min: zb_min,
                z_max: zb_max,
            }),
        ) = (ca.as_ref(), cb.as_ref())
        {
            // Axes coincide (same line) when directions are parallel AND
            // the origin offset is parallel to the axis (no perpendicular
            // component beyond linear tolerance).
            let same_axis_dir = aa.dot(*ab) > 1.0 - tol.angular;
            let origin_offset = *ob - *oa;
            let along_axis = origin_offset.dot(*aa);
            let perpendicular = origin_offset - *aa * along_axis;
            let coaxial = same_axis_dir && perpendicular.length() < tol.linear;
            let same_radius = (ra - rb).abs() < tol.linear;
            if coaxial && same_radius {
                // Translate B's z-range into A's axis frame.
                let za = (*za_min, *za_max);
                let zb = (*zb_min + along_axis, *zb_max + along_axis);
                let rim_turn = match exact_circle_turn_on_solid(topo, a)? {
                    Some(turn) => Some(turn),
                    None => exact_circle_turn_on_solid(topo, b)?,
                };
                if let Some(result) =
                    coaxial_cylinder_shortcut(topo, op, *oa, *aa, *ra, za, zb, rim_turn, tol)?
                {
                    return Ok(result);
                }
            }
        }

        // Coaxial-cone merge shortcut: two frustums on the same conical
        // surface (shared apex, axis, and tan(half_angle) = r/z ratio)
        // collapse to a single frustum spanning the combined axial range.
        if let (
            Some(
                ca @ remus_algo::classifier::AnalyticClassifier::Cone {
                    origin: oa,
                    axis: aa,
                    z_min: za_min,
                    z_max: za_max,
                    ..
                },
            ),
            Some(
                cb @ remus_algo::classifier::AnalyticClassifier::Cone {
                    origin: ob,
                    axis: ab,
                    z_min: zb_min,
                    z_max: zb_max,
                    ..
                },
            ),
        ) = (ca.as_ref(), cb.as_ref())
        {
            let same_axis_dir = aa.dot(*ab) > 1.0 - tol.angular;
            let same_apex = (*oa - *ob).length() < tol.linear;
            let slope_a = cone_rebuild_slope(ca, tol);
            let slope_b = cone_rebuild_slope(cb, tol);
            let same_half_angle = match (slope_a, slope_b) {
                (Some(sa), Some(sb)) => (sa - sb).abs() < tol.linear,
                _ => false,
            };
            if let (true, Some(slope)) = (same_axis_dir && same_apex && same_half_angle, slope_a) {
                let rim_turn = match exact_circle_turn_on_solid(topo, a)? {
                    Some(turn) => Some(turn),
                    None => exact_circle_turn_on_solid(topo, b)?,
                };
                if let Some(result) = coaxial_cone_shortcut(
                    topo,
                    op,
                    *oa,
                    *aa,
                    slope,
                    (*za_min, *za_max),
                    (*zb_min, *zb_max),
                    rim_turn,
                    tol,
                )? {
                    return Ok(result);
                }
            }
        }

        // Axis-aligned box-pair shortcut: when both A and B classify as
        // Box (analytic classifier infers axis-aligned bounds), Fuse and
        // Intersect can be computed exactly via AABB algebra. Bypasses
        // GFA so chained operations get clean fresh-primitive topology
        // rather than residual GFA splits that confuse subsequent steps.
        if let (
            Some(remus_algo::classifier::AnalyticClassifier::Box {
                min: a_min,
                max: a_max,
            }),
            Some(remus_algo::classifier::AnalyticClassifier::Box {
                min: b_min,
                max: b_max,
            }),
        ) = (ca.as_ref(), cb.as_ref())
        {
            if let Some(result) = box_pair_shortcut(topo, op, *a_min, *a_max, *b_min, *b_max, tol)?
            {
                return Ok(result);
            }
            #[cfg(not(target_arch = "wasm32"))]
            if op == BooleanOp::Fuse {
                use remus_math::aabb::Aabb3;
                fuse_boxes = Some([
                    Aabb3 {
                        min: *a_min,
                        max: *a_max,
                    },
                    Aabb3 {
                        min: *b_min,
                        max: *b_max,
                    },
                ]);
            }
        }

        #[cfg(not(target_arch = "wasm32"))]
        if op == BooleanOp::Intersect {
            use empty_proof::generator::{Support, assess};
            match assess(topo, [a, b], [ca.as_ref(), cb.as_ref()], tol) {
                Support::Empty => return Ok(topo.add_empty_solid()),
                // An axis-aligned generator can hide a real wedge inside
                // the box contact margin. Require a strict gap instead.
                Support::Unresolved => box_margin = 0.,
                Support::Other => {}
            }
        }

        // A shared placement can hide a separating face from the world
        // AABBs. Prove emptiness here: a failed assembly with no selected
        // faces would not by itself establish an empty intersection.
        if op == BooleanOp::Intersect
            && let (Some(ca), Some(cb)) = (&ca, &cb)
            && polyhedra_separated(topo, a, b, ca, cb, tol.linear)
        {
            return Ok(topo.add_empty_solid());
        }
        // The same witness for a complete torus: a polyhedron face plane the
        // torus clears, touching included (a slab tangent to its equator).
        if op == BooleanOp::Intersect
            && let (Some(ca), Some(cb)) = (&ca, &cb)
            && torus_polyhedron_separated(topo, a, b, ca, cb, tol.linear)
        {
            return Ok(topo.add_empty_solid());
        }

        // Box-sphere intersect shortcut: when one input classifies as an
        // axis-aligned `Box` and the other as a `Sphere`, the Intersect
        // result has a closed analytic form in two common cases:
        //   - sphere fully inside box → result is a copy of the sphere
        //   - exactly 3 of the 6 box planes cut the sphere (their meeting
        //     corner sits at or inside the sphere) → spherical "octant"
        //     bounded by 3 quarter-disc box sub-faces + 1 spherical patch
        // Other configurations fall through to GFA.
        //
        // Cut/Fuse aren't covered here yet — they need outer/inner shell
        // construction (Cut: box with spherical hole) or full periodic-
        // sphere handling (Fuse: box with spherical bulge), both larger
        // than this shortcut warrants.
        if op == BooleanOp::Intersect {
            let (box_args, sphere_args) = match (ca.as_ref(), cb.as_ref()) {
                (
                    Some(remus_algo::classifier::AnalyticClassifier::Box {
                        min: bmin,
                        max: bmax,
                    }),
                    Some(remus_algo::classifier::AnalyticClassifier::Sphere { center, radius }),
                ) => (Some((*bmin, *bmax)), Some((*center, *radius))),
                (
                    Some(remus_algo::classifier::AnalyticClassifier::Sphere { center, radius }),
                    Some(remus_algo::classifier::AnalyticClassifier::Box {
                        min: bmin,
                        max: bmax,
                    }),
                ) => (Some((*bmin, *bmax)), Some((*center, *radius))),
                _ => (None, None),
            };
            if let (Some((bmin, bmax)), Some((sc, sr))) = (box_args, sphere_args) {
                let segs = remus_topology::explorer::solid_vertices(topo, a)?
                    .len()
                    .max(remus_topology::explorer::solid_vertices(topo, b)?.len())
                    .max(16);
                if let Some(result) =
                    box_sphere_intersect_shortcut(topo, bmin, bmax, sc, sr, segs, tol)?
                {
                    return Ok(result);
                }
            }
        }

        // Concentric-sphere merge shortcut: when both A and B classify as
        // Sphere with coincident centers, Fuse and Intersect collapse to a
        // single sphere by radius algebra. Bypasses GFA's coplanar-pole
        // handling (which currently routes spheres through the same SD
        // pipeline that flakes on coaxial cylinders pre-#541).
        //
        // Cut intentionally falls through to GFA: subtracting an inner
        // sphere from an outer one yields a hollow ball, whose topology
        // (outer shell + inner shell) requires builder support beyond the
        // single-sphere primitive used here.
        if let (
            Some(remus_algo::classifier::AnalyticClassifier::Sphere {
                center: ca_center,
                radius: ra,
            }),
            Some(remus_algo::classifier::AnalyticClassifier::Sphere {
                center: cb_center,
                radius: rb,
            }),
        ) = (ca.as_ref(), cb.as_ref())
        {
            let coincident = (*ca_center - *cb_center).length() < tol.linear;
            if coincident
                && let Some(result) =
                    concentric_sphere_shortcut(topo, op, a, b, *ca_center, *ra, *rb, tol)?
            {
                return Ok(result);
            }
        }

        // Coaxial-torus merge shortcut: when both A and B classify as Torus
        // with the same center, axis (parallel/antiparallel), and major
        // radius, Fuse and Intersect collapse to a single torus by minor
        // radius algebra. Same family as the concentric-sphere shortcut
        // above; sidesteps GFA's torus same-domain handling for the
        // common shared-major case.
        if let (
            Some(remus_algo::classifier::AnalyticClassifier::Torus {
                center: ca_center,
                axis: aa,
                major_radius: maj_a,
                minor_radius: min_a,
            }),
            Some(remus_algo::classifier::AnalyticClassifier::Torus {
                center: cb_center,
                axis: ab,
                major_radius: maj_b,
                minor_radius: min_b,
            }),
        ) = (ca.as_ref(), cb.as_ref())
        {
            let coincident = (*ca_center - *cb_center).length() < tol.linear;
            // Allow either axis orientation — a torus with axis +z is the
            // same surface as the same torus with axis -z (the small-circle
            // sweep is symmetric about the central plane).
            let coaxial = aa.dot(*ab).abs() > 1.0 - tol.angular;
            let same_major = (maj_a - maj_b).abs() < tol.linear;
            if coincident
                && coaxial
                && same_major
                && let Some(result) = coaxial_torus_shortcut(
                    topo, op, a, b, *ca_center, *aa, *maj_a, *min_a, *min_b, tol,
                )?
            {
                return Ok(result);
            }
        }
    }

    // If the curvature-aware AABBs of A and B are separated on any axis
    // by more than linear tolerance, the solids provably do not overlap
    // and their intersection is the empty set. Containment shortcuts have
    // already run above (a contained solid has overlapping, not separated,
    // AABBs), so reaching here with separated boxes is an exact witness.
    // The boxes are conservative outer bounds, so box non-overlap implies
    // solid non-overlap. Symmetric in A and B by construction.
    if op == BooleanOp::Intersect {
        let bb_a = crate::measure::conservative_solid_bounding_box(topo, a).ok();
        let bb_b = crate::measure::conservative_solid_bounding_box(topo, b).ok();
        if let Some((a_box, b_box)) = bb_a.zip(bb_b)
            && aabbs_separated(&a_box, &b_box, box_margin)
            && corners_stay_within(
                topo,
                [a, b],
                0.5 * (aabb_gap(&a_box, &b_box).max(0.0) + tol.linear),
            )
        {
            return Ok(topo.add_empty_solid());
        }
        // Operands apart by a clear gap the boxes cannot show (along an
        // oblique plane, in a torus's hole, in a spherical cavity) have an
        // empty intersection. The pipeline below cannot prove that: an
        // assembly that selects no faces only reports its own
        // classification. The certificate is a lower bound past the
        // tolerance and both operands' stored uncertainty, so touching or
        // nearly touching operands keep this path (see `separation`).
        #[cfg(not(target_arch = "wasm32"))]
        if probe_separation && separation::interiors_disjoint(topo, a, b, tol.linear) {
            log::debug!("Intersect short-circuited: operands are certified apart");
            return Ok(topo.add_empty_solid());
        }
    }

    // Disjoint-fuse fast path: when A and B are provably spatially disjoint,
    // their union is a multi-region solid — the same result GFA produces for
    // disjoint inputs, but built by a cheap shell merge instead of the full
    // pavefiller/assembly pipeline. This is what makes a pairwise-accumulate
    // loop over many disjoint pieces (e.g. one tapered foot per gridfinity
    // cell) scale linearly: each fuse onto the growing accumulator short-
    // circuits here.
    //
    // Disjointness is decided per connected component (not per whole-solid
    // bbox): the accumulator spans many pieces, so its overall box overlaps
    // the next piece's box even when no piece actually touches. Component
    // boxes are conservative outer bounds, and the gap test uses a positive
    // tolerance margin, so the path only fires on a clear gap — touching or
    // overlapping operands fall through to GFA, which welds the shared
    // geometry. The result is independent of the inputs (each operand is
    // deep-copied before merging), preserving the boolean contract.
    // Disjoint-cut fast path, the Cut twin of the fuse path above and resting
    // on the same witness: `A - B = A` whenever `A` and `B` do not meet. That
    // is the definition of set difference, not an approximation, so nothing
    // downstream can improve on returning `A` — while everything downstream
    // can lose to it. Routing a disjoint cut through GFA made the answer
    // depend on how well the pipeline happened to reassemble an untouched
    // solid, and on a sphere it did not: the two hemispheres share their whole
    // equatorial loop, several stages keyed faces on the direction-agnostic
    // edge set, and the operation fell out into the mesh fallback with the
    // exact spherical surfaces replaced by an inscribed polyhedron. The
    // fallback's own deflection is an absolute length, so the damage varied
    // with model scale: -0.286% at r = 10, -38.8% at r = 0.01, and outright
    // refusal ("mesh boolean work limit exceeded") at r = 10 000.
    //
    // Disjointness is decided per connected component with a positive
    // tolerance margin (see `solids_provably_disjoint`), so only a clear gap
    // fires this; touching or overlapping operands fall through to GFA. A tool
    // floating inside the target can never fire it: its boxes nest inside the
    // target's, which is overlap, not separation. The result is a deep copy,
    // so it does not alias the input. (The witness is a pure function of the
    // unchanged topology, so it is evaluated once per call.)
    if op == BooleanOp::Cut && solids_provably_disjoint(topo, a, b, tol.linear) {
        log::debug!("Cut short-circuited: tool is provably disjoint from the blank");
        return crate::copy::copy_solid(topo, a);
    }

    if op == BooleanOp::Fuse && solids_provably_disjoint(topo, a, b, tol.linear) {
        let copy_a = crate::copy::copy_solid(topo, a)?;
        let copy_b = crate::copy::copy_solid(topo, b)?;
        let merged = crate::compound_ops::merge_disjoint_solids(topo, &[copy_a, copy_b])?;
        log::debug!("Fuse short-circuited via disjoint shell merge");
        return Ok(merged);
    }

    // Two opposite disc planes can be a same-domain interface even
    // when the stored half-spaces prove there is no common interior.
    // Only fusion needs the shared wire. Let the builder resolve it and
    // check the complete sphere, preserving the actual face history.
    let cap_pair = remus_algo::cap_relation(topo, a, b, tol);
    if op == BooleanOp::Fuse
        && cap_pair == Some(CapRelation::Separate)
        && opposing_cap_planes(topo, a, b, tol)
    {
        let result = finish_boolean(topo, op, [a, b], context, opts, used_fallback, None)?;
        if !*used_fallback && !crate::validate::validate_solid(topo, result)?.is_valid() {
            return Err(exact_only_refusal("invalid complementary cap union"));
        }
        return Ok(result);
    }
    if let Some(plan) = cap_regions::partition(topo, op, a, b, tol)? {
        if let Some(regions) = plan.build(topo, tol, Some(context))? {
            if regions.is_empty() {
                return Ok(topo.add_empty_solid());
            }
            if let Ok((result, _)) = cap_regions::join(topo, regions) {
                return Ok(result);
            }
        }
        let result = finish_boolean(topo, op, [a, b], context, opts, used_fallback, None)?;
        plan.verify(topo, &[result], tol)?;
        return Ok(result);
    }
    if cap_pair == Some(CapRelation::UnresolvedContact) {
        return Err(exact_only_refusal(
            "cannot distinguish cap contact from a thin lens",
        ));
    }
    // There is no shared interior. At a point contact only a union
    // pinches the result. Preserve the independent topology of both
    // pieces instead of letting selection drop a cap at a sphere seam.
    if matches!(
        cap_pair,
        Some(CapRelation::Separate | CapRelation::ExternalContact)
    ) {
        return match op {
            BooleanOp::Cut => crate::copy::copy_solid(topo, a),
            BooleanOp::Intersect => Ok(topo.add_empty_solid()),
            BooleanOp::Fuse => {
                if cap_pair == Some(CapRelation::ExternalContact) {
                    if !context.allow_touching_results {
                        return Err(tangent_contact_error(context));
                    }
                    remus_algo::gfa::TouchingResults::note_relaxed();
                }
                let left = crate::copy::copy_solid(topo, a)?;
                let right = crate::copy::copy_solid(topo, b)?;
                let union = crate::compound_ops::merge_disjoint_solids(topo, &[left, right])?;
                if !crate::validate::validate_solid(topo, union)?.is_valid() {
                    return Err(exact_only_refusal(
                        "could not validate the separate cap components",
                    ));
                }
                Ok(union)
            }
        };
    }
    let contained = match cap_pair {
        Some(CapRelation::AInsideB) => Some((a, b)),
        Some(CapRelation::BInsideA) => Some((b, a)),
        _ => None,
    };
    if let Some((inner, outer)) = contained {
        // Strict containment makes the entire cap the result, including
        // a hemisphere whose inner wire is the rim of its base disc.
        let keep = match op {
            BooleanOp::Fuse => Some(outer),
            BooleanOp::Intersect => Some(inner),
            BooleanOp::Cut if inner == a => return Ok(topo.add_empty_solid()),
            BooleanOp::Cut => None,
        };
        if let Some(keep) = keep {
            return crate::copy::copy_solid(topo, keep);
        }
    }

    // Recognise flat NURBS walls/edges as analytic planes/lines so the engine's
    // face-face intersections take the exact plane×plane path (the tool's
    // rounded-rect extrude emits straight cavity walls as planar B-splines).
    // Only an operand that actually carries flattenable NURBS is deep-copied
    // and rewritten; operands without any (the common case — primitives and
    // already-analytic solids) are passed through unchanged. This matters for
    // correctness, not just speed: the engine's downstream ordering is keyed on
    // entity ids, so needlessly deep-copying an operand (which renumbers its
    // ids) can perturb volume-sensitive cut/fuse results.
    let flatten_a = solid_has_flattenable_nurbs(topo, a, tol.linear)?;
    let flatten_b = solid_has_flattenable_nurbs(topo, b, tol.linear)?;
    if flatten_a || flatten_b {
        let mut working = topo.clone();
        // The recursion below re-enters this same gate. What bounds it is the
        // fixpoint: `flatten_planar_nurbs_faces` is expected to clear
        // `solid_has_flattenable_nurbs` for every operand it rewrites, so the
        // recursive call finds nothing to flatten and drops through to the
        // engine. That fixpoint holds only while the gate and the pass apply
        // the identical recognizer at the identical tolerance over the identical
        // face set — an unenforced invariant whose failure mode is unbounded
        // recursion, deep-cloning the whole arena at every level, on
        // attacker-supplied import geometry. So verify it per operand instead of
        // trusting it, and recurse only once it is established: with both gates
        // observed false, the recursive call cannot re-enter this block at all,
        // which bounds the depth at one.
        //
        // The verification is the gate itself, not the pass's return value: that
        // return counts flattened FACES only, so a solid whose only flattenable
        // geometry is straight NURBS EDGES reports zero while the gate stays
        // true, and a change-count test would wrongly abandon that case.
        let mut flatten_settled = true;
        let working_a = if flatten_a {
            let copy = crate::copy::copy_solid(&mut working, a)?;
            let _ = flatten_planar_nurbs_faces(&mut working, copy, tol.linear)?;
            flatten_settled &= !solid_has_flattenable_nurbs(&working, copy, tol.linear)?;
            copy
        } else {
            a
        };
        let working_b = if flatten_b {
            let copy = crate::copy::copy_solid(&mut working, b)?;
            let _ = flatten_planar_nurbs_faces(&mut working, copy, tol.linear)?;
            flatten_settled &= !solid_has_flattenable_nurbs(&working, copy, tol.linear)?;
            copy
        } else {
            b
        };
        if flatten_settled {
            let working_result = boolean_with_operation_context(
                &mut working,
                op,
                working_a,
                working_b,
                context,
                opts,
                used_fallback,
            )?;
            // The empty solid has no shell the copy could build. Only an
            // exact empty is carried over: the mesh fallback also reads one
            // where its deflection is wider than the shared material, and
            // the copy keeps refusing that.
            if !*used_fallback && working.is_empty_solid(working_result) {
                return Ok(topo.add_empty_solid());
            }
            return crate::copy::copy_solid_between(&working, topo, working_result);
        }
        // Recognising flat NURBS as analytic is an optimisation, not a
        // correctness requirement, so degrade to the unflattened engine path
        // below. Erroring here would convert a latent hang into a user-visible
        // failure on geometry the engine can still process. The arena clone is
        // released with this block, before the engine runs.
        note_flatten_guard_trip();
        log::warn!(
            "flatten pre-pass left flattenable NURBS on an operand; \
             running the boolean without the analytic-recognition pre-pass"
        );
    }
    #[cfg(not(target_arch = "wasm32"))]
    if let Some(boxes) = fuse_boxes {
        return box_fuse::attempt(topo, [a, b], boxes, context, |topo, clipped| {
            finish_boolean(topo, op, [a, b], context, opts, used_fallback, clipped)
        });
    }
    finish_boolean(topo, op, [a, b], context, opts, used_fallback, None)
}

// The native box candidate and the general solver share the complete
// acceptance path. Only the latter may proceed to secondary strategies.
#[allow(clippy::too_many_lines)]
fn finish_boolean(
    topo: &mut Topology,
    op: BooleanOp,
    [a, b]: [SolidId; 2],
    context: &remus_math::context::OperationContext,
    opts: &BooleanOptions,
    used_fallback: &mut bool,
    clipped: Option<SolidId>,
) -> Result<SolidId, crate::OperationsError> {
    let tol = context.tolerance;
    let algo_op = match op {
        BooleanOp::Fuse => remus_algo::bop::BooleanOp::Fuse,
        BooleanOp::Cut => remus_algo::bop::BooleanOp::Cut,
        BooleanOp::Intersect => remus_algo::bop::BooleanOp::Intersect,
    };
    let gfa_start = timer_now();
    // This call's dropped section chains (see `SectionDropScope`).
    let drops = remus_algo::gfa::SectionDropScope::enter();
    let exact_attempt = remus_topology::transaction::RollbackSnapshot::capture(topo);
    // What the exact pipeline stopped on, for the refusal's message.
    let exact_cause: Option<String>;
    let candidate = clipped.map_or_else(
        || {
            crate::performance::bump_boolean_route(crate::performance::BooleanRoute::GeneralGfa);
            remus_algo::gfa::boolean_for_healing(topo, algo_op, a, b, context)
                .map(|(solid, check)| (solid, Some(check)))
        },
        |solid| Ok((solid, None)),
    );
    match candidate {
        Ok((result, check)) => {
            if let Err(error) = require_chart_certificates(&drops) {
                // Reject and rewind the uncertified EXACT candidate. The
                // caller's disclosed mesh policy remains available; neither
                // the rejected topology nor its Exact quality can escape.
                exact_attempt.restore(topo);
                if clipped.is_some() {
                    return Err(error);
                }
                // A chart left incomplete by a thin cap lens phase FF dropped
                // (a pin's rim entering the next pin's cap between the
                // sampled points) is retried with the lens kept, as a
                // failed exact path below is; the retry's result meets every
                // gate this one did.
                if drops.thin_cap_lenses() > 0
                    && !remus_algo::gfa::ThinCapLensKeep::active()
                    && let Some(result) = retry_with_thin_cap_lenses(topo, op, a, b, context, opts)?
                {
                    return Ok(result);
                }
                let remus_math::context::FallbackPolicy::AllowApproximate { budget } =
                    context.fallback
                else {
                    return Err(error);
                };
                context.check_cancelled()?;
                *used_fallback = true;
                return run_mesh_fallback(topo, op, a, b, budget, tol, opts);
            }
            exact_attempt.commit(topo);
            // An open section chain dropped inside a face leaves that face
            // whole on an incomplete section set, and so does a certified
            // crossing whose section phase FF left out; such a result must
            // also show no material contradiction (see `material_witness`).
            let material = material_witness::MaterialChecks::of(&drops);
            let result_faces = remus_topology::explorer::solid_faces(topo, result)?.len();
            // Narrow-phase empty intersect: overlapping AABBs but the engine
            // selected no faces for the common region (e.g. boxes whose boxes
            // overlap by tolerance but whose interiors do not). This is the
            // authoritative witness of an empty intersection — unless a
            // section was left out, when the empty set must not contradict
            // material both operands hold either.
            if op == BooleanOp::Intersect
                && result_faces == 0
                && check
                    .as_ref()
                    .is_none_or(|c| c.verify(topo, result).is_ok())
                && material.agree(topo, op, a, b, &[], tol)
                && corners_stand(topo, [a, b], &[], tol)
            {
                log::info!(
                    "GFA intersect empty in {:.1}ms (no common faces)",
                    timer_elapsed_ms(gfa_start)
                );
                return Ok(topo.add_empty_solid());
            }
            if result_faces > 0 {
                let _ = crate::heal::remove_degenerate_edges(topo, result, tol.linear)?;
                // Strip out-and-back wire spurs left by the GFA wire builder on
                // U-shaped (single-opening-notch) faces — they over-connect the
                // opening edge and inflate volume (issue #801 slot fuse).
                let _ = crate::heal::remove_wire_spurs(topo, result)?;
                // A coincident-junction fuse can leave duplicate junction-wire
                // edges (one per argument) that differ by sub-micron loft noise
                // → free edges. Merge those coincident duplicates. Gated on the
                // shell actually being open so clean results keep exact topology.
                if has_free_edges(topo, result)? {
                    // Best-effort: an error here shouldn't abort the boolean,
                    // but it's useful signal on an already-broken shell.
                    if let Err(e) = unify_coincident_boundary_edges(
                        topo,
                        result,
                        (tol.linear * 10.0).max(COINCIDENT_BOUNDARY_FLOOR_MM),
                    ) {
                        log::debug!("unify_coincident_boundary_edges failed: {e}");
                    }
                }
                // Material the GFA left meeting itself along an edge uses
                // it four ways. A caller that allows touching results gets
                // each material sector round it its own copy of the edge,
                // so the gates below read a manifold boundary touching
                // itself along coincident edges.
                if context.allow_touching_results {
                    let split = touching::split_touching_edges(topo, result, tol.linear)?;
                    if split > 0 {
                        remus_algo::gfa::TouchingResults::note_relaxed();
                        log::debug!("touching result: {split} shared edge(s) split between lumps");
                    }
                }
                // Check Euler before unify_faces — if already valid, skip
                // unify to avoid its face-merging bugs (non-manifold edges).
                let (f_pre, e_pre, v_pre) =
                    remus_topology::explorer::solid_entity_counts(topo, result)?;
                #[allow(clippy::cast_possible_wrap)]
                let euler_pre = (v_pre as i64) - (e_pre as i64) + (f_pre as i64);

                // If Euler>2, try merging duplicate vertices before unify.
                // This fixes the flush-face case where duplicate vertices at
                // cross-rank positions inflate V.
                let merged_vertices = euler_pre > 2;
                if merged_vertices {
                    // Best-effort: don't abort on merge failure
                    let _ = merge_result_vertices(topo, result, tol);
                }

                // Re-count only when the merge above ran; otherwise the counts
                // are unchanged from the pre-merge measurement (the merge is the
                // only mutation in between).
                let (f2, e2, v2) = if merged_vertices {
                    remus_topology::explorer::solid_entity_counts(topo, result)?
                } else {
                    (f_pre, e_pre, v_pre)
                };
                #[allow(clippy::cast_possible_wrap)]
                let euler_pre2 = (v2 as i64) - (e2 as i64) + (f2 as i64);

                // Hollow results (a Cut whose tool sits strictly inside the
                // target) arrive from GFA with the cavity assembled as inner
                // shells. Each closed genus-0 cavity shell adds 2 to V-E+F,
                // so the Euler acceptance below must compare against
                // 2 + 2*K instead of 2. Entity counts above already include
                // inner-shell entities via `solid_entity_counts`.
                #[allow(clippy::cast_possible_wrap)]
                let inner_shell_surplus = 2 * (topo.solid(result)?.inner_shells().len() as i64);

                // Hole-aware Euler: a face with L inner wire loops raises V-E+F
                // by L (Euler-Poincare: V-E+F-L = 2(1-g)), so a valid genus-0
                // result with holed faces (e.g. a fuse leaving circular holes in
                // box faces) has euler = 2 + L. Compute the inner-wire surplus
                // once here so both the unify decision and the acceptance gate
                // use the same hole-aware balance — otherwise a result that
                // deviates from euler==2 solely because of inner wires would
                // still trigger an unnecessary unify_faces pass.
                let inner_wire_count_pre = solid_inner_wire_count(topo, result)?;
                // Deliberately single-component: this only decides whether to
                // run `unify_faces`, and that pass can mangle a legitimate
                // N-piece result, so widening the bound here would change which
                // multi-region results get unified — a separate question from
                // acceptance, and one the calibrated foils cover.
                let euler_balanced_pre = (euler_pre2 - inner_shell_surplus == 2
                    && inner_wire_count_pre == 0)
                    || euler_balanced(euler_pre2 - inner_shell_surplus, inner_wire_count_pre, 1);

                // Run unify_faces if the (hole-aware) Euler is off OR if the
                // topology has 3+-face junctions, which can occur with a
                // balanced Euler when overlapping coplanar faces cancel in
                // V-E+F counting. The same-domain detection in the assembler
                // only pairs faces across opposing ranks with identical edge
                // sets, so within-rank or different-boundary overlaps slip
                // through; unify_faces is the safety net for those (issue #696).
                // `is_closed_manifold` is a whole-solid walk. It is needed both
                // here (to decide unify) and again after unify (the acceptance
                // gate). Compute the pre-unify value at most once, and reuse it
                // for the gate when unify changes nothing. It is only evaluated
                // when `euler_balanced_pre` holds (otherwise `||` short-circuits
                // and `needs_unify` is already true).
                let manifold_pre = if euler_balanced_pre {
                    Some(is_closed_manifold(topo, result)?)
                } else {
                    None
                };
                // Multi-component operands (e.g. the lite base's 16 disjoint
                // feet before their web joins them) balance at 2*N, which the
                // single-component check above can never see — without this,
                // `unify_faces` runs on a perfectly clean N-piece result and
                // its edits break the manifold it was meant to repair.
                let (multi_balanced_pre, manifold_pre) = if euler_balanced_pre {
                    (false, manifold_pre)
                } else {
                    let comps = crate::boolean::assembly::face_components(topo, result);
                    #[allow(clippy::cast_possible_wrap)]
                    let expected = (comps.len() as i64) * 2;
                    if comps.len() >= 2
                        && euler_pre2 + shared_vertex_surplus(topo, &comps)?
                            - inner_shell_surplus
                            - inner_wire_count_pre
                            == expected
                        && components_are_disjoint_pieces(topo, &comps)
                    {
                        let m = is_closed_manifold(topo, result)?;
                        (m, Some(m))
                    } else {
                        (false, None)
                    }
                };
                let needs_unify =
                    !(euler_balanced_pre || multi_balanced_pre) || manifold_pre == Some(false);
                let mut unified = false;
                if needs_unify {
                    for _ in 0..3 {
                        if crate::heal::unify_faces(topo, result)? == 0 {
                            break;
                        }
                        unified = true;
                    }
                }
                // Re-count only when unify actually merged faces; otherwise the
                // counts are unchanged from the (post-merge) measurement above.
                let (f, e, v) = if unified {
                    remus_topology::explorer::solid_entity_counts(topo, result)?
                } else {
                    (f2, e2, v2)
                };
                #[allow(clippy::cast_possible_wrap)]
                let euler = (v as i64) - (e as i64) + (f as i64);
                // Free edges in an Intersect result mean faces were dropped
                // (e.g. a tolerance-thin sliver kept only some of its
                // bounding faces) — reject even when Euler accidentally
                // balances. Cut and Fuse keep the legacy lenient gate: some
                // coplanar cut/fuse results carry boundary edges yet are
                // still the best available output (the mesh fallback loses
                // more volume than the open GFA shell does).
                let open_shell_ok = op != BooleanOp::Intersect || !has_free_edges(topo, result)?;
                // Hole-aware Euler acceptance: re-measure the inner-wire surplus
                // after unify (which can merge faces and change wire counts) and
                // accept euler - L == 2 - 2g for genus g >= 0. The holed/genus
                // acceptance additionally requires a closed manifold so that
                // accidental cancellations (open shells whose missing faces
                // offset the inner-wire surplus) still fail safe to the mesh
                // fallback. Reuse the pre-unify count when unify made no change.
                let inner_wire_count = if unified {
                    solid_inner_wire_count(topo, result)?
                } else {
                    inner_wire_count_pre
                };
                let caps_ok = check.is_none_or(|c| c.verify(topo, result).is_ok());
                // `is_closed_manifold` walks every face/edge of the result; the
                // hollow gate, the genus-acceptance gate, and the multi-region
                // gate below all need it on the same (post-unify) topology, so
                // compute it once. Reuse the pre-unify value when it was already
                // computed AND unify changed nothing — the only intervening
                // mutation. Propagating a topology-query error with `?` here is
                // equivalent to the old multi-region `unwrap_or(false)`: that
                // call ran on this same solid, so an error would have surfaced
                // at the hollow gate (reached first) regardless.
                //
                // `inner_shell_surplus` counts cavity shells (2 per genus-0
                // cavity), which are NOT outer-shell components: a hollow box
                // has one outer component plus one cavity shell, while a
                // two-piece solid has two outer components and no cavities.
                // The single-component gate above already subtracted the
                // surplus; the multi-region gate below must compare the
                // outer-component count against the Euler balance NET of
                // cavities, or every hollow multi-piece result is rejected
                // into the mesh fallback (which cannot represent cavities).
                let closed_manifold = match manifold_pre {
                    Some(m) if !unified => m,
                    _ => is_closed_manifold(topo, result)?,
                };
                // A hollow result must additionally have every shell closed:
                // a missing cavity face could otherwise cancel against the
                // inner-shell surplus and balance Euler by accident.
                let hollow_ok = inner_shell_surplus == 0 || closed_manifold;
                let euler_eff = euler - inner_shell_surplus;
                let euler_ok = hollow_ok
                    && ((euler_eff == 2 && inner_wire_count == 0)
                        || (euler_balanced(euler_eff, inner_wire_count, 1) && closed_manifold));
                let material_ok = |topo: &Topology| {
                    material.agree(topo, op, a, b, &[result], tol)
                        && corners_stand(topo, [a, b], &[result], tol)
                        && split_rims_are_trimmed(topo, [a, b], result)
                        && edge_carriers::OperandEdges::new(&[a, b], tol).admit(topo, result)
                };
                if caps_ok
                    && euler_ok
                    && open_shell_ok
                    && operands_are_represented(topo, op, result, a, b, tol)
                    && result_within_operand_bounds(topo, op, result, a, b, tol)
                    && validate_boolean_result_with_tolerance(topo, result, tol).is_ok()
                    && material_ok(topo)
                {
                    refuse_tangent_line_contact(topo, op, a, b, result, context)?;
                    log::info!(
                        "GFA boolean succeeded in {:.1}ms ({result_faces} faces)",
                        timer_elapsed_ms(gfa_start)
                    );
                    return Ok(result);
                }
                // Multi-region manifold result (e.g., a Cut that splits a
                // solid into N spatially-disjoint pieces). N independently
                // closed manifolds have combined Euler = 2*N. Falling back
                // to mesh boolean would collapse the disjoint pieces into
                // a single region's volume (the `cut with simplify`
                // returning vol 166 instead of 1000 symptom).
                //
                // Gate: every edge must be shared by exactly 2 faces
                // (closed-manifold) AND the components must be pairwise
                // spatially disjoint (AABBs do not overlap). The latter
                // distinguishes a "cut into N pieces" from a hollow solid
                // (outer surface + cavity surface — same number of
                // components, same Euler relation, but AABBs overlap).
                // N closed manifolds satisfy `V - E + F - inner_wires =
                // 2 * (N - genus)`, which this gate pins at the genus-0 case
                // `... = 2 * N` (as it always has — a handled piece is left to
                // the mesh fallback). The hole term, however, is NOT optional:
                // a piece carrying a blind pocket (a face with an inner wire)
                // shifts raw Euler away from 2*N even at genus 0, so comparing
                // raw Euler here rejected every pocketed piece. This mirrors the
                // `euler_balanced` correction the single-component gate above
                // applies — which is why the bound below is `2 * components`
                // rather than an equality against it.
                //
                // Cavity shells are not outer components, so a hollow
                // multi-piece result balances at `2 * components +
                // inner_shell_surplus`, not `2 * components`: the hollow box
                // above measures V-E+F = 6 over 2 outer components because
                // its cavity contributes its own +2. Compare net of the
                // surplus or the gate rejects exactly the hollow results it
                // must accept (routing them to the mesh fallback, which
                // cannot represent cavities at all).
                let components_vec = crate::boolean::assembly::face_components(topo, result);
                let components = components_vec.len();
                // Lumps that touch at a point share that vertex: the
                // whole-solid V counts it once, while each lump's own
                // V - E + F = 2 counts it once per lump (B53). Balance the
                // component-wise sum, as the operations validator does.
                let euler_components = euler + shared_vertex_surplus(topo, &components_vec)?;
                // For Cut, also verify no component is a "B-interior piece" —
                // GFA can produce N closed manifolds where one of them is the
                // tool's interior (sphere - cylinder example: 3 pieces =
                // top cap + bottom cap + cylinder interior). Sample a point
                // inside each component's AABB and classify against B; if any
                // sits inside B, the GFA result included the cut-out piece
                // and should be rejected. Fuse/Intersect don't have this
                // failure mode.
                let cut_safe = op != BooleanOp::Cut
                    || remus_algo::classifier::try_build_analytic_classifier_with_tolerance(
                        topo, b, tol,
                    )
                    .as_ref()
                    .is_none_or(|cls_b| {
                        all_component_centers_outside(topo, result, &components_vec, cls_b, tol)
                    });
                // Intersect's mirror hazard: GFA could emit a piece that is not
                // part of A∩B at all. Reject when any component's AABB-centre
                // sample classifies OUTSIDE either operand — an intersection
                // piece must lie inside both. The winding-number classifier
                // (unlike the analytic one) handles multi-piece operands, the
                // very case this acceptance exists for; a classification error
                // rejects (this acceptance is purely an optimization, so
                // unclassifiable geometry keeps the old fallback behaviour).
                // `OnBoundary` passes — thin clip pieces legitimately touch
                // the operand boundaries. The centre need not be interior to a
                // concave piece, but that failure direction only REJECTS a
                // valid result into the mesh fallback (the status quo), the
                // same posture `cut_safe` already accepts.
                let intersect_safe = op != BooleanOp::Intersect
                    || intersect_multi_region_semantically_safe(topo, result, a, b, tol);
                // Fuse shares this gate: fusing a tool into ONE piece of a
                // multi-component operand (the lite base's 16 disjoint feet
                // before their web joins them) legitimately leaves N disjoint
                // closed manifolds, which the single-component Euler gate above
                // can never accept. The same conditions apply; `cut_safe`'s
                // B-interior probe is Cut-specific and passes vacuously here.
                // Intersect joins for the same reason: clipping a multi-piece
                // operand (the lite void against a divider-column prism)
                // legitimately yields N disjoint chunks.
                if caps_ok && matches!(op, BooleanOp::Cut | BooleanOp::Fuse | BooleanOp::Intersect)
                    && components >= 2
                    && euler_balanced(
                        euler_components - inner_shell_surplus,
                        inner_wire_count,
                        i64::try_from(components).unwrap_or(i64::MAX),
                    )
                    && components_are_disjoint_pieces_around(
                        topo,
                        &components_vec,
                        &void_face_sets(topo, result),
                    )
                    && cut_safe
                    && intersect_safe
                    // Reuse the `closed_manifold` computed above: nothing between
                    // it and here mutates the result (only read-only component
                    // and classifier queries run in between).
                    && closed_manifold
                    && operands_are_represented(topo, op, result, a, b, tol)
                    && result_within_operand_bounds(topo, op, result, a, b, tol)
                    && validate_disjoint_lumps_result(topo, result, tol).is_ok()
                    && material_ok(topo)
                {
                    refuse_tangent_line_contact(topo, op, a, b, result, context)?;
                    log::info!(
                        "GFA multi-region succeeded in {:.1}ms ({result_faces} faces, {components} pieces)",
                        timer_elapsed_ms(gfa_start)
                    );
                    return Ok(result);
                }
                // Which gate refused? Both acceptance paths are conjunctions,
                // so the bare rejection below says nothing about the cause —
                // and when `validate` is None the result is topologically fine
                // and something else declined it.
                log::debug!(
                    "GFA reject detail {op:?}: euler={euler} euler_eff={euler_eff} \
                     inner_wires={inner_wire_count} inner_shell_surplus={inner_shell_surplus} \
                     euler_ok={euler_ok} open_shell_ok={open_shell_ok} \
                     closed_manifold={closed_manifold} components={components} \
                     cut_safe={cut_safe} intersect_safe={intersect_safe} \
                     euler_multi_ok={} surplus={} bound={} disjoint={}",
                    euler_balanced(
                        euler_components,
                        inner_wire_count,
                        i64::try_from(components).unwrap_or(i64::MAX)
                    ),
                    euler_components - inner_wire_count,
                    i64::try_from(components)
                        .unwrap_or(i64::MAX)
                        .saturating_mul(2),
                    components_are_disjoint_pieces(topo, &components_vec)
                );
            }
            let validation = validate_boolean_result_with_tolerance(topo, result, tol).err();
            log::warn!(
                "GFA result not accepted in {:.1}ms (faces={result_faces}, \
                 single-shell validation={validation:?}), falling back",
                timer_elapsed_ms(gfa_start),
            );
            exact_cause = Some(validation.map_or_else(
                || "the exact result failed the acceptance gate".to_owned(),
                |error| format!("the exact result failed validation: {error}"),
            ));
        }
        // An input carrying a curve type the engine cannot represent is NOT
        // a fallback case. The mesh route would tessellate the conic and
        // hand back a faceted solid that looks like a successful boolean,
        // which is exactly the silent degradation the refusal exists to
        // prevent. Resource refusals and cancellation also stop here;
        // starting another computation would bypass the caller's limit.
        // Geometry failures can still use the declared fallback policy.
        Err(e @ remus_algo::error::AlgoError::UnsupportedCurve { .. }) => {
            return Err(crate::OperationsError::Algo(e));
        }
        Err(e @ remus_algo::error::AlgoError::ResourceLimitExceeded { .. }) => {
            return Err(crate::OperationsError::Algo(e));
        }
        Err(e @ remus_algo::error::AlgoError::Math(remus_math::MathError::Cancelled)) => {
            return Err(crate::OperationsError::Algo(e));
        }
        Err(e) => {
            // A face classification that kept no face is the empty result
            // once a proof read from the operands agrees (see
            // `empty_proof`).
            if empty_proof::confirms_empty(topo, op, a, b, &e, &drops, tol, &|| {
                context.check_cancelled().is_err()
            }) {
                exact_attempt.restore(topo);
                log::debug!(
                    "GFA {op:?} kept no face in {:.1}ms: confirmed empty",
                    timer_elapsed_ms(gfa_start)
                );
                return if op == BooleanOp::Intersect {
                    Ok(topo.add_empty_solid())
                } else {
                    Err(crate::OperationsError::EmptyResult {
                        reason: empty_proof::empty_reason(op),
                    })
                };
            }
            // A proof the caller cut short is no refusal.
            context.check_cancelled()?;
            log::warn!(
                "GFA boolean failed in {:.1}ms ({e}), falling back",
                timer_elapsed_ms(gfa_start)
            );
            exact_cause = Some(format!("the exact engine failed: {e}"));
        }
    }

    if clipped.is_some() {
        return Err(crate::OperationsError::ExactOnlyUnattainable { cause: exact_cause });
    }
    context.check_cancelled()?;

    // When the input solid carries multiple disjoint pieces (a previous
    // cut split a solid into N parts), GFA's pavefiller can't process
    // them together — feeding the whole thing in loses regions. Splitting
    // into per-component cuts and recombining preserves the missing
    // pieces. Cut distributes over disjoint union; Fuse/Intersect have
    // more complex interaction semantics so we leave those to mesh.
    // Only split a blank without cavities: face_components walks the
    // outer shell alone. A cut can itself create cavities in a component,
    // which the reassembly below preserves.
    if op == BooleanOp::Cut && topo.solid(a).is_ok_and(|s| s.inner_shells().is_empty()) {
        let components = crate::boolean::assembly::face_components(topo, a);
        if components.len() >= 2 && components_are_disjoint_pieces(topo, &components) {
            let mut retry_used_fallback = false;
            let retry = remus_topology::transaction::run_transacted(topo, |topo| {
                cut_multi_region_input(
                    topo,
                    a,
                    b,
                    components.len(),
                    context,
                    opts,
                    &mut retry_used_fallback,
                )
            });
            match retry {
                Ok(result) => {
                    *used_fallback |= retry_used_fallback;
                    return Ok(result);
                }
                // An empty cut is the answer, not a failed recovery. Do
                // not retry malformed inputs or exhausted work budgets.
                Err(
                    error @ (crate::OperationsError::EmptyResult { .. }
                    | crate::OperationsError::InvalidInput { .. }),
                ) => return Err(error),
                Err(error) if stops_the_operation(&error) => return Err(error),
                Err(_) => {}
            }
        }
    }

    // A Fuse whose TOOL carries many disjoint pieces (the lite base's 64
    // magnet pads arrive as one 64-component union) also defeats the
    // pavefiller when fed whole. Fuse distributes over a disjoint-union
    // tool, so fold the pieces in one at a time — each per-piece fuse is
    // the configuration the engine handles analytically.
    // Gated to tools WITHOUT inner (cavity) shells: `face_components` walks
    // the outer shell only, so a hollow piece would silently lose its cavity.
    if op == BooleanOp::Fuse && topo.solid(b).is_ok_and(|s| s.inner_shells().is_empty()) {
        let tool_components = crate::boolean::assembly::face_components(topo, b);
        if (2..=64).contains(&tool_components.len())
            && components_are_disjoint_pieces(topo, &tool_components)
            && let Ok(result) =
                fuse_multi_component_tool(topo, a, tool_components, context, opts, used_fallback)
        {
            return Ok(result);
        }
    }

    // Every exact path above declined. If phase FF dropped a closed circle
    // that crosses into a planar face by more than the strict crossing depth
    // (a thin cap lens, #1742), retry once with it kept. The retry runs only
    // here, after the run above failed, so a result that run would have
    // returned is returned unchanged.
    if drops.thin_cap_lenses() > 0
        && !remus_algo::gfa::ThinCapLensKeep::active()
        && let Some(result) = retry_with_thin_cap_lenses(topo, op, a, b, context, opts)?
    {
        return Ok(result);
    }

    // Mesh boolean fallback (no recursion). Under an exact-only policy
    // this is the refusal point: degrading to a mesh is declined with a
    // typed error rather than performed silently.
    let remus_math::context::FallbackPolicy::AllowApproximate { budget } = context.fallback else {
        return Err(crate::OperationsError::ExactOnlyUnattainable { cause: exact_cause });
    };
    *used_fallback = true;
    run_mesh_fallback(topo, op, a, b, budget, tol, opts)
}

/// Re-run a boolean whose exact pipeline failed with phase FF's thin cap-lens
/// keep held (see [`remus_algo::gfa::ThinCapLensKeep`]), exact-only.
///
/// `Some` only for an exact result. Anything else (a refusal, an error, a
/// result that took a fallback) is rewound, so the caller continues on the
/// path it would have taken without the retry. Cancellation still stops it.
fn retry_with_thin_cap_lenses(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    context: &remus_math::context::OperationContext,
    opts: &BooleanOptions,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let snapshot = remus_topology::transaction::RollbackSnapshot::capture(topo);
    let exact = context
        .clone()
        .with_fallback(remus_math::context::FallbackPolicy::ExactOnly);
    let mut used_fallback = false;
    let attempt = {
        let _keep = remus_algo::gfa::ThinCapLensKeep::enter();
        boolean_with_context_impl(topo, op, a, b, &exact, opts, &mut used_fallback)
    };
    match attempt {
        Ok(result) if !used_fallback => {
            snapshot.commit(topo);
            log::info!("boolean {op:?}: exact after keeping thin cap-lens sections");
            Ok(Some(result))
        }
        Ok(_) | Err(_) => {
            snapshot.restore(topo);
            context.check_cancelled()?;
            Ok(None)
        }
    }
}

/// The mesh (co-refinement) fallback path, at an explicit deflection.
fn run_mesh_fallback(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    deflection: f64,
    tol: remus_math::tolerance::Tolerance,
    opts: &BooleanOptions,
) -> Result<SolidId, crate::OperationsError> {
    // Where the operands alone prove the result to have zero thickness
    // (#1739, #2375), the mesh is held to what the exact pipeline holds its
    // result to: two bodies touching there are kept, one body touching
    // itself is refused, whichever way the exact attempt went.
    let contacts = tangent_contact::zero_thickness_contacts(topo, op, a, b, tol)?;
    // `warn`, not `debug`: this is the disclosed mesh-fallback path. It is
    // reachable only through a permissive context (`boolean_with_context`,
    // `boolean_outcome_with_options`, or `ApproximateOnly`); every plain
    // handle-returning entry point (`boolean`, `boolean_with_options`,
    // `compound_cut`, `fuse_solids`) runs `ExactOnly` and refuses with
    // `ExactOnlyUnattainable` instead of arriving here.
    log::warn!(
        target: "remus_approx",
        "boolean {op:?}: GFA unusable — using mesh (co-refinement) fallback; analytic surface types will be lost"
    );
    let raw = match mesh_boolean_fallback(topo, op, a, b, deflection, tol, opts) {
        Ok(raw) => raw,
        // An empty mesh-boolean output for an intersect means the common
        // region is empty — return the empty-result sentinel rather than
        // surfacing the empty set as an error.
        Err(crate::OperationsError::EmptyResult { .. }) if op == BooleanOp::Intersect => {
            return Ok(topo.add_empty_solid());
        }
        // No mesh: a contact whose material is one sector pinching air
        // touches itself however the result is connected, so it is refused
        // as non-manifold; where the material is several sectors, whether
        // they are one body is not known, and the fallback's own error
        // (a work limit) stands.
        Err(e) if tangent_contact::touches_itself_however_connected(&contacts) => {
            log::warn!(
                "boolean {op:?}: the operands pinch air with zero thickness and the mesh \
                 fallback failed ({e}); refused as non-manifold"
            );
            return Err(crate::OperationsError::NonManifoldResult);
        }
        Err(e) => return Err(e),
    };
    let result = crate::copy::copy_solid(topo, raw)?;
    let _ = crate::heal::remove_degenerate_edges(topo, result, tol.linear)?;
    if opts.unify_faces {
        for _ in 0..3 {
            if crate::heal::unify_faces(topo, result)? == 0 {
                break;
            }
        }
    }
    let result = enforce_manifold_shell(topo, result)?;
    if !is_closed_manifold(topo, result)? {
        return Err(crate::OperationsError::NonManifoldResult);
    }
    if tangent_contact::mesh_result_touches_itself(topo, &contacts, result, deflection, tol)? {
        log::warn!(
            "boolean {op:?}: the mesh fallback's result touches itself where the operands meet \
             with zero thickness"
        );
        return Err(crate::OperationsError::NonManifoldResult);
    }
    Ok(result)
}

/// Perform a boolean operation with custom options.
///
/// Runs the standard boolean pipeline under a context derived from `opts`,
/// then applies the requested post-processing. `tolerance` reaches the exact
/// paths, `unify_faces` controls same-domain post-processing, and
/// `heal_after_boolean` runs the full operations-layer healing pass.
///
/// Like [`boolean`], this entry point is exact-only: `deflection` is
/// validated but never reached, and a pair the exact pipeline cannot handle
/// returns
/// [`OperationsError::ExactOnlyUnattainable`](crate::OperationsError::ExactOnlyUnattainable).
/// To combine post-processing with a permissive fallback policy, use
/// [`boolean_outcome_with_options`], which discloses the result quality.
///
/// # Errors
///
/// Returns the same errors as [`boolean`], or an invalid-options error.
pub fn boolean_with_options(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    opts: BooleanOptions,
) -> Result<SolidId, crate::OperationsError> {
    // Validate the option-derived context (tolerance, deflection) before
    // pinning the policy to exact-only.
    validate_operation_context(&operation_context_from_options(&opts))?;
    let context = operation_context_from_options(&opts)
        .with_fallback(remus_math::context::FallbackPolicy::ExactOnly);
    remus_topology::transaction::run_transacted(topo, |topo| {
        let mut used_fallback = false;
        let result =
            boolean_with_operation_context(topo, op, a, b, &context, &opts, &mut used_fallback)?;
        apply_boolean_options(topo, result, &opts)
    })
}

/// Perform a boolean with post-processing options under an explicit
/// operation context, disclosing the result quality.
///
/// This is [`boolean_with_options`] for callers that accept an approximate
/// result: the context's
/// [`FallbackPolicy`](remus_math::context::FallbackPolicy) decides whether
/// the mesh fallback may run, and the returned [`BooleanOutcome`] reports
/// whether it did. `opts.deflection` and `opts.tolerance` are ignored in
/// favour of the context's budget and tolerance; `unify_faces` and
/// `heal_after_boolean` apply after the boolean exactly as in
/// [`boolean_with_options`].
///
/// # Errors
///
/// Returns [`boolean_with_context`]'s errors, including the typed exact-only
/// refusal, or a post-processing failure. Every error rolls back.
pub fn boolean_outcome_with_options(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    opts: &BooleanOptions,
    context: &remus_math::context::OperationContext,
) -> Result<BooleanOutcome, crate::OperationsError> {
    validate_operation_context(context)?;
    let opts = BooleanOptions {
        unify_faces: opts.unify_faces,
        heal_after_boolean: opts.heal_after_boolean,
        ..boolean_options_from_context(context)
    };
    remus_topology::transaction::run_transacted(topo, |topo| {
        let mut used_fallback = false;
        let relaxed_before = remus_algo::gfa::TouchingResults::relaxed_count();
        let result =
            boolean_with_operation_context(topo, op, a, b, context, &opts, &mut used_fallback)?;
        let solid =
            apply_boolean_options_revalidated(topo, result, &opts, relaxed_before, used_fallback)?;
        let quality = if used_fallback {
            BooleanQuality::Approximate {
                deflection: context
                    .fallback
                    .budget()
                    .unwrap_or(remus_math::context::DEFAULT_APPROXIMATION_BUDGET),
            }
        } else {
            BooleanQuality::Exact
        };
        Ok(BooleanOutcome { solid, quality })
    })
}

fn operation_context_from_options(opts: &BooleanOptions) -> remus_math::context::OperationContext {
    opts.operation_context()
}

/// [`apply_boolean_options`], holding an exact result that a touching
/// relaxation let through since `relaxed_before` (a
/// [`remus_algo::gfa::TouchingResults::relaxed_count`] reading) to full
/// validation again once unify or heal has changed it: either could undo
/// what made it sound (an edge split between lumps merged back).
fn apply_boolean_options_revalidated(
    topo: &mut Topology,
    result: SolidId,
    opts: &BooleanOptions,
    relaxed_before: u64,
    used_fallback: bool,
) -> Result<SolidId, crate::OperationsError> {
    let relaxed = remus_algo::gfa::TouchingResults::relaxed_count() != relaxed_before;
    let solid = apply_boolean_options(topo, result, opts)?;
    if relaxed && !used_fallback && (opts.unify_faces || opts.heal_after_boolean) {
        touching::require_valid(topo, solid)?;
    }
    Ok(solid)
}

fn apply_boolean_options(
    topo: &mut Topology,
    mut result: SolidId,
    opts: &BooleanOptions,
) -> Result<SolidId, crate::OperationsError> {
    if remus_topology::explorer::solid_faces(topo, result)?.is_empty() {
        return Ok(result);
    }
    if opts.unify_faces {
        let unify_opts = remus_heal::upgrade::unify_same_domain::UnifyOptions {
            linear_tolerance: opts.tolerance.linear,
            angular_tolerance: opts.tolerance.angular,
            ..remus_heal::upgrade::unify_same_domain::UnifyOptions::default()
        };
        let unified = remus_topology::transaction::run_transacted(
            topo,
            |topo| -> Result<SolidId, crate::OperationsError> {
                let (candidate, _) = remus_heal::upgrade::unify_same_domain::unify_same_domain(
                    topo,
                    result,
                    &unify_opts,
                )?;
                validate_boolean_result_with_tolerance(topo, candidate, opts.tolerance)?;
                Ok(candidate)
            },
        );
        match unified {
            Ok(candidate) => result = candidate,
            Err(error) => log::debug!(
                "boolean same-domain simplification rejected; keeping valid unsimplified result: {error}"
            ),
        }
    }
    if opts.heal_after_boolean {
        let _ = crate::heal::heal_solid(topo, result, opts.tolerance.linear)?;
    }
    validate_boolean_result_with_tolerance(topo, result, opts.tolerance)?;
    Ok(result)
}

/// Maximum number of tools accepted by [`compound_cut`].
pub const MAX_COMPOUND_CUT_TOOLS: usize = 256;

/// Sequential compound cut via GFA.
///
/// Cuts the `target` solid by each tool in order using sequential
/// `boolean(Cut)` calls.
///
/// Like [`boolean`], this entry point is exact-only: `opts.deflection` is
/// validated but never reached, and a tool the exact pipeline cannot cut
/// returns
/// [`OperationsError::ExactOnlyUnattainable`](crate::OperationsError::ExactOnlyUnattainable)
/// rather than a silently mesh-approximated cut. Callers that accept an
/// approximate result use [`boolean_with_context`] or
/// [`boolean_outcome_with_options`] per cut and read the disclosed
/// [`BooleanQuality`].
///
/// # Errors
///
/// Returns an error if the tool count exceeds [`MAX_COMPOUND_CUT_TOOLS`] or
/// any individual cut fails. Every error rolls back the operation.
pub fn compound_cut(
    topo: &mut Topology,
    target: SolidId,
    tools: &[SolidId],
    opts: BooleanOptions,
) -> Result<SolidId, crate::OperationsError> {
    // Validate the option-derived context (tolerance, deflection) before
    // pinning the policy to exact-only, mirroring `boolean_with_options`.
    validate_operation_context(&operation_context_from_options(&opts))?;
    let context = operation_context_from_options(&opts)
        .with_fallback(remus_math::context::FallbackPolicy::ExactOnly);
    remus_topology::transaction::run_transacted(topo, |topo| {
        compound_cut_impl(topo, target, tools, opts, &context)
    })
}

fn compound_cut_impl(
    topo: &mut Topology,
    target: SolidId,
    tools: &[SolidId],
    opts: BooleanOptions,
    context: &remus_math::context::OperationContext,
) -> Result<SolidId, crate::OperationsError> {
    if tools.len() > MAX_COMPOUND_CUT_TOOLS {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "compound_cut accepts at most {MAX_COMPOUND_CUT_TOOLS} tools, got {}",
                tools.len()
            ),
        });
    }
    // Retain the existing resource and cancellation gates for custom
    // contexts. A declined local batch leaves the original operands intact.
    if tools.len() >= 2
        && context.budgets == remus_math::context::WorkBudgets::default()
        && context.cancellation.is_none()
        && let Some(result) = local_cut::try_disjoint_drills(topo, target, tools, context.tolerance)
    {
        crate::performance::bump_boolean_route(crate::performance::BooleanRoute::LocalCutSuccess);
        return apply_boolean_options(topo, result, &opts);
    }
    // Batched fast path: merge the tools into one multi-piece solid and cut
    // ONCE. Sequential cutting re-runs the full boolean pipeline against the
    // whole target per tool — O(target × tools); the lite magnet-drill pass
    // was 8.4s sequential vs 0.75s batched for the exact same result volume.
    // A ∖ (T₁ ∪ T₂ ∪ …) ≡ (A ∖ T₁) ∖ T₂ ∖ …, so the batch is semantically
    // identical. Tools are first grouped into AABB-overlap clusters
    // (union-find): tools in one cluster get a real fuse (the coaxial
    // magnet+screw drill pair), while the pairwise-disjoint cluster
    // representatives merge via the free disjoint-shell shortcut.
    //
    // A SINGLE cluster batches too. That case used to fall through to the
    // sequential loop on the assumption that fusing one overlapping blob costs
    // more than it saves, but a connected lattice of many small tools refutes
    // it — fusing scales with the tools, while the sequential loop re-cuts the
    // whole target once per tool, and the target only grows more fragmented.
    // Measured on the kumiko wall lattice (180 strut prisms, one cluster):
    // batching is comfortably faster for an identical result. Replay it with
    // the captured operands under `kumiko-goma` in the parity-capture cache.
    // Geometry failures can fall back to the sequential loop; resource
    // refusal and cancellation must preserve the caller's stop condition.
    let relaxed_before = remus_algo::gfa::TouchingResults::relaxed_count();
    let mut any_fallback = false;
    let mut result = target;
    let mut batched = false;
    if tools.len() >= 2
        && let Some(clusters) = cluster_tools_by_aabb(topo, tools, context.tolerance.linear)
        && !clusters.is_empty()
    {
        let batched_cut = remus_topology::transaction::run_transacted(topo, |topo| {
            let solids = clusters
                .iter()
                .map(|cluster| {
                    let fused = fuse_cluster_with_context(topo, cluster, context, &opts)?;
                    crate::copy::copy_solid(topo, fused)
                })
                .collect::<Result<Vec<_>, crate::OperationsError>>()?;
            let tool = crate::compound_ops::merge_disjoint_solids(topo, &solids)?;
            let mut used_fallback = false;
            let cut = boolean_with_operation_context(
                topo,
                BooleanOp::Cut,
                target,
                tool,
                context,
                &opts,
                &mut used_fallback,
            )?;
            Ok((cut, used_fallback))
        });
        match batched_cut {
            Ok((cut, used_fallback)) => {
                result = cut;
                batched = true;
                any_fallback |= used_fallback;
            }
            Err(
                error @ (crate::OperationsError::Algo(
                    remus_algo::error::AlgoError::ResourceLimitExceeded { .. }
                    | remus_algo::error::AlgoError::Math(remus_math::MathError::Cancelled),
                )
                | crate::OperationsError::Math(remus_math::MathError::Cancelled)),
            ) => {
                return Err(error);
            }
            Err(_) => {
                log::debug!("compound_cut: batched tool path failed, using sequential cuts");
            }
        }
    }
    if !batched {
        for &tool in tools {
            let mut used_fallback = false;
            result = boolean_with_operation_context(
                topo,
                BooleanOp::Cut,
                result,
                tool,
                context,
                &opts,
                &mut used_fallback,
            )?;
            any_fallback |= used_fallback;
        }
    }
    apply_boolean_options_revalidated(topo, result, &opts, relaxed_before, any_fallback)
}

/// Fuse one AABB-overlap cluster into a single solid.
///
/// For a cluster of 3+ interpenetrating/touching tools, tries the single-pass
/// N-way GFA fuse (`remus_algo::gfa::fuse_n`) — one arrangement over all tools
/// instead of the sequential pairwise fuse's O(n²) re-processing of a growing
/// accumulator. Falls back to the sequential fuse when the N-way path errors
/// (e.g. a non-planar coincident contact it does not yet handle) or yields an
/// invalid result. Clusters of 1–2 tools go straight to the sequential path,
/// where the N-way arrangement has nothing to save. The cluster must be
/// non-empty.
pub(crate) fn fuse_cluster(
    topo: &mut Topology,
    cluster: &[SolidId],
) -> Result<SolidId, crate::OperationsError> {
    // Handle-returning like `boolean`: exact or the typed refusal, never a
    // silently mesh-approximated cluster.
    let opts = BooleanOptions::default();
    fuse_cluster_with_context(topo, cluster, &exact_only_context(), &opts)
}

fn fuse_cluster_with_context(
    topo: &mut Topology,
    cluster: &[SolidId],
    context: &remus_math::context::OperationContext,
    opts: &BooleanOptions,
) -> Result<SolidId, crate::OperationsError> {
    let Some((&first, rest)) = cluster.split_first() else {
        return Err(crate::OperationsError::InvalidInput {
            reason: "fuse_cluster requires a non-empty cluster".into(),
        });
    };
    // A member with a cone cap no edge reaches takes the sequential fuse,
    // whose every step refuses it or discloses the fallback (see
    // `holds_unreached_cone_apex`); the single-pass arrangement would not.
    if cluster.len() >= 3
        && !cluster
            .iter()
            .any(|&solid| holds_unreached_cone_apex(topo, solid))
    {
        // A dropped section chain in the single-pass arrangement declines to
        // the sequential fuse, whose every step carries the drop check.
        let drops = remus_algo::gfa::SectionDropScope::enter();
        let fused = match cluster_candidate_pairs(topo, cluster, context.tolerance.linear) {
            ClusterPairs::Candidates(pairs) => {
                crate::performance::bump_boolean_route(crate::performance::BooleanRoute::Nary);
                Some(remus_algo::gfa::fuse_n_with_candidate_pairs(
                    topo, cluster, &pairs, context,
                ))
            }
            ClusterPairs::Unproven => {
                crate::performance::bump_boolean_route(crate::performance::BooleanRoute::Nary);
                Some(remus_algo::gfa::fuse_n_with_context(topo, cluster, context))
            }
            // The N-way fuse would refuse this many pairs; go straight to
            // the sequential fallback it would have returned to.
            ClusterPairs::OverBudget => None,
        };
        if matches!(fused, Some(Ok(_))) {
            require_chart_certificates(&drops)?;
        }
        match fused {
            Some(Ok(fused))
                if drops.dropped() == 0
                    && validate_boolean_result_with_tolerance(topo, fused, context.tolerance)
                        .is_ok()
                    && edge_carriers::OperandEdges::new(cluster, context.tolerance)
                        .admit(topo, fused)
                    && material_witness::MaterialChecks::of(&drops).union_agrees(
                        topo,
                        cluster,
                        &[fused],
                    ) =>
            {
                return Ok(fused);
            }
            Some(Err(
                error @ (remus_algo::error::AlgoError::ResourceLimitExceeded { .. }
                | remus_algo::error::AlgoError::Math(remus_math::MathError::Cancelled)),
            )) => {
                return Err(crate::OperationsError::Algo(error));
            }
            _ => {}
        }
    }
    rest.iter().try_fold(first, |a, &t| {
        let mut used_fallback = false;
        boolean_with_operation_context(
            topo,
            BooleanOp::Fuse,
            a,
            t,
            context,
            opts,
            &mut used_fallback,
        )
    })
}

/// The source pairs of an N-way fuse cluster that may interact.
///
/// A pair is omitted only when the solids' conservative bounding boxes
/// ([`crate::measure::conservative_solid_bounding_box`] — the bounds the
/// compound fuse already relies on to merge disjoint groups without a
/// boolean) stay apart after each is grown by its largest vertex/edge
/// tolerance plus a margin well above the operation tolerance. The pave
/// filler's widest contact window is `tol_a + tol_b + tol.linear` (vertex
/// coincidence), so such a pair has nothing within reach of each other and
/// the N-way pave filler would deposit nothing for it.
///
/// Collection stops once the list would exceed the N-way source-pair budget,
/// so a dense cluster costs at most the budget in memory (the pair test itself
/// stays a bounded-work box comparison per pair) and reports
/// [`ClusterPairs::OverBudget`].
fn cluster_candidate_pairs(topo: &Topology, cluster: &[SolidId], tolerance: f64) -> ClusterPairs {
    let Some(boxes) = cluster_contact_boxes(topo, cluster, tolerance) else {
        return ClusterPairs::Unproven;
    };
    let mut pairs = Vec::new();
    for i in 0..boxes.len() {
        for j in (i + 1)..boxes.len() {
            if boxes[i].intersects(boxes[j]) {
                if pairs.len() == remus_algo::gfa::MAX_NWAY_SOURCE_PAIRS {
                    return ClusterPairs::OverBudget;
                }
                pairs.push((i, j));
            }
        }
    }
    ClusterPairs::Candidates(pairs)
}

/// Which source pairs an N-way cluster fuse must intersect.
#[derive(Debug)]
enum ClusterPairs {
    /// The pairs that may interact, in the all-pairs order.
    Candidates(Vec<(usize, usize)>),
    /// A bound or tolerance is unavailable or not finite: intersect every pair.
    Unproven,
    /// More interacting pairs than the N-way fuse accepts.
    OverBudget,
}

#[cfg(test)]
impl ClusterPairs {
    /// The candidate list, or `None` for the other outcomes.
    fn candidates(self) -> Option<Vec<(usize, usize)>> {
        match self {
            Self::Candidates(pairs) => Some(pairs),
            Self::Unproven | Self::OverBudget => None,
        }
    }
}

/// Each cluster solid's conservative box grown by its contact margin, or
/// `None` when any bound or tolerance is unavailable or not finite.
fn cluster_contact_boxes(
    topo: &Topology,
    cluster: &[SolidId],
    tolerance: f64,
) -> Option<Vec<remus_math::aabb::Aabb3>> {
    /// Multiple of the linear tolerance added to each box, so a pair counts
    /// as interacting up to a gap of twice this many tolerances.
    const CONTACT_MARGIN_TOLERANCES: f64 = 32.0;
    let base_margin = CONTACT_MARGIN_TOLERANCES * tolerance.max(f64::EPSILON);
    cluster
        .iter()
        .map(|&solid| {
            let bounds = crate::measure::conservative_solid_bounding_box(topo, solid).ok()?;
            let finite = [bounds.min, bounds.max].iter().all(|corner| {
                corner.x().is_finite() && corner.y().is_finite() && corner.z().is_finite()
            });
            let entity_tolerance = max_entity_tolerance(topo, solid)?;
            finite.then(|| bounds.expanded(base_margin + entity_tolerance))
        })
        .collect()
}

/// Largest vertex or stored edge tolerance of `solid`, or `None` when the
/// solid cannot be walked or a tolerance is not finite.
fn max_entity_tolerance(topo: &Topology, solid: SolidId) -> Option<f64> {
    let mut largest = 0.0_f64;
    for vertex in remus_topology::explorer::solid_vertices(topo, solid).ok()? {
        largest = largest.max(topo.vertex(vertex).ok()?.tolerance());
    }
    for edge in remus_topology::explorer::solid_edges(topo, solid).ok()? {
        if let Some(edge_tolerance) = topo.edge(edge).ok()?.tolerance() {
            largest = largest.max(edge_tolerance);
        }
    }
    largest.is_finite().then_some(largest)
}

/// Group tools into AABB-overlap clusters (union-find over tolerance-
/// expanded boxes). Tools within a cluster may interpenetrate; distinct
/// clusters are pairwise disjoint. `None` when any AABB is unavailable.
fn cluster_tools_by_aabb(
    topo: &Topology,
    tools: &[SolidId],
    tolerance: f64,
) -> Option<Vec<Vec<SolidId>>> {
    fn find(parent: &mut Vec<usize>, i: usize) -> usize {
        if parent[i] != i {
            let root = find(parent, parent[i]);
            parent[i] = root;
        }
        parent[i]
    }
    let mut boxes = Vec::with_capacity(tools.len());
    for &t in tools {
        boxes.push(crate::measure::conservative_solid_bounding_box(topo, t).ok()?);
    }
    let mut parent: Vec<usize> = (0..tools.len()).collect();
    for i in 0..boxes.len() {
        for j in (i + 1)..boxes.len() {
            if boxes[i].expanded(tolerance).intersects(boxes[j]) {
                let (ri, rj) = (find(&mut parent, i), find(&mut parent, j));
                if ri != rj {
                    parent[ri] = rj;
                }
            }
        }
    }
    let mut clusters: std::collections::BTreeMap<usize, Vec<SolidId>> =
        std::collections::BTreeMap::new();
    for i in 0..tools.len() {
        let root = find(&mut parent, i);
        clusters.entry(root).or_default().push(tools[i]);
    }
    Some(clusters.into_values().collect())
}

/// Perform a boolean operation and return an [`crate::evolution::EvolutionMap`]
/// tracking face provenance.
///
/// Prefers **faithful** provenance from the GFA builder — each result face
/// records the input face it was split/derived from
/// (`remus_algo::gfa::boolean_with_face_origins`). Because that path runs the
/// GFA directly, it can take a different route than [`boolean`] (which
/// short-circuits some cases via AABB/containment fast paths), so its result is
/// validated; on a GFA error or an invalid result — and for identical or
/// fully-contained operand pairs (`detect_trivial_relation`) — it falls back to
/// [`boolean`] with the geometry heuristic (normal + centroid). Either way,
/// unmatched input faces are classified as "deleted"; synthesised result faces
/// with no input origin are reported in
/// [`EvolutionMap::unresolved`](crate::evolution::EvolutionMap::unresolved).
///
/// Check [`EvolutionMap::origin`](crate::evolution::EvolutionMap::origin) to
/// tell the two routes apart: the faithful path reports
/// [`EvolutionOrigin::Construction`](crate::evolution::EvolutionOrigin::Construction),
/// the fallback [`EvolutionOrigin::Geometry`](crate::evolution::EvolutionOrigin::Geometry).
///
/// Both paths are exact-only, like [`boolean`]: a pair the exact pipeline
/// cannot handle is refused with the typed exact-only error rather than
/// approximated.
///
/// # Errors
///
/// Returns the same errors as [`boolean`].
pub fn boolean_with_evolution(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
) -> Result<(SolidId, crate::evolution::EvolutionMap), crate::OperationsError> {
    // The faithful GFA attempt below allocates result topology before it
    // decides whether to trust it; one transaction around both attempts
    // keeps a refusal from leaving those entities behind.
    remus_topology::transaction::run_transacted(topo, |topo| {
        boolean_with_evolution_impl(topo, op, a, b)
    })
}

fn boolean_with_evolution_impl(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
) -> Result<(SolidId, crate::evolution::EvolutionMap), crate::OperationsError> {
    use remus_topology::explorer::solid_faces;

    // `boolean` copies a solid combined with itself. The copy names each
    // face's one source, where matching the faces of `a` and of `b` by
    // geometry would name it twice.
    //
    // Whether the solid may be copied at all is that route's to say (it
    // refuses a full rational turn whose sectors disagree about their shared
    // meridian). Its own copy is dropped for one that records its sources.
    if a == b {
        // Read first: the plain route calls a retired solid less itself empty.
        topo.solid(a)?;
        let attempt = remus_topology::transaction::RollbackSnapshot::capture(topo);
        let plain = boolean(topo, op, a, b);
        attempt.restore(topo);
        plain?;
        let copy = identity_copy(topo, op, a)?;
        normalize_hole_windings(topo, copy.solid, &[a, b])?;
        let mut evo = crate::evolution::EvolutionMap::exact();
        for (to, from) in copy.evolution.faces {
            if let Some(from) = from {
                evo.add_modified(from, to);
            }
        }
        return Ok((copy.solid, evo));
    }

    // Faithful path: the GFA reports each result face's true input source.
    // Coincident/contained operand pairs must NOT take it: those are the
    // fully-coincident-boundary configurations `boolean` short-circuits
    // precisely because the raw GFA mis-splits them — coincident walls drop
    // into an open shell whose position-duplicate free edges pass the
    // by-edge-id validation gate (every edge id used ≤ 2×), so the broken
    // result would be returned as "valid". Route them through `boolean`'s
    // shortcuts below; the geometry heuristic attributes a copied result's
    // faces exactly (normal + centroid match 1:1). Detection costs
    // O(faces + vertices) per call; `boolean` re-runs it on the fallback,
    // which is accepted — deduplicating would mean threading the relation
    // through `boolean`'s public signature.
    let trivial = {
        use remus_algo::classifier::try_build_analytic_classifier;
        let tol = remus_math::tolerance::Tolerance::new();
        let ca = try_build_analytic_classifier(topo, a);
        let cb = try_build_analytic_classifier(topo, b);
        let rel = detect_trivial_relation(topo, a, b, ca.as_ref(), cb.as_ref(), tol);
        rel.identical || rel.a_in_b || rel.b_in_a || rel.uncertified_carrier_relation
    };
    // Use the same component construction and its actual origins for
    // the face-only result. The ordinary selector remains available when
    // the components do not admit a direct construction.
    let tol = remus_math::tolerance::Tolerance::new();
    let plan = if trivial {
        None
    } else {
        cap_regions::partition(topo, op, a, b, tol)?
    };
    if let Some(p) = &plan
        && let Some(regions) = p.build(topo, tol, Some(&exact_only_context()))?
    {
        let proposal = if regions.is_empty() {
            Some((topo.add_empty_solid(), Vec::new()))
        } else {
            cap_regions::join(topo, regions)
                .ok()
                .map(|(s, h)| (s, h.faces))
        };
        if let Some((s, origins)) = proposal {
            let mut evo = crate::evolution::EvolutionMap::exact();
            let mut unused = solid_faces(topo, a)?
                .into_iter()
                .chain(solid_faces(topo, b)?)
                .map(remus_topology::arena::Id::index)
                .collect::<HashSet<_>>();
            for (out, src) in origins {
                if let Some(id) = src {
                    unused.remove(&id);
                    evo.add_modified(id, out);
                } else {
                    evo.add_unresolved(out, Vec::new());
                }
            }
            for id in unused {
                evo.add_deleted(id);
            }
            return Ok((s, evo));
        }
    }
    if !trivial {
        let input_indices: Vec<usize> = solid_faces(topo, a)?
            .into_iter()
            .chain(solid_faces(topo, b)?)
            .map(remus_topology::arena::Id::index)
            .collect();
        let algo_op = match op {
            BooleanOp::Fuse => remus_algo::bop::BooleanOp::Fuse,
            BooleanOp::Cut => remus_algo::bop::BooleanOp::Cut,
            BooleanOp::Intersect => remus_algo::bop::BooleanOp::Intersect,
        };
        let drops = remus_algo::gfa::SectionDropScope::enter();
        let proposed = if let Some(plan) = &plan {
            plan.selection(algo_op, a, b).faces(topo)
        } else {
            remus_algo::gfa::boolean_with_face_origins(topo, algo_op, a, b)
        };
        if let Ok((result, origins)) = proposed {
            require_chart_certificates(&drops)?;
            // Apply the face-id-preserving result heals so the evolution result
            // is as correct as the standard boolean (manifold, no #801 wire
            // spurs). These rewrite wires in place, so the provenance — keyed by
            // face ID — survives. `unify_faces` is intentionally NOT run here:
            // it merges coplanar faces into new entities, discarding the
            // per-face provenance this path exists to track.
            // A heal failure here is not fatal: fall through to boolean()'s
            // full pipeline rather than propagating (the result solid stays as
            // orphaned topology, which is harmless in the arena).
            let tol = remus_math::tolerance::Tolerance::default();
            let healed_ok = crate::heal::remove_degenerate_edges(topo, result, tol.linear).is_ok()
                && crate::heal::remove_wire_spurs(topo, result).is_ok()
                && normalize_hole_windings(topo, result, &[a, b]).is_ok();

            // Trust the faithful path only if its result is valid; otherwise
            // fall through to boolean()'s full pipeline (fast paths + mesh
            // fallback + validation), matching boolean()'s contract.
            if healed_ok
                && plan
                    .as_ref()
                    .is_none_or(|p| p.verify(topo, &[result], tol).is_ok())
                && exact_result_is_acceptable(
                    topo,
                    op,
                    a,
                    b,
                    result,
                    tol,
                    &material_witness::MaterialChecks::of(&drops),
                )
            {
                let mut evo = crate::evolution::EvolutionMap::exact();
                let mut sourced: HashSet<usize> = HashSet::default();
                for (out_idx, src) in origins {
                    if let Some(in_idx) = src {
                        evo.add_modified(in_idx, out_idx);
                        sourced.insert(in_idx);
                    } else {
                        // The GFA synthesised this face rather than deriving it
                        // from any one input. Say so, instead of omitting it and
                        // leaving a consumer to read the silence as "absent".
                        evo.add_unresolved(out_idx, Vec::new());
                    }
                }
                for in_idx in input_indices {
                    if !sourced.contains(&in_idx) {
                        evo.add_deleted(in_idx);
                    }
                }
                return Ok((result, evo));
            }
        }
    }

    // Fallback: geometry heuristic over the standard boolean result. Reached
    // for coincident operands, a GFA error, or a GFA result that failed
    // validation — the EvolutionMap is then approximate, not faithful.
    log::debug!("boolean_with_evolution: faithful GFA provenance unavailable, using heuristic");
    let input_faces_a = collect_face_signatures(topo, a)?;
    let input_faces_b = collect_face_signatures(topo, b)?;

    let mut input_faces: Vec<(usize, Vec3, Point3)> =
        Vec::with_capacity(input_faces_a.len() + input_faces_b.len());
    input_faces.extend(input_faces_a);
    input_faces.extend(input_faces_b);

    let result = boolean(topo, op, a, b)?;

    let output_faces = collect_face_signatures(topo, result)?;

    let evo = crate::evolution::build_evolution_by_geometry(&input_faces, &output_faces);

    Ok((result, evo))
}

/// A whole torus and a polyhedron have no regularized common volume if
/// some face direction separates them. Use the complete hull as in
/// `polyhedra_separated`: a suggested plane may cut the solid slightly.
/// The torus's support about its centre in unit direction n is
/// R |n × axis| + r. Charge local rounding against the existing linear
/// contact allowance. An inconclusive reading leaves the builder in charge.
fn torus_polyhedron_separated(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    ca: &remus_algo::classifier::AnalyticClassifier,
    cb: &remus_algo::classifier::AnalyticClassifier,
    linear: f64,
) -> bool {
    use remus_algo::classifier::AnalyticClassifier::{Box, ConvexPolyhedron, Torus};
    let (ring, polyhedron, classifier) = match (ca, cb) {
        (Torus { .. }, Box { .. } | ConvexPolyhedron { .. }) => (a, b, cb),
        (Box { .. } | ConvexPolyhedron { .. }, Torus { .. }) => (b, a, ca),
        _ => return false,
    };
    if !full_torus_primitive(topo, ring)
        || !qualified_convex_container(topo, polyhedron, classifier)
        // The support comparison below allows one linear tolerance.
        // A loose trim can hide the wall behind its stored vertices.
        || !max_entity_tolerance(topo, polyhedron).is_some_and(|t| t <= linear)
    {
        return false;
    }
    let Some(hull) = containment_hull(topo, polyhedron) else {
        return false;
    };
    let Ok(faces) = remus_topology::explorer::solid_faces(topo, ring) else {
        return false;
    };
    let [fid] = faces.as_slice() else {
        return false;
    };
    let Ok(face) = topo.face(*fid) else {
        return false;
    };
    let FaceSurface::Torus(torus) = face.surface() else {
        return false;
    };
    let (axis, major, minor) = (torus.z_axis(), torus.major_radius(), torus.minor_radius());
    let unit = |v: Vec3| (v.length_squared() - 1.).abs() <= 16. * f64::EPSILON;
    if hull.is_empty() || !unit(axis) || !(minor > 0. && minor < major && major.is_finite()) {
        return false;
    }
    let clears = |n: Vec3, d: f64| {
        if !unit(n) {
            return false;
        }
        let support = major * n.cross(axis).length() + minor;
        // Require the outward plane itself to clear the ring as well.
        // Vertices stored inside their face can otherwise hide a cut,
        // even if their declared tolerances are small.
        let center = torus.center() - Point3::new(0., 0., 0.);
        let scale = center.length() + d.abs() + major + minor;
        let margin = linear - 32. * f64::EPSILON * scale;
        let gap = n.dot(center) - d - support;
        if !(gap.is_finite() && margin >= 0. && gap >= -margin) {
            return false;
        }
        hull.iter().all(|&p| {
            let delta = torus.center() - p;
            let scale = delta.length().max(major + minor).max(1.);
            let margin = linear - 32. * f64::EPSILON * scale;
            let gap = n.dot(delta) - support;
            gap.is_finite() && margin.is_finite() && margin >= 0. && gap >= -margin
        })
    };
    let Ok(faces) = remus_topology::explorer::solid_faces(topo, polyhedron) else {
        return false;
    };
    faces.into_iter().any(|id| {
        let Ok(face) = topo.face(id) else {
            return false;
        };
        let FaceSurface::Plane { normal, d } = face.surface() else {
            return false;
        };
        if face.is_reversed() {
            clears(-*normal, -*d)
        } else {
            clears(*normal, *d)
        }
    })
}

/// Extend the regularized intersection test in `aabbs_separated` to
/// face directions. The planes only suggest axes. The complete hulls
/// supply both supports, even if the classifier accepted a slight tilt
/// or concavity. A missing axis (e.g. an edge cross product) is harmless:
/// a pair without a separating witness still goes to the general builder.
fn polyhedra_separated(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    ca: &remus_algo::classifier::AnalyticClassifier,
    cb: &remus_algo::classifier::AnalyticClassifier,
    linear: f64,
) -> bool {
    use remus_algo::classifier::AnalyticClassifier::{Box, ConvexPolyhedron};
    let (left, right) = match (ca, cb) {
        (ConvexPolyhedron { planes: x }, ConvexPolyhedron { planes: y }) => {
            (x.as_slice(), y.as_slice())
        }
        (ConvexPolyhedron { planes }, Box { .. }) | (Box { .. }, ConvexPolyhedron { planes }) => {
            (planes.as_slice(), [].as_slice())
        }
        _ => return false,
    };
    if !qualified_convex_container(topo, a, ca) || !qualified_convex_container(topo, b, cb) {
        return false;
    }
    let (Some(x), Some(y)) = (containment_hull(topo, a), containment_hull(topo, b)) else {
        return false;
    };
    // Measure both hulls in the same local frame. Subtracting this shared
    // origin cancels in the gap, even when the midpoint itself rounds.
    // Budget the local differences, dot products, axis normalization and
    // final subtraction using the reach of both hulls in that frame.
    let origin = remus_math::aabb::Aabb3::from_points(x.iter().chain(&y).copied()).center();
    let mut reach = 1.0_f64;
    for p in x.iter().chain(&y) {
        let length = (*p - origin).length();
        if !length.is_finite() {
            return false;
        }
        reach = reach.max(length);
    }
    let margin = linear - 32.0 * f64::EPSILON * reach;
    if !margin.is_finite() {
        return false;
    }
    for &(normal, _) in left.iter().chain(right) {
        if !(0.0..=16.0 * f64::EPSILON).contains(&(normal.length_squared() - 1.0).abs()) {
            continue;
        }
        let span = |points: &[Point3]| {
            let mut lo = f64::INFINITY;
            let mut hi = f64::NEG_INFINITY;
            for p in points {
                let d = normal.dot(*p - origin);
                lo = lo.min(d);
                hi = hi.max(d);
            }
            (lo, hi)
        };
        let (a_lo, a_hi) = span(&x);
        let (b_lo, b_hi) = span(&y);
        let gap = (b_lo - a_hi).max(a_lo - b_hi);
        if gap > -margin {
            // The contact band only covers the usual boundary tolerance.
            // Charge the measured offsets too, even when a trim understates
            // its tolerance. Leave loose operands to the wider hull check.
            let mut allowance = margin;
            for solid in [a, b] {
                if !max_entity_tolerance(topo, solid).is_some_and(|t| t <= linear) {
                    return false;
                }
                let Some(off) = separation::planar_deviation(topo, solid) else {
                    return false;
                };
                allowance -= off;
            }
            if gap > -allowance {
                return true;
            }
        }
    }
    false
}

/// Compute the boolean of two axis-aligned boxes via AABB algebra.
///
/// Returns `Ok(None)` when the result isn't a single box:
/// - Fuse: requires two of three dims to match exactly AND the boxes to
///   overlap or touch in the third dim. Otherwise the union is L-shaped.
/// - Intersect: any non-empty AABB intersection is a box.
/// - Cut: skipped — the general case is L-shaped, defer to GFA.
fn box_pair_shortcut(
    topo: &mut Topology,
    op: BooleanOp,
    a_min: Point3,
    a_max: Point3,
    b_min: Point3,
    b_max: Point3,
    tol: remus_math::tolerance::Tolerance,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let eps = tol.linear;
    let (min, max) = match op {
        BooleanOp::Intersect => {
            let lo = Point3::new(
                a_min.x().max(b_min.x()),
                a_min.y().max(b_min.y()),
                a_min.z().max(b_min.z()),
            );
            let hi = Point3::new(
                a_max.x().min(b_max.x()),
                a_max.y().min(b_max.y()),
                a_max.z().min(b_max.z()),
            );
            // Empty or sub-tolerance intersection. Returning the kernel's
            // explicit empty solid keeps the operation fail-safe at the
            // tolerance boundary instead of sending a zero-thickness box to
            // the general pipeline, where it can assemble non-manifold faces.
            if hi.x() <= lo.x() + eps || hi.y() <= lo.y() + eps || hi.z() <= lo.z() + eps {
                return Ok(Some(topo.add_empty_solid()));
            }
            (lo, hi)
        }
        BooleanOp::Fuse => {
            // The union of two axis-aligned boxes is itself a box only
            // when two of three dimensions match exactly AND the boxes
            // overlap or touch in the third dim.
            let x_match =
                (a_min.x() - b_min.x()).abs() < eps && (a_max.x() - b_max.x()).abs() < eps;
            let y_match =
                (a_min.y() - b_min.y()).abs() < eps && (a_max.y() - b_max.y()).abs() < eps;
            let z_match =
                (a_min.z() - b_min.z()).abs() < eps && (a_max.z() - b_max.z()).abs() < eps;
            let matched = u8::from(x_match) + u8::from(y_match) + u8::from(z_match);
            if matched < 2 {
                return Ok(None);
            }
            // Verify overlap/touch in all three dims (the unmatched dim
            // must overlap; matched dims trivially do).
            if a_max.x() < b_min.x() - eps
                || b_max.x() < a_min.x() - eps
                || a_max.y() < b_min.y() - eps
                || b_max.y() < a_min.y() - eps
                || a_max.z() < b_min.z() - eps
                || b_max.z() < a_min.z() - eps
            {
                return Ok(None);
            }
            (
                Point3::new(
                    a_min.x().min(b_min.x()),
                    a_min.y().min(b_min.y()),
                    a_min.z().min(b_min.z()),
                ),
                Point3::new(
                    a_max.x().max(b_max.x()),
                    a_max.y().max(b_max.y()),
                    a_max.z().max(b_max.z()),
                ),
            )
        }
        BooleanOp::Cut => {
            // Cut shortcut: when B spans A in 2 of 3 dims (≥ A's extent
            // on both sides) and overlaps in the third, the result is
            // up-to-2 axis-aligned boxes (the leftover slabs on either
            // side of B in the cutting dim). This avoids routing through
            // GFA's same-domain handling which currently mishandles the
            // 4-coincident-face case (target's lateral walls + tool's
            // matching walls).
            return box_pair_cut_shortcut(topo, a_min, a_max, b_min, b_max, eps);
        }
    };
    let dx = max.x() - min.x();
    let dy = max.y() - min.y();
    let dz = max.z() - min.z();
    if dx <= eps || dy <= eps || dz <= eps {
        return Ok(None);
    }
    let bx = crate::primitives::make_box(topo, dx, dy, dz)?;
    if min.x().abs() > eps || min.y().abs() > eps || min.z().abs() > eps {
        let xform = remus_math::mat::Mat4::translation(min.x(), min.y(), min.z());
        crate::transform::transform_solid(topo, bx, &xform)?;
    }
    Ok(Some(bx))
}

/// Cut shortcut for two axis-aligned boxes: returns the leftover
/// portion(s) when B slices through A in one dimension while spanning
/// A in the other two dimensions. The result is 0, 1, or 2 axis-aligned
/// boxes packaged into a single multi-region Solid.
///
/// Returns `Ok(None)` when the shortcut doesn't fit — e.g., B doesn't
/// span A in any 2 dims, B touches only a corner, etc. The general path
/// (GFA) handles those cases.
fn box_pair_cut_shortcut(
    topo: &mut Topology,
    a_min: Point3,
    a_max: Point3,
    b_min: Point3,
    b_max: Point3,
    eps: f64,
) -> Result<Option<SolidId>, crate::OperationsError> {
    // B must span A in 2 of 3 dims (B_min ≤ A_min - eps AND B_max ≥ A_max + eps,
    // i.e., B's extent covers A's extent in that dim).
    let x_spans = b_min.x() <= a_min.x() + eps && b_max.x() >= a_max.x() - eps;
    let y_spans = b_min.y() <= a_min.y() + eps && b_max.y() >= a_max.y() - eps;
    let z_spans = b_min.z() <= a_min.z() + eps && b_max.z() >= a_max.z() - eps;
    let spans_count = u8::from(x_spans) + u8::from(y_spans) + u8::from(z_spans);
    if spans_count != 2 {
        return Ok(None);
    }
    // In the non-spanning dim, B must actually intersect A.
    let (a_lo, a_hi, b_lo, b_hi) = if !x_spans {
        (a_min.x(), a_max.x(), b_min.x(), b_max.x())
    } else if !y_spans {
        (a_min.y(), a_max.y(), b_min.y(), b_max.y())
    } else {
        (a_min.z(), a_max.z(), b_min.z(), b_max.z())
    };
    if b_hi <= a_lo + eps || b_lo >= a_hi - eps {
        return Ok(None);
    }

    // Build the leftover slabs. There are 0, 1, or 2 pieces depending on
    // whether B extends past A on each side in the cutting dim.
    let cuts: Vec<(f64, f64)> = {
        let mut pieces = Vec::with_capacity(2);
        if b_lo > a_lo + eps {
            pieces.push((a_lo, b_lo)); // slab before B
        }
        if b_hi < a_hi - eps {
            pieces.push((b_hi, a_hi)); // slab after B
        }
        pieces
    };
    if cuts.is_empty() {
        // B fully covers A in the cutting dim → cut leaves nothing.
        // Let the general path handle this (it errors).
        return Ok(None);
    }

    let piece_solids: Vec<SolidId> = cuts
        .iter()
        .map(|&(lo, hi)| -> Result<SolidId, crate::OperationsError> {
            let (dx, dy, dz, tx, ty, tz) = if !x_spans {
                (
                    hi - lo,
                    a_max.y() - a_min.y(),
                    a_max.z() - a_min.z(),
                    lo,
                    a_min.y(),
                    a_min.z(),
                )
            } else if !y_spans {
                (
                    a_max.x() - a_min.x(),
                    hi - lo,
                    a_max.z() - a_min.z(),
                    a_min.x(),
                    lo,
                    a_min.z(),
                )
            } else {
                (
                    a_max.x() - a_min.x(),
                    a_max.y() - a_min.y(),
                    hi - lo,
                    a_min.x(),
                    a_min.y(),
                    lo,
                )
            };
            let bx = crate::primitives::make_box(topo, dx, dy, dz)?;
            if tx.abs() > eps || ty.abs() > eps || tz.abs() > eps {
                let xform = remus_math::mat::Mat4::translation(tx, ty, tz);
                crate::transform::transform_solid(topo, bx, &xform)?;
            }
            Ok(bx)
        })
        .collect::<Result<_, _>>()?;

    if piece_solids.len() == 1 {
        return Ok(Some(piece_solids[0]));
    }

    // Combine pieces into a single multi-region solid.
    let mut all_faces: Vec<remus_topology::face::FaceId> = Vec::new();
    for &p in &piece_solids {
        let p_data = topo.solid(p)?;
        for &fid in topo.shell(p_data.outer_shell())?.faces() {
            all_faces.push(fid);
        }
    }
    Ok(Some(make_solid_from_face_subset(topo, &all_faces)?))
}

/// Compute the coaxial-cylinder boolean for two cylinders sharing axis,
/// origin, and radius. Returns `Ok(None)` when the shortcut doesn't apply
/// (disjoint along axis for fuse/intersect; cut requires general handling).
#[allow(clippy::too_many_arguments)]
fn coaxial_cylinder_shortcut(
    topo: &mut Topology,
    op: BooleanOp,
    origin: Point3,
    axis: Vec3,
    radius: f64,
    a_range: (f64, f64),
    b_range: (f64, f64),
    rim_turn: Option<f64>,
    tol: remus_math::tolerance::Tolerance,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let (za_min, za_max) = a_range;
    let (zb_min, zb_max) = b_range;
    // For fuse: ranges must touch or overlap. Disjoint cylinders would
    // produce a compound, which the boolean API doesn't return.
    let touches_or_overlaps = zb_min <= za_max + tol.linear && za_min <= zb_max + tol.linear;
    let (z_min, z_max) = match op {
        BooleanOp::Fuse => {
            if !touches_or_overlaps {
                return Ok(None);
            }
            (za_min.min(zb_min), za_max.max(zb_max))
        }
        BooleanOp::Intersect => {
            // Strict overlap (not just touching) for non-degenerate result.
            let lo = za_min.max(zb_min);
            let hi = za_max.min(zb_max);
            if hi <= lo + tol.linear {
                return Ok(None);
            }
            (lo, hi)
        }
        BooleanOp::Cut => return Ok(None), // Defer to GFA / general path.
    };
    let height = z_max - z_min;
    if height <= tol.linear {
        return Ok(None);
    }
    // Build a fresh cylinder at axis-origin + axis*z_min, oriented along
    // axis. make_cylinder produces the canonical (0,0,0)→(0,0,h) cylinder;
    // then transform to the world axis frame.
    let cyl = crate::primitives::make_cylinder(topo, radius, height)?;
    let world_origin = Point3::new(
        origin.x() + axis.x() * z_min,
        origin.y() + axis.y() * z_min,
        origin.z() + axis.z() * z_min,
    );
    let xform = xform_from_canonical_z(world_origin, axis);
    crate::transform::transform_solid(topo, cyl, &xform)?;
    // The rebuilt rims are full circles. An authoritative full-turn input
    // confirms that contract, but fresh primitive topology keeps its own
    // positive parameter sense; importing a negative sign without rebuilding
    // the coedge uses would invert the new face winding.
    if let Some(turn) = rim_turn {
        for edge_id in remus_topology::explorer::solid_edges(topo, cyl)? {
            let edge = topo.edge(edge_id)?;
            let EdgeCurve::Circle(circle) = edge.curve() else {
                continue;
            };
            let start = circle.project(topo.vertex(edge.start())?.point());
            topo.edge_mut(edge_id)?
                .set_trim(Some((start, start + turn)));
        }
    }
    Ok(Some(cyl))
}

/// Canonical positive full turn of an exact full-circle rim trim on `solid`.
///
/// Only closed rims carrying a whole-turn interval qualify: a partial arc is
/// a sub-span of some *other* edge and says nothing about how a rebuilt full
/// rim should be parameterized.
fn exact_circle_turn_on_solid(
    topo: &Topology,
    solid: SolidId,
) -> Result<Option<f64>, crate::OperationsError> {
    for edge_id in remus_topology::explorer::solid_edges(topo, solid)? {
        let edge = topo.edge(edge_id)?;
        if !matches!(edge.curve(), EdgeCurve::Circle(_)) || !edge.is_closed() {
            continue;
        }
        if let Some((t0, t1)) = edge.trim()
            && (t1 - t0).abs().mul_add(-1.0, std::f64::consts::TAU).abs() < 1e-9
        {
            return Ok(Some(std::f64::consts::TAU));
        }
    }
    Ok(None)
}

/// Compute the coaxial-cone boolean for two frustums on the same conical
/// surface (shared apex, axis, and half-angle). Returns `Ok(None)` when
/// the shortcut doesn't apply.
#[allow(clippy::too_many_arguments)]
fn coaxial_cone_shortcut(
    topo: &mut Topology,
    op: BooleanOp,
    apex: Point3,
    axis: Vec3,
    slope: f64,
    a_range: (f64, f64),
    b_range: (f64, f64),
    rim_turn: Option<f64>,
    tol: remus_math::tolerance::Tolerance,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let (za_min, za_max) = a_range;
    let (zb_min, zb_max) = b_range;
    let touches_or_overlaps = zb_min <= za_max + tol.linear && za_min <= zb_max + tol.linear;
    let (z_min, z_max) = match op {
        BooleanOp::Fuse => {
            if !touches_or_overlaps {
                return Ok(None);
            }
            (za_min.min(zb_min), za_max.max(zb_max))
        }
        BooleanOp::Intersect => {
            let lo = za_min.max(zb_min);
            let hi = za_max.min(zb_max);
            if hi <= lo + tol.linear {
                return Ok(None);
            }
            (lo, hi)
        }
        BooleanOp::Cut => return Ok(None),
    };
    let height = z_max - z_min;
    if height <= tol.linear {
        return Ok(None);
    }
    // r at axial position z (apex-relative) = slope * z. For frustums on
    // the +axis nappe, both z values are positive; if either becomes ≤ 0
    // (apex inclusion), bail out so we don't construct a degenerate cone.
    let r_at_z_min = slope * z_min;
    let r_at_z_max = slope * z_max;
    if r_at_z_min < -tol.linear || r_at_z_max < -tol.linear {
        return Ok(None);
    }
    let r_bot = r_at_z_min.abs();
    let r_top = r_at_z_max.abs();
    if r_bot <= tol.linear && r_top <= tol.linear {
        return Ok(None);
    }
    let cone = crate::primitives::make_cone(topo, r_bot, r_top, height)?;
    let world_origin = Point3::new(
        apex.x() + axis.x() * z_min,
        apex.y() + axis.y() * z_min,
        apex.z() + axis.z() * z_min,
    );
    // Cone shortcut keeps to axis-aligned cases for now (test corpus does
    // not yet cover off-axis cones). Detect parallel/antiparallel via the
    // dot product (the canonical-axis Z-component is the only term that
    // survives `canonical · axis` since canonical = ẑ).
    let dot = axis.z().clamp(-1.0, 1.0);
    if 1.0 - dot.abs() > tol.angular {
        return Ok(None);
    }
    let xform = xform_from_canonical_z(world_origin, axis);
    crate::transform::transform_solid(topo, cone, &xform)?;
    // Same full-circle contract as the coaxial-cylinder shortcut: keep the
    // fresh primitive's positive parameter sense and anchor every rim at its
    // own start vertex.
    if let Some(turn) = rim_turn {
        for edge_id in remus_topology::explorer::solid_edges(topo, cone)? {
            let edge = topo.edge(edge_id)?;
            let EdgeCurve::Circle(circle) = edge.curve() else {
                continue;
            };
            let start = circle.project(topo.vertex(edge.start())?.point());
            topo.edge_mut(edge_id)?
                .set_trim(Some((start, start + turn)));
        }
    }
    Ok(Some(cone))
}

/// Compute the concentric-sphere boolean for two spheres sharing a
/// Box-sphere `Intersect` shortcut. Handles two configurations exactly,
/// returning `Ok(None)` to fall through to GFA otherwise:
///
/// 1. **Sphere fully inside box** — every box face plane has the sphere
///    on the box-interior side with margin ≥ `R` (`s ≤ -R + eps`). The
///    result is a fresh sphere primitive at `sphere_center` with radius
///    `sphere_radius`.
/// 2. **Spherical "octant"** — exactly 3 of the 6 box face planes cut
///    the sphere (`|s| < R - eps`) and the other 3 leave the sphere on
///    the box-interior side. The 3 cutting planes are mutually orthogonal
///    (axis-aligned box invariant) and meet at a single box corner `O`.
///    The result is the sphere region in the box-interior octant of `O`,
///    bounded by 3 quarter-disc box sub-faces and 1 spherical patch.
///
/// `s` is the signed distance from `sphere_center` to a face plane along
/// the face's outward normal (positive = sphere on box-exterior side).
/// If any face has `s ≥ R - eps` the result is empty (sphere doesn't
/// reach into the box from that side) — we return `None` rather than an
/// empty solid so the caller can produce the canonical `EmptyResult`
/// error via the regular path.
#[allow(clippy::too_many_arguments)]
fn box_sphere_intersect_shortcut(
    topo: &mut Topology,
    box_min: Point3,
    box_max: Point3,
    sphere_center: Point3,
    sphere_radius: f64,
    sphere_segments: usize,
    tol: remus_math::tolerance::Tolerance,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let r = sphere_radius;
    let eps = tol.linear;
    if r <= eps {
        return Ok(None);
    }
    // Sanity: degenerate or inverted box.
    if box_max.x() <= box_min.x() + eps
        || box_max.y() <= box_min.y() + eps
        || box_max.z() <= box_min.z() + eps
    {
        return Ok(None);
    }

    // For each of 6 box face planes, compute `s` (signed distance from
    // sphere center along outward normal). Classify each plane.
    let faces: [(Vec3, f64); 6] = [
        (Vec3::new(-1.0, 0.0, 0.0), -box_min.x()),
        (Vec3::new(1.0, 0.0, 0.0), box_max.x()),
        (Vec3::new(0.0, -1.0, 0.0), -box_min.y()),
        (Vec3::new(0.0, 1.0, 0.0), box_max.y()),
        (Vec3::new(0.0, 0.0, -1.0), -box_min.z()),
        (Vec3::new(0.0, 0.0, 1.0), box_max.z()),
    ];
    let signed_dist = |n: Vec3, d: f64| -> f64 {
        n.x() * sphere_center.x() + n.y() * sphere_center.y() + n.z() * sphere_center.z() - d
    };

    let mut cuts: Vec<usize> = Vec::new();
    for (i, &(n, d)) in faces.iter().enumerate() {
        let s = signed_dist(n, d);
        if s >= r - eps {
            // Sphere is fully on the exterior side of this plane → box ∩
            // sphere = empty. Defer to GFA which will surface an
            // EmptyResult error in its usual form.
            return Ok(None);
        }
        if s.abs() < r - eps {
            cuts.push(i);
        }
        // else: s ≤ -r + eps → sphere fully inside this plane, face
        // doesn't bound the result; nothing to do.
    }

    // Case 1: sphere fully inside box (no cutting planes).
    if cuts.is_empty() {
        let sphere = crate::primitives::make_sphere(topo, r, sphere_segments)?;
        if sphere_center.x().abs() > eps
            || sphere_center.y().abs() > eps
            || sphere_center.z().abs() > eps
        {
            let xform = remus_math::mat::Mat4::translation(
                sphere_center.x(),
                sphere_center.y(),
                sphere_center.z(),
            );
            crate::transform::transform_solid(topo, sphere, &xform)?;
        }
        return Ok(Some(sphere));
    }

    // Case 2: 3 cutting planes meeting at a box corner → spherical
    // octant. The 3 cut planes' outward normals are mutually orthogonal
    // (axis-aligned box invariant) so the in-box direction perpendicular
    // to each is the negated outward normal.
    if cuts.len() == 3 {
        return build_box_sphere_octant(topo, &faces, &cuts, sphere_center, r, tol);
    }

    // 1, 2, 4, 5, 6 cutting planes — more complex geometries (caps,
    // lenses, etc.). Out of scope for this shortcut; fall through.
    Ok(None)
}

/// Construct the result of `box ∩ sphere` when exactly 3 box face planes
/// cut the sphere and meet at a single corner `O`. The result topology
/// is 4 faces (3 quarter-discs + 1 spherical patch), 6 edges, 4 vertices.
fn build_box_sphere_octant(
    topo: &mut Topology,
    faces: &[(Vec3, f64); 6],
    cuts: &[usize],
    sphere_center: Point3,
    r: f64,
    tol: remus_math::tolerance::Tolerance,
) -> Result<Option<SolidId>, crate::OperationsError> {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::SphericalSurface;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    // Cutting plane normals + their box-plane-d values.
    let mut cut_planes: Vec<(Vec3, f64)> = cuts.iter().map(|&i| faces[i]).collect();
    // Order the axes so that the inward directions form a right-handed frame.
    // The three cyclic rim arcs then have the same traversal in every octant.
    if cut_planes[0].0.cross(cut_planes[1].0).dot(cut_planes[2].0) > 0.0 {
        cut_planes.swap(1, 2);
    }
    // The 3 outward normals must be mutually orthogonal (axis-aligned box).
    let n0 = cut_planes[0].0;
    let n1 = cut_planes[1].0;
    let n2 = cut_planes[2].0;
    if n0.dot(n1).abs() > tol.angular
        || n0.dot(n2).abs() > tol.angular
        || n1.dot(n2).abs() > tol.angular
    {
        // Not orthogonal — defer to GFA.
        return Ok(None);
    }
    // The corner O is at the intersection of the 3 cutting planes:
    //   n_i · O = d_i  for all 3 i.
    // Since the normals are axis-aligned (±x, ±y, ±z), we can pull each
    // coordinate of O directly off the matching plane's d.
    let coord_from_axis = |axis: Vec3, d: f64| -> f64 {
        if axis.x().abs() > 0.5 {
            d * axis.x().signum()
        } else if axis.y().abs() > 0.5 {
            d * axis.y().signum()
        } else {
            d * axis.z().signum()
        }
    };
    let mut o = [0.0_f64; 3];
    for &(n, d) in &cut_planes {
        if n.x().abs() > 0.5 {
            o[0] = coord_from_axis(n, d);
        } else if n.y().abs() > 0.5 {
            o[1] = coord_from_axis(n, d);
        } else {
            o[2] = coord_from_axis(n, d);
        }
    }
    let o = Point3::new(o[0], o[1], o[2]);
    if (o - sphere_center).length() >= r - tol.linear {
        // An exterior corner can have two positive roots on each incident
        // edge. The four-vertex construction requires one outgoing crossing.
        return Ok(None);
    }

    // In-box direction perpendicular to each cutting plane = -n_i.
    let in_dirs: Vec<Vec3> = cut_planes
        .iter()
        .map(|&(n, _)| Vec3::new(-n.x(), -n.y(), -n.z()))
        .collect();

    // For each cutting plane i, the box edge from O in direction in_dirs[i]
    // is the intersection of the other two cutting planes. Find the sphere
    // intersection with this edge — the vertex on the sphere along the box
    // edge.
    //
    // Edge parameterised as O + t·d_i for t ≥ 0. Sphere: |P - C|² = R².
    //   (O + t·d_i - C) · (O + t·d_i - C) = R²
    //   Let v = O - C; expand:
    //     t² + 2 t (v · d_i) + |v|² - R² = 0
    //   So t = -v·d_i ± sqrt((v·d_i)² - |v|² + R²)
    let mut sphere_pts: [Point3; 3] = [Point3::new(0.0, 0.0, 0.0); 3];
    for (idx, &dir) in in_dirs.iter().enumerate() {
        let vx = o.x() - sphere_center.x();
        let vy = o.y() - sphere_center.y();
        let vz = o.z() - sphere_center.z();
        let v_dot_d = vx * dir.x() + vy * dir.y() + vz * dir.z();
        let v_sq = vx * vx + vy * vy + vz * vz;
        let disc = v_dot_d * v_dot_d - v_sq + r * r;
        if disc < -tol.linear * tol.linear {
            return Ok(None);
        }
        let t = -v_dot_d + disc.max(0.0).sqrt();
        if t <= tol.linear {
            return Ok(None);
        }
        sphere_pts[idx] = Point3::new(
            o.x() + t * dir.x(),
            o.y() + t * dir.y(),
            o.z() + t * dir.z(),
        );
    }

    // Topology: 4 vertices, 6 edges, 4 faces.
    let v_o = topo.add_vertex(Vertex::new(o, tol.linear));
    let v_x = topo.add_vertex(Vertex::new(sphere_pts[0], tol.linear));
    let v_y = topo.add_vertex(Vertex::new(sphere_pts[1], tol.linear));
    let v_z = topo.add_vertex(Vertex::new(sphere_pts[2], tol.linear));

    // 3 line edges from O along the box edges.
    let e_ox = topo.add_edge(Edge::new(v_o, v_x, EdgeCurve::Line));
    let e_oy = topo.add_edge(Edge::new(v_o, v_y, EdgeCurve::Line));
    let e_oz = topo.add_edge(Edge::new(v_o, v_z, EdgeCurve::Line));

    // 3 arc edges on the sphere. Each arc lies on one of the cutting planes:
    // the arc opposite vertex `i` (i.e., between the other two vertices)
    // sits on cutting plane `i` (normal `n_i`), because those two vertices
    // lie on edges perpendicular to the remaining two normals — and both
    // of those edges lie within the plane perpendicular to `n_i`.
    let mut build_arc_edge = |n: Vec3,
                              p_start: Point3,
                              p_end: Point3,
                              start_vid,
                              end_vid|
     -> Result<remus_topology::edge::EdgeId, crate::OperationsError> {
        let dist = n.x() * (sphere_center.x() - p_start.x())
            + n.y() * (sphere_center.y() - p_start.y())
            + n.z() * (sphere_center.z() - p_start.z());
        let circle_center = Point3::new(
            sphere_center.x() - dist * n.x(),
            sphere_center.y() - dist * n.y(),
            sphere_center.z() - dist * n.z(),
        );
        let circle_r = (r * r - dist * dist).max(0.0).sqrt();
        if circle_r <= tol.linear {
            return Err(crate::OperationsError::InvalidInput {
                reason: "box-sphere octant: degenerate arc radius".into(),
            });
        }
        let dx = p_start.x() - circle_center.x();
        let dy = p_start.y() - circle_center.y();
        let dz = p_start.z() - circle_center.z();
        let len = (dx * dx + dy * dy + dz * dz).sqrt();
        if len <= tol.linear {
            return Err(crate::OperationsError::InvalidInput {
                reason: "box-sphere octant: degenerate arc reference".into(),
            });
        }
        let u_ref = Vec3::new(dx / len, dy / len, dz / len);
        // The circle's CCW direction must take start -> end the SHORT
        // way (the quarter arc bounding the octant). About the cutting
        // plane's OUTWARD normal that span is the 270-degree
        // complement (the wrong-region 1304.8 volume); the INWARD
        // normal makes it the intended quarter.
        let inward = Vec3::new(-n.x(), -n.y(), -n.z());
        let circle =
            Circle3D::new_with_ref(circle_center, inward, circle_r, u_ref).map_err(|e| {
                crate::OperationsError::InvalidInput {
                    reason: format!("box-sphere octant: circle construction failed: {e}"),
                }
            })?;
        // Pin the quarter-arc span: u_ref points at p_start (t=0) and the
        // inward normal makes CCW start→end the octant's quarter arc, so the
        // stored trim is exactly the interval the projection fallback would
        // reconstruct — minus its tolerance dependence.
        let trim = assembly::ccw_arc_trim(&circle, p_start, p_end, tol)?;
        let mut edge = Edge::new(start_vid, end_vid, EdgeCurve::Circle(circle));
        edge.set_trim(Some(trim));
        Ok(topo.add_edge(edge))
    };

    // Arc on cut plane 0 (between v_y and v_z, i.e., the edge "opposite" v_x).
    let arc_yz = build_arc_edge(n0, sphere_pts[1], sphere_pts[2], v_y, v_z)?;
    // Arc on cut plane 1 (between v_z and v_x).
    let arc_zx = build_arc_edge(n1, sphere_pts[2], sphere_pts[0], v_z, v_x)?;
    // Arc on cut plane 2 (between v_x and v_y).
    let arc_xy = build_arc_edge(n2, sphere_pts[0], sphere_pts[1], v_x, v_y)?;

    // Quarter-disc face on cut plane 0 (perpendicular to n0): bounded by
    // box edges O-Y and O-Z + arc Y→Z.
    let qd0_wire = Wire::new(
        vec![
            OrientedEdge::new(e_oz, true),
            OrientedEdge::new(arc_yz, false),
            OrientedEdge::new(e_oy, false),
        ],
        true,
    )
    .map_err(crate::OperationsError::Topology)?;
    let qd0_id = topo.add_wire(qd0_wire);
    let qd0_face = topo.add_face(Face::new(
        qd0_id,
        Vec::new(),
        FaceSurface::Plane {
            normal: n0,
            d: cut_planes[0].1,
        },
    ));

    let qd1_wire = Wire::new(
        vec![
            OrientedEdge::new(e_ox, true),
            OrientedEdge::new(arc_zx, false),
            OrientedEdge::new(e_oz, false),
        ],
        true,
    )
    .map_err(crate::OperationsError::Topology)?;
    let qd1_id = topo.add_wire(qd1_wire);
    let qd1_face = topo.add_face(Face::new(
        qd1_id,
        Vec::new(),
        FaceSurface::Plane {
            normal: n1,
            d: cut_planes[1].1,
        },
    ));

    let qd2_wire = Wire::new(
        vec![
            OrientedEdge::new(e_oy, true),
            OrientedEdge::new(arc_xy, false),
            OrientedEdge::new(e_ox, false),
        ],
        true,
    )
    .map_err(crate::OperationsError::Topology)?;
    let qd2_id = topo.add_wire(qd2_wire);
    let qd2_face = topo.add_face(Face::new(
        qd2_id,
        Vec::new(),
        FaceSurface::Plane {
            normal: n2,
            d: cut_planes[2].1,
        },
    ));

    // Spherical patch: bounded by the 3 arcs.
    // Wind so the sphere's outward normal matches the resulting volume
    // (outside the octant). With arcs going X→Y→Z→X around the patch,
    // the right-hand rule gives an outward normal pointing AWAY from O.
    // Each quarter-disc traverses its boundary arc backward.
    let sph_wire = Wire::new(
        vec![
            OrientedEdge::new(arc_xy, true),
            OrientedEdge::new(arc_yz, true),
            OrientedEdge::new(arc_zx, true),
        ],
        true,
    )
    .map_err(crate::OperationsError::Topology)?;
    let sph_wire_id = topo.add_wire(sph_wire);
    let sphere_surface = SphericalSurface::new(sphere_center, r).map_err(|e| {
        crate::OperationsError::InvalidInput {
            reason: format!("box-sphere octant: sphere surface construction failed: {e}"),
        }
    })?;
    let sphere_face = topo.add_face(Face::new(
        sph_wire_id,
        Vec::new(),
        FaceSurface::Sphere(sphere_surface),
    ));

    let shell = Shell::new(vec![qd0_face, qd1_face, qd2_face, sphere_face])
        .map_err(crate::OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    let solid = topo.add_solid(Solid::new(shell_id, Vec::new()));
    Ok(Some(solid))
}

/// center. Returns `Ok(None)` when the shortcut doesn't apply (Cut, or
/// degenerate radii).
///
/// Sphere-sphere is simpler than the cylinder/cone analogues because
/// there's no axial range — the result radius is just `max(r_a, r_b)`
/// for Fuse and `min(r_a, r_b)` for Intersect.
///
/// The new sphere's tessellation density (segment count) is inherited from
/// whichever input has a higher equatorial vertex count, so a
/// 64-segment input never silently downgrades to a coarse default. This
/// relies on `make_sphere` allocating exactly `segments` equatorial
/// vertices and no pole vertices — see `crates/operations/src/primitives.rs`.
#[allow(clippy::too_many_arguments)]
fn concentric_sphere_shortcut(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    center: Point3,
    r_a: f64,
    r_b: f64,
    tol: remus_math::tolerance::Tolerance,
) -> Result<Option<SolidId>, crate::OperationsError> {
    if r_a <= tol.linear || r_b <= tol.linear {
        return Ok(None);
    }
    let r_result = match op {
        BooleanOp::Fuse => r_a.max(r_b),
        BooleanOp::Intersect => {
            // Both r_a and r_b are guaranteed > tol.linear by the guard above,
            // so `min(r_a, r_b)` is always positive here.
            r_a.min(r_b)
        }
        // Cut(A, B) on concentric spheres yields a hollow ball when r_a > r_b;
        // empty when r_a ≤ r_b. The hollow-ball case needs an outer + inner
        // shell, which `make_sphere` doesn't produce — defer to GFA.
        BooleanOp::Cut => return Ok(None),
    };

    // Inherit segment count from whichever input was tessellated more finely.
    // `make_sphere(r, n)` allocates exactly `n` equatorial vertices; because
    // sphere primitives are fully describe by (center, radius), all vertices
    // belong to that ring. Floor at 4 to satisfy `make_sphere`'s lower bound.
    let segments_a = remus_topology::explorer::solid_vertices(topo, a)?.len();
    let segments_b = remus_topology::explorer::solid_vertices(topo, b)?.len();
    let segments = segments_a.max(segments_b).max(4);

    let sphere = crate::primitives::make_sphere(topo, r_result, segments)?;
    if center.x().abs() > tol.linear
        || center.y().abs() > tol.linear
        || center.z().abs() > tol.linear
    {
        let xform = remus_math::mat::Mat4::translation(center.x(), center.y(), center.z());
        crate::transform::transform_solid(topo, sphere, &xform)?;
    }
    Ok(Some(sphere))
}

/// Compute the coaxial-torus boolean for two tori sharing center, axis,
/// and major radius. Returns `Ok(None)` when the shortcut doesn't apply
/// (Cut, or degenerate radii / overlap).
///
/// Like the concentric-sphere shortcut, the result tessellation density
/// is inherited from the higher-quality input so a 64-segment input
/// torus never silently downgrades.
#[allow(clippy::too_many_arguments)]
fn coaxial_torus_shortcut(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    center: Point3,
    axis: Vec3,
    major_radius: f64,
    minor_a: f64,
    minor_b: f64,
    tol: remus_math::tolerance::Tolerance,
) -> Result<Option<SolidId>, crate::OperationsError> {
    if minor_a <= tol.linear || minor_b <= tol.linear || major_radius <= tol.linear {
        return Ok(None);
    }
    let minor_result = match op {
        BooleanOp::Fuse => minor_a.max(minor_b),
        BooleanOp::Intersect => {
            // Both minors are guaranteed > tol by the guard above.
            minor_a.min(minor_b)
        }
        // Cut on coaxial tori with shared major produces a hollow torus
        // (outer + inner small-circle shells) when minor_a > minor_b.
        // `make_torus` doesn't build that topology — defer to GFA.
        BooleanOp::Cut => return Ok(None),
    };
    if minor_result >= major_radius {
        // make_torus rejects self-intersecting tori (minor >= major).
        return Ok(None);
    }

    // Inherit segment count from the higher-quality input. `make_torus`
    // accepts a `segments` param controlling u-direction discretization.
    // We'd ideally extract this from each input solid's vertex count, but
    // unlike make_sphere torus topology has internal seam vertices that
    // make the relationship less clean. Approximate by the larger vertex
    // count.
    let segments_a = remus_topology::explorer::solid_vertices(topo, a)?.len();
    let segments_b = remus_topology::explorer::solid_vertices(topo, b)?.len();
    let segments = segments_a.max(segments_b).max(8);

    // Build a fresh torus at the origin then transform to the shared
    // center / axis. `make_torus` builds with axis = +z by default.
    //
    // Note: no full-circle rim trims here, unlike the cylinder/cone
    // shortcuts — `make_torus` builds the minimal CW complex (1 vertex, 2
    // degenerate seam lines, 1 face), so a rebuilt torus has no circle
    // edges to carry an interval. Revisit with the M2.4 torus splitters.
    let torus = crate::primitives::make_torus(topo, major_radius, minor_result, segments)?;
    let xform = xform_from_canonical_z(center, axis);
    crate::transform::transform_solid(topo, torus, &xform)?;
    Ok(Some(torus))
}

/// Build the world-frame transform that maps a primitive built in the
/// canonical Z-up local frame (origin at world origin, axis = +Z) to a
/// world frame at `world_origin` with up-axis `axis` (assumed
/// unit-length). Uses Rodrigues' rotation formula for the general case.
///
/// Preserve the actual axis components even when its dot product with +Z
/// rounds to one: a small tilt can move a long carrier beyond linear tolerance.
/// Only an exactly canonical axis takes the translation or exact-flip branch.
fn xform_from_canonical_z(world_origin: Point3, axis: Vec3) -> remus_math::mat::Mat4 {
    let translate =
        remus_math::mat::Mat4::translation(world_origin.x(), world_origin.y(), world_origin.z());
    let dot = axis.z().clamp(-1.0, 1.0);
    // A rounded dot product can equal ±1 while a small transverse component
    // moves a long carrier appreciably. Preserve that actual component.
    let sin_t = axis.x().hypot(axis.y());
    if sin_t == 0.0 {
        if dot >= 0.0 {
            return translate;
        }
        // Exact canonical -Z; avoid introducing sin(PI) roundoff ourselves.
        return translate
            * remus_math::mat::Mat4([
                [1.0, 0.0, 0.0, 0.0],
                [0.0, -1.0, 0.0, 0.0],
                [0.0, 0.0, -1.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ]);
    }
    // Stable Rodrigues rotation from +Z. sin(theta) comes from the cross
    // product; 1-cos(theta) avoids cancellation near +Z.
    let kx = -axis.y() / sin_t;
    let ky = axis.x() / sin_t;
    let one_minus_cos = if dot >= 0.0 {
        sin_t * sin_t / (1.0 + dot)
    } else {
        1.0 - dot
    };
    let r00 = one_minus_cos.mul_add(kx * kx, dot);
    let r01 = one_minus_cos * kx * ky;
    let r10 = one_minus_cos * kx * ky;
    let r11 = one_minus_cos.mul_add(ky * ky, dot);
    let rot = remus_math::mat::Mat4([
        [r00, r01, axis.x(), 0.0],
        [r10, r11, axis.y(), 0.0],
        [-axis.x(), -axis.y(), dot, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    translate * rot
}

fn ring_carrier(topo: &Topology, id: FaceId) -> Option<&remus_math::surfaces::ToroidalSurface> {
    let FaceSurface::Torus(t) = topo.face(id).ok()?.surface() else {
        return None;
    };
    (t.major_radius() > t.minor_radius()).then_some(t)
}

/// A shallow cut can leave the centre circle wholly outside the stock.
/// The point on that circle farthest into a planar half-space is along
/// the projection of the inward normal onto the circle's plane. Through
/// that point the tube reaches another minor radius into the half-space.
/// Probe halfway from the cutting plane to this support, even when the
/// result has kept some other patches of the same torus.
fn ring_cap_probe(
    topo: &Topology,
    face: FaceId,
    t: &remus_math::surfaces::ToroidalSurface,
) -> Option<(Point3, f64)> {
    let face = topo.face(face).ok()?;
    let FaceSurface::Plane { normal, d } = face.surface() else {
        return None;
    };
    let scale = if face.is_reversed() { 1. } else { -1. } / normal.length();
    let inward = *normal * scale;
    let axis = t.z_axis();
    let radial = (inward - axis * inward.dot(axis))
        .normalize()
        .unwrap_or_else(|_| t.x_axis());
    let centre = t.center() + radial * t.major_radius();
    let gap = *d * scale - inward.dot(centre - Point3::new(0., 0., 0.));
    let r = t.minor_radius();
    (gap.abs() < r).then(|| (centre + inward * (0.5 * (gap + r)), r - gap))
}

/// Where the circle `centre + u cos θ + v sin θ` meets a carrier. Planes
/// and spheres give one harmonic in θ, solved in closed form. The other
/// analytic carriers use the signed distance to their own foot point,
/// bracketed at 64 angles. A spline carrier returns no point.
fn circle_crossings(centre: Point3, u: Vec3, v: Vec3, surface: &FaceSurface) -> Vec<Point3> {
    let at = |angle: f64| {
        let (s, c) = angle.sin_cos();
        centre + u * c + v * s
    };
    let harmonic = |a: f64, b: f64, c: f64, scale: f64| {
        let amplitude = a.hypot(b);
        if amplitude.max(c.abs()) <= 64. * f64::EPSILON * scale {
            // The whole circle lies on the carrier.
            let quarter = std::f64::consts::FRAC_PI_2;
            return (0..4).map(|i| at(f64::from(i) * quarter)).collect();
        }
        if c.abs() >= amplitude {
            return Vec::new();
        }
        let (middle, half) = (b.atan2(a), (-c / amplitude).acos());
        vec![at(middle - half), at(middle + half)]
    };
    match surface {
        FaceSurface::Plane { normal, d } => {
            let level = normal.dot(centre - Point3::new(0., 0., 0.));
            harmonic(
                normal.dot(u),
                normal.dot(v),
                level - d,
                normal.length() * u.length() + level.abs() + d.abs(),
            )
        }
        FaceSurface::Sphere(sphere) => {
            let w = centre - sphere.center();
            let (rr, ww, uu) = (sphere.radius().powi(2), w.dot(w), u.dot(u));
            harmonic(2. * w.dot(u), 2. * w.dot(v), ww + uu - rr, ww + uu + rr)
        }
        FaceSurface::Cylinder(_) | FaceSurface::Cone(_) | FaceSurface::Torus(_) => {
            let side = |angle: f64| {
                let p = at(angle);
                let (a, b) = surface.project_point(p)?;
                Some((p - surface.evaluate(a, b)?).dot(surface.normal(a, b)))
            };
            let step = std::f64::consts::TAU / 64.;
            let mut found = Vec::new();
            let mut before = side(0.);
            for i in 0..64 {
                let (mut low, mut high) = (f64::from(i) * step, f64::from(i + 1) * step);
                let after = side(high);
                if let (Some(a), Some(b)) = (before, after)
                    && (a < 0.) != (b < 0.)
                {
                    for _ in 0..48 {
                        let middle = f64::midpoint(low, high);
                        if side(middle).is_some_and(|m| (m < 0.) == (a < 0.)) {
                            low = middle;
                        } else {
                            high = middle;
                        }
                    }
                    found.push(at(f64::midpoint(low, high)));
                }
                before = after;
            }
            found
        }
        FaceSurface::Nurbs(_) => Vec::new(),
    }
}

/// Points beside each place where a result face passes through the inside
/// of a ring tool.
///
/// No face of a correct cut enters the tool. A fragment of the tube left in
/// the blank ends on faces that do, whatever its angle around the ring and
/// however many other fragments were removed. Follow the centre circle and
/// eight circles halfway to the wall, and keep a crossing only within the
/// face's own trims. The crossing selects a candidate. Points a quarter and
/// a hundredth of the tube's radius to either side then go through the same
/// material test as every other probe, so a coarse reading of the trim
/// cannot reject a cut by itself. A correct cut normally selects none.
fn ring_crossing_probes(
    topo: &Topology,
    body: &remus_check::classify::BodyShells,
    faces: &[FaceId],
    t: &remus_math::surfaces::ToroidalSurface,
) -> Vec<(Point3, f64)> {
    use remus_check::classify::PreparedFaceTrim;

    let r = t.minor_radius();
    let circle = |radial: f64, axial: f64| {
        let reach = t.major_radius() + radial;
        (
            t.center() + t.z_axis() * axial,
            t.x_axis() * reach,
            t.y_axis() * reach,
        )
    };
    let centre = circle(0., 0.);
    let halfway: Vec<_> = (0..8)
        .map(|i| {
            let (s, c) = (f64::from(i) * std::f64::consts::FRAC_PI_4).sin_cos();
            circle(0.5 * r * c, 0.5 * r * s)
        })
        .collect();
    let mut probes = Vec::new();
    for &id in faces {
        let Ok(face) = topo.face(id) else { continue };
        let surface = face.surface();
        // The iterative crossings follow only the centre circle.
        let others = match surface {
            FaceSurface::Plane { .. } | FaceSurface::Sphere(_) => halfway.as_slice(),
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => &[],
        };
        let mut trim = None;
        for &(c, u, v) in std::iter::once(&centre).chain(others) {
            for p in circle_crossings(c, u, v, surface) {
                if trim.is_none() {
                    trim = Some(PreparedFaceTrim::of_body(topo, body, id));
                }
                if !matches!(&trim, Some(Ok(trim)) if matches!(trim.contains(p), Ok(true))) {
                    continue;
                }
                let normal = match surface {
                    FaceSurface::Plane { normal, .. } => *normal,
                    FaceSurface::Cylinder(_)
                    | FaceSurface::Cone(_)
                    | FaceSurface::Sphere(_)
                    | FaceSurface::Torus(_)
                    | FaceSurface::Nurbs(_) => match surface.project_point(p) {
                        Some((a, b)) => surface.normal(a, b),
                        None => continue,
                    },
                };
                let Ok(normal) = normal.normalize() else {
                    continue;
                };
                for offset in [0.25, -0.25, 0.01, -0.01] {
                    probes.push((p + normal * (offset * r), r));
                }
            }
        }
    }
    probes
}

/// A second cut can remove faces at the same time as the first one
/// splits them. Even per-carrier counts can cancel. A narrow ring fused
/// to a bar can also fit entirely between the overlap grid's probes.
/// Probe each ring's centre circle on the tube's own scale, independently
/// of face counts and components. A surviving patch of the ring shows only
/// that some of it was cut, so it leaves the centre probes in place. A ring
/// carrier missing from the result adds probes halfway to the wall.
/// The carrier supplies candidate points only. Trims, holes and other
/// parts of both solids still decide whether a point is a contradiction.
fn kept_ring_material(
    topo: &Topology,
    result: SolidId,
    [stock, tool]: [SolidId; 2],
    faces: &[FaceId],
    blank: &[FaceId],
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid};

    let Ok(shell) = topo.solid(tool).and_then(|s| topo.shell(s.outer_shell())) else {
        return false;
    };
    let ring = |&id: &FaceId| ring_carrier(topo, id);
    let key = |t: &remus_math::surfaces::ToroidalSurface| {
        (
            t.center().0.map(f64::to_bits),
            t.z_axis().0.map(f64::to_bits),
            t.major_radius().to_bits(),
            t.minor_radius().to_bits(),
        )
    };
    let mut rings = shell.faces().iter().filter_map(ring).peekable();
    if rings.peek().is_none() {
        return false;
    }
    let body = &remus_check::classify::BodyShells::of_solid(result);
    let present: HashSet<_> = faces.iter().filter_map(ring).map(key).collect();
    let mut seen = HashSet::default();
    let mut probes = rings
        .filter(|t| seen.insert(key(t)))
        .flat_map(|t| {
            let r = t.minor_radius();
            let along = blank.iter().filter_map(move |&id| {
                ring_cap_probe(topo, id, t).map(|(p, depth)| (p, depth.min(r), false))
            });
            // A probe at a fixed angle says nothing about where the stock
            // ends. The ray vote of a correct cut can misread a point in
            // the open part of the tube, so a retained arc must also lie
            // in the stock itself.
            let survives = present.contains(&key(t));
            let used = if survives { 1 } else { 5 };
            let crossing = std::iter::once_with(move || ring_crossing_probes(topo, body, faces, t))
                .flatten()
                .map(|(p, depth)| (p, depth, false));
            let tube = (0..8).flat_map(move |i| {
                let (s, c) = (f64::from(i) * std::f64::consts::FRAC_PI_4).sin_cos();
                let radial = t.x_axis() * c + t.y_axis() * s;
                let centre = t.center() + radial * t.major_radius();
                [
                    centre,
                    centre + t.z_axis() * (0.5 * r),
                    centre - t.z_axis() * (0.5 * r),
                    centre + radial * (0.5 * r),
                    centre - radial * (0.5 * r),
                ]
                .into_iter()
                .take(used)
                .map(move |p| (p, r, survives))
            });
            along.chain(crossing).chain(tube)
        })
        .peekable();
    if probes.peek().is_none() {
        return false;
    }
    let (Ok(kept), Ok(cutter)) = (
        PreparedSolid::prepare(topo, result),
        PreparedSolid::prepare(topo, tool),
    ) else {
        return false;
    };
    // The ray vote can cross a triangulated opening an odd number
    // of times even outside the solid. For a polyhedron the boundary
    // loops span the actual faces, so the signed solid angles give an
    // independent second reading. A curved face needs its own carrier.
    let polyhedron = faces
        .iter()
        .all(|&f| topo.face(f).is_ok_and(|f| f.surface().is_planar()))
        && remus_topology::explorer::solid_edges(topo, result).is_ok_and(|edges| {
            edges.into_iter().all(|e| {
                topo.edge(e)
                    .is_ok_and(|e| matches!(e.curve(), EdgeCurve::Line))
            })
        });
    let mut whole = None;
    probes.any(|(p, depth, in_stock)| {
        let opts = ClassifyOptions {
            tolerance: tol.linear.max(1e-4 * depth),
            ..Default::default()
        };
        matches!(
            kept.classify_point(p, &opts),
            Ok(PointClassification::Inside)
        ) && matches!(
            cutter.classify_point(p, &opts),
            Ok(PointClassification::Inside)
        ) && (!polyhedron
            || matches!(
                remus_check::classify::classify_point_winding(topo, result, p, &opts),
                Ok(PointClassification::Inside)
            ))
            && (!in_stock
                || whole
                    .get_or_insert_with(|| PreparedSolid::prepare(topo, stock))
                    .as_ref()
                    .is_ok_and(|s| {
                        matches!(s.classify_point(p, &opts), Ok(PointClassification::Inside))
                    }))
    })
}

/// A cut can split a blank's face, discard an open fragment of the tool
/// and close the split with both halves of the original face. If the
/// result has more faces on one of the blank's carriers than the blank
/// had, test the material it kept. A distant bore in the blank, or another
/// component of the tool that cut its own hole, cannot vouch for this split.
fn split_blank_keeps_tool(
    topo: &Topology,
    result: SolidId,
    tool: SolidId,
    faces: &[FaceId],
    blank: &[FaceId],
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid};

    // A split copies the carrier. A short key keeps the scan linear even
    // on large blanks. A collision can only request an extra material
    // test, never establish either equality or overlap on its own.
    let hint = |&id: &FaceId| {
        let s = topo.face(id).ok()?.surface();
        let at = |p: Point3, size| [p.x(), p.y(), p.z(), size];
        let key = match s {
            FaceSurface::Plane { normal, d } => [normal.x(), normal.y(), normal.z(), *d],
            FaceSurface::Cylinder(c) => at(c.origin(), c.radius()),
            FaceSurface::Sphere(s) => at(s.center(), s.radius()),
            FaceSurface::Cone(c) => at(c.apex(), c.half_angle()),
            FaceSurface::Torus(t) => at(t.center(), t.major_radius()),
            FaceSurface::Nurbs(n) => at(*n.control_points().first()?.first()?, 0.),
        };
        Some((std::mem::discriminant(s), key.map(f64::to_bits)))
    };
    let mut remaining = HashMap::default();
    for key in blank.iter().filter_map(hint) {
        *remaining.entry(key).or_insert(0_usize) += 1;
    }
    let mut split = false;
    for key in faces.iter().filter_map(hint) {
        if let Some(n) = remaining.get_mut(&key) {
            if *n == 0 {
                split = true;
                break;
            }
            *n -= 1;
        }
    }
    if !split {
        return false;
    }
    let (Ok(r_box), Ok(b_box)) = (
        crate::measure::solid_bounding_box(topo, result),
        crate::measure::solid_bounding_box(topo, tool),
    ) else {
        return false;
    };
    // Test the result itself. Removing one of two separate parts can
    // legitimately leave only faces on planes of the original blank.
    if overlap_grid_witnesses_material(topo, result, tool, r_box, b_box, tol) {
        return true;
    }
    // A remote drill can space every probe in the combined box outside
    // the piece that was dropped. Probe each piece on its own scale,
    // against both complete solids (including their cavities). Prepare
    // once per solid and avoid meshing a large assembly at a small
    // component's deflection.
    let parts = assembly::face_components(topo, tool);
    if parts.len() < 2 {
        return false;
    }
    let (Ok(kept), Ok(cutter)) = (
        PreparedSolid::prepare(topo, result),
        PreparedSolid::prepare(topo, tool),
    ) else {
        return false;
    };
    parts.iter().any(|faces| {
        let Ok(part) = crate::measure::face_set_bounding_box(topo, faces) else {
            return false;
        };
        let Some((step, mut points)) = overlap_grid(r_box, part, tol) else {
            return false;
        };
        let opts = ClassifyOptions {
            tolerance: 2. * step,
            ..Default::default()
        };
        points.any(|p| {
            matches!(
                cutter.classify_point(p, &opts),
                Ok(PointClassification::Inside)
            ) && matches!(
                kept.classify_point(p, &opts),
                Ok(PointClassification::Inside)
            )
        })
    })
}

/// Whether a GFA result still accounts for both operands.
///
/// A well-formed shell that quietly LOST an operand passes every structural
/// gate above — Euler balances, the shell is closed, `validate_solid` accepts
/// it — because what came back is a perfectly good solid; it is just the wrong
/// one. A cylinder exactly tangent to a planar wall did this: the tangency
/// splits the boss's rim circles antipodally to their seam, the assembler's
/// wire trace collapsed, and the fuse returned the plate alone (−11.6 %) and the
/// cut returned the blank untouched (+15.1 %), both fully valid. An
/// approximation census cannot see either — there is no approximation, only
/// less geometry — so the acceptance gate has to check the contract itself.
///
/// Two contract facts are cheap and exact enough to check:
/// * a **union contains both operands**, so the result's bounding box must
///   contain both operands' boxes;
/// * a **difference whose tool has interior in common with the blank removes
///   something**, so an untouched blank is a lost tool.
///
/// Fuse bounds its margin by both the result and the operand being checked;
/// Cut uses the result diagonal. Intersect is not checked here: an empty or tolerance-thin
/// intersection is a legitimate outcome with no such lower bound.
fn operands_are_represented(
    topo: &Topology,
    op: BooleanOp,
    result: SolidId,
    a: SolidId,
    b: SolidId,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    // Avoid measuring the result for intersections and for most cuts
    // whose face count changed. An extra face can be just a split.
    match op {
        BooleanOp::Intersect => return true,
        BooleanOp::Cut => {
            let (Ok(r_faces), Ok(a_faces)) = (
                remus_topology::explorer::solid_faces(topo, result),
                remus_topology::explorer::solid_faces(topo, a),
            ) else {
                return true;
            };
            if kept_ring_material(topo, result, [a, b], &r_faces, &a_faces, tol) {
                return false;
            }
            if r_faces.len() != a_faces.len() {
                return r_faces.len() < a_faces.len()
                    || !split_blank_keeps_tool(topo, result, b, &r_faces, &a_faces, tol);
            }
        }
        BooleanOp::Fuse => {}
    }
    let Ok(r_box) = crate::measure::solid_bounding_box(topo, result) else {
        return true; // unmeasurable: keep the historic acceptance
    };
    let diag = (r_box.max - r_box.min).length();
    let margin = (diag * 1e-6).max(tol.linear);
    match op {
        BooleanOp::Fuse => {
            [a, b].into_iter().all(|operand| {
                crate::measure::solid_bounding_box(topo, operand).is_ok_and(|ob| {
                    // A long blank must not hide a smaller operand's missing
                    // protrusion inside a margin derived from the blank alone.
                    let operand_diag = (ob.max - ob.min).length();
                    let local_margin = (diag.min(operand_diag) * 1e-6).max(tol.linear);
                    let grown = r_box.expanded(local_margin);
                    (grown.contains_point(ob.min) && grown.contains_point(ob.max))
                        // The operand's hulls can leave a box its points stay
                        // in: read them tighter before refusing.
                        || operand_extent::operand_within(topo, operand, grown)
                })
            })
        }
        BooleanOp::Cut => {
            // For equal face counts, run the interior probes only if the
            // result also kept the blank's box.
            let Ok(a_box) = crate::measure::solid_bounding_box(topo, a) else {
                return true;
            };
            let r_grown = r_box.expanded(margin);
            let a_grown = a_box.expanded(margin);
            if !(r_grown.contains_point(a_box.min)
                && r_grown.contains_point(a_box.max)
                && a_grown.contains_point(r_box.min)
                && a_grown.contains_point(r_box.max))
            {
                return true;
            }
            // A point strictly inside BOTH operands witnesses material the cut
            // owed the caller, unless the result is clear of it: a cap of a
            // ball round its pole keeps the ball's box and face count and has
            // lost most of the ball. Anything less certain about the operands
            // (on a boundary, or unclassifiable) accepts, so this can only
            // reject on a witness.
            let Ok(b_box) = crate::measure::solid_bounding_box(topo, b) else {
                return true;
            };
            let c = b_box.center();
            let d = b_box.max - b_box.min;
            let mut probes = vec![c];
            for sign in [-0.25, 0.25] {
                probes.push(c + Vec3::new(d.x() * sign, 0.0, 0.0));
                probes.push(c + Vec3::new(0.0, d.y() * sign, 0.0));
                probes.push(c + Vec3::new(0.0, 0.0, d.z() * sign));
            }
            // One classifier per operand: each tessellates its solid once for
            // all seven probes instead of once per probe point.
            let deflection = probe_deflection((b_box.max - b_box.min).length());
            let mut in_b = crate::classify::RobustClassifier::new(topo, b, deflection, tol.linear);
            let mut in_a = crate::classify::RobustClassifier::new(topo, a, deflection, tol.linear);
            let inside = |classifier: &mut crate::classify::RobustClassifier<'_>, p: Point3| {
                matches!(
                    classifier.classify(p),
                    Ok(crate::classify::PointClassification::Inside)
                )
            };
            let mut in_result = None;
            let mut kept = |p| {
                let classifier = in_result.get_or_insert_with(|| {
                    crate::classify::RobustClassifier::new(topo, result, deflection, tol.linear)
                });
                !matches!(
                    classifier.classify(p),
                    Ok(crate::classify::PointClassification::Outside)
                )
            };
            if probes
                .iter()
                .any(|&p| inside(&mut in_b, p) && inside(&mut in_a, p) && kept(p))
            {
                return false;
            }
            // The tool-box probes above all miss a small blank inside a large
            // tool with a hole in the middle: an annular cutter's box centre
            // and quarter points sit in its bore or beside the blank, and the
            // cut that returned a swept tube untouched passed (#1242). Probe a
            // grid over the region where the result's and the tool's boxes
            // overlap too, against the RESULT: a difference holds no point
            // strictly inside its tool, whatever its face count. (Testing the
            // operands would refuse a correct re-bore, whose result keeps the
            // blank's faces and box while the annulus it removed lies inside
            // both operands.) Only a point clear of both boundaries by twice
            // the tessellation's deflection counts, so a chordal mesh cannot
            // vote a near-surface point inside; anything less certain
            // accepts, as above.
            !overlap_grid_witnesses_material(topo, result, b, r_box, b_box, tol)
        }
        BooleanOp::Intersect => true,
    }
}

/// Deflection, in model units, of the classification meshes behind
/// [`operands_are_represented`]'s probes.
const PROBE_DEFLECTION: f64 = 0.1;
/// Past this many model units across, the probed region's meshes keep
/// [`PROBE_DEFLECTION`]'s share of the region instead of its absolute size.
const PROBE_REGION: f64 = 1000.0;

/// Deflection of the classification meshes for probes spread over a region
/// `diagonal` across: [`PROBE_DEFLECTION`], and the same fraction of the
/// diagonal once the region is more than [`PROBE_REGION`] across.
///
/// The probes sit at fixed fractions of the region, so what keeps a chordal
/// mesh from misreading them is its deflection relative to the region, not
/// in model units. At a fixed 0.1 a cylinder of radius 5e6 was meshed with
/// tens of thousands of chords round, four times per cut: 100 s for a
/// boolean that otherwise takes milliseconds.
fn probe_deflection(diagonal: f64) -> f64 {
    PROBE_DEFLECTION * (diagonal / PROBE_REGION).max(1.0)
}

/// Points per axis of [`overlap_grid_witnesses_material`]'s probe grid.
const OVERLAP_GRID: usize = 5;

/// Whether a cell centre of an [`OVERLAP_GRID`]³ grid over the overlap of
/// `a_box` and `b_box` lies strictly inside both `a` and `b`, at least twice
/// the classifiers' deflection away from either boundary.
fn overlap_grid_witnesses_material(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    a_box: remus_math::aabb::Aabb3,
    b_box: remus_math::aabb::Aabb3,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    let Some((deflection, mut points)) = overlap_grid(a_box, b_box, tol) else {
        return false;
    };
    // Switch to the prepared ray classifier if this would need a mesh
    // finer than one part in 1024 of a solid's diagonal. This caps mesh
    // refinement even for a tiny overlap with a large curved solid.
    let classifier = |solid, bounds: remus_math::aabb::Aabb3| {
        let analytic = deflection < (bounds.max - bounds.min).length() / 1024.;
        let mut probe =
            crate::classify::RobustClassifier::new(topo, solid, deflection, 2. * deflection);
        move |p| {
            if analytic {
                probe.fallback_ray_cast(p)
            } else {
                probe.classify(p)
            }
        }
    };
    let mut in_a = classifier(a, a_box);
    let mut in_b = classifier(b, b_box);
    points.any(|p| {
        matches!(in_b(p), Ok(crate::classify::PointClassification::Inside))
            && matches!(in_a(p), Ok(crate::classify::PointClassification::Inside))
    })
}

/// Deflection and probe points in the overlap. The witnesses are spaced
/// over this region. Both margins must follow that spacing, or a large
/// blank hides an entire small tool.
fn overlap_grid(
    a_box: remus_math::aabb::Aabb3,
    b_box: remus_math::aabb::Aabb3,
    tol: remus_math::tolerance::Tolerance,
) -> Option<(f64, impl Iterator<Item = Point3>)> {
    let lo = Point3::new(
        a_box.min.x().max(b_box.min.x()),
        a_box.min.y().max(b_box.min.y()),
        a_box.min.z().max(b_box.min.z()),
    );
    let hi = Point3::new(
        a_box.max.x().min(b_box.max.x()),
        a_box.max.y().min(b_box.max.y()),
        a_box.max.z().min(b_box.max.z()),
    );
    let extent = hi - lo;
    if extent.x() <= tol.linear || extent.y() <= tol.linear || extent.z() <= tol.linear {
        return None;
    }
    let span = extent.length();
    let deflection = probe_deflection(span).min(span / 128.).max(tol.linear);
    let points = (0..OVERLAP_GRID.pow(3)).map(move |index| {
        #[allow(clippy::cast_precision_loss)]
        let at = |n: usize| ((n % OVERLAP_GRID) as f64 + 0.5) / OVERLAP_GRID as f64;
        Point3::new(
            extent.x().mul_add(at(index / OVERLAP_GRID.pow(2)), lo.x()),
            extent.y().mul_add(at(index / OVERLAP_GRID), lo.y()),
            extent.z().mul_add(at(index), lo.z()),
        )
    });
    Some((deflection, points))
}

/// Whether a GFA result stays inside the space its operands allow it.
///
/// [`operands_are_represented`] checks the lower half of the boolean contract —
/// that the result did not quietly LOSE an operand. This is the upper half, and
/// it fails in the opposite direction: the result keeps geometry no operand
/// entitled it to.
///
/// The bound is a fact rather than a heuristic. Removing material cannot extend
/// a shape, so a difference must sit inside its blank; an intersection is a
/// subset of both operands; and a union cannot reach beyond the two operands
/// together. In every case the result must lie within the box its operands
/// allow — including any cavity it carries, since `solid_vertices` walks inner
/// shells as well as the outer one.
///
/// This is what a difference at small model scale violates. A through-cut whose
/// blank spans z ∈ [0, s] came back spanning z ∈ [−0.5s, 1.5s] — the result had
/// kept the *tool's* full protruding extent as its hole walls — measuring 43 %
/// more volume than the blank it was cut from, which is impossible. That result
/// is topologically immaculate (correct face count, closed, manifold, Euler
/// balanced, `validate_solid` green), so every structural gate above passes it;
/// only the contract catches it.
///
/// The witness is a result VERTEX outside the allowed box, not the result's own
/// bounding box, because `solid_bounding_box` over-approximates a trimmed
/// curved face: the box ∩ sphere census case reports [−1, 11]³ for a result that
/// really lies inside [0, 10]³, since its spherical patches are bounded by their
/// untrimmed surface. Testing that loose box against the allowed one rejects
/// four correct census rows. Vertex positions carry no such slack. The allowed
/// box stays a bounding box on purpose — where an operand is curved its box is
/// larger than the operand, which can only make this test more permissive.
///
/// Rejecting routes the case to the mesh fallback, which is bounded and
/// disclosed rather than silently wrong (and under
/// [`FallbackPolicy::ExactOnly`](remus_math::context::FallbackPolicy::ExactOnly)
/// becomes a typed refusal). Margin is relative to the allowed box's own
/// diagonal, so the test is scale-free; an unmeasurable box accepts, keeping
/// this a safety net that can only ever reject on a witness.
fn result_within_operand_bounds(
    topo: &Topology,
    op: BooleanOp,
    result: SolidId,
    a: SolidId,
    b: SolidId,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    // Fast accept from the operands' vertex boxes, without sampling every
    // face. Each lies inside its operand's full box, so the allowed box built
    // from them lies inside the full allowed box (for an intersect too: the
    // overlap of smaller boxes is inside the overlap of larger ones), and a
    // non-degenerate one makes the full box non-degenerate with at least the
    // same margin. Every result vertex inside the smaller grown box is then
    // inside the full one, so the full test would accept as well.
    if let (Some(a_vertices), Some(b_vertices)) = (
        crate::measure::solid_vertex_bounding_box(topo, a),
        crate::measure::solid_vertex_bounding_box(topo, b),
    ) && vertices_within(
        topo,
        result,
        allowed_operand_box(op, a_vertices, b_vertices),
        tol,
    ) == Some(true)
    {
        return true;
    }

    let (Ok(a_box), Ok(b_box)) = (
        crate::measure::solid_bounding_box(topo, a),
        crate::measure::solid_bounding_box(topo, b),
    ) else {
        return true; // unmeasurable: keep the historic acceptance
    };
    // An inverted or degenerate allowed box carries no information (disjoint
    // intersect operands, a zero-thickness operand); do not reject on it.
    vertices_within(topo, result, allowed_operand_box(op, a_box, b_box), tol).unwrap_or(true)
}

/// The box the operands entitle a boolean result to occupy.
fn allowed_operand_box(
    op: BooleanOp,
    a_box: remus_math::aabb::Aabb3,
    b_box: remus_math::aabb::Aabb3,
) -> remus_math::aabb::Aabb3 {
    match op {
        // Material can only be removed, so the blank alone bounds the result.
        BooleanOp::Cut => a_box,
        // A subset of both operands is a subset of the smaller box. Build the
        // overlap directly; a non-overlapping pair yields an inverted box,
        // which the emptiness guard turns into an accept.
        BooleanOp::Intersect => remus_math::aabb::Aabb3 {
            min: Point3::new(
                a_box.min.x().max(b_box.min.x()),
                a_box.min.y().max(b_box.min.y()),
                a_box.min.z().max(b_box.min.z()),
            ),
            max: Point3::new(
                a_box.max.x().min(b_box.max.x()),
                a_box.max.y().min(b_box.max.y()),
                a_box.max.z().min(b_box.max.z()),
            ),
        },
        // A union reaches no further than both operands together.
        BooleanOp::Fuse => remus_math::aabb::Aabb3 {
            min: Point3::new(
                a_box.min.x().min(b_box.min.x()),
                a_box.min.y().min(b_box.min.y()),
                a_box.min.z().min(b_box.min.z()),
            ),
            max: Point3::new(
                a_box.max.x().max(b_box.max.x()),
                a_box.max.y().max(b_box.max.y()),
                a_box.max.z().max(b_box.max.z()),
            ),
        },
    }
}

/// Whether every vertex of `result` lies in `allowed`, grown by a margin of
/// one part per million of its diagonal (at least the linear tolerance).
/// `None` when `allowed` is inverted or degenerate, which carries no
/// information; `Some(true)` when the result's vertices cannot be read (the
/// historic acceptance).
fn vertices_within(
    topo: &Topology,
    result: SolidId,
    allowed: remus_math::aabb::Aabb3,
    tol: remus_math::tolerance::Tolerance,
) -> Option<bool> {
    let extent = allowed.max - allowed.min;
    if !(extent.x() >= 0.0 && extent.y() >= 0.0 && extent.z() >= 0.0) {
        return None;
    }

    let margin = (extent.length() * 1e-6).max(tol.linear);
    let grown = allowed.expanded(margin);

    let Ok(vertices) = remus_topology::explorer::solid_vertices(topo, result) else {
        return Some(true);
    };
    Some(!vertices.iter().any(|&vid| {
        topo.vertex(vid)
            .is_ok_and(|v| !grown.contains_point(v.point()))
    }))
}

/// Returns `true` when two axis-aligned boxes are separated on at least
/// one axis by more than `margin` — i.e. their (margin-expanded) extents
/// do not overlap and the solids they bound provably do not intersect.
///
/// The `margin` shrinks the overlap test so boxes that only touch (or
/// nearly touch) within `margin` are treated as separated: a shared
/// face/edge/corner has zero overlap volume.
fn aabbs_separated(a: &remus_math::aabb::Aabb3, b: &remus_math::aabb::Aabb3, margin: f64) -> bool {
    a.max.x() < b.min.x() + margin
        || b.max.x() < a.min.x() + margin
        || a.max.y() < b.min.y() + margin
        || b.max.y() < a.min.y() + margin
        || a.max.z() < b.min.z() + margin
        || b.max.z() < a.min.z() + margin
}

/// The widest gap between two axis-aligned boxes along an axis, negative by
/// how far they overlap where there is none.
fn aabb_gap(a: &remus_math::aabb::Aabb3, b: &remus_math::aabb::Aabb3) -> f64 {
    (0..3)
        .flat_map(|k| [b.min.0[k] - a.max.0[k], a.min.0[k] - b.max.0[k]])
        .fold(f64::NEG_INFINITY, f64::max)
}

/// Whether the corners the solids' own carriers make are certified within
/// `room` of the stored ones, for a shortcut to an empty result that reads
/// only those (see `separation::junction`). The browser kernel carries no
/// certificates, and takes the stored boundary at its word.
fn corners_stay_within<const N: usize>(topo: &Topology, solids: [SolidId; N], room: f64) -> bool {
    #[cfg(not(target_arch = "wasm32"))]
    let within = |&solid: &SolidId| separation::corners_stay_within(topo, solid, room);
    #[cfg(target_arch = "wasm32")]
    let within = |_: &SolidId| {
        let _ = (topo, room);
        true
    };
    solids.iter().all(within)
}

/// Returns `true` when two axis-aligned boxes have a *clear gap* exceeding
/// `margin` on at least one axis — i.e. they are separated by a real positive
/// distance, not merely touching.
///
/// This is intentionally stricter than [`aabbs_separated`]: a shared
/// face/edge/corner (zero gap) returns `false` here. Touching solids must NOT
/// be treated as disjoint by the fuse fast path — their shared geometry has to
/// be welded by GFA.
fn aabbs_clear_gap(a: &remus_math::aabb::Aabb3, b: &remus_math::aabb::Aabb3, margin: f64) -> bool {
    b.min.x() - a.max.x() > margin
        || a.min.x() - b.max.x() > margin
        || b.min.y() - a.max.y() > margin
        || a.min.y() - b.max.y() > margin
        || b.min.z() - a.max.z() > margin
        || a.min.z() - b.max.z() > margin
}

/// Returns `true` when solids `a` and `b` are provably spatially disjoint with
/// a clear gap: every connected face component of `a` is separated from every
/// connected face component of `b` by more than `margin` on some axis.
///
/// Soundness: components containing NURBS faces are rejected because their
/// sampled bounding boxes are not guaranteed to contain every surface
/// extremum. The remaining component AABBs come from
/// [`crate::measure::face_set_bounding_box`] and are conservative *outer*
/// bounds (vertices plus analytic surface-curvature expansion). If two
/// components' true geometry overlapped or touched, their
/// boxes would touch or overlap and [`aabbs_clear_gap`] would (correctly)
/// return `false`. So a `true` result guarantees a real positive gap between
/// the two solids — never a false "disjoint" for touching/coincident inputs,
/// which must still go through GFA to weld shared geometry.
///
/// Component-level (rather than whole-solid) granularity is essential: a
/// multi-region solid (e.g. an accumulator of several already-merged disjoint
/// pieces) has a single outer shell whose overall box overlaps a nearby piece,
/// yet none of its pieces actually touch that piece. [`assembly::face_components`]
/// recovers the individual pieces from the merged shell.
///
/// Returns `false` on any topology error or empty operand (fall through to the
/// general path) rather than risking an unsound merge.
fn solids_provably_disjoint(topo: &Topology, a: SolidId, b: SolidId, margin: f64) -> bool {
    let comps_a = assembly::face_components(topo, a);
    let comps_b = assembly::face_components(topo, b);
    if comps_a.is_empty() || comps_b.is_empty() {
        return false;
    }
    // Cheap refutation first. Each component's curvature-expanded box below
    // contains its vertex box, and growing a box can only close a gap, so a
    // component pair whose vertex boxes already lack a clear gap cannot have
    // one in the expanded boxes either — the verdict is `false` without
    // sampling any curved boundary. (A vertex box that cannot be built has
    // the expanded box's error conditions, which also answer `false`.)
    let vertex_boxes = |comps: &[Vec<FaceId>]| -> Option<Vec<remus_math::aabb::Aabb3>> {
        comps
            .iter()
            .map(|faces| crate::measure::face_set_vertex_bounding_box(topo, faces).ok())
            .collect()
    };
    let (Some(vertex_a), Some(vertex_b)) = (vertex_boxes(&comps_a), vertex_boxes(&comps_b)) else {
        return false;
    };
    if !vertex_a
        .iter()
        .all(|ba| vertex_b.iter().all(|bb| aabbs_clear_gap(ba, bb, margin)))
    {
        return false;
    }
    let boxes = |comps: &[Vec<FaceId>]| -> Option<Vec<remus_math::aabb::Aabb3>> {
        comps
            .iter()
            .map(|faces| {
                let has_nurbs = faces.iter().try_fold(false, |has_nurbs, &face_id| {
                    topo.face(face_id)
                        .map(|face| has_nurbs || matches!(face.surface(), FaceSurface::Nurbs(_)))
                        .ok()
                })?;
                if has_nurbs {
                    return None;
                }
                crate::measure::face_set_bounding_box(topo, faces).ok()
            })
            .collect()
    };
    let (Some(boxes_a), Some(boxes_b)) = (boxes(&comps_a), boxes(&comps_b)) else {
        return false;
    };
    boxes_a
        .iter()
        .all(|ba| boxes_b.iter().all(|bb| aabbs_clear_gap(ba, bb, margin)))
}

/// Relationships proved geometrically before taking copy/empty shortcuts.
#[allow(clippy::struct_excessive_bools)] // Independent proved relations and one refusal gate.
struct TrivialRelation {
    identical: bool,
    a_in_b: bool,
    b_in_a: bool,
    uncertified_carrier_relation: bool,
}

/// The native sphere representation is two complementary equator loops.
/// Merely seeing spherical carriers would also accept arbitrary trimmed caps.
#[allow(clippy::cast_precision_loss, clippy::float_cmp)] // Same-carrier equality is intentional.
pub(crate) fn full_sphere_primitive(topo: &Topology, faces: &[FaceId]) -> bool {
    let [north, south] = faces else { return false };
    let (Ok(north), Ok(south)) = (topo.face(*north), topo.face(*south)) else {
        return false;
    };
    let (FaceSurface::Sphere(a), FaceSurface::Sphere(b)) = (north.surface(), south.surface())
    else {
        return false;
    };
    if a.center() != b.center() || a.radius() != b.radius() || a.z_axis() != b.z_axis() {
        return false;
    }
    let (Ok(north_wire), Ok(south_wire)) =
        (topo.wire(north.outer_wire()), topo.wire(south.outer_wire()))
    else {
        return false;
    };
    let edges = north_wire.edges();
    if edges.len() < 4
        || edges.len() != south_wire.edges().len()
        || !edges
            .iter()
            .zip(south_wire.edges().iter().rev())
            .all(|(a, b)| a.edge() == b.edge() && a.is_forward() != b.is_forward())
    {
        return false;
    }
    let mut angles = Vec::with_capacity(edges.len());
    for oe in edges {
        let Ok(edge) = topo.edge(oe.edge()) else {
            return false;
        };
        if !matches!(edge.curve(), EdgeCurve::Line | EdgeCurve::Circle(_))
            || edge.strict_domain().is_err()
        {
            return false;
        }
        let Ok(vertex) = topo.vertex(oe.oriented_start(edge)) else {
            return false;
        };
        let offset = vertex.point() - a.center();
        // Only arithmetic roundoff is accepted in the equator certificate.
        let roundoff = 128.0
            * f64::EPSILON
            * a.radius()
                .max(a.center().x().abs())
                .max(a.center().y().abs())
                .max(a.center().z().abs());
        if offset.dot(a.z_axis()).abs() > roundoff
            || (offset.length() - a.radius()).abs() > roundoff
        {
            return false;
        }
        angles.push(offset.dot(a.y_axis()).atan2(offset.dot(a.x_axis())));
    }
    let all_lines = edges.iter().all(|oe| {
        topo.edge(oe.edge())
            .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Line))
    });
    if !all_lines {
        let roundoff = 128.0
            * f64::EPSILON
            * a.radius()
                .max(a.center().x().abs())
                .max(a.center().y().abs())
                .max(a.center().z().abs());
        if !north_wire.is_closed()
            || !south_wire.is_closed()
            || !circular_sphere_equator_partition(topo, a, edges, roundoff)
        {
            return false;
        }
    }
    let mut winding = 0.0;
    let mut sign = 0.0_f64;
    for i in 0..angles.len() {
        let difference = angles[(i + 1) % angles.len()] - angles[i];
        let step = difference.sin().atan2(difference.cos());
        if step.abs() <= f64::EPSILON || (sign != 0.0 && step.signum() != sign) {
            return false;
        }
        sign = step.signum();
        winding += step;
    }
    (winding.abs() - std::f64::consts::TAU).abs() <= 128.0 * f64::EPSILON * edges.len() as f64
}

/// Complete cylinder/frustum walls have two full-circle caps and one doubled
/// seam. Arbitrary cap outlines and cropped wall trims do not qualify.
fn full_rotation_primitive(topo: &Topology, faces: &[FaceId], require_full_trim: bool) -> bool {
    let mut rims = Vec::new();
    let mut wall = None;
    let mut wall_surface = None;
    for &fid in faces {
        let Ok(face) = topo.face(fid) else {
            return false;
        };
        let Ok(wire) = topo.wire(face.outer_wire()) else {
            return false;
        };
        if matches!(face.surface(), FaceSurface::Plane { .. }) {
            let [rim] = wire.edges() else { return false };
            let Ok(edge) = topo.edge(rim.edge()) else {
                return false;
            };
            if !edge.is_closed() || !matches!(edge.curve(), EdgeCurve::Circle(_)) {
                return false;
            }
            if require_full_trim {
                if edge.strict_domain().is_err() {
                    return false;
                }
                let Some((a, b)) = edge.trim() else {
                    return false;
                };
                if ((b - a).abs() - std::f64::consts::TAU).abs()
                    > 64.0 * f64::EPSILON * std::f64::consts::TAU
                {
                    return false;
                }
            }
            rims.push(rim.edge());
        } else {
            if wall.is_some() {
                return false;
            }
            wall = Some(wire);
            wall_surface = Some(face.surface());
        }
    }
    let (Some(wall), Some(surface)) = (wall, wall_surface) else {
        return false;
    };
    for &fid in faces {
        let Ok(face) = topo.face(fid) else {
            return false;
        };
        if let FaceSurface::Plane { normal, d } = face.surface() {
            let Ok(wire) = topo.wire(face.outer_wire()) else {
                return false;
            };
            let Ok(edge) = topo.edge(wire.edges()[0].edge()) else {
                return false;
            };
            let EdgeCurve::Circle(circle) = edge.curve() else {
                return false;
            };
            if !rotation_rim_on_carrier(circle, surface, *normal, *d) {
                return false;
            }
        }
    }
    if let [rim] = rims.as_slice() {
        let [base, up, down] = wall.edges() else {
            return false;
        };
        if base.edge() != *rim || up.edge() != down.edge() || up.is_forward() == down.is_forward() {
            return false;
        }
        let (Ok(rim), Ok(seam)) = (topo.edge(*rim), topo.edge(up.edge())) else {
            return false;
        };
        let (FaceSurface::Cone(cone), EdgeCurve::Circle(circle)) = (surface, rim.curve()) else {
            return false;
        };
        if !matches!(seam.curve(), EdgeCurve::Line)
            || seam.is_closed()
            || (require_full_trim && seam.strict_domain().is_err())
        {
            return false;
        }
        let apex_vertex = if seam.start() == rim.start() {
            seam.end()
        } else if seam.end() == rim.start() {
            seam.start()
        } else {
            return false;
        };
        let (Ok(apex_vertex), Ok(rim_vertex)) =
            (topo.vertex(apex_vertex), topo.vertex(rim.start()))
        else {
            return false;
        };
        let roundoff = 256.0
            * f64::EPSILON
            * circle
                .radius()
                .max(cone.apex().x().abs())
                .max(cone.apex().y().abs())
                .max(cone.apex().z().abs())
                .max(1.0);
        let rim_offset = rim_vertex.point() - circle.center();
        return (apex_vertex.point() - cone.apex()).length() <= roundoff
            && rim_offset.dot(circle.normal()).abs() <= roundoff
            && (rim_offset.length() - circle.radius()).abs() <= roundoff;
    }
    let [first, second] = rims.as_slice() else {
        return false;
    };
    let [bottom, up, top, down] = wall.edges() else {
        return false;
    };
    if up.edge() != down.edge()
        || up.is_forward() == down.is_forward()
        || !((bottom.edge() == *first && top.edge() == *second)
            || (bottom.edge() == *second && top.edge() == *first))
    {
        return false;
    }
    topo.edge(up.edge()).is_ok_and(|edge| {
        matches!(edge.curve(), EdgeCurve::Line)
            && !edge.is_closed()
            && (!require_full_trim || edge.strict_domain().is_ok())
    })
}

/// Algebraic full-circle compatibility with the finite wall and cap plane.
/// This rejects closed trimmed impostors whose rims belong to other carriers.
fn rotation_rim_on_carrier(
    circle: &remus_math::curves::Circle3D,
    surface: &FaceSurface,
    normal: Vec3,
    d: f64,
) -> bool {
    let (origin, axis, expected_radius) = match surface {
        FaceSurface::Cylinder(cylinder) => (cylinder.origin(), cylinder.axis(), cylinder.radius()),
        FaceSurface::Cone(cone) => {
            let axial = (circle.center() - cone.apex()).dot(cone.axis());
            if axial <= 0.0 {
                return false;
            }
            (cone.apex(), cone.axis(), axial / cone.half_angle().tan())
        }
        FaceSurface::Plane { .. }
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => return false,
    };
    let offset = circle.center() - origin;
    let scale = circle
        .radius()
        .max(expected_radius)
        .max(origin.x().abs())
        .max(origin.y().abs())
        .max(origin.z().abs())
        .max(circle.center().x().abs())
        .max(circle.center().y().abs())
        .max(circle.center().z().abs())
        .max(1.0);
    let roundoff = 256.0 * f64::EPSILON * scale;
    circle.normal().cross(axis).length() <= 256.0 * f64::EPSILON
        && normal.cross(axis).length() <= 256.0 * f64::EPSILON
        && (offset - axis * offset.dot(axis)).length() <= roundoff
        && (circle.radius() - expected_radius).abs() <= roundoff
        && (normal.dot(circle.center() - Point3::new(0.0, 0.0, 0.0)) - d).abs() <= roundoff
}

/// Native full tori encode the complete doubly-periodic carrier as the
/// fundamental polygon a,b,a^-1,b^-1 over two closed degenerate line seams.
fn full_torus_primitive(topo: &Topology, solid: SolidId) -> bool {
    let Ok(solid) = topo.solid(solid) else {
        return false;
    };
    if !solid.inner_shells().is_empty() {
        return false;
    }
    let Ok(shell) = topo.shell(solid.outer_shell()) else {
        return false;
    };
    let [fid] = shell.faces() else { return false };
    let Ok(face) = topo.face(*fid) else {
        return false;
    };
    if face.is_reversed()
        || !face.inner_wires().is_empty()
        || !matches!(face.surface(), FaceSurface::Torus(_))
    {
        return false;
    }
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    let [a, b, ar, br] = wire.edges() else {
        return false;
    };
    if a.edge() == b.edge()
        || a.edge() != ar.edge()
        || b.edge() != br.edge()
        || a.is_forward() == ar.is_forward()
        || b.is_forward() == br.is_forward()
    {
        return false;
    }
    let (Ok(a), Ok(b)) = (topo.edge(a.edge()), topo.edge(b.edge())) else {
        return false;
    };
    matches!(a.curve(), EdgeCurve::Line)
        && matches!(b.curve(), EdgeCurve::Line)
        && a.is_closed()
        && b.is_closed()
        && a.start() == b.start()
}

/// A classifier alone is not a certificate that arbitrary trimmed faces fill
/// its complete region. Keep shortcuts inside closed, hole-free primitive
/// carriers and closed straight-edged convex polyhedra. Mixed, reversed and
/// cavity-bearing bodies must reach the boolean pipeline.
fn qualified_convex_container(
    topo: &Topology,
    solid: SolidId,
    classifier: &remus_algo::classifier::AnalyticClassifier,
) -> bool {
    qualified_primitive_region(topo, solid, classifier, true)
}

/// Parameter-rebuilding merge paths historically accept a closed full rim
/// whose stored trim was shortened (the edge-trims regression contract). That
/// malformed closed-edge metadata is distinct from a valid cropped body,
/// whose wall/cap composition fails this canonical topology check. This mode
/// only selects the existing primitive reconstruction path; it never proves
/// whole-region containment, which always requires explicit full-turn trims.
fn canonical_primitive_merge_operand(
    topo: &Topology,
    solid: SolidId,
    classifier: &remus_algo::classifier::AnalyticClassifier,
) -> bool {
    qualified_primitive_region(topo, solid, classifier, false)
}

/// Legacy cone reconstruction selects a dimensionless r/z slope from an
/// endpoint whose axial distance exceeds linear tolerance. Share that exact
/// selector with the refusal gate so unrelated different-slope cones can
/// continue to the general boolean path.
fn cone_rebuild_slope(
    classifier: &remus_algo::classifier::AnalyticClassifier,
    tol: remus_math::tolerance::Tolerance,
) -> Option<f64> {
    let remus_algo::classifier::AnalyticClassifier::Cone {
        z_min,
        z_max,
        r_at_z_min,
        r_at_z_max,
        ..
    } = classifier
    else {
        return None;
    };
    if z_max.abs() > tol.linear {
        Some(r_at_z_max / z_max)
    } else if z_min.abs() > tol.linear {
        Some(r_at_z_min / z_min)
    } else {
        None
    }
}

/// Bound the displacement incurred by reconstructing B in A's carrier
/// frame, including radial parameter differences. The legacy dot/slope tests
/// select candidates only; they cannot certify finite geometry at large scale.
fn certified_rebuild_alignment(
    a: &remus_algo::classifier::AnalyticClassifier,
    b: &remus_algo::classifier::AnalyticClassifier,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    use remus_algo::classifier::AnalyticClassifier;
    match (a, b) {
        (
            AnalyticClassifier::Cylinder {
                origin: ao,
                axis: aa,
                radius: ar,
                ..
            },
            AnalyticClassifier::Cylinder {
                origin: bo,
                axis: ba,
                radius: br,
                z_min,
                z_max,
            },
        ) => {
            let residual = (*aa - *ba).length();
            let offset = *bo - *ao;
            let perpendicular = offset - *aa * offset.dot(*aa);
            let extent = z_min.abs().max(z_max.abs()).hypot(*br);
            residual <= 128.0 * f64::EPSILON
                && perpendicular.length() + extent * residual + (ar - br).abs() <= tol.linear
        }
        (
            AnalyticClassifier::Cone {
                origin: ao,
                axis: aa,
                ..
            },
            AnalyticClassifier::Cone {
                origin: bo,
                axis: ba,
                z_min: bl,
                z_max: bh,
                r_at_z_min: brl,
                r_at_z_max: brh,
            },
        ) => {
            let (Some(sa), Some(sb)) = (cone_rebuild_slope(a, tol), cone_rebuild_slope(b, tol))
            else {
                return false;
            };
            let residual = (*aa - *ba).length();
            let axial_extent = bl.abs().max(bh.abs());
            let radial_extent = brl.abs().max(brh.abs());
            residual <= 128.0 * f64::EPSILON
                && (*ao - *bo).length()
                    + axial_extent.hypot(radial_extent) * residual
                    + axial_extent * (sa - sb).abs()
                    <= tol.linear
        }
        _ => false,
    }
}

fn qualified_primitive_region(
    topo: &Topology,
    solid: SolidId,
    classifier: &remus_algo::classifier::AnalyticClassifier,
    require_full_trim: bool,
) -> bool {
    use remus_algo::classifier::AnalyticClassifier;
    // The recognizer represents a pointed cone as one cone constraint plus
    // one cap halfspace: its single cap cannot establish two cap heights.
    // Normalize only that canonical apex-ended family before proving the
    // complete rim/seam topology. Other mixed analytic regions stay excluded.
    if let AnalyticClassifier::ConvexAnalytic {
        planes,
        cylinders,
        cones,
    } = classifier
    {
        let [(origin, axis, z_min, z_max, r_at_z_min, r_at_z_max)] = cones.as_slice() else {
            return false;
        };
        if planes.len() != 1 || !cylinders.is_empty() || *z_min != 0.0 || *r_at_z_min != 0.0 {
            return false;
        }
        let cone = AnalyticClassifier::Cone {
            origin: *origin,
            axis: *axis,
            z_min: *z_min,
            z_max: *z_max,
            r_at_z_min: *r_at_z_min,
            r_at_z_max: *r_at_z_max,
        };
        return qualified_primitive_region(topo, solid, &cone, require_full_trim);
    }
    let Ok(solid) = topo.solid(solid) else {
        return false;
    };
    if !solid.inner_shells().is_empty() {
        return false;
    }
    let Ok(shell) = topo.shell(solid.outer_shell()) else {
        return false;
    };
    if remus_topology::validation::validate_shell_closed(shell, topo).is_err() {
        return false;
    }
    let mut curved = 0;
    let mut planes = 0;
    for &fid in shell.faces() {
        let Ok(face) = topo.face(fid) else {
            return false;
        };
        if face.is_reversed() || !face.inner_wires().is_empty() {
            return false;
        }
        let matches_carrier = match (classifier, face.surface()) {
            (AnalyticClassifier::Sphere { .. }, FaceSurface::Sphere(_)) => true,
            (AnalyticClassifier::Cylinder { .. }, FaceSurface::Cylinder(_))
            | (AnalyticClassifier::Cone { .. }, FaceSurface::Cone(_)) => {
                curved += 1;
                true
            }
            (AnalyticClassifier::Cylinder { axis, .. }, FaceSurface::Plane { normal, .. })
            | (AnalyticClassifier::Cone { axis, .. }, FaceSurface::Plane { normal, .. }) => {
                planes += 1;
                axis.cross(*normal).length() <= 64.0 * f64::EPSILON
            }
            (
                AnalyticClassifier::Box { .. } | AnalyticClassifier::ConvexPolyhedron { .. },
                FaceSurface::Plane { .. },
            ) => {
                let Ok(wire) = topo.wire(face.outer_wire()) else {
                    return false;
                };
                wire.edges().iter().all(|oe| {
                    topo.edge(oe.edge())
                        .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Line))
                })
            }
            (
                _,
                FaceSurface::Plane { .. }
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Nurbs(_),
            ) => false,
        };
        if !matches_carrier {
            return false;
        }
    }
    match classifier {
        AnalyticClassifier::Sphere { .. } => full_sphere_primitive(topo, shell.faces()),
        AnalyticClassifier::Cylinder { .. } => {
            curved == 1
                && planes == 2
                && full_rotation_primitive(topo, shell.faces(), require_full_trim)
        }
        AnalyticClassifier::Cone { .. } => {
            curved == 1
                && (planes == 1 || planes == 2)
                && full_rotation_primitive(topo, shell.faces(), require_full_trim)
        }
        AnalyticClassifier::Box { .. } | AnalyticClassifier::ConvexPolyhedron { .. } => {
            shell.faces().len() >= 4
        }
        _ => false,
    }
}

fn bound_corners(bound: remus_math::aabb::Aabb3) -> [Point3; 8] {
    std::array::from_fn(|i| {
        Point3::new(
            if i & 1 == 0 {
                bound.min.x()
            } else {
                bound.max.x()
            },
            if i & 2 == 0 {
                bound.min.y()
            } else {
                bound.max.y()
            },
            if i & 4 == 0 {
                bound.min.z()
            } else {
                bound.max.z()
            },
        )
    })
}

/// Points whose convex hull encloses every face of a solid. Straight planar
/// patches use their complete boundary vertex hull; other patches use
/// conservative whole-carrier/control-hull bounds, never sampled boxes.
fn containment_hull(topo: &Topology, solid: SolidId) -> Option<Vec<Point3>> {
    let mut points = Vec::new();
    for fid in remus_topology::explorer::solid_faces(topo, solid).ok()? {
        let face = topo.face(fid).ok()?;
        let edges = remus_topology::explorer::face_edges(topo, fid).ok()?;
        if face.surface().is_planar()
            && edges.iter().all(|&eid| {
                topo.edge(eid)
                    .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Line))
            })
        {
            for vid in remus_topology::explorer::face_vertices(topo, fid).ok()? {
                points.push(topo.vertex(vid).ok()?.point());
            }
            continue;
        }
        // Cylinder/cone bounds need a finite axial interval. A linear axial
        // coordinate attains its extrema on the boundary of a finite patch;
        // each boundary curve has a conservative whole-span box.
        let bound = match face.surface() {
            FaceSurface::Cylinder(cylinder) => {
                let (lo, hi) =
                    boundary_axial_range(topo, &edges, cylinder.origin(), cylinder.axis())?;
                remus_geometry::bounds::surface::cylinder_slab_bounds(cylinder, lo, hi)
            }
            FaceSurface::Cone(cone) => {
                let (mut lo, mut hi) =
                    boundary_axial_range(topo, &edges, cone.apex(), cone.axis())?;
                // A cap holding the apex reaches past its boundary's range
                // to the apex, at axial zero.
                if remus_check::util::cone_face_may_hold_apex(topo, fid).unwrap_or(true) {
                    lo = lo.min(0.0);
                    hi = hi.max(0.0);
                }
                let axial_scale = cone.half_angle().sin();
                remus_geometry::bounds::surface::cone_slab_bounds(
                    cone,
                    lo / axial_scale,
                    hi / axial_scale,
                )
            }
            FaceSurface::Plane { .. }
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => {
                let bound = remus_check::distance::face_bounds::face_bound(topo, fid).ok()?;
                if !bound.prunable {
                    return None;
                }
                remus_geometry::bounds::FiniteBound::conservative(bound.aabb)
            }
        };
        if !bound.is_prunable() {
            return None;
        }
        points.extend(bound_corners(bound.aabb()));
    }
    (!points.is_empty()).then_some(points)
}

/// Whether a face of `solid` is a cone patch that may hold its apex while
/// none of its edges reaches it (the point of a cone a plane cut off after
/// the seam to the apex was cut away). The boolean engine bounds, charts
/// and classifies a cone face by its boundary alone (its section boxes, its
/// `v` band, its ray trims), which such a face breaks: the apex lies past
/// every boundary sample. A pair holding one takes no exact route, so its
/// boolean is refused or disclosed as approximate rather than built wrong.
/// An unreadable face counts as holding one.
fn holds_unreached_cone_apex(topo: &Topology, solid: SolidId) -> bool {
    let Ok(faces) = remus_topology::explorer::solid_faces(topo, solid) else {
        return true;
    };
    faces.into_iter().any(|fid| {
        topo.face(fid).map_or(true, |face| {
            matches!(face.surface(), FaceSurface::Cone(_))
                && remus_check::util::cone_face_may_hold_apex(topo, fid).unwrap_or(true)
        })
    })
}

/// A strict gap between complete, finite geometry bounds proves that even
/// unqualified carrier regions are disjoint. Unlike the legacy measured
/// component boxes, these bounds include whole curve spans and surface/control
/// hulls; an unknown bound, empty operand or nonfinite coordinate fails closed.
fn certified_solids_clear_gap(topo: &Topology, a: SolidId, b: SolidId, margin: f64) -> bool {
    if !margin.is_finite() || margin < 0.0 {
        return false;
    }
    let bounds = |solid| {
        let points = containment_hull(topo, solid)?;
        if points
            .iter()
            .any(|point| !point.x().is_finite() || !point.y().is_finite() || !point.z().is_finite())
        {
            return None;
        }
        remus_math::aabb::Aabb3::try_from_points(points)
    };
    match (bounds(a), bounds(b)) {
        (Some(a), Some(b)) => aabbs_clear_gap(&a, &b, margin),
        _ => false,
    }
}

fn boundary_axial_range(
    topo: &Topology,
    edges: &[remus_topology::EdgeId],
    origin: Point3,
    axis: Vec3,
) -> Option<(f64, f64)> {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for &eid in edges {
        let bound = remus_check::distance::face_bounds::edge_span_bound(topo, eid).ok()?;
        if !bound.is_prunable() {
            return None;
        }
        for point in bound_corners(bound.aabb()) {
            let axial = (point - origin).dot(axis);
            lo = lo.min(axial);
            hi = hi.max(axial);
        }
    }
    (lo.is_finite() && hi.is_finite()).then_some((lo, hi))
}

/// Arithmetic-scale residual for the same unoriented axis. Callers also
/// propagate this residual into spatial bounds, so large geometry cannot
/// conceal a meaningful tilt behind a small angular comparison.
fn unoriented_axis_residual(a: Vec3, b: Vec3) -> f64 {
    (a - b).length().min((a + b).length())
}

/// A complete ball lies strictly inside a finite cylinder when its radial
/// extent and both axial extremes have positive clearance. The enclosing
/// sphere box is unnecessarily wide in the radial plane. Use the actual
/// support extents, with an arithmetic allowance for carrier qualification,
/// subtraction, projection and axis normalization; uncertain/touching cases
/// remain outside this certificate even for a non-strict containment query.
fn certified_sphere_in_cylinder(
    sphere: &remus_algo::classifier::AnalyticClassifier,
    cylinder: &remus_algo::classifier::AnalyticClassifier,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    use remus_algo::classifier::AnalyticClassifier;
    let (
        AnalyticClassifier::Sphere { center, radius },
        AnalyticClassifier::Cylinder {
            origin,
            axis,
            radius: cylinder_radius,
            z_min,
            z_max,
        },
    ) = (sphere, cylinder)
    else {
        return false;
    };
    let values = [
        center.x(),
        center.y(),
        center.z(),
        origin.x(),
        origin.y(),
        origin.z(),
        axis.x(),
        axis.y(),
        axis.z(),
        *radius,
        *cylinder_radius,
        *z_min,
        *z_max,
        tol.linear,
    ];
    if values.iter().any(|value| !value.is_finite())
        || *radius <= 0.0
        || *cylinder_radius <= 0.0
        || z_min >= z_max
        || tol.linear < 0.0
    {
        return false;
    }
    // Hypot avoids overflowing squared finite components. Stored analytic
    // axes must already be unit vectors to arithmetic accuracy; normalization
    // here removes their last-bit length error without accepting a scaled axis.
    let norm = axis.x().hypot(axis.y()).hypot(axis.z());
    if !norm.is_finite() || (norm - 1.0).abs() > 128.0 * f64::EPSILON {
        return false;
    }
    let axis = *axis * norm.recip();
    let offset = *center - *origin;
    let axial = offset.dot(axis);
    let cross = offset.cross(axis);
    let radial = cross.x().hypot(cross.y()).hypot(cross.z());
    let offset_norm = offset.x().hypot(offset.y()).hypot(offset.z());
    let scale = values[..13]
        .iter()
        .fold(offset_norm.max(1.0), |scale, value| scale.max(value.abs()));
    // The primitive qualification checks use allowances of at most 256 eps
    // at this coordinate scale. Four times that also covers the bounded
    // arithmetic above and does not turn a geometric tolerance into coverage.
    let margin = tol.linear + 1024.0 * f64::EPSILON * scale;
    let radial_extent = radial + radius;
    let axial_low = axial - radius;
    let axial_high = axial + radius;
    let radial_limit = cylinder_radius - margin;
    let axial_low_limit = z_min + margin;
    let axial_high_limit = z_max - margin;
    [
        norm,
        axial,
        radial,
        offset_norm,
        margin,
        radial_extent,
        axial_low,
        axial_high,
        radial_limit,
        axial_low_limit,
        axial_high_limit,
    ]
    .iter()
    .all(|value| value.is_finite())
        && radial_extent < radial_limit
        && axial_low > axial_low_limit
        && axial_high < axial_high_limit
}

/// The local fallback below requires exactly stored Cartesian frames, so it
/// cannot hide a real tilt or normalization error behind a rounded dot product.
#[allow(clippy::float_cmp)]
fn cartesian_axis(axis: Vec3) -> Option<usize> {
    (0..3).find(|&component| {
        axis.0[component].abs() == 1.0
            && (0..3).all(|other| other == component || axis.0[other] == 0.0)
    })
}

#[allow(clippy::float_cmp)]
fn cartesian_frame(x: Vec3, y: Vec3, z: Vec3) -> bool {
    cartesian_axis(x).is_some()
        && cartesian_axis(y).is_some()
        && cartesian_axis(z).is_some()
        && x.dot(y) == 0.0
        && x.cross(y) == z
}

/// Bound the difference of two rounded coordinates by their rounding cells.
/// This is a measured representable spacing, not a multiple of world scale.
/// Arithmetic on the resulting local offsets is covered separately.
fn coordinate_rounding_radius(a: Point3, b: Point3) -> Option<f64> {
    let spacing = |value: f64| {
        if !value.is_finite() {
            return None;
        }
        let magnitude = value.abs();
        let next = f64::from_bits(magnitude.to_bits() + 1);
        let spacing = next - magnitude;
        spacing.is_finite().then_some(spacing)
    };
    let mut radius = 0.0_f64;
    for component in 0..3 {
        let width = 0.5 * (spacing(a.0[component])? + spacing(b.0[component])?);
        radius = radius.hypot(width);
    }
    radius.is_finite().then_some(radius)
}

/// Translation-safe fallback for the strictly canonical family. The ordinary
/// certificate retains its world-scale qualification allowance. Removing that
/// allowance here requires zero carrier/frame/cap/seam mismatch and explicitly
/// bounded equator/rim rounding. In particular, a world-scale-qualified sphere
/// loop shifted off its equator is never promoted to a complete ball.
#[allow(clippy::float_cmp, clippy::too_many_arguments)]
fn certified_cartesian_sphere_in_cylinder(
    topo: &Topology,
    sphere_id: SolidId,
    cylinder_id: SolidId,
    sphere: &remus_algo::classifier::AnalyticClassifier,
    cylinder: &remus_algo::classifier::AnalyticClassifier,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    use remus_algo::classifier::AnalyticClassifier;
    let (
        AnalyticClassifier::Sphere { center, radius },
        AnalyticClassifier::Cylinder {
            origin,
            axis,
            radius: cylinder_radius,
            z_min,
            z_max,
        },
    ) = (sphere, cylinder)
    else {
        return false;
    };
    let Some(axial_component) = cartesian_axis(*axis) else {
        return false;
    };
    let local_roundoff = 64.0 * f64::EPSILON * radius.max(*cylinder_radius).max(1.0);
    if !local_roundoff.is_finite() || *radius <= 0.0 || *cylinder_radius <= 0.0 {
        return false;
    }
    let Ok(sphere_faces) = remus_topology::explorer::solid_faces(topo, sphere_id) else {
        return false;
    };
    let mut sphere_excess = 0.0_f64;
    for fid in sphere_faces {
        let Ok(face) = topo.face(fid) else {
            return false;
        };
        let FaceSurface::Sphere(carrier) = face.surface() else {
            return false;
        };
        let Some(equator_component) = cartesian_axis(carrier.z_axis()) else {
            return false;
        };
        if carrier.center() != *center
            || carrier.radius() != *radius
            || !cartesian_frame(carrier.x_axis(), carrier.y_axis(), carrier.z_axis())
        {
            return false;
        }
        let Ok(vertices) = remus_topology::explorer::face_vertices(topo, fid) else {
            return false;
        };
        for vid in vertices {
            let Ok(vertex) = topo.vertex(vid) else {
                return false;
            };
            let point = vertex.point();
            // Exact equator-plane membership plus the inherited complementary
            // full winding proves both hemispheres, even if rounded radial
            // coordinates lie slightly inside or outside the carrier circle.
            if point.0[equator_component] != center.0[equator_component] {
                return false;
            }
            let offset = point - *center;
            let norm = offset.x().hypot(offset.y()).hypot(offset.z());
            let Some(rounding) = coordinate_rounding_radius(point, *center) else {
                return false;
            };
            let residual = norm - radius;
            if !residual.is_finite() || residual.abs() > rounding + local_roundoff {
                return false;
            }
            sphere_excess = sphere_excess.max(residual.max(0.0) + rounding + local_roundoff);
        }
    }
    let Ok(cylinder_faces) = remus_topology::explorer::solid_faces(topo, cylinder_id) else {
        return false;
    };
    let mut lower = None;
    let mut upper = None;
    let mut seam = None;
    let mut rim_uncertainty = 0.0_f64;
    for fid in cylinder_faces {
        let Ok(face) = topo.face(fid) else {
            return false;
        };
        let Ok(wire) = topo.wire(face.outer_wire()) else {
            return false;
        };
        match face.surface() {
            FaceSurface::Cylinder(carrier) => {
                if carrier.origin() != *origin
                    || carrier.axis() != *axis
                    || carrier.radius() != *cylinder_radius
                    || !cartesian_frame(carrier.x_axis(), carrier.y_axis(), carrier.axis())
                {
                    return false;
                }
                let [_, up, _, down] = wire.edges() else {
                    return false;
                };
                if up.edge() != down.edge() || up.is_forward() == down.is_forward() {
                    return false;
                }
                seam = Some(up.edge());
            }
            FaceSurface::Plane { normal, d } => {
                let [rim] = wire.edges() else { return false };
                let Ok(edge) = topo.edge(rim.edge()) else {
                    return false;
                };
                let EdgeCurve::Circle(circle) = edge.curve() else {
                    return false;
                };
                let Ok((start, _)) = edge.strict_domain() else {
                    return false;
                };
                let side = normal.dot(*axis);
                if (side != -1.0 && side != 1.0)
                    || !cartesian_frame(circle.u_axis(), circle.v_axis(), circle.normal())
                    || cartesian_axis(circle.normal()) != Some(axial_component)
                    || circle.radius() != *cylinder_radius
                    || (0..3).any(|component| {
                        component != axial_component
                            && circle.center().0[component] != origin.0[component]
                    })
                    || *d != normal.0[axial_component] * circle.center().0[axial_component]
                    || cartesian_axis(*normal) != Some(axial_component)
                {
                    return false;
                }
                let axial = (circle.center() - *origin).dot(*axis);
                if axial != if side < 0.0 { *z_min } else { *z_max } {
                    return false;
                }
                let Ok(vertex) = topo.vertex(edge.start()) else {
                    return false;
                };
                let point = vertex.point();
                if point != circle.evaluate(start)
                    || point.0[axial_component] != circle.center().0[axial_component]
                {
                    return false;
                }
                let offset = point - circle.center();
                let norm = offset.x().hypot(offset.y()).hypot(offset.z());
                let Some(rounding) = coordinate_rounding_radius(point, circle.center()) else {
                    return false;
                };
                let residual = (norm - cylinder_radius).abs();
                if !residual.is_finite() || residual > rounding + local_roundoff {
                    return false;
                }
                rim_uncertainty = rim_uncertainty.max(residual + rounding + local_roundoff);
                let slot = if side < 0.0 { &mut lower } else { &mut upper };
                if slot.replace((edge.start(), point)).is_some() {
                    return false;
                }
            }
            FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => return false,
        }
    }
    let (Some((lower_id, lower_point)), Some((upper_id, upper_point)), Some(seam)) =
        (lower, upper, seam)
    else {
        return false;
    };
    let Ok(seam) = topo.edge(seam) else {
        return false;
    };
    if !matches!(seam.curve(), EdgeCurve::Line)
        || seam.strict_domain().is_err()
        || !((seam.start() == lower_id && seam.end() == upper_id)
            || (seam.start() == upper_id && seam.end() == lower_id))
        || (0..3).any(|component| {
            component != axial_component && lower_point.0[component] != upper_point.0[component]
        })
    {
        return false;
    }
    // All remaining arithmetic is on local offsets and observed residuals.
    // Inflate the complete sphere/Line hull and shrink the enclosing cylinder
    // by their rounding uncertainty before reusing the unchanged strict test.
    let offset = *center - *origin;
    let local_sphere = AnalyticClassifier::Sphere {
        center: Point3::new(offset.x(), offset.y(), offset.z()),
        radius: radius + sphere_excess,
    };
    let local_cylinder = AnalyticClassifier::Cylinder {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: *axis,
        radius: cylinder_radius - rim_uncertainty,
        z_min: z_min + rim_uncertainty,
        z_max: z_max - rim_uncertainty,
    };
    certified_sphere_in_cylinder(&local_sphere, &local_cylinder, tol)
}

/// An enclosure candidate is only a reason to refuse an uncertain whole-
/// primitive pair before GFA; it never authorizes a copy or cavity. Local
/// support inequalities here deliberately omit world-scale qualification
/// uncertainty, which the actual certificates above must resolve. Require
/// positive local clearance so contact cases retain their existing pipeline.
fn sphere_cylinder_enclosure_candidate(
    sphere: &remus_algo::classifier::AnalyticClassifier,
    cylinder: &remus_algo::classifier::AnalyticClassifier,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    use remus_algo::classifier::AnalyticClassifier;
    let (
        AnalyticClassifier::Sphere { center, radius },
        AnalyticClassifier::Cylinder {
            origin,
            axis,
            radius: cylinder_radius,
            z_min,
            z_max,
        },
    ) = (sphere, cylinder)
    else {
        return false;
    };
    let norm = axis.x().hypot(axis.y()).hypot(axis.z());
    if !norm.is_finite() || (norm - 1.0).abs() > 128.0 * f64::EPSILON {
        return false;
    }
    let axis = *axis * norm.recip();
    let offset = *center - *origin;
    let axial = offset.dot(axis);
    let cross = offset.cross(axis);
    let radial = cross.x().hypot(cross.y()).hypot(cross.z());
    let scale = offset
        .x()
        .hypot(offset.y())
        .hypot(offset.z())
        .max(*radius)
        .max(*cylinder_radius)
        .max(z_min.abs())
        .max(z_max.abs())
        .max(1.0);
    let margin = tol.linear + 1024.0 * f64::EPSILON * scale;
    let extent = radial + radius;
    let low = axial - radius;
    let high = axial + radius;
    [
        *radius,
        *cylinder_radius,
        *z_min,
        *z_max,
        margin,
        extent,
        low,
        high,
    ]
    .iter()
    .all(|value| value.is_finite())
        && *radius > 0.0
        && *cylinder_radius > 0.0
        && z_min < z_max
        && extent < cylinder_radius - margin
        && low > z_min + margin
        && high < z_max - margin
}

/// A rotated container can exclude corners of a world-axis box around a
/// spline, even when it contains every pole. Test the actual control hulls
/// against the qualified polyhedron's half-spaces. Positive weights and
/// ordered knots put each curve and surface in its hull. Planar patches
/// are enclosed by their complete boundary, including any inner wires.
///
/// This second certificate is strict even for a non-strict query. Charge
/// the rounding of the three products, additions and subtraction against
/// the clearance, and keep undecided readings out of the shortcut.
fn certify_spline_inside_polyhedron(
    topo: &Topology,
    inner: SolidId,
    planes: &[(Vec3, f64)],
    linear: f64,
) -> Option<()> {
    let inside = |p: Point3| {
        let v = Vec3::new(p.x(), p.y(), p.z());
        planes.iter().all(|&(n, d)| {
            let magnitude =
                (n.x() * v.x()).abs() + (n.y() * v.y()).abs() + (n.z() * v.z()).abs() + d.abs();
            d - n.dot(v) > linear + 16.0 * f64::EPSILON * magnitude
        })
    };
    let mut has_spline_wall = false;
    for fid in remus_topology::explorer::solid_faces(topo, inner).ok()? {
        match topo.face(fid).ok()?.surface() {
            FaceSurface::Plane { .. } => {}
            FaceSurface::Nurbs(s) => {
                s.validate().ok()?;
                if !s.knots_u().is_sorted()
                    || !s.knots_v().is_sorted()
                    || !s.control_points().iter().flatten().copied().all(inside)
                {
                    return None;
                }
                has_spline_wall = true;
            }
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => return None,
        }
    }
    if !has_spline_wall {
        return None;
    }
    for eid in remus_topology::explorer::solid_edges(topo, inner).ok()? {
        let e = topo.edge(eid).ok()?;
        if !inside(topo.vertex(e.start()).ok()?.point())
            || !inside(topo.vertex(e.end()).ok()?.point())
        {
            return None;
        }
        match e.curve() {
            EdgeCurve::Line => {}
            EdgeCurve::NurbsCurve(c) => {
                c.validate().ok()?;
                if !c.knots().is_sorted() || !c.control_points().iter().copied().all(inside) {
                    return None;
                }
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::Hyperbola(_) => return None,
        }
        e.strict_domain().ok()?;
    }
    Some(())
}

/// A convex region contains the hull of any points it contains. These points
/// enclose complete face geometry, so acceptance proves containment. Analytic
/// sphere pairs and spheres inside finite cylinders use their support extents
/// to avoid an overly broad enclosing box. Unqualified containers and unknown
/// bounds return false.
#[allow(clippy::too_many_arguments, clippy::float_cmp)] // Full torus axes/major circles must match exactly.
fn certified_containment(
    topo: &Topology,
    inner: SolidId,
    outer: SolidId,
    inner_classifier: Option<&remus_algo::classifier::AnalyticClassifier>,
    outer_classifier: Option<&remus_algo::classifier::AnalyticClassifier>,
    tol: remus_math::tolerance::Tolerance,
    strict: bool,
) -> bool {
    use remus_algo::classifier::AnalyticClassifier;
    let Some(outer_classifier) = outer_classifier else {
        return false;
    };
    // Preserve the existing exact coaxial-torus family. Distance to the
    // same major circle defines both complete tubes, so radius inclusion is
    // a whole-region certificate despite the container being nonconvex.
    if let Some(AnalyticClassifier::Torus {
        center: inner_center,
        axis: inner_axis,
        major_radius: inner_major,
        minor_radius: inner_minor,
    }) = inner_classifier
        && let AnalyticClassifier::Torus {
            center: outer_center,
            axis: outer_axis,
            major_radius: outer_major,
            minor_radius: outer_minor,
        } = outer_classifier
        && full_torus_primitive(topo, inner)
        && full_torus_primitive(topo, outer)
        && inner_center == outer_center
        && inner_major == outer_major
    {
        let residual = unoriented_axis_residual(*inner_axis, *outer_axis);
        if residual > 128.0 * f64::EPSILON {
            return false;
        }
        // The minimal rotation between the major-circle planes displaces
        // every point by at most R times this unoriented-axis residual.
        let tube_extent = inner_minor + inner_major * residual;
        return if strict {
            tube_extent < outer_minor - tol.linear
        } else {
            tube_extent <= outer_minor + tol.linear
        };
    }
    if !qualified_convex_container(topo, outer, outer_classifier) {
        return false;
    }
    // The box of a narrow drill can poke through the sphere at both
    // poles even though the drill fits. The farthest point is on a rim:
    // maximise the radial distance in each end plane, then take the
    // farther end. Require actual clearance even for a non-strict query
    // so that a rim touching the sphere still goes to the splitter.
    if let Some(
        inner_classifier @ AnalyticClassifier::Cylinder {
            origin,
            axis,
            radius,
            z_min,
            z_max,
        },
    ) = inner_classifier
        && let AnalyticClassifier::Sphere {
            center,
            radius: ball,
        } = outer_classifier
        && qualified_convex_container(topo, inner, inner_classifier)
    {
        let offset = *center - *origin;
        let z = offset.dot(*axis);
        let height = (z - z_min).abs().max((z - z_max).abs());
        let radial = offset.cross(*axis).length() + radius;
        // Cover the coordinate projections and the rim-to-carrier
        // roundoff allowed by rotation_rim_on_carrier.
        let zero = Point3::new(0., 0., 0.);
        let scale = (*origin - zero).length()
            + (*center - zero).length()
            + z_min.abs()
            + z_max.abs()
            + radius
            + ball;
        let rounding = 1024.0 * f64::EPSILON * scale.max(1.);
        if height.hypot(radial) + rounding + tol.linear < *ball {
            return true;
        }
    }
    if let Some(inner_classifier @ AnalyticClassifier::Sphere { .. }) = inner_classifier
        && let AnalyticClassifier::Cylinder { .. } = outer_classifier
        && qualified_convex_container(topo, inner, inner_classifier)
    {
        return certified_sphere_in_cylinder(inner_classifier, outer_classifier, tol)
            || certified_cartesian_sphere_in_cylinder(
                topo,
                inner,
                outer,
                inner_classifier,
                outer_classifier,
                tol,
            );
    }
    if let Some(
        inner_classifier @ AnalyticClassifier::Sphere {
            center: inner_center,
            radius: inner_radius,
        },
    ) = inner_classifier
        && qualified_convex_container(topo, inner, inner_classifier)
        && let AnalyticClassifier::Sphere {
            center: outer_center,
            radius: outer_radius,
        } = outer_classifier
    {
        let extent = (*inner_center - *outer_center).length() + inner_radius;
        return if strict {
            extent < outer_radius - tol.linear
        } else {
            extent <= outer_radius + tol.linear
        };
    }
    if let Some(
        inner_classifier @ AnalyticClassifier::Cylinder {
            origin: inner_origin,
            axis: inner_axis,
            radius: inner_radius,
            z_min: inner_lo,
            z_max: inner_hi,
        },
    ) = inner_classifier
        && qualified_convex_container(topo, inner, inner_classifier)
        && let AnalyticClassifier::Cylinder {
            origin: outer_origin,
            axis: outer_axis,
            radius: outer_radius,
            z_min: outer_lo,
            z_max: outer_hi,
        } = outer_classifier
        && unoriented_axis_residual(*inner_axis, *outer_axis) <= 128.0 * f64::EPSILON
    {
        let offset = *inner_origin - *outer_origin;
        let axial_offset = offset.dot(*outer_axis);
        let axial_scale = inner_axis.dot(*outer_axis);
        let a = axial_offset + axial_scale * inner_lo;
        let b = axial_offset + axial_scale * inner_hi;
        let radial_offset = |z| {
            let center = offset + *inner_axis * z;
            (center - *outer_axis * center.dot(*outer_axis)).length()
        };
        // Every cross section projects inside a radius-r disk; the convex
        // center-line distance reaches its maximum at an endpoint. Its axial
        // projection also includes the radius times the actual sine of tilt.
        let radial_extent = radial_offset(*inner_lo).max(radial_offset(*inner_hi)) + inner_radius;
        let axial_radius = inner_radius * inner_axis.cross(*outer_axis).length();
        return if strict {
            radial_extent < outer_radius - tol.linear
                && a.min(b) - axial_radius > outer_lo + tol.linear
                && a.max(b) + axial_radius < outer_hi - tol.linear
        } else {
            radial_extent <= outer_radius + tol.linear
                && a.min(b) - axial_radius >= outer_lo - tol.linear
                && a.max(b) + axial_radius <= outer_hi + tol.linear
        };
    }
    // The outer solid's farthest vertex from the coordinate origin, for the
    // distance query's rounding allowance below.
    let outer_reach = remus_topology::explorer::solid_vertices(topo, outer)
        .ok()
        .and_then(|vertices| {
            vertices.iter().try_fold(0.0_f64, |reach, &vid| {
                let p = topo.vertex(vid).ok()?.point();
                Some(reach.max(p.x().hypot(p.y()).hypot(p.z())))
            })
        });
    containment_hull(topo, inner).is_some_and(|points| {
        points.iter().all(|&point| {
            point.x().is_finite()
                && point.y().is_finite()
                && point.z().is_finite()
                && match outer_classifier.classify(point, tol) {
                    Some(remus_algo::FaceClass::Inside) => true,
                    // An undecided reading is not a containment witness: the
                    // analytic models leave undecided both the tolerance band
                    // and their own rounding band, which far from the origin
                    // is wider than the tolerance (5.7e-5 at 1e9, 0.57 at
                    // 1e13). A non-strict certificate takes such a point only
                    // when an independent distance query puts it within the
                    // tolerance of the outer solid's boundary, less the
                    // query's own rounding (a tilted plane's `n·p − d` alone
                    // carries about `ε |p|`), taken as `16 ε` of the point's
                    // and the outer solid's magnitudes; when that allowance
                    // reaches the tolerance the point is refused. A projection
                    // that misses the nearest point only overstates the
                    // distance, which also refuses (#2056).
                    None => {
                        let magnitude = point.x().hypot(point.y()).hypot(point.z());
                        let allowance = outer_reach.map_or(f64::INFINITY, |reach| {
                            16.0 * f64::EPSILON * (magnitude + reach)
                        });
                        !strict
                            && allowance < tol.linear
                            && remus_check::distance::point_to_solid(topo, point, outer)
                                .is_ok_and(|hit| hit.distance <= tol.linear - allowance)
                    }
                    Some(_) => false,
                }
        }) || matches!(outer_classifier, AnalyticClassifier::ConvexPolyhedron { planes }
            if certify_spline_inside_polyhedron(topo, inner, planes, tol.linear).is_some())
    })
}

/// Compare complete analytic primitive regions, not sampled AABBs. The
/// nonconvex torus arm is identity-only: it never certifies containment of
/// another body in the torus tube.
#[allow(clippy::float_cmp)] // Identical carrier parameters require exact equality.
fn identical_analytic_regions(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    ca: Option<&remus_algo::classifier::AnalyticClassifier>,
    cb: Option<&remus_algo::classifier::AnalyticClassifier>,
) -> bool {
    use remus_algo::classifier::AnalyticClassifier;
    let (Some(ca), Some(cb)) = (ca, cb) else {
        return false;
    };
    match (ca, cb) {
        (
            AnalyticClassifier::Cone {
                origin: ao,
                axis: aa,
                z_min: al,
                z_max: ah,
                r_at_z_min: arl,
                r_at_z_max: arh,
            },
            AnalyticClassifier::Cone {
                origin: bo,
                axis: ba,
                z_min: bl,
                z_max: bh,
                r_at_z_min: brl,
                r_at_z_max: brh,
            },
        ) => {
            qualified_convex_container(topo, a, ca)
                && qualified_convex_container(topo, b, cb)
                && ao == bo
                && aa == ba
                && al == bl
                && ah == bh
                && arl == brl
                && arh == brh
        }
        (
            AnalyticClassifier::Torus {
                center: ac,
                axis: aa,
                major_radius: ar,
                minor_radius: at,
            },
            AnalyticClassifier::Torus {
                center: bc,
                axis: ba,
                major_radius: br,
                minor_radius: bt,
            },
        ) => {
            full_torus_primitive(topo, a)
                && full_torus_primitive(topo, b)
                && ac == bc
                && ar == br
                && at == bt
                && (*aa == *ba || *aa == -*ba)
        }
        (
            AnalyticClassifier::ConvexAnalytic {
                planes: ap,
                cylinders: ac,
                cones: at,
            },
            AnalyticClassifier::ConvexAnalytic {
                planes: bp,
                cylinders: bc,
                cones: bt,
            },
        ) => {
            qualified_convex_container(topo, a, ca)
                && qualified_convex_container(topo, b, cb)
                && ap == bp
                && ac == bc
                && at == bt
        }
        _ => false,
    }
}

/// This is a refusal prefilter, not a containment certificate. The former
/// shortcut and the GFA both accept wrong material for some whole-AABB
/// enclosed tools whose vertices happen to lie in a nonconvex torus tube.
/// No such sampled relationship may publish an exact result until qualified.
fn ambiguous_torus_enclosure(
    topo: &Topology,
    inner: SolidId,
    outer: SolidId,
    classifier: Option<&remus_algo::classifier::AnalyticClassifier>,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    let Some(classifier @ remus_algo::classifier::AnalyticClassifier::Torus { .. }) = classifier
    else {
        return false;
    };
    let (Ok(inner_box), Ok(outer_box)) = (
        crate::measure::solid_bounding_box(topo, inner),
        crate::measure::solid_bounding_box(topo, outer),
    ) else {
        return false;
    };
    let enclosed = bound_corners(inner_box).iter().all(|point| {
        point.x() >= outer_box.min.x() - tol.linear
            && point.x() <= outer_box.max.x() + tol.linear
            && point.y() >= outer_box.min.y() - tol.linear
            && point.y() <= outer_box.max.y() + tol.linear
            && point.z() >= outer_box.min.z() - tol.linear
            && point.z() <= outer_box.max.z() + tol.linear
    });
    enclosed
        && remus_topology::explorer::solid_vertices(topo, inner).is_ok_and(|vertices| {
            !vertices.is_empty()
                && vertices.iter().all(|&vid| {
                    topo.vertex(vid).is_ok_and(|vertex| {
                        classifier.classify(vertex.point(), tol)
                            != Some(remus_algo::FaceClass::Outside)
                    })
                })
        })
}

/// A history route cannot publish evolution for an empty intersection.
/// A compound skips just that operand pair.
pub(crate) fn check_history_operands(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
) -> Result<(), crate::OperationsError> {
    let tol = remus_math::tolerance::Tolerance::new();
    let ca = remus_algo::classifier::try_build_analytic_classifier_with_tolerance(topo, a, tol);
    let cb = remus_algo::classifier::try_build_analytic_classifier_with_tolerance(topo, b, tol);
    let relation = detect_trivial_relation(topo, a, b, ca.as_ref(), cb.as_ref(), tol);
    if !relation.identical
        && relation.uncertified_carrier_relation
        && !certified_solids_clear_gap(topo, a, b, tol.linear)
    {
        Err(exact_only_refusal(
            "the operands' carriers stand in a relation the engine does not certify",
        ))
    } else {
        #[cfg(not(target_arch = "wasm32"))]
        if op == BooleanOp::Intersect
            && empty_proof::generator::assess(topo, [a, b], [ca.as_ref(), cb.as_ref()], tol)
                == empty_proof::generator::Support::Empty
        {
            return Err(crate::OperationsError::EmptyResult {
                reason: empty_proof::empty_reason(op),
            });
        }
        #[cfg(target_arch = "wasm32")]
        let _ = op;
        Ok(())
    }
}

fn detect_trivial_relation(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    ca: Option<&remus_algo::classifier::AnalyticClassifier>,
    cb: Option<&remus_algo::classifier::AnalyticClassifier>,
    tol: remus_math::tolerance::Tolerance,
) -> TrivialRelation {
    use remus_algo::classifier::AnalyticClassifier;
    let a_in_b = certified_containment(topo, a, b, ca, cb, tol, false);
    let b_in_a = certified_containment(topo, b, a, cb, ca, tol, false);
    let uncertified_carrier_pair = match (ca, cb) {
        (
            Some(ca @ AnalyticClassifier::Sphere { .. }),
            Some(cb @ AnalyticClassifier::Cylinder { .. }),
        )
        | (
            Some(ca @ AnalyticClassifier::Cylinder { .. }),
            Some(cb @ AnalyticClassifier::Sphere { .. }),
        ) => {
            !a_in_b
                && !b_in_a
                && qualified_convex_container(topo, a, ca)
                && qualified_convex_container(topo, b, cb)
                && (sphere_cylinder_enclosure_candidate(ca, cb, tol)
                    || sphere_cylinder_enclosure_candidate(cb, ca, tol))
        }
        (
            Some(
                ca @ remus_algo::classifier::AnalyticClassifier::Cylinder {
                    origin: ao,
                    axis: aa,
                    radius: ar,
                    ..
                },
            ),
            Some(
                cb @ remus_algo::classifier::AnalyticClassifier::Cylinder {
                    origin: bo,
                    axis: ba,
                    radius: br,
                    ..
                },
            ),
        ) => {
            let offset = *bo - *ao;
            let perpendicular = offset - *aa * offset.dot(*aa);
            aa.dot(*ba) > 1.0 - tol.angular
                && perpendicular.length() < tol.linear
                && (ar - br).abs() < tol.linear
                && (!canonical_primitive_merge_operand(topo, a, ca)
                    || !canonical_primitive_merge_operand(topo, b, cb)
                    || !certified_rebuild_alignment(ca, cb, tol))
        }
        (
            Some(
                ca @ remus_algo::classifier::AnalyticClassifier::Cone {
                    origin: ao,
                    axis: aa,
                    ..
                },
            ),
            Some(
                cb @ remus_algo::classifier::AnalyticClassifier::Cone {
                    origin: bo,
                    axis: ba,
                    ..
                },
            ),
        ) => {
            let same_half_angle = match (cone_rebuild_slope(ca, tol), cone_rebuild_slope(cb, tol)) {
                (Some(sa), Some(sb)) => (sa - sb).abs() < tol.linear,
                _ => false,
            };
            (*ao - *bo).length() < tol.linear
                && aa.dot(*ba) > 1.0 - tol.angular
                && same_half_angle
                && 1.0 - aa.z().abs() <= tol.angular
                && (!canonical_primitive_merge_operand(topo, a, ca)
                    || !canonical_primitive_merge_operand(topo, b, cb)
                    || !certified_rebuild_alignment(ca, cb, tol))
        }
        (
            Some(ca @ remus_algo::classifier::AnalyticClassifier::Sphere { center: ac, .. }),
            Some(cb @ remus_algo::classifier::AnalyticClassifier::Sphere { center: bc, .. }),
        ) => {
            (*ac - *bc).length() < tol.linear
                && (!qualified_convex_container(topo, a, ca)
                    || !qualified_convex_container(topo, b, cb))
        }
        (
            Some(remus_algo::classifier::AnalyticClassifier::Torus {
                center: ac,
                axis: aa,
                major_radius: ar,
                ..
            }),
            Some(remus_algo::classifier::AnalyticClassifier::Torus {
                center: bc,
                axis: ba,
                major_radius: br,
                ..
            }),
        ) => {
            (*ac - *bc).length() < tol.linear
                && aa.dot(*ba).abs() > 1.0 - tol.angular
                && (ar - br).abs() < tol.linear
                && (!full_torus_primitive(topo, a)
                    || !full_torus_primitive(topo, b)
                    || (!a_in_b && !b_in_a))
        }
        _ => false,
    };
    TrivialRelation {
        identical: a == b || (a_in_b && b_in_a) || identical_analytic_regions(topo, a, b, ca, cb),
        a_in_b,
        b_in_a,
        uncertified_carrier_relation: uncertified_carrier_pair
            || holds_unreached_cone_apex(topo, a)
            || holds_unreached_cone_apex(topo, b)
            || (!a_in_b
                && !b_in_a
                && (ambiguous_torus_enclosure(topo, a, b, cb, tol)
                    || ambiguous_torus_enclosure(topo, b, a, ca, tol))),
    }
}

fn solid_strictly_inside(
    topo: &Topology,
    inner: SolidId,
    outer: SolidId,
    classifier: &remus_algo::classifier::AnalyticClassifier,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    let inner_classifier =
        remus_algo::classifier::try_build_analytic_classifier_with_tolerance(topo, inner, tol);
    certified_containment(
        topo,
        inner,
        outer,
        inner_classifier.as_ref(),
        Some(classifier),
        tol,
        true,
    )
}

/// Build `Cut(blank, tool)` for a tool strictly contained in the blank: the
/// result is the blank with a tool-shaped internal cavity. Deep-copies the
/// blank and the tool, reverses every copied tool face in place so the cavity
/// boundary faces into the void, and attaches the reversed tool shell to the
/// copied blank as an inner shell. Bypasses GFA, whose no-intersection assembly
/// drops fully-contained cone/torus tools.
fn build_contained_cut_hollow(
    topo: &mut Topology,
    blank: SolidId,
    tool: SolidId,
) -> Result<SolidId, crate::OperationsError> {
    let result = crate::copy::copy_solid(topo, blank)?;

    // Deep-copy the tool as a whole solid so the cavity shell shares edges and
    // vertices between adjacent faces (a per-face copy would duplicate shared
    // boundary edges and leave the cavity non-manifold — wrong Euler, though
    // per-face volume is unaffected). Reverse each copied face in place and
    // reuse the copied outer shell directly as the cavity inner shell, so no
    // duplicate faces or extra result solid are created.
    let tool_copy = crate::copy::copy_solid(topo, tool)?;
    let cavity_shell = topo.solid(tool_copy)?.outer_shell();
    let cavity_faces = topo.shell(cavity_shell)?.faces().to_vec();
    for fid in cavity_faces {
        let face = topo.face_mut(fid)?;
        let flipped = !face.is_reversed();
        face.set_reversed(flipped);
    }
    // A tool can hold several disjoint lumps in its one outer shell (a fuse
    // of pieces that do not touch). Each lump is a cavity of its own, so each
    // becomes its own inner shell: one shell holding two cavities is a
    // disconnected shell, and writes a single void where the body has two.
    // Only lumps that close on their own are split off. Faces that share no
    // edge record (a tool that was never sewn) are still one surface, and
    // stay in the one shell.
    let lumps = assembly::face_components(topo, tool_copy);
    if lumps.len() > 1 {
        let shells = lumps
            .into_iter()
            .map(remus_topology::shell::Shell::new)
            .collect::<Result<Vec<_>, _>>()?;
        let mut closed = true;
        for shell in &shells {
            closed &= shell_is_closed_manifold(topo, shell)?;
        }
        if closed {
            for shell in shells {
                let shell = topo.add_shell(shell);
                topo.solid_mut(result)?.add_inner_shell(shell);
            }
            return Ok(result);
        }
    }
    topo.solid_mut(result)?.add_inner_shell(cavity_shell);
    Ok(result)
}

/// Mesh boolean fallback for high face-count solids.
///
/// Tessellates both solids, runs mesh co-refinement, assembles the result,
/// and applies the same post-processing as the other boolean paths.
/// Returns `Err` on any failure so the caller can fall through to the
/// chord-based path.
fn mesh_boolean_fallback(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    deflection: f64,
    tol: remus_math::tolerance::Tolerance,
    opts: &BooleanOptions,
) -> Result<SolidId, crate::OperationsError> {
    // Mesh density here is a boolean-robustness concern, independent of the
    // rendering tolerance: use the linear-only criterion (angular_tol 0.0) so
    // the face count is unaffected by the display deflection cap, AND keep the
    // circle curvature floor so co-refinement gets the denser circular sampling
    // it needs (display tessellation drops that floor for triangle count).
    // A cylinder wall breaking through a plane of the other operand along its
    // axis by less than the deflection gets a ruling of samples where it
    // reaches furthest past that plane's face, so a shallow breakthrough
    // reads the same wherever the wall's seam lies (#2375).
    let mesh_a = fallback_rulings::tessellate_operand(topo, a, b, deflection, tol)?;
    let mesh_b = fallback_rulings::tessellate_operand(topo, b, a, deflection, tol)?;
    log::debug!(
        "mesh fallback {op:?}: tessellated operands to {} + {} triangles at deflection {deflection}",
        mesh_a.indices.len() / 3,
        mesh_b.indices.len() / 3,
    );

    let mb_result = crate::mesh_boolean::mesh_boolean(&mesh_a, &mesh_b, op, tol.linear)?;
    if mb_result.boundary_edge_count > 0 || mb_result.non_manifold_edge_count > 0 {
        log::error!(
            "boolean {op:?}: rejecting mesh fallback output with {} boundary edge(s) \
             and {} non-manifold edge(s) after position welding",
            mb_result.boundary_edge_count,
            mb_result.non_manifold_edge_count,
        );
        return Err(crate::OperationsError::NonManifoldResult);
    }
    let face_specs = mesh_result_to_face_specs(&mb_result);
    if face_specs.is_empty() {
        return Err(crate::OperationsError::EmptyResult {
            reason: "mesh boolean produced no output faces".into(),
        });
    }
    log::debug!(
        "mesh fallback {op:?}: {} face specs -> assemble_solid_mixed",
        face_specs.len()
    );
    let result = assemble_solid_mixed(topo, &face_specs, tol)?;
    let _ = crate::heal::remove_degenerate_edges(topo, result, tol.linear)?;
    if opts.unify_faces {
        let _ = crate::heal::unify_faces(topo, result)?;
    }
    // Cross-face symmetrization: tessellation diagonals that one face
    // dropped while its neighbour kept (#696) leave structurally
    // orphan collinear interior wire vertices. Collapse those so both
    // sides reference the same EdgeId for the shared 3D segment,
    // eliminating the residual non-manifold edges that `unify_faces`
    // can't symmetrize from per-face surface matching alone.
    let collapsed =
        remus_heal::upgrade::collapse_collinear_vertices::collapse_collinear_wire_vertices(
            topo, result, tol,
        )?;
    if collapsed > 0 {
        log::info!(
            "boolean {op:?}: collapsed {collapsed} collinear interior wire vertex/vertices post-mesh-assembly",
        );
    }
    // Mesh-fallback can glue two physically-separate holes into a
    // single figure-8 inner wire via diagonal "bridge" edges across
    // gap material (#696 cumulative pattern: a slab top with multiple
    // pocket cuts ends up with one self-intersecting inner wire that
    // visits each pocket region). Split such wires at every pinch
    // vertex so each physical hole is its own simple inner wire —
    // the resulting topology is well-formed for downstream
    // tessellation, validation, and STEP export, even when the
    // bridge edges themselves remain as boundary edges (those are a
    // separate cleanup).
    let wires_split =
        remus_heal::upgrade::split_self_intersecting_wires::split_self_intersecting_inner_wires(
            topo, result,
        )?;
    if wires_split > 0 {
        log::info!(
            "boolean {op:?}: split {wires_split} self-intersecting inner wire(s) post-mesh-assembly",
        );
    }
    if opts.heal_after_boolean {
        let _ = crate::heal::heal_solid(topo, result, tol.linear)?;
    }
    validate_boolean_result_with_tolerance(topo, result, tol)?;
    if !is_closed_manifold(topo, result)? {
        return Err(crate::OperationsError::NonManifoldResult);
    }
    log::info!(
        "boolean {op:?}: mesh boolean path → solid {} ({} faces, surface types lost)",
        result.index(),
        face_specs.len()
    );
    Ok(result)
}

/// Convert a mesh boolean result into `FaceSpec` entries for solid assembly.
fn mesh_result_to_face_specs(result: &crate::mesh_boolean::MeshBooleanResult) -> Vec<FaceSpec> {
    let mut specs = Vec::new();
    for tri in result.mesh.indices.chunks_exact(3) {
        let v0 = result.mesh.positions[tri[0] as usize];
        let v1 = result.mesh.positions[tri[1] as usize];
        let v2 = result.mesh.positions[tri[2] as usize];

        let edge1 = v1 - v0;
        let edge2 = v2 - v0;
        let Ok(normal) = edge1.cross(edge2).normalize() else {
            continue;
        };
        let d = crate::dot_normal_point(normal, v0);
        specs.push(FaceSpec::Planar {
            vertices: vec![v0, v1, v2],
            normal,
            d,
            inner_wires: vec![],
        });
    }
    specs
}

/// Prove a disconnected analytic Intersect result against both operands.
///
/// Structural manifold checks cannot establish set semantics. This verifier
/// therefore checks the complete tessellated result boundary against both
/// operands and independently reconstructs the intersection volume through
/// both set-difference identities (`A - (A − B)` and `B - (B − A)`). Any
/// classification/boolean/measurement uncertainty rejects the optimization
/// and leaves the normal mesh fallback in charge.
fn intersect_multi_region_semantically_safe(
    topo: &Topology,
    result: SolidId,
    a: SolidId,
    b: SolidId,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    let Some(samples) = intersection_boundary_samples(topo, result) else {
        return false;
    };
    let classify_tol = tol.linear * 100.0;
    let faces_of = |solid| {
        let faces = remus_topology::explorer::solid_faces(topo, solid).ok()?;
        Some((crate::tessellate::BodyShells::of_solid(solid), faces))
    };
    let (Some(of_a), Some(of_b)) = (faces_of(a), faces_of(b)) else {
        return false;
    };
    let mut distance_checks = 0_usize;
    let mut classifiers = [
        crate::classify::RobustClassifier::new(topo, a, 0.05, classify_tol),
        crate::classify::RobustClassifier::new(topo, b, 0.05, classify_tol),
    ];
    for &point in &samples {
        for (operand, classifier) in [a, b].into_iter().zip(&mut classifiers) {
            let classification = classifier.classify(point);
            if matches!(
                classification,
                Ok(crate::classify::PointClassification::Inside
                    | crate::classify::PointClassification::OnBoundary)
            ) {
                continue;
            }
            let (body, operand_faces) = if operand == a { &of_a } else { &of_b };
            let on_trimmed_boundary = matches!(
                classification,
                Ok(crate::classify::PointClassification::Outside)
            ) && operand_faces.iter().any(|&fid| {
                distance_checks += 1;
                if distance_checks > 200_000 {
                    return false;
                }
                let in_face_box = remus_check::util::face_aabb(topo, fid)
                    .is_ok_and(|bbox| bbox.expanded(classify_tol).contains_point(point));
                in_face_box
                    && crate::distance::point_to_face_distance(topo, Some(body), point, fid, tol)
                        .ok()
                        .flatten()
                        .is_some_and(|(distance, _)| distance <= classify_tol)
            });
            if !on_trimmed_boundary {
                log::debug!(
                    "multi-region Intersect boundary verification failed at {point:?} against {}: {classification:?} distance_checks={distance_checks}",
                    operand.index()
                );
                return false;
            }
        }
    }

    let volume_audit = (|| -> Result<IntersectionVolumeAudit, crate::OperationsError> {
        let result_volume = intersection_audit_mesh_volumes(topo, result)?;
        let a_volume = intersection_audit_mesh_volumes(topo, a)?;
        let b_volume = intersection_audit_mesh_volumes(topo, b)?;
        let mut audit = topo.clone();
        let difference_volume = |audit: &mut Topology, blank, tool| {
            match boolean(audit, BooleanOp::Cut, blank, tool) {
                Ok(difference) => intersection_audit_mesh_volumes(audit, difference),
                // A contained or identical blank's canonical Cut outcome is
                // the empty set. Its exact zero volume is part of the set
                // identity, not an inability to audit a valid intersection.
                Err(crate::OperationsError::EmptyResult { .. }) => Ok((0.0, 0.0)),
                Err(error) => Err(error),
            }
        };
        let a_cut_volume = difference_volume(&mut audit, a, b)?;
        let b_cut_volume = difference_volume(&mut audit, b, a)?;
        Ok((
            result_volume,
            (a_volume.0 - a_cut_volume.0, a_volume.1 - a_cut_volume.1),
            (b_volume.0 - b_cut_volume.0, b_volume.1 - b_cut_volume.1),
        ))
    })();
    let Ok((result_volume, from_a, from_b)) = volume_audit else {
        log::debug!(
            "multi-region Intersect volume verification could not be computed: {volume_audit:?}"
        );
        return false;
    };
    let result_convergence = (result_volume.0 - result_volume.1).abs();
    let from_a_convergence = (from_a.0 - from_a.1).abs();
    let from_b_convergence = (from_b.0 - from_b.1).abs();
    let allowed_from_a = result_convergence + from_a_convergence + 1e-6;
    let allowed_from_b = result_convergence + from_b_convergence + 1e-6;
    log::debug!(
        "multi-region Intersect volume verification: result={} from_a={} from_b={} tolerances=({allowed_from_a}, {allowed_from_b})",
        result_volume.1,
        from_a.1,
        from_b.1
    );
    (result_volume.1 - from_a.1).abs() <= allowed_from_a
        && (result_volume.1 - from_b.1).abs() <= allowed_from_b
}

fn intersection_boundary_samples(topo: &Topology, result: SolidId) -> Option<Vec<Point3>> {
    const MAX_BOUNDARY_SAMPLES: usize = 100_000;

    // Use the owning-solid tessellator so curved faces retain their trimming
    // wires. Standalone analytic tessellation can cover the entire carrier
    // (for example the full tube of a partial toroidal blend).
    let Ok(mesh) = crate::tessellate::tessellate_solid_for_analysis(topo, result, 0.05, 0.1) else {
        return None;
    };
    let mut samples = Vec::new();
    let mut visited = vec![false; mesh.positions.len()];
    for &index in &mesh.indices {
        let index = index as usize;
        let (Some(&point), Some(seen)) = (mesh.positions.get(index), visited.get_mut(index)) else {
            return None;
        };
        if *seen {
            continue;
        }
        *seen = true;
        samples.push(point);
        if samples.len() > MAX_BOUNDARY_SAMPLES {
            return None;
        }
    }
    Some(samples)
}

type CoarseFineVolume = (f64, f64);
type IntersectionVolumeAudit = (CoarseFineVolume, CoarseFineVolume, CoarseFineVolume);

/// Measure a solid twice with the same watertight-mesh algorithm used for
/// every term in the intersection identity. The coarse/fine delta supplies an
/// observed discretization bound instead of mixing analytic and mesh volumes.
fn intersection_audit_mesh_volumes(
    topo: &Topology,
    solid: SolidId,
) -> Result<CoarseFineVolume, crate::OperationsError> {
    const MAX_TRIANGLES: usize = 500_000;

    let measure = |deflection| -> Result<f64, crate::OperationsError> {
        let mesh = crate::tessellate::tessellate_solid_for_analysis(
            topo,
            solid,
            deflection,
            remus_math::chord::DEFAULT_ANGULAR_TOL,
        )?;
        if mesh.indices.is_empty()
            || mesh.indices.len() % 3 != 0
            || mesh.indices.len() / 3 > MAX_TRIANGLES
            || !crate::tessellate::is_watertight(&mesh)
        {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!(
                    "intersection volume audit requires a bounded watertight mesh: solid {} deflection {deflection} triangles {} quality {:?}",
                    solid.index(),
                    mesh.indices.len() / 3,
                    crate::tessellate::welded_mesh_quality(&mesh)
                ),
            });
        }
        let origin =
            *mesh
                .positions
                .first()
                .ok_or_else(|| crate::OperationsError::InvalidInput {
                    reason: "intersection volume audit produced no vertices".into(),
                })?;
        let mut signed_six_volume = 0.0;
        for triangle in mesh.indices.chunks_exact(3) {
            let a = *mesh.positions.get(triangle[0] as usize).ok_or_else(|| {
                crate::OperationsError::InvalidInput {
                    reason: "intersection volume audit produced an invalid mesh index".into(),
                }
            })? - origin;
            let b = *mesh.positions.get(triangle[1] as usize).ok_or_else(|| {
                crate::OperationsError::InvalidInput {
                    reason: "intersection volume audit produced an invalid mesh index".into(),
                }
            })? - origin;
            let c = *mesh.positions.get(triangle[2] as usize).ok_or_else(|| {
                crate::OperationsError::InvalidInput {
                    reason: "intersection volume audit produced an invalid mesh index".into(),
                }
            })? - origin;
            signed_six_volume += a.dot(b.cross(c));
        }
        let volume = (signed_six_volume / 6.0_f64).abs();
        if volume.is_finite() {
            Ok(volume)
        } else {
            Err(crate::OperationsError::InvalidInput {
                reason: "intersection volume audit produced a non-finite volume".into(),
            })
        }
    };

    Ok((measure(0.01)?, measure(0.005)?))
}

/// Check that every component's AABB centre classifies as outside the
/// supplied tool classifier, or re-probe from certified retained material
/// when the centre is in a concavity or an inner cavity shell. Used to reject
/// multi-region GFA Cut results that erroneously include the tool interior.
fn all_component_centers_outside(
    topo: &Topology,
    result: SolidId,
    components: &[Vec<FaceId>],
    classifier: &remus_algo::classifier::AnalyticClassifier,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    use remus_algo::FaceClass;
    let Ok(solid) = topo.solid(result) else {
        return false;
    };
    let has_cavities = !solid.inner_shells().is_empty();
    // Only needed when a component centre lies inside the tool. Prepare once
    // across all such components and include every inner shell, so enclosure
    // by an outer surface is never mistaken for retained cavity material.
    let mut material_classifier = None;
    for comp in components {
        let mut min = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut max = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for &fid in comp {
            let Ok(face) = topo.face(fid) else { continue };
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let Ok(wire) = topo.wire(wid) else { continue };
                for oe in wire.edges() {
                    let Ok(edge) = topo.edge(oe.edge()) else {
                        continue;
                    };
                    for vid in [edge.start(), edge.end()] {
                        if let Ok(v) = topo.vertex(vid) {
                            let p = v.point();
                            min = Point3::new(
                                min.x().min(p.x()),
                                min.y().min(p.y()),
                                min.z().min(p.z()),
                            );
                            max = Point3::new(
                                max.x().max(p.x()),
                                max.y().max(p.y()),
                                max.z().max(p.z()),
                            );
                        }
                    }
                }
            }
        }
        let centre = Point3::new(
            (min.x() + max.x()) * 0.5,
            (min.y() + max.y()) * 0.5,
            (min.z() + max.z()) * 0.5,
        );
        if matches!(classifier.classify(centre, tol), Some(FaceClass::Inside)) {
            // The box centre speaks for the component only when the result
            // retains material there. A crescent lobe's centre can sit in
            // removed material (B53: the finding-17 coplanar-cap cut leaves a lobe
            // hugging the box corner whose box centre lies inside the cone),
            // as can a hollow piece's centre, so choose an enclosed material
            // probe after subtracting inner shells. Unresolved probes refuse.
            if has_cavities && material_classifier.is_none() {
                let Ok(prepared) = remus_check::classify::PreparedSolid::prepare(topo, result)
                else {
                    return false;
                };
                material_classifier = Some(prepared);
            }
            match component_material_probe(
                topo,
                comp,
                centre,
                (min, max),
                material_classifier.as_ref(),
                tol,
            ) {
                Some(probe)
                    if matches!(classifier.classify(probe, tol), Some(FaceClass::Outside)) => {}
                _ => return false,
            }
        }
    }
    true
}

/// A point strictly inside retained material of the closed component `faces`.
/// The centre is returned when it is material; otherwise bounded candidates
/// are tried. `material_classifier` subtracts the result's inner cavity shells.
/// `None` when no material probe can be certified.
///
/// Candidates step inward from the centroids of the component's largest
/// triangles by 1 % and 0.3 % of its box diagonal (both normal senses, so the
/// stored winding is not trusted); ray parity against the component's own
/// tessellation, at a chord error of 0.1 % of the diagonal, certifies each one
/// — every step clears that chord error at least threefold.
/// With cavity shells and exclusively planar component carriers, failed coarse
/// probes are followed by at most 32 halvings toward the boundary. Planar
/// carriers have no surface chord error; the complete result classifier must
/// still certify strict material membership. Offsets stop at four times the
/// operation's linear/relative tolerance or coordinate roundoff floor, so
/// unresolved/sub-tolerance walls remain refusals. Curved admission is unchanged.
fn component_material_probe(
    topo: &Topology,
    faces: &[FaceId],
    centre: Point3,
    (min, max): (Point3, Point3),
    material_classifier: Option<&remus_check::classify::PreparedSolid<'_>>,
    tol: remus_math::tolerance::Tolerance,
) -> Option<Point3> {
    const MAX_SEED_TRIANGLES: usize = 16;
    const MAX_PLANAR_REFINEMENTS: usize = 32;
    let diag = (max - min).length();
    if !diag.is_finite() || diag <= 0.0 {
        return None;
    }
    let triangles = component_triangles(topo, faces, diag / 1000.0)?;
    let material_enclosed = |points: &[Point3]| -> Option<Vec<bool>> {
        let enclosed = triangles_enclose_points(&triangles, points)?;
        let Some(prepared) = material_classifier else {
            return Some(enclosed);
        };
        let classifications = prepared
            .classify_points(
                points,
                &remus_check::classify::ClassifyOptions {
                    tolerance: tol.linear,
                    ..Default::default()
                },
            )
            .ok()?;
        Some(
            enclosed
                .into_iter()
                .zip(classifications)
                .map(|(enclosed, classification)| {
                    enclosed && classification == remus_check::classify::PointClassification::Inside
                })
                .collect(),
        )
    };
    if material_enclosed(&[centre])?.first() == Some(&true) {
        return Some(centre);
    }
    let mut seeds: Vec<(f64, Point3, Vec3)> = triangles
        .iter()
        .filter_map(|&[a, b, c]| {
            let n = (b - a).cross(c - a);
            let centroid = Point3::new(
                (a.x() + b.x() + c.x()) / 3.0,
                (a.y() + b.y() + c.y()) / 3.0,
                (a.z() + b.z() + c.z()) / 3.0,
            );
            n.normalize().ok().map(|unit| (n.length(), centroid, unit))
        })
        .collect();
    seeds.compact_sort_by(|x, y| y.0.total_cmp(&x.0));
    let mut candidates = Vec::new();
    for &(_, centroid, unit) in seeds.iter().take(MAX_SEED_TRIANGLES) {
        for fraction in [1e-2, 3e-3] {
            for sense in [1.0, -1.0] {
                candidates.push(centroid + unit * (sense * fraction * diag));
            }
        }
    }
    let enclosed = material_enclosed(&candidates)?;
    if let Some(probe) = candidates
        .iter()
        .zip(enclosed)
        .find_map(|(&p, inside)| inside.then_some(p))
    {
        return Some(probe);
    }
    // Sub-chord offsets cannot be certified from curved triangle centroids.
    // The additional narrow search applies only when every component carrier
    // is exactly planar AND the complete result classifier subtracts cavities.
    material_classifier?;
    for &fid in faces {
        match topo.face(fid).ok()?.surface() {
            FaceSurface::Plane { .. } => {}
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => return None,
        }
    }
    let coordinate_scale = [min.x(), min.y(), min.z(), max.x(), max.y(), max.z()]
        .into_iter()
        .map(f64::abs)
        .fold(diag, f64::max);
    let floor = 4.0
        * tol
            .linear
            .max(tol.relative * diag)
            .max(64.0 * f64::EPSILON * coordinate_scale);
    if !floor.is_finite() || floor <= 0.0 {
        return None;
    }
    let mut offset = 3e-3 * diag;
    for _ in 0..MAX_PLANAR_REFINEMENTS {
        if offset <= floor {
            break;
        }
        offset = (offset * 0.5).max(floor);
        candidates.clear();
        for &(_, centroid, unit) in seeds.iter().take(MAX_SEED_TRIANGLES) {
            for sense in [1.0, -1.0] {
                candidates.push(centroid + unit * (sense * offset));
            }
        }
        let enclosed = material_enclosed(&candidates)?;
        if let Some(probe) = candidates
            .iter()
            .zip(enclosed)
            .find_map(|(&p, inside)| inside.then_some(p))
        {
            return Some(probe);
        }
    }
    None
}

/// [`any_vertex_of`] skipping positions within tolerance of `exclude`.
fn any_vertex_of_except(topo: &Topology, faces: &[FaceId], exclude: &[Point3]) -> Option<Point3> {
    let band = COMPONENT_OVERLAP_MARGIN_MM * 100.0;
    for &fid in faces {
        let Ok(face) = topo.face(fid) else { continue };
        let Ok(wire) = topo.wire(face.outer_wire()) else {
            continue;
        };
        for oe in wire.edges() {
            let Ok(edge) = topo.edge(oe.edge()) else {
                continue;
            };
            for vid in [edge.start(), edge.end()] {
                if let Ok(v) = topo.vertex(vid) {
                    let p = v.point();
                    if exclude.iter().all(|q| (p - *q).length() > band) {
                        return Some(p);
                    }
                }
            }
        }
    }
    None
}

fn components_are_disjoint_pieces(topo: &Topology, components: &[Vec<FaceId>]) -> bool {
    components_are_disjoint_pieces_around(topo, components, &[])
}

/// The faces of each cavity (inner) shell of `solid`, one list per shell.
fn void_face_sets(topo: &Topology, solid: SolidId) -> Vec<Vec<FaceId>> {
    let Ok(data) = topo.solid(solid) else {
        return Vec::new();
    };
    data.inner_shells()
        .iter()
        .filter_map(|&shell| topo.shell(shell).ok().map(|sh| sh.faces().to_vec()))
        .collect()
}

/// [`components_are_disjoint_pieces`] for the outer shell's components of a
/// solid whose cavity shells are `voids`.
///
/// A component nested inside another's outer surface is then a separate lump
/// only when it stands in air ([`stands_in_air`]): proven apart from every
/// other component and cavity near it, and enclosed by an even number of
/// them. Without cavities the answer is the plain one, bit for bit.
fn components_are_disjoint_pieces_around(
    topo: &Topology,
    components: &[Vec<FaceId>],
    voids: &[Vec<FaceId>],
) -> bool {
    let Some(aabbs): Option<Vec<(Point3, Point3)>> = components
        .iter()
        .map(|component| {
            crate::measure::conservative_face_set_bounding_box(topo, component)
                .ok()
                .map(|aabb| (aabb.min, aabb.max))
        })
        .collect()
    else {
        return false;
    };

    // AABB separation proves disjointness. Overlap requires a narrow-phase
    // surface test: neither containment nor topological validation rules out
    // partially intersecting closed components.
    //
    // Nesting is the hazard worth rejecting (a blob sitting inside another
    // piece's cavity is not a disjoint union); side-by-side pieces are exactly
    // what multi-region acceptance is for.
    //
    // Assume nothing about the components handed in. The acceptance gate calls
    // this on a GFA result that has cleared only `euler_balanced` — which is
    // genus-tolerant, and whose `closed_manifold` companion is a LATER conjunct
    // in the same `&&` chain, not a precondition. The input-splitting paths
    // call it on components of a raw operand no gate has examined at all. So
    // "every piece is a closed manifold, hence disjoint-or-nested" is not
    // available here; the ray-parity confirmation below earns the answer
    // instead of inferring it.
    //
    let eps = COMPONENT_OVERLAP_MARGIN_MM;
    let contains = |(o_min, o_max): (Point3, Point3), (i_min, i_max): (Point3, Point3)| {
        o_min.x() - eps <= i_min.x()
            && o_min.y() - eps <= i_min.y()
            && o_min.z() - eps <= i_min.z()
            && o_max.x() + eps >= i_max.x()
            && o_max.y() + eps >= i_max.y()
            && o_max.z() + eps >= i_max.z()
    };
    let mut cached_meshes: Vec<Option<Vec<[Point3; 3]>>> =
        (0..components.len()).map(|_| None).collect();
    let mut narrow_phase_pairs = 0usize;
    let mut triangle_tests = 0usize;
    // AABB containment is only the PRE-FILTER. It is necessary for nesting but
    // far from sufficient: a ring's box contains the box of a separate piece
    // sitting in its HOLE, and a lattice is full of rings. So a suspect pair
    // gets a real ray-parity test against the enclosing candidate's own surface,
    // and only genuine enclosure rejects. If the probe cannot be evaluated the
    // pair falls back to the conservative answer.
    for i in 0..aabbs.len() {
        for j in (i + 1)..aabbs.len() {
            let (a_min, a_max) = aabbs[i];
            let (b_min, b_max) = aabbs[j];
            let overlaps = a_min.x() <= b_max.x() + eps
                && a_max.x() + eps >= b_min.x()
                && a_min.y() <= b_max.y() + eps
                && a_max.y() + eps >= b_min.y()
                && a_min.z() <= b_max.z() + eps
                && a_max.z() + eps >= b_min.z();
            if !overlaps {
                continue;
            }

            // AABB contact with no positive interior overlap is a boundary
            // touch, not overlapping material. Keeping separately closed
            // shells is exact for that multi-region result and avoids asking
            // the triangle test to distinguish tangency from penetration.
            let positive_volume_overlap = a_min.x().max(b_min.x()) + eps < a_max.x().min(b_max.x())
                && a_min.y().max(b_min.y()) + eps < a_max.y().min(b_max.y())
                && a_min.z().max(b_min.z()) + eps < a_max.z().min(b_max.z());
            if !positive_volume_overlap {
                continue;
            }

            narrow_phase_pairs += 1;
            if narrow_phase_pairs > MAX_COMPONENT_NARROW_PHASE_PAIRS {
                return false;
            }

            if crate::validate::polar_hull_overlap(topo, &components[i], &components[j])
                .is_some_and(|overlap| overlap <= eps)
            {
                continue;
            }

            for component_index in [i, j] {
                if cached_meshes[component_index].is_some() {
                    continue;
                }
                let (min, max) = aabbs[component_index];
                let diagonal = ((max.x() - min.x()).powi(2)
                    + (max.y() - min.y()).powi(2)
                    + (max.z() - min.z()).powi(2))
                .sqrt();
                let deflection = (diagonal / 200.0).max(1e-4);
                // Trim-honouring component mesh: the standalone per-face
                // mesher skins a trimmed cone wall's whole parametric
                // rectangle, which reached into a neighbouring piece that the
                // real wall never touches (B53).
                let Some(triangles) =
                    component_triangles(topo, &components[component_index], deflection)
                else {
                    return false;
                };
                cached_meshes[component_index] = Some(triangles);
            }

            // Vertices the two pieces share (lumps touching at a point):
            // both meshes carry them, and contact confined to them is not
            // overlap (B53).
            let shared_contacts = shared_vertex_points(topo, &components[i], &components[j]);
            let Some(a_triangles) = cached_meshes[i].as_ref() else {
                return false;
            };
            let Some(b_triangles) = cached_meshes[j].as_ref() else {
                return false;
            };
            if !component_pairs::surfaces_clear(
                a_triangles,
                b_triangles,
                &shared_contacts,
                &mut triangle_tests,
            ) {
                return false;
            }

            let (outer, inner) = if contains(aabbs[i], aabbs[j]) {
                (i, j)
            } else if contains(aabbs[j], aabbs[i]) {
                (j, i)
            } else {
                continue;
            };
            // Probe from a vertex the outer piece does not share: a shared
            // contact vertex lies ON the outer surface, where parity is
            // undefined (B53). Parity runs against the outer piece's
            // trim-honouring mesh, already built above.
            let Some(probe) = any_vertex_of_except(topo, &components[inner], &shared_contacts)
            else {
                return false;
            };
            let Some(outer_triangles) = cached_meshes[outer].as_ref() else {
                return false;
            };
            match triangles_enclose_points(outer_triangles, &[probe]).as_deref() {
                Some([false]) => {}
                Some([true]) if !voids.is_empty() => {
                    let others: Vec<&[FaceId]> = components
                        .iter()
                        .enumerate()
                        .filter(|&(k, _)| k != inner)
                        .map(|(_, faces)| faces.as_slice())
                        .chain(voids.iter().map(Vec::as_slice))
                        .collect();
                    if !stands_in_air(topo, &components[inner], &others) {
                        return false;
                    }
                }
                _ => return false,
            }
        }
    }
    true
}

/// Fuse a multi-component TOOL by folding its disjoint pieces into the
/// target one at a time.
///
/// Each piece is copied into a fresh connected solid (the pavefiller
/// stumbles on shared vertex IDs across what it considers one "solid B")
/// and fused under the caller's fallback policy, so every per-piece fuse
/// gets the analytic path, gates, and fallbacks — and an `ExactOnly`
/// caller still gets the typed refusal (with `used_fallback` reported)
/// instead of a silently degraded piece. Fuse distributes over a
/// disjoint-union tool, so the fold is exact. Recursion terminates: each
/// piece is single-component, so the recursive call never re-enters this
/// path.
fn fuse_multi_component_tool(
    topo: &mut Topology,
    a: SolidId,
    b_components: Vec<Vec<remus_topology::face::FaceId>>,
    context: &remus_math::context::OperationContext,
    opts: &BooleanOptions,
    used_fallback: &mut bool,
) -> Result<SolidId, crate::OperationsError> {
    let mut result = a;
    for comp_faces in b_components {
        let comp_solid_raw = make_solid_from_face_subset(topo, &comp_faces)?;
        let comp_solid = crate::copy::copy_solid(topo, comp_solid_raw)?;
        result = boolean_with_operation_context(
            topo,
            BooleanOp::Fuse,
            result,
            comp_solid,
            context,
            opts,
            used_fallback,
        )?;
    }
    Ok(result)
}

/// Cut a multi-region input solid: split the components, cut each
/// against `b` independently, then combine the per-component results
/// back into a single multi-region solid.
///
/// This works around the GFA pavefiller's assumption of a single
/// connected input — feeding a 2-piece "solid" into GFA loses one piece
/// at a time as the cut proceeds (Category B `multiple cuts creating
/// three pieces` and gear bore are both downstream of this).
fn cut_multi_region_input(
    topo: &mut Topology,
    a: SolidId,
    b: SolidId,
    comp_count: usize,
    context: &remus_math::context::OperationContext,
    opts: &BooleanOptions,
    used_fallback: &mut bool,
) -> Result<SolidId, crate::OperationsError> {
    let components = crate::boolean::assembly::face_components(topo, a);
    debug_assert_eq!(components.len(), comp_count);

    let mut outer_faces = Vec::new();
    let mut cavities = Vec::new();
    for comp_faces in components {
        // Copy the component's faces into a fresh single-component solid
        // so the boolean engine sees a connected manifold.
        let comp_solid_raw = make_solid_from_face_subset(topo, &comp_faces)?;
        // Deep-copy the component into a fresh solid so its faces/edges/
        // vertices have fresh IDs disjoint from the original multi-region
        // input — GFA's pavefiller can stumble on shared vertex IDs across
        // what it considers a single "solid A".
        let comp_solid = crate::copy::copy_solid(topo, comp_solid_raw)?;
        let result = match boolean_with_operation_context(
            topo,
            BooleanOp::Cut,
            comp_solid,
            b,
            context,
            opts,
            used_fallback,
        ) {
            // A disjoint cut already returns a copy. EmptyResult means
            // this piece contributes no material under the caller's
            // policy. InvalidInput (including mesh limits) proves neither.
            Ok(result) => result,
            Err(crate::OperationsError::EmptyResult { .. }) => continue,
            Err(error) => return Err(error),
        };

        let solid = topo.solid(result)?;
        outer_faces.extend_from_slice(topo.shell(solid.outer_shell())?.faces());
        cavities.extend_from_slice(solid.inner_shells());
    }

    if outer_faces.is_empty() {
        return Err(crate::OperationsError::EmptyResult {
            reason: "Cut removed every component of the blank".into(),
        });
    }

    // Only outer faces belong to the combined outer shell. The copies
    // own disjoint geometry, so keep each new cavity as its own shell.
    let result = make_solid_from_face_subset(topo, &outer_faces)?;
    for shell in cavities {
        topo.solid_mut(result)?.add_inner_shell(shell);
    }
    Ok(result)
}

/// Build a new solid whose outer shell consists exactly of the given
/// faces. Faces are referenced as-is (no copying) — the caller is
/// expected to pass faces that already form a closed manifold.
///
/// `reversed=true` faces are NORMALIZED on the way in: a fresh face is
/// created with the surface normal negated, the wires reversed, and
/// `reversed=false`. Boolean operations downstream are sensitive to the
/// `reversed` flag (cut1's output carries reversed faces that GFA can't
/// re-process cleanly even via deep-copy), so handing GFA an
/// orientation-normalized solid recovers the fresh-primitive code path.
fn make_solid_from_face_subset(
    topo: &mut Topology,
    faces: &[remus_topology::face::FaceId],
) -> Result<SolidId, crate::OperationsError> {
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut normalized: Vec<remus_topology::face::FaceId> = Vec::with_capacity(faces.len());
    for &fid in faces {
        let face = topo.face(fid)?;
        if !face.is_reversed() {
            normalized.push(fid);
            continue;
        }
        // Only Plane has a trivial negate-the-normal flip. Non-planar
        // reversed faces (cylinder/cone/sphere/torus/nurbs) cannot have
        // their surface negated cheaply — they hit surface-specific GFA
        // paths that don't suffer from the same reversed-flag sensitivity.
        // Exhaustive match so a new FaceSurface variant fails to compile
        // rather than silently passing through un-normalized.
        let flipped_surface = match face.surface() {
            FaceSurface::Plane { normal, d } => FaceSurface::Plane {
                normal: -*normal,
                d: -*d,
            },
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => {
                normalized.push(fid);
                continue;
            }
        };
        let outer_wid = face.outer_wire();
        let inner_wids: Vec<_> = face.inner_wires().to_vec();
        let outer_wire = topo.wire(outer_wid)?;
        let outer_reversed: Vec<OrientedEdge> = outer_wire
            .edges()
            .iter()
            .rev()
            .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
            .collect();
        let new_outer_wire =
            Wire::new(outer_reversed, true).map_err(crate::OperationsError::Topology)?;
        let new_outer_wid = topo.add_wire(new_outer_wire);
        let mut new_inner_wids = Vec::with_capacity(inner_wids.len());
        for iw in &inner_wids {
            let w = topo.wire(*iw)?;
            let rev: Vec<OrientedEdge> = w
                .edges()
                .iter()
                .rev()
                .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                .collect();
            let new_w = Wire::new(rev, true).map_err(crate::OperationsError::Topology)?;
            new_inner_wids.push(topo.add_wire(new_w));
        }
        let new_face = Face::new(new_outer_wid, new_inner_wids, flipped_surface);
        normalized.push(topo.add_face(new_face));
    }

    let shell =
        remus_topology::shell::Shell::new(normalized).map_err(crate::OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    let solid = remus_topology::solid::Solid::new(shell_id, Vec::new());
    Ok(topo.add_solid(solid))
}

/// Count inner wire loops across all faces of a solid (outer + inner shells).
fn solid_inner_wire_count(topo: &Topology, solid: SolidId) -> Result<i64, crate::OperationsError> {
    let mut count: i64 = 0;
    for fid in remus_topology::explorer::solid_faces(topo, solid)? {
        let face = topo.face(fid)?;
        #[allow(clippy::cast_possible_wrap)]
        {
            count += face.inner_wires().len() as i64;
        }
    }
    Ok(count)
}

/// Positions of the vertices used by both face sets.
fn shared_vertex_points(topo: &Topology, a: &[FaceId], b: &[FaceId]) -> Vec<Point3> {
    let vertex_ids = |faces: &[FaceId]| -> HashMap<usize, remus_topology::vertex::VertexId> {
        let mut ids = HashMap::default();
        for &fid in faces {
            let Ok(face) = topo.face(fid) else { continue };
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let Ok(wire) = topo.wire(wid) else { continue };
                for oe in wire.edges() {
                    if let Ok(edge) = topo.edge(oe.edge()) {
                        for vid in [edge.start(), edge.end()] {
                            ids.insert(vid.index(), vid);
                        }
                    }
                }
            }
        }
        ids
    };
    let in_b = vertex_ids(b);
    let mut shared: Vec<(usize, remus_topology::vertex::VertexId)> = vertex_ids(a)
        .into_iter()
        .filter(|(index, _)| in_b.contains_key(index))
        .collect();
    shared.compact_sort_unstable_by_key(|(index, _)| *index);
    shared
        .into_iter()
        .filter_map(|(_, vid)| {
            topo.vertex(vid)
                .ok()
                .map(remus_topology::vertex::Vertex::point)
        })
        .collect()
}

/// Extra vertex incidences a component-wise Euler count sees over the
/// whole-solid count: `Σ V_c − |∪ V_c|` over the edge-connected face
/// components.
///
/// Degeneracy (B53): lumps that touch at a single point — the finding-17
/// coplanar-cap cut leaves two box lobes meeting only where the cone's top rim
/// is tangent to the box edge, and two cubes fused corner to corner do the
/// same — share that vertex. The whole-solid `V − E + F` counts it once, so
/// two genus-0 lumps read 3 instead of `2 · 2`. Each lump is still a closed
/// genus-0 manifold; adding this surplus balances the component-wise sum,
/// the convention `validate::validate_solid` already applies per component.
/// Zero for a single component and for components that share no vertex.
fn shared_vertex_surplus(
    topo: &Topology,
    components: &[Vec<FaceId>],
) -> Result<i64, crate::OperationsError> {
    if components.len() < 2 {
        return Ok(0);
    }
    let mut union: HashSet<usize> = HashSet::default();
    let mut per_component_total: i64 = 0;
    for component in components {
        let mut vertices: HashSet<usize> = HashSet::default();
        for &fid in component {
            let face = topo.face(fid)?;
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oe in topo.wire(wid)?.edges() {
                    let edge = topo.edge(oe.edge())?;
                    vertices.insert(edge.start().index());
                    vertices.insert(edge.end().index());
                }
            }
        }
        per_component_total += i64::try_from(vertices.len()).unwrap_or(i64::MAX);
        union.extend(vertices);
    }
    Ok(per_component_total - i64::try_from(union.len()).unwrap_or(i64::MAX))
}

/// Genus-aware Euler balance for `components` closed orientable surfaces with
/// holed faces.
///
/// Euler-Poincare over `C` closed components of total genus `G`:
/// `V - E + F - L = 2C - 2G`, so the inner-wire surplus `euler - L` is valid
/// when it is even and no greater than `2C` — `2C` for all-genus-0 pieces, less
/// by two per unit of genus (a thin wall pierced by N through-holes has genus
/// N). Odd or `> 2C` surpluses indicate a miscounted shell.
///
/// The `2C` bound matters as much as the parity: a multi-region result is not
/// obliged to be a bag of spheres. A kumiko lattice cut yields RINGS, and a
/// closed loop of material is genus 1 (`chi = 0`), so demanding `euler == 2C`
/// exactly rejected every lattice result and forced it onto the mesh path.
///
/// Callers must pair this with a closed-manifold check — the relation only holds
/// for closed surfaces.
const fn euler_balanced(euler: i64, inner_wires: i64, components: i64) -> bool {
    let surplus = euler - inner_wires;
    surplus <= components.saturating_mul(2) && surplus % 2 == 0
}

/// Count edge uses across ALL shells of a solid (outer + inner cavity
/// shells). Hollow solids keep cavity faces in inner shells — an
/// outer-shell-only walk silently misses their edges, letting open or
/// non-manifold cavity shells pass the acceptance gates.
fn solid_edge_use_counts(
    topo: &Topology,
    solid: SolidId,
) -> Result<HashMap<usize, usize>, crate::OperationsError> {
    let mut counts: HashMap<usize, usize> = HashMap::default();
    for fid in remus_topology::explorer::solid_faces(topo, solid)? {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                *counts.entry(oe.edge().index()).or_insert(0) += 1;
            }
        }
    }
    Ok(counts)
}

/// Check whether every shell of a solid is a closed manifold: every edge
/// is shared by exactly 2 faces within its shell. Returns `false` for open
/// shells (boundary edges with count == 1) and non-manifold shells
/// (count > 2). Walks inner (cavity) shells as well as the outer shell —
/// each shell is an independent closed surface, so a single pooled count
/// per shell is correct.
///
/// Stricter than [`remus_topology::validation::validate_shell_manifold`],
/// which only rejects edges shared by *more* than two faces.
fn is_closed_manifold(topo: &Topology, solid: SolidId) -> Result<bool, crate::OperationsError> {
    let s = topo.solid(solid)?;
    let shell_ids: Vec<_> = std::iter::once(s.outer_shell())
        .chain(s.inner_shells().iter().copied())
        .collect();
    for shell_id in shell_ids {
        let shell = topo.shell(shell_id)?;
        if !shell_is_closed_manifold(topo, shell)? {
            return Ok(false);
        }
    }
    Ok(true)
}

fn shell_is_closed_manifold(
    topo: &Topology,
    shell: &remus_topology::shell::Shell,
) -> Result<bool, crate::OperationsError> {
    let mut counts: HashMap<usize, usize> = HashMap::default();
    for &fid in shell.faces() {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                *counts.entry(oe.edge().index()).or_insert(0) += 1;
            }
        }
    }
    if counts.is_empty() {
        return Ok(false);
    }
    Ok(counts.values().all(|&c| c == 2))
}

/// Check whether a solid's boundary has free edges: edges used by only
/// one wire occurrence. A free edge means the shell is open (e.g. a phantom
/// membrane face left a circle edge unmatched), which is never a valid
/// boolean result even when Euler accidentally balances.
fn has_free_edges(topo: &Topology, solid: SolidId) -> Result<bool, crate::OperationsError> {
    let counts = solid_edge_use_counts(topo, solid)?;
    Ok(counts.values().any(|&c| c == 1))
}

/// Cheap read-only test for whether [`flatten_planar_nurbs_faces`] would change
/// anything: does `solid` carry a planar NURBS face or a straight NURBS edge?
/// Used to gate the deep-copy-and-flatten pre-pass so analytic operands are
/// passed to the engine unchanged (a needless deep copy renumbers entity ids
/// and can perturb the engine's id-keyed ordering on volume-sensitive cuts).
///
/// `tol` must match the linear tolerance passed to [`flatten_planar_nurbs_faces`]
/// so the gate and the pass agree: a looser default here could report "nothing
/// to flatten" while the pass (run at the operation tolerance) would in fact
/// rewrite geometry, reintroducing the NURBS-vs-plane fragmentation.
fn solid_has_flattenable_nurbs(
    topo: &Topology,
    solid: SolidId,
    tol: f64,
) -> Result<bool, crate::OperationsError> {
    use remus_geometry::convert::{recognize_line, recognize_plane};
    use remus_topology::edge::EdgeCurve;
    use remus_topology::explorer::solid_faces;

    // The plane and line tests are the first `recognize_surface` and
    // `recognize_curve` run, so these verdicts are theirs; the other fits
    // they try on a curved face or edge cannot make it flattenable.
    let mut seen = HashSet::default();
    for fid in solid_faces(topo, solid)? {
        let face = topo.face(fid)?;
        if let FaceSurface::Nurbs(nurbs) = face.surface()
            && recognize_plane(nurbs, tol).is_some()
        {
            return Ok(true);
        }
        for &wid in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let eid = oe.edge();
                if !seen.insert(eid.index()) {
                    continue;
                }
                if let EdgeCurve::NurbsCurve(nurbs) = topo.edge(eid)?.curve()
                    && recognize_line(nurbs, tol).is_some()
                {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Replace planar NURBS faces of `solid` with analytic `Plane` surfaces, and
/// straight NURBS boundary edges with the `Line` variant.
///
/// A NURBS surface whose every control point lies within `tol` of a single
/// plane is geometrically a plane; the tool's rounded-rect extrude emits the
/// straight cavity walls as planar B-splines, and the boolean engine's
/// face-face intersections only take the exact (same-domain) plane×plane path
/// when both operands are `FaceSurface::Plane`. Recognising the flat walls as
/// planes before the boolean lets coincident/abutting wall regions merge
/// analytically instead of fragmenting through the NURBS surface-intersection
/// path.
///
/// The same extrude also leaves the straight cavity-floor/wall boundary edges
/// as NURBS curves. A planar-arrangement splitter treats every non-`Line` edge
/// as an arc and bails when one is split mid-edge by a coplanar section, so a
/// straight NURBS floor edge crossed by the scoop footprint forces the floor
/// face to a self-crossing trace. Recognising those straight NURBS edges as
/// `Line` lets the arrangement split them exactly.
///
/// Genuinely curved NURBS surfaces/edges (and all other analytic geometry) are
/// left untouched. Returns the number of faces flattened.
fn flatten_planar_nurbs_faces(
    topo: &mut Topology,
    solid: SolidId,
    tol: f64,
) -> Result<usize, crate::OperationsError> {
    use remus_geometry::convert::{
        RecognizedCurve, RecognizedSurface, recognize_curve, recognize_surface,
    };
    use remus_topology::edge::{EdgeCurve, EdgeId};
    use remus_topology::explorer::solid_faces;

    let face_ids = solid_faces(topo, solid)?;
    // Snapshot the surfaces first (immutable borrow), then mutate.
    let planar: Vec<(FaceId, Vec3, f64)> = face_ids
        .iter()
        .filter_map(|&fid| {
            let face = topo.face(fid).ok()?;
            let FaceSurface::Nurbs(nurbs) = face.surface() else {
                return None;
            };
            match recognize_surface(nurbs, tol) {
                RecognizedSurface::Plane { normal, d } => {
                    // `recognize_surface` derives the plane normal from a
                    // control-point cross product, whose sign can OPPOSE the
                    // NURBS surface's own du×dv normal. A `FaceSurface::Plane`
                    // is read with its normal flipped by `is_reversed`, so an
                    // opposed sign silently inverts the face's effective
                    // outward direction. Align to the surface du×dv normal at
                    // the domain midpoint.
                    let (u0, u1) = nurbs.domain_u();
                    let (v0, v1) = nurbs.domain_v();
                    let mid_n = nurbs.normal(0.5 * (u0 + u1), 0.5 * (v0 + v1)).ok();
                    let (normal, d) = match mid_n {
                        Some(n) if normal.dot(n) < 0.0 => (-normal, -d),
                        _ => (normal, d),
                    };
                    Some((fid, normal, d))
                }
                _ => None,
            }
        })
        .collect();
    let count = planar.len();
    for (fid, normal, d) in planar {
        topo.face_mut(fid)?
            .set_surface(FaceSurface::Plane { normal, d });
    }

    // Straighten NURBS edges that are geometrically lines.
    let mut straight_edges: Vec<EdgeId> = Vec::new();
    let mut seen = HashSet::default();
    for &fid in &face_ids {
        let face = topo.face(fid)?;
        for &wid in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let eid = oe.edge();
                if !seen.insert(eid.index()) {
                    continue;
                }
                let EdgeCurve::NurbsCurve(nurbs) = topo.edge(eid)?.curve() else {
                    continue;
                };
                if matches!(recognize_curve(nurbs, tol), RecognizedCurve::Line { .. }) {
                    straight_edges.push(eid);
                }
            }
        }
    }
    for eid in straight_edges {
        topo.edge_mut(eid)?.set_curve(EdgeCurve::Line);
    }

    Ok(count)
}

/// Test-only access to [`flatten_planar_nurbs_faces`] so integration tests can
/// reproduce the exact operand preprocessing the boolean applies before handing
/// the operands to the GFA engine.
#[doc(hidden)]
pub fn flatten_planar_nurbs_faces_for_tests(
    topo: &mut Topology,
    solid: SolidId,
    tol: f64,
) -> Result<usize, crate::OperationsError> {
    flatten_planar_nurbs_faces(topo, solid, tol)
}

/// For each vertex position (quantized at tolerance), picks one canonical
/// vertex. Rebuilds all edges and wires to use canonical vertices.
/// Creates new edges (doesn't mutate existing ones) to avoid corrupting
/// input solids that may share edge topology.
#[allow(clippy::items_after_statements, clippy::type_complexity)]
fn merge_result_vertices(
    topo: &mut Topology,
    solid: SolidId,
    tol: remus_math::tolerance::Tolerance,
) -> Result<(), crate::OperationsError> {
    use std::collections::BTreeMap;

    let shell_id = topo.solid(solid)?.outer_shell();
    let face_ids: Vec<_> = topo.shell(shell_id)?.faces().to_vec();

    let scale = 1.0 / tol.linear;
    let quantize = |p: remus_math::vec::Point3| -> (i64, i64, i64) {
        (
            (p.x() * scale).round() as i64,
            (p.y() * scale).round() as i64,
            (p.z() * scale).round() as i64,
        )
    };

    // Build vertex canonical map: position → first VertexId seen
    let mut canonical: BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId> =
        BTreeMap::new();
    let mut replacements: HashMap<
        remus_topology::vertex::VertexId,
        remus_topology::vertex::VertexId,
    > = HashMap::default();

    for &fid in &face_ids {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                for vid in [edge.start(), edge.end()] {
                    let pos = topo.vertex(vid)?.point();
                    let key = quantize(pos);
                    let canon = *canonical.entry(key).or_insert(vid);
                    if canon != vid {
                        replacements.insert(vid, canon);
                    }
                }
            }
        }
    }

    if replacements.is_empty() {
        return Ok(());
    }

    // Rebuild faces with merged vertices
    // Cache: (old_edge, new_start, new_end) → new_edge to share edges
    let mut edge_cache: HashMap<
        (
            remus_topology::edge::EdgeId,
            remus_topology::vertex::VertexId,
            remus_topology::vertex::VertexId,
        ),
        remus_topology::edge::EdgeId,
    > = HashMap::default();

    // Snapshot face data, then rebuild with merged vertices
    type OeSnap = (
        remus_topology::edge::EdgeId,
        bool,
        remus_topology::edge::EdgeCurve,
        remus_topology::vertex::VertexId,
        remus_topology::vertex::VertexId,
        f64,                // source effective tolerance
        Option<(f64, f64)>, // RFC 0002 explicit trim — carried verbatim
    );
    struct FaceSnap {
        surface: remus_topology::face::FaceSurface,
        reversed: bool,
        outer_oes: Vec<OeSnap>,
        outer_closed: bool,
        inner_wires: Vec<(Vec<OeSnap>, bool)>, // wire closed flag
    }

    let mut snaps = Vec::with_capacity(face_ids.len());
    for &fid in &face_ids {
        let face = topo.face(fid)?;
        let surface = face.surface().clone();
        let reversed = face.is_reversed();
        let outer_wire = topo.wire(face.outer_wire())?;
        let outer_closed = outer_wire.is_closed();
        let outer_oes: Vec<_> = outer_wire
            .edges()
            .iter()
            .map(|oe| -> Result<_, crate::OperationsError> {
                let e = topo.edge(oe.edge())?;
                let vertex_tol = topo
                    .vertex(e.start())?
                    .tolerance()
                    .max(topo.vertex(e.end())?.tolerance());
                Ok((
                    oe.edge(),
                    oe.is_forward(),
                    e.curve().clone(),
                    e.start(),
                    e.end(),
                    e.effective_tolerance(vertex_tol),
                    e.trim(),
                ))
            })
            .collect::<Result<_, _>>()?;
        let inner_wids = face.inner_wires().to_vec();
        let mut inner_wires = Vec::new();
        for iw in inner_wids {
            let w = topo.wire(iw)?;
            let closed = w.is_closed();
            let oes: Vec<_> = w
                .edges()
                .iter()
                .map(|oe| -> Result<_, crate::OperationsError> {
                    let e = topo.edge(oe.edge())?;
                    let vertex_tol = topo
                        .vertex(e.start())?
                        .tolerance()
                        .max(topo.vertex(e.end())?.tolerance());
                    Ok((
                        oe.edge(),
                        oe.is_forward(),
                        e.curve().clone(),
                        e.start(),
                        e.end(),
                        e.effective_tolerance(vertex_tol),
                        e.trim(),
                    ))
                })
                .collect::<Result<_, _>>()?;
            inner_wires.push((oes, closed));
        }
        snaps.push(FaceSnap {
            surface,
            reversed,
            outer_oes,
            outer_closed,
            inner_wires,
        });
    }

    #[allow(clippy::type_complexity)]
    let remap_oes =
        |oes: &[OeSnap],
         replacements: &HashMap<
            remus_topology::vertex::VertexId,
            remus_topology::vertex::VertexId,
        >,
         edge_cache: &mut HashMap<
            (
                remus_topology::edge::EdgeId,
                remus_topology::vertex::VertexId,
                remus_topology::vertex::VertexId,
            ),
            remus_topology::edge::EdgeId,
        >,
         topo: &mut Topology|
         -> Result<Vec<remus_topology::wire::OrientedEdge>, crate::OperationsError> {
            oes.iter()
                .map(|(eid, fwd, curve, start, end, effective_tol, trim)| {
                    let ns = replacements.get(start).copied().unwrap_or(*start);
                    let ne = replacements.get(end).copied().unwrap_or(*end);
                    if ns == *start && ne == *end {
                        return Ok(remus_topology::wire::OrientedEdge::new(*eid, *fwd));
                    }
                    let start_shift =
                        (topo.vertex(ns)?.point() - topo.vertex(*start)?.point()).length();
                    let end_shift =
                        (topo.vertex(ne)?.point() - topo.vertex(*end)?.point()).length();
                    let rebuilt_tol = *effective_tol + start_shift.max(end_shift);
                    let key = (*eid, ns, ne);
                    let new_eid = *edge_cache.entry(key).or_insert_with(|| {
                        // Carry the source edge's explicit trim (RFC 0002): the
                        // curve is cloned unchanged and the canonical remap keeps
                        // start→end order, so the interval transfers verbatim.
                        let mut rebuilt = remus_topology::edge::Edge::with_tolerance(
                            ns,
                            ne,
                            curve.clone(),
                            Some(rebuilt_tol),
                        );
                        rebuilt.set_trim(*trim);
                        topo.add_edge(rebuilt)
                    });
                    Ok(remus_topology::wire::OrientedEdge::new(new_eid, *fwd))
                })
                .collect()
        };

    let mut new_face_ids = Vec::with_capacity(snaps.len());
    for snap in &snaps {
        let outer_oes = remap_oes(&snap.outer_oes, &replacements, &mut edge_cache, topo)?;
        let Ok(outer_wire) = remus_topology::wire::Wire::new(outer_oes, snap.outer_closed) else {
            // Wire rebuild failed — keep the original face unchanged
            // rather than silently dropping it
            continue;
        };
        let outer_id = topo.add_wire(outer_wire);

        let mut inner_ids = Vec::new();
        for (inner_oes_snap, inner_closed) in &snap.inner_wires {
            let oes = remap_oes(inner_oes_snap, &replacements, &mut edge_cache, topo)?;
            if let Ok(w) = remus_topology::wire::Wire::new(oes, *inner_closed) {
                inner_ids.push(topo.add_wire(w));
            }
        }

        let mut new_face =
            remus_topology::face::Face::new(outer_id, inner_ids, snap.surface.clone());
        if snap.reversed {
            new_face.set_reversed(true);
        }
        new_face_ids.push(topo.add_face(new_face));
    }

    // Replace the shell's faces
    let new_shell = remus_topology::shell::Shell::new(new_face_ids)?;
    let new_shell_id = topo.add_shell(new_shell);
    let solid_mut = topo.solid_mut(solid)?;
    solid_mut.set_outer_shell(new_shell_id);

    Ok(())
}

/// Merge geometrically-coincident duplicate boundary edges on the outer shell.
///
/// A coincident-junction fuse (e.g. a box stacked on a tapered loft that share
/// a cap face) annihilates the shared cap but leaves each argument's faces
/// carrying their OWN copy of the junction-wire edges. Because the two copies
/// come from independently-built solids their endpoints differ by sub-micron
/// numerical noise (loft re-parameterization), so the tight-tolerance vertex
/// merge above leaves them as distinct edges — each used once → free edges that
/// open the shell.
///
/// This snaps vertices at `tol_merge` (looser than the default linear
/// tolerance, to absorb that noise), then rebuilds every wire against a global
/// canonical-edge map keyed by *unordered canonical endpoints + curve type +
/// geometric midpoint* — so a straight line and a bulged arc between the same
/// endpoints stay distinct, while true duplicates collapse to one shared edge.
/// Edges whose endpoints merge to a single vertex (degenerate) are dropped.
///
/// Returns `true` if anything changed. Run only on already-broken results
/// (free edges / non-manifold) so clean booleans keep their exact topology.
#[allow(
    clippy::too_many_lines,
    clippy::type_complexity,
    clippy::items_after_statements
)]
fn unify_coincident_boundary_edges(
    topo: &mut Topology,
    solid: SolidId,
    tol_merge: f64,
) -> Result<bool, crate::OperationsError> {
    use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
    use remus_topology::vertex::VertexId;
    use remus_topology::wire::{OrientedEdge, Wire, WireId};
    let shell_id = topo.solid(solid)?.outer_shell();
    let face_ids: Vec<_> = topo.shell(shell_id)?.faces().to_vec();

    let scale = 1.0 / tol_merge;
    let q = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * scale).round() as i64,
            (p.y() * scale).round() as i64,
            (p.z() * scale).round() as i64,
        )
    };

    // 1. Canonical vertex per quantized position (first VertexId seen wins).
    let mut vcanon: HashMap<(i64, i64, i64), VertexId> = HashMap::default();
    for &fid in &face_ids {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                for vid in [edge.start(), edge.end()] {
                    let key = q(topo.vertex(vid)?.point());
                    vcanon.entry(key).or_insert(vid);
                }
            }
        }
    }

    // 2. Snapshot each face's wires (edge id, fwd, curve, endpoints, tol, trim).
    type OeSnap = (
        EdgeId,
        bool,
        EdgeCurve,
        VertexId,
        VertexId,
        Option<f64>,
        Option<(f64, f64)>,
    );
    struct FaceSnap {
        surface: FaceSurface,
        reversed: bool,
        outer: Vec<OeSnap>,
        outer_closed: bool,
        inners: Vec<(Vec<OeSnap>, bool)>,
    }
    let snap_wire =
        |topo: &Topology, wid: WireId| -> Result<(Vec<OeSnap>, bool), crate::OperationsError> {
            let w = topo.wire(wid)?;
            let closed = w.is_closed();
            let oes = w
                .edges()
                .iter()
                .map(|oe| -> Result<OeSnap, crate::OperationsError> {
                    let e = topo.edge(oe.edge())?;
                    Ok((
                        oe.edge(),
                        oe.is_forward(),
                        e.curve().clone(),
                        e.start(),
                        e.end(),
                        e.tolerance(),
                        e.trim(),
                    ))
                })
                .collect::<Result<_, _>>()?;
            Ok((oes, closed))
        };
    let mut snaps = Vec::with_capacity(face_ids.len());
    for &fid in &face_ids {
        let face = topo.face(fid)?;
        let surface = face.surface().clone();
        let reversed = face.is_reversed();
        let (outer, outer_closed) = snap_wire(topo, face.outer_wire())?;
        let mut inners = Vec::new();
        for iw in face.inner_wires() {
            inners.push(snap_wire(topo, *iw)?);
        }
        snaps.push(FaceSnap {
            surface,
            reversed,
            outer,
            outer_closed,
            inners,
        });
    }

    // 3. Rebuild wires against a global canonical-edge map.
    //    Key: (lo endpoint q, hi endpoint q, midpoint q, curve type tag).
    type EdgeKey = (
        (i64, i64, i64),
        (i64, i64, i64),
        (i64, i64, i64),
        &'static str,
    );
    let mut ecanon: HashMap<EdgeKey, (EdgeId, VertexId, VertexId)> = HashMap::default();
    let mut changed = false;

    let canon_vid = |topo: &Topology, vid: VertexId| -> Result<VertexId, crate::OperationsError> {
        Ok(*vcanon.get(&q(topo.vertex(vid)?.point())).unwrap_or(&vid))
    };

    let rebuild = |topo: &mut Topology,
                   oes: &[OeSnap],
                   ecanon: &mut HashMap<EdgeKey, (EdgeId, VertexId, VertexId)>,
                   changed: &mut bool|
     -> Result<Vec<OrientedEdge>, crate::OperationsError> {
        let mut out = Vec::with_capacity(oes.len());
        for (eid, fwd, curve, start, end, etol, trim) in oes {
            let cs = canon_vid(topo, *start)?;
            let ce = canon_vid(topo, *end)?;
            if cs == ce {
                // Endpoints collapsed to a single vertex → degenerate, drop it.
                *changed = true;
                continue;
            }
            let sp = topo.vertex(*start)?.point();
            let ep = topo.vertex(*end)?.point();
            // This key intentionally follows the historical endpoint-derived
            // support arc: it groups weld candidates, not a consumer of the
            // edge's exact result interval. The rebuilt edge below still
            // preserves that interval.
            let (t0, t1) = curve.reconstruct_domain_from_endpoints(sp, ep);
            let mid = curve.evaluate_with_endpoints((t0 + t1) * 0.5, sp, ep);
            let (cs_q, ce_q) = (q(topo.vertex(cs)?.point()), q(topo.vertex(ce)?.point()));
            let (lo, hi) = if cs_q <= ce_q {
                (cs_q, ce_q)
            } else {
                (ce_q, cs_q)
            };
            let key = (lo, hi, q(mid), curve.type_tag());

            // Physical traversal start vertex (after canonicalization).
            let trav_start = if *fwd { cs } else { ce };
            if let Some(&(c_eid, c_start, _c_end)) = ecanon.get(&key) {
                // A duplicate of an already-seen edge → merge onto the keeper.
                *changed = true;
                out.push(OrientedEdge::new(c_eid, c_start == trav_start));
            } else {
                // First edge with this key. Reuse the original edge when its
                // endpoints didn't move; only allocate (and flag a change) when
                // a vertex was snapped — so an already-clean shell is a no-op.
                let (eid_use, e_start) = if cs == *start && ce == *end {
                    (*eid, *start)
                } else {
                    *changed = true;
                    let mut rebuilt = Edge::with_tolerance(cs, ce, curve.clone(), *etol);
                    rebuilt.set_trim(*trim);
                    (topo.add_edge(rebuilt), cs)
                };
                ecanon.insert(key, (eid_use, e_start, ce));
                out.push(OrientedEdge::new(eid_use, e_start == trav_start));
            }
        }
        Ok(out)
    };

    let mut new_face_ids = Vec::with_capacity(snaps.len());
    for snap in &snaps {
        let outer_oes = rebuild(topo, &snap.outer, &mut ecanon, &mut changed)?;
        let Ok(outer_wire) = Wire::new(outer_oes, snap.outer_closed) else {
            // Keep original face if the rebuilt wire is invalid.
            return Ok(false);
        };
        let outer_id = topo.add_wire(outer_wire);
        let mut inner_ids = Vec::new();
        for (inner_oes, inner_closed) in &snap.inners {
            let oes = rebuild(topo, inner_oes, &mut ecanon, &mut changed)?;
            let Ok(w) = Wire::new(oes, *inner_closed) else {
                // A dropped hole silently changes topology (and removes free
                // edges, so the downstream gate can't catch it). Bail like the
                // outer-wire case, leaving the original solid untouched.
                return Ok(false);
            };
            inner_ids.push(topo.add_wire(w));
        }
        let mut new_face =
            remus_topology::face::Face::new(outer_id, inner_ids, snap.surface.clone());
        if snap.reversed {
            new_face.set_reversed(true);
        }
        new_face_ids.push(topo.add_face(new_face));
    }

    if !changed {
        return Ok(false);
    }

    let new_shell = remus_topology::shell::Shell::new(new_face_ids)?;
    let new_shell_id = topo.add_shell(new_shell);
    topo.solid_mut(solid)?.set_outer_shell(new_shell_id);
    Ok(true)
}

/// Post-process a solid to enforce manifold topology via greedy flood-fill.
///
/// Detects non-manifold edges (shared by 3+ faces) and uses greedy
/// shell building to split the non-manifold shell into manifold
/// sub-shells. The largest sub-shell becomes the outer shell; smaller ones
/// become inner shells (cavities).
///
/// If the solid is already manifold, returns it unchanged.
#[allow(clippy::too_many_lines)]
fn enforce_manifold_shell(
    topo: &mut Topology,
    solid: SolidId,
) -> Result<SolidId, crate::OperationsError> {
    use std::collections::VecDeque;

    let shell_id = topo.solid(solid)?.outer_shell();
    let face_ids = topo.shell(shell_id)?.faces().to_vec();

    // Count edges per face.
    let mut edge_face_count: HashMap<usize, u32> = HashMap::default();
    for &fid in &face_ids {
        if let Ok(face) = topo.face(fid) {
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                if let Ok(wire) = topo.wire(wid) {
                    for oe in wire.edges() {
                        *edge_face_count.entry(oe.edge().index()).or_default() += 1;
                    }
                }
            }
        }
    }

    // Only apply for significant non-manifold (>3 edges). Minor non-manifold
    // (1-3 edges) from sphere/cone intersections is tolerable and splitting
    // the shell at those edges breaks downstream operations (section, volume).
    let nm_count = edge_face_count.values().filter(|&&c| c > 2).count();
    if nm_count <= 3 {
        return Ok(solid);
    }

    log::debug!(
        "enforce_manifold_shell: {} non-manifold edges in {} faces",
        nm_count,
        face_ids.len()
    );

    // Build vertex-pair → face adjacency for neighbor discovery.
    let mut vpair_faces: HashMap<(usize, usize), Vec<remus_topology::face::FaceId>> =
        HashMap::default();
    for &fid in &face_ids {
        if let Ok(face) = topo.face(fid) {
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                if let Ok(wire) = topo.wire(wid) {
                    for oe in wire.edges() {
                        if let Ok(e) = topo.edge(oe.edge()) {
                            let si = e.start().index();
                            let ei = e.end().index();
                            let key = if si <= ei { (si, ei) } else { (ei, si) };
                            vpair_faces.entry(key).or_default().push(fid);
                        }
                    }
                }
            }
        }
    }

    // Greedy flood-fill shell construction.
    let available: HashSet<remus_topology::face::FaceId> = face_ids.iter().copied().collect();
    let mut processed: HashSet<remus_topology::face::FaceId> = HashSet::default();
    let mut shells: Vec<Vec<remus_topology::face::FaceId>> = Vec::new();

    for &start_face in &face_ids {
        if processed.contains(&start_face) {
            continue;
        }

        let mut shell_faces = vec![start_face];
        processed.insert(start_face);

        // Track edge-ID usage within this shell.
        let mut shell_edge_count: HashMap<usize, u32> = HashMap::default();
        if let Ok(face) = topo.face(start_face) {
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                if let Ok(wire) = topo.wire(wid) {
                    for oe in wire.edges() {
                        *shell_edge_count.entry(oe.edge().index()).or_default() += 1;
                    }
                }
            }
        }

        let mut queue = VecDeque::new();
        queue.push_back(start_face);

        while let Some(current) = queue.pop_front() {
            let Ok(face) = topo.face(current) else {
                continue;
            };
            // Collect (vpair, edge_id) from all wires.
            let mut all_edges = Vec::new();
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                if let Ok(wire) = topo.wire(wid) {
                    for oe in wire.edges() {
                        if let Ok(e) = topo.edge(oe.edge()) {
                            let si = e.start().index();
                            let ei = e.end().index();
                            let key = if si <= ei { (si, ei) } else { (ei, si) };
                            all_edges.push((key, oe.edge()));
                        }
                    }
                }
            }

            for (vpair, edge_id) in all_edges {
                let eidx = edge_id.index();

                // Skip edges already manifold in this shell.
                if shell_edge_count.get(&eidx).copied().unwrap_or(0) >= 2 {
                    continue;
                }

                // Find candidate neighbor faces via vertex-pair.
                let candidates: Vec<remus_topology::face::FaceId> = vpair_faces
                    .get(&vpair)
                    .map(|fs| {
                        fs.iter()
                            .copied()
                            .filter(|&f| {
                                f != current && available.contains(&f) && !processed.contains(&f)
                            })
                            .collect()
                    })
                    .unwrap_or_default();

                if candidates.is_empty() {
                    continue;
                }

                // Pick first candidate (simple heuristic — dihedral selection
                // would be better but requires surface normal evaluation).
                let selected = candidates[0];

                if processed.contains(&selected) {
                    continue;
                }

                processed.insert(selected);
                shell_faces.push(selected);
                queue.push_back(selected);

                // Update edge count.
                if let Ok(sel_face) = topo.face(selected) {
                    for wid in std::iter::once(sel_face.outer_wire())
                        .chain(sel_face.inner_wires().iter().copied())
                    {
                        if let Ok(wire) = topo.wire(wid) {
                            for sel_oe in wire.edges() {
                                *shell_edge_count.entry(sel_oe.edge().index()).or_default() += 1;
                            }
                        }
                    }
                }
            }
        }

        shells.push(shell_faces);
    }

    // Add any unprocessed faces to a final shell.
    let remaining: Vec<remus_topology::face::FaceId> = available
        .iter()
        .filter(|f| !processed.contains(f))
        .copied()
        .collect();
    if !remaining.is_empty() {
        shells.push(remaining);
    }

    if shells.len() <= 1 {
        // Single shell — nothing to split.
        return Ok(solid);
    }

    log::debug!(
        "enforce_manifold_shell: split into {} shells (sizes: {:?})",
        shells.len(),
        shells.iter().map(Vec::len).collect::<Vec<_>>(),
    );

    // Build the solid: largest shell is outer, rest are inner.
    let mut best_idx = 0;
    let mut best_count = 0;
    for (i, faces) in shells.iter().enumerate() {
        if faces.len() > best_count {
            best_count = faces.len();
            best_idx = i;
        }
    }

    let outer = remus_topology::shell::Shell::new(shells[best_idx].clone())
        .map_err(crate::OperationsError::Topology)?;
    let outer_id = topo.add_shell(outer);
    let mut inner_ids = Vec::new();
    for (i, faces) in shells.iter().enumerate() {
        if i != best_idx
            && !faces.is_empty()
            && let Ok(inner) = remus_topology::shell::Shell::new(faces.clone())
        {
            inner_ids.push(topo.add_shell(inner));
        }
    }

    Ok(topo.add_solid(remus_topology::solid::Solid::new(outer_id, inner_ids)))
}

/// Collect face signatures (index, normal, centroid) for evolution tracking.
///
/// For each face of the solid, computes a representative normal and centroid
/// from the face polygon. Used by [`boolean_with_evolution`] to match output
/// faces back to input faces.
///
/// # Errors
///
/// Returns an error if any face or wire cannot be resolved.
/// Snapshot each outer-shell face as `(index, face normal, centroid)` — the
/// signature [`crate::evolution::build_evolution_by_geometry`] matches on. The
/// normal is the stored plane normal (or a polygon-derived normal for
/// non-planar faces), not re-oriented by the face's `reversed` flag; matching
/// stays consistent because input and output faces use the same convention.
pub fn collect_face_signatures(
    topo: &Topology,
    solid_id: SolidId,
) -> Result<Vec<(usize, Vec3, Point3)>, crate::OperationsError> {
    let solid = topo.solid(solid_id)?;
    let shell = topo.shell(solid.outer_shell())?;
    let mut result = Vec::with_capacity(shell.faces().len());

    for &fid in shell.faces() {
        let face = topo.face(fid)?;
        let verts = face_polygon(topo, fid)?;
        let normal = if let FaceSurface::Plane { normal, .. } = face.surface() {
            *normal
        } else if verts.len() >= 3 {
            let e1 = verts[1] - verts[0];
            let e2 = verts[2] - verts[0];
            e1.cross(e2).normalize().unwrap_or(Vec3::new(0.0, 0.0, 1.0))
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        };

        let centroid = assembly::polygon_centroid(&verts);
        result.push((fid.index(), normal, centroid));
    }

    Ok(result)
}

#[cfg(test)]
mod disjoint_witness_tests;
#[cfg(test)]
mod island_gate_tests;
#[cfg(test)]
mod local_cut_tests;
#[cfg(test)]
mod nway_pairs_tests;
#[cfg(test)]
mod store_local_tests;
#[cfg(test)]
mod tangent_contact_tests;
#[cfg(test)]
mod tests;

#[cfg(test)]
mod resource_budget_tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::context::{OperationContext, WorkBudgets};
    use remus_topology::test_utils::make_unit_cube_manifold_at;

    use super::*;

    #[test]
    fn n_way_budget_refusal_does_not_retry_with_a_fresh_sequential_budget() {
        let mut topo = Topology::new();
        let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
        let b = make_unit_cube_manifold_at(&mut topo, 0.2, 0.2, 0.2);
        let c = make_unit_cube_manifold_at(&mut topo, 0.4, 0.4, 0.4);
        let context =
            OperationContext::new().with_budgets(WorkBudgets::new().with_vertex_pairs(191));
        let error =
            fuse_cluster_with_context(&mut topo, &[a, b, c], &context, &BooleanOptions::default())
                .unwrap_err();
        assert!(matches!(
            error,
            crate::OperationsError::Algo(remus_algo::error::AlgoError::ResourceLimitExceeded {
                resource: "GFA vertex pairs",
                limit: 191,
                actual: 192,
            })
        ));
        assert_eq!(topo.num_solids(), 3);
        assert_eq!(topo.num_vertices(), 24);
    }

    #[test]
    fn compound_cut_preserves_batched_resource_refusal() {
        let mut topo = Topology::new();
        let target = crate::primitives::make_box(&mut topo, 5.0, 5.0, 5.0).unwrap();
        let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
        let b = make_unit_cube_manifold_at(&mut topo, 0.2, 0.2, 0.2);
        let c = make_unit_cube_manifold_at(&mut topo, 0.4, 0.4, 0.4);
        let context =
            OperationContext::new().with_budgets(WorkBudgets::new().with_vertex_pairs(191));
        let error = remus_topology::transaction::run_transacted(&mut topo, |topo| {
            compound_cut_impl(
                topo,
                target,
                &[a, b, c],
                BooleanOptions::default(),
                &context,
            )
        })
        .unwrap_err();
        assert!(matches!(
            error,
            crate::OperationsError::Algo(remus_algo::error::AlgoError::ResourceLimitExceeded {
                resource: "GFA vertex pairs",
                limit: 191,
                actual: 192,
            })
        ));
        assert_eq!(topo.num_solids(), 4);
        assert_eq!(topo.num_vertices(), 32);
    }

    #[test]
    fn certified_clear_gap_requires_finite_hulls_and_strict_finite_margin() {
        let mut topo = Topology::new();
        let a = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        let b = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        crate::transform::transform_solid(
            &mut topo,
            b,
            &remus_math::mat::Mat4::translation(0.0, 0.0, 4.0),
        )
        .unwrap();
        assert!(certified_solids_clear_gap(&topo, a, b, 1e-7));
        assert!(!certified_solids_clear_gap(&topo, a, b, 2.0));
        for margin in [-1.0, f64::NAN, f64::INFINITY] {
            assert!(!certified_solids_clear_gap(&topo, a, b, margin));
        }
        let empty = topo.add_empty_solid();
        assert!(!certified_solids_clear_gap(&topo, a, empty, 1e-7));
        let vertex = remus_topology::explorer::solid_vertices(&topo, a).unwrap()[0];
        topo.vertex_mut(vertex)
            .unwrap()
            .set_point(Point3::new(f64::NAN, 0.0, 0.0));
        assert!(!certified_solids_clear_gap(&topo, a, b, 1e-7));
    }
}
