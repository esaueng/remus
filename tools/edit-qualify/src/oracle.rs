//! The independent oracle: run a recipe's edit sequence on one arena, build
//! its twin from scratch on another, and decide a verdict.
//!
//! Comparison bands are three-way on purpose. A quantity agrees when the two
//! bodies are within what the measurement can resolve, differs when the gap
//! exceeds a provable bound on measurement error, and is undecided in
//! between. Only a decided difference (or an invalid edit result) is
//! `wrong`; an undecided comparison is `inconclusive`, never `pass`.

use std::collections::BTreeMap;
use std::time::Instant;

use remus_check::classify::{ClassifyOptions, PointClassification, prepared::PreparedSolid};
use remus_check::distance::prepared::{DistanceScratch, PreparedDistanceSolid};
use remus_io::ImportLimits;
use remus_io::snapshot::{SnapshotError, write_snapshot};
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::measure::solid_volume;
use remus_operations::push_pull::{AmbiguousRimResolution, MoveFacesOptions, with_move_options};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_entity_counts, solid_faces, solid_vertices};
use remus_topology::solid::SolidId;
use serde::{Deserialize, Serialize};

use crate::build::{
    Body, BuildFailure, StepRun, apply_step, build_twin, construct, step_round_trip,
};
use crate::probe::{Soup, offset};
use crate::recipe::{BlockFace, Edit, Feature, Params, Recipe, Step, Target};
use crate::rng::SplitMix64;
use remus_topology::face::FaceSurface;

/// Display-mesh deflection relative to the part diagonal for the
/// watertightness check and the probes.
pub const MESH_DEFLECTION_REL: f64 = 1e-4;
/// Probe offset from a sampled surface point, in mesh deflections.
pub const PROBE_OFFSET_DEFLECTIONS: f64 = 10.0;
/// Probes closer than this many deflections to either mesh are skipped: the
/// mesh may sit up to one deflection from the exact surface.
pub const PROBE_CLEARANCE_DEFLECTIONS: f64 = 2.5;
/// Surface samples per body (each gives an inside and an outside probe).
pub const SURFACE_SAMPLES: usize = 48;
/// Uniform volume probes in the union bounding box.
pub const VOLUME_PROBES: usize = 32;
/// Relative volume difference below which the bodies agree without a
/// second reading (rounding of one exact reading).
pub const VOLUME_EXACT_REL: f64 = 1e-12;
/// Relative floor of the agreement band after refinement: the measured
/// drift between two deflections plus this, for quadrature rounding.
pub const VOLUME_AGREE_REL: f64 = 1e-10;
/// Relative floor of a decided volume difference.
pub const VOLUME_DIFFER_REL: f64 = 1e-5;
/// Multiple of the measured refinement drift that a decided volume
/// difference must also exceed.
pub const VOLUME_DRIFT_FACTOR: f64 = 10.0;
/// Most surface points of one body measured against the other (every B-rep
/// vertex, then mesh vertices at a fixed stride).
pub const SURFACE_POINTS: usize = 4000;
/// Surface agreement band relative to the part diagonal (plus twice the
/// largest vertex or edge tolerance of either body).
pub const SURFACE_AGREE_REL: f64 = 1e-7;
/// Decided surface difference relative to the part diagonal.
///
/// Four times the largest entity tolerance is added. The smallest feature
/// the generator can open (a corner 1/(8r) beyond a circle on the 1/4 grid)
/// is above it.
pub const SURFACE_DIFFER_REL: f64 = 1e-6;

/// A case verdict.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Verdict {
    /// The edit builds and matches its twin.
    Pass,
    /// The twin builds and the edit refuses (not typed `limit`).
    Gap,
    /// The twin builds, the edit refuses typed `limit`, and the twin shows
    /// no topology change that would make the limit real.
    MislabelledLimit,
    /// The edit refuses and the twin proves the result impossible.
    Limit,
    /// The edit builds a body that differs from its twin, or is invalid. P0.
    Wrong,
    /// The twin failed, the case timed out, or a comparison was undecided.
    Inconclusive,
    /// The recipe could not be set up (construction before the first direct
    /// edit failed, or a selector found nothing). Not counted in any rate.
    Skipped,
}

impl Verdict {
    /// Every verdict, in ledger order.
    pub const ALL: [Self; 7] = [
        Self::Pass,
        Self::Gap,
        Self::MislabelledLimit,
        Self::Limit,
        Self::Wrong,
        Self::Inconclusive,
        Self::Skipped,
    ];

    /// Stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Pass => "pass",
            Self::Gap => "gap",
            Self::MislabelledLimit => "mislabelled_limit",
            Self::Limit => "limit",
            Self::Wrong => "wrong",
            Self::Inconclusive => "inconclusive",
            Self::Skipped => "skipped",
        }
    }

    /// Whether the shrinker reduces cases with this verdict.
    #[must_use]
    pub const fn shrinks(self) -> bool {
        matches!(self, Self::Gap | Self::MislabelledLimit | Self::Wrong)
    }
}

/// A typed kernel refusal.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Refusal {
    /// `limit`, `unproven`, `unsupported` or `invalid_input`.
    pub kind: String,
    /// Stable error code.
    pub code: String,
    /// Named cause or normalized reason, if the error carries one.
    pub cause: Option<String>,
    /// The error's message.
    pub message: String,
}

/// The step name a gap carries when the finished part fails to go through
/// STEP (`block-boss-step`).
pub const STEP_ROUND_TRIP: &str = "step-round-trip";

/// What the twin did.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TwinStatus {
    /// Built, valid and watertight.
    Built,
    /// The parameters admit no valid solid (`reason`), or a blend refused
    /// with a typed limit.
    Impossible,
    /// Failed for another reason, or built a body that does not verify.
    Failed,
    /// Not needed (the case stopped earlier).
    NotRun,
}

/// The measured comparison of an edited body with its twin.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Comparison {
    /// Edited body volume.
    pub volume_edit: Option<f64>,
    /// Twin volume.
    pub volume_twin: Option<f64>,
    /// `|ΔV| / V̄`.
    pub volume_rel_diff: Option<f64>,
    /// Refinement drift `|V(d) − V(d/4)|` summed over both bodies, when the
    /// first reading was not decisive.
    pub volume_drift: Option<f64>,
    /// Largest bounding-box coordinate difference.
    pub bbox_max_diff: Option<f64>,
    /// Mesh deflection used for meshes and probes.
    pub deflection: f64,
    /// Probes compared.
    pub probes: usize,
    /// Probes where the bodies' material differs (both classifiers agree).
    pub probe_mismatch: usize,
    /// Probes skipped: too near a boundary or classifiers disagreed.
    pub probe_skipped: usize,
    /// Largest exact distance from a surface point of the edited body to the
    /// twin's boundary.
    pub surface_gap_edit: Option<f64>,
    /// Largest exact distance from a surface point of the twin to the edited
    /// body's boundary.
    pub surface_gap_twin: Option<f64>,
    /// Surface points measured, both directions.
    pub surface_points: usize,
    /// Surface points the distance query could not measure.
    pub surface_unmeasured: usize,
    /// The surface agreement and difference bands used (from the kernel's
    /// linear tolerance, never an entity's).
    pub surface_bands: Option<[f64; 2]>,
    /// The difference band widened by the loosest entity tolerance of either
    /// body: a gap between the difference band and this is undecided.
    #[serde(default)]
    pub surface_loose_band: Option<f64>,
    /// Points on the edited body farthest from the twin's boundary
    /// (`[x, y, z, gap]`, largest first, at most three).
    #[serde(default)]
    pub surface_witnesses_edit: Vec<[f64; 4]>,
    /// Points on the twin farthest from the edited body's boundary.
    #[serde(default)]
    pub surface_witnesses_twin: Vec<[f64; 4]>,
    /// Face census of the edited body by surface type.
    pub census_edit: BTreeMap<String, usize>,
    /// Face census of the twin.
    pub census_twin: BTreeMap<String, usize>,
    /// Whether the censuses agree (informational; never decides a verdict).
    pub census_match: bool,
    /// Validation errors on the edited body.
    pub edit_validation_errors: Option<usize>,
    /// Whether the edited body's mesh is closed and manifold.
    pub edit_watertight: Option<bool>,
}

/// One evaluated case.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseRow {
    /// Part family.
    pub family: String,
    /// Generator seed, for generated cases.
    pub seed: Option<u64>,
    /// Ladder rung, for generated cases.
    pub case: Option<usize>,
    /// Edit under test (`boss_radius`, `move_face`, `blend_radius`).
    pub edit: String,
    /// Verdict.
    pub verdict: Verdict,
    /// Why, for every verdict but `pass`.
    pub reason: Option<String>,
    /// Index of the step that decided the case in the recipe's plan.
    pub step: Option<usize>,
    /// That step's operation.
    pub step_op: Option<String>,
    /// The refusal, when a step refused.
    pub refusal: Option<Refusal>,
    /// Resolution supplied after a typed, byte-atomic ambiguous rim refusal.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rim_resolution: Option<String>,
    /// Twin outcome.
    pub twin: TwinStatus,
    /// Twin outcome detail.
    pub twin_reason: Option<String>,
    /// Whether the twin's topology census (faces, edges, vertices) changes
    /// across the refused step; read only for limit refusals.
    pub topology_change: Option<bool>,
    /// Measured comparison, when both sides built.
    pub comparison: Option<Comparison>,
    /// Kernel time of the edit under test (all its calls), milliseconds.
    pub edit_ms: Option<f64>,
    /// Kernel time of the prior direct edits, milliseconds.
    pub prior_edit_ms: f64,
    /// Wall time of the whole case, milliseconds.
    pub total_ms: f64,
    /// The recipe, for reproduction.
    pub recipe: Recipe,
}

impl CaseRow {
    /// The ledger class of every verdict but `pass`. Refusal verdicts are
    /// `verdict|step_op|kind|code|cause`; the others are
    /// `verdict|step_op|reason`, with every timeout one `timeout` class and
    /// every worker failure one `crash` class.
    #[must_use]
    pub fn class(&self) -> Option<String> {
        let step = self.step_op.as_deref().unwrap_or("-");
        match (self.verdict, &self.refusal) {
            (Verdict::Pass, _) => None,
            (Verdict::Gap | Verdict::MislabelledLimit | Verdict::Limit, Some(refusal)) => {
                Some(format!(
                    "{}|{step}|{}|{}|{}",
                    self.verdict.name(),
                    refusal.kind,
                    refusal.code,
                    refusal.cause.as_deref().unwrap_or("-")
                ))
            }
            _ => Some(format!(
                "{}|{step}|{}",
                self.verdict.name(),
                self.failure_label()
            )),
        }
    }

    /// Whether the worker ran out of time.
    #[must_use]
    pub fn is_timeout(&self) -> bool {
        self.reason
            .as_deref()
            .is_some_and(|reason| reason.starts_with(TIMEOUT_REASON))
    }

    /// Whether the worker crashed, could not start or wrote no valid row.
    #[must_use]
    pub fn is_crash(&self) -> bool {
        self.reason.as_deref().is_some_and(|reason| {
            CRASH_REASONS
                .iter()
                .any(|prefix| reason.starts_with(prefix))
        })
    }

    fn failure_label(&self) -> String {
        if self.is_timeout() {
            "timeout".to_owned()
        } else if self.is_crash() {
            "crash".to_owned()
        } else {
            self.reason
                .as_deref()
                .map_or_else(|| "-".to_owned(), normalize_reason)
        }
    }
}

/// Reason prefix of a case that ran out of time.
pub const TIMEOUT_REASON: &str = "timeout";
/// Reason prefixes of a worker that crashed, could not start or wrote no
/// valid row.
pub const CRASH_REASONS: [&str; 3] = [
    "worker_crashed",
    "worker_output_invalid",
    "worker_spawn_failed",
];

/// Collapse a free-text reason to a stable class label: numbers and
/// entity ids become `#`, whitespace collapses, length is bounded.
#[must_use]
pub fn normalize_reason(reason: &str) -> String {
    let mut out = String::new();
    let mut in_number = false;
    for ch in reason.chars() {
        let numeric =
            ch.is_ascii_digit() || (in_number && matches!(ch, '.' | 'e' | 'E' | '-' | '+'));
        if numeric {
            if !in_number {
                out.push('#');
                in_number = true;
            }
            continue;
        }
        in_number = false;
        if ch.is_whitespace() {
            if !out.ends_with(' ') {
                out.push(' ');
            }
        } else if ch.is_ascii_graphic() {
            out.push(ch);
        }
    }
    let trimmed = out.trim();
    let mut label: String = trimmed.chars().take(96).collect();
    if label.len() < trimmed.len() {
        label.push('~');
    }
    label
}

/// Classify a kernel error into a refusal record. Codes follow
/// `remus-io`'s `replay_edit` example so the two tools agree.
#[must_use]
pub fn refusal_of(error: &OperationsError, step: &Step) -> Refusal {
    use remus_operations::OffsetError;
    use remus_operations::blend_cluster::BlendClusterError;
    let (code, cause): (String, Option<String>) = match error {
        OperationsError::Offset(OffsetError::UnsupportedMoveFace { cause, .. }) => {
            ("unsupported_move_face".into(), Some(cause.code().into()))
        }
        OperationsError::Offset(OffsetError::TopologyChange { reason, .. }) => {
            ("topology_change".into(), Some(normalize_reason(reason)))
        }
        OperationsError::BlendCluster(error) => {
            let cause = if let BlendClusterError::DiameterUnbuildable { cause, .. } = error {
                Some(cause.code().into())
            } else {
                None
            };
            (error.code().into(), cause)
        }
        OperationsError::ResizeBlend(error) => (error.code().into(), None),
        OperationsError::AmbiguousRimChamfer(_) => ("ambiguous_rim_chamfer".into(), None),
        OperationsError::InvalidInput { reason } | OperationsError::EditRefused { reason, .. } => {
            ("invalid_argument".into(), Some(normalize_reason(reason)))
        }
        OperationsError::ExactOnlyUnattainable { .. } => ("exact_only_unattainable".into(), None),
        _ => match step {
            Step::Edit(crate::recipe::Edit::BlendRadius { .. }) => (
                remus_operations::resize_blend::resize_blend_failure_code(error).into(),
                None,
            ),
            Step::Blend { .. } => (
                remus_operations::blend_ops::blend_failure_code(error).into(),
                None,
            ),
            _ => (
                "operation_failed".into(),
                Some(normalize_reason(&error.to_string())),
            ),
        },
    };
    Refusal {
        kind: error.refusal_kind().code().into(),
        code,
        cause,
        message: error.to_string(),
    }
}

/// A verified body: validation, a watertight mesh, volume and census.
struct Measured {
    validation_errors: usize,
    watertight: bool,
    soup: Soup,
    volume: f64,
    census: BTreeMap<String, usize>,
}

fn census(topo: &Topology, solid: SolidId) -> Result<BTreeMap<String, usize>, OperationsError> {
    let mut census = BTreeMap::new();
    for face in solid_faces(topo, solid)? {
        *census
            .entry(topo.face(face)?.surface().type_tag().to_owned())
            .or_insert(0) += 1;
    }
    Ok(census)
}

fn measure(topo: &Topology, solid: SolidId, deflection: f64) -> Result<Measured, OperationsError> {
    let validation_errors = validate_solid(topo, solid)?.error_count();
    let mesh = tessellate_solid(topo, solid, deflection)?;
    let watertight = boundary_edge_count(&mesh) == 0 && non_manifold_edge_count(&mesh) == 0;
    let volume = solid_volume(topo, solid, deflection)?;
    Ok(Measured {
        validation_errors,
        watertight,
        soup: Soup::from_mesh(&mesh),
        volume,
        census: census(topo, solid)?,
    })
}

/// How the material probes came out.
#[derive(Debug, Default)]
struct ProbeTally {
    compared: usize,
    mismatched: Vec<[f64; 3]>,
    skipped: usize,
}

fn classify(
    prepared: &PreparedSolid<'_>,
    soup: &Soup,
    point: [f64; 3],
    clearance: f64,
) -> Option<bool> {
    if soup.distance(point) < clearance {
        return None;
    }
    let by_mesh = soup.winding(point) > 0.5;
    let by_rays = match prepared
        .classify_point(
            Point3::new(point[0], point[1], point[2]),
            &ClassifyOptions::default(),
        )
        .ok()?
    {
        PointClassification::Inside => true,
        PointClassification::Outside => false,
        PointClassification::OnBoundary => return None,
    };
    // The mesh winding number and the exact ray caster must agree before a
    // probe counts; either one alone has known failure modes.
    (by_mesh == by_rays).then_some(by_rays)
}

#[allow(clippy::too_many_arguments)]
fn probe(
    edit_topo: &Topology,
    edit_solid: SolidId,
    edit: &Measured,
    twin_topo: &Topology,
    twin_solid: SolidId,
    twin: &Measured,
    deflection: f64,
    seed: u64,
) -> Result<ProbeTally, remus_check::CheckError> {
    let edit_prepared = PreparedSolid::prepare(edit_topo, edit_solid)?;
    let twin_prepared = PreparedSolid::prepare(twin_topo, twin_solid)?;
    let mut rng = SplitMix64::keyed(seed, "probes");
    let step = PROBE_OFFSET_DEFLECTIONS * deflection;
    let clearance = PROBE_CLEARANCE_DEFLECTIONS * deflection;
    let mut points = Vec::new();
    for soup in [&edit.soup, &twin.soup] {
        for (p, n) in soup.sample(&mut rng, SURFACE_SAMPLES) {
            points.push(offset(p, n, step));
            points.push(offset(p, n, -step));
        }
    }
    if let (Some((a_lo, a_hi)), Some((b_lo, b_hi))) = (edit.soup.bounds(), twin.soup.bounds()) {
        for _ in 0..VOLUME_PROBES {
            let mut p = [0.0; 3];
            for axis in 0..3 {
                let lo = a_lo[axis].min(b_lo[axis]);
                let hi = a_hi[axis].max(b_hi[axis]);
                let pad = 0.05 * (hi - lo);
                p[axis] = rng.range(lo - pad, hi + pad);
            }
            points.push(p);
        }
    }
    let mut tally = ProbeTally::default();
    for p in points {
        match (
            classify(&edit_prepared, &edit.soup, p, clearance),
            classify(&twin_prepared, &twin.soup, p, clearance),
        ) {
            (Some(a), Some(b)) => {
                tally.compared += 1;
                if a != b {
                    tally.mismatched.push(p);
                }
            }
            _ => tally.skipped += 1,
        }
    }
    Ok(tally)
}

#[derive(Debug)]
enum EditFailure {
    Step(BuildFailure),
    Snapshot(SnapshotError),
    AmbiguousRimMutatedArena(OperationsError),
}

/// Everything the edited side produced.
struct EditOutcome {
    /// `Ok(body)` when every step built; `Err((step, failure))` otherwise.
    result: Result<Body, (usize, EditFailure)>,
    edit_ms: Option<f64>,
    prior_edit_ms: f64,
    rim_resolution: Option<AmbiguousRimResolution>,
}

/// In this family the box and cylinder, axis-aligned offsets and rounds
/// contribute no draft. An ambiguous chamfer-shaped band can be read as a
/// chamfer if the recipe built a chamfer. There is no draft or taper feature
/// in this recipe grammar.
fn rim_intent(recipe: &Recipe) -> Option<AmbiguousRimResolution> {
    recipe
        .features
        .iter()
        .any(|feature| matches!(feature, Feature::Chamfer { .. }))
        .then_some(AmbiguousRimResolution::TreatAsChamfer)
}

fn arena_bytes(topo: &Topology) -> Result<Vec<u8>, EditFailure> {
    write_snapshot(topo, "edit-qualify", &[], ImportLimits::default())
        .map_err(EditFailure::Snapshot)
}

fn apply_final_move(
    topo: &mut Topology,
    body: &mut Body,
    step: &Step,
    radii: &BTreeMap<usize, (Target, f64)>,
    intent: Option<AmbiguousRimResolution>,
    supplied: &mut Option<AmbiguousRimResolution>,
) -> Result<StepRun, EditFailure> {
    let before = arena_bytes(topo)?;
    let started = Instant::now();
    let error = match with_move_options(MoveFacesOptions::default(), || {
        apply_step(topo, body, step, radii)
    }) {
        Err(BuildFailure::Kernel(error @ OperationsError::AmbiguousRimChamfer(_))) => error,
        result => return result.map_err(EditFailure::Step),
    };
    let default_ms = started.elapsed().as_secs_f64() * 1000.0;
    if arena_bytes(topo)? != before {
        return Err(EditFailure::AmbiguousRimMutatedArena(error));
    }
    let Some(resolution) = intent else {
        return Err(EditFailure::Step(BuildFailure::Kernel(error)));
    };
    *supplied = Some(resolution);
    crate::phase("resolve ambiguous rim");
    let options = MoveFacesOptions::default().with_ambiguous_rim(resolution);
    let mut run = with_move_options(options, || apply_step(topo, body, step, radii))
        .map_err(EditFailure::Step)?;
    run.elapsed_ms += default_ms;
    run.calls += 1;
    Ok(run)
}

fn run_edit_side(topo: &mut Topology, recipe: &Recipe) -> EditOutcome {
    let (params, steps) = recipe.plan();
    let mut prior_edit_ms = 0.0;
    let mut rim_resolution = None;
    let mut body = match construct(topo, &params) {
        Ok(solid) => Body { solid, params },
        Err(failure) => {
            return EditOutcome {
                result: Err((usize::MAX, EditFailure::Step(failure))),
                edit_ms: None,
                prior_edit_ms,
                rim_resolution,
            };
        }
    };
    let mut radii = BTreeMap::new();
    let last = steps.len() - 1;
    for (index, step) in steps.iter().enumerate() {
        if index == last && recipe.through_step() {
            crate::phase("step round trip");
            if let Err(failure) = step_round_trip(topo, &mut body) {
                return EditOutcome {
                    result: Err((index, EditFailure::Step(failure))),
                    edit_ms: None,
                    prior_edit_ms,
                    rim_resolution,
                };
            }
        }
        crate::phase(&format!("edit step {index} {}", step.name()));
        let step_started = Instant::now();
        let run = if matches!(step, Step::Edit(Edit::MoveFace { .. })) {
            apply_final_move(
                topo,
                &mut body,
                step,
                &radii,
                rim_intent(recipe),
                &mut rim_resolution,
            )
        } else {
            apply_step(topo, &mut body, step, &radii).map_err(EditFailure::Step)
        };
        match run {
            Ok(run) => {
                if let Step::Blend {
                    feature,
                    target,
                    value,
                    fillet: true,
                } = *step
                {
                    radii.insert(feature, (target, value));
                }
                if index == last {
                    return EditOutcome {
                        result: Ok(body),
                        edit_ms: Some(run.elapsed_ms),
                        prior_edit_ms,
                        rim_resolution,
                    };
                }
                if step.is_direct_edit() {
                    prior_edit_ms += run.elapsed_ms;
                }
            }
            Err(failure) => {
                let elapsed = step_started.elapsed().as_secs_f64() * 1000.0;
                return EditOutcome {
                    result: Err((index, failure)),
                    edit_ms: (index == last).then_some(elapsed),
                    prior_edit_ms,
                    rim_resolution,
                };
            }
        }
    }
    EditOutcome {
        result: Ok(body),
        edit_ms: None,
        prior_edit_ms,
        rim_resolution,
    }
}

/// Build and verify the twin of the first `upto` steps on a fresh arena.
fn twin(recipe: &Recipe, upto: usize) -> (Topology, Result<SolidId, BuildFailure>) {
    let mut topo = Topology::new();
    let (params, blends) = recipe.twin_state(upto);
    let result = build_twin(&mut topo, &params, &blends);
    (topo, result)
}

fn twin_failure(failure: &BuildFailure) -> (TwinStatus, String) {
    match failure {
        BuildFailure::Impossible(reason) => (TwinStatus::Impossible, (*reason).to_owned()),
        BuildFailure::Kernel(error)
            if error.refusal_kind() == remus_operations::RefusalKind::Limit =>
        {
            (
                TwinStatus::Impossible,
                format!("blend_limit: {}", normalize_reason(&error.to_string())),
            )
        }
        BuildFailure::Kernel(error) => (TwinStatus::Failed, normalize_reason(&error.to_string())),
        BuildFailure::Selection(reason) | BuildFailure::Import(reason) => {
            (TwinStatus::Failed, normalize_reason(reason))
        }
    }
}

fn first_direct_edit(recipe: &Recipe) -> usize {
    let (_, steps) = recipe.plan();
    steps
        .iter()
        .position(Step::is_direct_edit)
        .unwrap_or(steps.len() - 1)
}

/// Evaluate one recipe end to end.
#[must_use]
pub fn evaluate(recipe: &Recipe, seed: Option<u64>, case: Option<usize>) -> CaseRow {
    evaluate_with_edit(recipe, seed, case, run_edit_side)
}

#[allow(clippy::too_many_lines)]
fn evaluate_with_edit(
    recipe: &Recipe,
    seed: Option<u64>,
    case: Option<usize>,
    edit: impl FnOnce(&mut Topology, &Recipe) -> EditOutcome,
) -> CaseRow {
    let started = Instant::now();
    let mut row = CaseRow {
        family: recipe.family.clone(),
        seed,
        case,
        edit: recipe.edit.name().to_owned(),
        verdict: Verdict::Skipped,
        reason: None,
        step: None,
        step_op: None,
        refusal: None,
        rim_resolution: None,
        twin: TwinStatus::NotRun,
        twin_reason: None,
        topology_change: None,
        comparison: None,
        edit_ms: None,
        prior_edit_ms: 0.0,
        total_ms: 0.0,
        recipe: recipe.clone(),
    };
    let finish = |mut row: CaseRow| {
        row.total_ms = started.elapsed().as_secs_f64() * 1000.0;
        row
    };
    if let Some(error) = recipe.structural_error() {
        row.reason = Some(format!("invalid_recipe: {error}"));
        return finish(row);
    }
    let (_, steps) = recipe.plan();
    let edit_step = steps.len() - 1;

    crate::phase("edit side");
    let mut edit_topo = Topology::new();
    let outcome = edit(&mut edit_topo, recipe);
    row.edit_ms = outcome.edit_ms;
    row.prior_edit_ms = outcome.prior_edit_ms;
    row.rim_resolution = outcome
        .rim_resolution
        .map(|resolution| resolution.code().to_owned());

    let result = match outcome.result {
        Err((index, EditFailure::AmbiguousRimMutatedArena(error))) => {
            let step = &steps[index];
            row.step = Some(index);
            row.step_op = Some(step.name().to_owned());
            row.refusal = Some(refusal_of(&error, step));
            row.verdict = Verdict::Wrong;
            row.reason = Some("ambiguous_rim_refusal_mutated_arena".into());
            return finish(row);
        }
        Err((index, EditFailure::Snapshot(error))) => {
            row.step = Some(index);
            row.step_op = Some(steps[index].name().to_owned());
            row.verdict = Verdict::Inconclusive;
            row.reason = Some(format!("arena_snapshot_failed: {error}"));
            return finish(row);
        }
        Err((index, EditFailure::Step(failure))) => Err((index, failure)),
        Ok(body) => Ok(body),
    };

    crate::phase("twin");
    let (twin_topo, twin_result) = twin(recipe, steps.len());
    let deflection = recipe.twin_state(steps.len()).0.diagonal() * MESH_DEFLECTION_REL;
    let twin_measured = match &twin_result {
        Ok(solid) => match measure(&twin_topo, *solid, deflection) {
            Ok(measured) if measured.validation_errors == 0 && measured.watertight => {
                row.twin = TwinStatus::Built;
                Some(measured)
            }
            Ok(measured) => {
                row.twin = TwinStatus::Failed;
                row.twin_reason = Some(format!(
                    "twin_unverified: {} validation errors, watertight {}",
                    measured.validation_errors, measured.watertight
                ));
                None
            }
            Err(error) => {
                row.twin = TwinStatus::Failed;
                row.twin_reason = Some(format!(
                    "twin_unmeasured: {}",
                    normalize_reason(&error.to_string())
                ));
                None
            }
        },
        Err(failure) => {
            let (status, reason) = twin_failure(failure);
            row.twin = status;
            row.twin_reason = Some(reason);
            None
        }
    };

    match result {
        Err((index, failure)) => {
            let first_edit = first_direct_edit(recipe);
            if index == usize::MAX || index < first_edit {
                row.verdict = Verdict::Skipped;
                row.step = (index != usize::MAX).then_some(index);
                row.reason = Some(match &failure {
                    BuildFailure::Impossible(reason) => {
                        format!("construction_impossible: {reason}")
                    }
                    BuildFailure::Kernel(error) => format!(
                        "construction_failed: {}",
                        normalize_reason(&error.to_string())
                    ),
                    BuildFailure::Selection(reason) => format!("selection: {reason}"),
                    BuildFailure::Import(reason) => format!("import: {reason}"),
                });
                return finish(row);
            }
            let step = &steps[index];
            row.step = Some(index);
            row.step_op = Some(step.name().to_owned());
            let error = match failure {
                BuildFailure::Kernel(error) => error,
                BuildFailure::Selection(reason) => {
                    row.verdict = Verdict::Skipped;
                    row.reason = Some(format!("selection: {reason}"));
                    return finish(row);
                }
                BuildFailure::Impossible(reason) => {
                    row.verdict = Verdict::Skipped;
                    row.reason = Some(format!("construction_impossible: {reason}"));
                    return finish(row);
                }
                BuildFailure::Import(reason) => {
                    // The part did not survive STEP, so the edit never ran:
                    // an import gap, whatever the edit would have done.
                    row.step_op = Some(STEP_ROUND_TRIP.to_owned());
                    row.verdict = Verdict::Gap;
                    row.reason = Some("step_round_trip_failed".to_owned());
                    row.refusal = Some(Refusal {
                        kind: "import".to_owned(),
                        code: "step_round_trip".to_owned(),
                        cause: Some(normalize_reason(&reason)),
                        message: reason,
                    });
                    return finish(row);
                }
            };
            let refusal = refusal_of(&error, step);
            let limit = refusal.kind == "limit";
            row.refusal = Some(refusal);
            // The twin of the sequence up to and including the refused step.
            let (step_twin_status, step_twin_reason) = if index == edit_step {
                (row.twin.clone(), row.twin_reason.clone())
            } else {
                crate::phase("step twin");
                let (topo, result) = twin(recipe, index + 1);
                match result {
                    Ok(solid) => match measure(&topo, solid, deflection) {
                        Ok(m) if m.validation_errors == 0 && m.watertight => {
                            (TwinStatus::Built, None)
                        }
                        _ => (TwinStatus::Failed, Some("step_twin_unverified".to_owned())),
                    },
                    Err(failure) => {
                        let (status, reason) = twin_failure(&failure);
                        (status, Some(reason))
                    }
                }
            };
            match step_twin_status {
                TwinStatus::Impossible => {
                    row.verdict = Verdict::Limit;
                    row.reason = step_twin_reason;
                }
                TwinStatus::Failed | TwinStatus::NotRun => {
                    row.verdict = Verdict::Inconclusive;
                    row.reason = Some(format!(
                        "twin_failed: {}",
                        step_twin_reason.unwrap_or_default()
                    ));
                }
                TwinStatus::Built if limit => {
                    crate::phase("topology twin");
                    let changed = topology_changes(recipe, index);
                    row.topology_change = changed;
                    match changed {
                        Some(true) => {
                            row.verdict = Verdict::Limit;
                            row.reason = Some("twin_topology_changes".into());
                        }
                        Some(false) => {
                            row.verdict = Verdict::MislabelledLimit;
                            row.reason = Some("twin_same_topology".into());
                        }
                        None => {
                            row.verdict = Verdict::Inconclusive;
                            row.reason = Some("twin_before_step_failed".into());
                        }
                    }
                }
                TwinStatus::Built => {
                    row.verdict = Verdict::Gap;
                    row.reason = Some("twin_builds".into());
                }
            }
            finish(row)
        }
        Ok(body) => {
            row.step = Some(edit_step);
            row.step_op = Some(steps[edit_step].name().to_owned());
            crate::phase("compare");
            let (Ok(twin_solid), Some(twin_measured)) = (&twin_result, twin_measured) else {
                {
                    // The twin built nothing to compare with.
                    let impossible_by_params =
                        matches!(&twin_result, Err(BuildFailure::Impossible(_)));
                    if impossible_by_params {
                        row.verdict = Verdict::Wrong;
                        row.reason = Some(format!(
                            "edit_built_impossible_geometry: {}",
                            row.twin_reason.clone().unwrap_or_default()
                        ));
                    } else {
                        row.verdict = Verdict::Inconclusive;
                        row.reason = Some(format!(
                            "twin_{}: {}",
                            if row.twin == TwinStatus::Impossible {
                                "limit_but_edit_built"
                            } else {
                                "failed"
                            },
                            row.twin_reason.clone().unwrap_or_default()
                        ));
                    }
                    return finish(row);
                }
            };
            let twin_params = recipe.twin_state(steps.len()).0;
            let allowances = if outcome.rim_resolution.is_some() {
                Allowances::default()
            } else {
                allowances(recipe, body.params, twin_params)
            };
            let (verdict, reason, comparison) = compare(
                &edit_topo,
                body.solid,
                &twin_topo,
                *twin_solid,
                &twin_measured,
                deflection,
                seed.unwrap_or(0) ^ (case.unwrap_or(0) as u64).rotate_left(32),
                &allowances,
            );
            row.verdict = verdict;
            row.reason = reason;
            row.comparison = Some(comparison);
            if row.verdict == Verdict::Wrong {
                // A typed limit is also a correct answer when the twin's
                // topology changes across the step; the repro test needs it.
                crate::phase("topology twin");
                row.topology_change = topology_changes(recipe, edit_step);
            }
            finish(row)
        }
    }
}

/// Whether the twin's topology differs across step `index`: its
/// `(faces, edges, vertices)` counts, or its face adjacency graph.
///
/// Counts alone miss a rearrangement: a block corner hidden in the boss
/// wall that comes out of it (a block face moved past the wall, or the boss
/// shrunk off the corner) trades the wall's seam on one side for a second
/// seam on the other and a new corner edge for a lost one, with the same
/// counts. The graph signature sees that the faces meet differently.
fn topology_changes(recipe: &Recipe, index: usize) -> Option<bool> {
    let read = |upto: usize| {
        let (topo, result) = twin(recipe, upto);
        let solid = result.ok()?;
        let counts = solid_entity_counts(&topo, solid).ok()?;
        let graph = adjacency_signature(&topo, solid).ok()?;
        Some((counts, graph))
    };
    let before = read(index)?;
    let after = read(index + 1)?;
    Some(before != after)
}

/// An isomorphism-invariant signature of a solid's face adjacency graph.
///
/// It is the sorted colour multiset after Weisfeiler–Lehman refinement, from
/// each face's surface type and loop sizes (the outer loop's edge count, then
/// the inner loops' in order), along edges labelled by curve type (a seam is
/// an edge from a face to itself). Equal topologies give
/// equal signatures; different signatures prove different topologies.
///
/// # Errors
///
/// A topology lookup of the solid's faces, wires or edges failing.
pub fn adjacency_signature(topo: &Topology, solid: SolidId) -> Result<Vec<u64>, OperationsError> {
    use std::hash::{Hash, Hasher};
    fn hash(value: &impl Hash) -> u64 {
        // Fixed keys: the same signature in every process.
        let mut hasher = std::collections::hash_map::DefaultHasher::new();
        value.hash(&mut hasher);
        hasher.finish()
    }
    let faces = solid_faces(topo, solid)?;
    let mut colours = Vec::with_capacity(faces.len());
    let mut edge_faces: BTreeMap<usize, (&'static str, Vec<usize>)> = BTreeMap::new();
    for (position, &face_id) in faces.iter().enumerate() {
        let face = topo.face(face_id)?;
        let wires: Vec<_> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();
        // The outer loop's size and the inner loops' sizes, sorted: two
        // plates with holes of three and five sides and of four and four
        // meet the same faces the same number of times.
        let mut sizes = Vec::with_capacity(wires.len());
        for &wire in &wires {
            sizes.push(topo.wire(wire)?.edges().len());
        }
        sizes[1..].sort_unstable();
        colours.push(hash(&(face.surface().type_tag(), sizes)));
        for wire in wires {
            for oriented in topo.wire(wire)?.edges() {
                let edge = topo.edge(oriented.edge())?;
                edge_faces
                    .entry(oriented.edge().index())
                    .or_insert_with(|| (edge.curve().type_tag(), Vec::new()))
                    .1
                    .push(position);
            }
        }
    }
    let mut incident: Vec<Vec<(&'static str, usize)>> = vec![Vec::new(); faces.len()];
    for (tag, uses) in edge_faces.values() {
        for (at, &face) in uses.iter().enumerate() {
            for (other_at, &other) in uses.iter().enumerate() {
                if at != other_at {
                    incident[face].push((tag, other));
                }
            }
            if uses.len() == 1 {
                // A free edge: count it, with no neighbour.
                incident[face].push((tag, usize::MAX));
            }
        }
    }
    for _ in 0..4 {
        colours = (0..faces.len())
            .map(|face| {
                let mut around: Vec<(u64, u64)> = incident[face]
                    .iter()
                    .map(|&(tag, other)| (hash(&tag), colours.get(other).copied().unwrap_or(0)))
                    .collect();
                around.sort_unstable();
                hash(&(colours[face], around))
            })
            .collect();
    }
    colours.sort_unstable();
    Ok(colours)
}

/// Where an edited body may legitimately differ from its twin.
#[derive(Debug, Clone, Copy, Default)]
pub struct Allowances {
    /// Prior blends, with the largest radius or setback and both bodies'
    /// parameters. A direct edit may re-solve a blend (as the twin does) or
    /// carry its faces as surfaces and re-limit them (a chamfer plane kept as
    /// a side plane, so its setbacks change); both are correct. Differences
    /// within a blend-sized band of the blend faces are not decisive.
    pub blend: Option<(f64, Params, Params)>,
    /// A face move of a plane the boss wall is tangent to. Moving it inward
    /// either trims the boss with the plane (the B-rep face move) or leaves
    /// the boss whole (the twin's feature reading); both are defensible, so
    /// no difference is decisive.
    pub tangent_move: bool,
}

/// Compare an edited body with a twin built on another arena.
///
/// This is what [`evaluate`] does once both sides have built. A twin that
/// does not verify (validation errors or an open mesh) is reported as
/// inconclusive.
#[must_use]
pub fn compare_solids(
    edit_topo: &Topology,
    edit_solid: SolidId,
    twin_topo: &Topology,
    twin_solid: SolidId,
    deflection: f64,
    seed: u64,
    allowances: &Allowances,
) -> (Verdict, Option<String>, Comparison) {
    match measure(twin_topo, twin_solid, deflection) {
        Ok(twin) if twin.validation_errors == 0 && twin.watertight => compare(
            edit_topo, edit_solid, twin_topo, twin_solid, &twin, deflection, seed, allowances,
        ),
        _ => (
            Verdict::Inconclusive,
            Some("twin_unverified".into()),
            Comparison::default(),
        ),
    }
}

#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn compare(
    edit_topo: &Topology,
    edit_solid: SolidId,
    twin_topo: &Topology,
    twin_solid: SolidId,
    twin: &Measured,
    deflection: f64,
    seed: u64,
    allowances: &Allowances,
) -> (Verdict, Option<String>, Comparison) {
    let mut comparison = Comparison {
        deflection,
        census_twin: twin.census.clone(),
        volume_twin: Some(twin.volume),
        ..Comparison::default()
    };
    let edit = match measure(edit_topo, edit_solid, deflection) {
        Ok(measured) => measured,
        Err(error) => {
            // A body the kernel cannot even measure: report it, but the
            // measurement path, not the edit, may be at fault.
            return (
                Verdict::Inconclusive,
                Some(format!(
                    "edit_unmeasured: {}",
                    normalize_reason(&error.to_string())
                )),
                comparison,
            );
        }
    };
    comparison.edit_validation_errors = Some(edit.validation_errors);
    comparison.edit_watertight = Some(edit.watertight);
    comparison.volume_edit = Some(edit.volume);
    comparison.census_edit = edit.census.clone();
    comparison.census_match = edit.census == twin.census;
    if edit.validation_errors > 0 {
        return (
            Verdict::Wrong,
            Some(format!(
                "edit_invalid: {} validation errors",
                edit.validation_errors
            )),
            comparison,
        );
    }
    if !edit.watertight {
        return (
            Verdict::Inconclusive,
            Some("edit_mesh_open".into()),
            comparison,
        );
    }

    let mean = 0.5 * (edit.volume.abs() + twin.volume.abs());
    let mut diff = (edit.volume - twin.volume).abs();
    comparison.volume_rel_diff = Some(diff / mean.max(f64::MIN_POSITIVE));
    let mut volume_differs = false;
    let mut volume_undecided = false;
    if diff > VOLUME_EXACT_REL * mean {
        // Refine both readings; the drift bounds how far either can move.
        let fine = deflection * 0.25;
        match (
            solid_volume(edit_topo, edit_solid, fine),
            solid_volume(twin_topo, twin_solid, fine),
        ) {
            (Ok(edit_fine), Ok(twin_fine)) => {
                let drift = (edit_fine - edit.volume).abs() + (twin_fine - twin.volume).abs();
                comparison.volume_drift = Some(drift);
                diff = (edit_fine - twin_fine).abs();
                comparison.volume_rel_diff = Some(diff / mean.max(f64::MIN_POSITIVE));
                if diff > VOLUME_DIFFER_REL.mul_add(mean, VOLUME_DRIFT_FACTOR * drift) {
                    volume_differs = true;
                } else if diff > VOLUME_AGREE_REL.mul_add(mean, drift) {
                    volume_undecided = true;
                }
            }
            _ => volume_undecided = true,
        }
    }

    // Mesh vertices lie on the exact surface, so each mesh box is inside the
    // exact box and at most one deflection short of it.
    let diagonal = twin.soup.bounds().map_or(0.0, |(lo, hi)| {
        (hi[0] - lo[0]).hypot(hi[1] - lo[1]).hypot(hi[2] - lo[2])
    });
    let mut bbox_differs = false;
    let mut bbox_undecided = false;
    if let (Some((a_lo, a_hi)), Some((b_lo, b_hi))) = (edit.soup.bounds(), twin.soup.bounds()) {
        let mut worst = 0.0_f64;
        for axis in 0..3 {
            worst = worst
                .max((a_lo[axis] - b_lo[axis]).abs())
                .max((a_hi[axis] - b_hi[axis]).abs());
        }
        comparison.bbox_max_diff = Some(worst);
        if worst > 3.0f64.mul_add(deflection, 1e-7 * diagonal) {
            bbox_differs = true;
        } else if worst > 1e-9f64.mul_add(diagonal, deflection) {
            bbox_undecided = true;
        }
    }

    crate::phase("probes");
    let mismatched = match probe(
        edit_topo, edit_solid, &edit, twin_topo, twin_solid, twin, deflection, seed,
    ) {
        Ok(tally) => {
            comparison.probes = tally.compared;
            comparison.probe_mismatch = tally.mismatched.len();
            comparison.probe_skipped = tally.skipped;
            tally.mismatched
        }
        Err(error) => {
            return (
                Verdict::Inconclusive,
                Some(format!(
                    "probe_failed: {}",
                    normalize_reason(&error.to_string())
                )),
                comparison,
            );
        }
    };

    crate::phase("surface distance");
    // The bands use the kernel's linear tolerance, never an entity's own: one
    // loose vertex or edge must not widen the band for every point (review:
    // a single 0.01 vertex tolerance let a 0.0045 sliver pass). A gap that
    // only a loose entity tolerance could explain is undecided, not passing.
    let agree_band = SURFACE_AGREE_REL.mul_add(diagonal, 2.0 * BASE_TOLERANCE);
    let differ_band = SURFACE_DIFFER_REL.mul_add(diagonal, 4.0 * BASE_TOLERANCE);
    let loose_tol = max_entity_tolerance(edit_topo, edit_solid)
        .max(max_entity_tolerance(twin_topo, twin_solid))
        .max(BASE_TOLERANCE);
    let loose_band = SURFACE_DIFFER_REL.mul_add(diagonal, 4.0 * loose_tol);
    comparison.surface_bands = Some([agree_band, differ_band]);
    comparison.surface_loose_band = Some(loose_band);
    // A nudge well inside the agreement band.
    let nudge = 0.1 * agree_band;
    let gaps = surface_gap(
        edit_topo, edit_solid, &edit.soup, twin_topo, twin_solid, agree_band, nudge,
    )
    .and_then(|forward| {
        surface_gap(
            twin_topo, twin_solid, &twin.soup, edit_topo, edit_solid, agree_band, nudge,
        )
        .map(|backward| (forward, backward))
    });
    let (forward, backward) = match gaps {
        Ok(gaps) => gaps,
        Err(error) => {
            return (
                Verdict::Inconclusive,
                Some(format!(
                    "surface_distance_failed: {}",
                    normalize_reason(&error.to_string())
                )),
                comparison,
            );
        }
    };
    comparison.surface_gap_edit = Some(forward.worst);
    comparison.surface_gap_twin = Some(backward.worst);
    comparison.surface_points = forward.points + backward.points;
    comparison.surface_unmeasured = forward.unmeasured.len() + backward.unmeasured.len();
    // Decided only beyond what any entity's tolerance could explain.
    let surface_off: Vec<[f64; 3]> = forward
        .over
        .iter()
        .chain(&backward.over)
        .filter(|(_, d)| *d > loose_band.max(differ_band))
        .map(|(p, _)| *p)
        .collect();
    let surface_differs = !surface_off.is_empty();
    let surface_undecided = !surface_differs
        && (forward.worst.max(backward.worst) > agree_band
            || !forward.unmeasured.is_empty()
            || !backward.unmeasured.is_empty());
    comparison.surface_witnesses_edit = witnesses(&forward.over);
    comparison.surface_witnesses_twin = witnesses(&backward.over);
    // Two surfaces within `g` of each other bound a volume between them of
    // at most `area × g`: a volume difference that small is what exact
    // readings of such surfaces may differ by (blend faces integrated by
    // different routes), not evidence of different material. Only applied
    // once the surface check itself agrees.
    if volume_undecided && !surface_differs && !surface_undecided {
        let gap = forward.worst.max(backward.worst);
        let area = edit.soup.area().max(twin.soup.area());
        let drift = comparison.volume_drift.unwrap_or(0.0);
        if diff <= area.mul_add(gap, VOLUME_AGREE_REL.mul_add(mean, drift)) {
            volume_undecided = false;
        }
    }

    let mut differences = Vec::new();
    if surface_differs {
        differences.push("surface");
    }
    if volume_differs {
        differences.push("volume");
    }
    if bbox_differs {
        differences.push("bbox");
    }
    if comparison.probe_mismatch > 0 {
        differences.push("material");
    }
    if !differences.is_empty() && allowances.tangent_move {
        return (
            Verdict::Inconclusive,
            Some(format!(
                "allowance_tangent_move: differs {}",
                differences.join(",")
            )),
            comparison,
        );
    }
    if !differences.is_empty()
        && let Some((size, edit_params, twin_params)) = allowances.blend
    {
        crate::phase("blend allowance");
        let band = 2.0f64.mul_add(size, (PROBE_OFFSET_DEFLECTIONS + 1.0) * deflection);
        let edit_blends = blend_faces(edit_topo, edit_solid, &edit_params, deflection);
        let twin_blends = blend_faces(twin_topo, twin_solid, &twin_params, deflection);
        let in_band =
            |p: [f64; 3]| edit_blends.0.distance(p) <= band || twin_blends.0.distance(p) <= band;
        let explained_material = mismatched.iter().chain(&surface_off).all(|&p| in_band(p));
        let explained_volume =
            !volume_differs || diff <= 2.0 * size * edit_blends.1.max(twin_blends.1);
        let explained_bbox = !bbox_differs
            || comparison
                .bbox_max_diff
                .is_some_and(|worst| worst <= 2.0f64.mul_add(size, 3.0 * deflection));
        if explained_material && explained_volume && explained_bbox {
            return (
                Verdict::Inconclusive,
                Some(format!(
                    "allowance_blend: differs {} within the blend band",
                    differences.join(",")
                )),
                comparison,
            );
        }
    }
    if !differences.is_empty() {
        return (
            Verdict::Wrong,
            Some(format!("differs: {}", differences.join(","))),
            comparison,
        );
    }
    if volume_undecided || bbox_undecided || surface_undecided {
        return (
            Verdict::Inconclusive,
            Some(format!(
                "undecided: {}",
                [
                    ("surface", surface_undecided),
                    ("volume", volume_undecided),
                    ("bbox", bbox_undecided),
                ]
                .iter()
                .filter(|(_, undecided)| *undecided)
                .map(|(name, _)| *name)
                .collect::<Vec<_>>()
                .join(",")
            )),
            comparison,
        );
    }
    if comparison.probes == 0 {
        return (
            Verdict::Inconclusive,
            Some("undecided: no probe cleared both boundaries".into()),
            comparison,
        );
    }
    let reason = (!comparison.census_match).then(|| "census_differs".to_owned());
    (Verdict::Pass, reason, comparison)
}

/// Where along each edge's parameter range the surface check samples it.
const EDGE_FRACTIONS: [f64; 3] = [0.25, 0.5, 0.75];

/// The kernel's default linear tolerance, the floor of every surface band.
pub const BASE_TOLERANCE: f64 = 1e-7;

/// The three points farthest off the other body, largest first.
fn witnesses(over: &[([f64; 3], f64)]) -> Vec<[f64; 4]> {
    let mut sorted: Vec<[f64; 4]> = over.iter().map(|(p, d)| [p[0], p[1], p[2], *d]).collect();
    sorted.sort_by(|a, b| b[3].total_cmp(&a[3]));
    sorted.truncate(3);
    sorted
}

/// Largest vertex or edge tolerance of a body.
fn max_entity_tolerance(topo: &Topology, solid: SolidId) -> f64 {
    let mut worst = 0.0_f64;
    if let Ok(vertices) = solid_vertices(topo, solid) {
        for vertex in vertices {
            if let Ok(data) = topo.vertex(vertex) {
                worst = worst.max(data.tolerance());
            }
        }
    }
    if let Ok(edges) = solid_edges(topo, solid) {
        for edge in edges {
            if let Ok(Some(tolerance)) = topo.edge(edge).map(remus_topology::edge::Edge::tolerance)
            {
                worst = worst.max(tolerance);
            }
        }
    }
    worst
}

/// Nudge directions for surface points a query cannot read: none, then
/// three fixed unit vectors.
const NUDGES: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [
        0.577_350_269_189_625_8,
        0.577_350_269_189_625_8,
        0.577_350_269_189_625_8,
    ],
    [
        -0.267_261_241_912_424_4,
        0.534_522_483_824_848_8,
        0.801_783_725_737_273_2,
    ],
    [
        0.872_871_560_943_969_6,
        -0.218_217_890_235_992_4,
        0.436_435_780_471_984_8,
    ],
];

/// How far one body's surface strays from another's boundary.
struct SurfaceGap {
    /// Largest distance found.
    worst: f64,
    /// Points measured.
    points: usize,
    /// Points farther than the agreement band, with their distances.
    over: Vec<([f64; 3], f64)>,
    /// Points the distance query could not measure, even nudged.
    unmeasured: Vec<[f64; 3]>,
}

/// Distance from `p` to the prepared body's boundary. A point on an edge or
/// vertex of that body can make a trim test undecidable; it is then re-read
/// from points nudged by `nudge` along fixed directions, which moves the
/// distance by at most `nudge` (added back, so the reading stays an upper
/// bound of the true distance).
fn point_distance(
    prepared: &PreparedDistanceSolid<'_>,
    scratch: &mut DistanceScratch,
    p: [f64; 3],
    nudge: f64,
) -> Option<f64> {
    NUDGES.iter().enumerate().find_map(|(index, direction)| {
        let q = offset(p, *direction, nudge);
        let moved = if index == 0 { 0.0 } else { nudge };
        prepared
            .query(Point3::new(q[0], q[1], q[2]), scratch)
            .ok()
            .map(|result| result.distance + moved)
    })
}

/// Measure every B-rep vertex of `from`, three exact points on each of its
/// edges, and its mesh vertices at a fixed stride, by exact point-to-solid
/// distance against `to`'s boundary. Mesh
/// vertices lie on the exact surface, so equal bodies read zero up to their
/// tolerances whatever their face splits or meshes.
fn surface_gap(
    from_topo: &Topology,
    from_solid: SolidId,
    from_soup: &Soup,
    to_topo: &Topology,
    to_solid: SolidId,
    band: f64,
    nudge: f64,
) -> Result<SurfaceGap, remus_check::CheckError> {
    let mut seen = std::collections::BTreeSet::new();
    let mut points = Vec::new();
    for vertex in solid_vertices(from_topo, from_solid)? {
        let p = from_topo.vertex(vertex)?.point().0;
        if seen.insert(p.map(f64::to_bits)) {
            points.push(p);
        }
    }
    // Exact points along every edge. A sliver face whose corners all lie on
    // the other body is meshed with only those corners, so its vertices read
    // zero; its edges' interiors do not (review: seed 549, rung 1).
    for edge in solid_edges(from_topo, from_solid)? {
        let data = from_topo.edge(edge)?;
        let start = from_topo.vertex(data.start())?.point();
        let end = from_topo.vertex(data.end())?.point();
        let (t0, t1) = data.domain_with_endpoints(start, end);
        if !(t0.is_finite() && t1.is_finite()) {
            continue;
        }
        for fraction in EDGE_FRACTIONS {
            let t = (t1 - t0).mul_add(fraction, t0);
            let p = data.curve().evaluate_with_endpoints(t, start, end).0;
            if p.iter().all(|x| x.is_finite()) && seen.insert(p.map(f64::to_bits)) {
                points.push(p);
            }
        }
    }
    let mut mesh: Vec<[f64; 3]> = Vec::new();
    for triangle in &from_soup.triangles {
        for &p in triangle {
            if seen.insert(p.map(f64::to_bits)) {
                mesh.push(p);
            }
        }
    }
    let room = SURFACE_POINTS.saturating_sub(points.len()).max(1);
    let stride = mesh.len().div_ceil(room).max(1);
    points.extend(mesh.into_iter().step_by(stride));
    let prepared = PreparedDistanceSolid::prepare(to_topo, to_solid)?;
    let mut scratch = DistanceScratch::new();
    let mut gap = SurfaceGap {
        worst: 0.0,
        points: points.len(),
        over: Vec::new(),
        unmeasured: Vec::new(),
    };
    // The classifier's boundary test confirms points the distance query
    // cannot read; only a positive answer is used, since its curved trims
    // are sampled and a negative one could be wrong.
    let mut boundary: Option<PreparedSolid<'_>> = None;
    for p in points {
        let d = if let Some(d) = point_distance(&prepared, &mut scratch, p, nudge) {
            d
        } else {
            if boundary.is_none() {
                boundary = Some(PreparedSolid::prepare(to_topo, to_solid)?);
            }
            let on_boundary = boundary.as_ref().is_some_and(|solid| {
                NUDGES.iter().enumerate().any(|(index, direction)| {
                    // A nudged point within `band − nudge` puts `p`
                    // within `band`.
                    let q = offset(p, *direction, nudge);
                    let within = if index == 0 { band } else { band - nudge };
                    solid
                        .is_point_on_boundary(Point3::new(q[0], q[1], q[2]), within)
                        .unwrap_or(false)
                })
            });
            if !on_boundary {
                gap.unmeasured.push(p);
                continue;
            }
            band
        };
        gap.worst = gap.worst.max(d);
        if d > band {
            gap.over.push((p, d));
        }
    }
    Ok(gap)
}

/// Faces that are not part of the block-and-boss construction (blend
/// faces), meshed, with their total area.
fn blend_faces(topo: &Topology, solid: SolidId, params: &Params, deflection: f64) -> (Soup, f64) {
    let mut soup = Soup::default();
    let Ok(faces) = solid_faces(topo, solid) else {
        return (soup, 0.0);
    };
    let near = |a: f64, b: f64| (a - b).abs() <= crate::build::SELECT_TOL;
    for face in faces {
        let Ok(data) = topo.face(face) else { continue };
        let base = match data.surface() {
            FaceSurface::Plane { normal, d } => normal.normalize().is_ok_and(|n| {
                let offset = d / normal.length();
                let axis = [n.x(), n.y(), n.z()];
                let on = |i: usize, values: &[f64]| {
                    axis[i].abs() >= 1.0 - 1e-9
                        && values.iter().any(|&v| near(offset.abs(), v.abs()))
                };
                on(0, &[params.x0, params.x1])
                    || on(1, &[params.y0, params.y1])
                    || on(2, &[0.0, params.top, params.h])
            }),
            FaceSurface::Cylinder(cylinder) => {
                let o = cylinder.origin().0;
                near(cylinder.radius(), params.r) && near(o[0], params.cx) && near(o[1], params.cy)
            }
            _ => false,
        };
        if base {
            continue;
        }
        if let Ok(mesh) = remus_operations::tessellate::tessellate(topo, face, deflection) {
            soup.triangles.extend(Soup::from_mesh(&mesh).triangles);
        }
    }
    let area = soup.area();
    (soup, area)
}

/// The allowances a recipe's comparison carries.
fn allowances(recipe: &Recipe, edit_params: Params, twin_params: Params) -> Allowances {
    let size = recipe
        .features
        .iter()
        .filter_map(|feature| match *feature {
            Feature::Fillet { radius, .. } => Some(radius),
            Feature::Chamfer { distance, .. } => Some(distance),
            Feature::Offset { .. } => None,
        })
        .chain(match recipe.edit {
            crate::recipe::Edit::BlendRadius { value, .. } => Some(value),
            _ => None,
        })
        .fold(0.0_f64, f64::max);
    let (mut params, steps) = recipe.plan();
    let mut tangent_move = false;
    for step in &steps {
        match *step {
            Step::Offset { face, distance, .. }
            | Step::Edit(crate::recipe::Edit::MoveFace { face, distance }) => {
                let gap = match face {
                    BlockFace::XMin => params.cx - params.x0,
                    BlockFace::XMax => params.x1 - params.cx,
                    BlockFace::YMin => params.cy - params.y0,
                    BlockFace::YMax => params.y1 - params.cy,
                    BlockFace::ZMax => f64::INFINITY,
                };
                tangent_move |= (gap.abs() - params.r).abs() <= 1e-6;
                params.offset(face, distance);
            }
            Step::Edit(crate::recipe::Edit::BossRadius { value }) => params.r = value,
            _ => {}
        }
    }
    Allowances {
        blend: (size > 0.0).then_some((size, edit_params, twin_params)),
        tangent_move,
    }
}

/// The blend-radius edit's target, for selectors and repro bundles.
#[must_use]
pub fn blend_target(recipe: &Recipe) -> Option<(Target, f64)> {
    let crate::recipe::Edit::BlendRadius { feature, .. } = recipe.edit else {
        return None;
    };
    match recipe.features.get(feature)? {
        Feature::Fillet { target, radius } => Some((*target, *radius)),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
    use super::*;

    #[test]
    fn reasons_normalize_to_stable_labels() {
        assert_eq!(
            normalize_reason("moved source vertex 17 misses its support surface by 3.2e-5"),
            "moved source vertex # misses its support surface by #"
        );
        assert_eq!(
            normalize_reason("move inverts source edge 4: its ends   pass"),
            "move inverts source edge #: its ends pass"
        );
    }
}

#[cfg(test)]
mod rim_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use crate::ledger::{SeedRange, aggregate, markdown};
    use crate::recipe::{BLOCK_BOSS, Block, Boss};

    fn chamfered_block() -> Recipe {
        Recipe {
            family: BLOCK_BOSS.to_owned(),
            block: Block {
                min: [0.0, 0.0],
                size: [40.0, 30.0, 12.0],
            },
            boss: Boss {
                center: [12.0, 12.0],
                radius: 4.0,
                height: 7.0,
            },
            history: false,
            features: vec![Feature::Chamfer {
                target: Target::TopEdgeXMax,
                distance: 1.0,
            }],
            edit: Edit::MoveFace {
                face: BlockFace::ZMax,
                distance: 2.0,
            },
        }
    }

    fn before_move(recipe: &Recipe) -> (Topology, Body) {
        let (params, steps) = recipe.plan();
        let mut topo = Topology::new();
        let solid = construct(&mut topo, &params).unwrap();
        let mut body = Body { solid, params };
        apply_step(&mut topo, &mut body, &steps[0], &BTreeMap::new()).unwrap();
        (topo, body)
    }

    #[test]
    fn implied_chamfer_retries_and_matches_the_twin() {
        let row = evaluate(&chamfered_block(), Some(0), Some(0));
        assert_eq!(row.verdict, Verdict::Pass, "{row:?}");
        assert_eq!(row.rim_resolution.as_deref(), Some("chamfer"));
        assert!(row.refusal.is_none());
        let ledger = aggregate(&[row], BLOCK_BOSS, SeedRange { start: 0, end: 1 }, 1, 0.0);
        assert_eq!(ledger.rim_resolutions["chamfer"]["pass"], 1);
        assert!(markdown(&ledger).contains("| `chamfer` | `pass` | 1 |"));
    }

    #[test]
    fn a_retried_build_with_the_wrong_setback_is_wrong() {
        let recipe = chamfered_block();
        let row = evaluate_with_edit(&recipe, None, None, |topo, recipe| {
            let mut wrong = recipe.clone();
            wrong.features[0] = Feature::Chamfer {
                target: Target::TopEdgeXMax,
                distance: 1.5,
            };
            let outcome = run_edit_side(topo, &wrong);
            assert!(outcome.result.is_ok());
            assert_eq!(
                outcome.rim_resolution,
                Some(AmbiguousRimResolution::TreatAsChamfer)
            );
            outcome
        });
        assert_eq!(row.rim_resolution.as_deref(), Some("chamfer"));
        assert_eq!(row.twin, TwinStatus::Built);
        assert_eq!(row.verdict, Verdict::Wrong, "{row:?}");
        assert!(row.reason.as_deref().unwrap().starts_with("differs:"));
    }

    #[test]
    fn a_mutating_ambiguous_rim_refusal_is_wrong() {
        let recipe = chamfered_block();
        let row = evaluate_with_edit(&recipe, None, None, |topo, recipe| {
            let (source, mut body) = before_move(recipe);
            *topo = source;
            let step = Step::Edit(recipe.edit);
            let Err(BuildFailure::Kernel(error @ OperationsError::AmbiguousRimChamfer(_))) =
                apply_step(topo, &mut body, &step, &BTreeMap::new())
            else {
                unreachable!("the default move must refuse with an ambiguous rim")
            };
            EditOutcome {
                result: Err((1, EditFailure::AmbiguousRimMutatedArena(error))),
                edit_ms: None,
                prior_edit_ms: 0.0,
                rim_resolution: None,
            }
        });
        assert_eq!(row.verdict, Verdict::Wrong, "{row:?}");
        assert_eq!(
            row.reason.as_deref(),
            Some("ambiguous_rim_refusal_mutated_arena")
        );
        assert_eq!(row.refusal.unwrap().code, "ambiguous_rim_chamfer");
        assert_eq!(row.twin, TwinStatus::NotRun);
    }

    #[test]
    fn an_ambiguous_band_without_recipe_intent_still_refuses() {
        let mut recipe = chamfered_block();
        let (mut topo, mut body) = before_move(&recipe);
        // Simulate a body whose originating feature is unknown to the caller.
        recipe.features.clear();
        let mut supplied = None;
        let result = apply_final_move(
            &mut topo,
            &mut body,
            &Step::Edit(recipe.edit),
            &BTreeMap::new(),
            rim_intent(&recipe),
            &mut supplied,
        );
        assert!(matches!(
            result,
            Err(EditFailure::Step(BuildFailure::Kernel(
                OperationsError::AmbiguousRimChamfer(_)
            )))
        ));
        assert_eq!(supplied, None);
    }

    #[test]
    fn the_default_typed_refusal_leaves_the_full_arena_byte_identical() {
        let recipe = chamfered_block();
        let (mut topo, mut body) = before_move(&recipe);
        // The construction itself leaves the journal empty, before any move.
        assert!(topo.journal().entries().is_empty());
        let before = arena_bytes(&topo).unwrap();
        let step = Step::Edit(recipe.edit);
        let Err(BuildFailure::Kernel(error)) =
            apply_step(&mut topo, &mut body, &step, &BTreeMap::new())
        else {
            unreachable!("the default move must refuse")
        };
        assert!(matches!(error, OperationsError::AmbiguousRimChamfer(_)));
        assert_eq!(refusal_of(&error, &step).kind, "unproven");
        assert_eq!(arena_bytes(&topo).unwrap(), before);
    }
}
