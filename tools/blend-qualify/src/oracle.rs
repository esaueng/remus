//! The oracle: build the part, select edges, blend, and judge the result
//! against the input without a twin.
//!
//! Every comparison is three-way, as in `tools/edit-qualify`: a quantity
//! agrees when it is within what the measurement resolves, differs when the
//! gap exceeds a provable bound on measurement error, and is undecided in
//! between. Only a decided difference (or an invalid result) is `wrong`; an
//! undecided one is `inconclusive`, never `pass`.
//!
//! A built result must:
//!
//! - pass `validate_solid` and mesh closed and manifold;
//! - leave no selected edge sharp;
//! - change the volume with the sign the selected edges' convexity implies
//!   (a convex edge loses material, a concave one gains it), by the closed
//!   form where one is exact, and by no more than the zone around the
//!   selected edges holds;
//! - be local: outside a zone of a stated multiple of the blend's reach
//!   around the selected edges, every surface point of either body lies on
//!   the other's boundary and material probes agree; inside it, a convex
//!   selection only removes material and a concave one only adds it.

use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;

use remus_check::classify::{ClassifyOptions, PointClassification, prepared::PreparedSolid};
use remus_check::distance::prepared::{DistanceScratch, PreparedDistanceSolid};
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::measure::solid_volume;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{
    face_edges, solid_edges, solid_entity_counts, solid_faces, solid_vertices,
};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use serde::{Deserialize, Serialize};

use crate::build::{
    BuildFailure, Selected, angle, apply_blend, blended_edges, construct, edge_faces, edge_points,
    fractions, normals_at, select,
};
use crate::probe::{Indexed, Soup, offset};
use crate::recipe::{Op, Recipe};
use crate::rng::SplitMix64;

/// Display-mesh deflection relative to the part diagonal.
pub const MESH_DEFLECTION_REL: f64 = 1e-4;
/// Probe offset from a sampled surface point, in mesh deflections.
pub const PROBE_OFFSET_DEFLECTIONS: f64 = 10.0;
/// Probes closer than this many deflections to either mesh are skipped.
pub const PROBE_CLEARANCE_DEFLECTIONS: f64 = 2.5;
/// Surface samples per body (each gives an inside and an outside probe).
pub const SURFACE_SAMPLES: usize = 48;
/// Uniform volume probes in the union bounding box.
pub const VOLUME_PROBES: usize = 32;
/// Most probes placed around the selected edges.
pub const ZONE_PROBES: usize = 240;
/// Relative volume difference below which two readings agree without a
/// second reading (rounding of exact readings).
pub const VOLUME_EXACT_REL: f64 = 1e-12;
/// Relative floor of a volume agreement band after refinement (plus the
/// measured drift).
pub const VOLUME_AGREE_REL: f64 = 1e-10;
/// Relative floor of a decided volume difference.
pub const VOLUME_DIFFER_REL: f64 = 1e-5;
/// Multiple of the refinement drift a decided volume difference must exceed.
pub const VOLUME_DRIFT_FACTOR: f64 = 10.0;
/// Most surface points of one body measured against the other.
pub const SURFACE_POINTS: usize = 4000;
/// Surface agreement band relative to the part diagonal (plus twice the
/// kernel's linear tolerance).
pub const SURFACE_AGREE_REL: f64 = 1e-7;
/// Decided surface difference relative to the part diagonal (plus four
/// times the loosest entity tolerance).
pub const SURFACE_DIFFER_REL: f64 = 1e-6;
/// The kernel's default linear tolerance.
pub const BASE_TOLERANCE: f64 = 1e-7;
/// The zone around the selected edges is this many times the blend's reach
/// (the larger of its size and its largest setback).
pub const ZONE_FACTOR: f64 = 2.0;
/// Segments per selected edge in the polyline the zone is measured from.
pub const ZONE_SEGMENTS: usize = 256;
/// A zone wider than this fraction of the part diagonal leaves locality
/// undecided.
pub const ZONE_MAX_REL: f64 = 0.5;
/// Clearance factors the closed forms require around the edge, in setbacks:
/// along the faces it joins and across its end caps.
pub const CLOSED_FORM_CLEARANCE: [f64; 2] = [1.05, 1.5];

/// A case verdict.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Verdict {
    /// The blend builds and every check agrees.
    Pass,
    /// The blend refuses with a refusal typed `limit`.
    Limit,
    /// The blend refuses for any other reason.
    Gap,
    /// The blend builds a body a check decisively rejects. P0.
    Wrong,
    /// A check was undecided, the result mesh is open, or the worker timed
    /// out or crashed.
    Inconclusive,
    /// The part could not be built or verified, or the selection found
    /// nothing. Not counted.
    Skipped,
}

impl Verdict {
    /// Every verdict, in ledger order.
    pub const ALL: [Self; 6] = [
        Self::Pass,
        Self::Limit,
        Self::Gap,
        Self::Wrong,
        Self::Inconclusive,
        Self::Skipped,
    ];

    /// Stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Pass => "pass",
            Self::Limit => "limit",
            Self::Gap => "gap",
            Self::Wrong => "wrong",
            Self::Inconclusive => "inconclusive",
            Self::Skipped => "skipped",
        }
    }
}

/// A typed kernel refusal.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Refusal {
    /// `limit`, `unproven`, `unsupported` or `invalid_input`.
    pub kind: String,
    /// Stable blend failure code (`blend_failure_code`).
    pub code: String,
    /// The message with numbers replaced by `#`.
    pub cause: String,
    /// The message.
    pub message: String,
}

/// Convexity of a selection, from material probes beside each edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Convexity {
    /// Every edge convex: the blend removes material.
    Convex,
    /// Every edge concave: the blend adds material.
    Concave,
    /// Both, or an edge the probes could not read: no sign is implied.
    Mixed,
}

/// What the checks measured.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Checks {
    /// Mesh deflection.
    pub deflection: f64,
    /// Input volume.
    pub volume_input: Option<f64>,
    /// Result volume.
    pub volume_result: Option<f64>,
    /// Refinement drift of both readings, when refined.
    pub volume_drift: Option<f64>,
    /// The closed-form volume change, when one is exact, and its name.
    pub closed_form: Option<(String, f64)>,
    /// The zone's volume bound.
    pub zone_volume: Option<f64>,
    /// Zone radius around the selected edges.
    pub zone_radius: Option<f64>,
    /// Edges the route rounds: the selection plus, for a fillet, the rest of
    /// each selected edge's G1 ridgeline.
    pub zone_edges: Option<usize>,
    /// Validation errors on the result.
    pub result_validation_errors: Option<usize>,
    /// The first few result validation errors, verbatim.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub result_validation: Vec<String>,
    /// Whether the result mesh is closed and manifold.
    pub result_watertight: Option<bool>,
    /// Selected edges whose every deep sample still lies on the result.
    pub edges_left_sharp: usize,
    /// Probes compared outside the zone, and mismatches.
    pub probes_outside: [usize; 2],
    /// Probes compared inside the zone, and containment violations.
    pub probes_inside: [usize; 2],
    /// Probes skipped (near a boundary, or the classifiers disagreed).
    pub probes_skipped: usize,
    /// Largest distance from a result point outside the zone to the input.
    pub surface_gap_result: Option<f64>,
    /// Largest distance from an input point outside the zone to the result.
    pub surface_gap_input: Option<f64>,
    /// Surface points read outside the zone, both directions, and how many
    /// of them from the other body's mesh (the exact query could not).
    pub surface_points: [usize; 2],
    /// Surface points off their own body by more than the decided band:
    /// a construction defect (an edge curve straying from its faces), read
    /// past by judging each point's excess distance.
    pub surface_self_off: usize,
    /// Agreement and decided bands of the surface check, and the slack a
    /// mesh reading adds to both.
    pub surface_bands: Option<[f64; 3]>,
    /// Points farthest off the other body outside the zone, beyond the
    /// agreement band (`[x, y, z, gap]`, at most three).
    pub surface_witnesses: Vec<[f64; 4]>,
    /// Face census by surface type, input and result.
    pub census: [BTreeMap<String, usize>; 2],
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
    /// `fillet` or `chamfer`.
    pub op: String,
    /// `kind/region` of the selection.
    pub selection: String,
    /// Verdict.
    pub verdict: Verdict,
    /// Why, for every verdict but `pass`.
    pub reason: Option<String>,
    /// The refusal, when the blend refused.
    pub refusal: Option<Refusal>,
    /// Edges selected.
    pub edges: Option<usize>,
    /// Their convexity.
    pub convexity: Option<Convexity>,
    /// The engine that built the result.
    pub engine: Option<String>,
    /// What the checks measured, when the blend built.
    pub checks: Option<Checks>,
    /// Kernel time of the blend, milliseconds.
    pub blend_ms: Option<f64>,
    /// Wall time of the whole case, milliseconds.
    pub total_ms: f64,
    /// The recipe, for reproduction.
    pub recipe: Recipe,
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

impl CaseRow {
    /// An empty row for a recipe, before evaluation.
    #[must_use]
    pub fn new(recipe: &Recipe, seed: Option<u64>, case: Option<usize>) -> Self {
        Self {
            family: recipe.family.clone(),
            seed,
            case,
            op: recipe.op.name().to_owned(),
            selection: recipe.selection.label(),
            verdict: Verdict::Skipped,
            reason: None,
            refusal: None,
            edges: None,
            convexity: None,
            engine: None,
            checks: None,
            blend_ms: None,
            total_ms: 0.0,
            recipe: recipe.clone(),
        }
    }

    /// The ledger class of every verdict but `pass`:
    /// `verdict|family|op|kind|code|cause`. A refusal fills kind, code and
    /// its normalized message; every other verdict has `-|-|reason`, with
    /// every timeout one `timeout` class and every worker failure one
    /// `crash` class.
    #[must_use]
    pub fn class(&self) -> Option<String> {
        if self.verdict == Verdict::Pass {
            return None;
        }
        let head = format!("{}|{}|{}", self.verdict.name(), self.family, self.op);
        Some(match (&self.refusal, self.verdict) {
            (Some(refusal), Verdict::Limit | Verdict::Gap) => {
                format!("{head}|{}|{}|{}", refusal.kind, refusal.code, refusal.cause)
            }
            _ => format!("{head}|-|-|{}", self.failure_label()),
        })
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

/// Collapse a free-text reason to a stable class label: numbers become `#`,
/// whitespace collapses, length is bounded, and `|` (the class separator)
/// becomes `/`.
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
        } else if ch == '|' {
            out.push('/');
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

/// Classify a kernel error into a refusal record.
#[must_use]
pub fn refusal_of(error: &OperationsError) -> Refusal {
    let message = error.to_string();
    Refusal {
        kind: error.refusal_kind().code().into(),
        code: remus_operations::blend_ops::blend_failure_code(error).into(),
        cause: normalize_reason(&message),
        message,
    }
}

/// A verified body: validation, a watertight mesh, volume, counts and census.
pub struct Measured {
    /// Validation errors.
    pub validation_errors: usize,
    /// The first few validation errors, verbatim.
    pub validation: Vec<String>,
    /// Mesh closed and manifold.
    pub watertight: bool,
    /// The mesh.
    pub soup: Soup,
    /// `solid_volume` at the deflection.
    pub volume: f64,
    /// Faces, edges, vertices.
    pub counts: (usize, usize, usize),
    /// Faces by surface type.
    pub census: BTreeMap<String, usize>,
}

/// Validate, mesh and measure a body.
///
/// # Errors
///
/// The kernel's error.
pub fn measure(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
) -> Result<Measured, OperationsError> {
    let report = validate_solid(topo, solid)?;
    let validation_errors = report.error_count();
    let validation = report
        .issues
        .iter()
        .filter(|issue| issue.severity == Severity::Error)
        .take(3)
        .map(|issue| issue.description.clone())
        .collect();
    let mesh = tessellate_solid(topo, solid, deflection)?;
    let watertight = boundary_edge_count(&mesh) == 0 && non_manifold_edge_count(&mesh) == 0;
    let volume = solid_volume(topo, solid, deflection)?;
    let mut census = BTreeMap::new();
    for face in solid_faces(topo, solid)? {
        *census
            .entry(topo.face(face)?.surface().type_tag().to_owned())
            .or_insert(0) += 1;
    }
    Ok(Measured {
        validation_errors,
        validation,
        watertight,
        soup: Soup::from_mesh(&mesh),
        volume,
        counts: solid_entity_counts(topo, solid)?,
        census,
    })
}

// ── Geometry helpers ─────────────────────────────────────────────────

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0].mul_add(b[0], a[1].mul_add(b[1], a[2] * b[2]))
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let length = norm(a);
    (length > 1e-12).then(|| a.map(|x| x / length))
}

fn segment_distance(p: [f64; 3], a: [f64; 3], b: [f64; 3]) -> f64 {
    let ab = sub(b, a);
    let length = dot(ab, ab);
    let t = if length > 0.0 {
        (dot(sub(p, a), ab) / length).clamp(0.0, 1.0)
    } else {
        0.0
    };
    norm(sub(
        p,
        [
            ab[0].mul_add(t, a[0]),
            ab[1].mul_add(t, a[1]),
            ab[2].mul_add(t, a[2]),
        ],
    ))
}

/// Polylines of the selected edges, with a bound on how far the curve
/// strays from them.
struct Polylines {
    lines: Vec<Vec<[f64; 3]>>,
    sag: f64,
}

impl Polylines {
    fn new(topo: &Topology, edges: &[EdgeId]) -> Result<Self, OperationsError> {
        let mut lines = Vec::new();
        let mut sag = 0.0_f64;
        let n = ZONE_SEGMENTS;
        for &edge in edges {
            #[allow(clippy::cast_precision_loss)]
            let mid: Vec<f64> = (0..n).map(|i| (i as f64 + 0.5) / n as f64).collect();
            let points = edge_points(topo, edge, &fractions(n))?;
            let halves = edge_points(topo, edge, &mid)?;
            for (i, h) in halves.iter().enumerate() {
                if let (Some(a), Some(b)) = (points.get(i), points.get(i + 1)) {
                    sag = sag.max(segment_distance(*h, *a, *b));
                }
            }
            lines.push(points);
        }
        Ok(Self { lines, sag })
    }

    /// Distance from `p` to the nearest polyline.
    fn distance(&self, p: [f64; 3]) -> f64 {
        let mut best = f64::INFINITY;
        for line in &self.lines {
            for pair in line.windows(2) {
                best = best.min(segment_distance(p, pair[0], pair[1]));
            }
        }
        best
    }

    fn length(&self) -> f64 {
        self.lines
            .iter()
            .map(|line| line.windows(2).map(|w| norm(sub(w[1], w[0]))).sum::<f64>())
            .sum()
    }
}

// ── Selection analysis on the input ──────────────────────────────────

/// What the oracle knows about the selection before the blend runs.
struct Analysis {
    convexity: Convexity,
    /// Largest setback over the edges' samples.
    setback: f64,
    /// Edge sample points and the depth a correct blend cuts or fills there.
    depths: Vec<(usize, [f64; 3], f64)>,
    /// Zone probes: point and edge index.
    zone_probes: Vec<[f64; 3]>,
    polylines: Polylines,
    open_ends: usize,
    closed_form: Option<(String, f64)>,
    /// Edges the zone covers (the selection and its fillet ridgelines).
    zone_edges: usize,
}

/// Wedge angle (material for convex, air for concave) from the outward
/// normals' angle.
fn wedge(normal_angle: f64) -> f64 {
    std::f64::consts::PI - normal_angle
}

fn setback(op: Op, value: f64, wedge: f64) -> f64 {
    match op {
        Op::Fillet => value / (0.5 * wedge).tan(),
        Op::Chamfer => value,
    }
}

fn depth(op: Op, value: f64, wedge: f64) -> f64 {
    match op {
        Op::Fillet => value * (1.0 / (0.5 * wedge).sin() - 1.0),
        Op::Chamfer => value * (0.5 * wedge).cos(),
    }
}

fn classify_exact(prepared: &PreparedSolid<'_>, p: [f64; 3]) -> Option<bool> {
    match prepared
        .classify_point(Point3::new(p[0], p[1], p[2]), &ClassifyOptions::default())
        .ok()?
    {
        PointClassification::Inside => Some(true),
        PointClassification::Outside => Some(false),
        PointClassification::OnBoundary => None,
    }
}

#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn analyse(
    topo: &Topology,
    solid: SolidId,
    selected: &Selected,
    op: Op,
    value: f64,
    diagonal: f64,
) -> Result<Analysis, OperationsError> {
    let prepared =
        PreparedSolid::prepare(topo, solid).map_err(|error| OperationsError::InvalidInput {
            reason: error.to_string(),
        })?;
    let probe = 1e-3 * diagonal;
    let mut kinds = BTreeSet::new();
    let mut setback_max = 0.0_f64;
    let mut depths = Vec::new();
    let mut zone_probes = Vec::new();
    let mut open_ends = 0;
    for (index, (&edge, &faces)) in selected.edges.iter().zip(&selected.faces).enumerate() {
        let data = topo.edge(edge)?;
        if data.start() != data.end() {
            open_ends += 2;
        }
        // Convexity: the two points off the edge along ±(n₁ − n₂) are air
        // beside a convex edge and material beside a concave one.
        let mut edge_kind = None;
        for p in edge_points(topo, edge, &[0.25, 0.5, 0.75])? {
            let Some((a, b)) = normals_at(topo, faces, p) else {
                continue;
            };
            let Some(d) = unit(sub(a, b)) else { continue };
            let reads = (
                classify_exact(&prepared, offset(p, d, probe)),
                classify_exact(&prepared, offset(p, d, -probe)),
            );
            let kind = match reads {
                (Some(false), Some(false)) => Convexity::Convex,
                (Some(true), Some(true)) => Convexity::Concave,
                _ => Convexity::Mixed,
            };
            edge_kind = match edge_kind {
                None => Some(kind),
                Some(previous) if previous == kind => Some(kind),
                Some(_) => Some(Convexity::Mixed),
            };
        }
        kinds.insert(format!("{:?}", edge_kind.unwrap_or(Convexity::Mixed)));
        let mut edge_setback = value;
        for p in edge_points(topo, edge, &[0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9])? {
            let Some((a, b)) = normals_at(topo, faces, p) else {
                continue;
            };
            let w = wedge(angle(a, b));
            edge_setback = edge_setback.max(setback(op, value, w));
            let deep = depth(op, value, w);
            depths.push((index, p, deep));
            // Probes about the edge within its blend's reach.
            let Some(bisector) = unit([a[0] + b[0], a[1] + b[1], a[2] + b[2]]) else {
                continue;
            };
            let Some(across) = unit(sub(a, b)) else {
                continue;
            };
            let reach = value.max(setback(op, value, w));
            for direction in [a, b, bisector, across] {
                for sign in [1.0, -1.0] {
                    for scale in [0.5, 1.0] {
                        zone_probes.push(offset(p, direction, sign * scale * reach));
                    }
                }
            }
        }
        setback_max = setback_max.max(edge_setback);
    }
    // Spread the zone probes over every edge when there are too many.
    if zone_probes.len() > ZONE_PROBES {
        let stride = zone_probes.len().div_ceil(ZONE_PROBES);
        zone_probes = zone_probes.into_iter().step_by(stride).collect();
    }
    let convexity = match (kinds.len(), kinds.iter().next().map(String::as_str)) {
        (1, Some("Convex")) => Convexity::Convex,
        (1, Some("Concave")) => Convexity::Concave,
        _ => Convexity::Mixed,
    };
    let closed_form = if convexity == Convexity::Convex {
        closed_form(topo, solid, selected, op, value)?
    } else {
        None
    };
    Ok(Analysis {
        convexity,
        setback: setback_max,
        depths,
        zone_probes,
        polylines: Polylines::new(topo, &selected.edges)?,
        zone_edges: selected.edges.len(),
        open_ends,
        closed_form,
    })
}

/// The exact volume change of a blend on one convex edge where the closed
/// form holds, with its name:
///
/// - a straight edge between two planes, each end on a third plane square
///   to the edge (a box edge): the wedge's cross-section `r²(cot(θ/2) −
///   (π − θ)/2)` for a fillet, `d² sin θ / 2` for a chamfer, times the
///   edge's length;
/// - a full circle where a plane square to a cylinder's axis caps it (a
///   pipe or boss rim): the corner's cross-section `(1 − π/4) r²` with its
///   centroid `r(10 − 3π)/(12 − 3π)` in from the corner, or `d²/2` with its
///   centroid `d/3` in, swept round the axis (Pappus).
///
/// Both need the faces clear of other edges within 1.05 setbacks of the
/// edge (1.5 across an end cap), so nothing else touches the blend.
#[allow(clippy::too_many_lines)]
fn closed_form(
    topo: &Topology,
    solid: SolidId,
    selected: &Selected,
    op: Op,
    value: f64,
) -> Result<Option<(String, f64)>, OperationsError> {
    let ([edge], [(f1, f2)]) = (selected.edges.as_slice(), selected.faces.as_slice()) else {
        return Ok(None);
    };
    let adjacency = edge_faces(topo, solid)?;
    let data = topo.edge(*edge)?;
    let p0 = topo.vertex(data.start())?.point().0;
    let p1 = topo.vertex(data.end())?.point().0;
    let samples = fractions(16);
    // Points along every edge of `face` but the selected one and its own
    // seams, excluding edges `skip` says to.
    let others = |face: FaceId,
                  skip: &mut dyn FnMut(EdgeId, &[[f64; 3]]) -> bool|
     -> Result<Vec<[f64; 3]>, OperationsError> {
        let mut out = Vec::new();
        for other in face_edges(topo, face)? {
            if other == *edge || adjacency.get(&other).is_none_or(|faces| faces.len() < 2) {
                continue;
            }
            let points = edge_points(topo, other, &samples)?;
            if !skip(other, &points) {
                out.extend(points);
            }
        }
        Ok(out)
    };
    let surface = |face: FaceId| topo.face(face).map(|data| data.surface().clone());
    let mid = edge_points(topo, *edge, &[0.5])?;
    let Some(&mid) = mid.first() else {
        return Ok(None);
    };
    let Some((na, nb)) = normals_at(topo, (*f1, *f2), mid) else {
        return Ok(None);
    };
    let theta = wedge(angle(na, nb));
    let s = setback(op, value, theta);
    let [along, across] = CLOSED_FORM_CLEARANCE;
    match data.curve() {
        EdgeCurve::Line => {
            if !matches!(surface(*f1)?, FaceSurface::Plane { .. })
                || !matches!(surface(*f2)?, FaceSurface::Plane { .. })
            {
                return Ok(None);
            }
            let length = norm(sub(p1, p0));
            let Some(t) = unit(sub(p1, p0)) else {
                return Ok(None);
            };
            // Each end on exactly one more face: a plane square to the edge.
            let mut caps = Vec::new();
            for (vertex, at) in [(data.start(), p0), (data.end(), p1)] {
                let mut faces = BTreeSet::new();
                for (&other, sides) in &adjacency {
                    let other_data = topo.edge(other)?;
                    if other_data.start() == vertex || other_data.end() == vertex {
                        faces.extend(sides.iter().copied());
                    }
                }
                faces.remove(f1);
                faces.remove(f2);
                let [cap] = faces.into_iter().collect::<Vec<_>>()[..] else {
                    return Ok(None);
                };
                let FaceSurface::Plane { normal, .. } = surface(cap)? else {
                    return Ok(None);
                };
                let Ok(n) = normal.normalize() else {
                    return Ok(None);
                };
                if dot([n.x(), n.y(), n.z()], t).abs() < 1.0 - 1e-9 {
                    return Ok(None);
                }
                caps.push((cap, vertex, at));
            }
            let in_cap = |points: &[[f64; 3]]| {
                [p0, p1].iter().any(|&end| {
                    points
                        .iter()
                        .all(|&q| dot(sub(q, end), t).abs() <= 1e-9 * length.max(1.0))
                })
            };
            for face in [*f1, *f2] {
                // Edges lying in an end cap start at the edge: they must be
                // long enough; every other edge must keep clear of it.
                let mut short = false;
                let points = others(face, &mut |_, points| {
                    if in_cap(points) {
                        let reach = points
                            .iter()
                            .map(|&q| norm(sub(q, p0)).min(norm(sub(q, p1))))
                            .fold(0.0, f64::max);
                        short |= reach < along * s;
                        return true;
                    }
                    false
                })?;
                if short
                    || points
                        .iter()
                        .any(|&q| segment_distance(q, p0, p1) < along * s + 1e-6)
                {
                    return Ok(None);
                }
            }
            for (cap, vertex, at) in caps {
                let points = others(cap, &mut |other, _| {
                    topo.edge(other)
                        .is_ok_and(|e| e.start() == vertex || e.end() == vertex)
                })?;
                if points.iter().any(|&q| norm(sub(q, at)) < across * s + 1e-6) {
                    return Ok(None);
                }
            }
            let area = match op {
                Op::Fillet => {
                    value
                        * value
                        * (1.0 / (0.5 * theta).tan() - 0.5 * (std::f64::consts::PI - theta))
                }
                Op::Chamfer => 0.5 * value * value * theta.sin(),
            };
            Ok(Some(("line_between_planes".into(), -area * length)))
        }
        EdgeCurve::Circle(circle) => {
            if data.start() != data.end() || (theta - std::f64::consts::FRAC_PI_2).abs() > 1e-6 {
                return Ok(None);
            }
            let (plane, wall) = match (surface(*f1)?, surface(*f2)?) {
                (FaceSurface::Plane { .. }, FaceSurface::Cylinder(c)) => (*f1, (*f2, c)),
                (FaceSurface::Cylinder(c), FaceSurface::Plane { .. }) => (*f2, (*f1, c)),
                _ => return Ok(None),
            };
            let (wall, cylinder) = wall;
            let axis = cylinder.axis();
            let axis = [axis.x(), axis.y(), axis.z()];
            let normal = circle.normal();
            let center = circle.center().0;
            let radius = circle.radius();
            let from_axis = {
                let q = sub(center, cylinder.origin().0);
                let along_axis = dot(q, axis);
                norm(sub(q, axis.map(|x| x * along_axis)))
            };
            if dot([normal.x(), normal.y(), normal.z()], axis).abs() < 1.0 - 1e-9
                || (radius - cylinder.radius()).abs() > 1e-9 * radius.max(1.0)
                || from_axis > 1e-9 * radius.max(1.0)
            {
                return Ok(None);
            }
            let to_circle = |q: [f64; 3]| {
                let v = sub(q, center);
                let h = dot(v, axis);
                let rho = norm(sub(v, axis.map(|x| x * h)));
                h.hypot(rho - radius)
            };
            for face in [plane, wall] {
                if others(face, &mut |_, _| false)?
                    .iter()
                    .any(|&q| to_circle(q) < across * s + 1e-6)
                {
                    return Ok(None);
                }
            }
            // The wall's outward normal points away from the axis on an
            // outer wall (material inside the circle), toward it in a bore.
            let Some((n_wall, _)) = normals_at(topo, (wall, plane), mid) else {
                return Ok(None);
            };
            let outward = dot(n_wall, sub(mid, center)) > 0.0;
            let pi = std::f64::consts::PI;
            let (area, centroid) = match op {
                Op::Fillet => (
                    (1.0 - pi / 4.0) * value * value,
                    value * (10.0 - 3.0 * pi) / (12.0 - 3.0 * pi),
                ),
                Op::Chamfer => (0.5 * value * value, value / 3.0),
            };
            let swept = if outward {
                radius - centroid
            } else {
                radius + centroid
            };
            Ok(Some(("circular_rim".into(), -2.0 * pi * swept * area)))
        }
        _ => Ok(None),
    }
}

// ── Evaluation ───────────────────────────────────────────────────────

fn diagonal_of(soup: &Soup) -> f64 {
    soup.bounds().map_or(0.0, |(lo, hi)| {
        (hi[0] - lo[0]).hypot(hi[1] - lo[1]).hypot(hi[2] - lo[2])
    })
}

/// Evaluate one recipe end to end.
#[must_use]
pub fn evaluate(recipe: &Recipe, seed: Option<u64>, case: Option<usize>) -> CaseRow {
    evaluate_with(recipe, seed, case, |topo, solid, edges, recipe| {
        apply_blend(topo, solid, edges, recipe.op, recipe.value)
    })
}

/// [`evaluate`] with the blend call replaced, so tests can hand the oracle
/// a deliberately wrong result.
#[allow(clippy::too_many_lines)]
pub fn evaluate_with(
    recipe: &Recipe,
    seed: Option<u64>,
    case: Option<usize>,
    blend: impl FnOnce(
        &mut Topology,
        SolidId,
        &[EdgeId],
        &Recipe,
    ) -> Result<crate::build::Blended, OperationsError>,
) -> CaseRow {
    let started = Instant::now();
    let mut row = CaseRow::new(recipe, seed, case);
    let finish = |mut row: CaseRow| {
        row.total_ms = started.elapsed().as_secs_f64() * 1000.0;
        row
    };
    if let Some(error) = recipe.structural_error() {
        row.reason = Some(format!("invalid_recipe: {error}"));
        return finish(row);
    }

    crate::phase("construct");
    let mut topo = Topology::new();
    let input = match construct(&mut topo, &recipe.part) {
        Ok(solid) => solid,
        Err(error) => {
            row.reason = Some(format!(
                "construction_failed: {}",
                normalize_reason(&error.to_string())
            ));
            return finish(row);
        }
    };
    // A first mesh to size the deflection, then the verified reading.
    let rough = match tessellate_solid(&topo, input, 0.05) {
        Ok(mesh) => Soup::from_mesh(&mesh),
        Err(error) => {
            row.reason = Some(format!(
                "construction_unmeasured: {}",
                normalize_reason(&error.to_string())
            ));
            return finish(row);
        }
    };
    let diagonal = diagonal_of(&rough);
    let deflection = diagonal * MESH_DEFLECTION_REL;
    crate::phase("measure input");
    let measured_input = match measure(&topo, input, deflection) {
        Ok(m) if m.validation_errors == 0 && m.watertight => m,
        Ok(m) => {
            row.reason = Some(format!(
                "construction_unverified: {} validation errors, watertight {}",
                m.validation_errors, m.watertight
            ));
            return finish(row);
        }
        Err(error) => {
            row.reason = Some(format!(
                "construction_unmeasured: {}",
                normalize_reason(&error.to_string())
            ));
            return finish(row);
        }
    };

    crate::phase("select");
    let selected = match select(&topo, input, recipe) {
        Ok(selected) => selected,
        Err(BuildFailure::Selection(reason)) => {
            row.reason = Some(format!("selection: {reason}"));
            return finish(row);
        }
        Err(BuildFailure::Kernel(error)) => {
            row.reason = Some(format!(
                "selection_failed: {}",
                normalize_reason(&error.to_string())
            ));
            return finish(row);
        }
    };
    row.edges = Some(selected.edges.len());
    // Judge against what the route rounds: the fillet carries a seed along
    // its G1 ridgeline, so the zone and the sharp-edge check cover the chain.
    let zone = match blended_edges(&topo, input, &selected, recipe.op) {
        Ok(zone) => zone,
        Err(error) => {
            row.reason = Some(format!(
                "analysis_failed: {}",
                normalize_reason(&error.to_string())
            ));
            return finish(row);
        }
    };
    let analysis = match analyse(&topo, input, &zone, recipe.op, recipe.value, diagonal) {
        Ok(analysis) => analysis,
        Err(error) => {
            row.reason = Some(format!(
                "analysis_failed: {}",
                normalize_reason(&error.to_string())
            ));
            return finish(row);
        }
    };
    row.convexity = Some(analysis.convexity);

    // The blend may edit shared entities in place: keep an untouched copy
    // of the input for every comparison.
    let input_topo = topo.clone();
    crate::phase("blend");
    let blend_started = Instant::now();
    let result = blend(&mut topo, input, &selected.edges, recipe);
    row.blend_ms = Some(blend_started.elapsed().as_secs_f64() * 1000.0);
    let blended = match result {
        Ok(blended) => blended,
        Err(error) => {
            let refusal = refusal_of(&error);
            row.verdict = if refusal.kind == "limit" {
                Verdict::Limit
            } else {
                Verdict::Gap
            };
            row.reason = Some(refusal.code.clone());
            row.refusal = Some(refusal);
            // A refusal must leave the input as it was.
            crate::phase("input after refusal");
            if let Some(damage) = input_damage(&topo, input, &measured_input, deflection) {
                row.verdict = Verdict::Wrong;
                row.reason = Some(format!("refusal_changed_input: {damage}"));
            }
            return finish(row);
        }
    };
    row.engine = Some(blended.engine.clone());
    if blended.failed > 0 {
        row.verdict = Verdict::Wrong;
        row.reason = Some(format!(
            "partial_blend: {} selected edges failed in a returned result",
            blended.failed
        ));
        return finish(row);
    }

    crate::phase("judge");
    let probe_seed = seed.unwrap_or(0) ^ (case.unwrap_or(0) as u64).rotate_left(32);
    let (verdict, reason, checks) = judge(
        &input_topo,
        input,
        &measured_input,
        &topo,
        blended.solid,
        &analysis,
        recipe,
        deflection,
        diagonal,
        probe_seed,
    );
    row.verdict = verdict;
    row.reason = reason;
    row.checks = Some(checks);
    finish(row)
}

/// How a refused blend changed its input, if it did: counts, validation or
/// volume.
fn input_damage(
    topo: &Topology,
    solid: SolidId,
    before: &Measured,
    deflection: f64,
) -> Option<String> {
    let counts = solid_entity_counts(topo, solid).ok();
    if counts != Some(before.counts) {
        return Some(format!("counts {:?} -> {counts:?}", before.counts));
    }
    let errors = validate_solid(topo, solid).map(|r| r.error_count()).ok();
    if errors != Some(0) {
        return Some(format!("validation errors {errors:?}"));
    }
    let volume = solid_volume(topo, solid, deflection).ok()?;
    let diff = (volume - before.volume).abs();
    (diff > VOLUME_DIFFER_REL * before.volume.abs())
        .then(|| format!("volume {} -> {volume}", before.volume))
}

/// Material at a probe: `Some(inside)` when the probe is clear of the mesh
/// and the mesh's ray parity (three rays, unanimous) and the exact B-rep
/// classifier agree. Either alone has known failure modes.
fn classify(
    prepared: &PreparedSolid<'_>,
    mesh: &Indexed<'_>,
    p: [f64; 3],
    clearance: f64,
) -> Option<bool> {
    if mesh.within(p, clearance) {
        return None;
    }
    let by_mesh = mesh.inside(p)?;
    let by_rays = classify_exact(prepared, p)?;
    (by_mesh == by_rays).then_some(by_rays)
}

/// The result of the checks.
type Judgement = (Verdict, Option<String>, Checks);

#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn judge(
    input_topo: &Topology,
    input: SolidId,
    measured_input: &Measured,
    topo: &Topology,
    result: SolidId,
    analysis: &Analysis,
    recipe: &Recipe,
    deflection: f64,
    diagonal: f64,
    seed: u64,
) -> Judgement {
    let mut checks = Checks {
        deflection,
        volume_input: Some(measured_input.volume),
        closed_form: analysis.closed_form.clone(),
        zone_edges: Some(analysis.zone_edges),
        ..Checks::default()
    };
    checks.census[0].clone_from(&measured_input.census);
    let measured = match measure(topo, result, deflection) {
        Ok(measured) => measured,
        Err(error) => {
            return (
                Verdict::Inconclusive,
                Some(format!(
                    "result_unmeasured: {}",
                    normalize_reason(&error.to_string())
                )),
                checks,
            );
        }
    };
    checks.census[1].clone_from(&measured.census);
    checks.result_validation_errors = Some(measured.validation_errors);
    checks.result_validation.clone_from(&measured.validation);
    checks.result_watertight = Some(measured.watertight);
    checks.volume_result = Some(measured.volume);
    if measured.validation_errors > 0 {
        return (
            Verdict::Wrong,
            Some(format!(
                "result_invalid: {} validation errors",
                measured.validation_errors
            )),
            checks,
        );
    }
    if !measured.watertight {
        return (
            Verdict::Inconclusive,
            Some("result_mesh_open".into()),
            checks,
        );
    }

    let agree_band = SURFACE_AGREE_REL.mul_add(diagonal, 2.0 * BASE_TOLERANCE);
    let differ_band = SURFACE_DIFFER_REL.mul_add(diagonal, 4.0 * BASE_TOLERANCE);
    let loose_tol = max_entity_tolerance(topo, result)
        .max(max_entity_tolerance(input_topo, input))
        .max(BASE_TOLERANCE);
    let loose_band = SURFACE_DIFFER_REL.mul_add(diagonal, 4.0 * loose_tol);
    checks.surface_bands = Some([agree_band, loose_band.max(differ_band), 2.0 * deflection]);
    let nudge = 0.1 * agree_band;
    let mut wrong: Vec<&str> = Vec::new();
    let mut undecided: Vec<&str> = Vec::new();

    // ── Every selected edge is blended ──
    crate::phase("sharp edges");
    let bands = Bands {
        agree: agree_band,
        differ: loose_band.max(differ_band),
        slack: 2.0 * deflection,
    };
    let mut to_result = Reader::new(topo, result, &measured.soup, nudge);
    let mut to_input = Reader::new(input_topo, input, &measured_input.soup, nudge);
    let deep_enough = |d: f64| d > (10.0 * (bands.differ + bands.slack)).max(0.05 * recipe.value);
    let mut per_edge: BTreeMap<usize, (usize, usize)> = BTreeMap::new();
    for &(index, p, deep) in &analysis.depths {
        if !deep_enough(deep) {
            continue;
        }
        let entry = per_edge.entry(index).or_default();
        entry.0 += 1;
        if bands.judge(to_result.read(p), to_input.read(p)) == Agreement::Agrees {
            entry.1 += 1;
        }
    }
    checks.edges_left_sharp = per_edge
        .values()
        .filter(|(deep, on)| *deep > 0 && deep == on)
        .count();
    if checks.edges_left_sharp > 0 {
        wrong.push("edge_left_sharp");
    }

    // ── Volume ──
    crate::phase("volume");
    let mean = measured_input.volume.abs().max(f64::MIN_POSITIVE);
    let mut change = measured.volume - measured_input.volume;
    let expected_sign = match analysis.convexity {
        Convexity::Convex => Some(-1.0),
        Convexity::Concave => Some(1.0),
        Convexity::Mixed => None,
    };
    let zone = ZONE_FACTOR.mul_add(analysis.setback.max(recipe.value), 4.0 * deflection);
    checks.zone_radius = Some(zone);
    let zone_volume = std::f64::consts::PI.mul_add(
        zone * zone * analysis.polylines.length(),
        #[allow(clippy::cast_precision_loss)]
        {
            analysis.open_ends as f64 * 4.0 / 3.0 * std::f64::consts::PI * zone.powi(3)
        },
    );
    checks.zone_volume = Some(zone_volume);
    let closed_gap = |change: f64| {
        analysis
            .closed_form
            .as_ref()
            .map_or(0.0, |(_, expected)| (change - expected).abs())
    };
    let needs_refinement = closed_gap(change) > VOLUME_EXACT_REL * mean
        || expected_sign.is_some_and(|sign: f64| sign * change <= VOLUME_AGREE_REL * mean);
    let mut drift = 0.0;
    if needs_refinement {
        let fine = 0.25 * deflection;
        match (
            solid_volume(input_topo, input, fine),
            solid_volume(topo, result, fine),
        ) {
            (Ok(input_fine), Ok(result_fine)) => {
                drift = (input_fine - measured_input.volume).abs()
                    + (result_fine - measured.volume).abs();
                change = result_fine - input_fine;
                checks.volume_drift = Some(drift);
            }
            _ => undecided.push("volume"),
        }
    }
    let agree = VOLUME_AGREE_REL.mul_add(mean, drift);
    let differ = VOLUME_DIFFER_REL.mul_add(mean, VOLUME_DRIFT_FACTOR * drift);
    if let Some(sign) = expected_sign {
        let signed = sign * change;
        if signed < -differ {
            wrong.push("volume_sign");
        } else if signed <= agree {
            undecided.push("volume_sign");
        }
    }
    if analysis.closed_form.is_some() {
        let gap = closed_gap(change);
        if gap > differ {
            wrong.push("volume_closed_form");
        } else if gap > agree.max(VOLUME_EXACT_REL * mean) {
            undecided.push("volume_closed_form");
        }
    }
    if change.abs() > zone_volume + differ {
        wrong.push("volume_outside_zone");
    } else if change.abs() > zone_volume + agree {
        undecided.push("volume_outside_zone");
    }

    // ── Locality ──
    let polylines = &analysis.polylines;
    let outside = |p: [f64; 3], margin: f64| polylines.distance(p) > zone + polylines.sag + margin;
    if zone > ZONE_MAX_REL * diagonal {
        undecided.push("zone_too_wide");
    } else {
        crate::phase("probes");
        let clearance = PROBE_CLEARANCE_DEFLECTIONS * deflection;
        let step = PROBE_OFFSET_DEFLECTIONS * deflection;
        let (Ok(prepared_in), Ok(prepared_out)) = (
            PreparedSolid::prepare(input_topo, input),
            PreparedSolid::prepare(topo, result),
        ) else {
            return (
                Verdict::Inconclusive,
                Some("classify_prepare_failed".into()),
                checks,
            );
        };
        let mut rng = SplitMix64::keyed(seed, "probes");
        let mut points = analysis.zone_probes.clone();
        for soup in [&measured_input.soup, &measured.soup] {
            for (p, n) in soup.sample(&mut rng, SURFACE_SAMPLES) {
                points.push(offset(p, n, step));
                points.push(offset(p, n, -step));
            }
        }
        if let (Some((a_lo, a_hi)), Some((b_lo, b_hi))) =
            (measured_input.soup.bounds(), measured.soup.bounds())
        {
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
        let (mesh_in, mesh_out) = (measured_input.soup.index(), measured.soup.index());
        let mut mismatch_outside = 0;
        let mut contained_violations = 0;
        for p in points {
            let (Some(before), Some(after)) = (
                classify(&prepared_in, &mesh_in, p, clearance),
                classify(&prepared_out, &mesh_out, p, clearance),
            ) else {
                checks.probes_skipped += 1;
                continue;
            };
            if outside(p, 0.0) {
                checks.probes_outside[0] += 1;
                mismatch_outside += usize::from(before != after);
            } else {
                checks.probes_inside[0] += 1;
                let violates = match analysis.convexity {
                    Convexity::Convex => after && !before,
                    Convexity::Concave => before && !after,
                    Convexity::Mixed => false,
                };
                contained_violations += usize::from(violates);
            }
        }
        checks.probes_outside[1] = mismatch_outside;
        checks.probes_inside[1] = contained_violations;
        if mismatch_outside > 0 {
            wrong.push("material_outside_zone");
        }
        if contained_violations > 0 {
            wrong.push(match analysis.convexity {
                Convexity::Concave => "material_removed_at_concave",
                _ => "material_added_at_convex",
            });
        }
        if checks.probes_outside[0] == 0 {
            undecided.push("no_probe_outside_zone");
        }

        crate::phase("surface distance");
        let gaps = surface_gap(
            topo,
            result,
            &measured.soup,
            &mut to_result,
            &mut to_input,
            bands,
            &outside,
        )
        .and_then(|forward| {
            surface_gap(
                input_topo,
                input,
                &measured_input.soup,
                &mut to_input,
                &mut to_result,
                bands,
                &outside,
            )
            .map(|backward| (forward, backward))
        });
        match gaps {
            Ok((forward, backward)) => {
                checks.surface_gap_result = Some(forward.worst);
                checks.surface_gap_input = Some(backward.worst);
                checks.surface_points = [
                    forward.points[0] + backward.points[0],
                    forward.points[1] + backward.points[1],
                ];
                checks.surface_self_off = forward.self_off + backward.self_off;
                let mut over: Vec<([f64; 3], f64, bool)> =
                    forward.over.iter().chain(&backward.over).copied().collect();
                over.sort_by(|a, b| b.1.total_cmp(&a.1));
                let decided = over.iter().any(|w| w.2);
                let undecided_points = !over.is_empty();
                checks.surface_witnesses = over
                    .iter()
                    .take(3)
                    .map(|(p, d, _)| [p[0], p[1], p[2], *d])
                    .collect();
                if decided {
                    wrong.push("surface_outside_zone");
                } else if undecided_points {
                    undecided.push("surface_outside_zone");
                }
            }
            Err(error) => {
                return (
                    Verdict::Inconclusive,
                    Some(format!(
                        "surface_distance_failed: {}",
                        normalize_reason(&error.to_string())
                    )),
                    checks,
                );
            }
        }
    }

    if !wrong.is_empty() {
        return (
            Verdict::Wrong,
            Some(format!("wrong: {}", wrong.join(","))),
            checks,
        );
    }
    if !undecided.is_empty() {
        return (
            Verdict::Inconclusive,
            Some(format!("undecided: {}", undecided.join(","))),
            checks,
        );
    }
    (Verdict::Pass, None, checks)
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

/// Nudge directions for points a query cannot read: none, then three fixed
/// unit vectors.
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

/// Distance from `p` to the prepared body's boundary, re-read from nudged
/// points (the nudge added back, so the reading stays an upper bound) when
/// a trim test at `p` is undecidable.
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

/// One reading of a point's distance to a body's boundary.
#[derive(Debug, Clone, Copy)]
enum Reading {
    /// From the exact query.
    Exact(f64),
    /// From the body's mesh, when the exact query cannot read the point
    /// (it certifies edge minima only on line and circle carriers, so a
    /// body with an ellipse or a walked edge never reads exactly).
    Mesh(f64),
}

/// How a reading compares with the bands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Agreement {
    Agrees,
    Undecided,
    Differs,
}

/// The surface bands. A mesh reading is within `slack` of the exact
/// distance: mesh vertices lie on the surface and every triangle within
/// one deflection of it; the slack is two deflections.
#[derive(Debug, Clone, Copy)]
struct Bands {
    agree: f64,
    differ: f64,
    slack: f64,
}

impl Bands {
    fn slack(&self, reading: Reading) -> (f64, f64) {
        match reading {
            Reading::Exact(d) => (d, 0.0),
            Reading::Mesh(d) => (d, self.slack),
        }
    }

    /// Judge a point by how much farther it lies from the other body than
    /// from its own (`own`): a point of a body whose edge curve strays from
    /// its faces is off its own boundary too, and that is not the blend's
    /// doing.
    fn judge(&self, other: Reading, own: Reading) -> Agreement {
        let (other, other_slack) = self.slack(other);
        let (own, own_slack) = self.slack(own);
        let distance = (other - own).max(0.0);
        let slack = other_slack + own_slack;
        if distance <= self.agree + slack {
            Agreement::Agrees
        } else if distance > self.differ + slack {
            Agreement::Differs
        } else {
            Agreement::Undecided
        }
    }
}

/// Reads distances to one body: exactly where the query can, else from its
/// mesh.
struct Reader<'a> {
    exact: Option<PreparedDistanceSolid<'a>>,
    scratch: DistanceScratch,
    mesh: Indexed<'a>,
    nudge: f64,
    /// Exact readings that failed and succeeded: after
    /// [`EXACT_GIVE_UP`] failures without a success the body is read from
    /// its mesh alone (the query refuses the whole body, not a point).
    tally: [usize; 2],
}

/// Consecutive failed exact readings, with none succeeding, after which a
/// reader stops trying the exact query.
const EXACT_GIVE_UP: usize = 64;

impl<'a> Reader<'a> {
    fn new(topo: &'a Topology, solid: SolidId, soup: &'a Soup, nudge: f64) -> Self {
        Self {
            exact: PreparedDistanceSolid::prepare(topo, solid).ok(),
            scratch: DistanceScratch::new(),
            mesh: soup.index(),
            nudge,
            tally: [0, 0],
        }
    }

    fn read(&mut self, p: [f64; 3]) -> Reading {
        let trying = self.tally[1] > 0 || self.tally[0] < EXACT_GIVE_UP;
        if trying && let Some(prepared) = &self.exact {
            if let Some(d) = point_distance(prepared, &mut self.scratch, p, self.nudge) {
                self.tally[1] += 1;
                return Reading::Exact(d);
            }
            self.tally[0] += 1;
        }
        Reading::Mesh(self.mesh.distance(p))
    }
}

/// How far one body's surface outside the zone strays from the other's
/// boundary.
struct SurfaceGap {
    /// Largest distance read.
    worst: f64,
    /// Points read, and how many of them from the mesh.
    points: [usize; 2],
    /// Points beyond the agreement band, with their distances and whether
    /// the difference is decided.
    over: Vec<([f64; 3], f64, bool)>,
    /// Points off their own body's boundary beyond the decided band (an
    /// edge curve straying from its faces).
    self_off: usize,
}

/// Read every B-rep vertex of `from`, three exact points on each of its
/// edges and its mesh vertices at a fixed stride, those `outside` the zone
/// only, against `to`'s boundary.
fn surface_gap(
    from_topo: &Topology,
    from_solid: SolidId,
    from_soup: &Soup,
    own: &mut Reader<'_>,
    to: &mut Reader<'_>,
    bands: Bands,
    outside: &dyn Fn([f64; 3], f64) -> bool,
) -> Result<SurfaceGap, OperationsError> {
    let mut seen = BTreeSet::new();
    let mut points = Vec::new();
    // Points within the mesh band of the zone's edge are left out with it.
    let keep = |p: [f64; 3]| outside(p, bands.differ + bands.slack);
    for vertex in solid_vertices(from_topo, from_solid)? {
        let p = from_topo.vertex(vertex)?.point().0;
        if keep(p) && seen.insert(p.map(f64::to_bits)) {
            points.push(p);
        }
    }
    for edge in solid_edges(from_topo, from_solid)? {
        let Ok(along) = edge_points(from_topo, edge, &[0.25, 0.5, 0.75]) else {
            continue;
        };
        for p in along {
            if keep(p) && seen.insert(p.map(f64::to_bits)) {
                points.push(p);
            }
        }
    }
    let mut mesh = Vec::new();
    for triangle in &from_soup.triangles {
        for &p in triangle {
            if seen.insert(p.map(f64::to_bits)) {
                mesh.push(p);
            }
        }
    }
    let room = SURFACE_POINTS.saturating_sub(points.len()).max(1);
    let stride = mesh.len().div_ceil(room).max(1);
    points.extend(mesh.into_iter().step_by(stride).filter(|&p| keep(p)));
    let mut gap = SurfaceGap {
        worst: 0.0,
        points: [points.len(), 0],
        over: Vec::new(),
        self_off: 0,
    };
    for p in points {
        let reading = to.read(p);
        let own_reading = own.read(p);
        let d = match reading {
            Reading::Exact(d) => d,
            Reading::Mesh(d) => {
                gap.points[1] += 1;
                d
            }
        };
        let (self_distance, self_slack) = bands.slack(own_reading);
        if self_distance > bands.differ + self_slack {
            gap.self_off += 1;
        }
        gap.worst = gap.worst.max(d);
        match bands.judge(reading, own_reading) {
            Agreement::Agrees => {}
            Agreement::Undecided => gap.over.push((p, d, false)),
            Agreement::Differs => gap.over.push((p, d, true)),
        }
    }
    Ok(gap)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
    use super::*;

    #[test]
    fn reasons_normalize_to_stable_labels() {
        assert_eq!(
            normalize_reason("blend: unsupported vertex blend at Id(16): 2 stripes | meet"),
            "blend: unsupported vertex blend at Id(#): # stripes / meet"
        );
    }

    #[test]
    fn closed_form_sections_match_the_right_angle() {
        let r: f64 = 2.0;
        let right = std::f64::consts::FRAC_PI_2;
        let fillet = r * r * (1.0 / (0.5 * right).tan() - 0.5 * (std::f64::consts::PI - right));
        assert!((fillet - (1.0 - std::f64::consts::FRAC_PI_4) * r * r).abs() < 1e-12);
        assert!((setback(Op::Fillet, r, right) - r).abs() < 1e-12);
        assert!((depth(Op::Fillet, r, right) - r * (2.0_f64.sqrt() - 1.0)).abs() < 1e-12);
        assert!((depth(Op::Chamfer, r, right) - r / 2.0_f64.sqrt()).abs() < 1e-12);
    }
}
