//! The oracle: build the part, select edges, blend, and judge the result
//! against the input without a twin.
//!
//! Every comparison is three-way, as in `tools/edit-qualify`: a quantity
//! agrees when it is within what the measurement resolves, differs when the
//! gap exceeds a provable bound on measurement error, and is undecided in
//! between. Only a decided difference (or an invalid result) is `wrong`; an
//! undecided one is `inconclusive`, never `pass`.
//!
//! A point's distance to a body is read as a proven interval (see
//! [`Readings`]): mesh slack and local projections bound it but never widen
//! agreement, and a mesh distance alone never decides a difference.
//!
//! A built result must:
//!
//! - pass `validate_solid` and mesh closed and manifold;
//! - leave no selected edge sharp;
//! - pass through the blend's exact cross-section where it has one (a
//!   straight edge between planes, a circle where a plane caps a coaxial
//!   cylinder), so a chamfer cannot pass for a fillet of the same area;
//! - for a chamfer, keep the unselected edges that continue the selection's
//!   G1 chain;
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
use remus_check::distance::point_to_face;
use remus_check::distance::prepared::{DistanceScratch, PreparedDistanceSolid};
use remus_math::traits::ParametricCurve;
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
    BuildFailure, Selected, TANGENT_ANGLE, angle, apply_blend, blended_edges, construct,
    edge_faces, edge_points, fractions, normals_at, select, unselected_continuations,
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
    /// Exact blend-surface points checked, undecided, and off the result.
    pub profile_points: [usize; 3],
    /// Edges whose cross-section is exact but where every station lies too
    /// near another edge to probe it: their profile goes unchecked.
    #[serde(default)]
    pub profile_unsampled: usize,
    /// Points on unselected G1 continuations of a chamfered selection
    /// checked, undecided, and off the result.
    pub continuation_points: [usize; 3],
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
    /// Selected edges with deep samples not all off the result nor all on
    /// it: whether they were blended is unproven.
    #[serde(default)]
    pub edges_sharpness_undecided: usize,
    /// Selected edges with no sample deep enough to judge: whether they
    /// were blended is unchecked.
    #[serde(default)]
    pub edges_unsampled: usize,
    /// Deep stations the classifiers place on the side a correct blend
    /// does not leave them: material beside a convex edge, air beside a
    /// concave one.
    #[serde(default)]
    pub stations_wrong_side: usize,
    /// Result edges that keep a span of a selected edge sharp: along it,
    /// between the input's two faces, where a correct blend cuts deep.
    #[serde(default)]
    pub sharp_spans: usize,
    /// Result edges near a selected edge where a correct blend cuts deep
    /// that cannot be placed on it or off it.
    #[serde(default)]
    pub sharp_spans_undecided: usize,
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

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1].mul_add(b[2], -a[2] * b[1]),
        a[2].mul_add(b[0], -a[0] * b[2]),
        a[0].mul_add(b[1], -a[1] * b[0]),
    ]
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
    /// The largest chord sag over every line.
    sag: f64,
    /// Each line's chord sag: exact for a line or a circle (where the arc's
    /// midpoint is the farthest from its chord), an estimate otherwise.
    sags: Vec<f64>,
}

impl Polylines {
    fn new(topo: &Topology, edges: &[EdgeId]) -> Result<Self, OperationsError> {
        let mut lines = Vec::new();
        let mut sags = Vec::new();
        let n = ZONE_SEGMENTS;
        for &edge in edges {
            #[allow(clippy::cast_precision_loss)]
            let mid: Vec<f64> = (0..n).map(|i| (i as f64 + 0.5) / n as f64).collect();
            let points = edge_points(topo, edge, &fractions(n))?;
            let halves = edge_points(topo, edge, &mid)?;
            let mut sag = 0.0_f64;
            for (i, h) in halves.iter().enumerate() {
                if let (Some(a), Some(b)) = (points.get(i), points.get(i + 1)) {
                    sag = sag.max(segment_distance(*h, *a, *b));
                }
            }
            sags.push(sag);
            lines.push(points);
        }
        let sag = sags.iter().copied().fold(0.0, f64::max);
        Ok(Self { lines, sag, sags })
    }

    /// Distance from `p` to line `index`.
    fn distance_to(&self, index: usize, p: [f64; 3]) -> f64 {
        self.lines.get(index).map_or(f64::INFINITY, |line| {
            line.windows(2)
                .map(|pair| segment_distance(p, pair[0], pair[1]))
                .fold(f64::INFINITY, f64::min)
        })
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
    /// Edge stations: the edge's index, the point, the depth a correct
    /// blend cuts or fills there, and the station's convexity.
    depths: Vec<(usize, [f64; 3], f64, Convexity)>,
    /// The selected edges (with their ridgelines) and their faces.
    edges: Vec<(EdgeId, (FaceId, FaceId))>,
    /// Zone probes: point and edge index.
    zone_probes: Vec<[f64; 3]>,
    polylines: Polylines,
    open_ends: usize,
    closed_form: Option<(String, f64)>,
    /// Edges the zone covers (the selection and its fillet ridgelines).
    zone_edges: usize,
    /// Points of the exact blend surface a correct result passes through,
    /// where its cross-section is exact and undisturbed.
    profile: Vec<[f64; 3]>,
    /// Edges with an exact cross-section that yielded no profile point.
    profile_unsampled: usize,
    /// Points on unselected edges that continue the selection's G1
    /// ridgeline: a chamfer must leave them on its result.
    continuations: Vec<[f64; 3]>,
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
    continuations: &[EdgeId],
    op: Op,
    value: f64,
) -> Result<Analysis, OperationsError> {
    let mut kinds = BTreeSet::new();
    let mut setback_max = 0.0_f64;
    let mut depths = Vec::new();
    let mut zone_probes = Vec::new();
    let mut open_ends = 0;
    let mut profile = Vec::new();
    let mut profile_unsampled = 0;
    for (index, (&edge, &faces)) in selected.edges.iter().zip(&selected.faces).enumerate() {
        let data = topo.edge(edge)?;
        if data.start() != data.end() {
            open_ends += 2;
        }
        // Convexity, station by station, from the exact dihedral sign.
        let stations = station_kinds(topo, edge, faces)?;
        for &(_, kind) in &stations {
            kinds.insert(format!("{kind:?}"));
        }
        if profile_is_exact(topo, edge, faces)?
            && stations.iter().any(|&(_, kind)| kind != Convexity::Mixed)
        {
            let points = profile_points(topo, solid, edge, faces, &stations, op, value)?;
            profile_unsampled += usize::from(points.is_empty());
            profile.extend(points);
        }
        let mut edge_setback = value;
        for &(p, kind) in &stations {
            let Some((a, b)) = normals_at(topo, faces, p) else {
                continue;
            };
            let w = wedge(angle(a, b));
            edge_setback = edge_setback.max(setback(op, value, w));
            let deep = depth(op, value, w);
            depths.push((index, p, deep, kind));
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
        edges: selected
            .edges
            .iter()
            .copied()
            .zip(selected.faces.iter().copied())
            .collect(),
        zone_probes,
        polylines: Polylines::new(topo, &selected.edges)?,
        zone_edges: selected.edges.len(),
        open_ends,
        closed_form,
        profile,
        profile_unsampled,
        continuations: continuations
            .iter()
            .map(|&edge| edge_points(topo, edge, &CONTINUATION_FRACTIONS))
            .collect::<Result<Vec<_>, _>>()?
            .concat(),
    })
}

/// Fractions along an unselected continuation that must stay on a chamfer's
/// result: its interior, not the vertex it shares with the selection.
const CONTINUATION_FRACTIONS: [f64; 7] = [0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875];

/// Fractions along an edge where it is judged: its convexity, the depth a
/// correct blend reaches, and the blend's cross-section.
const STATIONS: [f64; 7] = [0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9];

/// The sine of the dihedral angle below which a station's faces count as
/// tangent and its convexity as undecided (`TANGENT_ANGLE`).
const CREASE_SIN: f64 = 1e-4;

/// Each station of `edge` with its convexity, from the exact dihedral sign.
/// With the faces' outward normals `n_A`, `n_B` and the edge's tangent `t`
/// oriented as face A's loop traverses it (counterclockwise about `n_A`
/// seen from outside), the edge is convex where `(n_A × n_B) · t > 0` and
/// concave where it is negative. A station whose faces are near tangent,
/// or an edge the two faces do not each use once, in opposite senses, is
/// `Mixed`. No probes: a
/// probe's step can pass a nearby wall and read the wrong side.
fn station_kinds(
    topo: &Topology,
    edge: EdgeId,
    faces: (FaceId, FaceId),
) -> Result<Vec<([f64; 3], Convexity)>, OperationsError> {
    let data = topo.edge(edge)?;
    let start = topo.vertex(data.start())?.point();
    let end = topo.vertex(data.end())?.point();
    let (t0, t1) = data.domain_with_endpoints(start, end);
    if !(t0.is_finite() && t1.is_finite()) {
        return Ok(Vec::new());
    }
    // How each face's loops run along the edge, against its outward
    // normal: a loop winds about the surface normal, so a reversed face's
    // runs the other way (`is_forward() != is_reversed()`).
    let uses = |face: FaceId| -> Result<Vec<bool>, OperationsError> {
        let reversed = topo.face(face)?.is_reversed();
        let mut uses = Vec::new();
        for &loop_id in topo.loops_of_face(face).unwrap_or_default() {
            for &coedge in topo.face_loop(loop_id)?.coedges() {
                let coedge = topo.coedge(coedge)?;
                if coedge.edge() == edge {
                    uses.push(coedge.is_forward() != reversed);
                }
            }
        }
        Ok(uses)
    };
    let (uses_a, uses_b) = (uses(faces.0)?, uses(faces.1)?);
    // The tangent is the curve's derivative, along increasing parameter.
    // The edge runs from `t0` to `t1`, which may decrease (a NURBS seam of
    // the tee), and from its start unless `t0` reads its end (a closed
    // edge runs from `t0`).
    let first = data.curve().evaluate_with_endpoints(t0, start, end);
    let from_start = if (first - end).length() < (first - start).length() {
        -1.0
    } else {
        1.0
    };
    let along = from_start * (t1 - t0).signum();
    // A manifold edge runs one way in each face; any other reading of the
    // loops leaves the sense unknown.
    let sense = match (uses_a.as_slice(), uses_b.as_slice()) {
        ([true], [false]) => Some(along),
        ([false], [true]) => Some(-along),
        _ => None,
    };
    let curve = data.curve();
    let at = |t: f64| curve.evaluate_with_endpoints(t, start, end).0;
    let trace: Vec<[f64; 3]> = fractions(16)
        .iter()
        .map(|&f| at((t1 - t0).mul_add(f, t0)))
        .collect();
    let length: f64 = trace.windows(2).map(|w| norm(sub(w[1], w[0]))).sum();
    let step = TANGENT_STEP * (t1 - t0).abs();
    let mut out = Vec::new();
    for &fraction in &STATIONS {
        let t = (t1 - t0).mul_add(fraction, t0);
        let p = at(t);
        if !p.iter().all(|x| x.is_finite()) {
            continue;
        }
        // The tangent is the curve's exact derivative, trusted only where
        // its speed is a real share of the edge's and the chord through the
        // station runs its way: a stationary parameter has no direction,
        // and no unit fallback stands in for one.
        let tangent = derivative(curve, t, start, end).and_then(|d| {
            let chord = sub(at(t + step), at(t - step));
            let fast = norm(d) * (t1 - t0).abs() > SPEED_FLOOR * length;
            let d = unit(d)?;
            (fast && unit(chord).is_some_and(|c| dot(c, d) >= CHORD_COS)).then_some(d)
        });
        let kind = match (sense, normals_at(topo, faces, p), tangent) {
            (Some(sense), Some((a, b)), Some(t)) => {
                let sine = sense * dot(cross(a, b), t);
                if sine > CREASE_SIN {
                    Convexity::Convex
                } else if sine < -CREASE_SIN {
                    Convexity::Concave
                } else {
                    Convexity::Mixed
                }
            }
            _ => Convexity::Mixed,
        };
        out.push((p, kind));
    }
    Ok(out)
}

/// Below this share of the edge's length per unit of its parameter span,
/// a station's derivative is too slow to give the edge a direction.
const SPEED_FLOOR: f64 = 1e-3;

/// The share of the parameter span the chord through a station spans on
/// each side, and the least cosine between it and the derivative.
const TANGENT_STEP: f64 = 1e-3;
const CHORD_COS: f64 = 0.99;

/// The exact first derivative of `curve` at `t`, along increasing
/// parameter: a line's is its chord (its parameter runs over `[0, 1]`);
/// every other curve reports its own, and none is replaced by a unit
/// fallback.
fn derivative(curve: &EdgeCurve, t: f64, start: Point3, end: Point3) -> Option<[f64; 3]> {
    let d = match curve {
        EdgeCurve::Line => end - start,
        EdgeCurve::Circle(c) => ParametricCurve::derivative_pair(c, t)?.0,
        EdgeCurve::Ellipse(e) => ParametricCurve::derivative_pair(e, t)?.0,
        EdgeCurve::Hyperbola(h) => ParametricCurve::derivative_pair(h, t)?.0,
        EdgeCurve::Parabola(p) => ParametricCurve::derivative_pair(p, t)?.0,
        EdgeCurve::NurbsCurve(n) => ParametricCurve::derivative_pair(n, t)?.0,
    };
    let d = [d.x(), d.y(), d.z()];
    d.iter().all(|x| x.is_finite()).then_some(d)
}

/// Whether the blend of `edge` has an exact, constant cross-section in the
/// plane normal to the edge, so its surface can be written down: a straight
/// edge between two planes (a cylinder or a plane strip, by translation),
/// or a circle where a plane square to a coaxial cylinder meets it (a torus
/// or a cone strip, by rotation). Elsewhere (a cylinder cut along a ruling,
/// the tee's saddles) the rolling ball's section is not planar.
fn profile_is_exact(
    topo: &Topology,
    edge: EdgeId,
    faces: (FaceId, FaceId),
) -> Result<bool, OperationsError> {
    let data = topo.edge(edge)?;
    let surface = |face: FaceId| topo.face(face).map(|data| data.surface().clone());
    let (a, b) = (surface(faces.0)?, surface(faces.1)?);
    Ok(match data.curve() {
        EdgeCurve::Line => {
            matches!(a, FaceSurface::Plane { .. }) && matches!(b, FaceSurface::Plane { .. })
        }
        EdgeCurve::Circle(circle) => {
            let (normal, cylinder) = match (&a, &b) {
                (FaceSurface::Plane { normal, .. }, FaceSurface::Cylinder(c))
                | (FaceSurface::Cylinder(c), FaceSurface::Plane { normal, .. }) => (normal, c),
                _ => return Ok(false),
            };
            let axis = cylinder.axis();
            let axis = [axis.x(), axis.y(), axis.z()];
            let Ok(n) = normal.normalize() else {
                return Ok(false);
            };
            let c = circle.normal();
            let center = circle.center().0;
            let radius = circle.radius();
            let from_axis = {
                let q = sub(center, cylinder.origin().0);
                let along = dot(q, axis);
                norm(sub(q, axis.map(|x| x * along)))
            };
            let scale = radius.max(1.0);
            dot([n.x(), n.y(), n.z()], axis).abs() >= 1.0 - 1e-9
                && dot([c.x(), c.y(), c.z()], axis).abs() >= 1.0 - 1e-9
                && (radius - cylinder.radius()).abs() <= 1e-9 * scale
                && from_axis <= 1e-9 * scale
        }
        _ => false,
    })
}

/// Points of the exact blend surface over `edge`, at sample points whose
/// cross-section no other edge comes near (within 1.5 setbacks, the closed
/// forms' end-cap clearance): three points of the fillet's arc of radius
/// `value` tangent to both faces, or of the chamfer's chord between the
/// points `value` back along each face.
fn profile_points(
    topo: &Topology,
    solid: SolidId,
    edge: EdgeId,
    faces: (FaceId, FaceId),
    stations: &[([f64; 3], Convexity)],
    op: Op,
    value: f64,
) -> Result<Vec<[f64; 3]>, OperationsError> {
    let others: Vec<EdgeId> = solid_edges(topo, solid)?
        .into_iter()
        .filter(|&other| other != edge)
        .collect();
    let others = Polylines::new(topo, &others)?;
    let mut out = Vec::new();
    for &(p, kind) in stations {
        // Along a face, away from the edge: against the other face's normal
        // beside a convex edge, with it beside a concave one.
        let sign = match kind {
            Convexity::Convex => -1.0,
            Convexity::Concave => 1.0,
            Convexity::Mixed => continue,
        };
        let Some((a, b)) = normals_at(topo, faces, p) else {
            continue;
        };
        let along = |n: [f64; 3], m: [f64; 3]| {
            unit(sub(m, n.map(|x| x * dot(m, n)))).map(|u| u.map(|x| sign * x))
        };
        let (Some(u_a), Some(u_b)) = (along(a, b), along(b, a)) else {
            continue;
        };
        let w = angle(u_a, u_b);
        let back = setback(op, value, w);
        if others.distance(p) - others.sag <= CLOSED_FORM_CLEARANCE[1] * back {
            continue;
        }
        let t_a = offset(p, u_a, back);
        let t_b = offset(p, u_b, back);
        for t in [0.25, 0.5, 0.75] {
            let q = match op {
                Op::Chamfer => [0, 1, 2].map(|i| (t_b[i] - t_a[i]).mul_add(t, t_a[i])),
                Op::Fillet => {
                    let Some(m) = unit([u_a[0] + u_b[0], u_a[1] + u_b[1], u_a[2] + u_b[2]]) else {
                        continue;
                    };
                    let center = offset(p, m, value / (0.5 * w).sin());
                    let (e_a, e_b) = (sub(t_a, center), sub(t_b, center));
                    let Some(d) = unit([0, 1, 2].map(|i| (e_b[i] - e_a[i]).mul_add(t, e_a[i])))
                    else {
                        continue;
                    };
                    offset(center, d, value)
                }
            };
            out.push(q);
        }
    }
    Ok(out)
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

/// Write the built part to STEP and read it back into a fresh arena, as an
/// import from another system arrives: no history, new handles.
fn step_round_trip(topo: &Topology, solid: SolidId) -> Result<(Topology, SolidId), String> {
    let text = remus_io::step::writer::write_step(topo, &[solid])
        .map_err(|error| format!("write_step: {error}"))?;
    let mut imported = Topology::new();
    let solids = remus_io::step::reader::read_step(&text, &mut imported)
        .map_err(|error| format!("read_step: {error}"))?;
    match solids[..] {
        [solid] => Ok((imported, solid)),
        _ => Err(format!("read_step: {} solids, expected 1", solids.len())),
    }
}

/// A part of a `-step` family that does not come back from STEP sound: the
/// blend never runs, and the case is a gap of the import, kind `import`.
fn import_gap(mut row: CaseRow, code: &str, message: String) -> CaseRow {
    row.verdict = Verdict::Gap;
    row.reason = Some(format!("{code}_failed"));
    row.refusal = Some(Refusal {
        kind: "import".to_owned(),
        code: code.to_owned(),
        cause: normalize_reason(&message),
        message,
    });
    row
}

/// What a case reads off its input before the blend.
struct Prepared {
    measured_input: Measured,
    diagonal: f64,
    deflection: f64,
    selected: Selected,
    analysis: Analysis,
}

/// What stopped a case before the blend.
#[derive(Debug, Clone, PartialEq)]
enum PreBlend {
    /// The part could not be meshed or measured.
    Unmeasured(String),
    /// The part measured unsound.
    Unverified {
        validation_errors: usize,
        watertight: bool,
    },
    /// The selector found nothing to act on.
    Selection(String),
    /// The kernel refused while selecting.
    SelectionFailed(String),
    /// The zone, continuations or analysis of the selected edges could not
    /// be read.
    Analysis { edges: usize, error: String },
}

/// Measure the input, select the edges and read the zone the blend is
/// judged on.
fn prepare(topo: &Topology, input: SolidId, recipe: &Recipe) -> Result<Prepared, PreBlend> {
    // A first mesh to size the deflection, then the verified reading.
    let rough = tessellate_solid(topo, input, 0.05)
        .map_err(|error| PreBlend::Unmeasured(error.to_string()))?;
    let rough = Soup::from_mesh(&rough);
    let diagonal = diagonal_of(&rough);
    let deflection = diagonal * MESH_DEFLECTION_REL;
    crate::phase("measure input");
    let measured_input = measure(topo, input, deflection)
        .map_err(|error| PreBlend::Unmeasured(error.to_string()))?;
    if measured_input.validation_errors != 0 || !measured_input.watertight {
        return Err(PreBlend::Unverified {
            validation_errors: measured_input.validation_errors,
            watertight: measured_input.watertight,
        });
    }

    crate::phase("select");
    let selected = select(topo, input, recipe).map_err(|failure| match failure {
        BuildFailure::Selection(reason) => PreBlend::Selection(reason),
        BuildFailure::Kernel(error) => PreBlend::SelectionFailed(error.to_string()),
    })?;
    // Judge against what the route rounds: the fillet carries a seed along
    // its G1 ridgeline, so the zone and the sharp-edge check cover the chain.
    let edges = selected.edges.len();
    let analysis_failed = |error: OperationsError| PreBlend::Analysis {
        edges,
        error: error.to_string(),
    };
    let zone = blended_edges(topo, input, &selected, recipe.op).map_err(analysis_failed)?;
    let continuations =
        unselected_continuations(topo, input, &selected, recipe.op).map_err(analysis_failed)?;
    let analysis = analyse(topo, input, &zone, &continuations, recipe.op, recipe.value)
        .map_err(analysis_failed)?;
    Ok(Prepared {
        measured_input,
        diagonal,
        deflection,
        selected,
        analysis,
    })
}

/// Where the part built natively, not through STEP, stops before the
/// blend: `None` when it gets to the blend.
fn native_stops(recipe: &Recipe) -> Option<PreBlend> {
    let mut topo = Topology::new();
    match construct(&mut topo, &recipe.part) {
        Ok(input) => prepare(&topo, input, recipe).err(),
        Err(error) => Some(PreBlend::Unmeasured(format!(
            "native construction: {error}"
        ))),
    }
}

/// The row of a case stopped before the blend. A native part is skipped
/// with the reason it stopped. A part read back from STEP that stops where
/// the native part goes on lost something in the import: a gap of kind
/// `import`, never a skipped case. One whose native part also stops is
/// skipped with the native part's reason.
fn pre_blend(
    mut row: CaseRow,
    recipe: &Recipe,
    failure: PreBlend,
    native_stops: impl FnOnce() -> Option<PreBlend>,
) -> CaseRow {
    let failure = if recipe.through_step() {
        match native_stops() {
            Some(native) => native,
            None => return step_import_gap(row, &failure),
        }
    } else {
        failure
    };
    if let PreBlend::Analysis { edges, .. } = failure {
        row.edges = Some(edges);
    }
    row.reason = Some(match failure {
        PreBlend::Unmeasured(error) => {
            format!("construction_unmeasured: {}", normalize_reason(&error))
        }
        PreBlend::Unverified {
            validation_errors,
            watertight,
        } => format!(
            "construction_unverified: {validation_errors} validation errors, watertight {watertight}"
        ),
        PreBlend::Selection(reason) => format!("selection: {reason}"),
        PreBlend::SelectionFailed(error) => {
            format!("selection_failed: {}", normalize_reason(&error))
        }
        PreBlend::Analysis { error, .. } => {
            format!("analysis_failed: {}", normalize_reason(&error))
        }
    });
    row
}

/// The import gap of a part read back from STEP that stops before the blend
/// where the native part goes on, coded by the stage it stopped at.
fn step_import_gap(mut row: CaseRow, failure: &PreBlend) -> CaseRow {
    if let PreBlend::Analysis { edges, .. } = *failure {
        row.edges = Some(edges);
    }
    let (code, message) = match failure {
        PreBlend::Unmeasured(error) => ("step_import_unmeasured", error.clone()),
        PreBlend::Unverified {
            validation_errors,
            watertight,
        } => (
            "step_import_unverified",
            format!("{validation_errors} validation errors, watertight {watertight}"),
        ),
        PreBlend::Selection(reason) | PreBlend::SelectionFailed(reason) => {
            ("step_import_selection", reason.clone())
        }
        PreBlend::Analysis { error, .. } => ("step_import_analysis", error.clone()),
    };
    import_gap(row, code, format!("imported part: {message}"))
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
    let mut input = match construct(&mut topo, &recipe.part) {
        Ok(solid) => solid,
        Err(error) => {
            row.reason = Some(format!(
                "construction_failed: {}",
                normalize_reason(&error.to_string())
            ));
            return finish(row);
        }
    };
    if recipe.through_step() {
        crate::phase("step round trip");
        match step_round_trip(&topo, input) {
            Ok((imported, solid)) => {
                topo = imported;
                input = solid;
            }
            Err(message) => return finish(import_gap(row, "step_round_trip", message)),
        }
    }
    let Prepared {
        measured_input,
        diagonal,
        deflection,
        selected,
        analysis,
    } = match prepare(&topo, input, recipe) {
        Ok(prepared) => prepared,
        Err(failure) => {
            return finish(pre_blend(row, recipe, failure, || native_stops(recipe)));
        }
    };
    row.edges = Some(selected.edges.len());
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
            match input_damage(&input_topo, &topo, input) {
                Ok(None) => {}
                Ok(Some(damage)) => {
                    row.verdict = Verdict::Wrong;
                    row.reason = Some(format!("refusal_changed_input: {damage}"));
                }
                Err(error) => {
                    row.verdict = Verdict::Inconclusive;
                    row.reason = Some(format!("refusal_unverified: {error}"));
                }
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

/// How a refused blend changed its input, if it did: any entity reachable
/// from the input solid (the solid, its shells and their faces, each face's
/// wires, loops and coedges with their pcurves and periodic winding, every
/// edge and vertex, with geometry, tolerances and handles) that no longer
/// reads as it did in the untouched copy. Entities the refusal allocated
/// and left unreachable do not count: the input is what must not change.
/// An input that read before and no longer reads is damaged; `Err` only
/// when the untouched copy itself cannot be read.
fn input_damage(
    before: &Topology,
    after: &Topology,
    solid: SolidId,
) -> Result<Option<String>, String> {
    let old = solid_signature(before, solid).map_err(|error| format!("untouched copy: {error}"))?;
    // The input read before the blend: if it no longer reads, the refusal
    // removed or broke it.
    let new = match solid_signature(after, solid) {
        Ok(new) => new,
        Err(error) => return Ok(Some(format!("input solid unreadable: {error}"))),
    };
    if old == new {
        return Ok(None);
    }
    let at = old
        .lines()
        .zip(new.lines())
        .position(|(a, b)| a != b)
        .unwrap_or_else(|| old.lines().count().min(new.lines().count()));
    Ok(Some(format!("input solid differs from entity {at} on")))
}

/// Every entity reachable from `solid` as its debug text, in traversal
/// order.
fn solid_signature(topo: &Topology, solid: SolidId) -> Result<String, OperationsError> {
    use std::fmt::Write as _;
    let data = topo.solid(solid)?;
    let mut out = format!("{solid:?} {data:?}\n");
    for shell in std::iter::once(data.outer_shell()).chain(data.inner_shells().iter().copied()) {
        let shell_data = topo.shell(shell)?;
        let _ = writeln!(out, "{shell:?} {shell_data:?}");
        for &face in shell_data.faces() {
            let face_data = topo.face(face)?;
            let _ = writeln!(out, "{face:?} {face_data:?}");
            for wire in std::iter::once(face_data.outer_wire())
                .chain(face_data.inner_wires().iter().copied())
            {
                let _ = writeln!(out, "{wire:?} {:?}", topo.wire(wire)?);
            }
            for &loop_id in topo.loops_of_face(face).unwrap_or_default() {
                let loop_data = topo.face_loop(loop_id)?;
                let _ = writeln!(out, "{loop_id:?} {loop_data:?}");
                for &coedge in loop_data.coedges() {
                    let coedge_data = topo.coedge(coedge)?;
                    let _ = writeln!(out, "{coedge:?} {coedge_data:?}");
                }
            }
            for oriented in topo.face_oriented_edges(face)? {
                let edge = topo.edge(oriented.edge())?;
                let _ = writeln!(out, "{:?} {edge:?}", oriented.edge());
                for vertex in [edge.start(), edge.end()] {
                    let _ = writeln!(out, "{vertex:?} {:?}", topo.vertex(vertex)?);
                }
            }
        }
    }
    Ok(out)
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

/// [`classify`] for an edge station. A station lies in the planes of the
/// faces beside it, where every ray grazes one and the mesh's parity is
/// ambiguous. The mesh lies farther than `clearance` from the station, so a
/// point within half of it has the same parity: the first such point off
/// those planes stands in for the station's mesh reading. The exact
/// classifier still reads the station itself.
fn classify_station(
    prepared: &PreparedSolid<'_>,
    mesh: &Indexed<'_>,
    p: [f64; 3],
    clearance: f64,
) -> Option<bool> {
    if mesh.within(p, clearance) {
        return None;
    }
    let by_mesh = mesh.inside(p).or_else(|| {
        STATION_NUDGES.iter().find_map(|&direction| {
            unit(direction).and_then(|direction| mesh.inside(offset(p, direction, 0.5 * clearance)))
        })
    })?;
    let by_rays = classify_exact(prepared, p)?;
    (by_mesh == by_rays).then_some(by_rays)
}

/// Directions a station's mesh reading is nudged along, off any axis plane.
const STATION_NUDGES: [[f64; 3]; 3] = [[1.0, 2.0, 3.0], [-3.0, 1.0, 2.0], [2.0, -3.0, -1.0]];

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
    };
    let slack = 2.0 * deflection;
    let mut to_result = Reader::new(topo, result, &measured.soup, nudge, slack, agree_band);
    let mut to_input = Reader::new(
        input_topo,
        input,
        &measured_input.soup,
        nudge,
        slack,
        agree_band,
    );
    let deep_enough = |d: f64| d > (10.0 * (bands.differ + slack)).max(0.05 * recipe.value);
    // Per selected edge: its deep stations on the result, undecided, and
    // off it. A station a reading puts on the result is on it. Off it (proven
    // by a reading, or by none), it is off only where the material probes'
    // classifiers agree it lies on the side a correct blend leaves it: air
    // beside a convex station, material beside a concave one, clear of the
    // result's mesh. On the other side the blend is built the wrong way
    // round; with no side, or a station of no convexity, it is undecided. An
    // edge is blended only where every deep station is off the result.
    let prepared_result = PreparedSolid::prepare(topo, result).ok();
    let result_mesh = measured.soup.index();
    let clearance = PROBE_CLEARANCE_DEFLECTIONS * deflection;
    let mut per_edge: BTreeMap<usize, [usize; 3]> = (0..analysis.edges.len())
        .map(|index| (index, [0; 3]))
        .collect();
    for &(index, p, deep, kind) in &analysis.depths {
        if !deep_enough(deep) {
            continue;
        }
        let entry = per_edge.entry(index).or_default();
        let bucket = if bands.judge(to_result.read(p), to_input.read(p)) == Agreement::Agrees {
            0
        } else {
            let side = prepared_result
                .as_ref()
                .and_then(|prepared| classify_station(prepared, &result_mesh, p, clearance));
            let blended = match kind {
                Convexity::Convex => Some(false),
                Convexity::Concave => Some(true),
                Convexity::Mixed => None,
            };
            match (side, blended) {
                (Some(side), Some(blended)) if side == blended => 2,
                (Some(_), Some(_)) => {
                    checks.stations_wrong_side += 1;
                    1
                }
                _ => 1,
            }
        };
        entry[bucket] += 1;
    }
    let sharpness = edge_sharpness(per_edge.values());
    checks.edges_left_sharp = sharpness.sharp;
    checks.edges_sharpness_undecided = sharpness.unproven;
    checks.edges_unsampled = sharpness.unsampled;
    if checks.stations_wrong_side > 0 {
        wrong.push("blend_wrong_side");
    }
    // Spans of a selected edge the result keeps sharp, between stations.
    let spans = sharp_spans(
        input_topo,
        topo,
        result,
        analysis,
        agree_band,
        &deep_enough,
        recipe,
        deflection,
    );
    match spans {
        Ok([proven, unproven]) => {
            checks.sharp_spans = proven;
            checks.sharp_spans_undecided = unproven;
        }
        Err(_) => checks.sharp_spans_undecided += 1,
    }
    if sharpness.sharp + checks.sharp_spans > 0 {
        wrong.push("edge_left_sharp");
    }
    if sharpness.unproven + sharpness.unsampled + checks.sharp_spans_undecided > 0 {
        undecided.push("edge_sharpness");
    }

    // ── The blend's cross-section, where it is exact ──
    crate::phase("profile");
    let mut tally = |points: &[[f64; 3]], own: &mut dyn FnMut([f64; 3]) -> Bound| {
        let mut counts = [points.len(), 0, 0];
        for &q in points {
            let own = own(q);
            match bands.judge(to_result.read(q), own) {
                Agreement::Agrees => {}
                Agreement::Undecided => counts[1] += 1,
                Agreement::Differs => counts[2] += 1,
            }
        }
        counts
    };
    checks.profile_points = tally(&analysis.profile, &mut |_| Bound::ON);
    // An exact cross-section no station could probe is unchecked: a blend
    // of the same volume but another profile would pass the closed form.
    checks.profile_unsampled = analysis.profile_unsampled;
    if checks.profile_unsampled > 0 {
        undecided.push("profile_unsampled");
    }
    // ── Unselected continuations of a chamfered ridgeline stay ──
    checks.continuation_points = tally(&analysis.continuations, &mut |q| to_input.read(q));
    for (counts, name) in [
        (checks.profile_points, "profile"),
        (checks.continuation_points, "unselected_edge_blended"),
    ] {
        if counts[2] > 0 {
            wrong.push(name);
        } else if counts[1] > 0 {
            undecided.push(name);
        }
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
        // Points within the decided band and the mesh slack of the zone's
        // edge are left out with it.
        let keep = |p: [f64; 3]| outside(p, bands.differ + slack);
        let gaps = surface_gap(
            topo,
            result,
            &measured.soup,
            &mut to_result,
            &mut to_input,
            bands,
            &keep,
        )
        .and_then(|forward| {
            surface_gap(
                input_topo,
                input,
                &measured_input.soup,
                &mut to_input,
                &mut to_result,
                bands,
                &keep,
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

/// Distance from the nudged point the prepared query could read, and the
/// nudge: the distance from `p` lies within that much of the reading.
fn point_distance(
    prepared: &PreparedDistanceSolid<'_>,
    scratch: &mut DistanceScratch,
    p: [f64; 3],
    nudge: f64,
) -> Option<(f64, f64)> {
    NUDGES.iter().enumerate().find_map(|(index, direction)| {
        let q = offset(p, *direction, nudge);
        let moved = if index == 0 { 0.0 } else { nudge };
        prepared
            .query(Point3::new(q[0], q[1], q[2]), scratch)
            .ok()
            .map(|result| (result.distance, moved))
    })
}

/// What the readings of one point prove about its distance to a body's
/// boundary: it lies in `[lo, hi]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bound {
    /// Proven lower bound.
    pub lo: f64,
    /// Proven upper bound.
    pub hi: f64,
    /// Whether only the mesh bounds it (no exact reading, mesh vertex, face
    /// or edge witness).
    pub mesh_only: bool,
    /// Whether a geometric witness lies nearer than a proven lower bound:
    /// one of them is not what it claims, so the point decides nothing.
    pub contradicted: bool,
}

impl Bound {
    /// A point known to lie on the body.
    pub const ON: Self = Self {
        lo: 0.0,
        hi: 0.0,
        mesh_only: false,
        contradicted: false,
    };
}

/// The readings one point has, before they are combined.
#[derive(Debug, Clone, Copy)]
pub struct Readings {
    /// Distance to the body's mesh (triangles).
    pub mesh: f64,
    /// How far the mesh may stray from the body's surface: two deflections.
    pub slack: f64,
    /// The exact query's distance and the nudge it was read at, if it read.
    pub exact: Option<(f64, f64)>,
    /// Whether the exact query is a global minimum on this body: every face
    /// is analytic and every edge a line or a circle. On a NURBS face it is a
    /// local Newton projection, and on a NURBS trim a local boundary
    /// estimate: a real boundary point but not necessarily the nearest (see
    /// `remus_check::distance::point_to_face`), so only an upper bound.
    pub exact_is_global: bool,
    /// Distance to a coincident mesh vertex (an evaluated surface point).
    pub vertex: Option<f64>,
    /// Smallest distance to a witness on one of the faces the single-face
    /// query could read, where the whole-body query could not: a real point
    /// of the boundary, so an upper bound.
    pub face: Option<f64>,
    /// Smallest distance to a witness on one of the body's line or circle
    /// edges (or any edge's end vertex).
    pub edge: Option<f64>,
}

impl Readings {
    /// The interval the readings prove. Only an exact reading that is a
    /// global minimum bounds from below; an exact reading of any kind, a
    /// mesh vertex and the face and edge witnesses bound from above. (The
    /// body's boundary test is not a witness: it decides trim membership
    /// against sampled trim polygons, which cut inside a curved trim.) A
    /// witness below a proven lower bound leaves the point undecided. The mesh bounds from above only to within the slack, and
    /// never from below: a tessellation can stray from its surface by more
    /// than its deflection (a boss wall in the block-boss sweep read 3.4
    /// deflections off a result it lies on), so a mesh distance decides no
    /// difference.
    #[must_use]
    pub fn bound(&self) -> Bound {
        let mut lo: f64 = 0.0;
        // Geometric witnesses: real points of the boundary.
        let mut hi = f64::INFINITY;
        if let Some((d, moved)) = self.exact {
            hi = d + moved;
            if self.exact_is_global {
                lo = (d - moved).max(0.0);
            }
        }
        let uppers = [self.vertex, self.face, self.edge];
        for upper in uppers.into_iter().flatten() {
            hi = hi.min(upper);
        }
        let mesh_only = self.exact.is_none() && uppers.iter().all(Option::is_none);
        // A witness nearer than a proven lower bound means one of them is
        // not what it claims: the point decides nothing either way.
        if lo - hi > CONTRADICTION_REL * (1.0 + lo) {
            return Bound {
                lo: 0.0,
                hi: lo.max(self.mesh + self.slack),
                mesh_only,
                contradicted: true,
            };
        }
        // The mesh only tightens: below a proven lower bound it is the mesh
        // that strays, and it is ignored.
        let mesh = self.mesh + self.slack;
        if mesh >= lo {
            hi = hi.min(mesh);
        }
        Bound {
            lo: lo.min(hi),
            hi,
            mesh_only,
            contradicted: false,
        }
    }
}

/// How the selected edges' deep samples judge their blending.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
struct Sharpness {
    /// Edges every deep sample of which lies on the result.
    sharp: usize,
    /// Edges whose deep samples are neither all off the result nor all on
    /// it: some undecided, or some on and some off.
    unproven: usize,
    /// Edges with no deep sample.
    unsampled: usize,
}

/// From each selected edge's deep samples (on the result, undecided, off
/// it): an edge is blended only where every sample is off the result, and
/// left sharp where every sample is on it. Anything else, a mix or no
/// sample at all, proves neither.
fn edge_sharpness<'a>(tallies: impl IntoIterator<Item = &'a [usize; 3]>) -> Sharpness {
    let mut sharpness = Sharpness::default();
    for &[on, undecided, off] in tallies {
        let samples = on + undecided + off;
        if samples == 0 {
            sharpness.unsampled += 1;
        } else if on == samples {
            sharpness.sharp += 1;
        } else if off != samples {
            sharpness.unproven += 1;
        }
    }
    sharpness
}

/// Where a result edge lies against a selected edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Along {
    /// Every sample on the selected edge, certified.
    On,
    /// Some sample proven off it.
    Off,
    /// Neither.
    Unknown,
}

/// Where the points `samples` of a result edge lie against selected edge
/// `index`. A point is on the edge only where it projects strictly inside
/// it, farther than `agree` from either end: a result edge continuing the
/// selected one past its end (an unchanged continuation on the same line
/// or circle) is not on it. On a line the projection is exact; on a circle
/// so are the distance to the circle and the angle along the arc. Any
/// other curve is never certified on, and is off only beyond four times
/// its polyline's chord sag.
fn along(
    input_topo: &Topology,
    edge: EdgeId,
    polylines: &Polylines,
    index: usize,
    samples: &[[f64; 3]],
    agree: f64,
) -> Result<Along, OperationsError> {
    let data = input_topo.edge(edge)?;
    let start = input_topo.vertex(data.start())?.point();
    let end = input_topo.vertex(data.end())?.point();
    let sag = polylines.sags.get(index).copied().unwrap_or(f64::INFINITY);
    let mut all_on = true;
    for &q in samples {
        let place = match data.curve() {
            EdgeCurve::Line => along_line(q, start.0, end.0, agree),
            EdgeCurve::Circle(circle) => {
                along_arc(circle, data.domain_with_endpoints(start, end), q, agree)
            }
            _ => {
                if polylines.distance_to(index, q) > 4.0f64.mul_add(sag, agree) {
                    Along::Off
                } else {
                    Along::Unknown
                }
            }
        };
        match place {
            Along::Off => return Ok(Along::Off),
            Along::Unknown => all_on = false,
            Along::On => {}
        }
    }
    Ok(if all_on { Along::On } else { Along::Unknown })
}

/// Where `q` lies against the segment from `a` to `b`: on it within `agree`
/// and more than `agree` inside both ends, off it by more than `agree`
/// (beside it, or beyond an end), or neither.
fn along_line(q: [f64; 3], a: [f64; 3], b: [f64; 3], agree: f64) -> Along {
    let run = sub(b, a);
    let length = norm(run);
    let Some(direction) = unit(run) else {
        return Along::Unknown;
    };
    let s = dot(sub(q, a), direction);
    let beside = norm(sub(sub(q, a), direction.map(|x| x * s)));
    let (inside, beyond) = (s.min(length - s), (-s).max(s - length));
    if beside > agree || beyond > agree {
        Along::Off
    } else if inside > agree {
        Along::On
    } else {
        Along::Unknown
    }
}

/// Where `q` lies against the arc of `circle` over the parameter range
/// `(t0, t1)` (which may run either way): on it within `agree` and more
/// than `agree` of arc inside both ends, off the circle or beyond an end by
/// more than `agree`, or neither.
fn along_arc(
    circle: &remus_math::curves::Circle3D,
    (t0, t1): (f64, f64),
    q: [f64; 3],
    agree: f64,
) -> Along {
    use std::f64::consts::TAU;
    let radius = circle.radius();
    let to = |v: remus_math::vec::Vec3| [v.x(), v.y(), v.z()];
    let (axis, u, v) = (
        to(circle.normal()),
        to(circle.u_axis()),
        to(circle.v_axis()),
    );
    let offset = sub(q, circle.center().0);
    let height = dot(offset, axis);
    let radial = sub(offset, axis.map(|x| x * height));
    let distance = (norm(radial) - radius).hypot(height);
    if !(t0.is_finite() && t1.is_finite()) || radius <= 0.0 {
        return Along::Unknown;
    }
    let angle = dot(radial, v).atan2(dot(radial, u));
    let span = (t1 - t0).abs().min(TAU);
    let swept = if t1 >= t0 {
        (angle - t0).rem_euclid(TAU)
    } else {
        (t0 - angle).rem_euclid(TAU)
    };
    let margin = agree / radius;
    let beyond = swept > span + margin && swept < TAU - margin;
    if distance > agree || beyond {
        Along::Off
    } else if swept > margin && swept < span - margin {
        Along::On
    } else {
        Along::Unknown
    }
}

/// Result edges that keep a selected edge sharp between its stations, and
/// those that cannot be decided. A result edge lies along a selected edge
/// when its quarter, half and three-quarter points do ([`along`]). Where a
/// correct blend there cuts deeper than the stations' floor, it is a sharp
/// span when its two faces carry the input's two normals and it is longer
/// than a deflection; a correct blend leaves no result edge there. An edge
/// that cannot be placed on or off, a shorter one, or one whose faces read
/// otherwise is undecided. Where the blend cuts shallow (a run-out) a span
/// may be correct and is passed over.
#[allow(clippy::too_many_arguments)]
fn sharp_spans(
    input_topo: &Topology,
    topo: &Topology,
    result: SolidId,
    analysis: &Analysis,
    agree: f64,
    deep_enough: &dyn Fn(f64) -> bool,
    recipe: &Recipe,
    deflection: f64,
) -> Result<[usize; 2], OperationsError> {
    let same = |x: [f64; 3], y: [f64; 3]| angle(x, y) <= TANGENT_ANGLE;
    let mut counts = [0, 0];
    for (&edge, faces) in &edge_faces(topo, result)? {
        let &[face_a, face_b] = faces.as_slice() else {
            continue;
        };
        let samples = edge_points(topo, edge, &[0.25, 0.5, 0.75])?;
        if samples.len() != 3 {
            continue;
        }
        let trace = edge_points(topo, edge, &fractions(16))?;
        let length: f64 = trace.windows(2).map(|w| norm(sub(w[1], w[0]))).sum();
        for (index, &(selected, selected_faces)) in analysis.edges.iter().enumerate() {
            let place = along(
                input_topo,
                selected,
                &analysis.polylines,
                index,
                &samples,
                agree,
            )?;
            if place == Along::Off {
                continue;
            }
            let middle = samples[1];
            let Some((in_a, in_b)) = normals_at(input_topo, selected_faces, middle) else {
                counts[1] += 1;
                continue;
            };
            if !deep_enough(depth(recipe.op, recipe.value, wedge(angle(in_a, in_b)))) {
                continue;
            }
            let sharp = place == Along::On
                && length > deflection
                && normals_at(topo, (face_a, face_b), middle).is_some_and(|(a, b)| {
                    (same(a, in_a) && same(b, in_b)) || (same(a, in_b) && same(b, in_a))
                });
            counts[usize::from(!sharp)] += 1;
        }
    }
    Ok(counts)
}

/// Relative gap between a lower bound and a witness beyond which the two
/// readings contradict each other rather than differ by rounding.
const CONTRADICTION_REL: f64 = 1e-9;

/// How a reading compares with the bands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Agreement {
    /// Proven within the agreement band.
    Agrees,
    /// Neither proven.
    Undecided,
    /// Proven beyond the decided band.
    Differs,
}

/// The surface bands. Uncertainty in a reading (the mesh's slack, a local
/// projection) never widens agreement: it only leaves a point undecided.
#[derive(Debug, Clone, Copy)]
pub struct Bands {
    /// Agreement band.
    pub agree: f64,
    /// Decided-difference band.
    pub differ: f64,
}

impl Bands {
    /// Judge a point by how much farther it lies from the other body than
    /// from its own (`own`): a point of a body whose edge curve strays from
    /// its faces is off its own boundary too, and that is not the blend's
    /// doing. Agreement needs the largest excess the readings allow within
    /// the agreement band; a difference needs the smallest beyond the
    /// decided band.
    #[must_use]
    pub fn judge(&self, other: Bound, own: Bound) -> Agreement {
        if other.contradicted || own.contradicted {
            return Agreement::Undecided;
        }
        let most = (other.hi - own.lo).max(0.0);
        let least = (other.lo - own.hi).max(0.0);
        if most <= self.agree {
            Agreement::Agrees
        } else if least > self.differ {
            Agreement::Differs
        } else {
            Agreement::Undecided
        }
    }
}

/// A B-rep entity a surface point was sampled from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Entity {
    Edge(EdgeId),
    Vertex(remus_topology::vertex::VertexId),
}

/// Whether the exact distance query is a global minimum on `solid`: only
/// where every face is analytic and every edge a line or a circle, the
/// carriers whose trim membership and boundary extrema the query certifies.
fn exact_is_global(topo: &Topology, solid: SolidId) -> bool {
    let faces = solid_faces(topo, solid).is_ok_and(|faces| {
        faces.iter().all(|&face| {
            topo.face(face)
                .is_ok_and(|data| !matches!(data.surface(), FaceSurface::Nurbs(_)))
        })
    });
    let edges = solid_edges(topo, solid).is_ok_and(|edges| {
        edges.iter().all(|&edge| {
            topo.edge(edge)
                .is_ok_and(|data| matches!(data.curve(), EdgeCurve::Line | EdgeCurve::Circle(_)))
        })
    });
    faces && edges
}

/// Reads distances to one body: the exact query where it can, the body's
/// mesh vertices, single-face queries and edge feet for agreement, and the
/// mesh for an upper bound within its slack.
struct Reader<'a> {
    topo: &'a Topology,
    faces: Vec<FaceId>,
    /// Every edge and vertex of the body as its debug text: an entity with
    /// the same handle and text in both bodies lies on both.
    entities: BTreeMap<Entity, String>,
    exact: Option<PreparedDistanceSolid<'a>>,
    exact_is_global: bool,
    scratch: DistanceScratch,
    mesh: Indexed<'a>,
    nudge: f64,
    slack: f64,
    agree: f64,
    /// Exact readings that failed and succeeded: after
    /// [`EXACT_GIVE_UP`] failures without a success the exact query is not
    /// tried again (it refuses the whole body, not a point).
    tally: [usize; 2],
}

/// Consecutive failed exact readings, with none succeeding, after which a
/// reader stops trying the exact query.
const EXACT_GIVE_UP: usize = 64;

impl<'a> Reader<'a> {
    fn new(
        topo: &'a Topology,
        solid: SolidId,
        soup: &'a Soup,
        nudge: f64,
        slack: f64,
        agree: f64,
    ) -> Self {
        let exact_is_global = exact_is_global(topo, solid);
        let mut entities = BTreeMap::new();
        for edge in solid_edges(topo, solid).unwrap_or_default() {
            if let Ok(data) = topo.edge(edge) {
                let ends = [data.start(), data.end()].map(|v| {
                    topo.vertex(v)
                        .ok()
                        .map(remus_topology::vertex::Vertex::point)
                });
                entities.insert(Entity::Edge(edge), format!("{data:?} {ends:?}"));
            }
        }
        for vertex in solid_vertices(topo, solid).unwrap_or_default() {
            if let Ok(data) = topo.vertex(vertex) {
                entities.insert(Entity::Vertex(vertex), format!("{data:?}"));
            }
        }
        Self {
            topo,
            faces: solid_faces(topo, solid).unwrap_or_default(),
            entities,
            exact: PreparedDistanceSolid::prepare(topo, solid).ok(),
            exact_is_global,
            scratch: DistanceScratch::new(),
            mesh: soup.index(),
            nudge,
            slack,
            agree,
            tally: [0, 0],
        }
    }

    /// Smallest distance from `p` to a point of one of the body's edges:
    /// the foot of the perpendicular on a line or circle edge where it falls
    /// within the edge, and every edge's end vertices. Each witness lies on
    /// the boundary, so the minimum bounds the distance from above.
    fn edge_distance(&self, p: [f64; 3]) -> Option<f64> {
        let mut best: Option<f64> = None;
        let mut take = |q: [f64; 3]| {
            let d = norm(sub(p, q));
            best = Some(best.map_or(d, |b| b.min(d)));
        };
        for entity in self.entities.keys() {
            let Entity::Edge(edge) = *entity else {
                continue;
            };
            let Ok(data) = self.topo.edge(edge) else {
                continue;
            };
            let (Ok(start), Ok(end)) =
                (self.topo.vertex(data.start()), self.topo.vertex(data.end()))
            else {
                continue;
            };
            let (start, end) = (start.point(), end.point());
            take(start.0);
            take(end.0);
            match data.curve() {
                EdgeCurve::Line => {
                    let (a, b) = (start.0, end.0);
                    let ab = sub(b, a);
                    let length = dot(ab, ab);
                    if length > 0.0 {
                        let t = (dot(sub(p, a), ab) / length).clamp(0.0, 1.0);
                        take([0, 1, 2].map(|i| ab[i].mul_add(t, a[i])));
                    }
                }
                EdgeCurve::Circle(circle) => {
                    let (t0, t1) = data.domain_with_endpoints(start, end);
                    let tau = std::f64::consts::TAU;
                    let t = circle.project(Point3::new(p[0], p[1], p[2]));
                    let t = t0 + (t - t0).rem_euclid(tau);
                    if t0.is_finite() && t1.is_finite() && t <= t1 {
                        take(data.curve().evaluate_with_endpoints(t, start, end).0);
                    }
                }
                _ => {}
            }
        }
        best
    }

    /// Whether `entity` of `other`'s body is one of this body's, unchanged.
    fn shares(&self, other: &Self, entity: Entity) -> bool {
        other
            .entities
            .get(&entity)
            .is_some_and(|text| self.entities.get(&entity) == Some(text))
    }

    fn read(&mut self, p: [f64; 3]) -> Bound {
        let mut readings = Readings {
            mesh: self.mesh.distance(p),
            slack: self.slack,
            exact: None,
            exact_is_global: self.exact_is_global,
            vertex: None,
            face: None,
            edge: None,
        };
        let trying = self.tally[1] > 0 || self.tally[0] < EXACT_GIVE_UP;
        if trying && let Some(prepared) = &self.exact {
            readings.exact = point_distance(prepared, &mut self.scratch, p, self.nudge);
            self.tally[usize::from(readings.exact.is_some())] += 1;
        }
        if readings.bound().hi > self.agree {
            readings.vertex = self.mesh.vertex_within(p, self.agree);
        }
        if readings.bound().hi > self.agree {
            let at = Point3::new(p[0], p[1], p[2]);
            readings.face = self
                .faces
                .iter()
                .filter_map(|&face| point_to_face(self.topo, at, face).ok().flatten())
                .map(|(d, _)| d)
                .reduce(f64::min);
        }
        if readings.bound().hi > self.agree {
            readings.edge = self.edge_distance(p);
        }
        readings.bound()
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
    keep: &dyn Fn([f64; 3]) -> bool,
) -> Result<SurfaceGap, OperationsError> {
    let mut seen = BTreeSet::new();
    let mut points: Vec<([f64; 3], Option<Entity>)> = Vec::new();
    for vertex in solid_vertices(from_topo, from_solid)? {
        let p = from_topo.vertex(vertex)?.point().0;
        if keep(p) && seen.insert(p.map(f64::to_bits)) {
            points.push((p, Some(Entity::Vertex(vertex))));
        }
    }
    for edge in solid_edges(from_topo, from_solid)? {
        let Ok(along) = edge_points(from_topo, edge, &[0.25, 0.5, 0.75]) else {
            continue;
        };
        for p in along {
            if keep(p) && seen.insert(p.map(f64::to_bits)) {
                points.push((p, Some(Entity::Edge(edge))));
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
    points.extend(
        mesh.into_iter()
            .step_by(stride)
            .filter(|&p| keep(p))
            .map(|p| (p, None)),
    );
    let mut gap = SurfaceGap {
        worst: 0.0,
        points: [points.len(), 0],
        over: Vec::new(),
        self_off: 0,
    };
    for (p, entity) in points {
        // A vertex or edge the other body kept unchanged lies on it.
        if entity.is_some_and(|entity| to.shares(own, entity)) {
            continue;
        }
        let reading = to.read(p);
        let own_reading = own.read(p);
        gap.points[1] += usize::from(reading.mesh_only);
        if own_reading.lo > bands.differ {
            gap.self_off += 1;
        }
        let d = reading.hi;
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
    fn a_part_that_stops_after_step_where_the_native_part_goes_on_is_an_import_gap() {
        // Every way a case stops before the blend: a native part is skipped
        // with its reason, never asking how a native build fares; a part read
        // back from STEP is an import gap where the native part gets to the
        // blend, and skipped with the native part's reason where it stops
        // too. A stop after selection keeps the count of selected edges.
        let analysis = |error: &str| PreBlend::Analysis {
            edges: 3,
            error: error.into(),
        };
        let failures = [
            (
                PreBlend::Unmeasured("no mesh".into()),
                "construction_unmeasured: no mesh",
                "step_import_unmeasured",
            ),
            (
                PreBlend::Unverified {
                    validation_errors: 2,
                    watertight: false,
                },
                "construction_unverified: 2 validation errors, watertight false",
                "step_import_unverified",
            ),
            (
                PreBlend::Selection("no seam".into()),
                "selection: no seam",
                "step_import_selection",
            ),
            (
                PreBlend::SelectionFailed("refused".into()),
                "selection_failed: refused",
                "step_import_selection",
            ),
            (
                analysis("no zone"),
                "analysis_failed: no zone",
                "step_import_analysis",
            ),
        ];
        let edges_of = |failure: &PreBlend| match failure {
            PreBlend::Analysis { edges, .. } => Some(*edges),
            _ => None,
        };
        for (base, step) in [
            (crate::recipe::BLOCK_BOSS, crate::recipe::BLOCK_BOSS_STEP),
            (crate::recipe::PIPE_TEE, crate::recipe::PIPE_TEE_STEP),
        ] {
            let native = crate::recipe::generate(base, 3, 0).unwrap();
            let imported = crate::recipe::generate(step, 3, 0).unwrap();
            for (failure, reason, code) in &failures {
                let row = pre_blend(
                    CaseRow::new(&native, Some(3), Some(0)),
                    &native,
                    failure.clone(),
                    || panic!("a native case asked how a native build fares"),
                );
                assert_eq!(row.verdict, Verdict::Skipped);
                assert!(row.refusal.is_none());
                assert_eq!(row.reason.as_deref(), Some(*reason));
                assert_eq!(row.edges, edges_of(failure));

                let row = pre_blend(
                    CaseRow::new(&imported, Some(3), Some(0)),
                    &imported,
                    failure.clone(),
                    || None,
                );
                assert_eq!(row.verdict, Verdict::Gap, "{failure:?}");
                assert_eq!(row.edges, edges_of(failure));
                let refusal = row.refusal.unwrap();
                assert_eq!(refusal.kind, "import");
                assert_eq!(refusal.code, *code);

                // The native part stops too, at its own stage: skipped with
                // the native reason, not the imported one.
                let row = pre_blend(
                    CaseRow::new(&imported, Some(3), Some(0)),
                    &imported,
                    failure.clone(),
                    || Some(analysis("native zone")),
                );
                assert_eq!(row.verdict, Verdict::Skipped);
                assert!(row.refusal.is_none());
                assert_eq!(row.reason.as_deref(), Some("analysis_failed: native zone"));
                assert_eq!(row.edges, Some(3));
            }
        }
    }

    #[test]
    fn a_continuation_past_a_selected_edge_is_not_along_it() {
        // Sixth re-check of #2440: an unchanged continuation of a selected
        // radius-10 semicircle, on the same circle, has its probes a few
        // 1e-5 past the selected end: on the circle, and within the arc
        // polyline's chord sag (about 1.9e-4) of its last vertex. It is not
        // on the selected edge, which ends there.
        use remus_math::curves::Circle3D;
        use remus_math::vec::Vec3;
        use remus_topology::edge::Edge;
        use remus_topology::vertex::Vertex;
        use std::f64::consts::PI;
        let agree = 6.5e-6;
        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 10.0).unwrap();
        let on = |t: f64| circle.evaluate(t).0;
        let a = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(circle.evaluate(PI), 1e-7));
        let mut arc = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
        arc.set_trim(Some((0.0, PI)));
        let arc = topo.add_edge(arc);
        let c = topo.add_vertex(Vertex::new(Point3::new(10.0, 0.0, 0.0), 1e-7));
        let d = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let line = topo.add_edge(Edge::new(c, d, EdgeCurve::Line));
        let polylines = Polylines::new(&topo, &[arc, line]).unwrap();
        assert!(polylines.sags[0] > 1.8e-4, "{:?}", polylines.sags);
        let place = |edge, index, samples: &[[f64; 3]]| {
            along(&topo, edge, &polylines, index, samples, agree).unwrap()
        };
        let past = [2e-6, 5e-6, 8e-6].map(|d| on(PI + d));
        assert_eq!(place(arc, 0, &past), Along::Off);
        let inside = [0.25, 0.5, 0.75].map(|f| on(PI * f));
        assert_eq!(place(arc, 0, &inside), Along::On);
        // Within the agreement band of the end: neither.
        let at_end = [on(PI * 0.5), on(PI * 0.75), on(PI - 1e-7)];
        assert_eq!(place(arc, 0, &at_end), Along::Unknown);
        // The same rule on a line, run from x = 10 to x = 0.
        let x = |x: f64| [x, 0.0, 0.0];
        assert_eq!(place(line, 1, &[x(-2e-5), x(-5e-5), x(-8e-5)]), Along::Off);
        assert_eq!(place(line, 1, &[x(7.5), x(5.0), x(2.5)]), Along::On);
        assert_eq!(place(line, 1, &[x(5.0), x(2.5), x(1e-6)]), Along::Unknown);
    }

    #[test]
    fn a_stationary_parameter_leaves_its_station_mixed() {
        // Sixth re-check of #2440: a straight convex box edge carried by a
        // NURBS whose parameter stalls at its middle, x(t) ~ (1 - 2t)^3. Its
        // derivative there is zero, and the unit tangent the curve falls
        // back to (+X) runs against the edge: the dihedral sign flips. A
        // station with no direction is mixed.
        use remus_math::nurbs::NurbsCurve;
        let mut topo = Topology::new();
        let solid = remus_operations::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let (edge, faces, a, b) = crate::build::edge_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find_map(|(edge, faces)| {
                let data = topo.edge(edge).ok()?;
                let a = topo.vertex(data.start()).ok()?.point();
                let b = topo.vertex(data.end()).ok()?.point();
                let &[f, g] = faces.as_slice() else {
                    return None;
                };
                (a.0[0] - b.0[0] > 1.0).then_some((edge, (f, g), a, b))
            })
            .expect("a box edge run toward -X");
        let kinds = |topo: &Topology| -> Vec<Convexity> {
            station_kinds(topo, edge, faces)
                .unwrap()
                .into_iter()
                .map(|(_, kind)| kind)
                .collect()
        };
        assert_eq!(kinds(&topo), vec![Convexity::Convex; STATIONS.len()]);
        let curve = NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![a, b, a, b],
            vec![1.0; 4],
        )
        .unwrap();
        let data = topo.edge_mut(edge).unwrap();
        data.set_curve(EdgeCurve::NurbsCurve(curve));
        data.set_trim(Some((0.0, 1.0)));
        let read = kinds(&topo);
        assert!((STATIONS[3] - 0.5).abs() < f64::EPSILON);
        assert_eq!(read[3], Convexity::Mixed, "{read:?}");
        for (i, kind) in read.iter().enumerate() {
            if i != 3 {
                assert_eq!(*kind, Convexity::Convex, "station {i}: {read:?}");
            }
        }
    }

    #[test]
    fn a_local_projection_bounds_only_from_above() {
        // Review of #2440: on a NURBS face the exact query is a local Newton
        // projection, which can settle on the far leg of a hairpin a unit
        // away from a point that lies on the surface. The mesh, a slack
        // within the surface, says the point is on it: undecided at worst,
        // never a decided difference.
        let bands = Bands {
            agree: 1e-6,
            differ: 1e-5,
        };
        let local = Readings {
            mesh: 0.0,
            slack: 0.02,
            exact: Some((1.0, 0.0)),
            exact_is_global: false,
            vertex: None,
            face: None,
            edge: None,
        };
        assert_ne!(bands.judge(local.bound(), Bound::ON), Agreement::Differs);
        // The same reading on an all-analytic body is a global minimum.
        let global = Readings {
            exact_is_global: true,
            mesh: 1.0,
            ..local
        };
        assert_eq!(bands.judge(global.bound(), Bound::ON), Agreement::Differs);
    }

    #[test]
    fn a_mesh_reading_decides_nothing_alone() {
        // Review of #2440: a recess one deflection deep read from meshes
        // alone is no agreement; a face witness or a coincident mesh vertex
        // can prove one. Nor is a mesh distance past the slack a
        // difference: a tessellation can stray further than its deflection.
        let bands = Bands {
            agree: 1e-6,
            differ: 1e-5,
        };
        let mesh = Readings {
            mesh: 0.01,
            slack: 0.02,
            exact: None,
            exact_is_global: false,
            vertex: None,
            face: None,
            edge: None,
        };
        assert_eq!(bands.judge(mesh.bound(), Bound::ON), Agreement::Undecided);
        let far = Readings { mesh: 0.05, ..mesh };
        assert_eq!(bands.judge(far.bound(), Bound::ON), Agreement::Undecided);
        let witnessed = Readings {
            face: Some(1e-7),
            ..mesh
        };
        assert_eq!(bands.judge(witnessed.bound(), Bound::ON), Agreement::Agrees);
        let vertex = Readings {
            vertex: Some(0.0),
            ..mesh
        };
        assert_eq!(bands.judge(vertex.bound(), Bound::ON), Agreement::Agrees);
    }

    #[test]
    fn a_witness_below_a_proven_bound_leaves_the_point_undecided() {
        // Re-check of #2440: an exact global reading of 0.024 and a witness
        // on the body read as 1e-7 cannot both hold; neither decides.
        let bands = Bands {
            agree: 1e-6,
            differ: 1e-5,
        };
        let contradicted = Readings {
            mesh: 0.0,
            slack: 0.02,
            exact: Some((0.024, 0.0)),
            exact_is_global: true,
            vertex: None,
            face: Some(1e-7),
            edge: None,
        };
        assert_eq!(
            bands.judge(contradicted.bound(), Bound::ON),
            Agreement::Undecided
        );
    }

    #[test]
    fn a_mesh_reading_never_erases_a_certified_difference() {
        // Re-check of #2440: a global exact reading of 0.024 proves the
        // point is off the body; a mesh reading of 0.002 within 0.02 slack is
        // the mesh straying, not a witness against it.
        let bands = Bands {
            agree: 1e-6,
            differ: 1e-4,
        };
        let readings = Readings {
            mesh: 0.002,
            slack: 0.02,
            exact: Some((0.024, 0.0)),
            exact_is_global: true,
            vertex: None,
            face: None,
            edge: None,
        };
        assert_eq!(bands.judge(readings.bound(), Bound::ON), Agreement::Differs);
    }

    #[test]
    fn a_contradiction_never_agrees() {
        // Re-check of #2440: a nudged global reading of 5e-7 ± 4e-7 and a
        // face witness on the point contradict each other; neither the
        // lower bound nor the witness may then prove agreement.
        let bands = Bands {
            agree: 1e-6,
            differ: 1e-5,
        };
        let readings = Readings {
            mesh: 0.0,
            slack: 0.02,
            exact: Some((5e-7, 4e-7)),
            exact_is_global: true,
            vertex: None,
            face: Some(0.0),
            edge: None,
        };
        let bound = readings.bound();
        assert!(bound.contradicted, "{bound:?}");
        assert_eq!(bands.judge(Bound::ON, bound), Agreement::Undecided);
        // Read without mesh slack, the contradicted interval lies within the
        // agreement band: only the guard keeps it from agreeing as the
        // other body's reading, too.
        let no_slack = Readings {
            slack: 0.0,
            ..readings
        }
        .bound();
        assert!(no_slack.contradicted, "{no_slack:?}");
        assert!(no_slack.hi <= bands.agree, "{no_slack:?}");
        assert_eq!(bands.judge(no_slack, Bound::ON), Agreement::Undecided);
        assert_eq!(bands.judge(Bound::ON, no_slack), Agreement::Undecided);
    }

    #[test]
    fn an_edge_is_blended_only_where_every_deep_sample_is_off() {
        // Re-checks of #2440: [on, undecided, off] per edge. All on is
        // sharp; all off is blended; a mix, any undecided sample, or no
        // sample at all proves neither.
        let judge = |tallies: &[[usize; 3]]| {
            let s = edge_sharpness(tallies);
            (s.sharp, s.unproven, s.unsampled)
        };
        assert_eq!(judge(&[[7, 0, 0]]), (1, 0, 0));
        assert_eq!(judge(&[[0, 0, 7]]), (0, 0, 0));
        assert_eq!(judge(&[[6, 1, 0]]), (0, 1, 0));
        assert_eq!(judge(&[[0, 7, 0]]), (0, 1, 0));
        // One sample off an otherwise sharp edge: a pad or a notch over it.
        assert_eq!(judge(&[[6, 0, 1]]), (0, 1, 0));
        assert_eq!(judge(&[[3, 3, 1]]), (0, 1, 0));
        assert_eq!(judge(&[[0, 1, 6]]), (0, 1, 0));
        assert_eq!(judge(&[[0, 0, 0]]), (0, 0, 1));
        assert_eq!(
            judge(&[[7, 0, 0], [6, 1, 0], [0, 0, 7], [0, 0, 0]]),
            (1, 1, 1)
        );
    }

    /// A 40 × 40 × 10 box with an r10 bore through it about (20, 20).
    fn bored_box(topo: &mut Topology) -> SolidId {
        use remus_operations::boolean::{BooleanOp, boolean};
        use remus_operations::primitives::{make_box, make_cylinder};
        use remus_operations::transform::transform_solid;
        let block = make_box(topo, 40.0, 40.0, 10.0).unwrap();
        let bore = make_cylinder(topo, 10.0, 12.0).unwrap();
        transform_solid(
            topo,
            bore,
            &remus_math::mat::Mat4::translation(20.0, 20.0, -1.0),
        )
        .unwrap();
        boolean(topo, BooleanOp::Cut, block, bore).unwrap()
    }

    #[test]
    fn a_point_in_a_bore_between_trim_samples_is_off_the_cap() {
        // Re-check of #2440: the boundary test decides trim membership
        // against a 32-gon inscribed in the bore's rim. Halfway between the
        // chord (9.9518 from the axis) and the rim, a point on the cap's
        // plane lies 0.024 inside the bore, off the body, yet outside the
        // sampled hole wherever it falls between two samples.
        let mut topo = Topology::new();
        let solid = bored_box(&mut topo);
        let measured = measure(&topo, solid, 0.01).unwrap();
        let mut reader = Reader::new(&topo, solid, &measured.soup, 1e-8, 0.02, 1e-6);
        let bands = Bands {
            agree: 1e-6,
            differ: 1e-5,
        };
        let radius = 10.0 * 0.5 * (1.0 + (std::f64::consts::PI / 32.0).cos());
        for k in 0..256 {
            let angle = std::f64::consts::TAU * f64::from(k) / 256.0;
            let p = [
                radius.mul_add(angle.cos(), 20.0),
                radius.mul_add(angle.sin(), 20.0),
                10.0,
            ];
            assert_ne!(
                bands.judge(reader.read(p), Bound::ON),
                Agreement::Agrees,
                "{p:?} read as on the cap"
            );
        }
    }

    #[test]
    fn walked_or_conic_edges_keep_the_exact_query_local() {
        // Re-check of #2440: the exact query certifies trim membership and
        // boundary extrema only on line and circle trims; on the tee's
        // intersection edges it estimates them locally, though every face
        // is analytic.
        for branch_radius in [15.0, 10.0] {
            let mut topo = Topology::new();
            let part = crate::recipe::Part::PipeTee(crate::recipe::Tee {
                origin: [0.0; 3],
                run_radius: 15.0,
                branch_radius,
                half_length: 50.0,
                branch_height: 40.0,
                wall: None,
            });
            let solid = crate::build::construct(&mut topo, &part).unwrap();
            let faces = solid_faces(&topo, solid).unwrap();
            assert!(
                faces.iter().all(|&face| !matches!(
                    topo.face(face).unwrap().surface(),
                    FaceSurface::Nurbs(_)
                ))
            );
            assert!(!exact_is_global(&topo, solid), "branch {branch_radius}");
        }
        let mut topo = Topology::new();
        let solid = bored_box(&mut topo);
        assert!(exact_is_global(&topo, solid));
    }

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
