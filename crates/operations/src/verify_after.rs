//! Verify-after fallback for direct edits: the shared ladder and the
//! agreement check that accepts a result only when an independent
//! construction rebuilds it.
//!
//! Phase 2 of the direct-edit capability program
//! (`docs/roadmap/edit-capability-program.md`). A certificate stays the fast
//! path. When one refuses `unproven` (it could not prove the edit clear,
//! which is not a proof that it is not), the edit may try the rungs of a
//! [`Ladder`], each a candidate result built another way. A rung is accepted
//! only when [`bodies_agree`] finds it equal to a witness built by a second,
//! independent construction. Every rung runs in its own transaction; when
//! none is accepted the certificate's refusal is returned unchanged, so a
//! case the fallback cannot verify keeps its kind, code and reason on the
//! wire.
//!
//! A `limit` refusal is a proof the edit has no valid result and never
//! reaches a ladder. Drag-preview frames (display-only blends, see
//! [`crate::blend_ops::display_only_blends`]) skip the ladder: its witness
//! booleans and exact comparison cost far more than a frame may, so a frame
//! keeps the certificate's refusal and the commit runs the ladder.
//!
//! WASM module tier: `core` (the accepted result edits the live session's
//! topology, handles and journal through the edit that calls the ladder).

use remus_check::distance::{DistanceScratch, PreparedDistanceSolid};
use remus_math::compact_sort::CompactSort;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_entity_counts, solid_faces, solid_vertices};
use remus_topology::solid::SolidId;

use crate::OperationsError;
use crate::measure::solid_volume;
use crate::tessellate::{TriangleMesh, tessellate_solid};

mod layout;

use layout::{Agreement, layout_gap};

/// Mesh deflection of the agreement check, relative to the part diagonal.
pub const DEFLECTION_REL: f64 = 1e-4;
/// Volumes agree outright within this relative difference.
const VOLUME_EXACT_REL: f64 = 1e-12;
/// After a refined reading, volumes agree within this relative difference
/// plus the drift between the two readings.
const VOLUME_AGREE_REL: f64 = 1e-10;
/// A reading whose drift under refinement exceeds this relative bound is not
/// an exact (certified) reading, and cannot accept a result.
const VOLUME_DRIFT_REL: f64 = 1e-9;
/// Surface points of either body must lie within this fraction of the part
/// diagonal (plus [`SURFACE_ABS`]) of the other body's boundary.
pub const SURFACE_REL: f64 = 1e-7;
/// The absolute part of the surface band: twice the kernel's linear
/// tolerance.
pub const SURFACE_ABS: f64 = 2e-7;
/// At most this many mesh vertices per body join its B-rep vertices and edge
/// points in the surface check.
const SURFACE_MESH_POINTS: usize = 4000;
/// Interior points read on every edge, as fractions of its parameter range.
const EDGE_FRACTIONS: [f64; 3] = [0.25, 0.5, 0.75];

/// Why two bodies were not accepted as equal. Internal: a failed rung keeps
/// the certificate's refusal on the wire, and this only reaches the log.
#[derive(Debug)]
pub struct Disagreement(pub String);

impl From<OperationsError> for Disagreement {
    fn from(error: OperationsError) -> Self {
        Self(format!("verification could not run: {error}"))
    }
}

impl From<remus_topology::TopologyError> for Disagreement {
    fn from(error: remus_topology::TopologyError) -> Self {
        Self(format!("verification could not run: {error}"))
    }
}

pub fn disagree<T>(reason: impl Into<String>) -> Result<T, Disagreement> {
    Err(Disagreement(reason.into()))
}

/// A body's census: faces by surface type, its face/edge/vertex counts with
/// split edge chains joined ([`chain_vertices`]), and its shell sizes.
type Census = (Vec<(String, usize)>, (usize, usize, usize), Vec<usize>);

fn census(topo: &Topology, solid: SolidId) -> Result<Census, Disagreement> {
    let mut types = std::collections::BTreeMap::<String, usize>::new();
    let faces = solid_faces(topo, solid)?;
    for &face in &faces {
        *types
            .entry(topo.face(face)?.surface().type_tag().to_owned())
            .or_default() += 1;
    }
    let data = topo.solid(solid)?;
    let shells = std::iter::once(data.outer_shell())
        .chain(data.inner_shells().iter().copied())
        .map(|shell| Ok(topo.shell(shell)?.faces().len()))
        .collect::<Result<Vec<_>, remus_topology::TopologyError>>()?;
    let (f, e, v) = solid_entity_counts(topo, solid)?;
    let joined = chain_vertices(topo, solid)?.len();
    Ok((
        types.into_iter().collect(),
        (f, e.saturating_sub(joined), v.saturating_sub(joined)),
        shells,
    ))
}

/// The vertices (by index) that only split one edge chain: exactly two
/// edges meet there, on one carrier (collinear lines, or arcs of one
/// circle), between the same two faces. A boolean leaves such splits where
/// a rebuild keeps one edge; neither changes the body, so the census joins
/// them.
fn chain_vertices(
    topo: &Topology,
    solid: SolidId,
) -> Result<std::collections::BTreeSet<usize>, Disagreement> {
    use remus_topology::edge::EdgeCurve;
    let tolerance = remus_math::tolerance::Tolerance::new();
    let edge_faces = remus_topology::explorer::edge_to_face_map(topo, solid)?;
    let mut incident =
        std::collections::BTreeMap::<usize, Vec<remus_topology::edge::EdgeId>>::new();
    for edge in solid_edges(topo, solid)? {
        let data = topo.edge(edge)?;
        if data.start() == data.end() {
            continue;
        }
        incident.entry(data.start().index()).or_default().push(edge);
        incident.entry(data.end().index()).or_default().push(edge);
    }
    let faces_of = |edge: remus_topology::edge::EdgeId| {
        let mut faces: Vec<usize> = edge_faces
            .get(&edge.index())
            .map(|faces| faces.iter().map(|face| face.index()).collect())
            .unwrap_or_default();
        faces.compact_sort_unstable();
        faces
    };
    let mut joined = std::collections::BTreeSet::new();
    for (&vertex, edges) in &incident {
        let [first, second] = edges.as_slice() else {
            continue;
        };
        if first == second || faces_of(*first) != faces_of(*second) {
            continue;
        }
        let (a, b) = (topo.edge(*first)?, topo.edge(*second)?);
        let same_carrier = if matches!((a.curve(), b.curve()), (EdgeCurve::Line, EdgeCurve::Line)) {
            let direction = |edge: &remus_topology::edge::Edge| -> Result<_, Disagreement> {
                Ok(topo.vertex(edge.end())?.point() - topo.vertex(edge.start())?.point())
            };
            let (da, db) = (direction(a)?, direction(b)?);
            da.cross(db).length() <= tolerance.angular * da.length() * db.length()
        } else if let (EdgeCurve::Circle(ca), EdgeCurve::Circle(cb)) = (a.curve(), b.curve()) {
            (ca.center() - cb.center()).length() <= tolerance.linear
                && (ca.radius() - cb.radius()).abs() <= tolerance.linear
                && ca.normal().cross(cb.normal()).length() <= tolerance.angular
        } else {
            // Other carriers are never joined: their splits count as edges.
            false
        };
        if same_carrier {
            joined.insert(vertex);
        }
    }
    Ok(joined)
}

pub fn diagonal(topo: &Topology, solid: SolidId) -> Result<f64, Disagreement> {
    let bounds = crate::measure::solid_bounding_box(topo, solid)?;
    let diagonal = (bounds.max - bounds.min).length();
    if diagonal.is_finite() && diagonal > 0.0 {
        Ok(diagonal)
    } else {
        disagree("body has no extent")
    }
}

/// Strictly valid, and meshed closed and manifold.
pub fn sound(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    which: &str,
) -> Result<TriangleMesh, Disagreement> {
    let report = crate::validate::validate_solid(topo, solid)?;
    if !report.is_valid() {
        return disagree(format!(
            "{which} has {} validation errors",
            report.error_count()
        ));
    }
    let mesh = tessellate_solid(topo, solid, deflection)?;
    if crate::tessellate::boundary_edge_count(&mesh) != 0
        || crate::tessellate::non_manifold_edge_count(&mesh) != 0
    {
        return disagree(format!("{which} does not mesh closed and manifold"));
    }
    Ok(mesh)
}

/// SplitMix64 step: the seeded start of each body's mesh-vertex stride.
const fn mix(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Every surface point of `from` (every B-rep vertex, [`EDGE_FRACTIONS`]
/// of every edge, and its mesh vertices at a seeded stride) lies within its
/// own allowance ([`Agreement`]) of `to`'s boundary, by exact point-to-solid
/// distance. Mesh vertices lie on the exact surface, so equal bodies read
/// zero up to their tolerances whatever their face splits or meshes.
#[allow(clippy::too_many_arguments)]
fn surface_gap(
    from_topo: &Topology,
    from: SolidId,
    mesh: &TriangleMesh,
    to_topo: &Topology,
    to: SolidId,
    agreement: &Agreement<'_>,
    seed: u64,
    which: &str,
) -> Result<(), Disagreement> {
    let points = surface_points(from_topo, from, mesh, seed)?;
    let mut gauge = BoundaryGauge::new(to_topo, to, agreement.base())?;
    for point in points {
        let distance = gauge.distance(point)?;
        let allow = agreement.at(point);
        if distance > allow {
            return disagree(format!(
                "surfaces differ: a point of the {which} lies {distance:e} off the other (allowed {allow:e})"
            ));
        }
    }
    Ok(())
}

/// A body's surface points: every B-rep vertex, [`EDGE_FRACTIONS`] of every
/// edge, and its mesh vertices at a stride from a seeded start (at most
/// [`SURFACE_MESH_POINTS`]).
pub fn surface_points(
    from_topo: &Topology,
    from: SolidId,
    mesh: &TriangleMesh,
    seed: u64,
) -> Result<Vec<Point3>, Disagreement> {
    let mut points: Vec<Point3> = Vec::new();
    for vertex in solid_vertices(from_topo, from)? {
        points.push(from_topo.vertex(vertex)?.point());
    }
    for edge in solid_edges(from_topo, from)? {
        let data = from_topo.edge(edge)?;
        let start = from_topo.vertex(data.start())?.point();
        let end = from_topo.vertex(data.end())?.point();
        let Ok((t0, t1)) = data.strict_domain() else {
            return disagree("an edge has no authoritative parameter range");
        };
        if !(t0.is_finite() && t1.is_finite()) {
            return disagree("an edge has no finite parameter range");
        }
        for fraction in EDGE_FRACTIONS {
            points.push(data.curve().evaluate_with_endpoints(
                (t1 - t0).mul_add(fraction, t0),
                start,
                end,
            ));
        }
    }
    let stride = mesh.positions.len().div_ceil(SURFACE_MESH_POINTS).max(1);
    #[allow(clippy::cast_possible_truncation)]
    let first = (mix(seed) % stride as u64) as usize;
    points.extend(mesh.positions.iter().skip(first).step_by(stride).copied());
    Ok(points)
}

/// Exact distances from points to one body's boundary, as an upper bound.
///
/// A point on an edge or vertex of the body can leave a trim test
/// undecided; it is re-read from points nudged a tenth of the band along
/// fixed directions, and the nudge added back, so a reading stays an upper
/// bound. A point no nudge can read counts only when the classifier's
/// boundary test puts it within the band (and then reads as the band);
/// otherwise the reading fails.
pub struct BoundaryGauge<'a> {
    topo: &'a Topology,
    solid: SolidId,
    band: f64,
    prepared: PreparedDistanceSolid<'a>,
    scratch: DistanceScratch,
    boundary: Option<remus_check::classify::PreparedSolid<'a>>,
}

impl<'a> BoundaryGauge<'a> {
    pub fn new(topo: &'a Topology, solid: SolidId, band: f64) -> Result<Self, Disagreement> {
        let prepared = PreparedDistanceSolid::prepare(topo, solid)
            .map_err(|error| Disagreement(format!("distance preparation failed: {error}")))?;
        Ok(Self {
            topo,
            solid,
            band,
            prepared,
            scratch: DistanceScratch::new(),
            boundary: None,
        })
    }

    /// An upper bound on the distance from `point` to the body's boundary.
    pub fn distance(&mut self, point: Point3) -> Result<f64, Disagreement> {
        if !point.0.iter().all(|value| value.is_finite()) {
            return disagree("a surface point is not finite");
        }
        let nudge = 0.1 * self.band;
        let nudged = |point: Point3, index: usize| {
            let [x, y, z] = NUDGES[index];
            Point3::new(
                nudge.mul_add(x, point.x()),
                nudge.mul_add(y, point.y()),
                nudge.mul_add(z, point.z()),
            )
        };
        let (prepared, scratch) = (&self.prepared, &mut self.scratch);
        let read = (0..NUDGES.len()).find_map(|index| {
            let moved = if index == 0 { 0.0 } else { nudge };
            prepared
                .query(nudged(point, index), scratch)
                .ok()
                .map(|result| result.distance + moved)
        });
        let distance = if let Some(distance) = read {
            distance
        } else {
            if self.boundary.is_none() {
                self.boundary = Some(
                    remus_check::classify::PreparedSolid::prepare(self.topo, self.solid).map_err(
                        |error| Disagreement(format!("boundary preparation failed: {error}")),
                    )?,
                );
            }
            let band = self.band;
            let on_boundary = self.boundary.as_ref().is_some_and(|solid| {
                (0..NUDGES.len()).any(|index| {
                    let within = if index == 0 { band } else { band - nudge };
                    solid
                        .is_point_on_boundary(nudged(point, index), within)
                        .unwrap_or(false)
                })
            });
            if !on_boundary {
                return disagree("a surface point could not be measured");
            }
            band
        };
        if !distance.is_finite() {
            return disagree("a surface distance is not finite");
        }
        Ok(distance)
    }
}

/// Nudge directions for surface points a distance query cannot read: none,
/// then three fixed unit vectors.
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

/// Accept `candidate` as equal to `witness` only when all of these hold:
///
/// - both are strictly valid and mesh closed and manifold;
/// - their face census by surface type, face/edge/vertex counts and shell
///   sizes match;
/// - their volumes agree within `1e-12` relative, or within `1e-10`
///   relative plus the drift of a reading refined four times, and that drift
///   is below `1e-9` relative (an exact reading: an approximate one moves);
/// - every surface point of each (B-rep vertices, three points per edge,
///   strided mesh vertices from a seeded start) lies within its own
///   allowance of the other's boundary, by exact point-to-solid distance:
///   twice the kernel's linear tolerance, or twice the tolerance a vertex
///   or edge of either body states at points certainly within reach of it,
///   plus a few roundings of the largest coordinate ([`Agreement`]); one
///   loose entity loosens the comparison only along itself;
/// - their layouts match within those allowances ([`layout_gap`]): each
///   one's vertices are the other's (a vertex that only splits an edge chain
///   lies on the other's edges), and its edges are covered by the other's,
///   piece by piece under certified bounds, never samples.
///
/// # Errors
///
/// A [`Disagreement`] naming the first check that failed, or that could not
/// run.
pub fn bodies_agree(
    candidate_topo: &Topology,
    candidate: SolidId,
    witness_topo: &Topology,
    witness: SolidId,
    seed: u64,
) -> Result<(), Disagreement> {
    let diagonal = diagonal(witness_topo, witness)?.max(diagonal(candidate_topo, candidate)?);
    let deflection = diagonal * DEFLECTION_REL;
    let candidate_mesh = sound(candidate_topo, candidate, deflection, "the result")?;
    let witness_mesh = sound(witness_topo, witness, deflection, "the witness")?;

    let (candidate_census, witness_census) = (
        census(candidate_topo, candidate)?,
        census(witness_topo, witness)?,
    );
    if candidate_census != witness_census {
        return disagree(format!(
            "census differs: result {candidate_census:?}, witness {witness_census:?}"
        ));
    }

    let candidate_volume = solid_volume(candidate_topo, candidate, deflection)?;
    let witness_volume = solid_volume(witness_topo, witness, deflection)?;
    let mean = 0.5 * (candidate_volume.abs() + witness_volume.abs());
    if !(mean.is_finite() && mean > 0.0) {
        return disagree("volume is not positive");
    }
    if (candidate_volume - witness_volume).abs() > VOLUME_EXACT_REL * mean {
        let fine = 0.25 * deflection;
        let candidate_fine = solid_volume(candidate_topo, candidate, fine)?;
        let witness_fine = solid_volume(witness_topo, witness, fine)?;
        let drift =
            (candidate_fine - candidate_volume).abs() + (witness_fine - witness_volume).abs();
        let difference = (candidate_fine - witness_fine).abs();
        if drift > VOLUME_DRIFT_REL * mean {
            return disagree(format!("volume reading is not exact (drift {drift:e})"));
        }
        if difference > VOLUME_AGREE_REL.mul_add(mean, drift) {
            return disagree(format!(
                "volume differs: result {candidate_fine}, witness {witness_fine}"
            ));
        }
    }

    let agreement = Agreement::new(candidate_topo, candidate, witness_topo, witness)?;
    surface_gap(
        candidate_topo,
        candidate,
        &candidate_mesh,
        witness_topo,
        witness,
        &agreement,
        seed,
        "result",
    )?;
    surface_gap(
        witness_topo,
        witness,
        &witness_mesh,
        candidate_topo,
        candidate,
        &agreement,
        seed ^ 0x5EED,
        "witness",
    )?;
    layout_gap(
        candidate_topo,
        candidate,
        witness_topo,
        witness,
        &agreement,
        "result",
    )?;
    layout_gap(
        witness_topo,
        witness,
        candidate_topo,
        candidate,
        &agreement,
        "witness",
    )?;
    Ok(())
}

/// How a candidate compares with a witness, for a caller that must tell a
/// geometric difference (the bodies are not the same solid) from a reading
/// that could not decide (a witness that does not build sound, or two
/// bodies equal as point sets whose B-rep layouts differ).
#[derive(Debug)]
pub enum Comparison {
    /// The bodies agree in every check of [`bodies_agree`].
    Same,
    /// The bodies differ as solids: their volumes, or a surface point of
    /// one off the other's boundary. Both read sound and exact.
    Different(String),
    /// The comparison could not decide: the witness is not sound, a
    /// reading is not exact, or the bodies agree as solids but their
    /// census or layout differ.
    Undecided(String),
}

/// Compare a candidate with a witness by the checks of [`bodies_agree`],
/// sorted by what a failure proves: the volume and surface checks run
/// before the census and layout, so a body that differs as a solid reads
/// [`Comparison::Different`] whatever its census, and one that agrees as a
/// solid but splits its faces or edges differently reads
/// [`Comparison::Undecided`]. The candidate is expected sound; when it is
/// not, the comparison is undecided too.
pub fn compare_bodies(
    candidate_topo: &Topology,
    candidate: SolidId,
    witness_topo: &Topology,
    witness: SolidId,
    seed: u64,
) -> Comparison {
    compare(candidate_topo, candidate, witness_topo, witness, seed, true)
}

/// [`compare_bodies`] as solids alone: soundness, volume and the two-way
/// surface distance, never the census or layout. For bodies whose faces
/// and vertices fall where two different constructions put them (each
/// cut by the same boxes, the cuts placing the vertices of closed curves
/// as they may), so only their point sets can be compared.
pub fn compare_shapes(
    candidate_topo: &Topology,
    candidate: SolidId,
    witness_topo: &Topology,
    witness: SolidId,
    seed: u64,
) -> Comparison {
    compare(
        candidate_topo,
        candidate,
        witness_topo,
        witness,
        seed,
        false,
    )
}

fn compare(
    candidate_topo: &Topology,
    candidate: SolidId,
    witness_topo: &Topology,
    witness: SolidId,
    seed: u64,
    layouts: bool,
) -> Comparison {
    let undecided = |Disagreement(reason)| Comparison::Undecided(reason);
    let read = || -> Result<Result<(), String>, Disagreement> {
        let diagonal = diagonal(witness_topo, witness)?.max(diagonal(candidate_topo, candidate)?);
        let deflection = diagonal * DEFLECTION_REL;
        let candidate_mesh = sound(candidate_topo, candidate, deflection, "the result")?;
        let witness_mesh = sound(witness_topo, witness, deflection, "the witness")?;
        let candidate_volume = solid_volume(candidate_topo, candidate, deflection)?;
        let witness_volume = solid_volume(witness_topo, witness, deflection)?;
        let mean = 0.5 * (candidate_volume.abs() + witness_volume.abs());
        if !(mean.is_finite() && mean > 0.0) {
            return disagree("volume is not positive");
        }
        if (candidate_volume - witness_volume).abs() > VOLUME_EXACT_REL * mean {
            let fine = 0.25 * deflection;
            let candidate_fine = solid_volume(candidate_topo, candidate, fine)?;
            let witness_fine = solid_volume(witness_topo, witness, fine)?;
            let drift =
                (candidate_fine - candidate_volume).abs() + (witness_fine - witness_volume).abs();
            if drift > VOLUME_DRIFT_REL * mean {
                return disagree(format!("volume reading is not exact (drift {drift:e})"));
            }
            if (candidate_fine - witness_fine).abs() > VOLUME_AGREE_REL.mul_add(mean, drift) {
                return Ok(Err(format!(
                    "volume differs: result {candidate_fine}, witness {witness_fine}"
                )));
            }
        }
        let agreement = Agreement::new(candidate_topo, candidate, witness_topo, witness)?;
        for (from_topo, from, mesh, to_topo, to, salt, which) in [
            (
                candidate_topo,
                candidate,
                &candidate_mesh,
                witness_topo,
                witness,
                0,
                "result",
            ),
            (
                witness_topo,
                witness,
                &witness_mesh,
                candidate_topo,
                candidate,
                0x5EED,
                "witness",
            ),
        ] {
            if let Err(Disagreement(reason)) = surface_gap(
                from_topo,
                from,
                mesh,
                to_topo,
                to,
                &agreement,
                seed ^ salt,
                which,
            ) {
                // A surface reading that could not run decides nothing.
                if reason.starts_with("surfaces differ") {
                    return Ok(Err(reason));
                }
                return disagree(reason);
            }
        }
        if !layouts {
            return Ok(Ok(()));
        }
        let (candidate_census, witness_census) = (
            census(candidate_topo, candidate)?,
            census(witness_topo, witness)?,
        );
        if candidate_census != witness_census {
            return disagree(format!(
                "census differs: result {candidate_census:?}, witness {witness_census:?}"
            ));
        }
        layout_gap(
            candidate_topo,
            candidate,
            witness_topo,
            witness,
            &agreement,
            "result",
        )?;
        layout_gap(
            witness_topo,
            witness,
            candidate_topo,
            candidate,
            &agreement,
            "witness",
        )?;
        Ok(Ok(()))
    };
    match read() {
        Ok(Ok(())) => Comparison::Same,
        Ok(Err(reason)) => Comparison::Different(reason),
        Err(disagreement) => undecided(disagreement),
    }
}

/// One shared fallback ladder for an edit whose certificate refused
/// `unproven`. See the module docs.
pub struct Ladder {
    refusal: OperationsError,
    /// Why each rung tried so far was not accepted.
    declined: Vec<String>,
}

impl Ladder {
    /// A ladder after the certificate's `refusal`. The refusal itself when it is
    /// not `unproven` (a proven limit, unsupported geometry, invalid input),
    /// so no rung may run.
    pub fn after(refusal: OperationsError) -> Result<Self, OperationsError> {
        if refusal.refusal_kind() != crate::RefusalKind::Unproven {
            return Err(refusal);
        }
        Ok(Self {
            refusal,
            declined: Vec::new(),
        })
    }

    /// A ladder after a refusal that says the move shrinks an edge of the
    /// source to nothing. That is a limit of the source's own topology, not
    /// of the edit: the body the move ends on may still be an ordinary one
    /// without that edge, which only a rung that builds another topology
    /// can find. Any other refusal is returned.
    pub fn after_lost_edge(refusal: OperationsError) -> Result<Self, OperationsError> {
        if matches!(
            &refusal,
            OperationsError::Offset(remus_offset::OffsetError::TopologyChange {
                kind: crate::RefusalKind::Limit,
                edge: Some(_),
                ..
            })
        ) {
            Ok(Self {
                refusal,
                declined: Vec::new(),
            })
        } else {
            Err(refusal)
        }
    }

    /// Whether rungs may run here: not on a display-only preview frame.
    fn may_climb() -> bool {
        !crate::blend_ops::display_only_blends()
    }

    /// Try one rung in its own transaction. `rung` builds the candidate and
    /// verifies it (for example with [`bodies_agree`] against an independent
    /// witness), returning `Ok(None)` or an error when it cannot be
    /// accepted. Every failure is rolled back.
    pub fn rung<T>(
        &mut self,
        topo: &mut Topology,
        name: &str,
        rung: impl FnOnce(&mut Topology) -> Result<T, Disagreement>,
    ) -> Option<T> {
        if !Self::may_climb() {
            return None;
        }
        let outcome = remus_topology::transaction::run_transacted(topo, |topo| {
            rung(topo).map_err(|Disagreement(reason)| OperationsError::EditRefused {
                kind: crate::RefusalKind::Unproven,
                reason,
            })
        });
        match outcome {
            Ok(value) => Some(value),
            Err(error) => {
                log::debug!("verify-after rung {name} declined: {error}");
                self.declined.push(format!("{name}: {error}"));
                None
            }
        }
    }

    /// The certificate's refusal, unchanged: no rung was accepted.
    pub fn refuse(self) -> OperationsError {
        self.refusal
    }

    /// Why each rung tried was declined (tests and diagnostics).
    #[cfg(test)]
    pub fn declined(&self) -> &[String] {
        &self.declined
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use remus_math::mat::Mat4;

    use super::*;
    use crate::boolean::{BooleanOp, boolean};
    use crate::primitives::{make_box, make_cylinder};
    use crate::transform::transform_solid;

    /// A block with a boss over its corner (the direct-edit generator's
    /// seed 2), the boss `grow` past its radius.
    fn plate_with(topo: &mut Topology, grow: f64) -> SolidId {
        let block = make_box(topo, 55.5, 33.0, 30.0).unwrap();
        transform_solid(topo, block, &Mat4::translation(-33.5, -39.5, 0.0)).unwrap();
        let boss = make_cylinder(topo, 11.25 + grow, 20.5).unwrap();
        transform_solid(topo, boss, &Mat4::translation(28.25, 0.25, 0.0)).unwrap();
        let fused = boolean(topo, BooleanOp::Fuse, block, boss).unwrap();
        crate::heal::unify_faces_checked(topo, fused).unwrap();
        fused
    }

    fn plate(topo: &mut Topology) -> SolidId {
        plate_with(topo, 0.0)
    }

    #[test]
    fn a_body_agrees_with_its_independent_rebuild() {
        let (mut a, mut b) = (Topology::new(), Topology::new());
        let (first, second) = (plate(&mut a), plate(&mut b));
        bodies_agree(&a, first, &b, second, 7).unwrap();
    }

    /// A notch 0.01 deep in the block top changes the volume by 7e-7 of it,
    /// far above the exact readings' agreement.
    #[test]
    fn a_shallow_notch_is_a_disagreement() {
        let (mut a, mut b) = (Topology::new(), Topology::new());
        let first = plate(&mut a);
        let second = plate(&mut b);
        let notch = make_box(&mut b, 2.0, 2.0, 0.01).unwrap();
        transform_solid(&mut b, notch, &Mat4::translation(-20.0, -20.0, 29.99)).unwrap();
        let notched = boolean(&mut b, BooleanOp::Cut, second, notch).unwrap();
        let reason = bodies_agree(&a, first, &b, notched, 7).unwrap_err().0;
        assert!(
            reason.contains("census") || reason.contains("differ"),
            "{reason}"
        );
    }

    /// The same body with its boss 1e-5 wider: same census, but the volume
    /// and surfaces are read exactly enough to tell.
    #[test]
    fn a_slightly_wider_boss_is_a_disagreement() {
        let (mut a, mut b) = (Topology::new(), Topology::new());
        let first = plate(&mut a);
        let second = plate_with(&mut b, 1e-5);
        let reason = bodies_agree(&a, first, &b, second, 7).unwrap_err().0;
        assert!(reason.contains("differ"), "{reason}");
    }

    /// Review of #2157, finding 4: two cubes 100 000 on a side, one moved
    /// 0.0078125 along x. Volumes, census and every surface point agreed
    /// within the old band (a tenth of a millionth of the diagonal, 0.017
    /// here); the band is now the bodies' own tolerance, which tells them
    /// apart at any size. The cube agrees with itself rebuilt.
    #[test]
    fn a_large_body_moved_a_hair_is_a_disagreement() {
        let cube = |topo: &mut Topology, x: f64| {
            let cube = make_box(topo, 1e5, 1e5, 1e5).unwrap();
            transform_solid(topo, cube, &Mat4::translation(x, 0.0, 0.0)).unwrap();
            cube
        };
        let (mut a, mut b, mut c) = (Topology::new(), Topology::new(), Topology::new());
        let (first, moved, same) = (
            cube(&mut a, 0.0),
            cube(&mut b, 0.007_812_5),
            cube(&mut c, 0.0),
        );
        let reason = bodies_agree(&a, first, &b, moved, 7).unwrap_err().0;
        assert!(reason.contains("differ"), "{reason}");
        bodies_agree(&a, first, &c, same, 7).unwrap();
    }

    /// Review of #2157, finding 4: two boxes with a square imprinted on
    /// their top in different places have one surface and one census; their
    /// layouts differ, so they disagree. The same imprint in the same place
    /// agrees.
    #[test]
    fn an_imprint_elsewhere_is_a_disagreement() {
        let imprinted = |topo: &mut Topology, x: f64| {
            let block = make_box(topo, 40.0, 30.0, 10.0).unwrap();
            let top = solid_faces(topo, block)
                .unwrap()
                .into_iter()
                .find(|&face| {
                    topo.face(face)
                        .unwrap()
                        .effective_plane_normal()
                        .is_some_and(|normal| normal.z() > 0.5)
                })
                .unwrap();
            let square = [[x, 10.0], [x + 4.0, 10.0], [x + 4.0, 14.0], [x, 14.0]]
                .map(|[x, y]| Point3::new(x, y, 10.0));
            crate::imprint::imprint_planar_polygon(topo, block, top, &square)
                .unwrap()
                .solid
        };
        let (mut a, mut b, mut c) = (Topology::new(), Topology::new(), Topology::new());
        let (first, elsewhere, same) = (
            imprinted(&mut a, 10.0),
            imprinted(&mut b, 20.0),
            imprinted(&mut c, 10.0),
        );
        let reason = bodies_agree(&a, first, &b, elsewhere, 7).unwrap_err().0;
        assert!(reason.contains("layouts differ"), "{reason}");
        bodies_agree(&a, first, &c, same, 7).unwrap();
    }

    /// A 40 × 30 × 10 box with the square `x ∈ [10, 30]`, `y ∈ [5, 25]`
    /// imprinted on its top, its side on `y = 5` replaced by a degree-1
    /// rational curve with the same ends through `points` (fractions along
    /// the side and offsets into the square) over `knots`.
    fn imprint_with_bent_side(topo: &mut Topology, bend: Option<(&[f64], &[[f64; 2]])>) -> SolidId {
        let block = make_box(topo, 40.0, 30.0, 10.0).unwrap();
        let top = solid_faces(topo, block)
            .unwrap()
            .into_iter()
            .find(|&face| {
                topo.face(face)
                    .unwrap()
                    .effective_plane_normal()
                    .is_some_and(|normal| normal.z() > 0.5)
            })
            .unwrap();
        let square = [[10.0, 5.0], [30.0, 5.0], [30.0, 25.0], [10.0, 25.0]]
            .map(|[x, y]| Point3::new(x, y, 10.0));
        let solid = crate::imprint::imprint_planar_polygon(topo, block, top, &square)
            .unwrap()
            .solid;
        let Some((knots, points)) = bend else {
            return solid;
        };
        let side = solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .find(|&edge| {
                let data = topo.edge(edge).unwrap();
                let a = topo.vertex(data.start()).unwrap().point();
                let b = topo.vertex(data.end()).unwrap().point();
                [a, b]
                    .iter()
                    .all(|p| (p.y() - 5.0).abs() < 1e-12 && (p.z() - 10.0).abs() < 1e-12)
                    && ((a.x() - b.x()).abs() - 20.0).abs() < 1e-12
            })
            .unwrap();
        let data = topo.edge(side).unwrap();
        let a = topo.vertex(data.start()).unwrap().point();
        let b = topo.vertex(data.end()).unwrap().point();
        let mut control = vec![a];
        control.extend(points.iter().map(|&[along, into]| {
            Point3::new((b.x() - a.x()).mul_add(along, a.x()), 5.0 + into, 10.0)
        }));
        control.push(b);
        let weights = vec![1.0; control.len()];
        let nurbs =
            remus_math::nurbs::curve::NurbsCurve::new(1, knots.to_vec(), control, weights).unwrap();
        let shaped = topo.edge_mut(side).unwrap();
        shaped.set_curve(remus_topology::edge::EdgeCurve::NurbsCurve(nurbs));
        shaped.set_trim(Some((0.0, 1.0)));
        solid
    }

    /// Re-check of #2157, finding 2: one side of the imprint bent 0.5 into
    /// the square at `t = 0.4375`, between the points the earlier check
    /// read, against the straight side: one surface, one census and one
    /// volume, but the bent side is not on the other's edges.
    #[test]
    fn a_bent_imprint_side_is_a_disagreement() {
        let (mut a, mut b) = (Topology::new(), Topology::new());
        let straight = imprint_with_bent_side(&mut a, None);
        let knots = [0.0, 0.0, 0.4, 0.4375, 0.47, 1.0, 1.0];
        let bent = imprint_with_bent_side(
            &mut b,
            Some((&knots, &[[0.4, 0.0], [0.4375, 0.5], [0.47, 0.0]])),
        );
        let reason = bodies_agree(&a, straight, &b, bent, 7).unwrap_err().0;
        assert!(reason.contains("layouts differ"), "{reason}");
    }

    /// Re-check of #2157, finding 5: two copies of an imprint whose side is
    /// one degree-1 rational curve with a 4-unit bend on a base 0.2 wide,
    /// the same control points over different inner knots (`[0.2, 0.25, 0.3]` and
    /// `[0.4001, 0.4002, 0.4003]`): the same edge, parameterized two ways,
    /// with its peak between the samples the earlier index read. They
    /// agree; the bend against a straight side does not.
    #[test]
    fn a_reparameterized_edge_agrees() {
        let points = [[0.495, 0.0], [0.5, 4.0], [0.505, 0.0]];
        let (mut a, mut b, mut c) = (Topology::new(), Topology::new(), Topology::new());
        let first = imprint_with_bent_side(
            &mut a,
            Some((&[0.0, 0.0, 0.2, 0.25, 0.3, 1.0, 1.0], &points)),
        );
        let second = imprint_with_bent_side(
            &mut b,
            Some((&[0.0, 0.0, 0.4001, 0.4002, 0.4003, 1.0, 1.0], &points)),
        );
        let straight = imprint_with_bent_side(&mut c, None);
        bodies_agree(&a, first, &b, second, 7).unwrap();
        bodies_agree(&b, second, &a, first, 7).unwrap();
        let reason = bodies_agree(&a, first, &c, straight, 7).unwrap_err().0;
        assert!(reason.contains("differ"), "{reason}");
    }

    /// Re-check of #2157, finding 3: two cubes 100 on a side, one moved
    /// 0.0078125 along x, with one vertex's tolerance raised to 0.01. That
    /// vertex loosens the comparison only around itself, so the rest of the
    /// moved cube is told apart; the loose cube agrees with itself.
    #[test]
    fn one_loose_vertex_does_not_mask_a_shift() {
        let cube = |topo: &mut Topology, x: f64, loose: bool| {
            let cube = make_box(topo, 100.0, 100.0, 100.0).unwrap();
            transform_solid(topo, cube, &Mat4::translation(x, 0.0, 0.0)).unwrap();
            if loose {
                let vertex = solid_vertices(topo, cube).unwrap()[0];
                topo.vertex_mut(vertex)
                    .unwrap()
                    .set_tolerance(0.01)
                    .unwrap();
            }
            cube
        };
        let (mut a, mut b, mut c) = (Topology::new(), Topology::new(), Topology::new());
        let (first, moved, same) = (
            cube(&mut a, 0.0, true),
            cube(&mut b, 0.007_812_5, false),
            cube(&mut c, 0.0, true),
        );
        let reason = bodies_agree(&a, first, &b, moved, 7).unwrap_err().0;
        assert!(reason.contains("differ"), "{reason}");
        let reason = bodies_agree(&b, moved, &a, first, 7).unwrap_err().0;
        assert!(reason.contains("differ"), "{reason}");
        bodies_agree(&a, first, &c, same, 7).unwrap();
    }

    /// Re-check 2 of #2157: a loose rim lends its tolerance only along
    /// itself. Two R20 × 10 cylinders with a 4 × 4 pocket 1 deep in the
    /// centre of their tops, the top rim of each stating a tolerance of
    /// 0.01 and one pocket moved 0.0078125 along `x` (the same volume),
    /// disagree. The rim's box holds the whole pocket, but no point of the
    /// pocket comes within reach of the rim.
    #[test]
    fn a_loose_rim_does_not_mask_a_moved_pocket() {
        let body = |topo: &mut Topology, shift: f64| {
            let cylinder = make_cylinder(topo, 20.0, 10.0).unwrap();
            let tool = make_box(topo, 4.0, 4.0, 2.0).unwrap();
            transform_solid(topo, tool, &Mat4::translation(shift - 2.0, -2.0, 9.0)).unwrap();
            let solid = boolean(topo, BooleanOp::Cut, cylinder, tool).unwrap();
            let rim = solid_edges(topo, solid)
                .unwrap()
                .into_iter()
                .filter(|&edge| {
                    let data = topo.edge(edge).unwrap();
                    matches!(data.curve(), remus_topology::edge::EdgeCurve::Circle(circle)
                        if (circle.center().z() - 10.0).abs() < 1e-12)
                })
                .collect::<Vec<_>>();
            assert!(!rim.is_empty(), "the top rim");
            for edge in rim {
                topo.edge_mut(edge)
                    .unwrap()
                    .set_tolerance(Some(0.01))
                    .unwrap();
            }
            solid
        };
        let (mut a, mut b, mut c) = (Topology::new(), Topology::new(), Topology::new());
        let (first, moved, same) = (
            body(&mut a, 0.0),
            body(&mut b, 0.007_812_5),
            body(&mut c, 0.0),
        );
        let reason = bodies_agree(&a, first, &b, moved, 7).unwrap_err().0;
        assert!(reason.contains("differ"), "{reason}");
        let reason = bodies_agree(&b, moved, &a, first, 7).unwrap_err().0;
        assert!(reason.contains("differ"), "{reason}");
        bodies_agree(&a, first, &c, same, 7).unwrap();
        // The layouts alone disagree too: the pocket's rim is not on the
        // other's edges.
        let agreement = Agreement::new(&a, first, &b, moved).unwrap();
        for (from_topo, from, to_topo, to) in [(&a, first, &b, moved), (&b, moved, &a, first)] {
            let reason = layout_gap(from_topo, from, to_topo, to, &agreement, "body")
                .unwrap_err()
                .0;
            assert!(reason.contains("differ"), "{reason}");
        }
    }

    #[test]
    fn only_an_unproven_refusal_starts_a_ladder() {
        for kind in [
            crate::RefusalKind::Limit,
            crate::RefusalKind::Unsupported,
            crate::RefusalKind::InvalidInput,
        ] {
            let refusal = OperationsError::EditRefused {
                kind,
                reason: "certificate".into(),
            };
            let back = Ladder::after(refusal).err().expect("no ladder");
            assert_eq!(back.refusal_kind(), kind);
        }
        let refusal = OperationsError::EditRefused {
            kind: crate::RefusalKind::Unproven,
            reason: "certificate".into(),
        };
        let mut ladder = Ladder::after(refusal).expect("a ladder");
        let mut topo = Topology::new();
        let declined = ladder.rung(&mut topo, "declines", |topo| -> Result<(), _> {
            make_box(topo, 1.0, 1.0, 1.0)?;
            Err(Disagreement("no".into()))
        });
        assert!(declined.is_none());
        assert_eq!(topo.num_solids(), 0, "a declined rung is rolled back");
        assert_eq!(ladder.declined().len(), 1);
        assert_eq!(ladder.refuse().to_string(), "invalid input: certificate");
    }

    /// A limit that names a lost edge starts the ladder that may drop it;
    /// every other limit, and every other kind of refusal, stands.
    #[test]
    fn only_a_lost_edge_starts_a_ladder_after_a_limit() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let edge = remus_topology::explorer::solid_edges(&topo, solid).unwrap()[0];
        let refusal = |kind, edge| {
            OperationsError::Offset(remus_offset::OffsetError::TopologyChange {
                kind,
                face: None,
                edge,
                reason: "collapsed".into(),
            })
        };
        assert!(Ladder::after_lost_edge(refusal(crate::RefusalKind::Limit, Some(edge))).is_ok());
        for (kind, edge) in [
            (crate::RefusalKind::Limit, None),
            (crate::RefusalKind::Unsupported, Some(edge)),
            (crate::RefusalKind::InvalidInput, Some(edge)),
        ] {
            let back = Ladder::after_lost_edge(refusal(kind, edge))
                .err()
                .expect("no ladder");
            assert_eq!(back.refusal_kind(), kind);
        }
    }

    #[test]
    fn a_preview_frame_climbs_no_rung() {
        let refusal = OperationsError::EditRefused {
            kind: crate::RefusalKind::Unproven,
            reason: "certificate".into(),
        };
        let mut ladder = Ladder::after(refusal).expect("a ladder");
        let mut topo = Topology::new();
        let ran = std::cell::Cell::new(false);
        let outcome = crate::blend_ops::display_only_scope(|| {
            ladder.rung(&mut topo, "skipped", |_| {
                ran.set(true);
                Ok(())
            })
        });
        assert!(outcome.is_none() && !ran.get());
        assert!(ladder.declined().is_empty());
    }
}
