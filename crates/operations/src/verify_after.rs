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

/// Mesh deflection of the agreement check, relative to the part diagonal.
const DEFLECTION_REL: f64 = 1e-4;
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
const SURFACE_REL: f64 = 1e-7;
/// The absolute part of the surface band: twice the kernel's linear
/// tolerance.
const SURFACE_ABS: f64 = 2e-7;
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

fn disagree<T>(reason: impl Into<String>) -> Result<T, Disagreement> {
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
    let joined = chain_vertices(topo, solid)?;
    Ok((
        types.into_iter().collect(),
        (f, e.saturating_sub(joined), v.saturating_sub(joined)),
        shells,
    ))
}

/// How many vertices only split one edge chain: exactly two edges meet
/// there, on one carrier (collinear lines, or arcs of one circle), between
/// the same two faces. A boolean leaves such splits where a rebuild keeps
/// one edge; neither changes the body, so the census joins them.
fn chain_vertices(topo: &Topology, solid: SolidId) -> Result<usize, Disagreement> {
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
    let mut joined = 0;
    for edges in incident.values() {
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
            joined += 1;
        }
    }
    Ok(joined)
}

fn diagonal(topo: &Topology, solid: SolidId) -> Result<f64, Disagreement> {
    let bounds = crate::measure::solid_bounding_box(topo, solid)?;
    let diagonal = (bounds.max - bounds.min).length();
    if diagonal.is_finite() && diagonal > 0.0 {
        Ok(diagonal)
    } else {
        disagree("body has no extent")
    }
}

/// Strictly valid, and meshed closed and manifold.
fn sound(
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

/// The worst distance from `from`'s surface points (every B-rep vertex,
/// [`EDGE_FRACTIONS`] of every edge, and its mesh vertices at a seeded
/// stride) to `to`'s boundary, by exact point-to-solid distance. Mesh
/// vertices lie on the exact surface, so equal bodies read zero up to their
/// tolerances whatever their face splits or meshes.
fn surface_gap(
    from_topo: &Topology,
    from: SolidId,
    mesh: &TriangleMesh,
    to_topo: &Topology,
    to: SolidId,
    band: f64,
    seed: u64,
) -> Result<f64, Disagreement> {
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

    let prepared = PreparedDistanceSolid::prepare(to_topo, to)
        .map_err(|error| Disagreement(format!("distance preparation failed: {error}")))?;
    let mut scratch = DistanceScratch::new();
    // A point on an edge or vertex of `to` can leave a trim test undecided;
    // it is re-read from points nudged a tenth of the band along fixed
    // directions, and the nudge added back, so a reading stays an upper
    // bound. A point no nudge can read counts only when the classifier's
    // boundary test puts it within the band; otherwise the bodies are not
    // accepted.
    let nudge = 0.1 * band;
    let nudged = |point: Point3, index: usize| {
        let [x, y, z] = NUDGES[index];
        Point3::new(
            nudge.mul_add(x, point.x()),
            nudge.mul_add(y, point.y()),
            nudge.mul_add(z, point.z()),
        )
    };
    let mut boundary: Option<remus_check::classify::PreparedSolid<'_>> = None;
    let mut worst = 0.0_f64;
    for point in points {
        if !point.0.iter().all(|value| value.is_finite()) {
            return disagree("a surface point is not finite");
        }
        let read = (0..NUDGES.len()).find_map(|index| {
            let moved = if index == 0 { 0.0 } else { nudge };
            prepared
                .query(nudged(point, index), &mut scratch)
                .ok()
                .map(|result| result.distance + moved)
        });
        let distance = if let Some(distance) = read {
            distance
        } else {
            if boundary.is_none() {
                boundary = Some(
                    remus_check::classify::PreparedSolid::prepare(to_topo, to).map_err(
                        |error| Disagreement(format!("boundary preparation failed: {error}")),
                    )?,
                );
            }
            let on_boundary = boundary.as_ref().is_some_and(|solid| {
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
        worst = worst.max(distance);
    }
    Ok(worst)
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
///   strided mesh vertices from a seeded start) lies within `1e-7` of the
///   part diagonal plus `2e-7` of the other's boundary, by exact
///   point-to-solid distance.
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

    let band = SURFACE_REL.mul_add(diagonal, SURFACE_ABS);
    let forward = surface_gap(
        candidate_topo,
        candidate,
        &candidate_mesh,
        witness_topo,
        witness,
        band,
        seed,
    )?;
    let backward = surface_gap(
        witness_topo,
        witness,
        &witness_mesh,
        candidate_topo,
        candidate,
        band,
        seed ^ 0x5EED,
    )?;
    if forward.max(backward) > band {
        return disagree(format!(
            "surfaces differ: result {forward:e} and witness {backward:e} off the other (band {band:e})"
        ));
    }
    Ok(())
}

/// Whether `again` is the same body as `verified`, built by the same
/// deterministic construction on another arena: the same census, the same
/// vertex positions to `1e-9` of the part diagonal, and the same exact
/// volume to `1e-12`. A rung verifies a construction on a private arena and
/// then repeats it where it is kept; this holds the repeat to the verified
/// run.
///
/// # Errors
///
/// A [`Disagreement`] when they differ.
pub fn same_construction(
    verified_topo: &Topology,
    verified: SolidId,
    again_topo: &Topology,
    again: SolidId,
) -> Result<(), Disagreement> {
    if census(verified_topo, verified)? != census(again_topo, again)? {
        return disagree("the repeated construction's census differs");
    }
    let points = |topo: &Topology, solid: SolidId| -> Result<Vec<[f64; 3]>, Disagreement> {
        let mut points = solid_vertices(topo, solid)?
            .into_iter()
            .map(|vertex| Ok(topo.vertex(vertex)?.point().0))
            .collect::<Result<Vec<_>, Disagreement>>()?;
        points.compact_sort_unstable_by(|a, b| {
            a.iter()
                .zip(b)
                .map(|(x, y)| x.total_cmp(y))
                .find(|order| order.is_ne())
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        Ok(points)
    };
    let band = 1e-9 * diagonal(verified_topo, verified)?;
    let (first, second) = (points(verified_topo, verified)?, points(again_topo, again)?);
    if first.len() != second.len()
        || first
            .iter()
            .zip(&second)
            .any(|(a, b)| a.iter().zip(b).any(|(x, y)| (x - y).abs() > band))
    {
        return disagree("the repeated construction's vertices differ");
    }
    let deflection = DEFLECTION_REL * diagonal(verified_topo, verified)?;
    let (a, b) = (
        solid_volume(verified_topo, verified, deflection)?,
        solid_volume(again_topo, again, deflection)?,
    );
    if (a - b).abs() > VOLUME_EXACT_REL * a.abs().max(b.abs()) {
        return disagree("the repeated construction's volume differs");
    }
    Ok(())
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
