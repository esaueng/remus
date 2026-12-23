// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Defeaturing: remove small features from a solid for simulation simplification.
//!
//! Removing a face leaves a gap in the shell. [`defeature`] closes that gap
//! exactly, or refuses; it never returns a shell it could not close.

use crate::boundary_evolution::CollectEntityMap;
use remus_math::compact_sort::{CollectBTreeSet, CompactSort};
use std::collections::{BTreeMap, BTreeSet, HashMap};

use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};

use crate::OperationsError;
use crate::boolean::FaceSpec;
use crate::boolean::assembly::assemble_solid_mixed_with_boundary_history;
use crate::dot_normal_point;

/// Operation name carried by [`OperationsError::Unsupported`] refusals.
const OP: &str = "defeature";

/// Smallest `|n1 · (n2 × n3)|` (unit normals) accepted for a three-plane
/// corner. Below this the three planes are too near-parallel for the corner
/// position to be meaningful, and the heal is refused rather than emitting a
/// far-away intersection point.
pub(crate) const MIN_PLANE_TRIPLE_DET: f64 = 1e-6;

/// A healed corner may move at most this multiple of the wound loop's own
/// bounding-box diagonal. A face extension that restores a feature moves
/// corners by roughly the feature's size; anything far beyond that is a
/// runaway extension, not a heal.
pub(crate) const MAX_HEAL_DISPLACEMENT_FACTOR: f64 = 4.0;

fn unsupported(reason: impl Into<String>) -> OperationsError {
    OperationsError::Unsupported {
        operation: OP,
        reason: reason.into(),
    }
}

/// Remove selected faces from a solid and heal the resulting gap.
///
/// The selected faces are deleted from the shell and the hole they leave is
/// closed exactly. Three heal strategies are implemented, chosen from the
/// topology of the wound (the set of edges that separated a removed face from
/// a kept one):
///
/// 1. **Cap** — every wound edge lies on an inner wire of a kept face and that
///    inner wire is wound in its entirety. The removed faces are a blind
///    cavity, a protrusion or a through-hole wall whose opening(s) are holes
///    in kept faces; deleting those inner wires closes the shell. No geometry
///    moves, so analytic surfaces, curved edges and unrelated holes survive
///    untouched.
/// 2. **Extend** — the wound runs across the outer wires of kept faces. Each
///    wound corner is recomputed as the intersection of three kept planes
///    found by walking the wound loop, which is what extending the adjacent
///    faces until they meet produces. This restores the sharp edge behind a
///    chamfer or a corner cut.
/// 3. **Analytic band** — a complete toroidal fillet band between supported
///    analytic neighbors is removed through the exact blend reconstruction
///    machinery. The selection must match the entire band; retained faces
///    are never implicitly added to the deletion.
///
/// Anything else is refused with [`OperationsError::Unsupported`] naming the
/// reason. The result is validated with [`crate::validate::validate_solid`]
/// before it is returned; a result carrying validation errors is reported as a
/// refusal instead, so this function never yields a solid it could not close.
///
/// This is useful for removing small features (holes, pockets, bosses,
/// chamfers) to simplify geometry for FEA/CFD simulation.
///
/// # Errors
///
/// Returns [`OperationsError::InvalidInput`] if no face is selected, a
/// selected face is not part of the solid's outer shell, or removing the
/// selection leaves fewer than 4 faces for planar extension or 3 for capping.
/// Analytic band reconstruction can restore a three-face cylinder.
///
/// Returns [`OperationsError::Unsupported`] if the gap cannot be closed
/// exactly — for example the solid has cavity shells, the input is not
/// edge-manifold, the wound crosses an unsupported curved kept face, the wound loop is not
/// a simple cycle, no well-conditioned three-plane corner exists (the
/// adjacent faces are parallel and would have to be merged rather than
/// extended), or the healed shell fails validation.
/// Analytic band refusals use [`OperationsError::ResizeBlend`]. Every failure
/// rolls back the topology transaction.
pub fn defeature(
    topo: &mut Topology,
    solid: SolidId,
    faces_to_remove: &[FaceId],
) -> Result<SolidId, OperationsError> {
    Ok(defeature_impl(topo, solid, faces_to_remove, false)?.solid)
}

/// [`defeature`] with construction-derived face evolution.
///
/// The heal already tracks which healed face each kept input face became;
/// that mapping is reported as `modified`, the removed feature faces as
/// `deleted`, and any input face the heal absorbed without a successor
/// (a face merged away by the closure) as `deleted` too. Nothing is
/// recovered by geometric matching.
///
/// # Errors
///
/// Exactly [`defeature`]'s errors.
pub fn defeature_with_evolution(
    topo: &mut Topology,
    solid: SolidId,
    faces_to_remove: &[FaceId],
) -> Result<(SolidId, crate::evolution::EvolutionMap), OperationsError> {
    let (outcome, evolution) = defeature_with_history(topo, solid, faces_to_remove)?;
    Ok((outcome.solid, evolution))
}

pub(crate) fn defeature_with_history(
    topo: &mut Topology,
    solid: SolidId,
    faces_to_remove: &[FaceId],
) -> Result<(DefeatureOutcome, crate::evolution::EvolutionMap), OperationsError> {
    let input_faces: Vec<usize> = {
        let solid_data = topo.solid(solid)?;
        let shell = topo.shell(solid_data.outer_shell())?;
        shell.faces().iter().map(|f| f.index()).collect()
    };
    let outcome = defeature_impl(topo, solid, faces_to_remove, false)?;

    let mut evolution = crate::evolution::EvolutionMap::exact();
    let mut mapped: Vec<(usize, usize)> = outcome
        .face_map
        .iter()
        .map(|(&src, out)| (src, out.index()))
        .collect();
    mapped.compact_sort_unstable();
    let accounted: BTreeSet<usize> = mapped.iter().map(|&(src, _)| src).collect_btree_set();
    for (src, out) in mapped {
        evolution.add_modified(src, out);
    }
    for src in input_faces {
        if !accounted.contains(&src) {
            evolution.add_deleted(src);
        }
    }
    Ok((outcome, evolution))
}

/// Exact defeature result used by operations that must compose face history.
pub(crate) struct DefeatureOutcome {
    /// Healed solid.
    pub(crate) solid: SolidId,
    /// Original face index to healed face.
    pub(crate) face_map: HashMap<usize, FaceId>,
    pub(crate) boundary_history: Option<
        Vec<(
            remus_topology::journal::EntityKey,
            Option<remus_topology::journal::EntityKey>,
        )>,
    >,
}

/// Remove an analytic blend band while allowing curved edges that belong to
/// the wound itself. Such edges disappear during the planar rebuild; unrelated
/// curved edges remain a refusal so no retained geometry is faceted.
pub(crate) fn defeature_blend_band(
    topo: &mut Topology,
    solid: SolidId,
    faces_to_remove: &[FaceId],
) -> Result<DefeatureOutcome, OperationsError> {
    defeature_impl(topo, solid, faces_to_remove, true)
}

fn defeature_impl(
    topo: &mut Topology,
    solid: SolidId,
    faces_to_remove: &[FaceId],
    prefer_nearest_corner: bool,
) -> Result<DefeatureOutcome, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        defeature_inner(topo, solid, faces_to_remove, prefer_nearest_corner)
    })
}

fn defeature_inner(
    topo: &mut Topology,
    solid: SolidId,
    faces_to_remove: &[FaceId],
    prefer_nearest_corner: bool,
) -> Result<DefeatureOutcome, OperationsError> {
    if faces_to_remove.is_empty() {
        return Err(OperationsError::InvalidInput {
            reason: "must select at least one face to remove".into(),
        });
    }

    let solid_data = topo.solid(solid)?;
    if !solid_data.inner_shells().is_empty() {
        return Err(unsupported(format!(
            "solid has {} cavity shell(s); defeaturing only operates on the outer shell",
            solid_data.inner_shells().len()
        )));
    }
    let all_faces: Vec<FaceId> = topo.shell(solid_data.outer_shell())?.faces().to_vec();

    // Map face index -> position in the shell, so the rest of the algorithm
    // can work with dense positions.
    let position_of: BTreeMap<usize, usize> = all_faces
        .iter()
        .enumerate()
        .map(|(pos, f)| (f.index(), pos))
        .collect_entity_map();

    let mut removed = vec![false; all_faces.len()];
    for f in faces_to_remove {
        let Some(&pos) = position_of.get(&f.index()) else {
            return Err(OperationsError::InvalidInput {
                reason: format!("face {} is not part of the solid's outer shell", f.index()),
            });
        };
        removed[pos] = true;
    }

    let kept_positions: Vec<usize> = (0..all_faces.len()).filter(|p| !removed[*p]).collect();
    let wound = wound_edges(topo, &all_faces, &removed)?;
    let plan = classify_wound(topo, &all_faces, &kept_positions, &wound)?;
    let curved_band = if plan.needs_extend && !prefer_nearest_corner {
        crate::resize_blend::defeature_curved_band(topo, solid, faces_to_remove)?
    } else {
        None
    };
    let minimum_faces = if plan.needs_extend { 4 } else { 3 };
    if curved_band.is_none() && kept_positions.len() < minimum_faces {
        return Err(OperationsError::InvalidInput {
            reason: format!(
                "removing {} faces would leave only {} faces (minimum {minimum_faces} for this heal)",
                faces_to_remove.len(),
                kept_positions.len()
            ),
        });
    }

    let result = if let Some(outcome) = curved_band {
        outcome
    } else if plan.needs_extend {
        heal_by_extending(
            topo,
            &all_faces,
            &kept_positions,
            &removed,
            &wound,
            &plan,
            prefer_nearest_corner,
        )?
    } else {
        heal_by_capping(topo, solid, &kept_positions, &plan)?
    };

    let report = crate::validate::validate_solid(topo, result.solid)?;
    if !report.is_valid() {
        let detail: Vec<&str> = report
            .issues
            .iter()
            .filter(|i| i.severity == crate::validate::Severity::Error)
            .map(|i| i.description.as_str())
            .collect();
        return Err(unsupported(format!(
            "healed shell failed validation ({})",
            detail.join("; ")
        )));
    }
    // A shell can pass the structural checks and still be turned inside out.
    if crate::measure::solid_volume(topo, result.solid, 0.05)? <= 0.0 {
        return Err(unsupported(
            "healed shell encloses no volume; the faces do not close over the gap".to_string(),
        ));
    }

    Ok(result)
}

/// Edges that separated a removed face from a kept one, each paired with the
/// shell position of the kept face on its other side.
struct Wound {
    /// Wound edge index -> position of the kept face across it.
    kept_side: BTreeMap<usize, usize>,
}

impl Wound {
    fn contains(&self, edge: EdgeId) -> bool {
        self.kept_side.contains_key(&edge.index())
    }
}

/// Collect the wound edges, checking the input is edge-manifold first.
fn wound_edges(
    topo: &Topology,
    all_faces: &[FaceId],
    removed: &[bool],
) -> Result<Wound, OperationsError> {
    // Edge index -> shell positions of the faces using it.
    let mut uses: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (pos, &fid) in all_faces.iter().enumerate() {
        let face = topo.face(fid)?;
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            for oe in topo.wire(wire_id)?.edges() {
                uses.entry(oe.edge().index()).or_default().push(pos);
            }
        }
    }

    let mut kept_side = BTreeMap::new();
    for (&edge, faces) in &uses {
        if faces.len() != 2 {
            return Err(unsupported(format!(
                "input solid is not edge-manifold: edge {edge} is used by {} face(s)",
                faces.len()
            )));
        }
        match (removed[faces[0]], removed[faces[1]]) {
            (true, false) => {
                kept_side.insert(edge, faces[1]);
            }
            (false, true) => {
                kept_side.insert(edge, faces[0]);
            }
            _ => {}
        }
    }

    Ok(Wound { kept_side })
}

/// How the wound meets each kept face, and therefore which heal applies.
struct HealPlan {
    /// `(shell position, inner-wire slots)` for inner wires that are wound in
    /// their entirety and so must be deleted to close the shell. Sorted by
    /// position for determinism.
    drop_inner: Vec<(usize, Vec<usize>)>,
    /// Whether any wound edge lies somewhere other than a fully wound inner
    /// wire, which means faces have to be extended rather than merely
    /// uncapped.
    needs_extend: bool,
}

fn classify_wound(
    topo: &Topology,
    all_faces: &[FaceId],
    kept_positions: &[usize],
    wound: &Wound,
) -> Result<HealPlan, OperationsError> {
    let mut drop_inner: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut needs_extend = false;

    for &pos in kept_positions {
        let face = topo.face(all_faces[pos])?;

        let outer = topo.wire(face.outer_wire())?;
        if outer.edges().iter().any(|oe| wound.contains(oe.edge())) {
            needs_extend = true;
        }

        let mut slots = Vec::new();
        for (slot, &wire_id) in face.inner_wires().iter().enumerate() {
            let wire = topo.wire(wire_id)?;
            let total = wire.edges().len();
            let n_wound = wire
                .edges()
                .iter()
                .filter(|oe| wound.contains(oe.edge()))
                .count();
            if n_wound == 0 {
                continue;
            }
            if n_wound == total {
                slots.push(slot);
            } else {
                needs_extend = true;
            }
        }
        if !slots.is_empty() {
            drop_inner.push((pos, slots));
        }
    }

    Ok(HealPlan {
        drop_inner,
        needs_extend,
    })
}

// ---------------------------------------------------------------------------
// Cap heal
// ---------------------------------------------------------------------------

/// Close the wound by deleting the kept-face inner wires it bounds.
///
/// Works on a deep copy so the input solid is untouched, and moves no vertex:
/// the healed body differs from the input by exactly the volume the removed
/// patch and those inner-wire openings enclosed.
fn heal_by_capping(
    topo: &mut Topology,
    solid: SolidId,
    kept_positions: &[usize],
    plan: &HealPlan,
) -> Result<DefeatureOutcome, OperationsError> {
    use remus_topology::journal::EntityKey;

    let copied = crate::copy::copy_solid_with_entity_map(topo, solid)?;
    let copy = copied.solid;
    let copied_faces = copied.face_map;
    // `copy_solid` preserves shell face order, so positions carry over.
    let copy_faces: Vec<FaceId> = topo
        .shell(topo.solid(copy)?.outer_shell())?
        .faces()
        .to_vec();

    for (pos, slots) in &plan.drop_inner {
        let face_id = copy_faces[*pos];
        let face = topo.face(face_id)?;
        let outer = face.outer_wire();
        let mut inner = face.inner_wires().to_vec();
        let mut slot = 0usize;
        inner.retain(|_| {
            let keep = !slots.contains(&slot);
            slot += 1;
            keep
        });
        topo.set_face_boundary_wires(face_id, outer, inner)?;
    }

    let kept: Vec<FaceId> = kept_positions.iter().map(|&p| copy_faces[p]).collect();
    let shell = Shell::new(kept).map_err(OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    let result = topo.add_solid(Solid::new(shell_id, Vec::new()));
    let kept_indices: BTreeSet<usize> = kept_positions
        .iter()
        .map(|&position| copy_faces[position].index())
        .collect_btree_set();
    let face_map = copied_faces
        .into_iter()
        .filter_map(|(source, copied)| {
            if !kept_indices.contains(&copied.index()) {
                return None;
            }
            Some((source, copied))
        })
        .collect();
    let edges: BTreeSet<_> = remus_topology::explorer::solid_edges(topo, result)?
        .into_iter()
        .collect_btree_set();
    // By insertion: `BTreeSet::from_iter` would sort first, compiling a copy
    // of the standard sort for vertex handles.
    let mut vertices = BTreeSet::new();
    vertices.extend(remus_topology::explorer::solid_vertices(topo, result)?);
    let boundary_history = copied
        .edge_map
        .into_iter()
        .map(|(source, target)| {
            (
                EntityKey::edge(source),
                edges
                    .contains(&target)
                    .then_some(EntityKey::edge(target.index())),
            )
        })
        .chain(copied.vertex_map.into_iter().map(|(source, target)| {
            (
                EntityKey::vertex(source),
                vertices
                    .contains(&target)
                    .then_some(EntityKey::vertex(target.index())),
            )
        }))
        .collect();
    Ok(DefeatureOutcome {
        solid: result,
        face_map,
        boundary_history: Some(boundary_history),
    })
}
// ---------------------------------------------------------------------------
// Extend heal
// ---------------------------------------------------------------------------

/// A kept face's plane, in `normal · p = d` form with a unit normal whose
/// sign has been canonicalised so coplanar faces of opposite orientation
/// compare equal.
#[derive(Clone, Copy)]
struct Plane {
    normal: Vec3,
    d: f64,
}

impl Plane {
    fn new(normal: Vec3, d: f64) -> Self {
        // Canonical sign: first non-negligible component positive. Keeps the
        // plane set deduplicated regardless of which side each face faces.
        let flip = if normal.x().abs() > 1e-12 {
            normal.x() < 0.0
        } else if normal.y().abs() > 1e-12 {
            normal.y() < 0.0
        } else {
            normal.z() < 0.0
        };
        if flip {
            Self {
                normal: normal * -1.0,
                d: -d,
            }
        } else {
            Self { normal, d }
        }
    }

    fn same_as(&self, other: &Self, eps: f64) -> bool {
        (self.normal - other.normal).length() < 1e-9 && (self.d - other.d).abs() < eps
    }

    fn contains(&self, p: Point3, eps: f64) -> bool {
        (dot_normal_point(self.normal, p) - self.d).abs() <= eps
    }
}

/// Above this many distinct adjacent planes the corner search is refused
/// rather than run: enumerating triples is cubic, and a patch that large is
/// not the small feature defeaturing is for.
const MAX_ADJACENT_PLANES: usize = 64;

/// Everything the extend heal needs to know about the shell's connectivity.
struct Adjacency {
    /// Shell position -> positions of faces sharing at least one edge.
    neighbours: Vec<Vec<usize>>,
    /// Vertex index -> shell positions of the faces meeting there.
    at_vertex: BTreeMap<usize, Vec<usize>>,
}

fn build_adjacency(topo: &Topology, all_faces: &[FaceId]) -> Result<Adjacency, OperationsError> {
    let mut by_edge: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut at_vertex: BTreeMap<usize, Vec<usize>> = BTreeMap::new();

    for (pos, &fid) in all_faces.iter().enumerate() {
        let face = topo.face(fid)?;
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            for oe in topo.wire(wire_id)?.edges() {
                by_edge.entry(oe.edge().index()).or_default().push(pos);
                let edge = topo.edge(oe.edge())?;
                for vid in [edge.start(), edge.end()] {
                    let slot = at_vertex.entry(vid.index()).or_default();
                    if !slot.contains(&pos) {
                        slot.push(pos);
                    }
                }
            }
        }
    }

    let mut neighbours = vec![Vec::new(); all_faces.len()];
    for faces in by_edge.values() {
        for &a in faces {
            for &b in faces {
                if a != b && !neighbours[a].contains(&b) {
                    neighbours[a].push(b);
                }
            }
        }
    }

    Ok(Adjacency {
        neighbours,
        at_vertex,
    })
}

/// Close the wound by extending the adjacent planar faces until they meet.
///
/// Every vertex shared between a removed face and a kept one is relocated to
/// the corner of the local plane arrangement it must move to once the removed
/// patch is gone. That corner is the unique point where three of the patch's
/// adjacent kept planes meet and which still lies on every kept plane already
/// passing through the vertex — i.e. exactly where the adjacent faces, grown
/// within their own planes, close over the gap. The search starts at the
/// patch faces touching the vertex and widens through the patch only while
/// the corner is still undetermined, so the nearest enclosing corner wins.
///
/// Ambiguity is a refusal, not a guess: a vertex with no such corner (the
/// neighbours are parallel and would have to be merged rather than extended)
/// or with more than one is reported through [`OperationsError::Unsupported`].
fn heal_by_extending(
    topo: &mut Topology,
    all_faces: &[FaceId],
    kept_positions: &[usize],
    removed: &[bool],
    wound: &Wound,
    plan: &HealPlan,
    prefer_nearest_corner: bool,
) -> Result<DefeatureOutcome, OperationsError> {
    let tol = Tolerance::new();

    let adjacency = build_adjacency(topo, all_faces)?;

    // Wound-adjacent kept faces bound the gap and must be extended within
    // their own planes. All other kept faces (unrelated curved bodies, distant
    // planes, holes far from the wound) travel verbatim through
    // `FaceSpec::Existing` so no unrelated geometry is faceted or moved.
    // A kept face is wound-adjacent when it shares a wound edge or any
    // vertex with the removed patch.
    let mut wound_adjacent: BTreeSet<usize> = wound.kept_side.values().copied().collect_btree_set();
    for faces in adjacency.at_vertex.values() {
        if faces.iter().any(|p| removed[*p]) {
            for &p in faces {
                if !removed[p] {
                    wound_adjacent.insert(p);
                }
            }
        }
    }

    // Extending a face means growing its boundary within its own surface.
    // Only planes support that here, and only for wound-adjacent faces.
    // Curved kept edges are checked after the healed corners are known: a
    // wound arc may disappear exactly when both of its endpoints collapse to
    // the same recovered corner, but every curve that would survive the
    // rebuild is still refused rather than chorded. Unrelated curved faces
    // away from the wound are preserved verbatim, never rebuilt.
    let mut planes: Vec<Option<Plane>> = vec![None; all_faces.len()];
    for &pos in kept_positions {
        if !wound_adjacent.contains(&pos) {
            continue;
        }
        let fid = all_faces[pos];
        let face = topo.face(fid)?;
        let FaceSurface::Plane { normal, .. } = face.surface() else {
            return Err(unsupported(format!(
                "wound-neighbor face {} is a {} surface; extending the shell \
                 to close the gap is only implemented for planar wound \
                 neighbors (unrelated curved faces are preserved)",
                fid.index(),
                face.surface().type_tag()
            )));
        };
        let normal = normal.normalize()?;
        let anchor = first_wire_vertex(topo, fid)?;
        planes[pos] = Some(Plane::new(normal, dot_normal_point(normal, anchor)));
    }

    // Scale-relative epsilon for "the corner lies on this plane" tests. It only
    // ever makes the heal refuse more; the result itself is still checked by
    // the strict `validate_solid` in `defeature`.
    let (patch_span, model_span) = spans(topo, all_faces, removed, &adjacency)?;
    let eps = tol.linear.max(model_span * 1e-10);
    let max_displacement = patch_span * MAX_HEAL_DISPLACEMENT_FACTOR;

    // Vertices shared between a removed face and a kept one have to move;
    // vertices interior to the patch simply disappear with it.
    let mut moved: BTreeMap<usize, Point3> = BTreeMap::new();
    for (&vertex, faces) in &adjacency.at_vertex {
        if !faces.iter().any(|p| removed[*p]) || !faces.iter().any(|p| !removed[*p]) {
            continue;
        }
        let vid = topo
            .vertex_id_from_index(vertex)
            .ok_or_else(|| unsupported(format!("vertex {vertex} disappeared")))?;
        let original = topo.vertex(vid)?.point();
        let corner = resolve_corner(
            faces,
            &planes,
            removed,
            &adjacency,
            original,
            eps,
            prefer_nearest_corner,
        )?;
        if (corner - original).length() > max_displacement {
            return Err(unsupported(
                "extending the adjacent faces moves a corner far outside the \
                 removed feature; the faces do not close over the gap"
                    .to_string(),
            ));
        }
        moved.insert(vertex, corner);
    }

    // `assemble_solid_mixed` rebuilds positional wires from vertices and
    // therefore emits straight edges. That is exact for a curved wound edge
    // only when the edge vanishes: both of its endpoints move to the same
    // healed corner. This is how the circular end arcs of a removed
    // plane-plane fillet disappear. Any surviving curve on a rebuilt outer
    // wire remains a typed refusal. Inner hole wires travel verbatim through
    // `FaceSpec::Existing` (see below) and are never chorded, so they are
    // not examined here; a wound edge reaching an inner wire needs the
    // positional path and is refused below unless that wire is fully wound
    // and deleted.
    for &pos in kept_positions {
        if !wound_adjacent.contains(&pos) {
            continue;
        }
        let fid = all_faces[pos];
        let face = topo.face(fid)?;
        for oe in topo.wire(face.outer_wire())?.edges() {
            let edge = topo.edge(oe.edge())?;
            if matches!(edge.curve(), EdgeCurve::Line) {
                continue;
            }
            let collapsed_wound =
                wound_edge_collapses(topo, edge, oe.edge(), &moved, wound, tol.linear)?;
            if !collapsed_wound {
                return Err(unsupported(format!(
                    "kept face {} has a curved edge that survives the heal; \
                     extending the shell is exact only when a curved wound \
                     edge collapses to one recovered corner",
                    fid.index()
                )));
            }
        }
    }

    // Rebuild wound-adjacent faces with relocated corners substituted.
    // Preserved faces away from the wound travel verbatim through
    // `FaceSpec::Existing` (exact surface, curves, orientation, holes), so
    // unrelated cylinders, spheres, tori, cones and distant planes survive
    // bit-exact. Their boundary history maps to no positional source; the
    // journaled path therefore fail-closes on mixed bodies while the
    // face-evolution contract (face_map) stays total.
    let mut specs: Vec<FaceSpec> = Vec::with_capacity(kept_positions.len());
    let mut sources: Vec<FaceId> = Vec::with_capacity(kept_positions.len());
    // Boundary corners of each spec, in spec order, for the connectivity
    // check that runs before assembly.
    let mut spec_corners: Vec<Vec<Point3>> = Vec::with_capacity(kept_positions.len());
    let mut vertex_sources = Vec::new();
    let mut retained_edges = BTreeSet::new();
    for &pos in kept_positions {
        let fid = all_faces[pos];
        if !wound_adjacent.contains(&pos) {
            // Verbatim carry-through. History sources enumerate every wire
            // corner without dedup, matching the assembler's verbatim
            // snapshot exactly.
            let face = topo.face(fid)?;
            let mut wire_sources = vec![verbatim_wire_source_groups(topo, face.outer_wire())?];
            retained_edges.extend(
                topo.wire(face.outer_wire())?
                    .edges()
                    .iter()
                    .map(remus_topology::OrientedEdge::edge),
            );
            for &wire_id in face.inner_wires() {
                wire_sources.push(verbatim_wire_source_groups(topo, wire_id)?);
                retained_edges.extend(
                    topo.wire(wire_id)?
                        .edges()
                        .iter()
                        .map(remus_topology::OrientedEdge::edge),
                );
            }
            spec_corners.push(face_corner_points(topo, fid, None)?);
            specs.push(FaceSpec::Existing {
                face: fid,
                outer: None,
            });
            sources.push(fid);
            vertex_sources.push(wire_sources);
            continue;
        }
        let face = topo.face(fid)?;
        let plane = planes[pos].ok_or_else(|| unsupported("kept face lost its plane"))?;

        let drop_slots: &[usize] = plan
            .drop_inner
            .iter()
            .find(|(p, _)| *p == pos)
            .map_or(&[], |(_, slots)| slots.as_slice());

        let (outer, outer_sources) = substitute_wire(topo, face.outer_wire(), &moved)?;
        if outer.len() < 3 {
            // The face was consumed by the heal (e.g. a chamfer running the
            // full length of a narrow face). Dropping it is correct; if it was
            // not, the shell will not close and validation will refuse.
            continue;
        }

        // A relocated corner must stay on its own face's plane, otherwise the
        // "extension" bent the face instead of growing it.
        for p in &outer {
            if !plane.contains(*p, eps) {
                return Err(unsupported(format!(
                    "healing would pull face {} off its own plane; the removed \
                     patch does not meet its neighbours in a single corner",
                    fid.index()
                )));
            }
        }

        retained_edges.extend(
            topo.wire(face.outer_wire())?
                .edges()
                .iter()
                .map(remus_topology::OrientedEdge::edge),
        );

        // Faces without deleted holes keep every hole verbatim through
        // `FaceSpec::Existing`: exact curves and orientation survive, and only
        // the outer wire is re-trimmed from corner positions. (No pcurves are
        // published on this path; uses that carried registry entries keep
        // them, new uses rely on the geometric fallback.) This is what lets a
        // fillet end face keep an unrelated bore rim while its wound cross
        // arc collapses. A wound edge reaching an inner wire cannot travel
        // verbatim, so it is refused here rather than silently kept or
        // chorded.
        if drop_slots.is_empty() {
            for &wire_id in face.inner_wires() {
                for oe in topo.wire(wire_id)?.edges() {
                    if wound.contains(oe.edge()) {
                        return Err(unsupported(format!(
                            "kept face {} has a wound edge on an inner wire; \
                             extending the shell is exact only for outer-wire \
                             wounds when holes are preserved verbatim",
                            fid.index()
                        )));
                    }
                }
            }
            // Inner holes travel verbatim; their source groups still enter the
            // boundary history so journaled callers see a total map. Verbatim
            // groups enumerate every corner without dedup, matching the
            // assembler's verbatim snapshot.
            let mut wire_sources = vec![outer_sources];
            for &wire_id in face.inner_wires() {
                wire_sources.push(verbatim_wire_source_groups(topo, wire_id)?);
                retained_edges.extend(
                    topo.wire(wire_id)?
                        .edges()
                        .iter()
                        .map(remus_topology::OrientedEdge::edge),
                );
            }
            spec_corners.push(face_corner_points(topo, fid, Some(&outer))?);
            specs.push(FaceSpec::Existing {
                face: fid,
                outer: Some(outer),
            });
            sources.push(fid);
            vertex_sources.push(wire_sources);
            continue;
        }

        let mut inner_wires = Vec::new();
        let mut wire_sources = vec![outer_sources];
        for (slot, &wire_id) in face.inner_wires().iter().enumerate() {
            if drop_slots.contains(&slot) {
                continue;
            }
            // Positional inner rebuilds can only express straight chords.
            for oe in topo.wire(wire_id)?.edges() {
                let edge = topo.edge(oe.edge())?;
                if matches!(edge.curve(), EdgeCurve::Line) {
                    continue;
                }
                let collapsed_wound =
                    wound_edge_collapses(topo, edge, oe.edge(), &moved, wound, tol.linear)?;
                if !collapsed_wound {
                    return Err(unsupported(format!(
                        "kept face {} has a curved hole edge that survives the heal; \
                         extending the shell is exact only when a curved wound \
                         edge collapses to one recovered corner",
                        fid.index()
                    )));
                }
            }
            let (pts, point_sources) = substitute_wire(topo, wire_id, &moved)?;
            if pts.len() >= 3 {
                for p in &pts {
                    if !plane.contains(*p, eps) {
                        return Err(unsupported(format!(
                            "healing would pull face {} off its own plane; the removed \
                             patch does not meet its neighbours in a single corner",
                            fid.index()
                        )));
                    }
                }
                inner_wires.push(pts);
                wire_sources.push(point_sources);
                retained_edges.extend(
                    topo.wire(wire_id)?
                        .edges()
                        .iter()
                        .map(remus_topology::OrientedEdge::edge),
                );
            } else {
                // A preserved hole that substitution collapses below three
                // corners would be silently filled: the closed shell still
                // validates, so only an explicit refusal is fail-closed here.
                return Err(unsupported(format!(
                    "kept face {} loses a hole boundary during the heal; the \
                     hole does not survive the corner substitution",
                    fid.index()
                )));
            }
        }

        let normal = match face.surface() {
            FaceSurface::Plane { normal, .. } => normal.normalize()?,
            _ => return Err(unsupported("kept face is not planar")),
        };
        let d = dot_normal_point(normal, outer[0]);
        spec_corners.push(
            outer
                .iter()
                .chain(inner_wires.iter().flatten())
                .copied()
                .collect(),
        );
        specs.push(if face.is_reversed() {
            FaceSpec::Surface {
                vertices: outer,
                surface: FaceSurface::Plane { normal, d },
                reversed: true,
                inner_wires,
            }
        } else {
            FaceSpec::Planar {
                vertices: outer,
                normal,
                d,
                inner_wires,
            }
        });
        sources.push(fid);
        vertex_sources.push(wire_sources);
    }

    if specs.len() < 4 {
        return Err(unsupported(format!(
            "healing collapsed the shell to {} face(s); the adjacent faces do \
             not close over the gap",
            specs.len()
        )));
    }

    ensure_specs_connected(&spec_corners, tol.linear)?;

    let assembly = assemble_solid_mixed_with_boundary_history(topo, &specs, tol)?;
    let boundary_history =
        extended_boundary_history(topo, all_faces, &vertex_sources, &retained_edges, &assembly)?;
    let face_map = sources
        .into_iter()
        .zip(assembly.faces_by_spec)
        .filter_map(|(source, result)| result.map(|face| (source.index(), face)))
        .collect();
    Ok(DefeatureOutcome {
        solid: assembly.solid,
        face_map,
        boundary_history: Some(boundary_history),
    })
}

/// Corner positions of a kept face as the heal will emit it: `outer` when
/// the outer wire was re-trimmed, else the face's own outer wire, plus every
/// inner wire verbatim.
fn face_corner_points(
    topo: &Topology,
    face: FaceId,
    outer: Option<&[Point3]>,
) -> Result<Vec<Point3>, OperationsError> {
    let face = topo.face(face)?;
    let mut points: Vec<Point3> = Vec::new();
    let mut wires = face.inner_wires().to_vec();
    match outer {
        Some(outer) => points.extend_from_slice(outer),
        None => wires.push(face.outer_wire()),
    }
    for wire in wires {
        for oe in topo.wire(wire)?.edges() {
            let edge = topo.edge(oe.edge())?;
            points.push(topo.vertex(oe.oriented_start(edge))?.point());
        }
    }
    Ok(points)
}

/// Union-find root of `node`, halving the path on the way.
fn find(parent: &mut [usize], mut node: usize) -> usize {
    while parent[node] != node {
        parent[node] = parent[parent[node]];
        node = parent[node];
    }
    node
}

/// Refuse a heal whose faces would fall apart into separate shells.
///
/// Faces of one closed shell are connected through shared edges, so they
/// are connected through shared corners too. Faces that share no corner
/// with the rest (a lone face stranded above walls that stopped short of it)
/// can never assemble into one closed shell, and the heal is refused before
/// anything is assembled. Sharing corners is necessary, not sufficient: a
/// connected but still open arrangement is left to the strict validation
/// after assembly.
fn ensure_specs_connected(
    spec_corners: &[Vec<Point3>],
    tolerance: f64,
) -> Result<(), OperationsError> {
    if spec_corners.len() < 2 {
        return Ok(());
    }
    // Corners are snapped to a grid twice the tolerance wide; two corners
    // within tolerance fall in the same or an adjacent cell.
    let cell = (2.0 * tolerance).max(f64::MIN_POSITIVE);
    #[allow(clippy::cast_possible_truncation)]
    let key = |p: Point3| {
        (
            (p.x() / cell).floor() as i64,
            (p.y() / cell).floor() as i64,
            (p.z() / cell).floor() as i64,
        )
    };
    let mut parent: Vec<usize> = (0..spec_corners.len()).collect();
    let mut grid: BTreeMap<(i64, i64, i64), Vec<(Point3, usize)>> = BTreeMap::new();
    for (spec, corners) in spec_corners.iter().enumerate() {
        for &p in corners {
            let (x, y, z) = key(p);
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        // Far from the origin the cell index saturates at the
                        // i64 bounds; a neighbour past them does not exist.
                        let (Some(nx), Some(ny), Some(nz)) =
                            (x.checked_add(dx), y.checked_add(dy), z.checked_add(dz))
                        else {
                            continue;
                        };
                        let Some(entries) = grid.get(&(nx, ny, nz)) else {
                            continue;
                        };
                        for &(q, other) in entries {
                            if (p - q).length() <= tolerance {
                                let (a, b) = (find(&mut parent, spec), find(&mut parent, other));
                                if a != b {
                                    parent[a] = b;
                                }
                            }
                        }
                    }
                }
            }
            grid.entry((x, y, z)).or_default().push((p, spec));
        }
    }
    let roots: BTreeSet<usize> = (0..spec_corners.len())
        .map(|spec| find(&mut parent, spec))
        .collect_btree_set();
    if roots.len() > 1 {
        return Err(unsupported(format!(
            "the healed faces split into {} groups that share no corner; the extended faces do not meet over the gap",
            roots.len()
        )));
    }
    Ok(())
}

fn extended_boundary_history(
    topo: &Topology,
    source_faces: &[FaceId],
    sources: &[Vec<Vec<Vec<remus_topology::VertexId>>>],
    retained_edges: &BTreeSet<EdgeId>,
    assembly: &crate::boolean::assembly::MixedAssemblyResult,
) -> Result<
    Vec<(
        remus_topology::journal::EntityKey,
        Option<remus_topology::journal::EntityKey>,
    )>,
    OperationsError,
> {
    use remus_topology::journal::EntityKey;
    // By insertion: `BTreeSet::from_iter` would sort first, compiling a copy
    // of the standard sort for vertex handles.
    let mut live_vertices = BTreeSet::new();
    live_vertices.extend(remus_topology::explorer::solid_vertices(
        topo,
        assembly.solid,
    )?);
    let live_edges: BTreeSet<_> = remus_topology::explorer::solid_edges(topo, assembly.solid)?
        .into_iter()
        .collect_btree_set();
    let mut declared = BTreeSet::new();
    let mut targets: BTreeMap<_, BTreeSet<_>> = BTreeMap::new();
    let mut unknown = BTreeSet::new();
    if sources.len() != assembly.vertices_by_spec.len() {
        return Err(unsupported("assembly lost a boundary source specification"));
    }
    for (spec, target_spec) in sources.iter().zip(&assembly.vertices_by_spec) {
        if spec.len() != target_spec.len() {
            return Err(unsupported("assembly lost a boundary source wire"));
        }
        for (wire, target_wire) in spec.iter().zip(target_spec) {
            if wire.len() != target_wire.len() {
                return Err(unsupported("assembly lost a boundary source corner"));
            }
            for (group, target) in wire.iter().zip(target_wire) {
                for &source in group {
                    declared.insert(source);
                    match target.filter(|target| live_vertices.contains(target)) {
                        Some(target) => {
                            targets.entry(source).or_default().insert(target);
                        }
                        None => {
                            unknown.insert(source);
                        }
                    }
                }
            }
        }
    }
    let mut source_edges = BTreeSet::new();
    let mut source_vertices = BTreeSet::new();
    for &face in source_faces {
        let face = topo.face(face)?;
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wire)?.edges() {
                source_edges.insert(oe.edge());
                let edge = topo.edge(oe.edge())?;
                source_vertices.extend([edge.start(), edge.end()]);
            }
        }
    }
    let unique: BTreeMap<_, _> = targets
        .into_iter()
        .filter_map(|(source, targets)| {
            (targets.len() == 1 && !unknown.contains(&source))
                .then(|| (source, *targets.first().unwrap_or(&source)))
        })
        .collect_entity_map();
    let mut history = Vec::new();
    for source in source_vertices {
        if !declared.contains(&source) {
            history.push((EntityKey::vertex(source.index()), None));
        } else if let Some(target) = unique.get(&source) {
            history.push((
                EntityKey::vertex(source.index()),
                Some(EntityKey::vertex(target.index())),
            ));
        }
    }
    for source in source_edges {
        let edge = topo.edge(source)?;
        let key = EntityKey::edge(source.index());
        if !retained_edges.contains(&source) {
            history.push((key, None));
            continue;
        }
        if !declared.contains(&edge.start()) || !declared.contains(&edge.end()) {
            history.push((key, None));
            continue;
        }
        let (Some(start), Some(end)) = (unique.get(&edge.start()), unique.get(&edge.end())) else {
            continue;
        };
        if start == end {
            history.push((key, None));
            continue;
        }
        let pair = (
            start.index().min(end.index()),
            start.index().max(end.index()),
        );
        if let Some(target) = assembly
            .boundary_edges
            .get(&pair)
            .filter(|target| live_edges.contains(target))
        {
            history.push((key, Some(EntityKey::edge(target.index()))));
        }
    }
    Ok(history)
}

fn wound_edge_collapses(
    topo: &Topology,
    edge: &remus_topology::edge::Edge,
    edge_id: EdgeId,
    moved: &BTreeMap<usize, Point3>,
    wound: &Wound,
    collapse_tolerance: f64,
) -> Result<bool, OperationsError> {
    // A closed curve has real extent even though both topological endpoints
    // coincide. Reject both a shared vertex and distinct but coincident
    // vertices; either can make a circle or ellipse represent its full domain.
    if !wound.contains(edge_id)
        || (topo.vertex(edge.start())?.point() - topo.vertex(edge.end())?.point()).length()
            <= collapse_tolerance
    {
        return Ok(false);
    }
    let Some(start) = moved.get(&edge.start().index()) else {
        return Ok(false);
    };
    let Some(end) = moved.get(&edge.end().index()) else {
        return Ok(false);
    };
    Ok((*start - *end).length() <= collapse_tolerance)
}

/// Bounding-box diagonals of the removed patch and of the whole shell.
fn spans(
    topo: &Topology,
    all_faces: &[FaceId],
    removed: &[bool],
    adjacency: &Adjacency,
) -> Result<(f64, f64), OperationsError> {
    let mut patch: Option<(Point3, Point3)> = None;
    let mut model: Option<(Point3, Point3)> = None;
    for (&vertex, faces) in &adjacency.at_vertex {
        let vid = topo
            .vertex_id_from_index(vertex)
            .ok_or_else(|| unsupported(format!("vertex {vertex} disappeared")))?;
        let p = topo.vertex(vid)?.point();
        grow(&mut model, p);
        if faces.iter().any(|f| removed[*f]) {
            grow(&mut patch, p);
        }
    }
    let _ = all_faces;
    let diagonal = |b: Option<(Point3, Point3)>| b.map_or(0.0, |(lo, hi)| (hi - lo).length());
    Ok((diagonal(patch), diagonal(model)))
}

fn grow(bounds: &mut Option<(Point3, Point3)>, p: Point3) {
    *bounds = Some(match *bounds {
        None => (p, p),
        Some((lo, hi)) => (
            Point3::new(lo.x().min(p.x()), lo.y().min(p.y()), lo.z().min(p.z())),
            Point3::new(hi.x().max(p.x()), hi.y().max(p.y()), hi.z().max(p.z())),
        ),
    });
}

/// Find where a vertex of the removed patch ends up once the patch is gone.
///
/// `required` — the planes of the kept faces already meeting at the vertex —
/// must still pass through the answer, because those faces only grow within
/// their own planes. Candidate corners come from the planes bounding the
/// patch, taken from the patch faces at this vertex first and widened one hop
/// at a time while no corner has been found.
fn resolve_corner(
    faces_at_vertex: &[usize],
    planes: &[Option<Plane>],
    removed: &[bool],
    adjacency: &Adjacency,
    original: Point3,
    eps: f64,
    prefer_nearest: bool,
) -> Result<Point3, OperationsError> {
    let mut required: Vec<Plane> = Vec::new();
    for &pos in faces_at_vertex {
        if let (false, Some(plane)) = (removed[pos], planes[pos]) {
            push_plane(&mut required, plane, eps);
        }
    }

    let mut frontier: Vec<usize> = faces_at_vertex
        .iter()
        .copied()
        .filter(|p| removed[*p])
        .collect();
    let mut visited: BTreeSet<usize> = frontier.iter().copied().collect_btree_set();
    let mut candidates: Vec<Plane> = required.clone();

    loop {
        for &pos in &frontier {
            for &neighbour in &adjacency.neighbours[pos] {
                if let (false, Some(plane)) = (removed[neighbour], planes[neighbour]) {
                    push_plane(&mut candidates, plane, eps);
                }
            }
        }
        if candidates.len() > MAX_ADJACENT_PLANES {
            return Err(unsupported(format!(
                "the removed patch touches more than {MAX_ADJACENT_PLANES} distinct \
                 planes; defeaturing only heals small features"
            )));
        }

        match corners_on(&candidates, &required, eps) {
            Corners::One(p) => return Ok(p),
            Corners::Many(mut points) if prefer_nearest => {
                points.compact_sort_by(|first, second| {
                    (*first - original)
                        .length()
                        .total_cmp(&(*second - original).length())
                });
                let first_distance = (points[0] - original).length();
                let second_distance = (points[1] - original).length();
                if second_distance - first_distance > eps {
                    return Ok(points[0]);
                }
                return Err(unsupported(
                    "the blend wound has two equally near sharp corners; removal is ambiguous"
                        .to_string(),
                ));
            }
            Corners::Many(_) => {
                return Err(unsupported(
                    "the faces around the removed patch close over the gap in more \
                     than one way; the selection is ambiguous"
                        .to_string(),
                ));
            }
            Corners::None => {}
        }

        // Widen through the patch by one hop and try again.
        let mut next = Vec::new();
        for &pos in &frontier {
            for &neighbour in &adjacency.neighbours[pos] {
                if removed[neighbour] && visited.insert(neighbour) {
                    next.push(neighbour);
                }
            }
        }
        if next.is_empty() {
            return Err(unsupported(
                "no three faces around the removed patch meet in a corner; the \
                 adjacent faces are parallel and would have to be merged rather \
                 than extended"
                    .to_string(),
            ));
        }
        frontier = next;
    }
}

fn push_plane(set: &mut Vec<Plane>, plane: Plane, eps: f64) {
    if !set.iter().any(|p| p.same_as(&plane, eps)) {
        set.push(plane);
    }
}

enum Corners {
    None,
    One(Point3),
    Many(Vec<Point3>),
}

/// Corners of the `candidates` arrangement that lie on every `required` plane.
fn corners_on(candidates: &[Plane], required: &[Plane], eps: f64) -> Corners {
    let mut found: Vec<Point3> = Vec::new();
    for i in 0..candidates.len() {
        for j in (i + 1)..candidates.len() {
            for k in (j + 1)..candidates.len() {
                let Some(p) = intersect_three_planes(candidates[i], candidates[j], candidates[k])
                else {
                    continue;
                };
                if !required.iter().all(|plane| plane.contains(p, eps)) {
                    continue;
                }
                if !found.iter().any(|point| (*point - p).length() <= eps) {
                    found.push(p);
                }
            }
        }
    }
    match found.as_slice() {
        [] => Corners::None,
        [point] => Corners::One(*point),
        _ => Corners::Many(found),
    }
}

/// Position of the first vertex on a face's outer wire, used to anchor the
/// face's plane equation to its actual geometry.
fn first_wire_vertex(topo: &Topology, face: FaceId) -> Result<Point3, OperationsError> {
    let wire = topo.wire(topo.face(face)?.outer_wire())?;
    let oe = wire.edges().first().ok_or_else(|| {
        unsupported(format!(
            "kept face {} has an empty outer wire",
            face.index()
        ))
    })?;
    let edge = topo.edge(oe.edge())?;
    Ok(topo.vertex(oe.oriented_start(edge))?.point())
}

/// Solve `n·p = d` for three planes, or `None` when they are too near-parallel
/// to define a corner.
fn intersect_three_planes(a: Plane, b: Plane, c: Plane) -> Option<Point3> {
    let bc = b.normal.cross(c.normal);
    let det = a.normal.dot(bc);
    if det.abs() < MIN_PLANE_TRIPLE_DET {
        return None;
    }
    let ca = c.normal.cross(a.normal);
    let ab = a.normal.cross(b.normal);
    let v = (bc * a.d + ca * b.d + ab * c.d) * (1.0 / det);
    Some(Point3::new(v.x(), v.y(), v.z()))
}

/// Walk a wire's vertices, substituting relocated corners and dropping
/// corners that collapsed onto their neighbour.
fn substitute_wire(
    topo: &Topology,
    wire: remus_topology::wire::WireId,
    moved: &BTreeMap<usize, Point3>,
) -> Result<(Vec<Point3>, Vec<Vec<remus_topology::VertexId>>), OperationsError> {
    let tol = Tolerance::new();
    let mut points: Vec<Point3> = Vec::new();
    let mut sources: Vec<Vec<remus_topology::VertexId>> = Vec::new();
    for oe in topo.wire(wire)?.edges() {
        let edge = topo.edge(oe.edge())?;
        let vid = oe.oriented_start(edge);
        let p = moved
            .get(&vid.index())
            .copied()
            .unwrap_or(topo.vertex(vid)?.point());
        if points
            .last()
            .is_none_or(|last| (*last - p).length() > tol.linear)
        {
            points.push(p);
            sources.push(vec![vid]);
        } else if let Some(last) = sources.last_mut() {
            last.push(vid);
        }
    }
    while points.len() >= 2 && (points[0] - points[points.len() - 1]).length() <= tol.linear {
        points.pop();
        if let Some(last) = sources.pop() {
            sources[0].extend(last);
        }
    }
    Ok((points, sources))
}

/// Source groups for a verbatim-copied wire: one single-vertex group per
/// oriented edge start, with no position dedup.
///
/// This mirrors `existing_spec_wire_points` in the assembler exactly (one
/// entry per edge), unlike `substitute_wire` which collapses coincident
/// corners. Verbatim wires keep every edge, so their history sources must
/// keep every corner too, or the source/target corner counts diverge and the
/// boundary history refuses.
fn verbatim_wire_source_groups(
    topo: &Topology,
    wire: remus_topology::wire::WireId,
) -> Result<Vec<Vec<remus_topology::VertexId>>, OperationsError> {
    let mut groups = Vec::new();
    for oe in topo.wire(wire)?.edges() {
        let edge = topo.edge(oe.edge())?;
        groups.push(vec![oe.oriented_start(edge)]);
    }
    Ok(groups)
}

/// Auto-detect small features in a solid.
///
/// Returns face IDs of faces that are likely small features (holes, fillets)
/// based on their area being below the threshold.
///
/// # Errors
///
/// Returns an error if topology lookups or area computation fails.
pub fn detect_small_features(
    topo: &Topology,
    solid: SolidId,
    area_threshold: f64,
    deflection: f64,
) -> Result<Vec<FaceId>, OperationsError> {
    if !area_threshold.is_finite() || area_threshold < 0.0 {
        return Err(OperationsError::InvalidInput {
            reason: format!("area threshold must be finite and non-negative, got {area_threshold}"),
        });
    }
    if !deflection.is_finite() || deflection <= 0.0 {
        return Err(OperationsError::InvalidInput {
            reason: format!("deflection must be finite and positive, got {deflection}"),
        });
    }
    let solid_data = topo.solid(solid)?;
    let shell = topo.shell(solid_data.outer_shell())?;

    let mut small_faces = Vec::new();

    for &fid in shell.faces() {
        let area = crate::measure::face_area(topo, fid, deflection)?;
        if area < area_threshold {
            small_faces.push(fid);
        }
    }

    Ok(small_faces)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;
    use crate::primitives::make_box;
    use remus_math::curves::Circle3D;
    use remus_topology::edge::Edge;
    use remus_topology::vertex::Vertex;

    #[test]
    fn corner_grid_far_from_the_origin_does_not_overflow() {
        // At 2e12 with a 1e-7 tolerance the cell index saturates at i64::MAX;
        // stepping to a neighbour cell overflowed and panicked.
        let far = Point3::new(2e12, -2e12, 2e12);
        let near = Point3::new(1.0, 2.0, 3.0);
        let joined = vec![vec![far, near], vec![far]];
        assert!(ensure_specs_connected(&joined, 1e-7).is_ok());
        let apart = vec![vec![far], vec![near]];
        let err = ensure_specs_connected(&apart, 1e-7)
            .unwrap_err()
            .to_string();
        assert!(err.contains("share no corner; the extended faces"), "{err}");
    }

    #[test]
    fn stale_assembly_boundary_maps_leave_references_unresolved() {
        use crate::journal_ops::{begin_scoped, solid_entity_keys};
        use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
        use remus_topology::journal::{EntityKind, EventDraft, EvolutionDraft};
        use remus_topology::naming::{PersistentRef, Resolution, resolve};

        for stale_vertices in [false, true] {
            let mut topo = Topology::new();
            let source = make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
            let result = make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
            let vertices = solid_vertices(&topo, source).unwrap();
            let result_vertices = solid_vertices(&topo, result).unwrap();
            let edges = solid_edges(&topo, source).unwrap();
            let mapping: BTreeMap<_, _> = vertices
                .iter()
                .copied()
                .zip(result_vertices.iter().copied())
                .collect();
            let mut boundary_edges = remus_math::det_hash::DetHashMap::default();
            for &id in &edges {
                let edge = topo.edge(id).unwrap();
                let a = mapping[&edge.start()].index();
                let b = mapping[&edge.end()].index();
                // Refinement retired the captured edge while keeping its endpoint pair.
                boundary_edges.insert((a.min(b), a.max(b)), id);
            }
            let assembly = crate::boolean::assembly::MixedAssemblyResult {
                solid: result,
                faces_by_spec: Vec::new(),
                vertices_by_spec: vec![vec![
                    vertices
                        .iter()
                        .map(|v| Some(if stale_vertices { *v } else { mapping[v] }))
                        .collect(),
                ]],
                boundary_edges,
            };
            let groups = vec![vec![vertices.iter().map(|&v| vec![v]).collect()]];
            let history = extended_boundary_history(
                &topo,
                &solid_faces(&topo, source).unwrap(),
                &groups,
                &edges.iter().copied().collect(),
                &assembly,
            )
            .unwrap();
            assert!(history.iter().all(|(key, _)| key.kind != EntityKind::Edge));
            if stale_vertices {
                assert!(history.is_empty());
            }

            let keys = solid_entity_keys(&topo, source).unwrap();
            let pending = begin_scoped(&mut topo, "anchor", &[source]).unwrap();
            let mut draft = EvolutionDraft::construction();
            for &key in &keys {
                draft.push(
                    key,
                    EventDraft::Generated {
                        sources: Vec::new(),
                    },
                );
            }
            let anchor = topo.journal_record_evolution(pending, draft).unwrap();
            let pending = begin_scoped(&mut topo, "defeature", &[source]).unwrap();
            let mut draft = EvolutionDraft::construction();
            draft.add_scope(solid_entity_keys(&topo, result).unwrap());
            for (source, target) in history {
                match target {
                    Some(target) => draft.push(target, EventDraft::Modified { from: source }),
                    None => draft.push(source, EventDraft::Deleted),
                }
            }
            let op = topo.journal_record_evolution(pending, draft).unwrap();
            for kind in [EntityKind::Edge, EntityKind::Vertex] {
                if kind == EntityKind::Vertex && !stale_vertices {
                    continue;
                }
                for index in 0..keys.iter().filter(|key| key.kind == kind).count() {
                    assert!(matches!(
                        resolve(&topo, &PersistentRef::operation_output(anchor, kind, index)),
                        Resolution::UnresolvedAcrossOperation { op: actual, .. } if actual == op
                    ));
                }
            }
            assert!(topo.edge(edges[0]).is_ok());
            assert!(!solid_edges(&topo, result).unwrap().contains(&edges[0]));
        }
    }

    #[test]
    fn defeature_refuses_to_leave_an_open_shell() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        let solid_data = topo.solid(solid).unwrap();
        let shell = topo.shell(solid_data.outer_shell()).unwrap();
        let faces: Vec<FaceId> = shell.faces().to_vec();
        assert_eq!(faces.len(), 6);

        // Two faces of a box cannot be healed away: the four remaining side
        // planes are pairwise parallel and never close.
        let err = defeature(&mut topo, solid, &[faces[0], faces[1]]).unwrap_err();
        assert!(
            matches!(err, OperationsError::Unsupported { operation, .. } if operation == OP),
            "expected a typed refusal, got {err:?}"
        );
    }

    #[test]
    fn curved_wound_collapse_uses_rebuild_tolerance() {
        let mut topo = Topology::new();
        let start = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let end = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let circle =
            Circle3D::new(Point3::new(0.5, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.5).unwrap();
        let edge = topo.add_edge(Edge::new(start, end, EdgeCurve::Circle(circle)));
        let wound = Wound {
            kept_side: BTreeMap::from([(edge.index(), 0)]),
        };
        let moved = BTreeMap::from([
            (start.index(), Point3::new(1.0e9, 0.0, 0.0)),
            (end.index(), Point3::new(1.0e9 + 0.05, 0.0, 0.0)),
        ]);

        assert!(
            !wound_edge_collapses(
                &topo,
                topo.edge(edge).unwrap(),
                edge,
                &moved,
                &wound,
                Tolerance::new().linear,
            )
            .unwrap()
        );
    }

    #[test]
    fn closed_curved_wound_never_collapses_from_its_single_vertex() {
        let mut topo = Topology::new();
        let vertex = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let edge = topo.add_edge(Edge::new(vertex, vertex, EdgeCurve::Circle(circle)));
        let wound = Wound {
            kept_side: BTreeMap::from([(edge.index(), 0)]),
        };
        let moved = BTreeMap::from([(vertex.index(), Point3::new(0.0, 0.0, 0.0))]);

        assert!(
            !wound_edge_collapses(
                &topo,
                topo.edge(edge).unwrap(),
                edge,
                &moved,
                &wound,
                Tolerance::new().linear,
            )
            .unwrap()
        );
    }

    #[test]
    fn defeature_too_many_faces_error() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        let solid_data = topo.solid(solid).unwrap();
        let shell = topo.shell(solid_data.outer_shell()).unwrap();
        let faces: Vec<FaceId> = shell.faces().to_vec();

        // Remove 3 faces — only 3 left, which is below minimum
        let result = defeature(&mut topo, solid, &[faces[0], faces[1], faces[2]]);
        assert!(result.is_err());
    }

    #[test]
    fn defeature_empty_selection_error() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        let result = defeature(&mut topo, solid, &[]);
        assert!(result.is_err());
    }

    #[test]
    fn defeature_rejects_face_outside_solid() {
        let mut topo = Topology::new();
        let a = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        let b = make_box(&mut topo, 3.0, 3.0, 3.0).unwrap();
        let foreign = topo
            .shell(topo.solid(b).unwrap().outer_shell())
            .unwrap()
            .faces()[0];

        let err = defeature(&mut topo, a, &[foreign]).unwrap_err();
        assert!(
            matches!(err, OperationsError::InvalidInput { .. }),
            "expected InvalidInput, got {err:?}"
        );
    }

    #[test]
    fn detect_no_small_features_in_box() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        // Box faces have area 4.0, threshold 0.1 should find nothing
        let small = detect_small_features(&topo, solid, 0.1, 0.1).unwrap();
        assert!(small.is_empty(), "box should have no small features");
    }

    #[test]
    fn detect_all_faces_with_large_threshold() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 0.01, 0.01, 0.01).unwrap();

        // Very small box — all faces should be below threshold 1.0
        let small = detect_small_features(&topo, solid, 1.0, 0.01).unwrap();
        assert_eq!(small.len(), 6, "all 6 faces of tiny box should be small");
    }
}
