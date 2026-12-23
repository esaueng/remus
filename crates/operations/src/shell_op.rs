// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Shell (hollow/offset) operation for creating thin-walled solids.
//!
//! Offsets faces of a solid inward to create a hollow shell with
//! uniform wall thickness. Optionally removes specified faces to
//! create openings.
//!
//! The outer surface of the result is the input's own surface, minus the
//! faces opened. It is therefore carried through verbatim rather than
//! rebuilt: exact surfaces, exact curved edges, orientation, and every inner
//! wire. A body with a bore keeps its bore.
//!
//! The inner surface is genuinely new geometry — each kept face displaced one
//! wall thickness along the negative of its OUTWARD normal — so it is built
//! from positions. A hole in a face is displaced with it, by the same miter
//! vectors that place the face's own corners, which is why a bore's mouth in
//! the inner cap lands exactly on the rim of the offset bore wall.
//!
//! "Inward" is signed by the face, not by the surface: a bore's wall faces
//! its own axis, so offsetting into the metal WIDENS it, where the same
//! offset on a boss narrows it.

use std::collections::{HashMap, HashSet};

use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;
use remus_topology::wire::OrientedEdge;

use crate::boolean::{FaceSpec, assemble_solid_mixed_with_history};
use crate::dot_normal_point;
use remus_math::compact_sort::CompactSort;

/// Operation name carried by [`crate::OperationsError::Unsupported`] refusals.
const OP: &str = "shell";

/// Contributing carriers per quantized vertex, for the narrow exact coaxial
/// bore repair: the surface, the face's concavity (reversal flag), whether the
/// face was opened, and the source face.
type Contributor = (FaceSurface, bool, bool, FaceId);

/// Deflection for the closing volume check. `solid_volume` integrates the
/// analytic surfaces a shell is made of in closed form, so this only bounds
/// the fallback paths.
const VOLUME_DEFLECTION: f64 = 0.01;

/// Maximum number of polygon vertices the rim containment pass may inspect.
///
/// Containment is pairwise in the number of coplanar loops. Bounding this
/// work prevents crafted, highly perforated faces from monopolising a worker.
const MAX_RIM_CONTAINMENT_WORK: usize = 1_000_000;

// Carrier-consistency bound for inner analytic-curved boundaries.
//
// The miter is the intersection of the offset *tangent planes* at a vertex,
// not of the offset surfaces themselves. On planes it is exact; on a curved
// carrier it misses radially by order `t²/r`. An analytic carrier whose
// boundary has left the carrier is not exact, however small the fraction of
// the wall (B76 thin 1.8–11.9% and the box-fuse-cylinder boss thin 8.6–29.3%
// at 0.05–0.16 both mesh shut indexed+welded yet sit 0.0009–0.047 off
// carrier). Exactness is therefore judged against the kernel tolerance
// contract (`OperationContext` default tolerance: linear 1e-7, relative
// 1e-10), not against a fraction of the wall: every inner analytic-curved
// vertex must lie on its offset carrier within the scale-aware bound below.
// A closed welded mesh is not an exactness certificate — B76 open-thick (11
// indexed / 0 welded) and B78 open-thin (3–5 indexed / 0 welded) both pass the
// weld while leaking indexed edges.
//
// The bounded exact support domain is the set where the miter coincides with
// the true offset-surface intersection within that bound: all-planar bodies,
// orthogonal plane–cylinder junctions (cylinder cups, bored plates: 5e-8),
// concentric spherical hollows (vertices 4e-8; edge chords carry the input's
// own segmentation sag, shared through the vertex-quantized edge pool), and
// coaxial sphere–cylinder bores repaired below via `exact_sphere_cylinder`.
// Oblique plane–sphere / plane–cylinder fuse seams (B76/B78, 0.0009–0.72 off
// at every thickness including thin) lie outside: their exact offset-surface
// intersections exist as primitives (`intersect_plane_sphere`,
// `intersect_plane_cylinder`) but the shell's miter-plus-shared-edge
// construction does not establish them with shared edge topology, so they
// refuse here with the missing primitive named, and `moved_skin` builds those
// whose carriers all meet in lines and circles. NURBS inner skins are exempt —
// they already disclose `Approximate` — and planes are exempt — the miter is
// their exact intersection.

fn unsupported(reason: impl Into<String>) -> crate::OperationsError {
    crate::OperationsError::Unsupported {
        operation: OP,
        reason: reason.into(),
    }
}

/// Compute the inner vertex position using miter-vector offset.
///
/// Given a vertex with normals from adjacent faces, solves for the offset
/// direction that satisfies `m · n_i = 1` for all non-open face normals
/// (open face normals contribute 0). The inner position is:
///   `inner = outer - thickness * m`
///
/// For 3 linearly independent normals, this is equivalent to 3-plane
/// intersection. For 2 normals, it produces the least-norm miter (the
/// shortest offset vector satisfying both constraints). For 1 normal,
/// it offsets along that normal.
fn compute_miter_offset(outer: Point3, unique_normals: &[(Vec3, bool)], thickness: f64) -> Point3 {
    // Build system: for each unique normal, m · n_i = weight_i
    // where weight_i = 1.0 for non-open faces, 0.0 for open faces.
    let mut normals: Vec<Vec3> = Vec::new();
    let mut weights: Vec<f64> = Vec::new();

    for &(n, is_open) in unique_normals {
        normals.push(n);
        weights.push(if is_open { 0.0 } else { 1.0 });
    }

    let miter = match normals.len() {
        0 => return outer,
        1 => {
            // Single normal: offset along it.
            normals[0] * weights[0]
        }
        2 => {
            // Two normals: least-norm solution of [n1; n2] · m = [w1; w2].
            // m = N^T (N N^T)^{-1} w
            let n1 = normals[0];
            let n2 = normals[1];
            let w1 = weights[0];
            let w2 = weights[1];

            let g11 = n1.dot(n1);
            let g12 = n1.dot(n2);
            let g22 = n2.dot(n2);
            let det = g11 * g22 - g12 * g12;

            if det.abs() < 1e-12 {
                // Nearly parallel normals: just use the first non-open one.
                if w1 > 0.5 { n1 * w1 } else { n2 * w2 }
            } else {
                let inv_det = 1.0 / det;
                let a1 = (g22 * w1 - g12 * w2) * inv_det;
                let a2 = (-g12 * w1 + g11 * w2) * inv_det;
                n1 * a1 + n2 * a2
            }
        }
        _ => {
            // Three or more normals: use the first 3 linearly independent
            // normals and solve via Cramer's rule (3-plane intersection).
            let n1 = normals[0];
            let n2 = normals[1];
            let n3 = normals[2];
            let w1 = weights[0];
            let w2 = weights[1];
            let w3 = weights[2];

            let n2_cross_n3 = n2.cross(n3);
            let det = n1.dot(n2_cross_n3);

            if det.abs() < 1e-12 {
                // Degenerate: fall back to 2-normal solution with first two.
                let g11 = n1.dot(n1);
                let g12 = n1.dot(n2);
                let g22 = n2.dot(n2);
                let d2 = g11 * g22 - g12 * g12;
                if d2.abs() < 1e-12 {
                    n1 * w1
                } else {
                    let inv = 1.0 / d2;
                    let a1 = (g22 * w1 - g12 * w2) * inv;
                    let a2 = (-g12 * w1 + g11 * w2) * inv;
                    n1 * a1 + n2 * a2
                }
            } else {
                let n3_cross_n1 = n3.cross(n1);
                let n1_cross_n2 = n1.cross(n2);
                let inv_det = 1.0 / det;
                let mx =
                    (w1 * n2_cross_n3.x() + w2 * n3_cross_n1.x() + w3 * n1_cross_n2.x()) * inv_det;
                let my =
                    (w1 * n2_cross_n3.y() + w2 * n3_cross_n1.y() + w3 * n1_cross_n2.y()) * inv_det;
                let mz =
                    (w1 * n2_cross_n3.z() + w2 * n3_cross_n1.z() + w3 * n1_cross_n2.z()) * inv_det;
                Vec3::new(mx, my, mz)
            }
        }
    };

    Point3::new(
        outer.x() - thickness * miter.x(),
        outer.y() - thickness * miter.y(),
        outer.z() - thickness * miter.z(),
    )
}

/// The result quality a quality-disclosing shell reports.
///
/// Mirrors [`crate::boolean::BooleanQuality`]: the result type tells the
/// caller whether the inner skin is exact analytic geometry or carries a
/// sampled approximation — never a bare handle plus a log line.
#[derive(Debug, Clone, PartialEq)]
pub enum ShellQuality {
    /// Every inner face is the exact analytic offset of its source face;
    /// analytic surface types are preserved.
    Exact,
    /// The sampled NURBS offset built the inner skin for the named faces.
    /// `deflection` is the sample-grid spacing in model units the refit ran
    /// at; analytic surface types were lost on those faces.
    Approximate {
        /// Model-unit sample spacing of the NURBS refit.
        deflection: f64,
        /// Source-face indices whose inner skin is sampled, in face order.
        sampled_faces: Vec<usize>,
    },
}

/// A shell result with its disclosed quality.
#[derive(Debug, Clone, PartialEq)]
pub struct ShellOutcome {
    /// The shelled solid.
    pub solid: SolidId,
    /// How the inner skin was produced. Never silently approximate: a
    /// sampled inner face is visible here.
    pub quality: ShellQuality,
}

/// A [`ShellOutcome`] with its construction-derived face evolution.
#[derive(Debug, Clone)]
pub struct ShellOutcomeWithEvolution {
    /// The shelled solid with its disclosed quality.
    pub outcome: ShellOutcome,
    /// Face evolution recorded while the hollow body was built; see
    /// [`shell_with_evolution`].
    pub evolution: crate::evolution::EvolutionMap,
}

impl ShellOutcomeWithEvolution {
    /// Split into the plain `(solid, evolution)` pair
    /// [`shell_with_evolution`] returns. The quality is dropped, so prefer
    /// matching on [`Self::outcome`] first.
    #[must_use]
    pub fn into_inner(self) -> (SolidId, crate::evolution::EvolutionMap) {
        (self.outcome.solid, self.evolution)
    }
}

/// Create a hollow shell from a solid by offsetting faces inward.
///
/// Each face is offset inward by `thickness` along its OUTWARD normal, which
/// is not its surface's normal when the face is reversed: hollowing widens a
/// bore and narrows a boss. Every kept face — planar, cylindrical, conical,
/// spherical, toroidal — is offset by the exact analytic rule for its surface
/// family, so the inner skin preserves analytic surface types with no
/// sampling and no discretization knob.
///
/// A NURBS face has no exact offset in the kernel's surface vocabulary: its
/// true offset is not a NURBS surface of bounded degree. NURBS faces are
/// refused with [`crate::OperationsError::Unsupported`] (never silently
/// refit). Callers that accept an approximate NURBS inner skin use
/// [`shell_outcome_with_evolution`] and read the disclosed [`ShellQuality`]
/// from the outcome; the plain [`shell`] entry point stays exact-only.
///
/// Carries every face's inner wires onto both skins, so a body
/// with a bore comes back with the bore.
///
/// Each sealed cavity is stored in its own inner shell. Modifiers that
/// require a single shell, including the basic fillet and chamfer entry
/// points, refuse such solids. For a round on a clear exterior edge,
/// [`crate::blend_ops::fillet_cascade`] can carry the cavity through.
///
/// If `open_faces`
/// is non-empty, those faces are removed from both the outer
/// and inner shells, and the wall they expose is rimmed with one annular face
/// per nested pair of boundary loops in the opened face's plane.
///
/// The result is closed: every edge is shared by exactly two face uses. A
/// result that is not is refused rather than returned.
///
/// # Errors
///
/// Returns [`crate::OperationsError::InvalidInput`] if `thickness` is
/// non-positive, if a face in `open_faces` is not part of the solid, or if
/// the offset would collapse a sphere through its own centre, or if
/// opposing planes of a convex opening leave no room for the hollow.
///
/// Returns [`crate::OperationsError::Unsupported`] when the hollow body has
/// no exact construction: a kept NURBS face, an opened face that is not planar, a free boundary
/// that lies in none of the opened faces' planes or does not close into a
/// loop, or a result that comes back open, invalid, enclosing no volume, or
/// with a cavity skin that passes through itself (two walls of the source
/// closer than twice the thickness, such as pockets facing each other across
/// a thin web). Any failure rolls the topology back.
pub fn shell(
    topo: &mut Topology,
    solid: SolidId,
    thickness: f64,
    open_faces: &[FaceId],
) -> Result<SolidId, crate::OperationsError> {
    Ok(shell_with_evolution(topo, solid, thickness, open_faces)?.0)
}

/// [`shell`] with construction-derived face evolution.
///
/// Recorded while the hollow body is built, never recovered geometrically:
/// each kept outer face is `modified` (copied through), each inner-skin face
/// is `generated` from the source face it offsets, each opened face is
/// `deleted`, and each rim annulus — synthesised from the open boundary
/// rather than any one face — is `unresolved` with the opened faces as its
/// candidates.
///
/// # Errors
///
/// Exactly [`shell`]'s errors. Any failure rolls the topology back.
#[allow(clippy::too_many_lines)]
pub fn shell_with_evolution(
    topo: &mut Topology,
    solid: SolidId,
    thickness: f64,
    open_faces: &[FaceId],
) -> Result<(SolidId, crate::evolution::EvolutionMap), crate::OperationsError> {
    Ok(shell_outcome_with_evolution(topo, solid, thickness, open_faces, None)?.into_inner())
}

/// A shell run with an explicit approximation policy, disclosing the result
/// quality — the [`ShellOutcome`] analogue of
/// [`crate::boolean::boolean_with_context`].
///
/// - `approximation: None` is the exact-only policy: a solid whose kept faces
///   include a NURBS face fails with [`crate::OperationsError::Unsupported`]
///   naming the first NURBS face, instead of degrading to a sampled refit.
///   This is what [`shell`] and [`shell_with_evolution`] run.
/// - `approximation: Some(deflection)` permits the sampled NURBS path at the
///   given model-unit sample spacing, and the outcome reports
///   [`ShellQuality::Approximate`] naming every sampled source face. The
///   spacing plays the same role as the [`crate::boolean::BooleanQuality`]
///   deflection: it is the disclosure of what ran, not a quality claim.
///
/// Every error rolls the topology back.
///
/// # Errors
///
/// Returns [`shell`]'s errors, plus the exact-only refusal above, plus an
/// [`crate::OperationsError::InvalidInput`] refusal for a non-finite or
/// non-positive `deflection`.
#[allow(clippy::too_many_lines)]
pub fn shell_outcome_with_evolution(
    topo: &mut Topology,
    solid: SolidId,
    thickness: f64,
    open_faces: &[FaceId],
    approximation: Option<f64>,
) -> Result<ShellOutcomeWithEvolution, crate::OperationsError> {
    if let Some(deflection) = approximation
        && (!deflection.is_finite() || deflection <= 0.0)
    {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "shell approximation spacing must be finite and positive, got {deflection}"
            ),
        });
    }
    let refusal = match remus_topology::transaction::run_transacted(topo, |topology| {
        shell_with_evolution_impl(topology, solid, thickness, open_faces, approximation).map(
            |(solid, evolution, quality)| ShellOutcomeWithEvolution {
                outcome: ShellOutcome { solid, quality },
                evolution,
            },
        )
    }) {
        Ok(outcome) => return Ok(outcome),
        Err(refusal) => refusal,
    };
    if crate::boolean::stops_the_operation(&refusal) {
        return Err(refusal);
    }
    // Only where that construction refuses; its own refusal stands if this
    // one has nothing better.
    match moved_skin::shell(topo, solid, thickness, open_faces) {
        Ok((solid, evolution)) => Ok(ShellOutcomeWithEvolution {
            outcome: ShellOutcome {
                solid,
                quality: ShellQuality::Exact,
            },
            evolution,
        }),
        Err(stop) if crate::boolean::stops_the_operation(&stop) => Err(stop),
        Err(other) => {
            log::debug!("shell: no moved skin either: {other}");
            Err(refusal)
        }
    }
}

#[allow(clippy::too_many_lines)]
fn shell_with_evolution_impl(
    topo: &mut Topology,
    solid: SolidId,
    thickness: f64,
    open_faces: &[FaceId],
    approximation: Option<f64>,
) -> Result<(SolidId, crate::evolution::EvolutionMap, ShellQuality), crate::OperationsError> {
    let tol = Tolerance::new();

    if !thickness.is_finite() || thickness <= tol.linear {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("shell thickness must be finite and positive, got {thickness}"),
        });
    }
    crate::refuse_cavity_shells(topo, solid, "shell")?;

    let solid_data = topo.solid(solid)?;
    let shell_data = topo.shell(solid_data.outer_shell())?;
    let all_face_ids: Vec<FaceId> = shell_data.faces().to_vec();
    // The qualified fold-removal cell starts from a hole-free planar prism.
    // A pocket or bore gives the generated skin additional, legitimate face
    // connectivity that geometry alone cannot distinguish from the collapsed
    // component proof, so faces with inner wires stay on the established
    // shell gate.
    // Judged per connected lump of the outer shell, not per body: a disjoint
    // fuse (box + far sphere, Fuzz Smoke 2026-09-22) carries an all-planar
    // lump whose inner prism can fully collapse while the curved lump keeps
    // the whole-body test false, and the inverted cavity then shipped through
    // the ordinary gate.
    // Hole-free planar faces are collected per lump for open shells (the
    // established gate: the rim joins outer and inner into one component,
    // so the fold remover must only see all-planar lumps), and per hole-free
    // lump for closed hollows: a box cut by a sphere (Fuzz Smoke 2026-09-27,
    // `modifier_ops` crash-c74759d0, 8 faces, no holes) collapses its thin
    // planar walls exactly like the standalone box, but the all-planar gate
    // let the mixed plane-plus-sphere lump through and the crossed inner
    // walls (1.0 - 2*0.6 < 0) meshed open at fine deflection while passing
    // coarsely. Lumps carrying a pocket or bore (any inner wire) stay on the
    // established gate, preserving the pocketed-block and drilled-sphere
    // hollows. The fold remover only removes the qualified all-planar
    // L-prism cell; a closed mixed hole-free lump with a folded planar
    // subset fails closed as unqualified rather than shipping an inverted
    // cavity.
    // A box fused with an oblique cylinder boss (Fuzz Smoke 2026-09-29,
    // `modifier_ops` crash-26090c90, 9 faces with one holed cylinder lateral)
    // carries the same crossed planar walls at 0.6, but its fuse-seam inner
    // wire keeps the lump holed, so this gate still excludes it; that witness
    // is refused instead by the curved off-carrier gate below (its inner
    // cylinder misses by 119% of the wall). Broadening this gate to holed
    // lumps was tried and reverted: the remover reports the thin valid
    // hollows (0.05–0.16, mesh shut) as outside its cell, so it would
    // blanket-refuse the qualified domain it is meant to protect.
    let components = crate::boolean::assembly::face_components(topo, solid);
    let planar_fold_sources: HashSet<usize> = components
        .iter()
        .filter(|component| {
            component.iter().all(|id| {
                topo.face(*id).is_ok_and(|face| {
                    face.inner_wires().is_empty()
                        && (open_faces.is_empty() || face.surface().is_planar())
                })
            })
        })
        .flatten()
        .copied()
        .filter(|id| topo.face(*id).is_ok_and(|face| face.surface().is_planar()))
        .map(remus_topology::arena::Id::index)
        .collect();

    let open_set: HashSet<usize> = open_faces.iter().map(|f| f.index()).collect();

    let solid_face_set: HashSet<usize> = all_face_ids.iter().map(|f| f.index()).collect();
    for &of in open_faces {
        if !solid_face_set.contains(&of.index()) {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!("face {} is not part of the solid", of.index()),
            });
        }
    }

    // A complete frustum has circular intersections at both ends. Keep
    // those exact curves out of the sampled boundary / miter path.
    if let [a, b, c] = all_face_ids.as_slice() {
        for (wall, caps) in [(*a, [*b, *c]), (*b, [*c, *a]), (*c, [*a, *b])] {
            if matches!(topo.face(wall)?.surface(), FaceSurface::Cone(_))
                && topo.face(caps[0])?.surface().is_planar()
                && topo.face(caps[1])?.surface().is_planar()
            {
                let (body, evolution) =
                    shell_frustum(topo, solid, wall, caps, thickness, &open_set)?;
                return finish_shell(
                    topo,
                    body,
                    evolution,
                    tol.linear,
                    &planar_fold_sources,
                    None,
                )
                .map(|(body, evolution)| (body, evolution, ShellQuality::Exact));
            }
        }
    }

    // Collect face vertex data (samples curved edges for proper polygons).
    // A face's holes are collected alongside its boundary: they are part of
    // the face, they move with it, and dropping them here is what filled a
    // shelled body's bores back in.
    let mut face_verts: Vec<(FaceId, Vec<Point3>)> = Vec::new();
    let mut face_holes: Vec<Vec<Vec<Point3>>> = Vec::new();
    for &fid in &all_face_ids {
        let verts =
            crate::boolean::wire_polygon_closed_subloops(topo, topo.face(fid)?.outer_wire())?;
        face_verts.push((fid, verts));
        let hole_wires: Vec<_> = topo.face(fid)?.inner_wires().to_vec();
        let mut holes = Vec::with_capacity(hole_wires.len());
        for wid in hole_wires {
            holes.push(crate::boolean::wire_polygon(topo, wid)?);
        }
        face_holes.push(holes);
    }

    // Carrier-consistency bound from the kernel tolerance contract
    // (`OperationContext::default().tolerance`: linear 1e-7, relative 1e-10),
    // scale-relativized by the input extent so 1e-3/1/1e3 positives share one
    // gate: exact miter vertices sit at 0–5e-8 absolute across those scales,
    // while oblique/curved–curved miter misses sit at 0.0009–0.72 (thin through
    // thick). Never a fraction of the wall.
    let diag = {
        let mut min = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut max = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        let mut any = false;
        for (_, verts) in &face_verts {
            for p in verts {
                min = Point3::new(min.x().min(p.x()), min.y().min(p.y()), min.z().min(p.z()));
                max = Point3::new(max.x().max(p.x()), max.y().max(p.y()), max.z().max(p.z()));
                any = true;
            }
        }
        for holes in &face_holes {
            for rim in holes {
                for p in rim {
                    min = Point3::new(min.x().min(p.x()), min.y().min(p.y()), min.z().min(p.z()));
                    max = Point3::new(max.x().max(p.x()), max.y().max(p.y()), max.z().max(p.z()));
                    any = true;
                }
            }
        }
        if any { (max - min).length() } else { thickness }
    };
    let carrier_bound = tol.linear.max(tol.relative * diag.max(thickness));
    if !open_set.is_empty()
        && components.len() == 1
        && planar_fold_sources.len() == face_verts.len()
    {
        check_open_wall_clearance(topo, &face_verts, &open_set, thickness, diag, tol)?;
    }

    let mut result_specs: Vec<FaceSpec> = Vec::new();
    // In step with `result_specs`: which input face each spec derives from,
    // and whether it is a fresh inner-skin face (`generated`) or the outer
    // face carried through (`modified`).
    let mut spec_sources: Vec<(usize, bool)> = Vec::new();
    // Source-face indices whose inner skin the sampled NURBS path built, in
    // face order. Empty on the exact-only policy; reported in the outcome
    // when the caller opted into approximation.
    let mut sampled: Vec<usize> = Vec::new();

    // ─── Phase 1: Build vertex→normals map using ALL face types ───────────
    //
    // For each vertex, collect the outward surface normals from ALL adjacent
    // faces (planar and non-planar). We use these to compute a miter vector
    // that gives the correct inner vertex position at the intersection of
    // all offset surfaces meeting at that vertex.
    let inv_tol = 1.0 / tol.linear;
    let quantize_pt = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * inv_tol).round() as i64,
            (p.y() * inv_tol).round() as i64,
            (p.z() * inv_tol).round() as i64,
        )
    };

    let mut vertex_normals: HashMap<(i64, i64, i64), Vec<(Vec3, bool)>> = HashMap::new();
    let mut vertex_contributors: HashMap<(i64, i64, i64), Vec<Contributor>> = HashMap::new();
    // One precise outer position per key: the quantized reconstruction alone
    // carries up to half a grid step (5e-8) of error, the whole budget.
    let mut outer_rep: HashMap<(i64, i64, i64), Point3> = HashMap::new();
    let mut collapsing_fillets = Vec::new();

    for (&(fid, ref verts), holes) in face_verts.iter().zip(&face_holes) {
        let face = topo.face(fid)?;
        let is_open = open_set.contains(&fid.index());
        let concave = face.is_reversed();

        // A swallowed fillet's own normal at a tangency duplicates the
        // wall normal. Keep both extremes for the general strip miter, and
        // resolve prismatic fillets once both wall planes are known.
        let extreme_normals = if let FaceSurface::Cylinder(cyl) = face.surface()
            && !concave
            && cyl.radius() - thickness <= tol.linear
        {
            if holes.is_empty() && !is_open {
                collapsing_fillets.push((fid, verts));
            }
            extreme_face_normals(&face_surface_normals(face, verts))
        } else {
            None
        };

        // A hole's rim is normally also on the wall that bounds it, so its
        // normals arrive twice over; a rim shared by two holed faces would
        // otherwise contribute none at all and be left un-offset.
        for v in verts.iter().chain(holes.iter().flatten()) {
            let (u, v_param) = face.surface().project_point(*v).unwrap_or((0.0, 0.0));
            let mut normal = face.surface().normal(u, v_param);
            // Account for the face's reversal flag: when a face is reversed,
            // the native surface normal points in the wrong direction.
            if face.is_reversed() {
                normal = -normal;
            }
            let key = quantize_pt(*v);
            let entry = vertex_normals.entry(key).or_default();
            if let Some((n_a, n_b)) = extreme_normals {
                entry.push((n_a, is_open));
                entry.push((n_b, is_open));
            } else {
                entry.push((normal, is_open));
            }
            vertex_contributors.entry(key).or_default().push((
                face.surface().clone(),
                concave,
                is_open,
                fid,
            ));
            outer_rep.entry(key).or_insert(*v);
        }
    }

    // ─── Phase 2: Compute inner vertex positions via miter vectors ────────
    //
    // The miter vector m at a vertex satisfies m · n_i = 1 for each unique
    // face normal n_i. The inner position is: inner = outer - thickness * m.
    // This correctly handles vertices where 2 or 3 offset surfaces intersect
    // (including non-planar surfaces like cylinders at tangent points).
    //
    // For open faces, the offset distance is 0 (the rim vertex stays on the
    // original plane), so we use n_i with a weight of 0 in that direction.
    let mut inner_pos: HashMap<(i64, i64, i64), Point3> = HashMap::new();

    for (&key, normals) in &vertex_normals {
        // Deduplicate nearly-parallel normals, keeping track of whether
        // each unique normal is offset (non-open) or stays (open).
        let mut unique: Vec<(Vec3, bool)> = Vec::new();
        for &(n, is_open) in normals {
            // Use cosine similarity to deduplicate nearly-parallel normals.
            // At tangent points (where a flat face meets a curved face),
            // normals can differ by small amounts that still cause near-singular
            // miter vectors if treated as independent.
            let dominated = unique.iter_mut().any(|(un, existing_open)| {
                let dot = un.dot(n);
                if dot > 0.995 {
                    // Nearly parallel — merge. Prefer the non-open (offset) variant.
                    if *existing_open && !is_open {
                        *un = n;
                        *existing_open = false;
                    }
                    true
                } else {
                    false
                }
            });
            if !dominated {
                unique.push((n, is_open));
            }
        }

        // Reconstruct the outer point from the quantized key.
        let outer_pt = Point3::new(
            key.0 as f64 / inv_tol,
            key.1 as f64 / inv_tol,
            key.2 as f64 / inv_tol,
        );

        // Build the miter offset: solve N · m = b where b_i = thickness
        // for non-open faces, 0 for open faces. Narrow exact repair first:
        // coaxial sphere–cylinder bore rims (a bore through a sphere meets
        // along two circles whose miter misses by ~t²/r — 0.10 at t=1, R=10,
        // r=3 — while sharing vertices keeps even the indexed mesh closed,
        // the mislabelled-Exact class this campaign removes). The true offset
        // intersection is two circles from `exact_sphere_cylinder` (coaxial
        // only; quartic otherwise, left to the refusal below): where the
        // vertex's contributors are exactly one sphere and one cylinder,
        // coaxial within tolerance and both closed, the inner point goes on
        // the offset circles at the outer azimuth, exactly on both carriers
        // with shared topology through the same `inner_pos` pool. All other
        // curved–curved or oblique junctions keep the miter and meet the
        // tolerance gate below.
        // Both start from the stored outer point: the point rebuilt from
        // the key carries up to half a grid step (5e-8 absolute) of
        // rounding, which moved every inner vertex by that much whatever
        // the part's size and put small hollows off their carriers (B367).
        let outer_exact = outer_rep.get(&key).copied().unwrap_or(outer_pt);
        let inner = if let Some(exact) = exact_coaxial_bore_inner_point(
            vertex_contributors.get(&key),
            outer_exact,
            thickness,
            tol.linear,
        ) {
            exact
        } else {
            compute_miter_offset(outer_exact, &unique, thickness)
        };
        inner_pos.insert(key, inner);
    }

    // Collapse both tangencies together in the shared position map, so
    // the cap and the two walls acquire the very same sharp edge endpoints.
    // Remember which end of which cylinder each collapsed vertex came
    // from. Equal coordinates alone do not prove a vanishing cap seam.
    let mut sharp_vertices = HashMap::new();
    let mut incidence = FilletIncidence::new();
    for (fid, verts) in collapsing_fillets {
        if let Some(ends) = collapsed_fillet_corners(
            topo,
            fid,
            verts,
            |p| vertex_contributors.get(&quantize_pt(p)).map(Vec::as_slice),
            &mut incidence,
            thickness,
            tol,
        )? {
            for (&v, (end, rim)) in verts.iter().zip(ends) {
                sharp_vertices.insert(quantize_pt(v), (fid, rim));
                inner_pos.insert(quantize_pt(v), end);
            }
        }
    }

    // ─── Phase 3: Outer faces — the non-open faces, kept as-is ─────────────
    //
    // "As-is" means copied, not re-described. Rebuilding them from a list of
    // outer-wire positions lost three things at once: every inner wire, so a
    // bore's mouth filled in and its wall was left referenced by nothing; the
    // face's orientation, hardcoded un-reversed, so a bore's wall came back
    // facing into the metal; and the exact curves of its edges, so that wall
    // was faceted into a polygon on the way.
    for &(fid, _) in &face_verts {
        if open_set.contains(&fid.index()) {
            continue;
        }
        result_specs.push(FaceSpec::Existing {
            face: fid,
            outer: None,
        });
        spec_sources.push((fid.index(), false));
    }

    // ─── Phase 4: Inner faces (offset of non-open faces) ──────────────────
    //
    // All inner vertex positions come from the miter vector computation in
    // Phase 2. This ensures watertight geometry at ALL junctions, including
    // where planar faces meet cylindrical faces at tangent points.

    // Read last, once every other check has passed: see `finish_shell`.
    let mut turned = None;
    for &(fid, _) in &face_verts {
        let moved = |p| inner_pos.get(&quantize_pt(p)).copied().unwrap_or(p);
        if !open_set.contains(&fid.index()) && turns_an_edge(topo, fid, tol.linear, moved)? {
            turned = Some(fid);
            // The fold remover may take a face it was given out again.
            if !planar_fold_sources.contains(&fid.index()) {
                break;
            }
        }
    }

    for (&(fid, ref outer_verts), holes) in face_verts.iter().zip(&face_holes) {
        if open_set.contains(&fid.index()) {
            continue;
        }
        let face = topo.face(fid)?;
        // A reversed face's outward normal is the negative of its surface's,
        // so it is displaced the other way: a bore widens where a boss
        // narrows, and the inner face ends up on the far side of the surface
        // from where an un-reversed face's would.
        let concave = face.is_reversed();

        let displaced = |p: Point3| inner_pos.get(&quantize_pt(p)).copied().unwrap_or(p);
        // Reversed winding gives the inner face an inward-pointing normal.
        // This is the mechanism ONLY for `FaceSpec::Planar`, whose assembly
        // is always un-reversed with an explicit flipped normal. The curved
        // specs (`CylindricalFace`/`Surface`) flip via their `reversed` face
        // flag instead, so they must keep the ORIGINAL winding: reversing
        // both the winding and the flag double-flips the effective traversal
        // (`is_forward != is_reversed`), leaving every rim edge traversed in
        // the SAME sense as the caps that share it — 64 same-sense pairs on
        // a shelled cylinder's cavity lateral, the orientation-emission
        // campaign's shell_op entry.
        let inner_verts: Vec<Point3> = outer_verts.iter().map(|v| displaced(*v)).rev().collect();
        let inner_verts_fwd: Vec<Point3> = outer_verts.iter().map(|v| displaced(*v)).collect();
        // The holes travel with the face, through the same miter vectors, so
        // a bore's mouth in the inner cap meets the rim of the offset bore
        // wall rather than floating a wall thickness away from it.
        let inner_holes: Vec<Vec<Point3>> = holes
            .iter()
            .map(|rim| rim.iter().map(|v| displaced(*v)).collect())
            .collect();
        match face.surface() {
            FaceSurface::Plane { normal, .. } => {
                // A disappearing arc may close, but a straight wall edge
                // meeting it must keep its direction. A cavity inverted in
                // both transverse directions still has the expected winding.
                if !sharp_vertices.is_empty() {
                    let rim_at = |p| sharp_vertices.get(&quantize_pt(p));
                    // A cap can be partitioned by a chord with both ends on
                    // one certified rim. Only its outer fragment survives
                    // when that entire rim collapses to a point.
                    if let Some(rim) = outer_verts.first().and_then(|&p| rim_at(p))
                        && outer_verts.iter().all(|&p| rim_at(p) == Some(rim))
                    {
                        if !holes.is_empty() {
                            return Err(unsupported("a vanishing cap fragment contains a hole"));
                        }
                        continue;
                    }
                    for oe in topo.wire(face.outer_wire())?.edges() {
                        let edge = topo.edge(oe.edge())?;
                        if !matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line) {
                            continue;
                        }
                        let a = topo.vertex(edge.start())?.point();
                        let b = topo.vertex(edge.end())?.point();
                        let (ra, rb) = (rim_at(a), rim_at(b));
                        if ra != rb && (displaced(b) - displaced(a)).dot(b - a) <= 0.0 {
                            return Err(unsupported(
                                "a wall edge at a collapsed fillet vanished or reversed",
                            ));
                        }
                    }
                }
                // The planar flip is the reversed winding about the negated
                // normal — needed exactly when the passed normal IS the
                // negated one (a convex source). A concave source's effective
                // normal is already the surface normal's negative, so its
                // inner face keeps the surface normal and the SOURCE winding;
                // reversing it too re-creates the double flip on cavity
                // planes (a hollowed pocket's floor and walls).
                // The flip applies to the WHOLE face: a convex cap's hole
                // rims (a bore's mouth, a pocket's outline) mirror with the
                // outer boundary, or they stay same-sense against the cavity
                // wall that shares them.
                let (inner_normal, planar_verts, planar_holes) = if concave {
                    (*normal, inner_verts_fwd, inner_holes)
                } else {
                    (
                        -*normal,
                        inner_verts,
                        inner_holes
                            .iter()
                            .map(|rim| rim.iter().rev().copied().collect())
                            .collect(),
                    )
                };
                let inner_d = dot_normal_point(inner_normal, planar_verts[0]);
                result_specs.push(FaceSpec::Planar {
                    vertices: planar_verts,
                    normal: inner_normal,
                    d: inner_d,
                    inner_wires: planar_holes,
                });
                spec_sources.push((fid.index(), true));
            }
            FaceSurface::Cylinder(cyl) => {
                let new_radius = if concave {
                    cyl.radius() + thickness
                } else {
                    cyl.radius() - thickness
                };
                if new_radius <= tol.linear {
                    // A prismatic fillet now has just two distinct ends and
                    // leaves no face. Keep the existing strip construction
                    // for other junctions whose vertices remain distinct.
                    let wire = topo.wire(face.outer_wire())?;
                    let mut strip: Vec<Point3> = Vec::new();
                    for oe in wire.edges() {
                        let edge = topo.edge(oe.edge())?;
                        let vertex = topo.vertex(oe.oriented_start(edge))?.point();
                        let point = inner_pos
                            .get(&quantize_pt(vertex))
                            .copied()
                            .unwrap_or(vertex);
                        if strip
                            .last()
                            .is_none_or(|previous| (*previous - point).length() > tol.linear)
                        {
                            strip.push(point);
                        }
                    }
                    if strip.len() > 2 && (strip[0] - strip[strip.len() - 1]).length() <= tol.linear
                    {
                        strip.pop();
                    }
                    if strip.len() >= 3
                        && let Some((normal_a, normal_b)) =
                            extreme_face_normals(&face_surface_normals(face, outer_verts))
                        && let Ok(outward) = (normal_a + normal_b).normalize()
                    {
                        strip.reverse();
                        let inner_normal = -outward;
                        let inner_d = dot_normal_point(inner_normal, strip[0]);
                        result_specs.push(FaceSpec::Planar {
                            vertices: strip,
                            normal: inner_normal,
                            d: inner_d,
                            inner_wires: vec![],
                        });
                        spec_sources.push((fid.index(), true));
                    }
                } else if let Ok(new_cyl) = remus_math::surfaces::CylindricalSurface::new(
                    cyl.origin(),
                    cyl.axis(),
                    new_radius,
                ) {
                    // `CylindricalFace` mints Circle edges along the constant
                    // -height boundaries, so the wall's rims are the arcs the
                    // caps meeting them also trace, and both a full circle's
                    // seam — traversed once each way — and a partial arc's
                    // angular range survive. `Surface` would drop the seam's
                    // second traversal as a duplicate edge and leave the rims
                    // as free chords.
                    let carrier = FaceSurface::Cylinder(new_cyl.clone());
                    refuse_off_carrier_inner_face(
                        &carrier,
                        &inner_verts_fwd,
                        &inner_holes,
                        fid,
                        thickness,
                        carrier_bound,
                    )?;
                    result_specs.push(FaceSpec::CylindricalFace {
                        vertices: inner_verts_fwd,
                        cylinder: new_cyl,
                        reversed: !concave,
                        inner_wires: inner_holes,
                    });
                    spec_sources.push((fid.index(), true));
                }
            }
            FaceSurface::Cone(cone) => {
                // Exact analytic cone offset: same half-angle, apex shifted
                // along the axis. This is the `offset_face` cone arm inlined
                // so the shell's exact path never depends on the sampled
                // single-face entry point.
                let sin_ha = cone.half_angle().sin();
                if sin_ha.abs() < tol.linear {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: "cone half-angle is degenerate (sin ≈ 0)".into(),
                    });
                }
                let along_surface = if concave { thickness } else { -thickness };
                let new_apex = cone.apex() + cone.axis() * (along_surface / sin_ha);
                let new_cone = remus_math::surfaces::ConicalSurface::new(
                    new_apex,
                    cone.axis(),
                    cone.half_angle(),
                )
                .map_err(crate::OperationsError::Math)?;
                let carrier = FaceSurface::Cone(new_cone.clone());
                refuse_off_carrier_inner_face(
                    &carrier,
                    &inner_verts_fwd,
                    &inner_holes,
                    fid,
                    thickness,
                    carrier_bound,
                )?;
                result_specs.push(FaceSpec::Surface {
                    vertices: inner_verts_fwd,
                    surface: FaceSurface::Cone(new_cone),
                    reversed: !concave,
                    inner_wires: inner_holes,
                });
                spec_sources.push((fid.index(), true));
            }
            FaceSurface::Torus(torus) => {
                // Exact analytic torus offset: major radius unchanged, minor
                // radius adjusted. Same inlining rationale as the cone arm.
                let along_surface = if concave { thickness } else { -thickness };
                let new_minor = torus.minor_radius() + along_surface;
                if new_minor <= 0.0 {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: format!(
                            "shell thickness ({thickness}) collapses torus minor radius ({}), \
                             resulting inner torus would have non-positive minor radius ({new_minor})",
                            torus.minor_radius(),
                        ),
                    });
                }
                let new_torus = remus_math::surfaces::ToroidalSurface::new(
                    torus.center(),
                    torus.major_radius(),
                    new_minor,
                )
                .map_err(crate::OperationsError::Math)?;
                let carrier = FaceSurface::Torus(new_torus.clone());
                refuse_off_carrier_inner_face(
                    &carrier,
                    &inner_verts_fwd,
                    &inner_holes,
                    fid,
                    thickness,
                    carrier_bound,
                )?;
                result_specs.push(FaceSpec::Surface {
                    vertices: inner_verts_fwd,
                    surface: FaceSurface::Torus(new_torus),
                    reversed: !concave,
                    inner_wires: inner_holes,
                });
                spec_sources.push((fid.index(), true));
            }
            FaceSurface::Nurbs(_) => {
                // No exact offset exists in the kernel's surface vocabulary,
                // so there is no exact arm to route to. Under the exact-only
                // policy this is a typed refusal naming the face; with an
                // explicit approximation spacing the sampled single-face path
                // builds the inner skin and the outcome discloses it (the
                // B21 rule: never a bare handle or a log line).
                let Some(spacing) = approximation else {
                    return Err(unsupported(format!(
                        "face {} is a NURBS face with no exact offset; shell is exact-only — \
                         use shell_outcome_with_evolution with an approximation spacing to \
                         accept a sampled inner skin",
                        fid.index()
                    )));
                };
                sampled.push(fid.index());
                // `offset_face` moves along the SURFACE normal, which is the
                // face's outward normal only when the face is not reversed.
                let along_surface = if concave { thickness } else { -thickness };
                let samples = samples_for_spacing(spacing, thickness);
                let inner_fid = crate::offset_face::offset_face_with_quality(
                    topo,
                    fid,
                    along_surface,
                    Some(samples),
                )?
                .face;
                let inner_face = topo.face(inner_fid)?;
                result_specs.push(FaceSpec::Surface {
                    vertices: inner_verts_fwd,
                    surface: inner_face.surface().clone(),
                    reversed: !concave,
                    inner_wires: inner_holes,
                });
                spec_sources.push((fid.index(), true));
            }
            FaceSurface::Sphere(sphere) => {
                let new_r = if concave {
                    sphere.radius() + thickness
                } else {
                    sphere.radius() - thickness
                };
                if new_r <= 0.0 {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: format!(
                            "shell thickness ({thickness}) exceeds sphere radius ({}), \
                             resulting inner sphere would have non-positive radius ({new_r})",
                            sphere.radius(),
                        ),
                    });
                }
                // Carry the outer sphere's frame: a default-aligned inner
                // sphere under a rotated outer one puts the cavity's
                // hemispheres and equator in different frames and the
                // hollow meshes open (B41 class; Fuzz Smoke 2026-09-22).
                let new_sph = remus_math::surfaces::SphericalSurface::with_frame(
                    sphere.center(),
                    new_r,
                    sphere.z_axis(),
                    sphere.x_axis(),
                )
                .map_err(crate::OperationsError::Math)?;
                let carrier = FaceSurface::Sphere(new_sph.clone());
                refuse_off_carrier_inner_face(
                    &carrier,
                    &inner_verts_fwd,
                    &inner_holes,
                    fid,
                    thickness,
                    carrier_bound,
                )?;
                result_specs.push(FaceSpec::Surface {
                    vertices: inner_verts_fwd,
                    surface: FaceSurface::Sphere(new_sph),
                    reversed: !concave,
                    inner_wires: inner_holes,
                });
                spec_sources.push((fid.index(), true));
            }
        }
    }

    // ─── Phase 5: Assemble outer + inner faces, then close rim ─────────────
    //
    // Instead of creating disconnected rim quads (which don't share edges
    // with the outer/inner faces), we first assemble the outer + inner faces
    // into a solid with open boundaries, then find the boundary edges and
    // create a single annular rim face per open face. This guarantees edge
    // sharing and produces a manifold shell.

    if result_specs.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "shell operation produced no faces".into(),
        });
    }

    debug_assert_eq!(result_specs.len(), spec_sources.len());
    let assembly = assemble_solid_mixed_with_history(topo, &result_specs, tol)?;
    let solid = assembly.solid;
    let mut evolution = crate::evolution::EvolutionMap::exact();
    for (i, out) in assembly.faces_by_spec.iter().enumerate() {
        if let (Some(out), Some(&(src, generated))) = (out, spec_sources.get(i)) {
            if generated {
                evolution.add_generated(src, out.index());
            } else {
                evolution.add_modified(src, out.index());
            }
        }
    }
    for component in components {
        if component.len() == 2 && !component.iter().any(|id| open_set.contains(&id.index())) {
            restore_cavity_equator(topo, &component, &evolution, tol.linear)?;
        }
    }
    for opened in open_faces {
        evolution.add_deleted(opened.index());
    }

    let edge_face_map = remus_topology::explorer::edge_to_face_map(topo, solid)?;
    let mut boundary_edge_ids: Vec<remus_topology::edge::EdgeId> = Vec::new();
    for (&edge_idx, faces) in &edge_face_map {
        if faces.len() == 1
            && let Some(eid) = topo.edge_id_from_index(edge_idx)
        {
            boundary_edge_ids.push(eid);
        }
    }
    // `edge_face_map` is a HashMap, so this collection order is seed-dependent.
    // It decides where `sort_edges_into_loops` starts each chain, and a
    // different starting edge splits the rim into a different NUMBER of loops
    // — the cup's rim came back with two or three inner wires depending on the
    // process, which moved its measured volume by hundreds of units. Sort so
    // the rim is decomposed the same way every run.
    boundary_edge_ids.compact_sort_unstable_by_key(|e| e.index());

    if boundary_edge_ids.is_empty() {
        // No open boundary — shell is already closed (no open faces, or all faces present).
        let quality = quality_of(&sampled, approximation);
        return finish_shell(
            topo,
            solid,
            evolution,
            tol.linear,
            &planar_fold_sources,
            turned,
        )
        .map(|(solid, evolution)| (solid, evolution, quality));
    }

    // Determine the oriented direction of each boundary edge relative to its
    // single face. The rim face must traverse the edge in the OPPOSITE
    // EFFECTIVE sense (`is_forward != is_reversed`) so the edge is shared
    // consistently: the rim faces below are built un-reversed, so their
    // stored flag IS their effective sense, while the neighbor's raw
    // `is_forward` must be corrected by its face's reversal flag — the
    // cavity lateral is a reversed face, and mirroring its raw flag left
    // every top-rim arc traversed in the same sense from both sides.
    let mut boundary_oriented: Vec<OrientedEdge> = Vec::new();
    for &eid in &boundary_edge_ids {
        let face_id = edge_face_map[&eid.index()][0];
        let face = topo.face(face_id)?;
        let rev = face.is_reversed();
        let wire = topo.wire(face.outer_wire())?;
        let mut found = false;
        for oe in wire.edges() {
            if oe.edge() == eid {
                boundary_oriented.push(OrientedEdge::new(eid, oe.is_forward() == rev));
                found = true;
                break;
            }
        }
        if !found {
            for &iw_id in face.inner_wires() {
                let iw = topo.wire(iw_id)?;
                for oe in iw.edges() {
                    if oe.edge() == eid {
                        boundary_oriented.push(OrientedEdge::new(eid, oe.is_forward() == rev));
                        found = true;
                        break;
                    }
                }
                if found {
                    break;
                }
            }
            if !found {
                // Fallback: use forward orientation.
                boundary_oriented.push(OrientedEdge::new(eid, true));
            }
        }
    }

    let loops = sort_edges_into_loops(topo, &boundary_oriented)?;
    if loops.is_empty() {
        return Err(unsupported(
            "the shell has free edges that do not close into any loop, so its opening \
             cannot be rimmed",
        ));
    }

    // Materialise each rim loop as a wire and sample the polygon it traces —
    // a rim can be a single closed circle edge, which is one vertex until it
    // is sampled and no polygon to nest at all.
    let mut rim_wires = Vec::with_capacity(loops.len());
    let mut rim_polys: Vec<Vec<Point3>> = Vec::with_capacity(loops.len());
    for lp in &loops {
        let wire = remus_topology::wire::Wire::new(lp.clone(), true)
            .map_err(crate::OperationsError::Topology)?;
        let wid = topo.add_wire(wire);
        let poly = crate::boolean::wire_polygon(topo, wid)?;
        if poly.is_empty() {
            return Err(unsupported(
                "a free loop of the shelled body traces no points, so its rim has no \
                 shape to close",
            ));
        }
        rim_polys.push(poly);
        rim_wires.push(wid);
    }

    // Every rim lies in the plane of a face that was opened: the outer wall's
    // rim is that face's own boundary, and the inner wall's rim is where the
    // miter offset ran out — offset zero in the opened face's direction, so
    // it stays on that plane. Group the rims by the plane they belong to,
    // because two openings — or one opening that a bore passes through —
    // must be closed with several rim faces, not one face swallowing every
    // other loop as a hole.
    let mut rim_planes: Vec<(Vec3, f64)> = Vec::new();
    for &(fid, _) in &face_verts {
        if !open_set.contains(&fid.index()) {
            continue;
        }
        let f = topo.face(fid)?;
        let FaceSurface::Plane { normal, d } = f.surface() else {
            return Err(unsupported(format!(
                "face {} was opened but is not planar, so the wall it exposes has no \
                 plane to be rimmed in",
                fid.index()
            )));
        };
        // Outward, away from the material the opening exposes.
        let plane = if f.is_reversed() {
            (-*normal, -*d)
        } else {
            (*normal, *d)
        };
        // Two faces opened in the SAME plane expose one rim between them, not
        // one each; a second entry for that plane would collect no loops and
        // read as an opening that exposed nothing.
        if !rim_planes.iter().any(|&(n, d)| {
            (n - plane.0).length() <= tol.linear && (d - plane.1).abs() <= tol.linear
        }) {
            rim_planes.push(plane);
        }
    }

    // Rim vertices reach their plane through the quantised miter grid, so
    // allow the grid's own step rather than exact incidence.
    let on_plane_tol = tol.linear * 16.0;
    let mut groups: Vec<Vec<usize>> = vec![Vec::new(); rim_planes.len()];
    for (i, poly) in rim_polys.iter().enumerate() {
        let plane = rim_planes.iter().position(|&(n, d)| {
            poly.iter()
                .all(|p| (dot_normal_point(n, *p) - d).abs() <= on_plane_tol)
        });
        let Some(plane) = plane else {
            return Err(unsupported(
                "a free loop of the shelled body lies in none of the opened faces' \
                 planes, so there is no face that closes it",
            ));
        };
        groups[plane].push(i);
    }

    let mut rim_face_ids = Vec::new();
    for (plane_idx, members) in groups.iter().enumerate() {
        let (normal, d) = rim_planes[plane_idx];
        if members.is_empty() {
            return Err(unsupported(
                "an opened face left no free boundary, so the wall behind it was never \
                 exposed",
            ));
        }
        let (u, v) = plane_basis(normal);

        let containment_work = rim_containment_work(members, &rim_polys);
        if containment_work.is_none_or(|work| work > MAX_RIM_CONTAINMENT_WORK) {
            return Err(unsupported(format!(
                "rim containment exceeds the work limit of {MAX_RIM_CONTAINMENT_WORK} vertex tests"
            )));
        }

        // How many of the group's other loops enclose each loop. A loop at
        // even depth bounds material — the rim of the wall, or the rim of a
        // bore's own wall inside it — and the loops directly inside it are
        // its holes.
        let depth = |i: usize| -> usize {
            members
                .iter()
                .filter(|&&j| j != i && point_in_loop(&rim_polys[j], rim_polys[i][0], u, v))
                .count()
        };
        let depths: Vec<usize> = members.iter().map(|&i| depth(i)).collect();

        for (slot, &i) in members.iter().enumerate() {
            if !depths[slot].is_multiple_of(2) {
                continue;
            }
            let holes: Vec<_> = members
                .iter()
                .enumerate()
                .filter(|&(other, &j)| {
                    depths[other] == depths[slot] + 1
                        && point_in_loop(&rim_polys[i], rim_polys[j][0], u, v)
                })
                .map(|(_, &j)| rim_wires[j])
                .collect();
            let rim_face = remus_topology::face::Face::new(
                rim_wires[i],
                holes,
                FaceSurface::Plane { normal, d },
            );
            rim_face_ids.push(topo.add_face(rim_face));
        }
    }

    // Rim annuli are synthesised from the open boundary loops rather than
    // derived from any one face; report them unresolved with the opened
    // faces as candidates.
    for rim in &rim_face_ids {
        evolution.add_unresolved(rim.index(), open_faces.iter().map(|f| f.index()).collect());
    }
    let solid_data = topo.solid(solid)?;
    let shell_id = solid_data.outer_shell();
    let shell = topo.shell(shell_id)?;
    let mut new_faces: Vec<FaceId> = shell.faces().to_vec();
    new_faces.extend(rim_face_ids);
    let new_shell =
        remus_topology::shell::Shell::new(new_faces).map_err(crate::OperationsError::Topology)?;
    *topo.shell_mut(shell_id)? = new_shell;

    let quality = quality_of(&sampled, approximation);
    finish_shell(
        topo,
        solid,
        evolution,
        tol.linear,
        &planar_fold_sources,
        turned,
    )
    .map(|(solid, evolution)| (solid, evolution, quality))
}

/// A convex opening needs space between each pair of opposite planes.
/// Moving both pairs of side walls past one another can leave the rim
/// nested and its winding unchanged, even though the hollow vanished.
fn check_open_wall_clearance(
    topo: &Topology,
    faces: &[(FaceId, Vec<Point3>)],
    opened: &HashSet<usize>,
    thickness: f64,
    diagonal: f64,
    tol: Tolerance,
) -> Result<(), crate::OperationsError> {
    // Bound this optional convexity test as for rim nesting. Inputs outside
    // the proof continue through the existing fold checks.
    let vertices = faces.iter().map(|(_, v)| v.len()).sum::<usize>();
    if faces.len().saturating_mul(vertices) > MAX_RIM_CONTAINMENT_WORK {
        return Ok(());
    }
    let mut planes = Vec::with_capacity(faces.len());
    for (id, points) in faces {
        let face = topo.face(*id)?;
        let (FaceSurface::Plane { normal, .. }, Some(&p)) = (face.surface(), points.first()) else {
            return Ok(());
        };
        for oe in topo.wire(face.outer_wire())?.edges() {
            if !matches!(
                topo.edge(oe.edge())?.curve(),
                remus_topology::edge::EdgeCurve::Line
            ) {
                return Ok(());
            }
        }
        let n = if face.is_reversed() {
            -*normal
        } else {
            *normal
        };
        if faces
            .iter()
            .flat_map(|(_, v)| v)
            .any(|&q| n.dot(q - p) > tol.linear)
        {
            return Ok(());
        }
        let inset = if opened.contains(&id.index()) {
            0.
        } else {
            thickness
        };
        planes.push((n, p, inset * n.length()));
    }
    for (index, &(n, p, a)) in planes.iter().enumerate() {
        for &(m, q, b) in &planes[..index] {
            // At any cavity point x the combined available depth is
            // n·(p-x) + m·(q-x) = n·(p-q) + (n+m)·(q-x).
            // Bound the second term over the entire solid, so a slightly
            // tilted wall can never be mistaken for an exactly parallel one.
            let upper = n.dot(p - q) + (n + m).length() * diagonal;
            if a + b > 0. && upper <= a + b {
                return Err(crate::OperationsError::InvalidInput {
                    reason: "shell thickness leaves no room between opposing walls".into(),
                });
            }
        }
    }
    Ok(())
}

/// A disk normal to the cone axis and the corresponding cavity rim.
struct FrustumEnd {
    cap: FaceId,
    rim: OrientedEdge,
    radial: Vec3,
    center: Point3,
    radius: f64,
    opened: bool,
}

/// The generator angle is measured from the radial plane. At axial
/// distance z from the apex the signed normal coordinate is
/// r sin(a) - z cos(a). Intersect its level -thickness with the moved
/// cap (or the original cap for an opening).
fn frustum_end(
    topo: &Topology,
    cone: &remus_math::surfaces::ConicalSurface,
    cap: FaceId,
    high: bool,
    thickness: f64,
    opened: bool,
) -> Result<FrustumEnd, crate::OperationsError> {
    use std::f64::consts::TAU;
    let refuse = || unsupported("expected a coaxial full disk on the positive cone nappe");
    let face = topo.face(cap)?;
    let FaceSurface::Plane { normal, d } = *face.surface() else {
        return Err(refuse());
    };
    let [rim] = topo.wire(face.outer_wire())?.edges() else {
        return Err(refuse());
    };
    let edge = topo.edge(rim.edge())?;
    let remus_topology::edge::EdgeCurve::Circle(circle) = edge.curve() else {
        return Err(refuse());
    };
    let (a, b) = crate::authoritative_edge_domain(edge, "frustum rim")?;
    let point = topo.vertex(edge.start())?.point();
    let axis = cone.axis();
    let outward = if high { axis } else { -axis };
    let delta = circle.center() - cone.apex();
    let z = delta.dot(axis);
    let (sin, cos) = cone.half_angle().sin_cos();
    let tol = Tolerance::new();
    // Only accept roundoff, and refuse placements where even that would
    // consume the linear tolerance. Include tilt over the whole disk.
    let eps = 128.0 * f64::EPSILON;
    let scale =
        (circle.center() - Point3::new(0.0, 0.0, 0.0)).length() + delta.length() + circle.radius();
    let bound = eps * scale;
    if !(edge.is_closed()
        && ((b - a).abs() - TAU).abs() <= eps * TAU
        && (circle.evaluate(a) - point).length() <= bound
        && (circle.evaluate(b) - point).length() <= bound
        && (normal - outward).length() <= eps
        && circle.normal().cross(axis).length() <= eps
        && rim.is_forward() == ((b - a) * normal.dot(circle.normal()) > 0.0)
        && (dot_normal_point(normal, circle.center()) - d).abs() <= bound
        && z > 0.0
        && (delta - axis * z).length() <= bound
        && (circle.radius() * sin - z * cos).abs() <= bound
        && bound < tol.linear
        && circle.radius() > tol.linear)
    {
        return Err(refuse());
    }
    let dz = if opened {
        0.0
    } else if high {
        -thickness
    } else {
        thickness
    };
    let center = circle.center() + axis * dz;
    let radius = circle.radius() + (dz * cos - thickness) / sin;
    if !radius.is_finite() || radius <= tol.linear + bound {
        return Err(unsupported("the frustum cavity reaches the cone axis"));
    }
    Ok(FrustumEnd {
        cap,
        rim: *rim,
        radial: (point - circle.center()).normalize()?,
        center,
        radius,
        opened,
    })
}

/// Each cap must share its circle with the wall in the opposite
/// direction. The remaining two uses must retrace one generator.
fn validate_frustum_seam(
    topo: &Topology,
    wall: FaceId,
    low: &FrustumEnd,
    high: &FrustumEnd,
) -> Result<(), crate::OperationsError> {
    use remus_topology::edge::EdgeCurve;
    let refuse = || unsupported("expected two rims joined by one shared generator seam");
    let edges = topo.wire(topo.face(wall)?.outer_wire())?.edges();
    let i = edges
        .iter()
        .position(|e| e.edge() == low.rim.edge())
        .ok_or_else(refuse)?;
    if edges.len() != 4 {
        return Err(refuse());
    }
    let [first, up, second, down] = std::array::from_fn(|k| edges[(i + k) % 4]);
    let seam = topo.edge(up.edge())?;
    if first.is_forward() == low.rim.is_forward()
        || second.edge() != high.rim.edge()
        || second.is_forward() == high.rim.is_forward()
        || up.edge() != down.edge()
        || up.is_forward() == down.is_forward()
        || !matches!(seam.curve(), EdgeCurve::Line)
        || seam.is_closed()
        || up.oriented_start(seam) != topo.edge(first.edge())?.start()
        || up.oriented_end(seam) != topo.edge(second.edge())?.start()
        || (low.radial - high.radial).length() > Tolerance::new().angular
    {
        return Err(refuse());
    }
    crate::authoritative_edge_domain(seam, "frustum generator")?;
    Ok(())
}

fn shell_frustum(
    topo: &mut Topology,
    solid: SolidId,
    wall: FaceId,
    mut caps: [FaceId; 2],
    thickness: f64,
    open: &HashSet<usize>,
) -> Result<(SolidId, crate::evolution::EvolutionMap), crate::OperationsError> {
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::wire::Wire;
    let refuse = || unsupported("expected a complete frustum with a shared generator seam");
    if open.contains(&wall.index()) {
        return Err(unsupported("only planar faces can be opened"));
    }
    for id in [wall, caps[0], caps[1]] {
        let face = topo.face(id)?;
        if face.is_reversed()
            || !face.inner_wires().is_empty()
            || !topo.wire(face.outer_wire())?.is_closed()
            || remus_topology::validation::validate_face_loops(topo, id).is_err()
        {
            return Err(refuse());
        }
    }
    let FaceSurface::Cone(cone) = topo.face(wall)?.surface() else {
        return Err(refuse());
    };
    let axis = cone.axis();
    if topo
        .face(caps[0])?
        .effective_plane_normal()
        .is_some_and(|n| n.dot(axis) > 0.0)
    {
        caps.swap(0, 1);
    }
    let end =
        |id: FaceId, high| frustum_end(topo, cone, id, high, thickness, open.contains(&id.index()));
    let (low, high) = (end(caps[0], false)?, end(caps[1], true)?);
    validate_frustum_seam(topo, wall, &low, &high)?;

    let tol = Tolerance::new();
    // Radius varies linearly. Two positive radii and strictly ordered
    // planes therefore certify the entire cavity, including both rims.
    let inner_apex = cone.apex() + axis * (thickness / cone.half_angle().cos());
    let inner = remus_math::surfaces::ConicalSurface::new(inner_apex, axis, cone.half_angle())?;
    if (high.center - low.center).dot(axis) <= tol.linear {
        return Err(unsupported("the frustum cavity caps meet or cross"));
    }
    let copy = crate::copy::copy_solid_with_entity_map(topo, solid)?;
    let shell = topo.solid(copy.solid)?.outer_shell();
    let mut faces = topo.shell(shell)?.faces().to_vec();
    let mut evolution = crate::evolution::EvolutionMap::exact();
    evolution.add_modified(wall.index(), copy.face_map[&wall.index()].index());
    let mut add_end = |end: &FrustumEnd, forward: bool| -> Result<_, crate::OperationsError> {
        let edge = remus_topology::builder::make_circle_edge_with_ref(
            topo, end.center, axis, end.radius, low.radial, tol.linear,
        )?;
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true)?);
        let source = end.cap.index();
        let outer = copy.face_map[&source];
        if end.opened {
            let boundary = topo.face(outer)?.outer_wire();
            topo.set_face_boundary_wires(outer, boundary, vec![wire])?;
            evolution.add_deleted(source);
            evolution.add_unresolved(outer.index(), vec![source]);
        } else {
            let normal = if forward { axis } else { -axis };
            let plane = FaceSurface::Plane {
                normal,
                d: dot_normal_point(normal, end.center),
            };
            let cap = topo.add_face(Face::new(wire, vec![], plane));
            faces.push(cap);
            evolution.add_modified(source, outer.index());
            evolution.add_generated(source, cap.index());
        }
        Ok(edge)
    };
    let bottom = add_end(&low, true)?;
    let top = add_end(&high, false)?;
    let seam = topo.add_edge(Edge::new(
        topo.edge(bottom)?.start(),
        topo.edge(top)?.start(),
        EdgeCurve::Line,
    ));
    let wire = topo.add_wire(Wire::new(
        vec![
            OrientedEdge::new(bottom, true),
            OrientedEdge::new(seam, true),
            OrientedEdge::new(top, false),
            OrientedEdge::new(seam, false),
        ],
        true,
    )?);
    let inside = topo.add_face(Face::new_reversed(wire, vec![], FaceSurface::Cone(inner)));
    evolution.add_generated(wall.index(), inside.index());
    faces.push(inside);
    *topo.shell_mut(shell)? = remus_topology::shell::Shell::new(faces)?;
    Ok((copy.solid, evolution))
}

/// Largest distance from `points` to `carrier`, via projection + evaluation.
///
/// Unprojectable points contribute nothing: they do not trigger this gate,
/// and the ordinary closed/manifold/validation gates still apply to whatever
/// the assembler makes of them.
fn max_carrier_deviation(carrier: &FaceSurface, points: impl IntoIterator<Item = Point3>) -> f64 {
    let mut worst: f64 = 0.0;
    for p in points {
        let (u, v) = carrier.project_point(p).unwrap_or((0.0, 0.0));
        if let Some(q) = carrier.evaluate(u, v) {
            worst = worst.max((p - q).length());
        }
    }
    worst
}

/// Exact inner point for a coaxial sphere–cylinder bore rim.
///
/// Returns `Some` only for the narrow supported configuration: the vertex's
/// contributors deduplicate to exactly one sphere face and one cylinder face,
/// both closed, with the sphere centre on the cylinder axis within `tol`. The
/// offset intersection is then two circles (`exact_sphere_cylinder`, coaxial
/// arm): sphere centre ± axis·√(R²−r²) with radius r, where R/r are the offset
/// radii (concave +t, convex −t). The inner point preserves the outer azimuth
/// on the circle matching the outer side, landing exactly on both carriers
/// while sharing topology through the common `inner_pos` pool.
///
/// All other junctions (oblique plane–sphere / plane–cylinder fuse seams,
/// non-coaxial or curved–curved pairs, open faces, collapsed radii) return
/// `None` and keep the miter: they meet the tolerance gate below, which
/// refuses them outside the bounded exact domain with the missing primitive
/// named.
fn exact_coaxial_bore_inner_point(
    contributors: Option<&Vec<(FaceSurface, bool, bool, FaceId)>>,
    outer: Point3,
    thickness: f64,
    tol: f64,
) -> Option<Point3> {
    let list = contributors?;
    // Deduplicate by source face: a rim shared by two faces contributes once
    // per face (holes double-count within a face, not across faces).
    let mut seen: HashSet<usize> = HashSet::new();
    let mut spheres: Vec<(&remus_math::surfaces::SphericalSurface, bool)> = Vec::new();
    let mut cylinders: Vec<(&remus_math::surfaces::CylindricalSurface, bool)> = Vec::new();
    for (surface, concave, is_open, fid) in list {
        if *is_open || !seen.insert(fid.index()) {
            continue;
        }
        match surface {
            FaceSurface::Sphere(s) => spheres.push((s, *concave)),
            FaceSurface::Cylinder(c) => cylinders.push((c, *concave)),
            FaceSurface::Plane { .. }
            | FaceSurface::Cone(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => return None,
        }
    }
    if spheres.len() != 1 || cylinders.len() != 1 {
        return None;
    }
    let (sphere, concave_sphere) = spheres[0];
    let (cyl, concave_cyl) = cylinders[0];
    let r_sphere_out = sphere.radius();
    let r_cyl_out = cyl.radius();
    let r_sphere_in = if concave_sphere {
        r_sphere_out + thickness
    } else {
        r_sphere_out - thickness
    };
    let r_cyl_in = if concave_cyl {
        r_cyl_out + thickness
    } else {
        r_cyl_out - thickness
    };
    if r_sphere_in <= 0.0 || r_cyl_in <= 0.0 || r_cyl_in > r_sphere_in {
        return None;
    }
    let center = sphere.center();
    let axis = cyl.axis();
    // Coaxiality: sphere centre on the cylinder axis within tolerance.
    let delta = center - cyl.origin();
    let delta_v = Vec3::new(delta.x(), delta.y(), delta.z());
    let along = delta_v.dot(axis);
    let perp = delta_v - axis * along;
    if perp.length() > tol {
        return None;
    }
    let z_sq = r_sphere_in * r_sphere_in - r_cyl_in * r_cyl_in;
    if z_sq < 0.0 {
        return None;
    }
    let z = z_sq.sqrt();
    // Outer side selects the matching inner circle (top stays top).
    let outer_rel = outer - center;
    let outer_rel_v = Vec3::new(outer_rel.x(), outer_rel.y(), outer_rel.z());
    let outer_side = outer_rel_v.dot(axis);
    let z_offset = if outer_side >= 0.0 { z } else { -z };
    // Degenerate single-circle (tangent-internal) case: z≈0.
    let circle_center = if z < tol {
        center
    } else {
        center + axis * z_offset
    };
    // Radial direction from the outer azimuth, perpendicular to the axis.
    let radial = outer_rel_v - axis * outer_side;
    let radial_len = radial.length();
    if radial_len <= tol {
        return None;
    }
    let dir = radial * (1.0 / radial_len);
    Some(circle_center + dir * r_cyl_in)
}

/// Refuse an inner analytic-curved face whose linear-miter boundary has left
/// its offset carrier beyond the kernel tolerance contract.
///
/// The miter is the intersection of the offset tangent planes, not of the
/// offset surfaces. An analytic carrier with an off-carrier boundary is not
/// exact at any fraction of the wall — B76 thin (1.8–11.9%, 0.0009–0.048 off)
/// and the box-fuse-cylinder boss thin (8.6–29.3%, 0.004–0.047 off) both mesh
/// shut indexed+welded yet sit orders of magnitude beyond `Tolerance::linear`
/// (1e-7). The bound is the [`remus_math::context::OperationContext`] default
/// tolerance (linear 1e-7, scale-relativized below), never a fraction of the
/// wall: a closed welded mesh is not an exactness certificate (B76 open-thick
/// 11 indexed / 0 welded; B78 open-thin 3–5 indexed / 0 welded).
///
/// `bound` is the scale-aware carrier-consistency bound computed once per
/// shell from the input extent (see `shell_with_evolution_impl`); `thickness`
/// is carried for the diagnostic only.
fn refuse_off_carrier_inner_face(
    carrier: &FaceSurface,
    outer: &[Point3],
    holes: &[Vec<Point3>],
    source: FaceId,
    thickness: f64,
    bound: f64,
) -> Result<(), crate::OperationsError> {
    let worst = max_carrier_deviation(
        carrier,
        outer.iter().copied().chain(holes.iter().flatten().copied()),
    );
    if worst > bound {
        return Err(unsupported(format!(
            "face {} offsets to a {} whose linear-miter boundary misses its carrier by \
             {worst:.9} (over the {bound:.9} tolerance bound at thickness {thickness}); \
             the curved wall needs its exact offset-surface intersection with shared \
             edge topology, which this construction does not establish \
             (oblique plane–sphere: `intersect_plane_sphere`; oblique plane–cylinder: \
             `intersect_plane_cylinder`; coaxial sphere–cylinder bore rims are repaired \
             via `exact_sphere_cylinder`, other curved–curved junctions have no \
             shell-established intersection primitive)",
            source.index(),
            carrier.type_tag(),
        )));
    }
    Ok(())
}

/// The outcome quality for a finished inner skin: exact when no face took
/// the sampled path, otherwise the disclosed approximation with the spacing
/// the caller opted into and the sampled faces in face order.
fn quality_of(sampled: &[usize], approximation: Option<f64>) -> ShellQuality {
    match (sampled, approximation) {
        ([], _) => ShellQuality::Exact,
        (_, Some(deflection)) => ShellQuality::Approximate {
            deflection,
            sampled_faces: sampled.to_vec(),
        },
        // Unreachable: `sampled` is only pushed on the `Some` path above.
        // If this ever fires, the disclosure — not the geometry — is wrong,
        // so fail closed rather than report `Exact` over sampled faces.
        (_, None) => ShellQuality::Approximate {
            deflection: f64::NAN,
            sampled_faces: sampled.to_vec(),
        },
    }
}

/// Sample-grid size for the disclosed NURBS approximation at `spacing`.
///
/// The sampled single-face path takes a grid count, while the shell outcome
/// discloses a model-unit spacing (the B21-style disclosure). The count is
/// derived from the thickness so the grid resolves the offset itself:
/// `thickness / spacing` samples per direction, clamped to the path's own
/// `[4, 64]` working range. The exact count is an implementation detail —
/// the spacing is the contract.
fn samples_for_spacing(spacing: f64, thickness: f64) -> usize {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let n = (thickness / spacing).ceil() as usize;
    n.clamp(4, 64)
}

/// Remove the one exact global-fold cell before the ordinary shell gate.
///
/// The offset pass returns the original handle when every face remains
/// positively oriented. If it excises a fully collapsed inner prism, the
/// generated-face evolution entries that named that vanished component are
/// removed as well; the retained outer faces remain exact `modified` outputs.
fn finish_shell(
    topo: &mut Topology,
    solid: SolidId,
    mut evolution: crate::evolution::EvolutionMap,
    tolerance: f64,
    planar_fold_sources: &HashSet<usize>,
    turned: Option<FaceId>,
) -> Result<(SolidId, crate::evolution::EvolutionMap), crate::OperationsError> {
    if planar_fold_sources.is_empty() {
        let cavity = cavity_skin(topo, &evolution);
        let solid = gate(topo, solid, &cavity)?;
        return refuse_turned(turned).map(|()| (solid, evolution));
    }
    let removable_faces: Vec<_> = evolution
        .generated
        .iter()
        .filter(|(source, _)| planar_fold_sources.contains(*source))
        .flat_map(|(_, outputs)| outputs.iter())
        .filter_map(|output| topo.face_id_from_index(*output))
        .collect();
    let removal = remus_offset::remove_folded_uniform_l_prism_region(
        topo,
        solid,
        tolerance,
        &removable_faces,
    )
    .map_err(|error| unsupported(format!("self-intersection removal failed: {error}")))?;
    if removal.removed_faces.is_empty() {
        let cavity = cavity_skin(topo, &evolution);
        let solid = gate(topo, removal.solid, &cavity)?;
        return refuse_turned(turned).map(|()| (solid, evolution));
    }

    let removed: HashSet<_> = removal
        .removed_faces
        .iter()
        .copied()
        .map(FaceId::index)
        .collect();
    for outputs in evolution.modified.values_mut() {
        outputs.retain(|output| !removed.contains(output));
    }
    evolution.modified.retain(|_, outputs| !outputs.is_empty());
    for outputs in evolution.generated.values_mut() {
        outputs.retain(|output| !removed.contains(output));
    }
    evolution.generated.retain(|_, outputs| !outputs.is_empty());
    evolution
        .unresolved
        .retain(|output, _| !removed.contains(output));

    let cavity = cavity_skin(topo, &evolution);
    let solid = gate(topo, removal.solid, &cavity)?;
    refuse_turned(turned.filter(|face| !planar_fold_sources.contains(&face.index())))?;
    Ok((solid, evolution))
}

/// Whether a straight edge of `face` turns round as its two ends move to
/// their inner positions.
///
/// Each inner vertex is placed on its own, so the ends of a short edge (a
/// pocket's wall meeting an outer face just beside a round) can pass each
/// other. The inner face then crosses itself, which leaves every edge paired
/// and the validator content.
fn turns_an_edge(
    topo: &Topology,
    face: FaceId,
    tolerance: f64,
    displaced: impl Fn(Point3) -> Point3,
) -> Result<bool, crate::OperationsError> {
    let data = topo.face(face)?;
    for &wire in std::iter::once(&data.outer_wire()).chain(data.inner_wires()) {
        for used in topo.wire(wire)?.edges() {
            let edge = topo.edge(used.edge())?;
            if !matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line) {
                continue;
            }
            let from = topo.vertex(edge.start())?.point();
            let to = topo.vertex(edge.end())?.point();
            let moved = displaced(to) - displaced(from);
            if moved.length() > tolerance && moved.dot(to - from) < 0.0 {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

fn refuse_turned(face: Option<FaceId>) -> Result<(), crate::OperationsError> {
    face.map_or(Ok(()), |face| {
        Err(unsupported(format!(
            "an edge of face {} turns round as its faces move in by the thickness",
            face.index()
        )))
    })
}

/// The inner-skin faces of a shell result, by construction: the faces the
/// evolution records as `generated` from a source face.
fn cavity_skin(topo: &Topology, evolution: &crate::evolution::EvolutionMap) -> Vec<FaceId> {
    evolution
        .generated
        .values()
        .flatten()
        .filter_map(|output| topo.face_id_from_index(*output))
        .collect()
}

/// Conservative upper bound for both pairwise containment passes.
fn rim_containment_work(members: &[usize], rim_polys: &[Vec<Point3>]) -> Option<usize> {
    let points = members
        .iter()
        .try_fold(0_usize, |sum, &i| sum.checked_add(rim_polys[i].len()))?;
    members
        .len()
        .checked_mul(2)?
        .checked_sub(1)?
        .checked_mul(points)
}

/// An orthonormal pair spanning the plane with normal `n`.
fn plane_basis(n: Vec3) -> (Vec3, Vec3) {
    let seed = if n.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let u = n
        .cross(seed)
        .normalize()
        .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
    (u, n.cross(u))
}

/// Whether `p` is inside the closed loop `poly`, both flattened onto the
/// plane spanned by `u` and `v`. Even-odd crossing count.
fn point_in_loop(poly: &[Point3], p: Point3, u: Vec3, v: Vec3) -> bool {
    let flat = |q: Point3| {
        let w = Vec3::new(q.x(), q.y(), q.z());
        (u.dot(w), v.dot(w))
    };
    let (px, py) = flat(p);
    let mut inside = false;
    let n = poly.len();
    for i in 0..n {
        let (xi, yi) = flat(poly[i]);
        let (xj, yj) = flat(poly[(i + 1) % n]);
        if (yi > py) != (yj > py) {
            let t = (py - yi) / (yj - yi);
            if px < xi + t * (xj - xi) {
                inside = !inside;
            }
        }
    }
    inside
}

/// Refuse the result unless every edge of it is shared by exactly two face
/// uses, its wires and faces are well-formed, and it encloses positive
/// volume.
///
/// A shell used to be handed back whatever the assembler produced, and there
/// were several ways for that to come back open: a wall whose rim nothing
/// met because the cap that should have met it had its hole filled in, or a
/// rim broken into loops that were then stitched into one impossible face.
/// Both leave free edges, and free edges are what this refuses.
///
/// The edge-sharing count is taken first so a leak is named as one. The
/// result must then pass the strict validator, which checks what the relaxed
/// form skips: every edge-connected component closed and Euler-consistent,
/// shell orientation, and a planar face's inner loops inside its outer loop
/// with the winding their nesting requires. The assembler still holds both
/// skins in one shell here. Validate the generated components as cavities
/// before moving them into their own shells, so the combined signed volume
/// and each skin's orientation are both checked.
///
/// Those are the checks a cavity skin that crosses itself fails. Each inner
/// face is built from the miter positions of its own vertices and knows
/// nothing of the faces it might cross, so where a wall is thinner than twice
/// the thickness (B365: a blind pocket 0.228 from a cylinder's side shelled
/// at 0.25, or a box arm 1 wide shelled at 0.6) the offset faces pass through
/// each other. The edges still pair up, so the edge count and the relaxed
/// validator accept the result, while its mesh is open: a hole of the
/// cavity's cap crosses the cap's outer loop, or an inner wire breaks the
/// cap's nesting parity, and the cavity component is not a closed surface.
///
/// Two inner faces that share no edge can also pass through each other with
/// every face and component still valid: two pockets facing each other
/// across a web thinner than twice the thickness (B369). That crossing is
/// refused by [`cavity_crossing::refuse_crossing_cavity_faces`].
fn gate(
    topo: &mut Topology,
    solid: SolidId,
    cavity_skin: &[FaceId],
) -> Result<SolidId, crate::OperationsError> {
    let edge_uses = remus_topology::explorer::edge_to_face_map(topo, solid)?;
    let free = edge_uses.values().filter(|f| f.len() < 2).count();
    let non_manifold = edge_uses.values().filter(|f| f.len() > 2).count();
    if free > 0 || non_manifold > 0 {
        return Err(unsupported(format!(
            "the shelled body is not closed: {free} free edges and {non_manifold} \
             edges shared by more than two faces"
        )));
    }

    let report = crate::validate::validate_solid_with_cavity_faces(topo, solid, cavity_skin)?;
    if !report.is_valid() {
        let detail: Vec<&str> = report
            .issues
            .iter()
            .filter(|i| i.severity == crate::validate::Severity::Error)
            .map(|i| i.description.as_str())
            .collect();
        return Err(unsupported(format!(
            "the shelled body failed strict validation ({}); a cavity skin that crosses \
             itself, where a wall is thinner than twice the thickness, fails it this way",
            detail.join("; ")
        )));
    }
    cavity_crossing::refuse_crossing_cavity_faces(topo, cavity_skin)?;
    store_closed_cavities(topo, solid, cavity_skin)?;

    let volume = crate::measure::solid_volume(topo, solid, VOLUME_DEFLECTION)?;
    if !volume.is_finite() || volume <= 0.0 {
        return Err(unsupported(format!(
            "the shelled body encloses no volume ({volume}); the walls turned inside out"
        )));
    }

    Ok(solid)
}

// The two halves of a hollow ball still meet on one complete equator.
// Assembly shares their edges but its positional Surface specs give the
// cavity straight chords. Restore the generating circle in a single walk,
// preserving the stored partition and both faces' shared edge identities.
fn restore_cavity_equator(
    topo: &mut Topology,
    sources: &[FaceId],
    evolution: &crate::evolution::EvolutionMap,
    tolerance: f64,
) -> Result<(), crate::OperationsError> {
    use crate::boolean::full_sphere_primitive;
    use remus_topology::edge::EdgeCurve;

    let [first, second] = sources else {
        return Ok(());
    };
    if !full_sphere_primitive(topo, sources) {
        return Ok(());
    }
    for &id in [first, second] {
        let face = topo.face(id)?;
        if face.is_reversed() || !face.inner_wires().is_empty() {
            return Ok(());
        }
    }
    let original = topo.wire(topo.face(*first)?.outer_wire())?.edges();
    let EdgeCurve::Circle(reference) = topo.edge(original[0].edge())?.curve() else {
        return Ok(()); // Legacy polygonal sphere.
    };
    let unresolved = || unsupported("the offset equator cannot retain its circular partition");
    // Look up each generated half by its source, independent of the
    // positions of other lumps or removed faces in the assembly.
    let generated = |source: FaceId| {
        let [id] = evolution.generated.get(&source.index())?.as_slice() else {
            return None;
        };
        topo.face_id_from_index(*id)
    };
    let inner = generated(*first).ok_or_else(unresolved)?;
    let mate = generated(*second).ok_or_else(unresolved)?;
    let face = topo.face(inner)?;
    let FaceSurface::Sphere(sphere) = face.surface() else {
        return Err(unresolved());
    };
    let circle = remus_math::curves::Circle3D::with_axes(
        sphere.center(),
        reference.normal(),
        sphere.radius(),
        reference.u_axis(),
        reference.v_axis(),
    )?;
    let target = topo.wire(face.outer_wire())?.edges();
    if target.len() != original.len() {
        return Err(unresolved());
    }
    let mut spans = Vec::with_capacity(target.len());
    for (&source, &dest) in original.iter().zip(target) {
        let (a, b) = crate::authoritative_edge_domain(topo.edge(source.edge())?, "sphere equator")?;
        let span = if source.is_forward() == dest.is_forward() {
            (a, b)
        } else {
            (b, a)
        };
        let edge = topo.edge(dest.edge())?;
        if !matches!(edge.curve(), EdgeCurve::Line)
            || (circle.evaluate(span.0) - topo.vertex(edge.start())?.point()).length() > tolerance
            || (circle.evaluate(span.1) - topo.vertex(edge.end())?.point()).length() > tolerance
        {
            return Err(unresolved());
        }
        spans.push((dest.edge(), span));
    }
    for (id, span) in spans {
        let edge = topo.edge_mut(id)?;
        edge.set_curve(EdgeCurve::Circle(circle.clone()));
        edge.set_trim(Some(span));
    }
    if !full_sphere_primitive(topo, &[inner, mate]) {
        return Err(unresolved());
    }
    Ok(())
}

/// Move only whole edge-connected components of generated faces. A rim
/// joins the skins of an opened lump, but another lump may still be sealed.
/// Keep the assembled faces and their winding so evolution and all shared
/// edge uses survive the change of shell.
fn store_closed_cavities(
    topo: &mut Topology,
    solid: SolidId,
    cavity_skin: &[FaceId],
) -> Result<(), crate::OperationsError> {
    use remus_topology::shell::Shell;

    if cavity_skin.is_empty() {
        return Ok(());
    }
    let generated: HashSet<_> = cavity_skin.iter().copied().collect();
    let mut moved = HashSet::new();
    for mut component in crate::boolean::assembly::face_components(topo, solid) {
        if component.iter().all(|f| generated.contains(f)) {
            // Match the order used for each declared cavity's signed volume.
            component.compact_sort_unstable_by_key(|f| f.index());
            moved.extend(component.iter().copied());
            let inner = topo.add_shell(Shell::new(component)?);
            topo.solid_mut(solid)?.add_inner_shell(inner);
        }
    }
    if !moved.is_empty() {
        let outer = topo.solid(solid)?.outer_shell();
        let mut faces = topo.shell(outer)?.faces().to_vec();
        faces.retain(|f| !moved.contains(f));
        *topo.shell_mut(outer)? = Shell::new(faces)?;
    }
    Ok(())
}

/// Sort oriented edges into connected loops.
///
/// Takes a set of oriented boundary edges and groups them into closed loops
/// by following edge connectivity (end vertex → start vertex of next edge).
fn sort_edges_into_loops(
    topo: &Topology,
    edges: &[OrientedEdge],
) -> Result<Vec<Vec<OrientedEdge>>, crate::OperationsError> {
    use remus_topology::vertex::VertexId;

    if edges.is_empty() {
        return Ok(Vec::new());
    }

    let mut start_map: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut edge_endpoints: Vec<(VertexId, VertexId)> = Vec::new();
    for (i, oe) in edges.iter().enumerate() {
        let edge = topo.edge(oe.edge())?;
        let (sv, ev) = if oe.is_forward() {
            (edge.start(), edge.end())
        } else {
            (edge.end(), edge.start())
        };
        start_map.entry(sv.index()).or_default().push(i);
        edge_endpoints.push((sv, ev));
    }

    let mut used = vec![false; edges.len()];
    let mut loops = Vec::new();

    while let Some(start_idx) = used.iter().position(|&u| !u) {
        let mut current_loop = Vec::new();
        let mut current = start_idx;
        let chain_start_vid = edge_endpoints[current].0.index();

        loop {
            if used[current] {
                break;
            }
            used[current] = true;
            current_loop.push(edges[current]);
            let end_vid = edge_endpoints[current].1.index();

            if end_vid == chain_start_vid {
                break; // Loop closed.
            }

            let mut found = false;
            if let Some(candidates) = start_map.get(&end_vid) {
                for &idx in candidates {
                    if !used[idx] {
                        current = idx;
                        found = true;
                        break;
                    }
                }
            }
            if !found {
                break; // Broken chain — give up on this loop.
            }
        }

        if !current_loop.is_empty() {
            loops.push(current_loop);
        }
    }

    Ok(loops)
}

mod cavity_crossing;
mod moved_skin;
#[cfg(test)]
mod tests;

/// Tangent wall or transverse cap in outward orientation. Keep the stored
/// plane constant to check the intersection independently of the cylinder.
#[derive(Clone, Copy)]
struct FilletPlane {
    id: FaceId,
    normal: Vec3,
    d: f64,
    offset: f64,
}

impl FilletPlane {
    fn from_source(source: &Contributor, thickness: f64) -> Option<Self> {
        let (surface, reversed, open, id) = source;
        let FaceSurface::Plane { normal, d } = *surface else {
            return None;
        };
        let (normal, d) = if *reversed {
            (-normal, -d)
        } else {
            (normal, d)
        };
        Some(Self {
            id: *id,
            normal,
            d,
            offset: if *open { 0.0 } else { thickness },
        })
    }

    fn residual(self, p: Point3) -> f64 {
        (dot_normal_point(self.normal, p) - self.d + self.offset).abs()
    }
}

/// Start on the first offset wall and walk in its intersection with the
/// offset cap until we reach the second wall. The divisor is a signed sine:
/// unlike 1 + n·m, it retains precision even close to antiparallel walls.
fn sharp_fillet_corner(
    p: Point3,
    a: FilletPlane,
    b: FilletPlane,
    cap: FilletPlane,
    tol: Tolerance,
) -> Result<Point3, crate::OperationsError> {
    let direction = cap.normal.cross(a.normal);
    let sine = direction.dot(b.normal);
    let refuse = || unsupported("cannot resolve the offset planes of a collapsed fillet");
    if sine.abs() <= tol.angular {
        return Err(refuse());
    }
    let anchor = p - a.normal * a.offset - cap.normal * cap.offset;
    let step = (b.d - dot_normal_point(b.normal, anchor) - b.offset) / sine;
    let corner = anchor + direction * step;
    if [a, b, cap]
        .iter()
        .all(|plane| plane.residual(corner) <= tol.linear)
    {
        Ok(corner)
    } else {
        Err(refuse())
    }
}

// Cache each incident face once. A long partitioned cap can touch many rounds.
type FilletIncidence = HashMap<FaceId, HashMap<VertexId, Option<(EdgeId, EdgeId)>>>;

/// The contributors share a position key, which alone does not imply that
/// they meet. Follow the incoming-to-outgoing edge pairs in effective face
/// orientation. They must form one closed cycle through every contributor.
fn connected_fillet_fan(
    topo: &Topology,
    incidence: &mut FilletIncidence,
    vertex: VertexId,
    sources: &[Contributor],
    is_cap: impl Fn(FaceId) -> bool,
    cap: FilletPlane,
    tol: Tolerance,
) -> Result<bool, crate::OperationsError> {
    let mut start = None;
    let mut links = HashMap::new();
    for &(_, reversed, _, id) in sources {
        if let std::collections::hash_map::Entry::Vacant(slot) = incidence.entry(id) {
            let face = topo.face(id)?;
            let mut pairs = HashMap::new();
            for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let wire = topo.wire(wire)?;
                let edges = wire.edges();
                for (k, &out) in edges.iter().enumerate() {
                    let prev = edges[(k + edges.len() - 1) % edges.len()];
                    let v = out.oriented_start(topo.edge(out.edge())?);
                    let pair = if reversed {
                        (out.edge(), prev.edge())
                    } else {
                        (prev.edge(), out.edge())
                    };
                    let valid = wire.is_closed()
                        && prev.oriented_end(topo.edge(prev.edge())?) == v
                        && out.oriented_end(topo.edge(out.edge())?) != v;
                    pairs
                        .entry(v)
                        .and_modify(|p| *p = None)
                        .or_insert_with(|| valid.then_some(pair));
                }
            }
            slot.insert(pairs);
        }
        let Some(&Some((from, to))) = incidence[&id].get(&vertex) else {
            return Ok(false);
        };
        if !is_cap(id) {
            start = Some(from);
        }
        if links.insert(from, (to, is_cap(id))).is_some() {
            return Ok(false);
        }
    }
    let Some(start) = start else {
        return Ok(false);
    };
    let mut edge = start;
    let mut previous_cap = false;
    while let Some((next, on_cap)) = links.remove(&edge) {
        // The offset rebuilds internal partition edges as straight lines.
        // Only accept a line in the common plane, never chord a curved seam.
        if previous_cap && on_cap {
            let seam = topo.edge(edge)?;
            let a = topo.vertex(seam.start())?.point();
            let b = topo.vertex(seam.end())?.point();
            if !(matches!(seam.curve(), remus_topology::edge::EdgeCurve::Line)
                && (a - b).length() > tol.linear
                && (dot_normal_point(cap.normal, a) - cap.d).abs() <= tol.linear
                && (dot_normal_point(cap.normal, b) - cap.d).abs() <= tol.linear)
            {
                return Ok(false);
            }
        }
        previous_cap = on_cap;
        edge = next;
    }
    Ok(edge == start && links.is_empty())
}

/// The two generators separate the two circular rims. A rim can have any
/// number of splits, including a split across the wire's start. Collapse
/// every vertex of a qualified run to its one shared wall intersection.
fn collapsed_fillet_corners<'a>(
    topo: &Topology,
    fid: FaceId,
    verts: &[Point3],
    contributors: impl Fn(Point3) -> Option<&'a [Contributor]>,
    incidence: &mut FilletIncidence,
    thickness: f64,
    tol: Tolerance,
) -> Result<Option<Vec<(Point3, usize)>>, crate::OperationsError> {
    use remus_topology::edge::EdgeCurve;
    let face = topo.face(fid)?;
    let FaceSurface::Cylinder(cyl) = face.surface() else {
        return Ok(None);
    };
    let edges = topo.wire(face.outer_wire())?.edges();
    if edges.len() != verts.len() || verts.len() < 4 {
        return Ok(None);
    }
    let axis = cyl.axis();
    let count = verts.len();
    let mut generators = (0..count).filter(|&i| {
        let delta = verts[(i + 1) % count] - verts[i];
        delta.cross(axis).length() <= tol.linear && delta.dot(axis).abs() > tol.linear
    });
    let (Some(i), Some(j), None) = (generators.next(), generators.next(), generators.next()) else {
        return Ok(None);
    };
    let junction = |p: Point3| {
        let mut wall = None;
        let mut cap = None;
        let delta = p - cyl.origin();
        let radial = delta - axis * delta.dot(axis);
        let sources = contributors(p)?;
        for source in sources {
            let Some(plane) = FilletPlane::from_source(source, thickness) else {
                continue;
            };
            let normal = plane.normal;
            if plane.offset > 0.0
                && normal.dot(axis).abs() <= tol.angular
                && (normal * cyl.radius() - radial).length() <= tol.linear
            {
                wall = Some(plane);
            } else if normal.cross(axis).length() <= tol.angular {
                cap = Some(plane);
            }
        }
        Some((wall?, cap))
    };
    let [
        Some((a, low)),
        Some((b, low_end)),
        Some((c, high)),
        Some((d, high_end)),
    ] = [i + 1, j, (j + 1) % count, i].map(|k| junction(verts[k]))
    else {
        return Ok(None);
    };
    // One transverse plane at each end identifies a candidate. Check every
    // other contributor below, even when a partition misses this plane.
    let (Some(low), Some(high)) = (low.or(low_end), high.or(high_end)) else {
        return Ok(None);
    };
    let refuse = || unsupported("inconsistent rim of a collapsed fillet");
    if a.id != d.id
        || b.id != c.id
        || low.id == high.id
        || !matches!(topo.edge(edges[i].edge())?.curve(), EdgeCurve::Line)
        || !matches!(topo.edge(edges[j].edge())?.curve(), EdgeCurve::Line)
    {
        return Err(refuse());
    }
    let mut ends = vec![(verts[0], 0); count];
    for (start, end, first, second, cap) in [(i + 1, j, a, b, low), (j + 1, i + count, c, d, high)]
    {
        let p = verts[start % count];
        let q = verts[end % count];
        let centre = p - first.normal * cyl.radius();
        if !(start < end
            && (centre - (q - second.normal * cyl.radius())).length() <= tol.linear
            && (dot_normal_point(first.normal, p) - first.d).abs() <= tol.linear
            && (dot_normal_point(second.normal, q) - second.d).abs() <= tol.linear
            && (dot_normal_point(cap.normal, q) - cap.d).abs() <= tol.linear)
        {
            return Err(refuse());
        }
        let corner = sharp_fillet_corner(p, first, second, cap, tol)?;
        let mut sweep = 0.0;
        for k in start..=end {
            let idx = k % count;
            let oe = edges[idx];
            let edge = topo.edge(oe.edge())?;
            let sources = contributors(verts[idx]).ok_or_else(refuse)?;
            let wall = if k == start {
                Some(first.id)
            } else if k == end {
                Some(second.id)
            } else {
                None
            };
            // Apart from the cylinder and the endpoint wall, the entire fan
            // must be one transverse plane, kept or opened as a whole.
            let vertex = oe.oriented_start(edge);
            let is_cap = |id| id != fid && Some(id) != wall;
            if sources.len() < 2 + usize::from(wall.is_some())
                || !connected_fillet_fan(topo, incidence, vertex, sources, is_cap, cap, tol)?
            {
                return Err(refuse());
            }
            // A wall that merely touches this vertex cannot supply the
            // tangent plane. It must share the cylinder's straight edge.
            if let Some(id) = wall {
                let generator = if k == start {
                    edges[(idx + count - 1) % count].edge()
                } else {
                    oe.edge()
                };
                if !incidence[&id][&vertex].is_some_and(|(a, b)| a == generator || b == generator) {
                    return Err(refuse());
                }
            }
            for source in sources {
                if !is_cap(source.3) {
                    continue;
                }
                let part = FilletPlane::from_source(source, thickness).ok_or_else(refuse)?;
                if !(source.2 == (cap.offset == 0.0)
                    && part.normal.cross(axis).length() <= tol.angular
                    && (part.normal - cap.normal).length() <= tol.angular
                    && (part.d - cap.d).abs() <= tol.linear
                    && (dot_normal_point(part.normal, verts[idx]) - part.d).abs() <= tol.linear
                    && part.residual(corner) <= tol.linear)
                {
                    return Err(refuse());
                }
            }
            ends[idx] = (corner, start);
            if k == end {
                break;
            }
            let EdgeCurve::Circle(circle) = edge.curve() else {
                return Err(refuse());
            };
            let (u, v) = edge.strict_domain().map_err(|_| refuse())?;
            let (u, v) = if oe.is_forward() { (u, v) } else { (v, u) };
            let angle = (u - v) * circle.normal().dot(cap.normal);
            if !(angle > 0.0
                && circle.normal().cross(axis).length() <= tol.angular
                && (circle.radius() - cyl.radius()).abs() <= tol.linear
                && (circle.center() - centre).length() <= tol.linear
                && (dot_normal_point(cap.normal, verts[idx]) - cap.d).abs() <= tol.linear
                && (circle.evaluate(u) - verts[idx]).length() <= tol.linear
                && (circle.evaluate(v) - verts[(idx + 1) % count]).length() <= tol.linear)
            {
                return Err(refuse());
            }
            sweep += angle;
        }
        if sweep > std::f64::consts::PI {
            return Err(refuse());
        }
    }
    Ok(Some(ends))
}

/// Outward normals of `face` at each of `verts`, honouring the reversal flag.
fn face_surface_normals(face: &remus_topology::face::Face, verts: &[Point3]) -> Vec<Vec3> {
    verts
        .iter()
        .map(|v| {
            let (u, vp) = face.surface().project_point(*v).unwrap_or((0.0, 0.0));
            let n = face.surface().normal(u, vp);
            if face.is_reversed() { -n } else { n }
        })
        .collect()
}

/// The two most widely separated normals in `normals` (the ends of a fillet's
/// angular sweep), or `None` if they are all effectively parallel — a face that
/// spans no angle has no sharp corner to collapse to.
fn extreme_face_normals(normals: &[Vec3]) -> Option<(Vec3, Vec3)> {
    let mut best: Option<(f64, Vec3, Vec3)> = None;
    for (i, a) in normals.iter().enumerate() {
        for b in &normals[i + 1..] {
            let d = a.dot(*b);
            if best.is_none_or(|(bd, _, _)| d < bd) {
                best = Some((d, *a, *b));
            }
        }
    }
    // cos > 0.999 is under a couple of degrees: not a real corner.
    best.filter(|&(d, _, _)| d < 0.999).map(|(_, a, b)| (a, b))
}
