// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Fillet builder: orchestrates the full fillet pipeline.
//!
//! Spine construction, analytic/walking stripe computation, face trimming,
//! and solid assembly. Supports constant and variable radius fillets on
//! planar face pairs (v1).

use std::collections::{HashMap, HashSet};

use remus_math::curves::Circle3D;
use remus_math::curves2d::{Curve2D, NurbsCurve2D};
use remus_math::det_hash::DetHashMap;
use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use crate::analytic;
use crate::blend_func::{BorrowedEvolRadBlend, ConstRadBlend};
use crate::body_edit::{BodyEdit, EditScope};
use crate::builder_utils::{
    FlippedNormalSurface, RimRun, add_certified_curve_edge, add_contact_circle, crossed_cap_loop,
    cylinder_of, face_axial_range, plane_of, project_onto_axis, radial_distance, rebuild_rim_wall,
    refuse_non_line_rim_neighbors, refuse_non_line_rim_run_neighbors, rim_wire,
    surface_ref_or_adapter, wall_band_obstruction, wire_radial_extremum,
};
use crate::closed_walk::cross_drill::EndPolicy;
use crate::corner;
use crate::g1_chain;
use crate::radius_law::RadiusLaw;
use crate::spine::Spine;
use crate::stripe::{Stripe, StripeResult};
use crate::trimmer;
use crate::walker::{
    Walker, WalkerConfig, approximate_blend_surface, approximate_blend_surface_linear_v,
};
use crate::{BlendError, BlendFaceOrigins, BlendResult};
use remus_math::compact_sort::CompactSort;

/// Builder for fillet (rounding) operations on solid edges.
///
/// Collects edge sets with their radius laws, then computes and assembles
/// the filleted solid in a single `build()` call.
pub struct FilletBuilder<'a> {
    topo: &'a mut Topology,
    solid: SolidId,
    /// Edge sets to fillet, each with their radius/law.
    edge_sets: Vec<(Vec<EdgeId>, RadiusLaw)>,
    /// Opposite common-tangent branch for a proven external reconstruction.
    external_support_side: bool,
    /// Whether a chain refused as a seam crossing may be built as one band
    /// along a shared face (`rail_chain`).
    rail_chains: bool,
    /// Whether chains that run out at both ends may be built as one band
    /// each (`ridge_chain`); see [`Self::with_runout_bands`].
    runout_bands: bool,
}

impl<'a> FilletBuilder<'a> {
    /// Create a new fillet builder for the given solid.
    #[must_use]
    pub fn new(topo: &'a mut Topology, solid: SolidId) -> Self {
        Self {
            topo,
            solid,
            edge_sets: Vec::new(),
            external_support_side: false,
            rail_chains: true,
            runout_bands: false,
        }
    }

    /// Select the external common-tangent branch for analytic reconstruction.
    ///
    /// This is for rebuilding a recognized blend whose existing carrier
    /// proves that branch. Ordinary fillet construction uses the material-side
    /// default.
    pub fn use_external_support_side(&mut self) -> &mut Self {
        self.external_support_side = true;
        self
    }

    /// Refuse a chain that crosses a tangent seam as this builder did before
    /// rail chains, instead of building it as one band along a shared face.
    ///
    /// A caller that validates the result can run this first, so every
    /// selection that built or refused before keeps that outcome, and try the
    /// rail chain only for the seam-crossing refusal.
    pub fn without_rail_chains(&mut self) -> &mut Self {
        self.rail_chains = false;
        self
    }

    /// Build chains whose two faces are tangent at both of their ends (the
    /// halves of an equal-diameter pipe tee's seam) as one band each, running
    /// out to nothing at those ends.
    ///
    /// Off by default: such a band has no stripe end or vertex blend to stop
    /// a radius too large for the part, so it can run through another face or
    /// off its support, and this builder does not check that. A caller that
    /// turns it on must prove the band clear of the part before accepting it,
    /// as the operations crate's fillet does. Without it such a selection is
    /// refused as before, at the vertices the chains share.
    pub fn with_runout_bands(&mut self) -> &mut Self {
        self.runout_bands = true;
        self
    }

    /// Add edges to fillet with a constant radius.
    ///
    /// Returns `&mut Self` for method chaining.
    pub fn add_edges(&mut self, edges: &[EdgeId], radius: f64) -> &mut Self {
        self.edge_sets
            .push((edges.to_vec(), RadiusLaw::Constant(radius)));
        self
    }

    /// Add edges with variable radius law.
    ///
    /// Returns `&mut Self` for method chaining.
    pub fn add_edges_with_law(&mut self, edges: &[EdgeId], law: RadiusLaw) -> &mut Self {
        self.edge_sets.push((edges.to_vec(), law));
        self
    }

    /// Compute and build the filleted solid.
    ///
    /// # Algorithm
    ///
    /// 1. Build adjacency index for the solid.
    /// 2. For each target edge, find the two adjacent faces.
    /// 3. Expand each edge set into G1 ridgeline chains and build a spine per chain.
    /// 4. Compute stripes via analytic fast path or walking engine.
    /// 5. Trim adjacent faces along contact curves.
    /// 6. Assemble new solid from trimmed faces, blend faces, and untouched
    ///    original faces.
    ///
    /// # Errors
    ///
    /// Returns [`BlendError`] if no edges were specified, or if topology
    /// lookups fail. Individual edge failures are recorded in
    /// [`BlendResult::failed`] rather than aborting the whole operation.
    #[allow(clippy::too_many_lines)]
    pub fn build(self) -> Result<BlendResult, BlendError> {
        let external_support_side = self.external_support_side;
        let rail_chains = self.rail_chains;
        let runout_bands = self.runout_bands;
        // Keep each edge set beside its RadiusLaw via a shared index.
        let mut seeds_by_law: Vec<Vec<EdgeId>> = Vec::with_capacity(self.edge_sets.len());
        let mut laws: Vec<RadiusLaw> = Vec::with_capacity(self.edge_sets.len());
        for (edges, law) in self.edge_sets {
            seeds_by_law.push(edges);
            laws.push(law);
        }

        if seeds_by_law.iter().all(Vec::is_empty) {
            return Err(BlendError::Topology(remus_topology::TopologyError::Empty {
                entity: "fillet edge set",
            }));
        }

        // Prove every standard law over its complete normalized domain before
        // the builder can allocate or trim topology. Linear and S-curve laws
        // are monotone, so their endpoint extrema are exact. An opaque custom
        // callback has no analytic bound; sample it deterministically here for
        // early refusal, then the walker re-validates every station it actually
        // consumes. It is never replaced by a different law.
        let tol = remus_math::tolerance::Tolerance::new();
        for (seeds, law) in seeds_by_law.iter().zip(&laws) {
            if seeds.is_empty() {
                continue;
            }
            if law.exact_bounds().is_some() {
                law.validate_at(0.0, tol.linear)?;
                law.validate_at(1.0, tol.linear)?;
            } else {
                for i in 0..=256 {
                    law.validate_at(f64::from(i) / 256.0, tol.linear)?;
                }
            }
        }

        let topo = self.topo;

        let adjacency = topo.build_adjacency(self.solid)?;

        let solid_data = topo.solid(self.solid)?;
        let shell_id = solid_data.outer_shell();
        let inner_shells = solid_data.inner_shells().to_vec();
        let original_faces: Vec<FaceId> = topo.shell(shell_id)?.faces().to_vec();
        // The result shares every face it does not rebuild with the input, so
        // boundary rewrites go copy-on-write through this scope.
        let mut scope = EditScope::new(topo, original_faces.iter().copied())?;

        // Track which faces are touched (adjacent to a fillet edge).
        let mut touched_faces: HashSet<FaceId> = HashSet::new();

        let mut succeeded: Vec<EdgeId> = Vec::new();
        let mut failed: Vec<(EdgeId, BlendError)> = Vec::new();
        let mut stripe_results = Vec::new();

        // Blend whole G1 ridgelines, not the individual edges the caller
        // happened to name. A tangent-continuous run that is split into
        // several edges — a corner column interrupted where a wall seats into
        // a plate, say — cannot be filleted piecewise: a stripe covering only
        // part of it has to run out in the middle of a smooth edge, where
        // there is no cap face to close against. Expanding to the chain gives
        // the stripe real ends. This matches the v1 rolling-ball engine, which
        // has always called `expand_g1_chain`.
        let mut chain_work: Vec<(Vec<EdgeId>, usize)> = Vec::new();
        for (law_idx, seeds) in seeds_by_law.iter().enumerate() {
            if seeds.is_empty() {
                continue;
            }
            for chain in g1_chain::g1_chains(topo, self.solid, seeds, tol)? {
                chain_work.push((chain, law_idx));
            }
        }

        // A concave seam along a boss whose other face turns sharp corners
        // (or runs round the boss) is one assembly: each run's band carries
        // on past a corner to mitre with the next.
        // Runs of different constant radii (one edge set each) mitre the same
        // way, each band at its own radius.
        let constants: Option<Vec<f64>> = laws
            .iter()
            .map(|law| match law {
                RadiusLaw::Constant(radius) => Some(*radius),
                _ => None,
            })
            .collect();
        if !external_support_side
            && let Some(constants) = constants
            && let Some(&radius) = constants.first()
        {
            let edges: Vec<EdgeId> = chain_work
                .iter()
                .flat_map(|(chain, _)| chain.iter().copied())
                .collect();
            let sizes: Vec<(EdgeId, f64)> = chain_work
                .iter()
                .flat_map(|(chain, law)| chain.iter().map(|&edge| (edge, constants[*law])))
                .collect();
            let requested: Vec<EdgeId> = seeds_by_law.iter().flatten().copied().collect();
            if let Some(result) = crate::seam_chain::blend_sized(
                topo,
                &adjacency,
                &edges,
                crate::seam_chain::SeamBlend::Fillet(radius),
                &sizes,
                &mut scope,
                &original_faces,
                &inner_shells,
                &requested,
            )? {
                return Ok(result);
            }
        }

        // Chains whose two faces are tangent at both of their ends (the two
        // halves of an equal-diameter pipe tee's seam) run out there: each
        // band narrows to nothing at its end vertices, so chains meeting at
        // those vertices need no vertex blend, and a stripe could not end
        // there either. Each is one band from end to end. No other route
        // builds such a chain, so it is taken on the first pass too, but only
        // for a caller that checks the band's clearance.
        if runout_bands
            && !external_support_side
            && let [RadiusLaw::Constant(radius)] = laws.as_slice()
        {
            let chains: Vec<Vec<EdgeId>> =
                chain_work.iter().map(|(chain, _)| chain.clone()).collect();
            if crate::ridge_chain::all_run_out_at_both_ends(topo, &adjacency, &chains)? {
                let requested: Vec<EdgeId> = seeds_by_law.iter().flatten().copied().collect();
                if let Some(result) = crate::ridge_chain::blend_all(
                    topo,
                    self.solid,
                    &chains,
                    crate::ridge_chain::RidgeBlend::Fillet(*radius),
                    &original_faces,
                    &inner_shells,
                    &requested,
                )? {
                    return Ok(result);
                }
            }
        }

        // Two or more chains touching the same vertex need a vertex blend
        // there. The corner solver computes exact geometry for that
        // (`corner::compute_corners` already returns patches), but this builder
        // cannot yet assemble it watertight. Fail fast with a typed error
        // before any stripe work so callers (`try_fillet`, `fillet_v2`) fall
        // through to an engine that closes corners, instead of paying for a
        // doomed build plus rollback.
        //
        // Removing this guard does not currently reach the corner code at all.
        // Measured on a two-edge box corner with the guard disabled, the
        // blockers are, in the order they bite:
        //
        //  1. `trimmer` cannot cut one base face twice. Both stripes trim the
        //     shared cap and the second cut fails outright with
        //     `TrimmingFailure`, so nothing downstream ever runs.
        //  2. Stripes are not set back at the shared vertex — each runs to the
        //     vertex plane, leaving no tangency circle for a patch to meet.
        //  3. Corner patches mint their own boundary edges instead of reusing
        //     those set-back boundaries, so stripe-to-corner adjacency would be
        //     coincidental rather than topological.
        //  4. The trimmer does not let a base face consume the corner patch's
        //     arc boundary when its wire is rewritten.
        //
        // Until all four are addressed the shell has free edges by
        // construction. The planar fast path in `fillet_rolling_ball` closes
        // these corners today — which is why a plain box and a drilled plate
        // both fillet corner chains and whole perimeters — so what this guard
        // still blocks is corner chains on curved or imported geometry the fast
        // path declines.
        {
            let mut chains_at_vertex: HashMap<usize, (remus_topology::vertex::VertexId, usize)> =
                HashMap::new();
            for (chain_idx, (chain, _)) in chain_work.iter().enumerate() {
                let mut seen_here: HashSet<usize> = HashSet::new();
                for &eid in chain {
                    let Ok(edge) = topo.edge(eid) else { continue };
                    for vid in [edge.start(), edge.end()] {
                        if !seen_here.insert(vid.index()) {
                            continue; // count each chain once per vertex
                        }
                        let entry = chains_at_vertex
                            .entry(vid.index())
                            .or_insert((vid, chain_idx));
                        if entry.1 != chain_idx {
                            return Err(BlendError::UnsupportedVertexBlend {
                                vertex: entry.0,
                                stripes: 2,
                            });
                        }
                    }
                }
            }
        }

        for (chain, law_idx) in &chain_work {
            // Report against the edges the caller asked for, not the ones the
            // chain expansion pulled in.
            let requested: Vec<EdgeId> = chain
                .iter()
                .copied()
                .filter(|eid| seeds_by_law[*law_idx].contains(eid))
                .collect();
            let report_edge = requested
                .first()
                .copied()
                .or_else(|| chain.first().copied());

            let spine = match Spine::from_chain(topo, chain.clone()) {
                Ok(spine) => spine,
                Err(e) => {
                    if let Some(edge) = report_edge {
                        failed.push((edge, e));
                    }
                    continue;
                }
            };
            // A lone constant-radius chain whose second face changes along the
            // way may still be one band; keep its spine for that.
            let rail_candidate = match laws[*law_idx] {
                RadiusLaw::Constant(radius)
                    if rail_chains && chain_work.len() == 1 && !external_support_side =>
                {
                    Some((spine.clone(), radius))
                }
                _ => None,
            };
            match compute_stripe_for_spine(
                topo,
                &adjacency,
                spine,
                &laws[*law_idx],
                external_support_side,
            ) {
                Ok(prepared) => {
                    let sr = &prepared.result;
                    touched_faces.insert(sr.stripe.face1);
                    touched_faces.insert(sr.stripe.face2);
                    stripe_results.push(prepared);
                    succeeded.extend(requested.iter().copied());
                }
                // A radius the geometry cannot accommodate is a verdict on the
                // radius, not on this engine, so it must reach the caller as
                // itself. Filed among `failed` it becomes a bare partial
                // result, which reads exactly like an internal failure and
                // leaves the caller no way to say "try a smaller radius".
                // Same treatment the rim assembler's own bound already gets.
                Err(
                    e @ (BlendError::InvalidInput { .. }
                    | BlendError::RadiusTooLarge { .. }
                    | BlendError::CliffEncountered { .. }),
                ) => {
                    return Err(e);
                }
                // A chain that crosses a tangent seam is one band when every
                // edge shares one face (`rail_chain`). Otherwise it is likewise
                // a verdict on this engine, and the dispatcher needs it by name
                // to hand the chain to the rolling-ball engine; so does a rail
                // chain this builder recognized but could not build.
                Err(e @ BlendError::UnsupportedSeamCrossing { .. }) => {
                    if let Some((spine, radius)) = rail_candidate {
                        match crate::rail_chain::fillet(
                            topo,
                            self.solid,
                            &adjacency,
                            &spine,
                            radius,
                            &mut scope,
                            &original_faces,
                            &inner_shells,
                            &requested,
                        ) {
                            Ok(Some(result)) => return Ok(result),
                            Ok(None) => {}
                            Err(error) => {
                                log::warn!("rail-chain fillet failed: {error}");
                            }
                        }
                    }
                    // A chain whose faces change on both sides (a box edge
                    // running into an earlier seam band and up its mitre),
                    // or several such chains, is one band each.
                    if rail_chains
                        && !external_support_side
                        && let [RadiusLaw::Constant(radius)] = laws.as_slice()
                    {
                        let chains: Vec<Vec<EdgeId>> =
                            chain_work.iter().map(|(chain, _)| chain.clone()).collect();
                        match crate::ridge_chain::blend_all(
                            topo,
                            self.solid,
                            &chains,
                            crate::ridge_chain::RidgeBlend::Fillet(*radius),
                            &original_faces,
                            &inner_shells,
                            &seeds_by_law.iter().flatten().copied().collect::<Vec<_>>(),
                        ) {
                            Ok(Some(result)) => return Ok(result),
                            Ok(None) => {}
                            Err(error) => {
                                log::warn!("ridge-chain fillet failed: {error}");
                            }
                        }
                    }
                    return Err(e);
                }
                Err(e) => {
                    if let Some(edge) = report_edge {
                        failed.push((edge, e));
                    }
                }
            }
        }

        if stripe_results.is_empty() {
            let is_partial = !failed.is_empty();
            return Ok(BlendResult {
                solid: self.solid,
                succeeded: Vec::new(),
                failed,
                is_partial,
                skipped: Vec::new(),
                engine: crate::BlendEngine::Walking,
                // Nothing was blended, so the input solid is the result and
                // every face is itself.
                face_origins: Some(BlendFaceOrigins {
                    survived: original_faces.iter().map(|&f| (f, f)).collect(),
                    deleted: Vec::new(),
                    created: Vec::new(),
                    created_unattributed: Vec::new(),
                }),
            });
        }

        // Partition out closed-revolution rim stripes (a full circular rim
        // between a bounded disc cap and a cylinder/cone wall). These need an
        // annular assembly that rebuilds the cap, shortens the wall, and emits
        // a toroidal band — all sharing the two contact-circle edges — which
        // the per-face line-based trimmer cannot produce (a closed interior
        // contact circle crosses no boundary edge). Regular stripes still flow
        // through the trim + corner + blend-face path below.
        let mut blend_face_ids: Vec<FaceId> = Vec::new();
        // Every blend face beside the two base faces it was built between —
        // exact provenance, taken from the stripe that produced it.
        let mut blend_face_origins: Vec<(FaceId, Vec<FaceId>)> = Vec::new();
        let mut face_replacements: DetHashMap<FaceId, FaceId> = DetHashMap::default();
        let mut regular_results: Vec<&StripeResult> = Vec::new();
        // Assemble end rounds before the openings on their wall. Otherwise
        // a loose control hull of an already installed bore contact can
        // block the cap even though the entire fitted curve clears it.
        let mut cap_walls = HashSet::new();
        for item in &stripe_results {
            let s = &item.result.stripe;
            if matches!(s.surface, FaceSurface::Torus(_)) {
                for (wall, cap) in [(s.face1, s.face2), (s.face2, s.face1)] {
                    if matches!(topo.face(cap)?.surface(), FaceSurface::Plane { .. })
                        && matches!(topo.face(wall)?.surface(), FaceSurface::Cylinder(_))
                    {
                        cap_walls.insert(wall);
                    }
                }
            }
        }
        let mut ordered = Vec::with_capacity(stripe_results.len());
        let mut after_caps = Vec::new();
        for item in &stripe_results {
            if item.after_caps(topo, &cap_walls)? {
                after_caps.push(item);
            } else {
                ordered.push(item);
            }
        }
        for item in ordered.into_iter().chain(after_caps) {
            let sr = &item.result;
            if let Some(rim) = closed_rim_info(topo, &sr.stripe)? {
                match assemble_closed_rim(topo, &sr.stripe, &rim, &mut face_replacements) {
                    Ok(band) => {
                        blend_face_ids.push(band);
                        blend_face_origins.push((band, vec![sr.stripe.face1, sr.stripe.face2]));
                    }
                    // A radius the geometry cannot accommodate is a verdict,
                    // not a reason to try another assembler: no engine below
                    // can fit a blend that does not fit. Report it and let the
                    // caller lower the radius.
                    Err(
                        e @ (BlendError::RadiusTooLarge { .. }
                        | BlendError::CliffEncountered { .. }),
                    ) => return Err(e),
                    Err(e) => {
                        log::warn!("closed-rim assembly failed: {e}, falling back to trim path");
                        regular_results.push(sr);
                    }
                }
            } else if let Some(rim) = closed_quadric_rim_info(topo, &sr.stripe)? {
                match assemble_closed_quadric_rim(topo, &sr.stripe, &rim, &mut face_replacements) {
                    Ok(band) => {
                        blend_face_ids.push(band);
                        blend_face_origins.push((band, vec![sr.stripe.face1, sr.stripe.face2]));
                    }
                    Err(
                        e @ (BlendError::RadiusTooLarge { .. }
                        | BlendError::CliffEncountered { .. }),
                    ) => return Err(e),
                    Err(e) => {
                        log::warn!(
                            "closed curved-rim assembly failed: {e}, falling back to trim path"
                        );
                        regular_results.push(sr);
                    }
                }
            } else if closed_walking_rim_info(topo, &sr.stripe)? {
                item.recheck_ends(topo, &face_replacements)?;
                match assemble_closed_walking_rim(topo, &sr.stripe, &mut face_replacements) {
                    Ok(band) => {
                        blend_face_ids.push(band);
                        blend_face_origins.push((band, vec![sr.stripe.face1, sr.stripe.face2]));
                    }
                    Err(
                        e @ (BlendError::RadiusTooLarge { .. }
                        | BlendError::CliffEncountered { .. }),
                    ) => return Err(e),
                    Err(e) => {
                        log::warn!(
                            "closed walking-rim assembly failed: {e}, falling back to trim path"
                        );
                        regular_results.push(sr);
                    }
                }
            } else {
                regular_results.push(sr);
            }
        }

        let stripes: Vec<Stripe> = regular_results.iter().map(|sr| sr.stripe.clone()).collect();
        let corner_results = corner::compute_corners(topo, &stripes, self.solid)?;

        // Trim results per regular stripe, kept so the blend faces can share
        // the trimmer's contact edges instead of minting duplicates.
        let mut trim_pairs: Vec<(trimmer::TrimResult, trimmer::TrimResult)> = Vec::new();

        let mut corner_face_ids: Vec<FaceId> = Vec::new();
        for cr in &corner_results {
            corner_face_ids.push(cr.face_id);
        }

        let mut stripe_contact_edges: Vec<(
            Option<remus_topology::edge::EdgeId>,
            Option<remus_topology::edge::EdgeId>,
        )> = Vec::new();
        for sr in &regular_results {
            let stripe = &sr.stripe;
            stripe_contact_edges.push((None, None));

            // Keep the side of the contact line AWAY from the spine edge: the
            // strip between the contact line and the old edge is what the
            // blend face replaces. The side is resolved inside the trimmer,
            // whose Left/Right frame follows each face's wire traversal and
            // cannot be predicted here; a ball-centre plane-side test flips
            // for concave edges even though the in-plane keep side does not.
            let spine_pt = stripe.spine.evaluate(topo, 0.0)?;
            let keep = trimmer::TrimKeep::AwayFrom(spine_pt);

            // Trim face 1 — use current replacement if face was already trimmed.
            let current_face1 = face_replacements
                .get(&stripe.face1)
                .copied()
                .unwrap_or(stripe.face1);
            let trim1 = trimmer::trim_face_general(
                topo,
                current_face1,
                &stripe.contact1,
                keep,
                stripe.spine.edges(),
                &mut scope.edit(&mut face_replacements),
            );

            let tr1 = match trim1 {
                Ok(tr) if tr.trimmed_face != current_face1 => {
                    if let Some(slot) = stripe_contact_edges.last_mut() {
                        slot.0 = tr.contact_edge;
                    }
                    face_replacements.insert(stripe.face1, tr.trimmed_face);
                    tr
                }
                Ok(_) | Err(_) => {
                    return Err(BlendError::TrimmingFailure { face: stripe.face1 });
                }
            };

            let current_face2 = face_replacements
                .get(&stripe.face2)
                .copied()
                .unwrap_or(stripe.face2);
            let trim2 = trimmer::trim_face_general(
                topo,
                current_face2,
                &stripe.contact2,
                keep,
                stripe.spine.edges(),
                &mut scope.edit(&mut face_replacements),
            );

            let tr2 = match trim2 {
                Ok(tr) if tr.trimmed_face != current_face2 => {
                    if let Some(slot) = stripe_contact_edges.last_mut() {
                        slot.1 = tr.contact_edge;
                    }
                    face_replacements.insert(stripe.face2, tr.trimmed_face);
                    tr
                }
                Ok(_) | Err(_) => {
                    return Err(BlendError::TrimmingFailure { face: stripe.face2 });
                }
            };
            trim_pairs.push((tr1, tr2));
        }

        let mut blend_cross_edges: Vec<(
            remus_topology::edge::EdgeId,
            remus_topology::vertex::VertexId,
            remus_topology::vertex::VertexId,
        )> = Vec::new();
        for (si, (sr, (tr1, tr2))) in regular_results.iter().zip(&trim_pairs).enumerate() {
            let stripe = &sr.stripe;

            // Preserve the fork's stitched planar path when it can close the
            // spine ends directly; otherwise reuse the upstream trimmer
            // contact edges and notch the remaining end caps below.
            match stitch_planar_blend(
                topo,
                self.solid,
                stripe,
                tr1,
                tr2,
                &mut scope.edit(&mut face_replacements),
            ) {
                Ok(Some(mut faces)) => {
                    blend_face_origins
                        .extend(faces.iter().map(|&f| (f, vec![stripe.face1, stripe.face2])));
                    blend_face_ids.append(&mut faces);
                    continue;
                }
                Ok(None) => {}
                Err(e) => {
                    log::warn!(
                        "stitched blend assembly failed ({e}); using shared-contact blend face"
                    );
                }
            }

            // Reuse the trimmed neighbours' contact edges so the blend flank
            // shares one edge entity per contact instead of minting a
            // duplicate that leaves both faces' copies use-1.
            let (c1, c2) = stripe_contact_edges
                .get(si)
                .copied()
                .unwrap_or((None, None));
            let info = crate::builder_utils::create_blend_face_with_contacts(topo, stripe, c1, c2)?;
            blend_face_ids.push(info.face);
            blend_face_origins.push((info.face, vec![stripe.face1, stripe.face2]));
            blend_cross_edges.push(info.cross_end);
            blend_cross_edges.push(info.cross_start);
        }

        // Notch the fillet's end cross-section arcs out of the faces that
        // still cover the scooped corner (the untouched end caps): replace
        // each cap's two-edge corner path with the blend's own cross edge so
        // both sides share one edge entity.
        for arc in &blend_cross_edges {
            let candidates: Vec<(FaceId, FaceId)> = original_faces
                .iter()
                .map(|&f| (f, face_replacements.get(&f).copied().unwrap_or(f)))
                .collect();
            for (orig, fid) in candidates {
                if let Some(nf) = crate::builder_utils::notch_face_corner_with_arc(topo, fid, *arc)?
                {
                    face_replacements.insert(orig, nf);
                    break;
                }
            }
        }

        let mut result_faces: Vec<FaceId> = Vec::new();

        for &fid in &original_faces {
            if !touched_faces.contains(&fid) {
                // An untouched face may still have been rebuilt by the
                // end-cap notch pass.
                result_faces.push(face_replacements.get(&fid).copied().unwrap_or(fid));
            }
        }

        // Shell face order is downstream-visible (face indexing, provenance,
        // replay determinism); iterating the HashSet here made it vary run to
        // run, so fix the order by id before appending.
        let mut touched_in_order: Vec<FaceId> = touched_faces.iter().copied().collect();
        touched_in_order.compact_sort_unstable();
        for fid in touched_in_order {
            let replacement = face_replacements.get(&fid).copied();
            result_faces.push(replacement.unwrap_or(fid));
        }

        result_faces.extend(&blend_face_ids);
        result_faces.extend(&corner_face_ids);

        // Provenance, straight from the bookkeeping above: an untouched face is
        // itself, a trimmed one is its replacement, and each blend band names
        // the two base faces its stripe ran between. Corner patches are the one
        // thing this builder cannot name a source for — `CornerResult` records
        // no stripe — so they are reported as created-with-no-origin rather
        // than attributed to whichever face happens to be nearest.
        let mut survived: Vec<(FaceId, FaceId)> = Vec::with_capacity(original_faces.len());
        for &fid in &original_faces {
            survived.push((fid, face_replacements.get(&fid).copied().unwrap_or(fid)));
        }
        let face_origins = BlendFaceOrigins {
            survived,
            deleted: Vec::new(),
            created: blend_face_origins,
            created_unattributed: corner_face_ids.clone(),
        };

        let new_shell = Shell::new(result_faces)?;
        let new_shell_id = topo.add_shell(new_shell);
        let new_solid = Solid::new(new_shell_id, inner_shells);
        let new_solid_id = topo.add_solid(new_solid);

        let is_partial = !failed.is_empty();
        Ok(BlendResult {
            solid: new_solid_id,
            succeeded,
            failed,
            is_partial,
            skipped: Vec::new(),
            face_origins: Some(face_origins),
            engine: crate::BlendEngine::Walking,
        })
    }
}

/// Whether a wire lies in the arc edge's plane: every vertex of every use
/// sits within one blend radius of the plane through the arc's start point
/// spanned by its circle normal (`make_end_arc` always mints circles, so a
/// line arc refuses here). An ellipse is an oblique cap's cut, which lies in
/// that cap's plane: every vertex must lie in the ellipse's own plane.
///
/// `stitch_end` searches the live body wires for a corner run through the
/// spine-end vertex; without a plane gate it matches wall wires that merely
/// pass through the same vertices and splices the end arc into the wrong
/// face. The radius bounds how far cap material reaches from the section
/// plane; wall vertices a full spine length away exceed it by orders of
/// magnitude.
fn wire_in_arc_plane(
    topo: &Topology,
    oes: &[OrientedEdge],
    arc: EdgeId,
    cap_normal: Vec3,
) -> Result<bool, BlendError> {
    let arc_edge = topo.edge(arc)?;
    let start_point = topo.vertex(arc_edge.start())?.point();
    // A chamfer closes its end with a straight chord: the end plane is the
    // spine's normal plane through it.
    // How far a cap vertex may stand off the arc's plane: as far as the
    // material the circle's section plane may reach, or, for an oblique
    // cap's ellipse, which lies in the cap's own plane, not at all.
    let (normal, radius) = match arc_edge.curve() {
        EdgeCurve::Circle(circle) => (circle.normal(), circle.radius()),
        EdgeCurve::Line => {
            let Ok(normal) = cap_normal.normalize() else {
                return Ok(false);
            };
            let end_point = topo.vertex(arc_edge.end())?.point();
            (normal, (end_point - start_point).length())
        }
        // An oblique cap's cut across a fillet cylinder.
        EdgeCurve::Ellipse(ellipse) => (ellipse.normal(), 0.0),
        EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
            return Ok(false);
        }
    };
    for oe in oes {
        let edge = topo.edge(oe.edge())?;
        for vid in [edge.start(), edge.end()] {
            let point = topo.vertex(vid)?.point();
            let distance = (point - start_point).dot(normal).abs();
            if distance > radius + 1e-7 {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Find how `edge` is traversed (forward flag) in `face`'s outer wire.
fn wire_traversal_of(topo: &Topology, face: FaceId, edge: EdgeId) -> Option<bool> {
    let face = topo.face(face).ok()?;
    let wire = topo.wire(face.outer_wire()).ok()?;
    // Effective sense: a reversed face (a cut's tool face) uses each edge
    // against its wire flag.
    wire.edges()
        .iter()
        .find(|oe| oe.edge() == edge)
        .map(|oe| oe.is_forward() != face.is_reversed())
}

/// The span of `circle` that [`make_end_arc`] gives the arc between `pa` and
/// `pb` on it: whether it starts at `pa`, its start parameter and its sweep.
/// Of the two arcs between them it is the one whose midpoint is nearer
/// `v_pt`.
pub(crate) fn end_arc_span(
    circle: &Circle3D,
    pa: Point3,
    pb: Point3,
    v_pt: Point3,
) -> (bool, f64, f64) {
    use remus_math::traits::ParametricCurve;
    const TAU: f64 = std::f64::consts::TAU;

    let span = |from: Point3, to: Point3| -> (f64, f64) {
        let a0 = circle.project(from);
        let delta = (circle.project(to) - a0).rem_euclid(TAU);
        (a0, if delta < 1e-12 { TAU } else { delta })
    };
    let mid_of = |from: Point3, to: Point3| -> Point3 {
        let (a0, delta) = span(from, to);
        ParametricCurve::evaluate(circle, a0 + delta / 2.0)
    };
    let from_a = (mid_of(pa, pb) - v_pt).length() <= (mid_of(pb, pa) - v_pt).length();
    let (start, delta) = if from_a { span(pa, pb) } else { span(pb, pa) };
    (from_a, start, delta)
}

/// Create the circular end-arc edge of a straight-spine fillet, ordered so
/// the CCW span from the edge's start vertex traces the quarter arc nearest
/// the removed corner vertex `v_pt` (Circle edges sample the CCW span from
/// start to end around the circle normal).
pub(crate) fn make_end_arc(
    topo: &mut Topology,
    c_a: VertexId,
    c_b: VertexId,
    center: Point3,
    axis: Vec3,
    radius: f64,
    v_pt: Point3,
) -> Result<Option<EdgeId>, BlendError> {
    let pa = topo.vertex(c_a)?.point();
    let pb = topo.vertex(c_b)?.point();
    let Ok(circle) = Circle3D::new(center, axis, radius) else {
        return Ok(None);
    };
    let (from_a, start_parameter, delta) = end_arc_span(&circle, pa, pb, v_pt);
    let (start, end) = if from_a { (c_a, c_b) } else { (c_b, c_a) };
    let edge = add_certified_curve_edge(
        topo,
        start,
        end,
        EdgeCurve::Circle(circle),
        (start_parameter, start_parameter + delta),
    )?;
    Ok(Some(edge))
}

/// Close one spine end of a straight-edge fillet against the surrounding
/// faces.
///
/// After the two side faces are trimmed, the corner vertex `v_id` survives
/// only in the wires of end faces. Two configurations occur:
///
/// - **Cap trim**: one wire holds both sub-edges `c → v → c'` (a
///   perpendicular cap face, e.g. the bottom of a plate). The pair is
///   replaced by the end arc, in a copy of the cap when the input body still
///   uses it.
/// - **Corner patch**: the sub-edges live in two different wires (coplanar
///   neighbor faces continuing past the spine end, e.g. a wall seated on the
///   plate). A new planar patch face `arc → sub → v → sub` is created,
///   reusing the existing sub-edges so the shell stays manifold. Its outward
///   normal is `cap_normal` up to sign: into the removed corner column for a
///   convex fillet, out of the added sliver for a concave one.
///
/// Returns a newly created patch face, if any. Logs and returns `Ok(None)`
/// without mutation when neither pattern matches.
#[allow(clippy::too_many_lines)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn stitch_end(
    topo: &mut Topology,
    spine_edges: &[EdgeId],
    v_id: VertexId,
    arc: EdgeId,
    arc_blend_from: VertexId,
    c1: VertexId,
    c2: VertexId,
    cap_normal: Vec3,
    live: &HashSet<WireId>,
    edit: &mut BodyEdit<'_>,
) -> Result<Option<FaceId>, BlendError> {
    // --- Case A: a wire runs c → … → v → … → c' through the spine end. ---
    // A concave-notch contact splits the corner edge, so the cap may reach
    // the arc endpoints over up to four consecutive edges. Only live
    // face-boundary wires are eligible, or a stale wire presenting the same
    // corner run would win the arena-order race and swallow the arc. The run
    // must also lie in the arc's own plane, or wall wires passing through the
    // same vertices win the same race and corrupt the wall.
    // Keep the old arena traversal order: Case A chooses the first match;
    // Case B retains the last matching sub-edge. Hash-set iteration would
    // change those choices. Neither search should visit unrelated wires.
    let mut wire_ids: Vec<_> = live.iter().copied().collect();
    wire_ids.compact_sort_unstable_by_key(|wire| wire.index());
    let mut case_a: Option<(remus_topology::wire::WireId, Vec<usize>, VertexId, VertexId)> = None;
    'outer: for &wid in &wire_ids {
        #[cfg(test)]
        crate::body_edit::lookup_work::wire();
        let wire = topo.wire(wid)?;
        let oes = wire.edges();
        if oes
            .iter()
            .any(|oe| spine_edges.contains(&oe.edge()) || oe.edge() == arc)
        {
            continue;
        }
        if !wire_in_arc_plane(topo, oes, arc, cap_normal)? {
            continue;
        }
        let n = oes.len();
        if n < 2 {
            continue;
        }
        for start in 0..n {
            // The run must be a head-to-tail chain; collect at most four
            // edges so a full-wire match can never consume the whole loop.
            // (Four covers two stacked split corners; the pinned concave
            // notch needs three.)
            let mut run: Vec<usize> = vec![start];
            while run.len() < 4 {
                let next = (start + run.len()) % n;
                let prev = (start + run.len() - 1) % n;
                let e_prev = topo.edge(oes[prev].edge())?;
                let e_next = topo.edge(oes[next].edge())?;
                if oes[prev].oriented_end(e_prev) != oes[next].oriented_start(e_next) {
                    break;
                }
                // Interior joints must be genuine corners, not the arc's own
                // endpoints (which would fold the wire back on itself). The
                // path's end vertex is `va`/`vb` by construction and is
                // checked below.
                let joint = oes[prev].oriented_end(e_prev);
                if run.len() > 1 && (joint == c1 || joint == c2) {
                    break;
                }
                run.push(next);
                // Stop at the first spine-end vertex: the run must pass
                // through `v_id`, not merely start near it.
                if joint == v_id {
                    break;
                }
            }
            if run.len() < 2 || run.len() >= n {
                continue;
            }
            let first_edge = topo.edge(oes[run[0]].edge())?;
            let last_edge = topo.edge(oes[run[run.len() - 1]].edge())?;
            let path_start = oes[run[0]].oriented_start(first_edge);
            let path_end = oes[run[run.len() - 1]].oriented_end(last_edge);
            if !((path_start == c1 && path_end == c2) || (path_start == c2 && path_end == c1)) {
                continue;
            }
            if !run.iter().any(|&pos| {
                let edge = topo.edge(oes[pos].edge());
                let Ok(edge) = edge else { return false };
                oes[pos].oriented_start(edge) == v_id || oes[pos].oriented_end(edge) == v_id
            }) {
                continue;
            }
            // Every consumed edge must be straight: a curved wall or an
            // already-stitched arc is not a sharp corner awaiting closure.
            let mut all_straight = true;
            for &pos in &run {
                let Ok(edge) = topo.edge(oes[pos].edge()) else {
                    all_straight = false;
                    break;
                };
                if !matches!(edge.curve(), EdgeCurve::Line) {
                    all_straight = false;
                    break;
                }
            }
            if !all_straight {
                continue;
            }
            let xa = path_start;
            let yb = path_end;
            case_a = Some((wid, run, xa, yb));
            break 'outer;
        }
    }

    if let Some((wid, run, xa, _yb)) = case_a {
        let arc_forward = topo.edge(arc)?.start() == xa;
        let oes = topo.wire(wid)?.edges().to_vec();
        let in_run = |pos: usize| run.contains(&pos);
        let mut new_edges = Vec::with_capacity(oes.len() - run.len() + 1);
        for (pos, oe) in oes.iter().enumerate() {
            if pos == run[0] {
                new_edges.push(OrientedEdge::new(arc, arc_forward));
            } else if !in_run(pos) {
                new_edges.push(*oe);
            }
        }
        let replacement = Wire::new(new_edges, true)?;
        edit.rewrite_wires(topo, None, |id, _| {
            Ok((id == wid).then(|| replacement.clone()))
        })?;
        return Ok(None);
    }

    // --- Case B: the sub-edges live in two separate live wires. ---
    let mut sub1: Option<EdgeId> = None;
    let mut sub2: Option<EdgeId> = None;
    for &wid in &wire_ids {
        #[cfg(test)]
        crate::body_edit::lookup_work::wire();
        let wire = topo.wire(wid)?;
        let oes = wire.edges();
        if oes
            .iter()
            .any(|oe| spine_edges.contains(&oe.edge()) || oe.edge() == arc)
        {
            continue;
        }
        for oe in oes {
            let e = topo.edge(oe.edge())?;
            let ends = (e.start(), e.end());
            if ends == (v_id, c1) || ends == (c1, v_id) {
                sub1 = Some(oe.edge());
            } else if ends == (v_id, c2) || ends == (c2, v_id) {
                sub2 = Some(oe.edge());
            }
        }
    }
    let (Some(sub1), Some(sub2)) = (sub1, sub2) else {
        log::warn!("fillet end stitch: no cap pattern found at spine end vertex {v_id:?}");
        return Ok(None);
    };

    // The patch stands in the arc's plane, so it ends the body only where the
    // neighbours run on along the spine or a wall stands in that plane. A
    // wall across the spine at any other angle cuts the blend itself; the
    // patch would stop it square, short of that wall or past it.
    if let Some(face) = wall_across_end(topo, edit, v_id, [c1, c2], cap_normal)? {
        return Err(BlendError::TrimmingFailure { face });
    }

    // Traverse the arc opposite to the blend face; then chain through v_id.
    let cap_from = if arc_blend_from == c1 { c2 } else { c1 };
    let cap_to = if cap_from == c1 { c2 } else { c1 };
    let arc_e = topo.edge(arc)?;
    let arc_forward = arc_e.start() == cap_from;

    let (first_sub, second_sub) = if cap_to == c1 {
        (sub1, sub2)
    } else {
        (sub2, sub1)
    };
    let fs = topo.edge(first_sub)?;
    let first_forward = fs.start() == cap_to && fs.end() == v_id;
    let ss = topo.edge(second_sub)?;
    let second_forward = ss.start() == v_id && ss.end() == cap_from;

    let wire = Wire::new(
        vec![
            OrientedEdge::new(arc, arc_forward),
            OrientedEdge::new(first_sub, first_forward),
            OrientedEdge::new(second_sub, second_forward),
        ],
        true,
    )?;
    let wire_id = topo.add_wire(wire);
    // The wire's winding is fixed by its neighbours; the plane normal must
    // agree with it. The patch spans the corner triangle `cap_from → cap_to →
    // v`, so its winding decides the sign: a convex end faces into the
    // removed column, a concave end (the added sliver) faces away from it.
    let p_v = topo.vertex(v_id)?.point();
    let p_from = topo.vertex(cap_from)?.point();
    let p_to = topo.vertex(cap_to)?.point();
    let winding = (p_to - p_from).cross(p_v - p_to);
    let cap_normal = if winding.dot(cap_normal) < 0.0 {
        -cap_normal
    } else {
        cap_normal
    };
    let d = cap_normal.dot(Vec3::new(p_v.x(), p_v.y(), p_v.z()));
    let face = Face::new(
        wire_id,
        Vec::new(),
        FaceSurface::Plane {
            normal: cap_normal,
            d,
        },
    );
    Ok(Some(topo.add_face(face)))
}

/// A face of the body at vertex `v_id` that crosses the direction `along`
/// there and does not hold both ends of the blend's end arc. A flat wall
/// square to `along` holds them: a walk may stop a few tolerances short of
/// it, which the patch closes.
fn wall_across_end(
    topo: &Topology,
    edit: &BodyEdit<'_>,
    v_id: VertexId,
    ends: [VertexId; 2],
    along: Vec3,
) -> Result<Option<FaceId>, BlendError> {
    let along = along.normalize()?;
    let corner = topo.vertex(v_id)?.point();
    let ends = [topo.vertex(ends[0])?.point(), topo.vertex(ends[1])?.point()];
    let linear = remus_math::tolerance::Tolerance::new().linear;
    for id in edit.body_faces(topo) {
        let face = topo.face(id)?;
        let mut at_corner = false;
        for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            for oe in topo.wire(wire)?.edges() {
                let edge = topo.edge(oe.edge())?;
                at_corner |= edge.start() == v_id || edge.end() == v_id;
            }
        }
        if !at_corner {
            continue;
        }
        let surface = face.surface();
        let (normal, off): (Vec3, [f64; 2]) = if let FaceSurface::Plane { normal, .. } = surface {
            let normal = normal.normalize()?;
            if normal.cross(along).length() <= 1e-6 {
                // The patch stands in this plane, as near as the walk came.
                continue;
            }
            (normal, ends.map(|p| normal.dot(p - corner).abs()))
        } else {
            let foot = |p| {
                let (u, v) = surface.project_point(p)?;
                Some((surface.normal(u, v), (surface.evaluate(u, v)? - p).length()))
            };
            let (Some((normal, _)), Some((_, a)), Some((_, b))) =
                (foot(corner), foot(ends[0]), foot(ends[1]))
            else {
                continue;
            };
            (normal.normalize()?, [a, b])
        };
        if normal.dot(along).abs() > 1e-6 && off.iter().any(|&off| off > linear) {
            return Ok(Some(id));
        }
    }
    Ok(None)
}

/// The boundary wires of the body under construction: the input solid's face
/// boundaries, each through its current replacement. Anything else — a stale
/// 2D profile wire the extruded solid was built from, or an input face a
/// replacement has superseded — must not compete for an end arc.
pub(crate) fn live_boundary_wires(
    topo: &Topology,
    solid: SolidId,
    replacements: &DetHashMap<FaceId, FaceId>,
) -> HashSet<WireId> {
    let mut set = HashSet::new();
    let solid_faces = remus_topology::explorer::solid_faces(topo, solid).unwrap_or_default();
    for face_id in solid_faces {
        let current = replacements.get(&face_id).copied().unwrap_or(face_id);
        let Ok(current_face) = topo.face(current) else {
            continue;
        };
        set.insert(current_face.outer_wire());
        for &inner in current_face.inner_wires() {
            set.insert(inner);
        }
    }
    set
}

/// Watertight assembly for a finite straight-edge fillet: reuse the
/// trimmer's contact edges as the blend wall's long boundaries, close the
/// two spine ends with exact circular arcs, and stitch those arcs into the
/// surrounding cap faces.
///
/// Returns `Ok(None)` (caller falls back to the detached quad) when the
/// stripe is not a single open line-edge spine or the topology does not
/// match the expected pattern. Only mutates after all applicability checks
/// pass.
#[allow(clippy::too_many_lines)]
#[allow(clippy::similar_names)]
fn stitch_planar_blend(
    topo: &mut Topology,
    solid: SolidId,
    stripe: &Stripe,
    tr1: &trimmer::TrimResult,
    tr2: &trimmer::TrimResult,
    edit: &mut BodyEdit<'_>,
) -> Result<Option<Vec<FaceId>>, BlendError> {
    // A straight run: every edge on the chain is a line, and the chain is an
    // open path so it has two free ends to close against. A single edge is
    // the degenerate case of this.
    let spine_edges = stripe.spine.edges();
    if spine_edges.is_empty() {
        return Ok(None);
    }
    let mut ends: std::collections::HashMap<VertexId, usize> = std::collections::HashMap::new();
    for &eid in spine_edges {
        let e = topo.edge(eid)?;
        if e.start() == e.end() || !matches!(e.curve(), EdgeCurve::Line) {
            return Ok(None);
        }
        *ends.entry(e.start()).or_insert(0) += 1;
        *ends.entry(e.end()).or_insert(0) += 1;
    }
    if ends.values().filter(|count| **count == 1).count() != 2 {
        // A closed ridgeline has no free end; that is the closed-rim path.
        return Ok(None);
    }
    // Take the ends from the ordered chain rather than from the incidence
    // map, whose iteration order is not stable — `v0`/`v1` set the spine
    // direction, and flipping it between runs would flip the end arcs with it.
    let first = topo.edge(spine_edges[0])?;
    let (v0, v1) = if spine_edges.len() == 1 {
        (first.start(), first.end())
    } else {
        let second = topo.edge(spine_edges[1])?;
        let joins_second = [second.start(), second.end()];
        let v0 = if joins_second.contains(&first.start()) {
            first.end()
        } else {
            first.start()
        };
        let last = topo.edge(spine_edges[spine_edges.len() - 1])?;
        let prev = topo.edge(spine_edges[spine_edges.len() - 2])?;
        let joins_prev = [prev.start(), prev.end()];
        let v1 = if joins_prev.contains(&last.start()) {
            last.end()
        } else {
            last.start()
        };
        (v0, v1)
    };
    let (Some(ce1), Some(ce2)) = (tr1.contact_edge, tr2.contact_edge) else {
        return Ok(None);
    };
    if stripe.sections.is_empty() {
        return Ok(None);
    }

    let p0 = topo.vertex(v0)?.point();
    let p1 = topo.vertex(v1)?.point();
    let Ok(dir) = (p1 - p0).normalize() else {
        return Ok(None);
    };

    // Classify each contact-edge endpoint to a spine end by axial position.
    let classify = |topo: &Topology, ce: EdgeId| -> Result<[VertexId; 2], BlendError> {
        let e = topo.edge(ce)?;
        let (s, t) = (e.start(), e.end());
        let ps = topo.vertex(s)?.point();
        let pt = topo.vertex(t)?.point();
        Ok(if dir.dot(ps - p0) <= dir.dot(pt - p0) {
            [s, t]
        } else {
            [t, s]
        })
    };
    let c1 = classify(topo, ce1)?;
    let c2 = classify(topo, ce2)?;
    if c1[0] == c2[0] || c1[1] == c2[1] {
        return Ok(None);
    }

    // Pick the walker section nearest each spine end for the arc centers.
    let (Some(sec_first), Some(sec_last)) = (stripe.sections.first(), stripe.sections.last())
    else {
        return Ok(None);
    };
    let (sec0, sec1) =
        if (dir.dot(sec_first.center - p0)).abs() <= (dir.dot(sec_last.center - p0)).abs() {
            (sec_first, sec_last)
        } else {
            (sec_last, sec_first)
        };

    // Blend wall traverses each contact edge opposite to its trimmed face.
    let f1_now = edit
        .replacements()
        .get(&stripe.face1)
        .copied()
        .unwrap_or(tr1.trimmed_face);
    let f2_now = edit
        .replacements()
        .get(&stripe.face2)
        .copied()
        .unwrap_or(tr2.trimmed_face);
    let (Some(f1_fwd), Some(f2_fwd)) = (
        wire_traversal_of(topo, f1_now, ce1),
        wire_traversal_of(topo, f2_now, ce2),
    ) else {
        return Ok(None);
    };

    let ce1_e = topo.edge(ce1)?;
    let ce2_e = topo.edge(ce2)?;
    let ce1_pair = (ce1_e.start(), ce1_e.end());
    let ce2_pair = (ce2_e.start(), ce2_e.end());
    // Traversal start/end of ce1 in the blend wire.
    let (b1_from, b1_to) = if f1_fwd {
        (ce1_pair.1, ce1_pair.0)
    } else {
        ce1_pair
    };
    let (b2_from, b2_to) = if f2_fwd {
        (ce2_pair.1, ce2_pair.0)
    } else {
        ce2_pair
    };
    // The loop ce1 → arc → ce2 → arc must alternate ends: after traversing
    // ce1 to its end-k vertex, ce2 must start from ITS end-k vertex.
    let end_of = |v: VertexId| -> Option<usize> {
        if v == c1[0] || v == c2[0] {
            Some(0)
        } else if v == c1[1] || v == c2[1] {
            Some(1)
        } else {
            None
        }
    };
    let (Some(k1), Some(k2)) = (end_of(b1_to), end_of(b2_from)) else {
        return Ok(None);
    };
    if k1 != k2 {
        // The two trimmed faces traverse their contact edges in a pattern
        // that cannot close a quad loop; leave to the fallback.
        log::warn!("fillet stitch: contact edge traversals do not alternate; skipping");
        return Ok(None);
    }

    // Arcs at both ends (created before any wire mutation).
    let radius0 = sec0.radius;
    let radius1 = sec1.radius;
    let Some(arc_at_k1) = make_end_arc(
        topo,
        b1_to,
        b2_from,
        if k1 == 0 { sec0.center } else { sec1.center },
        dir,
        if k1 == 0 { radius0 } else { radius1 },
        if k1 == 0 { p0 } else { p1 },
    )?
    else {
        return Ok(None);
    };
    let Some(arc_at_other) = make_end_arc(
        topo,
        b2_to,
        b1_from,
        if k1 == 0 { sec1.center } else { sec0.center },
        dir,
        if k1 == 0 { radius1 } else { radius0 },
        if k1 == 0 { p1 } else { p0 },
    )?
    else {
        return Ok(None);
    };

    // Blend wall wire: ce1, arc, ce2, arc. The contacts run opposite to
    // their trimmed walls so that, with an unreversed face, every shared
    // flank opposes exactly.
    let fwd_between = |topo: &Topology, e: EdgeId, from: VertexId| -> Result<bool, BlendError> {
        Ok(topo.edge(e)?.start() == from)
    };
    let mut loop_edges = vec![
        OrientedEdge::new(ce1, !f1_fwd),
        OrientedEdge::new(arc_at_k1, fwd_between(topo, arc_at_k1, b1_to)?),
        OrientedEdge::new(ce2, !f2_fwd),
        OrientedEdge::new(arc_at_other, fwd_between(topo, arc_at_other, b2_to)?),
    ];

    // Orient the blend wall: outward is radially away from the ball center
    // for a convex edge, toward it for a concave edge. Read the side faces
    // from the trimmed replacements (the current arena state), not the
    // stripe's pre-trim face ids.
    //
    // The side face's normal is read AT the section's contact: a plane's is
    // the same everywhere, but `normal(0, 0)` on a cylinder is the normal at
    // its parameter origin, which can face any way relative to the contact.
    // On a cylinder standing against a wall it pointed along the wall, read
    // the concave edge as convex, and turned the band inside out.
    let secm = &stripe.sections[stripe.sections.len() / 2];
    let f1_trimmed = topo.face(f1_now)?;
    let n1_stored = match f1_trimmed.surface() {
        FaceSurface::Plane { normal, .. } => *normal,
        surface => match surface.project_point(secm.p1) {
            Some((u, v)) => surface.normal(u, v),
            None => return Ok(None),
        },
    };
    let n1_out = if f1_trimmed.is_reversed() {
        -n1_stored
    } else {
        n1_stored
    };
    let convex = n1_out.dot(secm.center - secm.p1) < 0.0;
    let Ok(radial) = (secm.p1 - secm.center).normalize() else {
        return Ok(None);
    };
    let desired = if convex { radial } else { -radial };
    let reversed = match stripe.surface.project_point(secm.p1) {
        Some((u, v)) => stripe.surface.normal(u, v).dot(desired) < 0.0,
        None => false,
    };

    // A reversed face flips every effective use: the loop above only
    // opposes the walls when the face stays unreversed. Fully reverse the
    // loop (order + flags) instead of just setting the flag, so the shared
    // flanks still oppose exactly while the geometric normal points
    // outward. A bare flag flip without rewinding keeps the patch but
    // agrees with the walls on every flank (a non-orientable shell that
    // still validates closed); rewinding without the flag would integrate
    // the complement patch.
    if reversed {
        loop_edges = loop_edges
            .iter()
            .rev()
            .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
            .collect();
    }
    let wire = Wire::new(loop_edges, true)?;
    let wire_id = topo.add_wire(wire);

    let mut blend_face = Face::new(wire_id, Vec::new(), stripe.surface.clone());
    blend_face.set_reversed(reversed);
    let blend_face_id = topo.add_face(blend_face);

    let mut faces = vec![blend_face_id];

    // Close both spine ends. Arc endpoints at end k: c1[k] / c2[k]; the
    // blend traverses arc_at_k1 from b1_to, and arc_at_other from b2_to.
    let ends = [
        (
            if k1 == 0 { v0 } else { v1 },
            arc_at_k1,
            b1_to,
            if k1 == 0 { dir } else { -dir },
            k1,
        ),
        (
            if k1 == 0 { v1 } else { v0 },
            arc_at_other,
            b2_to,
            if k1 == 0 { -dir } else { dir },
            1 - k1,
        ),
    ];
    for &(v_end, arc, arc_from, cap_normal, k) in &ends {
        // Recomputed per end: closing the first end can replace a cap.
        let live = live_boundary_wires(topo, solid, edit.replacements());
        if let Some(patch) = stitch_end(
            topo,
            spine_edges,
            v_end,
            arc,
            arc_from,
            c1[k],
            c2[k],
            cap_normal,
            &live,
            edit,
        )? {
            faces.push(patch);
        }
    }

    Ok(Some(faces))
}

/// Geometry of a full-revolution rim fillet (a closed circular edge between a
/// planar cap and an axisymmetric wall), recovered from a stripe whose blend
/// surface is a torus.
struct ClosedRimInfo {
    /// The planar cap face.
    plane_face: FaceId,
    /// The axisymmetric wall face (`Cylinder` or `Cone`).
    wall_face: FaceId,
    /// The original rim on the wall, to be replaced by the wall-contact
    /// circle: one closed circle edge, or a closed run of its arcs.
    rim: RimRun,
    /// The rim vertex the wall's seam meets, which the contact circles are
    /// seamed on.
    anchor: VertexId,
    /// Whether the rim is one of the cap's INNER loops (a hole drilled through
    /// a plate) rather than its outer boundary (a bounded disc cap).
    ///
    /// The two differ in which way the setback runs. On a disc cap the contact
    /// circle shrinks the outer boundary to `r_c − r`; on a hole rim it grows
    /// the inner loop to `r_c + r`, replacing that loop and leaving the outer
    /// wire and the cap's other holes alone.
    rim_is_inner: bool,
    /// Whether the rim is convex (the fillet removes material) rather than
    /// concave (it fills the re-entrant corner).
    convex: bool,
    /// Contact circle on the plate (radius `r_c ∓ r`), in the plane.
    plate_circle: Circle3D,
    /// Contact circle on the wall (radius `r_c` for a cylinder), one fillet
    /// radius along the axis from the plate.
    wall_circle: Circle3D,
}

/// A closed circular ridge shared directly by two curved analytic supports.
///
/// Both neighbours are periodic walls, so each contact circle replaces the
/// original rim in one wall; the blend band then shares those two circles.
struct ClosedQuadricRimInfo {
    faces: [FaceId; 2],
    rim_edge: EdgeId,
    contacts: [Circle3D; 2],
}

fn qualified_closed_curved_pair(first: &FaceSurface, second: &FaceSurface) -> bool {
    match first {
        FaceSurface::Cylinder(_) => matches!(
            second,
            FaceSurface::Cylinder(_) | FaceSurface::Cone(_) | FaceSurface::Sphere(_)
        ),
        FaceSurface::Cone(_) => {
            matches!(second, FaceSurface::Cylinder(_) | FaceSurface::Cone(_))
        }
        FaceSurface::Sphere(_) => matches!(second, FaceSurface::Cylinder(_)),
        // A planar cap on a NURBS tube closed round the rim (the end of an
        // in-place helical sweep of a circle), in either order.
        FaceSurface::Plane { .. } => closed_nurbs_tube(second),
        FaceSurface::Nurbs(_) => {
            closed_nurbs_tube(first) && matches!(second, FaceSurface::Plane { .. })
        }
        FaceSurface::Torus(_) => false,
    }
}

/// A NURBS support closed in `u`, seamed along its own `u` boundary.
fn closed_nurbs_tube(surface: &FaceSurface) -> bool {
    matches!(surface, FaceSurface::Nurbs(nurbs) if nurbs.is_periodic_u())
}

fn closed_quadric_rim_info(
    topo: &Topology,
    stripe: &Stripe,
) -> Result<Option<ClosedQuadricRimInfo>, BlendError> {
    if !matches!(stripe.surface, FaceSurface::Torus(_))
        || !stripe.spine.is_closed()
        || stripe.spine.edges().len() != 1
    {
        return Ok(None);
    }
    let rim_edge = stripe.spine.edges()[0];
    let edge = topo.edge(rim_edge)?;
    let EdgeCurve::Circle(rim) = edge.curve() else {
        return Ok(None);
    };
    let pair = (
        topo.face(stripe.face1)?.surface(),
        topo.face(stripe.face2)?.surface(),
    );
    if !edge.is_closed() || !qualified_closed_curved_pair(pair.0, pair.1) {
        return Ok(None);
    }
    let Some(section) = stripe.sections.first() else {
        return Ok(None);
    };
    let axis = rim.normal().normalize()?;
    let make_contact = |point: Point3| -> Result<Circle3D, BlendError> {
        let center = project_onto_axis(point, rim.center(), axis);
        let radial = point - center;
        let radius = radial.length();
        if radius <= remus_math::tolerance::Tolerance::new().linear {
            return Err(BlendError::TrimmingFailure { face: stripe.face1 });
        }
        Ok(Circle3D::new_with_ref(
            center,
            rim.normal(),
            radius,
            radial,
        )?)
    };
    let contacts = [make_contact(section.p1)?, make_contact(section.p2)?];
    let tolerance = 20.0
        * remus_math::tolerance::Tolerance::new().linear
        * contacts[0].radius().max(contacts[1].radius()).max(1.0);
    if stripe.sections.iter().any(|candidate| {
        [candidate.p1, candidate.p2]
            .into_iter()
            .zip(&contacts)
            .any(|(point, circle)| {
                let projected = circle.evaluate(circle.project(point));
                (projected - point).length() > tolerance
            })
    }) {
        return Ok(None);
    }
    Ok(Some(ClosedQuadricRimInfo {
        faces: [stripe.face1, stripe.face2],
        rim_edge,
        contacts,
    }))
}

/// Detect a full-revolution rim-fillet stripe and recover its annular geometry.
///
/// Returns `Some` when the blend surface is a torus, the spine is one full
/// circle (a single closed circular edge, or a closed run of arcs of one
/// circle, see [`RimRun`]), and the two adjacent faces are a plane (the disc
/// cap) and a cylinder/cone (the wall). Returns `None` for every other
/// configuration (so the caller uses the normal trim path).
///
/// # Errors
///
/// Returns [`BlendError`] if topology lookups or circle construction fail.
fn closed_rim_info(topo: &Topology, stripe: &Stripe) -> Result<Option<ClosedRimInfo>, BlendError> {
    let requested_radius = match &stripe.surface {
        FaceSurface::Torus(torus) => torus.minor_radius(),
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_) => return Ok(None),
    };

    // The spine must be one full circle: a single closed circular edge, or
    // the arcs a boolean split it into.
    let Some(run) = RimRun::of(topo, stripe.spine.edges())? else {
        return Ok(None);
    };
    let rim_edge = run.first();
    let rim_normal = run.circle.normal();

    // One side is the plane (cap), the other the cylinder/cone wall.
    let s1 = topo.face(stripe.face1)?.surface().clone();
    let s2 = topo.face(stripe.face2)?.surface().clone();
    let (plane_face, wall_face) = match (&s1, &s2) {
        (FaceSurface::Plane { .. }, FaceSurface::Cylinder(_) | FaceSurface::Cone(_)) => {
            (stripe.face1, stripe.face2)
        }
        (FaceSurface::Cylinder(_) | FaceSurface::Cone(_), FaceSurface::Plane { .. }) => {
            (stripe.face2, stripe.face1)
        }
        (
            FaceSurface::Plane { .. },
            FaceSurface::Plane { .. }
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_),
        )
        | (
            FaceSurface::Cylinder(_) | FaceSurface::Cone(_),
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_),
        )
        | (
            FaceSurface::Sphere(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_),
            FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_),
        ) => return Ok(None),
    };
    if !run.rebuilds_on(topo, wall_face)? {
        return Ok(None);
    }

    // The annular rebuild replaces exactly one of the cap's loops with the
    // plate-contact circle, so it applies whenever some loop is precisely this
    // rim and nothing else.
    //
    //   * the OUTER wire — a bounded disc cap, e.g. a primitive cylinder's end
    //     face. The cap may still carry holes (a drilled flange's rim cap is an
    //     annulus with a central opening and bolt holes) and those are
    //     preserved verbatim by the rebuild.
    //   * an INNER wire — a hole drilled through a plate. Here the rim IS a
    //     hole, so the rebuild swaps that one loop and leaves the outer wire
    //     and the cap's other holes untouched.
    //
    // Anything else falls back to the normal trim path.
    let rim_is_inner = {
        let cap = topo.face(plane_face)?;
        let is_lone_rim = |wid| run.is_lone_loop(topo, wid);
        if is_lone_rim(cap.outer_wire())? {
            false
        } else if cap.inner_wires().iter().try_fold(false, |acc, &wid| {
            Ok::<_, BlendError>(acc || is_lone_rim(wid)?)
        })? {
            true
        } else {
            return Ok(None);
        }
    };

    // The plane-side contact curve is the one whose face is the plane.
    let (plate_contact, wall_contact) = if plane_face == stripe.face1 {
        (&stripe.contact1, &stripe.contact2)
    } else {
        (&stripe.contact2, &stripe.contact1)
    };

    // Recover the wall axis line from the wall surface.
    let wall_surf = topo.face(wall_face)?.surface().clone();
    let (axis, axis_origin) = match &wall_surf {
        FaceSurface::Cylinder(c) => (c.axis(), c.origin()),
        FaceSurface::Cone(c) => (c.axis(), c.apex()),
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => return Ok(None),
    };

    // Each contact is a full circle perpendicular to the axis; recover its
    // centre (foot on the axis line) and radius (radial distance) from one
    // sampled point.
    let (pt0, _) = plate_contact.domain();
    let plate_pt = plate_contact.evaluate(pt0);
    let plate_center = project_onto_axis(plate_pt, axis_origin, axis);
    let plate_radius = radial_distance(plate_pt, axis_origin, axis);

    let (wt0, _) = wall_contact.domain();
    let wall_pt = wall_contact.evaluate(wt0);
    let wall_center = project_onto_axis(wall_pt, axis_origin, axis);
    let wall_radius = radial_distance(wall_pt, axis_origin, axis);

    // Pin both contact circles' `evaluate(0)` to the ray the rim's own seam
    // vertex sits on. The rebuild shortens the wall by swapping the rim circle
    // for the wall-contact circle and re-pointing the wall's seam edge at the
    // new circle's seam vertex — while keeping the seam's CURVE. A circle built
    // without a reference direction puts its seam wherever `Frame3::from_normal`
    // happens to land (for an axis of `+z`, a quarter turn away), so the seam
    // line was re-pointed at a vertex a quarter turn from where it starts: a
    // straight chord through the inside of the wall, an edge of the wall face
    // that is not on the wall surface. It survives every topological check —
    // the shell closes, nothing is free or non-manifold, and the tessellator
    // and volume integrator both work from the surface rather than that edge —
    // but any consumer that reads the wire as the face's real boundary sees a
    // face a fraction of its true size. `mass_properties` does, and reported
    // half the volume of a rim-filleted cylinder.
    //
    // A rim split into arcs is seamed at the vertex the wall's seam meets, the
    // one rim vertex any other wall edge touches; the rest disappear with the
    // arcs.
    let anchor = if run.edges.len() == 1 {
        topo.edge(rim_edge)?.start()
    } else {
        let Some(wire) = rim_wire(topo, wall_face, &run)? else {
            return Ok(None);
        };
        match run.wall_block(topo, topo.wire(wire)?.edges())? {
            Some(anchor) => anchor,
            None => return Ok(None),
        }
    };
    let seam_dir = {
        let v = topo.vertex(anchor)?.point() - axis_origin;
        v - axis * axis.dot(v)
    };
    // Keep the source rim's parameter direction. The cap and wall retain the
    // source edge-use flags, so rebuilding around the unsigned wall axis can
    // silently reverse a bore loop whose source circle uses the opposite axis.
    let plate_circle = Circle3D::new_with_ref(plate_center, rim_normal, plate_radius, seam_dir)?;
    let wall_circle = Circle3D::new_with_ref(wall_center, rim_normal, wall_radius, seam_dir)?;

    // When the contact moves INTO the wall, the rebuild shortens the wall to
    // meet it — and can only do that with material the wall HAS. On a 6 mm
    // plate an R9 hole-rim fillet puts the contact 3 mm below the underside,
    // and the rebuild emits it happily: the shell still closes, no edge is
    // free, and the tessellation is still watertight, because every one of
    // those checks is topological. Only the wall's own axial extent says the
    // geometry is nonsense.
    //
    // A concave rim blend moves the contact the other way and EXTENDS the wall
    // instead — a cone's base rim flares into a foot below its own base plane,
    // which is legitimate and has no such bound. That case shows up as the wall
    // having no extent at all in the setback direction, and is left alone.
    {
        let setback = axis.dot(wall_center - plate_center);
        let (s_min, s_max) = face_axial_range(topo, wall_face, plate_center, axis)?;
        // The rim sits at s = 0 (the cap's plane); `available` is how far the
        // wall reaches from there in the direction the contact moved.
        let extent = if setback >= 0.0 { s_max } else { -s_min };
        // The extent alone admits a contact below where the wall is exposed
        // on part of the turn; the band the setback removes must be wall all
        // the way round.
        let obstruction =
            wall_band_obstruction(topo, wall_face, &run.edges, plate_center, axis, setback)?;
        let shortening = obstruction.is_some() || extent > 1e-9 * (1.0 + setback.abs());
        let available = obstruction.map_or(extent, |reach| extent.min(reach));
        if shortening && setback.abs() >= available {
            // Report the achievable fillet radius, not the axial setback: they
            // coincide for a cylinder and differ by the generator slope on a
            // cone.
            let radius = match &stripe.surface {
                FaceSurface::Torus(t) => t.minor_radius(),
                FaceSurface::Plane { .. }
                | FaceSurface::Nurbs(_)
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_) => setback.abs(),
            };
            let scale = if setback.abs() > 0.0 {
                available / setback.abs()
            } else {
                0.0
            };
            return Err(BlendError::CliffEncountered {
                edge: rim_edge,
                face: wall_face,
                requested_radius: radius,
                available_radius: (radius * scale).max(0.0),
                margin_only: false,
            });
        }
    }

    // The cap's other loops survive the rebuild unchanged, which is only
    // correct if the moved contact circle still clears every one of them. A
    // radius that reaches past one would need the fillet and that loop to merge
    // into a single surface — real geometry this rebuild cannot express — and
    // the resulting cap wire would cross its own boundary while still passing
    // the closed-shell and Euler checks, i.e. ship as a self-intersecting body.
    //
    // Which loops are obstacles, and on which side, follows from the direction
    // the contact moved:
    //
    //   * disc cap (rim is the outer wire): the boundary SHRINKS to `r_c − r`,
    //     so the cap's holes must all stay inside it.
    //   * hole rim (rim is an inner wire): the loop GROWS to `r_c + r`, so the
    //     outer wire and every other hole must stay outside it.
    {
        let cap = topo.face(plane_face)?;
        let others: Vec<WireId> = if rim_is_inner {
            std::iter::once(cap.outer_wire())
                .chain(cap.inner_wires().iter().copied())
                .filter(|&wid| {
                    topo.wire(wid)
                        .is_ok_and(|w| w.edges().first().is_none_or(|oe| !run.contains(oe.edge())))
                })
                .collect()
        } else {
            cap.inner_wires().to_vec()
        };
        for wid in others {
            let clearance = wire_radial_extremum(topo, wid, axis_origin, axis, rim_is_inner)?;
            let collides = if rim_is_inner {
                clearance <= plate_radius
            } else {
                clearance >= plate_radius
            };
            if !collides {
                continue;
            }
            if rim_is_inner {
                // The cause is genuinely the radius: the same rim rounds fine
                // below the clearance, so say so with the achievable maximum
                // rather than failing as a trimming problem.
                return Err(BlendError::CliffEncountered {
                    edge: rim_edge,
                    face: plane_face,
                    requested_radius,
                    available_radius: (clearance - wall_radius).max(0.0),
                    margin_only: false,
                });
            }
            // The shrinking-disc direction keeps its established behaviour:
            // defer to the trim path rather than change how existing shapes
            // report.
            return Ok(None);
        }
    }

    // Keep the analytic arm's convexity fact for assembly. The rim-loop
    // position plus the wall's reversed flag reproduces the
    // `plane_cylinder_fillet` / `plane_cone_fillet` bounded/material table
    // exactly: a rim on the plate's outer loop is a bounded cap (convex when
    // the wall carries material inside), one on an inner loop is a hole or
    // a boss foot (convex when the wall is a reversed hole wall, such as a
    // countersink).
    let wall_reversed = topo.face(wall_face)?.is_reversed();
    let convex = rim_is_inner == wall_reversed;

    Ok(Some(ClosedRimInfo {
        plane_face,
        wall_face,
        rim: run,
        anchor,
        rim_is_inner,
        convex,
        plate_circle,
        wall_circle,
    }))
}

/// The exact minor-circle seam of a closed-rim torus band, from the plate
/// contact to the wall contact. A straight chord is not on the torus and
/// makes paired rim fillets lose volume during surface integration. The
/// circle normal comes from the ordered contact vectors, so the edge follows
/// the short blend arc from plate to wall.
fn add_torus_seam(
    topo: &mut Topology,
    torus: &ToroidalSurface,
    plate_v: VertexId,
    wall_v: VertexId,
    plate_point: Point3,
    wall_point: Point3,
) -> Result<EdgeId, BlendError> {
    let axis = torus.z_axis();
    let radial = wall_point - torus.center();
    let radial = (radial - axis * axis.dot(radial)).normalize()?;
    let seam_center = torus.center() + radial * torus.major_radius();
    let seam_normal = (plate_point - seam_center)
        .cross(wall_point - seam_center)
        .normalize()?;
    let seam_circle = Circle3D::new_with_ref(
        seam_center,
        seam_normal,
        torus.minor_radius(),
        plate_point - seam_center,
    )?;
    let seam_end = seam_circle
        .project(wall_point)
        .rem_euclid(std::f64::consts::TAU);
    add_certified_curve_edge(
        topo,
        plate_v,
        wall_v,
        EdgeCurve::Circle(seam_circle),
        (0.0, seam_end),
    )
}

/// Assemble a full-revolution rim fillet: rebuild the disc cap bounded by the
/// plate-contact circle, shorten the wall to the wall-contact circle, and emit
/// the toroidal band between them. The cap and wall edges are shared with the
/// band so the result is watertight.
///
/// Updates `face_replacements` for the cap and wall (so a later stripe sees the
/// shortened wall). Returns the new toroidal band face.
///
/// # Errors
///
/// Returns [`BlendError`] if topology lookups or wire/face construction fail.
fn assemble_closed_rim(
    topo: &mut Topology,
    stripe: &Stripe,
    rim: &ClosedRimInfo,
    face_replacements: &mut DetHashMap<FaceId, FaceId>,
) -> Result<FaceId, BlendError> {
    const TOL: f64 = 1e-7;

    // Snapshot the cap and wall (resolving any prior replacement) before
    // mutating the arena.
    let plane_surf = topo.face(rim.plane_face)?.surface().clone();
    let plane_reversed = topo.face(rim.plane_face)?.is_reversed();

    let current_wall = face_replacements
        .get(&rim.wall_face)
        .copied()
        .unwrap_or(rim.wall_face);
    let wall_reversed = topo.face(current_wall)?.is_reversed();

    let torus = match &stripe.surface {
        FaceSurface::Torus(t) => t.clone(),
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_) => {
            return Err(BlendError::TrimmingFailure {
                face: rim.wall_face,
            });
        }
    };

    // `closed_rim_info` measured the setback against the wall as it was; by the
    // time this runs, an earlier rim on the SAME wall may already have eaten
    // into it. Two R2 fillets on the two rims of a 3 mm bore each pass on their
    // own and together invert the wall, so re-measure what is actually left.
    {
        let ax = torus.z_axis();
        let setback = ax.dot(rim.wall_circle.center() - rim.plate_circle.center());
        let (s_min, s_max) = face_axial_range(topo, current_wall, rim.plate_circle.center(), ax)?;
        let extent = if setback >= 0.0 { s_max } else { -s_min };
        let obstruction = wall_band_obstruction(
            topo,
            current_wall,
            &rim.rim.edges,
            rim.plate_circle.center(),
            ax,
            setback,
        )?;
        let shortening = obstruction.is_some() || extent > 1e-9 * (1.0 + setback.abs());
        let available = obstruction.map_or(extent, |reach| extent.min(reach));
        if shortening && setback.abs() >= available {
            let scale = if setback.abs() > 0.0 {
                available / setback.abs()
            } else {
                0.0
            };
            return Err(BlendError::CliffEncountered {
                edge: rim.rim.first(),
                face: rim.wall_face,
                requested_radius: torus.minor_radius(),
                available_radius: (torus.minor_radius() * scale).max(0.0),
                margin_only: false,
            });
        }
    }

    // An earlier rim on the same wall rebuilds it, but carries this rim's
    // edges and their seam vertex through: the wall must still carry the rim
    // as `closed_rim_info` found it. Checked before anything is allocated.
    let Some(rim_wall_wire) = rim_wire(topo, current_wall, &rim.rim)? else {
        return Err(BlendError::TrimmingFailure {
            face: rim.wall_face,
        });
    };
    if rim.rim.edges.len() > 1
        && rim
            .rim
            .wall_block(topo, topo.wire(rim_wall_wire)?.edges())?
            != Some(rim.anchor)
    {
        return Err(BlendError::TrimmingFailure {
            face: rim.wall_face,
        });
    }
    {
        let wall = topo.face(current_wall)?;
        for wire in std::iter::once(wall.outer_wire()).chain(wall.inner_wires().iter().copied()) {
            refuse_non_line_rim_run_neighbors(
                topo,
                topo.wire(wire)?.edges(),
                &rim.rim.edges,
                rim.anchor,
                rim.wall_face,
            )?;
        }
    }

    // The same for the cap's loops: the contact has to clear them as the rims
    // assembled so far have left them.
    let current_cap = face_replacements
        .get(&rim.plane_face)
        .copied()
        .unwrap_or(rim.plane_face);
    let rim_loop = {
        let cap = topo.face(current_cap)?;
        if rim.rim_is_inner {
            *cap.inner_wires()
                .iter()
                .find(|&&wid| {
                    topo.wire(wid)
                        .is_ok_and(|w| w.edges().iter().any(|oe| oe.edge() == rim.rim.first()))
                })
                .ok_or(BlendError::TrimmingFailure {
                    face: rim.plane_face,
                })?
        } else {
            cap.outer_wire()
        }
    };
    if let Some(reach) = crossed_cap_loop(
        topo,
        current_cap,
        rim_loop,
        (rim.plate_circle.center(), rim.plate_circle.normal()),
        rim.plate_circle.radius(),
        rim.rim_is_inner,
    )? {
        let requested_radius = torus.minor_radius();
        let overlap = (rim.plate_circle.radius() - reach).abs();
        return Err(BlendError::CliffEncountered {
            edge: rim.rim.first(),
            face: rim.plane_face,
            requested_radius,
            available_radius: (requested_radius - overlap).max(0.0),
            margin_only: false,
        });
    }

    // The contacts: two closed contact circles (start == end → degenerate)
    // and the minor-circle seam between them. A rim the fuse split into arcs
    // (left in an inner wire of a unified wall, see `RimRun::rebuilds_on`)
    // must run contiguously round the circle; its contact vertices stand at
    // the anchor's angle, where the wall's seam lands.
    let (plate_edge, wall_edge, wall_v, seam_edge) = if rim.rim.edges.len() > 1 {
        if rim.rim.vertices_from(topo, rim.anchor)?.is_none() {
            return Err(BlendError::TrimmingFailure {
                face: rim.wall_face,
            });
        }
        let (plate_edge, plate_v) =
            add_contact_circle(topo, &rim.rim, rim.anchor, &rim.plate_circle, TOL)?;
        let (wall_edge, wall_v) =
            add_contact_circle(topo, &rim.rim, rim.anchor, &rim.wall_circle, TOL)?;
        let plate_point = topo.vertex(plate_v)?.point();
        let wall_point = topo.vertex(wall_v)?.point();
        let seam = add_torus_seam(topo, &torus, plate_v, wall_v, plate_point, wall_point)?;
        (plate_edge, wall_edge, wall_v, seam)
    } else {
        let plate_point = rim.plate_circle.evaluate(0.0);
        let wall_point = rim.wall_circle.evaluate(0.0);
        let plate_v = topo.add_vertex(Vertex::new(plate_point, TOL));
        let wall_v = topo.add_vertex(Vertex::new(wall_point, TOL));

        // Shared contact-circle edges.
        let plate_edge = add_certified_curve_edge(
            topo,
            plate_v,
            plate_v,
            EdgeCurve::Circle(rim.plate_circle.clone()),
            (0.0, std::f64::consts::TAU),
        )?;
        let wall_edge = add_certified_curve_edge(
            topo,
            wall_v,
            wall_v,
            EdgeCurve::Circle(rim.wall_circle.clone()),
            (0.0, std::f64::consts::TAU),
        )?;
        let seam = add_torus_seam(topo, &torus, plate_v, wall_v, plate_point, wall_point)?;
        (plate_edge, wall_edge, wall_v, seam)
    };

    // --- Rebuild the cap with the rim loop replaced by the plate contact. ---
    // Exactly one of the cap's loops is the rim; that loop becomes the
    // plate-contact circle with the orientation the cap had on the original rim
    // edge, and every other loop is carried through verbatim. Handing the
    // rebuilt face an empty inner-wire list would fill in every hole — a
    // drilled flange's rim cap would lose its bore and bolt openings, and each
    // bore wall would lose the face it pairs with, opening the shell.
    let cap_orig = topo.face(current_cap)?;
    let cap_orig_outer = cap_orig.outer_wire();
    let cap_orig_inner = cap_orig.inner_wires().to_vec();
    // The sense the cap runs round the rim, against the rim circle the
    // contacts were built on: for a single closed edge, its use flag.
    let cap_forward = rim
        .rim
        .wire_sense(topo, topo.wire(rim_loop)?.edges())?
        .unwrap_or(false);
    let contact_wire = Wire::new(vec![OrientedEdge::new(plate_edge, cap_forward)], true)?;
    let contact_wire_id = topo.add_wire(contact_wire);
    let (cap_wire_id, cap_inner) = if rim.rim_is_inner {
        let inner = cap_orig_inner
            .iter()
            .map(|&wid| {
                if wid == rim_loop {
                    contact_wire_id
                } else {
                    wid
                }
            })
            .collect();
        (cap_orig_outer, inner)
    } else {
        (contact_wire_id, cap_orig_inner)
    };
    let mut cap_face = Face::new(cap_wire_id, cap_inner, plane_surf);
    cap_face.set_reversed(plane_reversed);
    let cap_face_id = topo.add_face(cap_face);
    face_replacements.insert(rim.plane_face, cap_face_id);

    // --- Shorten the wall to the wall-contact circle. ---
    // The wall's wire references the rim circle (or the run of arcs it was
    // split into) plus, for the cylinder / cone primitive, a degenerate seam
    // line whose lower endpoint is the rim vertex. Replace the rim with the
    // wall-contact circle, and rebuild any seam edge touching the old rim
    // vertex so its lower endpoint becomes the new wall-circle vertex
    // (otherwise the wire no longer closes — the seam would still start at the
    // old rim height). A seam edge may appear twice in the wall wire (fwd +
    // rev); each distinct edge is rebuilt once so both references share the
    // new edge (otherwise the two copies each become a free edge).
    let (new_wall_face_id, wall_forward) = rebuild_rim_wall(
        topo,
        current_wall,
        &rim.rim,
        rim.anchor,
        (wall_edge, wall_v),
        rim.wall_face,
    )?;
    face_replacements.insert(rim.wall_face, new_wall_face_id);

    // --- Toroidal band between the two contacts. ---
    // For a single closed rim edge, a degenerate-seam wire (plate circle,
    // seam up, wall circle reversed, seam down): the seam runs plate_v →
    // wall_v, so this fixed order always closes (plate_v → plate_v → wall_v →
    // wall_v → plate_v). The shared contact edges are used opposite to the
    // standard-wound cap and wall, keeping the shell manifold.
    let band_reversed = torus_band_needs_reversal(&torus, rim);
    let cap_effective_forward = cap_forward != plane_reversed;
    let wall_effective_forward = wall_forward != wall_reversed;
    let band_plate_forward = cap_effective_forward == band_reversed;
    let band_wall_forward = wall_effective_forward == band_reversed;
    let band_wire = Wire::new(
        vec![
            OrientedEdge::new(plate_edge, band_plate_forward),
            OrientedEdge::new(seam_edge, true),
            OrientedEdge::new(wall_edge, band_wall_forward),
            OrientedEdge::new(seam_edge, false),
        ],
        true,
    )?;
    let mut band_face = Face::new(topo.add_wire(band_wire), Vec::new(), stripe.surface.clone());
    // Orient the band so its outward normal points away from the solid. The
    // solid tessellator orients a torus band's triangles from the surface's
    // intrinsic (u, v) frame, then applies the face `reversed` flag; pick the
    // flag that makes the geometric normal at the band's mid-arc point outward.
    // Outward at a rim fillet points away from the cylinder axis (positive
    // radial) and away from the material along the axis; the torus geometric
    // normal at the mid-arc already has the correct radial sign, so we compare
    // its axial component against the material side.
    //
    // The band must traverse each shared contact circle in the EFFECTIVE
    // sense (is_forward XOR is_reversed) OPPOSITE its other user: the cap
    // holds `plate_edge` at `cap_forward` under `plane_reversed`, the wall
    // holds `wall_edge` at `wall_forward` under `wall_reversed`. Both
    // circles are degenerate (start == end vertex), so the chain closes
    // for any sense choice and the two senses are picked independently. A
    // fixed wire order cannot serve both rims of a cylinder — their caps
    // traverse the shared circles in opposite directions.
    if band_reversed {
        band_face.set_reversed(true);
    }
    let band_face_id = topo.add_face(band_face);

    Ok(band_face_id)
}

/// Replace one closed rim of a periodic cylinder/cone support with a contact
/// circle and retarget the two uses of its seam to the new circle vertex.
pub(crate) fn rebuild_periodic_rim_support(
    topo: &mut Topology,
    face_id: FaceId,
    rim_edge: EdgeId,
    contact_edge: EdgeId,
    contact_vertex: VertexId,
) -> Result<(FaceId, bool, bool), BlendError> {
    let face = topo.face(face_id)?;
    if !matches!(
        face.surface(),
        FaceSurface::Cylinder(_) | FaceSurface::Cone(_)
    ) {
        return Err(BlendError::TrimmingFailure { face: face_id });
    }
    let surface = face.surface().clone();
    let reversed = face.is_reversed();
    let inner_wires = face.inner_wires().to_vec();
    let wire_id = face.outer_wire();
    let oriented = topo.wire(wire_id)?.edges().to_vec();
    let old_vertex = topo.edge(rim_edge)?.start();
    refuse_non_line_rim_neighbors(topo, &oriented, rim_edge, old_vertex, face_id)?;

    let mut rebuilt = HashMap::new();
    let mut new_edges = Vec::with_capacity(oriented.len());
    let mut contact_forward = None;
    for use_ in oriented {
        if use_.edge() == rim_edge {
            contact_forward = Some(use_.is_forward());
            new_edges.push(OrientedEdge::new(contact_edge, use_.is_forward()));
            continue;
        }
        let edge = topo.edge(use_.edge())?;
        let touches_rim = edge.start() == old_vertex || edge.end() == old_vertex;
        if !touches_rim {
            new_edges.push(use_);
            continue;
        }
        let replacement = if let Some(existing) = rebuilt.get(&use_.edge()) {
            *existing
        } else {
            let start = if edge.start() == old_vertex {
                contact_vertex
            } else {
                edge.start()
            };
            let end = if edge.end() == old_vertex {
                contact_vertex
            } else {
                edge.end()
            };
            let replacement = topo.add_edge(Edge::new(start, end, EdgeCurve::Line));
            rebuilt.insert(use_.edge(), replacement);
            replacement
        };
        new_edges.push(OrientedEdge::new(replacement, use_.is_forward()));
    }
    let contact_forward = contact_forward.ok_or(BlendError::TrimmingFailure { face: face_id })?;
    let wire = topo.add_wire(Wire::new(new_edges, true)?);
    let mut face = Face::new(wire, inner_wires, surface);
    face.set_reversed(reversed);
    Ok((topo.add_face(face), contact_forward, reversed))
}

/// Assemble a closed curved-support shoulder whose analytic solver proved an
/// exact toroidal surface of revolution.
fn assemble_closed_quadric_rim(
    topo: &mut Topology,
    stripe: &Stripe,
    rim: &ClosedQuadricRimInfo,
    face_replacements: &mut DetHashMap<FaceId, FaceId>,
) -> Result<FaceId, BlendError> {
    const TOL: f64 = 1e-7;
    let FaceSurface::Torus(torus) = &stripe.surface else {
        return Err(BlendError::TrimmingFailure { face: rim.faces[0] });
    };
    let section = stripe
        .sections
        .first()
        .ok_or(BlendError::TrimmingFailure { face: rim.faces[0] })?;

    let points = [rim.contacts[0].evaluate(0.0), rim.contacts[1].evaluate(0.0)];
    let vertices = [
        topo.add_vertex(Vertex::new(points[0], TOL)),
        topo.add_vertex(Vertex::new(points[1], TOL)),
    ];
    let contacts = [
        add_certified_curve_edge(
            topo,
            vertices[0],
            vertices[0],
            EdgeCurve::Circle(rim.contacts[0].clone()),
            (0.0, std::f64::consts::TAU),
        )?,
        add_certified_curve_edge(
            topo,
            vertices[1],
            vertices[1],
            EdgeCurve::Circle(rim.contacts[1].clone()),
            (0.0, std::f64::consts::TAU),
        )?,
    ];

    let mut rebuilt_faces = [rim.faces[0], rim.faces[1]];
    let mut support_forward = [false; 2];
    let mut support_reversed = [false; 2];
    // The spine's own traversal flag says which way the contact runs along
    // the rim edge; a closed spine may start between vertices.
    let spine_forward = stripe.spine.forward().first().copied().unwrap_or(true);
    for index in 0..2 {
        let current = face_replacements
            .get(&rim.faces[index])
            .copied()
            .unwrap_or(rim.faces[index]);
        let (face, forward, reversed) =
            if matches!(topo.face(current)?.surface(), FaceSurface::Sphere(_)) {
                let (face, forward, reversed, _) = rebuild_closed_walking_support(
                    topo,
                    current,
                    &[rim.rim_edge],
                    contacts[index],
                    vertices[index],
                    spine_forward,
                )?;
                (face, forward, reversed)
            } else {
                rebuild_periodic_rim_support(
                    topo,
                    current,
                    rim.rim_edge,
                    contacts[index],
                    vertices[index],
                )?
            };
        rebuilt_faces[index] = face;
        support_forward[index] = forward;
        support_reversed[index] = reversed;
        face_replacements.insert(rim.faces[index], face);
    }

    // One exact minor-circle arc closes the periodic band seam. Its duplicate
    // reverse use is the second parameter-space branch of that seam.
    let from_center = points[0] - section.center;
    let to_center = points[1] - section.center;
    let seam_normal = from_center.cross(to_center).normalize()?;
    let seam_circle =
        Circle3D::new_with_ref(section.center, seam_normal, section.radius, from_center)?;
    let seam_end = seam_circle
        .project(points[1])
        .rem_euclid(std::f64::consts::TAU);
    if seam_end <= remus_math::tolerance::Tolerance::new().angular {
        return Err(BlendError::TrimmingFailure { face: rim.faces[0] });
    }
    let seam = add_certified_curve_edge(
        topo,
        vertices[0],
        vertices[1],
        EdgeCurve::Circle(seam_circle),
        (0.0, seam_end),
    )?;

    // Match the first support's outward normal at tangency. This works for
    // both convex and concave orientations and avoids a pair-specific winding
    // table.
    let support = topo.face(rebuilt_faces[0])?;
    let (su, sv) = support
        .surface()
        .project_point(points[0])
        .ok_or(BlendError::TrimmingFailure { face: rim.faces[0] })?;
    let mut support_normal = support.surface().normal(su, sv);
    if support.is_reversed() {
        support_normal = -support_normal;
    }
    let (tu, tv) = torus.project_point(points[0]);
    let band_reversed = torus.normal(tu, tv).dot(support_normal) < 0.0;
    let band_forward = [0, 1].map(|index| {
        let support_effective = support_forward[index] != support_reversed[index];
        support_effective == band_reversed
    });
    let wire = topo.add_wire(Wire::new(
        vec![
            OrientedEdge::new(contacts[0], band_forward[0]),
            OrientedEdge::new(seam, true),
            OrientedEdge::new(contacts[1], band_forward[1]),
            OrientedEdge::new(seam, false),
        ],
        true,
    )?);
    let mut band = Face::new(wire, Vec::new(), stripe.surface.clone());
    band.set_reversed(band_reversed);
    Ok(topo.add_face(band))
}

/// Largest closest-point distance of `contact` from an analytic `support`
/// over 4096 samples; `0` for a NURBS support, whose projection is not
/// exact enough to measure against.
fn contact_support_deviation(
    contact: &remus_math::nurbs::curve::NurbsCurve,
    support: &FaceSurface,
) -> f64 {
    if matches!(support, FaceSurface::Nurbs(_)) {
        return 0.0;
    }
    let (t0, t1) = contact.domain();
    (0..=4096)
        .map(|i| {
            let point = contact.evaluate((t1 - t0).mul_add(f64::from(i) / 4096.0, t0));
            if let FaceSurface::Plane { normal, d } = support {
                // A plane has no parameter chart to project through.
                let length = normal.length();
                return if length > 0.0 {
                    ((point.x() * normal.x() + point.y() * normal.y() + point.z() * normal.z()) - d)
                        .abs()
                        / length
                } else {
                    f64::INFINITY
                };
            }
            support
                .project_point(point)
                .and_then(|(u, v)| support.evaluate(u, v))
                .map_or(f64::INFINITY, |foot| (foot - point).length())
        })
        .fold(0.0_f64, f64::max)
}

pub(crate) fn closed_walking_rim_info(
    topo: &Topology,
    stripe: &Stripe,
) -> Result<bool, BlendError> {
    if !stripe.spine.is_closed()
        || stripe.spine.edges().is_empty()
        || !matches!(stripe.surface, FaceSurface::Nurbs(_))
    {
        return Ok(false);
    }
    if !qualified_closed_curved_pair(
        topo.face(stripe.face1)?.surface(),
        topo.face(stripe.face2)?.surface(),
    ) {
        return Ok(false);
    }
    let tolerance = 50.0 * remus_math::tolerance::Tolerance::new().linear;
    for contact in [&stripe.contact1, &stripe.contact2] {
        let (t0, t1) = contact.domain();
        if (contact.evaluate(t1) - contact.evaluate(t0)).length() > tolerance {
            return Ok(false);
        }
    }
    let carries = |face_id: FaceId, edge_id: EdgeId| -> Result<bool, BlendError> {
        let face = topo.face(face_id)?;
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            if topo
                .wire(wire)?
                .edges()
                .iter()
                .any(|use_| use_.edge() == edge_id)
            {
                return Ok(true);
            }
        }
        Ok(false)
    };
    for edge in stripe.spine.edges() {
        if !carries(stripe.face1, *edge)? || !carries(stripe.face2, *edge)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Replace one closed multi-edge rim in a face by a single closed contact
/// curve. The rim may be a complete inner wire (the stock cylinder side of a
/// drilled opening) or one contiguous block of a periodic outer wire (the
/// bore wall side).
fn rebuild_closed_walking_support(
    topo: &mut Topology,
    face_id: FaceId,
    rim_edges: &[EdgeId],
    contact_edge: EdgeId,
    contact_vertex: VertexId,
    spine_forward: bool,
) -> Result<(FaceId, bool, bool, bool), BlendError> {
    let face = topo.face(face_id)?;
    let surface = face.surface().clone();
    let reversed = face.is_reversed();
    let outer = face.outer_wire();
    let inner = face.inner_wires().to_vec();
    let target = std::iter::once(outer)
        .chain(inner.iter().copied())
        .find(|wire| {
            topo.wire(*wire).is_ok_and(|candidate| {
                rim_edges
                    .iter()
                    .all(|rim| candidate.edges().iter().any(|use_| use_.edge() == *rim))
            })
        })
        .ok_or(BlendError::TrimmingFailure { face: face_id })?;
    let uses = topo.wire(target)?.edges().to_vec();
    let rim_set: HashSet<EdgeId> = rim_edges.iter().copied().collect();
    let rim_count = uses
        .iter()
        .filter(|use_| rim_set.contains(&use_.edge()))
        .count();
    if rim_count != rim_edges.len() {
        return Err(BlendError::TrimmingFailure { face: face_id });
    }
    let transitions = (0..uses.len())
        .filter(|index| {
            rim_set.contains(&uses[*index].edge())
                != rim_set.contains(&uses[(*index + 1) % uses.len()].edge())
        })
        .count();
    if uses.len() != rim_edges.len() && transitions != 2 {
        return Err(BlendError::TrimmingFailure { face: face_id });
    }

    let source_use = uses
        .iter()
        .find(|use_| use_.edge() == rim_edges[0])
        .ok_or(BlendError::TrimmingFailure { face: face_id })?;
    let contact_forward = source_use.is_forward() == spine_forward;

    let mut rim_vertices = HashSet::new();
    for rim in rim_edges {
        let edge = topo.edge(*rim)?;
        rim_vertices.insert(edge.start());
        rim_vertices.insert(edge.end());
    }
    let mut replacements = HashMap::new();
    let mut inserted = false;
    let mut rebuilt_uses = Vec::with_capacity(uses.len() - rim_edges.len() + 1);
    for use_ in uses {
        if rim_set.contains(&use_.edge()) {
            if !inserted {
                rebuilt_uses.push(OrientedEdge::new(contact_edge, contact_forward));
                inserted = true;
            }
            continue;
        }
        let edge = topo.edge(use_.edge())?;
        let touches_start = rim_vertices.contains(&edge.start());
        let touches_end = rim_vertices.contains(&edge.end());
        if !touches_start && !touches_end {
            rebuilt_uses.push(use_);
            continue;
        }
        let edge_start = edge.start();
        let edge_end = edge.end();
        let new_start = if touches_start {
            contact_vertex
        } else {
            edge_start
        };
        let new_end = if touches_end {
            contact_vertex
        } else {
            edge_end
        };
        let replacement = if let Some(existing) = replacements.get(&use_.edge()) {
            *existing
        } else {
            let replacement = match edge.curve() {
                EdgeCurve::Line => topo.add_edge(Edge::new(new_start, new_end, EdgeCurve::Line)),
                // A NURBS tube's seam (its own `u`-boundary iso-curve) is
                // cut back to where the contact meets it; the support seam
                // origin put the contact on it.
                EdgeCurve::NurbsCurve(curve) if touches_start != touches_end => {
                    let curve = curve.clone();
                    let (d0, d1) = edge
                        .strict_domain()
                        .map_err(|_| BlendError::TrimmingFailure { face: face_id })?;
                    let at = remus_math::nurbs::projection::project_point_to_curve(
                        &curve,
                        topo.vertex(contact_vertex)?.point(),
                        1e-12,
                    )
                    .map_err(|_| BlendError::TrimmingFailure { face: face_id })?
                    .parameter;
                    let domain = if touches_start { (at, d1) } else { (d0, at) };
                    if domain.0.is_nan() || domain.1.is_nan() || domain.0 >= domain.1 {
                        return Err(BlendError::TrimmingFailure { face: face_id });
                    }
                    add_certified_curve_edge(
                        topo,
                        new_start,
                        new_end,
                        EdgeCurve::NurbsCurve(curve),
                        domain,
                    )
                    .map_err(|_| BlendError::TrimmingFailure { face: face_id })?
                }
                // A NURBS seam touching the rim at both ends, or any other
                // curve beside the rim, is not a seam this rebuild can cut.
                EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => {
                    return Err(BlendError::TrimmingFailure { face: face_id });
                }
            };
            replacements.insert(use_.edge(), replacement);
            replacement
        };
        rebuilt_uses.push(OrientedEdge::new(replacement, use_.is_forward()));
    }
    let rebuilt_wire = topo.add_wire(Wire::new(rebuilt_uses, true)?);
    let (new_outer, new_inner) = if target == outer {
        (rebuilt_wire, inner)
    } else {
        (
            outer,
            inner
                .into_iter()
                .map(|wire| if wire == target { rebuilt_wire } else { wire })
                .collect(),
        )
    };
    let mut face = Face::new(new_outer, new_inner, surface);
    face.set_reversed(reversed);
    let face = topo.add_face(face);
    Ok((face, contact_forward, reversed, target == outer))
}

fn face_effective_edge_uses(
    topo: &Topology,
    face_id: FaceId,
) -> Result<HashMap<EdgeId, bool>, BlendError> {
    let face = topo.face(face_id)?;
    let mut uses = HashMap::new();
    let mut repeated = HashSet::new();
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for edge_use in topo.wire(wire)?.edges() {
            let effective = edge_use.is_forward() != face.is_reversed();
            if uses.insert(edge_use.edge(), effective).is_some() {
                repeated.insert(edge_use.edge());
            }
        }
    }
    uses.retain(|edge, _| !repeated.contains(edge));
    Ok(uses)
}

fn reverse_face_outer_wire(topo: &mut Topology, face_id: FaceId) -> Result<FaceId, BlendError> {
    let face = topo.face(face_id)?;
    let surface = face.surface().clone();
    let reversed = face.is_reversed();
    let inner = face.inner_wires().to_vec();
    let uses = topo.wire(face.outer_wire())?.edges().to_vec();
    let uses = uses
        .into_iter()
        .rev()
        .map(|edge_use| OrientedEdge::new(edge_use.edge(), !edge_use.is_forward()))
        .collect();
    let outer = topo.add_wire(Wire::new(uses, true)?);
    let mut face = Face::new(outer, inner, surface);
    face.set_reversed(reversed);
    Ok(topo.add_face(face))
}

pub(crate) fn assemble_closed_walking_rim(
    topo: &mut Topology,
    stripe: &Stripe,
    face_replacements: &mut DetHashMap<FaceId, FaceId>,
) -> Result<FaceId, BlendError> {
    let section = stripe
        .sections
        .first()
        .ok_or(BlendError::TrimmingFailure { face: stripe.face1 })?;
    let curves = [&stripe.contact1, &stripe.contact2];
    let faces = [stripe.face1, stripe.face2];
    let mut vertices = Vec::with_capacity(2);
    let mut contact_edges = Vec::with_capacity(2);
    for (curve, face) in curves.into_iter().zip(faces) {
        let domain = curve.domain();
        let start = curve.evaluate(domain.0);
        let closure = (curve.evaluate(domain.1) - start).length();
        // The edge records the larger of its vertex's tolerance and the
        // linear one, so the vertex carries how far the contact really
        // lies from its support: a resampled walk that could not reach
        // the linear tolerance (`closed_walk::recordable_deviation`)
        // records its measured deviation instead of claiming 1e-7.
        let off_support = contact_support_deviation(curve, topo.face(face)?.surface());
        let vertex = topo.add_vertex(Vertex::new(start, closure.max(off_support).max(1e-7)));
        let edge = add_certified_curve_edge(
            topo,
            vertex,
            vertex,
            EdgeCurve::NurbsCurve(curve.clone()),
            domain,
        )?;
        vertices.push(vertex);
        contact_edges.push(edge);
    }
    let spine_forward = stripe.spine.forward().first().copied().unwrap_or(true);
    let mut support_forward = [false; 2];
    let mut support_reversed = [false; 2];
    let mut target_is_outer = [false; 2];
    let mut rebuilt_faces = faces;
    for index in 0..2 {
        let current = face_replacements
            .get(&faces[index])
            .copied()
            .unwrap_or(faces[index]);
        let (face, forward, reversed, outer) = rebuild_closed_walking_support(
            topo,
            current,
            stripe.spine.edges(),
            contact_edges[index],
            vertices[index],
            spine_forward,
        )?;
        rebuilt_faces[index] = face;
        support_forward[index] = forward;
        support_reversed[index] = reversed;
        target_is_outer[index] = outer;
        face_replacements.insert(faces[index], face);
    }

    let uses0 = face_effective_edge_uses(topo, rebuilt_faces[0])?;
    let uses1 = face_effective_edge_uses(topo, rebuilt_faces[1])?;
    let common: Vec<EdgeId> = uses0
        .keys()
        .filter(|edge| uses1.contains_key(edge))
        .copied()
        .collect();
    if !common.is_empty() && common.iter().all(|edge| uses0.get(edge) == uses1.get(edge)) {
        let Some(index) = target_is_outer.iter().position(|outer| *outer) else {
            return Err(BlendError::TrimmingFailure { face: faces[0] });
        };
        let face = reverse_face_outer_wire(topo, rebuilt_faces[index])?;
        support_forward[index] = !support_forward[index];
        face_replacements.insert(faces[index], face);
    }

    let points = [
        topo.vertex(vertices[0])?.point(),
        topo.vertex(vertices[1])?.point(),
    ];
    let band_surface = match &stripe.surface {
        FaceSurface::Nurbs(surface) => FaceSurface::Nurbs(reverse_nurbs_surface_u(surface)?),
        other => other.clone(),
    };
    // The seam closing the band is the band surface's own first section: the
    // rational quadratic arc in its first control column. Using that iso
    // curve (an exact circular arc) rather than a separately constructed
    // circle keeps the seam bit-identical to both v-boundaries of the
    // surface, so the band's boundary images witness its whole domain. The
    // column runs from the second contact (row 0 after the u reversal) to
    // the first; `seam_forward` is the use that runs first contact → second.
    let (seam, seam_forward) = if let FaceSurface::Nurbs(surface) = &band_surface {
        let column: Vec<Point3> = surface.control_points().iter().map(|row| row[0]).collect();
        let weights: Vec<f64> = surface.weights().iter().map(|row| row[0]).collect();
        let iso = remus_math::nurbs::curve::NurbsCurve::new(
            surface.degree_u(),
            surface.knots_u().to_vec(),
            column,
            weights,
        )?;
        let domain = iso.domain();
        let edge = add_certified_curve_edge(
            topo,
            vertices[1],
            vertices[0],
            EdgeCurve::NurbsCurve(iso),
            domain,
        )?;
        (edge, false)
    } else {
        let from_center = points[0] - section.center;
        let to_center = points[1] - section.center;
        let seam_normal = from_center.cross(to_center).normalize()?;
        let seam_circle =
            Circle3D::new_with_ref(section.center, seam_normal, section.radius, from_center)?;
        let seam_end = seam_circle
            .project(points[1])
            .rem_euclid(std::f64::consts::TAU);
        let edge = add_certified_curve_edge(
            topo,
            vertices[0],
            vertices[1],
            EdgeCurve::Circle(seam_circle),
            (0.0, seam_end),
        )?;
        (edge, true)
    };
    // The band's outward normal points toward the ball centre for a concave
    // edge (the ball rolls in the empty corner) and away from it for a
    // convex one. Read concavity from the first support's outward normal at
    // its contact, and compare the band normal with the desired side AT THE
    // SAME POINT: the surface's (0, 0) is not the first contact once its u
    // direction is reversed, and the direction toward the centre differs by
    // up to the section's opening angle between the two contacts.
    let support = topo.face(rebuilt_faces[0])?;
    let mut support_normal = if let FaceSurface::Plane { normal, .. } = support.surface() {
        // A plane has no parameter chart; its normal is the same everywhere.
        *normal
    } else {
        let (su, sv) = support
            .surface()
            .project_point(points[0])
            .ok_or(BlendError::TrimmingFailure { face: faces[0] })?;
        support.surface().normal(su, sv)
    };
    if support.is_reversed() {
        support_normal = -support_normal;
    }
    let corner = band_surface
        .evaluate(0.0, 0.0)
        .ok_or(BlendError::TrimmingFailure { face: faces[0] })?;
    let desired_normal = if section.radius > 0.0 {
        let concave = support_normal.dot(section.center - points[0]) > 0.0;
        let toward_center = (section.center - corner).normalize()?;
        if concave {
            toward_center
        } else {
            -toward_center
        }
    } else {
        // A chamfer section is a straight chord with no ball centre. The
        // second contact lies below the first support for a convex edge
        // (into the material), and the band then faces the edge it cut
        // away; a concave band faces away from it.
        let concave = support_normal.dot(points[1] - points[0]) > 0.0;
        let guide = stripe.spine.evaluate(topo, 0.0)?;
        let toward_edge = (guide - corner).normalize()?;
        if concave { -toward_edge } else { toward_edge }
    };
    let surface_normal = band_surface.normal(0.0, 0.0);
    let band_reversed = surface_normal.dot(desired_normal) < 0.0;
    let band_forward = [0, 1].map(|index| {
        let support_effective = support_forward[index] != support_reversed[index];
        support_effective == band_reversed
    });
    let wire = topo.add_wire(Wire::new(
        vec![
            OrientedEdge::new(contact_edges[0], band_forward[0]),
            OrientedEdge::new(seam, seam_forward),
            OrientedEdge::new(contact_edges[1], band_forward[1]),
            OrientedEdge::new(seam, !seam_forward),
        ],
        true,
    )?);
    let mut face = Face::new(wire, Vec::new(), band_surface);
    face.set_reversed(band_reversed);
    let face = topo.add_face(face);

    Ok(face)
}

fn reverse_nurbs_surface_u(
    surface: &remus_math::nurbs::surface::NurbsSurface,
) -> Result<remus_math::nurbs::surface::NurbsSurface, BlendError> {
    let mut control_points = surface.control_points().to_vec();
    control_points.reverse();
    let mut weights = surface.weights().to_vec();
    weights.reverse();
    let first = surface.knots_u()[0];
    let last = *surface.knots_u().last().unwrap_or(&first);
    let knots_u = surface
        .knots_u()
        .iter()
        .rev()
        .map(|knot| first + last - knot)
        .collect();
    Ok(remus_math::nurbs::surface::NurbsSurface::new(
        surface.degree_u(),
        surface.degree_v(),
        knots_u,
        surface.knots_v().to_vec(),
        control_points,
        weights,
    )?)
}

/// Decide whether a rim-fillet torus band must carry `reversed` so its outward
/// normal points away from the solid.
///
/// The band's mid-arc geometric normal points radially out from the tube; we
/// need it to also point to the *empty* side along the axis. The empty side is
/// opposite the wall material: for a non-reversed cylinder/cone wall the
/// material is on the axis-interior side, and the band sits one fillet radius
/// from the plate toward the material — so the band's outward axial direction is
/// the one pointing from the wall-contact circle back toward the plate.
fn torus_band_needs_reversal(
    torus: &remus_math::surfaces::ToroidalSurface,
    rim: &ClosedRimInfo,
) -> bool {
    // The torus geometric normal at the mid-arc point (halfway between the two
    // contacts) should point away from the segment plate→wall along the axis.
    // The "away from material" axial direction is plate_center → (plate_center −
    // wall_center) i.e. from the wall contact toward the plate.
    let axis = torus.z_axis();
    let to_plate = rim.plate_circle.center() - rim.wall_circle.center();
    // The empty side is toward the plate on a convex rim. A concave rim fills
    // the void corner, so its empty side is the axial opposite.
    let mut outward_axial = axis * axis.dot(to_plate);
    if !rim.convex {
        outward_axial = -outward_axial;
    }
    // Mid-arc point and its geometric normal.
    let v_plate = torus.project_point(rim.plate_circle.evaluate(0.0)).1;
    let v_wall = torus.project_point(rim.wall_circle.evaluate(0.0)).1;
    // Shortest signed mid-angle between the two contact v-parameters (periodic):
    // reduce the raw difference into (−π, π].
    let dv = (v_wall - v_plate + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU)
        - std::f64::consts::PI;
    let v_mid = v_plate + dv * 0.5;
    let n = torus.normal(0.0, v_mid);
    // If the geometric normal's axial part opposes the outward axial direction,
    // the band must be reversed.
    n.dot(outward_axial) < 0.0
}

/// Upgrade a completed constant-radius walk around a coaxial cylinder/cone
/// rim to its exact surface of revolution.
///
/// The nonlinear solve remains authoritative for the two contact locations.
/// Recognition only replaces the sampled tensor-product surface when every
/// section proves the same rolling-ball radius and circular centre locus.
fn recognize_closed_cylinder_cone_torus(
    surface1: &FaceSurface,
    surface2: &FaceSurface,
    spine: &Spine,
    topo: &Topology,
    sections: &[crate::section::CircSection],
    radius: f64,
) -> Result<Option<ToroidalSurface>, BlendError> {
    let is_cylinder_cone = matches!(
        (surface1, surface2),
        (FaceSurface::Cylinder(_), FaceSurface::Cone(_))
            | (FaceSurface::Cone(_), FaceSurface::Cylinder(_))
    );
    if !is_cylinder_cone || !spine.is_closed() || spine.edges().len() != 1 || sections.len() < 3 {
        return Ok(None);
    }
    let edge = topo.edge(spine.edges()[0])?;
    let EdgeCurve::Circle(rim) = edge.curve() else {
        return Ok(None);
    };
    let axis = rim.normal().normalize()?;
    let axis_origin = rim.center();

    let (origin1, axis1) = match surface1 {
        FaceSurface::Cylinder(surface) => (surface.origin(), surface.axis()),
        FaceSurface::Cone(surface) => (surface.apex(), surface.axis()),
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => return Ok(None),
    };
    let (origin2, axis2) = match surface2 {
        FaceSurface::Cylinder(surface) => (surface.origin(), surface.axis()),
        FaceSurface::Cone(surface) => (surface.apex(), surface.axis()),
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => return Ok(None),
    };
    let axis1 = axis1.normalize()?;
    let axis2 = axis2.normalize()?;
    let tolerance = remus_math::tolerance::Tolerance::new();
    if axis1.dot(axis2).abs() < 1.0 - tolerance.angular
        || axis.dot(axis1).abs() < 1.0 - tolerance.angular
    {
        return Ok(None);
    }
    for origin in [origin1, origin2] {
        let offset = origin - axis_origin;
        if (offset - axis * offset.dot(axis)).length() > tolerance.linear {
            return Ok(None);
        }
    }

    let first = &sections[0];
    if !radius.is_finite() || radius <= tolerance.linear {
        return Ok(None);
    }
    let center = project_onto_axis(first.center, axis_origin, axis);
    let reference = first.center - center;
    let major_radius = reference.length();
    if major_radius <= tolerance.linear {
        return Ok(None);
    }
    let scale = major_radius.max(radius).max(1.0);
    let recognition_tolerance = 20.0 * tolerance.linear * scale;
    if sections.iter().any(|section| {
        (section.radius - radius).abs() > recognition_tolerance
            || ((section.center - center).dot(axis)).abs() > recognition_tolerance
            || ((section.center - center).length() - major_radius).abs() > recognition_tolerance
    }) {
        return Ok(None);
    }

    let torus =
        ToroidalSurface::with_axis_and_ref_dir(center, major_radius, radius, axis, reference)?;
    for section in sections {
        for point in [section.p1, section.p2] {
            let (u, v) = torus.project_point(point);
            if (torus.evaluate(u, v) - point).length() > recognition_tolerance {
                return Ok(None);
            }
        }
    }
    Ok(Some(torus))
}

// Keep the construction's end assumptions with its result through
// scheduling and assembly, including when a cap has replaced a wall.
struct PreparedStripe {
    result: StripeResult,
    policy: EndPolicy,
}

impl PreparedStripe {
    fn after_caps(&self, topo: &Topology, walls: &HashSet<FaceId>) -> Result<bool, BlendError> {
        let s = &self.result.stripe;
        Ok(s.spine.is_closed()
            && matches!(s.surface, FaceSurface::Nurbs(_))
            && ((walls.contains(&s.face1)
                && crate::closed_walk::cross_drill::transverse(
                    topo,
                    s.face1,
                    s.face2,
                    self.policy,
                )?)
                || (walls.contains(&s.face2)
                    && crate::closed_walk::cross_drill::transverse(
                        topo,
                        s.face2,
                        s.face1,
                        self.policy,
                    )?)))
    }

    fn recheck_ends(
        &self,
        topo: &Topology,
        replacements: &DetHashMap<FaceId, FaceId>,
    ) -> Result<(), BlendError> {
        let s = &self.result.stripe;
        for (face, other) in [(s.face1, s.face2), (s.face2, s.face1)] {
            if let Some(&current) = replacements.get(&face) {
                crate::closed_walk::cross_drill::recheck_ends(
                    topo,
                    s,
                    current,
                    other,
                    self.policy,
                )?;
            }
        }
        Ok(())
    }
}

/// Compute a stripe for a single edge using the adjacency index.
///
/// # Errors
///
/// Returns [`BlendError`] if the edge is non-manifold, if topology lookups
/// fail, or if neither the analytic nor walking path can produce a result.
#[allow(clippy::too_many_lines)]
fn compute_stripe_for_spine(
    topo: &Topology,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    spine: Spine,
    law: &RadiusLaw,
    external_support_side: bool,
) -> Result<PreparedStripe, BlendError> {
    // Every edge on a G1 chain shares one face pair (that is what makes it a
    // ridgeline), so the first edge speaks for the whole spine.
    let edge_id = spine.edges().first().copied().ok_or(BlendError::Topology(
        remus_topology::TopologyError::Empty {
            entity: "fillet spine",
        },
    ))?;
    let adj_faces = adjacency.faces_for_edge(edge_id);
    if adj_faces.len() != 2 {
        // Non-manifold (3+ faces) or boundary (0-1 faces) edge cannot be filleted.
        log::warn!(
            "edge {edge_id:?} has {} adjacent faces (expected 2) — cannot fillet non-manifold or boundary edges",
            adj_faces.len()
        );
        return Err(BlendError::StartSolutionFailure {
            edge: edge_id,
            t: 0.0,
        });
    }
    let face1 = adj_faces[0];
    let face2 = adj_faces[1];

    // The chain may continue across a tangent seam onto another face pair
    // (`g1_chain` follows a box edge onto the arc of an earlier fillet's
    // band). One stripe is computed against one face pair, so refuse that by
    // name and let the dispatcher hand the chain to the rolling-ball engine.
    let pair_of = |edge: EdgeId| -> Option<(usize, usize)> {
        let faces = adjacency.faces_for_edge(edge);
        if faces.len() != 2 {
            return None;
        }
        let (a, b) = (faces[0].index(), faces[1].index());
        Some(if a < b { (a, b) } else { (b, a) })
    };
    let spine_pair = pair_of(edge_id);
    if let Some(&crossing) = spine
        .edges()
        .iter()
        .find(|&&edge| pair_of(edge) != spine_pair)
    {
        return Err(BlendError::UnsupportedSeamCrossing { edge: crossing });
    }

    // Snapshot surface data, respecting face orientation.
    let face1_data = topo.face(face1)?;
    let surf1 = face1_data.surface().clone();
    let face1_reversed = face1_data.is_reversed();
    let face2_data = topo.face(face2)?;
    let surf2 = face2_data.surface().clone();
    let face2_reversed = face2_data.is_reversed();

    // Get radius at the spine midpoint for the analytic path.
    let radius = law.evaluate(0.5);

    if external_support_side
        && (!spine.is_closed()
            || !matches!(law, RadiusLaw::Constant(_))
            || !qualified_closed_curved_pair(&surf1, &surf2))
    {
        return Err(BlendError::InvalidInput {
            reason: "external support side requires a constant-radius closed analytic pair"
                .to_string(),
        });
    }

    // Try analytic fast path (only for constant radius).
    // The analytic fillet expects INWARD-pointing normals (toward material).
    // Compute inward normals from the surface normals and face reversal:
    // - Not reversed: outward = surface_normal → inward = -surface_normal
    // - Reversed: outward = -surface_normal → inward = surface_normal
    // A previously recognized external blend needs the opposite common-
    // tangent branch, which the pair-specific analytic helpers cannot select.
    // Cone/cone has the same ambiguity even for ordinary construction. Route
    // those cases through the orientation-aware walker; exact cylinder/cone
    // output is recovered only when the torus recognizer proves it.
    let cone_cone = matches!(
        (&surf1, &surf2),
        (FaceSurface::Cone(_), FaceSurface::Cone(_))
    );
    if matches!(law, RadiusLaw::Constant(_)) && !external_support_side && !cone_cone {
        let flipped1 = orient_plane_surface(&surf1);
        let flipped2 = orient_plane_surface(&surf2);
        let inward_surf1 = if face1_reversed { &surf1 } else { &flipped1 };
        let inward_surf2 = if face2_reversed { &surf2 } else { &flipped2 };
        if let Some(result) = analytic::try_analytic_fillet(
            inward_surf1,
            inward_surf2,
            &spine,
            topo,
            radius,
            face1,
            face2,
        )? {
            return Ok(PreparedStripe {
                result,
                policy: EndPolicy::BoreOnly,
            });
        }
    }

    if let RadiusLaw::Constant(radius) = law
        && !external_support_side
        && spine.is_closed()
        && let Some(fit) =
            crate::closed_walk::cross_drill::fit(topo, &spine, face1, face2, *radius)?
    {
        log::debug!(
            target: "remus_approx",
            "fillet: transverse cylinder rolling-ball sections (measured NURBS fit)"
        );
        return Ok(PreparedStripe {
            result: StripeResult {
                stripe: Stripe {
                    spine,
                    surface: FaceSurface::Nurbs(fit.surface),
                    pcurve1: fit.pcurve1,
                    pcurve2: fit.pcurve2,
                    contact1: fit.contact1,
                    contact2: fit.contact2,
                    face1,
                    face2,
                    sections: fit.sections,
                },
                new_edges: Vec::new(),
            },
            policy: EndPolicy::TransverseFit,
        });
    }

    log::debug!(
        target: "remus_approx",
        "fillet: analytic fast-path unavailable for {}+{} ({} radius) — using Newton-Raphson walker (approximate NURBS blend surface)",
        surf1.type_tag(),
        surf2.type_tag(),
        if matches!(law, RadiusLaw::Constant(_)) { "constant" } else { "variable" }
    );

    // The rolling-ball constraints place the centre on each surface's
    // +normal side, so present every surface with its normal on the ball's
    // side: inward (into the material) for a convex edge, outward for a
    // concave one. The external common-tangent branch (a resized
    // cylinder-cone rim, whose torus runs outside the cylinder) is concave by
    // construction and always takes the outward side, whatever the frames
    // read at its spine. The old path only negated planes and otherwise took
    // the inward side, which put a concave edge's ball inside the material.
    let concave = analytic::edge_material_frames(topo, &spine, face1, face2)?
        .and_then(|frames| frames.concave())
        == Some(true);
    let outward = concave || external_support_side;
    let mut adapter1 = None;
    let mut adapter2 = None;
    let base1 = surface_ref_or_adapter(&surf1, &mut adapter1);
    let base2 = surface_ref_or_adapter(&surf2, &mut adapter2);
    let flipped1 = FlippedNormalSurface::new(base1);
    let flipped2 = FlippedNormalSurface::new(base2);
    let ps1 = ball_side(base1, &flipped1, face1_reversed, outward);
    let ps2 = ball_side(base2, &flipped2, face2_reversed, outward);

    let mut config = WalkerConfig::default();
    if !surf1.is_planar() || !surf2.is_planar() {
        // Quadric projection and finite-differenced normal derivatives carry
        // a few ulps more noise than the plane pair. Stay within the topology
        // weld band while avoiding a continuation collapse at residuals only
        // infinitesimally above the default Newton gate.
        config.tol_3d = 5.0 * remus_math::tolerance::Tolerance::new().linear;
        if spine.is_closed()
            && (matches!(surf1, FaceSurface::Nurbs(_)) || matches!(surf2, FaceSurface::Nurbs(_)))
        {
            // A closed walk on a NURBS support keeps polyline contacts
            // through the sections, so the step sets their chord sag: at the
            // default 5 % an r 6 wall's contact stood 0.078 mm off the wall
            // and the band read 19 % heavy. On analytic supports
            // `closed_walk` resamples the contacts to the linear tolerance
            // whatever the march's step.
            config.max_step_fraction = 0.01;
        }
    }

    let mut spine = spine;
    let band = if let RadiusLaw::Constant(r) = law
        && spine.is_closed()
    {
        // A closed rim on curved supports (a hole through a cylinder's
        // wall) tilts the support normals out of the plane square to the
        // spine, where `ConstRadBlend`'s projected centres leave the
        // rolling ball (2e-4 off at R0.3 round a cone meeting a cylinder);
        // the true ball's sections are exact there, and the same where the
        // normals stay in that plane.
        let blend = crate::blend_func::RollingBallBlend { radius: *r };
        let origin = {
            let walker = Walker::new(&blend, ps1, ps2, &spine, topo, config);
            support_seam_origin(&walker, topo, &spine, [face1, face2], [ps1, ps2])?
        };
        if let Some(origin) = origin {
            spine = spine.with_origin(origin);
        }
        let walker = Walker::new(&blend, ps1, ps2, &spine, topo, config);
        walked_band(&walker, [(ps1, &surf1), (ps2, &surf2)], topo, radius)?
    } else if let RadiusLaw::Constant(r) = law {
        let blend = ConstRadBlend { radius: *r };
        let origin = {
            let walker = Walker::new(&blend, ps1, ps2, &spine, topo, config);
            support_seam_origin(&walker, topo, &spine, [face1, face2], [ps1, ps2])?
        };
        if let Some(origin) = origin {
            spine = spine.with_origin(origin);
        }
        let walker = Walker::new(&blend, ps1, ps2, &spine, topo, config);
        walked_band(&walker, [(ps1, &surf1), (ps2, &surf2)], topo, radius)?
    } else {
        let evol = BorrowedEvolRadBlend { law };
        let origin = {
            let walker = Walker::new(&evol, ps1, ps2, &spine, topo, config);
            support_seam_origin(&walker, topo, &spine, [face1, face2], [ps1, ps2])?
        };
        if let Some(origin) = origin {
            spine = spine.with_origin(origin);
        }
        let walker = Walker::new(&evol, ps1, ps2, &spine, topo, config);
        walked_band(&walker, [(ps1, &surf1), (ps2, &surf2)], topo, radius)?
    };
    let WalkedBand {
        surface: blend_face_surface,
        contact1,
        contact2,
        pcurve1,
        pcurve2,
        sections,
    } = band;

    let stripe = Stripe {
        spine,
        surface: blend_face_surface,
        pcurve1,
        pcurve2,
        contact1,
        contact2,
        face1,
        face2,
        sections,
    };

    Ok(PreparedStripe {
        result: StripeResult {
            stripe,
            new_edges: Vec::new(),
        },
        policy: EndPolicy::BoreOnly,
    })
}

/// A walked band's geometry, before it becomes a [`Stripe`].
struct WalkedBand {
    surface: FaceSurface,
    contact1: remus_math::nurbs::curve::NurbsCurve,
    contact2: remus_math::nurbs::curve::NurbsCurve,
    pcurve1: Curve2D,
    pcurve2: Curve2D,
    sections: Vec<crate::section::CircSection>,
}

/// Walk `walker`'s spine and build the band through its sections.
///
/// A closed rim the torus recognizer does not prove is resampled into C¹
/// contacts that lie on their analytic supports within the linear tolerance
/// their edges record (`closed_walk`). Other walks keep the sections the
/// march produced, joined by degree-1 contacts.
fn walked_band<F: crate::blend_func::BlendFunction>(
    walker: &Walker<'_, F>,
    supports: [(&dyn remus_math::traits::ParametricSurface, &FaceSurface); 2],
    topo: &Topology,
    radius: f64,
) -> Result<WalkedBand, BlendError> {
    let start = walker.find_start(0.0)?;
    let walk_result = walker.walk(start, 0.0, walker.spine().length())?;
    band_from_walk(walker, walk_result, supports, topo, radius)
}

/// [`walked_band`] once `walker` has walked: the band through `walk_result`,
/// built once for every blend function.
fn band_from_walk(
    walker: &dyn crate::walker::Stations,
    mut walk_result: crate::walker::WalkResult,
    supports: [(&dyn remus_math::traits::ParametricSurface, &FaceSurface); 2],
    topo: &Topology,
    radius: f64,
) -> Result<WalkedBand, BlendError> {
    let spine = walker.spine();
    let [(ps1, surf1), (ps2, surf2)] = supports;

    // A closed walk returns to its first station. Close it exactly: the band
    // then meets its own seam section bit for bit, so its contact polylines
    // close and the seam arc is both v-boundaries of the surface (the
    // natural-rectangle witness the face integrator measures it by).
    let closure_tolerance = 10.0 * walker.config().tol_3d.max(1e-9);
    if spine.is_closed()
        && walk_result.sections.len() > 2
        && let (Some(first), Some(last)) =
            (walk_result.sections.first(), walk_result.sections.last())
        && (last.p1 - first.p1)
            .length()
            .max((last.p2 - first.p2).length())
            .max((last.center - first.center).length())
            <= closure_tolerance
    {
        // Positions only: the station and the unwrapped support parameters
        // keep the walk's full turn.
        let (p1, p2, center) = (first.p1, first.p2, first.center);
        if let Some(last) = walk_result.sections.last_mut() {
            last.p1 = p1;
            last.p2 = p2;
            last.center = center;
        }
    }

    if let Some(torus) = recognize_closed_cylinder_cone_torus(
        surf1,
        surf2,
        spine,
        topo,
        &walk_result.sections,
        radius,
    )? {
        let contact1 = sections_to_contact_curve(&walk_result.sections, |s| s.p1)?;
        let contact2 = sections_to_contact_curve(&walk_result.sections, |s| s.p2)?;
        return Ok(WalkedBand {
            surface: FaceSurface::Torus(torus),
            pcurve1: build_pcurve_from_contact(ps1, surf1, &contact1)?,
            pcurve2: build_pcurve_from_contact(ps2, surf2, &contact2)?,
            contact1,
            contact2,
            sections: walk_result.sections,
        });
    }
    let analytic = |surface: &FaceSurface| !matches!(surface, FaceSurface::Nurbs(_));
    // A NURBS support closed round the rim's other direction (a swept
    // circle's tube): the walker solved its contacts on the surface itself,
    // so the resampled fit is measured on it like an analytic support's.
    let closed_nurbs =
        |surface: &FaceSurface| matches!(surface, FaceSurface::Nurbs(n) if n.is_periodic_u());
    let fits = |surface: &FaceSurface| analytic(surface) || closed_nurbs(surface);
    if spine.is_closed() && fits(surf1) && fits(surf2) {
        let fit = crate::closed_walk::fit_closed_walk(
            walker,
            &walk_result.sections,
            [(ps1, support_periods(surf1)), (ps2, support_periods(surf2))],
        );
        let strict = analytic(surf1) && analytic(surf2);
        // Only the closed-rim assembly records a contact tolerance above the
        // linear one (`assemble_closed_walking_rim`); elsewhere the edges
        // would claim 1e-7.
        let within = |fit: &crate::closed_walk::ClosedWalkFit| {
            fit.deviation <= 0.5 * remus_math::tolerance::Tolerance::new().linear
                || qualified_closed_curved_pair(surf1, surf2)
        };
        match fit {
            Ok(fit) if within(&fit) => {
                return Ok(WalkedBand {
                    surface: FaceSurface::Nurbs(fit.surface),
                    contact1: fit.contact1,
                    contact2: fit.contact2,
                    pcurve1: fit.pcurve1,
                    pcurve2: fit.pcurve2,
                    sections: fit.sections,
                });
            }
            Ok(fit) if strict => {
                return Err(BlendError::WalkingFailure {
                    edge: spine.edges()[0],
                    t: 0.0,
                    residual: fit.deviation,
                });
            }
            Err(error) if strict => return Err(error),
            // A NURBS support the fit cannot follow keeps the march's own
            // sections, as before closed NURBS supports were resampled.
            Ok(_) | Err(_) => {}
        }
    }
    let surface = if spine.is_closed() {
        approximate_blend_surface_linear_v(&walk_result.sections)?
    } else {
        approximate_blend_surface(&walk_result.sections)?
    };
    let contact1 = sections_to_contact_curve(&walk_result.sections, |s| s.p1)?;
    let contact2 = sections_to_contact_curve(&walk_result.sections, |s| s.p2)?;
    // The open band's rows are the march's sections used as control points:
    // between them it can leave the rolling ball by far more than its
    // sections do (a support whose curvature jumps at a knot the spine
    // crosses bent one 1.1e-2 off at R1, every contact polyline sagging with
    // it). Such a band would ship as a wrong round: refuse it.
    if !spine.is_closed() {
        let (reach, t) = open_band_deviation(walker, &walk_result.sections, [ps1, ps2], &surface);
        if reach.is_nan() || reach > OPEN_BAND_REACH {
            return Err(BlendError::WalkingFailure {
                edge: spine.edges()[0],
                t,
                residual: reach,
            });
        }
    }
    Ok(WalkedBand {
        surface: FaceSurface::Nurbs(surface),
        pcurve1: build_pcurve_from_contact(ps1, surf1, &contact1)?,
        pcurve2: build_pcurve_from_contact(ps2, surf2, &contact2)?,
        contact1,
        contact2,
        sections: walk_result.sections,
    })
}

/// How far an open walked band strays from the rolling ball between the
/// walk's own stations, as a fraction of the ball's radius, and the spine
/// parameter where it strays most: at the middle station of every pair of
/// consecutive sections the section is solved afresh, and its arc's
/// midpoint is measured to the band surface and its contacts to the chords
/// the contact curves follow there.
///
/// The band's rows are the walk's sections used as control points, so it
/// meets the true ball only where the sections lie on the band; between them
/// it can stand off by much more than the linear tolerance on a support whose
/// curvature changes along the spine. Each station is seeded from the two
/// sections' parameters averaged across any closed support's seam, then, if
/// that does not solve within the reach, from either section's own; the
/// nearest solution counts. `f64::INFINITY` when no seed solves.
fn open_band_deviation(
    walker: &dyn crate::walker::Stations,
    sections: &[crate::section::CircSection],
    supports: [&dyn remus_math::traits::ParametricSurface; 2],
    surface: &remus_math::nurbs::surface::NurbsSurface,
) -> (f64, f64) {
    use remus_math::traits::ParametricSurface;
    let length = walker.spine().length();
    let pairs = sections.len().saturating_sub(1);
    if pairs == 0 || length.is_nan() || length <= 0.0 {
        return (0.0, 0.0);
    }
    let chord_gap = |p: Point3, a: Point3, b: Point3| {
        let ab = b - a;
        let span = ab.dot(ab);
        let f = if span > 0.0 {
            ((p - a).dot(ab) / span).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (p - (a + ab * f)).length()
    };
    let params = |uv1: (f64, f64), uv2: (f64, f64)| crate::blend_func::BlendParams {
        u1: uv1.0,
        v1: uv1.1,
        u2: uv2.0,
        v2: uv2.1,
    };
    let mut worst = (0.0_f64, 0.0_f64);
    for index in 0..pairs {
        let (a, b) = (&sections[index], &sections[index + 1]);
        let t = f64::midpoint(a.t, b.t);
        let middle_params = params(
            seam_midpoint(supports[0], a.uv1, b.uv1),
            seam_midpoint(supports[1], a.uv2, b.uv2),
        );
        let seeds = [middle_params, params(a.uv1, a.uv2), params(b.uv1, b.uv2)];
        let mut nearest: Option<f64> = None;
        for seed in seeds {
            let Some((_, section)) = walker.solve_section_polished(length * t, Some(seed)) else {
                continue;
            };
            let radius = section.radius.abs();
            let bisector = (section.p1 - section.center) + (section.p2 - section.center);
            let middle = match bisector.normalize() {
                Ok(direction) if radius > 0.0 => section.center + direction * radius,
                _ => Point3::new(
                    f64::midpoint(section.p1.x(), section.p2.x()),
                    f64::midpoint(section.p1.y(), section.p2.y()),
                    f64::midpoint(section.p1.z(), section.p2.z()),
                ),
            };
            let (u, v) = surface.project_point(middle);
            let off = (surface.evaluate(u, v) - middle).length();
            let gap = chord_gap(section.p1, a.p1, b.p1).max(chord_gap(section.p2, a.p2, b.p2));
            let reach = off.max(gap) / radius;
            if !reach.is_finite() {
                continue;
            }
            nearest = Some(nearest.map_or(reach, |r| r.min(reach)));
            if reach <= OPEN_BAND_REACH {
                break;
            }
        }
        let Some(reach) = nearest else {
            return (f64::INFINITY, t);
        };
        if reach > worst.0 {
            worst = (reach, t);
        }
    }
    worst
}

/// The parameters halfway between a support's two contacts `a` and `b`:
/// across the seam of a closed NURBS direction, the way round that is
/// shorter, brought back into the knot domain. (A walk keeps such a
/// direction inside its domain, so neighbouring sections can sit a whole
/// period apart, and their plain average half a turn round from both.)
fn seam_midpoint(
    support: &dyn remus_math::traits::ParametricSurface,
    a: (f64, f64),
    b: (f64, f64),
) -> (f64, f64) {
    let halfway = |x: f64, y: f64, closed: bool, (lo, hi): (f64, f64)| {
        let period = hi - lo;
        if !closed || period.is_nan() || period <= 0.0 {
            return f64::midpoint(x, y);
        }
        let turn = (y - x + 0.5 * period).rem_euclid(period) - 0.5 * period;
        x + 0.5 * turn
    };
    let Some(nurbs) = support.as_nurbs() else {
        return (f64::midpoint(a.0, b.0), f64::midpoint(a.1, b.1));
    };
    let u = halfway(a.0, b.0, nurbs.is_periodic_u(), nurbs.domain_u());
    let v = halfway(a.1, b.1, nurbs.is_periodic_v(), nurbs.domain_v());
    crate::walker::wrap_closed(support, u, v)
}

/// How far an open walked band may stray from the rolling ball between its
/// sections, as a fraction of the radius. A stopgap, not a tolerance: bands
/// marched on smooth supports stay within about `1e-3` of the radius (a
/// ball against a plane, `1e-8` between cylinders), while a support's knot
/// the spine crosses bent the band `6e-3` to `1.3e-2` off.
const OPEN_BAND_REACH: f64 = 5e-3;

/// Station at which a closed walking band must start so that its contact on
/// a periodic cylindrical support closes on that support's line seam.
///
/// A closed band's contact edge on a full-turn cylinder carries one vertex,
/// and the cylinder's axis-parallel seam line must end on it. The walk's
/// first section is perpendicular to the spine, so on a sloped rim (a wall
/// meeting an off-axis sphere) its wall contact sits at a different azimuth
/// than the seam vertex it started from, and the rebuilt seam line would
/// leave the cylinder. Solve for the station whose wall contact lies on the
/// seam's azimuth instead. `None` when no support is such a cylinder, the
/// spine is open, or the spine already starts at the seam vertex with its
/// contact there on the seam.
fn support_seam_origin<F: crate::blend_func::BlendFunction>(
    walker: &Walker<'_, F>,
    topo: &Topology,
    spine: &Spine,
    faces: [FaceId; 2],
    surfaces: [&dyn remus_math::traits::ParametricSurface; 2],
) -> Result<Option<f64>, BlendError> {
    support_seam_origin_with(&|s| walker.find_start(s), topo, spine, faces, surfaces)
}

/// How far round a support the contact at a spine station sits from its seam.
type SeamMismatch<'a> = Box<dyn Fn(f64) -> Result<f64, BlendError> + 'a>;

/// [`support_seam_origin`] with the section at a station solved by `start`.
fn support_seam_origin_with(
    start: &dyn Fn(f64) -> Result<crate::blend_func::BlendParams, BlendError>,
    topo: &Topology,
    spine: &Spine,
    faces: [FaceId; 2],
    surfaces: [&dyn remus_math::traits::ParametricSurface; 2],
) -> Result<Option<f64>, BlendError> {
    if !spine.is_closed() || spine.length() <= 0.0 {
        return Ok(None);
    }
    let mut spine_vertices = Vec::new();
    for (index, &edge_id) in spine.edges().iter().enumerate() {
        let edge = topo.edge(edge_id)?;
        let forward = spine.forward().get(index).copied().unwrap_or(true);
        let entry = if forward { edge.start() } else { edge.end() };
        if let Some(station) = spine.edge_entry_station(index) {
            spine_vertices.push((entry, station));
        }
    }
    let length = spine.length();
    for (side, &face_id) in faces.iter().enumerate() {
        let face = topo.face(face_id)?;
        // The support's own seam: a cylinder's axis-parallel line, or the
        // `u`-boundary iso-curve of a NURBS face closed in `u` (a swept
        // circle's tube). Each is used twice by its face's wire.
        let seam_curve_fits = |curve: &EdgeCurve| match face.surface() {
            FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => matches!(curve, EdgeCurve::Line),
            FaceSurface::Nurbs(surface) => {
                surface.is_periodic_u() && matches!(curve, EdgeCurve::NurbsCurve(_))
            }
            // Only those supports carry a seam this search re-starts on.
            FaceSurface::Plane { .. } | FaceSurface::Sphere(_) | FaceSurface::Torus(_) => false,
        };
        if !matches!(
            face.surface(),
            FaceSurface::Cylinder(_) | FaceSurface::Cone(_) | FaceSurface::Nurbs(_)
        ) {
            continue;
        }
        let mut seam_vertex = None;
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            let uses = topo.wire(wire_id)?.edges();
            for use_ in uses {
                let edge_id = use_.edge();
                if uses.iter().filter(|other| other.edge() == edge_id).count() != 2 {
                    continue;
                }
                let edge = topo.edge(edge_id)?;
                if !seam_curve_fits(edge.curve()) {
                    continue;
                }
                for vertex in [edge.start(), edge.end()] {
                    if let Some(&(_, station)) = spine_vertices
                        .iter()
                        .find(|(candidate, _)| *candidate == vertex)
                    {
                        seam_vertex = Some((vertex, station));
                    }
                }
            }
        }
        let Some((vertex, station)) = seam_vertex else {
            continue;
        };
        let surface = surfaces[side];
        let contact = |s: f64| -> Result<(f64, f64), BlendError> {
            let params = start(s.rem_euclid(length))?;
            Ok(if side == 0 {
                (params.u1, params.v1)
            } else {
                (params.u2, params.v2)
            })
        };
        let signed_turn =
            |delta: f64, period: f64| (delta + 0.5 * period).rem_euclid(period) - 0.5 * period;
        // `mismatch(s)`: how far round the support the contact at station
        // `s` sits from the seam, signed and in the support's own periodic
        // coordinate; `scale` turns it into a length.
        let (mismatch, scale): (SeamMismatch<'_>, f64) = match face.surface() {
            FaceSurface::Cylinder(cylinder) => {
                let Ok(axis) = cylinder.axis().normalize() else {
                    continue;
                };
                let x_axis = cylinder.x_axis();
                let y_axis = axis.cross(x_axis);
                let origin = cylinder.origin();
                let azimuth = move |point: Point3| {
                    let offset = point - origin;
                    offset.dot(y_axis).atan2(offset.dot(x_axis))
                };
                let target = azimuth(topo.vertex(vertex)?.point());
                (
                    Box::new(move |s| {
                        let (u, v) = contact(s)?;
                        Ok(signed_turn(
                            azimuth(surface.evaluate(u, v)) - target,
                            std::f64::consts::TAU,
                        ))
                    }),
                    cylinder.radius(),
                )
            }
            // A cone's seam is a ruling through its apex: a contact at the
            // seam vertex's azimuth about the axis lies on it, so the rebuilt
            // seam line stays on the cone (a rim round a conical hole).
            FaceSurface::Cone(cone) => {
                let Ok(axis) = cone.axis().normalize() else {
                    continue;
                };
                let x_axis = cone.x_axis();
                let y_axis = axis.cross(x_axis);
                let apex = cone.apex();
                let azimuth = move |point: Point3| {
                    let offset = point - apex;
                    offset.dot(y_axis).atan2(offset.dot(x_axis))
                };
                let from_axis = move |point: Point3| {
                    let offset = point - apex;
                    (offset - axis * offset.dot(axis)).length()
                };
                let seam_point = topo.vertex(vertex)?.point();
                let radius = from_axis(seam_point);
                if radius <= remus_math::tolerance::Tolerance::new().linear {
                    continue;
                }
                let target = azimuth(seam_point);
                // A turn of the azimuth moves the contact by its own distance
                // from the axis, which on a cone can be far more than the
                // seam vertex's (a rim near the apex, its contact a radius
                // up the cone): measure the gap where it is widest.
                let (u, v) = contact(station)?;
                let reach = radius.max(from_axis(surface.evaluate(u, v)));
                (
                    Box::new(move |s| {
                        let (u, v) = contact(s)?;
                        Ok(signed_turn(
                            azimuth(surface.evaluate(u, v)) - target,
                            std::f64::consts::TAU,
                        ))
                    }),
                    reach,
                )
            }
            FaceSurface::Nurbs(nurbs) => {
                // The seam is the surface's own `u` boundary; the walker
                // keeps a closed direction's parameter inside its domain.
                let (u0, u1) = nurbs.domain_u();
                let period = u1 - u0;
                let (seam_u, seam_v) = surface.project_point(topo.vertex(vertex)?.point());
                let speed = surface.partial_u(seam_u, seam_v).length();
                (
                    Box::new(move |s| {
                        let (u, _) = contact(s)?;
                        Ok(signed_turn(u - u0, period))
                    }),
                    speed,
                )
            }
            FaceSurface::Plane { .. } | FaceSurface::Sphere(_) | FaceSurface::Torus(_) => continue,
        };
        let at_vertex = mismatch(station)?;
        if (at_vertex * scale).abs() <= remus_math::tolerance::Tolerance::new().linear {
            // The contact at the seam vertex already lies on the seam: start
            // the walk there. The spine need not start at that vertex: a rim
            // split in two (a bore meeting a bore) starts at whichever split
            // vertex its edges' orientation puts first, and a STEP import
            // reverses curves stored with descending trims. Left at the other
            // vertex, the closed contact's one vertex lands off the seam and
            // the rebuilt seam line cuts across the bore.
            let station = station.rem_euclid(length);
            return Ok((station > 0.0).then_some(station));
        }
        // Bracket the root next to the seam vertex, then bisect.
        let step = length / 512.0;
        let mut bracket = None;
        for k in 1..=64_u32 {
            for direction in [1.0, -1.0] {
                let s = direction * step * f64::from(k) + station;
                if mismatch(s)?.is_sign_positive() != at_vertex.is_sign_positive() {
                    let previous = direction * step * f64::from(k - 1) + station;
                    bracket = Some((previous, s));
                    break;
                }
            }
            if bracket.is_some() {
                break;
            }
        }
        let Some((mut lo, mut hi)) = bracket else {
            return Ok(None);
        };
        let lo_positive = mismatch(lo)?.is_sign_positive();
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if mismatch(mid)?.is_sign_positive() == lo_positive {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        return Ok(Some((0.5 * (lo + hi)).rem_euclid(length)));
    }
    Ok(None)
}

/// The support as the walker must see it: with its normal on the side the
/// ball rolls, `outward` (away from the material) or inward.
///
/// A face's outward normal is its surface's normal unless the face is
/// reversed.
pub(crate) fn ball_side<'a>(
    base: &'a dyn remus_math::traits::ParametricSurface,
    flipped: &'a FlippedNormalSurface<'a>,
    face_reversed: bool,
    outward: bool,
) -> &'a dyn remus_math::traits::ParametricSurface {
    if face_reversed == outward {
        flipped
    } else {
        base
    }
}

/// A single cross-section of a rolling-ball blend: the two surface contact
/// points, the rational-quadratic arc apex (middle control point), and its
/// weight `cos(half_angle)`.
#[derive(Debug, Clone, Copy)]
pub struct BlendCrossSection {
    /// Contact point on the first surface (`u = 0` end of the arc).
    pub contact1: remus_math::vec::Point3,
    /// Arc apex / middle control point (tangent intersection).
    pub apex: remus_math::vec::Point3,
    /// Contact point on the second surface (`u = 1` end of the arc).
    pub contact2: remus_math::vec::Point3,
    /// Rational-quadratic weight of the apex (`cos(half_angle)`).
    pub weight: f64,
}

/// The one rolling-ball configuration whose walker system is singular yet
/// whose geometry is exact.
///
/// A circular edge between a plane and a coaxial convex cylinder, blended
/// with the cylinder's own radius: the ball centre sits on the axis, one
/// radius inside the plane, for every station, so the blend is a sphere and
/// its contact with the plane collapses to a single point (the pole). The
/// walker cannot solve it (its Jacobian is rank-deficient), but every section
/// is a quarter circle from the pole to the cylinder's contact circle.
///
/// This is what a fillet meets when it runs along a box edge into the band
/// an earlier fillet of the same radius left on the neighbouring edge.
#[derive(Clone, Copy, Debug)]
pub struct EqualRadiusCap {
    /// Ball centre: the point of the cylinder axis one radius inside the plane.
    pub center: Point3,
    /// The single point where every section touches the plane.
    pub pole: Point3,
    /// Foot of the axis on the plane, from which the radial directions are
    /// measured; coincides with the pole for this configuration.
    pub axis_foot: Point3,
    /// Unit axis direction of the cylinder.
    pub axis: Vec3,
    /// `true` when `surf1` is the plane (so `contact1` is the pole).
    pub plane_first: bool,
}

/// Recognise the [`EqualRadiusCap`] configuration for `edge` between `surf1`
/// and `surf2`, or `None` when the ordinary walker applies.
///
/// Requires: one plane and one cylinder whose radius equals `radius`, an
/// edge that is a circle centred on the cylinder axis and perpendicular to
/// it (so the plane is too), and a convex cylinder (material inside it). A
/// concave cylinder of the same radius is a hole the ball would fill, which
/// is not a fillet.
#[must_use]
pub fn equal_radius_cap(
    edge: &Edge,
    surf1: &FaceSurface,
    surf1_reversed: bool,
    surf2: &FaceSurface,
    surf2_reversed: bool,
    radius: f64,
    tol: remus_math::tolerance::Tolerance,
) -> Option<EqualRadiusCap> {
    if !radius.is_finite() || radius <= 0.0 {
        return None;
    }
    let EdgeCurve::Circle(circle) = edge.curve() else {
        return None;
    };
    // A full-turn rim would leave the plane touching the sphere at one point
    // only: the plane face vanishes. That is a dome, not a fillet.
    if edge.is_closed() {
        return None;
    }
    let (plane_normal, plane_reversed, cyl, cyl_reversed, plane_first) =
        if let (Some((normal, _)), Some(c)) = (plane_of(surf1), cylinder_of(surf2)) {
            (normal, surf1_reversed, c, surf2_reversed, true)
        } else if let (Some(c), Some((normal, _))) = (cylinder_of(surf1), plane_of(surf2)) {
            (normal, surf2_reversed, c, surf1_reversed, false)
        } else {
            return None;
        };
    if (cyl.radius() - radius).abs() > tol.linear {
        return None;
    }
    let axis = cyl.axis().normalize().ok()?;
    let parallel = |v: Vec3| v.normalize().is_ok_and(|u| u.dot(axis).abs() > 1.0 - 1e-9);
    if !parallel(circle.normal()) || !parallel(plane_normal) {
        return None;
    }
    let center = circle.center();
    let from_origin = center - cyl.origin();
    let off_axis = from_origin - axis * from_origin.dot(axis);
    if off_axis.length() > tol.linear {
        return None;
    }
    // Convex only: the cylinder's outward normal at the edge points away
    // from the axis.
    let (u, v) = surf_cylinder_uv(
        cyl,
        circle.center() + circle_radial(circle, 0.0) * circle.radius(),
    );
    let raw = remus_math::traits::ParametricSurface::normal(cyl, u, v);
    let outward = if cyl_reversed { -raw } else { raw };
    if outward.dot(circle_radial(circle, 0.0)) <= 0.0 {
        return None;
    }
    let plane_outward = if plane_reversed {
        -plane_normal
    } else {
        plane_normal
    };
    let plane_outward = plane_outward.normalize().ok()?;
    Some(EqualRadiusCap {
        center: center - plane_outward * radius,
        pole: center,
        axis_foot: center,
        axis,
        plane_first,
    })
}

/// `(u, v)` of `point` on `cyl`.
fn surf_cylinder_uv(cyl: &remus_math::surfaces::CylindricalSurface, point: Point3) -> (f64, f64) {
    remus_math::traits::ParametricSurface::project_point(cyl, point)
}

/// Unit radial direction of `circle` at angle `theta`.
fn circle_radial(circle: &Circle3D, theta: f64) -> Vec3 {
    let point = remus_math::traits::ParametricCurve::evaluate(circle, theta);
    (point - circle.center())
        .normalize()
        .unwrap_or_else(|_| Vec3::new(1.0, 0.0, 0.0))
}

/// Exact sections of an [`EqualRadiusCap`] at spine `fractions`.
fn equal_radius_cap_sections(
    edge_id: EdgeId,
    edge: &Edge,
    p_start: Point3,
    p_end: Point3,
    cap: &EqualRadiusCap,
    radius: f64,
    fractions: &[f64],
) -> Result<Vec<BlendCrossSection>, BlendError> {
    let domain = edge.strict_domain().map_err(crate::edge_domain_input)?;
    // Pole-to-equator: the two contact radii are perpendicular, so each
    // section is a quarter circle and its apex is the original edge point.
    let weight = std::f64::consts::FRAC_1_SQRT_2;
    let mut out = Vec::with_capacity(fractions.len());
    for &f in fractions {
        let t = (domain.1 - domain.0).mul_add(f.clamp(0.0, 1.0), domain.0);
        let apex = edge.curve().evaluate_with_endpoints(t, p_start, p_end);
        let from_foot = apex - cap.axis_foot;
        let radial = (from_foot - cap.axis * from_foot.dot(cap.axis))
            .normalize()
            .map_err(|_| BlendError::StartSolutionFailure {
                edge: edge_id,
                t: f,
            })?;
        let on_cylinder = cap.center + radial * radius;
        let (contact1, contact2) = if cap.plane_first {
            (cap.pole, on_cylinder)
        } else {
            (on_cylinder, cap.pole)
        };
        out.push(BlendCrossSection {
            contact1,
            apex,
            contact2,
            weight,
        });
    }
    Ok(out)
}

/// Compute the true rolling-ball blend cross-sections for a constant-radius
/// fillet of `edge_id`, at the requested spine `fractions` (each in `[0, 1]`).
///
/// Unlike a tangent-plane offset (`contact = p + dir·r`), this solves the
/// actual ball-tangent-to-both-surfaces constraint via the walking engine, so
/// the contacts land *on* curved neighbours (cylinders, NURBS blend faces).
/// Newton continuation seeds each station from the previous one for robustness.
///
/// `surf1`/`surf2` are the neighbour surfaces with their face `reversed` flags
/// (so plane normals point outward consistently with the walker convention).
///
/// # Errors
///
/// Returns [`BlendError`] if the spine cannot be built or Newton fails to
/// converge at a requested station.
#[allow(clippy::too_many_arguments)]
pub fn blend_cross_sections(
    topo: &Topology,
    edge_id: EdgeId,
    surf1: &remus_topology::face::FaceSurface,
    surf1_reversed: bool,
    surf2: &remus_topology::face::FaceSurface,
    surf2_reversed: bool,
    radius: f64,
    fractions: &[f64],
) -> Result<Vec<BlendCrossSection>, BlendError> {
    blend_cross_sections_on_side(
        topo,
        edge_id,
        surf1,
        surf1_reversed,
        surf2,
        surf2_reversed,
        radius,
        fractions,
        false,
    )
}

/// [`blend_cross_sections`] with the ball on a stated side of the edge.
///
/// A convex edge is rounded by a ball inside the material, a concave one by
/// a ball in the void beside it. `concave` selects the second: the ball then
/// rolls on the outward side of both supports.
///
/// # Errors
///
/// Exactly [`blend_cross_sections`]'s errors.
#[allow(clippy::too_many_arguments)]
pub fn blend_cross_sections_on_side(
    topo: &Topology,
    edge_id: EdgeId,
    surf1: &remus_topology::face::FaceSurface,
    surf1_reversed: bool,
    surf2: &remus_topology::face::FaceSurface,
    surf2_reversed: bool,
    radius: f64,
    fractions: &[f64],
    concave: bool,
) -> Result<Vec<BlendCrossSection>, BlendError> {
    use remus_math::vec::Point3;

    if !radius.is_finite() || radius <= 0.0 {
        return Err(BlendError::InvalidInput {
            reason: format!("blend radius must be finite and positive, got {radius}"),
        });
    }
    if let Some(fraction) = fractions
        .iter()
        .find(|f| !f.is_finite() || !(0.0..=1.0).contains(*f))
    {
        return Err(BlendError::InvalidInput {
            reason: format!("cross-section fraction {fraction} must be finite and in [0, 1]"),
        });
    }

    if !concave {
        let edge = topo.edge(edge_id)?;
        let tol = remus_math::tolerance::Tolerance::new();
        if let Some(cap) = equal_radius_cap(
            edge,
            surf1,
            surf1_reversed,
            surf2,
            surf2_reversed,
            radius,
            tol,
        ) {
            let p_start = topo.vertex(edge.start())?.point();
            let p_end = topo.vertex(edge.end())?.point();
            return equal_radius_cap_sections(
                edge_id, edge, p_start, p_end, &cap, radius, fractions,
            );
        }
    }

    let spine = Spine::from_single_edge(topo, edge_id)?;
    let len = spine.length();

    let mut adapter1 = None;
    let mut adapter2 = None;
    let base1 = surface_ref_or_adapter(surf1, &mut adapter1);
    let base2 = surface_ref_or_adapter(surf2, &mut adapter2);
    // The walker places the ball centre on the `+normal` side of each surface,
    // so a convex edge feeds it INWARD (toward-material) normals, or it solves
    // the external common-tangent branch (fillet outside the solid), and a
    // concave edge the outward ones. The face's outward normal equals the
    // surface normal when the face is not reversed.
    let flip1 = FlippedNormalSurface::new(base1);
    let flip2 = FlippedNormalSurface::new(base2);
    let ps1 = ball_side(base1, &flip1, surf1_reversed, concave);
    let ps2 = ball_side(base2, &flip2, surf2_reversed, concave);

    let blend = ConstRadBlend { radius };
    let walker = Walker::new(&blend, ps1, ps2, &spine, topo, WalkerConfig::default());

    let mut out = Vec::with_capacity(fractions.len());
    let mut prev: Option<crate::blend_func::BlendParams> = None;
    for &f in fractions {
        let s = f.clamp(0.0, 1.0) * len;
        let (params, sec) =
            walker
                .solve_section(s, prev)
                .ok_or(BlendError::StartSolutionFailure {
                    edge: edge_id,
                    t: f,
                })?;
        prev = Some(params);

        let half_angle = sec.half_angle();
        let w = half_angle.cos();
        let midpoint = Point3::new(
            (sec.p1.x() + sec.p2.x()) * 0.5,
            (sec.p1.y() + sec.p2.y()) * 0.5,
            (sec.p1.z() + sec.p2.z()) * 0.5,
        );
        // Apex at the tangent intersection (r/cos θ from the centre), matching
        // `approximate_blend_surface`. Falls back to the chord midpoint when the
        // arc approaches a half-turn (cos θ → 0).
        let apex = if w.abs() > 1e-15 {
            let scale = 1.0 / (w * w);
            Point3::new(
                sec.center.x() + (midpoint.x() - sec.center.x()) * scale,
                sec.center.y() + (midpoint.y() - sec.center.y()) * scale,
                sec.center.z() + (midpoint.z() - sec.center.z()) * scale,
            )
        } else {
            midpoint
        };

        out.push(BlendCrossSection {
            contact1: sec.p1,
            apex,
            contact2: sec.p2,
            weight: w,
        });
    }
    Ok(out)
}

/// Flip the normal of a `Plane` surface to account for face reversal.
///
/// For non-plane surfaces, returns a clone unchanged — the walker already
/// accounts for orientation through the `ParametricSurface` trait.
fn orient_plane_surface(
    surface: &remus_topology::face::FaceSurface,
) -> remus_topology::face::FaceSurface {
    match surface {
        remus_topology::face::FaceSurface::Plane { normal, d } => {
            remus_topology::face::FaceSurface::Plane {
                normal: -*normal,
                d: -*d,
            }
        }
        other => other.clone(),
    }
}

/// Build a degree-1 NURBS curve from section contact points.
pub(crate) fn sections_to_contact_curve(
    sections: &[crate::section::CircSection],
    pick: fn(&crate::section::CircSection) -> remus_math::vec::Point3,
) -> Result<remus_math::nurbs::curve::NurbsCurve, BlendError> {
    let pts: Vec<remus_math::vec::Point3> = sections.iter().map(pick).collect();
    if pts.len() < 2 {
        return Err(BlendError::Math(remus_math::MathError::EmptyInput));
    }
    let n = pts.len();
    let degree = 1.min(n - 1);
    let mut knots = vec![0.0; degree + 1];
    if n > 2 {
        for i in 1..n - 1 {
            #[allow(clippy::cast_precision_loss)]
            knots.push(i as f64 / (n - 1) as f64);
        }
    }
    knots.extend(vec![1.0; degree + 1]);
    let weights = vec![1.0; n];
    let curve = remus_math::nurbs::curve::NurbsCurve::new(degree, knots, pts, weights)?;
    Ok(curve)
}

/// Parameter periods `(u, v)` of a support surface.
/// A chamfer along a closed rim between a planar cap and a NURBS tube closed
/// round the rim (the end of an in-place helical sweep of a circle), or
/// `None` for any other configuration.
///
/// No analytic construction applies, so the band is walked: at every
/// station the contacts sit in the spine's normal plane at the requested
/// setbacks from the edge ([`crate::blend_func::ChamferBlend`]), each
/// section seeded from the rolling ball of radius `d1` there. The walk
/// starts where the tube contact meets the tube's own seam (as a fillet's
/// does) and is resampled into C¹ cubic contacts measured on their supports
/// ([`crate::closed_walk`]); every section is a straight chord, so the band
/// is ruled. [`assemble_closed_walking_rim`] then builds it like a fillet
/// band.
///
/// # Errors
///
/// Walking or fitting failures, and topology lookups.
pub(crate) fn closed_walked_chamfer_stripe(
    topo: &Topology,
    spine: &Spine,
    face1: FaceId,
    face2: FaceId,
    d1: f64,
    d2: f64,
) -> Result<Option<StripeResult>, BlendError> {
    use crate::blend_func::ChamferBlend;

    let face1_data = topo.face(face1)?;
    let face2_data = topo.face(face2)?;
    let (surf1, surf2) = (face1_data.surface().clone(), face2_data.surface().clone());
    let plane_tube = matches!(surf1, FaceSurface::Plane { .. }) && closed_nurbs_tube(&surf2)
        || closed_nurbs_tube(&surf1) && matches!(surf2, FaceSurface::Plane { .. });
    if !spine.is_closed() || spine.length() <= 0.0 || !plane_tube {
        return Ok(None);
    }
    let Some(frames) = analytic::edge_material_frames(topo, spine, face1, face2)? else {
        return Ok(None);
    };
    let Some(concave) = frames.concave() else {
        return Ok(None);
    };
    let mut adapter1 = None;
    let mut adapter2 = None;
    let base1 = surface_ref_or_adapter(&surf1, &mut adapter1);
    let base2 = surface_ref_or_adapter(&surf2, &mut adapter2);
    let flipped1 = FlippedNormalSurface::new(base1);
    let flipped2 = FlippedNormalSurface::new(base2);
    let ps1 = ball_side(base1, &flipped1, face1_data.is_reversed(), concave);
    let ps2 = ball_side(base2, &flipped2, face2_data.is_reversed(), concave);
    let config = WalkerConfig {
        tol_3d: 5.0 * remus_math::tolerance::Tolerance::new().linear,
        max_step_fraction: 0.01,
        ..WalkerConfig::default()
    };
    let ball = ConstRadBlend { radius: d1 };
    let chamfer = ChamferBlend { d1, d2 };

    // A chamfer section from the guide point alone is singular (both
    // setback directions vanish there); the ball of radius `d1` touches each
    // face about that far from the edge and seeds it.
    let seeded = |spine: &Spine, s: f64| -> Result<crate::blend_func::BlendParams, BlendError> {
        let seed = Walker::new(&ball, ps1, ps2, spine, topo, config).find_start(s)?;
        Walker::new(&chamfer, ps1, ps2, spine, topo, config)
            .solve_section(s, Some(seed))
            .map(|(params, _)| params)
            .ok_or_else(|| BlendError::StartSolutionFailure {
                edge: spine.edges()[0],
                t: s / spine.length(),
            })
    };
    let origin = support_seam_origin_with(
        &|s| seeded(spine, s),
        topo,
        spine,
        [face1, face2],
        [ps1, ps2],
    )?;
    let spine = origin.map_or_else(|| spine.clone(), |origin| spine.clone().with_origin(origin));
    let walker = Walker::new(&chamfer, ps1, ps2, &spine, topo, config);
    let start = seeded(&spine, 0.0)?;
    let mut walked = walker.walk(start, 0.0, spine.length())?.sections;
    // The walk closes on its first section: close it exactly, as the fillet
    // band does.
    if let (Some(first), Some(last)) = (walked.first().cloned(), walked.last_mut()) {
        let closure = (last.p1 - first.p1)
            .length()
            .max((last.p2 - first.p2).length());
        if closure > 10.0 * config.tol_3d {
            return Err(BlendError::WalkingFailure {
                edge: spine.edges()[0],
                t: 1.0,
                residual: closure,
            });
        }
        last.p1 = first.p1;
        last.p2 = first.p2;
        last.center = first.center;
    }
    let fit = crate::closed_walk::fit_closed_walk(
        &walker,
        &walked,
        [
            (ps1, support_periods(&surf1)),
            (ps2, support_periods(&surf2)),
        ],
    )?;
    Ok(Some(StripeResult {
        stripe: Stripe {
            spine,
            surface: FaceSurface::Nurbs(fit.surface),
            pcurve1: fit.pcurve1,
            pcurve2: fit.pcurve2,
            contact1: fit.contact1,
            contact2: fit.contact2,
            face1,
            face2,
            sections: fit.sections,
        },
        new_edges: Vec::new(),
    }))
}

fn support_periods(face_surface: &FaceSurface) -> (Option<f64>, Option<f64>) {
    match face_surface {
        FaceSurface::Cylinder(_) | FaceSurface::Cone(_) | FaceSurface::Sphere(_) => {
            (Some(std::f64::consts::TAU), None)
        }
        FaceSurface::Torus(_) => (Some(std::f64::consts::TAU), Some(std::f64::consts::TAU)),
        FaceSurface::Nurbs(surface) => {
            let u_period = surface
                .is_periodic_u()
                .then(|| surface.domain_u().1 - surface.domain_u().0);
            let v_period = surface
                .is_periodic_v()
                .then(|| surface.domain_v().1 - surface.domain_v().0);
            (u_period, v_period)
        }
        FaceSurface::Plane { .. } => (None, None),
    }
}

/// Build a PCurve by projecting every contact control point onto the support.
///
/// Angular coordinates are unwrapped before constructing the UV NURBS. This
/// preserves a closed contact's full turn instead of collapsing its coincident
/// endpoints into a zero-length line at the parameter seam.
fn build_pcurve_from_contact(
    surf: &dyn remus_math::traits::ParametricSurface,
    face_surface: &FaceSurface,
    contact: &remus_math::nurbs::curve::NurbsCurve,
) -> Result<remus_math::curves2d::Curve2D, BlendError> {
    let (u_period, v_period) = support_periods(face_surface);
    let mut points: Vec<Point2> = Vec::with_capacity(contact.control_points().len());
    for point in contact.control_points() {
        let (mut u, mut v) = surf.project_point(*point);
        if let Some(previous) = points.last() {
            if let Some(period) = u_period {
                u = unwrap_periodic(u, previous.x(), period);
            }
            if let Some(period) = v_period {
                v = unwrap_periodic(v, previous.y(), period);
            }
        }
        points.push(Point2::new(u, v));
    }
    Ok(Curve2D::Nurbs(NurbsCurve2D::new(
        contact.degree(),
        contact.knots().to_vec(),
        points,
        contact.weights().to_vec(),
    )?))
}

fn unwrap_periodic(value: f64, previous: f64, period: f64) -> f64 {
    value - period * ((value - previous) / period).round()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_topology::adjacency::AdjacencyIndex;
    use remus_topology::face::FaceSurface;
    use remus_topology::test_utils::make_unit_cube_manifold;

    #[test]
    fn straight_spine_end_arc_stores_selected_quarter_turn_authority() {
        let mut topo = Topology::new();
        let center = Point3::new(0.0, 0.0, 0.0);
        let first = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let second = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), 1e-7));
        let diagonal = 0.5_f64.sqrt();
        let selected_midpoint = Point3::new(diagonal, diagonal, 0.0);

        let arc = make_end_arc(
            &mut topo,
            first,
            second,
            center,
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            selected_midpoint,
        )
        .unwrap()
        .expect("quarter-turn end arc");
        let edge = topo.edge(arc).unwrap();
        let range = edge.strict_domain().unwrap();
        assert!((range.1 - range.0 - std::f64::consts::FRAC_PI_2).abs() < 1e-12);

        let start = topo.vertex(edge.start()).unwrap().point();
        let end = topo.vertex(edge.end()).unwrap().point();
        assert!(
            (edge.curve().evaluate_with_endpoints(range.0, start, end) - start).length() < 1e-12
        );
        assert!((edge.curve().evaluate_with_endpoints(range.1, start, end) - end).length() < 1e-12);
        let midpoint =
            edge.curve()
                .evaluate_with_endpoints(f64::midpoint(range.0, range.1), start, end);
        assert!((midpoint - selected_midpoint).length() < 1e-12);
    }

    #[test]
    fn an_oblique_caps_ellipse_takes_only_wires_in_its_plane() {
        // A quarter of the ellipse an oblique cap cuts from a fillet cylinder
        // (semi-axes 4 and 1) in the plane z = 0. A wire in that plane is its
        // cap; one whose vertices stand 0.5 off it, well within the major
        // radius, is some other face's and must not take the arc.
        let mut topo = Topology::new();
        let x = Vec3::new(1.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 1.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let ellipse =
            remus_math::curves::Ellipse3D::with_axes(Point3::new(0.0, 0.0, 0.0), z, 4.0, 1.0, x, y)
                .unwrap();
        let from = topo.add_vertex(Vertex::new(Point3::new(4.0, 0.0, 0.0), 1e-7));
        let to = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), 1e-7));
        let arc = crate::builder_utils::add_certified_curve_edge(
            &mut topo,
            from,
            to,
            EdgeCurve::Ellipse(ellipse),
            (0.0, std::f64::consts::FRAC_PI_2),
        )
        .unwrap();
        let wire = |topo: &mut Topology, height: f64| {
            let corner = topo.add_vertex(Vertex::new(Point3::new(4.0, 1.0, height), 1e-7));
            [
                topo.add_edge(Edge::new(from, corner, EdgeCurve::Line)),
                topo.add_edge(Edge::new(corner, to, EdgeCurve::Line)),
            ]
            .map(|edge| OrientedEdge::new(edge, true))
        };
        let on = wire(&mut topo, 0.0);
        let off = wire(&mut topo, 0.5);
        assert!(wire_in_arc_plane(&topo, &on, arc, z).unwrap());
        assert!(!wire_in_arc_plane(&topo, &off, arc, z).unwrap());
    }

    #[test]
    fn stitch_end_ignores_a_stale_non_face_wire() {
        // The trimmer's `propagate_split` rewrites the stale 2D profile wire
        // alongside face wires, so it can present the same corner run and win
        // the arena-order race: in production the sketch wire predates the cap
        // wires. `stitch_end` must only consider wires bound to the solid
        // under construction. The decoy lead-in keeps the stale run below the
        // whole-loop veto so it genuinely competes (verified by neutering the
        // gate and watching this test fail).
        let mut topo = Topology::new();
        // Shared corner vertices, minted first so the stale wire below
        // precedes every live wire in arena order.
        let va = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let vmid = topo.add_vertex(Vertex::new(Point3::new(2.0, 0.0, 0.0), 1e-7));
        let vb = topo.add_vertex(Vertex::new(Point3::new(2.0, 1.0, 0.0), 1e-7));
        // Stale doppelganger first: same vertex ids, own edges, no face.
        let decoy_vertex = topo.add_vertex(Vertex::new(Point3::new(-1.0, -1.0, 0.0), 1e-7));
        let stale_decoy = topo.add_edge(Edge::new(decoy_vertex, va, EdgeCurve::Line));
        let stale_edge_a = topo.add_edge(Edge::new(va, vmid, EdgeCurve::Line));
        let stale_edge_b = topo.add_edge(Edge::new(vmid, vb, EdgeCurve::Line));
        let stale_wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(stale_decoy, true),
                    OrientedEdge::new(stale_edge_a, true),
                    OrientedEdge::new(stale_edge_b, true),
                ],
                false,
            )
            .unwrap(),
        );
        // Live cap face on z = 0 whose wire runs
        // (0,0,0) -> va -> vmid -> vb -> (0,1,0) -> close.
        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v3 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), 1e-7));
        let live_edge_0 = topo.add_edge(Edge::new(v0, va, EdgeCurve::Line));
        let live_edge_1 = topo.add_edge(Edge::new(va, vmid, EdgeCurve::Line));
        let live_edge_2 = topo.add_edge(Edge::new(vmid, vb, EdgeCurve::Line));
        let live_edge_3 = topo.add_edge(Edge::new(vb, v3, EdgeCurve::Line));
        let live_edge_4 = topo.add_edge(Edge::new(v3, v0, EdgeCurve::Line));
        let wire_id = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(live_edge_0, true),
                    OrientedEdge::new(live_edge_1, true),
                    OrientedEdge::new(live_edge_2, true),
                    OrientedEdge::new(live_edge_3, true),
                    OrientedEdge::new(live_edge_4, true),
                ],
                true,
            )
            .unwrap(),
        );
        let face_id = topo.add_face(Face::new(
            wire_id,
            Vec::new(),
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        // Production-style circle arc over the live corner in the cap plane.
        let arc_mid = Point3::new(
            f64::midpoint(
                topo.vertex(va).unwrap().point().x(),
                topo.vertex(vb).unwrap().point().x(),
            ),
            f64::midpoint(
                topo.vertex(va).unwrap().point().y(),
                topo.vertex(vb).unwrap().point().y(),
            ),
            0.0,
        );
        let corner_point = topo.vertex(vmid).unwrap().point();
        let arc_center = Point3::new(
            2.0 * arc_mid.x() - corner_point.x(),
            2.0 * arc_mid.y() - corner_point.y(),
            0.0,
        );
        let arc_radius = (topo.vertex(va).unwrap().point() - arc_center).length();
        let arc_circle =
            remus_math::curves::Circle3D::new(arc_center, Vec3::new(0.0, 0.0, 1.0), arc_radius)
                .unwrap();
        let va_point = topo.vertex(va).unwrap().point();
        let vb_point = topo.vertex(vb).unwrap().point();
        let start_parameter = arc_circle.project(va_point);
        let end_parameter = start_parameter
            + (arc_circle.project(vb_point) - start_parameter).rem_euclid(std::f64::consts::TAU);
        let arc = crate::builder_utils::add_certified_curve_edge(
            &mut topo,
            va,
            vb,
            EdgeCurve::Circle(arc_circle),
            (start_parameter, end_parameter),
        )
        .unwrap();
        // Spine edge far away so the exclusion never fires on the test wires.
        let spine_vertex = topo.add_vertex(Vertex::new(Point3::new(9.0, 9.0, 0.0), 1e-7));
        let spine_edge = topo.add_edge(Edge::new(spine_vertex, spine_vertex, EdgeCurve::Line));
        // A second eligible cap must lose to the earlier wire, regardless
        // of the hash set's iteration order.
        let later_wire = topo.add_wire(topo.wire(wire_id).unwrap().clone());
        let later_face = topo.add_face(Face::new(
            later_wire,
            Vec::new(),
            topo.face(face_id).unwrap().surface().clone(),
        ));
        let mut live = std::collections::HashSet::new();
        live.insert(later_wire);
        live.insert(wire_id);
        let mut scope = EditScope::new(&topo, [later_face, face_id]).unwrap();
        let mut replacements = DetHashMap::default();
        let patched = stitch_end(
            &mut topo,
            &[spine_edge],
            vmid,
            arc,
            va,
            va,
            vb,
            Vec3::new(0.0, 0.0, -1.0),
            &live,
            &mut scope.edit(&mut replacements),
        )
        .unwrap();
        assert!(
            patched.is_none(),
            "a two-edge run through a third vertex replaces in place without a patch face"
        );
        assert_eq!(
            topo.wire(stale_wire).unwrap().edges().len(),
            3,
            "the stale wire must be untouched"
        );
        assert!(
            !replacements.contains_key(&later_face),
            "first eligible wire wins"
        );
        // The cap takes the arc in a copy; the input cap keeps its corner.
        let cap = replacements[&face_id];
        assert!(
            topo.wire(topo.face(cap).unwrap().outer_wire())
                .unwrap()
                .edges()
                .iter()
                .any(|oe| oe.edge() == arc),
            "the cap copy must carry the arc"
        );
        assert_eq!(topo.face(face_id).unwrap().outer_wire(), wire_id);
        assert_eq!(
            topo.wire(wire_id).unwrap().edges().len(),
            5,
            "the input cap wire must be untouched"
        );
    }

    #[test]
    fn stitch_end_corner_patch_uses_last_live_sub_edges_in_arena_order() {
        let mut topo = Topology::new();
        let v = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let c1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let c2 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), 1e-7));
        let mut sub = |contact| {
            let edge = topo.add_edge(Edge::new(v, contact, EdgeCurve::Line));
            let wire =
                topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], false).unwrap());
            let face = topo.add_face(Face::new(
                wire,
                Vec::new(),
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    d: 0.0,
                },
            ));
            (edge, wire, face)
        };
        // Earlier and later live duplicates pin the fallback's last-match
        // rule. Foreign duplicates on both sides must never compete.
        sub(c1);
        sub(c2);
        let first1 = sub(c1);
        let first2 = sub(c2);
        let last1 = sub(c1);
        let last2 = sub(c2);
        let foreign1 = sub(c1);
        let foreign2 = sub(c2);
        let live = [first1.1, last2.1, first2.1, last1.1].into_iter().collect();
        let mut scope = EditScope::new(&topo, [last2.2, first1.2, last1.2, first2.2]).unwrap();
        let arc = make_end_arc(
            &mut topo,
            c1,
            c2,
            Point3::new(1.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Point3::new(0.0, 0.0, 0.0),
        )
        .unwrap()
        .unwrap();
        let mut replacements = DetHashMap::default();
        let patch = stitch_end(
            &mut topo,
            &[],
            v,
            arc,
            c1,
            c1,
            c2,
            Vec3::new(0.0, 0.0, 1.0),
            &live,
            &mut scope.edit(&mut replacements),
        )
        .unwrap()
        .unwrap();
        let wire = topo.wire(topo.face(patch).unwrap().outer_wire()).unwrap();
        let edges: Vec<_> = wire.edges().iter().map(OrientedEdge::edge).collect();
        assert_eq!(edges, [arc, last1.0, last2.0]);
        assert!(!edges.contains(&foreign1.0) && !edges.contains(&foreign2.0));
        assert!(replacements.is_empty());
    }

    #[test]
    fn blend_lookup_work_is_independent_of_unrelated_arena_contents() {
        fn run(padding: usize) -> (usize, usize) {
            let mut topo = Topology::new();
            // Coincident bodies precede and follow the input: neither their
            // geometry nor their insertion order makes them candidates.
            for _ in 0..padding {
                let _ = make_unit_cube_manifold(&mut topo);
            }
            let input = make_unit_cube_manifold(&mut topo);
            for _ in 0..padding {
                let _ = make_unit_cube_manifold(&mut topo);
            }
            let edge = remus_topology::explorer::solid_edges(&topo, input).unwrap()[0];
            crate::body_edit::lookup_work::take();
            let mut builder = FilletBuilder::new(&mut topo, input);
            builder.add_edges(&[edge], 0.1);
            let result = builder.build().unwrap();
            let work = crate::body_edit::lookup_work::take();
            assert_eq!(result.succeeded, vec![edge]);
            assert!(result.failed.is_empty());
            assert!(!result.is_partial);
            assert_eq!(
                remus_topology::explorer::solid_faces(&topo, result.solid)
                    .unwrap()
                    .len(),
                7
            );
            assert!(work.0 > 0 && work.1 > 0, "both lookup paths must run");
            work
        }
        let baseline = run(0);
        for padding in [1, 64, 1024] {
            assert_eq!(run(padding), baseline, "padding bodies per side: {padding}");
        }
    }

    #[test]
    fn fillet_builder_empty_edges_error() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);

        let builder = FilletBuilder::new(&mut topo, solid);
        let result = builder.build();
        assert!(result.is_err(), "empty edge set should produce an error");
    }

    #[test]
    fn fillet_builder_plane_plane_box_edge() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);

        let adjacency = AdjacencyIndex::build(&topo, solid).unwrap();
        let shell_id = topo.solid(solid).unwrap().outer_shell();
        let faces = topo.shell(shell_id).unwrap().faces().to_vec();

        let mut target_edge = None;
        'outer: for &fid in &faces {
            let face = topo.face(fid).unwrap();
            let wire = topo.wire(face.outer_wire()).unwrap();
            for oe in wire.edges() {
                let adj = adjacency.faces_for_edge(oe.edge());
                if adj.len() == 2 {
                    target_edge = Some(oe.edge());
                    break 'outer;
                }
            }
        }
        let target_edge = target_edge.expect("cube should have manifold edges");

        let original_face_count = faces.len();
        let mut builder = FilletBuilder::new(&mut topo, solid);
        builder.add_edges(&[target_edge], 0.1);
        let result = builder.build().expect("fillet build should succeed");

        let result_solid = topo.solid(result.solid).unwrap();
        let result_shell = topo.shell(result_solid.outer_shell()).unwrap();

        // More faces than the original (6 original + 1 blend, minus possibly trimmed).
        assert!(
            result_shell.faces().len() > original_face_count,
            "expected more faces after fillet: got {}, original {}",
            result_shell.faces().len(),
            original_face_count,
        );

        assert!(result.succeeded.contains(&target_edge));
        assert!(result.failed.is_empty());
        assert!(!result.is_partial);

        let mut found_cylinder = false;
        for &fid in result_shell.faces() {
            let face = topo.face(fid).unwrap();
            if matches!(face.surface(), FaceSurface::Cylinder(_)) {
                found_cylinder = true;
            }
        }
        assert!(
            found_cylinder,
            "fillet should produce a cylindrical blend surface"
        );
    }

    #[test]
    fn generic_walk_keeps_its_end_policy_through_cap_scheduling_and_recheck() {
        use remus_math::curves::{Circle3D, Ellipse3D};
        use remus_math::surfaces::CylindricalSurface;
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let adjacency = AdjacencyIndex::build(&topo, solid).unwrap();
        let edge = remus_topology::explorer::solid_edges(&topo, solid).unwrap()[0];
        let spine = Spine::from_single_edge(&topo, edge).unwrap();
        let law = RadiusLaw::Custom(Box::new(|t| 0.1 + 0.05 * t * t));
        let mut item = compute_stripe_for_spine(&topo, &adjacency, spine, &law, false).unwrap();

        // Exercise the generic result on a closed branch with an oblique
        // stock end. Only the supports, closure and surface kind enter
        // scheduling. The circular-end check would reject the ellipse
        // before inspecting either contact curve.
        let mut ring = |curve: EdgeCurve, p| {
            let v = topo.add_vertex(Vertex::new(p, 1e-7));
            let mut edge = Edge::new(v, v, curve);
            edge.set_trim(Some((0., std::f64::consts::TAU)));
            let e = topo.add_edge(edge);
            topo.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap())
        };
        let x = Vec3::new(1., 0., 0.);
        let z = Vec3::new(0., 0., 1.);
        let origin = Point3::new(0., 0., 0.);
        let oblique = Ellipse3D::new(origin + x * 15., x + z, 6. * 2f64.sqrt(), 6.).unwrap();
        let end = ring(EdgeCurve::Ellipse(oblique.clone()), oblique.evaluate(0.));
        let cap = Circle3D::new(origin + z * 14., z, 3.).unwrap();
        let rim = ring(EdgeCurve::Circle(cap.clone()), cap.evaluate(0.));
        let stock = CylindricalSurface::new(origin, x, 6.).unwrap();
        let wall = topo.add_face(Face::new(end, vec![rim], FaceSurface::Cylinder(stock)));
        let branch = topo.add_face(Face::new(
            rim,
            vec![],
            FaceSurface::Cylinder(CylindricalSurface::new(origin, z, 3.).unwrap()),
        ));
        let ring_edge = topo.wire(rim).unwrap().edges()[0].edge();
        let stripe = &mut item.result.stripe;
        stripe.spine = Spine::from_single_edge(&topo, ring_edge).unwrap();
        stripe.face1 = wall;
        stripe.face2 = branch;
        let walls = HashSet::from([wall]);
        let mut replacements = DetHashMap::default();
        let new_wall = topo.add_face(topo.face(wall).unwrap().clone());
        replacements.insert(wall, new_wall);
        assert!(!item.after_caps(&topo, &walls).unwrap());
        item.recheck_ends(&topo, &replacements).unwrap();

        item.policy = EndPolicy::TransverseFit;
        assert!(item.after_caps(&topo, &walls).unwrap());
        assert!(
            matches!(item.recheck_ends(&topo,&replacements),Err(BlendError::TrimmingFailure{face}) if face==new_wall)
        );
    }

    #[test]
    fn stripe_walk_preserves_custom_law_instead_of_linearizing_endpoints() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let adjacency = AdjacencyIndex::build(&topo, solid).unwrap();
        let edge = remus_topology::explorer::solid_edges(&topo, solid).unwrap()[0];
        let spine = Spine::from_single_edge(&topo, edge).unwrap();
        let law = RadiusLaw::Custom(Box::new(|t| 0.1 + 0.05 * t * t));

        let result = compute_stripe_for_spine(&topo, &adjacency, spine, &law, false)
            .unwrap()
            .result;
        let interior = result
            .stripe
            .sections
            .iter()
            .find(|section| section.t > 0.05 && section.t < 0.95)
            .unwrap();
        let expected = law.evaluate(interior.t);
        let endpoint_linear = 0.1 + 0.05 * interior.t;
        assert!((interior.radius - expected).abs() < 1e-9);
        assert!((interior.radius - endpoint_linear).abs() > 1e-4);
    }

    #[test]
    fn fillet_builder_refuses_invalid_law_before_topology_allocation() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let edge = remus_topology::explorer::solid_edges(&topo, solid).unwrap()[0];
        let before = (
            topo.num_vertices(),
            topo.num_edges(),
            topo.num_wires(),
            topo.num_faces(),
            topo.num_shells(),
            topo.num_solids(),
        );

        let mut builder = FilletBuilder::new(&mut topo, solid);
        builder.add_edges_with_law(
            &[edge],
            RadiusLaw::SCurve {
                start: 0.1,
                end: 0.0,
            },
        );
        assert!(matches!(
            builder.build(),
            Err(BlendError::InvalidInput { .. })
        ));
        assert_eq!(
            before,
            (
                topo.num_vertices(),
                topo.num_edges(),
                topo.num_wires(),
                topo.num_faces(),
                topo.num_shells(),
                topo.num_solids(),
            )
        );
    }

    #[test]
    fn fillet_builder_does_not_validate_an_unused_empty_edge_law() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let edge = remus_topology::explorer::solid_edges(&topo, solid).unwrap()[0];

        let mut builder = FilletBuilder::new(&mut topo, solid);
        builder.add_edges_with_law(&[], RadiusLaw::Constant(f64::NAN));
        builder.add_edges(&[edge], 0.1);
        let result = builder.build().unwrap();
        assert_eq!(result.succeeded, vec![edge]);
    }

    #[test]
    fn fillet_builder_records_failed_edges() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);

        let v0 = topo.add_vertex(remus_topology::vertex::Vertex::new(
            remus_math::vec::Point3::new(10.0, 10.0, 10.0),
            1e-7,
        ));
        let v1 = topo.add_vertex(remus_topology::vertex::Vertex::new(
            remus_math::vec::Point3::new(11.0, 10.0, 10.0),
            1e-7,
        ));
        let fake_edge = topo.add_edge(remus_topology::edge::Edge::new(
            v0,
            v1,
            remus_topology::edge::EdgeCurve::Line,
        ));

        let mut builder = FilletBuilder::new(&mut topo, solid);
        builder.add_edges(&[fake_edge], 0.2);
        let result = builder.build().expect("build should succeed (partial)");

        assert!(result.failed.len() == 1);
        assert_eq!(result.failed[0].0, fake_edge);
        assert!(result.is_partial);
        // With no successes, the original solid is returned.
        assert_eq!(result.solid, solid);
    }
}

/// Closed-rim fillets against the rolling-ball closed form (B19 survivor
/// tranche, 2026-09-25 run). A ball of radius `r` rolled around a circular rim
/// of a body of revolution sweeps a torus whose tube-centre circle, contact
/// circles and outward side all follow from the two support surfaces alone;
/// nothing here compares against earlier output.
#[cfg(test)]
mod closed_rim_oracles {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_math::surfaces::{ConicalSurface, CylindricalSurface};
    use remus_topology::adjacency::AdjacencyIndex;
    use remus_topology::explorer::solid_faces;

    const TOL: f64 = 1e-7;

    /// A solid of revolution about +z through the `(radius, z)` rings, bottom
    /// to top: a cylinder or cone wall between consecutive rings (the same
    /// surface conventions as the primitive builders) and a plane cap at each
    /// end. Returns the solid and the rings' closed circle edges.
    fn revolved_stack(topo: &mut Topology, rings: &[(f64, f64)]) -> (SolidId, Vec<EdgeId>) {
        let z_axis = Vec3::new(0.0, 0.0, 1.0);
        let mut vertices = Vec::new();
        let mut circles = Vec::new();
        for &(radius, z) in rings {
            let v = topo.add_vertex(Vertex::new(Point3::new(radius, 0.0, z), TOL));
            let circle = Circle3D::new(Point3::new(0.0, 0.0, z), z_axis, radius).unwrap();
            let start = circle.project(Point3::new(radius, 0.0, z));
            let mut edge = Edge::new(v, v, EdgeCurve::Circle(circle));
            edge.set_trim(Some((start, start + std::f64::consts::TAU)));
            vertices.push(v);
            circles.push(topo.add_edge(edge));
        }
        let mut faces = Vec::new();
        for i in 0..rings.len() - 1 {
            let ((r_lo, z_lo), (r_hi, z_hi)) = (rings[i], rings[i + 1]);
            let surface = if (r_lo - r_hi).abs() < TOL {
                FaceSurface::Cylinder(
                    CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), z_axis, r_lo).unwrap(),
                )
            } else {
                // Apex beyond the small end, axis pointing from apex to base.
                let (r_big, r_small, z_big, z_small) = if r_lo > r_hi {
                    (r_lo, r_hi, z_lo, z_hi)
                } else {
                    (r_hi, r_lo, z_hi, z_lo)
                };
                let sign = (z_big - z_small).signum();
                let to_apex = r_small * (z_small - z_big).abs() / (r_big - r_small);
                let apex = Point3::new(0.0, 0.0, z_small - sign * to_apex);
                let half_angle = (to_apex + (z_small - z_big).abs()).atan2(r_big);
                FaceSurface::Cone(
                    ConicalSurface::new(apex, Vec3::new(0.0, 0.0, sign), half_angle).unwrap(),
                )
            };
            let seam = topo.add_edge(Edge::new(vertices[i], vertices[i + 1], EdgeCurve::Line));
            let wire = Wire::new(
                vec![
                    OrientedEdge::new(circles[i], true),
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(circles[i + 1], false),
                    OrientedEdge::new(seam, false),
                ],
                true,
            )
            .unwrap();
            let wid = topo.add_wire(wire);
            faces.push(topo.add_face(Face::new(wid, vec![], surface)));
        }
        let (_, z_bottom) = rings[0];
        let (_, z_top) = rings[rings.len() - 1];
        for (edge, forward, normal_z, z) in [
            (circles[0], false, -1.0, z_bottom),
            (circles[rings.len() - 1], true, 1.0, z_top),
        ] {
            let wire = Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap();
            let wid = topo.add_wire(wire);
            faces.push(topo.add_face(Face::new(
                wid,
                vec![],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, normal_z),
                    d: normal_z * z,
                },
            )));
        }
        let shell = topo.add_shell(Shell::new(faces).unwrap());
        (topo.add_solid(Solid::new(shell, vec![])), circles)
    }

    /// The single toroidal face of a filleted body, with its reversed flag.
    fn torus_band(topo: &Topology, solid: SolidId) -> (ToroidalSurface, bool) {
        let bands: Vec<_> = solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .filter_map(|f| {
                let face = topo.face(f).unwrap();
                if let FaceSurface::Torus(t) = face.surface() {
                    Some((t.clone(), face.is_reversed()))
                } else {
                    None
                }
            })
            .collect();
        assert_eq!(bands.len(), 1, "expected exactly one exact toroidal band");
        bands.into_iter().next().unwrap()
    }

    /// Every closed circle edge of the result, as `(centre z, radius)`.
    fn circle_edges(topo: &Topology, solid: SolidId) -> Vec<(f64, f64)> {
        let mut out = Vec::new();
        for f in solid_faces(topo, solid).unwrap() {
            let face = topo.face(f).unwrap();
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oe in topo.wire(wid).unwrap().edges() {
                    if let EdgeCurve::Circle(c) = topo.edge(oe.edge()).unwrap().curve() {
                        out.push((c.center().z(), c.radius()));
                    }
                }
            }
        }
        out
    }

    fn has_circle(circles: &[(f64, f64)], z: f64, radius: f64) -> bool {
        circles
            .iter()
            .any(|&(cz, cr)| (cz - z).abs() < 1e-6 && (cr - radius).abs() < 1e-6)
    }

    /// The torus carries the rolling ball: axis ±z through the origin, tube
    /// centre at height `zc`, major radius `rho_c`, minor radius `r`.
    fn assert_rolling_ball_torus(t: &ToroidalSurface, zc: f64, rho_c: f64, r: f64) {
        let c = t.center();
        assert!(
            c.x().abs() < 1e-9 && c.y().abs() < 1e-9,
            "centre off axis: {c:?}"
        );
        assert!(
            (c.z() - zc).abs() < 1e-6,
            "tube centre height {} vs {zc}",
            c.z()
        );
        assert!(
            (t.major_radius() - rho_c).abs() < 1e-6,
            "major {} vs {rho_c}",
            t.major_radius()
        );
        assert!(
            (t.minor_radius() - r).abs() < 1e-9,
            "minor {} vs {r}",
            t.minor_radius()
        );
        assert!(
            (t.z_axis().z().abs() - 1.0).abs() < 1e-12,
            "axis {:?}",
            t.z_axis()
        );
    }

    /// For a convex rim the ball sits inside the material, so the body's
    /// outward normal on the band points from the ball centre to the surface.
    /// Checked at the point halfway (in angle) between the two contacts.
    fn assert_band_faces_away_from_ball(
        t: &ToroidalSurface,
        reversed: bool,
        ball_centre: Point3,
        mid_dir: Vec3,
        r: f64,
    ) {
        let p = ball_centre + mid_dir * r;
        let (u, v) = t.project_point(p);
        assert!(
            (t.evaluate(u, v) - p).length() < 1e-6,
            "mid point not on the band"
        );
        let n = t.normal(u, v);
        let outward = if reversed { -n } else { n };
        assert!(
            outward.dot(mid_dir) > 0.999,
            "band outward normal {outward:?} does not face away from the ball along {mid_dir:?}"
        );
    }

    /// Outward normal of `face` at `p` (on its surface).
    fn outward_normal(topo: &Topology, face: FaceId, p: Point3) -> Vec3 {
        let face = topo.face(face).unwrap();
        let surface = face.surface();
        let (u, v) = surface.project_point(p).unwrap_or((0.0, 0.0));
        if let Some(q) = surface.evaluate(u, v) {
            assert!((q - p).length() < 1e-6, "{p:?} is not on the face surface");
        }
        let n = surface.normal(u, v).normalize().unwrap();
        if face.is_reversed() { -n } else { n }
    }

    /// A fillet band meets each support face tangentially along a contact
    /// circle, so across that edge the two outward normals must coincide.
    /// Holds for any correctly oriented closed blend, whatever its radii.
    fn assert_band_normals_continuous(topo: &Topology, solid: SolidId) {
        let adjacency = AdjacencyIndex::build(topo, solid).unwrap();
        let band = solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Torus(_)))
            .expect("toroidal band");
        let mut checked = 0;
        let face = topo.face(band).unwrap();
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid).unwrap().edges() {
                let EdgeCurve::Circle(circle) = topo.edge(oe.edge()).unwrap().curve() else {
                    continue;
                };
                // The minor-circle seam joins the band to itself; only the two
                // contact circles have a support face on the other side.
                let Some(support) = adjacency
                    .faces_for_edge(oe.edge())
                    .iter()
                    .copied()
                    .find(|&f| f != band)
                else {
                    continue;
                };
                for t in [0.3, 1.9, 4.4] {
                    let p = circle.evaluate(t);
                    let (nb, ns) = (
                        outward_normal(topo, band, p),
                        outward_normal(topo, support, p),
                    );
                    assert!(
                        nb.dot(ns) > 1.0 - 1e-6,
                        "band normal {nb:?} breaks from its support's {ns:?} at {p:?}"
                    );
                }
                checked += 1;
            }
        }
        assert_eq!(checked, 2, "a closed band has two contact circles");
    }

    fn fillet_one(topo: &mut Topology, solid: SolidId, edge: EdgeId, r: f64) -> BlendResult {
        let mut builder = FilletBuilder::new(topo, solid);
        builder.add_edges(&[edge], r);
        let result = builder.build().expect("closed-rim fillet should succeed");
        assert_eq!(result.succeeded, vec![edge]);
        assert!(result.failed.is_empty() && !result.is_partial);
        result
    }

    /// Top rim of a cylinder `R = 2, H = 3`, `r = 0.5`: the ball centre rides
    /// the circle `ρ = R − r` at `z = H − r`; it touches the cap on
    /// `ρ = R − r, z = H` and the wall on `ρ = R, z = H − r`.
    #[test]
    fn cylinder_disc_rim_fillet_is_the_rolling_ball_torus() {
        let (big_r, h, r) = (2.0, 3.0, 0.5);
        let mut topo = Topology::new();
        let (solid, rims) = revolved_stack(&mut topo, &[(big_r, 0.0), (big_r, h)]);
        let result = fillet_one(&mut topo, solid, rims[1], r);

        let (torus, reversed) = torus_band(&topo, result.solid);
        let (zc, rho_c) = (h - r, big_r - r);
        assert_rolling_ball_torus(&torus, zc, rho_c, r);

        let circles = circle_edges(&topo, result.solid);
        assert!(
            has_circle(&circles, h, rho_c),
            "no cap contact circle: {circles:?}"
        );
        assert!(
            has_circle(&circles, zc, big_r),
            "no wall contact circle: {circles:?}"
        );
        assert!(
            !has_circle(&circles, h, big_r),
            "original rim survived: {circles:?}"
        );

        let half = std::f64::consts::FRAC_1_SQRT_2;
        assert_band_faces_away_from_ball(
            &torus,
            reversed,
            Point3::new(rho_c, 0.0, zc),
            Vec3::new(half, 0.0, half),
            r,
        );
        assert_band_normals_continuous(&topo, result.solid);
    }

    /// Base rim of a frustum narrowing from `ρ = 2` at `z = 0` to `ρ = 1.5` at
    /// `z = 2`. The wall is the line `ρ = 2 − k·z` (`k = 0.25`), outward unit
    /// normal `(1, k)/√(1 + k²)`. The ball touches the base, so `zc = r`, and
    /// sits `r` inside the wall: `ρc = 2 − k·zc − r·√(1 + k²)`.
    ///
    /// Regression for B67 (fixed): the analytic plane-cone arm used to place
    /// the ball on the empty side of the rim (tube centre at `z = −r`,
    /// major radius `r_p + r·cot(α/2)`), growing the base disc past the rim
    /// instead of rounding the corner.
    #[test]
    fn frustum_base_rim_fillet_matches_the_cone_plane_rolling_ball() {
        let (k, h, r) = (0.25_f64, 2.0, 0.3);
        let mut topo = Topology::new();
        let (solid, rims) = revolved_stack(&mut topo, &[(2.0, 0.0), (2.0 - k * h, h)]);
        let result = fillet_one(&mut topo, solid, rims[0], r);

        let (torus, reversed) = torus_band(&topo, result.solid);
        let secant = k.hypot(1.0);
        let zc = r;
        let rho_c = (2.0 - k * zc) - r * secant;
        assert_rolling_ball_torus(&torus, zc, rho_c, r);

        let wall_normal = Vec3::new(1.0 / secant, 0.0, k / secant);
        let wall_contact = Point3::new(rho_c, 0.0, zc) + wall_normal * r;
        let circles = circle_edges(&topo, result.solid);
        assert!(
            has_circle(&circles, 0.0, rho_c),
            "no base contact circle: {circles:?}"
        );
        assert!(
            has_circle(&circles, wall_contact.z(), wall_contact.x()),
            "no wall contact circle at {wall_contact:?}: {circles:?}"
        );

        // Halfway between the base direction (−z) and the wall normal.
        let mid = (Vec3::new(0.0, 0.0, -1.0) + wall_normal)
            .normalize()
            .unwrap();
        assert_band_faces_away_from_ball(&torus, reversed, Point3::new(rho_c, 0.0, zc), mid, r);
        assert_band_normals_continuous(&topo, result.solid);
    }

    /// Top rim of a frustum narrowing from `ρ = 2` at `z = 0` to `ρ = 1.5` at
    /// `z = 2`. The wall is the line `ρ = 2 − k·z` (`k = 0.25`), outward unit
    /// normal `(1, k)/√(1 + k²)`. The ball touches the cap, so `zc = H − r`,
    /// and sits `r` inside the wall: `ρc = 2 − k·zc − r·√(1 + k²)`.
    ///
    /// Regression for B67 (fixed): the analytic plane-cone arm used to
    /// decline a cone flaring away from the plate, the walker's NURBS band
    /// had no closed-rim assembler, and the trim path refused with
    /// `TrimmingFailure`. The arm now covers the small-end configuration
    /// (`σ = +1`, `major = r_p − r·tan(α/2)`).
    #[test]
    fn frustum_small_end_rim_fillet_matches_the_cone_plane_rolling_ball() {
        let (k, h, r) = (0.25_f64, 2.0, 0.3);
        let mut topo = Topology::new();
        let (solid, rims) = revolved_stack(&mut topo, &[(2.0, 0.0), (2.0 - k * h, h)]);
        let result = fillet_one(&mut topo, solid, rims[1], r);

        let (torus, reversed) = torus_band(&topo, result.solid);
        let secant = k.hypot(1.0);
        let zc = h - r;
        let rho_c = (2.0 - k * zc) - r * secant;
        assert_rolling_ball_torus(&torus, zc, rho_c, r);

        let wall_normal = Vec3::new(1.0 / secant, 0.0, k / secant);
        let wall_contact = Point3::new(rho_c, 0.0, zc) + wall_normal * r;
        let circles = circle_edges(&topo, result.solid);
        assert!(
            has_circle(&circles, h, rho_c),
            "no cap contact circle: {circles:?}"
        );
        assert!(
            has_circle(&circles, wall_contact.z(), wall_contact.x()),
            "no wall contact circle at {wall_contact:?}: {circles:?}"
        );

        // Halfway between the cap direction (+z) and the wall normal.
        let mid = (Vec3::new(0.0, 0.0, 1.0) + wall_normal)
            .normalize()
            .unwrap();
        assert_band_faces_away_from_ball(&torus, reversed, Point3::new(rho_c, 0.0, zc), mid, r);
        assert_band_normals_continuous(&topo, result.solid);
    }

    /// The convex junction of a cylinder `ρ = 2` (below `z = 2`) and a cone
    /// narrowing as `ρ = 2 − k·(z − 2)` above it. The ball touches the
    /// cylinder, so `ρc = 2 − r`, and sits `r` inside the cone, which puts its
    /// centre `r·tan(β/2)` below the junction (`tan β = k`). The walked band
    /// between the two curved walls must be recognised as that exact torus.
    #[test]
    fn cylinder_cone_junction_fillet_is_the_exact_rolling_ball_torus() {
        let (k, r) = (0.25_f64, 0.3);
        let mut topo = Topology::new();
        let (solid, rims) =
            revolved_stack(&mut topo, &[(2.0, 0.0), (2.0, 2.0), (2.0 - 2.0 * k, 4.0)]);
        let result = fillet_one(&mut topo, solid, rims[1], r);

        let (torus, _) = torus_band(&topo, result.solid);
        let zc = 2.0 - r * (k.atan() / 2.0).tan();
        assert_rolling_ball_torus(&torus, zc, 2.0 - r, r);
        assert_band_normals_continuous(&topo, result.solid);
    }
}

#[cfg(test)]
mod seam_midpoint_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use remus_math::surfaces::CylindricalSurface;
    use remus_math::traits::ParametricSurface;
    use remus_math::vec::{Point3, Vec3};

    use super::seam_midpoint;

    /// Two contacts either side of a closed NURBS tube's seam are averaged
    /// round the seam, not half a turn away; across the open direction, and
    /// away from the seam, the plain average stands.
    #[test]
    fn contacts_across_a_closed_seam_meet_at_the_seam() {
        let cylinder =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0)
                .unwrap();
        let tube = cylinder.to_nurbs(0.0, 5.0).unwrap();
        assert!(tube.is_periodic_u());
        let (lo, hi) = tube.domain_u();
        let span = hi - lo;
        let support: &dyn ParametricSurface = &tube;

        let (u, v) = seam_midpoint(support, (hi - 0.02 * span, 1.0), (lo + 0.04 * span, 3.0));
        let to_seam = (u - lo).abs().min((hi - u).abs());
        assert!(
            (to_seam - 0.01 * span).abs() <= 1e-12 * span,
            "u {u} in [{lo}, {hi}]"
        );
        assert!((lo..=hi).contains(&u));
        assert!((v - 2.0).abs() <= 1e-12);
        // Its point lies between the two contacts' points, by the short way.
        let p = tube.evaluate(u, v);
        let a = tube.evaluate(hi - 0.02 * span, 1.0);
        assert!((p - a).length() < 0.5, "{p:?} far from {a:?}");

        let (u, v) = seam_midpoint(support, (lo + 0.2 * span, 1.0), (lo + 0.4 * span, 2.0));
        assert!((u - (lo + 0.3 * span)).abs() <= 1e-12 * span);
        assert!((v - 1.5).abs() <= 1e-12);

        // An analytic support is left to the plain average: its walk keeps
        // its angle continuous.
        let analytic: &dyn ParametricSurface = &cylinder;
        assert_eq!(seam_midpoint(analytic, (6.0, 1.0), (6.5, 2.0)), (6.25, 1.5));
    }
}
