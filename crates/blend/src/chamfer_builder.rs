// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Chamfer builder: orchestrates the full chamfer pipeline.
//!
//! Supports symmetric, asymmetric, and distance-angle chamfer modes on
//! analytic face pairs and proven spline extrusion supports. Retains exact
//! source carriers and shares trimmed contact and end-cap edges.

use std::collections::HashSet;

use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::det_hash::DetHashMap;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use crate::analytic;
use crate::body_edit::EditScope;
use crate::builder_utils::{
    RimRun, add_certified_curve_edge, add_contact_circle, crossed_cap_loop, face_axial_range,
    project_onto_axis, radial_distance, rebuild_rim_wall, refuse_non_line_rim_run_neighbors,
    rim_wire, wall_band_obstruction, wire_radial_extremum,
};
use crate::spine::Spine;
use crate::stripe::{Stripe, StripeResult};
use crate::trimmer::{self, TrimKeep};
use crate::{BlendError, BlendFaceOrigins, BlendResult};

/// Internal representation of a chamfer edge set with its distance parameters.
enum ChamferEdgeSet {
    /// Two explicit distances (d1 on face 1, d2 on face 2).
    TwoDistance {
        /// Edges to chamfer.
        edges: Vec<EdgeId>,
        /// Distance on face 1.
        d1: f64,
        /// Distance on face 2.
        d2: f64,
    },
    /// Distance on face 1 plus angle from face 1 toward face 2.
    DistanceAngle {
        /// Edges to chamfer.
        edges: Vec<EdgeId>,
        /// Distance on face 1.
        distance: f64,
        /// Angle from face 1 (radians).
        angle: f64,
    },
}

/// Builder for chamfer (bevel) operations on solid edges.
///
/// Collects edge sets with their distance parameters, then computes and
/// assembles the chamfered solid in a single `build()` call.
pub struct ChamferBuilder<'a> {
    topo: &'a mut Topology,
    solid: SolidId,
    edge_sets: Vec<ChamferEdgeSet>,
    ridge_chains: bool,
}

impl<'a> ChamferBuilder<'a> {
    /// Create a new chamfer builder for the given solid.
    #[must_use]
    pub fn new(topo: &'a mut Topology, solid: SolidId) -> Self {
        Self {
            topo,
            solid,
            edge_sets: Vec::new(),
            ridge_chains: false,
        }
    }

    /// Chamfer each selected edge's whole tangent chain as one band when its
    /// faces change across tangent seams along the way (a box edge running
    /// into an earlier seam band and up its mitre), instead of edge by edge.
    ///
    /// Off by default, so every selection keeps the outcome it had; a caller
    /// that validates the result enables it after the per-edge build refuses.
    /// With it on, a selection that is not such a chain is refused rather
    /// than built edge by edge again.
    pub fn with_ridge_chains(&mut self) -> &mut Self {
        self.ridge_chains = true;
        self
    }

    /// Add edges with symmetric chamfer distance (d1 = d2 = d).
    ///
    /// Returns `&mut Self` for method chaining.
    pub fn add_edges_symmetric(&mut self, edges: &[EdgeId], d: f64) -> &mut Self {
        self.edge_sets.push(ChamferEdgeSet::TwoDistance {
            edges: edges.to_vec(),
            d1: d,
            d2: d,
        });
        self
    }

    /// Add edges with asymmetric chamfer distances.
    ///
    /// `d1` is the distance on face 1, `d2` on face 2.
    ///
    /// Returns `&mut Self` for method chaining.
    pub fn add_edges_asymmetric(&mut self, edges: &[EdgeId], d1: f64, d2: f64) -> &mut Self {
        self.edge_sets.push(ChamferEdgeSet::TwoDistance {
            edges: edges.to_vec(),
            d1,
            d2,
        });
        self
    }

    /// Add edges with distance-angle chamfer.
    ///
    /// `distance` is measured on face 1; `angle` (radians) determines
    /// the depth on face 2 as `distance * tan(angle)`.
    ///
    /// Returns `&mut Self` for method chaining.
    pub fn add_edges_distance_angle(
        &mut self,
        edges: &[EdgeId],
        distance: f64,
        angle: f64,
    ) -> &mut Self {
        self.edge_sets.push(ChamferEdgeSet::DistanceAngle {
            edges: edges.to_vec(),
            distance,
            angle,
        });
        self
    }

    /// Compute and build the chamfered solid.
    ///
    /// # Algorithm
    ///
    /// 1. Build adjacency index for the solid.
    /// 2. For each target edge, find the two adjacent faces.
    /// 3. Build single-edge spines (no chain propagation in v1).
    /// 4. Compute stripes via analytic fast path or record failure.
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
        let ridge_chains = self.ridge_chains;
        let all_edges: Vec<(EdgeId, f64, f64)> = self
            .edge_sets
            .into_iter()
            .flat_map(|set| {
                let (edges, d1, d2) = match set {
                    ChamferEdgeSet::TwoDistance { edges, d1, d2 } => (edges, d1, d2),
                    ChamferEdgeSet::DistanceAngle {
                        edges,
                        distance,
                        angle,
                    } => {
                        let d2 = distance * angle.tan();
                        (edges, distance, d2)
                    }
                };
                edges.into_iter().map(move |eid| (eid, d1, d2))
            })
            .collect();

        if all_edges.is_empty() {
            return Err(BlendError::Topology(remus_topology::TopologyError::Empty {
                entity: "chamfer edge set",
            }));
        }
        // Each distance (and the angle's, through its tangent) must be a finite
        // positive length: a NaN passed every downstream comparison and built
        // contact points at NaN.
        if let Some(&(_, d1, d2)) = all_edges
            .iter()
            .find(|(_, d1, d2)| !d1.is_finite() || !d2.is_finite() || *d1 <= 0.0 || *d2 <= 0.0)
        {
            return Err(BlendError::InvalidInput {
                reason: format!("chamfer distances must be finite and positive, got {d1}, {d2}"),
            });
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

        // A concave seam along a boss whose other face turns sharp corners
        // (or runs round the boss): see `seam_chain`.
        let (first_d1, first_d2) = (all_edges[0].1, all_edges[0].2);
        if first_d1.to_bits() == first_d2.to_bits()
            && all_edges.iter().all(|&(_, d1, d2)| {
                d1.to_bits() == first_d1.to_bits() && d2.to_bits() == first_d1.to_bits()
            })
        {
            let edges: Vec<EdgeId> = all_edges.iter().map(|&(edge, ..)| edge).collect();
            if let Some(result) = crate::seam_chain::blend(
                topo,
                &adjacency,
                &edges,
                crate::seam_chain::SeamBlend::Chamfer(first_d1),
                &mut scope,
                &original_faces,
                &inner_shells,
                &edges,
            )? {
                return Ok(result);
            }
            // Runs of edges round one planar floor, mixing straight edges
            // and arcs (a block's bottom outline through seam rounds and a
            // boss foot): one exact assembly that cuts each face once.
            if !ridge_chains
                && let Some(result) = crate::chamfer_floor_chain::chamfer(
                    topo,
                    &adjacency,
                    &edges,
                    first_d1,
                    &mut scope,
                    &original_faces,
                    &inner_shells,
                )?
            {
                return Ok(result);
            }
            if ridge_chains {
                let chains = crate::g1_chain::g1_chains(
                    topo,
                    self.solid,
                    &edges,
                    remus_math::tolerance::Tolerance::new(),
                )?;
                if let Some(result) = crate::ridge_chain::blend_all(
                    topo,
                    self.solid,
                    &chains,
                    crate::ridge_chain::RidgeBlend::Chamfer(first_d1),
                    &original_faces,
                    &inner_shells,
                    &edges,
                )? {
                    return Ok(result);
                }
            }
        }
        // Ridge mode is a retry after the per-edge build refused: running that
        // build again would only repeat its refusal.
        if ridge_chains {
            return Err(BlendError::InvalidInput {
                reason: "chamfer: the selection is not a ridge chain".to_owned(),
            });
        }

        let mut touched_faces: HashSet<FaceId> = HashSet::new();

        let mut succeeded: Vec<EdgeId> = Vec::new();
        let mut failed: Vec<(EdgeId, BlendError)> = Vec::new();
        let mut stripe_results: Vec<StripeResult> = Vec::new();
        // The setbacks each stripe was asked for, beside it.
        let mut stripe_setbacks: Vec<(f64, f64)> = Vec::new();

        for (edge_id, d1, d2) in &all_edges {
            let result = compute_chamfer_stripe(topo, &adjacency, *edge_id, *d1, *d2);
            match result {
                Ok(sr) => {
                    touched_faces.insert(sr.stripe.face1);
                    touched_faces.insert(sr.stripe.face2);
                    stripe_results.push(sr);
                    stripe_setbacks.push((*d1, *d2));
                    succeeded.push(*edge_id);
                }
                Err(e) => {
                    log::debug!("chamfer stripe {edge_id:?} refused: {e}");
                    failed.push((*edge_id, e));
                }
            }
        }

        // If no stripes succeeded, return the original solid with all failures.
        if stripe_results.is_empty() {
            let is_partial = !failed.is_empty();
            return Ok(BlendResult {
                solid: self.solid,
                succeeded: Vec::new(),
                failed,
                is_partial,
                skipped: Vec::new(),
                engine: crate::BlendEngine::Walking,
                // Nothing was chamfered, so the input solid is the result and
                // every face is itself.
                face_origins: Some(BlendFaceOrigins {
                    survived: original_faces.iter().map(|&f| (f, f)).collect(),
                    deleted: Vec::new(),
                    created: Vec::new(),
                    created_unattributed: Vec::new(),
                }),
            });
        }

        let mut face_replacements: DetHashMap<FaceId, FaceId> = DetHashMap::default();
        // Every chamfer face beside the two base faces it was built between —
        // exact provenance, taken from the stripe that produced it.
        let mut blend_face_origins: Vec<(FaceId, Vec<FaceId>)> = Vec::new();

        // Partition out closed-revolution rim stripes (a full circular rim
        // between a disc cap and an axisymmetric wall). Those need an annular
        // rebuild the per-face line-based trimmer cannot produce — a closed
        // interior contact loop has no endpoints for it to cut at. Everything
        // else goes through the trim + blend-face path below.
        let mut rim_band_faces: Vec<FaceId> = Vec::new();
        let mut regular: Vec<&StripeResult> = Vec::new();
        let mut stripe_contact_edges: Vec<(
            Option<remus_topology::edge::EdgeId>,
            Option<remus_topology::edge::EdgeId>,
        )> = Vec::new();
        // Chamfer spines are single edges, so a rim a boolean split into arcs
        // reaches here as one stripe per arc. The arcs of one full circle
        // between the same cap and wall, under one band cone, are the one rim
        // they trace, and are rebuilt as it; nothing else changes order.
        let mut grouped = vec![false; stripe_results.len()];
        for group in split_rim_groups(topo, &stripe_results, &stripe_setbacks)? {
            let lead = &stripe_results[group[0]].stripe;
            let edges: Vec<EdgeId> = group
                .iter()
                .map(|&index| stripe_results[index].stripe.spine.edges()[0])
                .collect();
            let Some(rim) = closed_rim_info(topo, lead, &edges)? else {
                continue;
            };
            match assemble_closed_rim(topo, lead, &rim, &mut face_replacements) {
                Ok(band) => {
                    rim_band_faces.push(band);
                    blend_face_origins.push((band, vec![lead.face1, lead.face2]));
                    for index in group {
                        grouped[index] = true;
                    }
                }
                Err(e @ BlendError::RadiusTooLarge { .. }) => return Err(e),
                Err(e) => {
                    log::warn!("split-rim chamfer assembly failed: {e}, falling back to trim");
                }
            }
        }
        for (index, sr) in stripe_results.iter().enumerate() {
            if grouped[index] {
                continue;
            }
            if let Some(band) = assemble_closed_wall_rim(topo, &sr.stripe, &mut face_replacements)?
            {
                rim_band_faces.push(band);
                blend_face_origins.push((band, vec![sr.stripe.face1, sr.stripe.face2]));
                continue;
            }
            // A walked closed rim (a planar cap on a closed NURBS tube): the
            // same seam-aware band assembly a walked fillet rim takes.
            if crate::fillet_builder::closed_walking_rim_info(topo, &sr.stripe)? {
                let band = crate::fillet_builder::assemble_closed_walking_rim(
                    topo,
                    &sr.stripe,
                    &mut face_replacements,
                )?;
                rim_band_faces.push(band);
                blend_face_origins.push((band, vec![sr.stripe.face1, sr.stripe.face2]));
                continue;
            }
            if let Some(rim) = closed_rim_info(topo, &sr.stripe, sr.stripe.spine.edges())? {
                match assemble_closed_rim(topo, &sr.stripe, &rim, &mut face_replacements) {
                    Ok(band) => {
                        rim_band_faces.push(band);
                        blend_face_origins.push((band, vec![sr.stripe.face1, sr.stripe.face2]));
                        continue;
                    }
                    // A setback the geometry cannot accommodate is a verdict,
                    // not a reason to try another assembler.
                    Err(e @ BlendError::RadiusTooLarge { .. }) => return Err(e),
                    Err(e) => {
                        log::warn!("closed-rim chamfer assembly failed: {e}, falling back to trim");
                    }
                }
            }
            regular.push(sr);
        }

        for sr in &regular {
            let stripe = &sr.stripe;
            stripe_contact_edges.push((None, None));

            let keep = TrimKeep::AwayFrom(stripe.spine.evaluate(topo, 0.0)?);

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

            match trim1 {
                Ok(tr) if tr.trimmed_face != current_face1 => {
                    if let Some(slot) = stripe_contact_edges.last_mut() {
                        slot.0 = tr.contact_edge;
                    }
                    face_replacements.insert(stripe.face1, tr.trimmed_face);
                }
                Ok(_) | Err(_) => {
                    return Err(BlendError::TrimmingFailure { face: stripe.face1 });
                }
            }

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

            match trim2 {
                Ok(tr) if tr.trimmed_face != current_face2 => {
                    if let Some(slot) = stripe_contact_edges.last_mut() {
                        slot.1 = tr.contact_edge;
                    }
                    face_replacements.insert(stripe.face2, tr.trimmed_face);
                }
                Ok(_) | Err(_) => {
                    return Err(BlendError::TrimmingFailure { face: stripe.face2 });
                }
            }
        }

        let mut blend_face_ids: Vec<FaceId> = rim_band_faces;

        let mut cross_sections = Vec::new();
        for (si, sr) in regular.iter().enumerate() {
            // Reuse the trimmed neighbours' contact edges (mirrors the fillet
            // builder): a freshly minted duplicate leaves both copies use-1
            // and opens the shell along the chamfer flanks.
            let (c1, c2) = stripe_contact_edges
                .get(si)
                .copied()
                .unwrap_or((None, None));
            let mut info =
                crate::builder_utils::create_chamfer_face_with_contacts(topo, &sr.stripe, c1, c2)?;
            crate::chamfer_spline_rim::orient_surface(topo, info.face, &sr.stripe)?;
            orient_conical_band(topo, info.face, &sr.stripe)?;
            let neighbor = face_replacements
                .get(&sr.stripe.face1)
                .copied()
                .unwrap_or(sr.stripe.face1);
            info.face = crate::chamfer_extrusion::orient_band(topo, info.face, neighbor)?;
            orient_planar_band(topo, info.face)?;
            blend_face_ids.push(info.face);
            blend_face_origins.push((info.face, vec![sr.stripe.face1, sr.stripe.face2]));
            let edge = topo.edge(sr.stripe.spine.edges()[0])?;
            cross_sections.push((
                info.cross_start,
                edge.start(),
                sr.stripe.spine.tangent(topo, 0.0)?,
            ));
            cross_sections.push((
                info.cross_end,
                edge.end(),
                sr.stripe.spine.tangent(topo, sr.stripe.spine.length())?,
            ));
        }

        // End caps share the band's cross edges, including when the removed
        // corner path contains an original curved profile segment.
        for (cross, corner, axis) in cross_sections {
            for &original in &original_faces {
                let current = face_replacements
                    .get(&original)
                    .copied()
                    .unwrap_or(original);
                if let Some(face) =
                    crate::chamfer_extrusion::notch_cap(topo, current, cross, corner, axis)?
                {
                    face_replacements.insert(original, face);
                    break;
                }
            }
        }

        let mut result_faces: Vec<FaceId> = Vec::new();

        for &fid in &original_faces {
            if !touched_faces.contains(&fid) {
                // An untouched face is copied when a trim splits one of its
                // edges.
                result_faces.push(face_replacements.get(&fid).copied().unwrap_or(fid));
            }
        }

        let mut touched_in_order: Vec<_> = touched_faces.iter().copied().collect();
        touched_in_order.compact_sort_unstable();
        for fid in touched_in_order {
            let replacement = face_replacements.get(&fid).copied();
            result_faces.push(replacement.unwrap_or(fid));
        }

        result_faces.extend(&blend_face_ids);

        if regular.iter().any(|sr| {
            [sr.stripe.face1, sr.stripe.face2].iter().any(|&f| {
                topo.face(f)
                    .is_ok_and(|f| matches!(f.surface(), FaceSurface::Nurbs(_)))
            })
        }) {
            let changed: Vec<_> = result_faces
                .iter()
                .copied()
                .filter(|f| !original_faces.contains(f))
                .collect();
            crate::chamfer_extrusion::register_pcurves(topo, &changed)?;
        }

        // Provenance, straight from the bookkeeping above: an untouched face is
        // itself, a trimmed one is its replacement, and each chamfer band names
        // the two base faces its stripe ran between.
        let mut survived: Vec<(FaceId, FaceId)> = Vec::with_capacity(original_faces.len());
        for &fid in &original_faces {
            survived.push((fid, face_replacements.get(&fid).copied().unwrap_or(fid)));
        }
        let face_origins = BlendFaceOrigins {
            survived,
            deleted: Vec::new(),
            created: blend_face_origins,
            created_unattributed: Vec::new(),
        };

        let new_shell = Shell::new(result_faces)?;
        // Preserve the fork's fail-closed modifier contract. Upstream's shared
        // contact-edge path can close both chamfer flanks while still leaving
        // a free end edge on a regular finite stripe. Never return that open
        // shell as a successful modifier result.
        if (remus_topology::validation::validate_shell_closed(&new_shell, topo).is_err()
            || remus_topology::validation::validate_shell_manifold(&new_shell, topo).is_err())
            && let Some(sr) = stripe_results.first()
        {
            return Err(BlendError::TrimmingFailure {
                face: sr.stripe.face1,
            });
        }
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

/// Compute a chamfer stripe for a single edge using the adjacency index.
///
/// # Errors
///
/// Returns [`BlendError`] if the edge is non-manifold, if topology lookups
/// fail, or if the analytic path cannot produce a result.
pub(crate) fn compute_chamfer_stripe(
    topo: &Topology,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    edge_id: EdgeId,
    d1: f64,
    d2: f64,
) -> Result<StripeResult, BlendError> {
    let adj_faces = adjacency.faces_for_edge(edge_id);
    if adj_faces.len() != 2 {
        log::warn!(
            "edge {edge_id:?} has {} adjacent faces (expected 2) — cannot chamfer non-manifold or boundary edges",
            adj_faces.len()
        );
        return Err(BlendError::StartSolutionFailure {
            edge: edge_id,
            t: 0.0,
        });
    }
    let face1 = adj_faces[0];
    let face2 = adj_faces[1];

    let surf1 = topo.face(face1)?.surface().clone();
    let surf2 = topo.face(face2)?.surface().clone();

    let spine = Spine::from_single_edge(topo, edge_id)?;

    if let Some(result) =
        analytic::try_analytic_chamfer(&surf1, &surf2, &spine, topo, d1, d2, face1, face2)?
    {
        return Ok(result);
    }

    if let Some(result) =
        crate::chamfer_extrusion::stripe(topo, adjacency, spine.clone(), face1, face2, d1, d2)?
    {
        return Ok(result);
    }
    if let Some(result) =
        crate::fillet_builder::closed_walked_chamfer_stripe(topo, &spine, face1, face2, d1, d2)?
    {
        return Ok(result);
    }
    if let Some(result) =
        crate::chamfer_spline_rim::stripe(topo, adjacency, spine, face1, face2, d1, d2)?
    {
        return Ok(result);
    }

    log::debug!(
        target: "remus_approx",
        "chamfer: no qualified construction for {}+{}",
        surf1.type_tag(),
        surf2.type_tag()
    );
    Err(BlendError::UnsupportedSurface {
        face: face1,
        surface_tag: format!(
            "{}+{} (outside qualified chamfer constructions)",
            surf1.type_tag(),
            surf2.type_tag()
        ),
    })
}

/// Geometry of a full-revolution rim chamfer (a closed circular edge between a
/// bounded disc cap and an axisymmetric wall), recovered from a stripe whose
/// blend surface is a cone.
///
/// This mirrors the rim-fillet path in `fillet_builder`; the only geometric
/// differences are that the band is a cone rather than a torus and the seam
/// joining the two contact circles is a straight line rather than a minor arc
/// (a chamfer band is ruled).
struct ClosedRimInfo {
    /// The planar cap face.
    plane_face: FaceId,
    /// The axisymmetric wall face (`Cylinder` or `Cone`).
    wall_face: FaceId,
    /// The original rim on the wall, replaced by the wall contact: one closed
    /// circle edge, or a closed run of its arcs.
    rim: RimRun,
    /// The rim vertex the wall's seam meets, which the contact circles are
    /// seamed on.
    anchor: VertexId,
    /// Contact circle on the plate, in the plane.
    plate_circle: Circle3D,
    /// Contact circle on the wall, one chamfer setback along the axis.
    wall_circle: Circle3D,
    /// Which of the cap's boundaries the rim forms, and so which one the plate
    /// contact replaces.
    cap_rim_wire: CapRimWire,
}

/// Which boundary of the cap face the rim edge forms.
#[derive(Clone, Copy, PartialEq, Eq)]
enum CapRimWire {
    /// The cap's outer wire: a disc or annulus rim. The chamfer eats inward, so
    /// the boundary shrinks.
    Outer,
    /// Inner wire `i`: the rim is a hole through the cap, as at a bore mouth.
    /// The chamfer eats outward, so the hole widens.
    Inner(usize),
}

/// The single-arc stripes that together chamfer one rim a boolean split into
/// arcs: each group is two or more stripes between the same two faces, asked
/// for the same setbacks on the same faces, on a band cone they share, whose
/// arcs form one [`RimRun`]. The first index leads the group.
///
/// The requested setbacks are compared exactly, and the cones' apexes at a
/// fixed length tolerance: a rim asked for different setbacks on different
/// arcs is no one band, however far from the origin it lies, and keeps one
/// stripe per arc as before.
///
/// # Errors
///
/// Topology lookups.
fn split_rim_groups(
    topo: &Topology,
    stripes: &[StripeResult],
    setbacks: &[(f64, f64)],
) -> Result<Vec<Vec<usize>>, BlendError> {
    let arc_cone = |sr: &StripeResult| -> Result<Option<(EdgeId, ConicalSurface)>, BlendError> {
        let (&[edge], FaceSurface::Cone(cone)) = (sr.stripe.spine.edges(), &sr.stripe.surface)
        else {
            return Ok(None);
        };
        let data = topo.edge(edge)?;
        Ok(
            (matches!(data.curve(), EdgeCurve::Circle(_)) && data.start() != data.end())
                .then(|| (edge, cone.clone())),
        )
    };
    let same_cone = |a: &ConicalSurface, b: &ConicalSurface| {
        let linear = remus_math::tolerance::Tolerance::new().linear;
        (a.apex() - b.apex()).length() <= linear
            && a.axis().dot(b.axis()) >= 1.0 - 1e-12
            && (a.half_angle() - b.half_angle()).abs() <= 1e-9
    };
    // The setbacks on the lower- and higher-indexed face, bit for bit.
    let asked = |index: usize| -> Option<(u64, u64)> {
        let (d1, d2) = *setbacks.get(index)?;
        let sr = &stripes[index].stripe;
        Some(if sr.face1.index() <= sr.face2.index() {
            (d1.to_bits(), d2.to_bits())
        } else {
            (d2.to_bits(), d1.to_bits())
        })
    };
    let mut taken = vec![false; stripes.len()];
    let mut groups = Vec::new();
    for lead in 0..stripes.len() {
        if taken[lead] {
            continue;
        }
        let Some((lead_edge, lead_cone)) = arc_cone(&stripes[lead])? else {
            continue;
        };
        let faces = |sr: &StripeResult| {
            let (a, b) = (sr.stripe.face1, sr.stripe.face2);
            if a.index() <= b.index() {
                (a, b)
            } else {
                (b, a)
            }
        };
        let mut group = vec![lead];
        let mut edges = vec![lead_edge];
        for other in lead + 1..stripes.len() {
            if taken[other]
                || faces(&stripes[other]) != faces(&stripes[lead])
                || asked(other).is_none()
                || asked(other) != asked(lead)
            {
                continue;
            }
            if let Some((edge, cone)) = arc_cone(&stripes[other])?
                && same_cone(&lead_cone, &cone)
            {
                group.push(other);
                edges.push(edge);
            }
        }
        // Grouped only where the rim rebuild will take the run (see
        // `RimRun::rebuilds_on`); other split rims keep one stripe per arc.
        let wall = [stripes[lead].stripe.face1, stripes[lead].stripe.face2]
            .into_iter()
            .find(|&face| {
                topo.face(face).is_ok_and(|f| {
                    matches!(f.surface(), FaceSurface::Cylinder(_) | FaceSurface::Cone(_))
                })
            });
        let rebuilt = match (group.len() > 1, wall) {
            (true, Some(wall)) => match RimRun::of(topo, &edges)? {
                Some(run) => run.rebuilds_on(topo, wall)?,
                None => false,
            },
            _ => false,
        };
        if rebuilt {
            for &index in &group {
                taken[index] = true;
            }
            groups.push(group);
        }
    }
    Ok(groups)
}

/// Detect a full-revolution rim-chamfer stripe and recover its annular geometry.
///
/// Returns `Some` when the blend surface is a cone, the spine is one full
/// circle (a single closed circular edge, or a closed run of arcs of one
/// circle, see [`RimRun`]), and the two adjacent faces are a plane (the disc
/// cap) and a cylinder/cone (the wall). Every other configuration returns `None`, so
/// the caller uses the normal trim path.
///
/// # Errors
///
/// Returns [`BlendError`] if topology lookups or circle construction fail.
fn closed_rim_info(
    topo: &Topology,
    stripe: &Stripe,
    spine: &[EdgeId],
) -> Result<Option<ClosedRimInfo>, BlendError> {
    if !matches!(stripe.surface, FaceSurface::Cone(_)) {
        return Ok(None);
    }

    // The spine must be one full circle: a single closed circular edge, or
    // the arcs a boolean split it into.
    let Some(run) = RimRun::of(topo, spine)? else {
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
        _ => return Ok(None),
    };
    if !run.rebuilds_on(topo, wall_face)? {
        return Ok(None);
    }

    // The annular rebuild swaps ONE cap boundary — whichever the rim edge forms
    // all by itself — for the plate contact, and carries the rest verbatim.
    // That boundary is the outer wire on a disc or annulus rim (the drilled
    // flange's rim cap is an annulus with a central opening plus six bolt
    // holes), and an inner wire at a bore mouth, where the rim is a hole
    // through the cap. Anything else falls back to the trim path.
    let cap_rim_wire = {
        let cap = topo.face(plane_face)?;
        let sole_rim = |wire_id| run.is_lone_loop(topo, wire_id);
        if sole_rim(cap.outer_wire())? {
            CapRimWire::Outer
        } else {
            let mut found = None;
            for (i, &wid) in cap.inner_wires().iter().enumerate() {
                if sole_rim(wid)? {
                    found = Some(CapRimWire::Inner(i));
                    break;
                }
            }
            match found {
                Some(w) => w,
                None => return Ok(None),
            }
        }
    };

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
        _ => return Ok(None),
    };

    // Each contact is a full circle perpendicular to the axis; recover centre
    // and radius from one sampled point.
    let (pt0, _) = plate_contact.domain();
    let plate_pt = plate_contact.evaluate(pt0);
    let plate_center = project_onto_axis(plate_pt, axis_origin, axis);
    let plate_radius = radial_distance(plate_pt, axis_origin, axis);

    let (wt0, _) = wall_contact.domain();
    let wall_pt = wall_contact.evaluate(wt0);
    let wall_center = project_onto_axis(wall_pt, axis_origin, axis);
    let wall_radius = radial_distance(wall_pt, axis_origin, axis);

    // Pin both contact circles' `evaluate(0)` to the ray the rim's own seam
    // vertex sits on, exactly as the fillet twin does. The rebuild re-points
    // the wall's seam edge at the new circle's seam vertex while keeping the
    // seam's curve, so a circle seamed wherever `Frame3::from_normal` happens
    // to land leaves that edge running as a chord through the inside of the
    // wall — an edge of the wall face that is not on the wall surface.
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

    // At a bore mouth the chamfer must widen the hole. If the contact came out
    // the other way the configuration is not the one this rebuild models, so
    // leave it alone rather than build something plausible-looking.
    if matches!(cap_rim_wire, CapRimWire::Inner(_)) && plate_radius <= wall_radius {
        return Ok(None);
    }

    // The boundaries carried through unchanged must still clear the one that
    // moves. An outer rim shrinks the cap to `plate_radius`, so every hole has
    // to stay inside it; a bore mouth widens the hole to `plate_radius`, so
    // everything else has to stay outside. A setback big enough to reach
    // another boundary would need the two to merge — real geometry the annular
    // rebuild cannot express — and the cap wire would cross its own boundary
    // while still passing every topological check.
    //
    // The measurement is exact rather than sampled at nine points per edge:
    // a nine-point sample of a straight plate edge can miss its nearest
    // approach by more than the clearance being tested.
    {
        let cap = topo.face(plane_face)?;
        let mut others: Vec<remus_topology::wire::WireId> = Vec::new();
        match cap_rim_wire {
            CapRimWire::Outer => others.extend(cap.inner_wires().iter().copied()),
            CapRimWire::Inner(i) => {
                others.push(cap.outer_wire());
                others.extend(
                    cap.inner_wires()
                        .iter()
                        .enumerate()
                        .filter(|&(k, _)| k != i)
                        .map(|(_, &w)| w),
                );
            }
        }
        let widening = matches!(cap_rim_wire, CapRimWire::Inner(_));
        for wid in others {
            let clearance = wire_radial_extremum(topo, wid, axis_origin, axis, widening)?;
            let collides = if widening {
                clearance <= plate_radius
            } else {
                clearance >= plate_radius
            };
            if !collides {
                continue;
            }
            if widening {
                // The cause is the setback: the same rim chamfers fine below
                // the clearance, so report the achievable distance.
                return Err(BlendError::RadiusTooLarge {
                    edge: rim_edge,
                    max_radius: (clearance - wall_radius).max(0.0),
                });
            }
            // The shrinking direction keeps its established behaviour: defer to
            // the trim path rather than change how existing shapes report.
            return Ok(None);
        }
    }

    refuse_wall_setback(topo, wall_face, &run.edges, plate_center, wall_center, axis)?;

    Ok(Some(ClosedRimInfo {
        plane_face,
        wall_face,
        rim: run,
        anchor,
        plate_circle,
        wall_circle,
        cap_rim_wire,
    }))
}

/// A contact moving into a wall must stop before its far boundary. A concave
/// band can extend the wall instead, with no extent in the setback direction;
/// keep that construction unbounded, as in the rim-fillet guard.
fn refuse_wall_setback(
    topo: &Topology,
    wall_face: FaceId,
    rim: &[EdgeId],
    rim_center: Point3,
    contact_center: Point3,
    axis: Vec3,
) -> Result<(), BlendError> {
    let setback = axis.dot(contact_center - rim_center);
    let (s_min, s_max) = face_axial_range(topo, wall_face, rim_center, axis)?;
    let (available, behind) = if setback >= 0.0 {
        (s_max, -s_min)
    } else {
        (-s_min, s_max)
    };
    // The contact extends the wall only when the wall lies wholly behind the
    // rim. Reading that from the wall's far side, not from how much of it is
    // left ahead, keeps a wall an earlier stripe has nearly used up bounded.
    let noise = 1e-9 * (1.0 + setback.abs());
    let extending = available <= noise && behind > noise;
    let rim_edge = rim
        .first()
        .copied()
        .ok_or_else(|| BlendError::InvalidInput {
            reason: "a rim setback needs the rim's edges".to_string(),
        })?;
    if !extending && setback.abs() >= available {
        return Err(BlendError::RadiusTooLarge {
            edge: rim_edge,
            max_radius: available.max(0.0),
        });
    }
    // The extent alone admits a contact below where the wall is exposed on
    // part of the turn; the band the setback removes must be wall all the way
    // round.
    if let Some(reach) = wall_band_obstruction(topo, wall_face, rim, rim_center, axis, setback)? {
        return Err(BlendError::RadiusTooLarge {
            edge: rim_edge,
            max_radius: reach.min(available).max(0.0),
        });
    }
    Ok(())
}

/// Assemble a full-revolution chamfer between two coaxial periodic walls (a
/// cylinder and a cone, such as a countersink's floor rim on its bore): move
/// each wall's rim boundary to its contact circle and close the conical band
/// between them with one straight seam generator.
///
/// Returns `Ok(None)`, having changed nothing, when the stripe is not a
/// conical band on one closed circular rim between two cylinder/cone walls.
///
/// # Errors
///
/// Returns [`BlendError`] if a wall cannot be rebuilt around its contact.
fn assemble_closed_wall_rim(
    topo: &mut Topology,
    stripe: &Stripe,
    face_replacements: &mut DetHashMap<FaceId, FaceId>,
) -> Result<Option<FaceId>, BlendError> {
    const TOL: f64 = 1e-7;
    let FaceSurface::Cone(band_cone) = &stripe.surface else {
        return Ok(None);
    };
    let [rim_edge] = stripe.spine.edges() else {
        return Ok(None);
    };
    let rim_edge = *rim_edge;
    let (rim_normal, rim_vertex) = {
        let edge = topo.edge(rim_edge)?;
        let EdgeCurve::Circle(circle) = edge.curve() else {
            return Ok(None);
        };
        if edge.start() != edge.end() {
            return Ok(None);
        }
        (circle.normal(), topo.vertex(edge.start())?.point())
    };
    let faces = [stripe.face1, stripe.face2];
    for face in faces {
        if !matches!(
            topo.face(face)?.surface(),
            FaceSurface::Cylinder(_) | FaceSurface::Cone(_)
        ) {
            return Ok(None);
        }
    }
    let axis = band_cone.axis();
    let axis_origin = band_cone.apex();
    // Contacts as full circles about the shared axis, seamed on the rim
    // vertex's ray and run in the rim's own sense, as the plate-rim rebuild
    // does, so each wall's retargeted seam stays on its surface.
    let seam_dir = {
        let v = rim_vertex - axis_origin;
        v - axis * axis.dot(v)
    };
    let mut circles = Vec::with_capacity(2);
    for contact in [&stripe.contact1, &stripe.contact2] {
        let (t0, t1) = contact.domain();
        let (start, end) = (contact.evaluate(t0), contact.evaluate(t1));
        if (end - start).length() > 50.0 * TOL {
            return Ok(None);
        }
        circles.push(Circle3D::new_with_ref(
            project_onto_axis(start, axis_origin, axis),
            rim_normal,
            radial_distance(start, axis_origin, axis),
            seam_dir,
        )?);
    }
    // The analytic stripe measured both original supports. Another rim may
    // already have shortened either wall, so check their current boundaries
    // before rebuilding them or allocating the band.
    let rim_center = project_onto_axis(rim_vertex, axis_origin, axis);
    for index in 0..2 {
        let current = face_replacements
            .get(&faces[index])
            .copied()
            .unwrap_or(faces[index]);
        refuse_wall_setback(
            topo,
            current,
            &[rim_edge],
            rim_center,
            circles[index].center(),
            axis,
        )?;
    }
    let points = [circles[0].evaluate(0.0), circles[1].evaluate(0.0)];
    let vertices = [
        topo.add_vertex(Vertex::new(points[0], TOL)),
        topo.add_vertex(Vertex::new(points[1], TOL)),
    ];
    let mut contacts = [rim_edge; 2];
    for index in 0..2 {
        contacts[index] = add_certified_curve_edge(
            topo,
            vertices[index],
            vertices[index],
            EdgeCurve::Circle(circles[index].clone()),
            (0.0, std::f64::consts::TAU),
        )?;
    }

    let mut support_forward = [false; 2];
    let mut support_reversed = [false; 2];
    let mut outward_sum = Vec3::new(0.0, 0.0, 0.0);
    for index in 0..2 {
        let current = face_replacements
            .get(&faces[index])
            .copied()
            .unwrap_or(faces[index]);
        let (face, forward, reversed) = crate::fillet_builder::rebuild_periodic_rim_support(
            topo,
            current,
            rim_edge,
            contacts[index],
            vertices[index],
        )?;
        let support = topo.face(face)?;
        let (su, sv) = support
            .surface()
            .project_point(points[index])
            .ok_or(BlendError::TrimmingFailure { face: faces[index] })?;
        let normal = support.surface().normal(su, sv);
        outward_sum += if reversed { -normal } else { normal };
        support_forward[index] = forward;
        support_reversed[index] = reversed;
        face_replacements.insert(faces[index], face);
    }

    let seam = topo.add_edge(Edge::new(vertices[0], vertices[1], EdgeCurve::Line));
    // A bevel faces between the two walls it replaces: its outward normal
    // agrees with the sum of theirs at the contacts, convex or concave.
    let mid = Point3::new(
        (points[0].x() + points[1].x()) * 0.5,
        (points[0].y() + points[1].y()) * 0.5,
        (points[0].z() + points[1].z()) * 0.5,
    );
    let (bu, bv) = remus_math::traits::ParametricSurface::project_point(band_cone, mid);
    let band_normal = remus_math::traits::ParametricSurface::normal(band_cone, bu, bv);
    let band_reversed = band_normal.dot(outward_sum) < 0.0;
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
    Ok(Some(topo.add_face(band)))
}

/// Assemble a full-revolution rim chamfer: rebuild the disc cap bounded by the
/// plate contact, shorten the wall to the wall contact, and emit the conical
/// band between them. Cap and wall edges are shared with the band so the result
/// is watertight.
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

    let plane_surf = topo.face(rim.plane_face)?.surface().clone();
    let plane_reversed = topo.face(rim.plane_face)?.is_reversed();

    let current_wall = face_replacements
        .get(&rim.wall_face)
        .copied()
        .unwrap_or(rim.wall_face);
    let wall_reversed = topo.face(current_wall)?.is_reversed();

    // `closed_rim_info` measured the original wall. Two 2 mm chamfers each
    // fit a 3 mm wall on their own but cross after the first rim is rebuilt.
    // Like the fillet twin, re-measure the wall that will actually be trimmed.
    refuse_wall_setback(
        topo,
        current_wall,
        &rim.rim.edges,
        rim.plate_circle.center(),
        rim.wall_circle.center(),
        rim.wall_circle.normal(),
    )?;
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
    // The same for the cap's loops: the contact has to clear them as the rims
    // assembled so far have left them. Not `RadiusTooLarge`, which would end
    // the chamfer here: a cutter further on can merge two bands that cross.
    let current_cap = face_replacements
        .get(&rim.plane_face)
        .copied()
        .unwrap_or(rim.plane_face);
    let rim_wire_id = {
        let cap = topo.face(current_cap)?;
        match rim.cap_rim_wire {
            CapRimWire::Outer => cap.outer_wire(),
            CapRimWire::Inner(i) => {
                *cap.inner_wires()
                    .get(i)
                    .ok_or(BlendError::TrimmingFailure {
                        face: rim.plane_face,
                    })?
            }
        }
    };
    if crossed_cap_loop(
        topo,
        current_cap,
        rim_wire_id,
        (rim.plate_circle.center(), rim.plate_circle.normal()),
        rim.plate_circle.radius(),
        matches!(rim.cap_rim_wire, CapRimWire::Inner(_)),
    )?
    .is_some()
    {
        return Err(BlendError::TrimmingFailure {
            face: rim.plane_face,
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

    // The contacts: two closed contact circles (start == end → degenerate)
    // and the straight seam between them. The chamfer band is ruled, so its
    // seam is the straight generator between the two contacts — unlike the
    // fillet's minor-circle arc; `EdgeCurve::Line` takes its geometry from
    // the endpoints, so no explicit curve is needed. A rim the fuse split
    // into arcs (left in an inner wire of a unified wall, see
    // `RimRun::rebuilds_on`) gets its contact vertices at the anchor's angle,
    // where the wall's seam lands, and the same seamed band.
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
        let seam = topo.add_edge(Edge::new(plate_v, wall_v, EdgeCurve::Line));
        (plate_edge, wall_edge, wall_v, seam)
    } else {
        let plate_point = rim.plate_circle.evaluate(0.0);
        let wall_point = rim.wall_circle.evaluate(0.0);
        let plate_v = topo.add_vertex(Vertex::new(plate_point, TOL));
        let wall_v = topo.add_vertex(Vertex::new(wall_point, TOL));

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
        let seam = topo.add_edge(Edge::new(plate_v, wall_v, EdgeCurve::Line));
        (plate_edge, wall_edge, wall_v, seam)
    };

    // --- Move the cap's rim boundary to the plate contact. ---
    // Only the boundary the rim forms moves; the cap's other wires are carried
    // through verbatim. Handing the rebuilt face an empty inner-wire list would
    // fill in every hole — the drilled flange's rim cap would lose its bore and
    // six bolt openings, and each bore wall would lose the face it pairs with,
    // opening the shell. A prior stripe may already have replaced this cap; a
    // rebuild preserves wire count and order, so the recorded index still names
    // the right wire.
    let cap_orig = topo.face(current_cap)?;
    let cap_outer_wire_id = cap_orig.outer_wire();
    let cap_inner_wire_ids = cap_orig.inner_wires().to_vec();
    // The sense the cap runs round the rim, against the rim circle the
    // contacts were built on: for a single closed edge, its use flag.
    let cap_forward = rim
        .rim
        .wire_sense(topo, topo.wire(rim_wire_id)?.edges())?
        .unwrap_or(false);
    let cap_wire = Wire::new(vec![OrientedEdge::new(plate_edge, cap_forward)], true)?;
    let cap_wire_id = topo.add_wire(cap_wire);
    let (new_cap_outer, new_cap_inner) = match rim.cap_rim_wire {
        CapRimWire::Outer => (cap_wire_id, cap_inner_wire_ids),
        CapRimWire::Inner(i) => {
            let mut inner = cap_inner_wire_ids;
            inner[i] = cap_wire_id;
            (cap_outer_wire_id, inner)
        }
    };
    let mut cap_face = Face::new(new_cap_outer, new_cap_inner, plane_surf);
    cap_face.set_reversed(plane_reversed);
    let cap_face_id = topo.add_face(cap_face);
    face_replacements.insert(rim.plane_face, cap_face_id);

    // --- Shorten the wall to the wall contact. ---
    // The wall's wire references the rim circle (or the run of arcs it was
    // split into) plus, for the cylinder / cone primitive, a seam line whose
    // endpoint is the rim vertex. Replace the rim with the wall contact, and
    // rebuild any seam edge touching the old rim vertex so it starts at the
    // new wall vertex — otherwise the wire no longer closes. A seam edge may
    // appear twice in the wall wire (fwd + rev); each distinct edge is rebuilt
    // once so both references share the new edge.
    let (new_wall_face_id, wall_forward) = rebuild_rim_wall(
        topo,
        current_wall,
        &rim.rim,
        rim.anchor,
        (wall_edge, wall_v),
        rim.wall_face,
    )?;
    face_replacements.insert(rim.wall_face, new_wall_face_id);

    // --- Conical band between the two contact circles. ---
    // Degenerate-seam wire (plate circle, seam up, wall circle reversed, seam
    // down). The seam runs plate_v → wall_v, so this fixed order always closes.
    // The shared circle edges are used opposite to the standard-wound cap and
    // wall, keeping the shell manifold.
    let band_reversed = cone_band_needs_reversal(topo, &stripe.surface, rim)?;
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
    let band_wire_id = topo.add_wire(band_wire);
    let mut band_face = Face::new(band_wire_id, Vec::new(), stripe.surface.clone());
    if band_reversed {
        band_face.set_reversed(true);
    }
    let band_face_id = topo.add_face(band_face);

    Ok(band_face_id)
}

/// Point a planar band's stored normal along its loop's winding.
///
/// [`crate::chamfer_extrusion::orient_band`] makes the band's wire run
/// against its neighbour's, so the loop, read in its effective direction,
/// winds counter-clockwise about the band's outward normal. A planar stripe
/// takes its normal from `spine tangent × (contact 2 − contact 1)`, whose
/// sign follows the spine's direction and the order of the edge's two faces,
/// not the material: half the time it points into the solid, and the band's
/// loop then winds clockwise about its own normal. The mesher and the volume
/// integrals read such a face inside out (the `modifier_ops` fuzz finding of
/// Fuzz Smoke run 47648369998: a box edge's band, chamfered together with a
/// boss rim, wound against both its neighbours and the body read 0.071 short).
/// The plane is turned to agree with the winding (Newell's normal over every
/// edge sampled across its whole stored trim); a band whose winding is
/// degenerate, or one of whose edges has no stored parameter range, is left
/// as it is.
///
/// # Errors
///
/// Returns [`BlendError`] if a topology lookup fails.
fn orient_planar_band(topo: &mut Topology, band: FaceId) -> Result<(), BlendError> {
    let face = topo.face(band)?;
    let FaceSurface::Plane { normal, d } = *face.surface() else {
        return Ok(());
    };
    let mut loop_points: Vec<Point3> = Vec::new();
    for used in topo.wire(face.outer_wire())?.edges() {
        let edge = topo.edge(used.edge())?;
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        // Read only the edge's stored parameter authority; a band edge without
        // it leaves the band as it was.
        let Ok((t0, t1)) = edge.strict_domain() else {
            return Ok(());
        };
        let first = loop_points.len();
        for i in 0..8 {
            let t = t0 + (t1 - t0) * f64::from(i) / 8.0;
            loop_points.push(edge.curve().evaluate_with_endpoints(t, start, end));
        }
        loop_points.push(edge.curve().evaluate_with_endpoints(t1, start, end));
        if !used.is_forward() {
            loop_points[first..].reverse();
        }
        // The next edge starts where this one ends.
        loop_points.pop();
    }
    let Some(&origin) = loop_points.first() else {
        return Ok(());
    };
    // Newell's sum, about the loop's first point to keep the products small.
    let mut winding = Vec3::new(0.0, 0.0, 0.0);
    for (i, &p) in loop_points.iter().enumerate() {
        let q = loop_points[(i + 1) % loop_points.len()];
        winding += (p - origin).cross(q - origin);
    }
    // The stored loop winds about the stored normal; `reversed` turns both.
    if normal.dot(winding) < 0.0 {
        topo.face_mut(band)?.set_surface(FaceSurface::Plane {
            normal: -normal,
            d: -d,
        });
    }
    Ok(())
}

/// Flag an open strip's cone band `reversed` where its geometric normal points
/// into the solid.
///
/// A cone's own normal always points away from its axis, which is out of the
/// body on a post's rim and into it at the mouth of a hole. The strip's loop
/// is turned to match its neighbours whichever way the flag stands, so a wrong
/// one still passes for a consistent shell. As in the closed rims, a bevel
/// faces between the two faces it replaces: its normal agrees with the sum of
/// theirs at the contacts.
///
/// # Errors
///
/// Returns [`BlendError`] if a topology lookup fails or a normal cannot be
/// read at a contact.
fn orient_conical_band(
    topo: &mut Topology,
    band: FaceId,
    stripe: &Stripe,
) -> Result<(), BlendError> {
    if !matches!(topo.face(band)?.surface(), FaceSurface::Cone(_)) {
        return Ok(());
    }
    let middle = |contact: &NurbsCurve| {
        let (t0, t1) = contact.domain();
        contact.evaluate(t0.midpoint(t1))
    };
    let normal_at = |face: FaceId, point: Point3| -> Result<Vec3, BlendError> {
        let surface = topo.face(face)?.surface();
        if let FaceSurface::Plane { normal, .. } = surface {
            return Ok(*normal);
        }
        let (u, v) = surface
            .project_point(point)
            .ok_or(BlendError::TrimmingFailure { face })?;
        Ok(surface.normal(u, v))
    };
    let at = [middle(&stripe.contact1), middle(&stripe.contact2)];
    let mut outward_sum = Vec3::new(0.0, 0.0, 0.0);
    for (support, point) in [stripe.face1, stripe.face2].into_iter().zip(at) {
        let normal = normal_at(support, point)?;
        outward_sum += if topo.face(support)?.is_reversed() {
            -normal
        } else {
            normal
        };
    }
    let reversed = normal_at(band, at[0] + (at[1] - at[0]) * 0.5)?.dot(outward_sum) < 0.0;
    topo.face_mut(band)?.set_reversed(reversed);
    Ok(())
}

/// Decide whether a rim-chamfer cone band must carry `reversed` so its outward
/// normal points away from the solid.
///
/// Mirrors `torus_band_needs_reversal` in `fillet_builder`: the band's outward
/// axial direction is the one pointing from the wall contact back toward the
/// plate, and the band is reversed when the surface's geometric normal at the
/// mid-generator point opposes it. That rule is tied to how the plate–cylinder
/// and frustum-cap arms orient their cones, so it stays theirs.
///
/// A cone wall whose rim is a hole in the plate (a countersink's entry, a
/// frustum boss's foot) comes from the plate-past-the-rim construction, and a
/// concave one fills its corner, which that axial rule gets backwards. There
/// the band's outward normal is read directly: a bevel faces between the two
/// faces it replaces, so its normal agrees with the sum of theirs at the
/// contacts, convex or concave.
///
/// # Errors
///
/// Returns [`BlendError`] if a support face cannot be read or the wall
/// contact does not project onto the wall.
fn cone_band_needs_reversal(
    topo: &Topology,
    surface: &FaceSurface,
    rim: &ClosedRimInfo,
) -> Result<bool, BlendError> {
    use remus_math::traits::ParametricSurface;
    let FaceSurface::Cone(cone) = surface else {
        return Ok(false);
    };
    let plate_pt = rim.plate_circle.evaluate(0.0);
    let wall_pt = rim.wall_circle.evaluate(0.0);
    // Midpoint of the straight generator between the two contacts.
    let mid = Point3::new(
        (plate_pt.x() + wall_pt.x()) * 0.5,
        (plate_pt.y() + wall_pt.y()) * 0.5,
        (plate_pt.z() + wall_pt.z()) * 0.5,
    );
    let (u, v) = ParametricSurface::project_point(cone, mid);
    let n = ParametricSurface::normal(cone, u, v);

    let wall = topo.face(rim.wall_face)?;
    let past_rim = matches!(rim.cap_rim_wire, CapRimWire::Inner(_))
        && matches!(wall.surface(), FaceSurface::Cone(_));
    if !past_rim {
        let axis = cone.axis();
        let to_plate = rim.plate_circle.center() - rim.wall_circle.center();
        return Ok(n.dot(axis * axis.dot(to_plate)) < 0.0);
    }
    let plate = topo.face(rim.plane_face)?;
    // A plane's normal ignores `(u, v)`.
    let mut outward_sum = plate.surface().normal(0.0, 0.0);
    if plate.is_reversed() {
        outward_sum = -outward_sum;
    }
    let (wu, wv) = wall
        .surface()
        .project_point(wall_pt)
        .ok_or(BlendError::TrimmingFailure {
            face: rim.wall_face,
        })?;
    let wall_normal = wall.surface().normal(wu, wv);
    outward_sum += if wall.is_reversed() {
        -wall_normal
    } else {
        wall_normal
    };
    Ok(n.dot(outward_sum) < 0.0)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::*;
    use remus_topology::adjacency::AdjacencyIndex;
    use remus_topology::test_utils::make_unit_cube_manifold;

    /// Find the first manifold edge of the solid (shared by exactly 2 faces).
    fn find_manifold_edge(topo: &Topology, solid: SolidId) -> EdgeId {
        let adjacency = AdjacencyIndex::build(topo, solid).unwrap();
        let shell_id = topo.solid(solid).unwrap().outer_shell();
        let faces = topo.shell(shell_id).unwrap().faces().to_vec();

        for &fid in &faces {
            let face = topo.face(fid).unwrap();
            let wire = topo.wire(face.outer_wire()).unwrap();
            for oe in wire.edges() {
                let adj = adjacency.faces_for_edge(oe.edge());
                if adj.len() == 2 {
                    return oe.edge();
                }
            }
        }
        panic!("cube should have manifold edges");
    }

    #[test]
    fn chamfer_builder_symmetric() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let target_edge = find_manifold_edge(&topo, solid);

        let shell_id = topo.solid(solid).unwrap().outer_shell();
        let original_face_count = topo.shell(shell_id).unwrap().faces().len();

        let mut builder = ChamferBuilder::new(&mut topo, solid);
        builder.add_edges_symmetric(&[target_edge], 0.1);
        let result = builder.build().unwrap();
        assert_chamfer(&topo, solid, target_edge, &result);
        assert_eq!(original_face_count, 6);
    }

    #[test]
    fn chamfer_builder_distance_angle() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let target_edge = find_manifold_edge(&topo, solid);

        let shell_id = topo.solid(solid).unwrap().outer_shell();
        let original_face_count = topo.shell(shell_id).unwrap().faces().len();

        // 45-degree angle means d2 = distance * tan(45deg) = distance.
        let distance = 0.15;
        let angle = std::f64::consts::FRAC_PI_4;

        let mut builder = ChamferBuilder::new(&mut topo, solid);
        builder.add_edges_distance_angle(&[target_edge], distance, angle);
        let result = builder.build().unwrap();
        assert_chamfer(&topo, solid, target_edge, &result);
        assert_eq!(original_face_count, 6);
    }

    #[test]
    fn chamfer_builder_empty_edges_error() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);

        let builder = ChamferBuilder::new(&mut topo, solid);
        let result = builder.build();
        assert!(result.is_err(), "empty edge set should produce an error");
    }

    fn assert_chamfer(topo: &Topology, input: SolidId, edge: EdgeId, result: &BlendResult) {
        assert_ne!(result.solid, input);
        assert!(!result.is_partial && result.failed.is_empty());
        assert_eq!(result.succeeded, vec![edge]);
        let shell = topo
            .shell(topo.solid(result.solid).unwrap().outer_shell())
            .unwrap();
        assert_eq!(shell.faces().len(), 7);
        remus_topology::validation::validate_shell_closed(shell, topo).unwrap();
        remus_topology::validation::validate_shell_manifold(shell, topo).unwrap();
        assert_eq!(
            topo.shell(topo.solid(input).unwrap().outer_shell())
                .unwrap()
                .faces()
                .len(),
            6
        );
        let origins = result.face_origins.as_ref().unwrap();
        assert_eq!(origins.survived.len(), 6);
        assert_eq!(origins.created.len(), 1);
        assert!(origins.created_unattributed.is_empty());
    }
}
