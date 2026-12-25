// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! BuilderSolid — 4-phase shell assembly.
//!
//! Takes BOP-selected faces and assembles them into manifold shells,
//! classifies shells as Growth/Hole, and nests holes inside growth shells.
//!
//! # Phases
//!
//! 1. **`perform_shapes_to_avoid`** — iterative free-edge removal
//! 2. **`perform_loops`** — connectivity flood-fill into shells
//! 3. **`perform_areas`** — Growth vs Hole classification
//! 4. **Assemble** — build final Solid from shells

use remus_math::compact_sort::CompactSort;
use std::collections::VecDeque;

use remus_math::det_hash::{DetHashMap, DetHashSet, DetState};
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeDomainError, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::wire::{OrientedEdge, WireId};
use std::f64::consts::{PI, TAU};

use super::FaceProvenance;

use crate::bop::SelectedFace;
use crate::error::AlgoError;

/// Edge key for adjacency: canonical `(min, max)` quantized 3D position pair.
///
/// Using quantized positions instead of vertex indices ensures that edges at
/// the same geometric location are recognized as shared, even when faces from
/// different input solids have separate vertex entities at the same position.
type VPair = (QPos, QPos);

/// Build a solid from BOP-selected faces using the 4-phase algorithm.
///
/// # Errors
///
/// Returns [`AlgoError`] if assembly produces no valid shells or
/// topology lookups fail.
#[allow(clippy::too_many_lines)]
pub fn build_solid(
    topo: &mut Topology,
    selected: &[SelectedFace],
    cap_planes: &[CapPlane],
    lineage: &mut super::split_types::EdgeLineageLog,
) -> Result<SolidId, AlgoError> {
    Ok(build_solid_with_origins(topo, selected, cap_planes, lineage)?.0)
}

/// Like [`build_solid`], but also returns each result face's provenance:
/// `(result face, Some(input source face) | None for a synthesised face)`.
///
/// `face_origins` is maintained as a vector parallel to `face_ids` —
/// the in-place edge/vertex rebuilds (`&mut [FaceId]`) replace faces by
/// position so the parallel entries stay aligned; only the length-changing
/// steps (sliver-retain, doubled-face removal, cap synthesis) sync it
/// explicitly. This is purely additive: it never changes `face_ids`, so the
/// assembled geometry is identical to [`build_solid`].
pub fn build_solid_with_origins(
    topo: &mut Topology,
    selected: &[SelectedFace],
    cap_planes: &[CapPlane],
    lineage: &mut super::split_types::EdgeLineageLog,
) -> Result<(SolidId, FaceProvenance), AlgoError> {
    let (regions, origins) = build_solids_with_origins(topo, selected, cap_planes, lineage)?;
    let solid = fold_regions_for_compatibility(topo, &regions)?;
    Ok((solid, origins))
}

/// Assembly's face preparation: reversed copies for flipped selections, then
/// the cleanup passes (sliver drop, zero-length edges, vertex weld,
/// collinear and arc edge splitting, duplicate-edge merge, doubled faces,
/// spur excision, partial-overlap caps). Returns the prepared faces and,
/// parallel to them, the input face each derives from (`None` for a cap).
///
/// [`build_solids_with_origins`] forms shells from these; a store-local
/// boolean keeps them as an open patch.
///
/// # Errors
///
/// Returns [`AlgoError`] if no face is selected or survives, or a pass fails.
pub fn clean_selected_faces(
    topo: &mut Topology,
    selected: &[SelectedFace],
    cap_planes: &[CapPlane],
    lineage: &mut super::split_types::EdgeLineageLog,
) -> Result<(Vec<FaceId>, Vec<Option<FaceId>>), AlgoError> {
    let (faces, sources, checks) =
        clean_selected_faces_tracked(topo, selected, cap_planes, lineage)?;
    checks.check_carriers(topo, &faces)?;
    Ok((faces, sources))
}

/// Cleaned faces, their sources, and outstanding edge checks.
type TrackedCleanFaces = (Vec<FaceId>, Vec<Option<FaceId>>, MergeChecks);

#[derive(Default)]
struct MergeChecks {
    declined: Vec<EdgeId>,
    provisional: Vec<EdgeId>,
}

impl MergeChecks {
    // Shell assembly discards open slivers. Only a use on one of those
    // discarded faces may fall off its carrier. Check every surviving use,
    // including copies made by the intervening cleanup passes.
    fn check_carriers(&self, topo: &Topology, faces: &[FaceId]) -> Result<(), AlgoError> {
        if self.provisional.is_empty() {
            return Ok(());
        }
        let watched: DetHashSet<_> = self.provisional.iter().copied().collect();
        for &id in faces {
            let face = topo.face(id)?;
            for edge in remus_topology::explorer::face_edges(topo, id)? {
                if watched.contains(&edge) && !fits_carrier(topo, topo.edge(edge)?, face.surface())?
                {
                    return Err(AlgoError::AssemblyFailed(format!(
                        "merged edge {edge:?} off incident surface {id:?}"
                    )));
                }
            }
        }
        Ok(())
    }
}

/// [`clean_selected_faces`], also returning the edges of conic × NURBS pairs
/// the duplicate-edge merge declined to unify (their fitted-copy bound was not
/// proven). Shell assembly refuses a result that leaves one of them free.
fn clean_selected_faces_tracked(
    topo: &mut Topology,
    selected: &[SelectedFace],
    cap_planes: &[CapPlane],
    lineage: &mut super::split_types::EdgeLineageLog,
) -> Result<TrackedCleanFaces, AlgoError> {
    if selected.is_empty() {
        return Err(AlgoError::AssemblyFailed(
            crate::error::NO_FACES_SELECTED.into(),
        ));
    }
    log::debug!("BuilderSolid: {} faces selected", selected.len());
    if std::env::var("BK_FACES").is_ok() {
        for sf in selected {
            log::debug!(
                "SELECTED face={:?} src={:?} reversed={}",
                sf.face_id,
                sf.source_face,
                sf.reversed
            );
        }
    }

    // Step 0: Create reversed copies for Cut B-faces
    let mut face_ids: Vec<FaceId> = Vec::with_capacity(selected.len());
    // Provenance parallel to `face_ids`: the input face each entry derives from.
    let mut sources: Vec<Option<FaceId>> = Vec::with_capacity(selected.len());
    for sf in selected {
        if sf.reversed {
            let face = topo.face(sf.face_id)?;
            let surface = face.surface().clone();
            let outer_wire = face.outer_wire();
            let inner_wires = face.inner_wires().to_vec();
            // `SelectedFace::reversed` is a flip request relative to the
            // face's CURRENT orientation. A tool face already stored
            // reversed (e.g. a flattened planar-NURBS extrusion wall)
            // flips back to forward; constructing `new_reversed`
            // unconditionally would no-op for it and leave the face
            // pointing into the result material.
            let flipped_face = if face.is_reversed() {
                Face::new(outer_wire, inner_wires, surface)
            } else {
                Face::new_reversed(outer_wire, inner_wires, surface)
            };
            face_ids.push(topo.add_face(flipped_face));
        } else {
            face_ids.push(sf.face_id);
        }
        sources.push(Some(sf.source_face));
    }

    // A whole torus (the untrimmed fundamental polygon, whose two seams are
    // zero-length `Line` loops at one vertex) is a closed surface on its own:
    // it shares no edge with any other face and none of the passes below has
    // anything to do for it. They would undo it instead. Its outer wire is
    // all `Line` edges at one position, which the sliver pass reads as a
    // face of no area and drops: a sealed torus cavity carried through a
    // boolean that never touched it vanished from a valid result (#2304).
    // The zero-length-edge pass would strip both seams, and the duplicate
    // merge would read the two seams as one edge. Such faces are set aside
    // here and handed back after the passes, unchanged.
    let mut whole_tori: Vec<FaceId> = Vec::new();
    let mut whole_tori_sources: Vec<Option<FaceId>> = Vec::new();
    let mut index = 0;
    while index < face_ids.len() {
        if super::fill_images_faces::closed_torus_face(topo, face_ids[index])? {
            whole_tori.push(face_ids.remove(index));
            whole_tori_sources.push(sources.remove(index));
        } else {
            index += 1;
        }
    }
    if face_ids.is_empty() {
        return Ok((whole_tori, whole_tori_sources, MergeChecks::default()));
    }

    // BK_FACES=3 dumps after EVERY assembly step (sliver, zero-len, weld,
    // collinear, arc-split, merge, doubled, spur, cap) to find the step that
    // creates a stray face.
    let trace_steps = std::env::var("BK_FACES").is_ok_and(|v| v == "3");
    if trace_steps {
        dump_face_wires(topo, &face_ids, "FACES step00-selected");
    }

    // Step 0a-pre: Drop degenerate sliver faces — all-Line outer wires with
    // fewer than 3 distinct vertex positions enclose zero area (e.g. a loft
    // band built over a duplicated profile point, giving [e, e-reversed]).
    // Keeping them turns their edges non-manifold in an otherwise valid
    // result. Faces with curved edges are exempt (two half-circles bound a
    // real disc with only 2 vertices).
    retain_aligned(&mut face_ids, &mut sources, |&fid| {
        !is_degenerate_line_sliver(topo, fid)
    });
    if face_ids.is_empty() {
        return Err(AlgoError::AssemblyFailed(
            "all faces degenerate slivers".into(),
        ));
    }
    if trace_steps {
        dump_face_wires(topo, &face_ids, "FACES step01-sliver");
    }

    // Step 0a-pre2: Strip zero-length Line edges from wires (duplicated
    // input vertices produce them; their twin lives only on the degenerate
    // slivers removed above, so they would survive as free edges).
    remove_zero_length_edges(topo, &mut face_ids)?;
    if trace_steps {
        dump_face_wires(topo, &face_ids, "FACES step02-zerolen");
    }

    // Step 0a-pre3: Weld vertices that are coincident within snap tolerance.
    // Intersection in the pavefiller can place a vertex a few ULPs short of an
    // exact pre-existing vertex (e.g. a coincident-arc tangent point landing at
    // -11.999999 vs the body's -12.0). Such near-duplicates quantize to
    // different cells at MERGE_TOL, so the duplicate-edge merge never unifies
    // the two faces' partitions and the shared boundary stays open. Snapping
    // them to one canonical vertex (and dropping the resulting zero-length
    // slivers) lets the merge below see identical partitions.
    weld_coincident_vertices(topo, &mut face_ids, lineage)?;
    if trace_steps {
        dump_face_wires(topo, &face_ids, "FACES step03-weld");
    }

    // Step 0a: Split Line edges at intermediate collinear vertices.
    // Adjacent faces can partition the same geometric boundary differently
    // (one whole edge vs several sub-edges split at paves); refining every
    // Line edge against the global vertex set gives both sides identical
    // partitions so the merge below can unify them.
    split_edges_at_collinear_vertices(topo, &mut face_ids, lineage)?;
    if trace_steps {
        dump_face_wires(topo, &face_ids, "FACES step04-collinear");
    }

    // Step 0a2: The same refinement for curved (Circle/Ellipse) rims. A
    // coincident rounded corner can arrive split at a seam vertex on one
    // operand but whole on the other; splitting each arc at the global vertex
    // set lets the merge below unify the shared rim.
    split_arc_edges_at_collinear_vertices(topo, &mut face_ids, lineage)?;
    if trace_steps {
        dump_face_wires(topo, &face_ids, "FACES step05-arcsplit");
    }

    // Step 0b: Merge duplicate edges across selected faces.
    // Faces from different input solids may have separate edge entities for the
    // same geometric boundary. Merge them by quantized endpoint position so that
    // the BuilderSolid's connectivity flood-fill sees shared edges.
    // This is operation-safe: only operates on BOP-selected faces.
    let checks = merge_duplicate_edges(topo, &mut face_ids)?;
    // BK_FACES=1 dumps the selected faces' wires after the merge (edge IDs +
    // curve kinds + endpoints) for diagnosing lost/shared-edge defects.
    // BK_FACES=2 dumps the same AFTER spur-excise + normalize (the result
    // faces' actual wires).
    if std::env::var("BK_FACES").is_ok() {
        dump_face_wires(topo, &face_ids, "FACES post-merge");
    }

    // Step 0b2: Drop doubled faces — two (or more) selected faces whose outer
    // wires reference the identical set of (merged) edge entities. Such faces
    // are geometrically coincident copies bounding zero volume between them
    // (e.g. the baseplate dovetail groove cut: the slanted slab wall and the
    // groove flank each emit the same corner triangle, and after edge-merging
    // both reference the same three edges). Keeping them makes every shared edge
    // incident to 3+ faces (non-manifold). Removing the whole group is sound:
    // coincident faces with one identical boundary cancel.
    remove_doubled_faces(topo, &mut face_ids, &mut sources);
    if trace_steps {
        dump_face_wires(topo, &face_ids, "FACES step06-doubled");
    }
    if trace_steps {
        dump_face_wires(topo, &face_ids, "FACES step06-doubled");
    }

    // Step 0b3: Excise out-and-back spurs — the same edge traversed forward
    // then immediately backward is a zero-width excursion contributing two
    // uses of one edge to a single face (a coincident-ring re-trace woven
    // through a wall's wire at a concave corner). Removing the pair never
    // changes the enclosed region. A face whose outer wire collapses below
    // 3 edges was ONLY the excursion (a slit) and is dropped entirely.
    excise_out_and_back_spurs(topo, &mut face_ids, &mut sources);
    if std::env::var("BK_FACES").is_ok_and(|v| v == "2") {
        dump_face_wires(topo, &face_ids, "FACES post-spur");
    }
    if trace_steps {
        dump_face_wires(topo, &face_ids, "FACES step07-spur");
    }

    if face_ids.is_empty() {
        return Err(AlgoError::AssemblyFailed(
            "all faces avoided (all have free edges)".into(),
        ));
    }

    // Step 0c: Synthesise the floor/ceiling cap of a partial coplanar
    // same-domain overlap (e.g. a body whose rounded corner overhangs a
    // chamfered socket — gridfinity compartmented bin). The BOP selector
    // discarded both faces of such an overlap, leaving a closed planar loop of
    // free edges where the larger face's overhang remainder should be. Cap each
    // such loop with a planar face that reuses the existing edges.
    cap_partial_overlap_free_loops(topo, &mut face_ids, &mut sources, cap_planes)?;
    if trace_steps {
        dump_face_wires(topo, &face_ids, "FACES step08-cap");
    }

    face_ids.extend(whole_tori);
    sources.extend(whole_tori_sources);
    Ok((face_ids, sources, checks))
}

/// Refuse assembly when an edge of a declined conic × NURBS pair is left
/// with a single use: the pair could not be shown to be one curve, so its
/// edges were kept apart, and a free one would make the result an open body.
fn reject_free_declined_edges(
    topo: &Topology,
    face_ids: &[FaceId],
    declined: &[EdgeId],
) -> Result<(), AlgoError> {
    if declined.is_empty() {
        return Ok(());
    }
    let watched: DetHashSet<EdgeId> = declined.iter().copied().collect();
    let mut uses: DetHashMap<EdgeId, usize> = DetHashMap::default();
    for &fid in face_ids {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid)?.edges() {
                if watched.contains(&oe.edge()) {
                    *uses.entry(oe.edge()).or_default() += 1;
                }
            }
        }
    }
    let mut free: Vec<EdgeId> = uses
        .into_iter()
        .filter_map(|(edge, count)| (count == 1).then_some(edge))
        .collect();
    if free.is_empty() {
        return Ok(());
    }
    free.compact_sort_unstable_by_key(|e| e.index());
    Err(AlgoError::AssemblyFailed(format!(
        "conic and NURBS edges {free:?} share their endpoints but are not a certified \
         fitted copy, and leave the shell open"
    )))
}

/// Assemble every disconnected growth region as its own solid.
///
/// Unlike [`build_solid_with_origins`], this is the first-class cellular
/// result path: it does not hide disconnected regions in one outer shell.
/// The returned provenance is total over all returned solids.
///
/// # Errors
///
/// Returns [`AlgoError`] if selection, shell construction, or deterministic
/// cavity assignment fails.
#[allow(clippy::too_many_lines)]
pub fn build_solids_with_origins(
    topo: &mut Topology,
    selected: &[SelectedFace],
    cap_planes: &[CapPlane],
    lineage: &mut super::split_types::EdgeLineageLog,
) -> Result<(Vec<SolidId>, FaceProvenance), AlgoError> {
    let (face_ids, sources, checks) =
        clean_selected_faces_tracked(topo, selected, cap_planes, lineage)?;
    reject_endless_cylinder_faces(topo, &face_ids)?;
    reject_free_declined_edges(topo, &face_ids, &checks.declined)?;

    // Snapshot provenance now that face_ids / sources are final and parallel:
    // map each result-bound face to the input face it derives from (None for a
    // synthesised cap). Queried after assembly against the actual result faces.
    let face_source: DetHashMap<FaceId, Option<FaceId>> = face_ids
        .iter()
        .copied()
        .zip(sources.iter().copied())
        .collect();
    if std::env::var("BK_FACES").is_ok_and(|v| v == "3") {
        // Pre-assemble wire dump WITH vertex IDs: catches a face whose wire
        // references a different vertex than its twin (merge-key split).
        for &fid in &face_ids {
            let Ok(face) = topo.face(fid) else {
                continue;
            };
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let Ok(wire) = topo.wire(wid) else {
                    continue;
                };
                let mut parts = Vec::new();
                for oe in wire.edges() {
                    let Ok(edge) = topo.edge(oe.edge()) else {
                        continue;
                    };
                    parts.push(format!(
                        "{:?}{} {:?}->{:?}",
                        oe.edge(),
                        if oe.is_forward() { "+" } else { "-" },
                        edge.start(),
                        edge.end()
                    ));
                }
                log::debug!(
                    "FACES pre-assemble-vids face={fid:?} wire={wid:?} [{}]",
                    parts.join(" ")
                );
            }
        }
    }
    if std::env::var("BK_FACES").is_ok_and(|v| v == "3") {
        let mut rows: Vec<(usize, usize)> = face_ids
            .iter()
            .zip(sources.iter())
            .map(|(f, s)| {
                (
                    f.index(),
                    s.map(remus_topology::arena::Id::index)
                        .unwrap_or(usize::MAX),
                )
            })
            .collect();
        rows.compact_sort_unstable();
        log::debug!("FACES pre-assemble face_ids={rows:?}");
    }

    // Phase 2: Build shells via connectivity flood-fill. A whole torus is a
    // shell by itself. Its seams have no extent, so their adjacency keys are
    // the one seam point: the flood fill would join it to any other face
    // with an edge of no length at that point.
    let mut connected = Vec::with_capacity(face_ids.len());
    let mut whole_tori = Vec::new();
    for &face in &face_ids {
        if super::fill_images_faces::closed_torus_face(topo, face)? {
            whole_tori.push(vec![face]);
        } else {
            connected.push(face);
        }
    }
    let mut shells = if connected.is_empty() {
        Vec::new()
    } else {
        perform_loops(topo, &connected)?
    };
    shells.extend(whole_tori);

    if shells.is_empty() {
        return Err(AlgoError::AssemblyFailed("no shells formed".into()));
    }

    // Phase 3: Classify Growth vs Hole
    let (growth, holes) = perform_areas(topo, &shells);

    if growth.is_empty() {
        return Err(AlgoError::AssemblyFailed(
            "no outer shell found (all shells classified as holes)".into(),
        ));
    }

    // Phase 4: Assemble
    let solids = assemble_regions(topo, growth, holes, &face_source)?;
    let mut origins = Vec::new();
    for &solid in &solids {
        let faces = remus_topology::explorer::solid_faces(topo, solid)?;
        checks.check_carriers(topo, &faces)?;
        origins.extend(
            faces
                .into_iter()
                .map(|face| (face, face_source.get(&face).copied().flatten())),
        );
    }
    Ok((solids, origins))
}

/// Retain entries of `items` for which `keep` is true, dropping the same
/// positions from the parallel `aligned` vector. The predicate runs exactly
/// once per element (a precomputed mask), so side effects are not duplicated.
fn retain_aligned<T, U>(
    items: &mut Vec<T>,
    aligned: &mut Vec<U>,
    mut keep: impl FnMut(&T) -> bool,
) {
    debug_assert_eq!(items.len(), aligned.len());
    let mask: Vec<bool> = items.iter().map(&mut keep).collect();
    let mut idx = 0;
    items.retain(|_| {
        let k = mask.get(idx).copied().unwrap_or(true);
        idx += 1;
        k
    });
    let mut idx = 0;
    aligned.retain(|_| {
        let k = mask.get(idx).copied().unwrap_or(true);
        idx += 1;
        k
    });
}

/// Restore the stored winding convention on cylinder and cone faces before edge merge.
///
/// Splitter loops are geometrically closed but can arrive wound with an outer
/// loop opposing the stored surface normal, or an inner loop following it.
/// That makes every merged edge on a cut/intersect pocket disagree with its
/// adjacent face even though the selected surfaces and volumes are correct.
/// Multi-opening walls compare contractible loops in seam-unwrapped UV so
/// opposite sides of the carrier use the same orientation reference.
pub(super) fn orient_revolved_face_wires(
    topo: &mut Topology,
    selected: &[SelectedFace],
) -> Result<(), AlgoError> {
    let mut processed = DetHashSet::default();
    for selected_face in selected {
        let face_id = selected_face.face_id;
        if !processed.insert(face_id) {
            continue;
        }
        let (surface, outer, inners) = {
            let face = topo.face(face_id)?;
            // A recognized converted-cylinder wall carried as NURBS gets the
            // same outer-wire repair as an analytic lateral: the band emitter
            // builds geometric loops whose orientation follows construction
            // order, not the stored-normal convention. The chart area comes
            // from the recovered cylinder's exact (angle, axial) chart (see
            // `wall_wire_chart_area`), not the NURBS Newton projection.
            // Inner wires: wall bands carry none (bands are emitted without
            // holes), so no inner-wire repair is needed for walls.
            let is_wall = matches!(face.surface(), FaceSurface::Nurbs(nurbs)
                if crate::pave_filler::helpers::rational_cylinder_wall(
                    nurbs,
                    remus_math::tolerance::Tolerance::new(),
                )
                .is_some());
            if !matches!(
                face.surface(),
                FaceSurface::Cylinder(_)
                    | FaceSurface::Cone(_)
                    | FaceSurface::Sphere(_)
                    | FaceSurface::Torus(_)
            ) && !is_wall
            {
                continue;
            }
            (
                face.surface().clone(),
                face.outer_wire(),
                face.inner_wires().to_vec(),
            )
        };
        let (oriented_outer, outer_changed) = if matches!(surface, FaceSurface::Torus(_)) {
            match revolved_wire_uv_area(topo, outer, &surface)? {
                Some(area) if area < 0.0 => (reverse_wire(topo, outer)?, true),
                _ => (outer, false),
            }
        } else if matches!(surface, FaceSurface::Sphere(_)) && !inners.is_empty() {
            (outer, false)
        } else if let FaceSurface::Sphere(sphere) = &surface
            && let Some(area) = sphere_wire_chart_area(topo, outer, sphere)?
        {
            // The loop's signed area in the sphere's own (longitude,
            // latitude) chart fixes which side it bounds. The 3D Newell
            // fallback below cannot: a thin piece along a great circle has a
            // vector area nearly perpendicular to the normal at its centroid
            // (B38, the sphere-in-torus crescent of a sphere-torus
            // intersect), so the coarse chord polygon decides its sign.
            if area < 0.0 {
                (reverse_wire(topo, outer)?, true)
            } else {
                (outer, false)
            }
        } else if matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_))
            && let Some(area) = revolved_wire_uv_area(topo, outer, &surface)?
        {
            if area < 0.0 {
                (reverse_wire(topo, outer)?, true)
            } else {
                (outer, false)
            }
        } else if matches!(surface, FaceSurface::Nurbs(_))
            && let Some(area) = wall_wire_chart_area(topo, outer, &surface)?
        {
            // Same convention as the analytic laterals: negative chart area
            // reverses. BK_WALLORIENT=1 dumps the chart area per wall face.
            if std::env::var("BK_WALLORIENT").is_ok() {
                log::debug!("WALLORIENT face={face_id:?} chart_area={area:.4}");
            }
            if area < 0.0 {
                (reverse_wire(topo, outer)?, true)
            } else {
                (outer, false)
            }
        } else {
            orient_wire_to_surface(topo, outer, &surface, true)?
        };
        let mut changed = outer_changed;
        let mut oriented_inners = Vec::with_capacity(inners.len());
        if matches!(surface, FaceSurface::Torus(_)) {
            for &inner in &inners {
                if revolved_wire_uv_area(topo, inner, &surface)?.is_some_and(|area| area > 0.0) {
                    oriented_inners.push(reverse_wire(topo, inner)?);
                    changed = true;
                } else {
                    oriented_inners.push(inner);
                }
            }
        } else if let FaceSurface::Sphere(sphere) = &surface {
            // An optional reading: an outer wire it cannot sample keeps the
            // longitude chart below, as before.
            let outer_axis = if inners.is_empty() {
                None
            } else {
                sphere_great_circle_axis(topo, oriented_outer, sphere)
                    .ok()
                    .flatten()
            };
            for &inner in &inners {
                // A face bounded by one great circle is a closed hemisphere,
                // and the orthographic chart along that circle's axis reads
                // it exactly, its pole included: a hole runs against the
                // outer wire there. The (longitude, latitude) chart folds at
                // the pole a loop may pass through.
                if let Some(axis) = outer_axis
                    && let Some(area) = sphere_hemisphere_loop_area(topo, inner, sphere, axis)?
                {
                    if area > 0.0 {
                        oriented_inners.push(reverse_wire(topo, inner)?);
                        changed = true;
                    } else {
                        oriented_inners.push(inner);
                    }
                    continue;
                }
                // A hole runs against the chart, like a torus hole; the 3D
                // oracle remains the fallback where the chart cannot read it.
                if let Some(area) = sphere_wire_chart_area(topo, inner, sphere)? {
                    if area > 0.0 {
                        oriented_inners.push(reverse_wire(topo, inner)?);
                        changed = true;
                    } else {
                        oriented_inners.push(inner);
                    }
                    continue;
                }
                let (inner, inner_changed) = orient_wire_to_surface(topo, inner, &surface, false)?;
                changed |= inner_changed;
                oriented_inners.push(inner);
            }
        } else if inners.len() == 1 && matches!(surface, FaceSurface::Cylinder(_)) {
            // A hole runs against the chart. Its signed area there decides
            // that for any contractible loop; the 3D oracle, which compares
            // the loop's vector area with the normal at its centroid, cannot
            // once the loop wraps well over half the wall — the centroid
            // then sits near the axis and the normal there points the other
            // way (the footprint of a slab a post passes through off-centre
            // came back wound like the outer wire). It stays the fallback
            // where the chart cannot read the loop.
            if let Some(area) = revolved_wire_uv_area(topo, inners[0], &surface)? {
                if area > 0.0 {
                    oriented_inners.push(reverse_wire(topo, inners[0])?);
                    changed = true;
                } else {
                    oriented_inners.push(inners[0]);
                }
            } else {
                let (inner, inner_changed) =
                    orient_wire_to_surface(topo, inners[0], &surface, false)?;
                changed |= inner_changed;
                oriented_inners.push(inner);
            }
        } else if !inners.is_empty() && !matches!(surface, FaceSurface::Plane { .. })
        // Planar inner wires (holes) arrive with the B-rep-correct
        // opposite-handed winding from the face splitter (the disc/hole
        // opposition the validator enforces). The UV-area comparison
        // below cannot read a planar hole: `revolved_wire_uv_area`
        // returns None for planes, so `(None, None)` never matches the
        // same-sign arm and the hole survives — EXCEPT the comparison
        // is skipped entirely here; keep planar holes exactly as the
        // splitter built them.
        {
            let outer_area = revolved_wire_uv_area(topo, oriented_outer, &surface)?;
            for &inner in &inners {
                let inner_area = revolved_wire_uv_area(topo, inner, &surface)?;
                match (outer_area, inner_area) {
                    (Some(a), Some(b)) if a.is_sign_positive() == b.is_sign_positive() => {
                        oriented_inners.push(reverse_wire(topo, inner)?);
                        changed = true;
                    }
                    // The outer loop had no contractible UV area (a pointed
                    // cone remainder whose rim reaches the apex, B37 cut leg)
                    // and was aligned to the surface normal by
                    // `orient_wire_to_surface(.., true)` above; hold every
                    // hole to the same oracle in the opposite sense instead
                    // of leaving it in whatever winding the splitter chose.
                    (None, _) => {
                        let (inner, inner_changed) =
                            orient_wire_to_surface(topo, inner, &surface, false)?;
                        changed |= inner_changed;
                        oriented_inners.push(inner);
                    }
                    _ => oriented_inners.push(inner),
                }
            }
        }
        if changed {
            let mut carried_pcurves = Vec::new();
            for wire_id in std::iter::once(outer).chain(inners.iter().copied()) {
                for oriented in topo.wire(wire_id)?.edges() {
                    if let Some(pcurve) = topo
                        .pcurve_oriented(oriented.edge(), face_id, oriented.is_forward())
                        .cloned()
                    {
                        carried_pcurves.push((oriented.edge(), oriented.is_forward(), pcurve));
                    }
                }
            }
            topo.set_face_boundary_wires(face_id, oriented_outer, oriented_inners.clone())?;
            restore_reversed_pcurves(
                topo,
                face_id,
                std::iter::once(oriented_outer).chain(oriented_inners),
                &carried_pcurves,
            )?;
        }
    }
    Ok(())
}

fn restore_reversed_pcurves(
    topo: &mut Topology,
    face_id: FaceId,
    wires: impl Iterator<Item = WireId>,
    carried: &[(EdgeId, bool, remus_topology::pcurve::PCurve)],
) -> Result<(), AlgoError> {
    // Re-key each reversed coedge's exact 2D authority; rebuilding a face loop
    // otherwise retains authority only for uses whose orientation is unchanged.
    let mut uses = Vec::new();
    for wire_id in wires {
        uses.extend(
            topo.wire(wire_id)?
                .edges()
                .iter()
                .map(|oriented| (oriented.edge(), oriented.is_forward())),
        );
    }
    for (edge_id, forward) in uses {
        if topo.pcurve_oriented(edge_id, face_id, forward).is_some() {
            continue;
        }
        let Some((_, _, pcurve)) = carried
            .iter()
            .find(|(edge, old_forward, _)| *edge == edge_id && *old_forward != forward)
        else {
            continue;
        };
        topo.set_pcurve_oriented(
            edge_id,
            face_id,
            forward,
            remus_topology::pcurve::PCurve::new(
                pcurve.curve().clone(),
                pcurve.t_end(),
                pcurve.t_start(),
            ),
        )?;
    }
    Ok(())
}

/// Reverse a wire when its sampled 3D winding has the wrong relationship to
/// the stored surface normal. Outer loops follow it; inner loops oppose it.
fn orient_wire_to_surface(
    topo: &mut Topology,
    wire_id: WireId,
    surface: &FaceSurface,
    same_direction: bool,
) -> Result<(WireId, bool), AlgoError> {
    let Some(alignment) = wire_surface_alignment(topo, wire_id, surface)? else {
        return Ok((wire_id, false));
    };
    if (same_direction && alignment > 0.0) || (!same_direction && alignment < 0.0) {
        return Ok((wire_id, false));
    }
    Ok((reverse_wire(topo, wire_id)?, true))
}

fn reverse_wire(topo: &mut Topology, wire_id: WireId) -> Result<WireId, AlgoError> {
    let wire = topo.wire(wire_id)?;
    let closed = wire.is_closed();
    // A rotation of a closed loop does not change its winding. Keep the same
    // anchor so deterministic edge enumeration is not perturbed by the repair.
    let anchor = wire.edges().first().map(OrientedEdge::edge);
    let mut edges: Vec<_> = wire
        .edges()
        .iter()
        .rev()
        .map(|edge| OrientedEdge::new(edge.edge(), !edge.is_forward()))
        .collect();
    if let Some(position) =
        anchor.and_then(|anchor| edges.iter().position(|oriented| oriented.edge() == anchor))
    {
        edges.rotate_left(position);
    }
    let wire = remus_topology::wire::Wire::new(edges, closed)?;
    Ok(topo.add_wire(wire))
}

/// The angle `curve` turns through about the axis of `cylinder` from the
/// parameter `from` to the parameter `to`, or `None` when it cannot be
/// certified.
///
/// The turn is summed over pieces of the curve, and a piece counts only
/// when it is certain to subtend less than a half turn at the axis: seen
/// along the axis, it lies in a convex region that does not hold the axis.
/// Then the angle between its two ends, taken in `(−π, π)`, IS the angle it
/// turns through, however its parameter runs. A piece that is not certain
/// is halved, within a budget.
///
/// - A line, a circle or an ellipse piece lies in the disc about its middle
///   point whose radius is the curve's greatest speed times half the
///   piece's parameter range.
/// - A spline piece lies in the convex hull of its own control points
///   (positive weights): certain when they all lie strictly within a half
///   turn of one another about the axis. The piece is cut out of the curve
///   by exact knot insertion.
///
/// The curve's speed along its parameter plays no part: an exact rational
/// circle whose knots crowd three of its quarter turns into a thousandth
/// of its range winds once, as its geometry does. (Uniform samples of it
/// all fall in the fourth quarter but one, and the wrapped steps between
/// them sum to nothing.)
fn turn_about_axis(
    curve: &remus_topology::edge::EdgeCurve,
    (start, end): (Point3, Point3),
    (from, to): (f64, f64),
    cylinder: &remus_math::surfaces::CylindricalSurface,
) -> Option<f64> {
    use remus_topology::edge::EdgeCurve;
    use std::f64::consts::{PI, TAU};
    const BUDGET: usize = 1024;
    let (x, y) = (cylinder.x_axis(), cylinder.y_axis());
    // A point seen along the axis, and its angle there.
    let flat = |p: Point3| {
        let w = p - cylinder.origin();
        (w.dot(x), w.dot(y))
    };
    let wrapped =
        |a: (f64, f64), b: (f64, f64)| (b.1.atan2(b.0) - a.1.atan2(a.0) + PI).rem_euclid(TAU) - PI;
    // The floor under a distance from the axis: nothing nearer than this
    // has an angle about it.
    let floor = 1e-9 * cylinder.radius();
    if let EdgeCurve::NurbsCurve(nurbs) = curve {
        if nurbs.weights().iter().any(|w| !w.is_finite() || *w <= 0.0) {
            return None;
        }
        let (lo, hi) = (from.min(to), from.max(to));
        let (d0, d1) = nurbs.domain();
        // The part of the curve between the two parameters.
        let mut piece = nurbs.clone();
        if hi < d1 {
            piece = remus_math::nurbs::knot_ops::curve_split(&piece, hi).ok()?.0;
        }
        if lo > d0 {
            piece = remus_math::nurbs::knot_ops::curve_split(&piece, lo).ok()?.1;
        }
        let mut turned = 0.0;
        let mut budget = BUDGET;
        let mut pieces = vec![piece];
        while let Some(piece) = pieces.pop() {
            budget = budget.checked_sub(1)?;
            let net: Vec<(f64, f64)> = piece.control_points().iter().map(|p| flat(*p)).collect();
            let (&first, &last) = (net.first()?, net.last()?);
            // Every control point within a half turn of the first, on both
            // sides together: the hull does not hold the axis.
            let mut span = (0.0_f64, 0.0_f64);
            let mut clear = true;
            for &point in &net {
                if point.0.hypot(point.1) <= floor {
                    clear = false;
                    break;
                }
                let turn = wrapped(first, point);
                span = (span.0.min(turn), span.1.max(turn));
            }
            if clear && span.1 - span.0 < PI - 1e-6 {
                turned += wrapped(first, last);
                continue;
            }
            let (p0, p1) = piece.domain();
            let (left, right) =
                remus_math::nurbs::knot_ops::curve_split(&piece, 0.5 * (p0 + p1)).ok()?;
            pieces.extend([left, right]);
        }
        return Some(if from <= to { turned } else { -turned });
    }
    let speed = match curve {
        EdgeCurve::Line => (end - start).length(),
        EdgeCurve::Circle(circle) => circle.radius(),
        EdgeCurve::Ellipse(ellipse) => ellipse.semi_major().max(ellipse.semi_minor()),
        // B24: exhaustive over `EdgeCurve` — a spline is followed by its
        // control net above; an open conic has no bound on its speed, and
        // the wire is left unread.
        EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
            return None;
        }
    };
    let at = |t: f64| flat(curve.evaluate_with_endpoints(t, start, end));
    let mut turned = 0.0;
    let mut budget = BUDGET;
    let mut pieces = vec![(from, to)];
    while let Some((t0, t1)) = pieces.pop() {
        budget = budget.checked_sub(1)?;
        let middle = at(0.5 * (t0 + t1));
        let reach = 0.5 * speed * (t1 - t0).abs();
        if middle.0.hypot(middle.1) > reach + floor {
            turned += wrapped(at(t0), at(t1));
        } else if reach <= floor {
            // The curve passes through the axis.
            return None;
        } else {
            let half = 0.5 * (t0 + t1);
            pieces.extend([(t0, half), (half, t1)]);
        }
    }
    Some(turned)
}

/// How many times `wire_id` winds round the axis of the cylinder `surface`:
/// ±1 for a rim, 0 for a loop that closes on the wall (a hole, or a rim, a
/// seam, the other rim and the seam again). `None` when the wire cannot be
/// read with certainty: an edge without a stored parameter range, a curve
/// whose turn about the axis cannot be certified ([`turn_about_axis`]),
/// edges that do not chain vertex to vertex, or a total that is not a
/// whole number of turns.
fn cylinder_wire_winding(topo: &Topology, wire_id: WireId, surface: &FaceSurface) -> Option<i64> {
    let FaceSurface::Cylinder(cylinder) = surface else {
        return None;
    };
    let wire = topo.wire(wire_id).ok()?;
    let mut turned = 0.0;
    let mut chain: Option<(
        remus_topology::vertex::VertexId,
        remus_topology::vertex::VertexId,
    )> = None;
    for oriented in wire.edges() {
        let edge = topo.edge(oriented.edge()).ok()?;
        // Closed by its vertices: each edge starts where the last ended,
        // and the last ends where the first started.
        let (from_vertex, to_vertex) = if oriented.is_forward() {
            (edge.start(), edge.end())
        } else {
            (edge.end(), edge.start())
        };
        chain = Some(match chain {
            None => (from_vertex, to_vertex),
            Some((first, last)) if last == from_vertex => (first, to_vertex),
            Some(_) => return None,
        });
        let (t0, t1) = edge.strict_domain().ok()?;
        let range = if oriented.is_forward() {
            (t0, t1)
        } else {
            (t1, t0)
        };
        turned += turn_about_axis(
            edge.curve(),
            (
                topo.vertex(edge.start()).ok()?.point(),
                topo.vertex(edge.end()).ok()?.point(),
            ),
            range,
            cylinder,
        )?;
    }
    let (first, last) = chain?;
    let turns = (turned / std::f64::consts::TAU).round();
    if first != last || (turned - turns * std::f64::consts::TAU).abs() > 0.1 {
        return None;
    }
    #[allow(clippy::cast_possible_truncation)]
    Some(turns as i64)
}

/// Refuse a cylinder face that has no end.
///
/// The wall of a cylinder is an annulus, and the boundary of a bounded
/// piece of it winds round the axis zero times in all: its loops, each
/// taken with the face on its left, have winding numbers that sum to
/// nothing. So the absolute windings sum to an EVEN number — two rims, or
/// none (a loop that goes up a seam and back winds zero times, and so does
/// a hole in the wall). A face whose loops wind an odd number of times in
/// all runs on along the axis for ever. It is not a face of any solid, yet
/// it passes every check downstream of assembly that looks at edges and
/// vertices alone: a cutter standing in the plane of a shelled box's inner
/// wall, through its floor, came back with the floor's ring as such a face
/// (one rim, nothing above it), validator-clean and accepted, 96 mesh edges
/// open.
///
/// The argument needs every loop's winding, so a face with a loop that
/// cannot be read with certainty is left alone ([`cylinder_wire_winding`]):
/// the guard refuses only what it has counted.
///
/// # Errors
///
/// [`AlgoError::AssemblyFailed`] naming the face.
fn reject_endless_cylinder_faces(topo: &Topology, faces: &[FaceId]) -> Result<(), AlgoError> {
    for &face_id in faces {
        let face = topo.face(face_id)?;
        if let Some(rims) = cylinder_face_rim_count(topo, face)
            && !rims.is_multiple_of(2)
        {
            return Err(AlgoError::AssemblyFailed(format!(
                "cylinder face {face_id:?} has {rims} boundary loop(s) winding round its axis: \
                 it is not bounded along the axis"
            )));
        }
    }
    Ok(())
}

/// The windings of a cylinder face's loops round its axis, as absolute
/// values summed: `None` for a face of another surface, or one with a loop
/// that cannot be read with certainty.
fn cylinder_face_rim_count(topo: &Topology, face: &remus_topology::face::Face) -> Option<u64> {
    let surface = face.surface();
    if !matches!(surface, FaceSurface::Cylinder(_)) {
        return None;
    }
    let mut rims = 0_u64;
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        rims += cylinder_wire_winding(topo, wire, surface)?.unsigned_abs();
    }
    Some(rims)
}

/// Whether the cylinder face `face_id` is bounded along its axis.
///
/// `Some(true)` when every loop of the face could be read and they wind
/// round the axis an even number of times in all, `Some(false)` when they
/// wind an odd number of times (assembly refuses such a face: see
/// `reject_endless_cylinder_faces`), and `None` for a face of another
/// surface or one with a loop that cannot be read with certainty.
///
/// # Errors
///
/// [`AlgoError`] when the face does not exist.
pub fn cylinder_face_is_bounded(
    topo: &Topology,
    face_id: FaceId,
) -> Result<Option<bool>, AlgoError> {
    Ok(cylinder_face_rim_count(topo, topo.face(face_id)?).map(|rims| rims.is_multiple_of(2)))
}

/// A tube-wrapping rim bounds an annulus, so it is not a contractible hole.
pub(super) fn torus_wire_wraps_tube(
    topo: &Topology,
    wire_id: WireId,
    surface: &FaceSurface,
) -> bool {
    let FaceSurface::Torus(torus) = surface else {
        return false;
    };
    let Ok(wire) = topo.wire(wire_id) else {
        return false;
    };
    let mut phis = Vec::new();
    for oriented in wire.edges() {
        let Ok(edge) = topo.edge(oriented.edge()) else {
            return false;
        };
        let (Ok(start), Ok(end), Ok(domain)) = (
            topo.vertex(edge.start()),
            topo.vertex(edge.end()),
            edge.strict_domain(),
        ) else {
            return false;
        };
        let mut points = Vec::new();
        super::pcurve_compute::sample_edge_uniform(
            edge.curve(),
            start.point(),
            end.point(),
            domain,
            32,
            oriented.is_forward(),
            &mut points,
        );
        phis.extend(points.into_iter().map(|point| torus.project_point(point).1));
    }
    if phis.len() < 3 {
        return false;
    }
    phis.push(phis[0]);
    let winding: f64 = phis
        .windows(2)
        .map(|pair| {
            let delta = pair[1] - pair[0];
            (delta + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI
        })
        .sum();
    (winding.abs() - std::f64::consts::TAU).abs() < 1e-6
}

/// Full rings have no enclosed UV area; only contractible boundaries can be compared.
fn revolved_wire_uv_area(
    topo: &Topology,
    wire_id: WireId,
    surface: &FaceSurface,
) -> Result<Option<f64>, AlgoError> {
    if crate::wire_area_memo::enabled()
        && let Some(key) = wire_area_key(topo, wire_id, surface)
    {
        return crate::wire_area_memo::memoized(&key, || {
            measure_revolved_wire_uv_area(topo, wire_id, surface)
        });
    }
    measure_revolved_wire_uv_area(topo, wire_id, surface)
}

/// The exact bits [`measure_revolved_wire_uv_area`] reads for a cylinder or
/// cone wire made of lines, circles and ellipses: the surface, then per edge
/// in traversal order its direction, curve, endpoints and domain. `None` for
/// any other surface or curve, or when a lookup fails (the measurement then
/// reports it).
fn wire_area_key(
    topo: &Topology,
    wire_id: WireId,
    surface: &FaceSurface,
) -> Option<crate::wire_area_memo::WireAreaKey> {
    let mut words: Vec<f64> = Vec::with_capacity(64);
    let point = |words: &mut Vec<f64>, p: remus_math::vec::Point3| {
        words.extend([p.x(), p.y(), p.z()]);
    };
    let vector = |words: &mut Vec<f64>, v: remus_math::vec::Vec3| {
        words.extend([v.x(), v.y(), v.z()]);
    };
    match surface {
        FaceSurface::Cylinder(c) => {
            words.push(1.0);
            point(&mut words, c.origin());
            vector(&mut words, c.axis());
            words.push(c.radius());
            vector(&mut words, c.x_axis());
            vector(&mut words, c.y_axis());
        }
        FaceSurface::Cone(c) => {
            words.push(2.0);
            point(&mut words, c.apex());
            vector(&mut words, c.axis());
            words.push(c.half_angle());
            vector(&mut words, c.x_axis());
            vector(&mut words, c.y_axis());
        }
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => return None,
    }
    for oriented in topo.wire(wire_id).ok()?.edges() {
        let edge = topo.edge(oriented.edge()).ok()?;
        words.push(if oriented.is_forward() { 1.0 } else { -1.0 });
        match edge.curve() {
            EdgeCurve::Line => words.push(0.0),
            EdgeCurve::Circle(c) => {
                words.push(1.0);
                point(&mut words, c.center());
                vector(&mut words, c.normal());
                words.push(c.radius());
                vector(&mut words, c.u_axis());
                vector(&mut words, c.v_axis());
            }
            EdgeCurve::Ellipse(e) => {
                words.push(2.0);
                point(&mut words, e.center());
                vector(&mut words, e.normal());
                words.extend([e.semi_major(), e.semi_minor()]);
                vector(&mut words, e.u_axis());
                vector(&mut words, e.v_axis());
            }
            EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                return None;
            }
        }
        point(&mut words, topo.vertex(edge.start()).ok()?.point());
        point(&mut words, topo.vertex(edge.end()).ok()?.point());
        let (t0, t1) = edge.strict_domain().ok()?;
        words.extend([t0, t1]);
    }
    Some(words.into_iter().map(f64::to_bits).collect())
}

/// The signed area of a revolved face's wire in the surface's `(u, v)`
/// chart, or `None` when it cannot be read.
fn measure_revolved_wire_uv_area(
    topo: &Topology,
    wire_id: WireId,
    surface: &FaceSurface,
) -> Result<Option<f64>, AlgoError> {
    use remus_math::vec::Point2;
    let mut points = Vec::new();
    for oriented in topo.wire(wire_id)?.edges() {
        let edge = topo.edge(oriented.edge())?;
        let domain = edge.strict_domain().map_err(|error| {
            AlgoError::AssemblyFailed(format!("cannot orient cylinder wire: {error}"))
        })?;
        super::pcurve_compute::sample_edge_uniform(
            edge.curve(),
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
            domain,
            32,
            oriented.is_forward(),
            &mut points,
        );
    }
    let Some(mut uv) = points
        .iter()
        .map(|&point| surface.project_point(point).map(|(u, v)| Point2::new(u, v)))
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(None);
    };
    if uv.len() < 3 {
        return Ok(None);
    }
    uv.push(uv[0]);
    let (u_period, v_period) = super::pcurve_compute::surface_periods(surface);
    super::pcurve_compute::unwrap_periodic_params_pub(&mut uv, u_period, v_period);
    // A notched apex cap winds once around u. Its doubled seam has no
    // chart area until the singularity is lifted to an entire pole segment;
    // the sign of the rim winding still fixes the stored-normal convention.
    if let FaceSurface::Cone(cone) = surface
        && topo.wire(wire_id)?.edges().iter().any(|oe| {
            topo.edge(oe.edge()).is_ok_and(|e| {
                [e.start(), e.end()].iter().any(|&v| {
                    topo.vertex(v)
                        .is_ok_and(|v| (v.point() - cone.apex()).length() <= v.tolerance())
                })
            })
        })
    {
        let winding = uv.last().map_or(0.0, |last| last.x() - uv[0].x());
        if winding.abs() > std::f64::consts::PI {
            return Ok(Some(-winding));
        }
    }
    let last = uv[uv.len() - 1];
    if u_period.is_some_and(|period| (last.x() - uv[0].x()).abs() > period * 0.5)
        || v_period.is_some_and(|period| (last.y() - uv[0].y()).abs() > period * 0.5)
    {
        return Ok(None);
    }
    // Translate before summing to avoid cancellation on axially translated parts.
    let origin = uv[0];
    let area: f64 = uv
        .windows(2)
        .map(|pair| {
            let a = pair[0] - origin;
            let b = pair[1] - origin;
            a.x() * b.y() - b.x() * a.y()
        })
        .sum();
    let magnitude: f64 = uv
        .windows(2)
        .map(|pair| {
            let a = pair[0] - origin;
            let b = pair[1] - origin;
            (a.x() * b.y()).abs() + (b.x() * a.y()).abs()
        })
        .sum();
    Ok((area.abs() > remus_math::tolerance::Tolerance::new().relative * magnitude).then_some(area))
}

/// Samples along a wire, each edge as it is traversed.
fn sampled_wire_points(topo: &Topology, wire_id: WireId) -> Result<Vec<Point3>, AlgoError> {
    let mut points = Vec::new();
    for oriented in topo.wire(wire_id)?.edges() {
        let edge = topo.edge(oriented.edge())?;
        let domain = edge.strict_domain().map_err(|error| {
            AlgoError::AssemblyFailed(format!("cannot orient sphere wire: {error}"))
        })?;
        super::pcurve_compute::sample_edge_uniform(
            edge.curve(),
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
            domain,
            32,
            oriented.is_forward(),
            &mut points,
        );
    }
    Ok(points)
}

/// Vector area `½ Σ (pᵢ − c) × (pᵢ₊₁ − c)` of a closed polygon about `c`,
/// and the polygon's length.
fn vector_area(points: &[Point3], center: Point3) -> (Vec3, f64) {
    let mut area = Vec3::new(0.0, 0.0, 0.0);
    let mut length = 0.0;
    for (i, &p) in points.iter().enumerate() {
        let q = points[(i + 1) % points.len()];
        area += (p - center).cross(q - center) * 0.5;
        length += (q - p).length();
    }
    (area, length)
}

/// The unit axis of the great circle a sphere face's outer wire runs
/// along, pointing the way the wire winds about it, or `None` when the wire
/// leaves that circle by more than the linear tolerance (it is then no
/// hemisphere's rim).
fn sphere_great_circle_axis(
    topo: &Topology,
    wire_id: WireId,
    sphere: &remus_math::surfaces::SphericalSurface,
) -> Result<Option<Vec3>, AlgoError> {
    let points = sampled_wire_points(topo, wire_id)?;
    if points.len() < 3 {
        return Ok(None);
    }
    let center = sphere.center();
    let (area, _) = vector_area(&points, center);
    let Ok(axis) = area.normalize() else {
        return Ok(None);
    };
    // A great circle's chord polygon spans the whole disc; anything much
    // smaller is a smaller loop that happens to be planar through nothing.
    let radius = sphere.radius();
    if area.length() < 0.5 * PI * radius * radius {
        return Ok(None);
    }
    let tol = remus_math::tolerance::Tolerance::new().linear;
    Ok(points
        .iter()
        .all(|&p| (p - center).dot(axis).abs() <= tol)
        .then_some(axis))
}

/// Signed area of a wire projected along `axis`, the axis of the great
/// circle bounding a hemisphere face, positive when it winds about `axis`
/// like that rim does.
///
/// The projection maps a closed hemisphere one to one onto its disc, so a
/// hole and the rim keep their relative winding there. `None` unless every
/// sample lies in the closed hemisphere on the side of `axis`, the one the
/// rim bounds, and off its rim somewhere, or when the area is within a
/// tolerance band of the loop. A loop on the other side contradicts the
/// rim's winding, which this chart cannot settle.
fn sphere_hemisphere_loop_area(
    topo: &Topology,
    wire_id: WireId,
    sphere: &remus_math::surfaces::SphericalSurface,
    axis: Vec3,
) -> Result<Option<f64>, AlgoError> {
    let points = sampled_wire_points(topo, wire_id)?;
    if points.len() < 3 {
        return Ok(None);
    }
    let center = sphere.center();
    let tol = remus_math::tolerance::Tolerance::new().linear;
    let heights = points.iter().map(|&p| (p - center).dot(axis));
    let (low, high) = heights.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
        (lo.min(h), hi.max(h))
    });
    if low < -tol || high <= tol {
        return Ok(None);
    }
    let (area, length) = vector_area(&points, center);
    let area = area.dot(axis);
    Ok((area.abs() > tol * length).then_some(area))
}

/// Signed area of a wire in a sphere's `(longitude, latitude)` chart,
/// positive when the loop runs with the outward normal.
///
/// `None` when the chart cannot read the loop: it winds around the polar
/// axis (a polar cap or a hemisphere rim), it reaches a pole, consecutive
/// samples are too far apart in longitude to unwrap, or the area is lost to
/// cancellation. The caller then keeps its 3D fallback.
fn sphere_wire_chart_area(
    topo: &Topology,
    wire_id: WireId,
    sphere: &remus_math::surfaces::SphericalSurface,
) -> Result<Option<f64>, AlgoError> {
    use remus_math::vec::Point2;
    use std::f64::consts::{FRAC_PI_2, PI, TAU};
    // Hole-free poles are the chart's only singularity; a sample this close
    // to one has no usable longitude.
    const POLE_GUARD: f64 = 1e-6;
    // A closed edge is read like any other: a one-edge disc rim is the
    // loop the 3D fallback cannot sign, while a latitude circle or a
    // tilted great circle winds the longitude and declines below.
    let points = sampled_wire_points(topo, wire_id)?;
    if points.len() < 3 {
        return Ok(None);
    }
    let mut uv = Vec::with_capacity(points.len() + 1);
    for &point in &points {
        let (u, v) = sphere.project_point(point);
        if FRAC_PI_2 - v.abs() < POLE_GUARD {
            return Ok(None);
        }
        uv.push(Point2::new(u, v));
    }
    uv.push(uv[0]);
    // Unwrap longitude to the nearest copy of each predecessor.
    for i in 1..uv.len() {
        let previous = uv[i - 1].x();
        let mut u = uv[i].x();
        u -= TAU * ((u - previous) / TAU).round();
        if (u - previous).abs() > FRAC_PI_2 {
            return Ok(None);
        }
        uv[i] = Point2::new(u, uv[i].y());
    }
    if (uv[uv.len() - 1].x() - uv[0].x()).abs() > PI {
        return Ok(None);
    }
    let origin = uv[0];
    let mut area = 0.0;
    let mut magnitude = 0.0;
    for pair in uv.windows(2) {
        let a = pair[0] - origin;
        let b = pair[1] - origin;
        area += a.x() * b.y() - b.x() * a.y();
        magnitude += (a.x() * b.y()).abs() + (b.x() * a.y()).abs();
    }
    if area.abs() <= remus_math::tolerance::Tolerance::new().relative * magnitude {
        return Ok(None);
    }
    // d(point)/du x d(point)/dv runs along +normal for a right-handed frame.
    let handedness = sphere.x_axis().cross(sphere.y_axis()).dot(sphere.z_axis());
    Ok(Some(area * handedness.signum()))
}

/// Signed chart area of a wire on a recognized converted-cylinder wall.
///
/// Same role as [`revolved_wire_uv_area`] for analytic laterals, but the
/// chart is the recovered cylinder's exact (angle, axial) projection — the
/// NURBS surface's own Newton projection is unusable here (it falls back to
/// the domain midpoint on convergence failure, collapsing the loop). The
/// angle is unwrapped against the predecessor (nearest period copy), and a
/// loop whose unwrapped end does not rejoin its start declines (None), like
/// the analytic path's period-closure check. The angle runs the same way as
/// the analytic cylinder u (both from the same recovered cylinder), so the
/// sign convention matches the analytic arm: negative reverses.
fn wall_wire_chart_area(
    topo: &Topology,
    wire_id: WireId,
    surface: &FaceSurface,
) -> Result<Option<f64>, AlgoError> {
    use remus_math::vec::Point2;
    let FaceSurface::Nurbs(nurbs) = surface else {
        return Ok(None);
    };
    let Some(wall) = crate::pave_filler::helpers::rational_cylinder_wall(
        nurbs,
        remus_math::tolerance::Tolerance::new(),
    ) else {
        return Ok(None);
    };
    let mut points = Vec::new();
    for oriented in topo.wire(wire_id)?.edges() {
        let edge = topo.edge(oriented.edge())?;
        let domain = edge.strict_domain().map_err(|error| {
            AlgoError::AssemblyFailed(format!("cannot orient wall wire: {error}"))
        })?;
        super::pcurve_compute::sample_edge_uniform(
            edge.curve(),
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
            domain,
            32,
            oriented.is_forward(),
            &mut points,
        );
    }
    if points.len() < 3 {
        return Ok(None);
    }
    // Exact chart projection, then the shared period-unwrap (period TAU —
    // the wall chart angle is the cylinder angle, same as the analytic u).
    // Do NOT hand-roll the unwrap: the shared helper rounds multi-period
    // jumps, which a folded walk needs (a single ±period step mis-unwraps a
    // wire that mixes period copies and the band loop measures ~zero area
    // with the wrong sign — the failure this repair exists to prevent).
    let mut uv: Vec<Point2> = points
        .iter()
        .map(|p| {
            let (u, v) = wall.project_point(*p);
            Point2::new(u, v)
        })
        .collect();
    if std::env::var("BK_WALLORIENT").is_ok() {
        let raw: Vec<(f64, f64)> = uv.iter().map(|p| (p.x().to_degrees(), p.y())).collect();
        log::debug!("WALLORIENT raw uv (deg) = {raw:.1?}");
    }
    uv.push(uv[0]);
    super::pcurve_compute::unwrap_periodic_params_pub(&mut uv, Some(std::f64::consts::TAU), None);
    if std::env::var("BK_WALLORIENT").is_ok() {
        let unw: Vec<(f64, f64)> = uv.iter().map(|p| (p.x().to_degrees(), p.y())).collect();
        log::debug!("WALLORIENT unwrapped uv (deg) = {unw:.1?}");
    }
    let origin = uv[0];
    let area: f64 = uv
        .windows(2)
        .map(|pair| {
            let a = pair[0] - origin;
            let b = pair[1] - origin;
            a.x() * b.y() - b.x() * a.y()
        })
        .sum();
    let magnitude: f64 = uv
        .windows(2)
        .map(|pair| {
            let a = pair[0] - origin;
            let b = pair[1] - origin;
            (a.x() * b.y()).abs() + (b.x() * a.y()).abs()
        })
        .sum();
    Ok((area.abs() > remus_math::tolerance::Tolerance::new().relative * magnitude).then_some(area))
}

fn wire_surface_alignment(
    topo: &Topology,
    wire_id: WireId,
    surface: &FaceSurface,
) -> Result<Option<f64>, AlgoError> {
    let wire = topo.wire(wire_id)?;
    let mut points = Vec::with_capacity(wire.edges().len() * 4);
    for oriented in wire.edges() {
        let edge = topo.edge(oriented.edge())?;
        // A closed rim plus a doubled seam bounds a full wrapped cylinder.
        // Its 3D Newell vector projects the whole period onto an arbitrary
        // radial direction, so it cannot decide winding for this correction.
        if edge.start() == edge.end() {
            return Ok(None);
        }
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let domain = edge.strict_domain().map_err(|error| {
            AlgoError::AssemblyFailed(format!(
                "cannot orient cylinder wire with invalid edge domain: {error}"
            ))
        })?;
        let samples = if matches!(edge.curve(), EdgeCurve::Line) {
            1
        } else {
            4
        };
        super::pcurve_compute::sample_edge_uniform(
            edge.curve(),
            start,
            end,
            domain,
            samples,
            oriented.is_forward(),
            &mut points,
        );
    }
    if points.len() < 3 {
        return Ok(None);
    }

    let mut centroid = Vec3::new(0.0, 0.0, 0.0);
    for point in &points {
        centroid += Vec3::new(point.x(), point.y(), point.z());
    }
    let inverse_count = 1.0 / points.len() as f64;
    let centroid = Point3::new(
        centroid.x() * inverse_count,
        centroid.y() * inverse_count,
        centroid.z() * inverse_count,
    );
    let winding = newell_normal(&points);
    if winding.length() < 1e-12 {
        return Ok(None);
    }
    // A complete great-circle rim has its centroid at the sphere center.
    // Projecting that singular point can choose either pole from roundoff,
    // reversing one of two valid hemispheres after a rigid transform. There
    // is no winding oracle at the center: preserve the selected hemisphere.
    if let FaceSurface::Sphere(sphere) = surface {
        let center = sphere.center();
        let roundoff = 64.0
            * f64::EPSILON
            * (sphere.radius() + center.x().abs() + center.y().abs() + center.z().abs());
        if (centroid - center).length() <= roundoff {
            return Ok(None);
        }
    }
    let Some((u, v)) = surface.project_point(centroid) else {
        return Ok(None);
    };
    let alignment = winding.dot(surface.normal(u, v));
    Ok((alignment.abs() > winding.length() * 1e-10).then_some(alignment))
}

// ── Phase 1 ──────────────────────────────────────────────────────────

/// Iteratively remove faces with free (single-face) edges.
///
/// Only removes a face when ALL its edges are free (shared by ≤1 face).
/// This avoids stripping valid faces from multi-region boolean results.
#[allow(dead_code)] // Disabled pending full edge-identity sharing via CommonBlocks
fn perform_shapes_to_avoid(
    topo: &Topology,
    faces: &mut Vec<FaceId>,
) -> Result<Vec<FaceId>, AlgoError> {
    let mut avoided = Vec::new();

    loop {
        let edge_map = build_edge_face_map(topo, faces)?;
        let mut to_remove: DetHashSet<FaceId> = DetHashSet::default();

        // Only remove faces where EVERY edge is free (≤1 face). Removing a
        // face with *any* free edge would strip valid multi-region faces.
        for &fid in faces.iter() {
            let face_keys = face_edge_keys(topo, fid)?;
            if face_keys.is_empty() {
                continue;
            }
            let all_free = face_keys.iter().all(|key| {
                edge_map
                    .get(key)
                    .is_none_or(|faces_for_edge| faces_for_edge.len() <= 1)
            });
            if all_free {
                to_remove.insert(fid);
            }
        }

        if to_remove.is_empty() {
            break;
        }

        avoided.extend(to_remove.iter());
        faces.retain(|f| !to_remove.contains(f));
    }

    if !avoided.is_empty() {
        log::debug!(
            "BuilderSolid: avoided {} faces with free edges",
            avoided.len()
        );
    }

    Ok(avoided)
}

// ── Phase 2 ──────────────────────────────────────────────────────────

/// Group faces into connected shells via edge connectivity.
///
/// Uses flood-fill with dihedral angle selection at non-manifold edges.
#[allow(clippy::too_many_lines)]
fn perform_loops(topo: &Topology, faces: &[FaceId]) -> Result<Vec<Vec<FaceId>>, AlgoError> {
    let edge_map = build_adjacency_edge_face_map(topo, faces)?;
    let edge_positions = build_adjacency_edge_positions(topo, faces)?;

    let mut visited: DetHashSet<FaceId> = DetHashSet::default();
    let mut shells: Vec<Vec<FaceId>> = Vec::new();

    // Pre-compute face → edge keys for neighbor lookup
    let face_edges: DetHashMap<FaceId, Vec<EdgeAdjacencyKey>> = faces
        .iter()
        .filter_map(|&fid| Some((fid, face_adjacency_keys(topo, fid).ok()?)))
        .collect();

    for &start_face in faces {
        if visited.contains(&start_face) {
            continue;
        }

        let mut shell = Vec::new();
        let mut queue = VecDeque::new();

        // Track edges already filled (2 faces) in this shell
        let mut shell_edge_count: DetHashMap<EdgeAdjacencyKey, u32> = DetHashMap::default();

        visited.insert(start_face);
        shell.push(start_face);
        queue.push_back(start_face);

        if let Some(keys) = face_edges.get(&start_face) {
            for key in keys {
                *shell_edge_count.entry(*key).or_default() += 1;
            }
        }

        while let Some(current) = queue.pop_front() {
            let Some(keys) = face_edges.get(&current) else {
                continue;
            };

            for key in keys {
                // Skip edges already manifold in this shell
                if shell_edge_count.get(key).copied().unwrap_or(0) >= 2 {
                    continue;
                }

                let Some(candidates) = edge_map.get(key) else {
                    continue;
                };

                let unvisited: Vec<FaceId> = candidates
                    .iter()
                    .filter(|&&f| f != current && !visited.contains(&f))
                    .copied()
                    .collect();

                if unvisited.is_empty() {
                    continue;
                }

                let selected = if unvisited.len() == 1 {
                    unvisited[0]
                } else if let Some((start, end)) = edge_positions.get(key) {
                    // Non-manifold: dihedral angle selection
                    get_face_off(topo, *start, *end, current, &unvisited).unwrap_or(unvisited[0])
                } else {
                    unvisited[0]
                };

                visited.insert(selected);
                shell.push(selected);
                queue.push_back(selected);

                if let Some(sel_keys) = face_edges.get(&selected) {
                    for k in sel_keys {
                        *shell_edge_count.entry(*k).or_default() += 1;
                    }
                }
            }
        }

        shells.push(shell);
    }

    if std::env::var("BK_SHELLS").is_ok() {
        for (si, sh) in shells.iter().enumerate() {
            for &fid in sh {
                let Ok(f) = topo.face(fid) else { continue };
                let p = topo.wire(f.outer_wire()).ok().and_then(|w| {
                    let e = topo.edge(w.edges().first()?.edge()).ok()?;
                    Some(topo.vertex(e.start()).ok()?.point())
                });
                if let Some(p) = p {
                    log::debug!(
                        "SHELLS s{si} {fid:?} {} at ({:.3},{:.3},{:.3})",
                        f.surface().type_tag(),
                        p.x(),
                        p.y(),
                        p.z()
                    );
                }
            }
        }
    }
    log::debug!(
        "BuilderSolid: {} shells (sizes: {:?})",
        shells.len(),
        shells.iter().map(Vec::len).collect::<Vec<_>>()
    );

    Ok(shells)
}

/// Dihedral angle selection at a non-manifold edge.
///
/// At an edge shared by 3+ faces, selects the face with the smallest
/// positive dihedral angle relative to the current face. This implements
/// clockwise face traversal around the edge.
pub fn get_face_off(
    topo: &Topology,
    edge_start: Point3,
    edge_end: Point3,
    current_face: FaceId,
    candidates: &[FaceId],
) -> Option<FaceId> {
    let edge_dir = edge_end - edge_start;
    let edge_len = edge_dir.length();
    if edge_len < 1e-12 {
        return candidates.first().copied();
    }
    let t = edge_dir * (1.0 / edge_len);

    let mid = Point3::new(
        (edge_start.x() + edge_end.x()) * 0.5,
        (edge_start.y() + edge_end.y()) * 0.5,
        (edge_start.z() + edge_end.z()) * 0.5,
    );

    // Compute bi-normal for current face: b = t × n (outward from face)
    let n_current = face_normal_at(topo, current_face, mid)?;
    let b_current = t.cross(n_current);
    let b_current_len = b_current.length();
    if b_current_len < 1e-12 {
        return candidates.first().copied();
    }
    let b_current = b_current * (1.0 / b_current_len);

    // Reference direction: the edge tangent itself. The dihedral angle is
    // measured around the edge, so the signed angle reference must be along t.
    // (n × b ≈ t for planar faces, but diverges for curved surfaces.)
    let d_ref = t;

    let mut best_face = None;
    let mut best_angle = f64::MAX;

    for &cand in candidates {
        let Some(n_cand) = face_normal_at(topo, cand, mid) else {
            continue;
        };
        let b_cand = t.cross(n_cand);
        let b_cand_len = b_cand.length();
        if b_cand_len < 1e-12 {
            continue;
        }
        let b_cand = b_cand * (1.0 / b_cand_len);

        // Signed angle from b_current to b_cand using d_ref as reference
        let mut angle = angle_with_ref(b_current, b_cand, d_ref);

        // Coplanar same-direction: small angle → natural neighbor (keep as-is)
        // Coplanar opposite-direction: angle ≈ π (keep as-is)
        // Only adjust truly zero angles (identical faces — shouldn't happen
        // since candidates exclude current_face)
        if angle.abs() < 1e-10 {
            angle = std::f64::consts::TAU; // deprioritize identical geometry
        }

        if angle < 0.0 {
            angle += std::f64::consts::TAU;
        }

        if angle < best_angle {
            best_angle = angle;
            best_face = Some(cand);
        }
    }

    best_face
}

/// Signed angle between two direction vectors using a reference axis.
///
/// Returns the angle from `d1` to `d2` measured around `d_ref`.
fn angle_with_ref(d1: Vec3, d2: Vec3, d_ref: Vec3) -> f64 {
    let cross = d1.cross(d2);
    let sin_val = cross.length();
    let cos_val = d1.dot(d2);

    let mut angle = sin_val.atan2(cos_val);

    if cross.dot(d_ref) < 0.0 {
        angle = -angle;
    }

    angle
}

/// Get face normal at a given 3D point (projects point to surface).
fn face_normal_at(topo: &Topology, face_id: FaceId, point: Point3) -> Option<Vec3> {
    let face = topo.face(face_id).ok()?;
    let surface = face.surface();

    if let FaceSurface::Plane { normal, .. } = surface {
        let n = if face.is_reversed() {
            -*normal
        } else {
            *normal
        };
        Some(n)
    } else {
        let (u, v) = surface.project_point(point)?;
        let mut n = surface.normal(u, v);
        if face.is_reversed() {
            n = -n;
        }
        Some(n)
    }
}

// ── Phase 3 ──────────────────────────────────────────────────────────

/// Samples per great-circle arc of a hemisphere's equator in
/// [`spherical_hemisphere_flux`]. Only the arc's plane and traversal sense
/// are read from them, so a few suffice.
const HEMISPHERE_ARC_SAMPLES: u32 = 8;

/// Equatorial boundaries enclose a hemisphere even though their latitude span
/// vanishes. Integrate its solid angle and subtract the sampled polar pockets.
fn spherical_hemisphere_flux(topo: &Topology, face: &Face, reference: Point3) -> Option<f64> {
    let FaceSurface::Sphere(sphere) = face.surface() else {
        return None;
    };
    let outer = topo.wire(face.outer_wire()).ok()?;
    let mut points = Vec::new();
    for oe in outer.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        match edge.curve() {
            // A faceted equator: its chord corners.
            EdgeCurve::Line => points.push(
                (topo.vertex(oe.oriented_start(edge)).ok()?.point() - sphere.center())
                    .normalize()
                    .ok()?,
            ),
            // An exact equator (`make_sphere` bounds its hemispheres by
            // great-circle arcs): sample each arc in its traversal sense, end
            // excluded (it is the next edge's start). An arc off the great
            // circle fails the plane test below.
            EdgeCurve::Circle(_) => {
                let sp = topo.vertex(edge.start()).ok()?.point();
                let ep = topo.vertex(edge.end()).ok()?.point();
                let (lo, hi) = edge.strict_domain().ok()?;
                for k in 0..HEMISPHERE_ARC_SAMPLES {
                    let f = f64::from(k) / f64::from(HEMISPHERE_ARC_SAMPLES);
                    let f = if oe.is_forward() { f } else { 1.0 - f };
                    let p = edge
                        .curve()
                        .evaluate_with_endpoints((hi - lo).mul_add(f, lo), sp, ep);
                    points.push((p - sphere.center()).normalize().ok()?);
                }
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        }
    }
    if points.len() < 3 {
        return None;
    }
    let mut area_axis = Vec3::new(0.0, 0.0, 0.0);
    for i in 0..points.len() {
        area_axis += points[i].cross(points[(i + 1) % points.len()]);
    }
    let axis = area_axis.normalize().ok()?;
    if points.iter().any(|p| p.dot(axis).abs() > 1e-9) {
        return None;
    }
    let mut omega = std::f64::consts::TAU;
    let mut vector_area = axis * std::f64::consts::PI;
    for &wid in face.inner_wires() {
        let wire = topo.wire(wid).ok()?;
        let mut ring = Vec::new();
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge()).ok()?;
            let sp = topo.vertex(edge.start()).ok()?.point();
            let ep = topo.vertex(edge.end()).ok()?.point();
            let (lo, hi) = edge.strict_domain().ok()?;
            for k in 0..128 {
                let f = f64::from(k) / 128.0;
                let f = if oe.is_forward() { f } else { 1.0 - f };
                let p = edge
                    .curve()
                    .evaluate_with_endpoints((hi - lo).mul_add(f, lo), sp, ep);
                let direction = (p - sphere.center()).normalize().ok()?;
                if direction.dot(axis) < -1e-9 {
                    return None;
                }
                ring.push(direction);
            }
        }
        let center = ring
            .iter()
            .copied()
            .fold(Vec3::new(0.0, 0.0, 0.0), |sum, p| sum + p)
            .normalize()
            .ok()?;
        let mut hole_omega = 0.0;
        let mut hole_area = Vec3::new(0.0, 0.0, 0.0);
        for i in 0..ring.len() {
            let a = ring[i];
            let b = ring[(i + 1) % ring.len()];
            let cross = a.cross(b);
            hole_omega += 2.0
                * center
                    .dot(cross)
                    .atan2(1.0 + center.dot(a) + a.dot(b) + b.dot(center));
            let length = cross.length();
            if length > 1e-15 {
                hole_area += cross * (0.5 * length.atan2(a.dot(b)) / length);
            }
        }
        omega -= hole_omega.abs();
        vector_area -= hole_area * hole_omega.signum();
    }
    let center = sphere.center();
    let radius = sphere.radius();
    let flux = radius.powi(3) * omega + radius.powi(2) * about(center, reference).dot(vector_area);
    Some(if face.is_reversed() { -flux } else { flux })
}

/// The `(u, v)` trim of a cylinder or cone face bounded by one wire that does
/// not wind around the axis: its boundary samples in traversal order, `u`
/// unwrapped across the seam. `None` for any other face, a full-turn band, or
/// a boundary point that does not project.
fn revolved_strip_uv_polygon(topo: &Topology, face: &Face) -> Option<Vec<Point2>> {
    let surface = face.surface();
    if !matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_))
        || !face.inner_wires().is_empty()
    {
        return None;
    }
    let wire = topo.wire(face.outer_wire()).ok()?;
    let mut polygon: Vec<Point2> = Vec::new();
    let mut shift = 0.0_f64;
    let mut previous: Option<f64> = None;
    let mut unwrap = |u: f64| {
        if let Some(last) = previous {
            let step = u + shift - last;
            if step > PI {
                shift -= TAU;
            } else if step < -PI {
                shift += TAU;
            }
        }
        previous = Some(u + shift);
        u + shift
    };
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        let sp = topo.vertex(edge.start()).ok()?.point();
        let ep = topo.vertex(edge.end()).ok()?.point();
        let (lo, hi) = edge.strict_domain().ok()?;
        // The next edge's first sample is this edge's last; skip it.
        for k in 0..8 {
            let f = f64::from(k) / 8.0;
            let f = if oe.is_forward() { f } else { 1.0 - f };
            let point = edge
                .curve()
                .evaluate_with_endpoints((hi - lo).mul_add(f, lo), sp, ep);
            let (u, v) = surface.project_point(point)?;
            polygon.push(Point2::new(unwrap(u), v));
        }
    }
    // The first sample was taken before any shift; closing back onto it
    // must not complete a turn.
    let first = polygon.first()?.x();
    let closing = unwrap(first);
    if polygon.len() < 3 || (closing - first).abs() > PI {
        return None;
    }
    Some(polygon)
}

/// Robust outward-orientation test for a closed shell. Read a pair of
/// spherical caps by its common rim. Other shells use the flux below.
///
/// `signed_volume_of_shell` signs each face by its surface normal but integrates
/// the magnitude over CORNER vertices only — a fan that
/// under-samples (and can sign-flip) a doubly-curved band whose corners barely
/// bound the wrapped surface (the torus−box notch band reads negative despite
/// being outward). This computes the divergence-theorem flux `∮ (P − r) · n dA` per
/// face with a curvature-aware quadrature — a planar face from its wire areas,
/// a curved face from a `(u, v)` GRID over its boundary's parameter box
/// with the local area element `|∂P/∂u × ∂P/∂v|` — so a wrapped band integrates
/// correctly. A closed outward shell yields a positive total (≈ 3·Volume); a
/// genuinely inward-oriented lone shell (a Cut leaving only a cavity component)
/// yields negative and is still rejected. Returns `None` when no face yields a
/// usable contribution so the caller falls back to the volume sign.
fn shell_is_outward_oriented(topo: &Topology, faces: &[FaceId]) -> Option<bool> {
    if let Some(outward) = sphere_pair_orientation(topo, faces) {
        return Some(outward);
    }
    let origin = Point3::new(0.0, 0.0, 0.0);
    // A sampled pocket rim and its adjoining wall may not match exactly.
    // Read them about the shell so that the residual cannot grow with placement.
    let reference = if has_holed_plane(topo, faces) {
        shell_boundary_samples(topo, faces)
            .first()
            .copied()
            .unwrap_or(origin)
    } else if faces.iter().any(|&fid| {
        crate::classifier::rectangular_torus_domain(
            topo,
            fid,
            remus_math::tolerance::Tolerance::default(),
        )
        .is_some()
    }) {
        // The torus centre can be many shell widths away from a small
        // patch. Even slight quadrature error in the vector area would
        // then dominate the volume. Stay inside the shell's sample box.
        let [x, y, z] = SampleBox::of(&shell_boundary_samples(topo, faces))?.mean;
        Point3::new(x, y, z)
    } else {
        origin
    };
    let mut flux = 0.0_f64;
    let mut any = false;
    let trace = std::env::var("BK_FLUX").is_ok();
    for &fid in faces {
        // Only meaningful under BK_FLUX; skip the bookkeeping otherwise.
        let flux_before = if trace { flux } else { 0.0 };
        let Ok(face) = topo.face(fid) else { continue };
        let surface = face.surface();
        if let Some(contribution) = spherical_hemisphere_flux(topo, face, reference) {
            flux += contribution;
            any = true;
        } else if let FaceSurface::Plane { .. } = surface {
            let Some(contribution) = sampled_planar_face_flux(topo, face, reference) else {
                continue;
            };
            flux += contribution;
            any = true;
        } else {
            // Curved: integrate over the boundary's (u, v) parameter box.
            let mut uvs: Vec<(f64, f64)> = Vec::new();
            // A periodic band can use its outer and inner wires for opposite
            // rims. Either rim alone misses most of the retained carrier.
            let boundary_edges = std::iter::once(face.outer_wire())
                .chain(face.inner_wires().iter().copied())
                .filter_map(|wire| topo.wire(wire).ok())
                .flat_map(remus_topology::wire::Wire::edges);
            for oe in boundary_edges {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    continue;
                };
                let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                    continue;
                };
                let (sp, ep) = (sv.point(), ev.point());
                let Ok((lo, hi)) = edge.strict_domain() else {
                    continue;
                };
                for k in 0..=8 {
                    let f = f64::from(k) / 8.0;
                    let p = edge
                        .curve()
                        .evaluate_with_endpoints((hi - lo).mul_add(f, lo), sp, ep);
                    if let Some((u, v)) = surface.project_point(p) {
                        uvs.push((u, v));
                    }
                }
            }
            if uvs.len() < 3 {
                continue;
            }
            // A strip on a revolved carrier (a helical gear land) covers only
            // part of its parameter box; integrate the cells inside its trim.
            let trim = revolved_strip_uv_polygon(topo, face);
            if let Some(polygon) = &trim {
                uvs = polygon.iter().map(|p| (p.x(), p.y())).collect();
            }
            // A torus band can cross either angular seam. The extrema of
            // independently projected samples then include the omitted
            // part of the turn. Follow the same lifted rectangle as the
            // ray classifier, retaining the sampled path for other trims.
            let (u_lo, u_hi, v_lo, v_hi) = if let Some(((u, du), (v, dv))) =
                crate::classifier::rectangular_torus_domain(
                    topo,
                    fid,
                    remus_math::tolerance::Tolerance::default(),
                ) {
                (u, u + du, v, v + dv)
            } else {
                uvs.iter().fold(
                    (f64::MAX, f64::MIN, f64::MAX, f64::MIN),
                    |(ul, uh, vl, vh), &(u, v)| (ul.min(u), uh.max(u), vl.min(v), vh.max(v)),
                )
            };
            let reversed = face.is_reversed();
            let (n_u, n_v) = (24usize, 24usize);
            let du = (u_hi - u_lo) / n_u as f64;
            let dv = (v_hi - v_lo) / n_v as f64;
            if du.abs() < 1e-12 || dv.abs() < 1e-12 {
                continue;
            }
            let eps_u = du * 1e-3;
            let eps_v = dv * 1e-3;
            for iu in 0..n_u {
                for iv in 0..n_v {
                    let u = u_lo + (iu as f64 + 0.5) * du;
                    let v = v_lo + (iv as f64 + 0.5) * dv;
                    if trim.as_ref().is_some_and(|polygon| {
                        !super::classify_2d::point_in_polygon_2d(Point2::new(u, v), polygon)
                    }) {
                        continue;
                    }
                    let (Some(p), Some(pu1), Some(pu0), Some(pv1), Some(pv0)) = (
                        surface.evaluate(u, v),
                        surface.evaluate(u + eps_u, v),
                        surface.evaluate(u - eps_u, v),
                        surface.evaluate(u, v + eps_v),
                        surface.evaluate(u, v - eps_v),
                    ) else {
                        continue;
                    };
                    let dp_du = (pu1 - pu0) * (1.0 / (2.0 * eps_u));
                    let dp_dv = (pv1 - pv0) * (1.0 / (2.0 * eps_v));
                    let cross = dp_du.cross(dp_dv);
                    let da = cross.length() * du.abs() * dv.abs();
                    if da < 1e-20 {
                        continue;
                    }
                    let mut n = surface.normal(u, v);
                    if reversed {
                        n = -n;
                    }
                    flux += da * about(p, reference).dot(n);
                    any = true;
                }
            }
        }
        if trace {
            log::debug!(
                "growth shell FLUX face {fid:?} {} reversed={} d={:.4}",
                surface.type_tag(),
                face.is_reversed(),
                flux - flux_before
            );
        }
    }
    if !any || flux.abs() < 1e-9 {
        return None;
    }
    if trace {
        log::debug!(
            "growth shell FLUX total={flux:.4} -> outward={}",
            flux > 0.0
        );
    }
    Some(flux > 0.0)
}

fn has_holed_plane(topo: &Topology, faces: &[FaceId]) -> bool {
    faces.iter().any(|&fid| {
        topo.face(fid).is_ok_and(|face| {
            matches!(face.surface(), FaceSurface::Plane { .. }) && !face.inner_wires().is_empty()
        })
    })
}

/// The sampled reading used when a curved shell needs the fallback flux.
/// Take out the pocket mouth by area even if its wire has the same winding.
fn sampled_planar_face_flux(topo: &Topology, face: &Face, reference: Point3) -> Option<f64> {
    let wire_area = |id| {
        let mut points = Vec::new();
        for oe in topo.wire(id).ok()?.edges() {
            let edge = topo.edge(oe.edge()).ok()?;
            let sp = topo.vertex(edge.start()).ok()?.point();
            let ep = topo.vertex(edge.end()).ok()?.point();
            let (lo, hi) = edge.strict_domain().ok()?;
            for k in 0..4 {
                let f = f64::from(k) / 4.0;
                let f = if oe.is_forward() { f } else { 1.0 - f };
                points.push(
                    edge.curve()
                        .evaluate_with_endpoints((hi - lo).mul_add(f, lo), sp, ep),
                );
            }
        }
        let &anchor = points.first()?;
        let area = points[1..]
            .windows(2)
            .map(|pair| (pair[0] - anchor).cross(pair[1] - anchor) * 0.5)
            .fold(Vec3::new(0.0, 0.0, 0.0), |sum, triangle| sum + triangle);
        Some((area.length(), anchor))
    };
    let normal = face.effective_plane_normal()?;
    let (mut area, anchor) = wire_area(face.outer_wire())?;
    for &inner in face.inner_wires() {
        area -= wire_area(inner)?.0;
    }
    (area > 0.0).then(|| area * about(anchor, reference).dot(normal))
}

/// `p - reference` as a vector, component by component, so the model origin
/// as the reference reproduces `p` bit for bit.
fn about(p: Point3, reference: Point3) -> Vec3 {
    Vec3::new(
        p.x() - reference.x(),
        p.y() - reference.y(),
        p.z() - reference.z(),
    )
}

/// Whether every edge the shell uses exactly twice is used once in each
/// direction, with face reversal applied.
///
/// The same rule as the check crate's shell-orientation validation, kept here
/// because `algo` cannot depend on `check`. Purely topological: it compares
/// edge identities and use directions, with no tolerance.
///
/// This runs before `normalize_face_wires`, so each wire is counted as that
/// normalization will leave it: inner wires that repeat an oriented edge are
/// skipped and dangling edges are pruned. That debris is dropped at assembly
/// and must not make an otherwise consistent shell read inconsistent.
pub(super) fn shell_orientation_is_consistent(topo: &Topology, faces: &[FaceId]) -> bool {
    let mut uses: DetHashMap<EdgeId, (u32, u32)> = DetHashMap::default();
    for &fid in faces {
        let Ok(face) = topo.face(fid) else {
            return false;
        };
        let reversed = face.is_reversed();
        let outer = face.outer_wire();
        for wire_id in std::iter::once(outer).chain(face.inner_wires().iter().copied()) {
            let Ok(wire) = topo.wire(wire_id) else {
                return false;
            };
            let mut oes = wire.edges().to_vec();
            if wire_id == outer {
                // Mirrors `normalize_face_wires`: the outer wire is never emptied.
                prune_dangling_edges(topo, &mut oes);
                if oes.is_empty() {
                    oes = wire.edges().to_vec();
                }
            } else {
                if has_repeated_oriented_edge(&oes) {
                    continue;
                }
                prune_dangling_edges(topo, &mut oes);
            }
            for oe in &oes {
                let entry = uses.entry(oe.edge()).or_insert((0, 0));
                if oe.is_forward() == reversed {
                    entry.1 += 1;
                } else {
                    entry.0 += 1;
                }
            }
        }
    }
    uses.values()
        .all(|&(forward, backward)| forward + backward != 2 || (forward == 1 && backward == 1))
}

/// Classify shells as Growth (outer) or Hole (inner).
///
/// Uses signed volume: positive → outward normals (growth),
/// negative → inward normals (hole).
fn perform_areas(topo: &Topology, shells: &[Vec<FaceId>]) -> (Vec<Vec<FaceId>>, Vec<Vec<FaceId>>) {
    let mut growth = Vec::new();
    let mut holes = Vec::new();

    for shell in shells {
        if shell.is_empty() {
            continue;
        }

        let fan = corner_fan(topo, shell);
        let signed_vol = fan.volume;

        // `signed_volume_of_shell` integrates over the CORNER vertices
        // only, so it can sign-flip a doubly-curved band whose corners barely
        // bound the wrapped surface (the torus−box notch band reads negative
        // despite being outward). For a LONE shell — the result's outer boundary,
        // with no enclosing shell to be a cavity of — disambiguate with the
        // curvature-robust `shell_is_outward_oriented` (surface-normal divergence
        // flux): keep it as growth only when genuinely outward, so a Cut that
        // leaves only an INWARD cavity component is still rejected. Multi-shell
        // results keep the volume-sign split (a Cut can leave the tool's interior
        // as a separate negative-volume cavity shell).
        //
        // Among several shells, a corner fan that is not a closed surface
        // cannot split them. A lone shell with a curved pocket rim can also
        // leave a gap in the fan. A face with fewer than three distinct corners (a
        // full-turn wall between two rims, a disc inside one circle, a whole
        // torus or sphere) is missing from the fan. With every face missing
        // the fan reads zero whatever the orientation, and `>= 0.0` filed a
        // sealed cylindrical cavity (a wall and two caps) as an outer lump:
        // the cut refused as a disconnected shell, or folded the cavity's
        // faces into the outer shell. With some faces missing the fan is an
        // open surface, and its volume about the model origin changes with
        // the body's position (a box cavity with a cylinder through its wall
        // read as a hole near the origin and as a lump five metres away).
        // Such a shell is read from its surface flux instead, where that
        // reading covers every face of it and does not depend on where it is
        // taken from (`shell_orientation_about_centre`). Only a closed shell
        // has an orientation to read: a lone face left over by a thin-lens
        // selection reads inward, and filing it as a hole drops it and
        // returns the blank uncut. A shell that is not closed, one that is
        // inconsistently oriented, or one the covered reading does not
        // decide keeps the rules below.
        // A lone shell is read the same way when its fan is negative. Half a
        // cone's three corners lie in one plane, so its fan reads rounding of
        // either sign.
        let centred = if (shells.len() > 1 || fan.has_holed_plane || signed_vol < 0.0)
            && fan.is_unreliable(topo, shell)
            && shell_is_closed(topo, shell)
            && shell_orientation_is_consistent(topo, shell)
        {
            shell_orientation_about_centre(topo, shell)
        } else {
            None
        };
        let is_growth = if let Some(outward) = whole_torus_orientation(topo, shell) {
            outward
        } else if let Some(outward) = centred {
            outward
        } else if signed_vol >= 0.0 {
            // Positive corner-fan volume already reads outward — keep the
            // historical behaviour for every solid that integrates cleanly
            // (planar, and curved shells whose constant-v boundaries the fan
            // captures, e.g. the sphere − through-cylinder band). The robust
            // test is consulted ONLY below, never overriding a positive volume.
            true
        } else if shells.len() == 1 {
            // A LONE shell read NEGATIVE: either it is genuinely inward (a Cut
            // leaving only a cavity component — must be rejected) or its
            // corner-fan volume sign-flipped on a doubly-curved band whose
            // corners barely bound the wrapped surface (the torus−box notch
            // band). Disambiguate with the curvature-robust surface-normal flux;
            // fall back to the (negative) volume sign if it is inconclusive.
            shell_is_outward_oriented(topo, shell).unwrap_or(false)
        } else {
            // Multi-shell: a negative shell is normally the tool's interior
            // cavity (hole). A disconnected growth lump whose corner-fan
            // volume degenerates to zero (e.g. the B64 wall caps) can sign-flip
            // to a tiny negative under translation rounding; outward flux
            // keeps such lumps as growth, inward (or inconclusive) stays hole.
            // The flux only means something on a consistently oriented shell:
            // a negative shell whose shared edges disagree on direction is a
            // mis-assembled fragment, not a growth lump, and stays a hole.
            shell_orientation_is_consistent(topo, shell)
                && shell_is_outward_oriented(topo, shell).unwrap_or(false)
        };
        if std::env::var("BK_AREAS").is_ok() {
            let mut mix: DetHashMap<&str, usize> = DetHashMap::default();
            for &fid in shell {
                if let Ok(f) = topo.face(fid) {
                    *mix.entry(f.surface().type_tag()).or_default() += 1;
                }
            }
            let mut mix: Vec<_> = mix.into_iter().collect();
            mix.compact_sort_unstable();
            log::debug!(
                "growth shell AREAS shell faces={} mix={mix:?} signed_vol={signed_vol:.6} lone={} outward={:?} -> {}",
                shell.len(),
                shells.len() == 1,
                shell_is_outward_oriented(topo, shell),
                if is_growth { "growth" } else { "hole" }
            );
        }
        if is_growth {
            growth.push(shell.clone());
        } else {
            holes.push(shell.clone());
        }
    }

    log::debug!(
        "BuilderSolid: {} growth shells, {} hole shells",
        growth.len(),
        holes.len()
    );

    (growth, holes)
}

/// Read a shell made of two spherical caps from the circle where they meet.
/// Its corners can all lie in the circle's plane. Even the UV boxes can
/// give a negative flux for an outward shell: a narrow cap crossing the
/// longitude seam can have a box almost a full turn wide.
///
/// With radial normals on both spheres, the shell bounds their lens or
/// their union. With one normal reversed, look at the unreversed sphere.
/// Its cap toward the other centre is the part *inside* the other sphere.
/// That cap's boundary turns positively about the axis toward that centre
/// (the cap stays on the left). A difference keeps the opposite cap, so
/// its turn is negative. Inverting the shell swaps which sphere we read.
fn sphere_pair_orientation(topo: &Topology, faces: &[FaceId]) -> Option<bool> {
    const ROUNDING: f64 = 256.0 * f64::EPSILON;
    let mut carriers = Vec::new();
    let mut uses: DetHashMap<EdgeId, Vec<(usize, bool)>> = DetHashMap::default();
    for &fid in faces {
        let face = topo.face(fid).ok()?;
        let FaceSurface::Sphere(s) = face.surface() else {
            return None;
        };
        if !face.inner_wires().is_empty() {
            return None;
        }
        let key = (s.center(), s.radius(), face.is_reversed());
        let index = carriers.iter().position(|&k| k == key).unwrap_or_else(|| {
            carriers.push(key);
            carriers.len() - 1
        });
        if index > 1 {
            return None;
        }
        let wire = topo.wire(face.outer_wire()).ok()?;
        remus_topology::validation::validate_wire_closed(wire, topo).ok()?;
        for oe in wire.edges() {
            uses.entry(oe.edge())
                .or_default()
                .push((index, oe.is_forward() != face.is_reversed()));
        }
    }
    let &[(a, ra, rev_a), (b, rb, rev_b)] = carriers.as_slice() else {
        return None;
    };
    let d = (b - a).length();
    if !(d > (ra - rb).abs() && d < ra + rb) {
        return None;
    }
    let axis = (b - a).normalize().ok()?;
    let mut turn = 0.0;
    let mut rim = None;
    for (id, pair) in uses {
        let &[(i, forward), (j, back)] = pair.as_slice() else {
            return None;
        };
        if forward == back {
            return None;
        }
        let edge = topo.edge(id).ok()?;
        let EdgeCurve::Circle(circle) = edge.curve() else {
            return None;
        };
        let (lo, hi) = edge.strict_domain().ok()?;
        let n = circle.u_axis().cross(circle.v_axis());
        // Only use circular trims on their incident spheres, including
        // the internal seams. Bound the whole circle by the offset of its
        // centre from the sphere axis and the error in its slant radius.
        if (circle.u_axis().length_squared() - 1.0).abs() > ROUNDING
            || (circle.v_axis().length_squared() - 1.0).abs() > ROUNDING
            || circle.u_axis().dot(circle.v_axis()).abs() > ROUNDING
            || (n - circle.normal()).length() > ROUNDING
            || !circle.normal().length().is_finite()
        {
            return None;
        }
        for k in [i, j] {
            let (center, radius, _) = carriers[k];
            let offset = circle.center() - center;
            let error =
                offset.cross(n).length() + (offset.dot(n).hypot(circle.radius()) - radius).abs();
            if !error.is_finite() || error > ROUNDING * radius {
                return None;
            }
        }
        for (t, vertex) in [(lo, edge.start()), (hi, edge.end())] {
            let gap = (circle.evaluate(t) - topo.vertex(vertex).ok()?.point()).length();
            if !gap.is_finite() || gap > ROUNDING * ra.max(rb) {
                return None;
            }
        }
        if i == j {
            continue; // internal seam of a cap
        }
        // On B both the effective traversal and the axis reverse, so
        // the sign is independent of which use we encountered first.
        if n.cross(axis).length() > ROUNDING {
            return None;
        }
        let traversal = if forward { hi - lo } else { lo - hi };
        let positive = (traversal * n.dot(axis) > 0.0) == (i == 0);
        let section = (circle.center(), circle.radius(), positive);
        if rim.replace(section).is_some_and(|old| old != section) {
            return None;
        }
        turn += traversal.abs();
    }
    // The split points are rounded in model coordinates. On a small
    // section their angular error grows inversely with the rim radius.
    // Check one turn in length units and decline unresolved rims.
    let (center, rim_radius, positive) = rim?;
    let band = ROUNDING * ra.max(rb);
    if rim_radius <= 2.0 * band || (turn - TAU).abs() * rim_radius > band * TAU {
        return None;
    }
    // A tiny error in the slant radius can hide a large radial error
    // near tangency. Check the radical plane and the section radius
    // independently. The factored triangle altitude avoids subtracting
    // two nearly equal squares. Decline unresolved tangency gaps.
    let sum = ra + rb;
    let diff = (ra - rb).abs();
    if sum - d <= band || d - diff <= band {
        return None;
    }
    let axial = 0.5 * (d + (ra - rb) / d * sum);
    let expected =
        0.5 * (sum - d).sqrt() * (sum + d).sqrt() * ((d - diff) / d * (1.0 + diff / d)).sqrt();
    let radial_budget = (32.0 * f64::EPSILON * ra.max(rb) * (ra.max(rb) / expected))
        .min(remus_math::tolerance::Tolerance::new().linear);
    if !((center - a - axis * axial).length() <= band
        && expected > 0.0
        && (expected - rim_radius).abs() <= radial_budget)
    {
        return None;
    }
    Some(if rev_a == rev_b { !rev_a } else { !positive })
}

/// The orientation of a shell that is one whole torus: `Some(true)` when it
/// bounds the tube (an outer lump), `Some(false)` when it bounds everything
/// but the tube (a cavity), `None` for any other shell.
///
/// The face is the whole carrier, whose normal points out of the tube, so
/// its flux is `±3V` with `V = 2π²Rr²` the tube's volume, the sign being the
/// face's sense. It has no corners, so the corner fan reads exactly zero
/// whichever way it faces, and `>= 0.0` would file a torus cavity as a lump.
fn whole_torus_orientation(topo: &Topology, shell: &[FaceId]) -> Option<bool> {
    let [face_id] = shell else {
        return None;
    };
    if !super::fill_images_faces::closed_torus_face(topo, *face_id).ok()? {
        return None;
    }
    Some(!topo.face(*face_id).ok()?.is_reversed())
}

/// Largest volume, as a fraction of the cube of a shell's span, that is
/// rounding of an exact zero rather than a reading. A sum of exactly
/// cancelling terms leaves a relative error of a few ulps of the largest
/// term, far below this; a genuine sliver lump one linear tolerance thick is
/// orders of magnitude above it.
const BLIND_FAN_VOLUME: f64 = 1e-12;

/// Largest sum of a corner fan's polygon vector areas, as a fraction of their
/// total area, that is rounding of a closed surface's exact zero. A fan with
/// one face missing is out by that face's share of the area.
const OPEN_FAN_AREA: f64 = 1e-6;

/// What the corner fan of [`signed_volume_of_shell`] read from a shell.
struct CornerFan {
    /// The signed volume, taken about a point on closed fans and pocketed shells.
    volume: f64,
    /// The sum of the fan polygons' oriented vector areas. Zero for a closed
    /// surface; otherwise `volume` changes by a third of its dot product with
    /// any shift of the body.
    vector_area: Vec3,
    /// The sum of the fan polygons' areas.
    area: f64,
    /// A planar inner wire can leave a gap if it contains curved edges.
    has_holed_plane: bool,
}

impl CornerFan {
    fn is_open(&self) -> bool {
        self.vector_area.length() > OPEN_FAN_AREA * self.area
    }

    /// Whether the fan's volume says nothing reliable about the shell's
    /// orientation: it read no volume (zero, or rounding of zero at the
    /// shell's size, see [`BLIND_FAN_VOLUME`]), or its polygons do not close
    /// (see [`OPEN_FAN_AREA`]), so the volume depends on the reference.
    fn is_unreliable(&self, topo: &Topology, faces: &[FaceId]) -> bool {
        if self.volume == 0.0 || self.is_open() {
            return true;
        }
        let span = SampleBox::of(&shell_boundary_samples(topo, faces)).map_or(0.0, |b| b.span());
        self.volume.abs() <= BLIND_FAN_VOLUME * span.powi(3)
    }
}

/// Boundary samples of a shell: every edge of every wire at its start and at
/// three interior parameters.
fn shell_boundary_samples(topo: &Topology, faces: &[FaceId]) -> Vec<Point3> {
    let mut points = Vec::new();
    for &fid in faces {
        let Ok(face) = topo.face(fid) else { continue };
        let edges = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .filter_map(|wire| topo.wire(wire).ok())
            .flat_map(remus_topology::wire::Wire::edges);
        for oe in edges {
            let Ok(edge) = topo.edge(oe.edge()) else {
                continue;
            };
            let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                continue;
            };
            let (sp, ep) = (sv.point(), ev.point());
            let Ok((lo, hi)) = edge.strict_domain() else {
                points.push(sp);
                continue;
            };
            for k in 0..4 {
                let f = f64::from(k) / 4.0;
                points.push(
                    edge.curve()
                        .evaluate_with_endpoints((hi - lo).mul_add(f, lo), sp, ep),
                );
            }
        }
    }
    points
}

/// The box of a set of sample points, with their mean.
struct SampleBox {
    lo: [f64; 3],
    hi: [f64; 3],
    mean: [f64; 3],
}

impl SampleBox {
    /// The box of `points`; `None` for no points or any that is not finite.
    fn of(points: &[Point3]) -> Option<Self> {
        let first = points.first()?;
        let mut lo = [first.x(), first.y(), first.z()];
        let mut hi = lo;
        let mut sum = [0.0; 3];
        for p in points {
            for (axis, c) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
                lo[axis] = lo[axis].min(c);
                hi[axis] = hi[axis].max(c);
                sum[axis] += c;
            }
        }
        let n = points.len() as f64;
        let mean = sum.map(|c| c / n);
        mean.iter()
            .all(|c| c.is_finite())
            .then_some(Self { lo, hi, mean })
    }

    /// The box's diagonal.
    fn span(&self) -> f64 {
        (0..3)
            .map(|axis| (self.hi[axis] - self.lo[axis]).powi(2))
            .sum::<f64>()
            .sqrt()
    }
}

/// The orientation of a shell from its surface flux `∮ (P − c) · n dA`,
/// which is three times the enclosed volume whatever `c` is: `Some(true)`
/// outward, `Some(false)` inward, `None` undecided.
///
/// The reading counts only if two things hold. It must cover every face
/// ([`covered_shell_flux`]): a quadrature that reads a face as more or less
/// than it is integrates some other surface. And it must be the same about
/// every point of the shell's box. The flux of a quadrature is affine in its
/// reference,
/// moving by minus the reference's shift times the quadrature's total vector
/// area, which is zero only where the quadrature closes. So one step along
/// each axis from the mean of the boundary samples gives the least the flux
/// can be anywhere in the box, and a reading whose sign would change inside
/// the box, or that is rounding at the shell's size ([`BLIND_FAN_VOLUME`]),
/// decides nothing.
fn shell_orientation_about_centre(topo: &Topology, faces: &[FaceId]) -> Option<bool> {
    let samples = SampleBox::of(&shell_boundary_samples(topo, faces))?;
    let about_point = |c: [f64; 3]| covered_shell_flux(topo, faces, Point3::new(c[0], c[1], c[2]));
    let flux = about_point(samples.mean)?;
    let mut least = flux.abs();
    for axis in 0..3 {
        let reach =
            (samples.hi[axis] - samples.mean[axis]).max(samples.mean[axis] - samples.lo[axis]);
        if reach > 0.0 {
            let mut moved = samples.mean;
            moved[axis] += reach;
            least -= (about_point(moved)? - flux).abs();
        }
    }
    (least > BLIND_FAN_VOLUME * samples.span().powi(3)).then_some(flux > 0.0)
}

/// The surface flux `∮ (P − reference) · n dA` of a shell, read only where
/// every face is one the reading covers exactly, else `None`:
///
/// * a planar face, as the area inside its outer wire less that inside its
///   inner wires ([`wire_vector_area`]);
/// * a sphere face that is a whole hemisphere, bounded by a great circle
///   and nothing else ([`spherical_hemisphere_flux`]);
/// * a cylinder or cone face, from its boundary ([`revolved_face_flux`]).
///
/// Every edge is read in closed form: lines and arcs of circles and
/// ellipses in a planar face, rulings and parallels on a cylinder or cone. A
/// face with any other edge is not covered. Nothing is sampled for its
/// value: a sampled edge is only as good as its parametrisation, and no
/// number of samples reads a curve whose knot spans crowd a quarter turn
/// into a sliver of its parameter.
///
/// [`shell_is_outward_oriented`] samples planar wires and uses the parameter
/// box of boundary samples on curved faces. The samples can miss a patch or
/// fill a trim the shell does not have, changing the sign of the total.
fn covered_shell_flux(topo: &Topology, faces: &[FaceId], reference: Point3) -> Option<f64> {
    let mut flux = 0.0;
    for &fid in faces {
        let face = topo.face(fid).ok()?;
        flux += match face.surface() {
            FaceSurface::Plane { .. } => planar_face_flux(topo, fid, face, reference)?,
            FaceSurface::Sphere(_) if face.inner_wires().is_empty() => {
                spherical_hemisphere_flux(topo, face, reference)?
            }
            FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => {
                revolved_face_flux(topo, face, reference)?
            }
            FaceSurface::Sphere(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => return None,
        };
    }
    Some(flux)
}

/// Steps a parallel of a cylinder or cone is walked in by
/// [`revolved_wire_path`], to follow its angle round the axis. The steps
/// decide which turn the angle is on and nothing else.
const PARALLEL_STEPS: u32 = 32;

/// The vector area `½ ∮ P × dP` of a wire, and the point of the wire it was
/// taken about.
///
/// A line edge is its chord. An arc of a circle or an ellipse is its chord
/// and the segment between the chord and the arc, `½ a b (Δt − sin Δt)` along
/// the curve's normal, which is exact however many edges the curve is in. A
/// rim read as a polygon instead loses a share of its area that depends on
/// its edge count, and two rims of one annulus lose different shares. `None`
/// for a wire with any other edge.
fn wire_vector_area(topo: &Topology, wire: WireId) -> Option<(Vec3, Point3)> {
    let wire = topo.wire(wire).ok()?;
    let first = wire.edges().first()?;
    let anchor = topo
        .vertex(first.oriented_start(topo.edge(first.edge()).ok()?))
        .ok()?
        .point();
    let chord = |from: Point3, to: Point3| (from - anchor).cross(to - anchor) * 0.5;

    let mut area = Vec3::new(0.0, 0.0, 0.0);
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        let sp = topo.vertex(edge.start()).ok()?.point();
        let ep = topo.vertex(edge.end()).ok()?.point();
        let (lo, hi) = edge.strict_domain().ok()?;
        let (from, to) = if oe.is_forward() { (sp, ep) } else { (ep, sp) };
        // The segment between an arc and its chord, for a curve
        // `c + a cos t · u + b sin t · v`.
        let segment = |semi_axes: f64, normal: Vec3| {
            let turn = if oe.is_forward() { hi - lo } else { lo - hi };
            normal * (0.5 * semi_axes * (turn - turn.sin()))
        };
        area += match edge.curve() {
            EdgeCurve::Line => chord(from, to),
            EdgeCurve::Circle(c) => {
                chord(from, to) + segment(c.radius() * c.radius(), c.u_axis().cross(c.v_axis()))
            }
            EdgeCurve::Ellipse(e) => {
                chord(from, to)
                    + segment(
                        e.semi_major() * e.semi_minor(),
                        e.u_axis().cross(e.v_axis()),
                    )
            }
            EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                return None;
            }
        };
    }
    Some((area, anchor))
}

/// A planar face's share of [`covered_shell_flux`]: its area, holes taken
/// out, times the signed distance of its plane from `reference`. `None` for a
/// face whose holes leave it no area.
fn planar_face_flux(topo: &Topology, fid: FaceId, face: &Face, reference: Point3) -> Option<f64> {
    let (outer, anchor) = wire_vector_area(topo, face.outer_wire())?;
    let normal = face_normal_at(topo, fid, anchor)?.normalize().ok()?;
    let mut area = outer.dot(normal).abs();
    for &inner in face.inner_wires() {
        area -= wire_vector_area(topo, inner)?.0.dot(normal).abs();
    }
    (area > 0.0).then(|| area * about(anchor, reference).dot(normal))
}

/// A cylinder or cone face's share of [`covered_shell_flux`], read from its
/// boundary whatever its trim.
///
/// Over the surface's own parameters the flux density `(P − reference) · n`
/// times the area element has a closed antiderivative `G` in the angle `u`:
/// on a cylinder it does not depend on `v` at all, and on a cone it is linear
/// in `v`. By Green's theorem the integral over the face is then `∮ G dv`
/// along its wires, so the face is read from its boundary alone, whatever
/// shape that boundary has: a wall with a window, a strip between two
/// rulings. Each wire is given the sense of its own area in the parameter
/// plane rather than trusted to wind one way, and inner wires are taken out.
/// A wire through a cone's apex bounds one lobe for each time it leaves the
/// apex; its lobes must all be walked the same way round.
/// A parallel adds nothing (`dv` is zero along it) and a ruling is
/// integrated exactly, so a face bounded by those is read to rounding. A
/// face with any other edge (one cut on a slant, say) is not read.
///
/// `None` for a wire that does not close in the parameter plane (the rim of
/// a band with no seam goes once round the axis), for a wire whose lobes at
/// the apex are walked opposite ways, for a cone face that reaches the other
/// nappe, and for a face of no area. A lobe that bounds nothing (a spur out
/// along a ruling and back) adds nothing: summed in floating point its area
/// is nothing or rounding of either sign, so the wire is read as if the spur
/// were not there, to the rounding of a wire that reaches as far as the
/// spur does, or not read.
fn revolved_face_flux(topo: &Topology, face: &Face, reference: Point3) -> Option<f64> {
    let surface = face.surface();
    let (x_axis, y_axis, axis, offset, radius, slope) = match surface {
        FaceSurface::Cylinder(c) => (
            c.x_axis(),
            c.y_axis(),
            c.axis(),
            about(c.origin(), reference),
            c.radius(),
            None,
        ),
        FaceSurface::Cone(c) => (
            c.x_axis(),
            c.y_axis(),
            c.axis(),
            about(c.apex(), reference),
            0.0,
            Some(c.half_angle().sin_cos()),
        ),
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => return None,
    };
    let (dx, dy, da) = (offset.dot(x_axis), offset.dot(y_axis), offset.dot(axis));
    // `G(u, v)`, with `∂G/∂u = (P − reference) · m` for `m` the area normal
    // per `du dv` that points away from the axis.
    let antiderivative = |u: f64, v: f64| {
        let (sin_u, cos_u) = u.sin_cos();
        let swing = dx.mul_add(sin_u, -dy * cos_u);
        match slope {
            None => radius * radius.mul_add(u, swing),
            Some((sin_a, cos_a)) => v * cos_a * sin_a.mul_add(swing, -cos_a * da * u),
        }
    };

    let mut flux = 0.0;
    let mut anchor = None;
    let wires = std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied());
    for (index, wire) in wires.enumerate() {
        let paths = revolved_wire_path(topo, surface, wire)?;
        let mut wound = None;
        for path in &paths {
            let (mut area, mut line) = (0.0, 0.0);
            for (&(u0, v0), &(u1, v1)) in path.iter().zip(path.iter().cycle().skip(1)) {
                area += 0.5 * (u0 + u1) * (v1 - v0);
                line += 0.5 * (antiderivative(u0, v0) + antiderivative(u1, v1)) * (v1 - v0);
            }
            // An area of exactly nothing has no sense to give its path.
            if area == 0.0 || !area.is_finite() {
                return None;
            }
            // Lobes that meet at a cone's apex are parts of one face only if
            // they are walked the same way round. Walked opposite ways, one
            // would be taken out of the other.
            let positive = area > 0.0;
            if *wound.get_or_insert(positive) != positive {
                return None;
            }
            // The outer wire adds what it encloses and an inner wire takes
            // its hole out, whichever way either is wound.
            let sense = if positive == (index == 0) { 1.0 } else { -1.0 };
            flux += sense * line;
        }
        anchor = anchor.or_else(|| paths.iter().flatten().copied().find(|&(_, v)| v != 0.0));
    }

    // Which way the face looks, against the direction away from the axis.
    let (u, v) = anchor?;
    let (sin_u, cos_u) = u.sin_cos();
    let radial = x_axis * cos_u + y_axis * sin_u;
    let away = match slope {
        None => radial,
        Some((sin_a, cos_a)) => radial * sin_a - axis * cos_a,
    };
    let outward = surface.normal(u, v).dot(away) > 0.0;
    Some(if outward == face.is_reversed() {
        -flux
    } else {
        flux
    })
}

/// A wire on a cylinder or cone as closed paths of `(u, v)`, the angle `u`
/// unwrapped so that each sample continues from the one before it.
///
/// A wire that stays off a cone's apex is one path, and must come back to
/// the angle it began at: one that goes round the axis (the rim of a band
/// with no seam) is `None`.
///
/// On a cone the angle means nothing at the apex, where every ruling meets,
/// so a wire through the apex is cut there into the lobes it bounds, one
/// path each. A lobe leaves the apex at the angle of the ruling it goes out
/// along, comes back at the angle of the ruling it returns along, and closes
/// along `v = 0`, where a step adds nothing: the apex stands for a whole
/// parallel of no length. Each lobe is unwrapped on its own, so no angle is
/// carried across the apex and none has to be put right there. A gap the
/// wire is closed across is a step like any other, inside the lobe it falls
/// in. A wire that leaves a cone's `v >= 0` nappe is `None`.
///
/// The apex is the ball of the vertex tolerance about the apex point, the
/// distance within which two points are one vertex, whatever the size of the
/// wire: a lobe is never too small beside another to be walked. The apex
/// swallows nothing longer than that tolerance: a parallel with any sample
/// in the ball, a line edge with both ends in it that is longer than the
/// tolerance, and a wire wholly inside it are each `None`.
///
/// Only rulings and parallels are walked: a line edge by its two ends, which
/// must share an angle (unless one is the apex), and a circle edge in
/// [`PARALLEL_STEPS`] steps, which must keep one height. A wire with any
/// other edge is `None`.
fn revolved_wire_path(
    topo: &Topology,
    surface: &FaceSurface,
    wire: WireId,
) -> Option<Vec<Vec<(f64, f64)>>> {
    use std::f64::consts::TAU;

    let apex = if let FaceSurface::Cone(cone) = surface {
        Some(cone.apex())
    } else {
        None
    };
    // Each sample with whether it is the apex.
    let mut path: Vec<((f64, f64), bool)> = Vec::new();
    for oe in topo.wire(wire).ok()?.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        let sp = topo.vertex(edge.start()).ok()?.point();
        let ep = topo.vertex(edge.end()).ok()?.point();
        let (lo, hi) = edge.strict_domain().ok()?;
        let at = |f: f64| {
            let f = if oe.is_forward() { f } else { 1.0 - f };
            let p = edge
                .curve()
                .evaluate_with_endpoints((hi - lo).mul_add(f, lo), sp, ep);
            let at_apex = apex.is_some_and(|apex| (p - apex).length() <= MERGE_TOL);
            Some((surface.project_point(p)?, at_apex))
        };
        match edge.curve() {
            EdgeCurve::Line => {
                let (from, to) = (at(0.0)?, at(1.0)?);
                let turn = to.0.0 - from.0.0;
                if !from.1 && !to.1 && TAU.mul_add(-(turn / TAU).round(), turn).abs() > 1e-9 {
                    return None;
                }
                // Two points in the apex's ball can be further apart than
                // one vertex is wide: a chord, which is not the apex.
                if from.1 && to.1 && (ep - sp).length() > MERGE_TOL {
                    return None;
                }
                path.extend([from, to]);
            }
            EdgeCurve::Circle(circle) => {
                let first = path.len();
                for k in 0..=PARALLEL_STEPS {
                    path.push(at(f64::from(k) / f64::from(PARALLEL_STEPS))?);
                }
                let height = path[first].0.1;
                let slack = 1e-9 * (height.abs() + circle.radius());
                if path[first..]
                    .iter()
                    .any(|&((_, v), at_apex)| at_apex || (v - height).abs() > slack)
                {
                    return None;
                }
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        }
    }
    let reach = path
        .iter()
        .fold(0.0_f64, |reach, &((_, v), _)| reach.max(v.abs()));
    if !(reach.is_finite() && reach > 0.0) {
        return None;
    }
    if apex.is_some() && path.iter().any(|&((_, v), at_apex)| v < 0.0 && !at_apex) {
        return None;
    }

    // The angle `u` taken on the turn nearest to `previous`.
    let unwrap = |previous: f64, u: f64| {
        let turn = u - previous;
        previous + (turn - TAU * (turn / TAU).round())
    };
    let Some(first_apex) = path.iter().position(|&(_, at_apex)| at_apex) else {
        let mut previous = path.first()?.0.0;
        let mut path: Vec<_> = path.into_iter().map(|(sample, _)| sample).collect();
        for (u, _) in &mut path {
            previous = unwrap(previous, *u);
            *u = previous;
        }
        let turned = path.last()?.0 - path.first()?.0;
        return (turned.abs() <= 1e-6).then(|| vec![path]);
    };

    // Walked from the apex round to the apex again, the wire falls into its
    // lobes: the samples between one visit and the next. A lobe starts and
    // ends on `v = 0`, at the angles of its first and last samples, so the
    // rulings it leaves and returns along each keep one angle.
    path.rotate_left(first_apex);
    let mut lobes = Vec::new();
    let mut lobe: Vec<(f64, f64)> = Vec::new();
    for ((u, v), at_apex) in path.into_iter().chain([((0.0, 0.0), true)]) {
        match (at_apex, lobe.last().copied()) {
            (true, None) => {}
            (true, Some((back, _))) => {
                lobe.push((back, 0.0));
                lobes.push(std::mem::take(&mut lobe));
            }
            (false, None) => lobe.extend([(u, 0.0), (u, v)]),
            (false, Some((previous, _))) => lobe.push((unwrap(previous, u), v)),
        }
    }
    // A wire wholly at the apex is not read as no wire at all.
    (!lobes.is_empty()).then_some(lobes)
}

/// Whether a shell is closed: every quantized boundary edge is shared by an
/// even number of the shell's own faces (a watertight, manifold lump).
fn shell_is_closed(topo: &Topology, faces: &[FaceId]) -> bool {
    let mut edge_counts: DetHashMap<EdgeAdjacencyKey, u32> = DetHashMap::default();
    for &fid in faces {
        let Ok(keys) = face_adjacency_keys(topo, fid) else {
            return false;
        };
        for key in keys {
            *edge_counts.entry(key).or_default() += 1;
        }
    }
    !edge_counts.is_empty() && edge_counts.values().all(|&c| c % 2 == 0)
}

/// Newell's method normal for a polygon (unnormalized; magnitude = 2·area).
/// Robust to non-planar / non-convex loops.
fn newell_normal(verts: &[Point3]) -> Vec3 {
    let n = verts.len();
    let mut nx = 0.0;
    let mut ny = 0.0;
    let mut nz = 0.0;
    for i in 0..n {
        let a = verts[i];
        let b = verts[(i + 1) % n];
        nx += (a.y() - b.y()) * (a.z() + b.z());
        ny += (a.z() - b.z()) * (a.x() + b.x());
        nz += (a.x() - b.x()) * (a.y() + b.y());
    }
    Vec3::new(nx, ny, nz)
}

/// Compute a signed volume estimate for a shell using the divergence theorem.
///
/// Positive = outward-oriented normals (growth shell).
/// Negative = inward-oriented normals (hole shell).
///
/// Orient each fan by the face's effective geometric normal so the sign is
/// independent of how the wires were wound. Planar inner wires subtract from
/// the face.
fn signed_volume_of_shell(topo: &Topology, faces: &[FaceId]) -> f64 {
    corner_fan(topo, faces).volume
}

/// [`signed_volume_of_shell`] with what the fan's polygons add up to.
fn corner_fan(topo: &Topology, faces: &[FaceId]) -> CornerFan {
    let mut fan = CornerFan {
        volume: 0.0,
        vector_area: Vec3::new(0.0, 0.0, 0.0),
        area: 0.0,
        has_holed_plane: false,
    };
    let mut reference = None;

    for &fid in faces {
        let Ok(face) = topo.face(fid) else { continue };
        let planar_normal = face.effective_plane_normal();
        // The fan can subtract planar holes by their corner polygons. Inner
        // wires on a curved face do not generally bound a coplanar patch.
        let holes = if planar_normal.is_some() {
            face.inner_wires()
        } else {
            &[]
        };
        fan.has_holed_plane |= !holes.is_empty();
        for (index, id) in std::iter::once(face.outer_wire())
            .chain(holes.iter().copied())
            .enumerate()
        {
            let Ok(wire) = topo.wire(id) else {
                continue;
            };
            let verts: Vec<_> = wire
                .edges()
                .iter()
                .filter_map(|oe| {
                    let edge = topo.edge(oe.edge()).ok()?;
                    Some(topo.vertex(oe.oriented_start(edge)).ok()?.point())
                })
                .collect();
            let [anchor, rest @ ..] = verts.as_slice() else {
                continue;
            };
            if rest.len() < 2 {
                continue;
            }

            let mut polygon = Vec3::new(0.0, 0.0, 0.0);
            for pair in rest.windows(2) {
                // A corner the wire visits twice in a row (along a seam, or
                // round a circle closing on its own vertex) spans no
                // triangle. Fanned, it adds `cross(v, v)`, which the fused
                // cross product leaves as a rounding residue of either sign
                // instead of zero: a shell of full-turn walls and annuli,
                // every face with fewer than three distinct corners, then
                // read 1e-17 instead of the exact zero `perform_areas` files
                // as a lump (#2376). Only those triangles are left out; the
                // corner list, and so the normal probe below, stay as they
                // are, so a face without repeated corners reads bit for bit
                // as before.
                if pair[0] == pair[1] {
                    continue;
                }
                let triangle = (pair[0] - *anchor).cross(pair[1] - *anchor) * 0.5;
                polygon += triangle;
                fan.area += triangle.length();
            }
            let outward = planar_normal.or_else(|| {
                // Evaluate curved-surface normals near the face interior.
                let sum = rest
                    .iter()
                    .fold(Vec3::new(0.0, 0.0, 0.0), |sum, &p| sum + (p - *anchor));
                face_normal_at(topo, fid, *anchor + sum * (1.0 / verts.len() as f64))
            });
            let opposite =
                outward.map_or_else(|| face.is_reversed(), |normal| polygon.dot(normal) < 0.0);
            let is_hole = index > 0;
            if opposite ^ is_hole {
                polygon = -polygon;
            }
            // Factoring the triple product through the vector area avoids
            // multiplying world coordinates together.
            let centre = *reference.get_or_insert(*anchor);
            fan.volume += (*anchor - centre).dot(polygon);
            fan.vector_area += polygon;
        }
    }

    if let Some(centre) = reference.filter(|_| fan.is_open() && !fan.has_holed_plane) {
        // Keep the historical origin-anchored reading for open fans without
        // planar holes. A pocket whose curved rim leaves the fan open is read
        // locally so the gap contributes the same error at any placement.
        fan.volume += about(centre, Point3::new(0.0, 0.0, 0.0)).dot(fan.vector_area);
    }
    fan.volume /= 3.0;
    fan
}

// ── Phase 4 ──────────────────────────────────────────────────────────

/// Quantized traversal-order endpoint positions for each oriented edge.
fn oriented_edge_endpoints(topo: &Topology, oes: &[OrientedEdge]) -> Option<Vec<(QPos, QPos)>> {
    let mut ends = Vec::with_capacity(oes.len());
    for oe in oes {
        let edge = topo.edge(oe.edge()).ok()?;
        let sp = topo.vertex(oe.oriented_start(edge)).ok()?.point();
        let ep = topo.vertex(oe.oriented_end(edge)).ok()?.point();
        ends.push((quantize_point(sp, MERGE_TOL), quantize_point(ep, MERGE_TOL)));
    }
    Some(ends)
}

/// Whether a list of oriented edges forms a closed loop in quantized-position
/// space: every endpoint chains to the next and the last closes back to the
/// first. Used to derive a wire's `closed` flag after normalization rather
/// than asserting it unconditionally.
fn oriented_edges_form_closed_loop(topo: &Topology, oes: &[OrientedEdge]) -> bool {
    let Some(ends) = oriented_edge_endpoints(topo, oes) else {
        return false;
    };
    let n = ends.len();
    if n == 0 {
        return false;
    }
    (0..n).all(|i| ends[i].1 == ends[(i + 1) % n].0)
}

/// Whether any oriented edge (same `EdgeId` and direction) appears more than
/// once in the list. Such a wire cannot be a simple loop: the repeat encloses
/// zero area and marks degenerate hole debris from coplanar section splitting.
fn has_repeated_oriented_edge(oes: &[OrientedEdge]) -> bool {
    let mut seen: DetHashSet<(usize, bool)> =
        DetHashSet::with_capacity_and_hasher(oes.len(), DetState);
    for oe in oes {
        if !seen.insert((oe.edge().index(), oe.is_forward())) {
            return true;
        }
    }
    false
}

fn short_loop_is_degenerate(topo: &Topology, oes: &[OrientedEdge]) -> bool {
    oes.is_empty()
        || (oes.len() < 3
            && oes.iter().all(|oe| {
                topo.edge(oe.edge())
                    .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Line))
            }))
}

/// Remove cyclically-adjacent (edge, +dir)/(edge, -dir) pairs from every
/// face wire; drop short all-line polygon remnants while preserving valid
/// one- and two-edge curved loops.
///
/// A cone face's seam run to its apex and back is not such a pair: its two
/// uses are the u = 0 and u = 2π sides of the seam, turning at the apex
/// singularity, and they bound the face in UV. Excising them leaves a pointed
/// cone (or a split band of one that reaches the apex) bounded by its rim
/// circle alone — a face every consumer reads differently (a box cut by a
/// cone whose apex lies inside it came back with an open, uncarved shell).
/// Pairs turning at the apex of the face's own cone are kept.
fn excise_out_and_back_spurs(
    topo: &mut Topology,
    face_ids: &mut Vec<FaceId>,
    sources: &mut Vec<Option<FaceId>>,
) {
    let excise = |topo: &Topology, apex: Option<Point3>, oes: &mut Vec<OrientedEdge>| -> bool {
        // Only a turn at the singularity is a seam; a nearby excursion is a spur.
        let apex_tol = remus_math::tolerance::Tolerance::new().linear;
        let turns_at_apex = |out: OrientedEdge| {
            apex.is_some_and(|apex| {
                topo.edge(out.edge()).is_ok_and(|edge| {
                    matches!(edge.curve(), EdgeCurve::Line)
                        && topo
                            .vertex(out.oriented_end(edge))
                            .is_ok_and(|v| (v.point() - apex).length() <= apex_tol)
                })
            })
        };
        let mut changed = false;
        loop {
            let n = oes.len();
            if n < 2 {
                return changed;
            }
            let mut removed = false;
            for i in 0..n {
                let j = (i + 1) % n;
                if i != j
                    && oes[i].edge() == oes[j].edge()
                    && oes[i].is_forward() != oes[j].is_forward()
                    && !turns_at_apex(oes[i])
                {
                    let (hi, lo) = if i > j { (i, j) } else { (j, i) };
                    oes.remove(hi);
                    oes.remove(lo);
                    removed = true;
                    changed = true;
                    break;
                }
            }
            if !removed {
                return changed;
            }
        }
    };

    let mut drop: Vec<usize> = Vec::new();
    for (fi, &fid) in face_ids.iter().enumerate() {
        let Ok(face) = topo.face(fid) else { continue };
        let outer_wid = face.outer_wire();
        let inner_wids: Vec<WireId> = face.inner_wires().to_vec();
        let apex = if let FaceSurface::Cone(cone) = face.surface() {
            Some(cone.apex())
        } else {
            None
        };

        let mut outer = match topo.wire(outer_wid) {
            Ok(w) => w.edges().to_vec(),
            Err(_) => continue,
        };
        if excise(topo, apex, &mut outer) {
            if short_loop_is_degenerate(topo, &outer) {
                drop.push(fi);
                continue;
            }
            let closed = oriented_edges_form_closed_loop(topo, &outer);
            if let Ok(new_wire) = remus_topology::wire::Wire::new(outer, closed) {
                let _ = topo.replace_boundary_wire(outer_wid, new_wire);
            }
        }
        let mut kept_inners: Vec<WireId> = Vec::with_capacity(inner_wids.len());
        let mut inners_changed = false;
        for wid in inner_wids {
            let Ok(inner_wire) = topo.wire(wid) else {
                kept_inners.push(wid);
                continue;
            };
            let mut inner = inner_wire.edges().to_vec();
            if excise(topo, apex, &mut inner) {
                if short_loop_is_degenerate(topo, &inner) {
                    // The hole WAS the excursion (a zero-width slit): dropping
                    // it entirely is the only consistent outcome — writing the
                    // shrunken (or original) wire back would leave the spur.
                    inners_changed = true;
                    continue;
                }
                let closed = oriented_edges_form_closed_loop(topo, &inner);
                if let Ok(new_wire) = remus_topology::wire::Wire::new(inner, closed) {
                    let _ = topo.replace_boundary_wire(wid, new_wire);
                }
            }
            kept_inners.push(wid);
        }
        if inners_changed {
            let _ = topo.set_face_boundary_wires(fid, outer_wid, kept_inners);
        }
    }
    for &fi in drop.iter().rev() {
        log::debug!(
            "excise_out_and_back_spurs: dropping slit face {:?}",
            face_ids[fi]
        );
        face_ids.remove(fi);
        sources.remove(fi);
    }
}

/// Iteratively remove edges that cannot belong to any closed loop: in a
/// closed wire every endpoint position has even degree >= 2, so an edge with
/// a degree-1 endpoint is dangling debris (e.g. a stray section edge left in
/// a face wire by coplanar splitting). Returns `true` if any edge was removed.
fn prune_dangling_edges(topo: &Topology, oes: &mut Vec<OrientedEdge>) -> bool {
    let mut changed = false;
    loop {
        let Some(ends) = oriented_edge_endpoints(topo, oes) else {
            return changed;
        };
        let mut degree: DetHashMap<QPos, usize> = DetHashMap::default();
        for (s, e) in &ends {
            *degree.entry(*s).or_insert(0) += 1;
            *degree.entry(*e).or_insert(0) += 1;
        }
        let keep: Vec<bool> = ends
            .iter()
            .map(|(s, e)| {
                degree.get(s).copied().unwrap_or(0) >= 2 && degree.get(e).copied().unwrap_or(0) >= 2
            })
            .collect();
        if keep.iter().all(|&k| k) {
            return changed;
        }
        let mut idx = 0;
        oes.retain(|_| {
            let k = keep[idx];
            idx += 1;
            k
        });
        changed = true;
        if oes.is_empty() {
            return changed;
        }
    }
}

/// Reorder oriented edges into sequential traversal order by quantized
/// endpoint position. Wires assembled from section edges can carry a
/// geometrically closed loop whose edge list is permuted (each edge
/// correctly oriented but stored out of chain order); downstream
/// wire-closure validation and polygon walks assume sequential order.
/// Lists that are not a single unambiguous closed chain are left untouched.
/// Returns `true` if the order changed.
fn order_edges_sequential(topo: &Topology, oes: &mut Vec<OrientedEdge>) -> bool {
    let n = oes.len();
    if n < 3 {
        return false;
    }
    let Some(ends) = oriented_edge_endpoints(topo, oes) else {
        return false;
    };
    if (0..n).all(|i| ends[i].1 == ends[(i + 1) % n].0) {
        return false;
    }
    let mut by_start: DetHashMap<QPos, usize> = DetHashMap::with_capacity_and_hasher(n, DetState);
    for (i, (s, _)) in ends.iter().enumerate() {
        if by_start.insert(*s, i).is_some() {
            return false;
        }
    }
    let mut order = Vec::with_capacity(n);
    let mut used = vec![false; n];
    let mut cur = 0usize;
    loop {
        order.push(cur);
        used[cur] = true;
        if order.len() == n {
            break;
        }
        let Some(&j) = by_start.get(&ends[cur].1) else {
            return false;
        };
        if used[j] {
            return false;
        }
        cur = j;
    }
    if ends[cur].1 != ends[order[0]].0 {
        return false;
    }
    *oes = order.iter().map(|&i| oes[i]).collect();
    true
}

/// Normalize a face's wires before final assembly: prune dangling debris
/// edges, drop inner wires that cannot form a loop, and restore sequential
/// edge order. The outer wire is never emptied — if pruning would remove
/// all of its edges the face is left untouched.
fn normalize_face_wires(topo: &mut Topology, fid: FaceId) {
    let Ok(face) = topo.face(fid) else { return };
    let outer_wid = face.outer_wire();
    let inner_wids: Vec<WireId> = face.inner_wires().to_vec();

    let load = |topo: &Topology, wid: WireId| -> Option<Vec<OrientedEdge>> {
        topo.wire(wid).ok().map(|w| w.edges().to_vec())
    };

    let Some(mut outer_oes) = load(topo, outer_wid) else {
        return;
    };
    let orig_outer = outer_oes.clone();
    let pruned = prune_dangling_edges(topo, &mut outer_oes);
    let outer_pruned = if outer_oes.is_empty() {
        outer_oes = orig_outer;
        false
    } else {
        pruned
    };
    let outer_changed = outer_pruned | order_edges_sequential(topo, &mut outer_oes);

    // Normalize each inner wire. A wire whose edges all prune away is dropped
    // (it could never form a loop). A wire that fails to load is kept as-is
    // rather than silently discarded, so a transient lookup error never
    // deletes hole geometry. Surviving wires reuse their original WireId by
    // overwriting in place, which avoids orphaning entries in the append-only
    // arena.
    //
    // An inner wire that lists the same oriented edge more than once is
    // degenerate hole debris (e.g. coplanar band-splitting can emit a single
    // section edge twice in the same direction, enclosing zero area). It
    // carries no real hole, so it is dropped. This is deliberately narrow:
    // valid hole wires never repeat an oriented edge, so genuine holes — even
    // ones whose edge order is permuted — are preserved. Outer wires are never
    // dropped this way; a malformed outer wire must survive to the acceptance
    // gate, which can fall the whole result back to mesh.
    let mut inners_changed = false;
    let mut kept_inner_wids: Vec<WireId> = Vec::with_capacity(inner_wids.len());
    let mut normalized_inners: Vec<(WireId, Vec<OrientedEdge>)> = Vec::new();
    for wid in &inner_wids {
        let Some(mut oes) = load(topo, *wid) else {
            kept_inner_wids.push(*wid);
            continue;
        };
        if has_repeated_oriented_edge(&oes) {
            inners_changed = true;
            continue;
        }
        let changed = prune_dangling_edges(topo, &mut oes);
        if oes.is_empty() {
            inners_changed = true;
            continue;
        }
        if changed | order_edges_sequential(topo, &mut oes) {
            inners_changed = true;
            normalized_inners.push((*wid, oes));
        }
        kept_inner_wids.push(*wid);
    }

    if !outer_changed && !inners_changed {
        return;
    }

    // Overwrite the outer wire in place (reuse its WireId) so the face's wire
    // references stay valid and no arena entry is orphaned.
    if outer_changed {
        let closed = oriented_edges_form_closed_loop(topo, &outer_oes);
        if let Ok(new_outer) = remus_topology::wire::Wire::new(outer_oes, closed) {
            let _ = topo.replace_boundary_wire(outer_wid, new_outer);
        }
    }

    for (wid, oes) in normalized_inners {
        let closed = oriented_edges_form_closed_loop(topo, &oes);
        if let Ok(new_inner) = remus_topology::wire::Wire::new(oes, closed) {
            let _ = topo.replace_boundary_wire(wid, new_inner);
        }
    }

    // Only the inner-wire *list* changes when empties were dropped; the face
    // already points at the (in-place updated) outer and surviving wires.
    if kept_inner_wids.len() != inner_wids.len() {
        let _ = topo.set_face_boundary_wires(fid, outer_wid, kept_inner_wids);
    }
}

/// Final assembly: build Solid from growth + hole shells.
/// `BK_OPEN_SHELL=1`: describe an open growth shell before the assembly aborts.
///
/// The abort message carries only a face count, which says nothing about WHY
/// the lump failed to pair. This prints each face's surface kind and a
/// representative point, then every unpaired edge with its curve kind and
/// endpoints — enough to tell a stray sliver from a real chunk, and to spot
/// near-duplicate junction vertices.
fn log_open_growth_shell(
    topo: &Topology,
    gs: &[FaceId],
    all: &[FaceId],
    face_source: &DetHashMap<FaceId, Option<FaceId>>,
) {
    if std::env::var("BK_OPEN_SHELL").is_err() {
        return;
    }
    let in_lump: DetHashSet<FaceId> = gs.iter().copied().collect();
    let mut uses: DetHashMap<EdgeId, usize> = DetHashMap::default();
    for &fid in gs {
        let Ok(f) = topo.face(fid) else { continue };
        for wid in std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied()) {
            let Ok(w) = topo.wire(wid) else { continue };
            for oe in w.edges() {
                *uses.entry(oe.edge()).or_default() += 1;
            }
        }
    }
    // Vertex centroid of the whole lump. A BBOX centre is not a usable interior
    // sample for a non-convex shell (it can sit outside the lump entirely), and
    // reading one as "the lump's interior" is how a classification probe
    // silently answers about the wrong region.
    let mut c = [0.0_f64; 3];
    let mut nv = 0.0_f64;
    for &fid in gs {
        let Ok(f) = topo.face(fid) else { continue };
        for wid in std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied()) {
            let Ok(w) = topo.wire(wid) else { continue };
            for oe in w.edges() {
                let Ok(e) = topo.edge(oe.edge()) else {
                    continue;
                };
                for vid in [e.start(), e.end()] {
                    if let Ok(v) = topo.vertex(vid) {
                        let p = v.point();
                        c[0] += p.x();
                        c[1] += p.y();
                        c[2] += p.z();
                        nv += 1.0;
                    }
                }
            }
        }
    }
    if nv > 0.0 {
        log::debug!(
            "growth shell OPENSHELL centroid ({:.4},{:.4},{:.4})",
            c[0] / nv,
            c[1] / nv,
            c[2] / nv
        );
    }
    log::debug!(
        "growth shell OPENSHELL faces={} signed_volume={:.6}",
        gs.len(),
        signed_volume_of_shell(topo, gs)
    );
    for &fid in gs {
        let Ok(f) = topo.face(fid) else { continue };
        let p = topo.wire(f.outer_wire()).ok().and_then(|w| {
            let e = topo.edge(w.edges().first()?.edge()).ok()?;
            Some(topo.vertex(e.start()).ok()?.point())
        });
        let src = face_source.get(&fid).copied().flatten();
        match p {
            Some(p) => log::debug!(
                "growth shell OPENSHELL face {fid:?} {} src={src:?} at ({:.3},{:.3},{:.3})",
                f.surface().type_tag(),
                p.x(),
                p.y(),
                p.z()
            ),
            None => log::debug!(
                "growth shell OPENSHELL face {fid:?} {} at ?",
                f.surface().type_tag()
            ),
        }
    }
    // Per-face samples offset either side of the face along its own normal.
    // This is the ONLY kind of interior sample that means anything for a
    // non-convex open shell (a bbox centre or vertex centroid can sit outside
    // the lump entirely). A legitimate union boundary face has one side inside
    // the union and the other outside; a face with BOTH sides on the same side
    // is an internal membrane and should not be in the result.
    if let Ok(faceopt) = std::env::var("BK_OPEN_SHELL_FACEPTS") {
        // Offset distance is tunable because a fixed one is not safe on this
        // geometry: too small and the sample lands ON a coincident operand
        // surface (OnBoundary, useless), too large and it leaves the local
        // feature entirely. Read two distances and keep only agreeing verdicts.
        let d: f64 = faceopt.trim().parse().unwrap_or(0.02);
        for &fid in gs.iter().take(24) {
            let Ok(f) = topo.face(fid) else { continue };
            // Sample the face's INTERIOR, not an edge midpoint. A point on a
            // boundary edge is not usable: at a convex edge, offsetting
            // perpendicular to the face exits the material on BOTH sides, which
            // reads as "this face bounds nothing" for perfectly good faces.
            let Some(p) = topo.wire(f.outer_wire()).ok().and_then(|w| {
                let mut acc = [0.0_f64; 3];
                let mut n = 0.0_f64;
                for oe in w.edges() {
                    let e = topo.edge(oe.edge()).ok()?;
                    for vid in [e.start(), e.end()] {
                        let q = topo.vertex(vid).ok()?.point();
                        acc[0] += q.x();
                        acc[1] += q.y();
                        acc[2] += q.z();
                        n += 1.0;
                    }
                }
                (n > 0.0).then(|| remus_math::vec::Point3::new(acc[0] / n, acc[1] / n, acc[2] / n))
            }) else {
                continue;
            };
            let Some((u, v)) = f.surface().project_point(p) else {
                continue;
            };
            let mut n = f.surface().normal(u, v);
            if f.is_reversed() {
                n = -n;
            }
            let src = face_source.get(&fid).copied().flatten();
            log::debug!(
                "OPENSHELL facept {fid:?} src={src:?} plus={:.4},{:.4},{:.4} minus={:.4},{:.4},{:.4}",
                p.x() + n.x() * d,
                p.y() + n.y() * d,
                p.z() + n.z() * d,
                p.x() - n.x() * d,
                p.y() - n.y() * d,
                p.z() - n.z() * d
            );
        }
    }

    // What else was SELECTED near the lump? If the missing partners are base
    // faces that were never created, nothing of the base appears here; if they
    // exist but were not walked in, they show up.
    let mut lo = [f64::MAX; 3];
    let mut hi = [f64::MIN; 3];
    for &fid in gs {
        let Ok(f) = topo.face(fid) else { continue };
        for wid in std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied()) {
            let Ok(w) = topo.wire(wid) else { continue };
            for oe in w.edges() {
                let Ok(e) = topo.edge(oe.edge()) else {
                    continue;
                };
                for vid in [e.start(), e.end()] {
                    let Ok(v) = topo.vertex(vid) else { continue };
                    let p = v.point();
                    for (k, c) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
                        lo[k] = lo[k].min(c);
                        hi[k] = hi[k].max(c);
                    }
                }
            }
        }
    }
    log::debug!(
        "growth shell OPENSHELL bbox x[{:.3},{:.3}] y[{:.3},{:.3}] z[{:.3},{:.3}]",
        lo[0],
        hi[0],
        lo[1],
        hi[1],
        lo[2],
        hi[2]
    );
    let mut allmix: DetHashMap<&str, usize> = DetHashMap::default();
    for &ofid in all {
        if let Ok(f) = topo.face(ofid) {
            *allmix.entry(f.surface().type_tag()).or_default() += 1;
        }
    }
    let mut allmix: Vec<_> = allmix.into_iter().collect();
    allmix.compact_sort_unstable();
    log::debug!("growth shell OPENSHELL selected-total {allmix:?}");
    let pad = 0.5;
    for &ofid in all {
        if in_lump.contains(&ofid) {
            continue;
        }
        let Ok(of) = topo.face(ofid) else { continue };
        let Ok(w) = topo.wire(of.outer_wire()) else {
            continue;
        };
        let inside = w.edges().iter().any(|oe| {
            let Ok(e) = topo.edge(oe.edge()) else {
                return false;
            };
            [e.start(), e.end()].into_iter().any(|vid| {
                topo.vertex(vid).is_ok_and(|v| {
                    let p = v.point();
                    [p.x(), p.y(), p.z()]
                        .into_iter()
                        .enumerate()
                        .all(|(k, c)| c >= lo[k] - pad && c <= hi[k] + pad)
                })
            })
        });
        if inside {
            let src = face_source.get(&ofid).copied().flatten();
            log::debug!(
                "growth shell OPENSHELL near {ofid:?} {} src={src:?}",
                of.surface().type_tag()
            );
        }
    }
    for (eid, count) in &uses {
        if *count != 1 {
            continue;
        }
        let Ok(e) = topo.edge(*eid) else { continue };
        let (Ok(a), Ok(b)) = (topo.vertex(e.start()), topo.vertex(e.end())) else {
            continue;
        };
        let (a, b) = (a.point(), b.point());
        // Is the partner MISSING, or does it exist under a different edge id?
        // "same id elsewhere" means the lump simply was not walked into the
        // main shell; a position-coincident DIFFERENT id means the junction was
        // minted twice and the two copies never merged. Those need opposite
        // fixes, so the distinction is the whole point of this probe.
        let mut same_id_outside = 0usize;
        let mut coincident_other_id = 0usize;
        let near = |p: Point3, q: Point3| (p - q).length() < 1e-4;
        for &ofid in all {
            if in_lump.contains(&ofid) {
                continue;
            }
            let Ok(of) = topo.face(ofid) else { continue };
            for wid in std::iter::once(of.outer_wire()).chain(of.inner_wires().iter().copied()) {
                let Ok(w) = topo.wire(wid) else { continue };
                for oe in w.edges() {
                    if oe.edge() == *eid {
                        same_id_outside += 1;
                        continue;
                    }
                    let Ok(oe2) = topo.edge(oe.edge()) else {
                        continue;
                    };
                    let (Ok(c), Ok(d)) = (topo.vertex(oe2.start()), topo.vertex(oe2.end())) else {
                        continue;
                    };
                    let (c, d) = (c.point(), d.point());
                    if (near(a, c) && near(b, d)) || (near(a, d) && near(b, c)) {
                        coincident_other_id += 1;
                    }
                }
            }
        }
        log::debug!(
            "growth shell OPENSHELL free {} ({:.3},{:.3},{:.3})->({:.3},{:.3},{:.3}) len={:.3e} same_id_outside={same_id_outside} coincident_other_id={coincident_other_id}",
            e.curve().type_tag(),
            a.x(),
            a.y(),
            a.z(),
            b.x(),
            b.y(),
            b.z(),
            (b - a).length()
        );
    }
}

fn shell_bounds(topo: &Topology, faces: &[FaceId]) -> Result<([f64; 3], [f64; 3]), AlgoError> {
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut any = false;
    for &face_id in faces {
        let face = topo.face(face_id)?;
        // A whole torus's boundary is its one seam vertex. Its extent is
        // the whole surface's, read exactly: along a unit direction `e` the
        // spine circle reaches `R·|(x·e, y·e)|` from the centre, `x` and
        // `y` the ring plane's axes, and the tube adds `r` whatever the
        // direction. `ToroidalSurface::aabb` is a looser superset
        // (`(R + r)·√(1 − (a·e)²) + r·|a·e|`), which for a tilted ring
        // overstates the reach by up to 0.8 mm on an R5 × r2 ring and kept
        // a region that clears it from holding it. The reach is taken from
        // the ring plane's axes, not as `√(1 − (a·e)²)`: a ring tilted by
        // 1e-8 has `a·e` round to 1, and the tilt's `R·1e-8` (1e-3 on a ring
        // of radius 1e5) would be lost.
        if let FaceSurface::Torus(torus) = face.surface()
            && super::fill_images_faces::closed_torus_face(topo, face_id)?
        {
            let centre = torus.center();
            let (ring_x, ring_y) = (torus.x_axis(), torus.y_axis());
            let centre = [centre.x(), centre.y(), centre.z()];
            let ring_x = [ring_x.x(), ring_x.y(), ring_x.z()];
            let ring_y = [ring_y.x(), ring_y.y(), ring_y.z()];
            for axis in 0..3 {
                let spine = ring_x[axis].hypot(ring_y[axis]);
                let reach = torus.major_radius().mul_add(spine, torus.minor_radius());
                min[axis] = min[axis].min(centre[axis] - reach);
                max[axis] = max[axis].max(centre[axis] + reach);
            }
            any = true;
            continue;
        }
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            for oriented in topo.wire(wire_id)?.edges() {
                let edge = topo.edge(oriented.edge())?;
                for vertex_id in [edge.start(), edge.end()] {
                    let point = topo.vertex(vertex_id)?.point();
                    for (axis, coordinate) in
                        [point.x(), point.y(), point.z()].into_iter().enumerate()
                    {
                        min[axis] = min[axis].min(coordinate);
                        max[axis] = max[axis].max(coordinate);
                    }
                    any = true;
                }
            }
        }
    }
    if !any {
        return Err(AlgoError::AssemblyFailed(
            "cannot bound an empty shell".into(),
        ));
    }
    Ok((min, max))
}

/// A point that lies where a closed shell lies: inside another shell
/// wholly or not at all, since the shells of one result do not meet. For a
/// whole torus, a point of its tube away from the circles it is widest and
/// highest on, where it may touch another (its middle is not on the shell: a
/// ring in the ring's own void holds it); otherwise the first vertex of its
/// first face.
fn shell_probe(topo: &Topology, shell: &[FaceId]) -> Result<Point3, AlgoError> {
    let first = *shell
        .first()
        .ok_or_else(|| AlgoError::AssemblyFailed("cannot probe an empty shell".into()))?;
    let face = topo.face(first)?;
    if let ([_], FaceSurface::Torus(torus)) = (shell, face.surface())
        && super::fill_images_faces::closed_torus_face(topo, first)?
    {
        return Ok(torus.evaluate(0.7, 0.6));
    }
    let wire = topo.wire(face.outer_wire())?;
    let edge = wire
        .edges()
        .first()
        .ok_or_else(|| AlgoError::AssemblyFailed("cannot probe a face with no edge".into()))?;
    Ok(topo.vertex(topo.edge(edge.edge())?.start())?.point())
}

/// Whether `region` (a solid of a growth shell alone) contains `probe`, by
/// the point classifier. A reading that is neither inside nor outside
/// refuses rather than guesses.
fn region_contains(topo: &Topology, region: SolidId, probe: Point3) -> Result<bool, AlgoError> {
    region_reading(topo, region, probe)?
}

/// [`region_contains`], with a reading that is neither inside nor outside
/// (the probe on the region's shell) as the inner error, apart from the
/// classifier's own failures.
fn region_reading(
    topo: &Topology,
    region: SolidId,
    probe: Point3,
) -> Result<Result<bool, AlgoError>, AlgoError> {
    let class = crate::classifier::classify_point_with_tolerance(
        topo,
        region,
        probe,
        remus_math::tolerance::Tolerance::default(),
    )?;
    Ok(match class {
        super::face_class::FaceClass::Inside => Ok(true),
        super::face_class::FaceClass::Outside => Ok(false),
        other => Err(AlgoError::AssemblyFailed(format!(
            "cannot tell which growth region holds a closed shell: a point of it reads \
             {other:?} against one"
        ))),
    })
}

/// How far a point of a cavity must be clear of a region's shell (by
/// [`shell_clearance`]) for its reading against the region to count: four
/// linear tolerances, or a millionth of the cavity's diagonal when larger.
fn probe_reach(topo: &Topology, hole: &[FaceId]) -> Result<f64, AlgoError> {
    let (lo, hi) = shell_bounds(topo, hole)?;
    let diagonal = (0..3)
        .map(|axis| (hi[axis] - lo[axis]).powi(2))
        .sum::<f64>()
        .sqrt();
    Ok((4.0 * remus_math::tolerance::Tolerance::default().linear).max(1e-6 * diagonal))
}

/// A lower bound on the distance from `point` to the shell `faces`, read
/// from each face's carrier in closed form: the plane, the cylinder or
/// sphere (by the distance to its axis or centre), the cone (by the two
/// lines its generators lie on in the point's meridian plane) and the torus
/// (by the distance to its spine circle). A face lies on its carrier, so the
/// distance to the carrier bounds the distance to the face from below. The
/// rounding of the reading is taken off. `None` where a face's carrier has
/// no closed form (a NURBS face) or the reading is not finite: the distance
/// is not known.
///
/// The point classifier is not reliable on a shell: it reads a point at the
/// centre of a box's face inside and one at its corner outside. A point
/// whose bound passes a reach is clear of the shell by that reach, and its
/// reading can be trusted.
fn shell_clearance(
    topo: &Topology,
    faces: &[FaceId],
    point: Point3,
) -> Result<Option<f64>, AlgoError> {
    let magnitude = |p: Point3| p.x().abs().max(p.y().abs()).max(p.z().abs());
    let radial = |origin: Point3, axis: Vec3| -> (f64, f64) {
        let offset = point - origin;
        let along = offset.dot(axis);
        ((offset - axis * along).length(), along)
    };
    let mut least = f64::INFINITY;
    for &face_id in faces {
        let (distance, scale) = match topo.face(face_id)?.surface() {
            FaceSurface::Plane { normal, d } => {
                let length = normal.length();
                (
                    (normal.dot(point - Point3::new(0.0, 0.0, 0.0)) - d).abs() / length,
                    magnitude(point) + d.abs() / length,
                )
            }
            FaceSurface::Cylinder(cylinder) => {
                let (from_axis, _) = radial(cylinder.origin(), cylinder.axis());
                (
                    (from_axis - cylinder.radius()).abs(),
                    magnitude(point) + magnitude(cylinder.origin()) + cylinder.radius(),
                )
            }
            FaceSurface::Sphere(sphere) => (
                ((point - sphere.center()).length() - sphere.radius()).abs(),
                magnitude(point) + magnitude(sphere.center()) + sphere.radius(),
            ),
            FaceSurface::Cone(cone) => {
                // Generators run along `(ρ, h) = (cos a, ±sin a)` from the
                // apex in the point's meridian plane.
                let (rho, height) = radial(cone.apex(), cone.axis());
                let (sin, cos) = cone.half_angle().sin_cos();
                (
                    rho.mul_add(sin, -height * cos)
                        .abs()
                        .min(rho.mul_add(sin, height * cos).abs()),
                    magnitude(point) + magnitude(cone.apex()),
                )
            }
            FaceSurface::Torus(torus) => {
                let (rho, height) = radial(torus.center(), torus.z_axis());
                let from_spine = (rho - torus.major_radius()).hypot(height);
                (
                    (from_spine - torus.minor_radius()).abs(),
                    magnitude(point)
                        + magnitude(torus.center())
                        + torus.major_radius()
                        + torus.minor_radius(),
                )
            }
            FaceSurface::Nurbs(_) => return Ok(None),
        };
        // The rounding of the closed forms, generously.
        let bound = 256.0f64.mul_add(-f64::EPSILON * scale, distance);
        if !bound.is_finite() {
            return Ok(None);
        }
        least = least.min(bound);
    }
    Ok(least.is_finite().then_some(least))
}

/// Whether `point` may lie within `reach` of the shell `faces`: its
/// [`shell_clearance`] does not pass `reach`, or is not known.
fn near_shell(
    topo: &Topology,
    faces: &[FaceId],
    point: Point3,
    reach: f64,
) -> Result<bool, AlgoError> {
    Ok(shell_clearance(topo, faces, point)?.is_none_or(|clearance| clearance <= reach))
}

/// Whether the region of the shell `inner` lies inside the region `outer`
/// (a solid of its shell `outer_faces` alone), read at the first vertex of
/// `inner` clear of `outer`'s shell by four linear tolerances, or a
/// millionth of `inner`'s diagonal when larger; `None` when no vertex is
/// clear or the reading is on the shell. Two regions' shells do not cross,
/// so one clear point of `inner` decides.
fn region_within(
    topo: &Topology,
    inner: &[FaceId],
    outer: SolidId,
    outer_faces: &[FaceId],
) -> Result<Option<bool>, AlgoError> {
    let reach = probe_reach(topo, inner)?;
    for &face_id in inner {
        let face = topo.face(face_id)?;
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            for oriented in topo.wire(wire_id)?.edges() {
                let point = topo.vertex(topo.edge(oriented.edge())?.start())?.point();
                if near_shell(topo, outer_faces, point, reach)? {
                    continue;
                }
                return Ok(region_reading(topo, outer, point)?.ok());
            }
        }
    }
    Ok(None)
}

/// Of the regions `holders`, the one every other holds, read by
/// [`region_within`]; `None` when they do not nest in one chain or a
/// reading does not decide.
fn innermost_holder(
    topo: &Topology,
    holders: &[usize],
    region_faces: &[Vec<FaceId>],
    region_solids: &[SolidId],
) -> Result<Option<usize>, AlgoError> {
    let mut innermost = None;
    for &inner in holders {
        let mut inside_all = true;
        for &outer in holders {
            if outer == inner {
                continue;
            }
            match region_within(
                topo,
                &region_faces[inner],
                region_solids[outer],
                &region_faces[outer],
            )? {
                Some(true) => {}
                Some(false) => {
                    inside_all = false;
                    break;
                }
                None => return Ok(None),
            }
        }
        if inside_all {
            if innermost.is_some() {
                return Ok(None);
            }
            innermost = Some(inner);
        }
    }
    Ok(innermost)
}

/// Where [`hole_region`] puts a cavity shell.
enum HoleReading {
    /// The growth region that holds it.
    Region(usize),
    /// The cavity's probe point lies on a region's shell, so the one-point
    /// reading cannot tell which region holds it: a cavity touching its
    /// region there. The error is the refusal to give when nothing else
    /// decides.
    OnShell(AlgoError),
}

/// The growth region that holds the cavity shell `hole`, among the
/// `candidates` whose boxes hold it: the region whose outer shell contains a
/// point of the cavity, the innermost when several nest.
///
/// A probe point read on a candidate's shell is [`HoleReading::OnShell`].
/// With touching results allowed (see [`crate::gfa::TouchingResults`]), so
/// is a probe that may lie within [`probe_reach`] of the shell of any
/// region in `candidates` or `meeting` (by [`shell_clearance`]), whatever
/// the classifier reads there: it can read a point of a touching contact
/// on either side. Several regions holding the probe are then resolved by
/// [`innermost_holder`], read only at points clear of the other shells.
///
/// # Errors
///
/// [`AlgoError::AssemblyFailed`] when no region, or no one innermost region,
/// holds it, or when a region's own probe reads neither inside nor outside
/// another.
fn hole_region(
    topo: &Topology,
    hole: &[FaceId],
    candidates: &[usize],
    meeting: &[usize],
    region_faces: &[Vec<FaceId>],
    region_solids: &[SolidId],
) -> Result<HoleReading, AlgoError> {
    // A box that holds the cavity is only a pre-filter: two regions'
    // boxes can both hold it while only one of them does (a washer
    // around a bar, its box the smaller, was given the bar's cavity and
    // the bar came back solid), and one region's box can hold a cavity
    // the region does not. Keep the regions whose outer shell contains
    // a point of the cavity, which lies inside a region wholly or not at
    // all since the shells do not meet; a reading that is neither inside
    // nor outside refuses rather than guesses.
    let probe = shell_probe(topo, hole)?;
    // With touching results allowed, a probe that may lie on or near any
    // region's shell is not read: the classifier is not reliable there
    // (it reads a box's corner outside the box), and the cavity is read at
    // its own points instead. The caller then passes every region, not only
    // those whose boxes hold the cavity's.
    if crate::gfa::TouchingResults::active() {
        let reach = probe_reach(topo, hole)?;
        for &region in candidates.iter().chain(meeting) {
            if near_shell(topo, &region_faces[region], probe, reach)? {
                return Ok(HoleReading::OnShell(AlgoError::AssemblyFailed(
                    "cannot tell which growth region holds a closed shell: its probe lies on \
                     or near a region's shell"
                        .into(),
                )));
            }
        }
    }
    let mut containing = Vec::with_capacity(candidates.len());
    for &region in candidates {
        match region_reading(topo, region_solids[region], probe)? {
            Ok(true) => containing.push(region),
            Ok(false) => {}
            Err(on_shell) => return Ok(HoleReading::OnShell(on_shell)),
        }
    }
    // Several regions hold the cavity only when they nest (a lump in
    // another's void, the cavity in the lump). The one it belongs to is
    // the region every other holding region contains, read the same
    // way from a point of its outer shell. A box's size says nothing
    // about nesting: a cylinder's corner box can be smaller than the
    // cube inside its void, and the cube's cavity went to the cylinder.
    match containing.as_slice() {
        [] => Err(AlgoError::AssemblyFailed(
            "closed hole shell is not contained by any growth region".into(),
        )),
        [only] => Ok(HoleReading::Region(*only)),
        several if crate::gfa::TouchingResults::active() => {
            // Read only at points clear of the other region's shell: regions
            // can touch, and a vertex of one on the other's shell can read
            // either way.
            innermost_holder(topo, several, region_faces, region_solids)?
                .map(HoleReading::Region)
                .ok_or_else(|| {
                    AlgoError::AssemblyFailed(format!(
                        "closed hole shell lies in {} growth regions whose nesting is not \
                         one chain",
                        several.len()
                    ))
                })
        }
        several => {
            let mut innermost = Vec::new();
            for &inner in several {
                let probe = shell_probe(topo, &region_faces[inner])?;
                let mut inside_all = true;
                for &outer in several {
                    if outer != inner && !region_contains(topo, region_solids[outer], probe)? {
                        inside_all = false;
                        break;
                    }
                }
                if inside_all {
                    innermost.push(inner);
                }
            }
            let [inner] = innermost.as_slice() else {
                return Err(AlgoError::AssemblyFailed(format!(
                    "closed hole shell lies in {} growth regions whose nesting is not \
                     one chain",
                    several.len()
                )));
            };
            Ok(HoleReading::Region(*inner))
        }
    }
}

/// The one candidate region that holds a cavity touching a growth shell,
/// read only with touching results allowed (see
/// [`crate::gfa::TouchingResults`]) once [`hole_region`]'s probe point fell
/// on a region's shell, or `None` when the reading does not decide.
///
/// The cavity's shell meets no region's shell except where they touch, so
/// it lies wholly inside or wholly outside each region, and its own points
/// read inside, or on the shell where they touch. Each region is read at
/// the cavity's sample points (every vertex, points along every edge of
/// every face, and the builder's interior sample of every face):
///
/// - a sample point read on the region's shell, or not shown clear of it by
///   [`probe_reach`] (by [`shell_clearance`]: the classifier is not
///   reliable on a shell, and reads a box's corner outside the box), may be
///   a point where the cavity touches the shell, and decides nothing;
/// - any other sample point read outside rules the region out: the cavity
///   is not in its material (a point the classifier cannot read leaves the
///   cavity unplaced);
/// - a region at whose every sample point the reading is on its shell is
///   not read at all, and the cavity is left unplaced;
/// - at a sample point read strictly inside, both points a step either way
///   along the face's normal (one in the cavity's void, one in the material
///   round it) must read inside too, at every step from `1e-4` of the
///   cavity's diagonal halved down to four linear tolerances, once they
///   read inside at one: a step longer than the material round the cavity
///   can cross it (into another region's material through a slot), but a
///   step shorter than it cannot, so the readings must settle on inside and
///   stay there for at least the three shortest steps. Anything else leaves
///   the cavity unplaced.
///
/// The cavity is placed in the one candidate that holds it this way, or,
/// when several do, in the one every other holds ([`innermost_holder`]);
/// none, or holders that do not nest in one chain, leave it unplaced, and
/// the result is refused.
fn touching_hole_region(
    topo: &Topology,
    hole: &[FaceId],
    candidates: &[usize],
    region_faces: &[Vec<FaceId>],
    region_solids: &[SolidId],
) -> Result<Option<usize>, AlgoError> {
    /// Fractions of each edge's domain the cavity is read at.
    const FRACTIONS: [f64; 3] = [0.25, 0.5, 0.75];
    /// The most halvings of the longest step.
    const HALVINGS: i32 = 16;
    /// How many of the shortest steps must read inside on both sides.
    const SETTLED: usize = 3;
    let tolerance = remus_math::tolerance::Tolerance::default();
    let (lo, hi) = shell_bounds(topo, hole)?;
    let diagonal = (0..3)
        .map(|axis| (hi[axis] - lo[axis]).powi(2))
        .sum::<f64>()
        .sqrt();
    let longest = 1e-4 * diagonal;
    let shortest = 4.0 * tolerance.linear;
    let steps: Vec<f64> = (0..=HALVINGS)
        .map(|halving| longest * 0.5f64.powi(halving))
        .take_while(|&step| step >= shortest)
        .collect();
    if !longest.is_finite() || steps.len() < SETTLED {
        return Ok(None);
    }
    let finite = |p: Point3| p.x().is_finite() && p.y().is_finite() && p.z().is_finite();
    // The cavity's sample points, each with the unit normal of a face it
    // lies on where one is read (vertices carry none).
    let mut samples: Vec<(Point3, Option<Vec3>)> = Vec::new();
    for &face_id in hole {
        let face = topo.face(face_id)?;
        // A point inside the face, as the builder samples faces to classify
        // them: a cavity can touch the shell all along its edges (a
        // cylinder inscribed in a block's square, tangent to its sides along
        // the seam and at the quarter points of its rims), so its edges
        // alone can read nothing. A face the sampler cannot place a point
        // in adds none.
        if let Ok(point) = super::sample_face_interior(topo, face_id, tolerance) {
            let normal = match face.surface() {
                FaceSurface::Plane { normal, .. } => Some(*normal),
                surface => surface
                    .project_point(point)
                    .map(|(u, v)| surface.normal(u, v)),
            };
            samples.push((point, normal.and_then(|normal| normal.normalize().ok())));
        }
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            for oriented in topo.wire(wire_id)?.edges() {
                let edge = topo.edge(oriented.edge())?;
                let start = topo.vertex(edge.start())?.point();
                let end = topo.vertex(edge.end())?.point();
                samples.push((start, None));
                samples.push((end, None));
                // An edge without an authoritative range gives no reading:
                // the cavity is left unplaced, and the result refused.
                let Ok((t0, t1)) = crate::pave_filler::helpers::authoritative_edge_domain(
                    edge,
                    oriented.edge(),
                    "touching cavity probe",
                ) else {
                    return Ok(None);
                };
                for fraction in FRACTIONS {
                    let point = edge.curve().evaluate_with_endpoints(
                        (t1 - t0).mul_add(fraction, t0),
                        start,
                        end,
                    );
                    let normal = match face.surface() {
                        FaceSurface::Plane { normal, .. } => Some(*normal),
                        surface => surface
                            .project_point(point)
                            .map(|(u, v)| surface.normal(u, v)),
                    };
                    samples.push((point, normal.and_then(|normal| normal.normalize().ok())));
                }
            }
        }
    }
    if samples.iter().any(|&(point, _)| !finite(point)) {
        return Ok(None);
    }
    // Inside, outside, on the shell (`Some(None)`), or no reading (`None`).
    let read = |region: usize, point: Point3| -> Option<Option<bool>> {
        match crate::classifier::classify_point_with_tolerance(
            topo,
            region_solids[region],
            point,
            tolerance,
        ) {
            Ok(super::face_class::FaceClass::Inside) => Some(Some(true)),
            Ok(super::face_class::FaceClass::Outside) => Some(Some(false)),
            Ok(_) => Some(None),
            Err(_) => None,
        }
    };
    let reach = probe_reach(topo, hole)?;
    let mut holders = Vec::new();
    'regions: for &region in candidates {
        let mut inside = Vec::new();
        let mut on_shell = 0usize;
        for &(point, normal) in &samples {
            let Some(reading) = read(region, point) else {
                return Ok(None);
            };
            // On the shell, where the cavity touches it: read on it, or
            // read either way but within `reach` of it.
            let Some(side) = reading else {
                on_shell += 1;
                continue;
            };
            if near_shell(topo, &region_faces[region], point, reach)? {
                on_shell += 1;
            } else if side {
                inside.push((point, normal));
            } else {
                // A point of the cavity clear of the region's shell and
                // outside it: the cavity is not in its material.
                continue 'regions;
            }
        }
        if inside.is_empty() {
            // Every point on the shell: no reading of which side the cavity
            // lies on.
            if on_shell > 0 {
                return Ok(None);
            }
            continue;
        }
        for &(point, normal) in &inside {
            let Some(normal) = normal else {
                continue;
            };
            let mut settled_at = None;
            for (index, &step) in steps.iter().enumerate() {
                let (one, other) = (point + normal * step, point - normal * step);
                let both = finite(one)
                    && finite(other)
                    && read(region, one) == Some(Some(true))
                    && read(region, other) == Some(Some(true));
                if both {
                    settled_at.get_or_insert(index);
                } else if settled_at.is_some() {
                    // Inside at a longer step, not at a shorter one.
                    return Ok(None);
                }
            }
            match settled_at {
                Some(index) if steps.len() - index >= SETTLED => {}
                _ => return Ok(None),
            }
        }
        holders.push(region);
    }
    match holders.as_slice() {
        [] => Ok(None),
        [only] => Ok(Some(*only)),
        several => innermost_holder(topo, several, region_faces, region_solids),
    }
}

/// The growth region a closed cavity shell `hole` belongs to, among the
/// regions `region_faces` (with their boxes and their solids of the outer
/// shell alone), read by [`hole_region`] and, where its probe point falls on
/// a region's shell with touching results allowed, by
/// [`touching_hole_region`].
///
/// # Errors
///
/// [`AlgoError::AssemblyFailed`] when no one region can be shown to hold it.
fn place_hole(
    topo: &Topology,
    hole: &[FaceId],
    region_faces: &[Vec<FaceId>],
    region_bounds: &[([f64; 3], [f64; 3])],
    region_solids: &[SolidId],
) -> Result<usize, AlgoError> {
    let hole_bounds = shell_bounds(topo, hole)?;
    let candidates: Vec<usize> = region_bounds
        .iter()
        .enumerate()
        .filter(|(_, bounds)| bounds_enclose(**bounds, hole_bounds))
        .map(|(index, _)| index)
        .collect();
    let meeting: Vec<usize> = region_bounds
        .iter()
        .enumerate()
        .filter(|(_, bounds)| bounds_meet(**bounds, hole_bounds))
        .map(|(index, _)| index)
        .collect();
    // With touching results allowed every region is read: a box is only a
    // pre-filter, and one taken from a shell's vertices can miss a curved
    // region's extent, or a touching cavity's box reach past its region's
    // by rounding.
    let (candidates, meeting) = if crate::gfa::TouchingResults::active() {
        let every: Vec<usize> = (0..region_faces.len()).collect();
        (every.clone(), every)
    } else {
        (candidates, meeting)
    };
    Ok(
        match hole_region(
            topo,
            hole,
            &candidates,
            &meeting,
            region_faces,
            region_solids,
        )? {
            HoleReading::Region(region) => region,
            // A cavity touching its region's shell can put the one point
            // read above on or near that shell. With touching results allowed
            // it is read again at its own points clear of each shell and beside
            // them (`touching_hole_region`) in every region; a reading that
            // still does not decide refuses as before. Any other failure to
            // place it refuses.
            HoleReading::OnShell(error) => {
                if !crate::gfa::TouchingResults::active() {
                    return Err(error);
                }
                let region =
                    touching_hole_region(topo, hole, &meeting, region_faces, region_solids)?
                        .ok_or(error)?;
                crate::gfa::TouchingResults::note_relaxed();
                region
            }
        },
    )
}

fn bounds_meet(a: ([f64; 3], [f64; 3]), b: ([f64; 3], [f64; 3])) -> bool {
    (0..3).all(|axis| a.0[axis] <= b.1[axis] + MERGE_TOL && b.0[axis] <= a.1[axis] + MERGE_TOL)
}

fn bounds_enclose(outer: ([f64; 3], [f64; 3]), inner: ([f64; 3], [f64; 3])) -> bool {
    (0..3).all(|axis| {
        outer.0[axis] <= inner.0[axis] + MERGE_TOL && outer.1[axis] + MERGE_TOL >= inner.1[axis]
    })
}

/// Assemble each disconnected outward shell as one solid and attach every
/// cavity shell to the innermost growth region that contains it.
///
/// Bounding boxes only pre-filter the candidates. Containment, of the cavity
/// in a region and of one region in another, is read by the point
/// classifier from a point of the inner shell; a reading that is neither
/// inside nor outside, or holding regions that do not nest in one chain,
/// fail closed rather than put a cavity in an arbitrary region.
fn assemble_regions(
    topo: &mut Topology,
    growth_shells: Vec<Vec<FaceId>>,
    hole_shells: Vec<Vec<FaceId>>,
    face_source: &DetHashMap<FaceId, Option<FaceId>>,
) -> Result<Vec<SolidId>, AlgoError> {
    let all_faces: Vec<FaceId> = growth_shells
        .iter()
        .chain(hole_shells.iter())
        .flatten()
        .copied()
        .collect();
    for &fid in &all_faces {
        normalize_face_wires(topo, fid);
    }
    if std::env::var("BK_FACES").is_ok_and(|v| v == "3") {
        dump_face_wires(topo, &all_faces, "FACES step09-normalize");
    }

    // Largest-volume region first preserves the historical primary-solid order
    // and gives callers a deterministic compatibility choice.
    let mut growth_order: Vec<(usize, f64)> = growth_shells
        .iter()
        .enumerate()
        .map(|(i, s)| (i, signed_volume_of_shell(topo, s)))
        .collect();
    growth_order.compact_sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    let mut region_faces = Vec::with_capacity(growth_shells.len());
    for (position, &(index, _)) in growth_order.iter().enumerate() {
        let faces = &growth_shells[index];
        if position == 0 || shell_is_closed(topo, faces) {
            region_faces.push(faces.clone());
        } else if faces.len() >= 4 {
            // An OPEN growth shell of real size is not a fragmentation
            // sliver — it is a genuine solid lump whose selection left
            // unpaired junction edges. Silently discarding it deletes its
            // whole volume from a watertight-looking result (the lite
            // fused-foot: 72 faces, ~2700 units^3, invisible to every
            // edge-pairing gate). Fail the analytic assembly instead so the
            // boolean falls back to the volume-correct mesh path. Note the
            // OUTER shell is never subjected to this test, so which lump
            // dodges it historically depended on volume-ordering luck.
            log_open_growth_shell(topo, faces, &all_faces, face_source);
            return Err(AlgoError::AssemblyFailed(format!(
                "open growth shell with {} faces would be dropped; aborting analytic assembly",
                faces.len()
            )));
        } else {
            crate::gfa::note_discarded_fragment();
            log::debug!(
                "BuilderSolid: dropping open {}-face growth sliver",
                faces.len()
            );
        }
    }

    // Each region as a solid of its outer shell alone, so a cavity can be
    // placed by what contains it; its cavities are added once placed.
    let mut region_solids = Vec::with_capacity(region_faces.len());
    for faces in &region_faces {
        let outer_shell = Shell::new(faces.clone())
            .map_err(|error| AlgoError::AssemblyFailed(format!("outer shell: {error}")))?;
        let outer = topo.add_shell(outer_shell);
        region_solids.push(topo.add_solid(Solid::new(outer, Vec::new())));
    }
    // A region's box has to hold all of it, or a cavity in it is never read
    // against it: a ball reaches past every vertex it has.
    let region_bounds = region_solids
        .iter()
        .zip(&region_faces)
        .map(|(&solid, faces)| {
            crate::classifier::compute_solid_bbox(topo, solid).map_or_else(
                |_| shell_bounds(topo, faces),
                |bounds| Ok((bounds.min.0, bounds.max.0)),
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut assigned_holes: Vec<Vec<Vec<FaceId>>> = vec![Vec::new(); region_faces.len()];

    // Genuine hole shells (negative signed volume) become inner shells. Same
    // closed-shell requirement as growth regions above: a cavity
    // boundary must be watertight in itself. A residual selection fragment
    // (e.g. a lone coincident-wall duplicate face) is open, and keeping it
    // as an "inner shell" over-shares its edges against a region shell.
    for hole in &hole_shells {
        if !shell_is_closed(topo, hole) {
            if hole.len() >= 4 {
                log_open_growth_shell(topo, hole, &all_faces, face_source);
                // Same fail-safe as the growth side: a sizeable open "hole"
                // is a mis-signed or mis-selected LUMP, not a cavity sliver —
                // silently discarding it deletes real material or cavity
                // boundary from a watertight-looking result.
                return Err(AlgoError::AssemblyFailed(format!(
                    "open hole shell with {} faces would be dropped; aborting analytic assembly",
                    hole.len()
                )));
            }
            crate::gfa::note_discarded_fragment();
            log::debug!(
                "BuilderSolid: dropping open {}-face hole-shell fragment",
                hole.len()
            );
            continue;
        }
        let region = place_hole(topo, hole, &region_faces, &region_bounds, &region_solids)?;
        assigned_holes[region].push(hole.clone());
    }

    if std::env::var("BK_FACES").is_ok_and(|v| v == "3") {
        let flat: Vec<FaceId> = region_faces.iter().flatten().copied().collect();
        dump_face_wires(topo, &flat, "FACES step10-regions");
    }
    for (&solid, holes) in region_solids.iter().zip(assigned_holes) {
        for hole in holes {
            let shell = Shell::new(hole)
                .map_err(|error| AlgoError::AssemblyFailed(format!("inner shell: {error}")))?;
            let inner = topo.add_shell(shell);
            topo.solid_mut(solid)?.add_inner_shell(inner);
        }
    }
    let solids = region_solids;

    log::debug!(
        "BuilderSolid: assembled {} region(s) with {} faces",
        solids.len(),
        growth_shells
            .iter()
            .chain(hole_shells.iter())
            .map(Vec::len)
            .sum::<usize>()
    );

    Ok(solids)
}

/// Preserve the pre-cellular single-solid ABI by explicitly folding region
/// shells into one outer shell. New callers should keep the region vector and
/// expose it as a Compound instead.
fn fold_regions_for_compatibility(
    topo: &mut Topology,
    regions: &[SolidId],
) -> Result<SolidId, AlgoError> {
    let Some(&only) = regions.first() else {
        return Err(AlgoError::AssemblyFailed("no regions assembled".into()));
    };
    if regions.len() == 1 {
        return Ok(only);
    }

    let mut outer_faces = Vec::new();
    let mut inner_shells = Vec::new();
    for &region in regions {
        let solid = topo.solid(region)?;
        outer_faces.extend_from_slice(topo.shell(solid.outer_shell())?.faces());
        inner_shells.extend_from_slice(solid.inner_shells());
    }
    let outer = Shell::new(outer_faces)
        .map_err(|error| AlgoError::AssemblyFailed(format!("compatibility shell: {error}")))?;
    let outer = topo.add_shell(outer);
    Ok(topo.add_solid(Solid::new(outer, inner_shells)))
}

// ── Edge Merging ─────────────────────────────────────────────────────

/// Quantized 3D position key for edge endpoint matching.
type QPos = (i64, i64, i64);

/// Quantized position pair (canonical order: min first). Alias for [`VPair`].
type QPosEdge = VPair;

/// Quantize a 3D point to integer coordinates at tolerance resolution.
fn quantize_point(p: Point3, tol: f64) -> QPos {
    let scale = 1.0 / tol;
    (
        (p.x() * scale).round() as i64,
        (p.y() * scale).round() as i64,
        (p.z() * scale).round() as i64,
    )
}

/// Edge data for duplicate detection.
struct EdgeEntry {
    edge_id: remus_topology::edge::EdgeId,
    face_idx: usize,
    qpair: QPosEdge,
}

/// Uniform spatial hash over a set of points, for broad-phase "which points
/// lie near this segment" queries.
///
/// [`split_edges_at_collinear_vertices`] otherwise tests every vertex against
/// every Line edge — O(V·E), which on a body grown by many sequential booleans
/// (a honeycomb wall) dominates the boolean. A point can only be an interior
/// cut of a segment if it lies within `snap` of that segment, so bucketing
/// points by cell and probing only the cells a segment's AABB spans yields the
/// identical candidate set with O(V + Σ cells-per-segment) work.
struct PointGrid {
    inv_cell: f64,
    buckets: DetHashMap<(i64, i64, i64), Vec<usize>>,
}

impl PointGrid {
    /// Build a grid over `points`, choosing a cell size so the total bucket
    /// count stays ~O(N): the cube root of the AABB volume per point, but never
    /// smaller than `min_cell` (the query band) so a segment never has to walk
    /// an unbounded number of cells.
    fn new(points: &[Point3], min_cell: f64) -> Self {
        let cell = Self::choose_cell(points, min_cell);
        let inv_cell = 1.0 / cell;
        let mut buckets: DetHashMap<(i64, i64, i64), Vec<usize>> = DetHashMap::default();
        for (i, p) in points.iter().enumerate() {
            buckets
                .entry(Self::cell_of(*p, inv_cell))
                .or_default()
                .push(i);
        }
        Self { inv_cell, buckets }
    }

    fn choose_cell(points: &[Point3], min_cell: f64) -> f64 {
        let Some(bb) = remus_math::aabb::Aabb3::try_from_points(points.iter().copied()) else {
            return min_cell.max(1.0);
        };
        let ext = bb.max - bb.min;
        let (dx, dy, dz) = (ext.x().abs(), ext.y().abs(), ext.z().abs());
        // Largest non-degenerate extent sets the scale; aim for ~N cells along
        // it so the grid is roughly N cells total across the populated region.
        let span = dx.max(dy).max(dz);
        #[allow(clippy::cast_precision_loss)]
        let n = points.len().max(1) as f64;
        let target = span / n.cbrt().max(1.0);
        target.max(min_cell).max(f64::MIN_POSITIVE)
    }

    fn cell_of(p: Point3, inv_cell: f64) -> (i64, i64, i64) {
        (
            (p.x() * inv_cell).floor() as i64,
            (p.y() * inv_cell).floor() as i64,
            (p.z() * inv_cell).floor() as i64,
        )
    }

    /// Indices of points whose cell lies within the segment `[a, b]`'s AABB,
    /// inflated by `band` (so every point within `band` of the segment is
    /// included). Conservative: returns a superset of the truly-near points;
    /// the caller still applies the exact distance test.
    fn segment_candidates(&self, a: Point3, b: Point3, band: f64) -> Vec<usize> {
        let lo = Point3::new(a.x().min(b.x()), a.y().min(b.y()), a.z().min(b.z()));
        let hi = Point3::new(a.x().max(b.x()), a.y().max(b.y()), a.z().max(b.z()));
        self.box_candidates(lo, hi, band)
    }

    /// Indices of points whose cell lies within the AABB `[lo, hi]` inflated by
    /// `band`. The geometric primitive behind [`Self::segment_candidates`]; a
    /// caller with a curved edge passes the edge's own sampled AABB so the
    /// query covers the arc's bulge, not just its chord. Returns a superset of
    /// the truly-near points (exact test still applies downstream).
    fn box_candidates(&self, lo: Point3, hi: Point3, band: f64) -> Vec<usize> {
        let lo = Point3::new(lo.x() - band, lo.y() - band, lo.z() - band);
        let hi = Point3::new(hi.x() + band, hi.y() + band, hi.z() + band);
        let (clo, chi) = (
            Self::cell_of(lo, self.inv_cell),
            Self::cell_of(hi, self.inv_cell),
        );
        // Guard against a pathological cell range (a tiny cell size paired with
        // a long edge): iterating every empty cell would defeat the speedup.
        // Iterating the populated buckets directly is still a superset and
        // bounded by the point count, so correctness is preserved.
        let cells = chi
            .0
            .saturating_sub(clo.0)
            .saturating_add(1)
            .saturating_mul(chi.1.saturating_sub(clo.1).saturating_add(1))
            .saturating_mul(chi.2.saturating_sub(clo.2).saturating_add(1));
        let bucket_budget = i64::try_from(self.buckets.len())
            .unwrap_or(i64::MAX)
            .saturating_mul(4);
        let mut out = Vec::new();
        if cells > bucket_budget {
            for (&(cx, cy, cz), list) in &self.buckets {
                if cx >= clo.0
                    && cx <= chi.0
                    && cy >= clo.1
                    && cy <= chi.1
                    && cz >= clo.2
                    && cz <= chi.2
                {
                    out.extend_from_slice(list);
                }
            }
            return out;
        }
        for cx in clo.0..=chi.0 {
            for cy in clo.1..=chi.1 {
                for cz in clo.2..=chi.2 {
                    if let Some(list) = self.buckets.get(&(cx, cy, cz)) {
                        out.extend_from_slice(list);
                    }
                }
            }
        }
        out
    }
}

/// Rebuild faces whose wires contain zero-length Line edges (quantized
/// start == end), dropping those edges. Closed curved edges (full circles)
/// legitimately have coincident endpoints and are kept.
fn remove_zero_length_edges(topo: &mut Topology, face_ids: &mut [FaceId]) -> Result<(), AlgoError> {
    use remus_topology::edge::{EdgeCurve, EdgeId};

    for fid in face_ids.iter_mut() {
        let (surface, is_reversed, outer_oes, inner_oes_list, has_zero) = {
            let face = topo.face(*fid)?;
            let surface = face.surface().clone();
            let is_reversed = face.is_reversed();
            let collect = |wid| -> Result<Vec<(EdgeId, bool, bool)>, AlgoError> {
                let mut out = Vec::new();
                let wire = topo.wire(wid)?;
                for oe in wire.edges() {
                    let edge = topo.edge(oe.edge())?;
                    let zero = matches!(edge.curve(), EdgeCurve::Line) && {
                        let sp = topo.vertex(edge.start())?.point();
                        let ep = topo.vertex(edge.end())?.point();
                        quantize_point(sp, MERGE_TOL) == quantize_point(ep, MERGE_TOL)
                    };
                    out.push((oe.edge(), oe.is_forward(), zero));
                }
                Ok(out)
            };
            let outer_oes = collect(face.outer_wire())?;
            let inner_wids = face.inner_wires().to_vec();
            let mut inner_oes_list = Vec::new();
            for iw in inner_wids {
                inner_oes_list.push(collect(iw)?);
            }
            let has_zero = outer_oes
                .iter()
                .chain(inner_oes_list.iter().flatten())
                .any(|&(_, _, z)| z);
            (surface, is_reversed, outer_oes, inner_oes_list, has_zero)
        };
        if !has_zero {
            continue;
        }

        let strip = |oes: &[(EdgeId, bool, bool)]| -> Vec<OrientedEdge> {
            oes.iter()
                .filter(|&&(_, _, z)| !z)
                .map(|&(eid, fwd, _)| OrientedEdge::new(eid, fwd))
                .collect()
        };
        let new_outer = strip(&outer_oes);
        if !is_rebuildable_loop(topo, &new_outer) {
            continue;
        }
        let Ok(new_outer_wire) = remus_topology::wire::Wire::new(new_outer, true) else {
            continue;
        };
        let new_outer_id = topo.add_wire(new_outer_wire);
        let mut new_inner_ids = Vec::new();
        for inner_oes in &inner_oes_list {
            let kept = strip(inner_oes);
            if is_rebuildable_loop(topo, &kept)
                && let Ok(w) = remus_topology::wire::Wire::new(kept, true)
            {
                new_inner_ids.push(topo.add_wire(w));
            }
        }
        let mut new_face = Face::new(new_outer_id, new_inner_ids, surface);
        if is_reversed {
            new_face.set_reversed(true);
        }
        *fid = topo.add_face(new_face);
    }
    Ok(())
}

/// Whether a stripped edge list can form a valid closed wire loop. Two or
/// more edges always qualify. A single edge qualifies only when it is itself
/// closed (e.g. a circular hole is one closed-circle edge) — start vertex
/// equals end vertex, or the curve is inherently closed (Circle/Ellipse).
/// Genuinely degenerate single-Line leftovers are rejected.
fn is_rebuildable_loop(topo: &Topology, oes: &[OrientedEdge]) -> bool {
    use remus_topology::edge::EdgeCurve;

    match oes {
        [] => false,
        [single] => {
            let Ok(edge) = topo.edge(single.edge()) else {
                return false;
            };
            edge.is_closed() || matches!(edge.curve(), EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_))
        }
        _ => true,
    }
}

/// Whether a face's outer wire is an all-Line loop with fewer than 3
/// distinct vertex positions (zero enclosed area).
fn is_degenerate_line_sliver(topo: &Topology, fid: FaceId) -> bool {
    use remus_topology::edge::EdgeCurve;

    let Ok(face) = topo.face(fid) else {
        return false;
    };
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    let mut positions: DetHashSet<QPos> = DetHashSet::default();
    for oe in wire.edges() {
        let Ok(edge) = topo.edge(oe.edge()) else {
            return false;
        };
        if !matches!(edge.curve(), EdgeCurve::Line) {
            return false;
        }
        for vid in [edge.start(), edge.end()] {
            let Ok(v) = topo.vertex(vid) else {
                return false;
            };
            positions.insert(quantize_point(v.point(), MERGE_TOL));
            if positions.len() >= 3 {
                return false;
            }
        }
    }
    true
}

/// Weld vertices on the selected faces that are coincident within the snap
/// tolerance onto a single canonical vertex, then rebuild any touched wire.
///
/// Quantization-based merging (`merge_duplicate_edges`) keys on `MERGE_TOL`
/// cells, so two vertices a few ULPs apart but within `MERGE_TOL`
/// land in different cells and are never recognized as the same point. This
/// pass clusters by actual distance (a coarse spatial hash bounds the
/// neighbour search) so coincident-but-displaced intersection vertices share
/// one entity. An edge whose once-distinct endpoints weld together is dropped
/// — a zero-length line, or an arc that must not be re-created with
/// `start == end` (the kernel reads that as a full circle); a genuinely closed
/// input arc is preserved. Clustering is deterministic: vertices are processed
/// in `VertexId` order and each non-canonical vertex maps to the lowest-index
/// canonical vertex within `snap`. The pass is O(V log V) and runs on every
/// `build_solid`, but returns early without rebuilding when nothing welds.
fn weld_coincident_vertices(
    topo: &mut Topology,
    face_ids: &mut [FaceId],
    lineage: &mut super::split_types::EdgeLineageLog,
) -> Result<(), AlgoError> {
    use remus_topology::edge::{EdgeCurve, EdgeId};
    use remus_topology::vertex::VertexId;

    // Keep the historical assembly allowance at NURBS surface/curve vertices.
    // Analytic-only contacts use the actual merge tolerance so a resolved
    // rim-to-wall gap cannot collapse onto a different carrier.
    let snap = crate::section_tolerance::ASSEMBLY_WELD;

    // Collect distinct vertices (id + position) referenced by the faces.
    let mut seen: DetHashSet<VertexId> = DetHashSet::default();
    let mut verts: Vec<(VertexId, Point3)> = Vec::new();
    let mut nurbs_vertices = DetHashSet::default();
    for &fid in face_ids.iter() {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid)?.edges() {
                let edge = topo.edge(oe.edge())?;
                for vid in [edge.start(), edge.end()] {
                    if matches!(face.surface(), FaceSurface::Nurbs(_))
                        || matches!(edge.curve(), EdgeCurve::NurbsCurve(_))
                    {
                        nurbs_vertices.insert(vid);
                    }
                    if seen.insert(vid) {
                        verts.push((vid, topo.vertex(vid)?.point()));
                    }
                }
            }
        }
    }
    // Deterministic clustering order.
    // hot: n up to 2,200, ~1M n*log2(n) work in one criterion --test + native perf pass.
    #[allow(clippy::disallowed_methods)]
    verts.sort_by_key(|(vid, _)| vid.index());

    // Coarse spatial hash at snap resolution maps a cell to canonical
    // vertices already chosen there; a candidate only needs to probe its own
    // and the 26 neighbouring cells to find a canonical within `snap`.
    let cell = |p: Point3| -> (i64, i64, i64) {
        let s = 1.0 / snap;
        (
            (p.x() * s).floor() as i64,
            (p.y() * s).floor() as i64,
            (p.z() * s).floor() as i64,
        )
    };
    let mut buckets: DetHashMap<(i64, i64, i64), Vec<(VertexId, Point3)>> = DetHashMap::default();
    let mut weld: DetHashMap<VertexId, VertexId> = DetHashMap::default();
    for &(vid, p) in &verts {
        let c = cell(p);
        // Pick the lowest-index canonical within `snap` across the 27 cells,
        // not merely the first one probed, so the choice is independent of cell
        // iteration order. Canonicals are added in `VertexId` order, so any
        // match already has a lower index than `vid`.
        let mut canonical: Option<VertexId> = None;
        for dz in -1..=1 {
            for dy in -1..=1 {
                for dx in -1..=1 {
                    let nc = (c.0 + dx, c.1 + dy, c.2 + dz);
                    if let Some(list) = buckets.get(&nc) {
                        for &(cid, cp) in list {
                            let allowance =
                                if nurbs_vertices.contains(&vid) || nurbs_vertices.contains(&cid) {
                                    snap
                                } else {
                                    MERGE_TOL
                                };
                            if (cp - p).length() <= allowance
                                && canonical.is_none_or(|b| cid.index() < b.index())
                            {
                                canonical = Some(cid);
                            }
                        }
                    }
                }
            }
        }
        match canonical {
            Some(cid) => {
                weld.insert(vid, cid);
            }
            None => {
                buckets.entry(c).or_default().push((vid, p));
            }
        }
    }

    if weld.is_empty() {
        return Ok(());
    }
    // BK_WELD=1 dumps the vertex weld map for diagnosing splits that break
    // band wires (a seam vertex welded onto a rim vertex fragments the seam).
    if std::env::var("BK_WELD").is_ok() {
        let mut rows: Vec<(usize, usize, Point3, Point3)> = Vec::new();
        for (vid, cid) in &weld {
            if let (Ok(v), Ok(c)) = (topo.vertex(*vid), topo.vertex(*cid)) {
                rows.push((vid.index(), cid.index(), v.point(), c.point()));
            }
        }
        rows.compact_sort_by_key(|(vid, cid, _, _)| (*vid, *cid));
        for (vid, cid, vp, cp) in rows {
            log::debug!(
                "WELD Id({vid}) -> Id({cid}) ({:.4},{:.4},{:.4}) -> ({:.4},{:.4},{:.4})",
                vp.x(),
                vp.y(),
                vp.z(),
                cp.x(),
                cp.y(),
                cp.z()
            );
        }
    }
    let resolve = |vid: VertexId| -> VertexId { weld.get(&vid).copied().unwrap_or(vid) };

    // Cache rewritten edges so a shared EdgeId is rebuilt once and stays shared.
    let mut edge_remap: DetHashMap<EdgeId, Option<EdgeId>> = DetHashMap::default();
    for fid in face_ids.iter_mut() {
        let (surface, is_reversed, outer_oes, inner_oes_list) = {
            let face = topo.face(*fid)?;
            let surface = face.surface().clone();
            let is_reversed = face.is_reversed();
            let collect = |wid| -> Result<Vec<(EdgeId, bool)>, AlgoError> {
                Ok(topo
                    .wire(wid)?
                    .edges()
                    .iter()
                    .map(|oe| (oe.edge(), oe.is_forward()))
                    .collect())
            };
            let outer_oes = collect(face.outer_wire())?;
            let mut inner_oes_list = Vec::new();
            for &iw in face.inner_wires() {
                inner_oes_list.push(collect(iw)?);
            }
            (surface, is_reversed, outer_oes, inner_oes_list)
        };

        let touched = outer_oes
            .iter()
            .chain(inner_oes_list.iter().flatten())
            .any(|(eid, _)| {
                topo.edge(*eid)
                    .is_ok_and(|e| weld.contains_key(&e.start()) || weld.contains_key(&e.end()))
            });
        if !touched {
            continue;
        }

        // Rebuild one edge under welding: returns the (possibly cached) new
        // EdgeId, or None when the edge collapses to a point.
        let mut rebuild_edge =
            |topo: &mut Topology, eid: EdgeId| -> Result<Option<EdgeId>, AlgoError> {
                if let Some(&cached) = edge_remap.get(&eid) {
                    return Ok(cached);
                }
                let edge = topo.edge(eid)?;
                let curve = edge.curve().clone();
                let (ov0, ov1) = (edge.start(), edge.end());
                let nv0 = resolve(ov0);
                let nv1 = resolve(ov1);
                // Drop an edge that welding collapsed to a point: a zero-length
                // line, or a once-distinct arc whose endpoints merged (it must
                // NOT be re-created with start == end, which this kernel reads
                // as a full circle). A genuinely closed input arc (ov0 == ov1,
                // e.g. a full circle) is preserved; a zero-length line is always
                // dropped.
                let collapsed = nv0 == nv1 && (ov0 != ov1 || matches!(curve, EdgeCurve::Line));
                let result = if collapsed {
                    None
                } else if nv0 == ov0 && nv1 == ov1 {
                    Some(eid)
                } else {
                    // Welding only substitutes coincident vertices; the curve
                    // and its parameterization are unchanged, so the trim
                    // stays valid on the rebuilt edge.
                    let mut welded = edge.clone();
                    welded.set_start(nv0);
                    welded.set_end(nv1);
                    let new_eid = topo.add_edge(welded);
                    // Construction lineage: the welded edge IS the source
                    // edge with coincident vertices substituted (Issue 12
                    // assembly-rebuild records).
                    lineage.rewrites.insert(new_eid.index(), eid.index());
                    Some(new_eid)
                };
                edge_remap.insert(eid, result);
                Ok(result)
            };

        let mut rebuild_wire =
            |topo: &mut Topology, oes: &[(EdgeId, bool)]| -> Result<Vec<OrientedEdge>, AlgoError> {
                let mut out = Vec::with_capacity(oes.len());
                for &(eid, fwd) in oes {
                    if let Some(new_eid) = rebuild_edge(topo, eid)? {
                        out.push(OrientedEdge::new(new_eid, fwd));
                    }
                }
                Ok(out)
            };

        let new_outer = rebuild_wire(topo, &outer_oes)?;
        if !is_rebuildable_loop(topo, &new_outer) {
            continue;
        }
        let Ok(new_outer_wire) = remus_topology::wire::Wire::new(new_outer, true) else {
            continue;
        };
        let new_outer_id = topo.add_wire(new_outer_wire);
        let mut new_inner_ids = Vec::new();
        for inner_oes in &inner_oes_list {
            let kept = rebuild_wire(topo, inner_oes)?;
            if is_rebuildable_loop(topo, &kept)
                && let Ok(w) = remus_topology::wire::Wire::new(kept, true)
            {
                new_inner_ids.push(topo.add_wire(w));
            }
        }
        let mut new_face = Face::new(new_outer_id, new_inner_ids, surface);
        if is_reversed {
            new_face.set_reversed(true);
        }
        *fid = topo.add_face(new_face);
    }

    Ok(())
}

/// Split Line edges at intermediate collinear vertices from the global
/// vertex set of the selected faces.
///
/// Splitting is driven purely by vertex position, so geometrically
/// coincident edges on different faces always receive identical
/// partitions; the sub-edge entities are created once per `EdgeId`, so
/// faces sharing an edge keep sharing its sub-edges.
#[allow(clippy::too_many_lines)]
fn split_edges_at_collinear_vertices(
    topo: &mut Topology,
    face_ids: &mut [FaceId],
    lineage: &mut super::split_types::EdgeLineageLog,
) -> Result<(), AlgoError> {
    use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
    use remus_topology::vertex::VertexId;

    let tol = MERGE_TOL;
    let snap = tol * 10.0;

    // Canonical vertex per quantized position, and unique Line edges.
    let mut vert_at: DetHashMap<QPos, (VertexId, Point3)> = DetHashMap::default();
    let mut line_edges: Vec<(EdgeId, VertexId, VertexId, Point3, Point3)> = Vec::new();
    let mut seen_edges: DetHashSet<EdgeId> = DetHashSet::default();

    // A boundary used TWICE by ONE face and by nothing else is a SEAM — the
    // generator a periodic face was cut open along. Refining a seam buys
    // nothing: there is no second face whose partition it has to match. And it
    // COSTS, because the splitting vertex is already in the global vertex set,
    // so the split adds an edge with no vertex to pay for it and the solid's
    // Euler characteristic comes out ODD — which the acceptance gate reads as
    // malformed and falls the whole boolean back to mesh.
    //
    // That bites whenever a cut's seam meridian shares a half-plane with the
    // face's own. A shaft cross-drilled on axis is exactly that: the bore's
    // breakout rim crosses the shaft's seam, and the rim's vertex there splits
    // it.
    //
    // Keyed by POSITION pair, not edge id: a face's two traversals of its seam
    // are still separate edge entities at this stage — they only become one in
    // `merge_duplicate_edges` below — so an id-keyed test would never see them
    // as a pair.
    let mut seam_pairs: DetHashMap<QPosEdge, Vec<usize>> = DetHashMap::default();
    for (fi, &fid) in face_ids.iter().enumerate() {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid)?.edges() {
                let e = topo.edge(oe.edge())?;
                let qs = quantize_point(topo.vertex(e.start())?.point(), tol);
                let qe = quantize_point(topo.vertex(e.end())?.point(), tol);
                seam_pairs
                    .entry(if qs <= qe { (qs, qe) } else { (qe, qs) })
                    .or_default()
                    .push(fi);
            }
        }
    }
    let is_seam = |sp: Point3, ep: Point3| -> bool {
        let (qs, qe) = (quantize_point(sp, tol), quantize_point(ep, tol));
        seam_pairs
            .get(&if qs <= qe { (qs, qe) } else { (qe, qs) })
            .is_some_and(|u| u.len() == 2 && u[0] == u[1])
    };

    for &fid in face_ids.iter() {
        let face = topo.face(fid)?;
        let wids: Vec<WireId> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();
        for wid in wids {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                let (sv, ev) = (edge.start(), edge.end());
                let is_line = matches!(edge.curve(), EdgeCurve::Line);
                let sp = topo.vertex(sv)?.point();
                let ep = topo.vertex(ev)?.point();
                vert_at.entry(quantize_point(sp, tol)).or_insert((sv, sp));
                vert_at.entry(quantize_point(ep, tol)).or_insert((ev, ep));
                if is_line && !is_seam(sp, ep) && seen_edges.insert(oe.edge()) {
                    line_edges.push((oe.edge(), sv, ev, sp, ep));
                }
            }
        }
    }

    // Deterministic order for sub-edge allocation.
    // hot: n up to 4,600, ~1.4M n*log2(n) work in one criterion --test + native perf pass.
    #[allow(clippy::disallowed_methods)]
    line_edges.sort_by_key(|(eid, ..)| eid.index());

    // Index the candidate vertices and bucket them spatially. The cut test
    // below only accepts a vertex within `snap` of the segment, so probing
    // just the grid cells the segment's AABB spans yields the same candidate
    // set as the former full scan of `vert_at`, but in O(near) per edge.
    let verts: Vec<(VertexId, Point3)> = vert_at.values().copied().collect();
    let positions: Vec<Point3> = verts.iter().map(|&(_, p)| p).collect();
    let grid = PointGrid::new(&positions, snap);

    let mut replacements: DetHashMap<EdgeId, Vec<OrientedEdge>> = DetHashMap::default();
    for (eid, sv, ev, sp, ep) in line_edges {
        let dir = ep - sp;
        let len2 = dir.dot(dir);
        if len2 < snap * snap {
            continue;
        }
        let mut cuts: Vec<(f64, VertexId)> = Vec::new();
        for ci in grid.segment_candidates(sp, ep, snap) {
            let (vid, p) = verts[ci];
            if (p - sp).length() < tol || (p - ep).length() < tol {
                continue;
            }
            let t = (p - sp).dot(dir) / len2;
            if !(0.0..=1.0).contains(&t) {
                continue;
            }
            let foot = sp + dir * t;
            // A wider search band must not bend a straight carrier across a
            // resolved gap and attach a separate hole to its outer boundary.
            if (p - foot).length() > tol {
                continue;
            }
            cuts.push((t, vid));
        }
        if cuts.is_empty() {
            continue;
        }
        // `cuts` is gathered by iterating grid buckets (a HashMap), so the `vid`
        // tiebreak makes this a total order — without it, cuts at equal `t` keep
        // nondeterministic hash order and sub-edge IDs drift.
        cuts.compact_sort_by(|a, b| {
            a.0.total_cmp(&b.0)
                .then_with(|| a.1.index().cmp(&b.1.index()))
        });

        let mut chain: Vec<VertexId> = Vec::with_capacity(cuts.len() + 2);
        chain.push(sv);
        chain.extend(cuts.iter().map(|&(_, vid)| vid));
        chain.push(ev);
        let mut subs = Vec::with_capacity(chain.len() - 1);
        for w in chain.windows(2) {
            let sub_eid = topo.add_edge(Edge::new(w[0], w[1], EdgeCurve::Line));
            // Construction lineage: each piece is the parent line split at
            // a collinear vertex (Issue 12 assembly-rebuild records).
            lineage.rewrites.insert(sub_eid.index(), eid.index());
            subs.push(OrientedEdge::new(sub_eid, true));
        }
        replacements.insert(eid, subs);
    }

    if replacements.is_empty() {
        return Ok(());
    }
    let split_count = replacements.len();

    // Rebuild faces whose wires reference a split edge.
    for fid in face_ids.iter_mut() {
        let (surface, is_reversed, outer_oes, inner_oes_list) = {
            let face = topo.face(*fid)?;
            let surface = face.surface().clone();
            let is_reversed = face.is_reversed();
            let outer_oes: Vec<(EdgeId, bool)> = topo
                .wire(face.outer_wire())?
                .edges()
                .iter()
                .map(|oe| (oe.edge(), oe.is_forward()))
                .collect();
            let mut inner_oes_list = Vec::new();
            for &iw in face.inner_wires() {
                inner_oes_list.push(
                    topo.wire(iw)?
                        .edges()
                        .iter()
                        .map(|oe| (oe.edge(), oe.is_forward()))
                        .collect::<Vec<(EdgeId, bool)>>(),
                );
            }
            (surface, is_reversed, outer_oes, inner_oes_list)
        };

        let touched = outer_oes
            .iter()
            .chain(inner_oes_list.iter().flatten())
            .any(|(eid, _)| replacements.contains_key(eid));
        if !touched {
            continue;
        }

        let expand = |oes: &[(EdgeId, bool)]| -> Vec<OrientedEdge> {
            let mut out = Vec::with_capacity(oes.len());
            for &(eid, fwd) in oes {
                if let Some(subs) = replacements.get(&eid) {
                    if fwd {
                        out.extend(subs.iter().copied());
                    } else {
                        out.extend(
                            subs.iter()
                                .rev()
                                .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward())),
                        );
                    }
                } else {
                    out.push(OrientedEdge::new(eid, fwd));
                }
            }
            out
        };

        let Ok(new_outer) = remus_topology::wire::Wire::new(expand(&outer_oes), true) else {
            continue;
        };
        let new_outer_id = topo.add_wire(new_outer);
        let mut new_inner_ids = Vec::new();
        for inner_oes in &inner_oes_list {
            if let Ok(w) = remus_topology::wire::Wire::new(expand(inner_oes), true) {
                new_inner_ids.push(topo.add_wire(w));
            }
        }

        let mut new_face = Face::new(new_outer_id, new_inner_ids, surface);
        if is_reversed {
            new_face.set_reversed(true);
        }
        *fid = topo.add_face(new_face);
    }

    log::debug!("split_edges_at_collinear_vertices: split {split_count} edges");

    Ok(())
}

/// Whether two analytic conics describe the same untrimmed carrier curve.
/// Parameter direction and seam phase are irrelevant; only the geometric
/// support is compared.
/// Whether two NURBS edge curves are one curve: shared storage, or equal
/// degree, knots, weights and control points.
fn nurbs_share_support(a: &EdgeCurve, b: &EdgeCurve) -> bool {
    let (EdgeCurve::NurbsCurve(a), EdgeCurve::NurbsCurve(b)) = (a, b) else {
        return false;
    };
    let (pa, pb) = (a.control_points(), b.control_points());
    if pa.len() != pb.len() {
        return false;
    }
    std::ptr::eq(pa.as_ptr(), pb.as_ptr())
        || (a.degree() == b.degree()
            && a.knots() == b.knots()
            && a.weights() == b.weights()
            && pa.iter().zip(pb).all(|(p, q)| p == q))
}

fn conics_share_support(a: &EdgeCurve, b: &EdgeCurve, tol: f64) -> bool {
    match (a, b) {
        (EdgeCurve::Circle(a), EdgeCurve::Circle(b)) => {
            (a.center() - b.center()).length() <= tol
                && (a.radius() - b.radius()).abs() <= tol
                && a.normal().cross(b.normal()).length() <= 1e-9
        }
        (EdgeCurve::Ellipse(a), EdgeCurve::Ellipse(b)) => {
            if (a.center() - b.center()).length() > tol
                || (a.semi_major() - b.semi_major()).abs() > tol
                || (a.semi_minor() - b.semi_minor()).abs() > tol
                || a.normal().cross(b.normal()).length() > 1e-9
            {
                return false;
            }
            if (a.semi_major() - a.semi_minor()).abs() <= tol {
                return true;
            }
            let a_major = a.evaluate(0.0) - a.center();
            let b_major = b.evaluate(0.0) - b.center();
            a_major
                .normalize()
                .ok()
                .zip(b_major.normalize().ok())
                .is_some_and(|(ua, ub)| ua.cross(ub).length() <= 1e-9)
        }
        (
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_),
            _,
        )
        | (
            _,
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_),
        )
        | (EdgeCurve::Circle(_), EdgeCurve::Ellipse(_))
        | (EdgeCurve::Ellipse(_), EdgeCurve::Circle(_)) => false,
    }
}

/// Whether a circle and an ellipse (in either order) are one curve: the same
/// centre, plane and radius within `tol`, so the ellipse is a circle written
/// as an ellipse.
fn circle_is_ellipse(a: &EdgeCurve, b: &EdgeCurve, tol: f64) -> bool {
    let ((EdgeCurve::Circle(circle), EdgeCurve::Ellipse(ellipse))
    | (EdgeCurve::Ellipse(ellipse), EdgeCurve::Circle(circle))) = (a, b)
    else {
        return false;
    };
    // Align the unoriented planes. The chord between the unit normals
    // times the radius bounds the displacement under that rotation.
    // Charge translation, rotation and radius change to one length budget.
    let n = circle.normal();
    let m = ellipse.normal();
    let chord = if n.dot(m) < 0.0 { n + m } else { n - m };
    let radius_error = (ellipse.semi_major() - circle.radius())
        .abs()
        .max((ellipse.semi_minor() - circle.radius()).abs());
    n.cross(m).length() <= 1e-9
        && (circle.center() - ellipse.center()).length()
            + circle.radius() * chord.x().hypot(chord.y()).hypot(chord.z())
            + radius_error
            <= tol
}

/// Where the NURBS arc refinement places vertex `p` on an edge with
/// endpoints `(sp, ep)` and trim start and length `(t0, span)`: the closest of
/// the `samples` (taken at `span / (samples.len() - 1)` steps), refined by a
/// 40-step ternary search on the neighbouring steps, as `(fraction,
/// parameter)` when that point lies within `snap` of `p`.
fn nurbs_cut_at(
    curve: &EdgeCurve,
    (sp, ep): (Point3, Point3),
    (t0, span): (f64, f64),
    samples: &[Point3],
    p: Point3,
    snap: f64,
) -> Option<(f64, f64)> {
    let n_samples = samples.len().saturating_sub(1);
    let mut best_k = 0;
    let mut best = f64::MAX;
    for (k, q) in samples.iter().enumerate() {
        let d = (*q - p).length();
        if d < best {
            best = d;
            best_k = k;
        }
    }
    let mut lo = best_k.saturating_sub(1) as f64 / n_samples as f64;
    let mut hi = (best_k + 1).min(n_samples) as f64 / n_samples as f64;
    for _ in 0..40 {
        let m1 = lo + (hi - lo) / 3.0;
        let m2 = hi - (hi - lo) / 3.0;
        let d1 = (curve.evaluate_with_endpoints(span.mul_add(m1, t0), sp, ep) - p).length();
        let d2 = (curve.evaluate_with_endpoints(span.mul_add(m2, t0), sp, ep) - p).length();
        if d1 < d2 {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    let fraction = 0.5 * (lo + hi);
    let parameter = span.mul_add(fraction, t0);
    if (curve.evaluate_with_endpoints(parameter, sp, ep) - p).length() > snap {
        return None;
    }
    Some((fraction, parameter))
}

/// Boxes that hold every point `NurbsCurve::evaluate` returns at a finite
/// parameter, one per non-empty knot span.
///
/// Evaluation clamps the parameter into `[knots[p], knots[n]]` and evaluates
/// on one non-empty span containing it (an end parameter falls into the
/// first or last span), as the average of that span's `p + 1` control points
/// under non-negative basis values times positive weights. The point lies in
/// their box up to rounding of a few ulps of the largest coordinate, which the
/// `1e-12` relative growth covers. Refuses a non-finite or non-positive
/// weight, a non-finite knot or control point, a decreasing knot vector, an
/// empty first or last span, or inconsistent lengths.
fn nurbs_span_boxes(curve: &remus_math::nurbs::curve::NurbsCurve) -> Option<Vec<(Point3, Point3)>> {
    let (p, points, weights, knots) = (
        curve.degree(),
        curve.control_points(),
        curve.weights(),
        curve.knots(),
    );
    let n = points.len();
    let finite = |q: &Point3| q.x().is_finite() && q.y().is_finite() && q.z().is_finite();
    if p == 0
        || n <= p
        || knots.len() != n + p + 1
        || weights.len() != n
        || !knots.iter().all(|k| k.is_finite())
        || !knots.windows(2).all(|pair| pair[0] <= pair[1])
        || knots[p] >= knots[p + 1]
        || knots[n - 1] >= knots[n]
        || !weights.iter().all(|&w| w.is_finite() && w > 0.0)
        || !points.iter().all(finite)
    {
        return None;
    }
    let mut boxes = Vec::with_capacity(n - p);
    for k in p..n {
        if knots[k] >= knots[k + 1] {
            continue;
        }
        let span = &points[k - p..=k];
        let (mut lo, mut hi) = (span[0], span[0]);
        for q in span {
            lo = Point3::new(lo.x().min(q.x()), lo.y().min(q.y()), lo.z().min(q.z()));
            hi = Point3::new(hi.x().max(q.x()), hi.y().max(q.y()), hi.z().max(q.z()));
        }
        let scale = [lo.x(), lo.y(), lo.z(), hi.x(), hi.y(), hi.z()]
            .iter()
            .fold(1.0_f64, |m, c| m.max(c.abs()));
        let grow = Vec3::new(1.0, 1.0, 1.0) * (1e-12 * scale);
        boxes.push((lo - grow, hi + grow));
    }
    Some(boxes)
}

/// Which vertices the NURBS arc refinement in
/// [`split_arc_edges_at_collinear_vertices`] may skip on one edge: only ones
/// its search ([`nurbs_cut_at`]) would reject.
struct ArcRefineSkip(Option<Vec<(Point3, Point3)>>);

impl ArcRefineSkip {
    /// The skip test for `curve` trimmed to `(t0, t1)`. Only a NURBS edge
    /// with a finite trim gets span boxes: that keeps every searched
    /// parameter finite, so the boxes cover every point the search evaluates.
    /// Any other edge skips nothing.
    fn new(curve: &EdgeCurve, (t0, t1): (f64, f64)) -> Self {
        let span = t1 - t0;
        Self(
            if let EdgeCurve::NurbsCurve(nurbs) = curve
                && t0.is_finite()
                && t1.is_finite()
                && span.is_finite()
            {
                nurbs_span_boxes(nurbs)
            } else {
                None
            },
        )
    }

    /// Whether the search would reject `p` for a cut within `snap`: farther
    /// than `2 snap` from every span box, `p` is farther than `snap` from
    /// every point the search can evaluate.
    fn skips(&self, p: Point3, snap: f64) -> bool {
        self.0
            .as_ref()
            .is_some_and(|boxes| boxes.iter().all(|aabb| box_distance(p, aabb) > 2.0 * snap))
    }
}

/// Distance from `p` to the box `(lo, hi)`; zero inside, and zero for a NaN
/// coordinate, which keeps such a point.
fn box_distance(p: Point3, (lo, hi): &(Point3, Point3)) -> f64 {
    let gap = |c: f64, l: f64, h: f64| (l - c).max(c - h).max(0.0);
    let (dx, dy, dz) = (
        gap(p.x(), lo.x(), hi.x()),
        gap(p.y(), lo.y(), hi.y()),
        gap(p.z(), lo.z(), hi.z()),
    );
    dz.mul_add(dz, dx.mul_add(dx, dy * dy)).sqrt()
}

/// Split Circle/Ellipse arc edges at interior vertices that lie ON the arc.
///
/// The arc analogue of [`split_edges_at_collinear_vertices`]. Two operands can
/// partition the same coincident curved rim differently: one solid's rounded
/// corner arrives as a single quarter-arc, the other's as two eighth-arcs
/// meeting at a 45° seam vertex (the gridfinity 3×3 stacking-lip fuse, where
/// the body corner is split at the diagonal seam but the lip corner is whole).
/// Refining each arc against the global vertex set so both sides carry the same
/// intermediate vertices lets [`merge_duplicate_edges`] unify the shared rim and
/// closes the otherwise-free corner boundary.
///
/// A child arc reuses its parent's `EdgeCurve::Circle`/`Ellipse` geometry with
/// the new endpoints; the edge's trimmed span is derived from its endpoints
/// (see [`remus_topology::edge::EdgeCurve::domain_with_endpoints`]), so no
/// geometry needs re-fitting. Full (closed) circles are skipped — they have no
/// interior to split and re-anchoring them is the section builder's job.
fn split_arc_edges_at_collinear_vertices(
    topo: &mut Topology,
    face_ids: &mut [FaceId],
    lineage: &mut super::split_types::EdgeLineageLog,
) -> Result<(), AlgoError> {
    use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
    use remus_topology::vertex::VertexId;

    struct ArcEdge {
        edge_id: EdgeId,
        start_vertex: VertexId,
        end_vertex: VertexId,
        start: Point3,
        end: Point3,
        curve: EdgeCurve,
        trim: Option<(f64, f64)>,
    }

    let tol = MERGE_TOL;
    let snap = tol * 10.0;

    // Canonical vertex per quantized position, and unique arc edges.
    let mut vert_at: DetHashMap<QPos, (VertexId, Point3)> = DetHashMap::default();
    // Curve supports incident at each vertex. An ambiguous open major arc may
    // only be refined at vertices that already partition the same geometric
    // conic; an arbitrary selected-face vertex on the carrier curve is not
    // evidence that the edge follows the long endpoint span.
    let mut curve_support_at: DetHashMap<QPos, Vec<EdgeCurve>> = DetHashMap::default();
    let mut arc_edges: Vec<ArcEdge> = Vec::new();
    let mut seen_edges: DetHashSet<EdgeId> = DetHashSet::default();

    for &fid in face_ids.iter() {
        let face = topo.face(fid)?;
        let wids: Vec<WireId> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();
        for wid in wids {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                let (sv, ev) = (edge.start(), edge.end());
                let sp = topo.vertex(sv)?.point();
                let ep = topo.vertex(ev)?.point();
                vert_at.entry(quantize_point(sp, tol)).or_insert((sv, sp));
                vert_at.entry(quantize_point(ep, tol)).or_insert((ev, ep));
                let is_refinable = matches!(
                    edge.curve(),
                    EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) | EdgeCurve::NurbsCurve(_)
                );
                if is_refinable {
                    curve_support_at
                        .entry(quantize_point(sp, tol))
                        .or_default()
                        .push(edge.curve().clone());
                    curve_support_at
                        .entry(quantize_point(ep, tol))
                        .or_default()
                        .push(edge.curve().clone());
                }
                if is_refinable && seen_edges.insert(oe.edge()) {
                    arc_edges.push(ArcEdge {
                        edge_id: oe.edge(),
                        start_vertex: sv,
                        end_vertex: ev,
                        start: sp,
                        end: ep,
                        curve: edge.curve().clone(),
                        trim: edge.trim(),
                    });
                }
            }
        }
    }

    // Deterministic order for sub-edge allocation.
    arc_edges.compact_sort_by_key(|edge| edge.edge_id.index());

    // Spatially index the candidate vertices: a vertex can only split an arc if
    // it lies within `snap` of it, so probing the grid cells the arc's AABB
    // spans yields the same candidate set as scanning all of `vert_at` — but in
    // O(near) per arc rather than O(V·E). The arc's AABB is bounded by its
    // endpoints inflated by its sagitta (it can bulge past the chord by up to
    // the radius), so the band is the radius scale; the grid query is
    // conservative and the exact on-arc test below still runs per candidate.
    let verts: Vec<(VertexId, Point3)> = vert_at.values().copied().collect();
    let positions: Vec<Point3> = verts.iter().map(|&(_, p)| p).collect();
    let grid = PointGrid::new(&positions, snap);

    let mut replacements: DetHashMap<EdgeId, Vec<OrientedEdge>> = DetHashMap::default();
    for ArcEdge {
        edge_id: eid,
        start_vertex: sv,
        end_vertex: ev,
        start: sp,
        end: ep,
        curve,
        trim,
    } in arc_edges
    {
        // A closed (full) circle/ellipse CAN be refined — at global vertices
        // that lie on it. The mate side of a full rim is typically already
        // split at the crossing vertices (e.g. a pad bore poking through inset
        // walls), so matching its partition here is what lets the flood-fill
        // pair the shells. One interior cut leaves two halves sharing BOTH
        // endpoints; the duplicate merge below keeps such conic halves apart
        // by their midpoints. A single cut is still taken only where another
        // arc of the same conic ends (a coaxial tube whose rim seam sits at
        // another angle splits its rim there), never at a stray vertex that
        // merely touches the circle.
        let is_closed = (ep - sp).length() < snap;
        // `snap` is a LINEAR tolerance (model units); the span / branch tests
        // below are in the curve's ANGULAR domain (radians). Convert via the
        // curve's radius scale (arc length ≈ radius·angle) so the angular guard
        // is metrically equivalent to `snap`. A degenerate near-zero radius has
        // no meaningful interior to split, so leave the edge whole.
        //
        // Only circle/ellipse arcs reach here (NURBS edges took the
        // parameter-space branch above; Lines are filtered at collection);
        // the unreachable arms stay explicit per the exhaustive-match
        // convention so a future curve variant can't be silently skipped.
        // Open marched-NURBS sections (plane×cone conics and friends) are
        // refined in PARAMETER space: two faces sharing the curve can split
        // it at different points (the winding-chain seam anchoring splits
        // the cone side's copy at the seam apex; the wall side's copy stays
        // whole), and without this refinement their partitions desynchronize
        // into free-edge pairs. Sub-spans are endpoint-parameterized like
        // every other NURBS section piece.
        if matches!(&curve, EdgeCurve::NurbsCurve(_)) {
            // A closed section loop is refined like a closed conic: at two or
            // more vertices on it (a loop the torus chart splitter cut at
            // both crossings of a seam), or at one vertex where another edge
            // on the same curve ends (a loop crossing the seam once, whose
            // torus-side copy is one piece from that crossing round to it),
            // never at one stray vertex.
            let (t0, t1) = trim.ok_or_else(|| {
                AlgoError::AssemblyFailed(format!(
                    "arc refinement source edge {eid:?} lacks authoritative NURBS parameter range"
                ))
            })?;
            let span = t1 - t0;
            if span.abs() < 1e-12 {
                continue;
            }
            let n_samples = 32_usize;
            let samples: Vec<Point3> = (0..=n_samples)
                .map(|k| {
                    let t = span.mul_add(k as f64 / n_samples as f64, t0);
                    curve.evaluate_with_endpoints(t, sp, ep)
                })
                .collect();
            let mut amin = sp;
            let mut amax = sp;
            for q in &samples {
                amin = Point3::new(
                    amin.x().min(q.x()),
                    amin.y().min(q.y()),
                    amin.z().min(q.z()),
                );
                amax = Point3::new(
                    amax.x().max(q.x()),
                    amax.y().max(q.y()),
                    amax.z().max(q.z()),
                );
            }
            let skip = ArcRefineSkip::new(&curve, (t0, t1));
            let mut cuts: Vec<(f64, f64, VertexId)> = Vec::new();
            let mut mate_cuts = 0usize;
            for ci in grid.box_candidates(amin, amax, snap * 2.0) {
                let (vid, p) = verts[ci];
                if (p - sp).length() < snap || (p - ep).length() < snap {
                    continue;
                }
                if skip.skips(p, snap) {
                    continue;
                }
                if let Some((fraction, parameter)) =
                    nurbs_cut_at(&curve, (sp, ep), (t0, span), &samples, p, snap)
                {
                    cuts.push((fraction, parameter, vid));
                    mate_cuts +=
                        usize::from(curve_support_at.get(&quantize_point(p, tol)).is_some_and(
                            |supports| supports.iter().any(|s| nurbs_share_support(&curve, s)),
                        ));
                }
            }
            cuts.compact_sort_by(|a, b| {
                a.0.total_cmp(&b.0)
                    .then_with(|| a.2.index().cmp(&b.2.index()))
            });
            cuts.dedup_by_key(|(_, _, vid)| *vid);
            if cuts.is_empty() || (is_closed && cuts.len() < 2 && mate_cuts == 0) {
                continue;
            }
            let mut chain: Vec<(f64, VertexId)> = Vec::with_capacity(cuts.len() + 2);
            chain.push((t0, sv));
            chain.extend(cuts.iter().map(|&(_, parameter, vid)| (parameter, vid)));
            chain.push((t1, ev));
            // A closed loop's start and end vertex coincide, so projecting
            // them cannot narrow a parent span: its pieces take the cut
            // parameters directly.
            let trim = if is_closed { None } else { trim };
            let mut subs = Vec::with_capacity(chain.len() - 1);
            for w in chain.windows(2) {
                let mut sub = Edge::new(w[0].1, w[1].1, curve.clone());
                // The split parameters are exact by construction; store the
                // sub-span so the domain never depends on re-projecting the
                // cut vertices back onto the shared curve (RFC 0002 St. 3).
                sub.set_trim(if let Some(parent) = trim {
                    super::split_types::sub_trim(
                        &curve,
                        parent,
                        topo.vertex(w[0].1)?.point(),
                        topo.vertex(w[1].1)?.point(),
                    )
                } else {
                    Some((w[0].0, w[1].0))
                });
                let sub_eid = topo.add_edge(sub);
                // Construction lineage: split piece of the parent edge.
                lineage.rewrites.insert(sub_eid.index(), eid.index());
                subs.push(OrientedEdge::new(sub_eid, true));
            }
            replacements.insert(eid, subs);
            continue;
        }
        let radius_scale = match &curve {
            EdgeCurve::Circle(c) => c.radius(),
            EdgeCurve::Ellipse(e) => e.semi_major(),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            // Unreachable: `gfa::reject_unsupported_curves` refuses these
            // curve types before the pipeline starts.
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => continue,
        };
        if radius_scale < snap {
            continue;
        }
        let angular_eps = snap / radius_scale;
        // The arc's CCW angular span [a0, a1] with a1 > a0. For a CLOSED edge
        // the endpoint-derived domain is the curve's intrinsic 0..TAU, but the
        // replacement chain below starts at the edge's seam vertex — anchor
        // the span at the seam's angle instead, or cuts sort in the intrinsic
        // frame and the sub-arcs overlap past one revolution (seam at pi with
        // cuts at pi/2 and 3pi/2 would sweep 4pi total).
        let (a0, a1, needs_mate_partition) = if is_closed {
            let seam = project_angle_on_curve(&curve, sp);
            (seam, seam + std::f64::consts::TAU, false)
        } else {
            let (start, end) = trim.ok_or_else(|| {
                AlgoError::AssemblyFailed(format!(
                    "arc refinement source edge {eid:?} lacks authoritative conic parameter range"
                ))
            })?;
            let raw = end - start;
            // `evaluate_with_endpoints` represents open conics by their
            // shorter endpoint arc, so a raw CCW span above PI is ambiguous.
            // It is treated as a major arc only when matching conic edges
            // already partition it; the candidate filter below refuses every
            // unrelated global vertex on the same carrier curve.
            (start, end, raw > std::f64::consts::PI)
        };
        let span = a1 - a0;
        if span.abs() < angular_eps {
            continue;
        }

        // The arc's true 3D AABB (it bulges past the chord), sampled along the
        // span, so the spatial query covers every vertex that could lie on it.
        let mut amin = sp;
        let mut amax = sp;
        let arc_samples = ARC_AABB_SAMPLES;
        for k in 0..=arc_samples {
            let f = f64::from(k) / f64::from(arc_samples);
            let a = a0 + (a1 - a0) * f;
            let q = curve.evaluate_with_endpoints(a, sp, ep);
            amin = Point3::new(
                amin.x().min(q.x()),
                amin.y().min(q.y()),
                amin.z().min(q.z()),
            );
            amax = Point3::new(
                amax.x().max(q.x()),
                amax.y().max(q.y()),
                amax.z().max(q.z()),
            );
        }
        // A sampled min/max can under-cover the arc's bulge between samples by up
        // to the sagitta of one angular step; inflate the query band by that bound
        // so the broad phase stays conservative (never prunes a real collinear cut).
        let step = (a1 - a0) / f64::from(arc_samples);
        let sagitta = radius_scale * (1.0 - (step * 0.5).cos());
        let band = snap + sagitta;

        let mut cuts: Vec<(f64, VertexId)> = Vec::new();
        let mut mate_cuts = 0_usize;
        for ci in grid.box_candidates(amin, amax, band) {
            let (vid, p) = verts[ci];
            // Skip the arc's own endpoints.
            if (p - sp).length() < snap || (p - ep).length() < snap {
                continue;
            }
            // The vertex must lie ON the arc: evaluating the curve at the
            // vertex's projected angle must reproduce the vertex position.
            // `evaluate_with_endpoints` takes the angle directly for arcs.
            let a = project_angle_on_curve(&curve, p);
            let on = curve.evaluate_with_endpoints(a, sp, ep);
            if (on - p).length() > snap {
                continue;
            }
            let has_mate_partition =
                curve_support_at
                    .get(&quantize_point(p, tol))
                    .is_some_and(|supports| {
                        supports
                            .iter()
                            .any(|support| conics_share_support(&curve, support, snap))
                    });
            if needs_mate_partition && !has_mate_partition {
                continue;
            }
            // Bring the angle strictly inside the trimmed span [a0, a1]. The
            // margin is angular (radians), so use `angular_eps`, not the linear
            // `snap`.
            let offset = if span >= 0.0 {
                (a - a0).rem_euclid(std::f64::consts::TAU)
            } else {
                -((a0 - a).rem_euclid(std::f64::consts::TAU))
            };
            let fraction = offset / span;
            let fraction_eps = angular_eps / span.abs();
            if !(fraction_eps..=1.0 - fraction_eps).contains(&fraction) {
                continue;
            }
            cuts.push((fraction, vid));
            mate_cuts += usize::from(has_mate_partition);
        }
        if cuts.is_empty() || (is_closed && cuts.len() < 2 && mate_cuts == 0) {
            continue;
        }
        // Total order: angle then vertex index (the `vert_at` HashMap iteration
        // is nondeterministic without the tiebreak).
        cuts.compact_sort_by(|a, b| {
            a.0.total_cmp(&b.0)
                .then_with(|| a.1.index().cmp(&b.1.index()))
        });
        cuts.dedup_by_key(|(_, vid)| *vid);

        let mut chain: Vec<(f64, VertexId)> = Vec::with_capacity(cuts.len() + 2);
        chain.push((a0, sv));
        chain.extend(cuts.iter().map(|&(f, vid)| (a0 + f * span, vid)));
        chain.push((a1, ev));
        let mut subs = Vec::with_capacity(chain.len() - 1);
        for w in chain.windows(2) {
            // Children share the parent arc's geometry, and each records its
            // exact angular sub-span so the domain never depends on
            // re-projecting the cut vertices (RFC 0002, Stage 3).
            let mut sub = Edge::new(w[0].1, w[1].1, curve.clone());
            sub.set_trim(if let Some(parent) = trim {
                super::split_types::sub_trim(
                    &curve,
                    parent,
                    topo.vertex(w[0].1)?.point(),
                    topo.vertex(w[1].1)?.point(),
                )
            } else {
                Some((w[0].0, w[1].0))
            });
            let sub_eid = topo.add_edge(sub);
            // Construction lineage: split piece of the parent arc.
            lineage.rewrites.insert(sub_eid.index(), eid.index());
            subs.push(OrientedEdge::new(sub_eid, true));
        }
        replacements.insert(eid, subs);
    }

    if replacements.is_empty() {
        return Ok(());
    }
    let split_count = replacements.len();

    // Rebuild faces whose wires reference a split arc.
    for fid in face_ids.iter_mut() {
        let (surface, is_reversed, outer_oes, inner_oes_list) = {
            let face = topo.face(*fid)?;
            let surface = face.surface().clone();
            let is_reversed = face.is_reversed();
            let outer_oes: Vec<(EdgeId, bool)> = topo
                .wire(face.outer_wire())?
                .edges()
                .iter()
                .map(|oe| (oe.edge(), oe.is_forward()))
                .collect();
            let mut inner_oes_list = Vec::new();
            for &iw in face.inner_wires() {
                inner_oes_list.push(
                    topo.wire(iw)?
                        .edges()
                        .iter()
                        .map(|oe| (oe.edge(), oe.is_forward()))
                        .collect::<Vec<(EdgeId, bool)>>(),
                );
            }
            (surface, is_reversed, outer_oes, inner_oes_list)
        };

        let touched = outer_oes
            .iter()
            .chain(inner_oes_list.iter().flatten())
            .any(|(eid, _)| replacements.contains_key(eid));
        if !touched {
            continue;
        }

        let expand = |oes: &[(EdgeId, bool)]| -> Vec<OrientedEdge> {
            let mut out = Vec::with_capacity(oes.len());
            for &(eid, fwd) in oes {
                if let Some(subs) = replacements.get(&eid) {
                    if fwd {
                        out.extend(subs.iter().copied());
                    } else {
                        out.extend(
                            subs.iter()
                                .rev()
                                .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward())),
                        );
                    }
                } else {
                    out.push(OrientedEdge::new(eid, fwd));
                }
            }
            out
        };

        let Ok(new_outer) = remus_topology::wire::Wire::new(expand(&outer_oes), true) else {
            continue;
        };
        let new_outer_id = topo.add_wire(new_outer);
        let mut new_inner_ids = Vec::new();
        for inner_oes in &inner_oes_list {
            if let Ok(w) = remus_topology::wire::Wire::new(expand(inner_oes), true) {
                new_inner_ids.push(topo.add_wire(w));
            }
        }

        let mut new_face = Face::new(new_outer_id, new_inner_ids, surface);
        if is_reversed {
            new_face.set_reversed(true);
        }
        *fid = topo.add_face(new_face);
    }

    log::debug!("split_arc_edges_at_collinear_vertices: split {split_count} arcs");

    Ok(())
}

/// Project a point onto a Circle/Ellipse `EdgeCurve`, returning the angle
/// parameter; returns `0.0` for non-arc curves (never called on them).
fn project_angle_on_curve(curve: &remus_topology::edge::EdgeCurve, p: Point3) -> f64 {
    use remus_topology::edge::EdgeCurve;
    match curve {
        EdgeCurve::Circle(c) => c.project(p),
        EdgeCurve::Ellipse(e) => e.project(p),
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => 0.0,
    }
}

/// Whether two coincident closed edges traverse their shared ring in opposite
/// directions, probed by curve tangents AT the shared seam vertex.
///
/// Coincident closed curves in one merge group share their seam position, so
/// opposite tangents there mean opposite traversal — regardless of carrier
/// type (Circle, Ellipse, NURBS) or parameterization. Each edge's tangent is
/// evaluated at the seam-vertex parameter on its OWN curve: analytic conics
/// project the seam point; NURBS edges project via the curve projector and
/// accept the foot only within the stored trim (a foot outside the trim is a
/// different branch, not the seam). Returns `None` when either tangent is
/// near-zero or the seam projection fails — the caller keeps no-flip.
///
/// The stored `forward` flag is NOT consulted: it describes the wire's use of
/// the edge, not the edge's intrinsic traversal, and both faces here may use
/// their copy forward while the carriers run opposite.
fn closed_pair_traversal_flipped(
    topo: &Topology,
    canonical: remus_topology::edge::EdgeId,
    dup: remus_topology::edge::EdgeId,
) -> Option<bool> {
    use remus_topology::edge::EdgeCurve;
    let canon_edge = topo.edge(canonical).ok()?;
    let dup_edge = topo.edge(dup).ok()?;
    // Shared seam position: the canonical edge's start vertex (start == end
    // for closed edges; the quantizer already put both edges in one group).
    let seam = topo.vertex(canon_edge.start()).ok()?.point();
    let tangent_at_seam = |edge: &remus_topology::edge::Edge| -> Option<Vec3> {
        match edge.curve() {
            EdgeCurve::Circle(c) => {
                let t = c.project(seam);
                if (c.evaluate(t) - seam).length() > 1e-6 {
                    return None;
                }
                Some(c.tangent(t))
            }
            EdgeCurve::Ellipse(e) => {
                let t = e.project(seam);
                if (e.evaluate(t) - seam).length() > 1e-6 {
                    return None;
                }
                Some(e.tangent(t))
            }
            EdgeCurve::NurbsCurve(n) => {
                let Ok((t0, t1)) = edge.strict_domain() else {
                    return None;
                };
                let proj =
                    remus_math::nurbs::projection::project_point_to_curve(n, seam, 1e-7).ok()?;
                if proj.parameter < t0.min(t1) || proj.parameter > t0.max(t1) {
                    return None;
                }
                if (proj.point - seam).length() > 1e-6 {
                    return None;
                }
                n.tangent(proj.parameter).ok()
            }
            EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => None,
        }
    };
    let a = tangent_at_seam(canon_edge)?;
    let b = tangent_at_seam(dup_edge)?;
    if a.length() < 1e-12 || b.length() < 1e-12 {
        return None;
    }
    Some(a.dot(b) < 0.0)
}

/// Project a closed fitted-NURBS ring's midpoint onto its section plane.
///
/// A plane×wall transverse section ring is carried as independently fitted
/// NURBS copies whose midpoints differ by the marcher's planarity wobble —
/// the midpoint cell in the adjacency key then splits one ring into two
/// identities. Sampling the ring itself (25 points) and fitting a plane
/// detects the section plane WITHOUT trusting any face: a genuine section
/// ring is planar to the fit error (~5e-5), and projecting the midpoint
/// onto that plane lands both copies in one cell. A non-planar ring keeps
/// its raw midpoint. Infallible by design — any failure returns the input.
#[allow(clippy::items_after_statements)]
fn planarize_closed_ring_midpoint(topo: &Topology, edge_id: EdgeId, midpoint: Point3) -> Point3 {
    let Ok(edge) = topo.edge(edge_id) else {
        return midpoint;
    };
    if edge.start() != edge.end() {
        return midpoint;
    }
    let EdgeCurve::NurbsCurve(_) = edge.curve() else {
        return midpoint;
    };
    let Ok((t0, t1)) = edge.strict_domain() else {
        return midpoint;
    };
    let Ok(start) = topo
        .vertex(edge.start())
        .map(remus_topology::vertex::Vertex::point)
    else {
        return midpoint;
    };
    let Ok(end) = topo
        .vertex(edge.end())
        .map(remus_topology::vertex::Vertex::point)
    else {
        return midpoint;
    };
    const N: usize = 25;
    let mut pts = Vec::with_capacity(N);
    for i in 0..N {
        #[allow(clippy::cast_precision_loss)]
        let t = t0 + (t1 - t0) * (i as f64) / (N as f64);
        pts.push(edge.curve().evaluate_with_endpoints(t, start, end));
    }
    // Fit a plane through the centroid: normal = smallest eigenvector of
    // the covariance via cross-product iteration (3 fixed-point steps from
    // the Newell normal — enough for a near-planar ring).
    let mut c = Vec3::new(0.0, 0.0, 0.0);
    for p in &pts {
        c += Vec3::new(p.x(), p.y(), p.z());
    }
    #[allow(clippy::cast_precision_loss)]
    let c = c * (1.0 / N as f64);
    let centroid = Point3::new(c.x(), c.y(), c.z());
    let mut normal = Vec3::new(0.0, 0.0, 0.0);
    for w in pts.windows(2) {
        let a = w[0] - centroid;
        let b = w[1] - centroid;
        normal += a.cross(b);
    }
    let Ok(n) = normal.normalize() else {
        return midpoint;
    };
    // Gate: every sample must hug the fitted plane within the fit-error
    // band (1e-4). A non-planar ring (freeform section) keeps its midpoint.
    if pts.iter().any(|p| {
        let signed = n.dot(*p - centroid);
        !signed.is_finite() || signed.abs() > 1e-4
    }) {
        return midpoint;
    }
    let signed = n.dot(midpoint - centroid);
    if !signed.is_finite() {
        return midpoint;
    }
    midpoint - n * signed
}

fn point_on_edge_branch(
    topo: &Topology,
    edge: &remus_topology::edge::Edge,
    point: Point3,
    tol: f64,
) -> Result<bool, AlgoError> {
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    let closest = match edge.curve() {
        EdgeCurve::Line => {
            let delta = end - start;
            let length_sq = delta.dot(delta);
            if length_sq == 0.0 {
                start
            } else {
                start + delta * ((point - start).dot(delta) / length_sq).clamp(0.0, 1.0)
            }
        }
        EdgeCurve::NurbsCurve(curve) => {
            let Ok((a, b)) = edge.strict_domain() else {
                return Ok(false);
            };
            let projection =
                remus_math::nurbs::projection::project_point_to_curve(curve, point, tol)?;
            if projection.parameter < a.min(b) || projection.parameter > a.max(b) {
                return Ok(false);
            }
            projection.point
        }
        EdgeCurve::Circle(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return Ok(false),
    };
    Ok((point - closest).length() <= tol)
}

/// Dump every face's wires (edge IDs + curve kinds + endpoints) under `label`.
///
/// Diagnostic for lost/shared-edge defects; gated by the caller on BK_FACES.
fn dump_face_wires(topo: &Topology, face_ids: &[FaceId], label: &str) {
    for &fid in face_ids {
        let Ok(face) = topo.face(fid) else {
            continue;
        };
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let Ok(wire) = topo.wire(wid) else {
                continue;
            };
            let mut parts = Vec::new();
            for oe in wire.edges() {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    continue;
                };
                let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                    continue;
                };
                let (sp, ep) = (sv.point(), ev.point());
                parts.push(format!(
                    "{:?}{} {} ({:.2},{:.2},{:.2})->({:.2},{:.2},{:.2})",
                    oe.edge(),
                    if oe.is_forward() { "+" } else { "-" },
                    edge.curve().type_tag(),
                    sp.x(),
                    sp.y(),
                    sp.z(),
                    ep.x(),
                    ep.y(),
                    ep.z()
                ));
            }
            log::debug!(
                "FACES {label} face={fid:?} wire={wid:?} [{}]",
                parts.join(" ")
            );
        }
    }
}

/// Whether an edge is a converted-wall rim arc: a NURBS curve whose control
/// polygon is planar-parallel to a coordinate plane and whose endpoints
/// coincide (closed rim) or nearly so. Structural gate for the wall-rim
/// merge fast path in [`merge_duplicate_edges`]: wall rims share the
/// `to_nurbs` carrier family and quantized endpoints, so same-qpair copies
/// ARE the same rim and merge directly without midpoint/branch checks (which
/// compare parameter-speed artefacts, not geometry).
fn is_wall_rim_edge(edge: &remus_topology::edge::Edge) -> bool {
    use remus_topology::edge::EdgeCurve;
    let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
        return false;
    };
    // Closed rim (start == end vertex): the band bottom/top circles.
    if edge.start() != edge.end() {
        return false;
    }
    // Carrier must look like a wall-chart arc: control points at (nearly)
    // constant v (one chart row direction). Sample-free check: the control
    // polygon's bounding box is thin in exactly one axis (the wall axis).
    let cps = curve.control_points();
    if cps.is_empty() {
        return false;
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in cps {
        lo[0] = lo[0].min(p.x());
        lo[1] = lo[1].min(p.y());
        lo[2] = lo[2].min(p.z());
        hi[0] = hi[0].max(p.x());
        hi[1] = hi[1].max(p.y());
        hi[2] = hi[2].max(p.z());
    }
    let ext = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    // A rim arc spans the wall diameter in two axes and is thin in the
    // axial one (fit wobble scale, not a chord scale). BK_WALLRIM=1 dumps
    // the extents per candidate edge.
    if std::env::var("BK_WALLRIM").is_ok() {
        log::debug!(
            "WALLRIM ncp={} ext=({:.2e},{:.2e},{:.2e})",
            cps.len(),
            ext[0],
            ext[1],
            ext[2]
        );
    }
    ext.iter().filter(|e| **e < 1e-4).count() == 1 && ext.iter().all(|e| e.is_finite())
}

/// Whether two curves take the same-kind unification path in
/// [`merge_duplicate_edges`]: identical carriers (line/line, circle/circle,
/// ellipse/ellipse, NURBS/NURBS) merge under the existing phase-1 rules.
/// Every other combination (chord/arc lenses, converted-rim twins,
/// mixed analytic pairs) defers to the phase-2 need-based merge.
fn same_merge_family(a: &EdgeCurve, b: &EdgeCurve) -> bool {
    matches!(
        (a, b),
        (EdgeCurve::Line, EdgeCurve::Line)
            | (EdgeCurve::Circle(_), EdgeCurve::Circle(_))
            | (EdgeCurve::Ellipse(_), EdgeCurve::Ellipse(_))
            | (EdgeCurve::NurbsCurve(_), EdgeCurve::NurbsCurve(_))
    )
}

/// A short rim split may already represent the same edge as a line
/// within the merge tolerance. Bound the distance point-for-point by
/// the endpoint error plus the linear interpolation remainder, using
/// the major radius as a bound on the second derivative of the arc.
fn arc_matches_line(
    topo: &Topology,
    line: &remus_topology::edge::Edge,
    arc: &remus_topology::edge::Edge,
) -> Result<bool, AlgoError> {
    let Ok((lo, hi)) = arc.strict_domain() else {
        return Ok(false);
    };
    let (radius, start, end) = match arc.curve() {
        EdgeCurve::Circle(c) => (c.radius(), c.evaluate(lo), c.evaluate(hi)),
        EdgeCurve::Ellipse(c) => (c.semi_major(), c.evaluate(lo), c.evaluate(hi)),
        EdgeCurve::Line
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_)
        | EdgeCurve::NurbsCurve(_) => return Ok(false),
    };
    let a = topo.vertex(line.start())?.point();
    let b = topo.vertex(line.end())?.point();
    let error = |p: Point3, q: Point3| (p - start).length().max((q - end).length());
    Ok(error(a, b).min(error(b, a)) + radius * (hi - lo).powi(2) / 8. <= MERGE_TOL)
}

/// How far a segment leaves a cone, on the nappe of its farther end.
///
/// The signed distance of a point `h` along the axis and `r` from it is
/// `r sin a - h cos a`. Along the segment `h` is linear and `r` convex, so the
/// distance is greatest at an end, and least there or at its one stationary
/// point.
fn segment_leaves_cone(cone: &ConicalSurface, a: Point3, b: Point3) -> f64 {
    let (sin, cos) = cone.half_angle().sin_cos();
    let [p, q] = [a, b].map(|end| end - cone.apex());
    let farther = if p.dot(p) >= q.dot(q) { p } else { q };
    let axis = cone.axis() * farther.dot(cone.axis()).signum();
    let radial = |w: Vec3| w - axis * w.dot(axis);
    let (start, step) = (radial(p), radial(q) - radial(p));
    let (low, rise) = (p.dot(axis), (q - p).dot(axis));
    let off = |t: f64| {
        (start + step * t)
            .length()
            .mul_add(sin, -(rise.mul_add(t, low) * cos))
    };
    let ends = [off(0.0), off(1.0)];
    let mut leaves = ends[0].abs().max(ends[1].abs());
    // `(square t + half) / r = slope`, where `r` has the stationary speed.
    let (square, half) = (step.dot(step), start.dot(step));
    let slope = rise * cos / sin;
    let room = square - slope * slope;
    if room > 0.0 {
        let clear = start.cross(step);
        let at = (slope * (clear.dot(clear) / room).sqrt() - half) / square;
        leaves = leaves.max(off(at.clamp(0.0, 1.0)).abs());
    }
    leaves
}

/// A bound on how far a whole conic `center + u cos t + v sin t` leaves a
/// cone, infinite for one that reaches the apex's height.
///
/// With `r` and `h` as in [`segment_leaves_cone`], `r^2 sin^2 a - h^2 cos^2 a`
/// is a trigonometric polynomial of degree two, bounded by its harmonics. It
/// is the distance times `r sin a + h cos a`, which is no less than the least
/// `h cos a`.
fn conic_leaves_cone(cone: &ConicalSurface, center: Point3, u: Vec3, v: Vec3) -> f64 {
    let (sin, cos) = cone.half_angle().sin_cos();
    let middle = center - cone.apex();
    let axis = cone.axis() * middle.dot(cone.axis()).signum();
    let least = middle.dot(axis) - u.dot(axis).hypot(v.dot(axis));
    if least <= 0.0 {
        return f64::INFINITY;
    }
    // The form `w . w sin^2 a - (w . axis)^2`, as `sin^2 a + cos^2 a = 1`.
    let form = |w: Vec3, z: Vec3| w.dot(z) * sin * sin - w.dot(axis) * z.dot(axis);
    let (uu, vv) = (form(u, u), form(v, v));
    let mean = form(middle, middle) + 0.5 * (uu + vv);
    let first = 2.0 * form(middle, u).hypot(form(middle, v));
    let second = (0.5 * (uu - vv)).hypot(form(u, v));
    (mean.abs() + first + second) / (least * cos)
}

/// A shared chord and an arc may have the same endpoints and no common
/// wire (the intervening lens was lost). Before substituting one for the
/// other, certify the replacement over its whole length on both faces.
fn fits_carrier(
    topo: &Topology,
    edge: &remus_topology::edge::Edge,
    surface: &FaceSurface,
) -> Result<bool, AlgoError> {
    let tol = edge.effective_tolerance(MERGE_TOL);
    let conic = |center: Point3, u: Vec3, v: Vec3| match surface {
        FaceSurface::Plane { normal, d } => {
            let offset = normal.dot(center - Point3::new(0., 0., 0.)) - d;
            offset.abs() + normal.dot(u).hypot(normal.dot(v)) <= tol
        }
        FaceSurface::Cylinder(c) => {
            // Project the two axes perpendicular to the ruling. The
            // squared radius about the projected centre has just a
            // constant and a double-angle harmonic. Bound the entire
            // conic, charging the centre offset by triangle inequality.
            let radial = |p: Vec3| p - c.axis() * p.dot(c.axis());
            let (a, b) = (radial(u), radial(v));
            let mean = 0.5 * (a.dot(a) + b.dot(b));
            let amplitude = (0.5 * (a.dot(a) - b.dot(b))).hypot(a.dot(b));
            let budget = tol - radial(center - c.origin()).length();
            (mean - amplitude).sqrt() >= c.radius() - budget
                && (mean + amplitude).sqrt() <= c.radius() + budget
        }
        FaceSurface::Cone(c) => conic_leaves_cone(c, center, u, v) <= tol,
        FaceSurface::Sphere(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => true,
    };
    Ok(match edge.curve() {
        EdgeCurve::Line => {
            let a = topo.vertex(edge.start())?.point();
            let b = topo.vertex(edge.end())?.point();
            match surface {
                FaceSurface::Plane { normal, d } => [a, b]
                    .iter()
                    .all(|&p| (normal.dot(p - Point3::new(0., 0., 0.)) - d).abs() <= tol),
                FaceSurface::Cylinder(c) => {
                    // The furthest point is an endpoint. The nearest is
                    // the foot on the projected segment, clamped to it.
                    let radial = |p: Vec3| p - c.axis() * p.dot(c.axis());
                    let (p, q) = (radial(a - c.origin()), radial(b - c.origin()));
                    let delta = q - p;
                    let t = if delta.dot(delta) > 0. {
                        (-p.dot(delta) / delta.dot(delta)).clamp(0., 1.)
                    } else {
                        0.
                    };
                    p.length().max(q.length()) <= c.radius() + tol
                        && (p + delta * t).length() >= c.radius() - tol
                }
                FaceSurface::Cone(c) => segment_leaves_cone(c, a, b) <= tol,
                FaceSurface::Sphere(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => true,
            }
        }
        EdgeCurve::Circle(c) => conic(c.center(), c.u_axis() * c.radius(), c.v_axis() * c.radius()),
        EdgeCurve::Ellipse(c) => conic(
            c.center(),
            c.u_axis() * c.semi_major(),
            c.v_axis() * c.semi_minor(),
        ),
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) | EdgeCurve::NurbsCurve(_) => true,
    })
}

/// Whether unifying `dup` into `canonical` in [`merge_duplicate_edges`]
/// must flip the duplicate's forward flag when rebuilding wires: true when
/// the duplicate's vertex order runs opposite to the canonical's. For open
/// edges the vertex order tells; for closed edges (start == end) both
/// quantized endpoints coincide, so endpoint order says nothing — but the
/// two curves can still be parameterized in opposite directions (two
/// operands' coincident rim circles wound about opposite normals). Compare
/// curve tangents at the shared seam vertex instead: coincident closed
/// curves in one group share their seam position, so opposite tangents there
/// mean opposite traversal.
fn merge_needs_flip(
    topo: &Topology,
    canonical: EdgeId,
    dup: EdgeId,
    tol: f64,
) -> Result<bool, AlgoError> {
    let canon_edge = topo.edge(canonical)?;
    let dup_edge = topo.edge(dup)?;
    let canon_qs = quantize_point(topo.vertex(canon_edge.start())?.point(), tol);
    let canon_qe = quantize_point(topo.vertex(canon_edge.end())?.point(), tol);
    let dup_qs = quantize_point(topo.vertex(dup_edge.start())?.point(), tol);
    let dup_qe = quantize_point(topo.vertex(dup_edge.end())?.point(), tol);
    let is_closed = canon_qs == canon_qe;
    if is_closed {
        Ok(match (canon_edge.curve(), dup_edge.curve()) {
            (EdgeCurve::Circle(a), EdgeCurve::Circle(b)) => a.normal().dot(b.normal()) < 0.0,
            (EdgeCurve::Ellipse(a), EdgeCurve::Ellipse(b)) => a.normal().dot(b.normal()) < 0.0,
            // Mixed analytic/free-form closed pairs (a converted wall's NURBS
            // ring vs the exact section circle from the FF substitution): no
            // shared parameterization, so compare curve tangents AT the
            // shared seam vertex instead. Coincident closed curves in one
            // group share their seam position, so opposite tangents there
            // mean opposite traversal. Tangent direction is meaningless for a
            // near-degenerate evaluation — decline the flip (keep no-flip)
            // when either tangent is near-zero.
            (
                EdgeCurve::Line
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_),
                _,
            )
            | (
                _,
                EdgeCurve::Line
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_),
            )
            | (EdgeCurve::Circle(_), EdgeCurve::Ellipse(_))
            | (EdgeCurve::Ellipse(_), EdgeCurve::Circle(_)) => {
                closed_pair_traversal_flipped(topo, canonical, dup).unwrap_or(false)
            }
        })
    } else {
        Ok(dup_qs == canon_qe && dup_qe == canon_qs)
    }
}

/// Whether unifying `dup` into `canonical` in [`merge_duplicate_edges`]
/// would collapse any selected face's wire loop to a single repeated edge.
///
/// The B68 destruction shape: a chord/arc lens co-bounding one wire (the
/// bottom segment patch `[chord, arc]`) becomes `[chord, chord]` — a
/// zero-area loop the spur step deletes — while the neighbor face keeps the
/// wrong curve. Refusing the pair preserves both curves. Unifications that
/// leave two or more distinct edges in every wire (lip-corner rims,
/// chord-discretized seams, tangent-pinch loops, which legitimately traverse
/// one line twice) still proceed, preserving closure. Wires that are already
/// single-edged are spur-bound either way and do not count.
/// `replacements` holds the unifications decided so far, applied
/// transitively before and after the proposed merge.
fn unification_collapses_wire(
    topo: &Topology,
    face_ids: &[FaceId],
    replacements: &DetHashMap<EdgeId, (EdgeId, bool)>,
    canonical: EdgeId,
    dup: EdgeId,
) -> Result<bool, AlgoError> {
    let resolve = |mut eid: EdgeId| -> EdgeId {
        while let Some(&(target, _)) = replacements.get(&eid) {
            eid = target;
        }
        eid
    };
    let resolved_canonical = resolve(canonical);
    for &fid in face_ids {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            let pre: DetHashSet<EdgeId> =
                wire.edges().iter().map(|oe| resolve(oe.edge())).collect();
            if pre.len() <= 1 || !pre.contains(&dup) {
                continue;
            }
            if pre
                .iter()
                .map(|&eid| if eid == dup { resolved_canonical } else { eid })
                .collect::<DetHashSet<_>>()
                .len()
                <= 1
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// A section spline may be a fitted copy of a straight boundary, or the
/// curved side of a lens. Positive NURBS weights make the curve a convex
/// combination of its control points, so this certifies that the entire
/// carrier lies within the fitted-seam band of the chord before collapse.
fn nurbs_is_line_like(
    topo: &Topology,
    line: &remus_topology::edge::Edge,
    spline: &remus_topology::edge::Edge,
) -> Result<bool, AlgoError> {
    // Existing fitted seam copies can wobble by ~5e-5. A 1e-4 band retains
    // those merges while rejecting a section that leaves the chord.
    const FIT_BAND: f64 = 1e-4;
    let EdgeCurve::NurbsCurve(curve) = spline.curve() else {
        return Ok(false);
    };
    let start = topo.vertex(line.start())?.point();
    let end = topo.vertex(line.end())?.point();
    let delta = end - start;
    let length_sq = delta.dot(delta);
    let distance = |point: Point3| {
        if length_sq <= MERGE_TOL * MERGE_TOL {
            (point - start).length()
        } else {
            let t = ((point - start).dot(delta) / length_sq).clamp(0.0, 1.0);
            (point - (start + delta * t)).length()
        }
    };
    Ok(curve.control_points().iter().all(|&point| {
        let d = distance(point);
        d.is_finite() && d <= FIT_BAND
    }))
}

/// A section spline may be a fitted copy of an analytic conic boundary, or the
/// opposite side of a curved lens (e.g. a torus seam circle and a torus×torus
/// intersection spline sharing both seam crossings). Collapse the two-edge
/// loop only when the spline's trimmed range is certified, span by span,
/// within the fitted-seam band of the conic's arc (see [`conic_fit`]). A bound
/// that cannot be proven keeps the edges apart.
fn nurbs_is_conic_like(
    conic: &remus_topology::edge::Edge,
    spline: &remus_topology::edge::Edge,
) -> bool {
    // The band the line case uses: fitted seam copies wobble by ~5e-5.
    const FIT_BAND: f64 = 1e-4;
    let EdgeCurve::NurbsCurve(curve) = spline.curve() else {
        return false;
    };
    let (Ok((c0, c1)), Ok((s0, s1))) = (conic.strict_domain(), spline.strict_domain()) else {
        return false;
    };
    let arc = match conic.curve() {
        EdgeCurve::Circle(c) => conic_fit::ConicArc::circle(c, c0, c1),
        EdgeCurve::Ellipse(e) => conic_fit::ConicArc::ellipse(e, c0, c1),
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return false,
    };
    conic_fit::nurbs_certified_on_conic(&arc, curve, s0, s1, FIT_BAND)
}

/// A branch witness on the edge's stored trim, when available.
fn merge_arc_midpoint(
    topo: &Topology,
    edge: &remus_topology::edge::Edge,
) -> Result<Option<Point3>, AlgoError> {
    let (t0, t1) = match edge.strict_domain() {
        Ok(domain) => domain,
        // Legacy edges may lack a trim. The caller decides whether
        // a missing branch witness permits a merge.
        Err(EdgeDomainError::Missing { .. }) => return Ok(None),
        Err(error) => {
            return Err(AlgoError::AssemblyFailed(format!(
                "cannot merge curved edge with invalid range: {error}"
            )));
        }
    };
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    Ok::<Option<Point3>, AlgoError>(Some(edge.curve().evaluate_with_endpoints(
        t0 + (t1 - t0) * 0.5,
        start,
        end,
    )))
}

/// Merge duplicate edges across selected faces by quantized endpoint position.
///
/// For each group of edges with the same quantized start/end positions,
/// picks one canonical edge and rebuilds the other faces' wires to reference it.
/// Uses snapshot-then-allocate to satisfy the borrow checker.
#[allow(clippy::too_many_lines)]
/// Returns declined conic × NURBS pairs and chords to check after assembly.
fn merge_duplicate_edges(
    topo: &mut Topology,
    face_ids: &mut [FaceId],
) -> Result<MergeChecks, AlgoError> {
    use remus_topology::edge::EdgeId;

    let tol = MERGE_TOL;

    let mut entries: Vec<EdgeEntry> = Vec::new();
    let mut checks = MergeChecks::default();

    for (fi, &fid) in face_ids.iter().enumerate() {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                let sp = topo.vertex(edge.start())?.point();
                let ep = topo.vertex(edge.end())?.point();
                let qs = quantize_point(sp, tol);
                let qe = quantize_point(ep, tol);
                let qpair = if qs <= qe { (qs, qe) } else { (qe, qs) };
                entries.push(EdgeEntry {
                    edge_id: oe.edge(),
                    face_idx: fi,
                    qpair,
                });
            }
        }
    }

    // Find groups where multiple DIFFERENT EdgeIds share the same qpair.
    let mut groups: DetHashMap<QPosEdge, Vec<&EdgeEntry>> = DetHashMap::default();
    for entry in &entries {
        groups.entry(entry.qpair).or_default().push(entry);
    }

    // Build edge replacement map: duplicate EdgeId → (canonical EdgeId, needs_flip).
    // needs_flip is true when the duplicate's vertex order is reversed vs canonical,
    // requiring the OrientedEdge's forward flag to be flipped during wire rebuilding.
    //
    // Two phases per endpoint group. Phase 1 unifies same-kind copies with the
    // existing rules (blind for lines, support + midpoint/branch checks for
    // conic and NURBS pairs). Phase 2 absorbs leftover cross-kind edges
    // (chord/arc lenses, converted-rim twins) into the lowest-index canonical
    // unless the unification would collapse a face loop to a single repeated
    // edge (B68) or substitute a curve off an incident analytic carrier.
    // Groups are edge-disjoint, so group order cannot affect the
    // replacement set.
    let mut replacements: DetHashMap<EdgeId, (EdgeId, bool)> = DetHashMap::default();
    for group in groups.values() {
        // Keep face uses for the carrier test, but merge each edge only once.
        let mut unique: Vec<EdgeId> = group.iter().map(|e| e.edge_id).collect();
        // hot: 65,536+ calls in one criterion --test + native perf pass.
        // Equal handles are the same edge, so the shared unstable sort leaves
        // the vector as the stable sort did.
        remus_topology::edge::sort_edge_ids(&mut unique);
        unique.dedup();

        if unique.len() < 2 {
            continue; // Only one unique edge — no merge needed
        }
        let members = unique.clone();

        // Phase 1: same-kind unification with the existing rules. Cross-kind
        // pairs defer to phase 2.
        //
        // Each distinct curved branch needs its own canonical representative.
        while unique.len() > 1 {
            let canonical = unique[0];
            let canon_start = topo.edge(canonical)?.start();
            let canon_end = topo.edge(canonical)?.end();
            let canon_qs = quantize_point(topo.vertex(canon_start)?.point(), tol);
            let canon_qe = quantize_point(topo.vertex(canon_end)?.point(), tol);

            for &dup in &unique[1..] {
                let dup_edge = topo.edge(dup)?;
                let canon_edge = topo.edge(canonical)?;
                if !same_merge_family(canon_edge.curve(), dup_edge.curve()) {
                    continue;
                }
                let both_analytic_conics = matches!(
                    (canon_edge.curve(), dup_edge.curve()),
                    (EdgeCurve::Circle(_), EdgeCurve::Circle(_))
                        | (EdgeCurve::Ellipse(_), EdgeCurve::Ellipse(_))
                );
                if both_analytic_conics
                    || matches!(
                        (canon_edge.curve(), dup_edge.curve()),
                        (EdgeCurve::NurbsCurve(_), EdgeCurve::NurbsCurve(_))
                    )
                {
                    if both_analytic_conics
                        && !conics_share_support(canon_edge.curve(), dup_edge.curve(), tol)
                    {
                        continue;
                    }
                    // NURBS rims of a recognized converted wall: same
                    // carrier family (the `to_nurbs` wall chart), same
                    // quantized endpoints — the copies ARE the same rim
                    // (bottom/top circle split at the same seam vertex by
                    // weld + band emitter). Midpoint/branch checks below
                    // would compare parameter-speed artefacts, not geometry;
                    // skip them and merge directly. Anything else keeps the
                    // existing checks.
                    let both_wall_rims = matches!(
                        (canon_edge.curve(), dup_edge.curve()),
                        (EdgeCurve::NurbsCurve(_), EdgeCurve::NurbsCurve(_))
                    ) && is_wall_rim_edge(canon_edge)
                        && is_wall_rim_edge(dup_edge);
                    if !both_wall_rims {
                        let canon_midpoint = merge_arc_midpoint(topo, canon_edge)?;
                        let dup_midpoint = merge_arc_midpoint(topo, dup_edge)?;
                        if let (Some(canon_midpoint), Some(dup_midpoint)) =
                            (canon_midpoint, dup_midpoint)
                            && (canon_midpoint - dup_midpoint).length() > tol
                        {
                            // NURBS parameter speed can differ for coincident curves
                            // (including a spline representing a straight loft rim).
                            // Compare geometric membership before refusing a merge.
                            //
                            // Fitted section rings shared with a plane face get a
                            // wider membership band: a plane×wall transverse
                            // section is ONE geometric ring carried as two
                            // independently fitted NURBS copies (one per face),
                            // and the fits differ by the marcher's planarity
                            // wobble (~5e-5, the PR #396 fit error) — fifty times
                            // the 1e-7 merge cell. The copies ARE the same ring
                            // (same quantized endpoints, both closed), so refusing
                            // the merge leaves the cut open. The band (1e-4)
                            // still rejects genuinely distinct branches, which
                            // sit millimetres apart.
                            let both_closed_nurbs = matches!(
                                (canon_edge.curve(), dup_edge.curve()),
                                (EdgeCurve::NurbsCurve(_), EdgeCurve::NurbsCurve(_))
                            ) && canon_qs == canon_qe;
                            let band = if both_closed_nurbs { 1e-4 } else { tol };
                            let on_branch =
                                |edge: &remus_topology::edge::Edge,
                                 point: Point3|
                                 -> Result<bool, AlgoError> {
                                    let closest = match edge.curve() {
                                        EdgeCurve::NurbsCurve(curve) => {
                                            let Ok((a, b)) = edge.strict_domain() else {
                                                return Ok(false);
                                            };
                                            let projection =
                                        remus_math::nurbs::projection::project_point_to_curve(
                                            curve, point, band,
                                        )?;
                                            if projection.parameter < a.min(b)
                                                || projection.parameter > a.max(b)
                                            {
                                                return Ok(false);
                                            }
                                            projection.point
                                        }
                                        EdgeCurve::Line
                                        | EdgeCurve::Circle(_)
                                        | EdgeCurve::Ellipse(_)
                                        | EdgeCurve::Hyperbola(_)
                                        | EdgeCurve::Parabola(_) => {
                                            return point_on_edge_branch(topo, edge, point, band);
                                        }
                                    };
                                    Ok((point - closest).length() <= band)
                                };
                            if both_analytic_conics
                                || !on_branch(canon_edge, dup_midpoint)?
                                || !on_branch(dup_edge, canon_midpoint)?
                            {
                                continue;
                            }
                        }
                    } // end non-wall-rim branch checks
                }
                let needs_flip = merge_needs_flip(topo, canonical, dup, tol)?;
                replacements.insert(dup, (canonical, needs_flip));
            }
            unique.retain(|id| *id != canonical && !replacements.contains_key(id));
        }

        // Phase 2: leftover cross-kind edges (deferred above) merge into the
        // lowest-index canonical, except the proven-destructive shape: an
        // exact chord/arc lens co-bounding one wire (B68's bottom segment
        // patch `[chord, arc]`) would degenerate to a doubled edge — deleted
        // by the spur step — while the neighbor face keeps the wrong curve.
        // Refusing that pair preserves both curves. A line/NURBS pair may also bound
        // a real lens; preserve it unless its control net certifies a
        // line-like fitted carrier.
        // Line-like fitted seams still unify for closure.
        let leftovers: Vec<EdgeId> = members
            .into_iter()
            .filter(|id| !replacements.contains_key(id))
            .collect();
        if leftovers.len() > 1 {
            let canonical = leftovers[0];
            for &dup in &leftovers[1..] {
                let dup_edge = topo.edge(dup)?;
                let canon_edge = topo.edge(canonical)?;
                if same_merge_family(canon_edge.curve(), dup_edge.curve()) {
                    continue;
                }
                let mixed_line_conic = matches!(
                    (canon_edge.curve(), dup_edge.curve()),
                    (
                        EdgeCurve::Line,
                        EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_)
                    ) | (
                        EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_),
                        EdgeCurve::Line
                    )
                );
                let mixed_line_nurbs = matches!(
                    (canon_edge.curve(), dup_edge.curve()),
                    (EdgeCurve::Line, EdgeCurve::NurbsCurve(_))
                        | (EdgeCurve::NurbsCurve(_), EdgeCurve::Line)
                );
                let mixed_conic_nurbs = matches!(
                    (canon_edge.curve(), dup_edge.curve()),
                    (
                        EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_),
                        EdgeCurve::NurbsCurve(_)
                    ) | (
                        EdgeCurve::NurbsCurve(_),
                        EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_)
                    )
                );
                // A circle and an ellipse sharing both ends bound a real lens
                // unless the ellipse is that circle: a tilted cylinder's
                // section by a plane (an ellipse) and the rim of its own cap
                // (a circle) meet at two points when the cap dips through
                // the plane, and the sliver between them is material.
                let mixed_circle_ellipse = matches!(
                    (canon_edge.curve(), dup_edge.curve()),
                    (EdgeCurve::Circle(_), EdgeCurve::Ellipse(_))
                        | (EdgeCurve::Ellipse(_), EdgeCurve::Circle(_))
                );
                if (mixed_line_conic
                    || mixed_line_nurbs
                    || mixed_conic_nurbs
                    || mixed_circle_ellipse)
                    && unification_collapses_wire(topo, face_ids, &replacements, canonical, dup)?
                {
                    let fitted_copy = if mixed_circle_ellipse {
                        // Even on identical carriers the two arcs can be
                        // complementary. Require evidence of the same branch.
                        circle_is_ellipse(canon_edge.curve(), dup_edge.curve(), tol)
                            && matches!(
                                (merge_arc_midpoint(topo, canon_edge)?, merge_arc_midpoint(topo, dup_edge)?),
                                (Some(p), Some(q)) if (p - q).length() <= tol
                            )
                    } else if mixed_line_nurbs {
                        let (line, spline) = if matches!(canon_edge.curve(), EdgeCurve::Line) {
                            (canon_edge, dup_edge)
                        } else {
                            (dup_edge, canon_edge)
                        };
                        nurbs_is_line_like(topo, line, spline)?
                    } else if mixed_conic_nurbs {
                        let (conic, spline) = if matches!(
                            canon_edge.curve(),
                            EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_)
                        ) {
                            (canon_edge, dup_edge)
                        } else {
                            (dup_edge, canon_edge)
                        };
                        let certified = nurbs_is_conic_like(conic, spline);
                        if !certified {
                            checks.declined.extend([canonical, dup]);
                        }
                        certified
                    } else {
                        false
                    };
                    if !fitted_copy {
                        continue;
                    }
                }
                // A seam vertex can bend a split line out of its plane
                // even when both pieces are close to the rim. Check the
                // actual segment on every carrier when the line wins.
                // For a retained short arc, use its interpolation bound
                // instead of testing the entire supporting conic.
                let same_arc = mixed_line_conic
                    && !matches!(canon_edge.curve(), EdgeCurve::Line)
                    && arc_matches_line(topo, dup_edge, canon_edge)?;
                if (mixed_line_conic && !same_arc) || mixed_circle_ellipse {
                    // Include the faces of same-kind aliases absorbed in
                    // phase one, as well as both original uses.
                    let mut fits = true;
                    let mut fitting_uses = 0;
                    let mut shared_face = false;
                    let mut previous = None;
                    for entry in group {
                        let mut id = entry.edge_id;
                        while let Some(&(target, _)) = replacements.get(&id) {
                            id = target;
                        }
                        if id != canonical && id != dup {
                            continue;
                        }
                        shared_face |= previous
                            .is_some_and(|(face, edge)| face == entry.face_idx && edge != id);
                        previous = Some((entry.face_idx, id));
                        if fits_carrier(
                            topo,
                            canon_edge,
                            topo.face(face_ids[entry.face_idx])?.surface(),
                        )? {
                            fitting_uses += 1;
                        } else {
                            fits = false;
                        }
                    }
                    if !fits {
                        // Entries are grouped by face. If both sides of a
                        // lens still occur on one face, retain them both.
                        if shared_face {
                            continue;
                        }
                        // Two legitimate uses of a chord can have a third
                        // neighbour on an open wall fragment. Let assembly
                        // separate it, then check all surviving uses.
                        if fitting_uses < 2
                            || !matches!(
                                (canon_edge.curve(), dup_edge.curve()),
                                (EdgeCurve::Line, EdgeCurve::Circle(_))
                            )
                        {
                            return Err(AlgoError::AssemblyFailed(format!(
                                "cannot replace {dup:?} with {canonical:?} off an incident surface"
                            )));
                        }
                        checks.provisional.push(canonical);
                    }
                }
                let needs_flip = merge_needs_flip(topo, canonical, dup, tol)?;
                replacements.insert(dup, (canonical, needs_flip));
            }
        }
    }

    if replacements.is_empty() {
        return Ok(checks);
    }

    // Flatten chains: phase 2 may redirect a phase-1 canonical (which already
    // absorbed its duplicates), e.g. 136→134 then 134→129. The wire rebuild
    // below follows one level only, so compose the flips (XOR) and point every
    // duplicate at its final canonical here.
    let dup_keys: Vec<EdgeId> = replacements.keys().copied().collect();
    for dup in dup_keys {
        let mut target = dup;
        let mut flip = false;
        while let Some(&(next, f)) = replacements.get(&target) {
            // Guard against cycles (defensive; canonicals are never replaced
            // back into their own duplicates by construction).
            if next == dup {
                break;
            }
            flip ^= f;
            target = next;
        }
        if target != dup {
            replacements.insert(dup, (target, flip));
        }
    }

    let merge_count = replacements.len();

    // Sort the face indices before iterating so that `topo.add_wire` and
    // `topo.add_face` are called in a deterministic order. Iterating the
    // HashSet directly picks up a random per-process iteration order,
    // which assigns different underlying WireId/FaceId values to
    // structurally identical wires across runs. Downstream flood-fill in
    // `perform_loops` can be sensitive to those ID orderings at
    // near-degenerate geometry, so fix the order here.
    let faces_to_rebuild: DetHashSet<usize> = entries
        .iter()
        .filter(|e| replacements.contains_key(&e.edge_id))
        .map(|e| e.face_idx)
        .collect();
    let mut faces_to_rebuild_sorted: Vec<usize> = faces_to_rebuild.into_iter().collect();
    // hot: ~21,000 n*log2(n) work, n up to 1,018 in one criterion --test + native perf pass.
    #[allow(clippy::disallowed_methods)]
    faces_to_rebuild_sorted.sort_unstable();

    for &fi in &faces_to_rebuild_sorted {
        let fid = face_ids[fi];

        let (surface, is_reversed, outer_oes, inner_oes_list) = {
            let face = topo.face(fid)?;
            let surface = face.surface().clone();
            let is_reversed = face.is_reversed();

            let outer_wire = topo.wire(face.outer_wire())?;
            let outer_oes: Vec<(EdgeId, bool)> = outer_wire
                .edges()
                .iter()
                .map(|oe| (oe.edge(), oe.is_forward()))
                .collect();

            let inner_wids = face.inner_wires().to_vec();
            let mut inner_oes_list = Vec::new();
            for &iw in &inner_wids {
                let w = topo.wire(iw)?;
                inner_oes_list.push(
                    w.edges()
                        .iter()
                        .map(|oe| (oe.edge(), oe.is_forward()))
                        .collect::<Vec<_>>(),
                );
            }

            (surface, is_reversed, outer_oes, inner_oes_list)
        };

        let new_outer_oes: Vec<_> = outer_oes
            .iter()
            .map(|(eid, fwd)| {
                if let Some(&(new_eid, flip)) = replacements.get(eid) {
                    let new_fwd = if flip { !*fwd } else { *fwd };
                    remus_topology::wire::OrientedEdge::new(new_eid, new_fwd)
                } else {
                    remus_topology::wire::OrientedEdge::new(*eid, *fwd)
                }
            })
            .collect();
        let Ok(new_outer) = remus_topology::wire::Wire::new(new_outer_oes, true) else {
            continue;
        };
        let new_outer_id = topo.add_wire(new_outer);

        let mut new_inner_ids = Vec::new();
        for inner_oes in &inner_oes_list {
            let new_oes: Vec<_> = inner_oes
                .iter()
                .map(|(eid, fwd)| {
                    if let Some(&(new_eid, flip)) = replacements.get(eid) {
                        let new_fwd = if flip { !*fwd } else { *fwd };
                        remus_topology::wire::OrientedEdge::new(new_eid, new_fwd)
                    } else {
                        remus_topology::wire::OrientedEdge::new(*eid, *fwd)
                    }
                })
                .collect();
            if let Ok(w) = remus_topology::wire::Wire::new(new_oes, true) {
                new_inner_ids.push(topo.add_wire(w));
            }
        }

        let mut new_face = Face::new(new_outer_id, new_inner_ids, surface);
        if is_reversed {
            new_face.set_reversed(true);
        }
        face_ids[fi] = topo.add_face(new_face);
    }

    log::debug!(
        "merge_duplicate_edges: merged {merge_count} duplicate edges across {} faces",
        faces_to_rebuild_sorted.len()
    );
    // BK_MERGE=1 dumps every replacement (dup → canonical, flip?) for
    // diagnosing shared-edge orientation defects. BK_MERGE=2 additionally
    // dumps per-group evidence (qpair members, curve kinds, midpoints) so a
    // REFUSED merge can be told apart from a never-grouped pair.
    if std::env::var("BK_MERGE").is_ok() {
        let mut rows: Vec<(usize, usize, bool)> = replacements
            .iter()
            .map(|(dup, (canon, flip))| (dup.index(), canon.index(), *flip))
            .collect();
        rows.compact_sort_unstable();
        for (dup, canon, flip) in rows {
            log::debug!("MERGE dup=Id({dup}) canon=Id({canon}) flip={flip}");
        }
    }
    if std::env::var("BK_MERGE").is_ok_and(|v| v == "2") {
        // ALL NURBS edges across the selected faces (not just closed): shows
        // whether a refused merge or a never-grouped pair is the defect.
        // NOTE: this runs AFTER replacements were applied, so merged faces
        // already share edge IDs — pre-merge copies are gone.
        let mut closed_nurbs: Vec<String> = Vec::new();
        for (fi, &fid) in face_ids.iter().enumerate() {
            let Ok(face) = topo.face(fid) else {
                continue;
            };
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let Ok(wire) = topo.wire(wid) else {
                    continue;
                };
                for oe in wire.edges() {
                    let Ok(edge) = topo.edge(oe.edge()) else {
                        continue;
                    };
                    if !matches!(edge.curve(), EdgeCurve::NurbsCurve(_)) {
                        continue;
                    }
                    let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end()))
                    else {
                        continue;
                    };
                    closed_nurbs.push(format!(
                        "{:?}(face{fi}) {} {:?}->{:?} ({:.2},{:.2},{:.2})->({:.2},{:.2},{:.2})",
                        oe.edge(),
                        edge.curve().type_tag(),
                        edge.start(),
                        edge.end(),
                        sv.point().x(),
                        sv.point().y(),
                        sv.point().z(),
                        ev.point().x(),
                        ev.point().y(),
                        ev.point().z()
                    ));
                }
            }
        }
        closed_nurbs.compact_sort_unstable();
        log::debug!("MERGENURBS [{}]", closed_nurbs.join(" | "));
        for (qpair, group) in &groups {
            let mut unique: Vec<EdgeId> = group.iter().map(|e| e.edge_id).collect();
            unique.compact_sort_by_key(|e| e.index());
            unique.dedup();
            if unique.len() < 2 {
                continue;
            }
            let mut desc = Vec::new();
            for eid in &unique {
                let Ok(edge) = topo.edge(*eid) else {
                    continue;
                };
                let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                    continue;
                };
                let merged = replacements.contains_key(eid);
                desc.push(format!(
                    "{eid:?} {} ({:.2},{:.2},{:.2})->({:.2},{:.2},{:.2}) merged={merged}",
                    edge.curve().type_tag(),
                    sv.point().x(),
                    sv.point().y(),
                    sv.point().z(),
                    ev.point().x(),
                    ev.point().y(),
                    ev.point().z()
                ));
            }
            log::debug!("MERGEGROUP qpair={qpair:?} [{}]", desc.join(" | "));
        }
    }

    Ok(checks)
}

/// Remove doubled faces: two or more selected faces whose outer wires reference
/// the identical multiset of edge entities.
///
/// After [`merge_duplicate_edges`] has unified shared edges, two geometrically
/// coincident sub-faces (the same boundary traced twice) reference the exact
/// same edge IDs. Such faces bound zero volume between them and make every one
/// of their shared edges incident to 3+ faces (non-manifold). This arises when
/// the planar-arrangement splitter, fed a foreign (off-plane) section, emits a
/// sliver region that duplicates the true owner face on the adjacent surface —
/// the baseplate dovetail groove cut, where the slanted slab wall and the groove
/// flank each produce the same corner triangle.
///
/// Keying on the merged-edge-ID multiset is exact (no tolerance): only faces
/// that literally share every boundary edge group together, and a coincident
/// pair with one identical boundary always cancels, so dropping the whole group
/// is sound. Inner wires are ignored — a doubled hole boundary is not a
/// manifold defect on its own and removing the holed face would be unsafe.
///
/// **Exception — complementary patches of a closed curved surface.** A shared
/// edge multiset does NOT imply a shared region once the surface is closed: the
/// two hemispheres of a sphere are bounded by the SAME equatorial loop yet
/// cover opposite halves. They are adjacent faces, not coincident copies, and
/// they announce it by walking that loop in opposite senses (the manifold
/// gluing condition). [`group_is_complementary_curved_patches`] spots exactly
/// that case and keeps the group. Planar groups are unaffected — a planar loop
/// bounds exactly one finite region, so a shared planar boundary really does
/// mean a shared region, which is the documented dovetail-corner case above.
fn remove_doubled_faces(
    topo: &Topology,
    face_ids: &mut Vec<FaceId>,
    sources: &mut Vec<Option<FaceId>>,
) {
    use remus_topology::edge::EdgeId;
    use remus_topology::wire::OrientedEdge;

    // Key = sorted outer- AND inner-wire edge-ID multiset, so a face only
    // matches a TRULY identical one — a holed face never collides with a
    // coincident spurious non-holed copy (which would otherwise drop it).
    let mut groups: DetHashMap<Vec<EdgeId>, Vec<usize>> = DetHashMap::default();
    for (fi, &fid) in face_ids.iter().enumerate() {
        let Ok(face) = topo.face(fid) else { continue };
        let Ok(wire) = topo.wire(face.outer_wire()) else {
            continue;
        };
        let mut key: Vec<EdgeId> = wire.edges().iter().map(OrientedEdge::edge).collect();
        for &iw in face.inner_wires() {
            if let Ok(inner) = topo.wire(iw) {
                key.extend(inner.edges().iter().map(OrientedEdge::edge));
            }
        }
        // hot: 19,079+ calls, n up to 368 in one criterion --test + native perf pass.
        // Equal handles are the same edge, so the shared unstable sort leaves
        // the vector as the stable sort did.
        remus_topology::edge::sort_edge_ids(&mut key);
        groups.entry(key).or_default().push(fi);
    }

    let mut drop_idx: DetHashSet<usize> = DetHashSet::default();
    for members in groups.values() {
        if members.len() >= 2 && !group_is_complementary_curved_patches(topo, face_ids, members) {
            for &m in members {
                drop_idx.insert(m);
            }
        }
    }

    if drop_idx.is_empty() {
        return;
    }
    log::debug!(
        "remove_doubled_faces: dropped {} doubled faces",
        drop_idx.len()
    );
    let mut keep = Vec::with_capacity(face_ids.len() - drop_idx.len());
    let mut keep_sources = Vec::with_capacity(keep.capacity());
    for (fi, &fid) in face_ids.iter().enumerate() {
        if !drop_idx.contains(&fi) {
            keep.push(fid);
            // `sources` is parallel to `face_ids`, so `fi` is always in bounds;
            // index directly (panics loudly in debug if the invariant breaks).
            keep_sources.push(sources[fi]);
        }
    }
    *face_ids = keep;
    *sources = keep_sources;
}

/// Whether a shared-edge-multiset group is COMPLEMENTARY patches of a closed
/// curved surface rather than coincident copies.
///
/// True when every member is non-planar and some pair walks the shared
/// boundary in strictly opposite senses. Two faces meeting along an edge use it
/// once in each direction — that is the manifold gluing condition — whereas two
/// coincident copies of one region trace their common boundary the same way.
/// Only a closed (or otherwise non-simply-connected) surface can host two
/// distinct patches with one shared boundary, hence the non-planar requirement.
///
/// A mixed-carrier group (e.g. a plane disc and a sphere cap sharing one
/// latitude circle, the B64 lid lump) is also complementary: different
/// carriers cannot coincide over an area, so a shared boundary must bound
/// different regions (a lens) rather than the same region twice. Such groups
/// are kept regardless of walk directions (which agree when the merge keeps
/// one orientation for coincident closed circles).
///
/// Purely topological: edge IDs have already been unified by
/// [`merge_duplicate_edges`], so this compares identity, not position, and
/// introduces no tolerance or length constant of any kind.
fn group_is_complementary_curved_patches(
    topo: &Topology,
    face_ids: &[FaceId],
    members: &[usize],
) -> bool {
    use remus_topology::edge::EdgeId;
    use remus_topology::face::FaceSurface;

    // Mixed carriers (different surface families) cannot be coincident copies:
    // a plane disc and a sphere cap sharing one circle bound a lens (B64),
    // not the same region twice. Keep the whole group.
    {
        let mut tags: DetHashSet<&'static str> = DetHashSet::default();
        for &m in members {
            let Some(&fid) = face_ids.get(m) else {
                return false;
            };
            let Ok(face) = topo.face(fid) else {
                return false;
            };
            tags.insert(face.surface().type_tag());
        }
        if tags.len() > 1 {
            return true;
        }
    }

    let mut walks: Vec<DetHashSet<(EdgeId, bool)>> = Vec::with_capacity(members.len());
    for &m in members {
        let Some(&fid) = face_ids.get(m) else {
            return false;
        };
        let Ok(face) = topo.face(fid) else {
            return false;
        };
        if matches!(face.surface(), FaceSurface::Plane { .. }) {
            return false;
        }
        let Ok(wire) = topo.wire(face.outer_wire()) else {
            return false;
        };
        walks.push(
            wire.edges()
                .iter()
                .map(|oe| (oe.edge(), oe.is_forward()))
                .collect(),
        );
    }

    for (mi, wi) in walks.iter().enumerate() {
        for wj in &walks[mi + 1..] {
            // Strictly opposite: every directed use in one appears flipped in
            // the other, and none appears with the same direction.
            let all_flipped = wi.iter().all(|&(e, f)| wj.contains(&(e, !f)));
            let none_shared = !wi.iter().any(|k| wj.contains(k));
            if !wi.is_empty() && all_flipped && none_shared {
                return true;
            }
        }
    }
    false
}

// ── Helpers ──────────────────────────────────────────────────────────

/// Build edge→face adjacency map using vertex-pair as key.
fn build_edge_face_map(
    topo: &Topology,
    faces: &[FaceId],
) -> Result<DetHashMap<VPair, Vec<FaceId>>, AlgoError> {
    let mut map: DetHashMap<VPair, Vec<FaceId>> = DetHashMap::default();

    for &fid in faces {
        for key in face_edge_keys(topo, fid)? {
            map.entry(key).or_default().push(fid);
        }
    }

    Ok(map)
}

/// Geometry-aware edge key used while the builder is still coalescing copied
/// input topology. Endpoint pairs alone conflate complementary arcs, while
/// `EdgeId` alone misses coincident copies from different source faces. The
/// carrier midpoint distinguishes the former without losing the latter.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct EdgeAdjacencyKey {
    endpoints: VPair,
    midpoint: Option<QPos>,
}

fn build_adjacency_edge_face_map(
    topo: &Topology,
    faces: &[FaceId],
) -> Result<DetHashMap<EdgeAdjacencyKey, Vec<FaceId>>, AlgoError> {
    let mut map: DetHashMap<EdgeAdjacencyKey, Vec<FaceId>> = DetHashMap::default();
    for &fid in faces {
        for key in face_adjacency_keys(topo, fid)? {
            map.entry(key).or_default().push(fid);
        }
    }
    Ok(map)
}

/// Tolerance for position quantization (matches system linear tolerance).
/// Stated once, with the welds of the other stages that decide whether two
/// points are one vertex, in [`crate::section_tolerance`].
const MERGE_TOL: f64 = crate::section_tolerance::VERTEX_TOL;

/// Samples per arc when building its broad-phase AABB for the collinear-split
/// query (its bulge is covered by inflating the query band with the per-step
/// sagitta — see `split_arc_edges_at_collinear_vertices`).
const ARC_AABB_SAMPLES: u32 = 12;

/// Get all edge keys (quantized position-pair) for a face's wires.
fn face_edge_keys(topo: &Topology, fid: FaceId) -> Result<Vec<VPair>, AlgoError> {
    let face = topo.face(fid)?;
    let mut keys = Vec::new();
    for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let wire = topo.wire(wid)?;
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            let sp = topo.vertex(edge.start())?.point();
            let ep = topo.vertex(edge.end())?.point();
            let qs = quantize_point(sp, MERGE_TOL);
            let qe = quantize_point(ep, MERGE_TOL);
            keys.push(if qs <= qe { (qs, qe) } else { (qe, qs) });
        }
    }
    Ok(keys)
}

fn edge_adjacency_key(
    topo: &Topology,
    edge_id: EdgeId,
) -> Result<(EdgeAdjacencyKey, (Point3, Point3)), AlgoError> {
    let edge = topo.edge(edge_id)?;
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    let q_start = quantize_point(start, MERGE_TOL);
    let q_end = quantize_point(end, MERGE_TOL);
    let endpoints = if q_start <= q_end {
        (q_start, q_end)
    } else {
        (q_end, q_start)
    };
    let midpoint = if matches!(edge.curve(), EdgeCurve::Line) {
        None
    } else {
        match edge.strict_domain() {
            Ok((t0, t1)) => Some(edge.curve().evaluate_with_endpoints(
                t0 + (t1 - t0) * 0.5,
                start,
                end,
            )),
            Err(EdgeDomainError::Missing { .. }) => None,
            Err(error) => {
                return Err(AlgoError::AssemblyFailed(format!(
                    "cannot assemble curved edge with invalid range: {error}"
                )));
            }
        }
    };
    if midpoint.is_some_and(|point| {
        !point.x().is_finite() || !point.y().is_finite() || !point.z().is_finite()
    }) {
        return Err(AlgoError::AssemblyFailed(
            "cannot assemble edge with a non-finite carrier midpoint".into(),
        ));
    }
    // Fitted section rings shared with a plane face quantize their midpoints
    // into DIFFERENT cells: the two independently fitted NURBS copies differ
    // by the marcher's planarity wobble (~5e-5, the PR #396 fit error) —
    // fifty times the 1e-7 merge cell — so the midpoint key splits ONE
    // geometric ring into two identities and the cut never closes. Project
    // the midpoint of a closed NURBS edge onto its plane when the whole
    // ring hugs one (a transverse plane×wall section): the projection is
    // exact (the plane IS the section), not a tolerance change, and both
    // copies land in the same cell. Non-planar rings keep the raw midpoint.
    // BK_MIDPOINT=1 dumps the raw vs planarized midpoint per closed NURBS edge.
    let midpoint = match midpoint {
        Some(point) if matches!(edge.curve(), EdgeCurve::NurbsCurve(_)) => {
            let planar = planarize_closed_ring_midpoint(topo, edge_id, point);
            if std::env::var("BK_MIDPOINT").is_ok() {
                log::debug!(
                    "MIDPOINT edge={edge_id:?} raw=({:.6},{:.6},{:.6}) planar=({:.6},{:.6},{:.6})",
                    point.x(),
                    point.y(),
                    point.z(),
                    planar.x(),
                    planar.y(),
                    planar.z()
                );
            }
            Some(planar)
        }
        other => other,
    };
    Ok((
        EdgeAdjacencyKey {
            endpoints,
            midpoint: midpoint.map(|point| quantize_point(point, MERGE_TOL)),
        },
        (start, end),
    ))
}

/// Get geometry-aware edge identities used by all wires of one face.
fn face_adjacency_keys(topo: &Topology, fid: FaceId) -> Result<Vec<EdgeAdjacencyKey>, AlgoError> {
    let face = topo.face(fid)?;
    let mut keys = Vec::new();
    for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oriented in topo.wire(wid)?.edges() {
            keys.push(edge_adjacency_key(topo, oriented.edge())?.0);
        }
    }
    Ok(keys)
}

/// Build geometry-aware edge-key to endpoint positions for dihedral selection.
fn build_adjacency_edge_positions(
    topo: &Topology,
    faces: &[FaceId],
) -> Result<DetHashMap<EdgeAdjacencyKey, (Point3, Point3)>, AlgoError> {
    let mut map = DetHashMap::default();
    for &fid in faces {
        let face = topo.face(fid)?;
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            for oriented in topo.wire(wire_id)?.edges() {
                let (key, positions) = edge_adjacency_key(topo, oriented.edge())?;
                map.entry(key).or_insert(positions);
            }
        }
    }
    Ok(map)
}

/// A candidate cap plane derived from a partial-overlap same-domain pair.
///
/// `normal`/`d` describe the shared plane (`normal · p = d`); `out_normal` is
/// the **effective** outward normal of the larger discarded face, used to
/// orient any synthesised cap face so it contributes outward in the result.
#[derive(Debug, Clone, Copy)]
pub struct CapPlane {
    /// Plane normal (unit).
    pub normal: Vec3,
    /// Plane offset: `normal · p = d` for points on the plane.
    pub d: f64,
    /// Effective outward normal of the larger discarded face.
    pub out_normal: Vec3,
}

/// Synthesise the missing floor/ceiling cap face(s) of a partial coplanar
/// same-domain overlap.
///
/// When two opposing-solid faces share a plane but only *partially* overlap
/// (e.g. a body whose rounded corner overhangs a socket whose corner is
/// chamfered — gridfinity compartmented bin), the BOP selector discards both
/// (their contact is interior to the union) but the larger face's *overhang
/// remainder* is exterior and must remain. Discarding it leaves a closed planar
/// loop of free edges where that remainder face should be, so the shell never
/// closes and the result falls back to mesh.
///
/// This pass finds closed planar loops of free (single-incidence) edges that
/// lie in one of the `cap_planes` and builds a planar face for each, reusing the
/// existing edge entities (so the new face shares them exactly and the loop
/// becomes manifold). It only fires on loops coplanar with a partial-overlap SD
/// plane, so it cannot cap a legitimately-open boundary elsewhere.
fn cap_partial_overlap_free_loops(
    topo: &mut Topology,
    face_ids: &mut Vec<FaceId>,
    sources: &mut Vec<Option<FaceId>>,
    cap_planes: &[CapPlane],
) -> Result<(), AlgoError> {
    use remus_topology::edge::EdgeId;
    use remus_topology::wire::Wire;

    if cap_planes.is_empty() {
        return Ok(());
    }

    // Collect free edges: those whose quantized vertex-pair key is incident to
    // exactly one selected face.
    let edge_map = build_edge_face_map(topo, face_ids)?;
    let free_keys: DetHashSet<VPair> = edge_map
        .iter()
        .filter(|(_, faces)| faces.len() == 1)
        .map(|(k, _)| *k)
        .collect();
    if free_keys.is_empty() {
        return Ok(());
    }

    // Gather the actual EdgeIds whose endpoints match a free key (one canonical
    // edge per key — duplicates were merged earlier). Record each edge's
    // endpoints so we can walk loops by quantized position.
    let mut free_edges: Vec<(EdgeId, QPos, QPos)> = Vec::new();
    let mut seen_keys: DetHashSet<VPair> = DetHashSet::default();
    for &fid in face_ids.iter() {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                let sp = topo.vertex(edge.start())?.point();
                let ep = topo.vertex(edge.end())?.point();
                let qs = quantize_point(sp, MERGE_TOL);
                let qe = quantize_point(ep, MERGE_TOL);
                let key = if qs <= qe { (qs, qe) } else { (qe, qs) };
                if free_keys.contains(&key) && seen_keys.insert(key) {
                    free_edges.push((oe.edge(), qs, qe));
                }
            }
        }
    }

    // Build an undirected adjacency over quantized vertices, vertex -> list of
    // (edge index, other-endpoint). A closed loop walks vertices of degree 2.
    let mut adj: DetHashMap<QPos, Vec<(usize, QPos)>> = DetHashMap::default();
    for (i, &(_, qs, qe)) in free_edges.iter().enumerate() {
        adj.entry(qs).or_default().push((i, qe));
        adj.entry(qe).or_default().push((i, qs));
    }
    // Only loops whose every vertex has degree exactly 2 are unambiguous closed
    // cycles. A vertex of higher degree means the free edges branch (a T or a
    // pinch); capping those is ambiguous, so skip such components.
    if adj.values().any(|v| v.len() != 2) {
        return Ok(());
    }

    let mut used_edge: Vec<bool> = vec![false; free_edges.len()];
    let mut pos3d: DetHashMap<QPos, Point3> = DetHashMap::default();
    for &fid in face_ids.iter() {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                let sp = topo.vertex(edge.start())?.point();
                let ep = topo.vertex(edge.end())?.point();
                pos3d.entry(quantize_point(sp, MERGE_TOL)).or_insert(sp);
                pos3d.entry(quantize_point(ep, MERGE_TOL)).or_insert(ep);
            }
        }
    }

    // Delay face creation until all cycles have been collected.  Several
    // cycles on one plane may be nested; in that case the inner cycles are
    // holes of the surrounding cap, not independent caps.
    let mut cap_loops: Vec<(usize, Vec<OrientedEdge>, Vec<Point3>)> = Vec::new();

    for start in 0..free_edges.len() {
        if used_edge[start] {
            continue;
        }
        // Walk the cycle containing `start`.
        let (e0, a0, b0) = free_edges[start];
        let mut loop_edges: Vec<EdgeId> = vec![e0];
        let mut loop_verts: Vec<QPos> = vec![a0, b0];
        used_edge[start] = true;
        let mut cur = b0;
        let mut ok = true;
        loop {
            if cur == a0 {
                break; // closed back to the loop start
            }
            let Some(neigh) = adj.get(&cur) else {
                ok = false;
                break;
            };
            // Degree is exactly 2; pick the edge that isn't where we came from.
            let next = neigh.iter().find(|&&(ei, _)| !used_edge[ei]).copied();
            let Some((ei, other)) = next else {
                ok = false;
                break;
            };
            used_edge[ei] = true;
            loop_edges.push(free_edges[ei].0);
            loop_verts.push(other);
            cur = other;
            if loop_edges.len() > free_edges.len() {
                ok = false;
                break;
            }
        }
        if !ok || loop_edges.len() < 3 {
            continue;
        }

        // Coplanarity: every loop vertex must lie in one cap plane (within tol).
        let verts3d: Vec<Point3> = loop_verts
            .iter()
            .filter_map(|q| pos3d.get(q).copied())
            .collect();
        if verts3d.len() != loop_verts.len() {
            continue;
        }
        let origin = Point3::new(0.0, 0.0, 0.0);
        let Some((cap_index, cap)) = cap_planes.iter().copied().enumerate().find(|(_, cp)| {
            verts3d
                .iter()
                .all(|p| (cp.normal.dot(*p - origin) - cp.d).abs() <= MERGE_TOL * 10.0)
        }) else {
            continue;
        };

        // Build the outer wire from the existing edges in walk order. Each
        // OrientedEdge's natural direction is recovered by matching the edge's
        // stored start vertex against the walk's incoming vertex.
        let mut oriented: Vec<OrientedEdge> = Vec::with_capacity(loop_edges.len());
        let mut walk_from = loop_verts[0];
        let mut build_ok = true;
        for &eid in &loop_edges {
            let edge = topo.edge(eid)?;
            let es = quantize_point(topo.vertex(edge.start())?.point(), MERGE_TOL);
            let ee = quantize_point(topo.vertex(edge.end())?.point(), MERGE_TOL);
            let forward = if es == walk_from {
                walk_from = ee;
                true
            } else if ee == walk_from {
                walk_from = es;
                false
            } else {
                build_ok = false;
                break;
            };
            oriented.push(OrientedEdge::new(eid, forward));
        }
        if !build_ok {
            continue;
        }
        // The walk order alone yields an arbitrary winding. A major conic arc
        // can enclose the opposite side from its endpoint chord, so use the
        // actual trimmed curves when their analytic area is qualified. Other
        // carriers retain the established endpoint-polygon policy.
        let (mut nx, mut ny, mut nz) = (0.0_f64, 0.0_f64, 0.0_f64);
        let nverts = verts3d.len();
        for i in 0..nverts {
            let c = verts3d[i];
            let np = verts3d[(i + 1) % nverts];
            nx += (c.y() - np.y()) * (c.z() + np.z());
            ny += (c.z() - np.z()) * (c.x() + np.x());
            nz += (c.x() - np.x()) * (c.y() + np.y());
        }
        let signed_area = analytic_cap_loop_area(topo, &oriented, cap)?
            .unwrap_or_else(|| Vec3::new(nx, ny, nz).dot(cap.out_normal));
        if signed_area < 0.0 {
            oriented = oriented
                .into_iter()
                .rev()
                .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                .collect();
        }
        cap_loops.push((cap_index, oriented, verts3d));
    }

    let mut new_faces = Vec::new();
    for cap_index in 0..cap_planes.len() {
        let indices: Vec<usize> = cap_loops
            .iter()
            .enumerate()
            .filter_map(|(i, (ci, _, _))| (*ci == cap_index).then_some(i))
            .collect();
        let mut parents: DetHashMap<usize, usize> = DetHashMap::default();
        for &child in &indices {
            let child_point = cap_loops[child].2[0];
            let child_area = planar_loop_area(&cap_loops[child].2, cap_planes[cap_index].normal);
            let parent = indices
                .iter()
                .copied()
                .filter(|&candidate| {
                    candidate != child
                        && planar_loop_area(&cap_loops[candidate].2, cap_planes[cap_index].normal)
                            > child_area
                        && planar_loop_contains(
                            &cap_loops[candidate].2,
                            child_point,
                            cap_planes[cap_index].normal,
                        )
                })
                .min_by(|&a, &b| {
                    planar_loop_area(&cap_loops[a].2, cap_planes[cap_index].normal).total_cmp(
                        &planar_loop_area(&cap_loops[b].2, cap_planes[cap_index].normal),
                    )
                });
            if let Some(parent) = parent {
                parents.insert(child, parent);
            }
        }

        for &outer in &indices {
            let mut depth = 0;
            let mut ancestor = outer;
            let mut visited = DetHashSet::default();
            while let Some(&parent) = parents.get(&ancestor) {
                if !visited.insert(ancestor) {
                    return Err(AlgoError::AssemblyFailed(
                        "cyclic planar cap-loop nesting".into(),
                    ));
                }
                depth += 1;
                ancestor = parent;
            }
            if depth % 2 != 0 {
                continue;
            }
            let Ok(outer_wire) = Wire::new(cap_loops[outer].1.clone(), true) else {
                continue;
            };
            let outer_wid = topo.add_wire(outer_wire);
            let mut inner_wids = Vec::new();
            for (&inner, &parent) in &parents {
                if parent != outer {
                    continue;
                }
                let reversed = cap_loops[inner]
                    .1
                    .iter()
                    .rev()
                    .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                    .collect();
                if let Ok(wire) = Wire::new(reversed, true) {
                    inner_wids.push(topo.add_wire(wire));
                }
            }
            let cap = cap_planes[cap_index];
            new_faces.push(Face::new(
                outer_wid,
                inner_wids,
                FaceSurface::Plane {
                    normal: cap.out_normal,
                    d: cap
                        .out_normal
                        .dot(cap_loops[outer].2[0] - Point3::new(0.0, 0.0, 0.0)),
                },
            ));
        }
    }

    for f in new_faces {
        let fid = topo.add_face(f);
        face_ids.push(fid);
        // A synthesised cap has no input source — it is a generated face.
        sources.push(None);
    }
    Ok(())
}

/// Outward arithmetic local to the analytic cap-area qualifier. Unknown
/// arithmetic never becomes an empty interval or a decided orientation.
mod cap_area_math {
    use super::{Point3, Vec3};

    #[derive(Clone, Copy)]
    pub(super) struct I {
        pub(super) lo: f64,
        pub(super) hi: f64,
    }

    impl I {
        pub(super) const fn point(value: f64) -> Self {
            Self {
                lo: value,
                hi: value,
            }
        }
        const fn unknown() -> Self {
            Self {
                lo: f64::NEG_INFINITY,
                hi: f64::INFINITY,
            }
        }
        pub(super) fn finite(self) -> bool {
            self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
        }
        pub(super) fn add(self, other: Self) -> Self {
            if !self.finite() || !other.finite() {
                return Self::unknown();
            }
            let result = Self {
                lo: (self.lo + other.lo).next_down(),
                hi: (self.hi + other.hi).next_up(),
            };
            if result.finite() {
                result
            } else {
                Self::unknown()
            }
        }
        pub(super) fn neg(self) -> Self {
            Self {
                lo: -self.hi,
                hi: -self.lo,
            }
        }
        pub(super) fn sub(self, other: Self) -> Self {
            self.add(other.neg())
        }
        pub(super) fn mul(self, other: Self) -> Self {
            if !self.finite() || !other.finite() {
                return Self::unknown();
            }
            let products = [
                self.lo * other.lo,
                self.lo * other.hi,
                self.hi * other.lo,
                self.hi * other.hi,
            ];
            if products.iter().any(|value| !value.is_finite()) {
                return Self::unknown();
            }
            Self {
                lo: products
                    .into_iter()
                    .fold(f64::INFINITY, f64::min)
                    .next_down(),
                hi: products
                    .into_iter()
                    .fold(f64::NEG_INFINITY, f64::max)
                    .next_up(),
            }
        }
        fn div_positive(self, divisor: f64) -> Self {
            if !self.finite() || !divisor.is_finite() || divisor <= 0.0 {
                return Self::unknown();
            }
            Self {
                lo: (self.lo / divisor).next_down(),
                hi: (self.hi / divisor).next_up(),
            }
        }
        pub(super) fn abs(self) -> Self {
            if !self.finite() {
                return Self::unknown();
            }
            if self.lo <= 0.0 && self.hi >= 0.0 {
                Self {
                    lo: 0.0,
                    hi: self.lo.abs().max(self.hi.abs()),
                }
            } else {
                Self {
                    lo: self.lo.abs().min(self.hi.abs()),
                    hi: self.lo.abs().max(self.hi.abs()),
                }
            }
        }
    }
    pub(super) type V = [I; 3];
    pub(super) fn vector(v: Vec3) -> V {
        v.0.map(I::point)
    }
    pub(super) fn difference(a: Point3, b: Point3) -> V {
        std::array::from_fn(|j| I::point(a.0[j]).sub(I::point(b.0[j])))
    }
    pub(super) fn add(a: V, b: V) -> V {
        std::array::from_fn(|j| a[j].add(b[j]))
    }
    pub(super) fn sub(a: V, b: V) -> V {
        std::array::from_fn(|j| a[j].sub(b[j]))
    }
    pub(super) fn scale(a: V, b: I) -> V {
        a.map(|value| value.mul(b))
    }
    pub(super) fn dot(a: V, b: V) -> I {
        a[0].mul(b[0]).add(a[1].mul(b[1])).add(a[2].mul(b[2]))
    }
    pub(super) fn cross(a: V, b: V) -> V {
        [
            a[1].mul(b[2]).sub(a[2].mul(b[1])),
            a[2].mul(b[0]).sub(a[0].mul(b[2])),
            a[0].mul(b[1]).sub(a[1].mul(b[0])),
        ]
    }
    pub(super) fn norm1(v: V) -> I {
        v[0].abs().add(v[1].abs()).add(v[2].abs())
    }

    /// Range reduction encloses the true 2π. On |x|<=4, degree39/38
    /// sine/cosine series have omitted terms below2e-24;1e-20 encloses
    /// both remainders. Every arithmetic operation is outward rounded.
    pub(super) fn sin_cos(parameter: f64) -> Option<(I, I)> {
        use std::f64::consts::{PI, TAU};
        if !parameter.is_finite() || parameter.abs() > 64.0 * PI {
            return None;
        }
        let turns = ((parameter + PI) / TAU).floor();
        let x = I::point(parameter).sub(
            I {
                lo: TAU.next_down(),
                hi: TAU.next_up(),
            }
            .mul(I::point(turns)),
        );
        if !x.finite() || x.abs().hi > 4.0 {
            return None;
        }
        let square = x.mul(x);
        let (mut sine_term, mut cosine_term) = (x, I::point(1.0));
        let (mut sine, mut cosine) = (sine_term, cosine_term);
        for k in 1..20 {
            sine_term = sine_term
                .mul(square)
                .neg()
                .div_positive(f64::from((2 * k) * (2 * k + 1)));
            cosine_term = cosine_term
                .mul(square)
                .neg()
                .div_positive(f64::from((2 * k) * (2 * k - 1)));
            sine = sine.add(sine_term);
            cosine = cosine.add(cosine_term);
        }
        let remainder = I {
            lo: -1e-20,
            hi: 1e-20,
        };
        let result = (sine.add(remainder), cosine.add(remainder));
        (result.0.finite() && result.1.finite()).then_some(result)
    }
}

/// Analytic signed area of a mixed line/conic cap loop. Stored signed
/// domains and coedge directions retain the full major/minor arc. All sums
/// and local native evaluations are outward bounded; unresolved orientation,
/// unsupported carriers or authority decline into the existing cap policy.
#[allow(clippy::too_many_lines)]
fn analytic_cap_loop_area(
    topo: &Topology,
    edges: &[OrientedEdge],
    cap: CapPlane,
) -> Result<Option<f64>, AlgoError> {
    use cap_area_math::{I, add, cross, difference, dot, norm1, scale, sin_cos, sub, vector};
    let mut has_conic = false;
    for edge in edges {
        has_conic |= matches!(
            topo.edge(edge.edge())?.curve(),
            EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_)
        );
    }
    if !has_conic {
        return Ok(None);
    }
    let Some(first) = edges.first() else {
        return Ok(None);
    };
    let origin = topo.vertex(topo.edge(first.edge())?.start())?.point();
    let normal = vector(cap.normal);
    let outward = vector(cap.out_normal);
    if !dot(normal, normal).sub(I::point(1.0)).abs().finite()
        || dot(normal, normal).sub(I::point(1.0)).abs().hi > 1e-12
        || !dot(outward, outward).sub(I::point(1.0)).abs().finite()
        || dot(outward, outward).sub(I::point(1.0)).abs().hi > 1e-12
        || !norm1(cross(normal, outward)).finite()
        || norm1(cross(normal, outward)).hi > 1e-12
    {
        return Ok(None);
    }
    let mut area_twice = I::point(0.0);
    let mut endpoint_error = I::point(0.0);
    for (index, oriented) in edges.iter().enumerate() {
        let edge = topo.edge(oriented.edge())?;
        let next = edges[(index + 1) % edges.len()];
        let next_edge = topo.edge(next.edge())?;
        let outgoing = if oriented.is_forward() {
            edge.end()
        } else {
            edge.start()
        };
        let incoming = if next.is_forward() {
            next_edge.start()
        } else {
            next_edge.end()
        };
        // The legacy walk connects quantized cells. This analytic integral
        // requires a truly closed source chain, not an omitted junction gap.
        if outgoing != incoming {
            return Ok(None);
        }
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let Ok((mut from, mut to)) = edge.strict_domain() else {
            return Ok(None);
        };
        let (a, b) = if oriented.is_forward() {
            (difference(start, origin), difference(end, origin))
        } else {
            std::mem::swap(&mut from, &mut to);
            (difference(end, origin), difference(start, origin))
        };
        if !norm1(a).finite()
            || !norm1(b).finite()
            || dot(a, normal).abs().hi > MERGE_TOL
            || dot(b, normal).abs().hi > MERGE_TOL
        {
            return Ok(None);
        }
        let conic = match edge.curve() {
            EdgeCurve::Line => None,
            EdgeCurve::Circle(c) => {
                Some((c.center(), c.u_axis(), c.v_axis(), c.radius(), c.radius()))
            }
            EdgeCurve::Ellipse(e) => Some((
                e.center(),
                e.u_axis(),
                e.v_axis(),
                e.semi_major(),
                e.semi_minor(),
            )),
            EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                return Ok(None);
            }
        };
        let contribution = if let Some((center, u, v, r0, r1)) = conic {
            if !r0.is_finite() || !r1.is_finite() || r0 <= 0.0 || r1 <= 0.0 {
                return Ok(None);
            }
            let center = difference(center, origin);
            let u = scale(vector(u), I::point(r0));
            let v = scale(vector(v), I::point(r1));
            let plane_extent = dot(center, normal)
                .abs()
                .add(dot(u, normal).abs())
                .add(dot(v, normal).abs());
            let basis_area = dot(cross(u, v), normal).abs();
            if !plane_extent.finite()
                || plane_extent.hi > MERGE_TOL
                || !basis_area.finite()
                || basis_area.lo <= 0.0
            {
                return Ok(None);
            }
            let (Some((s0, c0)), Some((s1, c1))) = (sin_cos(from), sin_cos(to)) else {
                return Ok(None);
            };
            let native_a = add(center, add(scale(u, c0), scale(v, s0)));
            let native_b = add(center, add(scale(u, c1), scale(v, s1)));
            let mismatch_a = norm1(sub(native_a, a));
            let mismatch_b = norm1(sub(native_b, b));
            if !mismatch_a.finite()
                || !mismatch_b.finite()
                || mismatch_a.hi > MERGE_TOL
                || mismatch_b.hi > MERGE_TOL
            {
                return Ok(None);
            }
            // Enclose the short connectors from stored vertices to the native
            // carrier endpoints, so a gap cannot decide a nearly-zero sign.
            endpoint_error = endpoint_error
                .add(mismatch_a.mul(norm1(native_a)))
                .add(mismatch_b.mul(norm1(native_b)));
            let delta = add(scale(u, c1.sub(c0)), scale(v, s1.sub(s0)));
            add(
                cross(center, delta),
                scale(cross(u, v), I::point(to).sub(I::point(from))),
            )
        } else {
            cross(a, b)
        };
        area_twice = area_twice.add(dot(contribution, outward));
    }
    let error = endpoint_error.mul(norm1(outward));
    if !error.finite() {
        return Ok(None);
    }
    let enclosed = area_twice.add(I {
        lo: -error.hi,
        hi: error.hi,
    });
    if !enclosed.finite() || !(enclosed.lo > 0.0 || enclosed.hi < 0.0) {
        return Ok(None);
    }
    let representative = 0.5 * f64::midpoint(enclosed.lo, enclosed.hi);
    Ok((representative.is_finite() && representative.abs() > 0.0).then_some(representative))
}

fn planar_loop_area(points: &[Point3], normal: Vec3) -> f64 {
    let sum = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .take(points.len())
        .fold(Vec3::new(0.0, 0.0, 0.0), |acc, (a, b)| {
            acc + Vec3::new(a.x(), a.y(), a.z()).cross(Vec3::new(b.x(), b.y(), b.z()))
        });
    sum.dot(normal).abs() * 0.5
}

fn planar_loop_contains(points: &[Point3], point: Point3, normal: Vec3) -> bool {
    let axis = if normal.x().abs() >= normal.y().abs() && normal.x().abs() >= normal.z().abs() {
        0
    } else if normal.y().abs() >= normal.z().abs() {
        1
    } else {
        2
    };
    let project = |p: Point3| match axis {
        0 => (p.y(), p.z()),
        1 => (p.x(), p.z()),
        _ => (p.x(), p.y()),
    };
    let (px, py) = project(point);
    let mut inside = false;
    for (a, b) in points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .take(points.len())
    {
        let ((ax, ay), (bx, by)) = (project(*a), project(*b));
        if (ay > py) != (by > py) && px < (bx - ax) * (py - ay) / (by - ay) + ax {
            inside = !inside;
        }
    }
    inside
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use std::f64::consts::FRAC_PI_2;

    /// A circle and an ellipse are one curve only when the ellipse is that
    /// circle: a tilted cylinder's plane section (an ellipse) sharing both
    /// ends with its cap's rim (a circle) bounds a lens of material, and the
    /// duplicate-edge merge must keep both.
    #[test]
    fn a_circle_is_an_ellipse_only_when_it_is_that_circle() {
        use remus_math::curves::{Circle3D, Ellipse3D};

        let centre = Point3::new(3.0, -2.0, 1.0);
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let circle = EdgeCurve::Circle(Circle3D::new(centre, normal, 4.6).unwrap());
        let same = EdgeCurve::Ellipse(Ellipse3D::new(centre, normal, 4.6, 4.6).unwrap());
        let section = EdgeCurve::Ellipse(Ellipse3D::new(centre, normal, 5.3, 4.6).unwrap());
        let moved = EdgeCurve::Ellipse(
            Ellipse3D::new(centre + Vec3::new(0.0, 0.0, 1e-3), normal, 4.6, 4.6).unwrap(),
        );
        let tilted = EdgeCurve::Ellipse(
            Ellipse3D::new(
                centre,
                Vec3::new(0.0, 1e-6, 1.0).normalize().unwrap(),
                4.6,
                4.6,
            )
            .unwrap(),
        );
        assert!(circle_is_ellipse(&circle, &same, MERGE_TOL));
        assert!(circle_is_ellipse(&same, &circle, MERGE_TOL));
        for other in [&section, &moved, &tilted] {
            assert!(!circle_is_ellipse(&circle, other, MERGE_TOL));
            assert!(!circle_is_ellipse(other, &circle, MERGE_TOL));
        }
        assert!(!circle_is_ellipse(&circle, &circle, MERGE_TOL));

        // These curves share the two ends of a diameter, yet the tilt
        // separates their midpoints by 5e-7 model units.
        let rim = EdgeCurve::Circle(Circle3D::new(centre, normal, 1000.0).unwrap());
        let large = EdgeCurve::Ellipse(
            Ellipse3D::new(centre, Vec3::new(0.0, 5e-10, 1.0), 1000.0, 1000.0).unwrap(),
        );
        assert!(!circle_is_ellipse(&rim, &large, MERGE_TOL));
        assert!(!circle_is_ellipse(&large, &rim, MERGE_TOL));
    }

    /// A whole torus is bounded by its exact reach, `R·|(x·e, y·e)| + r`
    /// along each axis `e`. A ring of radius 1e5 tilted by 1e-8 about x
    /// reaches `R·sin 1e-8 + r = 2.001` above its centre; read as
    /// `R·√(1 − (a·e)²) + r` the tilt rounded away (`a·e` is 1.0 in floating
    /// point) and the reach was 2.0, so a cavity near the top of the tube
    /// fell outside the region's box (#2319 review).
    #[test]
    fn a_whole_torus_box_keeps_a_tilt_below_rounding() {
        use remus_math::surfaces::ToroidalSurface;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::Wire;

        let (big_r, r, tilt) = (1e5, 2.0, 1e-8_f64);
        let torus = ToroidalSurface::with_axis_and_ref_dir(
            Point3::new(0.0, 0.0, 0.0),
            big_r,
            r,
            Vec3::new(0.0, -tilt.sin(), tilt.cos()),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let axis_z = torus.z_axis().z();
        assert!(
            1.0 - axis_z * axis_z <= 0.0,
            "the tilt is below the axis's rounding: √(1 − a_z²) reads no tilt"
        );
        let mut topo = Topology::new();
        let vertex = topo.add_vertex(Vertex::new(torus.evaluate(0.0, 0.0), 1e-7));
        let a = topo.add_edge(remus_topology::edge::Edge::new(
            vertex,
            vertex,
            EdgeCurve::Line,
        ));
        let b = topo.add_edge(remus_topology::edge::Edge::new(
            vertex,
            vertex,
            EdgeCurve::Line,
        ));
        let wire = Wire::new(
            vec![
                OrientedEdge::new(a, true),
                OrientedEdge::new(b, true),
                OrientedEdge::new(a, false),
                OrientedEdge::new(b, false),
            ],
            true,
        )
        .unwrap();
        let wire = topo.add_wire(wire);
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(torus)));

        let (lo, hi) = shell_bounds(&topo, &[face]).unwrap();
        let reach_z = big_r * tilt.sin() + r;
        assert!(
            (hi[2] - reach_z).abs() < 1e-9,
            "top {} for {reach_z}",
            hi[2]
        );
        assert!(
            (lo[2] + reach_z).abs() < 1e-9,
            "bottom {} for {}",
            lo[2],
            -reach_z
        );
        let reach_y = big_r * tilt.cos() + r;
        assert!(
            (hi[1] - reach_y).abs() < 1e-9 * big_r,
            "y {} for {reach_y}",
            hi[1]
        );
        assert!((hi[0] - (big_r + r)).abs() < 1e-9 * big_r, "x {}", hi[0]);
        // A 2e-4 box cavity near the top of the tube at y = R lies in it.
        let cavity = ([-1e-4, big_r - 1e-4, 2.0004], [1e-4, big_r + 1e-4, 2.0006]);
        assert!(bounds_enclose((lo, hi), cavity));
    }

    #[test]
    fn planar_cap_loop_nesting_distinguishes_holes_and_disjoint_caps() {
        let square = |min: f64, max: f64| {
            vec![
                Point3::new(min, min, 0.0),
                Point3::new(max, min, 0.0),
                Point3::new(max, max, 0.0),
                Point3::new(min, max, 0.0),
            ]
        };
        let outer = square(-2.0, 2.0);
        let hole = square(-1.0, 1.0);
        let disjoint = square(3.0, 4.0);
        let normal = Vec3::new(0.0, 0.0, 1.0);

        assert!(planar_loop_contains(&outer, hole[0], normal));
        assert!(!planar_loop_contains(&outer, disjoint[0], normal));
        assert!(planar_loop_area(&outer, normal) > planar_loop_area(&hole, normal));
    }

    #[test]
    fn tiny_spherical_rim_requires_a_resolved_section_radius() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::SphericalSurface;
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};

        let read = |half: f64, radius: f64| {
            let mut t = Topology::new();
            let c = Circle3D::new(Point3::new(0., 0., 0.), Vec3::new(0., 0., 1.), radius).unwrap();
            let v = t.add_vertex(Vertex::new(c.evaluate(0.), MERGE_TOL));
            let mut e = Edge::new(v, v, EdgeCurve::Circle(c));
            e.set_trim(Some((0., TAU)));
            let e = t.add_edge(e);
            let caps = [-half, half].map(|z| {
                let w = t.add_wire(Wire::new(vec![OrientedEdge::new(e, z < 0.)], true).unwrap());
                let s = SphericalSurface::new(Point3::new(0., 0., z), 1.).unwrap();
                t.add_face(Face::new(w, vec![], FaceSurface::Sphere(s)))
            });
            sphere_pair_orientation(&t, &caps)
        };
        // Slant radii alone cannot distinguish this false rim from one
        // more than a thousand times larger.
        assert_eq!(read(1. - 2_f64.powi(-46), 1e-10), None);
        let half = 1. - 2_f64.powi(-22);
        let radius = ((1. - half) * (1. + half)).sqrt();
        assert_eq!(read(half, radius), Some(true));
        assert_eq!(read(half, radius + 4e-11), None);
    }

    #[test]
    fn sphere_pair_orientation_distinguishes_cavities_and_declines_broken_rims() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::SphericalSurface;
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};

        // Radius-five spheres centred at z = ±3 meet at radius four.
        // Reverse the parameter range too to test the stored traversal.
        for descending in [false, true] {
            let mut topo = Topology::new();
            let circle =
                Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 4.0).unwrap();
            let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), MERGE_TOL));
            let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
            edge.set_trim(Some(if descending { (TAU, 0.0) } else { (0.0, TAU) }));
            let edge = topo.add_edge(edge);
            let mut cap = |z, positive, reversed| {
                let wire = topo.add_wire(
                    Wire::new(vec![OrientedEdge::new(edge, positive != descending)], true).unwrap(),
                );
                let sphere = SphericalSurface::new(Point3::new(0.0, 0.0, z), 5.0).unwrap();
                let mut face = Face::new(wire, vec![], FaceSurface::Sphere(sphere));
                face.set_reversed(reversed);
                topo.add_face(face)
            };
            let lower = cap(-3.0, false, false);
            let tool = cap(3.0, false, true);
            let upper = cap(3.0, false, false);
            let broken = cap(3.0, true, true);
            let lens = cap(-3.0, true, false);
            let off = cap(3.1, false, true);
            for pair in [[lower, tool], [lens, upper]] {
                assert_eq!(sphere_pair_orientation(&topo, &pair), Some(true));
                for id in pair {
                    let face = topo.face_mut(id).unwrap();
                    face.set_reversed(!face.is_reversed());
                }
                assert_eq!(sphere_pair_orientation(&topo, &pair), Some(false));
                for id in pair {
                    let face = topo.face_mut(id).unwrap();
                    face.set_reversed(!face.is_reversed());
                }
            }
            assert_eq!(sphere_pair_orientation(&topo, &[lower, broken]), None);
            assert_eq!(sphere_pair_orientation(&topo, &[lower, off]), None);
            assert_eq!(sphere_pair_orientation(&topo, &[lower]), None);

            // A shear preserves the cross product and both ends of
            // this closed edge but its middle leaves the sphere.
            let EdgeCurve::Circle(c) = topo.edge(edge).unwrap().curve() else {
                unreachable!()
            };
            let skew = Circle3D::with_axes(
                c.center(),
                c.normal(),
                c.radius(),
                c.u_axis(),
                c.v_axis() + c.u_axis(),
            )
            .unwrap();
            topo.edge_mut(edge)
                .unwrap()
                .set_curve(EdgeCurve::Circle(skew));
            assert_eq!(sphere_pair_orientation(&topo, &[lower, tool]), None);
        }
    }

    #[test]
    fn shell_outward_orientation_outward_cube_is_growth() {
        let mut topo = Topology::new();
        let solid = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
        let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        assert_eq!(
            shell_is_outward_oriented(&topo, &faces),
            Some(true),
            "a standard outward cube shell must read outward (growth)"
        );
    }

    /// Mutation survivor (2026-09-06): the `points.len() < 3` guard in
    /// `wire_surface_alignment` flipped to `>` and no algo-package test
    /// noticed, because the only coverage was an operations fixture. A
    /// quarter cylinder patch must get a signed alignment that negates
    /// under wire reversal, and a lone line edge must decline.
    /// B38: a sphere disc bounded by ONE closed edge (the sphere-in-tube disc
    /// of a sphere–torus intersect) is a loop the 3D oracle declines, so the
    /// chart must sign it, and reversal must negate the sign. A latitude
    /// circle winds the chart's longitude and must decline instead.
    #[test]
    fn sphere_chart_area_signs_a_closed_disc_rim_and_declines_a_latitude() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::SphericalSurface;
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};

        let center = Point3::new(170.0, -230.0, 310.0);
        let radius = 7.0;
        let axis = Vec3::new(0.2, 0.4, 1.0).normalize().unwrap();
        let sphere = SphericalSurface::with_axis(center, radius, axis).unwrap();
        let surface = FaceSurface::Sphere(sphere.clone());
        // A small circle about a direction well clear of both poles, and a
        // latitude circle about the polar axis.
        let disc_axis = Vec3::new(1.0, -0.3, 0.1).normalize().unwrap();
        for (direction, latitude, winds) in [(disc_axis, 0.8_f64, false), (axis, 0.4, true)] {
            let circle = Circle3D::new(
                center + direction * (radius * latitude),
                direction,
                radius * (1.0 - latitude * latitude).sqrt(),
            )
            .unwrap();
            let mut topo = Topology::new();
            let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), MERGE_TOL));
            let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
            edge.set_trim(Some((0.0, std::f64::consts::TAU)));
            let edge = topo.add_edge(edge);
            let forward =
                topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
            let backward =
                topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, false)], true).unwrap());
            // The 3D oracle cannot read a one-edge closed rim either way.
            assert_eq!(
                wire_surface_alignment(&topo, forward, &surface).unwrap(),
                None
            );
            let a = sphere_wire_chart_area(&topo, forward, &sphere).unwrap();
            let b = sphere_wire_chart_area(&topo, backward, &sphere).unwrap();
            if winds {
                assert_eq!((a, b), (None, None));
            } else {
                // Counter-clockwise about the cap's outward axis bounds the cap.
                assert!(a.unwrap() > 0.0, "{a:?}");
                assert!(b.unwrap() < 0.0, "{b:?}");
            }
        }
    }

    #[test]
    fn wire_surface_alignment_signs_a_cylinder_patch_and_declines_under_three_samples() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::CylindricalSurface;
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};

        let mut topo = Topology::new();
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let surface = FaceSurface::Cylinder(
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), axis, 1.0).unwrap(),
        );
        let bottom = Circle3D::new(Point3::new(0.0, 0.0, 0.0), axis, 1.0).unwrap();
        let top = Circle3D::new(Point3::new(0.0, 0.0, 2.0), axis, 1.0).unwrap();
        let p00 = bottom.evaluate(0.0);
        let p10 = bottom.evaluate(std::f64::consts::FRAC_PI_2);
        let p01 = top.evaluate(0.0);
        let p11 = top.evaluate(std::f64::consts::FRAC_PI_2);
        let [v00, v10, v01, v11] =
            [p00, p10, p01, p11].map(|p| topo.add_vertex(Vertex::new(p, MERGE_TOL)));
        let arc = |topo: &mut Topology, a, b, circle: &Circle3D| {
            let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
            edge.set_trim(Some((0.0, std::f64::consts::FRAC_PI_2)));
            topo.add_edge(edge)
        };
        let line = |topo: &mut Topology, a, b| {
            let mut edge = Edge::new(a, b, EdgeCurve::Line);
            edge.set_trim(Some((0.0, 1.0)));
            topo.add_edge(edge)
        };
        let e_bottom = arc(&mut topo, v00, v10, &bottom);
        let e_right = line(&mut topo, v10, v11);
        let e_top = arc(&mut topo, v01, v11, &top);
        let e_left = line(&mut topo, v00, v01);
        let forward = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(e_bottom, true),
                    OrientedEdge::new(e_right, true),
                    OrientedEdge::new(e_top, false),
                    OrientedEdge::new(e_left, false),
                ],
                true,
            )
            .unwrap(),
        );
        let reversed = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(e_left, true),
                    OrientedEdge::new(e_top, true),
                    OrientedEdge::new(e_right, false),
                    OrientedEdge::new(e_bottom, false),
                ],
                true,
            )
            .unwrap(),
        );
        let a = wire_surface_alignment(&topo, forward, &surface)
            .unwrap()
            .expect("a quarter patch has a signed alignment");
        let b = wire_surface_alignment(&topo, reversed, &surface)
            .unwrap()
            .expect("the reversed patch has a signed alignment");
        assert!(a.abs() > 1e-6, "{a}");
        assert!((a + b).abs() <= 1e-9 * a.abs(), "{a} vs {b}");

        let lone = line(&mut topo, v00, v01);
        let open = topo.add_wire(Wire::new(vec![OrientedEdge::new(lone, true)], false).unwrap());
        assert_eq!(wire_surface_alignment(&topo, open, &surface).unwrap(), None);
    }

    #[test]
    fn sphere_equator_alignment_declines_the_center_singularity_but_signs_caps() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::SphericalSurface;
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};

        let center = Point3::new(170.0, -230.0, 310.0);
        let axis = Vec3::new(0.2, 0.4, 1.0).normalize().unwrap();
        let sphere = SphericalSurface::with_axis(center, 735.0, axis).unwrap();
        for latitude in [0.0_f64, 0.4] {
            let mut topo = Topology::new();
            let circle = Circle3D::new(
                center + axis * (735.0 * latitude),
                axis,
                735.0 * (1.0 - latitude * latitude).sqrt(),
            )
            .unwrap();
            let vertices: Vec<_> = (0..4)
                .map(|i| {
                    topo.add_vertex(Vertex::new(
                        circle.evaluate(f64::from(i) * PI / 2.0),
                        MERGE_TOL,
                    ))
                })
                .collect();
            let edges = (0..4)
                .map(|i| {
                    let mut edge = Edge::new(
                        vertices[i],
                        vertices[(i + 1) % 4],
                        EdgeCurve::Circle(circle.clone()),
                    );
                    edge.set_trim(Some((i as f64 * PI / 2.0, (i + 1) as f64 * PI / 2.0)));
                    OrientedEdge::new(topo.add_edge(edge), true)
                })
                .collect();
            let wire = topo.add_wire(Wire::new(edges, true).unwrap());
            let reversed = reverse_wire(&mut topo, wire).unwrap();
            let surface = FaceSurface::Sphere(sphere.clone());
            let forward = wire_surface_alignment(&topo, wire, &surface).unwrap();
            let backward = wire_surface_alignment(&topo, reversed, &surface).unwrap();
            if latitude == 0.0 {
                assert_eq!(forward, None);
                assert_eq!(backward, None);
            } else {
                assert!(forward.unwrap() > 0.0);
                assert!(backward.unwrap() < 0.0);
            }
        }
    }

    #[test]
    fn line_refinement_preserves_a_separated_analytic_hole() {
        use remus_math::curves::Circle3D;
        use remus_topology::{
            edge::{Edge, EdgeCurve},
            face::{Face, FaceSurface},
            vertex::Vertex,
            wire::Wire,
        };

        for gap in [0.0, 0.5 * MERGE_TOL, 5.0 * MERGE_TOL] {
            let mut topo = Topology::new();
            let points = [
                Point3::new(0.0, -2.0, 0.0),
                Point3::new(2.0, -2.0, 0.0),
                Point3::new(2.0, 2.0, 0.0),
                Point3::new(0.0, 2.0, 0.0),
            ];
            let vertices: Vec<_> = points
                .into_iter()
                .map(|p| topo.add_vertex(Vertex::new(p, MERGE_TOL)))
                .collect();
            let edges: Vec<_> = (0..4)
                .map(|i| {
                    let id = topo.add_edge(Edge::new(
                        vertices[i],
                        vertices[(i + 1) % 4],
                        EdgeCurve::Line,
                    ));
                    OrientedEdge::new(id, true)
                })
                .collect();
            let outer = topo.add_wire(Wire::new(edges, true).unwrap());
            let circle = Circle3D::new(
                Point3::new(0.5 + gap, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                0.5,
            )
            .unwrap();
            let seam_point = Point3::new(gap, 0.0, 0.0);
            let seam = topo.add_vertex(Vertex::new(seam_point, MERGE_TOL));
            let start = circle.project(seam_point);
            let mut edge = Edge::new(seam, seam, EdgeCurve::Circle(circle));
            edge.set_trim(Some((start, start + std::f64::consts::TAU)));
            let edge = topo.add_edge(edge);
            let inner =
                topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
            let face = topo.add_face(Face::new(
                outer,
                vec![inner],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    d: 0.0,
                },
            ));
            let mut faces = [face];
            split_edges_at_collinear_vertices(
                &mut topo,
                &mut faces,
                &mut super::super::split_types::EdgeLineageLog::default(),
            )
            .unwrap();
            let count = topo
                .wire(topo.face(faces[0]).unwrap().outer_wire())
                .unwrap()
                .edges()
                .len();
            assert_eq!(count, if gap <= MERGE_TOL { 5 } else { 4 }, "gap={gap:e}");
        }
    }

    #[test]
    fn closed_circle_splits_at_matching_mate_vertices() {
        // A full-circle rim on one face vs the SAME circle split into three
        // arcs on the mate face (a pad bore whose rim crosses other faces).
        // The refinement must split the full circle at the mate's vertices so
        // the duplicate merge can pair the two partitions.
        use remus_math::curves::Circle3D;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::{Face, FaceSurface};
        use remus_topology::wire::Wire;

        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };

        // Face A: disc bounded by the full circle (one closed edge).
        let seam = topo.add_vertex(remus_topology::vertex::Vertex::new(
            circle.evaluate(0.0),
            1e-7,
        ));
        let mut full_edge = Edge::new(seam, seam, EdgeCurve::Circle(circle.clone()));
        full_edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let full = topo.add_edge(full_edge);
        let wire_a = topo.add_wire(Wire::new(vec![OrientedEdge::new(full, true)], true).unwrap());
        let face_a = topo.add_face(Face::new(wire_a, vec![], plane.clone()));

        // Face B: the same circle as three arcs split at 0, 2π/3, 4π/3.
        let thirds = std::f64::consts::TAU / 3.0;
        let v0 = topo.add_vertex(remus_topology::vertex::Vertex::new(
            circle.evaluate(0.0),
            1e-7,
        ));
        let v1 = topo.add_vertex(remus_topology::vertex::Vertex::new(
            circle.evaluate(thirds),
            1e-7,
        ));
        let v2 = topo.add_vertex(remus_topology::vertex::Vertex::new(
            circle.evaluate(2.0 * thirds),
            1e-7,
        ));
        let mut oes = Vec::new();
        for ((a, b), trim) in [(v0, v1), (v1, v2), (v2, v0)].into_iter().zip([
            (0.0, thirds),
            (thirds, 2.0 * thirds),
            (2.0 * thirds, std::f64::consts::TAU),
        ]) {
            let mut arc = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
            arc.set_trim(Some(trim));
            let e = topo.add_edge(arc);
            oes.push(OrientedEdge::new(e, true));
        }
        let wire_b = topo.add_wire(Wire::new(oes, true).unwrap());
        let face_b = topo.add_face(Face::new(wire_b, vec![], plane));

        let mut face_ids = vec![face_a, face_b];
        split_arc_edges_at_collinear_vertices(
            &mut topo,
            &mut face_ids,
            &mut crate::builder::split_types::EdgeLineageLog::default(),
        )
        .unwrap();
        merge_duplicate_edges(&mut topo, &mut face_ids).unwrap();

        let keys_a = face_edge_keys(&topo, face_ids[0]).unwrap();
        let keys_b = face_edge_keys(&topo, face_ids[1]).unwrap();
        assert_eq!(keys_a.len(), 3, "full circle must split into 3 arcs");
        let mut ka = keys_a;
        let mut kb = keys_b;
        ka.sort_unstable();
        kb.sort_unstable();
        assert_eq!(ka, kb, "the two partitions must pair edge-for-edge");
    }

    #[test]
    fn closed_circle_with_single_cut_vertex_stays_whole() {
        // A lone vertex that only touches the circle (no arc of the same
        // circle ends there) is no partition to match: the refinement must
        // leave the circle whole.
        use remus_math::curves::Circle3D;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::{Face, FaceSurface};
        use remus_topology::wire::Wire;

        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let seam = topo.add_vertex(remus_topology::vertex::Vertex::new(
            circle.evaluate(0.0),
            1e-7,
        ));
        let mut full_edge = Edge::new(seam, seam, EdgeCurve::Circle(circle.clone()));
        full_edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let full = topo.add_edge(full_edge);
        let wire_a = topo.add_wire(Wire::new(vec![OrientedEdge::new(full, true)], true).unwrap());
        let face_a = topo.add_face(Face::new(wire_a, vec![], plane.clone()));

        // A lone vertex on the circle, referenced by an unrelated line edge.
        let v_on = topo.add_vertex(remus_topology::vertex::Vertex::new(
            circle.evaluate(std::f64::consts::PI),
            1e-7,
        ));
        let v_off = topo.add_vertex(remus_topology::vertex::Vertex::new(
            Point3::new(5.0, 5.0, 0.0),
            1e-7,
        ));
        let line = topo.add_edge(Edge::new(v_on, v_off, EdgeCurve::Line));
        let back = topo.add_edge(Edge::new(v_off, v_on, EdgeCurve::Line));
        let wire_b = topo.add_wire(
            Wire::new(
                vec![OrientedEdge::new(line, true), OrientedEdge::new(back, true)],
                true,
            )
            .unwrap(),
        );
        let face_b = topo.add_face(Face::new(wire_b, vec![], plane));

        let mut face_ids = vec![face_a, face_b];
        split_arc_edges_at_collinear_vertices(
            &mut topo,
            &mut face_ids,
            &mut crate::builder::split_types::EdgeLineageLog::default(),
        )
        .unwrap();

        let keys_a = face_edge_keys(&topo, face_ids[0]).unwrap();
        assert_eq!(keys_a.len(), 1, "single-cut circle must stay whole");
    }

    #[test]
    fn closed_circle_with_offset_seam_splits_into_single_revolution() {
        // Seam at pi, cuts at pi/2 and 3pi/2: the sub-arc spans must be
        // anchored at the seam, or they overlap past one revolution. The
        // three arcs must partition the rim exactly (total sweep TAU) and
        // pair with the mate's partition, which shares the seam vertex.
        use remus_math::curves::Circle3D;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::{Face, FaceSurface};
        use remus_topology::wire::Wire;

        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let pi = std::f64::consts::PI;
        let seam = topo.add_vertex(remus_topology::vertex::Vertex::new(
            circle.evaluate(pi),
            1e-7,
        ));
        let mut full_edge = Edge::new(seam, seam, EdgeCurve::Circle(circle.clone()));
        full_edge.set_trim(Some((pi, pi + std::f64::consts::TAU)));
        let full = topo.add_edge(full_edge);
        let wire_a = topo.add_wire(Wire::new(vec![OrientedEdge::new(full, true)], true).unwrap());
        let face_a = topo.add_face(Face::new(wire_a, vec![], plane.clone()));

        let vs = topo.add_vertex(remus_topology::vertex::Vertex::new(
            circle.evaluate(pi),
            1e-7,
        ));
        let v1 = topo.add_vertex(remus_topology::vertex::Vertex::new(
            circle.evaluate(pi / 2.0),
            1e-7,
        ));
        let v2 = topo.add_vertex(remus_topology::vertex::Vertex::new(
            circle.evaluate(3.0 * pi / 2.0),
            1e-7,
        ));
        let mut oes = Vec::new();
        for ((a, b), trim) in [(vs, v2), (v2, v1), (v1, vs)].into_iter().zip([
            (pi, 1.5 * pi),
            (1.5 * pi, 2.5 * pi),
            (2.5 * pi, 3.0 * pi),
        ]) {
            let mut arc = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
            arc.set_trim(Some(trim));
            let e = topo.add_edge(arc);
            oes.push(OrientedEdge::new(e, true));
        }
        let wire_b = topo.add_wire(Wire::new(oes, true).unwrap());
        let face_b = topo.add_face(Face::new(wire_b, vec![], plane));

        let mut face_ids = vec![face_a, face_b];
        split_arc_edges_at_collinear_vertices(
            &mut topo,
            &mut face_ids,
            &mut crate::builder::split_types::EdgeLineageLog::default(),
        )
        .unwrap();
        merge_duplicate_edges(&mut topo, &mut face_ids).unwrap();

        let mut ka = face_edge_keys(&topo, face_ids[0]).unwrap();
        let mut kb = face_edge_keys(&topo, face_ids[1]).unwrap();
        assert_eq!(ka.len(), 3, "offset-seam circle must split into 3 arcs");
        ka.sort_unstable();
        kb.sort_unstable();
        assert_eq!(ka, kb, "seam-anchored partitions must pair edge-for-edge");
    }

    #[test]
    fn closed_ellipse_splits_at_matching_mate_vertices() {
        use remus_math::curves::Ellipse3D;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::{Face, FaceSurface};
        use remus_topology::wire::Wire;

        let mut topo = Topology::new();
        let ellipse = Ellipse3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            1.5,
        )
        .unwrap();
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let seam = topo.add_vertex(remus_topology::vertex::Vertex::new(
            ellipse.evaluate(0.0),
            1e-7,
        ));
        let mut full_edge = Edge::new(seam, seam, EdgeCurve::Ellipse(ellipse.clone()));
        full_edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let full = topo.add_edge(full_edge);
        let wire_a = topo.add_wire(Wire::new(vec![OrientedEdge::new(full, true)], true).unwrap());
        let face_a = topo.add_face(Face::new(wire_a, vec![], plane.clone()));

        let thirds = std::f64::consts::TAU / 3.0;
        let v0 = topo.add_vertex(remus_topology::vertex::Vertex::new(
            ellipse.evaluate(0.0),
            1e-7,
        ));
        let v1 = topo.add_vertex(remus_topology::vertex::Vertex::new(
            ellipse.evaluate(thirds),
            1e-7,
        ));
        let v2 = topo.add_vertex(remus_topology::vertex::Vertex::new(
            ellipse.evaluate(2.0 * thirds),
            1e-7,
        ));
        let mut oes = Vec::new();
        for ((a, b), trim) in [(v0, v1), (v1, v2), (v2, v0)].into_iter().zip([
            (0.0, thirds),
            (thirds, 2.0 * thirds),
            (2.0 * thirds, std::f64::consts::TAU),
        ]) {
            let mut arc = Edge::new(a, b, EdgeCurve::Ellipse(ellipse.clone()));
            arc.set_trim(Some(trim));
            let e = topo.add_edge(arc);
            oes.push(OrientedEdge::new(e, true));
        }
        let wire_b = topo.add_wire(Wire::new(oes, true).unwrap());
        let face_b = topo.add_face(Face::new(wire_b, vec![], plane));

        let mut face_ids = vec![face_a, face_b];
        split_arc_edges_at_collinear_vertices(
            &mut topo,
            &mut face_ids,
            &mut crate::builder::split_types::EdgeLineageLog::default(),
        )
        .unwrap();
        merge_duplicate_edges(&mut topo, &mut face_ids).unwrap();

        let mut ka = face_edge_keys(&topo, face_ids[0]).unwrap();
        let mut kb = face_edge_keys(&topo, face_ids[1]).unwrap();
        assert_eq!(ka.len(), 3, "full ellipse must split into 3 arcs");
        ka.sort_unstable();
        kb.sort_unstable();
        assert_eq!(ka, kb, "ellipse partitions must pair edge-for-edge");
    }

    #[test]
    fn shell_outward_orientation_inward_cube_is_rejected() {
        // A single INWARD shell (every face reversed, normals point in — the
        // "Cut leaving only a cavity" case Greptile flagged) must NOT read as
        // growth, or `perform_areas` would invert it into a solid.
        let mut topo = Topology::new();
        let solid = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
        let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        for &fid in &faces {
            let reversed = topo.face(fid).unwrap().is_reversed();
            if let Ok(f) = topo.face_mut(fid) {
                f.set_reversed(!reversed);
            }
        }
        assert_eq!(
            shell_is_outward_oriented(&topo, &faces),
            Some(false),
            "an all-faces-reversed (inward) cube shell must read inward (rejected)"
        );
    }

    /// The three faces of a cylinder of `radius` and `height` on `base`, as
    /// `make_cylinder` builds them: a wall between two rim circles with one
    /// seam, and a disc inside each rim. `inward` reverses every face, which
    /// is how a boolean leaves the shell of a void.
    fn cylinder_shell(
        topo: &mut Topology,
        base: Point3,
        radius: f64,
        height: f64,
        inward: bool,
    ) -> Vec<FaceId> {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::CylindricalSurface;
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};

        let axis = Vec3::new(0.0, 0.0, 1.0);
        let top = base + axis * height;
        let rim = |topo: &mut Topology, centre: Point3| {
            let circle = Circle3D::new(centre, axis, radius).unwrap();
            let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), MERGE_TOL));
            let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
            edge.set_trim(Some((0.0, TAU)));
            (vertex, topo.add_edge(edge))
        };
        let (v_bottom, e_bottom) = rim(topo, base);
        let (v_top, e_top) = rim(topo, top);
        let mut seam = Edge::new(v_bottom, v_top, EdgeCurve::Line);
        seam.set_trim(Some((0.0, 1.0)));
        let seam = topo.add_edge(seam);

        let wire = |topo: &mut Topology, edges: Vec<OrientedEdge>| {
            topo.add_wire(Wire::new(edges, true).unwrap())
        };
        let wall = wire(
            topo,
            vec![
                OrientedEdge::new(e_bottom, true),
                OrientedEdge::new(seam, true),
                OrientedEdge::new(e_top, false),
                OrientedEdge::new(seam, false),
            ],
        );
        let floor = wire(topo, vec![OrientedEdge::new(e_bottom, false)]);
        let lid = wire(topo, vec![OrientedEdge::new(e_top, true)]);
        let plane = |normal: Vec3, on: Point3| FaceSurface::Plane {
            normal,
            d: normal.dot(Vec3::new(on.x(), on.y(), on.z())),
        };
        [
            (
                wall,
                FaceSurface::Cylinder(CylindricalSurface::new(base, axis, radius).unwrap()),
            ),
            (floor, plane(-axis, base)),
            (lid, plane(axis, top)),
        ]
        .into_iter()
        .map(|(wire, surface)| {
            let mut face = Face::new(wire, vec![], surface);
            face.set_reversed(inward);
            topo.add_face(face)
        })
        .collect()
    }

    /// A small cavity on the inside of a large ring. Its two curved
    /// walls are only 0.0001 apart at the caps. Measuring the sampled
    /// flux about the axis, almost 10000 units away, flips its sign.
    #[test]
    fn a_small_torus_patch_keeps_a_cavity_inside_a_large_ring() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::{CylindricalSurface, ToroidalSurface};
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};

        let major = 10_000.0;
        let (h, c) = 0.5_f64.sin_cos();
        let inner = major - c;
        let outer = inner + 0.0001;
        let (u0, u1) = (0.25 / 9999.0, 1.25 / 9999.0);
        let radial = |u: f64| Vec3::new(u.cos(), u.sin(), 0.0);
        let (x, y, z) = (
            radial(0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        for base in [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(25_000.0, -500.0, 200.0),
        ] {
            let mut topo = Topology::new();
            let centre = base - x * (major - 1.0);
            let torus = ToroidalSurface::new(centre, major, 1.0).unwrap();
            let cylinder = CylindricalSurface::new(centre, z, outer).unwrap();
            // At each cap connect the torus rim radially to the cylinder.
            let add_edge = |a, b, curve, trim| {
                let mut e = Edge::new(a, b, curve);
                e.set_trim(Some(trim));
                e
            };
            let mut rim = |height: f64, radius: f64| {
                let circle = Circle3D::with_axes(centre + z * height, z, radius, x, y).unwrap();
                let [a, b] =
                    [u0, u1].map(|u| topo.add_vertex(Vertex::new(circle.evaluate(u), MERGE_TOL)));
                let arc = topo.add_edge(add_edge(a, b, EdgeCurve::Circle(circle), (u0, u1)));
                ([a, b], arc)
            };
            let (it, inner_top) = rim(h, inner);
            let (ib, inner_bottom) = rim(-h, inner);
            let (ot, outer_top) = rim(h, outer);
            let (ob, outer_bottom) = rim(-h, outer);
            let [
                (arc_l, wall_l, top_l, bottom_l),
                (arc_r, wall_r, top_r, bottom_r),
            ] = [0, 1].map(|i| {
                let r = radial([u0, u1][i]);
                let circle =
                    Circle3D::with_axes(centre + r * major, r.cross(z), 1.0, r, z).unwrap();
                let arc = topo.add_edge(add_edge(
                    it[i],
                    ib[i],
                    EdgeCurve::Circle(circle),
                    (PI - 0.5, PI + 0.5),
                ));
                let mut line = |a, b| topo.add_edge(add_edge(a, b, EdgeCurve::Line, (0.0, 1.0)));
                (
                    arc,
                    line(ob[i], ot[i]),
                    line(it[i], ot[i]),
                    line(ib[i], ob[i]),
                )
            });
            let plane = |normal: Vec3, point: Point3| FaceSurface::Plane {
                normal,
                d: normal.dot(Vec3::new(point.x(), point.y(), point.z())),
            };
            let f = |id| OrientedEdge::new(id, true);
            let b = |id| OrientedEdge::new(id, false);
            let mut face = |surface, edges: [OrientedEdge; 4]| {
                let wire = topo.add_wire(Wire::new(edges.to_vec(), true).unwrap());
                let mut face = Face::new(wire, vec![], surface);
                face.set_reversed(true);
                topo.add_face(face)
            };
            let cavity = vec![
                face(
                    FaceSurface::Torus(torus),
                    [f(inner_top), f(arc_r), b(inner_bottom), b(arc_l)],
                ),
                face(
                    FaceSurface::Cylinder(cylinder),
                    [f(outer_bottom), f(wall_r), b(outer_top), b(wall_l)],
                ),
                face(
                    plane(z, centre + z * h),
                    [b(inner_top), f(top_l), f(outer_top), b(top_r)],
                ),
                face(
                    plane(-z, centre - z * h),
                    [f(inner_bottom), f(bottom_r), b(outer_bottom), b(bottom_l)],
                ),
                face(
                    plane(radial(u0).cross(z), centre),
                    [f(arc_l), f(bottom_l), f(wall_l), b(top_l)],
                ),
                face(
                    plane(z.cross(radial(u1)), centre),
                    [b(arc_r), f(top_r), b(wall_r), b(bottom_r)],
                ),
            ];
            assert!(shell_is_closed(&topo, &cavity));
            assert!(shell_orientation_is_consistent(&topo, &cavity));
            assert!(corner_fan(&topo, &cavity).volume < 0.0);
            let blank = cylinder_shell(&mut topo, base - z, 2.0, 2.0, false);
            let (growth, holes) = perform_areas(&topo, &[blank.clone(), cavity.clone()]);
            assert_eq!(holes, [cavity], "at {base:?}");
            assert_eq!(growth, [blank]);
        }
    }

    /// #2031: a wall between two rims and a disc inside one circle have
    /// fewer than three corners, so the corner fan reads a whole cylinder as
    /// exactly zero whichever way it faces. Among several shells that zero
    /// was filed as an outer lump. The void's shell must be a hole and a
    /// separate cylinder lump must stay growth, wherever the body is.
    #[test]
    fn a_cylinder_among_several_shells_is_filed_by_its_orientation() {
        for offset in [
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(5000.0, -3000.0, 800.0),
            Vec3::new(-2.0e5, 1.0e5, 3.0e5),
        ] {
            let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z) + offset;
            for inward in [true, false] {
                let mut topo = Topology::new();
                let cube = remus_topology::test_utils::make_unit_cube_manifold_at(
                    &mut topo,
                    offset.x(),
                    offset.y(),
                    offset.z(),
                );
                let cube = remus_topology::explorer::solid_faces(&topo, cube).unwrap();
                // A void inside the cube, or a lump beside it.
                let base = if inward {
                    at(0.5, 0.5, 0.25)
                } else {
                    at(3.0, 0.5, 0.25)
                };
                let cylinder = cylinder_shell(&mut topo, base, 0.2, 0.5, inward);

                assert_eq!(
                    signed_volume_of_shell(&topo, &cylinder).to_bits(),
                    0.0_f64.to_bits(),
                    "the corner fan reads no face of a cylinder"
                );
                assert!(shell_is_closed(&topo, &cylinder));
                assert!(shell_orientation_is_consistent(&topo, &cylinder));
                assert_eq!(
                    shell_orientation_about_centre(&topo, &cylinder),
                    Some(!inward),
                    "at {offset:?}, inward {inward}"
                );

                let (growth, holes) = perform_areas(&topo, &[cube.clone(), cylinder.clone()]);
                if inward {
                    assert_eq!(growth, [cube], "at {offset:?}: growth shells");
                    assert_eq!(holes, [cylinder], "at {offset:?}: hole shells");
                } else {
                    assert_eq!(
                        growth,
                        [cube.clone(), cylinder],
                        "at {offset:?}: growth shells"
                    );
                    assert!(holes.is_empty(), "at {offset:?}: hole shells");
                }
            }
        }
    }

    /// #2376: a frustum's wall runs from one rim up its seam to the other
    /// and back down, corners `L, L, T, T`. Its seam leans, so the fused
    /// `cross(T − L, T − L)` of the repeated top corner is a rounding residue
    /// rather than zero, and a shell of such faces read a few 1e-17 of
    /// either sign. A face with fewer than three distinct corners adds
    /// nothing to the fan, wherever the shell lies and wherever its wire
    /// starts.
    #[test]
    fn a_frustum_reads_exactly_zero_in_the_corner_fan() {
        for apex in [
            Point3::new(0.0, 0.0, -4.52),
            Point3::new(1e3, -250.0, 75.0),
            Point3::new(-3.7, 1e4, 0.3),
            Point3::new(2.5e5, 2.5e5, 2.5e5),
        ] {
            for turn in 0..4 {
                for inward in [false, true] {
                    let mut topo = Topology::new();
                    let shell = cone_shell(&mut topo, apex, 0.785, (6.4, 9.9), inward, turn);
                    let fan = corner_fan(&topo, &shell);
                    assert_eq!(
                        fan.volume.to_bits(),
                        0.0_f64.to_bits(),
                        "apex {apex:?}, turn {turn}, inward {inward}: {}",
                        fan.volume
                    );
                    assert_eq!(fan.vector_area, Vec3::new(0.0, 0.0, 0.0));
                }
            }
        }
    }

    /// #2377 review: only the triangles a repeated corner spans leave the
    /// fan. The corner list, and with it the point the face's normal is
    /// probed at, stay as they were, so a face whose wire repeats a corner
    /// but still spans an area reads as on `beec9c992`, bit for bit.
    ///
    /// The wall of a unit cylinder from `z = 0` to `z = 1`, carried up to
    /// `z = 2` where the rim angle is within `acos(−0.9)` of its seam:
    /// corners `P0, P0, T0, B2, B1, A1, A2, T0`. Collapsing the repeated
    /// `P0` moved the normal probe across the axis and turned the fan over.
    #[test]
    fn a_notched_wall_keeps_its_corner_fan_reading() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::CylindricalSurface;
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};

        let mut topo = Topology::new();
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let circle = |z: f64| Circle3D::new(Point3::new(0.0, 0.0, z), axis, 1.0).unwrap();
        let notch = (-0.9_f64).acos();
        let mut vertex = |p: Point3| topo.add_vertex(Vertex::new(p, MERGE_TOL));
        let p0 = vertex(circle(0.0).evaluate(0.0));
        let t0 = vertex(circle(2.0).evaluate(0.0));
        let a2 = vertex(circle(2.0).evaluate(notch));
        let a1 = vertex(circle(1.0).evaluate(notch));
        let b1 = vertex(circle(1.0).evaluate(TAU - notch));
        let b2 = vertex(circle(2.0).evaluate(TAU - notch));
        let mut edge = |start, end, curve, trim: (f64, f64)| {
            let mut edge = Edge::new(start, end, curve);
            edge.set_trim(Some(trim));
            topo.add_edge(edge)
        };
        let rim = edge(p0, p0, EdgeCurve::Circle(circle(0.0)), (0.0, TAU));
        let seam = edge(p0, t0, EdgeCurve::Line, (0.0, 1.0));
        let right = edge(b2, t0, EdgeCurve::Circle(circle(2.0)), (TAU - notch, TAU));
        let down = edge(b2, b1, EdgeCurve::Line, (0.0, 1.0));
        let floor = edge(a1, b1, EdgeCurve::Circle(circle(1.0)), (notch, TAU - notch));
        let up = edge(a1, a2, EdgeCurve::Line, (0.0, 1.0));
        let left = edge(t0, a2, EdgeCurve::Circle(circle(2.0)), (0.0, notch));
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(rim, true),
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(right, false),
                    OrientedEdge::new(down, true),
                    OrientedEdge::new(floor, false),
                    OrientedEdge::new(up, true),
                    OrientedEdge::new(left, false),
                    OrientedEdge::new(seam, false),
                ],
                true,
            )
            .unwrap(),
        );
        let wall = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Cylinder(
                CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), axis, 1.0).unwrap(),
            ),
        ));

        let fan = corner_fan(&topo, &[wall]);
        assert_eq!(
            fan.volume.to_bits(),
            NOTCHED_WALL_FAN_BITS,
            "{} ({:#x})",
            fan.volume,
            fan.volume.to_bits()
        );
    }

    /// The notched wall's corner-fan volume on `beec9c992`.
    const NOTCHED_WALL_FAN_BITS: u64 = 0x3fd2_9914_7c26_b990;

    /// Only a closed shell has an orientation to read. A lone inward wall
    /// (what a thin-lens selection can leave beside the body) reads inward
    /// about its own centre; filed as a hole it would be dropped as an open
    /// fragment and the blank returned uncut. It keeps the rule it had.
    #[test]
    fn an_unclosed_shell_among_several_keeps_the_corner_fan_rule() {
        let mut topo = Topology::new();
        let cube = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
        let cube = remus_topology::explorer::solid_faces(&topo, cube).unwrap();
        let cylinder = cylinder_shell(&mut topo, Point3::new(0.5, 0.5, 0.25), 0.2, 0.5, true);
        let wall = vec![cylinder[0]];

        assert!(!shell_is_closed(&topo, &wall));
        assert_eq!(
            shell_orientation_about_centre(&topo, &wall),
            Some(false),
            "the wall alone does read inward"
        );
        let (growth, holes) = perform_areas(&topo, &[cube.clone(), wall.clone()]);
        assert_eq!(growth, [cube, wall]);
        assert!(holes.is_empty());
    }

    /// A fan that misses some faces is an open surface: its polygons' vector
    /// areas do not cancel, and its volume moves with the body. A cube
    /// closes; a cube with one face left out does not.
    #[test]
    fn corner_fan_reports_whether_its_polygons_close() {
        let mut topo = Topology::new();
        let mut cube_at = |x: f64| {
            let cube =
                remus_topology::test_utils::make_unit_cube_manifold_at(&mut topo, x, 0.0, 0.0);
            remus_topology::explorer::solid_faces(&topo, cube).unwrap()
        };
        let (faces, moved) = (cube_at(40.0), cube_at(41.0));

        let whole = corner_fan(&topo, &faces);
        assert!((whole.volume - 1.0).abs() < 1e-12, "{}", whole.volume);
        assert!((whole.area - 6.0).abs() < 1e-12, "{}", whole.area);
        assert!(whole.vector_area.length() < 1e-12);
        assert!(!whole.is_unreliable(&topo, &faces));

        let open = corner_fan(&topo, &faces[1..]);
        assert!((open.vector_area.length() - 1.0).abs() < 1e-12);
        assert!((open.area - 5.0).abs() < 1e-12);
        assert!(open.is_unreliable(&topo, &faces[1..]));
        // The same five faces one unit along x: the missing face's share of
        // the volume went with them.
        let shifted = corner_fan(&topo, &moved[1..]);
        assert!(
            (shifted.volume - open.volume - open.vector_area.x() / 3.0).abs() < 1e-9,
            "{} vs {}",
            shifted.volume,
            open.volume
        );
    }

    /// The covered reading is the divergence theorem: about any point, an
    /// outward cylinder reads three times its volume.
    #[test]
    fn the_covered_flux_of_a_cylinder_is_three_volumes_about_any_point() {
        let mut topo = Topology::new();
        let (r, h) = (0.2, 0.5);
        let base = Point3::new(7.0, -3.0, 2.0);
        let cylinder = cylinder_shell(&mut topo, base, r, h, false);

        // The wall alone, about a point on its axis: its radius times its
        // area.
        let wall = topo.face(cylinder[0]).unwrap();
        let on_axis = Point3::new(7.0, -3.0, 2.25);
        let flux = revolved_face_flux(&topo, wall, on_axis).unwrap();
        assert!((flux - TAU * r * r * h).abs() < 1e-12, "{flux}");

        let three_volumes = 3.0 * PI * r * r * h;
        for reference in [
            Point3::new(7.0, -3.0, 2.25),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(-40.0, 25.0, 9.0),
        ] {
            let flux = covered_shell_flux(&topo, &cylinder, reference).unwrap();
            assert!(
                ((flux - three_volumes) / three_volumes).abs() < 1e-9,
                "about {reference:?}: {flux} vs {three_volumes}"
            );
        }
    }

    /// A cone's wall and the discs that close it, about `+z` from `apex`. The
    /// wall runs from `v0` to `v1` along its rulings, and `v0 == 0.0` ends it
    /// at the apex with one rim and a seam walked both ways, as the cone
    /// primitive builds it. `turn` is where in that cycle the wall's wire
    /// starts. Returned as [wall, lid] and, for a frustum, its floor.
    fn cone_shell(
        topo: &mut Topology,
        apex: Point3,
        half_angle: f64,
        (v0, v1): (f64, f64),
        inward: bool,
        turn: usize,
    ) -> Vec<FaceId> {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::ConicalSurface;
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};

        let axis = Vec3::new(0.0, 0.0, 1.0);
        let (sin_a, cos_a) = half_angle.sin_cos();
        let rim = |topo: &mut Topology, v: f64| {
            let circle = Circle3D::new(apex + axis * (v * sin_a), axis, v * cos_a).unwrap();
            let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), MERGE_TOL));
            let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
            edge.set_trim(Some((0.0, TAU)));
            (vertex, topo.add_edge(edge))
        };
        let (v_top, e_top) = rim(topo, v1);
        let (v_low, e_low) = if v0 > 0.0 {
            let (vertex, edge) = rim(topo, v0);
            (vertex, Some(edge))
        } else {
            (topo.add_vertex(Vertex::new(apex, MERGE_TOL)), None)
        };
        let mut seam = Edge::new(v_low, v_top, EdgeCurve::Line);
        seam.set_trim(Some((0.0, 1.0)));
        let seam = topo.add_edge(seam);

        let mut wall: Vec<_> = e_low
            .map(|edge| OrientedEdge::new(edge, true))
            .into_iter()
            .chain([
                OrientedEdge::new(seam, true),
                OrientedEdge::new(e_top, false),
                OrientedEdge::new(seam, false),
            ])
            .collect();
        let turn = turn % wall.len();
        wall.rotate_left(turn);

        let plane = |normal: Vec3, on: Point3| FaceSurface::Plane {
            normal,
            d: normal.dot(Vec3::new(on.x(), on.y(), on.z())),
        };
        let mut faces = vec![
            (
                wall,
                FaceSurface::Cone(ConicalSurface::new(apex, axis, half_angle).unwrap()),
            ),
            (
                vec![OrientedEdge::new(e_top, true)],
                plane(axis, apex + axis * (v1 * sin_a)),
            ),
        ];
        if let Some(edge) = e_low {
            faces.push((
                vec![OrientedEdge::new(edge, false)],
                plane(-axis, apex + axis * (v0 * sin_a)),
            ));
        }
        faces
            .into_iter()
            .map(|(edges, surface)| {
                let wire = topo.add_wire(Wire::new(edges, true).unwrap());
                let mut face = Face::new(wire, vec![], surface);
                face.set_reversed(inward);
                topo.add_face(face)
            })
            .collect()
    }

    /// A cone's wall is read from its boundary as a cylinder's is: a frustum
    /// between two rims, and a pointed cone whose wire goes round the axis
    /// once and through the apex, wherever in its cycle that wire starts.
    ///
    /// About its own apex a cone wall has no flux at all (every ruling lies
    /// in the surface), so about any point it reads that point's height
    /// above the apex times `π cos²α (v1² − v0²)`. The closed shell reads
    /// three volumes.
    #[test]
    fn the_covered_flux_of_a_cone_is_read_from_its_boundary() {
        let half_angle = 1.1_f64;
        let (sin_a, cos_a) = half_angle.sin_cos();
        let apex = Point3::new(-4.0, 9.0, 1.5);
        for (v0, v1) in [(0.0, 0.6), (0.25, 0.6)] {
            for turn in 0..4 {
                for inward in [false, true] {
                    let what = format!("v {v0}..{v1}, turn {turn}, inward {inward}");
                    let facing = if inward { -1.0 } else { 1.0 };
                    let mut topo = Topology::new();
                    let cone = cone_shell(&mut topo, apex, half_angle, (v0, v1), inward, turn);

                    let wall = topo.face(cone[0]).unwrap();
                    let per_height = PI * cos_a * cos_a * v1.mul_add(v1, -v0 * v0);
                    for above in [
                        Vec3::new(0.0, 0.0, 0.0),
                        Vec3::new(0.3, -0.2, 0.4),
                        Vec3::new(-40.0, 25.0, 9.0),
                    ] {
                        let flux = revolved_face_flux(&topo, wall, apex + above).unwrap();
                        let expected = facing * above.z() * per_height;
                        assert!(
                            (flux - expected).abs() < 1e-9,
                            "{what}, wall about apex + {above:?}: {flux} vs {expected}"
                        );
                    }

                    let three_volumes =
                        facing * PI * sin_a * cos_a * cos_a * (v1.powi(3) - v0.powi(3));
                    let middle = apex + Vec3::new(0.0, 0.0, 0.5 * (v0 + v1) * sin_a);
                    let flux = covered_shell_flux(&topo, &cone, middle).unwrap();
                    assert!(
                        ((flux - three_volumes) / three_volumes).abs() < 1e-9,
                        "{what}: {flux} vs {three_volumes}"
                    );
                    assert_eq!(
                        shell_orientation_about_centre(&topo, &cone),
                        Some(!inward),
                        "{what}"
                    );
                }
            }
        }
    }

    /// How [`tube_shell`] writes a tube's rims.
    #[derive(Clone, Copy, PartialEq)]
    enum TubeRims {
        /// Circles: the tube is cut square at both ends.
        Circles,
        /// The same circles as rational quadratic curves, which a flux
        /// reading would have to sample.
        Rational,
        /// Rational rims, each one edge, the top cut on a slant as in
        /// [`TubeRims::Slanted`], with knot spans of very unequal length:
        /// the first quarter of each top rim lies in a sixty-fourth of the
        /// parameter.
        RationalUneven(f64),
        /// Circles below and ellipses above: the top is cut on the plane
        /// `z = height + slant · x`, so each top rim rises and falls along
        /// its wall.
        Slanted(f64),
    }

    impl TubeRims {
        fn name(self) -> &'static str {
            match self {
                Self::Circles => "circles",
                Self::Rational => "rational",
                Self::RationalUneven(_) => "rational, uneven",
                Self::Slanted(_) => "slanted",
            }
        }
    }

    /// A tube about `+z` from `base`: outer wall, inner wall, floor and lid.
    /// Each outer rim is one whole curve and each inner rim two halves, so a
    /// rim that is sampled gets twice the samples inside as outside.
    fn tube_shell(
        topo: &mut Topology,
        base: Point3,
        (inner, outer): (f64, f64),
        height: f64,
        inward: bool,
        rims: TubeRims,
    ) -> Vec<FaceId> {
        use remus_math::curves::{Circle3D, Ellipse3D};
        use remus_math::nurbs::curve::NurbsCurve;
        use remus_math::surfaces::CylindricalSurface;
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};

        let axis = Vec3::new(0.0, 0.0, 1.0);
        let top = base + axis * height;
        // One rim as `pieces` equal parts, with the vertex the first starts
        // at. `slant` tilts its plane about `y`.
        // `uneven` is where a rational rim starts and where its quarter arcs
        // end, in sixty-fourths of its parameter.
        let rim = |topo: &mut Topology,
                   centre: Point3,
                   radius: f64,
                   pieces: u32,
                   slant: f64,
                   uneven: (f64, [f64; 3])| {
            let lean = Vec3::new(1.0, 0.0, slant);
            let (start, breaks) = match rims {
                TubeRims::RationalUneven(_) => uneven,
                TubeRims::Circles | TubeRims::Rational | TubeRims::Slanted(_) => {
                    (0.0, [16.0, 32.0, 48.0])
                }
            };
            let on_plane = |angle: f64, reach: f64| {
                let (sin, cos) = angle.sin_cos();
                centre + lean * (reach * cos) + Vec3::new(0.0, reach * sin, 0.0)
            };
            // The curve, and its parameter over one turn.
            let (curve, turn) = if matches!(rims, TubeRims::Rational | TubeRims::RationalUneven(_))
            {
                // Four quarter arcs, each from a point of the rim through
                // the corner of its tangents to the next.
                let s = std::f64::consts::FRAC_1_SQRT_2;
                let [b1, b2, b3] = breaks.map(|b| b / 64.0);
                let rational = NurbsCurve::new(
                    2,
                    vec![0.0, 0.0, 0.0, b1, b1, b2, b2, b3, b3, 1.0, 1.0, 1.0],
                    (0..9_u32)
                        .map(|k| {
                            let reach = if k % 2 == 0 { radius } else { radius / s };
                            on_plane(f64::from(k).mul_add(TAU / 8.0, start), reach)
                        })
                        .collect(),
                    vec![1.0, s, 1.0, s, 1.0, s, 1.0, s, 1.0],
                )
                .unwrap();
                (EdgeCurve::NurbsCurve(rational), 1.0)
            } else if slant == 0.0 {
                let circle = Circle3D::new_with_ref(centre, axis, radius, lean).unwrap();
                (EdgeCurve::Circle(circle), TAU)
            } else {
                let ellipse = Ellipse3D::new_with_ref(
                    centre,
                    Vec3::new(-slant, 0.0, 1.0),
                    radius * lean.length(),
                    radius,
                    lean,
                )
                .unwrap();
                (EdgeCurve::Ellipse(ellipse), TAU)
            };
            let at = |k: u32| turn * f64::from(k) / f64::from(pieces);
            let vertices: Vec<_> = (0..pieces)
                .map(|k| {
                    let angle = TAU * f64::from(k) / f64::from(pieces) + start;
                    topo.add_vertex(Vertex::new(on_plane(angle, radius), MERGE_TOL))
                })
                .collect();
            let edges: Vec<_> = (0..pieces)
                .map(|k| {
                    let (start, end) =
                        (vertices[k as usize], vertices[((k + 1) % pieces) as usize]);
                    let mut edge = Edge::new(start, end, curve.clone());
                    edge.set_trim(Some((at(k), at(k + 1))));
                    topo.add_edge(edge)
                })
                .collect();
            (vertices[0], edges)
        };
        let seam = |topo: &mut Topology, low, high| {
            let mut seam = Edge::new(low, high, EdgeCurve::Line);
            seam.set_trim(Some((0.0, 1.0)));
            topo.add_edge(seam)
        };
        let forward = |edges: &[EdgeId]| -> Vec<OrientedEdge> {
            edges.iter().map(|&e| OrientedEdge::new(e, true)).collect()
        };
        let backward = |edges: &[EdgeId]| -> Vec<OrientedEdge> {
            edges
                .iter()
                .rev()
                .map(|&e| OrientedEdge::new(e, false))
                .collect()
        };
        let wall = |low: &[EdgeId], seam: EdgeId, high: &[EdgeId]| {
            let mut wire = forward(low);
            wire.push(OrientedEdge::new(seam, true));
            wire.extend(backward(high));
            wire.push(OrientedEdge::new(seam, false));
            wire
        };

        let (slant, halves) = match rims {
            TubeRims::Slanted(slant) => (slant, 2),
            TubeRims::RationalUneven(slant) => (slant, 1),
            TubeRims::Circles | TubeRims::Rational => (0.0, 2),
        };
        let (east, west) = (-TAU / 8.0, 3.0 * TAU / 8.0);
        let (v_out_low, out_low) = rim(topo, base, outer, 1, 0.0, (east, [30.0, 49.0, 55.0]));
        let (v_out_high, out_high) = rim(topo, top, outer, 1, slant, (east, [1.0, 10.0, 42.0]));
        let (v_in_low, in_low) = rim(topo, base, inner, halves, 0.0, (west, [38.0, 59.0, 61.0]));
        let (v_in_high, in_high) = rim(topo, top, inner, halves, slant, (west, [1.0, 11.0, 44.0]));
        let out_seam = seam(topo, v_out_low, v_out_high);
        let in_seam = seam(topo, v_in_low, v_in_high);

        let plane = |normal: Vec3, on: Point3| {
            let normal = normal.normalize().unwrap();
            FaceSurface::Plane {
                normal,
                d: normal.dot(Vec3::new(on.x(), on.y(), on.z())),
            }
        };
        let cylinder = |radius: f64| {
            FaceSurface::Cylinder(CylindricalSurface::new(base, axis, radius).unwrap())
        };
        // Outer wire, inner wires, surface, and whether the surface's own
        // normal points out of the tube's material.
        let faces = [
            (
                wall(&out_low, out_seam, &out_high),
                None,
                cylinder(outer),
                true,
            ),
            (
                wall(&in_low, in_seam, &in_high),
                None,
                cylinder(inner),
                false,
            ),
            (
                backward(&out_low),
                Some(forward(&in_low)),
                plane(-axis, base),
                true,
            ),
            (
                forward(&out_high),
                Some(backward(&in_high)),
                plane(Vec3::new(-slant, 0.0, 1.0), top),
                true,
            ),
        ];
        faces
            .into_iter()
            .map(|(outer, inner, surface, out_of_material)| {
                let outer = topo.add_wire(Wire::new(outer, true).unwrap());
                let inner = inner
                    .map(|edges| topo.add_wire(Wire::new(edges, true).unwrap()))
                    .into_iter()
                    .collect();
                let mut face = Face::new(outer, inner, surface);
                face.set_reversed(inward == out_of_material);
                topo.add_face(face)
            })
            .collect()
    }

    /// Review of #2287: a rim read as a polygon loses a share of its disc
    /// that depends on how many edges the rim is in. A tube's cap between a
    /// one-edge outer rim and a two-edge inner rim a ten-thousandth inside it
    /// came out with less than no area, both caps erred alike so the
    /// reference test saw nothing, and an outward tube read as a void. Arcs
    /// in a planar face are now read as arcs.
    #[test]
    fn a_thin_tube_is_read_by_its_arcs_not_their_chords() {
        let (inner, outer, height) = (0.9999, 1.0, 1.0);
        let three_volumes = 3.0 * PI * (outer * outer - inner * inner) * height;
        for base in [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(5000.0, -3000.0, 800.0),
        ] {
            for inward in [false, true] {
                let what = format!("at {base:?}, inward {inward}");
                let facing = if inward { -1.0 } else { 1.0 };
                let mut topo = Topology::new();
                let tube = tube_shell(
                    &mut topo,
                    base,
                    (inner, outer),
                    height,
                    inward,
                    TubeRims::Circles,
                );
                for reference in [base, base + Vec3::new(0.3, -0.8, 0.5)] {
                    let flux = covered_shell_flux(&topo, &tube, reference).unwrap();
                    assert!(
                        (flux - facing * three_volumes).abs() < 1e-6 * three_volumes,
                        "{what}, about {reference:?}: {flux} vs {three_volumes}"
                    );
                }
                assert_eq!(
                    shell_orientation_about_centre(&topo, &tube),
                    Some(!inward),
                    "{what}"
                );
            }
        }
    }

    /// Review of #2287: an edge that would have to be sampled is not read
    /// at all. A sampled reading is only as good as the edge's
    /// parametrisation. A tube half a hundredth thick, cut on a slant, with
    /// rational rims whose first quarter turn lies in a sixty-fourth of the
    /// parameter, read `−0.163` at 64 samples an edge and `−0.187` at 32 for
    /// a true `+0.094`: the two counts agreed, and an outward tube was filed
    /// as a void. Ellipse rims on a slanted wall and evenly written rational
    /// rims are left to the old rules with it.
    #[test]
    fn an_edge_that_would_have_to_be_sampled_is_not_covered() {
        let base = Point3::new(0.0, 0.0, 0.0);
        for rims in [
            TubeRims::RationalUneven(0.5),
            TubeRims::Rational,
            TubeRims::Slanted(0.5),
        ] {
            for inner in [0.9999, 0.995, 0.5] {
                for inward in [false, true] {
                    let mut topo = Topology::new();
                    let tube = tube_shell(&mut topo, base, (inner, 1.0), 1.0, inward, rims);
                    let what = format!("rims {}, inner radius {inner}", rims.name());
                    assert_eq!(covered_shell_flux(&topo, &tube, base), None, "{what}");
                    assert_eq!(shell_orientation_about_centre(&topo, &tube), None, "{what}");
                }
            }
        }
    }

    /// Review of #2287: a wire through a cone's apex arrives along one
    /// ruling and leaves along another, and the apex belongs to both. Read
    /// as one point at the angle it was reached at, the ruling it is left by
    /// became a slant across the parameter plane from that angle to its own,
    /// and with rulings read by their two ends that slant was long enough to
    /// turn the sign of the face's area, and with it the face's flux.
    ///
    /// The face is a stepped fan of a 45° cone: out to height 1 for the
    /// first sixteenth of a half turn, then out to height 1/8 up to a
    /// quarter turn. Its flux about any point is minus that point's offset
    /// from the apex times the face's vector area, which is in closed form.
    #[test]
    fn a_cone_face_through_its_apex_keeps_its_sense() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::ConicalSurface;
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};
        use std::f64::consts::FRAC_PI_4;

        let apex = Point3::new(3.0, -2.0, 0.5);
        let (x, y, axis) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        // Heights and the angles each step of the fan spans.
        let steps = [(1.0, 0.0, PI / 16.0), (0.125, PI / 16.0, PI / 2.0)];
        // At 45° the radius at a height is that height, and `v² / 2` along
        // a ruling is the height squared.
        let (mut along_axis, mut along_x, mut along_y) = (0.0, 0.0, 0.0);
        for (height, from, to) in steps {
            along_axis -= 0.5 * height * height * (to - from);
            along_x += 0.5 * height * height * (to.sin() - from.sin());
            along_y += 0.5 * height * height * (from.cos() - to.cos());
        }
        let vector_area = x * along_x + y * along_y + axis * along_axis;

        for turn in 0..5 {
            for inward in [false, true] {
                let mut topo = Topology::new();
                let vertex = |topo: &mut Topology, height: f64, angle: f64| {
                    let (sin, cos) = angle.sin_cos();
                    let point = apex + axis * height + (x * cos + y * sin) * height;
                    topo.add_vertex(Vertex::new(point, MERGE_TOL))
                };
                let top = vertex(&mut topo, 0.0, 0.0);
                let corners = [
                    vertex(&mut topo, 1.0, 0.0),
                    vertex(&mut topo, 1.0, PI / 16.0),
                    vertex(&mut topo, 0.125, PI / 16.0),
                    vertex(&mut topo, 0.125, PI / 2.0),
                ];
                let arc = |topo: &mut Topology, from, to, (height, start, end): (f64, f64, f64)| {
                    let circle =
                        Circle3D::new_with_ref(apex + axis * height, axis, height, x).unwrap();
                    let mut edge = Edge::new(from, to, EdgeCurve::Circle(circle));
                    edge.set_trim(Some((start, end)));
                    topo.add_edge(edge)
                };
                let line = |topo: &mut Topology, from, to| {
                    let mut edge = Edge::new(from, to, EdgeCurve::Line);
                    edge.set_trim(Some((0.0, 1.0)));
                    topo.add_edge(edge)
                };
                let mut wire = vec![
                    arc(&mut topo, corners[0], corners[1], steps[0]),
                    line(&mut topo, corners[1], corners[2]),
                    arc(&mut topo, corners[2], corners[3], steps[1]),
                    line(&mut topo, corners[3], top),
                    line(&mut topo, top, corners[0]),
                ];
                wire.rotate_left(turn);
                let wire = wire
                    .into_iter()
                    .map(|edge| OrientedEdge::new(edge, true))
                    .collect();
                let wire = topo.add_wire(Wire::new(wire, true).unwrap());
                let cone = ConicalSurface::new(apex, axis, FRAC_PI_4).unwrap();
                let mut face = Face::new(wire, vec![], FaceSurface::Cone(cone));
                face.set_reversed(inward);
                let face = topo.add_face(face);

                let facing = if inward { -1.0 } else { 1.0 };
                for offset in [
                    Vec3::new(0.0, 0.0, 2.0),
                    Vec3::new(0.7, -1.3, 0.4),
                    Vec3::new(-40.0, 25.0, 9.0),
                ] {
                    let flux =
                        revolved_face_flux(&topo, topo.face(face).unwrap(), apex + offset).unwrap();
                    let expected = -facing * offset.dot(vector_area);
                    assert!(
                        (flux - expected).abs() < 1e-9,
                        "turn {turn}, inward {inward}, about apex + {offset:?}: {flux} vs {expected}"
                    );
                }
            }
        }
    }

    /// A face of the 45° cone about `+z` from `apex`, from the corners of
    /// its wire as `(angle, height)`. Corners at one angle (or with one at
    /// the apex, height 0) are joined by a ruling, corners at one height by
    /// the parallel between their angles. `closed` joins the last corner to
    /// the first; without it the wire closes only to within a tolerance.
    fn cone_fan_face(
        topo: &mut Topology,
        apex: Point3,
        corners: &[(f64, f64)],
        closed: bool,
        inward: bool,
    ) -> FaceId {
        let frame = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        cone_fan_face_about(topo, apex, frame, corners, closed, inward)
    }

    /// [`cone_fan_face`] on the 45° cone about the third vector of `frame`,
    /// its angles measured from the first towards the second.
    fn cone_fan_face_about(
        topo: &mut Topology,
        apex: Point3,
        (x, y, axis): (Vec3, Vec3, Vec3),
        corners: &[(f64, f64)],
        closed: bool,
        inward: bool,
    ) -> FaceId {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::ConicalSurface;
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};

        let top = topo.add_vertex(Vertex::new(apex, MERGE_TOL));
        let vertices: Vec<_> = corners
            .iter()
            .map(|&(angle, height)| {
                if height == 0.0 {
                    return top;
                }
                let (sin, cos) = angle.sin_cos();
                let point = apex + axis * height + (x * cos + y * sin) * height;
                topo.add_vertex(Vertex::new(point, MERGE_TOL))
            })
            .collect();
        let joins = corners.len() - usize::from(!closed);
        let wire = (0..joins)
            .map(|i| {
                let j = (i + 1) % corners.len();
                let ((from, height), (to, next)) = (corners[i], corners[j]);
                if height.to_bits() == next.to_bits() && height != 0.0 {
                    let circle =
                        Circle3D::new_with_ref(apex + axis * height, axis, height, x).unwrap();
                    let forward = to > from;
                    let (start, end) = if forward { (i, j) } else { (j, i) };
                    let mut edge =
                        Edge::new(vertices[start], vertices[end], EdgeCurve::Circle(circle));
                    edge.set_trim(Some((from.min(to), from.max(to))));
                    OrientedEdge::new(topo.add_edge(edge), forward)
                } else {
                    let mut edge = Edge::new(vertices[i], vertices[j], EdgeCurve::Line);
                    edge.set_trim(Some((0.0, 1.0)));
                    OrientedEdge::new(topo.add_edge(edge), true)
                }
            })
            .collect();
        let wire = topo.add_wire(Wire::new(wire, true).unwrap());
        let cone = ConicalSurface::new(apex, axis, std::f64::consts::FRAC_PI_4).unwrap();
        let mut face = Face::new(wire, vec![], FaceSurface::Cone(cone));
        face.set_reversed(inward);
        topo.add_face(face)
    }

    /// The vector area of the outward 45° cone about `+z` over boxes of
    /// `(low height, high height, from angle, to angle)`. A face's flux
    /// about a point is minus that point's offset from the apex times it.
    fn cone_fan_vector_area(boxes: &[(f64, f64, f64, f64)]) -> Vec3 {
        let mut area = Vec3::new(0.0, 0.0, 0.0);
        for &(low, high, from, to) in boxes {
            let weight = 0.5 * high.mul_add(high, -low * low);
            area += Vec3::new(
                weight * (to.sin() - from.sin()),
                weight * (from.cos() - to.cos()),
                -weight * (to - from),
            );
        }
        area
    }

    /// Review of #2287: a wire that closes only to within a tolerance, and
    /// goes round the axis through the apex, comes back a whole turn and a
    /// hair from where it began. The turn is taken back at the apex; the
    /// hair is the wire's own gap, closed along its parallel. Taking both
    /// back turned part of the face by the hair.
    #[test]
    fn a_cone_wire_closed_within_tolerance_is_not_turned_by_its_gap() {
        let apex = Point3::new(3.0, -2.0, 0.5);
        let gap = 4e-6;
        for inward in [false, true] {
            let mut topo = Topology::new();
            let face = cone_fan_face(
                &mut topo,
                apex,
                &[
                    (0.0, 0.01),
                    (0.0, 0.0),
                    (PI / 2.0, 1.0),
                    (TAU + gap, 1.0),
                    (gap, 0.01),
                ],
                false,
                inward,
            );
            let vector_area =
                cone_fan_vector_area(&[(0.0, 1.0, -1.5 * PI, 0.0), (0.01, 1.0, 0.0, gap)]);
            let facing = if inward { -1.0 } else { 1.0 };
            for offset in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.7, -1.3, 0.4)] {
                let flux =
                    revolved_face_flux(&topo, topo.face(face).unwrap(), apex + offset).unwrap();
                let expected = -facing * offset.dot(vector_area);
                assert!(
                    (flux - expected).abs() < 1e-10,
                    "inward {inward}, about apex + {offset:?}: {flux} vs {expected}"
                );
            }
        }
    }

    /// Review of #2287: a wire through the apex twice bounds two lobes that
    /// meet there. Lobes walked the same way round are two parts of one
    /// face. Lobes walked opposite ways are no face: one would be taken out
    /// of the other, so the wire is not read.
    #[test]
    fn cone_lobes_meeting_at_the_apex_must_run_the_same_way() {
        let apex = Point3::new(3.0, -2.0, 0.5);
        let offset = Vec3::new(0.2, -0.3, 1.0);
        let lobe = [(0.0, 0.0), (0.0, 1.0), (PI / 4.0, 1.0)];
        for inward in [false, true] {
            let facing = if inward { -1.0 } else { 1.0 };
            for (second, same_way) in [
                ([(0.0, 0.0), (PI, 1.0), (1.5 * PI, 1.0)], true),
                ([(0.0, 0.0), (1.5 * PI, 1.0), (PI, 1.0)], false),
            ] {
                for turn in 0..6 {
                    let mut corners = [lobe, second].concat();
                    corners.rotate_left(turn);
                    let mut topo = Topology::new();
                    let face = cone_fan_face(&mut topo, apex, &corners, true, inward);
                    let flux = revolved_face_flux(&topo, topo.face(face).unwrap(), apex + offset);
                    let what = format!("same way {same_way}, turn {turn}, inward {inward}");
                    if same_way {
                        let vector_area = cone_fan_vector_area(&[
                            (0.0, 1.0, 0.0, PI / 4.0),
                            (0.0, 1.0, PI, 1.5 * PI),
                        ]);
                        let expected = -facing * offset.dot(vector_area);
                        let flux = flux.unwrap();
                        assert!(
                            (flux - expected).abs() < 1e-10,
                            "{what}: {flux} vs {expected}"
                        );
                    } else {
                        assert_eq!(flux, None, "{what}");
                    }
                }
            }
        }
    }

    /// The lobes a cone face's outer wire is read as, each as the heights of
    /// its samples off the apex over the highest of them all.
    fn cone_lobe_heights(topo: &Topology, face: FaceId) -> Option<Vec<Vec<f64>>> {
        let face = topo.face(face).unwrap();
        let lobes = revolved_wire_path(topo, face.surface(), face.outer_wire())?;
        let reach = lobes
            .iter()
            .flatten()
            .fold(0.0_f64, |reach, &(_, v)| reach.max(v));
        let heights = |lobe: &Vec<(f64, f64)>| {
            let off_apex = lobe.iter().filter(|&&(_, v)| v != 0.0);
            off_apex.map(|&(_, v)| v / reach).collect()
        };
        Some(lobes.iter().map(heights).collect())
    }

    /// Review of #2287: the apex was whatever lay within a billionth of the
    /// wire's reach of it, so a lobe that small beside a large one was
    /// dropped whole, before it was asked which way round it ran. The apex
    /// is now the vertex tolerance about the apex point, whatever the wire's
    /// reach, and a small lobe is a lobe: read with the large one when it
    /// runs the same way, and the wire not read when it runs the other way.
    #[test]
    fn a_small_cone_lobe_beside_a_large_one_is_a_lobe_of_its_own() {
        let apex = Point3::new(3.0, -2.0, 0.5);
        let offset = Vec3::new(0.2, -0.3, 1.0);
        let reach = f64::from(1_u32 << 20);
        let (high, low) = (PI / 2.0 + 1.0 / 64.0, PI / 2.0 - 1.0 / 64.0);
        let large = [(0.0, 0.0), (high, reach), (low, reach)];
        for height in [1.0 / 1024.0, 1.0 / 512.0] {
            for (from, to, same_way) in [
                (1.5 * PI, PI, true),
                (PI / 2.0 - 1.0 / 128.0, PI / 2.0 + 1.0 / 128.0, false),
            ] {
                let small = [(0.0, 0.0), (from, height), (to, height)];
                for turn in 0..6 {
                    let mut corners = [large, small].concat();
                    corners.rotate_left(turn);
                    let mut topo = Topology::new();
                    let face = cone_fan_face(&mut topo, apex, &corners, true, false);
                    let what = format!("height {height}, same way {same_way}, turn {turn}");

                    // Both lobes are walked: two rulings and a parallel each.
                    let lobes = cone_lobe_heights(&topo, face).expect(&what);
                    assert_eq!(lobes.len(), 2, "{what}");
                    let small_lobe = lobes.iter().find(|lobe| lobe[0] < 0.5).expect(&what);
                    assert_eq!(small_lobe.len(), 35, "{what}");
                    for part in small_lobe {
                        assert!((part * reach / height - 1.0).abs() < 1e-6, "{what}: {part}");
                    }

                    let flux = revolved_face_flux(&topo, topo.face(face).unwrap(), apex + offset);
                    assert_eq!(flux.is_some(), same_way, "{what}: {flux:?}");
                }
            }
        }
    }

    /// Review of #2287: a line edge between two rulings a hair apart (inside
    /// the slack a ruling's two ends are held to) bounds, with the apex, a
    /// sliver. Beside a lobe ten billion times its height the sliver lay
    /// inside the old apex and was dropped. It is a lobe, and is read as the
    /// flat triangle its chord spans with the apex.
    #[test]
    fn a_cone_sliver_between_two_close_rulings_is_read_as_its_triangle() {
        let apex = Point3::new(3.0, -2.0, 0.5);
        let (first, second) = ((0.5 + 8e-10, 8000.0), (0.5, 6000.0));
        let sliver = [(0.0, 0.0), first, second];
        let large = [(0.0, 0.0), (2.0, 1e13), (2.5, 1e13)];

        let mut topo = Topology::new();
        let face = cone_fan_face(&mut topo, apex, &[large, sliver].concat(), true, false);
        let lobes = cone_lobe_heights(&topo, face).unwrap();
        assert_eq!(lobes.len(), 2);
        assert_eq!(lobes[1].len(), 4, "{:?}", lobes[1]);
        assert!(
            (lobes[1][0] * 1e13 / 8000.0 - 1.0).abs() < 1e-6,
            "{:?}",
            lobes[1]
        );

        let spoke = |(angle, height): (f64, f64)| {
            let (sin, cos) = angle.sin_cos();
            Vec3::new(height * cos, height * sin, height)
        };
        let triangle = spoke(first).cross(spoke(second)) * 0.5;
        let mut topo = Topology::new();
        let face = cone_fan_face(&mut topo, apex, &sliver, true, false);
        for offset in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.7, -1.3, 0.4)] {
            let flux = revolved_face_flux(&topo, topo.face(face).unwrap(), apex + offset).unwrap();
            let expected = -offset.dot(triangle);
            assert!(
                (flux - expected).abs() < 1e-5 * expected.abs(),
                "about apex + {offset:?}: {flux} vs {expected}"
            );
        }
    }

    /// Review of #2287: a parallel whose first sample lay just outside the
    /// apex and whose others lay inside it lost the part inside, and half
    /// its flux. A parallel with any sample at the apex is not read, so one
    /// at the edge of the apex is read whole or not at all: at the edge of
    /// the old apex (a billionth of the reach, on a tilted cone whose
    /// heights round sample by sample) and of the new (the vertex
    /// tolerance).
    #[test]
    fn a_cone_parallel_at_the_edge_of_the_apex_is_read_whole_or_not_at_all() {
        let apex = Point3::new(32.0, 0.0, 0.0);
        let tilt = 0.5_f64.sqrt();
        let frame = (
            Vec3::new(tilt, 0.0, -tilt),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(tilt, 0.0, tilt),
        );
        let (mut whole, mut declined) = (0, 0);
        for (reach, edge, grain) in [
            (1e6, 1e-3, 1e-12_f64),
            (1.0, MERGE_TOL / 2.0_f64.sqrt(), 2e-8),
        ] {
            let large = [(0.0, 0.0), (0.0, reach), (PI / 4.0, reach)];
            for step in -40..=40 {
                let height = edge * grain.mul_add(f64::from(step), 1.0);
                let small = [(0.0, 0.0), (1.5 * PI + 2e-6, height), (1.5 * PI, height)];
                let corners = [large, small].concat();
                let mut topo = Topology::new();
                let face = cone_fan_face_about(&mut topo, apex, frame, &corners, true, false);
                let Some(lobes) = cone_lobe_heights(&topo, face) else {
                    declined += 1;
                    continue;
                };
                // Two ruling ends and the parallel's 33 samples.
                let low = lobes.iter().flatten().filter(|&&part| part < 0.5).count();
                assert_eq!(low, 35, "reach {reach}, height {height}: {lobes:?}");
                whole += 1;
            }
        }
        assert!(
            whole > 0 && declined > 0,
            "{whole} whole, {declined} declined"
        );
    }

    /// Review of #2287: the apex swallows what is no longer than the vertex
    /// tolerance and nothing else. A line edge with both ends in the apex's
    /// ball but longer than the tolerance is a chord, not the apex, and a
    /// wire wholly inside the ball is a wire, not nothing: neither is read.
    #[test]
    fn the_cone_apex_swallows_nothing_longer_than_the_vertex_tolerance() {
        let apex = Point3::new(3.0, -2.0, 0.5);
        let reference = apex + Vec3::new(0.0, 0.0, 3e-7);
        // Both ends of the lower trim are 0.99e-7 from the apex, 1.3e-7 apart.
        let chord = [(0.0, 7e-8), (0.0, 3e-7), (2.4, 3e-7), (2.4, 7.000_001e-8)];
        // The same trim 0.2e-7 long is one vertex, the apex.
        let point = [(0.0, 7e-8), (0.0, 3e-7), (0.1, 3e-7), (0.1, 7.000_001e-8)];
        for inward in [false, true] {
            for turn in 0..4 {
                let mut topo = Topology::new();
                let mut corners = chord;
                corners.rotate_left(turn);
                let face = cone_fan_face(&mut topo, apex, &corners, true, inward);
                let flux = revolved_face_flux(&topo, topo.face(face).unwrap(), reference);
                assert_eq!(flux, None, "chord, turn {turn}, inward {inward}");

                let mut corners = point;
                corners.rotate_left(turn);
                let face = cone_fan_face(&mut topo, apex, &corners, true, inward);
                let flux = revolved_face_flux(&topo, topo.face(face).unwrap(), reference);
                assert!(flux.is_some(), "point, turn {turn}, inward {inward}");
            }
        }

        let mut topo = Topology::new();
        let inside = [(0.0, 3e-8), (1.0, 3.000_001e-8), (2.0, 3.000_002e-8)];
        let face = cone_fan_face(&mut topo, apex, &inside, true, false);
        let face = topo.face(face).unwrap();
        assert_eq!(
            revolved_wire_path(&topo, face.surface(), face.outer_wire()),
            None
        );
    }

    /// Review of #2287: a spur out along a ruling and back bounds nothing
    /// and adds nothing. Its area is summed in floating point and is not
    /// always exactly nothing, so the wire may be read or not; what is read
    /// is the face without the spur.
    #[test]
    fn a_cone_spur_of_no_area_changes_nothing_that_is_read() {
        let offset = Vec3::new(0.3, -0.2, 1.0);
        let sector = [(0.0, 0.0), (0.0, 1.0), (PI / 4.0, 1.0)];
        for apex in [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(3.0, -2.0, 0.5),
        ] {
            let mut topo = Topology::new();
            let face = cone_fan_face(&mut topo, apex, &sector, true, false);
            let alone = revolved_face_flux(&topo, topo.face(face).unwrap(), apex + offset).unwrap();
            let mut read = 0;
            for (far, near) in [(7.0, 3.0), (3.0, 7.0), (11.0, 5.0), (90.0, 13.0)] {
                for angle in [PI, 2.0, 4.5, 2e-16, -2e-16] {
                    let spur = [(0.0, 0.0), (angle, far / 137.0), (angle, near / 137.0)];
                    for turn in 0..6 {
                        let mut corners = [sector, spur].concat();
                        corners.rotate_left(turn);
                        let mut topo = Topology::new();
                        let face = cone_fan_face(&mut topo, apex, &corners, true, false);
                        let flux =
                            revolved_face_flux(&topo, topo.face(face).unwrap(), apex + offset);
                        if let Some(flux) = flux {
                            read += 1;
                            assert!(
                                (flux - alone).abs() < 1e-12,
                                "apex {apex:?}, spur {far} to {near} at {angle}, turn {turn}: \
                                 {flux} vs {alone}"
                            );
                        }
                    }
                }
            }
            assert!(read > 0, "apex {apex:?}: no spur was read");
        }
    }

    /// The fixed cut-off of the flux reading (1e-9 in model units cubed) was
    /// above a cavity a millimetre long in a metre-scaled model. The covered
    /// reading is judged against the shell's own size.
    #[test]
    fn a_cylinder_cavity_far_below_unit_size_is_still_a_hole() {
        let mut topo = Topology::new();
        let cube = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
        let cube = remus_topology::explorer::solid_faces(&topo, cube).unwrap();
        let cylinder = cylinder_shell(&mut topo, Point3::new(0.5, 0.5, 0.5), 2e-4, 1e-3, true);

        assert_eq!(shell_is_outward_oriented(&topo, &cylinder), None);
        assert_eq!(
            shell_orientation_about_centre(&topo, &cylinder),
            Some(false)
        );
        let (growth, holes) = perform_areas(&topo, &[cube.clone(), cylinder.clone()]);
        assert_eq!(growth, [cube]);
        assert_eq!(holes, [cylinder]);
    }

    /// A wire that goes round the axis does not close in the wall's
    /// parameters, so the covered reading has nothing to say about a shell
    /// with such a face, and the shell keeps the corner-fan rule.
    #[test]
    fn a_face_the_covered_reading_cannot_cover_leaves_the_shell_undecided() {
        let mut topo = Topology::new();
        let cube = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
        let cube = remus_topology::explorer::solid_faces(&topo, cube).unwrap();
        let cylinder = cylinder_shell(&mut topo, Point3::new(0.5, 0.5, 0.25), 0.2, 0.5, true);
        let (wall, lid) = (
            topo.face(cylinder[0]).unwrap(),
            topo.face(cylinder[2]).unwrap(),
        );
        // The wall again, with the lid's rim as an inner wire.
        let holed = Face::new_reversed(
            wall.outer_wire(),
            vec![lid.outer_wire()],
            wall.surface().clone(),
        );
        let holed = topo.add_face(holed);
        let shell = vec![holed, cylinder[1], cylinder[2]];

        let centre = Point3::new(0.5, 0.5, 0.5);
        assert!(revolved_face_flux(&topo, topo.face(holed).unwrap(), centre).is_none());
        assert_eq!(covered_shell_flux(&topo, &shell, centre), None);
        assert_eq!(shell_orientation_about_centre(&topo, &shell), None);
        let (growth, holes) = perform_areas(&topo, &[cube.clone(), shell.clone()]);
        assert_eq!(growth, [cube, shell]);
        assert!(holes.is_empty());
    }

    /// A reading whose sign depends on where it is taken from decides
    /// nothing. Two faces that both look up do not close, so their flux is
    /// positive about a point below both and negative about one above both.
    #[test]
    fn a_reading_that_turns_with_its_reference_decides_nothing() {
        let mut topo = Topology::new();
        let cube = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
        let top = remus_topology::explorer::solid_faces(&topo, cube)
            .unwrap()
            .into_iter()
            .find(|&fid| {
                face_normal_at(&topo, fid, Point3::new(0.5, 0.5, 1.0)).is_some_and(|n| n.z() > 0.5)
            })
            .unwrap();
        let lid = cylinder_shell(&mut topo, Point3::new(0.0, 0.0, 49.5), 2.0, 0.5, false)[2];
        let pair = vec![top, lid];

        let below = covered_shell_flux(&topo, &pair, Point3::new(0.0, 0.0, -10.0)).unwrap();
        let above = covered_shell_flux(&topo, &pair, Point3::new(0.0, 0.0, 60.0)).unwrap();
        assert!(below > 0.0 && above < 0.0, "{below} and {above}");
        assert_eq!(shell_orientation_about_centre(&topo, &pair), None);
    }

    /// The consistency check ignores wire debris that `normalize_face_wires`
    /// drops at assembly (an inner wire repeating an oriented edge, dangling
    /// edges) but still rejects a genuinely flipped face.
    #[test]
    fn shell_orientation_consistency_ignores_normalized_away_debris_but_not_a_flipped_face() {
        use remus_topology::edge::Edge;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        let mut topo = Topology::new();
        let solid = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
        let mut faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        assert!(
            shell_orientation_is_consistent(&topo, &faces),
            "a manifold cube is consistently oriented"
        );

        let with_inner = |topo: &mut Topology, fid: FaceId, inner: Vec<WireId>| -> FaceId {
            let face = topo.face(fid).unwrap();
            let (outer, surface) = (face.outer_wire(), face.surface().clone());
            let copy = if face.is_reversed() {
                Face::new_reversed(outer, inner, surface)
            } else {
                Face::new(outer, inner, surface)
            };
            topo.add_face(copy)
        };
        // Fresh edges used only by the debris: counted raw, each would be used
        // twice in one direction and read as inconsistent.
        let fresh_edge = |topo: &mut Topology, y: f64| {
            let a = topo.add_vertex(Vertex::new(Point3::new(0.25, y, 0.0), 1e-7));
            let b = topo.add_vertex(Vertex::new(Point3::new(0.5, y, 0.0), 1e-7));
            topo.add_edge(Edge::new(a, b, EdgeCurve::Line))
        };

        let spur = OrientedEdge::new(fresh_edge(&mut topo, 0.25), true);
        let debris = topo.add_wire(Wire::new(vec![spur, spur], false).unwrap());
        faces[0] = with_inner(&mut topo, faces[0], vec![debris]);
        assert!(
            shell_orientation_is_consistent(&topo, &faces),
            "an inner wire repeating an oriented edge is debris and is ignored"
        );

        // One dangling edge in two faces, the same way round once face
        // reversal is applied: pruning removes it from both.
        let dangling = fresh_edge(&mut topo, 0.75);
        for fi in [2, 3] {
            let forward = !topo.face(faces[fi]).unwrap().is_reversed();
            let wire = topo
                .add_wire(Wire::new(vec![OrientedEdge::new(dangling, forward)], false).unwrap());
            faces[fi] = with_inner(&mut topo, faces[fi], vec![wire]);
        }
        assert!(
            shell_orientation_is_consistent(&topo, &faces),
            "a dangling edge is pruned at assembly and is ignored"
        );

        let flipped = faces[1];
        let was_reversed = topo.face(flipped).unwrap().is_reversed();
        topo.face_mut(flipped).unwrap().set_reversed(!was_reversed);
        assert!(
            !shell_orientation_is_consistent(&topo, &faces),
            "a flipped face leaves its shared edges used twice in one direction"
        );
    }

    #[test]
    fn angle_with_ref_perpendicular() {
        let d1 = Vec3::new(1.0, 0.0, 0.0);
        let d2 = Vec3::new(0.0, 1.0, 0.0);
        let d_ref = Vec3::new(0.0, 0.0, 1.0);

        let angle = angle_with_ref(d1, d2, d_ref);
        assert!(
            (angle - std::f64::consts::FRAC_PI_2).abs() < 1e-10,
            "90° between X and Y around Z: got {angle}"
        );
    }

    #[test]
    fn angle_with_ref_opposite() {
        let d1 = Vec3::new(1.0, 0.0, 0.0);
        let d2 = Vec3::new(-1.0, 0.0, 0.0);
        let d_ref = Vec3::new(0.0, 0.0, 1.0);

        let angle = angle_with_ref(d1, d2, d_ref);
        assert!(
            (angle.abs() - std::f64::consts::PI).abs() < 1e-10,
            "180° between X and -X: got {angle}"
        );
    }

    #[test]
    fn angle_with_ref_negative() {
        let d1 = Vec3::new(0.0, 1.0, 0.0);
        let d2 = Vec3::new(1.0, 0.0, 0.0);
        let d_ref = Vec3::new(0.0, 0.0, 1.0);

        let angle = angle_with_ref(d1, d2, d_ref);
        assert!(
            (angle + std::f64::consts::FRAC_PI_2).abs() < 1e-10,
            "-90° between Y and X around Z: got {angle}"
        );
    }

    #[test]
    fn angle_with_ref_coplanar_same_direction() {
        let d1 = Vec3::new(1.0, 0.0, 0.0);
        let d2 = Vec3::new(1.0, 0.0, 0.0);
        let d_ref = Vec3::new(0.0, 0.0, 1.0);

        let angle = angle_with_ref(d1, d2, d_ref);
        assert!(angle.abs() < 1e-10, "0° between X and X: got {angle}");
    }

    #[test]
    fn open_growth_shell_aborts_assembly_instead_of_vanishing() {
        // Outer lump: a closed unit cube. Second lump: a translated cube with
        // one face REMOVED — a 5-face OPEN shell. Depending on which face is
        // omitted, the corner-fan volume signs it growth or hole; BOTH silent
        // discard paths deleted its material from a result that still read
        // watertight to every edge-pairing gate (the lite fused-foot). The
        // assembler must abort in every open >=4-face case so the boolean
        // falls back to the mesh path. Exercise each omission to cover both
        // branches.
        for omit in 0..6 {
            let mut topo = Topology::new();
            let outer = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
            let second = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
            let ids: Vec<_> = remus_topology::explorer::solid_faces(&topo, second).unwrap();
            let mut moved: DetHashSet<remus_topology::vertex::VertexId> = DetHashSet::default();
            for &fid in &ids {
                let face = topo.face(fid).unwrap();
                let wires: Vec<_> = std::iter::once(face.outer_wire())
                    .chain(face.inner_wires().iter().copied())
                    .collect();
                for wid in wires {
                    let oes: Vec<_> = topo.wire(wid).unwrap().edges().to_vec();
                    for oe in oes {
                        let e = topo.edge(oe.edge()).unwrap();
                        for vid in [e.start(), e.end()] {
                            if moved.insert(vid) {
                                let pnt = topo.vertex(vid).unwrap().point();
                                topo.vertex_mut(vid).unwrap().set_point(Point3::new(
                                    pnt.x() + 10.0,
                                    pnt.y(),
                                    pnt.z(),
                                ));
                            }
                        }
                    }
                }
            }
            let mut selected: Vec<SelectedFace> = Vec::new();
            for &fid in &remus_topology::explorer::solid_faces(&topo, outer).unwrap() {
                selected.push(SelectedFace {
                    face_id: fid,
                    source_face: fid,
                    reversed: false,
                });
            }
            for (i, &fid) in ids.iter().enumerate() {
                if i == omit {
                    continue;
                }
                selected.push(SelectedFace {
                    face_id: fid,
                    source_face: fid,
                    reversed: false,
                });
            }
            // An open shell whose fan volume WINS the outer selection is the
            // sanctioned-lenient open-outer case (Cut/Fuse keep "best
            // available" open results); the fail-safe covers NON-outer lumps
            // only. Skip omissions where the open group becomes the outer.
            let face_ids: Vec<_> = selected.iter().map(|sf| sf.face_id).collect();
            let shells = perform_loops(&topo, &face_ids).unwrap();
            let (growth, _) = perform_areas(&topo, &shells);
            let outer_is_open = growth
                .iter()
                .map(|g| (signed_volume_of_shell(&topo, g), g))
                .max_by(|a, b| a.0.total_cmp(&b.0))
                .is_some_and(|(_, g)| !shell_is_closed(&topo, g));
            if outer_is_open {
                continue;
            }
            let err = build_solid(
                &mut topo,
                &selected,
                &[],
                &mut crate::builder::split_types::EdgeLineageLog::default(),
            );
            assert!(
                matches!(err, Err(AlgoError::AssemblyFailed(_))),
                "omit={omit}: a 5-face open shell must abort assembly, got {err:?}"
            );
        }
    }

    #[test]
    fn mixed_edge_replacement_checks_interiors_on_each_carrier() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::CylindricalSurface;
        use remus_topology::{edge::Edge, vertex::Vertex};

        let mut topo = Topology::new();
        let origin = Point3::new(0., 0., 0.);
        let axis = Vec3::new(0., 0., 1.);
        let wall = FaceSurface::Cylinder(CylindricalSurface::new(origin, axis, 1.).unwrap());
        let cap = FaceSurface::Plane {
            normal: axis,
            d: 0.,
        };
        let a = topo.add_vertex(Vertex::new(Point3::new(1., 0., 0.), MERGE_TOL));
        let b = topo.add_vertex(Vertex::new(Point3::new(-1., 0., 0.), MERGE_TOL));
        let c = topo.add_vertex(Vertex::new(Point3::new(1., 0., 1.), MERGE_TOL));
        let chord = Edge::new(a, b, EdgeCurve::Line);
        let ruling = Edge::new(a, c, EdgeCurve::Line);
        assert!(fits_carrier(&topo, &chord, &cap).unwrap());
        assert!(!fits_carrier(&topo, &chord, &wall).unwrap());
        assert!(!fits_carrier(&topo, &ruling, &cap).unwrap());
        assert!(fits_carrier(&topo, &ruling, &wall).unwrap());

        // A small arc can be indistinguishable from its chord, even
        // though extrapolating its full circle would not be.
        let circle = Circle3D::new(origin, axis, 1.).unwrap();
        let p = topo.add_vertex(Vertex::new(circle.evaluate(0.), MERGE_TOL));
        for (angle, same) in [(1e-5, true), (0.1, false)] {
            let q = topo.add_vertex(Vertex::new(circle.evaluate(angle), MERGE_TOL));
            let mut arc = Edge::new(p, q, EdgeCurve::Circle(circle.clone()));
            arc.set_trim(Some((0., angle)));
            assert_eq!(
                arc_matches_line(&topo, &Edge::new(q, p, EdgeCurve::Line), &arc).unwrap(),
                same
            );
        }

        // Both semicircles have the same endpoints on both carriers.
        for (normal, fits) in [(axis, true), (Vec3::new(0., 1., 0.), false)] {
            let circle = Circle3D::new(origin, normal, 1.).unwrap();
            let arc = Edge::new(a, b, EdgeCurve::Circle(circle));
            for surface in [&wall, &cap] {
                assert_eq!(fits_carrier(&topo, &arc, surface).unwrap(), fits);
            }
        }
    }

    /// Lines and conics against a cone, held to 2,000 points along each: a
    /// segment's reading is the farthest of them, a conic's no less. Rulings
    /// and the cone's own circles and ellipses fit, chords between their
    /// points do not, on either nappe.
    #[test]
    fn edges_are_held_to_a_cone_over_their_whole_length() {
        let axis = Vec3::new(0.3, -0.4, 0.866).normalize().unwrap();
        let apex = Point3::new(5.0, -3.0, 2.0);
        for half_angle in [0.1_f64, 0.7, 1.4] {
            let cone = ConicalSurface::new(apex, axis, half_angle).unwrap();
            let (x, y, z) = (cone.x_axis(), cone.y_axis(), cone.axis());
            let (sin, cos) = half_angle.sin_cos();
            let from = |p: Point3| {
                let w = p - apex;
                let height = w.dot(z);
                (w - z * height).length() * sin - height.abs() * cos
            };
            let farthest = |at: &dyn Fn(f64) -> Point3| {
                (0..=2000)
                    .map(|i| from(at(f64::from(i) / 2000.0)).abs())
                    .fold(0.0, f64::max)
            };
            for nappe in [1.0, -1.0] {
                let on = |u: f64, v: f64| cone.evaluate(u, nappe * v);
                for (a, b, fits) in [
                    (apex, on(0.4, 3.0), true),
                    (on(0.4, 2.0), on(0.4, 7.0), true),
                    (on(0.4, 3.0), on(0.402, 3.0), false),
                    (on(0.4, 3.0), on(2.4, 5.0), false),
                    (on(0.4, 3.0), on(0.4 + PI, 3.0), false),
                    (on(0.4, 3.0) + z * 1e-3, on(0.4, 4.0), false),
                ] {
                    let leaves = segment_leaves_cone(&cone, a, b);
                    let sampled = farthest(&|t| a + (b - a) * t);
                    assert_eq!(leaves < 1e-12, fits, "{half_angle}: {leaves:e}");
                    assert!(leaves >= sampled - 1e-12, "{leaves:e} < {sampled:e}");
                    assert!(
                        leaves <= sampled * 1.001 + 1e-12,
                        "{leaves:e} > {sampled:e}"
                    );
                }
                // A circle square to the axis, then one lifted off, one too
                // wide and one leaning.
                let middle = apex + z * (nappe * 3.0 * sin);
                let radius = 3.0 * cos;
                for (center, u, v, fits) in [
                    (middle, x * radius, y * radius, true),
                    (middle + z * 1e-3, x * radius, y * radius, false),
                    (middle, x * (1.001 * radius), y * (1.001 * radius), false),
                    (middle, x * radius, (y + z * 0.01) * radius, false),
                ] {
                    let leaves = conic_leaves_cone(&cone, center, u, v);
                    let sampled = farthest(&|t| {
                        let (sin, cos) = (TAU * t).sin_cos();
                        center + u * cos + v * sin
                    });
                    assert_eq!(leaves < 1e-12, fits, "{half_angle}: {leaves:e}");
                    assert!(leaves >= sampled - 1e-12, "{leaves:e} < {sampled:e}");
                }
                // The plane `height = low + lean * across` cuts the ellipse
                // whose ends across lie where the plane meets the rulings.
                let (low, lean) = (4.0, 0.3 * half_angle.tan());
                let slope = half_angle.tan();
                let [far, near] = [low / (slope - lean), -low / (slope + lean)];
                let (mid, half) = (0.5 * (far + near), 0.5 * (far - near));
                let level = low + lean * mid;
                let wide = ((level / slope).powi(2) - mid * mid).sqrt();
                let center = apex + x * mid + z * (nappe * level);
                let along = (x + z * (nappe * lean)) * half;
                let leaves = conic_leaves_cone(&cone, center, along, y * wide);
                assert!(leaves < 1e-11, "{half_angle}: {leaves:e}");
                let leaves = conic_leaves_cone(&cone, center, along, y * (wide * 1.001));
                assert!(leaves > 1e-4 * wide * sin, "{half_angle}: {leaves:e}");
            }
            // One that crosses the apex's level has no bound.
            let level = conic_leaves_cone(&cone, apex, x, y);
            assert!(level.is_infinite());
        }
    }

    #[test]
    fn duplicate_edge_merge_detects_lens_through_same_family_alias() {
        use remus_math::curves::Circle3D;
        use remus_topology::{edge::Edge, face::Face, vertex::Vertex, wire::Wire};

        let mut topo = Topology::new();
        let a = topo.add_vertex(Vertex::new(Point3::new(-1.0, 0.0, 0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let line = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let arc = |topo: &mut Topology| {
            let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
            edge.set_trim(Some((std::f64::consts::PI, std::f64::consts::TAU)));
            topo.add_edge(edge)
        };
        let canonical_arc = arc(&mut topo);
        let alias_arc = arc(&mut topo);
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(line, true),
                    OrientedEdge::new(alias_arc, false),
                ],
                true,
            )
            .unwrap(),
        );
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let aliases: DetHashMap<_, _> =
            std::iter::once((alias_arc, (canonical_arc, false))).collect();
        let without_alias =
            unification_collapses_wire(&topo, &[face], &DetHashMap::default(), line, canonical_arc)
                .unwrap();
        let with_alias =
            unification_collapses_wire(&topo, &[face], &aliases, line, canonical_arc).unwrap();
        assert!(!without_alias);
        assert!(with_alias);

        let mate_wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(canonical_arc, true),
                    OrientedEdge::new(line, false),
                ],
                true,
            )
            .unwrap(),
        );
        let mate_face = topo.add_face(Face::new(
            mate_wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let mut faces = [face, mate_face];
        merge_duplicate_edges(&mut topo, &mut faces).unwrap();
        let lens = topo
            .wire(topo.face(faces[0]).unwrap().outer_wire())
            .unwrap();
        assert_ne!(lens.edges()[0].edge(), lens.edges()[1].edge());
        assert_eq!(lens.edges()[1].edge(), canonical_arc);
    }

    #[test]
    fn duplicate_edge_merge_distinguishes_curved_and_line_like_nurbs_lenses() {
        use remus_math::nurbs::curve::NurbsCurve;
        use remus_topology::{edge::Edge, face::Face, vertex::Vertex, wire::Wire};

        for (bow, spline_first, expect_distinct) in [
            (1.0, false, true),
            (1.0, true, true),
            (5e-5, false, false),
            (5e-5, true, false),
        ] {
            let mut topo = Topology::new();
            let a = Point3::new(-1.0, 0.0, 0.0);
            let b = Point3::new(1.0, 0.0, 0.0);
            let va = topo.add_vertex(Vertex::new(a, 1e-7));
            let vb = topo.add_vertex(Vertex::new(b, 1e-7));
            let curve = NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![a, Point3::new(0.0, bow, 0.0), b],
                vec![1.0; 3],
            )
            .unwrap();
            let mut spline = Edge::new(va, vb, EdgeCurve::NurbsCurve(curve));
            spline.set_trim(Some((0.0, 1.0)));
            let line = Edge::new(va, vb, EdgeCurve::Line);
            let (line_id, spline_id) = if spline_first {
                let spline_id = topo.add_edge(spline);
                (topo.add_edge(line), spline_id)
            } else {
                let line_id = topo.add_edge(line);
                (line_id, topo.add_edge(spline))
            };
            let wire = topo.add_wire(
                Wire::new(
                    vec![
                        OrientedEdge::new(line_id, true),
                        OrientedEdge::new(spline_id, false),
                    ],
                    true,
                )
                .unwrap(),
            );
            let face = topo.add_face(Face::new(
                wire,
                vec![],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    d: 0.0,
                },
            ));
            let mut faces = [face];
            merge_duplicate_edges(&mut topo, &mut faces).unwrap();
            let result = topo
                .wire(topo.face(faces[0]).unwrap().outer_wire())
                .unwrap();
            assert_eq!(
                result.edges()[0].edge() != result.edges()[1].edge(),
                expect_distinct,
                "bow={bow}, spline_first={spline_first}"
            );
        }
    }

    #[test]
    fn duplicate_edge_merge_distinguishes_curved_and_conic_like_nurbs_lenses() {
        use remus_math::curves::Circle3D;
        use remus_math::nurbs::interpolate;
        use remus_topology::{edge::Edge, face::Face, vertex::Vertex, wire::Wire};

        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
        let t0 = 0.0;
        let t1 = std::f64::consts::FRAC_PI_2;
        let a = circle.evaluate(t0);
        let b = circle.evaluate(t1);

        // Two-edge lens of a circle arc and a NURBS curve sharing both
        // endpoints: a genuinely deflected spline (bow=1.0) must remain
        // distinct in either edge-id order; a spline fitted to the circle arc
        // within FIT_BAND (bow=0.0) collapses as a fitted copy; a spline
        // following the complementary 3π/2 arc of the same circle stays
        // distinct.
        for (bow, complement, spline_first, expect_distinct) in [
            (1.0, false, false, true),
            (1.0, false, true, true),
            (0.0, false, false, false),
            (0.0, false, true, false),
            (0.0, true, false, true),
            (0.0, true, true, true),
        ] {
            let mut topo = Topology::new();
            let va = topo.add_vertex(Vertex::new(a, 1e-7));
            let vb = topo.add_vertex(Vertex::new(b, 1e-7));
            let pts: Vec<Point3> = (0..=16)
                .map(|k| {
                    #[allow(clippy::cast_precision_loss)]
                    let frac = k as f64 / 16.0;
                    let angle = if complement {
                        t0 - (std::f64::consts::TAU - (t1 - t0)) * frac
                    } else {
                        t0 + (t1 - t0) * frac
                    };
                    let p = circle.evaluate(angle);
                    Point3::new(
                        p.x(),
                        p.y(),
                        p.z() + bow * (std::f64::consts::PI * frac).sin(),
                    )
                })
                .collect();
            let curve = interpolate(&pts, 3).unwrap();
            let mut spline = Edge::new(va, vb, EdgeCurve::NurbsCurve(curve));
            spline.set_trim(Some((0.0, 1.0)));
            let mut arc = Edge::new(va, vb, EdgeCurve::Circle(circle.clone()));
            arc.set_trim(Some((t0, t1)));
            let (arc_id, spline_id) = if spline_first {
                let spline_id = topo.add_edge(spline);
                (topo.add_edge(arc), spline_id)
            } else {
                let arc_id = topo.add_edge(arc);
                (arc_id, topo.add_edge(spline))
            };
            let wire = topo.add_wire(
                Wire::new(
                    vec![
                        OrientedEdge::new(arc_id, true),
                        OrientedEdge::new(spline_id, false),
                    ],
                    true,
                )
                .unwrap(),
            );
            let face = topo.add_face(Face::new(
                wire,
                vec![],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    d: 0.0,
                },
            ));
            let mut faces = [face];
            merge_duplicate_edges(&mut topo, &mut faces).unwrap();
            let result = topo
                .wire(topo.face(faces[0]).unwrap().outer_wire())
                .unwrap();
            assert_eq!(
                result.edges()[0].edge() != result.edges()[1].edge(),
                expect_distinct,
                "bow={bow}, complement={complement}, spline_first={spline_first}"
            );
        }
    }

    /// A two-edge lens `[conic, spline]` on a planar face; whether the
    /// duplicate-edge merge unifies its edges.
    fn conic_nurbs_lens_merges(
        conic: EdgeCurve,
        conic_trim: (f64, f64),
        spline: remus_math::nurbs::curve::NurbsCurve,
        spline_trim: (f64, f64),
    ) -> bool {
        let (merged, declined) = two_arc_merge(
            conic,
            conic_trim,
            EdgeCurve::NurbsCurve(spline),
            spline_trim,
        );
        assert_eq!(!declined, merged, "declined pairs are reported");
        merged
    }

    #[test]
    fn duplicate_edge_merge_preserves_complementary_circle_ellipse_arcs() {
        use remus_math::curves::Ellipse3D;
        let ellipse = Ellipse3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            5.0,
            5.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let arc = EdgeCurve::Circle(quarter_circle(5.0));
        let round = EdgeCurve::Ellipse(ellipse);
        let first = (0.0, FRAC_PI_2);
        // Both trims run from +X to +Y. Only the first follows the quarter circle.
        for (trim, expected) in [(first, true), ((TAU, FRAC_PI_2), false)] {
            assert_eq!(
                two_arc_merge(arc.clone(), first, round.clone(), trim).0,
                expected
            );
            assert_eq!(
                two_arc_merge(round.clone(), trim, arc.clone(), first).0,
                expected
            );
        }
    }

    // Whether the two edges merged and whether assembly reported a declined pair.
    fn two_arc_merge(
        conic: EdgeCurve,
        conic_trim: (f64, f64),
        second: EdgeCurve,
        second_trim: (f64, f64),
    ) -> (bool, bool) {
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};
        let (a, b) = match &conic {
            EdgeCurve::Circle(c) => (c.evaluate(conic_trim.0), c.evaluate(conic_trim.1)),
            EdgeCurve::Ellipse(e) => (e.evaluate(conic_trim.0), e.evaluate(conic_trim.1)),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => unreachable!(),
        };
        let mut topo = Topology::new();
        let va = topo.add_vertex(Vertex::new(a, 1e-7));
        let vb = topo.add_vertex(Vertex::new(b, 1e-7));
        let mut arc = Edge::new(va, vb, conic);
        arc.set_trim(Some(conic_trim));
        let mut sp = Edge::new(va, vb, second);
        sp.set_trim(Some(second_trim));
        let arc_id = topo.add_edge(arc);
        let sp_id = topo.add_edge(sp);
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(arc_id, true),
                    OrientedEdge::new(sp_id, false),
                ],
                true,
            )
            .unwrap(),
        );
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let mut faces = [face];
        let checks = merge_duplicate_edges(&mut topo, &mut faces).unwrap();
        let result = topo
            .wire(topo.face(faces[0]).unwrap().outer_wire())
            .unwrap();
        let merged = result.edges()[0].edge() == result.edges()[1].edge();
        (merged, !checks.declined.is_empty())
    }

    /// Rational quadratic spans of the circle `|p| = r` in the xy plane
    /// between consecutive `angles`, joined at double knots `knots`.
    fn rational_circle_spans(
        r: f64,
        angles: &[f64],
        knots: &[f64],
    ) -> (Vec<Point3>, Vec<f64>, Vec<f64>) {
        assert_eq!(angles.len(), knots.len());
        let at = |t: f64, rad: f64| Point3::new(rad * t.cos(), rad * t.sin(), 0.0);
        let mut cps = vec![at(angles[0], r)];
        let mut ws = vec![1.0];
        let mut kv = vec![knots[0]; 3];
        for i in 1..angles.len() {
            let h = 0.5 * (angles[i] - angles[i - 1]);
            cps.push(at(angles[i - 1] + h, r / h.cos()));
            ws.push(h.cos());
            cps.push(at(angles[i], r));
            ws.push(1.0);
            let reps = if i + 1 == angles.len() { 3 } else { 2 };
            kv.extend(std::iter::repeat_n(knots[i], reps));
        }
        (cps, ws, kv)
    }

    fn quarter_circle(r: f64) -> remus_math::curves::Circle3D {
        remus_math::curves::Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            r,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// Review finding 1 (#1974): the identical quarter arc trimmed out of the
    /// second turn of a two-turn carrier is the arc's copy, whatever point of
    /// the first turn a whole-carrier projection would pick.
    #[test]
    fn duplicate_edge_merge_unifies_an_arc_copy_on_a_later_carrier_turn() {
        use remus_math::nurbs::curve::NurbsCurve;
        let quarters: Vec<f64> = (0..=8).map(|k| f64::from(k) * FRAC_PI_2).collect();
        let knots: Vec<f64> = (0..=8).map(f64::from).collect();
        let (cps, ws, kv) = rational_circle_spans(5.0, &quarters, &knots);
        let carrier = NurbsCurve::new(2, kv, cps, ws).unwrap();
        assert!(conic_nurbs_lens_merges(
            EdgeCurve::Circle(quarter_circle(5.0)),
            (0.0, FRAC_PI_2),
            carrier,
            (4.0, 5.0),
        ));
    }

    /// Review finding 1 (#1974) end to end: the arc and its later-turn copy as
    /// an out-and-back inner wire on a box cap. The pair unifies, the spur
    /// goes, and the box closes with every edge used twice.
    #[test]
    fn arc_copy_on_a_later_carrier_turn_closes_the_box() {
        use remus_math::nurbs::curve::NurbsCurve;
        let quarters: Vec<f64> = (0..=8).map(|k| f64::from(k) * FRAC_PI_2).collect();
        let knots: Vec<f64> = (0..=8).map(f64::from).collect();
        let (cps, ws, kv) = rational_circle_spans(5.0, &quarters, &knots);
        let carrier = NurbsCurve::new(2, kv, cps, ws).unwrap();
        let (solid, topo) =
            box_with_cap_lens(carrier, (4.0, 5.0), Vec3::new(0.0, 0.0, 0.0)).unwrap();
        let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        assert_eq!(faces.len(), 6);
        let mut uses: DetHashMap<EdgeId, usize> = DetHashMap::default();
        for &fid in &faces {
            let face = topo.face(fid).unwrap();
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oe in topo.wire(wid).unwrap().edges() {
                    *uses.entry(oe.edge()).or_default() += 1;
                }
            }
        }
        assert_eq!(uses.len(), 12);
        assert!(uses.values().all(|&n| n == 2), "edge uses: {uses:?}");
    }

    /// A lens the merge must keep apart, left as an out-and-back inner wire on
    /// a box cap, has nothing to pair with: assembly refuses rather than
    /// returning an open body.
    #[test]
    fn uncertified_cap_lens_refuses_instead_of_an_open_body() {
        use remus_math::nurbs::curve::NurbsCurve;
        let (mut cps, ws, kv) = rational_circle_spans(5.0, &[0.0, FRAC_PI_2], &[0.0, 1.0]);
        cps[1] = Point3::new(5.5, 5.5, 0.0);
        let lens = NurbsCurve::new(2, kv, cps, ws).unwrap();
        let err = box_with_cap_lens(lens, (0.0, 1.0), Vec3::new(0.0, 0.0, 0.0)).unwrap_err();
        assert!(
            matches!(&err, AlgoError::AssemblyFailed(msg) if msg.contains("certified")),
            "{err:?}"
        );
    }

    /// Review round 2, case 5 (#1974), a known limitation: the box-cap
    /// fixture with the arc's exact rational copy, translated 3e8 along x.
    /// The certificate's rounding allowance grows with the world coordinates
    /// and passes half the band there, so the pair is declined and the
    /// assembly refuses. It must stay a typed refusal, never an open body.
    /// Follow-up: certify in coordinates relative to the conic's centre
    /// (esaueng/remus#1978).
    #[test]
    fn far_translated_cap_copy_refuses_instead_of_an_open_body() {
        use remus_math::nurbs::curve::NurbsCurve;
        let (cps, ws, kv) = rational_circle_spans(5.0, &[0.0, FRAC_PI_2], &[0.0, 1.0]);
        let copy = NurbsCurve::new(2, kv, cps, ws).unwrap();
        // At the origin the copy closes the box.
        assert!(box_with_cap_lens(copy.clone(), (0.0, 1.0), Vec3::new(0.0, 0.0, 0.0)).is_ok());
        let err = box_with_cap_lens(copy, (0.0, 1.0), Vec3::new(3e8, 0.0, 0.0)).unwrap_err();
        assert!(
            matches!(&err, AlgoError::AssemblyFailed(msg) if msg.contains("certified")),
            "{err:?}"
        );
    }

    /// A 20-unit box whose top cap carries the out-and-back inner wire
    /// `[quarter circle r = 5 about (10, 10, 20), spline]`, through
    /// `build_solid`, all moved by `offset`. The spline is given about the
    /// origin and moved with the circle's centre.
    fn box_with_cap_lens(
        spline: remus_math::nurbs::curve::NurbsCurve,
        spline_trim: (f64, f64),
        offset: Vec3,
    ) -> Result<(SolidId, Topology), AlgoError> {
        use remus_math::nurbs::curve::NurbsCurve;
        use remus_topology::{edge::Edge, vertex::Vertex, wire::Wire};
        let mut topo = Topology::new();
        let cube = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
        let faces = remus_topology::explorer::solid_faces(&topo, cube).unwrap();
        let mut moved: DetHashSet<remus_topology::vertex::VertexId> = DetHashSet::default();
        let mut top = None;
        for &fid in &faces {
            let face = topo.face(fid).unwrap();
            let FaceSurface::Plane { normal, d } = *face.surface() else {
                unreachable!()
            };
            if normal.z() > 0.5 {
                top = Some(fid);
            }
            let oes: Vec<_> = topo.wire(face.outer_wire()).unwrap().edges().to_vec();
            topo.face_mut(fid).unwrap().set_surface(FaceSurface::Plane {
                normal,
                d: 20.0 * d + normal.dot(offset),
            });
            for oe in oes {
                let e = topo.edge(oe.edge()).unwrap();
                for vid in [e.start(), e.end()] {
                    if moved.insert(vid) {
                        let p = topo.vertex(vid).unwrap().point();
                        topo.vertex_mut(vid).unwrap().set_point(
                            Point3::new(20.0 * p.x(), 20.0 * p.y(), 20.0 * p.z()) + offset,
                        );
                    }
                }
            }
        }
        let top = top.unwrap();
        let centre = Vec3::new(10.0, 10.0, 20.0) + offset;
        let circle = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0) + centre,
            Vec3::new(0.0, 0.0, 1.0),
            5.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let spline = NurbsCurve::new(
            spline.degree(),
            spline.knots().to_vec(),
            spline
                .control_points()
                .iter()
                .map(|&p| p + centre)
                .collect(),
            spline.weights().to_vec(),
        )
        .unwrap();
        let va = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let vb = topo.add_vertex(Vertex::new(circle.evaluate(FRAC_PI_2), 1e-7));
        let mut arc = Edge::new(va, vb, EdgeCurve::Circle(circle));
        arc.set_trim(Some((0.0, FRAC_PI_2)));
        let mut sp = Edge::new(va, vb, EdgeCurve::NurbsCurve(spline));
        sp.set_trim(Some(spline_trim));
        let arc_id = topo.add_edge(arc);
        let sp_id = topo.add_edge(sp);
        let hole = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(arc_id, true),
                    OrientedEdge::new(sp_id, false),
                ],
                true,
            )
            .unwrap(),
        );
        let outer = topo.face(top).unwrap().outer_wire();
        topo.set_face_boundary_wires(top, outer, vec![hole])
            .unwrap();
        let selected: Vec<SelectedFace> = faces
            .iter()
            .map(|&fid| SelectedFace {
                face_id: fid,
                source_face: fid,
                reversed: false,
            })
            .collect();
        let solid = build_solid(
            &mut topo,
            &selected,
            &[],
            &mut crate::builder::split_types::EdgeLineageLog::default(),
        )?;
        Ok((solid, topo))
    }

    /// Largest distance of `curve` over `[s0, s1]` from the circle `|p| = r`
    /// in the xy plane, by dense sampling (an oracle independent of the
    /// certificate).
    fn sampled_circle_gap(
        curve: &remus_math::nurbs::curve::NurbsCurve,
        s0: f64,
        s1: f64,
        r: f64,
    ) -> f64 {
        (0..=20_000)
            .map(|k| {
                let p = curve.evaluate(s0 + (s1 - s0) * f64::from(k) / 20_000.0);
                (p.x().hypot(p.y()) - r).hypot(p.z())
            })
            .fold(0.0, f64::max)
    }

    /// Review finding 2 (#1974): a lens between the uniform samples. The
    /// quarter circle in rational spans at angles `0, 0.02, 0.04, π/2` (knots
    /// `0, 0.01, 0.02, 1`), interior control points pushed out by 1e-6 and the
    /// middle span's centre point by `bump` more. The merge must unify exactly
    /// the copies within the 1e-4 fit band: a 0.01 lens and one just outside
    /// the band stay apart; a bump that keeps the spline inside the band (the
    /// review's 6.2e-5 lens) is a fitted copy by the band's definition.
    #[test]
    fn duplicate_edge_merge_keeps_a_lens_between_uniform_samples() {
        use remus_math::nurbs::curve::NurbsCurve;
        const BAND: f64 = 1e-4;
        for bump in [0.02, 4e-4, 2.6e-4, 1.24e-4, 5e-5, 0.0] {
            let (mut cps, ws, kv) =
                rational_circle_spans(5.0, &[0.0, 0.02, 0.04, FRAC_PI_2], &[0.0, 0.01, 0.02, 1.0]);
            let last = cps.len() - 1;
            for (i, p) in cps.iter_mut().enumerate() {
                if i == 0 || i == last {
                    continue;
                }
                let radial = Vec3::new(p.x(), p.y(), 0.0).normalize().unwrap();
                *p = *p + radial * (1e-6 + if i == 3 { bump } else { 0.0 });
            }
            let curve = NurbsCurve::new(2, kv, cps, ws).unwrap();
            let gap = sampled_circle_gap(&curve, 0.0, 1.0, 5.0);
            let merged = conic_nurbs_lens_merges(
                EdgeCurve::Circle(quarter_circle(5.0)),
                (0.0, FRAC_PI_2),
                curve,
                (0.0, 1.0),
            );
            assert!(!merged || gap <= BAND, "bump={bump}: merged a {gap:e} lens");
            assert!(
                merged || gap > 0.8 * BAND,
                "bump={bump}: kept a {gap:e} fitted copy apart"
            );
            if bump >= 0.02 {
                assert!(gap > 9e-3, "bump={bump}: gap {gap:e}");
            }
        }
    }

    /// Review finding 3 (#1974): a flat ellipse (semiaxes 500 and 5) and its
    /// exact rational quarter with the middle control point moved along the
    /// minor axis. Within the band it unifies, past it the pair stays apart.
    #[test]
    fn duplicate_edge_merge_judges_a_flat_ellipse_copy_by_distance() {
        use remus_math::curves::Ellipse3D;
        use remus_math::nurbs::curve::NurbsCurve;
        let ellipse = Ellipse3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            500.0,
            5.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        // Distance to the ellipse by a fine parameter scan (independent oracle).
        let gap = |curve: &NurbsCurve| {
            (0..=4000)
                .map(|k| {
                    let p = curve.evaluate(f64::from(k) / 4000.0);
                    // Coarse scan, then Newton on (p − e(t))·e'(t) = 0.
                    let mut t = (0..=400)
                        .map(|j| FRAC_PI_2 * f64::from(j) / 400.0)
                        .min_by(|a, b| {
                            (p - ellipse.evaluate(*a))
                                .length()
                                .total_cmp(&(p - ellipse.evaluate(*b)).length())
                        })
                        .unwrap();
                    for _ in 0..50 {
                        let (c, s) = (t.cos(), t.sin());
                        let d1 = Vec3::new(-500.0 * s, 5.0 * c, 0.0);
                        let d2 = Vec3::new(-500.0 * c, -5.0 * s, 0.0);
                        let r = p - ellipse.evaluate(t);
                        let step = r.dot(d1) / (d1.dot(d1) - r.dot(d2));
                        t = (t + step).clamp(0.0, FRAC_PI_2);
                    }
                    (p - ellipse.evaluate(t)).length()
                })
                .fold(0.0, f64::max)
        };
        for (shift, expect_merge) in [(0.0, true), (1e-4, true), (1e-3, false)] {
            let curve = NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![
                    Point3::new(500.0, 0.0, 0.0),
                    Point3::new(500.0, 5.0 + shift, 0.0),
                    Point3::new(0.0, 5.0, 0.0),
                ],
                vec![1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0],
            )
            .unwrap();
            let g = gap(&curve);
            assert_eq!(g <= 1e-4, expect_merge, "shift={shift}: gap {g:e}");
            assert_eq!(
                conic_nurbs_lens_merges(
                    EdgeCurve::Ellipse(ellipse.clone()),
                    (0.0, FRAC_PI_2),
                    curve,
                    (0.0, 1.0),
                ),
                expect_merge,
                "shift={shift}: gap {g:e}"
            );
        }
    }

    #[test]
    fn duplicate_edge_merge_preserves_complementary_nurbs_branches() {
        use remus_math::nurbs::curve::NurbsCurve;
        use remus_topology::edge::Edge;
        use remus_topology::face::{Face, FaceSurface};
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::Wire;
        let mut topo = Topology::new();
        let a = Point3::new(-1.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let va = topo.add_vertex(Vertex::new(a, 1e-7));
        let vb = topo.add_vertex(Vertex::new(b, 1e-7));
        let mut faces = Vec::new();
        for _ in 0..2 {
            let mut edges = Vec::new();
            for y in [1.0, -1.0] {
                let curve = NurbsCurve::new(
                    2,
                    vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                    vec![a, Point3::new(0.0, y, 0.0), b],
                    vec![1.0; 3],
                )
                .unwrap();
                let mut edge = Edge::new(va, vb, EdgeCurve::NurbsCurve(curve));
                edge.set_trim(Some((0.0, 1.0)));
                edges.push(OrientedEdge::new(topo.add_edge(edge), y > 0.0));
            }
            let wire = topo.add_wire(Wire::new(edges, true).unwrap());
            faces.push(topo.add_face(Face::new(
                wire,
                vec![],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    d: 0.0,
                },
            )));
        }
        merge_duplicate_edges(&mut topo, &mut faces).unwrap();
        let wire_a = topo
            .wire(topo.face(faces[0]).unwrap().outer_wire())
            .unwrap();
        let wire_b = topo
            .wire(topo.face(faces[1]).unwrap().outer_wire())
            .unwrap();
        assert_ne!(wire_a.edges()[0].edge(), wire_a.edges()[1].edge());
        assert_eq!(wire_a.edges()[0].edge(), wire_b.edges()[0].edge());
        assert_eq!(wire_a.edges()[1].edge(), wire_b.edges()[1].edge());
    }

    #[test]
    fn branch_check_accepts_different_parameter_speeds_on_the_same_segment() {
        use remus_math::nurbs::curve::NurbsCurve;
        use remus_topology::{edge::Edge, vertex::Vertex};
        let mut topo = Topology::new();
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let va = topo.add_vertex(Vertex::new(a, 1e-7));
        let vb = topo.add_vertex(Vertex::new(b, 1e-7));
        let curve = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![a, a, b],
            vec![1.0; 3],
        )
        .unwrap();
        let mut spline = Edge::new(va, vb, EdgeCurve::NurbsCurve(curve));
        spline.set_trim(Some((0.0, 1.0)));
        assert!(point_on_edge_branch(&topo, &spline, Point3::new(0.5, 0.0, 0.0), 1e-7).unwrap());
        assert!(!point_on_edge_branch(&topo, &spline, Point3::new(0.5, 0.1, 0.0), 1e-7).unwrap());
    }
    #[test]
    fn vertex_welding_preserves_the_source_edge_tolerance() {
        use remus_math::nurbs::curve::NurbsCurve;
        use remus_topology::{
            edge::Edge,
            face::{Face, FaceSurface},
            vertex::Vertex,
            wire::Wire,
        };
        let mut topo = Topology::new();
        let points = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        let mut faces = Vec::new();
        for duplicate in [false, true] {
            let vertices = points.map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
            let mut edges = Vec::new();
            for i in 0..3 {
                let mut edge = if duplicate && i == 0 {
                    let curve = NurbsCurve::new(
                        2,
                        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                        vec![
                            Point3::new(0.0, 4e-5, 0.0),
                            Point3::new(0.5, 0.0, 0.0),
                            points[1],
                        ],
                        vec![1.0; 3],
                    )
                    .unwrap();
                    Edge::with_tolerance(
                        vertices[i],
                        vertices[(i + 1) % 3],
                        EdgeCurve::NurbsCurve(curve),
                        Some(5e-5),
                    )
                } else {
                    Edge::new(vertices[i], vertices[(i + 1) % 3], EdgeCurve::Line)
                };
                if duplicate && i == 0 {
                    edge.set_trim(Some((0.0, 1.0)));
                }
                edges.push(OrientedEdge::new(topo.add_edge(edge), true));
            }
            let wire = topo.add_wire(Wire::new(edges, true).unwrap());
            faces.push(topo.add_face(Face::new(
                wire,
                vec![],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    d: 0.0,
                },
            )));
        }
        weld_coincident_vertices(
            &mut topo,
            &mut faces,
            &mut crate::builder::split_types::EdgeLineageLog::default(),
        )
        .unwrap();
        let wire = topo
            .wire(topo.face(faces[1]).unwrap().outer_wire())
            .unwrap();
        let edge = topo.edge(wire.edges()[0].edge()).unwrap();
        assert_eq!(edge.tolerance(), Some(5e-5));
        assert_eq!(edge.strict_domain().unwrap(), (0.0, 1.0));
    }

    /// The orthographic chart along a hemisphere's rim reads only holes on
    /// the side the rim's winding bounds. A hole on the far side contradicts
    /// that winding, and an outer wire the chart cannot sample is no reason
    /// to fail: both keep the longitude chart, as before.
    #[test]
    fn hemisphere_chart_reads_only_holes_on_its_side() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::SphericalSurface;
        use remus_topology::edge::Edge;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::Wire;

        let (x, y, z) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let (centre, radius) = (Point3::new(3.0, -2.0, 5.0), 10.0);
        let sphere = SphericalSurface::with_axis(centre, radius, z).unwrap();
        // One closed circle edge, run counter-clockwise about its normal.
        let ring = |topo: &mut Topology, circle: Circle3D, trimmed: bool| {
            let v = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
            let mut edge = Edge::new(v, v, EdgeCurve::Circle(circle));
            if trimmed {
                edge.set_trim(Some((0.0, TAU)));
            }
            let e = topo.add_edge(edge);
            topo.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap())
        };
        // A cap of angular radius 0.3 about a direction 0.6 off a pole, its
        // circle wound counter-clockwise about the outward normal there,
        // like the rim: the wrong way for a hole.
        let hole = |topo: &mut Topology, pole: f64| {
            let dir = z * (pole * 0.6_f64.cos()) + x * 0.6_f64.sin();
            let circle = Circle3D::with_axes(
                centre + dir * (radius * 0.3_f64.cos()),
                dir,
                radius * 0.3_f64.sin(),
                y,
                dir.cross(y),
            )
            .unwrap();
            ring(topo, circle, true)
        };
        let equator = Circle3D::with_axes(centre, z, radius, x, y).unwrap();

        let mut topo = Topology::new();
        let outer = ring(&mut topo, equator.clone(), true);
        let axis = sphere_great_circle_axis(&topo, outer, &sphere)
            .unwrap()
            .unwrap();
        assert!((axis - z).length() < 1e-12, "{axis:?}");
        let north = hole(&mut topo, 1.0);
        let south = hole(&mut topo, -1.0);
        assert!(
            sphere_hemisphere_loop_area(&topo, north, &sphere, axis)
                .unwrap()
                .is_some_and(|area| area > 0.0)
        );
        assert_eq!(
            sphere_hemisphere_loop_area(&topo, south, &sphere, axis).unwrap(),
            None
        );
        // The longitude chart still reads the far hole the right way: it
        // runs with the outward normal there.
        assert!(
            sphere_wire_chart_area(&topo, south, &sphere)
                .unwrap()
                .is_some_and(|area| area > 0.0)
        );

        // An outer rim with no trim to sample: the hole is still reversed.
        let mut topo = Topology::new();
        let outer = ring(&mut topo, equator, false);
        let north = hole(&mut topo, 1.0);
        let face = topo.add_face(Face::new(outer, vec![north], FaceSurface::Sphere(sphere)));
        orient_revolved_face_wires(
            &mut topo,
            &[SelectedFace {
                face_id: face,
                source_face: face,
                reversed: false,
            }],
        )
        .unwrap();
        let inners = topo.face(face).unwrap().inner_wires();
        assert_eq!(inners.len(), 1);
        assert!(!topo.wire(inners[0]).unwrap().edges()[0].is_forward());
    }
}

mod conic_fit;

#[cfg(test)]
mod helper_oracle_tests;

#[cfg(test)]
mod arc_refine_oracle_tests;

#[cfg(test)]
mod touching_hole_tests;
