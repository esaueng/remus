//! Resize a bounded rolling-ball band by delete plus rebuild (imported
//! feature editing, phase 5).
//!
//! A NURBS band that no exact or measured read proves but
//! [`crate::blend_face`] bounds within the policy's tiers (a run-out band of
//! an imported pipe tee) is never edited in place: the whole band (every
//! bounded face it continues into on the same supports at a compatible
//! radius) is deleted by [`crate::delete_faces::delete_faces`], which
//! restores the sharp edge between its two supports from their exact
//! carriers, and that sharp edge is filleted again at the new radius by
//! [`crate::blend_ops::fillet_cascade`]. The old surface contributes nothing
//! to the result but its measured radius, which the caller's witness must
//! match within the reading's bound.
//!
//! Every face is read again here, immediately before the edit: the caller's
//! classification is never trusted. A face touching the band that does not
//! read, or reads on other supports, at another radius or on the other side,
//! refuses the edit. The result passes strict validation, has a closed
//! manifold mesh and changes the volume on the side the band's convexity
//! calls for, or the edit refuses; the caller runs it in a transaction.
//!
//! Native only, like the bounded read it starts from.

use remus_math::compact_sort::CollectBTreeSet;
use std::collections::{BTreeMap, BTreeSet};

use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{face_edges, face_vertices, solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::EntityKind;
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use super::{
    QualifiedBlendResize, ResizeBlendError, ResizeBlendQuality, ResizeBlendResult, reconstruction,
    require_closed_mesh, validate_exact_result, validate_volume_progress,
};
use crate::OperationsError;
use crate::blend_face::{BlendFaceReading, BlendFaceTier, recognize_blend_face};
use crate::evolution::EvolutionMap;

/// Deflection the volume checks measure at, as the exact band path does.
const VOLUME_DEFLECTION: f64 = 0.05;

/// Resize the bounded band containing `face` to `new_radius` (zero restores
/// the sharp edge). `Ok(None)` when `face` is not a NURBS face that reads as
/// a bounded rolling-ball band: the caller keeps its own refusal.
///
/// # Errors
///
/// [`ResizeBlendError::RadiusMismatch`] when `expected_radius` lies farther
/// from the measured radius than the reading's bound; a typed
/// reconstruction refusal when the band touches a face that does not read
/// as the same band, when the delete or the fillet refuses, or when the
/// result fails a postcondition. A refusal allocates nothing in `topo`.
pub(super) fn resize(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    expected_radius: f64,
    new_radius: f64,
) -> Result<Option<QualifiedBlendResize>, OperationsError> {
    if !matches!(topo.face(face)?.surface(), FaceSurface::Nurbs(_)) {
        return Ok(None);
    }
    let tolerance = Tolerance::new().linear;
    if !new_radius.is_finite() || new_radius < 0.0 || (new_radius > 0.0 && new_radius <= tolerance)
    {
        return Ok(None);
    }
    let Ok(seed) = recognize_blend_face(topo, solid, face)? else {
        return Ok(None);
    };
    if (expected_radius - seed.radius).abs() > seed.bound().max(tolerance) {
        return Err(ResizeBlendError::RadiusMismatch {
            expected: expected_radius,
            actual: seed.radius,
        }
        .into());
    }
    let band = collect_band(topo, solid, seed)?;
    let faces: Vec<FaceId> = band.iter().map(|reading| reading.face).collect();
    let quality = ResizeBlendQuality::Approximate {
        measured_radius: band[0].radius,
        max_deviation: band.iter().map(BlendFaceReading::bound).fold(0.0, f64::max),
        tier: if band
            .iter()
            .any(|reading| reading.tier == BlendFaceTier::Approximate)
        {
            BlendFaceTier::Approximate
        } else {
            BlendFaceTier::Recognized
        },
        sources: faces,
    };
    // The edit runs on a private clone (face handles kept), so a refusal
    // allocates nothing in the caller's arena; only the accepted result is
    // copied back.
    let mut work = topo.clone();
    let (built, evolution) = rebuild(&mut work, solid, &band, new_radius)?;
    let copied = crate::copy::copy_solid_between_with_entity_map(&work, topo, built)?;
    let image = |index: usize| -> Result<usize, OperationsError> {
        copied
            .face_map
            .get(&index)
            .map(|face| face.index())
            .ok_or_else(|| reconstruction(format!("result face {index} was not copied out")))
    };
    let mut mapped = EvolutionMap {
        origin: evolution.origin,
        deleted: evolution.deleted,
        ..EvolutionMap::new()
    };
    for (source, outputs) in evolution.modified {
        for output in outputs {
            mapped.add_modified(source, image(output)?);
        }
    }
    for (source, outputs) in evolution.generated {
        for output in outputs {
            mapped.add_generated(source, image(output)?);
        }
    }
    for (output, candidates) in evolution.unresolved {
        mapped.add_unresolved(image(output)?, candidates);
    }
    Ok(Some(QualifiedBlendResize {
        result: ResizeBlendResult {
            solid: copied.solid,
            evolution: mapped,
        },
        quality,
    }))
}

/// Delete `band` from `solid` in `work` and fillet its restored sharp edge
/// at `new_radius` (zero keeps it sharp), with every postcondition; the
/// result and its face evolution from `solid`.
fn rebuild(
    work: &mut Topology,
    solid: SolidId,
    band: &[BlendFaceReading],
    new_radius: f64,
) -> Result<(SolidId, EvolutionMap), OperationsError> {
    let faces: Vec<FaceId> = band.iter().map(|reading| reading.face).collect();
    let input_volume = crate::measure::solid_volume(work, solid, VOLUME_DEFLECTION)?;
    let deleted = crate::delete_faces::delete_faces(work, solid, &faces).map_err(|error| {
        reconstruction(format!(
            "the bounded band could not be deleted to its sharp edge: {error}"
        ))
    })?;
    let sharp = deleted.solid;
    validate_exact_result(work, sharp, "bounded band's sharp restoration")?;
    let sharp_volume = crate::measure::solid_volume(work, sharp, VOLUME_DEFLECTION)?;
    let convex = band[0].convex;
    // A round (convex) removed material from its sharp edge; a fillet added
    // it.
    check_side(convex, input_volume, sharp_volume, "the band read")?;
    if new_radius <= 0.0 {
        return Ok((sharp, deleted.evolution));
    }

    let edges = sharp_edges(work, band, &deleted)?;
    let filletable = crate::query::filter_filletable_edges(work, sharp, &edges)?;
    if filletable.len() != edges.len() {
        return Err(reconstruction(format!(
            "{} of the bounded band's {} restored sharp edges are not filletable",
            edges.len() - filletable.len(),
            edges.len()
        )));
    }
    let rebuilt =
        crate::blend_ops::fillet_cascade(work, sharp, &edges, new_radius).map_err(|error| {
            reconstruction(format!(
                "the bounded band's sharp edge did not fillet: {error}"
            ))
        })?;
    if rebuilt.is_partial || !rebuilt.failed.is_empty() {
        return Err(reconstruction(
            "the bounded band's sharp edge filleted only in part",
        ));
    }
    validate_exact_result(work, rebuilt.solid, "resized bounded band")?;
    require_closed_mesh(work, rebuilt.solid)?;
    let result_volume = crate::measure::solid_volume(work, rebuilt.solid, VOLUME_DEFLECTION)?;
    check_side(convex, result_volume, sharp_volume, "the rebuilt band")?;
    validate_volume_progress(
        input_volume,
        sharp_volume,
        result_volume,
        band[0].radius,
        new_radius,
    )?;
    Ok((
        rebuilt.solid,
        compose(
            work,
            rebuilt.solid,
            &deleted.evolution,
            rebuilt.face_origins.as_ref(),
        )?,
    ))
}

/// Refuse unless `blended` lies on the side of `sharp` a band of this
/// convexity puts it: below for a round, above for a fillet.
fn check_side(convex: bool, blended: f64, sharp: f64, what: &str) -> Result<(), OperationsError> {
    let effect = blended - sharp;
    let slack = 1e-9 * sharp.abs().max(1.0);
    let right = if convex {
        effect < -slack
    } else {
        effect > slack
    };
    if right {
        return Ok(());
    }
    Err(reconstruction(format!(
        "{what} changes the volume by {effect} from its sharp edge; a {} band must {} material",
        if convex { "convex" } else { "concave" },
        if convex { "remove" } else { "add" }
    )))
}

/// Distance from `point` to the carrier `surface`.
fn off_carrier(surface: &FaceSurface, point: Point3) -> f64 {
    surface
        .project_point(point)
        .and_then(|(u, v)| surface.evaluate(u, v))
        .map_or(f64::INFINITY, |foot| (foot - point).length())
}

/// Whether the support sides `a` and `b` lie on one carrier: every vertex of
/// each side's faces lies on the other side's first carrier, within the
/// faces' own tolerance of the model.
fn same_side(topo: &Topology, a: &[FaceId], b: &[FaceId]) -> Result<bool, OperationsError> {
    if a.iter().any(|face| b.contains(face)) {
        return Ok(true);
    }
    let tolerance = 1e3 * Tolerance::new().linear;
    for (from, to) in [(a, b), (b, a)] {
        let Some(&carrier) = to.first() else {
            return Ok(false);
        };
        let carrier = topo.face(carrier)?.surface().clone();
        if !carrier.is_analytic() {
            return Ok(false);
        }
        for &face in from {
            if std::mem::discriminant(topo.face(face)?.surface())
                != std::mem::discriminant(&carrier)
            {
                return Ok(false);
            }
            for vertex in face_vertices(topo, face)? {
                if off_carrier(&carrier, topo.vertex(vertex)?.point()) > tolerance {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// Whether `other` reads as the same band as `seed`: the same convexity,
/// supports on the same two carriers (in either order), and radii within
/// the two bounds.
fn same_band(
    topo: &Topology,
    seed: &BlendFaceReading,
    other: &BlendFaceReading,
) -> Result<bool, OperationsError> {
    if seed.convex != other.convex
        || (seed.radius - other.radius).abs()
            > seed.bound() + other.bound() + Tolerance::new().linear
    {
        return Ok(false);
    }
    let [a0, a1] = &seed.supports;
    let [b0, b1] = &other.supports;
    Ok((same_side(topo, a0, b0)? && same_side(topo, a1, b1)?)
        || (same_side(topo, a0, b1)? && same_side(topo, a1, b0)?))
}

/// Read the bounded band containing `face` without editing it: every face
/// of the band [`resize`] would replace, each read now. `Ok(None)` when
/// `face` is not a NURBS face that [`recognize_blend_face`] reads.
///
/// # Errors
///
/// The band refusal [`resize`] would give: a face touching the band that
/// does not read as the same band, or an analytic face meeting it
/// tangentially along an edge.
pub fn read_band(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
) -> Result<Option<Vec<BlendFaceReading>>, OperationsError> {
    if !matches!(topo.face(face)?.surface(), FaceSurface::Nurbs(_)) {
        return Ok(None);
    }
    let Ok(seed) = recognize_blend_face(topo, solid, face)? else {
        return Ok(None);
    };
    collect_band(topo, solid, seed).map(Some)
}

/// The band `seed` belongs to: every face touching one of its faces (along
/// an edge or at a vertex: run-out bands meet only at their tips) that is
/// not a support, read as the same band. A NURBS face touching it that does
/// not read so refuses the edit; an analytic face that is no support is an
/// end of the band.
fn collect_band(
    topo: &Topology,
    solid: SolidId,
    seed: BlendFaceReading,
) -> Result<Vec<BlendFaceReading>, OperationsError> {
    let faces = solid_faces(topo, solid)?;
    let mut vertices: BTreeMap<FaceId, BTreeSet<VertexId>> = BTreeMap::new();
    for &face in &faces {
        vertices.insert(
            face,
            face_vertices(topo, face)?.into_iter().collect_btree_set(),
        );
    }
    let adjacency = AdjacencyIndex::build(topo, solid)?;
    let mut band = vec![seed];
    let mut next = 0;
    while next < band.len() {
        let current = band[next].face;
        next += 1;
        let supports: BTreeSet<FaceId> = band
            .iter()
            .flat_map(|reading| reading.supports.iter().flatten().copied())
            .collect_btree_set();
        let current_edges: Vec<EdgeId> = face_edges(topo, current)?;
        let touching: BTreeSet<FaceId> = faces
            .iter()
            .copied()
            .filter(|&other| {
                other != current
                    && (adjacency.neighbors_of_face(current).contains(&other)
                        || !vertices[&current].is_disjoint(&vertices[&other]))
            })
            .collect_btree_set();
        for other in touching {
            if supports.contains(&other) || band.iter().any(|reading| reading.face == other) {
                continue;
            }
            if !matches!(topo.face(other)?.surface(), FaceSurface::Nurbs(_)) {
                // An analytic face sharing an edge tangentially with the
                // band (a riding round, torus, or corner patch) cannot be
                // left in place while the band is replaced.
                for &edge in &current_edges {
                    if adjacency.faces_for_edge(edge).contains(&other) {
                        let angle = crate::query::edge_normal_angle(topo, edge, current, other)?;
                        if angle.is_none_or(|a| a <= crate::blend_face::BLEND_FACE_TANGENT_ANGLE) {
                            return Err(reconstruction(format!(
                                "bounded band face {} meets non-support analytic face {} tangentially along edge {}",
                                current.index(),
                                other.index(),
                                edge.index()
                            )));
                        }
                    }
                }
                continue;
            }
            let reading = match recognize_blend_face(topo, solid, other)? {
                Ok(reading) if same_band(topo, &band[0], &reading)? => reading,
                Ok(_) => {
                    return Err(reconstruction(format!(
                        "bounded band face {} touches face {}, a blend on other supports, at another radius or on the other side",
                        current.index(),
                        other.index()
                    )));
                }
                Err(refusal) => {
                    return Err(reconstruction(format!(
                        "bounded band face {} touches face {}, which does not read as a blend: {refusal}",
                        current.index(),
                        other.index()
                    )));
                }
            };
            band.push(reading);
        }
    }
    Ok(band)
}

/// The sharp edges the delete restored between the band's two supports:
/// edges of the sharp body that are no image of a source edge off the band,
/// between an image of
/// a first-side support and an image of a second-side support. Refuses
/// unless there is at least one.
fn sharp_edges(
    topo: &Topology,
    band: &[BlendFaceReading],
    deleted: &crate::delete_faces::DeleteFacesResult,
) -> Result<Vec<EdgeId>, OperationsError> {
    let images = |side: usize| -> Result<BTreeSet<FaceId>, OperationsError> {
        let mut out = BTreeSet::new();
        for (index, reading) in band.iter().enumerate() {
            // Each reading's sides are matched to the seed's.
            let ours = if index == 0
                || same_side(topo, &band[0].supports[side], &reading.supports[side])?
            {
                &reading.supports[side]
            } else {
                &reading.supports[1 - side]
            };
            for support in ours {
                for &image in deleted
                    .evolution
                    .modified
                    .get(&support.index())
                    .into_iter()
                    .flatten()
                {
                    out.insert(topo.face_id_from_index(image).ok_or_else(|| {
                        reconstruction(format!("support image {image} is not in the arena"))
                    })?);
                }
            }
        }
        Ok(out)
    };
    let (first, second) = (images(0)?, images(1)?);
    // The band's own boundary edges become the restored edge; every other
    // source edge's image was there before.
    let mut band_edges = BTreeSet::new();
    for reading in band {
        band_edges.extend(
            face_edges(topo, reading.face)?
                .into_iter()
                .map(EdgeId::index),
        );
    }
    let kept: BTreeSet<usize> = deleted
        .boundary_history
        .iter()
        .filter(|(source, _)| {
            source.kind == EntityKind::Edge && !band_edges.contains(&source.index)
        })
        .filter_map(|(_, target)| *target)
        .map(|target| target.index)
        .collect_btree_set();
    let adjacency = AdjacencyIndex::build(topo, deleted.solid)?;
    let mut sharp = Vec::new();
    for edge in solid_edges(topo, deleted.solid)? {
        if kept.contains(&edge.index()) {
            continue;
        }
        let faces = adjacency.faces_for_edge(edge);
        let between = faces.len() == 2
            && ((first.contains(&faces[0]) && second.contains(&faces[1]))
                || (first.contains(&faces[1]) && second.contains(&faces[0])));
        if between {
            sharp.push(edge);
        }
    }
    if sharp.is_empty() {
        return Err(reconstruction(
            "the bounded band's delete restored no sharp edge between its supports",
        ));
    }
    Ok(sharp)
}

/// `delete` (source to sharp body) followed by the fillet's construction
/// record `origins` (sharp body to result). Without a record, keeps
/// `delete`'s origin and deleted faces and marks every result face
/// unresolved.
fn compose(
    work: &Topology,
    result_solid: SolidId,
    delete: &EvolutionMap,
    origins: Option<&remus_blend::BlendFaceOrigins>,
) -> Result<EvolutionMap, OperationsError> {
    let Some(origins) = origins else {
        let mut evolution = EvolutionMap {
            origin: delete.origin,
            deleted: delete.deleted.clone(),
            ..EvolutionMap::new()
        };
        for face in solid_faces(work, result_solid)? {
            evolution.add_unresolved(face.index(), Vec::new());
        }
        return Ok(evolution);
    };
    let mut sources_of: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (&source, sharps) in &delete.modified {
        for &sharp in sharps {
            sources_of.entry(sharp).or_default().push(source);
        }
    }
    let mut evolution = EvolutionMap {
        origin: delete.origin,
        ..EvolutionMap::exact()
    };
    let mut carried = BTreeSet::new();
    for &(sharp, result) in &origins.survived {
        for &source in sources_of.get(&sharp.index()).into_iter().flatten() {
            evolution.add_modified(source, result.index());
            carried.insert(source);
        }
    }
    for (result, bases) in &origins.created {
        let mapped: Vec<usize> = bases
            .iter()
            .flat_map(|base| sources_of.get(&base.index()).into_iter().flatten().copied())
            .collect();
        if mapped.is_empty()
            || bases
                .iter()
                .any(|base| !sources_of.contains_key(&base.index()))
        {
            evolution.add_unresolved(result.index(), mapped);
        } else {
            for source in mapped {
                evolution.add_generated(source, result.index());
            }
        }
    }
    for result in &origins.created_unattributed {
        evolution.add_unresolved(result.index(), Vec::new());
    }
    for &source in &delete.deleted {
        evolution.add_deleted(source);
    }
    for &source in delete.modified.keys() {
        if !carried.contains(&source) {
            evolution.add_deleted(source);
        }
    }
    Ok(evolution)
}
