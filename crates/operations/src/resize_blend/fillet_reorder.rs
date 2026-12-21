//! Fillets that run onto earlier blend bands.
//!
//! A new fillet's tangent chain follows an earlier band's arc whenever the
//! selected edge runs into that band. A rolling ball can follow a convex band
//! only while its radius is no larger than the band's: above that the band's
//! offset is empty and both engines refuse. Filleting the larger edges first
//! never meets that limit, so the refusal depends only on the order the
//! fillets were made in.
//!
//! This module removes that limit. It restores the sharp edge under every
//! smaller band on the chain, fillets the selection at its radius on the
//! sharp body, then rebuilds the removed bands in descending radius order.
//! The selection is the chain the new fillet has on the body as given: every
//! other edge it reaches over a band's end takes the new radius, whether the
//! band came from an earlier fillet call or was built rounded (an extruded
//! outline's corner), so a body rounds alike whatever its history. Only the
//! removed bands themselves come back at their own radii. A rebuilt band
//! follows its own tangent chain, so it may continue around a corner the
//! larger fillet created. When both runs belonged to one tangent rim, smooth
//! the ledge under the new ball back into the original profile.
//!
//! Some corners build only in one order whatever the radii: a concave edge
//! filleted after the two convex edges mitred over its reflex corner runs into
//! that mitre, while the convex pair filleted after the concave edge rides its
//! band's end as a torus. When the smaller-band pass does not apply, every
//! band the chain runs onto is rebuilt after the selection the same way.

use remus_math::det_hash::{DetHashMap, DetHashSet};

use remus_blend::{BlendEngine, BlendResult};
use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::{OrientedEdge, Topology};

use super::{
    BandDescription, BlendMovePlan, blend_region_supports, blend_surface, describe_band,
    distinct_faces, face_edges, reconstruction, remap_plan, remove_blend_region,
    resolve_support_pair_edges, shared_edges, solid_adjacency, support_pairs_for_edges,
    validate_exact_result,
};
use crate::OperationsError;

/// Fillet `edges` at `radius` by rebuilding the earlier bands its tangent
/// chain runs onto after it: the smaller ones first, every one if that does
/// not apply or build.
///
/// `fillet` is the blend that runs on each sharp or rebuilt stage; it must not
/// itself call back into this function. Returns `Ok(None)`, having changed
/// nothing, when the chain meets no band or a selected edge borders one (that
/// edge would not survive the removal). The caller owns the transaction: any
/// error leaves partial stages in the arena.
///
/// The result carries no face origins: its bands were rebuilt, so faces are
/// not traced through the intermediate sharp stages.
///
/// # Errors
///
/// Returns the first refusal of a removal, a fillet stage, or the final
/// validation.
pub fn fillet_across_earlier_blends(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
    mut fillet: impl FnMut(
        &mut Topology,
        SolidId,
        &[EdgeId],
        f64,
    ) -> Result<BlendResult, OperationsError>,
) -> Result<Option<BlendResult>, OperationsError> {
    // Smaller bands first: a larger band on the chain stays where it is, so
    // nothing that pass builds rebuilds a band it did not have to.
    let smaller = crate::blend_ops::preview_checks::optional(|| {
        crate::blend_ops::preview_checks::transaction(topo, |topo| {
            reorder(topo, solid, edges, radius, true, &mut fillet)
        })
    });
    if let Ok(Some(result)) = smaller {
        return Ok(Some(result));
    }
    reorder(topo, solid, edges, radius, false, &mut fillet)
}

#[allow(clippy::too_many_lines)]
fn reorder<F>(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
    smaller_only: bool,
    fillet: &mut F,
) -> Result<Option<BlendResult>, OperationsError>
where
    F: FnMut(&mut Topology, SolidId, &[EdgeId], f64) -> Result<BlendResult, OperationsError>,
{
    let tol = Tolerance::new();
    let Ok(chain) = remus_blend::g1_chain::expand_g1_chain(topo, solid, edges, tol) else {
        return Ok(None);
    };
    let adjacency = solid_adjacency(topo, solid)?;
    let is_seed_band = |face: FaceId| -> Result<bool, OperationsError> {
        Ok(blend_surface(topo.face(face)?.surface())
            .is_some_and(|(_, band)| !smaller_only || band < radius - tol.linear))
    };
    let mut seeds = Vec::new();
    let mut removed = DetHashSet::default();
    for &edge in &chain {
        for &face in adjacency.faces_for_edge(edge) {
            if is_seed_band(face)? {
                seeds.push(face);
                removed.insert(edge);
            }
        }
    }
    seeds.compact_sort_unstable_by_key(|face| face.index());
    seeds.dedup();
    if seeds.is_empty() {
        return Ok(None);
    }
    let mut selected_faces = Vec::new();
    for &edge in edges {
        for &face in adjacency.faces_for_edge(edge) {
            if is_seed_band(face)? {
                return Ok(None);
            }
            selected_faces.push(face);
        }
    }
    // Removing a corner band breaks a tangent rim into separate runs. A
    // fresh expansion from just the pick on the sharp body can no longer
    // reach the far side. Carry every surviving edge of a complete planar
    // rim through the same support map. On an open chain, carry the two
    // runs flanking a swept profile turn. Independently built blend ends
    // keep their picked-edge order: the earlier fillet can itself continue
    // onto the next edge when rebuilt.
    let members: DetHashSet<_> = chain.into_iter().collect();
    let mut rim_edges = DetHashSet::default();
    let profile_arcs = std::cell::OnceCell::new();
    for face in distinct_faces(&selected_faces) {
        let cap = topo.face(face)?;
        if cap.effective_plane_normal().is_none() {
            continue;
        }
        for wire in std::iter::once(cap.outer_wire()).chain(cap.inner_wires().iter().copied()) {
            let rim = topo.wire(wire)?;
            let boundary = rim.edges();
            if !rim.is_closed() || !boundary.iter().any(|oe| removed.contains(&oe.edge())) {
                continue;
            }
            if boundary.iter().all(|oe| members.contains(&oe.edge())) {
                rim_edges.extend(
                    boundary
                        .iter()
                        .map(OrientedEdge::edge)
                        .filter(|e| !removed.contains(e)),
                );
            } else {
                let arcs = profile_arcs
                    .get_or_init(|| swept_profile_arcs(topo, &adjacency, &seeds, radius, tol));
                // Start at the surviving line so a run spanning the wire
                // seam is visited once. Never walk past a chain stop.
                let straight = |edge| {
                    members.contains(&edge)
                        && !removed.contains(&edge)
                        && topo
                            .edge(edge)
                            .is_ok_and(|e| matches!(e.curve(), EdgeCurve::Line))
                };
                let n = boundary.len();
                for (i, oe) in boundary.iter().enumerate() {
                    if !straight(oe.edge()) {
                        continue;
                    }
                    let mut j = (i + 1) % n;
                    while removed.contains(&boundary[j].edge())
                        && arcs.contains(&boundary[j].edge())
                    {
                        j = (j + 1) % n;
                    }
                    if j != (i + 1) % n && straight(boundary[j].edge()) {
                        rim_edges.extend([oe.edge(), boundary[j].edge()]);
                    }
                }
            }
        }
    }
    // Every other edge of the chain that survives the removal belongs to
    // this fillet too: on the body as given its chain reaches the edge over
    // the band, so the edge takes this fillet's radius, the radius it takes
    // when the band has no fillet history (built rounded) and the reorder
    // never runs. Left to the rebuilt band's own chain it would take the
    // band's radius instead (a box corner's upright, under a second round
    // wider than the first, rounded at the first round's radius). Carried
    // like a rim's runs, so the turn over the band is smoothed the same way.
    rim_edges.extend(
        members
            .iter()
            .copied()
            .filter(|edge| !removed.contains(edge) && !edges.contains(edge)),
    );
    for &edge in &rim_edges {
        selected_faces.extend_from_slice(adjacency.faces_for_edge(edge));
    }
    let retained = distinct_edges(
        edges
            .iter()
            .copied()
            .chain(rim_edges.iter().copied())
            .collect(),
    );
    let mut selection = BlendMovePlan {
        radius,
        volume_effect: 0.0,
        support_pairs: support_pairs_for_edges(
            topo,
            solid,
            &retained,
            &distinct_faces(&selected_faces),
        )?,
        band_faces: Vec::new(),
    };

    // A wall can meet this cap again on another wire. Keep the pre-heal
    // segments for pairs where the rim covers only part of the intersection.
    // remap_plan changes face IDs in place, preserving pair indices.
    let mut subsets = Vec::new();
    if !rim_edges.is_empty() {
        for (index, pair) in selection.support_pairs.iter().enumerate() {
            let shared = shared_edges(topo, solid, pair.first, pair.second)?;
            if shared.len() > pair.edge_count && shared.iter().any(|edge| rim_edges.contains(edge))
            {
                subsets.push((index, shared));
            }
        }
    }

    // Remove one band group per pass, re-recognized on the current stage, so
    // seeds on a band already taken off simply drop out of the map. Adjacent
    // bands of one radius (two stripes mitred over a reflex corner) end on
    // each other, so they come off together as one wound.
    let mut current = solid;
    let mut plans: Vec<BlendMovePlan> = Vec::new();
    while let Some(seed) = seeds.pop() {
        let band = band_group(topo, current, seed, &seeds, tol)?;
        let sharp = remove_blend_region(topo, current, &band)?;
        validate_exact_result(topo, sharp.solid, "sharp edge under an earlier blend")?;
        remap_plan(&mut selection, &sharp.face_map)?;
        for plan in &mut plans {
            remap_plan(plan, &sharp.face_map)?;
        }
        let supports = super::remap_faces(&band.supports, &sharp.face_map, "blend support")?;
        plans.push(BlendMovePlan {
            radius: band.radius,
            volume_effect: 0.0,
            support_pairs: support_pairs_for_edges(topo, sharp.solid, &sharp.edges, &supports)?,
            band_faces: Vec::new(),
        });
        seeds = seeds
            .iter()
            .filter_map(|face| sharp.face_map.get(&face.index()).copied())
            .collect();
        current = sharp.solid;
    }

    let mut engine = None;
    let mut rebuilt_caps = DetHashSet::default();
    let mut stage = |topo: &mut Topology,
                     current: SolidId,
                     stage_edges: &[EdgeId],
                     stage_radius: f64,
                     later: &mut [BlendMovePlan]|
     -> Result<SolidId, OperationsError> {
        let result = fillet(topo, current, stage_edges, stage_radius)?;
        let origins = result.face_origins.as_ref().ok_or_else(|| {
            reconstruction("fillet stage did not report construction face origins")
        })?;
        let survivors = origins
            .survived
            .iter()
            .map(|(source, target)| (source.index(), *target))
            .collect();
        for plan in later {
            remap_plan(plan, &survivors)?;
        }
        // Only the requested stage can introduce a turn to smooth.
        // Follow its caps through the later cuts, even when the builder
        // copies the entire body and every face changes identity.
        if !rim_edges.is_empty() {
            if engine.is_none() {
                rebuilt_caps.extend(
                    origins
                        .created
                        .iter()
                        .map(|(face, _)| face)
                        .chain(&origins.created_unattributed)
                        .copied()
                        .filter(|&id| {
                            topo.face(id)
                                .is_ok_and(|f| matches!(f.surface(), FaceSurface::Sphere(_)))
                        }),
                );
            } else {
                rebuilt_caps = origins
                    .survived
                    .iter()
                    .filter_map(|(old, new)| rebuilt_caps.contains(old).then_some(*new))
                    .collect();
            }
        }
        engine = Some(match engine {
            Some(previous) if previous != result.engine => BlendEngine::Mixed,
            _ => result.engine,
        });
        Ok(result.solid)
    };

    let mut selected_edges = Vec::new();
    for (index, before) in subsets.into_iter().rev() {
        let pair = selection.support_pairs.remove(index);
        let after = shared_edges(topo, current, pair.first, pair.second)?;
        selected_edges.extend(resolve_rim_subset(topo, &before, &after, &retained, tol)?);
    }
    selected_edges.extend(resolve_support_pair_edges(topo, current, &selection)?);
    let selected_edges = distinct_edges(selected_edges);
    current = stage(topo, current, &selected_edges, radius, &mut plans)?;
    // Largest first, so each rebuilt band only ever rolls across bands at
    // least its own size; one band per call, as the fillets would have been
    // made. Stable: equal radii rebuild in removal order.
    plans.compact_sort_by(|a, b| b.radius.total_cmp(&a.radius));
    for index in 0..plans.len() {
        let (done, later) = plans.split_at_mut(index + 1);
        let plan = &done[index];
        let plan_edges = rebuild_edges(topo, current, plan, tol)?;
        if !plan_edges.is_empty() {
            current = stage(topo, current, &plan_edges, plan.radius, later)?;
        }
    }
    if !rebuilt_caps.is_empty() {
        current = smooth_turns(topo, current, &rebuilt_caps, &removed, radius, tol)?;
    }
    validate_exact_result(topo, current, "fillet across smaller blends")?;

    Ok(Some(BlendResult {
        solid: current,
        succeeded: edges.to_vec(),
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        face_origins: None,
        engine: engine.unwrap_or(BlendEngine::RollingBall),
    }))
}

/// Extrusion builds the translated cap in traversal order, even when
/// some of the input profile's edges are reversed. A reflection reverses
/// the entire cycle, preserving its uniform traversal. Require that cycle
/// at the far end of the generators because a trimmed blend can
/// have the same cylinder and even the same directed contact lines, but
/// its neighbouring cap segments need not continue that cycle.
fn swept_profile_arcs(
    topo: &Topology,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    seeds: &[FaceId],
    radius: f64,
    tol: Tolerance,
) -> DetHashSet<EdgeId> {
    let mut checked = DetHashSet::default();
    let mut translated = DetHashMap::default();
    let mut arcs = DetHashSet::default();
    for &wall in seeds {
        let Some((start, end)) = swept_wall(topo, wall, radius, tol) else {
            continue;
        };
        let Some(&first) = end.first() else { continue };
        for &cap in adjacency.faces_for_edge(first) {
            if cap == wall || !checked.insert(cap) {
                continue;
            }
            let Ok(face) = topo.face(cap) else { continue };
            if face.effective_plane_normal().is_none() {
                continue;
            }
            for id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
                let Ok(wire) = topo.wire(id) else { continue };
                if wire.is_closed()
                    && let Some(first_use) = wire.edges().first()
                    && wire
                        .edges()
                        .iter()
                        .all(|oe| oe.is_forward() == first_use.is_forward())
                {
                    translated.extend(wire.edges().iter().map(|oe| (oe.edge(), id)));
                }
            }
        }
        if let Some(wire) = translated.get(&first)
            && end.iter().all(|edge| translated.get(edge) == Some(wire))
        {
            arcs.extend(start);
            arcs.extend(end);
        }
    }
    arcs
}

/// Both generators must carry the same translation along the cylinder
/// axis. Collect the arcs of the source and translated rims separately.
fn swept_wall(
    topo: &Topology,
    wall: FaceId,
    radius: f64,
    tol: Tolerance,
) -> Option<(Vec<EdgeId>, Vec<EdgeId>)> {
    let face = topo.face(wall).ok()?;
    let FaceSurface::Cylinder(cylinder) = face.surface() else {
        return None;
    };
    let wire = topo.wire(face.outer_wire()).ok()?;
    if !face.inner_wires().is_empty()
        || !wire.is_closed()
        || cylinder.radius() >= radius - tol.linear
    {
        return None;
    }
    let mut rails = Vec::new();
    let mut arcs = Vec::new();
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        match edge.curve() {
            EdgeCurve::Line => {
                let a = topo.vertex(edge.start()).ok()?.point();
                let b = topo.vertex(edge.end()).ok()?.point();
                rails.push((oe.is_forward(), b - a));
            }
            EdgeCurve::Circle(circle) => arcs.push((oe.edge(), circle)),
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        }
    }
    let [(first, delta), (second, other)] = rails.as_slice() else {
        return None;
    };
    let axis = cylinder.axis();
    let height = delta.dot(axis);
    if first == second
        || height <= tol.linear
        || (*delta - axis * height).length() > tol.linear
        || (*other - *delta).length() > tol.linear
    {
        return None;
    }
    let mut start = Vec::new();
    let mut end = Vec::new();
    for (id, circle) in arcs {
        let offset = circle.center() - cylinder.origin();
        if !tol.approx_eq(circle.radius(), cylinder.radius())
            || circle.normal().cross(axis).length() > tol.angular
        {
            return None;
        }
        if offset.length() <= tol.linear {
            start.push(id);
        } else if (offset - *delta).length() <= tol.linear {
            end.push(id);
        } else {
            return None;
        }
    }
    (!start.is_empty()).then_some((start, end))
}

/// Removing a corner can extend a straight rim edge. Match in that
/// direction: each sharp segment must contain exactly one original segment,
/// with every original accounted for once, including the unselected ones.
/// A circle carrier alone cannot distinguish arcs, so decline those here.
fn resolve_rim_subset(
    topo: &Topology,
    before: &[EdgeId],
    after: &[EdgeId],
    retained: &[EdgeId],
    tol: Tolerance,
) -> Result<Vec<EdgeId>, OperationsError> {
    use crate::blend_ops::SeedCarrier;

    let ambiguous =
        || reconstruction("could not uniquely match shared rim segments after corner removal");
    if before.len() != after.len() {
        return Err(ambiguous());
    }
    let mut matched = DetHashSet::default();
    let mut selected = Vec::new();
    for &edge in after {
        let line = SeedCarrier::of(topo, edge);
        let restored = topo.edge(edge)?;
        let mut sources = before.iter().copied().filter(|&old| {
            if let Some(line @ SeedCarrier::Line(..)) = &line {
                return line.carries(topo, old, tol.linear);
            }
            // An untouched wire may use a spline even for a straight
            // segment. Require the entire trimmed curve to be unchanged
            // and never use this shortcut to select a new fillet edge.
            !retained.contains(&old)
                && topo.edge(old).is_ok_and(|original| {
                    matches!((original.curve(), restored.curve()),
                    (EdgeCurve::NurbsCurve(a), EdgeCurve::NurbsCurve(b))
                    if a == b && original.trim().is_some() && original.trim() == restored.trim())
                })
        });
        let source = sources.next().ok_or_else(ambiguous)?;
        if sources.next().is_some() || !matched.insert(source) {
            return Err(ambiguous());
        }
        if retained.contains(&source) {
            selected.push(edge);
        }
    }
    Ok(selected)
}

/// The band through `seed`, grown by every band of `others` with the same
/// radius it shares an edge with, directly or through another.
fn band_group(
    topo: &Topology,
    solid: SolidId,
    seed: FaceId,
    others: &[FaceId],
    tol: Tolerance,
) -> Result<BandDescription, OperationsError> {
    let mut band = describe_band(topo, solid, seed)?;
    let adjacency = solid_adjacency(topo, solid)?;
    let mut merged = false;
    loop {
        let members: DetHashSet<FaceId> = band.faces.iter().copied().collect();
        let mut touching: DetHashSet<FaceId> = DetHashSet::default();
        for &face in &band.faces {
            for edge in face_edges(topo, face)? {
                touching.extend(adjacency.faces_for_edge(edge).iter().copied());
            }
        }
        let mut grown = false;
        for &other in others {
            if members.contains(&other) || !touching.contains(&other) {
                continue;
            }
            let neighbour = describe_band(topo, solid, other)?;
            if tol.approx_eq(neighbour.radius, band.radius) {
                band.faces.extend(neighbour.faces);
                grown = true;
            }
        }
        if !grown {
            break;
        }
        band.faces.compact_sort_unstable_by_key(|face| face.index());
        band.faces.dedup();
        merged = true;
    }
    if merged {
        band.supports = blend_region_supports(topo, solid, &band.faces)?;
    }
    Ok(band)
}

/// The sharp edges a removed band is rebuilt on.
///
/// A support pair that no longer shares an edge was rounded by an earlier
/// stage whose tangent chain ran onto it: filleting largest first rounds it
/// the same way. That is accepted only when a band at least this radius now
/// joins the pair; any other change in the shared edges is a refusal.
fn rebuild_edges(
    topo: &Topology,
    solid: SolidId,
    plan: &BlendMovePlan,
    tol: Tolerance,
) -> Result<Vec<EdgeId>, OperationsError> {
    let adjacency = solid_adjacency(topo, solid)?;
    let neighbours = |face: FaceId| -> Result<Vec<FaceId>, OperationsError> {
        let mut found = Vec::new();
        for edge in face_edges(topo, face)? {
            found.extend(
                adjacency
                    .faces_for_edge(edge)
                    .iter()
                    .copied()
                    .filter(|&other| other != face),
            );
        }
        Ok(distinct_faces(&found))
    };
    let mut edges = Vec::new();
    for pair in &plan.support_pairs {
        let shared = distinct_edges(shared_edges(topo, solid, pair.first, pair.second)?);
        if shared.len() == pair.edge_count {
            edges.extend(shared);
            continue;
        }
        let second = neighbours(pair.second)?;
        let mut bridged = false;
        if shared.is_empty() {
            for face in neighbours(pair.first)? {
                if second.contains(&face)
                    && blend_surface(topo.face(face)?.surface())
                        .is_some_and(|(_, band)| band > plan.radius - tol.linear)
                {
                    bridged = true;
                    break;
                }
            }
        }
        if !bridged {
            return Err(reconstruction(format!(
                "rebuilt blend supports {} and {} share {} sharp edges; expected {}",
                pair.first.index(),
                pair.second.index(),
                shared.len(),
                pair.edge_count
            )));
        }
    }
    Ok(edges)
}

fn distinct_edges(mut edges: Vec<EdgeId>) -> Vec<EdgeId> {
    edges.compact_sort_unstable_by_key(|edge| edge.index());
    edges.dedup();
    edges
}

/// The two sharp runs leave a ball over a flat ledge. Once the third
/// edge is a tangent round again, neither edge of that ledge is a seam
/// of the requested blend. Replace both faces by the quarter sweep of
/// the restored outline, retaining the adjoining stripes' exact arcs.
fn smooth_turns(
    topo: &mut Topology,
    solid: SolidId,
    rebuilt_caps: &DetHashSet<FaceId>,
    removed: &DetHashSet<EdgeId>,
    radius: f64,
    tol: Tolerance,
) -> Result<SolidId, OperationsError> {
    use remus_topology::{shell::Shell, solid::Solid};
    let adjacency = solid_adjacency(topo, solid)?;
    let body = topo.solid(solid)?;
    let mut shells = std::iter::once(body.outer_shell())
        .chain(body.inner_shells().iter().copied())
        .collect::<Vec<_>>();
    let mut changed = false;
    for shell in &mut shells {
        let faces = topo.shell(*shell)?.faces().to_vec();
        let mut replaced = DetHashSet::default();
        let mut patches = Vec::new();
        for &cap in faces.iter().filter(|id| rebuilt_caps.contains(*id)) {
            let FaceSurface::Sphere(ball) = topo.face(cap)?.surface() else {
                continue;
            };
            if (ball.radius() - radius).abs() > tol.linear {
                continue;
            }
            for seam in face_edges(topo, cap)? {
                let &[a, b] = adjacency.faces_for_edge(seam) else {
                    continue;
                };
                let ledge = if a == cap { b } else { a };
                if !replaced.contains(&ledge)
                    && let Some(turn) = turn_patch(topo, cap, ledge, seam, removed, tol)
                {
                    turn?.build(topo, &mut patches)?;
                    replaced.extend([ledge, cap]);
                    break;
                }
            }
        }
        if !patches.is_empty() {
            changed = true;
            let kept = faces.into_iter().filter(|f| !replaced.contains(f));
            *shell = topo.add_shell(Shell::new(kept.chain(patches).collect())?);
        }
    }
    if !changed {
        return Ok(solid);
    }
    Ok(topo.add_solid(Solid::new(shells.remove(0), shells)))
}

struct Turn {
    base: [OrientedEdge; 3],
    sides: [OrientedEdge; 2],
    center: Point3,
    controls: [Point3; 7],
    weight: f64,
    reversed: bool,
}

impl Turn {
    /// With O the ball centre and B the restored line–arc–line outline,
    /// sweep O + cos(t)(B − O) + sin(t)(pole − O), 0 ≤ t ≤ π/2.
    /// The bottom derivative is axial. The two end sections trace the
    /// adjoining cylinders and the limiting tangent plane at the pole
    /// is the cap. Each horizontal section scales the original convex
    /// sector towards O: it contains the pivoting ball's section and
    /// stays inside the original stock. Each span is rational biquadratic.
    fn build(self, topo: &mut Topology, patches: &mut Vec<FaceId>) -> Result<(), OperationsError> {
        use remus_math::nurbs::{NurbsCurve, NurbsSurface};
        use remus_topology::{edge::Edge, face::Face, wire::Wire};
        use std::f64::consts::FRAC_1_SQRT_2;

        let [last, mut before] = self.sides;
        let pole = last.oriented_end(topo.edge(last.edge())?);
        let tip = topo.vertex(pole)?.point();
        let lift = tip - self.center;
        let knots = vec![0., 0., 0., 1., 1., 1.];
        let row = |p| vec![p, p + lift, tip];
        let weights = |w| vec![w, w * FRAC_1_SQRT_2, w];
        for (i, base) in self.base.into_iter().enumerate() {
            let after = if i == 2 {
                last
            } else {
                let end = base.oriented_end(topo.edge(base.edge())?);
                let curve =
                    NurbsCurve::new(2, knots.clone(), row(self.controls[2 * i + 2]), weights(1.))?;
                let mut edge = Edge::new(end, pole, EdgeCurve::NurbsCurve(curve));
                edge.set_trim(Some((0., 1.)));
                OrientedEdge::new(topo.add_edge(edge), true)
            };
            let net = self.controls[2 * i..=2 * i + 2]
                .iter()
                .copied()
                .map(row)
                .collect();
            let w = if i == 1 { self.weight } else { 1. };
            let surface = NurbsSurface::new(
                2,
                2,
                knots.clone(),
                knots.clone(),
                net,
                vec![weights(1.), weights(w), weights(1.)],
            )?;
            let wire = topo.add_wire(Wire::new(vec![base, after, before], true)?);
            let mut patch = Face::new(wire, vec![], FaceSurface::Nurbs(surface));
            patch.set_reversed(self.reversed);
            patches.push(topo.add_face(patch));
            before = OrientedEdge::new(after.edge(), !after.is_forward());
        }
        Ok(())
    }
}

fn radial(circle: &Circle3D, angle: f64) -> Vec3 {
    let (sin, cos) = angle.sin_cos();
    circle.u_axis() * cos + circle.v_axis() * sin
}

/// Read each deleted trim in a chart centred on the rebuilt minor arc.
/// Its midpoint fixes the branch, even across a periodic seam or with
/// opposite circle axes. The pieces must tile the entire turn once.
fn deleted_turn(
    topo: &Topology,
    removed: &DetHashSet<EdgeId>,
    circle: &Circle3D,
    span: (f64, f64),
    lift: Vec3,
    tol: Tolerance,
) -> bool {
    let half = (span.1 - span.0).abs() * 0.5;
    let middle = f64::midpoint(span.0, span.1);
    let x = radial(circle, middle);
    let y = circle.tangent(middle);
    let rho = circle.radius();
    let mut pieces = Vec::new();
    for &id in removed {
        let Ok(edge) = topo.edge(id) else { continue };
        let EdgeCurve::Circle(old) = edge.curve() else {
            continue;
        };
        if old.normal().cross(circle.normal()).length() > tol.angular
            || (old.radius() - rho).abs() >= tol.linear
            || (old.center() - circle.center() - lift).length() >= tol.linear
        {
            continue;
        }
        let Ok((a, b)) = edge.strict_domain() else {
            continue;
        };
        let dir = radial(old, f64::midpoint(a, b));
        let mid = dir.dot(y).atan2(dir.dot(x));
        let width = (a - b).abs() * 0.5;
        if mid.abs() < half {
            pieces.push((mid - width, mid + width));
        }
    }
    pieces.compact_sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let mut end = -half;
    for (lo, hi) in pieces {
        if (lo - end).abs() * rho > tol.linear {
            return false;
        }
        end = hi;
    }
    end > -half && (end - half).abs() * rho <= tol.linear
}

/// Match the original rim's turn, the rebuilt quarter meridians and the
/// restored tangent outline. A nearby ball or a sharp two-edge corner
/// elsewhere on the same solid must retain its own termination.
fn turn_patch(
    topo: &Topology,
    cap: FaceId,
    ledge: FaceId,
    seam: EdgeId,
    removed: &DetHashSet<EdgeId>,
    tol: Tolerance,
) -> Option<Result<Turn, OperationsError>> {
    let face = topo.face(cap).ok()?;
    let FaceSurface::Sphere(ball) = face.surface() else {
        return None;
    };
    let plane = topo.face(ledge).ok()?;
    let normal = plane.effective_plane_normal()?;
    if !face.inner_wires().is_empty() || !plane.inner_wires().is_empty() {
        return None;
    }
    let run = |f: &remus_topology::face::Face| {
        let mut edges = topo.wire(f.outer_wire()).ok()?.edges().to_vec();
        let i = edges.iter().position(|e| e.edge() == seam)?;
        edges.rotate_left(i);
        edges.remove(0);
        Some(edges)
    };
    let base = run(plane)?;
    let mut sides = run(face)?;
    let [left, arc, right] = *base.as_slice() else {
        return None;
    };
    let [first, second] = *sides.as_slice() else {
        return None;
    };
    let edge = |oe: OrientedEdge| topo.edge(oe.edge()).ok();
    let point = |oe: OrientedEdge| Some(topo.vertex(oe.oriented_start(edge(oe)?)).ok()?.point());
    if !matches!(edge(left)?.curve(), EdgeCurve::Line)
        || !matches!(edge(right)?.curve(), EdgeCurve::Line)
    {
        return None;
    }
    let EdgeCurve::Circle(circle) = edge(arc)?.curve() else {
        return None;
    };
    let c = ball.center();
    let r = ball.radius();
    let rho = circle.radius();
    if rho >= r - tol.linear || rho <= tol.linear {
        return None;
    }
    for id in [first.edge(), second.edge(), seam, arc.edge()] {
        let edge = topo.edge(id).ok()?;
        let EdgeCurve::Circle(section) = edge.curve() else {
            return None;
        };
        let (lo, hi) = edge.strict_domain().ok()?;
        if (lo - hi).abs() >= std::f64::consts::PI {
            return None;
        }
        if id != arc.edge()
            && ((section.center() - c).length() > tol.linear
                || (section.radius() - r).abs() > tol.linear)
        {
            return None;
        }
    }
    if first.oriented_start(edge(first)?) != right.oriented_end(edge(right)?) {
        sides = vec![
            OrientedEdge::new(second.edge(), !second.is_forward()),
            OrientedEdge::new(first.edge(), !first.is_forward()),
        ];
    }
    let a = point(left)?;
    let b = point(arc)?;
    let d = point(right)?;
    let e = point(sides[0])?;
    let pole = point(sides[1])?;
    let lift = pole - c;
    let axis = lift.normalize().ok()?;
    let span = edge(arc)?.strict_domain().ok()?;
    if !deleted_turn(topo, removed, circle, span, lift, tol) {
        return None;
    }
    let u = (a - c) * r.recip();
    let v = (e - c) * r.recip();
    if (b - circle.center() - u * rho).length() > tol.linear
        || (d - circle.center() - v * rho).length() > tol.linear
        || axis.cross(normal).length() > tol.angular
        || (lift.length() - r).abs() > tol.linear
        || axis.dot(u).abs() > tol.angular
        || axis.dot(v).abs() > tol.angular
        || circle.normal().cross(axis).length() > tol.angular
        || (a - b).length() <= tol.linear
        || (d - e).length() <= tol.linear
        || (a - b).normalize().ok()?.dot(u).abs() > tol.angular
        || (d - e).normalize().ok()?.dot(v).abs() > tol.angular
    {
        return None;
    }
    // Near π the endpoint dot product rounds to -1. The authoritative
    // trim still resolves both the half-angle and its radial direction.
    // Once the turn is identified, refuse an unresolved control point
    // rather than returning the creased ledge as a successful fillet.
    let weight = ((span.1 - span.0).abs() * 0.5).cos();
    if !weight.is_finite() || weight < tol.angular {
        return Some(Err(reconstruction("unresolved tangent turn half-angle")));
    }
    let bisector = radial(circle, f64::midpoint(span.0, span.1)) * weight.recip();
    if (circle.center() - c - bisector * (r - rho)).length() > tol.linear {
        return Some(Err(reconstruction("inconsistent tangent turn centre")));
    }
    let mid = circle.center() + bisector * rho;
    let controls = [a, a + (b - a) * 0.5, b, mid, d, d + (e - d) * 0.5, e];
    let reversed = (u.cross(v).dot(axis) < 0.) != face.is_reversed();
    Some(Ok(Turn {
        base: [left, arc, right],
        sides: [sides[0], sides[1]],
        controls,
        center: c,
        weight,
        reversed,
    }))
}

#[cfg(test)]
mod turn_tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use remus_math::surfaces::SphericalSurface;
    use remus_topology::{edge::Edge, face::Face, vertex::Vertex, wire::Wire};
    use std::f64::consts::{FRAC_PI_2, PI};

    /// The two adjacent faces at the end of a rebuild, symmetric about x.
    /// The removed rim lies one unit above the ledge.
    fn candidate(angle: f64, shift: f64) -> Result<Option<Turn>, OperationsError> {
        let mut topo = Topology::new();
        let tol = Tolerance::new();
        let up = Vec3::new(0., 0., 1.);
        let x = Vec3::new(1., 0., 0.);
        let half = angle * 0.5;
        let rho = 0.75;
        let center = Point3::new(0., 0., 0.);
        let offset = center + x * ((1. - rho) / half.cos());
        let circle = |p, r| Circle3D::new_with_ref(p, up, r, x).unwrap();
        let seam = circle(center, 1.);
        let arc = circle(offset, rho);
        let old = circle(offset + up, rho);
        let [a, b, d, e, p, q, s] = [
            seam.evaluate(-half),
            arc.evaluate(-half),
            arc.evaluate(half),
            seam.evaluate(half),
            center + up,
            old.evaluate(shift - half),
            old.evaluate(shift + half),
        ]
        .map(|pt| topo.add_vertex(Vertex::new(pt, tol.linear)));
        let mut add = |i, j, curve, trim| {
            let mut edge = Edge::new(i, j, curve);
            edge.set_trim(trim);
            OrientedEdge::new(topo.add_edge(edge), true)
        };
        let span = Some((-half, half));
        let removed = add(
            q,
            s,
            EdgeCurve::Circle(old),
            Some((shift - half, shift + half)),
        );
        let left = add(a, b, EdgeCurve::Line, None);
        let base = add(b, d, EdgeCurve::Circle(arc), span);
        let right = add(d, e, EdgeCurve::Line, None);
        let meridian = |t| {
            let dir = seam.evaluate(t) - center;
            EdgeCurve::Circle(Circle3D::new_with_ref(center, dir.cross(up), 1., dir).unwrap())
        };
        let last = add(e, p, meridian(half), Some((0., FRAC_PI_2)));
        let first = add(a, p, meridian(-half), Some((0., FRAC_PI_2)));
        let joint = add(a, e, EdgeCurve::Circle(seam), span);
        let back = |oe: OrientedEdge| OrientedEdge::new(oe.edge(), false);
        let wire = topo.add_wire(Wire::new(vec![joint, last, back(first)], true).unwrap());
        let cap = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Sphere(SphericalSurface::new(center, 1.).unwrap()),
        ));
        let wire = topo.add_wire(Wire::new(vec![back(joint), left, base, right], true).unwrap());
        let ledge = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane { normal: up, d: 0. },
        ));
        let deleted = std::iter::once(removed.edge()).collect();
        turn_patch(&topo, cap, ledge, joint.edge(), &deleted, tol).transpose()
    }

    #[test]
    fn disjoint_trim_on_the_same_circle_keeps_its_ledge() {
        assert!(candidate(FRAC_PI_2, 0.).unwrap().is_some());
        assert!(candidate(FRAC_PI_2, PI).unwrap().is_none());
    }

    #[test]
    fn nearly_half_turn_keeps_its_positive_weight() {
        let angle = PI - 1e-8;
        let turn = candidate(angle, 0.).unwrap().unwrap();
        assert!((turn.weight - (angle / 2.).cos()).abs() < 1e-16);
        let middle = turn.controls[3];
        assert!((middle.x() * turn.weight - 1.).abs() < 1e-14);
        assert!(candidate(PI - 1e-13, 0.).is_err());
    }
}
