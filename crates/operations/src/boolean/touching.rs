//! Opt-in touching results: material meeting itself along an edge, read
//! apart.
//!
//! With [`OperationContext::allow_touching_results`] a boolean may return
//! material that touches itself or another lump with zero thickness. The GFA
//! builds material meeting along a line (two boxes sharing an edge, the
//! corner pieces of a box less an inscribed cylinder, a ball cut from a
//! cylinder of its radius, tangent to the wall along a circle) with the
//! common edge used four times, which no validator or mesher accepts.
//! [`split_touching_edges`] pairs the faces round such an edge by the
//! material sectors between them and gives each sector its own copy of the
//! edge, on the same curve and between the same vertices, so every edge of
//! the result is used twice and the material touches itself along
//! coincident edges and at shared vertices, the representation lumps
//! meeting at a point already have. [`require_valid`] then holds every
//! result a touching relaxation let through to full validation.
//!
//! [`OperationContext::allow_touching_results`]: remus_math::context::OperationContext::allow_touching_results

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::DetHashMap;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::coedge::PeriodicWinding;
use remus_topology::edge::EdgeId;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::pcurve::PCurve;
use remus_topology::solid::SolidId;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

/// One use of an edge: the face, which of its wires (0 the outer one), the
/// position in that wire, and the direction.
#[derive(Clone, Copy)]
struct Use {
    face: usize,
    wire: usize,
    position: usize,
    forward: bool,
}

/// Give each material sector round every edge of `solid` used more than
/// twice its own copy of the edge, and return how many copies were made.
///
/// The uses of such an edge are paired by [`material_pairs`]; the first pair
/// keeps the edge and each other pair gets a copy (same curve, trim,
/// tolerance and vertices), its pcurves and periodic windings carried over.
/// When any such edge cannot be paired (an odd number of uses, faces leaving
/// it at one angle, sectors that do not alternate, a pair using it the same
/// way, an edge off one of its faces) `solid` is left unchanged, and so is a
/// solid with no such edge: nothing is written unless every non-manifold
/// edge can be split.
///
/// # Errors
///
/// Returns a topology error from a stale handle.
pub(super) fn split_touching_edges(
    topo: &mut Topology,
    solid: SolidId,
    linear: f64,
) -> Result<usize, crate::OperationsError> {
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    let mut wires: Vec<Vec<WireId>> = Vec::with_capacity(faces.len());
    let mut uses: DetHashMap<EdgeId, Vec<Use>> = DetHashMap::default();
    for (face_index, &face_id) in faces.iter().enumerate() {
        let face = topo.face(face_id)?;
        let face_wires: Vec<WireId> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();
        for (wire_index, &wire_id) in face_wires.iter().enumerate() {
            for (position, oriented) in topo.wire(wire_id)?.edges().iter().enumerate() {
                uses.entry(oriented.edge()).or_default().push(Use {
                    face: face_index,
                    wire: wire_index,
                    position,
                    forward: oriented.is_forward(),
                });
            }
        }
        wires.push(face_wires);
    }
    if uses.values().all(|edge_uses| edge_uses.len() <= 2) {
        return Ok(0);
    }

    // Plan every split before writing anything. Edges in id order, so the
    // copies are allocated deterministically.
    let mut shared: Vec<(EdgeId, &Vec<Use>)> = uses
        .iter()
        .filter(|(_, edge_uses)| edge_uses.len() > 2)
        .map(|(&edge, edge_uses)| (edge, edge_uses))
        .collect();
    shared.compact_sort_unstable_by_key(|(edge, _)| edge.index());
    let mut plan: Vec<(EdgeId, Vec<Use>)> = Vec::new();
    for (edge, edge_uses) in shared {
        let Some(pairs) = material_pairs(topo, &faces, edge, edge_uses, linear)? else {
            return Ok(0);
        };
        for pair in pairs.into_iter().skip(1) {
            plan.push((edge, pair.to_vec()));
        }
    }

    // Copy the edges, and note which uses of which faces move to them.
    let mut moved: DetHashMap<usize, Vec<(usize, usize, EdgeId)>> = DetHashMap::default();
    for (edge, members) in &plan {
        let copy = topo.edge(*edge)?.clone();
        let copy = topo.add_edge(copy);
        for member in members {
            moved
                .entry(member.face)
                .or_default()
                .push((member.wire, member.position, copy));
        }
    }
    let mut rewired: Vec<usize> = moved.keys().copied().collect();
    rewired.compact_sort_unstable();
    for face_index in rewired {
        let face_id = faces[face_index];
        let changes = &moved[&face_index];
        rewire_face(topo, face_id, &wires[face_index], changes)?;
    }
    Ok(plan.len())
}

/// The uses of a non-manifold `edge` paired by the material sectors round
/// it, or `None` when they cannot be paired.
///
/// The edge must lie on every face using it, at its quarter points, to the
/// linear tolerance (or its own) plus the rounding of its coordinates: the
/// GFA can weld two boundaries that only share their ends into one edge.
/// At the middle of the edge every use is then read as the direction its
/// face leaves the edge in: a point a short step into the face (left of the
/// use's direction about the carrier's normal, as every face's wires run,
/// a reversed face's included), put back on the face's carrier, so faces
/// tangent along the edge (a ball touching a wall from inside) still leave
/// it at different angles through their curvature. Sorted by that angle
/// round the edge, the faces must alternate between ones with material
/// (behind the outward normal) on the side of increasing angle and ones with
/// it on the side of decreasing angle; each material sector is then bounded
/// by two faces, which must use the edge in opposite directions about their
/// outward normals. Two faces leaving at angles a rounding apart, or
/// anything else that does not pair this way, return `None`.
fn material_pairs(
    topo: &Topology,
    faces: &[FaceId],
    edge: EdgeId,
    edge_uses: &[Use],
    linear: f64,
) -> Result<Option<Vec<[Use; 2]>>, crate::OperationsError> {
    /// Fraction of the edge's chord the faces are read beside it at.
    const STEP: f64 = 1e-3;
    /// Least angle, in radians, between two faces leaving the edge.
    const SEPARATION: f64 = 1e-9;
    if !edge_uses.len().is_multiple_of(2) {
        return Ok(None);
    }
    let data = topo.edge(edge)?;
    let start = topo.vertex(data.start())?.point();
    let end = topo.vertex(data.end())?.point();
    // An edge without an authoritative range is not split.
    let Ok((t0, t1)) = crate::authoritative_edge_domain(data, "touching edge split") else {
        return Ok(None);
    };
    let curve = data.curve();
    let at =
        |fraction: f64| curve.evaluate_with_endpoints((t1 - t0).mul_add(fraction, t0), start, end);
    let point = at(0.5);
    let span = (at(0.25) - at(0.0)).length()
        + (point - at(0.25)).length()
        + (at(0.75) - point).length()
        + (at(1.0) - at(0.75)).length();
    let step = STEP * span;
    let Ok(tangent) = curve
        .tangent_with_endpoints((t1 - t0).mul_add(0.5, t0), start, end)
        .normalize()
    else {
        return Ok(None);
    };
    if !step.is_finite() || step <= 0.0 {
        return Ok(None);
    }
    // The edge must lie on every face using it: the GFA can weld two
    // boundaries that only end at the same vertices (a sliver ring's seams,
    // one on each of its two faces) into one edge, which no pairing makes a
    // sound boundary. Read at its quarter points, to the linear tolerance or
    // the edge's own, plus the rounding of the coordinates.
    let magnitude = [start, point, end]
        .iter()
        .flat_map(|p| [p.x().abs(), p.y().abs(), p.z().abs()])
        .fold(span, f64::max);
    let reach = linear.max(data.tolerance().unwrap_or(0.0)) + 64.0 * f64::EPSILON * magnitude;
    for &edge_use in edge_uses {
        let surface = topo.face(faces[edge_use.face])?.surface();
        for fraction in [0.25, 0.5, 0.75] {
            let sample = at(fraction);
            let off = match surface {
                FaceSurface::Plane { normal, d } => {
                    let length = normal.length();
                    if length.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
                        return Ok(None);
                    }
                    ((sample - Point3::new(0.0, 0.0, 0.0)).dot(*normal) - d).abs() / length
                }
                other => {
                    let Some(on) = other
                        .project_point(sample)
                        .and_then(|(u, v)| other.evaluate(u, v))
                    else {
                        return Ok(None);
                    };
                    (on - sample).length()
                }
            };
            // A NaN distance is no proof either.
            if !matches!(
                off.partial_cmp(&reach),
                Some(std::cmp::Ordering::Less | std::cmp::Ordering::Equal)
            ) {
                return Ok(None);
            }
        }
    }
    let seed = if tangent.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let Ok(e1) = tangent.cross(seed).normalize() else {
        return Ok(None);
    };
    let e2 = tangent.cross(e1);
    // (angle, material on the side of increasing angle, use, the use's
    // direction about its face's outward normal)
    let mut around: Vec<(f64, bool, Use, bool)> = Vec::with_capacity(edge_uses.len());
    for &edge_use in edge_uses {
        let face = topo.face(faces[edge_use.face])?;
        let surface = face.surface();
        let carrier_normal = match surface {
            FaceSurface::Plane { normal, .. } => *normal,
            other => {
                let Some((u, v)) = other.project_point(point) else {
                    return Ok(None);
                };
                other.normal(u, v)
            }
        };
        let Ok(carrier_normal) = carrier_normal.normalize() else {
            return Ok(None);
        };
        // A face's wires run counter-clockwise about its carrier's normal,
        // a reversed face's included; its material lies behind its outward
        // normal, the carrier's turned over when the face is reversed.
        let along = if edge_use.forward { tangent } else { -tangent };
        let inward = carrier_normal.cross(along);
        let normal = if face.is_reversed() {
            -carrier_normal
        } else {
            carrier_normal
        };
        let guess = point + inward * step;
        let beside = match surface {
            FaceSurface::Plane { .. } => guess,
            other => {
                let Some((u, v)) = other.project_point(guess) else {
                    return Ok(None);
                };
                let Some(on) = other.evaluate(u, v) else {
                    return Ok(None);
                };
                on
            }
        };
        let offset = beside - point;
        let radial = offset - tangent * offset.dot(tangent);
        let Ok(radial) = radial.normalize() else {
            return Ok(None);
        };
        let angle = radial.dot(e2).atan2(radial.dot(e1));
        let increasing = tangent.cross(radial);
        let material_ahead = (-normal).dot(increasing) > 0.0;
        if !angle.is_finite() {
            return Ok(None);
        }
        around.push((
            angle,
            material_ahead,
            edge_use,
            edge_use.forward != face.is_reversed(),
        ));
    }
    around.compact_sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let count = around.len();
    for index in 0..count {
        let next = (index + 1) % count;
        let mut gap = around[next].0 - around[index].0;
        if next == 0 {
            gap += std::f64::consts::TAU;
        }
        if gap < SEPARATION || around[index].1 == around[next].1 {
            return Ok(None);
        }
    }
    let first = usize::from(!around[0].1);
    let mut pairs = Vec::with_capacity(count / 2);
    for pair in 0..count / 2 {
        let a = &around[(first + 2 * pair) % count];
        let b = &around[(first + 2 * pair + 1) % count];
        if a.3 == b.3 {
            return Ok(None);
        }
        pairs.push([a.2, b.2]);
    }
    Ok(Some(pairs))
}

/// Replace the uses `changes` (wire index, position, new edge) of `face`'s
/// wires `wires`, carrying each moved use's pcurve and periodic winding.
fn rewire_face(
    topo: &mut Topology,
    face: FaceId,
    wires: &[WireId],
    changes: &[(usize, usize, EdgeId)],
) -> Result<(), crate::OperationsError> {
    // The per-use data of every moved use, read before the boundary changes.
    let mut carried: Vec<(usize, usize, Option<PCurve>, PeriodicWinding)> = Vec::new();
    if let Some(loops) = topo.loops_of_face(face) {
        let loops = loops.to_vec();
        for &(wire, position, _) in changes {
            let Some(&loop_id) = loops.get(wire) else {
                continue;
            };
            let Some(&coedge_id) = topo.face_loop(loop_id)?.coedges().get(position) else {
                continue;
            };
            let coedge = topo.coedge(coedge_id)?;
            carried.push((
                wire,
                position,
                coedge.pcurve().cloned(),
                coedge.periodic_winding(),
            ));
        }
    }

    let mut new_wires = Vec::with_capacity(wires.len());
    for (wire_index, &wire_id) in wires.iter().enumerate() {
        if !changes.iter().any(|&(wire, _, _)| wire == wire_index) {
            new_wires.push(wire_id);
            continue;
        }
        let wire = topo.wire(wire_id)?;
        let closed = wire.is_closed();
        let mut edges: Vec<OrientedEdge> = wire.edges().to_vec();
        for &(wire, position, copy) in changes {
            if wire == wire_index
                && let Some(slot) = edges.get_mut(position)
            {
                *slot = OrientedEdge::new(copy, slot.is_forward());
            }
        }
        new_wires.push(topo.add_wire(Wire::new(edges, closed)?));
    }
    let outer = new_wires[0];
    topo.set_face_boundary_wires(face, outer, new_wires[1..].to_vec())?;

    if let Some(loops) = topo.loops_of_face(face) {
        let loops = loops.to_vec();
        for (wire, position, pcurve, winding) in carried {
            let Some(&loop_id) = loops.get(wire) else {
                continue;
            };
            let Some(&coedge_id) = topo.face_loop(loop_id)?.coedges().get(position) else {
                continue;
            };
            if let Some(pcurve) = pcurve {
                topo.set_coedge_pcurve(coedge_id, pcurve)?;
            }
            if winding != PeriodicWinding::ZERO {
                topo.set_coedge_periodic_winding(coedge_id, winding)?;
            }
        }
    }
    Ok(())
}

/// Refuse a result that only a touching-results relaxation let through
/// unless it passes full validation with no error.
///
/// The relaxations (a cavity placed by its clear points, an edge split
/// between lumps, a tangent contact let through) each read one property of
/// the result; this holds the whole result to every check a caller would
/// run on it, so a sliver lump or a face collapsed to two vertices is
/// refused rather than returned as exact.
///
/// # Errors
///
/// Returns [`crate::OperationsError::ExactOnlyUnattainable`] naming the first
/// validation error, or a topology error from a stale handle.
pub(super) fn require_valid(topo: &Topology, solid: SolidId) -> Result<(), crate::OperationsError> {
    let report = crate::validate::validate_solid(topo, solid)?;
    let Some(issue) = report
        .issues
        .iter()
        .find(|issue| issue.severity == crate::validate::Severity::Error)
    else {
        return Ok(());
    };
    log::warn!("touching result refused: {}", issue.description);
    Err(crate::OperationsError::ExactOnlyUnattainable {
        cause: Some(format!(
            "the touching result failed validation: {}",
            issue.description
        )),
    })
}
