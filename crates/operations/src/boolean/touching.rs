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
/// When any such edge cannot be paired (an odd number of uses, tangent faces
/// whose turns away from the edge are not told apart, sectors that do not
/// alternate, a pair using it the same way, an edge off one of its faces)
/// `solid` is left unchanged, and so is a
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

/// How one face leaves a shared edge, read at the middle of the edge.
struct Leaving {
    /// The angle round the edge of the face's exact leaving direction.
    angle: f64,
    /// How fast the face turns towards increasing angle as it leaves the
    /// edge: its normal curvature across the edge, signed towards
    /// increasing angle (`None` where it has no closed form).
    turn: Option<f64>,
    /// Whether its material lies on the side of increasing angle.
    material_ahead: bool,
    edge_use: Use,
    /// The use's direction about the face's outward normal.
    sense: bool,
}

/// The uses of a non-manifold `edge` paired by the material sectors round
/// it, or `None` when they cannot be paired soundly.
///
/// The edge must lie on every face using it, at its quarter points, to the
/// linear tolerance (or its own) plus the rounding of its coordinates: the
/// GFA can weld two boundaries that only share their ends into one edge.
///
/// At the middle of the edge every use is read as the exact direction its
/// face leaves the edge in: perpendicular to the edge's tangent, in the
/// face's tangent plane (the carrier's normal crossed with the use's
/// direction, as every face's wires run counter-clockwise about its
/// carrier's normal, a reversed face's included). A chord into the face is
/// read only to confirm that sense, at a step short enough against the
/// carrier's curvature that it cannot turn past a right angle. Faces are
/// ordered round the edge by those directions. Faces leaving within
/// [`TANGENT`] of one another are tangent there, and are ordered by how
/// fast each turns away: its normal curvature across the edge, in closed
/// form on planes, cylinders, cones, spheres and tori, signed towards
/// increasing angle. Tangent faces whose turns are not told apart by that
/// reading (equal curvature, two planes) or have no closed form (a NURBS
/// carrier) are not ordered, and the edge is not split. A finite chord is
/// never used to order faces: its angle depends on the step, and a step
/// set by the edge's length can put a tightly curved face past another.
///
/// Sorted round the edge, the faces must alternate between ones with
/// material (behind the outward normal) on the side of increasing angle and
/// ones with it on the side of decreasing angle; each material sector is
/// then bounded by two faces, which must use the edge in opposite
/// directions about their outward normals. Anything else returns `None`.
fn material_pairs(
    topo: &Topology,
    faces: &[FaceId],
    edge: EdgeId,
    edge_uses: &[Use],
    linear: f64,
) -> Result<Option<Vec<[Use; 2]>>, crate::OperationsError> {
    /// Fraction of the edge's chord a NURBS face's sense is checked at.
    const STEP: f64 = 1e-3;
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
    let mut around: Vec<Leaving> = Vec::with_capacity(edge_uses.len());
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
        // a reversed face's included, so the face lies to the left of the
        // use: its exact leaving direction is the carrier's normal crossed
        // with the use's direction. Its material lies behind its outward
        // normal, the carrier's turned over when the face is reversed.
        let along = if edge_use.forward { tangent } else { -tangent };
        let raw = carrier_normal.cross(along);
        let leaving = raw - tangent * raw.dot(tangent);
        // The edge runs in the face's tangent plane, so `raw` is a unit
        // vector up to rounding; a short one means it does not.
        if !exceeds(leaving.length(), 0.5) {
            return Ok(None);
        }
        let Ok(leaving) = leaving.normalize() else {
            return Ok(None);
        };
        let increasing = tangent.cross(leaving);
        let outward = if face.is_reversed() {
            -carrier_normal
        } else {
            carrier_normal
        };
        let side = outward.dot(increasing);
        if !exceeds(side.abs(), 0.5) {
            return Ok(None);
        }
        let shape = Shape::of(surface, point, carrier_normal, leaving);
        if !chord_confirms(surface, point, tangent, leaving, step, shape) {
            return Ok(None);
        }
        let angle = leaving.dot(e2).atan2(leaving.dot(e1));
        if !angle.is_finite() {
            return Ok(None);
        }
        around.push(Leaving {
            angle,
            turn: shape.map(|shape| shape.curvature * carrier_normal.dot(increasing)),
            material_ahead: side < 0.0,
            edge_use,
            sense: edge_use.forward != face.is_reversed(),
        });
    }
    let Some(around) = ordered_round_edge(around, span) else {
        return Ok(None);
    };
    let count = around.len();
    for index in 0..count {
        if around[index].material_ahead == around[(index + 1) % count].material_ahead {
            return Ok(None);
        }
    }
    let first = usize::from(!around[0].material_ahead);
    let mut pairs = Vec::with_capacity(count / 2);
    for pair in 0..count / 2 {
        let a = &around[(first + 2 * pair) % count];
        let b = &around[(first + 2 * pair + 1) % count];
        if a.sense == b.sense {
            return Ok(None);
        }
        pairs.push([a.edge_use, b.edge_use]);
    }
    Ok(Some(pairs))
}

/// Whether `value` is greater than `bound`; `false` for NaN.
fn exceeds(value: f64, bound: f64) -> bool {
    value.partial_cmp(&bound) == Some(std::cmp::Ordering::Greater)
}

/// Largest angle, in radians, between two faces' leaving directions at
/// which they still count as tangent along the edge: a little above the
/// rounding of directions read from unit normals and tangents, well below
/// any angle a modelled part leaves between two faces.
const TANGENT: f64 = 1e-7;

/// Least relative difference between two tangent faces' turns that orders
/// them, well above the rounding of the closed forms.
const TURN_RELATIVE: f64 = 1e-6;

/// `around` in cyclic order round the edge, or `None` when tangent faces
/// cannot be ordered.
///
/// The faces are sorted by angle and the cycle is cut at its widest gap,
/// which no group of tangent faces straddles. Faces whose angles chain
/// within [`TANGENT`] form a group, ordered by their turns: each must be
/// read, and each must exceed the one before by more than its rounding
/// ([`TURN_RELATIVE`]) and by enough to outgrow a first-order difference of
/// [`TANGENT`] within the edge's length `span`.
fn ordered_round_edge(mut around: Vec<Leaving>, span: f64) -> Option<Vec<Leaving>> {
    let count = around.len();
    if count < 2 {
        return None;
    }
    around.compact_sort_unstable_by(|a, b| a.angle.total_cmp(&b.angle));
    let gap = |index: usize| {
        let next = (index + 1) % count;
        let mut gap = around[next].angle - around[index].angle;
        if next == 0 {
            gap += std::f64::consts::TAU;
        }
        gap
    };
    let widest = (0..count).max_by(|&a, &b| gap(a).total_cmp(&gap(b)))?;
    around.rotate_left((widest + 1) % count);
    let mut ordered: Vec<Leaving> = Vec::with_capacity(count);
    let mut group: Vec<Leaving> = Vec::new();
    let mut last_angle = f64::NAN;
    let flush = |group: &mut Vec<Leaving>, ordered: &mut Vec<Leaving>| -> Option<()> {
        if group.len() > 1 {
            if group.iter().any(|leaving| leaving.turn.is_none()) {
                return None;
            }
            group.compact_sort_unstable_by(|a, b| {
                a.turn.unwrap_or(0.0).total_cmp(&b.turn.unwrap_or(0.0))
            });
            for pair in group.windows(2) {
                let (a, b) = (pair[0].turn?, pair[1].turn?);
                let difference = b - a;
                if !exceeds(difference, TURN_RELATIVE * a.abs().max(b.abs()))
                    || !exceeds(difference * span, 2.0 * TANGENT)
                {
                    return None;
                }
            }
        }
        ordered.append(group);
        Some(())
    };
    for leaving in around {
        // Angles after the cut increase by less than a full turn; a face
        // past the cut is read a turn on.
        let mut angle = leaving.angle;
        if !last_angle.is_nan() && angle < last_angle {
            angle += std::f64::consts::TAU;
        }
        if !last_angle.is_nan() && angle - last_angle > TANGENT {
            flush(&mut group, &mut ordered)?;
        }
        last_angle = angle;
        group.push(leaving);
    }
    flush(&mut group, &mut ordered)?;
    Some(ordered)
}

/// A face's second-order shape at a point of a shared edge, in closed form.
#[derive(Clone, Copy)]
struct Shape {
    /// Normal curvature in the leaving direction, positive where the face
    /// bends towards the carrier's normal.
    curvature: f64,
    /// A bound on the carrier's principal curvatures there.
    bound: f64,
}

impl Shape {
    /// The shape of `surface` at `point` (on it to the tolerance), with
    /// unit carrier normal `normal`, read in the unit tangent direction
    /// `leaving`; `None` for a NURBS carrier or a point on a revolved
    /// carrier's axis.
    ///
    /// On a surface of revolution the parallels and meridians are the
    /// principal directions. A parallel's normal curvature is that of its
    /// circle about the axis projected on the normal (Meusnier); a
    /// meridian's is zero on a cylinder or cone, the tube circle's on a
    /// torus; a sphere's is the same in every direction.
    fn of(surface: &FaceSurface, point: Point3, normal: Vec3, leaving: Vec3) -> Option<Self> {
        // The unit direction from the axis through `origin` along unit
        // `axis` to `point`, and the distance.
        let radial = |origin: Point3, axis: Vec3| -> Option<(Vec3, f64)> {
            let offset = point - origin;
            let radial = offset - axis * offset.dot(axis);
            let distance = radial.length();
            let unit = radial.normalize().ok()?;
            (distance > 0.0 && distance.is_finite()).then_some((unit, distance))
        };
        // A parallel's normal curvature and its share of `leaving`.
        let parallel = |axis: Vec3, unit: Vec3, distance: f64| {
            let along = leaving.dot(axis.cross(unit));
            (-normal.dot(unit) / distance, along * along)
        };
        let shape = match surface {
            FaceSurface::Plane { .. } => Self {
                curvature: 0.0,
                bound: 0.0,
            },
            FaceSurface::Cylinder(cylinder) => {
                let axis = cylinder.axis();
                let (unit, distance) = radial(cylinder.origin(), axis)?;
                let (curvature, share) = parallel(axis, unit, distance);
                Self {
                    curvature: curvature * share,
                    bound: 1.0 / distance,
                }
            }
            FaceSurface::Cone(cone) => {
                let axis = cone.axis();
                let (unit, distance) = radial(cone.apex(), axis)?;
                let (curvature, share) = parallel(axis, unit, distance);
                Self {
                    curvature: curvature * share,
                    bound: 1.0 / distance,
                }
            }
            FaceSurface::Sphere(sphere) => {
                let unit = (point - sphere.center()).normalize().ok()?;
                let radius = sphere.radius();
                Self {
                    curvature: -normal.dot(unit) / radius,
                    bound: 1.0 / radius,
                }
            }
            FaceSurface::Torus(torus) => {
                let axis = torus.z_axis();
                let (unit, distance) = radial(torus.center(), axis)?;
                let (along_parallel, share) = parallel(axis, unit, distance);
                let tube_centre = torus.center() + unit * torus.major_radius();
                let tube = (point - tube_centre).normalize().ok()?;
                let minor = torus.minor_radius();
                let along_meridian = -normal.dot(tube) / minor;
                Self {
                    curvature: along_parallel * share + along_meridian * (1.0 - share),
                    bound: (1.0 / distance).max(1.0 / minor),
                }
            }
            FaceSurface::Nurbs(_) => return None,
        };
        (shape.curvature.is_finite() && shape.bound.is_finite()).then_some(shape)
    }
}

/// Whether a chord from `point` into the face along `leaving` confirms that
/// `leaving` points into the face: put back on the carrier, it must leave
/// within 60° of it across the edge's unit `tangent`.
///
/// On an analytic carrier the step is short enough against its curvature
/// (`bound · step ≤ 1/4`) that the chord turns less than 8° from the
/// tangent plane, so a chord that disagrees is a carrier point that is not
/// where the face is. On a NURBS carrier, whose curvature is not bounded
/// here, it is read at `step` and at an eighth of it, and both must agree.
fn chord_confirms(
    surface: &FaceSurface,
    point: Point3,
    tangent: Vec3,
    leaving: Vec3,
    step: f64,
    shape: Option<Shape>,
) -> bool {
    let steps: &[f64] = &match shape {
        Some(shape) if shape.bound > 0.0 => [step.min(0.25 / shape.bound); 2],
        Some(_) => [step; 2],
        None => [step, step / 8.0],
    };
    steps.iter().all(|&step| {
        let guess = point + leaving * step;
        let beside = match surface {
            FaceSurface::Plane { .. } => Some(guess),
            other => other
                .project_point(guess)
                .and_then(|(u, v)| other.evaluate(u, v)),
        };
        let Some(beside) = beside else {
            return false;
        };
        let offset = beside - point;
        let across = offset - tangent * offset.dot(tangent);
        across
            .normalize()
            .is_ok_and(|across| across.dot(leaving) > 0.5)
    })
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
    #[cfg(test)]
    if tests::FAIL_VALIDATION.with(std::cell::Cell::get) {
        return Err(crate::OperationsError::ExactOnlyUnattainable {
            cause: Some("the touching result failed validation: forced by a test".into()),
        });
    }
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use crate::boolean::{BooleanOp, boolean_with_context};
    use remus_math::context::{FallbackPolicy, OperationContext};
    use remus_math::mat::Mat4;
    use remus_topology::Topology;
    use std::cell::Cell;

    thread_local! {
        /// Makes [`super::require_valid`] refuse every result on this
        /// thread, standing for a touching result that fails validation.
        pub(super) static FAIL_VALIDATION: Cell<bool> = const { Cell::new(false) };
    }

    /// Tied tangent faces are ordered by `Shape::of`'s normal curvature,
    /// which on a cone and a torus must match the closed forms: on a cone of
    /// half-angle `a` (from its radial plane) the parallel at radius `ρ`
    /// turns at `−sin a / ρ` and the generator not at all; on a torus the
    /// parallel at the outer equator turns at `−1 / (R + r)`, at the inner
    /// at `+1 / (R − r)`, and the meridian at `−1 / r` on both.
    #[test]
    fn cone_and_torus_turns_match_their_closed_forms() {
        use remus_math::surfaces::{ConicalSurface, ToroidalSurface};
        use remus_math::vec::{Point3, Vec3};
        use remus_topology::face::FaceSurface;
        let close = |got: Option<super::Shape>, want: f64| {
            let got = got.unwrap().curvature;
            assert!((got - want).abs() <= 1e-12, "{got} against {want}");
        };

        let a = std::f64::consts::FRAC_PI_6;
        let cone = FaceSurface::Cone(
            ConicalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), a).unwrap(),
        );
        let (sin, cos) = a.sin_cos();
        let point = Point3::new(2.0 * cos, 0.0, 2.0 * sin);
        let normal = Vec3::new(sin, 0.0, -cos);
        close(
            super::Shape::of(&cone, point, normal, Vec3::new(0.0, 1.0, 0.0)),
            -sin / (2.0 * cos),
        );
        close(
            super::Shape::of(&cone, point, normal, Vec3::new(cos, 0.0, sin)),
            0.0,
        );

        let torus =
            FaceSurface::Torus(ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 5.0, 1.0).unwrap());
        let parallel = Vec3::new(0.0, 1.0, 0.0);
        let meridian = Vec3::new(0.0, 0.0, 1.0);
        let (outer, out) = (Point3::new(6.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        close(super::Shape::of(&torus, outer, out, parallel), -1.0 / 6.0);
        close(super::Shape::of(&torus, outer, out, meridian), -1.0);
        let (inner, inward) = (Point3::new(4.0, 0.0, 0.0), Vec3::new(-1.0, 0.0, 0.0));
        close(super::Shape::of(&torus, inner, inward, parallel), 0.25);
        close(super::Shape::of(&torus, inner, inward, meridian), -1.0);
    }

    /// A touching result that fails full validation is refused as exact-only
    /// unattainable even when the context allows the approximate fallback:
    /// the fallback is never run to stand in for it, and the operands are
    /// left as they were.
    #[test]
    fn an_invalid_touching_result_is_refused_whatever_the_fallback() {
        let mut topo = Topology::new();
        let a = crate::primitives::make_box(&mut topo, 7.0, 1.0, 4.0).unwrap();
        let b = crate::primitives::make_box(&mut topo, 3.0, 6.0, 4.0).unwrap();
        crate::transform::transform_solid(&mut topo, b, &Mat4::translation(7.0, 1.0, 0.0)).unwrap();
        let context = OperationContext::new().with_touching_results(true);
        assert!(matches!(
            context.fallback,
            FallbackPolicy::AllowApproximate { .. }
        ));

        // Valid, the two lumps sharing an edge are built exactly.
        let built = boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &context).unwrap();
        assert_eq!(built.quality, crate::boolean::BooleanQuality::Exact);

        let counts = |topo: &Topology| (topo.num_faces(), topo.num_loops(), topo.num_coedges());
        let before = counts(&topo);
        FAIL_VALIDATION.with(|fail| fail.set(true));
        let refused = boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &context);
        FAIL_VALIDATION.with(|fail| fail.set(false));
        match refused {
            Err(crate::OperationsError::ExactOnlyUnattainable { cause }) => assert!(
                cause
                    .as_deref()
                    .is_some_and(|cause| cause.contains("touching result failed validation")),
                "{cause:?}"
            ),
            other => panic!("expected the exact-only refusal, got {other:?}"),
        }
        assert_eq!(counts(&topo), before, "a refusal must roll back");
    }
}
