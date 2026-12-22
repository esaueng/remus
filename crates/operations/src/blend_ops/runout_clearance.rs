//! Clearance of a fillet band that runs out at both ends.
//!
//! A chain whose two faces are tangent at both of its end vertices (each half
//! of an equal-diameter pipe tee's seam) is built as one walked band from end
//! to end, a lune between its contacts. Nothing at its ends can stop it, so a
//! radius too large for the part shows only in where the band runs: through a
//! wall it should stay inside (a bore fillet of 11 on a wall 3 thick), or with
//! a contact past the end of its support (an outer fillet of 40 on a run 50
//! long). The band is accepted only once both are proven not to happen:
//!
//! * every contact edge lies inside the input face it rolls on: it meets no
//!   boundary edge of that face (its own periodic seam is no boundary), and
//!   a point of it (the middle, or the nearest to it a ray settles) lies on
//!   the face;
//! * every band face meets no other face of the input.
//!
//! Both are proven on convex hulls, never on samples. The band, its contacts
//! and every boundary edge are cut into rational Bézier pieces (lines, and
//! arcs of circles and ellipses as exact rational quadratics), each of which
//! lies in the hull of its control points, and pieces are halved until they
//! are shown apart:
//!
//! * a contact piece is clear when no boundary edge comes within its ball (the
//!   ball about its control box);
//! * a band piece is clear of a face when its ball misses the face's carrier
//!   (planes, cylinders, spheres, cones and tori, read by a lower bound on the
//!   distance to them), or when it misses the face's boundary and a point of
//!   the carrier in the ball lies off the face: a ball meets a plane or a
//!   cylinder in one connected patch, so a patch that holds no boundary point
//!   is all on the face or all off it. Against a NURBS face, the band's and the
//!   face's pieces are halved until their boxes are apart.
//!
//! Which side of a face's trim a carrier point lies on is decided against the
//! boundary pieces themselves (see [`exact_trim`](crate::distance::exact_trim)),
//! and an unread point is never taken as off (or on) the face.
//!
//! What is not proven within [`MAX_DEPTH`] halvings, or before a piece is
//! smaller than the faces' tolerance, or within [`WORK_LIMIT`] steps, is
//! refused. The only exception is a ball about each vertex the band runs out
//! to (an input vertex on the band and on both its supports), of radius
//! [`exempt_radius`]: there the band narrows to nothing between two tangent
//! faces, and every face meeting that vertex touches it.
//!
//! Everything is read relative to a vertex of the part. Far out, a rounding
//! allowance read from the coordinates themselves would outgrow the ball
//! about a run-out vertex, where the band's contacts close tangentially onto
//! the boundary and are proven clear of it only by small boxes.
//!
//! One reading rests on the kernel rather than on a proof: that the band and
//! its contacts lie on their surfaces (the walk's own tolerance).

use remus_math::compact_sort::CompactSort;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use remus_blend::BlendResult;
use remus_math::det_hash::{DetHashMap, DetHashSet};

use crate::OperationsError;
use crate::distance::exact_trim::{
    Bounds, Budget, Carrier, FaceContext, Frame, MAX_DEPTH, Patch, Piece, edge_pieces, face_edges,
    halve, halve_patch, projected, surface_patches,
};

/// Pieces examined in one guard call before it refuses.
const WORK_LIMIT: usize = 1 << 22;

const fn work_budget() -> Budget {
    Budget::new(
        WORK_LIMIT,
        "fillet: the band cannot be shown clear of the part",
    )
}

/// Refuse a fillet whose bands run out at both ends unless every band is
/// proven clear of the rest of the input and every contact inside its
/// support. See the module documentation.
///
/// # Errors
///
/// Returns [`OperationsError::InvalidInput`] naming the violation or what
/// could not be proven, or the error of a failed topology lookup.
#[allow(clippy::too_many_lines)]
pub(super) fn refuse_band_off_input(
    topo: &Topology,
    operation: &'static str,
    input: SolidId,
    result: &BlendResult,
    radius: f64,
) -> Result<(), OperationsError> {
    let refuse = |what: String| OperationsError::InvalidInput {
        reason: format!("{operation}: the radius {radius} {what}"),
    };
    let Some(origins) = &result.face_origins else {
        return Err(refuse(
            "band cannot be shown clear of the part: the build names no supports".to_owned(),
        ));
    };
    let input_faces = solid_faces(topo, input)?;
    let input_set: DetHashSet<FaceId> = input_faces.iter().copied().collect();
    let result_faces: DetHashSet<FaceId> = solid_faces(topo, result.solid)?.into_iter().collect();
    let bands: Vec<(FaceId, Vec<FaceId>)> = origins
        .created
        .iter()
        .filter(|(face, _)| result_faces.contains(face) && !input_set.contains(face))
        .cloned()
        .collect();
    let band_set: DetHashSet<FaceId> = bands.iter().map(|(face, _)| *face).collect();
    // Edges two built faces share join pieces of one band: no contact.
    let mut built_uses: DetHashMap<EdgeId, usize> = DetHashMap::default();
    for &(band, _) in &bands {
        for edge in face_edges(topo, band)? {
            *built_uses.entry(edge).or_default() += 1;
        }
    }
    let frame = Frame::of(topo, &input_faces)?;
    let mut contexts: DetHashMap<FaceId, FaceContext> = DetHashMap::default();
    for &face in &input_faces {
        contexts.insert(face, FaceContext::read(topo, face, &frame)?);
    }

    let mut budget = work_budget();
    for (band, supports) in &bands {
        if supports.is_empty() || supports.iter().any(|face| !input_set.contains(face)) {
            return Err(refuse(format!(
                "band (face {}) cannot be shown clear of the part: its supports are not faces \
                 of the input",
                band.index()
            )));
        }
        // The run-out vertices: on the band, and on every one of its
        // supports. A vertex of one support only (where a contact meets a
        // cap) is no run-out, and is proven like any other point.
        let mut on_supports: Option<DetHashSet<VertexId>> = None;
        for &support in supports {
            let mut vertices = DetHashSet::default();
            for edge in face_edges(topo, support)? {
                let data = topo.edge(edge)?;
                vertices.insert(data.start());
                vertices.insert(data.end());
            }
            on_supports = Some(match on_supports {
                None => vertices,
                Some(common) => common.intersection(&vertices).copied().collect(),
            });
        }
        let run_outs = on_supports.unwrap_or_default();
        let mut centres: Vec<Point3> = Vec::new();
        let mut contacts: Vec<EdgeId> = Vec::new();
        for edge in face_edges(topo, *band)? {
            let data = topo.edge(edge)?;
            for vertex in [data.start(), data.end()] {
                if run_outs.contains(&vertex) {
                    let point = frame.local(topo.vertex(vertex)?.point());
                    if !centres.contains(&point) {
                        centres.push(point);
                    }
                }
            }
            if built_uses.get(&edge).copied().unwrap_or(0) < 2 {
                contacts.push(edge);
            }
        }
        let exempt = Exempt::new(centres, radius);

        // Contacts inside their supports.
        for &edge in &contacts {
            let Some(pieces) = edge_pieces(topo, edge, &frame)? else {
                return Err(refuse(format!(
                    "band leaves its support: its contact (edge {}) cannot be read",
                    edge.index()
                )));
            };
            let points: Vec<Point3> = edge_points(topo, edge)?
                .into_iter()
                .map(|p| frame.local(p))
                .collect();
            let middle = points[0];
            let Some(support) = supports
                .iter()
                .copied()
                .map(|face| (face, contexts[&face].distance(middle)))
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .map(|(face, _)| face)
            else {
                continue;
            };
            let context = &contexts[&support];
            // Clear of the boundary (proven below), the contact is all on
            // the face or all off it: the first of its points a ray settles
            // says which. A point on a line of symmetry may have a boundary
            // vertex on every ray, so the middle is not the only one tried.
            let mut on_face = None;
            for &point in &points {
                if let Some(on_carrier) = context.project(point) {
                    on_face = context.contains_exactly(on_carrier, &mut budget)?;
                }
                if on_face.is_some() {
                    break;
                }
            }
            if on_face != Some(true) {
                let middle = frame.global(middle);
                let what = if on_face.is_some() {
                    "off"
                } else {
                    "not shown on"
                };
                return Err(refuse(format!(
                    "band leaves its support: its contact (edge {}) passes ({:.4}, {:.4}, \
                     {:.4}), {what} face {}",
                    edge.index(),
                    middle.x(),
                    middle.y(),
                    middle.z(),
                    support.index()
                )));
            }
            for piece in pieces {
                if let Some(point) =
                    contact_meets_boundary(piece, context, &exempt, &mut budget, 0)?
                {
                    let point = frame.global(point);
                    return Err(refuse(format!(
                        "band leaves its support: its contact (edge {}) is not proven clear of \
                         the boundary of face {} near ({:.4}, {:.4}, {:.4})",
                        edge.index(),
                        support.index(),
                        point.x(),
                        point.y(),
                        point.z()
                    )));
                }
            }
        }

        // The band clear of every other face.
        let FaceSurface::Nurbs(surface) = topo.face(*band)?.surface() else {
            return Err(refuse(format!(
                "band (face {}) cannot be shown clear of the part: it is not a NURBS face",
                band.index()
            )));
        };
        let patches = surface_patches(surface, &frame).ok_or_else(|| {
            refuse(format!(
                "band (face {}) cannot be shown clear of the part: its surface cannot be read",
                band.index()
            ))
        })?;
        for &face in &input_faces {
            if supports.contains(&face) || band_set.contains(&face) {
                continue;
            }
            let context = &contexts[&face];
            for patch in &patches {
                if let Some(point) =
                    band_meets_face(patch.clone(), context, &exempt, &mut budget, 0)?
                {
                    let point = frame.global(point);
                    return Err(refuse(format!(
                        "band runs through a face of the part: it is not proven clear of face {} \
                         near ({:.4}, {:.4}, {:.4})",
                        face.index(),
                        point.x(),
                        point.y(),
                        point.z()
                    )));
                }
            }
        }
    }
    Ok(())
}

/// The radius of the ball about each run-out vertex left unproven: a
/// ten-thousandth of the radius, and at least `4e-4`, well past the faces'
/// tolerance, where the band is far narrower than that.
fn exempt_radius(radius: f64) -> f64 {
    (1e-4 * radius.abs()).max(4e-4)
}

/// Balls about the run-out vertices.
struct Exempt {
    centres: Vec<Point3>,
    radius: f64,
}

impl Exempt {
    fn new(centres: Vec<Point3>, radius: f64) -> Self {
        Self {
            centres,
            radius: exempt_radius(radius),
        }
    }

    fn covers(&self, bounds: &Bounds) -> bool {
        let (centre, half) = (bounds.centre(), bounds.half_diagonal());
        self.centres
            .iter()
            .any(|&v| (centre - v).length() + half <= self.radius)
    }
}

/// Interior points of an edge, at sixteenths of its trim, the middle first
/// and then outwards from it.
fn edge_points(topo: &Topology, edge: EdgeId) -> Result<Vec<Point3>, OperationsError> {
    let samples = super::sample_edge(topo, edge, 16)?;
    if samples.len() != 17 {
        return Err(OperationsError::InvalidInput {
            reason: format!("fillet: edge {} has no middle point", edge.index()),
        });
    }
    let mut order: Vec<usize> = (1..16).collect();
    order.compact_sort_unstable_by_key(|&i| (i.abs_diff(8), i));
    Ok(order.into_iter().map(|i| samples[i]).collect())
}

/// A point near which a contact piece is not proven clear of the face's
/// boundary, or `None` when it is.
fn contact_meets_boundary(
    piece: Piece,
    face: &FaceContext,
    exempt: &Exempt,
    budget: &mut Budget,
    depth: usize,
) -> Result<Option<Point3>, OperationsError> {
    budget.spend()?;
    let Some(bounds) = Bounds::of(&piece) else {
        return Ok(piece.first().map(|&p| projected(p)));
    };
    if exempt.covers(&bounds) {
        return Ok(None);
    }
    let (centre, half) = (bounds.centre(), bounds.half_diagonal());
    if !face.boundary_near(centre, half + face.slack, budget)? {
        return Ok(None);
    }
    if depth >= MAX_DEPTH || half < face.slack {
        return Ok(Some(centre));
    }
    let (a, b) = halve(&piece);
    if let Some(point) = contact_meets_boundary(a, face, exempt, budget, depth + 1)? {
        return Ok(Some(point));
    }
    contact_meets_boundary(b, face, exempt, budget, depth + 1)
}

/// A point near which a band patch is not proven clear of the face, or
/// `None` when it is.
fn band_meets_face(
    patch: Patch,
    face: &FaceContext,
    exempt: &Exempt,
    budget: &mut Budget,
    depth: usize,
) -> Result<Option<Point3>, OperationsError> {
    budget.spend()?;
    let Some(bounds) = Bounds::of(patch.iter().flatten()) else {
        return Ok(patch
            .first()
            .and_then(|row| row.first())
            .map(|&p| projected(p)));
    };
    if exempt.covers(&bounds) {
        return Ok(None);
    }
    let (centre, half) = (bounds.centre(), bounds.half_diagonal());
    let reach = half + face.slack;
    match &face.carrier {
        Carrier::Nurbs(face_patches) => {
            let near: Vec<Patch> = face_patches
                .iter()
                .filter(|face_patch| {
                    Bounds::of(face_patch.iter().flatten())
                        .is_none_or(|other| other.gap(&bounds) <= face.slack)
                })
                .cloned()
                .collect();
            return pairs_meet(patch, near, face.slack, exempt, budget, depth);
        }
        Carrier::Unread => {}
        _ => {
            if face.distance(centre) > reach {
                return Ok(None);
            }
            // A ball meets a plane or cylinder in one connected patch:
            // holding no boundary point, it is all on the face or all off
            // it, and the carrier point nearest the centre (inside the ball)
            // says which.
            if let Some(on_carrier) = face.project(centre)
                && !face.boundary_near(centre, reach, budget)?
                && face.contains_exactly(on_carrier, budget)? == Some(false)
            {
                return Ok(None);
            }
        }
    }
    if depth >= MAX_DEPTH || half < face.slack {
        return Ok(Some(centre));
    }
    let (a, b) = halve_patch(&patch);
    if let Some(point) = band_meets_face(a, face, exempt, budget, depth + 1)? {
        return Ok(Some(point));
    }
    band_meets_face(b, face, exempt, budget, depth + 1)
}

/// A point near which a band patch is not proven clear of the given patches
/// of a NURBS face, or `None` when it is; the larger of each pair is halved.
fn pairs_meet(
    patch: Patch,
    others: Vec<Patch>,
    slack: f64,
    exempt: &Exempt,
    budget: &mut Budget,
    depth: usize,
) -> Result<Option<Point3>, OperationsError> {
    budget.spend()?;
    let Some(bounds) = Bounds::of(patch.iter().flatten()) else {
        return Ok(patch
            .first()
            .and_then(|row| row.first())
            .map(|&p| projected(p)));
    };
    if exempt.covers(&bounds) {
        return Ok(None);
    }
    let mut near: Vec<(Patch, Bounds)> = Vec::new();
    for other in others {
        let Some(other_bounds) = Bounds::of(other.iter().flatten()) else {
            return Ok(Some(bounds.centre()));
        };
        if other_bounds.gap(&bounds) > slack {
            continue;
        }
        near.push((other, other_bounds));
    }
    if near.is_empty() {
        return Ok(None);
    }
    let half = bounds.half_diagonal();
    let largest = near
        .iter()
        .map(|(_, b)| b.half_diagonal())
        .fold(0.0_f64, f64::max);
    if depth >= MAX_DEPTH || (half < slack && largest < slack) {
        return Ok(Some(bounds.centre()));
    }
    if half >= largest {
        let others: Vec<Patch> = near.into_iter().map(|(p, _)| p).collect();
        let (a, b) = halve_patch(&patch);
        if let Some(point) = pairs_meet(a, others.clone(), slack, exempt, budget, depth + 1)? {
            return Ok(Some(point));
        }
        return pairs_meet(b, others, slack, exempt, budget, depth + 1);
    }
    let mut halves = Vec::with_capacity(2 * near.len());
    for (other, other_bounds) in near {
        if other_bounds.half_diagonal() >= half {
            let (a, b) = halve_patch(&other);
            halves.push(a);
            halves.push(b);
        } else {
            halves.push(other);
        }
    }
    pairs_meet(patch, halves, slack, exempt, budget, depth + 1)
}

#[cfg(test)]
mod tests;
