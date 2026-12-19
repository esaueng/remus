//! The checks every route's result passes before it is returned.
//!
//! 1. **Validity.** The operations validator and the check crate's strict
//!    validator both report no error.
//! 2. **Mesh.** The result meshes closed and manifold at a deflection
//!    relative to its size.
//! 3. **Volume sign.** The wound edges, read on the source, say whether the
//!    deleted faces bounded a cut (every wound edge convex: the rim of a
//!    hole, pocket, slot or chamfer, whose deletion adds material) or a
//!    growth (every wound edge concave: the foot of a boss or pad, whose
//!    deletion removes material). When they agree, the volume must change that way.
//! 4. **Intrusion.** No edge of the result crosses the interior of a result
//!    face it does not bound. A face that grew across the gap could pass
//!    through material the deleted faces hid; this reads that directly.
//!    Edges are read as their sample polygons. A planar face is crossed where
//!    a segment's ends lie on opposite sides of its plane; a cylinder, cone,
//!    sphere or torus face where they lie on opposite sides of its carrier
//!    (its signed implicit distance changes sign), the crossing refined onto
//!    the carrier by bisection along the segment. A crossing within a margin
//!    of a face's boundary (a ten-thousandth of the part's diagonal) is not
//!    counted, and one is an intrusion only when the face's exact trim
//!    (`surface_point_in_face`) holds it. Not read: a segment crossing a
//!    curved carrier twice (it enters and leaves within one sample step),
//!    crossings of NURBS faces, and the parts of an edge between its
//!    samples.
//! 5. **Cavities.** Every inner shell of the result lies inside its outer
//!    shell. The routes carry a source's cavities over unchanged, and a
//!    closure that pulls the outer boundary in (a pad holding a sealed void)
//!    could leave one outside or poking through. A cavity was disjoint from
//!    every source outer face, so it is still disjoint from a result outer
//!    face with the same exact content (`face_content_digest`); every other
//!    result outer face must have a box clear of the cavity's, each box read
//!    from the face's carrier and its edges' conservative bounds, never from
//!    a sampled trim (`sure_box`).
//!    The cavity then meets no outer face, so one point of it classified
//!    inside the outer shell alone places all of it inside. A cavity near a
//!    changed face is refused even when it lies inside.

use std::collections::BTreeSet;

use remus_math::aabb::Aabb3;
use remus_math::compact_sort::CompactSort;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::{Solid, SolidId};

use super::carrier::Carrier;
use crate::OperationsError;
use crate::copy::copy_solid_between_with_entity_map;
use crate::error_payloads::DeleteFacesError;
use crate::measure::face_content_digest;

/// Deflection of the check mesh, relative to the part's diagonal.
const MESH_DEFLECTION: f64 = 2e-3;

/// Volume changes smaller than this fraction of the source volume carry no
/// sign.
const VOLUME_NOISE: f64 = 1e-9;

/// Margin round a face's boundary within which an edge crossing it is not
/// an intrusion, relative to the part's diagonal.
const INTRUSION_MARGIN: f64 = 1e-4;

/// Samples per curved edge in the intrusion check.
const EDGE_SAMPLES: usize = 16;

/// The volume change the wound edges call for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Expected {
    /// The deleted faces bounded a cut: the volume grows.
    Grows,
    /// The deleted faces bounded a growth: the volume shrinks.
    Shrinks,
    /// The wound edges disagree or cannot be read.
    Either,
}

fn failed(route: &'static str, reason: impl Into<String>) -> OperationsError {
    DeleteFacesError::CheckFailed {
        route,
        reason: reason.into(),
    }
    .into()
}

/// Read the expected volume change from the edges between `selected` and
/// the kept faces of the source.
pub(super) fn expected_change(
    topo: &Topology,
    solid: SolidId,
    selected: &BTreeSet<FaceId>,
) -> Expected {
    let Ok(relations) = crate::query::solid_edge_relations(topo, solid, None) else {
        return Expected::Either;
    };
    let Ok(edge_faces) = remus_topology::explorer::edge_to_face_map(topo, solid) else {
        return Expected::Either;
    };
    let (mut convex, mut concave, mut other) = (0usize, 0usize, 0usize);
    for relation in &relations {
        let Some(faces) = edge_faces.get(&relation.edge.index()) else {
            continue;
        };
        let deleted = faces.iter().filter(|f| selected.contains(f)).count();
        if deleted == 0 || deleted == faces.len() {
            continue;
        }
        match relation.concavity {
            crate::query::EdgeConcavity::Convex => convex += 1,
            crate::query::EdgeConcavity::Concave => concave += 1,
            _ => other += 1,
        }
    }
    match (convex, concave, other) {
        (c, 0, 0) if c > 0 => Expected::Grows,
        (0, c, 0) if c > 0 => Expected::Shrinks,
        _ => Expected::Either,
    }
}

/// Run every check on `result`, built from `source` by `route`.
pub(super) fn check(
    topo: &Topology,
    source: SolidId,
    result: SolidId,
    expected: Expected,
    route: &'static str,
) -> Result<(), OperationsError> {
    let report = crate::validate::validate_solid(topo, result)?;
    if !report.is_valid() {
        return Err(failed(
            route,
            format!("the result has {} validation errors", report.error_count()),
        ));
    }
    let strict = remus_check::validate::validate_solid(
        topo,
        result,
        &remus_check::validate::ValidateOptions::default(),
    )
    .map_err(|error| failed(route, format!("strict validation could not run: {error}")))?;
    if !strict.is_valid() {
        return Err(failed(
            route,
            format!(
                "the result has {} strict validation errors",
                strict.error_count()
            ),
        ));
    }
    let diagonal = crate::verify_after::diagonal(topo, result).map_err(|d| failed(route, d.0))?;
    crate::verify_after::sound(topo, result, diagonal * MESH_DEFLECTION, "the result")
        .map_err(|d| failed(route, d.0))?;

    if expected != Expected::Either {
        let deflection = diagonal * MESH_DEFLECTION;
        let before = crate::measure::solid_volume(topo, source, deflection)?;
        let after = crate::measure::solid_volume(topo, result, deflection)?;
        let change = after - before;
        let noise = VOLUME_NOISE * before.abs();
        let wrong = match expected {
            Expected::Grows => change <= noise,
            Expected::Shrinks => change >= -noise,
            Expected::Either => false,
        };
        if wrong {
            return Err(failed(
                route,
                format!(
                    "the deleted faces bounded a {} but the volume changed by {change:e}",
                    if expected == Expected::Grows {
                        "cut"
                    } else {
                        "growth"
                    }
                ),
            ));
        }
    }

    intrusion(topo, result, diagonal * INTRUSION_MARGIN).map_err(|reason| failed(route, reason))?;
    cavities_inside(topo, source, result, diagonal * MESH_DEFLECTION)
        .map_err(|reason| failed(route, reason))
}

/// Every inner shell of `result` lies inside its outer shell; see the
/// module docs (check 5).
fn cavities_inside(
    topo: &Topology,
    source: SolidId,
    result: SolidId,
    deflection: f64,
) -> Result<(), String> {
    let read = |error: &dyn std::fmt::Display| format!("the cavity check could not run: {error}");
    let solid = topo.solid(result).map_err(|e| read(&e))?;
    if solid.inner_shells().is_empty() {
        return Ok(());
    }
    let tolerance = Tolerance::new().linear;
    let unbounded = || "a face of the result has no certain bounds".to_string();
    let outer_faces = topo
        .shell(solid.outer_shell())
        .map_err(|e| read(&e))?
        .faces()
        .to_vec();
    let inner = solid.inner_shells().to_vec();

    let source_outer = topo.solid(source).map_err(|e| read(&e))?.outer_shell();
    let mut unchanged = BTreeSet::new();
    for &face in topo.shell(source_outer).map_err(|e| read(&e))?.faces() {
        unchanged.insert(face_content_digest(topo, face).map_err(|e| read(&e))?.0);
    }
    let mut changed = Vec::new();
    for &face in &outer_faces {
        if !unchanged.contains(&face_content_digest(topo, face).map_err(|e| read(&e))?.0) {
            changed.push(
                sure_box(topo, face)
                    .map_err(|e| read(&e))?
                    .ok_or_else(unbounded)?,
            );
        }
    }
    for &shell in &inner {
        let faces = topo.shell(shell).map_err(|e| read(&e))?.faces().to_vec();
        let mut reach: Option<Aabb3> = None;
        for &face in &faces {
            let bounds = sure_box(topo, face)
                .map_err(|e| read(&e))?
                .ok_or_else(unbounded)?;
            reach = Some(reach.map_or(bounds, |r| r.union(bounds)));
        }
        let reach = reach
            .ok_or_else(|| "the result has an empty cavity shell".to_string())?
            .expanded(tolerance);
        if changed.iter().any(|&bounds| bounds.intersects(reach)) {
            return Err("a cavity of the result comes near a face the delete changed".into());
        }
    }

    let mut scratch = Topology::new();
    let copied =
        copy_solid_between_with_entity_map(topo, &mut scratch, result).map_err(|e| read(&e))?;
    let copy = scratch.solid(copied.solid).map_err(|e| read(&e))?;
    let outer = copy.outer_shell();
    let copied_inner = copy.inner_shells().to_vec();
    let outer_only = scratch.add_solid(Solid::new(outer, Vec::new()));
    for shell in copied_inner {
        let face = scratch
            .shell(shell)
            .map_err(|e| read(&e))?
            .faces()
            .first()
            .copied()
            .ok_or_else(|| "the result has an empty cavity shell".to_string())?;
        let vertex = remus_topology::explorer::face_vertices(&scratch, face)
            .map_err(|e| read(&e))?
            .first()
            .copied()
            .ok_or_else(|| "the result has a cavity face with no vertex".to_string())?;
        let point = scratch.vertex(vertex).map_err(|e| read(&e))?.point();
        let side = crate::classify::classify_point_robust(
            &scratch, outer_only, point, deflection, tolerance,
        )
        .map_err(|e| read(&e))?;
        if side != crate::classify::PointClassification::Inside {
            return Err(format!(
                "a cavity of the result lies {} its outer shell",
                if side == crate::classify::PointClassification::Outside {
                    "outside"
                } else {
                    "against"
                }
            ));
        }
    }
    Ok(())
}

/// A box certainly holding `face`, from its carrier and its boundary's
/// conservative edge bounds, never from sampled trims: a plane face lies in
/// the hull of its edges; a sphere or torus face in its whole carrier; a
/// cylinder or cone face in its carrier's whole circles over the axial range
/// of its boundary (the axial coordinate has no extreme inside a face, and a
/// cone's apex is added in case the face holds it); a NURBS face in its
/// control hull. `None` when an edge or a NURBS hull has no certain bound.
pub(super) fn sure_box(topo: &Topology, face: FaceId) -> Result<Option<Aabb3>, OperationsError> {
    let data = topo.face(face)?;
    let mut edges: Option<Aabb3> = None;
    for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire)?.edges() {
            let bound = remus_check::distance::face_bounds::edge_span_bound(topo, oriented.edge())?;
            if !bound.is_prunable() {
                return Ok(None);
            }
            let aabb = bound.aabb();
            edges = Some(edges.map_or(aabb, |e| e.union(aabb)));
        }
    }
    let Some(edges) = edges else {
        return Ok(None);
    };
    let corners = |b: Aabb3| {
        (0..8).map(move |i| {
            Point3::new(
                if i & 1 == 0 { b.min.x() } else { b.max.x() },
                if i & 2 == 0 { b.min.y() } else { b.max.y() },
                if i & 4 == 0 { b.min.z() } else { b.max.z() },
            )
        })
    };
    let cube = |centre: Point3, half: f64| {
        Aabb3::from_points([
            centre + Vec3::new(-half, -half, -half),
            centre + Vec3::new(half, half, half),
        ])
    };
    // The range of `(p − origin) · axis` over the boundary's box.
    let axial = |origin: Point3, axis: Vec3| {
        corners(edges).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
            let h = (p - origin).dot(axis);
            (lo.min(h), hi.max(h))
        })
    };
    let bounds = match data.surface() {
        FaceSurface::Plane { .. } => edges,
        FaceSurface::Sphere(s) => cube(s.center(), s.radius()),
        FaceSurface::Torus(t) => cube(t.center(), t.major_radius() + t.minor_radius()),
        FaceSurface::Cylinder(c) => {
            let axis = c.axis();
            let (lo, hi) = axial(c.origin(), axis);
            cube(c.origin() + axis * lo, c.radius()).union(cube(c.origin() + axis * hi, c.radius()))
        }
        FaceSurface::Cone(c) => {
            let axis = c.axis();
            let (lo, hi) = axial(c.apex(), axis);
            // The half angle is measured from the radial plane: radius h / tan a.
            let radius = lo.abs().max(hi.abs()) / c.half_angle().tan();
            cube(c.apex() + axis * lo, radius)
                .union(cube(c.apex() + axis * hi, radius))
                .union(cube(c.apex(), 0.0))
        }
        FaceSurface::Nurbs(surface) => {
            let hull = remus_geometry::bounds::surface::nurbs_surface_bounds(surface, None, None);
            if !hull.is_prunable() {
                return Ok(None);
            }
            hull.aabb()
        }
    };
    Ok(Some(bounds.union(edges)))
}

/// An edge of `solid` crossing the interior of a planar face it does not
/// bound.
fn intrusion(topo: &Topology, solid: SolidId, margin: f64) -> Result<(), String> {
    let read =
        |error: &dyn std::fmt::Display| format!("the intrusion check could not run: {error}");
    let faces = remus_topology::explorer::solid_faces(topo, solid).map_err(|e| read(&e))?;
    let edges = remus_topology::explorer::solid_edges(topo, solid).map_err(|e| read(&e))?;
    let mut polylines: Vec<(EdgeId, Vec<Point3>, Point3, Point3)> = Vec::with_capacity(edges.len());
    for &edge in &edges {
        let count = if matches!(
            topo.edge(edge).map_err(|e| read(&e))?.curve(),
            remus_topology::edge::EdgeCurve::Line
        ) {
            2
        } else {
            EDGE_SAMPLES
        };
        let points =
            crate::tessellate::sample_edge_fixed(topo, edge, count).map_err(|e| read(&e))?;
        let (lo, hi) = bounds(&points);
        polylines.push((edge, points, lo, hi));
    }
    for &face in &faces {
        let data = topo.face(face).map_err(|e| read(&e))?;
        let own: BTreeSet<EdgeId> = remus_topology::explorer::face_edges(topo, face)
            .map_err(|e| read(&e))?
            .into_iter()
            .collect();
        let mut boundary: Vec<Vec<Point3>> = Vec::new();
        for wire in remus_topology::explorer::face_wires(topo, face).map_err(|e| read(&e))? {
            boundary.push(crate::polygon::wire_polygon(topo, wire).map_err(|e| read(&e))?);
        }
        let all: Vec<Point3> = boundary.iter().flatten().copied().collect();
        let Some(&anchor) = all.first() else {
            continue;
        };
        let Some(carrier) = super::carrier::Carrier::of_face(data, anchor) else {
            continue;
        };
        // The face's extent: its boundary's box for a plane, a box certainly
        // holding it otherwise.
        let (lo, hi) = match &carrier {
            super::carrier::Carrier::Plane(_) => bounds(&all),
            super::carrier::Carrier::Curved { .. } => {
                let Some(sure) = sure_box(topo, face).map_err(|e| read(&e))? else {
                    continue;
                };
                (sure.min, sure.max)
            }
        };
        let side = |p: Point3| match &carrier {
            super::carrier::Carrier::Plane(plane) => plane.offset(p),
            super::carrier::Carrier::Curved { surface, .. } => surface.implicit(p),
        };
        for (edge, points, elo, ehi) in &polylines {
            if own.contains(edge) || !overlaps(lo, hi, *elo, *ehi, margin) {
                continue;
            }
            for crossing in crossings(&carrier, points, margin, &side) {
                if near_boundary(&boundary, crossing, margin) {
                    continue;
                }
                let inside = remus_check::classify::surface_point_in_face(topo, face, crossing)
                    .map_err(|e| read(&e))?;
                if inside {
                    return Err(format!(
                        "edge {} passes through the interior of face {}",
                        edge.index(),
                        face.index()
                    ));
                }
            }
        }
    }
    Ok(())
}

/// Where the edge sampled at `points` crosses `carrier` from one side to the
/// other by more than `margin`. A straight edge (two points) against a
/// curved carrier is met exactly, at the roots of the line and the carrier:
/// a chord whose ends both lie outside a cylinder, sphere, cone or torus can
/// still pass through it twice. Every other edge is read sample by sample.
pub(super) fn crossings(
    carrier: &Carrier,
    points: &[Point3],
    margin: f64,
    side: &impl Fn(Point3) -> f64,
) -> Vec<Point3> {
    let mut out = Vec::new();
    let opposite =
        |da: f64, db: f64| (da > margin && db < -margin) || (da < -margin && db > margin);
    if let ([a, b], Carrier::Curved { .. }) = (points, carrier) {
        let length = (*b - *a).length();
        let Ok(direction) = (*b - *a).normalize() else {
            return out;
        };
        let Some(hits) = super::carrier::line_hits(carrier, *a, direction, margin) else {
            // The line lies on the carrier: it crosses nothing.
            return out;
        };
        // The hits cut the segment into stretches, each wholly on one side
        // of the carrier (the hits are every root). A stretch counts as on a
        // side only where it reaches past the margin, and a hit is a
        // crossing when the nearest counted stretches either side of it lie
        // on opposite sides. Where a stretch reaches past the margin is read
        // exactly: the implicit is a signed distance, so it passes `±margin`
        // only where the line meets the carrier's offset surfaces, and
        // between those hits and the carrier's own its class (past
        // `+margin`, past `−margin`, or within) is constant, read at each
        // piece's middle. No step or sample decides it: a shallow chord, or
        // a stretch through a torus whose deepest point is far from its
        // middle, is read alike.
        let Carrier::Curved { surface, .. } = carrier else {
            return out;
        };
        let inside = |t: f64| t > 0.0 && t < length;
        let mut cuts: Vec<f64> = hits
            .into_iter()
            .filter(|&t| t > margin && t < length - margin)
            .collect();
        cuts.compact_sort_by(f64::total_cmp);
        cuts.dedup();
        let mut breaks: Vec<f64> = vec![0.0, length];
        breaks.extend(cuts.iter().copied());
        for level in [margin, -margin] {
            // Every root of the offset surface, unfiltered: a spurious one
            // only splits a piece in two, while a missed one could hide a
            // change of class.
            if let Some(offset) = surface.level_set(level) {
                breaks.extend(
                    super::carrier::line_roots(&offset, *a, direction, margin)
                        .into_iter()
                        .filter(|&t| t.is_finite() && inside(t)),
                );
            }
        }
        breaks.compact_sort_by(f64::total_cmp);
        breaks.dedup();
        let at = |t: f64| *a + direction * t;
        // Per stretch: whether some piece of it lies past `+margin`, and
        // whether some piece lies past `−margin`.
        let mut reach = vec![(false, false); cuts.len() + 1];
        for pair in breaks.windows(2) {
            let middle = 0.5 * (pair[0] + pair[1]);
            let stretch = cuts.partition_point(|&c| c <= middle);
            let reading = side(at(middle));
            if reading > margin {
                reach[stretch].0 = true;
            } else if reading < -margin {
                reach[stretch].1 = true;
            }
        }
        // 1 outside, -1 inside, 0 within the margin, 2 both (only rounding
        // can do that to one stretch; it is read as a crossing).
        let signs: Vec<i8> = reach
            .into_iter()
            .map(|reach| match reach {
                (true, false) => 1,
                (false, true) => -1,
                (true, true) => 2,
                (false, false) => 0,
            })
            .collect();
        for (k, &t) in cuts.iter().enumerate() {
            let left = signs[..=k].iter().rev().find(|&&s| s != 0);
            let right = signs[k + 1..].iter().find(|&&s| s != 0);
            if let (Some(&l), Some(&r)) = (left, right)
                && (l != r || l == 2)
            {
                out.push(at(t));
            }
        }
        return out;
    }
    for pair in points.windows(2) {
        let (da, db) = (side(pair[0]), side(pair[1]));
        if opposite(da, db) {
            out.push(crossing(pair[0], pair[1], da, side));
        }
    }
    out
}

/// Where the segment from `a` to `b` crosses the zero of `side`, which has
/// the sign of `da` at `a` and the other sign at `b`: bisected for a curved
/// carrier, exact for a plane (where `side` is linear).
fn crossing(a: Point3, b: Point3, da: f64, side: &impl Fn(Point3) -> f64) -> Point3 {
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    let db = side(b);
    let linear = da / (da - db);
    let guess = a + (b - a) * linear;
    if side(guess).abs() <= f64::EPSILON * (da.abs() + db.abs()) {
        return guess;
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if (side(a + (b - a) * mid) > 0.0) == (da > 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    a + (b - a) * (0.5 * (lo + hi))
}

fn bounds(points: &[Point3]) -> (Point3, Point3) {
    let mut lo = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for p in points {
        lo = Point3::new(lo.x().min(p.x()), lo.y().min(p.y()), lo.z().min(p.z()));
        hi = Point3::new(hi.x().max(p.x()), hi.y().max(p.y()), hi.z().max(p.z()));
    }
    (lo, hi)
}

fn overlaps(lo: Point3, hi: Point3, elo: Point3, ehi: Point3, margin: f64) -> bool {
    elo.x() <= hi.x() + margin
        && ehi.x() >= lo.x() - margin
        && elo.y() <= hi.y() + margin
        && ehi.y() >= lo.y() - margin
        && elo.z() <= hi.z() + margin
        && ehi.z() >= lo.z() - margin
}

/// Whether `point` lies within `margin` of a segment of the boundary
/// polygons.
fn near_boundary(boundary: &[Vec<Point3>], point: Point3, margin: f64) -> bool {
    boundary.iter().any(|polygon| {
        let n = polygon.len();
        (0..n).any(|i| segment_distance(polygon[i], polygon[(i + 1) % n], point) <= margin)
    })
}

fn segment_distance(a: Point3, b: Point3, p: Point3) -> f64 {
    let ab: Vec3 = b - a;
    let length = ab.dot(ab);
    if length <= 0.0 {
        return (p - a).length();
    }
    let t = ((p - a).dot(ab) / length).clamp(0.0, 1.0);
    (p - (a + ab * t)).length()
}
