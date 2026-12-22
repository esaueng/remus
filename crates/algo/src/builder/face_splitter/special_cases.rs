// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Special topology handlers for face splitting edge cases.

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::vec::{Point2, Point3, Vec2};
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};

use super::super::plane_frame::PlaneFrame;
use super::super::split_types::{OrientedPCurveEdge, SectionEdge, SplitSubFace};
use super::conversion::uv_endpoints_from_pcurve;
use super::edge_splitting::split_boundary_edges_at_3d_points;
use crate::ds::Rank;
use crate::error::AlgoError;

/// Recognize the exact circular partition of a sphere hemisphere's equator.
/// Every piece shares the same stored circle frame, follows one direction,
/// and the explicit native spans join into exactly one complete turn. This
/// is a seam-free rim even though its edges have analytic circle carriers.
pub(super) fn is_sphere_equator_partition(
    surface: &FaceSurface,
    edges: &[OrientedPCurveEdge],
    tolerance: f64,
) -> bool {
    use std::f64::consts::{FRAC_PI_2, TAU};

    let FaceSurface::Sphere(sphere) = surface else {
        return false;
    };
    let Some(first) = edges.first() else {
        return false;
    };
    let EdgeCurve::Circle(reference) = &first.curve_3d else {
        return false;
    };
    let near = |a: Point3, b: Point3| {
        let distance = (a - b).length();
        distance.is_finite() && distance <= tolerance
    };
    if edges.len() < 4
        || !tolerance.is_finite()
        || tolerance <= 0.0
        || !reference.radius().is_finite()
        || !sphere.radius().is_finite()
        || reference.radius() <= 0.0
        || sphere.radius() <= 0.0
        || !near(reference.center(), sphere.center())
        || (reference.radius() - sphere.radius()).abs() > tolerance
    {
        return false;
    }
    let mut signed_turn = 0.0_f64;
    let mut positive = false;
    for (index, edge) in edges.iter().enumerate() {
        let EdgeCurve::Circle(circle) = &edge.curve_3d else {
            return false;
        };
        // Exact frame identity is a structural qualification, rather than a
        // new geometric merge tolerance. Primitive copies/transforms retain
        // the same frame for every piece of this one equator.
        if circle.center() != reference.center()
            || circle.normal() != reference.normal()
            || circle.u_axis() != reference.u_axis()
            || circle.v_axis() != reference.v_axis()
            || circle.radius().to_bits() != reference.radius().to_bits()
            || edge.trim.is_none()
        {
            return false;
        }
        let (start, end) = edge.traversal_domain();
        let delta = end - start;
        if ![start, end, delta].into_iter().all(f64::is_finite)
            || start.abs() > 64.0 * TAU
            || end.abs() > 64.0 * TAU
            || delta.abs() <= 1e-12
            || delta.abs() > FRAC_PI_2 + 1e-12
            || !near(circle.evaluate(start), edge.start_3d)
            || !near(circle.evaluate(end), edge.end_3d)
        {
            return false;
        }
        if index == 0 {
            positive = delta > 0.0;
        }
        if (delta > 0.0) != positive {
            return false;
        }
        let next = &edges[(index + 1) % edges.len()];
        if !near(edge.end_3d, next.start_3d) {
            return false;
        }
        let parameter_gap = (end - next.traversal_domain().0).rem_euclid(TAU);
        if parameter_gap.min(TAU - parameter_gap) > 1e-12 {
            return false;
        }
        signed_turn += delta;
    }
    (signed_turn.abs() - TAU).abs() <= 1e-12 * edges.len() as f64
}

#[cfg(test)]
#[path = "special_cases/equator_partition_tests.rs"]
mod equator_partition_tests;

/// Split a face with no seam edges directly into cap + remainder sub-faces.
///
/// Faces whose boundary consists of lines or an exact spherical equator
/// can't be split by the wire builder (it needs vertical seam connections).
/// This function bypasses the wire builder and constructs sub-faces
/// geometrically from the section edges:
///
/// - **Cap**: bounded by the section arcs chained into one closed loop.
/// - **Remainder**: when the cap loop stays interior, the original boundary
///   with the reversed cap as a hole; when a cap arc runs along the face
///   boundary (e.g. the in-region equator arc of a faceted sphere whose
///   boundary polygon is inscribed in the same circle), the covered boundary
///   edges are replaced by the arc, and the remainder is chained from the
///   uncovered boundary edges plus the reversed non-coincident arcs.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(super) fn split_noseam_face_direct(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    wire_pts: &[Point3],
    tol: f64,
) -> Result<Vec<SplitSubFace>, AlgoError> {
    let close_tol = tol * 100.0;

    // Helper: return the face unsplit (used in fallback paths).
    let unsplit = || {
        vec![SplitSubFace {
            surface: surface.clone(),
            outer_wire: boundary_edges.to_vec(),
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: None,
        }]
    };

    // Collect open section arcs on this face, plus any closed-circle sections
    // (interior cap circles, e.g. a latitude cut that stays inside one
    // hemisphere) which become holes in the assembled region.
    let mut open_sections: Vec<OrientedPCurveEdge> = Vec::new();
    let mut closed_sections: Vec<OrientedPCurveEdge> = Vec::new();
    for section in sections {
        let pcurve_on_this_face = match rank {
            Rank::A => &section.pcurve_a,
            Rank::B => &section.pcurve_b,
        };

        let precomputed_uv = match rank {
            Rank::A => section.start_uv_a.zip(section.end_uv_a),
            Rank::B => section.start_uv_b.zip(section.end_uv_b),
        };
        let (start_uv, end_uv) = match precomputed_uv {
            Some(uv) => uv,
            None => uv_endpoints_from_pcurve(
                pcurve_on_this_face,
                section.start,
                section.end,
                surface,
                wire_pts,
            )?,
        };

        let edge = OrientedPCurveEdge {
            curve_3d: section.curve_3d.clone(),
            trim: section.trim,
            pcurve: pcurve_on_this_face.clone(),
            start_uv,
            end_uv,
            start_3d: section.start,
            end_3d: section.end,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        };

        // Full-circle section edges (start approx end in 3D) are interior caps;
        // open arcs were produced by the FF boundary-crossing split.
        if (section.start - section.end).length() < tol {
            closed_sections.push(edge);
        } else {
            open_sections.push(edge);
        }
    }

    if open_sections.is_empty() {
        return Ok(unsplit());
    }

    // Chain the arcs into a single closed loop, greedily matching endpoints
    // (with reversal). When the open arcs are disjoint (each crossing the
    // boundary at distinct points, sharing no endpoints — e.g. a sphere
    // hemisphere cut by several box faces along great-circle arcs), they
    // cannot chain alone; assemble the regions by interleaving the boundary
    // sub-segments between the arcs (a UV-space planar arrangement).
    let Some(cap_edges) = chain_closed_loop(open_sections.clone(), close_tol) else {
        return split_noseam_by_arrangement(
            surface,
            boundary_edges,
            &open_sections,
            &closed_sections,
            rank,
            reversed,
            face_id,
            tol,
        );
    };

    // The new exact-equator adapter must recognize circular rim coverage.
    // Historical chord coverage keeps its established Line-only policy.
    let exact_equator = is_sphere_equator_partition(surface, boundary_edges, tol);
    let covers =
        |arc: &OrientedPCurveEdge, boundary: &OrientedPCurveEdge| -> Result<bool, AlgoError> {
            if exact_equator && matches!(boundary.curve_3d, EdgeCurve::Circle(_)) {
                circular_rim_coverage::covers(arc, boundary, tol).ok_or_else(|| {
                    AlgoError::FaceSplitFailed(
                        "exact spherical equator overlap is unresolved".to_owned(),
                    )
                })
            } else {
                Ok(arc_covers_segment(arc, boundary, tol))
            }
        };
    let mut covered = Vec::with_capacity(boundary_edges.len());
    for boundary in boundary_edges {
        let mut found = false;
        for arc in &cap_edges {
            found |= covers(arc, boundary)?;
        }
        covered.push(found);
    }
    let mut coincident = Vec::with_capacity(cap_edges.len());
    for arc in &cap_edges {
        let mut found = false;
        for (boundary, &covered) in boundary_edges.iter().zip(&covered) {
            if covered {
                found |= covers(arc, boundary)?;
            }
        }
        coincident.push(found);
    }

    let reverse_of = |e: &OrientedPCurveEdge| OrientedPCurveEdge {
        curve_3d: e.curve_3d.clone(),
        trim: e.trim,
        pcurve: e.pcurve.clone(),
        start_uv: e.end_uv,
        end_uv: e.start_uv,
        start_3d: e.end_3d,
        end_3d: e.start_3d,
        forward: !e.forward,
        source_edge_idx: e.source_edge_idx,
        pave_block_id: e.pave_block_id,
        source_topo_edge: None,
    };

    if covered.iter().any(|&c| c) {
        // Cap loop runs along part of the boundary: remainder = uncovered
        // boundary edges + reversed non-coincident arcs, chained closed.
        let mut pool: Vec<OrientedPCurveEdge> = boundary_edges
            .iter()
            .zip(&covered)
            .filter(|&(_, &cov)| !cov)
            .map(|(be, _)| be.clone())
            .collect();
        for (arc, &coin) in cap_edges.iter().zip(&coincident) {
            if !coin {
                pool.push(reverse_of(arc));
            }
        }
        let Some(remainder) = chain_closed_loop(pool, close_tol) else {
            return Ok(unsplit());
        };

        let cap_interior = sphere_loop_interior(surface, &cap_edges);
        let remainder_interior = sphere_loop_interior(surface, &remainder);
        return Ok(vec![
            SplitSubFace {
                surface: surface.clone(),
                outer_wire: cap_edges,
                inner_wires: Vec::new(),
                reversed,
                parent: face_id,
                rank,
                precomputed_interior: cap_interior,
            },
            SplitSubFace {
                surface: surface.clone(),
                outer_wire: remainder,
                inner_wires: Vec::new(),
                reversed,
                parent: face_id,
                rank,
                precomputed_interior: remainder_interior,
            },
        ]);
    }

    // Cap loop is interior to the boundary: cap + band-with-hole.
    let hole_edges: Vec<OrientedPCurveEdge> = cap_edges.iter().map(reverse_of).collect();
    // A closed spherical cap may surround a longitude-chart pole. Generic UV
    // sampling folds its outline across the seam and can choose a point in
    // the complementary band; both regions are then classified alike. In a
    // qualified hemisphere, use the contained stereographic cap witness.
    // This evaluates the original sphere and leaves the section geometry,
    // boundary directions and the periodic lateral-face paths untouched.
    let native_circle_cap = cap_edges
        .iter()
        .all(|edge| matches!(edge.curve_3d, EdgeCurve::Circle(_)));
    let cap_interior = (exact_equator && native_circle_cap)
        .then(|| sphere_closed_loop_interior(surface, &cap_edges))
        .flatten();
    Ok(vec![
        SplitSubFace {
            surface: surface.clone(),
            outer_wire: cap_edges,
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: cap_interior,
        },
        SplitSubFace {
            surface: surface.clone(),
            outer_wire: boundary_edges.to_vec(),
            inner_wires: vec![hole_edges],
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: None,
        },
    ])
}

/// Split a sphere face whose disjoint open arcs cannot chain alone into a
/// region sub-face, by interleaving the seam (boundary) sub-segments between
/// the arcs.
///
/// Each open arc crosses the seam boundary at its two endpoints. The seam is a
/// polygon inscribed in the seam circle, so the arcs land OFF its chords (by
/// the polygon sagitta) and the chords cannot be split at them. Instead
/// reconstruct the seam as its exact circle, split that at the crossings, and
/// trace the arrangement of (seam arcs + open arcs) in UV. The wanted region —
/// the slice of this hemisphere inside the cutting solid — is an annular collar
/// (it wraps fully around longitude) bounded by a scalloped "bottom chain"
/// (seam arcs alternating with great-circle arcs) with any interior latitude
/// cap as an inner hole.
#[allow(clippy::too_many_arguments)]
fn split_noseam_by_arrangement(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    open_sections: &[OrientedPCurveEdge],
    closed_sections: &[OrientedPCurveEdge],
    rank: crate::ds::Rank,
    reversed: bool,
    face_id: FaceId,
    tol: f64,
) -> Result<Vec<SplitSubFace>, AlgoError> {
    let unsplit = || {
        vec![SplitSubFace {
            surface: surface.clone(),
            outer_wire: boundary_edges.to_vec(),
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: None,
        }]
    };

    // Reconstruct the seam as its exact circle and split it at the crossings,
    // so the seam arcs share endpoints EXACTLY with the open arcs.
    let Some(seam_arcs) = build_seam_arcs(surface, boundary_edges, open_sections, tol)? else {
        return Ok(unsplit());
    };

    // A transverse sphere-sphere circle is split at the hemisphere seam into
    // one open chain. Its two complementary seam arcs close exactly two
    // patches, both of which must survive for the boolean classifier. The
    // older box-sphere collar path below deliberately retains only the one
    // winding region inside the box; applying that policy here discards half
    // of every source sphere before classification.
    if closed_sections.is_empty()
        && seam_arcs.len() == 2
        && let Some(chain) = chain_open_path(open_sections.to_vec(), tol * 100.0)
    {
        let chain_start = chain[0].start_3d;
        let chain_end = chain[chain.len() - 1].end_3d;
        let direct = |edge: &OrientedPCurveEdge, start: Point3, end: Point3| {
            ((edge.start_3d - start).length() < tol && (edge.end_3d - end).length() < tol)
                .then(|| edge.clone())
        };
        // `build_seam_arcs` follows the source face boundary.  Choose the
        // complementary arc that already closes each chain direction instead
        // of reversing an arbitrary indexed arc: reversing both seam arcs
        // makes adjacent source hemispheres agree along their shared equator.
        let first_seam = seam_arcs
            .iter()
            .find_map(|edge| direct(edge, chain_end, chain_start));
        let second_seam = seam_arcs
            .iter()
            .find_map(|edge| direct(edge, chain_start, chain_end));
        if let (Some(first_seam), Some(second_seam)) = (first_seam, second_seam) {
            let mut first = chain.clone();
            first.push(first_seam);
            let mut second = reverse_loop(&chain);
            second.push(second_seam);
            let Some(parent_normal) = sphere_boundary_normal(boundary_edges) else {
                return Ok(unsplit());
            };
            return Ok([first, second]
                .into_iter()
                .map(|region| {
                    let region = if sphere_loop_projected_area(&region, parent_normal)
                        .is_some_and(|area| area < 0.0)
                    {
                        reverse_loop(&region)
                    } else {
                        region
                    };
                    SplitSubFace {
                        surface: surface.clone(),
                        precomputed_interior: sphere_loop_interior(surface, &region),
                        outer_wire: region,
                        inner_wires: Vec::new(),
                        reversed,
                        parent: face_id,
                        rank,
                    }
                })
                .collect());
        }
    }

    // The general collar arrangement below needs at least two disjoint arcs
    // to interleave. A lone arc has already had the opportunity to take the
    // exact two-patch route above.
    if open_sections.len() < 2 {
        return Ok(unsplit());
    }

    // Half-edge soup: every seam arc and every open arc in both orientations,
    // so the angular traversal can bound a region from either side.
    let both = |e: &OrientedPCurveEdge| -> [OrientedPCurveEdge; 2] {
        let rev = OrientedPCurveEdge {
            curve_3d: e.curve_3d.clone(),
            trim: e.trim,
            pcurve: e.pcurve.clone(),
            start_uv: e.end_uv,
            end_uv: e.start_uv,
            start_3d: e.end_3d,
            end_3d: e.start_3d,
            forward: !e.forward,
            source_edge_idx: e.source_edge_idx,
            pave_block_id: e.pave_block_id,
            source_topo_edge: None,
        };
        [e.clone(), rev]
    };
    let mut soup: Vec<OrientedPCurveEdge> = Vec::new();
    for e in &seam_arcs {
        soup.extend(both(e));
    }
    for a in open_sections {
        soup.extend(both(a));
    }

    // Trace the arrangement faces in UV. The shared seam plane (all crossings
    // at one latitude) makes the generic wire builder's endpoint-tangent sort
    // ambiguous, so use a dedicated tracer that reads each half-edge's
    // direction from its pcurve.
    let loops = trace_region_loops(&soup, tol * 10.0);

    let hole_loops: Vec<Vec<OrientedPCurveEdge>> =
        closed_sections.iter().map(|c| vec![c.clone()]).collect();

    // Net longitude wound by a loop (≈ ±2π for a chain that encircles the
    // sphere once, ~0 for a lune or a back-and-forth chain). Robust where signed
    // UV area is degenerate (all arrangement vertices sit on the seam, v=0).
    let net_u = |l: &[OrientedPCurveEdge]| -> f64 {
        use std::f64::consts::{PI, TAU};
        let poly = loop_polyline(l);
        if poly.len() < 2 {
            return 0.0;
        }
        // Sum of shortest signed u-steps (each wrapped into (-pi, pi]) — a
        // discretization-independent winding measure.
        (0..poly.len())
            .map(|i| {
                let d = poly[(i + 1) % poly.len()].x() - poly[i].x();
                d - TAU * ((d + PI) / TAU).floor()
            })
            .sum()
    };
    let loop_is_sliver = |l: &[OrientedPCurveEdge]| -> bool {
        for i in 0..l.len() {
            for j in (i + 1)..l.len() {
                if (l[i].start_3d - l[j].end_3d).length() < tol * 100.0
                    && (l[i].end_3d - l[j].start_3d).length() < tol * 100.0
                {
                    return true;
                }
            }
        }
        false
    };

    // The DCEL returns every bounded cell plus the exterior face. In the
    // source hemisphere's orientation-preserving orthographic chart, bounded
    // cells carry negative projected area while the exterior face carries the
    // positive sum of their areas. Keep every bounded cell so this splitter is
    // operator-neutral: classification decides whether a boolean wants the
    // central collar or the outer caps. The tracer walks bounded cells in the
    // opposite sense from the source sphere boundary, so reverse each emitted
    // face below to preserve the parent face's outward orientation.
    let Some(parent_normal) = sphere_boundary_normal(boundary_edges) else {
        return Ok(unsplit());
    };
    let area_tol = match surface {
        FaceSurface::Sphere(sphere) => (tol * sphere.radius()).max(tol * tol),
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Torus(_) => tol * tol,
    };
    // A single section arc and an equator arc can bound a real lens.
    // Their endpoints alone look just like an out-and-back. On the native
    // hemisphere the circular integral below distinguishes them exactly
    // up to the same projected-area threshold as every other cell.
    let circular_partition = closed_sections.is_empty()
        && is_sphere_equator_partition(surface, boundary_edges, tol)
        && open_sections
            .iter()
            .all(|e| matches!(e.curve_3d, EdgeCurve::Circle(_)));
    let bounded: Vec<(usize, Vec<OrientedPCurveEdge>)> = loops
        .into_iter()
        .enumerate()
        .filter(|(_, region)| {
            ((region.len() >= 3 && !loop_is_sliver(region))
                || (circular_partition && region.len() == 2))
                && sphere_loop_projected_area(region, parent_normal)
                    .is_some_and(|area| area < -area_tol)
        })
        .collect();
    if bounded.is_empty() {
        return Ok(unsplit());
    }

    // The collar is the longest bounded loop that winds the longitude. Closed
    // latitude sections live inside this cell: attach their reversed loops as
    // holes, then also emit their complementary spherical cap cells below.
    let collar_idx = bounded
        .iter()
        .filter(|(_, region)| net_u(region).abs() >= std::f64::consts::PI)
        .max_by_key(|(_, region)| region.len())
        .map(|(index, _)| *index);
    if !hole_loops.is_empty() && collar_idx.is_none() {
        return Ok(unsplit());
    }

    let region_holes: Vec<Vec<OrientedPCurveEdge>> =
        hole_loops.iter().map(|hole| reverse_loop(hole)).collect();
    let collar_interior = patch_interior_point(surface, &hole_loops, open_sections);
    let has_lens = bounded.iter().any(|(_, region)| region.len() == 2);
    let mut result = Vec::with_capacity(bounded.len() + hole_loops.len());
    for (index, region) in bounded {
        let is_collar = Some(index) == collar_idx;
        result.push(SplitSubFace {
            surface: surface.clone(),
            precomputed_interior: if has_lens {
                let Some(point) = circular_cell_point(surface, &region, &soup, tol) else {
                    return Ok(unsplit());
                };
                Some(point)
            } else if is_collar
                && (!region_holes.is_empty()
                    || !region
                        .iter()
                        .any(|edge| matches!(edge.curve_3d, EdgeCurve::NurbsCurve(_))))
            {
                Some(collar_interior)
            } else {
                sphere_loop_interior(surface, &region)
            },
            outer_wire: reverse_loop(&region),
            inner_wires: if is_collar {
                region_holes.clone()
            } else {
                Vec::new()
            },
            reversed,
            parent: face_id,
            rank,
        });
    }

    for cap in hole_loops {
        let Some(interior) = sphere_closed_loop_interior(surface, &cap) else {
            return Ok(unsplit());
        };
        result.push(SplitSubFace {
            surface: surface.clone(),
            // Closed sections come directly from the face-face intersector,
            // not the bounded-cell tracer, and already have the parent
            // sphere's boundary sense.
            outer_wire: cap,
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(interior),
        });
    }

    Ok(result)
}

/// The tracer walks bounded cells clockwise in the hemisphere chart. The
/// right side of an increasing arc is toward the negative circle normal.
/// Step at most half the clearance to any other cutting plane. Projection
/// back to the sphere can move the sample by at most another step. A chord
/// approximation instead can jump a band thinner than the chord sagitta.
fn circular_cell_point(
    surface: &FaceSurface,
    cell: &[OrientedPCurveEdge],
    arcs: &[OrientedPCurveEdge],
    tol: f64,
) -> Option<Point3> {
    let FaceSurface::Sphere(sphere) = surface else {
        return None;
    };
    cell.iter().find_map(|edge| {
        let EdgeCurve::Circle(c) = &edge.curve_3d else {
            return None;
        };
        let (a, b) = edge.traversal_domain();
        let middle = c.evaluate(f64::midpoint(a, b));
        let mut room = sphere.radius();
        for other in arcs {
            let EdgeCurve::Circle(d) = &other.curve_3d else {
                return None;
            };
            if (c.center(), c.normal()) != (d.center(), d.normal()) {
                room = room.min((middle - d.center()).dot(d.normal()).abs());
            }
        }
        let inward = c.u_axis().cross(c.v_axis()) * (a - b).signum();
        let offset = middle - sphere.center() + inward * (0.5 * room);
        let point = sphere.center() + offset.normalize().ok()? * sphere.radius();
        (room > 2.0 * tol && (point - c.center()).dot(inward) > tol).then_some(point)
    })
}

/// Reconstruct a sphere face's seam (boundary) as its exact circle and split it
/// at the open arcs' crossing points into seam-arc edges.
///
/// The seam circle is the intersection of the boundary polygon's plane with the
/// sphere. Splitting the *circle* (rather than the inscribed chords) means the
/// seam arcs share their endpoints exactly with the open arcs, which is what
/// makes the assembled region watertight.
fn build_seam_arcs(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    open_sections: &[OrientedPCurveEdge],
    tol: f64,
) -> Result<Option<Vec<OrientedPCurveEdge>>, AlgoError> {
    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;

    let FaceSurface::Sphere(sphere) = surface else {
        return Ok(None);
    };

    // Seam-plane normal + a point on it, from the boundary polygon (Newell).
    let verts: Vec<Point3> = boundary_edges.iter().map(|e| e.start_3d).collect();
    if verts.len() < 3 {
        return Ok(None);
    }
    let Some(plane_n) = sphere_boundary_normal(boundary_edges) else {
        return Ok(None);
    };
    let mut cen = Vec3::new(0.0, 0.0, 0.0);
    let n = verts.len();
    for i in 0..n {
        let a = verts[i];
        cen += Vec3::new(a.x(), a.y(), a.z());
    }
    #[allow(clippy::cast_precision_loss)]
    let inv_n = 1.0 / n as f64;
    let plane_pt = Point3::new(cen.x() * inv_n, cen.y() * inv_n, cen.z() * inv_n);

    // Seam circle on the sphere: centre offset from the sphere centre along the
    // plane normal by the plane's signed distance; radius from Pythagoras.
    let h = (plane_pt - sphere.center()).dot(plane_n);
    let rr = sphere.radius() * sphere.radius() - h * h;
    if rr <= tol * tol {
        return Ok(None);
    }
    let seam_radius = rr.sqrt();
    let seam_center = sphere.center() + plane_n * h;
    let Ok(seam_circle) = Circle3D::new(seam_center, plane_n, seam_radius) else {
        return Ok(None);
    };

    // Crossing points are the open chains' endpoints that actually lie on the
    // seam circle. A single geometric section is deliberately subdivided into
    // arcs shorter than PI by phase FF; its internal junctions lie on the
    // sphere but not on this seam. Treating those junctions as seam crossings
    // projects off-seam points onto arbitrary angles and corrupts the
    // arrangement (the two-piece small circle from sphere×sphere is the
    // minimal witness).
    let mut unique: Vec<Point3> = Vec::new();
    for p in open_sections.iter().flat_map(|a| [a.start_3d, a.end_3d]) {
        let radial = p - seam_center;
        let axial = radial.dot(plane_n).abs();
        let radius_error = (radial.length() - seam_radius).abs();
        if axial > tol * 100.0 || radius_error > tol * 100.0 {
            continue;
        }
        if !unique.iter().any(|q| (*q - p).length() < tol * 100.0) {
            unique.push(p);
        }
    }
    if unique.len() < 2 {
        return Ok(None);
    }

    // Sort crossings by angle on the seam circle, then build the arc between
    // each consecutive pair (closing the loop).
    let mut by_angle: Vec<(f64, Point3)> = unique
        .into_iter()
        .map(|p| (seam_circle.project(p), p))
        .collect();
    by_angle.compact_sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut arcs: Vec<OrientedPCurveEdge> = Vec::new();
    let m = by_angle.len();
    for i in 0..m {
        let (start_parameter, start_3d) = by_angle[i];
        let (raw_end_parameter, end_3d) = by_angle[(i + 1) % m];
        let end_parameter = if i + 1 == m {
            raw_end_parameter + std::f64::consts::TAU
        } else {
            raw_end_parameter
        };
        if (start_3d - end_3d).length() < tol * 100.0 {
            continue;
        }
        let curve = EdgeCurve::Circle(seam_circle.clone());
        let pcurve = super::super::pcurve_compute::compute_pcurve_on_surface_in_domain(
            &curve,
            start_3d,
            end_3d,
            (start_parameter, end_parameter),
            surface,
            &[],
            None,
        )?;
        let start_uv =
            super::super::pcurve_compute::project_point_on_surface(start_3d, surface, &[], None)?;
        let end_uv =
            super::super::pcurve_compute::project_point_on_surface(end_3d, surface, &[], None)?;
        arcs.push(OrientedPCurveEdge {
            trim: Some((start_parameter, end_parameter)),
            curve_3d: curve,
            pcurve,
            start_uv,
            end_uv,
            start_3d,
            end_3d,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        });
    }
    if arcs.len() < 2 {
        return Ok(None);
    }
    Ok(Some(arcs))
}

/// Normal of the source hemisphere's equatorial boundary, following its wire
/// traversal.  For a correctly oriented sphere face this points into the
/// represented hemisphere and defines an orientation-preserving orthographic
/// chart for every sub-patch of that face.
fn sphere_boundary_normal(edges: &[OrientedPCurveEdge]) -> Option<remus_math::vec::Vec3> {
    use remus_math::vec::Vec3;

    if edges.len() < 3 {
        return None;
    }
    let mut normal = Vec3::new(0.0, 0.0, 0.0);
    for index in 0..edges.len() {
        let a = edges[index].start_3d;
        let b = edges[(index + 1) % edges.len()].start_3d;
        normal += Vec3::new(
            (a.y() - b.y()) * (a.z() + b.z()),
            (a.z() - b.z()) * (a.x() + b.x()),
            (a.x() - b.x()) * (a.y() + b.y()),
        );
    }
    normal.normalize().ok()
}

/// A reversed cavity wall can retain only an arc of its equator.
/// Its traversal gives the oriented hemisphere normal even when the
/// opening leaves too few vertices for a polygon normal. Use this chart
/// only for a section lying strictly inside that hemisphere.
fn cavity_chart_normal(
    surface: &FaceSurface,
    edges: &[OrientedPCurveEdge],
    section: &EdgeCurve,
    tol: f64,
) -> Option<remus_math::vec::Vec3> {
    let (FaceSurface::Sphere(sphere), EdgeCurve::Circle(circle)) = (surface, section) else {
        return None;
    };
    let mut axis = None;
    for edge in edges {
        let EdgeCurve::Circle(c) = &edge.curve_3d else {
            return None;
        };
        if (c.center() - sphere.center()).length() <= tol
            && (c.radius() - sphere.radius()).abs() <= tol
        {
            if axis.is_some() {
                return None;
            }
            let (a, b) = edge.traversal_domain();
            axis = Some(c.u_axis().cross(c.v_axis()) * (b - a).signum());
        }
    }
    let n = axis?;
    ((circle.center() - sphere.center()).dot(n)
        > circle.radius() * circle.normal().cross(n).length() + tol)
        .then_some(n)
}

/// Twice the signed area of a loop after orthographic projection onto `normal`.
///
/// Circle integrals are analytic; marched NURBS spans use Gaussian quadrature.
/// A positive result is the sphere's outward boundary winding in the source
/// hemisphere chart, independent of the section's topological subdivision.
fn sphere_loop_projected_area(
    edges: &[OrientedPCurveEdge],
    normal: remus_math::vec::Vec3,
) -> Option<f64> {
    use remus_math::vec::{Point3, Vec3};

    let origin = Point3::new(0.0, 0.0, 0.0);
    let mut integral = Vec3::new(0.0, 0.0, 0.0);
    for edge in edges {
        match &edge.curve_3d {
            EdgeCurve::Circle(circle) => {
                let (start, end) = edge.traversal_domain();
                let zero_span =
                    (end - start).abs() <= f64::EPSILON * start.abs().max(end.abs()).max(1.0);
                if !start.is_finite() || !end.is_finite() || zero_span {
                    return None;
                }
                let (start_sin, start_cos) = start.sin_cos();
                let (end_sin, end_cos) = end.sin_cos();
                let u = circle.u_axis() * circle.radius();
                let v = circle.v_axis() * circle.radius();
                let endpoint_delta = u * (end_cos - start_cos) + v * (end_sin - start_sin);
                integral +=
                    (circle.center() - origin).cross(endpoint_delta) + u.cross(v) * (end - start);
            }
            EdgeCurve::Line => {
                integral += (edge.start_3d - origin).cross(edge.end_3d - origin);
            }
            EdgeCurve::NurbsCurve(curve) => {
                // The sign determines which arrangement cells survive. Integrate
                // on knot spans so a marched seam is not discarded merely for
                // lacking an analytic circle carrier.
                let (start, end) = edge.traversal_domain();
                let lo = start.min(end);
                let hi = start.max(end);
                let sign = (end - start).signum();
                for span in curve.knots().windows(2) {
                    let a = span[0].max(lo);
                    let b = span[1].min(hi);
                    if b <= a {
                        continue;
                    }
                    let half = (b - a) * 0.5;
                    let mid = f64::midpoint(a, b);
                    for point in remus_math::quadrature::gauss_legendre_points(8) {
                        let parameter = half.mul_add(point.x, mid);
                        let derivatives = curve.derivatives(parameter, 1);
                        integral += derivatives[0].cross(derivatives[1]) * (sign * half * point.w);
                    }
                }
            }
            EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                return None;
            }
        }
    }
    let area = integral.dot(normal);
    area.is_finite().then_some(area)
}

/// Trace the faces of a planar half-edge arrangement in UV.
///
/// `soup` holds every undirected edge in both orientations. Each directed
/// half-edge belongs to exactly one face loop; the next half-edge in a face is
/// the first one counter-clockwise from the incoming edge's reverse at the
/// shared vertex (the standard DCEL face walk). Directions are read from each
/// pcurve so curved arcs that share a vertex with straight seam segments at the
/// same latitude are distinguished. Returns every traced loop (callers drop the
/// outer face / lunes by winding).
fn trace_region_loops(soup: &[OrientedPCurveEdge], tol: f64) -> Vec<Vec<OrientedPCurveEdge>> {
    use std::f64::consts::TAU;

    let q = |v: f64| -> i64 {
        #[allow(clippy::cast_possible_truncation)]
        let r = (v / tol).round() as i64;
        r
    };
    // u wraps; quantize u modulo 2π so seam-opposite endpoints share a key.
    let key = |p: remus_math::vec::Point2| -> (i64, i64) { (q(p.x().rem_euclid(TAU)), q(p.y())) };

    // Direction of a half-edge at one endpoint, from the pcurve's analytic
    // tangent (it already encodes the correct arc and bulge — avoiding the
    // shorter-arc ambiguity of half-circle 3D arcs and the straight-vs-curved
    // confusion at a shared latitude). A reversed half-edge reuses the forward
    // pcurve, so its logical start is the pcurve's domain end. `from_start=true`
    // returns the OUTGOING direction at the logical start; `false` the INCOMING
    // direction at the logical end (pointing back toward the start).
    let edge_dir = |e: &OrientedPCurveEdge, from_start: bool| -> f64 {
        use remus_math::curves2d::Curve2D;
        let (mut dx, dy) = if let Curve2D::Nurbs(nurbs) = &e.pcurve {
            let (t0, t1) = nurbs.domain();
            let (t_at, sign) = match (from_start, e.forward) {
                (true, true) => (t0, 1.0),
                (true, false) => (t1, -1.0),
                (false, true) => (t1, -1.0),
                (false, false) => (t0, 1.0),
            };
            let tan = nurbs.tangent(t_at);
            (tan.x() * sign, tan.y() * sign)
        } else if from_start {
            (e.end_uv.x() - e.start_uv.x(), e.end_uv.y() - e.start_uv.y())
        } else {
            (e.start_uv.x() - e.end_uv.x(), e.start_uv.y() - e.end_uv.y())
        };
        if dx.abs() > TAU * 0.5 {
            dx -= dx.signum() * TAU;
        }
        dy.atan2(dx).rem_euclid(TAU)
    };
    let out_dir = |e: &OrientedPCurveEdge| -> f64 { edge_dir(e, true) };
    let in_dir = |e: &OrientedPCurveEdge| -> f64 { edge_dir(e, false) };

    let mut outgoing: DetHashMap<(i64, i64), Vec<usize>> = DetHashMap::default();
    for (i, e) in soup.iter().enumerate() {
        outgoing.entry(key(e.start_uv)).or_default().push(i);
    }

    let mut used = vec![false; soup.len()];
    let mut loops: Vec<Vec<OrientedPCurveEdge>> = Vec::new();

    for start in 0..soup.len() {
        if used[start] {
            continue;
        }
        let mut loop_edges: Vec<OrientedPCurveEdge> = Vec::new();
        let mut cur = start;
        let mut closed = false;
        for _ in 0..=soup.len() {
            used[cur] = true;
            loop_edges.push(soup[cur].clone());
            let end_key = key(soup[cur].end_uv);
            if end_key == key(soup[start].start_uv) && loop_edges.len() >= 2 {
                closed = true;
                break;
            }
            let arrive_back = in_dir(&soup[cur]);
            let Some(cands) = outgoing.get(&end_key) else {
                break;
            };
            let mut best: Option<usize> = None;
            let mut best_score = f64::MAX;
            let mut fallback: Option<usize> = None;
            let mut fb_score = f64::MAX;
            for &c in cands {
                if used[c] {
                    continue;
                }
                let cd = out_dir(&soup[c]);
                // First edge counter-clockwise from the reverse of the arriving
                // edge (CCW-interior face walk).
                let ccw = (cd - arrive_back).rem_euclid(TAU);
                if ccw < fb_score {
                    fb_score = ccw;
                    fallback = Some(c);
                }
                if ccw < 1e-4 || (TAU - ccw) < 1e-4 {
                    continue; // near-exact reverse (U-turn)
                }
                if ccw < best_score {
                    best_score = ccw;
                    best = Some(c);
                }
            }
            let Some(next) = best.or(fallback) else {
                break;
            };
            cur = next;
        }
        if closed && loop_edges.len() >= 2 {
            loops.push(loop_edges);
        }
    }
    loops
}

/// UV point on an oriented half-edge at fraction `f` in [0,1] of its logical
/// start→end. A reversed half-edge reuses the forward pcurve, so its start is
/// the pcurve's domain end; curved (NURBS) pcurves are sampled over their own
/// domain (which is not generally [0,1]).
fn sample_half_edge_uv(e: &OrientedPCurveEdge, f: f64) -> remus_math::vec::Point2 {
    use remus_math::curves2d::Curve2D;
    use remus_math::vec::Point2;
    match &e.pcurve {
        Curve2D::Nurbs(nurbs) => {
            let (t0, t1) = nurbs.domain();
            let p = if e.forward {
                t0 + (t1 - t0) * f
            } else {
                t1 - (t1 - t0) * f
            };
            nurbs.evaluate(p)
        }
        _ => Point2::new(
            e.start_uv.x() + (e.end_uv.x() - e.start_uv.x()) * f,
            e.start_uv.y() + (e.end_uv.y() - e.start_uv.y()) * f,
        ),
    }
}

/// Polyline (UV) approximation of a loop, sampling curved edges.
fn loop_polyline(loop_edges: &[OrientedPCurveEdge]) -> Vec<remus_math::vec::Point2> {
    let mut poly = Vec::new();
    for e in loop_edges {
        let n = if matches!(e.curve_3d, EdgeCurve::Line) {
            1
        } else {
            16
        };
        for k in 0..n {
            #[allow(clippy::cast_precision_loss)]
            let f = k as f64 / f64::from(n);
            poly.push(sample_half_edge_uv(e, f));
        }
    }
    poly
}

/// Reverse a loop's orientation (a hole is traversed opposite to the containing
/// region's outer wire).
fn reverse_loop(loop_edges: &[OrientedPCurveEdge]) -> Vec<OrientedPCurveEdge> {
    loop_edges
        .iter()
        .rev()
        .map(|e| OrientedPCurveEdge {
            curve_3d: e.curve_3d.clone(),
            trim: e.trim,
            pcurve: e.pcurve.clone(),
            start_uv: e.end_uv,
            end_uv: e.start_uv,
            start_3d: e.end_3d,
            end_3d: e.start_3d,
            forward: !e.forward,
            source_edge_idx: e.source_edge_idx,
            pave_block_id: e.pave_block_id,
            source_topo_edge: None,
        })
        .collect()
}

/// Orient one transient edge from `start` to `end` without changing its
/// carried curve interval.
fn orient_edge_between(
    edge: &OrientedPCurveEdge,
    start: Point3,
    end: Point3,
    close_tol: f64,
) -> Option<OrientedPCurveEdge> {
    let direct =
        (edge.start_3d - start).length() < close_tol && (edge.end_3d - end).length() < close_tol;
    if direct {
        return Some(edge.clone());
    }
    let reverse =
        (edge.end_3d - start).length() < close_tol && (edge.start_3d - end).length() < close_tol;
    reverse.then(|| OrientedPCurveEdge {
        curve_3d: edge.curve_3d.clone(),
        trim: edge.trim,
        pcurve: edge.pcurve.clone(),
        start_uv: edge.end_uv,
        end_uv: edge.start_uv,
        start_3d: edge.end_3d,
        end_3d: edge.start_3d,
        forward: !edge.forward,
        source_edge_idx: edge.source_edge_idx,
        pave_block_id: edge.pave_block_id,
        source_topo_edge: None,
    })
}

/// Chain an unbranched set of transient edges into one open path.
fn chain_open_path(
    mut pool: Vec<OrientedPCurveEdge>,
    close_tol: f64,
) -> Option<Vec<OrientedPCurveEdge>> {
    if pool.is_empty() {
        return None;
    }

    let mut vertices: Vec<(Point3, usize)> = Vec::new();
    for edge in &pool {
        for point in [edge.start_3d, edge.end_3d] {
            if let Some((_, degree)) = vertices
                .iter_mut()
                .find(|(existing, _)| (*existing - point).length() < close_tol)
            {
                *degree += 1;
            } else {
                vertices.push((point, 1));
            }
        }
    }
    if vertices.iter().filter(|(_, degree)| *degree == 1).count() != 2
        || vertices.iter().any(|(_, degree)| *degree > 2)
    {
        return None;
    }
    let start = vertices.iter().find(|(_, degree)| *degree == 1)?.0;
    let first_index = pool.iter().position(|edge| {
        (edge.start_3d - start).length() < close_tol || (edge.end_3d - start).length() < close_tol
    })?;
    let first = pool.remove(first_index);
    let first_end = if (first.start_3d - start).length() < close_tol {
        first.end_3d
    } else {
        first.start_3d
    };
    let mut chain = vec![orient_edge_between(&first, start, first_end, close_tol)?];

    while !pool.is_empty() {
        let current = chain.last()?.end_3d;
        let candidates: Vec<_> = pool
            .iter()
            .enumerate()
            .filter(|(_, edge)| {
                (edge.start_3d - current).length() < close_tol
                    || (edge.end_3d - current).length() < close_tol
            })
            .map(|(index, _)| index)
            .collect();
        if candidates.len() != 1 {
            return None;
        }
        let next = pool.remove(candidates[0]);
        let next_end = if (next.start_3d - current).length() < close_tol {
            next.end_3d
        } else {
            next.start_3d
        };
        chain.push(orient_edge_between(&next, current, next_end, close_tol)?);
    }

    ((chain.last()?.end_3d - start).length() >= close_tol).then_some(chain)
}

/// A 3D interior sample on the in-solid collar patch, for classification.
///
/// When the face has a latitude cap, the sample is a point on the cap's
/// latitude nudged toward the equator so it lands on the collar surface (not in
/// the removed cap). The nudge stops halfway to the first wall arc on the
/// sample's meridian, so a wall close under the lid (B65) cannot push the
/// sample beyond it into a wall cap: the sample is provably inside the walls
/// (|x| < a, |y| < a) by monotonicity of the meridian from the lid (inside)
/// to the wall (on the boundary). Otherwise the patch reaches the pole, so use
/// a near-pole point on the hemisphere the open arcs bulge toward.
fn patch_interior_point(
    surface: &FaceSurface,
    hole_loops: &[Vec<OrientedPCurveEdge>],
    open_sections: &[OrientedPCurveEdge],
) -> Point3 {
    use remus_math::vec::Vec3;
    let FaceSurface::Sphere(sphere) = surface else {
        return Point3::new(0.0, 0.0, 0.0);
    };

    if let Some(cap) = hole_loops.first().and_then(|h| h.first()) {
        let (u_cap, v_cap) = sphere.project_point(cap.start_3d);
        if let Some(pt) = collar_sample_bounded_by_walls(sphere, u_cap, v_cap, open_sections) {
            return pt;
        }
        let v_sample = v_cap - v_cap.signum() * (v_cap.abs() * 0.25 + 0.05);
        return sphere.evaluate(u_cap, v_sample);
    }

    // No cap: aim toward the pole the open arcs bulge to.
    let mut dir = Vec3::new(0.0, 0.0, 0.0);
    for e in open_sections {
        let mid = super::super::pcurve_compute::evaluate_edge_at_t(
            &e.curve_3d,
            e.start_3d,
            e.end_3d,
            e.traversal_domain(),
            0.5,
        );
        if let Ok(d) = (mid - sphere.center()).normalize() {
            dir += d;
        }
    }
    match dir.normalize() {
        Ok(d) => sphere.center() + d * sphere.radius(),
        Err(_) => sphere.center() + Vec3::new(0.0, 0.0, sphere.radius()),
    }
}

/// Collar sample stopped halfway to the first wall arc on its meridian.
///
/// The lid's latitude circle has radius `ρ_c < a` (inside the walls), so the
/// lid point itself is inside. Moving along the meridian `u_cap` toward the
/// equator, `|x| = r·cos(v)·|cos(u)|` and `|y| = r·cos(v)·|sin(u)|` grow
/// monotonically (cos falls on `[0, π/2]`). The first wall hit is at
/// `cos(v) = a/(r·|cos(u)|)` (x-walls) or `a/(r·|sin(u)|)` (y-walls); the
/// halfway latitude is strictly between the lid (inside) and the wall (on
/// the boundary), hence strictly inside both walls and strictly below the
/// lid. Returns `None` when no wall circle is recognised (non-box tool) or
/// the meridian misses every wall (diagonal, equator still inside) so the
/// caller keeps the legacy nudge, which the same monotonicity then keeps
/// inside.
fn collar_sample_bounded_by_walls(
    sphere: &remus_math::surfaces::SphericalSurface,
    u_cap: f64,
    v_cap: f64,
    open_sections: &[OrientedPCurveEdge],
) -> Option<Point3> {
    use remus_topology::edge::EdgeCurve;

    if !v_cap.is_finite() || v_cap.abs() < 1e-12 {
        return None;
    }
    // Box half-width from the wall circles (centres on the axes, normals
    // horizontal). All four walls share one `a`; take the median for
    // robustness against a single misbuilt section.
    let mut half_widths = Vec::new();
    for section in open_sections {
        let EdgeCurve::Circle(circle) = &section.curve_3d else {
            continue;
        };
        let normal = circle.normal();
        if normal.z().abs() > 0.5 {
            continue;
        }
        let center = circle.center();
        if normal.x().abs() >= normal.y().abs() {
            half_widths.push(center.x().abs());
        } else {
            half_widths.push(center.y().abs());
        }
    }
    if half_widths.is_empty() {
        return None;
    }
    half_widths.compact_sort_by(f64::total_cmp);
    let a = half_widths[half_widths.len() / 2];
    let r = sphere.radius();
    if !(a.is_finite() && r.is_finite() && a > 0.0 && r > 0.0 && a < r) {
        return None;
    }
    // Lid must start inside the walls, else the arrangement itself is not
    // the lidded-box collar (lid circle escapes the walls).
    let lid = sphere.evaluate(u_cap, v_cap);
    if lid.x().abs() >= a || lid.y().abs() >= a {
        return None;
    }
    let sign = v_cap.signum();
    let cu = u_cap.cos().abs();
    let su = u_cap.sin().abs();
    let mut wall_vs: Vec<f64> = Vec::new();
    if cu > 1e-12 {
        let cos_v = a / (r * cu);
        if cos_v <= 1.0 && cos_v > 0.0 {
            let v_wall = sign * cos_v.acos();
            if sign > 0.0 && v_wall >= 0.0 && v_wall < v_cap
                || sign < 0.0 && v_wall <= 0.0 && v_wall > v_cap
            {
                wall_vs.push(v_wall);
            }
        }
    }
    if su > 1e-12 {
        let cos_v = a / (r * su);
        if cos_v <= 1.0 && cos_v > 0.0 {
            let v_wall = sign * cos_v.acos();
            if sign > 0.0 && v_wall >= 0.0 && v_wall < v_cap
                || sign < 0.0 && v_wall <= 0.0 && v_wall > v_cap
            {
                wall_vs.push(v_wall);
            }
        }
    }
    let &v_wall = (if sign > 0.0 {
        wall_vs.iter().max_by(|a, b| a.total_cmp(b))
    } else {
        wall_vs.iter().min_by(|a, b| a.total_cmp(b))
    })?;
    let v_sample = 0.5 * (v_cap + v_wall);
    let pt = sphere.evaluate(u_cap, v_sample);
    // Demonstrated containment: strictly inside both walls (with margin) and
    // strictly between the lid and the wall on the same meridian, hence on
    // the collar rather than in the cap or beyond a wall.
    let margin = 1e-9 * r.max(a).max(1.0);
    if pt.x().abs() < a - margin
        && pt.y().abs() < a - margin
        && (sign > 0.0 && v_sample < v_cap && v_sample > v_wall
            || sign < 0.0 && v_sample > v_cap && v_sample < v_wall)
    {
        Some(pt)
    } else {
        None
    }
}

/// Greedily chain edges into one closed loop by matching 3D endpoints,
/// reversing edges as needed. Returns `None` when the edges are
/// disconnected, leave leftovers, or do not close.
fn chain_closed_loop(
    mut pool: Vec<OrientedPCurveEdge>,
    close_tol: f64,
) -> Option<Vec<OrientedPCurveEdge>> {
    if pool.is_empty() {
        return None;
    }
    let mut chain = vec![pool.remove(0)];
    while !pool.is_empty() {
        let cur_end = chain.last()?.end_3d;
        if let Some(pos) = pool
            .iter()
            .position(|e| (e.start_3d - cur_end).length() < close_tol)
        {
            chain.push(pool.remove(pos));
        } else if let Some(pos) = pool
            .iter()
            .position(|e| (e.end_3d - cur_end).length() < close_tol)
        {
            let mut e = pool.remove(pos);
            std::mem::swap(&mut e.start_uv, &mut e.end_uv);
            std::mem::swap(&mut e.start_3d, &mut e.end_3d);
            e.forward = !e.forward;
            chain.push(e);
        } else {
            return None;
        }
    }
    let gap = (chain.last()?.end_3d - chain.first()?.start_3d).length();
    if gap > close_tol { None } else { Some(chain) }
}

mod circular_rim_coverage {
    use super::{OrientedPCurveEdge, Point3};
    use remus_math::vec::Vec3;
    use remus_topology::edge::EdgeCurve;

    #[derive(Debug, Clone, Copy)]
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
        pub(super) fn div_positive(self, divisor: f64) -> Self {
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

    /// Reduce by an outward enclosure of π/2, then use degree39/38
    /// Taylor series on |x|<=1. The omitted terms are below2e-48;
    ///1e-30 encloses both remainders. Quadrant reduction avoids cancellation
    /// nearπ, including at large model scales with fixed absolute tolerances.
    pub(super) fn sin_cos(parameter: f64) -> Option<(I, I)> {
        use std::f64::consts::{FRAC_PI_2, PI};
        if !parameter.is_finite() || parameter.abs() > 64.0 * PI {
            return None;
        }
        let turns = (parameter / FRAC_PI_2).round();
        let x = I::point(parameter).sub(
            I {
                lo: FRAC_PI_2.next_down(),
                hi: FRAC_PI_2.next_up(),
            }
            .mul(I::point(turns)),
        );
        if !x.finite() || x.abs().hi > 1.0 {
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
            lo: -1e-30,
            hi: 1e-30,
        };
        let sine = sine.add(remainder);
        let cosine = cosine.add(remainder);
        let quadrant = turns.rem_euclid(4.0);
        let result = if quadrant < 0.5 {
            (sine, cosine)
        } else if quadrant < 1.5 {
            (cosine, sine.neg())
        } else if quadrant < 2.5 {
            (sine.neg(), cosine.neg())
        } else {
            (cosine.neg(), sine)
        };
        (result.0.finite() && result.1.finite()).then_some(result)
    }

    fn native_point(circle: &remus_math::curves::Circle3D, parameter: f64) -> Option<V> {
        let (sine, cosine) = sin_cos(parameter)?;
        let radial = add(
            scale(vector(circle.u_axis()), cosine),
            scale(vector(circle.v_axis()), sine),
        );
        Some(add(
            circle.center().0.map(I::point),
            scale(radial, I::point(circle.radius())),
        ))
    }

    fn endpoint_authority(edge: &OrientedPCurveEdge, budget: f64) -> Option<()> {
        let EdgeCurve::Circle(circle) = &edge.curve_3d else {
            return None;
        };
        edge.trim?;
        let (from, to) = edge.traversal_domain();
        if ![from, to].into_iter().all(f64::is_finite)
            || (to - from).abs() <= 1e-12
            || (to - from).abs() > std::f64::consts::TAU.next_up()
        {
            return None;
        }
        for (parameter, anchor) in [(from, edge.start_3d), (to, edge.end_3d)] {
            if norm1(sub(
                native_point(circle, parameter)?,
                anchor.0.map(I::point),
            ))
            .hi > budget
            {
                return None;
            }
        }
        Some(())
    }

    /// A positive-weight NURBS lies in its complete control hull throughout
    /// its valid native domain. Strict separation of that hull and both
    /// authoritative anchors from the rim plane proves that no native span
    /// can cover a circular rim segment. Crossing or touching hulls decline.
    fn nurbs_misses_rim_plane(
        arc: &OrientedPCurveEdge,
        segment: &OrientedPCurveEdge,
        tolerance: f64,
    ) -> Option<bool> {
        let (EdgeCurve::NurbsCurve(curve), EdgeCurve::Circle(circle)) =
            (&arc.curve_3d, &segment.curve_3d)
        else {
            return None;
        };
        if !tolerance.is_finite()
            || tolerance <= 0.0
            || !circle.radius().is_finite()
            || circle.radius() <= 0.0
        {
            return None;
        }
        let u = vector(circle.u_axis());
        let v = vector(circle.v_axis());
        let gram = dot(u, u)
            .sub(I::point(1.0))
            .abs()
            .add(dot(v, v).sub(I::point(1.0)).abs())
            .add(dot(u, v).abs());
        if !gram.finite()
            || gram.hi > 1e-12
            || gram.mul(I::point(circle.radius())).hi > tolerance / 32.0
        {
            return None;
        }
        endpoint_authority(segment, tolerance / 32.0)?;
        let controls = curve.control_points();
        let knots = curve.knots();
        let degree = curve.degree();
        if degree == 0
            || degree >= controls.len()
            || knots.len() != controls.len().checked_add(degree)?.checked_add(1)?
            || curve.weights().len() != controls.len()
            || curve
                .weights()
                .iter()
                .any(|weight| !weight.is_finite() || *weight <= 0.0)
            || knots.iter().any(|knot| !knot.is_finite())
            || knots.windows(2).any(|pair| pair[0] > pair[1])
        {
            return None;
        }
        let domain = (knots[degree], knots[controls.len()]);
        let (from, to) = arc.traversal_domain();
        if !from.is_finite()
            || !to.is_finite()
            || from.min(to) >= from.max(to)
            || domain.0 >= domain.1
            || from.min(to) < domain.0
            || from.max(to) > domain.1
        {
            return None;
        }
        let normal = cross(u, v);
        // The whole native Circle is in this plane. The existing tolerance
        // also covers the reserved native-to-anchor connector band of its rim.
        let margin = I::point(tolerance).mul(norm1(normal));
        if !margin.finite() {
            return None;
        }
        let mut above = true;
        let mut below = true;
        for point in controls.iter().copied().chain([arc.start_3d, arc.end_3d]) {
            let height = dot(difference(point, circle.center()), normal);
            if !height.finite() {
                return None;
            }
            above &= height.lo > margin.hi;
            below &= height.hi < -margin.hi;
        }
        (above || below).then_some(false)
    }

    /// Bound a complete native Circle span against the actual rim plane.
    /// Enclosing intervals use the global derivative bound |h'|<=r(|n·u|+
    /// |n·v|), so their midpoint evaluations never stand in for whole arcs.
    /// Any uncertain interval or endpoint/connector declines this proof.
    fn circle_span_misses_rim_plane(
        arc: &OrientedPCurveEdge,
        segment: &OrientedPCurveEdge,
        tolerance: f64,
    ) -> Option<bool> {
        let (EdgeCurve::Circle(a), EdgeCurve::Circle(b)) = (&arc.curve_3d, &segment.curve_3d)
        else {
            return None;
        };
        let normal = cross(vector(b.u_axis()), vector(b.v_axis()));
        let margin = I::point(tolerance).mul(norm1(normal));
        let heights =
            [arc.start_3d, arc.end_3d].map(|point| dot(difference(point, b.center()), normal));
        if !margin.finite() || heights.iter().any(|height| !height.finite()) {
            return None;
        }
        let above = heights.iter().all(|height| height.lo > margin.hi);
        let below = heights.iter().all(|height| height.hi < -margin.hi);
        if !above && !below {
            return None;
        }
        endpoint_authority(arc, tolerance / 32.0)?;
        endpoint_authority(segment, tolerance / 32.0)?;
        let offset = dot(difference(a.center(), b.center()), normal);
        let u = dot(vector(a.u_axis()), normal);
        let v = dot(vector(a.v_axis()), normal);
        let radius = I::point(a.radius());
        let slope = radius.mul(u.abs().add(v.abs()));
        if !offset.finite() || !slope.finite() {
            return None;
        }
        let (from, to) = arc.traversal_domain();
        let (lo, hi) = (from.min(to), from.max(to));
        // The actual floating partition points need only be ordered and cover
        // [lo,hi]. Reusing each shared cut leaves no contraction/roundoff gaps.
        let cuts: [f64; 9] = std::array::from_fn(|index| {
            if index == 8 {
                hi
            } else {
                ((hi - lo) / 8.0).mul_add(index as f64, lo)
            }
        });
        if cuts.iter().any(|cut| !cut.is_finite()) || cuts.windows(2).any(|pair| pair[0] > pair[1])
        {
            return None;
        }
        for endpoints in cuts.windows(2) {
            let mid = f64::midpoint(endpoints[0], endpoints[1]);
            let (sine, cosine) = sin_cos(mid)?;
            let center = offset.add(radius.mul(u.mul(cosine).add(v.mul(sine))));
            let distance = I {
                lo: endpoints[0],
                hi: endpoints[1],
            }
            .sub(I::point(mid))
            .abs();
            let variation = slope.mul(distance);
            let height = center.add(I {
                lo: -variation.hi,
                hi: variation.hi,
            });
            if !height.finite()
                || if above {
                    height.lo <= margin.hi
                } else {
                    height.hi >= -margin.hi
                }
            {
                return None;
            }
        }
        Some(false)
    }

    /// Whole native-interval coverage after a qualified circle-frame mapping.
    /// Unsupported/ambiguous overlap is explicit; arbitrary major arcs never
    /// reduce to an endpoint-membership guess.
    #[allow(clippy::too_many_lines)]
    pub(super) fn covers(
        arc: &OrientedPCurveEdge,
        segment: &OrientedPCurveEdge,
        tolerance: f64,
    ) -> Option<bool> {
        use std::f64::consts::TAU;
        if matches!(arc.curve_3d, EdgeCurve::NurbsCurve(_)) {
            return nurbs_misses_rim_plane(arc, segment, tolerance);
        }
        let (EdgeCurve::Circle(a), EdgeCurve::Circle(b)) = (&arc.curve_3d, &segment.curve_3d)
        else {
            return None;
        };
        if !tolerance.is_finite()
            || tolerance <= 0.0
            || !a.radius().is_finite()
            || !b.radius().is_finite()
            || a.radius() <= 0.0
            || b.radius() <= 0.0
        {
            return None;
        }
        let budget = tolerance / 32.0;
        let au = vector(a.u_axis());
        let av = vector(a.v_axis());
        let bu = vector(b.u_axis());
        let bv = vector(b.v_axis());
        for (u, v, radius) in [(au, av, a.radius()), (bu, bv, b.radius())] {
            let gram = dot(u, u)
                .sub(I::point(1.0))
                .abs()
                .add(dot(v, v).sub(I::point(1.0)).abs())
                .add(dot(u, v).abs());
            if !gram.finite() || gram.hi > 1e-12 || gram.hi * radius > budget {
                return None;
            }
        }
        let alignment = dot(cross(au, av), cross(bu, bv));
        if !alignment.finite() {
            return None;
        }
        if alignment.abs().hi < 0.5 {
            return Some(false);
        }
        if let Some(misses) = circle_span_misses_rim_plane(arc, segment, tolerance) {
            return Some(misses);
        }
        let direction = if alignment.lo > 0.5 {
            1.0
        } else if alignment.hi < -0.5 {
            -1.0
        } else {
            return None;
        };
        endpoint_authority(arc, budget)?;
        endpoint_authority(segment, budget)?;
        // atan2 supplies a frame-phase witness only. The complete mapped
        // carrier, not that transcendental locator, establishes authority.
        let x = a.u_axis().dot(b.u_axis());
        let y = a.v_axis().dot(b.u_axis());
        let phase = y.atan2(x);
        let (sine, cosine) = sin_cos(phase)?;
        let mapped_u = add(scale(au, cosine), scale(av, sine));
        let mapped_v = scale(
            add(scale(au, sine.neg()), scale(av, cosine)),
            I::point(direction),
        );
        let center_error = norm1(difference(b.center(), a.center()));
        let radius_error = I::point(b.radius()).sub(I::point(a.radius())).abs();
        let frame_error = norm1(sub(bu, mapped_u))
            .add(norm1(sub(bv, mapped_v)))
            .mul(I::point(b.radius()));
        let carrier_error = center_error
            .add(radius_error.mul(norm1(mapped_u).add(norm1(mapped_v))))
            .add(frame_error);
        if !carrier_error.finite() || carrier_error.hi > budget {
            return None;
        }
        let radius = a.radius().min(b.radius());
        // Chord-to-angle uncertainty is bounded by2e for e<1/4. The
        // remaining interval containment band is a reserved physical fraction
        // of the unchanged operation tolerance, not a global angular epsilon.
        let phase_error = carrier_error.div_positive(radius).mul(I::point(2.0)).hi;
        if !phase_error.is_finite() || phase_error > 0.25 {
            return None;
        }
        let phase = I {
            lo: (phase - phase_error).next_down(),
            hi: (phase + phase_error).next_up(),
        };
        let (a0, a1) = arc.traversal_domain();
        let (b0, b1) = segment.traversal_domain();
        let a_lo = a0.min(a1);
        let a_hi = a0.max(a1);
        if (a_hi - a_lo).to_bits() == TAU.to_bits() {
            // A rounded span identity alone is insufficient. Enclose the
            // true complete-turn discrepancy in physical units and require
            // the authoritative native endpoints to close within that budget.
            let true_turn = I {
                lo: TAU.next_down(),
                hi: TAU.next_up(),
            };
            let turn_error = I::point(a_hi)
                .sub(I::point(a_lo))
                .sub(true_turn)
                .abs()
                .mul(I::point(a.radius()));
            let closure = norm1(difference(arc.start_3d, arc.end_3d));
            return (turn_error.finite()
                && turn_error.hi <= budget
                && closure.finite()
                && closure.hi <= budget)
                .then_some(true);
        }
        let (b0, b1) = (direction * b0, direction * b1);
        let b_lo = b0.min(b1);
        let b_hi = b0.max(b1);
        let allowance = I::point(tolerance)
            .div_positive(a.radius().max(b.radius()))
            .mul(I::point(0.25))
            .lo;
        let low_limit = I::point(a_lo).sub(I::point(allowance));
        let high_limit = I::point(a_hi).add(I::point(allowance));
        let mut unresolved = false;
        for turn in -66..=66 {
            let periodic = I {
                lo: TAU.next_down(),
                hi: TAU.next_up(),
            }
            .mul(I::point(f64::from(turn)));
            let mapped_lo = phase.add(I::point(b_lo)).add(periodic);
            let mapped_hi = phase.add(I::point(b_hi)).add(periodic);
            if mapped_lo.lo >= low_limit.hi && mapped_hi.hi <= high_limit.lo {
                return Some(true);
            }
            if !(mapped_lo.hi < low_limit.lo || mapped_hi.lo > high_limit.hi) {
                unresolved = true;
            }
        }
        if unresolved { None } else { Some(false) }
    }
}

/// Whether a straight boundary segment lies along (is a chord of) the
/// arc: both endpoints on the arc's circle, within the arc's angular span.
fn arc_covers_segment(arc: &OrientedPCurveEdge, segment: &OrientedPCurveEdge, tol: f64) -> bool {
    use remus_topology::edge::EdgeCurve;
    let EdgeCurve::Circle(c) = &arc.curve_3d else {
        return false;
    };
    if !matches!(segment.curve_3d, EdgeCurve::Line) {
        return false;
    }
    let on_circle = |p: Point3| -> bool {
        let r = p - c.center();
        let axial = c.normal().dot(r);
        let radial = (r - c.normal() * axial).length();
        axial.abs() < tol * 100.0 && (radial - c.radius()).abs() < tol * 100.0
    };
    if !on_circle(segment.start_3d) || !on_circle(segment.end_3d) {
        return false;
    }
    // The arc's traversal direction comes from `forward` relative to the
    // circle's native (CCW) parameterization — not from the endpoint angles
    // alone, which are direction-ambiguous. Measuring membership as the
    // forward-progress delta from the start handles spans across the full
    // (0, 2pi) range, including arcs longer than pi (a 270° arc no longer
    // collapses to its complementary 90° short arc).
    let tau = std::f64::consts::TAU;
    let t0 = c.project(arc.start_3d);
    // Forward progress (always in [0, 2pi)) of `p` from the arc start in the
    // arc's traversal direction.
    let progress = |p: Point3| -> f64 {
        let delta = c.project(p) - t0;
        if arc.forward {
            delta.rem_euclid(tau)
        } else {
            (-delta).rem_euclid(tau)
        }
    };
    let span = progress(arc.end_3d);
    let eps = 1e-6;
    let within = |p: Point3| -> bool {
        let d = progress(p);
        // A point at the arc start wraps to ~2pi under rem_euclid; treat it
        // as 0 so segment endpoints coincident with the start still match.
        let d = if d > tau - eps { 0.0 } else { d };
        d <= span + eps
    };
    within(segment.start_3d) && within(segment.end_3d)
}

/// Interior point for a loop on a sphere face: the spherical centroid of
/// the loop edges' midpoints, projected back onto the sphere. `None` for
/// non-sphere surfaces (callers fall back to UV-based interior sampling).
fn sphere_loop_interior(surface: &FaceSurface, edges: &[OrientedPCurveEdge]) -> Option<Point3> {
    use remus_math::vec::Vec3;
    if edges
        .iter()
        .any(|edge| matches!(edge.curve_3d, EdgeCurve::NurbsCurve(_)))
    {
        return sphere_closed_loop_interior(surface, edges);
    }
    let FaceSurface::Sphere(s) = surface else {
        return None;
    };
    let center = s.center();
    let mut dir = Vec3::new(0.0, 0.0, 0.0);
    for e in edges {
        let mid = super::super::pcurve_compute::evaluate_edge_at_t(
            &e.curve_3d,
            e.start_3d,
            e.end_3d,
            e.traversal_domain(),
            0.5,
        );
        if let Ok(d) = (mid - center).normalize() {
            dir += d;
        }
    }
    let d = dir.normalize().ok()?;
    Some(center + d * s.radius())
}

/// Interior point of a contractible closed loop on a sphere.
///
/// The average boundary direction places the chart pole away from the cap.
/// Choosing a contained point in that chart also handles concave caps, where
/// projecting the average direction alone can leave the bounded region.
pub(super) fn sphere_closed_loop_interior(
    surface: &FaceSurface,
    edges: &[OrientedPCurveEdge],
) -> Option<Point3> {
    use remus_math::vec::Vec3;

    let FaceSurface::Sphere(sphere) = surface else {
        return None;
    };
    if edges.is_empty() {
        return None;
    }

    let mut direction = Vec3::new(0.0, 0.0, 0.0);
    let mut samples = Vec::new();
    for edge in edges {
        for sample in 0..32 {
            let fraction = (f64::from(sample) + 0.5) / 32.0;
            let point = super::super::pcurve_compute::evaluate_edge_at_t(
                &edge.curve_3d,
                edge.start_3d,
                edge.end_3d,
                edge.traversal_domain(),
                fraction,
            );
            let radial = (point - sphere.center()).normalize().ok()?;
            direction += radial;
            samples.push(radial);
        }
    }
    let direction = direction.normalize().ok()?;
    // Longitude charts fold around the pole. A stereographic chart preserves
    // this loop's interior, including concave caps whose average lies outside.
    let frame = PlaneFrame::from_normal_and_point(direction, sphere.center());
    let mut polygon = Vec::with_capacity(samples.len());
    for sample in samples {
        let denominator = 1.0 + sample.dot(direction);
        if denominator <= 1e-12 {
            return None;
        }
        polygon.push(frame.project(sphere.center() + sample * (1.0 / denominator)));
    }
    let point = super::super::classify_2d::sample_interior_point(&polygon);
    if !super::super::classify_2d::point_in_polygon_2d(point, &polygon) {
        return None;
    }
    let radial_squared = point.x() * point.x() + point.y() * point.y();
    let planar = frame.evaluate(point.x(), point.y()) - sphere.center();
    let radial =
        (planar * 2.0 + direction * (1.0 - radial_squared)) * (1.0 / (1.0 + radial_squared));
    Some(sphere.center() + radial * sphere.radius())
}

/// Interior point on the torus sub-face that one closed section loop bounds
/// (a box top crossing a handle's tube: the dipped part of the tube).
///
/// The loop's 3D centroid is no probe here: a plane section's centroid lies
/// on the cutting plane, on the other solid's boundary and off the torus, so
/// the disc would be classified by a point that is on neither (the handle
/// dipping into a lid kept its sunken piece). Instead the loop is lifted into
/// the torus's `(u, v)` chart continuously, each sample within half a period
/// of the one before, and the probe is the chart point inside it farthest in
/// space from the loop. A loop whose lift does not close winds round a period
/// and bounds no disc: `None`.
fn torus_closed_loop_interior(
    surface: &FaceSurface,
    edges: &[OrientedPCurveEdge],
) -> Option<Point3> {
    use std::f64::consts::{PI, TAU};
    const SAMPLES_PER_EDGE: u32 = 48;

    let FaceSurface::Torus(torus) = surface else {
        return None;
    };
    if edges.is_empty() {
        return None;
    }
    let wrap = |delta: f64| (delta + PI).rem_euclid(TAU) - PI;
    let mut points = Vec::new();
    let mut polygon: Vec<remus_math::vec::Point2> = Vec::new();
    for edge in edges {
        for sample in 0..SAMPLES_PER_EDGE {
            let fraction = f64::from(sample) / f64::from(SAMPLES_PER_EDGE);
            let point = super::super::pcurve_compute::evaluate_edge_at_t(
                &edge.curve_3d,
                edge.start_3d,
                edge.end_3d,
                edge.traversal_domain(),
                fraction,
            );
            let (u, v) = torus.project_point(point);
            let (u, v) = match polygon.last() {
                Some(prev) => (prev.x() + wrap(u - prev.x()), prev.y() + wrap(v - prev.y())),
                None => (u, v),
            };
            points.push(point);
            polygon.push(remus_math::vec::Point2::new(u, v));
        }
    }
    // The lift must come back to where it started: a loop round the tube or
    // round the axis ends a whole period away.
    let (first, last) = (*polygon.first()?, *polygon.last()?);
    let closing_u = last.x() + wrap(first.x() - last.x());
    let closing_v = last.y() + wrap(first.y() - last.y());
    if (closing_u - first.x()).abs() > PI || (closing_v - first.y()).abs() > PI {
        return None;
    }
    let (mut u_lo, mut u_hi, mut v_lo, mut v_hi) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for p in &polygon {
        u_lo = u_lo.min(p.x());
        u_hi = u_hi.max(p.x());
        v_lo = v_lo.min(p.y());
        v_hi = v_hi.max(p.y());
    }
    if !(u_hi - u_lo > 0.0 && v_hi - v_lo > 0.0) || u_hi - u_lo >= TAU || v_hi - v_lo >= TAU {
        return None;
    }
    let search = |n: u32| -> Option<Point3> {
        let mut best: Option<(f64, Point3)> = None;
        for iu in 1..n {
            let u = (u_hi - u_lo).mul_add(f64::from(iu) / f64::from(n), u_lo);
            for iv in 1..n {
                let v = (v_hi - v_lo).mul_add(f64::from(iv) / f64::from(n), v_lo);
                let uv = remus_math::vec::Point2::new(u, v);
                if !super::super::classify_2d::point_in_polygon_2d(uv, &polygon) {
                    continue;
                }
                let p = torus.evaluate(u, v);
                let clearance = points
                    .iter()
                    .map(|q| (*q - p).length())
                    .fold(f64::INFINITY, f64::min);
                if best.is_none_or(|(b, _)| clearance > b) {
                    best = Some((clearance, p));
                }
            }
        }
        best.map(|(_, p)| p)
    };
    search(16).or_else(|| search(128))
}

// ---------------------------------------------------------------------------
// Periodic faces take `split_periodic_face_into_bands` below; the disc-loop
// interpretation in `split_face_with_internal_loops` applies to plane faces
// (and to periodic faces only as a fallback when the band preconditions
// don't hold). The band path depends on the seam-anchor pre-pass in
// `fill_images_faces`, which re-parameterizes closed section circles to
// start at the face's seam — without it, the band's seam segments would
// connect arbitrary section angles and cut through the surface interior.
// ---------------------------------------------------------------------------

/// Split a u-periodic face (cylinder/cone lateral) into stacked bands at
/// its closed section circles.
///
/// A closed circle on a u-periodic surface does not bound a disc — it
/// separates the surface into bands. For N internal circles sorted by v,
/// emits N+1 band sub-faces, each bounded by:
/// lower circle + seam segment up + upper circle reversed + seam segment
/// down. The end bands reuse the face's original boundary circle edges.
///
/// Preconditions (returns `None` so the caller can fall back otherwise):
/// - surface is a NURBS face the exact-rational wall recognizer accepts
/// - boundary is the converted-wall shape (closed NURBS rims + seam Lines)
/// - every section is a closed transverse ring (endpoints coincident,
///   chart-u span covering the whole chart period) at a chart-v strictly
///   between the rims, with no two rings at the same v
#[allow(
    clippy::too_many_lines,
    clippy::too_many_arguments,
    clippy::items_after_statements
)]
pub(super) fn split_converted_wall_into_bands(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    tol: f64,
) -> Option<Vec<SplitSubFace>> {
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::vec::{Point2, Vec2};

    let FaceSurface::Nurbs(nurbs) = surface else {
        return None;
    };
    let wall = crate::pave_filler::helpers::rational_cylinder_wall(
        nurbs,
        remus_math::tolerance::Tolerance::new(),
    )?;
    if std::env::var("BK_WALLBAND").is_ok() {
        log::debug!(
            "WALLBAND enter face={face_id:?} sections={} boundary={} rank={rank:?}",
            sections.len(),
            boundary_edges.len()
        );
    }
    if !boundary_edges.is_empty() && sections.is_empty() {
        return None;
    }
    let close_tol = tol * 100.0;

    // Axial ends of the wall chart, from the boundary's exact chart-v.
    let chart_v = |p: Point3| -> f64 { wall.project_point(p).1 };
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for e in boundary_edges {
        for p in [e.start_3d, e.end_3d] {
            let v = chart_v(p);
            v_min = v_min.min(v);
            v_max = v_max.max(v);
        }
    }
    if !v_min.is_finite() || !v_max.is_finite() || (v_max - v_min) <= close_tol {
        return None;
    }

    // Collect transverse rings: closed loops whose chart-u span covers the
    // whole chart period (span > 90% of 2π in angle space). Decline reasons
    // surface under BK_WALLBAND.
    struct WallRing {
        v: f64,
        seam: Point3,
        edge: OrientedPCurveEdge,
    }
    let mut ring_decline: Option<String> = None;
    // Wrap the ring scan so decline reasons surface under BK_WALLBAND.
    let ring_scan: Option<Vec<WallRing>> = (|| {
        let mut rings: Vec<WallRing> = Vec::with_capacity(sections.len());
        for s in sections {
            if (s.start - s.end).length() > close_tol {
                ring_decline = Some(format!(
                    "section not closed (chord {:.2e})",
                    (s.start - s.end).length()
                ));
                return None;
            }
            // Chart-u span over 33 exact samples. A Circle section (the exact
            // plane×wall substitution) is analytically closed: span the full
            // period without sampling.
            let full_span = matches!(s.curve_3d, EdgeCurve::Circle(_));
            if !full_span {
                let (t0, t1) = s.domain();
                let mut us = Vec::with_capacity(33);
                for k in 0..=32 {
                    #[allow(clippy::cast_precision_loss)]
                    let t = t0 + (t1 - t0) * (f64::from(k) / 32.0);
                    let p = s.curve_3d.evaluate_with_endpoints(t, s.start, s.end);
                    us.push(wall.project_point(p).0.rem_euclid(std::f64::consts::TAU));
                }
                us.compact_sort_by(f64::total_cmp);
                let mut max_gap = 0.0_f64;
                for w in us.windows(2) {
                    max_gap = max_gap.max(w[1] - w[0]);
                }
                if let (Some(first), Some(last)) = (us.first(), us.last()) {
                    max_gap = max_gap.max((first + std::f64::consts::TAU) - last);
                }
                if std::f64::consts::TAU - max_gap <= 0.9 * std::f64::consts::TAU {
                    ring_decline = Some(format!(
                        "chart-u span {:.3} < 90% period",
                        std::f64::consts::TAU - max_gap
                    ));
                    return None;
                }
            }
            // Ring level: median chart-v over the samples. A Circle section
            // (the exact substitution) is exactly at its plane height: read
            // it off the seam point directly. A fitted NURBS ring wobbles,
            // so the median over samples is robust there.
            let v = if let EdgeCurve::Circle(circle) = &s.curve_3d {
                chart_v(circle.evaluate(0.0))
            } else {
                let (t0, t1) = s.domain();
                let mut vs: Vec<f64> = (0..=32)
                    .map(|k| {
                        #[allow(clippy::cast_precision_loss)]
                        let t = t0 + (t1 - t0) * (f64::from(k) / 32.0);
                        chart_v(s.curve_3d.evaluate_with_endpoints(t, s.start, s.end))
                    })
                    .collect();
                vs.compact_sort_by(f64::total_cmp);
                vs[vs.len() / 2]
            };
            if v <= v_min + close_tol || v >= v_max - close_tol {
                // A ring AT a boundary rim duplicates the existing rim — no band
                // split there (the flush-cap signature).
                continue;
            }
            // Seam point: the section ring's own start (= end, closed loop),
            // snapped to the nearest point ON the ring (the FF writer's start is
            // already on it — this only cleans float noise). The rim loops below
            // are re-anchored to THIS same vertex (the rim seam is split there),
            // so both bands share it verbatim and the assembly can close. The
            // wall rim seam is a DIFFERENT vertex (the converted circle's start,
            // 7.5 away axially) — anchoring the ring to it would drag the wire
            // off the carrier, which the preflight rejects.
            // Seam point: the section ring's own start (= end, closed loop).
            // For a Circle section (the exact substitution) the carrier is
            // anchored at the circle's own origin, NOT at the wire endpoints:
            // `evaluate_with_endpoints` ignores start/end for circles, so the
            // carrier-vs-wire check below would compare the circle origin
            // against the FF writer's start and wrongly decline. Skip the
            // check for circles (the writer mints start/end ON the circle by
            // evaluating it) and keep it for fitted NURBS (whose carrier
            // genuinely depends on the wire endpoints).
            let rim_seam = s.start;
            if !matches!(s.curve_3d, EdgeCurve::Circle(_)) {
                let (t0, t1) = s.domain();
                let curve_start = s.curve_3d.evaluate_with_endpoints(t0, s.start, s.end);
                let curve_end = s.curve_3d.evaluate_with_endpoints(t1, s.start, s.end);
                // The ring's own start must sit on its carrier (else the wire is
                // already broken upstream — decline rather than emit a failing wire).
                if (curve_start - s.start).length() > close_tol
                    || (curve_end - s.end).length() > close_tol
                {
                    ring_decline = Some("ring wire off its own carrier".to_string());
                    return None;
                }
            }
            let pcurve = match rank {
                Rank::A => &s.pcurve_a,
                Rank::B => &s.pcurve_b,
            };
            rings.push(WallRing {
                v,
                seam: rim_seam,
                edge: OrientedPCurveEdge {
                    curve_3d: s.curve_3d.clone(),
                    trim: s.trim,
                    pcurve: pcurve.clone(),
                    start_uv: s.start_uv_a.unwrap_or_else(|| Point2::new(0.0, v)),
                    end_uv: s.end_uv_a.unwrap_or_else(|| Point2::new(1.0, v)),
                    start_3d: rim_seam,
                    end_3d: rim_seam,
                    // The band wire walks the lower rim BACKWARD (its UPPER
                    // role) and the upper ring FORWARD (its LOWER role) —
                    // opposite traversals covering one turn total (see the
                    // band-emission comment below). The emitter negates the
                    // lower level and keeps the upper level as stored, so
                    // the stored direction must be the LOWER role
                    // (forward=true = natural traversal). The FF section's
                    // own direction is arbitrary (writer order), so set it
                    // here: natural = same traversal as the bottom rim at
                    // the seam (tangent alignment), computed below at
                    // emission. Store forward=true unconditionally; the
                    // emission roles derive both directions from it.
                    forward: true,
                    source_edge_idx: None,
                    // Preserve the FF section's pave_block_id so the wall
                    // side's ring edge resolves its vertices through the
                    // CommonBlock split edge — the same VertexIds the slab
                    // side's disc edge uses — and `merge_duplicate_edges`
                    // sees ONE shared edge, not two coincident copies.
                    pave_block_id: s.pave_block_id,
                    source_topo_edge: None,
                },
            });
        }
        if rings.is_empty() {
            ring_decline = Some("every ring at a boundary rim (flush-cap)".to_string());
            return None;
        }
        rings.compact_sort_by(|a, b| a.v.total_cmp(&b.v));
        if rings.windows(2).any(|w| w[1].v - w[0].v < close_tol) {
            ring_decline = Some("coincident ring levels".to_string());
            return None;
        }
        Some(rings)
    })();
    let Some(rings) = ring_scan else {
        if std::env::var("BK_WALLBAND").is_ok() {
            match &ring_decline {
                Some(reason) => log::debug!("WALLBAND ring scan declined: {reason}"),
                None => log::debug!("WALLBAND ring scan declined: no reason recorded"),
            }
        }
        return None;
    };

    // Seam segment between two ring levels: a straight Line.
    let mk_seam = |pa: Point3, pb: Point3| -> Option<OrientedPCurveEdge> {
        let dir3 = pb - pa;
        if dir3.length() < close_tol {
            return None;
        }
        let va = chart_v(pa);
        let vb = chart_v(pb);
        let dir = Vec2::new(0.0, if vb > va { 1.0 } else { -1.0 });
        let pcurve = Curve2D::Line(Line2D::new(Point2::new(0.0, va), dir).ok()?);
        Some(OrientedPCurveEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve,
            start_uv: Point2::new(0.0, va),
            end_uv: Point2::new(0.0, vb),
            start_3d: pa,
            end_3d: pb,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        })
    };

    // Levels: bottom rim, rings, top rim. Rim levels reuse the wall's OWN
    // boundary rim edges (bottom/top circles + seam split at the section's
    // seam vertex): they are the wall's real boundary, so carrier and wire
    // agree by construction, and the seam vertex is shared with the ring
    // verbatim. Reusing a translated copy of the fitted section curve cannot
    // work — a NURBS carrier evaluates from its own control net, not from
    // the wire endpoints, so the preflight (carrier-vs-wire agreement) fails
    // by the full band height.
    //
    // Preconditions: the boundary holds exactly the converted-wall shape
    // (closed NURBS rims top/bottom + Line seam sides, possibly EF-split);
    // otherwise None (caller falls back).
    let rim_loop_at = |v: f64| -> Option<Vec<OrientedPCurveEdge>> {
        // Decline reasons, surfaced under BK_WALLBAND for diagnosis.
        enum Decline {
            BoundaryLen,
            RimPieces,
            RimNotClosed,
        }
        let mut decline = None;
        let out = (|| {
            // The wall boundary arrives UNSPLIT here (pave-level edge images
            // are applied downstream in
            // `boundary_edges_to_pcurve_with_images`, not in the
            // `boundary_edges` this function receives): expect exactly the
            // converted-wall shape — one closed NURBS rim at v (bottom/top).
            // Anything else declines so the caller falls back.
            if boundary_edges.len() != 4 {
                decline = Some(Decline::BoundaryLen);
                return None;
            }
            let pieces: Vec<OrientedPCurveEdge> = boundary_edges
                .iter()
                .filter(|e| {
                    [e.start_3d, e.end_3d]
                        .iter()
                        .all(|p| (chart_v(*p) - v).abs() <= close_tol)
                })
                .cloned()
                .collect();
            if pieces.len() != 1 {
                decline = Some(Decline::RimPieces);
                return None;
            }
            // The single rim piece must be closed (start ≈ end at the seam).
            if (pieces[0].start_3d - pieces[0].end_3d).length() > close_tol {
                decline = Some(Decline::RimNotClosed);
                return None;
            }
            // NOTE: the rim's seam vertex is NOT required to equal the ring
            // seam here — the band emitter splits the rim AT the ring seam
            // (EF-style split of the rim's fitted curve at the seam point),
            // so any closed rim at the right height qualifies.
            Some(pieces)
        })();
        if out.is_none() && std::env::var("BK_WALLBAND").is_ok() {
            let reason = match decline {
                Some(Decline::BoundaryLen) => {
                    format!("boundary len {}", boundary_edges.len())
                }
                Some(Decline::RimPieces) => "rim pieces != 1".to_string(),
                Some(Decline::RimNotClosed) => "rim not closed".to_string(),
                None => "unknown (ring collection)".to_string(),
            };
            log::debug!("WALLBAND v={v:.4} decline: {reason}");
        }
        out
    };
    let bot_loop = match rim_loop_at(v_min) {
        Some(loop_) => loop_,
        None => {
            return None;
        }
    };
    let top_loop = match rim_loop_at(v_max) {
        Some(loop_) => loop_,
        None => {
            return None;
        }
    };
    // Band emission: each band's outer wire is (lower loop pieces) + seam up
    // + (upper loop pieces, reversed) + seam down. Rim loops are SPLIT at the
    // ring seam first (EF-style split of the rim's fitted curve at the seam
    // point — `split_boundary_edges_at_3d_points` handles NURBS sections),
    // so every level starts/ends at the shared seam vertex — UNLESS the
    // split point is not interior to the rim (the ring seam is the rim's own
    // vertex already, or the split fails): then the rim is already a closed
    // loop usable as-is, and only the CHAINING (start-at-seam) matters.
    // Interior point from the recovered cylinder at the band's mid-height,
    // opposite the seam.
    let seam_pt = rings[0].seam;
    let split_rim_at_seam = |rim: Vec<OrientedPCurveEdge>| -> Option<Vec<OrientedPCurveEdge>> {
        debug_assert_eq!(rim.len(), 1);
        let rim_seam = rim[0].start_3d;
        if (rim_seam - seam_pt).length() <= close_tol {
            // Already seamed here: the rim's own vertex IS the shared vertex.
            return Some(rim);
        }
        let split = super::edge_splitting::split_boundary_edges_at_3d_points(
            rim,
            std::slice::from_ref(&seam_pt),
            None,
            surface,
            tol,
        )
        .ok()?;
        if split.len() <= 1 {
            // No interior split (the point was at/near the rim's own vertex):
            // the rim is already a closed loop; chain it to start at whichever
            // end is nearer the seam.
            let mut rim = split;
            debug_assert_eq!(rim.len(), 1);
            let e = &mut rim[0];
            if (e.end_3d - seam_pt).length() < (e.start_3d - seam_pt).length() {
                std::mem::swap(&mut e.start_3d, &mut e.end_3d);
                std::mem::swap(&mut e.start_uv, &mut e.end_uv);
                e.forward = !e.forward;
            }
            return Some(rim);
        }
        if std::env::var("BK_WALLBAND").is_ok() {
            log::debug!(
                "WALLBAND split_rim: out={} seam=({:.3},{:.3},{:.3})",
                split.len(),
                seam_pt.x(),
                seam_pt.y(),
                seam_pt.z()
            );
            for e in &split {
                log::debug!(
                    "WALLBAND   {} ({:.3},{:.3},{:.3})->({:.3},{:.3},{:.3})",
                    e.curve_3d.type_tag(),
                    e.start_3d.x(),
                    e.start_3d.y(),
                    e.start_3d.z(),
                    e.end_3d.x(),
                    e.end_3d.y(),
                    e.end_3d.z()
                );
            }
        }
        // Re-chain the split pieces starting at the seam vertex.
        let mut pieces = split;
        let mut start_idx = None;
        for (i, e) in pieces.iter().enumerate() {
            if (e.start_3d - seam_pt).length() <= close_tol {
                start_idx = Some(i);
                break;
            }
        }
        let mut chain: Vec<OrientedPCurveEdge> = Vec::with_capacity(pieces.len() + 1);
        let n = pieces.len();
        for k in 0..n {
            let e = pieces.swap_remove(start_idx?);
            chain.push(e);
            if k + 1 < n {
                // Next piece starts where this one ends.
                let tail = chain.last()?.end_3d;
                let mut next_idx = None;
                let mut flip = false;
                for (i, c) in pieces.iter().enumerate() {
                    if (c.start_3d - tail).length() <= close_tol {
                        next_idx = Some(i);
                        flip = false;
                        break;
                    }
                    if (c.end_3d - tail).length() <= close_tol {
                        next_idx = Some(i);
                        flip = true;
                        break;
                    }
                }
                let mut next = pieces.swap_remove(next_idx?);
                if flip {
                    std::mem::swap(&mut next.start_3d, &mut next.end_3d);
                    std::mem::swap(&mut next.start_uv, &mut next.end_uv);
                    next.forward = !next.forward;
                }
                // Stage it as the next `swap_remove(start_idx)` target.
                pieces.push(next);
                start_idx = Some(pieces.len() - 1);
            }
        }
        if (chain.last()?.end_3d - seam_pt).length() > close_tol {
            return None;
        }
        Some(chain)
    };
    let Some(bot_loop) = split_rim_at_seam(bot_loop) else {
        if std::env::var("BK_WALLBAND").is_ok() {
            log::debug!("WALLBAND declined: bot split_rim_at_seam");
        }
        return None;
    };
    let Some(top_loop) = split_rim_at_seam(top_loop) else {
        if std::env::var("BK_WALLBAND").is_ok() {
            log::debug!("WALLBAND declined: top split_rim_at_seam");
        }
        return None;
    };
    // Band emission: each band's outer wire is (lower ring BACKWARD) + seam
    // up + (upper ring FORWARD) + seam down. The two rings oppose, so the
    // wire covers one turn total (same-direction roles would walk two turns
    // and double the chart area with the wrong sign — the failure the
    // WALLORIENT trace caught: 270→630→990, two full turns). Concretely the
    // wire is: reversed lower loop, seam up, forward upper loop, seam down.
    // The lower level is negated (its stored direction is the natural/lower
    // role; the band needs its UPPER role), the upper level is kept as
    // stored (its LOWER role). Rim loops are single closed edges: negating
    // means swapping endpoints + forward flag (start/end coincide at the
    // seam, so only the flag matters for traversal).
    let mut bands = Vec::with_capacity(rings.len() + 1);
    // Levels bottom-to-top: bottom rim loop, rings, top rim loop.
    let mut ordered: Vec<(f64, Vec<OrientedPCurveEdge>)> = Vec::new();
    ordered.push((v_min, bot_loop));
    for r in &rings {
        ordered.push((r.v, vec![r.edge.clone()]));
    }
    ordered.push((v_max, top_loop));
    ordered.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    for w in ordered.windows(2) {
        let (va, lower_pieces) = &w[0];
        let (vb, upper_pieces) = &w[1];
        let (va, vb) = (*va, *vb);
        // Lower ring BACKWARD, upper ring FORWARD (opposed — one turn total).
        // Only the ENDPOINTS swap (start↔end, both the 3D pair and the UV
        // pair): the `forward` flag is the section's traversal role, not the
        // wire direction. Reorder pieces so consecutive pieces join in wire
        // order: the negated level must END where the seam-up edge begins
        // (the shared seam vertex). The stored lower loop starts at the seam
        // and runs +u; negated it must run -u BACK INTO the seam, i.e. the
        // wire order is the reverse of storage with each piece's endpoints
        // swapped. `.rev()` + swap does exactly that for any piece count
        // (for one piece it is just the swap). The earlier no-`.rev()`
        // variant kept storage order, so the negated level STARTED at the
        // far side of the seam and the wire jumped the full band height
        // (the 7.5-unit seam jump the wire-gap probe caught).
        // (Same-direction roles would walk two turns and double the chart
        // area with the wrong sign.)
        let lower_neg: Vec<OrientedPCurveEdge> = lower_pieces
            .iter()
            .rev()
            .map(|e| {
                let mut n = e.clone();
                std::mem::swap(&mut n.start_3d, &mut n.end_3d);
                std::mem::swap(&mut n.start_uv, &mut n.end_uv);
                n
            })
            .collect();
        // Seam vertex of a level = its wire start. The negated lower loop
        // starts where the stored loop ended (= the seam, since every loop
        // is closed at the seam).
        let (Some(lower_seam), Some(upper_seam)) = (
            lower_neg.first().map(|e| e.start_3d),
            upper_pieces.first().map(|e| e.start_3d),
        ) else {
            if std::env::var("BK_WALLBAND").is_ok() {
                log::debug!("WALLBAND declined: empty level wire");
            }
            return None;
        };
        let Some(seam_up) = mk_seam(lower_seam, upper_seam) else {
            if std::env::var("BK_WALLBAND").is_ok() {
                log::debug!("WALLBAND declined: mk_seam failed va={va} vb={vb}");
            }
            return None;
        };
        let Some(seam_down) = mk_seam(upper_seam, lower_seam) else {
            if std::env::var("BK_WALLBAND").is_ok() {
                log::debug!("WALLBAND declined: mk_seam (down) failed va={va} vb={vb}");
            }
            return None;
        };
        let mut wire: Vec<OrientedPCurveEdge> = lower_neg;
        wire.push(seam_up);
        wire.extend(upper_pieces.clone());
        wire.push(seam_down);
        let (seam_ang, _) = wall.project_point(lower_seam);
        let interior = wall.evaluate(seam_ang + std::f64::consts::PI, f64::midpoint(va, vb));
        bands.push(SplitSubFace {
            surface: surface.clone(),
            outer_wire: wire,
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(interior),
        });
    }
    Some(bands)
}

pub(super) fn split_periodic_face_into_bands(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    tol: f64,
) -> Option<Vec<SplitSubFace>> {
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::vec::{Point2, Vec2};
    use std::f64::consts::{PI, TAU};

    if !matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_)) {
        return None;
    }
    let close_tol = tol * 100.0;

    // A pointed cone lateral has ONE rim circle; its other end is the apex,
    // reached by a doubled seam Line. The apex is a degenerate band level.
    // Without it, the generic wire builder mistraces the doubled seam, drops
    // the rim-side band and returns one sub-face missing the rim edge.
    let apex = if let FaceSurface::Cone(cone) = surface {
        Some(cone.apex())
    } else {
        None
    };
    let at_apex = |p: Point3| apex.is_some_and(|a| (p - a).length() < close_tol);

    // Partition boundary into closed circle edges and seam Line edges.
    let mut boundary_circles: Vec<&OrientedPCurveEdge> = Vec::new();
    let mut seam_edges: Vec<&OrientedPCurveEdge> = Vec::new();
    for e in boundary_edges {
        let is_closed = (e.start_3d - e.end_3d).length() < close_tol;
        match (&e.curve_3d, is_closed) {
            (EdgeCurve::Circle(_), true) => boundary_circles.push(e),
            (EdgeCurve::Line, false) => seam_edges.push(e),
            (
                EdgeCurve::Line
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_),
                _,
            ) => return None,
        }
    }
    let pointed = boundary_circles.len() == 1
        && seam_edges
            .iter()
            .any(|e| at_apex(e.start_3d) || at_apex(e.end_3d));
    if !(boundary_circles.len() == 2 || pointed) || seam_edges.is_empty() {
        return None;
    }

    // Seam u — shared by every seam edge endpoint (mod 2π) except the apex,
    // where u is undefined.
    let seam_ref = seam_edges
        .iter()
        .flat_map(|e| [e.start_3d, e.end_3d])
        .find(|&p| !at_apex(p))?;
    let (seam_u, _) = surface.project_point(seam_ref)?;
    for e in &seam_edges {
        for p in [e.start_3d, e.end_3d] {
            if at_apex(p) {
                continue;
            }
            let (u, _) = surface.project_point(p)?;
            let du = (u - seam_u + PI).rem_euclid(TAU) - PI;
            if du.abs() > 1e-6 {
                return None;
            }
        }
    }

    // Every circle must start on the seam; collect (v, lower_fwd, edge).
    let circle_v = |e: &OrientedPCurveEdge| -> Option<f64> {
        let (_, v) = surface.project_point(e.start_3d)?;
        let on_seam = surface.evaluate(seam_u, v)?;
        ((on_seam - e.start_3d).length() < close_tol).then_some(v)
    };

    // Reference traversal tangent: how the original bottom circle is
    // traversed at the seam. Section circles in the lower role must
    // traverse the same way; in the upper role, the opposite way.
    let traversal_tangent = |e: &OrientedPCurveEdge| -> Option<remus_math::vec::Vec3> {
        let EdgeCurve::Circle(c) = &e.curve_3d else {
            return None;
        };
        let t = c.tangent(c.project(e.start_3d));
        Some(if e.forward { t } else { -t })
    };

    // End levels, bottom then top. `None` marks the apex level: it has no
    // edge, so a band ending there closes on its two seam segments.
    let v0 = circle_v(boundary_circles[0])?;
    let (v_bot, bot_edge, v_top, top_edge, ref_tan) = if pointed {
        let (_, v_apex) = surface.project_point(apex?)?;
        let rim = boundary_circles[0];
        if v_apex < v0 {
            // The rim is the top level, used in the upper role: the lower
            // role traverses it the opposite way.
            (v_apex, None, v0, Some(rim), -traversal_tangent(rim)?)
        } else {
            (v0, Some(rim), v_apex, None, traversal_tangent(rim)?)
        }
    } else {
        let v1 = circle_v(boundary_circles[1])?;
        let (bot, top) = if v0 < v1 {
            (boundary_circles[0], boundary_circles[1])
        } else {
            (boundary_circles[1], boundary_circles[0])
        };
        (
            v0.min(v1),
            Some(bot),
            v0.max(v1),
            Some(top),
            traversal_tangent(bot)?,
        )
    };
    if v_top - v_bot < close_tol {
        return None;
    }

    // Collect section circles with their v and natural-direction alignment.
    #[allow(clippy::items_after_statements)]
    struct BandCircle {
        v: f64,
        lower: OrientedPCurveEdge,
        upper: OrientedPCurveEdge,
    }
    let mut mids: Vec<BandCircle> = Vec::with_capacity(sections.len());
    for s in sections {
        if (s.start - s.end).length() > close_tol {
            return None;
        }
        let EdgeCurve::Circle(c) = &s.curve_3d else {
            return None;
        };
        let (_, v) = surface.project_point(s.start)?;
        let on_seam = surface.evaluate(seam_u, v)?;
        if (on_seam - s.start).length() > close_tol {
            return None;
        }
        // A section circle at a boundary circle's v duplicates the existing
        // boundary edge (flush cap configuration) — no split there.
        if (v - v_bot).abs() < close_tol || (v_top - v).abs() < close_tol {
            continue;
        }
        if v < v_bot || v > v_top {
            return None;
        }
        let natural_tan = c.tangent(c.project(s.start));
        let lower_fwd = natural_tan.dot(ref_tan) > 0.0;
        let pcurve = match rank {
            Rank::A => &s.pcurve_a,
            Rank::B => &s.pcurve_b,
        };
        let mk = |forward: bool| OrientedPCurveEdge {
            curve_3d: s.curve_3d.clone(),
            trim: s.trim,
            pcurve: pcurve.clone(),
            start_uv: Point2::new(seam_u, v),
            end_uv: Point2::new(seam_u, v),
            start_3d: s.start,
            end_3d: s.start,
            forward,
            source_edge_idx: None,
            pave_block_id: s.pave_block_id,
            source_topo_edge: None,
        };
        mids.push(BandCircle {
            v,
            lower: mk(lower_fwd),
            upper: mk(!lower_fwd),
        });
    }
    if mids.is_empty() {
        // Every section coincided with a boundary circle (fully flush
        // tool): no band split applies — let the generic paths handle the
        // coplanar-cap interaction.
        return None;
    }
    mids.compact_sort_by(|a, b| a.v.partial_cmp(&b.v).unwrap_or(std::cmp::Ordering::Equal));
    if mids.windows(2).any(|w| w[1].v - w[0].v < close_tol) {
        return None;
    }

    // Each band seam is a piece of a boundary seam Line, so it carries that
    // edge's construction source (lineage and tolerance) like any other split
    // boundary piece. `seam_source` names it only when the piece lies on one
    // sourced seam edge, or on several that agree.
    let seam_spans = super::seam_spans(surface, &seam_edges);
    let mk_seam = |va: f64, vb: f64| -> Option<OrientedPCurveEdge> {
        let pa = surface.evaluate(seam_u, va)?;
        let pb = surface.evaluate(seam_u, vb)?;
        let dir = Vec2::new(0.0, if vb > va { 1.0 } else { -1.0 });
        let pcurve = Curve2D::Line(Line2D::new(Point2::new(seam_u, va), dir).ok()?);
        Some(OrientedPCurveEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve,
            start_uv: Point2::new(seam_u, va),
            end_uv: Point2::new(seam_u, vb),
            start_3d: pa,
            end_3d: pb,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: super::seam_source(&seam_spans, va.min(vb), va.max(vb), close_tol),
        })
    };

    // Assemble bands bottom-to-top. Levels: bot boundary, sections, top
    // boundary. Each band: lower circle, seam up, upper circle, seam down;
    // the apex level contributes no circle.
    let mut levels: Vec<(f64, Option<OrientedPCurveEdge>, Option<OrientedPCurveEdge>)> = Vec::new();
    levels.push((v_bot, bot_edge.cloned(), bot_edge.cloned()));
    for m in mids {
        levels.push((m.v, Some(m.lower), Some(m.upper)));
    }
    levels.push((v_top, top_edge.cloned(), top_edge.cloned()));

    let mut bands = Vec::with_capacity(levels.len() - 1);
    for w in levels.windows(2) {
        let (va, lower, _) = &w[0];
        let (vb, _, upper) = &w[1];
        let (va, vb) = (*va, *vb);
        let mut wire = Vec::with_capacity(4);
        wire.extend(lower.clone());
        wire.push(mk_seam(va, vb)?);
        wire.extend(upper.clone());
        wire.push(mk_seam(vb, va)?);
        let interior = surface.evaluate((seam_u + PI).rem_euclid(TAU), f64::midpoint(va, vb))?;
        bands.push(SplitSubFace {
            surface: surface.clone(),
            outer_wire: wire,
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(interior),
        });
    }
    Some(bands)
}

/// Split a CLOSED torus face into bands at its constant-v section circles.
///
/// The doubly-periodic sibling of [`split_periodic_face_into_bands`]. Three
/// structural differences from the cylinder case, each forced by the torus
/// being periodic in BOTH directions:
///
/// 1. **No boundary circles.** A full torus's fundamental polygon
///    (a b a⁻¹ b⁻¹) collapses both seams onto ONE vertex, so every boundary
///    edge is a degenerate Line and there are no rims to bound the end bands.
/// 2. **Levels wrap cyclically.** N separators give N bands, not N+1 — the
///    last band closes through v = 0 back to the first.
/// 3. **The seam segment is an ARC, not a Line.** On a cylinder v is axial,
///    so the constant-u seam is straight; on a torus v is the tube angle, so
///    the seam runs along the tube meridian circle at that u. Its pcurve is
///    still a straight UV line at constant u.
///
/// The meridian is built with `ref_dir` at the tube's outer point, which makes
/// `meridian.evaluate(v)` identical to `surface.evaluate(seam_u, v)` — the arc
/// and the surface agree by construction rather than by fitting.
///
/// Seam arcs are emitted in sub-arcs under π. A band spanning more than half
/// the tube would otherwise produce a single arc whose endpoints do not
/// determine it (the > π ambiguity the periodic trim contract guards), and
/// splitting is the sanctioned fix — the two adjacent traversals of a seam
/// share each sub-arc, so no partner face sees the extra vertices.
///
/// Preconditions (returns `None` so the caller can fall back otherwise):
/// - surface is a torus
/// - every boundary edge is a degenerate seam Line (the closed-torus shape);
///   a trimmed torus patch has real boundary and belongs to the generic paths
/// - every section is a closed circle at constant v whose start sits on the
///   seam (guaranteed by the seam-anchor pre-pass in `fill_images_faces`),
///   with no two sections at the same v
#[allow(clippy::too_many_lines, clippy::items_after_statements)]
pub(super) fn split_closed_torus_into_bands(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    tol: f64,
) -> Option<Vec<SplitSubFace>> {
    use remus_math::curves::Circle3D;
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::vec::{Point2, Vec2};
    use std::f64::consts::{PI, TAU};

    let FaceSurface::Torus(torus) = surface else {
        return None;
    };
    let close_tol = tol * 100.0;

    // A closed torus has no real boundary: every boundary edge must be a
    // degenerate seam Line, and they all meet at the single seam vertex.
    let mut seam_pt = None;
    for e in boundary_edges {
        if !matches!(e.curve_3d, EdgeCurve::Line) {
            return None;
        }
        if (e.start_3d - e.end_3d).length() > close_tol {
            return None;
        }
        seam_pt = Some(e.start_3d);
    }
    let (seam_u, _) = surface.project_point(seam_pt?)?;

    // +u tangent at the seam: d/du of the surface's radial term. The lower
    // rim of each band traverses this way, making the band wire CCW in UV.
    let (sin_u, cos_u) = seam_u.sin_cos();
    let du_dir = torus.y_axis() * cos_u - torus.x_axis() * sin_u;

    struct BandCircle {
        v: f64,
        lower: OrientedPCurveEdge,
        upper: OrientedPCurveEdge,
    }
    let mut mids: Vec<BandCircle> = Vec::with_capacity(sections.len());
    for s in sections {
        if (s.start - s.end).length() > close_tol {
            return None;
        }
        let EdgeCurve::Circle(c) = &s.curve_3d else {
            return None;
        };
        let (_, v_raw) = surface.project_point(s.start)?;
        let v = v_raw.rem_euclid(TAU);
        // The section must be anchored on the seam, or the band's seam
        // segments would join an arbitrary angle and cut through the interior.
        let on_seam = surface.evaluate(seam_u, v)?;
        if (on_seam - s.start).length() > close_tol {
            return None;
        }
        let natural_tan = c.tangent(c.project(s.start));
        let lower_fwd = natural_tan.dot(du_dir) > 0.0;
        let pcurve = match rank {
            Rank::A => &s.pcurve_a,
            Rank::B => &s.pcurve_b,
        };
        let mk = |forward: bool| OrientedPCurveEdge {
            curve_3d: s.curve_3d.clone(),
            trim: s.trim,
            pcurve: pcurve.clone(),
            start_uv: Point2::new(seam_u, v),
            end_uv: Point2::new(seam_u, v),
            start_3d: s.start,
            end_3d: s.start,
            forward,
            source_edge_idx: None,
            pave_block_id: s.pave_block_id,
            source_topo_edge: None,
        };
        mids.push(BandCircle {
            v,
            lower: mk(lower_fwd),
            upper: mk(!lower_fwd),
        });
    }
    if mids.is_empty() {
        return None;
    }
    mids.compact_sort_by(|a, b| a.v.partial_cmp(&b.v).unwrap_or(std::cmp::Ordering::Equal));
    if mids.windows(2).any(|w| w[1].v - w[0].v < close_tol) {
        return None;
    }
    // The cyclic wrap must also be a real gap.
    if mids.len() > 1 && (mids[0].v + TAU) - mids[mids.len() - 1].v < close_tol {
        return None;
    }

    // The tube meridian at the seam, parameterized so that
    // `meridian.evaluate(v) == surface.evaluate(seam_u, v)`.
    let radial = torus.x_axis() * cos_u + torus.y_axis() * sin_u;
    let tube_center = torus.center() + radial * torus.major_radius();
    let meridian = Circle3D::new_with_ref(
        tube_center,
        radial.cross(torus.z_axis()),
        torus.minor_radius(),
        radial,
    )
    .ok()?;

    // Seam run from va to vb as sub-arcs under π, so each piece is
    // unambiguously determined by its endpoints.
    let seam_run = |va: f64, vb: f64| -> Option<Vec<OrientedPCurveEdge>> {
        const MAX_ARC: f64 = 0.9 * PI;
        let span = vb - va;
        let steps = ((span.abs() / MAX_ARC).ceil() as usize).max(1);
        let step = span / steps as f64;
        let mut out = Vec::with_capacity(steps);
        for k in 0..steps {
            let (a, b) = (va + step * k as f64, va + step * (k + 1) as f64);
            let dir = Vec2::new(0.0, if b > a { 1.0 } else { -1.0 });
            out.push(OrientedPCurveEdge {
                curve_3d: EdgeCurve::Circle(meridian.clone()),
                trim: Some(if b > a { (a, b) } else { (b, a) }),
                pcurve: Curve2D::Line(Line2D::new(Point2::new(seam_u, a), dir).ok()?),
                start_uv: Point2::new(seam_u, a),
                end_uv: Point2::new(seam_u, b),
                start_3d: surface.evaluate(seam_u, a)?,
                end_3d: surface.evaluate(seam_u, b)?,
                forward: b > a,
                source_edge_idx: None,
                pave_block_id: None,
                source_topo_edge: None,
            });
        }
        Some(out)
    };

    // N separators, N bands: band i runs from level i up to level i+1,
    // the last wrapping through v = 0.
    let n = mids.len();
    let mut bands = Vec::with_capacity(n);
    for i in 0..n {
        let a = &mids[i];
        let b = &mids[(i + 1) % n];
        let va = a.v;
        let vb = if b.v > va { b.v } else { b.v + TAU };
        let mut wire = vec![a.lower.clone()];
        wire.extend(seam_run(va, vb)?);
        wire.push(b.upper.clone());
        wire.extend(seam_run(vb, va)?);
        let interior = surface.evaluate(
            (seam_u + PI).rem_euclid(TAU),
            f64::midpoint(va, vb).rem_euclid(TAU),
        )?;
        bands.push(SplitSubFace {
            surface: surface.clone(),
            outer_wire: wire,
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(interior),
        });
    }
    Some(bands)
}

/// Split a torus face that is a band along the ring — bounded by loops that
/// each wind once round the tube and not round the axis (a half-ring handle
/// cut through the torus's axis, its outer and inner wires the two end
/// meridians) — at closed sections that also wind once round the tube.
///
/// Such a section bounds no disc on the face (`split_face_with_internal_loops`
/// reads every loop as a disc's rim): it cuts the band across, like a level
/// on a cylinder wall. A plane parallel to the torus's axis, a little off it,
/// meets a handle in two such loops near its ends; a lid's top through a
/// handle dipping into it does exactly this.
///
/// Every loop is lifted continuously in the torus's `(u, v)` chart from 48
/// samples an edge, and each must come back with winding `(0, ±1)`. A loop
/// bounds the face's material on the `+u` side when it runs the way of
/// `−sense` round the tube (`sense` the sign of `n · (∂u × ∂v)` against the
/// stored normal, which every loop keeps on its left); the two boundary loops
/// must be one of each. Sections are ordered by their lifted `u` within the
/// window from the lower boundary loop, each loop's `u` extent strictly clear
/// of the next, and the face is cut into the consecutive bands, each its lower
/// loop as outer wire and its upper loop as inner wire, as the face itself is
/// stored. Anything else returns `None` so the caller keeps its paths.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
pub(super) fn split_torus_meridian_bands(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    original_inner_wires: &[Vec<OrientedPCurveEdge>],
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    tol: f64,
) -> Option<Vec<SplitSubFace>> {
    use std::f64::consts::{PI, TAU};
    const SAMPLES_PER_EDGE: u32 = 48;
    /// A loop lifted continuously into the `(u, v)` chart.
    struct Lifted {
        uv: Vec<Point2>,
        winding_v: f64,
        u_lo: f64,
        u_hi: f64,
    }
    /// A section placed in the window, with both orientations.
    struct Placed {
        lo: f64,
        hi: f64,
        uv: Vec<Point2>,
        as_lower: Vec<OrientedPCurveEdge>,
        as_upper: Vec<OrientedPCurveEdge>,
    }

    let FaceSurface::Torus(torus) = surface else {
        return None;
    };
    let close_tol = tol * 100.0;
    // Two boundary loops, or a whole torus: its fundamental polygon's seam
    // lines all collapse onto one point.
    let seams_collapse = boundary_edges.iter().all(|e| {
        matches!(e.curve_3d, EdgeCurve::Line) && (e.start_3d - e.end_3d).length() <= close_tol
    });
    let inner = match original_inner_wires {
        [inner] if !inner.is_empty() => Some(inner),
        [] if seams_collapse => None,
        _ => return None,
    };
    if sections.is_empty() || boundary_edges.is_empty() || (inner.is_none() && sections.len() < 2) {
        return None;
    }
    let wrap = |delta: f64| (delta + PI).rem_euclid(TAU) - PI;

    let lift = |edges: &[OrientedPCurveEdge]| -> Option<Lifted> {
        let mut uv: Vec<Point2> = Vec::new();
        for edge in edges {
            for sample in 0..SAMPLES_PER_EDGE {
                let fraction = f64::from(sample) / f64::from(SAMPLES_PER_EDGE);
                let point = super::super::pcurve_compute::evaluate_edge_at_t(
                    &edge.curve_3d,
                    edge.start_3d,
                    edge.end_3d,
                    edge.traversal_domain(),
                    fraction,
                );
                let (u, v) = torus.project_point(point);
                if !(u.is_finite() && v.is_finite()) {
                    return None;
                }
                let next = match uv.last() {
                    Some(prev) => {
                        Point2::new(prev.x() + wrap(u - prev.x()), prev.y() + wrap(v - prev.y()))
                    }
                    None => Point2::new(u, v),
                };
                uv.push(next);
            }
        }
        let (first, last) = (*uv.first()?, *uv.last()?);
        let closing_u = last.x() + wrap(first.x() - last.x()) - first.x();
        let closing_v = last.y() + wrap(first.y() - last.y()) - first.y();
        let turns_u = closing_u / TAU;
        let turns_v = closing_v / TAU;
        // Winding (0, ±1), read with room for the sampling's rounding.
        if turns_u.abs() > 0.25 || (turns_v.abs() - 1.0).abs() > 0.25 {
            return None;
        }
        let (u_lo, u_hi) = uv
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p.x()), hi.max(p.x()))
            });
        (u_hi - u_lo < PI).then_some(Lifted {
            uv,
            winding_v: turns_v.signum(),
            u_lo,
            u_hi,
        })
    };

    // Sections: single closed curves, carried forward first.
    let mut section_loops: Vec<OrientedPCurveEdge> = Vec::with_capacity(sections.len());
    for section in sections {
        if (section.start - section.end).length() > close_tol {
            return None;
        }
        let pcurve = match rank {
            Rank::A => &section.pcurve_a,
            Rank::B => &section.pcurve_b,
        };
        let precomputed = match rank {
            Rank::A => section.start_uv_a.zip(section.end_uv_a),
            Rank::B => section.start_uv_b.zip(section.end_uv_b),
        };
        let (start_uv, end_uv) = match precomputed {
            Some(uv) => uv,
            None => {
                uv_endpoints_from_pcurve(pcurve, section.start, section.end, surface, &[]).ok()?
            }
        };
        section_loops.push(OrientedPCurveEdge {
            curve_3d: section.curve_3d.clone(),
            trim: section.trim,
            pcurve: pcurve.clone(),
            start_uv,
            end_uv,
            start_3d: section.start,
            end_3d: section.end,
            forward: true,
            source_edge_idx: None,
            pave_block_id: section.pave_block_id,
            source_topo_edge: None,
        });
    }
    let reverse = |edge: &OrientedPCurveEdge| {
        let mut e = edge.clone();
        std::mem::swap(&mut e.start_uv, &mut e.end_uv);
        std::mem::swap(&mut e.start_3d, &mut e.end_3d);
        e.forward = !e.forward;
        e
    };

    let shifted = |uv: &[Point2], shift: f64| -> Vec<Point2> {
        uv.iter()
            .map(|p| Point2::new(p.x() + shift, p.y()))
            .collect()
    };
    let section_lifts: Vec<Lifted> = section_loops
        .iter()
        .map(|edge| lift(std::slice::from_ref(edge)))
        .collect::<Option<_>>()?;
    let boundary_lifts = match inner {
        Some(inner) => Some((lift(boundary_edges)?, lift(inner)?)),
        None => None,
    };

    // Orientation of the chart against the stored normal.
    let first = boundary_lifts
        .as_ref()
        .map_or(section_lifts[0].uv[0], |(outer, _)| outer.uv[0]);
    let (u0, v0) = (first.x(), first.y());
    let h = 1e-6;
    let du = torus.evaluate(u0 + h, v0) - torus.evaluate(u0 - h, v0);
    let dv = torus.evaluate(u0, v0 + h) - torus.evaluate(u0, v0 - h);
    let sense = torus.normal(u0, v0).dot(du.cross(dv));
    if sense.is_nan() || sense.abs() <= 0.0 {
        return None;
    }
    let sense = sense.signum();
    let bounds_from_below = |l: &Lifted| -l.winding_v * sense > 0.0;

    // Each section as the loop below one band and above the next, placed in
    // the window of whole turns that starts at `base`.
    let place_sections = |base: f64| -> Vec<Placed> {
        let mut placed: Vec<Placed> = section_loops
            .iter()
            .zip(&section_lifts)
            .map(|(edge, l)| {
                let shift = ((base - l.u_lo) / TAU).ceil() * TAU;
                let (as_lower, as_upper) = if bounds_from_below(l) {
                    (vec![edge.clone()], vec![reverse(edge)])
                } else {
                    (vec![reverse(edge)], vec![edge.clone()])
                };
                Placed {
                    lo: l.u_lo + shift,
                    hi: l.u_hi + shift,
                    uv: shifted(&l.uv, shift),
                    as_lower,
                    as_upper,
                }
            })
            .collect();
        placed.compact_sort_by(|a, b| a.lo.total_cmp(&b.lo));
        placed
    };

    let chain: Vec<Placed> = if let Some((outer_lift, inner_lift)) = boundary_lifts {
        let inner = inner?;
        let (lower_edges, lower, upper_edges, upper) = match (
            bounds_from_below(&outer_lift),
            bounds_from_below(&inner_lift),
        ) {
            (true, false) => (
                boundary_edges.to_vec(),
                outer_lift,
                inner.clone(),
                inner_lift,
            ),
            (false, true) => (
                inner.clone(),
                inner_lift,
                boundary_edges.to_vec(),
                outer_lift,
            ),
            _ => return None,
        };
        // Every loop in the window that starts at the lower boundary loop.
        let base = lower.u_lo;
        let upper_shift = ((base - upper.u_lo) / TAU).ceil() * TAU;
        let (upper_lo, upper_hi) = (upper.u_lo + upper_shift, upper.u_hi + upper_shift);
        if upper_lo <= lower.u_hi || upper_hi > base + TAU {
            return None;
        }
        let placed = place_sections(base);
        if placed.first()?.lo <= lower.u_hi || placed.last()?.hi >= upper_lo {
            return None;
        }
        let mut chain = Vec::with_capacity(placed.len() + 2);
        chain.push(Placed {
            lo: lower.u_lo,
            hi: lower.u_hi,
            uv: lower.uv,
            as_lower: lower_edges,
            as_upper: Vec::new(),
        });
        chain.extend(placed);
        chain.push(Placed {
            lo: upper_lo,
            hi: upper_hi,
            uv: shifted(&upper.uv, upper_shift),
            as_lower: Vec::new(),
            as_upper: upper_edges,
        });
        chain
    } else {
        // A whole torus: the sections close the chain round the ring, the
        // first one a turn on as the last band's upper loop.
        let mut chain = place_sections(section_lifts[0].u_lo);
        let first = chain.first()?;
        let wrapped = Placed {
            lo: first.lo + TAU,
            hi: first.hi + TAU,
            uv: shifted(&first.uv, TAU),
            as_lower: Vec::new(),
            as_upper: first.as_upper.clone(),
        };
        chain.push(wrapped);
        chain
    };
    if chain.windows(2).any(|w| w[0].hi >= w[1].lo) {
        return None;
    }

    // `u` of a lifted loop where it crosses tube angle `v` (mod a period).
    let crossings = |uv: &[Point2], v: f64| -> Vec<f64> {
        let mut out = Vec::new();
        let n = uv.len();
        for i in 0..n {
            let (a, b) = (uv[i], uv[(i + 1) % n]);
            let b_v = a.y() + wrap(b.y() - a.y());
            let target = a.y() + wrap(v - a.y());
            let (lo, hi) = if a.y() <= b_v {
                (a.y(), b_v)
            } else {
                (b_v, a.y())
            };
            if target < lo || target > hi || hi - lo <= 0.0 {
                continue;
            }
            let t = (target - a.y()) / (b_v - a.y());
            out.push(t.mul_add(b.x() - a.x(), a.x()));
        }
        out
    };

    let mut bands = Vec::with_capacity(chain.len() - 1);
    for pair in chain.windows(2) {
        let (below, above) = (&pair[0], &pair[1]);
        // An interior point: the tube angle with the widest gap between the
        // two loops, midway across it.
        let mut best: Option<(f64, f64, f64)> = None;
        for k in 0..32 {
            let v = TAU * (f64::from(k) + 0.5) / 32.0;
            let lo = crossings(&below.uv, v)
                .into_iter()
                .fold(f64::NEG_INFINITY, f64::max);
            let hi = crossings(&above.uv, v)
                .into_iter()
                .fold(f64::INFINITY, f64::min);
            if lo.is_finite()
                && hi.is_finite()
                && hi > lo
                && best.is_none_or(|(g, _, _)| hi - lo > g)
            {
                best = Some((hi - lo, f64::midpoint(lo, hi), v));
            }
        }
        let (_, u, v) = best?;
        bands.push(SplitSubFace {
            surface: surface.clone(),
            outer_wire: below.as_lower.clone(),
            inner_wires: vec![above.as_upper.clone()],
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(torus.evaluate(u, v)),
        });
    }
    Some(bands)
}

/// Split a u-periodic face (cylinder lateral) into angular SECTORS at its
/// full-height ruling sections (u = const lines from rim to rim).
///
/// The dual of [`split_periodic_face_into_bands`]: rulings partition the
/// strip angularly, with the seam as one more cut (a wall plane crossing the
/// cylinder yields two rulings; when one of them coincides with the seam its
/// per-face section copy is boundary-collinear and dropped, and the seam
/// itself supplies that cut). Each sector is bounded by a bottom rim arc, a
/// ruling (or seam) up, a top rim arc back, and a ruling (or seam) down. Rim
/// arcs are emitted as sub-arcs of the boundary circles; the assembly-stage
/// closed-rim refinement pairs them with the cap sides.
///
/// Preconditions (returns `None` so the caller can fall back otherwise):
/// - surface is a cylinder
/// - boundary is exactly 2 closed circle edges plus seam Line edges at one u
/// - every section is a straight Line with one endpoint on each rim at the
///   same u (a ruling); at least one ruling not coincident with the seam
#[allow(clippy::too_many_lines)]
pub(super) fn split_periodic_face_into_sectors(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    tol: f64,
) -> Option<Vec<SplitSubFace>> {
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::vec::{Point2, Vec2};
    use std::f64::consts::{PI, TAU};

    if !matches!(surface, FaceSurface::Cylinder(_)) {
        return None;
    }
    let close_tol = tol * 100.0;

    let mut boundary_circles: Vec<&OrientedPCurveEdge> = Vec::new();
    let mut seam_edges: Vec<&OrientedPCurveEdge> = Vec::new();
    for e in boundary_edges {
        let is_closed = (e.start_3d - e.end_3d).length() < close_tol;
        match (&e.curve_3d, is_closed) {
            (EdgeCurve::Circle(_), true) => boundary_circles.push(e),
            (EdgeCurve::Line, false) => seam_edges.push(e),
            (
                EdgeCurve::Line
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_),
                _,
            ) => return None,
        }
    }
    if boundary_circles.len() != 2 || seam_edges.is_empty() {
        return None;
    }

    let (seam_u, _) = surface.project_point(seam_edges[0].start_3d)?;
    for e in &seam_edges {
        for p in [e.start_3d, e.end_3d] {
            let (u, _) = surface.project_point(p)?;
            let du = (u - seam_u + PI).rem_euclid(TAU) - PI;
            if du.abs() > 1e-6 {
                return None;
            }
        }
    }

    let rim_v = |e: &OrientedPCurveEdge| -> Option<f64> {
        let (_, v) = surface.project_point(e.start_3d)?;
        Some(v)
    };
    let v0 = rim_v(boundary_circles[0])?;
    let v1 = rim_v(boundary_circles[1])?;
    let (v_bot, bot_edge, v_top, top_edge) = if v0 < v1 {
        (v0, boundary_circles[0], v1, boundary_circles[1])
    } else {
        (v1, boundary_circles[1], v0, boundary_circles[0])
    };
    if v_top - v_bot < close_tol {
        return None;
    }

    // Collect the rulings: each section must be a Line from one rim to the
    // other at a single u — stored as (u relative to the seam, section).
    let mut rulings: Vec<(f64, SectionEdge)> = Vec::new();
    for sec in sections {
        if !matches!(sec.curve_3d, EdgeCurve::Line) {
            return None;
        }
        let (us, vs) = surface.project_point(sec.start)?;
        let (ue, ve) = surface.project_point(sec.end)?;
        let du = (us - ue + PI).rem_euclid(TAU) - PI;
        if du.abs() > 1e-6 {
            return None;
        }
        let (v_lo, v_hi) = if vs < ve { (vs, ve) } else { (ve, vs) };
        if (v_lo - v_bot).abs() > close_tol || (v_hi - v_top).abs() > close_tol {
            return None;
        }
        let u_rel = (us - seam_u).rem_euclid(TAU);
        // A ruling riding the seam adds no cut beyond the seam itself.
        if u_rel < 1e-6 || (TAU - u_rel) < 1e-6 {
            continue;
        }
        rulings.push((u_rel, sec.clone()));
    }
    if rulings.is_empty() {
        return None;
    }
    rulings.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    if rulings.windows(2).any(|w| w[1].0 - w[0].0 < 1e-6) {
        return None;
    }

    // Cut positions CCW from the seam (u_rel = 0), wrapping back to TAU.
    let mut cuts: Vec<f64> = Vec::with_capacity(rulings.len() + 2);
    cuts.push(0.0);
    cuts.extend(rulings.iter().map(|r| r.0));
    cuts.push(TAU);

    // Vertical edge (ruling or seam) at relative angle `u_rel`, oriented
    // bottom -> top when `up`, top -> bottom otherwise.
    let mk_vertical = |u_rel: f64, up: bool| -> Option<OrientedPCurveEdge> {
        // 3D evaluation wraps the angle; the UV coordinate stays UNWRAPPED
        // (seam_u + u_rel) so it agrees with the rim arcs' monotone pcurves
        // at the u_rel = TAU boundary.
        let u3 = (seam_u + u_rel).rem_euclid(TAU);
        let u = seam_u + u_rel;
        let pa = surface.evaluate(u3, v_bot)?;
        let pb = surface.evaluate(u3, v_top)?;
        let (s3, e3, vs, ve) = if up {
            (pa, pb, v_bot, v_top)
        } else {
            (pb, pa, v_top, v_bot)
        };
        let dir = Vec2::new(0.0, if up { 1.0 } else { -1.0 });
        let pcurve = Curve2D::Line(Line2D::new(Point2::new(u, vs), dir).ok()?);
        // Reuse the matching ruling's pave block so cross-face edge sharing
        // works through resolve_edge_vertices (seam verticals have none).
        let pb_id = rulings
            .iter()
            .find(|r| (r.0 - u_rel).abs() < 1e-9)
            .and_then(|r| r.1.pave_block_id);
        Some(OrientedPCurveEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve,
            start_uv: Point2::new(u, vs),
            end_uv: Point2::new(u, ve),
            start_3d: s3,
            end_3d: e3,
            forward: true,
            source_edge_idx: None,
            pave_block_id: pb_id,
            source_topo_edge: None,
        })
    };

    // Rim arc between two relative angles at height `v`, traversed CCW when
    // `ccw` (bottom rim of an outward cylinder) and CW otherwise. UV runs on
    // the unwrapped angle so each sector's pcurve segment stays monotone.
    let rim_circle = |e: &OrientedPCurveEdge| -> Option<remus_math::curves::Circle3D> {
        match &e.curve_3d {
            EdgeCurve::Circle(c) => Some(c.clone()),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => None,
        }
    };
    let bot_circle = rim_circle(bot_edge)?;
    let top_circle = rim_circle(top_edge)?;
    let mk_arc = |circle: &remus_math::curves::Circle3D,
                  v: f64,
                  a_rel: f64,
                  b_rel: f64,
                  ccw: bool|
     -> Option<OrientedPCurveEdge> {
        let (from, to) = if ccw { (a_rel, b_rel) } else { (b_rel, a_rel) };
        let pa = surface.evaluate((seam_u + from).rem_euclid(TAU), v)?;
        let pb = surface.evaluate((seam_u + to).rem_euclid(TAU), v)?;
        // A stored arc edge spans the CCW range of ITS OWN circle frame from
        // start to end; a traversal running against that frame must carry
        // forward=false so emission un-swaps the vertices (otherwise the
        // edge flips to the complementary arc). The rims' circle frames need
        // not agree with the surface +u direction, so compare tangents.
        let step = if to > from { 1e-4 } else { -1e-4 };
        let near = surface.evaluate((seam_u + from + step).rem_euclid(TAU), v)?;
        let traversal_tan = near - pa;
        let circle_tan = circle.tangent(circle.project(pa));
        let forward = traversal_tan.dot(circle_tan) > 0.0;
        let stored_start = if forward { pa } else { pb };
        let trim_start = circle.project(stored_start);
        let trim = (trim_start, trim_start + (to - from).abs());
        let dir = Vec2::new(if to > from { 1.0 } else { -1.0 }, 0.0);
        let pcurve = Curve2D::Line(Line2D::new(Point2::new(seam_u + from, v), dir).ok()?);
        let curve = EdgeCurve::Circle(circle.clone());
        Some(OrientedPCurveEdge {
            trim: Some(trim),
            curve_3d: curve,
            pcurve,
            start_uv: Point2::new(seam_u + from, v),
            end_uv: Point2::new(seam_u + to, v),
            start_3d: pa,
            end_3d: pb,
            forward,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        })
    };

    // Sector loop orientation must match the original boundary traversal:
    // the bottom rim's traversal direction at the seam decides whether the
    // sector floor runs CCW (+u) or CW (-u).
    let bot_tangent = {
        let c = &bot_circle;
        let t = c.tangent(c.project(bot_edge.start_3d));
        if bot_edge.forward { t } else { -t }
    };
    let du_dir = {
        // Surface partial in +u at the seam/bottom corner.
        let p0 = surface.evaluate(seam_u, v_bot)?;
        let p1 = surface.evaluate(seam_u + 1e-4, v_bot)?;
        (p1 - p0).normalize().ok()?
    };
    let floor_ccw = bot_tangent.dot(du_dir) > 0.0;

    let mut sectors = Vec::with_capacity(cuts.len() - 1);
    for w in cuts.windows(2) {
        let (a, b) = (w[0], w[1]);
        // floor: a->b (CCW) or b->a; then up at the far cut, ceiling back,
        // down at the near cut. Choose edge order so the loop is connected.
        let wire = if floor_ccw {
            vec![
                mk_arc(&bot_circle, v_bot, a, b, true)?,
                mk_vertical(b, true)?,
                mk_arc(&top_circle, v_top, a, b, false)?,
                mk_vertical(a, false)?,
            ]
        } else {
            vec![
                mk_arc(&bot_circle, v_bot, a, b, false)?,
                mk_vertical(a, true)?,
                mk_arc(&top_circle, v_top, a, b, true)?,
                mk_vertical(b, false)?,
            ]
        };
        let interior = surface.evaluate(
            (seam_u + f64::midpoint(a, b)).rem_euclid(TAU),
            f64::midpoint(v_bot, v_top),
        )?;
        sectors.push(SplitSubFace {
            surface: surface.clone(),
            outer_wire: wire,
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(interior),
        });
    }
    Some(sectors)
}

/// Build an `OrientedPCurveEdge` (forward) from a section on this (torus) face.
fn torus_section_to_edge(
    section: &SectionEdge,
    surface: &FaceSurface,
    rank: Rank,
) -> Result<OrientedPCurveEdge, AlgoError> {
    let pcurve = match rank {
        Rank::A => &section.pcurve_a,
        Rank::B => &section.pcurve_b,
    };
    let precomputed = match rank {
        Rank::A => section.start_uv_a.zip(section.end_uv_a),
        Rank::B => section.start_uv_b.zip(section.end_uv_b),
    };
    let (start_uv, end_uv) = match precomputed {
        Some(uv) => uv,
        None => uv_endpoints_from_pcurve(pcurve, section.start, section.end, surface, &[])?,
    };
    Ok(OrientedPCurveEdge {
        curve_3d: section.curve_3d.clone(),
        trim: section.trim,
        pcurve: pcurve.clone(),
        start_uv,
        end_uv,
        start_3d: section.start,
        end_3d: section.end,
        forward: true,
        source_edge_idx: None,
        pave_block_id: section.pave_block_id,
        source_topo_edge: None,
    })
}

/// Arrangement splitter for the `torus ± box` notch family: the box-bounded
/// sector and its complement have a shared surface boundary which, in torus
/// `(θ, φ)` parameter space, is TWO closed loops each wrapping the tube angle
/// `φ` fully (one at each θ-band where the box walls cut the tube partially;
/// the box swallows the whole tube cross-section in between). The two loops
/// partition the torus into complementary annular `u`-bands. Emit both so the
/// later operator-neutral classifier can retain the long band for Cut/Fuse and
/// the short band for Intersect.
///
/// A boundary loop is either a chain of OPEN arcs stitched at shared endpoints
/// (the box family: each wall's oval is split at the box edges) or ONE CLOSED
/// section (a tool face that crosses the tube without touching any of its own
/// edges: a cap plane through the torus axis, an oblique cone wall). A closed
/// section that wraps `φ` is a band separator exactly like a stitched loop;
/// filing it as an inner wire leaves a full periodic outer wire with
/// non-contractible "holes" that the mesher skins over and the integrators
/// misread (fuzz `modifier_ops` crash-71dbb118, 2026-09-17). A closed section
/// that does NOT wrap `φ` (a small tool poking a disc hole) fails the winding
/// check below and defers to the internal-loops path as before.
///
/// Returns `None` (defer to the generic path) unless the sections form exactly
/// two φ-wrapping closed loops. Relies on the FF exact-crossing trim
/// (`trim_torus_oval_to_box_face`) having given open arcs faithful endpoints
/// that share the box-edge crossing vertices.
#[allow(clippy::too_many_arguments)]
pub(super) fn split_torus_band_by_arrangement(
    surface: &FaceSurface,
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    tol: f64,
) -> Result<Option<Vec<SplitSubFace>>, AlgoError> {
    use std::f64::consts::{PI, TAU};
    let FaceSurface::Torus(torus) = surface else {
        return Ok(None);
    };
    // A closed section is a loop on its own; open arcs are stitched below.
    // Whether a closed section is a band separator or a disc hole is decided
    // by the φ-winding check, not here.
    let mut open: Vec<OrientedPCurveEdge> = Vec::new();
    let mut loops: Vec<Vec<OrientedPCurveEdge>> = Vec::new();
    for s in sections {
        let e = torus_section_to_edge(s, surface, rank)?;
        if (s.start - s.end).length() > tol {
            open.push(e);
        } else {
            loops.push(vec![e]);
        }
    }
    if open.len() + loops.len() < 2 {
        return Ok(None);
    }

    // Stitch arcs into closed loops by chaining shared 3D endpoints. The FF
    // exact-crossing trim snaps adjacent arcs to the SAME box-edge crossing
    // (and the arc-split shares the exact midpoint), so a tight tolerance
    // suffices — a loose one could stitch unrelated endpoints into false loops.
    let join_tol = (tol * 100.0).max(tol);
    let mut used = vec![false; open.len()];
    for s0 in 0..open.len() {
        if used[s0] {
            continue;
        }
        used[s0] = true;
        let mut chain = vec![open[s0].clone()];
        loop {
            let tail = chain.last().map_or(chain[0].start_3d, |e| e.end_3d);
            if (tail - chain[0].start_3d).length() < join_tol && chain.len() >= 2 {
                break; // closed
            }
            let nxt = open.iter().enumerate().find_map(|(i, e)| {
                if used[i] {
                    None
                } else if (e.start_3d - tail).length() < join_tol {
                    Some((i, false))
                } else if (e.end_3d - tail).length() < join_tol {
                    Some((i, true))
                } else {
                    None
                }
            });
            match nxt {
                Some((i, rev)) => {
                    used[i] = true;
                    let mut e = open[i].clone();
                    if rev {
                        std::mem::swap(&mut e.start_uv, &mut e.end_uv);
                        std::mem::swap(&mut e.start_3d, &mut e.end_3d);
                        e.forward = !e.forward;
                    }
                    chain.push(e);
                }
                None => break,
            }
        }
        let closed = chain.len() >= 2
            && chain
                .last()
                .is_some_and(|e| (e.end_3d - chain[0].start_3d).length() < join_tol);
        if closed {
            loops.push(chain);
        }
    }

    // The kept band needs exactly two φ-wrapping boundary loops.
    if loops.len() != 2 {
        return Ok(None);
    }
    // Each loop must wrap φ fully: net φ-traversal ≈ ±2π.
    let net_phi = |l: &[OrientedPCurveEdge]| -> f64 {
        let mut phis: Vec<f64> = Vec::new();
        for e in l {
            let (t0, t1) = e.traversal_domain();
            for k in 0..8 {
                let t = t0 + (t1 - t0) * f64::from(k) / 8.0;
                let (_, v) = torus
                    .project_point(e.curve_3d.evaluate_with_endpoints(t, e.start_3d, e.end_3d));
                phis.push(v);
            }
        }
        let mut acc = 0.0;
        for i in 0..phis.len() {
            let d = phis[(i + 1) % phis.len()] - phis[i];
            acc += d - TAU * ((d + PI) / TAU).floor();
        }
        acc
    };
    // Coverage of more than half a period is not sufficient: a closed,
    // non-periodic rim can cover that much parameter space while having zero
    // winding.  Only the actual single-period winding used by this fast path
    // is safe to turn into a full toroidal band.
    let winding_tol = 1.0e-6;
    if loops
        .iter()
        .any(|l| (net_phi(l).abs() - TAU).abs() > winding_tol)
    {
        return Ok(None);
    }

    // Snap each loop's internal junctions to the midpoint of the two meeting
    // endpoints so the loop is internally watertight at the box-edge vertices.
    // A one-edge closed section has no junction: its endpoints are already one
    // vertex, and snapping would collapse them onto each other's midpoint.
    let snap_loop = |l: &mut Vec<OrientedPCurveEdge>| {
        let n = l.len();
        if n < 2 {
            return;
        }
        for i in 0..n {
            let j = (i + 1) % n;
            let mid = l[i].end_3d + (l[j].start_3d - l[i].end_3d) * 0.5;
            l[i].end_3d = mid;
            l[j].start_3d = mid;
        }
    };
    for l in &mut loops {
        snap_loop(l);
    }

    // The loops sit at roughly constant ring angle u (an oblique wall's loop
    // wanders around its mean). Their wrap-safe means, sampled ALONG each edge
    // so a one-edge loop is not judged by its single start vertex, identify
    // the short tool-bounded interval and the complementary long interval
    // without assuming the notch is on +x.
    let loop_mean_u = |l: &[OrientedPCurveEdge]| -> f64 {
        let (mut sx, mut sy) = (0.0, 0.0);
        for e in l {
            let (t0, t1) = e.traversal_domain();
            for k in 0..8 {
                let t = t0 + (t1 - t0) * f64::from(k) / 8.0;
                let (u, _) = torus
                    .project_point(e.curve_3d.evaluate_with_endpoints(t, e.start_3d, e.end_3d));
                sx += u.cos();
                sy += u.sin();
            }
        }
        sy.atan2(sx).rem_euclid(TAU)
    };
    let u0 = loop_mean_u(&loops[0]);
    let u1 = loop_mean_u(&loops[1]);
    // Midpoints of both complementary arcs. The band wraps the tube fully at
    // either interior u, so v = 0 is safely away from the boundary loops.
    let fwd = (u1 - u0).rem_euclid(TAU);
    let (u_long, u_short) = if fwd >= PI {
        (
            (u0 + fwd / 2.0).rem_euclid(TAU),
            (u0 - (TAU - fwd) / 2.0).rem_euclid(TAU),
        )
    } else {
        (
            (u0 - (TAU - fwd) / 2.0).rem_euclid(TAU),
            (u0 + fwd / 2.0).rem_euclid(TAU),
        )
    };

    // Complementary bands traverse each shared separator in opposite senses.
    // For a positive-u interval, its lower-u rim runs down v and its upper
    // rim runs up v, independent of the section chain's initial direction.
    let orient = |index: usize, positive: bool| {
        if (net_phi(&loops[index]) > 0.0) == positive {
            loops[index].clone()
        } else {
            reverse_loop(&loops[index])
        }
    };
    let long_outer = orient(1, fwd >= PI);
    let long_inner = orient(0, fwd < PI);
    Ok(Some(vec![
        SplitSubFace {
            surface: surface.clone(),
            outer_wire: long_outer.clone(),
            inner_wires: vec![long_inner.clone()],
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(torus.evaluate(u_long, 0.0)),
        },
        SplitSubFace {
            surface: surface.clone(),
            outer_wire: reverse_loop(&long_inner),
            inner_wires: vec![reverse_loop(&long_outer)],
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(torus.evaluate(u_short, 0.0)),
        },
    ]))
}

/// Split a face when ALL section edges are interior (don't touch the boundary).
///
/// Groups section edges into closed loops by chaining shared 3D endpoints.
/// Each closed loop produces:
/// - An "inside" sub-face with the loop as outer wire
/// - A reversed copy added as an inner wire (hole) of the "outside" sub-face
///
/// The "outside" sub-face has the original boundary as outer wire with all
/// loops as holes.
///
/// The disc-loop interpretation is only correct for plane faces (and
/// sphere caps). Cylinder/cone laterals are routed to
/// [`split_periodic_face_into_bands`] first and only reach this fallback
/// when the band preconditions don't hold.
#[allow(clippy::too_many_arguments)]
pub(super) fn split_face_with_internal_loops(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    original_inner_wires: &[Vec<OrientedPCurveEdge>],
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    wire_pts: &[Point3],
    tol_3d: f64,
) -> Result<Vec<SplitSubFace>, AlgoError> {
    // Convert each section edge to an OrientedPCurveEdge, preserving the
    // original EdgeCurve (NURBS, Circle, etc.) without polyline approximation.
    let mut forward_edges: Vec<OrientedPCurveEdge> = Vec::new();

    for section in sections {
        let pcurve_on_face = match rank {
            Rank::A => &section.pcurve_a,
            Rank::B => &section.pcurve_b,
        };

        let precomputed = match rank {
            Rank::A => section.start_uv_a.zip(section.end_uv_a),
            Rank::B => section.start_uv_b.zip(section.end_uv_b),
        };
        let (start_uv, end_uv) = match precomputed {
            Some(uv) => uv,
            None => {
                uv_endpoints_from_pcurve(pcurve_on_face, section.start, section.end, surface, &[])?
            }
        };

        forward_edges.push(OrientedPCurveEdge {
            curve_3d: section.curve_3d.clone(),
            trim: section.trim,
            pcurve: pcurve_on_face.clone(),
            start_uv,
            end_uv,
            start_3d: section.start,
            end_3d: section.end,
            forward: true,
            source_edge_idx: None,
            // Preserve the section's pave_block_id so cross-face edge
            // sharing (box face inner wire ↔ cylinder face outer wire)
            // works through `resolve_edge_vertices`'s PaveBlock path.
            pave_block_id: section.pave_block_id,
            source_topo_edge: None,
        });
    }

    let chain_tol = if matches!(surface, FaceSurface::Plane { .. }) {
        super::boundary_weld_band(boundary_edges, tol_3d)
    } else {
        tol_3d * 100.0
    };
    // Group edges into closed loops by chaining: edge.end_3d approx next.start_3d.
    let mut used = vec![false; forward_edges.len()];
    let mut loops: Vec<Vec<OrientedPCurveEdge>> = Vec::new();

    for start_idx in 0..forward_edges.len() {
        if used[start_idx] {
            continue;
        }
        used[start_idx] = true;
        let mut chain = vec![forward_edges[start_idx].clone()];
        let loop_start_3d = chain[0].start_3d;

        loop {
            let last_end = chain.last().map_or(loop_start_3d, |e| e.end_3d);

            // Check if the loop is closed (includes single-edge circles
            // where start ~= end).
            if (last_end - loop_start_3d).length() < chain_tol {
                break;
            }

            // Find the next unused edge connecting to last_end. Section
            // edges arrive with arbitrary orientation (each face-pair
            // emits its own direction), so reversed matches are accepted
            // and flipped into chain order.
            let next = forward_edges.iter().enumerate().find_map(|(i, e)| {
                if used[i] {
                    None
                } else if (e.start_3d - last_end).length() < chain_tol {
                    Some((i, false))
                } else if (e.end_3d - last_end).length() < chain_tol {
                    Some((i, true))
                } else {
                    None
                }
            });

            if let Some((idx, rev)) = next {
                used[idx] = true;
                let mut e = forward_edges[idx].clone();
                if rev {
                    std::mem::swap(&mut e.start_uv, &mut e.end_uv);
                    std::mem::swap(&mut e.start_3d, &mut e.end_3d);
                    e.forward = !e.forward;
                }
                chain.push(e);
            } else {
                break; // Can't continue -- open chain.
            }
        }

        // Accept only closed chains (single-edge circles or multi-edge
        // closed loops). An open chain is dropped, but not silently: this
        // path is taken only when every section end lies inside the face, so
        // the chain's loose ends sit in the face interior and the section set
        // there is incomplete. Dropping it is often harmless (a stray arc
        // whose face classifies the same either side), yet it also kept a
        // swept tube whole under an annular cutter (#1242) and a holed
        // block's hole wall in a torus intersection (#1244). Record it in the
        // operation's `SectionDropScope`.
        let chain_end = chain.last().map_or(loop_start_3d, |e| e.end_3d);
        if (chain_end - loop_start_3d).length() < chain_tol {
            loops.push(chain);
        } else {
            log::debug!(
                "split_face_with_internal_loops: face {face_id:?} drops an open section chain \
                 of {} edge(s) ({loop_start_3d:?} .. {chain_end:?})",
                chain.len()
            );
            crate::gfa::note_dropped_open_section_chain();
        }
    }

    log::debug!(
        "split_face_with_internal_loops: face {face_id:?} {} sections -> {} loops (sizes {:?})",
        sections.len(),
        loops.len(),
        loops.iter().map(Vec::len).collect::<Vec<_>>()
    );

    // This emitter gives each loop a disc. A loop winding either
    // period of a ring torus cannot bound one, even if another section
    // on the same face really is a disc. In particular two winding rims
    // and a separate pocket bypass the two-rim band splitter. Decline
    // that partition so a disjoint input can be cut by component.
    if let FaceSurface::Torus(torus) = surface
        && torus.major_radius() > torus.minor_radius()
        && loops.iter().any(|edges| {
            let trims = edges.iter().map(|e| (&e.curve_3d, e.traversal_domain()));
            crate::pave_filler::phase_ff::torus_section_winding(torus, trims) != Some((0, 0))
        })
    {
        return Err(AlgoError::ClassificationFailed(
            "unresolved torus disc winding".into(),
        ));
    }

    // Deepened-opening union: a later cut's internal loop can OVERLAP an
    // existing inner wire (the cutter re-opens an area an earlier cut already
    // opened, offset slightly — the snapClip slot stack's 0.01 ledge margins).
    // Emitting loop and hole as independent wires double-covers the overlap
    // band: both rims stay as unpaired edges and the collinear band pieces
    // trace twice. Merge each such pair instead: the frame keeps ONE union
    // outline, and the removable disc is bounded by the loop pieces outside
    // the hole plus the hole pieces inside the loop.
    let mut consumed_holes: DetHashSet<usize> = DetHashSet::default();
    let mut union_hole_by_loop: Vec<Option<Vec<OrientedPCurveEdge>>> = vec![None; loops.len()];
    // Pre-existing holes that lie ENTIRELY inside an internal loop, per loop.
    let mut nested_holes_by_loop: Vec<Vec<usize>> = vec![Vec::new(); loops.len()];
    let mut nested_holes: DetHashSet<usize> = DetHashSet::default();
    // Interior probe for a disc sub-face that owns nested holes (its centroid
    // would land in the hole, not on the surviving annulus).
    let mut nested_interior_by_loop: Vec<Option<Point3>> = vec![None; loops.len()];
    if let FaceSurface::Plane { normal, .. } = surface {
        // Stored UVs on hole wires can be fitted in a foreign frame; build ONE
        // local frame and project every 3D endpoint through it for all 2D
        // tests (the pcurve-convention lesson).
        let frame = PlaneFrame::from_plane_face(*normal, wire_pts);
        for (li, loop_edges) in loops.iter_mut().enumerate() {
            let mut hit: Option<usize> = None;
            for (hi, hole) in original_inner_wires.iter().enumerate() {
                if consumed_holes.contains(&hi) {
                    continue;
                }
                if internal_loop_hole_interact(loop_edges, hole, &frame, tol_3d) {
                    if hit.is_some() {
                        hit = None; // >1 overlapping hole: bail to current behavior
                        break;
                    }
                    hit = Some(hi);
                }
            }
            if let Some(hi) = hit
                && let Some((disc, union_hole)) = union_internal_loop_with_hole(
                    loop_edges,
                    &original_inner_wires[hi],
                    &frame,
                    tol_3d,
                )
            {
                *loop_edges = disc;
                union_hole_by_loop[li] = Some(union_hole);
                consumed_holes.insert(hi);
            }
        }

        // Re-bored opening: a pre-existing hole can sit ENTIRELY inside a new
        // internal loop (widening a bore from r=3 to r=5 puts the old rim
        // circle strictly inside the new one). Such a hole belongs to the
        // region the loop carves out, not to the surrounding remainder —
        // it is the inner boundary of the annulus being removed.
        //
        // Keeping it on the remainder strands the old rim on a single face:
        // the cylindrical wall that used to pair with it is gone, so the shell
        // is no longer closed. Volume and relaxed validation both miss this
        // (the old disc is contained in the new one, so the redundant hole
        // subtracts no area), but the exported solid is not watertight.
        //
        // The union pass above only handles PARTIAL overlap and is Line-only,
        // so a circular rim never reaches it. This containment test is
        // arc-true: loops are sampled through the face frame, so a hole
        // bounded by a single closed circle is compared against its real
        // outline rather than its degenerate start/end chord.
        //
        // Nested loops (two coaxial rim circles around a ring gear's tooth
        // outline) all enclose the hole; it bounds the INNERMOST one, the
        // smallest enclosing loop, and the outer loops' regions are rings
        // around that loop instead.
        let loop_polys: Vec<Vec<Point2>> = loops
            .iter()
            .map(|loop_edges| super::sampling::sample_wire_loop_uv_via_frame(loop_edges, &frame))
            .collect();
        let loop_areas: Vec<f64> = loop_polys
            .iter()
            .map(|lp| super::super::classify_2d::signed_area_2d(lp).abs())
            .collect();
        for (hi, hole) in original_inner_wires.iter().enumerate() {
            if consumed_holes.contains(&hi) {
                continue;
            }
            let hp = super::sampling::sample_wire_loop_uv_via_frame(hole, &frame);
            if hp.len() < 3 {
                continue;
            }
            // Every sampled point inside — a hole merely touching or
            // straddling the loop is left to the existing behaviour.
            let innermost = loop_polys
                .iter()
                .enumerate()
                .filter(|(_, lp)| {
                    lp.len() >= 3
                        && hp
                            .iter()
                            .all(|&p| super::super::classify_2d::point_in_polygon_2d(p, lp))
                })
                .min_by(|(a, _), (b, _)| loop_areas[*a].total_cmp(&loop_areas[*b]))
                .map(|(li, _)| li);
            if let Some(li) = innermost {
                nested_holes_by_loop[li].push(hi);
                nested_holes.insert(hi);
            }
        }
        for (li, loop_edges) in loops.iter().enumerate() {
            if !nested_holes_by_loop[li].is_empty() {
                nested_interior_by_loop[li] = Some(
                    annulus_interior_3d(
                        loop_edges,
                        &nested_holes_by_loop[li]
                            .iter()
                            .map(|&hi| &original_inner_wires[hi])
                            .collect::<Vec<_>>(),
                        &frame,
                    )
                    .ok_or_else(|| {
                        AlgoError::FaceSplitFailed(
                            "planar region with existing holes has no qualified interior probe"
                                .into(),
                        )
                    })?,
                );
            }
        }
    }

    let mut result = Vec::new();

    // For each closed loop: create an "inside" sub-face.
    // The loop winding determines which region of the face is enclosed.
    // We want the SMALLER region (the Steinmetz lobe), so check signed area
    // in UV and reverse if the loop encloses the larger region.
    let mut all_holes: Vec<Vec<OrientedPCurveEdge>> = Vec::new();
    for (li, loop_edges) in loops.iter_mut().enumerate() {
        // Compute signed area in UV. For single-edge closed curves
        // (circles), sample points along the pcurve since start_uv ~= end_uv
        // gives zero area with just the endpoints.
        let signed_area = if let [edge] = loop_edges.as_slice()
            && matches!(edge.curve_3d, EdgeCurve::Circle(_))
            && original_inner_wires.is_empty()
            && let Some(normal) = (if is_sphere_equator_partition(surface, boundary_edges, tol_3d) {
                sphere_boundary_normal(boundary_edges)
            } else if reversed {
                cavity_chart_normal(surface, boundary_edges, &edge.curve_3d, tol_3d)
            } else {
                None
            })
            && let Some(area) = sphere_loop_projected_area(loop_edges, normal)
            && area.abs() > tol_3d * tol_3d
        {
            // Longitude folds at a pole, so the UV area cannot orient a
            // complete circle through one. Read the loop in the hemisphere's
            // orthographic chart instead, as the collar arrangement does: a
            // negative area is reversed below, so the disc winds like the
            // face's own stored boundary. That boundary carries the parent's
            // sense whether or not the face is flagged reversed, and the hole
            // built from the disc's reverse opposes it across the shared rim.
            area
        } else if loop_edges.len() == 1 {
            // For single-edge closed curves (circles), sample UV points
            // along the 3D curve and project to UV. The pcurve evaluation
            // gives proper UV coordinates for the full circle.
            let edge = &loop_edges[0];
            let n = 32;
            let mut area = 0.0;
            for k in 0..n {
                #[allow(clippy::cast_precision_loss)]
                let t_cur = k as f64 / n as f64;
                #[allow(clippy::cast_precision_loss)]
                let t_next = (k + 1) as f64 / n as f64;
                let uv0 = edge.pcurve.evaluate(t_cur);
                let uv1 = edge.pcurve.evaluate(t_next);
                area += (uv1.x() - uv0.x()) * (uv1.y() + uv0.y());
            }
            area
        } else {
            let mut area = 0.0;
            for edge in loop_edges.iter() {
                area +=
                    (edge.end_uv.x() - edge.start_uv.x()) * (edge.end_uv.y() + edge.start_uv.y());
            }
            area
        };
        // PLANE faces: normalize the disc's outer wire to the face-wire
        // convention — effective winding CCW about the effective normal.
        // The trapezoid form Σ(x1−x0)(y1+y0) is NEGATIVE for a CCW loop,
        // and the plane frame is right-handed with the stored normal, so
        // the stored winding must be CCW for an unreversed parent and CW
        // for a reversed one. The hole built from its reverse below then
        // lands effective-CW automatically, opposing both the disc and
        // the flipped tool walls that share its edges (the coplanar
        // pocket-cut orientation defect). Non-planar faces keep the
        // historic CW normalization: the periodic lateral-face machinery
        // (seam handling, window cuts) is calibrated to it.
        let is_plane = matches!(surface, FaceSurface::Plane { .. });
        let want_ccw = is_plane && !reversed;
        let is_ccw = signed_area < 0.0;
        if is_ccw != want_ccw {
            loop_edges.reverse();
            for edge in loop_edges.iter_mut() {
                std::mem::swap(&mut edge.start_uv, &mut edge.end_uv);
                std::mem::swap(&mut edge.start_3d, &mut edge.end_3d);
                edge.forward = !edge.forward;
            }
        }

        // Compute the interior point for the disc sub-face.
        // For closed section curves (circles) that form internal loops,
        // the interior point on the plane can land ON the opposing solid's
        // coplanar boundary face, causing ambiguous ray-cast classification.
        // Offset the point slightly along the face normal to break the tie.
        let disc_interior = {
            // Sample 3D points along every loop edge to find the loop's
            // centroid (the circle center for single-circle loops, the
            // polygon centroid for multi-Line footprint loops).
            let n_samples = 16;
            let mut sum = remus_math::vec::Vec3::new(0.0, 0.0, 0.0);
            let mut count = 0_usize;
            for edge in loop_edges.iter() {
                // The arc the use covers: `domain()` is the counter-clockwise
                // arc between the traversal endpoints, the complement of a
                // clockwise use.
                let (t0, t1) = edge.traversal_domain();
                for k in 0..n_samples {
                    #[allow(clippy::cast_precision_loss)]
                    let t = t0 + (t1 - t0) * (k as f64 / n_samples as f64);
                    let pt = edge
                        .curve_3d
                        .evaluate_with_endpoints(t, edge.start_3d, edge.end_3d);
                    sum += remus_math::vec::Vec3::new(pt.x(), pt.y(), pt.z());
                    count += 1;
                }
            }
            #[allow(clippy::cast_precision_loss)]
            let centroid = Point3::new(
                sum.x() / count as f64,
                sum.y() / count as f64,
                sum.z() / count as f64,
            );
            // With nested holes the sub-face is an annulus, and the loop
            // centroid falls in the hole rather than on the kept material.
            // On a cylinder, cone or sphere wall a loop's centroid lies off the
            // wall (inside the bore or ball), where it says nothing about the
            // region it bounds: search the loop's own region instead (#1790).
            let centroid = nested_interior_by_loop[li]
                .or_else(|| cylinder_cone_loop_interior(surface, loop_edges))
                .or_else(|| sphere_closed_loop_interior(surface, loop_edges))
                .or_else(|| torus_closed_loop_interior(surface, loop_edges))
                .unwrap_or(centroid);
            // On a plane the centroid of a loop that is not convex (a section
            // rectangle notched by a dimple's circular arc) can lie outside
            // it, in the notch, and the disc would be classified from the
            // material beside it. Keep the centroid when it lies inside the
            // loop; otherwise take an interior point of the loop's polygon.
            let centroid = if let (FaceSurface::Plane { normal, .. }, None) =
                (surface, &nested_interior_by_loop[li])
            {
                super::sampling::plane_loop_interior(*normal, wire_pts, loop_edges, centroid)
            } else {
                centroid
            };
            // Offset along the face normal by a small amount to ensure
            // the point is clearly inside the opposing solid (not on the
            // coplanar boundary). Use the surface normal direction.
            let normal_offset = match &surface {
                FaceSurface::Plane { normal, .. } => {
                    let unit = normal.normalize()?;
                    let n = if reversed { -unit } else { unit };
                    // Offset INTO the solid (opposite to the face normal).
                    remus_math::vec::Vec3::new(-n.x(), -n.y(), -n.z()) * 1e-6
                }
                FaceSurface::Nurbs(_)
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => remus_math::vec::Vec3::new(0.0, 0.0, 0.0),
            };
            Point3::new(
                centroid.x() + normal_offset.x(),
                centroid.y() + normal_offset.y(),
                centroid.z() + normal_offset.z(),
            )
        };

        // The loop as outer wire of the inside sub-face, carrying any
        // pre-existing holes it encloses (a re-bored opening's old rim).
        result.push(SplitSubFace {
            surface: surface.clone(),
            outer_wire: loop_edges.clone(),
            inner_wires: nested_holes_by_loop[li]
                .iter()
                .map(|&hi| original_inner_wires[hi].clone())
                .collect(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(disc_interior),
        });

        // Build the outside sub-face's hole: the merged union outline when
        // this loop consumed an overlapping pre-existing hole, otherwise the
        // reversed loop. The reversal opposes the disc's winding (hole opposes
        // outer, per the B-rep convention the validator enforces: a shared
        // edge must be used once forward and once reversed).
        let mut hole: Vec<OrientedPCurveEdge> = if let Some(u) = union_hole_by_loop[li].take() {
            // Normalize to hole winding: effective-CW about the effective
            // normal, i.e. stored CW (positive trapezoid area) for an
            // unreversed parent, stored CCW for a reversed one.
            let area: f64 = u
                .iter()
                .map(|e| (e.end_uv.x() - e.start_uv.x()) * (e.end_uv.y() + e.start_uv.y()))
                .sum();
            let mut u = u;
            if (area < 0.0) != reversed {
                u.reverse();
                for edge in &mut u {
                    std::mem::swap(&mut edge.start_uv, &mut edge.end_uv);
                    std::mem::swap(&mut edge.start_3d, &mut edge.end_3d);
                    edge.forward = !edge.forward;
                }
            }
            u
        } else {
            loop_edges
                .iter()
                .rev()
                .map(|e| OrientedPCurveEdge {
                    curve_3d: e.curve_3d.clone(),
                    trim: e.trim,
                    pcurve: e.pcurve.clone(),
                    start_uv: e.end_uv,
                    end_uv: e.start_uv,
                    start_3d: e.end_3d,
                    end_3d: e.start_3d,
                    forward: !e.forward,
                    source_edge_idx: None,
                    pave_block_id: None,
                    source_topo_edge: None,
                })
                .collect()
        };
        // Verify hole is closed.
        if let (Some(first), Some(last)) = (hole.first(), hole.last())
            && (last.end_3d - first.start_3d).length() < tol_3d * 100.0
        {
            // The hole must oppose the disc: a shared edge used twice in the
            // same direction fails orientation validation. The reversal above
            // opposes the disc's normalized winding — except when the disc
            // normalization already reversed the loop (it enclosed the larger
            // region): then disc and hole end up same-handed. Detect that on
            // single-edge circles (multi-edge loops chain by position and
            // cannot mismatch this way): when the hole's edge direction
            // matches the disc's, flip the hole back. This is structural
            // (same-handed loops on the two sub-faces), not diagnostic: the
            // fuse of a converted barrel with an overlapping slab left its
            // section disc as a zero-area degenerate (outer and hole the
            // same circle same-handed), collapsing the whole slab bottom to
            // 2-triangle walls and losing ~200 units³.
            if hole.len() == 1 && loop_edges.len() == 1 && hole[0].forward == loop_edges[0].forward
            {
                let e = &mut hole[0];
                std::mem::swap(&mut e.start_uv, &mut e.end_uv);
                std::mem::swap(&mut e.start_3d, &mut e.end_3d);
                e.forward = !e.forward;
                log::debug!("HOLEFLIP face={face_id:?} flipped hole to oppose disc");
            }
            all_holes.push(hole);
        }
    }

    // Nested section contours are adjacent material regions, not independent
    // holes in the remainder. A glyph counter, for example, bounds an island
    // on the slab inside the glyph's contact footprint. Attach each contour
    // to its immediate enclosing region, preserving the exact curve uses.
    if let FaceSurface::Plane { normal, .. } = surface
        && result.len() > 1
        && all_holes.len() == result.len()
    {
        nest_internal_plane_regions(
            &mut result,
            &mut all_holes,
            &PlaneFrame::from_plane_face(*normal, wire_pts),
            if reversed { -*normal } else { *normal },
        )?;
    }

    // For all-Line hole loops, compute the frame interior point in 3D:
    // midway between the longest outer boundary edge's midpoint and its
    // projection onto the hole polyline. The UV-based hole avoidance in
    // `interior_point_3d` can miss multi-Line holes (sampled hole polygon
    // in a mismatched frame), which classifies the frame as inside the
    // opposing solid and silently drops the whole cap.
    let all_line_holes = !all_holes.is_empty()
        && all_holes
            .iter()
            .flatten()
            .all(|e| matches!(e.curve_3d, EdgeCurve::Line));
    let frame_interior = if all_line_holes {
        boundary_edges
            .iter()
            .map(|e| {
                let mid = e.start_3d + (e.end_3d - e.start_3d) * 0.5;
                ((e.end_3d - e.start_3d).length(), mid)
            })
            .max_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal))
            .map(|(_, outer_mid)| {
                let mut nearest: Option<(f64, Point3)> = None;
                for e in all_holes.iter().flatten() {
                    let dir = e.end_3d - e.start_3d;
                    let len2 = dir.dot(dir);
                    let t = if len2 > 1e-18 {
                        ((outer_mid - e.start_3d).dot(dir) / len2).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    let foot = e.start_3d + dir * t;
                    let d = (foot - outer_mid).length();
                    if nearest.is_none_or(|(dn, _)| d < dn) {
                        nearest = Some((d, foot));
                    }
                }
                match nearest {
                    Some((_, hp)) => outer_mid + (hp - outer_mid) * 0.5,
                    None => outer_mid,
                }
            })
    } else {
        None
    };

    // The "outside" sub-face: original boundary with all loops as holes.
    // Pre-existing holes (from earlier boolean operations) stay with the
    // outside sub-face — dropping them would leave the faces ringing those
    // holes with free edges. Holes consumed by a deepened-opening union are
    // already represented by their union outline.
    // Holes nested inside an internal loop have moved to that loop's sub-face.
    all_holes.extend(
        original_inner_wires
            .iter()
            .enumerate()
            .filter(|(hi, _)| !consumed_holes.contains(hi) && !nested_holes.contains(hi))
            .map(|(_, h)| h.clone()),
    );
    let remainder = SplitSubFace {
        surface: surface.clone(),
        outer_wire: boundary_edges.to_vec(),
        inner_wires: all_holes,
        reversed,
        parent: face_id,
        rank,
        precomputed_interior: frame_interior,
    };
    // A curved analytic lateral remainder (cylinder/cone) keeps its hole loops
    // as CURVED edges (e.g. the closed ellipses where two perpendicular
    // cylinders cross), so the all-Line `frame_interior` heuristic above leaves
    // `precomputed_interior` unset. Without it the classifier falls back to
    // sampling the WHOLE parent face — which lands at the axial midpoint inside
    // a lens hole and misclassifies the remainder (a Fuse then drops the entire
    // wall). The generic UV hole-avoidance can't help either: each lens loop is
    // a single closed edge with a degenerate start/end UV, so it forms no usable
    // hole polygon. Sample the wall on a (u,v) grid and pick the point whose
    // nearest 3D distance to every hole loop is greatest — guaranteed on the
    // kept wall, away from every lens.
    let mut remainder = remainder;
    // A recognized exact-rational cylinder wall carried as NURBS needs the
    // same off-hole interior as an analytic lateral: the loop is a single
    // closed fitted edge with a degenerate UV footprint, so the generic UV
    // hole-avoidance cannot place the remainder's probe. Like the analytic
    // path, sample the wall chart on a (u, v) grid and pick the point whose
    // nearest 3D distance to every hole loop is greatest.
    if remainder.precomputed_interior.is_none() && !remainder.inner_wires.is_empty() {
        remainder.precomputed_interior = match &remainder.surface {
            FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => {
                cylinder_cone_remainder_interior(&remainder)
            }
            FaceSurface::Nurbs(nurbs)
                if crate::pave_filler::helpers::rational_cylinder_wall(
                    nurbs,
                    remus_math::tolerance::Tolerance::new(),
                )
                .is_some() =>
            {
                converted_wall_remainder_interior(&remainder)
            }
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => None,
        };
    }
    if matches!(remainder.surface, FaceSurface::Torus(_))
        && remainder.outer_wire.iter().all(|edge| {
            matches!(edge.curve_3d, EdgeCurve::Line)
                && (edge.start_3d - edge.end_3d).length() < tol_3d
        })
        && !remainder.inner_wires.is_empty()
    {
        remainder.precomputed_interior = torus_remainder_interior(&remainder);
        if let Some(boundary) = torus_remainder_seams(&remainder)? {
            remainder.outer_wire = boundary;
        }
    }
    result.push(remainder);

    Ok(result)
}

/// A full torus's seam point is not an interior witness after a pocket is cut.
/// Search the doubly periodic carrier outside every contractible hole instead.
fn torus_remainder_interior(remainder: &SplitSubFace) -> Option<Point3> {
    use std::f64::consts::{PI, TAU};
    let mut polygons = Vec::new();
    let mut boundary = Vec::new();
    for hole in &remainder.inner_wires {
        let mut points = Vec::new();
        for edge in hole {
            for k in 0..32 {
                let p = super::super::pcurve_compute::evaluate_edge_at_t(
                    &edge.curve_3d,
                    edge.start_3d,
                    edge.end_3d,
                    edge.traversal_domain(),
                    f64::from(k) / 32.0,
                );
                let (u, v) = remainder.surface.project_point(p)?;
                points.push(Point2::new(u, v));
                boundary.push(p);
            }
        }
        points.push(*points.first()?);
        super::super::pcurve_compute::unwrap_periodic_params_pub(&mut points, Some(TAU), Some(TAU));
        let first = points[0];
        let last = *points.last()?;
        if (last.x() - first.x()).abs() > PI || (last.y() - first.y()).abs() > PI {
            return None;
        }
        let center = Point2::new(
            f64::midpoint(
                points.iter().map(|p| p.x()).fold(f64::INFINITY, f64::min),
                points
                    .iter()
                    .map(|p| p.x())
                    .fold(f64::NEG_INFINITY, f64::max),
            ),
            f64::midpoint(
                points.iter().map(|p| p.y()).fold(f64::INFINITY, f64::min),
                points
                    .iter()
                    .map(|p| p.y())
                    .fold(f64::NEG_INFINITY, f64::max),
            ),
        );
        polygons.push((points, center));
    }
    let mut best: Option<(f64, Point3)> = None;
    for iu in 0..24 {
        for iv in 0..24 {
            let u = TAU * (f64::from(iu) + 0.5) / 24.0;
            let v = TAU * (f64::from(iv) + 0.5) / 24.0;
            if polygons.iter().any(|(polygon, center)| {
                let query = Point2::new(
                    u + TAU * ((center.x() - u) / TAU).round(),
                    v + TAU * ((center.y() - v) / TAU).round(),
                );
                super::super::classify_2d::point_in_polygon_2d(query, polygon)
            }) {
                continue;
            }
            let point = remainder.surface.evaluate(u, v)?;
            let clearance = boundary
                .iter()
                .map(|&p| (p - point).length())
                .fold(f64::INFINITY, f64::min);
            if best.is_none_or(|(distance, _)| clearance > distance) {
                best = Some((clearance, point));
            }
        }
    }
    best.map(|(_, point)| point)
}

/// Give the fundamental polygon real circular seams so sliver cleanup cannot
/// discard a torus remainder. Quarter arcs keep opposite arcs distinguishable
/// under the assembler's endpoint-based edge sharing.
fn torus_remainder_seams(
    remainder: &SplitSubFace,
) -> Result<Option<Vec<OrientedPCurveEdge>>, AlgoError> {
    use std::f64::consts::{FRAC_PI_2, TAU};
    let FaceSurface::Torus(torus) = &remainder.surface else {
        return Ok(None);
    };
    let mut us = Vec::new();
    let mut vs = Vec::new();
    for edge in remainder.inner_wires.iter().flatten() {
        for k in 0..32 {
            let point = super::super::pcurve_compute::evaluate_edge_at_t(
                &edge.curve_3d,
                edge.start_3d,
                edge.end_3d,
                edge.traversal_domain(),
                f64::from(k) / 32.0,
            );
            let (u, v) = torus.project_point(point);
            us.push(u);
            vs.push(v);
        }
    }
    if us.is_empty() {
        return Ok(None);
    }
    let (u_min, u_span) = covered_u_interval(&us);
    let (v_min, v_span) = covered_u_interval(&vs);
    if u_span >= TAU - 1e-4 || v_span >= TAU - 1e-4 {
        return Ok(None);
    }
    let u = u_min + (u_span + TAU) * 0.5;
    let v = v_min + (v_span + TAU) * 0.5;
    let radial = torus.x_axis() * u.cos() + torus.y_axis() * u.sin();
    let axis = torus.z_axis();
    let major = remus_math::curves::Circle3D::new_with_ref(
        torus.center() + axis * (torus.minor_radius() * v.sin()),
        axis,
        torus.major_radius() + torus.minor_radius() * v.cos(),
        radial,
    )?;
    let minor = remus_math::curves::Circle3D::new_with_ref(
        torus.center() + radial * torus.major_radius(),
        radial.cross(axis),
        torus.minor_radius(),
        radial * v.cos() + axis * v.sin(),
    )?;
    let mut rings = Vec::new();
    for circle in [major, minor] {
        let mut ring = Vec::new();
        for i in 0..4 {
            let start = f64::from(i) * FRAC_PI_2;
            let end = f64::from(i + 1) * FRAC_PI_2;
            let start_3d = circle.evaluate(start);
            let end_3d = circle.evaluate(end);
            let curve = EdgeCurve::Circle(circle.clone());
            let pcurve = super::super::pcurve_compute::compute_pcurve_on_surface_in_domain(
                &curve,
                start_3d,
                end_3d,
                (start, end),
                &remainder.surface,
                &[],
                None,
            )?;
            let (su, sv) = torus.project_point(start_3d);
            let (eu, ev) = torus.project_point(end_3d);
            ring.push(OrientedPCurveEdge {
                curve_3d: curve,
                trim: Some((start, end)),
                pcurve,
                start_uv: Point2::new(su, sv),
                end_uv: Point2::new(eu, ev),
                start_3d,
                end_3d,
                forward: true,
                source_edge_idx: None,
                pave_block_id: None,
                source_topo_edge: None,
            });
        }
        rings.push(ring);
    }
    let mut boundary = rings[0].clone();
    boundary.extend(rings[1].clone());
    boundary.extend(reverse_loop(&rings[0]));
    boundary.extend(reverse_loop(&rings[1]));
    Ok(Some(boundary))
}

/// Partition nested planar contours into their immediate enclosing regions.
#[cfg_attr(target_arch = "wasm32", inline(never))]
fn nest_internal_plane_regions(
    regions: &mut [SplitSubFace],
    remainder_holes: &mut Vec<Vec<OrientedPCurveEdge>>,
    frame: &PlaneFrame,
    effective_normal: remus_math::vec::Vec3,
) -> Result<(), AlgoError> {
    let polygons: Vec<_> = regions
        .iter()
        .map(|region| super::sampling::sample_wire_loop_uv_via_frame(&region.outer_wire, frame))
        .collect();
    let areas: Vec<_> = polygons
        .iter()
        .map(|polygon| super::super::classify_2d::signed_area_2d(polygon).abs())
        .collect();
    let parents: Vec<_> = polygons
        .iter()
        .enumerate()
        .map(|(child, polygon)| {
            polygons
                .iter()
                .enumerate()
                .filter(|(parent, outer)| {
                    areas[*parent] > areas[child]
                        && super::loop_containment(polygon, outer) == super::LoopContainment::Nested
                })
                .min_by(|(a, _), (b, _)| areas[*a].total_cmp(&areas[*b]))
                .map(|(parent, _)| parent)
        })
        .collect();
    let normal = effective_normal.normalize()?;
    let mut probes = vec![None; regions.len()];
    for (index, region) in regions.iter().enumerate() {
        if parents.contains(&Some(index)) {
            let holes: Vec<_> = region
                .inner_wires
                .iter()
                .chain(parents.iter().enumerate().filter_map(|(child, parent)| {
                    (*parent == Some(index)).then_some(&remainder_holes[child])
                }))
                .collect();
            let point =
                annulus_interior_3d(&region.outer_wire, &holes, frame).ok_or_else(|| {
                    AlgoError::FaceSplitFailed(
                        "nested planar region has no qualified interior probe".into(),
                    )
                })?;
            probes[index] = Some(point - normal * 1e-6);
        }
    }
    for (child, parent) in parents.iter().enumerate() {
        if let Some(parent) = parent {
            regions[*parent]
                .inner_wires
                .push(remainder_holes[child].clone());
        }
    }
    for (region, probe) in regions.iter_mut().zip(probes) {
        if probe.is_some() {
            region.precomputed_interior = probe;
        }
    }
    let mut index = 0;
    remainder_holes.retain(|_| {
        let root = parents[index].is_none();
        index += 1;
        root
    });
    Ok(())
}

/// True when an internal section loop and a pre-existing inner wire (both
/// all-Line, in UV) overlap: a proper edge crossing, a vertex of one strictly
/// inside the other, or a collinear edge-overlap span. Disjoint pairs return
/// false and keep the independent-wires behavior.
/// Pick a 3D point on the annulus between an internal loop and the holes
/// nested inside it.
///
/// The loop's centroid is not usable here — for a re-bored opening it lands
/// inside the nested hole, and classification would then read the wrong
/// region. Walk the loop's own outline instead: for each sampled boundary
/// point take the midpoint toward the nearest nested-hole sample, which lies
/// across the annulus, and keep the first candidate that is genuinely inside
/// the loop and outside every hole.
///
/// Returns `None` when no candidate qualifies, leaving the caller's centroid
/// in place rather than inventing a probe.
fn annulus_interior_3d(
    loop_edges: &[OrientedPCurveEdge],
    holes: &[&Vec<OrientedPCurveEdge>],
    frame: &PlaneFrame,
) -> Option<Point3> {
    const SAMPLES: usize = 24;
    let sample_3d = |edges: &[OrientedPCurveEdge]| -> Vec<Point3> {
        let mut pts = Vec::new();
        for e in edges {
            let (s3, e3) = if e.forward {
                (e.start_3d, e.end_3d)
            } else {
                (e.end_3d, e.start_3d)
            };
            let (t0, t1) = e.native_domain();
            for k in 0..SAMPLES {
                #[allow(clippy::cast_precision_loss)]
                let t = (t1 - t0).mul_add(k as f64 / SAMPLES as f64, t0);
                pts.push(e.curve_3d.evaluate_with_endpoints(t, s3, e3));
            }
        }
        pts
    };

    let loop_pts = sample_3d(loop_edges);
    let hole_pts: Vec<Point3> = holes.iter().flat_map(|h| sample_3d(h)).collect();
    if loop_pts.is_empty() || hole_pts.is_empty() {
        return None;
    }

    let loop_uv = super::sampling::sample_wire_loop_uv_via_frame(loop_edges, frame);
    let hole_uvs: Vec<Vec<Point2>> = holes
        .iter()
        .map(|h| super::sampling::sample_wire_loop_uv_via_frame(h, frame))
        .collect();

    for p in &loop_pts {
        let Some(q) = hole_pts.iter().min_by(|a, b| {
            (**a - *p)
                .length()
                .partial_cmp(&(**b - *p).length())
                .unwrap_or(std::cmp::Ordering::Equal)
        }) else {
            continue;
        };
        let mid = *p + (*q - *p) * 0.5;
        let uv = frame.project(mid);
        if super::super::classify_2d::point_in_polygon_2d(uv, &loop_uv)
            && !hole_uvs
                .iter()
                .any(|hp| super::super::classify_2d::point_in_polygon_2d(uv, hp))
        {
            return Some(mid);
        }
    }
    None
}

fn internal_loop_hole_interact(
    loop_edges: &[OrientedPCurveEdge],
    hole: &[OrientedPCurveEdge],
    frame: &PlaneFrame,
    tol: f64,
) -> bool {
    let all_line =
        |es: &[OrientedPCurveEdge]| es.iter().all(|e| matches!(e.curve_3d, EdgeCurve::Line));
    if !all_line(loop_edges) || !all_line(hole) {
        return false;
    }
    let segs = |es: &[OrientedPCurveEdge]| -> Vec<(Point2, Point2)> {
        es.iter()
            .map(|e| (frame.project(e.start_3d), frame.project(e.end_3d)))
            .collect()
    };
    let (ls, hs) = (segs(loop_edges), segs(hole));
    let lp: Vec<Point2> = ls.iter().map(|s| s.0).collect();
    let hp: Vec<Point2> = hs.iter().map(|s| s.0).collect();
    // Weld-band proximity (100x the exact tolerance): junctions between two
    // independently minted openings agree only to weld scale, not 1e-7.
    let eps = tol * 100.0;
    for &(a0, a1) in &ls {
        for &(b0, b1) in &hs {
            let (rx, ry) = (a1.x() - a0.x(), a1.y() - a0.y());
            let (sx, sy) = (b1.x() - b0.x(), b1.y() - b0.y());
            let denom = rx.mul_add(sy, -(ry * sx));
            let scale = (rx.hypot(ry) * sx.hypot(sy)).max(f64::MIN_POSITIVE);
            if denom.abs() > 1e-9 * scale {
                let (qx, qy) = (b0.x() - a0.x(), b0.y() - a0.y());
                let t = qx.mul_add(sy, -(qy * sx)) / denom;
                let u = qx.mul_add(ry, -(qy * rx)) / denom;
                if t > 1e-6 && t < 1.0 - 1e-6 && u > 1e-6 && u < 1.0 - 1e-6 {
                    return true;
                }
            } else {
                // Parallel: collinear overlap counts as interaction.
                let la = rx.hypot(ry).max(f64::MIN_POSITIVE);
                let d0 = ((b0.x() - a0.x()) * ry - (b0.y() - a0.y()) * rx).abs() / la;
                if d0 < eps {
                    let proj =
                        |p: Point2| ((p.x() - a0.x()) * rx + (p.y() - a0.y()) * ry) / (la * la);
                    let (u0, u1) = (proj(b0), proj(b1));
                    let (lo, hi) = (u0.min(u1).max(0.0), u0.max(u1).min(1.0));
                    if hi - lo > eps / la {
                        return true;
                    }
                }
            }
        }
    }
    let strictly_inside = |p: Point2, poly: &[Point2], other: &[(Point2, Point2)]| -> bool {
        let on = other.iter().any(|&(s0, s1)| {
            let d = point_seg_dist_2d(p, s0, s1);
            d < eps
        });
        !on && super::super::classify_2d::point_in_polygon_2d(p, poly)
    };
    lp.iter().any(|&p| strictly_inside(p, &hp, &hs))
        || hp.iter().any(|&p| strictly_inside(p, &lp, &ls))
}

fn point_seg_dist_2d(p: Point2, a: Point2, b: Point2) -> f64 {
    let (dx, dy) = (b.x() - a.x(), b.y() - a.y());
    let len2 = dx.mul_add(dx, dy * dy);
    if len2 < 1e-30 {
        return (p.x() - a.x()).hypot(p.y() - a.y());
    }
    let t = ((p.x() - a.x()) * dx + (p.y() - a.y()) * dy) / len2;
    let t = t.clamp(0.0, 1.0);
    let (fx, fy) = (a.x() + dx * t, a.y() + dy * t);
    (p.x() - fx).hypot(p.y() - fy)
}

/// Merge an internal section loop with the pre-existing inner wire it
/// overlaps (both all-Line). Returns `(disc_outer, union_hole)`:
///
/// - `disc_outer` bounds the removable region `loop \ hole` — the loop pieces
///   outside the hole plus the hole pieces inside the loop;
/// - `union_hole` is the merged opening outline `loop ∪ hole` — the pieces of
///   both outside each other, with collinear overlap spans contributed once
///   (the hole's copy, so the pieces pair with the pave-split neighbor faces).
///
/// Any inconsistency (chain fails to close, either chain empty, leftover
/// pieces) returns None and the caller keeps the current independent-wires
/// emission.
#[allow(clippy::too_many_lines)]
fn union_internal_loop_with_hole(
    loop_edges: &[OrientedPCurveEdge],
    hole: &[OrientedPCurveEdge],
    frame: &PlaneFrame,
    tol: f64,
) -> Option<(Vec<OrientedPCurveEdge>, Vec<OrientedPCurveEdge>)> {
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::vec::Vec2;
    #[derive(PartialEq, Clone, Copy)]
    enum Verdict {
        In,
        On,
        Out,
    }
    // Weld-band proximity, matching `internal_loop_hole_interact`.
    let eps = tol * 100.0;
    let seg_of = |e: &OrientedPCurveEdge| (frame.project(e.start_3d), frame.project(e.end_3d));
    let lsegs: Vec<(Point2, Point2)> = loop_edges.iter().map(seg_of).collect();
    let hsegs: Vec<(Point2, Point2)> = hole.iter().map(seg_of).collect();
    let lp: Vec<Point2> = lsegs.iter().map(|s| s.0).collect();
    let hp: Vec<Point2> = hsegs.iter().map(|s| s.0).collect();

    let mk_piece = |e: &OrientedPCurveEdge, t0: f64, t1: f64| -> Option<OrientedPCurveEdge> {
        let lerp3 = |t: f64| e.start_3d + (e.end_3d - e.start_3d) * t;
        let (s3, e3) = (lerp3(t0), lerp3(t1));
        let (s_uv, e_uv) = (frame.project(s3), frame.project(e3));
        if (e3 - s3).length() < tol {
            return None;
        }
        let d = Vec2::new(e_uv.x() - s_uv.x(), e_uv.y() - s_uv.y());
        let len = d.x().hypot(d.y());
        let dir = if len > 1e-12 {
            Vec2::new(d.x() / len, d.y() / len)
        } else {
            Vec2::new(1.0, 0.0)
        };
        let pcurve = Curve2D::Line(
            Line2D::new(s_uv, dir)
                .or_else(|_| Line2D::new(s_uv, Vec2::new(1.0, 0.0)))
                .ok()?,
        );
        Some(OrientedPCurveEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve,
            start_uv: s_uv,
            end_uv: e_uv,
            start_3d: s3,
            end_3d: e3,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        })
    };

    // Split parameters on `edge` from proper crossings with the other set's
    // segments plus the other outline's vertices lying on the edge interior
    // (T-junctions and collinear overlap ends).
    let split_ts =
        |a0: Point2, a1: Point2, other: &[(Point2, Point2)], verts: &[Point2]| -> Vec<f64> {
            let (rx, ry) = (a1.x() - a0.x(), a1.y() - a0.y());
            let la = rx.hypot(ry).max(f64::MIN_POSITIVE);
            let mut ts = vec![0.0, 1.0];
            for &(b0, b1) in other {
                let (sx, sy) = (b1.x() - b0.x(), b1.y() - b0.y());
                let denom = rx.mul_add(sy, -(ry * sx));
                let scale = (la * sx.hypot(sy)).max(f64::MIN_POSITIVE);
                if denom.abs() <= 1e-9 * scale {
                    continue;
                }
                let (qx, qy) = (b0.x() - a0.x(), b0.y() - a0.y());
                let t = qx.mul_add(sy, -(qy * sx)) / denom;
                let u = qx.mul_add(ry, -(qy * rx)) / denom;
                if t > 1e-9 && t < 1.0 - 1e-9 && u > -1e-6 && u < 1.0 + 1e-6 {
                    ts.push(t);
                }
            }
            for &v in verts {
                if point_seg_dist_2d(v, a0, a1) < eps {
                    let t = ((v.x() - a0.x()) * rx + (v.y() - a0.y()) * ry) / (la * la);
                    if t > 1e-9 && t < 1.0 - 1e-9 {
                        ts.push(t);
                    }
                }
            }
            ts.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            ts.dedup_by(|a, b| (*a - *b).abs() * la < tol * 10.0);
            ts
        };

    let classify = |mid: Point2, poly: &[Point2], segs: &[(Point2, Point2)]| -> Verdict {
        if segs
            .iter()
            .any(|&(s0, s1)| point_seg_dist_2d(mid, s0, s1) < eps)
        {
            Verdict::On
        } else if super::super::classify_2d::point_in_polygon_2d(mid, poly) {
            Verdict::In
        } else {
            Verdict::Out
        }
    };

    let mut union_pieces: Vec<OrientedPCurveEdge> = Vec::new();
    let mut disc_pieces: Vec<OrientedPCurveEdge> = Vec::new();
    for (e, &(s0, s1)) in loop_edges.iter().zip(&lsegs) {
        let ts = split_ts(s0, s1, &hsegs, &hp);
        for w in ts.windows(2) {
            let Some(piece) = mk_piece(e, w[0], w[1]) else {
                continue;
            };
            let mid = Point2::new(
                (piece.start_uv.x() + piece.end_uv.x()) * 0.5,
                (piece.start_uv.y() + piece.end_uv.y()) * 0.5,
            );
            if classify(mid, &hp, &hsegs) == Verdict::Out {
                union_pieces.push(piece.clone());
                disc_pieces.push(piece);
            }
            // In: air inside the old opening. On: the hole's copy is kept.
        }
    }
    for (e, &(s0, s1)) in hole.iter().zip(&hsegs) {
        let ts = split_ts(s0, s1, &lsegs, &lp);
        for w in ts.windows(2) {
            let Some(piece) = mk_piece(e, w[0], w[1]) else {
                continue;
            };
            let mid = Point2::new(
                (piece.start_uv.x() + piece.end_uv.x()) * 0.5,
                (piece.start_uv.y() + piece.end_uv.y()) * 0.5,
            );
            match classify(mid, &lp, &lsegs) {
                Verdict::In => disc_pieces.push(piece),
                Verdict::On | Verdict::Out => union_pieces.push(piece),
            }
        }
    }

    let disc = chain_single_closed_loop(disc_pieces, tol)?;
    let union_hole = chain_single_closed_loop(union_pieces, tol)?;
    Some((disc, union_hole))
}

/// Chain pieces into exactly one closed loop consuming every piece; None on
/// any leftover, open chain, or fewer than 3 pieces.
fn chain_single_closed_loop(
    mut pieces: Vec<OrientedPCurveEdge>,
    tol: f64,
) -> Option<Vec<OrientedPCurveEdge>> {
    let close = tol * 100.0;
    if pieces.len() < 3 {
        return None;
    }
    let mut chain = vec![pieces.swap_remove(0)];
    let start = chain[0].start_3d;
    while !pieces.is_empty() {
        let last_end = chain.last()?.end_3d;
        let next = pieces
            .iter()
            .position(|e| (e.start_3d - last_end).length() < close);
        let next_rev = if next.is_none() {
            pieces
                .iter()
                .position(|e| (e.end_3d - last_end).length() < close)
        } else {
            None
        };
        if let Some(i) = next {
            chain.push(pieces.swap_remove(i));
        } else if let Some(i) = next_rev {
            let mut e = pieces.swap_remove(i);
            std::mem::swap(&mut e.start_uv, &mut e.end_uv);
            std::mem::swap(&mut e.start_3d, &mut e.end_3d);
            e.forward = !e.forward;
            chain.push(e);
        } else {
            return None;
        }
    }
    ((chain.last()?.end_3d - start).length() < close).then_some(chain)
}

/// Interior point on a converted-wall remainder face that carries a CURVED
/// hole loop (the transverse section ring where an analytic tool slices the
/// wall).
///
/// Same role as [`cylinder_cone_remainder_interior`] for analytic laterals:
/// the loop is a single closed fitted edge with a degenerate UV footprint,
/// so the generic UV hole-avoidance cannot place the remainder's probe.
/// Samples the wall chart on a (u, v) grid — u over the chart period (1.0
/// for the `to_nurbs` wall chart, via [`surface_periods`]), v over the
/// boundary's chart span — and returns the 3D point whose minimum distance
/// to every hole loop is largest. `None` keeps the caller's unset interior.
///
/// Gated to recognized exact-rational walls at the call site; every other
/// NURBS face keeps its previous handling.
pub fn converted_wall_remainder_interior(remainder: &SplitSubFace) -> Option<Point3> {
    let FaceSurface::Nurbs(nurbs) = &remainder.surface else {
        return None;
    };
    let wall = crate::pave_filler::helpers::rational_cylinder_wall(
        nurbs,
        remus_math::tolerance::Tolerance::new(),
    )?;
    let (u_period, _) = super::super::pcurve_compute::surface_periods(&remainder.surface);
    let period = u_period.unwrap_or(1.0);
    // Hole loops in 3D + chart segments for the containment test. Chart u
    // comes from the recovered cylinder's angle normalized into [0, period);
    // v is the axial coordinate. Both are exact — no Newton projection.
    let chart_uv = |p: Point3| -> (f64, f64) {
        let (u_ang, v_ax) = wall.project_point(p);
        (
            u_ang.rem_euclid(std::f64::consts::TAU) / std::f64::consts::TAU * period,
            v_ax,
        )
    };
    let mut hole_pts: Vec<Point3> = Vec::new();
    let mut hole_segs: Vec<(f64, f64, f64, f64)> = Vec::new();
    let n = 48;
    for hole in &remainder.inner_wires {
        let mut prev_uv: Option<(f64, f64)> = None;
        for edge in hole {
            let (t0, t1) = edge.domain();
            for k in 0..=n {
                #[allow(clippy::cast_precision_loss)]
                let t = t0 + (t1 - t0) * (k as f64 / f64::from(n));
                let p = edge
                    .curve_3d
                    .evaluate_with_endpoints(t, edge.start_3d, edge.end_3d);
                hole_pts.push(p);
                let (u, v) = chart_uv(p);
                if let Some((pu, pv)) = prev_uv {
                    // Unwrap u relative to the previous sample so a
                    // seam-crossing step is one continuous segment.
                    let wrapped_delta = (u - pu).rem_euclid(period) - period * 0.5;
                    let wrapped_delta = if wrapped_delta < -period * 0.5 {
                        wrapped_delta + period
                    } else {
                        wrapped_delta
                    };
                    let u_unwrapped = pu + wrapped_delta;
                    let (a_u, a_v, b_u, b_v) = if pu <= u_unwrapped {
                        (pu, pv, u_unwrapped, v)
                    } else {
                        (u_unwrapped, v, pu, pv)
                    };
                    hole_segs.push((a_u, a_v, b_u, b_v));
                }
                prev_uv = Some((u, v));
            }
        }
    }
    if hole_pts.is_empty() {
        return None;
    }
    // Axial extent the boundary actually covers, from exact chart v.
    // NOTE: the outer wire of a wall remainder is the FULL wall boundary
    // (bottom rim + seam + top rim + seam), so v spans the whole wall height
    // INCLUDING the dropped band above the section ring. The grid search
    // ranges over that whole span and relies on `inside_hole` to exclude the
    // dropped region — see the search comment below.
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for e in &remainder.outer_wire {
        let (t0, t1) = e.domain();
        for k in 0..=16 {
            #[allow(clippy::cast_precision_loss)]
            let t = t0 + (t1 - t0) * (k as f64 / 16.0);
            let p = e.curve_3d.evaluate_with_endpoints(t, e.start_3d, e.end_3d);
            let (_, v) = chart_uv(p);
            v_min = v_min.min(v);
            v_max = v_max.max(v);
        }
    }
    if !v_min.is_finite() || !v_max.is_finite() || (v_max - v_min) <= 0.0 {
        return None;
    }
    // Even-odd vertical-ray test in chart space, trying every period
    // translate so a seam-wrapping loop still matches.
    let inside_hole = |u: f64, v: f64| -> bool {
        let seg_u_min = hole_segs.iter().map(|s| s.0).fold(f64::INFINITY, f64::min);
        let seg_u_max = hole_segs
            .iter()
            .map(|s| s.2)
            .fold(f64::NEG_INFINITY, f64::max);
        if !seg_u_min.is_finite() {
            return false;
        }
        #[allow(clippy::cast_possible_truncation)]
        let k0 = ((seg_u_min - u) / period).floor() as i64;
        #[allow(clippy::cast_possible_truncation)]
        let k1 = ((seg_u_max - u) / period).ceil() as i64;
        let mut crossings = 0u32;
        for k in k0..=k1 {
            #[allow(clippy::cast_precision_loss)]
            let uu = u + (k as f64) * period;
            for &(a_u, a_v, b_u, b_v) in &hole_segs {
                if uu >= a_u && uu < b_u && (b_u - a_u) > 1e-15 {
                    let t = (uu - a_u) / (b_u - a_u);
                    if a_v + t * (b_v - a_v) > v {
                        crossings += 1;
                    }
                }
            }
        }
        crossings % 2 == 1
    };
    // Grid-search the full chart period × axial span for the wall point
    // maximising the minimum 3D distance to the hole loops. Candidates are
    // verified ON the kept remainder (outside every hole): without the
    // check the max-distance point can sit inside the largest hole region
    // (farthest from its rim), which is exactly the dropped material — the
    // remainder then classifies by a point inside the tool and vanishes.
    // `inside_hole` is the same even-odd chart test the search already uses.
    let search = |n_u: u32, n_v: u32| -> Option<Point3> {
        let mut best: Option<(f64, Point3)> = None;
        for iu in 0..n_u {
            #[allow(clippy::cast_precision_loss)]
            let frac_u = f64::from(iu) / f64::from(n_u);
            for iv in 1..n_v {
                #[allow(clippy::cast_precision_loss)]
                let v = v_min + (v_max - v_min) * f64::from(iv) / f64::from(n_v);
                if inside_hole(frac_u * period, v) {
                    continue;
                }
                let u_ang = frac_u * std::f64::consts::TAU;
                let p = wall.evaluate(u_ang, v);
                let min_d = hole_pts
                    .iter()
                    .map(|h| (*h - p).length())
                    .fold(f64::INFINITY, f64::min);
                if best.is_none_or(|(bd, _)| min_d > bd) {
                    best = Some((min_d, p));
                }
            }
        }
        best.map(|(_, p)| p)
    };
    let found = search(48, 5).or_else(|| search(256, 17));
    // Fail closed: verify the winner is really outside every hole (guard
    // against a containment-test false negative handing back a point in
    // the dropped region). A rejected winner keeps the caller's unset
    // interior rather than a wrong probe.
    found.filter(|p| {
        let (u_ang, v_ax) = wall.project_point(*p);
        !inside_hole(
            u_ang.rem_euclid(std::f64::consts::TAU) / std::f64::consts::TAU * period,
            v_ax,
        )
    })
}

/// 3D samples of closed loops on a cylinder/cone wall, with the chart
/// `(u, v)` segments `point_in_hole_loops_uv` tests containment against.
type WallLoopSamples = (Vec<Point3>, Vec<(f64, f64, f64, f64)>);

/// Densely sample closed loops on a cylinder/cone wall.
///
/// Each edge use is sampled over its traversal domain: the arc it actually
/// covers, start to end. `OrientedPCurveEdge::domain` reconstructs the
/// counter-clockwise arc between the traversal endpoints, which for a use
/// running clockwise is the complement — sampling it puts the loop's polygon
/// on the wrong part of the wall (a window's arcs then enclose the band around
/// it instead of the window).
fn sample_wall_loops<'a>(
    surface: &FaceSurface,
    loops: impl IntoIterator<Item = &'a [OrientedPCurveEdge]>,
) -> WallLoopSamples {
    use std::f64::consts::{PI, TAU};
    const SAMPLES_PER_EDGE: u32 = 48;
    let mut points: Vec<Point3> = Vec::new();
    // Loop (u, v) segments, unwrapped across the seam, for the even-odd
    // vertical-ray containment test.
    let mut segments: Vec<(f64, f64, f64, f64)> = Vec::new();
    for wire in loops {
        let mut prev_uv: Option<(f64, f64)> = None;
        for edge in wire {
            let (t0, t1) = edge.traversal_domain();
            for k in 0..=SAMPLES_PER_EDGE {
                let t = t0 + (t1 - t0) * (f64::from(k) / f64::from(SAMPLES_PER_EDGE));
                let p = edge
                    .curve_3d
                    .evaluate_with_endpoints(t, edge.start_3d, edge.end_3d);
                points.push(p);
                if let Some((u, v)) = surface.project_point(p) {
                    if let Some((pu, pv)) = prev_uv {
                        // Unwrap `u` relative to the previous sample so a
                        // seam-crossing step is a single continuous segment in an
                        // extended u-frame (`pu → pu + wrapped_delta`, |Δ| ≤ π)
                        // instead of being dropped. `point_in_hole_loops_uv` tests
                        // every 2π translate, so a segment living past the seam is
                        // still matched for a query on the other side — the loop
                        // boundary stays closed.
                        let wrapped_delta = ((u - pu + PI).rem_euclid(TAU)) - PI;
                        let u_unwrapped = pu + wrapped_delta;
                        let (a_u, a_v, b_u, b_v) = if pu <= u_unwrapped {
                            (pu, pv, u_unwrapped, v)
                        } else {
                            (u_unwrapped, v, pu, pv)
                        };
                        segments.push((a_u, a_v, b_u, b_v));
                        prev_uv = Some((u_unwrapped, v));
                    } else {
                        prev_uv = Some((u, v));
                    }
                }
            }
        }
    }
    (points, segments)
}

/// Interior point on a cylinder/cone sub-face bounded by ONE contractible loop
/// that another solid cut into the wall (a window).
///
/// The loop's 3D centroid is no sample here: it lies off the wall (inside the
/// bore of a drilled hole), so classifying it says nothing about the window.
/// Search the loop's own chart extent instead and return the wall point
/// inside the loop farthest from it. Returns `None` when the loop wraps the
/// axis or no grid point is contained, so the caller keeps its fallback.
pub(super) fn cylinder_cone_loop_interior(
    surface: &FaceSurface,
    loop_edges: &[OrientedPCurveEdge],
) -> Option<Point3> {
    if !matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_)) {
        return None;
    }
    let (loop_pts, loop_segs) = sample_wall_loops(surface, [loop_edges]);
    // The segments are unwrapped along the loop, so a contractible loop's
    // chart extent is one interval in u even across the seam.
    let (mut u_lo, mut u_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut v_lo, mut v_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &(a_u, a_v, b_u, b_v) in &loop_segs {
        u_lo = u_lo.min(a_u);
        u_hi = u_hi.max(b_u);
        v_lo = v_lo.min(a_v.min(b_v));
        v_hi = v_hi.max(a_v.max(b_v));
    }
    // A loop spanning the whole revolution is not a window: its chart polygon
    // does not bound one region.
    if !(u_lo.is_finite() && v_lo.is_finite())
        || u_hi - u_lo >= std::f64::consts::TAU - 1e-9
        || u_hi - u_lo <= 0.0
        || v_hi - v_lo <= 0.0
    {
        return None;
    }
    let search = |n_u: u32, n_v: u32| -> Option<Point3> {
        let mut best: Option<(f64, Point3)> = None;
        for iu in 1..n_u {
            let u = (u_hi - u_lo).mul_add(f64::from(iu) / f64::from(n_u), u_lo);
            for iv in 1..n_v {
                let v = (v_hi - v_lo).mul_add(f64::from(iv) / f64::from(n_v), v_lo);
                if !point_in_hole_loops_uv(&loop_segs, u, v) {
                    continue;
                }
                let Some(p) = surface.evaluate(u, v) else {
                    continue;
                };
                let clearance = loop_pts
                    .iter()
                    .map(|q| (*q - p).length())
                    .fold(f64::INFINITY, f64::min);
                if best.is_none_or(|(b, _)| clearance > b) {
                    best = Some((clearance, p));
                }
            }
        }
        best.map(|(_, p)| p)
    };
    search(24, 9).or_else(|| search(256, 65))
}

/// Interior point on a cylinder/cone lateral remainder face that carries
/// CURVED hole loops (the lens loops where another quadric crosses the wall).
///
/// The generic UV hole-avoidance fails for these — each lens is a single closed
/// edge whose start/end UV coincide, so it yields no point-in-polygon hole. This
/// instead samples the wall on a `(u, v)` grid (`u` over the full revolution,
/// `v` over the boundary's axial span) and returns the 3D point whose minimum
/// distance to every hole loop is largest, which is guaranteed to lie on the
/// kept wall well clear of every lens. Returns `None` if the surface evaluator
/// or boundary v-range is unusable, so the caller keeps the unset interior.
pub fn cylinder_cone_remainder_interior(remainder: &SplitSubFace) -> Option<Point3> {
    // Endpoint UVs are unusable here — a lens hole is one closed edge whose
    // start/end UV coincide — so sample the curves.
    let (hole_pts, hole_segs) = sample_wall_loops(
        &remainder.surface,
        remainder.inner_wires.iter().map(Vec::as_slice),
    );
    if hole_pts.is_empty() {
        return None;
    }

    // Angular (u) and axial (v) extent the boundary wire actually covers —
    // densely sampled so a partial-arc face (e.g. a rounded-rect corner
    // quarter-cylinder) is searched only over its OWN span, not the full
    // revolution (a 0..TAU grid could pick an interior point off the sub-face,
    // mis-classifying it). A full-revolution wall covers the whole period and
    // its boundary samples span it.
    let mut u_samples: Vec<f64> = Vec::new();
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for e in &remainder.outer_wire {
        let (t0, t1) = e.traversal_domain();
        let n = 16;
        for k in 0..=n {
            #[allow(clippy::cast_precision_loss)]
            let t = t0 + (t1 - t0) * (k as f64 / f64::from(n));
            let p = e.curve_3d.evaluate_with_endpoints(t, e.start_3d, e.end_3d);
            if let Some((u, v)) = remainder.surface.project_point(p) {
                u_samples.push(u);
                v_min = v_min.min(v);
                v_max = v_max.max(v);
            }
        }
    }
    if !v_min.is_finite() || !v_max.is_finite() || (v_max - v_min) <= 0.0 || u_samples.is_empty() {
        return None;
    }

    // The covered u-interval `[u_lo, u_lo + u_span]`: the complement of the
    // largest gap between sorted u-samples. `u_span ≈ TAU` is a full revolution
    // (search the whole period); a smaller span restricts the grid to the arc
    // the face occupies.
    let (u_lo, u_span) = covered_u_interval(&u_samples);

    // Grid-search (u, v) for the wall point maximising the minimum 3D distance
    // to the hole loops, over the face's actual extent only, accepting ONLY
    // candidates that are face-CONTAINED (inside the covered u/v extent — by
    // construction — AND outside every lens hole). A point outside the sub-face
    // fed to classification would drop valid curved wall faces, so an
    // uncontained best is rejected.
    let search = |n_u: u32, n_v: u32| -> Option<Point3> {
        let mut best: Option<(f64, Point3)> = None;
        for iu in 0..n_u {
            #[allow(clippy::cast_precision_loss)]
            let u = u_lo + u_span * f64::from(iu) / f64::from(n_u);
            for iv in 1..n_v {
                #[allow(clippy::cast_precision_loss)]
                let v = v_min + (v_max - v_min) * f64::from(iv) / f64::from(n_v);
                if point_in_hole_loops_uv(&hole_segs, u, v) {
                    continue; // Inside a lens hole — not the kept region.
                }
                let Some(p) = remainder.surface.evaluate(u, v) else {
                    continue;
                };
                let min_d = hole_pts
                    .iter()
                    .map(|h| (*h - p).length())
                    .fold(f64::INFINITY, f64::min);
                if best.is_none_or(|(bd, _)| min_d > bd) {
                    best = Some((min_d, p));
                }
            }
        }
        best.map(|(_, p)| p)
    };

    // First pass at the standard density (the census finds a contained interior
    // here). If a thin kept strip or a close pair of lens loops yields nothing
    // contained at this resolution, take ONE refined denser pass before giving
    // up — a present-but-narrow remainder strip then resolves. Returning `None`
    // (no contained point even dense) signals the caller to abort the analytic
    // split rather than fall back to an uncontained generic interior point.
    search(48, 5).or_else(|| search(256, 17))
}

/// Whether `(u, v)` lies inside the region bounded by the combined inner-loop
/// `(u, v)` segments — an even-odd vertical-ray test. Each segment is tested in
/// every 2π `u`-translate so a seam-wrapping lens loop is matched. A wall
/// interior point must be OUTSIDE every hole (this returns `false`) to lie in
/// the kept remainder region.
fn point_in_hole_loops_uv(hole_segs: &[(f64, f64, f64, f64)], u: f64, v: f64) -> bool {
    use std::f64::consts::TAU;
    let seg_u_min = hole_segs.iter().map(|s| s.0).fold(f64::INFINITY, f64::min);
    let seg_u_max = hole_segs
        .iter()
        .map(|s| s.2)
        .fold(f64::NEG_INFINITY, f64::max);
    if !seg_u_min.is_finite() {
        return false;
    }
    #[allow(clippy::cast_possible_truncation)]
    let k0 = ((seg_u_min - u) / TAU).floor() as i64;
    #[allow(clippy::cast_possible_truncation)]
    let k1 = ((seg_u_max - u) / TAU).ceil() as i64;
    let mut crossings = 0u32;
    for k in k0..=k1 {
        #[allow(clippy::cast_precision_loss)]
        let uu = u + (k as f64) * TAU;
        for &(a_u, a_v, b_u, b_v) in hole_segs {
            if uu >= a_u && uu < b_u && (b_u - a_u) > 1e-15 {
                let t = (uu - a_u) / (b_u - a_u);
                if a_v + t * (b_v - a_v) > v {
                    crossings += 1;
                }
            }
        }
    }
    crossings % 2 == 1
}

/// Given angular samples (radians, any 2π window), return `(u_lo, u_span)` —
/// the contiguous interval the samples cover, computed as the complement of the
/// largest angular gap between consecutive sorted samples. A full revolution
/// returns `u_span ≈ TAU`; a partial arc returns its true (shorter) span.
fn covered_u_interval(u_samples: &[f64]) -> (f64, f64) {
    use std::f64::consts::TAU;
    let mut us: Vec<f64> = u_samples.iter().map(|u| u.rem_euclid(TAU)).collect();
    us.compact_sort_by(f64::total_cmp);
    us.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    if us.len() < 2 {
        return (us.first().copied().unwrap_or(0.0), TAU);
    }
    // Largest gap between consecutive samples (including the wrap gap).
    let mut max_gap = us[0] + TAU - us[us.len() - 1]; // wrap-around gap
    let mut gap_after = us[us.len() - 1]; // the sample BEFORE the wrap gap
    for w in us.windows(2) {
        let gap = w[1] - w[0];
        if gap > max_gap {
            max_gap = gap;
            gap_after = w[0];
        }
    }
    // The covered interval starts just after the largest gap and spans the rest.
    let u_lo = (gap_after + max_gap).rem_euclid(TAU);
    (u_lo, TAU - max_gap)
}

/// Reorder and reverse boundary edges to form a closed chain.
#[allow(clippy::expect_used)]
pub(super) fn chain_boundary_edges(
    edges: Vec<OrientedPCurveEdge>,
    tol: f64,
) -> Vec<OrientedPCurveEdge> {
    if edges.len() < 2 {
        return edges;
    }
    let mut remaining: Vec<Option<OrientedPCurveEdge>> = edges.into_iter().map(Some).collect();
    let mut chain = Vec::with_capacity(remaining.len());
    chain.push(remaining[0].take().expect("first edge"));
    for _ in 0..remaining.len() {
        let tail = chain.last().expect("non-empty").end_3d;
        let mut best_idx = None;
        let mut best_reversed = false;
        let mut best_dist = f64::MAX;
        for (i, opt) in remaining.iter().enumerate() {
            let Some(e) = opt else { continue };
            let d_fwd = (tail - e.start_3d).length();
            if d_fwd < best_dist {
                best_dist = d_fwd;
                best_idx = Some(i);
                best_reversed = false;
            }
            let d_rev = (tail - e.end_3d).length();
            if d_rev < best_dist {
                best_dist = d_rev;
                best_idx = Some(i);
                best_reversed = true;
            }
        }
        if best_dist > tol * 100.0 {
            break;
        }
        if let Some(idx) = best_idx {
            let mut e = remaining[idx].take().expect("edge");
            if best_reversed {
                std::mem::swap(&mut e.start_uv, &mut e.end_uv);
                std::mem::swap(&mut e.start_3d, &mut e.end_3d);
                e.forward = !e.forward;
            }
            chain.push(e);
        }
    }
    for e in remaining.into_iter().flatten() {
        chain.push(e);
    }
    chain
}

/// Split a plane face with crossing section edges into 4 quadrant sub-faces.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
pub(super) fn try_split_crossing_plane_face(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    frame: &PlaneFrame,
    tol: &remus_math::tolerance::Tolerance,
) -> Result<Option<Vec<SplitSubFace>>, AlgoError> {
    let cross_3d;
    let section_endpoints: Vec<Point3>;

    if sections.len() == 2 {
        let (s0, s1) = (&sections[0], &sections[1]);
        let d0 = s0.end - s0.start;
        let d1 = s1.end - s1.start;
        if d0.length() < tol.linear || d1.length() < tol.linear {
            return Ok(None);
        }
        let normal = d0.cross(d1);
        let ptol = d0.length() * d1.length() * tol.linear;
        if normal.x().abs() < ptol && normal.y().abs() < ptol && normal.z().abs() < ptol {
            return Ok(None);
        }
        let d = s1.start - s0.start;
        let ax = normal.x().abs();
        let ay = normal.y().abs();
        let az = normal.z().abs();
        #[allow(clippy::similar_names)]
        let t0 = if az >= ax && az >= ay {
            let det = d0.x().mul_add(d1.y(), -(d0.y() * d1.x()));
            if det.abs() < ptol {
                return Ok(None);
            }
            d.x().mul_add(d1.y(), -(d.y() * d1.x())) / det
        } else if ay >= ax {
            let det = d0.x().mul_add(d1.z(), -(d0.z() * d1.x()));
            if det.abs() < ptol {
                return Ok(None);
            }
            d.x().mul_add(d1.z(), -(d.z() * d1.x())) / det
        } else {
            let det = d0.y().mul_add(d1.z(), -(d0.z() * d1.y()));
            if det.abs() < ptol {
                return Ok(None);
            }
            d.y().mul_add(d1.z(), -(d.z() * d1.y())) / det
        };
        cross_3d = s0.start + d0 * t0;
        let t1 = (cross_3d - s1.start).dot(d1) / d1.dot(d1);
        // The infinite lines must meet within both segments (endpoints allowed).
        if !(-0.01..=1.01).contains(&t0) || !(-0.01..=1.01).contains(&t1) {
            return Ok(None);
        }
        let mid = |t: f64| (0.01..=0.99).contains(&t);
        section_endpoints = if mid(t0) && mid(t1) {
            // X-crossing: both sections split mid-way → 4 regions.
            vec![s0.start, s0.end, s1.start, s1.end]
        } else if mid(t1) {
            // T-junction: s0's endpoint lands mid-way on s1 → 3 regions.
            // `cross_3d` is that endpoint; keep s0's far end + s1's two ends.
            let s0_far = if t0 < 0.5 { s0.end } else { s0.start };
            vec![s0_far, s1.start, s1.end]
        } else if mid(t0) {
            let s1_far = if t1 < 0.5 { s1.end } else { s1.start };
            vec![s1_far, s0.start, s0.end]
        } else {
            // L-junction (shared endpoint) or no interior crossing — no split.
            return Ok(None);
        };
    } else if sections.len() == 4 {
        let all_pts: Vec<Point3> = sections.iter().flat_map(|s| [s.start, s.end]).collect();
        let mut common = None;
        for &pt in &all_pts {
            let count = all_pts
                .iter()
                .filter(|&&o| (o - pt).length() < tol.linear * 10.0)
                .count();
            if count >= 4 {
                common = Some(pt);
                break;
            }
        }
        let Some(cp) = common else {
            return Ok(None);
        };
        cross_3d = cp;
        section_endpoints = all_pts
            .into_iter()
            .filter(|&pt| (pt - cp).length() > tol.linear * 10.0)
            .collect();
        if section_endpoints.len() != 4 {
            return Ok(None);
        }
        let dirs: Vec<_> = sections
            .iter()
            .map(|s| {
                let other = if (s.start - cp).length() < tol.linear * 10.0 {
                    s.end
                } else {
                    s.start
                };
                let d = other - cp;
                let l = d.length();
                if l > 1e-12 { d * (1.0 / l) } else { d }
            })
            .collect();
        let mut matched = [false; 4];
        let mut groups = 0u32;
        for i in 0..4 {
            if matched[i] {
                continue;
            }
            for j in (i + 1)..4 {
                if !matched[j] && dirs[i].dot(dirs[j]) < -0.9 {
                    matched[i] = true;
                    matched[j] = true;
                    groups += 1;
                    break;
                }
            }
        }
        if groups != 2 {
            return Ok(None);
        }
    } else {
        return Ok(None);
    }

    // Verify the crossing point is in the face INTERIOR (not on a boundary edge).
    // For fuse, sections meet at a boundary vertex — splitting would be wrong.
    let on_boundary = boundary_edges.iter().any(|e| {
        let to_pt = cross_3d - e.start_3d;
        let edge_dir = e.end_3d - e.start_3d;
        let edge_len = edge_dir.length();
        if edge_len < tol.linear {
            return (cross_3d - e.start_3d).length() < tol.linear;
        }
        let t = to_pt.dot(edge_dir) / (edge_len * edge_len);
        if !(-0.01..=1.01).contains(&t) {
            return false;
        }
        let closest = e.start_3d + edge_dir * t.clamp(0.0, 1.0);
        (cross_3d - closest).length() < tol.linear * 10.0
    });
    if on_boundary {
        return Ok(None);
    }

    let split_boundary = split_boundary_edges_at_3d_points(
        boundary_edges.to_vec(),
        &section_endpoints,
        Some(frame),
        surface,
        tol.linear,
    )?;
    let split_boundary = chain_boundary_edges(split_boundary, tol.linear);
    let find_idx = |pt: Point3| -> Option<usize> {
        split_boundary
            .iter()
            .position(|e| (e.start_3d - pt).length() < tol.linear * 100.0)
    };
    let mut section_indices = Vec::with_capacity(4);
    for &pt in &section_endpoints {
        let Some(idx) = find_idx(pt) else {
            return Ok(None);
        };
        section_indices.push(idx);
    }
    section_indices.compact_sort_unstable();
    section_indices.dedup();
    if section_indices.len() != section_endpoints.len() || section_indices.len() < 3 {
        return Ok(None);
    }

    let n = split_boundary.len();
    let make_edge = |start: Point3, end: Point3| -> OrientedPCurveEdge {
        use remus_math::curves2d::{Curve2D, Line2D};
        use remus_math::vec::Vec2;
        let su = frame.project(start);
        let eu = frame.project(end);
        let dir = eu - su;
        let len = dir.length();
        let direction = if len > 1e-12 {
            Vec2::new(dir.x() / len, dir.y() / len)
        } else {
            Vec2::new(1.0, 0.0)
        };
        #[allow(clippy::expect_used)]
        let pcurve = Curve2D::Line(
            Line2D::new(su, direction)
                .or_else(|_| Line2D::new(su, Vec2::new(1.0, 0.0)))
                .expect("unit direction"),
        );
        OrientedPCurveEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve,
            start_uv: su,
            end_uv: eu,
            start_3d: start,
            end_3d: end,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        }
    };

    let n_regions = section_indices.len();
    let mut result = Vec::new();
    for qi in 0..n_regions {
        let arc_start = section_indices[qi];
        let arc_end = section_indices[(qi + 1) % n_regions];
        let mut wire = Vec::new();
        let mut idx = arc_start;
        loop {
            wire.push(split_boundary[idx].clone());
            idx = (idx + 1) % n;
            if idx == arc_end || wire.len() > n {
                break;
            }
        }
        wire.push(make_edge(split_boundary[arc_end].start_3d, cross_3d));
        wire.push(make_edge(cross_3d, split_boundary[arc_start].start_3d));
        let wn = wire.len() as f64;
        let sum = wire.iter().fold(Point3::new(0.0, 0.0, 0.0), |acc, e| {
            acc + (e.start_3d - Point3::new(0.0, 0.0, 0.0))
        });
        result.push(SplitSubFace {
            surface: surface.clone(),
            outer_wire: wire,
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(Point3::new(sum.x() / wn, sum.y() / wn, sum.z() / wn)),
        });
    }
    Ok(Some(result))
}

/// Split a planar DISC face (outer boundary is a single closed circle) that is
/// cut by one or more straight-line chord sections, into its remnant regions.
///
/// The generic planar arrangement (`split_plane_face_by_arrangement`) represents
/// every boundary curve by its CHORD for crossing detection and its half-edge
/// turn angle. A disc whose boundary is split by chords into a MAJOR arc (> π)
/// has that arc's chord cut deep across the disc — spuriously crossing the very
/// section chords it should be disjoint from, and carrying a turn angle far from
/// the true tangent. The greedy wire builder likewise mis-traces or drops the
/// face. Both leave the disc's remnant (a cap disc minus a corner bite, or a
/// pocket-floor disc) unpaired and dropped.
///
/// This handles the disc natively: it builds the arrangement of the analytic
/// circle plus the chords, representing circle arcs by their angular span (no
/// chord approximation), traces the minimal faces with a tangent-aware turn
/// rule, drops the unbounded face, and emits each interior region as a
/// [`SplitSubFace`] with the true `Circle`/`Line` geometry and a classification
/// seed. Returns `None` (defer to the existing paths) unless the boundary is a
/// pure circle and every section is a chord — a tight gate that never fires on
/// mixed line/arc boundaries (rounded-rect walls, sectors).
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(super) fn try_split_disk_by_chords(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    frame: &PlaneFrame,
    tol: f64,
) -> Result<Option<Vec<SplitSubFace>>, AlgoError> {
    use remus_math::curves::Circle3D;
    use remus_math::curves2d::{Curve2D, Line2D};
    use std::f64::consts::{PI, TAU};

    use crate::builder::classify_2d::{sample_interior_point, signed_area_2d};
    use crate::builder::pcurve_compute::compute_pcurve_on_surface_in_domain;

    // A traced sub-edge: straight chord piece, or a circle arc gap (always
    // stored CCW from `lo` to `hi`; the reverse half-edge traverses it CW).
    enum Kind {
        Line,
        Arc { lo: f64, hi: f64 },
    }
    struct Sub {
        a: (i64, i64),
        b: (i64, i64),
        kind: Kind,
    }
    // Directed half-edges carry the outgoing tangent angle at `from` and the
    // incoming tangent angle at `to`; for arcs these differ (the tangent
    // rotates along the arc).
    struct He {
        from: (i64, i64),
        to: (i64, i64),
        out_ang: f64,
        in_ang: f64,
        kind: HeKind,
    }
    enum HeKind {
        Line,
        ArcCcw { lo: f64, hi: f64 },
        ArcCw { lo: f64, hi: f64 },
    }

    if !matches!(surface, FaceSurface::Plane { .. }) {
        return Ok(None);
    }

    // Gate 1: the whole outer boundary lies on ONE circle (a disc). Any Line /
    // ellipse / NURBS boundary edge means a sector or rounded shape — defer.
    let mut circle: Option<Circle3D> = None;
    for e in boundary_edges {
        let EdgeCurve::Circle(c) = &e.curve_3d else {
            return Ok(None);
        };
        match &circle {
            None => circle = Some(c.clone()),
            Some(c0) => {
                if (c0.center() - c.center()).length() > tol * 100.0
                    || (c0.radius() - c.radius()).abs() > tol * 100.0
                {
                    return Ok(None);
                }
            }
        }
    }
    let Some(circle) = circle else {
        return Ok(None);
    };
    let r = circle.radius();
    if r <= tol {
        return Ok(None);
    }

    // Gate 2: every section is a straight chord.
    if sections.is_empty()
        || sections
            .iter()
            .any(|s| !matches!(s.curve_3d, EdgeCurve::Line))
    {
        return Ok(None);
    }

    // Frame-space circle: aligned so its parameter angle equals the UV angle
    // around the projected centre (the frame is an isometry on the plane, so
    // the circle projects to a circle of the same radius). `aligned_rev` winds
    // the opposite way, used to reconstruct a CW-traversed arc as a forward
    // trimmed edge.
    let center3d = circle.center();
    let cu = frame.project(center3d);
    let ux = frame.u_axis();
    let vy = frame.v_axis();
    let Ok(aligned) = Circle3D::with_axes(center3d, ux.cross(vy), r, ux, vy) else {
        return Ok(None);
    };
    let Ok(aligned_rev) = Circle3D::with_axes(center3d, (vy * -1.0).cross(ux), r, ux, vy * -1.0)
    else {
        return Ok(None);
    };

    // Chords in UV; drop degenerate ones.
    let chords: Vec<(Point2, Point2)> = sections
        .iter()
        .map(|s| (frame.project(s.start), frame.project(s.end)))
        .filter(|(a, b)| (*a - *b).length() > tol)
        .collect();
    if chords.is_empty() {
        return Ok(None);
    }

    let qs = 1.0 / tol.max(1e-12);
    let qkey =
        |p: Point2| -> (i64, i64) { ((p.x() * qs).round() as i64, (p.y() * qs).round() as i64) };
    let mut vpos: DetHashMap<(i64, i64), Point2> = DetHashMap::default();
    let reg = |p: Point2, m: &mut DetHashMap<(i64, i64), Point2>| -> (i64, i64) {
        let k = qkey(p);
        m.entry(k).or_insert(p);
        k
    };

    // Proper/T crossing param of segment a->b with segment c->d (endpoints ok).
    let seg_param = |a: Point2, b: Point2, c: Point2, d: Point2| -> Option<f64> {
        let rr = b - a;
        let ss = d - c;
        let denom = rr.x().mul_add(ss.y(), -(rr.y() * ss.x()));
        if denom.abs() < 1e-12 {
            return None;
        }
        let ac = c - a;
        let t = ac.x().mul_add(ss.y(), -(ac.y() * ss.x())) / denom;
        let u = ac.x().mul_add(rr.y(), -(ac.y() * rr.x())) / denom;
        let unit = -1e-9..=1.0 + 1e-9;
        (unit.contains(&t) && unit.contains(&u)).then(|| t.clamp(0.0, 1.0))
    };

    // UV line×circle crossings (points on the circle within the segment).
    let line_circle = |a: Point2, b: Point2| -> Vec<Point2> {
        let d = b - a;
        let f = a - cu;
        let aa = d.dot(d);
        if aa < 1e-18 {
            return Vec::new();
        }
        let bb = 2.0 * f.dot(d);
        let cc = f.dot(f) - r * r;
        let disc = bb.mul_add(bb, -(4.0 * aa * cc));
        if disc < 0.0 {
            return Vec::new();
        }
        let sq = disc.sqrt();
        let mut out = Vec::new();
        for s in [(-bb - sq) / (2.0 * aa), (-bb + sq) / (2.0 * aa)] {
            if (-1e-9..=1.0 + 1e-9).contains(&s) {
                let sc = s.clamp(0.0, 1.0);
                out.push(Point2::new(a.x() + d.x() * sc, a.y() + d.y() * sc));
            }
        }
        out
    };

    let mut subs: Vec<Sub> = Vec::new();

    // Chord sub-segments: split each chord at every crossing (chord×chord and
    // chord×circle), keep the pieces whose midpoint lies inside the disc.
    let on_disc = |p: Point2| -> bool { (p - cu).length() <= r + tol * 10.0 };
    for (i, &(a, b)) in chords.iter().enumerate() {
        let d = b - a;
        let len = d.length();
        if len < tol {
            continue;
        }
        let mut breaks: Vec<f64> = vec![0.0, 1.0];
        for (j, &(c, e)) in chords.iter().enumerate() {
            if i == j {
                continue;
            }
            if let Some(t) = seg_param(a, b, c, e)
                && t > 1e-9
                && t < 1.0 - 1e-9
            {
                breaks.push(t);
            }
        }
        for p in line_circle(a, b) {
            let t = ((p - a).dot(d) / (len * len)).clamp(0.0, 1.0);
            breaks.push(t);
        }
        breaks.compact_sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
        breaks.dedup_by(|x, y| (*x - *y).abs() < 1e-9);
        for w in breaks.windows(2) {
            let (t0, t1) = (w[0], w[1]);
            if (t1 - t0) * len < tol {
                continue;
            }
            let p0 = Point2::new(a.x() + d.x() * t0, a.y() + d.y() * t0);
            let p1 = Point2::new(a.x() + d.x() * t1, a.y() + d.y() * t1);
            let mid = Point2::new((p0.x() + p1.x()) * 0.5, (p0.y() + p1.y()) * 0.5);
            if !on_disc(mid) {
                continue;
            }
            let ka = reg(p0, &mut vpos);
            let kb = reg(p1, &mut vpos);
            if ka != kb {
                subs.push(Sub {
                    a: ka,
                    b: kb,
                    kind: Kind::Line,
                });
            }
        }
    }

    // Circle nodes: every registered vertex lying on the circle. Consecutive
    // nodes (by angle, with wrap) bound one gap arc — no node lies inside a gap.
    let mut nodes: Vec<((i64, i64), f64)> = vpos
        .iter()
        .filter_map(|(k, p)| {
            let dv = *p - cu;
            let dist = dv.length();
            ((dist - r).abs() <= tol * 100.0).then(|| (*k, dv.y().atan2(dv.x()).rem_euclid(TAU)))
        })
        .collect();
    nodes.compact_sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));
    nodes.dedup_by(|a, b| (a.1 - b.1).abs() < 1e-9 || a.0 == b.0);
    if nodes.len() < 2 {
        return Ok(None);
    }

    // A minor-arc gap whose two endpoints are ALSO joined directly by a chord
    // (Line sub) forms a co-endpoint lens (a thin crescent: arc + chord sharing
    // both vertices). `merge_duplicate_edges` keys edges by endpoint pair alone,
    // so it would collapse the arc and chord into one edge and degenerate the
    // lens face (and, where the arc is a shared rim, fold in the adjacent face's
    // copies too). Splitting the arc at its angular midpoint adds an interior
    // on-circle vertex that breaks the shared-endpoint collision;
    // `split_arc_edges_at_collinear_vertices` then propagates the identical cut
    // to the coincident rim arc on the neighbouring (e.g. cylinder-wall) face,
    // keeping the shared rim consistent on both sides. Restricted to minor arcs
    // (< π): a crescent lens is always minor, while a semicircle/major-arc
    // partition (a diameter cut's half-discs, a corner bite's major remnant) is
    // a calibrated shape that carries its own interior vertices — left untouched.
    let mut chord_pairs: DetHashSet<((i64, i64), (i64, i64))> = DetHashSet::default();
    for s in &subs {
        if matches!(s.kind, Kind::Line) {
            chord_pairs.insert(if s.a <= s.b { (s.a, s.b) } else { (s.b, s.a) });
        }
    }

    let node_count = nodes.len();
    for idx in 0..node_count {
        let (k_lo, lo) = nodes[idx];
        let (k_hi, hi_raw) = nodes[(idx + 1) % node_count];
        let hi = if idx + 1 == node_count {
            hi_raw + TAU
        } else {
            hi_raw
        };
        if hi - lo < 1e-9 {
            continue;
        }
        let pair = if k_lo <= k_hi {
            (k_lo, k_hi)
        } else {
            (k_hi, k_lo)
        };
        if hi - lo < PI - 1e-6 && chord_pairs.contains(&pair) {
            let mid = 0.5 * (lo + hi);
            let mid_pt = Point2::new(cu.x() + r * mid.cos(), cu.y() + r * mid.sin());
            let before = vpos.len();
            let km = reg(mid_pt, &mut vpos);
            // Split only when the midpoint is a genuinely NEW on-circle vertex.
            // `reg` returns an EXISTING key on a quantization collision (e.g. a
            // chord-interior crossing sharing mid_pt's cell); that vertex is not
            // on this arc, so reusing it would break the `Arc { lo, hi }`
            // invariant (endpoint `a` at angle `lo`, `b` at `hi`) and miscompute
            // DCEL tangents. Defer to the whole arc in that rare case — the lens
            // stays a bigon (safe, never miswound), not degenerate geometry.
            if vpos.len() > before {
                subs.push(Sub {
                    a: k_lo,
                    b: km,
                    kind: Kind::Arc { lo, hi: mid },
                });
                subs.push(Sub {
                    a: km,
                    b: k_hi,
                    kind: Kind::Arc { lo: mid, hi },
                });
                continue;
            }
        }
        subs.push(Sub {
            a: k_lo,
            b: k_hi,
            kind: Kind::Arc { lo, hi },
        });
    }

    if subs.len() < 2 {
        return Ok(None);
    }

    // Reject a dangling interior chord endpoint (degree < 2 at a non-circle
    // vertex): a lone chord ending inside the disc does not partition it, and
    // its pendant would trace an out-and-back slit. The target cases (corner
    // bite: two chords meeting at an interior vertex; diametral cut) have no
    // such danglers.
    let on_circle = |k: (i64, i64)| -> bool {
        vpos.get(&k)
            .is_some_and(|p| ((*p - cu).length() - r).abs() <= tol * 100.0)
    };
    let mut degree: DetHashMap<(i64, i64), usize> = DetHashMap::default();
    for s in &subs {
        *degree.entry(s.a).or_insert(0) += 1;
        *degree.entry(s.b).or_insert(0) += 1;
    }
    if degree.iter().any(|(k, &deg)| deg < 2 && !on_circle(*k)) {
        return Ok(None);
    }

    // Directed half-edges: index 2k forward (a->b), 2k+1 reverse (b->a).
    let dir_angle = |from: (i64, i64), to: (i64, i64)| -> f64 {
        let a = vpos[&from];
        let b = vpos[&to];
        (b.y() - a.y()).atan2(b.x() - a.x())
    };
    let mut halfs: Vec<He> = Vec::with_capacity(subs.len() * 2);
    for s in &subs {
        match s.kind {
            Kind::Line => {
                let fa = dir_angle(s.a, s.b);
                halfs.push(He {
                    from: s.a,
                    to: s.b,
                    out_ang: fa,
                    in_ang: fa,
                    kind: HeKind::Line,
                });
                let ra = dir_angle(s.b, s.a);
                halfs.push(He {
                    from: s.b,
                    to: s.a,
                    out_ang: ra,
                    in_ang: ra,
                    kind: HeKind::Line,
                });
            }
            Kind::Arc { lo, hi } => {
                // a is the node at `lo`, b at `hi`.
                halfs.push(He {
                    from: s.a,
                    to: s.b,
                    out_ang: lo + PI * 0.5,
                    in_ang: hi + PI * 0.5,
                    kind: HeKind::ArcCcw { lo, hi },
                });
                halfs.push(He {
                    from: s.b,
                    to: s.a,
                    out_ang: hi - PI * 0.5,
                    in_ang: lo - PI * 0.5,
                    kind: HeKind::ArcCw { lo, hi },
                });
            }
        }
    }

    let mut out_at: DetHashMap<(i64, i64), Vec<usize>> = DetHashMap::default();
    for (hi, h) in halfs.iter().enumerate() {
        out_at.entry(h.from).or_default().push(hi);
    }

    // Trace minimal faces: from each unused half-edge, at each arrival pick the
    // next outgoing half-edge minimizing the CCW turn from the reverse of the
    // arriving tangent (hug left = minimal CCW-bounded face).
    let mut used = vec![false; halfs.len()];
    let mut faces: Vec<Vec<usize>> = Vec::new();
    for start in 0..halfs.len() {
        if used[start] {
            continue;
        }
        let mut face: Vec<usize> = Vec::new();
        let mut cur = start;
        let mut ok = true;
        loop {
            if used[cur] {
                ok = cur == start && !face.is_empty();
                break;
            }
            used[cur] = true;
            face.push(cur);
            let arrive_to = halfs[cur].to;
            if arrive_to == halfs[start].from && !face.is_empty() {
                break;
            }
            let back_angle = (halfs[cur].in_ang + PI).rem_euclid(TAU);
            let twin = cur ^ 1;
            let Some(cands) = out_at.get(&arrive_to) else {
                ok = false;
                break;
            };
            let mut best: Option<usize> = None;
            let mut best_off = f64::MAX;
            for &c in cands {
                if used[c] || c == twin {
                    continue;
                }
                let off = (halfs[c].out_ang - back_angle).rem_euclid(TAU);
                if off < best_off {
                    best_off = off;
                    best = Some(c);
                }
            }
            let next = best.or_else(|| cands.iter().copied().find(|&c| !used[c] && c == twin));
            let Some(next) = next else {
                ok = false;
                break;
            };
            if next == start {
                break;
            }
            cur = next;
            if face.len() > halfs.len() {
                ok = false;
                break;
            }
        }
        if ok && face.len() >= 2 {
            faces.push(face);
        }
    }
    if faces.len() < 2 {
        return Ok(None);
    }

    // Sampled UV polygon of a traced face (arcs densified) for area + seed.
    let arc_pt =
        |phi: f64| -> Point2 { Point2::new(cu.x() + r * phi.cos(), cu.y() + r * phi.sin()) };
    let face_poly = |face: &[usize]| -> Vec<Point2> {
        let mut pts = Vec::with_capacity(face.len() * 4);
        for &h in face {
            let he = &halfs[h];
            pts.push(vpos[&he.from]);
            match he.kind {
                HeKind::Line => {}
                HeKind::ArcCcw { lo, hi } => {
                    for k in 1..8 {
                        pts.push(arc_pt(lo + (hi - lo) * f64::from(k) / 8.0));
                    }
                }
                HeKind::ArcCw { lo, hi } => {
                    for k in 1..8 {
                        pts.push(arc_pt(hi + (lo - hi) * f64::from(k) / 8.0));
                    }
                }
            }
        }
        pts
    };
    let face_area = |face: &[usize]| -> f64 { signed_area_2d(&face_poly(face)) };

    let Some(outer_idx) = (0..faces.len()).max_by(|&a, &b| {
        face_area(&faces[a])
            .abs()
            .partial_cmp(&face_area(&faces[b]).abs())
            .unwrap_or(std::cmp::Ordering::Equal)
    }) else {
        return Ok(None);
    };
    let outer_area = face_area(&faces[outer_idx]).abs();
    if outer_area < tol * tol {
        return Ok(None);
    }

    // A clean tiling: the interior faces' areas sum to the unbounded face's
    // area. A mistrace (double-covered or dropped region) fails this — defer.
    let interior: Vec<usize> = (0..faces.len())
        .filter(|&i| i != outer_idx && face_area(&faces[i]).abs() > tol * tol)
        .collect();
    if interior.is_empty() {
        return Ok(None);
    }
    let interior_sum: f64 = interior.iter().map(|&i| face_area(&faces[i]).abs()).sum();
    if (interior_sum - outer_area).abs() > outer_area.mul_add(1e-4, tol * tol) {
        return Ok(None);
    }

    // Reconstruct one directed half-edge as a true Line / trimmed-arc edge.
    let mk_edge = |h: usize| -> Result<Option<OrientedPCurveEdge>, AlgoError> {
        let he = &halfs[h];
        let su = vpos[&he.from];
        let eu = vpos[&he.to];
        match he.kind {
            HeKind::Line => {
                let dir = eu - su;
                let len = dir.length();
                let direction = if len > 1e-12 {
                    Vec2::new(dir.x() / len, dir.y() / len)
                } else {
                    Vec2::new(1.0, 0.0)
                };
                let Ok(line) =
                    Line2D::new(su, direction).or_else(|_| Line2D::new(su, Vec2::new(1.0, 0.0)))
                else {
                    return Ok(None);
                };
                let pcurve = Curve2D::Line(line);
                Ok(Some(OrientedPCurveEdge {
                    curve_3d: EdgeCurve::Line,
                    trim: None,
                    pcurve,
                    start_uv: su,
                    end_uv: eu,
                    start_3d: frame.evaluate(su.x(), su.y()),
                    end_3d: frame.evaluate(eu.x(), eu.y()),
                    forward: true,
                    source_edge_idx: None,
                    pave_block_id: None,
                    source_topo_edge: None,
                }))
            }
            HeKind::ArcCcw { lo, hi } | HeKind::ArcCw { lo, hi } => {
                // ArcCcw traverses lo->hi (from=lo node), ArcCw hi->lo (from=hi
                // node). `aligned` traces CCW; `aligned_rev` traces CW — either
                // way the trimmed span is the gap, oriented from->to.
                let ccw = matches!(he.kind, HeKind::ArcCcw { .. });
                let (from_phi, to_phi) = if ccw { (lo, hi) } else { (hi, lo) };
                let s3 = aligned.evaluate(from_phi);
                let e3 = aligned.evaluate(to_phi);
                let curve = if ccw {
                    EdgeCurve::Circle(aligned.clone())
                } else {
                    EdgeCurve::Circle(aligned_rev.clone())
                };
                let trim = if ccw {
                    (from_phi, to_phi)
                } else {
                    let start_parameter = aligned_rev.project(s3);
                    (start_parameter, start_parameter + (from_phi - to_phi))
                };
                let pcurve = compute_pcurve_on_surface_in_domain(
                    &curve,
                    s3,
                    e3,
                    trim,
                    surface,
                    &[],
                    Some(frame),
                )?;
                Ok(Some(OrientedPCurveEdge {
                    trim: Some(trim),
                    curve_3d: curve,
                    pcurve,
                    start_uv: frame.project(s3),
                    end_uv: frame.project(e3),
                    start_3d: s3,
                    end_3d: e3,
                    forward: true,
                    source_edge_idx: None,
                    pave_block_id: None,
                    source_topo_edge: None,
                }))
            }
        }
    };

    let mut result = Vec::with_capacity(interior.len());
    for &fi in &interior {
        let face = &faces[fi];
        let poly = face_poly(face);
        let seed = sample_interior_point(&poly);
        // Normalize to CCW (positive area). Reverse via twin half-edges so each
        // arc re-derives its own orientation rather than swapping endpoints
        // (which would flip an arc to its complement).
        let ordered: Vec<usize> = if signed_area_2d(&poly) >= 0.0 {
            face.clone()
        } else {
            face.iter().rev().map(|&h| h ^ 1).collect()
        };
        let mut wire = Vec::with_capacity(ordered.len());
        for h in ordered {
            let Some(edge) = mk_edge(h)? else {
                return Ok(None);
            };
            wire.push(edge);
        }
        result.push(SplitSubFace {
            surface: surface.clone(),
            outer_wire: wire,
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(frame.evaluate(seed.x(), seed.y())),
        });
    }
    Ok((!result.is_empty()).then_some(result))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::{
        FaceId, OrientedPCurveEdge, PlaneFrame, SectionEdge, arc_covers_segment,
        point_in_hole_loops_uv,
    };
    use remus_math::curves::Circle3D;
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::surfaces::CylindricalSurface;
    use remus_math::vec::{Point2, Point3, Vec2, Vec3};
    use remus_topology::edge::EdgeCurve;
    use remus_topology::face::FaceSurface;
    use std::f64::consts::{PI, TAU};

    fn dummy_pcurve() -> Curve2D {
        Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap())
    }

    fn arc_edge(
        circle: &Circle3D,
        start_angle: f64,
        end_angle: f64,
        forward: bool,
    ) -> OrientedPCurveEdge {
        OrientedPCurveEdge {
            curve_3d: EdgeCurve::Circle(circle.clone()),
            trim: None,
            pcurve: dummy_pcurve(),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(0.0, 0.0),
            start_3d: circle.evaluate(start_angle),
            end_3d: circle.evaluate(end_angle),
            forward,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        }
    }

    fn line_chord(start: Point3, end: Point3) -> OrientedPCurveEdge {
        OrientedPCurveEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve: dummy_pcurve(),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(0.0, 0.0),
            start_3d: start,
            end_3d: end,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        }
    }

    /// A slab tilted so each face meets the north hemisphere in one minor
    /// arc cuts it into a cap lens, a band and the rest. The band is thinner
    /// than the sagitta of chords sampling its arcs, so a sample read inside
    /// those chords can land in the cap. Each cell's sample must lie on the
    /// sides of the exact section planes that bound it.
    #[test]
    fn circular_cells_beside_a_thin_band_are_sampled_inside_their_own_cell() {
        use remus_math::surfaces::SphericalSurface;

        let arc = |circle: &Circle3D, from: Point3, to: Point3, keep: &dyn Fn(Point3) -> bool| {
            let start = circle.project(from);
            let end = start + (circle.project(to) - start).rem_euclid(TAU);
            let forward = keep(circle.evaluate(f64::midpoint(start, end)));
            let trim = if forward {
                (start, end)
            } else {
                (end - TAU, start)
            };
            OrientedPCurveEdge {
                trim: Some(trim),
                start_3d: from,
                end_3d: to,
                forward,
                ..arc_edge(circle, start, end, true)
            }
        };
        for (scale, center) in [
            (1.0, Point3::new(0.0, 0.0, 0.0)),
            (40.0, Point3::new(3e3, -2e3, 5e2)),
        ] {
            let radius = 5.0 * scale;
            let up = Vec3::new(0.0, 0.0, 1.0);
            let surface = FaceSurface::Sphere(SphericalSurface::new(center, radius).unwrap());
            let seam = Circle3D::new(center, up, radius).unwrap();
            for (tilt, near, width) in [
                (0.3, 1.5, 1e-3),
                (0.3, 1.5, 1e-4),
                (0.6, 3.0, 5e-4),
                (0.3, 1.5, 0.5),
            ] {
                let (near, far) = (near * scale, (near + width) * scale);
                let normal = Vec3::new(f64::cos(tilt), 0.0, -f64::sin(tilt));
                let height = |p: Point3| (p - center).dot(normal);
                let section = |d: f64| {
                    let x = d / tilt.cos();
                    let y = (radius * radius - x * x).sqrt();
                    let circle = Circle3D::new(
                        center + normal * d,
                        normal,
                        (radius * radius - d * d).sqrt(),
                    )
                    .unwrap();
                    (
                        circle,
                        center + Vec3::new(x, y, 0.0),
                        center + Vec3::new(x, -y, 0.0),
                    )
                };
                let ((inner, a2, b2), (outer, a1, b1)) = (section(near), section(far));
                let north = |p: Point3| (p - center).dot(up) > 0.0;
                let short = |from: Point3, to: Point3| {
                    move |p: Point3| (p - from).length() < (to - from).length()
                };
                let cap = vec![
                    arc(&outer, a1, b1, &north),
                    arc(&seam, b1, a1, &|p| height(p) > far),
                ];
                let band = vec![
                    arc(&inner, a2, b2, &north),
                    arc(&seam, b2, b1, &short(b2, b1)),
                    arc(&outer, b1, a1, &north),
                    arc(&seam, a1, a2, &short(a1, a2)),
                ];
                let rest = vec![
                    arc(&inner, b2, a2, &north),
                    arc(&seam, a2, b2, &|p| height(p) < near),
                ];
                let arcs: Vec<_> = [&cap, &band, &rest]
                    .into_iter()
                    .flatten()
                    .cloned()
                    .collect();
                let cells: [(&[OrientedPCurveEdge], f64, f64); 3] = [
                    (&cap, far, f64::INFINITY),
                    (&band, near, far),
                    (&rest, -f64::INFINITY, near),
                ];
                for (cell, lo, hi) in cells {
                    let clockwise = if super::sphere_loop_projected_area(cell, up).unwrap() > 0.0 {
                        super::reverse_loop(cell)
                    } else {
                        cell.to_vec()
                    };
                    let p = super::circular_cell_point(&surface, &clockwise, &arcs, 1e-7).unwrap();
                    assert!(((p - center).length() - radius).abs() < 1e-9 * radius);
                    assert!(north(p), "{scale} {tilt} {width} {p:?}");
                    assert!(
                        lo < height(p) && height(p) < hi,
                        "{scale} {tilt} {width}: {} not in ({lo}, {hi})",
                        height(p)
                    );
                }
            }
        }
    }

    #[test]
    fn projected_area_retains_trimmed_nurbs_cells_in_both_directions() {
        for shift in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(17.0, -23.0, 31.0)] {
            let origin = Point3::new(0.0, 0.0, 0.0) + shift;
            let a = Point3::new(1.0, 0.0, 0.0) + shift;
            let b = Point3::new(0.0, 1.0, 0.0) + shift;
            let curve = remus_math::nurbs::curve::NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![a, Point3::new(1.0, 1.0, 0.0) + shift, b],
                vec![1.0; 3],
            )
            .unwrap();
            let mut arc = line_chord(a, b);
            arc.curve_3d = EdgeCurve::NurbsCurve(curve);
            arc.trim = Some((0.0, 1.0));
            let region = vec![arc, line_chord(b, origin), line_chord(origin, a)];
            let normal = Vec3::new(0.0, 0.0, 1.0);
            // Green's theorem on x=1-t², y=2t-t² gives twice-area 5/3.
            let area = super::sphere_loop_projected_area(&region, normal).unwrap();
            assert!((area - 5.0 / 3.0).abs() < 1e-11);
            let reversed = super::reverse_loop(&region);
            let area = super::sphere_loop_projected_area(&reversed, normal).unwrap();
            assert!((area + 5.0 / 3.0).abs() < 1e-11);
        }
    }

    /// Mutation survivor (2026-09-06): the circle arm's `v`-axis term in
    /// `sphere_loop_projected_area` flipped sign unnoticed. It only matters
    /// when the circle is off the origin, where `(center − origin) × Δ`
    /// carries the endpoint delta: a quarter sector of radius 2 must
    /// integrate to twice its area, 2π, in both traversal directions.
    #[test]
    fn projected_area_of_an_off_origin_circular_sector_uses_both_circle_axes() {
        let shift = Vec3::new(17.0, -23.0, 31.0);
        let center = Point3::new(0.0, 0.0, 0.0) + shift;
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let circle = Circle3D::new(center, normal, 2.0).unwrap();
        let a = circle.evaluate(0.0);
        let b = circle.evaluate(PI / 2.0);
        let mut arc = line_chord(a, b);
        arc.curve_3d = EdgeCurve::Circle(circle);
        arc.trim = Some((0.0, PI / 2.0));
        let region = vec![arc, line_chord(b, center), line_chord(center, a)];
        let area = super::sphere_loop_projected_area(&region, normal).unwrap();
        assert!((area - 2.0 * PI).abs() < 1e-9, "{area}");
        let reversed = super::reverse_loop(&region);
        let area = super::sphere_loop_projected_area(&reversed, normal).unwrap();
        assert!((area + 2.0 * PI).abs() < 1e-9, "{area}");
    }

    #[test]
    fn arc_covers_chord_within_270_degree_span() {
        // A 270° arc (0 → 3π/2, CCW). A chord whose endpoints lie within
        // that span is covered; a chord in the complementary 90° gap is not.
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let arc = arc_edge(&circle, 0.0, 1.5 * PI, true);
        let tol = 1e-7;

        // Chord between angles 0.5π and π — inside the 270° sweep.
        let inside = line_chord(circle.evaluate(0.5 * PI), circle.evaluate(PI));
        assert!(arc_covers_segment(&arc, &inside, tol));

        // Chord between angles 1.6π and 1.9π — inside the complementary
        // 90° gap, which the arc does NOT cover. The old half-turn wrap
        // mistook this complementary short arc for the real one.
        let outside = line_chord(circle.evaluate(1.6 * PI), circle.evaluate(1.9 * PI));
        assert!(!arc_covers_segment(&arc, &outside, tol));
    }

    #[test]
    fn arc_covers_chord_on_reversed_arc() {
        // Same geometry traversed CW (forward = false): the swept region is
        // the complementary 90° arc, so the membership flips.
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let arc = arc_edge(&circle, 0.0, 1.5 * PI, false);
        let tol = 1e-7;

        let in_gap = line_chord(circle.evaluate(1.6 * PI), circle.evaluate(1.9 * PI));
        assert!(arc_covers_segment(&arc, &in_gap, tol));

        let in_long = line_chord(circle.evaluate(0.5 * PI), circle.evaluate(PI));
        assert!(!arc_covers_segment(&arc, &in_long, tol));
    }

    #[test]
    fn band_interior_antipode_wraps_into_domain() {
        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0)
                .unwrap();
        let surface = FaceSurface::Cylinder(cyl);

        // Seam in (π, 2π): the unwrapped antipode seam_u + π exceeds 2π.
        for &seam_u in &[1.1 * PI, 1.5 * PI, 1.9 * PI] {
            let wrapped = (seam_u + PI).rem_euclid(TAU);
            assert!((0.0..TAU).contains(&wrapped));
            // The wrap is behavior-preserving on a periodic surface: the
            // in-domain parameter evaluates to the same 3D interior point.
            let a = surface.evaluate(seam_u + PI, 3.0).unwrap();
            let b = surface.evaluate(wrapped, 3.0).unwrap();
            assert!((a - b).length() < 1e-9);
        }
    }

    #[test]
    fn hole_containment_even_odd_inside_vs_outside() {
        // A square hole loop in (u, v) around (u=1.0, v=10.0), as the segment
        // list `cylinder_cone_remainder_interior` builds. The remainder
        // interior-point search rejects any candidate INSIDE this hole.
        let (uc, vc, h) = (1.0_f64, 10.0_f64, 0.5_f64);
        let corners = [
            (uc - h, vc - h),
            (uc + h, vc - h),
            (uc + h, vc + h),
            (uc - h, vc + h),
        ];
        let mut segs: Vec<(f64, f64, f64, f64)> = Vec::new();
        for i in 0..4 {
            let (mut a_u, mut a_v) = corners[i];
            let (mut b_u, mut b_v) = corners[(i + 1) % 4];
            if a_u > b_u {
                std::mem::swap(&mut a_u, &mut b_u);
                std::mem::swap(&mut a_v, &mut b_v);
            }
            segs.push((a_u, a_v, b_u, b_v));
        }
        // Centre of the hole → inside.
        assert!(
            point_in_hole_loops_uv(&segs, uc, vc),
            "hole centre is inside"
        );
        // Well outside the hole (different u and v) → outside.
        assert!(
            !point_in_hole_loops_uv(&segs, uc + 2.0, vc),
            "a point clear of the hole in u is outside"
        );
        assert!(
            !point_in_hole_loops_uv(&segs, uc, vc + 2.0),
            "a point clear of the hole in v is outside"
        );
        // No segments → never inside.
        assert!(!point_in_hole_loops_uv(&[], uc, vc));
    }

    #[test]
    fn hole_containment_handles_seam_crossing_loop() {
        // A square hole loop straddling the u-seam: its corners sit at u≈TAU−h
        // and u≈+h (i.e. the loop wraps across u=0). The projection unwraps each
        // step (|Δu| ≤ π) so the loop is a CLOSED boundary in an extended u-frame;
        // a point inside it (at the seam, u=0) must read inside, and a point on
        // the far side (u=π) must read outside. Before the seam-crossing fix the
        // wrap segment was dropped, leaving an open boundary that mis-classified.
        use std::f64::consts::{PI, TAU};
        let vc = 10.0_f64;
        let h = 0.5_f64;
        // Corners walked in order around the seam: (TAU−h, lo) → (h, lo) →
        // (h, hi) → (TAU−h, hi). Build segments by unwrapping like the
        // production projection does.
        let corners = [
            (TAU - h, vc - h),
            (h, vc - h),
            (h, vc + h),
            (TAU - h, vc + h),
        ];
        let mut segs: Vec<(f64, f64, f64, f64)> = Vec::new();
        let mut prev = corners[corners.len() - 1];
        for &(u, v) in &corners {
            let (pu, pv) = prev;
            let wrapped_delta = ((u - pu + PI).rem_euclid(TAU)) - PI;
            let u_un = pu + wrapped_delta;
            let seg = if pu <= u_un {
                (pu, pv, u_un, v)
            } else {
                (u_un, v, pu, pv)
            };
            segs.push(seg);
            prev = (u, v);
        }
        // At the seam (u=0, inside the wrapped loop) → inside.
        assert!(
            point_in_hole_loops_uv(&segs, 0.0, vc),
            "seam-crossing hole contains the seam point"
        );
        // Just inside on the +u side and the wrap side.
        assert!(point_in_hole_loops_uv(&segs, 0.25, vc));
        assert!(point_in_hole_loops_uv(&segs, TAU - 0.25, vc));
        // Far side of the cylinder (u=π) → outside.
        assert!(
            !point_in_hole_loops_uv(&segs, PI, vc),
            "the opposite side of the wall is outside the seam-crossing hole"
        );
        // Outside in v at the seam → outside.
        assert!(!point_in_hole_loops_uv(&segs, 0.0, vc + 2.0));
    }

    #[test]
    fn remainder_interior_point_is_outside_the_lens_hole() {
        // A full cylinder wall (z-axis, r=3, v∈[0,20]) with one closed-circle
        // hole on the wall near (u=0, v=10): the chosen interior point must be
        // OUTSIDE the hole (Finding B — an uncontained point would drop the
        // wall face at classification).
        use super::super::super::split_types::SplitSubFace;
        use crate::ds::Rank;
        use remus_topology::topology::Topology;

        // A real FaceId for the `parent` field (never read by the function under
        // test, but the struct requires a valid handle).
        let mut dummy_topo = Topology::new();
        let parent = remus_topology::test_utils::make_unit_square_face(&mut dummy_topo);

        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 3.0)
                .unwrap();
        let surface = FaceSurface::Cylinder(cyl);

        // Outer wire: bottom rim (v=0), seam up (u=0), top rim (v=20), seam down.
        let bot = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 3.0).unwrap();
        let top =
            Circle3D::new(Point3::new(0.0, 0.0, 20.0), Vec3::new(0.0, 0.0, 1.0), 3.0).unwrap();
        let outer = vec![
            arc_edge(&bot, 0.0, TAU, true),
            line_chord(Point3::new(3.0, 0.0, 0.0), Point3::new(3.0, 0.0, 20.0)),
            arc_edge(&top, 0.0, TAU, true),
            line_chord(Point3::new(3.0, 0.0, 20.0), Point3::new(3.0, 0.0, 0.0)),
        ];

        // Hole: a small circle ON the cylinder wall near (u≈0, v=10). Centre on
        // the surface at (3,0,10); the hole loop is a circle of radius 1 in the
        // tangent plane (u,z) — small enough to stay on the wall band.
        let hole_center = Point3::new(3.0, 0.0, 10.0);
        let hole_normal = Vec3::new(1.0, 0.0, 0.0); // wall outward normal at u=0
        let hole = Circle3D::new(hole_center, hole_normal, 1.0).unwrap();
        let inner = vec![vec![arc_edge(&hole, 0.0, TAU, true)]];

        let sub = SplitSubFace {
            surface,
            outer_wire: outer,
            inner_wires: inner,
            reversed: false,
            parent,
            rank: Rank::A,
            precomputed_interior: None,
        };

        let p = super::cylinder_cone_remainder_interior(&sub).unwrap();
        // The point is ON the cylinder (radius 3 from the axis).
        let radial = (p.x() * p.x() + p.y() * p.y()).sqrt();
        assert!((radial - 3.0).abs() < 1e-6, "interior point on the wall");
        // The point is CLEAR of the hole (well outside its 1-unit circle).
        assert!(
            (p - hole_center).length() > 1.5,
            "interior point must be clear of the hole, got dist {}",
            (p - hole_center).length()
        );
    }

    #[test]
    fn remainder_interior_found_for_thin_kept_strip() {
        // A narrow wall band v∈[8,12] mostly filled by a large lens hole centred
        // at v=10, leaving only thin kept strips near the rims. The two-pass grid
        // (coarse then dense) must still return an ON-WALL point CLEAR of the
        // hole — never `None`, which would abort the analytic split. Exercises
        // robustness of the contained-interior search on a thin remainder.
        use super::super::super::split_types::SplitSubFace;
        use crate::ds::Rank;
        use remus_topology::topology::Topology;

        let mut dummy_topo = Topology::new();
        let parent = remus_topology::test_utils::make_unit_square_face(&mut dummy_topo);

        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 3.0)
                .unwrap();
        let surface = FaceSurface::Cylinder(cyl);

        // Narrow band v∈[8,12].
        let bot = Circle3D::new(Point3::new(0.0, 0.0, 8.0), Vec3::new(0.0, 0.0, 1.0), 3.0).unwrap();
        let top =
            Circle3D::new(Point3::new(0.0, 0.0, 12.0), Vec3::new(0.0, 0.0, 1.0), 3.0).unwrap();
        let outer = vec![
            arc_edge(&bot, 0.0, TAU, true),
            line_chord(Point3::new(3.0, 0.0, 8.0), Point3::new(3.0, 0.0, 12.0)),
            arc_edge(&top, 0.0, TAU, true),
            line_chord(Point3::new(3.0, 0.0, 12.0), Point3::new(3.0, 0.0, 8.0)),
        ];

        // Big hole centred at (3,0,10) nearly filling the 4-unit band.
        let hole_center = Point3::new(3.0, 0.0, 10.0);
        let hole = Circle3D::new(hole_center, Vec3::new(1.0, 0.0, 0.0), 1.9).unwrap();
        let inner = vec![vec![arc_edge(&hole, 0.0, TAU, true)]];

        let sub = SplitSubFace {
            surface,
            outer_wire: outer,
            inner_wires: inner,
            reversed: false,
            parent,
            rank: Rank::A,
            precomputed_interior: None,
        };

        // The two-pass search must find a contained point in the thin kept strip.
        let p = super::cylinder_cone_remainder_interior(&sub).unwrap();
        let radial = (p.x() * p.x() + p.y() * p.y()).sqrt();
        assert!((radial - 3.0).abs() < 1e-6, "interior point on the wall");
        assert!(
            (p - hole_center).length() > 1.9,
            "interior point must be outside the hole, got dist {}",
            (p - hole_center).length()
        );
    }

    #[test]
    fn converted_wall_remainder_interior_lands_below_a_transverse_section_ring() {
        // The B-family shape: a `to_nurbs` exact-rational wall (r=5, z∈[0,10])
        // with a transverse section ring at z=7.5 as its hole. The remainder
        // probe must land on the wall BELOW the ring (the kept band), never
        // inside the dropped cap above it.
        use super::super::super::split_types::SplitSubFace;
        use crate::ds::Rank;
        use remus_topology::topology::Topology;

        let mut dummy_topo = Topology::new();
        let parent = remus_topology::test_utils::make_unit_square_face(&mut dummy_topo);

        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 5.0)
                .unwrap();
        let wall = cyl.to_nurbs(0.0, 10.0).unwrap();
        let surface = FaceSurface::Nurbs(wall);

        // Outer wire: bottom rim (z=0), seam up, top rim (z=10), seam down.
        let bot = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
        let top =
            Circle3D::new(Point3::new(0.0, 0.0, 10.0), Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
        let outer = vec![
            arc_edge(&bot, 0.0, TAU, true),
            line_chord(Point3::new(5.0, 0.0, 0.0), Point3::new(5.0, 0.0, 10.0)),
            arc_edge(&top, 0.0, TAU, true),
            line_chord(Point3::new(5.0, 0.0, 10.0), Point3::new(5.0, 0.0, 0.0)),
        ];

        // Hole: the transverse section ring at z=7.5.
        let ring =
            Circle3D::new(Point3::new(0.0, 0.0, 7.5), Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
        let inner = vec![vec![arc_edge(&ring, 0.0, TAU, true)]];

        let sub = SplitSubFace {
            surface,
            outer_wire: outer,
            inner_wires: inner,
            reversed: false,
            parent,
            rank: Rank::A,
            precomputed_interior: None,
        };

        let p = super::converted_wall_remainder_interior(&sub).unwrap();
        let radial = (p.x() * p.x() + p.y() * p.y()).sqrt();
        assert!(
            (radial - 5.0).abs() < 1e-6,
            "interior point on the wall, got {p:?}"
        );
        assert!(
            p.z() < 7.5 - 1e-6,
            "interior point must land below the section ring, got {p:?}"
        );
    }

    #[test]
    fn converted_wall_with_one_transverse_ring_splits_into_two_bands() {
        // The band path proper: the same r=5, z∈[0,10] exact-rational wall
        // with ONE closed transverse Circle section at z=7.5 must split into
        // exactly two stacked bands (below and above the ring). Pins the
        // weld-scale `close_tol = tol * 100` calibration: an additive
        // `tol + 100` would swallow the whole 10-unit wall height in the
        // "degenerate axial extent" guard and decline the split entirely.
        use crate::ds::Rank;
        use remus_topology::topology::Topology;

        let mut dummy_topo = Topology::new();
        let parent = remus_topology::test_utils::make_unit_square_face(&mut dummy_topo);

        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 5.0)
                .unwrap();
        let surface = FaceSurface::Nurbs(cyl.to_nurbs(0.0, 10.0).unwrap());

        let bot = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
        let top =
            Circle3D::new(Point3::new(0.0, 0.0, 10.0), Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
        let boundary = vec![
            arc_edge(&bot, 0.0, TAU, true),
            line_chord(Point3::new(5.0, 0.0, 0.0), Point3::new(5.0, 0.0, 10.0)),
            arc_edge(&top, 0.0, TAU, true),
            line_chord(Point3::new(5.0, 0.0, 10.0), Point3::new(5.0, 0.0, 0.0)),
        ];

        let ring =
            Circle3D::new(Point3::new(0.0, 0.0, 7.5), Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
        let seam = ring.evaluate(0.0);
        let section = SectionEdge {
            curve_3d: EdgeCurve::Circle(ring),
            trim: None,
            pcurve_a: dummy_pcurve(),
            pcurve_b: dummy_pcurve(),
            start: seam,
            end: seam,
            start_uv_a: None,
            end_uv_a: None,
            start_uv_b: None,
            end_uv_b: None,
            target_face: None,
            pave_block_id: None,
        };

        let tol = 1e-7;
        let bands = super::split_converted_wall_into_bands(
            &surface,
            &boundary,
            std::slice::from_ref(&section),
            Rank::A,
            false,
            parent,
            tol,
        )
        .expect("one transverse ring on a converted wall must take the band path");
        assert_eq!(bands.len(), 2, "one ring splits the wall into two bands");

        // Every band is a closed four-piece loop (lower level, seam up,
        // upper level, seam down) whose interior probe sits on the wall
        // strictly between its own two levels.
        let mut mids: Vec<f64> = Vec::new();
        for band in &bands {
            assert_eq!(band.outer_wire.len(), 4, "band wire pieces");
            assert!(band.inner_wires.is_empty());
            for w in band.outer_wire.windows(2) {
                assert!(
                    (w[0].end_3d - w[1].start_3d).length() <= tol * 100.0,
                    "band wire must chain: {:?} -> {:?}",
                    w[0].end_3d,
                    w[1].start_3d
                );
            }
            let first = band.outer_wire.first().unwrap();
            let last = band.outer_wire.last().unwrap();
            assert!((last.end_3d - first.start_3d).length() <= tol * 100.0);
            let p = band.precomputed_interior.expect("band interior probe");
            let radial = (p.x() * p.x() + p.y() * p.y()).sqrt();
            assert!((radial - 5.0).abs() < 1e-6, "interior on the wall: {p:?}");
            mids.push(p.z());
        }
        mids.sort_by(f64::total_cmp);
        assert!(
            (mids[0] - 3.75).abs() < 1e-6,
            "lower band mid-height {}",
            mids[0]
        );
        assert!(
            (mids[1] - 8.75).abs() < 1e-6,
            "upper band mid-height {}",
            mids[1]
        );
    }

    // ── build_seam_arcs ────────────────────────────────────────────────────

    fn chord_edge(start: Point3, end: Point3) -> OrientedPCurveEdge {
        OrientedPCurveEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve: dummy_pcurve(),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(0.0, 0.0),
            start_3d: start,
            end_3d: end,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        }
    }

    /// The sphere seam is rebuilt as its exact circle and split at the open
    /// arcs' endpoints. Mutation testing found that returning an empty arc
    /// list went unnoticed (the caller only checks for `None`), so pin the
    /// arc count, the circle they lie on, and that they chain end to end.
    #[test]
    fn seam_arcs_are_the_exact_seam_circle_split_at_the_crossings() {
        use remus_math::surfaces::SphericalSurface;

        let surface =
            FaceSurface::Sphere(SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 2.0).unwrap());
        // Boundary polygon: a square inscribed in the equator (z = 0). Only the
        // vertex positions matter to the seam-plane fit.
        let px = Point3::new(2.0, 0.0, 0.0);
        let py = Point3::new(0.0, 2.0, 0.0);
        let nx = Point3::new(-2.0, 0.0, 0.0);
        let ny = Point3::new(0.0, -2.0, 0.0);
        let boundary = vec![
            chord_edge(px, py),
            chord_edge(py, nx),
            chord_edge(nx, ny),
            chord_edge(ny, px),
        ];
        // Two open arcs crossing the seam at the four axis points.
        let open = vec![chord_edge(px, py), chord_edge(nx, ny)];

        let arcs = super::build_seam_arcs(&surface, &boundary, &open, 1e-7)
            .expect("sphere seam projections must succeed")
            .expect("four distinct crossings on the equator must yield seam arcs");

        assert_eq!(
            arcs.len(),
            4,
            "one seam arc between each consecutive crossing"
        );
        for (i, arc) in arcs.iter().enumerate() {
            assert!(
                matches!(arc.curve_3d, EdgeCurve::Circle(_)),
                "seam arc {i} is not a circle: {:?}",
                arc.curve_3d
            );
            let EdgeCurve::Circle(circle) = &arc.curve_3d else {
                return;
            };
            assert!(
                (circle.radius() - 2.0).abs() < 1e-9
                    && (circle.center() - Point3::new(0.0, 0.0, 0.0)).length() < 1e-9,
                "seam arc {i} must lie on the equator circle, got {circle:?}"
            );
            assert!(
                ((arc.start_3d - Point3::new(0.0, 0.0, 0.0)).length() - 2.0).abs() < 1e-9
                    && ((arc.end_3d - Point3::new(0.0, 0.0, 0.0)).length() - 2.0).abs() < 1e-9,
                "seam arc {i} endpoints must sit on the sphere"
            );
            let next = &arcs[(i + 1) % arcs.len()];
            assert!(
                (arc.end_3d - next.start_3d).length() < 1e-9,
                "seam arc {i} must end where the next one starts"
            );
            let (t0, t1) = arc
                .trim
                .expect("seam arcs carry an exact parameter interval");
            assert!(
                (t1 - t0 - std::f64::consts::FRAC_PI_2).abs() < 1e-9,
                "four equally spaced crossings give quarter-turn arcs, got {}",
                t1 - t0
            );
        }
    }

    // ── try_split_disk_by_chords ───────────────────────────────────────────

    fn disk_test_frame() -> PlaneFrame {
        PlaneFrame::from_normal_and_point(Vec3::new(0.0, 0.0, 1.0), Point3::new(0.0, 0.0, 0.0))
    }

    fn dummy_face_id() -> FaceId {
        let mut topo = remus_topology::topology::Topology::new();
        remus_topology::test_utils::make_unit_square_face(&mut topo)
    }

    fn nested_square_region(half: f64, frame: &PlaneFrame) -> super::SplitSubFace {
        let points = [
            Point3::new(-half, -half, 0.),
            Point3::new(half, -half, 0.),
            Point3::new(half, half, 0.),
            Point3::new(-half, half, 0.),
        ];
        let outer_wire = (0..4)
            .map(|i| {
                let mut edge = line_chord(points[i], points[(i + 1) % 4]);
                edge.start_uv = frame.project(edge.start_3d);
                edge.end_uv = frame.project(edge.end_3d);
                edge
            })
            .collect();
        super::SplitSubFace {
            surface: FaceSurface::Plane {
                normal: Vec3::new(0., 0., 1.),
                d: 0.,
            },
            outer_wire,
            inner_wires: Vec::new(),
            reversed: false,
            parent: dummy_face_id(),
            rank: super::Rank::A,
            precomputed_interior: Some(Point3::new(0., 0., -1e-6)),
        }
    }

    #[test]
    fn nested_region_probes_use_a_unit_normal_distance() {
        let frame = disk_test_frame();
        for magnitude in [1e-3, 1., 1e6] {
            for sign in [-1., 1.] {
                let mut regions = vec![
                    nested_square_region(2., &frame),
                    nested_square_region(1., &frame),
                ];
                let mut holes = regions
                    .iter()
                    .map(|r| super::reverse_loop(&r.outer_wire))
                    .collect();
                super::nest_internal_plane_regions(
                    &mut regions,
                    &mut holes,
                    &frame,
                    Vec3::new(0., 0., magnitude * sign),
                )
                .unwrap();
                let point = regions[0].precomputed_interior.unwrap();
                assert!((point.z() + sign * 1e-6).abs() < 1e-15);
                assert!(point.x().abs() < 2. && point.y().abs() < 2.);
                assert!(point.x().abs() > 1. || point.y().abs() > 1.);
                assert_eq!(regions[0].inner_wires.len(), 1);
            }
        }
    }

    #[test]
    fn unqualified_nested_region_refuses_before_changing_holes_or_probes() {
        let frame = disk_test_frame();
        let mut regions = vec![
            nested_square_region(2., &frame),
            nested_square_region(1., &frame),
        ];
        // An existing boundary covers every candidate in this region. None
        // may be replaced with an on-plane generic classification point.
        let covering_hole = super::reverse_loop(&regions[0].outer_wire);
        regions[0].inner_wires.push(covering_hole);
        let old_probe = regions[0].precomputed_interior;
        let mut holes: Vec<_> = regions
            .iter()
            .map(|r| super::reverse_loop(&r.outer_wire))
            .collect();
        let error = super::nest_internal_plane_regions(
            &mut regions,
            &mut holes,
            &frame,
            Vec3::new(0., 0., 1.),
        )
        .unwrap_err();
        assert!(matches!(error, super::AlgoError::FaceSplitFailed(_)));
        assert_eq!(regions[0].inner_wires.len(), 1);
        assert_eq!(regions[0].precomputed_interior, old_probe);
        assert_eq!(holes.len(), 2);
    }

    fn section_chord(start: Point3, end: Point3) -> SectionEdge {
        SectionEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve_a: dummy_pcurve(),
            pcurve_b: dummy_pcurve(),
            start,
            end,
            start_uv_a: None,
            end_uv_a: None,
            start_uv_b: None,
            end_uv_b: None,
            target_face: None,
            pave_block_id: None,
        }
    }

    fn arc_span(e: &OrientedPCurveEdge) -> f64 {
        let (a, b) = e.domain();
        (b - a).abs()
    }

    #[test]
    fn disk_cut_by_corner_chords_yields_two_analytic_regions() {
        use crate::ds::Rank;
        // r=8 disc on z=0, bitten at the +x+y corner by two chords meeting at the
        // interior vertex (5,5) and reaching the rim at (5,√39) and (√39,5). The
        // remnant (disc minus corner) has a ~347° major arc whose chord cuts
        // across the disc — the case the generic arrangement mistraces.
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 8.0).unwrap();
        let surface = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let boundary = vec![arc_edge(&circle, 0.0, TAU, true)];
        let rim = 39.0_f64.sqrt();
        let sections = vec![
            section_chord(Point3::new(5.0, 5.0, 0.0), Point3::new(5.0, rim, 0.0)),
            section_chord(Point3::new(5.0, 5.0, 0.0), Point3::new(rim, 5.0, 0.0)),
        ];

        let regions = super::try_split_disk_by_chords(
            &surface,
            &boundary,
            &sections,
            Rank::A,
            false,
            dummy_face_id(),
            &disk_test_frame(),
            1e-7,
        )
        .expect("disc projection must succeed")
        .expect("disc + 2 corner chords must split into remnant regions");

        // The remnant + the removed corner wedge.
        assert_eq!(regions.len(), 2, "kept remnant + removed corner");

        let mut spans = Vec::new();
        for region in &regions {
            let circles = region
                .outer_wire
                .iter()
                .filter(|e| matches!(e.curve_3d, EdgeCurve::Circle(_)))
                .count();
            let lines = region
                .outer_wire
                .iter()
                .filter(|e| matches!(e.curve_3d, EdgeCurve::Line))
                .count();
            assert_eq!(circles, 1, "one true circle arc per region (not chorded)");
            assert_eq!(lines, 2, "two chord edges per region");
            assert!(matches!(region.surface, FaceSurface::Plane { .. }));
            for e in &region.outer_wire {
                if matches!(e.curve_3d, EdgeCurve::Circle(_)) {
                    spans.push(arc_span(e));
                }
            }
        }
        spans.sort_by(|a, b| a.partial_cmp(b).unwrap());
        // Complementary arcs: a ~12.6° corner minor arc and a ~347° major arc.
        assert!(spans[0] < 0.5, "minor corner arc, got {}", spans[0]);
        assert!(spans[1] > 5.0, "major remnant arc, got {}", spans[1]);
    }

    #[test]
    fn disk_cut_by_diameter_yields_two_half_discs() {
        use crate::ds::Rank;
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 8.0).unwrap();
        let surface = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let boundary = vec![arc_edge(&circle, 0.0, TAU, true)];
        // A full diametral chord along the y-axis splits the disc into two halves.
        let sections = vec![section_chord(
            Point3::new(0.0, -8.0, 0.0),
            Point3::new(0.0, 8.0, 0.0),
        )];

        let regions = super::try_split_disk_by_chords(
            &surface,
            &boundary,
            &sections,
            Rank::A,
            false,
            dummy_face_id(),
            &disk_test_frame(),
            1e-7,
        )
        .expect("disc projection must succeed")
        .expect("disc + diameter must split into two halves");

        assert_eq!(regions.len(), 2);
        for region in &regions {
            let circles = region
                .outer_wire
                .iter()
                .filter(|e| matches!(e.curve_3d, EdgeCurve::Circle(_)))
                .count();
            let lines = region
                .outer_wire
                .iter()
                .filter(|e| matches!(e.curve_3d, EdgeCurve::Line))
                .count();
            assert_eq!(circles, 1, "one semicircle arc");
            assert_eq!(lines, 1, "one diameter chord");
            for e in &region.outer_wire {
                if matches!(e.curve_3d, EdgeCurve::Circle(_)) {
                    assert!(
                        (arc_span(e) - PI).abs() < 1e-6,
                        "each half is a π semicircle, got {}",
                        arc_span(e)
                    );
                }
            }
        }
    }

    #[test]
    fn disk_lens_arc_is_split_to_break_coendpoint_collision() {
        use crate::ds::Rank;
        // r=8 disc on z=0, bitten by a single chord y=6 spanning the circle at
        // (-√28, 6) and (√28, 6). The thin crescent above y=6 is a LENS: its
        // ~83° minor rim arc and the straight chord share BOTH endpoints. Left
        // whole, `merge_duplicate_edges` (endpoint-pair keyed) would collapse
        // the arc into the chord and degenerate the lens. The splitter must
        // therefore emit the crescent's arc split at its midpoint (an interior
        // on-circle vertex), so the arc no longer shares both endpoints with the
        // chord — while the complementary major-arc region keeps its single arc.
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 8.0).unwrap();
        let surface = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let boundary = vec![arc_edge(&circle, 0.0, TAU, true)];
        let x = 28.0_f64.sqrt();
        let sections = vec![section_chord(
            Point3::new(-x, 6.0, 0.0),
            Point3::new(x, 6.0, 0.0),
        )];

        let regions = super::try_split_disk_by_chords(
            &surface,
            &boundary,
            &sections,
            Rank::A,
            false,
            dummy_face_id(),
            &disk_test_frame(),
            1e-7,
        )
        .expect("disc projection must succeed")
        .expect("disc + chord must split into crescent + major remnant");
        assert_eq!(regions.len(), 2);

        // The crescent (minor-arc lens) must be the arc-split region: two arc
        // sub-edges + one chord, all endpoints distinct. The major remnant keeps
        // its single (major) arc + chord.
        let arc_counts: Vec<usize> = regions
            .iter()
            .map(|r| {
                r.outer_wire
                    .iter()
                    .filter(|e| matches!(e.curve_3d, EdgeCurve::Circle(_)))
                    .count()
            })
            .collect();
        assert!(
            arc_counts.contains(&2),
            "the lens crescent's minor arc is split into two, got {arc_counts:?}"
        );
        assert!(
            arc_counts.contains(&1),
            "the major remnant keeps one arc, got {arc_counts:?}"
        );

        // In the two-arc lens no arc shares both endpoints with the chord: every
        // edge in that region has a distinct endpoint pair.
        let lens = regions
            .iter()
            .find(|r| {
                r.outer_wire
                    .iter()
                    .filter(|e| matches!(e.curve_3d, EdgeCurve::Circle(_)))
                    .count()
                    == 2
            })
            .expect("lens region present");
        let q = |p: Point3| -> (i64, i64, i64) {
            (
                (p.x() * 1e5).round() as i64,
                (p.y() * 1e5).round() as i64,
                (p.z() * 1e5).round() as i64,
            )
        };
        let mut pairs = remus_math::det_hash::DetHashSet::default();
        for e in &lens.outer_wire {
            let (a, b) = (q(e.start_3d), q(e.end_3d));
            let key = if a <= b { (a, b) } else { (b, a) };
            assert!(
                pairs.insert(key),
                "no two lens edges may share both endpoints"
            );
        }
    }

    #[test]
    fn non_disc_boundary_defers() {
        use crate::ds::Rank;
        // A boundary with a straight edge is not a pure disc — the gate returns
        // None so the calibrated arrangement/greedy paths keep the case.
        let surface = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let boundary = vec![line_chord(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        )];
        let sections = vec![
            section_chord(Point3::new(0.0, 0.0, 0.0), Point3::new(0.5, 1.0, 0.0)),
            section_chord(Point3::new(0.5, 1.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
        ];
        assert!(
            super::try_split_disk_by_chords(
                &surface,
                &boundary,
                &sections,
                Rank::A,
                false,
                dummy_face_id(),
                &disk_test_frame(),
                1e-7,
            )
            .expect("non-disc gate must not encounter a projection failure")
            .is_none()
        );
    }

    #[test]
    fn circle_section_defers() {
        use crate::ds::Rank;
        // A closed-circle section (not a chord) is a hole case, not a chord cut —
        // the gate returns None.
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 8.0).unwrap();
        let inner =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 3.0).unwrap();
        let surface = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let boundary = vec![arc_edge(&circle, 0.0, TAU, true)];
        let sections = vec![SectionEdge {
            curve_3d: EdgeCurve::Circle(inner.clone()),
            trim: None,
            pcurve_a: dummy_pcurve(),
            pcurve_b: dummy_pcurve(),
            start: inner.evaluate(0.0),
            end: inner.evaluate(TAU),
            start_uv_a: None,
            end_uv_a: None,
            start_uv_b: None,
            end_uv_b: None,
            target_face: None,
            pave_block_id: None,
        }];
        assert!(
            super::try_split_disk_by_chords(
                &surface,
                &boundary,
                &sections,
                Rank::A,
                false,
                dummy_face_id(),
                &disk_test_frame(),
                1e-7,
            )
            .expect("circle-section gate must not encounter a projection failure")
            .is_none()
        );
    }
}

mod cylinder_seam {
    //! Relocate a complete analytic band's artificial seam away from a section.
    //!
    //! First slice: two full circular rims, one repeated ruling, no holes, and a
    //! mixed ellipse/NURBS section chain. Only an antipodal meridian proved clear
    //! of every whole carried section may replace the original chart cut.

    use std::f64::consts::{PI, TAU};

    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::surfaces::{ConicalSurface, CylindricalSurface};
    use remus_math::vec::{Point2, Point3, Vec2, Vec3};
    use remus_topology::edge::EdgeCurve;
    use remus_topology::face::FaceSurface;

    use super::{AlgoError, OrientedPCurveEdge, SectionEdge};

    #[derive(Clone, Copy)]
    struct I {
        lo: f64,
        hi: f64,
    }

    impl I {
        const fn unknown() -> Self {
            Self {
                lo: f64::NEG_INFINITY,
                hi: f64::INFINITY,
            }
        }
        const fn point(x: f64) -> Self {
            Self { lo: x, hi: x }
        }
        fn add(self, b: Self) -> Self {
            if !self.finite() || !b.finite() {
                return Self::unknown();
            }
            let result = Self {
                lo: (self.lo + b.lo).next_down(),
                hi: (self.hi + b.hi).next_up(),
            };
            if result.finite() {
                result
            } else {
                Self::unknown()
            }
        }
        fn neg(self) -> Self {
            if !self.finite() {
                return Self::unknown();
            }
            Self {
                lo: -self.hi,
                hi: -self.lo,
            }
        }
        fn sub(self, b: Self) -> Self {
            self.add(b.neg())
        }
        fn mul(self, b: Self) -> Self {
            if !self.finite() || !b.finite() {
                return Self::unknown();
            }
            let p = [
                self.lo * b.lo,
                self.lo * b.hi,
                self.hi * b.lo,
                self.hi * b.hi,
            ];
            let result = Self {
                lo: p.into_iter().fold(f64::INFINITY, f64::min).next_down(),
                hi: p.into_iter().fold(f64::NEG_INFINITY, f64::max).next_up(),
            };
            if result.finite() {
                result
            } else {
                Self::unknown()
            }
        }
        fn scale(self, x: f64) -> Self {
            self.mul(Self::point(x))
        }
        fn div_positive(self, x: f64) -> Self {
            self.mul(Self {
                lo: (1.0 / x).next_down(),
                hi: (1.0 / x).next_up(),
            })
        }
        fn finite(self) -> bool {
            self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
        }
    }

    fn projection(point: Point3, origin: Point3, direction: Vec3) -> I {
        (0..3).fold(I::point(0.0), |sum, j| {
            sum.add(
                I::point(point.0[j])
                    .sub(I::point(origin.0[j]))
                    .scale(direction.0[j]),
            )
        })
    }

    fn dot(a: Vec3, b: Vec3) -> I {
        (0..3).fold(I::point(0.0), |sum, j| {
            sum.add(I::point(a.0[j]).mul(I::point(b.0[j])))
        })
    }

    /// Interval Taylor bounds avoid relying on an unqualified libm endpoint or
    /// deciding whether a rounded atan2 critical parameter lies inside a trim.
    /// Range reduction encloses 2π; at |x|<=4 the omitted terms after degree39
    /// are below 2e-24, conservatively enclosed by the added 1e-20 remainder.
    fn sin_cos(range: I) -> Option<(I, I)> {
        if !range.finite()
            || range.lo > range.hi
            || range.hi - range.lo > TAU
            || range.lo.abs().max(range.hi.abs()) > 64.0 * PI
        {
            return None;
        }
        let turns = ((f64::midpoint(range.lo, range.hi) + PI) / TAU).floor();
        let x = range.sub(
            I {
                lo: TAU.next_down(),
                hi: TAU.next_up(),
            }
            .scale(turns),
        );
        if x.lo.abs().max(x.hi.abs()) > 4.0 {
            return None;
        }
        let x2 = x.mul(x);
        let (mut st, mut ct) = (x, I::point(1.0));
        let (mut sine, mut cosine) = (st, ct);
        for k in 1..20 {
            st = st
                .mul(x2)
                .neg()
                .div_positive(f64::from((2 * k) * (2 * k + 1)));
            ct = ct
                .mul(x2)
                .neg()
                .div_positive(f64::from((2 * k) * (2 * k - 1)));
            sine = sine.add(st);
            cosine = cosine.add(ct);
        }
        let remainder = I {
            lo: -1e-20,
            hi: 1e-20,
        };
        Some((sine.add(remainder), cosine.add(remainder)))
    }

    fn ellipse_clear(section: &SectionEdge, origin: Point3, direction: Vec3, ceiling: f64) -> bool {
        let EdgeCurve::Ellipse(ellipse) = &section.curve_3d else {
            return false;
        };
        let Some((a, b)) = section.trim else {
            return false;
        };
        if !a.is_finite() || !b.is_finite() || a >= b || b - a > TAU {
            return false;
        }
        let center = projection(ellipse.center(), origin, direction);
        let cosine = dot(ellipse.u_axis(), direction).scale(ellipse.semi_major());
        let sine = dot(ellipse.v_axis(), direction).scale(ellipse.semi_minor());
        if !center.finite() || !cosine.finite() || !sine.finite() {
            return false;
        }
        let mut stack = vec![(a, b, 0)];
        let mut work = 0;
        while let Some((lo, hi, depth)) = stack.pop() {
            work += 1;
            if work > 4096 || depth > 12 {
                return false;
            }
            if let Some((s, c)) = sin_cos(I { lo, hi }) {
                let bound = center.add(cosine.mul(c)).add(sine.mul(s));
                if bound.finite() && bound.hi < ceiling {
                    continue;
                }
            }
            if depth == 12 {
                return false;
            }
            let mid = f64::midpoint(lo, hi);
            if mid <= lo || mid >= hi {
                return false;
            }
            stack.push((lo, mid, depth + 1));
            stack.push((mid, hi, depth + 1));
        }
        true
    }

    fn all_sections_clear(
        sections: &[SectionEdge],
        origin: Point3,
        direction: Vec3,
        seam: [Point3; 2],
        tol: f64,
    ) -> bool {
        let along = direction
            .0
            .iter()
            .fold(I::point(0.0), |sum, x| sum.add(I::point(x.abs())));
        let margin = along.scale(tol).scale(16.0).hi;
        let ceiling = (projection(seam[0], origin, direction)
            .lo
            .min(projection(seam[1], origin, direction).lo)
            - margin)
            .next_down();
        if !ceiling.is_finite() {
            return false;
        }
        sections.iter().all(|section| match &section.curve_3d {
            EdgeCurve::Ellipse(_) => ellipse_clear(section, origin, direction, ceiling),
            EdgeCurve::NurbsCurve(curve) => {
                !curve.control_points().is_empty()
                    && curve.weights().iter().all(|w| w.is_finite() && *w > 0.0)
                    && curve.control_points().iter().all(|&p| {
                        let bound = projection(p, origin, direction);
                        bound.finite() && bound.hi < ceiling
                    })
            }
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::Hyperbola(_) => false,
        })
    }

    fn qualify(
        edges: &[OrientedPCurveEdge],
        cyl: &CylindricalSurface,
        tol: f64,
    ) -> Option<([usize; 2], [usize; 2])> {
        if edges.len() != 4
            || !tol.is_finite()
            || tol <= 0.0
            || !cyl.radius().is_finite()
            || cyl.radius() <= 0.0
        {
            return None;
        }
        let mut rims = Vec::new();
        let mut seams = Vec::new();
        for (index, edge) in edges.iter().enumerate() {
            match &edge.curve_3d {
                EdgeCurve::Circle(circle) => {
                    let (a, b) = edge.trim?;
                    let delta = circle.center() - cyl.origin();
                    let axis = cyl.axis();
                    if !a.is_finite()
                        || !b.is_finite()
                        || (b - a - TAU).abs() > 32.0 * f64::EPSILON * TAU
                        || (edge.start_3d - edge.end_3d).length() > tol
                        || (circle.evaluate(a) - edge.start_3d).length() > tol
                        || (circle.radius() - cyl.radius()).abs() > tol
                        || (delta - axis * delta.dot(axis)).length() > tol
                        || circle.normal().dot(axis) < 1.0 - 1e-12
                        || (edge.end_uv.x() - edge.start_uv.x() - TAU).abs() > 1e-8
                    {
                        return None;
                    }
                    rims.push(index);
                }
                EdgeCurve::Line => seams.push(index),
                EdgeCurve::Ellipse(_)
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::Hyperbola(_) => return None,
            }
        }
        let [r0, r1] = rims.as_slice() else {
            return None;
        };
        let [s0, s1] = seams.as_slice() else {
            return None;
        };
        let (a, b) = (&edges[*s0], &edges[*s1]);
        if a.forward == b.forward
            || a.source_topo_edge.is_none()
            || a.source_topo_edge != b.source_topo_edge
            || (a.start_3d - b.end_3d).length() > tol
            || (a.end_3d - b.start_3d).length() > tol
            || (a.start_3d - a.end_3d).length() <= tol
        {
            return None;
        }
        for p in [a.start_3d, a.end_3d] {
            if [*r0, *r1]
                .iter()
                .all(|&r| (edges[r].start_3d - p).length() > tol)
            {
                return None;
            }
        }
        Some(([*r0, *r1], [*s0, *s1]))
    }

    /// A full frustum with a single repeated generator and rational quadratic
    /// section pieces. Positive weights make their entire carried spans lie in
    /// the control hull used by `all_sections_clear`; samples cannot admit it.
    fn qualify_cone(
        edges: &[OrientedPCurveEdge],
        sections: &[SectionEdge],
        cone: &ConicalSurface,
        tol: f64,
    ) -> Option<([usize; 2], [usize; 2])> {
        if edges.len() != 4
            || !(1..=2).contains(&sections.len())
            || !tol.is_finite()
            || tol <= 0.0
            || sections.iter().any(|s| {
                let EdgeCurve::NurbsCurve(curve) = &s.curve_3d else {
                    return true;
                };
                let knots = curve.knots();
                let (a, b) = curve.domain();
                curve.degree() != 2
                    || curve.control_points().len() != 3
                    || knots.len() != 6
                    || !a.is_finite()
                    || !b.is_finite()
                    || a >= b
                    || knots[..3].iter().any(|&k| k.to_bits() != a.to_bits())
                    || knots[3..].iter().any(|&k| k.to_bits() != b.to_bits())
                    || s.trim != Some((a, b))
                    || curve.weights().iter().any(|w| !w.is_finite() || *w <= 0.0)
            })
        {
            return None;
        }
        let mut rims = Vec::new();
        let mut seams = Vec::new();
        let mut levels = Vec::new();
        for (index, edge) in edges.iter().enumerate() {
            match &edge.curve_3d {
                EdgeCurve::Circle(circle) => {
                    let (a, b) = edge.trim?;
                    let delta = circle.center() - cone.apex();
                    let axial = delta.dot(cone.axis());
                    let radial = (delta - cone.axis() * axial).length();
                    let radius = axial * cone.half_angle().cos() / cone.half_angle().sin();
                    let errors = [
                        radial,
                        (circle.radius() - radius).abs(),
                        (edge.start_3d - edge.end_3d).length(),
                        (circle.evaluate(a) - edge.start_3d).length(),
                        (circle.evaluate(b) - edge.end_3d).length(),
                    ];
                    let normal_error = circle.normal().cross(cone.axis()).length();
                    let uv_turn = edge.end_uv.x() - edge.start_uv.x();
                    if ![a, b, axial, radius, normal_error, uv_turn]
                        .into_iter()
                        .all(f64::is_finite)
                        || axial <= tol
                        || radius <= tol
                        || errors.into_iter().any(|d| !d.is_finite() || d > tol)
                        || (b - a - TAU).abs() > 32.0 * f64::EPSILON * TAU
                        || normal_error > 1e-12
                        || (uv_turn.abs() - TAU).abs() > 1e-8
                    {
                        return None;
                    }
                    rims.push(index);
                    levels.push(axial);
                }
                EdgeCurve::Line => seams.push(index),
                EdgeCurve::Ellipse(_)
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::Hyperbola(_) => return None,
            }
        }
        let ([r0, r1], [s0, s1]) = (rims.as_slice(), seams.as_slice()) else {
            return None;
        };
        let (a, b) = (&edges[*s0], &edges[*s1]);
        let near = |p: Point3, q: Point3| {
            let d = (p - q).length();
            d.is_finite() && d <= tol
        };
        if (levels[0] - levels[1]).abs() <= tol
            || a.forward == b.forward
            || a.source_topo_edge.is_none()
            || a.source_topo_edge != b.source_topo_edge
            || !near(a.start_3d, b.end_3d)
            || !near(a.end_3d, b.start_3d)
            || near(a.start_3d, a.end_3d)
            || [a.start_3d, a.end_3d]
                .iter()
                .any(|&p| [*r0, *r1].iter().all(|&r| !near(edges[r].start_3d, p)))
        {
            return None;
        }
        let start = a.start_3d - cone.apex();
        let end = a.end_3d - cone.apex();
        let deviation = start.cross(end).length() / start.length().max(end.length());
        if !deviation.is_finite() || deviation > tol {
            return None;
        }
        Some(([*r0, *r1], [*s0, *s1]))
    }

    pub(in crate::builder::face_splitter) fn relocate_clear_seam(
        edges: &[OrientedPCurveEdge],
        sections: &[SectionEdge],
        surface: &FaceSurface,
        tol: f64,
    ) -> Result<Option<Vec<OrientedPCurveEdge>>, AlgoError> {
        let (origin, qualified) = match surface {
            FaceSurface::Cylinder(cyl) => {
                if !sections
                    .iter()
                    .any(|s| matches!(s.curve_3d, EdgeCurve::Ellipse(_)))
                    || !sections
                        .iter()
                        .any(|s| matches!(s.curve_3d, EdgeCurve::NurbsCurve(_)))
                {
                    return Ok(None);
                }
                (cyl.origin(), qualify(edges, cyl, tol))
            }
            FaceSurface::Cone(cone) => (cone.apex(), qualify_cone(edges, sections, cone, tol)),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => return Ok(None),
        };
        let Some((rims, seams)) = qualified else {
            return Ok(None);
        };
        let old = [edges[rims[0]].start_3d, edges[rims[1]].start_3d];
        let EdgeCurve::Circle(first) = &edges[rims[0]].curve_3d else {
            return Ok(None);
        };
        let direction = old[0] - first.center();
        if all_sections_clear(sections, origin, direction, old, tol) {
            return Ok(None);
        }
        let mut result = edges.to_vec();
        let mut new = old;
        for (k, &index) in rims.iter().enumerate() {
            let edge = &mut result[index];
            let EdgeCurve::Circle(circle) = &edge.curve_3d else {
                return Ok(None);
            };
            let Some((a, b)) = edge.trim else {
                return Ok(None);
            };
            edge.trim = Some((a + PI, b + PI));
            new[k] = circle.evaluate(a + PI);
            edge.start_3d = new[k];
            edge.end_3d = new[k];
            let Some((u, v)) = surface.project_point(new[k]) else {
                return Ok(None);
            };
            let u = u.rem_euclid(TAU);
            let sense = (edge.end_uv.x() - edge.start_uv.x()).signum();
            edge.start_uv = Point2::new(u, v);
            edge.end_uv = Point2::new(u + sense * TAU, v);
            edge.pcurve = Curve2D::Line(Line2D::new(edge.start_uv, Vec2::new(sense, 0.0))?);
        }
        if !all_sections_clear(sections, origin, new[0] - first.center(), new, tol) {
            return Ok(None);
        }
        for &index in &seams {
            let edge = &mut result[index];
            let map = |p: Point3| {
                if (p - old[0]).length() <= (p - old[1]).length() {
                    new[0]
                } else {
                    new[1]
                }
            };
            edge.start_3d = map(edge.start_3d);
            edge.end_3d = map(edge.end_3d);
            let (Some((u, a)), Some((_, b))) = (
                surface.project_point(edge.start_3d),
                surface.project_point(edge.end_3d),
            ) else {
                return Ok(None);
            };
            let u = u.rem_euclid(TAU);
            edge.start_uv = Point2::new(u, a);
            edge.end_uv = Point2::new(u, b);
            edge.pcurve = Curve2D::Line(Line2D::new(edge.start_uv, Vec2::new(0.0, b - a))?);
            edge.trim = None;
            edge.source_topo_edge = None;
            edge.source_edge_idx = None;
            edge.pave_block_id = None;
        }
        Ok(Some(result))
    }
    #[cfg(test)]
    mod tests {
        #![allow(clippy::unwrap_used, clippy::expect_used)]
        use super::*;
        use remus_math::curves::{Circle3D, Ellipse3D};
        use remus_math::nurbs::curve::NurbsCurve;

        #[test]
        fn cylinder_seam_invalid_intervals_propagate_unknown() {
            for bad in [
                I {
                    lo: f64::NAN,
                    hi: 1.0,
                },
                I {
                    lo: 1.0,
                    hi: f64::NAN,
                },
                I { lo: 2.0, hi: 1.0 },
                I {
                    lo: 0.0,
                    hi: f64::INFINITY,
                },
            ] {
                assert!(!bad.finite());
                for result in [bad.add(I::point(1.0)), bad.mul(I::point(1.0)), bad.neg()] {
                    assert!(!result.finite());
                    assert!(result.lo.is_infinite() && result.lo.is_sign_negative());
                    assert!(result.hi.is_infinite() && result.hi.is_sign_positive());
                }
            }
            for result in [
                I::point(f64::MAX).add(I::point(f64::MAX)),
                I::point(f64::MAX).scale(2.0),
            ] {
                assert!(!result.finite());
                assert!(result.lo.is_sign_negative() && result.hi.is_sign_positive());
            }
            let valid = I { lo: -2.0, hi: 3.0 }.mul(I::point(2.0));
            assert!(valid.finite() && valid.lo <= -4.0 && valid.hi >= 6.0);
        }

        fn edge(
            curve: EdgeCurve,
            trim: Option<(f64, f64)>,
            start: Point3,
            end: Point3,
            forward: bool,
            source: usize,
        ) -> OrientedPCurveEdge {
            OrientedPCurveEdge {
                curve_3d: curve,
                trim,
                pcurve: Curve2D::Line(
                    Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
                ),
                start_uv: Point2::new(3.0 * PI / 2.0, start.z()),
                end_uv: Point2::new(7.0 * PI / 2.0, end.z()),
                start_3d: start,
                end_3d: end,
                forward,
                source_edge_idx: Some(source),
                pave_block_id: None,
                source_topo_edge: Some(source),
            }
        }

        fn section(curve: EdgeCurve, range: (f64, f64)) -> SectionEdge {
            let unused = Point3::new(0.0, 0.0, 0.0);
            let pcurve =
                Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
            SectionEdge {
                start: curve.evaluate_with_endpoints(range.0, unused, unused),
                end: curve.evaluate_with_endpoints(range.1, unused, unused),
                curve_3d: curve,
                trim: Some(range),
                pcurve_a: pcurve.clone(),
                pcurve_b: pcurve,
                start_uv_a: None,
                end_uv_a: None,
                start_uv_b: None,
                end_uv_b: None,
                target_face: None,
                pave_block_id: None,
            }
        }

        fn fixture(scale: f64) -> (FaceSurface, Vec<OrientedPCurveEdge>, Vec<SectionEdge>) {
            let cyl = CylindricalSurface::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                2.0 * scale,
            )
            .unwrap();
            let circle = |z| {
                Circle3D::new_with_ref(
                    Point3::new(0.0, 0.0, z),
                    cyl.axis(),
                    cyl.radius(),
                    cyl.x_axis(),
                )
                .unwrap()
            };
            let (bottom, top) = (circle(0.0), circle(3.5 * scale));
            let (a, b) = (bottom.evaluate(-PI / 2.0), top.evaluate(-PI / 2.0));
            let mut edges = vec![
                edge(
                    EdgeCurve::Circle(bottom),
                    Some((-PI / 2.0, 3.0 * PI / 2.0)),
                    a,
                    a,
                    true,
                    0,
                ),
                edge(EdgeCurve::Line, None, a, b, true, 2),
                edge(
                    EdgeCurve::Circle(top),
                    Some((-PI / 2.0, 3.0 * PI / 2.0)),
                    b,
                    b,
                    false,
                    1,
                ),
                edge(EdgeCurve::Line, None, b, a, false, 2),
            ];
            for i in [1, 3] {
                edges[i].end_uv = Point2::new(edges[i].start_uv.x(), edges[i].end_3d.z());
            }
            let ellipse = Ellipse3D::with_axes(
                Point3::new(0.0, 0.0, scale),
                Vec3::new(0.0, -1.0 / 5.0_f64.sqrt(), 2.0 / 5.0_f64.sqrt()),
                5.0_f64.sqrt() * scale,
                2.0 * scale,
                Vec3::new(0.0, 2.0 / 5.0_f64.sqrt(), 1.0 / 5.0_f64.sqrt()),
                Vec3::new(-1.0, 0.0, 0.0),
            )
            .unwrap();
            let spline = NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![
                    Point3::new(0.0, -2.0 * scale, 0.5 * scale),
                    Point3::new(2.0 * scale, -2.0 * scale, 0.5 * scale),
                    Point3::new(2.0 * scale, 0.0, 0.5 * scale),
                ],
                vec![1.0, 0.5_f64.sqrt(), 1.0],
            )
            .unwrap();
            (
                FaceSurface::Cylinder(cyl),
                edges,
                vec![
                    section(EdgeCurve::Ellipse(ellipse), (PI, TAU)),
                    section(EdgeCurve::NurbsCurve(spline), (0.0, 1.0)),
                ],
            )
        }

        #[test]
        #[allow(clippy::panic)]
        fn cylinder_seam_relocation_preserves_carriers_trims_orientation_and_rim_lineage() {
            for scale in [1e-3, 1.0, 1e3] {
                let (surface, edges, sections) = fixture(scale);
                let moved = relocate_clear_seam(&edges, &sections, &surface, 1e-7 * scale)
                    .unwrap()
                    .unwrap();
                for i in [0, 2] {
                    let (EdgeCurve::Circle(before), EdgeCurve::Circle(after)) =
                        (&edges[i].curve_3d, &moved[i].curve_3d)
                    else {
                        panic!("rim carrier changed");
                    };
                    assert_eq!(before.center(), after.center());
                    assert_eq!(before.radius().to_bits(), after.radius().to_bits());
                    assert_eq!(before.u_axis(), after.u_axis());
                    assert_eq!(before.v_axis(), after.v_axis());
                    assert_eq!(moved[i].source_topo_edge, edges[i].source_topo_edge);
                    assert_eq!(moved[i].forward, edges[i].forward);
                    assert_eq!(moved[i].trim, Some((PI / 2.0, 5.0 * PI / 2.0)));
                    assert!((moved[i].start_3d.x() + 2.0 * scale).abs() < 1e-12 * scale);
                    assert!((moved[i].end_uv.x() - moved[i].start_uv.x() - TAU).abs() < 1e-12);
                }
                for i in [1, 3] {
                    assert!(matches!(moved[i].curve_3d, EdgeCurve::Line));
                    assert_eq!(moved[i].forward, edges[i].forward);
                    assert!(moved[i].source_topo_edge.is_none());
                    assert!(moved[i].pave_block_id.is_none());
                    assert!((moved[i].start_3d.x() + 2.0 * scale).abs() < 1e-12 * scale);
                    assert!((moved[i].end_3d.x() + 2.0 * scale).abs() < 1e-12 * scale);
                }
            }
        }

        #[test]
        fn cylinder_seam_projection_proves_the_trim_not_the_unbounded_ellipse() {
            let (_, _, mut sections) = fixture(1.0);
            let origin = Point3::new(0.0, 0.0, 0.0);
            let direction = Vec3::new(-2.0, 0.0, 0.0);
            assert!(ellipse_clear(&sections[0], origin, direction, 4.0 - 1e-6));
            // The same ellipse's opposite half reaches the candidate seam.
            // Its critical point is inside this changed authoritative trim.
            sections[0].trim = Some((0.0, PI));
            assert!(!ellipse_clear(&sections[0], origin, direction, 4.0 - 1e-6));
            sections[0].trim = None;
            assert!(!ellipse_clear(&sections[0], origin, direction, 4.0 - 1e-6));
        }

        #[test]
        fn cylinder_seam_ambiguous_projection_and_partial_rim_decline() {
            let (surface, mut edges, mut sections) = fixture(1.0);
            sections[0].trim = Some((0.0, TAU));
            assert!(
                relocate_clear_seam(&edges, &sections, &surface, 1e-7)
                    .unwrap()
                    .is_none()
            );
            let (_, _, original) = fixture(1.0);
            sections = original;
            edges[0].trim = Some((0.0, PI));
            assert!(
                relocate_clear_seam(&edges, &sections, &surface, 1e-7)
                    .unwrap()
                    .is_none()
            );
        }

        #[test]
        fn cylinder_seam_relocation_requires_mixed_sections_and_repeated_source_seam() {
            let (surface, mut edges, sections) = fixture(1.0);
            assert!(
                relocate_clear_seam(&edges, &sections[..1], &surface, 1e-7)
                    .unwrap()
                    .is_none()
            );
            edges[3].source_topo_edge = Some(99);
            assert!(
                relocate_clear_seam(&edges, &sections, &surface, 1e-7)
                    .unwrap()
                    .is_none()
            );
        }

        fn cone_fixture() -> (FaceSurface, Vec<OrientedPCurveEdge>, Vec<SectionEdge>) {
            let cone = ConicalSurface::new(
                Point3::new(0.0, 0.0, 12.375),
                Vec3::new(0.0, 0.0, -1.0),
                (11.0_f64 / 4.0).atan(),
            )
            .unwrap();
            let mut edges = Vec::new();
            let mut points = Vec::new();
            for (index, z, radius, forward) in [(0, 0.0, 4.5, true), (1, 5.5, 2.5, false)] {
                let circle = Circle3D::new_with_ref(
                    Point3::new(0.0, 0.0, z),
                    Vec3::new(0.0, 0.0, 1.0),
                    radius,
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap();
                let point = circle.evaluate(0.0);
                let mut rim = edge(
                    EdgeCurve::Circle(circle),
                    Some((0.0, TAU)),
                    point,
                    point,
                    forward,
                    index,
                );
                let (u, v) = cone.project_point(point);
                rim.start_uv = Point2::new(u, v);
                rim.end_uv = Point2::new(u + if forward { -TAU } else { TAU }, v);
                edges.push(rim);
                points.push(point);
            }
            edges.push(edge(EdgeCurve::Line, None, points[0], points[1], true, 2));
            edges.push(edge(EdgeCurve::Line, None, points[1], points[0], false, 2));
            // Independent rational conic from x=7/2 and the two bottom
            // crossings y²=8. Its tangent-control height is44/9.
            let curve = NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![
                    Point3::new(3.5, 8.0_f64.sqrt(), 0.0),
                    Point3::new(3.5, 0.0, 44.0 / 9.0),
                    Point3::new(3.5, -8.0_f64.sqrt(), 0.0),
                ],
                vec![1.0, 9.0 / 7.0, 1.0],
            )
            .unwrap();
            (
                FaceSurface::Cone(cone),
                edges,
                vec![section(EdgeCurve::NurbsCurve(curve), (0.0, 1.0))],
            )
        }

        #[test]
        fn cone_seam_relocation_preserves_native_rim_winding_and_carriers() {
            let (surface, edges, sections) = cone_fixture();
            let relocated = relocate_clear_seam(&edges, &sections, &surface, 1e-7)
                .unwrap()
                .unwrap();
            for i in 0..2 {
                assert!(matches!((&relocated[i].curve_3d, &edges[i].curve_3d),
                    (EdgeCurve::Circle(a), EdgeCurve::Circle(b))
                    if a.center() == b.center() && a.normal() == b.normal()
                        && a.u_axis() == b.u_axis() && a.v_axis() == b.v_axis()
                        && a.radius().to_bits() == b.radius().to_bits()));
                assert_eq!(relocated[i].forward, edges[i].forward);
                assert!(
                    ((relocated[i].end_uv.x() - relocated[i].start_uv.x())
                        - (edges[i].end_uv.x() - edges[i].start_uv.x()))
                    .abs()
                        < 1e-14
                );
                assert_eq!(relocated[i].source_topo_edge, edges[i].source_topo_edge);
                let EdgeCurve::Circle(circle) = &edges[i].curve_3d else {
                    unreachable!()
                };
                assert!((relocated[i].start_3d - circle.evaluate(PI)).length() < 1e-14);
            }
            for seam in &relocated[2..] {
                assert!(seam.source_topo_edge.is_none());
                assert!(seam.source_edge_idx.is_none());
                assert!(seam.pave_block_id.is_none());
            }
            assert_eq!(relocated[2].start_3d, relocated[3].end_3d);
            assert_eq!(relocated[2].end_3d, relocated[3].start_3d);
        }

        #[test]
        fn cone_seam_relocation_requires_whole_positive_hull_and_original_seam_identity() {
            for variant in 0..5 {
                let (surface, mut edges, mut sections) = cone_fixture();
                match variant {
                    0 => edges[3].source_topo_edge = Some(99),
                    1 => edges[0].trim = Some((0.0, PI)),
                    2 => sections[0].trim = Some((0.1, 0.9)),
                    3 | 4 => {
                        let EdgeCurve::NurbsCurve(curve) = &sections[0].curve_3d else {
                            unreachable!()
                        };
                        let mut controls = curve.control_points().to_vec();
                        if variant == 3 {
                            controls[1] = Point3::new(-10.0, 0.0, 3.0);
                            sections[0].curve_3d = EdgeCurve::NurbsCurve(
                                NurbsCurve::new(
                                    2,
                                    curve.knots().to_vec(),
                                    controls,
                                    curve.weights().to_vec(),
                                )
                                .unwrap(),
                            );
                        } else {
                            sections[0].curve_3d = EdgeCurve::NurbsCurve(
                                NurbsCurve::new(
                                    1,
                                    vec![0.0, 0.0, 1.0, 1.0],
                                    vec![controls[0], controls[2]],
                                    vec![1.0, 1.0],
                                )
                                .unwrap(),
                            );
                        }
                    }
                    _ => unreachable!(),
                }
                assert!(
                    relocate_clear_seam(&edges, &sections, &surface, 1e-7)
                        .unwrap()
                        .is_none(),
                    "variant={variant}"
                );
            }
        }
    }
}
pub(super) use cylinder_seam::relocate_clear_seam;
